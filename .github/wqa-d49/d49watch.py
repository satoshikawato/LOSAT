"""Diagnostic of the WebKit 'preparing' stall (line WQA, D49): runs a command (a Playwright run) as its child and
watches the WebKit processes below it.

A web process is stuck when its main thread (tid == pid) has added no CPU time for BLOCK_S s and is not waiting in
the run loop's poll (wchan or syscall). Then it writes <out>/stuck_<pid>.txt (every thread: name, state, wchan, ticks,
signal masks, syscall, the maps), runs gdb on the stuck process and then on every other WebKit process of this run
(backtraces of every thread, the shared libraries) into <out>/gdb_<pid>.txt, takes a core of the stuck one (zstd) if
the disk has room, creates the marker D49_STALL_MARK (so that the other loops of the job stop) and ends the run.
This process is an ancestor of the web processes, so Yama ptrace_scope 1 lets gdb attach.
usage: d49watch.py <out dir> -- cmd ..."""
import os, shutil, signal, subprocess, sys, time

out = sys.argv[1]
cmd = sys.argv[sys.argv.index('--') + 1:]
BLOCK_S = float(os.environ.get('BLOCK_S', '30'))
IDLE_S = float(os.environ.get('IDLE_S', '60'))
IDLE_TICKS = int(os.environ.get('IDLE_TICKS', '5'))
RSS_CAP_GB = float(os.environ.get('RSS_CAP_GB', '5'))
MARK = os.environ.get('D49_STALL_MARK', os.path.join(out, 'STALL'))
SAMPLE_S = 120
POLL = {'do_poll', 'do_sys_poll', '__x64_sys_poll', 'do_epoll_wait', 'ep_poll', '__x64_sys_ppoll', 'do_sys_ppoll',
        '__x64_sys_epoll_wait', '__x64_sys_epoll_pwait', 'do_select', 'core_sys_select'}
POLL_SYSCALLS = {'7', '23', '232', '270', '271', '281', '441'}  # poll select epoll_wait pselect6 ppoll epoll_pwait(2)
os.makedirs(out, exist_ok=True)
log = open(os.path.join(out, 'watch.log'), 'a', buffering=1)
me = os.getpid()


def note(text):
    log.write(f'{time.strftime("%H:%M:%S")} {text}\n')


def read(path):
    try:
        with open(path) as f:
            return f.read()
    except OSError:
        return ''


child = os.fork()
if child == 0:
    os.setsid()
    os.execvp(cmd[0], cmd)
note(f'start {cmd[:6]} block {BLOCK_S} idle {IDLE_S}')


def descendants():
    parents = {}
    for p in os.listdir('/proc'):
        if p.isdigit():
            stat = read(f'/proc/{p}/stat')
            if stat:
                parents[int(p)] = int(stat[stat.rindex(')') + 2:].split()[1])
    ours = {me}
    grew = True
    while grew:
        grew = False
        for pid, parent in parents.items():
            if pid not in ours and parent in ours:
                ours.add(pid)
                grew = True
    ours.discard(me)
    return ours


def threads(pid):
    rows = {}
    try:
        tids = os.listdir(f'/proc/{pid}/task')
    except OSError:
        return rows
    for t in tids:
        stat = read(f'/proc/{pid}/task/{t}/stat')
        if not stat:
            continue
        rest = stat[stat.rindex(')') + 2:].split()
        name = stat[stat.index('(') + 1:stat.rindex(')')]
        rows[int(t)] = (name, rest[0], int(rest[11]) + int(rest[12]), read(f'/proc/{pid}/task/{t}/wchan').strip())
    return rows


def syscall_nr(pid, tid):
    text = read(f'/proc/{pid}/task/{tid}/syscall').split()
    return text[0] if text else ''


def dump(pid, why):
    path = os.path.join(out, f'stuck_{pid}.txt')
    with open(path, 'w') as f:
        f.write(f'{time.strftime("%F %T")} pid {pid}: {why}\n')
        for t, (name, state, ticks, wchan) in sorted(threads(pid).items()):
            status = read(f'/proc/{pid}/task/{t}/status')
            sig = ' '.join(line.replace('\t', '=') for line in status.splitlines() if line[:6] in ('SigPnd', 'ShdPnd', 'SigBlk'))
            f.write(f'{t}\t{name}\t{state}\t{wchan}\t{ticks}\t{sig}\tsyscall={read(f"/proc/{pid}/task/{t}/syscall").strip()}\n')
        f.write(read(f'/proc/{pid}/maps'))
    note(f'dumped {path}')


def gdb(pid, core):
    path = os.path.join(out, f'gdb_{pid}.txt')
    args = ['gdb', '-batch', '-nx', '-p', str(pid), '-ex', 'set pagination off', '-ex', 'set debuginfod enabled off', '-ex', 'info threads',
            '-ex', 'thread apply all bt 40', '-ex', 'info sharedlibrary']
    if core:
        args += ['-ex', f'gcore {out}/core.{pid}']
    args += ['-ex', 'detach']
    with open(path, 'w') as f:
        try:
            rc = subprocess.run(args, stdout=f, stderr=subprocess.STDOUT, timeout=420).returncode
        except subprocess.TimeoutExpired:
            rc = 'timeout'
    note(f'gdb {pid} rc {rc} -> {path}')


def end_run():
    pgid = os.getpgid(child)
    stray = descendants()
    try:
        os.killpg(pgid, signal.SIGKILL)
    except OSError:
        pass
    for pid in stray:
        try:
            os.kill(pid, signal.SIGKILL)
        except OSError:
            pass
    try:
        os.waitpid(child, 0)
    except OSError:
        pass


seen = {}  # pid -> state of the main thread and the whole-process CPU history
last_sample = 0.0
while True:
    done, status = os.waitpid(child, os.WNOHANG)
    if done == child:
        note(f'command ended {status}')
        sys.exit(os.waitstatus_to_exitcode(status))
    if os.path.exists(MARK):
        note('another loop of this job stalled: ending this run')
        end_run()
        sys.exit(4)
    now = time.monotonic()
    live = descendants()
    rss = 0
    for pid in live:
        for line in read(f'/proc/{pid}/status').splitlines():
            if line.startswith('VmRSS:'):
                rss += int(line.split()[1]) * 1024
    if rss > RSS_CAP_GB * 2**30:
        note(f'RSS {rss / 2**30:.1f} GB above the cap {RSS_CAP_GB} GB: ending the run')
        end_run()
        sys.exit(3)
    sampling = now - last_sample >= SAMPLE_S
    if sampling:
        last_sample = now
    for pid in live:
        if not read(f'/proc/{pid}/comm').startswith('WPEWebProcess'):
            continue
        rows = threads(pid)
        if pid not in rows:
            continue
        name, state, ticks, wchan = rows[pid]
        sysnr = syscall_nr(pid, pid)
        total = sum(r[2] for r in rows.values())
        workers = sum(1 for r in rows.values() if r[0].startswith('WebCore: Worker'))
        # the main thread waits in its run loop's poll: the kernel names it with a compiler suffix (do_poll.constprop.0)
        polling = wchan.split('.')[0] in POLL or sysnr in POLL_SYSCALLS
        readable = wchan not in ('', '0') or sysnr not in ('', 'running')
        if sampling:
            note(f'sample pid {pid} main {state} wchan={wchan} syscall={sysnr} threads={len(rows)} workers={workers} ticks={total}')
        s = seen.setdefault(pid, {'main': (ticks, now), 'hist': [], 'idle_noted': False})
        if s['main'][0] != ticks or polling or state != 'S':
            s['main'] = (ticks, now)
        s['hist'].append((now, total))
        s['hist'] = [h for h in s['hist'] if now - h[0] <= IDLE_S + 1]
        idle = workers >= 3 and now - s['hist'][0][0] >= IDLE_S and total - s['hist'][0][1] <= IDLE_TICKS
        why = None
        if readable and now - s['main'][1] >= BLOCK_S:
            why = f'main thread {state} in {wchan} (syscall {sysnr}) with no CPU for {now - s["main"][1]:.0f} s'
        elif not readable and idle:
            why = f'wchan and syscall unreadable; process added {total - s["hist"][0][1]} ticks in {IDLE_S:.0f} s with {workers} workers'
        elif idle and not s['idle_noted']:
            s['idle_noted'] = True
            note(f'pid {pid}: all threads idle for {IDLE_S:.0f} s (main {state} {wchan} syscall {sysnr}, {workers} workers): noted only')
        if why is None:
            continue
        note(f'STALL {why}')
        open(MARK, 'w').write(f'{out} {pid} {why}\n')
        dump(pid, why)
        free = shutil.disk_usage(out).free
        gdb(pid, core=free > 8 * 2**30)
        for other in sorted(descendants()):
            comm = read(f'/proc/{other}/comm')
            if other != pid and (comm.startswith('WPE') or comm.startswith('MiniBrowser')):
                gdb(other, core=False)
        core = os.path.join(out, f'core.{pid}')
        if os.path.exists(core):
            subprocess.run(['zstd', '-q', '-T0', '-3', '--rm', core], timeout=300)
        end_run()
        note('run ended after the stall')
        sys.exit(5)
    time.sleep(1)
