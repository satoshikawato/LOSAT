#!/usr/bin/env python3
"""cmp3.py <name> <bins comma list: 0,1,2> [VAR=VAL ...] -- <program> <args...>
Reviewer copy (rvpx) of px/probe/cmp.py: runs NCBI 2.17.0 under the oracle lock once and each LOSAT
binary R/pfoff/bin/losat-hlbpx<k>, from the review worktree's LOSAT/ dir; compares rc, stdout, stderr
(NCBI's bytes in LOSAT's words). Prints SAME/DIFF per binary with the first differing line."""
import os, subprocess, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, '..', 'wt', 'LOSAT')
sys.path.insert(0, W + '/tests')
import losat_wording
BIN = '/home/kawato/losat-baselines/blastdb-ids-20261021/R/pfoff/bin/losat-hlbpx'
name, bins = sys.argv[1], sys.argv[2].split(',')
rest = sys.argv[3:]
i = rest.index('--')
envs = dict(a.split('=', 1) for a in rest[:i]); cmd = rest[i + 1:]
res = {}
for side in ['ncbi'] + ['L' + b for b in bins]:
    d = os.path.join(HERE, 'runs', name, side)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    args = [a.replace('{o}', d) for a in cmd]
    if side == 'ncbi':
        argv = ['flock', '/home/kawato/.cache/losat-work/oracle.lock', '/home/kawato/micromamba/bin/' + args[0]] + args[1:]
    else:
        argv = [BIN + side[1:]] + args
    env = {k: v for k, v in os.environ.items() if not k.startswith('LOSAT_') and k not in ('BATCH_SIZE', 'PRE_FETCH_SEQS_LIMIT')}
    env.update(envs)
    p = subprocess.run(['prlimit', '--core=0', '--as=8000000000', '--', 'timeout', '300'] + argv, cwd=W, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    files = {'rc': str(p.returncode).encode(), 'stdout': p.stdout, 'stderr': p.stderr}
    for k in ('stdout', 'stderr'):
        open(os.path.join(HERE, 'runs', name, side + '.' + k), 'wb').write(files[k])
    res[side] = files
n = res['ncbi']
n = {k: (v if k == 'rc' else losat_wording.losat_output_bytes(v)) for k, v in n.items()}
for side in ['L' + b for b in bins]:
    l = res[side]
    diff = []
    for k in ('rc', 'stdout', 'stderr'):
        a, b = n.get(k), l.get(k)
        if a == b:
            continue
        al, bl = a.split(b'\n'), b.split(b'\n')
        for j in range(max(len(al), len(bl))):
            x = al[j] if j < len(al) else None; y = bl[j] if j < len(bl) else None
            if x != y:
                diff.append(f'{k} line {j+1}: NCBI={x!r} | LOSAT={y!r}'); break
    print(f'{name} {side}: ' + ('SAME' if not diff else 'DIFF') + f' (ncbi rc {n["rc"].decode()}, losat rc {l["rc"].decode()})')
    for x in diff:
        print('   ' + x[:300])
