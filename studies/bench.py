"""Linux end-to-end benchmark. NCBI BLAST+ is a validation oracle only.

One runner per results directory. The first successful dev output for a format
is the reference. All checks read bytes in place and preserve row order.
The benchmark command's stdout is a regular file, including for split runs.
"""
import contextlib
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import select
import shutil
import subprocess as sp
import tempfile
import time

EXT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score nident positive gaps qlen slen qseq sseq"
FIELDS = ("name query db n aa threads fmt mode rep order limit_mib rc procs wall_ns "
          "hwm_kib anon_kib file_kib ru_kib samples rchar read_bytes bytes lines "
          "sha256 match th cpu_us qps query_sha256 extra env cg_peak cg_kills io_final").split()
STAT = re.compile(rb"^(VmHWM|RssAnon|RssFile):\s+([0-9]+) kB", re.M)


def run_root(cmd, data=None):
    # Only for an optional cgroup test on an isolated runner, never for LOSAT.
    return sp.run(([] if os.geteuid() == 0 else ["sudo", "-n"]) + list(map(str, cmd)),
                  input=data, check=True, capture_output=True)


@contextlib.contextmanager
def limit_group(mib):
    root = Path("/sys/fs/cgroup")
    if (root / "cgroup.controllers").is_file() and "memory" in (root / "cgroup.controllers").read_text().split():
        path = root / f"losat-two-hit-{os.getpid()}-{time.monotonic_ns()}"
        run_root(["mkdir", path])
        try:
            for f, value in [("memory.max", int(mib) * 1048576), ("memory.swap.max", 0)]:
                run_root(["tee", path / f], str(value).encode())
                if int((path / f).read_text()) != value:
                    raise RuntimeError(f"Could not set {f}")
            yield path
        finally:
            run_root(["rmdir", path])
    else:
        raise OSError("cgroup v2 memory controller unavailable")


def monitor(cmd, output, stderr, env, group):
    # pidfd signals exit without wait/reap, so /proc/<pid>/io can be read
    # again from the zombie if available. Polling interval is a requested 1 ms, not exact.
    if group:
        cmd = ["/bin/sh", "-c", 'read -r go || exit 124; exec "$@"', "wait"] + cmd
    with sp.Popen(cmd, stdout=output, stderr=stderr, env=env,
                  stdin=sp.PIPE if group else sp.DEVNULL) as task:
        pid = task.pid
        if group:
            try:
                run_root(["tee", group / "cgroup.procs"], str(pid).encode())
                if str(pid) not in (group / "cgroup.procs").read_text().split():
                    raise RuntimeError("failed to assign child to cgroup")
                task.stdin.write(b"go\n")
            finally:
                task.stdin.close()
        proc = Path(f"/proc/{pid}")
        fd = os.pidfd_open(pid)
        peaks = {key: 0 for key in (b"VmHWM", b"RssAnon", b"RssFile")}
        samples = 0
        io_fd, io_final, io_data = None, 0, b""
        try:
            io_fd = os.open(proc / "io", os.O_RDONLY)
        except OSError:
            pass
        try:
            while True:
                try:
                    s = STAT.findall((proc / "status").read_bytes())
                    if s:
                        for key, val in s:
                            peaks[key] = max(peaks[key], int(val))
                        samples += 1
                except (FileNotFoundError, ProcessLookupError):
                    break
                if io_fd is not None:
                    try:
                        io_data = os.pread(io_fd, 512, 0) or io_data
                    except OSError:
                        pass
                if select.select([fd], [], [], .001)[0]:
                    break
            # Wait for a zombie without reaping, including after a short run.
            os.waitid(os.P_PID, pid, os.WEXITED | os.WNOWAIT)
            if io_fd is not None:
                try:
                    final = os.pread(io_fd, 512, 0)
                    if final:
                        io_data, io_final = final, 1
                except OSError:
                    pass
            stat = dict(line.split(": ", 1) for line in io_data.decode().splitlines())
            _, status, usage = os.wait4(pid, 0)
            task.returncode = os.waitstatus_to_exitcode(status)
        finally:
            os.close(fd)
            if io_fd is not None:
                os.close(io_fd)
        return dict(rc=task.returncode, hwm_kib=peaks[b"VmHWM"], anon_kib=peaks[b"RssAnon"],
                    file_kib=peaks[b"RssFile"], samples=samples, io_final=io_final, ru_kib=usage.ru_maxrss,
                    rchar=int(stat.get("rchar", -1)), read_bytes=int(stat.get("read_bytes", -1)),
                    cpu_us=round((usage.ru_utime + usage.ru_stime) * 1e6))


def pieces(query, root):
    # Time these splits and all CLI launches. Never reorder inputs or outputs.
    with query.open("rb") as src:
        records = 0
        part = root / "split.faa"
        buf = bytearray()
        for line in src:
            if line.startswith(b">"):
                if records == 32:
                    part.write_bytes(buf)
                    yield part
                    buf.clear()
                    records = 0
                records += 1
            buf += line
        if records:
            part.write_bytes(buf)
            yield part


def check(path, base):
    digest = hashlib.sha256()
    lines = 0
    ok = True
    with path.open("rb") as src, base.open("rb") if base else contextlib.nullcontext() as ref:
        while block := src.read(1 << 20):
            digest.update(block)
            lines += block.count(b"\n")
            if ref and block != ref.read(len(block)):
                ok = False
        if ref and ref.read(1):
            ok = False
    return dict(bytes=path.stat().st_size, lines=lines, sha256=digest.hexdigest(),
                match=int(ok) if base else "")


def save_difference(folder, base, result, query, db, args, programs, env, db_fasta):
    """First unequal row, then try the affected query alone against the same DB.
    If successful, also try just that query and the affected subject(s). Retain
    the first reduced case only if the discrepancy is still observable.
    """
    folder.mkdir(parents=True, exist_ok=True)
    with base.open("rb") as a, result.open("rb") as b:
        line = 0
        while True:
            left, right = a.readline(), b.readline()
            line += 1
            if left != right:
                break
            if not left:
                raise AssertionError("empty mismatch")
    info = dict(row=line, reference=left.decode(errors="replace"), test=right.decode(errors="replace"),
                args=args, db=str(db), programs=programs, query=str(query))
    (folder / "first.json").write_text(json.dumps(info, indent=2))
    print("DIFF", folder.name, line, repr(left[:220]), repr(right[:220]), flush=True)

    def extract(src, dst, ids):
        active = False
        with Path(src).open("rb") as full, dst.open("wb") as small:
            for seq in full:
                if seq.startswith(b">"):
                    active = seq[1:].split()[0] in ids
                if active:
                    small.write(seq)
        return dst.stat().st_size > 0

    for i, qid in enumerate(dict.fromkeys(x.split(b"\t")[0] for x in (left, right) if x)):
        q = folder / f"query{i}.faa"
        if not extract(query, q, [qid]):
            continue
        for tag in ("db", "subject"):
            if tag == "db":
                source = ["-db", str(db)]
            else:
                dst = folder / f"subject{i}.faa"
                sids = {x.split(b"\t")[1] for x in (left, right) if b"\t" in x}
                if not db_fasta or not extract(db_fasta, dst, sids):
                    continue
                source = ["-subject", str(dst)]
            res = [sp.run(p + ["-query", str(q)] + source + args, env=env, capture_output=True)
                   for p in programs]
            diff = all(not r.returncode for r in res) and res[0].stdout != res[1].stdout
            print("REDUCE", folder.name, qid, tag, int(diff), flush=True)
            if diff:
                for label, item in zip(("dev", "test"), res):
                    (folder / f"{i}.{tag}.{label}.tsv").write_bytes(item.stdout)


class Study:
    def __init__(self, dev, trial, out="results"):
        self.dev, self.trial = str(Path(dev).resolve(strict=True)), str(Path(trial).resolve(strict=True))
        self.out = Path(out)
        self.out.mkdir(exist_ok=True, parents=True)
        self.log = self.out / "trials.csv"
        if not self.log.exists():
            self.emit(dict(zip(FIELDS, FIELDS)))
        else:
            print("BENCH " + ",".join(FIELDS), flush=True)

    def emit(self, row):
        buf = io.StringIO()
        csv.DictWriter(buf, FIELDS, lineterminator="\n").writerow(row)
        with self.log.open("a") as out:
            out.write(buf.getvalue())
        print("BENCH " + buf.getvalue().rstrip("\n"), flush=True)

    def run(self, name, query, db, threads=4, reps=5, modes=("dev","off","force","auto","split32"),
            formats=("6",), extra=(), warmup=True, limit_mib=None, env=None, db_fasta=None):
        query = Path(query)
        qdata = query.read_bytes()
        n = sum(s.startswith(b">") for s in qdata.splitlines())
        aa = sum(len(s.strip()) for s in qdata.splitlines() if not s.startswith(b">"))
        qsum = hashlib.sha256(qdata).hexdigest()
        del qdata
        assert n > 0 and modes and ("dev" not in modes or modes[0] == "dev")
        rows = []
        for fmt in formats:
            args = ["-num_threads", str(threads), "-outfmt", EXT if fmt == "ext" else str(fmt)] + list(map(str, extra))
            with tempfile.TemporaryDirectory(prefix="two-hit-") as folder:
                root = Path(folder)
                base = None
                for rep in range(0 if warmup else 1, reps+1):
                    offset = (rep if warmup else rep-1) % len(modes)
                    for order, mode in enumerate(modes[offset:] + modes[:offset]):
                        program = [self.dev if mode in ("dev", "split32") else self.trial, "blastp"]
                        if mode == "ncbi":
                            program = ["blastp"]
                        flags = dict(os.environ, **(env or {}))
                        flags["LOSAT_TWO_HIT"] = mode if mode in ("force", "auto") else "off"
                        tag = f"{name}.t{threads}.{fmt}.{mode}.r{rep}" + (f".mem{limit_mib}" if limit_mib else "")
                        result, err = root / "out", root / "err"
                        parts = []
                        mem = {}
                        with contextlib.ExitStack() as stack:
                            if limit_mib:
                                try:
                                    group = stack.enter_context(limit_group(limit_mib))
                                except (OSError, RuntimeError, sp.CalledProcessError) as ex:
                                    print("CGROUP_SKIP", tag, repr(ex), str(getattr(ex, "stderr", ""))[:200], flush=True)
                                    return rows
                            else:
                                group = None
                            start = time.perf_counter_ns()
                            with result.open("wb") as output, err.open("wb") as stderr:
                                for piece in (pieces(query, root) if mode == "split32" else [query]):
                                    cmd = program + ["-query", str(piece), "-db", str(db)] + args
                                    parts.append(monitor(cmd, output, stderr, flags, group))
                                    if parts[-1]["rc"]:
                                        break
                            elapsed = time.perf_counter_ns() - start
                            if group:
                                events = dict(s.split() for s in (group / "memory.events").read_text().splitlines())
                                peak = group / "memory.peak"
                                mem = dict(cg_peak=int(peak.read_text()) if peak.exists() else "", cg_kills=int(events["oom_kill"]))
                        errs = err.read_text(errors="replace").splitlines()
                        rc = parts[-1]["rc"]
                        if env or rc:
                            shutil.copyfile(err, self.out / (tag + ".stderr"))
                            for line in errs[:500 if env else 10]:
                                print("METRIC", tag, line, flush=True)
                        m = dict(name=name, query=query.name, db=Path(db).name, n=n, aa=aa,
                                 threads=threads, fmt=fmt, mode=mode, rep=rep, order=order,
                                 limit_mib=limit_mib or "", rc=rc, procs=len(parts), io_final=min(p["io_final"] for p in parts), wall_ns=elapsed,
                                 qps=round(n*1e9/elapsed, 5) if not rc else "", query_sha256=qsum,
                                 extra=" ".join(map(str, extra)), env=json.dumps(env or {},sort_keys=True),
                                 th="|".join(x[3:] for x in errs if x.startswith("TH ")), **mem)
                        for k in ("hwm_kib","anon_kib","file_kib","ru_kib"):
                            m[k] = max(p[k] for p in parts) if all(p["samples"] for p in parts) else ""
                        for k in ("samples","rchar","read_bytes","cpu_us"):
                            m[k] = sum(p[k] for p in parts) if all(p[k] >= 0 for p in parts) else ""
                        m.update(check(result, base))
                        if rc:
                            m["match"] = ""
                        elif mode == "dev" and base is None:
                            base = root / "dev"
                            result.rename(base)
                            m["match"] = "ref"
                        self.emit(m)
                        rows.append(m)
                        if m["match"] == 0:
                            target = self.out / f"diff-{name}.t{threads}.{fmt}.{mode}"
                            if not target.exists():
                                save_difference(target, base, result, query, db, args,
                                                [[self.dev,"blastp"], program], flags, db_fasta)
        return rows
