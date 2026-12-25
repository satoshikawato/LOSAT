#!/usr/bin/env python3
"""Measure the experimental search API on Linux, using only repository data.

From the repository root, run after building both release executables:
  python3 scripts/session_bench.py --losat LOSAT/target/release/losat \
    --probe LOSAT/target/release/examples/session_probe

Each process handles the same ordered requests once. The warmup single process
supplies the byte reference, not an independent NCBI oracle. One process per
mode warms the OS cache before three rotated, retained repetitions. Warmup
measurements are discarded but their outputs must also match. Each SESSION
line carries JSON. Search wall and CPU times are from the probe. Memory peaks
cover the process lifetime; RssAnon is sampled and can miss short peaks.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import tempfile
import time

TESTS = Path(__file__).resolve().parents[1] / "LOSAT/tests"
DATA = TESTS / "db_search"
FASTA = TESTS / "fasta"
GENOMES = ("AP027131", "AP027132", "AP027133", "AP027078", "NZ_CP006932")
THREADS = 2
MODES = ("single", "batch", "reuse", "session", "whole")
# Fixed eight-query policy plus a predeclared sweep. The two stress
# cases retain the 8 MiB policy and test wider groups separately.
MODES += ("q2", "q4", "q16")
STRESS_MODES = MODES + ("q8", "q32", "shared")
PARTS = ("outfmt6", "meta", "diag")
PROBE_FIELDS = (
    "wall_ns cpu_ns peak_rss_kib internal_peak_anon_kib records groups actual_opens "
    "cache_hits batch_reader_calls records_in_batch_reads total_read_calls "
    "total_read_bytes hsp_count thread_pools high_estimated_bytes oversize_count "
    "prelim_walks profile_lookups"
).split()
FIELDS = PROBE_FIELDS + ["proc_hwm_kib", "proc_anon_kib", "polls", "rss_kib", "anon_kib"]
SUMMARY = ["wall_ns", "cpu_ns", "rss_kib", "anon_kib"]
STATUS = re.compile(rb"^(VmHWM|RssAnon):\s*(\d+) kB", re.M)


def log(kind, **info):
    print("SESSION", json.dumps(dict(kind=kind, **info), separators=(",", ":")), flush=True)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_fasta(path):
    return ["".join(record.splitlines()[1:]).upper()
            for record in path.read_text().split(">")[1:]]


def write_fasta(path, records, prefix):
    with path.open("w", encoding="ascii") as stream:
        for i, seq in enumerate(records):
            stream.write(f">{prefix}{i:04d}\n{seq}\n")
    return digest(path.read_bytes())


def fragments(records, width, count=16):
    """Evenly spaced distinct central windows in the fixture's original order."""
    windows = {}
    for seq in records:
        if len(seq) >= width:
            start = (len(seq) - width) // 2
            windows[seq[start:start + width]] = None
    windows = list(windows)
    if len(windows) < count:
        raise ValueError(f"only {len(windows)} distinct windows of length {width}")
    return [windows[i * len(windows) // count] for i in range(count)]


def fixtures():
    proteins, tiles = [], []
    for genome in GENOMES:
        proteins.extend(read_fasta(FASTA / (genome + ".faa")))
        for seq in read_fasta(FASTA / (genome + ".fasta")):
            tiles.extend(seq[i:i + 4096] for i in range(0, len(seq), 4096))
    # Shorter, paired database for the two translated-subject workloads.
    first_aa = read_fasta(FASTA / (GENOMES[0] + ".faa"))
    first_nt = read_fasta(FASTA / (GENOMES[0] + ".fasta"))[0]
    translated = [first_nt[i:i + 4096] for i in range(0, len(first_nt), 4096)]
    subjects = {"protein": ("prot", proteins), "nucleotide": ("nucl", tiles),
                "translated": ("nucl", translated)}
    cases = {}

    def add(name, program, db, records, *args):
        cases[name] = (program, db, records, list(args))

    for task in ("blastn", "blastn-short", "megablast", "dc-megablast", "rmblastn"):
        add(task, "blastn", "nucleotide", fragments(tiles, 24 if task == "blastn-short" else 240),
            "-task", task)
    for task in ("blastp", "blastp-short", "blastp-fast"):
        add(task, "blastp", "protein", fragments(proteins, 20 if task == "blastp-short" else 120),
            "-task", task)
    for task in ("blastx", "blastx-fast"):
        add(task, "blastx", "protein", fragments(tiles, 240), "-task", task)
    for task in ("tblastn", "tblastn-fast"):
        add(task, "tblastn", "translated", fragments(first_aa, 80), "-task", task)
    add("tblastx", "tblastx", "translated", fragments(translated, 150))

    psi = fragments(read_fasta(FASTA / "PajaWSV.faa"), 120)
    add("psiblast", "psiblast", "paja", psi)
    add("psiblast-2", "psiblast", "paja", psi, "-num_iterations", "2")
    # Related (overlapping) requests are intentional for PHI and DELTA.
    # Keep the first P-loop in every PHI request.
    tk = read_fasta(FASTA / "psiblast/tk.faa")[0]
    add("phiblast", "psiblast", "paja", [tk[i:] for i in range(16)],
        "--session-phi", str(TESTS / "fixtures/phi/ploop.pat"), "-num_iterations", "1")
    serpin = read_fasta(DATA / "delta/q_serpin.faa")[0]
    add("deltablast", "deltablast", "dbs", [serpin[i:] for i in range(0, 128, 8)],
        "-rpsdb", str(DATA / "delta/deltatest"))
    add("rpsblast", "rpsblast", "rps_mini", read_fasta(FASTA / "rps/q40.faa")[:16],
        "-comp_based_stats", "0")
    add("rpstblastn", "rpstblastn", "rps_mini", read_fasta(FASTA / "rps/nq.fna"),
        "-comp_based_stats", "0")
    add("blastn-stress", "blastn", "nucleotide", fragments(tiles, 768, 64), "-task", "blastn")
    add("blastp-stress", "blastp", "protein", fragments(proteins, 300, 64), "-task", "blastp")
    return subjects, cases


def db_stats(prefix):
    """OID and letter denominators from these single-volume v4/v5 fixtures."""
    index = next(p for p in (prefix.with_suffix(".pin"), prefix.with_suffix(".nin"))
                 if p.is_file())
    data = index.read_bytes()

    def u32(offset):
        return int.from_bytes(data[offset:offset + 4], "big")

    version = u32(0)
    if version not in (4, 5):
        raise ValueError(f"unexpected database version for {index}")
    pos = 12 if version == 5 else 8
    for _ in range(3 if version == 5 else 2):
        pos += 4 + u32(pos)
    oids = u32(pos)
    letters = int.from_bytes(data[pos + 4:pos + 12], "little")
    if not oids or not letters:
        raise ValueError(f"empty database {prefix}")
    return dict(db=prefix.name, version=version, oids=oids, letters=letters,
                index_sha256=digest(data))


def database(key, subjects, folder, env, losat):
    info = {}
    if key in subjects:
        dbtype, records = subjects[key]
        source = folder / (key + ".fa")
        prefix = folder / key
        info["fasta_sha256"] = write_fasta(source, records, "s")
        cmd = [losat, "makeblastdb", "-in", str(source), "-dbtype", dbtype,
               "-blastdb_version", "4", "-out", str(prefix)]
        start = time.perf_counter_ns()
        build = subprocess.run(cmd, cwd=folder, env=env, capture_output=True, timeout=90)
        info.update(command=cmd, build_ns=time.perf_counter_ns() - start)
        if build.returncode:
            raise RuntimeError((build.stdout + build.stderr)[-600:].decode(errors="replace"))
        stats = db_stats(prefix)
        if (stats["oids"], stats["letters"]) != (len(records), sum(map(len, records))):
            raise ValueError(f"built database does not match FASTA: {key}")
    else:
        if key == "rps_mini":
            prefix = folder / key
            for source in sorted((DATA / "rps").glob("rps_mini.*.gz")):
                (folder / source.stem).write_bytes(gzip.decompress(source.read_bytes()))
        elif key == "dbs":
            prefix = DATA / "delta/dbs"
            info["rpsdb"] = db_stats(DATA / "delta/deltatest")
        else:
            prefix = DATA / "paja"
        stats = db_stats(prefix)
        info["fixture"] = str(prefix)
    log("db", **stats, **info)
    return prefix, stats["oids"]


def run_process(cmd, folder, env):
    # No PIPE: an unexpected stream of diagnostics cannot block the child.
    hwm = anon = polls = 0
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        with subprocess.Popen(cmd, stdout=stdout, stderr=stderr, cwd=folder, env=env) as proc:
            status = Path(f"/proc/{proc.pid}/status")
            deadline = time.monotonic() + 90
            try:
                while proc.poll() is None:
                    if time.monotonic() > deadline:
                        raise TimeoutError("search exceeded 90 s")
                    try:
                        values = dict(STATUS.findall(status.read_bytes()))
                    except (FileNotFoundError, ProcessLookupError):
                        continue
                    if b"RssAnon" in values:
                        hwm = max(hwm, int(values[b"VmHWM"]))
                        anon = max(anon, int(values[b"RssAnon"]))
                        polls += 1
                    time.sleep(0.001)
            finally:
                if proc.poll() is None:
                    proc.kill()
        stdout.seek(0)
        stderr.seek(0)
        tokens = stdout.read().split()
        if proc.returncode or tokens[:1] != [b"SAMPLE"] or len(tokens) != 1 + len(PROBE_FIELDS):
            detail = stderr.read()[-500:].decode(errors="replace")
            raise RuntimeError(f"probe exit {proc.returncode}, stdout {tokens[:20]!r}, {detail}")
    sample = list(map(int, tokens[1:]))
    if min(sample) < 0 or not sample[0]:
        raise ValueError("invalid probe metrics")
    return sample + [hwm, anon, polls, max(hwm, sample[2]), max(anon, sample[3])]


def benchmark(name, case, db, oids, probe, folder, env):
    program, _, records, extra = case
    stress = name.endswith("-stress")
    modes = STRESS_MODES if stress else MODES
    max_records, budget = (4, 8192) if stress else (8, 65536)
    if len(records) != (64 if stress else 16) or len(set(records)) != len(records):
        raise ValueError(f"unexpected or duplicate requests in {name}")
    query = folder / "queries.fa"
    sha = write_fasta(query, records, "q")
    log("case", name=name, program=program, db=db.name, oids=oids, extra=extra,
        records=len(records), letters=sum(map(len, records)), query_sha256=sha,
        max_records=max_records, budget_kib=budget)
    reference = None
    bulk_reference = None
    rows = {mode: [] for mode in modes}
    matches = {mode: [0] * len(PARTS) for mode in modes}
    errors = 0
    for rep in range(4):
        for mode in modes[rep:] + modes[:rep]:
            output = folder / f"{name}.{mode}.{rep}"
            paths = [output, Path(str(output) + ".meta"), Path(str(output) + ".diag")]
            route, cap, kib = mode, max_records, budget
            if mode.startswith("q"):
                route, cap, kib = "session", int(mode[1:]), 65536
            cmd = [probe, route, program, str(db), str(query), str(output), str(THREADS),
                   str(cap), str(kib), *extra]
            try:
                sample = run_process(cmd, folder, env)
                if sample[4] != len(records):
                    raise ValueError(f"probe counted {sample[4]} requests")
                if program in ("rpstblastn", "rpsblast") and (sample[16] or not sample[17]):
                    raise ValueError(f"{program} did not reach the profile engine: {sample[16:]}")
                parts = [p.read_bytes() for p in paths]
                if reference is None:
                    if not parts[0] or not parts[1]:
                        raise ValueError("empty reference report or metadata")
                    reference = parts
                    log("reference", name=name, bytes=list(map(len, parts)),
                        sha256=list(map(digest, parts)), hsps=sample[12])
                # The original multi-record call is a different reference.
                # Keep its divergences from independent calls in the log and
                # require the session to reproduce each request shape exactly.
                if mode == "batch" and bulk_reference is None:
                    bulk_reference = parts
                    log("bulk_reference", name=name, bytes=list(map(len, parts)),
                        sha256=list(map(digest, parts)), hsps=sample[12],
                        same_as_single=[a == b for a, b in zip(parts, reference)])
                    for part, current, expected in zip(PARTS, parts, reference):
                        if current != expected:
                            first = next((j for j, (a, b) in enumerate(zip(current, expected)) if a != b),
                                         min(len(current), len(expected)))
                            log("grouping_difference", name=name, part=part, offset=first,
                                single=expected[max(0, first - 24):first + 54].decode(errors="replace"),
                                batch=current[max(0, first - 24):first + 54].decode(errors="replace"))
                expected_parts = bulk_reference if mode in ("batch", "whole") else reference
                if expected_parts is None:
                    raise ValueError("no valid multi-record reference")
                for i, (current, expected) in enumerate(zip(parts, expected_parts)):
                    if current == expected:
                        matches[mode][i] += 1
                    else:
                        errors += 1
                        first = next((j for j, (a, b) in enumerate(zip(current, expected)) if a != b),
                                     min(len(current), len(expected)))
                        log("mismatch", name=name, mode=mode, rep=rep, part=PARTS[i],
                            offset=first, bytes=len(current), sha256=digest(current),
                            expected=expected[max(0, first - 24):first + 54].decode(errors="replace"),
                            actual=current[max(0, first - 24):first + 54].decode(errors="replace"))
                if rep:
                    rows[mode].append(sample)
            except (OSError, ValueError, RuntimeError) as exc:
                if reference is None:
                    raise
                errors += 1
                log("error", name=name, mode=mode, rep=rep, error=str(exc))
                if rep:
                    rows[mode].append(None)
            finally:
                for path in paths:
                    path.unlink(missing_ok=True)
    for mode, samples in rows.items():
        stats = []
        if all(samples):
            for metric in SUMMARY:
                lo, med, hi = sorted(s[FIELDS.index(metric)] for s in samples)
                stats.append([med, lo, hi])
        log("result", name=name, mode=mode, reference="batch" if mode in ("batch", "whole") else "single",
            matches=matches[mode], samples=samples, stats=stats)
    return errors


def main(folder):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--losat", type=Path, required=True)
    parser.add_argument("--probe", type=Path, required=True)
    parser.add_argument("--case", action="append", help="run only this named case (repeatable)")
    args = parser.parse_args()
    losat = str(args.losat.resolve(strict=True))
    probe = str(args.probe.resolve(strict=True))
    if not Path("/proc/self/status").is_file():
        parser.error("Linux procfs is required")
    subjects, cases = fixtures()
    selected = args.case or list(cases)
    for case in selected:
        if case not in cases:
            parser.error(f"unknown case {case}; available: {', '.join(cases)}")
    env = {k: os.environ[k] for k in ("PATH", "LD_LIBRARY_PATH", "RUST_MIN_STACK") if k in os.environ}
    env.update(HOME=str(folder), TMPDIR=str(folder), LC_ALL="C", NCBI_DONT_USE_NCBIRC="1",
               NCBI_DONT_USE_LOCAL_CONFIG="1")
    cpu = next((s.partition(":")[2].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
                if s.startswith("model name")), platform.processor())
    version = subprocess.check_output([losat, "--version"], cwd=folder, env=env, text=True,
                                      stderr=subprocess.STDOUT).strip()
    log("environment", cpu=cpu, cpus=os.cpu_count(), os=platform.platform(), version=version,
        python=platform.python_version(), commit=os.getenv("GITHUB_SHA"), threads=THREADS,
        probe_sha256=digest(Path(probe).read_bytes()), losat_sha256=digest(Path(losat).read_bytes()))
    log("schema", modes=MODES, stress_modes=STRESS_MODES, warmups=1, retained=3,
        fields=FIELDS, stats=SUMMARY, sweep_budget_kib=65536,
        stat_order=["median", "min", "max"], matches=PARTS, matches_expected=[4, 4, 4])
    databases = {}
    failures = []
    for name in selected:
        case = cases[name]
        key = case[1]
        try:
            if key not in databases:
                databases[key] = database(key, subjects, folder, env, losat)
            db, oids = databases[key]
            if benchmark(name, case, db, oids, probe, folder, env):
                failures.append(name)
        except (OSError, ValueError, RuntimeError, StopIteration, subprocess.SubprocessError) as exc:
            log("error", name=name, error=repr(exc))
            failures.append(name)
    log("end", cases=len(selected), failures=failures)
    return int(bool(failures))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="losat-session-") as directory:
        raise SystemExit(main(Path(directory).resolve()))
