#!/usr/bin/env python3
"""Compare two LOSAT builds on deterministic synthetic -subject searches.

    python3 scripts/xdrop_compare.py BASE TRIAL [--capture EMPTY_DIR]

Use equivalent build profiles. Optional sampling needs the diagnostics feature
on BASE. This compares builds against each other, not against an NCBI oracle.
"""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import tempfile
import time


FIELDS = ("6 qseqid sseqid qstart qend sstart send qframe sframe score bitscore "
          "evalue length nident mismatch gapopen gaps btop qseq sseq")
# Arbitrary letters encoded so the same synthetic cases exercise both translated searches.
CODON = dict(zip("ACDEFGHIKLMNPQRSTVWY",
                 "GCT TGC GAT GAA TTC GGA CAC ATT AAA CTT ATG AAT CCG CAA "
                 "CGT TCT ACT GTT TGG TAC".split()))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fixtures(folder):
    rng = random.Random(81357)

    def letters(n):
        return "".join(rng.choice(tuple(CODON)) for _ in range(n))

    def variant(seq, i):
        out = "".join(letters(1) if rng.randrange(9) == 0 else x for x in seq)
        # Both gap directions. Repeated letters allow several equivalent placements.
        p = 100 + i % 3
        return out[:p] + out[p:p+2] + out[p:320] + out[323:]

    short = [letters(n) for n in (31, 32, 33, 63, 64, 65)]
    long = letters(512)
    queries = short + [long] + [variant(long, i) for i in range(23)]
    subjects = short + [long, long] + [variant(long, i) for i in range(28)]
    for label, seqs in (("q", queries), ("s", subjects)):
        for kind in ("aa", "nt"):
            data = []
            for i, seq in enumerate(seqs):
                if kind == "nt":
                    seq = "".join(CODON[x] for x in seq)
                    # Include the opposite strand, preserving a pair of identical subjects.
                    if i % 5 == 0:
                        seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                data.append(f">{label}{i}\n{seq}\n")
            path = folder / f"{label}.{kind}"
            raw = "".join(data).encode("ascii")
            path.write_bytes(raw)
            print("input", path.name, len(seqs), sha(raw))


def run(binary, args, env, folder):
    start = time.perf_counter_ns()
    result = subprocess.run([binary, *args], cwd=folder, env=env, capture_output=True,
                            timeout=45, check=False)
    elapsed_ms = (time.perf_counter_ns() - start) / 1e6
    if result.returncode != 0 or not result.stdout:
        raise RuntimeError(f"{binary} {args} exit={result.returncode} "
                           f"bytes={len(result.stdout)} stderr={result.stderr[:800]!r}")
    return (result.stdout, result.stderr), elapsed_ms


def compare(label, expected, actual):
    for name, a, b in zip(("stdout", "stderr"), expected, actual):
        if a != b:
            pos = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y),
                       min(len(a), len(b)))
            raise RuntimeError(f"{label} {name} differs at byte {pos}: "
                               f"{a[pos:pos+60]!r} vs {b[pos:pos+60]!r}")


def summary(times):
    return (f"{statistics.median(times):.3f} [{min(times):.3f},{max(times):.3f}] "
            f"raw=" + ",".join(f"{value:.3f}" for value in times))


def benchmark(binaries, folder, capture):
    fixtures(folder)
    clean = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")}
    clean.update(LC_ALL="C", TZ="UTC")
    narrow = ({"LOSAT_X_DPNEON2": "0"} if platform.machine().lower() in ("aarch64", "arm64")
              else {"LOSAT_X_DPNOAVX": "1"})
    no8 = {"LOSAT_X_DPNO8": "1"}
    cases = [
        ("blastn", "nt", "nt", ["-task", "blastn"]),
        ("blastp", "aa", "aa", []),
        ("blastx", "nt", "aa", []),
        ("tblastn", "aa", "nt", []),
    ]
    print("wall ms, median [min,max], 3 retained pairs after 1 warmup per binary")
    for program, q, s, options in cases:
        args = [program, "-query", "q." + q, "-subject", "s." + s, *options,
                "-outfmt", FIELDS, "-num_threads"]
        modes = [("default", 1, {})]
        if program in ("blastn", "blastp"):
            modes += [("no8", 1, no8), ("narrow", 1, narrow),
                      ("narrow-no8", 1, {**narrow, **no8}), ("pool", 2, {})]
        canonical = None
        for mode, threads, switches in modes:
            label = f"{program}/{mode}"
            argv = [*args, str(threads)]
            env = {**clean, **switches}
            reference, _ = run(binaries[0], argv, env, folder)
            compare(label, reference, run(binaries[1], argv, env, folder)[0])
            rows = [line.split(b"\t") for line in reference[0].splitlines()]
            if any(len(row) != len(FIELDS.split()) - 1 for row in rows):
                raise RuntimeError(f"{label}: unexpected report format")
            gapped = sum(int(row[14]) > 0 for row in rows)
            if not gapped:
                raise RuntimeError(f"{label}: no gapped HSPs")
            if canonical is None:
                canonical = reference
                if capture:
                    # Separate baseline process. Sampling must not enter any measured run.
                    sample_env = {**env, "LOSAT_X_DPCAPTURE": str(capture),
                                  "LOSAT_X_DPCAPTURE_EVERY": "7"}
                    before = set(capture.glob("*.xdp"))
                    output, _ = run(binaries[0], argv, sample_env, folder)
                    compare(label + "/capture", reference, output)
                    new = set(capture.glob("*.xdp")) - before
                    size = sum(f.stat().st_size for f in new)
                    if not size:
                        raise RuntimeError(f"{label}: no DP samples, check --features diagnostics")
                    print("capture", program, len(new), "files", size, "bytes")
            else:
                # Thread diagnostics can vary by mode. Compare reports between modes
                # and both streams between builds of the same mode.
                compare(label + "/default", canonical[:1], reference[:1])
            times = [[], []]
            for order in ((1, 0), (0, 1), (1, 0)):
                for i in order:
                    actual, ms = run(binaries[i], argv, env, folder)
                    compare(label, reference, actual)
                    times[i].append(ms)
            ratio = statistics.median(times[1]) / statistics.median(times[0])
            print(f"{label} rows={len(rows)} gapped={gapped} stdout={sha(reference[0])} "
                  f"stderr={sha(reference[1])} base={summary(times[0])} "
                  f"trial={summary(times[1])} trial/base={ratio:.5f}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("--capture", type=Path)
    args = parser.parse_args()
    binaries = [p.resolve(strict=True) for p in (args.base, args.trial)]
    if binaries[0].samefile(binaries[1]):
        parser.error("expected two separate binaries")
    capture = args.capture.resolve() if args.capture else None
    if capture:
        capture.mkdir(parents=True, exist_ok=True)
        if any(capture.iterdir()):
            parser.error("--capture needs an empty directory")
    print("host", platform.machine(), "python", platform.python_version())
    for name, path in zip(("base", "trial"), binaries):
        print(name, path, sha(path.read_bytes()))
    with tempfile.TemporaryDirectory(prefix="xdrop-") as temp:
        benchmark(binaries, Path(temp), capture)


if __name__ == "__main__":
    main()
