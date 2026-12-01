#!/usr/bin/env python3
"""Read-set guard: the files a LOSAT run opens to read are the files its `-logfile` check refuses.

No NCBI counterpart: this checks LOSAT's own refusal (line WQA D23, Owner decision Q-D23=A of
2026-11-24: a `-logfile` naming a file the run reads is refused), not ported behavior. The refusal
predicts the run's reads (LOSAT/src/report/log_inputs.rs, collect_run_inputs and the database
files it resolves) with code apart from the code that opens them, so a read the prediction misses
lets `-logfile` append into an input (line WQA D19b, D40, D41), and a prediction of a file the
run never opens refuses a command NCBI runs (D26, D35).

For each row of readset_guard_rows.tsv, in a fresh copy of a corpus that the binary itself builds
(databases with hash indexes, an alias, lists, counts, a PSSM, a strategy, an archive) and copies of
test data (a taxdb, a domain database, profiles, an rpsblast archive and CDD data), the row runs once under
`strace -f -y -e trace=open,openat,openat2`; the files of the corpus it opened without O_WRONLY,
O_DIRECTORY or O_PATH are its reads. Then the row runs once per regular file F of the corpus with
`-logfile F` added, and F counts as predicted when the run is refused for it. A read not predicted
is a leak; a predicted file not read is an over-prediction, allowed only by readset_guard_allow.tsv,
whose rows cite the condition under which NCBI reads the file. A row's `known` column lists the
findings an open item owns (`leak:PATH@ITEM`, `over:PATH@ITEM`); the guard fails when a row's
findings differ from it, so the item that fixes one removes it (Linux only: strace).

Usage:
  readset_guard.py --losat BIN --out DIR [--jobs N] [--rows GLOB]
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import fnmatch
import os
import random
import re
import resource
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent
ROWS = TESTS / "readset_guard_rows.tsv"
ALLOW = TESTS / "readset_guard_allow.tsv"
TAXDB = TESTS / "seqdb/taxdb/good"
DELTA = TESTS / "db_search/delta"
PROFILES = TESTS / "fixtures/makeprofiledb/in"
RPSBPROC = TESTS / "fixtures/rpsbproc"
REFUSED = b"that is also an input file read by this run"
OPEN_RE = re.compile(r"^(?:\d+ +)?(?:open|openat|openat2)\((.*)\) += (\d+)<(.*)>$")
UNFINISHED = " <unfinished ...>"
RESUMED_RE = re.compile(r"^(\d+) +<\.\.\. (?:open|openat|openat2) resumed>(.*)$")

# The corpus, built in order by the binary under test (`DIR: words` runs in DIR of the corpus).
SETUP = [
    "makeblastdb -dbtype nucl -in n.fa -out n5 -parse_seqids -hash_index -taxid_map nmap.txt",
    "makeblastdb -dbtype nucl -in n.fa -out n4 -parse_seqids -blastdb_version 4",
    "makeblastdb -dbtype prot -in p.fa -out p5 -parse_seqids -hash_index -taxid_map pmap.txt",
    "dbs: makeblastdb -dbtype prot -in ../p.fa -out d5 -parse_seqids",
    "makeblastdb -dbtype nucl -in n.fa -out h4 -parse_seqids -blastdb_version 4",
    "blastdb_aliastool -dblist n5 -dbtype nucl -out na -title na",
    "dbs: blastdb_aliastool -dblist d5 -dbtype prot -out da -title da",
    "windowmasker -mk_counts -in n.fa -out wm.counts -sformat obinary",
    "psiblast -db p5 -query pq.fa -num_iterations 2 -out_pssm q.pssm",
    "blastn -db n5 -query nq.fa -export_search_strategy s.asn",
    "blastn -db n5 -query nq.fa -outfmt 11 -out a.asn",
]


def write_inputs(root: Path) -> None:
    rng = random.Random(5)
    nucl = ["".join(rng.choice("ACGT") for _ in range(600)) for _ in range(12)]
    prot = ["".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(200)) for _ in range(12)]
    files = {
        "n.fa": "".join(f">gnl|x|n{i} nucl {i}\n{s}\n" for i, s in enumerate(nucl)),
        "p.fa": "".join(f">gnl|x|p{i} prot {i}\n{s}\n" for i, s in enumerate(prot)),
        "nq.fa": f">q\n{nucl[3][100:400]}\n",
        "pq.fa": f">q\n{prot[3][20:150]}\n",
        "nm.fa": f">m\n{nucl[4][:60]}{nucl[4][60:120].lower()}\n",
        "nmap.txt": "".join(f"gnl|x|n{i} 9606\n" for i in range(12)),
        "pmap.txt": "".join(f"gnl|x|p{i} 9606\n" for i in range(12)),
        "nids.txt": "gnl|x|n3\n",
        # blastdb_aliastool -seqidlist finds a version 5 sequence by its LMDB form only (NCBI 2.17.0:
        # "No seqs in SEQIDLIST were found" for gnl|x|n3, exit 2).
        "ids5.txt": "x:n3\n",
        "gis.txt": "1\n2\n",
        "fa.list": "n.fa\n",
        ".ncbirc": "[BLAST]\n",
    }
    (root / "dbs").mkdir()
    for name, text in files.items():
        (root / name).write_text(text)
    for name in ("taxdb.bti", "taxdb.btd"):
        shutil.copyfile(TAXDB / name, root / name)
    # NCBI 2.17.0's unit-test domain database (README.md there), for deltablast and the RPS searches.
    for path in sorted(DELTA.glob("deltatest.*")):
        shutil.copyfile(path, root / path.name)
    (root / "in").mkdir()
    for name in ("l_p3.lst", "pc.smp", "pe.smp", "pf.smp"):
        shutil.copyfile(PROFILES / name, root / "in" / name)
    shutil.copytree(RPSBPROC / "data", root / "data")
    shutil.copyfile(RPSBPROC / "arch/three.asn", root / "three.asn")


def env_for(root: Path) -> dict[str, str]:
    return {"HOME": str(root), "PATH": "/usr/bin:/bin", "LC_ALL": "C"}


def limits() -> None:
    # A run that appends its log to its own input can read it back without end (NCBI 2.17.0: 10 GiB
    # in 5 min); stop such a run at 64 MiB of file.
    resource.setrlimit(resource.RLIMIT_FSIZE, (64 << 20, 64 << 20))


def run(losat: str, words: list[str], cwd: Path, prefix: list[str] = ()) -> subprocess.CompletedProcess:
    try:
        return subprocess.run([*prefix, losat, *words], cwd=cwd, env=env_for(cwd), stdin=subprocess.DEVNULL,
                              capture_output=True, timeout=120, preexec_fn=limits)
    except subprocess.TimeoutExpired:
        return subprocess.CompletedProcess(words, -9, b"", b"timeout")


def build_corpus(losat: str, root: Path) -> None:
    root.mkdir(parents=True)
    write_inputs(root)
    for line in SETUP:
        where, _, words = line.rpartition(": ")
        done = run(losat, shlex.split(words), root / where)
        if done.returncode != 0:
            sys.exit(f"corpus: `{line}` exited {done.returncode}: {done.stderr.decode(errors='replace')[-400:]}")
    # A version 4 database with its string-id ISAM index and no data file (line WQA D41).
    (root / "h4.nsd").unlink()


def corpus_files(root: Path) -> list[str]:
    return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file() and not p.is_symlink())


def opened_reads(trace: str, root: Path) -> set[str]:
    """The files under `root` that the strace log `trace` shows opened without writing."""
    reads, pending = set(), {}
    prefix = str(root.resolve()) + os.sep
    for line in trace.splitlines():
        if line.endswith(UNFINISHED):
            pending[line.split(" ", 1)[0]] = line[: -len(UNFINISHED)]
            continue
        resumed = RESUMED_RE.match(line)
        if resumed:
            line = pending.pop(resumed.group(1), "") + resumed.group(2)
        match = OPEN_RE.match(line)
        if not match or any(flag in match.group(1) for flag in ("O_WRONLY", "O_DIRECTORY", "O_PATH")):
            continue
        if match.group(3).startswith(prefix):
            reads.add(match.group(3)[len(prefix):])
    return reads


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if not row[next(iter(row))].startswith("#")]


def allowed(allow: list[dict[str, str]], row: str, path: str) -> bool:
    return any(fnmatch.fnmatchcase(row, a["rows"]) and fnmatch.fnmatchcase(path, a["path"]) for a in allow)


def check_row(losat: str, corpus: Path, work: Path, row: dict[str, str], allow: list[dict[str, str]]) -> list[str]:
    words = shlex.split(row["argv"])
    sandbox = work / row["row"]
    shutil.rmtree(sandbox, ignore_errors=True)
    shutil.copytree(corpus, sandbox, symlinks=True)
    trace = work / f"{row['row']}.strace"
    done = run(losat, words, sandbox, ["strace", "-f", "-qq", "-y", "-e", "trace=open,openat,openat2", "-o", str(trace)])
    files = corpus_files(corpus)
    reads = opened_reads(trace.read_text(errors="replace"), sandbox) & set(files)
    findings = [] if done.returncode == int(row["rc"]) else [f"rc:{done.returncode}"]
    for path in files:
        done = run(losat, [*words, "-logfile", path], sandbox)
        refused = done.returncode == 1 and REFUSED in done.stderr
        if not refused:
            shutil.rmtree(sandbox)
            shutil.copytree(corpus, sandbox, symlinks=True)
        if path in reads and not refused:
            findings.append(f"leak:{path}")
        elif refused and path not in reads and not allowed(allow, row["row"], path):
            findings.append(f"over:{path}")
    shutil.rmtree(sandbox)
    return findings


def compare(row: dict[str, str], findings: list[str]) -> list[str]:
    """The differences of a row's findings from its `known` column, one message each."""
    known = {} if row["known"] == "-" else dict(k.rsplit("@", 1) for k in row["known"].split(","))
    out = [f"{row['row']}: {f} (not in known; fix the prediction, or cite NCBI in readset_guard_allow.tsv)"
           for f in findings if f not in known]
    out += [f"{row['row']}: {k} of {item} no longer found: remove it from the row's known column"
            for k, item in known.items() if k not in findings]
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--losat", required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--rows", default="*")
    args = parser.parse_args()
    if shutil.which("strace") is None:
        sys.exit("readset_guard: strace is not installed")
    losat = str(Path(args.losat).resolve())
    out = args.out.resolve()
    shutil.rmtree(out, ignore_errors=True)
    corpus, work = out / "corpus", out / "rows"
    build_corpus(losat, corpus)
    work.mkdir()
    rows = [r for r in read_tsv(ROWS) if fnmatch.fnmatchcase(r["row"], args.rows)]
    allow = read_tsv(ALLOW)
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(lambda r: check_row(losat, corpus, work, r, allow), rows))
    errors = []
    for row, findings in zip(rows, results):
        print(f"{row['row']}: {' '.join(findings) or 'ok'}")
        errors += compare(row, findings)
    print("\n".join(errors) or f"readset_guard: {len(rows)} rows as expected")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
