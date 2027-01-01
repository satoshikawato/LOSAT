#!/usr/bin/env python3
"""Read-set guard: the files a LOSAT run opens to read are the files its `-logfile` check refuses.

No NCBI counterpart: this checks LOSAT's own refusal (line WQA D23, Owner decision Q-D23=A of
2026-11-24: a `-logfile` naming a file the run reads is refused), not ported behavior. The refusal
predicts the run's reads (LOSAT/src/report/log_inputs.rs, collect_run_inputs and the database
files it resolves) with code apart from the code that opens them. A read the prediction misses
lets `-logfile` append into an input (leaks: line WQA D19b, D35, D40); a file the run looks for and
does not find, named by `-logfile`, is created as the log and then read as an input (leaks: D41);
a prediction of a file the run never opens refuses a command NCBI runs (over-predictions: D26, D41).

For each row of readset_guard_rows.tsv, in a fresh copy of a corpus that the binary itself builds
(databases with hash indexes, an alias, a database with GI masks, a domain database with taxids, lists,
counts, a PSSM, a strategy, an archive) and copies of test data (a taxdb, a taxonomy database, a domain
database, profiles, an rpsblast archive and CDD data), the row runs once under `strace -f -y -e trace=%file`:
1. the files of the corpus it opened without O_WRONLY, O_DIRECTORY or O_PATH are its reads; the row
   runs once per regular file F of the corpus with `-logfile F` added, and F counts as predicted when
   the run is refused for it. A read not predicted is a leak; a predicted file not read is an
   over-prediction, allowed only by readset_guard_allow.tsv, whose rows cite the NCBI 2.17.0 source
   (file:line) and the condition under which NCBI reads the file.
2. each path in the corpus copy that it looked for and did not find (ENOENT), in a directory of the
   corpus and not written or created as an output of the base run, is a candidate P: the row runs
   with `-logfile P`, and P is a leak when the run is not refused and opens P to read, or exits or
   writes stdout otherwise than with `-logfile` naming a file it never looks for.
A row's `known` column lists the findings an open item owns (`leak:PATH@ITEM`, `over:PATH@ITEM`);
the guard fails when a row's findings differ from it, so the item that fixes one removes it (Linux
only: strace).

Usage:
  readset_guard.py --losat BIN --out DIR [--jobs N] [--rows GLOB]
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import fnmatch
import itertools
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
TAXONOMY = TESTS / "db_search/taxfilter/taxonomy4blast.sqlite3"
DELTA = TESTS / "db_search/delta"
PROFILES = TESTS / "fixtures/makeprofiledb/in"
RPSBPROC = TESTS / "fixtures/rpsbproc"
GI_MASK_IN = TESTS / "seqdb/gi_mask/in"
REFUSED = b"that is also an input file read by this run"
STRACE = ["strace", "-f", "-qq", "-y", "-e", "trace=%file"]
# The `-logfile` of the run that step 2 compares with: a name no row looks for.
REFERENCE_LOG = "readset-guard-reference.log"
# strace -y: a directory descriptor is `AT_FDCWD</dir>` (strace >= 5.15) or `N</dir>`; a path is a quoted string.
_DIRFD = r'(?:(?:AT_FDCWD|-?\d+)(?:<(?P<dir>[^>]*)>)?, )?'
_PATH = r'"(?P<path>(?:[^"\\]|\\.)*)"'
OPEN_RE = re.compile(r'^(?:\d+ +)?(?:open|openat|openat2)\(' + _DIRFD + _PATH
                     + r', (?:\{flags=)?(?P<flags>[^,})]+).*\) += \d+<(?P<file>.*)>$')
ABSENT_RE = re.compile(r'^(?:\d+ +)?\w+\(' + _DIRFD + _PATH + r'.*\) += -1 ENOENT \(')
NOT_READ = {"O_WRONLY", "O_DIRECTORY", "O_PATH"}
WRITE_FLAGS = {"O_WRONLY", "O_RDWR", "O_CREAT", "O_TRUNC"}
UNFINISHED = " <unfinished ...>"
RESUMED_RE = re.compile(r"^(\d+) +<\.\.\. \w+ resumed>(.*)$")
NCBI_CITE_RE = re.compile(r"[\w./-]+\.(?:c|cc|cpp|h|hpp):\d+")

# The corpus, built in order by the binary under test (`DIR: words` runs in DIR of the corpus).
SETUP = [
    "makeblastdb -dbtype nucl -in n.fa -out n5 -parse_seqids -hash_index -taxid_map nmap.txt",
    "makeblastdb -dbtype nucl -in n.fa -out n4 -parse_seqids -blastdb_version 4",
    "makeblastdb -dbtype prot -in p.fa -out p5 -parse_seqids -hash_index -taxid_map pmap.txt",
    "dbs: makeblastdb -dbtype prot -in ../p.fa -out d5 -parse_seqids",
    "makeblastdb -dbtype nucl -in n.fa -out h4 -parse_seqids -blastdb_version 4",
    "makeblastdb -dbtype prot -in p.fa -out p4 -parse_seqids -blastdb_version 4",
    "blastdb_aliastool -dblist n5 -dbtype nucl -out na -title na",
    "dbs: blastdb_aliastool -dblist d5 -dbtype prot -out da -title da",
    "windowmasker -mk_counts -in n.fa -out wm.counts -sformat obinary",
    "psiblast -db p5 -query pq.fa -num_iterations 2 -out_pssm q.pssm",
    "blastn -db n5 -query nq.fa -export_search_strategy s.asn",
    "blastn -db n5 -query nq.fa -outfmt 11 -out a.asn",
    # A database whose alias file names GI masks (MASKLIST gm1: gm1.gni, .gno, .gnd; the GI of each
    # OID in gm.nog), for the masks that a search's mask option reads (row blastn-gimask-13).
    "makeblastdb -dbtype nucl -in gm.fa -out gm -parse_seqids -mask_data gm.asnb -gi_mask -gi_mask_name gm1",
    # The sequences of a domain database with taxids (its profiles: `build_corpus`).
    "makeblastdb -dbtype prot -in dom.fa -out dlt -parse_seqids -blastdb_version 4 -taxid 9606",
]
# The files of a domain database that hold its profiles.
PROFILE_FILES = ("aux", "freq", "loo", "obsr", "rps", "wcounts")
# The standard genetic code, and one codon of each amino acid: the queries that hit in a translated search.
GENETIC_CODE = dict(zip(map("".join, itertools.product("TCAG", repeat=3)),
                        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
CODONS = {letter: codon for codon, letter in GENETIC_CODE.items()}


def back_translated(protein: str) -> str:
    return "".join(CODONS[letter] for letter in protein)


def write_inputs(root: Path) -> None:
    rng = random.Random(5)
    nucl = ["".join(rng.choice("ACGT") for _ in range(600)) for _ in range(12)]
    prot = ["".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(200)) for _ in range(12)]
    # The longest run without a stop codon in the first frame of a nucleotide sequence.
    frames = ("".join(GENETIC_CODE[s[i:i + 3]] for i in range(0, len(s), 3)) for s in nucl)
    peptide = max((run for frame in frames for run in frame.split("*")), key=len)
    files = {
        "n.fa": "".join(f">gnl|x|n{i} nucl {i}\n{s}\n" for i, s in enumerate(nucl)),
        "p.fa": "".join(f">gnl|x|p{i} prot {i}\n{s}\n" for i, s in enumerate(prot)),
        "nq.fa": f">q\n{nucl[3][100:400]}\n",
        "pq.fa": f">q\n{prot[3][20:150]}\n",
        "nqp.fa": f">q\n{back_translated(prot[3][20:150])}\n",
        "pqn.fa": f">q\n{peptide}\n",
        "nm.fa": f">m\n{nucl[4][:60]}{nucl[4][60:120].lower()}\n",
        "nmap.txt": "".join(f"gnl|x|n{i} 9606\n" for i in range(12)),
        "pmap.txt": "".join(f"gnl|x|p{i} 9606\n" for i in range(12)),
        "nids.txt": "gnl|x|n3\n",
        # blastdb_aliastool -seqidlist finds a version 5 sequence by its LMDB form only (NCBI 2.17.0:
        # "No seqs in SEQIDLIST were found" for gnl|x|n3, exit 2).
        "ids5.txt": "x:n3\n",
        "gis.txt": "1\n2\n",
        "fa.list": "n.fa\n",
        # An alias whose total length is 0: the statistics read OID 0's length from n4.nsq, where
        # the search makes its formatter (line D35-E1, row blastn-l0-13).
        "n0.nal": "TITLE n0\nDBLIST n4\nLENGTH 0\n",
        # An alias that leaves every profile of the domain database but its first out of its range:
        # the search reports them all, and rpstblastn looks the ids of those left out up (row
        # rpstblastn-range).
        "dltr.pal": "TITLE dltr\nDBLIST dlt\nFIRST_OID 1\nLAST_OID 1\n",
        ".ncbirc": "[BLAST]\n",
    }
    (root / "dbs").mkdir()
    for name, text in files.items():
        (root / name).write_text(text)
    for name in ("taxdb.bti", "taxdb.btd"):
        shutil.copyfile(TAXDB / name, root / name)
    # The taxonomy database of -taxids, -taxidlist and their negative forms, and a list for them.
    shutil.copyfile(TAXONOMY, root / TAXONOMY.name)
    (root / "tl.txt").write_text("9606\n")
    # NCBI 2.17.0's unit-test domain database (README.md there), for deltablast and the RPS searches.
    for path in sorted(DELTA.glob("deltatest.*")):
        shutil.copyfile(path, root / path.name)
    # Its sequences under its own ids, and a query of its domains (deltatest itself holds no taxid).
    domains = (DELTA / "serpin3.faa").read_text()
    (root / "dom.fa").write_text(re.sub(r"(?m)^>CDD:(\d+) .*$", r">gnl|CDD|\1 domain", domains))
    serpin = "".join((DELTA / "q_serpin.faa").read_text().split("\n")[1:])
    (root / "dq.fa").write_text(f">dq\n{serpin}\n")
    (root / "dqn.fa").write_text(f">dqn\n{back_translated(serpin)}\n")
    (root / "in").mkdir()
    for name in ("l_p3.lst", "pc.smp", "pe.smp", "pf.smp"):
        shutil.copyfile(PROFILES / name, root / "in" / name)
    shutil.copyfile(GI_MASK_IN / "nucl.fa", root / "gm.fa")
    shutil.copyfile(GI_MASK_IN / "dust_nucl.asnb", root / "gm.asnb")
    shutil.copytree(RPSBPROC / "data", root / "data")
    shutil.copyfile(RPSBPROC / "arch/three.asn", root / "three.asn")


def env_for(root: Path) -> dict[str, str]:
    return {"HOME": str(root), "PATH": "/usr/bin:/bin", "LC_ALL": "C"}


def limit_file_size() -> None:
    # A run that appends its log to its own input can read it back without end (NCBI 2.17.0: 10 GiB
    # in 5 min); stop such a run at 64 MiB of file. Set once in the guard before any run or thread,
    # so every child inherits it (no preexec_fn, which is unsafe with threads).
    resource.setrlimit(resource.RLIMIT_FSIZE, (64 << 20, 64 << 20))


def run(losat: str, words: list[str], cwd: Path, prefix: list[str] = ()) -> subprocess.CompletedProcess:
    try:
        return subprocess.run([*prefix, losat, *words], cwd=cwd, env=env_for(cwd), stdin=subprocess.DEVNULL,
                              capture_output=True, timeout=120)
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
    for suffix in PROFILE_FILES:
        shutil.copyfile(DELTA / f"deltatest.{suffix}", root / f"dlt.{suffix}")
    # A version 4 database with its string-id ISAM index and no data file (line WQA D41).
    (root / "h4.nsd").unlink()


def corpus_files(root: Path) -> list[str]:
    return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file() and not p.is_symlink())


def joined_lines(trace: str):
    """The lines of an strace -f log, a call split by another thread's lines joined back into one."""
    pending = {}
    for line in trace.splitlines():
        if line.endswith(UNFINISHED):
            pending[line.split(" ", 1)[0]] = line[: -len(UNFINISHED)]
            continue
        resumed = RESUMED_RE.match(line)
        if resumed:
            line = pending.pop(resumed.group(1), "") + resumed.group(2)
        yield line


def opened_reads(trace: str, root: Path) -> set[str]:
    """The files under `root` that the strace log `trace` shows opened without writing."""
    reads = set()
    prefix = str(root.resolve()) + os.sep
    for line in joined_lines(trace):
        match = OPEN_RE.match(line)
        if match and not NOT_READ & set(match["flags"].split("|")) and match["file"].startswith(prefix):
            reads.add(match["file"][len(prefix):])
    return reads


def opened_writes(trace: str, root: Path) -> set[str]:
    """The files under `root` that the strace log `trace` shows opened for writing or creation."""
    writes = set()
    prefix = str(root.resolve()) + os.sep
    for line in joined_lines(trace):
        match = OPEN_RE.match(line)
        if match and WRITE_FLAGS & set(match["flags"].split("|")) and match["file"].startswith(prefix):
            writes.add(match["file"][len(prefix):])
    return writes


def absent_paths(trace: str, root: Path) -> set[str]:
    """The paths under `root` that the strace log `trace` shows looked for and not found (ENOENT), relative
    to `root`; a relative path without a directory descriptor's path is taken from `root` (the run's cwd)."""
    top = str(root.resolve())
    out = set()
    for line in joined_lines(trace):
        match = ABSENT_RE.match(line)
        if match:
            rel = os.path.relpath(os.path.normpath(os.path.join(match["dir"] or top, match["path"])), top)
            if rel != "." and rel != ".." and not rel.startswith(".." + os.sep):
                out.add(rel)
    return out


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if not row[next(iter(row))].startswith("#")]


def candidates(trace: str, sandbox: Path, corpus: Path, created: set[str] | frozenset[str] = frozenset()) -> list[str]:
    """Step 2's `-logfile` names: the paths the run traced in `sandbox` looked for and did not find, whose
    directory is in the corpus (so the log can be made there) and which are neither corpus files nor
    outputs written or created by the base run."""
    outputs = opened_writes(trace, sandbox) | set(created)
    return sorted(p for p in absent_paths(trace, sandbox)
                  if p not in outputs and (corpus / p).parent.is_dir() and not (corpus / p).exists())


def allow_errors(allow: list[dict[str, str]]) -> list[str]:
    """The allow rows that do not cite NCBI 2.17.0 (file:line in `ncbi`) and the condition (`condition`)."""
    return [f"readset_guard_allow.tsv: {a['rows']} {a['path']}: the ncbi column needs an NCBI 2.17.0 source "
            "file:line and the condition column the condition under which NCBI opens the file"
            for a in allow if not NCBI_CITE_RE.search(a.get("ncbi") or "") or not (a.get("condition") or "").strip()]


def allowed(allow: list[dict[str, str]], row: str, path: str) -> bool:
    return any(fnmatch.fnmatchcase(row, a["rows"]) and fnmatch.fnmatchcase(path, a["path"]) for a in allow)


def fresh(corpus: Path, sandbox: Path) -> None:
    shutil.rmtree(sandbox, ignore_errors=True)
    shutil.copytree(corpus, sandbox, symlinks=True)


def logged(losat: str, words: list[str], sandbox: Path, log: str, trace: Path | None = None):
    """The row run with `-logfile log` (traced into `trace` when given): (refused, result)."""
    done = run(losat, [*words, "-logfile", log], sandbox, [*STRACE, "-o", str(trace)] if trace else ())
    return done.returncode == 1 and REFUSED in done.stderr, done


def check_row(losat: str, corpus: Path, work: Path, row: dict[str, str], allow: list[dict[str, str]]) -> list[str]:
    words = shlex.split(row["argv"])
    sandbox = work / row["row"]
    trace = work / f"{row['row']}.strace"
    fresh(corpus, sandbox)
    done = run(losat, words, sandbox, [*STRACE, "-o", str(trace)])
    files = corpus_files(corpus)
    text = trace.read_text(errors="replace")
    reads = opened_reads(text, sandbox) & set(files)
    created = set(corpus_files(sandbox)) - set(files)
    absent = candidates(text, sandbox, corpus, created)
    findings = [] if done.returncode == int(row["rc"]) else [f"rc:{done.returncode}"]
    # Step 1: each file of the corpus as -logfile.
    fresh(corpus, sandbox)
    for path in files:
        refused, _ = logged(losat, words, sandbox, path)
        if not refused:
            fresh(corpus, sandbox)
        if path in reads and not refused:
            findings.append(f"leak:{path}")
        elif refused and path not in reads and not allowed(allow, row["row"], path):
            findings.append(f"over:{path}")
    # Step 2: each path the run looked for and did not find as -logfile.
    if absent:
        fresh(corpus, sandbox)
        _, reference = logged(losat, words, sandbox, REFERENCE_LOG)
        fresh(corpus, sandbox)
        for path in absent:
            refused, done = logged(losat, words, sandbox, path, trace)
            if not refused and (path in opened_reads(trace.read_text(errors="replace"), sandbox)
                                or (done.returncode, done.stdout) != (reference.returncode, reference.stdout)):
                findings.append(f"leak:{path}")
            fresh(corpus, sandbox)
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
    allow = read_tsv(ALLOW)
    errors = allow_errors(allow)
    if errors:
        sys.exit("\n".join(errors))
    limit_file_size()
    losat = str(Path(args.losat).resolve())
    out = args.out.resolve()
    shutil.rmtree(out, ignore_errors=True)
    corpus, work = out / "corpus", out / "rows"
    build_corpus(losat, corpus)
    work.mkdir()
    rows = [r for r in read_tsv(ROWS) if fnmatch.fnmatchcase(r["row"], args.rows)]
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
