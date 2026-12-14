#!/usr/bin/env python3
"""Where a format inside a multi-format library call differs from the same format alone (line RG-XT item X7-2h).

No NCBI counterpart: NCBI runs one command line per format, so each format is judged alone there; this
driver measures LOSAT's own library call (`api::run` with several `(outfmt, writer)` pairs, the example
`library_command_line -outfmt A -outfmt B -out F`, which writes the n-th report to `F.<n>`) against the same
formats one call each (`-outfmt A`, standard output). It reads and writes nothing of the repository.

Cells. The rows of the families x7, x72, x72c, x73 and x76 of `db_search_manifest` (`db_search_fixtures.
read_manifest`), kind `ncbi`, are cells by (program, db, query, extra_args): the cell stem is a row's id
without its `.f<N>` suffix. A row the library cannot run (rpsblast, rpstblastn, deltablast, a PSSM or
alignment query with `-query`, strategy files, standard input, process settings, devices, side files) is not
run (`not_run`); the deltablast cells are not run at all (`api::Program` refuses it). Each cell runs the
lists of `LISTS` whose formats all apply to it: 0, 5, 6, 7 and 18 for every program, 17 for blastn only, 11
where a row of the cell has outfmt 11. Two scope cases of the line's item (a) are added: the BATCH_SIZE=60
queries of x72c/r32/probe_before_bs60.log (both orders, lists with outfmt 5 beside another format) and
queries that repeat an id across batches, with and without a find of that id, for blastp, blastn, tblastx,
tblastn and blastx.

Classes of a format of a list (alone = `-outfmt F` alone, multi = the list in one call):
  EQUAL           alone rc 0, multi rc 0, the multi stream equals the alone stream (SAM: but for the @PG CL tag)
  BYTES-DIFFER    alone rc 0, multi rc 0, other bytes: a P2 defect, a blocker
  OVER-REFUSAL    every format of the list passes alone, the multi call fails
  COLLATERAL      the format passes alone, the multi call fails and another format of the list fails alone
                  (one call error of the library, `FailsCall`: not an over-refusal)
  BOTH-REFUSE     the format fails alone and the multi call fails
  MULTI-ONLY-WRITE  the format fails alone, the multi call succeeds: stop and report
  (a failure that is a timeout is a failure; `note` says so)

The table has one row per (cell stem, list, format): stem, list, format, class, then program, alone_rc,
multi_rc, alone_bytes, multi_bytes (a failing call keeps what it wrote before: a prefix), stderr_same (the
multi call's standard error equals the alone run's) and note (the multi call's first standard error line when
it failed). The exit status is 0 when no row is BYTES-DIFFER or MULTI-ONLY-WRITE, 1 when one is.

Usage: python3 LOSAT/tests/multi_format_diff.py --library-example PATH [--table FILE] [--summary FILE]
           [--jobs N] [--programs blastp,blastn,...] [--only SUBSTRING] [--limit N]
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import os
import random
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import db_search_fixtures as fixtures  # noqa: E402

ENGINE = fixtures.ENGINE
FAMILIES = ("x7", "x72", "x72c", "x73", "x76")
# The programs of the library call (deltablast is refused by `api::Program`).
PROGRAMS = ("blastp", "blastn", "tblastx", "tblastn", "blastx", "psiblast")
LISTS = [("0", "6", "7"), ("0", "6", "7", "11"), ("5", "6"), ("0", "5"), ("6", "7", "18"), ("0", "17")]
# The formats every program of PROGRAMS has a report for.
COMMON_FORMATS = frozenset({"0", "5", "6", "7", "18"})
TIMEOUT = 900
# The classes that stop the line (the lead decides before any fix).
STOP_CLASSES = ("BYTES-DIFFER", "MULTI-ONLY-WRITE")
CLASSES = ("EQUAL", "OVER-REFUSAL", "COLLATERAL", "BOTH-REFUSE", "BYTES-DIFFER", "MULTI-ONLY-WRITE")
COLUMNS = ["stem", "list", "format", "class", "program", "alone_rc", "multi_rc", "alone_bytes", "multi_bytes",
           "stderr_same", "note"]


@dataclass
class Case:
    """One cell: the command line without `-outfmt`, its environment and the lists to run."""

    stem: str
    program: str
    argv: list[str]
    env: dict[str, str]
    lists: list[tuple[str, ...]]
    group: str = "manifest"  # `manifest`, or `scope` for the two cases of item (a)


@dataclass
class Result:
    rc: int
    streams: list[bytes]
    stderr: bytes
    timeout: bool = False


def lists_of(program: str, row_formats: set[str]) -> list[tuple[str, ...]]:
    """The lists of `LISTS` that apply to a cell of `program` with rows of `row_formats`: 0, 5, 6, 7, 18 for
    every program, 17 for blastn, and any format a row of the cell has (11 only so)."""
    applicable = set(COMMON_FORMATS) | {format.split()[0] for format in row_formats}
    if program == "blastn":
        applicable.add("17")
    return [one for one in LISTS if all(format in applicable for format in one)
            and ("11" not in one or "11" in row_formats)]


def not_run(row: dict[str, str]) -> bool:
    """Whether the library cannot run `row` (the conditions of `db_search_fixtures.check_row` for `library`)."""
    xinclude = fixtures.xinclude
    argv = fixtures.search_argv(row)
    return bool(
        row["program"] not in PROGRAMS
        or ("-query" in argv and "-in_pssm" in argv)
        or ("-in_msa" in argv and ("-query" in argv or "-in_pssm" in argv))
        or ("-in_msa" not in argv and any(word in xinclude.ALIGNMENT_OPTIONS for word in argv))
        or "-export_search_strategy" in argv
        or "-import_search_strategy" in argv
        or fixtures.query_stdin(row)
        or fixtures.process_settings(row)
        or fixtures.device_mode(row)
        or xinclude.wants_files(row)
        or xinclude.wants_pssm(row)
        or row["query"].startswith(("none:",))
    )


def manifest_cases(env: dict[str, str], programs: set[str]) -> tuple[list[Case], collections.Counter]:
    """The cells of the manifest rows and the count of rows not run, by reason."""
    rows = [row for row in fixtures.read_manifest()[1]
            if fixtures.row_family(row["row_id"]) in FAMILIES and row["kind"] == "ncbi"]
    cells: dict[tuple[str, str, str, str], dict] = {}
    skipped: collections.Counter = collections.Counter()
    for row in rows:
        if row["program"] not in PROGRAMS:
            skipped[f"{row['program']} (the library refuses it)"] += 1
            continue
        if not_run(row):
            skipped[f"{row['program']} (a query or side file the library does not take)"] += 1
            continue
        key = (row["program"], row["db"], row["query"], row["extra_args"])
        cell = cells.setdefault(key, {"row": row, "formats": set()})
        cell["formats"].add(row["outfmt"])
    cases, stems = [], collections.Counter()
    for (program, _, _, _), cell in cells.items():
        if program not in programs:
            continue
        row = cell["row"]
        stem = row["row_id"].rsplit(".f", 1)[0] if ".f" in row["row_id"] else row["row_id"]
        stems[stem] += 1
        if stems[stem] > 1:
            stem = f"{stem}#{stems[stem]}"
        lists = lists_of(program, cell["formats"])
        if lists:
            argv = fixtures.search_argv(row)[:-2]
            cases.append(Case(stem, program, argv, fixtures.row_env(row, env), lists))
    return cases, skipped


# --- the scope cases of item (a) ------------------------------------------------------------------

KCO1 = ("IIDAPFHHTHSNGIATEDHTRFSMYGPTLCGWYGTGMADTNAVNGFYEMRWEYFTAICSWIFGCVIWQKHWYSMNVFRNNPWGLCQVKQKRDRLAPRSS"
        "IYEGMHIADMHPLAIMIKMAW")
SHORT = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEK"
AMINO = "ACDEFGHIKLMNPQRSTVWY"
CODON = dict(zip(AMINO, "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCG CAG CGT AGC ACC GTG TGG TAT".split()))


def protein(seed: int, length: int = 120) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice(AMINO) for _ in range(length))


def mutated(sequence: str, seed: int, count: int = 8) -> str:
    generator = random.Random(seed)
    letters = list(sequence)
    for position in generator.sample(range(len(letters)), count):
        letters[position] = generator.choice(AMINO)
    return "".join(letters)


def dna(sequence: str) -> str:
    return "".join(CODON[letter] for letter in sequence)


def fasta(records: list[tuple[str, str]]) -> str:
    return "".join(f">{name}\n{letters}\n" for name, letters in records)


def scope_cases(env: dict[str, str], work: Path, programs: set[str]) -> list[Case]:
    """The probe of x72c/r32/probe_before_bs60.log and the repeated-id queries."""
    cases: list[Case] = []
    scope_lists = [("5", "6 qseqid sseqid slen sseq"), ("5", "0"), ("5", "15")]
    if "blastp" in programs:
        for order, records in (("first", [("lcl|kco1 mine", SHORT), ("lcl|zz other", KCO1)]),
                               ("later", [("lcl|zz other", KCO1), ("lcl|kco1 mine", SHORT)])):
            path = work / f"probe_bs60_{order}.faa"
            path.write_text(fasta(records))
            argv = ["-db", "tests/db_search/kb12c/kcp", "-query", str(path), "-evalue", "1e-10", "-parse_deflines"]
            cases.append(Case(f"scope.probe_bs60.{order}", "blastp", argv, {**env, "BATCH_SIZE": "60"},
                              scope_lists, "scope"))
    # Repeated ids across batches: two queries lcl|q1 of different letters, each in its own batch
    # (BATCH_SIZE=1), against a subject that either holds lcl|q1 (a find) or not, and the same in one batch.
    first, second = protein(11), mutated(protein(11), 12)
    repeat_lists = [("5", "6"), ("5", "0"), ("5", "15"), ("5", "7"), ("0", "5"), ("6", "5")]
    forms = {
        "blastp": (lambda s: s, lambda s: s),
        "blastn": (dna, dna),
        "tblastx": (dna, dna),
        "tblastn": (lambda s: s, dna),
        "blastx": (dna, lambda s: s),
    }
    for program, (query_form, subject_form) in forms.items():
        if program not in programs:
            continue
        queries = work / f"repeat_{program}_q.fa"
        queries.write_text(fasta([("lcl|q1 first", query_form(first)), ("lcl|q1 second", query_form(second))]))
        for find in ("find", "nofind"):
            subject = work / f"repeat_{program}_{find}_s.fa"
            name = "lcl|q1 subject" if find == "find" else "lcl|s1 subject"
            subject.write_text(fasta([(name, subject_form(first))]))
            argv = ["-subject", str(subject), "-query", str(queries), "-parse_deflines"]
            for batches, size in (("batches", {"BATCH_SIZE": "1"}), ("onebatch", {})):
                cases.append(Case(f"scope.repeat.{program}.{find}.{batches}", program, argv, {**env, **size},
                                  repeat_lists, "scope"))
    return cases


# --- runs -------------------------------------------------------------------------------------------


def run_call(example: Path, case: Case, formats: tuple[str, ...], work: Path) -> Result:
    """`formats` in one call: a single format to standard output, several to `-out <work>/out.<n>`."""
    command = [str(example), case.program, *case.argv, "-num_threads", "1"]
    for format in formats:
        command += ["-outfmt", format]
    out = work / "out"
    for stale in work.glob("out.*"):
        stale.unlink()
    if len(formats) > 1:
        command += ["-out", str(out)]
    try:
        done = subprocess.run(command, capture_output=True, cwd=ENGINE, env=case.env, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return Result(-1, [b""] * len(formats), b"timeout", True)
    if len(formats) == 1:
        return Result(done.returncode, [done.stdout], done.stderr)
    streams = []
    for number in range(1, len(formats) + 1):
        path = Path(f"{out}.{number}")
        streams.append(path.read_bytes() if path.exists() else b"")
    return Result(done.returncode, streams, done.stderr)


def same_stream(format: str, alone: bytes, multi: bytes) -> bool:
    """Equal bytes; SAM (17) but for the CL tag of its @PG line (`db_search_fixtures.strip_sam_cl`)."""
    if format.split()[0] == "17":
        return fixtures.strip_sam_cl(alone) == fixtures.strip_sam_cl(multi)
    return alone == multi


def classify(format: str, position: int, formats: tuple[str, ...], alone: dict[str, Result], multi: Result) -> str:
    one = alone[format]
    if one.rc == 0:
        if multi.rc == 0:
            return "EQUAL" if same_stream(format, one.streams[0], multi.streams[position]) else "BYTES-DIFFER"
        return "OVER-REFUSAL" if all(alone[other].rc == 0 for other in formats) else "COLLATERAL"
    return "BOTH-REFUSE" if multi.rc != 0 else "MULTI-ONLY-WRITE"


def first_line(data: bytes) -> str:
    text = data.decode(errors="replace").strip().splitlines()
    return text[0][:200].replace("\t", " ") if text else ""


def table_rows(case: Case, alone: dict[str, Result], multis: dict[tuple[str, ...], Result]) -> list[list[str]]:
    rows = []
    for formats, multi in multis.items():
        for position, format in enumerate(formats):
            one = alone[format]
            cls = classify(format, position, formats, alone, multi)
            note = ("timeout; " if multi.timeout or one.timeout else "") + (first_line(multi.stderr) if multi.rc else "")
            rows.append([case.stem, "[" + ",".join(formats) + "]", format, cls, case.program, str(one.rc),
                         str(multi.rc), str(len(one.streams[0])), str(len(multi.streams[position])),
                         "y" if one.stderr == multi.stderr else "n", note])
    return rows


def run_case(example: Path, case: Case, work: Path) -> list[list[str]]:
    work.mkdir(parents=True)
    try:
        alone = {format: run_call(example, case, (format,), work)
                 for format in sorted({format for one in case.lists for format in one})}
        multis = {formats: run_call(example, case, formats, work) for formats in case.lists}
        return table_rows(case, alone, multis)
    finally:
        shutil.rmtree(work, ignore_errors=True)


# --- the summary ------------------------------------------------------------------------------------


def summary(rows: list[list[str]], skipped: collections.Counter, cells: int) -> str:
    """Counts per class, per program and per list, the stop rows, and the findings of item (a)."""
    index = {name: number for number, name in enumerate(COLUMNS)}
    lines = [f"cells run: {cells}; rows: {len(rows)}"]
    total = collections.Counter(row[index["class"]] for row in rows)
    lines.append("per class: " + ", ".join(f"{name} {total.get(name, 0)}" for name in CLASSES))
    for title, column in (("program", "program"), ("list", "list")):
        lines.append(f"per {title}:")
        counts: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
        for row in rows:
            counts[row[index[column]]][row[index["class"]]] += 1
        for name in sorted(counts):
            lines.append(f"  {name}: " + ", ".join(f"{cls} {counts[name].get(cls, 0)}" for cls in CLASSES
                                                    if counts[name].get(cls)))
    if skipped:
        lines.append("rows not run: " + "; ".join(f"{name}: {count}" for name, count in sorted(skipped.items())))
    stop = [row for row in rows if row[index["class"]] in STOP_CLASSES]
    lines.append(f"stop rows ({'/'.join(STOP_CLASSES)}): {len(stop)}")
    lines += ["  " + "\t".join(row[:5]) for row in stop[:40]]
    over = {row[index["stem"]] for row in rows if row[index["class"]] == "OVER-REFUSAL"}
    lines.append(f"cells with an OVER-REFUSAL: {len(over)}")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--library-example", type=Path, required=True, help="examples/library_command_line")
    parser.add_argument("--table", type=Path, help="the table (TSV) of one row per stem, list and format")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--jobs", type=int, default=4, help="searches at once (each runs on one thread)")
    parser.add_argument("--programs", default=",".join(PROGRAMS))
    parser.add_argument("--only", default="", help="only the cells whose stem contains this text")
    parser.add_argument("--limit", type=int, default=0, help="only the first N cells (a smoke run)")
    args = parser.parse_args()
    example = args.library_example.resolve()
    programs = set(args.programs.split(","))
    if not programs <= set(PROGRAMS):
        raise SystemExit(f"--programs: {sorted(programs - set(PROGRAMS))} are not among {PROGRAMS}")
    fixtures.refuse_engine_ncbirc()
    base = Path(os.environ.get("TMPDIR", tempfile.gettempdir()))
    work = Path(tempfile.mkdtemp(prefix="multi_format_diff_", dir=base))
    try:
        home = work / "home"
        home.mkdir()
        env = fixtures.ncbi_env(fixtures.clean_env(dict(os.environ), str(home)))
        manifest, skipped = manifest_cases(env, programs)
        cases = [*manifest, *scope_cases(env, work, programs)]
        cases = [case for case in cases if args.only in case.stem]
        if args.limit:
            cases = cases[:args.limit]
        rows: list[list[str]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            futures = [pool.submit(run_case, example, case, work / f"case{number}")
                       for number, case in enumerate(cases)]
            for future in futures:
                rows += future.result()
        text = summary(rows, skipped, len(cases))
        if args.table:
            args.table.write_text("\t".join(COLUMNS) + "\n" + "".join("\t".join(row) + "\n" for row in rows))
        if args.summary:
            args.summary.write_text(text)
        sys.stdout.write(text)
        return 1 if any(row[3] in STOP_CLASSES for row in rows) else 0
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
