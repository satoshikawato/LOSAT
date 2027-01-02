#!/usr/bin/env python3
"""Where a format inside a multi-format library call differs from the same format alone (line RG-XT item X7-2h).

No NCBI counterpart: NCBI runs one command line per format, so each format is judged alone there; this
driver measures LOSAT's own library call (`api::run` with several `(outfmt, writer)` pairs, the example
`library_command_line -outfmt A -outfmt B -out F`, which writes the n-th report to `F.<n>`) against the same
formats one call each (`-outfmt A`, standard output). It reads and writes nothing of the repository.

Cells. The rows of the families x7, x72, x72c, x73, x76 and hlb of `db_search_manifest` (`db_search_fixtures.
read_manifest`; `--families`: these by default, `all` or others by name; the completion matrix's `--matrix-prepare`
takes every family by default, `families_for`), kind `ncbi`, are cells by (program, db, query, extra_args): the cell
stem is a row's id without its `.f<N>` suffix. A row the library cannot run (a PSSM or
alignment query with `-query`, strategy files, standard input, a run directory `cwd=` or other process
settings, devices, side files) is not run (`not_run`) and counted by reason in the summary. Each cell runs the lists of `LISTS` whose formats all apply to
it: 0, 5, 6, 7 and 18 for every program, 17 for blastn only, 11 where a row of the cell has outfmt 11; the cells
of the family hlb also run `RECORD_SET_LISTS` and `NO_PREFETCH_FIRST_LISTS`, those of rpsblast and
rpstblastn `RPS_COUNT_LISTS` and those of deltablast `ARCHIVE_APART_LISTS`. Three scope cases are added: the BATCH_SIZE=60 queries of x72c/r32/probe_before_bs60.log
(both orders, lists with outfmt 5 beside another format), queries that repeat an id across batches, with
and without a find of that id, for blastp, blastn, tblastx, tblastn and blastx (both of the line's item (a)), and the
split records of two databases for blastn, tblastx and blastx (`SPLIT_DATABASES`).

Classes of a format of a list (alone = `-outfmt F` alone, multi = the list in one call):
  EQUAL           alone rc 0, multi rc 0, the multi stream equals the alone stream (SAM: but for the @PG CL tag)
  BYTES-DIFFER    alone rc 0, multi rc 0, other bytes: a P2 defect, a blocker
  OVER-REFUSAL    every format of the list passes alone, the multi call fails
  COLLATERAL      the format passes alone, the multi call fails and another format of the list fails alone
                  (one call error of the library, `FailsCall`: not an over-refusal)
  BOTH-REFUSE     the format fails alone and the multi call fails; if it is the list's first format (in list
                  order) to fail alone, the call's standard error is that format's alone standard error (after the posts
                  of the call's first format where that is another one: the call's diagnostics are its, and the
                  failing format's own warnings may be missing: `fails_as_alone`; the call's first format is the
                  list's, or with -num_descriptions or -num_alignments its first above 4: `lead_format`)
  ERROR-TEXT      the list's first format to fail alone, the multi call fails with another standard error: the
                  call error of a library call that refuses (`FailsCall`) is the first refused format's own
                  error, the one its run alone gives (X7-2h, lead answer Q1); a blocker
  ERROR-TEXT-KEPT  ERROR-TEXT in a cell and list of `KEPT_ERROR_TEXT`, with the error that list names
  MULTI-ONLY-WRITE  the format fails alone, the multi call succeeds: stop and report
  POSTS-DIFFER    LOSAT Web's calls only (below): the format writes (EQUAL bytes) or refuses (with its alone
                  error) as its run alone does, but what the call posts for it is not what its run alone posts to
                  standard error; a blocker (the library's `run` of a list gives no receivers: its later formats'
                  posts go nowhere, as the command line's)
  (a failure that is a timeout is a failure; `note` says so; LOSAT Web's errors are compared without the line feeds
  at their ends, but an error of line feeds only, `silenced`, with them)

The table has one row per (cell stem, list, format): stem, list, format, class, then program, alone_rc,
multi_rc, alone_bytes, multi_bytes (a failing call keeps what it wrote before: a prefix), stderr_same (the
multi call's standard error equals the alone run's; for LOSAT Web's calls below, the posts or the error) and note
(the multi call's first standard error line when it failed). The exit status is 1 when a row is of a stop class
(`STOP_CLASSES`: BYTES-DIFFER, ERROR-TEXT, MULTI-ONLY-WRITE; with `--calls`, `WEB_STOP_CLASSES`: also OVER-REFUSAL
and POSTS-DIFFER), or when a cell and list of `KEPT_ERROR_TEXT` ran without its ERROR-TEXT-KEPT row (the kept case is
gone: drop it from the list); else 0.

LOSAT Web's calls (`--calls FILE`). LOSAT Web's adapter runs a search as one `run_local` call per group of
`web/adapter/src/run.rs` `search_groups` (formats 0, 6, 7, the archive 11 and the argv's own format), the own format
failing the call (`FailsCall`) and every other failing alone (`FailsAlone`). `--dump-web-argvs FILE` writes, for each
cell and each format the cell's rows have (its own format), the line `<stem> | <own><TAB><program><TAB><word>...`
(the cell's argv with `-num_threads 1 -outfmt <own>`), which `web/adapter/examples/web_calls` reads and answers with
the calls as JSON lines, the one producer of the calls; `--calls FILE` reads them and runs each call of more than the
own format alone with the example's `-outfmt` (FailsCall) and `-outfmt_alone` (FailsAlone) words (`-outfmt_own
<own>` where the call has no FailsCall format), each format against its run alone. Each list is the call, `*`
marking its FailsCall format (`[6*,7,11,0]`, or `[0]/own=5`: a call of the other search). Classes as above, with a
format refused in the call (`<out>.<n>.refused`): passing alone, OVER-REFUSAL; failing alone, BOTH-REFUSE, or
ERROR-TEXT where the refusal is not its alone error; a failing call is COLLATERAL for a format that passes alone only
where a FailsCall format of the call fails alone. A failed call of the other search (no FailsCall format) ends LOSAT
Web's run only where the own search fails too (`search_all`: only the own search's error or a fault ends the run), and
the driver tells the two apart by the own format's run alone (`own_needed`, `WebResult.own_fails`):
- where the own format passes alone, the run completes and `search_all` writes that search's error for each of its
  formats (it shows no refusal of that search): a format failing alone is BOTH-REFUSE, or ERROR-TEXT where the call's
  error is not its alone error (`shown_error`);
- where it fails alone too (an error that both searches hit, such as a reader error, or the own format's own; or a
  timeout), LOSAT Web's run does not complete and shows nothing of this call: a format failing alone is BOTH-REFUSE,
  its error and posts not compared, and the row's note says so (`OWN_FAILS_NOTE`).
A call of the other search that timed out is judged as in the first case, whatever the own format does (review RV_U7
R4-1): a timeout is a hang, not an error that ends the call. LOSAT Web's run hangs in it where it reaches it (the own
search after it, as `search_groups` puts the formats above 4 first, or before it and completing); where the own search
comes first and fails, the call's rows judge the library's call (below), which hangs. So the own format's run alone is
not run for it (`own_needed`), and the call's error `timeout` stands for each of its formats: ERROR-TEXT, a stop row,
where the format alone ends.
A row of EQUAL or BOTH-REFUSE is so only where the call also posts for the format what its run alone posts
(`compared_posts`, line RG-XT X7-2h-GATE-STDERR), else POSTS-DIFFER:
- a format that the call writes: for the call's first format, its run alone's standard error against the call's
  diagnostics (the example's standard error) and what its receiver adds to them; for a later format, the lines that
  its run alone's standard error adds to the call's diagnostics against what LOSAT Web adds for it after them
  (`search_all`): the formatting handler's warnings that web_calls gives for it (`WebFormat.handler`) and its receiver
  (`<out>.<n>.posts`, `ReportOutputs::later_warnings`), counted as LOSAT Web counts them on top of the lines that the
  run of every format of the call writes (`added`, `shared_lines`; with the diagnostics alone held: stricter than
  stream 3, which holds the earlier formats' lines too); for a format whose whole standard error the caller
  has (`<out>.<n>.rerun`, `LaterPosts::alone`: its run alone ended it, or the call's first format's did), all of it in
  place of its receiver, counted on top of the lines that it did not write itself (`unwritten_lines`), then the lines
  of its handler's warnings that are not held yet;
- a format refused in a call that completes: the same, of its run alone's posts before its error (LOSAT Web writes
  the refusal after them). A first format refused so (`[6,7]/own=5`) is compared by owner, not by place (`lead_posts`):
  its posts that the diagnostics hold, against the start of the diagnostics that is its own (`diagnostics_split`: as
  many lines as it posts, but those that its receiver adds), then its posts beyond the diagnostics against what its
  receiver adds. The search writes the diagnostics on after that start for the formats after it, and stream 3 shows
  them all. The call's first written format takes that rest (`rest_posts`): its run alone's posts that the diagnostics
  hold after the start, in their order, against the rest (its run alone runs to the end), then its posts beyond the
  diagnostics as a later format's. Where the call writes no format, a later format's posts that the diagnostics hold
  after the start must come in the rest in their order (`in_order`, on its row), and each line of the rest must be
  one that a later format's run alone posts (`unposted`, on the first format's row). Where a line beyond the
  diagnostics comes against them is `search_all`'s fixed rule (after them), which no row compares. A first format that
  the call refuses otherwise (OVER-REFUSAL, ERROR-TEXT) or a written one that fails alone (MULTI-ONLY-WRITE) is a stop
  row, and the rest is compared once it is fixed;
- a call that fails with its own format's error: that format's run alone's standard error against the call's
  whole standard error (stream 3 up to the run's error, then the error);
- a failed call of the other search where the own format passes alone (or that timed out), as `search_all` writes it
  (that search's warnings, the handler's warnings of its formats after the first, then its error; not its receivers):
  the first format's run alone's standard error against the call's whole standard error; a later format's, the lines
  that its run alone's posts before its error add to the call's diagnostics before the error, against what its
  handler's warnings add to them (`failed_posts`).
Not compared, as LOSAT Web shows nothing of theirs (stream 3 of that run is the own search's warnings and its error
alone, or the run hangs in the own search): the other formats of a failed call of the argv's own search, and the
formats of a failed call of the other search (not one that timed out) where the own format fails alone. In such a run
LOSAT Web shows nothing of the other search's calls that complete either; their rows judge the library's call (each
format writes or refuses as its run alone does), stricter than stream 3. The stderr_same column says whether the posts
are the same (elsewhere whether the refusal or the error is the alone one). Lead ruling G2 of 2026-12-17 (line RG-XT,
X7-2h completion test): what the example does not make as the adapter does is not run, counted by reason
(`NOT_RUN_WEB`). The table's multi_rc is the call's status, `r` added where the format was refused in it.

Usage: python3 LOSAT/tests/multi_format_diff.py --library-example PATH [--table FILE] [--summary FILE]
           [--jobs N] [--programs blastp,blastn,...] [--families all|x7|F,G,...] [--only SUBSTRING] [--limit N]
           [--calls FILE]
       python3 LOSAT/tests/multi_format_diff.py --dump-web-argvs FILE [--programs ...] [--families ...] [--only ...]
           [--limit N]
       (the completion matrix, --matrix-prepare and --matrix: multi_format_matrix.py)
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent))

import db_search_fixtures as fixtures  # noqa: E402

ENGINE = fixtures.ENGINE
FAMILIES = ("x7", "x72", "x72c", "x73", "x76", "hlb")
# The programs of the library call: every search program.
PROGRAMS = ("blastp", "blastn", "tblastx", "tblastn", "blastx", "psiblast", "deltablast", "rpsblast",
            "rpstblastn")
# Those of them that LOSAT Web searches (its adapter's `Program`): its calls and the completion matrix take no other.
WEB_PROGRAMS = tuple(program for program in PROGRAMS if program not in ("deltablast", "rpsblast", "rpstblastn"))
LISTS = [("0", "6", "7"), ("0", "6", "7", "11"), ("5", "6"), ("0", "5"), ("6", "7", "18"), ("0", "17")]
# The formats every program of PROGRAMS has a report for.
COMMON_FORMATS = frozenset({"0", "5", "6", "7", "18"})
# A table of fields that read nothing of the subject (`db_subject::FormatThrow::Unread`): its throw answer is another
# than that of a format that reads the subject, and its walk loads no subject.
UNREAD_TABLE = "6 qseqid evalue bitscore"
# Tables that read the subject's ids, titles and lengths, and its taxids, by (query, rank) (rows db.hlb.ps.o2.q12.c6 and
# .tx).
IDS_TABLE = "6 qseqid sseqid sacc saccver stitle slen sgi sallseqid"
TAXIDS_TABLE = "6 qseqid sseqid slen staxid staxids"
# The lists of the cells of the family hlb (line DBID hlb 2c, review rv2c3 N1): the split records of a subject whose
# Seq-align id another database sequence holds in some query batches only, with prefetch off, in a call whose throw
# answers give two record sets or more (`blastp::report_prep::ReportedPrefetch::record_sets`). A table of a later set
# reads that set's records (`ReportedPrefetch::records_of`): its subject ids, refused where a holder's ids throw
# (`SetWrites::tabular_ids`, `ListedTitles::tabular_subject_ids`), and its taxids (`report_call`'s view of each
# format's answer, `ListedTitles::tabular_taxonomy`). `UNREAD_TABLE` first makes its answer, which writes no record,
# the first set, and the table after it a later set's.
RECORD_SET_LISTS = [
    ("0", "6"),
    ("6", "15"),
    (UNREAD_TABLE, "6"),
    (UNREAD_TABLE, "7"),
    (UNREAD_TABLE, "10"),
    (UNREAD_TABLE, IDS_TABLE),
    (UNREAD_TABLE, TAXIDS_TABLE),
    (TAXIDS_TABLE, UNREAD_TABLE),
    ("0", TAXIDS_TABLE),
    ("15", "7", TAXIDS_TABLE),
]
# The lists of rpsblast's and rpstblastn's cells that mix the formats with NCBI's two counts of the
# identities, on the rows and in the Seq-align; rpsblast's search counts one of them
# (`api::run::call_groups`: two searches), each first.
RPS_COUNT_LISTS = [("8", "0"), ("0", "6 qseqid sseqid nident mismatch"), ("9", "6", "12", "5")]
# The lists of deltablast's cells that mix the archive with the organism report, whose hit list is the archive's but
# whose domain sections are not (`api::run::call_groups`: two searches), each first.
ARCHIVE_APART_LISTS = [("11", "18"), ("18", "11")]
# The lists of the cells of the family hlb and of `SPLIT_DATABASES` whose first format prefetches no sequence and reads
# none (`blastdb::PrefetchFormat`), before one that does both (line DBID hlb-mix5-scope): the later format reads the
# records of its own run's loads, with the prefetch.
NO_PREFETCH_FIRST_LISTS = [("8", "6"), ("11", "6"), ("8", "5")]
# Outfmt 5, whose scope is the run's, beside a table, whose scope is a query batch's.
RUN_SCOPE_LISTS = [("5", "6"), ("6", "5"), ("5", "7")]
# Two databases of one accession, by program: the record that a query batch writes for the second one's sequence is the
# first one's where that batch loads it (the shape O2 of the family hlb, whose rows have no cell of these programs).
SPLIT_DATABASES = {"blastn": ("xnN", "vnN"), "tblastx": ("xnN", "vnN"), "blastx": ("xpP", "vpP")}
# Lines of warnings that a program posts, each whole.
OWN_WARNINGS = re.compile(rb"(?:Warning: (?:\(\d+\.\d+\) )?\[[a-z]+\] [^\n]*\n)+")
# Lines of warnings and of numbered error posts (`Error: (803.7) ...`) before a run's own error, which follows them.
# Each line matches in one way only (a numbered warning by its number, with or without `[program]` after it), so that a
# match cannot try two ways for every line (CodeQL py/redos).
POSTS_BEFORE_ERROR = re.compile(
    rb"(?:(?:Warning: \[[a-z]+\]|(?:Warning|Error): \(\d+\.\d+\)) [^\n]*\n)+(?=[^\n])")
TIMEOUT = 900
# The classes that stop the line (the lead decides before any fix).
STOP_CLASSES = ("BYTES-DIFFER", "ERROR-TEXT", "MULTI-ONLY-WRITE")
# With LOSAT Web's calls (`--calls`), where each format fails alone but the own: also OVER-REFUSAL (the X7-2h
# completion test: BYTES-DIFFER, MULTI-ONLY-WRITE and OVER-REFUSAL all 0) and POSTS-DIFFER (X7-2h-GATE-STDERR).
WEB_STOP_CLASSES = (*STOP_CLASSES, "OVER-REFUSAL", "POSTS-DIFFER")
CLASSES = ("EQUAL", "OVER-REFUSAL", "COLLATERAL", "BOTH-REFUSE", "ERROR-TEXT-KEPT", "POSTS-DIFFER", "BYTES-DIFFER",
           "ERROR-TEXT", "MULTI-ONLY-WRITE")
# The calls whose error is kept other than the first refused format's alone error, each (cell stem, list) with the
# format whose alone error the call gives. Empty since PR #2285, whose calls give the first refused format's error: the
# three calls of PR #2098's body, "What stays", row 5 (a tblastn or blastx `-subject` call of outfmt 5 and then 0) did
# not. By cell, not by count: a call that fails with another format's error is ERROR-TEXT.
KEPT_ERROR_TEXT: dict[tuple[str, str], str] = {}
# The stop rows the summary lists (the table has every row).
STOP_SHOWN = 200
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
    group: str = "manifest"  # `manifest`, or `scope` for the cells of `scope_cases`
    # The cell's own formats (`--dump-web-argvs`, `--calls`): every format its rows have.
    owns: list[str] = field(default_factory=list)
    # LOSAT Web's calls to run (`--calls`, `web_calls`): (own format, call, list text).
    calls: list[tuple[str, "Call", str]] | None = None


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


# Why the library cannot run a row (`not_run`), as the summary counts the rows not run.
NOT_RUN_PROCESS = "a run directory (cwd=) or a setting of the formatter's process, which a library call does not read"
NOT_RUN_INPUT = "a query or side file the library does not take"
NOT_RUN_IMPORT = "an imported search strategy, which the example does not read as LOSAT Web's adapter does (G2)"


def not_run(row: dict[str, str], known: tuple[str, ...] = PROGRAMS) -> str | None:
    """Why the library cannot run `row` (the conditions of `db_search_fixtures.check_row` for `library`), or why the
    run's mode does not (`known`: the programs that the mode searches, `WEB_PROGRAMS` for LOSAT Web's), or None. A
    row with a `cwd=DIR` token is not run (`db_search_fixtures.process_settings`): the library reads no run directory
    and this driver runs every call in LOSAT/, so such a row would fail alone and in the call alike."""
    if row["program"] not in known:
        return NOT_RUN_WEB["program"]
    if fixtures.process_settings(row):
        return NOT_RUN_PROCESS
    xinclude = fixtures.xinclude
    argv = fixtures.search_argv(row)
    if "-import_search_strategy" in argv:
        return NOT_RUN_IMPORT
    if (("-query" in argv and "-in_pssm" in argv)
            or ("-in_msa" in argv and ("-query" in argv or "-in_pssm" in argv))
            or ("-in_msa" not in argv and any(word in xinclude.ALIGNMENT_OPTIONS for word in argv))
            or "-export_search_strategy" in argv
            or fixtures.query_stdin(row)
            or fixtures.device_mode(row)
            or xinclude.wants_files(row)
            or xinclude.wants_pssm(row)
            or row["query"].startswith(("none:",))):
        return NOT_RUN_INPUT
    return None


def manifest_cases(env: dict[str, str], programs: set[str],
                   families: tuple[str, ...] | None = FAMILIES,
                   known: tuple[str, ...] = PROGRAMS) -> tuple[list[Case], collections.Counter]:
    """The cells of the manifest rows of `families` (None: every family) and the count of rows not run, by
    reason. A program that the mode does not search (not in `known`) is counted so; one that `--programs` leaves out
    (in `known`, not in `programs`) is not counted."""
    rows = [row for row in fixtures.read_manifest()[1]
            if (families is None or fixtures.row_family(row["row_id"]) in families) and row["kind"] == "ncbi"]
    cells: dict[tuple[str, str, str, str], dict] = {}
    skipped: collections.Counter = collections.Counter()
    for row in rows:
        reason = not_run(row, known)
        if reason:
            skipped[f"{row['program']} ({reason})"] += 1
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
        if fixtures.row_family(row["row_id"]) == "hlb":
            lists += [one for one in (*RECORD_SET_LISTS, *NO_PREFETCH_FIRST_LISTS) if one not in lists]
        if program in ("rpsblast", "rpstblastn"):
            lists += RPS_COUNT_LISTS
        if program == "deltablast":
            lists += ARCHIVE_APART_LISTS
        if lists:
            argv = fixtures.search_argv(row)[:-2]
            cases.append(Case(stem, program, argv, fixtures.row_env(row, env), lists,
                              owns=sorted(cell["formats"])))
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


def formats_of(lists: list[tuple[str, ...]]) -> list[str]:
    """The formats of `lists`, each once, in their order: a scope case's own formats (`Case.owns`)."""
    return list(dict.fromkeys(format for one in lists for format in one))


def split_cases(env: dict[str, str], work: Path, programs: set[str]) -> list[Case]:
    """The cells of `SPLIT_DATABASES`: the letters of the two nucleotide databases' records as queries, in both orders,
    in one batch with the prefetch, and in batches of one query with it and without (their files in `work`)."""
    letters = ["".join((ENGINE / f"tests/db_search/multidb/{name}.fa").read_text().splitlines()[1:])
               for name in SPLIT_DATABASES["blastn"]]
    queries = [("nq1", letters[0]), ("nq2", letters[1])]
    cases: list[Case] = []
    for order, records in (("q12", queries), ("q21", queries[::-1])):
        path = work / f"split_{order}.fna"
        path.write_text(fasta(records))
        for program, names in SPLIT_DATABASES.items():
            if program not in programs:
                continue
            argv = ["-db", " ".join(f"tests/db_search/multidb/{name}" for name in names), "-query", str(path)]
            batches = {"BATCH_SIZE": "1"}
            for name, settings, lists in (
                    ("onebatch", {}, NO_PREFETCH_FIRST_LISTS),
                    ("batches", batches, NO_PREFETCH_FIRST_LISTS + RUN_SCOPE_LISTS),
                    ("noprefetch", {**batches, "PRE_FETCH_SEQS_LIMIT": "1"}, RUN_SCOPE_LISTS)):
                cases.append(Case(f"scope.split.{program}.{order}.{name}", program, argv, {**env, **settings},
                                  lists, "scope", formats_of(lists)))
    return cases


def scope_cases(env: dict[str, str], work: Path, programs: set[str], mkdir: bool = False) -> list[Case]:
    """The probe of x72c/r32/probe_before_bs60.log, the repeated-id queries and `split_cases` (their files in `work`,
    made where `mkdir`)."""
    if mkdir:
        work.mkdir(parents=True, exist_ok=True)
    cases: list[Case] = []
    scope_lists = [("5", "6 qseqid sseqid slen sseq"), ("5", "0"), ("5", "15")]
    if "blastp" in programs:
        for order, records in (("first", [("lcl|kco1 mine", SHORT), ("lcl|zz other", KCO1)]),
                               ("later", [("lcl|zz other", KCO1), ("lcl|kco1 mine", SHORT)])):
            path = work / f"probe_bs60_{order}.faa"
            path.write_text(fasta(records))
            argv = ["-db", "tests/db_search/kb12c/kcp", "-query", str(path), "-evalue", "1e-10", "-parse_deflines"]
            cases.append(Case(f"scope.probe_bs60.{order}", "blastp", argv, {**env, "BATCH_SIZE": "60"},
                              scope_lists, "scope", formats_of(scope_lists)))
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
                                  repeat_lists, "scope", formats_of(repeat_lists)))
    return cases + split_cases(env, work, programs)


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


# The formats written to files (`-out` and side files next to it): LOSAT Web writes them so (the example's
# `OutputSink::File`), and a run alone of them to standard output is refused ("Please provide a file name").
FILE_FORMATS = ("13", "14")
# The `-out` name of a call of LOSAT Web's form and of a run alone of outfmt 13 or 14: the side files of both are
# `<OUT_NAME>_<n>.json` or `.xml` (named by `-out`), which their master files list.
OUT_NAME = "mfdout"


def files_stream(master: Path, out: Path) -> bytes:
    """The report of outfmt 13 or 14: its master file `master` and the side files named by `-out` `out`
    (`<out>_<n>.json`, `.xml`), each after its name's end."""
    parts = [master.read_bytes() if master.is_file() else b""]
    for one in sorted(out.parent.glob(out.name + "_*")):
        parts.append(one.name[len(out.name):].encode() + b"\0" + one.read_bytes())
    return b"\0\0".join(parts)


def run_alone(example: Path, case: Case, outfmt: str, work: Path) -> Result:
    """`outfmt` alone: outfmt 13 and 14 with `-out` (as LOSAT Web writes them, `files_stream`), any other to standard
    output (`run_call`)."""
    if outfmt.split()[0] not in FILE_FORMATS:
        return run_call(example, case, (outfmt,), work)
    target = work / f"alone{outfmt.split()[0]}"
    shutil.rmtree(target, ignore_errors=True)
    target.mkdir(parents=True)
    out = target / OUT_NAME
    command = [str(example), case.program, *case.argv, "-num_threads", "1", "-outfmt", outfmt, "-out", str(out)]
    try:
        done = subprocess.run(command, capture_output=True, cwd=ENGINE, env=case.env, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return Result(-1, [b""], b"timeout", True)
    return Result(done.returncode, [files_stream(out, out)], done.stderr)


def same_stream(format: str, alone: bytes, multi: bytes) -> bool:
    """Equal bytes; SAM (17) but for the CL tag of its @PG line (`db_search_fixtures.strip_sam_cl`)."""
    if format.split()[0] == "17":
        return fixtures.strip_sam_cl(alone) == fixtures.strip_sam_cl(multi)
    return alone == multi


def list_text(formats: tuple[str, ...]) -> str:
    """The list as the table's `list` column and `KEPT_ERROR_TEXT` name it: `[5,0]`."""
    return "[" + ",".join(formats) + "]"


def classify(format: str, position: int, formats: tuple[str, ...], alone: dict[str, Result], multi: Result,
             kept: str | None = None, argv: Sequence[str] = ()) -> str:
    """The class of `format` at `position` of the call `formats` (module docstring). `kept`: the format whose
    alone error the call keeps (`KEPT_ERROR_TEXT` of the cell and list), or None. `argv`: the cell's words, which
    decide the format whose posts are the call's (`lead_format`)."""
    one = alone[format]
    if one.rc == 0:
        if multi.rc == 0:
            return "EQUAL" if same_stream(format, one.streams[0], multi.streams[position]) else "BYTES-DIFFER"
        return "OVER-REFUSAL" if all(alone[other].rc == 0 for other in formats) else "COLLATERAL"
    if multi.rc == 0:
        return "MULTI-ONLY-WRITE"
    first_refused = next(other for other in formats if alone[other].rc != 0)
    first = lead_format(formats, argv)
    lead = None if position == first else posts_before_error(alone[formats[first]])
    if format != first_refused or fails_as_alone(one.stderr, multi.stderr, lead):
        return "BOTH-REFUSE"
    if kept is not None and multi.stderr == alone[kept].stderr:
        return "ERROR-TEXT-KEPT"
    return "ERROR-TEXT"


def lead_format(formats: tuple[str, ...], argv: Sequence[str]) -> int:
    """The position of the format whose posts are the call's diagnostics (`api::run_collect`): the first above 4 where
    `-num_descriptions` or `-num_alignments` is given and the call has one (its search comes first), else the first."""
    if "-num_descriptions" in argv or "-num_alignments" in argv:
        return next((at for at, format in enumerate(formats) if int(format.split()[0]) > 4), 0)
    return 0


def posts_before_error(lead: Result) -> bytes:
    """What the call's first format (`lead_format`), of the run alone `lead`, posts before a failing format's error: its
    whole standard error where it writes alone, else its posts before its own error (`POSTS_BEFORE_ERROR`)."""
    if lead.rc == 0:
        return lead.stderr
    posts = POSTS_BEFORE_ERROR.match(lead.stderr)
    return posts.group() if posts else b""


def fails_as_alone(alone: bytes, multi: bytes, lead: bytes | None) -> bool:
    """Whether the standard error `multi` of a failed library call is that of its first refused format's run alone,
    `alone`. `lead`: the posts of the call's first format (`posts_before_error`), where that one is not the refused
    format: they are the call's, and what the refused format alone posts before its error goes to no one: its own
    warnings (`OWN_WARNINGS`; `-sorthits` beside a format above 4) and lines that `lead` has, which the call posts
    once; None where it is the refused format."""
    if lead is None:
        return multi == alone
    if not multi.startswith(lead):
        return False
    error = multi[len(lead):]
    if alone == error:
        return True
    if not error or not alone.endswith(error):
        return False
    lost = alone[:-len(error)].splitlines(keepends=True)
    return all(OWN_WARNINGS.fullmatch(line) or line in lead.splitlines(keepends=True) for line in lost)


def first_line(data: bytes) -> str:
    text = data.decode(errors="replace").strip().splitlines()
    return text[0][:200].replace("\t", " ") if text else ""


def table_rows(case: Case, alone: dict[str, Result], multis: dict[tuple[str, ...], Result]) -> list[list[str]]:
    rows = []
    for formats, multi in multis.items():
        kept = KEPT_ERROR_TEXT.get((case.stem, list_text(formats)))
        for position, format in enumerate(formats):
            one = alone[format]
            cls = classify(format, position, formats, alone, multi, kept, case.argv)
            note = ("timeout; " if multi.timeout or one.timeout else "") + (first_line(multi.stderr) if multi.rc else "")
            rows.append([case.stem, list_text(formats), format, cls, case.program, str(one.rc),
                         str(multi.rc), str(len(one.streams[0])), str(len(multi.streams[position])),
                         "y" if one.stderr == multi.stderr else "n", note])
    return rows


def run_case(example: Path, case: Case, work: Path) -> tuple[list[list[str]], collections.Counter]:
    """The rows of the lists of `case` (`Case.lists`), or of LOSAT Web's calls where it has them (`Case.calls`)."""
    if case.calls is not None:
        return run_web_case(example, case, work)
    work.mkdir(parents=True)
    try:
        alone = {format: run_call(example, case, (format,), work)
                 for format in sorted({format for one in case.lists for format in one})}
        multis = {formats: run_call(example, case, formats, work) for formats in case.lists}
        return table_rows(case, alone, multis), collections.Counter()
    finally:
        shutil.rmtree(work, ignore_errors=True)


# --- LOSAT Web's calls (--dump-web-argvs, --calls) ----------------------------------------------------


class WebFormat(NamedTuple):
    """A format of a call of LOSAT Web: its outfmt, whether it fails the call (`FailsCall`), and its formatting
    handler's warnings (`run::handler_warnings`, web_calls' `handler`): the search writes those of the call's first
    format, and LOSAT Web adds a later format's to stream 3 after the call's diagnostics."""

    outfmt: str
    fails: bool
    handler: bytes = b""


# A call of LOSAT Web: its formats in order.
Call = tuple[WebFormat, ...]
# The key of a cell's own format in the argv lines and the calls: `<stem> | <own>`.
WEB_KEY = " | "
# Why a cell, an own format or a call of LOSAT Web is not run (`--calls`), as the summary counts them; G2 = lead ruling
# G2 (2026-12-17): what the example does not make as LOSAT Web's adapter does.
NOT_RUN_WEB = {
    "program": "LOSAT Web does not search with the program",
    "argv": "LOSAT Web's adapter does not parse the argv (web_calls error)",
    "masker": "window masker counts, which the example does not read as LOSAT Web's adapter does (G2)",
    "pssm": "PSSM files of a call without the argv's own format, which LOSAT Web's adapter keeps for no one (G2)",
    "silent": "a silent end (NativeError::silent_end), which LOSAT Web's adapter does not have (G2)",
}
MASKER_OPTIONS = ("-window_masker_db", "-window_masker_taxid")
PSSM_OPTIONS = ("-out_pssm", "-out_ascii_pssm")
# The note of a row of a failed call of the other search whose own format fails alone (`ended_by_own`): LOSAT Web's run
# does not complete (it fails with the own search's error, or hangs in that search where the own format's run alone
# timed out), and stream 3 shows nothing of this call.
OWN_FAILS_NOTE = "own format fails alone (LOSAT Web's run does not complete and shows nothing of this call); "


@dataclass
class WebResult:
    """A call of LOSAT Web's form: its status, each format's report, each format's refusal (failing alone) or None,
    the call's error (`<out>.error`, else its standard error), whether it ended without a post, its standard error
    (the call's diagnostics: what it posts for its first format), each format's receiver (`<out>.<n>.posts`,
    `ReportOutputs::later_warnings`: what it posts for the format besides the diagnostics) and the lines of it that
    the diagnostics hold too (`<out>.<n>.copied`, `LaterPosts::copies`), by position the whole standard error of a
    format that the caller has in place of its receiver, with the lines of it that its reports write
    (`LaterPosts::alone`: `<out>.<n>.rerun`, `.rerun_posts`), and, for a failed call of the other search
    (`own_needed`), whether the argv's own format fails alone (an error, or a timeout): LOSAT Web's run then does not
    complete and shows nothing of this call (set by the runner, `run_web_case` and the matrix's `run_variant`)."""

    rc: int
    streams: list[bytes]
    refused: list[bytes | None]
    error: bytes
    silent: bool = False
    timeout: bool = False
    diagnostics: bytes = b""
    posts: list[bytes] = field(default_factory=list)
    copied: list[bytes] = field(default_factory=list)
    reruns: dict[int, tuple[bytes, bytes]] = field(default_factory=dict)
    own_fails: bool = False


def web_argv(case: Case, own: str) -> list[str]:
    """The argv of `case` with its own format `own`, as every run of the driver gives it (`run_call`)."""
    return [*case.argv, "-num_threads", "1", "-outfmt", own]


def web_argv_lines(cases: list[Case]) -> str:
    """The lines that `web/adapter/examples/web_calls` reads: `<stem> | <own><TAB><program><TAB><word>...`."""
    return "".join(f"{case.stem}{WEB_KEY}{own}\t" + "\t".join([case.program, *web_argv(case, own)]) + "\n"
                   for case in cases for own in case.owns)


def read_calls(text: str) -> dict[tuple[str, str], list[Call] | str]:
    """The JSON lines of `web_calls`: by (stem, own), the calls, or the adapter's error for the argv."""
    calls: dict[tuple[str, str], list[Call] | str] = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        entry = json.loads(line)
        stem, own = entry["key"].split(WEB_KEY, 1)
        calls[(stem, own)] = entry["error"] if "error" in entry else [
            tuple(WebFormat(format["outfmt"], format["fails"] == "call", format.get("handler", "").encode())
                  for format in call) for call in entry["calls"]]
    return calls


def call_text(call: Call, own: str) -> str:
    """The table's `list` of a call: `[6*,7,11,0]` (`*`: FailsCall), `[0]/own=5` where it has no FailsCall format."""
    text = "[" + ",".join(format.outfmt + ("*" if format.fails else "") for format in call) + "]"
    return text if any(format.fails for format in call) else f"{text}/own={own}"


def web_calls(case: Case, calls: dict[tuple[str, str], list[Call] | str],
              skipped: collections.Counter) -> list[tuple[str, Call, str]]:
    """The calls of `case` to run, each once: (own, call, list text). A call of the own format alone is its run alone
    and is not run; an own format whose argv the adapter refuses, and what the example does not make as the adapter
    does (G2), are counted in `skipped`."""
    if any(word in MASKER_OPTIONS for word in case.argv):
        skipped[f"{case.program} cell ({NOT_RUN_WEB['masker']})"] += 1
        return []
    runs: dict[str, tuple[str, Call]] = {}
    for own in case.owns:
        entry = calls.get((case.stem, own))
        if entry is None:
            raise SystemExit(f"--calls has no line for {case.stem}{WEB_KEY}{own}: write the argvs again "
                             "(--dump-web-argvs) and run web_calls on them")
        if isinstance(entry, str):
            skipped[f"{case.program} own format ({NOT_RUN_WEB['argv']})"] += 1
            continue
        for call in entry:
            if len(call) == 1 and call[0].fails:
                continue
            if (case.program == "psiblast" and not any(format.fails for format in call)
                    and any(word in PSSM_OPTIONS for word in case.argv)):
                skipped[f"{case.program} call ({NOT_RUN_WEB['pssm']})"] += 1
                continue
            runs.setdefault(call_text(call, own), (own, call))
    return [(own, call, text) for text, (own, call) in runs.items()]


def run_web_call(example: Path, case: Case, own: str, call: Call, work: Path) -> WebResult:
    """`call` in one call of LOSAT Web's form (the example's `-outfmt`, `-outfmt_alone`, `-outfmt_own`), to `-out
    <work>/<OUT_NAME>` (the reports `<OUT_NAME>.<n>`, and the files of `library_command_line`'s Web call form beside
    them)."""
    command = [str(example), case.program, *case.argv, "-num_threads", "1"]
    for format in call:
        command += ["-outfmt" if format.fails else "-outfmt_alone", format.outfmt]
    if not any(format.fails for format in call):
        command += ["-outfmt_own", own]
    out = work / OUT_NAME
    for stale in work.glob(OUT_NAME + "*"):
        stale.unlink()
    command += ["-out", str(out)]
    try:
        done = subprocess.run(command, capture_output=True, cwd=ENGINE, env=case.env, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return WebResult(-1, [b""] * len(call), [None] * len(call), b"timeout", timeout=True)

    def read(name: str) -> bytes | None:
        path = Path(f"{out}{name}")
        return path.read_bytes() if path.exists() else None

    numbers = range(1, len(call) + 1)
    error = read(".error")
    streams = [files_stream(Path(f"{out}.{number}"), out) if format.outfmt.split()[0] in FILE_FORMATS
               else read(f".{number}") or b"" for number, format in zip(numbers, call)]
    reruns = {number - 1: (posted, read(f".{number}.rerun_posts") or b"") for number in numbers
              if (posted := read(f".{number}.rerun")) is not None}
    return WebResult(done.returncode, streams, [read(f".{number}.refused") for number in numbers],
                     done.stderr if error is None else error, read(".silent") is not None,
                     diagnostics=done.stderr, posts=[read(f".{number}.posts") or b"" for number in numbers],
                     copied=[read(f".{number}.copied") or b"" for number in numbers], reruns=reruns)


def same_error(alone: bytes, error: bytes) -> bool:
    """Whether a run alone's standard error ends with `error` (its warnings come before it), the line feeds at their
    ends left out. An error of line feeds only (`silenced`) is compared with them: without them it would be empty and
    match no run alone."""
    if silenced(error):
        return alone == error or alone.endswith(b"\n" + error)
    alone, error = alone.rstrip(b"\n"), error.rstrip(b"\n")
    return bool(error) and (alone == error or alone.endswith(b"\n" + error))


def silenced(error: bytes) -> bool:
    """Whether `error` is line feeds only: what the command line writes for its error after NCBI's object manager
    failed the diagnostic stream (`cli::catch_all_text`; the `-in_pssm` cells `d3.om`, line RG-XT U7SELF
    2026-12-23). Such an error matches a run alone whose standard error ends with the same line feeds after a line's
    end. The bytes cannot tell those line feeds from the end of another error that ends with an empty line (`Error:
    X` and an empty line): where the posts are compared (`compared_posts`), that run alone's error line is a post the
    call lacks, POSTS-DIFFER; where they are not (a format refused in a failed call of the own search, which LOSAT
    Web does not show), its row is BOTH-REFUSE."""
    return bool(error) and not error.strip(b"\n")


def post_lines(text: bytes) -> list[bytes]:
    """The lines of a standard error, each with its line feed (a last line without one as it is), as LOSAT Web
    counts them (`split_inclusive` on the line feed)."""
    lines = [line + b"\n" for line in text.split(b"\n")]
    lines[-1] = lines[-1][:-1]
    return [line for line in lines if line]


def added(texts: list[bytes], held: bytes, shared: collections.Counter | None = None) -> bytes:
    """What LOSAT Web adds for a format to a stream 3 that holds the text `held` (`Diagnostics::added` of
    web/adapter/src/run.rs, which test_multi_format_diff.AdapterRuleTests pins): the lines of `texts`, the parts of
    one run's standard error beside the lines `shared` of it (`shared_lines`; None: `texts` is all of it), whose
    copies so far, counted on top of `shared`, outnumber the copies held."""
    held_copies = collections.Counter(post_lines(held))
    copies = collections.Counter(shared or ())
    kept: list[bytes] = []
    for line in (line for text in texts for line in post_lines(text)):
        copies[line] += 1
        if copies[line] > held_copies[line]:
            kept.append(line)
    return b"".join(kept)


def before_error(text: bytes, error: bytes) -> bytes:
    """`text`, a run's standard error that ends with `error` (`same_error`), without that error: what the run posted
    before it."""
    if silenced(error):
        return text[:len(text) - len(error)]
    text, error = text.rstrip(b"\n"), error.rstrip(b"\n")
    return text[:len(text) - len(error)]


def split_lines(text: bytes, count: int) -> tuple[bytes, bytes]:
    """`text` as its first `count` lines (`post_lines`) and the lines after them."""
    lines = post_lines(text)
    return b"".join(lines[:count]), b"".join(lines[count:])


def receiver_of(position: int, multi: WebResult) -> bytes:
    """The receiver of the format at `position` of the call (`<out>.<n>.posts`; empty where the call wrote none)."""
    return multi.posts[position] if position < len(multi.posts) else b""


def shared_lines(call: Call, multi: WebResult) -> collections.Counter:
    """The lines that the run of every format of a call that completes writes, with their copies
    (`Diagnostics::shared`): the call's diagnostics without its first format's formatting handler's warnings and
    without what its formats' reports wrote there, which their receivers note (`WebResult.copied`)."""
    shared = collections.Counter(post_lines(multi.diagnostics))
    for text in (call[0].handler, *multi.copied):
        shared -= collections.Counter(post_lines(text))
    return shared


def unwritten_lines(position: int, call: Call, multi: WebResult) -> collections.Counter:
    """The lines of `shared_lines` beyond those that the whole standard error of the format at `position`
    (`WebResult.reruns`) holds itself (`Diagnostics::unwritten`): without the format's formatting handler's warnings
    and without what its reports wrote there."""
    posted, receiver = multi.reruns[position]
    own = collections.Counter(post_lines(posted))
    for text in (call[position].handler, receiver):
        own -= collections.Counter(post_lines(text))
    return shared_lines(call, multi) - own


def first_added(call: Call, multi: WebResult) -> bytes:
    """The lines that the receiver of the call's first format adds to the call's diagnostics, which hold its formatting
    handler's warnings (`later_added`)."""
    return later_added(0, call, multi)


def first_posts(call: Call, multi: WebResult) -> bytes:
    """What a call that completes posts for its first format: its diagnostics (its standard error) and the lines that
    the first format's receiver adds to them (`first_added`)."""
    return multi.diagnostics + first_added(call, multi)


def format_posts(position: int, call: Call, posted: bytes, multi: WebResult) -> tuple[bytes, bytes]:
    """`posted`, what the run alone of the format at `position` of LOSAT Web's call posts, and what the call posts for
    the format, as (alone, call). The call's first format: `posted` against the call's diagnostics (its standard
    error) and the lines that its receiver adds to them (`first_posts`; a first format refused in the call:
    `lead_posts`). A later format: the lines that `posted` adds to the call's diagnostics, against what LOSAT Web
    adds for it after them (`search_all`): its formatting handler's warnings (`WebFormat.handler`) and its receiver
    (`<out>.<n>.posts`), as LOSAT Web counts them (`added`), with the diagnostics alone held (`later_added`).
    `search_all` holds by then also what the call's earlier formats added and their refusals, so it adds less for a
    format whose line an earlier format added: a row of a receiver that lacks such a line is the library's, not one
    of stream 3."""
    if position == 0:
        return posted, first_posts(call, multi)
    return added([posted], multi.diagnostics), later_added(position, call, multi)


def later_added(position: int, call: Call, multi: WebResult) -> bytes:
    """What LOSAT Web adds to the call's diagnostics for its format at `position` (`search_all`): the formatting
    handler's warnings (`WebFormat.handler`; the search writes its first format's), then its receiver, counted on top of
    the lines that the run of every format writes (`added`, `shared_lines`); for a format whose whole standard error
    the caller has (`WebResult.reruns`), all of it, in its order, counted on top of the lines that it did not write
    itself (`Diagnostics::alone`, `unwritten_lines`), then the lines of its handler's warnings not held then."""
    handler = call[position].handler if position else b""
    if position in multi.reruns:
        whole = added([multi.reruns[position][0]], multi.diagnostics, unwritten_lines(position, call, multi))
        return whole + added([handler], multi.diagnostics + whole)
    return added([handler, receiver_of(position, multi)], multi.diagnostics, shared_lines(call, multi))


def web_posts(position: int, call: Call, alone: Result, multi: WebResult) -> tuple[bytes, bytes]:
    """What the format at `position` of LOSAT Web's call posts where the call writes it, and what its run alone
    posts, as (alone, call): `format_posts` of its run alone's standard error."""
    return format_posts(position, call, alone.stderr, multi)


def refused_posts(position: int, call: Call, alone: dict[str, Result], multi: WebResult) -> bytes | None:
    """What the run alone of the format at `position` posts before its error, where the call refused that format with
    the format's alone error (`same_error`: BOTH-REFUSE in a call that completes); else None."""
    one, refusal = alone[call[position].outfmt], multi.refused[position]
    if refusal is None or one.rc == 0 or not same_error(one.stderr, refusal):
        return None
    return before_error(one.stderr, refusal)


def first_served(multi: WebResult) -> int | None:
    """The position of the first format that the search of a call that completes writes to its end (not refused in it,
    and not ended by a run alone, `WebResult.reruns`): what its reports post is in the call's diagnostics; or None."""
    return next((position for position, refusal in enumerate(multi.refused)
                 if refusal is None and position not in multi.reruns), None)


def unposted(text: bytes, posts: list[bytes]) -> bytes:
    """The lines of `text`, each copy in its order, that none of `posts` holds that many times: the lines that no
    one of the texts `posts` accounts for."""
    most: collections.Counter = collections.Counter()
    for one in posts:
        for line, count in collections.Counter(post_lines(one)).items():
            most[line] = max(most[line], count)
    copies: collections.Counter = collections.Counter()
    kept: list[bytes] = []
    for line in post_lines(text):
        copies[line] += 1
        if copies[line] > most[line]:
            kept.append(line)
    return b"".join(kept)


def held_lines(text: bytes, start: bytes, held: bytes) -> bytes:
    """The lines of `text`, each copy in its order, that the text `held` holds after its beginning `start`: a copy of
    a line beyond as many as `start` holds and within as many as `held` holds."""
    start_copies, held_copies = collections.Counter(post_lines(start)), collections.Counter(post_lines(held))
    copies: collections.Counter = collections.Counter()
    kept: list[bytes] = []
    for line in post_lines(text):
        copies[line] += 1
        if start_copies[line] < copies[line] <= held_copies[line]:
            kept.append(line)
    return b"".join(kept)


def owned_posts(text: bytes, start: bytes, held: bytes) -> bytes:
    """`text`, what a run alone posts, by owner against a call whose diagnostics are `held` and whose start of them
    `start` is another format's: the lines of `text` that `held` holds after `start` (`held_lines`), in their order,
    then those beyond `held` (`added`), in theirs. LOSAT Web writes the diagnostics, then what it adds for each format
    after them (`search_all`), so the place of a line of one kind against the other is the adapter's fixed rule."""
    return held_lines(text, start, held) + added([text], held)


def in_order(text: bytes, rest: bytes) -> bytes:
    """`text` where its lines come in the lines of `rest` in their order (an ordered subsequence, each copy at a later
    line); else the lines that came so, then the lines of `rest` after the last of them (a text other than `text`)."""
    lines, kept, at = post_lines(rest), [], 0
    for line in post_lines(text):
        found = next((index for index in range(at, len(lines)) if lines[index] == line), None)
        if found is None:
            return b"".join(kept + lines[at:])
        kept.append(line)
        at = found + 1
    return b"".join(kept)


def diagnostics_split(call: Call, lead: bytes, multi: WebResult) -> tuple[bytes, bytes]:
    """The call's diagnostics, where its first format was refused with its alone error after posting `lead`
    (`refused_posts`), as the start that is that format's and the rest, which the search wrote on for the formats
    after it: the start has as many lines as `lead`, but those of `lead` that the format's receiver adds (LOSAT Web
    adds them after the diagnostics, `search_all`)."""
    receiver = first_added(call, multi)
    return split_lines(multi.diagnostics, len(post_lines(unposted(lead, [receiver]))))


def lead_posts(call: Call, alone: dict[str, Result], lead: bytes, multi: WebResult) -> tuple[bytes, bytes]:
    """The call's first format, refused in a call that completes with its alone error, whose run alone posts `lead`
    before that error (`refused_posts`), as (alone, call), by owner (`owned_posts`): the lines of `lead` that the
    diagnostics hold, then those beyond them, against the start of the diagnostics that is its own
    (`diagnostics_split`), then what its receiver adds to them. The rest of the diagnostics goes with the call's first
    written format (`rest_posts`). Where the call writes no format (each refused alone), each line of the rest must be
    one that a later format's run alone posts after the start (`later_held`), and one that none posts is added to the
    call's side (`unposted`); the order of each later format's lines in the rest is checked on its row
    (`refused_rest_posts`)."""
    head, rest = diagnostics_split(call, lead, multi)
    posts = (owned_posts(lead, b"", multi.diagnostics),
             head + first_added(call, multi))
    if first_served(multi) is not None:
        return posts
    laters = [later_held(position, call, alone, head, multi) for position in range(1, len(call))]
    return posts[0], posts[1] + unposted(rest, laters)


def later_held(position: int, call: Call, alone: dict[str, Result], head: bytes, multi: WebResult) -> bytes:
    """The lines that the run alone of the later format at `position` posts (before its error where the call refused
    it with its alone error, else its whole standard error) and that the call's diagnostics hold after their start
    `head`, which is a refused first format's (`diagnostics_split`)."""
    posted = refused_posts(position, call, alone, multi)
    return held_lines(alone[call[position].outfmt].stderr if posted is None else posted, head, multi.diagnostics)


def rest_posts(position: int, call: Call, lead: bytes, posted: bytes, multi: WebResult) -> tuple[bytes, bytes]:
    """The call's first written format at `position` (`first_served`) after a first format refused in the call with
    its alone error, whose run alone posts `lead` before it (`refused_posts`; LOSAT Web's call of the other search,
    `[6,7]/own=5`), as (alone, call), by owner (`owned_posts`): the lines of its run alone's standard error `posted`
    that the diagnostics hold after the refused format's start (`diagnostics_split`), in their order, against that
    rest of the diagnostics, which the search wrote on for the formats after the refused one and stream 3 shows (its
    run alone runs to the end, so it posts each line of it); then its lines beyond the diagnostics against what LOSAT
    Web adds for it after them, as for a later format (`later_added`)."""
    head, rest = diagnostics_split(call, lead, multi)
    return owned_posts(posted, head, multi.diagnostics), rest + later_added(position, call, multi)


def refused_rest_posts(position: int, call: Call, lead: bytes, posted: bytes, multi: WebResult
                       ) -> tuple[bytes, bytes]:
    """A later format refused with its alone error after posting `posted`, in a call that writes no format and whose
    first format was refused so after posting `lead`, as (alone, call), by owner (`owned_posts`): its lines that the
    diagnostics hold after the refused first format's start (`diagnostics_split`), against the same lines where they
    come in that rest in their order (`in_order`; the rest also holds the other later formats' lines, and each of its
    lines is accounted for on the first format's row, `lead_posts`), then its lines beyond the diagnostics against what
    LOSAT Web adds for it after them (`later_added`)."""
    head, rest = diagnostics_split(call, lead, multi)
    held = held_lines(posted, head, multi.diagnostics)
    return owned_posts(posted, head, multi.diagnostics), in_order(held, rest) + later_added(position, call, multi)


def failed_posts(position: int, call: Call, alone: dict[str, Result], multi: WebResult
                 ) -> tuple[bytes, bytes] | None:
    """`compared_posts` of a call that failed, for a format that fails alone with the call's error (`same_error`),
    else None:
    - a call of the argv's own search (it has a FailsCall format): its first FailsCall format that fails alone, its
      run alone's standard error against the call's whole standard error, the diagnostics and then the error as the
      example writes them (LOSAT Web: stream 3 up to the run's error, then the error; `search_all`); the other formats
      of that call are not compared (stream 3 holds nothing of theirs);
    - a call of the other search (no FailsCall format) where the own format passes alone (`WebResult.own_fails`
      false): its error does not end LOSAT Web's run, which completes, and `search_all` writes that search's warnings,
      then the formatting handler's warnings of each of its formats after the first, then its error, which stands for
      each of its formats (their refusals are not shown, nor their receivers). The first format: its run alone's
      standard error against the call's whole standard error; a later format: the lines that its run alone's posts
      before its error add to the call's diagnostics before the error, against what its handler's warnings add to
      them (`added`). Where the own format fails alone too (`ended_by_own`), LOSAT Web's run does not complete and
      stream 3 holds nothing of this call: not compared. A call that timed out is compared as where the own format
      passes alone, with its error `timeout` (`own_needed`)."""
    format = call[position]
    one = alone[format.outfmt]
    if one.rc == 0 or not same_error(one.stderr, multi.error):
        return None
    if any(other.fails for other in call):
        first = next((other.outfmt for other in call if other.fails and alone[other.outfmt].rc != 0), None)
        return (one.stderr, multi.diagnostics) if format.outfmt == first else None
    if ended_by_own(call, multi):
        return None
    if position == 0:
        return one.stderr, multi.diagnostics
    held = (before_error(multi.diagnostics, multi.error) if same_error(multi.diagnostics, multi.error)
            else multi.diagnostics)
    return added([before_error(one.stderr, multi.error)], held), added([format.handler], held)


def compared_posts(position: int, call: Call, alone: dict[str, Result], multi: WebResult
                   ) -> tuple[bytes, bytes] | None:
    """What the run alone of the format at `position` of LOSAT Web's call posts and what the call posts for it, as
    (alone, call), where the gate compares them (module docstring), else None:
    - a format that the call writes (rc 0 alone and in the call, not refused): `web_posts`; the call's first written
      format after a first format refused with its alone error: `rest_posts`;
    - a format refused in a call that completes, with its alone error (`same_error`): its run alone's posts before
      that error against what the call posts for it before its refusal (`format_posts`; LOSAT Web writes the
      refusal after them, `search_all`), the error itself judged by `same_error`; the call's first format so:
      `lead_posts`; a later one where the first was refused so and the call writes no format: `refused_rest_posts`;
    - a call that failed: `failed_posts`.
    A first format that the call refuses otherwise (OVER-REFUSAL, ERROR-TEXT) and a format that the call writes and
    that fails alone (MULTI-ONLY-WRITE) are stop rows without posts compared: the rest of the diagnostics is compared
    once such a row is fixed."""
    format = call[position]
    one, refused = alone[format.outfmt], multi.refused[position]
    if multi.rc != 0:
        return failed_posts(position, call, alone, multi)
    lead = refused_posts(0, call, alone, multi)
    if refused is None:
        if one.rc != 0:
            return None
        if lead is not None and position == first_served(multi):
            return rest_posts(position, call, lead, one.stderr, multi)
        return web_posts(position, call, one, multi)
    posted = refused_posts(position, call, alone, multi)
    if posted is None:
        return None
    if position == 0:
        return lead_posts(call, alone, posted, multi)
    if lead is not None and first_served(multi) is None:
        return refused_rest_posts(position, call, lead, posted, multi)
    return format_posts(position, call, posted, multi)


def own_needed(call: Call, multi: WebResult) -> bool:
    """Whether a runner needs the argv's own format's run alone for `call` (`WebResult.own_fails`): a call of the other
    search (no FailsCall format) that failed with an error, whose formats LOSAT Web shows only where the own search
    completes. Not one that timed out (review RV_U7 R4-1): a timeout is a hang, not an error that ends the call, and
    LOSAT Web's run hangs in it wherever it reaches it (where the own search comes first and fails, the run ends before
    it and its rows judge the library's call, which hangs), so the own format's run alone decides nothing for it and
    the call is judged as where that format passes alone: its error `timeout` is ERROR-TEXT, a stop row."""
    return multi.rc != 0 and not multi.timeout and not any(format.fails for format in call)


def ended_by_own(call: Call, multi: WebResult) -> bool:
    """Whether LOSAT Web's run does not complete before it shows anything of `call`: a failed call of the other search
    that did not time out (`own_needed`) whose own format fails alone (`WebResult.own_fails`)."""
    return own_needed(call, multi) and multi.own_fails


def shown_error(position: int, call: Call, multi: WebResult) -> bytes | None:
    """The error that LOSAT Web gives the format at `position` of the call: in a failed call of the other search (no
    FailsCall format), the call's error, which `search_all` gives each of that search's formats where the own search
    completes (their refusals are not shown; where the own format fails alone, `ended_by_own`, the run does not
    complete and shows nothing of the call instead, and the row's note says so; a call that timed out gives `timeout`);
    else the format's refusal (`<out>.<n>.refused`); else the call's error where the call failed; else None."""
    if multi.rc != 0 and not any(format.fails for format in call):
        return multi.error
    refused = multi.refused[position]
    if refused is not None:
        return refused
    return multi.error if multi.rc != 0 else None


def classify_web(position: int, call: Call, alone: dict[str, Result], multi: WebResult) -> str:
    """The class of the format at `position` of LOSAT Web's call `call` (module docstring)."""
    outfmt = call[position].outfmt
    one, refused = alone[outfmt], multi.refused[position]
    compared = compared_posts(position, call, alone, multi)

    def posting(cls: str) -> str:
        return cls if compared is None or compared[0] == compared[1] else "POSTS-DIFFER"

    if one.rc == 0:
        if refused is not None:
            return "OVER-REFUSAL"
        if multi.rc == 0:
            return posting("EQUAL") if same_stream(outfmt, one.streams[0], multi.streams[position]) else "BYTES-DIFFER"
        return ("COLLATERAL" if any(other.fails and alone[other.outfmt].rc != 0 for other in call)
                else "OVER-REFUSAL")
    if refused is not None or (multi.rc != 0 and not any(other.fails for other in call)):
        if ended_by_own(call, multi):
            # Nothing of this call on stream 3: the own search's error ends LOSAT Web's run (module docstring).
            return "BOTH-REFUSE"
        error = shown_error(position, call, multi)
        return posting("BOTH-REFUSE") if error is not None and same_error(one.stderr, error) else "ERROR-TEXT"
    if multi.rc == 0:
        return "MULTI-ONLY-WRITE"
    first = next((other.outfmt for other in call if other.fails and alone[other.outfmt].rc != 0), None)
    return "ERROR-TEXT" if outfmt == first and not same_error(one.stderr, multi.error) else posting("BOTH-REFUSE")


def web_rows(case: Case, text: str, call: Call, alone: dict[str, Result], multi: WebResult) -> list[list[str]]:
    rows = []
    for position, format in enumerate(call):
        outfmt = format.outfmt
        one, refused = alone[outfmt], multi.refused[position]
        cls = classify_web(position, call, alone, multi)
        error = shown_error(position, call, multi)
        note = (("timeout; " if multi.timeout or one.timeout else "")
                + (OWN_FAILS_NOTE if ended_by_own(call, multi) else "")
                + (first_line(error) if error is not None else ""))
        compared = compared_posts(position, call, alone, multi)
        if compared is not None:
            same = "y" if compared[0] == compared[1] else "n"
        else:
            same = "-" if one.rc == 0 or error is None else "y" if same_error(one.stderr, error) else "n"
        rows.append([case.stem, text, outfmt, cls, case.program, str(one.rc),
                     f"{multi.rc}{'r' if refused is not None else ''}", str(len(one.streams[0])),
                     str(len(multi.streams[position])), same, note])
    return rows


def run_web_case(example: Path, case: Case, work: Path) -> tuple[list[list[str]], collections.Counter]:
    """The rows of LOSAT Web's calls of `case` (`Case.calls`), and the calls not run (a silent end). The own format's
    run alone, where a call needs it (`own_needed`), runs once per format."""
    work.mkdir(parents=True)
    skipped: collections.Counter = collections.Counter()
    try:
        formats = sorted({format.outfmt for _, call, _ in case.calls or [] for format in call})
        alone = {outfmt: run_alone(example, case, outfmt, work) for outfmt in formats}
        rows: list[list[str]] = []
        for own, call, text in case.calls or []:
            multi = run_web_call(example, case, own, call, work)
            if multi.silent:
                skipped[f"{case.program} call ({NOT_RUN_WEB['silent']})"] += 1
                continue
            if own_needed(call, multi):
                if own not in alone:
                    alone[own] = run_alone(example, case, own, work)
                multi.own_fails = alone[own].rc != 0
            rows += web_rows(case, text, call, alone, multi)
        return rows, skipped
    finally:
        shutil.rmtree(work, ignore_errors=True)


# --- the summary ------------------------------------------------------------------------------------


def summary(rows: list[list[str]], skipped: collections.Counter, cells: int, web: bool = False) -> str:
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
        lines.append("not run (manifest rows; with --calls also cells, own formats, calls): " + "; ".join(f"{name}: {count}" for name, count in sorted(skipped.items())))
    stop = stop_rows(rows, web)
    lines.append(f"stop rows ({'/'.join(WEB_STOP_CLASSES if web else STOP_CLASSES)}): {len(stop)}")
    lines += ["  " + "\t".join(row[:5]) for row in stop[:STOP_SHOWN]]
    if len(stop) > STOP_SHOWN:
        lines.append(f"  ... {len(stop) - STOP_SHOWN} more in the table")
    over = {row[index["stem"]] for row in rows if row[index["class"]] == "OVER-REFUSAL"}
    lines.append(f"cells with an OVER-REFUSAL: {len(over)}")
    first = collections.Counter(row[index["class"]] for row in first_refused_rows(rows))
    lines.append(f"error text (Q1: a failing call gives its first refused format's alone error): calls with a format "
                 f"refused alone {sum(first.values())}, that error {first.get('BOTH-REFUSE', 0)}, ERROR-TEXT "
                 f"{first.get('ERROR-TEXT', 0)}, ERROR-TEXT-KEPT {first.get('ERROR-TEXT-KEPT', 0)} (kept: "
                 f"{len(KEPT_ERROR_TEXT)}), the call writes {first.get('MULTI-ONLY-WRITE', 0)}")
    gone = kept_gone(rows)
    if gone:
        lines.append(f"kept error texts gone (drop them from KEPT_ERROR_TEXT): {len(gone)}")
        lines += [f"  {stem}\t{formats}" for stem, formats in gone]
    return "\n".join(lines) + "\n"


def first_refused_rows(rows: list[list[str]]) -> list[list[str]]:
    """Of each call (stem, list) with a format that fails alone, the row of the first such format in list order
    (`table_rows` writes a call's rows in list order)."""
    index = {name: number for number, name in enumerate(COLUMNS)}
    first: dict[tuple[str, str], list[str]] = {}
    for row in rows:
        if row[index["alone_rc"]] != "0":
            first.setdefault((row[index["stem"]], row[index["list"]]), row)
    return list(first.values())


def kept_gone(rows: list[list[str]]) -> list[tuple[str, str]]:
    """The cells and lists of `KEPT_ERROR_TEXT` that ran (a row of the table) without an ERROR-TEXT-KEPT row: their
    call gives the first refused format's error now (or another class), so the kept entry must go."""
    ran = {(row[0], row[1]) for row in rows}
    kept = {(row[0], row[1]) for row in rows if row[3] == "ERROR-TEXT-KEPT"}
    return sorted(key for key in KEPT_ERROR_TEXT if key in ran and key not in kept)


def stop_rows(rows: list[list[str]], web: bool = False) -> list[list[str]]:
    """The rows of `STOP_CLASSES` (`WEB_STOP_CLASSES` for LOSAT Web's calls, `web`)."""
    classes = WEB_STOP_CLASSES if web else STOP_CLASSES
    return [row for row in rows if row[3] in classes]


def exit_status(rows: list[list[str]], web: bool = False) -> int:
    """1 when a row is a stop row (`stop_rows`) or a kept error text is gone (`kept_gone`), else 0."""
    return 1 if stop_rows(rows, web) or kept_gone(rows) else 0


def families_of(text: str) -> tuple[str, ...] | None:
    """`--families`: `all` (None: every family of the manifest), `x7` (`FAMILIES`, the item's) or names joined by
    commas."""
    if text == "all":
        return None
    return FAMILIES if text == "x7" else tuple(name for name in text.split(",") if name)


def families_for(text: str | None, matrix_prepare: bool) -> tuple[str, ...] | None:
    """The families of a run (`families_of`) of `--families` `text`, or without it: the item's (`FAMILIES`) for this
    driver's lists and LOSAT Web's calls of the manifest's cells (`--dump-web-argvs`, `--calls`), as before the
    matrix; every family for the completion matrix (`--matrix-prepare`, the gate's recipe: every manifest family's
    cells and the ordinary-use variants, DECISIONS 159)."""
    return families_of(text if text is not None else "all" if matrix_prepare else "x7")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--library-example", type=Path, help="examples/library_command_line (needed but to dump)")
    parser.add_argument("--table", type=Path, help="the table (TSV) of one row per stem, list and format")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--jobs", type=int, default=4, help="searches at once (each runs on one thread)")
    parser.add_argument("--programs",
                        help="names joined by commas; without it every program of the library call, or with LOSAT Web's "
                        "calls (--dump-web-argvs, --calls, the matrix) every one that it searches (WEB_PROGRAMS)")
    parser.add_argument("--only", default="", help="only the cells whose stem contains this text")
    parser.add_argument("--limit", type=int, default=0, help="only the first N cells (a smoke run)")
    parser.add_argument("--dump-web-argvs", type=Path, help="write the argv lines of web_calls and end")
    parser.add_argument("--calls", type=Path, help="LOSAT Web's calls (web_calls' JSON lines): run them")
    parser.add_argument("--families",
                        help="the manifest's families: all, x7 (FAMILIES) or names joined by commas; without it x7, "
                        "and all for --matrix-prepare (families_for)")
    parser.add_argument("--matrix-prepare", type=Path, metavar="DIR",
                        help="the completion matrix (multi_format_matrix.py): write its data, variants and argv lines")
    parser.add_argument("--matrix", type=Path, metavar="DIR", help="run the completion matrix prepared in DIR")
    parser.add_argument("--axes", type=Path,
                        help="--matrix-prepare: the cells that run every axis (one stem a line), or none")
    parser.add_argument("--ordinary", action="store_true",
                        help="--matrix-prepare: add the variants of ordinary use (DECISIONS 159)")
    parser.add_argument("--plain-owns", choices=("cell", "all"), default="cell",
                        help="--matrix-prepare: the own formats of a plain cell's Web calls")
    parser.add_argument("--fail", type=Path, help="--matrix: the rows outside EQUAL and BOTH-REFUSE (TSV)")
    args = parser.parse_args()
    if args.library_example is None and args.dump_web_argvs is None:
        parser.error("--library-example is required (but with --dump-web-argvs)")
    example = args.library_example.resolve() if args.library_example else Path()
    known = WEB_PROGRAMS if args.dump_web_argvs or args.calls or args.matrix_prepare or args.matrix else PROGRAMS
    programs = set(args.programs.split(",") if args.programs else known)
    if not programs <= set(known):
        raise SystemExit(f"--programs: {sorted(programs - set(known))} are not among {known}")
    fixtures.refuse_engine_ncbirc()
    base = Path(os.environ.get("TMPDIR", tempfile.gettempdir()))
    work = Path(tempfile.mkdtemp(prefix="multi_format_diff_", dir=base))
    try:
        home = work / "home"
        home.mkdir()
        env = fixtures.ncbi_env(fixtures.clean_env(dict(os.environ), str(home)))
        if args.matrix_prepare or args.matrix:
            import multi_format_matrix as matrix  # noqa: PLC0415 (the matrix imports this module)
            if args.matrix_prepare:
                axes = (None if args.axes is None else set() if str(args.axes) == "none"
                        else {line.strip() for line in args.axes.read_text().splitlines() if line.strip()})
                made = matrix.prepare(example, args.matrix_prepare.resolve(), env, programs,
                                      families_for(args.families, True), axes, args.plain_owns, args.only, args.limit,
                                      args.ordinary)
                print(f"variants {len(made.variants)}; not applied {sum(made.skipped.values())}")
                return 0
            if args.calls is None:
                parser.error("--matrix needs --calls (web_calls' answer to DIR/argvs.tsv)")
            return matrix.run(example, args.matrix.resolve(), args.calls, args.table, args.fail, args.summary,
                              args.jobs, env, work, args.only, args.limit)
        manifest, skipped = manifest_cases(env, programs, families_for(args.families, False), known)
        cases = [*manifest, *scope_cases(env, work, programs)]
        cases = [case for case in cases if args.only in case.stem]
        if args.limit:
            cases = cases[:args.limit]
        if args.dump_web_argvs:
            args.dump_web_argvs.write_text(web_argv_lines(cases))
            return 0
        if args.calls:
            calls = read_calls(args.calls.read_text())
            for case in cases:
                case.calls = web_calls(case, calls, skipped)
        rows: list[list[str]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            futures = [pool.submit(run_case, example, case, work / f"case{number}")
                       for number, case in enumerate(cases)]
            for future in futures:
                case_rows, case_skipped = future.result()
                rows += case_rows
                skipped += case_skipped
        web = args.calls is not None
        text = (f"mode: LOSAT Web's calls ({args.calls})\n" if web else "") + summary(rows, skipped, len(cases), web)
        if args.table:
            args.table.write_text("\t".join(COLUMNS) + "\n" + "".join("\t".join(row) + "\n" for row in rows))
        if args.summary:
            args.summary.write_text(text)
        sys.stdout.write(text)
        return exit_status(rows, web)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
