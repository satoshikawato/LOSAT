#!/usr/bin/env python3
"""The completion matrix of line RG-XT item X7-2h: the calls of several formats, generated as a cross product.

No NCBI counterpart: NCBI runs one command line per format, so each format is judged alone there; the matrix
measures LOSAT's calls of several formats (LOSAT Web's and the library's) against each format alone, as
`multi_format_diff.py` does for the manifest's cells, over a cross product generated from the cells' data (line
RG-XT's plan of 2026-12-17, in the line's records outside the repository: the completion test drives the work, with
the inputs where its blockers were found). Binding rule (X7-2h, P2): in a call of several formats each format writes
or refuses as its run alone does (a format that fails alone, `FailsAlone`, fails alone and the others go on; where
every format fails the call, `FailsCall`, the call fails with the lowest-position refused format's alone text, lead
answer Q1), and LOSAT Web's call posts for a format what its run alone posts, where the format writes, where it is
refused in a call that completes and where its error fails the call (POSTS-DIFFER otherwise: `multi_format_diff.
compared_posts`; line RG-XT X7-2h-GATE-STDERR).

Cells (the data). The cells of `multi_format_diff.manifest_cases` over the families given (every family of the
manifest by default), its scope cases and `finding_cells` (inputs of review findings that no manifest row has,
written into the data directory). A cell is a program, its records (`-db` or `-subject`, `-query`), its options and
its environment. The PSSMs of the `pssm-gz:` cells are inflated into the data directory too (DIR/pssm), as
`--matrix` runs in a later process; `--matrix` stops where an input that the prepare named by its absolute path is
gone (`missing_inputs`: a file of `-query`, `-subject`, `-in_pssm` or `-in_msa`, a database of `-db`, the `BLASTDB`
directory). The axes cells (`--axes FILE`, one cell stem per line; by default the cells of the item's families
`multi_format_diff.FAMILIES`) with the scope and finding cells run every axis; every other cell runs LOSAT Web's
calls of its base variant only (`plain`). A line `family:NAME` of the axes file names every cell of that family.

Axes (a variant of a cell is its key `<cell>@<place>@<form>`):
  src    `web`: every call that LOSAT Web makes for the variant's argv with each own format of `web_owns` (0 to 18,
         17 for blastn only, and 6 and 7 with the field lists of `WEB_FIELD_LISTS`), as `web/adapter/examples/
         web_calls` (the adapter's `search_groups`, the one producer) answers for the lines of `argvs.tsv`; a plain
         cell takes the own formats of its rows (`--plain-owns cell`, the default) or every one (`all`);
         `lib`: the library's calls (`api::run`, every format failing the call), the ordered pairs of
         `lib_formats` (both orders) at the base variant of an axes cell (`@base@fix`), of `CORE_FORMATS` at its
         other variants, the six lists of `multi_format_diff.LISTS` and `EXTRA_LISTS`.
  place  where the refused record's query sits: `base` (as the cell has it); `b1` (`BATCH_SIZE=1`, each query its
         own batch), `rev` and `rev.b1` (the queries in reverse order) where the cell has two queries or more;
         `pre`, `post`, `pre.b1`, `post.b1` (a copy of the one query, `lcl|mfdcopy`, before or after it) where it
         has one.
  form   the records' input form: `fix` (as the cell has them) and, for one axes cell of each data set (program,
         records) of `FORM_FAMILIES`, the scope and finding cells, and of each other family's first: `sub` (a `-db`
         cell's records as `-subject`), `v4`, `v5` (`-db` made with makeblastdb
         -parse_seqids, database version 4 or 5), `np` (version 5 without -parse_seqids: no table of Seq-ids and
         accessions), `dup` (two volumes of the same records: every id in both), `utf8db`, `latin1db`, `utf8sub`,
         `latin1sub` (every title with a non-ASCII byte, UTF-8 or Latin-1), `decoydb`, `decoysub` (an exact copy of
         each query among the records: the refused record is a later hit), `tax-ok`, `tax-empty`, `tax-absent`,
         `tax-000`, `tax-magic` (the cell's database where it has taxids, else version 5 with -taxid 9606;
         BLASTDB = a taxonomy database that is good, has an empty taxdb.btd, is absent, has a taxdb.btd that does
         not open (mode 000) or a bad magic number), `parse` (-parse_deflines on where it is off, off where it is
         on), `split` (-num_descriptions 3 -num_alignments 2: LOSAT Web makes two calls), `iter2` (psiblast
         -num_iterations 2).
An axis value that does not apply is skipped and counted with its reason; two variants of one argv and
environment run once (the later counted as `the argv and environment of an earlier variant`).

Pruning (written reasons). The full ordered pairs run at each axes cell's base variant; its other variants run the
pairs of `CORE_FORMATS` (one format of each writer family: pairwise 0, XML 5, table 6, Seq-align 8, archive 11, JSON
15, and a table that reads no id), whose order and readings the places and forms change, and every LOSAT Web call.
outfmt 13 and 14 are not library formats here: `api::run` writes them only to a file (`run_to_file`, one format),
so every call of `run` with them fails with "Please provide a file name" as their run alone does; LOSAT Web writes
them to files (the example's `OutputSink::File`), against their run alone with `-out`
(`multi_format_diff.run_alone`).

Usage (each from LOSAT/, the example built in release):
  python3 -I tests/multi_format_diff.py --matrix-prepare DIR --library-example E [--families all|x7|F,G,...]
      [--axes FILE] [--plain-owns cell|all] [--programs ...] [--only S] [--limit N]
  web_calls < DIR/argvs.tsv > DIR/calls.jsonl
  python3 -I tests/multi_format_diff.py --matrix DIR --library-example E --calls DIR/calls.jsonl --table T.gz
      --fail F --summary S --jobs J
"""

from __future__ import annotations

import collections
import concurrent.futures
import glob
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

import db_search_fixtures as fixtures
import multi_format_diff as diff

ENGINE = fixtures.ENGINE
# The families each of whose data sets runs the forms (with the scope and finding cells); of an axes cell's other
# family, its first data set (bounded time).
FORM_FAMILIES = diff.FAMILIES
# The molecules of each program's query and records: p protein, n nucleotide.
SIDES = {"blastp": ("p", "p"), "psiblast": ("p", "p"), "blastn": ("n", "n"), "tblastx": ("n", "n"),
         "tblastn": ("p", "n"), "blastx": ("n", "p")}
# The field lists of LOSAT Web's own outfmt 6 and 7: ids, titles, taxonomy, sequences.
WEB_FIELD_LISTS = ("qseqid sseqid sallseqid", "qseqid sseqid stitle salltitles",
                   "qseqid sseqid staxids sscinames scomnames sblastnames sskingdoms", "qseqid sseqid qseq sseq")
# Two tables of the library's pairs: one that reads no id of the record, one that reads its full id.
TABLE_NO_ID = "6 qseqid evalue"
TABLE_ID = "6 qseqid sseqid evalue"
CORE_FORMATS = ("0", "5", "6", "8", "11", "15", TABLE_NO_ID)
# Lists of review findings: RV-PORTS0 B1 (8 or 11, then a table and 0 whose runs alone decide apart at a load),
# RV-TTW M1 (11, 5, 0).
EXTRA_LISTS = [("8", TABLE_NO_ID, "0"), ("11", TABLE_NO_ID, "0"), ("11", "5", "0")]
PLACES_MANY = ("b1", "rev", "rev.b1")
PLACES_ONE = ("pre", "post", "pre.b1", "post.b1")
FORMS = ("sub", "v4", "v5", "np", "dup", "utf8db", "latin1db", "utf8sub", "latin1sub", "decoydb", "decoysub",
         "tax-ok", "tax-empty", "tax-absent", "tax-000", "tax-magic", "parse", "split", "iter2")
RECORD_FORMS = FORMS[:-3]
TAXDB = {"tax-ok": "tests/seqdb/taxdb/good", "tax-empty": "tests/seqdb/taxdb/btd_empty",
         "tax-magic": "tests/seqdb/taxdb/bad_magic"}
TAXID = "9606"
# Options of a -db search only (a -subject form of such a cell is not made).
DB_ONLY = ("-seqidlist", "-negative_seqidlist", "-gilist", "-negative_gilist", "-taxids", "-negative_taxids",
           "-taxidlist", "-negative_taxidlist", "-db_soft_mask", "-db_hard_mask", "-dbsize")
HIT_LIST_OPTIONS = ("-max_target_seqs", "-num_descriptions", "-num_alignments")
COPY_DEFLINE = b"lcl|mfdcopy copy of the query"
TITLE_BYTES = {"utf8": b" \xc3\xa9t\xc3\xa9", "latin1": b" \xe9t\xe9"}
GENETIC_CODE = dict(zip(
    [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def web_owns(program: str) -> list[str]:
    """The own formats LOSAT Web offers: 0 to 18 (SAM, 17, for blastn only: NCBI writes it for no other program)
    and 6 and 7 with each field list of `WEB_FIELD_LISTS`."""
    numbers = [str(number) for number in range(19) if number != 17 or program == "blastn"]
    return numbers + [f"{table} {fields}" for table in ("6", "7") for fields in WEB_FIELD_LISTS]


def lib_formats(program: str) -> list[str]:
    """The formats of the library's ordered pairs: 0 to 18 but 13 and 14 (the module docstring), 17 for blastn only,
    and the two tables `TABLE_NO_ID` and `TABLE_ID`."""
    numbers = [str(number) for number in range(19)
               if number not in (13, 14) and (number != 17 or program == "blastn")]
    return numbers + [TABLE_NO_ID, TABLE_ID]


def lib_lists(program: str, lib: str) -> list[tuple[str, ...]]:
    """The library calls of a variant (`lib`: `full`, `core` or `none`): the ordered pairs (of `lib_formats`, or of
    `CORE_FORMATS`), the six lists and `EXTRA_LISTS`, each once, with 17 for blastn only."""
    if lib == "none":
        return []
    formats = lib_formats(program) if lib == "full" else list(CORE_FORMATS)
    pairs = [(first, second) for first in formats for second in formats if first != second]
    lists = [one for one in diff.LISTS if "17" not in one or program == "blastn"]
    return list(dict.fromkeys([*pairs, *lists, *EXTRA_LISTS]))


@dataclass
class Variant:
    """A command line of the matrix: its key `<cell>@<place>@<form>`, the program, the argv after the program
    without `-outfmt`, the environment beside the base one, the library calls it runs (`lib_lists`) and its own
    formats of LOSAT Web."""

    key: str
    cell: str
    place: str
    form: str
    program: str
    argv: list[str]
    env: dict[str, str]
    lib: str = "core"
    owns: list[str] = field(default_factory=list)

    def case(self, base: dict[str, str]) -> diff.Case:
        return diff.Case(self.key, self.program, list(self.argv), {**base, **self.env},
                         lib_lists(self.program, self.lib), "matrix", list(self.owns))


# --- records ---------------------------------------------------------------------------------------------


def fasta_records(data: bytes) -> list[tuple[bytes, bytes]]:
    """The records of FASTA bytes: (defline without `>`, its letters without white space)."""
    records: list[tuple[bytes, bytes]] = []
    for chunk in (b"\n" + data).split(b"\n>")[1:]:
        line, _, body = chunk.partition(b"\n")
        records.append((line.rstrip(b"\r"), b"".join(body.split())))
    return records


def fasta_bytes(records: list[tuple[bytes, bytes]]) -> bytes:
    return b"".join(b">" + defline + b"\n" + letters + b"\n" for defline, letters in records)


def back_translated(protein: bytes) -> bytes:
    """A nucleotide record that translates to `protein` in frame 1 (`diff.CODON`; NNN for any other letter)."""
    return b"".join(diff.CODON.get(chr(letter).upper(), "NNN").encode() for letter in protein)


def translated(nucleotide: bytes) -> bytes:
    """Frame 1 of `nucleotide` in the standard code (X for a codon of other letters and for a stop)."""
    text = nucleotide.decode(errors="replace").upper().replace("U", "T")
    amino = (GENETIC_CODE.get(text[at:at + 3], "X") for at in range(0, len(text) - 2, 3))
    return "".join("X" if letter == "*" else letter for letter in amino).encode()


def option(argv: list[str], name: str) -> str | None:
    return argv[argv.index(name) + 1] if name in argv and argv.index(name) + 1 < len(argv) else None


def without(argv: list[str], *names: str) -> list[str]:
    """`argv` without the options `names` and their values."""
    kept, words = [], iter(argv)
    for word in words:
        if word in names:
            next(words, None)
        else:
            kept.append(word)
    return kept


def with_value(argv: list[str], name: str, value: str) -> list[str]:
    """`argv` with the value of `name` replaced in its place (added at the end where it has none)."""
    if name not in argv:
        return [*argv, name, value]
    at = argv.index(name)
    return [*argv[:at + 1], value, *argv[at + 2:]]


def toggled(argv: list[str], flag: str) -> list[str]:
    return [word for word in argv if word != flag] if flag in argv else [*argv, flag]


def engine_path(path: str) -> Path:
    return Path(path) if Path(path).is_absolute() else ENGINE / path


# --- the tools of the data (the example's makeblastdb and blastdbcmd) -------------------------------------


class Tools:
    """The data directory's files: the query and record files the variants read, and the databases made of them
    with the example's makeblastdb (LOSAT's), each once (by content)."""

    def __init__(self, example: Path, data: Path, env: dict[str, str]):
        self.example, self.data, self.env = example, data, env
        self.cache: dict[tuple, object] = {}
        self.runs = 0

    def run(self, words: list[str]) -> subprocess.CompletedProcess:
        self.runs += 1
        return subprocess.run([str(self.example), *words], capture_output=True, cwd=ENGINE, env=self.env,
                              timeout=600)

    def file(self, kind: str, content: bytes, suffix: str = ".fa") -> Path:
        """A file of the data directory holding `content` (named by its hash)."""
        path = self.data / kind / (hashlib.sha256(content).hexdigest()[:16] + suffix)
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        return path

    def dump(self, names: str) -> bytes | str:
        """The records of the databases `names` as FASTA (blastdbcmd -entry all), or the reason it failed."""
        key = ("dump", names)
        if key not in self.cache:
            done = self.run(["blastdbcmd", "-db", names, "-entry", "all"])
            self.cache[key] = (done.stdout if done.returncode == 0 and done.stdout.strip()
                               else f"blastdbcmd fails on the database: {diff.first_line(done.stderr)}")
        return self.cache[key]  # type: ignore[return-value]

    def has_taxids(self, names: str) -> bool:
        key = ("taxids", names)
        if key not in self.cache:
            done = self.run(["blastdbcmd", "-db", names, "-entry", "all", "-outfmt", "%T"])
            self.cache[key] = done.returncode == 0 and any(word not in (b"0", b"N/A") for word in done.stdout.split())
        return bool(self.cache[key])

    def database(self, records: bytes, molecule: str, version: str, parse: bool = True, taxid: str | None = None,
                 copy: str = "") -> str:
        """A database of `records` (its path), or the reason makeblastdb refused them (starts with
        `makeblastdb`)."""
        key = ("db", hashlib.sha256(records).hexdigest(), molecule, version, parse, taxid, copy)
        if key not in self.cache:
            source = self.file("records", records)
            name = "_".join(filter(None, [source.stem, "v" + version, "p" if parse else "np", taxid or "", copy]))
            out = self.data / "db" / name / "db"
            out.parent.mkdir(parents=True, exist_ok=True)
            words = ["makeblastdb", "-in", str(source), "-dbtype", "prot" if molecule == "p" else "nucl",
                     "-out", str(out), "-blastdb_version", version]
            words += ["-parse_seqids"] if parse else []
            words += ["-taxid", taxid] if taxid else []
            done = self.run(words)
            self.cache[key] = str(out) if done.returncode == 0 else (
                f"makeblastdb refuses the records: {diff.first_line(done.stderr or done.stdout)}")
        return self.cache[key]  # type: ignore[return-value]

    def taxdb(self, form: str) -> str:
        """The BLASTDB directory of a `tax-` form (absolute)."""
        if form in TAXDB:
            return str(ENGINE / TAXDB[form])
        target = self.data / form.replace("-", "_")
        if not target.exists():
            target.mkdir(parents=True)
            if form == "tax-000":
                for name in ("taxdb.btd", "taxdb.bti"):
                    shutil.copy(ENGINE / TAXDB["tax-ok"] / name, target / name)
                os.chmod(target / "taxdb.btd", 0)
        return str(target)


# --- cells, places and forms -------------------------------------------------------------------------------


@dataclass
class Matrix:
    variants: list[Variant] = field(default_factory=list)
    skipped: collections.Counter = field(default_factory=collections.Counter)
    seen: dict[tuple, int] = field(default_factory=dict)

    def add(self, variant: Variant) -> None:
        """`variant`, unless an earlier one has its program, argv and environment (counted; the earlier takes its
        library calls and own formats too)."""
        same = (variant.program, tuple(variant.argv), tuple(sorted(variant.env.items())))
        if same in self.seen:
            self.skip(f"{variant.place}/{variant.form}", "the argv and environment of an earlier variant")
            first = self.variants[self.seen[same]]
            order = ("none", "core", "full")
            first.lib = max(first.lib, variant.lib, key=order.index)
            first.owns = list(dict.fromkeys([*first.owns, *variant.owns]))
            return
        self.seen[same] = len(self.variants)
        self.variants.append(variant)

    def skip(self, axis: str, reason: str) -> None:
        self.skipped[f"{axis}: {reason}"] += 1


def env_beside(case: diff.Case, base: dict[str, str]) -> dict[str, str]:
    """The environment of `case` beside `base`."""
    return {name: value for name, value in case.env.items() if base.get(name) != value}


def query_records(case: diff.Case) -> list[tuple[bytes, bytes]] | None:
    query = option(case.argv, "-query")
    if query is None or not engine_path(query).is_file():
        return None
    return fasta_records(engine_path(query).read_bytes())


def add_places(matrix: Matrix, tools: Tools, case: diff.Case, base: dict[str, str], owns: list[str]) -> None:
    """The variants `<cell>@<place>@fix` of an axes cell `case` (module docstring, place)."""
    env = env_beside(case, base)
    matrix.add(Variant(f"{case.stem}@base@fix", case.stem, "base", "fix", case.program, case.argv, env, "full",
                       owns))
    records = query_records(case)
    if not records:
        for place in (*PLACES_MANY, *PLACES_ONE):
            matrix.skip(place, "no -query records (a PSSM, an alignment, standard input or none)")
        return
    copy = (COPY_DEFLINE, records[0][1])
    shapes = ({"rev": records[::-1]} if len(records) > 1
              else {"pre": [copy, *records], "post": [*records, copy]})
    for place in (*PLACES_MANY, *PLACES_ONE):
        if (len(records) > 1) != (place in PLACES_MANY):
            matrix.skip(place, "the cell has one query" if place in PLACES_MANY else "the cell has two queries or more")
            continue
        argv, name = case.argv, place.removesuffix(".b1")
        if name in shapes:
            argv = with_value(argv, "-query", str(tools.file("query", fasta_bytes(shapes[name]))))
        place_env = {**env, "BATCH_SIZE": "1"} if place.endswith("b1") else env
        matrix.add(Variant(f"{case.stem}@{place}@fix", case.stem, place, "fix", case.program, argv, place_env,
                           "core", owns))


def subject_records(case: diff.Case, tools: Tools) -> bytes | str:
    """The records of `case` as FASTA (its -subject file, or its databases' records), or why there are none."""
    subject = option(case.argv, "-subject")
    if subject is not None:
        path = engine_path(subject)
        return path.read_bytes() if path.is_file() else "the -subject file is not on this head"
    names = option(case.argv, "-db")
    return "no -db or -subject" if names is None else tools.dump(names)


def decoys(case: diff.Case) -> list[tuple[bytes, bytes]]:
    """An exact copy of each query (translated where the records are of the other molecule): the best hits."""
    query, subject = SIDES[case.program]
    form = (back_translated if (query, subject) == ("p", "n") else translated if (query, subject) == ("n", "p")
            else (lambda letters: letters))
    return [(b"lcl|mfddecoy%d decoy of query %d" % (number, number), form(letters))
            for number, (_, letters) in enumerate(query_records(case) or [], 1)]


def add_forms(matrix: Matrix, tools: Tools, case: diff.Case, base: dict[str, str], owns: list[str]) -> None:
    """The variants `<cell>@base@<form>` of an axes cell `case` (module docstring, form)."""
    env = env_beside(case, base)
    molecule = SIDES[case.program][1]
    is_db = "-db" in case.argv

    def add(form: str, argv: list[str], form_env: dict[str, str] | None = None) -> None:
        matrix.add(Variant(f"{case.stem}@base@{form}", case.stem, "base", form, case.program, argv,
                           env if form_env is None else form_env, "core", owns))

    def as_db(form: str, names: list[str]) -> None:
        failed = next((name for name in names if name.startswith("makeblastdb")), None)
        if failed:
            matrix.skip(form, failed)
        elif "-subject_loc" in case.argv:
            matrix.skip(form, "-subject_loc needs -subject")
        else:
            add(form, ["-db", " ".join(names), *without(case.argv, "-db", "-subject")])

    def as_subject(form: str, content: bytes) -> None:
        if any(word in DB_ONLY for word in case.argv):
            matrix.skip(form, "an option of a -db search only")
        else:
            add(form, ["-subject", str(tools.file("subject", content)), *without(case.argv, "-db", "-subject")])

    records = subject_records(case, tools)
    parsed = fasta_records(records) if isinstance(records, bytes) else []
    if not parsed:
        for form in RECORD_FORMS:
            matrix.skip(form, records if isinstance(records, str) else "no records")
    else:
        whole = fasta_bytes(parsed)
        if is_db:
            as_subject("sub", whole)
        else:
            matrix.skip("sub", "the cell is a -subject cell (its form fix)")
        for version in ("4", "5"):
            as_db(f"v{version}", [tools.database(whole, molecule, version)])
        as_db("np", [tools.database(whole, molecule, "5", parse=False)])
        as_db("dup", [tools.database(whole, molecule, "5"), tools.database(whole, molecule, "5", copy="b")])
        for kind, tail in TITLE_BYTES.items():
            titled = fasta_bytes([(defline + tail, letters) for defline, letters in parsed])
            as_db(f"{kind}db", [tools.database(titled, molecule, "5")])
            as_subject(f"{kind}sub", titled)
        extra = decoys(case)
        if extra:
            with_decoys = fasta_bytes([*parsed, *extra])
            as_db("decoydb", [tools.database(with_decoys, molecule, "5")])
            as_subject("decoysub", with_decoys)
        else:
            for form in ("decoydb", "decoysub"):
                matrix.skip(form, "no -query records (a PSSM, an alignment, standard input or none)")
        names = option(case.argv, "-db")
        taxed = (names if is_db and names and tools.has_taxids(names)
                 else tools.database(whole, molecule, "5", taxid=TAXID))
        for form in ("tax-ok", "tax-empty", "tax-absent", "tax-000", "tax-magic"):
            if taxed.startswith("makeblastdb"):
                matrix.skip(form, taxed)
            elif "-subject_loc" in case.argv:
                matrix.skip(form, "-subject_loc needs -subject")
            else:
                add(form, ["-db", taxed, *without(case.argv, "-db", "-subject")], {**env, "BLASTDB": tools.taxdb(form)})
    add("parse", toggled(case.argv, "-parse_deflines"))
    if any(word in HIT_LIST_OPTIONS for word in case.argv):
        matrix.skip("split", "a hit list option of the cell (-max_target_seqs, -num_descriptions, -num_alignments)")
    else:
        add("split", [*case.argv, "-num_descriptions", "3", "-num_alignments", "2"])
    if case.program != "psiblast":
        matrix.skip("iter2", "psiblast only")
    elif "-num_iterations" in case.argv:
        matrix.skip("iter2", "the cell has -num_iterations")
    else:
        add("iter2", [*case.argv, "-num_iterations", "2"])


# --- finding cells -----------------------------------------------------------------------------------------

PDB_QUERY = b"pdb|1AB1|A query title"


def finding_cells(env: dict[str, str], tools: Tools, programs: set[str], skipped: collections.Counter
                  ) -> list[diff.Case]:
    """Inputs of review findings that no manifest row has (each comment below names its finding; line RG-XT's
    records outside the repository map the findings to their cells); an input whose files the head does not have
    makes no cell (counted)."""
    cases: list[diff.Case] = []
    root = ENGINE / "tests/db_search"

    def add(stem: str, program: str, argv: list[str], extra: dict[str, str] | None = None) -> None:
        if program in programs:
            cases.append(diff.Case(stem, program, argv, {**env, **(extra or {})}, [], "finding"))

    # RV-PORTS0 B1 and PORT-F1a3's own-run orders: mix2_q.faa on lda, a taxdb.btd that does not open (mode 000).
    add("find.ports0.lda", "blastp", ["-db", "tests/db_search/multidb/lda", "-query",
                                      "tests/db_search/multidb/mix2_q.faa", "-evalue", "1e-10"],
        {"BLASTDB": tools.taxdb("tax-000")})
    # RV-PORTS0 B2 (a UTF8String title of the copy pdo5_same beside pds5, a hit list that reports both) and M2 (offset
    # taxonomy databases over several batches).
    add("find.ports0.dup5", "blastp", ["-db", "tests/db_search/t5/pdo5_same tests/db_search/t5/pds5", "-query",
                                       "tests/db_search/t5/hd_q02.faa", "-evalue", "1e-5"])
    add("find.ports0.u8off", "blastp", ["-db", "tests/db_search/o4b2_9_u8mid tests/db_search/t5/pdo5_same "
                                        "tests/db_search/t5/pds5", "-query", "tests/db_search/o4b2_9_u8_q6.faa",
                                        "-evalue", "1e-5", "-max_target_seqs", "1"],
        {"BLASTDB": str(ENGINE / "tests/seqdb/taxdb/offset_last_past_end")})
    # RV-TTW B2 and M4: a title with a replaced byte (tc_pst_n) in one batch beside a reported sequence whose lookup
    # stops the prefetch (the databases of the db.ldo rows) in a later one.
    pst_db = root / "tchar/tc_pst_n.nin"
    if (root / "tchar/tc_qpst.faa").is_file() and pst_db.is_file():
        first = next(record for record in fasta_records((root / "tchar/tc_qpst.faa").read_bytes())
                     if record[0].startswith(b"qp pst1"))
        query = tools.file("query", fasta_bytes(
            [first, *fasta_records((root / "multidb/mix2_qt.faa").read_bytes())]))
        for name, extra in (("b1", {"BATCH_SIZE": "1"}), ("one", {})):
            add(f"find.ttw.ldo.{name}", "tblastn",
                ["-db", "tests/db_search/tchar/tc_pst_n tests/db_search/multidb/ldbn tests/db_search/multidb/ldpn",
                 "-query", str(query), "-evalue", "1e-10"],
                {"BLASTDB": str(ENGINE / TAXDB["tax-magic"]), **extra})
    else:
        skipped["cell: find.ttw.ldo (RV-TTW B2, M4): its fixture (tchar/tc_pst_n) is not on this head"] += 2
    # RV-TTW B1: tblastn tc_pst_n, an empty taxdb.btd, OID 0's query then OID 2's, BATCH_SIZE=1 and one batch (the
    # fixture of feature/rg-xt-x76-2ltw).
    pst, pstn = root / "tchar/tc_qpst.faa", root / "tchar/tc_qpstn.faa"
    if pst.is_file() and pstn.is_file() and (root / "tchar/tc_pst_n.nin").is_file():
        first = next(record for record in fasta_records(pst.read_bytes()) if record[0].startswith(b"qp pst1"))
        last = fasta_records(pstn.read_bytes())[-1][1][-80:]
        query = tools.file("query", fasta_bytes([first, (b"qpst3 last 80", last)]))
        for name, extra in (("b1", {"BATCH_SIZE": "1"}), ("one", {})):
            add(f"find.ttw.pst.{name}", "tblastn", ["-db", "tests/db_search/tchar/tc_pst_n", "-query", str(query)],
                {"BLASTDB": str(ENGINE / TAXDB["tax-empty"]), **extra})
    else:
        skipped["cell: find.ttw.pst (RV-TTW B1): its fixture (tchar/tc_pst_n, tc_qpst*.faa) is not on this head"] += 2
    # F7h-12a: a version 4 pair with an own-id find of pdb|1AB1|A under -query_loc (refused at the found check until
    # line RG-XT item qloc-ownid; since then written as the query's whole record, as NCBI's scope holds it).
    for program, names, suffix, end in (("blastn", "pdbn pdbndualx", "fna", "600"),
                                        ("tblastx", "pdbn pdbndualx", "fna", "600"),
                                        ("tblastn", "pdbn pdbndualx", "faa", "200"),
                                        ("blastp", "pdbonly pdbdualx", "faa", "200"),
                                        ("blastx", "pdbonly pdbdualx", "fna", "600")):
        source = root / f"pdbchain/q_pdb1ab1.{suffix}"
        if not source.is_file():
            skipped[f"cell: find.f7h12a.{program}: pdbchain/q_pdb1ab1.{suffix} is not on this head"] += 1
            continue
        query = tools.file("query", fasta_bytes([(PDB_QUERY, fasta_records(source.read_bytes())[0][1])]))
        add(f"find.f7h12a.{program}", program,
            ["-db", " ".join(f"tests/db_search/pdbchain/{name}" for name in names.split()), "-query", str(query),
             "-parse_deflines", "-query_loc", f"1-{end}"])
    # DRV Left 3: duplicate ids across two databases.
    for program in ("blastn", "tblastx"):
        add(f"find.dupdb.{program}", program, ["-db", "tests/db_search/x72sq/dupdb tests/db_search/x72sq/ydb",
                                               "-query", "tests/db_search/x72sq/dup_q.fna", "-parse_deflines"])
    # RV-L2K3TX B1 and its blastn twin: copies with other taxids, whose title word NCBI can make from them.
    for program in ("tblastx", "blastn"):
        add(f"find.l2k3tx.{program}", program, ["-db", "tests/db_search/ids/ndupe_at", "-query",
                                                "tests/db_search/ids/ndup_q.fna", "-max_hsps", "1"],
            {"BLASTDB": str(ENGINE / TAXDB["tax-ok"])})
    return cases


# --- ordinary use (DECISIONS 159, Owner 2026-12-17 Q-RGXT-NORMAL=A) -----------------------------------------
# LOSAT Web's ordinary searches: sequences pasted (several queries, also more than a query batch), a database made
# with makeblastdb (with or without -parse_seqids, with taxids as NCBI's, version 4 or 5) or subject sequences,
# default settings, optionally a query subrange (-query_loc) or a subject one (-subject_loc), -parse_deflines,
# table columns of names of the taxonomy (with or without a taxonomy database), nr-style definition lines (several
# joined by Ctrl-A) in the subjects or the queries; every own format of `web_owns`.
ORDINARY_GENES = 4
# A query set of more than one query batch: the default batch size of each program (blastp and psiblast 10000
# residues, tblastn 20000, blastx and tblastx 10002 bases, blastn's megablast 5000000), and the length of its fillers.
ORDINARY_BATCH = {"blastp": (10000, 1000), "psiblast": (10000, 1000), "tblastn": (20000, 1000),
                  "blastx": (10002, 3000), "tblastx": (10002, 3000), "blastn": (5000000, 1000000)}
ORDINARY_FORMS = ("v5tax", "v5p", "v5", "v4p", "sub")
PROTEIN_IDS = ("sp|Q8{g}{c}11|PRT{g}{c}_HUMAN Uncharacterized protein {g}.{c} [Homo sapiens]",
               "ref|NP_00100{g}{c}.1| hypothetical protein {g}.{c} [Homo sapiens]",
               "gb|AAB0{g}{c}12.1| putative protein {g}.{c} [Mus musculus]",
               "lcl|myseq{g}{c} my own protein {g}.{c}")
NUCLEOTIDE_IDS = ("gb|AB00{g}{c}11.1| Homo sapiens gene {g}.{c} mRNA, complete cds",
                  "ref|NM_00100{g}{c}.2| Homo sapiens gene {g}.{c} transcript variant 1, mRNA",
                  "emb|X0{g}{c}111.1| Mus musculus gene {g}.{c}",
                  "lcl|contig_{g}{c} assembly contig {g}.{c}")


def mutated_bases(letters: str, seed: int, rate: float) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT".replace(base, "")) if generator.random() < rate else base
                   for base in letters)


def ordinary_records(program: str) -> dict[str, list[tuple[bytes, bytes]]]:
    """The records of an ordinary search of `program`: `subjects` (two homologs of each of `ORDINARY_GENES` genes),
    `queries` (one of each gene), `multi` (them among fillers that hit nothing, more than a query batch), and each
    with nr-style definition lines (`subjects-ctrla`, `queries-ctrla`, `multi-ctrla`)."""
    query_side, subject_side = SIDES[program]
    genes = [diff.protein(500 + gene, 300) for gene in range(ORDINARY_GENES)]

    def letters(gene: int, seed: int, molecule: str) -> bytes:
        if molecule == "p":
            return diff.mutated(genes[gene], seed, 24).encode()
        return mutated_bases(diff.dna(genes[gene]), seed, 0.03).encode()

    subjects, alternatives = [], []
    for gene in range(ORDINARY_GENES):
        for copy in (1, 2):
            ids = PROTEIN_IDS if subject_side == "p" else NUCLEOTIDE_IDS
            subjects.append((ids[gene].format(g=gene, c=copy).encode(), letters(gene, 600 + 10 * gene + copy,
                                                                               subject_side)))
            alternatives.append((f"sp|Q9{gene}{copy}22|ALT{gene}{copy}_MOUSE Alternative name [Mus musculus]"
                                 if subject_side == "p" else f"gb|CD00{gene}{copy}22.1| Mus musculus clone "
                                 f"{gene}.{copy}").encode())
    queries = [(f"query{gene} sample query {gene}".encode(), letters(gene, 700 + gene, query_side))
               for gene in range(ORDINARY_GENES)]
    batch, length = ORDINARY_BATCH[program]
    fillers = [(f"filler{number} no hit".encode(),
                (diff.protein(800 + number, length) if query_side == "p"
                 else "".join(random.Random(800 + number).choice("ACGT") for _ in range(length))).encode())
               for number in range(batch // length + 1)]
    middle = len(fillers) // 2
    multi = [queries[0], *fillers[:middle], queries[1], *fillers[middle:], queries[2], queries[3]]

    def ctrla(records: list[tuple[bytes, bytes]], others: list[bytes] | None = None) -> list[tuple[bytes, bytes]]:
        return [(defline + b"\x01" + (others[number] if others else defline.split(b" ")[0] + b"b second name"),
                 body) for number, (defline, body) in enumerate(records)]

    def titled(records: list[tuple[bytes, bytes]], tail: bytes) -> list[tuple[bytes, bytes]]:
        return [(defline + tail, body) for defline, body in records]

    # Two queries of one id (the first query's, with another title and letters): in one batch, and in a later
    # batch of the multi-batch set.
    twin = (queries[0][0].split(b" ")[0] + b" second of the name", queries[3][1])
    records = {"subjects": subjects, "subjects-ctrla": ctrla(subjects, alternatives), "queries": queries,
               "queries-ctrla": ctrla(queries), "multi": multi, "multi-ctrla": ctrla(multi),
               "queries-dupq": [*queries[:3], twin], "multi-dupq": [*multi[:-1], twin]}
    for kind, tail in TITLE_BYTES.items():
        records[f"subjects-{kind}"] = titled(subjects, tail)
        records[f"queries-{kind}"] = titled(queries, tail)
        records[f"multi-{kind}"] = titled(multi, tail)
    return records


# The definition lines of an ordinary search: as made, nr-style (Ctrl-A) in the subjects or the queries, two
# queries of one id, UTF-8 or Latin-1 bytes in the subjects' or the queries' titles. Each value names the records it
# changes (-s subjects, -q queries).
ORDINARY_LINES = ("plain", "ctrla-s", "ctrla-q", "dupq-q", "utf8-s", "utf8-q", "latin1-s", "latin1-q")


def add_ordinary(matrix: Matrix, tools: Tools, programs: set[str]) -> None:
    """The variants of ordinary use (`ORDINARY_*`): program x form (`ORDINARY_FORMS`: a version 5 database with taxids
    9606 and -parse_seqids, with -parse_seqids, plain, version 4 with -parse_seqids, -subject) x definition lines
    (`ORDINARY_LINES`) x range (none, -query_loc, -subject_loc with -subject) x -parse_deflines x
    taxonomy database (absent, good; -db only) x query set (one batch, several) x psiblast rounds (1, 3; -db only)."""
    absent, good = tools.taxdb("tax-absent"), tools.taxdb("tax-ok")
    for program in PROGRAMS_ORDER:
        if program not in programs:
            continue
        records = ordinary_records(program)
        molecule = SIDES[program][1]
        query_range = "21-280" if SIDES[program][0] == "p" else "61-840"
        subject_range = "11-290" if molecule == "p" else "31-870"
        for form in ORDINARY_FORMS:
            for lines in ORDINARY_LINES:
                kind, _, side = lines.partition("-")
                subjects = fasta_bytes(records[f"subjects-{kind}" if side == "s" else "subjects"])
                if form == "sub":
                    target = ["-subject", str(tools.file("subject", subjects))]
                else:
                    version = "4" if form == "v4p" else "5"
                    name = tools.database(subjects, molecule, version, parse=form != "v5",
                                          taxid=TAXID if form == "v5tax" else None)
                    if name.startswith("makeblastdb"):
                        matrix.skip(f"ordinary {form}", name)
                        continue
                    target = ["-db", name]
                for qset in ("one", "multi"):
                    key = "queries" if qset == "one" else "multi"
                    query = tools.file("query", fasta_bytes(records[f"{key}-{kind}" if side == "q" else key]))
                    ranges = {"all": [], "qloc": ["-query_loc", query_range]}
                    if form == "sub":
                        ranges["sloc"] = ["-subject_loc", subject_range]
                    for range_name, range_words in ranges.items():
                        for parse in ("np", "pd"):
                            for taxdb in (("notax", "tax") if form != "sub" else ("notax",)):
                                for rounds in (("1", "3") if program == "psiblast" and form != "sub" else ("1",)):
                                    argv = [*target, "-query", str(query), *range_words]
                                    argv += ["-parse_deflines"] if parse == "pd" else []
                                    argv += ["-num_iterations", rounds] if rounds != "1" else []
                                    axes = f"{form}.{lines}.{range_name}.{parse}.{taxdb}" + (
                                        f".it{rounds}" if rounds != "1" else "")
                                    matrix.add(Variant(f"ord.{program}@{qset}@{axes}", f"ord.{program}", qset, axes,
                                                       program, argv, {"BLASTDB": absent if taxdb == "notax"
                                                                       else good}, "none", web_owns(program)))


PROGRAMS_ORDER = ("blastp", "blastn", "blastx", "tblastn", "tblastx", "psiblast")


def data_set(case: diff.Case) -> tuple[str, str | None, str | None, str | None]:
    return (case.program, option(case.argv, "-db"), option(case.argv, "-subject"), option(case.argv, "-query"))


def prepare(example: Path, data: Path, env: dict[str, str], programs: set[str], families: tuple[str, ...] | None,
            axes: set[str] | None, plain_owns: str = "cell", only: str = "", limit: int = 0,
            ordinary: bool = False) -> Matrix:
    """The matrix's variants and data (module docstring): `data`/variants.jsonl, argvs.tsv (`web_calls`' input),
    skipped.json (the axis values not applied, with their reasons) and the cells' inputs, the `pssm-gz:` PSSMs among
    them (`data`/pssm, `xinclude_fixtures.keep_pssm_inputs`). `axes`: the axes cells' stems (None: the cells of
    `multi_format_diff.FAMILIES`)."""
    data.mkdir(parents=True, exist_ok=True)
    # The PSSMs of the `pssm-gz:` cells go into the data, which `run` reads in a later process (`INPUT_OPTIONS`).
    fixtures.xinclude.keep_pssm_inputs(data / "pssm")
    tools = Tools(example, data, env)
    matrix = Matrix()
    manifest, not_run = diff.manifest_cases(env, programs, families)
    matrix.skipped.update({f"cell: {name}": count for name, count in not_run.items()})
    findings = finding_cells(env, tools, programs, matrix.skipped) if axes != set() else []
    if axes == set():
        matrix.skip("cell", "finding cells (finding_cells): with axes cells only (v0.2.1, DECISIONS 159)")
    cells = [*manifest, *diff.scope_cases(env, data / "scope", programs, mkdir=True), *findings]
    cells = [case for case in cells if only in case.stem]
    if limit:
        cells = cells[:limit]

    def is_axes(case: diff.Case) -> bool:
        if axes == set():
            return False
        if case.group != "manifest":
            return True
        family = fixtures.row_family(case.stem)
        return (case.stem in axes or f"family:{family}" in axes) if axes is not None else family in diff.FAMILIES

    forms_of: dict[tuple, diff.Case] = {}
    other_families: set[str] = set()
    for case in cells:
        owns = web_owns(case.program)
        if is_axes(case):
            add_places(matrix, tools, case, env, owns)
            family = fixtures.row_family(case.stem) if case.group == "manifest" else case.group
            if family in FORM_FAMILIES or case.group != "manifest":
                forms_of.setdefault(data_set(case), case)
            elif family not in other_families:
                other_families.add(family)
                forms_of.setdefault(data_set(case), case)
            else:
                matrix.skip("form", "an axes cell of a family outside FORM_FAMILIES after its first (one data set of "
                            "such a family runs the forms: bounded time)")
        else:
            plain = case.owns if plain_owns == "cell" else owns
            matrix.add(Variant(f"{case.stem}@base@fix", case.stem, "base", "fix", case.program, case.argv,
                               env_beside(case, env), "none", plain))
            matrix.skip("place/form/lib", "a plain cell (LOSAT Web's calls of its base variant only)")
    for case in forms_of.values():
        add_forms(matrix, tools, case, env, web_owns(case.program))
    if ordinary:
        add_ordinary(matrix, tools, programs)
    with open(data / "variants.jsonl", "w") as out:
        for variant in matrix.variants:
            out.write(json.dumps(asdict(variant)) + "\n")
    (data / "argvs.tsv").write_text(diff.web_argv_lines([variant.case(env) for variant in matrix.variants]))
    matrix.skipped["(prepare: makeblastdb and blastdbcmd runs)"] = tools.runs
    (data / "skipped.json").write_text(json.dumps(dict(sorted(matrix.skipped.items())), indent=1) + "\n")
    return matrix


def read_variants(data: Path) -> list[Variant]:
    return [Variant(**json.loads(line)) for line in (data / "variants.jsonl").read_text().splitlines() if line]


# The inputs that `prepare` writes or inflates and names by their absolute paths: the files of `INPUT_OPTIONS`, the
# databases of `-db` (each name of its list) and the taxonomy database directory `BLASTDB`. The manifest's own inputs
# are relative to LOSAT/, and some of them are missing on purpose (the rows of a missing file); the absolute paths of
# other options are the manifest's too (`-gilist /losat-idlist-fixture-missing/none.txt`) or outputs (`-out_pssm
# /dev/stdout`), so they are not checked.
INPUT_OPTIONS = ("-query", "-subject", "-in_pssm", "-in_msa")


def missing_inputs(variants: list[Variant]) -> list[str]:
    """The absolute paths of the inputs of `variants` that do not exist: a file of `INPUT_OPTIONS`, a database name
    of `-db` that no file `<name>.*` has, a `BLASTDB` directory. They are inputs that `prepare` wrote and that are
    gone (a temporary directory of the prepare's process, or data moved without them). Their every run would fail
    alone and in the call alike, so their rows would count as BOTH-REFUSE although nothing was searched (line RG-XT
    U7SELF 2026-12-23: 807 variants of `-in_pssm` in the self-test gate; review RV_U7 R6-N2: the databases and
    taxonomy directories of the data too)."""
    files, databases, directories = set(), set(), set()
    for variant in variants:
        for option, word in zip(variant.argv, variant.argv[1:]):
            if option in INPUT_OPTIONS and word.startswith("/"):
                files.add(word)
            elif option == "-db":
                databases.update(name for name in word.split() if name.startswith("/"))
        if variant.env.get("BLASTDB", "").startswith("/"):
            directories.add(variant.env["BLASTDB"])
    return sorted({*(path for path in files | directories if not Path(path).exists()),
                   *(name for name in databases if not glob.glob(glob.escape(name) + ".*"))})


# --- runs --------------------------------------------------------------------------------------------------

# The table's columns: multi_format_diff.COLUMNS, then the call source, the first line of the format's error alone,
# and where its bytes first differ (BYTES-DIFFER).
COLUMNS = [*diff.COLUMNS, "src", "alone_note", "detail"]
# The classes of the rules (each format as alone): rows of any other class are the fail table's.
GOOD_CLASSES = ("EQUAL", "BOTH-REFUSE")


def detail(alone: bytes, multi: bytes) -> str:
    """Where `multi` first differs from `alone`: the offset and the bytes of each from 20 before it."""
    at = next((index for index, (a, b) in enumerate(zip(alone, multi)) if a != b), min(len(alone), len(multi)))
    start = max(0, at - 20)
    return f"at {at}: {alone[start:at + 40]!r} | {multi[start:at + 40]!r}"[:400].replace("\t", " ")


def last_line(data: bytes) -> str:
    text = data.decode(errors="replace").strip().splitlines()
    return text[-1][:200].replace("\t", " ") if text else ""


def finished(row: list[str], src: str, alone: diff.Result, multi: bytes, error: bytes | None,
             posts: tuple[bytes, bytes] | None = None) -> list[str]:
    """`row` with the matrix's columns: src, the alone error's first line, and the detail: where the bytes differ
    (BYTES-DIFFER), the last lines of the call's error and of the format's error alone (ERROR-TEXT), or where the
    format's posts differ (POSTS-DIFFER: `posts`, the run alone's and the call's, `multi_format_diff.
    compared_posts`)."""
    if row[3] == "BYTES-DIFFER":
        detail_text = detail(alone.streams[0], multi)
    elif row[3] == "ERROR-TEXT":
        detail_text = f"call: {last_line(error or b'')} | alone: {last_line(alone.stderr)}"
    elif row[3] == "POSTS-DIFFER" and posts is not None:
        detail_text = "posts " + detail(*posts)
    else:
        detail_text = ""
    return [*row, src, diff.first_line(alone.stderr) if alone.rc else "", detail_text]


@dataclass
class Counts:
    """What a run of the matrix did: processes run, calls not run by reason."""

    runs: int = 0
    skipped: collections.Counter = field(default_factory=collections.Counter)


def run_variant(example: Path, case: diff.Case, work: Path, kept_cell: str | None
                ) -> tuple[list[list[str]], Counts]:
    """The rows of a variant: each call of LOSAT Web (src web) and each library list (src lib) against each format
    alone (the alone runs shared; the own format's too, where a call needs it, `multi_format_diff.own_needed`).
    `kept_cell`: the cell whose `KEPT_ERROR_TEXT` entries apply (a base variant)."""
    counts = Counts()
    work.mkdir(parents=True)
    try:
        alone: dict[str, diff.Result] = {}

        def one(outfmt: str) -> diff.Result:
            if outfmt not in alone:
                alone[outfmt] = diff.run_alone(example, case, outfmt, work)
                counts.runs += 1
            return alone[outfmt]

        rows: list[list[str]] = []
        for own, call, text in case.calls or []:
            results = {format.outfmt: one(format.outfmt) for format in call}
            multi = diff.run_web_call(example, case, own, call, work)
            counts.runs += 1
            if multi.silent:
                counts.skipped[f"{case.program} call ({diff.NOT_RUN_WEB['silent']})"] += 1
                continue
            if diff.own_needed(call, multi):
                multi.own_fails = one(own).rc != 0
            for position, row in enumerate(diff.web_rows(case, text, call, results, multi)):
                error = diff.shown_error(position, call, multi)
                result = results[call[position].outfmt]
                posts = diff.compared_posts(position, call, results, multi) if row[3] == "POSTS-DIFFER" else None
                rows.append(finished(row, "web", result, multi.streams[position], error, posts))
        for formats in case.lists:
            results = {outfmt: one(outfmt) for outfmt in formats}
            multi = diff.run_call(example, case, formats, work)
            counts.runs += 1
            kept = diff.KEPT_ERROR_TEXT.get((kept_cell, diff.list_text(formats))) if kept_cell else None
            for position, outfmt in enumerate(formats):
                result = results[outfmt]
                cls = diff.classify(outfmt, position, formats, results, multi, kept, case.argv)
                note = ("timeout; " if multi.timeout or result.timeout else "") + (
                    diff.first_line(multi.stderr) if multi.rc else "")
                row = [case.stem, diff.list_text(formats), outfmt, cls, case.program, str(result.rc), str(multi.rc),
                       str(len(result.streams[0])), str(len(multi.streams[position])),
                       "y" if result.stderr == multi.stderr else "n", note]
                rows.append(finished(row, "lib", result, multi.streams[position], multi.stderr if multi.rc else None))
        return rows, counts
    finally:
        shutil.rmtree(work, ignore_errors=True)


def summary(failing: list[list[str]], counted: collections.Counter, variants: list[Variant], counts: Counts,
            skipped: dict[str, int], seconds: float) -> str:
    """Counts per class, per src, program, place and form (`counted`: every row by (class, src, program, place,
    form)), the rows outside `GOOD_CLASSES` (`failing`), the axis values not applied, and the sizes of the run."""
    owns = sum(len(variant.owns) for variant in variants)
    lists = sum(len(lib_lists(variant.program, variant.lib)) for variant in variants)
    lines = [f"matrix: variants (argvs) {len(variants)}, web argv lines {owns}, library lists {lists}, runs "
             f"(processes) {counts.runs}, rows {sum(counted.values())}, seconds {seconds:.0f}"]
    for title, at in (("class", None), ("src", 1), ("program", 2), ("place", 3), ("form", 4), ("src and program", 5)):
        per: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
        for key, count in counted.items():
            name = "all" if at is None else f"{key[1]} {key[2]}" if at == 5 else key[at]
            per[name][key[0]] += count
        lines.append(f"per {title}:")
        for name in sorted(per):
            lines.append(f"  {name}: " + ", ".join(f"{cls} {per[name][cls]}" for cls in diff.CLASSES if per[name][cls]))
    lines.append(f"rows outside {'/'.join(GOOD_CLASSES)}: {len(failing)} (the fail table)")
    lines.append(f"not applied (axis: reason): {sum(count for name, count in skipped.items() if name[0] != '(')}")
    lines += [f"  {count}\t{name}" for name, count in sorted(skipped.items())]
    if counts.skipped:
        lines.append("calls not run: "
                     + "; ".join(f"{name}: {count}" for name, count in sorted(counts.skipped.items())))
    return "\n".join(lines) + "\n"


def run(example: Path, data: Path, calls_file: Path, table: Path | None, fail: Path | None, summary_file: Path | None,
        jobs: int, env: dict[str, str], work: Path, only: str = "", limit: int = 0) -> int:
    """Runs the variants of `data` (`prepare`) with LOSAT Web's calls of `calls_file`; writes the table (gzip),
    the rows outside `GOOD_CLASSES` (`fail`) and the summary. Exit status 1 when a row is outside them."""
    start = time.time()
    variants = [variant for variant in read_variants(data) if only in variant.key]
    if limit:
        variants = variants[:limit]
    gone = missing_inputs(variants)
    if gone:
        raise SystemExit(f"--matrix: {len(gone)} inputs of the variants are gone (first {gone[0]}): run "
                         "--matrix-prepare again")
    skipped = json.loads((data / "skipped.json").read_text())
    calls = diff.read_calls(calls_file.read_text())
    counts = Counts()
    cases = []
    for variant in variants:
        case = variant.case(env)
        case.calls = diff.web_calls(case, calls, counts.skipped)
        cases.append((variant, case))
    counted: collections.Counter = collections.Counter()
    failing: list[list[str]] = []
    table_out = gzip.open(table, "wt", compresslevel=3) if table else None
    try:
        if table_out:
            table_out.write("\t".join(COLUMNS) + "\n")
        # Processes, not threads: a thread pool's searches wait on one interpreter (ws 2026-12-17: 48 threads kept
        # the load near 12).
        with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, jobs)) as pool:
            futures = {pool.submit(run_variant, example, case, work / f"v{number}",
                                   variant.cell if (variant.place, variant.form) == ("base", "fix") else None):
                       variant for number, (variant, case) in enumerate(cases)}
            for future in concurrent.futures.as_completed(futures):
                variant = futures[future]
                rows, done = future.result()
                counts.runs += done.runs
                counts.skipped.update(done.skipped)
                for row in rows:
                    counted[(row[3], row[11], row[4], variant.place, variant.form)] += 1
                    if row[3] not in GOOD_CLASSES:
                        failing.append(row)
                if table_out:
                    table_out.write("".join("\t".join(row) + "\n" for row in rows))
    finally:
        if table_out:
            table_out.close()
    if fail:
        fail.write_text("\t".join(COLUMNS) + "\n" + "".join("\t".join(row) + "\n" for row in sorted(failing)))
    text = summary(failing, counted, variants, counts, skipped, time.time() - start)
    if summary_file:
        summary_file.write_text(text)
    print(text, end="")
    return 1 if failing else 0
