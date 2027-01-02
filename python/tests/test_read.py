"""`Search.read`: a search of the records gives what the search of the `Sequences` gives."""

from __future__ import annotations

import io
import pickle
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
from conftest import CASES, FASTA, fasta
from pylosat import (
    Alignment,
    ArgumentError,
    Database,
    InputError,
    LosatError,
    Outcome,
    Pssm,
    Record,
    Records,
    Search,
    SearchError,
    Sequences,
)

ENGINE_TESTS = FASTA.parent
OF1 = ENGINE_TESTS / "db_search" / "of1"
FORMATS = ("0", "6", "7", "11")
# psiblast's archive of a round from a PSSM ends the search of a FASTA subject, as in NCBI BLAST+.
PSSM_FORMATS = FORMATS[:3]

# As `CASES`, with psiblast.
PROGRAMS = [
    *CASES,
    (
        "psiblast",
        "outfmt0/e2e_many_query.faa",
        "outfmt0/e2e_many_subject.faa",
        {"evalue": 1e-5, "num_iterations": 2},
        ["-evalue", "1e-5", "-num_iterations", "2"],
    ),
]
by_program = pytest.mark.parametrize("case", PROGRAMS, ids=[case[0] for case in PROGRAMS])
deflines = pytest.mark.parametrize("parse_deflines", [False, True], ids=["", "parse_deflines"])

# Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSG"


def copies(count: int, name: str = "r") -> str:
    return "".join(f">{name}{number} t\n{PROTEIN}\n" for number in range(count))


# Queries of three query batches (blastp's hold 10,000 letters), then a record that the reader
# refuses, after two messages about its gap line.
REFUSED = copies(450) + ">bad\n>?x\nACGTAC%%%%\n"
SUBJECT = Sequences.from_text(copies(2, "s"))


def error_of(call: Callable[[], object]) -> LosatError:
    with pytest.raises(LosatError) as raised:
        call()
    return raised.value


def values(error: LosatError) -> tuple[object, ...]:
    """What an exception of pylosat holds."""
    return (
        type(error),
        str(error),
        error.message_bytes,
        error.diagnostics_bytes,
        error.output_bytes,
        error.reports,
        error.query_messages,
        error.bytes_written,
    )


@by_program
@deflines
def test_the_search_of_the_records_is_that_of_the_sequences(
    case, parse_deflines, command_line, tmp_path
):
    program, query, subject, options, words = case
    search = Search(program, **options, parse_deflines=parse_deflines)
    words = [*words, *(["-parse_deflines"] if parse_deflines else [])]
    inputs = Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject))
    read = search.read(*inputs)
    records = read.query, read.subject
    assert (read.query_error, read.query_error_warnings_bytes) == (None, b"")

    formats = PSSM_FORMATS if program == "psiblast" else FORMATS
    expected = search.run(*inputs, outfmt=formats, subject_rows=True)
    assert len(expected.hsps) > 0
    assert search.run(*records, outfmt=formats, subject_rows=True) == expected
    for report in expected.reports:
        stdout, stderr = command_line(
            program, fasta(query), fasta(subject), [*words, "-outfmt", report.outfmt]
        )
        assert (report.bytes, expected.diagnostics_bytes) == (stdout, stderr), report.outfmt
    # Without reports, one query batch at a time.
    assert search.run(*records, subject_rows=True).hsps == expected.hsps
    assert list(search.batches(*records)) == list(search.batches(*inputs))
    path, output = tmp_path / "report", io.BytesIO()
    written = search.run_to_file(*records, outfmt="6", path=path)
    assert search.run_into(*records, outfmt="6", output=output) == written
    assert written.diagnostics_bytes == expected.diagnostics_bytes
    assert path.read_bytes() == output.getvalue() == expected.reports[1].bytes

    # Another search of the program and its options of reading takes them too.
    other = Search(program, evalue=1e-20, parse_deflines=parse_deflines)
    assert other.run(*records, outfmt="6") == other.run(*inputs, outfmt="6")

    # Each side by itself, and each beside the other as `Sequences`.
    query_alone, subject_alone = search.read(inputs[0]), search.read(subject=inputs[1])
    assert (query_alone.subject, subject_alone.query) == (None, None)
    for mixed in (
        (query_alone.query, subject_alone.subject),
        (query_alone.query, inputs[1]),
        (inputs[0], subject_alone.subject),
        (read.query, inputs[1]),
        (inputs[0], read.subject),
        (read.query, subject_alone.subject),
    ):
        assert search.run(*mixed, outfmt=formats, subject_rows=True) == expected


@by_program
@deflines
def test_the_ids_are_those_of_the_reports(case, parse_deflines):
    program, query, subject, options, _ = case
    search = Search(program, **options, parse_deflines=parse_deflines)
    read = search.read(
        Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject), name="other")
    )
    columns = "6 qaccver saccver qlen slen"
    outcome = search.run(read.query, read.subject, outfmt=columns)
    [report] = outcome.reports
    assert len(outcome.hsps) > 0
    for hsp in outcome.hsps:
        q, s = read.query[hsp.q_idx], read.subject[hsp.s_idx]
        assert (hsp.query_id, hsp.subject_id) == (q.id, s.id)
        row = report.bytes[report.spans[hsp.index]].split()
        assert row == [q.id_bytes, s.id_bytes, b"%d" % q.length, b"%d" % s.length]
    assert (read.query.name, read.subject.name) == (fasta(query), "other")
    assert (read.query.role, read.subject.role) == ("query", "subject")


def test_the_values_of_a_record():
    search = Search("blastp")
    text = b">one a title \xff\xf0\x9f\n" + PROTEIN.encode() + b"\n>\n" + PROTEIN.encode() + b"\n"
    records = search.read(Sequences.from_text(text)).query
    assert isinstance(records, Records) and len(records) == 2
    first, second = records
    assert isinstance(first, Record)
    assert (first.index, first.id, first.id_bytes) == (0, "one", b"one")
    assert first.title_bytes == b"one a title \xff\xf0\x9f"
    assert first.title == first.title_bytes.decode("utf-8", "replace") == "one a title \ufffd\ufffd"
    assert (first.length, first.warnings, first.warnings_bytes) == (50, "", b"")
    assert (second.index, second.id, second.title) == (1, "Query_2", "")
    assert repr(records) == "<Records: 2 query records>"
    assert repr(first) == 'Record(index=0, id="one", length=50)'

    # As a sequence.
    assert [record.index for record in records] == [0, 1]
    assert (records[-1].index, records[-2].index) == (1, 0)
    assert [record.index for record in records[::-1]] == [1, 0]
    assert records[5:] == []
    assert [record.index for record in reversed(records)] == [1, 0]
    assert records[0] == first != second
    assert first in records and list(records).index(second) == 1
    assert {records[0], first, records[1]} == {first, second}
    again = search.read(Sequences.from_text(text), Sequences.from_text(text))
    assert len({first, again.query[0], again.subject[0]}) == 3
    for outside in (2, -3):
        with pytest.raises(IndexError):
            records[outside]
    for value in (records, first):
        with pytest.raises(TypeError, match="pickle"):
            pickle.dumps(value)

    # A record keeps the records.
    del records
    assert second.length == 50


def test_the_messages_of_the_reader_are_the_search_s():
    search = Search("blastp")
    query = Sequences.from_text(copies(1) + ">odd\nMKTAYI5AKQRQISF\n" + copies(1, "o"))
    subject = Sequences.from_text(copies(1, "s") + ">odd\nMKTAYI5AKQRQISF\n")
    read = search.read(query, subject)
    assert [bool(record.warnings_bytes) for record in read.query] == [False, True, False]
    assert [bool(record.warnings_bytes) for record in read.subject] == [False, True]
    assert read.query[1].warnings == read.query[1].warnings_bytes.decode()
    messages = [record.warnings_bytes for side in (read.subject, read.query) for record in side]
    outcome = search.run(query, subject, outfmt="6")
    assert outcome.diagnostics_bytes == b"".join(messages)
    assert search.run(read.query, read.subject, outfmt="6") == outcome


def test_the_reader_s_error_on_a_query_is_the_search_s():
    search = Search("blastp", max_target_seqs=5)
    query = Sequences.from_text(REFUSED)
    read = search.read(query, SUBJECT)
    assert len(read.query) == 450
    assert isinstance(read.query_error, SearchError)
    assert read.query_error.diagnostics_bytes == b""
    assert read.query_error_warnings_bytes
    assert read.query_error_warnings == read.query_error_warnings_bytes.decode()

    alone = search.read(query)
    assert values(alone.query_error) == values(read.query_error)
    for records in ((read.query, read.subject), (alone.query, SUBJECT)):
        for outfmt in ("6", ()):
            of_records = error_of(lambda: search.run(*records, outfmt=outfmt))
            expected = error_of(lambda: search.run(query, SUBJECT, outfmt=outfmt))
            assert values(of_records) == values(expected)
            assert type(expected) is type(read.query_error)
            assert expected.message_bytes == read.query_error.message_bytes
            assert expected.diagnostics_bytes.endswith(read.query_error_warnings_bytes)
        assert len(of_records.query_messages) == len(expected.query_messages)
        batches, before = search.batches(*records), []
        error = error_of(lambda: before.extend(batches))
        assert error.message_bytes == read.query_error.message_bytes
    # The reports of the query batches before the error.
    [(_, report)] = error_of(lambda: search.run(read.query, read.subject, outfmt="6")).reports
    assert report.count(b"\n") >= 400


def test_an_input_that_is_not_read_is_the_search_s_error(tmp_path):
    search = Search("blastp")
    good = Sequences.from_text(copies(1))
    missing = Sequences.from_fasta(tmp_path / "missing.faa")
    refused = Sequences.from_text(">bad\nACGTAC5%%%%\n")
    for query, subject in ((missing, good), (good, missing), (missing, refused), (good, refused)):
        error = error_of(lambda: search.read(query, subject))
        assert type(error) is InputError
        assert values(error) == values(error_of(lambda: search.run(query, subject)))
    assert type(error_of(lambda: search.read(missing))) is InputError
    subject_error = values(error_of(lambda: search.run(good, refused)))
    assert values(error_of(lambda: search.read(subject=refused))) == subject_error


@deflines
def test_a_database_and_a_session(parse_deflines):
    search = Search("blastp", evalue=10.0, parse_deflines=parse_deflines)
    query = Sequences.from_fasta(ENGINE_TESTS / "seqdb" / "prot.faa")
    database = Database(str(ENGINE_TESTS / "seqdb" / "db" / "prot_v5"))
    records = search.read(query).query
    expected = search.run(query, database, outfmt=FORMATS)
    assert len(expected.hsps) > 0
    assert search.run(records, database, outfmt=FORMATS) == expected
    report = expected.reports[1].bytes
    with search.open_session(database) as session:
        for _ in range(2):
            of_session = session.run(records, outfmt=FORMATS)
            assert of_session == session.run(query, outfmt=FORMATS)
            assert of_session.reports == expected.reports
        output = io.BytesIO()
        session.run_into(records, outfmt="6", output=output)
        assert output.getvalue() == report
        assert list(session.batches(records)) == list(session.batches(query))
        with pytest.raises(ValueError, match="subject records"):
            session.run(search.read(subject=query).subject)
        other = Search("blastp", parse_deflines=not parse_deflines).read(query).query
        with pytest.raises(ArgumentError, match="-parse_deflines: the query records"):
            session.run(other)
        assert session.run(records, outfmt="6").reports[0].bytes == report


def test_a_session_writes_the_records_report_to_a_file(tmp_path):
    search = Search("blastp", evalue=10.0)
    query = Sequences.from_fasta(ENGINE_TESTS / "seqdb" / "prot.faa")
    paths = tmp_path / "records", tmp_path / "sequences"
    with search.open_session(Database(str(ENGINE_TESTS / "seqdb" / "db" / "prot_v5"))) as session:
        for given, path in zip((search.read(query).query, query), paths):
            session.run_to_file(given, outfmt="0", path=path)
    assert paths[0].read_bytes() == paths[1].read_bytes() != b""


@pytest.mark.parametrize(
    ("program", "query", "subject"),
    [
        ("tblastn", Pssm(str(OF1 / "tnq1.pssm")), OF1 / "tns.fa"),
        (
            "psiblast",
            Alignment(str(ENGINE_TESTS / "fixtures" / "msa" / "ps6_b_db_0.aln")),
            FASTA / "PajaWSV.faa",
        ),
    ],
    ids=["pssm", "alignment"],
)
def test_a_query_that_a_file_holds(program, query, subject: Path):
    search = Search(program)
    sequences = Sequences.from_fasta(subject)
    expected = search.run(query, sequences, outfmt=PSSM_FORMATS)
    assert len(expected.hsps) > 0
    records = search.read(subject=sequences).subject
    assert search.run(query, records, outfmt=PSSM_FORMATS) == expected


def test_a_pattern():
    search = Search("psiblast")
    query = Sequences.from_text(copies(1))
    pattern = b"ID   TEST\nPA   Q-[RK]-Q.\n"
    read = search.read(query, SUBJECT)
    expected = search.run(query, SUBJECT, outfmt="7", phi_pattern=pattern)
    assert expected.hsps[0].occurrence is not None
    of_records = search.run(read.query, read.subject, outfmt="7", phi_pattern=pattern)
    assert of_records == expected


def test_records_of_other_options_are_refused(tmp_path):
    query, subject = Sequences.from_text(">lcl|a\n" + "ACGTTGCAAC" * 6), SUBJECT
    nucleotides = Sequences.from_text(">lcl|b\n" + "ACGTTGCAAC" * 6)
    plain, parsed = (Search("blastn", parse_deflines=on) for on in (False, True))

    def refusal(search: Search, *inputs: object, method: str = "run", **options: object) -> str:
        with pytest.raises(ArgumentError) as raised:
            getattr(search, method)(*inputs, **options)
        assert raised.value.diagnostics_bytes == b""
        return str(raised.value)

    read = plain.read(query, nucleotides)
    records = read.query, read.subject
    for method, options in (
        ("run", {}),
        ("run", {"outfmt": "6"}),
        ("batches", {}),
        ("run_to_file", {"outfmt": "6", "path": tmp_path / "not_written"}),
        ("run_into", {"outfmt": "6", "output": io.BytesIO()}),
    ):
        text = refusal(parsed, *records, method=method, **options)
        assert text.startswith("-parse_deflines: the query records were read without it")
    assert not (tmp_path / "not_written").exists()
    assert "-parse_deflines: the subject" in refusal(parsed, query, read.subject)
    assert "read with it" in refusal(plain, parsed.read(query).query, nucleotides)
    assert "read for blastn, not for tblastx" in refusal(Search("tblastx"), *records)
    assert "read for blastp, not for tblastn" in refusal(
        Search("tblastn"), Search("blastp").read(subject).query, nucleotides
    )

    # The query reader takes `-strand` with `-parse_deflines` alone, the subject's never.
    plus = Search("blastn", strand="plus")
    assert plus.run(*records) == plus.run(query, nucleotides)
    parsed_plus = Search("blastn", strand="plus", parse_deflines=True)
    both = parsed.read(query, nucleotides)
    assert "-strand" in refusal(parsed_plus, both.query, nucleotides)
    of_subject = parsed_plus.run(query, both.subject, outfmt="6")
    assert of_subject == parsed_plus.run(query, nucleotides, outfmt="6")


def test_one_reading_and_two_with_parse_deflines(tmp_path, command_line):
    # A subject of the query's id and other letters: the command line searches it, and so does a
    # search of the records of one reading. Each hit is written as its own record, so the records of
    # two readings are searched too; tblastn, which still finds the query in the subject, refuses
    # them.
    paths = tmp_path / "query.faa", tmp_path / "subject.faa"
    paths[0].write_text(f">lcl|a one\n{PROTEIN}\n")
    paths[1].write_text(f">lcl|a two\n{PROTEIN}MKV\n>lcl|b\n{PROTEIN}\n")
    inputs = tuple(Sequences.from_fasta(path) for path in paths)
    for program in ("blastp", "psiblast"):
        search = Search(program, parse_deflines=True)
        stdout, _ = command_line(program, *map(str, paths), ["-parse_deflines", "-outfmt", "6"])
        read = search.read(*inputs)
        outcome = search.run(read.query, read.subject, outfmt="6")
        assert outcome == search.run(*inputs, outfmt="6")
        assert outcome.reports[0].bytes == stdout != b""
        for records in ((read.query, inputs[1]), (search.read(inputs[0]).query, read.subject)):
            assert search.run(*records, outfmt="6").reports[0].bytes == stdout
    inputs = inputs[0], Sequences.from_text(">lcl|a two\nATGAAAACCGCGTATATTGCGAAACAGCGTCAGATTAGC\n")
    tblastn = Search("tblastn", parse_deflines=True)
    read = tblastn.read(*inputs)
    for records in ((read.query, inputs[1]), (tblastn.read(inputs[0]).query, read.subject)):
        assert type(error_of(lambda: tblastn.run(*records, outfmt="6"))) is SearchError


def test_what_a_search_does_not_take():
    search = Search("blastp")
    query = Sequences.from_text(copies(1))
    read = search.read(query, SUBJECT)
    with pytest.raises(ValueError, match="the subject records of a Search.read, not its query"):
        search.run(read.subject, SUBJECT)
    with pytest.raises(ValueError, match="the query records of a Search.read, not its subject"):
        search.batches(query, read.query)
    with pytest.raises(TypeError, match="the query of a Search.read"):
        search.run(read, SUBJECT)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="the subject of a Search.read or a Database"):
        search.run(query, read)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="a query, a subject or both"):
        search.read()
    for other in (Database("db"), read.query):
        with pytest.raises(TypeError, match="subject is a Sequences"):
            search.read(query, other)  # type: ignore[arg-type]


def test_a_dry_run_reads_nothing(tmp_path):
    search = Search.from_argv("blastp", ["-dryrun"])
    missing = Sequences.from_fasta(tmp_path / "missing.faa")
    read = search.read(missing, missing)
    assert (len(read.query), len(read.subject), read.query_error) == (0, 0, None)
    outcome = search.run(read.query, read.subject, outfmt="6")
    assert outcome == search.run(missing, missing, outfmt="6")
    assert outcome.reports[0].bytes == b""

    # Records that a search read are not looked at either, whatever they were read for.
    query = Sequences.from_text(copies(2))
    for reader in (Search("blastp"), Search("tblastn")):
        full = reader.read(query)
        assert search.run(full.query, SUBJECT, outfmt="6") == search.run(
            query, SUBJECT, outfmt="6"
        )
        assert search.batches(full.query, SUBJECT).query_count == 0
    # The records of a dry run are none, also for a search that searches.
    outcome = Search("blastp").run(search.read(query).query, SUBJECT, outfmt="6")
    assert (len(outcome.hsps), outcome.query_stats, outcome.reports[0].bytes) == (0, [], b"")


def test_an_input_without_a_record():
    search = Search("blastp")
    for text in ("", "# a comment\n"):
        empty = Sequences.from_text(text)
        read = search.read(empty, empty)
        assert (len(read.query), len(read.subject), read.query_error) == (0, 0, None)
        for ends in ((read.query, SUBJECT), (SUBJECT, read.subject)):
            of_text = tuple(empty if isinstance(side, Records) else side for side in ends)
            results = []
            for inputs in (ends, of_text):
                try:
                    results.append(search.run(*inputs, outfmt="6"))
                except LosatError as error:
                    results.append(values(error))
            assert results[0] == results[1]


def test_two_threads_search_the_same_records():
    search = Search("blastp", evalue=1e-5, parse_deflines=True, num_threads=2)
    inputs = (
        Sequences.from_fasta(fasta("outfmt0/e2e_many_query.faa")),
        Sequences.from_fasta(fasta("outfmt0/e2e_many_subject.faa")),
    )
    expected = search.run(*inputs, outfmt="0")
    read = search.read(*inputs)

    def run(_: int) -> Outcome:
        return search.run(read.query, read.subject, outfmt="0")

    with ThreadPoolExecutor(4) as pool:
        assert all(outcome == expected for outcome in pool.map(run, range(8)))
