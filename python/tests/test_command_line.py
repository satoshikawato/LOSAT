"""The binding against the command line: the reports and the records of the same search."""

from __future__ import annotations

from pathlib import Path

import pylosat
import pytest
from conftest import CASES, fasta
from pylosat import ArgumentError, Database, InputError, Search, SearchError, Sequences

COLUMNS = (
    "qaccver saccver length mismatch gapopen qstart qend sstart send score nident positive "
    "gaps qlen slen sstrand pident qframe sframe"
)


def search_of(case) -> Search:
    program, _, _, options, _ = case
    return Search(program, **options)


def inputs(case) -> tuple[Sequences, Sequences]:
    return Sequences.from_fasta(fasta(case[1])), Sequences.from_fasta(fasta(case[2]))


@pytest.mark.parametrize("case", CASES, ids=[case[0] for case in CASES])
@pytest.mark.parametrize("outfmt", ["6", "7", "0", "10", "6 qseqid sseqid evalue pident"])
def test_a_report_is_the_bytes_of_the_command_line(case, outfmt, command_line):
    program, query, subject, _, words = case
    stdout, stderr = command_line(program, fasta(query), fasta(subject), [*words, "-outfmt", outfmt])
    outcome = search_of(case).run(*inputs(case), outfmt=outfmt)
    assert outcome.reports[0].outfmt == outfmt
    assert outcome.reports[0].bytes == stdout
    assert outcome.diagnostics.encode() == stderr


@pytest.mark.parametrize("case", CASES, ids=[case[0] for case in CASES])
def test_the_table_holds_the_columns_of_the_command_line(case, command_line):
    program, query, subject, _, words = case
    stdout, _ = command_line(
        program, fasta(query), fasta(subject), [*words, "-outfmt", f"6 {COLUMNS}"]
    )
    rows = [line.split("\t") for line in stdout.decode().splitlines()]
    outcome = search_of(case).run(*inputs(case))
    assert len(outcome.hsps) == len(rows)
    assert len(rows) > 0
    for hsp, row in zip(outcome.hsps, rows):
        strand = hsp.subject_strand or "N/A"
        frames = row[-2:]
        del row[-2:]
        # Printed for a side that the program does not translate as well (`README.md`).
        if hsp.query_frame is not None:
            assert str(hsp.query_frame) == frames[0]
        if hsp.subject_frame is not None:
            assert str(hsp.subject_frame) == frames[1]
        assert [
            hsp.query_id,
            hsp.subject_id,
            *map(
                str,
                (
                    hsp.length,
                    hsp.mismatch,
                    hsp.gap_open,
                    hsp.q_start,
                    hsp.q_end,
                    hsp.s_start,
                    hsp.s_end,
                    hsp.raw_score,
                    hsp.num_ident,
                    hsp.num_positives,
                    hsp.gaps,
                    hsp.query_length,
                    hsp.subject_length,
                ),
            ),
            strand,
            f"{hsp.percent_identity:.3f}",
        ] == row


def test_diagnostics_hold_the_bytes_that_the_command_line_writes(command_line, tmp_path):
    # A subject without letters whose title is Latin-1 (`é` = E9): NCBI's warning quotes the title.
    query, subject = tmp_path / "q.fna", tmp_path / "s.faa"
    query.write_bytes(b">q\nATGAAAACCGCGTATATTGCGAAACAGCGCCAGATTAGCTTTGTGAAAAGCCATTTTAGC\n")
    # Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
    subject.write_bytes(b">s\xe9 t\n\n>s2\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSG\n")
    _, stderr = command_line("blastx", str(query), str(subject), ["-outfmt", "6"])
    assert b"s\xe9 t: Subject sequence contains no data" in stderr
    search = Search("blastx")
    inputs = (Sequences.from_fasta(query), Sequences.from_fasta(subject))
    outcome = search.run(*inputs, outfmt="6")
    assert outcome.diagnostics_bytes == stderr
    assert outcome.diagnostics == stderr.decode("utf-8", "replace")
    assert "s\ufffd t: Subject sequence contains no data" in outcome.diagnostics
    batches = list(search.batches(*inputs))
    assert b"".join(batch.diagnostics_bytes for batch in batches) == stderr
    assert "".join(batch.diagnostics for batch in batches) == outcome.diagnostics
    written = search.run_to_file(*inputs, outfmt="6", path=tmp_path / "report.tsv")
    assert written.diagnostics_bytes == stderr
    assert written.diagnostics == outcome.diagnostics


def test_the_keywords_mean_what_the_words_mean(command_line):
    query, subject = fasta("outfmt0/e2e_many_query.faa"), fasta("outfmt0/e2e_many_subject.faa")
    stdout, _ = command_line(
        "blastp", query, subject, ["-evalue", "0.001", "-max_target_seqs", "3", "-outfmt", "6"]
    )
    search = Search("blastp", evalue=0.001, max_target_seqs=3)
    outcome = search.run(Sequences.from_fasta(query), Sequences.from_fasta(subject), outfmt="6")
    assert outcome.reports[0].bytes == stdout


# The NCBI C++ Toolkit's `-logfile`, `-conffile` and `-dryrun` run in each search as on the command
# line (line RG item E1w-2): `losat`'s files and streams are the binding's.

TOOLKIT_CASES = [
    # tblastx sends its run's messages to the `-logfile` file, the other programs to stderr.
    ("tblastx", "outfmt0/tblastx_many_query.fasta", "outfmt0/tblastx_many_subject.fasta"),
    ("blastp", "outfmt0/e2e_many_query.faa", "outfmt0/e2e_many_subject.faa"),
]


@pytest.mark.parametrize("case", TOOLKIT_CASES, ids=[case[0] for case in TOOLKIT_CASES])
def test_the_logfile_is_the_command_line_s(case, command_line, tmp_path):
    program, query, subject = case
    words = ["-max_target_seqs", "1", "-outfmt", "6"]
    cli_log, library_log = tmp_path / "cli.log", tmp_path / "library.log"
    for log in (cli_log, library_log):
        log.write_bytes(b"OLD LINE\n")
    stdout, stderr = command_line(
        program, fasta(query), fasta(subject), [*words, "-logfile", str(cli_log)]
    )
    search = Search.from_argv(program, ["-max_target_seqs", "1", "-logfile", str(library_log)])
    assert not search.dry_run
    outcome = search.run(
        Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject)), outfmt="6"
    )
    assert outcome.reports[0].bytes == stdout
    assert outcome.diagnostics.encode() == stderr
    assert library_log.read_bytes() == cli_log.read_bytes()
    warning = f"Warning: [{program}] Examining 5 or more matches is recommended\n".encode()
    if program == "tblastx":
        assert (stderr, cli_log.read_bytes()) == (b"", b"OLD LINE\n" + warning)
    else:
        assert (stderr, cli_log.read_bytes()) == (warning, b"OLD LINE\n")


def test_a_dry_run_searches_nothing_and_reads_no_input(command_line, tmp_path):
    missing = str(tmp_path / "missing.faa")
    log = tmp_path / "dry.log"
    words = ["-evalue", "1", "-dryrun", "-logfile", str(log)]
    stdout, stderr = command_line("blastp", missing, missing, words)
    assert (stdout, stderr, log.read_bytes()) == (b"", b"", b"")
    log.unlink()
    search = Search.from_argv("blastp", words)
    assert search.dry_run
    assert not Search("blastp", evalue=1.0).dry_run
    inputs = (Sequences.from_fasta(missing), Sequences.from_fasta(missing))
    outcome = search.run(*inputs, outfmt=["6", "0"])
    assert [report.outfmt for report in outcome.reports] == ["6", "0"]
    assert [report.bytes for report in outcome.reports] == [b"", b""]
    assert len(outcome.hsps) == 0
    assert outcome.diagnostics == ""
    assert log.read_bytes() == b""
    out = tmp_path / "out.txt"
    assert search.run_to_file(*inputs, outfmt="6", path=out).diagnostics_bytes == b""
    assert not out.exists()
    batches = list(search.batches(*inputs))
    assert len(batches) == 1
    assert batches[0].query_indices == range(0, 0)
    assert len(batches[0].hsps) == 0
    assert batches[0].diagnostics == ""


def test_a_missing_conffile_is_ncbi_s_critical_post(tmp_path):
    missing = tmp_path / "missing.ini"
    search = Search.from_argv("blastp", ["-conffile", str(missing)])
    inputs = (
        Sequences.from_fasta(fasta("outfmt0/e2e_many_query.faa")),
        Sequences.from_fasta(fasta("outfmt0/e2e_many_subject.faa")),
    )
    critical = f'Critical: (106.23) Registry file "{missing}" not found, aborting.'
    with pytest.raises(SearchError) as error:
        search.run(*inputs, outfmt="6")
    assert str(error.value) == critical
    # A file that loads changes nothing.
    conffile = tmp_path / "c.ini"
    conffile.write_text("[BLAST]\n")
    loaded = Search.from_argv("blastp", ["-conffile", str(conffile)]).run(*inputs, outfmt="6")
    assert loaded.reports == Search("blastp").run(*inputs, outfmt="6").reports


def test_the_pssm_files_are_the_command_lines(command_line, tmp_path):
    # Series Q item Q6a: psiblast's PSSM files are written where the command line writes them;
    # `-save_each_pssm` numbers them over the batches (one query each) as over the command line's
    # run.
    query, subject = fasta("psiblast/q4c_tk_pol.faa"), fasta("PajaWSV.faa")
    cli, api = tmp_path / "cli", tmp_path / "api"
    cli.mkdir()
    api.mkdir()
    words = ["-num_iterations", "2", "-save_each_pssm", "-out_ascii_pssm", str(cli / "p.txt")]
    stdout, _ = command_line("psiblast", query, subject, [*words, "-outfmt", "6"])
    search = Search(
        "psiblast", num_iterations=2, save_each_pssm=True, out_ascii_pssm=str(api / "p.txt")
    )
    inputs = Sequences.from_fasta(query), Sequences.from_fasta(subject)
    assert len(list(search.batches(*inputs))) == 2
    names = sorted(path.name for path in cli.iterdir())
    assert names == ["p.txt.1", "p.txt.2"]
    assert sorted(path.name for path in api.iterdir()) == names
    for name in names:
        assert (api / name).read_bytes() == (cli / name).read_bytes()
    assert search.run(*inputs, outfmt="6").reports[0].bytes == stdout


def test_a_query_record_that_the_reader_refuses_ends_the_search_in_its_batch(
    many_batches, losat_fails, tmp_path
):
    # The command line reads its queries one batch at a time: a record that its reader refuses
    # ends the run in the batch that reads it, after the reports of the batches before (line WQA's
    # D10). The binding reads the inputs as the command line does (`api::read_input_records`).
    query_file, subject_file = many_batches
    query = tmp_path / "query.faa"
    query.write_bytes(Path(query_file).read_bytes() + b">bad\nACGTAC%%%%\n")
    out = tmp_path / "command_line.tsv"
    stderr = losat_fails(
        "blastp", "-query", str(query), "-subject", subject_file, "-outfmt", "6", "-out", str(out)
    )
    rows = out.read_bytes()
    assert rows, "the reports of the batches before the error"
    search = Search("blastp")
    inputs = (Sequences.from_fasta(query), Sequences.from_fasta(subject_file))
    with pytest.raises(SearchError) as written:
        search.run_to_file(*inputs, outfmt="6", path=tmp_path / "library.tsv")
    assert (tmp_path / "library.tsv").read_bytes() == rows
    assert written.value.message_bytes == stderr
    found = []
    with pytest.raises(SearchError) as batches:
        for batch in search.batches(*inputs):
            found.extend(batch.hsps)
    assert len(found) == rows.count(b"\n")
    assert batches.value.message_bytes == written.value.message_bytes
    with pytest.raises(SearchError) as run:
        search.run(*inputs)
    assert run.value.message_bytes == written.value.message_bytes


WARNING = b"Warning: [blastp] Examining 5 or more matches is recommended\n"


@pytest.fixture
def later_batch_error(many_batches, losat_exit, tmp_path):
    """A blastp search that fails in its last query batch, whose last record the reader refuses,
    after the reports of the batches before; its options post a warning first. The search, its
    inputs, and the command line's exit status, stdout and stderr with `-outfmt 6` and 7."""
    query_file, subject = many_batches
    query = tmp_path / "query.faa"
    query.write_bytes(Path(query_file).read_bytes() + b">bad\nACGTAC%%%%\n")
    words = ("-query", str(query), "-subject", subject, "-max_target_seqs", "1")
    written = {outfmt: losat_exit("blastp", *words, "-outfmt", outfmt) for outfmt in ("6", "7")}
    for status, stdout, stderr in written.values():
        assert status != 0
        assert stdout, "the reports of the batches before the error"
        assert stderr.startswith(WARNING)
    search = Search("blastp", max_target_seqs=1)
    inputs = (Sequences.from_fasta(query), Sequences.from_fasta(subject))
    return search, inputs, words, written


def test_an_error_after_the_first_reports_carries_them_and_the_diagnostics(later_batch_error):
    # What the command line writes before it ends: the reports of the batches before the error
    # on standard output, its warning and then the error on standard error.
    search, inputs, _, written = later_batch_error
    with pytest.raises(SearchError) as raised:
        search.run(*inputs, outfmt=["6", "7"])
    error = raised.value
    assert error.reports == [(outfmt, stdout) for outfmt, (_, stdout, _) in written.items()]
    for status, _, stderr in written.values():
        assert error.diagnostics_bytes + error.message_bytes == stderr
        assert error.exit_status == status
    assert error.output_bytes == b""


def test_an_error_of_a_report_in_a_file_carries_the_diagnostics(
    later_batch_error, losat_exit, tmp_path
):
    search, inputs, words, _ = later_batch_error
    out = tmp_path / "command_line.tsv"
    status, stdout, stderr = losat_exit("blastp", *words, "-outfmt", "6", "-out", str(out))
    assert (status != 0, stdout) == (True, b"")
    with pytest.raises(SearchError) as raised:
        search.run_to_file(*inputs, outfmt="6", path=tmp_path / "library.tsv")
    assert (tmp_path / "library.tsv").read_bytes() == out.read_bytes()
    error = raised.value
    assert error.diagnostics_bytes + error.message_bytes == stderr
    assert (error.exit_status, error.output_bytes, error.reports) == (status, b"", [])


def test_an_error_of_a_later_batch_carries_what_its_batch_wrote(later_batch_error):
    # A step's error carries what its own batch wrote before it; the batches before gave theirs,
    # and together they are the command line's standard error before its error. `Search.run`
    # without reports holds the whole call's.
    search, inputs, _, written = later_batch_error
    status, _, stderr = written["6"]
    seen = []
    with pytest.raises(SearchError) as raised:
        for batch in search.batches(*inputs):
            seen.append(batch)
    assert seen, "the batches before the error"
    error = raised.value
    before = b"".join(batch.diagnostics_bytes for batch in seen)
    assert before.startswith(WARNING)
    assert before + error.diagnostics_bytes + error.message_bytes == stderr
    assert (error.exit_status, error.output_bytes, error.reports) == (status, b"", [])
    with pytest.raises(SearchError) as typed:
        search.run(*inputs)
    assert typed.value.diagnostics_bytes + typed.value.message_bytes == stderr
    assert (typed.value.output_bytes, typed.value.reports) == (b"", [])


def test_an_error_before_any_output_carries_empty_bytes(losat_exit, tmp_path):
    # A first query batch without a query: the command line writes no report and the error alone.
    query = tmp_path / "query.faa"
    query.write_bytes(b"\n; a comment\n\n")
    subject = fasta("outfmt0/e2e_many_subject.faa")
    status, stdout, stderr = losat_exit(
        "blastp", "-query", str(query), "-subject", subject, "-outfmt", "6"
    )
    assert (status != 0, stdout) == (True, b"")
    search = Search("blastp")
    inputs = (Sequences.from_fasta(query), Sequences.from_fasta(subject))
    with pytest.raises(SearchError) as reported:
        search.run(*inputs, outfmt="6")
    assert reported.value.reports == [("6", b"")]
    with pytest.raises(SearchError) as typed:
        search.run(*inputs)
    with pytest.raises(SearchError) as in_file:
        search.run_to_file(*inputs, outfmt="6", path=tmp_path / "library.tsv")
    with pytest.raises(SearchError) as batches:
        next(search.batches(*inputs))
    for raised in (reported, typed, in_file, batches):
        error = raised.value
        assert (error.diagnostics_bytes, error.output_bytes) == (b"", b"")
        assert (error.message_bytes, error.exit_status) == (stderr, status)
    for raised in (typed, in_file, batches):
        assert raised.value.reports == []
    # An input that is not read fails before the search: nothing written, and each requested
    # report empty.
    missing = str(tmp_path / "missing.faa")
    status, stdout, _ = losat_exit("blastp", "-query", missing, "-subject", subject, "-outfmt", "6")
    assert (status != 0, stdout) == (True, b"")
    with pytest.raises(InputError) as unread:
        search.run(Sequences.from_fasta(missing), inputs[1], outfmt=["6", "7"])
    error = unread.value
    assert (error.diagnostics_bytes, error.output_bytes) == (b"", b"")
    assert error.reports == [("6", b""), ("7", b"")]


def test_an_input_that_is_not_read_fails_as_the_command_line(losat_exit, tmp_path):
    # The command line reads its subjects before it opens its query, and writes nothing before
    # that error (the warning of `-max_target_seqs 1` comes after its inputs are read): a subject
    # that does not open, or whose record the reader refuses, is the error where both fail.
    subject = fasta("outfmt0/e2e_many_subject.faa")
    missing, unread = str(tmp_path / "missing.faa"), str(tmp_path / "unread.faa")
    bad = tmp_path / "bad.faa"
    bad.write_bytes(b">bad\nMKT%%%%\n")
    search = Search("blastp", max_target_seqs=1)
    for query, subject_input in ((missing, unread), (missing, str(bad)), (missing, subject)):
        status, stdout, stderr = losat_exit(
            "blastp", "-query", query, "-subject", subject_input, "-max_target_seqs", "1"
        )
        assert (status, stdout) == (1, b"")
        inputs = (Sequences.from_fasta(query), Sequences.from_fasta(subject_input))
        with pytest.raises(InputError) as raised:
            search.run(*inputs, outfmt="6")
        error = raised.value
        assert (error.diagnostics_bytes, error.output_bytes) == (b"", b"")
        assert error.message_bytes == stderr.rstrip(b"\n")
        assert error.exit_status == status


def test_an_exception_has_the_command_lines_exit_status(losat_exit, tmp_path):
    # The class of an exception does not tell it: of three `SearchError`s and two `ArgumentError`s
    # each has its own. A refusal that only the library makes has the 1 of LOSAT's refusals.
    query = subject = fasta("outfmt0/e2e_many_subject.faa")
    missing = str(tmp_path / "missing")
    inputs = (Sequences.from_fasta(query), Sequences.from_fasta(subject))
    files = ("-query", query, "-subject", subject)

    def no_database():
        Search("blastp").run(inputs[0], Database(missing), outfmt="6")

    def no_range():
        Search("blastp", query_loc="5-3").run(*inputs, outfmt="6")

    def no_configuration():
        Search.from_argv("blastp", ["-conffile", missing]).run(*inputs, outfmt="6")

    def no_format():
        Search("blastp").run(*inputs, outfmt="99")

    def no_number():
        Search.from_argv("blastp", ["-evalue", "abc"])

    def no_tool_database():
        pylosat.blastdbcmd("-db", missing, "-info")

    for call, kind, status, words in (
        (no_database, SearchError, 2, ("blastp", "-query", query, "-db", missing)),
        (no_range, SearchError, 3, ("blastp", *files, "-query_loc", "5-3")),
        (no_configuration, SearchError, 255, ("blastp", *files, "-conffile", missing)),
        (no_format, ArgumentError, 255, ("blastp", *files, "-outfmt", "99")),
        (no_number, ArgumentError, 1, ("blastp", *files, "-evalue", "abc")),
        (no_tool_database, SearchError, 2, ("blastdbcmd", "-db", missing, "-info")),
    ):
        assert losat_exit(*words)[0] == status, words
        with pytest.raises(kind) as raised:
            call()
        assert type(raised.value) is kind
        assert raised.value.exit_status == status, words
    with pytest.raises(ArgumentError) as refused:
        Search("blastp").run(*inputs, columns=["nosuch"])
    assert refused.value.exit_status == 1


def test_a_query_of_comment_lines_only_fails_as_the_command_line(losat_fails, tmp_path):
    # Blank and comment lines only are not NCBI's `Query is Empty!` (white space only): the first
    # query batch has no query, which the command line refuses.
    query = tmp_path / "query.faa"
    query.write_bytes(b"\n; a comment\n\n")
    subject = fasta("outfmt0/e2e_many_subject.faa")
    stderr = losat_fails("blastp", "-query", str(query), "-subject", subject, "-outfmt", "6")
    assert b"Empty sequence list" in stderr
    with pytest.raises(SearchError) as caught:
        Search("blastp").run(Sequences.from_fasta(query), Sequences.from_fasta(subject), outfmt="6")
    assert caught.value.message_bytes == stderr
