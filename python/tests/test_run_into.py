"""`Search.run_into`: a report into the caller's object, as the search makes it."""

from __future__ import annotations

import _thread
import codecs
import dataclasses
import errno
import gzip
import io
import pickle
import subprocess
import sys
import tempfile
import threading
import warnings

import pylosat
import pytest
from conftest import CASES, FASTA, fasta
from pylosat import (
    Alignment,
    Database,
    FileOutcome,
    InputError,
    LosatError,
    Pssm,
    Search,
    SearchError,
    Sequences,
)

ENGINE_TESTS = FASTA.parent
MIB = 1 << 20

# As `CASES`, with psiblast.
PROGRAMS = [
    *CASES,
    (
        "psiblast",
        "outfmt0/e2e_many_query.faa",
        "outfmt0/e2e_many_subject.faa",
        {"evalue": 1e-5},
        ["-evalue", "1e-5"],
    ),
]
by_program = pytest.mark.parametrize("case", PROGRAMS, ids=[case[0] for case in PROGRAMS])


class Sink:
    """Takes everything, and remembers the calls."""

    def __init__(self) -> None:
        self.parts: list[bytes] = []
        self.calls: list[str] = []
        self.threads: set[int] = set()

    def write(self, data: bytes, /) -> int | None:
        assert type(data) is bytes and data
        self.calls.append("write")
        self.threads.add(threading.get_ident())
        self.parts.append(data)
        return len(data)

    def flush(self) -> None:
        self.calls.append("flush")
        self.threads.add(threading.get_ident())

    def close(self) -> None:
        self.calls.append("close")

    @property
    def bytes(self) -> bytes:
        return b"".join(self.parts)


class FailsAt(Sink):
    """Raises `error` from its write number `at` (0-based), or from `flush`."""

    def __init__(self, error: BaseException, at: int | None = 0) -> None:
        super().__init__()
        self.error = error
        self.at = at
        # The length of what the failing write got.
        self.refused = 0

    def write(self, data: bytes, /) -> int | None:
        if self.at == len(self.parts):
            self.calls.append("write")
            self.refused = len(data)
            raise self.error
        return super().write(data)

    def flush(self) -> None:
        super().flush()
        if self.at is None:
            raise self.error


def inputs(query: str, subject: str) -> tuple[Sequences, Sequences]:
    return Sequences.from_fasta(query), Sequences.from_fasta(subject)


# Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSG"


# One codon for each of its residues.
CODONS = dict(
    zip(
        "ADEFGHIKLMNPQRSTVY",
        "GCT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAG CGT TCT ACT GTT TAT".split(),
        strict=True,
    )
)
NUCLEOTIDE = "".join(CODONS[residue] for residue in PROTEIN)


def copies(count: int, sequence: str = PROTEIN) -> str:
    return "".join(f">r{number} t\n{sequence}\n" for number in range(count))


# Queries of three query batches (blastp's hold 10,000 letters).
BATCHES = copies(450)


@pytest.fixture(scope="module")
def small() -> tuple[Search, tuple[Sequences, Sequences], bytes]:
    """A search with a report of one chunk: the search, its inputs and the report."""
    search = Search("blastp", evalue=1e-5)
    records = inputs(fasta("outfmt0/e2e_many_query.faa"), fasta("outfmt0/e2e_many_subject.faa"))
    report = search.run(*records, outfmt="6").reports[0].bytes
    assert 100 < len(report) < MIB
    return search, records, report


@pytest.fixture(scope="module")
def large() -> tuple[Search, tuple[Sequences, Sequences], bytes]:
    """As `small`, with a report of several chunks from several query batches."""
    search = Search("blastp", evalue=1e-5)
    records = Sequences.from_text(BATCHES), Sequences.from_text(copies(20))
    report = search.run(*records, outfmt="0").reports[0].bytes
    assert len(report) > 3 * MIB
    return search, records, report


def without_command(report: bytes) -> bytes:
    """`report` without SAM's line of the program, which holds the command line's words."""
    lines = report.splitlines(keepends=True)
    return b"".join(line for line in lines if not line.startswith(b"@PG\t"))


@by_program
@pytest.mark.parametrize("threads", [1, 4])
def test_the_bytes_are_the_command_line_s(case, threads, command_line, tmp_path):
    program, query, subject, options, words = case
    search = Search(program, **{**options, "num_threads": threads})
    if "-num_threads" in words:
        words = words[: words.index("-num_threads")]
    words = [*words, "-num_threads", str(threads)]
    records = inputs(fasta(query), fasta(subject))
    out = tmp_path / "out"
    for outfmt in ("0", "5", "6", "7", "11", "15", *(["17"] if program == "blastn" else [])):
        _, stderr = command_line(
            program, fasta(query), fasta(subject), [*words, "-outfmt", outfmt, "-out", str(out)]
        )
        sink = Sink()
        written = search.run_into(*records, outfmt=outfmt, output=sink)
        whole = search.run(*records, outfmt=outfmt)
        assert sink.bytes == whole.reports[0].bytes, outfmt
        assert without_command(sink.bytes) == without_command(out.read_bytes()), outfmt
        assert written == FileOutcome(stderr), outfmt
        assert written.diagnostics_bytes == whole.diagnostics_bytes, outfmt
        assert sink.bytes and sink.calls[-1] == "flush", outfmt


def test_the_rounds_of_psiblast(command_line):
    names = fasta("outfmt0/e2e_many_query.faa"), fasta("outfmt0/e2e_many_subject.faa")
    search = Search("psiblast", evalue=1e-5, num_iterations=2)
    for outfmt in ("0", "7"):
        words = ["-evalue", "1e-5", "-num_iterations", "2", "-outfmt", outfmt]
        stdout, stderr = command_line("psiblast", *names, words)
        sink = Sink()
        assert search.run_into(*inputs(*names), outfmt=outfmt, output=sink) == FileOutcome(stderr)
        assert sink.bytes == stdout


@pytest.mark.parametrize(
    ("program", "query", "subject", "words"),
    [
        (
            "blastp",
            Sequences.from_fasta(fasta("PajaWSV.faa")),
            Database(str(ENGINE_TESTS / "db_search" / "paja")),
            ["-query", fasta("PajaWSV.faa"), "-db", str(ENGINE_TESTS / "db_search" / "paja")],
        ),
        (
            "tblastn",
            Pssm(str(ENGINE_TESTS / "db_search" / "of1" / "tnq1.pssm")),
            Sequences.from_fasta(ENGINE_TESTS / "db_search" / "of1" / "tns.fa"),
            [
                "-in_pssm",
                str(ENGINE_TESTS / "db_search" / "of1" / "tnq1.pssm"),
                "-subject",
                str(ENGINE_TESTS / "db_search" / "of1" / "tns.fa"),
            ],
        ),
        (
            "psiblast",
            Alignment(str(ENGINE_TESTS / "fixtures" / "msa" / "ps6_b_db_0.aln")),
            Sequences.from_fasta(fasta("PajaWSV.faa")),
            [
                "-in_msa",
                str(ENGINE_TESTS / "fixtures" / "msa" / "ps6_b_db_0.aln"),
                "-subject",
                fasta("PajaWSV.faa"),
            ],
        ),
    ],
    ids=["database", "pssm", "alignment"],
)
@pytest.mark.parametrize("outfmt", ["0", "6"])
def test_each_kind_of_input(program, query, subject, words, outfmt, losat):
    stdout, stderr = losat(program, *words, "-outfmt", outfmt)
    sink = Sink()
    written = Search(program).run_into(query, subject, outfmt=outfmt, output=sink)
    assert sink.bytes == stdout and stdout
    assert written.diagnostics_bytes == stderr


def test_a_large_report_comes_in_chunks(large):
    search, records, report = large
    sink = Sink()
    search.run_into(*records, outfmt="0", output=sink)
    assert sink.bytes == report
    assert [len(part) for part in sink.parts[:-1]] == [MIB] * (len(report) // MIB)
    assert sink.calls == ["write"] * len(sink.parts) + ["flush"]
    assert sink.threads == {threading.get_ident()}


def test_an_archive_is_formatted_again(small):
    search, records, report = small
    archive = io.BytesIO()
    search.run_into(*records, outfmt="11", output=archive)
    again = pylosat.blast_formatter("-archive", "-", "-outfmt", "6", input=archive.getvalue())
    assert again.bytes == report


@pytest.mark.parametrize("outfmt", ["13", "14", "99", "x"])
def test_a_format_that_run_refuses(outfmt, small):
    search, records, _ = small
    with pytest.raises(LosatError) as of_run:
        search.run(*records, outfmt=outfmt)
    sink = Sink()
    with pytest.raises(LosatError) as raised:
        search.run_into(*records, outfmt=outfmt, output=sink)
    assert type(raised.value) is type(of_run.value)
    assert raised.value.message_bytes == of_run.value.message_bytes
    assert raised.value.diagnostics_bytes == of_run.value.diagnostics_bytes
    assert (raised.value.bytes_written, sink.bytes) == (0, b"")


def test_the_files_of_the_standard_library(large, tmp_path):
    search, records, report = large
    path = tmp_path / "report"

    def written(file) -> bytes:
        with file:
            search.run_into(*records, outfmt="0", output=file)
            assert not file.closed
            # Flushed: the file has it all.
            return path.read_bytes()

    memory = io.BytesIO()
    search.run_into(*records, outfmt="0", output=memory)
    assert memory.getvalue() == report
    assert written(open(path, "wb")) == report
    assert written(open(path, "wb", buffering=0)) == report
    with gzip.open(path, "wb") as file:
        search.run_into(*records, outfmt="0", output=file)
    assert gzip.decompress(path.read_bytes()) == report
    for temporary in (tempfile.TemporaryFile(), tempfile.SpooledTemporaryFile()):
        with temporary:
            search.run_into(*records, outfmt="0", output=temporary)
            temporary.seek(0)
            assert temporary.read() == report
    with tempfile.NamedTemporaryFile() as named:
        search.run_into(*records, outfmt="0", output=named)
        named.seek(0)
        assert named.read() == report


def test_an_object_that_takes_a_part_gets_the_rest(small):
    search, records, report = small

    class Seven(Sink):
        def write(self, data: bytes, /) -> int:
            self.parts.append(data[:7])
            return len(self.parts[-1])

    sink = Seven()
    search.run_into(*records, outfmt="6", output=sink)
    assert sink.bytes == report


def test_none_means_everything_but_from_a_raw_file(small):
    search, records, report = small

    class Plain:
        def __init__(self) -> None:
            self.data = b""

        def write(self, data: bytes, /) -> None:
            self.data += data

    plain = Plain()
    search.run_into(*records, outfmt="6", output=plain)
    assert plain.data == report

    class Raw(io.RawIOBase):
        """Takes 5 bytes, then would block."""

        taken = 0

        def writable(self) -> bool:
            return True

        def write(self, data, /):
            if self.taken:
                return None
            self.taken = 5
            return 5

    with pytest.raises(BlockingIOError) as raised:
        search.run_into(*records, outfmt="6", output=Raw())
    assert raised.value.errno == errno.EAGAIN
    assert raised.value.characters_written == raised.value.bytes_written == 5


@pytest.mark.parametrize("returned", [0, -1, "length + 1", 1 << 80, -(1 << 80)])
def test_a_count_out_of_range_is_an_error(returned, small):
    search, records, report = small

    class Wrong(Sink):
        def write(self, data: bytes, /) -> int:
            if not self.parts:
                self.parts.append(data[:3])
                return 3
            self.calls.append("write")
            return len(data) + 1 if returned == "length + 1" else returned

    sink = Wrong()
    with pytest.raises(OSError, match=f"from 1 to {len(report) - 3}$") as raised:
        search.run_into(*records, outfmt="6", output=sink)
    assert raised.value.bytes_written == 3
    assert sink.calls == ["write"]


def test_a_result_that_is_no_count_is_an_error(small):
    search, records, _ = small

    class Async(Sink):
        async def write(self, data: bytes, /) -> int:  # type: ignore[override]
            return len(data)

    class Other(Sink):
        returned: object = "7"

        def write(self, data: bytes, /):
            return self.returned

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # The coroutine is never awaited.
        with pytest.raises(TypeError, match="coroutine") as raised:
            search.run_into(*records, outfmt="6", output=Async())
    assert raised.value.bytes_written == 0
    for returned in ("7", 7.0, True, b"7"):
        sink = Other()
        sink.returned = returned
        with pytest.raises(TypeError, match=type(returned).__name__) as raised:
            search.run_into(*records, outfmt="6", output=sink)
        assert raised.value.bytes_written == 0
        assert sink.calls == []


def test_an_output_that_takes_no_bytes_is_refused_before_the_inputs_are_read(tmp_path):
    missing = Sequences.from_fasta(tmp_path / "missing.faa")
    search = Search("blastp")

    def refused(output: object, error: type[Exception], text: str) -> None:
        with pytest.raises(error, match=text):
            search.run_into(missing, missing, outfmt="6", output=output)

    path = tmp_path / "file"
    path.write_bytes(b"old")
    refused(str(path), TypeError, "run_to_file")
    refused(path, TypeError, "run_to_file")
    refused(None, TypeError, "run_to_file")
    binary = "binary mode"
    refused(io.StringIO(), TypeError, binary)
    with open(path, "a") as text:
        refused(text, TypeError, binary)
    with tempfile.NamedTemporaryFile("w") as text:
        refused(text, TypeError, binary)
    with tempfile.SpooledTemporaryFile(mode="w") as text:
        refused(text, TypeError, binary)
    with codecs.open(str(path), "a", "utf-8") as text:
        refused(text, TypeError, binary)
    refused(codecs.getwriter("utf-8")(io.BytesIO()), TypeError, binary)
    with open(path, "rb") as file:
        refused(file, io.UnsupportedOperation, "writable")
    with open(path, "rb", buffering=0) as file:
        refused(file, io.UnsupportedOperation, "writable")
    assert path.read_bytes() == b"old"


def test_a_binary_output_may_have_an_encoding(small):
    class Stream(Sink):
        # As Werkzeug's `ResponseStream`.
        mode = "wb+"
        encoding = "utf-8"

    search, records, report = small
    output = Stream()
    search.run_into(*records, outfmt="6", output=output)
    assert output.bytes == report


@dataclasses.dataclass(frozen=True)
class Frozen(Exception):
    text: str


class Own(Exception):
    @property
    def bytes_written(self) -> str:
        return "its own"


@pytest.mark.parametrize(
    "error", [OSError("full"), Frozen("frozen"), Own("own"), SystemExit(3), KeyboardInterrupt()]
)
@pytest.mark.parametrize("at", [0, 2, None], ids=["first", "later", "flush"])
def test_an_exception_of_the_output_comes_back_as_it_is(error, at, large):
    search, records, report = large
    sink = FailsAt(error, at)
    with pytest.raises(type(error)) as raised:
        search.run_into(*records, outfmt="0", output=sink)
    assert raised.value is error
    assert raised.value.__context__ is None
    # Its traceback leads to the output.
    names = [entry.name for entry in raised.traceback]
    assert names[-1] == ("flush" if at is None else "write")
    count = len(report) if at is None else at * MIB
    assert error.bytes_written == ("its own" if isinstance(error, Own) else count)
    assert sink.bytes == report[:count]
    # No call after it.
    assert len(sink.calls) == len(sink.parts) + 1
    BaseException.__setattr__(error, "__traceback__", None)


@by_program
@pytest.mark.parametrize("threads", [1, 4])
def test_no_search_hides_the_output_s_exception(case, threads):
    """The engine meets a write that fails: the report goes on after the first chunk."""
    program = case[0]
    query, subject = {
        "blastn": (NUCLEOTIDE, NUCLEOTIDE),
        "blastx": (NUCLEOTIDE, PROTEIN),
        "tblastn": (PROTEIN, NUCLEOTIDE),
        "tblastx": (NUCLEOTIDE, NUCLEOTIDE),
    }.get(program, (PROTEIN, PROTEIN))
    search = Search(program, evalue=1e-3, num_threads=threads)
    subjects = Sequences.from_text(copies(100, subject))
    # Each report is above 2 MiB: the engine itself then meets a failed write, at the latest that of
    # the second chunk.
    for outfmt, count in (("0", 70), ("5", 70), ("6 std qseq sseq", 200), ("11", 70)):
        sink = FailsAt(ZeroDivisionError(outfmt))
        with pytest.raises(ZeroDivisionError) as raised:
            search.run_into(
                Sequences.from_text(copies(count, query)), subjects, outfmt=outfmt, output=sink
            )
        assert raised.value is sink.error
        assert raised.value.bytes_written == 0
        assert sink.calls == ["write"]
        # A whole chunk: the search gave it while it wrote, not at its end (`Chunks::end`).
        assert sink.refused == MIB


def test_an_exception_of_the_output_stops_the_search(tmp_path):
    # psiblast with rounds searches one query after the other, and saves the PSSM of each: the
    # queries after the one whose report the output refused are not searched.
    text = (FASTA / "outfmt0" / "e2e_many_query.faa").read_text()
    records = (
        Sequences.from_text(text * 8),
        Sequences.from_fasta(fasta("outfmt0/e2e_many_subject.faa")),
    )

    def saved(name: str, output: Sink) -> int:
        (tmp_path / name).mkdir()
        options = {"num_iterations": 2, "save_each_pssm": True}
        pssm = str(tmp_path / name / "pssm")
        search = Search("psiblast", evalue=1e-5, out_ascii_pssm=pssm, **options)
        try:
            search.run_into(*records, outfmt="0", output=output)
        except ZeroDivisionError:
            assert output.calls == ["write"]
        return len(list((tmp_path / name).iterdir()))

    assert 0 < saved("stopped", FailsAt(ZeroDivisionError())) < saved("whole", Sink()) == 8


@pytest.fixture
def later_batch_error(losat_exit, tmp_path):
    """A search that fails in its last query batch, whose last record the reader refuses, after a
    warning: the search, its inputs, and the command line's stdout and stderr with `-outfmt 6`."""
    query, subject = tmp_path / "query.faa", tmp_path / "subject.faa"
    query.write_text(BATCHES + ">bad\nACGTAC%%%%\n")
    subject.write_text(copies(2))
    words = ("-query", str(query), "-subject", str(subject), "-max_target_seqs", "1", "-outfmt", "6")
    status, stdout, stderr = losat_exit("blastp", *words)
    assert status != 0 and 0 < len(stdout) < MIB
    return Search("blastp", max_target_seqs=1), inputs(str(query), str(subject)), stdout, stderr


def test_a_search_that_fails_later_has_written_its_report_so_far(later_batch_error):
    search, records, stdout, stderr = later_batch_error
    sink = Sink()
    with pytest.raises(SearchError) as raised:
        search.run_into(*records, outfmt="6", output=sink)
    error = raised.value
    assert sink.bytes == stdout
    assert sink.calls == ["write", "flush"]
    assert error.diagnostics_bytes and error.diagnostics_bytes + error.message_bytes == stderr
    assert (error.output_bytes, error.reports, error.query_messages) == (b"", [], [])
    assert error.bytes_written == len(stdout)
    copy = pickle.loads(pickle.dumps(error))
    assert (type(copy), copy.bytes_written) == (SearchError, len(stdout))
    with pytest.raises(SearchError) as of_run:
        search.run(*records, outfmt="6")
    assert of_run.value.bytes_written is None
    assert of_run.value.diagnostics_bytes == error.diagnostics_bytes


@pytest.mark.parametrize("at", [0, None], ids=["write", "flush"])
def test_an_output_that_fails_after_the_search_did(at, later_batch_error):
    search, records, stdout, stderr = later_batch_error
    error = OSError("full")
    with pytest.raises(OSError) as raised:
        search.run_into(*records, outfmt="6", output=FailsAt(error, at))
    assert raised.value is error
    failed = raised.value.__context__
    assert isinstance(failed, SearchError)
    assert failed.diagnostics_bytes + failed.message_bytes == stderr
    assert error.bytes_written == failed.bytes_written == (0 if at == 0 else len(stdout))

    # Behind the contexts that the exception has.
    class Chained(Sink):
        def write(self, data: bytes, /) -> int:
            try:
                raise KeyError("first")
            except KeyError:
                raise OSError("second")

    with pytest.raises(OSError) as chained:
        search.run_into(*records, outfmt="6", output=Chained())
    first = chained.value.__context__
    assert isinstance(first, KeyError) and isinstance(first.__context__, SearchError)


def test_an_input_that_is_not_read(tmp_path, small):
    _, (_, subject), _ = small
    sink = Sink()
    with pytest.raises(InputError) as raised:
        missing = Sequences.from_fasta(tmp_path / "missing.faa")
        Search("blastp").run_into(missing, subject, outfmt="6", output=sink)
    assert (raised.value.bytes_written, raised.value.reports) == (0, [])
    assert "write" not in sink.calls


def test_the_output_may_call_pylosat(small):
    _, records, report = small
    archive = Search("blastp", evalue=1e-5).run(*records, outfmt="11").reports[0].bytes
    for outer, inner in ((1, 1), (1, 3), (2, 2), (2, 3), (3, 1)):
        found = []

        class Calls(Sink):
            def write(self, data: bytes, /) -> int | None:
                search = Search("blastp", evalue=1e-5, num_threads=inner)
                found.append(search.run(*records, outfmt="6").reports[0].bytes)
                nested = Sink()
                search.run_into(*records, outfmt="6", output=nested)
                found.append(nested.bytes)
                words = ("-archive", "-", "-outfmt", "6")
                found.append(pylosat.blast_formatter(*words, input=archive).bytes)
                return super().write(data)

        sink = Calls()
        search = Search("blastp", evalue=1e-5, num_threads=outer)
        search.run_into(*records, outfmt="6", output=sink)
        assert sink.bytes == report
        assert found == [report] * 3 * len(sink.parts) and found


def test_two_threads_write_to_their_own_outputs(large):
    search, records, report = large
    sinks = [Sink(), Sink()]
    callers = [0, 0]

    def run(position: int) -> None:
        callers[position] = threading.get_ident()
        search.run_into(*records, outfmt="0", output=sinks[position])

    threads = [threading.Thread(target=run, args=(position,)) for position in range(2)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    for sink, caller in zip(sinks, callers):
        assert sink.bytes == report
        assert sink.threads == {caller}


def test_a_dry_run_writes_nothing(tmp_path):
    missing = Sequences.from_fasta(tmp_path / "missing.faa")
    sink = Sink()
    search = Search.from_argv("blastp", ["-dryrun"])
    assert search.run_into(missing, missing, outfmt="6", output=sink) == FileOutcome(b"")
    assert sink.calls == ["flush"]


def test_ctrl_c_in_the_output_is_its_exception(large):
    search, records, report = large

    class Interrupted(Sink):
        def write(self, data: bytes, /) -> int | None:
            if self.parts:
                _thread.interrupt_main()
                for _ in range(1000):
                    pass
            return super().write(data)

    sink = Interrupted()
    with pytest.raises(KeyboardInterrupt) as raised:
        search.run_into(*records, outfmt="0", output=sink)
    assert raised.value.bytes_written == MIB
    assert sink.bytes == report[:MIB]
    # The same search runs again.
    again = Sink()
    search.run_into(*records, outfmt="0", output=again)
    assert again.bytes == report


def test_the_types_of_an_output(tmp_path):
    program = tmp_path / "program.py"
    program.write_text(
        """\
import gzip
import io
import sys

from pylosat import FileOutcome, Search, Sequences


class Counter:
    def write(self, data: bytes) -> None: ...


search, records = Search("blastp"), Sequences.from_text("")
with open("a", "wb") as binary, gzip.open("b", "wb") as zipped, open("c", "w") as text:
    first: FileOutcome = search.run_into(records, records, outfmt="6", output=binary)
    search.run_into(records, records, outfmt="6", output=zipped)
    search.run_into(records, records, outfmt="6", output=io.BytesIO())
    search.run_into(records, records, outfmt="6", output=sys.stdout.buffer)
    search.run_into(records, records, outfmt="6", output=Counter())
    search.run_into(records, records, outfmt="6", output=text)
    search.run_into(records, records, outfmt="6", output="name")
"""
    )
    done = subprocess.run(
        [sys.executable, "-m", "mypy", "--strict", program.name],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    errors = [line for line in done.stdout.splitlines() if ": error:" in line]
    assert [int(line.split(":")[-3]) for line in errors] == [19, 20], done.stdout + done.stderr
