"""`Search.open_session`: each call of a session gives what the `Search` method of its name gives, and
the session's own rules (one call at a time, a `Batches` that has not ended, `close`)."""

from __future__ import annotations

import _thread
import gc
import io
import pickle
import signal
import sys
import threading
import time
from collections.abc import Callable
from pathlib import Path

import pytest
from conftest import FASTA, fasta
from pylosat import (
    Alignment,
    Batch,
    Batches,
    Database,
    InputError,
    LosatError,
    Pssm,
    Search,
    SearchError,
    Sequences,
    Session,
    makeblastdb,
)

ENGINE_TESTS = FASTA.parent
CLOSED = "the session is closed"
UNENDED = "a Batches of this session has not ended"
NESTED = "from inside one of its own calls"


def engine_file(name: str) -> str:
    return str(ENGINE_TESTS / name)


# (program, two query files, database, options), under LOSAT/tests.
SESSIONS = [
    (
        "blastp",
        ("seqdb/prot.faa", "db_search/tslice_q.faa"),
        "seqdb/db/prot_v5",
        {"evalue": 10.0},
    ),
    (
        "blastn",
        ("seqdb/nucl.fna", "fasta/small_test.fasta"),
        "seqdb/db/nucl_v5",
        {"task": "blastn"},
    ),
]
each_program = pytest.mark.parametrize("case", SESSIONS, ids=lambda case: case[0])


def opened(case) -> tuple[Search, list[Sequences], Database]:
    program, queries, database, options = case
    records = [Sequences.from_fasta(engine_file(query)) for query in queries]
    return Search(program, **options), records, Database(engine_file(database))


@pytest.fixture(scope="module")
def subjects(tmp_path_factory) -> str:
    """A database of 300 proteins."""
    name = str(tmp_path_factory.mktemp("session") / "subjects")
    records = fasta("outfmt0/e2e_many_subject.faa")
    makeblastdb("-in", records, "-dbtype", "prot", "-out", name)
    return name


# The six records of `large`.
RECORDS = (FASTA / "outfmt0" / "e2e_many_query.faa").read_bytes() * 6


@pytest.fixture
def large(subjects, monkeypatch) -> tuple[Search, Sequences, Database]:
    """A search of a query of three query batches against a database."""
    # Two records of about 200 letters reach the size of a batch, which each call reads.
    monkeypatch.setenv("BATCH_SIZE", "400")
    return Search("blastp", evalue=1e-5), Sequences.from_text(RECORDS), Database(subjects)


@pytest.fixture
def small() -> tuple[Search, Sequences, Database]:
    search, queries, database = opened(SESSIONS[0])
    return search, queries[0], database


@each_program
def test_run_is_the_run_of_the_search(case):
    search, queries, database = opened(case)
    with search.open_session(database) as session:
        for query in (*queries, queries[0]):
            for asked in (
                {"outfmt": ["6", "0"]},
                {"outfmt": "5", "subject_rows": True},
                {},
                {"subject_rows": True},
            ):
                expected = search.run(query, database, **asked)
                assert session.run(query, **asked) == expected
        assert len(session.run(queries[0]).hsps) > 0


@each_program
def test_run_to_file_is_that_of_the_search(case, tmp_path):
    search, queries, database = opened(case)
    alone, held = tmp_path / "alone", tmp_path / "held"
    with search.open_session(database) as session:
        for query in queries:
            expected = search.run_to_file(query, database, outfmt="0", path=alone)
            assert session.run_to_file(query, outfmt="0", path=held) == expected
            assert held.read_bytes() == alone.read_bytes() != b""


@each_program
def test_run_into_is_that_of_the_search(case):
    search, queries, database = opened(case)
    with search.open_session(database) as session:
        for query in queries:
            alone, held = io.BytesIO(), io.BytesIO()
            expected = search.run_into(query, database, outfmt="0", output=alone)
            assert session.run_into(query, outfmt="0", output=held) == expected
            assert held.getvalue() == alone.getvalue() != b""


@pytest.mark.parametrize("outfmt", ["6", "0"])
def test_the_output_of_run_into_cannot_use_the_session(outfmt, large):
    """Each call of the output is inside the call, that of the last bytes and the flush too."""
    search, query, database = large
    with search.open_session(database) as session:
        refused = []

        class Output:
            def use(self) -> None:
                for call in (lambda: session.run(query), session.close):
                    with pytest.raises(RuntimeError, match=NESTED):
                        call()
                    refused.append(call)

            def write(self, data: bytes) -> None:
                self.use()

            flush = use

        session.run_into(query, outfmt=outfmt, output=Output())
        assert len(refused) >= 4
        assert session.run(query) == search.run(query, database)


def test_an_output_that_fails_leaves_the_session_open(large):
    search, query, database = large

    class Full:
        def write(self, data: bytes) -> None:
            raise OSError("full")

    with search.open_session(database) as session:
        with pytest.raises(OSError, match="full") as caught:
            session.run_into(query, outfmt="0", output=Full())
        assert caught.value.bytes_written == 0
        with pytest.raises(TypeError, match="binary mode"):
            session.run_into(query, outfmt="0", output=io.StringIO())
        assert session.run(query) == search.run(query, database)
    with pytest.raises(ValueError, match=CLOSED):
        session.run_into(query, outfmt="0", output=io.BytesIO())


@each_program
def test_the_batches_are_those_of_the_search(case):
    search, queries, database = opened(case)
    with search.open_session(database) as session:
        for query in queries:
            expected, batches = search.batches(query, database), session.batches(query)
            assert batches.query_count == expected.query_count
            assert list(batches) == list(expected)


def test_the_batches_of_a_large_query_are_the_whole_call(large):
    search, query, database = large
    whole = search.run(query, database)
    with search.open_session(database) as session:
        found = list(session.batches(query))
        assert len(found) == 3
        assert [hsp for batch in found for hsp in batch.hsps] == list(whole.hsps)
        assert session.run(query) == whole


def test_a_query_without_hits(small):
    search, query, database = small
    nothing = Sequences.from_text(">nothing\n" + "W" * 30 + "\n")
    with search.open_session(database) as session:
        for asked in ("7", "0", ()):
            outcome = session.run(nothing, outfmt=asked)
            assert outcome == search.run(nothing, database, outfmt=asked)
            assert len(outcome.hsps) == 0
        assert len(session.run(query).hsps) > 0


def test_a_pssm_query_and_a_pattern():
    # The query kinds that are not FASTA records: a PSSM file, and psiblast's PHI-BLAST pattern.
    pssm = Pssm.from_file(engine_file("db_search/of1/tnq1.pssm"))
    tblastn, nucleotides = Search("tblastn"), Database(engine_file("db_search/tslice"))
    with tblastn.open_session(nucleotides) as session:
        for _ in range(2):
            expected = tblastn.run(pssm, nucleotides, outfmt="6")
            assert session.run(pssm, outfmt="6") == expected
    psiblast, proteins = Search("psiblast"), Database(engine_file("db_search/paja"))
    query = Sequences.from_fasta(engine_file("fasta/psiblast/tk.faa"))
    pattern = engine_file("fixtures/phi/ploop.pat")
    with psiblast.open_session(proteins) as session:
        expected = psiblast.run(query, proteins, outfmt="6", phi_pattern=pattern)
        assert session.run(query, outfmt="6", phi_pattern=pattern) == expected
        assert expected.hsps[0].occurrence is not None
        # The pattern was that call's.
        assert session.run(query) == psiblast.run(query, proteins)


def test_an_alignment_query():
    # psiblast's `-in_msa`: a session whose options only an alignment takes, and one that searches
    # records too.
    database = Database(engine_file("db_search/paja"))
    alignment = Alignment.from_file(engine_file("fixtures/msa/ps6_b_db_0.aln"))
    query = Sequences.from_fasta(engine_file("fasta/psiblast/tk.faa"))
    master = Search("psiblast", msa_master_idx=2)
    with master.open_session(database) as session:
        for outfmt in ("6", "0"):
            expected = master.run(alignment, database, outfmt=outfmt)
            assert session.run(alignment, outfmt=outfmt) == expected
            assert len(expected.hsps) > 0
        assert list(session.batches(alignment)) == list(master.batches(alignment, database))
    plain = Search("psiblast")
    with plain.open_session(database) as session:
        for asked in (query, alignment, query):
            assert session.run(asked, outfmt="6") == plain.run(asked, database, outfmt="6")


def failure(call: Callable[..., object], *inputs: object, **asked: object) -> tuple[object, ...]:
    with pytest.raises(LosatError) as raised:
        call(*inputs, **asked)
    error = raised.value
    written = error.diagnostics_bytes, error.output_bytes, error.reports, error.query_messages
    return type(error), error.message_bytes, error.exit_status, *written


def test_a_failing_call_leaves_the_session_open(small, tmp_path):
    search, query, database = small
    missing = Sequences.from_fasta(tmp_path / "missing.faa")
    good = search.run(query, database, outfmt="6")
    with search.open_session(database) as session:
        for asked in ({}, {"outfmt": ["6", "0"]}):
            expected = failure(search.run, missing, database, **asked)
            assert expected[0] is InputError
            assert failure(session.run, missing, **asked) == expected
            assert session.run(query, outfmt="6") == good
        # A format that the engine refuses, after the inputs are read.
        expected = failure(search.run, query, database, outfmt="99")
        assert failure(session.run, query, outfmt="99") == expected
        assert session.run(query, outfmt="6") == good
        assert failure(session.batches, missing) == failure(search.batches, missing, database)
        assert session.run(query, outfmt="6") == good
        nowhere = tmp_path / "no_such_folder" / "out"
        expected = failure(search.run_to_file, query, database, outfmt="6", path=nowhere)
        assert failure(session.run_to_file, query, outfmt="6", path=nowhere) == expected
        assert session.run(query, outfmt="6") == good


def test_a_batch_that_fails_frees_the_session(large):
    # A last record that the reader refuses fails the batch that reads it (`test_command_line.py`).
    search, query, database = large
    good = search.run(query, database)
    bad = Sequences.from_text(RECORDS + b">bad\nACGTAC%%%%\n")

    def steps(batches: Batches) -> tuple[list[Batch], tuple[object, ...]]:
        found: list[Batch] = []
        # `extend` keeps the batches that came before the error.
        return found, failure(found.extend, batches)

    with search.open_session(database) as session:
        batches = session.batches(bad)
        found, error = steps(batches)
        assert (found, error) == steps(search.batches(bad, database))
        assert found and error[0] is SearchError
        # `batches` is alive, but it has ended.
        assert session.run(query) == good
        with pytest.raises(StopIteration):
            next(batches)
        assert failure(session.run, bad) == failure(search.run, bad, database)
        assert session.run(query) == good


def test_an_open_that_fails_raises_what_run_raises(small, tmp_path):
    search, query, _ = small
    missing = Database(tmp_path / "none")
    expected = failure(search.run, query, missing)
    assert expected[0] is SearchError
    assert failure(search.open_session, missing) == expected
    taxids = Search("blastn", taxidlist=str(tmp_path / "no_such_list"))
    database = Database(engine_file("seqdb/db/nucl_v5"))
    nucleotides = Sequences.from_fasta(engine_file("seqdb/nucl.fna"))
    assert failure(taxids.open_session, database) == failure(taxids.run, nucleotides, database)


def test_a_session_opens_a_database_only(small):
    search, query, _ = small
    with pytest.raises(TypeError, match="a session opens a Database"):
        search.open_session(query)
    with pytest.raises(TypeError, match="a session opens a Database"):
        search.open_session("prot_v5")


def test_a_wrong_query_type_is_refused_as_by_the_search(small):
    search, _, database = small
    with search.open_session(database) as session:
        for call in (session.run, session.batches):
            with pytest.raises(TypeError, match="the query is a Sequences"):
                call("query.faa")


@pytest.mark.skipif(sys.platform == "win32", reason="ncbi.ini there")
def test_the_messages_of_the_start_come_once_with_the_opening(small, tmp_path, monkeypatch):
    # A registry file that NCBI cannot read (LOSAT/src/api/session_tests.rs has the same file).
    search, query, database = small
    monkeypatch.chdir(tmp_path)
    Path(".ncbirc").write_bytes(b"\xef")
    alone = search.run(query, database, outfmt="6")
    with search.open_session(database) as session:
        assert session.diagnostics_bytes
        assert session.diagnostics == session.diagnostics_bytes.decode("utf-8", "replace")
        for _ in range(2):
            call = session.run(query, outfmt="6")
            assert session.diagnostics_bytes + call.diagnostics_bytes == alone.diagnostics_bytes
            assert call.reports == alone.reports
    # An opening that fails carries them, as a run's failure does.
    missing = Database(tmp_path / "none")
    expected = failure(search.run, query, missing)
    assert expected[2].startswith(session.diagnostics_bytes)
    assert failure(search.open_session, missing) == expected
    Path(".ncbirc").unlink()
    assert search.open_session(database).diagnostics_bytes == b""


def test_a_dry_run_opens_no_database(small, tmp_path):
    _, query, _ = small
    search, missing = Search.from_argv("blastp", ["-dryrun"]), Database(tmp_path / "none")
    with search.open_session(missing) as session:
        assert session.run(query, outfmt="6") == search.run(query, missing, outfmt="6")
        assert [batch.query_indices for batch in session.batches(query)] == [range(0, 0)]


def refused(session: Session, query: Sequences, path: Path, error: type, message: str) -> None:
    for call in (
        lambda: session.run(query),
        lambda: session.run(query, outfmt="6"),
        lambda: session.run_to_file(query, outfmt="6", path=path),
        lambda: session.batches(query),
    ):
        with pytest.raises(error, match=message):
            call()
    assert not path.exists()


def test_a_closed_session_refuses_each_call(small, tmp_path):
    search, query, database = small
    session = search.open_session(database)
    session.run(query)
    session.close()
    refused(session, query, tmp_path / "out", ValueError, CLOSED)
    # A closed session says so before it reads the query.
    with pytest.raises(ValueError, match=CLOSED):
        session.run(Sequences.from_fasta(tmp_path / "missing.faa"))
    session.close()
    with search.open_session(database) as other:
        assert isinstance(other, Session)
        other.run(query)
    refused(other, query, tmp_path / "out", ValueError, CLOSED)
    with pytest.raises(KeyError), search.open_session(database) as third:
        raise KeyError
    refused(third, query, tmp_path / "out", ValueError, CLOSED)


def test_a_session_is_not_a_value(small):
    search, _, database = small
    with search.open_session(database) as session, pytest.raises(TypeError, match="pickle"):
        pickle.dumps(session)


def test_batches_left_early_then_a_call(large):
    search, query, database = large
    whole = search.run(query, database)
    with search.open_session(database) as session:
        for batch in session.batches(query):
            assert batch.query_indices.start == 0
            break
        assert session.run(query) == whole
        # A `Batches` that no step was taken from.
        session.batches(query)
        assert session.run(query) == whole


def test_a_call_while_a_batches_has_not_ended_is_refused(large, tmp_path):
    search, query, database = large
    with search.open_session(database) as session:
        expected = list(search.batches(query, database))
        whole = search.run(query, database)
        batches = session.batches(query)
        found = [next(batches)]
        refused(session, query, tmp_path / "out", RuntimeError, UNENDED)
        # The refused calls took nothing from the batches.
        found.extend(batches)
        assert found == expected
        # The batches have ended: the session is free while they are alive.
        assert session.run(query) == whole
        with pytest.raises(StopIteration):
            next(batches)
        other = session.batches(query)
        next(other)
        del other
        assert session.run(query) == whole


def test_close_ends_the_batches_of_the_session(large, tmp_path):
    search, query, database = large
    session = search.open_session(database)
    ended = session.batches(query)
    assert len(list(ended)) > 1
    batches = session.batches(query)
    next(batches)
    session.close()
    for _ in range(2):
        with pytest.raises(ValueError, match=CLOSED):
            next(batches)
    with pytest.raises(StopIteration):
        next(ended)
    refused(session, query, tmp_path / "out", ValueError, CLOSED)


def test_a_batches_outlives_the_session_object(large):
    search, query, database = large
    session = search.open_session(database)
    batches = session.batches(query)
    del session
    gc.collect()
    assert len(list(batches)) > 1


def mapped(database: Database) -> bool:
    """Whether this process has a file of the database open or mapped."""
    held = Path("/proc/self/maps").read_text()
    for link in Path("/proc/self/fd").iterdir():
        try:
            held += str(link.readlink())
        except OSError:
            pass
    return str(database.name) in held


@pytest.mark.skipif(not Path("/proc/self/maps").exists(), reason="reads /proc")
def test_the_database_is_open_until_the_session_closes(large):
    search, query, database = large
    search.run(query, database)
    assert not mapped(database)
    session = search.open_session(database)
    assert mapped(database)
    session.run(query)
    assert mapped(database)
    session.close()
    assert not mapped(database)
    session = search.open_session(database)
    batches = session.batches(query)
    next(batches)
    session.close()
    assert not mapped(database)
    # Without `close`: the end of the objects.
    session = search.open_session(database)
    batches = session.batches(query)
    del session
    assert mapped(database)
    del batches
    assert not mapped(database)


def in_threads(*calls: Callable[[], object]) -> list[object]:
    """What the calls return, or the errors that they raise, each in a thread of its own."""
    results: list[object] = [None] * len(calls)

    def run(position: int) -> None:
        try:
            results[position] = calls[position]()
        except Exception as error:
            results[position] = error

    threads = [
        threading.Thread(target=run, args=(position,), daemon=True)
        for position in range(len(calls))
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join(timeout=120)
        assert not thread.is_alive(), "two threads wait for each other"
    return results


def test_two_threads_on_one_session(large):
    # A `run` without reports takes the GIL again between two batches, while the others wait.
    search, query, database = large
    typed = search.run(query, database)
    reported = search.run(query, database, outfmt="6")
    with search.open_session(database) as session:
        calls = [
            lambda: session.run(query),
            lambda: session.run(query, outfmt="6"),
        ] * 3
        assert in_threads(*calls) == [typed, reported] * 3


def test_two_sessions_at_the_same_time(large, small):
    search, query, database = large
    other, records, proteins = small
    expected = search.run(query, database), other.run(records, proteins)
    with search.open_session(database) as one, search.open_session(database) as two:
        with other.open_session(proteins) as three:
            results = in_threads(
                lambda: one.run(query),
                lambda: two.run(query),
                lambda: three.run(records),
            )
            assert results == [expected[0], expected[0], expected[1]]
            # A `Batches` of one session does not stop a call of the other.
            batches = one.batches(query)
            next(batches)
            assert two.run(query) == expected[0]


def test_close_waits_for_the_call_of_another_thread(large):
    search, query, database = large
    whole = search.run(query, database)
    session = search.open_session(database)
    begun = threading.Event()

    def call() -> object:
        begun.set()
        return session.run(query)

    def close() -> object:
        begun.wait()
        time.sleep(0.02)
        return session.close()

    result, closed = in_threads(call, close)
    # The call had its turn before `close`, or came after it.
    assert closed is None
    assert result == whole or (isinstance(result, ValueError) and CLOSED in str(result))
    with pytest.raises(ValueError, match=CLOSED):
        session.run(query)


def test_threads_that_step_and_close_one_batches(large):
    search, query, database = large
    expected = {batch.query_indices.start for batch in search.batches(query, database)}
    for _ in range(5):
        session = search.open_session(database)
        batches = session.batches(query)

        def steps() -> set[int]:
            return {batch.query_indices.start for batch in batches}

        found = in_threads(steps, steps)
        assert set.union(*found) == expected
        batches = session.batches(query)
        *stepped, closed = in_threads(steps, steps, session.close)
        assert closed is None
        for result in stepped:
            assert isinstance(result, set) or CLOSED in str(result)


def test_a_call_from_inside_a_call_is_refused(large):
    # A signal handler runs between two batches of a `run` without reports, in the thread of the
    # call: a call of its own must not wait for the one that it interrupts.
    search, query, database = large
    whole = search.run(query, database)
    session = search.open_session(database)
    refusals: list[str] = []
    entered = False

    def handler(*_: object) -> None:
        nonlocal entered
        if entered or refusals:
            return
        entered = True
        try:
            # Outside a call the session gives the batches, which drop at once.
            session.batches(query)
        except RuntimeError as error:
            refusals.append(str(error))
            with pytest.raises(RuntimeError, match=NESTED):
                session.close()
        entered = False

    def interrupt() -> None:
        while not done.wait(0.005):
            _thread.interrupt_main()

    done = threading.Event()
    thread = threading.Thread(target=interrupt, daemon=True)
    before = signal.signal(signal.SIGINT, handler)
    try:
        thread.start()
        for _ in range(100):
            assert session.run(query) == whole
            if refusals:
                break
    finally:
        done.set()
        thread.join()
        signal.signal(signal.SIGINT, before)
    assert refusals and NESTED in refusals[0]
    assert session.run(query) == whole
    session.close()


def test_ctrl_c_leaves_the_session_open(large):
    search, query, database = large
    whole = search.run(query, database)
    with search.open_session(database) as session:
        started = time.monotonic()
        session.run(query)
        timer = threading.Timer((time.monotonic() - started) / 10, _thread.interrupt_main)
        timer.start()
        with pytest.raises(KeyboardInterrupt):
            session.run(query)
        timer.join()
        assert session.run(query) == whole
