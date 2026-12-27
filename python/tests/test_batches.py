from __future__ import annotations

import _thread
import itertools
import os
import signal
import sys
import threading
import time

import pytest
from conftest import CASES, FASTA, fasta
from pylosat import Batch, LosatError, Search, Sequences


def inputs(pair: tuple[str, str]) -> tuple[Sequences, Sequences]:
    return Sequences.from_fasta(pair[0]), Sequences.from_fasta(pair[1])


@pytest.mark.parametrize("case", CASES, ids=[case[0] for case in CASES])
def test_the_batches_one_after_the_other_are_the_whole_search(case):
    program, query, subject, options, _ = case
    search = Search(program, **options)
    records = Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject))
    whole = search.run(*records, outfmt="6")
    batches = search.batches(*records)
    found = list(batches)
    hsps = [hsp for batch in found for hsp in batch.hsps]
    assert hsps == list(whole.hsps)
    assert [stats for batch in found for stats in batch.query_stats] == whole.query_stats
    assert "".join(batch.diagnostics for batch in found) == whole.diagnostics
    assert found[-1].query_indices.stop == batches.query_count == len(whole.query_stats)


def test_a_query_file_of_several_batches(many_batches):
    search = Search("blastp", evalue=1e-5)
    records = inputs(many_batches)
    batches = search.batches(*records)
    found = list(batches)
    assert len(found) > 1
    position = 0
    for batch in found:
        assert batch.query_indices.start == position
        assert len(batch.query_stats) == len(batch.query_indices)
        assert [query.q_idx for query in batch.queries()] == list(batch.query_indices)
        position = batch.query_indices.stop
    assert position == batches.query_count
    hsps = [hsp for batch in found for hsp in batch.hsps]
    assert hsps == list(search.run(*records).hsps)
    assert [hsp.index for hsp in hsps] == list(range(len(hsps)))


def test_a_caller_stops_by_leaving_the_loop(many_batches):
    batches = Search("blastp").batches(*inputs(many_batches))
    first = next(batches)
    assert isinstance(first, Batch)
    assert first.query_indices.stop < batches.query_count
    del batches


@pytest.mark.skipif(sys.platform != "linux", reason="forks this process")
@pytest.mark.filterwarnings("ignore:.*fork:DeprecationWarning")
def test_a_forked_process_does_not_go_on_with_the_batches(many_batches):
    batches = Search("blastp", num_threads=2).batches(*inputs(many_batches))
    first = next(batches)
    child = os.fork()
    if child == 0:
        # The search's threads are the parent's: the step fails instead of waiting for them, and
        # the copy goes without them.
        status = 1
        try:
            next(batches)
        except LosatError as error:
            status = 0 if "this process was forked" in str(error) else 2
            del batches
        finally:
            os._exit(status)
    ended, status = 0, 0
    deadline = time.monotonic() + 60
    while not ended and time.monotonic() < deadline:
        ended, status = os.waitpid(child, os.WNOHANG)
        time.sleep(0.01)
    if not ended:
        os.kill(child, signal.SIGKILL)
        os.waitpid(child, 0)
    assert ended, "the forked process waits"
    assert os.waitstatus_to_exitcode(status) == 0
    # The parent goes on.
    assert next(batches).query_indices.start == first.query_indices.stop


def test_a_batch_that_fails_ends_the_search():
    from pylosat import SearchError

    search = Search("blastp")
    # Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
    batches = search.batches(Sequences.from_text(">q\nMKTAYIAKQR\n"), Sequences.from_text(""))
    with pytest.raises(SearchError):
        next(batches)
    with pytest.raises(StopIteration):
        next(batches)


def test_a_weak_id_family_of_subjects_is_refused_by_each_search_of_another_format():
    from pylosat import SearchError

    # Two subject records of one accession with and without a version under -parse_deflines
    # (`gb|LOCUSV.1|`, `gb|LOCUSV.2|`, `gb|LOCUSV|`): the binding reads them as the command line's
    # reader of a run that writes the archive (outfmt 11) does, and a search of another format,
    # the batches' too, refuses them with the message of the command line's reader of that format
    # (line DBID).
    x7s7 = FASTA.parent / "db_search" / "x7s7"
    search = Search("blastp", parse_deflines=True)
    records = Sequences.from_fasta(x7s7 / "q.fa"), Sequences.from_fasta(x7s7 / "s_v3.fa")
    refusal = (
        "two subject records have the accession of gb|LOCUSV| with and without a version under "
        "-parse_deflines (NCBI BLAST+ shows them as one sequence); this is not supported by "
        "LOSAT's BLASTP"
    )
    with pytest.raises(SearchError) as reported:
        search.run(*records, outfmt="6")
    with pytest.raises(SearchError) as typed:
        search.run(*records)
    with pytest.raises(SearchError) as batches:
        search.batches(*records)
    assert [str(error.value) for error in (reported, typed, batches)] == [refusal] * 3
    assert search.run(*records, outfmt="11").reports[0].bytes


def test_ctrl_c_stops_between_two_batches(many_batches):
    batches = Search("blastp").batches(*inputs(many_batches))
    seen = 0
    with pytest.raises(KeyboardInterrupt) as raised:
        for _ in batches:
            seen += 1
            _thread.interrupt_main()
            # The next line runs or not: the interrupt comes at the latest with the next batch.
    assert seen == 1
    # A signal carries nothing; the batch before holds its diagnostics.
    assert not hasattr(raised.value, "diagnostics_bytes")


def test_ctrl_c_stops_a_search_without_reports(many_batches):
    search = Search("blastp")
    records = inputs(many_batches)
    started = time.monotonic()
    search.run(*records)
    whole = time.monotonic() - started
    timer = threading.Timer(whole / 10, _thread.interrupt_main)
    timer.start()
    started = time.monotonic()
    with pytest.raises(KeyboardInterrupt):
        search.run(*records)
    assert time.monotonic() - started < whole * 0.8
    timer.join()


def test_python_runs_during_a_search(many_batches):
    counter = itertools.count()
    done = threading.Event()

    def count() -> None:
        while not done.is_set():
            next(counter)
            time.sleep(0.001)

    thread = threading.Thread(target=count)
    thread.start()
    Search("blastp").run(*inputs(many_batches), outfmt="6")
    done.set()
    thread.join()
    assert next(counter) > 10


def test_two_threads_search_at_once(many_batches):
    search = Search("blastp", evalue=1e-5, num_threads=2)
    records = inputs(many_batches)
    results: list[object] = [None, None]

    def run(position: int) -> None:
        results[position] = search.run(*records, outfmt="6")

    threads = [threading.Thread(target=run, args=(position,)) for position in range(2)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert results[0] == results[1]
