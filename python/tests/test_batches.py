from __future__ import annotations

import _thread
import itertools
import threading
import time

import pytest
from conftest import CASES, FASTA, fasta
from pylosat import Batch, Search, Sequences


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


def test_a_batch_that_fails_ends_the_search():
    from pylosat import SearchError

    search = Search("blastp")
    # Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
    batches = search.batches(Sequences.from_text(">q\nMKTAYIAKQR\n"), Sequences.from_text(""))
    with pytest.raises(SearchError):
        next(batches)
    with pytest.raises(StopIteration):
        next(batches)


def test_a_weak_id_family_of_subjects_is_read_by_each_search():
    # Two subject records of one accession with and without a version under -parse_deflines
    # (`gb|AAA00001|`, `gb|AAA00001.1|`, `x7s7/v_s1.fa`): every search reads them as NCBI's
    # reader does, the batches' too (line DBID item s7v; dev refused them in a search of a format
    # other than the archive). The table is NCBI BLAST+ 2.17.0's (row db.x7.s7.v.bp.f6).
    x7s7 = FASTA.parent / "db_search" / "x7s7"
    search = Search("blastp", parse_deflines=True, evalue=1e-5)
    records = Sequences.from_fasta(x7s7 / "v_q.fa"), Sequences.from_fasta(x7s7 / "v_s1.fa")
    frozen = FASTA.parent / "fixtures" / "db_search" / "db.x7.s7.v.bp.f6.out"
    table = search.run(*records, outfmt="6 qseqid sseqid slen pident")
    assert table.reports[0].bytes == frozen.read_bytes()
    whole = search.run(*records)
    hsps = [hsp for batch in search.batches(*records) for hsp in batch.hsps]
    assert len(hsps) == 2
    assert hsps == list(whole.hsps)
    assert search.run(*records, outfmt="11").reports[0].bytes


def test_a_weak_pair_with_an_untitled_subject_is_refused_where_a_report_makes_titles():
    from pylosat import SearchError

    # Such a pair of which one record has no title (`gb|AAA00001| part A`, `gb|AAA00001.1|`,
    # `x7s7/v_map_tsp.fa`): tblastn refuses the pairwise report as on the command line (row
    # db.x7.s7.v.tn.map1.reject; the other programs write each hit as the record that was hit,
    # psiblast here); the table and the batches show each record as itself.
    x7s7 = FASTA.parent / "db_search" / "x7s7"
    search = Search("psiblast", parse_deflines=True, evalue=1e-3)
    records = Sequences.from_fasta(x7s7 / "v_map_q.fa"), Sequences.from_fasta(x7s7 / "v_map_s.fa")
    report = search.run(*records, outfmt="0").reports[0].bytes
    for heading in (b">AAA00001 part A", b">AAA00001.1 unnamed protein product"):
        assert heading in report.splitlines()
    search = Search("tblastn", parse_deflines=True, evalue=1e-3)
    names = ("v_map_tq.fa", "v_map_tsp.fa")
    records = tuple(Sequences.from_fasta(x7s7 / name) for name in names)
    with pytest.raises(SearchError) as error:
        search.run(*records, outfmt="0")
    assert str(error.value) == (
        "two subject records have the accession of gb|AAA00001.1| with and without a version "
        "under -parse_deflines, one of them without a title (NCBI BLAST+'s reports make one and "
        "may then show one record in the other's place); this is not supported by LOSAT's TBLASTN"
    )
    table = search.run(*records, outfmt="6")
    assert table.reports[0].bytes
    assert [hsp for batch in search.batches(*records) for hsp in batch.hsps] == list(table.hsps)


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
