from __future__ import annotations

import functools
import itertools
import multiprocessing
import operator
import pickle
from concurrent.futures import ProcessPoolExecutor

import pylosat
import pytest
from conftest import CASES, FASTA, fasta
from pylosat import Database, Hsp, HspTable, Outcome, Search, SearchError, Sequences, TableRow

DEFAULT_REPORT = (
    "qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore"
)


def outcome_of(case, outfmt=()) -> Outcome:
    program, query, subject, options, _ = case
    return Search(program, **options).run(
        Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject)), outfmt=outfmt
    )


@pytest.fixture(scope="module")
def blastp() -> Outcome:
    return outcome_of(CASES[1], outfmt=("6", "0"))


def test_the_columns_start_with_the_default_report(blastp):
    columns = blastp.hsps.columns
    assert columns[:12] == DEFAULT_REPORT.split()
    assert "evalue" in columns and "e_value" not in columns


def test_a_table_is_a_sequence_of_hsps(blastp):
    hsps = blastp.hsps
    assert len(hsps) > 3
    assert isinstance(hsps[0], Hsp)
    assert hsps[-1] == hsps[len(hsps) - 1]
    assert [hsp.index for hsp in hsps] == list(range(len(hsps)))
    assert next(reversed(hsps)) == hsps[-1]
    assert hsps[1:3][0] == hsps[1]
    assert len(hsps[1:3]) == 2
    assert len(hsps[5:5]) == 0
    with pytest.raises(IndexError):
        hsps[len(hsps)]
    with pytest.raises(ValueError, match="step 1"):
        hsps[::2]
    assert repr(hsps).startswith("<HspTable:")
    assert "query_id" in repr(hsps[0])


def test_the_views_hold_each_hsp_once_in_the_order_of_the_hit_list(blastp):
    seen = []
    for query in blastp.queries():
        assert query == blastp.query(query.q_idx)
        assert all(hsp.q_idx == query.q_idx for hsp in query.hsps)
        for subject in query.subjects():
            assert subject == query.subject(subject.s_idx)
            assert all(hsp.s_idx == subject.s_idx for hsp in subject.hsps)
            seen.extend(hsp.index for hsp in subject.hsps)
    assert seen == list(range(len(blastp.hsps)))
    assert blastp.queries()[0].subject(10**6) is None


def test_each_query_has_its_statistics(blastp):
    assert len(blastp.query_stats) == len(blastp.queries())
    stats = blastp.query_stats[0]
    assert stats.eff_space > 0
    assert stats.lambda_ > 0 and stats.kappa > 0 and stats.entropy > 0


def test_the_ranges_hold_the_letters_of_the_rows():
    case = CASES[0]
    records = Sequences.from_fasta(fasta(case[1]))
    outcome = Search("blastn", task="megablast").run(records, records)
    text = open(fasta(case[1])).read().split("\n", 1)[1].replace("\n", "")
    hsp = outcome.hsps[0]
    assert text[hsp.query_range].upper() == hsp.query_aligned.replace("-", "").upper()


def test_a_span_is_the_row_of_the_hsp(blastp):
    report = blastp.reports[0]
    rows = report.bytes.decode().splitlines()
    for hsp, row in zip(blastp.hsps, rows):
        assert report.bytes[report.spans[hsp.index]].decode().rstrip("\n") == row
        assert row.startswith(f"{hsp.query_id}\t{hsp.subject_id}\t")
    pairwise = blastp.reports[1]
    span = pairwise.spans[0]
    assert b"Score =" in pairwise.bytes[span]
    assert b"Length=" in pairwise.bytes[pairwise.subject_headings[0]]


def test_the_frames_exist_where_the_program_translates():
    blastp_row = outcome_of(CASES[1]).hsps[0]
    assert (blastp_row.query_frame, blastp_row.subject_frame) == (None, None)
    assert (blastp_row.query_strand, blastp_row.subject_strand) == (None, None)
    tblastx_row = outcome_of(CASES[4]).hsps[0]
    assert tblastx_row.query_frame is not None and tblastx_row.subject_frame is not None
    assert tblastx_row.sum_n is not None
    assert outcome_of(CASES[0]).hsps[0].subject_strand in ("plus", "minus")


@pytest.mark.parametrize("case", CASES, ids=[case[0] for case in CASES])
def test_results_survive_pickle(case):
    outcome = outcome_of(case, outfmt="0")
    assert pickle.loads(pickle.dumps(outcome)) == outcome
    assert pickle.loads(pickle.dumps(outcome.query(0))) == outcome.query(0)
    hsp = outcome.hsps[-1]
    assert pickle.loads(pickle.dumps(hsp)) == hsp
    part = outcome.hsps[1:3]
    assert pickle.loads(pickle.dumps(part)) == part


def test_an_id_that_is_not_utf8_is_text_with_replacement_characters():
    # Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
    letters = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"
    # Latin-1's `é` (0xE9), a truncated `€` (E2 82) and a lone 0xFF; `é` in UTF-8.
    query = b">q\xe9\xe2\x82 a title\n" + letters + b"\n"
    subject = b">s\xc3\xa9\xff a title\n" + letters + b"\n"
    outcome = Search("blastp").run(Sequences.from_text(query), Sequences.from_text(subject), outfmt="6")
    report = outcome.reports[0]
    assert len(outcome.hsps) > 0
    for hsp in outcome.hsps:
        row = report.bytes[report.spans[hsp.index]]
        query_id, subject_id = row.split(b"\t")[:2]
        assert (query_id, subject_id) == (b"q\xe9\xe2\x82", b"s\xc3\xa9\xff")
        assert hsp.query_id == query_id.decode("utf-8", "replace") == "q\ufffd\ufffd"
        assert hsp.subject_id == subject_id.decode("utf-8", "replace") == "s\u00e9\ufffd"


def test_a_pickled_row_does_not_carry_the_table(blastp):
    assert len(pickle.dumps(blastp.hsps[:1])) < len(pickle.dumps(blastp.hsps)) / 2


def test_a_table_of_no_hits():
    search = Search("blastp", evalue=1e-200)
    empty = search.run(Sequences.from_text(">q\nMKTAYIAKQR\n"), Sequences.from_text(">s\nWWWWWWWWWW\n"))
    assert len(empty.hsps) == 0
    assert list(empty.hsps) == []
    assert pickle.loads(pickle.dumps(empty)) == empty
    assert len(empty.queries()[0].subjects()) == 0


def test_bytes_that_are_no_table_are_refused():
    with pytest.raises(ValueError):
        HspTable(b"not a stream")


def test_a_damaged_stream_is_refused_or_read(blastp):
    """One flipped bit in each byte of a table's stream: `ValueError`, or a table that works.

    Its values are the same or others.
    """
    stream = blastp.hsps[:2].__reduce__()[1][0]
    refused = 0
    for at in range(len(stream)):
        damaged = bytearray(stream)
        damaged[at] ^= 1 << at % 8
        try:
            table = HspTable(bytes(damaged))
        except ValueError:
            refused += 1
        else:
            assert pickle.loads(pickle.dumps(table)) == table
            for hsp in table:
                assert repr(hsp) and isinstance(hsp.query_range, slice)
                assert len([hsp[name] for name in table.columns]) == len(blastp.hsps.columns)
    assert 0 < refused < len(stream)


def search_in_another_process(fasta_text: str) -> Outcome:
    records = Sequences.from_text(fasta_text)
    return Search("blastn").run(records, records)


def test_a_process_pool_returns_results():
    text = open(fasta("small_test.fasta")).read()
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(1, mp_context=context) as pool:
        outcome = pool.submit(search_in_another_process, text).result()
    assert outcome == search_in_another_process(text)


def test_arrow_consumers_read_the_table(blastp):
    pyarrow = pytest.importorskip("pyarrow")
    table = pyarrow.table(blastp.hsps)
    assert table.column_names == blastp.hsps.columns
    assert table.num_rows == len(blastp.hsps)
    assert table.column("evalue").to_pylist() == [hsp.e_value for hsp in blastp.hsps]
    assert table.column("bitscore").to_pylist() == [hsp.bit_score for hsp in blastp.hsps]
    assert table.column("qaccver").to_pylist() == [hsp.query_id for hsp in blastp.hsps]
    assert table.column("qframe").null_count == table.num_rows


def test_arrow_consumers_read_the_rows_of_a_part_alone(blastp):
    # A slice, a query's table and a subject's share the search's columns; Arrow takes out the
    # part's rows alone.
    pyarrow = pytest.importorskip("pyarrow")
    query = blastp.queries()[-1]
    for part in (blastp.hsps[1:3], query.hsps, query.subjects()[-1].hsps):
        table = pyarrow.table(part)
        assert table.num_rows == len(part) > 0
        assert table.column("index").to_pylist() == [hsp.index for hsp in part]
    assert pyarrow.table(blastp.hsps[2:2]).num_rows == 0


def test_polars_reads_the_table(blastp):
    polars = pytest.importorskip("polars")
    frame = polars.DataFrame(blastp.hsps)
    assert frame.columns == blastp.hsps.columns
    assert frame["pident"].to_list() == [hsp.percent_identity for hsp in blastp.hsps]


def test_pandas_reads_the_table(blastp):
    pandas = pytest.importorskip("pandas", minversion="3.1")
    frame = pandas.DataFrame.from_arrow(blastp.hsps)
    assert list(frame.columns) == blastp.hsps.columns
    assert list(frame["length"]) == [hsp.length for hsp in blastp.hsps]


# The fields of `Hsp` and the columns that hold them.
FIELDS = {
    "query_id": "qaccver",
    "subject_id": "saccver",
    "percent_identity": "pident",
    "length": "length",
    "mismatch": "mismatch",
    "gap_open": "gapopen",
    "q_start": "qstart",
    "q_end": "qend",
    "s_start": "sstart",
    "s_end": "send",
    "e_value": "evalue",
    "bit_score": "bitscore",
    "raw_score": "score",
    "num_ident": "nident",
    "num_positives": "positive",
    "gaps": "gaps",
    "query_length": "qlen",
    "subject_length": "slen",
    "query_frame": "qframe",
    "subject_frame": "sframe",
    "subject_strand": "sstrand",
    "query_aligned": "qseq",
    "subject_aligned": "sseq",
    "query_strand": "query_strand",
    "sum_n": "sum_n",
    "comp_adjust_method": "comp_adjust_method",
    "index": "index",
    "q_idx": "q_idx",
    "s_idx": "s_idx",
    "rank": "rank",
    "round": "round",
    "occurrence": "occurrence",
}


@pytest.mark.parametrize("case", CASES, ids=[case[0] for case in CASES])
def test_each_field_of_an_hsp_reads_its_column(case):
    pyarrow = pytest.importorskip("pyarrow")
    hsps = outcome_of(case).hsps
    assert sorted(FIELDS.values()) == sorted(hsps.columns)
    rows = pyarrow.table(hsps).to_pylist()
    assert len(rows) > 0
    for hsp, row in zip(hsps, rows):
        for name, column in FIELDS.items():
            assert getattr(hsp, name) == row[column], name


def test_the_versions():
    assert pylosat.ENGINE_VERSION.count(".") == 2
    # pylosat is published under LOSAT's version number: `pip install pylosat==X` is LOSAT X.
    assert pylosat.__version__ == pylosat.ENGINE_VERSION


ENGINE_TESTS = FASTA.parent


def engine_file(name: str) -> str:
    return str(ENGINE_TESTS / name)


def titles(path: str) -> list[str]:
    """The first word of the title of each record of a FASTA file."""
    with open(path) as file:
        return [line[1:].split()[0] for line in file if line.startswith(">")]


def description_tables(report: str) -> list[list[tuple[str, ...]]]:
    """The rows of the `-sorthits` description tables of an outfmt 0 report, by query: the first
    word of the title, Max Score, Total Score, Query Cover, E value and Per. Ident."""
    queries: list[list[tuple[str, ...]]] = []
    lines = iter(report.splitlines())
    table = False
    for line in lines:
        if line.startswith("Query= "):
            queries.append([])
        elif line.startswith("Sequences producing significant alignments:"):
            assert line.rstrip().endswith("Ident"), line
            assert next(lines) == ""
            table = True
        elif table and not line:
            table = False
        elif table:
            words = line.split()
            # The last two words that end with `%` are Query Cover and Per. Ident; a title may
            # hold such words before them.
            cover = [at for at, word in enumerate(words) if word.endswith("%")][-2]
            queries[-1].append((words[0], *words[cover - 2 : cover + 2], words[-1]))
    return queries


def table_text(row: TableRow) -> tuple[str, ...]:
    """What the `-sorthits` table writes for `row`: the engine's text of each value, and Per.
    Ident as the table rounds it (the identity plus one half, cut to a whole number, 99 above
    100; `TableRowText.percent_identity` is the Web table's two decimals)."""
    text = row.text()
    identity = int(0.5 + row.percent_identity)
    identity = 99 if identity > 100 else identity
    return (text.max_score, text.total_score, text.query_cover, text.e_value, f"{identity}%")


def subject_rows(queries: list[pylosat.QueryHits]) -> list[tuple[int, int, int, TableRow | None]]:
    return [
        (query.q_idx, subject.s_idx, subject.round, subject.row)
        for query in queries
        for subject in query.subjects()
    ]


# The inputs of the `-sorthits` rows `t1.*` of LOSAT/tests/outfmt0_manifest.tsv, whose tables
# LOSAT Web's values of each subject are held to (their `-num_alignments` left out, which cuts the
# hit list of the other formats): (program, query, subject, options as words).
TABLES = [
    (
        "blastn",
        "fasta/outfmt0/multi_query.fasta",
        "fasta/outfmt0/t1_bn_s.fna",
        ["-word_size", "7", "-evalue", "1000"],
    ),
    ("blastp", "fasta/outfmt0/sc4a_q.faa", "fasta/outfmt0/t1_bp_s.faa", []),
    ("blastx", "db_search/bslice_q.fna", "fasta/outfmt0/t1_bx_s.faa", []),
    ("tblastn", "fasta/outfmt0/t1_tn_q.faa", "fasta/outfmt0/t1_tn_s.fna", []),
    ("tblastx", "fasta/outfmt0/multi_query.fasta", "fasta/outfmt0/t1_bn_s.fna", ["-evalue", "10"]),
]


@pytest.mark.parametrize("case", TABLES, ids=[case[0] for case in TABLES])
def test_the_rows_of_the_subjects_are_those_of_the_description_table(case, command_line):
    # Each subject's values, as the engine writes them, are those of its row in the table that
    # `-outfmt 0 -sorthits 0` of the command line writes for the same search (the order of the
    # rows aside); with reports, without and batch by batch alike.
    program, query, subject, words = case
    query, subject = engine_file(query), engine_file(subject)
    report, _ = command_line(program, query, subject, [*words, "-outfmt", "0", "-sorthits", "0"])
    tables = description_tables(report.decode())
    names = titles(subject)
    search = Search.from_argv(program, words)
    records = Sequences.from_fasta(query), Sequences.from_fasta(subject)
    outcome = search.run(*records, outfmt="6", subject_rows=True)
    rows = subject_rows(outcome.queries())
    assert subject_rows(search.run(*records, subject_rows=True).queries()) == rows
    batches = search.batches(*records, subject_rows=True)
    assert [row for batch in batches for row in subject_rows(batch.queries())] == rows
    assert len(tables) == len(outcome.queries())
    for hits, table in zip(outcome.queries(), tables, strict=True):
        subjects = hits.subjects()
        assert all(subject.row is not None for subject in subjects)
        ours = sorted((names[subject.s_idx], *table_text(subject.row)) for subject in subjects)
        assert ours == sorted(table), hits.q_idx
    assert any(tables)
    assert pickle.loads(pickle.dumps(outcome)) == outcome


def test_a_search_not_asked_for_the_rows_has_none(blastp):
    assert all(row is None for *_, row in subject_rows(blastp.queries()))
    typed = outcome_of(CASES[1])
    assert all(row is None for *_, row in subject_rows(typed.queries()))
    assert typed.queries()[0].subjects()


def test_a_table_row_is_a_value():
    # Equal values make equal rows that hash alike; pickle keeps a row and its text, and neither
    # can be changed.
    values = (52.4, 100.8, 87, 3e-20, 91.25)
    row = TableRow(*values)
    assert row == TableRow(*values) and hash(row) == hash(TableRow(*values))
    assert row != TableRow(52.4, 100.8, 88, 3e-20, 91.25)
    assert row != values
    fields = (row.max_score, row.total_score, row.query_cover, row.e_value, row.percent_identity)
    assert fields == values
    assert repr(row) == (
        "TableRow(max_score=52.4, total_score=100.8, query_cover=87, e_value=3e-20, "
        "percent_identity=91.25)"
    )
    assert pickle.loads(pickle.dumps(row)) == row
    with pytest.raises(AttributeError):
        row.query_cover = 90
    # The row under a query without letters has no cover.
    bare = TableRow(52.4, 100.8, None, 3e-20, 0.0)
    assert bare.query_cover is None and bare.text().query_cover == "N/A"
    assert bare == TableRow(52.4, 100.8, None, 3e-20, 0.0) and bare != row
    assert hash(bare) == hash(TableRow(52.4, 100.8, None, 3e-20, 0.0))
    assert "query_cover=None, " in repr(bare)
    assert pickle.loads(pickle.dumps(bare)) == bare
    text = row.text()
    assert (text.query_cover, text.percent_identity) == ("87%", "91.25%")
    same = pylosat.TableRowText(
        text.max_score, text.total_score, text.query_cover, text.e_value, text.percent_identity
    )
    assert text == same and hash(text) == hash(same)
    assert repr(text).startswith("TableRowText(max_score='")
    assert pickle.loads(pickle.dumps(text)) == text
    with pytest.raises(AttributeError):
        text.query_cover = "90%"


def test_the_rows_of_the_subjects_survive_pickle():
    # A table of a search asked for the rows keeps those of its subjects through pickle, in its
    # results and alone; a part keeps the rows of the subjects whose first HSP it holds. A table
    # of a search not asked pickles its HSPs alone.
    program, query, subject, options, _ = CASES[1]
    search = Search(program, **options)
    records = Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject))
    outcome = search.run(*records, subject_rows=True)
    rows = subject_rows(outcome.queries())
    assert len(rows) > 1 and all(row is not None for *_, row in rows)
    again = pickle.loads(pickle.dumps(outcome))
    assert again == outcome
    assert subject_rows(again.queries()) == rows
    hits = outcome.query(0)
    assert subject_rows([pickle.loads(pickle.dumps(hits))]) == subject_rows([hits])
    subjects = hits.subjects()
    assert len(hits.hsps.__reduce__()[1][1]) == len(subjects)
    for found in subjects:
        assert pickle.loads(pickle.dumps(found)) == found
        assert pickle.loads(pickle.dumps(found.hsps)) == found.hsps
        assert len(found.hsps.__reduce__()[1][1]) == 1
    part = outcome.hsps[1:3]
    assert pickle.loads(pickle.dumps(part)) == part
    [batch, *_] = search.batches(*records, subject_rows=True)
    batch_rows = subject_rows(batch.queries())
    assert subject_rows(pickle.loads(pickle.dumps(batch)).queries()) == batch_rows
    plain = search.run(*records)
    assert len(plain.hsps.__reduce__()[1]) == 1
    assert plain.hsps != outcome.hsps
    assert subject_rows(pickle.loads(pickle.dumps(plain)).queries()) == [
        (*key, None) for *key, _ in rows
    ]


def test_the_rows_of_several_batches_are_those_of_the_whole_search(many_batches):
    # The queries are one record again and again: each has the same rows, also in a later batch.
    search = Search("blastp", evalue=1e-5)
    records = Sequences.from_fasta(many_batches[0]), Sequences.from_fasta(many_batches[1])
    found = list(search.batches(*records, subject_rows=True))
    assert len(found) > 1
    rows = [row for batch in found for row in subject_rows(batch.queries())]
    assert subject_rows(search.run(*records, subject_rows=True).queries()) == rows
    assert subject_rows(search.run(*records, outfmt="6", subject_rows=True).queries()) == rows
    by_query: dict[int, list[tuple[int, int, TableRow | None]]] = {}
    for q_idx, s_idx, round, row in rows:
        assert row is not None
        by_query.setdefault(q_idx, []).append((s_idx, round, row))
    assert len(by_query) == found[-1].query_indices.stop
    assert all(values == by_query[0] for values in by_query.values())


def test_a_subject_without_a_row_in_the_table_has_none():
    # NCBI's table has no row for BLASTX's ungapped HSP of no length (its read of the HSP
    # throws); the subject keeps its HSPs.
    words = ["-ungapped", "-window_size", "0", "-comp_based_stats", "0", "-seg", "no"]
    words += ["-word_size", "5", "-threshold", "2", "-evalue", "1e5"]
    outcome = Search.from_argv("blastx", words).run(
        Sequences.from_fasta(fasta("outfmt0/x2g_f0616_q.fna")),
        Database(engine_file("db_search/x2g_f0616")),
        outfmt="6",
        subject_rows=True,
    )
    [subject] = outcome.queries()[0].subjects()
    assert len(subject.hsps) > 0
    assert subject.row is None


def test_database_sequences_joined_but_not_copies_have_the_values_of_their_row():
    # gb|AF000040.1| and gb|AF000040| of njoined follow each other in the query's hits and have
    # Seq-align ids that NCBI BLAST+ takes for one sequence, which its table shows in one row: both
    # have that row's values, those of NCBI BLAST+ 2.17.0 (joined.blastn of
    # tests/fixtures/db_search/joined_rows.ncbi.txt). Outfmt 0 itself, which writes the names and
    # the letters of the two, is refused (tests/db_search_manifest: db.id.blastn.joined.*).
    search = Search("blastn")
    records = (
        Sequences.from_fasta(engine_file("seqid/fasta/qnucl.fa")),
        Database(engine_file("db_search/ids/njoined")),
    )
    reported = search.run(*records, outfmt="6", subject_rows=True)
    rows = subject_rows(reported.queries())
    assert [(q_idx, s_idx) for q_idx, s_idx, *_ in rows] == [(0, 1), (0, 0)]
    for *_, row in rows:
        text = row.text()
        assert (text.max_score, text.total_score) == ("608", "1217")
        assert (text.query_cover, text.e_value) == ("88%", "3e-178")
        assert round(row.percent_identity) == 93
    assert reported.reports[0].bytes == search.run(*records, outfmt="6").reports[0].bytes
    assert subject_rows(search.run(*records, subject_rows=True).queries()) == rows
    batches = search.batches(*records, subject_rows=True)
    assert [row for batch in batches for row in subject_rows(batch.queries())] == rows
    for asked in (False, True):
        with pytest.raises(SearchError) as refusal:
            search.run(*records, outfmt="0", subject_rows=asked)
        assert "have Seq-align ids that NCBI BLAST+ takes for one sequence" in str(refusal.value)


def test_each_round_of_psiblast_has_the_rows_of_its_hit_list():
    # psiblast's table has no columns: each round's values are those of its HSPs, the highest
    # and the sum of their bit scores.
    outcome = Search("psiblast", num_iterations=3).run(
        Sequences.from_fasta(engine_file("fasta/psiblast/two.faa")),
        Database(engine_file("db_search/paja")),
        subject_rows=True,
    )
    rounds = set()
    for query in outcome.queries():
        for subject in query.subjects():
            bits = [hsp.bit_score for hsp in subject.hsps]
            assert subject.row is not None
            assert subject.row.max_score == functools.reduce(max, bits, 0.0)
            assert subject.row.total_score == functools.reduce(operator.add, bits, 0.0)
            rounds.add(subject.round)
        for view in query.rounds():
            in_round = [hits.row for hits in query.subjects() if hits.round == view.round]
            assert [hits.row for hits in view.subjects()] == in_round
    assert len(rounds) > 1


def test_the_phi_blast_rounds_subjects_have_the_rows_of_their_occurrence():
    # A table per pattern occurrence (two in this query): a subject comes once for each occurrence
    # that found it, with the values of its HSPs. The later rounds search without the pattern
    # (round 2 here, as in test_database.py's test_a_phi_pattern_search_is_the_command_lines).
    query, database = engine_file("fasta/psiblast/tk.faa"), engine_file("db_search/paja")
    outcome = Search("psiblast", num_iterations=3).run(
        Sequences.from_fasta(query),
        Database(database),
        phi_pattern=engine_file("fixtures/phi/ploop.pat"),
        subject_rows=True,
    )
    subjects = outcome.queries()[0].subjects()
    assert {hits.round for hits in subjects} == {1, 2}
    found = []
    for hits in subjects:
        (occurrence,) = {hsp.occurrence for hsp in hits.hsps}
        assert (occurrence is None) == (hits.round > 1)
        found.append((hits.round, occurrence, hits.s_idx))
        bits = [hsp.bit_score for hsp in hits.hsps]
        assert hits.row.max_score == functools.reduce(max, bits, 0.0)
        assert hits.row.total_score == functools.reduce(operator.add, bits, 0.0)
        # The PHI-BLAST round's search counts no identities.
        assert (hits.row.percent_identity == 0.0) == (occurrence is not None)
    assert {occurrence for _, occurrence, _ in found} == {1, 2, None}
    assert len(set(found)) == len(found)


def test_the_phi_blast_subjects_under_a_query_without_letters_have_rows_without_a_cover():
    # NCBI's reports name the hits of the second query by the record without letters before it
    # (`Query= e1 empty`), whose length 0 divides no Query Cover; the queries after have one.
    outcome = Search("psiblast").run(
        Sequences.from_fasta(engine_file("fasta/psiblast/ps8_e1_q3.faa")),
        Database(engine_file("db_search/paja")),
        phi_pattern=engine_file("fixtures/phi/c2c.pat"),
        subject_rows=True,
    )
    first, second, *others = [query.subjects() for query in outcome.queries()]
    assert first and not second and any(others)
    assert all(hits.row.query_cover is None for hits in first)
    assert {hits.row.text().query_cover for hits in first} == {"N/A"}
    assert all(hits.row.query_cover is not None for hits in itertools.chain(*others))
    assert pickle.loads(pickle.dumps(outcome)) == outcome


def test_a_subject_of_two_pattern_occurrences_in_a_row_is_two_entries():
    # Each of the 35 occurrences of the second query finds one subject, the same one: nothing but
    # the occurrence parts their HSPs.
    outcome = Search("psiblast", max_target_seqs=1).run(
        Sequences.from_fasta(engine_file("db_search/aliaskeys/q_hba_long.faa")),
        Database(engine_file("db_search/taxfilter/tfp")),
        phi_pattern=engine_file("fixtures/phi/gkvg.pat"),
        subject_rows=True,
    )
    subjects = outcome.queries()[1].subjects()
    assert [hits.hsps[0].occurrence for hits in subjects] == list(range(1, 36))
    assert len({hits.s_idx for hits in subjects}) == 1
    assert all(hits.row is not None for hits in subjects)
