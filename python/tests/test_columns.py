"""`columns=`: the table with the columns that the caller names, against the `losat` executable of
the same commit."""

from __future__ import annotations

import pickle

import pytest
from conftest import CASES, FASTA, fasta
from pylosat import (
    ArgumentError,
    Database,
    HspTable,
    Outcome,
    Search,
    SearchError,
    Sequences,
    makeblastdb,
)
from test_database import PROFILE_SEARCHES, profile_database

ENGINE_TESTS = FASTA.parent
IDENTITY = "index q_idx s_idx rank round occurrence".split()
STD = "qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore".split()
# The columns of `-outfmt 6` that a table without `columns=` has, and pylosat's own.
TYPED = [*STD, *"score nident positive gaps qlen slen qframe sframe sstrand qseq sseq".split()]
OWN = "query_strand sum_n comp_adjust_method".split()
# Those that come from a report of the search.
NUMBERS = "qgi sgi staxid qcovhsp qcovs qcovus".split()
TEXTS = (
    "qseqid qacc sseqid sallseqid sallgi sacc sallacc staxids ssciname scomname sblastname "
    "sskingdom sscinames scomnames sblastnames sskingdoms frames btop stitle salltitles"
).split()
# The 50 fields of `-outfmt 6`, not in the table's order.
FIELDS = [*reversed(TEXTS), *TYPED, "ppos", *NUMBERS]

# Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"


def engine_file(name: str) -> str:
    return str(ENGINE_TESTS / name)


def same_as_the_report(name: str, value: object, cell: str) -> bool:
    """Whether a value of the table is what the report writes in `cell`."""
    if name == "evalue":
        wide = value >= 9e-4
        return float(cell) == pytest.approx(value, rel=0.01, abs=0.05 if wide else 1e-179)
    if name == "bitscore":
        return float(cell) == pytest.approx(value, abs=1.0)
    if name in ("pident", "ppos"):
        return cell == f"{value:.{3 if name == 'pident' else 2}f}"
    if name in ("qseq", "sseq"):
        # The records can have masked letters in lower case (blastn), the report has none.
        return cell == value.upper()
    if name in ("qframe", "sframe") and value is None:
        return True
    return cell == ("N/A" if value is None else str(value))


def check(outcome: Outcome, plain: Outcome, stdout: bytes, stderr: bytes) -> list[dict[str, str]]:
    """`outcome`, a search with `FIELDS`, has the rows of the command line and the HSPs of
    `plain`, the search without `columns=`. Gives the report's rows."""
    assert outcome.hsps.columns == [*FIELDS, *IDENTITY]
    rows = [line.split("\t") for line in stdout.decode().split("\n") if line.count("\t") == 49]
    assert len(rows) == len(outcome.hsps) == len(plain.hsps) > 0
    for hsp, typed, row in zip(outcome.hsps, plain.hsps, rows):
        for name, cell in zip(FIELDS, row):
            assert same_as_the_report(name, hsp[name], cell), (name, hsp[name], cell)
        for name in [*TYPED, *IDENTITY]:
            assert hsp[name] == typed[name], name
    assert outcome.diagnostics_bytes == stderr
    assert outcome.query_stats == plain.query_stats
    assert places(outcome) == places(plain)
    return [dict(zip(FIELDS, row)) for row in rows]


def places(outcome: Outcome) -> list[object]:
    """What the views of an outcome hold, by the numbers of the HSPs."""
    numbers = lambda hsps: [hsp.index for hsp in hsps]  # noqa: E731
    return [
        (
            query.q_idx,
            [(hits.s_idx, hits.round, hits.row, numbers(hits.hsps)) for hits in query.subjects()],
            [(view.round, numbers(view.hsps)) for view in query.rounds()],
        )
        for query in outcome.queries()
    ]


@pytest.mark.parametrize("case", CASES, ids=[case[0] for case in CASES])
def test_each_column_is_the_command_lines(case, command_line):
    program, query, subject, options, words = case
    words = [*words, "-outfmt", "6 " + " ".join(FIELDS)]
    written = command_line(program, fasta(query), fasta(subject), words)
    search = Search(program, **options)
    records = Sequences.from_fasta(fasta(query)), Sequences.from_fasta(fasta(subject))
    plain = search.run(*records)
    check(search.run(*records, columns=FIELDS), plain, *written)
    # A column has the same values whatever else is asked for, and `sum_n` is the table's.
    few = search.run(*records, columns=["btop", "sum_n", "frames", "evalue"])
    every = search.run(*records, columns=[*FIELDS, *OWN])
    for name in ("btop", "sum_n", "frames", "evalue"):
        assert [hsp[name] for hsp in few.hsps] == [hsp[name] for hsp in every.hsps]
    for name in OWN:
        assert [hsp[name] for hsp in every.hsps] == [hsp[name] for hsp in plain.hsps]


def test_psiblasts_rounds_have_their_columns(losat):
    query, database = engine_file("fasta/psiblast/two.faa"), engine_file("db_search/paja")
    words = ["-query", query, "-db", database, "-num_iterations", "3"]
    written = losat("psiblast", *words, "-outfmt", "6 " + " ".join(FIELDS))
    search = Search("psiblast", num_iterations=3)
    inputs = Sequences.from_fasta(query), Database(database)
    plain = search.run(*inputs, subject_rows=True)
    outcome = search.run(*inputs, subject_rows=True, columns=FIELDS)
    check(outcome, plain, *written)
    assert max(hsp.round for hsp in outcome.hsps) > 1


@pytest.mark.parametrize(("program", "queries"), PROFILE_SEARCHES)
def test_a_profile_search_has_the_command_lines_columns(program, queries, losat, tmp_path):
    query, database = engine_file(queries), profile_database(tmp_path)
    words = ["-query", query, "-db", database, "-lcase_masking"]
    words += ["-outfmt", "6 " + " ".join(FIELDS)]
    search = Search(program, lcase_masking=True)
    inputs = Sequences.from_fasta(query), Database(database)
    rows = check(search.run(*inputs, columns=FIELDS), search.run(*inputs), *losat(program, *words))
    assert all(row["stitle"] != "N/A" for row in rows)


@pytest.fixture
def taxa(tmp_path, monkeypatch) -> tuple[str, str]:
    """Two queries, and a database with records of several definition lines, taxids with and
    without a name and a sequence without one, beside a taxonomy database."""
    other = PROTEIN.replace("QRQ", "QKQ")
    (tmp_path / "q.faa").write_text(f">q;1 a query\n{PROTEIN}\n>q2\n{other}\n")
    (tmp_path / "p.faa").write_text(
        f">a1 first title\x01a2 second title\x01a3\n{PROTEIN}\n>b1 a mouse\n{other}\n"
        f">c1 no name\n{PROTEIN}K\n>d1 no taxid\n{PROTEIN}KK\n"
    )
    (tmp_path / "map").write_text("a1 9606\na2 10090\na3 999999\nb1 10090\nc1 999999\n")
    words = ["-in", tmp_path / "p.faa", "-dbtype", "prot", "-title", "p", "-parse_seqids"]
    words += ["-taxid_map", tmp_path / "map", "-out", tmp_path / "p"]
    makeblastdb(*map(str, words))
    monkeypatch.setenv("BLASTDB", engine_file("seqdb/taxdb/good"))
    return str(tmp_path / "q.faa"), str(tmp_path / "p")


def test_the_titles_and_the_taxonomy_of_a_database(taxa, losat, monkeypatch, tmp_path):
    words = ["-query", taxa[0], "-db", taxa[1], "-outfmt", "6 " + " ".join(FIELDS)]
    search = Search("blastp")
    inputs = Sequences.from_fasta(taxa[0]), Database(taxa[1])
    plain = search.run(*inputs)
    rows = check(search.run(*inputs, columns=FIELDS), plain, *losat("blastp", *words))
    assert {row["staxid"] for row in rows} > {"9606", "10090"}
    assert any("<>" in row["salltitles"] for row in rows)
    assert any(row["sscinames"].count(";") == 2 for row in rows)
    assert len({row["scomname"] for row in rows}) > 2
    # Without a taxonomy database the names are `N/A`, and the search says so.
    monkeypatch.setenv("BLASTDB", str(tmp_path))
    named = search.run(*inputs, columns=["sscinames"])
    assert {name for hsp in named.hsps for name in hsp["sscinames"].split(";")} == {"N/A"}
    assert "taxdb" in named.diagnostics and "taxdb" not in plain.diagnostics


def test_a_search_of_several_batches(monkeypatch, losat, tmp_path):
    # Two records of about 200 letters reach the size of a batch.
    monkeypatch.setenv("BATCH_SIZE", "400")
    records = (FASTA / "outfmt0" / "e2e_many_query.faa").read_bytes()
    # Batches without hits stand between the others.
    none = b"".join(b">none%d\n%s\n" % (at, b"PGWC" * 60) for at in range(4))
    query, subject = tmp_path / "query.faa", fasta("outfmt0/e2e_many_subject.faa")
    query.write_bytes(records + none + records)
    search = Search("blastp", evalue=1e-5)
    inputs = Sequences.from_fasta(query), Sequences.from_fasta(subject)
    words = ["-query", str(query), "-subject", subject, "-evalue", "1e-5"]
    written = losat("blastp", *words, "-outfmt", "6 " + " ".join(FIELDS))
    check(search.run(*inputs, columns=FIELDS), search.run(*inputs), *written)
    columns = ["qcovs", "stitle", "sseqid", "btop", "evalue"]
    whole = search.run(*inputs, subject_rows=True, columns=columns)
    found = list(search.batches(*inputs, subject_rows=True, columns=columns))
    assert {len(batch.hsps) > 0 for batch in found} == {True, False}
    assert all(batch.hsps.columns == [*columns, *IDENTITY] for batch in found)
    assert [hsp for batch in found for hsp in batch.hsps] == list(whole.hsps)
    assert [hsp.index for hsp in whole.hsps] == list(range(len(whole.hsps)))
    plain = search.run(*inputs, subject_rows=True)
    assert places(whole) == places(plain)
    assert [hsp.e_value for hsp in whole.hsps] == [hsp.e_value for hsp in plain.hsps]
    # The records of a reading, in place of the inputs.
    read = search.read(*inputs)
    assert search.run(read.query, read.subject, subject_rows=True, columns=columns) == whole


def test_a_session_gives_the_columns_of_the_search(taxa):
    search, database = Search("blastp"), Database(taxa[1])
    query = Sequences.from_fasta(taxa[0])
    with search.open_session(database) as session:
        for columns in (["staxid", "stitle", "std"], [], None):
            expected = search.run(query, database, columns=columns)
            assert session.run(query, columns=columns) == expected
            (batch,) = session.batches(query, columns=columns)
            assert batch.hsps == expected.hsps
        with pytest.raises(ArgumentError):
            session.run(query, outfmt="6", columns=["stitle"])
        with pytest.raises(ArgumentError):
            session.batches(query, columns=["e_value"])


@pytest.fixture(scope="module")
def inputs() -> tuple[Sequences, Sequences]:
    return Sequences.from_fasta(fasta(CASES[1][1])), Sequences.from_fasta(fasta(CASES[1][2]))


@pytest.fixture(scope="module")
def plain(inputs) -> Outcome:
    return Search("blastp", evalue=1e-5).run(*inputs)


def schema(hsps: HspTable) -> dict[str, tuple[str, bool]]:
    pyarrow = pytest.importorskip("pyarrow")
    return {field.name: (str(field.type), field.nullable) for field in pyarrow.table(hsps).schema}


def test_without_columns_the_table_is_the_one_of_before(plain):
    text, number, real = "large_string", "int64", "double"
    expected = {
        "qaccver": (text, False),
        "saccver": (text, False),
        "pident": (real, False),
        **dict.fromkeys(STD[3:10], (number, False)),
        "evalue": (real, False),
        "bitscore": (real, False),
        **dict.fromkeys(TYPED[12:18], (number, False)),
        "qframe": (number, True),
        "sframe": (number, True),
        **dict.fromkeys(["sstrand", "qseq", "sseq", "query_strand"], (text, True)),
        "sum_n": (number, True),
        "comp_adjust_method": (number, True),
        **dict.fromkeys(IDENTITY[:5], (number, False)),
        "occurrence": (number, True),
    }
    assert list(schema(plain.hsps).items()) == list(expected.items())
    assert len(expected) == 32


def test_the_names_and_their_order(plain, inputs):
    search = Search("blastp", evalue=1e-5)
    for names, expected in (
        (["score", "rank", "std", "evalue", "score", "sum_n"], ["score", *STD, "sum_n"]),
        (["sseq", "stitle", "ppos"], ["sseq", "stitle", "ppos"]),
        ((), []),
        (IDENTITY, []),
    ):
        hsps = search.run(*inputs, columns=names).hsps
        assert hsps.columns == [*expected, *IDENTITY]
        assert len(hsps) == len(plain.hsps)
    assert search.run(*inputs, columns=plain.hsps.columns) == plain


def test_a_call_with_reports_has_the_columns_of_the_records(plain, inputs):
    search = Search("blastp", evalue=1e-5)
    outcome = search.run(*inputs, outfmt=["6", "0"], columns=["ppos", "saccver"])
    assert outcome.hsps.columns == ["ppos", "saccver", *IDENTITY]
    assert outcome.reports == search.run(*inputs, outfmt=["6", "0"]).reports
    for hsp, before in zip(outcome.hsps, plain.hsps):
        row = outcome.reports[0].bytes[outcome.reports[0].spans[hsp.index]].decode()
        assert row.split("\t")[1] == hsp.subject_id == before.subject_id
    for name in [*NUMBERS, *TEXTS]:
        with pytest.raises(ArgumentError, match=rf"cannot give {name} in .*leave out outfmt="):
            search.run(*inputs, outfmt="6", columns=["evalue", name])


def test_a_wrong_name_is_refused_before_an_input_is_read(tmp_path):
    search = Search("psiblast")
    missing = Sequences.from_fasta(tmp_path / "missing.faa")
    pattern = tmp_path / "missing.pat"
    for call in (search.run, search.batches):
        for name in ("e_value", "-evalue", "", "evalue sseq"):
            with pytest.raises(ArgumentError, match="is not a column") as error:
                call(missing, missing, phi_pattern=pattern, columns=["evalue", name])
            assert f"'{name}'" in str(error.value)
            assert error.value.reports == [] and error.value.diagnostics_bytes == b""
        for columns in ("evalue", b"evalue", ["evalue", 1]):
            with pytest.raises(TypeError):
                call(missing, missing, phi_pattern=pattern, columns=columns)
    with pytest.raises(ArgumentError) as error:
        search.run(missing, missing, outfmt=["6", "0"], columns=["stitle"])
    assert error.value.reports == [("6", b""), ("0", b"")]


# The fields of `Hsp` and the columns that they read, the identity columns' aside.
READS = {
    "query_id": "qaccver",
    "subject_id": "saccver",
    "raw_score": "score",
    "bit_score": "bitscore",
    "e_value": "evalue",
    "percent_identity": "pident",
    "q_start": "qstart",
    "q_end": "qend",
    "s_start": "sstart",
    "s_end": "send",
    "query_strand": "query_strand",
    "subject_strand": "sstrand",
    "query_frame": "qframe",
    "subject_frame": "sframe",
    "query_length": "qlen",
    "subject_length": "slen",
    "length": "length",
    "num_ident": "nident",
    "num_positives": "positive",
    "mismatch": "mismatch",
    "gap_open": "gapopen",
    "gaps": "gaps",
    "sum_n": "sum_n",
    "comp_adjust_method": "comp_adjust_method",
    "query_aligned": "qseq",
    "subject_aligned": "sseq",
    "query_range": "qstart",
    "subject_range": "sstart",
}


def test_a_field_without_its_column_is_no_attribute(plain, inputs):
    search = Search("blastp", evalue=1e-5)
    hsp = search.run(*inputs, columns=["stitle"]).hsps[0]
    for field, column in READS.items():
        with pytest.raises(AttributeError, match=f"no column '{column}': columns="):
            getattr(hsp, field)
        assert hasattr(plain.hsps[0], field)
    assert (hsp.index, hsp.q_idx, hsp.rank, hsp.round, hsp.occurrence) == (0, 0, 0, 1, None)
    assert hsp["stitle"] == "N/A"
    with pytest.raises(KeyError, match="no column 'evalue'"):
        hsp["evalue"]
    assert repr(hsp) == "Hsp()"
    assert repr(search.run(*inputs, columns=["score"]).hsps[0]).startswith("Hsp(raw_score=")
    with pytest.raises(TypeError):
        iter(hsp)


def test_a_table_of_chosen_columns_survives_pickle(plain, inputs):
    outcome = Search("blastp", evalue=1e-5).run(
        *inputs, subject_rows=True, columns=["qcovs", "staxid", "stitle", "ppos", "evalue"]
    )
    for value in (outcome, outcome.hsps[1:3], outcome.hsps[-1], outcome.queries()[0]):
        assert pickle.loads(pickle.dumps(value)) == value
    assert outcome.hsps[:0].columns == outcome.hsps.columns
    assert outcome.hsps != plain.hsps
    # What pickle keeps of a table without `columns=` is what pylosat 0.2 kept: one argument, the
    # stream of the 32 columns.
    _, arguments = plain.hsps.__reduce__()
    assert len(arguments) == 1
    assert HspTable(*arguments) == plain.hsps


def test_a_stream_of_other_columns_is_no_table(plain):
    pyarrow = pytest.importorskip("pyarrow")
    ipc = pytest.importorskip("pyarrow.ipc")
    table = pyarrow.table(plain.hsps)

    def read(table) -> HspTable:
        sink = pyarrow.BufferOutputStream()
        with ipc.new_stream(sink, table.schema) as writer:
            writer.write_batch(table.combine_chunks().to_batches()[0])
        return HspTable(sink.getvalue().to_pybytes())

    assert read(table) == plain.hsps
    assert read(table.select(["evalue", *IDENTITY])).columns == ["evalue", *IDENTITY]
    texts = pyarrow.array(["x"] * len(table))
    for other in (
        table.drop_columns(["round"]),
        table.append_column("another", texts),
        # Text that may be null, which no column of a report is.
        table.append_column("stitle", texts.cast("large_string")),
        table.rename_columns({"evalue": "stitle"}),
        # One column twice.
        table.append_column(table.schema.field("evalue"), table["evalue"]),
    ):
        with pytest.raises(ValueError, match="does not hold a table"):
            read(other)
    # A start that no search gives, as a damaged pickle can hold.
    least = -(2**63)
    at = table.column_names.index("qstart")
    starts = pyarrow.array([least] * len(table))
    hsp = read(table.set_column(at, table.schema.field(at), starts))[0]
    assert hsp.query_range == slice(least, plain.hsps[0].q_end, 1)


def test_a_search_without_hits_has_the_columns_and_their_types(inputs):
    everything = [*FIELDS, *OWN]
    found = Search("blastp", evalue=1e-5).run(*inputs, columns=everything)
    none = Search("blastp", evalue=1e-200).run(*inputs, columns=everything)
    dry = Search.from_argv("blastp", ["-dryrun"]).run(*inputs, columns=everything)
    assert len(found.hsps) > len(none.hsps) == len(dry.hsps) == 0
    assert schema(found.hsps) == schema(none.hsps) == schema(dry.hsps)
    types = schema(none.hsps)
    assert {types[name] for name in NUMBERS} == {("int64", True)}
    assert {types[name] for name in TEXTS} == {("large_string", False)}
    assert types["ppos"] == ("double", False)
    assert pickle.loads(pickle.dumps(none)) == none


def test_arrow_consumers_read_the_chosen_columns(taxa):
    outcome = Search("blastp").run(
        Sequences.from_fasta(taxa[0]), Database(taxa[1]), columns=["stitle", "staxid", "qcovs"]
    )
    titles = [hsp["stitle"] for hsp in outcome.hsps]
    assert "a mouse" in titles
    pyarrow = pytest.importorskip("pyarrow")
    table = pyarrow.table(outcome.hsps)
    assert table["stitle"].to_pylist() == titles
    with pytest.raises(KeyError):
        table["evalue"]
    polars = pytest.importorskip("polars")
    frame = polars.DataFrame(outcome.hsps)
    assert frame["staxid"].to_list() == [hsp["staxid"] for hsp in outcome.hsps]
    pandas = pytest.importorskip("pandas", minversion="3.1")
    assert list(pandas.DataFrame.from_arrow(outcome.hsps)["stitle"]) == titles


def test_an_id_that_is_not_utf8_is_text_as_the_ids():
    query = b">q\xe9\xe2\x82 a title\n" + PROTEIN.encode() + b"\n"
    subject = b">s\xc3\xa9\xff a title\n" + PROTEIN.encode() + b"\n"
    records = Sequences.from_text(query), Sequences.from_text(subject)
    (hsp,) = Search("blastp").run(*records, columns=["qseqid", "sallacc", "std"]).hsps
    assert hsp["qseqid"] == hsp.query_id == "q\ufffd\ufffd"
    assert hsp["sallacc"] == hsp.subject_id == "s\u00e9\ufffd"


def test_a_column_that_its_report_refuses_fails_the_search(losat_fails):
    # A subject of which one definition line has no Seq-id (row db.il.ps.ln.qaq.rej.6).
    query, database = engine_file("db_search/idlist/lnq.faa"), engine_file("db_search/idlist/ln")
    search = Search("blastp", evalue=1e-10)
    inputs = Sequences.from_fasta(query)
    assert len(search.run(inputs, Database(database), columns=["sallseqid"]).hsps) > 0
    with pytest.raises(SearchError, match="has a definition line without a Seq-id") as error:
        search.run(inputs, Database(database), columns=["sallacc"])
    words = ["-query", query, "-db", database, "-evalue", "1e-10", "-outfmt", "6 std sallacc"]
    assert error.value.message_bytes in losat_fails("blastp", *words)
