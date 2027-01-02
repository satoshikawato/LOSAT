"""A BLAST database as the subject, reports in files, and the two database programs."""

from __future__ import annotations

import dataclasses
import gzip
import json
import os
import pickle
import shutil
import sys
from pathlib import Path

import pylosat
import pytest
from conftest import CASES, FASTA, fasta

ENGINE_TESTS = FASTA.parent
# Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"
FASTA_TEXT = f">one a protein\n{PROTEIN}\n>two the same protein\n{PROTEIN}A\n"

# deltablast's database of conserved domains: three serpin domains.
DOMAINS = str(ENGINE_TESTS / "db_search/delta/deltatest")
WITH_DOMAINS = ({"rpsdb": DOMAINS}, ["-rpsdb", DOMAINS])

# (program, query, database, options, the same options as words), the first two under LOSAT/tests.
DATABASES = [
    ("blastn", "seqdb/nucl.fna", "seqdb/db/nucl_v5", {"task": "blastn"}, ["-task", "blastn"]),
    ("blastp", "seqdb/prot.faa", "seqdb/db/prot_v5", {}, []),
    ("blastx", "db_search/bslice_q.fna", "db_search/bslice", {}, []),
    ("tblastn", "db_search/tslice_q.faa", "db_search/tslice", {}, []),
    ("tblastx", "db_search/xslice_q.fna", "db_search/xslice", {}, []),
    ("psiblast", "fasta/psiblast/tk.faa", "db_search/paja", {}, []),
    ("deltablast", "db_search/delta/q_serpin.faa", "db_search/delta/dbs", *WITH_DOMAINS),
]


def engine_file(name: str) -> str:
    return str(ENGINE_TESTS / name)


@pytest.mark.parametrize("case", DATABASES, ids=lambda case: case[0])
@pytest.mark.parametrize("outfmt", ["6", "7", "0"])
def test_a_database_gives_the_bytes_of_the_command_line(case, outfmt, losat):
    program, query, database, options, words = case
    query, database = engine_file(query), engine_file(database)
    stdout, stderr = losat(program, "-query", query, "-db", database, *words, "-outfmt", outfmt)
    outcome = pylosat.Search(program, **options).run(
        pylosat.Sequences.from_fasta(query), pylosat.Database(database), outfmt=outfmt
    )
    assert outcome.reports[0].bytes == stdout
    assert outcome.diagnostics == stderr.decode()


@pytest.mark.parametrize("case", DATABASES, ids=lambda case: case[0])
def test_a_database_gives_the_rows_of_its_report(case):
    program, query, database, options, _ = case
    outcome = pylosat.Search(program, **options).run(
        pylosat.Sequences.from_fasta(engine_file(query)),
        pylosat.Database(engine_file(database)),
        outfmt="6",
    )
    rows = outcome.reports[0].text.splitlines()
    assert rows
    assert len(rows) == len(outcome.hsps)
    for row, hsp in zip(rows, outcome.hsps, strict=True):
        fields = row.split("\t")
        assert (fields[0], fields[1]) == (hsp.query_id, hsp.subject_id)
        assert int(fields[9]) == hsp.s_end


def profile_database(directory: Path) -> str:
    """The profile database `rps_mini` of the engine's tests, inflated into `directory`."""
    for path in (ENGINE_TESTS / "db_search/rps").glob("rps_mini.*.gz"):
        (directory / path.stem).write_bytes(gzip.decompress(path.read_bytes()))
    return str(directory / "rps_mini")


PROFILE_SEARCHES = [("rpsblast", "fasta/rps/mask.faa"), ("rpstblastn", "fasta/rps/ps15n.fna")]


@pytest.mark.parametrize(("program", "queries"), PROFILE_SEARCHES)
def test_a_profile_database_gives_the_command_lines_reports(program, queries, losat, tmp_path):
    query, database = engine_file(queries), profile_database(tmp_path)
    # With the lower case masked, two searches of rpsblast write these formats: its table of columns
    # and its Seq-annot (outfmt 8) keep the identities of the searched letters.
    formats = ["0", "6", "6 qaccver saccver nident mismatch evalue", "8"]
    search = pylosat.Search(program, lcase_masking=True)
    records, profiles = pylosat.Sequences.from_fasta(query), pylosat.Database(database)
    outcome = search.run(records, profiles, outfmt=formats)
    with search.open_session(profiles) as session:
        for _ in range(2):
            assert session.run(records, outfmt=formats) == outcome
    for report, outfmt in zip(outcome.reports, formats, strict=True):
        stdout, stderr = losat(
            program, "-query", query, "-db", database, "-lcase_masking", "-outfmt", outfmt
        )
        assert report.bytes == stdout
        assert outcome.diagnostics == stderr.decode()
    rows = outcome.reports[2].text.splitlines()
    assert rows
    for row, hsp in zip(rows, outcome.hsps, strict=True):
        fields = row.split("\t")
        assert fields[:2] == [hsp.query_id, hsp.subject_id]
        assert [int(field) for field in fields[2:4]] == [hsp.num_ident, hsp.mismatch]


@pytest.mark.parametrize(("program", "queries"), PROFILE_SEARCHES)
def test_a_profile_search_takes_no_subject_sequences(program, queries, losat_fails):
    query = engine_file(queries)
    records = pylosat.Sequences.from_fasta(query)
    with pytest.raises(pylosat.LosatError) as failure:
        pylosat.Search(program).run(records, records, outfmt="6")
    stderr = losat_fails(program, "-query", query, "-subject", query, "-outfmt", "6")
    assert str(failure.value) == stderr.decode().rstrip("\n")


def test_deltablasts_rounds_and_domain_hits_are_the_command_lines(losat):
    query, database = engine_file("db_search/delta/multi.faa"), engine_file("db_search/delta/dbs")
    # The archive (outfmt 11) is a search of its own beside the other formats.
    formats = ["0", "6", "11"]
    search = pylosat.Search("deltablast", rpsdb=DOMAINS, num_iterations=2, show_domain_hits=True)
    records, subjects = pylosat.Sequences.from_fasta(query), pylosat.Database(database)
    outcome = search.run(records, subjects, outfmt=formats)
    with search.open_session(subjects) as session:
        for _ in range(2):
            assert session.run(records, outfmt=formats) == outcome
    words = [*WITH_DOMAINS[1], "-num_iterations", "2", "-show_domain_hits"]
    for report, outfmt in zip(outcome.reports, formats, strict=True):
        stdout, stderr = losat(
            "deltablast", "-query", query, "-db", database, *words, "-outfmt", outfmt
        )
        assert report.bytes == stdout
        assert outcome.diagnostics_bytes == stderr
    # The records are the rounds' hits; the rows of the domain hits are in the report alone.
    table = outcome.reports[1]
    rows = [line for line in table.text.splitlines() if line.count("\t") == 11]
    assert 0 < len(outcome.hsps) < len(rows)
    assert {hsp.round for hsp in outcome.hsps} == {1, 2}
    for hsp in outcome.hsps:
        span = table.spans[hsp.index]
        assert span is not None
        fields = table.bytes[span].split(b"\t")
        assert fields[:2] == [hsp.query_id.encode(), hsp.subject_id.encode()]
        assert int(fields[9]) == hsp.s_end
    assert [len(rounds.stats) for rounds in outcome.rounds] == [
        len(view.rounds()) for view in outcome.queries()
    ]


def test_deltablast_searches_records_and_writes_its_pssm(losat, tmp_path):
    query = engine_file("db_search/delta/q_serpin.faa")
    subject = engine_file("db_search/delta/subj_serpin.faa")
    cli, here = tmp_path / "cli.pssm", tmp_path / "here.pssm"
    words = [*WITH_DOMAINS[1], "-save_pssm_after_last_round", "-out_ascii_pssm", str(cli)]
    stdout, stderr = losat(
        "deltablast", "-query", query, "-subject", subject, *words, "-outfmt", "6"
    )
    outcome = pylosat.Search(
        "deltablast", rpsdb=DOMAINS, save_pssm_after_last_round=True, out_ascii_pssm=str(here)
    ).run(pylosat.Sequences.from_fasta(query), pylosat.Sequences.from_fasta(subject), outfmt="6")
    assert outcome.reports[0].bytes == stdout
    assert outcome.diagnostics_bytes == stderr
    assert {hsp.s_idx for hsp in outcome.hsps} == {0, 1}
    assert here.read_bytes() == cli.read_bytes() != b""


def test_deltablast_without_its_domain_database_fails_as_the_command_line(losat_fails):
    query, database = engine_file("db_search/delta/q_serpin.faa"), DATABASES[-1][2]
    words = ["-rpsdb", "no_such_domains"]
    with pytest.raises(pylosat.LosatError) as failure:
        pylosat.Search("deltablast", rpsdb="no_such_domains").run(
            pylosat.Sequences.from_fasta(query), pylosat.Database(engine_file(database))
        )
    stderr = losat_fails("deltablast", "-query", query, "-db", engine_file(database), *words)
    assert failure.value.diagnostics_bytes + failure.value.message_bytes == stderr


# Series Q item Q6b: a PSSM query (`-in_pssm` of psiblast and tblastn), against a database and
# against records: (program, PSSM under LOSAT/tests, subject, whether it is a database).
PSSM_QUERIES = [
    ("psiblast", "fixtures/pssm/ps4_tk_paja.asn.gz", "db_search/paja", True),
    ("psiblast", "fixtures/pssm/ps4_tk_paja.asn.gz", "fasta/PajaWSV.faa", False),
    ("tblastn", "fixtures/pssm/ps7_ts1_tslice.asn.gz", "db_search/tslice", True),
    ("tblastn", "db_search/of1/tnq1.pssm", "db_search/of1/tns.fa", False),
]


def pssm_file(name: str, directory: Path) -> str:
    """The PSSM file under LOSAT/tests, a `.gz` one inflated into `directory`."""
    path = ENGINE_TESTS / name
    if path.suffix != ".gz":
        return str(path)
    inflated = directory / path.stem
    inflated.write_bytes(gzip.decompress(path.read_bytes()))
    return str(inflated)


@pytest.mark.parametrize("case", PSSM_QUERIES, ids=lambda case: f"{case[0]}-{case[2]}")
@pytest.mark.parametrize("outfmt", ["6", "0"])
def test_a_pssm_query_gives_the_bytes_of_the_command_line(case, outfmt, losat, tmp_path):
    program, pssm, subject, database = case
    pssm, subject = pssm_file(pssm, tmp_path), engine_file(subject)
    flag = "-db" if database else "-subject"
    stdout, stderr = losat(program, "-in_pssm", pssm, flag, subject, "-outfmt", outfmt)
    inputs = pylosat.Database(subject) if database else pylosat.Sequences.from_fasta(subject)
    outcome = pylosat.Search(program).run(pylosat.Pssm.from_file(pssm), inputs, outfmt=outfmt)
    assert outcome.reports[0].bytes == stdout
    assert outcome.diagnostics == stderr.decode()


@pytest.mark.parametrize("case", PSSM_QUERIES, ids=lambda case: f"{case[0]}-{case[2]}")
def test_a_pssm_query_is_query_0_of_the_rows(case, tmp_path):
    program, pssm, subject, database = case
    pssm, subject = pssm_file(pssm, tmp_path), engine_file(subject)
    inputs = pylosat.Database(subject) if database else pylosat.Sequences.from_fasta(subject)
    search = pylosat.Search(program)
    outcome = search.run(pylosat.Pssm.from_file(pssm), inputs, outfmt="6")
    rows = outcome.reports[0].text.splitlines()
    assert rows and len(rows) == len(outcome.hsps)
    for row, hsp in zip(rows, outcome.hsps, strict=True):
        assert row.split("\t")[0] == hsp.query_id
        assert hsp.q_idx == 0
    assert len(outcome.query_stats) == 1 and outcome.query_stats[0] is not None
    # The file of `run_to_file` holds the same report.
    out = tmp_path / "out.6"
    search.run_to_file(pylosat.Pssm.from_file(Path(pssm)), inputs, outfmt="6", path=out)
    assert out.read_bytes() == outcome.reports[0].bytes
    # One batch: NCBI reads no query batches for a PSSM query.
    batches = search.batches(pylosat.Pssm.from_file(pssm), inputs)
    assert batches.query_count == 1
    [batch] = list(batches)
    assert batch.query_indices == range(0, 1)
    assert len(batch.hsps) == len(outcome.hsps)


# Line LIB item 1.6: an alignment query (`-in_msa` of psiblast, PS6's alignments), against a
# database and against records: (alignment under LOSAT/tests/fixtures/msa, subject, whether it is a
# database, the options as `Search` takes them, the same options as words).
ALIGNMENT_QUERIES = [
    ("ps6_b_db_0.aln", "db_search/paja", True, {}, []),
    ("ps6_b_db_0.aln", "fasta/PajaWSV.faa", False, {}, []),
    ("ps6_b_db_0.aln", "db_search/paja", True, {"msa_master_idx": 2}, ["-msa_master_idx", "2"]),
    ("ps6_b_db_0.aln", "db_search/paja", True, {"ignore_msa_master": True}, ["-ignore_msa_master"]),
    (
        "ps6_nc_db_0.aln",
        "db_search/paja",
        True,
        {"msa_master_idx": 2, "num_iterations": 2},
        ["-msa_master_idx", "2", "-num_iterations", "2"],
    ),
]


def alignment_file(name: str) -> str:
    return engine_file(f"fixtures/msa/{name}")


@pytest.mark.parametrize("case", ALIGNMENT_QUERIES, ids=lambda case: f"{case[0]}-{case[1]}-{case[4]}")
@pytest.mark.parametrize("outfmt", ["6", "0"])
def test_an_alignment_query_gives_the_bytes_of_the_command_line(case, outfmt, losat):
    name, subject, database, options, words = case
    alignment, subject = alignment_file(name), engine_file(subject)
    flag = "-db" if database else "-subject"
    stdout, stderr = losat("psiblast", "-in_msa", alignment, flag, subject, *words, "-outfmt", outfmt)
    inputs = pylosat.Database(subject) if database else pylosat.Sequences.from_fasta(subject)
    outcome = pylosat.Search("psiblast", **options).run(
        pylosat.Alignment.from_file(alignment), inputs, outfmt=outfmt
    )
    assert outcome.reports[0].bytes == stdout
    assert outcome.diagnostics == stderr.decode()


@pytest.mark.parametrize("case", ALIGNMENT_QUERIES, ids=lambda case: f"{case[0]}-{case[1]}-{case[4]}")
def test_an_alignment_query_is_query_0_of_the_rows(case, tmp_path):
    name, subject, database, options, _ = case
    alignment, subject = alignment_file(name), engine_file(subject)
    inputs = pylosat.Database(subject) if database else pylosat.Sequences.from_fasta(subject)
    search = pylosat.Search("psiblast", **options)
    outcome = search.run(pylosat.Alignment.from_file(alignment), inputs, outfmt="6")
    # The rows of every round; a search that converged ends with a blank line and NCBI's
    # `Search has CONVERGED!`, which are not rows.
    rows = [line for line in outcome.reports[0].text.splitlines() if "\t" in line]
    assert rows and len(rows) == len(outcome.hsps)
    for row, hsp in zip(rows, outcome.hsps, strict=True):
        assert row.split("\t")[0] == hsp.query_id
        assert hsp.q_idx == 0
    assert len(outcome.query_stats) == 1 and outcome.query_stats[0] is not None
    # The file of `run_to_file` holds the same report, and one batch the same records.
    out = tmp_path / "out.6"
    search.run_to_file(pylosat.Alignment.from_file(Path(alignment)), inputs, outfmt="6", path=out)
    assert out.read_bytes() == outcome.reports[0].bytes
    batches = search.batches(pylosat.Alignment.from_file(alignment), inputs)
    assert batches.query_count == 1
    [batch] = list(batches)
    assert batch.query_indices == range(0, 1)
    assert len(batch.hsps) == len(outcome.hsps)


@pytest.mark.parametrize(
    ("name", "words", "options"),
    [
        ("ps6_f_unknown.aln", [], {}),
        ("ps6_nc_db_0.aln", ["-msa_master_idx", "27"], {"msa_master_idx": 27}),
    ],
)
def test_an_alignment_that_fails_is_the_command_lines_error(name, words, options, losat_fails):
    alignment, subject = alignment_file(name), fasta("PajaWSV.faa")
    stderr = losat_fails(
        "psiblast", "-in_msa", alignment, "-subject", subject, *words, "-outfmt", "6"
    )
    with pytest.raises(pylosat.LosatError) as raised:
        pylosat.Search("psiblast", **options).run(
            pylosat.Alignment.from_file(alignment), pylosat.Sequences.from_fasta(subject), outfmt="6"
        )
    # The engine's error is the command line's standard error, its last line feed included.
    assert raised.value.message_bytes == stderr


def test_an_alignment_is_psiblasts_query():
    alignment = pylosat.Alignment.from_file(alignment_file("ps6_b_db_0.aln"))
    subject = pylosat.Sequences.from_text(f">s\n{PROTEIN}\n")
    with pytest.raises(pylosat.ArgumentError, match="is searched by psiblast, not by blastp"):
        pylosat.Search("blastp").run(alignment, subject)
    # The master options go with the alignment: any other query is the parser's message.
    search = pylosat.Search("psiblast", msa_master_idx=2)
    with pytest.raises(pylosat.ArgumentError):
        search.run(pylosat.Sequences.from_text(f">q\n{PROTEIN}\n"), subject)


def test_batches_of_a_database_are_the_whole_search():
    search = pylosat.Search("blastp")
    query = pylosat.Sequences.from_fasta(engine_file("seqdb/prot.faa"))
    database = pylosat.Database(engine_file("seqdb/db/prot_v5"))
    whole = search.run(query, database)
    rows = [hsp.s_idx for batch in search.batches(query, database) for hsp in batch.hsps]
    assert rows == [hsp.s_idx for hsp in whole.hsps]


def test_a_missing_database_is_the_command_lines_error(tmp_path):
    search = pylosat.Search("blastp")
    query = pylosat.Sequences.from_text(f">q\n{PROTEIN}\n")
    with pytest.raises(pylosat.SearchError, match="No alias or index file found"):
        search.run(query, pylosat.Database(tmp_path / "none"))


def test_a_database_takes_a_path_and_only_a_database_takes_a_taxid_list(tmp_path):
    assert pylosat.Database(Path("a") / "b").name == str(Path("a") / "b")
    search = pylosat.Search("blastp", taxids="9606")
    sequences = pylosat.Sequences.from_text(f">q\n{PROTEIN}\n")
    with pytest.raises(pylosat.ArgumentError, match="-taxids"):
        search.run(sequences, sequences)


@pytest.mark.parametrize("case", CASES, ids=lambda case: case[0])
def test_a_report_in_a_file_has_its_side_files(case, tmp_path, command_line):
    program, query, subject, options, words = case
    out = tmp_path / "report.out"
    query, subject = fasta(query), fasta(subject)
    pylosat.Search(program, **options).run_to_file(
        pylosat.Sequences.from_fasta(query),
        pylosat.Sequences.from_fasta(subject),
        outfmt="14",
        path=out,
    )
    written = {path.name: path.read_bytes() for path in tmp_path.iterdir()}
    assert len(written) > 1
    for path in tmp_path.iterdir():
        path.unlink()
    command_line(program, query, subject, [*words, "-outfmt", "14", "-out", str(out)])
    assert {path.name: path.read_bytes() for path in tmp_path.iterdir()} == written


def test_a_database_made_here_is_read_and_searched_here(tmp_path):
    name = str(tmp_path / "made")
    made = pylosat.makeblastdb("-dbtype", "prot", "-title", "made", "-out", name, input=FASTA_TEXT)
    assert "added 2 sequences" in made.text
    assert made.diagnostics == ""
    entries = pylosat.blastdbcmd("-db", name, "-entry", "all", "-outfmt", "%o %l")
    assert entries.text == f"0 {len(PROTEIN)}\n1 {len(PROTEIN) + 1}\n"
    assert isinstance(entries.bytes, bytes)
    outcome = pylosat.Search("blastp", max_hsps=1).run(
        pylosat.Sequences.from_text(FASTA_TEXT), pylosat.Database(name)
    )
    assert sorted((hsp.q_idx, hsp.s_idx) for hsp in outcome.hsps) == [
        (0, 0),
        (0, 1),
        (1, 0),
        (1, 1),
    ]


def test_a_tool_is_the_command_line(losat):
    name = engine_file("seqdb/db/prot_v5")
    for words in (
        ("-db", name, "-info"),
        ("-db", name, "-entry", "all"),
        ("-db", name, "-entry", "all", "-outfmt", "%o %l %t"),
    ):
        stdout, stderr = losat("blastdbcmd", *words)
        output = pylosat.blastdbcmd(*words)
        assert output.bytes == stdout
        assert output.diagnostics_bytes == stderr
        assert output.diagnostics == stderr.decode()


def test_a_tool_reads_its_input_as_the_command_line_reads_standard_input(losat):
    words = ("-db", engine_file("blastdbcmd/db/p5"), "-entry_batch", "-", "-outfmt", "%a")
    batch = pylosat.blastdbcmd(*words, input="P99999.2\n")
    assert batch.text == "XP_000001.1\nP99999.2\nAAA00001.1\n"
    fasta = engine_file("dustmasker/in/basic.fa")
    with open(fasta, "rb") as file:
        data = file.read()
    for words in ((), ("-outfmt", "fasta"), ("-outfmt", "maskinfo_asn1_text")):
        stdout, stderr = losat("dustmasker", "-in", fasta, *words)
        output = pylosat.dustmasker(*words, input=data)
        assert output.bytes == stdout
        assert output.diagnostics == stderr.decode()
    fasta = engine_file("segmasker/in/basic.fa")
    with open(fasta, "rb") as file:
        data = file.read()
    for words in ((), ("-outfmt", "fasta"), ("-outfmt", "maskinfo_asn1_text", "-locut", "2e")):
        stdout, stderr = losat("segmasker", "-in", fasta, *words)
        output = pylosat.segmasker(*words, input=data)
        assert output.bytes == stdout
        assert output.diagnostics == stderr.decode()
    counts = engine_file("windowmasker/in/nopct.ascii")
    fasta = engine_file("windowmasker/in/multi.fa")
    with open(fasta, "rb") as file:
        data = file.read()
    for words in (("-ustat", counts), ("-ustat", counts, "-outfmt", "fasta", "-dust", "T")):
        stdout, stderr = losat("windowmasker", "-in", fasta, *words)
        output = pylosat.windowmasker(*words, input=data)
        assert output.bytes == stdout
        assert output.diagnostics == stderr.decode()
    # The making and the conversion of counts files read files only.
    optimized = engine_file("winmask/counts/dm_u2.obinary")
    for words in (("-mk_counts", "-in", fasta, "-unit", "5", "-sformat", "binary"),
                  ("-convert", "-in", optimized, "-sformat", "ascii")):
        stdout, stderr = losat("windowmasker", *words)
        output = pylosat.windowmasker(*words)
        assert output.bytes == stdout
        assert output.diagnostics == stderr.decode()
    words = ("-masking_algorithm", "dust", "-masking_options", "o", "-outfmt", "interval")
    output = pylosat.convert2blastmask(*words, input=">a\nACGTacgt\n")
    assert output.bytes == b"4 - 7\n"
    assert output.diagnostics == ""


def test_makembindex_writes_the_index_of_fasta_input(tmp_path, losat):
    base = str(tmp_path / "idx")
    data = ">a\n" + "ACGTTGCAAGGCTTAACCGGTTAACCGGATCG" * 4 + "\n"
    words = ("-old_style_index", "true", "-nmer", "8", "-output")
    output = pylosat.makembindex(*words, base, input=data)
    assert output.bytes == b""
    assert output.diagnostics == (
        f"creating {base}.00.idx...done\ncreating {base}.01.idx...removed (empty)\n"
    )
    fasta = tmp_path / "a.fa"
    fasta.write_text(data)
    losat("makembindex", *words, base + "_cli", "-input", str(fasta))
    with open(base + ".00.idx", "rb") as api_file, open(base + "_cli.00.idx", "rb") as cli_file:
        assert api_file.read() == cli_file.read()


def test_a_tool_fails_with_the_command_lines_text(tmp_path):
    with pytest.raises(pylosat.SearchError, match="No alias or index file found"):
        pylosat.blastdbcmd("-db", str(tmp_path / "none"), "-info")
    with pytest.raises(pylosat.SearchError, match="File is not accessible"):
        pylosat.blast_formatter("-archive", str(tmp_path / "none.asn"))
    with pytest.raises(pylosat.ArgumentError):
        pylosat.makeblastdb("-dbtype", "neither")


def test_an_error_holds_the_bytes_that_the_command_line_writes(losat_fails):
    # blastdbcmd reads `%é` as the specifier `%` and the first byte of `é` (C3), which its error
    # quotes alone: not UTF-8.
    words = ("-db", engine_file("seqdb/db/prot_v5"), "-entry", "all", "-outfmt", "%\u00e9")
    stderr = losat_fails("blastdbcmd", *words)
    with pytest.raises(pylosat.SearchError) as raised:
        pylosat.blastdbcmd(*words)
    error = raised.value
    assert error.message_bytes == stderr.rstrip(b"\n")
    assert error.message_bytes.endswith(b"Unrecognized format specification: '%\xc3'")
    assert str(error) == error.message_bytes.decode("utf-8", "replace")
    assert str(error).endswith("Unrecognized format specification: '%\ufffd'")
    # Every exception of pylosat has the bytes.
    with pytest.raises(pylosat.ArgumentError) as refused:
        pylosat.makeblastdb("-dbtype", "neither")
    assert refused.value.message_bytes == str(refused.value).encode()


def test_a_tool_that_fails_carries_what_it_wrote(losat_exit, tmp_path):
    # NCBI's blastdbcmd writes the records of the ids of a batch that it finds, `Skipped` for one
    # that it does not find, and ends with exit status 1 (NCBI BLAST+ 2.17.0); pylosat raises
    # `SearchError` for the exit status, with both streams.
    batch = tmp_path / "batch.txt"
    batch.write_bytes(b"XP_000001.1\nnosuchid\nP99999.2\n")
    database = engine_file("blastdbcmd/db/p5")
    words = ("-db", database, "-entry_batch", str(batch), "-outfmt", "%a")
    status, stdout, stderr = losat_exit("blastdbcmd", *words)
    assert (status, stderr) == (1, b"Error: [blastdbcmd] Skipped NOSUCHID\n")
    assert stdout.startswith(b"XP_000001.1\n")
    with pytest.raises(pylosat.SearchError) as raised:
        pylosat.blastdbcmd(*words)
    error = raised.value
    assert (error.output_bytes, error.diagnostics_bytes) == (stdout, stderr)
    assert error.message_bytes == stderr.rstrip(b"\n")
    assert error.reports == []
    # The batch as standard input.
    with pytest.raises(pylosat.SearchError) as piped:
        pylosat.blastdbcmd(
            "-db", database, "-entry_batch", "-", "-outfmt", "%a", input=batch.read_bytes()
        )
    assert (piped.value.output_bytes, piped.value.diagnostics_bytes) == (stdout, stderr)
    # An argument that NCBI's reader refuses: the tool writes the refusal to its standard error,
    # which is the message without its last newlines.
    words = ("-dbtype", "neither")
    status, stdout, stderr = losat_exit("makeblastdb", *words)
    assert status == 1
    with pytest.raises(pylosat.ArgumentError) as refused:
        pylosat.makeblastdb(*words)
    error = refused.value
    assert (error.output_bytes, error.diagnostics_bytes, error.reports) == (stdout, stderr, [])
    assert error.message_bytes == stderr.rstrip(b"\n")


def test_psiblast_is_a_program():
    assert "psiblast" in pylosat.PROGRAMS
    flags = {parameter.flag for parameter in pylosat.describe("psiblast").parameters}
    assert "-inclusion_ethresh" in flags
    subject = pylosat.Sequences.from_text(f">s\n{PROTEIN}\n")
    outcome = pylosat.Search("psiblast").run(pylosat.Sequences.from_text(f">q\n{PROTEIN}\n"), subject)
    assert len(outcome.hsps) == 1


def test_a_phi_pattern_search_is_the_command_lines(losat):
    # Line PS item PS8b: psiblast's PHI-BLAST pattern is an input of the search (`phi_pattern`,
    # its bytes or its path), searched as `-phi_pattern FILE`; round 1's HSPs carry their pattern
    # occurrence (two in this query), the later rounds' none.
    query, database = engine_file("fasta/psiblast/tk.faa"), engine_file("db_search/paja")
    pattern = engine_file("fixtures/phi/ploop.pat")
    inputs = pylosat.Sequences.from_fasta(query), pylosat.Database(database)
    for rounds in (1, 3):
        words = ["-phi_pattern", pattern, "-num_iterations", str(rounds), "-outfmt", "6"]
        stdout, _ = losat("psiblast", "-query", query, "-db", database, *words)
        search = pylosat.Search("psiblast", num_iterations=rounds)
        by_path = search.run(*inputs, outfmt="6", phi_pattern=pattern)
        by_bytes = search.run(*inputs, outfmt="6", phi_pattern=Path(pattern).read_bytes())
        assert by_path.reports[0].bytes == stdout
        assert by_bytes.reports == by_path.reports
        hsps = by_path.hsps
        assert {hsp.occurrence for hsp in hsps if hsp.round == 1} == {1, 2}
        assert all(hsp.occurrence is None for hsp in hsps if hsp.round > 1)
        # NCBI 2.17.0: the rounds converge after round 2 (probe of.7.it3 of line PS, PS8a).
        assert {hsp.round for hsp in hsps} == ({1} if rounds == 1 else {1, 2})
        typed = search.run(*inputs, phi_pattern=pattern).hsps
        assert [hsp.occurrence for hsp in typed] == [hsp.occurrence for hsp in hsps]
    with pytest.raises(TypeError, match="phi_pattern"):
        pylosat.Search("psiblast", phi_pattern=pattern)


PROFILES = ENGINE_TESTS / "fixtures/makeprofiledb"


def database_files(folder: Path) -> dict[str, bytes]:
    """The database's files but the index, which holds the date."""
    return {file.name: file.read_bytes() for file in folder.iterdir() if file.suffix != ".pin"}


def test_makeprofiledb_writes_the_database_of_the_command_line(tmp_path, losat, monkeypatch):
    # The lists name their profiles relative to the working directory.
    monkeypatch.chdir(PROFILES)
    api, cli = tmp_path / "api", tmp_path / "cli"
    api.mkdir()
    cli.mkdir()
    words = ("-title", "profiles", "-in", "in/l_c3.lst", "-out")
    output = pylosat.makeprofiledb(*words, str(api / "db"))
    stdout, stderr = losat("makeprofiledb", *words, str(cli / "db"))
    assert database_files(api) == database_files(cli)
    assert {file.name for file in api.iterdir()} == {file.name for file in cli.iterdir()}
    assert "db.rps" in database_files(api)
    assert output.diagnostics_bytes == stderr
    assert output.bytes == stdout


def test_blastdb_aliastool_writes_the_alias_of_the_command_line(tmp_path, losat):
    databases = " ".join(engine_file(name) for name in ("seqdb/db/prot_v4", "db_search/paja"))
    words = ("-dblist", databases, "-dbtype", "prot", "-title", "both", "-out")
    output = pylosat.blastdb_aliastool(*words, str(tmp_path / "api"))
    stdout, stderr = losat("blastdb_aliastool", *words, str(tmp_path / "cli"))
    # The second line of an alias file holds the time, which may be another in each of the two.
    api, cli = ((tmp_path / f"{name}.pal").read_bytes().splitlines()[2:] for name in ("api", "cli"))
    assert api == cli != []
    assert output.bytes.replace(b"/api", b"/cli") == stdout
    assert output.diagnostics_bytes.replace(b"/api", b"/cli") == stderr


def test_blastdbcheck_writes_the_report_of_the_command_line(
    tmp_path, losat, losat_exit, monkeypatch
):
    words = ("-db", engine_file("fixtures/blastdb_aliastool/in/p5"), "-dbtype", "prot", "-full")
    # The check looks up the sequences' taxa: a folder without taxonomy files fails it.
    monkeypatch.setenv("BLASTDB", engine_file("fixtures/blastdbcheck/files/tax/good"))
    output = pylosat.blastdbcheck(*words)
    assert (output.bytes, output.diagnostics_bytes) == losat("blastdbcheck", *words)
    assert output.bytes
    monkeypatch.setenv("BLASTDB", str(tmp_path))
    for failing in (words, ("-db", str(tmp_path / "none"), "-dbtype", "prot")):
        status, stdout, stderr = losat_exit("blastdbcheck", *failing)
        assert status != 0
        with pytest.raises(pylosat.SearchError) as raised:
            pylosat.blastdbcheck(*failing)
        assert (raised.value.output_bytes, raised.value.diagnostics_bytes) == (stdout, stderr)


# `Search.resolve`: (program, database, volumes, alias files). A name without a directory is found
# by `BLASTDB`, which names the directories `LISTS`; the others are under LOSAT/tests.
LISTS = ("blastdbcmd/j/lst", "blastdbcmd/j/jd")
RESOLVED = [
    ("blastp", "db_search/paja", 1, 0),
    ("blastx", "blastdbcmd/j/lst/dv4", 3, 1),
    ("psiblast", "blastdbcmd/j/lst/pal", 2, 1),
    ("blastp", "db_search/paja blastdbcmd/j/lst/dv4", 4, 1),
    ("blastn", "blastdbcmd/j/lst/n5", 1, 0),
    ("tblastn", "blastn_mb_index/in/mv", 3, 1),
    ("tblastx", "blastdbcmd/j/lst/n5 blastn_mb_index/in/mv", 4, 1),
    ("blastp", "p5", 1, 0),
    ("blastx", "dv4 am12", 4, 1),
    ("blastn", "n4", 1, 0),
]


@pytest.fixture
def searched_folders(monkeypatch):
    """`BLASTDB` names the folders of `LISTS`; no `.ncbirc` of the user's."""
    monkeypatch.setenv("BLASTDB", os.pathsep.join(engine_file(name) for name in LISTS))
    monkeypatch.setenv("NCBI_CONFIG_PATH", engine_file("blastdbcmd/in"))


@pytest.mark.parametrize("case", RESOLVED, ids=lambda case: f"{case[0]}-{case[1]}")
def test_a_resolved_database_is_the_one_that_blastdbcmd_shows(case, losat, searched_folders):
    program, names, volumes, aliases = case
    name = " ".join(engine_file(part) if "/" in part else part for part in names.split())
    resolved = pylosat.Search(program).resolve(pylosat.Database(name))
    protein = program in ("blastp", "blastx", "psiblast")
    kind = "prot" if protein else "nucl"
    metadata = json.loads(losat("blastdbcmd", "-db", name, "-dbtype", kind, "-metadata")[0])
    [search_path] = losat("blastdbcmd", "-show_blastdb_search_path")[0].decode().splitlines()
    assert resolved.search_path == search_path
    assert engine_file(LISTS[0]) in resolved.search_path
    assert resolved.name == name
    assert " ".join(os.path.basename(part) for part in name.split()) == metadata["dbname"]
    assert resolved.molecule == metadata["dbtype"] == ("Protein" if protein else "Nucleotide")
    assert list(resolved.files) == metadata["files"]
    assert len(resolved.volumes) == metadata["number-of-volumes"] == volumes
    assert len(resolved.alias_files) == aliases
    assert (resolved.diagnostics_bytes, resolved.diagnostics) == (b"", "")
    # The paths are those of files, which `files` names.
    index = ".pin" if protein else ".nin"
    for path in [*(volume + index for volume in resolved.volumes), *resolved.alias_files]:
        assert os.path.isfile(path)
        assert os.path.basename(path) in resolved.files


def test_a_resolved_database_is_frozen_and_can_be_pickled():
    name = engine_file("blastdbcmd/j/lst/pal")
    resolved = pylosat.Search("blastp").resolve(pylosat.Database(name))
    assert isinstance(resolved, pylosat.ResolvedDatabase)
    for values in (resolved.volumes, resolved.alias_files, resolved.files):
        assert type(values) is tuple and values
    assert type(resolved.diagnostics_bytes) is bytes
    with pytest.raises(dataclasses.FrozenInstanceError):
        resolved.name = "other"
    assert pickle.loads(pickle.dumps(resolved)) == resolved
    assert len({resolved, pylosat.Search("blastp").resolve(pylosat.Database(name))}) == 1


@pytest.mark.skipif(sys.platform != "linux", reason="a file name that is not UTF-8")
def test_the_paths_of_a_resolved_database_open_again(tmp_path, monkeypatch):
    folder = os.path.join(os.fsencode(tmp_path), b"d\xff")
    os.mkdir(folder)
    for path in (ENGINE_TESTS / "seqdb/db").glob("prot_v5.*"):
        shutil.copy(path, os.path.join(folder, os.fsencode(path.name)))
    with open(os.path.join(folder, b"both.pal"), "wb") as alias:
        alias.write(b"TITLE an alias\nDBLIST prot_v5\n")
    monkeypatch.setenv("BLASTDB", os.fsdecode(folder))
    resolved = pylosat.Search("blastp").resolve(pylosat.Database("both"))
    assert os.fsdecode(folder) in resolved.search_path
    [volume], [alias] = resolved.volumes, resolved.alias_files
    assert os.fsencode(volume) == os.path.join(folder, b"prot_v5")
    with open(volume + ".pin", "rb") as index, open(alias, "rb") as names:
        assert index.read() == (ENGINE_TESTS / "seqdb/db/prot_v5.pin").read_bytes()
        assert names.read().endswith(b"DBLIST prot_v5\n")


def wrong_database(directory: Path, change: str) -> str:
    """A protein database of `directory` that `change` says what is wrong with."""
    name = str(directory / "db")
    if change == "absent":
        return name
    if change == "alias":
        Path(name + ".pal").write_text("TITLE an alias\nDBLIST no_such_volume\n")
        return name
    records = f">ref|NP_000001.1| a title\n{PROTEIN}\n"
    words = ["-dbtype", "prot", "-title", "db", "-out", name, "-taxid", "9606"]
    pylosat.makeblastdb(*words, *([] if change == "plain" else ["-parse_seqids"]), input=records)
    if change.startswith("."):
        Path(name + change).unlink()
    return name


# What is wrong with the database, the options (`{L}`: a list of the id of its record), a text of
# the error, and whether a warning comes before it.
FAILURES = [
    ("absent", {}, "No alias or index file found", False),
    ("alias", {}, "Could not find volume or alias", False),
    (".pin", {}, "No alias or index file found", False),
    ("plain", {"seqidlist": "{L}"}, "DB contains no accession info", True),
    (".pos", {"negative_seqidlist": "{L}"}, "db.pos", True),
    (".ptf", {"taxids": "9606", "no_taxid_expansion": True}, "db.ptf", False),
    ("whole", {"taxids": "1", "no_taxid_expansion": True}, "Taxonomy ID(s) not found in", False),
    ("whole", {"db_soft_mask": "30"}, "Masking algorithm ID 30 is not supported in", False),
    ("whole", {"db_hard_mask": "30", "taxids": "9606"}, "Masking algorithm ID 30", True),
]


@pytest.mark.parametrize("case", FAILURES, ids=lambda case: "-".join([case[0], *case[1]]))
def test_a_database_that_does_not_resolve_is_the_searchs_error(case, tmp_path, monkeypatch):
    change, options, text, warned = case
    # A folder without NCBI's taxonomy file: `taxids` is then a warning and no list.
    monkeypatch.setenv("BLASTDB", str(tmp_path))
    monkeypatch.setenv("NCBI_CONFIG_PATH", engine_file("blastdbcmd/in"))
    ids = tmp_path / "ids.txt"
    ids.write_text("NP_000001.1\n")
    options = {name: str(ids) if value == "{L}" else value for name, value in options.items()}
    search = pylosat.Search("blastp", **options)
    database = pylosat.Database(wrong_database(tmp_path, change))
    query = pylosat.Sequences.from_text(f">q\n{PROTEIN}\n")
    errors = []
    for call in (lambda: search.resolve(database), lambda: search.run(query, database)):
        with pytest.raises(pylosat.LosatError) as raised:
            call()
        errors.append(raised.value)
    of_resolve, of_run = errors
    assert type(of_resolve) is type(of_run) is pylosat.SearchError
    assert of_resolve.message_bytes == of_run.message_bytes != b""
    assert str(of_resolve) == str(of_run)
    assert text in str(of_resolve)
    assert of_resolve.diagnostics_bytes == of_run.diagnostics_bytes
    assert bool(of_resolve.diagnostics_bytes) == warned
    assert (of_resolve.output_bytes, of_resolve.reports) == (b"", [])


def test_a_resolved_database_has_the_warnings_of_its_opening(tmp_path, monkeypatch):
    monkeypatch.setenv("BLASTDB", str(tmp_path))
    monkeypatch.setenv("NCBI_CONFIG_PATH", engine_file("blastdbcmd/in"))
    database = pylosat.Database(engine_file("seqdb/db/prot_v5"))
    search = pylosat.Search("blastp", taxids="9606")
    resolved = search.resolve(database)
    run = search.run(pylosat.Sequences.from_text(f">q\n{PROTEIN}\n"), database)
    assert resolved.diagnostics_bytes == run.diagnostics_bytes != b""
    assert resolved.diagnostics == run.diagnostics
    assert resolved.files == pylosat.Search("blastp").resolve(database).files


def test_a_database_resolves_for_every_kind_of_query(losat):
    # The options of psiblast's alignment query, which its parser takes with `-in_msa` only; and a
    # dry run, whose search opens no database.
    database = pylosat.Database(engine_file("db_search/paja"))
    metadata = json.loads(losat("blastdbcmd", "-db", database.name, "-metadata")[0])
    for words in (
        ["-msa_master_idx", "2"],
        ["-msa_master_idx=2"],
        ["-ignore_msa_master"],
        ["-dryrun"],
    ):
        resolved = pylosat.Search.from_argv("psiblast", words).resolve(database)
        assert (resolved.name, resolved.volumes) == (database.name, (database.name,))
        assert list(resolved.files) == metadata["files"]
        assert resolved.diagnostics_bytes == b""
    # An option that no search of a database takes.
    with pytest.raises(pylosat.ArgumentError, match="subject_loc"):
        pylosat.Search("blastp", subject_loc="1-2").resolve(database)


def test_only_a_database_resolves():
    search = pylosat.Search("blastp")
    name = engine_file("seqdb/db/prot_v5")
    for wrong in (name, Path(name), None, pylosat.Sequences.from_text(FASTA_TEXT)):
        with pytest.raises(TypeError, match="resolve takes a Database, not"):
            search.resolve(wrong)
