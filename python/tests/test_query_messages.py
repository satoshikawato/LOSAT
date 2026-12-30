"""The search messages of the queries: as values, the warnings that the command line writes."""

from __future__ import annotations

import dataclasses
import pickle

import pylosat
import pytest
from conftest import FASTA
from pylosat import QueryMessage, Search, SearchError, Sequences

# Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1), and a DNA that encodes its
# first 20.
PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSG"
DNA = "ATGAAAACCGCGTATATTGCGAAACAGCGCCAGATTAGCTTTGTGAAAAGCCATTTTAGC"
OTHER_PROTEIN = "WCWCWCWCWCHHHHHWCWCWCWCWCHHHHHWCWCWCWCWCHHHHH"

# By program: a query, the letter that stands for an unknown one, and a subject.
PROGRAMS = {
    "blastn": (DNA, "N", DNA),
    "blastp": (PROTEIN, "X", PROTEIN),
    "blastx": (DNA, "N", PROTEIN),
    "tblastn": (PROTEIN, "X", DNA),
    "tblastx": (DNA, "N", DNA),
}


def fasta_of(*records: str) -> str:
    return "".join(f">r{number} t\n{letters}\n" for number, letters in enumerate(records))


def warnings(program: str, messages: list[QueryMessage]) -> list[str]:
    """`messages` as the command line's warnings write them: one per query and round."""
    lines: dict[tuple[int, int], str] = {}
    for message in messages:
        assert message.severity == "Warning"
        label = f"Warning: [{program}] Query_{message.q_idx + 1} r{message.q_idx} t: "
        place = (message.q_idx, message.round)
        lines[place] = lines.get(place, label) + f"{message.text} "
    return list(lines.values())


def query_warnings(program: str, stderr: bytes) -> list[str]:
    """The lines of `stderr` that name a query."""
    lines = stderr.decode().splitlines()
    return [line for line in lines if line.startswith(f"Warning: [{program}] Query_")]


@pytest.fixture
def files(tmp_path):
    """Writes a query and a subject: their names, and the inputs of the library."""

    def write(query: str, subject: str):
        paths = tmp_path / "query.fa", tmp_path / "subject.fa"
        for path, text in zip(paths, (query, subject)):
            path.write_text(text)
        return [str(path) for path in paths], [Sequences.from_fasta(path) for path in paths]

    return write


@pytest.mark.parametrize("program", PROGRAMS)
def test_the_messages_are_the_command_line_s_warnings(program, files, command_line):
    letters, unknown, subject = PROGRAMS[program]
    queries = [letters, unknown * 60, "", letters]
    searched = [True, False, False, True]
    # The queries with a message. NCBI has none for a translated query of N beside a valid one.
    with_messages = [2] if program in ("blastx", "tblastx") else [1, 2]
    if unknown == "X":
        queries.append(f"O{letters}")
        searched.append(True)
        with_messages.append(4)
    names, inputs = files(fasta_of(*queries), fasta_of(subject))
    _, stderr = command_line(program, *names, ["-outfmt", "6"])
    expected = query_warnings(program, stderr)
    assert len(expected) == len(with_messages)
    search = Search(program)
    first = search.run(*inputs)
    for outfmt in ((), "0", "5", "6", "11", ("5", "6")):
        outcome = search.run(*inputs, outfmt=outfmt)
        assert warnings(program, outcome.query_messages) == expected, outfmt
        assert outcome.query_messages == first.query_messages, outfmt
    assert [stats is not None for stats in first.query_stats] == searched
    of_queries = [first.messages_of(query) for query in first.queries()]
    assert [q_idx for q_idx, found in enumerate(of_queries) if found] == with_messages
    assert [message for found in of_queries for message in found] == first.query_messages
    assert all(message.round == 1 for message in first.query_messages)
    [batch] = search.batches(*inputs)
    assert batch.query_messages == first.query_messages


def test_a_query_that_was_not_searched_differs_from_one_without_hits(files):
    _, inputs = files(fasta_of(PROTEIN, OTHER_PROTEIN, "X" * 60), fasta_of(PROTEIN))
    outcome = Search("blastp", evalue=1e-5).run(*inputs)
    hit, no_hits, not_searched = outcome.queries()
    assert hit.stats is not None and len(hit.hsps) == 1 and outcome.messages_of(hit) == []
    assert no_hits.stats is not None and len(no_hits.hsps) == 0
    assert outcome.messages_of(no_hits) == []
    assert not_searched.stats is None and len(not_searched.hsps) == 0
    [message] = outcome.messages_of(not_searched)
    assert (message.q_idx, message.round) == (2, 1)
    assert message.text in outcome.diagnostics


def test_the_messages_of_a_later_batch_count_the_queries_of_the_inputs(files, command_line):
    # A query of 10,000 letters fills a blastp batch.
    long = PROTEIN * 200
    names, inputs = files(fasta_of(f"O{long}", "X" * 60, PROTEIN, ""), fasta_of(PROTEIN))
    _, stderr = command_line("blastp", *names, ["-outfmt", "6"])
    search = Search("blastp")
    batches = list(search.batches(*inputs))
    assert [batch.query_indices for batch in batches] == [range(1), range(1, 4)]
    messages = [message for batch in batches for message in batch.query_messages]
    assert [message.q_idx for message in messages] == [0, 1, 3]
    assert warnings("blastp", messages) == query_warnings("blastp", stderr)
    for batch in batches:
        of_queries = [batch.messages_of(query) for query in batch.queries()]
        assert [message for found in of_queries for message in found] == batch.query_messages
        assert [len(found) for found in of_queries] == ([1] if len(of_queries) == 1 else [1, 0, 1])
    assert search.run(*inputs).query_messages == messages
    assert search.run(*inputs, outfmt="6").query_messages == messages


def rounds_queries(with_o: int = 0) -> str:
    """Two queries of psiblast with two rounds against `ROUNDS_SUBJECT`: `with_o` with an `O` for its
    first letter."""
    text = (FASTA / "outfmt0" / "e2e_many_query.faa").read_text()
    letters = "".join(text.split(">")[1].splitlines()[1:])
    return fasta_of(*(f"O{letters[1:]}" if query == with_o else letters for query in range(2)))


ROUNDS_SUBJECT = "outfmt0/e2e_many_subject.faa"


def test_each_round_of_psiblast_has_its_messages(files):
    _, inputs = files(rounds_queries(), (FASTA / ROUNDS_SUBJECT).read_text())
    search = Search("psiblast", num_iterations=2)
    outcome = search.run(*inputs)
    first, second = outcome.queries()
    # The O in both rounds, and from round 2 the message of the PSSM's set-up.
    assert len(first.rounds()) == len(second.rounds()) == 2
    for query, counts in ((first, [1, 2]), (second, [0, 1])):
        by_round = [outcome.messages_of(part) for part in query.rounds()]
        assert [len(found) for found in by_round] == counts
        for part, found in zip(query.rounds(), by_round):
            assert all((m.q_idx, m.round) == (query.q_idx, part.round) for m in found)
        assert [message for found in by_round for message in found] == outcome.messages_of(query)
    assert outcome.messages_of(first) + outcome.messages_of(second) == outcome.query_messages
    batches = list(search.batches(*inputs))
    assert [batch.query_messages for batch in batches] == [
        outcome.messages_of(first),
        outcome.messages_of(second),
    ]


def test_an_error_of_a_later_batch_carries_the_messages_before_it(files, losat_exit):
    # The reader refuses the record of the second batch; the first one's query has no valid letter.
    names, inputs = files(fasta_of("X" * 10_000, "ACGTAC%%%%"), fasta_of(PROTEIN))
    words = ("-query", names[0], "-subject", names[1], "-outfmt", "6")
    status, _, stderr = losat_exit("blastp", *words)
    assert status != 0
    [expected] = query_warnings("blastp", stderr)
    search = Search("blastp")
    for outfmt in ((), "6", ("5", "0")):
        with pytest.raises(SearchError) as raised:
            search.run(*inputs, outfmt=outfmt)
        assert warnings("blastp", raised.value.query_messages) == [expected], outfmt
        copy = pickle.loads(pickle.dumps(raised.value))
        assert copy.query_messages == raised.value.query_messages
    # The batch before gave its message; the step that fails had none.
    batches = search.batches(*inputs)
    assert warnings("blastp", next(batches).query_messages) == [expected]
    with pytest.raises(SearchError) as raised:
        next(batches)
    assert raised.value.query_messages == []


def test_an_error_after_a_batchs_own_messages_carries_them(files, losat_exit, tmp_path):
    # Each query saves its PSSM before its second round. The second one's cannot be written, as a
    # directory has its name: that ends the run, after the message of the query's first round (its
    # `O`), and the first query's batch has ended.
    names, inputs = files(rounds_queries(with_o=1), (FASTA / ROUNDS_SUBJECT).read_text())

    def pssms(name: str) -> str:
        (tmp_path / f"{name}.2").mkdir()
        return str(tmp_path / name)

    options = ("-num_iterations", "3", "-save_each_pssm", "-out_pssm")
    words = ("-query", names[0], "-subject", names[1], "-outfmt", "6", *options)
    status, _, stderr = losat_exit("psiblast", *words, pssms("command_line"))
    assert status != 0
    expected = query_warnings("psiblast", stderr)

    def search(name: str) -> Search:
        return Search.from_argv("psiblast", [*options, pssms(name)])

    for name, outfmt in (("typed", ()), ("report", "6")):
        with pytest.raises(SearchError) as raised:
            search(name).run(*inputs, outfmt=outfmt)
        assert warnings("psiblast", raised.value.query_messages) == expected, name
    batches = search("batches").batches(*inputs)
    first = next(batches)
    with pytest.raises(SearchError) as raised:
        next(batches)
    of_step = raised.value.query_messages
    assert {message.q_idx for message in first.query_messages} == {0}
    assert {message.q_idx for message in of_step} == {1}
    assert warnings("psiblast", first.query_messages + of_step) == expected


def test_calls_without_messages_have_an_empty_list(files, tmp_path):
    _, inputs = files(fasta_of("X" * 10_000, "ACGTAC%%%%"), fasta_of(PROTEIN))
    search = Search("blastp")
    with pytest.raises(SearchError) as in_a_file:
        search.run_to_file(*inputs, outfmt="6", path=tmp_path / "report.tsv")
    # The message is in the diagnostics.
    assert b"Query_1 r0 t: " in in_a_file.value.diagnostics_bytes
    with pytest.raises(pylosat.InputError) as unread:
        search.run(Sequences.from_fasta(tmp_path / "none.faa"), inputs[1])
    with pytest.raises(pylosat.ArgumentError) as refused:
        Search.from_argv("blastp", ["-evalue"])
    with pytest.raises(pylosat.LosatError) as of_a_tool:
        pylosat.makeblastdb("-in", str(tmp_path / "none.faa"), "-dbtype", "prot")
    for raised in (in_a_file, unread, refused, of_a_tool):
        assert raised.value.query_messages == []


def test_a_message_is_a_value(files):
    _, inputs = files(fasta_of("X" * 60), fasta_of(PROTEIN))
    outcome = Search("blastp").run(*inputs)
    [message] = outcome.query_messages
    assert type(message.text) is str and message.text
    assert message == QueryMessage(0, 1, "Warning", message.text)
    assert pickle.loads(pickle.dumps(outcome)) == outcome
    with pytest.raises(dataclasses.FrozenInstanceError):
        message.text = ""  # type: ignore[misc]
