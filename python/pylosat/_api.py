"""The Python side of the binding: the shapes of `losat::api`, in Python's terms.

Nothing here computes a BLAST value or formats one
(docs/product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md): options become the command line's
words, and results are what the engine returned.
"""

from __future__ import annotations

import builtins
import codecs
import functools
import io
import numbers
import operator
import os
from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Generic, Literal, Protocol, TypeVar, overload

from . import _pylosat
from ._pylosat import HspTable, Records, SearchError, TableRow

if TYPE_CHECKING:
    from typing_extensions import Self, Unpack

    from ._options import (
        BlastnOptions,
        BlastpOptions,
        BlastxOptions,
        DeltablastOptions,
        PsiblastOptions,
        RpsblastOptions,
        RpstblastnOptions,
        TblastnOptions,
        TblastxOptions,
    )

PROGRAMS = (
    "blastn", "blastp", "blastx", "tblastn", "tblastx", "psiblast", "deltablast", "rpsblast",
    "rpstblastn",
)
"""The search programs, by their command-line names."""


@dataclass(frozen=True)
class Parameter:
    """One option of a program, as the command line defines it."""

    name: str
    """The keyword argument of `Search` (`evalue`)."""
    flag: str
    """The command line's flag (`-evalue`)."""
    help: str
    takes_value: bool
    value_kind: str
    """`flag`, `boolean`, `integer`, `real`, `path` or `text`."""
    default: str | None
    """The default of NCBI's argument reader (its XML); `None` for an option without one, whatever its
    help says."""
    choices: tuple[str, ...]
    """The values that NCBI's argument reader accepts, when it lists them; none for a flag."""


@dataclass(frozen=True)
class Description:
    """The options of a program and the genetic codes that its argument reader accepts."""

    program: str
    parameters: tuple[Parameter, ...]
    query_gencodes: tuple[int, ...]
    subject_gencodes: tuple[int, ...]


@functools.cache
def describe(program: str) -> Description:
    """The options of `program`, read from the engine's own table of arguments."""
    rows, query_gencodes, subject_gencodes = _pylosat.describe(program)
    parameters = tuple(
        Parameter(flag.lstrip("-"), flag, help_text, takes_value, kind, default, tuple(choices))
        for flag, help_text, takes_value, kind, default, choices in rows
    )
    return Description(program, parameters, tuple(query_gencodes), tuple(subject_gencodes))


def _words(parameter: Parameter, value: object) -> list[str]:
    """The command line's words for one option."""
    kind = parameter.value_kind
    if kind in ("flag", "boolean"):
        if not isinstance(value, bool):
            raise TypeError(f"{parameter.name} takes a bool, not {value!r}")
        if kind == "boolean":
            return [parameter.flag, "true" if value else "false"]
        return [parameter.flag] if value else []
    if kind in ("integer", "real"):
        if isinstance(value, bool) or not isinstance(value, numbers.Real):
            raise TypeError(f"{parameter.name} takes a number, not {value!r}")
        if kind == "integer":
            return [parameter.flag, str(operator.index(value))]  # type: ignore[arg-type]
        return [parameter.flag, repr(float(value))]
    if kind == "path":
        return [parameter.flag, os.fspath(value)]  # type: ignore[call-overload]
    if not isinstance(value, str):
        raise TypeError(f"{parameter.name} takes a str, not {value!r}")
    return [parameter.flag, value]


@dataclass(frozen=True)
class Sequences:
    """A FASTA input of a search.

    The search reads it with the command line's reader, by the rules of its program. Use one of
    the constructors: a path and a sequence are never the same argument.
    """

    _source: bytes | str = field(repr=False)
    """The FASTA bytes, or the name of a file."""
    name: str | None = None
    """What the reports show as the file's name (`-query`, `-subject`)."""

    @classmethod
    def from_fasta(cls, path: str | os.PathLike[str], *, name: str | None = None) -> Self:
        """The FASTA file `path`, read when a search starts.

        A file named `.gz`, `.bz2` or `.zst` is inflated, as on the command line. The reports show
        `name`, by default the path.
        """
        path = os.fspath(path)
        return cls(path, path if name is None else name)

    @classmethod
    def from_text(cls, text: str | bytes, *, name: str | None = None) -> Self:
        """The FASTA text itself."""
        return cls(text.encode() if isinstance(text, str) else bytes(text), name)

    @classmethod
    def from_pairs(cls, pairs: Iterable[tuple[str, str]], *, name: str | None = None) -> Self:
        """Records of `(title, sequence)`, as the FASTA file `>title` and `sequence` lines."""
        lines = []
        for title, sequence in pairs:
            if any(line_end in title + sequence for line_end in "\r\n"):
                raise ValueError(f"a line end in the record {title!r}")
            lines.append(f">{title}\n{sequence}\n")
        return cls("".join(lines).encode(), name)

    def _named(self, default_name: str) -> tuple[bytes | str, str]:
        return self._source, default_name if self.name is None else self.name


@dataclass(frozen=True)
class Database:
    """A BLAST database as the subject of a search: the value of `-db`.

    The search opens it by its name, one or more space-separated names, and finds it as the
    command line finds it (`BLASTDB`, `.ncbirc`).
    """

    name: str

    def __post_init__(self) -> None:
        object.__setattr__(self, "name", os.fspath(self.name))


@dataclass(frozen=True)
class Pssm:
    """A PSSM file as the query of a search: the value of `-in_pssm` of psiblast and tblastn.

    The search reads the file as the command line reads it (psiblast's checkpoint file, as
    `out_pssm` writes it); its one query is the PSSM's sequence, query 0 of the results.
    """

    path: str

    @classmethod
    def from_file(cls, path: str | os.PathLike[str]) -> Self:
        """The PSSM file `path`, read when a search starts."""
        return cls(os.fspath(path))

    def __post_init__(self) -> None:
        object.__setattr__(self, "path", os.fspath(self.path))


@dataclass(frozen=True)
class Alignment:
    """An alignment file as the query of a search: the value of `-in_msa` of psiblast.

    The search reads the file as the command line reads it and makes the query's PSSM from it, as
    NCBI BLAST+ does; its one query is the alignment's master, query 0 of the results. The master
    is the first row, or the row that the search's `msa_master_idx` names; `ignore_msa_master`
    builds the PSSM without counting it. The two options need an `Alignment` as the query.
    """

    path: str

    @classmethod
    def from_file(cls, path: str | os.PathLike[str]) -> Self:
        """The alignment file `path`, read when a search starts."""
        return cls(os.fspath(path))

    def __post_init__(self) -> None:
        object.__setattr__(self, "path", os.fspath(self.path))


def _query(query: Sequences | Records | Pssm | Alignment) -> _pylosat._Query:
    if isinstance(query, Records):
        return _records(query, "query")
    if isinstance(query, Pssm):
        return query.path
    if isinstance(query, Alignment):
        return {"alignment": query.path}
    if not isinstance(query, Sequences):
        raise TypeError(
            "the query is a Sequences (from_fasta, from_text or from_pairs), the query of a "
            f"Search.read, a Pssm (from_file) or an Alignment (from_file), not {query!r}"
        )
    return _input(query, "query")


def _pattern(pattern: bytes | str | os.PathLike[str] | None) -> bytes | None:
    """The bytes of psiblast's PHI-BLAST pattern file: `pattern` itself, or the file it names."""
    if pattern is None or isinstance(pattern, bytes):
        return pattern
    with open(pattern, "rb") as file:
        return file.read()


def _input(sequences: Sequences, role: str) -> tuple[bytes | str, str]:
    if not isinstance(sequences, Sequences):
        raise TypeError(
            f"the {role} is a Sequences (from_fasta, from_text or from_pairs), "
            f"not {sequences!r}"
        )
    return sequences._named(role)


def _records(records: Records, role: str) -> Records:
    if records.role != role:
        raise ValueError(f"these are the {records.role} records of a Search.read, not its {role}")
    return records


def _subject(subject: Sequences | Records | Database) -> _pylosat._Subject:
    if isinstance(subject, Records):
        return _records(subject, "subject")
    if isinstance(subject, Database):
        return None, subject.name
    if not isinstance(subject, Sequences):
        raise TypeError(
            "the subject is a Sequences (from_fasta, from_text or from_pairs), the subject of a "
            f"Search.read or a Database, not {subject!r}"
        )
    return _input(subject, "subject")


class ByteSink(Protocol):
    """What `Search.run_into` writes to: a file object opened in binary mode, or any object whose
    `write` takes bytes and returns how many it took, or `None`."""

    def write(self, data: bytes, /) -> int | None: ...


def _check_output(output: object) -> None:
    """Refuses, before the search, an object that cannot take the bytes of a report."""
    if not callable(getattr(output, "write", None)):
        raise TypeError(
            "run_into writes to a file-like object opened in binary mode, "
            f"not to {output!r}; run_to_file writes to a path"
        )
    # Text that is no `TextIOBase`: the writers of `codecs`, and wrappers (`tempfile`'s) by their
    # `encoding`, which a binary object can have too (Werkzeug's `ResponseStream`, "wb+").
    if isinstance(output, (io.TextIOBase, codecs.StreamWriter, codecs.StreamReaderWriter)) or (
        hasattr(output, "encoding") and "b" not in str(getattr(output, "mode", ""))
    ):
        raise TypeError("run_into writes bytes: open the output in binary mode")
    writable = getattr(output, "writable", None)
    if callable(writable) and not writable():
        raise io.UnsupportedOperation("the output of run_into is not writable")


@dataclass(frozen=True)
class QueryStats:
    """The statistics of one query (NCBI's `CBlastAncillaryData`): what fixed its E-values."""

    eff_space: int
    """The effective search space, in protein letters where a side is translated."""
    hsp_len: int
    """The length adjustment."""
    lambda_: float
    """Karlin-Altschul lambda."""
    kappa: float
    """Karlin-Altschul K."""
    entropy: float
    """Karlin-Altschul H."""


def _stats(rows: Iterable[tuple[int, int, float, float, float] | None]) -> list[QueryStats | None]:
    return [None if row is None else QueryStats(*row) for row in rows]


@dataclass(frozen=True)
class QueryRounds:
    """The rounds of one query: the rounds of psiblast and deltablast (`num_iterations` other than 1),
    one round for the other searches."""

    stats: list[QueryStats | None]
    """The statistics of each round, round 1 first: what fixed the E-values of the HSPs of that round
    (`Hsp.round`). The first is the query's `query_stats` entry."""
    converged: bool
    """Whether the rounds converged (NCBI's `Search has CONVERGED!`); false without rounds."""


_RoundsRow = tuple[list[tuple[int, int, float, float, float] | None], bool]


def _rounds(rows: Iterable[_RoundsRow]) -> list[QueryRounds]:
    return [QueryRounds(_stats(stats), converged) for stats, converged in rows]


@dataclass(frozen=True)
class QueryMessage:
    """A message that the search keeps with one query's result (NCBI's `TQueryMessages`): why the
    query was not searched, or what the search changed for it.

    The command line writes the messages of a query as one warning, `Warning: [PROGRAM] ID TITLE: `
    and each text with a space after it, and outfmt 5 and 13 to 16 show the same texts for the
    query. A structured report writes no such warning; the messages are here all the same.
    """

    q_idx: int
    """0-based index of the query record in the inputs, as `Hsp.q_idx`."""
    round: int
    """The round whose result has the message, as `Hsp.round`: psiblast gives a query's messages
    again in each round, deltablast in round 1 only. 1 in a search without rounds."""
    severity: Literal["Warning", "Error"]
    """`"Warning"` in every result of LOSAT, as NCBI ends the search at an error, or LOSAT refuses
    it."""
    text: str
    """The text, in the words of LOSAT's warning, without the query's id."""


def _messages_of(messages: list[QueryMessage], query: QueryHits) -> list[QueryMessage]:
    """Those of `query` in `messages`, which are by query and round: of its round, or of all."""
    if query.round is None:
        start = bisect_left(messages, query.q_idx, key=lambda message: message.q_idx)
        end = bisect_right(messages, query.q_idx, start, key=lambda message: message.q_idx)
    else:
        place = (query.q_idx, query.round)
        start = bisect_left(messages, place, key=lambda message: (message.q_idx, message.round))
        end = bisect_right(
            messages, place, start, key=lambda message: (message.q_idx, message.round)
        )
    return messages[start:end]


@dataclass(frozen=True)
class SubjectHits:
    """The consecutive HSPs of one query against one subject in one round (`QueryHits.subjects`):
    with `phi_pattern`, round 1 gives a subject one entry for each pattern occurrence that found
    it."""

    q_idx: int
    s_idx: int
    hsps: HspTable
    round: int = 1
    """The round of the HSPs (`Hsp.round`): 1 in a search without rounds."""
    row: TableRow | None = None
    """The values of the subject's row in NCBI's description table of this query and round (the
    columns Max Score, Total Score, Query Cover, E value and Per. Ident; `-outfmt 0 -sorthits`
    writes them as Score (Bits), Total Score, Query cover, E Value and Max Ident), where the
    search was asked for them (`subject_rows=True` of `Search.run` and `Search.batches`): those of
    the table that `-outfmt 0 -sorthits` of the search writes, made by the search from the hit
    list of these HSPs, whatever `outfmt` and `num_descriptions` are. In blastn, blastp, blastx,
    tblastn and tblastx, `sorthits` and `sorthsps` of the search choose which of two HSPs of one
    bit score the row shows. Subjects that the table shows in one row each have that row's values,
    whatever `outfmt` is: those whose HSPs follow each other in the order in which the table reads
    them (the search's, or that of `sorthits` and `sorthsps`), and whose Seq-align ids NCBI BLAST+
    takes for one sequence (copies of one record in two databases, or `gb|X00001|` and
    `gb|X00001.1|`). In blastn, blastp, blastx, rpsblast, rpstblastn, tblastn and tblastx, only copies of
    one database record that follow each other share a row: `gb|X00001|` and `gb|X00001.1|`, and
    two subject records, each have a row of their own. A subject whose HSPs are in more than one
    row has the first of them. The tables of psiblast, deltablast, rpsblast and rpstblastn have no
    such columns, and their reports sort nothing (`sorthits` and `sorthsps` change no order): of two
    HSPs of one bit score the row shows the first in the hit list's order, and a subject of each
    round of psiblast or deltablast has the values of that round's HSPs.
    `percent_identity` is of the Seq-align's identities, which in rpsblast and rpstblastn leave out
    the masked letters of the query that `Hsp.num_ident` counts. The PHI-BLAST round of a
    `phi_pattern` search (round 1) has a table per pattern occurrence, and a subject the values of
    its occurrence's table (`Hsp.occurrence`), also where `outfmt` 0 writes `No hits found` and no
    table because the query's first occurrence has no hits. In that round `percent_identity` is 0:
    NCBI's PHI-BLAST search counts no identities for the table to read (the `Hsp`s count those of
    the alignment).

    Query Cover is the table's: in percent of the query record's length (the report's `Length=`
    line; for a query id repeated under `parse_deflines`, its first record's), not of the
    `query_loc` range that `qcovs` and `Hsp.query_length` take; rounded to a whole percent, 99
    where that is above 100. It is `None` (its text `N/A`) for a query record without letters,
    which the PHI-BLAST round names where such records come before the query it searched. The
    `qcovs` column adds 0.5 below 99 only, so a cover from 99.5 % to below 100 % is 100 here and 99
    there. Where the table shows in one row subjects whose Seq-ids match but which are not one
    FASTA id (subject records read with `parse_deflines`, such as `emb||X` and `gb||X`, outside
    blastn, blastp, blastx, tblastn and tblastx), each of them has that row's values, with the cover of the
    HSPs of all of them, where `qcovs` gives that cover on the rows of the first and `N/A` on those
    of the later ones.

    `None`: where the search was not asked for them, and where NCBI's table has no row for the
    subject, as its read of the subject's HSPs throws (BLASTX's and TBLASTN's HSP whose row is
    empty or starts with a gap, TBLASTN's HSP whose Std-segs have no accurate lengths, BLASTN's
    gapped HSP whose query row lies left of the record)."""


@dataclass(frozen=True)
class QueryHits:
    """The results of one query: of all its rounds, or of one (`rounds`)."""

    q_idx: int
    stats: QueryStats | None
    """The query's statistics (with the rounds of psiblast or deltablast round 1's); in the view of
    one round, that round's."""
    hsps: HspTable
    round: int | None = None
    """`None` for the HSPs of all the query's rounds, the round in the view of one round."""
    _round_stats: list[QueryStats | None] = field(default_factory=list, repr=False)
    """The statistics of the rounds of the view, from its first round (`rounds`)."""

    def subjects(self) -> list[SubjectHits]:
        """Consecutive HSPs of this query grouped by subject and round (and pattern occurrence),
        in hit-list order.

        With the rounds of `psiblast` or `deltablast`, a subject found again in a later round comes
        back as another entry (`round`). With `phi_pattern`, round 1 lists each pattern occurrence's
        hits in turn (`Hsp.occurrence`), so a subject found for several occurrences comes back as
        one entry for each.

        In `deltablast` with subject sequences (not a `Database`), round 1 has the subjects in the
        order of the input, as its reports do, not the best first.
        """
        return [
            SubjectHits(self.q_idx, s_idx, hsps, round, row)
            for s_idx, round, hsps, row in self.hsps._subjects()
        ]

    def subject(self, s_idx: int) -> SubjectHits | None:
        """The first entry from `subjects()` for subject `s_idx`, or `None` if it has no HSPs.

        With the rounds of `psiblast` or `deltablast`, its round is the first round in this view
        with hits for `s_idx`. With `phi_pattern`, round 1 can list `s_idx` in several entries; when
        its round is 1, this one holds the HSPs of the first pattern occurrence that found it.
        """
        return next((hits for hits in self.subjects() if hits.s_idx == s_idx), None)

    def rounds(self) -> list[QueryHits]:
        """The results of each round of this query, round 1 first, each with its HSPs and its
        statistics: one for a search without rounds. The view of one round gives itself."""
        first = 1 if self.round is None else self.round
        return [
            QueryHits(
                self.q_idx, stats, self.hsps._round(first + offset), first + offset, [stats]
            )
            for offset, stats in enumerate(self._round_stats)
        ]


def _query_hits(
    hsps: HspTable, q_idx: int, stats: QueryStats | None, rounds: QueryRounds | None
) -> QueryHits:
    return QueryHits(
        q_idx, stats, hsps._query(q_idx), None, [] if rounds is None else rounds.stats
    )


@dataclass(frozen=True)
class Report:
    """One report: the bytes that the command line writes to `-out` for this `-outfmt`."""

    outfmt: str
    bytes: bytes = field(repr=False)
    spans: list[slice | None] = field(repr=False)
    """By `Hsp.index`: the HSP's row or section in `bytes`, if this report shows it."""
    subject_headings: list[slice | None] = field(repr=False)
    """By `Hsp.index`: the heading of the HSP's subject in `bytes`, in the pairwise format."""

    @property
    def text(self) -> str:
        """The report as text. Raises `UnicodeDecodeError` for a title that is not UTF-8."""
        return self.bytes.decode()


@dataclass(frozen=True)
class Outcome:
    """What a search returned."""

    reports: list[Report]
    """One report per requested format, in the requested order."""
    hsps: HspTable
    """The final hit list, one row per HSP; its columns are those of `columns=`."""
    query_stats: list[QueryStats | None] = field(repr=False)
    """By query record; `None` for a query that has no statistics. With the rounds of psiblast or
    deltablast, round 1's (`rounds`)."""
    rounds: list[QueryRounds] = field(repr=False)
    """By query record: the statistics of each of its rounds and whether they converged."""
    query_messages: list[QueryMessage] = field(repr=False)
    """The search messages of the queries, by query and round, those of one query and round in the
    order of its warning (`messages_of` gives them); from the search that `hsps` come from,
    whichever formats were asked for (a call of outfmt 5 alone can have others with a database and
    `parse_deflines`, where a query repeats the id of one in an earlier query batch). A warning
    that belongs to no query (of the reader, an option or the database) is in `diagnostics` only.
    The pattern round of a `phi_pattern` search writes its queries' messages in the report (outfmt 0
    to 4, 6, 7 and 10), not in `diagnostics`; they are here all the same.

    With `query_stats` they tell a query that was not searched from one searched without a hit: the
    first has no statistics (`None`), and its message, where NCBI has one, says why; the second has
    statistics. A message alone does not tell it: a query that was searched can have one too (an `O`
    that the search replaced by `X`). Two cases of a completed search have neither statistics nor a
    message: a translated query without a valid frame (all `N`, shorter than 3 letters, or masked
    whole) in a query batch that has a query to search, and a query that ends two letters or more
    before its `query_loc` interval starts. rpsblast and rpstblastn against a profile
    database of several volumes (such as CDD) have no message of any query, as NCBI's write none
    there."""
    diagnostics_bytes: bytes
    """What the command line writes to its standard error for this search: its bytes."""

    @property
    def diagnostics(self) -> str:
        """`diagnostics_bytes` as text, with one U+FFFD per maximal ill-formed subpart (a byte
        that is not UTF-8, from a title read from a Latin-1 file, for example)."""
        return self.diagnostics_bytes.decode("utf-8", "replace")

    def queries(self) -> list[QueryHits]:
        """The results of each query record, also of those without hits."""
        return [
            _query_hits(self.hsps, q_idx, stats, rounds)
            for q_idx, (stats, rounds) in enumerate(zip(self.query_stats, self.rounds))
        ]

    def query(self, q_idx: int) -> QueryHits:
        """The results of query record `q_idx`."""
        return _query_hits(self.hsps, q_idx, self.query_stats[q_idx], self.rounds[q_idx])

    def messages_of(self, query: QueryHits) -> list[QueryMessage]:
        """The search messages of a query of this outcome (`query_messages`): of all its rounds, or
        of the round that `query` shows (`QueryHits.rounds`). Empty for a query without messages. The
        query is found by `q_idx` and `round`, so the view of another search gives the messages that
        this one has at that place."""
        return _messages_of(self.query_messages, query)


_QueryRecords = TypeVar("_QueryRecords", bound="Records | None", covariant=True)
_SubjectRecords = TypeVar("_SubjectRecords", bound="Records | None", covariant=True)


@dataclass(frozen=True)
class InputRecords(Generic[_QueryRecords, _SubjectRecords]):
    """The records of a search's FASTA inputs, read once (`Search.read`)."""

    query: _QueryRecords
    """The query records, to give to a search as its query; `None` if no query was given."""
    subject: _SubjectRecords
    """The subject records, to give to a search as its subject; `None` if no subject was given."""
    query_error: SearchError | None
    """The reader's error on the query record after the last one of `query`, if it met one: what a
    search of the records raises too, in the query batch that reaches that record."""
    query_error_warnings_bytes: bytes
    """The reader's messages about the record of `query_error`: their bytes."""

    @property
    def query_error_warnings(self) -> str:
        """`query_error_warnings_bytes` as text, with one U+FFFD per maximal ill-formed subpart."""
        return self.query_error_warnings_bytes.decode("utf-8", "replace")


def _formats(outfmt: str | Sequence[str]) -> list[str]:
    return [outfmt] if isinstance(outfmt, str) else list(outfmt)


def _columns(
    columns: Sequence[str] | None, formats: list[str]
) -> _pylosat.TableColumns | None:
    """The columns asked for, checked before any input is read."""
    if columns is None:
        return None
    if isinstance(columns, (str, bytes)):
        raise TypeError(f"columns takes a list of names, such as ['evalue'], not {columns!r}")
    return _pylosat.TableColumns(list(columns), formats)


def _outcome(row: _pylosat._OutcomeRow) -> Outcome:
    reports, hsps, stats, rounds, messages, diagnostics = row
    return Outcome(
        [Report(*report) for report in reports],
        hsps,
        _stats(stats),
        _rounds(rounds),
        messages,
        diagnostics,
    )


@dataclass(frozen=True)
class FileOutcome:
    """What `run_to_file` or `run_into` of `Search` or `Session` returned; the report is in its file,
    or in the caller's object."""

    diagnostics_bytes: bytes
    """What the command line writes to its standard error for this search: its bytes."""

    @property
    def diagnostics(self) -> str:
        """`diagnostics_bytes` as text, with one U+FFFD per maximal ill-formed subpart (a byte
        that is not UTF-8, from a title read from a Latin-1 file, for example)."""
        return self.diagnostics_bytes.decode("utf-8", "replace")


@dataclass(frozen=True)
class Batch:
    """The results of one of NCBI's query batches."""

    query_indices: range
    """The query records of the batch."""
    hsps: HspTable
    """The batch's HSPs. `q_idx` and `index` count as in the whole search."""
    query_stats: list[QueryStats | None] = field(repr=False)
    """One entry per query of `query_indices`."""
    rounds: list[QueryRounds] = field(repr=False)
    """One entry per query of `query_indices`, as in `Outcome.rounds`."""
    query_messages: list[QueryMessage] = field(repr=False)
    """The search messages of the batch's queries, as in `Outcome.query_messages`; `q_idx` counts in
    the inputs."""
    diagnostics_bytes: bytes
    """What the command line writes to its standard error for this batch: its bytes."""

    @property
    def diagnostics(self) -> str:
        """`diagnostics_bytes` as text, with one U+FFFD per maximal ill-formed subpart."""
        return self.diagnostics_bytes.decode("utf-8", "replace")

    def queries(self) -> list[QueryHits]:
        """The results of each query of the batch."""
        return [
            _query_hits(self.hsps, q_idx, stats, rounds)
            for q_idx, stats, rounds in zip(self.query_indices, self.query_stats, self.rounds)
        ]

    def messages_of(self, query: QueryHits) -> list[QueryMessage]:
        """The search messages of a query of this batch, as `Outcome.messages_of`."""
        return _messages_of(self.query_messages, query)


class Batches(Iterator[Batch]):
    """A search of one query batch at a time; each step searches one batch.

    Leaving the loop stops the search, and Ctrl-C does so between two batches: its
    `KeyboardInterrupt` carries nothing, and the batches before keep their diagnostics. A step that
    fails raises `LosatError` with what the failing batch wrote before the failure in
    `diagnostics_bytes`, and its queries' messages given before it in `query_messages`; the batches
    before hold theirs in `Batch.diagnostics_bytes` and `Batch.query_messages`, so that the
    call's diagnostics up to the failure are `b"".join(b.diagnostics_bytes for b in seen) +
    error.diagnostics_bytes`. The GIL is released while a batch runs.

    Between two steps the search keeps its database open, until the last batch, a failure or the end
    of this object. The `Batches` of a `Session` has the session until then: `Session` tells what a
    call of the session meets meanwhile.
    """

    def __init__(self, running: _pylosat.Batches) -> None:
        self._running = running

    @property
    def query_count(self) -> int:
        """How many query records the inputs hold: with `Batch.query_indices`, the progress."""
        return self._running.query_count

    def __iter__(self) -> Self:
        return self

    def __next__(self) -> Batch:
        start, end, hsps, stats, rounds, messages, diagnostics = next(self._running)
        return Batch(
            range(start, end), hsps, _stats(stats), _rounds(rounds), messages, diagnostics
        )


@dataclass(frozen=True)
class ResolvedDatabase:
    """The database that a search will use (`Search.resolve`).

    Names and paths are `str` as `os.fsdecode` gives them where the file system encoding is UTF-8:
    bytes that are not UTF-8 are surrogates. So the paths open again, those that are relative
    (`BLASTDB` can name a relative directory) in the same working directory.
    """

    search_path: str
    """The directories in which the search looks for its database, in one string, in the form that
    `blastdbcmd -show_blastdb_search_path` prints: the working directory, those of `BLASTDB` and
    that of `[BLAST] BLASTDB` in the search's configuration files (`.ncbirc`, `<program>.ini`,
    `-conffile`)."""
    name: str
    """The name as the search keeps it: the value of `-db` without the white space at its ends,
    one or several names, with their directories."""
    molecule: Literal["Nucleotide", "Protein"]
    """What its sequences are."""
    volumes: tuple[str, ...]
    """The paths of its volumes without extension, each once, also those that an alias file
    names. The symbolic links in their directories are followed on Unix; a file that is a link
    keeps its name."""
    alias_files: tuple[str, ...]
    """The paths of its alias files (`.nal`, `.pal`), also those that another alias file names."""
    files: tuple[str, ...]
    """The names of its files, sorted and without their directories: the `files` of
    `blastdbcmd -metadata`. It lists the files that are there; it is no check of the files that are
    missing."""
    diagnostics_bytes: bytes
    """What the search writes to its standard error for its start and its database: its bytes."""

    @property
    def diagnostics(self) -> str:
        """`diagnostics_bytes` as text, with one U+FFFD per maximal ill-formed subpart."""
        return self.diagnostics_bytes.decode("utf-8", "replace")


class Search:
    """A program and its options, checked by the command line's argument reader (NCBI's).

    Each keyword is an option of the command line without its dash: `evalue=1e-5` is
    `-evalue 1e-5`. `describe` lists them. `-query`, `-subject`, `-db`, `-in_pssm`, `-in_msa`, `-phi_pattern`,
    `-out` and `-outfmt` are not options here: the inputs are `Sequences`, `Database`, `Pssm` (the PSSM query of
    psiblast and tblastn) and `Alignment` (the alignment query of psiblast, whose master
    `msa_master_idx` and `ignore_msa_master` choose), and psiblast's `-phi_pattern` is the `phi_pattern`
    argument of a search; the PSSM files of psiblast and deltablast (`out_pssm`, `out_ascii_pssm`) are
    written where the command line writes them. deltablast's database of conserved domains is its
    option `rpsdb` (`cdd_delta` without it), and the domain hits of its `show_domain_hits` are in the
    reports only, not in the `Hsp`s or the statistics. The search itself
    is `run`, `batches`, `run_to_file` or `run_into`; `read` reads the `Sequences` once and
    `open_session` opens a database once for many of them, and `resolve` tells which database they
    will use. `-logfile`, `-conffile` and `-dryrun` work as on the command line (`from_argv`): each
    search opens the file of `-logfile` and loads the file of `-conffile`, and `dry_run` tells a
    search that searches nothing.
    """

    __slots__ = ("_argv", "_program")

    _argv: tuple[str, ...]
    _program: str

    @overload
    def __init__(self, program: Literal["blastn"], /, **options: Unpack[BlastnOptions]) -> None: ...
    @overload
    def __init__(self, program: Literal["blastp"], /, **options: Unpack[BlastpOptions]) -> None: ...
    @overload
    def __init__(self, program: Literal["blastx"], /, **options: Unpack[BlastxOptions]) -> None: ...
    @overload
    def __init__(
        self, program: Literal["tblastn"], /, **options: Unpack[TblastnOptions]
    ) -> None: ...
    @overload
    def __init__(
        self, program: Literal["tblastx"], /, **options: Unpack[TblastxOptions]
    ) -> None: ...
    @overload
    def __init__(
        self, program: Literal["psiblast"], /, **options: Unpack[PsiblastOptions]
    ) -> None: ...
    @overload
    def __init__(
        self, program: Literal["deltablast"], /, **options: Unpack[DeltablastOptions]
    ) -> None: ...
    @overload
    def __init__(
        self, program: Literal["rpsblast"], /, **options: Unpack[RpsblastOptions]
    ) -> None: ...
    @overload
    def __init__(
        self, program: Literal["rpstblastn"], /, **options: Unpack[RpstblastnOptions]
    ) -> None: ...

    def __init__(self, program: str, /, **options: object) -> None:
        parameters = {parameter.name: parameter for parameter in describe(program).parameters}
        argv: list[str] = []
        for name, value in options.items():
            if name not in parameters:
                raise TypeError(f"{program} has no option {name}")
            argv.extend(_words(parameters[name], value))
        _pylosat.validate(program, argv)
        self._program = program
        self._argv = tuple(argv)

    @classmethod
    def from_argv(cls, program: str, argv: Iterable[str]) -> Self:
        """The search of the words after the program name on a command line."""
        argv = tuple(argv)
        _pylosat.validate(program, list(argv))
        search = cls.__new__(cls)
        search._program = program
        search._argv = argv
        return search

    @property
    def program(self) -> str:
        return self._program

    @property
    def argv(self) -> tuple[str, ...]:
        """The command line's words after the program name."""
        return self._argv

    @property
    def dry_run(self) -> bool:
        """Whether the words have `-dryrun`: a search then runs NCBI's application start (the file
        of `-logfile`, the file of `-conffile`) and checks the settings, and searches nothing.
        `run` gives an empty report per format, `run_to_file` makes no file, `run_into` writes
        nothing and `batches` gives one batch of no query; the query and subject are not read, and
        `read` gives no records."""
        return _pylosat.dry_run(self._program, list(self._argv))

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Search):
            return NotImplemented
        return (self._program, self._argv) == (other._program, other._argv)

    def __hash__(self) -> int:
        return hash((self._program, self._argv))

    def __repr__(self) -> str:
        return f"Search.from_argv({self._program!r}, {list(self._argv)!r})"

    def __reduce__(self) -> tuple[object, tuple[str, tuple[str, ...]]]:
        return (Search.from_argv, (self._program, self._argv))

    @overload
    def read(self, query: Sequences, subject: None = None) -> InputRecords[Records, None]: ...
    @overload
    def read(self, query: Sequences, subject: Sequences) -> InputRecords[Records, Records]: ...
    @overload
    def read(self, query: None = None, *, subject: Sequences) -> InputRecords[None, Records]: ...
    @overload
    def read(
        self, query: Sequences | None, subject: Sequences | None
    ) -> InputRecords[Records | None, Records | None]: ...

    def read(
        self, query: Sequences | None = None, subject: Sequences | None = None
    ) -> InputRecords[Records | None, Records | None]:
        """Reads the FASTA inputs of a search: their records, to look at or for many searches.

        `query` and `subject` of the result take the place of the `Sequences` in `run`,
        `run_to_file`, `run_into` and `batches` and in the calls of a `Session`, in any number of
        them and beside any other kind of input. The search then gives what it gives for the
        `Sequences`. They fit every `Search` of the same program and the same `parse_deflines` (and,
        for a query read with `parse_deflines`, the same `strand`); another raises `ArgumentError`,
        which names the option. Query records given as the subject, or the reverse, raise
        `ValueError`.

        With `parse_deflines`, read the query and the subject in one call: where a query has the id
        of a subject with other contents, a search of records of two calls, or of records beside
        `Sequences`, raises `SearchError` (not with `blastn`, `blastp`, `blastx`, `tblastn` and
        `tblastx`, which search such a query).

        `Records` holds a `Record` for each record, with the id that the reports write for it and
        the reader's messages about it. A subject that the reader refuses, or a file that does not
        open, raises here what the search raises. The reader's error on a query record is in
        `InputRecords.query_error`: a search raises it when it reaches that record, after the
        reports of the query batches before. An input without a record gives empty `Records` and no
        error here: a search of them ends as that of the input. The GIL is released.

        A search with `-dryrun` reads nothing: its records are none, also for another search, and it
        takes any records unchecked.
        """
        if query is None and subject is None:
            raise TypeError("read takes a query, a subject or both")
        return InputRecords(
            *_pylosat.read(
                self._program,
                list(self._argv),
                None if query is None else _input(query, "query"),
                None if subject is None else _input(subject, "subject"),
            )
        )

    def run(
        self,
        query: Sequences | Records | Pssm | Alignment,
        subject: Sequences | Records | Database,
        *,
        outfmt: str | Sequence[str] = (),
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
        subject_rows: bool = False,
        columns: Sequence[str] | None = None,
    ) -> Outcome:
        """Runs the search; `outfmt` names the reports, as the values of `-outfmt`.

        `phi_pattern` is psiblast's PHI-BLAST pattern file (`-phi_pattern`): its bytes, or its
        path. `subject_rows=True` asks the search for the values of each subject's row in NCBI's
        description table (`SubjectHits.row`); without it the search makes none. The GIL is
        released. Without reports, Ctrl-C stops the search between two query batches; its
        `KeyboardInterrupt` carries nothing. With reports the engine runs in one call, and Ctrl-C
        takes effect when it returns. A failure raises `LosatError` with what the call wrote before
        it: `diagnostics_bytes`, the queries' messages given before it (`query_messages`), and with
        reports `reports`, the bytes of each requested report up to
        the failure (a search that fails in a later query batch has written the reports of the
        batches before, as the command line has; a format whose search did not start has `b""`).

        `columns` names the columns of `Outcome.hsps`; without it the table has its usual 32. A name
        is a field of `-outfmt 6`, `std` (its twelve default fields), or `query_strand`, `sum_n` or
        `comp_adjust_method`. The table has each once, in the order asked, and always ends with
        `index`, `q_idx`, `s_idx`, `rank`, `round` and `occurrence`, which may be named too and
        keep their place. Any other name raises `ArgumentError` before an input is read.

        27 fields come only where they are asked for: `ppos` (not rounded, as `pident`), and 26 of
        the titles, the taxonomy, the coverages, `btop`, `frames` and the other forms of the ids.
        These 26 need a call without `outfmt`, else `ArgumentError`. They hold what the command
        line's `-outfmt "6 std <columns>"` writes: `qgi`, `sgi`, `staxid`, `qcovs`, `qcovhsp` and
        `qcovus` as whole numbers, null for `N/A`, the others as text, with lists joined as there.
        Bytes that are not UTF-8 are replaced as in the ids (`HspTable`).
        `sscinames` and `scomnames` have an `N/A` for each taxid without a name, as beside `staxids`.

        They change no HSP, but the search also gives the messages of that report (`diagnostics`: of
        a missing taxonomy database, for example) and fails where it fails (`sallacc`, where a
        definition line of a subject has no id). Of a subject that the report cannot look up, the
        values are those of the row that NCBI BLAST+ writes for it (`frames` `0/0`, an empty `btop`,
        the title of the subject before it). The command line searches all queries in one run, this
        call one query batch at a time: after the first batch a value can differ where a database
        sequence has the id of another or the generated id of a query (`Query_2`; not with `blastn`,
        `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, which show every record as
        itself), and outside these seven programs `qcovs` and `qcovus` can be refused where only a
        later batch shows that two sequences with matching ids are copies of one record.
        """
        formats = _formats(outfmt)
        chosen = _columns(columns, formats)
        return _outcome(
            _pylosat.run(
                self._program,
                list(self._argv),
                _query(query),
                _subject(subject),
                formats,
                _pattern(phi_pattern),
                subject_rows,
                chosen,
            )
        )

    def run_to_file(
        self,
        query: Sequences | Records | Pssm | Alignment,
        subject: Sequences | Records | Database,
        *,
        outfmt: str,
        path: str | os.PathLike[str],
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
    ) -> FileOutcome:
        """Runs the search and writes the report of `outfmt` to the file `path`, as `-out path`.

        Outfmt 13 and 14 come through here: their side files lie next to `path`. Returns what the
        command line writes to its standard error (`FileOutcome`). `phi_pattern` as `run`'s. The
        GIL is released. A failure raises `LosatError` with the diagnostics written before it in
        `diagnostics_bytes`; the report written before it is in the file, as `-out` leaves it.
        Neither the result nor the exception has the queries' messages as values
        (`error.query_messages` is `[]`).
        """
        return FileOutcome(
            _pylosat.run_to_file(
                self._program,
                list(self._argv),
                _query(query),
                _subject(subject),
                outfmt,
                os.fspath(path),
                _pattern(phi_pattern),
            )
        )

    def run_into(
        self,
        query: Sequences | Records | Pssm | Alignment,
        subject: Sequences | Records | Database,
        *,
        outfmt: str,
        output: ByteSink,
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
    ) -> FileOutcome:
        """Runs the search and writes the report of `outfmt` to `output`, a file-like object opened
        in binary mode, as the search makes it: the bytes of `-out`, in chunks of up to 1 MiB, so
        pylosat never holds a large report whole; the engine holds what it holds for `run_to_file`
        (blastx the whole report of outfmt 5, 15 or 16 against a database made with `-parse_seqids`).
        A gzip file, a socket's file, a pipe or an object of your own with a `write` method serves as
        well as a file; `io.BytesIO()` keeps the report in memory. The first bytes can come late: the
        engine may search every query before it writes its report.

        `output.write(data)` gets a `bytes` object and returns how many bytes it took, from 1 to
        `len(data)`; the rest is written again. `None` means that it took them all, except from an
        `io.RawIOBase`, where it means none, which raises `BlockingIOError`. A search that ends, well
        or not, flushes `output` where it has a `flush`; it is never closed. A FASTA input that cannot
        be read raises before the search, and `output` is not used. Every call of `output`
        comes from the calling thread, while the search runs on a thread of its own and waits for a
        slow `output`; `output` may call pylosat itself.

        Returns what the command line writes to its standard error (`FileOutcome`). `phi_pattern` as
        `run`'s. Outfmt 13 and 14 write side files and need `run_to_file`.

        An exception of `output` stops the search at its next write of the report (the queries that
        it is searching come to their end first) and comes back as it is, with the attribute
        `bytes_written`: how many bytes `output` had taken by the calls that returned (a class that
        refuses the attribute goes without). Nothing is written or flushed after it. Where the search
        had already failed by itself, that `LosatError` is its `__context__`. A failure of the search
        raises `LosatError` as `run_to_file` does, with `bytes_written` too: `output` then has the
        report up to the failure, and `error.reports` is `[]`. An `output` that is a text file, is
        not writable or has no `write` is refused before any input is read.

        The GIL is released but for the calls of `output`. Ctrl-C does not stop the search: its
        `KeyboardInterrupt` comes in a call of `output` that lets Python's signal handlers run (one
        written in Python, or that of a buffered file), and is then an exception of `output`, or else
        when the search has ended.
        """
        _check_output(output)
        return FileOutcome(
            _pylosat.run_into(
                self._program,
                list(self._argv),
                _query(query),
                _subject(subject),
                outfmt,
                output,
                _pattern(phi_pattern),
            )
        )

    def batches(
        self,
        query: Sequences | Records | Pssm | Alignment,
        subject: Sequences | Records | Database,
        *,
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
        subject_rows: bool = False,
        columns: Sequence[str] | None = None,
    ) -> Batches:
        """The search as an iterator of `Batch`, one of NCBI's query batches at a time;
        `phi_pattern`, `subject_rows` and `columns` as `run`'s. A failure of the inputs or of the
        search's start raises `LosatError` here (a start's with the messages it wrote in
        `diagnostics_bytes`), one of a batch from the step that meets it (`Batches`).
        An `out_ascii_pssm` file that cannot be written does not stop the search: the step after
        the last batch raises its error."""
        chosen = _columns(columns, [])
        return Batches(
            _pylosat.Batches(
                self._program,
                list(self._argv),
                _query(query),
                _subject(subject),
                _pattern(phi_pattern),
                subject_rows,
                chosen,
            )
        )

    def resolve(self, db: Database) -> ResolvedDatabase:
        """The database that this search will use for `db`, without a search: it opens the database
        as `run` opens it, with the same options, search path, errors and warnings, and closes it
        again. So you learn before a long search whether the database is there and which files it
        is made of.

        A failure raises what `run` raises for the same failure of the start or of the database (no
        such database, an id list that the database cannot serve, the id of a masking that it does
        not have), with the diagnostics written before it in `diagnostics_bytes`. The GIL is
        released.

        What it does not check or report:

        - Only `-db` is resolved: not the database of `-filtering_db`, a MegaBLAST index
          (`-use_index`), a window masker file or the taxonomy name files.
        - A file that a search opens first when it reads a sequence, a header or an id (`.nsq`,
          `.nhr`, the indexes of the ids, and their protein forms) is not checked. A search that
          comes to read one that is missing fails there; `files` does not have its name.
        - Errors and warnings of the other options (`-matrix`, `-word_size`), and LOSAT's refusals
          after the opening (of a report's format, the word size, the data of the database's masks,
          a count of 0 sequences), are the search's alone.
        - An alias file that gives its counts (`NSEQ` and `LENGTH`) and names an id list or an OID
          list file: a search without a list of its own (`-taxids`, `-seqidlist`, `-gilist` and the
          like) writes the lines about that list, and meets the error of one that cannot be read,
          at its first request of sequences, so neither is reported here.
        - Nothing stays open or locked: a search sees files that changed after this call.
        - `-dryrun` changes nothing here: the database is resolved. The file of `-logfile` gets what
          the search writes there for its start and its database.
        - psiblast's `msa_master_idx` and `ignore_msa_master`, which a search takes with an
          `Alignment` only, are no error here.
        """
        if not isinstance(db, Database):
            raise TypeError(f"resolve takes a Database, not {db!r}")
        path, name, molecule, volumes, alias_files, files, diagnostics = _pylosat.resolve(
            self._program, list(self._argv), db.name
        )
        return ResolvedDatabase(
            path, name, molecule, tuple(volumes), tuple(alias_files), tuple(files), diagnostics
        )

    def open_session(self, database: Database) -> Session:
        """Opens `database` once for many calls of this search (`Session`).

        The opening runs what comes before the first query: the application's start (`.ncbirc`,
        `-conffile`, `-logfile`), the checks of the options and the opening of the database. A
        failure there raises what `run` raises for it, with the diagnostics written before it in
        `diagnostics_bytes`. With `-dryrun` no database is opened, and each call is a dry run. The
        GIL is released.
        """
        if not isinstance(database, Database):
            raise TypeError(f"a session opens a Database, not {database!r}")
        return Session(_pylosat.Session(self._program, list(self._argv), database.name))


class Session:
    """A BLAST database that is open for the calls of one `Search` (`Search.open_session`).

    `run`, `run_to_file`, `run_into` and `batches` take the arguments of the `Search` methods of their names
    without the subject, and return and raise the same. The calls read the open database; a call
    that finds a file of it changed on disk opens it again, and gives what a search made at that
    moment gives. The messages of the start about the configuration files come once, with the
    opening (`diagnostics_bytes`), and not in the diagnostics of the calls.

    The configuration files, `BLASTDB` and the working directory in which the name is looked up are
    those of the opening: a later change of them does not lead the session to another database.
    A relative directory in `BLASTDB` follows the working directory of the process, so after
    `os.chdir` a call may not find its files.

        with search.open_session(pylosat.Database("swissprot")) as session:
            for query in queries:
                outcome = session.run(query, outfmt="6")

    `close`, the end of a `with` block or the end of the object closes the database; a call after
    `close` raises `ValueError`. A call that fails, or that Ctrl-C stops, leaves the session open for
    the next one.

    The calls of one session run one at a time: a call from a second thread waits for the call that
    runs. Several sessions search at the same time. The `Batches` of a session has the session until
    it ends (its last step raises `StopIteration`), fails or is deleted, as when a `for` loop over
    `session.batches(query)` is left; another call before that raises `RuntimeError`. It keeps the
    database open when the `Session` object is gone. `close` closes it too: its next step raises
    `ValueError`. A call or `close` from inside a call, by a signal handler or by the `output` of
    `run_into`, raises `RuntimeError`.
    """

    def __init__(self, session: _pylosat.Session) -> None:
        self._session = session

    @property
    def diagnostics_bytes(self) -> bytes:
        """What the command line writes to its standard error about the configuration files at its
        start: its bytes. What it writes about the options and the database comes with each call."""
        return self._session.diagnostics

    @property
    def diagnostics(self) -> str:
        """`diagnostics_bytes` as text, with one U+FFFD per maximal ill-formed subpart."""
        return self.diagnostics_bytes.decode("utf-8", "replace")

    def run(
        self,
        query: Sequences | Records | Pssm | Alignment,
        *,
        outfmt: str | Sequence[str] = (),
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
        subject_rows: bool = False,
        columns: Sequence[str] | None = None,
    ) -> Outcome:
        """`Search.run` against the session's database."""
        formats = _formats(outfmt)
        chosen = _columns(columns, formats)
        return _outcome(
            self._session.run(
                _query(query), formats, _pattern(phi_pattern), subject_rows, chosen
            )
        )

    def run_to_file(
        self,
        query: Sequences | Records | Pssm | Alignment,
        *,
        outfmt: str,
        path: str | os.PathLike[str],
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
    ) -> FileOutcome:
        """`Search.run_to_file` against the session's database."""
        return FileOutcome(
            self._session.run_to_file(
                _query(query), outfmt, os.fspath(path), _pattern(phi_pattern)
            )
        )

    def run_into(
        self,
        query: Sequences | Records | Pssm | Alignment,
        *,
        outfmt: str,
        output: ByteSink,
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
    ) -> FileOutcome:
        """`Search.run_into` against the session's database. `output` may use pylosat, but not this
        session: such a call raises `RuntimeError`. Nor may it wait for another thread that calls the
        session: that thread waits until this call ends."""
        _check_output(output)
        return FileOutcome(
            self._session.run_into(_query(query), outfmt, output, _pattern(phi_pattern))
        )

    def batches(
        self,
        query: Sequences | Records | Pssm | Alignment,
        *,
        phi_pattern: bytes | str | os.PathLike[str] | None = None,
        subject_rows: bool = False,
        columns: Sequence[str] | None = None,
    ) -> Batches:
        """`Search.batches` against the session's database."""
        chosen = _columns(columns, [])
        return Batches(
            self._session.batches(_query(query), _pattern(phi_pattern), subject_rows, chosen)
        )

    def close(self) -> None:
        """Closes the database, after the call that another thread runs. A `Batches` that has not
        ended is closed with it. Closing a closed session does nothing."""
        self._session.close()

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()


@dataclass(frozen=True)
class ToolOutput:
    """What a database program writes: its standard output and its standard error.

    A program that fails writes them too: its exception holds them in `output_bytes` and
    `diagnostics_bytes` (`LosatError`).
    """

    bytes: bytes
    """The standard output's bytes."""
    # `builtins.bytes`: in the class body, the field above has the type's name.
    diagnostics_bytes: builtins.bytes
    """The standard error's bytes."""

    @property
    def text(self) -> str:
        """`bytes` as text, with one U+FFFD per maximal ill-formed subpart."""
        return self.bytes.decode("utf-8", "replace")

    @property
    def diagnostics(self) -> str:
        """`diagnostics_bytes` as text, with one U+FFFD per maximal ill-formed subpart."""
        return self.diagnostics_bytes.decode("utf-8", "replace")


def makeblastdb(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `makeblastdb` with the command line's words, which writes the database's files.

    `input` is what the command line reads as standard input (`-in -`, and without `-in`), so a
    database can be built from FASTA in memory. A failure raises `SearchError` (`ArgumentError`
    for an argument error or a refused option) with what the command line writes to its standard
    error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.makeblastdb(list(words), data))


def blastdbcmd(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `blastdbcmd` with the command line's words.

    `input` is what the command line reads as standard input (`-entry_batch -`, `-ipg_batch -`,
    `-taxidlist -`), so a batch of ids can be given from memory. A failure raises `SearchError`
    with what the command line writes to its standard error; an id of a batch that is not found
    fails so (`Skipped`, exit status 1 on the command line) after the records of the others are
    written, which the exception's `output_bytes` holds. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.blastdbcmd(list(words), data))


def dustmasker(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `dustmasker` with the command line's words, which masks the low-complexity regions
    of nucleotide sequences.

    `input` is what the command line reads as standard input (`-in -`, and without `-in`), so
    sequences in memory can be masked. A failure raises `SearchError` with what the command line
    writes to its standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.dustmasker(list(words), data))


def segmasker(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `segmasker` with the command line's words, which masks the low-complexity regions
    of protein sequences.

    `input` is what the command line reads as standard input (`-in -`, and without `-in`), so
    sequences in memory can be masked. A failure raises `SearchError` with what the command line
    writes to its standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.segmasker(list(words), data))


def windowmasker(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `windowmasker` with the command line's words, which masks the repeats of nucleotide
    sequences from a file of unit counts (`-ustat`), makes such a file from sequences
    (`-mk_counts`), or converts one to another format (`-convert`).

    `input` is what the command line reads as standard input (`-in -`, and without `-in`), so
    sequences in memory can be masked. A failure raises `SearchError` with what the command line
    writes to its standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.windowmasker(list(words), data))


def convert2blastmask(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `convert2blastmask` with the command line's words, which turns the lower case
    letters of FASTA input into the masking information that `makeblastdb -mask_data` reads.

    `input` is what the command line reads as standard input (`-in -`, and without `-in`), so
    sequences in memory can be converted. A failure raises `SearchError` with what the command
    line writes to its standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.convert2blastmask(list(words), data))


def makembindex(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `makembindex` with the command line's words, which writes the megablast index of a
    BLAST database (`-input`) or, with `-old_style_index true`, of FASTA input.

    `input` is what the command line reads as standard input (FASTA input without `-input`).
    The index files are written where the command line writes them; `diagnostics` holds its
    `creating ...` lines. A failure raises `SearchError` with what the command line writes to its
    standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.makembindex(list(words), data))


def makeprofiledb(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `makeprofiledb` with the command line's words, which builds a database of profiles
    (for `rpsblast`, `rpstblastn` and DELTA-BLAST) from the PSSM files that the list of `-in`
    names.

    `input` is what the command line reads as standard input (`-in -`, the list, or
    `-taxid_map -`). The database's files are written where the command line writes them. A failure
    raises `SearchError` with what the command line writes to its standard error. The GIL is
    released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.makeprofiledb(list(words), data))


def blastdb_aliastool(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `blastdb_aliastool` with the command line's words, which writes an alias file of BLAST
    databases (several as one, or one limited to a list of sequences) or converts a list of ids to
    its binary form.

    `input` is what the command line reads as standard input (`-` for `-gi_file_in`,
    `-seqid_file_in`, `-dblist_file` or `-vdblist_file`). The files are written where the command
    line writes them. A failure raises `SearchError` with what the command line writes to its
    standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.blastdb_aliastool(list(words), data))


def blastdbcheck(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `blastdbcheck` with the command line's words, which checks BLAST databases for damage.

    With `-random N`, and without `-full`, `-stride`, `-random` and `-ends` (then 200), it checks a
    random sample of each volume's sequences, drawn anew in each call, as the command line does. A
    database that fails the check raises `SearchError`: its `output_bytes` holds the report (with
    the reasons from `-verbosity 3` on; with `-logfile` the report is in that file), and its message
    may be empty. As on the command line, no
    database passes where no taxonomy database (`taxdb.bti` and `taxdb.btd`, in the working
    directory or along `BLASTDB`) is found. The tool reads no `input`. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.blastdbcheck(list(words), data))


def blast_formatter(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `blast_formatter` with the command line's words, which writes the reports of a
    search again from its BLAST archive (`-outfmt 11`) without searching again.

    `input` is what the command line reads as standard input (`-archive -`), so an archive in
    memory can be formatted. A failure raises `SearchError` with what the command line writes to
    its standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.blast_formatter(list(words), data))


def rpsbproc(*words: str, input: bytes | str = b"") -> ToolOutput:
    """Runs `rpsbproc` with the command line's words, which turns the BLAST archive
    (`-outfmt 11`) of an `rpsblast` or `rpstblastn` search of the Conserved Domain Database into
    a table of domains, superfamilies and sites.

    `input` is what the command line reads as standard input (the archive, without `-i`). The
    domain data files are read from `data` in the folder of `-d`, or that folder. A failure raises
    `SearchError` with what the command line writes to its standard error. The GIL is released.
    """
    data = input.encode() if isinstance(input, str) else bytes(input)
    return ToolOutput(*_pylosat.rpsbproc(list(words), data))
