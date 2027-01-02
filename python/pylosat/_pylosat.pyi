"""The native module. `pylosat` is its public face; only `Hsp`, `HspTable`, `Record`, `Records`,
`TableRow`, `TableRowText` and the exceptions show."""

from collections.abc import Iterator
from typing import Literal, overload

from typing_extensions import TypeAlias

from ._api import QueryMessage

ENGINE_VERSION: str

_Query: TypeAlias = tuple[bytes | str, str] | Records | str | dict[str, str]
"""A FASTA input and its name, records that were read, a PSSM file, or `{"alignment": path}`."""
_Subject: TypeAlias = tuple[bytes | str | None, str] | Records
"""A FASTA input and its name, or `None` and a database's name, or records that were read."""
_OutcomeRow: TypeAlias = tuple[
    list[tuple[str, bytes, list[slice | None], list[slice | None]]],
    HspTable,
    list[tuple[int, int, float, float, float] | None],
    list[tuple[list[tuple[int, int, float, float, float] | None], bool]],
    list[QueryMessage],
    bytes,
]
"""The reports, the HSPs, the statistics and the rounds of the queries, their messages, and the
diagnostics."""

class LosatError(Exception):
    """A failure that LOSAT reports. `str(error)` is the command line's message for the same
    failure as text, with one U+FFFD per maximal ill-formed subpart of its bytes, as
    `bytes.decode("utf-8", "replace")` gives; `message_bytes` holds the bytes. A search's
    message of NCBI's keeps its newlines; LOSAT's own refusals have no `Error: ` and no last
    newline; an input's error, a tool's and that of a start that ends the program are the
    command line's text without its last newlines. Every exception that pylosat raises has
    `message_bytes` and `exit_status`.

    Every exception also carries what its call wrote before the failure, as the engine wrote it
    and apart from any result. Where the call wrote nothing, as for a search that fails before it
    ran (an option that the parser refuses, an input that is not read), the bytes are empty
    (`b""`, and `b""` in each of `reports`). An input that is not read (`InputError`) fails
    before the search's start; the command line, which reads its subjects before it opens its
    query, writes nothing before that error, unless its start or what it reads before that input
    writes something or fails first (a malformed line of `.ncbirc`, a `-conffile` that does not
    load, an `-outfmt` value that it refuses, a `-db` taxid or seqid list, the reader's warnings
    of the subject records, a subject record that it refuses for the format under
    `-parse_deflines`; a `-logfile` file, which it opens first and where tblastx, rpsblast
    and rpstblastn write the error): there the exception is not the command line's. A tool writes
    its refusal of an option to its diagnostics (`diagnostics_bytes`). What they hold depends on
    the call, not on the class of the exception."""

    message_bytes: bytes
    exit_status: int
    """The exit status with which the `losat` command ends for the same failure: NCBI BLAST+'s for a
    failure that NCBI BLAST+ reports, 6 for output that is not written (also where NCBI BLAST+ ends
    well), 1 for LOSAT's own refusals (those that only pylosat makes included). 0 for the help text
    of `-h`, `-help` and `-help-full`, which a search raises as an `ArgumentError` and the command
    prints. A negative value `-N` says that the command is ended by
    signal N, as in `subprocess`."""
    diagnostics_bytes: bytes
    """What the call wrote to its diagnostics before the failure: what the command line writes to
    its standard error up to its error (with `-logfile`, a post that the command line writes to
    that file is not in it, as it is not on its standard error). Of `Search.run` without reports,
    the whole call's, those of the batches before included; of a step of a `Batches`, what
    its own batch wrote, the batches before having given theirs: the whole call's is
    `b"".join(b.diagnostics_bytes for b in seen) + error.diagnostics_bytes`. Of both, an
    error of the query batch size from the environment (`BATCH_SIZE`; blastn's `CHUNK_SIZE`)
    comes without the run's warnings that the command line writes before it. A search's error is
    not in it: the command line writes the error after it,
    a message of NCBI's as `message_bytes` holds it (`diagnostics_bytes + message_bytes` is then
    the command line's standard error; tblastx, rpsblast and rpstblastn with `-logfile` write the
    error to that file),
    LOSAT's own refusal after `Error: ` and with a newline (one with causes in Rust's
    `Caused by:` form), the other errors with their last newlines. A tool writes its error
    to its diagnostics: `diagnostics_bytes` is the command line's whole standard error, and
    `message_bytes` that text without its last newlines (LOSAT's refusal of an option: the
    refusal without `Error: `)."""
    output_bytes: bytes
    """What a tool wrote to its standard output before the failure, as the command line writes it
    (the records that `blastdbcmd -entry_batch` found before it ends with exit status 1); `b""`
    for a search."""
    reports: list[tuple[str, bytes]]
    """Of `Search.run` with reports: one `(outfmt, bytes)` per requested format, in the requested
    order, the bytes written to that report before the failure: of a format whose search ran,
    what the command line's run of that format writes to its standard output up to its end, and
    `b""` of one whose search did not start. `[]` for the other calls; the report of
    `Search.run_to_file` is in its file, that of `Search.run_into` in the caller's object."""
    query_messages: list[QueryMessage]
    """The search messages of the queries that the call's search (with reports its first search)
    had given before the failure, as `Outcome.query_messages` holds them: of `Search.run`, those of
    the query batches before the failure included; of a step of `Search.batches`, those of its own
    batch, the batches before having given theirs (`Batch.query_messages`). `[]` where the search
    had not come to its queries' results, and for every other call: `Search.run_to_file`,
    `Search.run_into` and the tools give no messages as values."""
    bytes_written: int | None
    """Of `Search.run_into`, how many bytes the caller's object took: the whole report up to the
    failure. `None` for every other call. An exception of that object itself has the attribute
    too, with the bytes that it had taken by then."""

class ArgumentError(LosatError): ...
class InputError(LosatError): ...
class SearchError(LosatError): ...

class TableColumns:
    """The names of a `columns=`, checked for a call that writes the reports `formats`."""

    def __new__(cls, names: list[str], formats: list[str]) -> TableColumns: ...

class Hsp:
    """One HSP: a row of its table, with the field names of LOSAT's `HspRecord`. A field whose
    column the table was not asked for (`columns=` of `Search.run`) raises `AttributeError`.

    `hsp["stitle"]` is the row's value of a column, by the column's name (`HspTable.columns`): the
    way to the columns that no field has."""

    def __new__(cls, table: HspTable, row: int) -> Hsp: ...
    def __getitem__(self, name: str) -> str | int | float | None:
        """The value of the column `name`; `KeyError` for one that the table does not have."""
    @property
    def index(self) -> int:
        """0-based position in the final, sorted hit list: the key of `Report.spans`."""
    @property
    def q_idx(self) -> int:
        """0-based index of the query record."""
    @property
    def s_idx(self) -> int:
        """0-based index of the subject record; of a database, the sequence's ordinal id."""
    @property
    def rank(self) -> int:
        """0-based position among the HSPs of its query in its round."""
    @property
    def round(self) -> int:
        """The round of psiblast or deltablast that found the HSP (1-based); 1 in a search without
        rounds."""
    @property
    def occurrence(self) -> int | None:
        """psiblast's PHI-BLAST round (`phi_pattern`): the pattern occurrence in the query whose
        result holds the HSP (1-based, NCBI's `Significant alignments for pattern occurrence N`);
        `None` in every other search and round."""
    @property
    def query_id(self) -> str:
        """`qaccver`, as text: its bytes with one U+FFFD per maximal ill-formed subpart, as
        `bytes.decode("utf-8", "replace")` gives; `report.bytes[report.spans[hsp.index]]` holds
        the row with the exact bytes."""
    @property
    def subject_id(self) -> str:
        """`saccver`, as text, as `query_id`."""
    @property
    def raw_score(self) -> int:
        """`score`."""
    @property
    def bit_score(self) -> float:
        """`bitscore`, not rounded."""
    @property
    def e_value(self) -> float:
        """`evalue`, not rounded. A value of the whole search (`QueryStats.eff_space`)."""
    @property
    def percent_identity(self) -> float:
        """`pident`, not rounded."""
    @property
    def q_start(self) -> int:
        """`qstart`, 1-based."""
    @property
    def q_end(self) -> int:
        """`qend`, 1-based: before `q_start` on the minus strand."""
    @property
    def s_start(self) -> int:
        """`sstart`, 1-based."""
    @property
    def s_end(self) -> int:
        """`send`, 1-based: before `s_start` on the minus strand."""
    @property
    def query_strand(self) -> str | None:
        """`plus` or `minus`; `None` for a protein query."""
    @property
    def subject_strand(self) -> str | None:
        """`sstrand`: `plus` or `minus`; `None` for a protein subject."""
    @property
    def query_frame(self) -> int | None:
        """`qframe` where the program translates the query, `None` otherwise."""
    @property
    def subject_frame(self) -> int | None:
        """`sframe` where the program translates the subject, `None` otherwise."""
    @property
    def query_length(self) -> int:
        """`qlen`."""
    @property
    def subject_length(self) -> int:
        """`slen`."""
    @property
    def length(self) -> int:
        """`length`: the alignment's columns, gaps included."""
    @property
    def num_ident(self) -> int:
        """`nident`."""
    @property
    def num_positives(self) -> int:
        """`positive`."""
    @property
    def mismatch(self) -> int:
        """`mismatch`."""
    @property
    def gap_open(self) -> int:
        """`gapopen`."""
    @property
    def gaps(self) -> int:
        """`gaps`."""
    @property
    def sum_n(self) -> int | None:
        """How many HSPs NCBI's sum statistics linked with this one, where the program links."""
    @property
    def comp_adjust_method(self) -> int | None:
        """The composition-based statistics method, where the program has one."""
    @property
    def query_aligned(self) -> str | None:
        """`qseq`: the aligned query row, `-` for gaps. Its masked letters are in lower case where
        outfmt 0 shows them so: in every program but psiblast and deltablast, whose rounds show
        none of the query (psiblast's PHI-BLAST round does), and tblastn with a PSSM. The `qseq` of
        a report has upper case. To compare the letters of the two rows, compare them in one
        case."""
    @property
    def subject_aligned(self) -> str | None:
        """`sseq`: the aligned subject row, `-` for gaps. Its masked letters are in lower case where
        outfmt 0 shows them so (tblastn, tblastx and psiblast's PHI-BLAST round show none of the
        subjects' masks); the `sseq` of a report has upper case."""
    @property
    def query_range(self) -> slice:
        """The query interval as a 0-based slice on the record's plus strand."""
    @property
    def subject_range(self) -> slice:
        """The subject interval as a 0-based slice on the record's plus strand."""

class HspTable:
    """The HSPs of a search: one row per HSP, in the order of the final hit list.

    Any Arrow consumer reads a table without a copy: `pyarrow.table(hsps)`,
    `polars.DataFrame(hsps)`, `pandas.DataFrame.from_arrow(hsps)`. The columns have the names of
    `-outfmt`, the default report's first; `columns=` of `Search.run` chooses them.

    The ids (`qaccver`, `saccver`) are text, with one U+FFFD per maximal ill-formed subpart of
    their bytes, as `bytes.decode("utf-8", "replace")` gives; the exact bytes are those of the
    HSP's row in a report, `report.bytes[report.spans[hsp.index]]`. The text columns that only
    `columns=` gives (titles, names, other forms of the ids) follow the same rule.
    """

    def __new__(
        cls,
        bytes: bytes,
        subject_rows: list[tuple[int, float, float, int | None, float, float]] | None = None,
    ) -> HspTable: ...
    @property
    def columns(self) -> list[str]: ...
    def __len__(self) -> int: ...
    @overload
    def __getitem__(self, key: int) -> Hsp: ...
    @overload
    def __getitem__(self, key: slice) -> HspTable: ...
    def __iter__(self) -> Iterator[Hsp]: ...
    def __arrow_c_stream__(self, requested_schema: object | None = None) -> object: ...
    def _query(self, q_idx: int) -> HspTable: ...
    def _subjects(self) -> list[tuple[int, int, HspTable, TableRow | None]]: ...
    def _round(self, round: int) -> HspTable: ...

class TableRow:
    """A subject's row in NCBI's description table of a query (`SubjectHits.row`): the values of
    its columns Max Score, Total Score, Query Cover, E value and Per. Ident, as NCBI's Web table
    names them (`-outfmt 0 -sorthits` writes them as Score (Bits), Total Score, Query cover, E
    Value and Max Ident, the identity as a whole number). `max_score`, `total_score`, `e_value`
    and `percent_identity` are not rounded, `query_cover` is a whole percent (99 where the
    rounded value is above 100; `None` for a query of length 0, under which `psiblast`'s PHI-BLAST
    round can report hits)."""

    def __new__(
        cls,
        max_score: float,
        total_score: float,
        query_cover: int | None,
        e_value: float,
        percent_identity: float,
    ) -> TableRow: ...
    @property
    def max_score(self) -> float:
        """The highest bit score of the subject's HSPs (0 where none is above 0)."""
    @property
    def total_score(self) -> float:
        """The sum of the bit scores of the subject's HSPs."""
    @property
    def query_cover(self) -> int | None:
        """The part of the query that the subject's HSPs cover together, in percent of the query
        record's length (not of a `query_loc` range), rounded to a whole number; 99 where that
        is above 100, as NCBI's table writes it. `None` for a query of length 0."""
    @property
    def e_value(self) -> float:
        """The E-value of the HSP of the highest bit score, the first of equals."""
    @property
    def percent_identity(self) -> float:
        """The identity of that HSP in percent, not rounded."""
    def text(self) -> TableRowText:
        """The values as the engine writes them: the scores and the E-value as the table does,
        the cover as `N%` (`N/A` where it is `None`), and the identity as NCBI's Web table does
        (two decimals and `%`)."""

class TableRowText:
    """The values of a `TableRow` as the engine writes them (`TableRow.text`)."""

    def __new__(
        cls,
        max_score: str,
        total_score: str,
        query_cover: str,
        e_value: str,
        percent_identity: str,
    ) -> TableRowText: ...
    @property
    def max_score(self) -> str:
        """Max Score, as the table writes a bit score (below 10 with a space before it)."""
    @property
    def total_score(self) -> str:
        """Total Score, as the table writes a total bit score."""
    @property
    def query_cover(self) -> str:
        """Query Cover: the whole number and `%`; `N/A` for a query of length 0."""
    @property
    def e_value(self) -> str:
        """E value, as the table writes an E-value."""
    @property
    def percent_identity(self) -> str:
        """Per. Ident as NCBI's Web table writes it: two decimals and `%` (`-outfmt 0 -sorthits`
        writes it as Max Ident, rounded to a whole number)."""

class Records:
    """The query records or the subject records of a `Search.read`, in the order of the input: a
    sequence of `Record`, and what a search takes in place of the `Sequences`. A slice is a list.

    The records of one `Search.read` stay in memory together, for as long as one of its `Records`
    or a `Record` of them lives; the searches share them. They cannot be pickled: give another
    process the `Sequences`.
    """

    @property
    def role(self) -> Literal["query", "subject"]:
        """Which input of a search they are."""
    @property
    def name(self) -> str:
        """What the reports show as the file's name, as `Sequences.name`."""
    def __len__(self) -> int: ...
    @overload
    def __getitem__(self, key: int) -> Record: ...
    @overload
    def __getitem__(self, key: slice) -> list[Record]: ...
    def __iter__(self) -> Iterator[Record]: ...

class Record:
    """One record of `Records`. The texts have one U+FFFD per maximal ill-formed subpart of their
    bytes, as `bytes.decode("utf-8", "replace")` gives. Two are equal if they are the same record of
    one `Search.read`."""

    @property
    def index(self) -> int:
        """Its number in the input from 0: `Hsp.q_idx` or `Hsp.s_idx`."""
    @property
    def id(self) -> str:
        """The id that the reports of the search write for it, `qaccver` or `saccver`
        (`Hsp.query_id`, `Hsp.subject_id`). With `parse_deflines` the reports can write another
        for a query whose ids repeat an earlier query's (that query's id), and for a
        subject with the id of a query and other contents (the query's id; not with `blastn`,
        `blastp`, `blastx`, `tblastn` and `tblastx`, which show every record as itself)."""
    @property
    def id_bytes(self) -> bytes: ...
    @property
    def title(self) -> str:
        """The defline after `>`, without white space at its ends, up to the first control character
        (a tab is one); with `parse_deflines` without the ids. Empty without a title."""
    @property
    def title_bytes(self) -> bytes: ...
    @property
    def length(self) -> int:
        """How many letters it has."""
    @property
    def warnings(self) -> str:
        """The reader's messages about it, which a search writes to its diagnostics; empty for
        most records."""
    @property
    def warnings_bytes(self) -> bytes: ...

class Batches:
    def __new__(
        cls,
        program: str,
        argv: list[str],
        query: _Query,
        subject: _Subject,
        phi_pattern: bytes | None = None,
        subject_rows: bool = False,
        columns: TableColumns | None = None,
    ) -> Batches: ...
    @property
    def query_count(self) -> int: ...
    def __iter__(self) -> Batches: ...
    def __next__(
        self,
    ) -> tuple[
        int,
        int,
        HspTable,
        list[tuple[int, int, float, float, float] | None],
        list[tuple[list[tuple[int, int, float, float, float] | None], bool]],
        list[QueryMessage],
        bytes,
    ]: ...

class Session:
    def __new__(cls, program: str, argv: list[str], database: str) -> Session: ...
    @property
    def diagnostics(self) -> bytes: ...
    def run(
        self,
        query: _Query,
        formats: list[str],
        phi_pattern: bytes | None = None,
        subject_rows: bool = False,
        columns: TableColumns | None = None,
    ) -> _OutcomeRow: ...
    def run_to_file(
        self, query: _Query, outfmt: str, path: str, phi_pattern: bytes | None = None
    ) -> bytes: ...
    def run_into(
        self, query: _Query, outfmt: str, output: object, phi_pattern: bytes | None = None
    ) -> bytes: ...
    def batches(
        self,
        query: _Query,
        phi_pattern: bytes | None = None,
        subject_rows: bool = False,
        columns: TableColumns | None = None,
    ) -> Batches: ...
    def close(self) -> None: ...

def describe(
    program: str,
) -> tuple[list[tuple[str, str, bool, str, str | None, list[str]]], list[int], list[int]]: ...
def validate(program: str, argv: list[str]) -> None: ...
def dry_run(program: str, argv: list[str]) -> bool: ...
def read(
    program: str,
    argv: list[str],
    query: tuple[bytes | str, str] | None,
    subject: tuple[bytes | str, str] | None,
) -> tuple[Records | None, Records | None, SearchError | None, bytes]: ...
def run(
    program: str,
    argv: list[str],
    query: _Query,
    subject: _Subject,
    formats: list[str],
    phi_pattern: bytes | None = None,
    subject_rows: bool = False,
    columns: TableColumns | None = None,
) -> _OutcomeRow: ...
def run_to_file(
    program: str,
    argv: list[str],
    query: _Query,
    subject: _Subject,
    outfmt: str,
    path: str,
    phi_pattern: bytes | None = None,
) -> bytes: ...
def run_into(
    program: str,
    argv: list[str],
    query: _Query,
    subject: _Subject,
    outfmt: str,
    output: object,
    phi_pattern: bytes | None = None,
) -> bytes: ...
def resolve(
    program: str, argv: list[str], database: str
) -> tuple[
    str, str, Literal["Nucleotide", "Protein"], list[str], list[str], list[str], bytes
]: ...
def makeblastdb(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def blastdbcmd(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def dustmasker(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def segmasker(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def windowmasker(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def convert2blastmask(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def makembindex(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def makeprofiledb(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def blastdb_aliastool(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def blastdbcheck(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def blast_formatter(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
def rpsbproc(argv: list[str], input: bytes) -> tuple[bytes, bytes]: ...
