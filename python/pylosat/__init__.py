"""LOSAT, a pure-Rust reimplementation of NCBI BLAST+, as a Python library.

>>> import pylosat
>>> search = pylosat.Search("blastn", task="megablast", evalue=1e-5)
>>> query = pylosat.Sequences.from_fasta("query.fna")
>>> subject = pylosat.Sequences.from_fasta("subject.fna")
>>> outcome = search.run(query, subject, outfmt="6")
>>> outcome.reports[0].text      # the bytes of `losat blastn ... -outfmt 6`
>>> polars.DataFrame(outcome.hsps)
"""

from importlib.metadata import PackageNotFoundError, version

from ._api import (
    PROGRAMS,
    Alignment,
    Batch,
    Batches,
    Database,
    Description,
    FileOutcome,
    InputRecords,
    Outcome,
    Parameter,
    Pssm,
    QueryHits,
    QueryMessage,
    QueryRounds,
    QueryStats,
    Report,
    ResolvedDatabase,
    Search,
    Sequences,
    Session,
    SubjectHits,
    ToolOutput,
    blast_formatter,
    blastdb_aliastool,
    blastdbcheck,
    blastdbcmd,
    convert2blastmask,
    describe,
    dustmasker,
    makeblastdb,
    makembindex,
    makeprofiledb,
    rpsbproc,
    segmasker,
    windowmasker,
)
from ._pylosat import (
    ENGINE_VERSION,
    ArgumentError,
    Hsp,
    HspTable,
    InputError,
    LosatError,
    Record,
    Records,
    SearchError,
    TableRow,
    TableRowText,
)

try:
    __version__ = version("pylosat")
except PackageNotFoundError:
    __version__ = "unknown"

__all__ = [
    "ENGINE_VERSION",
    "PROGRAMS",
    "Alignment",
    "ArgumentError",
    "Batch",
    "Batches",
    "Database",
    "Description",
    "FileOutcome",
    "Hsp",
    "HspTable",
    "InputError",
    "InputRecords",
    "LosatError",
    "Outcome",
    "Parameter",
    "Pssm",
    "QueryHits",
    "QueryMessage",
    "QueryRounds",
    "QueryStats",
    "Record",
    "Records",
    "Report",
    "ResolvedDatabase",
    "Search",
    "SearchError",
    "Sequences",
    "Session",
    "SubjectHits",
    "TableRow",
    "TableRowText",
    "ToolOutput",
    "__version__",
    "blast_formatter",
    "blastdb_aliastool",
    "blastdbcheck",
    "blastdbcmd",
    "convert2blastmask",
    "describe",
    "dustmasker",
    "makeblastdb",
    "makembindex",
    "makeprofiledb",
    "rpsbproc",
    "segmasker",
    "windowmasker",
]
