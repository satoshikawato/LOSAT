# pylosat

The Python package of [LOSAT](https://github.com/satoshikawato/LOSAT), a pure-Rust reimplementation of NCBI BLAST+ 2.17.0. A search runs inside your Python process, with the command line's options, and returns the command line's reports byte for byte. The HSPs come as a table that pandas, Polars and PyArrow read without a copy. No executable is started. It supports CPython 3.10 and later.

LOSAT is an independent project, not affiliated with or endorsed by NCBI, and the BLAST+ developers have not reviewed it. See [How correctness is checked](https://github.com/satoshikawato/LOSAT#how-correctness-is-checked).

- **Documentation:** [satoshikawato.github.io/LOSAT/libraries/python.html](https://satoshikawato.github.io/LOSAT/libraries/python.html)
- **Repository:** [github.com/satoshikawato/LOSAT](https://github.com/satoshikawato/LOSAT)
- **Issues:** [github.com/satoshikawato/LOSAT/issues](https://github.com/satoshikawato/LOSAT/issues)

```python
import polars
import pylosat

search = pylosat.Search("blastn", task="megablast", evalue=1e-5, num_threads=4)
query = pylosat.Sequences.from_fasta("query.fna")
subject = pylosat.Sequences.from_fasta("subject.fna")

outcome = search.run(query, subject, outfmt=["6", "0"])
print(outcome.reports[0].text)          # the -outfmt 6 report, as `losat blastn ... -outfmt 6` writes it
outcome.reports[1].bytes                # the bytes of -outfmt 0
hits = polars.DataFrame(outcome.hsps)   # one row per HSP, the numbers not rounded
outcome.query_stats[0].eff_space        # what fixed the E-values of the first query
outcome.diagnostics                     # what the command line writes to its standard error (bytes: diagnostics_bytes)
```

## Installation

```bash
pip install pylosat
```

PyPI has wheels for CPython 3.10 and later on Linux (x86_64, aarch64; glibc 2.17 or later), macOS (arm64, x86_64) and Windows (x64). On other platforms pip builds pylosat from its source distribution, which needs Rust 1.92 or later (not 1.97.0; [rustup](https://rustup.rs/)).

To build a wheel from the repository instead, use [maturin](https://www.maturin.rs/):

```bash
git clone https://github.com/satoshikawato/LOSAT.git
cd LOSAT/python
pip install maturin
maturin build --release
pip install target/wheels/pylosat-*.whl
```

For development, `maturin develop` builds the extension into the active virtual environment.

## Programs

`pylosat.PROGRAMS` names all nine search programs: `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`. The tools `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `blast_formatter` and `rpsbproc` are functions of their own (below). `cleanup-blastdb-volumes.py` runs only on the command line.

## Options

`Search` takes the program and the command line's options, each as a keyword without its dash: `evalue=1e-5` is `-evalue 1e-5`, and `ungapped=True` is `-ungapped`. `pylosat.describe("blastn")` lists them from the engine's own table, and the type stubs list them by program. `Search.from_argv("blastn", ["-evalue", "1e-5"])` takes the words themselves. An unknown keyword, or a value of the wrong Python type, raises `TypeError`; the command line's argument reader (NCBI's) checks the rest, so an option means, and fails, as it does there (`ArgumentError`, with the command line's own error text).

`-query`, `-subject`, `-db`, `-in_pssm`, `-in_msa`, `-phi_pattern`, `-out` and `-outfmt` are not options here: the inputs and the formats are arguments of `run` (psiblast's pattern file as `phi_pattern=`, its bytes or its path; `hsp.occurrence`, the `occurrence` column, is the pattern occurrence of an HSP of the PHI-BLAST round). psiblast and deltablast run their rounds (`num_iterations`) as on the command line, and their `-out_pssm` and `-out_ascii_pssm` (with `-save_pssm_after_last_round` and `-save_each_pssm`) write the command line's PSSM files under their names. deltablast takes its domain database as `rpsdb=` on `Search` (default `cdd_delta`), as on the command line.

## Inputs

A `Sequences` is one FASTA input, and the search reads it with the command line's reader:

- `Sequences.from_fasta(path)`: a file, inflated when it is named `.gz`, `.bz2` or `.zst`.
- `Sequences.from_text(text)`: FASTA text.
- `Sequences.from_pairs([(title, sequence), ...])`: the FASTA file of those records.

A PSSM takes the place of the query of psiblast and tblastn: `Pssm.from_file(path)` is `-in_pssm path` (a PSSM file as `-out_pssm` writes it). Its one query is the PSSM's sequence: `q_idx` 0.

An alignment takes the place of the query of psiblast: `Alignment.from_file(path)` is `-in_msa path` (a multiple sequence alignment; the search reads it as the command line does). Its one query is the alignment's master: `q_idx` 0. `msa_master_idx` and `ignore_msa_master` are options of `Search`, as on the command line, and choose the master.

A BLAST database takes the place of the subject: `Database("core_nt")` is `-db core_nt`, found as the command line finds it (`BLASTDB`, `.ncbirc`). The options of a database search (`taxids`, `seqidlist`, ...) go to `Search` with the others. Then `hsp.s_idx` is the sequence's ordinal id, the same in every search of that database.

```python
human = pylosat.Search("blastn", taxids="9606", evalue=1e-5)
human_outcome = human.run(query, pylosat.Database("core_nt"), outfmt="6")
```

`search.resolve(db)` tells which database the search will use, without a search: it opens the database as the search does and raises the search's own error if the database is not there or cannot serve an id list.

```python
database = human.resolve(pylosat.Database("core_nt"))
database.volumes        # the paths of its volumes, without extension
database.files          # the names of its files that are there, as `blastdbcmd -metadata` lists them
```

## Results

`outcome.hsps` is an `HspTable` of 32 columns, or of those that `columns=` of the call names. Any Arrow consumer reads it without a copy, through the Arrow PyCapsule interface: `polars.DataFrame(hsps)`, `pyarrow.table(hsps)`, `pandas.DataFrame.from_arrow(hsps)`. pylosat itself needs no Arrow library. The columns have the names of `-outfmt`, the default report's first (`qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore`), then `score nident positive gaps qlen slen qframe sframe sstrand qseq sseq`, then pylosat's own `query_strand sum_n comp_adjust_method index q_idx s_idx rank round occurrence`.

`search.run(query, subject, columns=["evalue", "stitle", "qcovs"])` gives a table of these columns, in this order, and of the last six above, which every table has. The names are the fields of `-outfmt 6` (or `std`) and `query_strand`, `sum_n` and `comp_adjust_method`; the last six may be named too, and any other name raises `ArgumentError`. So the table can have the fields that it lacks otherwise: `ppos`, the titles, the taxonomy, the coverages, `btop`, `frames` and the other forms of the ids. But for `ppos` these need a call without `outfmt`. `batches` and the calls of a `Session` take `columns=` too, and `hsp["stitle"]` is the value of one row.

The numbers are the engine's, not rounded. Text to show comes from a report: `report.spans[hsp.index]` is the slice of `report.bytes` that holds the row or section of an HSP. `qframe` and `sframe` are null where the program does not translate that side; the reports print a number there. The ids (`qaccver`, `saccver`, `hsp.query_id`, `hsp.subject_id`) are text, with one U+FFFD per maximal ill-formed subpart of their bytes, as `bytes.decode("utf-8", "replace")` gives; the report's row keeps the bytes (`report.bytes[report.spans[hsp.index]]`). The text columns that only `columns=` gives follow the same rule.

`hsps[i]` is an `Hsp` with the field names of LOSAT's Rust API (`bit_score`, `e_value`, `q_start`). Its coordinates are 1-based, as in the reports; `query_range` and `subject_range` are 0-based slices on the record's plus strand. `outcome.query_stats[q]` holds the statistics of query `q` (`eff_space`, `hsp_len`, `lambda_`, `kappa`, `entropy`). `outcome.query_messages` holds the search messages of the queries (`QueryMessage`: `q_idx`, `round`, `severity`, `text`), whichever formats are asked for; `outcome.messages_of(query)` gives those of one query or round. Where a query was not searched (its `query_stats` entry is `None`), its message says why, if there is one. `outcome.queries()` groups the rows by query, and `QueryHits.subjects()` groups consecutive rows by subject and round (with `phi_pattern`, also by pattern occurrence). Everything that a search returns can be pickled, so a process pool can return it.

In psiblast and deltablast, each query's rounds follow one another in the table, round 1 first: `hsp.round` (the `round` column) is the round that found the HSP, 1 in the other searches. `outcome.rounds[q]` holds the statistics of each round of query `q` and whether its rounds converged (`Search has CONVERGED!`), and `QueryHits.rounds()` gives each round's HSPs with its statistics. In deltablast, domain hits from `show_domain_hits=True` (with a `Database` only) are in the reports only, not in `outcome.hsps`, `outcome.query_stats` or `outcome.rounds`.

## Files

`search.run_to_file(query, subject, outfmt="14", path="report.xml")` is the command line's `-out`, and the way to outfmt 13 and 14: their side files lie next to `path`. It returns a `FileOutcome`: what the command line writes to its standard error, as `diagnostics_bytes` and as the text `diagnostics`.

`search.run_into(query, subject, outfmt="0", output=file)` writes the same bytes to an object of yours that takes bytes, as the search makes them, so that pylosat never holds a large report whole. It returns a `FileOutcome` too:

```python
import gzip

with gzip.open("report.txt.gz", "wb") as file:
    search.run_into(query, subject, outfmt="0", output=file)
```

`output` is a file opened in binary mode, or any object with a `write` method that takes bytes: a pipe, a socket's file, an `io.BytesIO`. You close it. An exception that it raises stops the search at its next write of the report and comes back as it is, with `bytes_written`, the count of the bytes that it had taken. Outfmt 13 and 14 need `run_to_file`.

## Long searches

```python
batches = search.batches(query, subject)
for batch in batches:
    print(f"{batch.query_indices.stop} of {batches.query_count} queries")
    hits = polars.DataFrame(batch.hsps)
```

`batches` searches one of NCBI's query batches at a time, so a run holds the results of one batch. Their rows and statistics, one batch after the other, are those of the whole search. Leaving the loop stops the search.

The GIL is released while a search runs, so other Python threads go on. Python cannot stop a thread inside its process, so Ctrl-C takes effect between two query batches, in `batches` and in a `run` without reports. A `run` with reports, a `run_to_file` and a `run_into` are one call of the engine, and Ctrl-C takes effect when it returns (in `run_into` also in a call of your `output` that lets Python handle signals: Python code, or a buffered file).

## Reading the inputs once

`search.read(query, subject)` reads FASTA inputs into records, which `run`, `run_to_file`, `run_into` and `batches` take in place of the `Sequences`. Searches with other options then do not read the files again, and give the same results as with the `Sequences`:

```python
read = search.read(query, subject)
for record in read.query:
    print(record.index, record.id, record.length, record.title, record.warnings)
for evalue in (1e-5, 1e-20):
    other = pylosat.Search("blastn", task="megablast", evalue=evalue)
    other.run_to_file(read.query, read.subject, outfmt="6", path=f"hits_{evalue}.tsv")
```

`record.id` is the id that the reports write (`qaccver`, `saccver`), and `record.warnings` holds the reader's messages about the record. Either input can be read alone: `search.read(query).query` goes with a `Database` or into a session. Where the reader refuses a query record, `read.query_error` is the exception that a search raises when it reaches that record. The records fit every search of the same program and `parse_deflines` (with it, also the query's `strand`); another raises `ArgumentError`. With `parse_deflines` outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, read the query and the subject in one call: a search of records of two calls, or of records beside `Sequences`, raises `SearchError` where a query has the id of a subject with other contents.

## Searching one database many times

Open a database once with `search.open_session(pylosat.Database("db"))` to search other queries across calls without opening it again (a session takes a `Database`, not subject records). Its `run`, `run_to_file`, `run_into` and `batches` take the arguments of `Search` without the subject and give the same results and errors; `close()` or the end of the `with` block closes the database. In deltablast, a session also keeps its domain database (`rpsdb`) open between calls and opens it again when its files change; a missing `rpsdb` shows in the first call, not in `open_session`.

A session helps when the next query depends on the last result; when all queries are known at the start, one call with all of them is faster, and much faster for short queries. In deltablast with `num_iterations=0`, only the first query of each batch (up to 10,000 letters) goes on after round 1, so there one call is not the same as one call per query.

```python
seen = set()
with search.open_session(pylosat.Database("db")) as session:
    for _ in range(5):
        outcome = session.run(query, outfmt="6")
        print(outcome.reports[0].text, end="")
        hit = next((h for h in outcome.hsps if h.s_idx not in seen and h.subject_aligned), None)
        if hit is None:
            break
        seen.add(hit.s_idx)
        seq = hit.subject_aligned.replace("-", "")
        query = pylosat.Sequences.from_pairs([(hit.subject_id, seq)])
```

The runnable notebook [repeated_searches.ipynb](https://github.com/satoshikawato/LOSAT/blob/main/python/examples/repeated_searches.ipynb) compares NCBI BLAST+'s `blastp`, the `losat` command, `Search.run`, a `Session`, and one call with all queries on independent and stepwise protein searches.

## Tools

```python
pylosat.makeblastdb("-dbtype", "prot", "-title", "proteins", "-out", "proteins", input=fasta_text)
print(pylosat.blastdbcmd("-db", "proteins", "-info").text)
print(pylosat.dustmasker("-outfmt", "fasta", input=nucleotide_fasta).text)
print(pylosat.segmasker("-outfmt", "fasta", input=protein_fasta).text)
print(pylosat.convert2blastmask("-masking_algorithm", "other", "-masking_options", "mine",
                                input=lowercase_masked_fasta).text)
print(pylosat.blast_formatter("-archive", "results.asn", "-outfmt", "8").text)
```

`makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `blast_formatter` and `rpsbproc` take the command line's words and return a `ToolOutput`: what the tool writes to standard output (`bytes`, `text`) and to standard error (`diagnostics_bytes`, `diagnostics`), with the same results as `losat`, except that `-xmlhelp` is refused.

`input` is what the command line reads as standard input, such as FASTA in memory for `makeblastdb` (with `-title`, which it needs there), ids for `blastdbcmd -entry_batch -`, sequences or lower-case masked FASTA for the masking tools, a list of profile files for `makeprofiledb -in - -out NAME`, a list of ids for `blastdb_aliastool -seqid_file_in - -seqid_file_out FILE`, or an `-outfmt 11` archive for `blast_formatter -archive -`. With `rpsbproc`, omit `-i` to process an `rpsblast` or `rpstblastn` `-outfmt 11` archive in memory; `-d` names the folder of its domain data files. By default `blastdbcheck` checks a random sample of up to 200 sequences in each volume, and `-full` checks every sequence. A database that fails the check raises `SearchError`, whose `output_bytes` holds the report.

## Errors

`ArgumentError` (the options), `InputError` (a FASTA input that does not open, or a subject record that the reader refuses) and `SearchError` (the search, a query record that the reader refuses, in its query batch as on the command line, subject records that only the search's format refuses under `-parse_deflines`, such as an accession with and without a version where one of the two records has no title, or a tool) derive from `LosatError`, each with the command line's message for the same failure: `message_bytes` holds its bytes, and `str(error)` is the text. A search's message of NCBI's keeps its newlines; LOSAT's own refusals have no `Error: ` and no last newline; an input's error, a tool's and that of a start that ends the program are the command line's text without its last newlines; text that a search writes before the failure, such as a warning, is not in the message. `error.exit_status` is an `int`, the exit status with which the `losat` command ends for the same failure (NCBI BLAST+'s where NCBI BLAST+ reports the failure too); the exception class does not tell the status (an unknown option and an `-outfmt` number out of range both raise `ArgumentError` with different values), and a program using pylosat in place of the command line can end with the same status, for example `sys.exit(error.exit_status)`.

Every text that pylosat gives of what the command line writes (`str(error)`, `outcome.diagnostics`, `batch.diagnostics`, `ToolOutput.diagnostics` and `.text`, `FileOutcome.diagnostics` from `run_to_file` and `run_into`) has one U+FFFD per maximal ill-formed subpart of its bytes, as `bytes.decode("utf-8", "replace")` gives; the bytes are `message_bytes`, `diagnostics_bytes` and `ToolOutput.bytes`.

## Development

See [`CONTRIBUTING.md`](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/CONTRIBUTING.md). The boundary of this package is set by [`PD-LOSAT-PYTHON-BINDING-BOUNDARY`](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md).

## License

LOSAT is a Rust translation of the search programs and database tools of NCBI BLAST+ 2.17.0. The code written by NCBI is in the public domain in the United States. LOSAT's own work (the changes and additions of the translation, threading, the WebAssembly builds, the tests, the Web application and the Python package) is under the [MIT License](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/LICENSE). Parts that come from other projects (LMDB, Boost, Arm Optimized Routines, Sun's fdlibm, Microsoft's C runtime, BitMagic, the Rust crates bzip2 and ruzstd) keep their own notices: see [THIRD_PARTY_NOTICES](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/THIRD_PARTY_NOTICES).
