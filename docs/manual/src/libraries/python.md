<!-- description: Run BLAST searches in Python without a subprocess using LOSAT's pylosat library, returning CLI reports and zero-copy Arrow HSP tables for pandas and Polars. -->

# Python (`pylosat`)

`pylosat` runs LOSAT in-process on CPython 3.10 and later, taking CLI options and FASTA input and returning byte-for-byte CLI reports plus a zero-copy HSP table for pandas, Polars, and PyArrow.

## Installation

```bash
pip install pylosat
```

[PyPI](https://pypi.org/project/pylosat/) provides wheels for CPython 3.10 and later on Linux (`x86_64`, `aarch64`; glibc 2.17 or later), macOS (`arm64`, `x86_64`), and Windows (`x64`); other platforms build from sdist with Rust 1.92 or later (not 1.97.0) and a linker ([Build from source](../installation.md#build-from-source)). If `pip install pylosat` fails (older Python, Debian 12's own `pip`, Alpine Linux) or builds from source (free-threaded Python), see [Troubleshooting](../troubleshooting.md#pip-install-pylosat-fails) and [System requirements](../installation.md#system-requirements). Build from Git with [maturin](https://www.maturin.rs/) (`maturin develop` installs into the active virtual environment):

```bash
git clone https://github.com/satoshikawato/LOSAT.git
cd LOSAT/python
pip install maturin
maturin build --release
pip install target/wheels/pylosat-*.whl
```

## Quick start

```python
import polars
import pylosat

search = pylosat.Search("blastn", task="megablast", evalue=1e-5, num_threads=4)
query = pylosat.Sequences.from_fasta("query.fna")
subject = pylosat.Sequences.from_fasta("subject.fna")

outcome = search.run(query, subject, outfmt=["6", "0"])
print(outcome.reports[0].text)          # the -outfmt 6 report, as the command line writes it
outcome.reports[1].bytes                # the bytes of -outfmt 0
hits = polars.DataFrame(outcome.hsps)   # one row per HSP, the numbers not rounded
outcome.query_stats[0].eff_space        # what fixed the E-values of the first query
outcome.diagnostics                     # what the command line writes to its standard error
```

## What it runs

`pylosat.PROGRAMS` lists all nine search programs: `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn`. Top-level functions run `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `blast_formatter`, and `rpsbproc` ([below](#tools)). `cleanup-blastdb-volumes.py` is [CLI-only](../installation.md).

## Options

`Search(program, **options)` takes dashless CLI keywords (`evalue=1e-5` for `-evalue 1e-5`, `ungapped=True` for `-ungapped`), typed per program in the package stubs. `-logfile`, `-conffile`, and `-dryrun` have no keyword: give them to `Search.from_argv`. Unknown keywords or wrong Python types raise `TypeError`; NCBI's CLI argument reader checks the rest, raising `ArgumentError` with CLI stderr text (NCBI usage and error lines, or, for an NCBI option that LOSAT does not run, its refusal text).

```python
desc = pylosat.describe("blastp")          # the options, from the engine's own table
for param in desc.parameters[:5]:
    print(param.flag, param.value_kind, param.default)

# or the words of a command line, after the program name
search = pylosat.Search.from_argv("blastn", ["-task", "dc-megablast", "-evalue", "1e-5"])
```

`-query`, `-subject`, `-db`, `-in_pssm`, `-in_msa`, `-phi_pattern`, `-out`, `-outfmt`, `-import_search_strategy`, and `-export_search_strategy` are excluded from `Search` (`pylosat` neither reads nor writes search strategy files); pass inputs (or `Records` from `read`), `psiblast` `phi_pattern` (bytes or path), formats, and output paths or objects to `run`, `batches`, `run_to_file`, or `run_into` (and a `Database` to `open_session` or `resolve`). `psiblast` and `deltablast` run their rounds (`num_iterations`) as the CLI does and write `out_pssm` and `out_ascii_pssm` (`save_pssm_after_last_round`, `save_each_pssm`) where the CLI does. `psiblast` takes `msa_master_idx` and `ignore_msa_master` on `Search` (valid only with an `Alignment` query; other queries fail with the CLI argument error). `deltablast` takes its domain database through `rpsdb` on `Search` (default `cdd_delta`), as on the command line, and its searches are refused where [those of the command line](../programs/deltablast.md#what-losat-refuses) are, with the same text.

## Inputs

| Input | CLI role | Behavior |
| :--- | :--- | :--- |
| `Sequences.from_fasta(path)` | `-query` / `-subject` | Reads FASTA (inflating `.gz`, `.bz2`, `.zst`); the reports show `name=...` where the CLI shows the file name (default: the path). |
| `Sequences.from_text(text)` / `Sequences.from_pairs([(title, sequence), ...])` | `-query` / `-subject` | In-memory FASTA. |
| `Records` (`.query` or `.subject` of `search.read(...)`) | `-query` / `-subject` | Pre-read FASTA records for reuse across searches or inspection before searching ([Reading FASTA inputs once](#reading-fasta-inputs-once)). |
| `Database(name)` | `-db name` | Found as the CLI finds it (`BLASTDB`, `.ncbirc`; [BLAST databases](../databases.md)); database-search options (`taxids`, `seqidlist`, ...) go to `Search`. `name` may also be a path (`/data/db/swissprot`), so a program need not set `BLASTDB` or change it between searches, and searches of databases in different folders can run at the same time; because `name` is a space-separated list as in NCBI BLAST+, a path with a space needs double quotes inside the string (`Database('"/data/my db/swissprot"')`), or the search fails with `No alias or index file found for ... database [/data/my]`. `hsp.s_idx` is the sequence's ordinal ID, the same in every search of that database. |
| `Pssm.from_file(path)` | `-in_pssm path` (`psiblast`, `tblastn`) | A PSSM file as `psiblast -out_pssm` writes it; its sequence is the one query (query `0`). |
| `Alignment.from_file(path)` | `-in_msa path` (`psiblast`) | A Clustal, FASTA, PHYLIP, NEXUS, Sequin, or MultAlin alignment, which the search reads as the CLI does (a file it cannot read fails with the CLI's message) and builds its PSSM from as NCBI BLAST+ does; the master row (first row or `msa_master_idx`) is the one query (query `0`). |

```python
human = pylosat.Search("blastn", taxids="9606", evalue=1e-5, num_threads=4)
human_outcome = human.run(query, pylosat.Database("core_nt"), outfmt="6")
```

`rpsblast` and `rpstblastn` search a profile database such as CDD through `Database` (`rpstblastn` translates nucleotide queries in six frames) and do not take subject sequences, as on the command line:

```python
proteins = pylosat.Sequences.from_fasta("proteins.faa")
domains = pylosat.Search("rpsblast", evalue=0.01, num_threads=4)
domain_outcome = domains.run(proteins, pylosat.Database("Cdd"), outfmt="6")
```

`deltablast` searches protein queries against a `Database` or subject sequences, as `psiblast` does, and needs a domain database through the `rpsdb` option of `Search` (default `cdd_delta`):

```python
delta = pylosat.Search("deltablast", rpsdb="cdd_delta", num_iterations=2, num_threads=4)
delta_outcome = delta.run(proteins, pylosat.Database("swissprot"), outfmt="6")
```

### Reading FASTA inputs once

Call `search.read(query, subject)`, or give it only `query` or `subject=`, to read FASTA inputs once: for many searches with different options, or to look at the record IDs, lengths, titles, and reader warnings before a search. It returns an `InputRecords`, whose `.query` and `.subject` are `Records` (`None` for an input that was not given). `run`, `run_to_file`, `run_into`, `batches`, and the calls of a `Session` take them in place of the `Sequences`, beside any other input, and give the same results and diagnostics:

```python
read = search.read(query, subject)
for record in read.query:
    print(record.index, record.id, record.length, record.title, record.warnings)

for evalue in (1e-5, 1e-20):
    other = pylosat.Search("blastn", task="megablast", evalue=evalue)
    other.run_to_file(read.query, read.subject, outfmt="6", path=f"hits_{evalue}.tsv")
```

`Records` is a sequence (`len`, indexing, slicing to a list, iteration) with `name` and `role`, holding `Record` items (`index`, `id`, `title`, `length`, `warnings`, plus raw `id_bytes`, `title_bytes`, `warnings_bytes`). `record.id` is the ID written to reports (`qaccver` / `saccver`, such as `Query_2` when a defline is missing), except under `parse_deflines` when a query repeats an earlier query's ID or, outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, a subject shares a query's ID with different contents. `record.title` is the defline without whitespace at its ends, up to the first control character (a tab is one); under `parse_deflines` it has no IDs. Two `Record` objects are equal only if they refer to the same record from one `read`.

Limits to watch for:

- **Option compatibility:** Another `Search` takes the records if its `program` and `parse_deflines` are the same (for a query read with `parse_deflines`, also its `strand`); all other options may differ. A mismatch raises `ArgumentError` naming the option. Passing query records as `subject` (or the reverse) raises `ValueError`.
- **`parse_deflines` with both sides:** Outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, read query and subject in one `read` call: searching records from two `read` calls, or `Records` beside `Sequences`, raises `SearchError` if a query shares a subject's ID with different contents.
- **Errors and empty inputs:** A file that does not open or a refused subject record raises `InputError` in `read`, as in `run`. A refused query record raises nothing in `read`: `read.query` then holds only the records before it, and `read.query_error` the `SearchError` that a search of the records raises when it reaches that record, after the reports of earlier batches (`read.query_error_warnings` holds the reader's messages about it). To check an input with `read`, look at `read.query_error` too; it is `None` if the reader refused no query record. An input without records gives empty `Records` and no error in `read`; searching them ends as searching the input does (an empty query file gives a warning in `diagnostics`, no error).
- **Dry runs, pickling, threads, and memory:** With `-dryrun`, `read` reads nothing and gives empty `Records`. Threads may share `Records`. `Records` and `Record` cannot be pickled: pass `Sequences` to another process. The records of one `read` stay in memory together while any of its `Records` or `Record` objects is alive.

## Results

`search.run(...)` returns an `Outcome` (all search outputs support `pickle` for process pools):

- **`outcome.reports`**: `Report` per requested format in order (`report.bytes`, `report.text`, `report.spans[hsp.index]` byte slice per HSP row or section).
- **`outcome.hsps`**: `HspTable` in final hit-list order, zero-copy via Arrow PyCapsule (`polars.DataFrame(hsps)`, `pyarrow.table(hsps)`, `pandas.DataFrame.from_arrow(hsps)`); no Arrow dependency required.
- **`outcome.query_stats[q]`**: query `q` stats—`eff_space` (effective search space), `hsp_len` (length adjustment), and Karlin-Altschul `lambda_`, `kappa` (K), `entropy` (H).
- **`outcome.query_messages`**: the search messages of the queries, in query and round order, whichever formats the call asks for. Each is a `QueryMessage` with `q_idx`, `round` (`1` without rounds; `psiblast` gives a query's messages again in each round, `deltablast` gives messages in round `1` only), `severity` (so far always `"Warning"`) and `text` (the warning's text without the query ID). `outcome.messages_of(q)` returns those of one `QueryHits`, or of one of its `rounds()`; a `Batch` has both too, with `q_idx` counted in the inputs. A message says [why a query was not searched](#no-hits-against-not-searched); a searched query can have one too (an `O` in a protein query replaced by `X`, a database that an ID list left empty). In `deltablast`, an `O` replaced by `X` has no message, and the reset of `comp_based_stats` `2` or `3` has one, at the first query searched. Warnings that belong to no query, such as the reader's, are in `diagnostics` only. `run_to_file` and `run_into` give no messages as values.
- **`outcome.diagnostics`** / **`outcome.diagnostics_bytes`**: CLI stderr text and bytes.

Decoded CLI, ID, and table text strings (`outcome.diagnostics`, `FileOutcome.diagnostics`, `ToolOutput.text`, `ToolOutput.diagnostics`, `str(error)`, `qaccver`, `saccver`, `hsp.query_id`, `hsp.subject_id`, `record.id`, `record.title`, `record.warnings`, `ResolvedDatabase.diagnostics`, and text columns chosen with `columns=`) replace each maximal ill-formed UTF-8 subpart with `U+FFFD` (`bytes.decode("utf-8", "replace")`); raw ID bytes remain in `report.bytes[report.spans[hsp.index]]`.

`HspTable` has 32 columns by default ([Choosing table columns](#choosing-table-columns); unrounded engine numbers; read formatted text from `Report`; `qframe` and `sframe` are null when untranslated, where reports print a number):

| Columns | Meaning |
|:---|:---|
| `qaccver`, `saccver`, `pident`, `length`, `mismatch`, `gapopen`, `qstart`, `qend`, `sstart`, `send`, `evalue`, `bitscore` | `-outfmt 6` columns |
| `score`, `nident`, `positive`, `gaps`, `qlen`, `slen`, `qframe`, `sframe`, `sstrand`, `qseq`, `sseq` | Additional `-outfmt` columns (in `rpsblast` and `rpstblastn`, `positive` and `Hsp.num_positives` count identities, as in their tables; `qseq` and `sseq` have masked letters in lower case where `-outfmt 0` shows them so, and the report's columns are all upper case; to compare the letters of `qseq` and `sseq`, put both in one case first, for example with `.upper()`) |
| `query_strand`, `sum_n`, `comp_adjust_method`, `index`, `q_idx`, `s_idx`, `rank`, `round`, `occurrence` | Query strand, sum-statistics linked HSP count, composition-based statistics method, 0-based hit-list/query/subject/per-query indices, `psiblast` or `deltablast` round, 1-based PHI-BLAST pattern occurrence (null in other searches and rounds) |

`outcome.hsps[i]` returns an `Hsp` with Rust field names (`bit_score`, `e_value`, `q_start`, ...), 1-based coordinates, and 0-based plus-strand slices (`hsp.query_range`, `hsp.subject_range`). `outcome.queries()` groups rows by query, and `QueryHits.subjects()` groups consecutive rows by subject and round (with `phi_pattern`, also by pattern occurrence).

In `psiblast` and `deltablast`, each query's rounds follow one another in the table, round `1` first, and `hsp.round` is the round that found the HSP (`1` in other programs). With `num_iterations=0` and several queries, the reports of `deltablast` write round `1` of every query of a batch first; the table does not. `outcome.rounds[q]` gives per-round stats and convergence (`Search has CONVERGED!`), and `outcome.queries()[q].rounds()` pairs each round's HSPs and stats. In `deltablast`, domain hits added by `show_domain_hits=True` (with a `Database` only, as on the command line) appear in `outcome.reports` only: not in `outcome.hsps` (`Hsp`), `outcome.query_stats`, or `outcome.rounds`.

`search.run(..., subject_rows=True)` and `search.batches(..., subject_rows=True)` also give each subject the values of its row in NCBI's description table of the same search, whatever `outfmt` is: `SubjectHits.row` is a `TableRow` of the table's columns Max Score, Total Score, Query Cover, E value and Per. Ident (`max_score`, `total_score`, `query_cover`, `e_value`, `percent_identity`), which `-outfmt 0 -sorthits` writes as Score (Bits), Total Score, Query cover, E Value and Max Ident (the identity as a whole number). `max_score`, `total_score`, `e_value` and `percent_identity` are unrounded, `query_cover` a whole percent (99 where the rounded value is above 100; `None`, with the text `N/A`, for a query record without letters, which the PHI-BLAST round of a `phi_pattern` search names where such a record comes before the query it searched); `row.text()` returns them as the engine writes them (`percent_identity` with two decimals, as on NCBI's web pages). `query_cover` divides by the query record's length (the report's `Length=` line; for a query id repeated under `parse_deflines`, its first record's), not by the `query_loc` range as `qcovs` and `Hsp.query_length` do, and a cover from 99.5 % to below 100 % is `100` here and `99` in `qcovs`. Where the table shows in one row subjects whose Seq-ids match but which are not one FASTA id (subject records read with `parse_deflines`, such as `emb||X` and `gb||X`, outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`), each of them has that row's values, with the cover of the HSPs of all of them, where `qcovs` gives that cover on the rows of the first and `N/A` on those of the later ones. Of two HSPs of one bit score, the row shows the one that `sorthits` and `sorthsps` put first in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, and the first in the hit list in `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`, whose reports sort nothing; in `psiblast` and `deltablast`, each round's subject has that round's values, and in round 1 of a `phi_pattern` search, which has a table per pattern occurrence, those of its occurrence (`hsp.occurrence`); `percent_identity` is 0 there, because NCBI's PHI-BLAST search counts no identities for the table to read (the HSP records count those of the alignment). Subjects that the table shows in one row each have that row's values, whatever `outfmt` is: those whose HSPs follow each other in the order in which the table reads them (the search's, or that of `sorthits` and `sorthsps`), and whose Seq-align ids NCBI BLAST+ takes for one sequence (copies of one record in two of the searched databases, or `gb|X00001|` and `gb|X00001.1|`). In `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, only copies of one database record that follow each other share a row: `gb|X00001|` and `gb|X00001.1|`, and two subject records, each have a row of their own. A subject whose HSPs are in more than one row has the first of them. `row` is `None` without `subject_rows=True` and where NCBI's table has no row for the subject (some `blastx`, `tblastn` and gapped `blastn` HSPs whose rows the table cannot read).

### Choosing table columns

Pass `columns=[...]` to `run` or `batches` (on `Search` or `Session`) to choose the columns of the table yourself. Use it for the `-outfmt 6` fields that the default 32 columns lack: titles (`stitle`, `salltitles`), taxonomy, query coverages (`qcovhsp`, `qcovs`, `qcovus`), `btop`, `frames`, `ppos`, and the other ID forms; or to keep fewer columns, in your order. The table then has only the columns that you name and six index columns, so name the default ones that you still need, too. To keep all 32 and add one, pass `columns=[*outcome.hsps.columns, "stitle"]`. `run_to_file` and `run_into` return no table and do not take `columns=`.

Accepted names are the 50 field names of `-outfmt 6` ([Output formats](../output-formats.md#field-names)), `std` (its 12 default fields), and `query_strand`, `sum_n`, `comp_adjust_method`. Each column appears once in the order given, followed by the six index columns (`index`, `q_idx`, `s_idx`, `rank`, `round`, `occurrence`) that every table includes (naming them too is allowed and keeps them at the end). Of the 27 fields omitted by default, `ppos` is an unrounded float, and the other 26 are integers (`qgi`, `sgi`, `staxid`, `qcovhsp`, `qcovs`, `qcovus`, null for `N/A`) or text (`"N/A"` stays text, with multi-value fields joined by `;`, or `<>` in `salltitles`). Read any column of a single row with `hsp["stitle"]`, or give the whole table to Polars, PyArrow, or pandas (`pandas.DataFrame.from_arrow(hsps)`):

```python
titled = search.run(
    query,
    pylosat.Database("core_nt"),
    columns=["saccver", "evalue", "qcovs", "stitle", "ssciname"],
)
for hsp in titled.hsps[:5]:
    print(hsp.subject_id, hsp.e_value, hsp["qcovs"], hsp["stitle"])

titled_hits = polars.DataFrame(titled.hsps)
```

Limits to watch for:

- **No `outfmt=` with the 26 extra fields:** Calls with `outfmt=` accept only the default columns and `ppos`, so asking for any of the other 26 fields alongside `outfmt=` raises `ArgumentError` before the search (omit `outfmt=`, or request the field in the report string instead, such as `outfmt="6 std stitle"`).
- **`qcovs` and `qcovus` can be refused:** With these columns, `run` and `batches` search one query batch at a time. In rare cases outside `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, a query that matches two database sequences with matching IDs then raises `SearchError`, because only a later batch shows that they are copies of one record. Leave the two columns out, or ask for them in the report (`outfmt="6 std qcovs"`).
- **Taxonomy names need `taxdb`:** Taxonomy name columns (`ssciname`, `scomname`, `sblastname`, `sskingdom`, and their plural forms) require the taxonomy database (`taxdb` on `BLASTDB`; [Taxonomy](../databases.md#taxonomy)) and return `"N/A"` without it, with a warning in `diagnostics` for the plural forms.
- **No titles or taxonomy from a FASTA subject:** Against a FASTA subject (`Sequences` or `Records`), `stitle`, `salltitles`, and the taxonomy columns are `"N/A"` (`staxid` is `None`), as in `-outfmt 6`. Search a `Database` for them.
- **Omitted columns raise `AttributeError` on `Hsp`:** Reading an `Hsp` property (such as `hsp.e_value` or `hsp.query_range`) whose column was not requested raises `AttributeError` naming that column, and indexing an omitted column (`hsp[name]`) raises `KeyError`.
- **Wrong names are refused before the search:** Any unrecognized column name (including Python property names like `e_value` or `-`-prefixed names like `-evalue`) raises `ArgumentError` before any input is read, and passing a bare `str` or `bytes`, or a non-string entry, raises `TypeError`.

## Files and batched searches

`run_to_file` is the CLI's `-out`: use it for large reports on disk and for `-outfmt 13` and `14`, whose side files are written next to `path`. It returns a `FileOutcome` holding the CLI's stderr (`diagnostics_bytes`, `diagnostics`):

```python
written = search.run_to_file(query, subject, outfmt="14", path="report.xml")
print(written.diagnostics)
```

Use `run_into` to stream one report to something other than a path: `gzip.open(..., "wb")`, a pipe, a socket file, `io.BytesIO`, or any object with a `write` method that takes bytes. It writes the same bytes as `-out` in chunks of up to 1 MiB, without `pylosat` holding a large report whole, and returns a `FileOutcome`:

```python
import gzip

with gzip.open("report.txt.gz", "wb") as file:
    written = search.run_into(query, subject, outfmt="0", output=file)
```

`output.write(data)` runs on the calling thread, so it may call `pylosat`. It returns how many bytes it took (the rest is written again) or `None` for all of them (from an `io.RawIOBase`, `None` means none and raises `BlockingIOError`). `pylosat` never closes `output`. It flushes it at the end, also after a failed search, but not after an exception of `output`. Where the call raises `InputError` (a FASTA file that does not open, or a refused subject record), `output` is not used at all. Limits to keep in mind:

- **Engine buffering and late first writes:** `pylosat` itself buffers at most about 3 MiB, while the engine keeps what it keeps for `run_to_file` (for example, `blastx` with `-outfmt` `5`, `15`, or `16` against a database built with `-parse_seqids` holds the whole report until the search ends). The first bytes can also arrive late if the engine finishes searching queries before writing its report, so raising from `output` may save little time.
- **Refused outputs and formats:** Before reading any input, `run_into` refuses a path or an object without `write` (`TypeError`; use `run_to_file` for a path), a text stream (`TypeError`; open it in binary mode), and a file that is not open for writing (`io.UnsupportedOperation`). `-outfmt 13` and `14` are refused as in `run`; use `run_to_file` for them.
- **Errors:** An exception raised by `output` stops the search at its next write (the query batch in progress finishes first). Nothing more is written or flushed, and the exception reaches you unchanged, with `bytes_written` set to the number of bytes that `output` had accepted. If the search had already failed by itself, that `LosatError` is the exception's `__context__`. A search failure raises `LosatError` as in `run_to_file`, leaving the report written so far in `output` and its byte count in `error.bytes_written`.

`search.batches(query, subject)` runs one NCBI query batch at a time, holding one batch in memory while yielding the full search's rows and stats. With a `Database`, one call opens it once for all its batches, and each further `Search` call (`search.run` included) opens it again, even while a session is open; the calls of a session share one opening ([Searching one database many times](#searching-one-database-many-times)). A `search.batches` call closes the database after its last batch, or when the iterator is deleted before that. Leaving the loop stops the search:

```python
batches = search.batches(query, subject)
for batch in batches:
    print(f"{batch.query_indices.stop} of {batches.query_count} queries")
    hits = polars.DataFrame(batch.hsps)
```

Searches release the GIL (in `run_into`, except during calls to `output`). Ctrl-C takes effect between query batches (`batches` and reportless `run`) or when the call returns (`run` with reports, `run_to_file`, and `run_into`); in `run_into`, Ctrl-C can also raise `KeyboardInterrupt` as an exception of `output` during a call that lets Python handle signals (Python code or a buffered file's `write`, such as `open(path, "wb")`).

## Searching one database many times

Open a database once with `search.open_session(pylosat.Database("db"))` to search other queries across calls without opening it again. A `Session` has `run`, `run_to_file`, `run_into`, and `batches`. They take the arguments of the `Search` methods of the same names without the subject, and give the same results and errors. To search one query in many calls or sessions, read it once with [`search.read`](#reading-fasta-inputs-once). A session takes a `Database`, not subject records. Calling `close()` or leaving the `with` block closes the database.

Sessions help when the next query depends on the last result:

```python
import pylosat

search = pylosat.Search("blastp", evalue=1e-5)
query = pylosat.Sequences.from_fasta("seed.faa")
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

When all queries are known at the start, make one call with all of them. For short queries it is much faster: 1,000 `blastp` queries of 50 to 150 letters on a 10 MB database at 1 thread took 7.8 s in one call and 30 s one by one, with a session or without. The longer the queries, the smaller the gain. In `deltablast` with `num_iterations=0`, one call is not the same as one call per query: only the first query of each batch of up to 10,000 letters goes on after round 1 ([Rounds and PSSMs](../programs/deltablast.md#rounds-and-pssms)). Set `num_iterations` above 1, or search the queries one by one, to give every query its rounds.

A session saves only the opening (about 0.1 ms a call for a database of one volume, and about 7 ms for one of 256 volumes; in `deltablast`, also the opening of its domain database) and, in `rpsblast`, `rpstblastn` and `deltablast`, the check of the parts of the profile files that earlier calls have used. It does not make the search itself faster and does not keep threads between calls.

To compare these ways on your own machine, see the runnable notebook [repeated_searches.ipynb](https://github.com/satoshikawato/LOSAT/blob/main/python/examples/repeated_searches.ipynb), which compares NCBI BLAST+'s `blastp`, the `losat` command, `Search.run`, `Session`, and one call with all queries on independent and stepwise protein searches.

The options, the database, the configuration files, `BLASTDB`, and the working directory in which the name is looked up are fixed at the opening. Messages about configuration files come once, with the opening (`session.diagnostics`), not with the calls. If `BLASTDB` holds a relative directory, it follows the working directory, so after `os.chdir` a call may not find its files.

If the database changes on disk, the next call opens it again; a call that is already running does not notice the change (but a running call of `rpsblast`, `rpstblastn`, or `deltablast` can read profile files that have changed). In `deltablast`, a session also keeps its domain database (`-rpsdb`) open between calls and opens it again when its files change on disk; a missing `-rpsdb` fails in the first call, not in `open_session`. A call that fails leaves the session usable, also when the `output` of `run_into` raised. A session runs one call at a time: a call from a second thread waits, and a call raises `RuntimeError` while a `Batches` of the session is unfinished. Take a `Batches` to its end, or delete it (`del batches`) before the next call if you left its loop early. In `session.run_into`, `output` (including its `flush`) may call `pylosat`, but must not call the same session (`RuntimeError`) or wait for another thread calling that session (that thread waits until the active call ends, so both would wait forever). Several sessions can search at the same time.

## Resolving a database before searching

Call `search.resolve(pylosat.Database("name"))` to learn which BLAST database a search will use, and whether it opens with the search's options, before a long search. It needs no query. It accepts only a `Database` (`TypeError` otherwise) and returns a frozen, hashable, picklable `ResolvedDatabase`:

```python
database = search.resolve(pylosat.Database("db"))
print(database.molecule, database.volumes, database.files)
```

`ResolvedDatabase` holds `search_path`, `name`, `molecule` (`"Nucleotide"` or `"Protein"`), `volumes`, `alias_files`, `files`, and `diagnostics` (`diagnostics_bytes`). `search_path` holds the directories in which the search looks, in the form of `losat blastdbcmd -show_blastdb_search_path` (a `[BLAST] BLASTDB` entry of `<program>.ini` or the `-conffile` file takes the place of the one in `.ncbirc`); `name` keeps its directories (unlike `blastdbcmd -metadata`'s `dbname`). `volumes` (paths without extension), `alias_files` (`.nal`/`.pal` paths), and `files` (sorted existing filenames without directories) are tuples of `str`; `molecule`, `files`, and the count of `volumes` match `blastdbcmd -metadata`. Path strings use `os.fsdecode`, so non-UTF-8 paths reopen where Python's filesystem encoding is UTF-8; paths from a relative `BLASTDB` directory remain relative. Warnings from startup and opening (such as `taxids` without `taxonomy4blast.sqlite3`) go to `diagnostics`.

`resolve` opens the database as `search.run` does and closes it again. Failures match `search.run` (`SearchError` with `message_bytes` and `diagnostics_bytes`), and options invalid for database searches (such as `subject_loc`) raise `ArgumentError`. `psiblast` options `msa_master_idx` and `ignore_msa_master` do not block `resolve`. With `-dryrun` the database is resolved all the same. With `-logfile`, messages go to that file where the command line writes them there (those about the database only in `tblastx`, `rpsblast` and `rpstblastn`); the others are in `diagnostics`. A `Session` has no `resolve`: it opens its database in `open_session`.

What `resolve` does not check or report:

- Only `-db` is resolved, not `-rpsdb`, `-filtering_db`, `-use_index`, window masker files, or taxonomy name files.
- Files that a search first opens to read a sequence, a header, or an ID (`.nsq`, `.nhr`, ID indexes, and their protein counterparts) are not checked: a missing file is absent from `files`, and a search that reads it fails. An index that a list of the search needs (`seqidlist`, `taxids`, ...) is read here too. Hit IDs are not looked up.
- In `rpsblast` and `rpstblastn`, the profile files of the database (`.aux`, `.loo`, `.rps`, `.freq`) are neither checked nor in `files`, and the warning about missing `.freq` files comes only with a search. With composition-based statistics (its default), `rpsblast` says `Cannot retrieve path to RPS database` for a database that it does not find, where `resolve` says what is missing, and refuses a path with a space in double quotes, which `resolve` finds.
- Errors from other options (`-matrix`, `-word_size`), format-specific database refusals (such as a database named `SRA` with `-outfmt 8`), and post-opening refusals (mask data or zero sequences) appear only when searching.
- For an alias file that gives its counts (`NSEQ`, `LENGTH`) and names an ID or OID list (`OIDLIST`), messages and read errors for that list occur at the first sequence read unless the search supplies its own filter list (`-taxids`, `-seqidlist`, `-gilist`, ...).
- Nothing stays open or locked, so later changes on disk are seen by the search. For title, date, or sequence count, run `blastdbcmd` with `-info` or `-metadata`.

## Tools

`makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `blast_formatter`, and `rpsbproc` take CLI words plus `input=` (text or bytes for stdin) and return `ToolOutput` (the tool's stdout as `.bytes` and `.text`, its stderr as `.diagnostics_bytes` and `.diagnostics`), matching the `losat` command, except that `-xmlhelp` is refused.

Use `input=` for in-memory FASTA databases (`makeblastdb` requires `-title` with stdin), `blastdbcmd -entry_batch -`, in-memory masking, profile file lists (`makeprofiledb -in - -out NAME`), ID lists (`blastdb_aliastool -seqid_file_in - -seqid_file_out FILE`), and [`-outfmt 11` archive reformatting](#re-formatting-a-saved-archive). For `rpsbproc`, omit `-i` to process an `rpsblast` or `rpstblastn` `-outfmt 11` archive in memory; `-d` sets the folder with its domain data files. By default `blastdbcheck` checks a random sample of up to 200 sequences in each volume; `-full` checks every sequence ([what it tests](../programs/blastdbcheck.md#what-it-tests)). A database that fails the check raises `SearchError`, whose `output_bytes` holds the report.

```python
pylosat.makeblastdb("-dbtype", "prot", "-title", "proteins", "-out", "proteins", input=fasta_text)
info = pylosat.blastdbcmd("-db", "proteins", "-info").text
masked = pylosat.dustmasker("-outfmt", "fasta", input=nucleotide_fasta).text
```

## Errors

The errors that LOSAT reports derive from `LosatError`: `error.message_bytes` holds the CLI's message for the same failure as bytes, made by the rules of [`losat::api::Error::message()`](rust.md#what-losatapi-offers) (text written before the failure, such as a warning, is not in it), and `str(error)` its text:

- `ArgumentError`: option or value rejected by NCBI's argument reader or LOSAT's option refusals, or pre-read `Records` used with a `Search` whose `program`, `parse_deflines`, or (with `parse_deflines`) query `strand` differs.
- `InputError`: a FASTA input that does not open, or a subject record that the reader refuses (raised by `search.read` as well). Format-specific `-parse_deflines` subject refusals (mixed versioned/unversioned accessions or names with/without accessions) raise `SearchError` during that format's search.
- `SearchError`: search, database, or tool failure, including a refused query record (`search.read` raises nothing for it and keeps the error in `InputRecords.query_error`; a search fails in its batch after `batches` yields or `run_to_file` / `run_into` writes earlier batches, as `-out` does). Multi-format calls fail entirely if any format is refused; rerun without it. In rare cases, a format that fails or is refused on its own command line is still written and the call succeeds, or a format's report differs from what its command line writes; to be sure of a format, run it alone on the command line.

`error.exit_status` is the `int` exit status with which the `losat` command ends for the same failure, so a program replacing a CLI call can exit with that status, for example `sys.exit(error.exit_status)`. For a failure that NCBI BLAST+ reports too, the status is NCBI BLAST+'s and follows which part of NCBI BLAST+ reports the failure (for a tool, the tool's own); it is 1 for a search option's value or search input that the reader refuses (such as a line that is not sequence data) and for LOSAT's own refusals, including those only the library makes (such as an option the library does not take). For a search, 2 is for a database that does not open or a configuration file (`-conffile`) that does not parse, and 3 is for the engine (also for a `-query_loc` range not in the query, a query without letters, or a missing `rpsblast` database). A search gives 4 for running out of memory; 6 for output that is not written, including a message that the `-logfile` file does not take (where NCBI BLAST+ exits without error); and 255 for any other failure, such as an `-outfmt` number out of range or a `-conffile` that does not open. A negative value -N means the CLI is ended by signal N: a tabular report (`-outfmt` 6, 7, 10) that the file of `run_to_file` does not take (for example, on a full disk) gives -6 (SIGABRT), and passing that value to `sys.exit` ends the process with status 250 on Linux and macOS instead. The help text that `-h`, `-help`, or `-help-full` gives as an error of a search has 0 (the CLI prints it and succeeds). The exception class does not tell the status: an unknown option and an `-outfmt` number out of range both raise `ArgumentError`, with 1 and 255.

Every exception also carries what the call wrote before it failed, as bytes, apart from the error's message (empty bytes when it wrote nothing, as for a search's refused option or an input that does not open), and the queries' search messages given by then:

- `error.diagnostics_bytes`: what the CLI writes to stderr before its error. An `InputError` comes before the search starts; the CLI, which reads its subjects before it opens its query, writes nothing before that error, unless its start or what it reads before that input writes something or fails first (a malformed `.ncbirc` line, a `-conffile` that does not load, a refused `-outfmt` value, a `-db` taxid or seqid list, the reader's warnings of the subject records, a subject record refused for the format under `-parse_deflines`; a `-logfile` file, which the CLI opens first and where tblastx, rpsblast and rpstblastn write the error): there the exception is not the CLI's. The CLI then writes a search's error: the message as it is when it is NCBI's (`diagnostics_bytes + message_bytes` is then its stderr; tblastx, rpsblast and rpstblastn with `-logfile` write the error to that file), `Error: `, the message and a newline for LOSAT's own refusals (one with causes in its `Caused by:` form), the message and its last newlines for the others. A tool writes its error there itself, a refused option too, so this is its whole stderr. `run` without reports gives the whole call's diagnostics, earlier batches included; a failing step of `batches` gives what its own batch wrote, the earlier batches having given theirs (the call's are `b"".join(b.diagnostics_bytes for b in seen) + error.diagnostics_bytes`). For both, an error of the query batch size from the environment (`BATCH_SIZE`; blastn's `CHUNK_SIZE`) comes without the run's warnings that the CLI writes before it.
- `error.output_bytes`: a tool's stdout, such as the records that `blastdbcmd -entry_batch` found before it ends with status 1 on an ID it does not find; `b""` for searches.
- `error.reports`: for `run` with reports, one `(outfmt, bytes)` per requested format in the requested order, holding for a format whose search ran the reports of the query batches before the failure, as the CLI's stdout holds them, and `b""` for one whose search did not start; `[]` otherwise (`run_to_file` leaves its report in the file, and `run_into` in `output`).
- `error.query_messages`: the `QueryMessage` values given before the failure: for `run`, those of earlier query batches too (with reports, the first search's); for a failing step of `batches`, those of its own batch. `[]` otherwise, as for `run_to_file`, `run_into`, and the tools.
- `error.bytes_written`: for `run_into`, how many bytes `output` accepted before the failure; `None` for every other call. An exception raised by `output` itself carries `bytes_written` too.

A Ctrl-C between batches (or when a call returns) raises a plain `KeyboardInterrupt`, which carries none of these; inside `run_into`'s `output`, `KeyboardInterrupt` is raised as an exception of `output` and carries `bytes_written`.

## Recipes

These examples reuse `pylosat`, `search`, `query`, `subject`, and `outcome` from [Quick start](#quick-start) (pass a `Database` instead of `subject` for database searches).

### Top subjects of each query

One subject can have multiple HSPs, so taking the first `n` rows of `outcome.hsps` is not the same as taking the first `n` distinct subjects. `outcome.queries()` iterates over every query record, and `QueryHits.subjects()` groups consecutive HSPs by subject and round (with `phi_pattern`, also by pattern occurrence) in hit-list order (the order of that query's rows in `-outfmt 6`; `sorthits` reorders only the [`0`–`4` reports](../output-formats.md#pairwise-and-query-anchored-text-0-to-4)).

In `psiblast` and `deltablast`, iterate `q.rounds()` to keep rounds separate. In `deltablast` with subject sequences (not a `Database`), round `1` lists the subjects in the order of the input, as its reports do, not the best first: sort them by `s.hsps[0].bit_score` before you take the first `n`. With `phi_pattern`, round 1 lists hits per pattern occurrence (`hsp.occurrence`), so a subject found for several occurrences comes back as one entry for each, and even one round's `subjects()[:5]` can list one subject more than once.

```python
for q in outcome.queries():
    top = q.subjects()[:5]
    print(q.q_idx, [(s.s_idx, s.hsps[0].subject_id, s.hsps[0].bit_score) for s in top])
```

Avoid small reporting caps such as `max_target_seqs=1`: dropped ties and runners-up cannot be recovered afterwards, and `max_target_seqs` below `5` posts a warning in `outcome.diagnostics` advising at least five matches (reaching `max_target_seqs` subjects or `max_hsps` HSPs means more hits may have been dropped). To keep all subjects tied for the highest unrounded score instead of taking a fixed prefix, group `outcome.hsps` by `("q_idx", "s_idx")` (and `"round"` in `psiblast` and `deltablast`) in Polars, pandas, or PyArrow.

### Reciprocal best hits

Run two separate searches (`a` against `b`, and `b` against `a`) so each direction keeps its own search space and ranking. Match pairs by 0-based record index (`q_idx` and `s_idx`), which stays unique even when FASTA IDs repeat:

```python
def first_subject(run_outcome):
    return {q.q_idx: subs[0].s_idx for q in run_outcome.queries() if (subs := q.subjects())}

a = pylosat.Sequences.from_fasta("a.faa")
b = pylosat.Sequences.from_fasta("b.faa")
blastp = pylosat.Search("blastp", evalue=1e-5)
best_ab = first_subject(blastp.run(a, b))
best_ba = first_subject(blastp.run(b, a))
rbh = [(q, s) for q, s in best_ab.items() if best_ba.get(s) == q]
```

Ties and caps work as under [Top subjects of each query](#top-subjects-of-each-query): `subs[0]` keeps one of several tied subjects. To require a unique top subject in both directions, compare unrounded `bitscore` per `("q_idx", "s_idx")` (and `"round"` in `psiblast` and `deltablast`) in `outcome.hsps`.

### Query coverage

Query coverage is reported as an integer percentage in tabular output (`-outfmt` `6`, `7`, `10`, `20`; [Output formats](../output-formats.md#field-names)) and in `outcome.hsps` when requested with `columns=` ([Choosing table columns](#choosing-table-columns)). LOSAT computes query-side coverage only, not subject-side coverage ([Subject coverage](#subject-coverage)):

| Field | Scope | Meaning |
| :--- | :--- | :--- |
| `qcovhsp` | One HSP | Percentage of the query covered by that HSP (translated queries: see below). |
| `qcovs` | One subject | Percentage of the query covered by the union of that subject's HSPs (overlaps counted once). |
| `qcovus` | One subject (`blastn` only) | Like `qcovs`, excluding parts whose subject coordinates were already covered by an earlier HSP of that subject (`N/A` in other programs). |

```python
covered = search.run(query, subject, outfmt="6 std qlen slen qcovs qcovhsp qcovus")
print(covered.reports[0].text)
```

All three fields use the same rounding rule (adding `0.5` below `99`, then truncating to an integer). `qcovs` and `qcovhsp` can still differ on a single HSP because of their denominators: in gapped `blastx`, `qcovhsp` divides the HSP's aligned residues by the length of its reading frame, whereas `qcovs` divides covered nucleotides by `qlen`. In `tblastx` and ungapped `blastx`, a subject with two or more HSPs gets `qcovhsp` from the HSP's residues over `qlen` nucleotides (a third of the share the HSP covers), and a subject with one HSP from its nucleotides over `qlen`, as in NCBI BLAST+ 2.17.0.

### Subject coverage

A 100-residue query aligned in full against 100 residues of a 1,000-residue subject has 100% query coverage but 10% subject coverage. NCBI BLAST+ 2.17.0 has no subject-coverage column either, so compute it in your own code from `outcome.hsps`: merge each subject's 0-based half-open plus-strand `hsp.subject_range` intervals, sum their lengths and divide by `hsp.subject_length` (`slen`):

```python
def subject_covered(hsps):
    merged = []
    for r in sorted((hsp.subject_range for hsp in hsps), key=lambda r: (r.start, r.stop)):
        if merged and r.start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], r.stop)
        else:
            merged.append([r.start, r.stop])
    return sum(stop - start for start, stop in merged)

for q in outcome.queries():
    for s in q.subjects():
        covered = subject_covered(s.hsps)
        slen = s.hsps[0].subject_length
        cov = covered / slen
        print(q.q_idx, s.s_idx, s.round, s.hsps[0].subject_id, f"{covered}/{slen}", f"{cov:.1%}")
```

Merging overlapping or touching intervals counts each covered subject position once, in the subject's nucleotide or residue unit for that program, over the whole record also with `subject_loc` ([Coordinates and lengths](#coordinates-and-lengths)). `QueryHits.subjects()` can list one subject in several entries ([Top subjects of each query](#top-subjects-of-each-query)); to count it once per round, group `q.hsps` by `s_idx` and `round` yourself.

### Re-formatting a saved archive

Save a BLAST archive (`-outfmt 11`) to generate other formats or column sets later without re-running the search, using [`blast_formatter`](#tools) ([`blast_formatter` reference](../programs/blast_formatter.md)):

```python
saved = search.run(query, subject, outfmt=["11", "6"])
archive = saved.reports[0].bytes
reformatted = pylosat.blast_formatter(
    "-archive", "-", "-outfmt", "6 std qlen slen qcovs", input=archive
)
print(reformatted.text)
```

Reformatting an archive to `-outfmt 6` produces the same bytes as writing `-outfmt 6` during the search, except in `psiblast` and `deltablast` with rounds, whose search report also holds `Search has CONVERGED!` lines that `blast_formatter` does not write. In `deltablast` with `show_domain_hits=True`, the archive of one round leaves the domain hits out, so the new report has none; with `num_iterations` other than `1` they are text in front of the archive, and `blast_formatter` cannot read it (`Invalid input format for BLAST Archive.`), as in NCBI BLAST+.

In `rpsblast` and `rpstblastn`, `positive` and `ppos` count positive scores after reformatting an archive, and identities in the search's own tables, as in NCBI BLAST+. A `-subject` archive reformats on its own; a `-db` archive requires the same local database to be available when `blast_formatter` runs.

### Comparing with an earlier run byte for byte

With the same LOSAT version, inputs, database, and options, `report.bytes` matches the LOSAT command line's report byte for byte; where a report names the input file (such as `-outfmt 0` and `7`), give `Sequences` the command line's file name ([Inputs](#inputs)), and `-outfmt 17` SAM omits `@PG` `CL:` in library calls ([SAM output](../differences.md#sam-output-the-cl-tag)). It also matches NCBI BLAST+ 2.17.0 byte for byte in formats without a version line, such as `6`, `8`, `9`, `10`, `12`, and `20`; the others differ in the [version line](../differences.md#the-version-line-and-the-error-prefixes-name-losat), and [Differences from NCBI BLAST+](../differences.md) lists the intentional differences.

```python
from pathlib import Path

old_file_bytes = Path("old.tsv").read_bytes()
report = search.run(query, subject, outfmt="6").reports[0]
print(report.bytes == old_file_bytes)
```

Byte equality of `-outfmt 6` covers reported rows only ([zero-hit and unsearched queries write none](#no-hits-against-not-searched)), so compare `outcome.diagnostics` as well when negative queries matter. Record `pylosat.ENGINE_VERSION`, `search.program`, and `search.argv` alongside outputs to track how a run was produced.

### Coordinates and lengths

Table columns (`qstart`, `qend`, `sstart`, `send`) and `Hsp` endpoints (`q_start`, `q_end`, `s_start`, `s_end`) are 1-based inclusive, with start greater than end on the minus strand. `hsp.query_range` and `hsp.subject_range` convert them to 0-based half-open `slice(start, stop, 1)` intervals on the record's plus strand (for example, `500` to `441` becomes `slice(440, 500, 1)`): because `step` is `1`, compare against a 3-argument slice, take span length as `r.stop - r.start`, and reverse-complement sliced nucleotide strings yourself when `hsp.subject_strand == "minus"` (or `hsp.query_strand == "minus"`).

| Program | Query coordinates and `qlen` | Subject coordinates and `slen` | `length` (alignment columns, gaps included) |
| :--- | :--- | :--- | :--- |
| `blastn` | nucleotides | nucleotides | nucleotide columns |
| `blastp`, `psiblast`, `deltablast`, `rpsblast` | residues | residues | residue columns |
| `blastx`, `rpstblastn` | nucleotides | residues | residue columns |
| `tblastn` | residues | nucleotides | residue columns |
| `tblastx` | nucleotides | nucleotides | residue columns |

In translated searches, `length` counts aligned residue columns including gaps while translated-side coordinates and `qlen`/`slen` count nucleotides (for example, a 120-residue `tblastn` HSP spans 360 subject nucleotides without gaps, or 342 with 6 subject-gap residues). With `query_loc`, `qlen` (so also the coverage denominator) is the requested range length while coordinates stay on the full record; `subject_loc` keeps `slen` as the full record length.

```python
for hsp in outcome.hsps[:5]:
    qr, sr = hsp.query_range, hsp.subject_range
    print(hsp.q_start, hsp.q_end, qr, qr.stop - qr.start, sr, hsp.subject_strand)
```

### "No hits" against "not searched"

A query with no rows in `-outfmt 6` or `outcome.hsps` was searched without a hit, or was not searched at all (for example, a query of `N` only). `q.stats` is `None` for a query that was not searched, and its message says why, if there is one:

```python
for q in outcome.queries():
    if q.stats is None:
        why = " ".join(message.text for message in outcome.messages_of(q))
        print(q.q_idx, "not searched:", why or "no message")
    else:
        print(q.q_idx, len(q.hsps), "hits")
```

In `deltablast`, a query without letters or of `X` only is not skipped: it ends the search with `SearchError`, as on the command line. Against a profile database of several volumes, such as CDD, `rpsblast` and `rpstblastn` give no query messages, as in NCBI BLAST+. In the other searches, two kinds of unsearched query have no message: a `blastx`, `tblastx`, or `rpstblastn` query with nothing left after translation and masking (all `N`, shorter than 3 letters, or masked whole) when another query of its batch was searched, and a query that ends two letters or more before `query_loc` starts. In a `phi_pattern` search, the hits of a query that follows records without letters stand under the first of those records, whose `stats` is `None`.

Typed results omit the IDs of zero-hit queries; a report such as `-outfmt 7` or `0` keeps every query's ID. Reports tell the two cases apart only partly:

| `-outfmt` | Searched, no hits | Not searched |
| :--- | :--- | :--- |
| `7` | `# 0 hits found` | `# 0 hits found` if another query of its batch was searched, and always in `rpsblast` and `rpstblastn` against several volumes; otherwise only the header lines up to `# Database:` |
| `0` | the query's effective search space, Lambda, K and H | effective search space `0`; Lambda, K and H `-1.00` if no query of its batch was searched, otherwise none |
| `5`, `13`–`16` | the query's messages, if it has any (such as an `O` replaced by `X`) | the message that says why, where there is one |
| `6`, `10`, `20` | no rows | no rows |

In multi-round `psiblast` and `deltablast`, `# BLAST processed` counts each round that ran for each query. In `deltablast`, also with one round, it counts the domain section of each query too (`show_domain_hits=True`), and with subject sequences it counts round 1 once for each subject.

### From a Biopython `SeqRecord`

[`Sequences.from_pairs`](#inputs) takes an iterable of `(title, sequence)` pairs and writes each as a FASTA `>title` header and sequence line (neither string may contain `\r` or `\n`). For FASTA records read with `Bio.SeqIO`, `record.description` already starts with `record.id`, so passing `(record.description, str(record.seq))` preserves both ID and title (`SeqIO` drops trailing spaces of the `>` line, which `-outfmt 11` keeps when the file itself is searched):

```python
from Bio import SeqIO

records = list(SeqIO.parse("query.fna", "fasta"))
bio_query = pylosat.Sequences.from_pairs((record.description, str(record.seq)) for record in records)
bio_outcome = search.run(bio_query, subject, outfmt="6")
```

### Moving from Biopython's `Bio.Blast.Applications`

Biopython removed `Bio.Blast.Applications` (wrappers such as `NcbiblastnCommandline`) in release 1.86 along with `Bio.Application` (obsolete since 1.79, deprecated in 1.82), pointing callers to the standard library `subprocess` module instead. To run those searches in-process with `pylosat`, pass the search flags to [`Search.from_argv`](#options) and move `-query`, `-subject`, `-db`, `-out`, and `-outfmt` (and `-in_pssm`, `-in_msa`, `-phi_pattern`, as under [Options](#options)) to `run` or `run_to_file`; `pylosat` has no counterpart of `-import_search_strategy` or `-export_search_strategy`. Because `report.text` holds the command line's report, existing parsers such as `Bio.SearchIO` read it directly (for `-outfmt 6`, pass `"blast-tab"` without `comments=True`, adding `fields=[...]` for custom columns):

```python
import io
from Bio import SearchIO

migrated = pylosat.Search.from_argv("blastn", ["-task", "megablast", "-evalue", "1e-5"])
res = migrated.run(query, subject, outfmt="7")
parsed = list(SearchIO.parse(io.StringIO(res.reports[0].text), "blast-tab", comments=True))
```

## Scope and guarantees

`pylosat` never changes sequences, options, or statistics, never splits a search's queries, subjects, or database into several searches whose results are joined (a call of several formats may search a format again on the same inputs; its report and error, and the call's messages where that format supplies them, are then those of that search), and never rewrites, filters, or regenerates CLI report bytes. Sequences, headers, file names, and results are never sent over the network; the extension calls no NCBI program and starts no process. Searches stop only between query batches; Arrow, pickle, and Python types are `pylosat` formats, not NCBI output ([Python binding boundary](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md)).
