<!-- description: Run BLAST searches in Python without a subprocess using LOSAT's pylosat library, returning CLI reports and zero-copy Arrow HSP tables for pandas and Polars. -->

# Python (`pylosat`)

`pylosat` runs LOSAT in-process on CPython 3.10 and later, taking CLI options and FASTA input and returning byte-for-byte CLI reports plus a zero-copy HSP table for pandas, Polars, and PyArrow.

## Installation

```bash
pip install pylosat
```

[PyPI](https://pypi.org/project/pylosat/) provides wheels for CPython 3.10 and later on Linux (`x86_64`, `aarch64`; glibc 2.17 or later), macOS (`arm64`, `x86_64`), and Windows (`x64`); other platforms build from sdist with Rust 1.92 or later ([rustup](https://rustup.rs/)). Build from Git with [maturin](https://www.maturin.rs/) (`maturin develop` installs into the active virtual environment):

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

`pylosat.PROGRAMS` lists `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, and `psiblast`. Top-level functions run `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, and `blast_formatter` ([below](#database-and-masking-tools)). `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, and `cleanup-blastdb-volumes.py` are [CLI-only](../installation.md).

## Options

`Search(program, **options)` takes dashless CLI keywords (`evalue=1e-5` for `-evalue 1e-5`, `ungapped=True` for `-ungapped`), typed per program in the package stubs. Unknown keywords or wrong Python types raise `TypeError`; NCBI's CLI argument reader checks the rest, raising `ArgumentError` with CLI stderr text (NCBI usage and error lines, or, for an NCBI option that LOSAT does not run, its refusal text).

```python
desc = pylosat.describe("blastp")          # the options, from the engine's own table
for param in desc.parameters[:5]:
    print(param.flag, param.value_kind, param.default)

# or the words of a command line, after the program name
search = pylosat.Search.from_argv("blastn", ["-task", "dc-megablast", "-evalue", "1e-5"])
```

`-query`, `-subject`, `-db`, `-in_pssm`, `-in_msa`, `-phi_pattern`, `-out`, `-outfmt`, `-import_search_strategy`, and `-export_search_strategy` are excluded from `Search` (`pylosat` neither reads nor writes search strategy files); pass inputs, `psiblast` `phi_pattern` (bytes or path), formats, and output paths to `run`, `batches`, or `run_to_file`. `psiblast` runs its rounds (`num_iterations`) as the CLI does, writes `out_pssm` and `out_ascii_pssm` (`save_pssm_after_last_round`, `save_each_pssm`) where the CLI does, and takes `msa_master_idx` and `ignore_msa_master` on `Search` (valid only with an `Alignment` query; other queries fail with the CLI argument error).

## Inputs

| Input | CLI role | Behavior |
| :--- | :--- | :--- |
| `Sequences.from_fasta(path)` | `-query` / `-subject` | Reads FASTA (inflating `.gz`, `.bz2`, `.zst`); the reports show `name=...` where the CLI shows the file name (default: the path). |
| `Sequences.from_text(text)` / `Sequences.from_pairs([(title, sequence), ...])` | `-query` / `-subject` | In-memory FASTA. |
| `Database(name)` | `-db name` | Found as the CLI finds it (`BLASTDB`, `.ncbirc`; [BLAST databases](../databases.md)); database-search options (`taxids`, `seqidlist`, ...) go to `Search`. `hsp.s_idx` is the sequence's ordinal ID, the same in every search of that database. |
| `Pssm.from_file(path)` | `-in_pssm path` (`psiblast`, `tblastn`) | A PSSM file as `psiblast -out_pssm` writes it; its sequence is the one query (query `0`). |
| `Alignment.from_file(path)` | `-in_msa path` (`psiblast`) | A Clustal, FASTA, PHYLIP, NEXUS, Sequin, or MultAlin alignment, which the search reads as the CLI does (a file it cannot read fails with the CLI's message) and builds its PSSM from as NCBI BLAST+ does; the master row (first row or `msa_master_idx`) is the one query (query `0`). |

```python
search = pylosat.Search("blastn", taxids="9606", evalue=1e-5, num_threads=4)
outcome = search.run(query, pylosat.Database("core_nt"), outfmt="6")
```

## Results

`search.run(...)` returns an `Outcome` (all search outputs support `pickle` for process pools):

- **`outcome.reports`**: `Report` per requested format in order (`report.bytes`, `report.text`, `report.spans[hsp.index]` byte slice per HSP row or section).
- **`outcome.hsps`**: `HspTable` in final hit-list order, zero-copy via Arrow PyCapsule (`polars.DataFrame(hsps)`, `pyarrow.table(hsps)`, `pandas.DataFrame.from_arrow(hsps)`); no Arrow dependency required.
- **`outcome.query_stats[q]`**: query `q` stats—`eff_space` (effective search space), `hsp_len` (length adjustment), and Karlin-Altschul `lambda_`, `kappa` (K), `entropy` (H).
- **`outcome.diagnostics`** / **`outcome.diagnostics_bytes`**: CLI stderr text and bytes.

Decoded CLI and ID strings (`outcome.diagnostics`, `FileOutcome.diagnostics`, `ToolOutput.text`, `ToolOutput.diagnostics`, `str(error)`, `qaccver`, `saccver`, `hsp.query_id`, `hsp.subject_id`) replace each maximal ill-formed UTF-8 subpart with `U+FFFD` (`bytes.decode("utf-8", "replace")`); raw ID bytes remain in `report.bytes[report.spans[hsp.index]]`.

`HspTable` has 32 columns (unrounded engine numbers; read formatted text from `Report`; `qframe` and `sframe` are null when untranslated, where reports print a number):

| Columns | Meaning |
|:---|:---|
| `qaccver`, `saccver`, `pident`, `length`, `mismatch`, `gapopen`, `qstart`, `qend`, `sstart`, `send`, `evalue`, `bitscore` | `-outfmt 6` columns |
| `score`, `nident`, `positive`, `gaps`, `qlen`, `slen`, `qframe`, `sframe`, `sstrand`, `qseq`, `sseq` | Additional `-outfmt` columns |
| `query_strand`, `sum_n`, `comp_adjust_method`, `index`, `q_idx`, `s_idx`, `rank`, `round`, `occurrence` | Query strand, sum-statistics linked HSP count, composition-based statistics method, 0-based hit-list/query/subject/per-query indices, `psiblast` round, 1-based PHI-BLAST pattern occurrence (null in other searches and rounds) |

`outcome.hsps[i]` returns an `Hsp` with Rust field names (`bit_score`, `e_value`, `q_start`, ...), 1-based coordinates, and 0-based plus-strand slices (`hsp.query_range`, `hsp.subject_range`). `outcome.queries()` and `QueryHits.subjects()` group rows by query and subject. In `psiblast`, each query's rounds follow one another in the table, round `1` first, and `hsp.round` is the round that found the HSP (`1` in other programs); `outcome.rounds[q]` gives per-round stats and convergence (`Search has CONVERGED!`), and `outcome.queries()[q].rounds()` pairs each round's HSPs and stats.

## Files and batched searches

`run_to_file` is the CLI's `-out`: use it for large reports and for `-outfmt 13` and `14`, whose side files are written next to `path`. It returns a `FileOutcome` holding the CLI's stderr (`diagnostics_bytes`, `diagnostics`):

```python
written = search.run_to_file(query, subject, outfmt="14", path="report.xml")
print(written.diagnostics)
```

`search.batches(query, subject)` runs one NCBI query batch at a time, holding one batch in memory while yielding the full search's rows and stats; leaving the loop stops the search:

```python
batches = search.batches(query, subject)
for batch in batches:
    print(f"{batch.query_indices.stop} of {batches.query_count} queries")
    hits = polars.DataFrame(batch.hsps)
```

Searches release the GIL. Ctrl-C takes effect between query batches (`batches` and reportless `run`) or when `run` returns (with reports).

## Database and masking tools

`makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, and `blast_formatter` take CLI words plus `input=` (text or bytes for stdin: in-memory FASTA databases, `blastdbcmd -entry_batch -`, in-memory masking, `-outfmt 11` archive reformatting) and return `ToolOutput` (the tool's stdout as `.bytes` and `.text`, its stderr as `.diagnostics_bytes` and `.diagnostics`). `makeblastdb` requires `-title` with stdin.

```python
pylosat.makeblastdb("-dbtype", "prot", "-title", "proteins", "-out", "proteins", input=fasta_text)
info = pylosat.blastdbcmd("-db", "proteins", "-info").text
masked = pylosat.dustmasker("-outfmt", "fasta", input=nucleotide_fasta).text
```

## Errors

The errors that LOSAT reports derive from `LosatError`: `error.message_bytes` holds the CLI's message for the same failure as bytes, made by the rules of [`losat::api::Error::message()`](rust.md#what-losatapi-offers) (text written before the failure, such as a warning, is not in it), and `str(error)` its text:

- `ArgumentError`: option or value rejected by NCBI's argument reader or LOSAT's option refusals.
- `InputError`: a FASTA input that does not open, or a subject record that the reader refuses. Format-specific `-parse_deflines` subject refusals (ranged Seq-ids in `-outfmt 11`; mixed versioned/unversioned accessions or names with/without accessions elsewhere) raise `SearchError` during that format's search.
- `SearchError`: search, database, or tool failure, including a refused query record (failing in its batch after `batches` yields or `run_to_file` writes earlier batches, as `-out` does). Multi-format calls fail entirely if any format is refused; rerun without it.

## Scope and guarantees

`pylosat` never changes sequences, options, or statistics, never splits one search into several searches whose results are joined, and never rewrites, filters, or regenerates CLI report bytes. Sequences, headers, file names, and results are never sent over the network; the extension calls no NCBI program and starts no process. Searches stop only between query batches; Arrow, pickle, and Python types are `pylosat` formats, not NCBI output ([Python binding boundary](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-PYTHON-BINDING-BOUNDARY.md)).
