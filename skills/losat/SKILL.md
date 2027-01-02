---
name: losat
description: Run local BLAST sequence similarity searches and build or query local BLAST databases with LOSAT, a single-executable Rust reimplementation of NCBI BLAST+. Use when a user asks to run BLAST, blastn, blastp, blastx, tblastn, tblastx, psiblast, deltablast, rpsblast, or rpstblastn; compare nucleotide or protein FASTA files; find homologs or conserved domains; match contigs, reads, genes, or proteins; make a BLAST database with makeblastdb; mask or inspect local BLAST databases; or run local BLAST searches from Python with pylosat. Do not use for searches on NCBI servers.
license: MIT
---

# LOSAT

LOSAT is a single-executable (`losat`) Rust reimplementation of NCBI BLAST+ local search programs, database tools, and `rpsbproc`, requiring no NCBI BLAST+ installation. It is independent of NCBI and is not affiliated with or endorsed by it.

## 1. When to use LOSAT

Use LOSAT for local sequence similarity searches against FASTA files (`-subject`) or local BLAST databases (`-db`, format versions 4 and 5, interchangeable with NCBI BLAST+): `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn`, plus database, masking, archive, and domain tools (`makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`, `blast_formatter`, `rpsbproc`). On the release test set, output matches NCBI BLAST+ apart from the version line, `LOSAT` error prefixes, and documented differences, and is the same at every `-num_threads`.

Do not use LOSAT when the task requires:
- **NCBI servers:** `-remote`, `-entrez_query`, `blast_formatter -rid`, and `windowmasker -mk_counts -infmt seqids` are refused.
- **Omitted NCBI tools:** `blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl`, `get_species_taxids.sh`.
- **Deferred features:** `makeprofiledb -dbtype cobalt`, or `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn` (and binary or XML strategy files).

Use NCBI BLAST+ for those cases.

## 2. Install

Check whether `losat` is already on `PATH` first:

```bash
losat --version
```

If `losat` is not installed, **ask the user before installing** unless they already asked you to install it, because installing changes their environment.

- **Bioconda** (Linux and macOS; `mamba` or `pixi` with `bioconda` and `conda-forge` also work):
  ```bash
  conda install -c bioconda -c conda-forge losat
  ```
- **PyPI** (Linux, macOS, and Windows; `pipx install losat` and `uv tool install losat` also work):
  ```bash
  pip install losat
  ```
- **crates.io** (requires Rust 1.92+, not 1.97.0):
  ```bash
  cargo install --locked losat
  ```
- **Pre-built archives (Linux, macOS, Windows, WASI) and source builds:** see [Installation](https://satoshikawato.github.io/LOSAT/installation.html) and [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases).

`pylosat` is a Python library only and does not provide the `losat` command. Existing pipelines that call `blastn` or `makeblastdb` directly can use `losat --install-shims [DIR]` (ask first; see [Coming from NCBI BLAST+](https://satoshikawato.github.io/LOSAT/from-ncbi-blast.html)).

## 3. Choosing the program and `-task`

| Query | Subject / database | Similarity / goal | Program | `-task` |
| :--- | :--- | :--- | :--- | :--- |
| Nucleotide | Nucleotide | Highly similar sequences | `blastn` | `megablast` (default) |
| Nucleotide | Nucleotide | Divergent sequences | `blastn` | `blastn` |
| Nucleotide | Nucleotide | Cross-species matches | `blastn` | `dc-megablast` |
| Nucleotide | Nucleotide | Short queries | `blastn` | `blastn-short` |
| Nucleotide | Nucleotide | Distant coding homology (6-frame vs 6-frame) | `tblastx` | none |
| Protein | Protein | General protein homologs | `blastp` | `blastp` (default) or `blastp-fast` |
| Protein | Protein | Short peptides | `blastp` | `blastp-short` |
| Protein | Protein | Distant protein homologs (iterative PSSM) | `psiblast` | none (`-num_iterations N`) |
| Nucleotide | Protein | Encoded proteins in contigs, transcripts, or reads (6-frame) | `blastx` | `blastx` (default) or `blastx-fast` |
| Protein | Nucleotide | Proteins (or `-in_pssm`) against genomes or contigs (6-frame) | `tblastn` | `tblastn` (default) or `tblastn-fast` |

For conserved-domain profile databases such as CDD (`-db` only; `-subject` is rejected), use `rpsblast` (protein query) or `rpstblastn` (nucleotide query); `deltablast` searches a domain database (`-rpsdb`) to build a round-1 PSSM for protein searches. For non-standard genetic codes, pass `-query_gencode` (`blastx`, `tblastx`, `rpstblastn`) or `-db_gencode` (`tblastn`, `tblastx`; with `-subject`, LOSAT applies `-db_gencode`, whereas NCBI BLAST+ uses code 1).

## 4. Common commands

Options use single dashes (`-evalue`, not `--evalue`). Run `losat <program> -help` for every option; add `-out FILE` to write to a file instead of standard output, and `-max_target_seqs N` (default `500`) to set the maximum subjects kept per query. The default `-evalue` is `10` (`1000` for `blastn-short`, `20000` for `blastp-short`), so pass a stricter cutoff such as `-evalue 1e-5` when you do not want weak matches.

- **Search FASTA against FASTA (`-subject`, no database build needed):**
  ```bash
  losat blastn -query query.fna -subject subject.fna -evalue 1e-5 -outfmt 6
  ```
  (Add `-task blastn` for divergent nucleotide matches; `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, and `deltablast` also accept `-subject`.)

- **Make a BLAST database and search it (`-dbtype nucl` for nucleotide, `prot` for protein):**
  ```bash
  losat makeblastdb -in subject.fna -dbtype nucl -out nucl_db
  losat blastn -query query.fna -db nucl_db -evalue 1e-5 -outfmt 6
  ```
  (For protein FASTA, use `-dbtype prot` with `blastp`.)

- **Tabular output with named columns** (quote `6` followed by space-separated field names; `-outfmt 7` adds `#` comment lines):
  ```bash
  losat blastn -query query.fna -subject subject.fna -evalue 1e-5 -outfmt "6 qseqid sseqid pident length evalue bitscore qcovs"
  ```

- **More threads** (`-num_threads` works for both `-db` and `-subject`, with identical output at every count):
  ```bash
  losat blastn -query query.fna -db nucl_db -evalue 1e-5 -num_threads 4 -outfmt 6
  ```

- **Compressed FASTA** (`.gz`, `.bz2`, and `.zst` are decompressed by filename suffix for `-query`, `-subject`, and `makeblastdb -in`; search programs inflate to a temporary file beside the input or in `TMPDIR`, while `makeblastdb` streams. `-query -` reads plain FASTA without decompressing, so decompress first when piping to avoid the temporary file):
  ```bash
  losat blastn -query reads.fna.gz -db nucl_db -evalue 1e-5 -num_threads 4 -outfmt 6
  gzip -dc reads.fna.gz | losat blastn -query - -db nucl_db -evalue 1e-5 -num_threads 4 -outfmt 6
  ```

## 5. Reading `-outfmt 6`

`-outfmt 6` writes one tab-separated line per alignment (HSP) with no header and 12 default columns in order:

1. `qaccver` — Query sequence ID
2. `saccver` — Subject sequence ID
3. `pident` — Percent identity
4. `length` — Alignment length
5. `mismatch` — Mismatches
6. `gapopen` — Gap openings
7. `qstart` — Query start (1-based)
8. `qend` — Query end (1-based)
9. `sstart` — Subject start (1-based)
10. `send` — Subject end (1-based)
11. `evalue` — Expect value
12. `bitscore` — Bit score

On any nucleotide side, start is greater than end on the minus strand: `sstart > send` on subject hits (`blastn`, `tblastn`, `tblastx`) and `qstart > qend` on query hits (`blastx`, `tblastx`, `rpstblastn`). For translated reading frames, request `qframe` (`blastx`, `rpstblastn`), `sframe` (`tblastn`), or `qframe` and `sframe` (`tblastx`); values are `1` to `3` on the plus strand (no `+` sign) and `-1` to `-3` on the minus strand.

To cut out a 1-based nucleotide region from a database built with `makeblastdb -parse_seqids`, run `losat blastdbcmd -db DB -entry ID -range LOW-HIGH -strand plus` (for query hits such as `blastx`, build the database from the query FASTA). `-range` requires `LOW <= HIGH`, so when `sstart > send` or `qstart > qend`, put the smaller coordinate first and pass `-strand minus`.

Use `-outfmt 7` for `#` comment lines (program, query, database, fields, hit count), `-outfmt 20` for CSV with a header line, or see [Output formats](https://satoshikawato.github.io/LOSAT/output-formats.html) for pairwise text (`0`), XML (`5`), archive (`11`), JSON (`15`; `13` requires `-out`), SAM (`17`, `blastn` only), and custom fields (`qlen`, `slen`, `qcovs`, `qcovhsp`, `qseq`, `sseq`, `stitle`, `sstrand`, `qframe`, `sframe`).

## 6. When LOSAT stops with an error

When an option or setting is unsupported, LOSAT exits with status `1` and names the option and program (for example, `Error: the NCBI BLAST+ option -remote is not supported by LOSAT's BLASTN`). **Tell the user which option was refused and why; do not drop or substitute the option silently.** If you see `Error: Unknown argument`, check single-dash flag spelling with `losat <program> -help`.

Reference pages:
- [What LOSAT refuses](https://satoshikawato.github.io/LOSAT/refusals.html)
- [Differences from NCBI BLAST+](https://satoshikawato.github.io/LOSAT/differences.html)
- [Troubleshooting](https://satoshikawato.github.io/LOSAT/troubleshooting.html)

## 7. From Python (`pylosat`)

Install the Python library (Python 3.10+; ask the user first unless requested; brings no `losat` command):

```bash
pip install pylosat
```

Smallest complete search (pass `pylosat.Database("nucl_db")` instead of `subject` for `-db`):

```python
import pylosat

search = pylosat.Search("blastn", task="megablast", evalue=1e-5, num_threads=4)
query = pylosat.Sequences.from_fasta("query.fna")
subject = pylosat.Sequences.from_fasta("subject.fna")
outcome = search.run(query, subject, outfmt="6")
print(outcome.reports[0].text)
```

`outcome.hsps` is a `pylosat.HspTable` (Arrow PyCapsule; `pylosat` itself needs no `pyarrow`). Convert it with `polars.DataFrame(outcome.hsps)`, `pyarrow.table(outcome.hsps)`, or `pandas.DataFrame.from_arrow(outcome.hsps)` (requires pandas 3.0+ and `pyarrow`), or index `outcome.hsps[i]` (1-based coordinates and 0-based plus-strand slices `hsp.query_range`, `hsp.subject_range`).

`pylosat.Search` runs all nine search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`), and top-level `pylosat` functions of the same names run the 12 database, masking, archive, and domain tools; the only CLI-only program is `cleanup-blastdb-volumes.py`. Search strategy files (`-import_search_strategy`, `-export_search_strategy`) also need the CLI. `pylosat` 0.2.0 lacks `deltablast`, `rpsblast`, `rpstblastn`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, and `rpsbproc`; use the CLI for them there. See [Python (`pylosat`)](https://satoshikawato.github.io/LOSAT/libraries/python.html).

## 8. Privacy

Searches run locally on this computer. The command line refuses NCBI-server options (`-remote`, `-entrez_query`, `blast_formatter -rid`, `windowmasker -mk_counts -infmt seqids`) and does not read `BLAST_USAGE_REPORT` (no telemetry). In `pylosat`, sequences, headers, file names, and results are never sent over the network.
