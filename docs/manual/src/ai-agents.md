<!-- description: Use LOSAT from an AI coding agent: one-line install commands, NCBI BLAST+ syntax, program-name shims, refusal rules, and a short pylosat Python example. -->

# For AI agents

LOSAT is an independent Rust reimplementation of the local search and database tools of NCBI BLAST+ 2.17.0 in one executable (`losat`), not affiliated with or endorsed by NCBI.

## Install

Install the `losat` command via Bioconda, PyPI, or crates.io, or install `pylosat` for Python (a library that brings no `losat` command):

```bash
# Bioconda (Linux and macOS)
conda install -c bioconda -c conda-forge losat

# PyPI (Linux, macOS, and Windows; also pipx or uv tool)
pip install losat

# crates.io (Rust 1.92 or later)
cargo install --locked losat

# Python library (CPython 3.10 or later; brings no losat command)
pip install pylosat
```

See [Installation](installation.md) for pre-built archives (including Windows `losat.exe`), WASI modules, and source builds.

## Run

NCBI BLAST+ 2.17.0 commands work with `losat` in front (`losat blastn ...`, `losat makeblastdb ...`, single-dash flags).

For scripts calling `blastn` or `makeblastdb` directly, run `losat --install-shims [DIR]` (default: `losat`'s folder) and prepend `DIR` to `PATH`. It writes all 22 program names as symlinks on Linux and macOS, and hard links on Windows (copies of `losat.exe` in v0.2.0 or where Windows cannot link), exiting `1` without changes if a non-LOSAT file with one of those names already exists ([Coming from NCBI BLAST+](from-ncbi-blast.md)).

Copy-and-paste example (build a database, search it, print chosen tabular columns):

```bash
printf '>s1\nATGGCTAGCCTGAAACGTTTCGACCAGTACCTGGTGATCACCGAGAACCTGCTGAAGTAA\n' > subject.fna
printf '>q1\nATGGCTAGCCTGAAACGTTTCGACCAGTACCTGGTGATCACCGAGAACCTGCTGAAGTAA\n' > query.fna
losat makeblastdb -in subject.fna -dbtype nucl -out subject_db
losat blastn -query query.fna -db subject_db -evalue 1e-5 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore"
```

## What to rely on and what not

- Options that LOSAT does not run (such as `-remote`, `-entrez_query`, `blast_formatter -rid`, or `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn`) stop before searching with exit status `1` and an error naming the option. An error is an answer, not a reason to drop the option silently.
- `losat <program> -help` prints NCBI's help; an option shown there may still be refused by LOSAT, while `-xmlhelp` (except `cleanup-blastdb-volumes.py`) omits options refused by name.
- Output matches NCBI BLAST+ 2.17.0 `-num_threads 1` at every `-num_threads`, apart from documented differences such as version lines, `LOSAT` error prefixes, `.gz`/`.bz2`/`.zst` FASTA decompression, multi-threaded `-subject`, and `-db_gencode` on local `-subject` in `tblastx` and `tblastn`.
- Check [What LOSAT refuses](refusals.md) and [Differences from NCBI BLAST+](differences.md) instead of guessing.

## From Python

`pylosat` runs `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, and `psiblast` in-process:

```python
import pylosat

seq = "ATGGCTAGCCTGAAACGTTTCGACCAGTACCTGGTGATCACCGAGAACCTGCTGAAGTAA"
query = pylosat.Sequences.from_pairs([("q1", seq)])
subject = pylosat.Sequences.from_pairs([("s1", seq)])
outcome = pylosat.Search("blastn", evalue=1e-5).run(query, subject, outfmt="6")
print(outcome.reports[0].text, end="")
```

Use `pylosat.Sequences.from_fasta("file.fna")` for FASTA files, `pylosat.Database("subject_db")` for a BLAST database, or pass `outcome.hsps` to Polars, pandas, or PyArrow ([Python (`pylosat`)](libraries/python.md)).

## Where else

- Ready-to-use [Agent Skill](https://agentskills.io) for installing and using LOSAT (copy the folder into the agent's skills folder): [skills/losat on GitHub](https://github.com/satoshikawato/LOSAT/tree/main/skills/losat)
- Plain-text overview for AI tools: <https://losat.app/llms.txt>
- Local browser searches without installing (sequences stay on your computer): [LOSAT Web](https://losat.app) ([guide](web.md))
