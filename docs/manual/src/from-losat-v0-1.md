# Coming from LOSAT v0.1.0

v0.1.0 compared FASTA pairs with `blastn`, `blastp`, and `tblastx`. v0.2.0 adds the remaining search programs, BLAST databases and tools, and NCBI output formats.

## What to change

- **Executable is `losat`:** Release archives keep uppercase `LOSAT-0.2.0-...` names (`LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz`), but the binary inside is `losat` (`losat.exe` on Windows; Bioconda was already `losat`). Change `LOSAT blastp ...` to `losat blastp ...`.
- **NCBI option spellings:** Single-dash, underscore names (`-query`, `-subject`, `-task`, `-query_gencode`, `-db_gencode`, `-num_threads`, `-outfmt`) work unchanged from v0.1.0. Double-dash or hyphen forms from the v0.1.0 scope document stop with an error before any search runs:

| Not accepted | Write |
|:---|:---|
| `--task megablast` | `-task megablast` |
| `--query_gencode 11` | `-query_gencode 11` |
| `--db-gencode 11` | `-db_gencode 11` |
| `--outfmt 6` | `-outfmt 6` |

- **v0.1.0 commands still work:** Supported v0.1.0 searches produce NCBI BLAST+ 2.17.0 output, keeping `tblastx -subject` translation via `-db_gencode` (NCBI uses code 1; [Differences](differences.md)).

## What is new

| Area | v0.1.0 | v0.2.0 |
|:---|:---|:---|
| Search programs | `blastn`, `blastp`, `tblastx` | Adds `blastx`, `tblastn`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` |
| Tools | none | `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb` (`rpsblast`, `rpstblastn`, DELTA-BLAST profiles), `blastdb_aliastool` (aliases, binary lists), `blastdbcheck`, `cleanup-blastdb-volumes.py` (orphaned volumes), `blast_formatter` (archives), `rpsbproc` (domains) |
| Databases (`-db`) | `-subject` FASTA only | `-db` for LOSAT/NCBI databases (including NCBI distributed databases); `rpsblast` and `rpstblastn` take `-db` only, others `-subject` or `-db` ([BLAST databases](databases.md)) |
| Standard input | none | `-query -` in every search program |
| Tasks (`-task`) | `megablast`, `blastn` (`blastn`); `blastp` (`blastp`) | Adds `dc-megablast`, `blastn-short`, `rmblastn`, `blastp-fast`, `blastp-short`, `blastx-fast`, `tblastn-fast` |
| Output formats (`-outfmt`) | `6`, `7` (`blastn`); `0` (`blastp`) | NCBI formats (pairwise, XML, JSON, ASN.1, SAM, custom `-outfmt "6 qseqid sseqid ..."`), 12 standard `6`/`7` columns unchanged; unimplemented formats fail before reading input ([Output formats](output-formats.md)) |
| NCBI program names | none | `losat --install-shims` ([Coming from NCBI BLAST+](from-ncbi-blast.md)) |
| Genetic codes | 26 `-db_gencode` codes (`tblastx`) | Same 26 codes, plus code 32 in `tblastn` |
| WASI threads | Preview | Supported: tested in CI, outside the release's NCBI parity claim ([Platforms](platforms.md)) |
| Libraries & WebAssembly | Internal only | Rust `losat::api`, Python `pylosat` (PyPI), repository-built npm `losat` ([Library](library.md)) |
| Web GUI | not in release | Preview ([Platforms](platforms.md)) |

### Speed and memory since v0.1.0

Across all four v0.1.0 search modes (`blastn`, `tblastx`, `megablast`, `blastp`), v0.2.0 runs `5.5×` to `45.5×` faster using `2.0% (1/50.3)` to `35% (1/2.8)` of v0.1.0's peak resident memory at 16 threads, bringing `megablast` and `tblastx` into exact byte-for-byte parity with NCBI BLAST+ 2.17.0 (apart from the local `-subject` genetic-code difference above; both `tblastx` arms used genetic code 4, and `blastp` matched form for form; [Threads, speed and memory](performance.md)):

<img class="figure-for-light" src="images/fig6_v01_to_v02.png" alt="Wall time and peak memory of LOSAT v0.1.0, NCBI BLAST+ 2.17.0, and LOSAT v0.2.0 across all four v0.1.0 search modes at 16 threads" width="100%">
<img class="figure-for-dark" src="images/fig6_v01_to_v02_dark.png" alt="Wall time and peak memory of LOSAT v0.1.0, NCBI BLAST+ 2.17.0, and LOSAT v0.2.0 across all four v0.1.0 search modes at 16 threads (dark theme)" width="100%">

## Still not available

`makeprofiledb -dbtype cobalt` and NCBI-server options (`-remote`, `-entrez_query`) are not in v0.2.0 ([Introduction](introduction.md), [What LOSAT refuses](refusals.md)).
