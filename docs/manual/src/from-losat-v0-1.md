<!-- description: Upgrade from the first LOSAT release: call losat instead of LOSAT; single-dash options still work. See added programs, BLAST databases, speed, and memory. -->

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

- **Source copies older than v0.1.0:** Copies of LOSAT's source from before 11 September 2026 (older than the release v0.1.0) had other option spellings that v0.1.0 and later refuse with an error (NCBI BLAST+ has no such options):

| Old | Write |
|:---|:---|
| `-q`, `--query` | `-query` |
| `-s`, `--subject` | `-subject` |
| `-o`, `--out` | `-out` |
| `-n`, `--num-threads` | `-num_threads` (for `0`, every core, write the number of cores) |
| `-w`, `--word-size` | `-word_size` |
| `-e` (`blastp`, `tblastx`), `--evalue` | `-evalue` |
| `--gap-open`, `--gap-extend` | `-gapopen`, `-gapextend` |
| `--percent-identity` | `-perc_identity` |
| `--max-target-seqs` | `-max_target_seqs` |
| `--max-hsps-per-subject` | `-max_hsps` (for `0`, no limit, leave it out) |

Other long options that NCBI BLAST+ has change the same way: one dash, and `_` for each `-` inside the name (`--window-size` is `-window_size`; `-t` is `-threshold`). The filters take one value: `--dust-level 20 --dust-window 64 --dust-linker 1` is `-dust "20 64 1"`, and `--seg-window 12 --seg-locut 2.2 --seg-hicut 2.5` is `-seg "12 2.2 2.5"`.

Two defaults of those copies differ from today's, which are NCBI's: without `--outfmt`, `blastn` and `tblastx` wrote tabular rows (`6`); today every search writes the pairwise report (`0`), so write `-outfmt 6`. Without `-n`, `blastn` and `tblastx` used every core; today `-num_threads` is `1`.

- **v0.1.0 commands still work:** Supported v0.1.0 searches produce NCBI BLAST+ 2.17.0 output, keeping `tblastx -subject` translation via `-db_gencode` (NCBI uses code 1; [Differences](differences.md)).

## Results to run again

Some `blastn` searches (every `-task`) of v0.1.0, and of the older source copies above, gave missing or wrong rows without a message. v0.2.0's output for them is NCBI BLAST+ 2.17.0's: run them again with v0.2.0 or later.

- **Lower-case letters in the query:** an all-lower-case query lost every minus-strand hit. A partly lower-case query lost some and had others cut at the lower-case letters, with other coordinates, scores and E-values; with `-max_target_seqs` or `-max_hsps`, weaker plus-strand hits could take their places. In a test of 720 queries with `-task megablast`, v0.1.0 wrote 301 of 604 rows for a lower-case copy of the queries, and for a copy half in lower case 538 rows, whose 237 minus-strand rows were all cut short.
- **`U` (RNA letters) in the query or the subject:** hits on both strands are missing or wrong, in `tblastx` too (in the same test with `U` for `T` in the queries: 0 of 604 rows).
- **Ambiguity codes (`N`, `R`, `Y`, ...) in the subject:** some rows differ from BLAST+'s.

With `U` or ambiguity codes in the subject, `-task blastn` could also stop with a crash.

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
| LOSAT Web | none | [losat.app](https://losat.app) ([LOSAT Web](web.md)) |

### Speed and memory since v0.1.0

At 16 threads, v0.1.0's four search modes ran 5.4× (`blastp`) to 45.9× (`blastn`) faster in v0.2.0, with 1.9% (1/53.9) to 37% (1/2.7) of v0.1.0's peak memory. v0.2.0's output was the same as BLAST+'s in all four; v0.1.0's differed in `tblastx`, `megablast`. BLAST+ ran with `-db` (so Figure 6's time and memory comparisons are against BLAST+ `-db`), because with `-subject` it runs on one thread and its `tblastx` translates the subject with genetic code 1. In `tblastx`, v0.2.0 peaked at 556 MiB, below BLAST+ `-db`'s 728 MiB (76%, same output), but above 1-thread BLAST+ `-subject`'s 280 MiB (199%, different output); the other three modes stayed below both BLAST+ forms. `tblastx` ran once, the others three times. [Threads, speed and memory](performance.md) explains the numbers.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/fig6_v01_to_v02_dark.png">
  <img src="images/fig6_v01_to_v02.png" alt="Wall time and peak memory of LOSAT v0.1.0, LOSAT v0.2.0, and BLAST+" width="100%">
</picture>

**Figure 6.** Time (**a**) and peak memory (**b**) of LOSAT v0.1.0 (open circles), LOSAT v0.2.0 (`6739af03d`, filled circles) and BLAST+ 2.17.0 (grey squares) in four searches at 16 threads; log scales, better to the left. Both LOSAT versions ran with `-subject` and BLAST+ with `-db`. The numbers are v0.2.0's speedup over v0.1.0 and its share of v0.1.0's memory. Asterisks mark the searches in which v0.1.0's output differed from BLAST+'s (`tblastx`, `megablast`).

| Search, 16 threads | v0.1.0 | v0.2.0 | Speedup | BLAST+ | Memory: v0.1.0 | v0.2.0 | Share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `blastn` | 211 s | 4.59 s | 45.9× | 18.7 s | 3.8 GiB | 71.6 MiB | 1.9% (1/53.9) |
| `tblastx` | 188 s | 4.61 s | 40.7× | 3,005 s | 1.5 GiB | 556 MiB | 37% (1/2.7) |
| `megablast` | 57.7 s | 3.88 s | 14.9× | 10.4 s | 2.0 GiB | 64.1 MiB | 3.2% (1/31.7) |
| `blastp` | 15.7 s | 2.88 s | 5.4× | 9.02 s | 578 MiB | 49.7 MiB | 8.6% (1/11.6) |

## Still not available

See [What is not in v0.2.0](introduction.md#what-is-not-in-v020) and [What LOSAT refuses](refusals.md).
