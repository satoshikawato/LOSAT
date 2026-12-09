<img class="logo-for-light" src="images/losat-logo.svg" alt="LOSAT" width="420">
<img class="logo-for-dark" src="images/losat-logo-white.svg" alt="LOSAT" width="420">

# Introduction

LOSAT is a BLAST+ compatible toolkit in one executable, `losat`. It takes the command lines of NCBI BLAST+ 2.17.0, so a search you run with `blastn`, `blastp` or `makeblastdb` runs as `losat blastn`, `losat blastp` or `losat makeblastdb`, with the same options and the same output. Link the program names to `losat` (see [Coming from NCBI BLAST+](from-ncbi-blast.md)) and tools that look for `blastn` on your `PATH` use LOSAT without changes.

LOSAT is written in pure Rust and needs no NCBI BLAST+ and no C or C++ libraries. A `-subject` search compares your query with a FASTA file without a database. `losat makeblastdb` writes the files NCBI's `makeblastdb` writes, and the search programs read databases made by either tool, including NCBI's distributed ones such as `swissprot` (downloaded from NCBI: see [BLAST databases](databases.md)). The CDD data files that `rpsbproc` reads also come from NCBI.

## What v0.2.0 provides

- **Search:** [`blastn`](programs/blastn.md) (tasks `megablast`, `blastn`, `dc-megablast`, `blastn-short`, `rmblastn`), [`blastp`](programs/blastp.md) (`blastp`, `blastp-fast`, `blastp-short`), [`blastx`](programs/blastx.md) (`blastx`, `blastx-fast`), [`tblastn`](programs/tblastn.md) (`tblastn`, `tblastn-fast`; PSSM queries with `-in_pssm`), [`tblastx`](programs/tblastx.md), [`psiblast`](programs/psiblast.md), [`deltablast`](programs/deltablast.md) (first round from the query's conserved domains), [`rpsblast`](programs/rpsblast.md) and [`rpstblastn`](programs/rpstblastn.md) (against profile databases such as CDD).
- **Databases and masks:** [`makeblastdb`](programs/makeblastdb.md) (version 5 or 4; FASTA also as `.gz`, `.bz2`, `.zst`), [`blastdbcmd`](programs/blastdbcmd.md), [`dustmasker`](programs/dustmasker.md), [`segmasker`](programs/segmasker.md), [`windowmasker`](programs/windowmasker.md), [`convert2blastmask`](programs/convert2blastmask.md), [`makembindex`](programs/makembindex.md), [`makeprofiledb`](programs/makeprofiledb.md) (`-dbtype rps` and `delta`), [`blastdb_aliastool`](programs/blastdb_aliastool.md), [`blastdbcheck`](programs/blastdbcheck.md) and [`cleanup-blastdb-volumes.py`](programs/cleanup-blastdb-volumes.md).
- **Archives and domains:** [`blast_formatter`](programs/blast_formatter.md) writes a search's reports again from its `-outfmt 11` archive; [`rpsbproc`](programs/rpsbproc.md) annotates conserved domains from `rpsblast` and `rpstblastn` archives.

The search programs read BLAST databases (`-db`) and, except `rpsblast` and `rpstblastn` (as in NCBI), FASTA subjects (`-subject`). Each can read its query from the standard input (`-query -`).

On the release test set, LOSAT's output is the same as NCBI BLAST+ 2.17.0's, byte for byte, at every thread count, apart from the line that names the program's version (`BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+`) and the prefix of an error message (`LOSAT engine error:` where NCBI writes `BLAST engine error:`). The few other places where it differs, on purpose, are in [Differences from NCBI BLAST+](differences.md). Options LOSAT does not implement are refused with an error, never ignored: [What LOSAT refuses](refusals.md).

## Where to get it

Pre-built files for Linux, macOS, Windows and WASI on [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases), packages for Linux and macOS on [Bioconda](https://anaconda.org/bioconda/losat), and the crate `losat` on [crates.io](https://crates.io/crates/losat). See [Installation](installation.md). The Rust library (`losat::api`) is the same crate; the Python binding `pylosat` is on [PyPI](https://pypi.org/project/pylosat/); the WebAssembly engine is built from the repository ([Using LOSAT as a library](library.md)).

## What is not in v0.2.0

`makeprofiledb -dbtype cobalt` (a later release); the NCBI programs `blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl` and `get_species_taxids.sh`; the options that need NCBI's servers, `-remote` and `-entrez_query`; and `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast` and `rpstblastn` (it runs in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`).

## How this manual is organised

- **Getting started:** [Installation](installation.md), [Quick start](quick-start.md), [Common workflows](workflows.md), [Coming from NCBI BLAST+](from-ncbi-blast.md) and [Coming from LOSAT v0.1.0](from-losat-v0-1.md).
- **Programs:** one page for each, with options, input, output and examples. `losat <program> -help` prints the options of your version.
- **Libraries, WebAssembly and Web:** [Using LOSAT as a library](library.md), [Python](libraries/python.md), [Rust](libraries/rust.md), [WebAssembly and Browser](libraries/webassembly.md), [LOSAT Web](web.md).
- **Reference:** [BLAST databases](databases.md), [Output formats](output-formats.md), [Environment variables](environment.md), [Threads, speed and memory](performance.md), [Platforms](platforms.md), [Differences](differences.md), [What LOSAT refuses](refusals.md), [Troubleshooting](troubleshooting.md).

## Reporting problems

If LOSAT fails, or its output differs from NCBI BLAST+ 2.17.0 in a case that [Differences](differences.md) and [What LOSAT refuses](refusals.md) do not list, open an issue at [github.com/satoshikawato/LOSAT/issues](https://github.com/satoshikawato/LOSAT/issues) with the exact command line, the output of `losat --version` and a small input that shows the problem ([Troubleshooting](troubleshooting.md) says what else helps). Do not post confidential data. Report a security vulnerability privately, through the repository's Security tab.

## Citation

If you use LOSAT in published work, cite LOSAT ([CITATION.cff](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/CITATION.cff)) together with the foundational BLAST / BLAST+ papers:

- Kawato, S. LOSAT (LOcal Sequence Alignment Tool). <https://github.com/satoshikawato/LOSAT>.
- Altschul, S. F. et al. (1990). Basic local alignment search tool. *J. Mol. Biol.*, 215(3), 403–410.
- Altschul, S. F. et al. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Res.*, 25(17), 3389–3402.
- Camacho, C. et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421.

## License

LOSAT is a Rust translation of the search programs and database tools of NCBI BLAST+ 2.17.0. The code written by NCBI is in the public domain in the United States. LOSAT's own work is under the [MIT License](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/LICENSE). Parts that come from other projects keep their own notices: see [THIRD_PARTY_NOTICES](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/THIRD_PARTY_NOTICES).
