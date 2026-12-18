<img class="logo-for-light" src="images/losat-logo.svg" alt="LOSAT" width="420">
<img class="logo-for-dark" src="images/losat-logo-white.svg" alt="LOSAT" width="420">

# Introduction

LOSAT is a fast, standalone Rust implementation of NCBI BLAST+ 2.17.0 in one executable (`losat`), requiring no BLAST+ installation or C/C++ libraries. Prefix commands with `losat` (`losat blastn ...`), or run `losat --install-shims` so pipelines calling `blastn` or `makeblastdb` work unchanged ([Coming from NCBI BLAST+](from-ncbi-blast.md)). Search results are identical at every `-num_threads`, `-subject` searches use all requested threads, and searches and `makeblastdb` read `.gz`, `.bz2`, and `.zst` FASTA directly.

On the release test set, output matches NCBI BLAST+ 2.17.0 byte for byte apart from the version line (`BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+`), `LOSAT` error prefixes, and the intentional differences on [Differences from NCBI BLAST+](differences.md). `losat makeblastdb` writes databases that NCBI BLAST+ reads, and LOSAT reads NCBI's prebuilt databases such as `swissprot` and CDD ([BLAST databases](databases.md)). `rpsbproc` also reads NCBI's CDD data files.

## What v0.2.0 provides

| Category | Programs |
|:---|:---|
| Search (9) | [`blastn`](programs/blastn.md), [`blastp`](programs/blastp.md), [`blastx`](programs/blastx.md), [`tblastn`](programs/tblastn.md), [`tblastx`](programs/tblastx.md), [`psiblast`](programs/psiblast.md), [`deltablast`](programs/deltablast.md), [`rpsblast`](programs/rpsblast.md), [`rpstblastn`](programs/rpstblastn.md) |
| Databases and masks (11) | [`makeblastdb`](programs/makeblastdb.md), [`blastdbcmd`](programs/blastdbcmd.md), [`dustmasker`](programs/dustmasker.md), [`windowmasker`](programs/windowmasker.md), [`segmasker`](programs/segmasker.md), [`convert2blastmask`](programs/convert2blastmask.md), [`makembindex`](programs/makembindex.md), [`makeprofiledb`](programs/makeprofiledb.md), [`blastdb_aliastool`](programs/blastdb_aliastool.md), [`blastdbcheck`](programs/blastdbcheck.md), [`cleanup-blastdb-volumes.py`](programs/cleanup-blastdb-volumes.md) |
| Archives (1) | [`blast_formatter`](programs/blast_formatter.md) |
| Domain annotation (1) | [`rpsbproc`](programs/rpsbproc.md) |

Every search program reads `-db` and `-query -`, and all except `rpsblast` and `rpstblastn` also accept `-subject`, as in NCBI BLAST+; run `losat <program> -help` to list installed options.

## Where to get it

Install `losat` from [Bioconda](https://anaconda.org/bioconda/losat) (Linux, macOS), [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases) (Linux, macOS, Windows, WASI), or [crates.io](https://crates.io/crates/losat) via `cargo install --locked losat` ([Installation](installation.md)). The same engine ships as the `losat` Rust crate, [`pylosat`](https://pypi.org/project/pylosat/) on PyPI, the `losat` npm package built from the repository, and the [LOSAT Web](web.md) browser preview ([Using LOSAT as a library](library.md)).

## What is not in v0.2.0

Unsupported options stop with an error instead of being ignored ([What LOSAT refuses](refusals.md)):

- **Omitted NCBI tools:** `blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl`, `get_species_taxids.sh`.
- **Options requiring NCBI servers:** `-remote`, `-entrez_query`, `blast_formatter -rid`, `windowmasker -mk_counts -infmt seqids`.
- **Deferred items:** `makeprofiledb -dbtype cobalt`; `-import_search_strategy` for `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` (and binary or XML strategy files); `blast_formatter` archive values (`UTF8String`, `NULL`, `OCTET STRING`) in `-outfmt 11` request/results or `-outfmt 12` results; `psiblast -phi_pattern` in LOSAT Web (supported on the command line and in the library).

## Navigating this manual

- **Getting started:** [Installation](installation.md), [Quick start](quick-start.md), [Common workflows](workflows.md), [Coming from NCBI BLAST+](from-ncbi-blast.md), [Coming from LOSAT v0.1.0](from-losat-v0-1.md).
- **Libraries and Web:** [Using LOSAT as a library](library.md), [Python (`pylosat`)](libraries/python.md), [Rust (`losat`)](libraries/rust.md), [WebAssembly](libraries/webassembly.md), [LOSAT Web](web.md).
- **Reference:** [BLAST databases](databases.md), [Output formats](output-formats.md), [Threads, speed and memory](performance.md), [Platforms and WebAssembly](platforms.md), [Environment variables](environment.md), [Differences](differences.md), [Refusals](refusals.md), [Troubleshooting](troubleshooting.md).

## Reporting problems

Open a [GitHub issue](https://github.com/satoshikawato/LOSAT/issues) for unexpected failures or unlisted differences from NCBI BLAST+ 2.17.0, including the command, `losat --version`, and a minimal non-confidential input ([Troubleshooting](troubleshooting.md)). Report security vulnerabilities privately via the repository's Security tab.

## Citation and license

Cite LOSAT ([CITATION.cff](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/CITATION.cff); Kawato, S., <https://github.com/satoshikawato/LOSAT>) together with Altschul et al. (1990, *J. Mol. Biol.* 215(3):403–410; 1997, *Nucleic Acids Res.* 25(17):3389–3402) and Camacho et al. (2009, *BMC Bioinformatics* 10:421).

Code from NCBI BLAST+ is in the US public domain; LOSAT's own work (changes and additions, threading, WebAssembly builds, tests, Web application, and Python package) is under the [MIT License](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/LICENSE), and third-party notices live in [THIRD_PARTY_NOTICES](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/THIRD_PARTY_NOTICES).
