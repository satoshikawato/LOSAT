<!-- description: LOSAT is an independent Rust reimplementation of 21 local NCBI BLAST+ tools for search, databases, masking, and archives, plus rpsbproc, in one executable. -->

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/losat-logo-white.svg">
  <img src="images/losat-logo.svg" alt="LOSAT" width="420">
</picture>

# Introduction

LOSAT is an independent, standalone Rust reimplementation of NCBI BLAST+ 2.17.0 in one executable (`losat`), requiring no BLAST+ installation or NCBI libraries ([System requirements](installation.md#system-requirements)). Run `losat <program> ...` (`losat blastn ...`), or `losat --install-shims` so pipelines calling `blastn` or `makeblastdb` work unchanged ([Coming from NCBI BLAST+](from-ncbi-blast.md)). Search results are identical at every `-num_threads`, `-subject` searches use all requested threads, and searches and `makeblastdb` read `.gz`, `.bz2`, and `.zst` FASTA directly.

On the release test set, output matches NCBI BLAST+ 2.17.0 byte for byte apart from the version line (`BLASTN (LOSAT 0.2.0)` vs. `BLASTN 2.17.0+`), `LOSAT` error prefixes, and the intentional differences on [Differences from NCBI BLAST+](differences.md). `losat makeblastdb` writes NCBI-compatible databases, LOSAT reads NCBI prebuilt databases such as `swissprot` and CDD ([BLAST databases](databases.md)), and `rpsbproc` reads NCBI's CDD data files.

LOSAT is not affiliated with or endorsed by NCBI, and the BLAST+ developers have not reviewed it. See [How correctness is checked](https://github.com/satoshikawato/LOSAT#how-correctness-is-checked).

## What v0.2.0 provides

| Category | Programs |
|:---|:---|
| Search (9) | [`blastn`](programs/blastn.md), [`blastp`](programs/blastp.md), [`blastx`](programs/blastx.md), [`tblastn`](programs/tblastn.md), [`tblastx`](programs/tblastx.md), [`psiblast`](programs/psiblast.md), [`deltablast`](programs/deltablast.md), [`rpsblast`](programs/rpsblast.md), [`rpstblastn`](programs/rpstblastn.md) |
| Databases and masks (11) | [`makeblastdb`](programs/makeblastdb.md), [`blastdbcmd`](programs/blastdbcmd.md), [`dustmasker`](programs/dustmasker.md), [`windowmasker`](programs/windowmasker.md), [`segmasker`](programs/segmasker.md), [`convert2blastmask`](programs/convert2blastmask.md), [`makembindex`](programs/makembindex.md), [`makeprofiledb`](programs/makeprofiledb.md), [`blastdb_aliastool`](programs/blastdb_aliastool.md), [`blastdbcheck`](programs/blastdbcheck.md), [`cleanup-blastdb-volumes.py`](programs/cleanup-blastdb-volumes.md) |
| Archives (1) | [`blast_formatter`](programs/blast_formatter.md) |
| Domain annotation (1) | [`rpsbproc`](programs/rpsbproc.md) |

Every search program accepts `-db` and `-query -`; all except `rpsblast` and `rpstblastn` also accept `-subject`, as in NCBI BLAST+. Run `losat <program> -help` for options.

## Where to get it

Install `losat` from [Bioconda](https://anaconda.org/bioconda/losat) (Linux, macOS), [PyPI](https://pypi.org/project/losat/) via `pip install losat` (Linux, macOS, Windows), [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases) (Linux, macOS, Windows, WASI), or [crates.io](https://crates.io/crates/losat) via `cargo install --locked losat` ([Installation](installation.md)). The engine also ships as the [`losat` Rust crate](libraries/rust.md), [`pylosat`](https://pypi.org/project/pylosat/) on PyPI ([Python](libraries/python.md)), the repository-built [`losat` npm package](libraries/webassembly.md), and the [LOSAT Web](web.md) browser preview ([Using LOSAT as a library](library.md)).

## What is not in v0.2.0

Unsupported options stop with an error instead of being ignored ([What LOSAT refuses](refusals.md)):

- **Omitted NCBI tools:** `blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl`, `get_species_taxids.sh`.
- **NCBI-server options:** `-remote`, `-entrez_query`, `blast_formatter -rid`, `windowmasker -mk_counts -infmt seqids`.
- **Deferred:** `makeprofiledb -dbtype cobalt`; `-import_search_strategy` for `psiblast`, `deltablast`, `rpsblast`, `rpstblastn` (and binary/XML strategies); `blast_formatter` archive values (`UTF8String`, `NULL`, `OCTET STRING`) in `-outfmt 11` request/results or `-outfmt 12` results; `psiblast -phi_pattern` in LOSAT Web (supported in CLI and library; LOSAT Web gained it after v0.2.0).

## Manual sections

[Quick start](quick-start.md) • [Common workflows](workflows.md) • [Coming from LOSAT v0.1.0](from-losat-v0-1.md) • [Output formats](output-formats.md) • [Threads, speed and memory](performance.md) • [Platforms and WebAssembly](platforms.md) • [Environment variables](environment.md) • [Troubleshooting](troubleshooting.md)

## Reporting problems

Report unexpected failures or unlisted differences from NCBI BLAST+ 2.17.0 on [GitHub Issues](https://github.com/satoshikawato/LOSAT/issues) with the command, `losat --version`, and a minimal non-confidential input ([Troubleshooting](troubleshooting.md)). Report security vulnerabilities privately via the repository's Security tab.

## Citation and license

Cite LOSAT ([CITATION.cff](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/CITATION.cff); Kawato, S., <https://github.com/satoshikawato/LOSAT>) with Altschul et al. (1990, *J. Mol. Biol.* 215(3):403–410; 1997, *Nucleic Acids Res.* 25(17):3389–3402) and Camacho et al. (2009, *BMC Bioinformatics* 10:421).

NCBI BLAST+ code is in the US public domain; LOSAT's own work (changes and additions, threading, WebAssembly builds, tests, Web application, Python package) is under the [MIT License](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/LICENSE) ([THIRD_PARTY_NOTICES](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/THIRD_PARTY_NOTICES)).
