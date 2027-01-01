<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/losat-logo-white.svg">
    <img alt="LOSAT" src="docs/assets/losat-logo.svg" width="420">
  </picture>
</p>

<p align="center">
  <a href="https://losat.app/"><img alt="LOSAT webapp" src="https://img.shields.io/badge/LOSAT%20webapp-8A2BE2"></a>
  <a href="https://github.com/satoshikawato/LOSAT/releases/latest"><img alt="Latest GitHub release" src="https://img.shields.io/github/v/release/satoshikawato/LOSAT"></a>
  <a href="https://crates.io/crates/losat"><img alt="losat on crates.io" src="https://img.shields.io/crates/v/losat"></a>
  <a href="https://pypi.org/project/pylosat/"><img alt="pylosat on PyPI" src="https://img.shields.io/pypi/v/pylosat?label=PyPI%20pylosat"></a>
  <a href="https://bioconda.github.io/recipes/losat/README.html"><img alt="Install with Bioconda" src="https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat"></a>
  <a href="https://anaconda.org/bioconda/losat"><img alt="Bioconda version" src="https://anaconda.org/bioconda/losat/badges/version.svg"></a>
  <a href="https://anaconda.org/bioconda/losat"><img alt="Bioconda platforms" src="https://anaconda.org/bioconda/losat/badges/platforms.svg"></a>
  <a href="https://anaconda.org/bioconda/losat"><img alt="Bioconda latest release date" src="https://anaconda.org/bioconda/losat/badges/latest_release_date.svg"></a>
  <a href="https://anaconda.org/bioconda/losat"><img alt="Bioconda downloads" src="https://anaconda.org/bioconda/losat/badges/downloads.svg"></a>
  <a href="LICENSE"><img alt="License: MIT" src="https://anaconda.org/bioconda/losat/badges/license.svg"></a>
</p>

<h3 align="center">LOSAT: LOcal Sequence Alignment Tool. An independent reimplementation of NCBI BLAST+ 2.17.0's local searches in Rust, for the command line, Rust, Python and the browser</h3>

<p align="center">
  <a href="https://satoshikawato.github.io/LOSAT/">User manual</a> •
  <a href="benchmarks/v0.2.0/README.md">v0.2.0 benchmarks</a> •
  <a href="LOSAT/README.md">Rust library</a> •
  <a href="python/README.md">Python package</a> •
  <a href="web/packages/losat/README.md">WebAssembly package</a>
</p>

---

**LOSAT** is a fast, independent Rust reimplementation of the local search programs and database tools of NCBI BLAST+ 2.17.0, and `rpsbproc`, in one standalone executable—no BLAST+ installation or NCBI libraries needed. Run `losat --install-shims` to put it in place of `blastn` or `makeblastdb` so existing pipelines work unchanged.

LOSAT is not affiliated with or endorsed by NCBI, and the BLAST+ developers have not reviewed it. Its output is tested against that of NCBI BLAST+ itself ([How correctness is checked](#how-correctness-is-checked)).

On the v0.2.0 release test set, LOSAT writes the same output as NCBI BLAST+ 2.17.0, apart from the [differences in the manual](docs/manual/src/differences.md) (notably the version line, `BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+`), and the same output at every `-num_threads`. Unlike NCBI BLAST+, it searches `-subject` FASTA on all requested threads, and its search programs—like `makeblastdb`—read `.gz`, `.bz2`, and `.zst` FASTA directly. In `megablast` its memory stays small on large databases: a search of `core_nt` (319 GB) peaked at 393 MiB in LOSAT `6739af03d` and at 245 GiB in NCBI BLAST+, nearly all of it database pages mapped from disk.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmarks/v0.2.0/figures/fig1_suite_overview_dark.png">
    <img alt="Speedup and peak memory of LOSAT versus BLAST+ in 126 searches grouped by mode, and in makeblastdb and rpsbproc" src="benchmarks/v0.2.0/figures/fig1_suite_overview.png" width="100%">
  </picture>
</p>

*Across 126 searches at 16 threads, LOSAT's median speedup over NCBI BLAST+ 2.17.0 was 3.1×, with medians by mode from 1.6× (`blastn-short`) to 16× (`blastn`). Its median peak memory was 22% (1/4.6) of BLAST+'s, and its output was the same in every search. It was slower in one search and used more memory in two, with 10,000 and 23,879 proteins as queries. Points are single searches, ticks medians by mode (number of searches in parentheses); the bottom rows are `makeblastdb` and `rpsbproc` at 1 thread. Two Intel Xeon Gold 6338 processors (64 cores), LOSAT `6739af03d`. Methods, tables and more figures: [benchmarks/v0.2.0](benchmarks/v0.2.0/README.md).*

---

## Installation

```bash
# Bioconda (Linux and macOS; also mamba or pixi with bioconda + conda-forge)
conda install -c bioconda -c conda-forge losat

# PyPI (Linux, macOS, and Windows; also pipx or uv tool)
pip install losat

# crates.io (Rust 1.92+, not 1.97.0)
cargo install --locked losat

# From source (Rust 1.92+, not 1.97.0; builds target/release/losat)
git clone https://github.com/satoshikawato/LOSAT.git && cd LOSAT/LOSAT && cargo build --release
```

Pre-built archives for Linux, macOS, Windows, and WASI—with `SHA256SUMS`, an SBOM, and GitHub attestations—are on [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases). Native builds and serial WASI are **Supported**, and threaded WASI is **Supported** outside the NCBI comparison ([Platforms](docs/manual/src/platforms.md); unsigned-binary steps: [Installation](docs/manual/src/installation.md)). [LOSAT Web](https://losat.app) is **Supported** and tested against the `losat` command.

On Linux x86_64, the LOSAT v0.2.0 archive is 17 MB and holds one 43 MB executable with all 22 programs. The NCBI BLAST+ 2.17.0 archive is 296 MB and includes programs that LOSAT does not provide. Its files for 21 of LOSAT's programs (all but `rpsbproc`, which NCBI distributes separately) total 607 MB, and LOSAT's executable is 7.1% (1/14) of that ([why](docs/manual/src/why-compact.md)).

---

## Quick start

<a id="common-command-line-options"></a>
<a id="database-searches"></a>

```bash
losat blastn -query reads.fna.gz -db 16s_db -evalue 1e-5 -outfmt 6 -num_threads 16
```

Use `-subject genome.fna` instead of `-db` to search FASTA directly, or `-query -` for standard input. Every search program reads BLAST databases (versions 4 and 5, found through `BLASTDB` as in NCBI BLAST+), and all except `rpsblast` and `rpstblastn` also accept `-subject`, as in NCBI. For shim setup (`losat --install-shims`) and more commands, see [Quick start](docs/manual/src/quick-start.md) and [Coming from NCBI BLAST+](docs/manual/src/from-ncbi-blast.md).

---

## Programs

- **Search (9):** `blastn` (`megablast`, `blastn`, `dc-megablast`, `blastn-short`, `rmblastn`), `blastp` (`blastp`, `blastp-fast`, `blastp-short`), `blastx` (`blastx`, `blastx-fast`), `tblastn` (`tblastn`, `tblastn-fast`, `-in_pssm`), `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`.
- **Databases and masking (11):** `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`.
- **Archives and domains (2):** `blast_formatter` (reformats `-outfmt 11` archives) and `rpsbproc` (conserved-domain annotation as in NCBI `rpsbproc` 0.5.1).

The search programs and `blast_formatter` write `-outfmt` `0`–`18` and `20` (`17`, SAM, in `blastn` and `blastn` archives only). Per-program options and format details live in the [user manual](docs/manual/src/introduction.md) and [Output formats](docs/manual/src/output-formats.md).

---

## How correctness is checked

The reference is NCBI BLAST+ 2.17.0: LOSAT's code follows its source, and LOSAT's output is compared with that of NCBI's own Linux x86_64 programs.

- **Release tests:** v0.2.0 was compared with NCBI's output in 18,494 tests, 3,165 with `-subject` ([record](docs/evidence/release_v020/D/README.md)) and 15,329 with `-db` ([record](docs/evidence/release_v020/E/README.md)). None differed, apart from the [intentional differences](docs/manual/src/differences.md). NCBI BLAST+ was run again for the release to confirm the expected output.
- **Real data:** output was the same in all 126 benchmark searches, and 21 complete runs of 14 published tools gave the same results ([benchmarks](benchmarks/v0.2.0/README.md)).
- **Known differences:** the release record lists [every open item](docs/release/v0.2.0.md#open-known-differences-at-v020), including speed and memory. The 8 that affect ordinary use stop with an error and write no wrong output.
- **AI assistance:** much of LOSAT's code is written with AI coding agents, mainly Claude, under the maintainer's direction. Every change to a search has to pass the comparison with NCBI BLAST+.

To repeat the release tests, run these in a checkout of the `v0.2.0` tag with LOSAT v0.2.0 on Linux x86_64. They need Python 3, not NCBI BLAST+, because NCBI's output is stored in the repository:

```bash
python3 docs/evidence/losat_web_e2a/check_losat.py --losat "$(command -v losat)" --threads 1
python3 LOSAT/tests/db_search_fixtures.py check --losat "$(command -v losat)"
```

Tests cannot cover every input. If you find a difference from NCBI BLAST+ 2.17.0 that is not listed, please [open an issue](https://github.com/satoshikawato/LOSAT/issues) with the command and a small input that shows it.

---

## Benchmarks and pipelines

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmarks/v0.2.0/figures/fig2_real_pipelines_dark.png">
    <img alt="Run time and peak memory of published tools with LOSAT as a share of the same runs with BLAST+" src="benchmarks/v0.2.0/figures/fig2_real_pipelines.png" width="100%">
  </picture>
</p>

*With LOSAT in BLAST+'s place (`losat --install-shims`), 21 complete runs of 14 published bioinformatics tools ran faster, from 1.02× for BUSCO (test eukaryota) to 21× for AMRFinderPlus (full E. coli); the gain depends on how much of its time a tool spends in BLAST. Results were the same as with NCBI BLAST+ 2.17.0 in every run, with dates, folder names, version lines and orthogroup numbers masked, and peak memory was 18% (1/5.7) to 100.4% of BLAST+'s. Two Intel Xeon Gold 6338 processors (64 cores), LOSAT `6739af03d`. In the figure, the grey bar is the run with BLAST+ (100%); in the LOSAT run's bar, the right part (strong orange) is time inside BLAST calls and the left part (muted) the rest of the tool; bold names ran on full-size data. Methods, tables and all seven figures: [benchmarks/v0.2.0](benchmarks/v0.2.0/README.md).*

---

## Libraries and WebAssembly

- **Rust (`losat`):** `cargo add losat` — `losat::api` runs searches on in-memory FASTA or BLAST databases, returning CLI-identical reports plus typed HSP records ([LOSAT/README.md](LOSAT/README.md), [manual](docs/manual/src/libraries/rust.md)).
- **Python (`pylosat`):** `pip install pylosat` — searches in-process and exposes hits as an Arrow table for pandas or Polars ([python/README.md](python/README.md), [manual](docs/manual/src/libraries/python.md)).
- **WebAssembly and LOSAT Web:** `losat.wasm` runs on WASI hosts; the repository-built `losat` npm package powers Node.js and LOSAT Web in the browser ([web/packages/losat/README.md](web/packages/losat/README.md), [WebAssembly](docs/manual/src/libraries/webassembly.md), [LOSAT Web](docs/manual/src/web.md)).

---

<a id="scope--differences-from-ncbi-blast"></a>

## What LOSAT refuses

Unsupported options stop before searching with an error naming the option instead of silently doing something else:

- **Needs NCBI servers:** `-remote`, `-entrez_query`, `blast_formatter -rid`, and `windowmasker -mk_counts -infmt seqids`.
- **Not in v0.2.0:** `makeprofiledb -dbtype cobalt`; `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn` (plus binary or XML strategy files); `blast_formatter` archive values not yet written (`UTF8String`, `NULL`, or `OCTET STRING` in `-outfmt 11` request/results or `-outfmt 12` results); `psiblast -phi_pattern` in LOSAT Web (supported on the CLI and in the library; LOSAT Web gained it after v0.2.0).
- **NCBI programs not provided:** `blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl`, and `get_species_taxids.sh`.

Full per-program refusals and deliberate output differences: [What LOSAT refuses](docs/manual/src/refusals.md) • [Differences from NCBI BLAST+](docs/manual/src/differences.md).

## Documentation

- **[User manual](https://satoshikawato.github.io/LOSAT/)** (`docs/manual/src/`): [Introduction](docs/manual/src/introduction.md) • [Quick start](docs/manual/src/quick-start.md) • [Workflows](docs/manual/src/workflows.md) • [Upgrading from v0.1](docs/manual/src/from-losat-v0-1.md) • [Databases](docs/manual/src/databases.md) • [Performance](docs/manual/src/performance.md) • [Why it is faster](docs/manual/src/why-faster.md) • [Environment](docs/manual/src/environment.md)
- [v0.2.0 release record](docs/release/v0.2.0.md) • [Contributing](CONTRIBUTING.md)

## Citation & References

If you use LOSAT in published work, cite [CITATION.cff](CITATION.cff) alongside the BLAST / BLAST+ papers:

1. Kawato, S. LOSAT (LOcal Sequence Alignment Tool). <https://github.com/satoshikawato/LOSAT>.
2. Altschul, S. F. et al. (1990). Basic local alignment search tool. *J. Mol. Biol.*, 215(3), 403–410.
3. Altschul, S. F. et al. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Res.*, 25(17), 3389–3402.
4. Camacho, C. et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421.
5. [NCBI C++ Toolkit](https://github.com/ncbi/ncbi-cxx-toolkit-public), whose BLAST+ code LOSAT follows.

## License

NCBI's BLAST+ code is in the US public domain; LOSAT's own work (its changes and additions, threading, WebAssembly builds, tests, Web application, and Python package) is under the [MIT License](LICENSE). Third-party components keep their own notices in [THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES).
