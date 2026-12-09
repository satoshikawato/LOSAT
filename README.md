<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/losat-logo-white.svg">
    <img alt="LOSAT" src="docs/assets/losat-logo.svg" width="420">
  </picture>
</p>

<h3 align="center">LOSAT: LOcal Sequence Alignment Tool. NCBI BLAST+ 2.17.0's local searches, written in Rust, for the command line, Rust, Python and the browser</h3>

<p align="center">
  <a href="https://satoshikawato.github.io/LOSAT/">User manual</a> •
  <a href="benchmarks/v0.2.0/README.md">v0.2.0 benchmarks</a> •
  <a href="LOSAT/README.md">Rust library</a> •
  <a href="python/README.md">Python package</a> •
  <a href="web/packages/losat/README.md">WebAssembly package</a>
</p>

---

**LOSAT** is a fast, drop-in Rust implementation of NCBI BLAST+ 2.17.0's 22 local search programs and database tools in one standalone executable—no BLAST+ installation or NCBI libraries needed. Run `losat --install-shims` to put it in place of `blastn` or `makeblastdb` so existing pipelines work unchanged. The same engine ships as a Rust library (`losat`), a Python package (`pylosat`), and a WebAssembly build for WASI and the browser.

On the v0.2.0 release test set, LOSAT writes NCBI BLAST+ 2.17.0's output at every `-num_threads`, apart from the [differences in the manual](docs/manual/src/differences.md) (notably the version line, which says `BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+`). Unlike NCBI BLAST+, it uses all requested threads for `-subject` FASTA searches and reads `.gz`, `.bz2`, and `.zst` FASTA directly. On large databases resident memory stays small: searching `core_nt` (319.4 GB) peaked at 407 MiB vs. NCBI BLAST+'s 257.4 GiB (`0.15% (1/647)`; LOSAT `095ff0c16`, an earlier development build; NCBI's figure includes memory-mapped database pages).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmarks/v0.2.0/figures/fig1_suite_overview_dark.png">
    <img alt="Wall-time speedup (16 and 1 threads) and peak memory as LOSAT's share of BLAST+ for LOSAT 0.2.0 vs NCBI BLAST+ 2.17.0 across all 12 search modes and 3 utilities" src="benchmarks/v0.2.0/figures/fig1_suite_overview.png" width="100%">
  </picture>
</p>

*12 search modes and 3 single-threaded utilities (`makeblastdb`, `rpsbproc`) on a 64-core dual Xeon Gold 6338 workstation, LOSAT `93ca2f652` vs. NCBI BLAST+ 2.17.0 and `rpsbproc` 0.5.1. At 16 threads LOSAT ran 1.02× faster on `psiblast`, 1.7× to 18.3× faster on ten modes, and 629× faster on `tblastx` (4.72 s vs. 2,971 s), using 4.1% (1/24.6) to 77% (1/1.3) of BLAST+'s peak resident memory ([benchmarks/v0.2.0](benchmarks/v0.2.0/README.md)).*

---

## Installation

```bash
# Bioconda (Linux and macOS; also mamba or pixi with bioconda + conda-forge)
conda install -c bioconda -c conda-forge losat

# crates.io (Rust 1.92+)
cargo install --locked losat

# From source (Rust 1.92+; builds target/release/losat)
git clone https://github.com/satoshikawato/LOSAT.git && cd LOSAT/LOSAT && cargo build --release
```

Pre-built archives for Linux (x86_64, aarch64), macOS (arm64, x86_64), Windows (x86_64), and WASI (`wasm32-wasip1`, `wasm32-wasip1-threads`)—plus the source crate, `SHA256SUMS`, CycloneDX SBOM (`LOSAT-0.2.0.cdx.json`), and GitHub attestations—are on [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases). Native and serial WASI builds are **Supported** (matching NCBI BLAST+ 2.17.0 on the release test set), threaded WASI is **Supported** (CI-tested outside that comparison), and LOSAT Web is a **Preview**. Unsigned macOS/Windows steps and platform notes (including the macOS last-digit E-value note) are in [Installation](docs/manual/src/installation.md) and [Platforms](docs/manual/src/platforms.md).

---

## Quick start

<a id="common-command-line-options"></a>
<a id="database-searches"></a>

```bash
losat blastn -query reads.fna.gz -db 16s_db -evalue 1e-5 -outfmt 6 -num_threads 16
```

Use `-subject genome.fna` instead of `-db` to search FASTA directly, or `-query -` for standard input. Every search program reads BLAST databases (versions 4 and 5 via `BLASTDB`), and all except `rpsblast` and `rpstblastn` accept `-subject`. For shim setup (`losat --install-shims`) and more commands, see [Quick start](docs/manual/src/quick-start.md) and [Coming from NCBI BLAST+](docs/manual/src/from-ncbi-blast.md).

---

## Programs

- **Search (9):** `blastn` (`megablast`, `blastn`, `dc-megablast`, `blastn-short`, `rmblastn`), `blastp` (`blastp`, `blastp-fast`, `blastp-short`), `blastx` (`blastx`, `blastx-fast`), `tblastn` (`tblastn`, `tblastn-fast`, `-in_pssm`), `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`.
- **Databases and masking (11):** `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`.
- **Archives and domains (2):** `blast_formatter` (reformats `-outfmt 11` archives) and `rpsbproc` (conserved-domain annotation as in NCBI `rpsbproc` 0.5.1).

The search programs and `blast_formatter` write `-outfmt` `0`–`18` and `20` (`17`, SAM, in `blastn` and `blastn` archives only). Per-program options and format details live in the [user manual](docs/manual/src/introduction.md) and [Output formats](docs/manual/src/output-formats.md).

---

## Benchmarks and pipelines

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmarks/v0.2.0/figures/fig2_real_pipelines_dark.png">
    <img alt="Wall-time speedup and peak memory as LOSAT's share of BLAST+ for large reference workflows and published bioinformatics tools with LOSAT 0.2.0 vs NCBI BLAST+ 2.17.0" src="benchmarks/v0.2.0/figures/fig2_real_pipelines.png" width="100%">
  </picture>
</p>

*Large reference workflows (9) and published tools (≥ 1 s/run from 28 tested) run via `losat --install-shims` (LOSAT `095ff0c16`, `e04e79480`, `d9527a7da`, and `1855cad86` vs. NCBI BLAST+ 2.17.0). Every compared BLAST step wrote NCBI BLAST+ 2.17.0's output apart from the version line (NCBI's 1-thread output where NCBI drifts across threads, as in BUSCO and QIIME 2); all six figures, inputs, and TSVs are in [benchmarks/v0.2.0](benchmarks/v0.2.0/README.md).*

---

## Libraries and WebAssembly

- **Rust (`losat`):** `cargo add losat` — `losat::api` runs searches on in-memory FASTA or BLAST databases, returning CLI-identical reports plus typed HSP records ([LOSAT/README.md](LOSAT/README.md), [manual](docs/manual/src/libraries/rust.md)).
- **Python (`pylosat`):** `pip install pylosat` — searches in-process and exposes hits as an Arrow table for pandas or Polars ([python/README.md](python/README.md), [manual](docs/manual/src/libraries/python.md)).
- **WebAssembly and LOSAT Web:** `losat.wasm` runs on WASI hosts; the repository-built `losat` npm package powers Node.js and the browser preview LOSAT Web ([web/packages/losat/README.md](web/packages/losat/README.md), [WebAssembly](docs/manual/src/libraries/webassembly.md), [LOSAT Web](docs/manual/src/web.md)).

---

<a id="scope--differences-from-ncbi-blast"></a>

## What LOSAT refuses

Unsupported options stop before searching with an error naming the option instead of silently doing something else:

- **Needs NCBI servers:** `-remote`, `-entrez_query`, `blast_formatter -rid`, and `windowmasker -mk_counts -infmt seqids`.
- **Not in v0.2.0:** `makeprofiledb -dbtype cobalt`; `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast`, and `rpstblastn` (plus binary or XML strategy files); `blast_formatter` archive values not yet written (`UTF8String`, `NULL`, or `OCTET STRING` in `-outfmt 11` request/results or `-outfmt 12` results).
- **NCBI programs not provided:** `blast_formatter_vdb`, `blast_vdb_cmd`, `blastn_vdb`, `tblastn_vdb`, `legacy_blast.pl`, `update_blastdb.pl`, and `get_species_taxids.sh`.

Full per-program refusals and deliberate output differences: [What LOSAT refuses](docs/manual/src/refusals.md) • [Differences from NCBI BLAST+](docs/manual/src/differences.md).

## Documentation

- **[User manual](https://satoshikawato.github.io/LOSAT/)** (`docs/manual/src/`): [Introduction](docs/manual/src/introduction.md) • [Quick start](docs/manual/src/quick-start.md) • [Workflows](docs/manual/src/workflows.md) • [Upgrading from v0.1](docs/manual/src/from-losat-v0-1.md) • [Databases](docs/manual/src/databases.md) • [Performance](docs/manual/src/performance.md) • [Environment](docs/manual/src/environment.md)
- [v0.2.0 release record](docs/release/v0.2.0.md) • [Contributing](CONTRIBUTING.md)

## Citation & References

If you use LOSAT in published work, cite [CITATION.cff](CITATION.cff) alongside the BLAST / BLAST+ papers:

1. Kawato, S. LOSAT (LOcal Sequence Alignment Tool). <https://github.com/satoshikawato/LOSAT>.
2. Altschul, S. F. et al. (1990). Basic local alignment search tool. *J. Mol. Biol.*, 215(3), 403–410.
3. Altschul, S. F. et al. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Res.*, 25(17), 3389–3402.
4. Camacho, C. et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421.
5. [NCBI C++ Toolkit](https://github.com/ncbi/ncbi-cxx-toolkit-public), whose BLAST+ code LOSAT follows.

## License

NCBI-authored BLAST+ code is in the US public domain; LOSAT's Rust translation, threading, WebAssembly builds, Python package, Web application, and tests are under the [MIT License](LICENSE). Third-party components keep their own notices in [THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES).
