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

**LOSAT** runs the local search programs and database tools of NCBI BLAST+ 2.17.0 with their command lines and writes their output. It is one executable written in Rust: it needs no BLAST+ installation and calls none of NCBI's programs or libraries. `losat --install-shims` puts it in place of BLAST+ in an existing pipeline, so scripts that call `blastn` or `makeblastdb` run unchanged. The same engine is also a Rust library, a Python package (`pylosat`) and a WebAssembly package for the browser.

On the v0.2.0 release test set, LOSAT writes the same output as NCBI BLAST+ 2.17.0, and the same output at every `-num_threads`. The [differences are listed in the manual](docs/manual/src/differences.md); one is the version line, `BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+`.

LOSAT searches FASTA subjects (`-subject`) on all the threads you give it, where NCBI BLAST+ uses one, and reads gzip, bzip2 and Zstandard FASTA directly. A `core_nt` search (319.4 GB) peaked at 407 MiB of resident memory, where NCBI BLAST+ peaked at 257.4 GiB (LOSAT `095ff0c16`, an earlier development build; NCBI BLAST+'s figure includes database file pages the system can drop).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmarks/v0.2.0/figures/fig1_suite_overview_dark.png">
    <img alt="Wall-time speedup (16 and 1 threads) and peak memory as LOSAT's share of BLAST+ for LOSAT 0.2.0 vs NCBI BLAST+ 2.17.0 across all 12 search modes and 3 utilities" src="benchmarks/v0.2.0/figures/fig1_suite_overview.png" width="100%">
  </picture>
</p>

*All twelve search modes and three single-threaded utilities (`makeblastdb`, `rpsbproc`) on a dual Xeon Gold 6338 workstation (64 cores), LOSAT at commit `93ca2f652` against NCBI BLAST+ 2.17.0 and `rpsbproc` 0.5.1. At 16 threads LOSAT was faster in all twelve search modes: 1.02× on `psiblast`, 1.7× to 18.3× on ten modes, and 629× on `tblastx` (4.72 s vs 2,971 s), using 4.1% (1/24.6) to 77% (1/1.3) of BLAST+'s peak resident memory (FASTA subjects: LOSAT `-subject`, NCBI BLAST+ `-db` on a database of the same file). Inputs, commands and every number: [benchmarks/v0.2.0](benchmarks/v0.2.0/README.md).*

---

## Installation

**Bioconda** (Linux and macOS): `conda install -c bioconda -c conda-forge losat` (or with `mamba`; with pixi, add the two channels, then `pixi add losat`).

**Release files:** the [v0.2.0 release](https://github.com/satoshikawato/LOSAT/releases) has one archive each for Linux (x86_64, aarch64), macOS (arm64, x86_64), Windows x86_64 (`.zip`) and WASI (serial and threads; `losat.wasm`), the source crate, `SHA256SUMS`, a CycloneDX SBOM and GitHub build attestations. The macOS and Windows programs are not code-signed; [Installation](docs/manual/src/installation.md) says how to run them.

**crates.io** (Rust 1.92 or later): `cargo install --locked losat`.

**From source** (Rust 1.92 or later):

```bash
git clone https://github.com/satoshikawato/LOSAT.git
cd LOSAT/LOSAT
cargo build --release   # the program is target/release/losat
```

Linux, macOS, Windows and the WASI serial module are **Supported**: they match NCBI BLAST+ 2.17.0 on the release test set. The WASI threads module is **Supported** and tested in CI, outside that comparison. LOSAT Web, the search page in the browser, is a **Preview**. [Platforms](docs/manual/src/platforms.md) has the details and the one macOS difference (the last digit of a full-precision E value).

---

## Quick start

Run any program as `losat <program>`, or install links with the NCBI names so that existing scripts call LOSAT:

```bash
# Build a database and search it on 16 threads (the query can be gzip, bzip2 or Zstandard)
losat makeblastdb -in 16s_all.fna -dbtype nucl -out 16s_db
losat blastn -query reads.fna.gz -db 16s_db -evalue 1e-5 -outfmt 6 -num_threads 16

# Compare two genomes directly, without a database
losat blastn -query genome_a.fna -subject genome_b.fna -outfmt 6 -num_threads 16

# Use LOSAT under the NCBI names (blastn, blastp, makeblastdb, ...)
losat --install-shims ~/.local/share/losat-shims
export PATH="$HOME/.local/share/losat-shims:$PATH"
blastp -version
```

<a id="common-command-line-options"></a>
<a id="database-searches"></a>

Search programs read BLAST databases (`-db`) and a query from standard input (`-query -`); all but `rpsblast` and `rpstblastn` also take FASTA subjects (`-subject`). Options, output formats and examples for each program are in the [user manual](docs/manual/src/introduction.md).

---

## Programs

- **Search:** `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`. They write `-outfmt` 0 to 16, 18 and 20 (`blastn` also 17, SAM).
- **Databases and masks:** `makeblastdb`, `blastdbcmd`, `dustmasker`, `windowmasker`, `segmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`.
- **Archives and domains:** `blast_formatter` writes a search's reports again from its `-outfmt 11` archive; `rpsbproc` annotates conserved domains from `rpsblast` and `rpstblastn` archives: `losat rpsblast -query proteins.faa -db Cdd -outfmt 11 | losat rpsbproc -d cdd_data`.

Each program has a page in the [user manual](docs/manual/src/introduction.md#what-v020-provides).

---

## Benchmarks and pipelines

Published tools and workflow managers run unchanged under the NCBI names (`--install-shims`). Their BLAST steps wrote the same output in every case compared (where NCBI BLAST+'s own output changes with the thread count, as in BUSCO and QIIME 2, the same as its 1-thread output), apart from the version line:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmarks/v0.2.0/figures/fig2_real_pipelines_dark.png">
    <img alt="Wall-time speedup and peak memory as LOSAT's share of BLAST+ for large reference workflows and published bioinformatics tools with LOSAT 0.2.0 vs NCBI BLAST+ 2.17.0" src="benchmarks/v0.2.0/figures/fig2_real_pipelines.png" width="100%">
  </picture>
</p>

[benchmarks/v0.2.0](benchmarks/v0.2.0/README.md) has all six figures, the inputs, and the measured values as TSV files.

---

## Libraries and WebAssembly

- **Rust (`losat`):** `cargo add losat`. `losat::api` runs a search on FASTA records in memory or on a BLAST database and returns the command line's reports byte for byte, plus one typed record per HSP. See [LOSAT/README.md](LOSAT/README.md).
- **Python (`pylosat`):** `pip install pylosat`. Searches from Python, with the hits as an Arrow table for pandas or Polars. See [python/README.md](python/README.md).
- **WebAssembly and LOSAT Web:** the npm package `losat` (built from this repository) runs the engine in web pages and Node.js; `losat.wasm` is the command for WASI hosts. LOSAT Web, a browser preview built on it, searches FASTA subjects and local BLAST database folders. See [web/packages/losat/README.md](web/packages/losat/README.md) and the [LOSAT Web guide](docs/manual/src/web.md).

---

<a id="scope--differences-from-ncbi-blast"></a>

## Documentation

- **[User manual](https://satoshikawato.github.io/LOSAT/)** (source in `docs/manual/src/`): [Introduction](docs/manual/src/introduction.md) • [Quick start](docs/manual/src/quick-start.md) • [Coming from NCBI BLAST+](docs/manual/src/from-ncbi-blast.md) • [Upgrading from LOSAT v0.1](docs/manual/src/from-losat-v0-1.md) • [Differences from NCBI BLAST+](docs/manual/src/differences.md) • [What LOSAT refuses](docs/manual/src/refusals.md)
- **Not in v0.2.0:** `makeprofiledb -dbtype cobalt`; options that need NCBI's servers (`-remote`, `-entrez_query`); `-import_search_strategy` in `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`. LOSAT stops with an error naming the option before it searches. See [What LOSAT refuses](docs/manual/src/refusals.md).
- [v0.2.0 release record](docs/release/v0.2.0.md) • [Contributing](CONTRIBUTING.md)

## Citation & References

If you use LOSAT in published work, cite LOSAT ([CITATION.cff](CITATION.cff)) together with the foundational BLAST / BLAST+ papers:

1. Kawato, S. LOSAT (LOcal Sequence Alignment Tool). <https://github.com/satoshikawato/LOSAT>.
2. Altschul, S. F., Gish, W., Miller, W., Myers, E. W., & Lipman, D. J. (1990). Basic local alignment search tool. *Journal of Molecular Biology*, 215(3), 403–410.
3. Altschul, S. F., Madden, T. L., Schäffer, A. A., Zhang, J., Zhang, Z., Miller, W., & Lipman, D. J. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Research*, 25(17), 3389–3402.
4. Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421.
5. [NCBI C++ Toolkit](https://github.com/ncbi/ncbi-cxx-toolkit-public), whose BLAST+ code LOSAT follows.

## License

LOSAT is a Rust translation of the search programs and database tools of NCBI BLAST+ 2.17.0. The code written by NCBI is in the public domain in the United States. LOSAT's own work is under the [MIT License](LICENSE). Parts that come from other projects keep their own notices: see [THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES).
