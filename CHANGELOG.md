# Changelog

All notable release-facing changes and milestones are documented here. From v0.2.0 on, a release's
section gives its summary and links the release's list of changes in `docs/release/`. Entries of
work merged since the last release wait in [`changelog.d/`](changelog.d/README.md), one file per
pull request, until a release moves them into its list of changes.

## [Unreleased]

## [v0.2.0] - 2026-12-22

LOSAT v0.2.0 expands v0.1.0 (FASTA-only `blastn`, `blastp`, and `tblastx`) to the local search
programs and database utilities of NCBI BLAST+ 2.17.0, and `rpsbproc`, in one `losat` executable
with drop-in shims (`losat --install-shims`) and Rust, Python, and WebAssembly bindings. On the
release test set it writes the same output as NCBI BLAST+ 2.17.0 (apart from documented differences,
including `BLASTN (LOSAT 0.2.0)` version lines and `LOSAT` error prefixes) and the same output at
every `-num_threads`, refusing unsupported options explicitly.

- **Programs and options:** adds BLAST database (`-db`) searches, `-query -`, direct `.gz`/`.bz2`/`.zst` FASTA reading in searches and `makeblastdb`, and 19 additional programs (`blastx`, `tblastn` with `-in_pssm` and genetic code 32, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `blast_formatter`, and 11 database/masking utilities).
- **Output formats:** extends `-outfmt` from `0`, `6`, and `7` to `0`–`18` and `20` across the search programs and `blast_formatter` (`17`, SAM, in `blastn` and `blastn` archives only).
- **Fixes:** fixes NCBI-output differences found by the release test set and on large or unusual inputs, and computes safely or refuses inputs where NCBI hits undefined behaviour.
- **Speed and memory:** parallelizes `-subject` searches, runs 5.5× to 46.0× faster with 1.8% (1/54) to 35% (1/2.8) of v0.1.0's peak memory across the four v0.1.0 search modes (16 threads, commit `6739af03d`), and uses 407 MiB peak RSS on 319.4 GB `core_nt` (0.15% (1/647) of NCBI BLAST+'s peak, measured on LOSAT `095ff0c16`, an earlier development build).
- **WebAssembly and LOSAT Web:** WASI and browser builds write the same full-precision E values (`-outfmt 11`, `8`) and `psiblast` PSSMs as native LOSAT and NCBI BLAST+ (LOSAT's own `exp`, `log`, `log10`, and `pow` give the same bits on every platform); serial WASI matches Linux x86_64 on the release test set, threaded WASI is CI-tested, and LOSAT Web ships as a browser preview.
- **Packaging, tests and documentation:** adds Linux aarch64 and `wasm32-wasip1-threads` release archives, the CycloneDX SBOM, GitHub attestations, `losat` on crates.io, `pylosat` on PyPI, the repository-built npm package, and the user manual.

**Known differences:** v0.2.0 ships with 100 open known differences from NCBI BLAST+ 2.17.0,
alongside the intentional differences recorded in eight active product decisions. See the
[v0.2.0 release record](docs/release/v0.2.0.md#differences-from-ncbi-blast-2170-that-ship-with-v020)
for the full list, measurements, and platform status, and the manual for
[differences](docs/manual/src/differences.md) and [refusals](docs/manual/src/refusals.md).

The list of changes in v0.2.0 is in [`docs/release/v0.2.0-changes.md`](docs/release/v0.2.0-changes.md).

## [v0.1.0] - Initial Release Candidate

Initial release candidate for LOSAT as a standalone, pure-Rust reimplementation of NCBI BLAST+ local sequence alignment behavior, designed for direct pairwise FASTA comparisons (`-query` vs `-subject`) with bit-identical output parity and WebAssembly portability.

### Added

- **Supported Programs & Search Tasks**:
  - **`blastn`**: Supports pairwise nucleotide alignment with `megablast` (default, word size 28, affine/linear penalties) and traditional `blastn` (word size 11, match/mismatch 2/-3, gaps 5/2).
  - **`blastp`**: Supports pairwise protein alignment using BLOSUM62 matrix and affine gap penalties (open 11, extend 1).
  - **`tblastx`**: Supports 6-frame translated pairwise nucleotide alignment with full genetic code customization.
- **Bit-Perfect NCBI BLAST+ Parity**: Produces identical alignment boundaries, bit scores, and E-values matching official NCBI BLAST+ (v2.17.0+) across certified pairwise profiles.
- **Standard Output Formats**: Supports canonical tabular output (`-outfmt 6`) and commented tabular (`-outfmt 7`) reporting the standard 12 BLAST fields (`qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore`), plus pairwise text alignment (`-outfmt 0`) for `blastp`.
- **Pure-Rust Standalone Runtime**: Zero external C/C++ dependencies or shared libraries. Does not link, embed, wrap, or invoke NCBI BLAST+ binaries at runtime.
- **Direct Pairwise Alignment**: Directly aligns sequences from FASTA files via `-query` and `-subject` without requiring database formatting (`makeblastdb`).
- **WebAssembly & WASI Support**: Compiles to standalone WASI command-line binaries (`wasm32-wasip1`) and multithreaded WASI (`wasm32-wasip1-threads`) for sandboxed CLI and browser-based bioinformatics applications (such as [gbdraw](https://github.com/satoshikawato/gbdraw)).
- **Cross-Platform Native Binaries**: Pre-compiled and verified binaries for Linux (x86_64, aarch64), macOS (Apple Silicon arm64 & Intel x86_64), and Windows (x86_64).
- **Bioconda Distribution**: Officially available on Bioconda as `losat` (`conda install -c bioconda losat`) across Linux and macOS architectures.

### Changed

- User-facing documentation clarifies that NCBI BLAST+ is used strictly as an independent validation oracle during testing, not as a runtime dependency or fallback path.
- Parameter validation fails fast with explicit error messages when encountering unsupported options rather than silently degrading or falling back.
- Wasm documentation clearly distinguishes standalone WASI command builds from experimental browser library APIs.

### Approved Parity Enhancement

- **TBLASTX Subject Genetic Code (`--db-gencode`)**: In local pairwise `-subject` searches, LOSAT explicitly honors non-default `--db-gencode` for translating subject sequences (supporting the 26 genetic-code IDs of NCBI's `-db_gencode`: 1–6, 9–16, 21–31 and 33). This resolves a recognized NCBI BLAST+ limitation where local `-subject` mode defaulted to genetic code 1 regardless of `--db-gencode`. All scoring, statistical calculations, and alignment logic remain strictly identical to NCBI.

### Scope & Known Limitations

- **Database Search**: Pre-formatted BLAST databases (e.g., `.nin`, `.nhr` created by `makeblastdb`) and remote NCBI queries (`-remote`) are outside the v0.1.0 scope; comparisons are strictly pairwise FASTA (`-query` vs `-subject`).
- **Unimplemented Programs**: `blastx` and `tblastn` are not implemented in this release.
- **Discontinuous MegaBLAST**: `dc-megablast` is not yet supported.
- **Library API**: Rust crate library interfaces and embeddable Web/Wasm APIs are currently internal-only; stability is guaranteed at the CLI level.

### Verification Authority

Governed by program certification records in `docs/release/` (`blastn_v0.1.0_certification.md`, `blastp_v0.1.0_certification.md`, `tblastx_v0.1.0_certification.md`) and the pure-Rust runtime authority in `docs/release/pure_rust_runtime_v0.1.0_certification.md`.
