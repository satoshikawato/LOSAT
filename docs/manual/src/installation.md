<!-- description: Install LOSAT on Linux, macOS, Windows, or WASI via Bioconda, PyPI (losat and pylosat), GitHub Releases archives, crates.io with cargo, or a Rust source build. -->

# Installation

LOSAT is a single executable, `losat` (`losat.exe` on Windows), needing no NCBI BLAST+. `rpsbproc` annotates `-outfmt 11` archives from LOSAT's `rpsblast` and `rpstblastn` (or NCBI BLAST+); prebuilt databases such as CDD come from NCBI.

## Channels

| Channel | Contents |
|:---|:---|
| [Bioconda](https://anaconda.org/bioconda/losat) | `losat` for Linux (`x86_64`, `aarch64`) and macOS (Intel, Apple silicon); no Windows |
| [PyPI (`losat`)](https://pypi.org/project/losat/) | `losat` command (`pip install losat`) for Linux (`x86_64`, `aarch64`), macOS (Intel, Apple silicon), and Windows (`x64`); no Python module |
| [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases) | Native binaries (Linux, macOS, Windows), two WASI modules (`losat.wasm`), source crate |
| [crates.io](https://crates.io/crates/losat) | `cargo install --locked losat` (CLI); `cargo add losat` ([Rust library](libraries/rust.md)) |
| [PyPI (`pylosat`)](https://pypi.org/project/pylosat/) | Python binding `pylosat`: `pip install pylosat` (Python 3.10 or later; [Python (`pylosat`)](libraries/python.md)) |
| Repository | Source builds; browser WebAssembly engine in `web/packages/losat` ([WebAssembly](libraries/webassembly.md)) |

Not published on Homebrew, Docker Hub, or npm.

## Bioconda

```bash
conda install -c bioconda -c conda-forge losat
mamba install -c bioconda -c conda-forge losat
# pixi (project needs bioconda and conda-forge channels)
pixi add losat
```

Bioconda updates after GitHub Releases and can lag; check your version (`losat 0.2.0` for v0.2.0):

<!-- example: installation-1 -->
```bash
losat --version
```

## PyPI

```bash
pip install losat
# or with pipx or uv tool:
pipx install losat
uv tool install losat
```

Installs the `losat` command (`losat.exe` on Windows) on Linux (`x86_64`, `aarch64`), macOS (Intel, Apple silicon), and Windows (`x64`) without unpacking an archive or installing Rust; Bioconda has no Windows package. Each wheel puts the GitHub Releases executable, byte for byte, in the environment's `bin` (`Scripts` on Windows) folder and provides no Python module; for the Python library, install [`pylosat`](libraries/python.md) side by side. `pipx` and `uv tool` keep `losat` in an environment of its own and put the command into a folder for commands (on `PATH` as `pipx` and `uv` set it up).

The v0.2.0 wheels work with any Python 3 and `pip` 20.3 or later (no source distribution), and need:

- **Linux (`x86_64`, `aarch64`):** glibc 2.34 or later and `libgcc_s.so.1`.
- **macOS (`x86_64`, `arm64`):** macOS 10.12 or later (Intel) or 11.0 or later (Apple silicon).
- **Windows (`x64`):** Windows 10 or Windows Server 2016, or later, with `VCRUNTIME140.dll` from the [Microsoft Visual C++ Redistributable, x64](https://aka.ms/vc14/vc_redist.x64.exe).

If `pip install losat` fails, see [`pip install losat` fails](troubleshooting.md#pip-install-losat-fails).

For NCBI's program names, run `losat --install-shims` in the environment (with `pipx` or `uv tool`, pass a folder on `PATH`: `losat --install-shims DIR`); after an upgrade on Windows, run it again ([Install NCBI names](from-ncbi-blast.md#install-ncbi-names-losat---install-shims)). Check your version with `losat --version`.

## Pre-built release files

From v0.2.0 on, each [GitHub Release](https://github.com/satoshikawato/LOSAT/releases) lists eight files (earlier releases list their own):

| Platform | Target | File | Binary | v0.2.0 status |
|:---|:---|:---|:---|:---|
| Linux x86_64 | `x86_64-unknown-linux-gnu` | `LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz` | `losat` | Supported |
| Linux aarch64 | `aarch64-unknown-linux-gnu` | `LOSAT-0.2.0-aarch64-unknown-linux-gnu.tar.gz` | `losat` | Supported |
| macOS arm64 (Apple silicon) | `aarch64-apple-darwin` | `LOSAT-0.2.0-aarch64-apple-darwin.tar.gz` | `losat` | Supported |
| macOS x86_64 (Intel) | `x86_64-apple-darwin` | `LOSAT-0.2.0-x86_64-apple-darwin.tar.gz` | `losat` | Supported |
| Windows x86_64 | `x86_64-pc-windows-msvc` | `LOSAT-0.2.0-x86_64-pc-windows-msvc.zip` | `losat.exe` | Supported |
| WASI serial | `wasm32-wasip1` | `LOSAT-0.2.0-wasm32-wasip1.tar.gz` | `losat.wasm` | Supported |
| WASI threads | `wasm32-wasip1-threads` | `LOSAT-0.2.0-wasm32-wasip1-threads.tar.gz` | `losat.wasm` | Supported: tested in CI, outside the release's NCBI parity claim |
| Source crate | none | `losat-0.2.0.crate` | none | — |

Each archive unpacks to a folder of the same name containing the binary, `LICENSE`, `THIRD_PARTY_NOTICES`, `THIRD_PARTY_LICENSES`, `README.md`, and `RELEASE-METADATA.json`. The v0.2.0 release also carries `SHA256SUMS`, the CycloneDX SBOM `LOSAT-0.2.0.cdx.json`, and GitHub artifact attestations for the eight files. "Supported" without a note means output matches NCBI BLAST+ 2.17.0 on the release test set apart from the version line ([Platforms and WebAssembly](platforms.md)).

### Install a native file

On Linux or macOS, unpack the archive and copy `losat` to `~/.local/bin`; if that folder is not on your `PATH` yet, add `export PATH="$HOME/.local/bin:$PATH"` to your shell's start-up file:

```bash
tar -xzf LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz
mkdir -p ~/.local/bin
cp LOSAT-0.2.0-x86_64-unknown-linux-gnu/losat ~/.local/bin/
~/.local/bin/losat --version
```

On Windows, unzip and place `losat.exe` on `PATH`. Binaries are not code-signed or notarized; see [Troubleshooting](troubleshooting.md) if macOS or Windows blocks a downloaded file.

### Check a download

Download `SHA256SUMS` next to the archive and check it (the command below; on macOS `shasum -a 256 --check --ignore-missing SHA256SUMS`, or compare the output of `shasum -a 256 FILE` with the file's line in `SHA256SUMS`; in Windows PowerShell compare the output of `Get-FileHash FILE -Algorithm SHA256` with that line):

```bash
sha256sum --check --ignore-missing SHA256SUMS
```

With the GitHub command line tool, check that a file was built by the repository's release workflow (first command) and the attestation of its software bill of materials (second):

```bash
gh attestation verify LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz --repo satoshikawato/LOSAT
gh attestation verify LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz --repo satoshikawato/LOSAT --predicate-type https://cyclonedx.org/bom
```

## Build from source

Requires [Rust](https://rustup.rs/) (Rust 1.92 or later; repository pins `1.92.0`; no C/C++ compiler).

From crates.io (`--locked` uses the release build's dependency versions; without it Cargo picks the newest compatible ones; installs to `~/.cargo/bin`):

```bash
cargo install --locked losat
```

From the repository (`target/release/losat`, or `target\release\losat.exe` on Windows):

```bash
git clone https://github.com/satoshikawato/LOSAT.git
cd LOSAT/LOSAT
cargo build --release
```

## WASI modules (`losat.wasm`)

`wasm32-wasip1` runs single-threaded; `wasm32-wasip1-threads` requires a host with shared memory and threads. Repository Node.js runners require Node.js 24 or later ([Platforms and WebAssembly](platforms.md)). Build from `LOSAT/` after `rustup target add wasm32-wasip1 wasm32-wasip1-threads`:

```bash
cargo build --release --bin losat --target wasm32-wasip1 --no-default-features --features no-web-abi-v1
cargo build --release --bin losat --target wasm32-wasip1-threads --features wasm-threads,no-web-abi-v1
```

## Next steps

See [Quick start](quick-start.md), [Common workflows](workflows.md), and [Coming from NCBI BLAST+](from-ncbi-blast.md).
