# Bioconda packaging for LOSAT

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://anaconda.org/bioconda/losat)
[![Conda Version](https://img.shields.io/conda/vn/bioconda/losat.svg?style=flat)](https://anaconda.org/bioconda/losat)

LOSAT is available on [Bioconda](https://anaconda.org/bioconda/losat) for Linux (`linux-64`, `linux-aarch64`) and macOS (`osx-64`, `osx-arm64`).

```bash
conda install -c bioconda -c conda-forge losat
# or
mamba install -c bioconda -c conda-forge losat
```

This directory maintains the upstream packaging template and build script for `bioconda-recipes`.

## Intended Bioconda platform matrix

Bioconda builds the default x86_64 Linux and macOS platforms and supports the
additional ARM platforms through `extra.additional-platforms`.

Each LOSAT release is built for:

| Bioconda subdir | Architecture |
| --- | --- |
| `linux-64` | Linux x86_64 |
| `linux-aarch64` | Linux ARM64 |
| `osx-64` | macOS Intel x86_64 |
| `osx-arm64` | macOS Apple Silicon ARM64 |

Windows is not part of the Bioconda platform matrix. On Windows, install `losat`
from [PyPI](https://pypi.org/project/losat/) (`pip install losat`) or use the
Windows archive on [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases).

## Files

- `meta.yaml.template` — proposed Bioconda recipe for the next Bioconda update
  (v0.2.0's recipe is
  [bioconda/bioconda-recipes#73825](https://github.com/bioconda/bioconda-recipes/pull/73825)).
  It contains one placeholder for the SHA-256 of the tagged GitHub source
  archive.
- `build.sh` — native Rust build/install script used by the proposed recipe.

The recipe builds LOSAT from source on each Bioconda worker. It does not embed,
link, invoke, or fall back to NCBI BLAST+.

## After a release tag

BiocondaBot usually opens the version bump itself. Copy into it the changes
made to `meta.yaml.template` and `build.sh` since the last Bioconda recipe;
keep the bot's `version` and `sha256`.

To update the recipe by hand for a release tag `v<version>`:

1. Download the GitHub tag archive and compute its SHA-256:

   ```bash
   curl -L \
     -o LOSAT-v<version>.tar.gz \
     https://github.com/satoshikawato/LOSAT/archive/refs/tags/v<version>.tar.gz
   sha256sum LOSAT-v<version>.tar.gz
   ```

2. Copy `meta.yaml.template` to `meta.yaml` in
   `bioconda-recipes/recipes/losat/`.
3. In `meta.yaml`, set `version` to `<version>` and replace:

   ```text
   __REPLACE_WITH_V0_2_0_TAG_TARBALL_SHA256__
   ```

   with the archive's SHA-256.
4. Copy `build.sh` alongside `meta.yaml`.
5. Run the current Bioconda lint/build workflow without changing LOSAT's
   supported program scope.
6. Submit the recipe to `bioconda/bioconda-recipes`.

## Recipe design constraints

The proposed recipe deliberately stays small:

- build from the tagged LOSAT source archive;
- use the Bioconda/conda-forge Rust compiler toolchain;
- install the CLI with `cargo install --locked`;
- generate third-party license metadata with `cargo-bundle-licenses`, and ship it
  with `LICENSE` and `THIRD_PARTY_NOTICES` (the code from other projects in LOSAT's
  source);
- smoke-test `losat --version`, top-level help, the help of the nine search
  programs, and `losat <program> -version` for each of the 22 programs;
- opt in to `linux-aarch64` and `osx-arm64` in addition to Bioconda's default
  x86_64 Linux/macOS builds.

The recipe installs the native `losat` executable only; the Wasm modules, the
Web GUI and the Rust library API are not part of it, and remote search
(`-remote`) is not provided.

## Program names

`build.sh` installs `losat` only, not NCBI's program names (`blastn`,
`makeblastdb`, ...). In `$PREFIX/bin`, 21 of them would clash with the files of
Bioconda's `blast` package and `rpsbproc` with its `rpsbproc` package, in an
environment that holds them. Users who want the names run
`losat --install-shims DIR` with a folder of their own and put it on `PATH`
([Coming from NCBI BLAST+](../../docs/manual/src/from-ncbi-blast.md)). The
v0.2.0 recipe proposed in bioconda-recipes
([#73825](https://github.com/bioconda/bioconda-recipes/pull/73825)) also
installs `losat` only.
