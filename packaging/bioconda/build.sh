#!/bin/bash -e

cd "${SRC_DIR}/LOSAT"

cargo-bundle-licenses \
  --format yaml \
  --output "${SRC_DIR}/THIRDPARTY.yml"

# Without the table of function names, which no search reads, as in LOSAT's release archives.
export CARGO_PROFILE_RELEASE_STRIP=symbols

cargo install \
  --no-track \
  --locked \
  --verbose \
  --root "${PREFIX}" \
  --path .

# Only `losat`: NCBI's program names would clash with the files of Bioconda's `blast` and
# `rpsbproc` packages in an environment that holds them; users who want the names run
# `losat --install-shims DIR` (LOSAT's packaging/bioconda/README.md, "Program names").
