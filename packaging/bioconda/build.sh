#!/bin/bash -e

cd "${SRC_DIR}/LOSAT"

cargo-bundle-licenses \
  --format yaml \
  --output "${SRC_DIR}/THIRDPARTY.yml"

cargo install \
  --no-track \
  --locked \
  --verbose \
  --root "${PREFIX}" \
  --path .

# Only `losat`: NCBI's program names would clash with the files of the `blast` package in an
# environment that holds both; users who want them run `losat --install-shims DIR` (README).
