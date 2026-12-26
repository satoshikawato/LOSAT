#!/bin/bash
set -euo pipefail
k=$1
mkdir -p LOSAT/examples bin results
cp scripts/splitlab/driver.rs LOSAT/examples/driver.rs
cd LOSAT
rustc -vV
cargo build --release --locked --bin losat --example driver
cp target/release/losat "../bin/$k"
cp target/release/examples/driver "../bin/$k-api"
sha256sum ../bin/*
