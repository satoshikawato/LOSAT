#!/usr/bin/env bash
# Use from this experiment's checkout. The only inputs required are the
# pinned dev Git object, Rust/Cargo 1.92.0, gcc, Python 3.12 and BLAST+ 2.17.
# Example: bash scripts/general_reproduce.sh g1 p scoring x tn tx
# Example: bash scripts/general_reproduce.sh g2 main real p x tn tx
set -euo pipefail
test -d LOSAT
test "$#" -ge 1
suite=$1
shift
base=88b8b3302b20bdcb9ce6d51f45c7a0c9a741dcd7
for cmd in blastn blastp blastx tblastn tblastx makeblastdb; do
    "$cmd" -version | grep -F '2.17.0+'
done
rustc --version | grep -F '1.92.0'
export CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=32
export CARGO_PROFILE_RELEASE_DEBUG=0 RUST_MIN_STACK=8388608
export NCBI_DONT_USE_NCBIRC=1 NCBI_DONT_USE_LOCAL_CONFIG=1 BLAST_USAGE_REPORT=false
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
git archive "$base" LOSAT | tar -C "$tmp" -xf -
mkdir -p bin
build_losat() {
    local source_root=$1 label=$2
    shift 2
    cargo build "$@" --manifest-path "$source_root/LOSAT/Cargo.toml" --release --locked --bin losat
    cp "$source_root/LOSAT/target/release/losat" "bin/$label"
}
build_losat "$tmp" base
build_losat . trial
build_losat . diag --features deadmetrics
sha256sum bin/{base,trial,diag}
case "$suite" in
    g1) python3 -u scripts/general_bench.py "$@" --out results-g1 ;;
    g2) python3 -u scripts/general_split.py "$@" --out results-g2 ;;
    g3) python3 -u scripts/general_split.py "$@" --refine --reps 7 --out results-g3 ;;
    g4) python3 -u scripts/general_size.py "$@" ;;
    compat) python3 -u scripts/general_compat.py "results-compat-${GENERAL_VARIANT:-gd}" ;;
    *) echo 'Use g1, g2, g3, g4 or compat' >&2; exit 2 ;;
esac
