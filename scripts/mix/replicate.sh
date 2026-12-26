#!/usr/bin/env bash
# Set ROOT to a clean checkout of the named baseline at a8c5ffa2.
# bash replicate.sh builds and compares both programs. Requires Linux x86-64, Rust 1.92.0, Python3, NCBI BLAST+ 2.17.0+.
set -euo pipefail
: "${ROOT:?provide a full path to the repository checkout}"
ref=a8c5ffa2f1cb6d6e000ba03421069b27dfc579fe
test "$(git -C "$ROOT" rev-parse "$ref")" = "$ref"
export RUST_MIN_STACK=8388608 NCBI_DONT_USE_NCBIRC=1 NCBI_DONT_USE_LOCAL_CONFIG=1 BLAST_USAGE_REPORT=false LC_ALL=C
for f in base trial;do
 git -C "$ROOT" worktree add --detach "$PWD/$f" "$ref"
done
git -C trial apply --check "$PWD/port.patch"
git -C trial apply "$PWD/port.patch"
mkdir -p bin results
for spec in base:dev trial:mix;do
 src=${spec%:*}
 cargo +1.92.0 build --locked --release --bin losat --manifest-path "$src/LOSAT/Cargo.toml"
 cp "$src/LOSAT/target/release/losat" "bin/${spec#*:}"
done
gcc -Wall -O2 bench/meter.c -o bin/meter
python3 bench/prepare_inputs.py --fasta base/LOSAT/tests/fasta --download
python3 bench/full_pair.py
python3 bench/oracles.py AP027078 AP027131 close far native-short holdout holdout-ec whole
for group in fast-small fast-close fast-far AP027078 AP027131 close far holdout holdout-ec;do bash bench/matrix.sh "$group" compare;done
bash whole.sh
python3 bench/compat.py --repo base --dev bin/dev --trial bin/mix --modes bench/modes.json --out checks
python3 review/check_kernels.py .
