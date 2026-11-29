#!/usr/bin/env bash
# Comparison-only gate for the opt-in Rust adjusted-matrix table cache.
# Run against a full checkout with adjusted_tables.patch applied.
set -euo pipefail
task_repo=${1:?full LOSAT checkout required}
task_out=${2:?fresh output directory required}
mkdir -p "$task_out"
task_out=$(cd "$task_out" && pwd)
cd "$task_repo/LOSAT"

# Both score-source preparations in one process, every returned DP field and script.
cargo test --release --lib adjusted_tables_ -- --nocapture \
  >"$task_out/cache-unit.stdout" 2>"$task_out/cache-unit.stderr"

# Exercise the production protein wrapper with the same built test binary on both sides.
# The existing test compares the full wrapper with its scalar port, in both directions.
for task_setting in 0 1; do
  LOSAT_X_DPADJTABLE="$task_setting" \
    cargo test --release --lib wide_lanes_give_the_scalar_ports_results -- --nocapture \
    >"$task_out/wrapper-$task_setting.stdout" 2>"$task_out/wrapper-$task_setting.stderr"
done

# Full-search NCBI parity, actual CBS cache-use counts, and formal warmup + 3 timings are
# performed by the integration harness. This script is not a whole-search certification.
