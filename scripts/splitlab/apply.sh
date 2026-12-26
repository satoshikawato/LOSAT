set -euo pipefail
k=$1
bp=LOSAT/src/algorithm/blastp
mkdir -p results
git add -f "$bp"/{blast_engine,blast_engine_tests,x_query_blocks}.rs
python3 scripts/splitlab/port.py
rustfmt --edition 2021 --config skip_children=true "$bp"/{blast_engine,blast_engine_tests,x_query_blocks}.rs
git diff -- "$bp"/{blast_engine,blast_engine_tests,x_query_blocks}.rs > "results/$k.patch"
git apply --check -R "results/$k.patch"
wc -c "results/$k.patch"
