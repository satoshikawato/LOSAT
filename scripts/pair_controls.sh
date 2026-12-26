set -eu
python3 -u scripts/bench.py "$1" --index 50 --threads 4 --warm 1 --reps 5 --modes dev off a a2 b b2 b3 ab2 --ncbi
