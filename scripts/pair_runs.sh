set -eu
if [[ "$1" = early ]]; then
  python3 -u scripts/bench.py main --threads 4 --index 20 --warm 0 --reps 1 --modes dev off b b2 --ncbi --audit
else
  python3 -u scripts/bench.py pilot --threads 4 --index 21 --warm 0 --reps 1 --modes dev off b b2 --ncbi --extended --audit
fi
