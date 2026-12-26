set -eu
case "$1" in
 time*) python3 -u scripts/bench.py main --threads 4 --index "${1#time}" --warm 0 --reps 1 --modes dev off a5 b3 ab5 ;;
 certify) python3 -u scripts/bench.py main --threads 4 --index 55 --warm 0 --reps 0 --modes dev off ab5 --audit ;;
 cost) python3 -u scripts/bench.py main --threads 4 --index 56 --warm 0 --reps 0 --modes dev off a2 a5 --audit ;;
 full) python3 -u scripts/bench.py main --threads 4 --index 57 --warm 0 --reps 0 --modes dev off a5 b3 ab5 --extended --ncbi ;;
 small) python3 -u scripts/bench.py small --threads 4 --index 58 --warm 0 --reps 1 --modes dev off a4 ab4 a5 b3 ab5 --extended --ncbi --audit ;;
esac
