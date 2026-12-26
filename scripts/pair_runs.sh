set -eu
function run_more {
 python3 -u scripts/bench.py "$@"
}
case "$1" in
  reverse) run_more main --threads 4 --index 30 --warm 0 --reps 1 --modes dev off a2 a4 a5 ab5 --ncbi ;;
  dual) run_more main --threads 4 --index 31 --warm 0 --reps 0 --modes dev off a2 a4 a5 --audit ;;
  fast) run_more pilot --threads 4 --index 32 --warm 0 --reps 1 --modes dev off a a2 a4 a5 ab5 --audit --extended --ncbi ;;
  matches) run_more main --threads 4 --index 33 --warm 0 --reps 0 --modes dev off a --audit ;;
  short) run_more small --threads 1 --index 34 --warm 0 --reps 1 --modes dev off a4 a5 ab5 --audit --extended --ncbi ;;
  origdb) 
          run_more main --threads 4 --index 35 --warm 0 --reps 1 --modes dev off a2 a5 b3 --ncbi ;;
esac
