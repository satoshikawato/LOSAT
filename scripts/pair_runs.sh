set -eu
more=
if command -v blastp; then more=--ncbi; fi
case "$1" in
pilot|small) python3 -u scripts/bench.py "$1" --threads 4 --reps 1 --modes dev off b b2 $more --audit --extended ;;
main) python3 -u scripts/bench.py main --threads 4 --reps 2 --modes dev off b b2 $more --audit ;;
esac
