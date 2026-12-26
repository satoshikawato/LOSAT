set -eu
more=
if command -v blastp; then more=--ncbi; fi
panel=$1
function run_pair_bench {
  python3 -u scripts/bench.py "$@"
}
case "$panel" in
pilot|small) run_pair_bench "$panel" --threads 4 --warm 0 --reps 1 --modes dev off a b ab a2 b2 ab2 b3 a3 ab3 auto $more --audit --extended ;;
diag) run_pair_bench main --threads 4 --index 10 --warm 0 --reps 0 --modes dev off a2 ab2 b b2 b3 --audit ;;
check) run_pair_bench main --threads 4 --index 11 --warm 0 --reps 0 --modes dev off a b ab a2 b2 ab2 b3 $more --extended ;;
time*) run_pair_bench main --threads 4 --index "${panel#time}" --warm 0 --reps 1 --modes dev off a b ab a2 b2 ab2 b3 ;;
bfast) run_pair_bench main --threads 4 --index 12 --warm 1 --reps 5 --modes dev off b b2 b3 auto $more ;;
mem|mema)
  run_pair_bench main --threads 4 --index 13 --warm 0 --reps 1 --modes dev
  if [[ "$panel" = mem ]]; then python3 -u scripts/pair_ram.py dev b2; else python3 -u scripts/pair_ram.py a2 --initial-a 336; fi ;;
q2|d2|both) run_pair_bench "$panel" --threads 4 --warm 0 --reps 1 --modes dev b b2 b3 a2 ab2 $more ;;
one) run_pair_bench main --threads 1 --index 14 --warm 0 --reps 1 --modes dev off b b2 a2 ab2 ;;
many) run_pair_bench medium --threads 16 --index 15 --warm 0 --reps 1 --modes dev off a b ab a2 b2 ab2 b3 $more ;;
wide) run_pair_bench main --threads 4 --index 16 --warm 0 --reps 1 --modes dev a3 ab3 --audit ;;
initial) run_pair_bench main --threads 4 --index 17 --warm 0 --reps 1 --modes dev a ab --audit ;;
esac
