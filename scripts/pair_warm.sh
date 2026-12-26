set -eu
# Use the very same two CLI artifacts as the interleaved comparison.
case "$1" in
 a) n=41 ;;
 ab) n=42 ;;
 a2) n=43 ;;
 ab2) n=44 ;;
 ram_fine)
  python3 -u scripts/bench.py main --threads 4 --index 45 --warm 0 --reps 1 --modes dev
  python3 -u scripts/pair_ram.py a2 --initial-a 384
  exit ;;
esac
python3 -u scripts/bench.py main --threads 4 --index "$n" --warm 1 --reps 5 --modes dev "$1"
