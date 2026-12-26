set -eu
case "$1" in
 a) n=61 ;;
 ab) n=62 ;;
 a2) n=63 ;;
 ab2) n=64 ;;
esac
python3 -u scripts/pair_balanced.py main --threads 4 --index "$n" --warm 1 --reps 5 --modes dev "$1"
