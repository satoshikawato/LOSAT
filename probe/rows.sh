#!/bin/bash
# rows.sh PYTHON LOSAT OUT THREADS...: both checkers, all programs, 3 runs at once
py=$1 losat=$2 out=$3; shift 3; mkdir -p "$out"
for t in "$@"; do
  for p in blastp blastn tblastn blastx tblastx psiblast deltablast rpsblast rpstblastn; do echo "db $p $t"; done
  for p in blastp blastn tblastn blastx tblastx psiblast; do echo "subject $p $t"; done
done | xargs -P 3 -L 1 bash -c '
  py=$0 losat=$1 out=$2 kind=$3 p=$4 t=$5
  if [ $kind = db ]; then set -- LOSAT/tests/db_search_fixtures.py check --losat "$losat" --program $p --threads $t --mem-rows skip
  else set -- docs/evidence/losat_web_e2a/check_losat.py --losat "$losat" --programs $p --threads $t; fi
  "$py" "$@" < /dev/null > "$out/$kind-$p-n$t.log" 2>&1
  echo "$kind $p n$t rc=$? $(tail -1 "$out/$kind-$p-n$t.log" | tr -d "\r")"' "$py" "$losat" "$out"
echo "differing rows:"
grep -hP "\tdiffers\t" "$out"/*.log | cut -c1-400
echo "statuses:"
cat "$out"/db-*.log | awk -F'\t' 'NF>1 && !/^#/ {n[$2]++} END {for (s in n) print s, n[s]}'
