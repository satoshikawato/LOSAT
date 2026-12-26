#!/usr/bin/env bash
set -euo pipefail
part=$1
act=$2
dir=$(dirname "$0")
if [[ $part == compat ]];then
  if [[ $act == compare ]];then
    python3 "$dir/compat.py" --repo . --dev bin/dev --trial bin/mix --modes "$dir/modes.json" --out results/check
  fi
  exit 0
fi
case "$part" in
  fast-small) pairs="AP027078:blastp-fast AP027131:blastp-fast native-short:blastp-short";;
  fast-close) pairs="close:blastp-fast holdout:blastp-fast";;
  fast-far) pairs="far:blastp-fast holdout-ec:blastp-fast";;
  AP027078|AP027131|close|far|holdout|holdout-ec) pairs="$part:blastp";;
  *) exit 2;;
esac
if [[ $act == prepare ]];then
  cases=()
  for pair in $pairs;do cases+=("${pair%:*}"); done
  python3 "$dir/prepare_inputs.py" --fasta LOSAT/tests/fasta --download --out work --cases "${cases[@]}"
  for pair in $pairs;do TASK=${pair#*:} python3 "$dir/oracles.py" "${pair%:*}";done
else
  err=0
  for pair in $pairs;do
    q=${pair%:*}
    task=${pair#*:}
    diag="M M10 ALL10"
    if [[ $q == holdout* || $q == close && $task == blastp ]];then diag="M10";fi
    if [[ $q == AP027078 || $q == far ]];then diag="off M B10n M10 M20 ALL10";fi
    python3 -u "$dir/measure.py" "$q" "$task" --diagnose "$diag" || err=1
  done
  python3 "$dir/aggregate.py" results
  exit $err
fi
