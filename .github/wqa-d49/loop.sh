#!/bin/bash
# Diagnostic of the WebKit stall (line WQA, D49), never merged. Runs one command (a Playwright run) over and over under
# d49watch.py until END (epoch seconds) or until any loop of the job stalled (the marker $OUT/STALL).
# usage: loop.sh <tag> <out dir> <end epoch> <watcher> -- <command...>
tag=$1; O=$2; end=$3; watcher=$4; shift 5
mkdir -p "$O/$tag"
i=0; quick=0
while [ "$(date +%s)" -lt "$end" ] && [ ! -e "$O/STALL" ]; do
  i=$((i + 1))
  left=$(( end - $(date +%s) + 240 ))
  t0=$(date +%s)
  D49_STALL_MARK="$O/STALL" python3 "$watcher" "$O/$tag/w$i" -- timeout -k 20 "$left" "$@" --output="$O/$tag/w$i/pw" > "$O/$tag/w$i.log" 2>&1
  rc=$?
  secs=$(( $(date +%s) - t0 ))
  echo "$(date +%T) $tag iter $i rc=$rc secs=$secs $(grep -E '^ +[0-9]+ (passed|failed|flaky|skipped)' "$O/$tag/w$i.log" | tr -s ' ' | tr '\n' ' ')" >> "$O/status"
  # a loop that fails at once twice in a row is broken, not stressed: leave the rest of the job to the other loops
  if [ "$rc" != 0 ] && [ "$secs" -lt 90 ] && [ ! -e "$O/STALL" ]; then quick=$((quick + 1)); else quick=0; fi
  if [ "$quick" -ge 2 ]; then echo "$(date +%T) $tag stops: two quick failures" >> "$O/status"; break; fi
done
echo "$(date +%T) $tag end after $i iterations" >> "$O/status"
