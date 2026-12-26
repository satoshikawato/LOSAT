#!/bin/bash
set -euo pipefail
mkdir -p out
export PATH="$PWD/ncbi-blast-2.17.0+/bin:$PATH"
export BLAST_USAGE_REPORT=false NCBI_DONT_USE_NCBIRC=1 NCBI_DONT_USE_LOCAL_CONFIG=1
blastp -version | grep '2.17.0+'
gcc -O2 scripts/kprof/meter.c -o bin/meter
chmod +x bin/{dev,trial,diag}
sha256sum bin/{dev,trial,diag} |tee out/binaries.txt
run_case(){
    local group=$1 task=$2; shift 2
    python3 -u scripts/kprof/run.py "$group" "$task" "$@" --out "out/$group-$task"
}
case "$1" in
  refine)
    chmod +x bin/pilot
    run_case tune blastp dev off A B C W AB ABC ga ABC+ga pilot pilot+AB pilot+ABC -n 5 --timing dev off pilot+AB pilot+ABC B ABC W ABC+ga --probe off ABC
    run_case tune blastp-fast dev off A B C W AB ABC ga ABC+ga pilot pilot+AB pilot+ABC -n 5 --timing dev off pilot+AB pilot+ABC B ABC W ABC+ga --probe off ABC
    ;;
  AP*)
    run_case "$1" blastp dev off A B C W ABC D ga ABC+ga split PA ABC+PA ga+PA ABC+ga+PA DPA ABC+DPA -n 6 --timing dev off A B C W ABC D ga ABC+ga split PA ABC+PA ga+PA ABC+ga+PA DPA ABC+DPA --probe off ABC ABC+DPA
    run_case "$1" blastp-fast dev off A B C ABC ga ABC+ga split PA ABC+PA ga+PA ABC+ga+PA -n 6 --timing dev off A B C ABC ga ABC+ga split PA ABC+PA ga+PA ABC+ga+PA --probe off ABC
    ;;
  close|far)
    run_case "$1" "$2" dev off ABC ga ABC+ga PA ABC+PA ABC+ga+PA -n 3 --odd --timing dev ABC ABC+ga PA ABC+PA ABC+ga+PA --probe off ABC
    ;;
  small)
    for task in blastp blastp-fast; do
        run_case small "$task" dev off A B C ABC ga ABC+ga PA ABC+PA -n 5 --timing dev ABC ga ABC+ga PA ABC+PA --probe off ABC
    done
    run_case natshort blastp-short dev off A B C ABC ga ABC+ga -n 5 --timing dev ABC ABC+ga --probe off ABC
    ;;
  serial)
    for task in blastp blastp-fast; do
        run_case small "$task" dev off ABC ga ABC+ga -n 5 -t 1 --timing dev ABC
    done
    run_case natshort blastp-short dev off ABC ga ABC+ga -n 5 -t 1 --timing dev ABC
    python3 scripts/kprof/ci.py
    ;;
  main|real|short)
    t=blastp
    if [[ "$1" == short ]]; then t=blastp-short; fi
    run_case "$1" "$t" dev off ABC ga ABC+ga -n 5 --timing dev ABC ABC+ga --probe off ABC
    ;;
esac
