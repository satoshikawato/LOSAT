#!/bin/bash
set -euo pipefail
export BLAST_USAGE_REPORT=false NCBI_DONT_USE_NCBIRC=1 NCBI_DONT_USE_LOCAL_CONFIG=1 RUST_MIN_STACK=8388608 LC_ALL=C
export REPO=$PWD PATH="$PWD/ncbi-blast-2.17.0+/bin:$PATH"
cp -r scripts/r26/. ./
mkdir -p results work datasets
if [[ "$1" == controls ]]; then python3 datasets/proteomes.py --out datasets --download;fi
chmod +x bin/*
gcc -O2 -Wall meter.c -o bin/meter
rustfmt --version || true
blastp -version | tee results/version
makeblastdb -version >>results/version
lscpu >results/cpu.txt
sha256sum bin/* >results/bin.sha256
case "$1" in
 AP027078|AP027131)
  python3 prepare.py "$1"
  python3 oracles.py "$1"
  bash bench_all.sh routes "$1"
  bash bench_all.sh known "$1"
  ;;
 close|far|close-fast|far-fast)
  q=${1%-fast}
  t=blastp
  if [[ "$1" != "$q" ]];then t=blastp-fast; fi
  python3 prepare.py "$q"
  R26_TASK=$t python3 oracles.py "$q"
  if [[ "$t" == blastp ]]; then
    python3 bench.py "$q" "$t" 5 dev,A,G,GA --opt release
  else
    python3 bench.py "$q" "$t" 5 dev,F,FA,G,GFA --opt release
  fi
  LOSAT_X_K26LOG=1 LOSAT_X_CLUT5=1 python3 diag/profile.py "results/detail/$q.$t.db3" bin/db3 blastp -task "$t" -num_threads 4 -outfmt 6 -db "work/$q/db" -query "work/$q/q.fa"
  python3 diag/profile.py "results/detail/$q.$t.db0" bin/db0 blastp -task "$t" -num_threads 4 -outfmt 6 -db "work/$q/db" -query "work/$q/q.fa"

  ;;
 pilot)
  python3 prepare.py pilot
  python3 oracles.py pilot
  python3 bench.py pilot blastp 6 dev,v1,A --label results --v1 bin/v1 --trial bin/v3 --suffix _versions --opt release
  bash bench_all.sh pilot
  ;;
 diagnostic)
  python3 prepare.py AP027078 AP027131
  python3 oracles.py AP027078 AP027131
  for t in blastp blastp-fast;do
   for q in AP027078 AP027131; do
    for tag in db0 db3; do
     opts=()
     if [[ "$tag" == db3 ]];then opts=(LOSAT_X_K26LOG=1 LOSAT_X_CLUT5=1); fi
     env "${opts[@]}" python3 diag/profile.py "results/detail/$q.$t.$tag" "bin/$tag" blastp -task "$t" -num_threads 4 -outfmt 6 -db "work/$q/db" -query "work/$q/q.fa"
     cmp "work/$q/out.ncbi.$t" "results/detail/$q.$t.$tag.tsv" || true
    done
    if [[ "$t" == blastp ]];then
     LOSAT_TIMING=1 LOSAT_X_STATS=1 LOSAT_X_ADJMEMO_STATS=1 bin/db0 blastp -num_threads 4 -outfmt 6 -db "work/$q/db" -query "work/$q/q.fa" -out /dev/null 2>"results/detail/$q.memo"
    fi
   done
  done
  python3 diag/summarize.py results/detail/*.stderr >results/diagnostic.csv
  ;;
 checks)
  python3 ci.py --repo . --dev bin/dev --trial bin/v3 --modes modes.json --out results/check --diag-base bin/db0 --diag bin/db3
  ;;
 controls|short)
  mkdir -p ga/scripts
  for f in general_bench dead_bench tile_inputs;do
   curl --fail --retry 4 -sSL "https://raw.githubusercontent.com/satoshikawato/LOSAT/e1e1e4e8014e98844135e0ecf9e9420329d10ba5/scripts/$f.py" -o "ga/scripts/$f.py"
  done
  sha256sum -c generators.sha256
  if [[ "$1" == short ]]; then
   python3 ga/scripts/controls.py ga/controls short
   python3 prepare.py short
   python3 oracles.py short
   python3 bench.py short blastp-short 5 dev,A,G,GA --opt release
  else
   python3 ga/scripts/controls.py ga/controls real main
   python3 prepare.py native-short real main
   python3 oracles.py native-short real main
   python3 bench.py native-short blastp-short 5 dev,off,A,G,GA --opt release
   for q in main real;do python3 bench.py "$q" blastp 5 dev,A,G,GA --opt release;done
  fi
  ;;
esac
python3 aggregate.py results
