#!/usr/bin/env bash
# REPO=path python3 prepare.py ... and python3 oracles.py ... must run first.
set -euo pipefail
trial=${TRIAL:-bin/v3}
base=${DEV:-bin/dev}
label=${LABEL:-results}
kind=${KIND:-release}
run(){ python3 -u bench.py "$@" --trial "$trial" --base "$base" --label "$label" --opt "$kind"; }
case "$1" in
 pilot)
  run pilot blastp 5 dev,off,A,B,AB
  run pilot blastp-fast 5 dev,off,L,F,FA
  run pilot blastp 5 dev,A,G,GA --threads 1
  run pilot blastp-fast 5 dev,F,FA --threads 1
  ;;
 known)
  q=$2
  run "$q" blastp 6 dev,off,A,B,AB,G,GA,P,PA,APA,DPA,DPAA
  run "$q" blastp-fast 6 dev,off,A,F,FA,G,GFA,P,PA,FAPA
  ;;
 routes)
  q=$2
  run "$q" blastp 0 dev,off,A,B,AB,G,D,GA,P,PA,APA,DPA,DPAA --profile --suffix _route
  run "$q" blastp-fast 0 dev,off,A,F,FA,G,D,GFA,P,PA,FAPA --profile --suffix _route
  ;;
 independent)
  q=$2
  run "$q" blastp 3 dev,A,GA
  run "$q" blastp-fast 5 dev,FA,GFA
  ;;
 controls)
  run native-short blastp-short 5 dev,off,A,G,GA
  for q in main real short; do
   t=blastp; if [[ "$q" == "short" ]];then t=blastp-short;fi
   run "$q" "$t" 3 dev,A,G,GA
  done
  ;;
esac
