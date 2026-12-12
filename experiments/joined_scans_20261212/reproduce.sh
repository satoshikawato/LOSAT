#!/usr/bin/env bash
# From a clone with the experiment branch fetched. Linux, Python >=3.11,
# rustup with 1.92.0 installed, and the NCBI BLAST+ 2.17.0 binaries on PATH.
# One group at a time on an otherwise idle, four-vCPU host.
set -euo pipefail
if [[ $# != 2 && $# != 3 ]]; then
    echo "Usage: bash reproduce.sh GROUP NEW_DIRECTORY [main|large|diverse]" >&2
    exit 2
fi
group=$1
unset PROFILE_VARIANTS
export BENCH_SERIES=${3:-main}
case "$BENCH_SERIES" in
    main|large) ;;
    diverse)
        [[ $group == rps || $group == rpst ]]
        export PROFILE_VARIANTS=wide BENCH_SERIES=large
        ;;
    *) echo "Expected main, large or diverse"  >&2; exit 2 ;;
esac
case "$group" in
    profiles) [[ $BENCH_SERIES == main ]]; cases=rps,rpst; source_group=tpssm ;;
    rps|rpst) [[ $BENCH_SERIES == large ]]; cases=$group; source_group=tpssm ;;
    delta) cases=delta; source_group=tpssm ;;
    extra) [[ $BENCH_SERIES == main ]]; cases=phi,pssm,msa,tpssm; source_group=tpssm ;;
    tx|ps|short|nucl|rm|mega|dc|p|pf|x|xf|tn|tf|psi) cases=$group; source_group=$group ;;
    *) echo "Unknown group $group" >&2; exit 2 ;;
esac
base=b86a9f5e6cc8a45364b72d080e2947888c995a67
trial=${LOSAT_REVISION:-d887b57a85d9ea3a0a70398603c2fba583ba6121}
scripts=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$scripts" rev-parse --show-toplevel)
export LC_ALL=C TZ=UTC BLAST_USAGE_REPORT=false CARGO_INCREMENTAL=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -- "$2"
cd "$2"
mkdir -p bin evidence
# Build the two snapshots outside the user's working tree.
for binary in dev-losat losat; do
    ref=$trial
    if [[ $binary == dev-losat ]]; then ref=$base; fi
    mkdir "src-$binary"
    git -C "$repo" archive "$ref" | tar -xf - -C "src-$binary"
    (
        cd "src-$binary"
        cargo +1.92.0 build --release --locked --manifest-path LOSAT/Cargo.toml --bin losat
        cp LOSAT/target/release/losat "../bin/$binary"
    )
done
{
    echo "dev $base"
    echo "candidate $trial"
    sha256sum bin/*
    rustc +1.92.0 -Vv
    makeblastdb -version
    uname -a
    lscpu
    python3 -V
    free -h
    nproc
} | tee evidence/machine.txt
python3 "$scripts/inputs.py" "$source_group" data
if [[ $source_group == tpssm ]]; then
    count=6400
    if [[ $group == rps || $group == rpst ]]; then count=12800; fi
    if [[ $group == extra ]]; then count=64; fi
    cap=2500
    if [[ $group == delta ]]; then cap=20000; fi
    PROFILE_VOLUME=$cap PROFILE_COUNT=$count python3 "$scripts/profile_inputs.py" data
    if [[ $group == delta ]]; then test -s data/profiledb.rps; fi
fi
python3 -u "$scripts/run.py" "$cases" | tee evidence/console.txt
