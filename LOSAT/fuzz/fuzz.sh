#!/bin/sh
# Builds and runs the fuzz targets (README.md). They are one program, `readers`, whose variable
# LOSAT_FUZZ_TARGET names the target.
set -eu
fuzz=$(cd "$(dirname "$0")" && pwd)
cd "$fuzz"
# LOSAT/.cargo/config.toml would put this crate's build in LOSAT/target.
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$fuzz/target}"
bin="$CARGO_TARGET_DIR/x86_64-unknown-linux-gnu/release/readers"
targets="seqdb_volume seqdb_lookup seqdb_tax seqdb_lists seqdb_rps seqdb_gi_mask dbindex asn_document asn_pssm asn_archive asn_strategy asn_seq_entry defline_ber"
# A hang, or an allocation that a damaged count sizes, is a finding. The time is wall time: the slowest
# sound inputs known are an index file whose damaged count is near 2^31 (a bitmap of that many
# sequences), 2 to 5 s alone and over 25 s on a machine with three busy threads per CPU, and an ASN.1
# text with a message for each of its 62,000 characters, 8 s alone.
limits="-timeout=60 -rss_limit_mb=2048 -malloc_limit_mb=512"

usage() {
    cat >&2 <<EOF
usage: $0 build                             build the program
       $0 targets                           print the names of the targets
       $0 seeds                             write the seed inputs of every target to corpus/<target>
       $0 run <target> [libFuzzer options]  search from corpus/<target>; findings go to artifacts/<target>
       $0 one <target> <input>...           run inputs once each
       $0 tmin <target> <input> <output>    minimise a crashing input
       $0 cmin <target> <new directory>     copy the inputs of corpus/<target> that add coverage
       $0 unpack <target> <input> <dir>     write the files that an input stands for
targets: $targets
EOF
    exit 2
}

[ $# -ge 1 ] || usage
command=$1
shift
case "$command" in
targets)
    printf '%s\n' $targets
    exit 0
    ;;
build)
    # The compiler of the product (rust-toolchain.toml) with its unstable flags open, which the
    # sanitizer needs. The prebuilt cargo-fuzz is a musl program and would build for its own target.
    # Without --strip-dead-code cargo-fuzz has rustc generate code for every function of LOSAT.
    export RUSTC_BOOTSTRAP=1
    exec cargo fuzz build --fuzz-dir "$fuzz" --target x86_64-unknown-linux-gnu --codegen-units 16 \
        --strip-dead-code "$@"
    ;;
seeds)
    for target in $targets; do
        LOSAT_FUZZ_TARGET="$target" LOSAT_FUZZ_SEEDS="$fuzz/corpus/$target" "$bin"
    done
    exit 0
    ;;
esac

[ $# -ge 1 ] || usage
export LOSAT_FUZZ_TARGET="$1" RUST_BACKTRACE="${RUST_BACKTRACE:-1}"
shift
case " $targets " in
*" $LOSAT_FUZZ_TARGET "*) ;;
*) usage ;;
esac
corpus="corpus/$LOSAT_FUZZ_TARGET"
artifacts="artifacts/$LOSAT_FUZZ_TARGET"
mkdir -p "$corpus" "$artifacts"
case "$command:$#" in
# First every input of the corpus once: with -fork libFuzzer drops an input of the corpus that fails and
# goes on. It also goes on after a hang or an oversized allocation, and ends with 0.
run:*)
    "$bin" "$corpus" $limits "-artifact_prefix=$artifacts/" "$@" -fork=0 -runs=0
    exec "$bin" "$corpus" $limits -ignore_timeouts=0 -ignore_ooms=0 "-artifact_prefix=$artifacts/" "$@"
    ;;
one:0) usage ;;
one:*) exec "$bin" $limits "-artifact_prefix=$artifacts/" "$@" ;;
tmin:2) exec "$bin" $limits -minimize_crash=1 -max_total_time=60 "-exact_artifact_path=$2" "$1" ;;
# An input that fails is not copied; it goes to artifacts/<target>.
cmin:1) mkdir -p "$1" && exec "$bin" $limits "-artifact_prefix=$artifacts/" -merge=1 "$1" "$corpus" ;;
unpack:2) LOSAT_FUZZ_UNPACK="$2" exec "$bin" "$1" ;;
*) usage ;;
esac
