#!/bin/sh
# Runs `cargo fuzz <arguments>` on this crate with what its build needs (README.md):
# the compiler of the product (rust-toolchain.toml) with its unstable flags open, which the
# sanitizer needs, and `cfg(losat_fuzz)`, which compiles `losat::fuzz_entry`.
# `./fuzz.sh seeds` writes the seed inputs of every built target to corpus/<target>.
# `./fuzz.sh unpack <target> <input> <dir>` writes the files that an input stands for to <dir>.
set -eu
fuzz=$(cd "$(dirname "$0")" && pwd)
cd "$fuzz"
# LOSAT/.cargo/config.toml would put this crate's build in LOSAT/target.
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$fuzz/target}"
bin="$CARGO_TARGET_DIR/x86_64-unknown-linux-gnu/release"
case "${1:-}" in
seeds)
    for source in fuzz_targets/*.rs; do
        target=$(basename "$source" .rs)
        LOSAT_FUZZ_SEEDS="$fuzz/corpus/$target" "$bin/$target"
    done
    ;;
unpack)
    [ $# -eq 4 ] || { echo "usage: $0 unpack <target> <input> <dir>" >&2; exit 2; }
    LOSAT_FUZZ_UNPACK="$4" "$bin/$2" "$3"
    ;;
'')
    echo "usage: $0 <cargo fuzz arguments> | seeds | unpack <target> <input> <dir>" >&2
    exit 2
    ;;
*)
    command=$1
    shift
    export RUSTC_BOOTSTRAP=1
    # The search code that no target reaches is dead code in this build.
    export RUSTFLAGS="--cfg losat_fuzz -Adead_code -Aunused_imports ${RUSTFLAGS:-}"
    case "$command" in
    # The prebuilt cargo-fuzz is a musl program and would build for its own target. Without
    # --strip-dead-code cargo-fuzz has rustc generate code for every function of LOSAT.
    build | check | run | tmin | cmin | coverage)
        set -- --target x86_64-unknown-linux-gnu --codegen-units 16 --strip-dead-code "$@"
        ;;
    esac
    exec cargo fuzz "$command" --fuzz-dir "$fuzz" "$@"
    ;;
esac
