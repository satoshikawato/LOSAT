#!/usr/bin/env bash
# Linux x86-64. Use one runner, one baseline build and the exact three trial trees.
# The working tree, including LOSAT/src/seqid/relation.rs, is never changed.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
[[ $(uname -m) == x86_64 ]]
base=87f9abf46e1c45944a1d423c754bbd3dc6085c26
stages=(
    "$base"
    a50720242cccfa49e22dbaa869ec4d2fd5ad21fd
    92ca4a53b49e97f712ea39af5a7b0dd5782767a2
    c0fed5c93c103eb507803248fe00f36f28bf5e2e
)
rustc -Vv
cargo -V
lscpu | grep -E '^Model name:|^CPU\(s\):|^Flags:'
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
mkdir "$tmp"/{src,base,trial}

paths=':(glob)LOSAT/src/utils/*xdrop*.rs'
gitdir=$(git rev-parse --absolute-git-dir)
checkout_files() (
    cd "$tmp/src"
    export GIT_DIR="$gitdir" GIT_WORK_TREE="$tmp/src" GIT_INDEX_FILE="$tmp/index"
    git restore --source="$1" --worktree -- "${@:2}"
)
for trial in "${stages[@]}"; do
    git merge-base --is-ancestor "$base" "$trial"
    git diff --exit-code "$base" "$trial" -- LOSAT ':(exclude,glob)LOSAT/src/utils/*xdrop*.rs'
done
git diff --exit-code "${stages[3]}" HEAD -- LOSAT
GIT_INDEX_FILE="$tmp/index" git read-tree "${stages[3]}"
checkout_files "${stages[3]}" LOSAT ':(exclude)LOSAT/tests'

# The pinned baseline itself fails E0277: AddedHandles derives Clone but
# its HandleKeys field does not. Derive Clone once in the common disposable
# source tree. The same file remains in place for all four cargo invocations.
relation="$tmp/src/LOSAT/src/seqid/relation.rs"
echo "Original relation.rs: $(git hash-object "$relation")"
python3 - "$relation" <<'PY'
from pathlib import Path
import sys
p = Path(sys.argv[1])
s = p.read_bytes()
old = b"#[derive(Debug, Default)]\nstruct HandleKeys<S> {"
new = old.replace(b"Debug", b"Clone, Debug")
assert s.count(old) == 1
p.write_bytes(s.replace(old, new))
PY
common=$(git hash-object "$relation")
echo "Shared temporary build fix: derive Clone on HandleKeys, blob=$common"

export CARGO_TARGET_DIR="$tmp/target"
export CARGO_TERM_COLOR=never
build() {
    local tag=$1 rev=$2
    checkout_files "$rev" "$paths"
    [[ $(git hash-object "$relation") == "$common" ]]
    echo "Building $tag=$rev relation.rs=$common"
    (cd "$tmp/src/LOSAT" && cargo build -q --locked --release --bin losat)
    cp "$CARGO_TARGET_DIR/release/losat" "$tmp/$tag/losat"
    size "$tmp/$tag/losat"
    objcopy --only-section=.text -O binary "$tmp/$tag/losat" "$tmp/$tag/text.bin"
    test -s "$tmp/$tag/text.bin"
    wc -c "$tmp/$tag/text.bin"
    sha256sum "$tmp/$tag/text.bin"
}

frozen() (
    cd docs/evidence/losat_web_e2a
    local tag=$1
    shift
    echo "Frozen $tag check_losat.py --programs blastn,blastp,blastx,tblastn $*"
    python3 check_losat.py --losat "$tmp/$tag/losat" \
        --programs blastn,blastp,blastx,tblastn "$@" | tee "$tmp/check.tsv" |
        awk -F '\t' '$2 != "same" {print}' || return 1
    grep -Eq '^# fixtures=[1-9][0-9]* differing=\[\]$' "$tmp/check.tsv"
)

failed=0
check_oracles() {
    frozen "$1" --threads 1 --outfmts 0,6,7 || failed=1
    frozen "$1" --threads 4 --only xdp. || failed=1
    frozen "$1" --threads 4 --only xdrop. || failed=1
}
build base "$base"
check_oracles base
# With no argument, compare all three variants. A CI retry can run just
# the variant left unfinished when the original one-hour limit elapsed.
if [[ $# == 0 ]]; then
    set -- 3 1 2
fi
for i in "$@"; do
    [[ "$i" =~ ^[123]$ ]] || exit 2
    trial=${stages[i]}
    echo "X-drop release comparison: $base -> $trial"
    git diff --stat "$base" "$trial" -- "$paths"
    build trial "$trial"
    if cmp -s "$tmp/base/text.bin" "$tmp/trial/text.bin"; then
        echo 'Release .text sections are byte-identical'
    else
        echo 'Release .text differs. Inspect per-backend code and timings separately.'
    fi
    python3 -u scripts/xdrop_compare.py "$tmp/base/losat" "$tmp/trial/losat" || failed=1
    check_oracles trial
done
exit "$failed"
