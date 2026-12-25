#!/usr/bin/env bash
# Linux x86-64, from a checkout of the experiment including its pinned base.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
[[ $(uname -m) == x86_64 ]]
base=87f9abf46e1c45944a1d423c754bbd3dc6085c26
trial=$(git rev-parse HEAD)
git merge-base --is-ancestor "$base" "$trial"
echo "X-drop release comparison: $base -> $trial"
rustc -Vv
cargo -V
lscpu | grep -E '^Model name:|^CPU\(s\):|^Flags:'
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
mkdir "$tmp"/{src,base,trial}

# Only the X-drop sources may differ between builds. The temporary checkout
# has its own index and no test data; frozen checks run in the original tree.
paths=':(glob)LOSAT/src/utils/*xdrop*.rs'
git diff --exit-code "$base" "$trial" -- LOSAT ':(exclude,glob)LOSAT/src/utils/*xdrop*.rs'
git diff --stat "$base" "$trial" -- "$paths"
gitdir=$(git rev-parse --absolute-git-dir)
checkout_files() (
    cd "$tmp/src"
    export GIT_DIR="$gitdir" GIT_WORK_TREE="$tmp/src" GIT_INDEX_FILE="$tmp/index"
    git restore --source="$1" --worktree -- "${@:2}"
)
GIT_INDEX_FILE="$tmp/index" git read-tree "$trial"
checkout_files "$trial" LOSAT ':(exclude)LOSAT/tests'
export CARGO_TARGET_DIR="$tmp/target"
for tag in base trial; do
    checkout_files "${!tag}" "$paths"
    echo "Building $tag"
    (cd "$tmp/src/LOSAT" && cargo build --locked --release --bin losat)
    cp "$CARGO_TARGET_DIR/release/losat" "$tmp/$tag/losat"
    size "$tmp/$tag/losat"
    objcopy --only-section=.text -O binary "$tmp/$tag/losat" "$tmp/$tag/text.bin"
    test -s "$tmp/$tag/text.bin"
    sha256sum "$tmp/$tag/text.bin"
done

if cmp -s "$tmp/base/text.bin" "$tmp/trial/text.bin"; then
    echo 'Release .text sections are byte-identical'
else
    echo 'Release .text differs. Inspect per-backend code and timings separately.'
fi

python3 -u scripts/xdrop_compare.py "$tmp/base/losat" "$tmp/trial/losat"

# Same oracle and wording mapping as ci_fast_regressions.py. stdout and stderr
# must match the frozen NCBI -subject data byte for byte after that mapping.
cd docs/evidence/losat_web_e2a
frozen() {
    echo "Frozen check_losat.py --programs blastn,blastp,blastx,tblastn $*"
    python3 check_losat.py --losat "$tmp/trial/losat" \
        --programs blastn,blastp,blastx,tblastn "$@" | tee "$tmp/check.tsv" |
        awk -F '\t' '$2 != "same" {print}'
    grep -Eq '^# fixtures=[1-9][0-9]* differing=\[\]$' "$tmp/check.tsv"
}
frozen --threads 1 --outfmts 0,6,7
frozen --threads 4 --only xdp.
frozen --threads 4 --only xdrop.
