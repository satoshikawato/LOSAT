#!/usr/bin/env bash
# The whole trial in one job: Cargo's runner for the test binaries of this crate.
#   CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUNNER=$PWD/trial/runner.sh cargo test --release
# The unit tests run as they are; with `rust_session` come the build of the `losat` command of the same
# tree, the C program (C11, C++17, AddressSanitizer, static library), its items, the loop, the times, the sizes.
set -uo pipefail
binary=$1
case $(basename "$binary") in rust_session-*) ;; *) exec "$@" ;; esac
unset CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUNNER
here=$(cd "$(dirname "$0")/.." && pwd)
release=$(dirname "$(dirname "$binary")")
work=$(mktemp -d "${TMPDIR:-/tmp}/capi.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
section() { printf '\n== %s\n' "$*"; }

section build
# `cargo test` does not build a library without an rlib, so a copy from an earlier build would be tried.
cargo build --release --manifest-path "$here/Cargo.toml" 2>&1 | tail -3
# The loader takes the library from the program's rpath alone.
unset LD_LIBRARY_PATH
mkdir "$work/lib"
cp "$release/liblosat.so" "$release/liblosat.a" "$work/lib/" || exit 1
[ "$release/liblosat.so" -nt "$here/src/lib.rs" ] || echo "FAIL  the library is older than its source"
ls -l "$release/liblosat.so"
(cd "$here/../LOSAT" && cargo build --release --bin losat 2>&1 | tail -3)
losat=$here/../LOSAT/target/release/losat
[ -x "$losat" ] || losat=$(find "${CARGO_TARGET_DIR:-$here/../LOSAT}" -path '*release/losat' -type f | head -1)
ls -l "$losat" "$work"/lib

section compile
cd "$work" || exit 1
flags=(-Wall -Wextra -Werror -O1 -g "-I$here/include")
system=(-lpthread -ldl -lm)
gcc --version | head -1
build() { # NAME COMPILER...
    local name=$1; shift
    "$@" && echo "PASS  compiles: $name" || echo "FAIL  compiles: $name"
}
shared=("-L$work/lib" "-Wl,-rpath,$work/lib" -llosat)
build c11 gcc -std=c11 "${flags[@]}" "$here/trial/trial.c" -o c11 "${shared[@]}" "${system[@]}"
build c++17 g++ -x c++ -std=c++17 "${flags[@]}" "$here/trial/trial.c" -o cpp "${shared[@]}" "${system[@]}"
build c11-asan gcc -std=c11 -fsanitize=address,undefined "${flags[@]}" "$here/trial/trial.c" -o asan "${shared[@]}" "${system[@]}"
build c11-static gcc -std=c11 "${flags[@]}" "$here/trial/trial.c" "$work/lib/liblosat.a" -o static -lgcc_s -lutil -lrt "${system[@]}"

section data
mkdir data
fasta=$here/../LOSAT/tests/fasta
"$losat" makeblastdb -in "$fasta/AP027131.faa" -dbtype prot -out data/db -title trial > makedb.log 2>&1 || cat makedb.log
python3 -I - "$fasta/AP027132.faa" "$fasta/AP027131.faa" data <<'PY'
import sys
def records(path):
    return [r.split("\n", 1) for r in open(path).read().split(">")[1:]]
queries, subjects, out = records(sys.argv[1]), records(sys.argv[2]), sys.argv[3]
def write(name, *rows):
    with open(f"{out}/{name}.faa", "w") as f:
        f.writelines(f">{title}\n{letters}\n" for title, letters in rows)
write("hits", *[(t, s.strip()) for t, s in queries[:10]])
write("none", ("nothing", "WCHWMCHPWCMHWPCYHWCMPHWYCHWMPC"))
one = subjects[1][1].replace("\n", "")
write("multi", ("twice", one[200:350] + one[:150]))
write("bad", ("unreadable", "MKT%%%%AYIAK"))
write("one", ("one", queries[0][1].strip()))
PY
run_losat() { # NAME FORMAT QUERY DB OPTIONS...: the files NAME.outF, NAME.err, NAME.status
    local name=$1 format=$2 query=$3 db=$4; shift 4
    "$losat" blastp -query "data/$query.faa" -db "$db" "$@" -outfmt "$format" -out "data/$name.out$format" 2> "data/$name.err"
    echo $? > "data/$name.status"
}
options=(-evalue 1e-5 -num_threads 2)
for name in hits none multi; do for format in 5 0 6; do run_losat $name $format $name "$work/data/db" "${options[@]}"; done; done
run_losat bad 6 bad "$work/data/db" "${options[@]}"
run_losat badformat 99 hits "$work/data/db" "${options[@]}"
run_losat badoption 6 hits "$work/data/db" -nosuch 1
run_losat nodb 6 hits "$work/data/missing" "${options[@]}"
wc -l data/*.out6 | head -4
cut -f1,2,3,7-10 data/multi.out6

for program in c11 cpp static; do section "check $program"; "./$program" check "$work/data"; echo "rc $?"; head -c 2000 data/silent; done

section "AddressSanitizer, LeakSanitizer and UBSan (the C side and the heap of both)"
ASAN_OPTIONS=detect_leaks=1:log_path=$work/asan.log ./asan check "$work/data" | grep -c ^PASS
echo "check rc ${PIPESTATUS[0]}"; head -c 1000 data/silent
ASAN_OPTIONS=detect_leaks=1:log_path=$work/asan.log ./asan loop "$work/data" 50 | tail -1
echo "loop rc ${PIPESTATUS[0]}"
for log in asan.log.*; do [ -f "$log" ] && head -60 "$log"; done
command -v valgrind || echo "no valgrind here"

section "1,000 calls"
./c11 loop "$work/data" 1000; echo "rc $?"

cpu=$(taskset -cp $$ | sed 's/.*: //; s/[,-].*//')
section "times: 200 calls, one thread, CPU $cpu, eleven rounds"
taskset -cp "$cpu" $$ > /dev/null
for round in {1..11}; do
    "$binary" "$work/data/db" data/one.faa 200
    ./c11 time "$work/data/db" data/one.faa 200 report
    ./c11 time "$work/data/db" data/one.faa 200 hsps
done | tee times
python3 -I - times <<'PY'
import statistics, sys
rows = {}
for line in open(sys.argv[1]):
    rows.setdefault(line.split()[0], []).append(float(line.split()[1]))
for name, values in rows.items():
    print(f"{name}: median {statistics.median(values):.4f} ms, least {min(values):.4f}, most {max(values):.4f}")
PY

section sizes
cp "$work/lib/liblosat.so" so; cp "$work/lib/liblosat.a" a; cp "$losat" program
strip --strip-unneeded so; strip --strip-debug a; strip program; cp static linked; strip linked
gzip -9 -k so a program
ls -l "$work/lib/liblosat.so" "$work/lib/liblosat.a" so so.gz a a.gz program program.gz linked | awk '{print $5, $9}'
echo "exported: $(nm -D --defined-only so | awk '{print $3}' | tr '\n' ' ')"
echo "needed: $(readelf -d so | awk '/NEEDED|SONAME/ {print $2, $NF}' | tr '\n' ' ')"
echo "glibc: $(objdump -T so | grep -o 'GLIBC_[0-9.]*' | sort -Vu | tail -1)"
nm -S --size-sort "$work/lib/liblosat.so" | python3 -I -c '
import sys
arrow = sum(int(row[1], 16) for row in map(str.split, sys.stdin) if len(row) == 4 and "arrow" in row[3])
print("symbols with arrow in their name:", arrow, "bytes")'
exit 0
