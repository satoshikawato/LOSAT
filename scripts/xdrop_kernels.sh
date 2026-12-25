#!/usr/bin/env bash
# Standalone, single-threaded probes. No Cargo dependencies or changes to production code.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
base=87f9abf46e1c45944a1d423c754bbd3dc6085c26
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
echo "base=$base trial=$(git rev-parse HEAD)"
rustc -Vv
node --version
lscpu | grep -E '^(Architecture|Model name|CPU\(s\)):' || true
mkdir "$tmp/base" "$tmp/trial"
git archive "$base" LOSAT/src/utils | tar -xC "$tmp/base"
cp -R LOSAT/src/utils "$tmp/trial/utils"
mv "$tmp/base/LOSAT/src/utils" "$tmp/base/utils"
unset LOSAT_X_DPNOAVX LOSAT_X_DPNO8
# Retain the repository kernels, stack alignment and test generators. Skip only reporting,
# switch telemetry, the thread pool and diagnostic capture in this stand-alone test crate.
cat > "$tmp/main.rs" <<'RS'
#![allow(dead_code, unused_imports)]
mod report { pub mod ostream { pub(crate) use std::eprintln as diag_line; } }
mod utils {
    pub mod x_frame;
    pub mod xdrop_simd;
    pub mod xswitch {
        pub fn on(name: &str) -> bool {
            assert!(matches!(name, "LOSAT_X_DP32" | "LOSAT_X_DPNIBBLE" |
                "LOSAT_X_DPEMASK" | "LOSAT_X_DPEDGE" | "LOSAT_X_DPNEON2"));
            true
        }
    }
    pub mod xdiag {
        pub const ON: bool = false;
        pub use std::env::{var, var_os};
    }
    pub mod xreach {
        macro_rules! x_reach { ($name:literal, $own:expr) => {{ let _ = $own; }}; }
        pub(crate) use x_reach;
    }
    pub mod process_id { pub use std::process::id as process_id; }
    pub mod test_dir { pub use std::{env::temp_dir, process::id as process_id}; }
}
fn main() { utils::xdrop_simd::direct::exercise(); }
RS
for side in base trial; do
    cp "$tmp/main.rs" "$tmp/$side/"
    cp scripts/xdrop_direct.rs "$tmp/$side/utils/"
    printf '\n#[path = "xdrop_direct.rs"] pub(crate) mod direct;\n' >> "$tmp/$side/utils/xdrop_simd.rs"
    (
        cd "$tmp/$side"
        echo "Building $side"
        flags=(--edition=2021 -C opt-level=3 -C codegen-units=1)
        rustc "${flags[@]}" --test main.rs -o tests
        ./tests --test-threads=1 --nocapture
        # Keep cfg(test) for access to the scalar reference and test Problem, without libtest.
        native=()
        if [[ $(uname -m) == x86_64 ]]; then
            native+=(-C llvm-args=-align-loops=64 -C llvm-args=-max-bytes-for-alignment=63)
        fi
        rustc "${flags[@]}" "${native[@]}" --cfg test main.rs --emit=obj=probe.o,link=probe
        if [[ $(uname -m) == x86_64 ]]; then
            rustc "${flags[@]}" --cfg test --target wasm32-wasip1 -Ctarget-feature=+simd128 \
                main.rs -o probe.wasm
        fi
    )
done
python3 scripts/xdrop_codegen.py "$tmp/base" "$tmp/trial"
cat > "$tmp/run.cjs" <<'JS'
const { WASI } = require('node:wasi');
const wasi = new WASI({version: 'preview1', args: ['probe'], returnOnExit: true});
const moduleBytes = require('node:fs').readFileSync(process.argv[2]);
const instance = new WebAssembly.Instance(new WebAssembly.Module(moduleBytes),
                                          { wasi_snapshot_preview1: wasi.wasiImport });
process.exitCode = wasi.start(instance);
JS
cd "$tmp"
python3 - <<'PY'
import hashlib, os, pathlib, statistics, subprocess
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    print("cpu:", os.sched_getaffinity(0))
for runtime in ["native"] + (["wasip1-simd128"] if pathlib.Path("trial/probe.wasm").exists() else []):
    samples = {}
    signature = None
    for order in ["base trial", "trial base", "base trial"]:
        for side in order.split():
            cmd = [side + "/probe"] if runtime == "native" else ["node", "--no-warnings", "run.cjs", side + "/probe.wasm"]
            raw = subprocess.check_output(cmd).splitlines()
            checks = [v for v in raw if v.startswith(b"CHECK ")]
            if signature is None:
                signature = checks
                print(runtime, "scalar-checked direct outputs", len(checks), "sha256", hashlib.sha256(b"\n".join(checks)).hexdigest())
            if checks != signature:
                raise RuntimeError("direct result or operations mismatch")
            values = [line.decode().split() for line in raw if line.startswith(b"SAMPLE ")]
            if len(values) != (12 if runtime == "native" else 6) or len(checks) != len(values) * 4:
                raise RuntimeError("missing direct measurements")
            for _, tag, cells, ns in values:
                samples.setdefault((tag, cells), {"base": [], "trial": []})[side].append(int(ns) / int(cells))
    def display(v):
        assert len(v) == 3 and min(v) > 0
        return f"{statistics.median(v):.5f} [{min(v):.5f},{max(v):.5f}]"
    for (tag, cells), pair in samples.items():
        a, b = pair["base"], pair["trial"]
        print(f"{runtime} {tag} cells={cells} ns/cell median [min,max] base={display(a)} trial={display(b)} trial/base={statistics.median(b)/statistics.median(a):.4f}")
PY
