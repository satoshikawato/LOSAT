# web/adapter — LOSAT Web engine adapter

A Rust crate that exports LOSAT Web ABI v2 ([`docs/web/abi_v2.md`](../../docs/web/abi_v2.md))
over the engine crate `LOSAT/`, for the two WASI reactors that the application runs:
`losat-web-serial.wasm` and `losat-web-threads.wasm`. ABI v1 (`losat_web_*`, used by
gbdraw) is linked in unchanged. [`web/AGENTS.md`](../AGENTS.md) governs this crate; engine
changes follow the root [`AGENTS.md`](../../AGENTS.md).

| Path | Content |
|---|---|
| `src/lib.rs` | the exports |
| `src/run.rs` | argv parsing (`validate`) and `run`: one `run_local` call writes every supported format, the HSP records and the diagnostics |
| `src/store.rs` | registered inputs (`register`, `release`) |
| `src/input.rs` | the bytes of an input that the host holds, read a window at a time (`input_read`) |
| `src/scan.rs` | the index scan (`scan_*`), reproducing NCBI's reader |
| `src/describe.rs` | `describe`, generated from NCBI's argument tables that the engine's command line reads (`losat::web_adapter::described_parameters`) |
| `src/emit.rs`, `src/json.rs` | output streams to the host, JSON |
| `tests/scan_properties.rs` | property tests of the scan against the parser |
| `tests/v_abi.js` | V-ABI: both reactors under Node, compared with the native CLI |
| `tools/check_build_identity.py` | build identity with LOSAT's command-WASI release builds (plan TD-6) |
| `tools/build_reactors.py` | builds both reactors and records their identity |
| `tools/v_abi_cases.py` | the V-ABI searches (quick for CI, full for gate records) |
| `tools/run_v_abi_parallel.py` | runs `tests/v_abi.js` over a case list in parallel parts and merges the results |

The release profile and the Wasm rustflags are copies of LOSAT's; the identity check
compares them, and every dependency version shared by the two `Cargo.lock` files. Build
outputs go outside the worktree (`--target-dir`).

```bash
python3 web/adapter/tools/check_build_identity.py
(cd web/adapter && cargo +1.92.0 test --locked)
RUSTUP_TOOLCHAIN=1.92.0 python3 web/adapter/tools/build_reactors.py --target-dir <dir> --output-dir <reactors>
(cd LOSAT && cargo +1.92.0 build --release --locked)
python3 web/adapter/tools/v_abi_cases.py --suite quick --out <cases.json>
node web/adapter/tests/v_abi.js --native LOSAT/target/release/losat \
  --serial <reactors>/losat-web-serial.wasm --threads <reactors>/losat-web-threads.wasm \
  --cases <cases.json> [--out <dir>]
```

The full V-ABI suite (`--suite full`) uses the recorded input spellings of the
Gate A regression cases and needs the Gate A lexical root described in
[`docs/evidence/losat_web_e1a/README.md`](../../docs/evidence/losat_web_e1a/README.md).
Its TBLASTN Stage G searches run from the repository root with the run root of
`LOSAT/tests/frozen_paths.py` and carry `frozen_prefix`, with which `v_abi.js` puts
the frozen path prefix back into an output before comparing its frozen hash (the
one replacement of a checkout-path prefix, Owner 2026-11-05).
Its genome-scale TBLASTX searches take a long time in one serial reactor, so gate records
run it with `tools/run_v_abi_parallel.py` (same options as `v_abi.js`, plus `--jobs`).
