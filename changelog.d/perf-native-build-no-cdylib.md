- Building LOSAT from source takes less time: `cargo install losat`, the Python wheels and every other native build no
  longer also compile a shared library that nothing used. In one paired release build on Linux (6 CPUs each) 39 min 42 s
  became 30 min 44 s. What the programs write is unchanged. If you build LOSAT's WebAssembly library module (ABI v1)
  yourself, `cargo build --lib` no longer makes it. Run
  `python3 LOSAT/tests/build_wasi_artifacts.py --kind serial-reactor --target-dir <dir> --output-dir <modules>`
  (Python 3.11 or later and Node.js), which writes `losat-serial-reactor.wasm`; `--kind threaded-reactor` writes
  `losat-threaded-reactor.wasm`, with the shared-memory guard that LOSAT's own threaded modules carry.
