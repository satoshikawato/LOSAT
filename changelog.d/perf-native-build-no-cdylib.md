- Building LOSAT from source takes less time: the library crate no longer also links a shared library that only
  its WebAssembly library module used, which every `cargo install losat`, Python wheel and repository build paid
  for. The programs and what they write are unchanged. If you build LOSAT's WebAssembly library module (ABI v1)
  yourself, `cargo build --lib` no longer makes it; run
  `python3 LOSAT/tests/build_wasi_artifacts.py --kind serial-reactor --target-dir <dir> --output-dir <modules>`
  (or `--kind threaded-reactor`).
