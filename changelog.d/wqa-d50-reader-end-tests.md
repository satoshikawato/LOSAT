- Tests: the library tests of a query reader error at a later batch (`LOSAT/src/api/reader_end_tests.rs`) build and
  run in CI again; no module had declared the file since it reached dev on 2026-11-22, so none of its 10 tests ran.
  Its BLASTN row of a batch read past its earlier records now also covers the second batch of 100 letters that
  BLASTN's batch size mixer gives after a batch with one extension, as NCBI BLAST+ 2.17.0 does.
  `check_crate_test_files.py` now reads every Cargo package of the repository (LOSAT, the Web adapter, the Python
  binding) and fails for a Rust file that neither a crate root nor a test target reaches, such as a `*_tests.rs` no
  module declares, and for a target that a `Cargo.toml` declares without its file.
