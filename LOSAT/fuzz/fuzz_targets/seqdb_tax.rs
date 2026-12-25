//! Fuzzes LOSAT's readers of taxdb.bti and taxdb.btd, and taxonomy4blast.sqlite3 (`losat::fuzz_entry`).
//! No NCBI counterpart: test plumbing.
#![no_main]

libfuzzer_sys::fuzz_target!(
    init: losat::fuzz_entry::start("seqdb_tax"),
    |data: &[u8]| losat::fuzz_entry::run(data)
);
