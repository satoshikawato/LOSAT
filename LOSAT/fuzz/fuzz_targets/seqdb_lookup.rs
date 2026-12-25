//! Fuzzes LOSAT's readers of the ISAM (version 4) and LMDB (version 5) lookup files of a database (`losat::fuzz_entry`).
//! No NCBI counterpart: test plumbing.
#![no_main]

libfuzzer_sys::fuzz_target!(
    init: losat::fuzz_entry::start("seqdb_lookup"),
    |data: &[u8]| losat::fuzz_entry::run(data)
);
