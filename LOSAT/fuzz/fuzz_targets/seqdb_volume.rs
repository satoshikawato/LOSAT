//! Fuzzes LOSAT's readers of the volume files, mask columns and alias files of a database (`losat::fuzz_entry`).
//! No NCBI counterpart: test plumbing.
#![no_main]

libfuzzer_sys::fuzz_target!(
    init: losat::fuzz_entry::start("seqdb_volume"),
    |data: &[u8]| losat::fuzz_entry::run(data)
);
