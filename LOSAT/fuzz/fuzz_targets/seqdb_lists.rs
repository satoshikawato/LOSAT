//! Fuzzes LOSAT's readers of the bytes of a GI, TI, IPG, taxid or Seq-id list file (`losat::fuzz_entry`).
//! No NCBI counterpart: test plumbing.
#![no_main]

libfuzzer_sys::fuzz_target!(
    init: losat::fuzz_entry::start("seqdb_lists"),
    |data: &[u8]| losat::fuzz_entry::run(data)
);
