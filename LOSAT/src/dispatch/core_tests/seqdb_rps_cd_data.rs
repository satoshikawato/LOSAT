//! The test of the CD files of an RPS-BLAST database (`seqdb/rps/cd_data_tests.rs`) that opens a
//! database named from the working directory, `LOSAT/` (`tests/db_search/delta/prof_rps`).
//!
//! No NCBI counterpart: test plumbing.

use std::path::Path;

use crate::seqdb::rps::{CdProfileFiles, RpsOpenError};

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-261
#[test]
fn a_volume_found_in_a_relative_blastdb_keeps_its_relative_name() {
    // NCBI's search path keeps a relative `BLASTDB` relative, and the reader records the volume
    // that it finds there so: NCBI's deltablast with `BLASTDB=tests/db_search/delta` and
    // `-rpsdb prof_rps` names `tests/db_search/delta/prof_rps.wcounts` (the fixture row
    // `db.dl.rpsonly.bdb.0`), not the path from the root that `canonicalize` gave. Unit tests run
    // in the package's directory; `prof_rps` has no `.wcounts`.
    let base = Path::new("tests/db_search/delta/prof_rps");
    assert!(base.with_extension("rps").is_file(), "run from LOSAT/");
    let Err(RpsOpenError::Ncbi(text)) = CdProfileFiles::open(base, "DELTABLAST") else {
        panic!("expected NCBI's error");
    };
    assert_eq!(
        String::from_utf8_lossy(&text),
        "Cannot memory map RPS-BLAST database file: tests/db_search/delta/prof_rps.wcounts"
    );
}
