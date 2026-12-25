//! The test of an RPS-BLAST database's volumes (`seqdb/rps_tests.rs`) that names a volume of a
//! database from the working directory, `LOSAT/` (`tests/db_search/delta/deltatest`).
//!
//! No NCBI counterpart: test plumbing.

use std::path::Path;

use crate::seqdb::rps::VolumeNamed;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:380-399
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:518-529
#[test]
fn a_volume_of_several_is_named_as_found_again_from_the_current_directory() {
    // NCBI's search of a database of several volumes opens each by its recorded path, which
    // `FindVolumePaths` finds again in the current directory, the search path's first: the
    // errors of its files name the current directory joined to it, `..` removed (and links
    // followed outside Windows). The volume of one volume keeps the recorded path. Unit tests
    // run in the package's directory.
    let base = Path::new("tests/db_search/delta/../delta/deltatest");
    assert!(base.with_extension("rps").is_file(), "run from LOSAT/");
    assert_eq!(
        VolumeNamed::AsRecorded.path(base),
        b"tests/db_search/delta/../delta/deltatest"
    );
    let cwd = std::env::current_dir().unwrap();
    let cwd = if cfg!(windows) {
        cwd
    } else {
        std::fs::canonicalize(cwd).unwrap()
    };
    let found = cwd
        .join("tests")
        .join("db_search")
        .join("delta")
        .join("deltatest");
    assert_eq!(
        VolumeNamed::FoundAgain.path(base),
        crate::utils::os_bytes::path_bytes(&found).into_owned()
    );
}
