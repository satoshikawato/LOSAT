//! The tests of `makeblastdb -input_type blastdb` (`writedb/raw_source_tests.rs`) whose inputs are
//! named from the working directory, `LOSAT/` (`tests/db_search/...`). Their helpers shared with
//! the shared layer's tests are in `LOSAT/tests/makeblastdb_run_support/mod.rs`.
//!
//! No NCBI counterpart: test plumbing.

use super::makeblastdb_run_support::{base_in, files_of, makeblastdb};
use crate::utils::test_dir::TempDir;

/// An alias file whose OID list file NCBI cannot read as a list (no byte: SIGSEGV; the header
/// alone: an assertion whose text names NCBI's source file) is LOSAT's refusal of the input, in
/// its words, before any file is written (exit status 1). The lists NCBI reads are the cases
/// `B_al_*` of `blastdb_input_runs_as_makeblastdb`.
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn oid_list_files_ncbi_cannot_read_are_refused() {
    let tmp = TempDir::unique("writedb-raw-oidlist");
    let out = base_in(&tmp, "db");
    for (name, file) in [("p_empty", "empty.msk"), ("p_hdr", "hdr.msk")] {
        let input = format!("tests/db_search/oidlist/{name}");
        let (status, log, err) = makeblastdb(&[
            "-in",
            &input,
            "-input_type",
            "blastdb",
            "-dbtype",
            "prot",
            "-out",
            &out,
        ]);
        assert_eq!((status, log.as_str()), (1, ""), "{name}: {err}");
        assert!(
            err.starts_with("losat makeblastdb: ") && err.contains(file),
            "{name}: {err}"
        );
        assert!(
            err.ends_with("this database is not supported as input by LOSAT's makeblastdb\n"),
            "{name}: {err}"
        );
        assert_eq!(files_of(&tmp), Vec::<String>::new(), "{name}");
    }
}

/// An alias file whose `OID_MASK_TYPE` leaves a sequence without a definition line (line RG
/// D1b-2): NCBI's makeblastdb stops with a null pointer exception (exit status 255, probe mkbd of
/// D1b-2, for `ompx`, `tall`, `omnx`, `omp4x` and `ntall`), LOSAT refuses the input at that sequence, before any file is written. An
/// alias whose sequences each keep a line is copied with the lines it keeps (cases `B_al_om`, `B_al_omn`, `B_al_t0`, `B_al_t2`,
/// `B_al_j2` and `B_al_j5` of `blastdb_input_runs_as_makeblastdb`).
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn a_sequence_the_mask_type_leaves_without_a_line_is_refused() {
    let tmp = TempDir::unique("writedb-raw-oidmask");
    let out = base_in(&tmp, "db");
    for (name, dbtype, oid) in [
        ("ompx", "prot", 2),
        ("tall", "prot", 1),
        ("omnx", "nucl", 2),
        ("omp4x", "prot", 2),
        ("ntall", "nucl", 1),
    ] {
        let input = format!("tests/db_search/oidmask/{name}");
        let (status, log, err) = makeblastdb(&[
            "-in",
            &input,
            "-input_type",
            "blastdb",
            "-dbtype",
            dbtype,
            "-out",
            &out,
        ]);
        // The refusal comes at the copy, after the lines makeblastdb writes first.
        assert_eq!(status, 1, "{name}: {log}{err}");
        assert!(log.contains("Building a new DB"), "{name}: {log}");
        assert!(
            err.contains(&format!(
                "OID {oid} of the input database: the sequence has no definition line"
            )),
            "{name}: {err}"
        );
        assert_eq!(files_of(&tmp), Vec::<String>::new(), "{name}");
    }
}
