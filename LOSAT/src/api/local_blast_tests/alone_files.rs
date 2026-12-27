//! The run alone of a format of a call of several formats for its error (`api::alone`,
//! `ReportOutputs::alone_stop_errors`) writes to a sink of the kind of the format's (review
//! RV-PORTS0 M6 of line RG-XT X7-2h): outfmt 13 and 14 given to a receiver of their side files
//! (`OutputSink::Files`) fail as their runs alone do. No product entry makes such a call: LOSAT
//! Web gives that sink only to the argv's own format, the first of its search, which never meets
//! BLASTP's stop of a later format, and the library's calls have no receiver of side files; a
//! caller of the program's entries (`run_local_database_blastp`) can give it to a later format.

use std::path::Path;

use super::support::search_called_to;

/// A blastp call of `tests/db_search/multidb/ldo_qc.faa` on `lda ldp` (the call of
/// `blastp::a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on`) of the
/// formats `formats` (outfmt, whether it fails alone: `FormatRefusal::FailsAlone`, else
/// `FailsCall`), outfmt 13 and 14 to a receiver of their side files, the others to writers
/// (`support::search_called_to`): the call's result, each format's bytes and the error of each
/// format that failed alone.
fn call(formats: &[(&str, bool)]) -> (Result<(), String>, Vec<Vec<u8>>, Vec<Option<String>>) {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/multidb");
    let database = ["lda", "ldp"]
        .map(|name| directory.join(name).display().to_string())
        .join(" ");
    let argv = [
        "losat",
        "blastp",
        "-query",
        "tests/db_search/multidb/ldo_qc.faa",
        "-db",
        database.as_str(),
    ];
    let called = search_called_to(&argv, formats, false, None, None, true);
    (called.result, called.sinks, called.refused)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:887-899
// The call of `a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on`
// (ldo_qc.faa on `lda ldp`) with outfmt 14 or 13 after outfmt 8, given to a receiver of their side
// files (`OutputSink::Files`): outfmt 8 never prefetches and goes on with its alone bytes, and the
// later format, whose batches' prefetch stops at the lookup of `ref|NP_000002.1|` beside lda,
// which has no accession table, fails with the error of its run alone (`DB contains no accession
// info.`), alone under `FailsAlone` and the call's under `FailsCall`. Until then the call searched
// that format alone into a writer without side files, which stopped at NCBI's XInclude error
// ("Please provide a file name"), and the call gave that error (review RV-PORTS0 M6 of line RG-XT
// X7-2h).
#[test]
fn a_side_files_format_whose_batches_stop_fails_with_its_alone_error() {
    let (eight, eight_alone, _) = call(&[("8", false)]);
    assert_eq!(eight, Ok(()), "outfmt 8 alone");
    for later in ["14", "13"] {
        let alone = call(&[(later, false)])
            .0
            .expect_err("the format alone stops at its prefetch");
        assert_eq!(
            alone.trim_end(),
            "LOSAT database error: DB contains no accession info.",
            "outfmt {later} alone"
        );
        let (result, sinks, refused) = call(&[("8", true), (later, true)]);
        assert_eq!(
            result,
            Ok(()),
            "outfmt {later}: the call where formats fail alone"
        );
        assert!(
            sinks[0] == eight_alone[0],
            "outfmt {later}: outfmt 8 as alone"
        );
        assert_eq!(
            refused,
            [None, Some(alone.clone())],
            "outfmt {later}: its alone error"
        );
        assert_eq!(
            call(&[("8", false), (later, false)]).0,
            Err(alone),
            "outfmt {later}: the call where formats fail the call"
        );
    }
}
