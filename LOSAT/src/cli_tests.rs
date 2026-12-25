use super::*;

// Line DBID pfoff-1 (DECISIONS 62): `CATCH_ALL` reports a `CSeqDBException` (blastp 2.17.0,
// outfmt 13 of `pP pU` with the prefetch off: `BLAST Database error: DB contains no accession
// info.`, exit 2) before any other `CException` (`Error: ` and `what()`, exit 255).
#[test]
fn catch_all_reports_a_seqdb_exception_as_a_database_error() {
    use crate::ncbi_exception::{NcbiException, ThrowSite};
    let site = crate::seqdb::lookup_throw_site(b"DB contains no accession info.").unwrap();
    let error = NativeError::exception(&NcbiException::new(site, "DB contains no accession info."));
    assert_eq!(error.exit, 2);
    assert_eq!(
        error.message,
        b"LOSAT database error: DB contains no accession info.\n"
    );
    let other = NcbiException::new(
        ThrowSite {
            file: "src/corelib/ncbistr.cpp",
            line: 852,
            kind: "CStringException::eConvert",
            function: Some("ncbi::NStr::StringToInt8"),
        },
        "x",
    );
    let error = NativeError::exception(&other);
    assert_eq!(error.exit, 255);
    assert_eq!(
        error.message,
        [b"Error: ".as_slice(), &other.what(), b"\n"].concat()
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:216-229
// `CATCH_ALL`'s clause of a `CBlastException`: the options' code exits 1, a message that names
// a failed allocation exits 4 with the report of running out of memory, any other exits 3.
#[test]
fn catch_all_reports_a_blast_exception_by_its_code_and_message() {
    use crate::ncbi_exception::{NcbiException, ThrowSite};
    let exception = |kind: &'static str, message: &str| {
        NativeError::exception(&NcbiException::new(
            ThrowSite {
                file: "src/algo/blast/api/blast_options_cxx.cpp",
                line: 1,
                kind,
                function: None,
            },
            message,
        ))
    };
    let options = exception("CBlastException::eInvalidOptions", "Out of memory");
    assert_eq!(
        (options.exit, options.message),
        (1, b"LOSAT options error: Out of memory\n".to_vec())
    );
    for message in ["Out of memory", "x: Failed to allocate 8 bytes"] {
        let error = exception("CBlastException::eCoreBlastError", message);
        assert_eq!(error.exit, 4, "{message}");
        assert_eq!(
            error.message,
            format!("BLAST ran out of memory: {message}\n").into_bytes()
        );
    }
    let engine = exception(
        "CRemoteBlastException::eServiceNotAvailable",
        "out of memory",
    );
    assert_eq!(
        (engine.exit, engine.message),
        (3, b"LOSAT engine error: out of memory\n".to_vec())
    );
}

// Without `main`'s `post_errors_in_run` (a library caller of the command line entries such as
// `api::run_blastn`), the run writes no error text of its own: the text stays in the error.
// No unit test calls `post_errors_in_run`.
#[test]
fn a_run_outside_main_posts_no_error_text() {
    let text = "LOSAT query error: Could not construct seq-id from 'gi|abc'\n";
    let error: anyhow::Error = NativeError {
        exit: 1,
        message: text.to_string().into(),
    }
    .into();
    post_native_error(&error);
    assert!(!posted(text.as_bytes()));
}
