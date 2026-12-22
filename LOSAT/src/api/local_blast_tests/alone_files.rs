//! The run alone of a format of a call of several formats for its error (`api::alone`,
//! `ReportOutputs::alone_stop_errors`) writes to a sink of the kind of the format's (review
//! RV-PORTS0 M6 of line RG-XT X7-2h): outfmt 13 and 14 given to a receiver of their side files
//! (`OutputSink::Files`, as LOSAT Web gives them) fail as their runs alone do.

use std::path::Path;
use std::sync::{Arc, Mutex};

use crate::api::local_blast::{
    run_local_database_blastp, FormatOutput, FormatRefusal, OutputSink, ReportOutputs,
};
use crate::report::blast_xml2::SideFileSink;

/// A receiver of side files that keeps their names.
#[derive(Default)]
struct Received(Mutex<Vec<Vec<u8>>>);

impl crate::report::run_files::FileReceiver for Received {
    fn receive(&self, name: &[u8], _bytes: &[u8]) -> std::io::Result<()> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .push(name.to_vec());
        Ok(())
    }
}

/// A blastp call of `tests/db_search/multidb/ldo_qc.faa` on `lda ldp` (the call of
/// `blastp::a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on`) of the
/// formats `formats` (outfmt, whether it fails alone: `FormatRefusal::FailsAlone`, else
/// `FailsCall`), outfmt 13 and 14 to a receiver of their side files, the others to writers: the
/// call's result and the error of each format that failed alone.
fn call(formats: &[(&str, bool)]) -> (Result<(), String>, Vec<Option<String>>) {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let directory = manifest.join("tests/db_search/multidb");
    let database = ["lda", "ldp"]
        .map(|name| directory.join(name).display().to_string())
        .join(" ");
    let query = directory.join("ldo_qc.faa");
    let query_name = query.display().to_string();
    let argv = [
        "losat",
        "blastp",
        "-query",
        query_name.as_str(),
        "-db",
        database.as_str(),
    ];
    let mut command = crate::cli::try_parse_from(argv).expect("argv").command;
    let crate::api::InputRecords {
        query: records,
        query_end,
        id_scope,
        ..
    } = crate::api::input::read_search_inputs(
        crate::api::Program::Blastp,
        &command,
        None,
        true,
        &std::fs::read(&query).expect("the query file"),
        b"",
    )
    .expect("records");
    crate::api::input::set_id_scope(&mut command, id_scope.as_ref());
    let crate::cli::Commands::Blastp(args) = command else {
        panic!("blastp's arguments")
    };
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics = Vec::new();
    let mut outputs = ReportOutputs {
        other_outfmts: &[],
        html_posts: None,
        formats: formats
            .iter()
            .zip(sinks.iter_mut())
            .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: match fails_alone {
                    true => FormatRefusal::FailsAlone,
                    false => FormatRefusal::FailsCall,
                },
                sink: match outfmt {
                    "13" | "14" => OutputSink::Files(
                        sink,
                        SideFileSink::new("results", Arc::new(Received::default())),
                    ),
                    _ => OutputSink::Writer(sink),
                },
            })
            .collect(),
        diagnostics: &mut diagnostics,
        later_warnings: None,
        hits: None,
        observer: None,
    };
    let result = run_local_database_blastp(
        args,
        &records,
        &query_end,
        crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        &mut outputs,
    );
    let refused = outputs
        .formats
        .iter_mut()
        .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
        .collect();
    drop(outputs);
    (result.map_err(|error| error.to_string()), refused)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:887-899
// The call of `a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on`
// (ldo_qc.faa on `lda ldp`) with outfmt 14 or 13 after outfmt 8, given to a receiver of their side
// files as LOSAT Web gives them: outfmt 8 never prefetches and goes on, and the later format, whose
// batches' prefetch stops at the lookup of `ref|NP_000002.1|` beside lda, which has no accession
// table, fails with the error of its run alone (`DB contains no accession info.`), alone under
// `FailsAlone` and the call's under `FailsCall`. Until then the call searched that format alone
// into a writer without side files, which stopped at NCBI's XInclude error ("Please provide a
// file name"), and the call gave that error (review RV-PORTS0 M6 of line RG-XT X7-2h).
#[test]
fn a_side_files_format_whose_batches_stop_fails_with_its_alone_error() {
    for later in ["14", "13"] {
        let alone = call(&[(later, false)])
            .0
            .expect_err("the format alone stops at its prefetch");
        assert_eq!(
            alone.trim_end(),
            "LOSAT database error: DB contains no accession info.",
            "outfmt {later} alone"
        );
        let (result, refused) = call(&[("8", true), (later, true)]);
        assert_eq!(
            result,
            Ok(()),
            "outfmt {later}: the call where formats fail alone"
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
