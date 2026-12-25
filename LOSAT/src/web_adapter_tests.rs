use crate::report::archive::strategy::StrategyTarget;
use crate::report::run_files::{Opening, RunFileOption, RunFiles};
use std::io::{self, Write};
use std::sync::Arc;

// The receivers of `report::run_files`' tests (`WritesDirectory`, `pssm_file`).
#[cfg(test)]
#[path = "../tests/run_files_support/mod.rs"]
mod run_files_support;
use run_files_support::{pssm_file, WritesDirectory};

/// `RunFiles::strategy_target` reads `-logfile` and the strategy name against the run's real files
/// (line WQA D19 round R1, line RG item F1w-r2): when `out` does not exist, `-logfile out/x.asn`
/// stays on stderr (`Unopened`) and `-export_search_strategy out/x.asn` is NCBI's error, as the
/// command line opens neither; when `out` exists in the run's files, `-logfile out/x.asn` opens that
/// file and the strategy file is that file too, one file of the run as on the command line (line
/// WQA D37: the run's table, `RunFiles::open_file`), not LOSAT Web's refusal. The files that the
/// search reads come from the argv through `web_adapter::open_strategy_file`, the producer of the
/// adapter's list (no second copy of the rule): on dev that list held the file of `-logfile`, so
/// the shared name was refused.
#[test]
fn strategy_target_reads_logfile_against_runs_files() {
    struct WithRegistered(Vec<Vec<u8>>);
    impl crate::report::run_files::FileReceiver for WithRegistered {
        fn receive(&self, _name: &[u8], _bytes: &[u8]) -> std::io::Result<()> {
            Ok(())
        }
        fn registered_files(&self) -> &[Vec<u8>] {
            &self.0
        }
    }
    let log = |files: &RunFiles| files.log_target(Some(std::ffi::OsStr::new("out/x.asn")));
    // The strategy file `name` of a tblastx run with `-logfile out/x.asn`, made through the
    // adapter's producer of the files that the search reads.
    let strategy = |files: &RunFiles, name: &str| {
        let argv = [
            "losat",
            "tblastx",
            "-query",
            "q.fa",
            "-subject",
            "s.fa",
            "-logfile",
            "out/x.asn",
            "-export_search_strategy",
            name,
        ];
        let cli = crate::web_adapter::try_parse_cli(argv, None).unwrap();
        crate::web_adapter::open_strategy_file(&cli.command, files)
            .map(|file| file.expect("the option is given"))
    };
    let without_out = RunFiles::receiver(Arc::new(WithRegistered(Vec::new())));
    assert!(matches!(
        log(&without_out),
        Ok(crate::blastinput::ncbi_environment::DiagTarget::Stderr)
    ));
    let error = strategy(&without_out, "out/x.asn").unwrap_err();
    let native = error.downcast_ref::<crate::cli::NativeError>().unwrap();
    assert_eq!(native.exit, 1);
    assert_eq!(
        native.message,
        b"Command line argument error: Argument \"export_search_strategy\". File is not accessible:  `out/x.asn'\n"
    );

    let with_out = RunFiles::receiver(Arc::new(WithRegistered(vec![b"out/keep".to_vec()])));
    let log_file = log(&with_out).unwrap();
    assert!(matches!(
        log_file,
        crate::blastinput::ncbi_environment::DiagTarget::Stream(_)
    ));
    let shared = strategy(&with_out, "out/x.asn").unwrap();
    assert_eq!(shared.refusal, None);
    assert!(matches!(shared.target, StrategyTarget::Received(_)));
    drop((shared, log_file));
    // Any other file of the run's files is LOSAT Web's refusal, at NCBI's first request; a folder
    // of them is NCBI's error.
    let existing = strategy(&with_out, "out/keep").unwrap();
    assert_eq!(
        existing.refusal.as_deref(),
        Some(
            "-export_search_strategy out/keep (a file of the run's directory: LOSAT Web reads the \
             run's files and writes none of them) is not supported in the browser; give a file \
             name of the run's own"
        )
    );
    assert!(matches!(existing.target, StrategyTarget::None));
    let folder = strategy(&with_out, "out");
    assert!(folder
        .unwrap_err()
        .downcast_ref::<crate::cli::NativeError>()
        .is_some());
}

/// `web_adapter::run_makeblastdb` ends its `RunFiles` before returning (line RG item F1w-r3 R2),
/// even when the caller keeps its `RunFiles` bound in a variable rather than passing a temporary.
#[test]
fn run_makeblastdb_ends_its_files_before_returning() {
    let run = |words: &[&str], rf: &RunFiles| {
        let mut out = Vec::new();
        let mut err = Vec::new();
        crate::web_adapter::run_makeblastdb(words, rf, &mut io::empty(), &mut out, &mut err)
    };
    let receiver = WritesDirectory::default();
    let events = receiver.0 .0.clone();
    let run_files = RunFiles::receiver(Arc::new(receiver));
    let status = run(&["-logfile", "/tmp/pr1753-r2-mk.log", "-bogus"], &run_files);
    assert_ne!(status, 0);
    // The `-logfile` stream must already be ended before `run_files` is dropped.
    let recorded = events.lock().unwrap().clone();
    assert_eq!(
        recorded.first().map(String::as_str),
        Some("/tmp/pr1753-r2-mk.log opened")
    );
    assert!(
        recorded
            .iter()
            .any(|e| e.starts_with("/tmp/pr1753-r2-mk.log @")),
        "expected log writes: {recorded:?}"
    );
    assert_eq!(
        recorded.last().map(String::as_str),
        Some("/tmp/pr1753-r2-mk.log end")
    );
    assert!(!std::path::Path::new("/tmp/pr1753-r2-mk.log").exists());
    drop(run_files);

    // An early refusal from `open_logged` also ends `run_files` before returning.
    let refused_files = RunFiles::receiver(Arc::new(WritesDirectory::default()));
    assert_eq!(run(&["-logfile", "/dev/ptmx"], &refused_files), 1);
    let mut late = refused_files
        .open_file(
            &pssm_file(&refused_files, "late"),
            Opening::Create,
            RunFileOption::OutPssm,
        )
        .unwrap();
    let error = late.write_all(b"x").unwrap_err();
    assert_eq!(
        error.to_string(),
        "LOSAT's internal error: late was written after the run's files ended"
    );
}
