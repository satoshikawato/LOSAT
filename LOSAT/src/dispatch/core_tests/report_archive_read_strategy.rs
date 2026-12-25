//! The tests of the strategy reader (`report/archive/read/strategy_tests.rs`) that read a strategy
//! file through a program's command line and its import (`dispatch::try_parse_from`,
//! `dispatch::strategy_import::apply`): what the import makes of the strategy for the run. The
//! reader's own tests stay beside it in the shared layer.
//!
//! No NCBI counterpart: test plumbing.

use std::path::Path;

/// The fixture tree `LOSAT/tests/fixtures/<dir>`, named from this crate's manifest directory (the
/// shared layer's strategy tests name it from theirs).
fn fixtures(dir: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(dir)
}

/// F2-Q1 (Owner 2026-11-20 「Q1=C」, PD-LOSAT-NCBI-DEFECTS exception 33): the import keeps the
/// command line's `-num_threads` for the strategy's subjects, which the run searches once with
/// them (`tests/import_search_strategy.rs` checks that the bytes are the `-num_threads 1` ones),
/// also where blastn runs a TBLASTX strategy.
#[test]
fn a_strategys_subjects_keep_the_threads_of_the_command_line() {
    use crate::dispatch::Commands;
    let dir = fixtures("strategy/import/ss");
    for (program, file) in [
        ("blastn", "blastn.sub.ss"),
        ("blastp", "blastp.sub.ss"),
        ("blastx", "blastx.sub.ss"),
        ("tblastn", "tblastn.sub.ss"),
        ("tblastx", "tblastx.sub.ss"),
        ("blastn", "tblastx.sub.ss"),
    ] {
        let path = dir.join(file);
        let argv = [
            "losat",
            program,
            "-import_search_strategy",
            path.to_str().unwrap(),
            "-num_threads",
            "4",
        ];
        let cli = crate::dispatch::try_parse_from(argv)
            .unwrap_or_else(|error| panic!("{program} {file}: {error}"));
        let mut posted = Vec::new();
        let command = crate::dispatch::strategy_import::apply(
            cli.command,
            crate::report::archive::read::import::Source::File,
            &mut posted,
        )
        .unwrap_or_else(|error| panic!("{program} {file}: {error:#}"));
        let threads = match &command {
            Commands::Blastn(args) => args.num_threads,
            Commands::Blastp(args) => args.num_threads,
            Commands::Blastx(args) => usize::try_from(args.num_threads).unwrap(),
            Commands::Tblastn(args) => args.num_threads,
            Commands::Tblastx(args) => args.num_threads,
            _ => panic!("{program} {file}: not a search"),
        };
        assert_eq!(threads, 4, "{program} {file}");
    }
}

/// One import of the strategy `file` by the running program `running` with `options`: the command.
fn imported(running: &str, file: &str, options: &[&str]) -> crate::dispatch::Commands {
    let path = fixtures("strategy/import/ss").join(file);
    let mut argv = vec![
        "losat",
        running,
        "-import_search_strategy",
        path.to_str().unwrap(),
    ];
    argv.extend_from_slice(options);
    let cli = crate::dispatch::try_parse_from(argv)
        .unwrap_or_else(|error| panic!("{running} {file}: {error}"));
    let mut posted = Vec::new();
    crate::dispatch::strategy_import::apply(
        cli.command,
        crate::report::archive::read::import::Source::File,
        &mut posted,
    )
    .unwrap_or_else(|error| panic!("{running} {file}: {error:#}"))
}

/// R2-B1 (review 2 of F2): a strategy of another program runs inside the running application,
/// whose identity the one typed value `ImportRun::app` carries into the run: the engine of the
/// strategy's program reads it (`app()`), not its own program's.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:543-549
#[test]
fn a_cross_program_import_carries_the_running_application() {
    use crate::blastinput::app::Program;
    use crate::dispatch::Commands;
    for (running, file, expected) in [
        ("blastn", "tblastx.db.ss", Program::Blastn),
        ("blastx", "tblastx.db.ss", Program::Blastx),
        ("tblastx", "blastn.db.ss", Program::Tblastx),
        ("tblastx", "blastx.db.ss", Program::Tblastx),
        ("blastn", "blastn.db.ss", Program::Blastn),
        ("tblastx", "tblastx.db.ss", Program::Tblastx),
    ] {
        let (app, own, import) = match imported(running, file, &[]) {
            Commands::Blastn(args) => (args.app(), Program::Blastn, args.import),
            Commands::Blastx(args) => (args.app(), Program::Blastx, args.import),
            Commands::Tblastx(args) => (args.app(), Program::Tblastx, args.import),
            _ => panic!("{running} {file}: not a search"),
        };
        assert_eq!(app, expected, "{running} {file}: the running application");
        assert_eq!(
            import.expect("the import's run state").app,
            expected,
            "{running} {file}"
        );
        assert_eq!(
            (own == expected),
            file.starts_with(running),
            "{running} {file}: whether the engine is the running program's"
        );
    }
}

/// R2-B1: the formatting handler's warnings of the run carry the running application's name, the
/// BLASTN engine's (tblastx running a blastn strategy) as the TBLASTX engine's
/// (`run_impl_tests`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2947-2989
#[test]
fn the_warnings_of_a_cross_program_run_name_the_running_application() {
    use crate::dispatch::Commands;
    let Commands::Blastn(args) = imported(
        "tblastx",
        "blastn.db.ss",
        &[
            "-outfmt",
            "6",
            "-line_length",
            "30",
            "-max_target_seqs",
            "3",
        ],
    ) else {
        panic!("tblastx running a blastn strategy");
    };
    let (_, warnings) = crate::algorithm::blastn::scoring::report_counts_of(&args, &[6]).unwrap();
    assert_eq!(
        String::from_utf8(warnings.shown).unwrap(),
        "Warning: [tblastx] The parameter -line_length is not applicable for output formats > 4 .\n\
         Warning: [tblastx] Examining 5 or more matches is recommended\n"
    );
}

/// R2-B1: BLAST XML and JSON cite the megablast paper by the options' task, the pairwise report
/// by the formatter of the running application (BLASTN's makes it with `-task megablast`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:653-668
#[test]
fn the_xml_reference_follows_the_options_and_the_pairwise_one_the_application() {
    use crate::dispatch::Commands;
    for (running, pairwise) in [("blastn", true), ("tblastx", false)] {
        let Commands::Blastn(args) = imported(running, "blastn.db.ss", &[]) else {
            panic!("{running} running a blastn strategy");
        };
        assert_eq!(args.task, "megablast", "{running}");
        assert!(
            args.structured_megablast_reference(),
            "{running}: XML, JSON"
        );
        assert_eq!(
            args.pairwise_megablast_reference(),
            pairwise,
            "{running}: outfmt 0"
        );
    }
}

/// Line RG-F item F2f: what a strategy makes the run read, which `-logfile` must not name
/// (`log_inputs`, line WQA D23): the strategy reader's names (`import::strategy_reads`, read
/// before the file of `-logfile` is opened) equal those that the import keeps for the run
/// (`ImportRun::reads`, the library API's), and the database's type is that of the strategy's
/// program, not of the running one.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:565-579
#[test]
fn a_strategy_names_what_its_run_reads() {
    use crate::report::archive::read::import::{strategy_reads, StrategyReads};
    use crate::seqdb::SeqType;
    let read = |file: &str, override_subject: bool| {
        let bytes = std::fs::read(fixtures("strategy/import/ss").join(file)).unwrap();
        strategy_reads("blastp", std::io::Cursor::new(bytes), override_subject)
    };
    let reads = |database: Option<&str>, database_type| StrategyReads {
        database: database.map(|name| format!("tests/db_search/{name}")),
        database_type,
        blastn_task: false,
        filtering_db: None,
        window_masker_taxid: None,
        window_masker_db: None,
        mb_index: None,
        template: false,
    };
    assert_eq!(
        read("blastp.db.ss", false),
        Some(reads(Some("arch_sprot"), SeqType::Protein))
    );
    assert_eq!(
        read("tblastx.db.ss", false),
        Some(reads(Some("arch_tbx_snucl"), SeqType::Nucleotide))
    );
    // `-db` or `-subject` of the command line: the strategy's database is not read.
    assert_eq!(
        read("blastp.db.ss", true),
        Some(reads(None, SeqType::Protein))
    );
    let repeat = read("bn_rpt.ss", false).unwrap();
    assert_eq!(
        repeat.filtering_db.as_deref(),
        Some("tests/db_search/rpt_d4")
    );
    assert!(repeat.blastn_task);
    let index = read("blastn.useidx_force.ss", false).unwrap();
    assert_eq!(
        index.mb_index.as_deref(),
        Some("tests/db_search/arch_snucl")
    );
    assert_eq!(
        read("s3a.blastn_WindowMaskerTaxId_0.ss", false)
            .unwrap()
            .window_masker_taxid,
        Some(0)
    );
    // A strategy's subjects (Bioseqs) name no database.
    assert_eq!(read("blastp.sub.ss", false).unwrap().database, None);
    // What does not read as a strategy names nothing.
    assert_eq!(
        strategy_reads(
            "blastp",
            std::io::Cursor::new(b"Blast4-request ::= {}\n"),
            false
        ),
        None
    );
    assert_eq!(
        strategy_reads("blastp", std::io::Cursor::new(b""), false),
        None
    );
    // A program whose command line does not import strategies (`imports_strategies`) reads none.
    let strategy = std::fs::read(fixtures("strategy/import/ss").join("blastp.db.ss")).unwrap();
    assert_eq!(
        strategy_reads("psiblast", std::io::Cursor::new(strategy), false),
        None
    );
    // The import keeps the same names for the run, also where blastx runs a TBLASTX strategy
    // (whose database is nucleotide).
    for (running, file) in [
        ("blastp", "blastp.db.ss"),
        ("blastx", "tblastx.db.ss"),
        ("blastn", "bn_rpt.ss"),
        ("blastn", "blastn.useidx_force.ss"),
    ] {
        let command = imported(running, file, &[]);
        let run = match &command {
            crate::dispatch::Commands::Blastp(args) => args.import.as_ref(),
            crate::dispatch::Commands::Blastn(args) => args.import.as_ref(),
            crate::dispatch::Commands::Tblastx(args) => args.import.as_ref(),
            _ => panic!("{running} {file}"),
        }
        .unwrap();
        assert_eq!(
            Some(run.reads.clone()),
            read(file, false),
            "{running} {file}"
        );
    }
}

/// A run keeps the strategy's subject Bioseqs only where it writes the archive.
#[test]
fn a_strategys_subject_bioseqs_are_kept_for_the_archive_alone() {
    use crate::dispatch::Commands;
    for (options, kept) in [
        (&["-outfmt", "11"][..], Some(2)),
        (&["-outfmt", "11", "-parse_deflines"][..], Some(2)),
        (&["-outfmt", "6"][..], None),
        (&[][..], None),
        (&["-outfmt", "11", "-subject", "other.fa"][..], None),
    ] {
        let Commands::Blastp(args) = imported("blastp", "blastp.sub.ss", options) else {
            panic!("not blastp");
        };
        let run = args.import.expect("the import");
        assert_eq!(
            run.subject_bioseqs.map(|bioseqs| bioseqs.len()),
            kept,
            "{options:?}"
        );
    }
}
