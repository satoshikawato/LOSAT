//! Every program's `run_local` refuses `-db` with one text (`RUN_LOCAL_DB_REFUSAL`) before it
//! writes anything: `run_local` searches the caller's subject records, and a `-db` search runs
//! through the program's `run_local_database`. And a database's titles that NCBI's reads post for
//! are read by each format of a call as alone, in every program.
//!
//! The first test has no NCBI counterpart: the caller contract of LOSAT's entries.

use crate::api::local_blast::{
    run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn, run_local_tblastx,
    OutputSink, ReportOutputs,
};
use crate::api::QueryEnd;
use crate::cli::{try_parse_from, Cli, Commands};

#[test]
fn every_program_refuses_db_in_run_local_with_one_text() {
    for program in ["blastn", "blastp", "blastx", "tblastn", "tblastx"] {
        for outfmt in ["6", "11"] {
            let label = format!("{program} outfmt {outfmt}");
            let cli: Cli = try_parse_from(["losat", program, "-query", "q", "-db", "nt"])
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
            let result = {
                let mut outputs =
                    ReportOutputs::single(outfmt, OutputSink::Writer(&mut sink), &mut diagnostics);
                let end = QueryEnd::Input;
                match cli.command {
                    Commands::Blastn(args) => run_local_blastn(args, &[], &end, &[], &mut outputs),
                    Commands::Blastp(args) => {
                        run_local_blastp(args, &[], &end, &[], "", "", &mut outputs)
                    }
                    Commands::Blastx(args) => run_local_blastx(args, &[], &end, &[], &mut outputs),
                    Commands::Tblastn(args) => {
                        run_local_tblastn(args, &[], &end, &[], &mut outputs)
                    }
                    Commands::Tblastx(args) => {
                        run_local_tblastx(args, &[], &end, &[], &mut outputs)
                    }
                    _ => unreachable!("a search program"),
                }
            };
            assert_eq!(
                format!("{:#}", result.expect_err(&label)),
                "-db (a database search) is run by run_local_database, not run_local",
                "{label}"
            );
            assert!(sink.is_empty() && diagnostics.is_empty(), "{label}");
        }
    }
}

/// What [`database_call`] returns: the call's result, each format's bytes, the error of each
/// format that failed alone and the call's posts.
pub(super) type DatabaseCall = (
    Result<(), String>,
    Vec<Vec<u8>>,
    Vec<Option<String>>,
    Vec<u8>,
);

/// A library call of the database search of the command line `argv` (paths under `tests/` are
/// the crate's) that writes the formats `formats` (outfmt, whether it fails alone:
/// `FormatRefusal::FailsAlone`, else `FailsCall`), each to its own writer.
fn database_call(argv: &[&str], formats: &[(&str, bool)]) -> DatabaseCall {
    use crate::api::local_blast::{
        run_local_database_blastn, run_local_database_blastp, run_local_database_blastx,
        run_local_database_tblastn, run_local_database_tblastx, FormatOutput, FormatRefusal,
    };
    use crate::blastinput::ncbi_environment::ApplicationSettings;
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let argv: Vec<String> = argv
        .iter()
        .map(|word| match word.starts_with("tests/") {
            true => manifest.join(word).display().to_string(),
            false => (*word).to_owned(),
        })
        .collect();
    let query = match argv.iter().position(|word| word == "-query") {
        Some(at) => std::fs::read(&argv[at + 1]).expect("-query"),
        None => Vec::new(),
    };
    let command = try_parse_from(&argv).expect("argv").command;
    let program = match command {
        Commands::Blastn(_) => crate::api::Program::Blastn,
        Commands::Blastp(_) => crate::api::Program::Blastp,
        Commands::Blastx(_) => crate::api::Program::Blastx,
        Commands::Tblastn(_) => crate::api::Program::Tblastn,
        Commands::Tblastx(_) => crate::api::Program::Tblastx,
        _ => unreachable!("a search program"),
    };
    let records = crate::api::input::read_search_inputs(program, &command, None, true, &query, &[])
        .expect("records");
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics: Vec<u8> = Vec::new();
    let mut outputs = ReportOutputs {
        other_outfmts: &[],
        html_posts: None,
        formats: formats
            .iter()
            .zip(sinks.iter_mut())
            .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: if fails_alone {
                    FormatRefusal::FailsAlone
                } else {
                    FormatRefusal::FailsCall
                },
                sink: OutputSink::Writer(sink),
            })
            .collect(),
        diagnostics: &mut diagnostics,
        later_warnings: None,
        hits: None,
        observer: None,
    };
    let (query, end) = (&records.query, &records.query_end);
    let settings = ApplicationSettings::default();
    let result = match command {
        Commands::Blastn(args) => {
            run_local_database_blastn(args, query, end, settings, &mut outputs)
        }
        Commands::Blastp(args) => {
            run_local_database_blastp(args, query, end, settings, &mut outputs)
        }
        Commands::Blastx(args) => {
            run_local_database_blastx(args, query, end, settings, &mut outputs)
        }
        Commands::Tblastn(args) => {
            run_local_database_tblastn(args, query, end, settings, &mut outputs)
        }
        Commands::Tblastx(args) => {
            run_local_database_tblastx(args, query, end, settings, &mut outputs)
        }
        _ => unreachable!("a search program"),
    };
    let refused: Vec<Option<String>> = outputs
        .formats
        .iter_mut()
        .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
        .collect();
    drop(outputs);
    (
        result.map_err(|error| error.to_string()),
        sinks,
        refused,
        diagnostics,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A call of several formats over a database whose reported sequence has a stored title with a
// byte outside ' '..'~' (`tests/db_search/tchar/tc_p` and `tc_n`: no parsed Seq-ids, the title
// `a1 alpha#one` stored with 0xE9) reads the titles as each of its formats alone
// (`TitleReads::of_outfmts`): the table (outfmt 6), whose batches' prefetch loads the subjects,
// and the Seq-aligns (outfmt 8), which only the Seq-aligns read, each write that sequence alone
// (with NCBI's posts 803.7, LOSAT's model at `check_reported_title`), and so they do in one call,
// in both orders, under `FailsCall` and `FailsAlone`, in every program that reads the titles
// (L2-TITLE of line RG item X7-2h PR 2: until then a call of more than one format read the titles
// as `TitleReads::Reports` and was refused whole). The call's own posts are those of its first
// format alone; outfmt 8 adds no read of its own (`TitleReads::of_posts`).
#[test]
fn formats_of_one_call_read_a_replaced_title_as_alone_in_every_program() {
    for (program, db, query) in [
        ("blastn", "tc_n", "tc_q1.fna"),
        ("blastp", "tc_p", "tc_q1.faa"),
        ("blastx", "tc_p", "tc_q1.fna"),
        ("tblastn", "tc_n", "tc_q1.faa"),
        ("tblastx", "tc_n", "tc_q1.fna"),
    ] {
        let db = format!("tests/db_search/tchar/{db}");
        let query = format!("tests/db_search/tchar/{query}");
        let argv = [
            "losat",
            program,
            "-db",
            db.as_str(),
            "-query",
            query.as_str(),
        ];
        let alone = |outfmt: &str| {
            let (result, mut sinks, _, posts) = database_call(&argv, &[(outfmt, false)]);
            assert_eq!(result, Ok(()), "{program} outfmt {outfmt} alone");
            (sinks.remove(0), posts)
        };
        let (six, six_posts) = alone("6");
        let (eight, eight_posts) = alone("8");
        assert!(
            !six.is_empty() && !eight.is_empty(),
            "{program}: the subject is reported"
        );
        assert!(
            String::from_utf8_lossy(&eight_posts).contains("(803.7)"),
            "{program}: outfmt 8 alone posts NCBI's error: {}",
            String::from_utf8_lossy(&eight_posts)
        );
        for fails_alone in [false, true] {
            let label = format!("{program} FailsAlone {fails_alone}");
            let (result, sinks, refused, posts) =
                database_call(&argv, &[("6", fails_alone), ("8", fails_alone)]);
            assert_eq!(result, Ok(()), "{label}: [6, 8]");
            assert_eq!(refused, vec![None, None], "{label}: [6, 8]");
            assert!(
                sinks[0] == six && sinks[1] == eight,
                "{label}: [6, 8] as alone"
            );
            assert!(
                posts == six_posts,
                "{label}: [6, 8] posts as outfmt 6 alone:\n{}\n{}",
                String::from_utf8_lossy(&posts),
                String::from_utf8_lossy(&six_posts)
            );
            let (result, sinks, refused, _) =
                database_call(&argv, &[("8", fails_alone), ("6", fails_alone)]);
            assert_eq!(result, Ok(()), "{label}: [8, 6]");
            assert_eq!(refused, vec![None, None], "{label}: [8, 6]");
            assert!(
                sinks[0] == eight && sinks[1] == six,
                "{label}: [8, 6] as alone"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A call of several formats over a database with parsed Seq-ids whose reported sequence has a
// stored title with a byte outside ' '..'~' (`tests/db_search/tchar/tc_ps_p` and `tc_ps_n`, the
// title `fam#one` stored with 0xE9), whose prefetch's posts LOSAT does not model
// (`prefetch_title_posts_known`): the table (outfmt 6), whose batches' prefetch loads the
// subjects, refuses the title alone, and the Seq-aligns (outfmt 8), which only the Seq-aligns
// read, write it alone. In one call each format writes or refuses as alone (`TitleNotes::refuse`),
// in both orders: where the table fails alone (`FailsAlone`, every format's or its own) the
// Seq-aligns write their alone bytes and the table holds its alone error; where it fails the call
// (`FailsCall`) the call fails with that error (L2-TITLE Left 3 of line RG item X7-2h PR 2, lead
// ruling of ad-RG-XT-81, Owner-delegated: until then the call refused the title for every
// format, at the reading of the format that reads the most).
#[test]
fn formats_of_one_call_refuse_a_parsed_title_as_alone_in_every_program() {
    for (program, db, query) in [
        ("blastn", "tc_ps_n", "tc_q1.fna"),
        ("blastp", "tc_ps_p", "tc_q1.faa"),
        ("blastx", "tc_ps_p", "tc_q1.fna"),
        ("tblastn", "tc_ps_n", "tc_q1.faa"),
        ("tblastx", "tc_ps_n", "tc_q1.fna"),
    ] {
        let db = format!("tests/db_search/tchar/{db}");
        let query = format!("tests/db_search/tchar/{query}");
        let argv = [
            "losat",
            program,
            "-db",
            db.as_str(),
            "-query",
            query.as_str(),
        ];
        let call = |formats: &[(&str, bool)]| database_call(&argv, formats);
        let (_, eight, ..) = call(&[("8", false)]);
        assert!(!eight[0].is_empty(), "{program}: outfmt 8 alone writes");
        let refusal = call(&[("6", false)]).0.expect_err("outfmt 6 alone refuses");
        assert!(
            refusal.contains("stored title with a byte outside"),
            "{program}: outfmt 6 alone: {refusal}"
        );
        for formats in [[("8", false), ("6", true)], [("6", true), ("8", false)]] {
            super::blastp::assert_call_formats_as_alone(call, &formats);
            let label = format!("{program} {formats:?}, every format FailsAlone");
            let (result, sinks, refused, _) = call(&formats.map(|(outfmt, _)| (outfmt, true)));
            assert_eq!(result, Ok(()), "{label}");
            for ((&(outfmt, refuses), sink), refused) in formats.iter().zip(&sinks).zip(&refused) {
                match refuses {
                    true => assert_eq!(refused.as_ref(), Some(&refusal), "{label}: {outfmt}"),
                    false => {
                        assert_eq!(refused, &None, "{label}: {outfmt}");
                        assert!(sink == &eight[0], "{label}: outfmt 8 as alone");
                    }
                }
            }
        }
    }
}
