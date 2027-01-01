//! The library's deltablast (`Program::Deltablast`) against the `losat` binary of the same build:
//! reports, diagnostics, errors, HSP records, statistics, PSSM files, batches, sessions. The files
//! are those of `tests/db_search/delta`. NCBI's own bytes of the program, through the library, are
//! `tests/db_search_fixtures.py check --library`.

use std::path::Path;

use losat::api::{run_batches, run_collect, Program};

use crate::library_api::{check_columns, check_statistics, rows, take_files, COLUMNS};
use crate::library_rps::{
    check_batches, check_session_without, check_side_files, run_batches_child, tests, Case,
    BATCHES_CHILD, FORMATS,
};
use crate::support::{argument, scratch};

/// The search `deltablast <argv>`. `argv` starts with `-query` and `-db` or `-subject`; the files
/// that these and `-rpsdb` name are in `tests/db_search/delta` unless their path is absolute. The
/// words live to the end of the process, as the argv of a command line does.
fn case(argv: &str) -> Case<'static> {
    let mut words = Vec::new();
    for word in argv.split_whitespace() {
        let path = Path::new(&tests("db_search/delta")).join(word);
        words.push(match words.last() {
            Some(&("-query" | "-db" | "-subject" | "-rpsdb")) => &*argument(&path).leak(),
            _ => &*word.to_string().leak(),
        });
    }
    let [query_option, query, against, db, options @ ..] = &*words.leak() else {
        panic!("{argv}: no query or database");
    };
    assert_eq!(*query_option, "-query", "{argv}");
    Case {
        program: Program::Deltablast,
        query,
        against,
        db: db.to_string(),
        options,
    }
}

/// Searches of every format: one round, to convergence, three rounds; a database and `-subject`
/// sets of one, three and twelve records; with and without the domain sections; no domain, no
/// hit; domain databases without `.freq`, with a UTF8String title, and behind an alias file.
const FORMAT_CASES: &[&str] = &[
    "-query q_serpin.faa -db dbs -rpsdb deltatest -num_iterations 1",
    "-query q_three.faa -db dbs -rpsdb deltatest -show_domain_hits",
    "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 0",
    "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 3 -show_domain_hits",
    "-query q_serpin.faa -subject subj_nohit.faa -rpsdb deltatest",
    "-query q_three.faa -subject subj_win12.faa -rpsdb deltatest",
    "-query q_three.faa -subject subj_mix.faa -rpsdb deltatest -num_iterations 0",
    "-query q_serpin.faa -subject subj_win12.faa -rpsdb deltatest -num_iterations 3",
    "-query q_rnd.faa -db dbs -rpsdb deltatest -show_domain_hits",
    "-query q_none.faa -db dbs -rpsdb deltatest -show_domain_hits",
    "-query q_serpin.faa -db dbs -rpsdb deltatest_nocbs -comp_based_stats 0 -show_domain_hits",
    "-query q_serpin.faa -db dbs -rpsdb deltatest_utf8 -show_domain_hits",
    "-query q_oid2.faa -db dbs -rpsdb dt_f2 -domain_inclusion_ethresh 1e-15 -show_domain_hits",
];

/// Each format alone and all that run in one call, 11 and 18 among them: bytes, diagnostics and
/// errors.
#[test]
fn every_format_is_the_command_lines() {
    for argv in FORMAT_CASES {
        let case = case(argv);
        assert!(case.cli("0", &[]).status.success(), "{argv}");
        case.check_formats(FORMATS);
    }
}

/// Calls of a few formats, which share a search (0, 6, 7) or do not (11 and 18), with the domain
/// sections: each report is that of its own run, and the records are those of a call of one table.
#[test]
fn the_formats_of_a_call_do_not_change_each_other() {
    for argv in [
        "-query q_three.faa -db dbs -rpsdb deltatest -show_domain_hits",
        "-query q_three.faa -db dbs -rpsdb deltatest -show_domain_hits -num_iterations 2",
    ] {
        let case = case(argv);
        let alone = case.records(&[COLUMNS]);
        for formats in [
            &["0", "6", "7"][..],
            &["7", "0", "6"],
            &["11", "18"],
            &["18", "11"],
            &["11", "0", "18", "6"],
        ] {
            assert_eq!(case.records(formats), alone, "{argv} {formats:?}");
        }
    }
}

/// Searches, and whether they have records.
const RECORD_CASES: &[(&str, bool)] = &[
    ("-query q_serpin.faa -db dbs -rpsdb deltatest", true),
    (
        "-query q_batch2.faa -db dbs -rpsdb deltatest -show_domain_hits",
        true,
    ),
    (
        "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 0 -show_domain_hits",
        true,
    ),
    (
        "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 3",
        true,
    ),
    (
        "-query q_serpin.faa -db dbs -rpsdb deltatest -query_loc 10-200 -show_domain_hits",
        true,
    ),
    (
        "-query q_lc.faa -db dbs -rpsdb deltatest -lcase_masking",
        true,
    ),
    (
        "-query q_three.faa -db dbs -rpsdb deltatest -parse_deflines -show_domain_hits",
        true,
    ),
    (
        "-query q_none.faa -db dbs -rpsdb deltatest -show_domain_hits",
        false,
    ),
    (
        "-query q_serpin.faa -subject subj_nohit.faa -rpsdb deltatest",
        true,
    ),
    (
        "-query q_serpin.faa -subject subj_nohit.faa -rpsdb deltatest -evalue 1e-100",
        false,
    ),
    (
        "-query q_three.faa -subject subj_win12.faa -rpsdb deltatest",
        true,
    ),
    (
        "-query q_three.faa -subject subj_mix.faa -rpsdb deltatest -num_iterations 0",
        true,
    ),
    (
        "-query q_serpin.faa -subject subj_serpin.faa -rpsdb deltatest -num_iterations 3",
        true,
    ),
];

/// The first words of the title lines of the FASTA file `path`.
fn ids(path: &str) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap();
    let titles = text.lines().filter_map(|line| line.strip_prefix('>'));
    titles
        .map(|title| title.split(' ').next().unwrap().to_string())
        .collect()
}

/// The records are the rows of the rounds, with their query, round and `-subject` record, and none
/// of a domain section. The report has the rows of a round for all queries of a batch before the
/// next round's; the records have those of a query together.
#[test]
fn the_records_are_the_rows_of_the_rounds() {
    for &(argv, found) in RECORD_CASES {
        let case = case(argv);
        let hsps = case.records(&[COLUMNS]);
        assert_eq!(!hsps.is_empty(), found, "{argv}");

        // The same search without its domain sections.
        let mut options = case.options.to_vec();
        options.retain(|option| *option != "-show_domain_hits");
        let plain = Case {
            db: case.db.clone(),
            options: &options,
            ..case
        };
        let report = plain.cli(COLUMNS, &[]).stdout;
        let queries = ids(&case.query_path());
        let query_of = |row: &[u8]| {
            let id = row.split(|&byte| byte == b'\t').nth(18).unwrap();
            let query = queries.iter().position(|query| query.as_bytes() == id);
            query.unwrap_or_else(|| panic!("{argv}: {}", String::from_utf8_lossy(row)))
        };
        let mut lines: Vec<&[u8]> = rows(&report).into_iter().map(|row| &report[row]).collect();
        lines.sort_by_key(|row| query_of(row));
        assert_eq!(hsps.len(), lines.len(), "{argv}");
        for (at, (hsp, row)) in hsps.iter().zip(&lines).enumerate() {
            check_columns(argv, hsp, row);
            assert_eq!((hsp.index, hsp.q_idx), (at, query_of(row)), "{argv}");
            if case.against == "-subject" {
                let subject = &ids(&case.db)[hsp.s_idx];
                assert_eq!(hsp.subject_id, *subject, "{argv}: record {at}");
            }
        }
        assert!(
            hsps.windows(2)
                .all(|pair| (pair[0].q_idx, pair[0].round) <= (pair[1].q_idx, pair[1].round)),
            "{argv}"
        );
        let later = hsps.iter().any(|hsp| hsp.round > 1);
        assert_eq!(later, argv.contains("-num_iterations"), "{argv}");
        if argv.contains("-show_domain_hits") && found {
            let shown = rows(&case.cli(COLUMNS, &[]).stdout).len();
            assert!(shown > hsps.len(), "{argv}: no row of a domain section");
        }
    }
}

/// The statistics of each query and round are those of outfmt 5.
#[test]
fn the_statistics_are_those_of_the_xml_report() {
    for argv in [
        "-query q_three.faa -db dbs -rpsdb deltatest",
        "-query q_batch2.faa -db dbs -rpsdb deltatest -searchsp 1000000",
        "-query q_serpin.faa -db dbs -rpsdb deltatest -num_iterations 3",
        "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 3",
    ] {
        let case = case(argv);
        let (records, search) = case.read();
        let query = case.query_path();
        let inputs = case.inputs(&records, &query);
        let mut outcome = run_collect(&search, inputs, &["5"]).unwrap();
        assert_eq!(outcome.query_stats.len(), records.query.len(), "{argv}");
        let rounds = outcome.rounds.iter().flat_map(|query| &query.stats);
        let rounds: Vec<_> = rounds.cloned().collect();
        if argv.contains("-num_iterations") {
            assert!(rounds.len() > records.query.len(), "{argv}: one round");
        } else {
            assert_eq!(rounds, outcome.query_stats, "{argv}");
        }
        outcome.query_stats = rounds;
        let xml = String::from_utf8(case.cli("5", &[]).stdout).unwrap();
        let searched: Vec<usize> = (0..outcome.query_stats.len()).collect();
        check_statistics(argv, &outcome, &xml, &searched);
    }
}

/// Searches that fail, and words of the error: `-rpsdb` that is not there, its default name, one of
/// several volumes, one without `.freq`; a query without letters beside another one; `-db` that is not there.
#[test]
fn the_errors_are_the_command_lines() {
    for (argv, words) in [
        ("-query q_serpin.faa -db dbs -rpsdb nosuch", "nosuch"),
        ("-query q_serpin.faa -db dbs", "cdd_delta"),
        (
            "-query q_serpin.faa -subject subj_win12.faa -rpsdb nosuch",
            "nosuch",
        ),
        (
            "-query q_serpin.faa -db dbs -rpsdb delta2",
            "several volumes",
        ),
        (
            "-query q_serpin.faa -db dbs -rpsdb deltatest_nocbs",
            "no frequency ratios",
        ),
        (
            "-query q_x2.faa -db dbs -rpsdb deltatest",
            "no Karlin-Altschul parameters",
        ),
        ("-query q_serpin.faa -db nosuch -rpsdb deltatest", "nosuch"),
    ] {
        for outfmt in ["0", "6", "11"] {
            let error = case(argv).check_failure(outfmt);
            assert!(error.to_string().contains(words), "{argv}: {error}");
        }
    }
}

/// The files that the command line, a call of three formats, `run_batches` and, with `-db`, a
/// session's call of `argv` write for `-out_pssm` and `-out_ascii_pssm`, which are the same.
fn check_pssm_files(argv: &str) -> Vec<(String, Vec<u8>)> {
    let directory = scratch("library_delta_pssm");
    let out = argument(&directory.join("p"));
    let case = case(&format!(
        "{argv} -out_pssm {out}.asn -out_ascii_pssm {out}.txt"
    ));
    let cli = case.cli("6", &[]);
    assert!(cli.status.success(), "{argv}");
    let files = take_files(&directory);

    let (records, search) = case.read();
    let query = case.query_path();
    let inputs = case.inputs(&records, &query);
    let called = run_collect(&search, inputs, &["0", "6", "7"]).unwrap();
    assert!(called.reports[1].bytes == cli.stdout, "{argv}");
    assert!(take_files(&directory) == files, "{argv}: run_collect");
    for batch in run_batches(&search, inputs).unwrap() {
        batch.unwrap();
    }
    assert!(take_files(&directory) == files, "{argv}: run_batches");
    if case.against == "-db" {
        let mut session = case.session();
        let queries = records.queries().named(&query);
        session.run_collect(queries, &["6"]).unwrap();
        assert!(take_files(&directory) == files, "{argv}: a session");
    }
    files
}

/// The PSSM files of each round, of the domain hits (one round) and after the last round.
#[test]
fn the_pssm_files_are_the_command_lines() {
    let two = "-query q_two.faa -db dbs -rpsdb deltatest";
    let set = "-query q_serpin.faa -subject subj_win12.faa -rpsdb deltatest";
    for (search, options, numbers) in [
        (two, "", &[""][..]),
        (two, "-save_each_pssm", &[".1"]),
        (two, "-save_pssm_after_last_round", &[""]),
        (
            two,
            "-save_pssm_after_last_round -save_each_pssm",
            &[".1", ".2"],
        ),
        (two, "-num_iterations 3", &[""]),
        (
            two,
            "-num_iterations 3 -save_pssm_after_last_round -save_each_pssm",
            &[".1", ".2", ".3", ".4", ".5", ".6"],
        ),
        (set, "-num_iterations 2 -save_each_pssm", &[".1", ".2"]),
    ] {
        let files = check_pssm_files(&format!("{search} {options}"));
        let names: Vec<&str> = files.iter().map(|file| &*file.0).collect();
        let of = |kind: &str| -> Vec<String> {
            let numbers = numbers.iter();
            numbers.map(|number| format!("p.{kind}{number}")).collect()
        };
        assert_eq!(names, [of("asn"), of("txt")].concat(), "{search} {options}");
    }
}

/// `run_to_file`: outfmt 13 and 14 write their side files as the command line does.
#[test]
fn the_side_files_are_the_command_lines() {
    let directory = scratch("library_delta_side");
    for argv in [
        "-query q_two.faa -db dbs -rpsdb deltatest -show_domain_hits",
        "-query q_two.faa -subject subj_win12.faa -rpsdb deltatest -num_iterations 2",
    ] {
        check_side_files(&case(argv), &directory.join("out"));
    }
}

/// Batches of one query each (`BATCH_SIZE=1`) against the whole search and the command line under
/// the same variable, in a child process, whose environment it is.
#[test]
fn the_batches_are_the_whole_search() {
    run_batches_child("library_delta::the_batches_child");
}

/// The run of the test above; without [`BATCHES_CHILD`] it does nothing.
#[test]
fn the_batches_child() {
    if std::env::var_os(BATCHES_CHILD).is_none() {
        return;
    }
    let directory = scratch("library_delta_batches");
    let joined = |name: &str, parts: [&str; 2]| {
        let parts = parts.map(|part| std::fs::read(tests(&format!("db_search/{part}"))).unwrap());
        let path = directory.join(name);
        std::fs::write(&path, parts.concat()).unwrap();
        argument(&path)
    };
    for argv in [
        "-query q_three.faa -db dbs -rpsdb deltatest -show_domain_hits",
        "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 0",
        "-query q_three.faa -db dbs -rpsdb deltatest -num_iterations 3 -show_domain_hits",
        "-query q_three.faa -subject subj_win12.faa -rpsdb deltatest",
    ] {
        let case = case(argv);
        case.check_formats(&["6", "0", "11"]);
        check_batches(&case);
    }

    // Messages that the command line posts once a run: of the mode that `-comp_based_stats` is
    // reset to, and of a UTF8String title, which the first query's batch reads in one of the two
    // databases and the second query's in the other.
    let two = "-query q_two.faa -db dbs -rpsdb deltatest -comp_based_stats";
    let reset = "is not supported with PSSMs, resetting";
    let mut once = Vec::from(["2", "3"].map(|mode| (case(&format!("{two} {mode}")), reset)));
    for (name, parts) in [
        ("q1s.faa", ["t5/hd_q1.faa", "delta/q_serpin.faa"]),
        ("sq1.faa", ["delta/q_serpin.faa", "t5/hd_q1.faa"]),
    ] {
        let mut utf8 = case(&format!(
            "-query {} -db dbs -rpsdb deltatest_utf8 -show_domain_hits -evalue 1e-5 \
             -max_target_seqs 1",
            joined(name, parts)
        ));
        utf8.db = format!(
            "{} {}",
            tests("db_search/t5/pdo_none"),
            tests("db_search/t5/pds")
        );
        once.push((utf8, "UTF8String"));
    }
    for (case, words) in &once {
        let posted = String::from_utf8(case.cli("6", &[]).stderr).unwrap();
        let count = posted.matches(words).count();
        assert_eq!(count, 1, "{}: {posted}", case.context());
        case.check_formats(&["6"]);
        check_batches(case);
    }

    // The second query's batch writes the file again, with what the first one's left for it.
    let query = joined("serpin_dd.faa", ["delta/q_serpin.faa", "delta/q_dd.faa"]);
    check_pssm_files(&format!("-query {query} -db dbs -rpsdb deltatest"));
}

/// A directory with the files of `deltatest` and an alias file `domains` of it.
fn domain_files(label: &str) -> crate::support::TempPath {
    let directory = scratch(label);
    for entry in std::fs::read_dir(tests("db_search/delta")).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().into_string().unwrap();
        if name.starts_with("deltatest.") {
            std::fs::copy(entry.path(), directory.join(name)).unwrap();
        }
    }
    std::fs::write(directory.join("domains.pal"), ALIAS).unwrap();
    directory
}

/// The alias file `domains`.
const ALIAS: &str = "TITLE domains\nDBLIST deltatest\n";

/// `-logfile` that names a file of `-rpsdb` is refused, and the file stays as it is.
#[test]
fn a_logfile_that_is_a_file_of_the_domain_database_is_refused() {
    let directory = domain_files("library_delta_log");
    let (domains, index) = (directory.join("deltatest"), directory.join("deltatest.pin"));
    let bytes = std::fs::read(&index).unwrap();
    let case = case(&format!(
        "-query q_serpin.faa -db dbs -rpsdb {} -logfile {}",
        argument(&domains),
        argument(&index)
    ));
    let error = case.check_failure("6").to_string();
    assert!(error.contains("deltatest.pin"), "{error}");
    assert!(std::fs::read(&index).unwrap() == bytes);
}

/// The letters A and L change places in the rows of the profile file `path` (`.freq` and
/// `.wcounts`: six numbers for three profiles, then rows of 28).
fn exchange_letters(path: &Path) {
    let mut bytes = std::fs::read(path).unwrap();
    for row in bytes[6 * 4..].chunks_exact_mut(28 * 4) {
        for at in 0..4 {
            row.swap(4 + at, 11 * 4 + at);
        }
    }
    std::fs::write(path, bytes).unwrap();
}

/// The calls of a session are one-shot calls, also after a file of the domain database changed
/// between two of them, and while one is away. A domain database that is not there fails in the
/// first call, not in `open_session`.
#[test]
fn the_calls_of_a_session_see_the_domain_database_as_it_is() {
    let directory = domain_files("library_delta_session");
    let domains = argument(&directory.join("domains"));
    for options in ["-show_domain_hits", "-num_iterations 2"] {
        let case = case(&format!(
            "-query q_three.faa -db dbs -rpsdb {domains} {options}"
        ));
        let mut session = case.session();
        for formats in [&["0", COLUMNS, "5", "11"][..], &["6"], &["18", "11"]] {
            case.check_session(&mut session, formats);
        }
        case.check_session_batches(&mut session);
    }

    let case = case(&format!(
        "-query q_serpin.faa -db dbs -rpsdb {domains} -show_domain_hits"
    ));
    let mut session = case.session();
    let mut before = None;
    let changes: [(&str, &dyn Fn(&Path)); 5] = [
        ("deltatest.freq", &|_| {}),
        ("deltatest.freq", &exchange_letters),
        ("deltatest.wcounts", &exchange_letters),
        ("domains.pal", &|path| {
            let other = tests("db_search/delta/deltatest_utf8");
            std::fs::write(path, format!("TITLE domains\nDBLIST {other}\n")).unwrap();
        }),
        ("domains.pal", &|path| std::fs::write(path, ALIAS).unwrap()),
    ];
    for (at, (file, change)) in changes.iter().enumerate() {
        change(&directory.join(file));
        let cli = case.cli("0", &[]);
        let now = Some((cli.stdout, cli.stderr));
        assert!(now != before, "change {at} of {file} does not show");
        before = now;
        for _ in 0..2 {
            case.check_session(&mut session, &["0", "6"]);
        }
        case.records(&["0", "6"]);
    }
    for file in ["domains.pal", "deltatest.freq", "deltatest.wcounts"] {
        check_session_without(&case, &directory.join(file));
    }

    std::fs::remove_file(directory.join("domains.pal")).unwrap();
    let mut session = case.session();
    let expected = case.check_failure("6");
    for _ in 0..2 {
        let (records, _) = case.read();
        let failed = session.run_collect_written(records.queries(), &["6"]);
        assert_eq!(failed.err().unwrap().error, expected);
    }
}

/// Calls at the same time, with several threads and after one that failed give what one gives
/// alone with one thread.
#[test]
fn the_calls_share_nothing() {
    let call = |argv: &str| {
        let case = case(argv);
        let (records, search) = case.read();
        run_collect(&search, case.inputs(&records, ""), &["0", "6", "11"]).unwrap()
    };
    let searches = [
        "-query q_three.faa -db dbs -rpsdb deltatest -show_domain_hits",
        "-query q_serpin.faa -db dbs -rpsdb deltatest_utf8 -num_iterations 3",
        "-query q_three.faa -subject subj_win12.faa -rpsdb deltatest",
    ];
    let alone = searches.map(call);
    case("-query q_serpin.faa -db dbs -rpsdb nosuch").check_failure("6");
    std::thread::scope(|scope| {
        for (argv, expected) in searches.iter().zip(&alone) {
            scope.spawn(move || {
                for threads in ["1", "4", "4"] {
                    let outcome = call(&format!("{argv} -num_threads {threads}"));
                    assert!(outcome == *expected, "{argv}: {threads} threads");
                }
            });
        }
    });
}
