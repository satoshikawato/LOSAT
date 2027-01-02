//! The library's searches of a profile database (`Inputs::database` of `Program::Rpsblast` and
//! `Program::Rpstblastn`) against the `losat` binary of the same build: reports, diagnostics,
//! errors, HSP records, statistics, batches, threads. The databases are the `.gz` files of
//! `tests/db_search/rps`, inflated into a directory of each test. NCBI's own bytes of these
//! programs, through the library, are `tests/db_search_fixtures.py check --library`.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

use losat::api::{
    open_session, read_input_records, run, run_batches, run_collect, run_collect_written,
    run_to_file, validate, Error, HspRecord, InputRecords, Inputs, Program, Search, Session,
    TableRow,
};

use crate::library_api::{check_columns, check_statistics, command, failure_rule, rows, COLUMNS};
use crate::support;

/// Every output format number, and tables whose writer counts on the rows.
pub(crate) const FORMATS: &[&str] = &[
    "0",
    "1",
    "2",
    "3",
    "4",
    "5",
    "6",
    "7",
    "8",
    "9",
    "10",
    "11",
    "12",
    "13",
    "14",
    "15",
    "16",
    "17",
    "18",
    "20",
    "6 qseqid sseqid nident mismatch",
    "7 std qseq",
];

/// The command line with the variables of this process but LOSAT's own: the library's calls read
/// them here (`BATCH_SIZE` in `the_batches_child`), so that both see the same environment.
pub(crate) fn losat_as_here() -> Command {
    let mut command = support::losat();
    command.envs(
        std::env::vars_os().filter(|(name, _)| !name.to_string_lossy().starts_with("LOSAT_")),
    );
    command
}

/// Set in the child process of [`run_batches_child`].
pub(crate) const BATCHES_CHILD: &str = "LOSAT_TEST_LIBRARY_RPS_BATCHES";

/// A directory of the inflated files of `tests/db_search/rps`, removed at the end of its test.
pub(crate) struct Databases(PathBuf);

impl Databases {
    /// The files of the databases `names`: the `.gz` files inflated, the aliases as they are.
    pub(crate) fn of(names: &[&str]) -> Self {
        static CALLS: AtomicUsize = AtomicUsize::new(0);
        let directory = std::env::temp_dir().join(format!(
            "losat_library_rps_{}_{}",
            std::process::id(),
            CALLS.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&directory).unwrap();
        for entry in std::fs::read_dir(tests("db_search/rps")).unwrap() {
            let entry = entry.unwrap();
            let file = entry.file_name().into_string().unwrap();
            let plain = file.strip_suffix(".gz").unwrap_or(&file);
            if !names
                .iter()
                .any(|name| plain.starts_with(&format!("{name}.")))
            {
                continue;
            }
            let mut bytes = std::fs::read(entry.path()).unwrap();
            if plain != file {
                let mut inflated = Vec::new();
                flate2::read::GzDecoder::new(&bytes[..])
                    .read_to_end(&mut inflated)
                    .unwrap();
                bytes = inflated;
            }
            std::fs::write(directory.join(plain), bytes).unwrap();
        }
        Self(directory)
    }

    /// The `-db` value of the database `name`.
    pub(crate) fn name(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_string()
    }

    fn remove(&self, file: &str) {
        std::fs::remove_file(self.0.join(file)).unwrap();
    }
}

impl Drop for Databases {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A path under `tests/`.
pub(crate) fn tests(path: &str) -> String {
    format!("{}/tests/{path}", env!("CARGO_MANIFEST_DIR"))
}

/// One search: a program, its query file (under `tests/fasta/rps`, or an absolute path), the value
/// `db` of `-db` or `-subject` (`against` says which) and options.
pub(crate) struct Case<'a> {
    pub(crate) program: Program,
    pub(crate) query: &'a str,
    pub(crate) against: &'a str,
    pub(crate) db: String,
    pub(crate) options: &'a [&'a str],
}

impl<'a> Case<'a> {
    /// The search of rpstblastn for a nucleotide query (`.fna`), else of rpsblast.
    fn new(query: &'a str, db: String, options: &'a [&'a str]) -> Self {
        Case {
            program: match query.ends_with(".fna") {
                true => Program::Rpstblastn,
                false => Program::Rpsblast,
            },
            query,
            against: "-db",
            db,
            options,
        }
    }

    pub(crate) fn context(&self) -> String {
        format!(
            "{} {} {} {} {:?}",
            self.program, self.query, self.against, self.db, self.options
        )
    }

    pub(crate) fn query_path(&self) -> String {
        let path = Path::new(&tests("fasta/rps")).join(self.query);
        path.to_str().unwrap().to_string()
    }

    pub(crate) fn read(&self) -> (InputRecords, Search) {
        let search = validate(self.program, self.options)
            .unwrap_or_else(|error| panic!("{}: {error}", self.context()));
        let query = std::fs::read(self.query_path()).unwrap();
        let subject = match self.against {
            "-subject" => std::fs::read(&self.db).unwrap(),
            _ => Vec::new(),
        };
        let records = read_input_records(&search, &query, &subject).unwrap();
        (records, search)
    }

    /// The inputs of a call with the records of `read` and the query file's name `query`.
    pub(crate) fn inputs<'r>(&'r self, records: &'r InputRecords, query: &'r str) -> Inputs<'r> {
        match self.against {
            "-subject" => records.inputs().named(query, &self.db),
            _ => records.database(&self.db).named(query, "ignored"),
        }
    }

    /// The command line's run with `-outfmt outfmt` and the options `extra`.
    pub(crate) fn cli(&self, outfmt: &str, extra: &[&str]) -> Output {
        losat_as_here()
            .arg(self.program.name())
            .args(["-query", &self.query_path(), self.against, &self.db])
            .args(self.options)
            .args(extra)
            .args(["-outfmt", outfmt])
            .output()
            .unwrap()
    }

    /// The records of a call of `formats`, whose reports are the command line's.
    pub(crate) fn records(&self, formats: &[&str]) -> Vec<HspRecord> {
        let (records, search) = self.read();
        let query = self.query_path();
        let inputs = self.inputs(&records, &query);
        let outcome = run_collect(&search, inputs, formats)
            .unwrap_or_else(|error| panic!("{} {formats:?}: {error}", self.context()));
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            assert!(
                report.bytes == self.cli(outfmt, &[]).stdout,
                "{} {outfmt} of {formats:?}",
                self.context()
            );
        }
        outcome.hsps
    }

    /// Each format alone, bytes, diagnostics and error, against the command line; then the
    /// formats that do not fail, if any, in one call, in both orders.
    pub(crate) fn check_formats(&self, formats: &[&str]) {
        let context = self.context();
        let (records, search) = self.read();
        let query = self.query_path();
        let inputs = self.inputs(&records, &query);
        let mut passed = Vec::new();
        for outfmt in formats {
            let cli = self.cli(outfmt, &[]);
            match run_collect_written(&search, inputs, &[outfmt]) {
                Ok(outcome) => {
                    assert!(
                        cli.status.success(),
                        "{context} -outfmt {outfmt}: {}",
                        String::from_utf8_lossy(&cli.stderr)
                    );
                    assert!(
                        outcome.reports[0].bytes == cli.stdout,
                        "{context} -outfmt {outfmt}"
                    );
                    assert_eq!(
                        String::from_utf8_lossy(&outcome.diagnostics),
                        String::from_utf8_lossy(&cli.stderr),
                        "{context} -outfmt {outfmt}"
                    );
                    passed.push((*outfmt, cli.stdout, cli.stderr));
                }
                Err(failed) => {
                    assert!(
                        !cli.status.success(),
                        "{context} -outfmt {outfmt}: {}",
                        failed.error
                    );
                    assert!(
                        failed.reports[0].bytes == cli.stdout,
                        "{context} -outfmt {outfmt}"
                    );
                    assert!(
                        failure_rule(&cli.stderr, &failed.diagnostics, &failed.error).is_some(),
                        "{context} -outfmt {outfmt}: {:?} against {}",
                        failed.error,
                        String::from_utf8_lossy(&cli.stderr)
                    );
                }
            }
        }
        // A call without a format is an error of the caller's.
        if passed.is_empty() {
            return;
        }
        for _ in 0..2 {
            let together: Vec<&str> = passed.iter().map(|(outfmt, ..)| *outfmt).collect();
            let outcome = run_collect(&search, inputs, &together)
                .unwrap_or_else(|error| panic!("{context} {together:?}: {error}"));
            for (report, (outfmt, stdout, _)) in outcome.reports.iter().zip(&passed) {
                assert!(
                    report.bytes == *stdout,
                    "{context} {outfmt} of {together:?}"
                );
            }
            assert_eq!(
                String::from_utf8_lossy(&outcome.diagnostics),
                String::from_utf8_lossy(&passed[0].2),
                "{context} {together:?}"
            );
            passed.reverse();
        }
    }

    pub(crate) fn session(&self) -> Session {
        let mut diagnostics = Vec::new();
        let session = open_session(&self.read().1, &self.db, &mut diagnostics)
            .unwrap_or_else(|error| panic!("{}: {error}", self.context()));
        assert_eq!(
            String::from_utf8_lossy(&diagnostics),
            "",
            "{}",
            self.context()
        );
        session
    }

    /// The call of `formats` of `session` is the one-shot call; its diagnostics.
    pub(crate) fn check_session(&self, session: &mut Session, formats: &[&str]) -> String {
        let context = format!("{} {formats:?}", self.context());
        let (records, search) = self.read();
        let name = self.query_path();
        let inputs = self.inputs(&records, &name);
        let alone = run_collect(&search, inputs, formats).unwrap();
        let called = session
            .run_collect(records.queries().named(&name), formats)
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        for (ours, theirs) in called.reports.iter().zip(&alone.reports) {
            assert!(ours.bytes == theirs.bytes, "{context}: {}", ours.outfmt);
        }
        assert_eq!(called.reports.len(), formats.len());
        assert!(!called.hsps.is_empty(), "{context}");
        assert_eq!(called.hsps, alone.hsps, "{context}");
        assert_eq!(called.query_stats, alone.query_stats, "{context}");
        assert_eq!(called.query_messages, alone.query_messages, "{context}");
        let diagnostics = String::from_utf8(called.diagnostics).unwrap();
        assert_eq!(
            diagnostics,
            String::from_utf8_lossy(&alone.diagnostics),
            "{context}"
        );
        diagnostics
    }

    /// The batches of `session` are those of `run_batches`.
    pub(crate) fn check_session_batches(&self, session: &mut Session) {
        let (records, search) = self.read();
        let alone: Vec<_> = run_batches(&search, records.database(&self.db))
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let called: Vec<_> = session
            .batches(records.queries())
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(called.len(), alone.len(), "{}", self.context());
        for (ours, theirs) in called.iter().zip(&alone) {
            assert_eq!(ours.hsps, theirs.hsps, "{}", self.context());
            assert_eq!(ours.query_stats, theirs.query_stats, "{}", self.context());
            assert_eq!(ours.diagnostics, theirs.diagnostics, "{}", self.context());
        }
    }

    /// The call of one format, which fails as the command line does.
    pub(crate) fn check_failure(&self, outfmt: &str) -> Error {
        let context = self.context();
        let (records, search) = self.read();
        let query = self.query_path();
        let inputs = self.inputs(&records, &query);
        let cli = self.cli(outfmt, &[]);
        assert!(!cli.status.success(), "{context}: the command line runs");
        let failed = run_collect_written(&search, inputs, &[outfmt])
            .err()
            .unwrap_or_else(|| panic!("{context}: the call runs"));
        assert!(failed.reports[0].bytes == cli.stdout, "{context}");
        assert!(
            failure_rule(&cli.stderr, &failed.diagnostics, &failed.error).is_some(),
            "{context}: {:?} against {}",
            failed.error,
            String::from_utf8_lossy(&cli.stderr)
        );
        failed.error
    }
}

/// Every `-outfmt` alone and together: one and three volumes, hits and none, the modes of
/// `-comp_based_stats`.
#[test]
fn every_format_is_the_command_lines() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for db in ["rps_mini", "rps_mini3v"] {
        for (query, options) in [
            ("q40.faa", &["-evalue", "0.01"][..]),
            ("xoj.faa", &["-comp_based_stats", "0"]),
            ("mask.faa", &["-evalue", "1e-30", "-comp_based_stats", "2"]),
            // No hits.
            ("w25.faa", &["-evalue", "1e-200"]),
            ("nq.fna", &["-evalue", "0.01"]),
            ("nedge.fna", &["-comp_based_stats", "0", "-seg", "yes"]),
            ("ps15n.fna", &["-evalue", "1e-3", "-comp_based_stats", "2"]),
            ("nq.fna", &["-evalue", "1e-200"]),
        ] {
            let case = Case::new(query, databases.name(db), options);
            let hits = case.cli("6", &[]).stdout;
            let none = options == ["-evalue", "1e-200"];
            assert_eq!(hits.is_empty(), none, "{}", case.context());
            case.check_formats(FORMATS);
        }
    }
    for query in ["mask.faa", "ps15n.fna"] {
        Case::new(
            query,
            databases.name("rps_mini"),
            &["-comp_based_stats", "3", "-num_threads", "4"],
        )
        .check_formats(FORMATS);
    }
}

/// rpstblastn writes each hit with the record of its own profile, in the library as on the command
/// line (PD-LOSAT-NCBI-DEFECTS fragment 2707), where a query has the profile's id: its own one
/// under `-parse_deflines` (one query, and two of one id), or the generated `lcl|Query_1` of a
/// query read without it (the database `rpscol`). Every format, the records, a session and its
/// batches.
#[test]
fn a_profile_with_the_id_of_a_query_is_written_as_itself() {
    const OWN_ID: &[&str] = &[
        "-comp_based_stats",
        "0",
        "-evalue",
        "1e-5",
        "-parse_deflines",
    ];
    let databases = Databases::of(&["rps_mini", "rpscol"]);
    for (query, db, options, id) in [
        (
            "../../db_search/kb12c/rq_gnl.fna",
            "rps_mini",
            OWN_ID,
            "CDD:101",
        ),
        (
            "../../db_search/kbx73/rep_rtbn.fna",
            "rps_mini",
            OWN_ID,
            "CDD:101",
        ),
        ("col_qn.fna", "rpscol", &[], "Query_1"),
    ] {
        let case = Case::new(query, databases.name(db), options);
        let context = case.context();
        case.check_formats(FORMATS);

        // The profile's id and length, and its title in the table: not those of the query.
        let table = case.cli("6 saccver slen stitle qlen", &[]).stdout;
        let table = String::from_utf8(table).unwrap();
        let of_id: Vec<Vec<&str>> = table
            .lines()
            .map(|line| line.split('\t').collect())
            .filter(|fields: &Vec<&str>| fields[0] == id)
            .collect();
        assert!(!of_id.is_empty(), "{context}: {table}");
        for fields in &of_id {
            assert_ne!(fields[1], fields[3], "{context}: {table}");
            assert!(!fields[2].contains("rps query holding"), "{context}");
        }
        let records = case.records(&["6", "0", "5"]);
        let written: Vec<(String, String)> = records
            .iter()
            .map(|hsp| {
                let id = String::from_utf8_lossy(hsp.subject_id.as_bytes()).into_owned();
                (id, hsp.subject_length.to_string())
            })
            .filter(|(subject, _)| subject == id)
            .collect();
        let expected: Vec<(String, String)> = of_id
            .iter()
            .map(|fields| (fields[0].to_string(), fields[1].to_string()))
            .collect();
        assert_eq!(written, expected, "{context}");

        let mut session = case.session();
        case.check_session(&mut session, &["0", "6", "15"]);
        case.check_session_batches(&mut session);
    }
}

/// `-max_target_seqs` below the subjects of three volumes: the records are the rows of the table,
/// and those of an archive's or an organism report's search hold the subjects past the cut, which
/// the two reports hold.
#[test]
fn the_records_end_where_the_reports_cut() {
    let databases = Databases::of(&["rps_mini3v"]);
    for query in ["q40.faa", "nq.fna"] {
        let case = Case::new(
            query,
            databases.name("rps_mini3v"),
            &["-evalue", "10", "-max_target_seqs", "1"],
        );
        case.check_formats(&["0", "11", "5", "18", "7", "8", "6"]);
        let table = case.cli(COLUMNS, &[]).stdout;
        let table_rows = rows(&table);
        let cut = case.records(&[COLUMNS]);
        assert_eq!(cut.len(), table_rows.len(), "{}", case.context());
        for (hsp, row) in cut.iter().zip(table_rows) {
            check_columns(&case.context(), hsp, &table[row]);
        }
        for formats in [&["6"][..], &["0"], &["5"], &["8"], &["6", "11", "18"]] {
            assert_eq!(case.records(formats), cut, "{} {formats:?}", case.context());
        }
        let every = case.records(&["11", "6"]);
        assert!(every.len() > cut.len(), "{}", case.context());
        assert_eq!(case.records(&["18"]), every, "{}", case.context());
    }
}

/// The lines of an alias file's id lists come once in a call, whatever its formats, with and
/// without an archive.
#[test]
fn the_lines_of_an_id_list_come_once() {
    for case in id_list_cases() {
        let stderr = case.cli("6", &[]).stderr;
        assert!(!stderr.is_empty(), "{}", case.context());
        case.check_formats(&["6", "7", "0"]);
        case.check_formats(&["5", "11", "18", "6"]);
        case.check_formats(&["11", "8"]);
    }
}

/// Searches of an alias file with id lists, whose reading writes lines.
fn id_list_cases() -> [Case<'static>; 2] {
    let db = tests("db_search/idlist/dt_sqff");
    [
        Case::new(
            "../../db_search/delta/q_serpin.faa",
            db.clone(),
            &["-evalue", "1e-10"],
        ),
        Case::new("../../db_search/idlist/dtq.fna", db, &[]),
    ]
}

/// A masked query: rpsblast's search of a custom table, an archive or a Seq-annot does not count
/// the identities again (`rps_counts_again`), so a mixed call searches twice, and rpstblastn's hits
/// have the engine's count; the records count on the rows whichever search gives them.
#[test]
fn a_masked_query_has_the_identities_of_the_rows() {
    let databases = Databases::of(&["rps_mini"]);
    // Each holds an HSP that the two counts differ for: on the rows, and in the Seq-align
    // (NCBI's `db.rps.mini.lcm.6` and `db.rps.of8.lcm`, `db.rpstbn.of5.lcm` and
    // `db.rpstbn.of8.lcm`).
    check_masked(
        &Case::new("mask.faa", databases.name("rps_mini"), &["-lcase_masking"]),
        ("tk_lc", "101"),
        (190, 130),
    );
    check_masked(
        &Case::new(
            "ps15n.fna",
            databases.name("rps_mini"),
            &["-evalue", "1e-3", "-lcase_masking"],
        ),
        ("lower", ""),
        (190, 169),
    );
}

/// The records of `case` in every order of its formats; `counts`: the identities on the rows and
/// in the Seq-align of the first HSP of a query and a subject whose id ends so.
fn check_masked(case: &Case, (query, subject): (&str, &str), counts: (usize, usize)) {
    let formats = ["0", "6 qseqid sseqid nident mismatch", "8", "11"];
    let expected = case.records(&[COLUMNS]);
    let mut orders: Vec<Vec<&str>> = vec![Vec::new()];
    for _ in formats {
        orders = orders
            .iter()
            .flat_map(|order| {
                formats
                    .iter()
                    .filter(|format| !order.contains(format))
                    .map(|format| order.iter().copied().chain([*format]).collect())
                    .collect::<Vec<Vec<&str>>>()
            })
            .collect();
    }
    assert_eq!(orders.len(), 24);
    for order in &orders {
        assert_eq!(case.records(order), expected, "{order:?}");
    }
    for alone in ["6", "0", "8", "11"] {
        assert_eq!(case.records(&[alone]), expected, "{alone}");
    }
    let table = case.cli(COLUMNS, &[]).stdout;
    let table_rows = rows(&table);
    assert_eq!(table_rows.len(), expected.len());
    for (hsp, row) in expected.iter().zip(table_rows) {
        check_columns(&case.context(), hsp, &table[row]);
    }
    let masked = expected
        .iter()
        .find(|hsp| {
            hsp.query_id.as_bytes() == query.as_bytes()
                && hsp.subject_id.as_bytes().ends_with(subject.as_bytes())
        })
        .expect("the hit of the masked query");
    assert_eq!(masked.num_ident, counts.0);
    let seqalign = String::from_utf8(case.cli("8", &[]).stdout).unwrap();
    let in_seqaligns: Vec<usize> = seqalign
        .split("\"num_ident\"")
        .skip(1)
        .map(|rest| {
            let digits = rest.trim_start_matches(|c: char| !c.is_ascii_digit());
            let end = digits.find(|c: char| !c.is_ascii_digit()).unwrap();
            digits[..end].parse().unwrap()
        })
        .collect();
    assert_eq!(in_seqaligns.len(), expected.len());
    assert_eq!(in_seqaligns[masked.index], counts.1);
}

/// The records are the columns of the table and the statistics those of outfmt 5, with the
/// options that change the search space, the ids and the query's range.
#[test]
fn the_records_and_statistics_are_the_reports() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    let of_both = [
        &[][..],
        &["-comp_based_stats", "0"],
        &["-searchsp", "1000000"],
        &["-dbsize", "5000000"],
        &["-parse_deflines"],
        &["-seg", "yes", "-use_sw_tback"],
    ];
    for db in ["rps_mini", "rps_mini3v"] {
        let mut cases: Vec<(&str, &[&str])> = vec![
            ("q40.faa", &["-query_loc", "10-90"]),
            ("nq.fna", &["-query_loc", "10-400"]),
            ("nq.fna", &["-strand", "minus", "-query_gencode", "4"]),
        ];
        for options in of_both {
            cases.extend([("q40.faa", options), ("nq.fna", options)]);
        }
        for (query, options) in cases {
            let case = Case::new(query, databases.name(db), options);
            let context = case.context();
            let (records, search) = case.read();
            let query = case.query_path();
            let inputs = case.inputs(&records, &query);
            let outcome = run_collect(&search, inputs, &[COLUMNS, "5"]).unwrap();
            let table = &outcome.reports[0].bytes;
            assert!(*table == case.cli(COLUMNS, &[]).stdout, "{context}");
            assert!(
                outcome.reports[1].bytes == case.cli("5", &[]).stdout,
                "{context}"
            );
            assert!(!outcome.hsps.is_empty(), "{context}");
            let table_rows = rows(table);
            assert_eq!(table_rows.len(), outcome.hsps.len(), "{context}");
            for (hsp, row) in outcome.hsps.iter().zip(table_rows) {
                check_columns(&context, hsp, &table[row]);
            }
            let xml = String::from_utf8_lossy(&outcome.reports[1].bytes);
            // The report names every query, also one that `-seg` masks whole (kappa -1).
            let queries: Vec<usize> = (0..outcome.query_stats.len()).collect();
            check_statistics(&context, &outcome, &xml, &queries);
        }
    }
}

/// A database of several volumes gives no query message, as NCBI's writes no warning there.
#[test]
fn several_volumes_give_no_query_messages() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for (db, some) in [("rps_mini", true), ("rps_mini3v", false)] {
        // rpstblastn's queries are cut to two letters, without a valid frame (NCBI's
        // `db.rpstbn.inv.6` and `db.rpstbn.inv3v.6`).
        for (query, options) in [
            ("xoj.faa", &["-comp_based_stats", "0"][..]),
            (
                "nedge.fna",
                &["-comp_based_stats", "0", "-query_loc", "1-2"],
            ),
        ] {
            let case = Case::new(query, databases.name(db), options);
            let (records, search) = case.read();
            let outcome = run_collect(&search, records.database(&case.db), &["6"]).unwrap();
            let context = case.context();
            assert_eq!(!outcome.query_messages.is_empty(), some, "{context}");
            assert_eq!(!case.cli("6", &[]).stderr.is_empty(), some, "{context}");
        }
    }
}

/// `-num_threads` changes nothing, 0 (a thread for each volume) included, twice in one process.
#[test]
fn the_threads_change_nothing() {
    let databases = Databases::of(&["rps_mini3v"]);
    let formats = ["6", "5", "11", "0"];
    for query in ["q40.faa", "nq.fna"] {
        let of = |threads: &'static str| {
            let options = ["-evalue", "1", "-num_threads", threads];
            let case = Case::new(query, databases.name("rps_mini3v"), &options);
            let (records, search) = case.read();
            run_collect(&search, records.database(&case.db), &formats).unwrap()
        };
        let one = of("1");
        assert!(!one.hsps.is_empty());
        for threads in ["0", "4", "0"] {
            let other = of(threads);
            for (report, expected) in other.reports.iter().zip(&one.reports) {
                assert!(
                    report.bytes == expected.bytes,
                    "{query} {threads} {}",
                    report.outfmt
                );
            }
            assert_eq!(other.hsps, one.hsps, "{query} {threads}");
            assert_eq!(other.query_stats, one.query_stats, "{query} {threads}");
        }
    }
}

/// Several calls at the same time, and one after a call that failed, give what each gives alone.
#[test]
fn the_calls_share_nothing() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    let formats = ["6", "11", "0"];
    let options = &["-num_threads", "2"];
    let cases = [
        Case::new("q40.faa", databases.name("rps_mini"), options),
        Case::new(
            "mask.faa",
            databases.name("rps_mini3v"),
            &["-lcase_masking"],
        ),
        Case::new("nq.fna", databases.name("rps_mini3v"), options),
    ];
    let call = |case: &Case| {
        let (records, search) = case.read();
        run_collect(&search, records.database(&case.db), &formats).unwrap()
    };
    let alone = cases.each_ref().map(call);
    let same = |ours: &losat::api::Outcome, expected: &losat::api::Outcome| {
        for (report, expected) in ours.reports.iter().zip(&expected.reports) {
            assert!(report.bytes == expected.bytes, "{}", report.outfmt);
        }
        assert_eq!(ours.hsps, expected.hsps);
        assert_eq!(ours.query_stats, expected.query_stats);
        assert_eq!(ours.diagnostics, expected.diagnostics);
    };
    std::thread::scope(|scope| {
        for (case, expected) in cases.iter().zip(&alone) {
            let (call, same) = (&call, &same);
            scope.spawn(move || {
                for _ in 0..3 {
                    same(&call(case), expected);
                }
            });
        }
    });
    for (query, after) in [("mask.faa", 0), ("nq.fna", 2)] {
        Case::new(query, databases.name("nosuch"), &[]).check_failure("6");
        same(&call(&cases[after]), &alone[after]);
    }
}

/// Batches of one query each (`BATCH_SIZE=1`) against the whole search under the same variable,
/// in a child process, whose environment it is.
#[test]
fn the_batches_are_the_whole_search() {
    run_batches_child("library_rps::the_batches_child");
}

/// Runs the test `test` of this binary alone in a child process with `BATCH_SIZE=1`.
pub(crate) fn run_batches_child(test: &str) {
    let child = command(std::env::current_exe().unwrap().to_str().unwrap())
        .envs([("BATCH_SIZE", "1"), (BATCHES_CHILD, "1")])
        .args([test, "--exact", "--nocapture", "--test-threads", "1"])
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&child.stdout);
    assert!(
        child.status.success() && stdout.contains("1 passed"),
        "{stdout}\n{}",
        String::from_utf8_lossy(&child.stderr)
    );
}

/// The run of the test above; without [`BATCHES_CHILD`] it does nothing.
#[test]
fn the_batches_child() {
    if std::env::var_os(BATCHES_CHILD).is_none() {
        return;
    }
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for db in ["rps_mini", "rps_mini3v"] {
        for options in [&["-lcase_masking"][..], &["-parse_deflines"]] {
            // xoj.faa has query messages.
            for query in [
                "mask.faa",
                "xoj.faa",
                "q40.faa",
                "nedge.fna",
                "nq.fna",
                "ps15n.fna",
            ] {
                check_batches(&Case::new(query, databases.name(db), options));
            }
        }
    }
    // Every batch checks the database's frequency ratios: the warning comes once.
    databases.remove("rps_mini.freq");
    check_batches(&Case::new("mask.faa", databases.name("rps_mini"), &[]));

    // The lines of an alias file's id list.
    for query in ["../../db_search/delta/q_three.faa", "nq.fna"] {
        let listed = Case::new(
            query,
            tests("db_search/idlist/dt_sqff"),
            &["-evalue", "1e-10"],
        );
        check_batches(&listed);
        let lines = String::from_utf8(listed.cli("6", &[]).stderr).unwrap();
        assert!(lines.contains("is not a valid seqid string"), "{lines}");
    }

    // A sequence file that the search meets at its first hit there, in a later batch (NCBI's rows
    // db.rpstbn.3v.6: nq.fna's first query hits that volume's profile at 2.1, its second at 0.14).
    databases.remove("rps_mini3v.01.psq");
    let name = databases.name("rps_mini3v");
    check_later_failure(&Case::new("q40.faa", name.clone(), &[]));
    check_later_failure(&Case::new(
        "nq.fna",
        name,
        &["-evalue", "1", "-comp_based_stats", "0"],
    ));
}

/// A search that fails in a later batch: the batches before it stand, and the error and the
/// diagnostics are those of the whole search.
fn check_later_failure(case: &Case) {
    let context = case.context();
    let error = case.check_failure("6");
    let (records, search) = case.read();
    let query = case.query_path();
    let inputs = case.inputs(&records, &query);
    let whole = run_collect_written(&search, inputs, &["6"]).err().unwrap();
    let mut batches = run_batches(&search, inputs).unwrap();
    let (mut searched, mut diagnostics) = (0, Vec::new());
    let failed = loop {
        match batches.next().expect("the batches end without the error") {
            Ok(batch) => {
                searched += 1;
                diagnostics.extend(batch.diagnostics);
            }
            Err(failed) => break failed,
        }
    };
    assert!(searched > 0, "{context}: the first batch fails");
    assert_eq!(failed.to_string(), error.to_string(), "{context}");
    diagnostics.extend(batches.failed_diagnostics());
    assert_eq!(diagnostics, whole.diagnostics, "{context}");
    assert!(batches.next().is_none(), "{context}");
}

/// The batches of `run_batches`, one after the other, are the whole search.
pub(crate) fn check_batches(case: &Case) {
    let context = case.context();
    let (records, search) = case.read();
    let name = case.query_path();
    let inputs = case.inputs(&records, &name);
    let whole = run_collect(&search, inputs, &["6"]).unwrap();
    let mut report = Vec::new();
    let mut diagnostics = Vec::new();
    run(&search, inputs, &mut [("6", &mut report)], &mut diagnostics).unwrap();
    assert!(report == whole.reports[0].bytes, "{context}");
    assert_eq!(diagnostics, whole.diagnostics, "{context}");
    let (mut hsps, mut stats, mut messages, mut batches) = (Vec::new(), Vec::new(), Vec::new(), 0);
    diagnostics.clear();
    for batch in run_batches(&search, inputs).unwrap() {
        let batch = batch.unwrap();
        batches += 1;
        hsps.extend(batch.hsps);
        stats.extend(batch.query_stats);
        messages.extend(batch.query_messages);
        diagnostics.extend(batch.diagnostics);
    }
    assert!(batches > 1, "{context}: {batches} batches");
    assert_eq!(hsps, whole.hsps, "{context}");
    assert_eq!(stats, whole.query_stats, "{context}");
    assert_eq!(messages, whole.query_messages, "{context}");
    assert_eq!(
        String::from_utf8_lossy(&diagnostics),
        String::from_utf8_lossy(&whole.diagnostics),
        "{context}"
    );
}

/// `run_to_file`: outfmt 13 and 14 write their side files as the command line does.
#[test]
fn the_side_files_are_the_command_lines() {
    let databases = Databases::of(&["rps_mini"]);
    for query in ["mask.faa", "ps15n.fna"] {
        let case = Case::new(query, databases.name("rps_mini"), &["-evalue", "1e-3"]);
        check_side_files(&case, &databases.0.join("out"));
    }
}

/// The files of `run_to_file` and of the command line's `-out` in the directory `directory`.
pub(crate) fn check_side_files(case: &Case, directory: &Path) {
    let (records, search) = case.read();
    let query = case.query_path();
    let inputs = case.inputs(&records, &query);
    let out = directory.join("report");
    let written = |write: &dyn Fn()| {
        std::fs::create_dir_all(directory).unwrap();
        write();
        let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(directory)
            .unwrap()
            .map(|entry| entry.unwrap())
            .map(|entry| {
                (
                    entry.file_name().into_string().unwrap(),
                    std::fs::read(entry.path()).unwrap(),
                )
            })
            .collect();
        files.sort();
        std::fs::remove_dir_all(directory).unwrap();
        files
    };
    for outfmt in ["13", "14", "6"] {
        let ours = written(&|| {
            run_to_file(&search, inputs, outfmt, &out, &mut std::io::sink()).unwrap();
        });
        let cli = written(&|| {
            let output = case.cli(outfmt, &["-out", out.to_str().unwrap()]);
            assert!(output.status.success(), "{outfmt}");
        });
        assert!(ours == cli, "{outfmt}");
        assert_eq!(ours.len() > 1, outfmt != "6", "{outfmt}: the side files");
    }
}

/// A database without frequency ratios: rpsblast searches it without composition-based statistics,
/// with the command line's warning, once also where a call searches twice, and rpstblastn fails
/// where the statistics need them. The cut and missing files are the command line's errors.
#[test]
fn an_incomplete_database_is_the_command_lines() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    databases.remove("rps_mini.freq");
    let case = Case::new("mask.faa", databases.name("rps_mini"), &[]);
    let warning = String::from_utf8(case.cli("6", &[]).stderr).unwrap();
    assert!(warning.contains("no freq ratios"), "{warning}");
    case.check_formats(&["0", "6 qseqid nident", "8", "5", "6"]);

    let case = Case::new("nq.fna", databases.name("rps_mini"), &[]);
    let refused = case.check_failure("6");
    assert!(
        refused.to_string().contains("no frequency ratios"),
        "{refused}"
    );
    // Each format fails alone, and leaves what it wrote before the error.
    case.check_formats(&["0", "5", "11", "7"]);
    Case::new(
        "nq.fna",
        databases.name("rps_mini"),
        &["-comp_based_stats", "0"],
    )
    .check_formats(&["0", "8", "6"]);

    let cases =
        ["mask.faa", "nq.fna"].map(|query| Case::new(query, databases.name("rps_mini3v"), &[]));
    for file in ["rps_mini3v.01.loo", "rps_mini3v.01.rps"] {
        let path = databases.0.join(file);
        let whole = std::fs::read(&path).unwrap();
        std::fs::write(&path, &whole[..whole.len() / 2]).unwrap();
        for case in &cases {
            case.check_failure("6");
        }
        std::fs::write(&path, whole).unwrap();
    }
    databases.remove("rps_mini3v.01.rps");
    for case in &cases {
        case.check_failure("6");
        Case::new(case.query, databases.name("nosuch"), &[]).check_failure("6");
    }
}

/// `-logfile` takes the messages and the error of the run, as on the command line; the call's
/// diagnostics have what is left for the standard error.
#[test]
fn the_messages_follow_the_logfile() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    databases.remove("rps_mini.freq");
    databases.remove("rps_mini3v.01.rps");
    let log = databases.0.join("log.txt");
    let options = ["-logfile", log.to_str().unwrap()];
    let taken = || {
        let text = std::fs::read_to_string(&log).unwrap();
        std::fs::remove_file(&log).unwrap();
        text
    };
    for (query, db, expected) in [
        ("mask.faa", "rps_mini", "no freq ratios"),
        ("mask.faa", "rps_mini3v", "rps_mini3v"),
        ("nq.fna", "rps_mini", "no frequency ratios"),
        ("nq.fna", "rps_mini3v", "rps_mini3v"),
    ] {
        let case = Case::new(query, databases.name(db), &options);
        let cli = case.cli("6", &[]);
        let cli_log = taken();
        assert_eq!(cli.status.success(), expected == "no freq ratios");
        assert!(cli_log.contains(expected), "{query} {db}: {cli_log}");
        let (records, search) = case.read();
        let query = case.query_path();
        let inputs = case.inputs(&records, &query);
        let (report, diagnostics) = match run_collect_written(&search, inputs, &["6"]) {
            Ok(mut outcome) => (outcome.reports.remove(0).bytes, outcome.diagnostics),
            Err(mut failed) => {
                let error = failed.error.to_string();
                assert!(cli_log.contains(&error), "{error} against {cli_log}");
                (failed.reports.remove(0).bytes, failed.diagnostics)
            }
        };
        assert_eq!(taken(), cli_log, "{db}");
        assert!(report == cli.stdout, "{db}");
        assert_eq!(
            String::from_utf8_lossy(&diagnostics),
            String::from_utf8_lossy(&cli.stderr),
            "{db}"
        );
    }
}

/// The calls of a session (`open_session`) over the one open database are one-shot calls: the
/// reports, the records, the statistics and the messages, those of the id lists of an alias file
/// and the warning of missing frequency ratios with each call; the batches; a database whose
/// profile files change between two calls; and the errors.
#[test]
fn the_calls_of_a_session_are_one_shot_calls() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    let masked = &["-lcase_masking"][..];
    let mini = Case::new("mask.faa", databases.name("rps_mini"), masked);
    let volumes = Case::new("mask.faa", databases.name("rps_mini3v"), masked);
    let translated = Case::new("ps15n.fna", databases.name("rps_mini"), masked);
    let translated_volumes = Case::new("nq.fna", databases.name("rps_mini3v"), masked);
    let listed = id_list_cases();
    for case in [&mini, &volumes, &translated, &translated_volumes]
        .into_iter()
        .chain(&listed)
    {
        let mut session = case.session();
        for formats in [
            &["0", COLUMNS, "5", "11"][..],
            &["6"],
            &["0", COLUMNS, "5", "11"],
        ] {
            case.check_session(&mut session, formats);
        }
        case.check_session_batches(&mut session);
        case.check_session(&mut session, &["7"]);
    }

    // The profile files are looked at again by each call.
    let mut session = mini.session();
    mini.check_session(&mut session, &["6", "8"]);
    // An error leaves the session usable.
    check_session_without(&volumes, &databases.0.join("rps_mini3v.01.rps"));
    check_session_without(&translated_volumes, &databases.0.join("rps_mini3v.01.rps"));
    check_session_without(&translated, &databases.0.join("rps_mini.freq"));
    databases.remove("rps_mini.freq");
    for _ in 0..2 {
        let warning = mini.check_session(&mut session, &["6", "8"]);
        assert_eq!(warning.matches("no freq ratios").count(), 1, "{warning}");
    }
    let mut session = mini.session();
    for _ in 0..2 {
        let warning = mini.check_session(&mut session, &["6"]);
        assert_eq!(warning.matches("no freq ratios").count(), 1, "{warning}");
    }

    for query in ["mask.faa", "nq.fna"] {
        let missing = Case::new(query, databases.name("nosuch"), &[]);
        let search = missing.read().1;
        let mut diagnostics = Vec::new();
        let error = open_session(&search, &missing.db, &mut diagnostics).unwrap_err();
        let alone = missing.check_failure("6");
        assert_eq!(error.to_string(), alone.to_string());
    }
}

/// The calls of a session of `case` while the file `file` of a database is away fail as the
/// one-shot call does, and the call after its return runs.
pub(crate) fn check_session_without(case: &Case, file: &Path) {
    let mut session = case.session();
    let bytes = std::fs::read(file).unwrap();
    std::fs::remove_file(file).unwrap();
    for _ in 0..2 {
        let (records, search) = case.read();
        let inputs = records.database(&case.db);
        let alone = run_collect_written(&search, inputs, &["6"]).err().unwrap();
        let failed = session.run_collect_written(records.queries(), &["6"]);
        let failed = failed.err().unwrap();
        assert_eq!(failed.error.to_string(), alone.error.to_string());
        assert_eq!(failed.diagnostics, alone.diagnostics);
        assert!(failed.reports[0].bytes == alone.reports[0].bytes);
    }
    std::fs::write(file, bytes).unwrap();
    case.check_session(&mut session, &["6"]);
}

/// What the program does not take fails with the command line's words, or the library's own where
/// the command line has no such input.
#[test]
fn the_inputs_and_options_of_other_programs_are_refused() {
    let databases = Databases::of(&["rps_mini"]);
    for query in ["mask.faa", "ps15n.fna"] {
        check_refusals(query, &databases.name("rps_mini"));
    }
}

/// The refusals of the program of the query `query` against the database `db`.
fn check_refusals(query: &str, db: &str) {
    let case = Case::new(query, db.to_string(), &[]);
    let (records, search) = case.read();
    let query_path = case.query_path();

    // Subject records: the program has no `-subject`.
    let inputs = records.inputs().named(&query_path, &query_path);
    let error = run_collect(&search, inputs, &["6"]).unwrap_err();
    let cli = losat_as_here()
        .args([case.program.name(), "-query", &query_path])
        .args(["-subject", &query_path])
        .args(["-outfmt", "6"])
        .output()
        .unwrap();
    assert!(!cli.status.success());
    assert!(matches!(error, Error::Argv(_)), "{error:?}");
    let text = String::from_utf8(cli.stderr).unwrap();
    assert_eq!(error.to_string(), text.trim_end_matches('\n'));
    assert!(text.contains("subject"), "{text}");

    // An option that the program does not have, a value it refuses: not `-subject`'s error.
    for options in [
        &["-bogus", "1"][..],
        &["-evalue", "x"],
        &["-matrix", "PAM30"],
        &["-in_pssm", "x"],
    ] {
        let case = Case::new(query, db.to_string(), options);
        let error = validate(case.program, options).unwrap_err();
        let text = String::from_utf8(case.cli("6", &[]).stderr).unwrap();
        assert_eq!(
            error.to_string(),
            text.trim_end_matches('\n'),
            "{}",
            case.context()
        );
    }

    // The library's own refusals.
    let file = Path::new(&query_path);
    for inputs in [
        Inputs::pssm_database(file, &case.db),
        Inputs::msa_database(file, &case.db),
        records.database(&case.db).phi_pattern(b"ID x\nPA A.\n"),
    ] {
        let error = run_collect(&search, inputs, &["6"]).unwrap_err();
        assert!(matches!(error, Error::Argv(_)), "{error:?}");
        assert!(
            error
                .to_string()
                .ends_with(&format!(", not by {}", case.program.name())),
            "{error}"
        );
    }
    for option in ["-import_search_strategy", "-export_search_strategy", "-db"] {
        let error = validate(case.program, &[option, "x"]).unwrap_err();
        assert!(matches!(error, Error::Argv(_)), "{option}: {error}");
        assert!(error.to_string().contains(option), "{option}: {error}");
    }
}

/// `s_idx` is the OID in the whole database, also where an alias takes a range of its OIDs; a hit
/// outside the range has its own OID and its own id in rpsblast (#2709; NCBI writes `Unknown` for
/// it: its `rpsblast` 2.17.0, 2027-01-01, with the alias `fo3rps3v` and `-evalue 10`, has the ids
/// `Unknown` and `gnl|CDD|103`; on the whole database `rps_mini3v`, `gnl|CDD|102` and
/// `gnl|CDD|103`, which are LOSAT's). In rpstblastn it fails with the command line's refusal.
#[test]
fn the_subject_index_is_the_oid() {
    let databases = Databases::of(&["rps_mini3v", "fo3rps3v"]);
    let subjects = |db: &str, options: &[&str]| {
        let mut subjects: Vec<(usize, Vec<u8>)> =
            Case::new("q649.faa", databases.name(db), options)
                .records(&["6"])
                .iter()
                .map(|hsp| (hsp.s_idx, hsp.subject_id.as_bytes().to_vec()))
                .collect();
        subjects.sort();
        subjects.dedup();
        subjects
    };
    let whole = subjects("rps_mini3v", &["-evalue", "10"]);
    assert!(whole.len() > 1, "{whole:?}");
    // `FIRST_OID 3` of the alias counts from 1.
    let range = subjects("fo3rps3v", &["-evalue", "1e-10"]);
    assert_eq!(range, [(2, b"CDD:103".to_vec())]);
    assert!(whole.contains(&range[0]), "{whole:?}");

    // The hit outside the range (`CDD:102`) is written, with its OID in the whole database.
    let outside = subjects("fo3rps3v", &["-evalue", "10"]);
    assert_eq!(outside, whole, "{outside:?}");
    assert!(outside.iter().any(|(oid, _)| *oid < 2), "{outside:?}");

    // rpstblastn, whose formatter cuts before the range is asked (NCBI's
    // `db.rpstbn.3v.fo3.mts1.c1.7`).
    let subjects = |db: &str, options: &[&str]| {
        let records = Case::new("n103.fna", databases.name(db), options).records(&["6"]);
        let ids = records.iter();
        ids.map(|hsp| (hsp.s_idx, hsp.subject_id.as_bytes().to_vec()))
            .collect::<Vec<_>>()
    };
    let range = subjects("fo3rps3v", &["-max_target_seqs", "1"]);
    assert_eq!(range, [(2, b"CDD:103".to_vec())]);
    assert!(subjects("rps_mini3v", &[]).contains(&range[0]));

    let options = &["-comp_based_stats", "0"];
    let error = Case::new("n103.fna", databases.name("fo3rps3v"), options)
        .check_failure("6")
        .to_string();
    assert!(
        error.contains("outside the RPS-BLAST database's alias"),
        "{error}"
    );
}

/// The rows of the subjects (`Inputs::subject_rows`) are those of outfmt 0's description table.
#[test]
fn the_subject_rows_are_the_description_table() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for (query, db) in [
        ("q40.faa", "rps_mini"),
        ("q40.faa", "rps_mini3v"),
        ("nq.fna", "rps_mini"),
        ("nq.fna", "rps_mini3v"),
    ] {
        let case = Case::new(query, databases.name(db), &["-evalue", "0.01"]);
        let (records, search) = case.read();
        let inputs = records.database(&case.db).subject_rows(true);
        let outcome = run_collect(&search, inputs, &["6"]).unwrap();
        let ours: Vec<(String, String)> = outcome
            .queries()
            .flat_map(|query| query.subjects())
            .map(|subject| {
                let text = outcome
                    .subject_row(&subject)
                    .expect("a row of each subject")
                    .text();
                (text.max_score, text.e_value)
            })
            .collect();
        let report = String::from_utf8(case.cli("0", &[]).stdout).unwrap();
        let mut table = Vec::new();
        let mut lines = report.lines();
        while let Some(line) = lines.next() {
            if line.starts_with("Sequences producing significant alignments:") {
                assert_eq!(lines.next(), Some(""));
                for row in lines.by_ref().take_while(|line| !line.is_empty()) {
                    let words: Vec<&str> = row.split_whitespace().rev().take(2).collect();
                    table.push((words[1].to_string(), words[0].to_string()));
                }
            }
        }
        assert!(!table.is_empty());
        assert_eq!(ours, table, "{}", case.context());
    }
}

/// The rows of the subjects are one search's or another's alike: their identity is the
/// Seq-align's, where a masked query's reports count again on the rows.
#[test]
fn a_subject_row_does_not_depend_on_the_formats() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for db in ["rps_mini", "rps_mini3v"] {
        check_subject_rows(
            &Case::new("mask.faa", databases.name(db), &["-lcase_masking"]),
            ("tk_lc", "101"),
            (190, 130),
        );
        check_subject_rows(
            &Case::new(
                "ps15n.fna",
                databases.name(db),
                &["-evalue", "1e-3", "-lcase_masking"],
            ),
            ("lower", ""),
            (190, 169),
        );
    }
}

/// The subject rows of `case`; `counts` as in `check_masked`, of the subject's first HSP.
fn check_subject_rows(case: &Case, (query, subject): (&str, &str), counts: (usize, usize)) {
    let (records, search) = case.read();
    let inputs = records.database(&case.db).subject_rows(true);
    let of = |formats: &[&str]| {
        let outcome = run_collect(&search, inputs, formats).unwrap();
        let rows: Vec<TableRow> = outcome
            .queries()
            .flat_map(|query| query.subjects())
            .map(|subject| {
                *outcome
                    .subject_row(&subject)
                    .expect("a row of each subject")
            })
            .collect();
        (outcome, rows)
    };
    let (outcome, expected) = of(&["8"]);
    for formats in [&["6"][..], &["11"], &["0"], &["5"], &[COLUMNS], &["6", "8"]] {
        assert_eq!(of(formats).1, expected, "{} {formats:?}", case.context());
    }
    let mut batched = Vec::new();
    for batch in run_batches(&search, inputs).unwrap() {
        let batch = batch.unwrap();
        for subject in batch.queries().flat_map(|query| query.subjects()) {
            batched.push(*batch.subject_row(&subject).unwrap());
        }
    }
    assert_eq!(batched, expected, "{}", case.context());
    let (row, hsp) = expected
        .iter()
        .zip(
            outcome
                .queries()
                .flat_map(|query| query.subjects())
                .map(|subject| &subject.hsps[0]),
        )
        .find(|(_, hsp)| {
            hsp.query_id.as_bytes() == query.as_bytes()
                && hsp.subject_id.as_bytes().ends_with(subject.as_bytes())
        })
        .expect("the hit of the masked query");
    assert_eq!(hsp.num_ident, counts.0);
    let percent = counts.1 as f64 * 100.0 / hsp.length as f64;
    assert!((row.percent_identity - percent).abs() < 1e-9, "{row:?}");
}
