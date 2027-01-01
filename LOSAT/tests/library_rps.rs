//! The library's searches of a profile database (`Inputs::database` of `Program::Rpsblast`)
//! against the `losat` binary of the same build: reports, diagnostics, errors, HSP records,
//! statistics, batches, threads. The databases are the `.gz` files of `tests/db_search/rps`,
//! inflated into a directory of each test. NCBI's own bytes of these programs, through the
//! library, are `tests/db_search_fixtures.py check --library`.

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
const FORMATS: &[&str] = &[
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
fn losat_as_here() -> Command {
    let mut command = support::losat();
    command.envs(
        std::env::vars_os().filter(|(name, _)| !name.to_string_lossy().starts_with("LOSAT_")),
    );
    command
}

/// Set in the child process of `the_batches_are_the_whole_search`.
const BATCHES_CHILD: &str = "LOSAT_TEST_LIBRARY_RPS_BATCHES";

/// A directory of the inflated files of `tests/db_search/rps`, removed at the end of its test.
struct Databases(PathBuf);

impl Databases {
    /// The files of the databases `names`: the `.gz` files inflated, the aliases as they are.
    fn of(names: &[&str]) -> Self {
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
    fn name(&self, name: &str) -> String {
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
fn tests(path: &str) -> String {
    format!("{}/tests/{path}", env!("CARGO_MANIFEST_DIR"))
}

/// One search: a program, its query file under `tests/fasta/rps`, a `-db` value and options.
struct Case<'a> {
    program: Program,
    query: &'a str,
    db: String,
    options: &'a [&'a str],
}

impl<'a> Case<'a> {
    fn new(query: &'a str, db: String, options: &'a [&'a str]) -> Self {
        Case {
            program: Program::Rpsblast,
            query,
            db,
            options,
        }
    }

    fn context(&self) -> String {
        format!(
            "{} {} {} {:?}",
            self.program, self.query, self.db, self.options
        )
    }

    fn query_path(&self) -> String {
        tests(&format!("fasta/rps/{}", self.query))
    }

    fn read(&self) -> (InputRecords, Search) {
        let search = validate(self.program, self.options)
            .unwrap_or_else(|error| panic!("{}: {error}", self.context()));
        let query = std::fs::read(self.query_path()).unwrap();
        let records = read_input_records(&search, &query, b"").unwrap();
        (records, search)
    }

    /// The command line's run with `-outfmt outfmt` and the options `extra`.
    fn cli(&self, outfmt: &str, extra: &[&str]) -> Output {
        losat_as_here()
            .arg(self.program.name())
            .args(["-query", &self.query_path(), "-db", &self.db])
            .args(self.options)
            .args(extra)
            .args(["-outfmt", outfmt])
            .output()
            .unwrap()
    }

    /// The records of a call of `formats`, whose reports are the command line's.
    fn records(&self, formats: &[&str]) -> Vec<HspRecord> {
        let (records, search) = self.read();
        let query = self.query_path();
        let inputs = records.database(&self.db).named(&query, "ignored");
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
    /// formats that do not fail in one call, in both orders.
    fn check_formats(&self, formats: &[&str]) {
        let context = self.context();
        let (records, search) = self.read();
        let query = self.query_path();
        let inputs = records.database(&self.db).named(&query, "ignored");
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

    fn session(&self) -> Session {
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
    fn check_session(&self, session: &mut Session, formats: &[&str]) -> String {
        let context = format!("{} {formats:?}", self.context());
        let (records, search) = self.read();
        let name = self.query_path();
        let inputs = records.database(&self.db).named(&name, "ignored");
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
    fn check_session_batches(&self, session: &mut Session) {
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
    fn check_failure(&self, outfmt: &str) -> Error {
        let context = self.context();
        let (records, search) = self.read();
        let query = self.query_path();
        let inputs = records.database(&self.db).named(&query, "ignored");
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
        ] {
            let case = Case::new(query, databases.name(db), options);
            let hits = case.cli("6", &[]).stdout;
            assert_eq!(hits.is_empty(), query == "w25.faa", "{}", case.context());
            case.check_formats(FORMATS);
        }
    }
    Case::new(
        "mask.faa",
        databases.name("rps_mini"),
        &["-comp_based_stats", "3", "-num_threads", "4"],
    )
    .check_formats(FORMATS);
}

/// A masked query: the search of a custom table, an archive or a Seq-annot does not count the
/// identities again (`rps_counts_again`), so a mixed call searches twice, and the records count on
/// the rows whichever search gives them.
#[test]
fn a_masked_query_has_the_identities_of_the_rows() {
    let databases = Databases::of(&["rps_mini"]);
    let case = Case::new("mask.faa", databases.name("rps_mini"), &["-lcase_masking"]);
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
    // The case holds an HSP that the two counts differ for: 190 on the rows, 130 in the
    // Seq-align (NCBI's `db.rps.mini.lcm.6` and `db.rps.of8.lcm`).
    let tk = expected
        .iter()
        .find(|hsp| {
            hsp.query_id.as_bytes() == b"tk_lc" && hsp.subject_id.as_bytes().ends_with(b"101")
        })
        .expect("the hit of tk_lc in CDD|101");
    assert_eq!(tk.num_ident, 190);
    let seqalign = String::from_utf8(case.cli("8", &[]).stdout).unwrap();
    let counts: Vec<usize> = seqalign
        .split("\"num_ident\"")
        .skip(1)
        .map(|rest| {
            let digits = rest.trim_start_matches(|c: char| !c.is_ascii_digit());
            let end = digits.find(|c: char| !c.is_ascii_digit()).unwrap();
            digits[..end].parse().unwrap()
        })
        .collect();
    assert_eq!(counts.len(), expected.len());
    assert_eq!(counts[tk.index], 130);
}

/// The records are the columns of the table and the statistics those of outfmt 5, with the
/// options that change the search space, the ids and the query's range.
#[test]
fn the_records_and_statistics_are_the_reports() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for db in ["rps_mini", "rps_mini3v"] {
        for options in [
            &[][..],
            &["-comp_based_stats", "0"],
            &["-searchsp", "1000000"],
            &["-dbsize", "5000000"],
            &["-parse_deflines"],
            &["-query_loc", "10-90"],
            &["-seg", "yes", "-use_sw_tback"],
        ] {
            let case = Case::new("q40.faa", databases.name(db), options);
            let context = case.context();
            let (records, search) = case.read();
            let query = case.query_path();
            let inputs = records.database(&case.db).named(&query, "ignored");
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
            let searched: Vec<usize> = outcome
                .query_stats
                .iter()
                .enumerate()
                .filter(|(_, stats)| stats.is_some())
                .map(|(query, _)| query)
                .collect();
            check_statistics(&context, &outcome, &xml, &searched);
        }
    }
}

/// A database of several volumes gives no query message, as NCBI's writes no warning there.
#[test]
fn several_volumes_give_no_query_messages() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for (db, some) in [("rps_mini", true), ("rps_mini3v", false)] {
        let case = Case::new("xoj.faa", databases.name(db), &["-comp_based_stats", "0"]);
        let (records, search) = case.read();
        let outcome = run_collect(&search, records.database(&case.db), &["6"]).unwrap();
        assert_eq!(!outcome.query_messages.is_empty(), some, "{db}");
        assert_eq!(!case.cli("6", &[]).stderr.is_empty(), some, "{db}");
    }
}

/// `-num_threads` changes nothing, 0 (a thread for each volume) included, twice in one process.
#[test]
fn the_threads_change_nothing() {
    let databases = Databases::of(&["rps_mini3v"]);
    let formats = ["6", "5", "11", "0"];
    let of = |threads: &'static str| {
        let options = ["-evalue", "1", "-num_threads", threads];
        let case = Case::new("q40.faa", databases.name("rps_mini3v"), &options);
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
                "{threads} {}",
                report.outfmt
            );
        }
        assert_eq!(other.hsps, one.hsps, "{threads}");
        assert_eq!(other.query_stats, one.query_stats, "{threads}");
    }
}

/// Two calls at the same time, and one after a call that failed, give what each gives alone.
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
    ];
    let call = |case: &Case| {
        let (records, search) = case.read();
        run_collect(&search, records.database(&case.db), &formats).unwrap()
    };
    let alone = [call(&cases[0]), call(&cases[1])];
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
    Case::new("mask.faa", databases.name("nosuch"), &[]).check_failure("6");
    same(&call(&cases[0]), &alone[0]);
}

/// Batches of one query each (`BATCH_SIZE=1`) against the whole search under the same variable,
/// in a child process, whose environment it is.
#[test]
fn the_batches_are_the_whole_search() {
    let child = command(std::env::current_exe().unwrap().to_str().unwrap())
        .envs([("BATCH_SIZE", "1"), (BATCHES_CHILD, "1")])
        .args([
            "library_rps::the_batches_child",
            "--exact",
            "--nocapture",
            "--test-threads",
            "1",
        ])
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
            for query in ["mask.faa", "xoj.faa", "q40.faa"] {
                check_batches(&Case::new(query, databases.name(db), options));
            }
        }
    }
    // Every batch checks the database's frequency ratios: the warning comes once.
    databases.remove("rps_mini.freq");
    check_batches(&Case::new("mask.faa", databases.name("rps_mini"), &[]));

    // The lines of an alias file's id list.
    let listed = Case::new(
        "../../db_search/delta/q_three.faa",
        tests("db_search/idlist/dt_sqff"),
        &["-evalue", "1e-10"],
    );
    check_batches(&listed);
    let lines = String::from_utf8(listed.cli("6", &[]).stderr).unwrap();
    assert!(lines.contains("is not a valid seqid string"), "{lines}");

    // A sequence file that the search meets at its first hit there, in a later batch.
    databases.remove("rps_mini3v.01.psq");
    let case = Case::new("q40.faa", databases.name("rps_mini3v"), &[]);
    let context = case.context();
    let error = case.check_failure("6");
    let (records, search) = case.read();
    let query = case.query_path();
    let inputs = records.database(&case.db).named(&query, "ignored");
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
fn check_batches(case: &Case) {
    let context = case.context();
    let (records, search) = case.read();
    let name = case.query_path();
    let inputs = records.database(&case.db).named(&name, "ignored");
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
    let case = Case::new("mask.faa", databases.name("rps_mini"), &[]);
    let (records, search) = case.read();
    let query = case.query_path();
    let inputs = records.database(&case.db).named(&query, "ignored");
    let directory = databases.0.join("out");
    let out = directory.join("report");
    let written = |write: &dyn Fn()| {
        std::fs::create_dir_all(&directory).unwrap();
        write();
        let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(&directory)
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
        std::fs::remove_dir_all(&directory).unwrap();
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

/// A database without frequency ratios is searched without composition-based statistics, with the
/// command line's warning, once also where a call searches twice; the cut and missing files are its
/// errors.
#[test]
fn an_incomplete_database_is_the_command_lines() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    databases.remove("rps_mini.freq");
    let case = Case::new("mask.faa", databases.name("rps_mini"), &[]);
    let warning = String::from_utf8(case.cli("6", &[]).stderr).unwrap();
    assert!(warning.contains("no freq ratios"), "{warning}");
    case.check_formats(&["0", "6 qseqid nident", "8", "5", "6"]);

    let case = Case::new("mask.faa", databases.name("rps_mini3v"), &[]);
    for file in ["rps_mini3v.01.loo", "rps_mini3v.01.rps"] {
        let path = databases.0.join(file);
        let whole = std::fs::read(&path).unwrap();
        std::fs::write(&path, &whole[..whole.len() / 2]).unwrap();
        case.check_failure("6");
        std::fs::write(&path, whole).unwrap();
    }
    databases.remove("rps_mini3v.01.rps");
    case.check_failure("6");
    Case::new("mask.faa", databases.name("nosuch"), &[]).check_failure("6");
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
    for (db, expected) in [("rps_mini", "no freq ratios"), ("rps_mini3v", "rps_mini3v")] {
        let case = Case::new("mask.faa", databases.name(db), &options);
        let cli = case.cli("6", &[]);
        let cli_log = taken();
        assert_eq!(cli.status.success(), db == "rps_mini");
        assert!(cli_log.contains(expected), "{db}: {cli_log}");
        let (records, search) = case.read();
        let query = case.query_path();
        let inputs = records.database(&case.db).named(&query, "ignored");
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
    let listed = Case::new(
        "../../db_search/delta/q_serpin.faa",
        tests("db_search/idlist/dt_sqff"),
        &["-evalue", "1e-10"],
    );
    for case in [&mini, &volumes, &listed] {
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

    // An error leaves the session usable.
    let mut session = volumes.session();
    let file = databases.0.join("rps_mini3v.01.rps");
    let bytes = std::fs::read(&file).unwrap();
    std::fs::remove_file(&file).unwrap();
    for _ in 0..2 {
        let (records, search) = volumes.read();
        let inputs = records.database(&volumes.db);
        let alone = run_collect_written(&search, inputs, &["6"]).err().unwrap();
        let failed = session.run_collect_written(records.queries(), &["6"]);
        let failed = failed.err().unwrap();
        assert_eq!(failed.error.to_string(), alone.error.to_string());
        assert_eq!(failed.diagnostics, alone.diagnostics);
        assert!(failed.reports[0].bytes == alone.reports[0].bytes);
    }
    std::fs::write(&file, bytes).unwrap();
    volumes.check_session(&mut session, &["6"]);

    let missing = Case::new("mask.faa", databases.name("nosuch"), &[]);
    let search = missing.read().1;
    let mut diagnostics = Vec::new();
    let error = open_session(&search, &missing.db, &mut diagnostics).unwrap_err();
    let alone = missing.check_failure("6");
    assert_eq!(error.to_string(), alone.to_string());
}

/// What the program does not take fails with the command line's words, or the library's own where
/// the command line has no such input.
#[test]
fn the_inputs_and_options_of_other_programs_are_refused() {
    let databases = Databases::of(&["rps_mini"]);
    let case = Case::new("mask.faa", databases.name("rps_mini"), &[]);
    let (records, search) = case.read();
    let query = case.query_path();

    // Subject records: the program has no `-subject`.
    let inputs = records.inputs().named(&query, &query);
    let error = run_collect(&search, inputs, &["6"]).unwrap_err();
    let cli = losat_as_here()
        .args([case.program.name(), "-query", &query, "-subject", &query])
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
        let case = Case::new("mask.faa", databases.name("rps_mini"), options);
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
    let file = Path::new(&query);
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
/// outside the range has its own OID and its own id (#2709; NCBI writes `Unknown` for it: its
/// `rpsblast` 2.17.0 on this laptop, 2027-01-01, with the alias `fo3rps3v` and `-evalue 10`, has
/// the ids `Unknown` and `gnl|CDD|103`; on the whole database `rps_mini3v`, `gnl|CDD|102` and
/// `gnl|CDD|103`, which are LOSAT's).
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
}

/// The rows of the subjects (`Inputs::subject_rows`) are those of outfmt 0's description table.
#[test]
fn the_subject_rows_are_the_description_table() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for db in ["rps_mini", "rps_mini3v"] {
        let case = Case::new("q40.faa", databases.name(db), &["-evalue", "0.01"]);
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
/// Seq-align's, which a masked query's reports count again (`rps_counts_again`).
#[test]
fn a_subject_row_does_not_depend_on_the_formats() {
    let databases = Databases::of(&["rps_mini", "rps_mini3v"]);
    for db in ["rps_mini", "rps_mini3v"] {
        let case = Case::new("mask.faa", databases.name(db), &["-lcase_masking"]);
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
        // 130 identities in the Seq-align, 190 on the rows
        // (`a_masked_query_has_the_identities_of_the_rows`).
        let (row, hsp) = expected
            .iter()
            .zip(
                outcome
                    .queries()
                    .flat_map(|query| query.subjects())
                    .map(|subject| &subject.hsps[0]),
            )
            .find(|(_, hsp)| {
                hsp.query_id.as_bytes() == b"tk_lc" && hsp.subject_id.as_bytes().ends_with(b"101")
            })
            .expect("the hit of tk_lc in CDD|101");
        assert_eq!(hsp.num_ident, 190);
        let percent = 130.0 * 100.0 / hsp.length as f64;
        assert!((row.percent_identity - percent).abs() < 1e-9, "{row:?}");
    }
}
