//! `LOSAT_X_PSIARCH` (`BlastpApp::search_cuts` and `BlastpArgs::archive_joins`,
//! `src/algorithm/blastp/args.rs`) through the library API (`run_collect`) and the grouping that
//! the Web adapter reads (`web_adapter::psiblast_search_cuts`). With the switch on (the default),
//! psiblast's archive (outfmt 11) after a format that cuts a copy of the hit lists after the
//! round's PSSM joins that format's search, which keeps the lists before the cut for it
//! (`report_prep::UncutLists`), where the options' rule holds (one round, no PSSM file, no
//! `-phi_pattern`, not `-subject` with a PSSM query; after a pairwise first format too, with the
//! formatting options whose handler warnings differ by format, as the archive saves those of
//! `-outfmt 11` alone); with `LOSAT_X_PSIARCH=0`, and where the rule does not hold, the archive
//! has a search of its own.
//!
//! The properties under test: the grouping follows the rule (so the joined search runs where it
//! holds, `LOSAT_X_REACH` records its side), and every part of the call's outcome (the reports,
//! the hit records, the rounds, the statistics, the diagnostics) is the same under both settings,
//! on both sides of the rule (one round and three), with `-line_length` after formats 0 and 6,
//! `-sorthits` after format 2 and `-sorthsps` after format 4, where the cut drops subjects
//! (`-max_target_seqs 2`: the archive holds more alignments than the table), and with a query
//! whose reader posts the first format writes. The switch is read at each call,
//! so each setting runs in a child process of this test binary (`child_outcomes`, as
//! `run_local_blastp_blocks.rs` runs its settings): the suite's process never changes its
//! environment.

use std::path::Path;
use std::process::Command;

use losat::api::{read_inputs, run, run_collect, validate, Inputs, Outcome, Program};
use losat::web_adapter::{psiblast_search_cuts, try_parse_cli, Commands};

mod reach_support;
mod temp_support;
use reach_support::Reach;
use temp_support::{unique_dir, TempPath};

const SWITCH: &str = "LOSAT_X_PSIARCH";
const CHILD: &str = "PSIARCH_JOIN_CHILD";
/// The call that `child_reach` makes (`REACH_CALLS`).
const REACH_CALL: &str = "PSIARCH_REACH_CALL";
/// The label of the environment that `child_rounds` runs in (`ROUNDS_ENVS`): it runs the cases
/// of `ROUNDS` that list it.
const ROUNDS_ENV: &str = "PSIARCH_ROUNDS_ENV";
const QUERY: &str = "tests/fasta/psiblast/ps5_pk.faa";
const DATABASE: &str = "tests/db_search/paja";
/// The options of the cases besides the rounds, and the formats searched with each.
const CASE_OPTIONS: [(&[&str], &[&[&str]]); 4] = [
    (
        &[],
        &[&["6", "11"], &["0", "6", "7", "11"], &["7", "11", "0"]],
    ),
    (&["-line_length", "80"], &[&["0", "11"], &["6", "11"]]),
    (&["-sorthits", "1"], &[&["2", "11"]]),
    (&["-sorthsps", "1"], &[&["4", "6", "11"]]),
];
const ITERATIONS: [&str; 2] = ["1", "3"];
/// The options whose grouping each child writes, with `CUT_LISTS` (`cuts<o>-<n>`).
const CUT_OPTIONS: [&[&str]; 3] = [&[], &["-num_iterations", "3"], &["-line_length", "80"]];
const CUT_LISTS: [&[i32]; 4] = [&[6, 11], &[11, 6], &[6, 11, 18], &[0, 11]];
/// The calls of `child_reach`: a call where the rule holds and one where it does not.
/// With the sides (`LOSAT_X_REACH`) of the switch's decision that each takes (N6): the joined
/// search, and whether the archive's own search runs besides it. Form 1 of the check's table
/// (`archive_reads`): a database without parsed Seq-ids, whose PSSM reads each subject from its
/// own blob.
const REACH_CALLS: [(&str, &str, (bool, bool)); 2] = [
    ("joined", "1", (true, false)),
    ("rounds", "3", (true, false)),
];

/// The cases of the rounds after the first (`child_rounds`): where the archive's own run may or
/// may not differ from the shared search, and where it fails on its own.
struct Rounds {
    name: &'static str,
    /// The database (`Some`) or the subject file (`None`, with `subject`).
    database: Option<&'static str>,
    subject: Option<&'static str>,
    query: &'static str,
    options: &'static [&'static str],
    formats: &'static [&'static str],
    /// The call ends with the archive's error (`-subject`'s second round).
    fails: bool,
    /// The environments of `ROUNDS_ENVS` that run it.
    envs: &'static [&'static str],
    /// The sides of the switch's decision (`LOSAT_X_REACH`) in its first environment: the joined
    /// search, and whether the archive's own search runs besides it (the check of `archive_reads`
    /// says "may differ").
    reach: (bool, bool),
}

/// The cases of the rounds after the first. F1 (`tests/db_search/ids/pweak_r_v5`,
/// `-max_target_seqs 1`): the sequence at OID 6 falls beyond the cut, and the PSSM reads it by its
/// own id with the prefetch and as a weak match of OID 7's without it (NCBI's outfmt 6 prefetches
/// by default, its archive does not), so the archive's own run differs from the shared search at
/// round 1's boundary (`ArchiveReads::boundary` says "may differ", N2(a)); E6's `-subject` search
/// at three rounds, whose archive fails in round 2 (no read to check); the forms of the check's
/// table that must stay one search (N1c, N6: parsed ids, taxids, the taxdb present or absent, a
/// seqid list); and the inputs that must rerun the archive (N2b: another holder of the id; N2d:
/// a load that posts).
const ROUNDS: [Rounds; 12] = [
    Rounds {
        name: "f1_6_11",
        database: Some("tests/db_search/ids/pweak_r_v5"),
        subject: None,
        query: "tests/db_search/ids/pweak_r_q3.faa",
        options: &["-num_iterations", "2", "-max_target_seqs", "1"],
        formats: &["6", "11"],
        fails: false,
        envs: &["pf0", "pf1000"],
        reach: (true, true),
    },
    Rounds {
        name: "f1_7_11",
        database: Some("tests/db_search/ids/pweak_r_v5"),
        subject: None,
        query: "tests/db_search/ids/pweak_r_q3.faa",
        options: &["-num_iterations", "2", "-max_target_seqs", "1"],
        formats: &["7", "11"],
        fails: false,
        envs: &["pf0", "pf1000"],
        reach: (true, true),
    },
    Rounds {
        name: "f1_6_11_it3",
        database: Some("tests/db_search/ids/pweak_r_v5"),
        subject: None,
        query: "tests/db_search/ids/pweak_r_q3.faa",
        options: &["-num_iterations", "3", "-max_target_seqs", "1"],
        formats: &["6", "11"],
        fails: false,
        envs: &["pf0", "pf1000"],
        reach: (true, true),
    },
    Rounds {
        name: "subject3",
        database: None,
        subject: Some("tests/fasta/PajaWSV.faa"),
        query: "tests/fasta/psiblast/tk.faa",
        options: &["-num_iterations", "3"],
        formats: &["0", "6", "7", "11"],
        fails: true,
        envs: &["pf0", "pf1000"],
        reach: (true, false),
    },
    // Form 2 (`-parse_seqids`, no taxids): N2b's first database alone.
    Rounds {
        name: "form2",
        database: Some("tests/db_search/hr2/aH2"),
        subject: None,
        query: "tests/db_search/hr2/d5_qS.faa",
        options: &["-evalue", "10", "-num_iterations", "2"],
        formats: &["6", "11"],
        fails: false,
        envs: &["plain"],
        reach: (true, false),
    },
    // N1c, forms 4 and 3: `-parse_seqids` with taxids, the taxdb absent and present.
    Rounds {
        name: "n1c_taxdb_absent",
        database: Some("tests/db_search/taxfilter/tfp"),
        subject: None,
        query: "tests/db_search/taxfilter/q.faa",
        options: &["-num_iterations", "2"],
        formats: &["6", "11"],
        fails: false,
        envs: &["plain"],
        reach: (true, false),
    },
    Rounds {
        name: "n1c_taxdb_good",
        database: Some("tests/db_search/taxfilter/tfp"),
        subject: None,
        query: "tests/db_search/taxfilter/q.faa",
        options: &["-num_iterations", "2"],
        formats: &["6", "11"],
        fails: false,
        envs: &["taxdb"],
        reach: (true, false),
    },
    Rounds {
        name: "n1c_seqidlist",
        database: Some("tests/db_search/taxfilter/tfp"),
        subject: None,
        query: "tests/db_search/taxfilter/q.faa",
        options: &[
            "-num_iterations",
            "2",
            "-seqidlist",
            "tests/db_search/seqidlist/sl_ff.txt",
        ],
        formats: &["6", "11"],
        fails: false,
        envs: &["plain"],
        reach: (true, false),
    },
    // N2b: a database list whose volumes hold the same id (another holder: the lookup gives
    // another sequence first).
    Rounds {
        name: "n2b_two_databases",
        database: Some("tests/db_search/hr2/aH2 tests/db_search/multidb/pP"),
        subject: None,
        query: "tests/db_search/hr2/d5_qS.faa",
        options: &["-evalue", "10", "-num_iterations", "2"],
        formats: &["6", "11"],
        fails: false,
        envs: &["plain"],
        reach: (true, true),
    },
    // N2d: a load that posts a text (a taxonomy database whose opening or lookups write one).
    Rounds {
        name: "n2d_open_count",
        database: Some("tests/db_search/ids/prd_np"),
        subject: None,
        query: "tests/db_search/ids/prd_q.faa",
        options: &["-num_iterations", "2"],
        formats: &["6", "11"],
        fails: false,
        envs: &["count_larger_pf0"],
        reach: (true, true),
    },
    Rounds {
        name: "n2d_offset_last",
        database: Some("tests/db_search/ids/prd_ax"),
        subject: None,
        query: "tests/db_search/ids/prd_q.faa",
        options: &["-num_iterations", "2"],
        formats: &["6", "11"],
        fails: false,
        envs: &["lastoff_pf0"],
        reach: (true, true),
    },
    // PHI-BLAST: the rule refuses, so the archive has its own search.
    Rounds {
        name: "phi",
        database: Some("tests/db_search/taxfilter/tfp"),
        subject: None,
        query: "tests/db_search/aliaskeys/q_hba_long.faa",
        options: &[
            "-phi_pattern",
            "tests/fixtures/phi/gkvg.pat",
            "-max_target_seqs",
            "1",
        ],
        formats: &["6", "11"],
        fails: false,
        envs: &["plain"],
        reach: (false, true),
    },
];

/// The environments `child_rounds` runs in: the reader's prefetch limit that the frozen rows of F1
/// set (`db.id.wkb.ps.r.i2.m1.pf0.6` and `.pf1000.6`; with it unset LOSAT refuses F1, as it cannot
/// order NCBI's loads): one-by-one reads, and the prefetch of every report; and the environments
/// of the taxonomy database's cases.
const ROUNDS_ENVS: [(&str, &[(&str, &str)]); 6] = [
    ("pf0", &[("PRE_FETCH_SEQS_LIMIT", "0")]),
    ("pf1000", &[("PRE_FETCH_SEQS_LIMIT", "1000")]),
    ("plain", &[]),
    ("taxdb", &[("BLASTDB", "tests/seqdb/taxdb/good")]),
    (
        "count_larger_pf0",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "0"),
            ("BLASTDB", "tests/seqdb/taxdb/count_larger"),
        ],
    ),
    (
        "lastoff_pf0",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "0"),
            ("BLASTDB", "tests/seqdb/taxdb/offset_last_past_end"),
        ],
    ),
];

/// The query of `QUERY` with a hyphen and a digit in its sequence: posts of the reader that the
/// first format of a search writes once and the archive keeps of its queries.
fn query_with_posts() -> Vec<u8> {
    let text = std::fs::read(QUERY).unwrap();
    let line = text.iter().position(|&b| b == b'\n').unwrap() + 1;
    let mut posted = text[..line].to_vec();
    posted.extend_from_slice(b"M-1");
    posted.extend_from_slice(&text[line..]);
    posted
}

/// One case of the test: its name, the query, the rounds, the other options and the formats.
struct Case {
    context: String,
    query: Vec<u8>,
    iterations: &'static str,
    options: &'static [&'static str],
    formats: &'static [&'static str],
}

fn cases() -> Vec<Case> {
    let mut cases = Vec::new();
    for (query, name) in [
        (std::fs::read(QUERY).unwrap(), "plain"),
        (query_with_posts(), "with posts"),
    ] {
        for iterations in ITERATIONS {
            for (options, format_lists) in CASE_OPTIONS {
                for &formats in format_lists {
                    cases.push(Case {
                        context: format!(
                            "{name}, -num_iterations {iterations} {options:?}, {formats:?}"
                        ),
                        query: query.clone(),
                        iterations,
                        options,
                        formats,
                    });
                }
            }
        }
    }
    cases
}

fn outcome(query: &[u8], iterations: &str, options: &[&str], formats: &[&str]) -> Outcome {
    let mut argv = vec![
        "-num_iterations",
        iterations,
        "-inclusion_ethresh",
        "5",
        "-max_target_seqs",
        "2",
    ];
    argv.extend_from_slice(options);
    let search = validate(Program::Psiblast, &argv).unwrap();
    let (records, _) = read_inputs(&search, query, b"").unwrap();
    let inputs = Inputs::database(&records, DATABASE).named(QUERY, "ignored");
    run_collect(&search, inputs, formats).unwrap()
}

/// psiblast's arguments of a search of `QUERY` in `DATABASE` with `options`, as the Web adapter
/// parses its argv.
fn command(options: &[&str]) -> Commands {
    let argv = ["losat", "psiblast", "-query", QUERY, "-db", DATABASE]
        .into_iter()
        .chain(options.iter().copied());
    try_parse_cli(argv, None).expect("psiblast's argv").command
}

/// The files that the child process of one setting wrote (`child_outcomes`, `child_reach`).
struct Child {
    dir: TempPath,
}

impl Child {
    /// Runs the test `test` (`child_outcomes` or `child_reach`) in a child process of this test
    /// binary, with no `LOSAT_` variable of this process but `LOSAT_X_PSIARCH` set to `switch`
    /// (`None`: unset) and the variables `vars`.
    fn run(label: &str, test: &str, switch: Option<&str>, vars: &[(&str, &str)]) -> Child {
        let dir = unique_dir(&format!("psiarch_join_{label}"));
        let mut command = Command::new(std::env::current_exe().expect("test binary"));
        for (name, _) in std::env::vars_os() {
            let text = name.to_string_lossy();
            // The variables that change what the reader prefetches or how it batches
            // (`tests/library_api.rs` skips on them too): each case sets what it needs.
            if text.starts_with("LOSAT_")
                || text.starts_with("NCBI")
                || matches!(&*text, "PRE_FETCH_SEQS_LIMIT" | "BATCH_SIZE" | "BLASTDB")
                || name == CHILD
                || name == REACH_CALL
                || name == ROUNDS_ENV
            {
                command.env_remove(name);
            }
        }
        if let Some(value) = switch {
            command.env(SWITCH, value);
        }
        command.envs(vars.iter().copied());
        let output = command
            .args([
                child_test_name(test).as_str(),
                "--exact",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(CHILD, dir.path())
            .output()
            .expect("run the child");
        assert!(
            output.status.success(),
            "child {label} failed: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            dir.join("done").exists(),
            "child {label} did not search: {}",
            String::from_utf8_lossy(&output.stdout)
        );
        Child { dir }
    }

    fn file(&self, name: &str) -> Vec<u8> {
        std::fs::read(self.dir.join(name)).unwrap_or_else(|error| panic!("{name}: {error}"))
    }

    fn text(&self, name: &str) -> String {
        String::from_utf8_lossy(&self.file(name)).into_owned()
    }
}

fn child_test_name(test: &str) -> String {
    match module_path!().split_once("::") {
        Some((_, path)) => format!("{path}::{test}"),
        None => test.to_string(),
    }
}

/// The calls of one child process (`CHILD` holds the directory to write to): the grouping of each
/// of `CUT_LISTS` with each of `CUT_OPTIONS` (`cuts<o>-<n>`), and of each case (`case<n>-`) the
/// reports (`report<i>`), the diagnostics and the rest of the outcome (`rest`, its `Debug` text);
/// without `CHILD` it does nothing.
#[test]
fn child_outcomes() {
    let Some(dir) = std::env::var_os(CHILD) else {
        return;
    };
    let dir = Path::new(&dir);
    let write = |name: &str, bytes: &[u8]| std::fs::write(dir.join(name), bytes).expect(name);
    for (option_index, options) in CUT_OPTIONS.into_iter().enumerate() {
        let command = command(options);
        for (index, numbers) in CUT_LISTS.into_iter().enumerate() {
            write(
                &format!("cuts{option_index}-{index}"),
                format!("{:?}", psiblast_search_cuts(&command, numbers)).as_bytes(),
            );
        }
    }
    for (index, case) in cases().into_iter().enumerate() {
        let outcome = outcome(&case.query, case.iterations, case.options, case.formats);
        assert_eq!(outcome.reports.len(), case.formats.len());
        for (report_index, report) in outcome.reports.iter().enumerate() {
            write(&format!("case{index}-report{report_index}"), &report.bytes);
        }
        write(&format!("case{index}-diagnostics"), &outcome.diagnostics);
        let rest = format!(
            "{:?}\n{:?}\n{:?}\n",
            outcome.hsps, outcome.rounds, outcome.query_stats
        );
        write(&format!("case{index}-rest"), rest.as_bytes());
    }
    write("done", b"");
}

/// One call of `ROUNDS`: the reports (`<name>-report<i>`; of a call that fails, what the writers
/// hold), the diagnostics, the error text (`<name>-error`, empty without one) and, of a call that
/// succeeds, the rest of the outcome (`<name>-rest`).
fn rounds_call(dir: &Path, case: &Rounds) {
    let write = |name: &str, bytes: &[u8]| {
        std::fs::write(dir.join(format!("{}-{name}", case.name)), bytes).expect(name)
    };
    let search = validate(Program::Psiblast, case.options).unwrap();
    let subject = case
        .subject
        .map(|path| std::fs::read(path).unwrap())
        .unwrap_or_default();
    let (records, subjects) =
        read_inputs(&search, &std::fs::read(case.query).unwrap(), &subject).unwrap();
    let inputs = match case.database {
        Some(database) => Inputs::database(&records, database).named(case.query, "ignored"),
        None => Inputs::new(&records, &subjects).named(case.query, case.subject.unwrap()),
    };
    // `run` with `Vec` writers keeps the bytes of a call that fails.
    let mut writers: Vec<Vec<u8>> = case.formats.iter().map(|_| Vec::new()).collect();
    let mut diagnostics = Vec::new();
    let result = {
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = case
            .formats
            .iter()
            .copied()
            .zip(writers.iter_mut())
            .map(|(outfmt, writer)| (outfmt, writer as &mut (dyn std::io::Write + Send)))
            .collect();
        run(&search, inputs, &mut reports, &mut diagnostics)
    };
    match (&result, case.fails) {
        (Err(error), true) => write("error", error.to_string().as_bytes()),
        (Ok(()), false) => write("error", b""),
        _ => panic!("{}: {result:?}", case.name),
    }
    for (index, bytes) in writers.iter().enumerate() {
        write(&format!("report{index}"), bytes);
    }
    write("diagnostics", &diagnostics);
    if !case.fails {
        // `run_collect` gathers the same call with its own rerun, and the records of the search.
        let outcome = run_collect(&search, inputs, case.formats)
            .unwrap_or_else(|error| panic!("{}: {error}", case.name));
        assert_eq!(outcome.reports.len(), case.formats.len());
        for (index, report) in outcome.reports.iter().enumerate() {
            write(&format!("collect-report{index}"), &report.bytes);
        }
        write("collect-diagnostics", &outcome.diagnostics);
        let rest = format!(
            "{:?}\n{:?}\n{:?}\n",
            outcome.hsps, outcome.rounds, outcome.query_stats
        );
        write("rest", rest.as_bytes());
    }
}

/// The calls of `ROUNDS` in one child process (`CHILD` holds the directory to write to); without
/// `CHILD` it does nothing.
#[test]
fn child_rounds() {
    let Some(dir) = std::env::var_os(CHILD) else {
        return;
    };
    let label = std::env::var(ROUNDS_ENV).expect("the label of the environment");
    for case in ROUNDS
        .iter()
        .filter(|case| case.envs.contains(&label.as_str()))
    {
        rounds_call(Path::new(&dir), case);
    }
    std::fs::write(Path::new(&dir).join("done"), b"").expect("done");
}

/// The call of `REACH_CALL` (one of `REACH_CALLS`: outfmt 6 and the archive at its rounds), then
/// the sides that the conditional switches took, into `LOSAT_X_REACH`'s directory
/// (`losat::write_reach_report`, as the command line writes them at its end); without `CHILD` and
/// `REACH_CALL` it does nothing.
#[test]
fn child_reach() {
    let (Some(dir), Some(call)) = (std::env::var_os(CHILD), std::env::var_os(REACH_CALL)) else {
        return;
    };
    if let Some(case) = ROUNDS.iter().find(|case| *case.name == *call) {
        rounds_call(Path::new(&dir), case);
        losat::write_reach_report();
        std::fs::write(Path::new(&dir).join("done"), b"").expect("done");
        return;
    }
    let (_, iterations, _) = REACH_CALLS
        .into_iter()
        .find(|(name, ..)| *name == call)
        .expect("a call of REACH_CALLS");
    let query = std::fs::read(QUERY).unwrap();
    let outcome = outcome(&query, iterations, &[], &["6", "11"]);
    assert_eq!(outcome.reports.len(), 2);
    losat::write_reach_report();
    std::fs::write(Path::new(&dir).join("done"), b"").expect("done");
}

#[test]
fn the_archive_joining_a_search_changes_no_output() {
    use losat::web_adapter::ListCut::{AfterPssm as After, Uncut};
    let joined = Child::run("joined", "child_outcomes", None, &[]);
    let own = Child::run("own", "child_outcomes", Some("0"), &[]);
    // The default joins the archive to the search of the format before it where the options'
    // rule holds; `=0` does not.
    let cuts =
        |child: &Child, options: usize, list: usize| child.text(&format!("cuts{options}-{list}"));
    let after_after = format!("{:?}", [After, After]);
    let after_uncut = format!("{:?}", [After, Uncut]);
    let uncut_after = format!("{:?}", [Uncut, After]);
    let with_organisms = format!("{:?}", [After, Uncut, Uncut]);
    for options in 0..CUT_OPTIONS.len() {
        assert_eq!(
            cuts(&own, options, 0),
            after_uncut,
            "=0 {:?}",
            CUT_OPTIONS[options]
        );
        assert_eq!(
            cuts(&own, options, 3),
            after_uncut,
            "=0 {:?}",
            CUT_OPTIONS[options]
        );
        // The archive first, or with the organism report: its own search either way.
        for child in [&joined, &own] {
            assert_eq!(cuts(child, options, 1), uncut_after);
            assert_eq!(cuts(child, options, 2), with_organisms);
        }
    }
    // One round: joined after format 6 and after format 0.
    assert_eq!(cuts(&joined, 0, 0), after_after);
    assert_eq!(cuts(&joined, 0, 3), after_after);
    // Rounds after the first: the archive joins too, and stops where its own run may differ
    // (Q-PSIARCH-ROUNDS=A, `api::archive_rerun`).
    assert_eq!(cuts(&joined, 1, 0), after_after);
    assert_eq!(cuts(&joined, 1, 3), after_after);
    // `-line_length`: joined after format 6 and after format 0, whose handler lines are not the
    // archive's (it saves those of `-outfmt 11` alone).
    assert_eq!(cuts(&joined, 2, 0), after_after);
    assert_eq!(cuts(&joined, 2, 3), after_after);
    for (index, case) in cases().into_iter().enumerate() {
        let context = &case.context;
        for (report_index, outfmt) in case.formats.iter().enumerate() {
            let name = format!("case{index}-report{report_index}");
            assert!(
                joined.file(&name) == own.file(&name),
                "{context}: -outfmt {outfmt}"
            );
        }
        let name = format!("case{index}-diagnostics");
        assert_eq!(
            joined.text(&name),
            own.text(&name),
            "{context}: diagnostics"
        );
        let name = format!("case{index}-rest");
        assert!(
            joined.file(&name) == own.file(&name),
            "{context}: hit records, rounds and statistics"
        );
        // The cut drops subjects: the archive (its lists before the cut) holds more alignments
        // than the table of outfmt 6 (its rows after the cut), so a joined archive written from
        // the cut lists would differ from its own search's.
        if case.iterations == "1" && case.formats == ["6", "11"] {
            let table = joined.file(&format!("case{index}-report0"));
            let archive = String::from_utf8_lossy(&joined.file(&format!("case{index}-report1")))
                .matches("denseg")
                .count();
            let rows = table
                .split(|&b| b == b'\n')
                .filter(|row| !row.is_empty())
                .count();
            assert!(
                archive > rows,
                "{context}: {archive} alignments, {rows} rows"
            );
        }
    }
}

// The sides of the switch's decision (`LOSAT_X_REACH`): a call whose options keep the rule takes
// the joined search, and the archive's own search too where the check of the PSSM's reads at a
// round's boundary says "may differ" (`ArchiveReads::boundary`); `=0` records nothing.
// N6: the forms of the check's table that say "same" (a database without parsed Seq-ids,
// `-parse_seqids` with and without taxids, the taxonomy database present and absent, a list of
// seqids) search once, and so does the `-subject` search whose archive fails alone; F1 and the
// cases of another holder and of a load that posts take the archive's own search besides; PHI-BLAST
// takes its own search only.
// Their reports are those of `=0` (`the_archive_joining_a_search_changes_no_output`, whose cases
// make these calls, and `the_archive_of_rounds_writes_the_bytes_of_its_own_run`).
#[test]
fn the_join_runs_where_the_rule_holds() {
    let mut calls: Vec<(String, (bool, bool), &str, Vec<(&str, &str)>)> = Vec::new();
    for (call, _, sides) in REACH_CALLS {
        calls.push((call.to_string(), sides, "", Vec::new()));
    }
    for case in &ROUNDS {
        let label = case.envs[0];
        let vars = ROUNDS_ENVS
            .iter()
            .find(|(name, _)| *name == label)
            .unwrap()
            .1;
        calls.push((case.name.to_string(), case.reach, label, vars.to_vec()));
    }
    for (call, sides, label, vars) in &calls {
        for switch in [None, Some("0")] {
            let reach = Reach::new(&format!("psiarch-{call}"));
            let mut env = vars.clone();
            env.extend([
                reach.var(),
                (REACH_CALL, call.as_str()),
                (ROUNDS_ENV, label),
            ]);
            Child::run(&format!("reach_{call}"), "child_reach", switch, &env);
            assert_eq!(
                reach.sides(SWITCH),
                if switch.is_some() {
                    (false, false)
                } else {
                    *sides
                },
                "{call}, LOSAT_X_PSIARCH={switch:?}"
            );
        }
    }
}

// The archive of a search of rounds shares the search of the format before it and writes the bytes
// of its own run (Q-PSIARCH-ROUNDS=A): every report, the diagnostics, the hit records, the rounds
// and the statistics are those of `LOSAT_X_PSIARCH=0`, where the archive's own run may differ from
// the shared search (F1: the PSSM reads a sequence beyond the cut by its own id with the prefetch
// of outfmt 6, and as a weak match of another without it) and where it fails on its own (E6's `-subject` search: the call's error is the archive's, after the other
// formats are whole).
#[test]
fn the_archive_of_rounds_writes_the_bytes_of_its_own_run() {
    for (label, vars) in ROUNDS_ENVS {
        let vars: Vec<(&str, &str)> = vars.iter().copied().chain([(ROUNDS_ENV, label)]).collect();
        let joined = Child::run(&format!("rounds_{label}"), "child_rounds", None, &vars);
        let own = Child::run(
            &format!("rounds_{label}_own"),
            "child_rounds",
            Some("0"),
            &vars,
        );
        for case in ROUNDS.iter().filter(|case| case.envs.contains(&label)) {
            let context = format!("{}, {label}", case.name);
            for (index, outfmt) in case.formats.iter().enumerate() {
                let name = format!("{}-report{index}", case.name);
                let (joined_bytes, own_bytes) = (joined.file(&name), own.file(&name));
                assert!(
                    joined_bytes == own_bytes,
                    "{context}: -outfmt {outfmt}: {} bytes joined, {} own, first difference at {:?}",
                    joined_bytes.len(),
                    own_bytes.len(),
                    joined_bytes.iter().zip(&own_bytes).position(|(a, b)| a != b)
                );
                assert!(
                    !joined.file(&name).is_empty(),
                    "{context}: -outfmt {outfmt}"
                );
            }
            for part in ["diagnostics", "error"] {
                let name = format!("{}-{part}", case.name);
                assert_eq!(joined.text(&name), own.text(&name), "{context}: {part}");
            }
            if !case.fails {
                for (index, outfmt) in case.formats.iter().enumerate() {
                    let name = format!("{}-collect-report{index}", case.name);
                    assert!(
                        joined.file(&name) == own.file(&name),
                        "{context}: -outfmt {outfmt} collected"
                    );
                    // `run` and `run_collect` write the same bytes.
                    assert!(
                        joined.file(&name) == joined.file(&format!("{}-report{index}", case.name)),
                        "{context}: -outfmt {outfmt} run and collected"
                    );
                }
                let name = format!("{}-collect-diagnostics", case.name);
                assert_eq!(joined.text(&name), own.text(&name), "{context}: collected");
            }
            if case.fails {
                // The archive's own error, after the other formats' bytes (in today's order).
                let error = joined.text(&format!("{}-error", case.name));
                assert!(error.contains("Empty reference for"), "{context}: {error}");
            } else {
                let name = format!("{}-rest", case.name);
                assert!(
                    joined.file(&name) == own.file(&name),
                    "{context}: hit records, rounds and statistics"
                );
            }
        }
    }
}
