//! `LOSAT_X_PSIARCH` (`BlastpApp::search_cuts`, `src/algorithm/blastp/args.rs`) through the
//! library API (`run_collect`) and the grouping that the Web adapter reads
//! (`web_adapter::psiblast_search_cuts`). With the switch on (the default), psiblast's archive
//! (outfmt 11) after a format that cuts a copy of the hit lists after the round's PSSM joins that
//! format's search, which keeps the lists before the cut for it (`report_prep::UncutLists`); with
//! `LOSAT_X_PSIARCH=0` the archive has a search of its own.
//!
//! The property under test: the grouping differs (so the joined search runs), and every part of
//! the call's outcome (the reports, the hit records, the rounds, the statistics, the diagnostics)
//! is the same under both settings, at one round and at three, where the cut drops subjects
//! (`-max_target_seqs 2`), and with a query whose reader posts the first format writes. The switch
//! is read at each call, so each setting runs in a child process of this test binary
//! (`child_outcomes`, as `run_local_blastp_blocks.rs` runs its settings): the suite's process
//! never changes its environment.

use std::path::Path;
use std::process::Command;

use losat::api::{read_inputs, run_collect, validate, Inputs, Outcome, Program};
use losat::web_adapter::psiblast_search_cuts;

mod temp_support;
use temp_support::{unique_dir, TempPath};

const SWITCH: &str = "LOSAT_X_PSIARCH";
const CHILD: &str = "PSIARCH_JOIN_CHILD";
const QUERY: &str = "tests/fasta/psiblast/ps5_pk.faa";
const DATABASE: &str = "tests/db_search/paja";
const ITERATIONS: [&str; 2] = ["1", "3"];
const FORMATS: [&[&str]; 3] = [&["6", "11"], &["0", "6", "7", "11"], &["7", "11", "0"]];
/// The format lists whose grouping each child writes (`cuts<n>`).
const CUT_LISTS: [&[i32]; 3] = [&[6, 11], &[11, 6], &[6, 11, 18]];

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

/// Each case of the test: its name and the query, the rounds and the formats.
fn cases() -> Vec<(String, Vec<u8>, &'static str, &'static [&'static str])> {
    let mut cases = Vec::new();
    for (query, name) in [
        (std::fs::read(QUERY).unwrap(), "plain"),
        (query_with_posts(), "with posts"),
    ] {
        for iterations in ITERATIONS {
            for formats in FORMATS {
                let context = format!("{name}, -num_iterations {iterations}, {formats:?}");
                cases.push((context, query.clone(), iterations, formats));
            }
        }
    }
    cases
}

fn outcome(query: &[u8], iterations: &str, formats: &[&str]) -> Outcome {
    let options = [
        "-num_iterations",
        iterations,
        "-inclusion_ethresh",
        "5",
        "-max_target_seqs",
        "2",
    ];
    let search = validate(Program::Psiblast, &options).unwrap();
    let (records, _) = read_inputs(&search, query, b"").unwrap();
    let inputs = Inputs::database(&records, DATABASE).named(QUERY, "ignored");
    run_collect(&search, inputs, formats).unwrap()
}

/// The files that the child process of one setting wrote (`child_outcomes`).
struct Child {
    dir: TempPath,
}

impl Child {
    /// Runs `child_outcomes` in a child process of this test binary, with no `LOSAT_` variable of
    /// this process but `LOSAT_X_PSIARCH` set to `switch` (`None`: unset).
    fn run(label: &str, switch: Option<&str>) -> Child {
        let dir = unique_dir(&format!("psiarch_join_{label}"));
        let mut command = Command::new(std::env::current_exe().expect("test binary"));
        for (name, _) in std::env::vars_os() {
            if name.to_string_lossy().starts_with("LOSAT_") || name == CHILD {
                command.env_remove(name);
            }
        }
        if let Some(value) = switch {
            command.env(SWITCH, value);
        }
        let output = command
            .args([
                child_test_name().as_str(),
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

fn child_test_name() -> String {
    match module_path!().split_once("::") {
        Some((_, path)) => format!("{path}::child_outcomes"),
        None => "child_outcomes".to_string(),
    }
}

/// The calls of one child process (`CHILD` holds the directory to write to): the grouping of each
/// of `CUT_LISTS` (`cuts<n>`), and of each case (`case<n>-`) the reports (`report<i>`), the
/// diagnostics and the rest of the outcome (`rest`, its `Debug` text); without `CHILD` it does
/// nothing.
#[test]
fn child_outcomes() {
    let Some(dir) = std::env::var_os(CHILD) else {
        return;
    };
    let dir = Path::new(&dir);
    let write = |name: &str, bytes: &[u8]| std::fs::write(dir.join(name), bytes).expect(name);
    for (index, numbers) in CUT_LISTS.into_iter().enumerate() {
        write(
            &format!("cuts{index}"),
            format!("{:?}", psiblast_search_cuts(numbers)).as_bytes(),
        );
    }
    for (index, (_, query, iterations, formats)) in cases().into_iter().enumerate() {
        let outcome = outcome(&query, iterations, formats);
        assert_eq!(outcome.reports.len(), formats.len());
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

#[test]
fn the_archive_joining_a_search_changes_no_output() {
    let joined = Child::run("joined", None);
    let own = Child::run("own", Some("0"));
    // The default joins the archive to the search of the format before it; `=0` does not.
    assert_eq!(joined.text("cuts0"), "[AfterPssm, AfterPssm]");
    assert_eq!(own.text("cuts0"), "[AfterPssm, Uncut]");
    assert_eq!(joined.text("cuts1"), "[Uncut, AfterPssm]");
    assert_eq!(own.text("cuts1"), "[Uncut, AfterPssm]");
    assert_eq!(joined.text("cuts2"), "[AfterPssm, Uncut, Uncut]");
    for (index, (context, _, _, formats)) in cases().into_iter().enumerate() {
        for (report_index, outfmt) in formats.iter().enumerate() {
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
    }
}
