//! The blastp search in blocks of whole query batches (`LOSAT_X_BPQBLOCK`) for a `run_local` call
//! with several outputs, the hit records and an observer (ABI v2 of the Web build;
//! `src/algorithm/blastp/x_query_blocks.rs`).
//!
//! The switch is read once per process, so every search runs in a child process: this test
//! binary again, running only `child_search` with the variables of its arm (`BATCH_SIZE` makes
//! small batches and `LOSAT_X_BPQBLOCK=1` closes a block at every batch end, so the fixture pair has
//! three blocks or more). The child searches through `losat::api` (`run_collect`: the hit records
//! and the observer, which the API gives `run_local`; `run`: neither) and writes what the call
//! wrote (each output, the warnings, the hit records as `Debug` text and the ranges of the rows
//! and sections) to files, after checking the ranges against the outputs and the records (each
//! record's `q_idx` against the `qseqid` of its row). The parent compares the block search with
//! the search of all queries (`LOSAT_X_BPQBLOCK=0`) and with the CLI run of each format, and
//! counts the `[TIMING] blastp_total` lines (one per search of a query set) to tell whether the
//! blocks ran. The calls of `run_local` with the observer alone or with `OutputSink::File` sinks
//! have no spelling in the API, so this file no longer reaches them.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-295

use std::path::{Path, PathBuf};
use std::process::Command;

use crate::support::run_local::{assert_observer_ranges, field, Files};
use crate::support::{clean, fasta, first_records, losat, scratch, LosatCommand, Run, TempPath};
use losat::api::{read_fasta, Program, Role};

const CUSTOM: &str =
    "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qseq sseq btop";
/// The outputs of ABI v2 of the Web build.
const WEB: [&str; 3] = ["0", "6", "7"];
/// Every format the block search takes, outfmt 0, 6 and 7 first.
const EIGHT: [&str; 8] = ["0", "6", "7", CUSTOM, "8", "9", "12", "5"];
const BATCH: (&str, &str) = ("BATCH_SIZE", "3000");
const BLOCK_PER_BATCH: (&str, &str) = ("LOSAT_X_BPQBLOCK", "1");
const BLOCK_OFF: (&str, &str) = ("LOSAT_X_BPQBLOCK", "0");

/// The child's instructions (set only in a child process).
const CHILD: &str = "QBLOCK_WEB_CHILD";

/// A query and a subject file: 20 SicyWSV proteins (11,114 letters, four batches of `BATCH` and so
/// four blocks; 13 of them with hits, from the second to the last) against the 86 PajaWSV proteins.
struct Inputs {
    query: PathBuf,
    subject: PathBuf,
    _dir: TempPath,
}

impl Inputs {
    fn new() -> Self {
        // The first 20 records of the fixture, byte for byte.
        let dir = scratch("qblockweb");
        let query = dir.join("qblockweb_20_SicyWSV.faa");
        std::fs::write(&query, first_records(&fasta("SicyWSV.faa"), 20))
            .expect("write fixture prefix");
        Self {
            query,
            subject: fasta("PajaWSV.faa"),
            _dir: dir,
        }
    }
}

/// What the call gives the caller besides the outputs: `run` (no hit records, no observer) or
/// `run_collect` (the hit records and the observer). The calls that `run_local` takes with the
/// observer alone or with `OutputSink::File` sinks cannot be made through `losat::api`.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Observe {
    /// No hit records, no observer.
    Nothing,
    /// The hit records and the observer.
    Both,
}

impl Observe {
    fn name(self) -> &'static str {
        match self {
            Observe::Nothing => "nothing",
            Observe::Both => "both",
        }
    }

    fn parse(name: &str) -> Self {
        match name {
            "nothing" => Observe::Nothing,
            "both" => Observe::Both,
            _ => panic!("observe {name}"),
        }
    }
}

/// One child's search.
struct Child {
    dir: TempPath,
    /// The `[TIMING] blastp_total` lines: one per search of a query set.
    searches: usize,
}

impl Child {
    fn file(&self, name: &str) -> Vec<u8> {
        std::fs::read(self.dir.join(name)).unwrap_or_else(|error| panic!("{name}: {error}"))
    }
}

/// Runs `child_search` in a child process with `vars` (and `LOSAT_TIMING`).
fn child(
    inputs: &Inputs,
    formats: &[&str],
    observe: Observe,
    threads: u32,
    vars: &[(&str, &str)],
    tag: &str,
) -> Child {
    let dir = scratch(&format!("qblockweb_{tag}"));
    let spec = [
        dir.display().to_string(),
        inputs.query.display().to_string(),
        inputs.subject.display().to_string(),
        threads.to_string(),
        observe.name().to_string(),
    ]
    .into_iter()
    .chain(formats.iter().map(|format| format.to_string()))
    .collect::<Vec<_>>()
    .join("\n");
    let mut command = Command::new(std::env::current_exe().expect("test binary"));
    clean(&mut command);
    let output = command
        .vars(vars)
        .args([
            child_test_name().as_str(),
            "--exact",
            "--nocapture",
            "--test-threads",
            "1",
        ])
        .env(CHILD, spec)
        .env("LOSAT_TIMING", "1")
        .output()
        .expect("run the child");
    let run = Run::from(output);
    assert!(
        run.code == Some(0),
        "child {tag} failed: {}\n{}",
        run.text(),
        run.stderr
    );
    assert!(
        dir.join("done").exists(),
        "child {tag} did not search: {}",
        run.text()
    );
    Child {
        dir,
        searches: run.lines("[TIMING] blastp_total:"),
    }
}

/// The CLI output file and standard error of one single-format run with `vars`.
fn cli(inputs: &Inputs, outfmt: &str, threads: u32, vars: &[(&str, &str)]) -> (Vec<u8>, Vec<u8>) {
    let dir = scratch("qblockweb_cli");
    let out = dir.join("cli.out");
    let run = losat()
        .vars(vars)
        .arg("blastp")
        .query(&inputs.query)
        .subject(&inputs.subject)
        .args(["-evalue", "0.001"])
        .threads(threads)
        .arg("-outfmt")
        .arg(outfmt)
        .arg("-out")
        .arg(&out)
        .ok();
    let bytes = std::fs::read(&out).expect("CLI output");
    (bytes, run.stderr.into_bytes())
}

/// Lines that do not start with `[TIMING]` (the child's warnings sink gets none; kept defensive).
fn without_timing(bytes: &[u8]) -> Vec<u8> {
    bytes
        .split_inclusive(|&byte| byte == b'\n')
        .filter(|line| !line.starts_with(b"[TIMING]"))
        .flatten()
        .copied()
        .collect()
}

/// `child_search`'s name in this test binary: the harness names a test by its module path below the
/// crate root, which is `run_local_blastp_blocks::` when this file is a module of a suite binary.
fn child_test_name() -> String {
    match module_path!().split_once("::") {
        Some((_, path)) => format!("{path}::child_search"),
        None => "child_search".to_string(),
    }
}

/// The search of one child process (`CHILD` holds the directory to write to, the query and subject
/// files, the threads, what to observe and the formats, one per line); without `CHILD` it does
/// nothing.
#[test]
fn child_search() {
    let Ok(spec) = std::env::var(CHILD) else {
        return;
    };
    let lines: Vec<&str> = spec.lines().collect();
    let [dir, query, subject, threads, observe, formats @ ..] = &lines[..] else {
        panic!("child spec {spec:?}");
    };
    let dir = Path::new(dir);
    let observe = Observe::parse(observe);
    let (query, subject) = (Path::new(query), Path::new(subject));
    let files = Files::new(Program::Blastp, query, subject);
    let options = ["-evalue", "0.001", "-num_threads", threads];
    let write = |name: &str, bytes: &[u8]| std::fs::write(dir.join(name), bytes).expect(name);
    if observe == Observe::Nothing {
        let written = files.write(formats, &options);
        written.result.expect("run");
        for (index, bytes) in written.outputs.iter().enumerate() {
            write(&format!("out{index}"), bytes);
        }
        write("diagnostics", &written.diagnostics);
        write("done", b"");
        return;
    }
    let run = files.collect(formats, &options);
    let queries = read_fasta(
        Program::Blastp,
        Role::Query,
        &std::fs::read(query).expect("query"),
    )
    .expect("query records");
    if formats.starts_with(&WEB) {
        // The rows and sections lie where the hit records say (`assert_observer_ranges`), and
        // each record's query is the query of its outfmt 6 row (the first word of the fixture's
        // definition lines is the `qseqid`).
        assert_observer_ranges(&run, [0, 1, 2], &format!("blastp {formats:?} n{threads}"));
        for (hsp, span) in run.reports[1].spans.iter().enumerate() {
            let span = span.clone().expect("a row");
            let q_idx = run.hsps[hsp].q_idx;
            let title = String::from_utf8_lossy(&queries[q_idx].title).into_owned();
            assert_eq!(
                field(&run.reports[1].bytes[span], 0),
                title.split_whitespace().next().expect("an id"),
                "HSP {hsp}: q_idx {q_idx}"
            );
        }
        let last = run.hsps.last().expect("hits").q_idx;
        assert!(
            last >= queries.len() / 2,
            "the hits must reach the later blocks (last q_idx {last} of {})",
            queries.len()
        );
    }
    for (index, report) in run.reports.iter().enumerate() {
        write(&format!("out{index}"), &report.bytes);
    }
    write("diagnostics", &run.diagnostics);
    write(
        "hits",
        run.hsps
            .iter()
            .map(|hit| format!("{hit:?}\n"))
            .collect::<String>()
            .as_bytes(),
    );
    let spans: Vec<_> = run.reports.iter().map(|report| &report.spans).collect();
    let headings: Vec<_> = run
        .reports
        .iter()
        .map(|report| &report.subject_headings)
        .collect();
    write("ranges", format!("{spans:?}\n{headings:?}\n").as_bytes());
    write("done", b"");
}

/// The block search of outfmt 0, 6 and 7 (ABI v2 of the Web build) and of eight formats, with the
/// hit records and the observer, at 1, 4, 8 and 16 threads: the same outputs, warnings, records and
/// ranges as the search of all queries (`LOSAT_X_BPQBLOCK=0`), and each output the CLI run of its
/// format.
#[test]
fn outputs_records_and_ranges_of_the_blocks_are_those_of_all_queries() {
    let inputs = Inputs::new();
    for threads in [1, 4, 8, 16] {
        for formats in [&WEB[..], &EIGHT[..]] {
            let tag = format!("{}_{threads}", formats.len());
            let blocks = child(
                &inputs,
                formats,
                Observe::Both,
                threads,
                &[BATCH, BLOCK_PER_BATCH],
                &format!("blocks_{tag}"),
            );
            let all = child(
                &inputs,
                formats,
                Observe::Both,
                threads,
                &[BATCH, BLOCK_OFF],
                &format!("all_{tag}"),
            );
            assert!(
                blocks.searches >= 3,
                "{tag}: three blocks or more, got {} searches",
                blocks.searches
            );
            assert_eq!(all.searches, 1, "{tag}: LOSAT_X_BPQBLOCK=0");
            for name in ["diagnostics", "hits", "ranges"]
                .into_iter()
                .map(str::to_string)
                .chain((0..formats.len()).map(|index| format!("out{index}")))
            {
                assert!(
                    blocks.file(&name) == all.file(&name),
                    "{tag}: {name} of the blocks differs from the search of all queries"
                );
            }
            let mut first_stderr = None;
            for (index, outfmt) in formats.iter().enumerate() {
                let (output, stderr) = cli(
                    &inputs,
                    outfmt,
                    threads,
                    &[BATCH, ("LOSAT_X_BPQBLOCK", "0")],
                );
                assert!(
                    blocks.file(&format!("out{index}")) == output,
                    "{tag}: outfmt {outfmt} differs from the CLI"
                );
                first_stderr.get_or_insert(stderr);
            }
            assert_eq!(
                String::from_utf8_lossy(&without_timing(&blocks.file("diagnostics"))),
                String::from_utf8_lossy(&first_stderr.expect("a format")),
                "{tag}: the warnings are the CLI's of the first format"
            );
        }
    }
}

/// The calls the block search does not take (the search of all queries, one search) and those it
/// takes with one output.
#[test]
fn calls_the_block_search_takes_and_does_not() {
    let inputs = Inputs::new();
    let vars = [BATCH, BLOCK_PER_BATCH];
    // One output with the hit records and the observer, and several outputs alone.
    for (formats, observe) in [(&WEB[..1], Observe::Both), (&WEB[..], Observe::Nothing)] {
        let run = child(&inputs, formats, observe, 1, &vars, "takes");
        assert!(
            run.searches >= 3,
            "{formats:?} {observe:?}: {}",
            run.searches
        );
    }
    // An output the block search does not write (outfmt 15 and 16); the block search off (with one
    // outfmt 6 output with the records and the observer, and with three outputs). (The calls with
    // the observer alone and with outputs that are not the caller's writers cannot be made through
    // `losat::api`: `run_collect` gives the records with the observer, `run` neither.)
    for (formats, observe, extra) in [
        (&["0", "6", "7", "15", "16"][..], Observe::Both, None),
        (&WEB[1..2], Observe::Both, Some(BLOCK_OFF)),
        (&WEB[..], Observe::Both, Some(BLOCK_OFF)),
    ] {
        let mut vars = vec![BATCH];
        if extra != Some(BLOCK_OFF) {
            vars.push(BLOCK_PER_BATCH);
        }
        vars.extend(extra);
        let run = child(&inputs, formats, observe, 1, &vars, "declines");
        assert_eq!(run.searches, 1, "{formats:?} {observe:?} {extra:?}");
    }
}

/// A call of two outputs (outfmt 6 and 16, both writers of the caller) over queries that make four
/// blocks does not take the block search with `LOSAT_X_BPQBLOCK` on: one search, and the bytes are
/// those of the run with the block search off. (The outfmt 16 run-level frame was checked for a
/// call of one output only.) The CLI's one-output outfmt 16 run takes the blocks and writes the
/// same document.
#[test]
fn outfmt_16_in_a_call_of_several_outputs_is_not_blocked() {
    let inputs = Inputs::new();
    let formats = ["6", "16"];
    let unblocked = child(
        &inputs,
        &formats,
        Observe::Nothing,
        1,
        &[BATCH, ("LOSAT_X_BPQBLOCK", "0")],
        "x16_off",
    );
    let run = child(
        &inputs,
        &formats,
        Observe::Nothing,
        1,
        &[BATCH, BLOCK_PER_BATCH],
        "x16_on",
    );
    assert_eq!(run.searches, 1, "outfmt 6 and 16: one search");
    assert_eq!(unblocked.searches, 1);
    for name in ["out0", "out1", "diagnostics"] {
        assert!(
            run.file(name) == unblocked.file(name),
            "{name} differs from the unblocked run"
        );
    }
    // The CLI's one-output outfmt 16 run is blocked (four batches, one block each) and writes the
    // same document as the second output.
    let (document, _) = cli(&inputs, "16", 1, &[BATCH, BLOCK_PER_BATCH]);
    assert!(
        run.file("out1") == document,
        "outfmt 16 differs from the CLI"
    );
}
