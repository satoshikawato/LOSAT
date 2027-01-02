//! What each format of a call of several formats gets: the messages and the report that its run
//! alone writes, whichever formats stand before it (line OWN-BP, item R10-1).
//!
//! The call is one of LOSAT Web's form (`-outfmt A -outfmt_alone B` of
//! `examples/library_command_line`, which writes each format's receiver,
//! `ReportOutputs::later_warnings`, to files beside its report), the run alone the command line's.
//! What decides the messages of a format's run is how it reads the subjects: whether its batches
//! prefetch them, and whether it reads two copies of one record as one (a report with one record
//! for both) or each for itself (a table with their tax ids or names). The taxonomy database
//! `bad_magic` makes a message of each run that looks a tax id up in it. The databases: two copies
//! of a record of which the second alone has a tax id, and that second copy alone.
//!
//! No NCBI counterpart: an NCBI run has one format. What the run alone writes is compared with
//! NCBI BLAST+ 2.17.0 in `taxonomy_read_order.rs` and by the rows of `db_search_manifest/`.
// The engine reads the same on every system, and on Windows the command line's `-out` file and the
// call's differ in their line ends.
#![cfg(unix)]

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::library_examples::example_binary;
use crate::support::rps::{inflate_database, inflated, RPS_MINI};
use crate::support::temp::empty_home;
use crate::support::{clean, losat, test_file, unique_dir, LosatCommand, TempPath};

const TAXIDS: &str = "6 qseqid sseqid staxids";
const NAMES: &str = "6 qseqid sscinames";

/// The searches that run side by side for one test.
const WORKERS: usize = 4;

/// A program's searches: its databases and its query, named from `dir`.
struct Search<'a> {
    program: &'a str,
    dir: &'a Path,
    dbs: [&'a str; 2],
    query: &'a Path,
}

/// What decides a search's messages besides its formats.
struct Setting<'a> {
    search: &'a Search<'a>,
    db: &'a str,
    taxdb: &'a str,
    /// `PRE_FETCH_SEQS_LIMIT`; `None`: not set.
    limit: Option<&'a str>,
}

/// What one format gets: its messages, the error that ends it among them, and its report, `None`
/// where it failed.
#[derive(PartialEq)]
struct Given {
    messages: String,
    report: Option<Vec<u8>>,
}

/// The calls of every setting: all ordered pairs of five formats, and the pairs of three of them
/// behind a first format that prefetches no subject (8 and 11).
fn calls() -> Vec<Vec<&'static str>> {
    let pairs = |formats: &[&'static str]| -> Vec<[&'static str; 2]> {
        (formats.iter())
            .flat_map(|&a| formats.iter().map(move |&b| [a, b]))
            .filter(|[a, b]| a != b)
            .collect()
    };
    let mut calls: Vec<Vec<&str>> = (pairs(&["0", "6", "15", TAXIDS, NAMES]).iter())
        .map(|pair| pair.to_vec())
        .collect();
    for first in ["8", "11"] {
        calls.extend(
            pairs(&["0", "15", TAXIDS])
                .iter()
                .map(|&[a, b]| vec![first, a, b]),
        );
    }
    calls
}

impl Setting<'_> {
    /// `command` with the words and the variables of this setting, and its `-out` file in the new
    /// directory `out`.
    fn given_to(&self, command: &mut Command, out: &Path) {
        std::fs::create_dir(out).expect("the run's directory");
        empty_home(command, out);
        command
            .current_dir(self.search.dir)
            .arg(self.search.program)
            .db(self.db)
            .query(self.search.query)
            .args(["-evalue", "1e-5"])
            .threads(1)
            .arg("-out")
            .arg(out.join("o"))
            .env("BLASTDB", test_file("seqdb/taxdb").join(self.taxdb));
        if let Some(limit) = self.limit {
            command.env("PRE_FETCH_SEQS_LIMIT", limit);
        }
    }

    /// The command line's run of `format`.
    fn alone(&self, format: &str, out: &Path) -> Given {
        let mut command = losat();
        self.given_to(&mut command, out);
        let run = command.args(["-outfmt", format]).run();
        let report = std::fs::read(out.join("o"));
        Given {
            messages: run.stderr,
            report: (run.code == Some(0)).then(|| report.expect("the report")),
        }
    }

    /// What each format of the call `formats` gets; a call that its first format ends gives the
    /// others nothing.
    fn call(&self, example: &Path, formats: &[&str], out: &Path) -> Vec<Given> {
        let mut command = Command::new(example);
        clean(&mut command);
        self.given_to(&mut command, out);
        for (place, format) in formats.iter().enumerate() {
            let word = if place == 0 {
                "-outfmt"
            } else {
                "-outfmt_alone"
            };
            command.args([word, format]);
        }
        let run = command.run();
        let file = |name: &str| {
            let bytes = std::fs::read(out.join(name)).ok()?;
            Some(String::from_utf8_lossy(&bytes).into_owned())
        };
        // The error that ends the call follows its diagnostics.
        let ended = (run.code != Some(0)).then(|| file("o.error").unwrap_or_default());
        let error = ended.as_deref().unwrap_or_default().trim_end();
        let diagnostics = match run.stderr.trim_end().strip_suffix(error) {
            Some(diagnostics) if !error.is_empty() => diagnostics,
            _ => &run.stderr,
        };
        let copies = |place| file(&format!("o.{place}.copied"));
        let copied: String = (1..=formats.len()).filter_map(copies).collect();
        let shared = without_lines(diagnostics, &copied);
        let written = if ended.is_some() { 1 } else { formats.len() };
        (1..=written)
            .map(|place| {
                let own = file(&format!("o.{place}.posts")).unwrap_or_default();
                let mut messages = match file(&format!("o.{place}.rerun")) {
                    Some(whole) => whole,
                    // The first format's are in the diagnostics, but for what its receiver adds.
                    None if place == 1 => {
                        let copied = copies(place).unwrap_or_default();
                        diagnostics.to_string() + &without_lines(&own, &copied)
                    }
                    None => shared.clone() + &own,
                };
                let refusal = match &ended {
                    Some(error) => Some(error.clone()),
                    None => file(&format!("o.{place}.refused")),
                };
                if let Some(refusal) = refusal {
                    messages += &format!("Error: {}\n", refusal.trim_end());
                    return Given {
                        messages,
                        report: None,
                    };
                }
                let report = std::fs::read(out.join(format!("o.{place}")));
                Given {
                    messages,
                    report: Some(report.expect("the format's report")),
                }
            })
            .collect()
    }

    /// The calls `calls` against the runs alone of their formats: a line for each format of a call
    /// that gets something else. `dir`: a new directory for the runs.
    fn differences(&self, example: &Path, calls: &[Vec<&str>], dir: &Path) -> Vec<String> {
        std::fs::create_dir(dir).expect("the setting's directory");
        let mut formats: Vec<&str> = calls.concat();
        formats.sort_unstable();
        formats.dedup();
        let alone = side_by_side(&formats, |at, format| {
            self.alone(format, &dir.join(format!("alone{at}")))
        });
        let alone: HashMap<&str, Given> = formats.into_iter().zip(alone).collect();
        assert!(
            self.taxdb == "good" || alone.values().any(|given| !given.messages.is_empty()),
            "{} -db {}: no format's run writes a message",
            self.search.program,
            self.db
        );
        let differences = side_by_side(calls, |at, formats| {
            let given = self.call(example, formats, &dir.join(format!("call{at}")));
            (formats.iter().zip(given).enumerate())
                .filter_map(|(place, (format, given))| {
                    let difference = difference(&alone[format], &given)?;
                    Some(format!(
                        "{} -db {:?} {} limit {} formats {formats:?} place {}: {difference}",
                        self.search.program,
                        self.db,
                        self.taxdb,
                        self.limit.unwrap_or("-"),
                        place + 1,
                    ))
                })
                .collect::<Vec<_>>()
        });
        differences.concat()
    }
}

/// How what a format got in a call differs from what its run alone wrote.
fn difference(alone: &Given, given: &Given) -> Option<String> {
    if given == alone {
        return None;
    }
    if given.messages != alone.messages {
        return Some(format!(
            "messages alone {:?}, in the call {:?}",
            alone.messages, given.messages
        ));
    }
    let [alone, given] = [alone, given].map(|given| given.report.as_deref().unwrap_or_default());
    let same = (alone.iter().zip(given))
        .take_while(|(a, b)| a == b)
        .count();
    Some(format!(
        "report alone {} bytes, in the call {}, the first {same} equal",
        alone.len(),
        given.len()
    ))
}

/// The lines of `text` without those of `lines`, each taken out as many times as it is there.
fn without_lines(text: &str, lines: &str) -> String {
    let mut lines: Vec<&str> = lines.split_inclusive('\n').collect();
    (text.split_inclusive('\n'))
        .filter(|line| match lines.iter().position(|other| other == line) {
            Some(at) => {
                lines.swap_remove(at);
                false
            }
            None => true,
        })
        .collect()
}

/// `work(place, item)` of every item, `WORKERS` at a time, in the order of the items.
fn side_by_side<T: Sync, R: Send>(items: &[T], work: impl Fn(usize, &T) -> R + Sync) -> Vec<R> {
    let (next, done) = (AtomicUsize::new(0), Mutex::new(Vec::new()));
    std::thread::scope(|scope| {
        for _ in 0..WORKERS {
            scope.spawn(|| loop {
                let at = next.fetch_add(1, Ordering::Relaxed);
                let Some(item) = items.get(at) else { break };
                let result = work(at, item);
                done.lock().unwrap().push((at, result));
            });
        }
    });
    let mut done = done.into_inner().unwrap();
    done.sort_by_key(|&(at, _)| at);
    done.into_iter().map(|(_, result)| result).collect()
}

/// Every call of `search` on its databases with the damaged taxonomy database, with and without the
/// prefetch's limit of 1, and one with an undamaged one; fails with all the differences together.
#[track_caller]
fn check(search: &Search<'_>) {
    let example = example_binary("library_command_line");
    let dir = unique_dir(&format!("losat-format-messages-{}", search.program));
    let setting = |db, taxdb, limit| Setting {
        search,
        db,
        taxdb,
        limit,
    };
    let calls = calls();
    let mut differences = Vec::new();
    for (at, db) in search.dbs.into_iter().enumerate() {
        for limit in [None, Some("1")] {
            let runs = dir.join(format!("{at}-{}", limit.unwrap_or("unset")));
            let setting = setting(db, "bad_magic", limit);
            differences.extend(setting.differences(&example, &calls, &runs));
        }
    }
    let good = setting(search.dbs[0], "good", None);
    differences.extend(good.differences(&example, &[vec!["0", NAMES]], &dir.join("good")));
    assert!(
        differences.is_empty(),
        "{}: {} formats of a call differ from their runs alone:\n{}",
        search.program,
        differences.len(),
        differences.join("\n")
    );
}

/// `check` of a program on the databases of `tests/db_search/ids`.
#[track_caller]
fn check_ids(program: &str, dbs: [&str; 2], query: &str) {
    check(&Search {
        program,
        dir: &test_file("db_search"),
        dbs,
        query: &Path::new("ids").join(query),
    });
}

/// The directory of a profile in two volumes, `a` and `b`, of which `b`'s alone has a tax id, and
/// the `-db` values of both and of `b`.
fn profiles(program: &str) -> (TempPath, [&'static str; 2]) {
    let dir = unique_dir(&format!("losat-format-messages-{program}-db"));
    for volume in ["a", "b"] {
        let volume = dir.join(volume);
        std::fs::create_dir(&volume).unwrap();
        inflate_database("rps_mini3v", &volume);
    }
    for extension in ["phr", "pin", "pot", "ptf"] {
        let file = dir.join(format!("b/rps_mini3v.02.{extension}"));
        std::fs::write(file, inflated(&format!("tx3v02.{extension}"))).unwrap();
    }
    (dir, ["a/rps_mini3v.02 b/rps_mini3v.02", "b/rps_mini3v.02"])
}

/// `check` of a program on `profiles` with the query file `query`.
#[track_caller]
fn check_profiles(program: &str, query: impl Fn(&Path) -> PathBuf) {
    let (dir, dbs) = profiles(program);
    check(&Search {
        program,
        dir: &dir,
        dbs,
        query: &query(&dir),
    });
}

#[test]
fn blastp_gives_each_format_what_its_run_alone_writes() {
    check_ids("blastp", ["ids/pdup_at", "ids/pdup_t"], "pdup_q.faa");
}

#[test]
fn blastx_gives_each_format_what_its_run_alone_writes() {
    check_ids("blastx", ["ids/pdup_at", "ids/pdup_t"], "ndup_q.fna");
}

#[test]
fn tblastx_gives_each_format_what_its_run_alone_writes() {
    check_ids("tblastx", ["ids/ndup_at", "ids/ndup_t"], "ndup_q.fna");
}

#[test]
fn blastn_gives_each_format_what_its_run_alone_writes() {
    check_ids("blastn", ["ids/ndup_at", "ids/ndup_t"], "ndup_q.fna");
}

#[test]
fn tblastn_gives_each_format_what_its_run_alone_writes() {
    check_ids("tblastn", ["ids/ndup_at", "ids/ndup_t"], "pdup_q.faa");
}

#[test]
fn rpsblast_gives_each_format_what_its_run_alone_writes() {
    check_profiles("rpsblast", |dir| {
        let query = dir.join("q.faa");
        std::fs::write(&query, format!(">q\n{}\n", RPS_MINI[2])).unwrap();
        query
    });
}

#[test]
fn rpstblastn_gives_each_format_what_its_run_alone_writes() {
    check_profiles("rpstblastn", |_| test_file("fasta/rps/n103.fna"));
}
