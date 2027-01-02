//! What each format of a call of several formats gets: the messages and the report that its run
//! alone writes, whichever formats stand before it (line OWN-BP, item R10-1).
//!
//! The call is one of LOSAT Web's form (`-outfmt_own A -outfmt_alone A -outfmt_alone B` of
//! `examples/library_command_line`, which writes each format's receiver,
//! `ReportOutputs::later_warnings`, to files beside its report), in which a format that fails ends
//! no other; the run alone is the command line's.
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
/// A table with a name of the subject's one tax id.
const NAME: &str = "6 qseqid ssciname";

/// The searches that run side by side for one test.
const WORKERS: usize = 4;

/// A program's searches: its databases and its query, named from `dir`.
struct Search<'a> {
    program: &'a str,
    dir: &'a Path,
    dbs: &'a [&'a str],
    query: &'a Path,
    /// Further words of the command line.
    options: &'a [&'a str],
    /// Variables beside those of the setting.
    variables: &'a [(&'a str, &'a str)],
}

/// What decides a search's messages besides its formats.
struct Setting<'a> {
    search: &'a Search<'a>,
    db: &'a str,
    /// A taxonomy database of `tests/seqdb/taxdb`, or the path of another.
    taxdb: &'a str,
    /// `PRE_FETCH_SEQS_LIMIT`; `None`: not set.
    limit: Option<&'a str>,
}

/// What one format gets: its messages, the error that ends it among them, and its report, `None`
/// where it failed. Not among them: the line about an option that the format ignores, which the call
/// makes for the argv's format and its caller for each other one (LOSAT Web's adapter, `run.rs`).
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

impl Given {
    /// Whether the run wrote a message beside the error that ends it. A message goes on in lines
    /// that start with a space, and may end with an empty one.
    fn has_messages(&self) -> bool {
        let messages = (self.messages.lines())
            .filter(|line| !line.is_empty() && !line.starts_with(' '))
            .count();
        messages > usize::from(self.report.is_none())
    }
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
            .args(self.search.options)
            .vars(self.search.variables)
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
        let messages = of_reads(&run.stderr);
        if run.code == Some(0) {
            let report = Some(report.expect("the report"));
            return Given { messages, report };
        }
        // The empty line after an error of NCBI's is no part of it.
        Given {
            messages: messages.trim_end().into(),
            report: None,
        }
    }

    /// What each format of the call `formats` gets.
    fn call(&self, example: &Path, formats: &[&str], out: &Path) -> Vec<Given> {
        let mut command = Command::new(example);
        clean(&mut command);
        self.given_to(&mut command, out);
        command.args(["-outfmt_own", formats[0]]);
        for format in formats {
            command.args(["-outfmt_alone", format]);
        }
        let run = command.run();
        assert_eq!(
            run.code,
            Some(0),
            "{} {formats:?}: {}",
            self.search.program,
            run.stderr
        );
        let file = |name: &str| {
            let bytes = std::fs::read(out.join(name)).ok()?;
            Some(String::from_utf8_lossy(&bytes).into_owned())
        };
        // The lines of the diagnostics that no receiver holds are every format's.
        let copied: String = (1..=formats.len())
            .filter_map(|place| file(&format!("o.{place}.copied")))
            .collect();
        let shared = without_lines(&run.stderr, &copied);
        (1..=formats.len())
            .map(|place| {
                let messages = file(&format!("o.{place}.rerun")).unwrap_or_else(|| {
                    shared.clone() + &file(&format!("o.{place}.posts")).unwrap_or_default()
                });
                let mut messages = of_reads(&messages);
                if let Some(refusal) = file(&format!("o.{place}.refused")) {
                    // The command line writes LOSAT's own errors after this word, NCBI's as they are.
                    if !refusal.starts_with("Error: ") {
                        messages += "Error: ";
                    }
                    messages += &refusal;
                    return Given {
                        messages: messages.trim_end().into(),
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
            self.taxdb == "good" || alone.values().any(Given::has_messages),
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

/// The lines of `messages` but that about an ignored option ([`Given`]).
fn of_reads(messages: &str) -> String {
    (messages.split_inclusive('\n'))
        .filter(|line| !line.contains("The parameter -sorthits is ignored"))
        .collect()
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

/// Every call of [`calls`] on the databases of `search` with the damaged taxonomy database, with and
/// without the prefetch's limit of 1, and one with an undamaged one.
#[track_caller]
fn check(search: &Search<'_>) {
    let good = ("good", &[None][..], vec![vec!["0", NAMES]]);
    check_settings(search, &[("bad_magic", &LIMITS, calls()), good]);
}

/// The prefetch's limits: none set, and one that leaves it off.
const LIMITS: [Option<&str>; 2] = [None, Some("1")];

/// A taxonomy database, the values of `PRE_FETCH_SEQS_LIMIT` and the calls to make with them.
type Settings<'a> = (&'a str, &'a [Option<&'a str>], Vec<Vec<&'a str>>);

/// Every call of `settings` on each database of `search`; fails with all the differences together.
#[track_caller]
fn check_settings(search: &Search<'_>, settings: &[Settings<'_>]) {
    let example = example_binary("library_command_line");
    let dir = unique_dir(&format!("losat-format-messages-{}", search.program));
    let mut differences = Vec::new();
    let mut runs = 0;
    for (taxdb, limits, calls) in settings {
        for db in search.dbs {
            for &limit in *limits {
                let setting = Setting {
                    search,
                    db,
                    taxdb,
                    limit,
                };
                runs += 1;
                let runs = dir.join(runs.to_string());
                differences.extend(setting.differences(&example, calls, &runs));
            }
        }
    }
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
        dbs: &dbs,
        query: &Path::new("ids").join(query),
        options: &[],
        variables: &[],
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
        dbs: &dbs,
        query: &query(&dir),
        options: &[],
        variables: &[],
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
    // Two records: LOSAT refuses two copies of one with different tax ids in every format.
    let dbs = ["ids/ndup_t ids/ndupe_t", "ids/ndup_t"];
    check_ids("tblastn", dbs, "pdup_q.faa");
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

/// Whether `program` reads nucleotide queries, and nucleotide databases.
const MOLECULES: [(&str, bool, bool); 5] = [
    ("blastp", false, false),
    ("blastx", true, false),
    ("tblastx", true, true),
    ("blastn", true, true),
    ("tblastn", false, true),
];

/// Copies the database `name` of `tests/db_search/ids` into the new directory `dir/name`, the tax
/// id 0 of its records from number `from` on changed to `taxid`.
fn with_taxid(dir: &Path, name: &str, from: usize, taxid: i8) {
    let to = dir.join(name);
    std::fs::create_dir(&to).unwrap();
    for file in std::fs::read_dir(test_file("db_search/ids")).unwrap() {
        let file = file.unwrap().path();
        if file.file_stem().is_none_or(|stem| stem != name) {
            continue;
        }
        let mut bytes = std::fs::read(&file).unwrap();
        if (file.extension()).is_some_and(|extension| extension == "phr" || extension == "nhr") {
            let taxids: Vec<usize> = (bytes.windows(5).enumerate())
                .filter(|(_, window)| *window == [0xa2, 0x80, 0x02, 0x01, 0x00])
                .map(|(at, _)| at + 4)
                .collect();
            assert_eq!(taxids.len(), 2, "{name}: two records without a tax id");
            for &at in &taxids[from..] {
                bytes[at] = taxid as u8;
            }
        }
        std::fs::write(to.join(file.file_name().unwrap()), bytes).unwrap();
    }
}

/// `-sorthits` puts two copies of a record next to each other, which outfmt 0 to 4 then join into
/// one hit: they read the first copy's tax id alone, where outfmt 5 reads both. The later copy
/// alone has one here. Not `tblastn`, which refuses such copies in every format.
#[test]
fn a_report_that_joins_sorted_copies_reads_as_its_run_alone() {
    for (program, query, db) in MOLECULES {
        if program == "tblastn" {
            continue;
        }
        let dir = unique_dir(&format!("losat-format-messages-sorted-{program}"));
        let db = if db { "nsort" } else { "psort" };
        with_taxid(&dir, &format!("{db}_a"), 2, 9);
        with_taxid(&dir, &format!("{db}_b"), 1, 9);
        let query = if query { "nsort_q.fna" } else { "psort_q.faa" };
        let pairs = vec![vec!["0", "5"], vec!["5", "0"], vec!["0", TAXIDS]];
        check_settings(
            &Search {
                program,
                dir: &dir,
                dbs: &[&format!("{db}_a/{db}_a {db}_b/{db}_b")],
                query: &test_file("db_search/ids").join(query),
                options: &["-sorthits", "2"],
                variables: &[],
            },
            &[("bad_magic", &LIMITS, pairs)],
        );
    }
}

/// A later format that LOSAT refuses in the second query batch keeps the messages that its run
/// writes in the first. The taxonomy database's index names more entries than it has, which makes a
/// message of the first tax id that is looked up; its names are empty, over which a tax id that the
/// index has is refused.
#[test]
fn a_format_refused_in_a_later_batch_keeps_its_earlier_messages() {
    for (program, query, db) in MOLECULES {
        let dir = unique_dir(&format!("losat-format-messages-refused-{program}"));
        let taxdb = dir.join("taxdb");
        std::fs::create_dir(&taxdb).unwrap();
        let index = test_file("seqdb/taxdb/count_larger/taxdb.bti");
        std::fs::copy(index, taxdb.join("taxdb.bti")).unwrap();
        std::fs::write(taxdb.join("taxdb.btd"), "").unwrap();
        let (first, second) = if db {
            ("nsort_a", "ndup_t")
        } else {
            ("psort_a", "pdup_t")
        };
        with_taxid(&dir, first, 0, 9);
        let ids = test_file("db_search/ids");
        let queries = if query {
            ["nsort_q.fna", "ndup_q.fna"]
        } else {
            ["psort_q.faa", "pdup_q.faa"]
        };
        let text = queries.map(|name| std::fs::read_to_string(ids.join(name)).unwrap());
        std::fs::write(dir.join("q"), text.concat()).unwrap();
        check_settings(
            &Search {
                program,
                dir: &dir,
                dbs: &[&format!("{first}/{first} {}", ids.join(second).display())],
                query: Path::new("q"),
                options: &[],
                variables: &[("BATCH_SIZE", "1")],
            },
            &[(
                taxdb.to_str().unwrap(),
                &LIMITS,
                vec![vec!["8", "0"], vec!["8", TAXIDS], vec!["8", NAMES]],
            )],
        );
    }
}

/// NCBI's XML stream ends the outfmt 5 report of a query with a title outside ASCII before its hits,
/// so that report loads no subject where the prefetch is off, and writes no message. With a second
/// query, whose report is whole, the message comes of that one's loads.
#[test]
fn a_report_that_the_xml_stream_cuts_reads_as_its_run_alone() {
    for (program, query, db) in MOLECULES {
        let dir = unique_dir(&format!("losat-format-messages-cut-{program}"));
        let ids = test_file("db_search/ids");
        let whole = if query { "ndup_q.fna" } else { "pdup_q.faa" };
        let whole = std::fs::read_to_string(ids.join(whole)).unwrap();
        let (_, letters) = whole.split_once('\n').unwrap();
        let cut = format!(">q1 caf\u{e9}\n{}\n", letters.trim_end());
        std::fs::write(dir.join("one"), &cut).unwrap();
        std::fs::write(dir.join("two"), cut + &whole).unwrap();
        let db = ids.join(if db { "ndup_t" } else { "pdup_t" });
        let pairs = [
            ["0", "5"],
            ["6", "5"],
            ["15", "5"],
            ["8", "5"],
            ["5", "0"],
            ["5", "6"],
        ];
        for query in ["one", "two"] {
            check_settings(
                &Search {
                    program,
                    dir: &dir,
                    dbs: &[db.to_str().unwrap()],
                    query: Path::new(query),
                    options: &[],
                    variables: &[],
                },
                &[(
                    "bad_magic",
                    &[None, Some("0")],
                    pairs.map(|pair| pair.to_vec()).to_vec(),
                )],
            );
        }
    }
}

/// A row that shows a name looks up every tax id that is not 0, and no load of a subject asks for a
/// negative one: the row's own lookup writes the message, in each format's run its first.
#[test]
fn a_negative_taxid_is_looked_up_by_the_rows_of_each_format() {
    for (program, query, db) in MOLECULES {
        let dir = unique_dir(&format!("losat-format-messages-negative-{program}"));
        let db = if db { "nsort_a" } else { "psort_a" };
        with_taxid(&dir, db, 0, -5);
        let query = if query { "nsort_q.fna" } else { "psort_q.faa" };
        let other = "6 qseqid scomname";
        let pairs = [
            [NAME, other],
            [other, NAME],
            ["0", NAME],
            [NAME, "0"],
            [NAME, NAMES],
            [NAMES, NAME],
            ["15", NAME],
            [NAME, "15"],
        ];
        check_settings(
            &Search {
                program,
                dir: &dir,
                dbs: &[&format!("{db}/{db}")],
                query: &test_file("db_search/ids").join(query),
                options: &[],
                variables: &[],
            },
            &[(
                "bad_magic",
                &LIMITS,
                pairs.map(|pair| pair.to_vec()).to_vec(),
            )],
        );
    }
}

/// The same negative tax ids in PSI-BLAST, in the first query batch, before a positive one in the
/// second: a later format has its message behind a table with a singular name too.
#[test]
fn psiblast_keeps_a_later_format_its_message_behind_a_table_with_a_name() {
    let dir = unique_dir("losat-format-messages-negative-psiblast");
    with_taxid(&dir, "psort_a", 0, -5);
    let ids = test_file("db_search/ids");
    let text =
        ["psort_q.faa", "pdup_q.faa"].map(|name| std::fs::read_to_string(ids.join(name)).unwrap());
    std::fs::write(dir.join("q"), text.concat()).unwrap();
    let pairs = [[NAME, "0"], [NAME, "6"], [NAME, "6 qseqid scomname"]];
    check_settings(
        &Search {
            program: "psiblast",
            dir: &dir,
            dbs: &[&format!("psort_a/psort_a {}", ids.join("pdup_t").display())],
            query: Path::new("q"),
            options: &["-num_iterations", "1"],
            variables: &[],
        },
        &[(
            "bad_magic",
            &LIMITS,
            pairs.map(|pair| pair.to_vec()).to_vec(),
        )],
    );
}
