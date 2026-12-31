//! A session's opening and its calls against the one-shot entries (`api::session`; line
//! LIB-SESSION, PR B): every entry of a session gives what the entry of its name gives alone, over
//! the one opening, for the cases of a table per program (`assert_calls_as_alone`); the messages
//! and errors of the opening, and the files that it leaves alone.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering::Relaxed;

use super::*;
use crate::algorithm::common::database::SEARCH_OPENINGS;
use crate::api::{
    read_fasta, read_input_records, run, run_batches_written, run_collect, run_collect_written,
    run_to_file, validate, Batch, PackedRecords, Program, Report, Role,
};
use crate::lib_child_support::in_child;
use crate::seqdb::held::HELD_SEARCHES;
use crate::utils::test_dir::TempDir;

/// The programs that search a sequence database.
const PROGRAMS: [Program; 6] = [
    Program::Blastp,
    Program::Psiblast,
    Program::Blastn,
    Program::Blastx,
    Program::Tblastn,
    Program::Tblastx,
];

/// The formats of the calls: the archive's group, and those that share a search.
const FORMATS: [&str; 4] = ["0", "6", "5", "11"];

/// The directory (of the working directory) of every file that a call or an opening writes.
const MADE: &str = "made";

/// The openings of a database by this process's searches, and the searches that read a held one.
fn counts() -> [usize; 2] {
    [SEARCH_OPENINGS.load(Relaxed), HELD_SEARCHES.load(Relaxed)]
}

/// The file `name` under `tests`.
fn tests_path(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(name)
}

fn text(path: &Path) -> &str {
    path.to_str().unwrap()
}

/// Whether the queries of `program` are proteins, and whether its subjects are.
fn proteins(program: Program) -> [bool; 2] {
    match program {
        Program::Blastp | Program::Psiblast => [true, true],
        Program::Blastx => [false, true],
        Program::Tblastn => [true, false],
        _ => [false, false],
    }
}

/// The bytes of the file `<stem>.faa` (or `.fna`) of the queries of `program`.
fn query_bytes(program: Program, stem: &str) -> Vec<u8> {
    let [protein, _] = proteins(program);
    let extension = if protein { "faa" } else { "fna" };
    std::fs::read(tests_path(&format!("{stem}.{extension}"))).unwrap()
}

/// The queries of `t5/hd_q.faa` (or `.fna`), of which the n-th finds the n-th sequence of the
/// databases `t5/phd_utf8` and `t5/nhd_utf8`.
fn header_queries(program: Program) -> Vec<FastaRecord> {
    let bytes = query_bytes(program, "db_search/t5/hd_q");
    read_fasta(program, Role::Query, &bytes).unwrap()
}

/// The database that `header_queries` of `program` search.
fn header_database(program: Program) -> PathBuf {
    let [_, protein] = proteins(program);
    tests_path(if protein {
        "db_search/t5/phd_utf8"
    } else {
        "db_search/t5/nhd_utf8"
    })
}

/// The globin database `taxfilter/tfp` or `taxfilter/tfn` (of two volumes) of `program`'s
/// subjects.
fn globins(program: Program) -> PathBuf {
    let [_, protein] = proteins(program);
    tests_path(&format!(
        "db_search/taxfilter/tf{}",
        if protein { "p" } else { "n" }
    ))
}

/// A copy of `globins` in the working directory: another database of the same sequences.
fn copied_globins(program: Program) -> String {
    let source = globins(program);
    let name = source.file_name().unwrap().to_str().unwrap();
    for entry in std::fs::read_dir(source.parent().unwrap()).unwrap() {
        let file = entry.unwrap().path();
        let copy = file.file_name().unwrap();
        if text(copy.as_ref()).starts_with(&format!("{name}.")) {
            std::fs::copy(&file, copy).unwrap();
        }
    }
    name.to_string()
}

/// The queries of `program` for `globins`: two globins, a query without a hit, and the first
/// globin with its halves swapped, which has an HSP of each half with a subject.
fn globin_queries(program: Program) -> Vec<FastaRecord> {
    let bytes = query_bytes(program, "db_search/seqidlist/q_multi");
    let mut queries = read_fasta(program, Role::Query, &bytes).unwrap();
    assert_eq!(queries.len(), 2);
    let [protein, _] = proteins(program);
    let without_hit = if protein {
        "db_search/tslice_nohit.faa"
    } else {
        "db_search/bslice_nohit.fna"
    };
    let bytes = std::fs::read(tests_path(without_hit)).unwrap();
    queries.extend(read_fasta(program, Role::Query, &bytes).unwrap());
    let letters = queries[0].seq();
    // At a codon's end, so that a translated half keeps its frame.
    let (left, right) = letters.split_at(letters.len() / 6 * 3);
    let swapped = [right, left].concat();
    queries.push(FastaRecord::new("swapped", b"swapped", &swapped));
    queries
}

/// The gzipped file `fixtures/pssm/<name>.asn.gz`, unpacked to `<name>.asn`.
fn pssm_file(name: &str) -> PathBuf {
    let packed = std::fs::read(tests_path(&format!("fixtures/pssm/{name}.asn.gz"))).unwrap();
    let mut asn = Vec::new();
    std::io::Read::read_to_end(&mut flate2::read::GzDecoder::new(&packed[..]), &mut asn).unwrap();
    let path = PathBuf::from(format!("{name}.asn"));
    std::fs::write(&path, asn).unwrap();
    path
}

/// The queries of a call, for a session and for a one-shot entry.
#[derive(Clone, Copy)]
enum Ask<'a> {
    Records(&'a [FastaRecord]),
    Packed(&'a PackedRecords),
    /// The records of one reading, with its end and options, shown with a name, whose results
    /// have the subjects' rows.
    Read(&'a InputRecords, &'a str),
    Pssm(&'a Path),
    Msa(&'a Path),
    /// Records searched with the bytes of a pattern file.
    Pattern(&'a [FastaRecord], &'a [u8]),
}

impl<'a> Ask<'a> {
    fn queries(self) -> Queries<'a> {
        match self {
            Ask::Records(query) => Queries::new(query),
            Ask::Packed(query) => Queries::packed(query),
            Ask::Read(records, name) => records.queries().named(name).subject_rows(true),
            Ask::Pssm(path) => Queries::pssm(path),
            Ask::Msa(path) => Queries::msa(path),
            Ask::Pattern(query, pattern) => Queries::new(query).phi_pattern(pattern),
        }
    }

    fn inputs(self, database: &'a str) -> Inputs<'a> {
        match self {
            Ask::Records(query) => Inputs::database(query, database),
            Ask::Packed(query) => Inputs::packed_database(query, database),
            Ask::Read(records, name) => records
                .database(database)
                .named(name, "ignored")
                .subject_rows(true),
            Ask::Pssm(path) => Inputs::pssm_database(path, database),
            Ask::Msa(path) => Inputs::msa_database(path, database),
            Ask::Pattern(query, pattern) => Inputs::database(query, database).phi_pattern(pattern),
        }
    }
}

/// What an entry gave its caller.
#[derive(Debug, PartialEq)]
enum Gave {
    Collected(Result<Outcome, Failed>),
    /// `run` (its reports) and `run_to_file` (none: the file is among the step's).
    Written {
        end: Result<(), Error>,
        reports: Vec<Vec<u8>>,
        diagnostics: Vec<u8>,
    },
    Batches(Result<Vec<Result<Batch, Error>>, Failed>),
}

/// One call: what it is, what it gave, and the files that it wrote to `MADE`.
#[derive(Debug, PartialEq)]
struct Step {
    what: String,
    gave: Gave,
    files: BTreeMap<String, Vec<u8>>,
}

/// The files of `MADE`, which are removed.
fn made_files() -> BTreeMap<String, Vec<u8>> {
    let files = std::fs::read_dir(MADE).unwrap().map(|entry| {
        let path = entry.unwrap().path();
        let bytes = std::fs::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        (
            path.file_name().unwrap().to_str().unwrap().to_string(),
            bytes,
        )
    });
    files.collect()
}

impl Step {
    fn new(what: String, gave: Gave) -> Self {
        let files = made_files();
        Step { what, gave, files }
    }

    /// The step of a call after the opening that wrote `diagnostics` and `files`, as a call with a
    /// start of its own writes both: the start's messages before the call's.
    fn after_opening(mut self, diagnostics: &[u8], files: &BTreeMap<String, Vec<u8>>) -> Self {
        let own = match &mut self.gave {
            Gave::Collected(Ok(outcome)) => Some(&mut outcome.diagnostics),
            Gave::Written { diagnostics, .. } => Some(diagnostics),
            Gave::Batches(Ok(batches)) => match batches.first_mut() {
                Some(Ok(batch)) => Some(&mut batch.diagnostics),
                _ => None,
            },
            Gave::Collected(Err(failed)) | Gave::Batches(Err(failed)) => {
                Some(&mut failed.diagnostics)
            }
        };
        if let Some(own) = own {
            own.splice(..0, diagnostics.iter().copied());
        }
        for (name, bytes) in files {
            let own = self.files.entry(name.clone()).or_default();
            own.splice(..0, bytes.iter().copied());
        }
        self
    }

    /// The outputs that are text, each with its name.
    fn texts(&self) -> Vec<(String, &[u8])> {
        fn named(reports: &[Report]) -> impl Iterator<Item = (String, &[u8])> {
            let named = reports.iter();
            named.map(|report| (format!("-outfmt {}", report.outfmt), &report.bytes[..]))
        }
        let mut texts: Vec<(String, &[u8])> = Vec::new();
        match &self.gave {
            Gave::Collected(Ok(outcome)) => {
                texts.extend(named(&outcome.reports));
                texts.push(("diagnostics".into(), &outcome.diagnostics));
            }
            Gave::Collected(Err(failed)) | Gave::Batches(Err(failed)) => {
                texts.extend(named(&failed.reports));
                texts.push(("diagnostics".into(), &failed.diagnostics));
            }
            Gave::Written {
                reports,
                diagnostics,
                ..
            } => {
                for (n, report) in reports.iter().enumerate() {
                    texts.push((format!("report {n}"), report));
                }
                texts.push(("diagnostics".into(), diagnostics));
            }
            Gave::Batches(Ok(batches)) => {
                for (n, batch) in batches.iter().enumerate() {
                    if let Ok(batch) = batch {
                        texts.push((format!("diagnostics of batch {n}"), &batch.diagnostics));
                    }
                }
            }
        }
        for (name, bytes) in &self.files {
            texts.push((name.clone(), bytes));
        }
        texts
    }

    /// This step of a session is `alone`, the one-shot entry's.
    fn assert_as(&self, alone: &Step, case: &str) {
        for ((name, bytes), (alone_name, alone_bytes)) in self.texts().iter().zip(alone.texts()) {
            assert!(
                *name == alone_name && *bytes == alone_bytes,
                "{case}: {}: {name}:\n{}\nalone, {alone_name}:\n{}",
                self.what,
                String::from_utf8_lossy(bytes),
                String::from_utf8_lossy(alone_bytes)
            );
        }
        assert_eq!(self, alone, "{case}");
    }

    /// The diagnostics of the call's whole run.
    fn diagnostics(&self) -> Vec<u8> {
        let texts = self.texts().into_iter();
        let texts = texts.filter(|(name, _)| name.starts_with("diagnostics"));
        texts.flat_map(|(_, bytes)| bytes.to_vec()).collect()
    }
}

/// The entries of a session, or the one-shot entries for the search and the database.
enum Entries<'e> {
    Session(&'e mut Session),
    Alone(&'e Search, &'e str),
}

impl Entries<'_> {
    fn collect(&mut self, ask: Ask<'_>, formats: &[&str]) -> Gave {
        Gave::Collected(match self {
            Entries::Session(session) => session.run_collect_written(ask.queries(), formats),
            Entries::Alone(search, database) => {
                run_collect_written(search, ask.inputs(database), formats)
            }
        })
    }

    fn run(&mut self, ask: Ask<'_>, formats: &[&str]) -> Gave {
        let mut reports = vec![Vec::<u8>::new(); formats.len()];
        let mut diagnostics = Vec::<u8>::new();
        let end = {
            let writers = reports.iter_mut();
            let mut writers: Vec<(&str, &mut (dyn Write + Send))> = formats
                .iter()
                .zip(writers)
                .map(|(outfmt, report)| (*outfmt, report as &mut (dyn Write + Send)))
                .collect();
            match self {
                Entries::Session(session) => {
                    session.run(ask.queries(), &mut writers, &mut diagnostics)
                }
                Entries::Alone(search, database) => {
                    run(search, ask.inputs(database), &mut writers, &mut diagnostics)
                }
            }
        };
        Gave::Written {
            end,
            reports,
            diagnostics,
        }
    }

    fn run_to_file(&mut self, ask: Ask<'_>, outfmt: &str) -> Gave {
        let path = &Path::new(MADE).join("out");
        let mut diagnostics = Vec::<u8>::new();
        let end = match self {
            Entries::Session(session) => {
                session.run_to_file(ask.queries(), outfmt, path, &mut diagnostics)
            }
            Entries::Alone(search, database) => {
                run_to_file(search, ask.inputs(database), outfmt, path, &mut diagnostics)
            }
        };
        Gave::Written {
            end,
            reports: Vec::new(),
            diagnostics,
        }
    }

    /// The first `most` batches; the others are left.
    fn batches(&mut self, ask: Ask<'_>, most: usize) -> Gave {
        Gave::Batches(match self {
            Entries::Session(session) => session
                .batches_written(ask.queries())
                .map(|batches| batches.take(most).collect()),
            Entries::Alone(search, database) => run_batches_written(search, ask.inputs(database))
                .map(|batches| batches.take(most).collect()),
        })
    }
}

/// The calls of `asks`, each by every entry, with the query batches of the default size and then of
/// one query each (`BATCH_SIZE`, changed between the calls); the batches of the last of `asks` are
/// left after the first, and a call follows.
fn steps(entries: &mut Entries<'_>, asks: &[Ask<'_>], formats: &[&str]) -> Vec<Step> {
    let mut steps = Vec::new();
    for size in [None, Some("1")] {
        match size {
            Some(size) => std::env::set_var("BATCH_SIZE", size),
            None => std::env::remove_var("BATCH_SIZE"),
        }
        for (n, &ask) in asks.iter().enumerate() {
            let outfmt = formats[n % formats.len()];
            let what = |entry: &str| format!("BATCH_SIZE {size:?}, query {n}, {entry}");
            steps.push(Step::new(
                what("run_collect"),
                entries.collect(ask, formats),
            ));
            steps.push(Step::new(what("run"), entries.run(ask, formats)));
            steps.push(Step::new(
                what(&format!("run_to_file {outfmt}")),
                entries.run_to_file(ask, outfmt),
            ));
            steps.push(Step::new(what("batches"), entries.batches(ask, usize::MAX)));
        }
        if let [first, .., last] = *asks {
            steps.push(Step::new(
                format!("BATCH_SIZE {size:?}, the first batch"),
                entries.batches(last, 1),
            ));
            steps.push(Step::new(
                format!("BATCH_SIZE {size:?}, after the batches that were left"),
                entries.collect(first, formats),
            ));
        }
    }
    steps
}

/// Every call of `steps` over one session of `search` and `database` gives what it gives with a
/// start of its own, and only the opening opens the database. What the opening writes (its
/// diagnostics, the file of `-logfile`: the messages about the configuration files) is what the
/// start of each call alone writes before the call's own. The steps alone are returned, for what
/// the case is to show. In a child process whose working directory is the test's (`scratch`).
fn assert_calls_as_alone(
    search: &Search,
    database: &str,
    asks: &[Ask<'_>],
    formats: &[&str],
) -> Vec<Step> {
    let case = &format!("{search:?} {database}");
    for ask in asks {
        assert_eq!(
            format!("{:?}", ask.queries().of(database)),
            format!("{:?}", ask.inputs(database)),
            "{case}: the inputs of a call"
        );
    }
    let [before, held_before] = counts();
    let mut diagnostics = Vec::<u8>::new();
    let mut session = open_session(search, database, &mut diagnostics).unwrap();
    let files = made_files();
    assert!(
        files.keys().all(|name| name == "log.txt"),
        "{case}: the opening makes the file of `-logfile` alone: {:?}",
        files.keys()
    );
    let over_session = steps(&mut Entries::Session(&mut session), asks, formats);
    let [opened, held] = counts();
    if search.dry_run() {
        assert_eq!([opened, held], [before, held_before], "{case}: a dry run");
    } else {
        assert_eq!(opened - before, 1, "{case}: the opening opens the database");
        assert!(held > held_before, "{case}: the calls read the open one");
    }
    let alone = steps(&mut Entries::Alone(search, database), asks, formats);
    assert_eq!(over_session.len(), alone.len());
    for (step, alone) in over_session.into_iter().zip(&alone) {
        step.after_opening(&diagnostics, &files)
            .assert_as(alone, case);
    }
    alone
}

/// The outcome of the first `run_collect` of the query `n` of `assert_calls_as_alone`'s asks.
fn outcome(steps: &[Step], n: usize) -> &Outcome {
    let what = format!("BATCH_SIZE None, query {n}, run_collect");
    let step = steps.iter().find(|step| step.what == what).unwrap();
    match &step.gave {
        Gave::Collected(Ok(outcome)) => outcome,
        gave => panic!("{what}: {gave:?}"),
    }
}

/// The working directory of a child process of a test: a directory of its own, with `MADE`.
fn scratch(name: &str) -> TempDir {
    let dir = TempDir::unique(name);
    std::env::set_current_dir(&*dir).unwrap();
    std::fs::create_dir(MADE).unwrap();
    dir
}

/// The files of the taxonomy that the calls with `-taxids` and the subjects' names read.
fn taxonomy() -> PathBuf {
    tests_path("db_search/taxfilter")
}

// Each call of a session of `program` gives what its one-shot entry gives, for: hits; the same
// query twice; another query; one without a hit; several HSPs of a query and a subject; four
// queries of one call; two subjects of equal score at the cut of the hit list (a `-db` of two
// names, a database and a copy of it, which hold each hit twice); the lists of `-seqidlist` (whose
// warnings come with every call) and `-taxids`; and records of a reading that ended at an error.
fn every_call_as_alone(program: Program, test: &str) {
    let taxonomy = taxonomy();
    if !in_child(module_path!(), test, &[("BLASTDB", text(&taxonomy))]) {
        return;
    }
    let _dir = scratch("api-session-calls");
    let database = globins(program);
    let database = text(&database);
    let queries = globin_queries(program);
    let [first, second, without_hit, swapped] = [0, 1, 2, 3].map(|n| Ask::Records(&queries[n..=n]));
    let all = Ask::Records(&queries);

    let search = validate(program, &["-evalue", "1e-5"]).unwrap();
    let asks = [first, first, second, without_hit, swapped, all];
    let steps = assert_calls_as_alone(&search, database, &asks, &FORMATS);
    assert!(!outcome(&steps, 0).hsps.is_empty(), "hits");
    assert_ne!(outcome(&steps, 0).hsps, outcome(&steps, 2).hsps);
    assert!(outcome(&steps, 3).hsps.is_empty(), "no hits");
    let hsps = &outcome(&steps, 4).hsps;
    let mut pairs = hsps.windows(2).map(|pair| [pair[0].s_idx, pair[1].s_idx]);
    assert!(pairs.any(|[one, other]| one == other), "several HSPs");
    let batches = steps.iter().filter_map(|step| match &step.gave {
        Gave::Batches(Ok(batches)) => Some(batches.len()),
        _ => None,
    });
    assert_eq!(batches.max(), Some(queries.len()), "a batch per query");

    let twice = format!("{database} {}", copied_globins(program));
    let search = validate(program, &[]).unwrap();
    let [whole, doubled] = [database, &twice]
        .map(|database| run_collect(&search, first.inputs(database), &["6"]).unwrap());
    let tied = &doubled.hsps[0];
    let ties = doubled.hsps.iter().filter(|hsp| {
        hsp.rank != tied.rank && (hsp.raw_score, hsp.e_value) == (tied.raw_score, tied.e_value)
    });
    assert!(ties.count() > 0, "a tie at the cut");
    let search = validate(program, &["-max_target_seqs", "1", "-num_threads", "2"]).unwrap();
    let steps = assert_calls_as_alone(&search, &twice, &[first, all], &FORMATS);
    let kept = outcome(&steps, 0).hsps.len();
    assert!(0 < kept && kept < doubled.hsps.len(), "the cut");
    assert!(!outcome(&steps, 0).diagnostics.is_empty(), "a warning");

    let [_, protein] = proteins(program);
    let (list, taxid) = if protein {
        ("sl_tfp", "9443")
    } else {
        ("sl_tfn", "7742")
    };
    let list = tests_path(&format!("db_search/seqidlist/{list}.txt"));
    for (option, value) in [("-seqidlist", text(&list)), ("-taxids", taxid)] {
        let search = validate(program, &[option, value]).unwrap();
        let steps = assert_calls_as_alone(&search, database, &[first, all], &FORMATS);
        let restricted = outcome(&steps, 0);
        assert!(!restricted.hsps.is_empty(), "{option}");
        assert_eq!(!restricted.diagnostics.is_empty(), option == "-seqidlist");
        assert!(
            (&restricted.hsps, &restricted.query_stats) != (&whole.hsps, &whole.query_stats),
            "{option} leaves subjects out"
        );
    }

    let search = validate(program, &["-parse_deflines"]).unwrap();
    let mut bytes = query_bytes(program, "db_search/seqidlist/q_multi");
    let good = read_input_records(&search, &bytes, b"").unwrap();
    bytes.extend_from_slice(b"\n>bad\nACGTAC%%%%\n");
    let bad = read_input_records(&search, &bytes, b"").unwrap();
    assert!(matches!(bad.query_end, QueryEnd::Error(_)));
    let long = "q".repeat(300);
    let asks = [
        Ask::Read(&good, "some.fa"),
        Ask::Read(&bad, "some.fa"),
        Ask::Read(&good, &long),
        Ask::Read(&good, "some.fa"),
    ];
    let steps = assert_calls_as_alone(&search, database, &asks, &FORMATS);
    assert_eq!(outcome(&steps, 3), outcome(&steps, 0));
    let failed = steps.iter().filter(|step| {
        step.what.contains("query 1") && matches!(step.gave, Gave::Collected(Err(_)))
    });
    assert_eq!(failed.count(), 2, "the reader's error, at each batch size");
}

#[test]
fn blastp_calls_are_as_alone() {
    every_call_as_alone(Program::Blastp, "blastp_calls_are_as_alone");
}

#[test]
fn psiblast_calls_are_as_alone() {
    every_call_as_alone(Program::Psiblast, "psiblast_calls_are_as_alone");
}

#[test]
fn blastn_calls_are_as_alone() {
    every_call_as_alone(Program::Blastn, "blastn_calls_are_as_alone");
}

#[test]
fn blastx_calls_are_as_alone() {
    every_call_as_alone(Program::Blastx, "blastx_calls_are_as_alone");
}

#[test]
fn tblastn_calls_are_as_alone() {
    every_call_as_alone(Program::Tblastn, "tblastn_calls_are_as_alone");
}

#[test]
fn tblastx_calls_are_as_alone() {
    every_call_as_alone(Program::Tblastx, "tblastx_calls_are_as_alone");
}

// A blastn session searches records with packed letters as it searches the records themselves; a
// session of another program refuses them as each entry alone does, and its next call searches.
#[test]
fn calls_of_packed_queries_are_as_alone() {
    if !in_child(module_path!(), "calls_of_packed_queries_are_as_alone", &[]) {
        return;
    }
    let _dir = scratch("api-session-packed");
    let queries = globin_queries(Program::Blastn);
    let mut packed = PackedRecords::new();
    for query in &queries {
        packed.push(query.clone()).unwrap();
    }
    let database = globins(Program::Blastn);
    let search = validate(Program::Blastn, &["-evalue", "1e-5"]).unwrap();
    let records = Ask::Records(&queries);
    let asks = [records, Ask::Packed(&packed), records];
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
    assert!(!outcome(&steps, 0).hsps.is_empty(), "hits");
    assert_eq!(outcome(&steps, 1).hsps, outcome(&steps, 0).hsps);

    let proteins = globin_queries(Program::Blastp);
    let database = globins(Program::Blastp);
    let search = validate(Program::Blastp, &[]).unwrap();
    let asks = [Ask::Packed(&packed), Ask::Records(&proteins)];
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
    assert!(matches!(
        &steps[0].gave,
        Gave::Collected(Err(failed)) if matches!(failed.error, Error::Argv(_))
    ));
    assert!(!outcome(&steps, 1).hsps.is_empty(), "the next call");
}

// A psiblast session searches records, a PSSM, an alignment and a pattern in turn, each as alone;
// with an option that only an alignment takes, the calls of records are refused as alone.
#[test]
fn psiblast_calls_of_each_kind_of_query_are_as_alone() {
    let test = "psiblast_calls_of_each_kind_of_query_are_as_alone";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-psi");
    let database = tests_path("db_search/paja");
    let read = |name: &str| {
        let bytes = std::fs::read(tests_path(&format!("fasta/psiblast/{name}"))).unwrap();
        read_fasta(Program::Psiblast, Role::Query, &bytes).unwrap()
    };
    let [records, with_pattern] = ["q4c_tk_pol.faa", "ps8_e1_q3.faa"].map(read);
    let pattern = std::fs::read(tests_path("fixtures/phi/c2c.pat")).unwrap();
    let pssm = pssm_file("ps4_tk_paja");
    let alignment = tests_path("fixtures/msa/ps6_b_db_0.aln");
    let search = validate(Program::Psiblast, &["-num_iterations", "2"]).unwrap();
    let asks = [
        Ask::Records(&records),
        Ask::Pssm(&pssm),
        Ask::Pattern(&with_pattern[2..3], &pattern),
        Ask::Msa(&alignment),
        Ask::Records(&records),
    ];
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
    for n in 0..asks.len() {
        assert!(!outcome(&steps, n).hsps.is_empty(), "query {n} has hits");
    }
    assert!(outcome(&steps, 2).hsps[0].occurrence.is_some());

    let search = validate(Program::Psiblast, &["-msa_master_idx", "2"]).unwrap();
    let asks = [
        Ask::Msa(&alignment),
        Ask::Records(&records),
        Ask::Msa(&alignment),
    ];
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
    assert_eq!(outcome(&steps, 0), outcome(&steps, 2));
    let refused = steps.iter().filter(|step| step.what.contains("query 1"));
    assert!(refused.into_iter().all(|step| matches!(
        step.gave,
        Gave::Collected(Err(_)) | Gave::Written { end: Err(_), .. } | Gave::Batches(Err(_))
    )));
}

// Each call of a psiblast session writes its PSSM files, numbered from its first round; the
// opening writes none (`assert_calls_as_alone`).
#[test]
fn psiblast_calls_write_their_pssm_files_as_alone() {
    let test = "psiblast_calls_write_their_pssm_files_as_alone";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-pssm");
    let database = tests_path("db_search/paja");
    let bytes = std::fs::read(tests_path("fasta/psiblast/q4c_tk_pol.faa")).unwrap();
    let records = read_fasta(Program::Psiblast, Role::Query, &bytes).unwrap();
    let pssm = pssm_file("ps4_tk_paja");
    let argv = [
        "-num_iterations",
        "2",
        "-save_each_pssm",
        "-save_pssm_after_last_round",
        "-out_pssm",
        "made/p.asn",
        "-out_ascii_pssm",
        "made/p.txt",
    ];
    let search = validate(Program::Psiblast, &argv).unwrap();
    let one = Ask::Records(&records[..1]);
    let asks = [one, one, Ask::Pssm(&pssm), Ask::Records(&records)];
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &["6"]);
    let written: Vec<&String> = steps[0].files.keys().collect();
    assert_eq!(written, ["p.asn.1", "p.asn.2", "p.txt.1", "p.txt.2"]);
    assert_eq!(steps[0].files, steps[4].files, "the numbers start anew");
}

// PSI-TBLASTN: a PSSM whose posts fail the call's diagnostic stream
// (`ncbi_exception::main_diag_failbit`) and one whose error ends the search leave the calls after
// them as alone, warnings included.
#[test]
fn tblastn_calls_of_a_pssm_are_as_alone() {
    let test = "tblastn_calls_of_a_pssm_are_as_alone";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-tbn-pssm");
    let database = tests_path("db_search/tslice");
    let bytes = std::fs::read(tests_path("db_search/tslice_q.faa")).unwrap();
    let records = read_fasta(Program::Tblastn, Role::Query, &bytes).unwrap();
    let mute = pssm_file("d3bm_s01_size3_hdr3_mute");
    let failing = pssm_file("d3om_t04_dup_partial_id");
    let search = validate(Program::Tblastn, &["-max_target_seqs", "3"]).unwrap();
    let asks = [
        Ask::Records(&records[..2]),
        Ask::Pssm(&mute),
        Ask::Records(&records[..2]),
        Ask::Pssm(&failing),
        Ask::Records(&records),
    ];
    // LOSAT refuses the archive of a PSSM query of tblastn.
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS[..3]);
    assert!(!outcome(&steps, 0).hsps.is_empty(), "hits");
    assert!(!outcome(&steps, 1).hsps.is_empty(), "hits of the PSSM");
    assert_eq!(outcome(&steps, 0), outcome(&steps, 2));
    let failed = steps
        .iter()
        .find(|step| step.what.contains("query 3"))
        .unwrap();
    assert!(matches!(failed.gave, Gave::Collected(Err(_))));
}

// The text of a damaged taxonomy database, once in a run, comes with every call
// whose report looks a taxid up, as the one-shot entries write it, though the session holds the
// files open: a wrong magic number, and a last entry that ends past the data file. So does the
// warning of a missing taxonomy file for `-taxids`; one that is no database, or whose pages after
// the first are damaged, ends the opening as it ends a call alone.
#[test]
fn a_damaged_taxonomy_database_is_reported_by_every_call() {
    let test = "a_damaged_taxonomy_database_is_reported_by_every_call";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = scratch("api-session-taxdb");
    let bytes = std::fs::read(tests_path("db_search/x16_taxid_q2.faa")).unwrap();
    let records = read_fasta(Program::Blastp, Role::Query, &bytes).unwrap();
    let search = validate(Program::Blastp, &["-evalue", "1e-10"]).unwrap();
    let asks = [
        Ask::Records(&records[..1]),
        Ask::Records(&records[..1]),
        Ask::Records(&records),
    ];
    for (damaged, database, message) in [
        ("bad_magic", "x16_taxid", "wrong magic number"),
        (
            "offset_last_past_end",
            "x16_taxid_99990",
            "begins past the end of",
        ),
    ] {
        std::env::set_var("BLASTDB", tests_path("seqdb/taxdb").join(damaged));
        let database = tests_path("db_search").join(database);
        let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
        for step in steps {
            let written = step.diagnostics();
            assert!(
                String::from_utf8_lossy(&written).contains(message),
                "{damaged}: {}: the text",
                step.what
            );
        }
    }

    std::env::set_var("BLASTDB", &*dir);
    let taxids = "taxonomy4blast.sqlite3";
    let mut damaged = std::fs::read(taxonomy().join(taxids)).unwrap();
    damaged[4096..].fill(0xff);
    for program in PROGRAMS {
        let search = validate(program, &["-taxids", "9606"]).unwrap();
        let database = globins(program);
        let queries = globin_queries(program);
        let one = Ask::Records(&queries[..1]);
        let _ = std::fs::remove_file(taxids);
        let steps = assert_calls_as_alone(&search, text(&database), &[one, one], &["6"]);
        for step in steps {
            let written = step.diagnostics();
            assert!(
                String::from_utf8_lossy(&written).contains("requires additional data files"),
                "{program:?}: {}: the warning",
                step.what
            );
        }
        for file in [&b"no database"[..], &damaged] {
            std::fs::write(taxids, file).unwrap();
            let error = assert_opening_fails_as_alone(&search, text(&database), one);
            assert!(error.contains(crate::seqdb::tax_sqlite::REFUSAL), "{error}");
        }
    }
}

/// The opening of a session of `search` and `database` fails, with what the call of `ask` alone
/// gives for `-outfmt 0`: its error, its diagnostics and the file of `-logfile`. The error's text.
fn assert_opening_fails_as_alone(search: &Search, database: &str, ask: Ask<'_>) -> String {
    let mut diagnostics = Vec::<u8>::new();
    let error = open_session(search, database, &mut diagnostics).expect_err("the opening fails");
    let files = made_files();
    let alone = run_collect_written(search, ask.inputs(database), &["0"]).unwrap_err();
    assert_eq!(error, alone.error, "{search:?}");
    assert_eq!(
        String::from_utf8_lossy(&diagnostics),
        String::from_utf8_lossy(&alone.diagnostics),
        "{search:?}"
    );
    assert_eq!(files, made_files(), "{search:?}: the log");
    error.to_string()
}

/// Writes a registry file of the working directory that NCBI cannot read (a `.ncbirc` of one
/// byte, `start_tests`), whose post every start of the process then writes.
fn write_bad_registry() {
    let registry = if cfg!(windows) { "ncbi.ini" } else { ".ncbirc" };
    std::fs::write(registry, b"\xef").unwrap();
}

// The post about a registry file comes once, with the opening; a call has the messages of its own,
// and every other output is the one-shot entry's: the archive (`-outfmt 11`), which saves the
// messages of its run, holds none of the start's (it is the archive of a run without that file).
#[test]
fn the_start_s_messages_come_once_with_the_opening() {
    let test = "the_start_s_messages_come_once_with_the_opening";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-rc");
    let cases = PROGRAMS.map(|program| {
        let search = validate(program, &["-max_target_seqs", "3"]).unwrap();
        let database = text(&header_database(program)).to_string();
        let queries = header_queries(program);
        let inputs = Inputs::database(&queries, &database);
        let unposted = run_collect(&search, inputs, &FORMATS).unwrap();
        assert!(!unposted.diagnostics.is_empty(), "the call's warning");
        (search, database, queries, unposted)
    });
    write_bad_registry();
    for (search, database, queries, unposted) in cases {
        let mut start = Vec::<u8>::new();
        drop(open_session(&search, &database, &mut start).unwrap());
        assert!(!start.is_empty(), "the registry file is reported");
        let asks = [Ask::Records(&queries), Ask::Records(&queries[..1])];
        let steps = assert_calls_as_alone(&search, &database, &asks, &FORMATS);
        let alone = outcome(&steps, 0);
        assert_eq!(alone.reports, unposted.reports, "{search:?}");
        let posts = [&start[..], &unposted.diagnostics].concat();
        assert_eq!(alone.diagnostics, posts, "{search:?}");
    }
}

// The file of `-logfile`: the opening writes the start's messages there and each call appends its
// run's (tblastx; the other programs write those to their diagnostics), or an opening that fails
// its run's before its error.
#[test]
fn the_logfile_gets_what_the_calls_alone_write_there() {
    let test = "the_logfile_gets_what_the_calls_alone_write_there";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-log");
    let missing = "no_such_database";
    let argv = ["-max_target_seqs", "3", "-logfile", "made/log.txt"];
    for registry in [false, true] {
        if registry {
            write_bad_registry();
        }
        for program in [Program::Tblastx, Program::Blastn, Program::Psiblast] {
            let search = validate(program, &argv).unwrap();
            let database = header_database(program);
            let queries = header_queries(program);
            let one = Ask::Records(&queries[..1]);
            let asks = [one, one, Ask::Records(&queries)];
            let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
            let log = &steps[0].files["log.txt"];
            assert_eq!(!log.is_empty(), registry || program == Program::Tblastx);
            let diagnostics = steps[0].diagnostics();
            assert_eq!(diagnostics.is_empty(), program == Program::Tblastx);
            assert_opening_fails_as_alone(&search, missing, one);
        }
    }
}

// A dry run ends before the database: the opening opens none, and the calls end as alone, with the
// start's messages and the file of `-logfile`.
#[test]
fn a_dry_run_opens_no_database() {
    let test = "a_dry_run_opens_no_database";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-dry");
    for registry in [false, true] {
        if registry {
            write_bad_registry();
        }
        for argv in [&["-dryrun"][..], &["-dryrun", "-logfile", "made/log.txt"]] {
            for program in [Program::Blastp, Program::Tblastx] {
                let search = validate(program, argv).unwrap();
                let queries = header_queries(program);
                let asks = [Ask::Records(&queries[..1]), Ask::Records(&queries)];
                assert_calls_as_alone(&search, "no_such_database", &asks, &FORMATS);
            }
        }
    }
}

// The opening parses psiblast's options of an alignment with an alignment as the query and reads
// none (`Search::opening`), also where `-logfile` has the name that the parse gives it; it makes no
// PSSM file. A call names the alignment.
#[test]
fn a_psiblast_opening_reads_no_alignment_and_writes_no_pssm() {
    let test = "a_psiblast_opening_reads_no_alignment_and_writes_no_pssm";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let dir = crate::utils::test_dir::TempDir::unique("api-session-msa");
    std::env::set_current_dir(&*dir).unwrap();
    let database = tests_path("db_search/paja");
    let alignment = tests_path("fixtures/msa/ps6_b_db_0.aln");
    let search = validate(
        Program::Psiblast,
        &[
            "-msa_master_idx",
            "2",
            "-logfile",
            "alignment",
            "-out_ascii_pssm",
            "matrix.txt",
        ],
    )
    .unwrap();
    let mut session = open_session(&search, text(&database), &mut Vec::<u8>::new()).unwrap();
    assert_eq!(counts(), [1, 0]);
    assert!(!Path::new("matrix.txt").exists());
    let queries = Queries::msa(&alignment);
    let outcome = session.run_collect(queries, &["6"]).unwrap();
    let matrix = std::fs::read("matrix.txt").unwrap();
    assert_eq!(counts()[0], 1);
    std::fs::remove_file("matrix.txt").unwrap();
    let inputs = Inputs::msa_database(&alignment, text(&database));
    let alone = run_collect(&search, inputs, &["6"]).unwrap();
    assert!(!alone.hsps.is_empty());
    assert_eq!(outcome, alone);
    assert_eq!(matrix, std::fs::read("matrix.txt").unwrap());
}

// The opening's checks refuse what `run` refuses for every format, with its messages and its error:
// a database that is not there after an option's warning, an empty hit list. Options that only a
// format above 4 refuses (`-num_alignments 0`: no hit is saved) are left to the calls.
#[test]
fn an_opening_fails_as_run_and_only_where_every_format_does() {
    let query = header_queries(Program::Blastp);
    let there = header_database(Program::Blastp);
    let missing = tests_path("db_search/no_such_database");
    for (argv, database) in [
        (&["-max_target_seqs", "3"][..], &missing),
        (&["-num_alignments", "0", "-num_descriptions", "0"], &there),
    ] {
        let search = validate(Program::Blastp, argv).unwrap();
        let mut diagnostics = Vec::<u8>::new();
        let error =
            open_session(&search, text(database), &mut diagnostics).expect_err("the opening fails");
        let inputs = Inputs::database(&query, text(database));
        let alone = run_collect_written(&search, inputs, &["0"]).unwrap_err();
        assert_eq!(error, alone.error, "{argv:?}");
        assert_eq!(diagnostics, alone.diagnostics, "{argv:?}");
    }
    let search = validate(Program::Blastp, &["-num_alignments", "0"]).unwrap();
    let mut session = open_session(&search, text(&there), &mut Vec::<u8>::new()).unwrap();
    let inputs = Inputs::database(&query, text(&there));
    for format in ["6", "0"] {
        let call = session.run_collect_written(Queries::new(&query), &[format]);
        let alone = run_collect_written(&search, inputs, &[format]);
        assert_eq!(alone.is_ok(), format == "0");
        match (call, alone) {
            (Ok(call), Ok(alone)) => assert_eq!(call, alone),
            (Err(call), Err(alone)) => {
                assert_eq!(call.error, alone.error);
                assert_eq!(call.diagnostics, alone.diagnostics);
            }
            _ => panic!("the call ends as the search alone, -outfmt {format}"),
        }
    }
}

// The size of a query batch is read from the environment by each call, not by the opening.
#[test]
fn each_call_reads_the_query_batch_size() {
    let test = "each_call_reads_the_query_batch_size";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "x")]) {
        return;
    }
    let search = validate(Program::Blastp, &[]).unwrap();
    let database = header_database(Program::Blastp);
    let query = header_queries(Program::Blastp);
    let inputs = Inputs::database(&query, text(&database));
    let mut session = open_session(&search, text(&database), &mut Vec::<u8>::new()).unwrap();
    let refused = session.run_collect(Queries::new(&query), &["6"]).err();
    assert!(refused.is_some(), "`BATCH_SIZE=x` is no size");
    assert_eq!(refused, run_collect(&search, inputs, &["6"]).err());
    for size in ["10", "100000"] {
        std::env::set_var("BATCH_SIZE", size);
        let batches: Vec<_> = session.batches(Queries::new(&query)).unwrap().collect();
        let alone: Vec<_> = run_batches_written(&search, inputs).unwrap().collect();
        assert_eq!(batches.len(), if size == "10" { query.len() } else { 1 });
        assert_eq!(batches, alone);
    }
}

/// Options and inputs whose session differs from the plain one in the opening or in what a call
/// opens, and sessions on other threads.
#[path = "session_case_tests.rs"]
mod cases;
