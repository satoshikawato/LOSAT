use std::io::Write;

use crate::api::{
    read_fasta, read_input_records, run, run_batches, run_batches_written, run_collect,
    run_collect_written, run_makeblastdb, run_to_file, search_groups, validate, Batch, Error,
    Failed, FastaRecord, HspRecord, Inputs, Outcome, PackedRecords, Program, QueryEnd, Role,
    Search,
};
use crate::lib_child_support;
use crate::utils::test_dir::TempDir;

/// `count` letters of a fixed random sequence (one per `seed`).
fn letters(seed: u32, count: usize) -> Vec<u8> {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            b"ACGT"[(state >> 24) as usize % 4]
        })
        .collect()
}

/// `letters` with another base at every `step`th position.
fn mutated(letters: &[u8], step: usize) -> Vec<u8> {
    let mut copy = letters.to_vec();
    for base in copy.iter_mut().skip(step / 2).step_by(step) {
        *base = if *base == b'A' { b'C' } else { b'A' };
    }
    copy
}

fn reverse_complement(letters: &[u8]) -> Vec<u8> {
    let pair = |base: &u8| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    letters.iter().rev().map(pair).collect()
}

/// A FASTA record with lines of 60 letters.
fn record(title: &str, letters: &[u8]) -> Vec<u8> {
    let mut fasta = format!(">{title}\n").into_bytes();
    for line in letters.chunks(60) {
        fasta.extend_from_slice(line);
        fasta.push(b'\n');
    }
    fasta
}

/// Two FASTA sets that hold parts of the same sequences on both strands, with runs of `N`,
/// ambiguity codes, lower case, empty titles, records without letters, a `U` and a byte that the
/// reader leaves out with a message.
fn two_sets() -> [Vec<u8>; 2] {
    let (first, second) = (letters(1, 3000), letters(2, 1700));
    let mut a = [first[..1800].to_vec(), {
        let mut part = reverse_complement(&first[1000..2600]);
        for (at, code) in (40..).step_by(97).zip(*b"RYKMSWBDHVN") {
            part[at] = code;
        }
        part
    }];
    a[0][500..540].fill(b'N');
    a[0][900..1100].make_ascii_lowercase();
    a[0][300] = b'U';
    let mut a_second = second[..1500].to_vec();
    a_second[700] = b'!';
    let a = [
        record("a1 the first record", &a[0]),
        record("", &a[1]),
        record("a3", b""),
        record("a4", &a_second),
        record("", &second[200..900].to_ascii_lowercase()),
    ];
    let mut b_second = mutated(&second, 41);
    b_second[600..625].fill(b'N');
    b_second[1200] = b'R';
    let mut b_third = reverse_complement(&mutated(&second, 53));
    b_third[100..400].make_ascii_lowercase();
    let b = [
        record("", &mutated(&first[200..], 37)),
        record("b2 the second record", &b_second),
        record("", &b_third),
        record("b4", b""),
        record("b5 no hit", &letters(3, 800)),
    ];
    [a.concat(), b.concat()]
}

/// Two FASTA sets of parts of one sequence, each record longer than 1,100 letters: definition lines
/// that differ from `>` and their title (white space after `>` and at the end, a control byte), and
/// a first record of the second set without a definition line.
fn long_sets() -> [Vec<u8>; 2] {
    let first = letters(4, 2400);
    let mut a_first = first[..1900].to_vec();
    a_first[400..430].fill(b'N');
    a_first[700..800].make_ascii_lowercase();
    let a = [
        record("  c1 two spaces", &a_first),
        record(
            "c2 control\u{1}tail  ",
            &reverse_complement(&first[300..2300]),
        ),
    ];
    let b = [
        record("", &mutated(&first[100..], 43))[2..].to_vec(),
        record("\td2 a tab", &mutated(&first[..1500], 31)),
    ];
    [a.concat(), b.concat()]
}

/// Whether the test `test` runs here: in a child process, whose query batches hold 2,000 letters.
fn in_child(test: &str) -> bool {
    lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "2000")])
}

/// What a call wrote and how it ended.
struct Ran {
    result: Result<(), Error>,
    /// The reports with their formats, or the files that the call made with their names.
    reports: Vec<(String, Vec<u8>)>,
    diagnostics: String,
}

impl Ran {
    /// The first report.
    fn report(&self) -> String {
        String::from_utf8_lossy(&self.reports[0].1).into_owned()
    }

    /// Whether the call ended without an error and wrote something to each report.
    fn has_reports(&self) -> bool {
        self.result.is_ok() && self.reports.iter().all(|(_, bytes)| !bytes.is_empty())
    }
}

/// For the messages of a failed assertion: the start of each report as text.
impl std::fmt::Debug for Ran {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}, diagnostics {:?}", self.result, self.diagnostics)?;
        for (name, bytes) in &self.reports {
            let start = String::from_utf8_lossy(&bytes[..bytes.len().min(400)]);
            write!(f, "\nreport {name}, {} bytes: {start:?}", bytes.len())?;
        }
        Ok(())
    }
}

fn ran(search: &Search, inputs: Inputs<'_>, formats: &[&str]) -> Ran {
    let mut texts: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics = Vec::new();
    let mut reports: Vec<(&str, &mut (dyn Write + Send))> = formats
        .iter()
        .zip(&mut texts)
        .map(|(format, text)| (*format, text as &mut (dyn Write + Send)))
        .collect();
    let result = run(search, inputs, &mut reports, &mut diagnostics);
    let names = formats.iter().map(|format| format.to_string());
    Ran {
        result,
        reports: names.zip(texts).collect(),
        diagnostics: String::from_utf8_lossy(&diagnostics).into_owned(),
    }
}

/// The call of `run_to_file` in the empty directory `dir`, which it leaves empty: the calls to
/// compare write to one path, as the master file of outfmt 13 and 14 names its side files.
fn ran_to_file(search: &Search, inputs: Inputs<'_>, format: &str, dir: &TempDir) -> Ran {
    let mut diagnostics = Vec::new();
    let result = run_to_file(search, inputs, format, &dir.join("out"), &mut diagnostics);
    let files = std::fs::read_dir(dir).unwrap();
    let mut reports: Vec<_> = files
        .map(|file| {
            let path = file.unwrap().path();
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            let bytes = std::fs::read(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            (name, bytes)
        })
        .collect();
    reports.sort();
    Ran {
        result,
        reports,
        diagnostics: String::from_utf8_lossy(&diagnostics).into_owned(),
    }
}

/// Fails where the two calls differ; for a report, with the letters around the first difference.
fn assert_same(found: &Ran, expected: &Ran, what: &str) {
    assert_eq!(found.result, expected.result, "{what}");
    assert_eq!(found.diagnostics, expected.diagnostics, "{what}");
    let names =
        |ran: &Ran| -> Vec<String> { ran.reports.iter().map(|(name, _)| name.clone()).collect() };
    assert_eq!(names(found), names(expected), "{what}");
    for ((name, found), (_, expected)) in found.reports.iter().zip(&expected.reports) {
        if found == expected {
            continue;
        }
        let same = found.iter().zip(expected).take_while(|(a, b)| a == b);
        let at = same.count();
        let near = |bytes: &[u8]| {
            let end = bytes.len().min(at + 80);
            String::from_utf8_lossy(&bytes[at.saturating_sub(80)..end]).into_owned()
        };
        panic!(
            "{what}: report {name} differs at byte {at}:\n{:?}\nin place of\n{:?}",
            near(found),
            near(expected)
        );
    }
}

/// The steps of `run_batches_written` and what the failed one wrote before its error.
type Steps = Result<(Vec<Result<Batch, Error>>, Vec<u8>), Failed>;

fn steps(search: &Search, inputs: Inputs<'_>) -> Steps {
    let mut batches = run_batches_written(search, inputs)?;
    let steps = batches.by_ref().collect();
    Ok((steps, batches.failed_diagnostics().to_vec()))
}

/// The batches of a run that ended without an error.
fn batches(steps: Steps) -> Vec<Batch> {
    let (steps, _) = steps.unwrap();
    steps.into_iter().map(Result::unwrap).collect()
}

/// Fails at the first HSP records of two results that differ.
fn assert_same_hsps(found: &[HspRecord], expected: &[HspRecord], what: &str) {
    for (found, expected) in found.iter().zip(expected) {
        assert_eq!(found, expected, "{what}");
    }
    assert_eq!(found.len(), expected.len(), "{what}");
}

/// The queries whose HSP records show the subject `id`.
fn queries_of_subject(hsps: &[HspRecord], id: &str) -> Vec<usize> {
    let shown = hsps
        .iter()
        .filter(|hsp| hsp.subject_id.to_string_lossy() == id);
    let mut queries: Vec<usize> = shown.map(|hsp| hsp.q_idx).collect();
    queries.dedup();
    queries
}

/// One set of records in the forms that a caller can hold.
struct Held {
    name: &'static str,
    query: Vec<FastaRecord>,
    subject: Vec<FastaRecord>,
    packed: PackedRecords,
}

impl Held {
    /// The records of `read_fasta` for each role, and `PackedRecords::read`.
    fn read(name: &'static str, fasta: &[u8]) -> Self {
        let read = |role| read_fasta(Program::Blastn, role, fasta).unwrap();
        Self {
            name,
            query: read(Role::Query),
            subject: read(Role::Subject),
            packed: PackedRecords::read(Program::Blastn, fasta).unwrap(),
        }
    }

    /// The same set with the caller's `records` after its own.
    fn and(mut self, name: &'static str, records: &[FastaRecord]) -> Self {
        self.name = name;
        self.query.extend_from_slice(records);
        self.subject.extend_from_slice(records);
        for record in records {
            self.packed.push(record.clone()).unwrap();
        }
        self
    }

    /// The caller's `records`, the same for both roles.
    fn own(name: &'static str, records: &[FastaRecord]) -> Self {
        Self {
            name,
            query: Vec::new(),
            subject: Vec::new(),
            packed: PackedRecords::new(),
        }
        .and(name, records)
    }

    fn against<'a>(&'a self, subject: &'a Held) -> Call<'a> {
        Call {
            what: format!("{} against {}", self.name, subject.name),
            records: Inputs::new(&self.query, &subject.subject),
            packed: Inputs::packed(&self.packed, &subject.packed),
        }
    }

    fn against_database<'a>(&'a self, name: &'a str) -> Call<'a> {
        Call {
            what: format!("{} against a database", self.name),
            records: Inputs::database(&self.query, name),
            packed: Inputs::packed_database(&self.packed, name),
        }
    }
}

/// The inputs of a call as records with their letters and as packed records.
struct Call<'a> {
    what: String,
    records: Inputs<'a>,
    packed: Inputs<'a>,
}

impl<'a> Call<'a> {
    /// Runs a call on the records and on the packed records, fails where they differ, and gives
    /// the records' one.
    fn both(
        &self,
        argv: &[&str],
        formats: &[&str],
        call: impl Fn(&Search, Inputs<'_>) -> Ran,
    ) -> Ran {
        let search = validate(Program::Blastn, argv).unwrap();
        let expected = call(&search, self.records);
        let found = call(&search, self.packed);
        let what = format!("{}, {argv:?}, outfmt {formats:?}", self.what);
        assert_same(&found, &expected, &what);
        expected
    }

    /// `run` with `argv`, `threads` and `formats`.
    fn same(&self, argv: &[&str], threads: &str, formats: &[&str]) -> Ran {
        let argv = [argv, &["-num_threads", threads]].concat();
        self.both(&argv, formats, |search, inputs| {
            ran(search, inputs, formats)
        })
    }

    /// `run_to_file` with `argv` and `format` at 4 threads.
    fn same_files(&self, argv: &[&str], format: &str) -> Ran {
        let argv = [argv, &["-num_threads", "4"]].concat();
        let dir = TempDir::unique("packed-files");
        self.both(&argv, &[format], |search, inputs| {
            ran_to_file(search, inputs, format, &dir)
        })
    }

    /// `run_collect_written` with `argv`, `threads` and `formats`, as `both`.
    fn collected(&self, argv: &[&str], threads: &str, formats: &[&str]) -> Result<Outcome, Failed> {
        let argv = [argv, &["-num_threads", threads]].concat();
        let search = validate(Program::Blastn, &argv).unwrap();
        let [found, expected] =
            [self.packed, self.records].map(|inputs| run_collect_written(&search, inputs, formats));
        let what = format!("{}, {argv:?}, collected outfmt {formats:?}", self.what);
        if let (Ok(found), Ok(expected)) = (&found, &expected) {
            assert_same_hsps(&found.hsps, &expected.hsps, &what);
            assert_eq!(found.query_stats, expected.query_stats, "{what}");
            assert_eq!(found.diagnostics, expected.diagnostics, "{what}");
        }
        assert!(
            found == expected,
            "{what}: {found:?}\nin place of\n{expected:?}"
        );
        expected
    }

    /// Every step of `run_batches_written` with `argv` and `threads`, as `both`.
    fn batches(&self, argv: &[&str], threads: &str) -> Steps {
        let argv = [argv, &["-num_threads", threads]].concat();
        let search = validate(Program::Blastn, &argv).unwrap();
        let [found, expected] = [self.packed, self.records].map(|inputs| steps(&search, inputs));
        let what = format!("{}, {argv:?}, batches", self.what);
        if let (Ok((found, _)), Ok((expected, _))) = (&found, &expected) {
            for (found, expected) in found.iter().zip(expected) {
                if let (Ok(found), Ok(expected)) = (found, expected) {
                    assert_eq!(found.query_indices, expected.query_indices, "{what}");
                    assert_same_hsps(&found.hsps, &expected.hsps, &what);
                }
            }
        }
        assert!(
            found == expected,
            "{what}: {found:?}\nin place of\n{expected:?}"
        );
        expected
    }

    /// The same call, which asks for the subjects' rows of the description table.
    fn with_rows(self) -> Self {
        self.with(|inputs| inputs.subject_rows(true))
    }

    /// The same call, both of whose inputs `change` changes.
    fn with(self, change: impl Fn(Inputs<'a>) -> Inputs<'a>) -> Self {
        Self {
            what: self.what,
            records: change(self.records),
            packed: change(self.packed),
        }
    }
}

/// Every `-outfmt` number.
const NUMBERS: [&str; 19] = [
    "0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16",
    "17", "18",
];

/// Formats whose columns or fields need the letters or the lengths of the records, each letter
/// column alone.
const WITH_COLUMNS: [&str; 9] = [
    "6 qseqid sseqid qseq",
    "6 qseqid sseqid sseq",
    "6 qseqid sseqid btop",
    "6 qseqid sseqid qlen slen qcovs qcovhsp qcovus",
    "7 std qseq sseq",
    "10 std qseq sseq",
    "17 SQ",
    "17 SR",
    "17 SQ SR",
];

/// One format of each way in which a search holds its query letters.
const KINDS: [&str; 4] = ["0", "6", "11", "17 SQ SR"];

/// The longest value of the last column of a tabular report without its gaps.
fn longest_last_column(report: &str) -> usize {
    let letters = |line: &str| {
        let value = line.rsplit('\t').next().unwrap_or("");
        value.bytes().filter(|&letter| letter != b'-').count()
    };
    report.lines().map(letters).max().unwrap_or(0)
}

/// `call` in every format that `run` writes at 4 threads and in `KINDS` at 1 thread, and what
/// shows that it reaches hits and letters.
fn assert_every_format(call: &Call<'_>) {
    for format in NUMBERS.iter().chain(&WITH_COLUMNS) {
        let ran = call.same(&[], "4", &[*format]);
        match *format {
            // Refused by `run`: the side files need the name of a file.
            "13" | "14" => assert!(ran.result.is_err(), "{ran:?}"),
            // Without a taxonomy database the organism report may be an error.
            "18" => {}
            _ => assert!(ran.has_reports(), "{}, outfmt {format}: {ran:?}", call.what),
        }
    }
    let [pairwise, table, archive, sam] = KINDS.map(|format| call.same(&[], "1", &[format]));
    assert!(pairwise.report().contains("\nSbjct "));
    assert!(table.report().lines().count() > 3, "{table:?}");
    assert!(archive.report().contains("\"DefLine\""));
    // The archive and the rows hold the letters, and `SQ` adds them.
    let rows = call.same(&[], "1", &["6 qseqid sseqid qseq"]);
    assert!(longest_last_column(&rows.report()) > 500, "{rows:?}");
    assert_ne!(sam.report(), call.same(&[], "1", &["17"]).report());
}

#[test]
fn every_format_gives_the_report_of_the_records() {
    if !in_child("every_format_gives_the_report_of_the_records") {
        return;
    }
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    for call in [a.against(&b), b.against(&a)] {
        assert_every_format(&call);
        let table = call.same(&[], "4", &["6"]);
        // Hits of records without a title in both roles, the reader's messages, several batches.
        assert!(table.report().contains("Query_"), "{table:?}");
        assert!(table.report().contains("Subject_"), "{table:?}");
        assert!(table.diagnostics.contains("invalid residues"), "{table:?}");
        let search = validate(Program::Blastn, &[]).unwrap();
        assert!(run_batches(&search, call.records).unwrap().count() > 1);
    }
    // One set as the queries and the subjects of a search.
    for format in ["0", "3", "6", "11"] {
        assert!(a.against(&a).same(&[], "4", &[format]).has_reports());
    }
}

#[test]
fn every_format_gives_the_files_of_the_records() {
    if !in_child("every_format_gives_the_files_of_the_records") {
        return;
    }
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    for call in [a.against(&b), b.against(&a)] {
        for format in NUMBERS.into_iter().chain(["17 SQ SR"]) {
            let ran = call.same_files(&[], format);
            match format {
                "13" | "14" => assert!(ran.has_reports() && ran.reports.len() > 2, "{ran:?}"),
                "18" => {}
                _ => assert!(ran.has_reports() && ran.reports.len() == 1, "{ran:?}"),
            }
        }
    }
}

#[test]
fn options_give_the_report_of_the_records() {
    if !in_child("options_give_the_report_of_the_records") {
        return;
    }
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    let [c, d] = long_sets();
    let (c, d) = (Held::read("c", &c), Held::read("d", &d));
    let calls = [a.against(&b), b.against(&a)];
    let long_calls = [c.against(&d), d.against(&c)];
    let query_loc = ["-query_loc", "201-1100"];
    let subject_loc = ["-subject_loc", "201-1100"];
    let both = [query_loc, subject_loc].concat();
    let none: &[&str] = &[];
    let blastn: &[&str] = &["-task", "blastn"];
    // The options, the options that they must differ from, and the calls.
    for (options, other, calls) in [
        (blastn, none, &calls),
        (&["-task", "dc-megablast"], none, &calls),
        (&["-task", "blastn-short"], none, &calls),
        (&["-task", "blastn", "-lcase_masking"], blastn, &calls),
        (&["-strand", "plus"], none, &calls),
        (&["-strand", "minus"], none, &calls),
        (&["-max_target_seqs", "1"], none, &calls),
        (&query_loc, none, &long_calls),
        (&subject_loc, none, &long_calls),
        (&both, &query_loc, &long_calls),
    ] {
        let mut differs = false;
        for call in calls {
            for format in KINDS {
                assert!(
                    call.same(options, "4", &[format]).has_reports(),
                    "{}, {options:?}, outfmt {format}",
                    call.what
                );
            }
            let [table, before] = [options, other].map(|argv| call.same(argv, "1", &["6"]));
            differs |= table.report() != before.report();
        }
        assert!(differs, "{options:?} gives the report of {other:?}");
    }
    // Ranges that end past a record or meet one without letters, whatever the search makes of them.
    for options in [&query_loc[..], &subject_loc, &both] {
        for call in &calls {
            for format in KINDS {
                call.same(options, "4", &[format]);
            }
        }
    }
}

#[test]
fn the_calls_that_hand_over_records_give_those_of_the_records() {
    if !in_child("the_calls_that_hand_over_records_give_those_of_the_records") {
        return;
    }
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    let [c, d] = long_sets();
    let (c, d) = (Held::read("c", &c), Held::read("d", &d));
    let calls = [a.against(&b), b.against(&a)].map(Call::with_rows);
    let long_calls = [c.against(&d), d.against(&c)].map(Call::with_rows);
    let query_loc = ["-query_loc", "201-1100"];
    let subject_loc = ["-subject_loc", "201-1100"];
    let both = [query_loc, subject_loc].concat();
    let none: &[&str] = &[];
    let one: &[&str] = &["-max_target_seqs", "1"];
    // The options, the options that they must differ from, the calls, and whether one of them has
    // several batches.
    for (options, other, calls, several) in [
        (none, one, &calls, true),
        (one, none, &calls, true),
        (&["-task", "blastn"], none, &calls, true),
        (&query_loc, none, &long_calls, false),
        (&subject_loc, none, &long_calls, false),
        (&both, &query_loc, &long_calls, false),
    ] {
        let mut differs = false;
        let mut most = 0;
        for call in calls {
            for threads in ["1", "4"] {
                let table = call.collected(options, threads, &["6"]).unwrap();
                assert!(table.hsps.len() > 1, "{}, {options:?}", call.what);
                let row = |hsp: &HspRecord| hsp.query_aligned.clone().unwrap_or_default();
                assert!(table.hsps.iter().all(|hsp| row(hsp).len() == hsp.length));
                assert!(table.hsps.iter().all(|hsp| hsp.query_length > 0));
                let batches = batches(call.batches(options, threads));
                most = most.max(batches.len());
                let hsps: Vec<HspRecord> =
                    batches.into_iter().flat_map(|batch| batch.hsps).collect();
                assert_same_hsps(&hsps, &table.hsps, &format!("{}, {options:?}", call.what));
                let before = call.collected(other, threads, &["6"]).unwrap();
                differs |= table.hsps != before.hsps;
            }
            // A format of each way in which a search holds its query letters, two searches of a
            // call where the hit list sizes differ.
            for formats in [&["0"][..], &["17 SQ SR", "6"], &["11", "5"]] {
                let outcome = call.collected(options, "4", formats).unwrap();
                assert!(outcome
                    .reports
                    .iter()
                    .all(|report| !report.bytes.is_empty()));
            }
        }
        assert!(differs, "{options:?} gives the records of {other:?}");
        assert_eq!(most > 1, several, "{options:?}: {most} batches");
    }
    // Ranges that end past a record, skip one or meet one without letters, whatever the search
    // makes of them.
    for options in [
        &query_loc[..],
        &subject_loc,
        &both,
        &["-query_loc", "1000-1500"],
    ] {
        for call in &calls {
            let _ = call.collected(options, "4", &["6", "0"]);
            let _ = call.batches(options, "4");
        }
    }
}

#[test]
fn one_collected_call_of_every_format_gives_that_of_the_records() {
    if !in_child("one_collected_call_of_every_format_gives_that_of_the_records") {
        return;
    }
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    let formats: Vec<&str> = NUMBERS
        .into_iter()
        .filter(|format| !["13", "14", "18"].contains(format))
        .chain(WITH_COLUMNS)
        .collect();
    let sizes = ["-num_descriptions", "1", "-num_alignments", "1"];
    for call in [a.against(&b), b.against(&a), a.against(&a)] {
        for options in [&[][..], &sizes] {
            let outcome = call.collected(options, "4", &formats).unwrap();
            assert_eq!(outcome.reports.len(), formats.len());
            assert!(outcome
                .reports
                .iter()
                .all(|report| !report.bytes.is_empty()));
            let spans = |report: &crate::api::Report| report.spans.iter().flatten().count();
            assert!(outcome.reports.iter().any(|report| spans(report) > 1));
        }
        // The IDs that the reader makes, of queries of a later batch too.
        let batches = batches(call.batches(&[], "1"));
        let later = batches.iter().filter(|batch| batch.query_indices.start > 0);
        let generated = later
            .flat_map(|batch| &batch.hsps)
            .filter(|hsp| hsp.query_id.to_string_lossy() == format!("Query_{}", hsp.q_idx + 1));
        assert!(generated.count() > 0, "{}", call.what);
    }
}

#[test]
fn the_archive_holds_the_definition_lines_as_read() {
    if !in_child("the_archive_holds_the_definition_lines_as_read") {
        return;
    }
    let [c, d] = long_sets();
    let (c, d) = (Held::read("c", &c), Held::read("d", &d));
    let mut archives = String::new();
    for call in [c.against(&d), d.against(&c)] {
        for threads in ["1", "4"] {
            for format in ["11", "0", "5"] {
                let ran = call.same(&[], threads, &[format]);
                assert!(ran.has_reports(), "{ran:?}");
                if format == "11" {
                    archives.push_str(&ran.report());
                }
            }
        }
    }
    // Lines that the titles do not give.
    assert!(archives.contains("\">  c1 two spaces\""), "{archives}");
    assert!(archives.contains("\"c1 two spaces\""), "{archives}");
    // The first record of `d` is one without a definition line, and it is searched.
    assert!(d.query[0].title.is_empty());
    let table = d.against(&c).same(&[], "4", &["6"]);
    assert!(table.report().contains("Query_1\t"), "{table:?}");
}

#[test]
fn several_formats_in_one_call_give_the_reports_of_the_records() {
    if !in_child("several_formats_in_one_call_give_the_reports_of_the_records") {
        return;
    }
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    // Two hit list sizes: two searches of one call.
    let sizes = ["-num_descriptions", "1", "-num_alignments", "1"];
    let search = validate(Program::Blastn, &sizes).unwrap();
    assert_eq!(search_groups(&search.any_subject(), &[0, 6], None).len(), 2);
    for (options, formats) in [
        (&[][..], &["6", "0"][..]),
        (&[], &["0", "6"]),
        (&[], &["6", "6 qseqid qseq"]),
        (&[], &["11", "6", "5"]),
        (&[], &["6", "10", "17 SQ SR"]),
        (&sizes, &["0", "6"]),
    ] {
        for call in [a.against(&b), b.against(&a)] {
            for threads in ["1", "4"] {
                let ran = call.same(options, threads, formats);
                assert!(ran.has_reports(), "{}, {formats:?}: {ran:?}", call.what);
            }
        }
    }
}

/// The name of the database `name` made in `dir` of the records of `fasta` with `options`.
fn made_database(dir: &TempDir, name: &str, fasta: &[u8], options: &[&str]) -> String {
    let input = dir.join(format!("{name}.fna"));
    std::fs::write(&input, fasta).unwrap();
    let [input, database] = [input, dir.join(name)].map(|path| path.display().to_string());
    let argv = ["-in", &input, "-dbtype", "nucl", "-out", &database];
    run_makeblastdb(
        &[&argv, options].concat(),
        &mut std::io::empty(),
        &mut Vec::new(),
        &mut Vec::new(),
    )
    .unwrap();
    database
}

#[test]
fn a_database_search_gives_the_report_of_the_records() {
    if !in_child("a_database_search_gives_the_report_of_the_records") {
        return;
    }
    let dir = TempDir::unique("packed-db");
    let fasta = [
        record("e1 the first sequence", &mutated(&letters(1, 3000), 37)),
        record("e2", &reverse_complement(&mutated(&letters(2, 1700), 41))),
        record("e3", &mutated(&letters(4, 2400), 43)),
        record("e4", &mutated(&letters(1, 2000), 29)),
    ];
    let database = made_database(&dir, "db", &fasta.concat(), &[]);
    let (a, c) = (
        Held::read("a", &two_sets()[0]),
        Held::read("c", &long_sets()[0]),
    );
    let (short, long) = (a.against_database(&database), c.against_database(&database));
    assert_every_format(&short);
    for format in ["13", "14"] {
        let files = short.same_files(&[], format);
        assert!(files.has_reports() && files.reports.len() > 2, "{files:?}");
    }
    for (call, options) in [
        (&short, ["-max_target_seqs", "1"]),
        (&short, ["-filtering_db", &database]),
        (&long, ["-query_loc", "201-1100"]),
    ] {
        for format in KINDS {
            call.same(&options, "4", &[format]);
        }
        for argv in [&options[..], &[]] {
            let outcome = call.collected(argv, "4", &["6", "5"]).unwrap();
            let batches = batches(call.batches(argv, "4"));
            let hsps = batches.iter().map(|batch| batch.hsps.len()).sum::<usize>();
            assert!(hsps > 1 && hsps == outcome.hsps.len(), "{argv:?}");
        }
        let [with, without] = [&options[..], &[]].map(|argv| call.same(argv, "1", &["6"]));
        assert_eq!(with.result, Ok(()), "{options:?}");
        assert_ne!(with.report(), without.report(), "{options:?}");
    }
}

// The packed cell of `local_blast_tests::scope_spans`'s openings (line LIB-SESSION `Held`,
// `api::held`): the searches of a call's format groups (`-num_alignments 5`: outfmt 0 and 6 are
// two) and of its query batches read the one database that the call opened.
#[test]
fn a_call_opens_its_database_once_as_for_the_records() {
    if !in_child("a_call_opens_its_database_once_as_for_the_records") {
        return;
    }
    use std::sync::atomic::Ordering::Relaxed;
    let dir = TempDir::unique("packed-openings");
    let out = TempDir::unique("packed-openings-out");
    let sequence = letters(4, 2400);
    let database = made_database(&dir, "db", &record("e1", &mutated(&sequence, 43)), &[]);
    let queries = [record("q1", &sequence), record("q2", &sequence)].concat();
    let queries = Held::read("two batches", &queries);
    let call = queries.against_database(&database);
    let search = validate(Program::Blastn, &["-num_alignments", "5"]).unwrap();
    // The openings of the database in `calls` and the searches there that read the one held.
    let counted = |calls: &dyn Fn(Inputs<'_>), inputs| {
        let counters = [
            &crate::algorithm::common::database::SEARCH_OPENINGS,
            &crate::seqdb::held::HELD_SEARCHES,
        ];
        let before = counters.map(|counter| counter.load(Relaxed));
        calls(inputs);
        [0, 1].map(|at| counters[at].load(Relaxed) - before[at])
    };
    let calls: [(&str, bool, &dyn Fn(Inputs<'_>)); 4] = [
        ("run", true, &|inputs| {
            assert_eq!(ran(&search, inputs, &["0", "6"]).result, Ok(()));
        }),
        ("run_to_file", false, &|inputs| {
            assert_eq!(ran_to_file(&search, inputs, "6", &out).result, Ok(()));
        }),
        ("run_collect", true, &|inputs| {
            let outcome = run_collect(&search, inputs, &["0", "6"]).unwrap();
            assert!(!outcome.hsps.is_empty());
        }),
        ("run_batches", true, &|inputs| {
            assert_eq!(batches(steps(&search, inputs)).len(), 2);
        }),
    ];
    for (name, several, calls) in calls {
        let [packed, records] = [call.packed, call.records].map(|inputs| counted(calls, inputs));
        assert_eq!(packed, records, "{name}");
        assert_eq!(
            (packed[0], packed[1] > 0),
            (1, several),
            "{name}: {packed:?}"
        );
    }
}

#[test]
fn a_database_with_the_ids_of_queries_gives_the_results_of_the_records() {
    if !in_child("a_database_with_the_ids_of_queries_gives_the_results_of_the_records") {
        return;
    }
    // Eight queries of parts of one sequence, three to a batch: each meets every sequence.
    let sequence = letters(1, 900);
    let query = |number: usize| mutated(&sequence, 30 + number);
    let fasta: Vec<Vec<u8>> = (1..=8).map(|number| record("", &query(number))).collect();
    // The queries that the caller names, which are not at the places of their numbers.
    let named = [
        "k1", "Query_2", "Query_7", "k4", "Query_5", "k6", "k7", "k8",
    ];
    let own: Vec<FastaRecord> = named
        .iter()
        .zip(1..)
        .map(|(name, place)| {
            let number = name.strip_prefix("Query_").map(|n| n.parse().unwrap());
            FastaRecord::new(*name, b"", &query(number.unwrap_or(place)))
        })
        .collect();
    let sets = [
        Held::read("read queries", &fasta.concat()),
        Held::own("pushed queries", &own),
    ];
    let dir = TempDir::unique("packed-found");
    let ids = ["Query_2", "Query_5", "Query_7"];
    // Sequences that are the queries of their ids, then others.
    for (same, letters_of) in [(true, 0), (false, 9)] {
        let mut sequences = record("e1", &query(20));
        for (id, number) in ids.iter().zip([2, 5, 7]) {
            sequences.extend(record(id, &query(number + letters_of)));
        }
        for parsed in [&[][..], &["-parse_seqids"]] {
            let name = format!("same-{same}-parsed-{}", !parsed.is_empty());
            let database = made_database(&dir, &name, &sequences, parsed);
            for held in &sets {
                let call = held.against_database(&database);
                for format in ["5", "0", "6", "11", "17 SQ", "17 SQ SR"] {
                    for threads in ["1", "4"] {
                        let ran = call.same(&[], threads, &[format]);
                        if same {
                            assert!(ran.has_reports(), "{name}, outfmt {format}: {ran:?}");
                        }
                    }
                    let _ = call.collected(&[], "4", &[format]);
                }
                let _ = call.collected(&[], "4", &["5", "6"]);
                let steps = call.batches(&[], "4");
                if same {
                    let batches = batches(steps);
                    assert_eq!(batches.len(), 3, "{name}");
                    // A query of the second batch meets the sequences with the ids of queries of
                    // the batches before, of its own and after.
                    for id in ids {
                        let queries = queries_of_subject(&batches[1].hsps, id);
                        assert_eq!(queries, [3, 4, 5], "{name}, {}, {id}", call.what);
                    }
                }
            }
        }
    }
}

#[test]
fn pushed_records_keep_their_ids_in_both_roles() {
    if !in_child("pushed_records_keep_their_ids_in_both_roles") {
        return;
    }
    let sequence = letters(1, 3000);
    let mut mixed = sequence[600..2200].to_vec();
    mixed[200..260].fill(b'N');
    mixed[500..700].make_ascii_lowercase();
    mixed[800] = b'-';
    mixed[900] = b'r';
    // IDs of the caller, two of them of the form of the generated ones.
    let own = [
        FastaRecord::new("frag-1", b"", &sequence[..1500]),
        FastaRecord::new("Query_17", b"", &reverse_complement(&sequence[700..2900])),
        FastaRecord::new("Subject_18", b"", &mixed),
        FastaRecord::new("frag-4", b"named by its title", &sequence[1200..2400]),
        FastaRecord::new("frag-5", b"", b""),
    ];
    let [a, b] = two_sets();
    // The records of the reader, whose IDs, messages and definition lines a caller can push too.
    let of_reader = read_fasta(Program::Blastn, Role::Query, &a).unwrap();
    let b = Held::read("b", &b);
    for (held, ids) in [
        (
            Held::own("pushed records", &own),
            ["frag-1", "Query_17", "Subject_18"],
        ),
        (
            Held::read("read and pushed records", &a).and("read and pushed records", &own),
            ["frag-1", "Query_17", "Subject_18"],
        ),
        (
            Held::own("pushed records of read_fasta", &of_reader),
            ["a1", "Query_2", "a4"],
        ),
    ] {
        assert_eq!(held.packed.len(), held.query.len());
        for call in [held.against(&b), b.against(&held)] {
            for format in KINDS {
                let ran = call.same(&[], "4", &[format]);
                assert!(ran.has_reports(), "{}: {ran:?}", call.what);
            }
            let outcome = call.collected(&[], "4", &["6", "0"]).unwrap();
            let batches = batches(call.batches(&[], "4"));
            let hsps: Vec<HspRecord> = batches.into_iter().flat_map(|batch| batch.hsps).collect();
            assert_same_hsps(&hsps, &outcome.hsps, &call.what);
            for id in ids {
                let shows = |hsp: &HspRecord| {
                    [&hsp.query_id, &hsp.subject_id]
                        .iter()
                        .any(|shown| shown.as_bytes() == id.as_bytes())
                };
                assert!(hsps.iter().any(shows), "{}, {id}", call.what);
            }
            let table = call.same(&[], "1", &["6"]).report();
            for id in ids {
                assert!(
                    table.contains(&format!("{id}\t")),
                    "{}, {id}: {table}",
                    call.what
                );
            }
        }
    }
    // A range, for records of the reader and of the caller in one set.
    let c = Held::read("c", &long_sets()[0]).and("c and pushed records", &own[..4]);
    let options = ["-query_loc", "201-1100", "-subject_loc", "201-1100"];
    for format in KINDS {
        let ran = c.against(&c).same(&options, "4", &[format]);
        assert!(ran.has_reports(), "{options:?}: {ran:?}");
        let outcome = c.against(&c).collected(&options, "4", &[format]).unwrap();
        assert!(!outcome.hsps.is_empty(), "outfmt {format}");
    }
    assert!(batches(c.against(&c).batches(&options, "4")).len() > 1);
}

#[test]
fn a_record_that_cannot_be_packed_is_refused_by_its_id() {
    let mut set = PackedRecords::default();
    assert!(set.is_empty());
    set.push(FastaRecord::new("frag-1", b"", b"ACGTnnRYacgt-"))
        .unwrap();
    for letters in [
        &b"ACGX"[..],
        b"ACG*",
        b"AC GT",
        &[b'A', 0xFF],
        b"ACGU",
        b"acgu",
    ] {
        let refused = set.push(FastaRecord::new("frag-9", b"", letters));
        let Err(Error::Input(message)) = &refused else {
            panic!("{letters:?}: {refused:?}");
        };
        let message = String::from_utf8_lossy(message);
        assert!(message.contains("frag-9"), "{letters:?}: {message}");
        if letters == b"ACGU" {
            assert!(message.contains('U'), "{message}");
        }
        assert_eq!(set.len(), 1, "a refused record is not in the set");
    }
    // A record that holds the ids of its definition line, which packed records do not take.
    let search = validate(Program::Blastn, &["-parse_deflines"]).unwrap();
    let read = read_input_records(&search, b">lcl|k1 one\nACGT\n", b">lcl|k2\nACGT\n").unwrap();
    assert!(read.query[0].believed().is_some());
    let refused = set.push(read.query[0].clone());
    let Err(Error::Input(message)) = &refused else {
        panic!("{refused:?}");
    };
    assert!(String::from_utf8_lossy(message).contains(&read.query[0].local_id));
    assert_eq!(set.len(), 1);
    // A copy is a set of its own.
    let copy = set.clone();
    set.push(FastaRecord::new("frag-2", b"", b"ACGT")).unwrap();
    assert_eq!((set.len(), copy.len()), (2, 1));
    assert!(!copy.is_empty());
}

#[test]
fn names_and_the_end_of_the_queries_reach_the_search() {
    if !in_child("names_and_the_end_of_the_queries_reach_the_search") {
        return;
    }
    let [a, b] = two_sets();
    // A record that the reader refuses, after the records of `a`.
    let refused = [&a[..], b">bad\nACGTAC%%%%\n"].concat();
    let search = validate(Program::Blastn, &[]).unwrap();
    let read = read_input_records(&search, &refused, &b).unwrap();
    assert!(matches!(read.query_end, QueryEnd::Error(_)));
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    assert_eq!(read.query.len(), a.query.len());
    for end in [&QueryEnd::Input, &QueryEnd::BlankLines, &read.query_end] {
        let call = a.against(&b).with(|inputs| {
            let inputs = inputs.named("queries.fna", "subjects.fna");
            inputs.query_end(end).subject_rows(true)
        });
        for threads in ["1", "4"] {
            let [pairwise, table, _] =
                ["0", "6", "5"].map(|format| call.same(&[], threads, &[format]));
            assert!(pairwise.report().contains("subjects.fna"), "{pairwise:?}");
            // The batches before the end are reported.
            assert!(!table.report().is_empty(), "{end:?}: {table:?}");
            let outcome = call.collected(&[], threads, &["6", "0"]);
            let (steps, _) = call.batches(&[], threads).unwrap();
            assert!(steps[0].as_ref().is_ok_and(|batch| !batch.hsps.is_empty()));
            match end {
                QueryEnd::Input => {
                    assert_eq!(table.result, Ok(()));
                    assert!(outcome.is_ok() && steps.iter().all(Result::is_ok));
                }
                QueryEnd::BlankLines => {}
                QueryEnd::Error(_) => {
                    assert!(table.result.is_err(), "{table:?}");
                    assert!(outcome.is_err() && steps.last().is_some_and(Result::is_err));
                }
            }
        }
    }
}

#[test]
fn sets_without_a_record_end_as_the_records_do() {
    let [a, _] = two_sets();
    let (a, empty) = (Held::read("a", &a), Held::read("no record", b" \n\n"));
    assert_eq!((empty.packed.len(), empty.packed.is_empty()), (0, true));
    for (query, subject) in [(&empty, &a), (&a, &empty), (&empty, &empty)] {
        for end in [&QueryEnd::Input, &QueryEnd::BlankLines] {
            let call = query.against(subject).with(|inputs| inputs.query_end(end));
            for format in ["6", "0", "11"] {
                call.same(&[], "1", &[format]);
                call.same_files(&[], format);
                let _ = call.collected(&[], "1", &[format]);
            }
            let _ = call.batches(&[], "1");
        }
    }
    let ended = empty.against(&a).same(&[], "1", &["6"]);
    assert!(
        ended.result.is_err() && ended.report().is_empty(),
        "{ended:?}"
    );
}

#[test]
fn the_reader_gives_the_records_and_the_errors_of_read_fasta() {
    let [a, b] = two_sets();
    for fasta in [&a, &b] {
        let records = read_fasta(Program::Blastn, Role::Subject, fasta).unwrap();
        let packed = PackedRecords::read(Program::Blastn, fasta).unwrap();
        assert_eq!(packed.len(), records.len());
    }
    let refused = [&a[..], b">bad\nACGTAC%%%%\n"].concat();
    assert_eq!(
        PackedRecords::read(Program::Blastn, &refused).unwrap_err(),
        read_fasta(Program::Blastn, Role::Subject, &refused).unwrap_err()
    );
    for program in [
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
        Program::Psiblast,
    ] {
        let refused = PackedRecords::read(program, &a);
        let Err(Error::Argv(message)) = &refused else {
            panic!("{program:?}: {refused:?}");
        };
        let message = String::from_utf8_lossy(message);
        assert!(message.contains("blastn"), "{program:?}: {message}");
    }
}

#[test]
fn another_program_and_parse_deflines_are_refused_before_anything_is_written() {
    let [a, b] = two_sets();
    let (a, b) = (Held::read("a", &a), Held::read("b", &b));
    let calls = [
        a.against(&b),
        // The refusal comes before the search opens its database.
        a.against_database("tests/no_such_database"),
    ];
    let dir = TempDir::unique("packed-refused");
    for call in &calls {
        for program in [Program::Tblastx, Program::Blastp] {
            let search = validate(program, &[]).unwrap();
            for ran in [
                ran(&search, call.packed, &["6"]),
                ran_to_file(&search, call.packed, "6", &dir),
            ] {
                let Err(Error::Argv(message)) = &ran.result else {
                    panic!("{program:?}, {}: {ran:?}", call.what);
                };
                let message = String::from_utf8_lossy(message);
                assert!(message.contains("blastn"), "{program:?}: {message}");
                assert_eq!(ran.diagnostics, "");
                // An empty report of `run`, no file of `run_to_file`.
                assert!(ran
                    .reports
                    .iter()
                    .all(|(name, bytes)| name == "6" && bytes.is_empty()));
            }
        }
        for program in [Program::Tblastx, Program::Blastp] {
            let search = validate(program, &[]).unwrap();
            let collected = run_collect(&search, call.packed, &["6"]).map(drop);
            let batches = run_batches(&search, call.packed).map(drop);
            for refused in [collected, batches] {
                let Err(Error::Argv(message)) = &refused else {
                    panic!("{program:?}, {}: {refused:?}", call.what);
                };
                assert!(String::from_utf8_lossy(message).contains("blastn"));
            }
        }
        let argv = ["-parse_deflines"];
        let collected = call.collected(&argv, "1", &["6"]).unwrap_err();
        let batches = call.batches(&argv, "1").unwrap_err();
        for failed in [collected, batches] {
            assert!(matches!(failed.error, Error::Argv(_)), "{failed:?}");
        }
        for ran in [call.same(&argv, "1", &["6"]), call.same_files(&argv, "6")] {
            assert!(matches!(ran.result, Err(Error::Argv(_))), "{ran:?}");
        }
    }
}
