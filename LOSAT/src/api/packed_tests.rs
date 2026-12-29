use super::*;
use crate::api::{read_fasta, run_batches, validate};
use crate::lib_child_support;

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

/// What a search wrote and how it ended.
#[derive(Debug, PartialEq)]
struct Ran {
    result: Result<(), Error>,
    report: String,
    diagnostics: String,
}

fn ran(
    search: impl FnOnce(&mut (dyn Write + Send), &mut (dyn Write + Send)) -> Result<(), Error>,
) -> Ran {
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let result = search(&mut report, &mut diagnostics);
    let text = |bytes| String::from_utf8(bytes).unwrap();
    Ran {
        result,
        report: text(report),
        diagnostics: text(diagnostics),
    }
}

/// The search of `query` against `subject` through `run` and the records of `read_fasta`.
fn ran_on_records(search: &Search, query: &[u8], subject: &[u8]) -> Ran {
    let read = |role, bytes| read_fasta(Program::Blastn, role, bytes).unwrap();
    let query = read(Role::Query, query);
    let subject = read(Role::Subject, subject);
    ran(|report, diagnostics| {
        let inputs = Inputs::new(&query, &subject);
        run(search, inputs, &mut [("6", report)], diagnostics)
    })
}

#[test]
fn packed_sets_give_the_report_of_the_records_in_both_directions() {
    let test = "packed_sets_give_the_report_of_the_records_in_both_directions";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "2000")]) {
        return;
    }
    let fasta = two_sets();
    let packed = fasta
        .each_ref()
        .map(|bytes| PackedFasta::read(bytes).unwrap());
    let mut reports = Vec::new();
    for options in [
        &["-task", "megablast"][..],
        &["-task", "blastn"],
        &["-task", "blastn", "-lcase_masking"],
    ] {
        for (query, subject) in [(0, 1), (1, 0)] {
            for threads in ["1", "4"] {
                let argv = [options, &["-num_threads", threads]].concat();
                let search = validate(Program::Blastn, &argv).unwrap();
                let expected = ran_on_records(&search, &fasta[query], &fasta[subject]);
                let found = ran(|report, diagnostics| {
                    run_packed(
                        &search,
                        &packed[query],
                        &packed[subject],
                        report,
                        diagnostics,
                    )
                });
                assert_eq!(found, expected, "{argv:?}, query set {query}");
                assert_eq!(expected.result, Ok(()));
                assert!(
                    expected.diagnostics.contains("invalid residues"),
                    "{expected:?}"
                );
                reports.push(expected.report);
            }
        }
    }
    // The inputs reach what the test is about: hits of the records without a title in both roles,
    // the lower case, and several query batches.
    assert!(reports.iter().all(|report| report.contains("Query_")));
    assert!(reports.iter().all(|report| report.contains("Subject_")));
    assert_ne!(reports[4..8], reports[8..12]);
    let search = validate(Program::Blastn, &[]).unwrap();
    for (query, subject) in [(0, 1), (1, 0)] {
        let query = read_fasta(Program::Blastn, Role::Query, &fasta[query]).unwrap();
        let subject = read_fasta(Program::Blastn, Role::Subject, &fasta[subject]).unwrap();
        let batches = run_batches(&search, Inputs::new(&query, &subject)).unwrap();
        assert!(batches.count() > 1);
    }
}

#[test]
fn packed_sets_without_a_record_end_as_the_records_do() {
    let [fasta, _] = two_sets();
    let search = validate(Program::Blastn, &[]).unwrap();
    for (query, subject) in [(&b""[..], &fasta[..]), (&fasta, b"")] {
        let expected = ran_on_records(&search, query, subject);
        let query = PackedFasta::read(query).unwrap();
        let subject = PackedFasta::read(subject).unwrap();
        let found =
            ran(|report, diagnostics| run_packed(&search, &query, &subject, report, diagnostics));
        assert_eq!(found, expected);
        assert_eq!(expected.report, "");
    }
}

#[test]
fn packed_sets_are_refused_where_the_search_reads_more_than_they_hold() {
    let set = PackedFasta::read(b">a\nACGT\n").unwrap();
    for (program, argv, message) in [
        (
            Program::Tblastx,
            &[][..],
            "packed inputs are for blastn only",
        ),
        (
            Program::Blastn,
            &["-parse_deflines"],
            "-parse_deflines is not supported with packed inputs",
        ),
        (
            Program::Blastn,
            &["-query_loc", "1-3"],
            "-query_loc is not supported with packed inputs",
        ),
        (
            Program::Blastn,
            &["-subject_loc", "1-3"],
            "-subject_loc is not supported with packed inputs",
        ),
    ] {
        let search = validate(program, argv).unwrap();
        let refused =
            ran(|report, diagnostics| run_packed(&search, &set, &set, report, diagnostics));
        assert_eq!(refused.result, Err(Error::Argv(message.into())));
        assert_eq!((refused.report, refused.diagnostics), Default::default());
    }
}
