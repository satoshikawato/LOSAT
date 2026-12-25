//! Records read once for a search (`read_input_records`, line LIB-API item search-read,
//! docs/losat_library_surface_plan.md §18.2 row 3): a record's id is the id that the reports of the
//! search write for it (`Search::record_id`), and a search refuses records read with other options
//! (the program, `-parse_deflines`, and with it the query's `-strand`) in each of its calls, by
//! name; the inputs of mixed readings (`InputRecords::against`, `pssm`, `msa`) keep the options of
//! each side.
//!
//! The command line of the same commit is the oracle where output is involved, as in
//! `library_api.rs`.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use losat::api::{
    read_input_records, run, run_batches, run_collect, run_to_file, validate, Error, Inputs,
    Program, Role, Search,
};

/// A protein of 66 residues (the N-terminal part of E. coli AsnA, RefSeq NP_418200.1, with Cys51
/// changed to Ala, as `api/input_tests.rs`'s): every record of the inputs here holds it, or the
/// nucleotides that code for it, so that every query finds every subject.
const PROTEIN: &[u8] = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

/// A nucleotide sequence whose first frame reads `protein` (one codon per residue).
fn coding(protein: &[u8]) -> Vec<u8> {
    protein
        .iter()
        .flat_map(|residue| match residue {
            b'A' => *b"GCT",
            b'C' => *b"TGT",
            b'D' => *b"GAT",
            b'E' => *b"GAA",
            b'F' => *b"TTT",
            b'G' => *b"GGT",
            b'H' => *b"CAT",
            b'I' => *b"ATT",
            b'K' => *b"AAA",
            b'L' => *b"CTG",
            b'M' => *b"ATG",
            b'N' => *b"AAT",
            b'P' => *b"CCG",
            b'Q' => *b"CAG",
            b'R' => *b"CGT",
            b'S' => *b"AGC",
            b'T' => *b"ACC",
            b'V' => *b"GTG",
            b'W' => *b"TGG",
            _ => *b"TAT",
        })
        .collect()
}

/// The titles of the records of the input `role`: an id of a database, none (the record's id is
/// its local id, or `unnamed` for a protein subject), a first word that is not UTF-8, and a local
/// id.
fn titles(role: Role, protein: bool) -> [&'static [u8]; 4] {
    match (role, protein) {
        (Role::Query, true) => [
            b"ref|NP_418200.1| the first query",
            b"",
            b"q\xe9 a title that is not UTF-8",
            b"lcl|q4 a local id",
        ],
        (Role::Query, false) => [
            b"ref|NM_000001.1| the first query",
            b"",
            b"q\xe9 a title that is not UTF-8",
            b"lcl|q4 a local id",
        ],
        (Role::Subject, true) => [
            b"ref|NP_000002.1| the first subject",
            b"",
            b"s\xe9 a title that is not UTF-8",
            b"lcl|s4 a local id",
        ],
        (Role::Subject, false) => [
            b"ref|NM_000002.1| the first subject",
            b"",
            b"s\xe9 a title that is not UTF-8",
            b"lcl|s4 a local id",
        ],
    }
}

/// The FASTA of the input `role` of `program`: a record of each title, of the protein or of its
/// coding nucleotides as the program reads that input.
fn input(program: Program, role: Role) -> Vec<u8> {
    let protein = match (program, role) {
        (Program::Blastn | Program::Tblastx, _) => false,
        (Program::Blastx, Role::Query) | (Program::Tblastn, Role::Subject) => false,
        _ => true,
    };
    let letters = match protein {
        true => PROTEIN.to_vec(),
        false => coding(PROTEIN),
    };
    let mut text = Vec::new();
    for title in titles(role, protein) {
        text.push(b'>');
        text.extend_from_slice(title);
        text.push(b'\n');
        for line in letters.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    text
}

/// A directory of its own for one test, removed when dropped.
struct Directory(PathBuf);

impl Directory {
    fn new(name: &str) -> Self {
        static CALLS: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "losat_library_search_read_{}_{}_{name}",
            std::process::id(),
            CALLS.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&path).unwrap();
        Directory(path)
    }

    /// `bytes` in the file `name` of the directory.
    fn file(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.0.join(name);
        std::fs::write(&path, bytes).unwrap();
        path
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The command line's report of `program` with `words` and `-outfmt outfmt`, written to a file
/// (`-out`), as `library_api.rs` runs it: this crate's binary without LOSAT's own variables.
fn cli(program: Program, words: &[&std::ffi::OsStr], outfmt: &str, out: &Path) -> Vec<u8> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(&name);
        }
    }
    let output = command
        .arg(program.name())
        .args(words)
        .arg("-outfmt")
        .arg(outfmt)
        .arg("-out")
        .arg(out)
        .output()
        .expect("run the command line");
    assert!(
        output.status.success(),
        "{program} -outfmt {outfmt}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let bytes = std::fs::read(out).expect("the command line's report");
    let _ = std::fs::remove_file(out);
    bytes
}

/// The command line's report of `-query query -subject subject` with `options`.
fn cli_of_files(
    program: Program,
    (query, subject): (&Path, &Path),
    options: &[&str],
    outfmt: &str,
    out: &Path,
) -> Vec<u8> {
    let mut words: Vec<&std::ffi::OsStr> = vec![
        "-query".as_ref(),
        query.as_os_str(),
        "-subject".as_ref(),
        subject.as_os_str(),
    ];
    words.extend(options.iter().map(|word| std::ffi::OsStr::new(*word)));
    cli(program, &words, outfmt, out)
}

/// The rows of a tabular report, without their line ends.
fn rows(report: &[u8]) -> Vec<&[u8]> {
    report
        .split(|&byte| byte == b'\n')
        .filter(|row| !row.is_empty())
        .collect()
}

/// `Search::record_id` of each record is the id of the reports: every HSP's `query_id` and
/// `subject_id`, and the first two columns of the command line's `-outfmt 6` row, for the six
/// programs, with and without `-parse_deflines`, also for a record without a title (its local
/// id, or `unnamed` for a protein subject) and a title that is not UTF-8.
#[test]
fn a_records_id_is_the_id_that_the_reports_write() {
    let directory = Directory::new("ids");
    let out = directory.0.join("cli.out");
    let programs = [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
        Program::Psiblast,
    ];
    for program in programs {
        let (query, subject) = (input(program, Role::Query), input(program, Role::Subject));
        let paths = (
            directory.file(&format!("{program}.q"), &query),
            directory.file(&format!("{program}.s"), &subject),
        );
        for options in [&[][..], &["-parse_deflines"][..]] {
            let context = format!("{program} {options:?}");
            let search = validate(program, options).unwrap();
            let records = read_input_records(&search, &query, &subject).unwrap();
            assert_eq!(
                (records.query.len(), records.subject.len()),
                (4, 4),
                "{context}"
            );
            let outcome = run_collect(&search, records.inputs(), &["6"])
                .unwrap_or_else(|error| panic!("{context}: {error}"));
            let bytes = cli_of_files(program, (&paths.0, &paths.1), options, "6", &out);
            assert!(
                outcome.reports[0].bytes == bytes,
                "{context}\n--- api\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&outcome.reports[0].bytes),
                String::from_utf8_lossy(&bytes)
            );
            let rows = rows(&bytes);
            assert_eq!(rows.len(), outcome.hsps.len(), "{context}");
            let (mut queries, mut subjects) = ([false; 4], [false; 4]);
            for (row, hsp) in rows.iter().zip(&outcome.hsps) {
                let query_id = search.record_id(Role::Query, &records.query[hsp.q_idx]);
                let subject_id = search.record_id(Role::Subject, &records.subject[hsp.s_idx]);
                assert_eq!(hsp.query_id, query_id, "{context}");
                assert_eq!(hsp.subject_id, subject_id, "{context}");
                let columns: Vec<&[u8]> = row.split(|&byte| byte == b'\t').collect();
                assert_eq!(columns[0], query_id.as_bytes(), "{context}");
                assert_eq!(columns[1], subject_id.as_bytes(), "{context}");
                (queries[hsp.q_idx], subjects[hsp.s_idx]) = (true, true);
            }
            assert_eq!((queries, subjects), ([true; 4], [true; 4]), "{context}");
            // A record without a title has its local id: the number of the record, or under
            // `-parse_deflines` of the ids that the reader makes (here its first). A protein
            // subject has the first word of the title that NCBI makes for it (`unnamed protein
            // product`).
            let (query_id, subject_id): (&[u8], &[u8]) = match options.is_empty() {
                true => (b"Query_2", b"Subject_2"),
                false => (b"Query_1", b"Subject_1"),
            };
            let subject_id: &[u8] = match program {
                Program::Blastp | Program::Blastx | Program::Psiblast => b"unnamed",
                _ => subject_id,
            };
            let untitled = (
                search.record_id(Role::Query, &records.query[1]),
                search.record_id(Role::Subject, &records.subject[1]),
            );
            assert_eq!(untitled.0.as_bytes(), query_id, "{context}");
            assert_eq!(untitled.1.as_bytes(), subject_id, "{context}");
            // Without `-parse_deflines` the first word of the title, which is not UTF-8 here.
            if options.is_empty() {
                let query_id = search.record_id(Role::Query, &records.query[2]);
                assert_eq!(query_id.as_bytes(), b"q\xe9", "{context}");
                assert!(query_id.to_str().is_err(), "{context}");
            }
        }
    }
}

/// An exception of `Search::record_id`: under `-parse_deflines` a `-subject` record whose Seq-id
/// NCBI's scope finds as a query's (the x76 fixtures' `gb|KCW91004|`, found as the query
/// `gb|KCW91004.1|`; line RG-XT item X7-6) shows that query's id in its rows (`FoundSubject`), not
/// the record's own id. Every other HSP's ids are the records'.
#[test]
fn a_subject_found_as_a_query_shows_the_querys_id() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let query = std::fs::read(fixture("qpp_weak_unver_2.faa")).unwrap();
    let subject = std::fs::read(fixture("kcp.fa")).unwrap();
    let search = validate(Program::Blastp, &["-evalue", "1e-10", "-parse_deflines"]).unwrap();
    let records = read_input_records(&search, &query, &subject).unwrap();
    let outcome = run_collect(&search, records.inputs(), &["6"]).unwrap();
    let query_ids: Vec<_> = records
        .query
        .iter()
        .map(|record| search.record_id(Role::Query, record))
        .collect();
    let mut found = 0;
    for hsp in &outcome.hsps {
        assert_eq!(hsp.query_id, query_ids[hsp.q_idx]);
        let own = search.record_id(Role::Subject, &records.subject[hsp.s_idx]);
        if hsp.subject_id != own {
            found += 1;
            assert!(
                query_ids.contains(&hsp.subject_id),
                "{:?} for the subject {own:?}",
                hsp.subject_id
            );
        }
    }
    assert!(found > 0, "a found subject in {} HSPs", outcome.hsps.len());
}

/// An exception of `Search::record_id`: under `-parse_deflines` a query record whose Seq-id repeats
/// an earlier query's (the kb7e fixture: `ref|NP_000001.1|` after `gb|AB000001.1|ref|NP_000001.1|`)
/// shows the earlier query's id in its rows, as the command line's do, not the record's own id.
#[test]
fn a_repeated_query_shows_the_earlier_querys_id() {
    let directory = Directory::new("repeat");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let paths = (tests.join("kb7e/shown_p.faa"), tests.join("delta/dbs.faa"));
    let query = std::fs::read(&paths.0).unwrap();
    let subject = std::fs::read(&paths.1).unwrap();
    let options = ["-parse_deflines"];
    let search = validate(Program::Blastp, &options).unwrap();
    let records = read_input_records(&search, &query, &subject).unwrap();
    let ids: Vec<_> = records
        .query
        .iter()
        .map(|record| search.record_id(Role::Query, record))
        .collect();
    let ids: Vec<&[u8]> = ids.iter().map(|id| id.as_bytes()).collect();
    assert_eq!(ids, [&b"AB000001.1"[..], b"NP_000001.1"]);
    let outcome = run_collect(&search, records.inputs(), &["6"]).unwrap();
    let out = directory.0.join("cli.out");
    let bytes = cli_of_files(Program::Blastp, (&paths.0, &paths.1), &options, "6", &out);
    assert!(outcome.reports[0].bytes == bytes, "the command line's rows");
    let rows = rows(&bytes);
    assert_eq!(rows.len(), outcome.hsps.len());
    assert!(outcome.hsps.iter().any(|hsp| hsp.q_idx == 1));
    for row in rows {
        assert_eq!(row.split(|&byte| byte == b'\t').next(), Some(ids[0]));
    }
}

/// The refusals of records read with other options, in each call (`run`, `run_collect`,
/// `run_to_file`, `run_batches`): `Error::Argv` naming the option, before the search writes a
/// report or makes a file.
#[test]
fn every_call_refuses_records_read_with_other_options() {
    let directory = Directory::new("refusals");
    let (query, subject) = (
        input(Program::Blastn, Role::Query),
        input(Program::Blastn, Role::Subject),
    );
    let searches = [
        validate(Program::Blastn, &["-strand", "plus", "-parse_deflines"]).unwrap(),
        validate(Program::Blastn, &[]).unwrap(),
        validate(Program::Tblastx, &[]).unwrap(),
        validate(Program::Blastn, &["-parse_deflines"]).unwrap(),
    ];
    let [plus, both, tblastx, parsed] = &searches;
    let read = |search: &Search| read_input_records(search, &query, &subject).unwrap();
    let (read_plus, read_both, read_tblastx, read_parsed) =
        (read(plus), read(both), read(tblastx), read(parsed));
    let cases: [(&Search, Inputs<'_>, &str); 6] = [
        (
            parsed,
            read_plus.inputs(),
            "-strand: the query records were read with -strand plus, this search has -strand both",
        ),
        (
            tblastx,
            read_both.inputs(),
            "the query records were read for blastn, not for tblastx",
        ),
        (
            tblastx,
            read_tblastx.against(&read_both),
            "the subject records were read for blastn, not for tblastx",
        ),
        (
            parsed,
            read_both.inputs(),
            "-parse_deflines: the query records were read without it, this search has it",
        ),
        (
            both,
            read_parsed.inputs(),
            "-parse_deflines: the query records were read with it, this search does not have it",
        ),
        (
            both,
            read_both.against(&read_parsed),
            "-parse_deflines: the subject records were read with it, this search does not have it",
        ),
    ];
    for (search, inputs, words) in cases {
        let refusal = Error::Argv(
            format!("{words}; read the records with a search of the same program and options")
                .into_bytes(),
        );
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let ran = run(search, inputs, &mut [("6", &mut report)], &mut diagnostics);
        assert_eq!(ran, Err(refusal.clone()), "run: {words}");
        assert!(report.is_empty(), "run: {words}");
        let collected = run_collect(search, inputs, &["6"]);
        assert_eq!(
            collected.err(),
            Some(refusal.clone()),
            "run_collect: {words}"
        );
        let path = directory.0.join("refused.out");
        let written = run_to_file(search, inputs, "6", &path, &mut Vec::<u8>::new());
        assert_eq!(written, Err(refusal.clone()), "run_to_file: {words}");
        assert!(!path.exists(), "run_to_file makes no file: {words}");
        let batches = run_batches(search, inputs);
        assert_eq!(batches.err(), Some(refusal), "run_batches: {words}");
    }
}

/// What a search takes: records read with its own options, and a subject read under another
/// `-strand` (the subject reader does not take the option), and without `-parse_deflines` also a
/// query read under another `-strand` (its records are the same), searched as the records of one
/// reading with the search's options are; records without the options of a reading are searched
/// as before (the search's precondition).
#[test]
fn a_search_takes_its_own_options_and_records_that_another_strand_does_not_change() {
    let (query, subject) = (
        input(Program::Blastn, Role::Query),
        input(Program::Blastn, Role::Subject),
    );
    let both = validate(Program::Blastn, &[]).unwrap();
    let plus = validate(Program::Blastn, &["-strand", "plus"]).unwrap();
    let own = read_input_records(&both, &query, &subject).unwrap();
    let other_strand = read_input_records(&plus, &query, &subject).unwrap();
    let report = |inputs: Inputs<'_>| {
        let outcome = run_collect(&both, inputs, &["6", "0"]).unwrap();
        assert!(!outcome.hsps.is_empty());
        outcome.reports
    };
    let expected = report(own.inputs());
    for (name, inputs) in [
        ("the subject of -strand plus", own.against(&other_strand)),
        ("the query of -strand plus", other_strand.inputs()),
        ("one reading's records against its own", own.against(&own)),
        (
            "records without the options",
            Inputs::new(&other_strand.query, &other_strand.subject),
        ),
    ] {
        let got = report(inputs);
        for (at, outfmt) in ["6", "0"].into_iter().enumerate() {
            assert!(
                got[at].bytes == expected[at].bytes,
                "{name} -outfmt {outfmt}\n--- got\n{}\n--- expected\n{}",
                String::from_utf8_lossy(&got[at].bytes),
                String::from_utf8_lossy(&expected[at].bytes)
            );
        }
    }
}

/// `InputRecords::against` under `-parse_deflines`: a query read alone against subjects read alone
/// is searched as one reading of both (`read_input_records` of both inputs) and as the command
/// line searches the two files.
#[test]
fn records_of_two_readings_are_the_search_of_one_reading() {
    let directory = Directory::new("against");
    let out = directory.0.join("cli.out");
    let program = Program::Blastp;
    let (query, subject) = (input(program, Role::Query), input(program, Role::Subject));
    let paths = (
        directory.file("q.faa", &query),
        directory.file("s.faa", &subject),
    );
    let names = (paths.0.to_str().unwrap(), paths.1.to_str().unwrap());
    let options = ["-parse_deflines"];
    let search = validate(program, &options).unwrap();
    let one = read_input_records(&search, &query, &subject).unwrap();
    let queries = read_input_records(&search, &query, b"").unwrap();
    let subjects = read_input_records(&search, b"", &subject).unwrap();
    let formats = ["6", "0"];
    let of_one = run_collect(&search, one.inputs().named(names.0, names.1), &formats).unwrap();
    let of_two = run_collect(
        &search,
        queries.against(&subjects).named(names.0, names.1),
        &formats,
    )
    .unwrap();
    assert!(!of_two.hsps.is_empty());
    for (at, outfmt) in formats.into_iter().enumerate() {
        let bytes = cli_of_files(program, (&paths.0, &paths.1), &options, outfmt, &out);
        assert!(
            of_two.reports[at].bytes == of_one.reports[at].bytes,
            "-outfmt {outfmt}: two readings and one"
        );
        assert!(
            of_two.reports[at].bytes == bytes,
            "-outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
            String::from_utf8_lossy(&of_two.reports[at].bytes),
            String::from_utf8_lossy(&bytes)
        );
    }
    assert_eq!(of_two.diagnostics, of_one.diagnostics);
}

/// `InputRecords::pssm` and `InputRecords::msa` keep the options of the subjects' reading: subject
/// records read for another program are refused, and those read for the search are searched as
/// `Inputs::pssm` and `Inputs::msa` search them.
#[test]
fn a_pssm_or_alignment_query_keeps_the_subjects_options() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let read = |search: &Search, subject: &[u8]| read_input_records(search, b"", subject).unwrap();
    // PSI-TBLASTN's `-in_pssm`.
    let pssm = tests.join("db_search/of1/tnq1.pssm");
    let nucleotides = std::fs::read(tests.join("db_search/of1/tns.fa")).unwrap();
    let tblastn = validate(Program::Tblastn, &[]).unwrap();
    let tblastx = validate(Program::Tblastx, &[]).unwrap();
    let refused = run_collect(&tblastn, read(&tblastx, &nucleotides).pssm(&pssm), &["6"]);
    assert_eq!(
        refused.err(),
        Some(Error::Argv(
            b"the subject records were read for tblastx, not for tblastn; read the records with a \
              search of the same program and options"
                .to_vec()
        ))
    );
    let records = read(&tblastn, &nucleotides);
    let tagged = run_collect(&tblastn, records.pssm(&pssm), &["6"]).unwrap();
    let plain = run_collect(&tblastn, Inputs::pssm(&pssm, &records.subject), &["6"]).unwrap();
    assert!(!plain.hsps.is_empty());
    assert!(tagged.reports[0].bytes == plain.reports[0].bytes, "pssm");
    // psiblast's `-in_msa`.
    let alignment = tests.join("fixtures/msa/ps6_b_db_0.aln");
    let proteins = std::fs::read(tests.join("fasta/PajaWSV.faa")).unwrap();
    let psiblast = validate(Program::Psiblast, &[]).unwrap();
    let blastp = validate(Program::Blastp, &[]).unwrap();
    let refused = run_collect(&psiblast, read(&blastp, &proteins).msa(&alignment), &["6"]);
    assert_eq!(
        refused.err(),
        Some(Error::Argv(
            b"the subject records were read for blastp, not for psiblast; read the records with a \
              search of the same program and options"
                .to_vec()
        ))
    );
    let records = read(&psiblast, &proteins);
    let tagged = run_collect(&psiblast, records.msa(&alignment), &["6"]).unwrap();
    let plain = run_collect(&psiblast, Inputs::msa(&alignment, &records.subject), &["6"]).unwrap();
    assert!(!plain.hsps.is_empty());
    assert!(tagged.reports[0].bytes == plain.reports[0].bytes, "msa");
}
