//! The letters of a protein `-subject` set, which the command line codes and drops as it reads each
//! record (`blastinput/coded_subjects.rs`) and the library codes from records that keep them.
//!
//! No NCBI counterpart: a part of the search that still read a record's own letters would find none
//! on the command line only, so each report of the command line must be the library's, for subjects
//! whose codes lose something of their letters (O, which the search reads as X, and lower case)
//! and with the options that read letters beside the search. deltablast, the formatter and the
//! search strategy have no such pair: their letters are compared with the FASTA text or with the
//! direct run.

mod run_local_support;
mod temp_support;

use std::path::Path;
use std::process::{Command, Output};

use losat::api::Program;
use run_local_support::Files;
use temp_support::{unique_dir, worker_log_if_unset, TempPath};

const ROWS: &str = "6 length nident positive gaps qstart qend sstart send evalue bitscore slen \
                    qseq sseq btop";
/// Every `-outfmt` of blastp but 13 and 14 (`outfmt_13_and_14_write_the_files_of_the_library`) and
/// 18, which reads no letters.
const FORMATS: [&str; 17] = [
    "0",
    "1",
    "2",
    "3",
    "4",
    "5",
    "6",
    ROWS,
    "7 std qcovs qcovhsp slen stitle",
    "8",
    "9",
    "10 qseqid sseqid qseq sseq",
    "11",
    "12",
    "15",
    "16",
    "20 delim=| qseqid sseqid frames slen",
];

/// The letters of the protein that the subjects are made of.
fn parent() -> Vec<u8> {
    let letters = run_local_support::fixture_sequence("SicyWSV.faa");
    letters[..240].to_vec()
}

/// `letters` with `put` at each place that `at` names.
fn with(mut letters: Vec<u8>, places: impl IntoIterator<Item = (usize, u8)>) -> Vec<u8> {
    for (at, put) in places {
        letters[at] = put;
    }
    letters
}

fn lower(mut letters: Vec<u8>, runs: &[std::ops::Range<usize>]) -> Vec<u8> {
    for run in runs {
        letters[run.clone()].make_ascii_lowercase();
    }
    letters
}

/// Records of the letters that the codes do not give back, and of the shortest lengths.
fn subjects() -> Vec<(&'static str, Vec<u8>)> {
    let parent = parent();
    // Every third letter another one: a subject that is no near copy of the query.
    let far = (0..parent.len()).step_by(3).map(|at| {
        let other = b"ACDEFGHIKLMNPQRSTVWY"[(at * 7 + 3) % 20];
        (at, other)
    });
    let rare = b"OoUJBZ*Xx".iter().enumerate();
    vec![
        ("s1 parent", parent.clone()),
        (
            "s2 rare letters",
            with(parent.clone(), rare.map(|(at, &put)| (at * 23 + 11, put))),
        ),
        (
            "s3 O at both ends",
            with(
                parent.clone(),
                [(0, b'O'), (1, b'O'), (120, b'O'), (239, b'O')],
            ),
        ),
        (
            "s4 lower case",
            lower(
                with(parent.clone(), [(30, b'O'), (100, b'O')]),
                &[0..8, 28..45, 100..101, 170..190],
            ),
        ),
        ("s5 far", with(parent.clone(), far)),
        ("s6 all O", vec![b'O'; 70]),
        ("s7 one letter", b"M".to_vec()),
        (
            "s8 gap character",
            [&parent[..90], b"-", &parent[90..]].concat(),
        ),
        ("s9 whole in lower case", parent.to_ascii_lowercase()),
        ("s10 empty", Vec::new()),
    ]
}

fn fasta(records: &[(&str, Vec<u8>)]) -> Vec<u8> {
    let mut text = Vec::new();
    for (title, letters) in records {
        text.extend_from_slice(format!(">{title}\n").as_bytes());
        for line in letters.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    text
}

/// A directory with `q.faa` (the parent under the first subject's defline, and with an O) and
/// `s.faa`, `records`.
fn inputs(records: &[(&str, Vec<u8>)]) -> TempPath {
    let dir = unique_dir("losat_subject_letters");
    let queries = [
        ("s1 parent", parent()),
        ("q2 with O", with(parent(), [(11, b'O'), (120, b'O')])),
    ];
    std::fs::write(dir.join("q.faa"), fasta(&queries)).expect("queries");
    std::fs::write(dir.join("s.faa"), fasta(records)).expect("subjects");
    dir
}

/// `losat <args>` run in `dir`.
fn losat(dir: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    command
        .current_dir(dir)
        .args(args)
        .env_remove("LOSAT_TIMING")
        .env_remove("BLASTDB")
        .env_remove("BATCH_SIZE");
    let _log = worker_log_if_unset(&mut command, "losat_subject_letters_worker");
    command.output().expect("run losat")
}

/// `losat`, which must succeed.
fn succeeds(dir: &Path, args: &[&str]) -> Vec<u8> {
    let output = losat(dir, args);
    assert!(output.status.success(), "{args:?}: {output:?}");
    output.stdout
}

/// Compares the library's reports of `formats` (outfmt 0 among them) in one search with the
/// command line's of each format, and the messages: outfmt 0 has all of them, and a format without
/// a text for the query's messages (5 or 11, say) fewer.
fn same_reports(program: Program, name: &str, dir: &Path, formats: &[&str], options: &[&str]) {
    let (query, subject) = (dir.join("q.faa"), dir.join("s.faa"));
    let mut files = Files::new(program, &query, &subject);
    files.names = Some(("q.faa", "s.faa"));
    let library = files.write(formats, options);
    library
        .result
        .unwrap_or_else(|error| panic!("{name} {options:?}: {error}"));
    let messages = String::from_utf8_lossy(&library.diagnostics);
    std::thread::scope(|scope| {
        for (outfmt, expected) in formats.iter().zip(&library.outputs) {
            let messages = &messages;
            scope.spawn(move || {
                let mut args = vec![name, "-query", "q.faa", "-subject", "s.faa"];
                args.extend(options);
                args.extend(["-outfmt", outfmt]);
                let output = losat(dir, &args);
                assert!(output.status.success(), "{args:?}: {output:?}");
                assert!(!expected.is_empty(), "{args:?}");
                assert!(output.stdout == *expected, "{args:?}: the reports differ");
                let shown = String::from_utf8_lossy(&output.stderr);
                if *outfmt == "0" {
                    assert_eq!(shown, *messages, "{args:?}");
                }
                for line in shown.lines() {
                    assert!(messages.lines().any(|one| one == line), "{args:?}: {line}");
                }
            });
        }
    });
}

#[test]
fn blastp_reports_every_letter_that_the_command_line_coded_as_the_library_does() {
    let dir = inputs(&subjects());
    let rows = succeeds(
        &dir,
        &[
            "blastp",
            "-query",
            "q.faa",
            "-subject",
            "s.faa",
            "-outfmt",
            "6 sseqid sseq",
        ],
    );
    let rows = String::from_utf8(rows).expect("rows");
    assert!(rows.contains('O'), "a row shows an O: {rows}");
    for options in [
        &[][..],
        &["-lcase_masking"],
        &["-parse_deflines", "-lcase_masking", "-soft_masking", "true"],
        &["-seg", "yes", "-num_threads", "4"],
        &["-comp_based_stats", "0", "-ungapped", "-parse_deflines"],
    ] {
        same_reports(Program::Blastp, "blastp", &dir, &FORMATS, options);
    }
}

#[test]
fn blastp_with_a_subject_range_reports_the_letters_of_the_interval_and_of_the_record() {
    // The range starts one letter past the end of the record of one letter (an interval without
    // letters) and cuts the runs of O and of lower case.
    let mut records = subjects();
    records.pop();
    let dir = inputs(&records);
    for options in [
        &["-subject_loc", "2-180"][..],
        &["-subject_loc", "2-180", "-lcase_masking"],
        &["-subject_loc", "2-180", "-lcase_masking", "-parse_deflines"],
        &["-subject_loc", "2-180", "-seg", "yes", "-parse_deflines"],
    ] {
        same_reports(Program::Blastp, "blastp", &dir, &FORMATS, options);
    }
}

#[test]
fn a_subject_range_past_a_records_end_stops_as_in_the_library() {
    let dir = inputs(&subjects());
    let (query, subject) = (dir.join("q.faa"), dir.join("s.faa"));
    let range = ["-subject_loc", "3-180"];
    let library = Files::new(Program::Blastp, &query, &subject).write(&["6"], &range);
    let error = library.result.expect_err("the search stops").to_string();
    let mut args = vec!["blastp", "-query", "q.faa", "-subject", "s.faa"];
    args.extend(range);
    let output = losat(&dir, &args);
    assert!(!output.status.success(), "{output:?}");
    let stderr = String::from_utf8(output.stderr).expect("messages");
    assert!(error.contains("Invalid from coordinate"), "{error}");
    assert!(stderr.contains("Invalid from coordinate"), "{stderr}");
    assert!(stderr.starts_with(&*String::from_utf8_lossy(&library.diagnostics)));
}

#[test]
fn a_set_without_letters_is_reported_as_in_the_library() {
    let dir = inputs(&[("e1", Vec::new()), ("e2 second", Vec::new())]);
    let formats = ["0", "5", "7", "11"];
    same_reports(Program::Blastp, "blastp", &dir, &formats, &[]);
}

#[test]
fn outfmt_13_and_14_write_the_files_of_the_library() {
    let dir = inputs(&subjects());
    let (query, subject) = (dir.join("q.faa"), dir.join("s.faa"));
    let mut files = Files::new(Program::Blastp, &query, &subject);
    files.names = Some(("q.faa", "s.faa"));
    for outfmt in ["13", "14"] {
        let (ours, theirs) = (
            dir.join(format!("c{outfmt}")),
            dir.join(format!("l{outfmt}")),
        );
        for side in [&ours, &theirs] {
            std::fs::create_dir(side).expect("a directory");
        }
        let (result, _) = files.write_file(outfmt, &[], &theirs.join("r.out"));
        result.expect("the library's search");
        let out = ours.join("r.out");
        let out = out.to_str().expect("a UTF-8 path");
        succeeds(
            &dir,
            &[
                "blastp", "-query", "q.faa", "-subject", "s.faa", "-outfmt", outfmt, "-out", out,
            ],
        );
        let written = |side: &Path| {
            let mut files: Vec<_> = (std::fs::read_dir(side).expect("the directory"))
                .map(|entry| {
                    let path = entry.expect("an entry").path();
                    let name = path.file_name().expect("a name").to_owned();
                    (name, std::fs::read(path).expect("a file"))
                })
                .collect();
            files.sort();
            files
        };
        let expected = written(&theirs);
        assert!(expected.len() > 1, "outfmt {outfmt} has side files");
        assert!(
            written(&ours) == expected,
            "outfmt {outfmt}: the files differ"
        );
    }
}

#[test]
fn psiblast_reads_the_coded_letters_in_every_round_and_in_its_pssm() {
    let mut records = subjects();
    records.pop();
    let dir = inputs(&records);
    std::fs::write(dir.join("q.faa"), fasta(&[("q1", parent())])).expect("the query");
    // The archive of one round: NCBI's fails at round 2 of a subject file.
    let formats = ["0", "11"];
    same_reports(Program::Psiblast, "psiblast", &dir, &formats, &[]);
    for (at, options) in [
        &["-num_iterations", "2"][..],
        &["-num_iterations", "3", "-lcase_masking"],
        &[
            "-num_iterations",
            "2",
            "-subject_loc",
            "2-180",
            "-lcase_masking",
        ],
        &["-num_iterations", "2", "-parse_deflines", "-seg", "yes"],
    ]
    .into_iter()
    .enumerate()
    {
        let formats = ["0", ROWS, "4", "5", "7"];
        same_reports(Program::Psiblast, "psiblast", &dir, &formats, options);
        // The PSSM of the last round, which the subjects' letters make.
        let pssm = |side: &str| dir.join(format!("{side}{at}.pssm")).display().to_string();
        let (ours, theirs) = (pssm("c"), pssm("l"));
        let with_pssm = |path| {
            let mut all = options.to_vec();
            all.extend(["-out_ascii_pssm", path, "-save_pssm_after_last_round"]);
            all
        };
        let (query, subject) = (dir.join("q.faa"), dir.join("s.faa"));
        let library = Files::new(Program::Psiblast, &query, &subject);
        let written = library.write(&["6"], &with_pssm(&theirs));
        written.result.expect("the library's search");
        let mut args = vec!["psiblast", "-query", "q.faa", "-subject", "s.faa"];
        args.extend(with_pssm(&ours));
        succeeds(&dir, &args);
        let expected = std::fs::read(&theirs).expect("the library's PSSM");
        assert!(!expected.is_empty(), "{options:?}");
        assert!(
            std::fs::read(&ours).expect("the command line's PSSM") == expected,
            "{options:?}: the PSSMs differ"
        );
    }
}

/// Checks that each row of `rows` (`sseqid sstart send slen sseq`) shows the letters of `records`
/// at its place, and returns the number of rows with an O.
fn rows_show_the_records(rows: &[u8], records: &[(&str, Vec<u8>)]) -> usize {
    let rows = std::str::from_utf8(rows).expect("rows");
    let mut with_o = 0;
    for row in rows.lines().filter(|row| row.contains('\t')) {
        let fields: Vec<&str> = row.split('\t').collect();
        let (_, letters) = (records.iter())
            .find(|(title, _)| title.split(' ').next() == Some(fields[0]))
            .expect("the row's subject");
        let place = |field: &str| field.parse::<usize>().expect("a number");
        let shown = &letters[place(fields[1]) - 1..place(fields[2])];
        assert_eq!(place(fields[3]), letters.len(), "{row}");
        assert_eq!(
            fields[4].replace('-', ""),
            String::from_utf8_lossy(shown).to_ascii_uppercase(),
            "{row}"
        );
        with_o += usize::from(fields[4].contains('O'));
    }
    with_o
}

const PLACES: &str = "6 sseqid sstart send slen sseq";

#[test]
fn deltablast_reads_the_coded_letters_in_its_rounds_its_pssm_and_its_archive() {
    let delta = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    let set = std::fs::read_to_string(delta.join("dbs.faa")).expect("the fixture");
    let mut serpins = set.split('>').skip(1).take(2).map(|record| {
        let letters: String = record.lines().skip(1).collect();
        letters.into_bytes()
    });
    let mut serpin = || serpins.next().expect("a serpin");
    let records = [
        (
            "s1",
            lower(
                with(serpin(), [(60, b'O'), (61, b'O'), (200, b'o')]),
                &[55..70],
            ),
        ),
        ("s2", with(serpin(), [(150, b'O')])),
        ("s3", b"M".to_vec()),
    ];
    let dir = inputs(&records);
    let (query, domains) = (delta.join("q_serpin.faa"), delta.join("deltatest"));
    let mut base = vec!["deltablast", "-query", query.to_str().unwrap()];
    base.extend(["-rpsdb", domains.to_str().unwrap(), "-subject", "s.faa"]);
    let run = |options: &[&str]| succeeds(&dir, &[&base, options].concat());
    let rows = run(&["-outfmt", PLACES]);
    assert!(rows_show_the_records(&rows, &records) >= 2);
    // A second round, whose PSSM the subjects' letters make.
    let round = [
        "-num_iterations",
        "2",
        "-out_ascii_pssm",
        "d.pssm",
        "-outfmt",
        PLACES,
    ];
    let two_rounds = || {
        let rows = run(&[&round[..], &["-save_pssm_after_last_round"]].concat());
        let pssm = std::fs::read(dir.join("d.pssm")).expect("the PSSM");
        (rows, pssm)
    };
    let (rows, pssm) = two_rounds();
    assert!(rows_show_the_records(&rows, &records) >= 2);
    // Other letters at a few places of an aligned subject make another PSSM.
    let mut changed = records.clone();
    changed[0].1[100..106].fill(b'W');
    std::fs::write(dir.join("s.faa"), fasta(&changed)).expect("the changed subjects");
    let (rows, other_pssm) = two_rounds();
    assert!(rows_show_the_records(&rows, &changed) >= 2);
    assert!(pssm != other_pssm, "the PSSM does not read the subjects");
    std::fs::write(dir.join("s.faa"), fasta(&records)).expect("the subjects");
    let cut = run(&["-subject_loc", "2-300", "-lcase_masking", "-outfmt", PLACES]);
    assert!(rows_show_the_records(&cut, &records) >= 2);
    // The archive's Bioseqs give the formatter the letters.
    run(&["-outfmt", "11", "-out", "d.asn"]);
    let direct = run(&["-outfmt", "6 sstart send slen sseq"]);
    let formatted = succeeds(
        &dir,
        &[
            "blast_formatter",
            "-archive",
            "d.asn",
            "-outfmt",
            "6 sstart send slen sseq",
        ],
    );
    assert_eq!(
        String::from_utf8_lossy(&formatted),
        String::from_utf8_lossy(&direct)
    );
}

#[test]
fn an_archive_and_a_search_strategy_of_the_command_line_hold_the_subjects_letters() {
    let records = subjects();
    let dir = inputs(&records);
    let run = |options: &[&str]| {
        let base = ["blastp", "-query", "q.faa", "-subject", "s.faa"];
        succeeds(&dir, &[&base[..], options].concat())
    };
    let rows = run(&[
        "-outfmt",
        "6 sseqid sstart send slen sseq",
        "-max_hsps",
        "1",
    ]);
    // The reader drops the gap character of the eighth record.
    let mut read = records.clone();
    read[7].1.retain(|&letter| letter != b'-');
    assert!(rows_show_the_records(&rows, &read) >= 3);
    let direct = run(&["-outfmt", ROWS, "-export_search_strategy", "s.asn"]);
    run(&["-outfmt", "11", "-out", "a.asn"]);
    let formatted = succeeds(
        &dir,
        &["blast_formatter", "-archive", "a.asn", "-outfmt", ROWS],
    );
    let imported = succeeds(
        &dir,
        &[
            "blastp",
            "-import_search_strategy",
            "s.asn",
            "-outfmt",
            ROWS,
        ],
    );
    for other in [formatted, imported] {
        assert_eq!(
            String::from_utf8_lossy(&other),
            String::from_utf8_lossy(&direct)
        );
    }
}
