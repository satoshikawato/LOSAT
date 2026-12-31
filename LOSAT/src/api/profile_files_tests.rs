//! The profile files of a database that rpsblast or rpstblastn searches more than once, in the
//! query batches of a call (`api::run_batches`) and in the calls of a session (`api::session`): read
//! whole and checked once, and again only where one has changed (`rps_search::volumes`).

use std::io::Read;
use std::path::Path;
use std::sync::atomic::Ordering::Relaxed;

use super::*;
use crate::algorithm::common::database::SEARCH_OPENINGS;
use crate::algorithm::rps_search::volumes::WHOLE_READS;
use crate::api::{
    open_session, read_fasta, run_batches, run_collect, run_collect_written, validate, Program,
    Role,
};
use crate::lib_child_support::in_child;
use crate::utils::test_dir::TempDir;

/// The files of the database `name` of `tests/db_search/rps`, inflated.
fn profile_database(name: &str) -> TempDir {
    let dir = TempDir::unique("profile-files");
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/rps");
    for entry in std::fs::read_dir(fixtures).unwrap() {
        let entry = entry.unwrap();
        let file = entry.file_name().into_string().unwrap();
        let Some(plain) = file.strip_suffix(".gz") else {
            continue;
        };
        if !plain.starts_with(&format!("{name}.")) {
            continue;
        }
        let packed = std::fs::read(entry.path()).unwrap();
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(&packed[..])
            .read_to_end(&mut bytes)
            .unwrap();
        std::fs::write(dir.join(plain), bytes).unwrap();
    }
    dir
}

/// Puts a new file of `bytes` in the place of `path`, with other times than the old one's (Windows
/// moves its clock every 16 ms).
fn replace(path: &Path, bytes: &[u8]) {
    std::thread::sleep(std::time::Duration::from_millis(40));
    let new = path.with_extension("new");
    std::fs::write(&new, bytes).unwrap();
    std::fs::rename(&new, path).unwrap();
}

/// The `.loo` file `bytes` with a hit far outside the rows of the profiles: the first one that lies
/// in its cell (a count and up to three positions; the ninth number of the file is the offset of
/// the cells). A search that takes it panics.
fn with_a_far_hit(bytes: &[u8]) -> Vec<u8> {
    let number = |at: usize| i32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
    let cells = usize::try_from(number(32)).unwrap();
    let mut cells = (cells..bytes.len()).step_by(16);
    let cell = cells.find(|&at| (1..=3).contains(&number(at))).unwrap();
    let mut bytes = bytes.to_vec();
    bytes[cell + 4..cell + 8].copy_from_slice(&1_000_000_000i32.to_le_bytes());
    bytes
}

/// Two queries of `program` with hits in the profiles of `rps_mini` and `rps_mini3v`.
fn queries(program: Program) -> Vec<FastaRecord> {
    let file = match program {
        Program::Rpsblast => "mask.faa",
        _ => "ps15n.fna",
    };
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta/rps")
        .join(file);
    let mut query = read_fasta(program, Role::Query, &std::fs::read(path).unwrap()).unwrap();
    if program == Program::Rpstblastn {
        // The back-translations of the two queries of rpsblast.
        query = query.split_off(3);
    }
    assert_eq!(query.len(), 2);
    query
}

/// The batches of a call read the profile files whole once; a file that is replaced between two
/// batches is checked by the next one, which searches a sound file and refuses a damaged one.
#[test]
fn the_batches_check_a_profile_file_again_where_it_changed() {
    let test = "the_batches_check_a_profile_file_again_where_it_changed";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    check_batches(Program::Rpsblast);
    check_batches(Program::Rpstblastn);
}

/// The test above of `program`.
fn check_batches(program: Program) {
    let query = queries(program);
    let search = validate(program, &["-num_threads", "2"]).unwrap();
    for (name, volumes, changed) in [
        ("rps_mini", 1, "rps_mini"),
        ("rps_mini3v", 3, "rps_mini3v.01"),
    ] {
        let dir = profile_database(name);
        let db = dir.join(name);
        let inputs = Inputs::database(&query, db.to_str().unwrap());
        let whole = run_collect(&search, inputs, &["6"]).unwrap().hsps;
        assert!(whole.iter().any(|hsp| hsp.q_idx == 1), "{name}");
        // The HSPs of the two batches, `between` run between them, and the whole reads of each.
        let batches = |between: &dyn Fn()| {
            let mut batches = run_batches(&search, inputs).unwrap();
            let mut reads = Vec::new();
            let mut next = || {
                let before = WHOLE_READS.load(Relaxed);
                let batch = batches.next().unwrap();
                reads.push(WHOLE_READS.load(Relaxed) - before);
                batch
            };
            let mut hsps = next().unwrap().hsps;
            between();
            let second = next().map(|batch| {
                hsps.extend(batch.hsps);
                hsps
            });
            assert!(batches.next().is_none(), "{name}");
            (second, reads)
        };
        let (hsps, reads) = batches(&|| {});
        assert_eq!(hsps.unwrap(), whole, "{name}");
        assert_eq!(reads, [volumes, 0], "{name}");
        for extension in ["aux", "loo", "rps"] {
            let file = dir.join(format!("{changed}.{extension}"));
            let bytes = std::fs::read(&file).unwrap();
            let (hsps, reads) = batches(&|| replace(&file, &bytes));
            assert_eq!(hsps.unwrap(), whole, "{changed}.{extension}");
            assert_eq!(reads, [volumes, 1], "{changed}.{extension}");
        }
        let file = dir.join(format!("{changed}.loo"));
        let damaged = with_a_far_hit(&std::fs::read(&file).unwrap());
        let (error, _) = batches(&|| replace(&file, &damaged));
        let error = error.unwrap_err().to_string();
        assert!(error.contains("names a position"), "{name}: {error}");
    }
}

/// The calls of a session read the profile files whole once, also a call of two searches
/// (rpsblast's of 6 and 8, which count the identities apart); after a change of any of a volume's
/// files the next call opens the database again and ends as a call without a session.
#[test]
fn the_calls_of_a_session_check_the_profile_files_again_where_one_changed() {
    let test = "the_calls_of_a_session_check_the_profile_files_again_where_one_changed";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    check_session(Program::Rpsblast);
    check_session(Program::Rpstblastn);
}

/// The test above of `program`.
fn check_session(program: Program) {
    let query = queries(program);
    let formats = ["6", "8"];
    let search = validate(program, &["-num_threads", "2"]).unwrap();
    let dir = profile_database("rps_mini3v");
    let db = dir.join("rps_mini3v");
    let db = db.to_str().unwrap();
    let mut session = open_session(&search, db, &mut Vec::<u8>::new()).unwrap();
    // The report of a call, or its error, with its openings of the database and its whole reads.
    let mut call = || {
        let counts = || [SEARCH_OPENINGS.load(Relaxed), WHOLE_READS.load(Relaxed)];
        let before = counts();
        let call = session.run_collect_written(Queries::new(&query), &formats);
        let after = counts();
        let alone = run_collect_written(&search, Inputs::database(&query, db), &formats);
        let ended = match (call, alone) {
            (Ok(call), Ok(alone)) => {
                assert_eq!(call, alone);
                Ok(call.reports[0].bytes.clone())
            }
            (Err(call), Err(alone)) => {
                assert_eq!(call.error, alone.error);
                assert_eq!(call.diagnostics, alone.diagnostics);
                Err(call.error.to_string())
            }
            (call, alone) => panic!("the call: {call:?}\nalone: {alone:?}"),
        };
        (ended, [after[0] - before[0], after[1] - before[1]])
    };
    let (report, counts) = call();
    let report = report.unwrap();
    assert!(!report.is_empty());
    assert_eq!(counts, [0, 3], "the first call");
    assert_eq!(call(), (Ok(report.clone()), [0, 0]), "the second call");

    for extension in ["aux", "loo", "rps", "freq"] {
        let file = dir.join(format!("rps_mini3v.01.{extension}"));
        let bytes = std::fs::read(&file).unwrap();
        replace(&file, &bytes);
        assert_eq!(
            call(),
            (Ok(report.clone()), [1, 3]),
            "{extension}: replaced"
        );
        assert_eq!(
            call(),
            (Ok(report.clone()), [0, 0]),
            "{extension}: after it"
        );
    }

    // Half the scale: the scores of the volume's profile double.
    let file = dir.join("rps_mini3v.01.aux");
    let text = std::fs::read_to_string(&file).unwrap();
    assert_eq!(text.matches("\n100.000000\n").count(), 1, "{text}");
    let halved = text.replace("\n100.000000\n", "\n50.000000\n");
    replace(&file, halved.as_bytes());
    let (other, counts) = call();
    assert_ne!(other.unwrap(), report);
    assert_eq!(counts, [1, 3]);
    replace(&file, text.as_bytes());
    assert_eq!(call(), (Ok(report.clone()), [1, 3]), "the scale put back");

    let file = dir.join("rps_mini3v.01.loo");
    let bytes = std::fs::read(&file).unwrap();
    replace(&file, &with_a_far_hit(&bytes));
    for _ in 0..2 {
        let error = call().0.unwrap_err();
        assert!(error.contains("names a position"), "{error}");
    }
    replace(&file, &bytes);
    assert_eq!(call().0, Ok(report));
}
