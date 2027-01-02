//! The profile files of a database that rpsblast or rpstblastn searches more than once, in the
//! query batches of a call (`api::run_batches`) and in the calls of a session (`api::session`):
//! each part that the searches use is checked once, and again only where a file has changed
//! (`rps_search::volumes`).

use std::io::Read;
use std::path::Path;
use std::sync::atomic::Ordering::Relaxed;

use super::change_tests::codon;
use super::*;
use crate::algorithm::common::database::SEARCH_OPENINGS;
use crate::algorithm::rps_search::volumes::CHECKS_BEGUN;
use crate::api::{
    open_session, read_fasta, run_batches, run_collect, run_collect_written, validate, HspRecord,
    Program, Role,
};
use crate::lib_child_support::in_child;
use crate::seqdb::rps::RPS_BACKBONE_SIZE;
use crate::utils::test_dir::TempDir;

/// The files of the database `name` of `tests/db_search/rps`, inflated.
pub(in crate::api) fn profile_database(name: &str) -> TempDir {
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

/// The number at the byte `at` of a profile file.
fn number(bytes: &[u8], at: usize) -> usize {
    i32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
        .try_into()
        .unwrap()
}

/// The `.loo` file `bytes` with a hit far outside the rows of the profiles in each cell that has
/// hits: its first one, which lies in the cell after their count (the ninth number of the file is
/// the offset of the cells). A search that takes one without the check panics.
fn with_far_hits(bytes: &[u8]) -> Vec<u8> {
    let cells = number(bytes, 32);
    let mut damaged = bytes.to_vec();
    for cell in (cells..).step_by(16).take(RPS_BACKBONE_SIZE) {
        if number(bytes, cell) > 0 {
            damaged[cell + 4..cell + 8].copy_from_slice(&1_000_000_000i32.to_le_bytes());
        }
    }
    damaged
}

/// The `.rps` file `bytes` with the lowest score there is for the letter O in every row. No query
/// here has the letter, nor a frame of one, so a search without the check reports what it reports
/// on `bytes`.
fn with_low_scores(bytes: &[u8]) -> Vec<u8> {
    const O: usize = 26;
    let profiles = number(bytes, 4);
    let rows = 8 + 4 * (profiles + 1);
    let mut damaged = bytes.to_vec();
    for row in 0..number(bytes, 8 + 4 * profiles) {
        let score = rows + 4 * (28 * row + O);
        damaged[score..score + 4].copy_from_slice(&i32::MIN.to_le_bytes());
    }
    damaged
}

/// The damages of a volume's files that only a check at the search finds: the file, what is done
/// to it, and words of the refusal.
type Damage = (&'static str, fn(&[u8]) -> Vec<u8>, &'static str);
const DAMAGES: [Damage; 2] = [
    ("loo", with_far_hits, "names a position"),
    ("rps", with_low_scores, "with a score of"),
];

/// The `.aux` file `text` of a BLOSUM62 volume with the matrix BLOSUM45 and the gap costs 14/2.
pub(in crate::api) fn with_other_scoring(text: &str) -> String {
    let values = text.strip_prefix("BLOSUM62\n11\n1\n").unwrap();
    format!("BLOSUM45\n14\n2\n{values}")
}

/// Twice the first profile of the volume `volume` in `dir` as a query of `program` (for rpstblastn
/// one codon for each letter): the second search uses the cells and the profiles that the first
/// one has checked, and no others.
fn one_profile_twice(program: Program, dir: &Path, volume: &str) -> Vec<FastaRecord> {
    const LETTERS: &[u8] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    let psq = std::fs::read(dir.join(format!("{volume}.psq"))).unwrap();
    let letters: String = psq[1..]
        .iter()
        .take_while(|&&letter| letter != 0)
        .map(|&letter| char::from(LETTERS[usize::from(letter)]))
        .collect();
    let letters: String = match program {
        Program::Rpstblastn => letters.chars().map(codon).collect(),
        _ => letters,
    };
    let text = format!(">a\n{letters}\n>b\n{letters}\n");
    let query = read_fasta(program, Role::Query, text.as_bytes()).unwrap();
    assert_eq!(query.len(), 2);
    query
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

/// The HSPs of the query `query` among `hsps`, without their place among those of all queries
/// (another scoring may give the query before it another number of HSPs).
fn of_query(hsps: &[HspRecord], query: usize) -> Vec<HspRecord> {
    let mut hsps = hsps.to_vec();
    hsps.retain(|hsp| hsp.q_idx == query);
    hsps.iter_mut().for_each(|hsp| hsp.index = 0);
    hsps
}

/// The batches of a call begin the checks of a volume once; after a file is replaced between two
/// batches the next one begins them again, searches a sound file and refuses a damaged one, also
/// where it uses only what the batch before has checked.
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
        // The HSPs of the two batches, `between` run between them, and the checks that each began.
        let batches = |inputs: Inputs<'_>, between: &dyn Fn()| {
            let mut batches = run_batches(&search, inputs).unwrap();
            let mut begun = Vec::new();
            let mut next = || {
                let before = CHECKS_BEGUN.load(Relaxed);
                let batch = batches.next().unwrap();
                begun.push(CHECKS_BEGUN.load(Relaxed) - before);
                batch
            };
            let mut hsps = next().unwrap().hsps;
            between();
            let second = next().map(|batch| {
                hsps.extend(batch.hsps);
                hsps
            });
            assert!(batches.next().is_none(), "{name}");
            (second, begun)
        };
        let (hsps, begun) = batches(inputs, &|| {});
        assert_eq!(hsps.unwrap(), whole, "{name}");
        assert_eq!(begun, [volumes, 0], "{name}");
        for extension in ["aux", "loo", "rps"] {
            let file = dir.join(format!("{changed}.{extension}"));
            let bytes = std::fs::read(&file).unwrap();
            let (hsps, begun) = batches(inputs, &|| replace(&file, &bytes));
            assert_eq!(hsps.unwrap(), whole, "{changed}.{extension}");
            assert_eq!(begun, [volumes, 1], "{changed}.{extension}");
        }
        let twice = one_profile_twice(program, &dir, changed);
        let inputs = Inputs::database(&twice, db.to_str().unwrap());
        let whole = run_collect(&search, inputs, &["6"]).unwrap().hsps;
        for (extension, damage, refusal) in DAMAGES {
            let file = dir.join(format!("{changed}.{extension}"));
            let bytes = std::fs::read(&file).unwrap();
            let (error, _) = batches(inputs, &|| replace(&file, &damage(&bytes)));
            let error = error.unwrap_err().to_string();
            assert!(error.contains(refusal), "{changed}.{extension}: {error}");
            replace(&file, &bytes);
            let (hsps, _) = batches(inputs, &|| {});
            assert_eq!(hsps.unwrap(), whole, "{changed}.{extension}: put back");
        }
        // Another matrix in any one volume between the batches: the next batch is searched with it.
        let bases = match volumes {
            1 => vec![name.to_string()],
            _ => (0..volumes).map(|n| format!("{name}.{n:02}")).collect(),
        };
        for base in bases {
            let twice = one_profile_twice(program, &dir, &base);
            let inputs = Inputs::database(&twice, db.to_str().unwrap());
            let file = dir.join(format!("{base}.aux"));
            let text = std::fs::read_to_string(&file).unwrap();
            let before = run_collect(&search, inputs, &["6"]).unwrap().hsps;
            let other = with_other_scoring(&text);
            let (hsps, _) = batches(inputs, &|| replace(&file, other.as_bytes()));
            let after = run_collect(&search, inputs, &["6"]).unwrap().hsps;
            let hsps = hsps.unwrap();
            assert_eq!(of_query(&hsps, 0), of_query(&before, 0), "{base}");
            assert_eq!(of_query(&hsps, 1), of_query(&after, 1), "{base}");
            assert_ne!(of_query(&after, 1), of_query(&before, 1), "{base}");
            replace(&file, text.as_bytes());
        }
    }
}

/// The calls of a session begin the checks of a volume once, also a call of two searches
/// (rpsblast's of 6 and 8, which count the identities apart; 0 and 5 show the matrix and the gap
/// costs); after a change of any of a volume's files the next call opens the database again and
/// ends as a call without a session.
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
    let dir = profile_database("rps_mini3v");
    let mut query = queries(program);
    // (A query that certainly aligns the profile of the volume whose files change.)
    query.extend(one_profile_twice(program, &dir, "rps_mini3v.01"));
    let formats = ["6", "8", "0", "5"];
    let search = validate(program, &["-num_threads", "2"]).unwrap();
    let db = dir.join("rps_mini3v");
    let db = db.to_str().unwrap();
    let mut session = open_session(&search, db, &mut Vec::<u8>::new()).unwrap();
    // The reports of a call, or its error, with its openings of the database and the checks that it
    // began.
    let mut call = || {
        let counts = || [SEARCH_OPENINGS.load(Relaxed), CHECKS_BEGUN.load(Relaxed)];
        let before = counts();
        let call = session.run_collect_written(Queries::new(&query), &formats);
        let after = counts();
        let alone = run_collect_written(&search, Inputs::database(&query, db), &formats);
        let ended = match (call, alone) {
            (Ok(call), Ok(alone)) => {
                assert_eq!(call, alone);
                let reports = call.reports.iter().map(|report| report.bytes.as_slice());
                Ok(reports.collect::<Vec<_>>().concat())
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

    // Another matrix in one volume: the reports show the last one's.
    for (volume, shown) in [("00", "BLOSUM62"), ("01", "BLOSUM62"), ("02", "BLOSUM45")] {
        let file = dir.join(format!("rps_mini3v.{volume}.aux"));
        let text = std::fs::read_to_string(&file).unwrap();
        replace(&file, with_other_scoring(&text).as_bytes());
        let (other, counts) = call();
        let other = other.unwrap();
        assert_ne!(other, report, "{volume}");
        assert_eq!(counts, [1, 3], "{volume}");
        let matrix = format!("<Parameters_matrix>{shown}</Parameters_matrix>");
        assert!(
            String::from_utf8_lossy(&other).contains(&matrix),
            "{volume}"
        );
        replace(&file, text.as_bytes());
        assert_eq!(call().0, Ok(report.clone()), "{volume}: put back");
    }

    for (extension, damage, refusal) in DAMAGES {
        let file = dir.join(format!("rps_mini3v.01.{extension}"));
        let bytes = std::fs::read(&file).unwrap();
        replace(&file, &damage(&bytes));
        for _ in 0..2 {
            let error = call().0.unwrap_err();
            assert!(error.contains(refusal), "{extension}: {error}");
        }
        replace(&file, &bytes);
        assert_eq!(call().0, Ok(report.clone()), "{extension}: put back");
    }
}
