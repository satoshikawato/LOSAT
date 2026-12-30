//! Profile databases whose scores can leave NCBI's `Int4` sums (`rps_search::score_check`): the
//! search that first aligns such a profile with gaps is refused, in rpsblast, rpstblastn and
//! deltablast's domain search, at one thread and several, and a search that does not meet it
//! reports what it reports on the database without those scores. The database is
//! `tests/db_search/delta/deltatest` (three profiles) with some cells of its `.rps` file written
//! over; its queries are the profiles' own letters, each of which finds its profile alone.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{empty_home, unique_dir, worker_log_if_unset, TempPath};

/// Letters that no query here has (NCBIstdaa O and J): scores that no extension reads.
const UNREAD: [usize; 2] = [26, 27];
const PROGRAMS: [&str; 3] = ["rpsblast", "rpstblastn", "deltablast"];

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

fn delta(file: &str) -> PathBuf {
    root().join("tests/db_search/delta").join(file)
}

/// The NCBIstdaa letters of the three profiles.
fn profiles() -> Vec<Vec<u8>> {
    let psq = std::fs::read(delta("deltatest.psq")).unwrap();
    let profiles: Vec<Vec<u8>> = psq[1..psq.len() - 1]
        .split(|&letter| letter == 0)
        .map(<[u8]>::to_vec)
        .collect();
    assert_eq!(
        profiles.iter().map(Vec::len).collect::<Vec<_>>(),
        [364, 369, 359]
    );
    profiles
}

/// A cell of a profile's rows: (profile, row, letter, score).
type Cell = (usize, usize, usize, i32);

/// A copy of `deltatest` with `cells` written over, in a directory of its own.
fn database(name: &str, cells: &[Cell]) -> (TempPath, PathBuf) {
    let dir = unique_dir(&format!("rps_score_check_{name}"));
    for extension in [
        "aux", "freq", "loo", "obsr", "phr", "pin", "psd", "psi", "psq", "rps", "wcounts",
    ] {
        let mut bytes = std::fs::read(delta(&format!("deltatest.{extension}"))).unwrap();
        if extension == "rps" {
            let int4 = |at: usize| i32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
            let profiles = int4(4) as usize;
            let places: Vec<(usize, i32)> = cells
                .iter()
                .map(|&(profile, row, letter, score)| {
                    let row = int4(8 + 4 * profile) as usize + row;
                    (8 + 4 * (profiles + 1) + 4 * (28 * row + letter), score)
                })
                .collect();
            for (at, score) in places {
                bytes[at..at + 4].copy_from_slice(&score.to_le_bytes());
            }
        }
        std::fs::write(dir.join(format!("deltatest.{extension}")), bytes).unwrap();
    }
    let base = dir.join("deltatest");
    (dir, base)
}

/// The queries of the profiles `which` as FASTA, for rpstblastn one codon for each letter.
fn queries(program: &str, which: &[usize]) -> String {
    const LETTERS: &[u8] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    let codon = |letter: u8| match letter {
        b'A' => "GCT",
        b'C' => "TGT",
        b'D' => "GAT",
        b'E' => "GAA",
        b'F' => "TTT",
        b'G' => "GGT",
        b'H' => "CAT",
        b'I' => "ATT",
        b'K' => "AAA",
        b'L' => "CTG",
        b'M' => "ATG",
        b'N' => "AAT",
        b'P' => "CCT",
        b'Q' => "CAA",
        b'R' => "CGT",
        b'S' => "TCT",
        b'T' => "ACT",
        b'V' => "GTT",
        b'W' => "TGG",
        b'Y' => "TAT",
        _ => "NNN",
    };
    let profiles = profiles();
    let mut text = String::new();
    for &query in which {
        text.push_str(&format!(">q{query}\n"));
        for &letter in &profiles[query] {
            let letter = LETTERS[usize::from(letter)];
            if program == "rpstblastn" {
                text.push_str(codon(letter));
            } else {
                text.push(char::from(letter));
            }
        }
        text.push('\n');
    }
    text
}

struct Run {
    status: Option<i32>,
    stdout: String,
    stderr: String,
}

/// `program` on the queries of the profiles `which` against `db`.
fn run(program: &str, db: &Path, which: &[usize], args: &[&str], env: &[(&str, &str)]) -> Run {
    let name = which.iter().map(usize::to_string).collect::<String>();
    let query = db.with_file_name(format!("{program}_{name}.fa"));
    std::fs::write(&query, queries(program, which)).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    empty_home(&mut command, root());
    let _log = worker_log_if_unset(&mut command, "rps_score_check");
    command
        .current_dir(root())
        .env_remove("BLASTDB")
        .env_remove("BATCH_SIZE")
        .envs(env.iter().copied())
        .arg(program)
        .arg("-query")
        .arg(&query);
    if program == "deltablast" {
        command
            .arg("-rpsdb")
            .arg(db)
            .args(["-db", "tests/db_search/delta/dbs"]);
    } else {
        command.arg("-db").arg(db);
    }
    let output = command
        .args(["-outfmt", "6"])
        .args(args)
        .output()
        .expect("runs losat");
    Run {
        status: output.status.code(),
        stdout: String::from_utf8(output.stdout).unwrap(),
        stderr: String::from_utf8(output.stderr).unwrap(),
    }
}

fn assert_refused(run: &Run, refusal: &str, case: &str) {
    assert_eq!(run.status, Some(1), "{case}: {}", run.stderr);
    assert!(run.stderr.contains(refusal), "{case}: {}", run.stderr);
}

fn low_refusal(program: &str, score: i32) -> String {
    format!(
        "a profile database with a score of {score} (below -195225786, where NCBI BLAST+'s 32-bit scores can overflow) is not supported by LOSAT's {}",
        program.to_uppercase()
    )
}

/// The start of the refusal of profile 1's sum and its end.
fn assert_sum_refused(run: &Run, program: &str, case: &str) {
    assert_refused(run, "a profile database whose profile 1 can score ", case);
    let end = format!(
        " (above 2147483647, where NCBI BLAST+'s 32-bit scores overflow) is not supported by LOSAT's {}",
        program.to_uppercase()
    );
    assert_refused(run, &end, case);
}

fn arguments(program: &str) -> Vec<Vec<&'static str>> {
    let statistics: &[&str] = if program == "deltablast" {
        &["1"]
    } else {
        &["0", "1"]
    };
    ["1", "4"]
        .iter()
        .flat_map(|threads| {
            statistics
                .iter()
                .map(move |cbs| vec!["-num_threads", *threads, "-comp_based_stats", *cbs])
        })
        .collect()
}

#[test]
fn a_profile_whose_scores_can_leave_32_bits_is_refused_where_a_search_meets_it() {
    let (_plain_dir, plain) = database("plain", &[]);
    let (_sum_dir, sum) = database(
        "sum",
        &[(1, 5, UNREAD[0], i32::MAX), (1, 6, UNREAD[1], i32::MAX)],
    );
    let (_low_dir, low) = database("low", &[(1, 5, UNREAD[0], i32::MIN)]);
    for program in PROGRAMS {
        for args in arguments(program) {
            for query in [0, 2] {
                let expected = run(program, &plain, &[query], &args, &[]);
                assert_eq!(expected.status, Some(0), "{}", expected.stderr);
                assert!(!expected.stdout.is_empty(), "{program} {args:?} {query}");
                for db in [&sum, &low] {
                    let met = run(program, db, &[query], &args, &[]);
                    let case = format!("{program} {args:?} query {query} {}", db.display());
                    assert_eq!(met.status, Some(0), "{case}: {}", met.stderr);
                    assert_eq!(met.stdout, expected.stdout, "{case}");
                }
            }
            let case = format!("{program} {args:?} query 1");
            let refused = run(program, &sum, &[1], &args, &[]);
            assert_sum_refused(&refused, program, &case);
            assert_eq!(refused.stdout, "", "{case}");
            let refused = run(program, &low, &[1], &args, &[]);
            assert_refused(&refused, &low_refusal(program, i32::MIN), &case);
            assert_eq!(refused.stdout, "", "{case}");
        }
    }
}

// Scores that the ungapped extensions of the hit read: the hit is found whatever its sum, so the
// run is refused, and does not lose the hit.
#[test]
fn a_hit_whose_own_scores_leave_32_bits_is_refused_and_not_lost() {
    let letters = &profiles()[1];
    let read = |row: usize, score: i32| (1, row, usize::from(letters[row]), score);
    for (name, cells, lowest) in [
        ("one", vec![read(180, i32::MAX)], None),
        ("two", vec![read(100, i32::MAX), read(180, i32::MAX)], None),
        ("drop", vec![read(180, i32::MIN)], Some(i32::MIN)),
        (
            "all",
            (0..letters.len()).map(|row| read(row, i32::MAX)).collect(),
            None,
        ),
    ] {
        let (_dir, db) = database(name, &cells);
        for program in PROGRAMS {
            for args in arguments(program) {
                let refused = run(program, &db, &[1], &args, &[]);
                let case = format!("{name}: {program} {args:?}");
                match lowest {
                    None => assert_sum_refused(&refused, program, &case),
                    Some(score) => {
                        assert_refused(&refused, &low_refusal(program, score), &case);
                    }
                }
            }
        }
    }
}

// The reports of the query batches before the one that meets the profile are written, as those
// before an error of NCBI's search are; its own batch writes none.
#[test]
fn the_batches_before_the_refused_one_are_reported() {
    let (_plain_dir, plain) = database("batch_plain", &[]);
    let (_sum_dir, sum) = database(
        "batch_sum",
        &[(1, 5, UNREAD[0], i32::MAX), (1, 6, UNREAD[1], i32::MAX)],
    );
    let single = [("BATCH_SIZE", "10")];
    for program in ["rpsblast", "rpstblastn"] {
        for args in arguments(program) {
            let case = format!("{program} {args:?}");
            let first = run(program, &plain, &[0], &args, &single);
            assert!(!first.stdout.is_empty(), "{case}");
            let refused = run(program, &sum, &[0, 1, 2], &args, &single);
            assert_sum_refused(&refused, program, &case);
            assert_eq!(refused.stdout, first.stdout, "{case}");
            let refused = run(program, &sum, &[1, 0], &args, &single);
            assert_sum_refused(&refused, program, &case);
            assert_eq!(refused.stdout, "", "{case}");
        }
    }
    let args = ["-num_threads", "1"];
    let refused = run("rpsblast", &sum, &[0, 1], &args, &[]);
    assert_sum_refused(&refused, "rpsblast", "one batch");
    assert_eq!(refused.stdout, "", "one batch");
}
