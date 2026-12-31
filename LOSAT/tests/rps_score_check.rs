//! Profile databases whose scores can leave NCBI's `Int4` sums (`rps_search::score_check`): the
//! search that first aligns such a profile with gaps is refused, in rpsblast, rpstblastn and
//! deltablast's domain search, at one thread and several, and a search that does not meet it
//! reports what it reports on the database without those scores. Each database has three profiles
//! and is written over by hand:
//!
//! - rpsblast and rpstblastn: `tests/db_search/rps/rps_mini`, three unrelated proteins. A query of
//!   one profile's letters aligns that profile alone (at `EVALUE`).
//! - deltablast, which needs the `.wcounts` and `.obsr` files: `tests/db_search/delta/deltatest`,
//!   three related proteins (serpins). A query of one profile's letters aligns all three, and the
//!   query that aligns none is a kinase (`q_pk.faa`).

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{empty_home, unique_dir, worker_log_if_unset, TempPath};

/// Letters that no query here has (NCBIstdaa O and J): scores that no extension reads.
const UNREAD: [usize; 2] = [26, 27];
const PROGRAMS: [&str; 3] = ["rpsblast", "rpstblastn", "deltablast"];
/// The `-evalue` of rpsblast and rpstblastn. At the default of 10 a chance match of the small
/// `rps_mini` is aligned with gaps; at this one an ungapped score needs NCBI's gap trigger, which
/// no profile reaches on another's letters.
const EVALUE: &str = "1e-6";

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// The base name of the database that `program` searches.
fn base_name(program: &str) -> &'static str {
    if program == "deltablast" {
        "deltatest"
    } else {
        "rps_mini"
    }
}

/// The bytes of `program`'s database file of `extension`.
fn file(program: &str, extension: &str) -> Vec<u8> {
    let name = format!("{}.{extension}", base_name(program));
    if program == "deltablast" {
        return std::fs::read(root().join("tests/db_search/delta").join(name)).unwrap();
    }
    inflated(&name)
}

/// The NCBIstdaa letters of the three profiles of `program`'s database.
fn profiles(program: &str) -> Vec<Vec<u8>> {
    let psq = file(program, "psq");
    let profiles: Vec<Vec<u8>> = psq[1..psq.len() - 1]
        .split(|&letter| letter == 0)
        .map(<[u8]>::to_vec)
        .collect();
    let lengths: Vec<usize> = profiles.iter().map(Vec::len).collect();
    if program == "deltablast" {
        assert_eq!(lengths, [364, 369, 359]);
    } else {
        assert_eq!(lengths, [190, 180, 190]);
    }
    profiles
}

/// A cell of a profile's rows: (profile, row, letter, score).
type Cell = (usize, usize, usize, i32);

/// A copy of `program`'s database with `cells` written over in its `.rps` file, in a directory of
/// its own.
fn database(program: &str, name: &str, cells: &[Cell]) -> (TempPath, PathBuf) {
    let dir = unique_dir(&format!("rps_score_check_{program}_{name}"));
    let base = dir.join(base_name(program));
    let mut extensions = vec!["aux", "freq", "loo", "phr", "pin", "psq", "rps"];
    if program == "deltablast" {
        extensions.extend(["obsr", "psd", "psi", "wcounts"]);
    } else {
        extensions.extend(["pdb", "pos", "pot", "ptf", "pto"]);
    }
    for extension in extensions {
        let mut bytes = file(program, extension);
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
        std::fs::write(base.with_extension(extension), bytes).unwrap();
    }
    (dir, base)
}

/// Gives profile 0 of the `rps_mini` at `db` `count` more letters in its `.psq` file (and in the
/// `.pin` file's offsets) than it has columns in the `.rps` file.
fn lengthen_profile_0(db: &Path, count: u32) {
    // The end of profile 0 (its sentinel byte).
    const END: usize = 191;
    let path = db.with_extension("psq");
    let mut letters = std::fs::read(&path).unwrap();
    assert_eq!(letters[END], 0);
    letters.splice(END..END, (0..count).map(|_| 1));
    std::fs::write(path, letters).unwrap();
    // The last three numbers of the `.pin` file are the starts of the profiles 1 and 2 and the end.
    let path = db.with_extension("pin");
    let mut index = std::fs::read(&path).unwrap();
    let starts = index.len() - 12;
    for (number, expected) in index[starts..].chunks_exact_mut(4).zip([192, 373, 564]) {
        let start = u32::from_be_bytes((&*number).try_into().unwrap());
        assert_eq!(start, expected);
        number.copy_from_slice(&(start + count).to_be_bytes());
    }
    std::fs::write(path, index).unwrap();
}

/// The letters of the profiles `which` of `program`'s database as FASTA (`fasta`).
fn queries(program: &str, which: &[usize]) -> String {
    fasta(program, &profiles(program), which)
}

/// The letters of the profiles `which` of `profiles` as FASTA, for rpstblastn one codon for each
/// letter.
fn fasta(program: &str, profiles: &[Vec<u8>], which: &[usize]) -> String {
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

/// Queries that do not align profile 1 of `program`'s database, as FASTA.
fn others(program: &str) -> Vec<String> {
    if program == "deltablast" {
        let kinase = root().join("tests/db_search/delta/q_pk.faa");
        vec![std::fs::read_to_string(kinase).unwrap()]
    } else {
        vec![queries(program, &[0]), queries(program, &[2])]
    }
}

struct Run {
    status: Option<i32>,
    stdout: String,
    stderr: String,
}

/// `program` on the queries `fasta` against `db`.
fn run(program: &str, db: &Path, fasta: &str, args: &[&str], env: &[(&str, &str)]) -> Run {
    let query = db.with_file_name(format!("{program}.fa"));
    std::fs::write(&query, fasta).unwrap();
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
        command.arg("-db").arg(db).args(["-evalue", EVALUE]);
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

/// The start of the refusal of the sum of the profile `profile` and its end.
fn assert_sum_refused(run: &Run, program: &str, profile: usize, case: &str) {
    let start = format!("a profile database whose profile {profile} can score ");
    assert_refused(run, &start, case);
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
    for program in PROGRAMS {
        let (_plain_dir, plain) = database(program, "plain", &[]);
        let (_sum_dir, sum) = database(
            program,
            "sum",
            &[(1, 5, UNREAD[0], i32::MAX), (1, 6, UNREAD[1], i32::MAX)],
        );
        let (_low_dir, low) = database(program, "low", &[(1, 5, UNREAD[0], i32::MIN)]);
        let own = queries(program, &[1]);
        for args in arguments(program) {
            for (index, query) in others(program).iter().enumerate() {
                let expected = run(program, &plain, query, &args, &[]);
                assert_eq!(expected.status, Some(0), "{}", expected.stderr);
                assert!(!expected.stdout.is_empty(), "{program} {args:?} {index}");
                for db in [&sum, &low] {
                    let unmet = run(program, db, query, &args, &[]);
                    let case = format!("{program} {args:?} other {index} {}", db.display());
                    assert_eq!(unmet.status, Some(0), "{case}: {}", unmet.stderr);
                    assert_eq!(unmet.stdout, expected.stdout, "{case}");
                }
            }
            let case = format!("{program} {args:?} own letters");
            let refused = run(program, &sum, &own, &args, &[]);
            assert_sum_refused(&refused, program, 1, &case);
            assert_eq!(refused.stdout, "", "{case}");
            let refused = run(program, &low, &own, &args, &[]);
            assert_refused(&refused, &low_refusal(program, i32::MIN), &case);
            assert_eq!(refused.stdout, "", "{case}");
        }
        // The letters of a related profile meet it too.
        if program == "deltablast" {
            let related = queries(program, &[0]);
            let refused = run(program, &sum, &related, &[], &[]);
            assert_sum_refused(&refused, program, 1, "deltablast related letters");
        }
    }
}

// Scores that the ungapped extensions of the hit read: the hit is found whatever its sum, so the
// run is refused, and does not lose the hit.
#[test]
fn a_hit_whose_own_scores_leave_32_bits_is_refused_and_not_lost() {
    for program in PROGRAMS {
        let letters = &profiles(program)[1];
        let read = |row: usize, score: i32| (1, row, usize::from(letters[row]), score);
        let own = queries(program, &[1]);
        for (name, cells, lowest) in [
            ("one", vec![read(150, i32::MAX)], None),
            ("two", vec![read(100, i32::MAX), read(150, i32::MAX)], None),
            ("drop", vec![read(150, i32::MIN)], Some(i32::MIN)),
            (
                "all",
                (0..letters.len()).map(|row| read(row, i32::MAX)).collect(),
                None,
            ),
        ] {
            let (_dir, db) = database(program, name, &cells);
            for args in arguments(program) {
                let refused = run(program, &db, &own, &args, &[]);
                let case = format!("{name}: {program} {args:?}");
                match lowest {
                    None => assert_sum_refused(&refused, program, 1, &case),
                    Some(score) => {
                        assert_refused(&refused, &low_refusal(program, score), &case);
                    }
                }
            }
        }
    }
}

// A query of more than 5,000,000 letters is searched in two chunks. A word of the second whose cell
// names a row that is not there is refused before the profile that the first aligns, as in a query
// of one chunk, where the cells are asked for first.
#[test]
fn a_bad_cell_of_a_later_chunk_is_refused_before_the_first_chunks_profile() {
    // The cell of WWW, a word of no profile, after the header and the cells before it.
    const WWW: usize = 20 << 10 | 20 << 5 | 20;
    let program = "rpsblast";
    let cells = [(1, 5, UNREAD[0], i32::MAX), (1, 6, UNREAD[1], i32::MAX)];
    let (_sum_dir, sum) = database(program, "chunks", &cells);
    let mut query = queries(program, &[1]).trim_end().to_string();
    query.push_str(&"X".repeat(5_000_000));
    query.push_str("WWW\n");
    let args = ["-comp_based_stats", "0"];
    assert_sum_refused(&run(program, &sum, &query, &args, &[]), program, 1, "sum");
    let path = sum.with_extension("loo");
    let mut loo = std::fs::read(&path).unwrap();
    for (at, value) in [1i32, 1_000_000, 0, 0].into_iter().enumerate() {
        let at = 40 + 16 * WWW + 4 * at;
        loo[at..at + 4].copy_from_slice(&value.to_le_bytes());
    }
    std::fs::write(&path, loo).unwrap();
    let refusal = format!(".loo word {WWW} names a position outside the profiles' rows");
    for threads in ["1", "4"] {
        let args = ["-comp_based_stats", "0", "-num_threads", threads];
        assert_refused(&run(program, &sum, &query, &args, &[]), &refusal, threads);
    }
}

// The reports of the query batches before the one that meets the profile are written, as those
// before an error of NCBI's search are; its own batch writes none.
#[test]
fn the_batches_before_the_refused_one_are_reported() {
    let single = [("BATCH_SIZE", "10")];
    for program in ["rpsblast", "rpstblastn"] {
        let (_plain_dir, plain) = database(program, "batch_plain", &[]);
        let (_sum_dir, sum) = database(
            program,
            "batch_sum",
            &[(1, 5, UNREAD[0], i32::MAX), (1, 6, UNREAD[1], i32::MAX)],
        );
        for args in arguments(program) {
            let case = format!("{program} {args:?}");
            let first = run(program, &plain, &queries(program, &[0]), &args, &single);
            assert!(!first.stdout.is_empty(), "{case}");
            let refused = run(program, &sum, &queries(program, &[0, 1, 2]), &args, &single);
            assert_sum_refused(&refused, program, 1, &case);
            assert_eq!(refused.stdout, first.stdout, "{case}");
            let refused = run(program, &sum, &queries(program, &[1, 0]), &args, &single);
            assert_sum_refused(&refused, program, 1, &case);
            assert_eq!(refused.stdout, "", "{case}");
        }
        let args = ["-num_threads", "1"];
        let refused = run(program, &sum, &queries(program, &[0, 1]), &args, &[]);
        assert_sum_refused(&refused, program, 1, "one batch");
        assert_eq!(refused.stdout, "", "one batch");
    }
}

// Without composition-based statistics the traceback reads as many `.rps` rows as the profile has
// `.psq` letters. Profile 0 lengthened by three reads its own rows, its sentinel row and the first
// two of profile 1, which the check before the gapped alignment has not read.
#[test]
fn the_rows_of_the_next_profile_that_a_traceback_reads_are_checked() {
    const HALF: i32 = 1_200_000_000;
    let own = (0, 5, UNREAD[0], HALF);
    for program in ["rpsblast", "rpstblastn"] {
        let query = queries(program, &[0]);
        let without = |db: &Path, threads: &str| {
            let args = ["-comp_based_stats", "0", "-num_threads", threads];
            run(program, db, &query, &args, &[])
        };
        let (_plain_dir, plain) = database(program, "past_plain", &[]);
        lengthen_profile_0(&plain, 3);
        let expected = without(&plain, "1");
        assert_eq!(expected.status, Some(0), "{program}: {}", expected.stderr);
        assert!(!expected.stdout.is_empty(), "{program}");
        for threads in ["1", "4"] {
            for (row, read) in [(0, true), (1, true), (2, false)] {
                let case = format!("{program} low row {row}, {threads} threads");
                let (_dir, db) = database(
                    program,
                    &format!("past_low{row}_{threads}"),
                    &[(1, row, UNREAD[1], i32::MIN)],
                );
                lengthen_profile_0(&db, 3);
                let run = without(&db, threads);
                if read {
                    assert_refused(&run, &low_refusal(program, i32::MIN), &case);
                    assert_eq!(run.stdout, "", "{case}");
                } else {
                    assert_eq!(run.status, Some(0), "{case}: {}", run.stderr);
                    assert_eq!(run.stdout, expected.stdout, "{case}");
                }
            }
            // Two scores of which each profile holds one: only the rows read together pass 32 bits.
            let case = format!("{program} sum, {threads} threads");
            let (_dir, db) = database(
                program,
                &format!("past_sum_{threads}"),
                &[own, (1, 1, UNREAD[1], HALF)],
            );
            // (rpsblast's rescale refuses such a score of the profile's own.)
            if program == "rpstblastn" {
                let each = without(&db, threads);
                assert_eq!(each.status, Some(0), "{case}: {}", each.stderr);
            }
            lengthen_profile_0(&db, 3);
            let refused = without(&db, threads);
            assert_sum_refused(&refused, program, 0, &case);
            assert_eq!(refused.stdout, "", "{case}");
        }
    }
}

/// The bytes of the file `name` of `tests/db_search/rps`, which is kept as `name.gz`.
fn inflated(name: &str) -> Vec<u8> {
    let path = root().join(format!("tests/db_search/rps/{name}.gz"));
    let mut bytes = Vec::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut bytes)
        .unwrap();
    bytes
}

/// A copy of `rps_mini3v`, three volumes of one profile each, with `edit` applied to the file
/// `rps_mini3v.01.EXTENSION`.
fn three_volumes(name: &str, extension: &str, edit: impl FnOnce(&mut [u8])) -> (TempPath, PathBuf) {
    let dir = unique_dir(&format!("rps_score_check_3v_{name}"));
    std::fs::write(dir.join("rps_mini3v.pal"), inflated("rps_mini3v.pal")).unwrap();
    for volume in ["00", "01", "02"] {
        for kind in [
            "aux", "freq", "loo", "pdb", "phr", "pin", "pos", "pot", "psq", "ptf", "pto", "rps",
        ] {
            let file = format!("rps_mini3v.{volume}.{kind}");
            std::fs::write(dir.join(&file), inflated(&file)).unwrap();
        }
    }
    let path = dir.join(format!("rps_mini3v.01.{extension}"));
    let mut bytes = std::fs::read(&path).unwrap();
    edit(&mut bytes);
    std::fs::write(path, bytes).unwrap();
    let base = dir.join("rps_mini3v");
    (dir, base)
}

// What the run has checked of a volume stands for that volume alone: the first volume's profile 0 is
// aligned and its cell used before the second volume's, which are bad, in the two-hit and the
// one-hit walks.
#[test]
fn the_checks_of_one_volume_do_not_stand_for_another() {
    // The place in a `.loo` file of the cell of a word, and the hits it counts.
    let cell_at = |word: usize| 40 + 16 * word;
    let hits = |table: &[u8], word: usize| {
        i32::from_le_bytes(table[cell_at(word)..][..4].try_into().unwrap())
    };
    let letters: Vec<Vec<u8>> = ["00", "01"]
        .iter()
        .map(|volume| {
            let psq = inflated(&format!("rps_mini3v.{volume}.psq"));
            let letters = psq[1..psq.len() - 1].to_vec();
            assert!(!letters.contains(&0), "one profile in volume {volume}");
            letters
        })
        .collect();
    // A word of the first volume's profile that both volumes' tables list.
    let tables = ["00", "01"].map(|volume| inflated(&format!("rps_mini3v.{volume}.loo")));
    let word = letters[0]
        .windows(3)
        .map(|word| {
            word.iter()
                .fold(0, |index, &letter| index << 5 | usize::from(letter))
        })
        .find(|&word| tables.iter().all(|table| hits(table, word) > 0))
        .expect("a word of both volumes");

    let (_plain_dir, plain) = three_volumes("plain", "rps", |_| {});
    let (_low_dir, low) = three_volumes("low", "rps", |rows| {
        // Row 5 of the one profile, after the header of two numbers and the profile's two offsets.
        let at = 16 + 4 * (28 * 5 + UNREAD[0]);
        rows[at..at + 4].copy_from_slice(&i32::MIN.to_le_bytes());
    });
    let (_cell_dir, cell) = three_volumes("cell", "loo", |table| {
        for (k, value) in [1, 1_000_000, 0, 0i32].into_iter().enumerate() {
            let at = cell_at(word) + 4 * k;
            table[at..at + 4].copy_from_slice(&value.to_le_bytes());
        }
    });
    for program in ["rpsblast", "rpstblastn"] {
        let first = fasta(program, &letters, &[0]);
        let both = fasta(program, &letters, &[0, 1]);
        for threads in ["1", "4"] {
            for window in ["40", "0"] {
                let args = ["-num_threads", threads, "-window_size", window];
                let case = format!("{program} {args:?}");
                let expected = run(program, &plain, &first, &args, &[]);
                assert_eq!(expected.status, Some(0), "{case}: {}", expected.stderr);
                assert!(!expected.stdout.is_empty(), "{case}");
                // The first volume's profile alone is aligned.
                let unmet = run(program, &low, &first, &args, &[]);
                assert_eq!(unmet.status, Some(0), "{case}: {}", unmet.stderr);
                assert_eq!(unmet.stdout, expected.stdout, "{case}");
                let refused = run(program, &low, &both, &args, &[]);
                assert_refused(&refused, &low_refusal(program, i32::MIN), &case);
                let refused = run(program, &cell, &first, &args, &[]);
                let refusal =
                    format!("whose .loo word {word} names a position outside the profiles' rows");
                assert_refused(&refused, &refusal, &case);
            }
        }
    }
}
