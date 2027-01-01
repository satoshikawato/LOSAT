//! Profile databases whose lookup table (`.loo`) lists a hit outside the profiles' rows
//! (`rps_search::cell_check`): the search whose query first has the word of that hit is refused, in
//! rpsblast, rpstblastn and deltablast's domain search, at one thread and several, and a search
//! whose queries do not have it reports what it reports on the database as it was. The database is
//! `tests/db_search/delta/deltatest` with a cell or a list of its `.loo` file written over; the
//! queries are a serpin, which has the word GLP, and a kinase, which has it in no frame.

use std::path::{Path, PathBuf};

use crate::support::temp::empty_home;
use crate::support::{crate_dir, losat, scratch, test_file, Run, TempPath};

const PROGRAMS: [&str; 3] = ["rpsblast", "rpstblastn", "deltablast"];
const SERPIN: &str = "q_serpin.faa";
const KINASE: &str = "q_pk.faa";
/// The cells of the `.loo` file start after its header, its overflow array after the cells.
const CELLS: usize = 40;
const OVERFLOW: usize = CELLS + ((1 << 15) + 1) * 16;

fn delta(file: &str) -> PathBuf {
    test_file("db_search/delta").join(file)
}

/// The place in the file of the cell of a word of NCBIstdaa letters.
fn cell_at(word: [usize; 3]) -> usize {
    CELLS + 16 * word.iter().fold(0, |index, letter| index << 5 | letter)
}

fn int4(bytes: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}

fn write_int4(bytes: &mut [u8], at: usize, value: i32) {
    bytes[at..at + 4].copy_from_slice(&value.to_le_bytes());
}

/// A copy of `deltatest` whose `.loo` file `edit` changed, in a directory of its own.
fn database(name: &str, edit: impl FnOnce(&mut Vec<u8>)) -> (TempPath, PathBuf) {
    let dir = scratch(&format!("rps_cell_check_{name}"));
    for extension in [
        "aux", "freq", "obsr", "phr", "pin", "psd", "psi", "psq", "rps", "wcounts",
    ] {
        let file = format!("deltatest.{extension}");
        std::fs::copy(delta(&file), dir.join(file)).unwrap();
    }
    let mut loo = std::fs::read(delta("deltatest.loo")).unwrap();
    edit(&mut loo);
    std::fs::write(dir.join("deltatest.loo"), loo).unwrap();
    let base = dir.join("deltatest");
    (dir, base)
}

/// The queries of the FASTA files `files`, for rpstblastn one codon for each letter.
fn queries(program: &str, files: &[&str]) -> String {
    let codon = |letter: char| match letter {
        'A' => "GCT",
        'C' => "TGT",
        'D' => "GAT",
        'E' => "GAA",
        'F' => "TTT",
        'G' => "GGT",
        'H' => "CAT",
        'I' => "ATT",
        'K' => "AAA",
        'L' => "CTG",
        'M' => "ATG",
        'N' => "AAT",
        'P' => "CCT",
        'Q' => "CAA",
        'R' => "CGT",
        'S' => "TCT",
        'T' => "ACT",
        'V' => "GTT",
        'W' => "TGG",
        'Y' => "TAT",
        other => panic!("no codon for {other}"),
    };
    let mut text = String::new();
    for file in files {
        for line in std::fs::read_to_string(delta(file)).unwrap().lines() {
            if program == "rpstblastn" && !line.starts_with('>') {
                text.extend(line.trim().chars().map(codon));
            } else {
                text.push_str(line);
            }
            text.push('\n');
        }
    }
    text
}

fn run(program: &str, db: &Path, files: &[&str], args: &[&str], env: &[(&str, &str)]) -> Run {
    let query = db.with_file_name("query.fa");
    std::fs::write(&query, queries(program, files)).unwrap();
    let mut command = losat();
    empty_home(&mut command, crate_dir());
    command
        .current_dir(crate_dir())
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
    let output = command.args(args).output().expect("runs losat");
    // The reports and the messages are UTF-8.
    std::str::from_utf8(&output.stdout).expect("a UTF-8 report");
    std::str::from_utf8(&output.stderr).expect("UTF-8 messages");
    output.into()
}

fn assert_refused(run: &Run, program: &str, word: usize, case: &str) {
    assert_eq!(run.code, Some(1), "{case}: {}", run.stderr);
    let refusal = format!(
        "a profile database whose .loo word {word} names a position outside the profiles' rows is not supported by LOSAT's {}",
        program.to_uppercase()
    );
    assert!(run.stderr.contains(&refusal), "{case}: {}", run.stderr);
}

// NCBIstdaa: G 7, L 11, P 14; J 27, a letter of no query here.
const GLP: [usize; 3] = [7, 11, 14];
const GLP_INDEX: usize = 7534;
const JJJ: [usize; 3] = [27, 27, 27];

/// The third entry of GLP's list in the overflow array, or a cell of one hit for it, or for a word
/// that no query has, names a row that is not there.
fn bad_databases(name: &str) -> [(bool, TempPath, PathBuf); 3] {
    let run_entry = database(&format!("{name}_run"), |loo| {
        let cell = cell_at(GLP);
        assert!(int4(loo, cell) > 4, "GLP has a list in the overflow array");
        let at = OVERFLOW + int4(loo, cell + 8) as usize + 8;
        write_int4(loo, at, 1_000_000);
    });
    let one_hit = |word: [usize; 3], entry: i32| {
        move |loo: &mut Vec<u8>| {
            let cell = cell_at(word);
            for (k, value) in [1, entry, 0, 0].into_iter().enumerate() {
                write_int4(loo, cell + 4 * k, value);
            }
        }
    };
    let in_cell = database(&format!("{name}_cell"), one_hit(GLP, -7));
    let unused = database(&format!("{name}_unused"), one_hit(JJJ, 1_000_000));
    [
        (true, run_entry.0, run_entry.1),
        (true, in_cell.0, in_cell.1),
        (false, unused.0, unused.1),
    ]
}

#[test]
fn a_bad_cell_is_refused_where_a_query_has_its_word() {
    let (_plain_dir, plain) = database("plain", |_| {});
    let bad = bad_databases("met");
    for program in PROGRAMS {
        for threads in ["1", "4"] {
            let args = ["-num_threads", threads, "-outfmt", "7 qseqid sseqid evalue"];
            let expected = [KINASE, SERPIN].map(|file| {
                let run = run(program, &plain, &[file], &args, &[]);
                assert_eq!(run.code, Some(0), "{}", run.stderr);
                run.text()
            });
            for (glp, _dir, db) in &bad {
                let case = format!("{program} {threads} threads {}", db.display());
                // (The comments name the database.)
                let as_plain =
                    |text: &str| text.replace(db.to_str().unwrap(), plain.to_str().unwrap());
                let kinase = run(program, db, &[KINASE], &args, &[]);
                assert_eq!(kinase.code, Some(0), "{case}: {}", kinase.stderr);
                assert_eq!(as_plain(&kinase.text()), expected[0], "{case}");
                let serpin = run(program, db, &[SERPIN], &args, &[]);
                if *glp {
                    assert_refused(&serpin, program, GLP_INDEX, &case);
                    assert_eq!(serpin.text(), "", "{case}");
                } else {
                    assert_eq!(serpin.code, Some(0), "{case}: {}", serpin.stderr);
                    assert_eq!(as_plain(&serpin.text()), expected[1], "{case}");
                }
            }
        }
    }
}

// The reports of the query batches before the one that meets the cell are written, as those
// before an error of NCBI's search are; its own batch writes none.
#[test]
fn the_batches_before_the_bad_cell_are_reported() {
    let single = [("BATCH_SIZE", "10")];
    let [(_, _dir, db), ..] = bad_databases("batches");
    for program in ["rpsblast", "rpstblastn"] {
        for threads in ["1", "4"] {
            let case = format!("{program} {threads} threads");
            let args = ["-num_threads", threads, "-outfmt", "7 qseqid sseqid evalue"];
            let first = run(program, &db, &[KINASE], &args, &single);
            assert_eq!(first.code, Some(0), "{case}: {}", first.stderr);
            // (The last line counts the queries of the run.)
            let first = first.text();
            let (first, _) = first.rsplit_once("# BLAST processed").unwrap();
            assert!(!first.is_empty(), "{case}");
            let refused = run(program, &db, &[KINASE, SERPIN, KINASE], &args, &single);
            assert_refused(&refused, program, GLP_INDEX, &case);
            assert_eq!(refused.text(), first, "{case}");
        }
    }
}

// What the cells alone show is refused at the opening, whatever the queries: a file cut inside its
// overflow array.
#[test]
fn a_cut_table_is_refused_whatever_the_queries() {
    let (_dir, db) = database("cut", |loo| {
        assert!(loo.len() > OVERFLOW + 4);
        loo.truncate(loo.len() - 4);
    });
    for program in PROGRAMS {
        let run = run(program, &db, &[KINASE], &["-outfmt", "6"], &[]);
        assert_eq!(run.code, Some(1), "{program}: {}", run.stderr);
        assert!(
            run.stderr
                .contains("names a position outside the profiles' rows"),
            "{program}: {}",
            run.stderr
        );
        assert_eq!(run.text(), "", "{program}");
    }
}
