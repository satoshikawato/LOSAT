//! The traceback of a long `-subject` record on the ranges of its HSPs (`LOSAT_X_BNTBRANGE`,
//! `src/algorithm/blastn/blast_engine/traceback_subject.rs` `trace_record`), on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
//! NCBI fetches a database's long sequence in the ranges of its HSPs, and again whole when an
//! alignment meets the end of a range; a `-subject` record it has whole. LOSAT decodes both in
//! ranges, which must change no report: each search is compared with `LOSAT_X_BNTBRANGE=0` (the
//! whole record), and the `[X_BNTBRANGE]` line (`LOSAT_X_BNTBRANGELOG=1`) tells which path ran.
//! `tests/blastn_db_search.rs` has the searches whose HSPs the re-evaluation carries over the end
//! of a range, with `-db` and `-subject`.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The letters of the first record of a FASTA file.
fn letters(name: &str) -> Vec<u8> {
    let text = std::fs::read_to_string(fasta(name)).expect("read the FASTA file");
    text.lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect()
}

/// A query file of `count` pieces of `length` letters of `genome`, `step` apart, each with a
/// substitution every 41 letters, a deletion and an insertion, written under `tag`.
fn queries(genome: &[u8], tag: &str, count: usize, step: usize, length: usize) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("blastn_subject_ranges")
        .join(std::process::id().to_string());
    std::fs::create_dir_all(&dir).expect("work directory");
    let mut text = String::new();
    for index in 0..count {
        let start = 500 + index * step;
        let mut piece = genome[start..start + length].to_ascii_uppercase();
        for at in (20..length).step_by(41) {
            piece[at] = if piece[at] == b'A' { b'C' } else { b'A' };
        }
        piece.drain(length / 3..length / 3 + 4);
        piece.splice(length / 2..length / 2, *b"GATTC");
        text.push_str(&format!(
            ">q{index}\n{}\n",
            String::from_utf8(piece).unwrap()
        ));
    }
    let path = dir.join(format!("{tag}.fna"));
    std::fs::write(&path, text).expect("query file");
    path
}

/// The report of a search, and how often it decoded the record in ranges (once in each query batch
/// with hits) and how many of these it traced again after a fence.
fn search(
    query: &Path,
    subject: &str,
    args: &[&str],
    vars: &[(&str, &str)],
) -> (Vec<u8>, [u64; 2]) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    let output = command
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(fasta(subject))
        .args(["-outfmt", "6 std sseq qseq"])
        .args(args)
        .env("LOSAT_X_BNTBRANGELOG", "1")
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{args:?} {vars:?}: {stderr}");
    let line = stderr
        .lines()
        .find(|line| line.starts_with("[X_BNTBRANGE]"))
        .unwrap_or_else(|| panic!("{args:?} {vars:?}: no [X_BNTBRANGE] line: {stderr}"));
    let numbers: Vec<u64> = line
        .split(|letter: char| !letter.is_ascii_digit())
        .filter_map(|number| number.parse().ok())
        .collect();
    (output.stdout, [numbers[0], numbers[1]])
}

/// Every task, the ungapped search and a record cut by `-subject_loc` (which keeps its letters), at
/// one and four threads: in ranges, and with ranges so close to the HSPs that alignments meet their
/// ends and the record is traced again, the report is that of the whole record.
#[test]
fn a_record_in_ranges_gives_the_report_of_the_whole_record() {
    let genome = letters("AvCLPV.fasta");
    let query = queries(&genome, "every_task", 8, 45_000, 900);
    let searches: [&[&str]; 7] = [
        &["-task", "megablast"],
        &["-task", "blastn"],
        &["-task", "dc-megablast"],
        &["-task", "blastn-short"],
        &["-task", "rmblastn"],
        &["-task", "blastn", "-ungapped"],
        &["-task", "blastn", "-subject_loc", "20000-300000"],
    ];
    let mut again = 0;
    for args in searches {
        for threads in ["1", "4"] {
            let args = [args, &["-num_threads", threads]].concat();
            let run = |vars: &[(&str, &str)]| search(&query, "AvCLPV.fasta", &args, vars);
            let (whole, counts) = run(&[("LOSAT_X_BNTBRANGE", "0"), ("LOSAT_X_BNTBRANGEMIN", "0")]);
            assert_eq!(
                counts,
                [0, 0],
                "{args:?}: the switch at 0 decodes no ranges"
            );
            assert!(
                whole.iter().filter(|&&byte| byte == b'\n').count() >= 6,
                "{args:?}: few rows"
            );
            let (ranged, counts) = run(&[("LOSAT_X_BNTBRANGEMIN", "0")]);
            assert!(counts[0] >= 1 && counts[1] == 0, "{args:?}: {counts:?}");
            assert!(ranged == whole, "{args:?}: the ranges change the report");
            let near = [
                ("LOSAT_X_BNTBRANGEMIN", "0"),
                ("LOSAT_X_BNTBRANGEPAD", "16"),
            ];
            let (near, counts) = run(&near);
            assert!(counts[0] >= 1, "{args:?}: {counts:?}");
            assert!(near == whole, "{args:?}: the fences change the report");
            again += counts[1];
        }
    }
    assert!(again >= 6, "too few searches met a fence: {again}");
}

/// By default a record of 1 Mi bases or more is traced in ranges, and a shorter one whole.
#[test]
fn a_long_record_is_traced_in_ranges_by_default() {
    let genome = letters("EDL933.fna");
    let query = queries(&genome, "default", 6, 700_000, 1_500);
    let args = ["-task", "megablast", "-num_threads", "2"];
    let (ranged, counts) = search(&query, "EDL933.fna", &args, &[]);
    assert!(counts[0] >= 1 && counts[1] == 0, "{counts:?}");
    let (whole, counts) = search(&query, "EDL933.fna", &args, &[("LOSAT_X_BNTBRANGE", "0")]);
    assert_eq!(counts, [0, 0]);
    assert!(ranged == whole);
    let genome = letters("AvCLPV.fasta");
    let query = queries(&genome, "short", 2, 45_000, 900);
    let (_, counts) = search(&query, "AvCLPV.fasta", &args, &[]);
    assert_eq!(counts, [0, 0], "a record below 1 Mi bases is decoded whole");
}
