//! BLASTN hands each subject's HSPs to the hit lists in OID order as it is searched (one
//! thread) or from a window of subjects searched ahead (`LOSAT_X_BNSTREAM`, two or more
//! threads, on by default; `LOSAT_X_BNSTREAM=0` hands them over after
//! all subjects are searched). The hit lists, and so the report, must not depend on any of
//! these: the searches have more subjects than the window of two or four threads holds (64
//! subjects per thread), and a short hit list that drops subjects.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{worker_log_if_unset, TempFile};

mod reach_support;

/// One FASTA file of 300 subjects cut from the NZ_CP006932 genome (2,000 bases each, the
/// first starting at 0, then every 2,100 bases, wrapping), and a query of three of them, in a
/// directory of the test `label` (the tests run at once and each removes its directory).
fn inputs(label: &str) -> (PathBuf, PathBuf) {
    let genome = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/NZ_CP006932.fasta"),
    )
    .expect("read the genome");
    let letters: Vec<u8> = genome
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect();
    let piece = |index: usize| -> String {
        let start = index * 2_100 % (letters.len() - 2_000);
        String::from_utf8(letters[start..start + 2_000].to_vec()).expect("ASCII")
    };
    let dir = std::env::temp_dir().join(format!("losat-bnstream-{label}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("make the directory");
    let subjects = dir.join("subjects.fna");
    let query = dir.join("query.fna");
    let mut text = String::new();
    for index in 0..300 {
        text.push_str(&format!(">s{index}\n{}\n", piece(index)));
    }
    std::fs::write(&subjects, text).expect("write the subjects");
    let mut text = String::new();
    for index in [7, 150, 299] {
        text.push_str(&format!(">q{index}\n{}\n", piece(index)));
    }
    std::fs::write(&query, text).expect("write the query");
    (query, subjects)
}

fn blastn(
    query: &Path,
    subjects: &Path,
    task: &str,
    threads: u32,
    extra: &[&str],
    switches: &[(&str, &str)],
) -> (Vec<u8>, Option<TempFile>) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    let log = worker_log_if_unset(&mut command, "blastn_subject_stream_worker");
    let output = command
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subjects)
        .args(["-task", task, "-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .args(extra)
        .envs(switches.iter().copied())
        .output()
        .expect("run LOSAT");
    assert!(
        output.status.success(),
        "{task} {extra:?} {switches:?} threads {threads}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    (output.stdout, log)
}

#[test]
fn the_report_does_not_depend_on_when_subjects_reach_the_hit_lists() {
    let (query, subjects) = inputs("when");
    // `-task blastn` is left out: on these subjects a debug build stops at the
    // `ungapped.q_start >= q_context_start` assertion of the ungapped stage at one thread on main as
    // well (a release build gives NCBI's bytes); the hit-list path under test is shared by all tasks.
    for task in ["megablast", "dc-megablast"] {
        for extra in [&[][..], &["-max_target_seqs", "5"][..]] {
            let (expected, _log) = blastn(&query, &subjects, task, 1, extra, &[]);
            assert!(!expected.is_empty(), "{task} {extra:?}: no hits");
            for threads in [2, 4] {
                for switches in [&[][..], &[("LOSAT_X_BNSTREAM", "0")][..]] {
                    let (report, _log) = blastn(&query, &subjects, task, threads, extra, switches);
                    assert_eq!(
                        report, expected,
                        "{task} {extra:?} {switches:?} threads {threads}"
                    );
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(query.parent().expect("a directory"));
}

// `LOSAT_X_BNHANDANY` (no owner: one of the threads hands over the subjects that are finished, in
// OID order, and a thread with no subject left leaves unless it holds the hand-over) changes no
// report: the default and `=0` at 1, 2 and 4 threads give one thread's report, with the 300
// subjects and with two of them (subjects 7 and 150: one subject for each of two threads). Its own
// side runs at 2 threads and more when the subjects go to the pool; one thread hands each subject
// over itself (its reference side), and so does a search that `LOSAT_X_BNFEWSUBJ` gives the
// one-subject shape (the subjects one at a time:
// the two subjects of dc-megablast at 4 threads), which the run's own reach of that switch shows.
// The 300 subjects at 2 and 4 threads must go to the pool (that switch's other side), so that a
// fault of `LOSAT_X_BNFEWSUBJ` that searched them one at a time fails here instead of leaving the
// switch's own side untested.
#[test]
fn the_report_does_not_depend_on_which_thread_hands_subjects_over() {
    let (query, subjects) = inputs("which");
    let text = std::fs::read_to_string(&subjects).expect("read the subjects");
    let two = subjects.with_file_name("two.fna");
    let mut lines = text.lines();
    let mut kept = String::new();
    while let (Some(name), Some(letters)) = (lines.next(), lines.next()) {
        if name == ">s7" || name == ">s150" {
            kept.push_str(&format!("{name}\n{letters}\n"));
        }
    }
    std::fs::write(&two, kept).expect("write two subjects");
    for (subjects, many) in [(&subjects, true), (&two, false)] {
        for task in ["megablast", "dc-megablast"] {
            let what = format!("{} {task}", subjects.display());
            let (expected, _log) = blastn(&query, subjects, task, 1, &[], &[]);
            assert!(!expected.is_empty(), "{what}: no hits");
            for threads in [1, 2, 4] {
                let off = [("LOSAT_X_BNHANDANY", "0")];
                let (report, _log) = blastn(&query, subjects, task, threads, &[], &off);
                assert_eq!(report, expected, "{what} =0 threads {threads}");
                let reach = reach_support::Reach::new("bnhandany-subject");
                let (report, _log) = blastn(&query, subjects, task, threads, &[], &[reach.var()]);
                assert_eq!(report, expected, "{what} threads {threads}");
                let one_at_a_time = reach.sides("LOSAT_X_BNFEWSUBJ").0;
                if many && threads > 1 {
                    assert!(
                        !one_at_a_time,
                        "{what} threads {threads}: the 300 subjects searched one at a time"
                    );
                }
                let sides = if threads == 1 || one_at_a_time {
                    (false, true)
                } else {
                    (true, false)
                };
                assert_eq!(
                    reach.sides("LOSAT_X_BNHANDANY"),
                    sides,
                    "{what} threads {threads} (subjects one at a time: {one_at_a_time})"
                );
            }
        }
    }
    let _ = std::fs::remove_dir_all(query.parent().expect("a directory"));
}
