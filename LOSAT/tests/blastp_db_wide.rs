//! BLASTP's `-db` window of `LOSAT_X_BPDBWIDE`
//! (`src/algorithm/blastp/blast_engine/database/x_db_window.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. It acts where a
//! `-db` search runs its preliminary stage on the pool (more than one thread): the window of the
//! blocks is wider, and narrows while many bytes of results wait for the merge. The width decides
//! only when a block is taken, so these tests compare the reports with the switch on and off with
//! the report at one thread, for a database of more blocks than the narrow window holds, and read
//! the sides of the decision (`LOSAT_X_REACH`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413,1553-1554

use std::path::{Path, PathBuf};

use crate::support::{
    fasta, first_records, losat, makeblastdb, scratch, LosatCommand, Reach, Run, TempPath,
};

const WIDE_OFF: (&str, &str) = ("LOSAT_X_BPDBWIDE", "0");

/// A protein database of `copies` numbered copies of the fixture's proteome (`MejoMJNV.faa`, about
/// 90 KB of sequence), with 40 copies about 3.6 MB: about 38 blocks of 96 KiB, more than the 8 blocks
/// per thread of the narrow window at 2 and 4 threads, and the query file `query.faa` beside it, the first 10 records
/// of the fixture's other proteome. Returns the directory of the files and the database name.
fn database(label: &str, copies: usize) -> (TempPath, PathBuf) {
    let dir = scratch(&format!("losat-bpdbwide-{label}"));
    let query = first_records(&fasta("MeenMJNV.faa"), 10);
    std::fs::write(dir.join("query.faa"), query).unwrap();
    let text = std::fs::read_to_string(fasta("MejoMJNV.faa")).unwrap();
    let mut records = String::with_capacity(copies * text.len());
    for copy in 0..copies {
        let mut record = 0;
        for line in text.lines() {
            if line.starts_with('>') {
                records.push_str(&format!(">c{copy}_{record}\n"));
                record += 1;
            } else {
                records.push_str(line);
                records.push('\n');
            }
        }
    }
    let copies = dir.join("copies.faa");
    std::fs::write(&copies, records).unwrap();
    let name = dir.join("copies");
    makeblastdb(&copies, "prot", &name, &[]);
    (dir, name)
}

/// One blastp run of the query file beside `db` against it, with `vars` as its only variables
/// that choose a code path.
fn blastp(task: &str, db: &Path, threads: u32, vars: &[(&str, &str)]) -> Run {
    losat()
        .arg("blastp")
        .args(["-task", task])
        .query(db.with_file_name("query.faa"))
        .db(db)
        .args(["-evalue", "0.001", "-outfmt", "6"])
        .threads(threads)
        .vars(vars)
        .ok()
}

#[test]
fn reports_with_the_wide_window_are_the_reports_with_the_narrow_one() {
    let (_dir, db) = database("reports", 40);
    for (task, thread_counts) in [("blastp", &[4u32][..]), ("blastp-fast", &[2, 4][..])] {
        let one_thread = blastp(task, &db, 1, &[]);
        assert!(
            !one_thread.stdout.is_empty(),
            "{task}: the search found nothing"
        );
        for &threads in thread_counts {
            let what = format!("{task} threads {threads}");
            let off = blastp(task, &db, threads, &[WIDE_OFF]);
            assert!(off.stdout == one_thread.stdout, "{what}: off differs");
            let reach = Reach::new("bpdbwide");
            let on = blastp(task, &db, threads, &[reach.var()]);
            assert!(on.stdout == one_thread.stdout, "{what}: on differs");
            assert_eq!(on.stderr, off.stderr, "{what}: standard error differs");
            assert_eq!(reach.sides("LOSAT_X_BPDBWIDE"), (true, false), "{what}");
        }
    }
}

// At one thread the blocks are searched one after another, and a database of fewer blocks than the
// narrow window holds behaves as without the switch: the switch's decision takes its reference
// side only.
#[test]
fn the_window_does_not_act_at_one_thread_or_on_few_blocks() {
    let (_dir, db) = database("one", 1);
    for threads in [1u32, 2] {
        let reach = Reach::new("bpdbwide-one");
        let run = blastp("blastp-fast", &db, threads, &[reach.var()]);
        assert_eq!(
            reach.sides("LOSAT_X_BPDBWIDE"),
            (false, true),
            "threads {threads}: {}",
            run.stderr
        );
    }
}
