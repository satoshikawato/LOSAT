//! BLASTX's `-db` search with the database read in blocks where it is searched
//! (`blastx/x_db_stream.rs`; graduated 2026-10-27, the switch was `LOSAT_X_BXDBSTREAM`) on a whole
//! run of the binary.
//!
//! The properties under test are LOSAT's own: the reports of one thread and of four threads are
//! the same for the gapped search with and without composition-based statistics and for the
//! ungapped search, with every scheduling of the passes over the database, on a database of
//! several volumes (so that each pass reads several blocks); and a database that cannot be read
//! fails the same batch with the same error. That a block holds the bytes and lengths of the
//! files is the unit test of `x_db_stream.rs`.

use std::path::{Path, PathBuf};

use crate::support::{fasta, letters, losat, makeblastdb, scratch, write_fasta, LosatCommand, Run};

/// One search of `query` on `db` with `args` at `threads` threads.
fn blastx(query: &Path, db: &str, args: &[&str], threads: u32, env: &[(&str, &str)]) -> Run {
    losat()
        .vars(env)
        .arg("blastx")
        .query(query)
        .args(["-db", db])
        .args(args)
        .threads(threads)
        .run()
}

/// The first `bases` bases of the MelaMJNV genome as one query.
fn genome_slice(dir: &Path, bases: usize) -> PathBuf {
    let genome = letters(&fasta("MelaMJNV.fasta"));
    let record = ("slice MelaMJNV slice", &genome[..bases]);
    write_fasta(dir.join("slice.fna"), &[record], bases)
}

/// `count` pieces of `bases` bases of the MelaMJNV genome, one query each.
fn genome_pieces(dir: &Path, count: usize, bases: usize) -> PathBuf {
    let genome = letters(&fasta("MelaMJNV.fasta"));
    let records: Vec<(String, &str)> = (0..count)
        .map(|i| {
            let piece = &genome[i * bases..(i + 1) * bases];
            (format!("piece{i} MelaMJNV piece"), piece)
        })
        .collect();
    write_fasta(dir.join("pieces.fna"), &records, bases)
}

/// The scheduling switches whose paths read the database differently at more than one thread:
/// the default (the subject flow, the query chunks side by side, the query batches side by side),
/// the waves of the pool (`LOSAT_X_BXSUBJFLOW=0`), and the waves with the query batches as waves
/// and the index held (`LOSAT_X_BXSUBJFLOW=0 LOSAT_X_BXFLOW=0 LOSAT_X_DBIDXREAD=0`).
const SCHEDULES: [&[(&str, &str)]; 3] = [
    &[],
    &[("LOSAT_X_BXSUBJFLOW", "0")],
    &[
        ("LOSAT_X_BXSUBJFLOW", "0"),
        ("LOSAT_X_BXFLOW", "0"),
        ("LOSAT_X_DBIDXREAD", "0"),
    ],
];

#[test]
fn the_blocks_give_the_same_reports_at_every_thread_count_and_schedule() {
    let dir = scratch("blastx-db-stream-reports");
    // A 30,000-base slice (one query batch of three query chunks) and 30 queries of 1,000 bases
    // (three query batches) against the PemoMJNVA proteins in volumes of at most 20,000 bytes.
    let slice = genome_slice(&dir, 30_000);
    let pieces = genome_pieces(&dir, 30, 1_000);
    let db = makeblastdb(
        &fasta("PemoMJNVA.faa"),
        "prot",
        &dir.join("pemo"),
        &["-max_file_sz", "20000"],
    );
    let volumes = std::fs::read_dir(&dir)
        .unwrap()
        .filter(|entry| {
            let name = entry.as_ref().unwrap().file_name();
            let name = name.to_string_lossy();
            name.starts_with("pemo.") && name.ends_with(".psq")
        })
        .count();
    assert!(volumes > 2, "{volumes} volumes");
    let cases: [(&Path, &[&str]); 5] = [
        (&slice, &["-outfmt", "6"]),
        (&slice, &["-outfmt", "0"]),
        (&slice, &["-outfmt", "6", "-comp_based_stats", "0"]),
        (
            &slice,
            &["-outfmt", "6", "-ungapped", "-comp_based_stats", "0"],
        ),
        (&pieces, &["-outfmt", "6"]),
    ];
    for (query, args) in cases {
        let one = blastx(query, &db, args, 1, &[]);
        assert_eq!((one.code, one.stderr.as_str()), (Some(0), ""), "{args:?}");
        let expected = one.stdout;
        assert!(
            expected.iter().filter(|&&b| b == b'\n').count() > 10,
            "{args:?}"
        );
        for schedule in SCHEDULES {
            let run = blastx(query, &db, args, 4, schedule);
            assert_eq!(
                (run.code, run.stderr.as_str()),
                (Some(0), ""),
                "{args:?} {schedule:?}"
            );
            assert!(
                run.stdout == expected,
                "{query:?} {args:?} at 4 threads with {schedule:?}: the report differs from one thread's"
            );
        }
    }
}

// local_blast.cpp:177-224 (`CheckInternalData`): NCBI does not search a query batch without a
// valid context, so the sequence file is read by the first batch with one (as
// `blastx_db_search.rs` `the_sequence_file_is_read_by_the_first_batch_with_a_valid_context`).
#[test]
fn an_unreadable_database_fails_the_same_batch_with_the_same_error() {
    let dir = scratch("blastx-db-stream-unreadable");
    let db = makeblastdb(
        &fasta("PemoMJNVA.faa"),
        "prot",
        &dir.join("pemo"),
        &["-max_file_sz", "20000"],
    );
    // The last volume's sequence file cut short: the index names bytes the file does not hold.
    let last = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.to_string_lossy().ends_with(".psq"))
        .max()
        .unwrap();
    let bytes = std::fs::read(&last).unwrap();
    std::fs::write(&last, &bytes[..bytes.len() / 2]).unwrap();
    let all_n = format!(">nn all N\n{}\n", "N".repeat(10_005));
    let mut both = all_n.into_bytes();
    let slice = genome_slice(&dir, 3_000);
    both.extend_from_slice(&std::fs::read(&slice).unwrap());
    let query = dir.join("nn.fna");
    std::fs::write(&query, both).unwrap();
    let one = blastx(&query, &db, &[], 1, &[]);
    assert_ne!(one.code, Some(0), "{}", one.stderr);
    assert!(one.text().matches("Query= ").count() == 1, "{}", one.text());
    assert!(
        one.stderr.contains("passes the end of the file"),
        "{}",
        one.stderr
    );
    assert!(blastx(&query, &db, &[], 4, &[]) == one, "4 threads");
}
