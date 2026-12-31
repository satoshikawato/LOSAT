//! The SEG of a TBLASTX query batch's frames on the search pool (`LOSAT_X_TBXQFRAMES`, in the
//! strict set: on unless `=0`; `src/algorithm/tblastx/x_query_frames.rs`) on whole runs of the
//! binary.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1280-1281
//! The switch chooses between two LOSAT code paths with the same result: the frames masked one
//! after the other, or one task per frame on the search pool. So the property under test is that
//! the report does not depend on it: for several queries with low-complexity runs (pieces of
//! MelaMJNV, a query of four letters, whose four frames hold one residue each, and one of two
//! letters, which has no frame) at 1, 4, 8 and 16 threads, the searches with the switch off and by
//! default give the same bytes; with several query batches (`BATCH_SIZE`) too; and `-seg no` is not
//! acted on. That the frames are masked on the pool's threads is checked by the unit test
//! `frames_are_masked_on_the_pool_threads`; here the reach rows (`LOSAT_X_REACH`,
//! `tests/reach_support`) show that the pool path ran at 4, 8 and 16 threads and not at 1. That
//! those bytes equal NCBI's is the business of the TBLASTX fixtures.

use std::path::PathBuf;

use crate::support::{fasta, letters, losat, scratch, write_fasta, LosatCommand, Reach, TempPath};

const OFF: (&str, &str) = ("LOSAT_X_TBXQFRAMES", "0");

/// The query and subject files in a `scratch` directory. Queries: 8 pieces of the first 60,000
/// letters of MelaMJNV, of 1,200 to 3,300 letters, every second with a run of codons that SEG
/// masks in some frames (`CAG`, `GCA`, `AAAAAG`, `CCTCCA` repeats), then a query of four letters
/// and one of two letters. Subject: those 60,000 letters.
struct Inputs {
    queries: PathBuf,
    subject: PathBuf,
    _dir: TempPath,
}

impl Inputs {
    fn new() -> Self {
        let genome = letters(&fasta("MelaMJNV.fasta")).into_bytes();
        let genome = &genome[..60_000];
        let mut records: Vec<(String, Vec<u8>)> = Vec::new();
        let mut put = |title: String, seq: &[u8]| records.push((title, seq.to_vec()));
        for i in 0..8usize {
            let start = i * 7_100 + 211 * i;
            let len = 1_200 + (i * 977) % 2_100;
            let mut seq = genome[start..start + len].to_vec();
            if i % 2 == 0 {
                let unit: &[u8] = [b"CAG".as_slice(), b"GCA", b"AAAAAG", b"CCTCCA"][(i / 2) % 4];
                let run: Vec<u8> = unit.iter().copied().cycle().take(150).collect();
                let at = len / 3;
                seq.splice(at..at, run);
            }
            put(format!("piece{i}"), &seq);
        }
        put("four".into(), b"ACGT");
        put("two".into(), b"AC");
        let dir = scratch("losat_tbxqframes");
        let queries = write_fasta(dir.join("queries.fa"), &records, 60);
        let subject = write_fasta(dir.join("subject.fa"), &[("subject", genome)], 60);
        Inputs {
            queries,
            subject,
            _dir: dir,
        }
    }
}

/// One search, `-outfmt 6` on standard output, with `vars` as its only variables that choose a
/// code path or the batches. Returns the report and the standard error.
fn tblastx(
    inputs: &Inputs,
    extra: &[&str],
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("tblastx")
        .query(&inputs.queries)
        .subject(&inputs.subject)
        .args(extra)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(vars)
        .ok();
    (run.stdout, run.stderr)
}

/// `env` and `more` as one list of variables for `tblastx`.
fn with<'a>(
    env: &[(&'static str, &'static str)],
    more: &[(&'a str, &'a str)],
) -> Vec<(&'a str, &'a str)> {
    let mut vars: Vec<(&'a str, &'a str)> = env.to_vec();
    vars.extend_from_slice(more);
    vars
}

/// The search with the switch off at one thread, then off and by default at 1, 4, 8 and 16
/// threads, all with the same bytes and no standard error. The default runs write the reach rows:
/// the frames are masked on the pool above one thread and not at 1.
fn check(env: &[(&'static str, &'static str)], extra: &[&str]) {
    let inputs = Inputs::new();
    let (expected, stderr) = tblastx(&inputs, extra, 1, &with(env, &[OFF]));
    assert!(!expected.is_empty(), "{env:?} {extra:?}: no hits");
    assert_eq!(stderr, "", "{env:?} {extra:?}");
    for threads in [1, 4, 8, 16] {
        let (report, stderr) = tblastx(&inputs, extra, threads, &with(env, &[OFF]));
        assert!(
            report == expected,
            "{env:?} {extra:?} {OFF:?} threads {threads}: the report differs"
        );
        assert_eq!(stderr, "", "{env:?} {extra:?} {OFF:?} threads {threads}");
        let reach = Reach::new("qframes");
        let (report, stderr) = tblastx(&inputs, extra, threads, &with(env, &[reach.var()]));
        assert!(
            report == expected,
            "{env:?} {extra:?} threads {threads}: the report differs"
        );
        assert_eq!(stderr, "", "{env:?} {extra:?} threads {threads}");
        let sides = reach.sides("LOSAT_X_TBXQFRAMES");
        assert_eq!(
            sides.0,
            threads > 1,
            "{env:?} {extra:?} threads {threads}: sides {sides:?}"
        );
    }
}

// The default query batches (TBLASTX's 10,002 letters: two batches of the queries' 20 kb): the
// 10 queries' frames (8 x 6 for the pieces, 4 of one residue for the four letters, none for the
// two) are masked on the pool, some of them with intervals.
#[test]
fn query_frames_masked_on_the_pool() {
    check(&[], &[]);
}

// More query batches (`BATCH_SIZE` of 5,000 letters): each batch's frames are masked on the
// pool.
#[test]
fn query_frames_of_several_batches() {
    check(&[("BATCH_SIZE", "5000")], &[]);
}

// Other SEG parameters (`-seg 10 1.8 2.1`): other intervals, the same report with and without
// the switch.
#[test]
fn other_seg_parameters() {
    check(&[], &["-seg", "10 1.8 2.1"]);
}

// `-seg no` masks nothing: the pool path does not act, and the report is the same.
#[test]
fn seg_no_is_not_acted_on() {
    let inputs = Inputs::new();
    let extra = ["-seg", "no"];
    let (expected, _) = tblastx(&inputs, &extra, 1, &[OFF]);
    assert!(!expected.is_empty());
    for threads in [1, 4, 8, 16] {
        let reach = Reach::new("qframes_seg_no");
        let (report, _) = tblastx(&inputs, &extra, threads, &[reach.var()]);
        assert!(report == expected, "threads {threads}: default differs");
        let sides = reach.sides("LOSAT_X_TBXQFRAMES");
        assert!(!sides.0, "threads {threads}: sides {sides:?}");
    }
}
