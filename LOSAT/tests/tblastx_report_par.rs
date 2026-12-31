//! TBLASTX's report stage on the search's pool (`LOSAT_X_TBXRPTPAR`,
//! `src/algorithm/tblastx/x_rpt_par.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless `LOSAT_X_TBXRPTPAR` is
//! `0`. With it on and two or more threads, the displayed
//! identities, the outfmt 0 rows and the tabular rows of the final list are computed by the pool's
//! threads (the Seq-align engine counts of outfmt 8 and 12 too). The reach rows (`LOSAT_X_REACH`,
//! `tests/reach_support`) show that the pooled stage ran.
//!
//! The property under test is that the reports, the messages and the exit status do not depend on
//! the switch or on the thread count: the searches are compared with the same LOSAT search with the
//! switch off at one thread. The first query below has more than 2,048 rows (AP027131 x AP027133,
//! 120 kb each, genetic code 4 for both, which a local subject honors: the approved deviation of
//! `docs/release/tblastx_v0.1.0_certification.md`), so the identities, the outfmt 0 rows and the
//! tabular rows are cut into several chunks on the pool.

use std::path::PathBuf;

use crate::support::{
    fasta, letters, losat, scratch, write_fasta, LosatCommand, Reach, Run, TempPath,
};

const OFF: (&str, &str) = ("LOSAT_X_TBXRPTPAR", "0");
const THREADS: [u32; 5] = [1, 2, 4, 8, 16];

/// The query and the subject files of one test, removed when the value is dropped. The reports
/// (outfmt 0 and 7) name the files, so the runs of one test, which are compared, all use these.
/// The queries are two from AP027131 (the second with a title of several words) and a record
/// without letters between them, which has a warning before its report; the subject is from
/// AP027133 (a title of several words).
struct Files {
    queries: PathBuf,
    subjects: PathBuf,
    _dir: TempPath,
}

impl Files {
    fn new() -> Files {
        let dir = scratch("losat-tbxrptpar");
        let a = letters(&fasta("AP027131.fasta"));
        let queries = write_fasta(
            dir.join("queries.fa"),
            &[
                ("a", &a[..120_000]),
                ("empty record", ""),
                ("a second part", &a[400_000..430_000]),
            ],
            70,
        );
        let b = letters(&fasta("AP027133.fasta"));
        let subjects = write_fasta(
            dir.join("subjects.fa"),
            &[("b first part", &b[..120_000])],
            70,
        );
        Files {
            queries,
            subjects,
            _dir: dir,
        }
    }
}

/// One search with the given variables as its only variables that choose a code path.
fn tblastx(files: &Files, threads: u32, outfmt: &str, switches: &[(&str, &str)]) -> Run {
    losat()
        .vars(switches)
        .arg("tblastx")
        .query(&files.queries)
        .subject(&files.subjects)
        .args(["-query_gencode", "4", "-db_gencode", "4"])
        .args(["-outfmt", outfmt])
        .threads(threads)
        .run()
}

fn check_format(outfmt: &str) {
    let files = Files::new();
    let off = tblastx(&files, 1, outfmt, &[OFF]);
    assert_eq!(off.code, Some(0), "{}", off.stderr);
    assert!(!off.stdout.is_empty(), "the pairs have hits");
    // LOSAT writes no warning with outfmt 8.
    assert!(
        outfmt == "8" || off.stderr.contains("empty record"),
        "the empty record has a warning: {}",
        off.stderr
    );
    if matches!(outfmt, "6" | "7") {
        // The first query's rows are formatted in windows of chunks (more than 1,024 rows).
        let rows = String::from_utf8_lossy(&off.stdout)
            .lines()
            .filter(|line| line.starts_with("a\t"))
            .count();
        assert!(
            rows > 2_048,
            "outfmt {outfmt}: {rows} rows of the first query"
        );
    }
    for threads in THREADS {
        let reach = Reach::new("rptpar");
        let on = tblastx(&files, threads, outfmt, &[reach.var()]);
        assert_eq!(on.code, Some(0), "threads {threads}: {}", on.stderr);
        assert_eq!(on.stdout, off.stdout, "outfmt {outfmt}, threads {threads}");
        assert_eq!(on.stderr, off.stderr, "outfmt {outfmt}, threads {threads}");
        // The pooled stage runs with two threads or more, not with one.
        let sides = reach.sides("LOSAT_X_TBXRPTPAR");
        assert_eq!(
            sides.0,
            threads > 1,
            "outfmt {outfmt}, threads {threads}: sides {sides:?}"
        );
    }
}

#[test]
fn the_tabular_report_does_not_depend_on_the_switch_at_any_thread_count() {
    check_format("6");
}

#[test]
fn the_commented_tabular_report_does_not_depend_on_the_switch() {
    check_format("7");
}

#[test]
fn the_pairwise_report_does_not_depend_on_the_switch() {
    check_format("0");
}

#[test]
fn the_seq_align_report_does_not_depend_on_the_switch() {
    check_format("8");
}
