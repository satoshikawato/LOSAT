//! The copy stages of the scan on presence bytes that hold their pointers through the block
//! (`LOSAT_X_COPYHOLD`, `src/algorithm/tblastx/x_scan_byte_vector.rs` `copy_block_hold`) and that
//! copy in two steps (`LOSAT_X_COPYTWO`, `copy_two`) on whole searches of tblastn, tblastx and
//! blastx.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
//! The switches are in the strict set (on unless they are `0`) and act in the vector forms of the
//! scan, on x86-64 CPUs with AVX2 and POPCNT, on little-endian aarch64 and on wasm32 (tblastn's
//! units, blastx's direct seed loop, tblastx's compacted group tables, those of short queries, and
//! but for aarch64 its group tables of the full backbone). Their copies give the pairs, the return
//! value and `s_range` of `=0` on every call (the lib tests
//! `the_copy_stage_equals_ncbis_statements_at_every_exit` and
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects`), so the property under test is that the
//! report and the messages do not depend on it: tblastn, tblastx (a long query with the standard
//! code and gencode 4, and a short one; also without the scan on presence bytes,
//! `LOSAT_X_TBXSCANBYTE=0`) and blastx (a short query, which the direct loop scans by default, and
//! a long one with `LOSAT_X_BXDIAG=0`, which makes the direct loop scan every subject), at 1 and 2
//! threads. Where the CPU has the vector forms, the blastx runs, tblastx's run of the short query
//! (whose table must be compacted, `LOSAT_X_TBXSCANBF`'s side) and on x86-64 those of the long one
//! must have scanned on presence bytes (`LOSAT_X_REACH`), so the two-step copy ran (on aarch64
//! tblastx's runs of the long query must not); tblastn takes the scan on presence bytes for every
//! table there (`tests/tblastn_scan_byte.rs` `the_two_step_copy_changes_no_report` counts its
//! calls). On other CPUs every arm runs the copy before. That reports equal NCBI's is the business
//! of the programs' fixtures. A build without the `parallel` feature runs the one-thread cases
//! only.
//!
//! The proteins are the first 30 of AP027131 (tblastn's queries) and its first 150 (blastx's
//! subjects); the nucleotide sequences are the first 60,000 bases of AP027133 (tblastn's
//! subject), bases 10,000-30,000 of AP027131 and 20,000-60,000 of AP027133 (tblastx), and bases
//! 4,000-4,300 (also tblastx's short query) and the first 30,000 of AP027131 (blastx's queries).

use std::path::PathBuf;

use crate::support::{argument, fasta, first_records, losat, records, scratch, write_fasta};
use crate::support::{LosatCommand, Reach, Run, TempPath};

/// The copy on counts, and the copy on held pointers that tests every cell.
const OFF: [(&str, &str); 2] = [("LOSAT_X_COPYHOLD", "0"), ("LOSAT_X_COPYTWO", "0")];

/// tblastx's scans before the one on presence bytes.
const TBLASTX_OFF: (&str, &str) = ("LOSAT_X_TBXSCANBYTE", "0");

/// Writes the letters `from..to` of a one-record FASTA file into `path`, as a record of 60 letters
/// per line.
fn piece(path: PathBuf, name: &str, from: usize, to: usize) -> PathBuf {
    let (title, letters) = records(&fasta(name)).swap_remove(0);
    assert!(letters.len() >= to, "{name} is shorter than {to}");
    write_fasta(
        path,
        &[(format!("{title} {from}-{to}"), &letters[from..to])],
        60,
    )
}

/// The inputs of the searches.
struct Inputs {
    _dir: TempPath,
    /// tblastn's queries and blastx's subjects.
    queries: PathBuf,
    subjects: PathBuf,
    /// tblastn's subject.
    subject_genome: PathBuf,
    /// tblastx's query and subject.
    tblastx_query: PathBuf,
    tblastx_subject: PathBuf,
    /// blastx's queries.
    short: PathBuf,
    long: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("losat_scan_byte_copy_hold");
        let write = |name: &str, text: String| {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            path
        };
        Inputs {
            queries: write("queries.faa", first_records(&fasta("AP027131.faa"), 30)),
            subjects: write("subjects.faa", first_records(&fasta("AP027131.faa"), 150)),
            subject_genome: piece(dir.join("subject_genome.fna"), "AP027133.fasta", 0, 60_000),
            tblastx_query: piece(
                dir.join("tblastx_query.fna"),
                "AP027131.fasta",
                10_000,
                30_000,
            ),
            tblastx_subject: piece(
                dir.join("tblastx_subject.fna"),
                "AP027133.fasta",
                20_000,
                60_000,
            ),
            short: piece(dir.join("short.fna"), "AP027131.fasta", 4_000, 4_300),
            long: piece(dir.join("long.fna"), "AP027131.fasta", 0, 30_000),
            _dir: dir,
        }
    }
}

/// `program` with `args` and `env`, `LOSAT_X_REACH` set to a directory of its own.
fn run(program: &str, args: &[&str], env: &[(&str, &str)]) -> (Run, Reach) {
    let reach = Reach::new("scan_byte_copy_hold");
    let run = losat()
        .arg(program)
        .args(args)
        .vars(env)
        .vars(&[reach.var()])
        .run();
    (run, reach)
}

/// Whether the CPU has the vector forms of the scan: AVX2 and POPCNT on x86-64, NEON (always there)
/// on little-endian aarch64 (the crate's `vector_detected`).
fn vector_forms() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        cfg!(all(target_arch = "aarch64", target_endian = "little"))
    }
}

/// Default and each `=0` give the same report and messages for tblastn, tblastx and blastx, at 1
/// and 2 threads.
#[test]
fn reports_do_not_depend_on_the_held_copy() {
    let inputs = Inputs::new();
    let (queries, subjects) = (argument(&inputs.queries), argument(&inputs.subjects));
    let subject_genome = argument(&inputs.subject_genome);
    let (tblastx_query, tblastx_subject) = (
        argument(&inputs.tblastx_query),
        argument(&inputs.tblastx_subject),
    );
    let (short, long) = (argument(&inputs.short), argument(&inputs.long));
    // (program, arguments, variables of both arms, the switch whose new side shows the scan on
    // presence bytes ran: none for tblastn, whose switch records no side).
    let cases: Vec<(&str, Vec<&str>, Vec<(&str, &str)>, Option<&str>)> = vec![
        (
            "tblastn",
            vec!["-query", &queries, "-subject", &subject_genome],
            vec![],
            None,
        ),
        (
            "tblastx",
            vec!["-query", &tblastx_query, "-subject", &tblastx_subject],
            vec![],
            Some("LOSAT_X_TBXSCANBYTE"),
        ),
        (
            "tblastx",
            vec![
                "-query",
                &tblastx_query,
                "-subject",
                &tblastx_subject,
                "-query_gencode",
                "4",
                "-db_gencode",
                "4",
            ],
            vec![],
            Some("LOSAT_X_TBXSCANBYTE"),
        ),
        (
            "tblastx",
            vec!["-query", &short, "-subject", &tblastx_subject],
            vec![],
            Some("LOSAT_X_TBXSCANBYTE"),
        ),
        (
            "blastx",
            vec!["-query", &short, "-subject", &subjects],
            vec![],
            Some("LOSAT_X_BXSCANBYTE"),
        ),
        (
            "blastx",
            vec!["-query", &long, "-subject", &subjects],
            vec![("LOSAT_X_BXDIAG", "0")],
            Some("LOSAT_X_BXSCANBYTE"),
        ),
    ];
    for (program, case_args, env, switch) in &cases {
        for threads in ["1", "2"] {
            // A build without the `parallel` feature refuses two threads.
            if threads == "2" && !cfg!(feature = "parallel") {
                continue;
            }
            let case = format!("{program} {} {env:?} n{threads}", case_args.join(" "));
            let mut args = case_args.clone();
            args.extend(["-outfmt", "6", "-evalue", "10", "-num_threads", threads]);
            let (on, on_reach) = run(program, &args, env);
            assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            if let Some(switch) = switch.filter(|_| vector_forms()) {
                // tblastx's tables of the full backbone keep NCBI's loop on aarch64.
                let long = *program == "tblastx" && case_args.contains(&&*tblastx_query);
                let taken = !long || cfg!(target_arch = "x86_64");
                let (compacted, _) = on_reach.sides("LOSAT_X_TBXSCANBF");
                assert_eq!(
                    compacted,
                    *program == "tblastx" && !long,
                    "{case}: a compacted table"
                );
                let (reached, _) = on_reach.sides(switch);
                assert_eq!(reached, taken, "{case}: the scan on presence bytes ran");
            }
            let before = (*program == "tblastx").then_some(TBLASTX_OFF);
            for off in OFF.into_iter().chain(before) {
                let mut env_off = env.clone();
                env_off.push(off);
                let case = format!("{case} {}=0", off.0);
                let (off, _) = run(program, &args, &env_off);
                assert_eq!(off.code, Some(0), "{case}: {}", off.stderr);
                assert!(off.stdout == on.stdout, "{case}: report differs");
                assert_eq!(off.stderr, on.stderr, "{case}: messages");
            }
        }
    }
}
