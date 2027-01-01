//! The scan on presence bytes in BLASTX's direct seed loop (`LOSAT_X_BXSCANBYTE`, in the strict
//! set; `src/algorithm/blastx/x_seed_scan.rs` module header, tblastn's
//! `src/algorithm/tblastx/x_scan_byte.rs` for the scan) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
//! The switch's scan returns NCBI's offset pairs and scan range on every call (the unit test
//! `x_scan_byte_gives_ncbi_scan_calls_on_blastx_tables` compares the calls of both forms on
//! blastx's tables), so a search with it gives the report of the scans before it
//! (`LOSAT_X_BXSCANBYTE=0`). That reports equal NCBI's is the business of the BLASTX fixtures.
//! The switch is on by default: the vector forms where the CPU has them (AVX2 and POPCNT, NEON,
//! simd128), the plain loops for sparse tables (at most three tenths of the backbone cells with
//! hits) on every other CPU; `=2` takes the plain loops for every table and `=3` for sparse ones, on
//! any CPU. It acts in the direct loop only, which scans the subjects of batches with few hits per
//! used cell (a short query) where a fused loop runs (x86-64 with AVX2 and POPCNT,
//! `LOSAT_X_BXCROSS`; wasm32 and x86-64 with SSSE3, SSE4.1 and POPCNT, `LOSAT_X_BXCROSS128`), and
//! elsewhere every batch (also with `LOSAT_X_BXCROSS=0`);
//! `LOSAT_X_BXDIAG=0` makes it scan every subject here. `LOSAT_X_REACH` shows the side each run
//! took (the scan on presence bytes, or the scan before for a table that is not sparse under
//! `=3`).
//!
//! The queries are a 300-nt piece of AP027131 (a sparse table) and 6 pieces of 1,500 to 3,900
//! letters (two query batches, of 12,290 and 3,895 letters, whose tables are not sparse); the
//! subjects are the first 150 proteins of AP027131, so there are extensions and HSPs.

use std::path::{Path, PathBuf};

use crate::support::{
    argument, fasta, losat, makeblastdb, records, scratch, write_fasta, LosatCommand, Reach,
    Record, Run, TempPath,
};

const SWITCH: &str = "LOSAT_X_BXSCANBYTE";
const OFF: (&str, &str) = (SWITCH, "0");
const PLAIN: (&str, &str) = (SWITCH, "2");
const SPARSE: (&str, &str) = (SWITCH, "3");
/// The direct loop on every subject (`LOSAT_X_BXDIAG`'s fused loop off).
const DIRECT: (&str, &str) = ("LOSAT_X_BXDIAG", "0");

/// The inputs of the searches, removed when dropped.
struct Inputs {
    _dir: TempPath,
    /// The 300-nt query (a sparse table).
    short: PathBuf,
    /// The six pieces (two batches, neither table sparse).
    long: PathBuf,
    subject: String,
    db: String,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("blastx-scan-byte");
        let genome = &records(&fasta("AP027131.fasta"))[0].1;
        let pieces: Vec<Record> = (0..6)
            .map(|index| {
                let start = index * 80_000;
                let length = 1_500 + (index * 479) % 2_400;
                (
                    format!("q{index} piece {start}"),
                    genome[start..start + length].to_vec(),
                )
            })
            .collect();
        let read = [("r300 piece 4000", &genome[4_000..4_300])];
        let proteins = &records(&fasta("AP027131.faa"))[..150];
        let short = write_fasta(dir.join("short.fna"), &read, 70);
        let long = write_fasta(dir.join("long.fna"), &pieces, 70);
        let subject = write_fasta(dir.join("subject.faa"), proteins, 70);
        let db = makeblastdb(&subject, "prot", &dir.join("db"), &[]);
        Inputs {
            short,
            long,
            subject: argument(&subject),
            db,
            _dir: dir,
        }
    }
}

/// One `blastx` run, which must succeed, with `env` and `LOSAT_X_REACH` set to a directory of its own: the run and the
/// sides of the switch that it recorded, (new, ref).
fn blastx(args: &[&str], env: &[(&str, &str)]) -> (Run, (bool, bool)) {
    let reach = Reach::new("blastx-scan-byte");
    let run = losat()
        .arg("blastx")
        .args(args)
        .vars(env)
        .vars(&[reach.var()])
        .ok();
    let sides = reach.sides(SWITCH);
    (run, sides)
}

/// The arguments of one search of `query`: `-subject` or `-db`, outfmt, threads.
fn search(inputs: &Inputs, query: &Path, db: bool, outfmt: &str, threads: &str) -> Vec<String> {
    let target = if db {
        ["-db", inputs.db.as_str()]
    } else {
        ["-subject", inputs.subject.as_str()]
    };
    [
        "-query",
        query.to_str().unwrap(),
        target[0],
        target[1],
        "-outfmt",
        outfmt,
        "-num_threads",
        threads,
    ]
    .map(String::from)
    .to_vec()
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

/// The sides the default records for a run whose direct loop scans a table that is `sparse` or
/// not: every table where the CPU has the vector forms, sparse ones on every other CPU.
fn default_sides(sparse: bool) -> (bool, bool) {
    if vector_forms() {
        (true, false)
    } else {
        (sparse, !sparse)
    }
}

/// Every arm gives the report of `=0` (the scans before), on `-subject` and `-db`, at 1 and 3
/// threads; the plain loops and the sparse rule run where their rule says (`LOSAT_X_REACH`).
#[test]
fn the_scan_on_presence_bytes_gives_the_reports_of_the_scans_before() {
    let inputs = Inputs::new();
    for (query, sparse) in [(&inputs.short, true), (&inputs.long, false)] {
        for (db, outfmt, threads) in [(false, "6", "1"), (true, "7", "3")] {
            let args = search(&inputs, query, db, outfmt, threads);
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let what = format!(
                "{} db={db} outfmt={outfmt} threads={threads}",
                query.file_name().unwrap().to_string_lossy()
            );
            let (reference, reached) = blastx(&args, &[DIRECT, OFF]);
            assert_eq!(reference.code, Some(0), "{what}: {}", reference.stderr);
            assert!(!reference.stdout.is_empty(), "{what}: no report");
            assert_eq!(reached, (false, false), "{what}: =0 records");
            // (arm, run, the sides it must record; `None` = not checked).
            for (arm, (run, reached), sides) in [
                (
                    "direct",
                    blastx(&args, &[DIRECT]),
                    Some(default_sides(sparse)),
                ),
                (
                    "plain",
                    blastx(&args, &[DIRECT, PLAIN]),
                    Some((true, false)),
                ),
                (
                    "sparse",
                    blastx(&args, &[DIRECT, SPARSE]),
                    Some((sparse, !sparse)),
                ),
                // The vector copy that tests every cell (`LOSAT_X_COPYTWO=0`; the direct arm copies in
                // two steps where the CPU has the vector forms).
                (
                    "direct, one-step copy",
                    blastx(&args, &[DIRECT, ("LOSAT_X_COPYTWO", "0")]),
                    Some(default_sides(sparse)),
                ),
                // The vector candidate stage without its list by masks (`LOSAT_X_LISTSTEP=0`).
                (
                    "direct, no list masks",
                    blastx(&args, &[DIRECT, ("LOSAT_X_LISTSTEP", "0")]),
                    Some(default_sides(sparse)),
                ),
                // The default: the fused loop where it pays (AVX2), the direct loop elsewhere.
                ("default", blastx(&args, &[]), None),
            ] {
                assert_eq!(run.code, reference.code, "{what} {arm}: {}", run.stderr);
                assert!(
                    run.stdout == reference.stdout,
                    "{what} {arm}: report differs"
                );
                assert_eq!(run.messages(), reference.messages(), "{what} {arm}");
                if let Some(sides) = sides {
                    assert_eq!(reached, sides, "{what} {arm}: sides (new, ref)");
                }
            }
        }
    }
}

/// The short query's batch takes the direct loop by default, also where the CPU has AVX2 (few
/// hits per used cell), so the default scans it on presence bytes wherever the switch acts.
#[test]
fn the_default_scans_a_short_query_on_presence_bytes() {
    let inputs = Inputs::new();
    let args = search(&inputs, &inputs.short, true, "6", "1");
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let (reference, _) = blastx(&args, &[OFF]);
    assert_eq!(reference.code, Some(0), "{}", reference.stderr);
    let (run, reached) = blastx(&args, &[]);
    assert_eq!(run.code, Some(0), "{}", run.stderr);
    assert!(run.stdout == reference.stdout, "report differs");
    assert_eq!(reached, default_sides(true), "sides (new, ref)");
}
