//! tblastn's and blastx's flat compressed tables of word sizes 5 to 7 scanned by blocks
//! (`LOSAT_X_CLUTBLOCK`, `src/algorithm/tblastx/lookup/x_clut_scan.rs`
//! `XFlatCompressedLookup::x_scan_by_blocks`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
//! The switch is in the strict set (on unless it is `0`) and acts on x86-64 CPUs with AVX2 and
//! POPCNT, on little-endian aarch64 (NEON) and on wasm32 with simd128 (the lib tests run there;
//! this file runs natively). The block scan gives `scan_subject`'s pairs in the same order, return
//! value and `s_range` on every call (the lib tests `the_listing_equals_the_starts_ncbi_tests` and
//! `the_block_scan_equals_scan_subject_on_every_call`), so the property under test is that the
//! report and the messages do not depend on it: tblastn `-task tblastn-fast` (word size 5, the
//! two-hit and the one-hit word finder, `-window_size 0`, and with `-matrix BLOSUM45`), tblastn
//! with `-word_size 6` and `-word_size 7`, blastx `-task blastx-fast` and with `-word_size 6`, at 1
//! and 2 threads; and blastx `-task blastx-fast` on a batch whose one table has more than 65,536
//! letters (`XBxCompressedLookup::Wide`, the `i32` table). On other CPUs both arms run
//! `scan_subject`. That reports equal NCBI's is the business of the programs' fixtures. A build
//! without the `parallel` feature runs the one-thread cases only. That the default scans by blocks
//! and `=0` does not is read from the
//! `[X_STATS] CLUTBLOCK calls= by_blocks=` line (`LOSAT_X_STATS`): on those CPUs every call
//! of the default ran by blocks, with `=0` none, with the same calls
//! (`the_default_scans_by_blocks_and_zero_does_not`).
//!
//! The proteins are the first 30 of AP027131 (queries) and the first 150 of the related AP027133
//! (subjects); the nucleotide sequences are the first 30,000 bases of AP027131 (blastx's query)
//! and the first 60,000 of AP027133 (tblastn's subject). The wide batch is two queries cut from
//! AP027131: 3,000 bases, then the next 40,000. A batch's last query is not split
//! (`XBxCompressedLookup`), so blastx makes one table of the batch, of about 86,000 letters in six
//! frames; the first 40,000 bases alone are cut into four query chunks (`calculate_num_chunks`),
//! each with a `u16` table.

use std::path::PathBuf;

use crate::support::nucl::RelatedGenomes;
use crate::support::{argument, counts, fasta, letters, losat, write_fasta, LosatCommand, Run};

const OFF: (&str, &str) = ("LOSAT_X_CLUTBLOCK", "0");

/// The inputs of the searches.
struct Inputs {
    genomes: RelatedGenomes,
    /// The wide batch (module text).
    batch: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        let genomes = RelatedGenomes::new("losat_compressed_clut_block");
        // Two records cut from AP027131: 3,000 bases and then the next 40,000.
        let bases = letters(&fasta("AP027131.fasta"));
        let bases = bases.as_bytes();
        let batch = write_fasta(
            genomes.dir.join("batch.fna"),
            &[("short", &bases[..3_000]), ("long", &bases[3_000..43_000])],
            60,
        );
        Inputs { genomes, batch }
    }
}

/// `program` with `args` and `env`.
fn run(program: &str, args: &[&str], env: &[(&str, &str)]) -> Run {
    losat().arg(program).args(args).vars(env).run()
}

/// Default and `=0` give the same report and messages for the compressed tables of blastx and
/// tblastn, at 1 and 2 threads.
#[test]
fn compressed_table_reports_do_not_depend_on_the_block_scan() {
    let inputs = Inputs::new();
    let genomes = &inputs.genomes;
    let (proteins, subjects) = (argument(&genomes.proteins), argument(&genomes.subjects));
    let (genome, subject_genome) = (argument(&genomes.genome), argument(&genomes.subject_genome));
    let batch = argument(&inputs.batch);
    let cases: Vec<(&str, Vec<&str>)> = vec![
        (
            "blastx",
            vec![
                "-task",
                "blastx-fast",
                "-query",
                &genome,
                "-subject",
                &subjects,
            ],
        ),
        (
            "blastx",
            vec!["-word_size", "6", "-query", &genome, "-subject", &subjects],
        ),
        (
            "blastx",
            vec![
                "-task",
                "blastx-fast",
                "-query",
                &batch,
                "-subject",
                &subjects,
            ],
        ),
        (
            "tblastn",
            vec![
                "-task",
                "tblastn-fast",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
        (
            "tblastn",
            vec![
                "-task",
                "tblastn-fast",
                "-window_size",
                "0",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
        (
            "tblastn",
            vec![
                "-task",
                "tblastn-fast",
                "-matrix",
                "BLOSUM45",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
        (
            "tblastn",
            vec![
                "-word_size",
                "6",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
        (
            "tblastn",
            vec![
                "-word_size",
                "7",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
    ];
    for (program, case_args) in &cases {
        for threads in ["1", "2"] {
            // A build without the `parallel` feature refuses two threads.
            if threads == "2" && !cfg!(feature = "parallel") {
                continue;
            }
            let case = format!("{program} {} n{threads}", case_args.join(" "));
            let mut args = case_args.clone();
            args.extend(["-outfmt", "6", "-evalue", "10", "-num_threads", threads]);
            let on = run(program, &args, &[]);
            assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            let off = run(program, &args, &[OFF]);
            assert_eq!(off.code, Some(0), "{case} off: {}", off.stderr);
            assert!(off.stdout == on.stdout, "{case} off: report differs");
            assert_eq!(off.stderr, on.stderr, "{case} off: messages");
        }
    }
}

/// Whether the CPU has what the block scan takes (`x_scan_byte.rs` `vector_detected`): AVX2 and
/// POPCNT on x86-64, NEON on little-endian aarch64.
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

/// `[calls, by_blocks]` of the one `[X_STATS] CLUTBLOCK` line of `stderr`; `None` without it.
fn block_calls(stderr: &str) -> Option<[u64; 2]> {
    counts(stderr, "[X_STATS] CLUTBLOCK ", ["calls", "by_blocks"])
}

/// On CPUs with the vector forms every scan call of the compressed tables of `-task blastx-fast` (the
/// `u16` tables and the wide batch's `i32` table) and `-task tblastn-fast` ran by blocks by
/// default, and with `LOSAT_X_CLUTBLOCK=0` none did, with the same scan calls (one thread); on
/// other CPUs none did.
#[test]
fn the_default_scans_by_blocks_and_zero_does_not() {
    let inputs = Inputs::new();
    let genomes = &inputs.genomes;
    let (proteins, subject_genome) = (
        argument(&genomes.proteins),
        argument(&genomes.subject_genome),
    );
    let (genome, subjects) = (argument(&genomes.genome), argument(&genomes.subjects));
    let batch = argument(&inputs.batch);
    let cases: [(&str, [&str; 4]); 3] = [
        ("blastx", ["blastx-fast", &genome, "-subject", &subjects]),
        ("blastx", ["blastx-fast", &batch, "-subject", &subjects]),
        (
            "tblastn",
            ["tblastn-fast", &proteins, "-subject", &subject_genome],
        ),
    ];
    const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
    for (program, case_args) in &cases {
        let mut args = vec!["-task", case_args[0], "-query"];
        args.extend(&case_args[1..]);
        let case = format!("{program} {}", args.join(" "));
        args.extend(["-outfmt", "6", "-evalue", "10", "-num_threads", "1"]);
        let on = run(program, &args, &[STATS]);
        assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
        let off = run(program, &args, &[STATS, OFF]);
        assert_eq!(off.code, Some(0), "{case} off: {}", off.stderr);
        let [calls, by_blocks] = block_calls(&on.stderr).expect("a CLUTBLOCK line");
        let [calls_off, by_blocks_off] = block_calls(&off.stderr).expect("a CLUTBLOCK line, =0");
        assert!(calls > 0, "{case}: no scan call of a compressed table");
        assert_eq!(calls_off, calls, "{case}: the same scan calls");
        assert_eq!(by_blocks_off, 0, "{case}: =0 scanned by blocks");
        if vector_forms() {
            assert_eq!(by_blocks, calls, "{case}: every call by blocks");
        } else {
            assert_eq!(by_blocks, 0, "{case}: no vector forms");
        }
    }
}
