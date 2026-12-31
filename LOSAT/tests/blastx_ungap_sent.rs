//! BLASTX's two-hit ungapped extension with sentinel-stopped walks in the seed loops
//! (`LOSAT_X_BXUNGAPSENT`, `src/algorithm/blastx/x_ungap_sent.rs`, module header) on whole
//! searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1155
//! The switch is in the strict set (on unless it is `0`).
//! The path gives the reference extension's result (the module's argument), so the property under
//! test is that the report does not depend on it, for subjects read from FASTA (`-subject`) and
//! from a database (`-db`, read in blocks), whose buffers carry the sentinel before the residues
//! differently, in the fused loop and in the
//! direct loop (`LOSAT_X_BXDIAG=0`, with and without `LOSAT_X_BXHITBF`). That reports equal NCBI's
//! is the business of the BLASTX fixtures. The shadow (`LOSAT_X_BXUNGAPSENTSHADOW`) runs both
//! extensions on every candidate the path takes and panics on a difference; its line must show
//! compared extensions. `-word_size 5` (the compressed table) and `-window_size 0` (one-hit) stay
//! off the path and print no line.
//!
//! The query is the first 30,000 bases of AP027131 (genetic code 4), the subjects the first 150
//! proteins of the related AP027133, so there are long walks and HSPs. Its lookup table has few
//! hits per cell, so the direct loop runs by default; an arm forces the fused loop
//! (`LOSAT_X_BXDIAG=1 LOSAT_X_BXDIAGMIN=0`), and `LOSAT_X_REACH` shows which side each run took.

use crate::support::{
    argument, fasta, first_records, losat, makeblastdb, records, scratch, write_fasta,
    LosatCommand, Reach, Run, TempPath,
};

const OFF: (&str, &str) = ("LOSAT_X_BXUNGAPSENT", "0");
const SHADOW: (&str, &str) = ("LOSAT_X_BXUNGAPSENTSHADOW", "1");
const DIRECT: (&str, &str) = ("LOSAT_X_BXDIAG", "0");
const NO_HITBF: (&str, &str) = ("LOSAT_X_BXHITBF", "0");
/// The fused loop on every CPU and every table (the per-hit cell test without AVX2).
const FUSED: [(&str, &str); 2] = [("LOSAT_X_BXDIAG", "1"), ("LOSAT_X_BXDIAGMIN", "0")];

/// The inputs of the searches, removed when dropped.
struct Inputs {
    _dir: TempPath,
    query: String,
    subject: String,
    db: String,
}

impl Inputs {
    fn new() -> Self {
        let dir = scratch("blastx-ungap-sent");
        let (title, genome) = records(&fasta("AP027131.fasta")).swap_remove(0);
        let query = write_fasta(dir.join("query.fa"), &[(title, &genome[..30_000])], 30_000);
        let subject = dir.join("subject.faa");
        std::fs::write(&subject, first_records(&fasta("AP027133.faa"), 150)).unwrap();
        let db = makeblastdb(&subject, "prot", &dir.join("db"), &[]);
        Inputs {
            query: argument(&query),
            subject: argument(&subject),
            db,
            _dir: dir,
        }
    }
}

/// The number after `name=` in the `[X_SHADOW] BXUNGAPSENT` line, or `None` without that line.
fn shadow(run: &Run, name: &str) -> Option<u64> {
    let start = "[X_SHADOW] BXUNGAPSENT ";
    run.stderr
        .lines()
        .any(|line| line.starts_with(start))
        .then(|| run.number(start, name))
}

/// One run with `env` as its only variables that choose a code path.
fn blastx(args: &[&str], env: &[(&str, &str)]) -> Run {
    losat().arg("blastx").args(args).vars(env).run()
}

/// `blastx` with `env` and `LOSAT_X_REACH` set to a directory of its own: the run and what it
/// recorded there.
fn blastx_reach(args: &[&str], env: &[(&str, &str)]) -> (Run, Reach) {
    let reach = Reach::new("blastx-ungap-sent");
    let mut env = env.to_vec();
    env.push(reach.var());
    (blastx(args, &env), reach)
}

/// Default, `=0`, the shadow (by default, in the fused loop, in the direct loop with and without
/// LOSAT_X_BXHITBF, and for `-db` from the store) give the same report, on `-subject` and `-db`; at 2 threads the default and the shadow. The shadow compares extensions
/// and records the switch's new side (and LOSAT_X_BXDIAG's in the fused loop).
#[test]
fn reports_do_not_depend_on_the_sentinel_extension() {
    let inputs = Inputs::new();
    let query = inputs.query.as_str();
    let subject = inputs.subject.as_str();
    let db = inputs.db.as_str();
    let fused_shadow = [SHADOW, FUSED[0], FUSED[1]];
    for (source, target) in [("-subject", subject), ("-db", db)] {
        for threads in ["1", "2"] {
            let args = [
                "-query",
                query,
                source,
                target,
                "-query_gencode",
                "4",
                "-outfmt",
                "6",
                "-evalue",
                "10",
                "-num_threads",
                threads,
            ];
            let on = blastx(&args, &[]);
            assert_eq!(on.code, Some(0), "{source} n{threads}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{source} n{threads}: no hits");
            let mut arms: Vec<(&str, &[(&str, &str)])> =
                vec![("shadow", &[SHADOW]), ("shadow fused", &fused_shadow)];
            if threads == "1" {
                arms.extend([
                    ("off", &[OFF][..]),
                    ("shadow direct", &[SHADOW, DIRECT][..]),
                    ("shadow direct no-bf", &[SHADOW, DIRECT, NO_HITBF][..]),
                ]);
            }
            for (label, env) in arms {
                let (run, reach) = blastx_reach(&args, env);
                let run_name = format!("{source} n{threads} {label}");
                assert_eq!(run.code, Some(0), "{run_name}: {}", run.stderr);
                assert!(run.stdout == on.stdout, "{run_name}: report differs");
                assert_eq!(run.messages(), on.messages(), "{run_name}");
                if label.starts_with("shadow") {
                    let compared = shadow(&run, "compared").expect("shadow line");
                    assert!(compared > 0, "{run_name}: nothing compared");
                    assert!(shadow(&run, "subjects").unwrap() > 0);
                    assert_eq!(
                        reach.sides("LOSAT_X_BXUNGAPSENT"),
                        (true, false),
                        "{run_name}"
                    );
                    if label == "shadow fused" {
                        assert!(reach.sides("LOSAT_X_BXDIAG").0, "{run_name}");
                    }
                } else {
                    assert_eq!(
                        shadow(&run, "compared"),
                        None,
                        "{run_name} printed a shadow line"
                    );
                }
            }
        }
    }
}

/// Word sizes 2 and 4 (item SC9b-1 of line NP) take the path as word size 3 does: the same report
/// as `=0`, in the fused and the direct loop, BLOSUM62 and another matrix, `blastx-fast`
/// and `-ungapped`; the shadow compares extensions and records the switch's new side.
#[test]
fn word_sizes_2_and_4_take_the_path() {
    let inputs = Inputs::new();
    let query = inputs.query.as_str();
    let subject = inputs.subject.as_str();
    let fused_shadow = [SHADOW, FUSED[0], FUSED[1]];
    for word in ["2", "4"] {
        for extra in [
            &[][..],
            &["-matrix", "PAM30"][..],
            &["-task", "blastx-fast"][..],
            &["-ungapped", "-comp_based_stats", "0"][..],
        ] {
            let mut args = vec![
                "-query",
                query,
                "-subject",
                subject,
                "-query_gencode",
                "4",
                "-outfmt",
                "6",
                "-evalue",
                "10",
                "-word_size",
                word,
            ];
            args.extend_from_slice(extra);
            let off = blastx(&args, &[OFF]);
            assert_eq!(off.code, Some(0), "w{word} {extra:?}: {}", off.stderr);
            assert!(!off.stdout.is_empty(), "w{word} {extra:?}: no hits");
            let arms: [(&str, &[(&str, &str)]); 3] = [
                ("default", &[]),
                ("shadow", &[SHADOW]),
                ("shadow fused", &fused_shadow),
            ];
            for (label, env) in arms {
                let (run, reach) = blastx_reach(&args, env);
                let run_name = format!("w{word} {extra:?} {label}");
                assert_eq!(run.code, Some(0), "{run_name}: {}", run.stderr);
                assert!(
                    run.stdout == off.stdout,
                    "{run_name}: report differs from =0"
                );
                assert_eq!(run.messages(), off.messages(), "{run_name}");
                assert_eq!(
                    reach.sides("LOSAT_X_BXUNGAPSENT"),
                    (true, false),
                    "{run_name}"
                );
                if label != "default" {
                    assert!(
                        shadow(&run, "compared").expect("shadow line") > 0,
                        "{run_name}"
                    );
                }
            }
        }
    }
}

/// Word size 5 (the compressed table) and the one-hit extension (`-window_size 0`) stay off the
/// path: the same report, no shadow line, the switch's reference side recorded.
#[test]
fn word_size_5_and_one_hit_stay_off_the_path() {
    let inputs = Inputs::new();
    let query = inputs.query.as_str();
    let subject = inputs.subject.as_str();
    for extra in [&["-word_size", "5"][..], &["-window_size", "0"][..]] {
        let mut args = vec![
            "-query",
            query,
            "-subject",
            subject,
            "-query_gencode",
            "4",
            "-outfmt",
            "6",
        ];
        args.extend_from_slice(extra);
        let on = blastx(&args, &[]);
        assert_eq!(on.code, Some(0), "{extra:?}: {}", on.stderr);
        let (shadow_run, reach) = blastx_reach(&args, &[SHADOW]);
        assert_eq!(shadow_run.code, Some(0), "{extra:?}: {}", shadow_run.stderr);
        assert!(shadow_run.stdout == on.stdout, "{extra:?}: report differs");
        assert_eq!(
            shadow(&shadow_run, "compared"),
            None,
            "{extra:?}: shadow line off the path"
        );
        assert_eq!(
            reach.sides("LOSAT_X_BXUNGAPSENT"),
            (false, true),
            "{extra:?}"
        );
    }
}
