// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1428
// The index must never reject a range whose search would find a word.
use super::*;

const KIND: Scheme = [3, 3, 0, 0];

#[test]
fn unknown_failed_or_partial_never_means_empty() {
    let index = WordIndex::default();
    let range = BlockRange { volume: 1, first: 0, end: 3, first_ordinal: 10 };
    assert!(!index.excludes(range, KIND, |_| false));
    index.record(range, KIND, |w| {
        w.push(42);
        false
    });
    assert!(!index.known(range, KIND));
    index.record(range, KIND, |w| {
        w.push(42);
        true
    });
    assert!(!index.excludes((10, 13), KIND, |v| v == 42));
    assert!(index.excludes(range, KIND, |v| v == 41));
    assert!(!index.excludes((10, 12), KIND, |_| false));
    assert!(!index.excludes((11, 13), KIND, |_| false));
    for i in 0..4 {
        let mut other = KIND;
        other[i] += 1;
        assert!(!index.excludes(range, other, |_| false));
    }
    index.record(range, KIND, |_| panic!("a known span was rebuilt"));
    index.record((7, 7), KIND, |_| true);
    assert!(!index.known((7, 7), KIND));
    assert!(!WordIndex::default().known(range, KIND));
}

#[test]
fn randomized_membership_matches_direct_scan() {
    let index = WordIndex::default();
    let mut seed = 19u64;
    for oid in 0u32..120 {
        let mut raw = Vec::new();
        for _ in 0..oid {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            raw.push((seed >> 12) % 97);
        }
        index.record(oid, KIND, |w| {
            for &key in &raw {
                w.push(key);
            }
            true
        });
        for q in 0..105 {
            assert_eq!(index.excludes(oid, KIND, |k| k == q), !raw.contains(&q));
        }
    }
}

#[test]
fn dense_representation_and_budget_loss_fall_open() {
    let index = WordIndex::default();
    index.record(1u32, KIND, |w| {
        for tag in 0..=MAX_WORDS {
            w.push(2 * tag as u64);
        }
        w.push(MAX_BITMAP as u64 - 1);
        true
    });
    for tag in [0, 62, 64, 2 * MAX_WORDS as u64, MAX_BITMAP as u64 - 1] {
        assert!(!index.excludes(1u32, KIND, |v| v == tag));
    }
    assert!(index.excludes(1u32, KIND, |v| v == 63));
    index.record(2u32, KIND, |w| {
        for tag in 0..=MAX_WORDS {
            w.push(tag as u64);
        }
        w.push(u64::MAX);
        true
    });
    assert!(!index.excludes(2u32, KIND, |_| false));
    index.cache.lock().unwrap().used = BUDGET;
    index.record(3u32, KIND, |_| panic!("over budget"));
    assert!(!index.excludes(3u32, KIND, |_| false));
}

#[test]
fn unpublished_entries_and_competing_writers_are_unavailable() {
    let index = WordIndex::default();
    index.record(3u32, KIND, |w| {
        w.push(17);
        assert!(!index.excludes(3u32, KIND, |_| false));
        index.record(4u32, KIND, |_| panic!("second builder must fall through"));
        true
    });
    assert!(!index.known(4u32, KIND));
    assert!(index.known(3u32, KIND));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:272-320
#[cfg(unix)]
#[test]
fn scope_separates_ordered_views_nested_calls_and_unwind() {
    use crate::seqdb::{SeqDb, SeqType};
    let open = |name: &str| {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db").join(name);
        SeqDb::open(path.to_str().unwrap(), SeqType::Protein).unwrap().word_index
    };
    assert!(!Arc::ptr_eq(&open("prot_v4"), &open("prot_v4")));
    let earlier = with_database_word_index(|| {
        let a = open("prot_v4");
        assert!(Arc::ptr_eq(&a, &open("prot_v4")));
        with_database_word_index(|| assert!(!Arc::ptr_eq(&a, &open("prot_v4"))));
        assert!(Arc::ptr_eq(&a, &open("prot_v4")));
        let _ = std::panic::catch_unwind(|| with_database_word_index(|| panic!("inner")));
        assert!(Arc::ptr_eq(&a, &open("prot_v4")));
        assert!(!Arc::ptr_eq(&a, &open("prot_mv")));
        a
    });
    assert!(!Arc::ptr_eq(&earlier, &open("prot_v4")));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
// Compare the complete structured output and report bytes across fresh and
// warm opens. Hits that return after an unrelated query exercise true re-probing.
#[cfg(unix)]
#[test]
fn word_index_api_reopened_database_matches_fresh_outcomes() {
    use crate::api::{read_inputs, run_collect, validate, Inputs, Program};
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    for (program, task, db, fasta) in [
        (Program::Blastp, "blastp", "seqdb/db/prot_v4", "seqdb/prot.faa"),
        (Program::Blastp, "blastp-fast", "seqdb/db/prot_v4", "seqdb/prot.faa"),
        (Program::Blastp, "blastp-short", "seqdb/db/prot_v4", "seqdb/prot.faa"),
        (Program::Blastn, "blastn", "db_search/nslice", "db_search/nslice_q.fna"),
        (Program::Blastn, "blastn-short", "db_search/nslice", "db_search/nslice_q.fna"),
        (Program::Blastn, "megablast", "db_search/nslice", "db_search/nslice_q.fna"),
        (Program::Blastn, "dc-megablast", "db_search/nslice", "db_search/nslice_q.fna"),
        (Program::Blastn, "rmblastn", "db_search/nslice", "db_search/nslice_q.fna"),
        (Program::Blastx, "blastx", "db_search/bslice", "db_search/bslice_q.fna"),
        (Program::Blastx, "blastx-fast", "db_search/bslice", "db_search/bslice_q.fna"),
        (Program::Tblastn, "tblastn", "db_search/tslice", "db_search/tslice_q.faa"),
        (Program::Tblastn, "tblastn-fast", "db_search/tslice", "db_search/tslice_q.faa"),
        (Program::Tblastx, "", "db_search/xslice", "db_search/xslice_q.fna"),
        (Program::Psiblast, "", "db_search/paja", "fasta/psiblast/two.faa"),
    ] {
        let mut args = vec!["-num_threads", "1"];
        if !task.is_empty() {
            args.extend(["-task", task]);
        }
        let search = validate(program, &args).unwrap();
        let db = base.join("tests").join(db);
        let bytes = std::fs::read(base.join("tests").join(fasta)).unwrap();
        let (queries, _) = read_inputs(&search, &bytes, b"").unwrap();
        let run = |i: usize| {
            run_collect(
                &search,
                Inputs::database(&queries[i..=i], db.to_str().unwrap()),
                &["6"],
            )
            .unwrap()
        };
        let last = queries.len().saturating_sub(1);
        let a = run(0);
        let b = run(last);
        with_database_word_index(|| {
            assert_eq!(run(0), a, "{program:?} {task} cold");
            assert_eq!(run(last), b, "{program:?} {task} changed query");
            assert_eq!(run(0), a, "{program:?} {task} warm");
        });
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1458
// Count actual omitted ordinals in the serial reader, not negative lookups.
// A cold-only implementation can match every report but cannot pass this test.
#[cfg(unix)]
#[test]
fn word_index_api_skips_proteins_between_two_identical_hits() {
    use crate::api::{read_inputs, run_collect, validate, Inputs, Program};
    use crate::seqdb::{SeqDb, SeqType};
    use std::sync::atomic::Ordering;
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_v4");
    let db = path.to_str().unwrap();
    let search = validate(
        Program::Blastp,
        &["-num_threads", "1", "-seg", "no", "-comp_based_stats", "0"],
    )
    .unwrap();
    let run = |fasta: &[u8]| {
        let (queries, _) = read_inputs(&search, fasta, b"").unwrap();
        run_collect(&search, Inputs::database(&queries, db), &["6", "7"]).unwrap()
    };
    let first = b">hit\nQACACVTDIPCGIVVIDYVMQEVFDMKYWRYDLEDPRVMDLYCALFPMWTFQRDLTCPTKD\n";
    let other = b">absent\nWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW\n";
    let a = run(first);
    let b = run(other);
    assert!(!a.hsps.is_empty());
    assert!(b.hsps.is_empty());
    with_database_word_index(|| {
        let index = SeqDb::open(db, SeqType::Protein).unwrap().word_index;
        assert_eq!(run(first), a);
        let before = index.protein_reads_avoided.load(Ordering::Relaxed);
        assert_eq!(run(other), b);
        assert!(index.protein_reads_avoided.load(Ordering::Relaxed) > before);
        assert_eq!(run(first), a);
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-573
// Exercise single-hit fallback, a new query, switching windows and a warm
// positive in a different ordinal. A valid hit must never depend on the cache.
#[cfg(unix)]
#[test]
fn word_index_two_hit_api_matches_fresh_across_windows() {
    use crate::api::{read_inputs, run_collect, validate, Inputs, Program};
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb");
    let init = validate(Program::Blastp, &["-num_threads", "1"]).unwrap();
    let fasta = std::fs::read(base.join("prot.faa")).unwrap();
    let (records, _) = read_inputs(&init, &fasta, b"").unwrap();
    for prefix in ["prot_v4", "prot_mv"] {
        let path = base.join("db").join(prefix);
        let db = path.to_str().unwrap();
        let run = |window: &str, i: usize| {
            let search = validate(
                Program::Blastp,
                &["-num_threads", "1", "-window_size", window, "-seg", "no"],
            )
            .unwrap();
            run_collect(&search, Inputs::database(&records[i..=i], db), &["6", "7"]).unwrap()
        };
        let cases = [("40", 0), ("40", 3), ("8", 4), ("40", 0), ("0", 3)];
        let fresh = cases.map(|(w, i)| run(w, i));
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-606
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
        for compact in [false, true] {
            with_database_mu_index(compact, || {
                let mut prior = (0, 0);
                for (j, (w, i)) in cases.into_iter().enumerate() {
                    assert_eq!(run(w, i), fresh[j], "mu {prefix} window={w} i={i}");
                    let now = database_direct_stats().unwrap();
                    if j == 0 || w == "0" {
                        assert_eq!(now, prior);
                    } else {
                        assert!(now.0 > prior.0);
                    }
                    prior = now;
                }
                let (_, pairs, calls) = database_mu_stats().unwrap();
                assert!(pairs >= prior.1 && prior.1 >= calls && calls > 0);
            });
        }
        with_database_direct_index(|| {
            let mut prior = (0, 0);
            for (j, (w, i)) in cases.into_iter().enumerate() {
                assert_eq!(run(w, i), fresh[j], "direct {prefix} window={w} i={i}");
                let now = database_direct_stats().unwrap();
                if j == 0 || w == "0" {
                    assert_eq!(now, prior);
                } else {
                    assert!(now.0 > prior.0);
                }
                prior = now;
            }
            assert!(prior.1 > 0);
        });
        with_database_two_hit_index(|| {
            for (j, (w, i)) in cases.into_iter().enumerate() {
                assert_eq!(run(w, i), fresh[j], "{prefix} window={w} i={i}");
                if j == 0 && prefix == "prot_v4" {
                    use crate::seqdb::{SeqDb, SeqType};
                    let opened = SeqDb::open(db, SeqType::Protein).unwrap();
                    let block = opened.next_block(0, 1 << 20).unwrap();
                    assert!(opened.word_index.positions(block).is_some());
                }
                if j == 3 {
                    let (skipped, residues, bytes) = database_index_stats().unwrap();
                    assert!(skipped > 0 && residues > 0 && bytes > 0);
                }
            }
        });
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-606
// A real warm single-query comparison against the checked-in 2.17.0 freeze.
// Unlike a CLI smoke test, this requires calls from the new path itself.
#[cfg(unix)]
#[test]
fn word_index_mu_active_vs_ncbi_sc4a() {
    use crate::api::{read_inputs, run_collect, validate, Inputs, Program};
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let db = base.join("db_search/paja");
    let query = std::fs::read(base.join("fasta/outfmt0/sc4a_q1.faa")).unwrap();
    let frozen = std::fs::read(base.join("fixtures/db_search/db.sc4a.q1.6.out")).unwrap();
    let search = validate(Program::Blastp, &["-num_threads", "1", "-comp_based_stats", "0"]).unwrap();
    let (queries, _) = read_inputs(&search, &query, b"").unwrap();
    assert_eq!(queries.len(), 1);
    let run = || run_collect(&search, Inputs::database(&queries, db.to_str().unwrap()), &["6"]).unwrap();
    for compact in [false, true] {
        with_database_mu_index(compact, || {
            let cold = run();
            assert_eq!(cold.reports[0].bytes, frozen);
            assert!(cold.diagnostics.is_empty());
            assert_eq!(database_direct_stats().unwrap().0, 0);
            let warm = run();
            assert_eq!(warm.reports[0].bytes, frozen);
            assert_eq!(warm, cold);
            assert!(database_mu_stats().unwrap().2 > 0);
        });
    }
}
