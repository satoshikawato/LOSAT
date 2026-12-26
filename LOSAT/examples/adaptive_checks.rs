//! Run from LOSAT with --features experimental-session --example adaptive_checks.
//! Integration checks use the public API and never invoke an external search tool.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219,257-288
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1411
#[cfg(not(feature = "experimental-session"))]
fn main() {
    eprintln!("adaptive_checks requires --features experimental-session");
}

#[cfg(feature = "experimental-session")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    checks::run()
}

#[cfg(feature = "experimental-session")]
mod checks {
    use losat::api::{
        read_inputs, run_collect, run_makeblastdb,
        session::{
            adaptive::{channel, Config, Policy},
            stream::Caps,
            with_search_session, Limits,
        },
        validate, Error, FastaRecord, Inputs, Outcome, Program, Search,
    };
    use std::{fs, path::PathBuf, time::Duration};

    const DB: &str = "tests/db_search/delta/dbs";
    const ALN: &str = "6 qseqid sseqid qstart qend sstart send score bitscore evalue qseq sseq";
    const LIMITS: Limits = Limits {
        max_queries: 3,
        estimated_bytes: 256 << 20,
    };

    fn config() -> Config {
        Config {
            policy: Policy::Hybrid,
            caps: Caps {
                queries: 3,
                residues: 4096,
                wait: Duration::from_millis(50),
            },
            budget: LIMITS.estimated_bytes,
            db_letters: 341132,
            db_records: 492,
            queries: 0,
            letters: 0,
            slots: 16,
            heap_window: None,
        }
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:126-132
    // NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_results.hpp:115-122
    fn equal(out: &Outcome, reference: &Outcome) {
        assert_eq!(
            out, reference,
            "report, diagnostics, HSPs or query statistics"
        );
        for (h, r) in out.hsps.iter().zip(&reference.hsps) {
            assert_eq!(h.bit_score.to_bits(), r.bit_score.to_bits());
            assert_eq!(h.e_value.to_bits(), r.e_value.to_bits());
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    // The adaptive stream delivers standard format 6. Separately replay exactly
    // its successful groups with explicit alignment columns to test both rows
    // even on paths that do not render them for the default tabular report.
    fn compare(
        s: &Search,
        db: &str,
        q: &[FastaRecord],
        cfg: Config,
        case: &str,
    ) -> Result<(), Error> {
        let mut single = Vec::new();
        let mut aligned = Vec::new();
        assert!(
            q.len() <= cfg.slots
                && q.iter().map(|r| r.seq().len()).sum::<usize>() <= cfg.caps.residues
        );
        for one in q.chunks(1) {
            let input = Inputs::database(one, db);
            single.push(run_collect(s, input, &["6"])?);
            let full = run_collect(s, input, &[ALN])?;
            for h in &full.hsps {
                assert!(h.query_aligned.is_some() && h.subject_aligned.is_some());
            }
            aligned.push(full.reports[0].bytes.clone());
        }
        let rows: usize = single.iter().map(|x| x.hsps.len()).sum();
        let aligned6 = single
            .iter()
            .flat_map(|x| &x.hsps)
            .filter(|h| h.query_aligned.is_some() && h.subject_aligned.is_some())
            .count();
        let diagnostic_bytes: usize = single.iter().map(|x| x.diagnostics.len()).sum();
        assert!(rows > 0);
        if case == "mixed" {
            assert!(!single[3].diagnostics.is_empty() && single[3].hsps.is_empty());
        }
        for policy in [Policy::Static, Policy::Feedback, Policy::Hybrid] {
            let (tx, rx, _) = channel(Config { policy, ..cfg })?;
            for x in q {
                tx.submit(x.clone())?;
            }
            drop(tx);
            let mut groups = Vec::new();
            let mut done = 0;
            let stats = with_search_session(s, db, None, LIMITS, |session| {
                let stats = session.serve_adaptive(
                    rx,
                    |i, out| {
                        assert_eq!(i, done);
                        equal(&out, &single[i]);
                        done += 1;
                        Ok(())
                    },
                    |o| {
                        assert_eq!(groups.len(), o.group);
                        assert!(o.aa <= cfg.caps.residues && o.n <= cfg.caps.queries);
                        assert!(o.stage <= cfg.slots && o.estimated <= cfg.budget);
                        groups.push(o.n);
                        Ok(())
                    },
                )?;
                assert_eq!(done, q.len());
                assert_eq!(session.schedule().queries, done);
                assert_eq!(stats.groups, groups.len());
                assert!(stats.peak_queries > 1);
                if case == "mixed" {
                    assert!(stats.by_guard > 0 && stats.retries == 0);
                }
                if case == "ties1" {
                    assert!(
                        stats.retries > 0,
                        "per-request warning should trigger fallback"
                    );
                }
                // A retried group was actually searched as individual records.
                let mut first = 0;
                for &count in &groups {
                    let end = first + count;
                    let replay = session.run_request(&q[first..end], &[ALN])?;
                    assert_eq!(replay.reports[0].bytes, aligned[first..end].concat());
                    first = end;
                }
                Ok(stats)
            })?;
            println!("PASS {case} {policy:?} queries={done} groups={groups:?} hsp={rows} aligned6={aligned6} explicit_aligned={rows} diag_bytes={diagnostic_bytes} retries={}", stats.retries);
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    // Compare formats with their own single-request baseline. 0 and 7 carry
    // their own headers and footers and are not split by the stream.
    fn formats(s: &Search, q: &[FastaRecord]) -> Result<(), Error> {
        for fmt in ["0", "7", ALN] {
            let baseline = q
                .chunks(1)
                .map(|one| run_collect(s, Inputs::database(one, DB), &[fmt]))
                .collect::<Result<Vec<_>, _>>()?;
            with_search_session(s, DB, None, LIMITS, |session| {
                for (one, expected) in q.chunks(1).zip(&baseline) {
                    equal(&session.run_request(one, &[fmt])?, expected);
                }
                Ok(())
            })?;
            println!("PASS singleton format={fmt} queries={}", q.len());
        }
        Ok(())
    }

    struct Temp(PathBuf);
    impl Drop for Temp {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    // All nine subjects at different OIDs tie exactly. The uncapped control
    // proves that the requested cut lies inside the tie.
    fn ties() -> Result<(), Box<dyn std::error::Error>> {
        let root = std::env::temp_dir().join(format!("losat-adaptive-tie-{}", std::process::id()));
        fs::create_dir(&root)?;
        let temp = Temp(root);
        let prefix = temp.0.join("tied");
        let db = prefix.to_str().unwrap();
        let seq = "RPAYDHDMGTNIKQLCEYVGGWFTANVQKLMSPTDIRLQCMS";
        let data: String = (0..9).map(|i| format!(">oid{i}\n{seq}\n")).collect();
        run_makeblastdb(
            &[
                "-dbtype",
                "prot",
                "-blastdb_version",
                "4",
                "-title",
                "tie",
                "-out",
                db,
            ],
            &mut data.as_bytes(),
            &mut Vec::new(),
            &mut Vec::new(),
        )?;
        let q: Vec<_> = (0..5)
            .map(|i| {
                FastaRecord::new(
                    format!("Query_{}", i + 1),
                    format!("repeat{i}").as_bytes(),
                    seq.as_bytes(),
                )
            })
            .collect();
        for (cap, case) in [("9", "ties9"), ("5", "ties5"), ("1", "ties1")] {
            let s = validate(
                Program::Blastp,
                &["-num_threads", "2", "-max_target_seqs", cap],
            )?;
            let one = run_collect(&s, Inputs::database(&q[..1], db), &["6"])?;
            let ids: std::collections::BTreeSet<_> = one.hsps.iter().map(|h| h.s_idx).collect();
            assert_eq!(ids.len(), cap.parse::<usize>()?);
            assert!(one
                .hsps
                .iter()
                .all(|h| h.raw_score == one.hsps[0].raw_score));
            compare(
                &s,
                db,
                &q,
                Config {
                    db_letters: (seq.len() * 9) as u64,
                    db_records: 9,
                    ..config()
                },
                case,
            )?;
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    // Lifetime, queueing and error propagation are local API contracts.
    fn lifecycle(s: &Search, q: &FastaRecord) -> Result<(), Error> {
        let c = config();
        assert!(channel(Config { budget: 0, ..c }).is_err());
        assert!(channel(Config { slots: 0, ..c }).is_err());
        let (tx, rx, _) = channel(c)?;
        assert!(tx
            .submit(FastaRecord::new("q", b"too_long", &[b'A'; 4097]))
            .is_err());
        drop(rx);
        assert!(tx.submit(q.clone()).is_err());
        let (tx, _rx, cancel) = channel(Config { slots: 1, ..c })?;
        tx.submit(q.clone())?;
        let record = q.clone();
        let (ready, waiting) = std::sync::mpsc::channel();
        let handle = std::thread::spawn(move || {
            ready.send(()).unwrap();
            tx.submit(record)
        });
        waiting.recv().unwrap();
        cancel.cancel();
        assert!(handle.join().unwrap().is_err());

        for budget in [1 << 20, LIMITS.estimated_bytes + 1] {
            let (tx, rx, _) = channel(Config { budget, ..c })?;
            tx.submit(q.clone())?;
            drop(tx);
            let result = with_search_session(s, DB, None, LIMITS, |session| {
                session.serve_adaptive(rx, |_, _| unreachable!(), |_| unreachable!())
            });
            assert!(matches!(result, Err(Error::Argv(_))));
        }

        // Keep the sender alive until the first result. Only its deadline
        // can flush the lone input. There is no upper bound on search time.
        let wait = Duration::from_millis(7);
        let (tx, rx, _) = channel(Config {
            caps: Caps { wait, ..c.caps },
            ..c
        })?;
        let accepted = tx.submit(q.clone())?;
        let mut open = Some(tx);
        let stats = with_search_session(s, DB, None, LIMITS, |session| {
            session.serve_adaptive(
                rx,
                |i, _| {
                    assert_eq!(i, 0);
                    assert!(accepted.elapsed() >= wait);
                    drop(open.take());
                    Ok(())
                },
                |_| Ok(()),
            )
        })?;
        assert_eq!(stats.by_timer, 1);
        assert!(stats.max_age >= wait);
        for cancel_in_sink in [false, true] {
            let (tx, rx, cancel) = channel(c)?;
            for _ in 0..4 {
                tx.submit(q.clone())?;
            }
            let mut seen = 0;
            let result = with_search_session(s, DB, None, LIMITS, |session| {
                session.serve_adaptive(
                    rx,
                    |_, _| {
                        seen += 1;
                        if cancel_in_sink {
                            cancel.cancel();
                            Ok(())
                        } else {
                            Err(Error::Search(b"stop".to_vec()))
                        }
                    },
                    |_| Ok(()),
                )
            });
            assert!(matches!(result, Err(Error::Search(_))));
            assert_eq!(seen, 1);
            assert!(tx.submit(q.clone()).is_err());
        }
        println!(
            "PASS queue limits, rejected budgets, cancellation, sink failure and timeout age_us={}",
            stats.max_age.as_micros()
        );
        Ok(())
    }

    pub(super) fn run() -> Result<(), Box<dyn std::error::Error>> {
        let s = validate(Program::Blastp, &["-num_threads", "2"])?;
        let (mut q, _) = read_inputs(&s, &fs::read("tests/db_search/delta/q_dbfirst.faa")?, &[])?;
        assert_eq!(q.len(), 2);
        q.push(q[0].clone());
        q.push(FastaRecord::new("Query_4", b"all_x", &[b'X'; 30]));
        q.push(q[1].clone());
        q.push(q[0].clone());
        lifecycle(&s, &q[0])?;
        formats(&s, &q)?;
        compare(&s, DB, &q, config(), "mixed")?;
        ties()?;
        println!("PASS adaptive_checks");
        Ok(())
    }
}
