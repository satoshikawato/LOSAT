use super::*;

#[test]
fn replay_keeps_insertions_diagnostics_and_convergence_in_order() {
    let source = Mutex::new(Report::default());
    let mut rows = Recorder {
        report: &source,
        diagnostic: false,
    };
    let mut warnings = Recorder {
        report: &source,
        diagnostic: true,
    };
    rows.write_all(b"q1\ts1\n").unwrap();
    rows.flush().unwrap();
    warnings.write_all(b"warn\n").unwrap();
    warnings.flush().unwrap();
    rows.write_all(b"q1\ts2\n").unwrap();
    rows.flush().unwrap();
    rows.write_all(&[b'a'; 254]).unwrap();
    warnings.write_all(&[b'b'; 255]).unwrap();
    rows.write_all(&[b'c'; 300]).unwrap();
    let mut report = source.into_inner().unwrap();
    report.converged = true;

    let sink = Mutex::new(Report::default());
    let mut rows = Recorder {
        report: &sink,
        diagnostic: false,
    };
    let mut warnings = Recorder {
        report: &sink,
        diagnostic: true,
    };
    report
        .replay(&mut ReportOutputs {
            formats: vec![FormatOutput {
                outfmt: b"6",
                sink: OutputSink::Writer(&mut rows),
                refusal: FormatRefusal::FailsCall,
            }],
            diagnostics: &mut warnings,
            later_warnings: None,
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        })
        .unwrap();
    let replayed = sink.into_inner().unwrap();
    let mut expected = b"q1\ts1\nwarn\nq1\ts2\n".to_vec();
    expected.extend_from_slice(&[b'a'; 254]);
    expected.extend_from_slice(&[b'b'; 255]);
    expected.extend_from_slice(&[b'c'; 300]);
    expected.extend_from_slice(b"\nSearch has CONVERGED!\n");
    assert_eq!(replayed.bytes, expected);
    assert_eq!(replayed.long_lengths, [255, 300]);
    assert!(matches!(
        &replayed.actions[..],
        [
            (Action::Output, 6),
            (Action::FlushOutput, 0),
            (Action::Diagnostic, 5),
            (Action::FlushDiagnostic, 0),
            (Action::Output, 6),
            (Action::FlushOutput, 0),
            (Action::Output, 254),
            (Action::Diagnostic, 255),
            (Action::Output, 255),
            ..
        ]
    ));
}

#[test]
fn excessive_output_or_empty_flushes_require_a_retry() {
    let mut report = Report::default();
    report.record(Action::Output, &vec![0; Report::MAX_BYTES]);
    assert!(!report.overflow);
    report.record(Action::Diagnostic, b"!");
    assert!(report.overflow);
    assert_eq!(report.bytes.len(), Report::MAX_BYTES);
    report.record(Action::FlushOutput, &[]);
    assert_eq!(report.actions.len(), 1);

    let mut report = Report::default();
    for _ in 0..Report::MAX_ACTIONS {
        report.record(Action::FlushOutput, &[]);
    }
    assert!(!report.overflow);
    report.record(Action::FlushOutput, &[]);
    assert!(report.overflow);
    assert_eq!(report.actions.len(), Report::MAX_ACTIONS);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
#[test]
fn psi_queries_keep_the_pool_and_replay_unequal_round_counts_in_input_order() {
    crate::utils::threading::with_search_pool(2, "blastp", |pool| {
        let counts = [3, 1, 6, 2, 5, 1, 3];
        let rounds = psi_wave(pool, counts.len(), |index, workers| {
            assert!(std::ptr::eq(pool, workers));
            assert_eq!(rayon::current_num_threads(), workers.threads());
            let results = (0..counts[index])
                .map(|round| {
                    let total = workers.install(|| (0..100).into_par_iter().sum::<i32>());
                    (index, round, total)
                })
                .collect::<Vec<_>>();
            (results, 0)
        });
        assert_eq!(rounds.len(), counts.len());
        for (index, count) in counts.into_iter().enumerate() {
            let expected: Vec<_> = (0..count).map(|round| (index, round, 4950)).collect();
            assert_eq!(rounds[index], expected);
        }
        Ok(())
    })
    .unwrap();
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
#[test]
fn psi_stops_claiming_work_at_the_byte_budget_then_resumes_in_order() {
    crate::utils::threading::with_search_pool(2, "blastp", |pool| {
        let mut seen = Vec::new();
        let count = 2 * PSI_QUERIES + 1;
        while seen.len() < count {
            let first = seen.len();
            let remaining = (count - first).min(PSI_QUERIES);
            let wave = psi_wave(pool, remaining, |index, _| {
                // Three completed reports fill the budget, and at most one
                // more query can have been started by the other lane.
                (first + index, PSI_RETAINED / 3 + 1)
            });
            assert!((remaining.min(3)..=remaining.min(4)).contains(&wave.len()));
            seen.extend(wave);
        }
        assert_eq!(seen, (0..count).collect::<Vec<_>>());
        Ok(())
    })
    .unwrap();
}

#[test]
fn a_large_psi_report_uses_only_its_own_recorder_budget() {
    let mut report = Report {
        psi: true,
        ..Report::default()
    };
    assert_eq!(report.retained(), 0);
    let chunk = vec![b'x'; Report::MAX_BYTES];
    for _ in 0..4 {
        report.record(Action::Output, &chunk);
    }
    assert!(!report.overflow);
    assert!(report.retained() >= 4 * Report::MAX_BYTES);
    report.record(Action::Diagnostic, b"!");
    assert!(report.overflow);
    assert_eq!(report.bytes.len(), 4 * Report::MAX_BYTES);
    assert_eq!(report.actions.len(), 4);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532
#[test]
fn psi_a_failed_wave_does_not_leave_tickets_or_reports_for_the_next_run() {
    crate::utils::threading::with_search_pool(2, "blastp", |pool| {
        let failed = psi_wave(pool, PSI_QUERIES, |index, _| (index, PSI_RETAINED));
        // One failure stops assignment. The other lane may already be running.
        assert!((1..=2).contains(&failed.len()));
        assert_eq!(failed[0], 0);
        let fresh = psi_wave(pool, 3, |index, _| (index, 0));
        assert_eq!(fresh, [0, 1, 2]);
        Ok(())
    })
    .unwrap();
}

#[test]
fn psi_a_failed_write_stops_before_later_diagnostics_and_convergence() {
    struct Broken;
    impl Write for Broken {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            Err(io::ErrorKind::BrokenPipe.into())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    let mut report = Report {
        psi: true,
        converged: true,
        ..Report::default()
    };
    report.record(Action::Diagnostic, b"before");
    report.record(Action::Output, b"row");
    report.record(Action::Diagnostic, b"after");
    let mut broken = Broken;
    let mut diagnostics = Vec::new();
    let mut outputs = ReportOutputs::single(
        b"6",
        OutputSink::Writer(&mut broken),
        &mut diagnostics,
    );
    assert!(report.replay(&mut outputs).is_err());
    drop(outputs);
    assert_eq!(diagnostics, b"before");
}
