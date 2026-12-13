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
        let rounds = psi_pair(pool, |index, workers| {
            assert!(std::ptr::eq(pool, workers));
            assert_eq!(rayon::current_num_threads(), workers.threads());
            let count = [3, 1][index];
            (0..count)
                .map(|round| {
                    let total = workers.install(|| (0..100).into_par_iter().sum::<i32>());
                    (index, round, total)
                })
                .collect::<Vec<_>>()
        });
        assert_eq!(rounds[0], [(0, 0, 4950), (0, 1, 4950), (0, 2, 4950)]);
        assert_eq!(rounds[1], [(1, 0, 4950)]);
        Ok(())
    })
    .unwrap();
}
