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
    assert_eq!(
        replayed.bytes,
        b"q1\ts1\nwarn\nq1\ts2\n\nSearch has CONVERGED!\n"
    );
    assert!(matches!(
        &replayed.actions[..],
        [
            (Action::Output, 6),
            (Action::FlushOutput, 6),
            (Action::Diagnostic, 11),
            (Action::FlushDiagnostic, 11),
            (Action::Output, 17),
            (Action::FlushOutput, 17),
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
