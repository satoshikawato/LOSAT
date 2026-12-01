use super::*;

fn id(text: &[u8]) -> ParsedSeqId {
    crate::seqid::parse::parse_ids(text, 0, &mut |_| {}).unwrap()[0]
        .clone()
        .unwrap()
}

fn not_covered(error: &anyhow::Error) -> Option<(super::super::refusals::FormatsName, &str)> {
    match error.downcast_ref::<Refusal>() {
        Some(Refusal::NotCovered { format, what }) => Some((*format, what.as_str())),
        _ => None,
    }
}

#[test]
fn a_tabular_refusal_of_the_shared_readers_is_the_organism_reports() {
    let error = in_family(refused_in(
        super::super::refusals::TABULAR_FORMATS,
        "a form",
    ));
    assert_eq!(not_covered(&error), Some((ORGANISM_FORMAT, "a form")));
    // Another refusal and any other error stay as they are.
    let error = in_family(Refusal::Prefetch.into());
    assert!(matches!(
        error.downcast_ref::<Refusal>(),
        Some(Refusal::Prefetch)
    ));
    let error = in_family(anyhow::anyhow!("an error"));
    assert_eq!(error.to_string(), "an error");
}

#[test]
fn the_skips_are_checked_against_ncbis_match_of_the_seq_align_ids() {
    let (a, b, a2) = (id(b"lcl|a"), id(b"lcl|b"), id(b"lcl|a"));
    // One id per subject, ids of two subjects that do not match: LOSAT skips as NCBI.
    check_skips(&[(&a, 0), (&b, 1)], &[]).unwrap();
    // Two ids of one subject that do not match: NCBI takes both HSPs, LOSAT one.
    let error = check_skips(&[(&a, 0), (&b, 0)], &[]).unwrap_err();
    assert_eq!(
        not_covered(&error).map(|(format, _)| format),
        Some(ORGANISM_FORMAT)
    );
    // Matching ids of two subjects without parsed Seq-ids: NCBI skips, LOSAT does not.
    let error = check_skips(&[(&a, 0), (&a2, 1)], &[]).unwrap_err();
    assert_eq!(
        not_covered(&error).map(|(format, _)| format),
        Some(ORGANISM_FORMAT)
    );
}

#[test]
fn a_stop_of_ncbis_serial_reads_ends_the_report_and_an_undecided_one_is_refused() {
    let unassigned = Stop::Unassigned {
        type_name: "Score",
        member: "id",
    };
    assert!(matches!(
        report_stop(unassigned),
        Ok(Stop::Unassigned { .. })
    ));
    let error = report_stop(Stop::NullPointer("a null Seq-id")).unwrap_err();
    assert!(matches!(
        error.downcast_ref::<Refusal>(),
        Some(Refusal::Undecided(_))
    ));
}
