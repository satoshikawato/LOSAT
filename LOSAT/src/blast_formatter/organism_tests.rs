use super::*;
use crate::blast_formatter::refusals::Refusal;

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
fn the_shared_readers_refuse_in_the_organism_report_s_name() {
    use super::super::refusals::{formats_of, SAM_FORMAT};
    use crate::blastinput::app::output_format;
    assert_eq!(formats_of(output_format::TAX_FORMAT), ORGANISM_FORMAT);
    assert_eq!(formats_of(output_format::SAM), SAM_FORMAT);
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
    // The same where the plan has the previous HSP of each HSP that NCBI takes.
    check_taken(&[(0, 1), (1, 0)], &[]).unwrap();
    let error = check_taken(&[(0, 1), (1, 1)], &[]).unwrap_err();
    assert!(format!("{error:#}").contains(ONE_TAKEN_AS_TWO));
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
