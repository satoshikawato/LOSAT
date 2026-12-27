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
    check_skips(&[(&a, 0), (&b, 1)], &[], |_| false).unwrap();
    // Two ids of one subject that do not match: NCBI takes both HSPs, LOSAT one.
    let error = check_skips(&[(&a, 0), (&b, 0)], &[], |_| false).unwrap_err();
    assert_eq!(
        not_covered(&error).map(|(format, _)| format),
        Some(ORGANISM_FORMAT)
    );
    // Matching ids of two subjects without parsed Seq-ids: NCBI skips, LOSAT does not.
    let error = check_skips(&[(&a, 0), (&a2, 1)], &[], |_| false).unwrap_err();
    assert_eq!(
        not_covered(&error).map(|(format, _)| format),
        Some(ORGANISM_FORMAT)
    );
}

/// Subjects that no report takes as its last one (Bioseqs of taxid 0, whose lookup throws) skip
/// nothing, so their matching ids are no refusal; with a subject that can be taken they are
/// (NCBI 2.17.0: `gb|AB000013.1|` and `gb|AB000013|` as two `-subject` Bioseqs).
#[test]
fn two_subjects_that_are_never_taken_are_not_checked() {
    let (a, b) = (id(b"gb|AB000013.1|"), id(b"gb|AB000013|"));
    assert!(compare(&a, &b) == Sic::Yes);
    let pairs = [(&a, 0), (&b, 1)];
    check_skips(&pairs, &[], |_| true).unwrap();
    for taken in [0, 1] {
        let error = check_skips(&pairs, &[], |s| s != taken).unwrap_err();
        assert!(not_covered(&error).is_some());
    }
    // Two ids of one subject are checked whatever the subject.
    let c = id(b"lcl|c");
    assert!(check_skips(&[(&a, 0), (&c, 0)], &[], |_| true).is_err());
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
