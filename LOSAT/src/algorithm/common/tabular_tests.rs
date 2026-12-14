use super::*;

/// A subject's values with the definition lines `all_ids` and the failure `failed`.
fn values<'a>(all_ids: Vec<DeflineIds>, failed: Option<FailedValues<'a>>) -> SubjectValues<'a> {
    SubjectValues {
        id: Cow::Borrowed(b"gb|X1.1|"),
        accession: Cow::Borrowed(b"X1"),
        accession_version: Cow::Borrowed(b"X1.1"),
        gi: 0,
        all_ids,
        titles: None,
        length: 100,
        taxonomy: Cow::Owned(TabularTaxonomy::default()),
        failed,
        index: 0,
    }
}

fn line(lineless: bool) -> DeflineIds {
    DeflineIds {
        id: b"gb|X1.1|".to_vec(),
        gi: 0,
        accession: b"X1".to_vec(),
        lineless,
    }
}

#[test]
fn every_lookup_is_found_without_a_failure_or_a_lineless_line() {
    assert!(values(Vec::new(), None).finds_every_lookup());
    assert!(values(vec![line(false), line(false)], None).finds_every_lookup());
    // A definition line without a Seq-id stops a row at `sallacc`.
    assert!(!values(vec![line(false), line(true)], None).finds_every_lookup());
    // An id that fails (`SetSubjectId` throws).
    let failed = FailedValues {
        align_id: [Cow::Borrowed(b"Subject_1"), Cow::Borrowed(b"Subject_1")],
        subject_id: true,
        all_ids: false,
        thrown: None,
        empty_handle: false,
    };
    assert!(!values(vec![line(false)], Some(failed)).finds_every_lookup());
}
