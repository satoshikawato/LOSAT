use super::*;
use crate::seqid::model::TextseqId;

fn id(kind: u8, acc: &str, version: i32) -> ParsedSeqId {
    let text = TextseqId {
        accession: Some(acc.as_bytes().to_vec()),
        version: Some(version),
        name: None,
        release: None,
    };
    match kind {
        b'g' => ParsedSeqId::Genbank(text),
        b'e' => ParsedSeqId::Embl(text),
        _ => ParsedSeqId::Ddbj(text),
    }
}

fn shown(family: &FamilyRun, id: &ParsedSeqId) -> String {
    let mut out = Vec::new();
    crate::seqid::label::fasta(&family.handle_id(id), &mut out);
    String::from_utf8(out).unwrap()
}

#[test]
fn the_first_handle_of_a_family_gives_its_type() {
    let mut family = FamilyRun::default();
    family.make_handle(&id(b'g', "AB000011", 1));
    family.make_handle(&id(b'e', "AB000014", 1));
    assert!(family.retypes());
    assert_eq!(shown(&family, &id(b'e', "AB000014", 1)), "gb|AB000014.1|");
    assert_eq!(shown(&family, &id(b'd', "AB000015", 1)), "gb|AB000015.1|");
    assert_eq!(shown(&family, &id(b'g', "AB000011", 1)), "gb|AB000011.1|");
}

#[test]
fn a_family_is_prefix_digits_and_version() {
    let mut family = FamilyRun::default();
    family.make_handle(&id(b'g', "AB000011", 1));
    // another version, digit count and prefix are other records
    for other in [
        id(b'e', "AB000011", 2),
        id(b'e', "AB0000111", 1),
        id(b'e', "AC000011", 1),
    ] {
        family.make_handle(&other);
        assert!(!family.retypes());
        assert_eq!(&*family.handle_id(&other), &other);
    }
    family.make_handle(&id(b'e', "ab000099", 1));
    assert!(family.retypes());
}

#[test]
fn an_unmixed_run_prints_its_own_ids() {
    let mut family = FamilyRun::default();
    family.make_handles([&id(b'e', "AB000011", 1), &id(b'e', "AB000012", 1)]);
    assert!(!family.retypes());
    let own = id(b'e', "AB000012", 1);
    assert!(matches!(family.handle_id(&own), Cow::Borrowed(_)));
}

#[test]
fn keep_holds_the_families_of_held_loads() {
    let mut family = FamilyRun::default();
    // A query's handle of one family, a load of another, each first of its family.
    family.make_handle(&id(b'g', "AB000011", 1));
    family.load([&id(b'g', "XY000014", 1)]);
    family.make_handle(&id(b'e', "XY000015", 1));
    assert!(family.retypes());
    let loaded = loader_handle(&id(b'g', "XY000014", 1));
    family.keep(|handle| Some(handle) == loaded);
    family.make_handle(&id(b'e', "AB000012", 1));
    // the family of AB000011 is gone with the query: its next handle makes a new record
    assert_eq!(shown(&family, &id(b'g', "AB000011", 1)), "emb|AB000011.1|");
    // the family of XY000014 stays with the loader's handle
    assert_eq!(shown(&family, &id(b'd', "XY000016", 1)), "gb|XY000016.1|");
}

#[test]
fn a_state_carries_held_families_to_the_next_batch() {
    let q = [vec![id(b'g', "AB000011", 1)], vec![id(b'e', "AB000012", 1)]];
    let query_ids = |i: usize| q.get(i).map(Vec::as_slice);
    let batches = [
        BatchFill {
            queries: 0..1,
            hits: Vec::new(),
            prefetch: true,
        },
        BatchFill {
            queries: 1..2,
            hits: Vec::new(),
            prefetch: true,
        },
    ];
    // Nothing loaded: the record of batch 1 dies at the reset, q2 prints its own type.
    let mut state = FamilyState::default();
    assert!(state
        .plan(&query_ids, None, &batches, &mut |_, _| true)
        .is_none());
    // One call: under `-subject` the scope is never reset, q2 prints gb.
    let mut state = FamilyState::default();
    let plan = state
        .plan(&query_ids, Some(&[]), &batches, &mut |_, _| false)
        .unwrap();
    assert_eq!(plan.query_id(1), Some(&b"gb|AB000012.1|"[..]));
    assert_eq!(plan.query_id(0), None);
    assert!(plan.run_for(0).is_none() && plan.run_for(1).is_some());
}

#[test]
fn kinds_tell_the_three_types() {
    let none = Kinds::of_all([&ParsedSeqId::Gi(5)]);
    assert_eq!(none, Kinds::default());
    let two = Kinds::of_all([&id(b'g', "AB000011", 1), &id(b'd', "AB000013", 1)]);
    assert_eq!(two, Kinds(5));
}

fn subject(id: ParsedSeqId) -> crate::report::db_subject::ParsedSubject {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    crate::report::db_subject::ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(Vec::new()),
            ids: vec![id],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
}

/// Item 6g, probe k13 (NCBI 2.17.0, `PRE_FETCH_SEQS_LIMIT=0`, `BATCH_SIZE=1`): without the
/// prefetch a row that reads no subject (`qseqid evalue`) loads nothing, so batch 2's query
/// prints its own type; a row that reads it (`qseqid sseqid`) loads the EMBL record, which the
/// loader holds across the reset.
#[test]
fn without_the_prefetch_only_reading_rows_load_their_subject() {
    let q = [vec![], vec![id(b'g', "AB000014", 1)]];
    let query_ids = |i: usize| q.get(i).map(Vec::as_slice);
    let hit = subject(id(b'e', "AB000014", 1));
    let plan = |reads: bool| {
        let batches = [
            BatchFill {
                queries: 0..1,
                hits: vec![(&hit, reads)],
                prefetch: false,
            },
            BatchFill {
                queries: 1..2,
                hits: Vec::new(),
                prefetch: false,
            },
        ];
        FamilyState::default().plan(&query_ids, None, &batches, &mut |_, _| true)
    };
    assert!(plan(false).is_none());
    assert_eq!(
        plan(true).unwrap().query_id(1),
        Some(&b"emb|AB000014.1|"[..])
    );
}
