//! The rows of an XML2/JSON object's Seq-aligns as numbers (`AlignRows`).

use super::*;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::table::named;
use crate::report::serial::asn_types::{read_document, Value};

/// A Seq-align of the segments `segs` (in the archive's text).
fn align(segs: &str) -> Value {
    let text = format!("Seq-align ::= {{ type partial, dim 2, segs {segs} }}");
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
}

/// The Dense-seg of a query and a subject.
fn denseg(query: &str, subject: &str) -> String {
    format!(
        "denseg {{ dim 2, numseg 1, ids {{ local str \"{query}\", local str \"{subject}\" }}, \
         starts {{ 0, 0 }}, lens {{ 5 }} }}"
    )
}

/// The Std-segs of the rows `rows`: a row without a Seq-id is a `null` location.
fn std_segs(rows: &[[Option<&str>; 2]]) -> String {
    let loc = |id: &Option<&str>| match id {
        Some(id) => format!("int {{ from 0, to 4, id local str \"{id}\" }}"),
        None => "null NULL".to_string(),
    };
    let segs: Vec<String> = (rows.iter())
        .map(|[query, subject]| format!("{{ dim 2, loc {{ {}, {} }} }}", loc(query), loc(subject)))
        .collect();
    format!("std {{ {} }}", segs.join(", "))
}

/// The text of the local id `id`.
fn name(id: &ParsedSeqId) -> String {
    match id {
        ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(text)) => {
            String::from_utf8(text.clone()).unwrap()
        }
        other => panic!("{other:?}"),
    }
}

/// What the rows of `sets` give, each `None` where a Seq-id does not read.
struct Read {
    /// The Seq-ids by their numbers.
    ids: Vec<String>,
    /// [`AlignRows::whole_kept`] of each set.
    whole: Vec<Option<Vec<[Option<String>; 2]>>>,
    /// [`AlignRows::prefetch_id`] of each Seq-align, by the number of its Seq-id.
    prefetch: Vec<Option<u32>>,
    /// [`AlignRows::report_rows`] of each set.
    report: Vec<Vec<[Option<String>; 2]>>,
    /// [`AlignRows::push_lookups`] of each set.
    lookups: Vec<Vec<String>>,
    split: bool,
}

fn read(sets: &[&[Value]], cut: u32, ungapped: bool) -> Read {
    let sets: Vec<Vec<V<'_>>> = (sets.iter())
        .map(|set| set.iter().map(|v| V::new(named::SEQ_ALIGN, v)).collect())
        .collect();
    let mut table = Handles::default();
    let mut rows = AlignRows::default();
    rows.add_sets(
        sets.iter().map(Vec::as_slice),
        &[],
        (cut, ungapped),
        &mut table,
    );
    for (number, id) in rows.entries() {
        assert_eq!(table.number(id), (number, false));
    }
    let named = |number: u32| rows.id(number).map(name);
    Read {
        ids: rows.entries().map(|(_, id)| name(id)).collect(),
        whole: (0..sets.len())
            .map(|set| {
                Some(
                    rows.whole_kept(set)?
                        .iter()
                        .map(|row| row.map(named))
                        .collect(),
                )
            })
            .collect(),
        prefetch: (0..sets.iter().map(Vec::len).sum::<usize>())
            .map(|align| {
                let id = rows.prefetch_id(align)?;
                (rows.entries().find(|(_, noted)| std::ptr::eq(*noted, id)))
                    .map(|(number, _)| number)
            })
            .collect(),
        report: (0..sets.len())
            .map(|set| {
                (rows.report_rows(set).iter())
                    .map(|row| row.map(named))
                    .collect()
            })
            .collect(),
        lookups: (0..sets.len())
            .map(|set| {
                let mut out = Vec::new();
                rows.push_lookups(set, &mut out);
                for &(number, id) in &out {
                    assert_eq!(number.and_then(|number| rows.id(number)), Some(id));
                }
                out.into_iter().map(|(_, id)| name(id)).collect()
            })
            .collect(),
        split: rows.split.is_some(),
    }
}

/// The prefetch's Seq-ids are the subjects' of the Seq-aligns as the archive holds them, over
/// the sets, those that the pruning cuts too, equal ones by the reference first noted.
#[test]
fn the_prefetch_ids_are_one_reference_per_seq_id() {
    let std = align(&std_segs(&[[Some("q"), Some("s")], [Some("q"), Some("u")]]));
    let [t, s] = ["t", "s"].map(|subject| align(&denseg("q", subject)));
    let sets: [&[Value]; 3] = [&[t.clone(), std, s], &[], &[t]];
    for ungapped in [false, true] {
        let rows = read(&sets, 1, ungapped);
        let ids: Vec<Option<&str>> = (rows.prefetch.iter())
            .map(|number| Some(rows.ids[(*number)? as usize].as_str()))
            .collect();
        assert_eq!(ids, ["t", "s", "s", "t"].map(Some), "ungapped {ungapped}");
        assert_eq!(rows.prefetch[0], rows.prefetch[3]);
        assert_eq!(rows.prefetch[1], rows.prefetch[2]);
    }
}

/// The report's rows are those that `read_set` reads of each set, the ones that the pruning cuts
/// too: a Seq-align of several Std-segs one row per segment in an ungapped search.
#[test]
fn the_report_rows_are_those_of_read_set() {
    let two = align(&std_segs(&[[Some("q"), Some("s")], [Some("q"), None]]));
    let one = align(&denseg("q", "t"));
    let sets: [&[Value]; 3] = [&[one.clone(), two.clone()], &[], &[two, one]];
    for ungapped in [false, true] {
        let rows = read(&sets, 1, ungapped);
        assert_eq!(rows.split, ungapped);
        for (set, report) in sets.iter().zip(&rows.report) {
            let set: Vec<V<'_>> = (set.iter())
                .map(|value| V::new(named::SEQ_ALIGN, value))
                .collect();
            let expected: Vec<[Option<String>; 2]> =
                (crate::report::serial::seqalign_read::read_set(&set, ungapped).iter())
                    .map(|align| [0, 1].map(|side| align.seq_id(side).ok().map(name)))
                    .collect();
            assert_eq!(report, &expected, "ungapped {ungapped}");
        }
    }
}

/// A row of two Seq-ids that read.
fn row(query: &str, subject: &str) -> [Option<String>; 2] {
    [Some(query.to_string()), Some(subject.to_string())]
}

#[test]
fn the_rows_are_numbered_in_the_order_of_the_reports_lookups() {
    let first = [
        align(&denseg("q1", "s1")),
        align(&denseg("q1", "s1")),
        align(&denseg("q1", "s2")),
    ];
    let second = [align(&denseg("q2", "s1"))];
    let read = read(&[&first, &[], &second], 10, false);
    assert_eq!(read.ids, ["s1", "q1", "s2", "q2"]);
    assert_eq!(
        read.whole,
        [
            Some(vec![row("q1", "s1"), row("q1", "s1"), row("q1", "s2")]),
            Some(Vec::new()),
            Some(vec![row("q2", "s1")]),
        ]
    );
    let lookups: [&[&str]; 3] = [&["s1", "q1", "s2"], &[], &["s1", "q2"]];
    assert_eq!(read.lookups, lookups);
    assert!(!read.split);
}

/// A `disc` Seq-align is one row, of its first Seq-align that has one, and counts as one subject
/// of the pruning.
#[test]
fn a_disc_seq_align_is_one_row_and_one_subject() {
    let disc = format!(
        "disc {{ {{ type partial, dim 2, segs {} }}, {{ type partial, dim 2, segs {} }} }}",
        denseg("q1", "s1"),
        denseg("q1", "s1")
    );
    let set = [
        align(&disc),
        align(&denseg("q1", "s2")),
        align(&denseg("q1", "s3")),
    ];
    for ungapped in [false, true] {
        let read = read(&[&set], 2, ungapped);
        assert_eq!(read.whole, [Some(vec![row("q1", "s1"), row("q1", "s2")])]);
        assert_eq!(read.lookups, [["s1", "q1", "s2"]]);
        // The rows that the pruning cuts are numbered too: the scope's finds ask them.
        assert_eq!(read.ids, ["s1", "q1", "s2", "s3"]);
        assert!(!read.split);
    }
}

/// An ungapped search's Std-segs are a row each of the report, whose cut counts Seq-aligns; the
/// replay's row is the Seq-align's.
#[test]
fn the_std_segs_of_an_ungapped_search_are_rows_of_the_report_alone() {
    let set = [
        align(&std_segs(&[
            [Some("q1"), Some("s1")],
            [Some("q1"), Some("s9")],
            [Some("q1"), Some("s1")],
        ])),
        align(&denseg("q1", "s2")),
        align(&denseg("q1", "s3")),
    ];
    let whole = [Some(vec![row("q1", "s1"), row("q1", "s2")])];
    let ungapped = read(&[&set], 2, true);
    assert!(ungapped.split);
    assert_eq!(ungapped.whole, whole);
    assert_eq!(ungapped.lookups, [["s1", "q1", "s9", "s1", "s2"]]);
    assert_eq!(ungapped.ids, ["s1", "q1", "s9", "s2", "s3"]);
    let gapped = read(&[&set], 2, false);
    assert!(!gapped.split);
    assert_eq!(gapped.whole, whole);
    assert_eq!(gapped.lookups, [["s1", "q1", "s2"]]);
}

/// A Seq-id that does not read keeps its row (`NO_ID`): the replay ends there, the report's
/// lookups go on after it.
#[test]
fn a_seq_id_that_does_not_read_keeps_its_row() {
    let set = [
        align(&denseg("q1", "s1")),
        align(&std_segs(&[[None, Some("s1")]])),
        align(&denseg("q1", "s2")),
    ];
    let read_query = read(&[&set], 10, false);
    let unread = [None, Some("s1".to_string())];
    assert_eq!(
        read_query.whole,
        [Some(vec![row("q1", "s1"), unread, row("q1", "s2")])]
    );
    assert_eq!(read_query.lookups, [["s1", "q1", "s2"]]);
    // One segment of a split Seq-align: the Seq-align itself reads the other segment's.
    let segment = [align(&std_segs(&[
        [Some("q1"), None],
        [Some("q1"), Some("s1")],
    ]))];
    let split = read(&[&segment], 10, true);
    assert!(split.split);
    assert_eq!(split.whole, [Some(vec![row("q1", "s1")])]);
    assert_eq!(split.lookups, [["q1", "s1"]]);
}

/// The pruning throws at a subject that does not read before its cut, not after it: no row of
/// the replay then, and the report's lookups are every row's.
#[test]
fn the_pruning_that_throws_keeps_no_row_of_the_replay() {
    let set = [
        align(&denseg("q1", "s1")),
        align(&std_segs(&[[Some("q1"), None]])),
        align(&denseg("q1", "s2")),
    ];
    let other = [align(&denseg("q2", "s3"))];
    let thrown = read(&[&set, &other], 10, false);
    assert_eq!(thrown.whole, [None, Some(vec![row("q2", "s3")])]);
    let lookups: [&[&str]; 2] = [&["s1", "q1", "s2"], &["s3", "q2"]];
    assert_eq!(thrown.lookups, lookups);
    let before = [
        align(&denseg("q1", "s1")),
        align(&denseg("q1", "s2")),
        align(&std_segs(&[[Some("q1"), None]])),
    ];
    let cut = read(&[&before], 1, false);
    assert_eq!(cut.whole, [Some(vec![row("q1", "s1")])]);
    assert_eq!(cut.lookups, [["s1", "q1"]]);
}
