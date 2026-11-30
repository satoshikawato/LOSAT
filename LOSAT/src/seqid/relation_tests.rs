//! Unit tests of `seqid::relation`: what NCBI's scope finds for a reported sequence among the
//! queries of its scope (`QueryIndex`, `ReportedKeys`; line RG-XT item X7-2a-1).

use super::*;
use crate::seqid::accguide::parse_flags;
use crate::seqid::parse::seq_id_from_text;

/// The Seq-id of the FASTA id `text`.
fn id(text: &str) -> ParsedSeqId {
    seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id")
}

/// The keys of a reported sequence whose Seq-align id is the FASTA id `alignment` and whose
/// display id is `display`.
fn reported(alignment: &str, display: Option<&str>) -> ReportedKeys {
    ReportedKeys::of(&id(alignment), display.map(id).as_ref())
}

// Line XT item X7-2a-1: the scope finds a query by the reported id itself before it finds one
// weakly (`x_GetSeqMatch`), several alike are refused, and the description lines ask the
// display id the same way.
#[test]
fn the_scope_finds_a_query_by_its_own_id_before_a_weak_match() {
    let queries = [
        id("gb|AAQ00001.1|"),
        id("gb|AAQ00001.2|"),
        id("ref|NP_000002|"),
        id("lcl|qq"),
        id("emb|AAQ00003.1|NAMEC"),
    ];
    let index = QueryIndex::of_shown(queries.iter().enumerate());
    let found = |text: &str| index.found(&reported(text, None));
    assert_eq!(
        found("gb|AAQ00001.2|"),
        Some(Found::Query {
            item: 1,
            weak: false
        })
    );
    // An accession without a version finds every version of it, weakly.
    assert_eq!(found("gb|AAQ00001|"), Some(Found::Several { weak: true }));
    // A name with an accession finds the name alone and back.
    assert_eq!(
        found("emb||NAMEC"),
        Some(Found::Query {
            item: 4,
            weak: true
        })
    );
    // A local string id in any letter case, by the id itself.
    assert_eq!(
        found("lcl|QQ"),
        Some(Found::Query {
            item: 3,
            weak: false
        })
    );
    // Not the other way: an id with a version does not find a query without one.
    assert_eq!(found("ref|NP_000002.1|"), None);
    assert!(Found::Several { weak: true }.weak());
    assert!(!Found::Later.weak());
    // The display id: its own keys, else its weak ones; the Seq-align id is not asked.
    let display =
        |alignment: &str, display: &str| index.display_found(&reported(alignment, Some(display)));
    assert_eq!(
        display("gi|5", "lcl|qq"),
        Some(Found::Query {
            item: 3,
            weak: false
        })
    );
    assert_eq!(
        display("gi|5", "ref|NP_000002|"),
        Some(Found::Query {
            item: 2,
            weak: false
        })
    );
    assert_eq!(display("lcl|qq", "gi|5"), None);
    assert_eq!(index.display_found(&reported("lcl|qq", None)), None);
}

// The generated ids of queries read without `-parse_deflines` (`lcl|Query_N` in any letter case,
// review 2 of line RG item X7-1, B1, for the spelling) and, in outfmt 5 without the later records,
// the later batches' numbers (probe `b1.bp.q2x.f5`).
#[test]
fn generated_ids_are_found_in_any_case_and_spelled_as_their_records() {
    let generated = [id("lcl|Query_1"), id("lcl|Query_2")];
    let mut index = QueryIndex::of_shown(generated.iter().enumerate());
    index.add_spelling(b"Query_1");
    index.add_spelling(b"Query_2");
    let index = index.with_later(Some(3..5));
    let found = |text: &str| index.found(&reported(text, None));
    assert_eq!(
        found("lcl|query_2"),
        Some(Found::Query {
            item: 1,
            weak: false
        })
    );
    // The later numbers are `3..5`: the next batch's first query is `Query_3`.
    assert_eq!(found("lcl|Query_3"), Some(Found::Later));
    assert_eq!(found("lcl|Query_4"), Some(Found::Later));
    assert_eq!(found("lcl|QUERY_4"), Some(Found::Later));
    assert_eq!(found("lcl|Query_04"), None);
    assert_eq!(found("lcl|Query_5"), None);
    let spells = |text: &str| index.spells(&reported(text, None));
    assert!(spells("lcl|Query_2"));
    assert!(!spells("lcl|query_2"));
    assert!(spells("lcl|Query_4"));
    assert!(!spells("lcl|query_4"));
    assert!(!spells("gi|5"));
    assert_eq!(generated_number(&id("lcl|qUeRy_12")), Some(12));
    assert_eq!(generated_number(&id("lcl|Query_012")), None);
    assert_eq!(generated_number(&id("lcl|Query_")), None);
    assert_eq!(generated_number(&id("gi|12")), None);
    // A scope that takes another's queries numbers them after its own.
    let mut both = QueryIndex::of_shown([(0, &id("lcl|qq"))]);
    both.extend(&index);
    assert_eq!(
        both.found(&reported("lcl|Query_2", None)),
        Some(Found::Query {
            item: 2,
            weak: false
        })
    );
    assert!(both.spells(&reported("lcl|Query_1", None)));
}

#[test]
fn finds_keys_tells_a_weak_find() {
    let mut index = ScopeIndex::default();
    index.add(0, &id("gb|AAQ00001.1|"));
    let keys = reported("gb|AAQ00001|", None);
    assert_eq!(index.finds_keys(&keys.own, &keys.weak), (vec![0], true));
    let keys = reported("gb|AAQ00001.1|", None);
    assert_eq!(index.finds_keys(&keys.own, &keys.weak), (vec![0], false));
    assert_eq!(index.finds(&id("gb|AAQ00001|")), [0]);
    assert_eq!(index.finds_keys(&[], &[]), (vec![], true));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1356-1394
// Review 1 of line XT item X7-2a-1, B1: the weak keys are a superset of NCBI's weak match (the
// release of a name: `sp|` sets one, `gb||NAMEA_HUMAN` has none, and `x_FindMatchByName` does not
// match them), so only a find by the id itself is sure (`QueryIndex::surely_finds`, which the
// prefetch's hide and leave-out ask), one query or several alike.
#[test]
fn only_a_find_by_the_id_itself_is_sure() {
    let queries = [
        id("gb||NAMEA_HUMAN"),
        id("sp|P0C001|NAMEB_HUMAN"),
        id("lcl|dup"),
        id("lcl|DUP"),
        id("gb|AAQ00001.1|"),
    ];
    let index = QueryIndex::of_shown(queries.iter().enumerate());
    let superset = reported("sp|P0C000|NAMEA_HUMAN", None);
    assert_eq!(
        index.found(&superset),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    assert!(!index.surely_finds(&superset));
    // A weak find that NCBI makes too is not sure either (an accession without a version).
    assert!(!index.surely_finds(&reported("gb|AAQ00001|", None)));
    assert!(index.surely_finds(&reported("sp|P0C001|NAMEB_HUMAN", None)));
    let several = reported("lcl|Dup", None);
    assert_eq!(index.found(&several), Some(Found::Several { weak: false }));
    assert!(index.surely_finds(&several));
    assert!(!index.surely_finds(&reported("gb|AAQ00009.1|", None)));
}
