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

// Line XT item X7-2b (decision XT-X7-2b-2): the exact rule of a weak pair, which a writer of the
// found query asks; the weak keys are a superset of it (review 1 of X7-2a-1, B1).
#[test]
fn a_weak_pair_holds_only_where_ncbi_takes_it() {
    let holds = |reported: &str, query: &str| weak_match_holds(&id(reported), &id(query));
    // By the accession: a version-less accession takes every version, in any letter case.
    assert!(holds("gb|FFF00040|", "gb|FFF00040.1|"));
    assert!(holds("gb|fff00040|", "emb|FFF00040.2|"));
    assert!(!holds("gb|FFF00040.2|", "gb|FFF00040.1|"));
    // By the name: the release of a `sp|` id is on the query's `sp|` id too (rows
    // db.id.blastp.weak.q.name / .alone, NCBI 2.17.0).
    assert!(holds("sp|P00041.1|NAMEW", "sp||NAMEW"));
    assert!(holds("sp||NAMEX", "sp|P00045.1|NAMEX"));
    // ... but not on a GenBank id: the keys find it, NCBI does not (superset only).
    assert!(!holds("sp|P0C000|NAMEA_HUMAN", "gb||NAMEA_HUMAN"));
    let both = ReportedKeys::of(&id("sp|P0C000|NAMEA_HUMAN"), None);
    let mut index = QueryIndex::default();
    index.add(0, &id("gb||NAMEA_HUMAN"));
    assert_eq!(
        index.found(&both),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    // A reported id without a release takes the name of any query's id; two accessions never.
    assert!(holds("gb||NAMEQ", "gb|AAQ00001.1|NAMEQ"));
    assert!(!holds("gb|AAQ00002.1|NAMEQ", "gb|AAQ00001.1|NAMEQ"));
    // A `pir` accession alone takes a name alone where it does not pack; one that packs is not
    // sure (NCBI may skip that lookup).
    assert!(holds("pir|PIRW1|", "pir||PIRW1"));
    assert!(!holds("pir|AB12|", "pir||AB12"));
    // A `tr|` id's release (unreviewed) is not a `sp|` id's (reviewed).
    assert!(!holds("tr|Q00041.1|NAMEW", "sp||NAMEW"));
    // The own id holds (an exact find); a local or generated id is never a weak pair.
    assert!(holds("gb|FFF00040.1|", "gb|FFF00040.1|"));
    assert!(!holds("lcl|NAMEW", "sp||NAMEW"));
    assert!(!holds("lcl|Query_1", "lcl|Query_1"));
}
