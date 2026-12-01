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
    // The later numbers are `3..5`: the next batch's first query is `Query_3`, which NCBI's scope
    // does not hold yet at a batch's prefetch: not a sure find (review 2 of line XT item X7-2a-1,
    // N1).
    assert_eq!(found("lcl|Query_3"), Some(Found::Later));
    assert!(!index.surely_finds(&reported("lcl|Query_3", None)));
    assert!(index.surely_finds(&reported("lcl|Query_2", None)));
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
    assert_eq!(
        index.finds_keys(&keys.own, &keys.weak),
        (Some(Finds::One(0)), true)
    );
    let keys = reported("gb|AAQ00001.1|", None);
    assert_eq!(
        index.finds_keys(&keys.own, &keys.weak),
        (Some(Finds::One(0)), false)
    );
    assert_eq!(index.finds(&id("gb|AAQ00001|")), Some(Finds::One(0)));
    assert_eq!(index.finds_keys(&[], &[]), (None, true));
}

// Review 1 of line XT item X7-2a-1, S2: a key holds one Bioseq or a mark of several, and a lookup
// by several keys still tells one Bioseq from several as the Bioseqs of all its keys do.
#[test]
fn a_key_holds_one_bioseq_or_a_mark_of_several() {
    let mut index = ScopeIndex::default();
    // Two ids of one Bioseq with one key: that Bioseq.
    index.add(0, &id("lcl|qq"));
    index.add(0, &id("lcl|QQ"));
    assert_eq!(index.finds(&id("lcl|Qq")), Some(Finds::One(0)));
    // One key of two Bioseqs.
    index.add(1, &id("lcl|qq"));
    assert_eq!(index.finds(&id("lcl|qq")), Some(Finds::Several));
    // Two weak keys of one id: one Bioseq that both find is one, a Bioseq for each several.
    index.add(2, &id("gb|AAQ00001.1|"));
    index.add(2, &id("gb||NAMEZ"));
    assert_eq!(index.finds(&id("gb|AAQ00001|NAMEZ")), Some(Finds::One(2)));
    index.add(3, &id("gb||NAMEY"));
    index.add(4, &id("gb|AAQ00002.1|"));
    assert_eq!(index.finds(&id("gb|AAQ00002|NAMEY")), Some(Finds::Several));
    // Another index's Bioseqs, numbered after these: a mark of several stays one.
    let mut both = ScopeIndex::default();
    both.add(0, &id("lcl|first"));
    both.extend(&index, 1);
    assert_eq!(both.finds(&id("lcl|first")), Some(Finds::One(0)));
    assert_eq!(both.finds(&id("lcl|qq")), Some(Finds::Several));
    assert_eq!(both.finds(&id("gb|AAQ00002.1|")), Some(Finds::One(5)));
    both.add(5, &id("lcl|first"));
    assert_eq!(both.finds(&id("lcl|first")), Some(Finds::Several));
}

// Review 1 of line XT item X7-2a-1, N3: the weak rules of DESIGN section 9 that the first test
// does not ask (a name with an accession finds the name alone; the display id weakly).
#[test]
fn a_name_with_an_accession_and_a_display_id_find_weakly() {
    let queries = [id("gb||NAMEA"), id("ref|NP_000002.1|")];
    let index = QueryIndex::of_shown(queries.iter().enumerate());
    assert_eq!(
        index.found(&reported("gb|AAA00007.1|NAMEA", None)),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    assert_eq!(
        index.display_found(&reported("gi|5", Some("ref|NP_000002|"))),
        Some(Found::Query {
            item: 1,
            weak: true
        })
    );
    assert_eq!(
        index.display_found(&reported("gi|5", Some("ref|NP_000002.2|"))),
        None
    );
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

/// The first own key (`scope_keys`) of the FASTA id `text`.
fn own_key(text: &str) -> u64 {
    let mut keys = Vec::new();
    scope_keys(&id(text), &mut keys);
    keys[0]
}

// Review 2 of line XT item X7-2a-1, S1: a scope's keys settle into a sorted part that holds what
// each key holds in the fewest bytes, and every answer stays, whichever part holds a key: one
// Bioseq or several, the first, an index taken after another's.
#[test]
fn settled_keys_keep_every_answer() {
    let ids: Vec<ParsedSeqId> = (0..301).map(|n| id(&format!("lcl|q{n}"))).collect();
    let probes = [
        "lcl|q0",
        "lcl|Q5",
        "lcl|q127",
        "lcl|q128",
        "lcl|q299",
        "lcl|q300",
        "lcl|dup",
        "gb|AAQ00001|",
        "gb||NAMEA",
        "gb|AAQ00009.1|NAMEB",
        "sp|P0C001|NAMEC_HUMAN",
    ];
    let answers = |index: &ScopeIndex| probes.map(|text| index.finds(&id(text)));
    // Every key with what it holds, sorted (review 3 of line XT item X7-2a-1, N2: a settle that
    // drops the sorted keys after the last open one changes them, whatever the probes ask).
    let entries = |index: &ScopeIndex| {
        let mut entries: Vec<_> = index.entries().collect();
        entries.sort_unstable();
        entries
    };
    let mut index = ScopeIndex::default();
    for (item, id) in ids.iter().enumerate().take(100) {
        index.add(item, id);
    }
    index.add(5, &id("gb|AAQ00001.1|NAMEA"));
    index.add(7, &id("lcl|dup"));
    let (open, before) = (answers(&index), entries(&index));
    index.settle();
    // Held numbers below 256 (Bioseqs below 128) take one byte.
    assert!(index.open.is_empty());
    assert_eq!(index.width, 1);
    assert_eq!(answers(&index), open);
    assert_eq!(entries(&index), before);
    // A sorted key that a later Bioseq has holds several; its first stays.
    index.add(100, &id("lcl|DUP"));
    assert_eq!(index.finds(&id("lcl|dup")), Some(Finds::Several));
    assert_eq!(index.first_holder(own_key("lcl|dup")), Some(7));
    // Bioseqs up to 299 open beside the sorted ones, settled with two bytes each.
    for (item, id) in ids.iter().enumerate().take(300).skip(100) {
        index.add(item, id);
    }
    index.add(200, &id("gb||NAMEB"));
    index.add(250, &id("sp|P0C001|NAMEC_HUMAN"));
    let open = answers(&index);
    assert_eq!(
        open[2..6],
        [
            Some(Finds::One(127)),
            Some(Finds::One(128)),
            Some(Finds::One(299)),
            None
        ]
    );
    let before = entries(&index);
    index.settle();
    assert!(index.open.is_empty());
    assert_eq!(index.width, 2);
    assert_eq!(answers(&index), open);
    assert_eq!(entries(&index), before);
    assert_eq!(index.first_holder(own_key("lcl|dup")), Some(7));
    assert!(index.holds(own_key("lcl|q299")));
    // Fewer open keys than an eighth of the sorted ones stay open.
    index.add(300, &ids[300]);
    index.add(301, &ids[0]);
    let before = entries(&index);
    index.settle();
    assert!(!index.open.is_empty());
    assert_eq!(entries(&index), before);
    assert_eq!(index.finds(&id("lcl|q300")), Some(Finds::One(300)));
    assert_eq!(index.finds(&id("lcl|q0")), Some(Finds::Several));
    assert_eq!(index.first_holder(own_key("lcl|q0")), Some(0));
    // Another index's Bioseqs from both its parts, numbered after these.
    let mut both = ScopeIndex::default();
    both.add(0, &id("lcl|first"));
    both.extend(&index, 1);
    let found = |index: &ScopeIndex| {
        ["lcl|first", "lcl|q299", "lcl|q300", "lcl|q0", "lcl|dup"]
            .map(|text| index.finds(&id(text)))
    };
    let expected = [
        Some(Finds::One(0)),
        Some(Finds::One(300)),
        Some(Finds::One(301)),
        Some(Finds::Several),
        Some(Finds::Several),
    ];
    assert_eq!(found(&both), expected);
    let before = entries(&both);
    both.settle();
    assert_eq!(found(&both), expected);
    assert_eq!(entries(&both), before);
}

// Review 4 of line XT item X7-2a-1, N3: a finished scope (`QueryIndex::finish`) keeps every key of
// both parts of its store (settled and open), sorted, once each, and finds a query where the index
// found one or several, by the id itself or weakly as there ([`Found::Unnumbered`]).
#[test]
fn a_finished_scope_finds_every_query_of_its_index() {
    // The queries' ids, which find them by the id itself; the even ones' accessions without a
    // version find them weakly.
    let own: Vec<String> = (0..300)
        .map(|n| match n % 2 {
            0 => format!("gb|AAQ{n:05}.1|"),
            _ => format!("lcl|q{n}"),
        })
        .collect();
    let ids: Vec<ParsedSeqId> = own.iter().map(|text| id(text)).collect();
    let weak: Vec<String> = (0..300)
        .step_by(2)
        .map(|n| format!("gb|AAQ{n:05}|"))
        .collect();
    let unheld = ["gb|AAQ99999.1|", "gb|AAQ99999|", "lcl|q300", "lcl|q0"];
    let mut index = QueryIndex::default();
    for (item, id) in ids.iter().enumerate().take(150) {
        index.add(item, id);
    }
    index.settle();
    for (item, id) in ids.iter().enumerate().skip(150) {
        index.add(item, id);
    }
    assert!(!index.shown.sorted.is_empty() && !index.shown.open.is_empty());
    let count = index.key_count();
    let expected = |text: &str| {
        let found = index.found(&reported(text, None));
        found.map(|found| Found::Unnumbered { weak: found.weak() })
    };
    let probes: Vec<&str> = own
        .iter()
        .chain(&weak)
        .map(String::as_str)
        .chain(unheld)
        .collect();
    let answers: Vec<_> = probes.iter().map(|text| expected(text)).collect();
    let set = index.finish();
    assert_eq!(set.keys.len(), count);
    assert!(set.keys.windows(2).all(|pair| pair[0] < pair[1]));
    let finds = QueryFinds::Keys(&set);
    for (text, answer) in probes.iter().zip(&answers) {
        assert_eq!(finds.found(&reported(text, None)), *answer, "{text}");
    }
    let weakly = Some(Found::Unnumbered { weak: true });
    for text in &own {
        let found = finds.found(&reported(text, None));
        assert_eq!(found, Some(Found::Unnumbered { weak: false }), "{text}");
        assert_eq!(
            finds.display_found(&reported("gi|5", Some(text.as_str()))),
            found
        );
    }
    for text in &weak {
        assert_eq!(finds.found(&reported(text, None)), weakly, "{text}");
    }
    for text in unheld {
        assert_eq!(finds.found(&reported(text, None)), None, "{text}");
    }
}
