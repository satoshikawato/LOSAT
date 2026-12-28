//! Unit tests of `seqid::relation`: what NCBI's scope finds for a reported sequence among the
//! queries of its scope (`QueryIndex`, `ReportedKeys`; line RG-XT item X7-2a-1), and
//! `CSeq_id::Match` of the Seq-ids that `x_FillLocList` compares, a mask's and an alignment row's
//! (line RG-KB item 12d).

use super::*;
use crate::seqdb::Oid;
use crate::seqid::accguide::parse_flags;
use crate::seqid::model::{IdPat, PatentNumber, PatentSeqId};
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

// Line RG-XT item X7-6, fix round F4 of #1991: a `-subject` record's find among the queries is by
// its Seq-align id, else by its display id (`record_found`), and a find of several queries or of
// none numbered names the first query read whose ids alone find the record as that find does: by
// the same id of it and as weakly (`finds_as`).
#[test]
fn a_record_find_holds_the_queries_that_find_the_record_as_it_does() {
    let queries = [id("gb|AAQ00001.1|"), id("gb|AAQ00001.2|"), id("lcl|qq")];
    let index = QueryIndex::of_shown(queries.iter().enumerate()).with_later(Some(3..5));
    let finds = QueryFinds::Index(&index);
    let one = |text: &str| QueryIndex::of_shown([(0, &id(text))]);
    // By the Seq-align id (before the display id): the versions of an accession, weakly.
    let several = reported("gb|AAQ00001|", Some("lcl|qq"));
    let find = finds.record_found(&several).expect("a find");
    assert_eq!(
        find,
        RecordFound {
            found: Found::Several { weak: true },
            own: true
        }
    );
    assert!(one("gb|AAQ00001.2|").finds_as(&several, find));
    // Not a query that finds the record by the id itself where the find is weak, nor one found
    // by the other id (the display id).
    assert!(!one("gb|AAQ00001|").finds_as(&several, find));
    assert!(!one("lcl|qq").finds_as(&several, find));
    // The keys alone of the scope: the find unnumbered, as weakly.
    let set = QueryIndex::of_shown(queries.iter().enumerate()).finish();
    let unnumbered = QueryFinds::Keys(&set)
        .record_found(&several)
        .expect("a find");
    assert_eq!(
        unnumbered,
        RecordFound {
            found: Found::Unnumbered { weak: true },
            own: true
        }
    );
    assert!(one("gb|AAQ00001.1|").finds_as(&several, unnumbered));
    // Else by the display id, which a query found by the Seq-align id does not find.
    let display = reported("gi|5", Some("lcl|qq"));
    let find = finds.record_found(&display).expect("a find");
    assert_eq!(
        find,
        RecordFound {
            found: Found::Query {
                item: 2,
                weak: false
            },
            own: false
        }
    );
    assert!(one("lcl|QQ").finds_as(&display, find));
    assert!(!one("gi|5").finds_as(&display, find));
    assert_eq!(finds.record_found(&reported("gi|5", Some("lcl|zz"))), None);
    // A later batch's generated id, which a query of that id finds by the id itself.
    let generated = reported("lcl|Query_4", None);
    let find = finds.record_found(&generated).expect("a find");
    assert_eq!(
        find,
        RecordFound {
            found: Found::Later,
            own: true
        }
    );
    assert!(one("lcl|query_4").finds_as(&generated, find));
    assert!(!one("lcl|Query_3").finds_as(&generated, find));
    // A weak find that the weak keys alone make (superset only: a `pir` accession that packs,
    // which `weak_match_holds` refuses) holds its query as weakly, as a true weak find does.
    let packed = reported("pir|AB12|", None);
    let pir = QueryIndex::of_shown([(0, &id("pir||AB12"))]);
    let find = QueryFinds::Index(&pir)
        .record_found(&packed)
        .expect("a find");
    assert_eq!(
        find,
        RecordFound {
            found: Found::Query {
                item: 0,
                weak: true
            },
            own: true
        }
    );
    assert!(!weak_match_holds(&id("pir|AB12|"), &id("pir||AB12")));
    assert!(one("pir||AB12").finds_as(&packed, find));
    assert!(!one("pir||AB13").finds_as(&packed, find));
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

/// The lookup of the one rule of Bioseqs added one by one ([`ScopeIndex::finds_added`]) in a
/// data source of the Bioseqs `added` (one id each, added in order): the keys, and where they
/// find several, the Bioseqs' handles.
fn first_added(added: &[ParsedSeqId], text: &str) -> Option<Finds> {
    first_added_id(added, &id(text))
}

/// [`first_added`] of the Seq-id `sought`.
fn first_added_id(added: &[ParsedSeqId], sought: &ParsedSeqId) -> Option<Finds> {
    let mut index = ScopeIndex::default();
    for (item, each) in added.iter().enumerate() {
        index.add(item, each);
    }
    let ranks = HandleRanks::default();
    index.finds_added(
        (&OwnKeys::of(sought), sought),
        NameBlockers::Unknown,
        &std::cell::OnceCell::new(),
        || &ranks,
        || added.iter().enumerate(),
        |item: usize| [&added[item]],
    )
}

/// [`first_added`] of Bioseqs that hold several ids each (`bioseqs`, the ids' texts).
fn first_added_records(bioseqs: &[&[&str]], sought: &str) -> Option<Finds> {
    let ids: Vec<Vec<ParsedSeqId>> = bioseqs
        .iter()
        .map(|texts| texts.iter().map(|&text| id(text)).collect())
        .collect();
    let mut index = ScopeIndex::default();
    for (item, each) in ids.iter().enumerate() {
        for held in each {
            index.add(item, held);
        }
    }
    let sought = id(sought);
    let ranks = HandleRanks::default();
    index.finds_added(
        (&OwnKeys::of(&sought), &sought),
        NameBlockers::Unknown,
        &std::cell::OnceCell::new(),
        || &ranks,
        || {
            ids.iter()
                .enumerate()
                .flat_map(|(item, each)| each.iter().map(move |held| (item, held)))
        },
        |item: usize| ids[item].iter(),
    )
}

// Item b5-2 of line RG-KB (probe `m53/b5`, NCBI BLAST+ 2.17.0 blastp, rc 0 at 1 and 4 threads,
// 2026-12-08): a query file that repeats a local id finds the first record added. The one rule's
// handles are made once, by the first lookup whose keys find several, and kept for the next.
#[test]
fn finds_added_takes_the_first_record_of_a_repeated_id_and_keeps_its_handles() {
    let added = [
        "lcl|kco1",
        "lcl|kcb1",
        "lcl|kco1",
        "gb|AB000011.1|",
        "gb|AB000011.2|",
    ]
    .map(id);
    let mut index = ScopeIndex::default();
    for (item, each) in added.iter().enumerate() {
        index.add(item, each);
    }
    let handles = std::cell::OnceCell::new();
    let ranks = HandleRanks::default();
    let made = std::cell::Cell::new(0);
    let find = |text: &str| {
        let sought = id(text);
        index.finds_added(
            (&OwnKeys::of(&sought), &sought),
            NameBlockers::Unknown,
            &handles,
            || &ranks,
            || {
                made.set(made.get() + 1);
                added.iter().enumerate()
            },
            |item: usize| [&added[item]],
        )
    };
    // One Bioseq of the keys: no handles are made.
    assert_eq!(find("lcl|kcb1"), Some(Finds::One(1)));
    assert_eq!(find("lcl|nothere"), None);
    assert_eq!(made.get(), 0);
    // The repeated local id: the first record added (the keys alone find several).
    assert_eq!(index.finds(&id("lcl|kco1")), Some(Finds::Several));
    assert_eq!(find("lcl|kco1"), Some(Finds::One(0)));
    assert_eq!(find("gb|AB000011.1|"), Some(Finds::One(3)));
    assert_eq!(made.get(), 0);
    // Keys that find several (the versions that an id without one matches weakly): the handles
    // are made once, by this lookup, then kept; the latest version's first Bioseq.
    assert_eq!(find("gb|AB000011|"), Some(Finds::One(4)));
    assert_eq!(made.get(), 1);
    assert_eq!(find("gb|AB000011|"), Some(Finds::One(4)));
    assert_eq!(made.get(), 1);
}

// Item L2Q of line RG-F3 (2026-12-05; NCBI BLAST+ 2.17.0 blast_formatter of edge archives
// `l2q_sev` and `l2q_sevn`, rc 0, query 1 for every row and block): of the query Bioseqs added one
// by one that hold an id themselves, the scope finds the first added (`x_FindBestTSE` keeps the
// static TSE of the lowest blob order). Fix round 1 (review R-L2Q-1b M-1; probes `rw1` and `rw2`,
// NCBI BLAST+ 2.17.0 rc 0 at `-outfmt` 0 and 6, two runs equal): an id that no Bioseq holds finds
// of the versions it matches weakly the latest (`x_GetSeqMatch`, `IsBetter`), its first added.
#[test]
fn finds_first_added_takes_the_first_bioseq_of_an_own_id() {
    let added = ["gb|AB000011.1|", "gb|AB000011.1|", "gb|AB000011.2|"].map(id);
    let mut index = ScopeIndex::default();
    for (item, each) in added.iter().enumerate() {
        index.add(item, each);
    }
    assert_eq!(index.finds(&id("gb|AB000011.1|")), Some(Finds::Several));
    assert_eq!(first_added(&added, "gb|AB000011.1|"), Some(Finds::One(0)));
    assert_eq!(first_added(&added, "gb|AB000011.2|"), Some(Finds::One(2)));
    // Without a version: no Bioseq holds it, and its weak keys find every version.
    assert_eq!(
        index.finds_first_added(&id("gb|AB000011|"), NameBlockers::Unknown),
        Some(Finds::Several)
    );
    assert_eq!(first_added(&added, "gb|AB000011|"), Some(Finds::One(2)));
    // `rw1`: two Bioseqs of one version, the first added.
    assert_eq!(
        first_added(&added[..2], "gb|AB000011|"),
        Some(Finds::One(0))
    );
    assert_eq!(first_added(&added, "gb|AB000012.1|"), None);
}

// Fix round 1 of item L2Q of line RG-F3 (review R-L2Q-1b H-1; probes `rn1` and `re1`, NCBI BLAST+
// 2.17.0 rc 0 at `-outfmt` 0 and 6, two runs equal): the own key of a text id with an accession
// holds the ids of other handles too (a name or none, `gb|` or `emb|` of an accession that does
// not pack), and the scope finds the Bioseq of the id's own handle, else the better weak handle.
#[test]
fn finds_first_added_takes_the_ids_own_handle_first() {
    let named = ["gb|AB000011.1|NAMEQ", "gb|AB000011.1|"].map(id);
    assert_eq!(first_added(&named, "gb|AB000011.1|"), Some(Finds::One(1)));
    assert_eq!(
        first_added(&named, "gb|AB000011.1|NAMEQ"),
        Some(Finds::One(0))
    );
    // Neither holds its handle and both are of its version: NCBI's pick follows its set's order,
    // where the handle that packs (`gb|AB000011.1|`) comes before the named one, which the walk
    // takes last (`weak_pick`, line RG-F3 item WKF-L3; decision KB-60-FOLD).
    assert_eq!(
        first_added(&named, "gb|AB000011.1|OTHER"),
        Some(Finds::One(0))
    );
    let unpacked = ["gb|ABCDE12345.1|", "emb|ABCDE12345.1|"].map(id);
    assert_eq!(
        first_added(&unpacked, "emb|ABCDE12345.1|"),
        Some(Finds::One(1))
    );
    assert_eq!(
        first_added(&unpacked, "gb|ABCDE12345.1|"),
        Some(Finds::One(0))
    );
    // One Bioseq of the key and no other weakly: that one, whatever its handle.
    assert_eq!(
        first_added(&named[1..], "gb|AB000011.1|OTHER"),
        Some(Finds::One(0))
    );
    // A version is better than none.
    let versions = ["gb|AB000011|NAMEQ", "gb|AB000011.1|"].map(id);
    assert_eq!(first_added(&versions, "gb|AB000011|"), Some(Finds::One(1)));
}

// Review 9 H-1 of line RG-F3 item WKF-L3 (cells `own_l` and `own_q`, NCBI BLAST+ 2.17.0 rc 0 at
// `-outfmt` 0, 6 and 15: `gb|A.1|`, not `gb|A|NAMEY`, for `gb|A|`): the only Bioseq with the own key
// of an id is the answer where it holds the id, or where nothing else can be; else the ids of the
// Bioseqs decide (`ScopeIndex::finds_own_key`).
#[test]
fn finds_own_key_takes_the_only_holder_of_a_key_where_no_other_can_be_the_answer() {
    let finds = |added: &[ParsedSeqId], sought: &ParsedSeqId| {
        let mut index = ScopeIndex::default();
        for (item, each) in added.iter().enumerate() {
            index.add(item, each);
        }
        index.finds_own_key(
            &OwnKeys::of(sought),
            sought,
            NameBlockers::Unknown,
            |item| added[item] == *sought,
        )
    };
    let subjects = ["gb|AB000021|NAMEY", "gb|AB000021.1|"].map(id);
    assert_eq!(finds(&subjects, &id("gb|AB000021|")), Some(Finds::Several));
    // It holds the id itself, or no other Bioseq matches the id.
    assert_eq!(
        finds(&subjects, &id("gb|AB000021|NAMEY")),
        Some(Finds::One(0))
    );
    assert_eq!(
        finds(&subjects[..1], &id("gb|AB000021|")),
        Some(Finds::One(0))
    );
    // Several Bioseqs hold the key; none does (weak matches are `found_weakly`'s).
    let twice = ["gb|AB000021.1|", "gb|AB000021.1|"].map(id);
    assert_eq!(finds(&twice, &id("gb|AB000021.1|")), Some(Finds::Several));
    assert_eq!(finds(&twice, &id("gb|AB000021|")), None);
    // The two forms of a tag: linked, or (a general tag below 0) each found by its handle alone.
    let general = |tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: b"XDB".to_vec(),
            tag,
        })
    };
    let text = |digits: &str| ObjectId::Str(digits.as_bytes().to_vec());
    let (five, below) = (general(ObjectId::Id(5)), general(ObjectId::Id(-5)));
    assert_eq!(
        finds(std::slice::from_ref(&five), &general(text("5"))),
        Some(Finds::One(0))
    );
    let below = std::slice::from_ref(&below);
    assert_eq!(finds(below, &general(text("-5"))), Some(Finds::Several));
    assert_eq!(finds(below, &below[0]), Some(Finds::One(0)));
    assert!(found_by_handle_alone(&below[0]));
    assert!(!found_by_handle_alone(&five));
    assert!(!found_by_handle_alone(&subjects[0]));
}

// Review rv_b57 LOW-2 of line RG-KB item b5-2 (2026-12-09): a `pir` or `prf` accession alone that
// packs finds an id of that name alone only where the name's tree holds no unpacked accession of
// its prefix, which the search programs' lookups do not know (`NameBlockers::Unknown`). Such a
// handle may be in NCBI's set of matching handles: the choice is left open (`Several`, refused)
// unless a handle that surely matches is better than it, and every other.
#[test]
fn finds_added_leaves_the_choice_open_where_a_name_may_match() {
    let unknown = NameBlockers::Unknown;
    assert_eq!(
        weak_match_with(&id("pir|AB12|"), &id("pir||AB12"), unknown),
        None
    );
    assert_eq!(
        weak_match_with(&id("pir|ABXY|"), &id("pir||ABXY"), unknown),
        Some(true)
    );
    assert_eq!(
        weak_match_with(&id("pir|AB12|"), &id("gb|AB12.1|"), unknown),
        Some(true)
    );
    assert_eq!(
        weak_match_with(&id("pir|AB12|"), &id("pir||AB13"), unknown),
        Some(false)
    );
    // Known handles answer for the trees they keep alone (`NameBlockers::blocks_packed`, line
    // RG-KB item 12i-d2): of another tree they know nothing, and the name may match as under
    // unknown handles; in a kept tree that holds no unpacked accession of the prefix, it matches.
    let name = id("pir||AB12");
    let unkept = UnpackedAccessions::in_trees(!(1 << handle_tree(&name)), []);
    let unkept = NameBlockers::Known(&unkept, unkept.now());
    assert_eq!(weak_match_with(&id("pir|AB12|"), &name, unkept), None);
    let kept = UnpackedAccessions::in_trees(1 << handle_tree(&name), []);
    let kept = NameBlockers::Known(&kept, kept.now());
    assert_eq!(weak_match_with(&id("pir|AB12|"), &name, kept), Some(true));
    // `pir||AB12` may match `pir|AB12|`, and `gb|AB12.1|` does, in another tree: if NCBI's set
    // holds both, neither is better, and its order follows the records' addresses.
    let other_tree = ["pir||AB12", "gb|AB12.1|"].map(id);
    assert_eq!(first_added(&other_tree, "pir|AB12|"), Some(Finds::Several));
    let other_tree = ["gb|AB12.1|", "pir||AB12"].map(id);
    assert_eq!(first_added(&other_tree, "pir|AB12|"), Some(Finds::Several));
    // A name that does not pack matches surely: two trees, neither better.
    let not_packed = ["pir||ABXY", "gb|ABXY.1|"].map(id);
    assert_eq!(first_added(&not_packed, "pir|ABXY|"), Some(Finds::Several));
}

// Decision KB-60-FOLD of line RG-KB item b5-2 (Owner-delegated 2026-09-29/10-07): the query
// Bioseqs added one by one take NCBI's walk of the handles that an id matches weakly from the one
// owner of that choice (`weak_pick`), as `blast_formatter`'s `-subject` Bioseqs do. Its
// set orders the handles by packed value (`CSeq_id_Handle::operator<`): a packed accession (no
// name, no release) before a named one, which the walk takes last where the one taken before is
// not better than it (one version, or another tree). Without the fold each of these is `Several`:
// `AddedHandles::finds` took only a handle better than every other (`WeakHandle::is_better`), and none is.
#[test]
fn finds_added_takes_the_handle_that_ncbi_s_walk_ends_at() {
    // One version with a name and without, in either order: the named record.
    let named = ["gb|AB000011.1|NAMEQ", "gb|AB000011.1|"].map(id);
    assert_eq!(first_added(&named, "gb|AB000011|"), Some(Finds::One(0)));
    let plain_first = ["gb|AB000011.1|", "gb|AB000011.1|NAMEQ"].map(id);
    assert_eq!(
        first_added(&plain_first, "gb|AB000011|"),
        Some(Finds::One(1))
    );
    assert_eq!(
        first_added(&plain_first, "gb|AB000011.1|OTHER"),
        Some(Finds::One(1))
    );
    // Two trees, the later version packed: no handle is better than the other's, and the named
    // one comes last.
    let trees = ["tpg|AB000011.2|", "gb|AB000011.1|NAMEQ"].map(id);
    assert_eq!(first_added(&trees, "gb|AB000011|"), Some(Finds::One(1)));
    let trees = ["gb|AB000011.1|NAMEQ", "tpg|AB000011.2|"].map(id);
    assert_eq!(first_added(&trees, "gb|AB000011|"), Some(Finds::One(0)));
    // One tree, the later version named: it is better, as before the fold.
    let better = ["gb|AB000011.2|NAMEQ", "gb|AB000011.1|"].map(id);
    assert_eq!(first_added(&better, "gb|AB000011|"), Some(Finds::One(0)));
    // Two unpacked handles of two trees: their order follows addresses, still `Several`.
    let unpacked = ["gb|ABCDE12345.1|", "tpg|ABCDE12345.1|NAMEQ"].map(id);
    assert_eq!(
        first_added(&unpacked, "gb|ABCDE12345|"),
        Some(Finds::Several)
    );
    // Every handle's first Bioseq is one record: that record, in each order of the handles (a
    // record of `gb|AB000011.1|` and `tpg|AB000011.1|`, one packed value, then a repeat of the
    // `gb` id); and where a `pir` name that may match is that record's too.
    let find = first_added_records;
    let one_record: &[&[&str]] = &[&["gb|AB000011.1|", "tpg|AB000011.1|"], &["gb|AB000011.1|"]];
    assert_eq!(find(one_record, "gb|AB000011|"), Some(Finds::One(0)));
    let two_records: &[&[&str]] = &[&["gb|AB000011.1|"], &["tpg|AB000011.1|"]];
    assert_eq!(find(two_records, "gb|AB000011|"), Some(Finds::Several));
    let maybe: &[&[&str]] = &[&["gb|AB12.1|", "pir||AB12"], &["gb|AB12.1|"]];
    assert_eq!(find(maybe, "pir|AB12|"), Some(Finds::One(0)));
    let maybe_elsewhere: &[&[&str]] = &[&["gb|AB12.1|"], &["pir||AB12"]];
    assert_eq!(find(maybe_elsewhere, "pir|AB12|"), Some(Finds::Several));
}

// The walk where NCBI's set may or may not hold a handle (`weak_pick`, `sure` false):
// a holder only where every set ends at it, none where a walk may take no handle; with every
// handle sure it is `weak_match_choice`.
#[test]
fn a_weak_match_that_may_be_held_leaves_the_choice_open() {
    let ids = |texts: &[&str]| texts.iter().map(|text| id(text)).collect::<Vec<_>>();
    let choice = |ids: &[ParsedSeqId], holders: &[usize], sure: &[bool]| {
        let mut handles: Vec<WeakHandle> = (ids.iter().zip(holders).zip(sure))
            .map(|((id, &holder), &sure)| WeakHandle {
                sure,
                ..WeakHandle::of(id, None, holder)
            })
            .collect();
        weak_pick(&mut handles)
    };
    let versions = ids(&["gb|LOCUSV.1|", "gb|LOCUSV.3|"]);
    assert_eq!(
        choice(&versions, &[0, 1], &[true, true]),
        Some(Finds::One(1))
    );
    // The better one may be missing: then the other.
    assert_eq!(
        choice(&versions, &[0, 1], &[true, false]),
        Some(Finds::Several)
    );
    // The worse one may be missing: the better wins either way.
    assert_eq!(
        choice(&versions, &[0, 1], &[false, true]),
        Some(Finds::One(1))
    );
    // Only a handle that may be held: a walk may take none.
    assert_eq!(choice(&versions[..1], &[0], &[false]), Some(Finds::Several));
    assert_eq!(choice(&[], &[], &[]), None);
    // A packed handle, then a name of another tree that may be held: one holder or two.
    let packed_then_name = ids(&["gb|AB12.1|", "pir||AB12"]);
    assert_eq!(
        choice(&packed_then_name, &[0, 1], &[true, false]),
        Some(Finds::Several)
    );
    assert_eq!(
        choice(&packed_then_name, &[3, 3], &[true, false]),
        Some(Finds::One(3))
    );
}

// Decision KB-62-LOW1 of line RG-KB item b5-2 (review rv_fx61 LOW-1; Owner-delegated
// 2026-09-29/10-07): a member of one packed value that a sure member is better than, with no
// member of another tree, never ends NCBI's walk (`x_GetSeqMatch` skips it after that member,
// or takes that member after it), so the walk ends at the other members only. Before, every
// member of such a group was a possible end: these were `None` and `Several`.
#[test]
fn a_handle_that_a_sure_one_is_better_than_never_ends_the_walk() {
    let ids = |texts: &[&str]| texts.iter().map(|text| id(text)).collect::<Vec<_>>();
    let choice = |ids: &[ParsedSeqId], holders: &[usize]| {
        let held: Vec<(&ParsedSeqId, usize)> = ids.iter().zip(holders.iter().copied()).collect();
        weak_match_choice(&held)
    };
    // Unpacked (named): two handles of version 2 of one tree in record 0, version 1 in record 1.
    let one_tree = ids(&[
        "gb|KCW91004.2|KCNA",
        "emb|KCW91004.2|KCNB",
        "gb|KCW91004.1|KCNC",
    ]);
    assert_eq!(choice(&one_tree, &[0, 0, 1]), Some(0));
    assert_eq!(choice(&one_tree, &[1, 1, 0]), Some(1));
    // Two holders of version 2 still leave the choice to addresses.
    assert_eq!(choice(&one_tree, &[0, 1, 1]), None);
    // The query records of the review's case (`-parse_deflines`, a database sequence
    // `gb|KCW91004|`): record 0.
    let records: &[&[&str]] = &[
        &["gb|KCW91004.2|KCNA", "emb|KCW91004.2|KCNB"],
        &["gb|KCW91004.1|KCNC"],
    ];
    assert_eq!(
        first_added_records(records, "gb|KCW91004|"),
        Some(Finds::One(0))
    );
    // A member of another tree lets version 1 end the walk (version 2, then `tpg`, then version
    // 1): two holders, refused as before.
    let trees = ids(&[
        "gb|KCW91004.2|KCNA",
        "gb|KCW91004.1|KCNC",
        "tpg|KCW91004.1|KCND",
    ]);
    assert_eq!(choice(&trees, &[0, 1, 1]), None);
    let records: &[&[&str]] = &[
        &["gb|KCW91004.2|KCNA"],
        &["gb|KCW91004.1|KCNC", "tpg|KCW91004.1|KCND"],
    ];
    assert_eq!(
        first_added_records(records, "gb|KCW91004|"),
        Some(Finds::Several)
    );
    // Version 2 packed as well, walked before the named ones: version 1 is skipped after it.
    let packed_before = ids(&[
        "gb|KCW91004.2|",
        "gb|KCW91004.1|KCNC",
        "gb|KCW91004.2|KCNA",
        "emb|KCW91004.2|KCNB",
    ]);
    assert_eq!(choice(&packed_before, &[0, 1, 0, 0]), Some(0));
}

// Fix round 2 of item L2Q of line RG-F3 (review R-L2Q-2b H-A; probes `lc1`, `lc3`, `gn1`, `pt1` and
// `lc4`, NCBI BLAST+ 2.17.0 rc 0 at `-outfmt` 0, 5 and 6, two runs equal): the own key of a local or
// general tag of a number holds both its forms (`id 123`, `str "123"`), and a patent's its `number`
// and its `app-number`, which are two handles to NCBI's scope: it finds the first Bioseq of the
// id's own handle, else of a local or general tag's other form (`FindMatch`), else (a patent, a
// general tag below 0) none.
#[test]
fn finds_first_added_tells_the_forms_of_a_tag_and_a_patent_apart() {
    let local = |tag: ObjectId| ParsedSeqId::Local(tag);
    let general = |tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: b"XDB".to_vec(),
            tag,
        })
    };
    let text = |digits: &str| ObjectId::Str(digits.as_bytes().to_vec());
    let lc1 = [local(ObjectId::Id(123)), local(text("123"))];
    assert_eq!(
        first_added_id(&lc1, &local(text("123"))),
        Some(Finds::One(1))
    );
    assert_eq!(
        first_added_id(&lc1, &local(ObjectId::Id(123))),
        Some(Finds::One(0))
    );
    let lc3 = [local(text("123")), local(ObjectId::Id(123))];
    assert_eq!(
        first_added_id(&lc3, &local(ObjectId::Id(123))),
        Some(Finds::One(1))
    );
    // `lc4`: no Bioseq holds the id's own handle: the first of its other form.
    let lc4 = [local(ObjectId::Id(123)), local(ObjectId::Id(123))];
    assert_eq!(
        first_added_id(&lc4, &local(text("123"))),
        Some(Finds::One(0))
    );
    let negative = [local(ObjectId::Id(-5)), local(ObjectId::Id(-5))];
    assert_eq!(
        first_added_id(&negative, &local(text("-5"))),
        Some(Finds::One(0))
    );
    let gn1 = [general(ObjectId::Id(5)), general(text("5"))];
    assert_eq!(
        first_added_id(&gn1, &general(text("5"))),
        Some(Finds::One(1))
    );
    assert_eq!(
        first_added_id(&gn1, &general(ObjectId::Id(5))),
        Some(Finds::One(0))
    );
    let negative = [general(ObjectId::Id(-5)), general(ObjectId::Id(-5))];
    assert_eq!(first_added_id(&negative, &general(text("-5"))), None);
    // Fix round 3 (review R-L2Q-3b H-1; probes `gn5`, `gn6`): one Bioseq of a form that NCBI does
    // not link is not found either; one of a linked form is.
    let gn5 = [general(ObjectId::Id(-5)), general(text("abc"))];
    assert_eq!(first_added_id(&gn5, &general(text("-5"))), None);
    let gn6 = [general(text("-5")), general(text("abc"))];
    assert_eq!(first_added_id(&gn6, &general(ObjectId::Id(-5))), None);
    let single = [local(ObjectId::Id(123))];
    assert_eq!(
        first_added_id(&single, &local(text("123"))),
        Some(Finds::One(0))
    );
    // The archives' patents (`pt1`, `pt3`): US `number "123"` and `app-number "123"`, seqid 1.
    let patent = |id: PatentNumber| {
        ParsedSeqId::Patent(PatentSeqId {
            seqid: 1,
            cit: IdPat {
                country: b"US".to_vec(),
                id,
                doc_type: None,
            },
        })
    };
    let number = || patent(PatentNumber::Number(b"123".to_vec()));
    let app_number = || patent(PatentNumber::AppNumber(b"123".to_vec()));
    let pt1 = [number(), app_number()];
    assert_eq!(first_added_id(&pt1, &app_number()), Some(Finds::One(1)));
    assert_eq!(first_added_id(&pt1, &number()), Some(Finds::One(0)));
    // `pt3`: two Bioseqs of the patent's other number and none of its own.
    let pt3 = [number(), number()];
    assert_eq!(first_added_id(&pt3, &app_number()), None);
    assert_eq!(first_added_id(&[number()], &app_number()), None);
    assert_eq!(first_added_id(&[number()], &number()), Some(Finds::One(0)));
}

// Fix round 6 of item L2Q of line RG-F3 (review R-L2Q-5 L-1): `first_holding`, `finds` and
// `finds_first_added` make and look up an id's own keys once (`ScopeIndex::own_held`, no `Vec`).
// Their answers are the old forms' (a `Vec` of `scope_keys`, the least first Bioseq of its keys;
// `finds` by the own keys, else the weak keys; `finds_first_added` over the two) for an id of every
// kind: a text id with an accession and a version, without a version, with a name alone, a local or
// general tag of a number (both forms, below 0, outside int) or of letters, a patent's two numbers,
// a GI, a PDB id with and without a chain, held by one Bioseq, by several, or by none.
#[test]
fn the_own_keys_looked_up_once_give_the_old_forms_answers() {
    let local = |tag: ObjectId| ParsedSeqId::Local(tag);
    let general = |tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: b"XDB".to_vec(),
            tag,
        })
    };
    let text = |digits: &str| ObjectId::Str(digits.as_bytes().to_vec());
    let patent = |id: PatentNumber| {
        ParsedSeqId::Patent(PatentSeqId {
            seqid: 1,
            cit: IdPat {
                country: b"US".to_vec(),
                id,
                doc_type: None,
            },
        })
    };
    let ids = vec![
        id("gb|AB000011.1|NAMEQ"),
        id("gb|AB000011.1|"),
        id("gb|AB000011.2|"),
        id("gb|AB000011|"),
        id("gb||NAMEQ"),
        id("emb|ABCDE12345.1|"),
        id("gb|ABCDE12345.1|"),
        id("sp|P12345.1|NAME_HUMAN"),
        id("prf||NAMEP"),
        id("lcl|Query_1"),
        local(ObjectId::Id(123)),
        local(text("123")),
        local(ObjectId::Id(-5)),
        local(text("-5")),
        local(text("99999999999")),
        general(ObjectId::Id(5)),
        general(text("5")),
        general(ObjectId::Id(-5)),
        general(text("-5")),
        general(text("abc")),
        patent(PatentNumber::Number(b"123".to_vec())),
        patent(PatentNumber::AppNumber(b"123".to_vec())),
        id("gi|5"),
        id("pdb|1ABC|A"),
        id("pdb|1ABC|"),
    ];
    let mut sought = ids.clone();
    sought.extend(
        [
            "gb|ZZ999999.1|",
            "gb|AB000011.3|",
            "gb|AB000011|OTHER",
            "lcl|none",
        ]
        .map(id),
    );
    sought.push(local(ObjectId::Id(124)));
    // The old forms, as the round before wrote them.
    let old_first_holding = |index: &ScopeIndex, sought: &ParsedSeqId| {
        let mut own = Vec::new();
        scope_keys(sought, &mut own);
        assert!(own.len() <= 2, "own_held has room for two own keys");
        own.into_iter()
            .filter_map(|key| index.first_holder(key))
            .min()
    };
    let old_finds = |index: &ScopeIndex, sought: &ParsedSeqId| {
        let mut own = Vec::new();
        scope_keys(sought, &mut own);
        index.found(&own).or_else(|| {
            let mut weak = Vec::new();
            weak_keys(sought, &mut weak);
            index.found(&weak)
        })
    };
    let old_first_added = |index: &ScopeIndex, sought: &ParsedSeqId| {
        let Some(first) = old_first_holding(index, sought) else {
            return old_finds(index, sought);
        };
        let merged = match sought {
            ParsedSeqId::Local(tag) | ParsedSeqId::General(Dbtag { tag, .. }) => {
                object_id_number(tag).is_some()
            }
            ParsedSeqId::Patent(_) => true,
            _ => sought
                .textseq()
                .is_some_and(|text| text.accession.is_some()),
        };
        if !merged {
            return Some(Finds::One(first));
        }
        match old_finds(index, sought) {
            Some(Finds::One(_)) if sought.textseq().is_none() => Some(match other_form(sought) {
                Some(_) => Finds::One(first),
                None => Finds::Several,
            }),
            Some(Finds::One(_)) => {
                let mut weak = Vec::new();
                weak_keys(sought, &mut weak);
                Some(match index.found(&weak) {
                    None => Finds::One(first),
                    Some(Finds::One(other)) if other == first => Finds::One(first),
                    Some(_) => Finds::Several,
                })
            }
            found => found,
        }
    };
    // Data sources: every id in order, in reverse, each twice, and each alone.
    let mut sources: Vec<Vec<(usize, &ParsedSeqId)>> = vec![
        ids.iter().enumerate().collect(),
        ids.iter().rev().enumerate().collect(),
        ids.iter()
            .enumerate()
            .flat_map(|(at, each)| [(2 * at, each), (2 * at + 1, each)])
            .collect(),
    ];
    sources.extend(ids.iter().map(|each| vec![(0, each)]));
    for source in &sources {
        let mut index = ScopeIndex::default();
        for &(item, each) in source {
            index.add(item, each);
        }
        for each in &sought {
            assert_eq!(
                index.first_holding(each),
                old_first_holding(&index, each),
                "{each:?}"
            );
            assert_eq!(index.finds(each), old_finds(&index, each), "{each:?}");
            assert_eq!(
                index.finds_first_added(each, NameBlockers::Unknown),
                old_first_added(&index, each),
                "{each:?}"
            );
            // Fix 18 of PR #1936 (line DBID): `finds` in its two parts, the own keys' find
            // (`finds_itself`, `Some` exactly where `first_holding` is) and the weak keys'
            // (`found_weakly`, which `finds` gives where the own keys find nothing).
            let own = OwnKeys::of(each);
            let mut own_keys = Vec::new();
            scope_keys(each, &mut own_keys);
            let mut weak = Vec::new();
            weak_keys(each, &mut weak);
            assert_eq!(index.finds_itself(&own), index.found(&own_keys), "{each:?}");
            assert_eq!(
                index.finds_itself(&own).is_some(),
                index.first_holding(each).is_some(),
                "{each:?}"
            );
            assert_eq!(
                index.found_weakly(each, NameBlockers::Unknown),
                index.found(&weak),
                "{each:?}"
            );
        }
    }
}

// Fix 18 of PR #1936 (line DBID): `blast_formatter::tabular::repeated_bioseq` asks an earlier
// Bioseq equal to an added one by the own keys of its first id alone (`ScopeIndex::finds_itself`),
// which is `finds` there: an id with no own key (`OwnKeys::of`: a text Seq-id with neither
// accession nor name) has no weak key either, so `finds` gives nothing for it.
#[test]
fn an_id_without_own_keys_has_no_weak_keys() {
    let bare = |make: fn(crate::seqid::model::TextseqId) -> ParsedSeqId| {
        make(crate::seqid::model::TextseqId {
            name: None,
            accession: None,
            release: None,
            version: Some(1),
        })
    };
    let mut ids = vec![
        bare(ParsedSeqId::Genbank),
        bare(ParsedSeqId::Swissprot),
        bare(ParsedSeqId::Pir),
        bare(ParsedSeqId::Prf),
    ];
    ids.extend(
        [
            "gb|AB000011.1|NAMEQ",
            "gb|AB000011|",
            "gb||NAMEQ",
            "pir|AB12|",
            "prf||NAMEP",
            "sp|P12345.1|NAME_HUMAN",
            "lcl|Query_1",
            "gi|5",
            "pdb|1ABC|A",
        ]
        .map(id),
    );
    let mut bare_ids = 0;
    for each in &ids {
        if OwnKeys::of(each).keys().is_empty() {
            bare_ids += 1;
            let mut weak = Vec::new();
            weak_keys(each, &mut weak);
            assert!(weak.is_empty(), "{each:?}");
            let mut index = ScopeIndex::default();
            index.add(0, each);
            assert_eq!(index.finds(each), None, "{each:?}");
        }
    }
    assert_eq!(bare_ids, 4);
}

// Fix round 6 of item L2Q of line RG-F3 (review R-L2Q-5 N-1): a handle key is a hash
// (`hash_handle_bytes`), which two handles may share. A Bioseq found by a key is the first whose
// ids hold the handle itself; a handle whose key an earlier other handle took is kept apart (a
// slot of its own under the key, after the earlier one's); a handle of the key that no Bioseq
// holds finds none, as one of a key no Bioseq has.
#[test]
fn added_handles_confirm_a_key_by_the_handle() {
    let added = ["lcl|alpha", "lcl|beta", "lcl|beta"].map(id);
    let ids_of = |item: usize| [&added[item]];
    let handle = |of: &ParsedSeqId| with_handle_key(of, <[u8]>::to_vec).expect("a handle");
    let (alpha, beta, gamma) = (
        handle(&added[0]),
        handle(&added[1]),
        handle(&id("lcl|gamma")),
    );
    // `beta` added under `alpha`'s key, as if the two hashed alike.
    let key = hash_handle_bytes(&alpha);
    let mut handles = AddedHandles::default();
    handles.add_handle(key, 0, &alpha, &ids_of);
    handles.add_handle(key, 1, &beta, &ids_of);
    handles.add_handle(key, 2, &beta, &ids_of);
    handles.add_handle(key, 2, &alpha, &ids_of);
    assert_eq!(handles.keys.len, 2);
    assert_eq!(handles.keys.holder(key, |_| true), Some((key, 0)));
    assert_eq!(handles.holder(key, &alpha, &ids_of), Some(0));
    assert_eq!(handles.holder(key, &beta, &ids_of), Some(1));
    assert_eq!(handles.holder(key, &gamma, &ids_of), None);
    // `finds` takes a key's Bioseq only where its ids hold the handle: `alpha`'s key made to
    // hold Bioseq 1 (`beta`'s) finds none for `alpha`, whose other ids it does not match either.
    let mut wrong = AddedHandles::default();
    wrong.keys.add(key, (key, 1), |(key, _)| key);
    assert_eq!(
        wrong.finds(
            &added[0],
            NameBlockers::Unknown,
            &HandleRanks::default(),
            ids_of
        ),
        None
    );
    let built = AddedHandles::new(added.iter().enumerate(), ids_of);
    assert_eq!(built.keys.len, 2);
    assert_eq!(
        built.finds(
            &added[0],
            NameBlockers::Unknown,
            &HandleRanks::default(),
            ids_of
        ),
        Some(Finds::One(0))
    );
    assert_eq!(
        built.finds(
            &added[1],
            NameBlockers::Unknown,
            &HandleRanks::default(),
            ids_of
        ),
        Some(Finds::One(1))
    );
    assert_eq!(
        built.finds(
            &id("lcl|gamma"),
            NameBlockers::Unknown,
            &HandleRanks::default(),
            ids_of
        ),
        None
    );
}

// Line RG-XT item X7-2k: a `HandleSet` (the handles of a SAM run's `@SQ` lines,
// `CSAM_Headers::AddSequence`) holds a handle by its bytes, not by its key, a hash, which two
// handles may share: two handles of one key are two, each held where it comes again, as
// `CSeq_id_Handle::operator==` tells them apart.
#[test]
fn a_handle_set_tells_two_handles_of_one_key_apart() {
    let handle = |text: &str| with_handle_key(&id(text), <[u8]>::to_vec).expect("a handle");
    let (alpha, beta, gamma) = (handle("lcl|alpha"), handle("lcl|beta"), handle("lcl|gamma"));
    // `beta` and `gamma` added under `alpha`'s key, as if the three hashed alike.
    let key = hash_handle_bytes(&alpha);
    let one_key = |_: &[u8]| key;
    let mut set = HandleSet::default();
    assert_eq!(set.capacity(), 0);
    assert!(set.insert_handle(&alpha, one_key));
    assert!(set.insert_handle(&beta, one_key));
    assert!(!set.insert_handle(&alpha, one_key));
    assert!(!set.insert_handle(&beta, one_key));
    assert!(set.insert_handle(&gamma, one_key));
    assert!(!set.insert_handle(&gamma, one_key));
    // A handle that is the start of a held one is another handle.
    assert!(set.insert_handle(&alpha[..alpha.len() - 1], one_key));
    assert!(!set.insert_handle(&alpha, one_key));
    assert_eq!(set.keys.len, 4);
    // A handle of 128 bytes or more: its length takes two bytes.
    let long = handle(&format!("lcl|{}", "n".repeat(200)));
    assert!(long.len() >= 128);
    assert!(set.insert_handle(&long, one_key));
    assert!(!set.insert_handle(&long, one_key));
    assert!(!set.insert_handle(&beta, one_key));

    // By the ids themselves: a local id in any letter case is one handle, a packed accession is
    // one handle in GenBank and EMBL, a name makes another; a text id with neither accession nor
    // name, and a `giim` id, have no handle to keep.
    let mut set = HandleSet::default();
    assert_eq!(set.insert(&id("lcl|alpha")), Some(true));
    assert_eq!(set.insert(&id("lcl|ALPHA")), Some(false));
    assert_eq!(set.insert(&id("gb|AF000001.1|")), Some(true));
    assert_eq!(set.insert(&id("emb|af000001.1|")), Some(false));
    assert_eq!(set.insert(&id("gb|AF000001.1|NAME")), Some(true));
    assert_eq!(
        set.insert(&ParsedSeqId::Genbank(TextseqId::default())),
        None
    );
    let giim = ParsedSeqId::Giim(crate::seqid::model::GiimportId {
        id: 7,
        db: None,
        release: None,
    });
    assert_eq!(set.insert(&giim), None);
    set.clear();
    assert_eq!(set.insert(&id("lcl|alpha")), Some(true));
    assert!(set.capacity() > 0);
}

// Line RG-XT item X7-2k (review S2): `HandleKeys`, the open-addressing table of `AddedHandles` and
// `HandleSet`. An empty table allocates nothing and finds nothing; one item is found by its key's
// slot, not by another key's; the table grows where an item would fill more than 7/8 of its slots;
// it finds the items of a key in the order added, where keys share their slot or their low bits
// and where a run of full slots wraps past the last slot when the table grows. (The keys here are
// below 2^25: one tag for all, `key_tag`, so that a lookup asks each item of its run.)
#[test]
fn handle_keys_find_the_items_of_a_key_in_the_order_added() {
    let visited = |keys: &HandleKeys<usize>, key: u64| {
        let mut seen = Vec::new();
        let found = keys.holder(key, |item| {
            seen.push(item);
            false
        });
        assert_eq!(found, None);
        seen
    };
    let mut keys = HandleKeys::<usize>::default();
    assert_eq!((keys.tags.capacity(), keys.slots.capacity()), (0, 0));
    assert_eq!(keys.holder(5, |_| true), None);
    keys.add(5, 40, |_| 5);
    assert_eq!((keys.len, keys.tags.len(), keys.slots.len()), (1, 8, 8));
    assert_eq!(keys.holder(5, |item| item == 40), Some(40));
    assert_eq!(keys.holder(5, |item| item == 41), None);
    assert_eq!(keys.holder(6, |_| true), None);
    keys.clear();
    assert_eq!((keys.len, keys.slots.len()), (0, 8));
    assert_eq!(keys.tags, [0; 8]);
    assert_eq!(keys.holder(5, |_| true), None);

    // Items 0-2 under key 7, the last of 8 slots: their run wraps to slots 0 and 1. The table
    // grows at the 8th item, moving the runs from an empty slot on: key 7's items stay in the
    // order added (moved from slot 0 on, item 1 would come before item 0).
    let wrapping = |item: usize| if item < 3 || item == 7 { 7 } else { 2 };
    let mut keys = HandleKeys::<usize>::default();
    for item in 0..7 {
        keys.add(wrapping(item), item, wrapping);
    }
    // Each full slot and its item: slot 6 is empty.
    let full: Vec<(usize, usize)> = (0..8)
        .filter(|&at| keys.tags[at] != 0)
        .map(|at| (at, keys.slots[at]))
        .collect();
    assert_eq!(
        full,
        [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (7, 0)]
    );
    keys.add(wrapping(7), 7, wrapping);
    assert_eq!(keys.slots.len(), 16);
    assert_eq!(visited(&keys, 7), [0, 1, 2, 7]);
    assert_eq!(visited(&keys, 2), [3, 4, 5, 6]);

    // One key for all: the table doubles past 7, 14 and 28 items, and finds each item, in order.
    let mut keys = HandleKeys::<usize>::default();
    let sizes: Vec<usize> = (0..30)
        .map(|item| {
            keys.add(3, item, |_| 3);
            keys.slots.len()
        })
        .collect();
    assert_eq!(
        [sizes[6], sizes[7], sizes[13], sizes[14], sizes[27], sizes[28]],
        [8, 16, 16, 32, 32, 64]
    );
    assert_eq!(visited(&keys, 3), (0..30).collect::<Vec<usize>>());
    for item in 0..30 {
        assert_eq!(keys.holder(3, |other| other == item), Some(item));
    }

    // Three keys with the same low 6 bits (`AddedHandles`'s slots, a key beside each item): one
    // slot for all three while the table has 64 slots or fewer, keys 1 and 129 one at 128; each
    // key's items in order.
    let key_of = |item: usize| (item % 3) as u64 * 64 + 1;
    let mut keys = HandleKeys::<(u64, usize)>::default();
    for item in 0..100 {
        keys.add(key_of(item), (key_of(item), item), |(key, _)| key);
    }
    assert_eq!((keys.len, keys.slots.len()), (100, 128));
    for key in [1, 65, 129] {
        let mut seen = Vec::new();
        let found = keys.holder(key, |(other, item)| {
            if other == key {
                seen.push(item);
            }
            false
        });
        assert_eq!(found, None);
        let added: Vec<usize> = (0..100).filter(|&item| key_of(item) == key).collect();
        assert_eq!(seen, added);
    }
}

// Line RG-XT item X7-2k (review S2, the tags; review round 3 F2): a lookup asks `holds` only of
// the items of its run whose tag (`key_tag`: the key's bits 25-31 folded with its top 7 bits) is
// its key's, and passes the others unread; the items of two keys of one slot and one tag are
// asked, and `holds` tells them apart. The keys below lie under 2^32, as every key does where
// `usize` has 32 bits (wasm32: FxHash's state is a `usize`), so that a tag of bits that such a key
// leaves 0 fails here.
#[test]
fn handle_keys_pass_the_items_of_another_tag() {
    // Keys 9, 9 + 2^28 and 9 + 2^26 share their slot in every table below 2^25 slots, not their tag.
    let (low, high, other) = (9, 9 | (1 << 28), 9 | (1 << 26));
    assert_eq!([low, high, other].map(key_tag), [0x80, 0x88, 0x82]);
    // A 64-bit key's top 7 bits fold in: 2^60 alone gives 2^28's tag, the two together none.
    assert_eq!(
        [1 << 60, (1 << 60) | (1 << 28), u64::MAX].map(key_tag),
        [0x88, 0x80, 0x80]
    );
    let key_of = |item: usize| if item.is_multiple_of(2) { low } else { high };
    let mut keys = HandleKeys::<usize>::default();
    for item in 0..20 {
        keys.add(key_of(item), item, key_of);
    }
    assert_eq!((keys.len, keys.tags.len()), (20, 32));
    let asked = |key: u64| {
        let mut asked = Vec::new();
        assert_eq!(
            keys.holder(key, |item| {
                asked.push(item);
                false
            }),
            None
        );
        asked
    };
    for key in [low, high] {
        let added: Vec<usize> = (0..20).filter(|&item| key_of(item) == key).collect();
        assert_eq!(asked(key), added);
        for &item in &added {
            assert_eq!(keys.holder(key, |held| held == item), Some(item));
        }
    }
    // A key of the slot with a third tag asks none of them.
    assert!(asked(other).is_empty());
    // Keys 9 and 9 + 2^24: one slot and one tag (`AddedHandles`'s slots, a key beside each item).
    let near = 9 | (1 << 24);
    assert_eq!(key_tag(near), key_tag(low));
    let mut keys = HandleKeys::<(u64, usize)>::default();
    for (item, key) in [low, near, low, near].into_iter().enumerate() {
        keys.add(key, (key, item), |(key, _)| key);
    }
    for (key, items) in [(low, [0, 2]), (near, [1, 3])] {
        let mut asked = Vec::new();
        let found = keys.holder(key, |(held, item)| {
            asked.push(item);
            held == key && item == items[1]
        });
        assert_eq!(found, Some((key, items[1])));
        assert_eq!(asked, (0..=items[1]).collect::<Vec<usize>>());
    }
}

// Review round 3 F2 of line RG-XT item X7-2k: the tag is taken from bits that a key below 2^32
// fills, as every key is where `usize` has 32 bits (wasm32, the Web: FxHash's state is a `usize`,
// so `hash_handle_bytes` gives keys below 2^32). The 128 keys of slot 5 that differ in bits 25-31
// have 128 tags; the keys of 1,000 handles cut to their low 32 bits (on wasm32 the keys themselves)
// have nearly every tag. A tag of the top bits alone gives all of them one tag.
#[test]
fn keys_below_2_pow_32_have_tags_of_their_own() {
    let tags_of = |keys: &mut dyn Iterator<Item = u64>| {
        let mut seen = [false; 256];
        for key in keys {
            seen[usize::from(key_tag(key))] = true;
        }
        seen.iter().filter(|&&tag| tag).count()
    };
    assert_eq!(tags_of(&mut (0..128u64).map(|bits| 5 | (bits << 25))), 128);
    let mut keys = (0..1000).map(|n| {
        let handle = with_handle_key(&id(&format!("lcl|rd{n:010}")), <[u8]>::to_vec);
        hash_handle_bytes(&handle.expect("a handle")) & 0xffff_ffff
    });
    let tags = tags_of(&mut keys);
    assert!(tags >= 100, "{tags} tags of 128");
}

// Line RG-XT item X7-2k (review S2): a `HandleSet` of 300 handles holds each once and tells each
// from the others by its bytes as its table grows from 8 slots to 512, which takes each handle's
// key again from the bytes: under their own keys, under keys alike in their low 32 bits (every
// handle's slot the same), under keys of one tag (their bits 25-31 and top 7 bits cleared), and
// under one key for all (one slot and one tag).
#[test]
fn a_handle_set_keeps_its_handles_apart_as_it_grows() {
    let handles: Vec<Vec<u8>> = (0..300)
        .map(|n| with_handle_key(&id(&format!("lcl|rd{n:010}")), <[u8]>::to_vec).expect("a handle"))
        .collect();
    let forms: [fn(&[u8]) -> u64; 4] = [
        hash_handle_bytes,
        |handle| hash_handle_bytes(handle) << 32,
        |handle| hash_handle_bytes(handle) & !((0x7f << 57) | (0x7f << 25)),
        |_| 1,
    ];
    for key_of in forms {
        let mut set = HandleSet::default();
        for handle in &handles {
            assert!(set.insert_handle(handle, key_of));
        }
        for handle in &handles {
            assert!(!set.insert_handle(handle, key_of));
        }
        assert_eq!((set.keys.len, set.keys.tags.len()), (300, 512));
        // A handle that is the start of a held one is another handle.
        let first = &handles[0];
        assert!(set.insert_handle(&first[..first.len() - 1], key_of));
        assert!(!set.insert_handle(first, key_of));
    }
    // Through the ids: a local id in any letter case is one handle.
    let mut set = HandleSet::default();
    for n in 0..300 {
        assert_eq!(set.insert(&id(&format!("lcl|rd{n:010}"))), Some(true));
    }
    assert_eq!(set.insert(&id("lcl|RD0000000299")), Some(false));
    assert_eq!(set.insert(&id("lcl|rd0000000300")), Some(true));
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
// Review 1 of line XT item X7-2a-1, B1, and line RG item X7-1w: the weak keys follow NCBI's rule
// of releases (`sp|` sets one, `gb||NAMEA_HUMAN` has none, and `x_FindMatchByName` does not match
// them: NCBI 2.17.0's psiblast on the fixture `xt/x7/x72a/b1row` loads the `sp|` subject, so its
// scope did not find the query; decision XT-X7-2a1-11), so that pair is not found at all. They
// stay a superset of NCBI's weak match elsewhere (the lookup NCBI skips for an accession that
// packs), so only a find by the id itself is sure (`QueryIndex::surely_finds`, which the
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
    // A name with another release is not found, weakly or otherwise.
    let released = reported("sp|P0C000|NAMEA_HUMAN", None);
    assert_eq!(index.found(&released), None);
    assert!(!index.surely_finds(&released));
    // A name with an accession finds the name alone weakly (a weak find that NCBI makes).
    let weak = reported("gb|AAQ00007.1|NAMEA_HUMAN", None);
    assert_eq!(
        index.found(&weak),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    assert!(!index.surely_finds(&weak));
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

// The query `gb|KCW91010|` of a TBLASTX search with `-parse_deflines` and the database sequence
// `gb|KCW91010.1|` (line RG-KB item 12c, case `ctl_rev_2`): NCBI 2.17.0 placed the query's masks
// through the subject's row, so the two ids match although NCBI's scope does not find the query
// for the subject.
#[test]
fn a_text_id_matches_without_a_version_and_across_the_genbank_kinds() {
    let matches = |a: &str, b: &str| super::matches(&id(a), &id(b));
    assert!(matches("gb|KCW91010|", "gb|KCW91010.1|"));
    assert!(matches("gb|KCW91010.1|", "gb|KCW91010|"));
    assert!(matches("gb|kcw91010.1|", "gb|KCW91010.1|"));
    assert!(matches("emb|KCW91010|", "gb|KCW91010.1|"));
    assert!(!matches("gb|KCW91010.1|", "gb|KCW91010.2|"));
    assert!(!matches("gb|KCW91011|", "gb|KCW91010.1|"));
    assert!(!matches("ref|NC_000913.3|", "gb|NC_000913.3|"));
    // NCBI's scope does not find the query `gb|KCW91010|` for the subject's id: the masks are
    // placed by `matches`, not by the scope's finding.
    assert!(!scope_finds(&id("gb|KCW91010|"), &id("gb|KCW91010.1|")));
}

// NCBI's scope takes, among the handles that an id finds weakly, each that the one taken before is
// not better than, in the order of the handles (`x_GetSeqMatch`): the highest version of one tree
// wins in any order (probes s_v3, s_v4, s_ve of line DBID item s7wk-a11, NCBI 2.17.0); two trees
// of unpacked handles follow memory addresses (s_vo), unless both are one holder's; handles of two
// packed values follow those values.
#[test]
fn a_weak_match_takes_the_better_handle_or_the_later_packed_one() {
    let ids = |texts: &[&str]| texts.iter().map(|text| id(text)).collect::<Vec<_>>();
    let choice = |ids: &[ParsedSeqId], holders: &[usize]| {
        let held: Vec<(&ParsedSeqId, usize)> = ids.iter().zip(holders.iter().copied()).collect();
        weak_match_choice(&held)
    };
    let versions = ids(&["gb|LOCUSV.1|", "gb|LOCUSV.3|", "gb|LOCUSV.2|"]);
    assert_eq!(choice(&versions, &[0, 1, 2]), Some(1));
    assert_eq!(choice(&versions[..1], &[0]), Some(0));
    assert_eq!(
        choice(&ids(&["emb|LOCUSE.2|", "gb|LOCUSE.1|"]), &[0, 1]),
        Some(0)
    );
    let trees = ids(&["gb|LOCUSY.1|", "tpg|LOCUSY.2|"]);
    assert_eq!(choice(&trees, &[0, 1]), None);
    assert_eq!(choice(&trees, &[4, 4]), Some(4));
    // Two equal versions of one tree.
    assert_eq!(
        choice(&ids(&["gb|LOCUSW.2|", "dbj|LOCUSW.2|N"]), &[0, 1]),
        None
    );
    use crate::seqid::mask_handle::{mask_handle_order, mask_handle_packed};
    let packed = ids(&["gb|AB000001.1|", "tpg|BK000002.1|"]);
    let order = |id: &ParsedSeqId| mask_handle_order(mask_handle_packed(id));
    assert!(packed.iter().all(|id| mask_handle_packed(id) != 0));
    let later = usize::from(order(&packed[1]) > order(&packed[0]));
    assert_eq!(choice(&packed, &[0, 1]), Some(later));
    assert_eq!(
        choice(&[packed[1].clone(), packed[0].clone()], &[1, 0]),
        Some(later)
    );
}

// `weak_match_ends` gives every holder that the walk of `weak_match_choice` may end at, once each,
// in the order of `held`, and `None` where it takes no handle (item wm-wdb of line RG-KB, for
// makeblastdb's feature lookups): every handle of one unpacked group of two trees may end it; of
// `gb|AB000001.1|NAMEB` and the packed `gb|AB000001.1|`, the walk takes the packed one first.
#[test]
fn the_walk_s_ends_are_every_holder_it_may_end_at() {
    let ids = |texts: &[&str]| texts.iter().map(|text| id(text)).collect::<Vec<_>>();
    let ends = |ids: &[ParsedSeqId], holders: &[usize]| {
        let held: Vec<(&ParsedSeqId, usize)> = ids.iter().zip(holders.iter().copied()).collect();
        weak_match_ends(&held)
    };
    assert_eq!(ends(&[], &[]), vec![None]);
    let trees = ids(&["gb|LOCUSY.1|", "tpg|LOCUSY.2|", "dbj|LOCUSY.1|N"]);
    assert_eq!(ends(&trees, &[7, 4, 7]), vec![Some(7), Some(4)]);
    let named = ids(&["gb|AB000001.1|NAMEB", "gb|AB000001.1|"]);
    assert_eq!(ends(&named, &[0, 1]), vec![Some(0)]);
    assert_eq!(
        weak_match_choice(&[(&named[0], 0), (&named[1], 1)]),
        Some(0)
    );
}

// A PDB id without a chain compares equal to an id of another chain of its molecule
// (`CPDB_seq_id::Match`), so NCBI's data loader keeps such a sequence that the lookup gives for
// it, but its handle matches only its own molecule and chain: the scope finds no Bioseq of the
// other chain for it (line RG-KB item 12i).
#[test]
fn a_pdb_id_without_a_chain_finds_no_bioseq_of_another_chain() {
    use crate::seqid::defline_set::{compare, Sic};
    for chain in ["pdb|1ABC|AB", "pdb|1ABC|a"] {
        assert_eq!(compare(&id(chain), &id("pdb|1ABC|")), Sic::Yes, "{chain}");
        assert!(!scope_finds(&id(chain), &id("pdb|1ABC|")), "{chain}");
    }
    assert!(scope_finds(&id("pdb|1ABC|"), &id("pdb|1ABC|")));
    assert!(scope_finds(&id("pdb|1ABC|AB"), &id("pdb|1ABC|AB")));
}

/// `loaded_find` of the Bioseq of the FASTA ids `bioseq`, of a sequence whose definition lines
/// also hold `others`, for the FASTA id `asked`.
fn loaded(bioseq: &[&str], others: &[&str], asked: &str) -> LoadedFind {
    let bioseq: Vec<ParsedSeqId> = bioseq.iter().map(|&text| id(text)).collect();
    let others: Vec<ParsedSeqId> = others.iter().map(|&text| id(text)).collect();
    loaded_find(
        &bioseq,
        || bioseq.iter().chain(&others),
        &id(asked),
        NameBlockers::Unknown,
    )
}

// The Bioseq of a loaded sequence (the definition line that `GetBioseq` builds it from, here the
// local form's) is found by its handle or a weak match that surely holds, and not by an id that
// only compares equal (line RG-KB item 12i-c).
#[test]
fn a_loaded_bioseq_is_found_by_its_handle_or_a_sure_weak_match() {
    use LoadedFind::{Found, NotFound};
    // Its own handle, in any letter case of the accession.
    assert_eq!(loaded(&["gb|AB000001.1|"], &[], "gb|ab000001.1|"), Found);
    // An accession without a version finds every version of it, across the GenBank kinds.
    assert_eq!(
        loaded(&["lcl|AB1", "emb|KCW91010.1|"], &[], "gb|KCW91010|"),
        Found
    );
    // A name alone finds an id of that name with an accession.
    assert_eq!(loaded(&["gb|AAQ00001.1|NAMEQ"], &[], "gb||NAMEQ"), Found);
    // A local form's line that holds no id the scope takes: `gi|888` of `lcl|888 ^A gi|888`,
    // and a PDB id without a chain of another chain's line.
    assert_eq!(loaded(&["lcl|888"], &["gi|888"], "gi|888"), NotFound);
    assert_eq!(loaded(&["pdb|1ABC|AB"], &[], "pdb|1ABC|"), NotFound);
    // A version does not find the id without one.
    assert_eq!(loaded(&["gb|KCW91010|"], &[], "gb|KCW91010.1|"), NotFound);
}

// NCBI 2.17.0's scope finds a name alone (`gb||AB12`) for a `pir` or `prf` accession alone
// (`eOnlyName`), but where that accession packs (`pir|AB12|`) the tree of the name skips that
// match when it holds an unpacked accession of the same prefix (`gb|AB34|NAMEX`), any letter
// case: the sequence's own lines hold their handles (`RegisterIds`), so one there decides
// `NotFound`; else the rest of the run's handles decide, which LOSAT does not know (probes of
// line RG-KB item 12i-c: `-db` `pir|AB12` alone finds `lcl|AB12|gb||AB12 ^A pir|AB12`, not where
// `gb|AB34|NAMEX` or a `-parse_deflines` query `gb|AB56|NAMEQ` is in the run).
#[test]
fn a_packed_pir_accession_finds_a_name_alone_as_the_tree_decides() {
    use LoadedFind::{Found, NotFound, Unsure};
    let line = ["lcl|AB12", "gb||AB12"];
    assert_eq!(loaded(&line, &["pir|AB12|"], "pir|AB12|"), Unsure);
    assert_eq!(loaded(&line, &["prf|AB12|"], "prf|AB12|"), Unsure);
    for blocker in ["gb|AB34|NAMEX", "emb|AB34|NAMEX", "dbj|ab34|NAMEX"] {
        assert_eq!(
            loaded(&line, &["pir|AB12|", blocker], "pir|AB12|"),
            NotFound,
            "{blocker}"
        );
    }
    // Accessions that pack (with a version too), another prefix or another tree do not block.
    for other in [
        "gb|AB34|",
        "gb|AB34.1|",
        "gb|AC34|NAMEX",
        "pir|AB34|NAMEX",
        "ref|AB34|NAMEX",
    ] {
        assert_eq!(
            loaded(&line, &["pir|AB12|", other], "pir|AB12|"),
            Unsure,
            "{other}"
        );
    }
    // A name alone in the `pir` tree is blocked by that tree's accessions.
    assert_eq!(
        loaded(&["lcl|AB12", "pir||AB12"], &["pir|AB34|NAMEX"], "pir|AB12|"),
        NotFound
    );
    // Another id of the line that the scope surely takes decides first.
    assert_eq!(loaded(&["pir|AB12|", "gb||AB12"], &[], "pir|AB12|"), Found);
    // An accession that does not pack never skips the match; a GenBank accession alone never
    // takes a name alone.
    assert_eq!(
        loaded(&["lcl|PIRW1", "gb||PIRW1"], &[], "pir|PIRW1|"),
        Found
    );
    assert_eq!(loaded(&["gb||AB12"], &[], "gb|AB12|"), NotFound);
}

// Line RG-KB item 12i-d (decision KB-12id-1): `loaded_find` asks the one owner of NCBI's blocker
// rule, `mask_handle::UnpackedAccessions`, in both its answers. Not known, the sequence's own
// handles block the name (`NotFound`) exactly where the owner's set of them blocks it, and leave
// it to the rest of the run (`Unsure`) where it does not; known, a set that blocks gives
// `NotFound`, an open one `Found`.
#[test]
fn a_loaded_find_asks_the_one_owner_of_the_blocker_rule() {
    use crate::seqid::mask_handle::{handle_tree, textseq_pack_prefix, UnpackedAccessions};
    use LoadedFind::{Found, NotFound, Unsure};
    let line: Vec<ParsedSeqId> = ["lcl|AB12", "gb||AB12"]
        .iter()
        .map(|&text| id(text))
        .collect();
    let asked = id("pir|AB12|");
    let prefix = textseq_pack_prefix(asked.textseq().unwrap()).unwrap();
    let tree = handle_tree(&line[1]);
    let open = UnpackedAccessions::of([]);
    for (other, blocks) in [
        ("gb|AB34|NAMEX", true),
        ("dbj|ab34|NAMEX", true),
        ("gb|AB34|", false),
        ("gb|AC34|NAMEX", false),
        ("pir|AB34|NAMEX", false),
        ("ref|AB34|NAMEX", false),
    ] {
        let others = [id("pir|AB12|"), id(other)];
        let registered = || line.iter().chain(&others);
        let set = UnpackedAccessions::of_ids(registered());
        assert_eq!(set.blocks(tree, prefix), blocks, "{other}");
        let unknown = loaded_find(&line, registered, &asked, NameBlockers::Unknown);
        assert_eq!(unknown, if blocks { NotFound } else { Unsure }, "{other}");
        let known = loaded_find(
            &line,
            registered,
            &asked,
            NameBlockers::Known(&set, set.now()),
        );
        assert_eq!(known, if blocks { NotFound } else { Found }, "{other}");
        // The load registers its own lines' handles before the scope matches its Bioseq: they
        // block the name under known handles too, which leave it open (line RG-KB item 12i-d2).
        let opened = NameBlockers::Known(&open, open.now());
        assert_eq!(
            loaded_find(&line, registered, &asked, opened),
            if blocks { NotFound } else { Found },
            "{other}"
        );
        // Known handles that do not keep the name's tree know nothing of it: the rest of the
        // run decides where the own lines do not block (`NameBlockers::blocks_packed`).
        let unkept = UnpackedAccessions::in_trees(1 << handle_tree(&asked), []);
        assert!(!unkept.keeps(tree));
        assert_eq!(
            loaded_find(
                &line,
                registered,
                &asked,
                NameBlockers::Known(&unkept, unkept.now())
            ),
            if blocks { NotFound } else { Unsure },
            "{other}"
        );
    }
}

// Line RG-KB item 12i-d2: a database load built of the line that holds a `pir` or `prf`
// accession alone by its local form (`lcl|AB12|gb||AB12` for `pir|AB12|`) is found by the name
// alone; a Bioseq that holds the id itself, or one without that name, is not.
#[test]
fn a_bioseq_is_found_by_a_name_alone_only_without_its_own_id() {
    let by_name = |bioseq: &[&str], asked: &str| {
        let bioseq: Vec<ParsedSeqId> = bioseq.iter().map(|&text| id(text)).collect();
        found_by_name_alone(&bioseq, &id(asked))
    };
    assert!(by_name(&["lcl|AB12", "gb||AB12"], "pir|AB12|"));
    assert!(by_name(&["lcl|ABCDE12", "gb||ABCDE12"], "pir|ABCDE12|"));
    assert!(by_name(&["lcl|AB12", "emb||ab12"], "prf|AB12|"));
    assert!(!by_name(&["lcl|AB12", "gb||AB12", "pir|AB12"], "pir|AB12|"));
    assert!(!by_name(&["pir|AB12"], "pir|AB12|"));
    assert!(!by_name(&["lcl|AB12", "gb|AB12|"], "pir|AB12|"));
    assert!(!by_name(&["lcl|777"], "gi|777"));
    assert!(!by_name(&["lcl|AB12", "gb||AB12"], "pir|AB12.1|"));
}

// The generated ids of a run without `-parse_deflines` (`Query_N`, `Subject_N`) are local ids;
// a database sequence without parsed Seq-ids is `gnl|BL_ORD_ID|n`.
#[test]
fn reported_ids_match_as_their_seq_ids() {
    let local = |text| SeqId::Local(text);
    let oid = |n| SeqId::BlOrdId(Oid::of_unrestricted(n));
    let lcl = id("lcl|Query_1");
    assert!(row_matches(local("Query_1"), local("Query_1")));
    assert!(!row_matches(local("Query_1"), local("Subject_1")));
    assert!(row_matches(local("Query_1"), SeqId::Db(&lcl)));
    assert!(row_matches(oid(5), oid(5)));
    assert!(!row_matches(oid(5), oid(6)));
    assert!(!row_matches(local("Query_1"), oid(0)));
    let general = id("gnl|BL_ORD_ID|5");
    assert!(row_matches(SeqId::Db(&general), oid(5)));
    let text = id("gb|KCW91010.1|");
    assert!(!row_matches(SeqId::Db(&text), oid(5)));
    assert!(!row_matches(SeqId::Db(&text), local("Query_1")));
}

#[test]
fn row_pairs_hold_the_pairs_whose_ids_match() {
    let queries = [id("gb|KCW91010|"), id("gb|KCW91011|")];
    let subjects = [id("gb|KCW91010.1|"), id("gb|KCW91012.1|")];
    let pairs = RowPairs::of(
        [(0, 0), (0, 0), (0, 1), (1, 0), (1, 1), (0, 0)],
        |q| SeqId::Db(&queries[q as usize]),
        |s| SeqId::Db(&subjects[s as usize]),
    );
    assert!(pairs.matches(0, 0));
    assert!(!pairs.matches(0, 1));
    assert!(!pairs.matches(1, 0));
    assert!(!pairs.matches(1, 1));
    assert!(!RowPairs::default().matches(0, 0));
}

// `row_matches` compares the generated ids without building their Seq-ids
// (`defline_set::local_str_match`, `general_id_match`, `object_str_match`); `matches` of the
// built Seq-ids is the oracle: integer strings, signs and leading zeros, letter case, an integer
// and a string tag, another database (line RG-KB item 12d r11).
#[test]
fn reported_ids_match_as_their_built_seq_ids() {
    use crate::seqid::model::{Dbtag, ObjectId};
    fn built(id: SeqId<'_>) -> ParsedSeqId {
        match id {
            SeqId::Db(id) => id.clone(),
            SeqId::Local(text) => ParsedSeqId::Local(ObjectId::Str(text.as_bytes().to_vec())),
            SeqId::BlOrdId(oid) => ParsedSeqId::General(Dbtag {
                db: b"BL_ORD_ID".to_vec(),
                tag: ObjectId::Id(oid.get() as i32),
            }),
        }
    }
    let texts = [
        "Query_1",
        "query_1",
        "Subject_1",
        "5",
        "05",
        "+5",
        "-5",
        "0",
        "-0",
        "",
    ];
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let str_tag = |text: &str| ObjectId::Str(text.as_bytes().to_vec());
    let mut parsed: Vec<ParsedSeqId> = texts
        .iter()
        .map(|text| ParsedSeqId::Local(str_tag(text)))
        .collect();
    parsed.extend([
        ParsedSeqId::Local(ObjectId::Id(5)),
        ParsedSeqId::Local(ObjectId::Id(0)),
        general("BL_ORD_ID", ObjectId::Id(5)),
        general("bl_ord_id", ObjectId::Id(5)),
        general("BL_ORD_ID", str_tag("5")),
        general("BL_ORD_ID", str_tag("05")),
        general("BL_ORD_ID", ObjectId::Id(6)),
        general("OTHER", ObjectId::Id(5)),
        id("gb|KCW91010.1|"),
        id("lcl|Query_1"),
    ]);
    let mut ids: Vec<SeqId<'_>> = texts.iter().map(|&text| SeqId::Local(text)).collect();
    ids.extend([0, 5, 6].map(|n| SeqId::BlOrdId(Oid::of_unrestricted(n))));
    ids.extend(parsed.iter().map(SeqId::Db));
    let mut found = 0;
    for &a in &ids {
        for &b in &ids {
            let expected = matches(&built(a), &built(b));
            assert_eq!(row_matches(a, b), expected, "{a:?} {b:?}");
            found += usize::from(expected);
        }
    }
    // Some pairs of different forms match (a local string and a local integer, a database
    // sequence's OID and its `general` id), so the oracle is not trivially false.
    assert!(found > ids.len());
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
    // ... but not on a GenBank id (`X7-1w` keys the release, so the index skips it too).
    assert!(!holds("sp|P0C000|NAMEA_HUMAN", "gb||NAMEA_HUMAN"));
    let sp_for_gb = ReportedKeys::of(&id("sp|P0C000|NAMEA_HUMAN"), None);
    let mut index = QueryIndex::default();
    index.add(0, &id("gb||NAMEA_HUMAN"));
    assert_eq!(index.found(&sp_for_gb), None);
    // A reported id without a release takes the name of any query's id; two accessions never.
    assert!(holds("gb||NAMEQ", "gb|AAQ00001.1|NAMEQ"));
    assert!(!holds("gb|AAQ00002.1|NAMEQ", "gb|AAQ00001.1|NAMEQ"));
    // A `pir` accession alone takes a name alone where it does not pack; one that packs is not
    // sure (NCBI may skip that lookup: the weak keys find it, `weak_match_holds` refuses it).
    assert!(holds("pir|PIRW1|", "pir||PIRW1"));
    assert!(!holds("pir|AB12|", "pir||AB12"));
    let pir_packed = ReportedKeys::of(&id("pir|AB12|"), None);
    let mut pir_index = QueryIndex::default();
    pir_index.add(0, &id("pir||AB12"));
    assert_eq!(
        pir_index.found(&pir_packed),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    // A `tr|` id's release (unreviewed) is not a `sp|` id's (reviewed).
    assert!(!holds("tr|Q00041.1|NAMEW", "sp||NAMEW"));
    // The own id holds (an exact find); a local or generated id is never a weak pair.
    assert!(holds("gb|FFF00040.1|", "gb|FFF00040.1|"));
    assert!(!holds("lcl|NAMEW", "sp||NAMEW"));
    assert!(!holds("lcl|Query_1", "lcl|Query_1"));
}

/// The unpacked accessions (`mask_handle::UnpackedAccessions`) of the FASTA ids `texts`.
fn unpacked(texts: &[&str]) -> crate::seqid::mask_handle::UnpackedAccessions {
    let ids: Vec<ParsedSeqId> = texts.iter().map(|text| id(text)).collect();
    crate::seqid::mask_handle::UnpackedAccessions::of_ids(&ids)
}

// Item WKF of line RG-F3 (2026-12-06; NCBI BLAST+ 2.17.0 blast_formatter of NCBI-written
// archives, `remaining-gaps-20261112/F/f3/tmp/wkf/REPORT.md`): a `pir` or `prf` accession alone
// that packs (`pir|AB12|`) finds an id of that name alone (`gb||AB12`, `pir||AB12`) only in the
// trees that hold no unpacked accession of its prefix (`AB`) at the lookup. A2sL, G1L: a
// `gb|ABXY|NAMEY` query blocks the GenBank tree; B8L: a `pir|ABXY|` handle blocks the PIR tree
// alone, so `gb||AB12` is still found; B9L: a `gb|ABXY|` handle leaves `pir||AB12` found; K1L:
// `pir|abxy|` blocks in any letter case; A1L, B1L: no such accession, found.
#[test]
fn a_packed_pir_or_prf_accession_finds_a_name_only_in_trees_without_an_accession_of_its_prefix() {
    let finds = |held: &str, sought: &str, blockers: &[&str]| {
        let mut index = ScopeIndex::default();
        index.add(0, &id(held));
        let unpacked = unpacked(blockers);
        index.finds_with(&id(sought), NameBlockers::Known(&unpacked, unpacked.now()))
    };
    let found = Some(Finds::One(0));
    // No blocker (A1L, B1L, G0L).
    assert_eq!(finds("gb||AB12", "pir|AB12|", &[]), found);
    assert_eq!(finds("pir||AB12", "prf|AB12|", &[]), found);
    // The name's tree holds an unpacked accession of the prefix (A2sL, G1L, B9L's other half).
    assert_eq!(finds("gb||AB12", "pir|AB12|", &["gb|ABXY|NAMEY"]), None);
    assert_eq!(finds("gb||AB12", "prf|AB12|", &["emb|ABXY|"]), None);
    assert_eq!(finds("pir||AB12", "pir|AB12|", &["pir|ABXY|"]), None);
    // Per tree (B8L, B9L): another tree's accession leaves the name found.
    assert_eq!(finds("gb||AB12", "pir|AB12|", &["pir|ABXY|"]), found);
    assert_eq!(finds("pir||AB12", "pir|AB12|", &["gb|ABXY|"]), found);
    // Any letter case (K1L), of the blocker or of the sought prefix.
    assert_eq!(finds("pir||AB12", "pir|AB12|", &["pir|abxy|"]), None);
    assert_eq!(finds("pir||AB12", "pir|ab12|", &["pir|ABXY|"]), None);
    // Not a blocker: an accession of another prefix, a packed accession, an id without one.
    assert_eq!(
        finds("gb||AB12", "pir|AB12|", &["gb|ACXY|", "gb|AXYZ|"]),
        found
    );
    assert_eq!(finds("gb||AB12", "pir|AB12|", &["gb|AB000011|"]), found);
    assert_eq!(
        finds("gb||AB12", "pir|AB12|", &["gb||ABXY", "lcl|ABXY"]),
        found
    );
    // An accession that does not pack is never blocked.
    assert_eq!(finds("gb||ABXY", "pir|ABXY|", &["gb|ABXYZ|"]), found);
    // Without the handles known, every tree's key is kept (`weak_keys`).
    let mut index = ScopeIndex::default();
    index.add(0, &id("gb||AB12"));
    assert_eq!(index.finds(&id("pir|AB12|")), found);
}

/// `weak_match_holds_with`: the exact rule takes a packed `pir` or `prf` accession's name match
/// where the name's tree is known not to block it; not sure (`false`) where the handles are not
/// known, as before.
#[test]
fn the_exact_weak_rule_takes_the_name_match_where_the_handles_leave_it_open() {
    let holds = |reported: &str, query: &str, blockers: &[&str]| {
        let unpacked = unpacked(blockers);
        let blockers = NameBlockers::Known(&unpacked, unpacked.now());
        weak_match_holds_with(&id(reported), &id(query), blockers)
    };
    assert!(holds("pir|AB12|", "gb||AB12", &[]));
    assert!(holds("pir|AB12|", "gb||AB12", &["pir|ABXY|"]));
    assert!(!holds("pir|AB12|", "gb||AB12", &["gb|ABXY|NAMEY"]));
    assert!(!holds("pir|AB12|", "pir||AB12", &["pir|abxy|"]));
    assert!(holds("pir|ABXY|", "gb||ABXY", &["gb|ABXYZ|"]));
    assert!(!weak_match_holds(&id("pir|AB12|"), &id("gb||AB12")));
    assert!(weak_match_holds(&id("pir|ABXY|"), &id("gb||ABXY")));
}

/// `UnpackedAccessions::blocks`: whether a tree holds an unpacked accession that starts with the
/// prefix in any letter case (`GoodPrefix` at `m_ByAcc.lower_bound`).
#[test]
fn unpacked_accessions_block_a_prefix_per_tree_in_any_letter_case() {
    let held = unpacked(&["gb|ABXY|", "gb|AC1234567890123|", "pir|zz9|", "sp|P01|NAME"]);
    assert!(held.blocks(4, b"AB"));
    assert!(held.blocks(4, b"ab"));
    assert!(held.blocks(4, b"ABX"));
    assert!(!held.blocks(4, b"ABZ"));
    assert!(!held.blocks(4, b"AA"));
    assert!(held.blocks(4, b"AC"));
    assert!(!held.blocks(6, b"AB"));
    assert!(held.blocks(6, b"Z"));
    assert!(held.blocks(7, b"P"));
    assert!(!held.blocks(13, b"P"));
}

/// `UnpackedAccessions::blocks_until`: a lookup sees the accessions noted by its moment, each at
/// its first note (probe D1L with `PRE_FETCH_SEQS_LIMIT=0`: a later load's `gb|ABXY|NAMEY` does
/// not block the description's earlier display-id lookup); the start set is at moment 0.
#[test]
fn unpacked_accessions_block_from_the_moment_of_their_first_note() {
    let mut held = unpacked(&["pir|ZZ1|"]);
    let start = held.now();
    held.add_ids([&id("gb|AB000011|"), &id("gb||ABXY")]);
    let first = held.now();
    held.add_ids([&id("gi|6"), &id("gb|ABXY|NAMEY")]);
    let second = held.now();
    held.add_ids([&id("gb|abxy|"), &id("pir|ZZ2|")]);
    assert!(start < first && first < second && second < held.now());
    assert!(!held.blocks_until(4, b"AB", start));
    assert!(!held.blocks_until(4, b"AB", first));
    assert!(held.blocks_until(4, b"AB", second));
    assert!(held.blocks_until(4, b"ab", held.now()));
    assert!(held.blocks(4, b"AB"));
    // The start set blocks at every moment; a later note of it keeps its first moment.
    assert!(held.blocks_until(6, b"ZZ", start));
    assert!(!held.blocks_until(6, b"ZZ2", second));
    assert!(held.blocks_until(6, b"ZZ2", held.now()));
    // A lookup at a moment sees the name found only before the blocker's note.
    let mut index = ScopeIndex::default();
    index.add(0, &id("gb||AB12"));
    let finds = |moment| index.finds_with(&id("pir|AB12|"), NameBlockers::Known(&held, moment));
    assert_eq!(finds(first), Some(Finds::One(0)));
    assert_eq!(finds(second), None);
}

/// `asks_name_blockers`: only a `pir` or `prf` accession alone that packs asks the handles'
/// unpacked accessions; and `ScopeIndex::only_name_trees` names the trees of the ids added with a
/// name and nothing else, the only trees whose accessions can block a lookup there (item WKF's
/// cost round: the other trees' accessions are not kept, `UnpackedAccessions::in_trees`).
#[test]
fn only_packed_pir_or_prf_accessions_alone_ask_the_blockers_of_the_name_only_trees() {
    for asks in ["pir|AB12|", "prf|AB12|", "pir|ab12|"] {
        assert!(asks_name_blockers(&id(asks)), "{asks}");
    }
    for not in [
        "pir|ABXY|",
        "pir|AB12.1|",
        "pir|AB12|NAME",
        "pir||AB12",
        "gb|AB12|",
        "sp|P01234|",
        "gi|6",
        "lcl|AB12",
    ] {
        assert!(!asks_name_blockers(&id(not)), "{not}");
    }
    let mut index = ScopeIndex::default();
    assert_eq!(index.only_name_trees(), 0);
    index.add(0, &id("sp|P01234.1|NAME_HUMAN"));
    index.add(1, &id("gb|AB000011.1|"));
    assert_eq!(index.only_name_trees(), 0);
    index.add(2, &id("pir||S12345"));
    index.add(3, &id("gb||AB12"));
    let (pir, gb) = (handle_tree(&id("pir||X")), handle_tree(&id("gb||X")));
    assert_eq!(index.only_name_trees(), (1 << pir) | (1 << gb));
    // A tree that the set does not keep blocks nothing: `gb|ABXY|` noted into a set of the PIR
    // tree alone leaves `pir|AB12|` finding `gb||AB12`, as with no handle at all.
    let mut held = crate::seqid::mask_handle::UnpackedAccessions::in_trees(1 << pir, []);
    held.add_ids([&id("gb|ABXY|NAMEY")]);
    let mut names = ScopeIndex::default();
    names.add(0, &id("gb||AB12"));
    assert_eq!(
        names.finds_with(&id("pir|AB12|"), NameBlockers::Known(&held, held.now())),
        Some(Finds::One(0))
    );
}

/// The handle of the FASTA id `text` for the item `item`, of the rank `rank` ([`weak_pick`]).
fn weak(text: &str, rank: Option<u64>, item: usize) -> WeakHandle {
    WeakHandle::of(&id(text), rank, item)
}

// Item WKF-L3 of line RG-F3 (2026-12-09; NCBI BLAST+ 2.17.0 blast_formatter of the edge archives
// `P_pg`, `P_gp`, `P_pge` and `P_epg`, rc 0, `pir|AB12|` as the subject id): NCBI walks its set
// of the handles that the id matches weakly, the one that packs (`gb|AB12.1|`) first, the others
// after it in the order their records were made, and takes each one unless the one it took before
// is better; a handle of another tree is never worse, so the last made of `prf||AB12` and
// `emb||AB12` wins, and `emb||AB12` made before `gb|AB12.1|`'s turn is kept out by it.
#[test]
fn weak_pick_walks_the_packed_handles_first_then_the_others_by_rank() {
    assert!(weak("gb|AB12.1|", None, 0).traits.order < weak("prf||AB12", None, 0).traits.order);
    // `P_pg` and `P_gp`: either order of creation.
    for (prf, gb) in [(0, 1), (1, 0)] {
        let mut handles = [
            weak("prf||AB12", Some(prf), 0),
            weak("gb|AB12.1|", Some(gb), 1),
        ];
        assert_eq!(weak_pick(&mut handles), Some(Finds::One(0)));
        let mut unknown = handles.map(|handle| WeakHandle {
            rank: None,
            ..handle
        });
        assert_eq!(weak_pick(&mut unknown), Some(Finds::One(0)));
    }
    // `P_pge`: prf, gb.1, emb.
    let pge = [
        weak("prf||AB12", Some(0), 0),
        weak("gb|AB12.1|", Some(1), 1),
        weak("emb||AB12", Some(2), 2),
    ];
    assert_eq!(weak_pick(&mut pge.clone()), Some(Finds::One(2)));
    // `P_epg`: emb, prf, gb.1.
    let epg = [
        weak("emb||AB12", Some(0), 0),
        weak("prf||AB12", Some(1), 1),
        weak("gb|AB12.1|", Some(2), 2),
    ];
    assert_eq!(weak_pick(&mut epg.clone()), Some(Finds::One(1)));
    // Ranks not known, or two of one rank: either of the two that do not pack may be last.
    for mut handles in [
        pge.map(|handle| WeakHandle {
            rank: None,
            ..handle
        }),
        [
            pge[0],
            pge[1],
            WeakHandle {
                rank: Some(0),
                ..pge[2]
            },
        ],
        [
            pge[0],
            pge[1],
            WeakHandle {
                rank: None,
                ..pge[2]
            },
        ],
    ] {
        assert_eq!(weak_pick(&mut handles), Some(Finds::Several));
    }
    // Both of the item of the one Bioseq: one.
    let mut same = [
        weak("prf||AB12", None, 4),
        weak("gb|AB12.1|", None, 1),
        weak("emb||AB12", None, 4),
    ];
    assert_eq!(weak_pick(&mut same), Some(Finds::One(4)));
    assert_eq!(weak_pick(&mut []), None);
}

// Item WKF-L3 of line RG-F3: `IsBetter` (one tree, a version above the other's or the only one)
// keeps a handle out of the walk where the one taken before is better, whatever the order of the
// others; a pick before a group stays where it is better than each of the group's.
#[test]
fn weak_pick_skips_a_handle_that_the_one_taken_before_is_better_than() {
    let (two, one) = ("gb|AB000011.2|NAMEA", "gb|AB000011.1|NAMEB");
    for ranks in [[Some(0), Some(1)], [Some(1), Some(0)], [None, None]] {
        let mut handles = [weak(two, ranks[0], 0), weak(one, ranks[1], 1)];
        assert_eq!(weak_pick(&mut handles), Some(Finds::One(0)), "{ranks:?}");
    }
    // A version beats none.
    let mut handles = [weak("gb|AB000011|NAMEC", None, 0), weak(one, None, 1)];
    assert_eq!(weak_pick(&mut handles), Some(Finds::One(1)));
    // One version in one tree (`emb|` is GenBank's), or another tree: the order decides.
    let mut handles = [weak(one, None, 0), weak("emb|AB000011.1|NAMED", None, 1)];
    assert_eq!(weak_pick(&mut handles), Some(Finds::Several));
    for (ranks, item) in [([1, 0], 0), ([0, 1], 1)] {
        let mut handles = [
            weak(one, Some(ranks[0]), 0),
            weak("prf||NAMEB", Some(ranks[1]), 1),
        ];
        assert_eq!(weak_pick(&mut handles), Some(Finds::One(item)), "{ranks:?}");
    }
    // The packed `gb|AB000011.2|` walked first is better than each handle of the group after it.
    let mut handles = [
        weak("gb|AB000011.1|NAMEE", None, 1),
        weak("gb|AB000011|NAMEF", None, 2),
        weak("gb|AB000011.2|", None, 0),
    ];
    assert_eq!(weak_pick(&mut handles), Some(Finds::One(0)));
}

// Item WKF-L3 of line RG-F3: the picks after a group walked in an order not known
// (`group_picks`) are the last handles of the walks of every order of the group, from each pick
// before it; checked against those walks for every group of up to four handles of two trees and
// three versions, each of up to three also where NCBI's set may not hold it (`sure` false).
#[test]
fn group_picks_end_where_some_order_of_the_group_ends() {
    let kinds: Vec<(u8, Option<i32>)> = [0, 1]
        .into_iter()
        .flat_map(|tree| [None, Some(1), Some(2)].map(|version| (tree, version)))
        .collect();
    let handle = |(tree, version): (u8, Option<i32>), order: u64| WeakHandle {
        traits: HandleTraits {
            tree,
            version,
            order,
        },
        rank: None,
        at_most: false,
        item: 0,
        sure: true,
    };
    fn orders(rest: &mut Vec<usize>, done: &mut Vec<usize>, each: &mut dyn FnMut(&[usize])) {
        if rest.is_empty() {
            each(done);
        }
        for at in 0..rest.len() {
            let next = rest.remove(at);
            done.push(next);
            orders(rest, done, each);
            done.pop();
            rest.insert(at, next);
        }
    }
    // Every handle surely held for groups of four; of up to three, each surely held or not
    // (`unsure`: a bit per handle).
    let groups = (1..=4u32).flat_map(|size| {
        let sets = if size == 4 { 1 } else { 1usize << size };
        (0..sets).map(move |unsure| (size, unsure))
    });
    for (size, unsure) in groups {
        for code in 0..kinds.len().pow(size) {
            let mut group = Vec::new();
            let mut rest = code;
            for _ in 0..size {
                group.push(kinds[rest % kinds.len()]);
                rest /= kinds.len();
            }
            for start in std::iter::once(None).chain(kinds.iter().copied().map(Some)) {
                // The pick before the group at 0, the group after it.
                let mut handles = vec![handle(start.unwrap_or((0, None)), 0)];
                handles.extend(group.iter().enumerate().map(|(at, &kind)| WeakHandle {
                    sure: unsure >> at & 1 == 0,
                    ..handle(kind, 1)
                }));
                let before = start.map(|_| 0);
                let mut walked = Vec::new();
                orders(
                    &mut (1..handles.len()).collect(),
                    &mut Vec::new(),
                    &mut |order| {
                        // Each set: without the handles of `left_out`, which it may not hold.
                        for left_out in 0..=unsure {
                            if left_out & !unsure != 0 {
                                continue;
                            }
                            let mut pick: Option<usize> = before;
                            for &at in order {
                                if left_out >> (at - 1) & 1 == 0
                                    && !pick
                                        .is_some_and(|pick| handles[pick].is_better(&handles[at]))
                                {
                                    pick = Some(at);
                                }
                            }
                            walked.push(pick);
                        }
                    },
                );
                walked.sort_unstable();
                walked.dedup();
                let mut picks = Vec::new();
                group_picks(&handles, 1..handles.len(), &[before], &mut picks);
                picks.sort_unstable();
                assert_eq!(picks, walked, "{start:?} then {group:?}, unsure {unsure:b}");
            }
        }
    }
}

// Item WKF-L3 of line RG-F3: a handle whose record has its rank at most (`at_most`) lies before
// each made after it, at any place among those made before. `weak_ends` gives the last handles of
// the walks of those orders for one such handle; for several no fewer (it takes every order).
#[test]
fn a_handle_of_a_rank_at_most_is_walked_at_each_place_up_to_its_own() {
    let kinds: Vec<(u8, Option<i32>)> = [0, 1]
        .into_iter()
        .flat_map(|tree| [None, Some(1), Some(2)].map(|version| (tree, version)))
        .collect();
    for (size, at_most) in (1..=4u32).flat_map(|size| (0..1usize << size).map(move |at| (size, at)))
    {
        for code in 0..kinds.len().pow(size) {
            let mut handles: Vec<WeakHandle> = (0..size)
                .map(|at| {
                    let (tree, version) = kinds[code / kinds.len().pow(at) % kinds.len()];
                    WeakHandle {
                        traits: HandleTraits {
                            tree,
                            version,
                            order: 1,
                        },
                        rank: Some(u64::from(at)),
                        at_most: at_most >> at & 1 == 1,
                        item: at as usize,
                        sure: true,
                    }
                })
                .collect();
            // The orders: each handle made, put last, or at any place where it is `at_most`.
            let mut orders: Vec<Vec<usize>> = vec![Vec::new()];
            for (at, handle) in handles.iter().enumerate() {
                orders = (orders.iter())
                    .flat_map(|order| {
                        let first = if handle.at_most { 0 } else { at };
                        (first..=at).map(move |to| {
                            let mut order = order.clone();
                            order.insert(to, at);
                            order
                        })
                    })
                    .collect();
            }
            let mut walked: Vec<Option<usize>> = (orders.iter())
                .map(|order| {
                    order.iter().fold(None, |pick: Option<usize>, &at| {
                        let kept = pick.filter(|&pick| handles[pick].is_better(&handles[at]));
                        kept.or(Some(at))
                    })
                })
                .collect();
            walked.sort_unstable();
            walked.dedup();
            let ends = weak_ends(&mut handles);
            if at_most.count_ones() < 2 {
                assert_eq!(ends, walked, "{code} of {size}, at most {at_most:b}");
            } else {
                assert!(
                    walked.iter().all(|end| ends.contains(end)),
                    "{code} of {size}"
                );
            }
        }
    }
}

// Item WKF-L3 of line RG-F3: a record's rank is that of the first Seq-id of its info (a packed
// accession's family shares one), the next rank; none past the first archive object;
// `AddedHandles::finds` walks the handles in those ranks (`P_pge`: `emb||AB12`, made last).
#[test]
fn handle_ranks_follow_the_first_seq_id_of_each_record() {
    let mut ranks = HandleRanks::default();
    ranks.add(&id("lcl|first"));
    ranks.add(&id("prf||AB12"));
    ranks.add(&id("gb|AB000011.1|"));
    ranks.add(&id("emb||AB12"));
    ranks.add(&id("prf||AB12"));
    assert_eq!(ranks.rank(&id("lcl|first")), None);
    assert_eq!(ranks.rank(&id("prf||AB12")), Some(0));
    assert_eq!(ranks.rank(&id("gb|AB000011.1|")), Some(1));
    assert_eq!(ranks.rank(&id("emb|AB000099.1|")), Some(1));
    assert_eq!(ranks.rank(&id("gb|AB000011.2|")), None);
    assert_eq!(ranks.rank(&id("emb||AB12")), Some(2));
    assert_eq!(HandleRanks::default().rank(&id("prf||AB12")), None);
    let later = HandleRanks::of(false, [&id("prf||AB12")]);
    assert_eq!(later.rank(&id("prf||AB12")), None);
    let added = ["prf||AB12", "gb|AB12.1|", "emb||AB12"].map(id);
    let ids_of = |item: usize| [&added[item]];
    let handles = AddedHandles::new(added.iter().enumerate(), ids_of);
    let made = HandleRanks::of(true, &added);
    let held = crate::seqid::mask_handle::UnpackedAccessions::of([]);
    let blockers = NameBlockers::Known(&held, held.now());
    let sought = id("pir|AB12|");
    assert_eq!(
        handles.finds(&sought, blockers, &made, ids_of),
        Some(Finds::One(2))
    );
    assert_eq!(
        handles.finds(&sought, blockers, &HandleRanks::default(), ids_of),
        Some(Finds::Several)
    );
    // The 4th `-subject` Bioseq's first record may lie in freed memory: its rank at most.
    let mut ranks = HandleRanks::default();
    let made = [
        "lcl|a",
        "sp|P00001.1|",
        "emb|P12345.1|",
        "tpg|P12345.1|",
        "prf||AB12",
    ];
    for (nth, text) in (1..).zip(made) {
        let ids = [id(text), id("sp|P00001.1|")];
        ranks.add_bioseq(&ids, !takes_outgrown_list(nth, 32));
    }
    let ranked = made.map(|text| ranks.rank(&id(text)));
    assert_eq!(ranked, [None, Some(0), Some(1), Some(2), Some(3)]);
    let at_most = made.map(|text| ranks.at_most(&id(text)));
    assert_eq!(at_most, [false, false, false, true, false]);
    // Two picks by where it lies; one where a record made after it ends the walk.
    let held = ["emb|P12345.1|", "tpg|P12345.1|"].map(id);
    let tie = [(&held[0], 0), (&held[1], 1)];
    assert_eq!(weak_match_choice_in(&tie, &ranks), None);
    let last = id("sp|P12345.1|");
    ranks.add(&last);
    assert_eq!(
        weak_match_choice_in(&[tie[0], tie[1], (&last, 2)], &ranks),
        Some(2)
    );
    let places = |entry| (1..5000).filter(move |nth| takes_outgrown_list(*nth, entry));
    let of_subjects: Vec<usize> = places(32).take(6).collect();
    assert_eq!(of_subjects, [4, 66, 130, 131, 258, 259]);
    assert_eq!(places(32).next_back(), Some(2050 + 25));
    let of_queries: Vec<usize> = places(8).take(4).collect();
    assert_eq!(of_queries, [10, 258, 514, 515]);
}
