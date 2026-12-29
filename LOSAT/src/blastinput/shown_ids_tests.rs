use super::*;
use crate::seqid::relation::ReportedKeys;

const REFUSED: OfSeveral = OfSeveral::Refused;
const FIRST: OfSeveral = OfSeveral::FirstAdded;

fn ids(text: &str) -> BelievedIds {
    let ids = crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap();
    BelievedIds::new(
        ids.into_iter().flatten().collect(),
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    )
}

fn but(aligns: bool, sam: bool) -> OfSeveral {
    OfSeveral::FirstAddedBut(ButIn { aligns, sam })
}

/// The record of a query of the ids `ids`.
fn record(ids: &BelievedIds) -> QueryRecordRef<'_> {
    QueryRecordRef {
        believed: Some(ids),
        local_id: "",
        title: b"",
        length: 3,
        letters: b"MKV",
        source: None,
    }
}

/// The ids of each of `texts` (separated by a space).
fn all(texts: &str) -> Vec<BelievedIds> {
    texts.split_whitespace().map(ids).collect()
}

/// What the `-subject` records `records` and the queries `queries` tell of a find of several.
fn told(records: &str, queries: &str) -> OfSeveral {
    let (records, queries) = (all(records), all(queries));
    ShownIds::of_queries(&queries).read_to(
        queries.len(),
        records.iter().flat_map(|ids| &ids.ids),
        &|item| Some(record(queries.get(item)?)),
    )
}

// Line RG-XT item X7-2g-R3, review RVR3H H2 (NCBI BLAST+ 2.17.0, 2026-12-28: blastp, blastn and
// tblastx): a packed GenBank, EMBL or DDBJ accession shows with the type first read of its prefix,
// number of digits and version, whatever its number, the records' before the queries'; a name or a
// patent with the letters first read of its handle.
#[test]
fn a_run_shows_an_id_as_its_handle_was_first_read() {
    let own = "gb|KCW91004.1|";
    for (records, queries, wanted) in [
        (own, "gb|KCW91004.1| gb|KCW91004.1|", FIRST),
        (
            own,
            "gb|KCW91004.1| gb|KCW91004.1| emb|KCW91009.1|",
            REFUSED,
        ),
        (own, "gb|KCW91004.1| dbj|KCW91009.1|", REFUSED),
        (own, "gb|KCW91004.1| gi|5|emb|KCW91009.1|", REFUSED),
        ("emb|KCW91009.1| gb|KCW91004.1|", own, REFUSED),
        ("lcl|a", "gb|KCW91004.1| emb|KCW91009.1|", REFUSED),
        // Another prefix, number of digits or version, or a name: another type.
        (own, "gb|KCW91004.1| emb|CAA00009.1|", FIRST),
        (own, "gb|KCW91004.1| emb|KCW091009.1|", FIRST),
        (own, "gb|KCW91004.1| emb|KCW91009.2|", FIRST),
        (own, "gb|KCW91004.1| emb|KCW91009|", FIRST),
        (own, "gb|KCW91004.1| emb|KCW91009.1|NAMEC", FIRST),
        ("ref|NP_000001.1|", "sp|P12345| pir|AB1234|", FIRST),
        // One handle, two spellings.
        ("gb||namea", "gb||NAMEA", REFUSED),
        ("pat|US|RE33188|1", "pat|us|RE33188|1", REFUSED),
        ("lcl|abc gb|kcw91004.1|", "lcl|ABC gb|KCW91004.1|", FIRST),
        // The queries of one key: a repeat of another handle, and of the first one's.
        (own, "gb|KCW91004.1| gb|KCW91004.1|NAMEA", REFUSED),
        (own, "gb|KCW91004.1| tpe|KCW91004.1|", REFUSED),
        (own, "gb|KCW91004.1| emb|KCW91004.1|", but(true, false)),
    ] {
        assert_eq!(told(records, queries), wanted, "{records}; {queries}");
    }
    let long = |end| format!("gnl|DB|{}{end}", "a".repeat(63));
    let (first, other) = (long("b"), long("B"));
    assert_eq!(told(&first, &other), REFUSED);
    assert_eq!(told("gnl|DB|ab", "gnl|db|AB"), FIRST);
    // The first 64 letters are each id's own; the rest is that of the first id of the database, the
    // tag's letters and its number of digits (review RVR3I I3, blastp).
    let general = |end| format!("gnl|{}|{}{end}", "d".repeat(23), "p".repeat(44));
    for (other, wanted) in [
        ("ABC125", REFUSED),
        ("abc125", FIRST),
        ("ABC1250", FIRST),
        ("ABD125", FIRST),
        ("ABC12", FIRST),
    ] {
        let queries = format!("{0} {0} {1}", general("abc123"), general(other));
        assert_eq!(told(&general("abc123"), &queries), wanted, "{other}");
    }
    let database = |end, tag| format!("gnl|{}{end}|{tag}", "d".repeat(64));
    assert_eq!(told(&database("a", 7), &database("A", 9)), REFUSED);
    assert_eq!(told(&database("a", 7), &database("a", 9)), FIRST);
}

// Review RVR3H H1 (NCBI BLAST+ 2.17.0, 2026-12-28, blastn -outfmt 17): SAM names a query that
// repeats an earlier one by the accession of that one's Bioseq, or by its spelling of the id.
#[test]
fn sam_names_a_repeat_by_the_first_ones_bioseq() {
    for (queries, wanted) in [
        ("gi|5|gb|KCW91004.1| gi|5|", but(false, true)),
        ("gi|5|gb|KCW91004.1| gi|5|gb|KCW91004.1|", FIRST),
        ("gi|5|gb|KCW91004.1| gb|KCW91004.1|", FIRST),
        ("gi|5|gb|kcw91004.1| gi|5|gb|KCW91004.1|", FIRST),
        ("gb|KCW91004.1| gi|5|gb|KCW91004.1|", FIRST),
        ("gi|5|gb|KCW91004.1|NAMEA gi|5|", but(false, true)),
        ("gi|5| gi|5|", FIRST),
        ("pat|US|RE33188|1 pat|US|RE33188|1", FIRST),
        ("pat|US|RE33188|1 pat|us|RE33188|1", but(true, true)),
        ("pir||NAM12 pir||nam12", but(true, true)),
        ("pir|AB1234|NAM12 pir|AB1234|nam12", but(true, false)),
        ("lcl|abc lcl|ABC", FIRST),
        // A type shows in no SAM name.
        ("gb|KCW91004.1| emb|KCW91004.1|", but(true, false)),
    ] {
        assert_eq!(told("lcl|z", queries), wanted, "{queries}");
    }
}

// Review RVR3H H3: a run of many batches reads each query once, and an earlier batch asked again is
// told what it was told before.
#[test]
fn each_query_is_read_once_whatever_the_batches() {
    let queries = all(
        "gb|KCW91004.1| lcl|a gi|5|gb|KCW91005.1| emb|KCW91004.1| gi|5| lcl|b emb|KCW91009.1| lcl|c",
    );
    let wanted = [
        FIRST,
        FIRST,
        FIRST,
        FIRST,
        but(true, false),
        but(true, true),
        but(true, true),
        REFUSED,
        REFUSED,
    ];
    let shown = ShownIds::of_queries(&queries);
    let asked = std::cell::RefCell::new(Vec::new());
    let records = ids("gb|KCW91004.1|");
    let given = std::cell::Cell::new(0);
    for end in (0..=queries.len()).chain([4, 7]) {
        let records = records.ids.iter().inspect(|_| given.set(given.get() + 1));
        let told = shown.read_to(end, records, &|item| {
            asked.borrow_mut().push(item);
            Some(record(&queries[item]))
        });
        assert_eq!(told, wanted[end], "{end}");
    }
    // A repeat reads the query that it repeats too.
    assert_eq!(*asked.borrow(), [0, 1, 2, 3, 0, 4, 2, 5, 6, 7]);
    assert_eq!(given.get(), 1);
}

// A run that first finds a record at a later batch, whose caller no longer holds the queries before,
// and a repeat of a query that is gone: any of their ids may show otherwise.
#[test]
fn a_query_that_is_gone_refuses_a_find_of_several() {
    let queries = all("lcl|a gb|KCW91004.1| lcl|b gb|KCW91004.1|");
    let none = || std::iter::empty::<&ParsedSeqId>();
    let from = |first: usize| {
        let queries = &queries;
        move |item: usize| (item >= first).then(|| record(&queries[item]))
    };
    assert_eq!(
        ShownIds::of_queries(&queries).read_to(4, none(), &from(0)),
        FIRST
    );
    assert_eq!(
        ShownIds::of_queries(&queries).read_to(4, none(), &from(2)),
        REFUSED
    );
    // Without the repeat too.
    assert_eq!(
        ShownIds::of_queries(&queries).read_to(3, none(), &from(2)),
        REFUSED
    );
    let shown = ShownIds::of_queries(&queries);
    assert_eq!(shown.read_to(2, none(), &from(0)), FIRST);
    assert_eq!(shown.read_to(3, none(), &from(2)), FIRST);
    assert_eq!(shown.read_to(4, none(), &from(2)), REFUSED);
}

// The first added of several queries, batch by batch, is that of the handles of every query read
// (`AddedHandles`): the queries that the index tells to have a key of the id are asked for alone, each
// once, and none where a batch adds no such query.
#[test]
fn the_first_added_of_several_is_found_batch_by_batch() {
    let queries = all(
        "lcl|a gb|KCW91004.1| lcl|b gb|KCW91004.1| lcl|A gb|KCW91004.2| gb|KCW91004.2| \
         lcl|c gb||NAMEA pir|AB1234| prf||NAM12 lcl|d gb|KCW91004.3|",
    );
    let records: Vec<(ParsedSeqId, ReportedKeys)> = [
        "lcl|a",
        "gb|KCW91004.1|",
        "gb|KCW91004.1|NAMEA",
        "gb|KCW91004|",
        "pir|AB1234|NAM12",
        "lcl|c",
    ]
    .map(|id| {
        let id = ids(id).best;
        let keys = ReportedKeys::of(&id, None);
        (id, keys)
    })
    .into();
    let shown = ShownIds::of_queries(&queries);
    let asked = std::cell::RefCell::new(Vec::new());
    let mut several = 0;
    // The last asks an earlier batch again.
    for end in (1..=queries.len()).chain([4]) {
        let index = crate::blastinput::query_batch::index_of_shown(
            queries[..end].iter().map(|query| ("", Some(query))),
        );
        let finds = QueryFinds::Index(&index);
        let of_item = |item: usize| {
            asked.borrow_mut().push(item);
            Some(record(queries.get(item)?))
        };
        for (at, (id, keys)) in (0..).zip(&records) {
            let ids_of = |item: usize| queries[item].ids.iter();
            let every = || (0..end).flat_map(|item| ids_of(item).map(move |id| (item, id)));
            let wanted = finds.first_added((&OwnKeys::of(id), id), &OnceCell::new(), every, ids_of);
            let taken = shown.first_added(
                finds,
                (at, true),
                (id, [&keys.own, &keys.weak]),
                end,
                &of_item,
            );
            assert_eq!(taken, wanted, "{id:?} of {end}");
            several += usize::from(finds.found(keys).is_some_and(|found| {
                matches!(found, crate::seqid::relation::Found::Several { .. })
            }));
        }
    }
    assert!(several > 10, "{several}");
    let mut once = asked.borrow().clone();
    once.sort_unstable();
    once.dedup();
    assert_eq!(once.len(), asked.borrow().len(), "{:?}", asked.borrow());
    assert!(!once.contains(&2) && !once.contains(&11), "{once:?}");
    // Nor one that repeats an earlier one.
    assert!(
        ![3, 4, 6].iter().any(|repeat| once.contains(repeat)),
        "{once:?}"
    );
}

// A find of several, one of which the caller no longer holds: no query is told, also of those that a
// later batch adds; one that was read before it went is.
#[test]
fn a_query_that_is_gone_is_not_the_first_added() {
    let queries = all("gb|KCW91004.1| gb|KCW91004.1|NAMEA lcl|a gb|KCW91004.1|NAMEA");
    let id = ids("gb|KCW91004.1|").best;
    let keys = ReportedKeys::of(&id, None);
    let index = crate::blastinput::query_batch::index_of_shown(
        queries.iter().map(|query| ("", Some(query))),
    );
    let taken = |shown: &ShownIds, end: usize, first: usize| {
        shown.first_added(
            QueryFinds::Index(&index),
            (0, true),
            (&id, [&keys.own, &keys.weak]),
            end,
            &|item| (item >= first).then(|| record(&queries[item])),
        )
    };
    let shown = ShownIds::default();
    assert_eq!(taken(&shown, 2, 0), Some(0));
    assert_eq!(taken(&shown, 4, 2), Some(0));
    let shown = ShownIds::default();
    assert_eq!(taken(&shown, 2, 1), None);
    assert_eq!(taken(&shown, 4, 1), None);
}
