use super::*;
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::archive::bioseq::SeqLocStrand;

fn believed(text: &str) -> BelievedIds {
    BelievedIds::new(
        crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .flatten()
            .collect(),
        SeqLocStrand::Unknown,
    )
}

/// The first Seq-id of `text`, as a reported Seq-align id.
fn id(text: &str) -> crate::seqid::model::ParsedSeqId {
    believed(text).ids[0].clone()
}

fn keys(text: &str) -> crate::seqid::relation::ReportedKeys {
    let mut keys = Vec::new();
    for id in &believed(text).ids {
        crate::seqid::defline_set::scope_keys(id, &mut keys);
    }
    crate::seqid::relation::ReportedKeys {
        own: keys,
        ..Default::default()
    }
}

/// The run's searched queries `records` (ids, title, length) as `FoundShown::note` reads them.
fn records<'a>(
    records: &'a [(BelievedIds, &'static [u8], usize)],
) -> impl Fn(usize) -> Option<QueryRecordRef<'a>> {
    move |h| {
        records
            .get(h)
            .map(|(believed, title, length)| QueryRecordRef {
                own: None,
                believed: Some(believed),
                local_id: "",
                title,
                length: *length,
                letters: &[],
                source: None,
            })
    }
}

#[test]
fn notes_the_query_of_the_span_that_holds_the_id() {
    let queries = [
        (believed("lcl|qq2"), &b"query two"[..], 270),
        (believed("gb|AAQ00001.1|"), &b"query one"[..], 179),
    ];
    let mut seen = FoundShown::default();
    assert!(seen.is_empty());
    assert_eq!(
        seen.numbered_from(0).of(0, 7).map(FoundBioseq::length),
        None
    );
    seen.note(
        0,
        7,
        (&keys("gb|AAQ00001.1|"), &id("gb|AAQ00001.1|")),
        0..usize::MAX,
        0..usize::MAX,
        records(&queries),
        true,
    )
    .unwrap();
    let found = seen.of(0, 7).unwrap();
    assert_eq!(found.length(), 179);
    assert_eq!(found.tabular_ids()[0], b"gb|AAQ00001.1|".to_vec());
    assert_eq!(found.tabular_ids()[2], b"AAQ00001.1".to_vec());
    assert_eq!(found.taxonomy().taxid, 0);
    // Another query of the span reports the same sequence: the same holder.
    seen.note(
        1,
        7,
        (&keys("gb|AAQ00001.1|"), &id("gb|AAQ00001.1|")),
        0..usize::MAX,
        0..usize::MAX,
        records(&queries),
        true,
    )
    .unwrap();
    assert!(std::ptr::eq(seen.of(0, 7).unwrap(), seen.of(1, 7).unwrap()));
    // By the call's queries: a call that starts at the run's query 1.
    let from = seen.numbered_from(1);
    assert!(from.any());
    assert_eq!(from.of(0, 7).map(FoundBioseq::length), Some(179));
    assert!(from.of(0, 8).is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 458-466
/// Line RG-XT item qloc-ownid: NCBI's reader adds a query's whole record to its scope and searches
/// the interval of its `-query_loc` location, so a reported sequence that the scope finds as a
/// located query shows the whole record's length and letters (probe `bp.D.own` of the item:
/// `slen` 160 with `-query_loc 11-150`). The record that the checks give (`QueryRecordRef::of`) is
/// the whole one where the range cut it, as read where it searches the record whole, and the
/// Bioseq that a find notes holds it.
#[test]
fn a_located_query_is_found_as_its_whole_record() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let read = |fasta: &[u8], parse_deflines: bool| {
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(parse_deflines);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let records = read(b">lcl|qloc1 located\nMKVLAGHIKL\n", true);
    // `-query_loc 3-6`: the searched letters.
    let cut = records[0].cut(2, 6);
    assert_eq!(cut.seq(), b"VLAG");
    assert!(cut.range_cut() && !records[0].range_cut());
    for record in [&records[0], &cut] {
        let found = QueryRecordRef::of(record);
        assert_eq!(found.length, 10);
        assert_eq!(found.letters, b"MKVLAGHIKL");
        assert_eq!(found.title, b"located");
        assert!(found.believed.is_some());
    }
    let mut seen = FoundShown::default();
    let held = |query: usize| (query == 0).then(|| QueryRecordRef::of(&cut));
    seen.note(
        0,
        3,
        (&keys("lcl|qloc1"), &id("lcl|qloc1")),
        0..usize::MAX,
        0..usize::MAX,
        held,
        true,
    )
    .unwrap();
    let noted = seen.of(0, 3).unwrap();
    assert_eq!(noted.length(), 10);
    assert_eq!(noted.letters(), b"MKVLAGHIKL");
    // A record without a source of its own (no `-parse_deflines`, no defline kept) keeps no whole
    // letters: its cut is what it holds.
    let plain = read(b">q2 plain\nMKVLAGHIKL\n", false);
    let plain_cut = plain[0].cut(2, 6);
    assert!(!plain_cut.range_cut());
    assert_eq!(QueryRecordRef::of(&plain_cut).letters, b"VLAG");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2303-2313
/// Line RG-XT item qloc-ownid, review RVQLM3 NEW-A: in outfmt 5's scope of the run (NCBI keeps it
/// for every batch), a record that `-query_loc` skips joins the span's holders at the batch that
/// holds it, also where the holders were made at an earlier batch's find (`q_b2skip`: `lcl|kco1`
/// skipped in the second batch, rows `db.qlo.*.b2skip.f5`), and an earlier batch's skipped record
/// is held where the span's first find is at a later batch (`q_b1skip`, rows `db.qlo.*.b1skip.f5`):
/// the found record is the skipped one, whole (5 letters). The scope of the second batch alone
/// (the span of its first searched query) does not hold the first batch's skipped record, as
/// NCBI's scope of one batch does not.
#[test]
fn a_skipped_record_of_any_batch_of_the_run_scope_is_held() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let read = |fasta: &[u8]| {
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // Searched queries (their input records `searched_at`) as far as the batch of the searched
    // queries `batch` holds them, and its skipped records (`batch_skipped`).
    struct Run {
        records: Vec<crate::record::FastaRecord>,
        skipped: Vec<bool>,
        searched_at: Vec<usize>,
    }
    let note = |run: &Run,
                seen: &mut FoundShown,
                (span, batch, input): (
        std::ops::Range<usize>,
        std::ops::Range<usize>,
        std::ops::Range<usize>,
    ),
                (query, ordinal, found): (usize, u32, &str)| {
        let record = |h: usize| {
            let at = *run.searched_at.get(h).filter(|_| h < batch.end)?;
            Some(QueryRecordRef::of(&run.records[at]))
        };
        let read_skipped = |first: usize, read: std::ops::Range<usize>| {
            batch_skipped(
                (first, read),
                (batch.clone(), input.clone()),
                (&run.records, &run.skipped),
            )
        };
        let skipped = SkippedOf {
            end: input.end,
            read: &read_skipped,
        };
        seen.note_found(
            (query, None),
            ordinal,
            (&keys(found), &id(found)),
            None,
            (span, 0..usize::MAX, std::convert::identity),
            (record, Some(skipped)),
            true,
            (OfSeveral::FirstAdded, NoteTo::Notes),
        )
    };
    let run_span = 0..usize::MAX;
    // q_b2skip: lcl|qz9 (batch 1), lcl|kco1 (skipped) and lcl|kcz2 (batch 2).
    let b2 = Run {
        records: read(
            b">lcl|qz9 unrelated\nMFPCDVENWC\n\
              >lcl|kco1 short own\nMKVLA\n\
              >lcl|kcz2 long rec\nIIDAPFHHTHSNG\n",
        ),
        skipped: vec![false, true, false],
        searched_at: vec![0, 2],
    };
    let mut seen = FoundShown::default();
    // The first batch's find makes the run span's holders (its own record, `lcl|qz9`).
    note(
        &b2,
        &mut seen,
        (run_span.clone(), 0..1, 0..1),
        (0, 7, "lcl|qz9"),
    )
    .unwrap();
    assert_eq!(seen.of(0, 7).map(FoundBioseq::length), Some(10));
    // The second batch's find of the skipped `lcl|kco1`: read on from the second input record.
    note(
        &b2,
        &mut seen,
        (run_span.clone(), 1..2, 1..3),
        (1, 8, "lcl|kco1"),
    )
    .unwrap();
    assert_eq!(seen.of(1, 8).map(FoundBioseq::length), Some(5));
    // q_b1skip: lcl|kco1 (skipped) and lcl|qz9 (batch 1), lcl|kcz2 (batch 2).
    let b1 = Run {
        records: read(
            b">lcl|kco1 short own\nMKVLA\n\
              >lcl|qz9 unrelated\nMFPCDVENWC\n\
              >lcl|kcz2 long rec\nIIDAPFHHTHSNG\n",
        ),
        skipped: vec![true, false, false],
        searched_at: vec![1, 2],
    };
    // The run span's first find is the second batch's: the first batch's skipped record is held.
    let mut seen = FoundShown::default();
    note(&b1, &mut seen, (run_span, 1..2, 2..3), (1, 8, "lcl|kco1")).unwrap();
    assert_eq!(seen.of(1, 8).map(FoundBioseq::length), Some(5));
    // The scope of the second batch alone does not hold it.
    let mut seen = FoundShown::default();
    assert_eq!(
        note(
            &b1,
            &mut seen,
            (1..usize::MAX, 1..2, 2..3),
            (1, 8, "lcl|kco1")
        ),
        Err(NotNoted::NoHolder)
    );
}

/// `scope_skipped` (`SkippedOf::read`'s one form): a scope that holds as many searched queries as
/// input records holds no skipped record and walks none (no record asked); otherwise the skipped
/// records among the input records read (from the holders' next one to the caller's end, or one
/// record alone, `holder_record`), none outside the scope.
#[test]
fn scope_skipped_walks_only_a_scope_with_skipped_records() {
    let asked = std::cell::Cell::new(0);
    let record = |_: usize| {
        asked.set(asked.get() + 1);
        Some(QueryRecordRef {
            own: None,
            believed: None,
            local_id: "",
            title: &[],
            length: 5,
            letters: &[],
            source: None,
        })
    };
    let numbers = |read: SpanSkipped<'_>| {
        (read.records.iter())
            .map(|skipped| (skipped.number, skipped.after))
            .collect::<Vec<_>>()
    };
    // No skip (a run without `-query_loc`): nothing walked.
    let none = scope_skipped((0..4, 4), 0..4, (0, &[false; 4]), record);
    assert!(none.records.is_empty());
    assert_eq!(asked.get(), 0);
    // Input records 2 and 5 skipped, flags from input record 1: from 3, the second alone, after
    // the searched queries read before it (3 and 4), of three read (3, 4 and 6).
    let flags = [false, true, false, false, true, false];
    let read = scope_skipped((1..7, 4), 3..7, (1, &flags), record);
    assert_eq!(read.searched, 3);
    assert_eq!(numbers(read), [(5, 2)]);
    assert_eq!(asked.get(), 1);
    // One record alone (`holder_record`): input record 2, not 5.
    let one = scope_skipped((1..7, 4), 2..3, (1, &flags), record);
    assert_eq!(numbers(one), [(2, 0)]);
    assert_eq!(asked.get(), 2);
    // A read past the scope's end, or before its first record: nothing.
    let after = scope_skipped((1..7, 4), 7..9, (1, &flags), record);
    let before = scope_skipped((3..7, 3), 0..3, (1, &flags), record);
    assert!(after.records.is_empty() && before.records.is_empty());
    assert_eq!(asked.get(), 2);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
/// Review QLF7 (P4) of line RG-XT item qloc-ownid: the holders of a span ask the caller's reader of
/// skipped records (`SkippedOf::read`) once per caller, to its end (`SkippedOf::end`), not at each
/// lookup of its finds (c387732c9f asked it at every `SpanHolders::read`, ~100 instructions per
/// find of a run without `-query_loc`, p4ab row `fbnm6`); a later caller with a later end (outfmt
/// 5's scope of the run, a later batch) reads on from the first record not read, once; a caller
/// whose end is not past the records read reads none. A find of a skipped record reads that record
/// alone (`holder_record`). The finds are those of the reads before: a record of the span's scope
/// that the range skips is found, by every lookup of the caller and the callers after it.
#[test]
fn the_holders_read_a_callers_skipped_records_once() {
    let queries = [
        (believed("lcl|qs1"), &b"first searched"[..], 40),
        (believed("lcl|qs2"), &b"second searched"[..], 50),
    ];
    let skipped_records = [
        (believed("lcl|ks1"), &b"skipped one"[..], 7),
        (believed("lcl|ks2"), &b"skipped two"[..], 9),
    ];
    // Input records 1 and 3 are the skipped ones; the reads asked, as (first, records).
    let asked = std::cell::RefCell::new(Vec::new());
    let read = |first: usize, read: std::ops::Range<usize>| {
        asked.borrow_mut().push((first, read.clone()));
        // Input records 0 and 2 are the searched ones.
        let searched = |end: usize| (read.start..end).filter(|n| n % 2 == 0).count();
        let records = skipped_records
            .iter()
            .enumerate()
            .map(|(at, record)| (2 * at + 1, record))
            .filter(|(n, _)| read.contains(n))
            .map(|(n, (believed, title, length))| SkippedRecord {
                number: n,
                after: searched(n),
                record: QueryRecordRef {
                    own: None,
                    believed: Some(believed),
                    local_id: "",
                    title,
                    length: *length,
                    letters: &[],
                    source: None,
                },
            })
            .collect();
        SpanSkipped {
            records,
            searched: searched(read.end),
        }
    };
    let first = SkippedOf {
        end: 2,
        read: &read,
    };
    let later = SkippedOf {
        end: 4,
        read: &read,
    };
    let upto = |end: usize| {
        let all = records(&queries);
        move |h: usize| all(h).filter(|_| h < end)
    };
    let span = 0..usize::MAX;
    // The holders alone: one read per caller, from the first record not read to the caller's end.
    let mut holders = SpanHolders::new(0);
    for _ in 0..5 {
        let held = holders.read(span.clone(), (&upto(1), Some(first)));
        assert_eq!(held.next_input, 2);
        assert!(held.index.found(&keys("lcl|ks1")).is_some());
        assert!(held.index.found(&keys("lcl|ks2")).is_none());
    }
    assert_eq!(*asked.borrow(), [(0, 0..2)]);
    for _ in 0..3 {
        let held = holders.read(span.clone(), (&upto(2), Some(later)));
        assert!(held.index.found(&keys("lcl|ks2")).is_some());
        // A caller whose end is not past the records read: nothing asked.
        holders.read(span.clone(), (&upto(2), Some(first)));
        holders.read(span.clone(), (&upto(2), None));
    }
    assert_eq!(*asked.borrow(), [(0, 0..2), (0, 2..4)]);
    // Through the finds (`FoundShown::note_found`): a find of a searched query asks the caller's
    // reader once whatever the number of finds; a find of a skipped record also reads that record
    // alone, each time.
    asked.borrow_mut().clear();
    let mut seen = FoundShown::default();
    for ordinal in 0..4 {
        seen.note_found(
            (0, None),
            ordinal,
            (&keys("lcl|qs1"), &id("lcl|qs1")),
            None,
            (span.clone(), 0..usize::MAX, std::convert::identity),
            (upto(1), Some(first)),
            true,
            (OfSeveral::FirstAdded, NoteTo::Notes),
        )
        .unwrap();
    }
    assert_eq!(*asked.borrow(), [(0, 0..2)]);
    for ordinal in 4..6 {
        seen.note_found(
            (1, None),
            ordinal,
            (&keys("lcl|ks2"), &id("lcl|ks2")),
            None,
            (span.clone(), 0..usize::MAX, std::convert::identity),
            (upto(2), Some(later)),
            true,
            (OfSeveral::FirstAdded, NoteTo::Notes),
        )
        .unwrap();
        assert_eq!(seen.of(1, ordinal).map(FoundBioseq::length), Some(9));
    }
    assert_eq!(
        *asked.borrow(),
        [(0, 0..2), (0, 2..4), (0, 3..4), (0, 3..4)]
    );
}

/// Line RG item X7-3: a subject whose display id alone names a query of the span (`gi|779|lcl|qd1`
/// and a query `lcl|qd1`) is noted for its description line (`FoundShown::note_described`), by
/// (searched query, ordinal); not one found by its Seq-align id (its pair is the found query's),
/// one whose display id is its Seq-align id, nor one whose display id names several queries.
#[test]
fn a_query_found_by_the_display_id_alone_is_noted_for_the_description() {
    let queries = [
        (believed("lcl|qd1"), &b"query disp"[..], 120),
        (believed("lcl|qd2"), &b"query two"[..], 90),
        (believed("lcl|qd2"), &b"query two again"[..], 95),
        (believed("gb|AAQ00001.1|"), &b"query own"[..], 179),
    ];
    let span = (0..usize::MAX, 0..usize::MAX);
    let mut seen = FoundShown::default();
    assert!(!seen.describes_any());
    // Nothing found nor described: the reports walk no hit list for found records.
    assert!(!seen.numbered_from(0).shows_any());
    let disp = subject("gi|779|lcl|qd1");
    assert!(disp.display_other_id().is_some());
    seen.note_described(
        (0, 4),
        (disp.display_other_id(), disp.reported_keys()),
        span.clone(),
        (records(&queries), None),
        true,
        (DisplayLookup::Lines, NoteTo::Notes),
    )
    .unwrap();
    assert!(seen.describes_any());
    assert_eq!(
        seen.described_query(0, 4).map(FoundBioseq::length),
        Some(120)
    );
    // A description alone: the view shows it, though it finds no query (`FoundFrom::any`).
    let from = seen.numbered_from(0);
    assert!(from.shows_any() && !from.any());
    assert!(matches!(
        from.shown_query(0, 4),
        Some(ShownQuery::Described(found)) if found.length() == 120
    ));
    assert!(from.shown_query(1, 4).is_none());
    assert!(seen.described_query(1, 4).is_none());
    assert!(seen.of(0, 4).is_none());
    // Several queries hold the display id (item b5-2 of line RG-KB, probe `m53/b5` sevd): the
    // first record added, as NCBI's scope finds it (the description writes its title).
    let several = subject("gi|780|lcl|qd2");
    seen.note_described(
        (0, 5),
        (several.display_other_id(), several.reported_keys()),
        span.clone(),
        (records(&queries), None),
        true,
        (DisplayLookup::Lines, NoteTo::Notes),
    )
    .unwrap();
    assert_eq!(
        seen.described_query(0, 5).map(FoundBioseq::length),
        Some(90)
    );
    // The display id is the Seq-align id: no second lookup.
    let own = subject("lcl|qd1");
    assert!(own.display_other_id().is_none());
    assert!(seen
        .note_described(
            (0, 6),
            (own.display_other_id(), own.reported_keys()),
            span.clone(),
            (records(&queries), None),
            true,
            (DisplayLookup::Lines, NoteTo::Notes),
        )
        .is_err());
    // Found by its Seq-align id first: the pair is the found query's, not a description's.
    seen.note(
        0,
        7,
        (&keys("gb|AAQ00001.1|"), &id("gb|AAQ00001.1|")),
        span.0.clone(),
        span.1.clone(),
        records(&queries),
        true,
    )
    .unwrap();
    assert!(seen
        .note_described(
            (0, 7),
            (disp.display_other_id(), disp.reported_keys()),
            span,
            (records(&queries), None),
            true,
            (DisplayLookup::Lines, NoteTo::Notes),
        )
        .is_err());
    assert!(seen.described_query(0, 7).is_none());
    assert_eq!(seen.of(0, 7).map(FoundBioseq::length), Some(179));
    assert!(matches!(
        seen.numbered_from(0).shown_query(0, 7),
        Some(ShownQuery::Found(found)) if found.length() == 179
    ));
}

/// Line RG item X7-3 b-6b (probe `b6b/pr`): a display id that names a record of the span's scope
/// that a `-query_loc` range skips (`SeenRun::skipped`) is noted with that record's Bioseq, made
/// once; without the span's skipped records (`None`, or those of another span) no query holds it,
/// and the description tables keep their refusal.
#[test]
fn a_skipped_record_found_by_the_display_id_is_noted_for_the_description() {
    let queries = [(believed("lcl|kcd9"), &b"q searched"[..], 360)];
    let skipped_records = [
        (believed("lcl|kcd7"), &b"other skipped"[..], 20),
        (believed("lcl|kcd8"), &b"SKIPPED short rec"[..], 30),
    ];
    let read = |first: usize, read: std::ops::Range<usize>| {
        let records = skipped_records
            .iter()
            .enumerate()
            .filter(|&(n, _)| first == 0 && read.contains(&(n + 1)))
            .map(|(n, (believed, title, length))| SkippedRecord {
                number: n + 1,
                after: 1,
                record: QueryRecordRef {
                    own: None,
                    believed: Some(believed),
                    local_id: "",
                    title,
                    length: *length,
                    letters: &[],
                    source: None,
                },
            })
            .collect();
        SpanSkipped {
            records,
            searched: 1,
        }
    };
    let skipped = Some(SkippedOf {
        end: 3,
        read: &read,
    });
    let span = (0..usize::MAX, 0..usize::MAX);
    let disp = subject("gi|91008|lcl|kcd8");
    let mut seen = FoundShown::default();
    seen.note_described(
        (0, 4),
        (disp.display_other_id(), disp.reported_keys()),
        span.clone(),
        (records(&queries), skipped),
        false,
        (DisplayLookup::Lines, NoteTo::Notes),
    )
    .unwrap();
    let found = seen.described_query(0, 4).unwrap();
    assert_eq!(found.length(), 30);
    assert!(seen.of(0, 4).is_none());
    // Another sequence of the same skipped record: the same Bioseq.
    let again = subject("gi|91009|lcl|kcd8");
    seen.note_described(
        (0, 5),
        (again.display_other_id(), again.reported_keys()),
        span.clone(),
        (records(&queries), skipped),
        false,
        (DisplayLookup::Lines, NoteTo::Notes),
    )
    .unwrap();
    assert!(std::ptr::eq(
        seen.described_query(0, 4).unwrap(),
        seen.described_query(0, 5).unwrap()
    ));
    // A searched query of the span is still found by its display id.
    let searched = subject("gi|91010|lcl|kcd9");
    seen.note_described(
        (0, 6),
        (searched.display_other_id(), searched.reported_keys()),
        span.clone(),
        (records(&queries), skipped),
        false,
        (DisplayLookup::Lines, NoteTo::Notes),
    )
    .unwrap();
    assert_eq!(
        seen.described_query(0, 6).map(FoundBioseq::length),
        Some(360)
    );
    // Without the span's skipped records: no holder.
    let mut unheld = FoundShown::default();
    assert_eq!(
        unheld.note_described(
            (0, 4),
            (disp.display_other_id(), disp.reported_keys()),
            span.clone(),
            (records(&queries), None),
            false,
            (DisplayLookup::Lines, NoteTo::Notes),
        ),
        Err(NotNoted::NoHolder)
    );
    assert_eq!(
        unheld.note_described(
            (1, 4),
            (disp.display_other_id(), disp.reported_keys()),
            (1..usize::MAX, 0..usize::MAX),
            (records(&queries), skipped),
            false,
            (DisplayLookup::Lines, NoteTo::Notes),
        ),
        Err(NotNoted::NoHolder)
    );
    assert!(!unheld.describes_any());
}

/// Item b5-2 of line RG-KB and line RG-XT item qloc-ownid: of a skipped record and a searched query
/// that hold one id, the scope finds the one that comes first in the input, as NCBI's reader adds
/// every record to its scope in the input's order (`SkippedRecord::after`), by the display id and
/// by the Seq-align id itself; a searched query alone is found whatever other records the range
/// skips. In outfmt 5's scope of the run, whose holders the batches before read, a later batch's
/// skipped record joins them in its place: before that batch's query, after the earlier batch's.
#[test]
fn a_repeated_id_names_the_first_record_of_the_input_skipped_or_searched() {
    let disp = subject("gi|91008|lcl|kcd8");
    let own = subject("lcl|kcd8");
    // The records of the input, in their order (the id, the length, whether the range skips the
    // record), in batches of the searched queries `batches` and input records up to `ends`; the
    // length of the record that the last batch's last query finds, in the run's scope.
    let found = |input: &[(&str, usize, bool)], ends: &[usize], reported: &ParsedSubject| {
        let believed: Vec<_> = input.iter().map(|(id, _, _)| believed(id)).collect();
        let at = |n: usize| {
            Some(QueryRecordRef {
                own: None,
                believed: Some(believed.get(n)?),
                local_id: "",
                title: b"title",
                length: input[n].1,
                letters: &[],
                source: None,
            })
        };
        let skipped: Vec<bool> = input.iter().map(|&(_, _, skips)| skips).collect();
        let searched_at: Vec<usize> = (0..input.len()).filter(|&n| !skipped[n]).collect();
        let mut seen = FoundShown::default();
        let mut noted = None;
        for &end in ends {
            let searched = skipped[..end].iter().filter(|&&skips| !skips).count();
            let record = |h: usize| at(*searched_at[..searched].get(h)?);
            let read = |_: usize, read: std::ops::Range<usize>| {
                scope_skipped((0..end, searched), read, (0, &skipped), at)
            };
            let held = (record, Some(SkippedOf { end, read: &read }));
            let run = (0..usize::MAX, 0..usize::MAX);
            let to = (DisplayLookup::Lines, NoteTo::Notes);
            let to_found = (OfSeveral::FirstAdded, NoteTo::Notes);
            let query = searched - 1;
            noted = Some(if reported.display_other_id().is_some() {
                let keys = reported.reported_keys();
                let display = reported.display_other_id();
                seen.note_described((query, 4), (display, keys), run, held, false, to)
                    .map(|()| seen.described_query(query, 4).map(FoundBioseq::length))
            } else {
                let keys = (reported.reported_keys(), reported.alignment_id());
                let run = (run.0, run.1, std::convert::identity);
                seen.note_found((query, None), 4, keys, None, run, held, false, to_found)
                    .map(|_| seen.of(query, 4).map(FoundBioseq::length))
            });
        }
        noted.unwrap()
    };
    for reported in [&disp, &own] {
        let found = |input: &[(&str, usize, bool)], ends: &[usize]| found(input, ends, reported);
        let (searched, skipped) = (("lcl|kcd8", 160, false), ("lcl|kcd8", 5, true));
        let (other, other_skipped) = (("lcl|kcd7", 120, false), ("lcl|kcd7", 6, true));
        assert_eq!(found(&[skipped, searched], &[2]), Ok(Some(5)));
        assert_eq!(found(&[searched, skipped], &[2]), Ok(Some(160)));
        assert_eq!(found(&[other_skipped, searched], &[2]), Ok(Some(160)));
        // Two batches: the first without the id (its lookup finds nothing), the second with it.
        assert_eq!(found(&[other, skipped, searched], &[1, 3]), Ok(Some(5)));
        assert_eq!(found(&[other, searched, skipped], &[1, 3]), Ok(Some(160)));
        assert_eq!(found(&[skipped, other, searched], &[2, 3]), Ok(Some(5)));
        assert_eq!(found(&[searched, skipped, other], &[1, 3]), Ok(Some(160)));
        assert_eq!(found(&[other], &[1]), Err(NotNoted::NoHolder));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:144-155
/// A span that ends before a searched query that the caller holds (the records that NCBI's scope
/// holds at a sequence's first lookup, `FoundShown::note_found`) ends with the batch of its last
/// query, which that query filled: the skipped records after that query are the next batch's, not
/// the span's. Of a caller whose batch ends with the span, the skipped records after its last
/// query are the batch's.
#[test]
fn a_span_of_the_batches_before_holds_no_skipped_record_of_the_next() {
    let ids = ["lcl|q1", "lcl|k1", "lcl|q2"].map(believed);
    let at = |n: usize| {
        Some(QueryRecordRef {
            own: None,
            believed: Some(ids.get(n)?),
            local_id: "",
            title: b"title",
            length: 5,
            letters: &[],
            source: None,
        })
    };
    let holds_k1 = |end: usize, searched: usize| {
        let record = |h: usize| at(2 * h).filter(|_| h < searched);
        let read = |_: usize, read: std::ops::Range<usize>| {
            scope_skipped((0..end, searched), read, (0, &[false, true, false]), at)
        };
        let mut holders = SpanHolders::new(0);
        let skipped = Some(SkippedOf { end, read: &read });
        let held = holders.read(0..1, (&record, skipped));
        assert!(held.index.found(&keys("lcl|q1")).is_some());
        held.index.found(&keys("lcl|k1")).is_some()
    };
    assert!(!holds_k1(3, 2));
    assert!(holds_k1(2, 1));
}

/// The carrier of a found query (decision XT-X7-2b, X7-2a-2): one `FoundBioseq` per found query,
/// whose record is the query record as NCBI's scope holds it (its ids and title, no Blast-def-line) and
/// whose tabular view is that record's; per pair of a searched query and an ordinal, so the same
/// ordinal reported in the next batch, whose scope does not hold the id, is not found there.
#[test]
fn a_found_query_carries_its_record_per_pair_and_batch() {
    let queries = [
        (believed("lcl|qq2"), &b"query two"[..], 270),
        (believed("gb|AAQ00001.1|"), &b"query one"[..], 179),
        (believed("lcl|qq3"), &b"query three"[..], 90),
    ];
    let mut found = FoundShown::default();
    let note = |found: &mut FoundShown, query: usize, span: std::ops::Range<usize>| {
        found.note(
            query,
            7,
            (&keys("gb|AAQ00001.1|"), &id("gb|AAQ00001.1|")),
            span,
            0..usize::MAX,
            records(&queries),
            true,
        )
    };
    // Batch 1 holds queries 0 and 1; batch 2 query 2 alone.
    note(&mut found, 0, 0..2).unwrap();
    assert_eq!(note(&mut found, 2, 2..3), Err(NotNoted::NoHolder));
    let bioseq = found.of(0, 7).unwrap();
    assert!(found.of(2, 7).is_none());
    assert!(found.finds(7));
    // One definition line of the record's ids and title, no Blast-def-line (`of_record`).
    assert_eq!(bioseq.record.deflines().len(), 1);
    assert_eq!(
        bioseq.record.deflines()[0].title.as_deref(),
        Some(&b"query one"[..])
    );
    assert_eq!(
        bioseq.record.tabular_ids(true).unwrap().as_ref(),
        Some(bioseq.tabular_ids())
    );
    assert_eq!(bioseq.gi(), bioseq.record.tabular_gi());
    assert_eq!(bioseq.tax_deflines().len(), 1);
    assert_eq!(bioseq.length(), 179);
}

/// Review RV2H-1 A-F4 of PR #2098 (line RG item X7-2h): the walks of one call share `FoundShown`,
/// and BLASTP's walk reads the call's batches again from the first (`per_format`). A query of the
/// second batch that an earlier walk read is no holder where the caller does not give its record
/// (at the first batch), and nothing of it is kept for the second batch, where it is the found
/// query; after `walk_again`, an id that a query of each batch matches weakly finds the first
/// batch's query at the first batch, as the walk of that batch alone does, not the one that the
/// scope takes of the two at the second (`Found::Several`, item b5-2 of line RG-KB).
#[test]
fn a_walk_again_reads_the_scopes_queries_as_far_as_its_batch() {
    // The caller's records up to the end `end` of a batch (batch 1 holds query 0, batch 2 query 1).
    fn within<'a>(
        queries: &'a [(BelievedIds, &'static [u8], usize)],
        end: usize,
    ) -> impl Fn(usize) -> Option<QueryRecordRef<'a>> {
        let all = records(queries);
        move |h| all(h).filter(|_| h < end)
    }
    let run = 0..usize::MAX;
    let queries = [
        (believed("lcl|qa"), &b"query a"[..], 120),
        (believed("gi|77|lcl|qx"), &b"query x"[..], 90),
    ];
    let batch = |end| within(&queries, end);
    let mut seen = FoundShown::default();
    // A walk reads the second batch.
    seen.note(
        1,
        5,
        (&keys("lcl|qa"), &id("lcl|qa")),
        run.clone(),
        run.clone(),
        batch(2),
        true,
    )
    .unwrap();
    // A later walk at the first batch: the display id `lcl|qx` of a sequence names query 1, whose
    // record the caller does not give there.
    let disp = subject("gi|91|lcl|qx");
    assert_eq!(
        seen.note_described(
            (0, 4),
            (disp.display_other_id(), disp.reported_keys()),
            (run.clone(), run.clone()),
            (batch(1), None),
            true,
            (DisplayLookup::Lines, NoteTo::Notes),
        ),
        Err(NotNoted::NoHolder)
    );
    assert!(!seen.describes_any());
    // At the second batch query 1 is the found query of its own sequence `gi|77`.
    seen.note(
        1,
        6,
        (&keys("gi|77"), &id("gi|77")),
        run.clone(),
        run.clone(),
        batch(2),
        true,
    )
    .unwrap();
    assert_eq!(seen.of(1, 6).map(FoundBioseq::length), Some(90));

    // `gb|AAQ00009|` matches a query of each batch weakly; of the two, NCBI's scope takes the
    // second batch's `gb|AAQ00009.2|`, whose handle is better.
    let queries = [
        (believed("gb|AAQ00009.1|"), &b"query y"[..], 60),
        (believed("gi|78|gb|AAQ00009.2|"), &b"query y again"[..], 75),
    ];
    let batch = |end| within(&queries, end);
    let weak = crate::seqid::relation::ReportedKeys::of(&id("gb|AAQ00009|"), None);
    let mut seen = FoundShown::default();
    let note = |seen: &mut FoundShown, (query, ordinal), end| {
        seen.note(
            query,
            ordinal,
            (&weak, &id("gb|AAQ00009|")),
            run.clone(),
            run.clone(),
            batch(end),
            true,
        )
    };
    // The first walk: query 0 at the first batch; query 1, the one taken of the two, at the
    // second.
    note(&mut seen, (0, 3), 1).unwrap();
    note(&mut seen, (1, 3), 2).unwrap();
    assert_eq!(seen.of(1, 3).map(FoundBioseq::length), Some(75));
    // The next walk at the first batch finds query 0, as the first did (without `walk_again`, the
    // two, of which it would take query 1, whose record the caller does not give there).
    seen.walk_again();
    note(&mut seen, (0, 8), 1).unwrap();
    assert_eq!(seen.of(0, 8).map(FoundBioseq::length), Some(60));
}

#[test]
fn a_pdb_query_holds_the_chains_of_its_handle() {
    let queries = [(believed("pdb|1AB1|A"), &b"pdb query"[..], 46)];
    let mut seen = FoundShown::default();
    // A sequence stored as pdb 1AB1 with chain 321 (no chain-id): its handle normalizes chain
    // 321 (0x141) to 'A' (65), matching the query `pdb|1AB1|A`.
    let mut chain_321_keys = Vec::new();
    let chain_321 = crate::seqid::model::ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    });
    crate::seqid::defline_set::scope_keys(&chain_321, &mut chain_321_keys);
    seen.note(
        0,
        3,
        (
            &crate::seqid::relation::ReportedKeys {
                own: chain_321_keys,
                ..Default::default()
            },
            &chain_321,
        ),
        0..usize::MAX,
        0..usize::MAX,
        records(&queries),
        true,
    )
    .unwrap();
    assert_eq!(
        seen.of(0, 3).unwrap().tabular_ids()[0],
        b"pdb|1AB1|A".to_vec()
    );
    assert_eq!(seen.of(0, 3).unwrap().tax_deflines().len(), 1);
}

#[test]
fn keeps_the_refusal_where_the_holder_is_not_determined() {
    let twice = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb|AAQ00001.1|"), &b"again"[..], 12),
    ];
    let key = keys("gb|AAQ00001.1|");
    let mut seen = FoundShown::default();
    // Two queries of the span hold the id (a query file that repeats it; item b5-2 of line
    // RG-KB): the first added, as NCBI's scope finds it.
    assert_eq!(
        seen.note(
            1,
            1,
            (&key, &id("gb|AAQ00001.1|")),
            0..usize::MAX,
            0..usize::MAX,
            records(&twice),
            true
        ),
        Ok(())
    );
    assert_eq!(seen.of(1, 1).map(FoundBioseq::length), Some(10));
    // Two queries that the id matches weakly, neither better (neither holds its own handle, both
    // of its version): NCBI's set walks the packed `gb|AB000011.1|` before the named one, which it
    // takes last, in either order of the records (decision KB-60-FOLD of line RG-KB item b5-2:
    // `QueryIndex::first_added` asks the one owner of that walk, `weak_match_choice_of`; before
    // the fold no handle better than every other left the holder open, `NoHolder`).
    let other = id("gb|AB000011.1|OTHER");
    let other_keys = crate::seqid::relation::ReportedKeys::of(&other, None);
    for alike in [
        [
            (believed("gb|AB000011.1|NAMEQ"), &b"one"[..], 10),
            (believed("gb|AB000011.1|"), &b"again"[..], 12),
        ],
        [
            (believed("gb|AB000011.1|"), &b"again"[..], 12),
            (believed("gb|AB000011.1|NAMEQ"), &b"one"[..], 10),
        ],
    ] {
        let mut seen = FoundShown::default();
        assert_eq!(
            seen.note(
                0,
                1,
                (&other_keys, &other),
                0..usize::MAX,
                0..usize::MAX,
                records(&alike),
                true
            ),
            Ok(())
        );
        // The named record's length.
        assert_eq!(seen.of(0, 1).map(FoundBioseq::length), Some(10));
    }
    // The caller does not have every query of the span.
    let once = [(believed("gb|AAQ00001.1|"), &b"one"[..], 10)];
    let mut seen = FoundShown::default();
    assert_eq!(
        seen.note(
            0,
            1,
            (&key, &id("gb|AAQ00001.1|")),
            0..usize::MAX,
            0..1,
            records(&once),
            true
        ),
        Err(NotNoted::NoHolder)
    );
    // No query of the span holds it (the next batch's query is not in the span).
    let mut seen = FoundShown::default();
    assert_eq!(
        seen.note(
            1,
            1,
            (&keys("gb|AAQ00009.1|"), &id("gb|AAQ00009.1|")),
            1..2,
            0..usize::MAX,
            records(&twice),
            true
        ),
        Err(NotNoted::NoHolder)
    );
    assert!(seen.is_empty());
}

// Review 1 of line XT item X7-2a-1, S3; updated by line RG item X7-2b (decision XT-X7-2b-2):
// `note` takes a weak find where NCBI's pair rule holds (`gb|AAQ00001|` for `gb|AAQ00001.1|`) and
// refuses one that only LOSAT's weak keys match (a name with the release of `sp|` for one without);
// the id itself is noted.
#[test]
fn a_query_found_weakly_is_noted_when_pair_rule_holds() {
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb||NAMEA_HUMAN"), &b"two"[..], 12),
        (believed("pir||AB12"), &b"three"[..], 12),
    ];
    let note = |seen: &mut FoundShown, reported: &str| {
        let reported = believed(reported).ids.into_iter().next().unwrap();
        let keys = crate::seqid::relation::ReportedKeys::of(&reported, None);
        seen.note(
            0,
            1,
            (&keys, &reported),
            0..usize::MAX,
            0..usize::MAX,
            records(&queries),
            true,
        )
    };
    let mut seen = FoundShown::default();
    assert_eq!(
        note(&mut seen, "sp|P0C000|NAMEA_HUMAN"),
        Err(NotNoted::NoHolder)
    );
    assert!(seen.is_empty());
    assert_eq!(note(&mut seen, "gb|AAQ00001|"), Ok(()));
    assert_eq!(seen.of(0, 1).map(FoundBioseq::length), Some(10));
    assert_eq!(note(&mut seen, "gb|AAQ00001.1|"), Ok(()));
    assert_eq!(seen.of(0, 1).map(FoundBioseq::length), Some(10));
}

// Review 1 of line XT item X7-2a-1, S3 and N3; updated by line RG item X7-2b (decision XT-X7-2b-2):
// `check` notes a subject whose Seq-align id is a query's own or weakly matched where NCBI's pair
// rule holds (`gb|AAQ00001|` for `gb|AAQ00001.1|`). NCBI's scope does not find
// `sp|P0C000|NAMEA_HUMAN` for `gb||NAMEA_HUMAN` (no refusal); the refused weak finds are
// `gb|AAQ00002|` (it matches several queries) and `pir|AB12|` (it packs), in the words of how the
// scope finds them (decision XT-X7-2a1-2).
#[test]
fn check_notes_a_query_found_by_the_id_itself_and_refuses_a_weak_find() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    let fasta: &[u8] =
        b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKV\n>gb||NAMEA_HUMAN four\nMKV\n>pir||AB12 five\nMKV\n";
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 5], 0).unwrap();
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 4),
        (believed("gb||NAMEA_HUMAN"), &b"four"[..], 3),
        (believed("pir||AB12"), &b"five"[..], 3),
    ];
    let record = records(&queries);
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers: None,
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let mut seen = FoundShown::default();
    let mut checked = |id: &str| {
        let subject = db_record(&[(id, "subject", None)]);
        check(
            &mut seen,
            &subject,
            Named::Database(&oid),
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string())
    };
    let refusal = checked("pir|AB12|").unwrap_err();
    assert!(refusal.contains("can match weakly"), "{refusal}");
    // NCBI's scope does not find `gb||NAMEA_HUMAN` for a name with a release (`sp|` sets one;
    // NCBI 2.17.0 psiblast on the fixture `xt/x7/x72a/b1row` loads that subject; decision
    // XT-X7-2a1-11): no refusal.
    assert_eq!(checked("sp|P0C000|NAMEA_HUMAN"), Ok(()));
    assert_eq!(checked("gb|AAQ00007.1|NAMEA_HUMAN"), Ok(()));
    assert_eq!(checked("gb|AAQ00001|"), Ok(()));
    assert_eq!(checked("gb|AAQ00001.1|"), Ok(()));
    assert_eq!(seen.of(0, 1).map(FoundBioseq::length), Some(3));
    // Two versions that the id matches weakly (`Found::Several`; item b5-2 of line RG-KB): the
    // scope finds the later version's record (`QueryIndex::first_added`, the better weak
    // handle), which the reports write.
    let mut versions = FoundShown::default();
    check(
        &mut versions,
        &db_record(&[("gb|AAQ00002|", "subject", None)]),
        Named::Database(&oid),
        (0, 1),
        &hsps,
        &BatchQueries::Shown(&scopes),
        &run,
        "BLASTP",
    )
    .unwrap();
    assert_eq!(versions.of(0, 1).map(FoundBioseq::length), Some(4));
    // The words of several queries found by the id itself and found weakly.
    let subject = db_record(&[("gb|AAQ00002|", "subject", None)]);
    let words = |found| {
        crate::algorithm::common::database::refuse_id_of_a_query(
            &subject, oid, found, "BLASTP", None,
        )
        .unwrap_err()
        .to_string()
    };
    let own = words(Some(Found::Several { weak: false }));
    assert!(own.contains("has the Seq-id of"), "{own}");
    let weak = words(Some(Found::Several { weak: true }));
    assert!(weak.contains("can match weakly"), "{weak}");
    // Review 2 of line XT item X7-2a-1, N3: the scope answers whether NCBI's scope finds a query
    // by the id itself, `note` which query of the span that the caller has holds it. A weak find
    // of the scope stays refused though a query that the scope does not hold (yet: a later
    // batch's) has the id itself.
    let later = [
        (believed("gb|AAQ00001.1|"), &b"four"[..], 3),
        (believed("gb|AAQ00001|"), &b"five"[..], 3),
    ];
    let later_record = records(&later);
    let mut scope = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scope.add_batch(&input[..1], &[false; 1], 0).unwrap();
    let subject = db_record(&[("gb|AAQ00001|", "subject", None)]);
    let refusal = check(
        &mut FoundShown::default(),
        &subject,
        Named::Database(&oid),
        (0, 1),
        &hsps,
        &BatchQueries::Shown(&scope),
        &SeenRun {
            placements: NO_PLACEMENTS,
            record: &later_record,
            skipped: None,
            other_batches: None,
            shown: Default::default(),
            ..run
        },
        "BLASTP",
    )
    .unwrap_err()
    .to_string();
    assert!(refusal.contains("can match weakly"), "{refusal}");
}

#[test]
fn tables_that_read_letters_keep_the_refusal() {
    use crate::blastinput::app::Program;
    let spec = |text: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastp,
        )
        .expect("a field list")
    };
    assert!(tabular_shows(
        Some(&spec("6 qseqid sseqid stitle slen staxids")),
        Program::Blastp
    ));
    assert!(tabular_shows(Some(&spec("18")), Program::Blastp));
    assert!(tabular_shows(
        Some(&spec("6 qseqid sseqid qseq qlen")),
        Program::Blastp
    ));
    assert!(!tabular_shows(
        Some(&spec("6 qseqid sseqid sseq")),
        Program::Blastp
    ));
    assert!(!tabular_shows(
        Some(&spec("6 qseqid pident")),
        Program::Blastp
    ));
    assert!(tabular_shows(
        Some(&spec("6 qseqid pident")),
        Program::Blastn
    ));
    assert!(tabular_shows(
        Some(&spec("6 qseqid sseqid qseq qlen")),
        Program::Blastn
    ));
    // BLASTN `qseq` + `pident`/`nident`/`mismatch` enters the sequence block and recomputes
    // identities from the found query Bioseq.
    assert!(!tabular_shows(
        Some(&spec("6 qseqid qseq pident")),
        Program::Blastn
    ));
    // TBLASTX allows `qseq` (length-checked per HSP) and `sframe`/`frames`.
    assert!(tabular_shows(
        Some(&spec("6 qseqid sseqid qseq qlen")),
        Program::Tblastx
    ));
    assert!(tabular_shows(
        Some(&spec("6 qseqid sseqid sframe frames sstrand qframe")),
        Program::Tblastx
    ));
    // TBLASTN allows `sframe`/`frames` (using query Bioseq length) and refuses `qseq`.
    assert!(tabular_shows(
        Some(&spec("6 qseqid sseqid sframe frames sstrand")),
        Program::Tblastn
    ));
    assert!(!tabular_shows(
        Some(&spec("6 qseqid qseq")),
        Program::Tblastn
    ));
    // BLASTX refuses every field that enters the alignment block (`CreateTranslatedDensegFromNADenseg`
    // throws `Widths already exist`) and allows score/id/coverage fields and standalone `sframe`/`frames`.
    for field in [
        "qstart", "qend", "sstart", "send", "length", "gapopen", "gaps", "qframe", "sstrand",
        "qseq", "sseq", "pident", "nident", "mismatch", "positive", "ppos", "btop",
    ] {
        assert!(
            !tabular_shows(Some(&spec(&format!("6 qseqid {field}"))), Program::Blastx),
            "BLASTX should refuse {field}"
        );
    }
    for field in [
        "sseqid", "stitle", "slen", "evalue", "bitscore", "score", "qcovs", "qcovhsp", "qcovus",
        "sframe", "frames",
    ] {
        assert!(
            tabular_shows(Some(&spec(&format!("6 qseqid {field}"))), Program::Blastx),
            "BLASTX should show {field}"
        );
    }
    // The default fields: `pident` and `mismatch` read letters outside BLASTN.
    assert!(!tabular_shows(None, Program::Blastp));
    assert!(tabular_shows(None, Program::Blastn));
    assert!(!tabular_shows(None, Program::Blastx));
}

#[test]
fn ncbi_frame_matches_get_frame_formula() {
    // Plus strand: `(start0 % 3) + 1` regardless of Bioseq length.
    assert_eq!(ncbi_frame(true, 301, 50), 1);
    assert_eq!(ncbi_frame(true, 302, 50), 2);
    assert_eq!(ncbi_frame(true, 303, 50), 3);
    // Minus strand: `-(((len - start0 - 1) % 3) + 1)` with C++ signed remainder.
    assert_eq!(ncbi_frame(false, 659, 660), -2);
    assert_eq!(ncbi_frame(false, 659, 661), -3);
    assert_eq!(ncbi_frame(false, 659, 662), -1);
    assert_eq!(ncbi_frame(false, 659, 50), -1);
    assert_eq!(ncbi_frame(false, 659, 51), 1);
    assert_eq!(ncbi_frame(false, 659, 52), 0);
    assert_eq!(ncbi_frame(false, 360, 220), 1);
    assert_eq!(ncbi_frame(false, 360, 221), 0);
    // Subject starts of 2^31 or more (line RG-D2 item ls): the same formula in 64 bits.
    assert_eq!(ncbi_frame(true, (1 << 31) + 1, 50), 3);
    assert_eq!(ncbi_frame(true, 1 << 32, 50), 1);
    assert_eq!(ncbi_frame(true, (1 << 33) + 6, 50), 2);
    assert_eq!(ncbi_frame(false, 1 << 32, 50), 1);
    assert_eq!(ncbi_frame(false, 360, 222), -1);
    assert_eq!(ncbi_frame(false, 194, 220), -3);
}

#[test]
fn hides_ordinal_requires_every_reporting_query() {
    let queries = [(believed("pdb|1AB1|A"), &b"q"[..], 46)];
    let mut seen = FoundShown::default();
    assert!(!seen.scope_finds([0], 3).every);
    seen.note(
        0,
        3,
        (&keys("pdb|1AB1|A"), &id("pdb|1AB1|A")),
        0..1,
        0..1,
        records(&queries),
        true,
    )
    .unwrap();
    assert!(seen.scope_finds([0], 3).every);
    assert!(!seen.scope_finds([0, 1], 3).every);
    assert!(!seen.scope_finds(std::iter::empty(), 3).every);
    assert!(seen.numbered_from(0).hides_ordinal([0], 3));
    assert!(!seen.numbered_from(1).hides_ordinal([0], 3));
}

#[test]
fn finds_any_query_that_the_scope_gives_for_a_sequence() {
    let queries = [(believed("pdb|1AB1|A"), &b"q"[..], 46)];
    let mut seen = FoundShown::default();
    assert!(!seen.finds(3));
    assert!(!seen.numbered_from(0).finds(3));
    seen.note(
        0,
        3,
        (&keys("pdb|1AB1|A"), &id("pdb|1AB1|A")),
        0..1,
        0..1,
        records(&queries),
        true,
    )
    .unwrap();
    assert!(seen.finds(3));
    assert!(!seen.finds(4));
    // Any query of the run: the view's numbering does not matter.
    assert!(seen.numbered_from(1).finds(3));
    assert!(!FoundFrom::default().finds(3));
    // A batch's queries: those of the range alone, in the view's numbering.
    assert!(seen.finds_in(0..1, 3));
    assert!(!seen.finds_in(1..4, 3));
    assert!(!seen.finds_in(0..0, 3));
    assert!(!seen.finds_in(0..1, 4));
    assert!(seen.numbered_from(0).narrow(0..2).finds_in_batch(3));
    assert!(!seen.numbered_from(1).narrow(0..2).finds_in_batch(3));
    assert!(!FoundFrom::default().narrow(0..usize::MAX).finds_in_batch(3));
    assert!(seen.numbered_from(0).in_batch(0..2)(3));
    assert!(!seen.numbered_from(1).in_batch(0..2)(3));
    assert!(!seen.numbered_from(0).in_batch(0..0)(3));
    // Duplicate and multi-query finds for the same ordinal (`FoundQueries::One` -> `Many`).
    seen.note_generated((0, 3), None, false);
    assert!(seen.finds_in(0..1, 3));
    assert!(!seen.finds_in(1..4, 3));
    seen.note_generated((3, 3), None, false);
    seen.note_generated((7, 3), None, false);
    assert!(seen.finds_in(0..1, 3));
    assert!(!seen.finds_in(1..3, 3));
    assert!(seen.finds_in(3..4, 3));
    assert!(!seen.finds_in(4..7, 3));
    assert!(seen.finds_in(5..8, 3));
    assert!(!seen.finds_in(8..10, 3));
    assert!(seen.numbered_from(2).in_batch(1..2)(3));
    assert!(!seen.numbered_from(2).in_batch(2..5)(3));
}

#[test]
fn tblastx_rows_throw_matches_seqvector_clipping() {
    // Inside the found query Bioseq (`end <= len`): never throws.
    assert!(!tblastx_rows_throw(true, 0, 300, 300));
    assert!(!tblastx_rows_throw(false, 0, 300, 300));
    // Plus-strand HSP starting at or past `len` (`s3` shape): empty slice -> no throw.
    assert!(!tblastx_rows_throw(true, 300, 450, 300));
    assert!(!tblastx_rows_throw(true, 319, 469, 300));
    // Minus-strand HSP past or straddling `len` (`s6` shape): wrapped start -> empty -> no throw.
    assert!(!tblastx_rows_throw(false, 330, 480, 300));
    assert!(!tblastx_rows_throw(false, 292, 478, 300));
    assert!(!tblastx_rows_throw(false, 250, 400, 300));
    // Plus-strand HSP straddling `len`: throws iff `(len - start0) % 3 != 0`.
    assert!(!tblastx_rows_throw(true, 249, 399, 300)); // 51 % 3 == 0
    assert!(tblastx_rows_throw(true, 250, 400, 300)); // 50 % 3 == 2
    assert!(tblastx_rows_throw(true, 251, 401, 300)); // 49 % 3 == 1
}

#[test]
fn the_rows_throw_where_a_found_query_of_any_id_ends_inside_a_plus_hsp() {
    use crate::blastinput::query_batch::{index_of_generated_ids, GeneratedQueries};
    // Nothing found: no HSP throws.
    let spans = [(0, 7, true, 250, 400), (1, 8, true, 250, 400)];
    assert_eq!(
        first_rows_throw(FoundShown::default().numbered_from(0), spans),
        None
    );
    // Own id (`-parse_deflines`): the query of 300 letters found for the sequence 7.
    let held = [(believed("gb|AAQ00001.1|"), &b"own"[..], 300)];
    let mut own = FoundShown::default();
    let note = |seen: &mut FoundShown, reported: &str, ordinal| {
        let alignment = id(reported);
        let weak = crate::seqid::relation::ReportedKeys::of(&alignment, None);
        seen.note(
            0,
            ordinal,
            (&weak, &alignment),
            0..usize::MAX,
            0..usize::MAX,
            records(&held),
            false,
        )
    };
    assert_eq!(note(&mut own, "gb|AAQ00001.1|", 7), Ok(()));
    // A plus HSP with 50 letters before the end throws; 51 (a whole codon count), a minus HSP
    // and an HSP wholly past the end do not; an HSP of another pair is not asked.
    assert_eq!(
        first_rows_throw(own.numbered_from(0), [(0, 7, true, 249, 399)]),
        None
    );
    assert_eq!(
        first_rows_throw(own.numbered_from(0), [(0, 7, false, 250, 400)]),
        None
    );
    assert_eq!(
        first_rows_throw(own.numbered_from(0), [(0, 7, true, 300, 450)]),
        None
    );
    assert_eq!(
        first_rows_throw(own.numbered_from(0), [(1, 7, true, 250, 400)]),
        None
    );
    assert_eq!(
        first_rows_throw(
            own.numbered_from(0),
            [(0, 7, true, 249, 399), (0, 7, true, 250, 400)]
        ),
        Some((0, 7))
    );
    // Weak id: the accession without a version finds the query with one (noted, the same rule).
    let mut weak = FoundShown::default();
    assert_eq!(note(&mut weak, "gb|AAQ00001|", 9), Ok(()));
    assert_eq!(
        first_rows_throw(weak.numbered_from(0), [(0, 9, true, 1, 301)]),
        Some((0, 9))
    );
    // Several (two versions held, `Found::Several`): the scope finds the later version's record
    // (`QueryIndex::first_added`, the better weak handle), whose letters end past the HSP.
    let several = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 300),
        (believed("gb|AAQ00001.2|"), &b"two"[..], 300),
    ];
    let mut unsure = FoundShown::default();
    let alignment = id("gb|AAQ00001|");
    let keys = crate::seqid::relation::ReportedKeys::of(&alignment, None);
    assert_eq!(
        unsure.note(
            0,
            9,
            (&keys, &alignment),
            0..usize::MAX,
            0..usize::MAX,
            records(&several),
            false,
        ),
        Ok(())
    );
    assert_eq!(
        first_rows_throw(unsure.numbered_from(0), [(0, 9, true, 1, 301)]),
        Some((0, 9))
    );
    // Generated id: `Query_1`'s record of 5 letters, found for the sequence 3.
    let make = || index_of_generated_ids(["Query_1"]);
    let records = |item: usize| {
        (item == 0).then_some(QueryRecordRef {
            own: None,
            believed: None,
            local_id: "Query_1",
            title: b"q",
            length: 5,
            letters: b"ACGTA",
            source: None,
        })
    };
    let batch = GeneratedQueries::new(&make, None, 0..2).with_records(&records, false);
    let mut generated = FoundShown::default();
    assert!(note_generated_find(
        &mut generated,
        &subject("lcl|Query_1"),
        (0, 3),
        &batch
    ));
    assert_eq!(
        first_rows_throw(generated.numbered_from(0), [(0, 3, true, 2, 8)]),
        None
    );
    assert_eq!(
        first_rows_throw(generated.numbered_from(0), [(0, 3, true, 0, 6)]),
        Some((0, 3))
    );
}

/// psiblast's XML2 and JSON reports of FASTA queries against a database (`found_dropped_query`)
/// on a list of version 5 databases with and without the accession table (`tests/db_search/multidb`:
/// `pP` has it, `pU` does not), where NCBI's lookup of a text id throws: the query is refused only
/// where a database with the table holds its id; alone, `pP` gives the sequence that its lookup
/// finds (its one holder). deltablast's domain database (`-show_domain_hits`,
/// `tests/db_search/x7r/domqid` with the ids `lcl|Query_1`, `lcl|myprof`, `lcl|Query_2`) comes
/// before `-db` (`x.q2.nd0.15` of the second review of line PS item PS15b-6).
#[test]
fn a_dropped_query_is_found_in_the_first_database_that_holds_its_id_alone() {
    use crate::seqdb::lookup::SeqidLookup;
    use crate::seqdb::{SeqDb, SeqType};
    let open = |names: &[&str]| {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/multidb");
        let list: Vec<String> = names
            .iter()
            .map(|name| dir.join(name).to_str().unwrap().to_owned())
            .collect();
        SeqDb::open(&list.join(" "), SeqType::Protein).unwrap()
    };
    let id = |text: &str| {
        crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .flatten()
            .next()
            .unwrap()
    };
    let refusal = |db: &SeqDb, text: &str| {
        let lookup = db.seqid_lookup().ok();
        let indexed = db.seqid_lookup().ok().map(SeqidLookup::in_indexed_files);
        let databases = [ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: db,
            lookup: lookup.as_ref(),
            indexed: indexed.as_ref(),
        }];
        found_dropped_query(&id(text), None, &databases, 1, "PSIBLAST")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string())
    };
    let mixed = open(&["pP", "pU"]);
    assert!(mixed
        .seqid_lookup()
        .unwrap()
        .seqid_to_oid(&id("lcl|Query_1"))
        .is_err());
    assert_eq!(refusal(&mixed, "lcl|Query_1"), Ok(None));
    assert_eq!(refusal(&mixed, "ref|NP_999999.1|"), Ok(None));
    let held = refusal(&mixed, "ref|NP_100001.1|").unwrap_err();
    assert!(
        held.starts_with(
            "the query ref|NP_100001.1| has the Seq-id of the database sequence 1 (NCBI BLAST+'s \
             lookup of the id fails on a database without the accession table"
        ),
        "{held}"
    );
    let indexed = open(&["pP"]);
    assert_eq!(refusal(&indexed, "lcl|Query_1"), Ok(None));
    assert_eq!(
        refusal(&indexed, "ref|NP_100001.1|"),
        Ok(Some(DroppedLoad::Find(0, 1)))
    );
    // A query of the batch whose result makes the report (the scope then) holds the id or matches
    // it weakly: that query is found before the database (review of line PS item PS15b-6,
    // `C.dup.it1.15`; weak match probes of PR #1875 R2). A versioned accession does not match
    // another version or an unversioned accession.
    let scope = crate::blastinput::query_batch::index_of_bioseq_ids(&[
        id("ref|NP_999999.1|"),
        id("gb|AB111111|"),
        id("sp|P01003.1|NAMEC_HUMAN"),
        id("sp||NAMED_HUMAN"),
    ]);
    let later = |text: &str| {
        let lookup = indexed.seqid_lookup().ok();
        let databases = [ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &indexed,
            lookup: lookup.as_ref(),
            indexed: None,
        }];
        found_dropped_query(
            &id(text),
            Some(crate::seqid::relation::QueryFinds::Index(&scope)),
            &databases,
            1,
            "DELTABLAST",
        )
        .map(|(load, _)| load)
        .map_err(|error| error.to_string())
    };
    let shown = later("ref|NP_999999.1|").unwrap_err();
    assert!(
        shown.starts_with(
            "the query ref|NP_999999.1| has a Seq-id that NCBI BLAST+'s scope matches with a \
             query read in a later batch: NCBI BLAST+ makes the XML2 and JSON reports"
        ),
        "{shown}"
    );
    // Weak matches found by NCBI's scope (`GetMatchingHandles` with `eAllowWeakMatch`): unversioned
    // accession -> versioned accession (same or other type), Swiss-Prot name <-> accession+name.
    for weak in [
        "ref|NP_999999|",
        "gb|NP_999999|",
        "sp||NAMEC_HUMAN",
        "sp|P01004.1|NAMED_HUMAN",
    ] {
        let msg = later(weak).expect_err(weak);
        assert!(
            msg.contains(
                "has a Seq-id that NCBI BLAST+'s scope matches with a query read in a later batch"
            ),
            "{weak}: {msg}"
        );
    }
    assert_eq!(later("ref|NP_999999.2|"), Ok(None));
    // Versioned accession does not weakly match an unversioned accession in scope.
    assert_eq!(later("gb|AB111111.1|"), Ok(None));
    assert_eq!(later("ref|NP_100001.1|"), Ok(Some(DroppedLoad::Find(0, 1))));
    // The domain database, then `-db`: each finds the ids that it holds.
    let domain_db = SeqDb::open(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x7r/domqid")
            .to_str()
            .unwrap(),
        SeqType::Protein,
    )
    .unwrap();
    let with_domain = |text: &str| {
        let domain = domain_db.seqid_lookup().ok();
        let main = indexed.seqid_lookup().ok();
        let databases = [
            ScopeDatabase {
                sequence: DOMAIN_DATABASE_SEQUENCE,
                seqdb: &domain_db,
                lookup: domain.as_ref(),
                indexed: None,
            },
            ScopeDatabase {
                sequence: DATABASE_SEQUENCE,
                seqdb: &indexed,
                lookup: main.as_ref(),
                indexed: None,
            },
        ];
        found_dropped_query(&id(text), None, &databases, 1, "DELTABLAST")
            .map_err(|error| error.to_string())
    };
    // With the domain loader's answer, which the run checks at the end of the batch: the
    // sequence that it gives and the one whose load registers its ids.
    let ask = |given, loaded| Some(DomainAsk { given, loaded });
    assert_eq!(
        with_domain("lcl|Query_2"),
        Ok((Some(DroppedLoad::Find(0, 2)), ask(Some(2), Some(2))))
    );
    assert_eq!(
        with_domain("ref|NP_100001.1|"),
        Ok((Some(DroppedLoad::Find(1, 1)), ask(None, None)))
    );
    assert_eq!(with_domain("lcl|Query_3"), Ok((None, ask(None, None))));
}

/// A dropped query's Seq-id that more than one sequence of the database holds, or holds in another
/// letter case (`tests/db_search/ids/pshare_v5`: `lcl|555` on OIDs 0 and 1, `lcl|abc` on 4 and
/// `lcl|ABC` on 5): in a run of one query batch, the find is the lookup's first OID, which
/// `x_GetOid` keeps (`common::database::loader_oid`; the loader compares local string ids in any
/// letter case; review 36 of line RG item X7-2c, m1); in a run of several, it is refused
/// (`ScopeDatabase::other_holder`): once another batch's search has loaded the other holder,
/// NCBI's scope can take it for the id. A sequence that holds the id alone is the find either way.
/// `DroppedFind::read` takes the ids and title of the definition line that holds the id and the
/// sequence's letters; of a sequence none of whose lines holds the id, it answers LOSAT's internal
/// error.
#[test]
fn a_dropped_querys_find_is_the_lookups_first_holder_with_that_definition_line() {
    use crate::seqdb::{SeqDb, SeqType};
    let db = SeqDb::open(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/ids/pshare_v5")
            .to_str()
            .unwrap(),
        SeqType::Protein,
    )
    .unwrap();
    let lookup = db.seqid_lookup().unwrap();
    let found = |text: &str, batches: usize| {
        let databases = [ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &db,
            lookup: Some(&lookup),
            indexed: None,
        }];
        found_dropped_query(&id(text), None, &databases, batches, "PSIBLAST")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string())
    };
    for batches in [1, 2] {
        assert_eq!(
            found("gb|FFF00032.1|", batches),
            Ok(Some(DroppedLoad::Find(0, 3)))
        );
        assert_eq!(found("lcl|zzz", batches), Ok(None));
    }
    for (text, first) in [("lcl|555", 0), ("lcl|abc", 4), ("lcl|ABC", 4)] {
        assert_eq!(
            found(text, 1),
            Ok(Some(DroppedLoad::Find(0, first))),
            "{text}"
        );
    }
    for (text, other) in [("lcl|555", 1), ("lcl|abc", 5), ("lcl|ABC", 5)] {
        let refusal = found(text, 2).expect_err(text);
        assert!(
            refusal.starts_with(&format!(
                "the query {text} has the Seq-id of the database sequence {other}, which holds \
                 the id or one that the search takes as the same id, such as one that differs \
                 from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, \
                 in a run of 2 query batches (NCBI BLAST+ can take that sequence for the id once \
                 another batch's search has found it)"
            )),
            "{refusal}"
        );
    }
    let read =
        |oid: u32, text: &str| DroppedFind::read(&db_database(&db), oid, &id(text), "PSIBLAST");
    let find = read(3, "gb|FFF00032.1|").unwrap();
    assert_eq!(
        (&find.id[..], &find.title[..], find.letters.len()),
        (&b"FFF00032.1"[..], &b"control with an accession"[..], 220)
    );
    assert!(find.letters.starts_with(b"MYCVKPIWFMPEQGTVALAHGVFREFINFD"));
    // The second definition line of OID 1 holds `lcl|555`: its id and title, not the first's.
    let find = read(1, "lcl|555").unwrap();
    assert_eq!(
        (&find.id[..], &find.title[..]),
        (
            &b"555"[..],
            &b"the same local id in a second definition line"[..]
        )
    );
    assert!(find.letters.starts_with(b"MGTCPCVDKMANSESAEEEPEHVETCSCID"));
    // No definition line of OID 3 holds `lcl|555`: the loader never gives it for that id (the
    // lookup gives OID 0, above), and where it gives such a sequence, its load throws
    // (`Served::Throws`), so a read of it is LOSAT's internal error, no refusal.
    let none = read(3, "lcl|555").unwrap_err().to_string();
    assert_eq!(
        none,
        "LOSAT internal error: the query lcl|555 was read as the database sequence 3, none of \
         whose definition lines holds its Seq-id"
    );
}

/// An `Hsp` row of a dropped query with its find's letters (`DroppedFind::row`): each residue the
/// letter at its query position from `first`, a gap kept, `-` past the sequence's end.
#[test]
fn a_dropped_querys_row_reads_its_finds_letters() {
    let find = DroppedFind {
        id: Vec::new(),
        title: Vec::new(),
        letters: b"ABCDEFG".to_vec(),
    };
    let mut out = b"stale".to_vec();
    let mut row = |row: &[u8], first| {
        find.row(row, first, &mut out);
        String::from_utf8(out.clone()).unwrap()
    };
    assert_eq!(row(b"MKLV", 0), "ABCD");
    assert_eq!(row(b"XY-Z", 2), "CD-E");
    assert_eq!(row(b"XY--Z", 5), "FG---");
    assert_eq!(row(b"Q-", 7), "--");
    assert_eq!(row(b"", 0), "");
}

/// A run's dropped queries by their number among the run's searched queries (`DroppedQueries`):
/// none before they are set, and the first set stays, with its `one_batch`.
#[test]
fn a_runs_dropped_finds_are_set_once() {
    let query = |title: &[u8]| {
        DroppedQuery::new(
            &id("lcl|q"),
            Some(DroppedFind {
                id: Vec::new(),
                title: title.to_vec(),
                letters: Vec::new(),
            }),
            None,
        )
    };
    let finds = DroppedQueries::default();
    assert!(finds.find(0).is_none());
    assert!(!finds.one_batch());
    finds.set(vec![(0, query(b"first"))], true);
    finds.set(vec![(1, query(b"second"))], false);
    assert_eq!(
        finds.find(0).map(|find| &find.title[..]),
        Some(&b"first"[..])
    );
    assert!(finds.find(1).is_none());
    assert!(finds.one_batch());
}

// Review 38 of line RG item X7-2c, B1 (cells `R38b_work/cells/p1_ps_gb_f15` and others): two
// queries whose ids `-parse_deflines` reads share their local id (`gb|AB000001.1|` and
// `lcl|AB000001.1`, both `AB000001.1`), and each keeps its own dropped query and find, in either
// order, as do two queries of generated ids: `DroppedQueries` keys each by its number among the
// run's searched queries, whatever its ids.
#[test]
fn queries_that_share_a_local_id_keep_their_own_dropped_query() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, FastaRecord, ReaderConfig};
    let generated = |fasta: &[u8]| {
        let config = ReaderConfig::query("BLASTP", true, false);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The query's Seq-loc id, as the run checks it (`blast_engine::held_query_id`).
    let own = |record: &FastaRecord| match record.seq_loc_believed() {
        Some(ids) => ids.best.clone(),
        None => crate::seqid::ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(
            record.local_id.as_bytes().to_vec(),
        )),
    };
    let gb_first = b">gb|AB000001.1| one\nMKLV\n>lcl|AB000001.1 two\nMKLVW\n";
    let lcl_first = b">lcl|AB000001.1 one\nMKLV\n>gb|AB000001.1| two\nMKLVW\n";
    for (records, shared) in [
        (parsed_queries(gb_first), true),
        (parsed_queries(lcl_first), true),
        (generated(gb_first), false),
    ] {
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].local_id == records[1].local_id, shared);
        assert_ne!(own(&records[0]), own(&records[1]));
        let finds = DroppedQueries::default();
        // In the reverse order of the run's checks: `set` orders them.
        let entries = records.iter().enumerate().rev().map(|(query, record)| {
            let find = DroppedFind {
                id: Vec::new(),
                title: record.title.clone(),
                letters: record.seq().to_vec(),
            };
            (
                query,
                DroppedQuery::new(&own(record), Some(find), Some(None)),
            )
        });
        finds.set(entries.collect(), true);
        for (query, record) in records.iter().enumerate() {
            let dropped = finds.of(query).expect("the query's own entry");
            assert_eq!(dropped.id, own(record));
            let find = finds.find(query).expect("the query's own find");
            assert_eq!(find.title, record.title);
            assert_eq!(find.letters, record.seq());
        }
        assert!(finds.of(records.len()).is_none());
    }
}

// Review 38 of line RG item X7-2c, A2 (cell `R38a_work/cells/emb.dl.f15`: the holder
// `emb|AB000001.1|` of the query `gb|AB000001.1|`): the four refusals of a sequence that the
// scope can take for a dropped query's id say what it holds in one set of words (`HOLDS_THE_ID`),
// true of every id of the handle that `ScopeDatabase::handle_holder` tests.
#[test]
fn the_refusals_of_a_holder_say_it_holds_an_id_that_the_search_takes_as_the_same() {
    let shared = open_protein_db("ids/pshare_v5");
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: None,
        indexed: None,
    };
    for unsure in [
        Unsure::OtherBatch(1),
        Unsure::Loaded(1),
        Unsure::DomainLoaded(1),
        Unsure::DomainReports(1),
    ] {
        let refusal = database
            .unsure_refusal(AskedId::Query("gb|AB000001.1|"), unsure, 2, "deltablast")
            .to_string();
        assert!(
            refusal.starts_with(
                "the query gb|AB000001.1| has the Seq-id of the database sequence 1, which holds \
                 the id or one that the search takes as the same id, such as one that differs \
                 from it in letter case alone or the same accession under GenBank, EMBL or DDBJ"
            ),
            "{refusal}"
        );
        assert_eq!(refusal.matches(HOLDS_THE_ID).count(), 1, "{refusal}");
        assert_eq!(refusal.matches("letter case").count(), 1, "{refusal}");
    }
}

/// A reported database sequence with the ids `text` and no taxid (`ParsedSubject::of_record`).
fn subject(text: &str) -> ParsedSubject {
    ParsedSubject::of_record(&believed(text), b"db sequence")
}

// Line RG item X7-1 (probes `x71/probe2`, 2026-11-27): what each report does with a sequence that
// NCBI's scope finds by a generated id, and `generated_number`.
#[test]
fn a_generated_id_is_refused_where_a_report_differs() {
    use crate::blastinput::app::Program;
    let spec = |text: &str, kind| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            kind,
        )
        .expect("a field list")
    };
    fn writers(program: Program, writers: Vec<FoundWriter<'_>>) -> FoundWriters<'_> {
        FoundWriters {
            program,
            writers,
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
    }
    let found = subject("lcl|Query_1");
    let differs = FoundMatch::default;
    let effect = |program, writer| {
        writers(program, vec![writer]).generated_effect(&found, 1, (false, true, false), &differs)
    };
    let same = || FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    let aligned = || FoundMatch {
        length: false,
        aligned: true,
        unstraddled: true,
    };
    let sam = |target_letters, found: &dyn Fn() -> FoundMatch| {
        let sam = FoundWriter::Sam {
            target_letters,
            subject_reference: !target_letters,
        };
        writers(Program::Blastn, vec![sam]).generated_effect(
            &subject("lcl|Query_1"),
            1,
            (false, true, false),
            found,
        )
    };
    // SAM reads the found query's length (the target's hard clip, `@SQ LN:` with `SR`, whose one
    // line both batches' reports have, by the one id) and with
    // `SQ` without `SR` its letters over the HSP (`bn.tail.f17`, `bn.sub.f17SQ` of `x71/fix2/ev2`).
    assert_eq!(sam(false, &same), None);
    assert_eq!(sam(true, &same), None);
    assert_eq!(sam(false, &aligned), Some(SAM_EFFECT));
    assert_eq!(
        sam(false, &|| FoundMatch {
            length: true,
            aligned: false,
            unstraddled: true,
        }),
        None
    );
    assert_eq!(
        sam(true, &|| FoundMatch {
            length: true,
            aligned: false,
            unstraddled: true,
        }),
        Some(SAM_EFFECT)
    );
    // Outfmt 0 to 5 and 13 to 16 show the query's title and letters (`bp.qid.f0`, `.f5`).
    for program in [Program::Blastp, Program::Blastn, Program::Tblastx] {
        assert_eq!(
            effect(program, FoundWriter::Pairwise),
            Some(PAIRWISE_EFFECT)
        );
        assert_eq!(
            effect(program, FoundWriter::Anchored),
            Some(QUERY_ANCHORED_EFFECT)
        );
        assert_eq!(effect(program, FoundWriter::Structured), Some(XML_EFFECT));
        // The Seq-annots and the archive write the Seq-align id (`bp.qid.f8`).
        assert_eq!(effect(program, FoundWriter::Annots), None);
        // No taxid: the organism report is NCBI's (`tx.bp.qid.f18` without a taxonomy database).
        assert_eq!(effect(program, FoundWriter::TaxReport), None);
    }
    // The default fields: BLASTN's read nothing of the found query (`bn.qid.f6`); `pident` does
    // elsewhere (`bp.qid.f6`); BLASTX's alignment block throws (`bx.qid.f6`).
    assert_eq!(effect(Program::Blastn, FoundWriter::Table(None)), None);
    assert_eq!(
        effect(Program::Blastp, FoundWriter::Table(None)),
        Some(TABLE_EFFECT)
    );
    assert_eq!(
        effect(Program::Blastx, FoundWriter::Table(None)),
        Some(TABLE_EFFECT)
    );
    // A found query with the sequence's letters over the HSP: the default fields are NCBI's
    // (`bp.tail.f6` of `x71/fix2/ev2`), not BLASTX's.
    let table = |program, found: &dyn Fn() -> FoundMatch| {
        writers(program, vec![FoundWriter::Table(None)]).generated_effect(
            &subject("lcl|Query_1"),
            1,
            (false, true, false),
            found,
        )
    };
    assert_eq!(table(Program::Blastp, &aligned), None);
    assert_eq!(table(Program::Tblastx, &aligned), None);
    assert_eq!(table(Program::Blastx, &same), Some(TABLE_EFFECT));
    let kind = crate::report::archive::options::RequestKind::Blastn;
    let ids = spec("6 qseqid sseqid sacc evalue", kind);
    let titled = spec("6 qseqid sseqid stitle", kind);
    assert_eq!(
        effect(Program::Blastn, FoundWriter::Table(Some(&ids))),
        None
    );
    assert_eq!(
        effect(Program::Blastn, FoundWriter::Table(Some(&titled))),
        Some(TABLE_EFFECT)
    );
    // `sallgi` of a sequence of two lines is `0;0`, the found query's `0` (NCBI 2.17.0's TBLASTN
    // and BLASTX write that); of one line both are `0`.
    let two_lines = db_record(&[
        ("lcl|Query_1", "first line", None),
        ("lcl|other", "second line", None),
    ]);
    let sallgi = spec("6 qseqid sallgi", kind);
    let of_lines = |sequence: &ParsedSubject| {
        let writers = writers(Program::Tblastn, vec![FoundWriter::Table(Some(&sallgi))]);
        writers.generated_effect(sequence, 1, (false, true, false), &same)
    };
    assert_eq!(of_lines(&two_lines), Some(TABLE_EFFECT));
    assert_eq!(of_lines(&found), None);
    // A generated id in another letter case (`lcl|query_1`): the found query's id is `Query_1`,
    // which the default fields' `saccver`, `sseqid`, `sacc` and `saccver` show (review 2 of X7-1,
    // B1: `bn.case.f6`, `bp.case.f6id`); its letters do not change that.
    let case = |program, writer: FoundWriter<'_>, found: &dyn Fn() -> FoundMatch| {
        writers(program, vec![writer]).generated_effect(
            &subject("lcl|query_1"),
            1,
            (false, false, false),
            found,
        )
    };
    for program in [Program::Blastn, Program::Blastp, Program::Tblastx] {
        assert_eq!(
            case(program, FoundWriter::Table(None), &same),
            Some(TABLE_EFFECT)
        );
        assert_eq!(
            case(program, FoundWriter::Table(Some(&ids)), &same),
            Some(TABLE_EFFECT)
        );
        // The Seq-annots write the Seq-align id.
        assert_eq!(case(program, FoundWriter::Annots, &same), None);
    }
    let length = spec("6 qseqid slen evalue", kind);
    assert_eq!(
        case(Program::Blastn, FoundWriter::Table(Some(&length)), &same),
        None
    );
    // TBLASTN's `sstrand`: `N/A` for the protein query that NCBI finds (B2, `tn.sstrand`), in any
    // case of the id; its other fields of the default form are refused as before.
    let tn_kind = crate::report::archive::options::RequestKind::Tblastn;
    let strand = spec("6 qseqid sseqid sstrand sstart send", tn_kind);
    let starts = spec("6 qseqid sseqid sstart send", tn_kind);
    assert_eq!(
        effect(Program::Tblastn, FoundWriter::Table(Some(&strand))),
        Some(TABLE_EFFECT)
    );
    assert_eq!(
        effect(Program::Tblastn, FoundWriter::Table(Some(&starts))),
        None
    );
    assert_eq!(
        effect(Program::Tblastx, FoundWriter::Table(Some(&strand))),
        None
    );
    // The subject frames: a plus-strand frame reads only the HSP's start, a minus-strand one the
    // found query's length (`GetFrame`), where the alignment block opens (`tn.n_exact.f6frame`).
    let frame = |program, kind, minus, compared: &dyn Fn() -> FoundMatch| {
        writers(
            program,
            vec![FoundWriter::Table(Some(&spec(
                "6 qseqid sseqid sstart sframe",
                kind,
            )))],
        )
        .generated_effect(&found, 5, (false, true, minus), compared)
    };
    // Without a field that opens the block NCBI writes `0` (`tn.n_exact.f6frame`).
    let closed = spec("6 qseqid sseqid sframe frames", tn_kind);
    assert_eq!(
        writers(Program::Tblastn, vec![FoundWriter::Table(Some(&closed))]).generated_effect(
            &found,
            5,
            (false, true, true),
            &differs
        ),
        None
    );
    let tx_kind = crate::report::archive::options::RequestKind::Tblastx;
    assert_eq!(frame(Program::Tblastn, tn_kind, false, &differs), None);
    assert_eq!(
        frame(Program::Tblastn, tn_kind, true, &differs),
        Some(TABLE_EFFECT)
    );
    assert_eq!(frame(Program::Tblastx, tx_kind, false, &differs), None);
    assert_eq!(
        frame(Program::Tblastx, tx_kind, true, &differs),
        Some(TABLE_EFFECT)
    );
    assert_eq!(frame(Program::Tblastx, tx_kind, true, &same), None);
    // The first report that differs names the effect.
    let both = writers(
        Program::Blastp,
        vec![FoundWriter::Annots, FoundWriter::Structured],
    );
    assert_eq!(
        both.generated_effect(&found, 1, (false, true, false), &differs),
        Some(XML_EFFECT)
    );
    // The Seq-annots and the archive write the Seq-align id alone, whatever the found query's
    // letters, also in psiblast's and deltablast's rounds that make a PSSM, which reads the found
    // query's letters as NCBI's (line RG-XT item X7-2d, `it2.ps.qid`; `search_reads` is read by
    // the walk that notes each scope apart alone).
    for search_reads in [
        SearchReads::None,
        SearchReads::Psiblast,
        SearchReads::Deltablast,
    ] {
        let rounds = FoundWriters {
            search_reads,
            ..writers(Program::Blastp, vec![FoundWriter::Annots])
        };
        assert_eq!(
            rounds.generated_effect(&found, 1, (false, true, false), &differs),
            None,
            "{search_reads:?}"
        );
        assert!(rounds.shows_shown(), "{search_reads:?}");
    }
    // KB-12's substitution of a `-parse_deflines` id: the tables of ids and the Seq-annots.
    assert!(writers(
        Program::Blastn,
        vec![FoundWriter::Table(Some(&ids)), FoundWriter::Annots]
    )
    .shows_shown());
    // BLASTN's SAM writes the found query (line RG item X7-2b, `writes_found`), and so does its
    // pairwise report (X7-3 slice b-3, `finds_of`).
    assert!(writers(
        Program::Blastn,
        vec![FoundWriter::Sam {
            target_letters: false,
            subject_reference: false,
        }]
    )
    .shows_shown());
    assert!(writers(Program::Blastn, vec![FoundWriter::Pairwise]).shows_shown());
}

// Line RG item X7-3 (RG-XT's Q-XT2): the pairwise report (outfmt 0, with `-html` and `-show_gis`)
// writes BLASTP's engine's own and weak finds (blastp, psiblast, deltablast, every round) from
// the found query's record and letters, and so do its query-anchored formats (PR-C,
// `a_blastp_anchored_report_writes_finds`); other programs and the programs' narrower rules keep
// LOSAT's refusal. The structured reports write the found query where the program's rows read it
// (`writes_one`, line RG item X7-2c), each format of a call alone (line RG item X7-2h).
#[test]
fn the_pairwise_report_writes_blastp_finds() {
    use crate::blastinput::app::Program;
    let writers = |program, writers, finds| FoundWriters {
        program,
        writers,
        search_reads: SearchReads::None,
        finds,
        alone: false,
        split: false,
    };
    let pairwise = |program, finds| writers(program, vec![FoundWriter::Pairwise], finds);
    let blastp = pairwise(Program::Blastp, WrittenFinds::All);
    assert_eq!(blastp.finds_of(&FoundWriter::Pairwise), WrittenFinds::All);
    assert!(blastp.shows_shown());
    // Generated-id finds keep `PAIRWISE_EFFECT` (`writes_found`).
    assert!(!blastp.writes_found());
    for finds in [
        WrittenFinds::GeneratedOnly,
        WrittenFinds::WithoutRows,
        WrittenFinds::Refused,
    ] {
        let narrower = pairwise(Program::Blastp, finds);
        assert_eq!(narrower.finds_of(&FoundWriter::Pairwise), finds);
        assert!(!narrower.shows_shown(), "{finds:?}");
    }
    // BLASTX's (and RPSTBLASTN's) pairwise report writes them (PR-D slice d-1), and its
    // query-anchored formats (d-4a); TBLASTX's pairwise report too (d-2), and TBLASTN's (d-3),
    // and their query-anchored formats (d-4b).
    for program in [Program::Blastx, Program::Tblastx, Program::Tblastn] {
        let lifted = pairwise(program, WrittenFinds::All);
        assert_eq!(lifted.finds_of(&FoundWriter::Pairwise), WrittenFinds::All);
        assert!(lifted.shows_shown(), "{program:?}");
        assert!(lifted.describes_found(), "{program:?}");
        let anchored = writers(program, vec![FoundWriter::Anchored], WrittenFinds::All);
        assert_eq!(
            anchored.finds_of(&FoundWriter::Anchored),
            WrittenFinds::All,
            "{program:?}"
        );
    }
    // The structured reports keep LOSAT's refusal (X7-2c).
    assert_eq!(
        blastp.finds_of(&FoundWriter::Structured),
        WrittenFinds::Refused
    );
    let structured = writers(
        Program::Blastp,
        vec![FoundWriter::Pairwise, FoundWriter::Structured],
        WrittenFinds::All,
    );
    // Line RG item X7-2h: each format of one call is judged as its own command line (the pairwise
    // report writes the find alone, `db.x73.bp.own_lcl.mp1d.f0`, and so does the structured
    // report alone, `db.x7.bp.qid.f5`), so `[0, 5]` shows it where the union used to keep the
    // refusal (`finds_of` still answers `Refused` for the structured report: the verdict reads
    // `writes_one` for it).
    assert!(structured.shows_shown());
    assert!(structured.shows_one(&FoundWriter::Pairwise));
    assert!(structured.shows_one(&FoundWriter::Structured));
    assert_eq!(blastp.finds_of(&FoundWriter::Annots), WrittenFinds::All);
}

// Line RG item X7-3 PR-C: BLASTP's engine's query-anchored formats (outfmt 1 to 4: blastp,
// psiblast, deltablast, rpsblast) and BLASTN's write own and weak finds from the found query's
// Bioseq (`blastp::blast_engine::anchored::AnchoredSequences`,
// `blastn::anchored::AnchoredSequences`), and their description tables, which are the pairwise
// report's, the titles that display ids name, as every program's (PR-D); PHI-BLAST's narrower
// rule and generated-id finds keep LOSAT's refusal.
#[test]
fn a_blastp_anchored_report_writes_finds() {
    use crate::blastinput::app::Program;
    let anchored = |program, finds| FoundWriters {
        program,
        writers: vec![FoundWriter::Anchored],
        search_reads: SearchReads::None,
        finds,
        alone: false,
        split: false,
    };
    // Every program's, BLASTX's (PR-D slice d-4a), TBLASTN's and TBLASTX's (d-4b) too.
    for program in [
        Program::Blastp,
        Program::Blastn,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        let writes = anchored(program, WrittenFinds::All);
        assert_eq!(
            writes.finds_of(&FoundWriter::Anchored),
            WrittenFinds::All,
            "{program:?}"
        );
        assert!(writes.shows_shown(), "{program:?}");
        assert!(writes.describes_found(), "{program:?}");
        // Generated-id finds keep `QUERY_ANCHORED_EFFECT` (`writes_found`).
        assert!(!writes.writes_found(), "{program:?}");
    }
    // PHI-BLAST (`WithoutRows`) and the narrower rules keep the refusal.
    for finds in [
        WrittenFinds::GeneratedOnly,
        WrittenFinds::WithoutRows,
        WrittenFinds::Refused,
    ] {
        let narrower = anchored(Program::Blastp, finds);
        assert_eq!(narrower.finds_of(&FoundWriter::Anchored), finds);
        assert!(!narrower.shows_shown(), "{finds:?}");
        assert!(!narrower.describes_found(), "{finds:?}");
    }
}

// Line RG item X7-3 slice b-3: BLASTN's pairwise report writes own and weak finds and the
// titles that display ids name, as BLASTP's, and so do its query-anchored formats (PR-C slice
// c-2); a call whose only note is a described title still gives its view
// (`FoundFrom::described_query`) while `any` stays false (the tables' gate).
#[test]
fn the_pairwise_report_writes_blastn_finds() {
    use crate::blastinput::app::Program;
    let pairwise = |writers| FoundWriters {
        program: Program::Blastn,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let blastn = pairwise(vec![FoundWriter::Pairwise]);
    assert_eq!(blastn.finds_of(&FoundWriter::Pairwise), WrittenFinds::All);
    assert!(blastn.shows_shown());
    assert!(blastn.describes_found());
    // Generated-id finds keep `PAIRWISE_EFFECT` (`writes_found`).
    assert!(!blastn.writes_found());
    assert_eq!(blastn.finds_of(&FoundWriter::Anchored), WrittenFinds::All);
    assert!(pairwise(vec![FoundWriter::Pairwise, FoundWriter::Anchored]).shows_shown());
    assert_eq!(
        blastn.finds_of(&FoundWriter::Structured),
        WrittenFinds::Refused
    );
    let run = pairwise(vec![FoundWriter::Pairwise, FoundWriter::Structured]);
    // Line RG item X7-2h: `[0, 5]` of BLASTN shows the find as each format alone does (the pairwise
    // report, `db.x73.bn.own_lcl.mp1d.f0`, the structured report, `db.x7.bn.qid.f5`).
    assert!(run.shows_shown());
    // The pairwise writer's description lines still read the described titles; the structured
    // writer refuses them on its own (`refuse_display_id_of_a_query`).
    assert!(run.describes_found());

    let queries = [(believed("lcl|kcd8"), &b"q disp pos1"[..], 360)];
    let span = (0..usize::MAX, 0..usize::MAX);
    let mut seen = FoundShown::default();
    assert!(seen.numbered_from(0).described_query(0, 4).is_none());
    let disp = subject("gi|91008|lcl|kcd8");
    seen.note_described(
        (0, 4),
        (disp.display_other_id(), disp.reported_keys()),
        span,
        (records(&queries), None),
        false,
        (DisplayLookup::Lines, NoteTo::Notes),
    )
    .unwrap();
    assert!(seen.is_empty());
    let call = seen.numbered_from(0);
    assert!(!call.any());
    assert_eq!(
        call.described_query(0, 4).map(FoundBioseq::length),
        Some(360)
    );
    assert!(call.of(0, 4).is_none());
    assert!(call.described_query(1, 4).is_none());
    // A later call's query 0 is the run's query 1.
    assert!(seen.numbered_from(1).described_query(0, 4).is_none());
}

#[test]
fn a_generated_number_is_a_local_query_id_in_any_case() {
    let number = |text: &str| crate::seqid::relation::generated_number(&believed(text).ids[0]);
    assert_eq!(number("lcl|Query_1"), Some(1));
    assert_eq!(number("lcl|query_27"), Some(27));
    assert_eq!(number("lcl|QUERY_3"), Some(3));
    assert_eq!(number("lcl|Query_01"), None);
    assert_eq!(number("lcl|Query_"), None);
    assert_eq!(number("lcl|Query_1a"), None);
    assert_eq!(number("lcl|Subject_1"), None);
    assert_eq!(number("ref|NP_1.1|"), None);
}

#[test]
fn the_generated_ids_of_a_batch_find_a_local_id_of_its_queries() {
    use crate::blastinput::query_batch::{index_of_generated_ids, GeneratedQueries};
    let make = || index_of_generated_ids(["Query_1", "Query_2"]);
    let batch = GeneratedQueries::new(&make, None, 0..2);
    assert!(batch.found(&subject("lcl|Query_2")).is_some());
    assert!(batch.found(&subject("lcl|query_1")).is_some());
    assert!(batch.found(&subject("lcl|Query_3")).is_none());
    assert!(batch.found(&subject("gi|5|ref|NP_1.1|")).is_none());
    // Outfmt 5 with records not read yet: their numbers (`b1.bp.q2x.f5`).
    let kept = GeneratedQueries::new(&make, Some(3..5), 0..2);
    assert!(kept.found(&subject("lcl|Query_4")).is_some());
    assert!(kept.found(&subject("lcl|Query_5")).is_none());
    // The found query's own spelling (review 2 of X7-1, B1): the reports show `Query_1` for a
    // sequence `lcl|query_1`.
    assert!(batch.spells(&subject("lcl|Query_2")));
    assert!(!batch.spells(&subject("lcl|query_1")));
    assert!(!batch.spells(&subject("lcl|QUERY_2")));
    assert!(kept.spells(&subject("lcl|Query_4")));
    assert!(!kept.spells(&subject("lcl|query_4")));
}

/// A later batch's query that a scope of outfmt 5 finds by its generated id (`Query_N` past the
/// batch's last input record, `GeneratedQueries::held_at_prefetch`) is found (its refusal) but not
/// noted: NCBI's scope at the batch's prefetch does not hold it yet, and the prefetch looks the
/// sequence up (probe `x72a2/p1` of line RG item X7-2a-2: NCBI stops there, `db.ldo.bn.later.5`).
/// The batch's own queries and those of the batches before are noted, every find of a PSSM's
/// query too (no number of the run).
#[test]
fn a_later_batchs_query_is_found_but_not_noted_for_the_prefetch() {
    use crate::blastinput::query_batch::{index_of_generated_ids, GeneratedQueries};
    // The run's records (outfmt 5, every record read before the search): the batch is the second
    // record, `Query_2`.
    let whole = || index_of_generated_ids(["Query_1", "Query_2", "Query_3"]);
    let batch = GeneratedQueries::new(&whole, None, 0..2);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_3"),
        (1, 7),
        &batch
    ));
    assert!(!batch.held_at_prefetch(&subject("lcl|query_3")));
    assert!(seen.is_empty());
    for (ordinal, id) in [(5, "lcl|Query_1"), (6, "lcl|QUERY_2")] {
        assert!(batch.held_at_prefetch(&subject(id)));
        assert!(note_generated_find(
            &mut seen,
            &subject(id),
            (1, ordinal),
            &batch
        ));
    }
    assert!(seen.finds_in(1..2, 5) && seen.finds_in(1..2, 6) && !seen.finds_in(1..2, 7));
    // A stream of records (the batch's record and the numbers of the others, `later`).
    let own = || index_of_generated_ids(["Query_2"]);
    let stream = GeneratedQueries::new(&own, Some(1..4), 0..2);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_1"),
        (1, 5),
        &stream
    ));
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_3"),
        (1, 7),
        &stream
    ));
    assert!(seen.finds_in(1..2, 5) && !seen.finds_in(1..2, 7));
    // A PSSM's query: its local id has no number, a `Query_N` one is the PSSM's own.
    let pssm = || index_of_generated_ids(["myprot", "Query_9"]);
    let kept = GeneratedQueries::new(&pssm, None, 0..usize::MAX);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|myprot"),
        (0, 1),
        &kept
    ));
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_9"),
        (0, 2),
        &kept
    ));
    assert!(seen.finds_in(0..1, 1) && seen.finds_in(0..1, 2));
}

// Review 1 of line RG item X7-2a-2, B1 (checklist item 4): a reported subject that the scope of
// its report's batch finds as a query, by the query's own id (`note`) or by a generated one
// (`note_generated_find`), is a found pair (what the walks of BLASTN and TBLASTX take for
// `CallReads::found`: `FoundFrom::hides_ordinal`), so the walk loads nothing of it and its rows,
// the found query's, look no taxid up (`HitLoads::loaded`, `HitLoads::loaded_in`). One that the
// scope finds only weakly (an accession without the version that the query has, NCBI's weak
// match too; a name with the release of `sp|` for one without, LOSAT's weak keys alone), or
// that a later batch's query holds (outfmt 5) is not noted: the walk loads it, and its rows look
// its taxid up. One that several queries hold is noted with the first added (item b5-2 of line
// RG-KB).
#[test]
fn only_a_noted_find_leaves_a_subjects_rows_without_a_lookup() {
    use crate::blastinput::query_batch::{index_of_generated_ids, GeneratedQueries};
    use crate::report::db_subject::{
        AfterThrow, CallReads, FormatThrow, HitLoads, LoadsBefore, ReportRead, RunThrow,
    };
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb||NAMEA_HUMAN"), &b"two"[..], 12),
        (believed("pir||AB12"), &b"three"[..], 12),
    ];
    let twice = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb|AAQ00001.1|"), &b"again"[..], 12),
    ];
    // The run's records of outfmt 5 (every record read before the search): the batch is the
    // second record, `Query_2`; `Query_3` is a later batch's.
    let whole = || index_of_generated_ids(["Query_1", "Query_2", "Query_3"]);
    let generated = GeneratedQueries::new(&whole, None, 0..2);
    // The subject (ordinal id 1) whose Seq-align id is `reported`, as the query of report 0 (the
    // call's query 0) sees it: noted or not.
    let note = |reported: &str, holders: &[(BelievedIds, &'static [u8], usize)]| {
        let mut seen = FoundShown::default();
        let subject = subject(reported);
        let noted = if reported.starts_with("lcl|Query_") {
            // Every generated find counts for the refusal; a later batch's is not noted.
            assert!(note_generated_find(&mut seen, &subject, (0, 1), &generated));
            !seen.is_empty()
        } else {
            let reported_id = believed(reported).ids.into_iter().next().unwrap();
            let keys = crate::seqid::relation::ReportedKeys::of(&reported_id, None);
            seen.note(
                0,
                1,
                (&keys, &reported_id),
                0..usize::MAX,
                0..usize::MAX,
                records(holders),
                true,
            )
            .is_ok()
        };
        (seen, subject, noted)
    };
    let run = || FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow));
    for (case, reported, holders, found) in [
        ("own", "gb|AAQ00001.1|", &queries[..], true),
        ("generated", "lcl|Query_2", &queries[..], true),
        ("weak noted", "gb|AAQ00001|", &queries[..], true),
        ("weak refused", "pir|AB12|", &queries[..], false),
        (
            "weak keys only",
            "sp|P0C000|NAMEA_HUMAN",
            &queries[..],
            false,
        ),
        ("several", "gb|AAQ00001.1|", &twice[..], true),
        ("later", "lcl|Query_3", &queries[..], false),
    ] {
        let (seen, subject, noted) = note(reported, holders);
        assert_eq!(noted, found, "{case}");
        let seen = seen.numbered_from(0);
        // Review 1, N5: the batch's prefetch hides only a noted find (`finds_in`,
        // `PrefetchQueries::finds`), not a weak or later one.
        assert_eq!(seen.narrow(0..1).finds_in_batch(1), found, "{case}");
        let none = crate::seqid::relation::QueryIndex::default;
        let prefetch = crate::algorithm::common::database::PrefetchQueries::new(0, Some(0), &none);
        assert_eq!(prefetch.finding(seen, 0..1).finds(1), found, "{case}");
        let call = CallReads {
            found: [(0, 1)]
                .into_iter()
                .filter(|&(report, key)| seen.hides_ordinal([report], key as u32))
                .collect(),
            ..CallReads::default()
        };
        let subject = subject.in_database(crate::seqdb::DbSequence::of_unrestricted(1));
        for one_by_one in [true, false] {
            let read = ReportRead {
                one_by_one,
                batch: Some(0),
                prefetch_fails: false,
            };
            let loads = HitLoads::of_call(
                LoadsBefore::none(),
                run(),
                [(read, vec![Some(1)])],
                |key: usize| (key == 1).then_some(&subject),
                |_, _| 0,
                (&call, &|_| None),
            );
            let case = format!("{case}, one by one {one_by_one}");
            assert_eq!(loads.found(0, 1), found, "{case}");
            assert_eq!(loads.loaded(1), !found, "{case}");
            assert_eq!(loads.loaded_in(0..1, 1), !found, "{case}");
        }
    }
}

/// A sequence that a batch's scope finds by a generated id (`note_generated_find`): the scope
/// answers its id with the query in that batch (`hides_ordinal` with the other kind's notes, one
/// predicate), no Bioseq is kept for it (`of`), and the holders see it (`finds`,
/// `scope_finds`; line DBID hr-2a, review 2 of phase B, H1: `BATCH_SIZE=1 blastp -db
/// "pQg4 zQg4" -query gq_hq.faa`, rows `db.hr2.*.gmi.*`).
#[test]
fn a_generated_id_find_is_noted_for_the_holders() {
    use crate::blastinput::query_batch::{index_of_generated_ids, GeneratedQueries};
    let make = || index_of_generated_ids(["Query_2"]);
    let batch = GeneratedQueries::new(&make, None, 0..2);
    let mut seen = FoundShown::default();
    assert!(seen.is_empty());
    assert!(!note_generated_find(
        &mut seen,
        &subject("lcl|Query_1"),
        (0, 4),
        &batch
    ));
    assert!(seen.is_empty());
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_2"),
        (1, 3),
        &batch
    ));
    assert!(!seen.is_empty());
    assert!(seen.of(1, 3).is_none());
    assert!(seen.scope_finds([1], 3).every);
    // Query 0 (another batch, whose scope does not hold `Query_2`) reports it too: partial.
    assert!(!seen.scope_finds([0, 1], 3).every);
    // The holders ask the call's reporting queries (`scope_finds`): query 1's scope finds it by a
    // generated id, query 0's does not; a call whose reporting queries do not include query 1
    // sees no find (review 3 of phase B, M1: per call, not of the run).
    let partial = ScopeFinds {
        every: false,
        generated: true,
    };
    assert_eq!(seen.scope_finds([0, 1], 3), partial);
    assert_eq!(seen.scope_finds([0], 3), ScopeFinds::default());
    assert_eq!(seen.scope_finds([0, 1], 4), ScopeFinds::default());
    let every = ScopeFinds {
        every: true,
        generated: true,
    };
    assert_eq!(seen.scope_finds([1], 3), every);
    assert!(seen.finds(3));
    // A generated id is found in its query's batch alone.
    assert!(seen.finds_in(1..2, 3));
    assert!(!seen.finds_in(0..1, 3));
    assert!(seen.numbered_from(0).any());
    assert!(seen.numbered_from(0).hides_ordinal([1], 3));
    assert!(seen.numbered_from(1).hides_ordinal([0], 3));
    assert_eq!(seen.numbered_from(1).scope_finds([0], 3), every);
    assert_eq!(seen.numbered_from(1).scope_finds([0, 1], 3), partial);
    assert_eq!(seen.numbered_from(0).scope_finds([0, 1], 3), partial);
    assert_eq!(
        FoundFrom::default().scope_finds([0], 3),
        ScopeFinds::default()
    );
    // A `-parse_deflines` note of query 0 and the generated one of query 1: every reporting query's
    // scope finds a query for the sequence.
    let queries = [(believed("pdb|1AB1|A"), &b"q"[..], 46)];
    seen.note(
        0,
        3,
        (&keys("pdb|1AB1|A"), &id("pdb|1AB1|A")),
        0..1,
        0..1,
        records(&queries),
        true,
    )
    .unwrap();
    assert!(seen.scope_finds([0, 1], 3).every);
}

/// A database record of the lines `lines` (ids in FASTA form, title, taxid).
fn db_record(lines: &[(&str, &str, Option<i32>)]) -> ParsedSubject {
    let deflines = lines
        .iter()
        .map(|&(ids, title, taxid)| crate::seqid::BlastDefline {
            title: Some(title.as_bytes().to_vec()),
            ids: believed(ids).ids,
            taxid,
            ..Default::default()
        })
        .collect();
    ParsedSubject::new(crate::seqid::DeflineSet {
        deflines,
        utf8: false,
    })
    .unwrap()
}

// Line DBID hr-2a, review 3 of phase B, M1: the holder's record (`zQgn4`'s `lcl|hx7 ^A
// lcl|Query_2`, read by its second line) in the place of the subject's own (`pQgn4`'s
// `lcl|Query_2`), for a subject that one reporting query's scope finds by a generated id and
// another's does not: written where every report writes the two alike (rows
// `db.hr2.{bn,mb,bp}.gmi3.*`), refused where one writes a value that differs
// (`db.hr2.bp.gmi3.b1.6.reject`).
#[test]
fn a_holder_is_written_where_every_report_writes_it_as_the_subject() {
    use crate::blastinput::app::Program;
    let spec = |text: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastn,
        )
        .expect("a field list")
    };
    let own = db_record(&[("lcl|Query_2", "sx subject named Query_2", None)]);
    let holder = |second: &str, taxid| {
        let record = db_record(&[
            ("lcl|hx7", "hx holder own line", taxid),
            (second, "hx line holding Query_2", taxid),
        ]);
        ParsedSubject::shown_by(&record, 1, &own).unwrap()
    };
    let held = holder("lcl|Query_2", None);
    let apart = FoundMatch::default();
    let alike = FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    let effect = |program, writer, held: &ParsedSubject, found| {
        FoundWriters {
            program,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .held_effect(
            (&own, held),
            (program == Program::Blastp, false, true, true),
            false,
            &|| found,
        )
    };
    // BLASTN's default fields read the id alone (`gn3.mi2.b1.7`, `.mb.6`); BLASTP's read the
    // letters (`g3.mi2.b1.6`).
    assert_eq!(
        effect(Program::Blastn, FoundWriter::Table(None), &held, apart),
        None
    );
    assert_eq!(
        effect(Program::Blastp, FoundWriter::Table(None), &held, apart),
        Some(TABLE_EFFECT)
    );
    assert_eq!(
        effect(Program::Blastp, FoundWriter::Table(None), &held, alike),
        None
    );
    let ids = spec("6 qseqid sseqid evalue bitscore");
    for program in [Program::Blastn, Program::Blastp] {
        assert_eq!(
            effect(program, FoundWriter::Table(Some(&ids)), &held, apart),
            None
        );
    }
    // The length, the names and titles, the pairwise and structured reports.
    let slen = spec("6 qseqid sseqid slen");
    fn table(fields: &crate::report::tabular::TabularSpec) -> FoundWriter<'_> {
        FoundWriter::Table(Some(fields))
    }
    assert_eq!(
        effect(Program::Blastn, table(&slen), &held, apart),
        Some(TABLE_EFFECT)
    );
    assert_eq!(effect(Program::Blastn, table(&slen), &held, alike), None);
    // The holder has two lines, so its `sallseqid` and `sallacc` list two ids.
    let [stitle, sallseqid, sallacc] =
        ["stitle", "sallseqid", "sallacc"].map(|field| spec(&format!("6 qseqid {field}")));
    for fields in [&stitle, &sallseqid, &sallacc] {
        assert!(effect(Program::Blastn, table(fields), &held, alike).is_some());
    }
    // Titles that are the sequence's own (review RV_R3FM M1), but for `salltitles` of more lines;
    // a query's record writes `N/A`.
    let titled = |titles: &[(&str, &str)]| {
        let lines: Vec<_> = titles
            .iter()
            .map(|&(id, title)| (id, title, None))
            .collect();
        db_record(&lines)
    };
    let one = titled(&[("lcl|a", "same")]);
    let two = titled(&[("lcl|b", "same"), ("lcl|a", "same")]);
    let two = ParsedSubject::shown_by(&two, 1, &one).unwrap();
    let title_effect = |fields: &crate::report::tabular::TabularSpec, held| {
        FoundWriters {
            program: Program::Blastn,
            writers: vec![table(fields)],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .held_effect((&one, held), (false, false, false, false), false, &|| alike)
    };
    assert_eq!(title_effect(&stitle, &two), None);
    assert!(title_effect(&spec("6 qseqid salltitles"), &two).is_some());
    assert_eq!(title_effect(&spec("6 qseqid staxids"), &two), None);
    let fields = [
        ("sacc stitle staxid", false),
        ("staxids slen sgi", false),
        ("salltitles", true),
        ("sallgi", true),
    ]
    .map(|(fields, shows)| (spec(&format!("6 qseqid {fields}")), shows));
    // Under a positive list the organism report alone counts as apart, where a taxonomy database is
    // found: the tables read nothing of the list's Seq-aligns (review RVR3FQ N2).
    let listed = |writer, listed| {
        FoundWriters {
            program: Program::Blastn,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .held_effect((&one, &two), (false, true, false, false), listed, &|| alike)
    };
    assert_eq!(listed(FoundWriter::TaxReport, false), None);
    assert!(listed(FoundWriter::TaxReport, true).is_some());
    for (fields, shows) in &fields {
        assert_eq!(listed(table(fields), true).is_some(), *shows);
    }
    // Of a record of one line of the same accession (`pir||AB12` for `pir|AB12|`: `AB12` for both)
    // `sallacc` is the same and `sallseqid` not; SAM lists it as another subject with `SR`.
    let sam = |subject_reference| FoundWriter::Sam {
        target_letters: false,
        subject_reference,
    };
    let (stored, weak) = (
        db_record(&[("pir|AB12|", "subject", None)]),
        db_record(&[("pir||AB12", "weak", None)]),
    );
    // Not where another query's scope finds the sequence by a generated id: NCBI writes the first
    // word of that query's title as its `sallacc`.
    let weak_effect = |writer, generated| {
        FoundWriters {
            program: Program::Blastn,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .held_effect(
            (&stored, &weak),
            (false, false, false, generated),
            false,
            &|| alike,
        )
    };
    assert_eq!(weak_effect(table(&sallacc), false), None);
    assert_eq!(weak_effect(table(&sallacc), true), Some(TABLE_EFFECT));
    assert_eq!(weak_effect(table(&sallseqid), false), Some(TABLE_EFFECT));
    assert_eq!(weak_effect(sam(false), false), None);
    assert_eq!(weak_effect(sam(true), false), Some(SAM_EFFECT));
    // Whether a sequence has an `@SQ` line there is not told by the records that stand in its place
    // (review RVR3FQ N1): they are not compared for one record.
    let apart_always = |writer| {
        FoundWriters {
            program: Program::Blastn,
            writers: vec![table(&sallacc), writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .writes_records_apart()
    };
    assert!(apart_always(sam(true)) && apart_always(FoundWriter::Pairwise));
    assert!(!apart_always(sam(false)) && !apart_always(FoundWriter::Annots));
    // SAM names the sequence by the record's id with a version where its own has none (review
    // RV_R3FI H1: `gb|AF123456.1|` for `gb|AF123456|`).
    let versions = ["gb|AF123456|", "gb|AF123456.1|"].map(|id| db_record(&[(id, "one", None)]));
    let named = |held| {
        FoundWriters {
            program: Program::Blastn,
            writers: vec![sam(false)],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .held_effect(
            (&versions[0], held),
            (false, false, false, false),
            false,
            &|| alike,
        )
    };
    assert_eq!(named(&versions[0]), None);
    assert_eq!(named(&versions[1]), Some(SAM_EFFECT));
    assert_eq!(effect(Program::Blastn, sam(true), &held, alike), None);
    for writer in [FoundWriter::Pairwise, FoundWriter::Structured] {
        assert!(effect(Program::Blastn, writer, &held, alike).is_some());
    }
    assert_eq!(
        effect(Program::Blastn, FoundWriter::Annots, &held, apart),
        None
    );
    // A GI of the holder's line, and a taxid of its lines, where a table prints them.
    let gi = holder("gi|77|lcl|Query_2", None);
    let sgi = spec("6 qseqid sgi");
    assert!(effect(Program::Blastn, table(&sgi), &gi, alike).is_some());
    assert_eq!(effect(Program::Blastn, table(&sgi), &held, alike), None);
    // `sallgi` lists the GI of each of the holder's two lines (`0;0`), the subject's one (`0`).
    let sallgi = spec("6 qseqid sallgi");
    assert!(effect(Program::Blastn, table(&sallgi), &held, alike).is_some());
    let taxid = holder("lcl|Query_2", Some(9606));
    let staxid = spec("6 qseqid staxid");
    assert!(effect(Program::Blastn, table(&staxid), &taxid, alike).is_some());
    assert_eq!(effect(Program::Blastn, table(&staxid), &held, alike), None);
    assert_eq!(effect(Program::Blastn, table(&ids), &taxid, alike), None);
}

/// `compare_found`: a query record has the database sequence's length where it is as long, and
/// its letters over the HSPs where its letters there (upper-cased, as NCBI's reader keeps them)
/// are the sequence's; a protein's `X` is a letter as any other (a `>?` gap line's too, probe
/// `x71/fix3/gap`), and a range past the record's end is not (`tests/non_utf8_names` R3_7 and
/// R7: `q` against its copy `lcl|Query_1` of `q1_sq1`; `x71/fix2/ev2` `bp.tail`, `tx.tail`).
#[test]
fn a_query_record_has_the_database_sequence_letters_over_the_hsps() {
    use crate::seqdb::{SeqDb, SeqType};
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let protein = SeqDb::open(dir.join("q1_sq1").to_str().unwrap(), SeqType::Protein).unwrap();
    let q = b"MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAWAHVDDMPNALSA\
LSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";
    let whole = [0..q.len()];
    let both = FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    assert_eq!(compare_found(q, q.len(), &protein, 0, &whole), both);
    assert_eq!(
        compare_found(&q.to_ascii_lowercase(), q.len(), &protein, 0, &whole),
        both
    );
    // A record cut at its start: neither the length nor the letters over the whole sequence; its
    // letters over a range that it shares at the same place would be, here they are shifted.
    assert_eq!(
        compare_found(&q[1..], q.len() - 1, &protein, 0, &whole),
        FoundMatch {
            length: false,
            aligned: false,
            unstraddled: false,
        }
    );
    // A record that ends early: its letters over the HSPs before its end are the sequence's.
    assert_eq!(
        compare_found(&q[..100], 100, &protein, 0, &[3..40, 50..100]),
        FoundMatch {
            length: false,
            aligned: true,
            unstraddled: true,
        }
    );
    let past = compare_found(&q[..100], 100, &protein, 0, &[50..101]);
    assert!(!past.aligned && !past.unstraddled);
    // A range wholly past the record's end reads gaps (`tx.tail.f6`) but straddles nothing.
    let beyond = compare_found(&q[..100], 100, &protein, 0, &[110..120]);
    assert!(!beyond.aligned && beyond.unstraddled);
    assert!(!compare_found(q, q.len(), &protein, 1, &whole).aligned);
    // A record whose letters the caller dropped (BLASTN's `x_query_drop`) has the sequence's
    // length, and no letters over any HSP.
    assert_eq!(
        compare_found(&[], q.len(), &protein, 0, &whole),
        FoundMatch {
            length: true,
            aligned: false,
            unstraddled: true,
        }
    );
    // An `X` where the sequence has another letter differs there only; where both have `X` it is
    // the sequence's (`compare_found_letters`; review 2 of X7-1, S1: `bp.x.f6`).
    let mut with_x = q.to_vec();
    with_x[10] = b'X';
    assert!(!compare_found(&with_x, with_x.len(), &protein, 0, &[5..20]).aligned);
    assert!(compare_found(&with_x, with_x.len(), &protein, 0, &[20..60]).aligned);
    assert!(compare_found_letters(&with_x, with_x.len(), Some(&with_x), &whole).aligned);
    assert_eq!(
        compare_found_letters(q, q.len(), None, &whole),
        FoundMatch::default()
    );
    let nucleotide =
        SeqDb::open(dir.join("of1/bnqid").to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let copy = std::fs::read(dir.join("of1/bnqid.fa")).unwrap();
    let first: Vec<u8> = copy
        .split(|&byte| byte == b'>')
        .nth(1)
        .unwrap()
        .split(|&byte| byte == b'\n')
        .skip(1)
        .flatten()
        .copied()
        .collect();
    assert_eq!(
        compare_found(&first, first.len(), &nucleotide, 0, &[0..first.len()]),
        both
    );
    assert_eq!(
        compare_found(
            &first[..first.len() - 1],
            first.len() - 1,
            &nucleotide,
            0,
            &[0..10]
        ),
        FoundMatch {
            length: false,
            aligned: true,
            unstraddled: true,
        }
    );
    // Length-only comparison (`found_length` + `compare_found_length`) matches `compare_found`'s
    // `length` and `unstraddled` without decoding sequence letters.
    assert_eq!(
        compare_found_length(q.len(), found_length(&protein, 0), &whole),
        FoundMatch {
            length: true,
            aligned: false,
            unstraddled: true,
        }
    );
    assert_eq!(
        compare_found_length(100, found_length(&protein, 0), &[50..101]),
        FoundMatch {
            length: false,
            aligned: false,
            unstraddled: false,
        }
    );
    assert_eq!(
        compare_found_length(first.len(), found_length(&nucleotide, 0), &[0..first.len()]),
        FoundMatch {
            length: true,
            aligned: false,
            unstraddled: true,
        }
    );
    assert_eq!(
        compare_found_length(q.len(), None, &whole),
        FoundMatch::default()
    );
}

#[test]
fn needs_found_letters_distinguishes_length_only_from_letter_reading_writers() {
    use crate::blastinput::app::Program;
    let spec = |text: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastp,
        )
        .unwrap()
    };
    let writers = |program, writers| FoundWriters {
        program,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let slen = spec("6 qseqid sseqid slen");
    let sframe = spec("6 qseqid sseqid sframe");
    let sseq = spec("6 qseqid sseqid sseq");
    assert!(
        !writers(Program::Blastp, vec![FoundWriter::Table(Some(&slen))]).needs_found_letters(1)
    );
    assert!(
        !writers(Program::Tblastx, vec![FoundWriter::Table(Some(&sframe))]).needs_found_letters(1)
    );
    assert!(!writers(
        Program::Blastn,
        vec![FoundWriter::Sam {
            target_letters: false,
            subject_reference: false,
        }]
    )
    .needs_found_letters(1));
    assert!(writers(
        Program::Blastn,
        vec![FoundWriter::Sam {
            target_letters: true,
            subject_reference: false,
        }]
    )
    .needs_found_letters(1));
    assert!(writers(Program::Blastp, vec![FoundWriter::Table(Some(&sseq))]).needs_found_letters(1));
    assert!(writers(Program::Blastp, vec![FoundWriter::Table(None)]).needs_found_letters(1));
    assert!(!writers(Program::Blastn, vec![FoundWriter::Table(None)]).needs_found_letters(1));
    assert!(!writers(Program::Blastx, vec![FoundWriter::Table(None)]).needs_found_letters(1));
    assert!(writers(Program::Tblastn, vec![FoundWriter::Table(None)]).needs_found_letters(1));
    assert!(writers(Program::Tblastx, vec![FoundWriter::Table(None)]).needs_found_letters(1));
    // A table that reads only `slen` needs the length alone, also in psiblast's and deltablast's
    // rounds that make a PSSM: the PSSM reads the found query's letters as NCBI's (line RG-XT
    // item X7-2d), so no comparison of the letters is made for it.
    for search_reads in [
        SearchReads::None,
        SearchReads::Psiblast,
        SearchReads::Deltablast,
    ] {
        let rounds = FoundWriters {
            search_reads,
            ..writers(Program::Blastp, vec![FoundWriter::Table(Some(&slen))])
        };
        assert!(!rounds.needs_found_letters(1), "{search_reads:?}");
    }
}

/// Line RG item X7-2b (decision XT-X7-2c): a sequence that a batch's scope finds by a generated
/// id, where the caller gives the batch's records (`GeneratedQueries::with_records`), is noted
/// with the found query's Bioseq: its local id as `sseqid`, `sacc` and `saccver`, the title's first
/// word as its one line (`sallseqid`, NCBI's `s_ReplaceLocalId`; probe `bp.qid.f6c`: `Query_1`,
/// `pq`), the record's length and its letters as the Bioseq holds them (upper case), one Bioseq
/// per found query shared by its pairs; a record without a title shows its local id there.
#[test]
fn a_generated_id_find_carries_the_found_querys_bioseq() {
    use crate::blastinput::query_batch::{index_of_generated_ids, GeneratedQueries};
    let make = || index_of_generated_ids(["Query_1", "Query_2"]);
    let titled = [("Query_1", &b"pq some protein"[..]), ("Query_2", &b""[..])];
    let records = |item: usize| {
        titled.get(item).map(|&(local_id, title)| QueryRecordRef {
            own: None,
            believed: None,
            local_id,
            title,
            length: 5,
            letters: b"mkLvA",
            source: None,
        })
    };
    let batch = GeneratedQueries::new(&make, None, 0..2).with_records(&records, true);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|query_1"),
        (0, 7),
        &batch
    ));
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_1"),
        (1, 8),
        &batch
    ));
    let found = seen.of(0, 7).expect("noted with its Bioseq");
    assert_eq!(
        found.tabular_ids(),
        &[
            b"Query_1".to_vec(),
            b"Query_1".to_vec(),
            b"Query_1".to_vec()
        ]
    );
    assert_eq!(found.gi(), 0);
    assert_eq!(found.all_ids()[0].id, b"pq");
    assert_eq!(found.length(), 5);
    assert_eq!(found.letters(), b"MKLVA");
    assert!(std::ptr::eq(found, seen.of(1, 8).unwrap()));
    assert!(seen.scope_finds([0], 7).every && seen.scope_finds([0], 7).generated);
    // A record without a title: no line of its own (the writer shows the local id).
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_2"),
        (0, 9),
        &batch
    ));
    assert!(seen.of(0, 9).unwrap().all_ids().is_empty());
    // `FoundBioseq::of_query` makes none of a record without its ids, which no Seq-align id finds
    // by them: a generated id's Bioseq is `of_generated`'s alone (X7-2b P4-2).
    assert!(FoundBioseq::of_query(records(0).unwrap(), true).is_none());
    // Without the records (another program's caller) the find is noted without a Bioseq.
    let bare = GeneratedQueries::new(&make, None, 0..2);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_1"),
        (0, 7),
        &bare
    ));
    assert!(seen.of(0, 7).is_none());
    // A later batch's query of outfmt 5 (Query_4 is past 2, the end of `GeneratedQueries`' `batch`)
    // is not held at the prefetch (`held_at_prefetch` is false), so `note_generated_find` notes
    // nothing (`found_record` gives no record for `Found::Later`); `check` keeps the comparison of
    // `FoundWriters::generated_effect`.
    let later = GeneratedQueries::new(&make, Some(3..5), 0..2).with_records(&records, true);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_4"),
        (0, 7),
        &later
    ));
    assert!(seen.is_empty());
    // Several queries alike (`Found::Several`) have no record here (`GeneratedQueries::found_record`):
    // noted without a Bioseq, `check` keeps the comparison of `FoundWriters::generated_effect`.
    let make_alike = || index_of_generated_ids(["Query_1", "query_1"]);
    let alike = GeneratedQueries::new(&make_alike, None, 0..2).with_records(&records, true);
    let mut seen = FoundShown::default();
    assert!(note_generated_find(
        &mut seen,
        &subject("lcl|Query_1"),
        (0, 7),
        &alike
    ));
    assert!(seen.of(0, 7).is_none());
}

// Decision KB-65-PERFMT (#2011 item 3): the walks of a call whose formats keep both scopes, each of
// one scope's formats (`FoundWriters::split`), note each scope's finds apart
// (`FoundShown::notes_to`): outfmt 5's walk into the run's notes, made at the first such walk from
// the call's notes as they stood, a batch format's walk into the call's. Outfmt 5 reads the run's
// (`FoundFrom::in_scope`), every other report the call's. A later walk that does not split notes
// into both where it keeps the run's scope, else into the call's, as do a `-subject` record's
// finds and a walk without writers.
#[test]
fn a_split_call_notes_each_scope_apart_and_outfmt_5_reads_the_runs() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::QueryScopeSpan;
    let record = |local_id: &'static str, letters: &'static [u8]| QueryRecordRef {
        own: None,
        believed: None,
        local_id,
        title: b"",
        length: 5,
        letters,
        source: None,
    };
    let call_of = |formats, split| FoundWriters {
        program: Program::Blastp,
        writers: formats,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split,
    };
    let of = |seen: &FoundShown, scope, query, ordinal| {
        seen.numbered_from(0)
            .in_scope(scope)
            .of(query, ordinal)
            .map(|found| found.letters().to_vec())
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let named = Named::Database(&oid);
    let both = call_of(vec![FoundWriter::Xml, FoundWriter::Table(None)], true);
    let (xml, table) = (
        both.view(|format| format == 0),
        both.view(|format| format == 1),
    );
    assert!(xml.split && table.split);
    let mut seen = FoundShown::default();
    // A find of a walk before the first split walk: both scopes take it.
    seen.note_generated((0, 2), Some(record("Query_1", b"mkLvA")), true);
    // Outfmt 5's walk: into the run's notes, made from the call's; the table's: into the call's.
    let to = seen.notes_to(named, Some(&xml));
    assert_eq!(to, NoteTo::RunNotes);
    seen.note_generated_to(to, (0, 3), Some(record("Query_2", b"wwwww")), true);
    let to = seen.notes_to(named, Some(&table));
    assert_eq!(to, NoteTo::Notes);
    seen.note_generated_to(to, (0, 3), Some(record("Query_3", b"acdef")), true);
    assert_eq!(
        of(&seen, QueryScopeSpan::Run, 0, 3),
        Some(b"WWWWW".to_vec())
    );
    assert_eq!(
        of(&seen, QueryScopeSpan::Batch, 0, 3),
        Some(b"ACDEF".to_vec())
    );
    let default_scope = seen
        .numbered_from(0)
        .of(0, 3)
        .map(|found| found.letters().to_vec());
    assert_eq!(default_scope, Some(b"ACDEF".to_vec()));
    for scope in [QueryScopeSpan::Run, QueryScopeSpan::Batch] {
        assert_eq!(of(&seen, scope, 0, 2), Some(b"MKLVA".to_vec()));
    }
    // A later batch's walk of both formats without the split (its union passes): into both.
    let later = call_of(vec![FoundWriter::Xml, FoundWriter::Table(None)], false);
    let to = seen.notes_to(named, Some(&later));
    assert_eq!(to, NoteTo::Both);
    seen.note_generated_to(to, (1, 4), Some(record("Query_4", b"kkkkk")), true);
    for scope in [QueryScopeSpan::Run, QueryScopeSpan::Batch] {
        assert_eq!(of(&seen, scope, 1, 4), Some(b"KKKKK".to_vec()));
    }
    // A walk of one batch's scope alone, a `-subject` record's find, a walk without writers: the
    // call's notes.
    let batch_alone = call_of(vec![FoundWriter::Table(None)], false);
    assert_eq!(seen.notes_to(named, Some(&batch_alone)), NoteTo::Notes);
    let record_id = id("lcl|kcd8");
    assert_eq!(
        seen.notes_to(Named::Record(&record_id, OfSeveral::Refused), Some(&xml)),
        NoteTo::Notes
    );
    assert_eq!(seen.notes_to(named, None), NoteTo::Notes);
    // A call whose batch's scope finds nothing: outfmt 5's view still reads the run's notes
    // (`FoundShown::numbered_from`).
    let mut seen = FoundShown::default();
    let to = seen.notes_to(named, Some(&xml));
    seen.note_generated_to(to, (0, 3), Some(record("Query_2", b"wwwww")), true);
    assert_eq!(
        of(&seen, QueryScopeSpan::Run, 0, 3),
        Some(b"WWWWW".to_vec())
    );
    assert_eq!(of(&seen, QueryScopeSpan::Batch, 0, 3), None);
}

/// `check`'s generated branch (line RG item X7-2b): where the reports write the found query's
/// Bioseq (`FoundWriters::writes_found`) the find passes (psiblast's and deltablast's next PSSM
/// reads the found query's letters as NCBI's, line RG-XT item X7-2d); where they do not
/// (`WrittenFinds::Refused`: `-phi_pattern`, a lower-case PSSM query of
/// `-in_pssm`, decision XT-115-6), or the find has no Bioseq, the comparison of
/// `FoundWriters::generated_effect` keeps LOSAT's refusal where a report differs.
#[test]
fn the_check_of_a_generated_find() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{index_of_generated_ids, BatchQueries, GeneratedQueries};
    let make = || index_of_generated_ids(["Query_1"]);
    let record = |item: usize| {
        (item == 0).then_some(QueryRecordRef {
            own: None,
            believed: None,
            local_id: "Query_1",
            title: b"pq",
            length: 5,
            letters: b"MKLVA",
            source: None,
        })
    };
    let with_records = BatchQueries::Generated(
        GeneratedQueries::new(&make, None, 0..1).with_records(&record, true),
    );
    let bare = BatchQueries::Generated(GeneratedQueries::new(&make, None, 0..1));
    let found = subject("lcl|Query_1");
    let ranges = || vec![0..5];
    let hsps = ReportedHsps {
        num_ident: 5,
        ranges: &ranges,
        minus: false,
    };
    let check_with = |queries: &BatchQueries<'_>, finds, aligned: bool| {
        let writers = FoundWriters {
            program: Program::Blastp,
            writers: vec![FoundWriter::Table(None)],
            search_reads: SearchReads::None,
            finds,
            alone: false,
            split: false,
        };
        let compare =
            move |_: &ParsedSubject, _: u32, _: &[std::ops::Range<usize>], _: bool| FoundMatch {
                length: aligned,
                aligned,
                unstraddled: true,
            };
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: false,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: true,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: &compare,
            other_batches: None,
        };
        let mut seen = FoundShown::default();
        check(
            &mut seen,
            &found,
            Named::Database(&|| crate::seqdb::OidMap::unrestricted().oid(7)),
            (0, 7),
            &hsps,
            queries,
            &run,
            "blastp",
        )
        .map_err(|_| ())
    };
    // Written: no refusal, also where the found query's letters differ (the reports write them,
    // and a next PSSM reads them as NCBI's).
    assert_eq!(check_with(&with_records, WrittenFinds::All, false), Ok(()));
    // Not written (`Refused`, or no Bioseq): the table's default fields read the letters that
    // differ, LOSAT refuses; where they are the sequence's, the table is NCBI's.
    for (queries, finds) in [
        (&with_records, WrittenFinds::Refused),
        (&bare, WrittenFinds::All),
    ] {
        assert_eq!(check_with(queries, finds, false), Err(()));
        assert_eq!(check_with(queries, finds, true), Ok(()));
    }
}

/// `sallgi` of a sequence of two lines (`0;0`) that a generated id finds as a query (`0`): the
/// find passes where the reports write the query's record, also with rows on the sequence's
/// letters (psiblast's `-phi_pattern` and `-in_pssm` with a lower-case letter: NCBI 2.17.0 writes
/// `0`); refused where they write the sequence's: the find has no Bioseq (TBLASTN's, BLASTX's), or
/// is a PSSM query whose titles LOSAT does not make, which the reports' own notes do not hold.
#[test]
fn the_check_of_a_generated_find_counts_the_gis_of_the_record_that_is_written() {
    use crate::blastinput::app::Program::{Blastp, Blastx, Tblastn};
    use crate::blastinput::query_batch::{index_of_generated_ids, BatchQueries, GeneratedQueries};
    let two_lines = db_record(&[
        ("lcl|Query_1", "first line", None),
        ("lcl|other", "second line", None),
    ]);
    let choice = crate::blastinput::app::parse_formatting_string("6 qseqid sallgi").unwrap();
    let sallgi = crate::report::tabular::TabularSpec::of_app(
        crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
        &choice,
        crate::report::archive::options::RequestKind::Psiblast,
    )
    .unwrap();
    let untitled = untitled_pssm_query();
    let make = || index_of_generated_ids(["Query_1"]);
    let query = QueryRecordRef {
        believed: None,
        own: None,
        local_id: "Query_1",
        title: b"pq",
        length: 5,
        letters: b"MKLVA",
        source: None,
    };
    let titled = |item: usize| (item == 0).then_some(query);
    let without_titles = |item: usize| titled(item).map(|query| query.with_source(Some(&untitled)));
    let queries = || BatchQueries::Generated(GeneratedQueries::new(&make, None, 0..1));
    let of_titled = queries().with_records(&titled, true);
    let of_untitled = queries().with_records(&without_titles, true);
    let bare = queries();
    let ranges = || vec![0..5];
    let hsps = ReportedHsps {
        num_ident: 5,
        ranges: &ranges,
        minus: false,
    };
    let same = |_: &ParsedSubject, _: u32, _: &[std::ops::Range<usize>], _: bool| FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    for (what, queries, finds, program, passes) in [
        ("phi", &of_titled, WrittenFinds::WithoutRows, Blastp, true),
        (
            "lower case",
            &of_titled,
            WrittenFinds::Refused,
            Blastp,
            true,
        ),
        (
            "untitled",
            &of_untitled,
            WrittenFinds::Refused,
            Blastp,
            false,
        ),
        ("tblastn", &bare, WrittenFinds::All, Tblastn, false),
        ("blastx", &bare, WrittenFinds::All, Blastx, false),
    ] {
        let writers = FoundWriters {
            program,
            writers: vec![FoundWriter::Table(Some(&sallgi))],
            search_reads: SearchReads::None,
            finds,
            alone: false,
            split: false,
        };
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: false,
            known: 0..usize::MAX,
            record: &titled,
            skipped: None,
            protein: true,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: &same,
            other_batches: None,
        };
        let checked = check(
            &mut FoundShown::default(),
            &two_lines,
            Named::Database(&|| crate::seqdb::OidMap::unrestricted().oid(7)),
            (0, 7),
            &hsps,
            queries,
            &run,
            "blastp",
        );
        assert_eq!(checked.is_ok(), passes, "{what}");
    }
}

/// A found PSSM query of `-in_pssm` whose whole Bioseq's titles LOSAT does not make
/// (`QuerySource::titles` `Err`), as the generated id finds it.
fn untitled_pssm_query() -> QuerySource {
    QuerySource {
        taxonomy: Default::default(),
        titles: Some(Err(
            crate::writedb::asn_source::LoneTitleEnd::Makeblastdb.reason()
        )),
    }
}

/// The reports that write the title of a found query's whole Bioseq, and those that do not
/// (`FoundWriters::reads_found_title`).
const TITLE_WRITERS: [FoundWriter<'static>; 5] = [
    FoundWriter::Pairwise,
    FoundWriter::Anchored,
    FoundWriter::Xml,
    FoundWriter::Structured,
    FoundWriter::TaxReport,
];
const UNTITLED_WRITERS: [FoundWriter<'static>; 2] = [FoundWriter::Table(None), FoundWriter::Annots];

/// A PSSM query whose whole Bioseq's titles LOSAT does not make, found by its generated id
/// (`note_generated_titled`): refused where a report writes that title, whose reports would
/// write the database sequence's own record in the query's place (also the organism report,
/// which differs in nothing else for a sequence without a taxid); noted with the record of its
/// title where no report writes it, the tables, Seq-annots and the archive.
#[test]
fn a_generated_find_of_an_untitled_pssm_query_is_refused_only_where_its_title_is_written() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{index_of_generated_ids, BatchQueries, GeneratedQueries};
    let source = untitled_pssm_query();
    let make = || index_of_generated_ids(["myprot"]);
    let record = |item: usize| {
        (item == 0).then_some(
            QueryRecordRef {
                own: None,
                believed: None,
                local_id: "myprot",
                title: b"pq",
                length: 5,
                letters: b"MKLVA",
                source: None,
            }
            .with_source(Some(&source)),
        )
    };
    let found = subject("lcl|myprot");
    let ranges = || vec![0..5];
    let hsps = ReportedHsps {
        num_ident: 5,
        ranges: &ranges,
        minus: false,
    };
    let check_with = |writer: FoundWriter<'static>| {
        let queries = BatchQueries::Generated(
            GeneratedQueries::new(&make, None, 0..1).with_records(&record, true),
        );
        let writers = FoundWriters {
            program: Program::Blastp,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        };
        let compare =
            |_: &ParsedSubject, _: u32, _: &[std::ops::Range<usize>], _: bool| FoundMatch {
                length: true,
                aligned: true,
                unstraddled: true,
            };
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: false,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: true,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: &compare,
            other_batches: None,
        };
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &found,
            Named::Database(&|| crate::seqdb::OidMap::unrestricted().oid(7)),
            (0, 7),
            &hsps,
            &queries,
            &run,
            "blastp",
        )
        .map_err(|refusal| refusal.to_string());
        (checked, seen.of(0, 7).map(FoundBioseq::length))
    };
    let words = "NCBI BLAST+ writes that query in its place with its title, a PSSM query whose \
                 title LOSAT's makeblastdb does not make either";
    for writer in TITLE_WRITERS {
        let (checked, noted) = check_with(writer);
        let refusal = checked.unwrap_err();
        assert!(refusal.contains(words), "{writer:?}: {refusal}");
        assert_eq!(noted, None, "{writer:?}");
    }
    for writer in UNTITLED_WRITERS {
        assert_eq!(check_with(writer), (Ok(()), Some(5)), "{writer:?}");
    }
}

/// The same PSSM query found by its own id (`-parse_deflines`, `QueryRecordRef::titles_read`):
/// noted with the record of its title where no report writes the title of its whole Bioseq;
/// refused where one does, and where the caller does not give the run's reports, with the reason
/// of the titles (`NotNoted::Untitled`).
#[test]
fn an_own_id_find_of_an_untitled_pssm_query_is_refused_only_where_its_title_is_written() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(b">gb|AAQ00001.1| one\nMKV\n", config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 1], 0).unwrap();
    let source = untitled_pssm_query();
    let ids = believed("gb|AAQ00001.1|");
    let record = |h: usize| {
        (h == 0).then_some(
            QueryRecordRef {
                own: None,
                believed: Some(&ids),
                local_id: "",
                title: b"one",
                length: 3,
                letters: &[],
                source: None,
            }
            .with_source(Some(&source)),
        )
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let subject = db_record(&[("gb|AAQ00001.1|", "subject", None)]);
    let check_with = |writer: Option<FoundWriter<'static>>| {
        let writers = writer.map(|writer| FoundWriters {
            program: Program::Blastp,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        });
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: true,
            writers: writers.as_ref(),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: None,
        };
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &subject,
            Named::Database(&|| crate::seqdb::Oid::of_unrestricted(5)),
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string());
        (checked, seen.of(0, 1).map(FoundBioseq::length))
    };
    // The refusal names the titles, in the words of the query's find by its generated id
    // (`untitled_effect`).
    let words = "has the Seq-id of a query read with -parse_deflines (or of the PSSM query of \
                 -in_pssm) in the query batch that reports it (in any with outfmt 5; NCBI BLAST+ \
                 writes that query in its place with its title, a PSSM query whose title LOSAT's \
                 makeblastdb does not make either (it refuses that Bioseq as an entry of its own, \
                 or ends there)); this is not supported by LOSAT's BLASTP";
    for writer in TITLE_WRITERS.map(Some).into_iter().chain([None]) {
        let (checked, noted) = check_with(writer);
        let refusal = checked.unwrap_err();
        assert!(refusal.contains(words), "{writer:?}: {refusal}");
        assert_eq!(noted, None, "{writer:?}");
    }
    for writer in UNTITLED_WRITERS {
        assert_eq!(check_with(Some(writer)), (Ok(()), Some(3)), "{writer:?}");
    }
}

/// A call of a title writer and a table, whose formats `per_format` walks alone with the call's
/// one `FoundShown`, finds the PSSM query whose whole Bioseq's titles LOSAT does not make: the
/// table takes the record of the query's title whichever of the two formats comes first, and the
/// title writer is refused alone, also after the table's walk made that record, by
/// the query's generated id and by its own id.
#[test]
fn the_table_beside_a_title_writer_takes_an_untitled_pssm_query() {
    use crate::api::local_blast::FormatRefusal;
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{
        index_of_generated_ids, BatchQueries, GeneratedQueries, QueryScopeSpan, QueryScopes,
    };
    let source = untitled_pssm_query();
    // By the generated id (`a_generated_find_of_an_untitled_pssm_query_is_refused_only_...`).
    let make = || index_of_generated_ids(["myprot"]);
    let generated_record = |item: usize| {
        (item == 0).then_some(
            QueryRecordRef {
                own: None,
                believed: None,
                local_id: "myprot",
                title: b"pq",
                length: 5,
                letters: b"MKLVA",
                source: None,
            }
            .with_source(Some(&source)),
        )
    };
    let generated_ranges = || vec![0..5];
    let generated_hsps = ReportedHsps {
        num_ident: 5,
        ranges: &generated_ranges,
        minus: false,
    };
    // By the own id (`an_own_id_find_of_an_untitled_pssm_query_is_refused_only_...`).
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(b">gb|AAQ00001.1| one\nMKV\n", config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 1], 0).unwrap();
    let ids = believed("gb|AAQ00001.1|");
    let own_record = |h: usize| {
        (h == 0).then_some(
            QueryRecordRef {
                own: None,
                believed: Some(&ids),
                local_id: "",
                title: b"one",
                length: 3,
                letters: &[],
                source: None,
            }
            .with_source(Some(&source)),
        )
    };
    let own_hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let compare = |_: &ParsedSubject, _: u32, _: &[std::ops::Range<usize>], _: bool| FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    let generated_subject = subject("lcl|myprot");
    let own_subject = db_record(&[("gb|AAQ00001.1|", "subject", None)]);
    for generated in [true, false] {
        let record = |item: usize| {
            if generated {
                generated_record(item)
            } else {
                own_record(item)
            }
        };
        let (found, hsps, length) = if generated {
            (&generated_subject, &generated_hsps, 5)
        } else {
            (&own_subject, &own_hsps, 3)
        };
        for formats in [
            [FoundWriter::Xml, FoundWriter::Table(None)],
            [FoundWriter::Table(None), FoundWriter::Xml],
        ] {
            let table = usize::from(matches!(formats[1], FoundWriter::Table(_)));
            let call = FoundWriters {
                program: Program::Blastp,
                writers: formats.to_vec(),
                search_reads: SearchReads::None,
                finds: WrittenFinds::All,
                alone: false,
                split: false,
            };
            let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
            let mut seen = FoundShown::default();
            let walked = per_format(&call, &mut refusals[..], |writers, _| {
                let run = SeenRun {
                    placements: NO_PLACEMENTS,
                    can_show: true,
                    known: 0..usize::MAX,
                    record: &record,
                    skipped: None,
                    protein: true,
                    writers: Some(writers),
                    shown: Default::default(),
                    taxdb: false,
                    loads_found: false,
                    load_texts: false,
                    found: &compare,
                    other_batches: None,
                };
                let queries = if generated {
                    BatchQueries::Generated(
                        GeneratedQueries::new(&make, None, 0..1)
                            .with_records(&generated_record, true),
                    )
                } else {
                    BatchQueries::Shown(&scopes)
                };
                check(
                    &mut seen,
                    found,
                    Named::Database(&|| crate::seqdb::Oid::of_unrestricted(5)),
                    (0, 1),
                    hsps,
                    &queries,
                    &run,
                    "BLASTP",
                )
            });
            let case = format!("generated {generated}, {formats:?}");
            assert!(walked.is_ok(), "{case}: {walked:?}");
            assert!(!refusals[table].refused(), "{case}");
            // The title writer's refusal names the titles by either kind of id.
            let refusal = refusals[1 - table]
                .refused_error()
                .map(|error| format!("{error:#}"))
                .unwrap_or_default();
            assert!(
                refusal.contains("a PSSM query whose title LOSAT's makeblastdb does not make"),
                "{case}: {refusal}"
            );
            assert_eq!(
                seen.of(0, 1).map(FoundBioseq::length),
                Some(length),
                "{case}"
            );
        }
    }
}

/// Line RG item X7-2b (decision XT-X7-2g): a sequence whose id the one query of the span holds
/// weakly (`gb|AAQ00001|` finds the query `gb|AAQ00001.1|`, `relation::weak_keys`) is noted with
/// that query's Bioseq, as one found by its own id; of several, the better weak handle's first
/// added (item b5-2 of line RG-KB).
#[test]
fn a_query_found_weakly_is_noted() {
    let reported = believed("gb|AAQ00001|").ids[0].clone();
    let weak = crate::seqid::relation::ReportedKeys::of(&reported, None);
    let note = |held: &[(BelievedIds, &'static [u8], usize)], seen: &mut FoundShown| {
        seen.note(
            0,
            1,
            (&weak, &reported),
            0..usize::MAX,
            0..usize::MAX,
            records(held),
            true,
        )
    };
    let one = [(believed("gb|AAQ00001.1|"), &b"one"[..], 10)];
    let mut seen = FoundShown::default();
    assert_eq!(note(&one, &mut seen), Ok(()));
    assert_eq!(seen.of(0, 1).unwrap().length(), 10);
    // Two versions of the accession (`Found::Several`; item b5-2 of line RG-KB): the scope finds
    // the later version's record (`QueryIndex::first_added`, the better weak handle).
    let two = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb|AAQ00001.2|"), &b"two"[..], 12),
    ];
    let mut seen = FoundShown::default();
    assert_eq!(note(&two, &mut seen), Ok(()));
    assert_eq!(seen.of(0, 1).unwrap().length(), 12);
    // By the name: NCBI takes the query `sp||NAMEW` for `sp|P00041.1|NAMEW` (the release of both),
    // not `gb||NAMEA_HUMAN` for `sp|P0C000|NAMEA_HUMAN`, which the weak keys also find (superset
    // only: LOSAT keeps its refusal, decision XT-X7-2b-2).
    let by_name = |reported: &str, query: &str| {
        let alignment = id(reported);
        let weak = crate::seqid::relation::ReportedKeys::of(&alignment, None);
        let held = [(believed(query), &b"q"[..], 10)];
        let mut seen = FoundShown::default();
        let noted = seen.note(
            0,
            1,
            (&weak, &alignment),
            0..usize::MAX,
            0..usize::MAX,
            records(&held),
            true,
        );
        (noted, seen.of(0, 1).is_some())
    };
    assert_eq!(by_name("sp|P00041.1|NAMEW", "sp||NAMEW"), (Ok(()), true));
    assert_eq!(
        by_name("sp|P0C000|NAMEA_HUMAN", "gb||NAMEA_HUMAN"),
        (Err(NotNoted::NoHolder), false)
    );
    // Its own id is noted whatever the release.
    assert_eq!(
        by_name("sp|P0C000|NAMEA_HUMAN", "sp|P0C000|NAMEA_HUMAN"),
        (Ok(()), true)
    );
    // A name-only text id found by its own key (the name, no type, no release) goes through the
    // same rule (review 1 A2 of line XT item X7-2b, B2; decision XT-115-5): NCBI's scope gives the
    // database sequence `sp||NAMEY` for `gb||NAMEY` or `tr||NAMEY`, so they are not noted
    // (where the refusal's lookup finds the pair, LOSAT keeps its refusal; since line RG-X item
    // X7-1w it finds none, and row `db.x72.bp.name_only.f6.reject` writes NCBI's bytes).
    assert_eq!(
        by_name("sp||NAMEY", "gb||NAMEY"),
        (Err(NotNoted::NoHolder), false)
    );
    assert_eq!(
        by_name("sp||NAMEY", "tr||NAMEY"),
        (Err(NotNoted::NoHolder), false)
    );
    assert_eq!(by_name("sp||NAMEY", "sp||NAMEY"), (Ok(()), true));
    assert_eq!(by_name("gb||NAMEY", "gb||NAMEY"), (Ok(()), true));
    // A release blocks it, not the Seq-id type (review 2 N1, N3; decision XT-X7-2b-21): `tr||NAMEY`
    // (release `unreviewed`) takes neither `sp||NAMEY` nor `gb||NAMEY`; `gb||NAMEY`, which has no
    // release, takes `emb||NAMEY` and `sp||NAMEY` (NCBI 2.17.0 writes the query: rows
    // db.x72.bp.name_only.emb.f6 and db.x72.bp.name_only.sp.f6).
    assert_eq!(
        by_name("tr||NAMEY", "sp||NAMEY"),
        (Err(NotNoted::NoHolder), false)
    );
    assert_eq!(
        by_name("tr||NAMEY", "gb||NAMEY"),
        (Err(NotNoted::NoHolder), false)
    );
    assert_eq!(by_name("tr||NAMEY", "tr||NAMEY"), (Ok(()), true));
    assert_eq!(by_name("gb||NAMEY", "emb||NAMEY"), (Ok(()), true));
    assert_eq!(by_name("gb||NAMEY", "sp||NAMEY"), (Ok(()), true));
}

/// The writers of line RG items X7-2b and X7-2c: BLASTP's, BLASTN's and TBLASTX's tables,
/// organism report, Seq-annots, BLAST XML, XML2 and JSON, and BLASTN's SAM, write a found query's
/// Bioseq; a pairwise or query-anchored report, or another program, does not yet.
#[test]
fn the_writers_of_a_found_bioseq() {
    use crate::blastinput::app::Program;
    let writers = |program, writers| FoundWriters {
        program,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    assert!(writers(
        Program::Blastp,
        vec![
            FoundWriter::Table(None),
            FoundWriter::TaxReport,
            FoundWriter::Annots
        ]
    )
    .writes_found());
    // Outfmt 5 and 13 to 16 write the query's names, length and rows (`bp.qid.f5`, `.f15`).
    assert!(writers(
        Program::Blastp,
        vec![FoundWriter::Table(None), FoundWriter::Structured]
    )
    .writes_found());
    assert!(!writers(
        Program::Blastp,
        vec![FoundWriter::Structured, FoundWriter::Pairwise]
    )
    .writes_found());
    assert!(!writers(Program::Blastp, vec![FoundWriter::Pairwise]).writes_found());
    assert!(writers(
        Program::Blastn,
        vec![
            FoundWriter::Table(None),
            FoundWriter::Sam {
                target_letters: true,
                subject_reference: false,
            },
            FoundWriter::Annots
        ]
    )
    .writes_found());
    assert!(!writers(
        Program::Blastn,
        vec![
            FoundWriter::Sam {
                target_letters: false,
                subject_reference: false,
            },
            FoundWriter::Anchored
        ]
    )
    .writes_found());
    assert!(writers(Program::Tblastx, vec![FoundWriter::Table(None)]).writes_found());
    let spec = |text: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Tblastx,
        )
        .unwrap()
    };
    let (sseq, qseq) = (spec("6 sseq pident"), spec("6 qseq sseq"));
    assert!(writers(Program::Tblastx, vec![FoundWriter::Table(Some(&sseq))]).writes_found());
    // TBLASTX's `qseq` too: the rows that throw are refused apart (`first_rows_throw`).
    assert!(writers(Program::Tblastx, vec![FoundWriter::Table(Some(&qseq))]).writes_found());
    assert!(writers(Program::Blastn, vec![FoundWriter::Table(Some(&qseq))]).writes_found());
    assert!(!writers(Program::Tblastn, vec![FoundWriter::Table(None)]).writes_found());
}

/// The program's rule of which finds its reports write (`WrittenFinds`, review 1 of X7-2b, A-B1
/// and A-S1) is read by both predicates: `shows_shown` (own and weak ids under
/// `-parse_deflines`) and `writes_found` (generated ids). psiblast's `-phi_pattern` writes
/// non-letter-reading tables and the organism report only (`WithoutRows`, item PS8b; decision
/// XT-X7-2b-12), an `-in_pssm` with lower-case letters writes none (`Refused`), and RPSBLAST and
/// psiblast's `-in_pssm` a generated one only.
#[test]
fn the_program_rule_of_written_finds_holds_for_own_and_generated_ids() {
    use crate::blastinput::app::Program;
    let writers = |finds, writers| FoundWriters {
        program: Program::Blastp,
        writers,
        search_reads: SearchReads::None,
        finds,
        alone: false,
        split: false,
    };
    let tables = || vec![FoundWriter::Table(None), FoundWriter::Annots];
    let meta_choice =
        crate::blastinput::app::parse_formatting_string("6 qseqid sseqid slen stitle").unwrap();
    let meta = crate::report::tabular::TabularSpec::of_app(
        crate::blastinput::app::ReportFormat::from_number(meta_choice.number).unwrap(),
        &meta_choice,
        crate::report::archive::options::RequestKind::Psiblast,
    )
    .unwrap();
    // Every find.
    assert!(writers(WrittenFinds::All, tables()).writes_found());
    assert!(writers(WrittenFinds::All, tables()).shows_shown());
    // Generated ids only: a generated find is written, an own or weak one refused.
    assert!(writers(WrittenFinds::GeneratedOnly, tables()).writes_found());
    assert!(!writers(WrittenFinds::GeneratedOnly, tables()).shows_shown());
    // Non-letter-reading reports only (`-phi_pattern`, item PS8b): own finds pass for tables
    // without letters, organism report and annots; default/letter tables and generated finds keep
    // LOSAT's refusal.
    assert!(!writers(WrittenFinds::WithoutRows, tables()).writes_found());
    assert!(!writers(WrittenFinds::WithoutRows, tables()).shows_shown());
    assert!(writers(
        WrittenFinds::WithoutRows,
        vec![FoundWriter::Table(Some(&meta)), FoundWriter::TaxReport]
    )
    .shows_shown());
    assert!(!writers(WrittenFinds::WithoutRows, vec![FoundWriter::Pairwise]).shows_shown());
    // No find: the generated find takes the comparison of `generated_effect`, the own one is
    // refused, also where the tables would read only ids (`tabular_shows`).
    assert!(!writers(WrittenFinds::Refused, tables()).writes_found());
    assert!(!writers(WrittenFinds::Refused, tables()).shows_shown());
    assert!(!writers(WrittenFinds::Refused, vec![FoundWriter::Annots]).shows_shown());
    assert!(writers(WrittenFinds::All, vec![FoundWriter::Annots]).shows_shown());
    // Under WithoutRows/Refused, a generated find whose found letters differ from the sequence's
    // over an HSP keeps LOSAT's refusal in the default table (whose counts would be the pattern's
    // occurrence lists', the sequence's), and is written where they are the same (`check`).
    let found = subject("lcl|Query_1");
    let differs = FoundMatch::default;
    let same = || FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    let phi = writers(WrittenFinds::WithoutRows, tables());
    assert_eq!(
        phi.generated_effect(&found, 1, (false, true, false), &differs),
        Some(TABLE_EFFECT)
    );
    assert_eq!(
        phi.generated_effect(&found, 1, (false, true, false), &same),
        None
    );
}

/// The records of the FASTA text `fasta`, read as BLASTP's queries with `-parse_deflines`.
fn parsed_queries(fasta: &[u8]) -> Vec<crate::blastinput::fasta_reader::FastaRecord> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    read_all(&mut source, &mut |_| Ok(())).unwrap()
}

// Review 1 of line RG item X7-2a-2, N1: `SeenRun::loads_found` is false where the run's walks load
// nothing of a sequence that the scope finds as a query (BLASTP, BLASTN, TBLASTX: step 0), so
// `check` notes such a sequence whose load would post the warning of a UTF8String header, and one
// found by a generated id whose load would write the taxonomy database's texts; where the run loads
// it (`true`: psiblast's PSSM reads, BLASTX, TBLASTN) each keeps its refusal.
#[test]
fn a_run_that_loads_no_found_sequence_notes_what_its_load_would_refuse() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{
        index_of_generated_ids, BatchQueries, GeneratedQueries, QueryScopeSpan, QueryScopes,
    };
    let input = parsed_queries(b">gb|AAQ00001.1| one\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 1], 0).unwrap();
    let queries = [(believed("gb|AAQ00001.1|"), &b"one"[..], 3)];
    let record = records(&queries);
    let writers = FoundWriters {
        program: Program::Blastp,
        writers: vec![FoundWriter::Annots],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let run = |loads_found| SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers: Some(&writers),
        shown: Default::default(),
        taxdb: true,
        loads_found,
        load_texts: true,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    // The query's own id; NCBI's load would read the header of sequence 3 with its warning.
    let utf8 = db_record(&[("gb|AAQ00001.1|", "subject", None)])
        .scope_utf8(Some(crate::seqdb::VolumeRecord::of_one_volume(3)));
    let make = || index_of_generated_ids(["Query_1"]);
    let taxid = db_record(&[("lcl|Query_1", "subject", Some(9606))]);
    for loads_found in [true, false] {
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &utf8,
            Named::Database(&oid),
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run(loads_found),
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string());
        match loads_found {
            true => assert!(checked.unwrap_err().contains("has the Seq-id of")),
            false => assert_eq!(checked, Ok(())),
        }
        assert_eq!(seen.finds_in(0..1, 1), !loads_found);
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &taxid,
            Named::Database(&oid),
            (0, 1),
            &hsps,
            &BatchQueries::Generated(GeneratedQueries::new(&make, None, 0..1)),
            &run(loads_found),
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string());
        match loads_found {
            true => assert!(checked.unwrap_err().contains(LOAD_EFFECT)),
            false => assert_eq!(checked, Ok(())),
        }
        // A generated find is noted before what its reports do is asked.
        assert!(seen.finds_in(0..1, 1));
    }
}

// Line RG-KB probe pr70thr (2026-12-23), decision KB-78-70THR: BLASTX's and TBLASTN's walks load
// a found sequence (`SeenRun::loads_found`), and their pairwise report and query-anchored formats,
// which read that load (`FoundWriters::reads_found_loads`), threw where the lookup of its id
// throws (`gnl|PIG|x001`, rc 255) where NCBI BLAST+ 2.17.0 loads nothing of it (rc 0): `check`
// keeps LOSAT's refusal there (rc 1, rows `db.x73.{bx,tbn}.thr.f<0-4>.reject`). The Seq-annots
// still note the find, as does a run that loads nothing (BLASTP, BLASTN) or loads it only for
// psiblast's and deltablast's next PSSM, which no report reads, and a found sequence
// whose lookup does not throw is noted in the pairwise report (line RG item X7-3 PR-D). A
// generated-id find keeps the pairwise report's refusal anyway (`PAIRWISE_EFFECT`).
#[test]
fn a_found_sequence_whose_load_throws_keeps_the_refusal_where_a_report_reads_its_load() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{
        index_of_generated_ids, BatchQueries, GeneratedQueries, QueryScopeSpan, QueryScopes,
    };
    let input = parsed_queries(b">gnl|PIG|x001 other query\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTX");
    scopes.add_batch(&input, &[false; 1], 0).unwrap();
    let queries = [(believed("gnl|PIG|x001"), &b"other query"[..], 3)];
    let record = records(&queries);
    let writers = |writer| FoundWriters {
        program: Program::Blastx,
        writers: vec![writer],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    let throws = |ids| {
        db_record(&[(ids, "throwing record", None)]).found_instead(Some(
            crate::report::db_subject::FoundInstead::ThrowsOnId(
                crate::ncbi_exception::NcbiException::new(
                    crate::seqdb::isam::OBJECT_ID_GET_ID,
                    "Invalid choice selection",
                ),
            ),
        ))
    };
    let thrown = throws("gnl|PIG|x001");
    assert!(thrown.lookup_throws().is_some());
    let plain = db_record(&[("gnl|PIG|x001", "record", None)]);
    assert!(plain.lookup_throws().is_none());
    let cases = [
        (FoundWriter::Pairwise, &thrown, true, false),
        (FoundWriter::Anchored, &thrown, true, false),
        (FoundWriter::Annots, &thrown, true, true),
        (FoundWriter::Pairwise, &thrown, false, true),
        (FoundWriter::Pairwise, &plain, true, true),
    ];
    for (writer, subject, loads_found, noted) in cases {
        let writers = writers(writer);
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: false,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: None,
        };
        assert!(run.shows(), "{writer:?}");
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            subject,
            Named::Database(&oid),
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTX",
        )
        .map_err(|refusal| refusal.to_string());
        let case = format!("{writer:?} loads_found={loads_found} noted={noted}");
        match noted {
            true => assert_eq!(checked, Ok(()), "{case}"),
            false => assert!(
                checked
                    .as_ref()
                    .unwrap_err()
                    .contains("has the Seq-id of a query read with -parse_deflines"),
                "{case}: {checked:?}"
            ),
        }
        assert_eq!(seen.finds_in(0..1, 1), noted, "{case}");
    }
    // psiblast's and deltablast's reports read no load of a found sequence (BLASTP's walk leaves
    // the sequence out, and their next or saved PSSM takes the found query's letters): their
    // pairwise report and query-anchored formats note a find whose lookup throws, as NCBI writes
    // them, whatever the run loads (rows `db.fqb.q.it2.0` and `db.fqb.dl.qa.it2.0` of #2022,
    // which the guard refused in the merge of dev into #2070).
    for search_reads in [SearchReads::Psiblast, SearchReads::Deltablast] {
        for writer in [FoundWriter::Pairwise, FoundWriter::Anchored] {
            let writers = FoundWriters {
                program: Program::Blastp,
                writers: vec![writer],
                search_reads,
                finds: WrittenFinds::All,
                alone: false,
                split: false,
            };
            assert!(!writers.reads_found_loads(), "{search_reads:?} {writer:?}");
            let run = SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &record,
                skipped: None,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: true,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            };
            assert!(
                run.shows() && run.loads_found,
                "{search_reads:?} {writer:?}"
            );
            let mut seen = FoundShown::default();
            let checked = check(
                &mut seen,
                &thrown,
                Named::Database(&oid),
                (0, 1),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "PSIBLAST",
            )
            .map_err(|refusal| refusal.to_string());
            assert_eq!(checked, Ok(()), "{search_reads:?} {writer:?}");
            assert!(seen.finds_in(0..1, 1), "{search_reads:?} {writer:?}");
        }
    }
    // A generated-id find whose load throws: the pairwise report refuses it as before.
    let make = || index_of_generated_ids(["Query_1"]);
    let writers = writers(FoundWriter::Pairwise);
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: false,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: false,
        writers: Some(&writers),
        shown: Default::default(),
        taxdb: false,
        loads_found: true,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let checked = check(
        &mut FoundShown::default(),
        &throws("lcl|Query_1"),
        Named::Database(&oid),
        (0, 1),
        &hsps,
        &BatchQueries::Generated(GeneratedQueries::new(&make, None, 0..1)),
        &run,
        "BLASTX",
    )
    .map_err(|refusal| refusal.to_string());
    assert!(checked.unwrap_err().contains(PAIRWISE_EFFECT));
}

// Review 1 of line RG item X7-2a-2, N5 and its open probe (rows `db.ldo.bn.found.later.*`): the
// first batch (BATCH_SIZE=1) reports a sequence whose Seq-align id a later batch's
// `-parse_deflines` query holds. The batch's scope leaves the later query out of the first
// batch's span (`note`: no holder), so the first batch's prefetch looks the sequence up and loads
// it, as NCBI does; the later batch notes it. With outfmt 5 the scope is the run's and finds the
// later query, which NCBI's scope does not hold yet at the first batch's prefetch (NCBI loads the
// sequence there, its kept scope then also takes the later query, and it fails: row
// `db.pd.q1c.bp.clash.before.b1.5`, CSeqVector_CI, exit 3). Outfmt 5 writes a found query
// (`FoundWriter::Structured`, line RG item X7-2c), but the first batch's caller gives the records
// up to its batch's last (decision XT-X7-2c-6): the later query is no holder, `check` refuses the
// find before any note, so that prefetch hides nothing either.
#[test]
fn a_later_batchs_parsed_query_is_not_noted_for_the_first_batch() {
    use crate::algorithm::common::database::PrefetchQueries;
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let input = parsed_queries(b">ref|XM_999999.1| other\nMKV\n>gb|AAQ00001.1| holder\nMKV\n");
    let queries = [
        (believed("ref|XM_999999.1|"), &b"other"[..], 3),
        (believed("gb|AAQ00001.1|"), &b"holder"[..], 3),
    ];
    let record = records(&queries);
    let reported = believed("gb|AAQ00001.1|").ids.into_iter().next().unwrap();
    let key = crate::seqid::relation::ReportedKeys::of(&reported, None);
    let none = crate::seqid::relation::QueryIndex::default;
    let mut seen = FoundShown::default();
    assert_eq!(
        seen.note(0, 1, (&key, &reported), 0..1, 0..usize::MAX, &record, true),
        Err(NotNoted::NoHolder)
    );
    assert!(!seen.finds_in(0..1, 1));
    assert!(!PrefetchQueries::new(0, Some(0), &none)
        .finding(seen.numbered_from(0), 0..1)
        .finds(1));
    assert_eq!(
        seen.note(1, 1, (&key, &reported), 1..2, 0..usize::MAX, &record, true),
        Ok(())
    );
    assert!(!seen.finds_in(0..1, 1) && seen.finds_in(1..2, 1));
    // Outfmt 5.
    let xml = FoundWriters {
        program: Program::Blastp,
        writers: vec![FoundWriter::Structured],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    assert!(xml.shows_shown());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_whole_run_of(&input);
    scopes.add_batch(&input[..1], &[false; 1], 0).unwrap();
    assert_eq!(scopes.span_of(0), 0..usize::MAX);
    let first_batch = |h: usize| record(h).filter(|_| h < 1);
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &first_batch,
        skipped: None,
        protein: true,
        writers: Some(&xml),
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let mut seen = FoundShown::default();
    let refusal = check(
        &mut seen,
        &db_record(&[("gb|AAQ00001.1|", "subject", None)]),
        Named::Database(&|| crate::seqdb::Oid::of_unrestricted(5)),
        (0, 1),
        &hsps,
        &BatchQueries::Shown(&scopes),
        &run,
        "BLASTP",
    )
    .unwrap_err()
    .to_string();
    assert!(refusal.contains("has the Seq-id of"), "{refusal}");
    assert!(seen.is_empty());
    assert!(!PrefetchQueries::new(0, Some(0), &none)
        .finding(seen.numbered_from(0), 0..1)
        .finds(1));
}

// The first batch of outfmt 5 above, for a database sequence whose load by its Seq-align id throws
// (`ParsedSubject::lookup_throws`): `pdbdual`'s dual record (`pdb|1AB1|A`), whose id the later
// batch's query `pdb|1AB1|A` holds (line PS item PS-FQB-O3, psiblast `q_n0_pdb1ab1.faa` with
// `-parse_deflines`, NCBI BLAST+ 2.17.0: with the prefetch off, outfmt 5 writes the first query's
// `Hit` of the sequence as its catch and the later query's report as its own). The take of decision
// XT-X7-2c-6 needs a load that succeeds: nothing enters NCBI's kept scope, so `check` lets the find
// through and notes nothing. The same id of a sequence whose load does not throw stays refused in
// outfmt 5, whose scope is the run's (`FoundWriter::Xml`): the first batch's caller gives no record
// of the later batch, so the find is no note (`FoundShown::note_found`: no holder) and the batch's
// refusal stands (`common::database::refuse_id_of_a_query`). XML2 and JSON
// (`FoundWriter::Structured`) keep one batch's scope, which holds no later batch's query
// (`QueryScopes::batch_of_seq_align_find`): `check` lets either sequence through before any note,
// and the later batch's call checks its own find. A deltablast domain section's `Hit` whose load by
// `-db` throws, though its own record does not (`OtherBatches::load_throws`), passes in outfmt 5
// too (NCBI BLAST+ 2.17.0, `q_dn_pdb1ab1.faa` against `pdbdual` with `pdbdualdomn` and
// `BATCH_SIZE=1`: the first query's domain `Hit` is `Unknown`, `Hit_len` 0).
#[test]
fn a_later_batchs_query_is_no_find_of_a_sequence_whose_load_throws() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{BatchOfFind, BatchQueries, QueryScopeSpan, QueryScopes};
    let input = parsed_queries(b">lcl|qn0 first\nMKV\n>pdb|1AB1|A query title\nMKV\n");
    let queries = [
        (believed("lcl|qn0"), &b"first"[..], 3),
        (believed("pdb|1AB1|A"), &b"query title"[..], 3),
    ];
    let record = records(&queries);
    // A database search keeps each batch's start in the run's scope (`blastp_query_scopes`'
    // `with_batch_starts`), which tells the later batch of the find (`batch_of_find`).
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
        .with_whole_run_of(&input)
        .with_batch_starts(true);
    scopes.add_batch(&input[..1], &[false; 1], 0).unwrap();
    let first_batch = |h: usize| record(h).filter(|_| h < 1);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let dual_db = open_protein_db("pdbchain/pdbdual");
    let dual = pdbdual_dual(&dual_db);
    assert_eq!(dual.alignment_fasta(), b"pdb|1AB1|A");
    assert!(dual.lookup_throws().is_some());
    let loaded = db_record(&[("pdb|1AB1|A", "other", None)]);
    assert!(loaded.lookup_throws().is_none());
    let letters = |_: u32| Some(b"MKV".to_vec());
    for (writer, section_throws) in [
        (FoundWriter::Xml, false),
        (FoundWriter::Xml, true),
        (FoundWriter::Structured, false),
    ] {
        let writers = FoundWriters {
            program: Program::Blastp,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        };
        let outfmt5 = matches!(writer, FoundWriter::Xml);
        assert_eq!(writers.keeps_run_scope(), outfmt5);
        let load_throws = |_: &ParsedSubject, _: u32| section_throws;
        let other_batches = OtherBatches {
            record: &record,
            letters: &letters,
            load_throws: &load_throws,
            domain: &no_domain,
            reloads: &|_, _| true,
        };
        let run = SeenRun {
            can_show: true,
            known: 0..usize::MAX,
            record: &first_batch,
            skipped: None,
            placements: NO_PLACEMENTS,
            protein: true,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: Some(other_batches),
        };
        for (subject, throws) in [(&dual, true), (&loaded, false)] {
            // The run's scope finds the later batch's query by the Seq-align id.
            let found = scopes.of_query(0).found(subject.reported_keys());
            assert!(
                matches!(
                    found,
                    Some(crate::seqid::relation::Found::Query { weak: false, .. })
                ),
                "{found:?}"
            );
            assert_eq!(scopes.batch_of_find(0, found.unwrap()), BatchOfFind::Later);
            let mut seen = FoundShown::default();
            let checked = check(
                &mut seen,
                subject,
                Named::Database(&|| crate::seqdb::Oid::of_unrestricted(1)),
                (0, 1),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "PSIBLAST",
            )
            .map_err(|refusal| refusal.to_string());
            if outfmt5 && !throws && !section_throws {
                let refusal = checked.unwrap_err();
                assert!(refusal.contains("has the Seq-id of"), "{refusal}");
            } else {
                assert_eq!(
                    checked,
                    Ok(()),
                    "{writer:?} throws: {throws} {section_throws}"
                );
            }
            assert!(seen.is_empty(), "{writer:?} throws: {throws}");
        }
    }
}

// Decision XT-X7-2c-2 (a): outfmt 5's scope holds the run's queries read so far (BLASTP's
// `all_searched_queries`, tblastx's and blastn's whole-run span `0..`), each batch's caller giving
// the records up to its batch's last. The span's holders are read on as a later batch gives more:
// the first batch does not find a later batch's query (NCBI's scope does not hold it yet), the
// second finds the first batch's query and its own, though the first batch made the span's
// holders.
#[test]
fn a_later_batch_finds_an_earlier_batchs_query_in_the_runs_span() {
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"first"[..], 179),
        (believed("gb|AAQ00002.1|"), &b"second"[..], 270),
    ];
    let upto = |end: usize| {
        let all = records(&queries);
        move |h: usize| all(h).filter(|_| h < end)
    };
    let one = (keys("gb|AAQ00001.1|"), id("gb|AAQ00001.1|"));
    let two = (keys("gb|AAQ00002.1|"), id("gb|AAQ00002.1|"));
    let mut seen = FoundShown::default();
    // Batch 1 (query 0) reports the second query's sequence: no holder yet.
    assert_eq!(
        seen.note(
            0,
            5,
            (&two.0, &two.1),
            0..usize::MAX,
            0..usize::MAX,
            upto(1),
            true
        ),
        Err(NotNoted::NoHolder)
    );
    // Batch 2 (query 1) reports the first batch's query and its own.
    seen.note(
        1,
        7,
        (&one.0, &one.1),
        0..usize::MAX,
        0..usize::MAX,
        upto(2),
        true,
    )
    .unwrap();
    seen.note(
        1,
        5,
        (&two.0, &two.1),
        0..usize::MAX,
        0..usize::MAX,
        upto(2),
        true,
    )
    .unwrap();
    assert_eq!(seen.of(1, 7).map(FoundBioseq::length), Some(179));
    assert_eq!(seen.of(1, 5).map(FoundBioseq::length), Some(270));
    assert!(seen.of(0, 5).is_none());
}

// Review RV2H-1 B2-1 of line RG item X7-2h: beside outfmt 5, whose scope holds the run's queries,
// a description line asks the span of one batch (`QueryScopes::batch_span_of`). The run's holders
// that a Seq-align id's find read past the first batch (psiblast's caller gives every query of the
// run) are not those of that batch, though both spans start at the run's first query.
#[test]
fn a_description_line_finds_no_query_past_its_batchs_span() {
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"first"[..], 179),
        (believed("lcl|qd1"), &b"second"[..], 120),
    ];
    let run = || 0..usize::MAX;
    let mut seen = FoundShown::default();
    let one = (keys("gb|AAQ00001.1|"), id("gb|AAQ00001.1|"));
    seen.note(
        0,
        5,
        (&one.0, &one.1),
        run(),
        run(),
        records(&queries),
        true,
    )
    .unwrap();
    let disp = subject("gi|779|lcl|qd1");
    for (query, span, noted) in [
        (0, 0..1, Err(NotNoted::NoHolder)),
        (1, 1..usize::MAX, Ok(())),
    ] {
        assert_eq!(
            seen.note_described(
                (query, 4),
                (disp.display_other_id(), disp.reported_keys()),
                (span, run()),
                (records(&queries), None),
                true,
                (DisplayLookup::Lines, NoteTo::Notes),
            ),
            noted,
            "{query}"
        );
    }
}

/// The writers `writers` of a BLASTP call that writes every find (`FoundWriters`).
fn blastp_writers(writers: Vec<FoundWriter<'static>>) -> FoundWriters<'static> {
    FoundWriters {
        program: crate::blastinput::app::Program::Blastp,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    }
}

// Line RG item X7-2h (lead answers L15 and L17): the scope that NCBI's formatter of each report
// keeps, as that format's command line alone, is the run's in BLAST XML (outfmt 5) and with
// `-subject`, else one batch's (outfmt 13 to 16 too); a call keeps a batch's scope where one of
// its reports does, and the run's where one of its reports does (review RV2H-1 F1: the later
// batches' generated ids of a database search, `FoundWriters::keeps_run_scope`).
#[test]
fn outfmt_5_keeps_the_runs_scope_and_every_other_format_one_batchs() {
    use crate::blastinput::query_batch::QueryScopeSpan;
    let xml = blastp_writers(vec![FoundWriter::Xml]);
    assert_eq!(xml.span_of(0, false), QueryScopeSpan::Run);
    assert_eq!(xml.span_of(0, true), QueryScopeSpan::Run);
    assert!(!xml.keeps_batch_scope());
    assert!(xml.keeps_run_scope());
    assert!(!blastp_writers(vec![FoundWriter::Xml, FoundWriter::Xml]).keeps_batch_scope());
    assert!(blastp_writers(vec![FoundWriter::Xml, FoundWriter::Xml]).keeps_run_scope());
    assert!(!blastp_writers(Vec::new()).keeps_run_scope());
    for other in [
        FoundWriter::Pairwise,
        FoundWriter::Anchored,
        FoundWriter::Structured,
        FoundWriter::Table(None),
        FoundWriter::TaxReport,
        FoundWriter::Sam {
            target_letters: true,
            subject_reference: false,
        },
        FoundWriter::Annots,
        FoundWriter::SubjectArchive,
    ] {
        let alone = blastp_writers(vec![other]);
        assert_eq!(alone.span_of(0, false), QueryScopeSpan::Batch, "{other:?}");
        assert_eq!(alone.span_of(0, true), QueryScopeSpan::Run, "{other:?}");
        assert!(alone.keeps_batch_scope(), "{other:?}");
        assert!(!alone.keeps_run_scope(), "{other:?}");
        assert!(
            !blastp_writers(vec![other, other]).keeps_run_scope(),
            "{other:?}"
        );
        for (xml_at, both) in [
            (0, blastp_writers(vec![FoundWriter::Xml, other])),
            (1, blastp_writers(vec![other, FoundWriter::Xml])),
        ] {
            assert_eq!(
                both.span_of(xml_at, false),
                QueryScopeSpan::Run,
                "{other:?}"
            );
            assert_eq!(
                both.span_of(1 - xml_at, false),
                QueryScopeSpan::Batch,
                "{other:?}"
            );
            assert!(both.keeps_batch_scope(), "{other:?}");
            assert!(both.keeps_run_scope(), "{other:?}");
        }
    }
}

// Line RG item X7-2h (lead answer L17): beside outfmt 5, whose scope NCBI keeps for the run, a
// report whose scope holds one batch does not find an earlier batch's query, so `check` refuses
// a database sequence that the run's scope finds as one, by its own id or weakly
// (`QueryScopes::batch_of_find`) or by a generated id (`GeneratedQueries::earlier_batch`), until
// the call writes each format's own finds. Outfmt 5 alone, a call without writers and a find of
// the batch's own query are not refused so; a find of several queries gets the words of both
// outcomes beside outfmt 5 and is noted with outfmt 5 alone (item b5-2 of line RG-KB).
#[test]
fn check_refuses_an_earlier_batchs_query_beside_outfmt_5() {
    use crate::blastinput::query_batch::{
        index_of_generated_ids, BatchQueries, GeneratedQueries, QueryScopeSpan, QueryScopes,
    };
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: queries 0 to 2 (records 0 to 2); the second: query 3 (record 3).
    let first =
        read(b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKV\n");
    let second = read(b">gb|AAQ00004.1| four\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false; 3], 0).unwrap();
    scopes.add_batch(&second, &[false], 3).unwrap();
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 3),
        (believed("gb|AAQ00004.1|"), &b"four"[..], 3),
    ];
    let record = records(&queries);
    let both = blastp_writers(vec![FoundWriter::Xml, FoundWriter::Table(None)]);
    let xml = blastp_writers(vec![FoundWriter::Xml]);
    let run = |writers| SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers,
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let make = || index_of_generated_ids(["Query_1", "Query_2", "Query_3", "Query_4"]);
    let checked = |id: &str, query: usize, writers, generated: bool| {
        let queries = if generated {
            BatchQueries::Generated(GeneratedQueries::new(&make, None, 3..4))
        } else {
            BatchQueries::Shown(&scopes)
        };
        check(
            &mut FoundShown::default(),
            &db_record(&[(id, "subject", None)]),
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &queries,
            &run(writers),
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string())
    };
    // The first batch's query by its own id and weakly, from the second batch's query: one text
    // with the generated id's (`earlier_batch_refusal`), which says that the found query is of
    // an earlier batch, which only outfmt 5's scope holds.
    let own = checked("gb|AAQ00001.1|", 3, Some(&both), false).unwrap_err();
    assert!(
        own.contains(
            "has the Seq-align id gb|AAQ00001.1|, the id of an earlier query batch's query read \
             with -parse_deflines: NCBI BLAST+ keeps the run's scope, which holds that query, \
             only for outfmt 5, and shows the sequence itself in the formats whose scope holds \
             one batch"
        ),
        "{own}"
    );
    let weak = checked("gb|AAQ00001|", 3, Some(&both), false).unwrap_err();
    assert!(
        weak.contains(
            "has the Seq-align id gb|AAQ00001|, which NCBI BLAST+'s scope can match weakly to \
             the id of an earlier query batch's query read with -parse_deflines: NCBI BLAST+ keeps"
        ),
        "{weak}"
    );
    for id in ["gb|AAQ00001.1|", "gb|AAQ00001|"] {
        assert_eq!(checked(id, 3, Some(&xml), false), Ok(()), "{id}");
        assert_eq!(checked(id, 3, None, false), Ok(()), "{id}");
        // From the first batch's own query.
        assert_eq!(checked(id, 0, Some(&both), false), Ok(()), "{id}");
    }
    // The second batch's own query.
    assert_eq!(checked("gb|AAQ00004.1|", 3, Some(&both), false), Ok(()));
    // Several queries of the first batch (`Found::Several`), whose batches the scope does not
    // tell: beside outfmt 5, from the second batch's query (whose batch holds none of them) and
    // from the first's (whose batch holds them), one text that names both outcomes of the table
    // (`EarlierFind::Several`, lead decision ad-RG-XT-78). Outfmt 5 alone, whose scope is the
    // run's there, notes the query that NCBI's scope takes of them (item b5-2 of line RG-KB:
    // `gb|AAQ00002.2|`, whose handle is better than `gb|AAQ00002.1|`'s), as its command line
    // alone writes it.
    for query in [3, 0] {
        let several = checked("gb|AAQ00002|", query, Some(&both), false).unwrap_err();
        assert!(
            several.contains(&format!(
                "has the Seq-align id gb|AAQ00002|, which NCBI BLAST+'s scope can match weakly to \
                 the ids of several queries of the run read with -parse_deflines: NCBI BLAST+ \
                 {SEVERAL_QUERIES_EFFECT}"
            )) && !several.contains(EARLIER_BATCH_EFFECT),
            "{query}: {several}"
        );
        let mut seen = FoundShown::default();
        let alone = check(
            &mut seen,
            &db_record(&[("gb|AAQ00002|", "subject", None)]),
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run(Some(&xml)),
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string());
        assert_eq!(alone, Ok(()), "{query}");
        assert_eq!(
            seen.of(query, 1)
                .map(|bioseq| bioseq.tabular_ids()[0].clone()),
            Some(b"gb|AAQ00002.2|".to_vec()),
            "{query}"
        );
    }
    // A generated id of the first batch's query (`Query_1` to `Query_3`, at most the batch's
    // first record `3`), not of the batch's own (`Query_4`).
    for id in ["lcl|Query_1", "lcl|Query_3"] {
        let refusal = checked(id, 3, Some(&both), true).unwrap_err();
        assert!(
            refusal.contains(&format!(
                "has the Seq-align id {id}, the generated id of an earlier query batch's query: \
                 NCBI BLAST+ {EARLIER_BATCH_EFFECT}"
            )),
            "{id}: {refusal}"
        );
        // Outfmt 5 alone: what its report does with the find (`generated_effect`).
        let alone = checked(id, 3, Some(&xml), true);
        assert!(
            !alone
                .as_ref()
                .is_err_and(|refusal| refusal.contains(EARLIER_BATCH_EFFECT)),
            "{id}: {alone:?}"
        );
    }
    let own_batch = checked("lcl|Query_4", 3, Some(&both), true);
    assert!(
        !own_batch
            .as_ref()
            .is_err_and(|refusal| refusal.contains(EARLIER_BATCH_EFFECT)),
        "{own_batch:?}"
    );
}

// Decision KB-65-PERFMT with psiblast's PSSM of the found query's letters (merge of origin/dev
// 95200971f8 into #2011): NCBI makes the next or saved PSSM after the round's reports with the
// scope of each format's command line alone, outfmt 5's the run's and every other format's its
// batch's (NCBI 2.17.0 psiblast_app.cpp:283-310 and 513, blast_format.cpp:2295-2314), and LOSAT
// one PSSM per round of a call, of the batch's notes. A walk that notes each scope apart
// (`FoundWriters::split`) refuses a sequence whose letters the two scopes take apart
// (`FoundShown::scopes_take_other_letters`) where the round makes a PSSM, with a plain refusal
// (the error ends the call before the round's reports, as both parents of the merge refused such
// a call), and passes it where it makes none; the same letters, of other queries too, pass.
// outfmt 5's walk notes a find of several queries as the sequence's first lookup takes it among
// the queries that NCBI's scope holds there (`FoundShown::note_found`, decision KB-84-2011-B1),
// and the comparison reads that note.
#[test]
fn a_split_walk_refuses_a_pssm_whose_letters_the_two_scopes_take_apart() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: queries 0 to 2, two of which `gb|AAQ00002|` matches weakly; the second:
    // query 3, which it does not match.
    let first =
        read(b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKV\n");
    let second = read(b">gb|AAQ00004.1| four\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false; 3], 0).unwrap();
    scopes.add_batch(&second, &[false], 3).unwrap();
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 3),
        (believed("gb|AAQ00004.1|"), &b"four"[..], 3),
    ];
    let record = records(&queries);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let split = |search_reads| FoundWriters {
        search_reads,
        split: true,
        ..blastp_writers(vec![FoundWriter::Xml, FoundWriter::Table(None)])
    };
    let checked = |query: usize, search_reads| {
        let writers = split(search_reads);
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: true,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: None,
        };
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &db_record(&[("gb|AAQ00002|", "subject", None)]),
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        );
        (checked, seen)
    };
    // From the second batch's query: outfmt 5's scope of the run finds two of the first batch's
    // queries, the table's scope of the batch none. The sequence's first lookup is at this
    // report, where NCBI's scope holds both batches: outfmt 5's walk notes item b5-2's pick among
    // the queries held there (`gb|AAQ00002.2|`; decision KB-84-2011-B1), the table's nothing: in
    // a round that makes a PSSM, the two scopes take other letters, and the call is refused in the
    // words of both scopes, after the notes.
    let found = |seen: &FoundShown, scope| seen.numbered_from(0).in_scope(scope).of(3, 1).is_some();
    for (search_reads, words) in [
        (SearchReads::Psiblast, "(psiblast)"),
        (SearchReads::Deltablast, "(deltablast)"),
    ] {
        let (refused, seen) = checked(3, search_reads);
        let refused = refused.unwrap_err();
        let refused = refused.to_string();
        assert!(
            refused.contains("which the run's scope (outfmt 5) and the scope of")
                && refused.contains(words)
                && !refused.contains("which NCBI BLAST+'s scope can match weakly"),
            "{refused}"
        );
        assert!(found(&seen, QueryScopeSpan::Run) && !found(&seen, QueryScopeSpan::Batch));
    }
    // A round that makes no PSSM: each format writes its own scope's find.
    let (passed, seen) = checked(3, SearchReads::None);
    assert!(passed.is_ok(), "{passed:?}");
    assert!(found(&seen, QueryScopeSpan::Run) && !found(&seen, QueryScopeSpan::Batch));
    // The rule itself: no run's notes, or the same letters in both (of other queries too), or
    // none in both, take no other letters.
    let generated = |local_id: &'static str, letters: &'static [u8]| QueryRecordRef {
        own: None,
        believed: None,
        local_id,
        title: b"",
        length: 5,
        letters,
        source: None,
    };
    let both = split(SearchReads::Psiblast);
    let (xml, table) = (
        both.view(|format| format == 0),
        both.view(|format| format == 1),
    );
    let named = Named::Database(&oid);
    let mut seen = FoundShown::default();
    seen.note_generated((0, 2), Some(generated("Query_1", b"mkLvA")), true);
    assert!(!seen.scopes_take_other_letters(0, 2, || None));
    let to_run = seen.notes_to(named, Some(&xml));
    assert!(!seen.scopes_take_other_letters(0, 2, || None));
    seen.note_generated_to(to_run, (0, 3), Some(generated("Query_2", b"acdef")), true);
    assert!(seen.scopes_take_other_letters(0, 3, || None));
    // One scope finds no query: the found one's letters against the sequence's own, which the other
    // scope's format reads (an earlier batch's query that is the sequence's own record).
    for (stored, other) in [(&b"ACDEF"[..], false), (b"ACDEG", true), (b"ACDE", true)] {
        let sequence = || Some(stored.to_vec());
        assert_eq!(seen.scopes_take_other_letters(0, 3, sequence), other);
    }
    let to_batch = seen.notes_to(named, Some(&table));
    seen.note_generated_to(to_batch, (0, 3), Some(generated("Query_3", b"ACDEF")), true);
    assert!(!seen.scopes_take_other_letters(0, 3, || None));
    seen.note_generated_to(to_batch, (0, 4), Some(generated("Query_4", b"wwwww")), true);
    seen.note_generated_to(to_run, (0, 4), Some(generated("Query_5", b"kkkkk")), true);
    assert!(seen.scopes_take_other_letters(0, 4, || None));
    assert!(!seen.scopes_take_other_letters(0, 9, || None));
}

// Decision KB-84-2011-B1 in a split walk: outfmt 5's scope finds a later batch's query by the
// Seq-align id itself (`gb|AAQ00009|`, batch 3), which the walk does not hold. The queries that
// NCBI's scope holds at the sequence's first lookup, at the reporting batch 2, find it weakly
// (`gb|AAQ00009.2|` of batch 1, `gb|AAQ00009.1|` of batch 2), and NCBI's scope, kept for the run
// by outfmt 5, searches the Bioseq that lookup took in batch 3's place (probe `pir_blastp_b1_f5`
// of `m87/fx2011x`, NCBI BLAST+ 2.17.0; outfmt 5 alone:
// `check_refuses_a_later_own_record_where_the_first_lookup_finds_several_queries`): outfmt 5's
// part of the walk refuses it in every round, in the words of a query found by the
// Seq-align id itself (`refuse_id_of_a_query`), before the PSSM's comparison of both scopes
// (`scopes_pssm_refusal`, whose words are not these), which the table's scope alone would pass.
#[test]
fn a_split_walk_refuses_where_a_later_batchs_own_id_query_takes_the_first_lookups_find() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let first = read(b">gb|AAQ00009.2| two\nMKV\n");
    let second = read(b">gb|AAQ00009.1| one\nMKW\n");
    let third = read(b">gb|AAQ00009| nine\nMKL\n");
    let records: Vec<&crate::record::FastaRecord> =
        first.iter().chain(&second).chain(&third).collect();
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false], 0).unwrap();
    scopes.add_batch(&second, &[false], 1).unwrap();
    scopes.add_batch(&third, &[false], 2).unwrap();
    // The callers give the records of the reporting batch and the earlier ones (`query < end`).
    let held = |query: usize| {
        records
            .get(query)
            .filter(|_| query < 2)
            .map(|record| QueryRecordRef::of(record))
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let checked = |search_reads| {
        let writers = FoundWriters {
            search_reads,
            split: true,
            ..blastp_writers(vec![FoundWriter::Xml, FoundWriter::Table(None)])
        };
        let mut seen = FoundShown::default();
        check(
            &mut seen,
            &db_record(&[("gb|AAQ00009|", "nine", None)]),
            Named::Database(&oid),
            (1, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &held,
                skipped: None,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            },
            "BLASTP",
        )
    };
    for search_reads in [
        SearchReads::Psiblast,
        SearchReads::Deltablast,
        SearchReads::None,
    ] {
        let refused = checked(search_reads).unwrap_err();
        let refused = refused.to_string();
        assert!(
            refused.contains("has the Seq-id of a query read with -parse_deflines")
                && refused.contains("in the query batch that reports it")
                && !refused.contains("which the run's scope (outfmt 5) and the scope of"),
            "{search_reads:?}: {refused}"
        );
    }
}

// Decision KB-84-2011-B1: outfmt 5 alone notes a find of several queries of one batch by item
// b5-2's rule (`gb|AAQ00002.2|` of `.1` and `.2`) in every round, also those whose search reads
// the found letters for a PSSM (psiblast's and deltablast's): NCBI BLAST+ 2.17.0's deltablast run
// of one batch of `.1` and `.2` writes `.2` (probe d3 of `m83/fx2011o/probe_n`).
#[test]
fn check_notes_one_batchs_find_of_several_queries_in_every_round() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let first =
        read(b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKV\n");
    let second = read(b">gb|AAQ00004.1| four\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false; 3], 0).unwrap();
    scopes.add_batch(&second, &[false], 3).unwrap();
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 3),
        (believed("gb|AAQ00004.1|"), &b"four"[..], 3),
    ];
    let record = records(&queries);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let checked = |query: usize, search_reads| {
        let writers = FoundWriters {
            search_reads,
            ..blastp_writers(vec![FoundWriter::Xml])
        };
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &db_record(&[("gb|AAQ00002|", "subject", None)]),
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &record,
                skipped: None,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            },
            "BLASTP",
        );
        let noted = seen
            .of(query, 1)
            .map(|bioseq| bioseq.tabular_ids()[0].clone());
        (checked, noted)
    };
    for query in [3, 0] {
        for search_reads in [
            SearchReads::Psiblast,
            SearchReads::Deltablast,
            SearchReads::None,
        ] {
            let (passed, noted) = checked(query, search_reads);
            assert!(passed.is_ok(), "{query}: {passed:?}");
            assert_eq!(noted, Some(b"gb|AAQ00002.2|".to_vec()), "{query}");
        }
    }
}

// Review R4-4 of PR 2011: the first lookup of a sequence (`FirstReports`) is its Seq-align id's,
// not its ordinal's. deltablast's `-show_domain_hits` adds the domain database to the run's scope
// (`deltablast_app.cpp:250-257`), and its sections' checks note the domain database's sequences
// with that database's ordinals: a domain hit `gnl|CDD|29117` (ordinal 1 of the domain database),
// the id of query 0, is apart from the `-db` sequence `gb|AAQ00002|` of ordinal 1, which queries 1
// and 2 (one a batch, `.1` then `.2`) find weakly. Its first report is query 1's, whose lookup
// holds batches 0 and 1 and takes `.1`: NCBI BLAST+ 2.17.0 writes `gb|KCW91004.1|` at both
// queries of the same form (probe `a1_it2_sdh` of `m90/fx2011ac/r44`, row
// `db.b5psi.dl.cdd0.it2`); keyed by the ordinal, the domain hit's report made it query 0's,
// whose batch holds no match, and LOSAT refused.
#[test]
fn a_domain_hit_of_a_querys_id_leaves_the_first_lookup_of_the_dbs_sequence_of_its_ordinal() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let batches = [
        read(b">gnl|CDD|29117 domain\nMKV\n"),
        read(b">gb|AAQ00002.1| two\nMKV\n"),
        read(b">gb|AAQ00002.2| three\nMKV\n"),
    ];
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    for (start, batch) in batches.iter().enumerate() {
        scopes.add_batch(batch, &[false], start).unwrap();
    }
    let queries = [
        (believed("gnl|CDD|29117"), &b"domain"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 3),
    ];
    let record = records(&queries);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(1);
    let writers = FoundWriters {
        search_reads: SearchReads::Deltablast,
        ..blastp_writers(vec![FoundWriter::Xml])
    };
    // One call's check (`resolve_seen_queries`): its own notes, from the run's first reports.
    let checked = |seen: &mut FoundShown, subject: &ParsedSubject, query: usize| {
        check(
            seen,
            subject,
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &record,
                skipped: None,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            },
            "DELTABLAST",
        )
    };
    for domain_first in [true, false] {
        let mut first_reports = FirstReports::default();
        if domain_first {
            // Query 0's domain section: its hit of ordinal 1 has query 0's own id.
            let mut seen = FoundShown::default();
            let domain = db_record(&[("gnl|CDD|29117", "domain", None)]);
            checked(&mut seen, &domain, 0).unwrap();
            assert_eq!(
                seen.of(0, 1).map(|bioseq| bioseq.tabular_ids()[0].clone()),
                Some(b"gnl|CDD|29117".to_vec())
            );
            first_reports = seen.first_reports().clone();
        }
        // Query 1's `-db` call reports the sequence of ordinal 1 first.
        let mut seen = FoundShown::default();
        seen.with_first_reports(first_reports);
        let subject = db_record(&[("gb|AAQ00002|", "subject", None)]);
        let passed = checked(&mut seen, &subject, 1);
        assert!(passed.is_ok(), "{domain_first}: {passed:?}");
        assert_eq!(
            seen.of(1, 1).map(|bioseq| bioseq.tabular_ids()[0].clone()),
            Some(b"gb|AAQ00002.1|".to_vec()),
            "{domain_first}"
        );
    }
}

// Decision KB-84-2011-B1 with outfmt 5 alone (no split walk): outfmt 5's scope finds a later
// batch's query by the Seq-align id itself (`gb|AAQ00009|`, batch 3, the sequence's own record),
// which the walk does not hold, as NCBI's scope does not at the reporting batch. The queries that
// NCBI's scope holds at the sequence's first lookup (`FirstReports`) find it weakly: `.1` and `.2`
// of batches 1 and 2 where batch 2 reports it first, batch 1's alone where batch 1 does; that
// lookup resolves the handle `gb|AAQ00009|` to their pick (item b5-2). NCBI's scope, kept for the
// run, keeps that resolution when it adds batch 3, whose query has that id itself, and searches
// the pick in that query's place (NCBI BLAST+ 2.17.0 probe `pir_blastp_b1_f5` of `m87/fx2011x`,
// also blastn, tblastx and psiblast: with `BATCH_SIZE=1` the later query `pir|KCPIR7| later` is
// searched and written as the reporting `pir||KCPIR7 reporting`, which matched it weakly). LOSAT
// refuses it at the first report, in every round, in the words of a query found by the Seq-align
// id itself (`refuse_id_of_a_query`), also though the later query is the sequence's own record:
// `own_record_of_another_batch` passes only where no query held at the first lookup finds it.
#[test]
fn check_refuses_a_later_own_record_where_the_first_lookup_finds_several_queries() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let (two, one) = (
        &b">gb|AAQ00009.2| two\nMKV\n"[..],
        &b">gb|AAQ00009.1| one\nMKW\n"[..],
    );
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    for (first, second) in [(two, one), (one, two)] {
        let (first, second) = (read(first), read(second));
        let third = read(b">gb|AAQ00009| nine\nMKL\n");
        let records: Vec<&crate::record::FastaRecord> =
            first.iter().chain(&second).chain(&third).collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
        scopes.add_batch(&first, &[false], 0).unwrap();
        scopes.add_batch(&second, &[false], 1).unwrap();
        scopes.add_batch(&third, &[false], 2).unwrap();
        // The callers give the records of the reporting batch and the earlier ones
        // (`query < end`), and those of the other batches apart (`OtherBatches`).
        // The records that NCBI's scope holds at the report of each batch (one query a batch).
        let records = &records;
        let held_through = |end: usize| {
            move |query: usize| {
                records
                    .get(query)
                    .filter(|_| query < end)
                    .map(|record| QueryRecordRef::of(record))
            }
        };
        let other = |item: usize| records.get(item).map(|record| QueryRecordRef::of(record));
        let letters = |_: u32| Some(b"MKL".to_vec());
        for (search_reads, first_reported) in [
            SearchReads::Psiblast,
            SearchReads::Deltablast,
            SearchReads::None,
        ]
        .into_iter()
        .flat_map(|search_reads| [(search_reads, true), (search_reads, false)])
        {
            let writers = FoundWriters {
                search_reads,
                ..blastp_writers(vec![FoundWriter::Xml])
            };
            // The first report; one query a batch: the batch of `query` and the earlier ones.
            let query = if first_reported { 0 } else { 1 };
            let mut seen = FoundShown::default();
            let record = held_through(query + 1);
            let checked = check(
                &mut seen,
                &db_record(&[("gb|AAQ00009|", "nine", None)]),
                Named::Database(&oid),
                (query, 1),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &SeenRun {
                    placements: NO_PLACEMENTS,
                    can_show: true,
                    known: 0..usize::MAX,
                    record: &record,
                    skipped: None,
                    protein: true,
                    writers: Some(&writers),
                    shown: Default::default(),
                    taxdb: false,
                    loads_found: false,
                    load_texts: false,
                    found: NOT_COMPARED,
                    other_batches: Some(OtherBatches {
                        record: &other,
                        letters: &letters,
                        load_throws: &|_, _| false,
                        domain: &no_domain,
                        reloads: &|_, _| true,
                    }),
                },
                "BLASTP",
            );
            let refusal = checked.unwrap_err();
            let refusal = refusal.to_string();
            assert!(
                refusal.contains("has the Seq-id of a query read with -parse_deflines")
                    && refusal.contains("in the query batch that reports it"),
                "{search_reads:?} {first_reported}: {refusal}"
            );
        }
    }
}

// Line RG item X7-2h (lead decision ad-RG-XT-78, 2026-12-16): the refusal of a find of several
// queries beside outfmt 5 (`EarlierFind::Several`) names both outcomes of a report whose scope
// holds one batch, by the id itself or weakly: the scope does not tell the queries' batches. By
// the display id (review RV2H-1 B2-1) it names that id and what the description lines show.
#[test]
fn earlier_batch_refusal_of_several_queries_names_both_outcomes() {
    let subject = db_record(&[("lcl|Dup", "subject", None)]);
    let oid = crate::seqdb::Oid::of_unrestricted(5);
    let words = |display, weak| {
        let find = EarlierFind::Several { display, weak };
        earlier_batch_refusal(&subject, oid, "BLASTP", find).to_string()
    };
    assert_eq!(
        words(false, false),
        format!(
            "database sequence {oid} has the Seq-align id lcl|Dup, the id of several queries of \
             the run read with -parse_deflines: NCBI BLAST+ keeps the run's scope, which holds \
             them, only for outfmt 5, and in the formats whose scope holds one batch can take one \
             of them for it where the query batch that reports it holds one, else shows the \
             sequence itself; this is not supported by LOSAT's BLASTP"
        )
    );
    let weak = words(false, true);
    assert!(
        weak.contains(&format!(
            "has the Seq-align id lcl|Dup, which NCBI BLAST+'s scope can match weakly to the ids \
             of several queries of the run read with -parse_deflines: NCBI BLAST+ \
             {SEVERAL_QUERIES_EFFECT}; this"
        )),
        "{weak}"
    );
    for (weak, queries) in [
        (
            false,
            "the id of several queries of the run read with -parse_deflines",
        ),
        (
            true,
            "which NCBI BLAST+'s scope can match weakly to the ids of several queries of the run \
             read with -parse_deflines",
        ),
    ] {
        let display = words(true, weak);
        assert!(
            display.contains(&format!(
                "has the display id lcl|Dup (the id of its description line), {queries}: NCBI \
                 BLAST+ {SEVERAL_DISPLAY_EFFECT}; this"
            )),
            "{display}"
        );
    }
    // By the Seq-align id, of one earlier query too, the refusal after which the call notes each
    // scope's finds apart (`per_format`, item b5-2 of line RG-KB); by the display id, the
    // description lines' own; by a generated id, the interim one.
    for (find, run_scope) in [
        (
            EarlierFind::Several {
                display: false,
                weak: false,
            },
            true,
        ),
        (
            EarlierFind::Several {
                display: false,
                weak: true,
            },
            true,
        ),
        (
            EarlierFind::Several {
                display: true,
                weak: false,
            },
            false,
        ),
        (EarlierFind::SeqAlign { weak: false }, true),
        (EarlierFind::Generated, false),
    ] {
        let refusal = earlier_batch_refusal(&subject, oid, "BLASTP", find);
        assert_eq!(is_run_scope(&refusal), run_scope, "{find:?}");
        assert_eq!(
            is_interim(&refusal),
            find == EarlierFind::Generated,
            "{find:?}"
        );
    }
}

// Line RG item X7-2h (lead answer L18): the refusal of an earlier batch's query found by a generated
// id beside outfmt 5 holds only where a report that keeps one batch's scope
// (`FoundWriters::batch_view`) shows the find apart from the sequence itself. BLASTN's default table
// (outfmt 6) reads no letters: it writes a generated id that the found query spells so
// (`generated_effect`) as the sequence's own, so the call writes it; a generated id spelled otherwise
// (`saccver`) and the pairwise report (the found query's names) show the query apart and stay
// refused. A find by a Seq-id that `-parse_deflines` read, own or weak, is always refused there,
// also where the table would write the same (line RG-XT item X7-2g-R3), as BLASTP's is
// (`check_refuses_an_earlier_batchs_query_beside_outfmt_5`); a weak find that the weak keys
// alone make (superset-only) is refused in the same words, and a find of several queries, whose
// batches the scope does not tell, in words of both outcomes of such a report. Of the finds by a
// Seq-align id, the refusal is the run scope's (`is_run_scope`): the call then writes each format's
// own scope's find. A find by the display id alone is none: outfmt 5 does not look it up and the
// description line's scope does not hold the earlier batch's query.
#[test]
fn check_refuses_an_earlier_batchs_query_where_a_batch_report_shows_it_apart() {
    use crate::blastinput::query_batch::{
        index_of_generated_ids, BatchQueries, GeneratedQueries, QueryScopeSpan, QueryScopes,
    };
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: queries 0 to 5 (records 0 to 5); the second: query 6 (record 6).
    let first = read(
        b">gb|AY000001.1| one\nACGT\n>gb|AY000002.1| two\nACGT\n>gb|AY000002.2| three\nACGT\n\
          >gb|AY000003| four\nACGT\n>pir||AB12 five\nACGT\n>lcl|qd1 six\nACGT\n",
    );
    let second = read(b">gb|AY000007.1| seven\nACGT\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
    scopes.add_batch(&first, &[false; 6], 0).unwrap();
    scopes.add_batch(&second, &[false], 6).unwrap();
    let queries = [
        (believed("gb|AY000001.1|"), &b"one"[..], 4),
        (believed("gb|AY000002.1|"), &b"two"[..], 4),
        (believed("gb|AY000002.2|"), &b"three"[..], 4),
        (believed("gb|AY000003|"), &b"four"[..], 4),
        (believed("pir||AB12"), &b"five"[..], 4),
        (believed("lcl|qd1"), &b"six"[..], 4),
        (believed("gb|AY000007.1|"), &b"seven"[..], 4),
    ];
    let record = records(&queries);
    let blastn = |writers| FoundWriters {
        program: crate::blastinput::app::Program::Blastn,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let table = blastn(vec![FoundWriter::Xml, FoundWriter::Table(None)]);
    let pairwise = blastn(vec![FoundWriter::Xml, FoundWriter::Pairwise]);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let make = || {
        index_of_generated_ids([
            "Query_1", "Query_2", "Query_3", "Query_4", "Query_5", "Query_6", "Query_7",
        ])
    };
    // The records of the scope are the searched queries (none is skipped), and the reported
    // sequence has the queries' letters.
    let letters = |_: u32| Some(b"ACGT".to_vec());
    let checked = |seen: &mut FoundShown, id: &str, writers, generated: bool| {
        let queries = if generated {
            BatchQueries::Generated(GeneratedQueries::new(&make, None, 6..7))
        } else {
            BatchQueries::Shown(&scopes)
        };
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: Some(OtherBatches {
                record: &record,
                letters: &letters,
                load_throws: &|_, _| false,
                domain: &no_domain,
                reloads: &|_, _| true,
            }),
        };
        check(
            seen,
            &db_record(&[(id, "subject", None)]),
            Named::Database(&oid),
            (6, 1),
            &hsps,
            &queries,
            &run,
            "BLASTN",
        )
        .map_err(|refusal| refusal.to_string())
    };
    // Weakly (`saccver` shows the query's version), or weakly by the weak keys alone
    // (superset-only: `pir|AB12|` for the query `pir||AB12`, a `pir` accession that packs, which
    // `relation::weak_match_holds` does not take; not noted, still refused): one text, as the
    // table of one batch's scope shows the sequence itself whatever NCBI's weak rule takes.
    for id in ["gb|AY000001|", "pir|AB12|"] {
        let weak = checked(&mut FoundShown::default(), id, &table, false).unwrap_err();
        assert!(
            weak.contains(&format!(
                "has the Seq-align id {id}, which NCBI BLAST+'s scope can match weakly to the id of \
                 an earlier query batch's query read with -parse_deflines: NCBI BLAST+ \
                 {EARLIER_BATCH_EFFECT}"
            )),
            "{id}: {weak}"
        );
    }
    // By several queries (`gb|AY000002.1|` and `gb|AY000002.2|`): the scope does not tell their
    // batches, so beside the table or the pairwise report the words name both outcomes of that
    // report (`EarlierFind::Several`, lead decision ad-RG-XT-78): from the second batch's query
    // (whose batch holds none of them: the sequence itself) as from the first's (whose batch
    // holds them: one of them can be taken). Outfmt 5 alone, whose scope is the run's, notes the
    // query that NCBI's scope takes of them (item b5-2 of line RG-KB: `gb|AY000002.2|`, whose
    // handle is better than `gb|AY000002.1|`'s), as its command line alone writes it.
    let alone_5 = blastn(vec![FoundWriter::Xml]);
    let several_words = format!(
        "has the Seq-align id gb|AY000002|, which NCBI BLAST+'s scope can match weakly to the ids \
         of several queries of the run read with -parse_deflines: NCBI BLAST+ \
         {SEVERAL_QUERIES_EFFECT}"
    );
    for (writers, query) in [(&table, 6), (&pairwise, 6), (&table, 0)] {
        let checked = |call| {
            let run = SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &record,
                skipped: None,
                protein: false,
                writers: Some(call),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            };
            let mut seen = FoundShown::default();
            let checked = check(
                &mut seen,
                &db_record(&[("gb|AY000002|", "subject", None)]),
                Named::Database(&oid),
                (query, 1),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "BLASTN",
            )
            .map_err(|refusal| refusal.to_string());
            let found = seen
                .of(query, 1)
                .map(|bioseq| bioseq.tabular_ids()[0].clone());
            (checked, found)
        };
        let several = checked(writers).0.unwrap_err();
        assert!(
            several.contains(&several_words) && !several.contains(EARLIER_BATCH_EFFECT),
            "{query}: {several}"
        );
        assert_eq!(
            checked(&alone_5),
            (Ok(()), Some(b"gb|AY000002.2|".to_vec())),
            "{query}"
        );
    }
    // An own find that is not noted (the run's reports do not show a found query, `shows`):
    // the same text. A superset-only find of the reporting batch's query (`pir|AB12|` from the
    // first batch's query 0) and the call's outfmt 5 alone, whose scope holds that query: the
    // batch's scope's refusal.
    for (id, writers, query, shows, earlier) in [
        ("gb|AY000001.1|", &table, 6, false, true),
        ("pir|AB12|", &table, 0, true, false),
        ("pir|AB12|", &alone_5, 6, true, false),
    ] {
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: shows,
            known: 0..usize::MAX,
            record: &record,
            skipped: None,
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: None,
        };
        let refusal = check(
            &mut FoundShown::default(),
            &db_record(&[(id, "subject", None)]),
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTN",
        )
        .unwrap_err()
        .to_string();
        let words = if earlier {
            format!(
                "has the Seq-align id {id}, the id of an earlier query batch's query read with \
                 -parse_deflines: NCBI BLAST+ {EARLIER_BATCH_EFFECT}"
            )
        } else {
            "in the query batch that reports it".to_owned()
        };
        assert!(
            refusal.contains(&words) && refusal.contains(EARLIER_BATCH_EFFECT) == earlier,
            "{id} {query}: {refusal}"
        );
    }
    // No find: the weak keys of an id with a version take no query without one
    // (`relation::weak_keys`: `gb|AY000003.1|` for the query `gb|AY000003|`), so the table writes
    // the sequence's own.
    let mut unfound = FoundShown::default();
    assert_eq!(
        checked(&mut unfound, "gb|AY000003.1|", &table, false),
        Ok(())
    );
    assert!(unfound.of(6, 1).is_none());
    // The first batch's query by its own id, from the second batch's query.
    for writers in [&table, &pairwise] {
        let mut seen = FoundShown::default();
        let own = checked(&mut seen, "gb|AY000001.1|", writers, false).unwrap_err();
        assert!(
            own.contains(&format!(
                "has the Seq-align id gb|AY000001.1|, the id of an earlier query batch's query \
                 read with -parse_deflines: NCBI BLAST+ {EARLIER_BATCH_EFFECT}"
            )),
            "{own}"
        );
        assert!(seen.of(6, 1).is_none());
    }
    // By the display id alone (`gi|779|lcl|qd1`, whose Seq-align id finds no query): no find.
    for writers in [&pairwise, &table] {
        let mut undescribed = FoundShown::default();
        assert_eq!(
            checked(&mut undescribed, "gi|779|lcl|qd1", writers, false),
            Ok(())
        );
        assert!(undescribed.described_query(6, 1).is_none());
    }
    // A generated id of the first batch's query: spelled as the found query's id or not.
    let spelled = checked(&mut FoundShown::default(), "lcl|Query_1", &table, true);
    assert!(
        !spelled
            .as_ref()
            .is_err_and(|refusal| refusal.contains(EARLIER_BATCH_EFFECT)),
        "{spelled:?}"
    );
    for (id, writers) in [("lcl|query_1", &table), ("lcl|Query_1", &pairwise)] {
        let refusal = checked(&mut FoundShown::default(), id, writers, true).unwrap_err();
        assert!(refusal.contains(EARLIER_BATCH_EFFECT), "{id}: {refusal}");
    }
    // The walk of the table or the pairwise report as its command line alone past these
    // refusals (`FoundWriters::alone_view`, where the call fails: `per_format`; review RV2H-2
    // N3): its scope of one batch holds no earlier batch's query, so it finds none by the id
    // itself, weakly (by NCBI's rule or by the weak keys alone), by the display id, by several
    // queries' id or by a generated id, and writes the sequence itself; it notes the batch's own
    // query as before.
    let alone_views = [table.alone_view(1), pairwise.alone_view(1)];
    for alone in &alone_views {
        let finds = [
            "gb|AY000001.1|",
            "gb|AY000001|",
            "pir|AB12|",
            "gi|779|lcl|qd1",
            "gb|AY000002|",
        ];
        for id in finds {
            let mut seen = FoundShown::default();
            assert_eq!(checked(&mut seen, id, alone, false), Ok(()), "{id}");
            assert!(
                seen.of(6, 1).is_none() && seen.described_query(6, 1).is_none(),
                "{id}"
            );
        }
        assert_eq!(
            checked(&mut FoundShown::default(), "lcl|Query_1", alone, true),
            Ok(())
        );
        let mut own = FoundShown::default();
        assert_eq!(checked(&mut own, "gb|AY000007.1|", alone, false), Ok(()));
        assert!(own.of(6, 1).is_some());
    }
}

#[test]
fn reads_aligned_rows_names_the_reports_that_read_the_aligned_strings() {
    use crate::blastinput::app::Program;
    let spec = |text: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastp,
        )
        .unwrap()
    };
    let reads = |program, writers| {
        FoundWriters {
            program,
            writers,
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
        .reads_aligned_rows()
    };
    let (pident, qseq, slen) = (spec("6 pident"), spec("6 qseq"), spec("6 qseqid slen"));
    // NCBI's BLASTN tables do not fetch the sequences: only the strings' fields read them.
    assert!(!reads(Program::Blastn, vec![FoundWriter::Table(None)]));
    assert!(!reads(
        Program::Blastn,
        vec![FoundWriter::Table(Some(&pident))]
    ));
    assert!(reads(
        Program::Blastn,
        vec![FoundWriter::Table(Some(&qseq))]
    ));
    // The default fields of the other programs read them (`pident`, `mismatch`).
    assert!(reads(Program::Tblastn, vec![FoundWriter::Table(None)]));
    assert!(reads(
        Program::Tblastx,
        vec![FoundWriter::Table(Some(&pident))]
    ));
    assert!(!reads(
        Program::Tblastn,
        vec![FoundWriter::Table(Some(&slen))]
    ));
    assert!(reads(Program::Blastn, vec![FoundWriter::Pairwise]));
    assert!(!reads(
        Program::Tblastn,
        vec![FoundWriter::Annots, FoundWriter::TaxReport]
    ));
    let sam = |target_letters| {
        vec![FoundWriter::Sam {
            target_letters,
            subject_reference: false,
        }]
    };
    assert!(reads(Program::Blastn, sam(true)) && !reads(Program::Blastn, sam(false)));
}

/// Opens the nucleotide databases `names` of `tests/db_search` as one list.
fn open_test_dbs(names: &[&str]) -> crate::seqdb::SeqDb {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let list: Vec<String> = names
        .iter()
        .map(|name| dir.join(name).to_str().unwrap().to_owned())
        .collect();
    crate::seqdb::SeqDb::open(&list.join(" "), crate::seqdb::SeqType::Nucleotide).unwrap()
}

/// The records of the batches before that BLASTN's streamed outfmt 5 keeps for a later batch's
/// reports (`EarlierQueries`, line RG item X7-2c, decision XT-X7-2c-3): only those whose ids the
/// database may hold (`database_may_hold`: the version 4 database `of1/bnqid` holds `lcl|Query_1`;
/// a generated id is found in any case; any other id, here `lcl|other_rec` and one that no
/// sequence holds, may be held; lookup files that do not open, or a lookup that fails, here the
/// lookup in every file of a list of a version 5 database without the accession table and one
/// with it, `multidb/ldan ldqn`, may hold every id), each by its input record of the run, also in
/// the scope of a later batch (`scope_with`, where the loop keeps no scope of the batches read); a
/// batch whose ids the database does not hold keeps nothing.
#[test]
fn earlier_queries_keep_only_the_records_the_database_may_hold() {
    let bnqid = open_test_dbs(&["of1/bnqid"]);
    let lookup = EarlierQueries::database_lookup(&bnqid);
    assert!(lookup.lookup.is_some() && lookup.generated);
    let may_hold = |text: &str| database_may_hold(&lookup, &id(text));
    assert!(may_hold("lcl|Query_1") && may_hold("lcl|QUERY_1") && may_hold("lcl|qUeRy_1"));
    assert!(!may_hold("lcl|Query_9") && !may_hold("lcl|Query_2"));
    assert!(may_hold("lcl|other_rec") && may_hold("lcl|other_none") && may_hold("lcl|Query_01"));
    // Lookup files that do not open, or a lookup that fails, may hold every id.
    assert!(database_may_hold(
        &EarlierLookup::new(None),
        &id("lcl|Query_9")
    ));
    let mixed = open_test_dbs(&["multidb/ldan", "multidb/ldqn"]);
    let failing = EarlierLookup::new(mixed.seqid_lookup().ok());
    assert!(failing.lookup.is_some() && failing.generated);
    assert!(database_may_hold(&failing, &id("lcl|Query_2")));

    let record = |n: usize| {
        crate::record::FastaRecord::new(format!("Query_{n}"), format!("q{n}").as_bytes(), b"ACGT")
    };
    let mut earlier = EarlierQueries::default();
    earlier.keep_batch(0, &[record(1), record(2)], &[4, 4], &lookup);
    assert_eq!(earlier.len(), 1);
    let (kept, length) = earlier.record(0).unwrap();
    assert_eq!(
        (kept.local_id.as_str(), kept.title.as_slice(), length),
        ("Query_1", &b"q1"[..], 4)
    );
    assert!(earlier.record(1).is_none());
    // A batch none of whose ids the database holds keeps nothing.
    earlier.keep_batch(2, &[record(3)], &[4], &lookup);
    assert_eq!(earlier.len(), 1);
    // The scope of the batch of record 4 (number 3): the kept record 0 and the batch's.
    let scope = earlier.scope_with(3, &[record(4)]);
    let found = |text: &str| scope.found(&keys(text));
    assert_eq!(
        found("lcl|query_1"),
        Some(crate::seqid::relation::Found::Query {
            item: 0,
            weak: false
        })
    );
    assert_eq!(
        found("lcl|Query_4"),
        Some(crate::seqid::relation::Found::Query {
            item: 3,
            weak: false
        })
    );
    assert_eq!(found("lcl|Query_2"), None);
}

/// Against a version 5 database without the accession table (makeblastdb's default without
/// `-parse_seqids`, `multidb/ldan`, whose Seq-align ids are `gnl|BL_ORD_ID|n`) the records of the
/// batches before keep nothing: `EarlierQueries::database_lookup` asks only the files with the
/// table (review A2 of decision XT-X7-2c-3: the lookup that failed there kept every record of the
/// run, +29 % max RSS on 40 MB of queries); in a list of it and one with the table
/// (`multidb/ldqn`, which holds `lcl|Query_1`), only the ids that the other file holds.
#[test]
fn earlier_queries_keep_no_record_against_a_database_without_the_accession_table() {
    let record = |n: usize| {
        crate::record::FastaRecord::new(format!("Query_{n}"), format!("q{n}").as_bytes(), b"ACGT")
    };
    let unindexed = open_test_dbs(&["multidb/ldan"]);
    let lookup = EarlierQueries::database_lookup(&unindexed);
    assert!(lookup.lookup.is_some() && !lookup.generated);
    for text in ["lcl|Query_1", "lcl|QUERY_1", "lcl|Query_2"] {
        assert!(!database_may_hold(&lookup, &id(text)), "{text}");
    }
    let mut earlier = EarlierQueries::default();
    earlier.keep_batch(0, &[record(1), record(2), record(3)], &[4; 3], &lookup);
    assert_eq!(earlier.len(), 0);

    let mixed = open_test_dbs(&["multidb/ldan", "multidb/ldqn"]);
    let lookup = EarlierQueries::database_lookup(&mixed);
    assert!(lookup.generated);
    let may_hold = |text: &str| database_may_hold(&lookup, &id(text));
    assert!(may_hold("lcl|Query_1") && may_hold("lcl|query_1"));
    assert!(!may_hold("lcl|Query_2"));
    let mut earlier = EarlierQueries::default();
    earlier.keep_batch(0, &[record(1), record(2)], &[4, 4], &lookup);
    assert_eq!(earlier.len(), 1);
    assert_eq!(earlier.record(0).unwrap().0.local_id, "Query_1");
}

/// `EarlierLookup::new` asks once for a run whether a lookup of a generated id `lcl|Query_N` may
/// find a sequence of the database (line RG item X7-2c, round P4b): the version 4 database
/// `of1/bnqid`, which holds `lcl|Query_1`, may; `of1/bnids`, none of whose ids starts with
/// `query_`, may not; the version 5 database `multidb/ldqn` (keys `Query_1` and `QUERY_1`, found
/// from `query_` by their case variants) may; `multidb/ldan` (no accession table) may not; its
/// list with `ldqn`, looked up in the files with the table only, may (`ldqn`'s keys; `ldan`'s file
/// is passed over), and so may the lookup in every file of that list, which fails on `ldan`; a
/// version 4 list of `of1/bnids` and `of1/bnqid`, in either order, may (a volume that may not
/// does not end the loop); lookup files that do not open may. Where it may not, a generated id in any
/// case is not held and a batch of records read without `-parse_deflines` keeps none of them,
/// whatever their number; a record whose letters are no generated id (`Query_01`, `other`), or one
/// with `-parse_deflines` ids, is kept as any id but a generated one.
#[test]
fn earlier_lookup_asks_once_whether_a_generated_id_may_be_found() {
    for (names, generated) in [
        (&["of1/bnqid"][..], true),
        (&["of1/bnids"], false),
        (&["multidb/ldqn"], true),
        (&["multidb/ldan"], false),
        (&["multidb/ldan", "multidb/ldqn"], true),
        (&["of1/bnids", "of1/bnqid"], true),
        (&["of1/bnqid", "of1/bnids"], true),
    ] {
        let db = open_test_dbs(names);
        let lookup = EarlierQueries::database_lookup(&db);
        assert!(lookup.lookup.is_some(), "{names:?}");
        assert_eq!(lookup.generated, generated, "{names:?}");
    }
    let ldan = open_test_dbs(&["multidb/ldan"]);
    let unindexed = EarlierQueries::database_lookup(&ldan);
    assert!(!database_may_hold_generated(&unindexed, "Query_1"));
    let mixed = open_test_dbs(&["multidb/ldan", "multidb/ldqn"]);
    let failing = EarlierLookup::new(mixed.seqid_lookup().ok());
    assert!(failing.generated && database_may_hold_generated(&failing, "Query_2"));
    // Where the answer is "no" the per-id lookups are not made: the lookup in every file of
    // `ldan ldqn` fails on `ldan` and would say "may" (`unwrap_or(true)`).
    let forced = EarlierLookup {
        lookup: mixed.seqid_lookup().ok(),
        generated: false,
    };
    assert!(forced.lookup.is_some());
    assert!(!database_may_hold(&forced, &id("lcl|Query_1")));
    assert!(!database_may_hold_generated(&forced, "Query_1"));
    let unopened = EarlierLookup::new(None);
    assert!(unopened.generated && database_may_hold_generated(&unopened, "Query_9"));

    let bnids = open_test_dbs(&["of1/bnids"]);
    let lookup = EarlierQueries::database_lookup(&bnids);
    for text in ["lcl|Query_1", "lcl|QUERY_2", "lcl|query_3"] {
        assert!(!database_may_hold(&lookup, &id(text)), "{text}");
    }
    assert!(database_may_hold(&lookup, &id("lcl|Query_01")));
    assert!(database_may_hold(&lookup, &id("lcl|other")));
    for local_id in ["Query_1", "QUERY_7", "query_12345678901234567890"] {
        assert!(
            !database_may_hold_generated(&lookup, local_id),
            "{local_id}"
        );
    }
    for local_id in ["Query_01", "Query_", "other"] {
        assert!(database_may_hold_generated(&lookup, local_id), "{local_id}");
    }
    let record = |n: usize| {
        crate::record::FastaRecord::new(format!("Query_{n}"), format!("q{n}").as_bytes(), b"ACGT")
    };
    let mut earlier = EarlierQueries::default();
    let batch: Vec<_> = (1..=50).map(record).collect();
    earlier.keep_batch(0, &batch, &[4; 50], &lookup);
    assert_eq!(earlier.len(), 0);
    let other = crate::record::FastaRecord::new("other".to_owned(), b"o", b"ACGT");
    let believed_record = crate::record::FastaRecord {
        source: Some(Box::new(crate::blastinput::fasta_reader::RecordSource {
            believed: Some(std::sync::Arc::new(believed("gb|ZZ999999.1|"))),
            ..Default::default()
        })),
        ..crate::record::FastaRecord::new("Query_52".to_owned(), b"gb|ZZ999999.1|", b"ACGT")
    };
    earlier.keep_batch(50, &[other, believed_record], &[4, 4], &lookup);
    assert_eq!(earlier.len(), 2);
    assert_eq!(earlier.record(50).unwrap().0.local_id, "other");
    assert_eq!(earlier.record(51).unwrap().0.local_id, "Query_52");
}

/// `database_may_hold` of text, gi, general and local ids other than a generated one (the
/// version 4 database `of1/bnids` holds `gi|424242|gb|AB000001.1|`, `ref|NM_000002.1|`,
/// `lcl|s_mdel_l`, `gnl|tst|s_plus`): each may be held, whether the database holds it or not (no
/// lookup: BLASTN streams no `-parse_deflines` records); and `EarlierQueries::scope_with` of
/// records with `-parse_deflines` ids finds a query by its own id, weakly by its accession without
/// a version (another version finds none), and Several where two records kept have one id.
#[test]
fn earlier_queries_of_text_ids_find_own_weak_and_several() {
    use crate::seqdb::{SeqDb, SeqType};
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1/bnids");
    let db = SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let lookup = EarlierQueries::database_lookup(&db);
    assert!(lookup.lookup.is_some());
    let may_hold = |text: &str| database_may_hold(&lookup, &id(text));
    for text in [
        "gb|AB000001.1|",
        "gb|AB000001|",
        "ref|NM_000002.3|",
        "gi|424242",
        "lcl|S_MDEL_L",
        "gnl|tst|s_plus",
        "gb|ZZ999999.1|",
        "ref|NM_999999.1|",
        "lcl|other",
        "gnl|tst|other",
        "gi|5",
    ] {
        assert!(may_hold(text), "{text}");
    }

    let record = |n: usize, text: &str| crate::record::FastaRecord {
        source: Some(Box::new(crate::blastinput::fasta_reader::RecordSource {
            believed: Some(std::sync::Arc::new(believed(text))),
            ..Default::default()
        })),
        ..crate::record::FastaRecord::new(format!("Query_{n}"), text.as_bytes(), b"ACGT")
    };
    let mut earlier = EarlierQueries::default();
    earlier.keep_batch(
        0,
        &[record(1, "gb|AB000001.1|"), record(2, "gb|ZZ999999.1|")],
        &[4, 4],
        &lookup,
    );
    assert_eq!(earlier.len(), 2);
    let scope = earlier.scope_with(2, &[record(3, "ref|NM_000002.1|")]);
    let own = |text: &str| scope.found(&keys(text));
    let full = |text: &str| scope.found(&crate::seqid::relation::ReportedKeys::of(&id(text), None));
    use crate::seqid::relation::Found;
    assert_eq!(
        own("gb|AB000001.1|"),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    assert_eq!(
        own("ref|NM_000002.1|"),
        Some(Found::Query {
            item: 2,
            weak: false
        })
    );
    assert_eq!(
        own("gb|ZZ999999.1|"),
        Some(Found::Query {
            item: 1,
            weak: false
        })
    );
    assert_eq!(
        full("gb|AB000001|"),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    assert_eq!(full("gb|AB000001.2|"), None);
    // A later batch's record with the id of one kept: the scope finds both.
    earlier.keep_batch(2, &[record(3, "gb|AB000001.1|")], &[4], &lookup);
    assert_eq!(earlier.len(), 3);
    let scope = earlier.scope_with(3, &[]);
    assert_eq!(
        scope.found(&keys("gb|AB000001.1|")),
        Some(Found::Several { weak: false })
    );
}

/// Opens the protein database `name` of `tests/db_search`.
fn open_protein_db(name: &str) -> crate::seqdb::SeqDb {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search")
        .join(name);
    crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
}

/// `EarlierQueries::found` (line RG item X7-2c, decision XT-X7-2c-3; BLASTN's streamed outfmt 5
/// reads a later batch's reported sequence by it): the record kept whose local id is the Seq-align
/// id of the reported sequence, in any letter case (NCBI's scope compares local string ids without
/// case), with its input length; a record not kept (here `Query_2` and `Query_3`, ids that the
/// database `of1/bnqid` does not hold), an id of another type and an id of no record are not
/// found. The numbering is the run's input records across two batches that kept records.
#[test]
fn earlier_queries_find_a_kept_record_by_its_local_id_in_any_letter_case() {
    let bnqid = open_test_dbs(&["of1/bnqid"]);
    let lookup = EarlierQueries::database_lookup(&bnqid);
    let record = |local_id: &str, length: usize| {
        (
            crate::record::FastaRecord::new(local_id, local_id.as_bytes(), b"ACGT"),
            length,
        )
    };
    let mut earlier = EarlierQueries::default();
    // Batch 1 (the run's records 0 and 1): the generated id `Query_1` is held, `Query_2` is not.
    let (first, second) = (record("Query_1", 11), record("Query_2", 12));
    earlier.keep_batch(0, &[first.0, second.0], &[first.1, second.1], &lookup);
    // Batch 2 (records 2 and 3): `Query_3` is not held; a record whose id is no generated one is
    // kept as any id.
    let (third, fourth) = (record("Query_3", 13), record("other_rec", 14));
    earlier.keep_batch(2, &[third.0, fourth.0], &[third.1, fourth.1], &lookup);
    assert_eq!(earlier.len(), 2);
    assert!(earlier.record(0).is_some() && earlier.record(3).is_some());
    assert!(earlier.record(1).is_none() && earlier.record(2).is_none());
    let found = |text: &str| {
        earlier
            .found(&subject(text))
            .map(|(record, length)| (record.local_id.clone(), length))
    };
    for text in ["lcl|Query_1", "lcl|QUERY_1", "lcl|query_1", "lcl|qUeRy_1"] {
        assert_eq!(found(text), Some(("Query_1".to_owned(), 11)), "{text}");
    }
    for text in ["lcl|other_rec", "lcl|OTHER_REC"] {
        assert_eq!(found(text), Some(("other_rec".to_owned(), 14)), "{text}");
    }
    // Not kept, no record, not a local id.
    for text in [
        "lcl|Query_2",
        "lcl|QUERY_3",
        "lcl|Query_4",
        "lcl|Query_01",
        "gb|AAQ00001.1|",
        "gnl|db|Query_1",
    ] {
        assert_eq!(found(text), None, "{text}");
    }
    // A local number id is no string id.
    assert_eq!(found("lcl|1"), None);
}

/// `SpanHolders::read` (the holders of a span, read on across batches by the calls of outfmt 5's
/// scope of a run): a holder found by a weak key (`gb|AAQ00001|` for `gb|AAQ00001.1|`); a query
/// that a call has not read is not found; a later batch's holder with an id that an earlier one
/// holds makes the find `Several`, which was a single holder before.
#[test]
fn span_holders_read_weak_holders_and_a_several_that_a_later_batch_adds() {
    use crate::seqid::relation::Found;
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 12),
        (believed("gb|AAQ00001.1|"), &b"three"[..], 14),
    ];
    let upto = |end: usize| {
        let all = records(&queries);
        move |h: usize| all(h).filter(|_| h < end)
    };
    let weak = |text: &str| crate::seqid::relation::ReportedKeys::of(&id(text), None);
    let mut holders = SpanHolders::new(0);
    // The first batch (query 0): its own id and the weak form of it; the second query not yet.
    let read = holders.read(0..usize::MAX, (&upto(1), None));
    assert_eq!(read.next, 1);
    assert_eq!(
        read.index.found(&keys("gb|AAQ00001.1|")),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    assert_eq!(
        read.index.found(&weak("gb|AAQ00001|")),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
    assert_eq!(read.index.found(&keys("gb|AAQ00002.1|")), None);
    // The second batch's call reads on from the second query, the first is not read again.
    let read = holders.read(0..usize::MAX, (&upto(2), None));
    assert_eq!(read.next, 2);
    assert_eq!(
        read.index.found(&keys("gb|AAQ00002.1|")),
        Some(Found::Query {
            item: 1,
            weak: false
        })
    );
    assert_eq!(
        read.index.found(&keys("gb|AAQ00001.1|")),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    // A third batch adds a second holder of the first id: Several, own and weak.
    let read = holders.read(0..usize::MAX, (&upto(3), None));
    assert_eq!(read.next, 3);
    assert_eq!(
        read.index.found(&keys("gb|AAQ00001.1|")),
        Some(Found::Several { weak: false })
    );
    assert!(matches!(
        read.index.found(&weak("gb|AAQ00001|")),
        Some(Found::Several { .. })
    ));
    assert_eq!(
        read.index.found(&keys("gb|AAQ00002.1|")),
        Some(Found::Query {
            item: 1,
            weak: false
        })
    );
    // A span that starts at a later query reads from there: the first two are no holders. The
    // index numbers the span's records by place (the third query's is 0).
    let mut later = SpanHolders::new(2);
    let read = later.read(2..usize::MAX, (&upto(3), None));
    assert_eq!(read.next, 3);
    assert_eq!(
        read.index.found(&keys("gb|AAQ00001.1|")),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    assert_eq!(read.holder(0), 2);
    assert_eq!(read.index.found(&keys("gb|AAQ00002.1|")), None);
}

/// A dropped query whose id the database holds with another version state alone
/// (`found_dropped_query`, line RG item X7-2c): the loader resolves the unversioned
/// `ref|NP_100001|` to the versioned record `ref|NP_100001.1|` of `multidb/pP`, which is then its
/// find, as for the exact id; another version is no find. (A query of the scope's batch is found
/// weakly before the database, `a_dropped_query_is_found_in_the_first_database_that_holds_its_id_alone`.)
#[test]
fn a_dropped_query_is_found_in_the_database_by_a_weak_id() {
    let db = open_protein_db("multidb/pP");
    let lookup = db.seqid_lookup().ok();
    let found = |text: &str, batches: usize| {
        let databases = [ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &db,
            lookup: lookup.as_ref(),
            indexed: None,
        }];
        found_dropped_query(&id(text), None, &databases, batches, "PSIBLAST")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string())
    };
    assert_eq!(
        found("ref|NP_100001.1|", 1),
        Ok(Some(DroppedLoad::Find(0, 1)))
    );
    for batches in [1, 3] {
        assert_eq!(
            found("ref|NP_100001|", batches),
            Ok(Some(DroppedLoad::Find(0, 1)))
        );
        assert_eq!(found("ref|NP_100001.2|", batches), Ok(None));
    }
}

/// A dropped query whose Seq-id is a `pir` accession alone of up to 4 letters then digits
/// (`found_dropped_query`, line RG-KB item 12i-c): `x_GetOid` keeps the sequence of `kb12ic/aA`
/// (`lcl|AB12|gb||AB12 ^A pir|AB12`), whose Bioseq is that of its local form's line, which holds
/// the name alone (`gb||AB12`): NCBI's scope takes it for the id or not by the rest of the run's
/// handles (`LoadedFind::Unsure`), so LOSAT refuses the query (`Unsure::KeptFind`), with one batch
/// or several, in the words of every refusal of that answer (`UNSURE_FIND`). `kb12ic/aB`
/// (`pir|AB12` alone) gives its sequence for the id.
#[test]
fn a_dropped_query_whose_kept_bioseq_the_run_decides_is_refused() {
    let name_alone = open_protein_db("kb12ic/aA");
    let lookup = name_alone.seqid_lookup().unwrap();
    let databases = [ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &name_alone,
        lookup: Some(&lookup),
        indexed: None,
    }];
    for several_batches in [false, true] {
        assert_eq!(
            databases[0]
                .serves(&id("pir|AB12|"), LoaderLoads::of_batches(several_batches))
                .unwrap(),
            Served::Unsure(Unsure::KeptFind(0))
        );
    }
    for batches in [1, 3] {
        let refusal = found_dropped_query(&id("pir|AB12|"), None, &databases, batches, "psiblast")
            .unwrap_err()
            .to_string();
        let words = format!(
            "the query pir|AB12| has the Seq-id of the database sequence 0, {}: ",
            crate::seqid::relation::UNSURE_FIND
        );
        assert!(refusal.starts_with(&words), "{refusal}");
        assert!(
            refusal.ends_with("not supported by LOSAT's psiblast"),
            "{refusal}"
        );
    }
    let own = open_protein_db("kb12ic/aB");
    let lookup = own.seqid_lookup().unwrap();
    let databases = [ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &own,
        lookup: Some(&lookup),
        indexed: None,
    }];
    assert_eq!(
        found_dropped_query(&id("pir|AB12|"), None, &databases, 1, "psiblast")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string()),
        Ok(Some(DroppedLoad::Find(0, 0)))
    );
}

/// A dropped query whose id a database sequence holds in another letter case alone
/// (`found_dropped_query` with `batches`, line RG item X7-2c, round fixF12): with one searched
/// batch the query is not found (`Ok(None)`: the report shows it by its Seq-loc id, the catch's
/// `Hit`, `DroppedReport::hit`); with several NCBI's scope can take the two ids for one once
/// another batch has loaded that sequence (and then shows it for the query; where only the
/// query's own batch loads it, as in row `q2_mut_then_c`, NCBI shows the caught form), and LOSAT
/// refuses it in either case (`Unsure::OtherBatch`). `tests/db_search/ids/pshare_v5` holds `lcl|abc`
/// (OID 4) and `lcl|ABC` (OID 5); the same with `multidb/pU` (no accession table) in a list
/// asks the files with the table (`ScopeDatabase::indexed`).
#[test]
fn a_dropped_query_that_a_case_variant_holds_is_refused_in_a_run_of_several_batches() {
    let refusal_words = [
        ", which holds the id or one that the search takes as the same id, such as one that \
         differs from it in letter case alone or the same accession under GenBank, EMBL or DDBJ, \
         in a run of",
        "query batches",
    ];
    let shared = open_protein_db("ids/pshare_v5");
    let lookup = shared.seqid_lookup().unwrap();
    let found = |text: &str, batches: usize| {
        let databases = [ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &shared,
            lookup: Some(&lookup),
            indexed: None,
        }];
        found_dropped_query(&id(text), None, &databases, batches, "PSIBLAST")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string())
    };
    // `lcl|Abc`: held as `lcl|abc` and `lcl|ABC`, neither exactly.
    assert_eq!(found("lcl|Abc", 1), Ok(None));
    for batches in [2, 5] {
        let refusal = found("lcl|Abc", batches).unwrap_err();
        assert!(
            refusal.starts_with("the query lcl|Abc has the Seq-id of the database sequence ")
                && refusal_words.iter().all(|words| refusal.contains(words))
                && refusal.contains(&format!("in a run of {batches} query batches")),
            "{refusal}"
        );
        // An id that no sequence holds in any case is not found in either run.
        assert_eq!(found("lcl|zzz", batches), Ok(None));
    }
    // The same through the files with the accession table of a list where NCBI's lookup throws
    // (`pU` has no accession table): the case variant is found there, and an id that the files
    // with the table hold exactly is refused whatever the number of batches.
    let mixed = open_protein_db_list(&["ids/pshare_v5", "multidb/pU"]);
    let lookup = mixed.seqid_lookup().ok();
    let indexed = mixed
        .seqid_lookup()
        .ok()
        .map(crate::seqdb::lookup::SeqidLookup::in_indexed_files);
    let in_list = |text: &str, batches: usize| {
        let databases = [ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &mixed,
            lookup: lookup.as_ref(),
            indexed: indexed.as_ref(),
        }];
        found_dropped_query(&id(text), None, &databases, batches, "PSIBLAST")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string())
    };
    assert_eq!(in_list("lcl|Abc", 1), Ok(None));
    let refusal = in_list("lcl|Abc", 2).unwrap_err();
    assert!(
        refusal_words.iter().all(|words| refusal.contains(words)),
        "{refusal}"
    );
    assert_eq!(in_list("lcl|zzz", 2), Ok(None));
    let exact = in_list("lcl|abc", 1).unwrap_err();
    assert!(
        exact.contains("lookup of the id fails on a database without the accession table"),
        "{exact}"
    );
}

/// Opens the protein databases `names` of `tests/db_search` as one list.
fn open_protein_db_list(names: &[&str]) -> crate::seqdb::SeqDb {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let list: Vec<String> = names
        .iter()
        .map(|name| dir.join(name).to_str().unwrap().to_owned())
        .collect();
    crate::seqdb::SeqDb::open(&list.join(" "), crate::seqdb::SeqType::Protein).unwrap()
}

/// `-db`'s [`ScopeDatabase`] of `db` without its lookups, for `DroppedFind::read`.
fn db_database(db: &crate::seqdb::SeqDb) -> ScopeDatabase<'_, '_> {
    ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: db,
        lookup: None,
        indexed: None,
    }
}

/// `ScopeDatabase::serves` of ids that several sequences hold, and where LOSAT cannot decide (line
/// RG item X7-2c, round fixF12: deltablast's `-show_domain_hits` asks the domain database for the
/// Seq-align id of each reported sequence). An id that another sequence holds too, exactly or in
/// another letter case (`lcl|555`, `lcl|abc`, `lcl|ABC` of `ids/pshare_v5`), is the lookup's
/// first OID, which `x_GetOid` keeps (review 36 of line RG item X7-2c, m1); in a run of several
/// query batches (`several_batches`) LOSAT is unsure of it (`Unsure::OtherBatch` of the other
/// holder), as of an id that differs in letter case alone from the id of a sequence (`lcl|Abc`).
/// An accession such as `gb|fff00032.1|`, which the database holds as `gb|FFF00032.1|`, is found
/// by the lookup itself and kept, as the loader compares accessions in any letter case; one that
/// no sequence holds is served by none. A lookup that throws for the lack of the accession table
/// answers from its files with the table (`indexed`), and is unsure where there is none, as where
/// the lookup fails or the lookup files do not open.
#[test]
fn a_scope_database_serves_the_first_holder_and_is_unsure_of_other_batches_holders() {
    let shared = open_protein_db("ids/pshare_v5");
    let lookup = shared.seqid_lookup().unwrap();
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: Some(&lookup),
        indexed: None,
    };
    let serves = |database: &ScopeDatabase<'_, '_>, text: &str, several_batches: bool| {
        database
            .serves(&id(text), LoaderLoads::of_batches(several_batches))
            .unwrap()
    };
    for (text, first, other) in [("lcl|555", 0, 1), ("lcl|abc", 4, 5), ("lcl|ABC", 4, 5)] {
        assert_eq!(
            serves(&database, text, false),
            Served::Kept(first),
            "{text}"
        );
        assert_eq!(
            serves(&database, text, true),
            Served::Unsure(Unsure::OtherBatch(other)),
            "{text}"
        );
    }
    for several_batches in [false, true] {
        for text in ["gb|FFF00032.1|", "gb|fff00032.1|"] {
            assert_eq!(
                serves(&database, text, several_batches),
                Served::Kept(3),
                "{text}"
            );
        }
        for text in ["lcl|zzz", "lcl|5555", "gb|FFF00099.1|"] {
            assert_eq!(
                serves(&database, text, several_batches),
                Served::Nothing,
                "{text}"
            );
        }
    }
    assert!(matches!(
        serves(&database, "lcl|Abc", true),
        Served::Unsure(Unsure::OtherBatch(4 | 5))
    ));
    assert_eq!(serves(&database, "lcl|Abc", false), Served::Nothing);
    // A list whose lookup throws (`pU` has no accession table): `pP`'s files answer.
    let mixed = open_protein_db_list(&["multidb/pP", "multidb/pU"]);
    let lookup = mixed.seqid_lookup().unwrap();
    assert!(lookup.seqid_to_oid(&id("ref|NP_100001.1|")).is_err());
    let indexed = mixed
        .seqid_lookup()
        .ok()
        .map(crate::seqdb::lookup::SeqidLookup::in_indexed_files);
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &mixed,
        lookup: Some(&lookup),
        indexed: indexed.as_ref(),
    };
    for text in ["ref|NP_100001.1|", "ref|np_100001.1|"] {
        assert_eq!(
            serves(&database, text, true),
            Served::Unsure(Unsure::Unindexed(1)),
            "{text}"
        );
    }
    assert_eq!(serves(&database, "ref|NP_999999.1|", true), Served::Nothing);
    // No files with the table: nothing is known. The same for lookup files that do not open.
    let database = ScopeDatabase {
        indexed: None,
        ..database
    };
    assert_eq!(
        serves(&database, "ref|NP_999999.1|", true),
        Served::Unsure(Unsure::LookupFails)
    );
    let database = ScopeDatabase {
        lookup: None,
        ..database
    };
    assert_eq!(
        serves(&database, "lcl|zzz", false),
        Served::Unsure(Unsure::LookupFails)
    );
}

/// After the search, the sequences that the dropped query's batch loaded (review 37 of line RG
/// item X7-2c, F1): `x_GetOid` answers the ids that a load registered before its lookup, so a
/// loaded sequence of `ids/pshare_v5` other than the one the loader served that holds an id of the
/// query's handle (`lcl|555` at OID 1, where the lookup gives OID 0; `lcl|Abc`, which differs from
/// OID 4's `lcl|abc` in letter case alone) refuses the query (`Unsure::Loaded`), as one that the
/// loader served nothing for (`lcl|555` at OID 0); no load, the served sequence alone, or a
/// sequence that holds no id of the handle (OID 3, `gb|FFF00032.1|`) keeps the first-OID rule.
/// Several queries are checked in one walk of the loads, the first of them that a load holds
/// coming first.
#[test]
fn a_scope_database_is_unsure_of_a_loaded_holder_other_than_the_served_one() {
    let shared = open_protein_db("ids/pshare_v5");
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: None,
        indexed: None,
    };
    let loaded = |text: &str, served: Option<u32>, oids: &[u32]| {
        database
            .loaded_holder(&[(&id(text), served)], oids.iter().copied())
            .unwrap()
            .map(|(query, unsure)| {
                assert_eq!(query, 0);
                unsure
            })
    };
    for oids in [&[][..], &[0], &[0, 3], &[3, 0]] {
        assert_eq!(loaded("lcl|555", Some(0), oids), None, "{oids:?}");
    }
    assert_eq!(
        loaded("lcl|555", Some(0), &[3, 0, 1]),
        Some(Unsure::Loaded(1))
    );
    assert_eq!(loaded("lcl|555", None, &[3, 0]), Some(Unsure::Loaded(0)));
    assert_eq!(loaded("lcl|Abc", None, &[3, 4]), Some(Unsure::Loaded(4)));
    assert_eq!(loaded("lcl|zzz", None, &[0, 1, 3, 4, 5]), None);
    // The loader's `m_Ids` keys whole handles: an accession in another letter case is one handle,
    // an unversioned or another version (which NCBI's scope matches weakly) is not.
    assert_eq!(
        loaded("gb|fff00032.1|", None, &[3]),
        Some(Unsure::Loaded(3))
    );
    for text in ["gb|FFF00032|", "gb|FFF00032.2|"] {
        assert_eq!(loaded(text, None, &[0, 1, 3, 4, 5]), None, "{text}");
    }
    // A generated id (`lcl|Query_1` of a query read without `-parse_deflines`) is a local id as
    // any other (`x7r/domqid`: OID 0 `lcl|Query_1`, 1 `lcl|myprof`, 2 `lcl|Query_2`).
    let domqid = open_protein_db("x7r/domqid");
    let generated = ScopeDatabase {
        seqdb: &domqid,
        ..database
    };
    assert_eq!(
        generated
            .loaded_holder(&[(&id("lcl|Query_1"), None)], [1, 2, 0])
            .unwrap(),
        Some((0, Unsure::Loaded(0)))
    );
    assert_eq!(
        generated
            .loaded_holder(&[(&id("lcl|Query_3"), None)], [0, 1, 2])
            .unwrap(),
        None
    );
    // Several queries in one walk (review 38 of X7-2c, A3): the first query (in their order)
    // that a loaded sequence holds, with its first holder, even where a later query's holder
    // comes earlier among the loads (`lcl|555` held by OID 1 before `lcl|Abc` by OID 4).
    let (zzz, abc, own) = (id("lcl|zzz"), id("lcl|Abc"), id("lcl|555"));
    let queries = [(&zzz, None), (&abc, None), (&own, Some(0))];
    assert_eq!(
        database.loaded_holder(&queries, [3, 0, 1, 4]).unwrap(),
        Some((1, Unsure::Loaded(4)))
    );
    assert_eq!(
        database.loaded_holder(&queries, [3, 0, 1]).unwrap(),
        Some((2, Unsure::Loaded(1)))
    );
    assert_eq!(database.loaded_holder(&queries, [3, 0]).unwrap(), None);
    // Once a query is found, a later query that a later load holds does not take its place.
    assert_eq!(
        database.loaded_holder(&queries[1..], [4, 1]).unwrap(),
        Some((0, Unsure::Loaded(4)))
    );
    assert_eq!(database.loaded_holder(&[], [0, 1, 3, 4]).unwrap(), None);
}

/// A dropped query's Seq-id against the sequences of `-db` that its batch loads, checked once at
/// the end of the batch (`DroppedQueries::refuse_batch_loads`, review 38 of line RG item X7-2c, A1
/// and A3; `ids/pshare_v5`: `lcl|555` at OIDs 0 and 1, `gb|FFF00032.1|` at OID 3): a batch of
/// two queries (deltablast's one call for each) where the first query's Seq-id is served OID 0
/// and only the second query's call loads OID 1, which holds the first query's id, refuses the
/// first query at the batch's end, as NCBI, whose one prefetch of the batch comes before the
/// first query's report, can show OID 1 for it; no call before the end refuses, the end empties
/// the batch's loads, a batch without a query that asks `-db` makes no loads and reads nothing,
/// and the run's record of `-db`'s loads is read in a run of one batch alone.
#[test]
fn a_batch_s_dropped_queries_are_checked_once_against_every_call_s_loads() {
    let shared = open_protein_db("ids/pshare_v5");
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: None,
        indexed: None,
    };
    let refusal = |result: anyhow::Result<()>| result.unwrap_err().to_string();
    let expected = "the query lcl|555 has the Seq-id of the database sequence 1, which holds the \
                    id or one that the search takes as the same id, such as one that differs \
                    from it in letter case alone or the same accession under GenBank, EMBL or \
                    DDBJ, and which the query's batch loads for its reports (NCBI BLAST+'s data \
                    loader gives a sequence that it has loaded for each id that it holds, \
                    before its lookup): NCBI BLAST+ makes the XML2 and JSON reports (outfmt 13 \
                    to 16) of psiblast's and deltablast's FASTA queries against a database after \
                    it drops the query from its scope, and can show that database sequence for \
                    the query; this is not supported by LOSAT's deltablast";
    let batch = |one_batch: bool| {
        let dropped = DroppedQueries::default();
        dropped.set(
            vec![
                (0, DroppedQuery::new(&id("lcl|555"), None, Some(Some(0)))),
                (1, DroppedQuery::new(&id("lcl|zz"), None, Some(None))),
                // A query that the domain database served asks `-db` nothing.
                (2, DroppedQuery::new(&id("lcl|555"), None, None)),
            ],
            one_batch,
        );
        dropped
    };
    let unread = || -> Vec<u32> { unreachable!("no loads are made or read") };
    let dropped = batch(true);
    assert!(dropped.asks_database(0..2));
    assert!(!dropped.asks_database(2..3));
    // The first query's call loads its served sequence alone, the second's OID 1.
    assert!(dropped
        .refuse_batch_loads(
            0..2,
            || vec![0],
            false,
            &database,
            None,
            unread,
            "deltablast"
        )
        .is_ok());
    assert!(dropped
        .refuse_batch_loads(
            0..2,
            || vec![1],
            false,
            &database,
            None,
            unread,
            "deltablast"
        )
        .is_ok());
    assert_eq!(
        refusal(dropped.refuse_batch_loads(
            0..2,
            Vec::new,
            true,
            &database,
            None,
            Vec::new,
            "deltablast"
        )),
        expected
    );
    // The end emptied the batch's loads.
    assert!(dropped
        .refuse_batch_loads(
            0..2,
            Vec::new,
            true,
            &database,
            None,
            Vec::new,
            "deltablast"
        )
        .is_ok());
    // A batch whose dropped queries ask `-db` nothing makes no loads and reads no record.
    for ends_batch in [false, true] {
        assert!(dropped
            .refuse_batch_loads(
                2..3,
                unread,
                ends_batch,
                &database,
                None,
                unread,
                "deltablast"
            )
            .is_ok());
    }
    // A call that holds the batch whole ends it; in a run of one batch the run's record of
    // `-db`'s loads (the calls before) holds the holder too.
    assert_eq!(
        refusal(dropped.refuse_batch_loads(
            0..2,
            || vec![0, 1],
            true,
            &database,
            None,
            Vec::new,
            "deltablast"
        )),
        expected
    );
    assert_eq!(
        refusal(dropped.refuse_batch_loads(
            0..2,
            || vec![0, 3],
            true,
            &database,
            None,
            || vec![1],
            "deltablast"
        )),
        expected
    );
    assert!(dropped
        .refuse_batch_loads(
            0..2,
            || vec![0, 3],
            true,
            &database,
            None,
            || vec![0, 3],
            "deltablast"
        )
        .is_ok());
    // In a run of several batches the check before the search refused every other holder, and
    // the record, which grows with each batch, is not read.
    let several = batch(false);
    assert!(several
        .refuse_batch_loads(
            0..2,
            || vec![0, 3],
            true,
            &database,
            None,
            unread,
            "deltablast"
        )
        .is_ok());
    assert_eq!(
        refusal(several.refuse_batch_loads(
            0..2,
            || vec![3, 1],
            true,
            &database,
            None,
            unread,
            "deltablast"
        )),
        expected
    );
}

/// deltablast's domain database with `-show_domain_hits` (review 37 of line RG item X7-2c, F1d):
/// in a run of one batch the domain loader's loads, whose `m_Ids` the scope asks first, wait for
/// the end of the batch as `-db`'s do (`LoaderLoads::Domain` answers as `LoaderLoads::AfterSearch`:
/// the first-OID rule, with the domain loader's answer, `DomainAsk`), where the run refuses the
/// query only if a sequence that the domain loader loads, other than the one that it gives for
/// the query, holds an id of the query's handle (`DroppedQueries::refuse_batch_loads`,
/// `Unsure::DomainLoaded`; `ids/pshare_v5` as the domain database: `lcl|555` at OIDs 0 and 1,
/// `lcl|Abc` against OID 4's `lcl|abc` and OID 5's `lcl|ABC`); a run of several batches keeps
/// `Unsure::OtherBatch` before the search, and a sequence that holds no id of the handle keeps
/// the first-OID rule. `-db` with a domain database in the scope is unsure before the search
/// (`LoaderLoads::DomainReports`, `Unsure::DomainReports`: the domain reports' loads of `-db`,
/// which no record holds; `x7r/domqid` as the domain database serves neither id).
#[test]
fn a_domain_database_waits_for_the_end_of_a_run_of_one_batch() {
    let shared = open_protein_db("ids/pshare_v5");
    let lookup = shared.seqid_lookup().unwrap();
    let domain = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: Some(&lookup),
        indexed: None,
    };
    let serves = |text: &str, loads| domain.serves(&id(text), loads).unwrap();
    assert_eq!(serves("lcl|555", LoaderLoads::AfterSearch), Served::Kept(0));
    assert_eq!(serves("lcl|555", LoaderLoads::Domain), Served::Kept(0));
    assert_eq!(
        serves("lcl|555", LoaderLoads::OtherBatches),
        Served::Unsure(Unsure::OtherBatch(1))
    );
    assert_eq!(serves("lcl|Abc", LoaderLoads::Domain), Served::Nothing);
    assert!(matches!(
        serves("lcl|Abc", LoaderLoads::OtherBatches),
        Served::Unsure(Unsure::OtherBatch(4 | 5))
    ));
    for text in ["gb|FFF00032.1|", "gb|fff00032.1|"] {
        assert_eq!(serves(text, LoaderLoads::Domain), Served::Kept(3), "{text}");
    }
    assert_eq!(serves("lcl|zzz", LoaderLoads::Domain), Served::Nothing);
    // `found_dropped_query`: the domain database, then `-db` (the last of the scope's databases).
    let main = || ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: Some(&lookup),
        indexed: None,
    };
    let checked = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &shared,
        lookup: None,
        indexed: None,
    };
    let (found, ask) =
        found_dropped_query(&id("lcl|555"), None, &[domain, main()], 1, "deltablast").unwrap();
    assert_eq!(found, Some(DroppedLoad::Find(0, 0)));
    assert_eq!(
        ask,
        Some(DomainAsk {
            given: Some(0),
            loaded: Some(0)
        })
    );
    // The end of the batch: the domain loader's load of OID 1, which holds `lcl|555`, refuses
    // the query; its load of OID 0, the one that it gives for the query, does not.
    let unread = || -> Vec<u32> { unreachable!("the query asks `-db` nothing") };
    let ends_batch = |loads: Vec<u32>, one_batch: bool| {
        let dropped = DroppedQueries::default();
        dropped.set(
            vec![(
                0,
                DroppedQuery::new(&id("lcl|555"), None, None).with_domain(ask),
            )],
            one_batch,
        );
        dropped.note_domain_loads(loads);
        dropped.refuse_batch_loads(
            0..1,
            unread,
            true,
            &main(),
            Some(&checked),
            unread,
            "deltablast",
        )
    };
    assert!(ends_batch(vec![0], true).is_ok());
    assert!(ends_batch(Vec::new(), true).is_ok());
    // Not recorded in a run of several batches, whose check before the search refuses.
    assert!(ends_batch(vec![1], false).is_ok());
    let refusal = ends_batch(vec![0, 1], true).unwrap_err().to_string();
    assert_eq!(
        refusal,
        "the query lcl|555 has the Seq-id of the domain database (-rpsdb) sequence 1, which holds \
         the id or one that the search takes as the same id, such as one that differs from it in \
         letter case alone or the same accession under GenBank, EMBL or DDBJ (NCBI BLAST+'s \
         scope asks the domain database's data loader first, which gives a sequence that the run's domain \
         reports have loaded for each id that it holds, before its lookup): NCBI BLAST+ makes \
         the XML2 and JSON reports (outfmt 13 to 16) of psiblast's and deltablast's FASTA \
         queries against a database after it drops the query from its scope, and can show that \
         domain database (-rpsdb) sequence for the query; this is not supported by LOSAT's \
         deltablast"
    );
    assert_eq!(
        found_dropped_query(&id("lcl|555"), None, &[main()], 1, "deltablast")
            .unwrap()
            .0,
        Some(DroppedLoad::Find(0, 0))
    );
    assert!(
        found_dropped_query(&id("lcl|555"), None, &[main()], 2, "deltablast")
            .unwrap_err()
            .to_string()
            .contains("in a run of 2 query batches")
    );
    assert_eq!(
        main()
            .serves(&id("lcl|555"), LoaderLoads::DomainReports)
            .unwrap(),
        Served::Unsure(Unsure::DomainReports(1))
    );
    let domqid = open_protein_db("x7r/domqid");
    let domqid_lookup = domqid.seqid_lookup().unwrap();
    let no_holder = || ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &domqid,
        lookup: Some(&domqid_lookup),
        indexed: None,
    };
    assert_eq!(
        found_dropped_query(
            &id("lcl|555"),
            None,
            &[no_holder(), main()],
            1,
            "deltablast"
        )
        .unwrap_err()
        .to_string(),
        "the query lcl|555 has the Seq-id of the database sequence 1, which holds the id or one \
         that the search takes as the same id, such as one that differs from it in letter case \
         alone or the same accession under GenBank, EMBL or DDBJ (NCBI BLAST+'s data loader \
         gives a sequence that it has loaded for each id that it holds, before its lookup, and the run's domain \
         reports load one for each of their Seq-align ids that the domain database's data \
         loader does not give): NCBI BLAST+ makes the XML2 and JSON reports (outfmt 13 to 16) \
         of psiblast's and deltablast's FASTA queries against a database after it drops the \
         query from its scope, and can show that database sequence for the query; this is not \
         supported by LOSAT's deltablast"
    );
    assert_eq!(
        found_dropped_query(
            &id("gb|FFF00032.1|"),
            None,
            &[no_holder(), main()],
            1,
            "deltablast"
        )
        .unwrap()
        .0,
        Some(DroppedLoad::Find(1, 3))
    );
}

/// The data loader's rule (`ScopeDatabase::serves`, `x_GetOid`: one of the ids of the sequence
/// that the lookup gives compares equal to the id; review 35 of line RG item X7-2c, B1, M1, M2):
/// `dlz/pq` holds `lcl|AB000001` (OID 1) and `dlz/wdom2` holds `gb|AB000001.1|` (OID 1). The
/// lookup of `gb|AB000001|` in `pq` and of `lcl|AB000001` in `wdom2` gives that sequence by its
/// accession, which the loader does not keep: it serves nothing, and the scope asks its next
/// loader. So the dropped query `gb|AB000001|` is no find of `pq` (B1, cells `gbq.pd.f15` and
/// `gbq.ps.pd.f15`: NCBI writes the query as one not found), the dropped query `lcl|AB000001` is
/// `-db`'s find past the domain database (M1, cell `ab.pd.f15`: NCBI shows `-db`'s
/// `lcl|AB000001`), and a reported `lcl|AB000001` is `-db`'s past the domain database in the
/// report of a dropped query (M2, cell `ab2.pd.f15`); the domain database's `gb|AB000001.1|` is
/// its own find and the domain database's answer.
#[test]
fn a_scope_database_serves_only_what_its_loader_keeps() {
    let main_db = open_protein_db("dlz/pq");
    let domain_db = open_protein_db("dlz/wdom2");
    let main_lookup = main_db.seqid_lookup().unwrap();
    let domain_lookup = domain_db.seqid_lookup().unwrap();
    assert_eq!(
        main_lookup.seqid_to_oid(&id("gb|AB000001|")).unwrap(),
        Some(1)
    );
    assert_eq!(
        domain_lookup.seqid_to_oid(&id("lcl|AB000001")).unwrap(),
        Some(1)
    );
    let main = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &main_db,
        lookup: Some(&main_lookup),
        indexed: None,
    };
    let domain = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &domain_db,
        lookup: Some(&domain_lookup),
        indexed: None,
    };
    for several_batches in [false, true] {
        let serves = |database: &ScopeDatabase<'_, '_>, text: &str| {
            database
                .serves(&id(text), LoaderLoads::of_batches(several_batches))
                .unwrap()
        };
        assert_eq!(serves(&main, "lcl|AB000001"), Served::Kept(1));
        assert_eq!(serves(&main, "gb|AB000001|"), Served::Nothing);
        assert_eq!(serves(&domain, "gb|AB000001.1|"), Served::Kept(1));
        assert_eq!(serves(&domain, "lcl|AB000001"), Served::Nothing);
    }
    let found = |databases: &[ScopeDatabase<'_, '_>], text: &str| {
        found_dropped_query(&id(text), None, databases, 1, "DELTABLAST")
            .map(|(load, _)| load)
            .map_err(|error| error.to_string())
    };
    assert_eq!(found(std::slice::from_ref(&main), "gb|AB000001|"), Ok(None));
    let both = [domain, main];
    assert_eq!(
        found(&both, "lcl|AB000001"),
        Ok(Some(DroppedLoad::Find(1, 1)))
    );
    assert_eq!(
        found(&both, "gb|AB000001.1|"),
        Ok(Some(DroppedLoad::Find(0, 1)))
    );
    let find = DroppedFind::read(&both[1], 1, &id("lcl|AB000001"), "DELTABLAST").unwrap();
    assert_eq!(
        (&find.id[..], &find.title[..]),
        (&b"AB000001"[..], &b"main local ab"[..])
    );
    let find = DroppedFind::read(&both[0], 1, &id("gb|AB000001.1|"), "DELTABLAST").unwrap();
    assert_eq!(
        (&find.id[..], &find.title[..]),
        (&b"AB000001.1"[..], &b"dom gb one"[..])
    );
    let report = DroppedReport {
        domain: Some(ReportDomain {
            database: &both[0],
            several_batches: false,
        }),
        ..DroppedReport::default()
    };
    assert_eq!(report.hit(&subject("lcl|AB000001")), DroppedHit::Database);
    assert_eq!(report.hit(&subject("gb|AB000001.1|")), DroppedHit::Domain);
}

/// `ScopeDatabase::serves` where the loader's read of the header that its lookup gives posts
/// NCBI's warning of a UTF8String (`Unsure::Utf8`, `common::database::LoaderOid::HeaderUtf8`;
/// review 36 of line RG item X7-2c, B1, cells `u1.gb.f15` and `u2.lcl.f15`): `dlz/u8dom` is
/// `x7r/domqid` whose first header (OID 0, `lcl|Query_1`) holds its title as a UTF8String. The
/// lookup of `lcl|Query_1` (which `x_GetOid` keeps) and of `gb|Query_1|` (which it does not keep:
/// `domqid` serves nothing for it) gives that sequence, whose read posts the warning either way:
/// unsure while the run has posted it by neither database of the scope; once either has, the
/// answers are `domqid`'s. OID 1 (`lcl|myprof`) holds no UTF8String. The dropped query's find
/// and the domain answer for a reported sequence refuse it, naming the sequence.
#[test]
fn a_scope_database_is_unsure_where_the_header_read_posts_the_utf8_warning() {
    let plain_db = open_protein_db("x7r/domqid");
    let plain_lookup = plain_db.seqid_lookup().unwrap();
    let plain = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &plain_db,
        lookup: Some(&plain_lookup),
        indexed: None,
    };
    let utf8_db = open_protein_db("dlz/u8dom");
    let utf8_lookup = utf8_db.seqid_lookup().unwrap();
    let utf8 = ScopeDatabase {
        seqdb: &utf8_db,
        lookup: Some(&utf8_lookup),
        ..plain
    };
    let serves = |database: &ScopeDatabase<'_, '_>, text: &str, several_batches: bool| {
        database
            .serves(&id(text), LoaderLoads::of_batches(several_batches))
            .unwrap()
    };
    for several_batches in [false, true] {
        assert_eq!(
            serves(&plain, "lcl|Query_1", several_batches),
            Served::Kept(0)
        );
        assert_eq!(
            serves(&plain, "gb|Query_1|", several_batches),
            Served::Nothing
        );
        for text in ["lcl|Query_1", "gb|Query_1|"] {
            assert_eq!(
                serves(&utf8, text, several_batches),
                Served::Unsure(Unsure::Utf8(crate::seqdb::VolumeRecord::of_one_volume(0))),
                "{text}"
            );
        }
        assert_eq!(
            serves(&utf8, "lcl|myprof", several_batches),
            Served::Kept(1)
        );
    }
    // The run has posted the warning by the scope's other database, whose state this one shares
    // (`SeqDb::share_utf8_post_of`), or by this one.
    let posted_db = open_protein_db("x7r/domqid");
    assert!(posted_db.take_utf8_post());
    let mut shared_db = open_protein_db("dlz/u8dom");
    shared_db.share_utf8_post_of(&posted_db);
    let shared_lookup = shared_db.seqid_lookup().unwrap();
    let other_posted = ScopeDatabase {
        seqdb: &shared_db,
        lookup: Some(&shared_lookup),
        ..utf8
    };
    let own_db = open_protein_db("dlz/u8dom");
    assert!(own_db.take_utf8_post());
    let own_lookup = own_db.seqid_lookup().unwrap();
    let own_posted = ScopeDatabase {
        seqdb: &own_db,
        lookup: Some(&own_lookup),
        ..utf8
    };
    for database in [&other_posted, &own_posted] {
        assert_eq!(serves(database, "lcl|Query_1", true), Served::Kept(0));
        assert_eq!(serves(database, "gb|Query_1|", true), Served::Nothing);
    }
    // The other database has not posted it: still unsure.
    let mut unposted_db = open_protein_db("dlz/u8dom");
    unposted_db.share_utf8_post_of(&plain_db);
    let unposted_lookup = unposted_db.seqid_lookup().unwrap();
    let other_unposted = ScopeDatabase {
        seqdb: &unposted_db,
        lookup: Some(&unposted_lookup),
        ..utf8
    };
    assert_eq!(
        serves(&other_unposted, "lcl|Query_1", true),
        Served::Unsure(Unsure::Utf8(crate::seqdb::VolumeRecord::of_one_volume(0)))
    );
    let refusal = found_dropped_query(
        &id("gb|Query_1|"),
        None,
        std::slice::from_ref(&utf8),
        1,
        "DELTABLAST",
    )
    .unwrap_err()
    .to_string();
    for words in [
        "the query gb|Query_1| has a Seq-id for which NCBI BLAST+'s data loader reads the \
         header of the domain database (-rpsdb) sequence 0, which holds a UTF8String:",
        "and posts its warning of the UTF8String at that read unless the run has posted it \
         before",
        "this is not supported by LOSAT's DELTABLAST",
    ] {
        assert!(refusal.contains(words), "{words}: {refusal}");
    }
    let report = DroppedReport {
        domain: Some(ReportDomain {
            database: &utf8,
            several_batches: false,
        }),
        ..DroppedReport::default()
    };
    let held = subject("lcl|Query_1");
    let hit = report.hit(&held);
    assert_eq!(hit, DroppedHit::DomainUtf8(Some(0)));
    assert_eq!(report.hit(&subject("lcl|myprof")), DroppedHit::Domain);
    let refusal = hit
        .refuse(|| crate::seqdb::Oid::of_unrestricted(7), "DELTABLAST")
        .unwrap_err()
        .to_string();
    for words in [
        "database sequence 7 has the Seq-align id of a query of its query batch",
        "for which NCBI BLAST+'s data loader of the domain database (-rpsdb) reads the header \
         of its sequence 0, which holds a UTF8String",
        "and posts its warning of the UTF8String there unless the run has posted it before",
        "this is not supported by LOSAT's DELTABLAST",
    ] {
        assert!(refusal.contains(words), "{words}: {refusal}");
    }
}

/// `DroppedReport::narrowed` (`ListedTitles::refuse_dropped_hits`, line RG item X7-2c, decisions
/// XT-X7-2c-11 and -12): the domain database is asked for a reported sequence only where the
/// scope of the query's batch found it as a query when the call loaded it (`Some(true)`); for a
/// sequence that it did not find (`None`), or that the scope of another query found and this
/// one's not (`Some(false)`), the report is asked without it, and a sequence that the domain
/// database holds is the database's (`DroppedHit::Database`: the call's domain records hold the
/// domain loader's answer, `ListedTitles::domain_shown`). Without a domain database the scope is
/// not asked.
#[test]
fn a_dropped_report_asks_the_domain_database_only_for_a_sequence_found_as_a_query() {
    let domain_db = open_protein_db("x7r/domqid");
    let domain_lookup = domain_db.seqid_lookup().ok();
    let domain = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &domain_db,
        lookup: domain_lookup.as_ref(),
        indexed: None,
    };
    let report = DroppedReport {
        domain: Some(ReportDomain {
            database: &domain,
            several_batches: false,
        }),
        ..DroppedReport::default()
    };
    let held = subject("lcl|Query_1");
    assert_eq!(
        report.narrowed(|| Some(true)).hit(&held),
        DroppedHit::Domain
    );
    for found in [None, Some(false)] {
        let narrowed = report.narrowed(|| found);
        assert!(narrowed.domain.is_none(), "{found:?}");
        assert_eq!(narrowed.hit(&held), DroppedHit::Database, "{found:?}");
    }
    let without = DroppedReport::default().narrowed(|| unreachable!("asked without a domain"));
    assert!(without.domain.is_none());
    assert_eq!(without.hit(&held), DroppedHit::Database);
}

/// `DroppedReport::hit`, the one decision of what the XML2 and JSON report of a dropped query
/// shows for a reported sequence (line RG item X7-2c, round fixF12; NCBI BLAST+ 2.17.0 probes
/// `qc_case.f13`-`f16`, `qc_then_other.f15`, `other_then_exact.f15`, `dlb.b.show.f15`):
/// - `Database`: no find of the query, and the sequence's own key is not the query's;
/// - `Caught`: the query has no find and the sequence's Seq-align id has the own key of the
///   query's Seq-loc id (an id that differs in letter case alone: the first id of
///   `ref|NP_999999.1|lcl|myprot` is the Seq-loc's, so `lcl|myprot` is no catch);
/// - `Domain`: the data loader of deltablast's `-show_domain_hits` domain database may serve a
///   sequence for the id (`ScopeDatabase::serves`), before the catch.
///
/// (A sequence that a query of the batch that makes the report holds is that query's record,
/// which the held report's walk makes: `blastp::held_report::MadeRecord::of_found`.)
#[test]
fn a_dropped_reports_hit_is_the_database_the_catch_or_the_domain_database() {
    let query = |text: &str, find: Option<DroppedFind>| DroppedQuery::new(&id(text), find, None);
    fn report_of(query: &DroppedQuery) -> DroppedReport<'_> {
        DroppedReport {
            query: Some(query),
            ..DroppedReport::default()
        }
    }
    // No query record, no catch.
    assert_eq!(
        DroppedReport::default().hit(&subject("lcl|myprot")),
        DroppedHit::Database
    );
    // The query lcl|myprot has no find: its Seq-loc id is the sequence's id in any letter case.
    let plain = query("lcl|myprot", None);
    let plain_report = report_of(&plain);
    for text in ["lcl|myprot", "lcl|MyProt", "lcl|MYPROT"] {
        assert_eq!(
            plain_report.hit(&subject(text)),
            DroppedHit::Caught,
            "{text}"
        );
    }
    for text in ["lcl|other", "lcl|myprot2", "gb|AAQ00001.1|", "lcl|1"] {
        assert_eq!(
            plain_report.hit(&subject(text)),
            DroppedHit::Database,
            "{text}"
        );
    }
    // A query whose Seq-loc id is its first id (`ref|NP_999999.1|`) is not caught by the sequence
    // `lcl|myprot` that holds its other id, but by the sequence `ref|NP_999999.1|` (and, as an own
    // key is the id in lower case, `ref|np_999999.1|`) that has the Seq-loc id's own key.
    let first = query("ref|NP_999999.1|lcl|myprot", None);
    let first_report = report_of(&first);
    assert_eq!(
        first_report.hit(&subject("lcl|myprot")),
        DroppedHit::Database
    );
    assert_eq!(
        first_report.hit(&subject("ref|NP_999999.1|")),
        DroppedHit::Caught
    );
    assert_eq!(
        first_report.hit(&subject("ref|np_999999.1|")),
        DroppedHit::Caught
    );
    // A query with a find (a database sequence that the lookup found) is never caught.
    let found = query(
        "lcl|myprot",
        Some(DroppedFind {
            id: Vec::new(),
            title: Vec::new(),
            letters: Vec::new(),
        }),
    );
    assert_eq!(
        report_of(&found).hit(&subject("lcl|MyProt")),
        DroppedHit::Database
    );

    // The domain database (`x7r/domqid`: lcl|Query_1, lcl|myprof, lcl|Query_2) before `-db`'s
    // sequence.
    let domain_db = open_protein_db("x7r/domqid");
    let domain_lookup = domain_db.seqid_lookup().ok();
    let domain = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &domain_db,
        lookup: domain_lookup.as_ref(),
        indexed: None,
    };
    let with_domain = DroppedReport {
        domain: Some(ReportDomain {
            database: &domain,
            several_batches: false,
        }),
        ..DroppedReport::default()
    };
    // The domain loader serves its sequence for `lcl|Query_1`, and for `lcl|QUERY_1` and
    // `lcl|MyProf` too: the lookup's string keys are in lower case (`lcl|QUERY_1` gives OID 0,
    // `lcl|Query_1`, as NCBI BLAST+ 2.17.0's blastdbcmd `-entry lcl|QUERY_1` of `x7r/domqid`
    // does; `lcl|MyProf` OID 1, `lcl|myprof`), and `x_GetOid` keeps it, as `CObject_id::Match`
    // compares two strings in any letter case: refused before the end of the batch, in a run of
    // one batch or several, with no ask.
    let several = DroppedReport {
        domain: Some(ReportDomain {
            database: &domain,
            several_batches: true,
        }),
        ..DroppedReport::default()
    };
    for text in ["lcl|Query_1", "lcl|QUERY_1", "lcl|MyProf"] {
        assert_eq!(
            with_domain.hit_asking(&subject(text)),
            (DroppedHit::Domain, None),
            "{text}"
        );
        assert_eq!(several.hit(&subject(text)), DroppedHit::Domain, "{text}");
    }
    // The domain loader gives no sequence for `lcl|Query_3`: in a run of one batch, the report's
    // ask waits for the end of the batch (`DroppedQueries::refuse_batch_loads`), which the loads
    // of the run decide; a run of several batches, where no sequence of the domain database
    // holds an id of its handle, asks nothing.
    let query_3 = subject("lcl|Query_3");
    let none = DomainAsk {
        given: None,
        loaded: None,
    };
    assert_eq!(
        with_domain.hit_asking(&query_3),
        (
            DroppedHit::Database,
            Some((query_3.alignment_id().clone(), none))
        )
    );
    assert_eq!(several.hit_asking(&query_3), (DroppedHit::Database, None));
    let both = DroppedReport {
        domain: Some(ReportDomain {
            database: &domain,
            several_batches: false,
        }),
        query: Some(&plain),
    };
    assert_eq!(both.hit(&subject("lcl|Query_1")), DroppedHit::Domain);
    assert_eq!(both.hit(&subject("lcl|Query_2")), DroppedHit::Domain);
    // Past the domain database, the query's own catch.
    assert_eq!(both.hit(&subject("lcl|MyProt")), DroppedHit::Caught);
    assert_eq!(both.hit(&subject("lcl|other")), DroppedHit::Database);
}

/// `DroppedReport::hit` of the domain section of a dropped report (line RG item X7-2c, fix round
/// fixR32b1, review 32 R32b-1; NCBI BLAST+ 2.17.0 probes `dom/qunv.mv1.dunv`, `dom/qv1.mv1.dunv`
/// and the before-drop `dom/probe2/qfunv.mv1.dunv`): deltablast's `-show_domain_hits` domain call is
/// a report of the dropped query with no domain database of its own (`domain: None`), and the query
/// has left the scope. A domain database sequence with the query's own id (`gb|AB000001.1|`) or
/// its weak form (`gb|AB000001|`) is the database's record, which the report writes plainly.
#[test]
fn a_dropped_domain_reports_hit_with_the_queries_own_or_weak_id_is_the_database() {
    // The query gb|AB000001.1| has a find (parse_deflines: the domain database's record).
    let query = DroppedQuery::new(
        &id("gb|AB000001.1|"),
        Some(DroppedFind {
            id: Vec::new(),
            title: Vec::new(),
            letters: Vec::new(),
        }),
        None,
    );
    let domain_report = DroppedReport {
        query: Some(&query),
        ..DroppedReport::default()
    };
    for text in ["gb|AB000001.1|", "gb|AB000001|", "gb|ab000001.1|"] {
        assert_eq!(
            domain_report.hit(&subject(text)),
            DroppedHit::Database,
            "{text}"
        );
    }
}

/// `DroppedHit::refuse`: the answers that the report writes are `Ok`; the domain database with
/// `-show_domain_hits` refuses, naming the sequence's OID.
#[test]
fn a_dropped_hits_refusals_name_the_domain_database() {
    let oid = || crate::seqdb::Oid::of_unrestricted(7);
    assert!(DroppedHit::Database.refuse(oid, "PSIBLAST").is_ok());
    assert!(DroppedHit::Caught.refuse(oid, "PSIBLAST").is_ok());
    let domain = DroppedHit::Domain
        .refuse(oid, "DELTABLAST")
        .unwrap_err()
        .to_string();
    for words in [
        "database sequence 7 has the Seq-align id of a query of its query batch (read with \
         -parse_deflines, or generated), for which the data loader of the domain database \
         (-rpsdb) may serve a sequence of that database, or LOSAT cannot tell from its lookup \
         whether it does: with -show_domain_hits, NCBI BLAST+'s scope asks that loader for the id \
         once it has dropped the query",
        "shows the domain database sequence that it serves in this sequence's place",
        "LOSAT's DELTABLAST",
    ] {
        assert!(domain.contains(words), "{words}: {domain}");
    }
}

/// `DroppedFind::read`'s refusals that no row reaches (rows `db.ps15b4.r.x72c.{several,
/// taxname}.15` pin the several and the taxonomy name of a parsed record), with the Bioseq of
/// `gnl|BL_ORD_ID|1` of a database without parsed Seq-ids (`multidb/pU`, makeblastdb without
/// `-parse_seqids`; `common::database::bioseq_lines`), which NCBI BLAST+ 2.17.0 shows as
/// `BL_ORD_ID:1` with the title `ptitle 3 of the protein set` (probe `o1.15` of slice M5 of line
/// RG item X7-2c: `psiblast -query` of `>gnl|BL_ORD_ID|1` with `-parse_deflines -db multidb/pU
/// -outfmt 15`; LOSAT refuses that query id where it reads it, `believed::refused_id`): the
/// title of a record that NCBI's generator reads past the end of
/// (`, ,` of `gnl|TEST|punct1` in `ids/refuse_v5`); the title that NCBI makes from the taxonomy
/// database's name of the source (an empty title with a taxid: `emb|CAA55502.1|` of
/// `ids/refuse_v5`, `gb|EEE00006.1|` of `ids/pdupe_t`); a letter outside NCBIstdaa (the first
/// residue of a copy of `ids/refuse_v5` changed to the code 99). Each refuses with the query, the
/// sequence's OID and the cause.
#[test]
fn a_dropped_finds_refusals_name_the_cause_in_the_sequence() {
    let refusal = |db: &crate::seqdb::SeqDb, oid: u32, text: &str| {
        DroppedFind::read(&db_database(db), oid, &id(text), "PSIBLAST")
            .map(|_| ())
            .map_err(|error| error.to_string())
    };
    let starts = |oid: u32, text: &str| {
        format!("the query {text} has the Seq-id of the database sequence {oid}, ")
    };
    let check = |result: Result<(), String>, oid: u32, text: &str, cause: &str| {
        let message = result.expect_err(text);
        assert!(
            message.starts_with(&format!("{}{cause}", starts(oid, text)))
                && message.ends_with("this is not supported by LOSAT's PSIBLAST"),
            "{message}"
        );
    };
    // No parsed Seq-ids: the Bioseq of the ordinal lines, which hold `gnl|BL_ORD_ID|1` alone.
    let unparsed = open_protein_db("multidb/pU");
    let ordinal = DroppedFind::read(
        &db_database(&unparsed),
        1,
        &id("gnl|BL_ORD_ID|1"),
        "PSIBLAST",
    )
    .unwrap();
    assert_eq!(
        (ordinal.id.as_slice(), ordinal.title.as_slice()),
        (&b"BL_ORD_ID:1"[..], &b"ptitle 3 of the protein set"[..])
    );
    let refuse = open_protein_db("ids/refuse_v5");
    // A title that NCBI's generator reads past the end of.
    check(
        refusal(&refuse, 4, "gnl|TEST|punct1"),
        4,
        "gnl|TEST|punct1",
        "whose title NCBI BLAST+ cannot generate",
    );
    // The title from the taxonomy name of the source: an empty title and a taxid.
    check(
        refusal(&refuse, 1, "emb|CAA55502.1|"),
        1,
        "emb|CAA55502.1|",
        "whose title NCBI BLAST+ makes from the taxonomy database's name of its source",
    );
    let source = open_protein_db("ids/pdupe_t");
    check(
        refusal(&source, 0, "gb|EEE00006.1|"),
        0,
        "gb|EEE00006.1|",
        "whose title NCBI BLAST+ makes from the taxonomy database's name of its source",
    );
    // A title that the record has is the Ok case of the same database: oid 0's first line.
    assert!(refusal(&refuse, 0, "ref|XP_700001.1|").is_ok());

    // A letter outside NCBIstdaa: the first residue of a copy of the database (the data file
    // starts with a 0 byte, then the first sequence).
    let dir = crate::utils::test_dir::TempDir::unique("dropped-find-letter");
    let source_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids");
    for entry in std::fs::read_dir(&source_dir).unwrap() {
        let path = entry.unwrap().path();
        let is_copy = path
            .file_name()
            .and_then(|name| name.to_str())
            .is_some_and(|name| name.starts_with("refuse_v5."));
        if is_copy {
            std::fs::copy(&path, dir.join(path.file_name().unwrap())).unwrap();
        }
    }
    let psq = dir.join("refuse_v5.psq");
    let mut bytes = std::fs::read(&psq).unwrap();
    assert_eq!(bytes[0], 0);
    bytes[1] = 99;
    std::fs::write(&psq, bytes).unwrap();
    let copy = crate::seqdb::SeqDb::open(
        dir.join("refuse_v5").to_str().unwrap(),
        crate::seqdb::SeqType::Protein,
    )
    .unwrap();
    check(
        refusal(&copy, 0, "ref|XP_700001.1|"),
        0,
        "ref|XP_700001.1|",
        "with a letter outside NCBIstdaa",
    );
}

/// A dropped query whose Seq-id the loader keeps in a sequence none of whose definition lines
/// holds the id (`ScopeDatabase::served`, `Served::Throws`; line PS item PS-FQB-O3): `pdbdual`'s
/// `dual` record (OID 1, the 1AB1 chains 321 and 65 without chain-ids) is the lookup's first OID
/// for `pdb|1AB1|A` and `x_GetOid` keeps it, but its load throws (NCBI BLAST+ 2.17.0, probes
/// `o3.*` and `dl.*`: psiblast and deltablast `-query q_pdb1ab1.faa -parse_deflines -db pdbdual`
/// write the catch form, exit 0), with one query batch or several. `found_dropped_query` answers
/// `DroppedLoad::Throws` with the database's index and that OID, and the throw ends the walk of
/// the scope's loaders: with the domain database first (deltablast's `-show_domain_hits`), its
/// throw is the answer and `-db` is not asked.
#[test]
fn a_dropped_querys_load_that_throws_ends_the_walk_of_the_loaders() {
    let dual = open_protein_db("pdbchain/pdbdual");
    let lookup = dual.seqid_lookup().unwrap();
    let query = id("pdb|1AB1|A");
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &dual,
        lookup: Some(&lookup),
        indexed: None,
    };
    for several_batches in [false, true] {
        assert_eq!(
            database
                .serves(&query, LoaderLoads::of_batches(several_batches))
                .unwrap(),
            Served::Throws(1),
            "several batches: {several_batches}"
        );
    }
    let alone = [database];
    let with_domain = [
        ScopeDatabase {
            sequence: DOMAIN_DATABASE_SEQUENCE,
            seqdb: &dual,
            lookup: Some(&lookup),
            indexed: None,
        },
        ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &dual,
            lookup: Some(&lookup),
            indexed: None,
        },
    ];
    for batches in [1, 2] {
        for databases in [&alone[..], &with_domain[..]] {
            // The domain loader's answer in a run of one batch: it gives the dual record, whose
            // load throws before it registers its ids.
            let ask = (batches == 1 && databases.len() == 2).then_some(DomainAsk {
                given: Some(1),
                loaded: None,
            });
            assert_eq!(
                found_dropped_query(&query, None, databases, batches, "PSIBLAST")
                    .map_err(|error| error.to_string()),
                Ok((Some(DroppedLoad::Throws(0, 1)), ask)),
                "batches: {batches}, databases: {}",
                databases.len()
            );
        }
    }
}

/// The reported sequence of `pdbdual`'s `dual` record (OID 1, the 1AB1 chains 321 and 65 without
/// chain-ids: Seq-align id `pdb|1AB1|A`), as the reports parse its header.
fn pdbdual_dual(pdbdual: &crate::seqdb::SeqDb) -> ParsedSubject {
    let set = crate::algorithm::common::database::bioseq_lines(pdbdual, 1).unwrap();
    ParsedSubject::new(set).unwrap()
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
/// `ScopeDatabase::answers` of `pdbdualnorm`'s record `pdb|1AB1|A` (OID 1): `pdbdualdomn`'s lookup
/// gives `dom notkept` for the id, which the loader does not keep and which has no other id, so
/// that `-db`'s record is NCBI's; `pdbdualdomh` holds the id in its third record too (OID 2), which
/// the domain loader gives for it once another batch has loaded that record (NCBI BLAST+ 2.17.0,
/// `BATCH_SIZE=1 deltablast -db pdbdualnorm -rpsdb pdbdualdomh -show_domain_hits -parse_deflines
/// -outfmt 5`: `dom second` in the report of the query `pdb|1AB1|A`). Guards `answers`'
/// `LoaderLoads::AnyOfRun` and the sequence that it leaves out in `other_holder`: only one whose
/// ids all have the id's handle, not the third record for its `gb|AB600003.1|`.
#[test]
fn a_domain_database_answers_an_id_that_another_of_its_sequences_holds() {
    let norm = open_protein_db("pdbchain/pdbdualnorm");
    let record = pdbdual_dual(&norm);
    assert_eq!(record.alignment_fasta(), b"pdb|1AB1|A");
    for (name, answers) in [
        ("pdbchain/pdbdualdomn", false),
        ("pdbchain/pdbdualdomh", true),
    ] {
        let seqdb = open_protein_db(name);
        let lookups = ScopeLookups::of(&seqdb);
        let domain = lookups.database(DOMAIN_DATABASE_SEQUENCE);
        assert_eq!(domain.answers(&record), answers, "{name}");
        let serves = |id: &crate::seqid::ParsedSeqId, loads| domain.serves(id, loads).unwrap();
        let id_of_record = record.alignment_id();
        assert_eq!(serves(id_of_record, LoaderLoads::Domain), Served::Nothing);
        if answers {
            let held = Served::Unsure(Unsure::OtherBatch(2));
            let any = LoaderLoads::AnyOfRun;
            assert_eq!(serves(id_of_record, any), held);
            let first = id("gb|AB600003.1|");
            assert_eq!(serves(&first, LoaderLoads::OtherBatches), Served::Kept(2));
            assert_eq!(serves(&first, any), held);
        }
    }
}

/// `DroppedReport::hit` where the load of the Seq-align id by deltablast's `-show_domain_hits`
/// domain database throws (`Served::Throws` with `LoaderLoads::Domain`; line PS item PS-FQB-O3,
/// rows `db.fqb.o3.dl.dom.it1.15` and `db.fqb.o3.dl.doms.it1.15`, NCBI BLAST+ 2.17.0): the domain
/// database `pdbdualdom` holds `pdbdual`'s sequences, its dual record (OID 1) with `pdbdual`'s pdb
/// Seq-ids, whose load throws as `pdbdual`'s does. The report of the dropped query `pdb|1AB1|A`
/// without a find shows `pdbdual`'s dual record by the query's catch (`DroppedHit::Caught`: the
/// throw ends the scope's walk of the loaders, and NCBI's `Hit` is the catch form). Where that
/// catch does not hold (the query has a find; the query's Seq-loc id is another chain's,
/// `pdb|1AB1|B`; no record of the query: another query's report, probe `dl.dom.it0.np.15` of the
/// review of PS-FQB-O3, NCBI BLAST+ 2.17.0, which writes the catch there), `pdbdual`'s own load of
/// the id throws alike, and the sequence's own catch writes the same `Hit` (`DroppedHit::Database`,
/// whose names are that catch's, `SubjectNames::of_thrown`); a sequence of `-db` whose own load of
/// the id gives its Bioseq (`pdb|1AB1|A` as makeblastdb writes it) is refused there
/// (`DroppedHit::Domain`): LOSAT's writer makes the catch's names of such a sequence by the
/// query's catch alone (`SubjectNameCache::caught`). (A `pdb` Seq-align id has no weak keys,
/// `seqid::relation::weak_keys`: no query ties to it by a weak key alone.)
#[test]
fn a_dropped_reports_hit_whose_domain_load_throws_is_a_catch_where_its_own_load_throws_alike() {
    let dual_db = open_protein_db("pdbchain/pdbdual");
    let domain_db = open_protein_db("pdbchain/pdbdualdom");
    let domain_lookup = domain_db.seqid_lookup().unwrap();
    let domain = ScopeDatabase {
        sequence: DOMAIN_DATABASE_SEQUENCE,
        seqdb: &domain_db,
        lookup: Some(&domain_lookup),
        indexed: None,
    };
    let dual = pdbdual_dual(&dual_db);
    assert_eq!(dual.alignment_fasta(), b"pdb|1AB1|A");
    assert_eq!(
        domain
            .serves(dual.alignment_id(), LoaderLoads::Domain)
            .unwrap(),
        Served::Throws(1)
    );
    let caught = DroppedQuery::new(&id("pdb|1AB1|A"), None, None);
    let report = DroppedReport {
        query: Some(&caught),
        domain: Some(ReportDomain {
            database: &domain,
            several_batches: false,
        }),
    };
    assert_eq!(report.hit(&dual), DroppedHit::Caught);
    // The domain loader's answer, which the run checks at the end of the batch: it gives the dual
    // record, whose load throws before it registers its ids; none in a run of several batches.
    // The ask is of the Seq-align id as the Seq-align holds it (1AB1 chain 321 without a
    // chain-id, NCBI BLAST+ 2.17.0's outfmt 8 of `pdbdual`), not of the query's `pdb|1AB1|A`
    // (chain 65 and chain-id `A`), whose handle is another.
    assert_eq!(
        report.hit_asking(&dual),
        (
            DroppedHit::Caught,
            Some((
                dual.alignment_id().clone(),
                DomainAsk {
                    given: Some(1),
                    loaded: None
                }
            ))
        )
    );
    let several = DroppedReport {
        query: Some(&caught),
        domain: Some(ReportDomain {
            database: &domain,
            several_batches: true,
        }),
    };
    assert_eq!(several.hit_asking(&dual), (DroppedHit::Caught, None));
    let found = DroppedQuery::new(
        &id("pdb|1AB1|A"),
        Some(DroppedFind {
            id: Vec::new(),
            title: Vec::new(),
            letters: Vec::new(),
        }),
        None,
    );
    let other_chain = DroppedQuery::new(&id("pdb|1AB1|B"), None, None);
    // `pdbdual`'s dual record's own load of `pdb|1AB1|A` throws as the domain loader's does; a
    // record of that id whose own load gives its Bioseq does not.
    let loads = subject("pdb|1AB1|A");
    assert!(dual.bioseq_load_throws() && !loads.bioseq_load_throws());
    assert_eq!(
        domain
            .serves(loads.alignment_id(), LoaderLoads::Domain)
            .unwrap(),
        Served::Throws(1)
    );
    for query in [Some(&found), Some(&other_chain), None] {
        let report = DroppedReport {
            query,
            domain: Some(ReportDomain {
                database: &domain,
                several_batches: false,
            }),
        };
        let what = query.map(|query| query.find.is_some());
        assert_eq!(report.hit(&dual), DroppedHit::Database, "{what:?}");
        assert_eq!(report.hit(&loads), DroppedHit::Domain, "{what:?}");
    }
}

/// deltablast `-show_domain_hits -rpsdb pdbdualdomn -db pdbdual` with the query `pdb|1AB1|A`
/// (probe `dl.domn.q.it1` of the review of line PS item PS-FQB-O3, NCBI BLAST+ 2.17.0: outfmt 15
/// and 16 write the query by its Seq-id and `pdbdual`'s dual record's `Hit` as the catch, exit
/// 0): the domain loader's lookup of the id gives `pdbdualdomn`'s OID 1 (`dom notkept`, the
/// 1AB1 chain 321 alone), which `x_GetOid` does not keep, so it serves and loads nothing, and
/// `-db`'s load of its dual record throws (`DroppedLoad::Throws`). The domain loader's loads of
/// the run (its domain sections' hits, OIDs 0 and 2, and the main report's sequences, OIDs 0, 2
/// and 3) hold no id of the query's handle: the query and the dual record's `Hit`, which the
/// query's catch writes, pass the end of the batch (`DroppedQueries::refuse_batch_loads`). Where
/// the domain loader had loaded OID 1, which holds an id of that handle by LOSAT's test, the end
/// of the batch refuses the query (`Unsure::DomainLoaded`); where only the `Hit`'s ask meets that
/// load, the refusal names the `Hit`'s Seq-align id as that of a sequence that a query's report
/// shows (`AskedId::Reported`).
#[test]
fn a_domain_database_sequence_that_the_run_does_not_load_leaves_a_dropped_query_to_db() {
    let dual_db = open_protein_db("pdbchain/pdbdual");
    let domain_db = open_protein_db("pdbchain/pdbdualdomn");
    let dual_lookup = dual_db.seqid_lookup().unwrap();
    let domain_lookup = domain_db.seqid_lookup().unwrap();
    let databases = [
        ScopeDatabase {
            sequence: DOMAIN_DATABASE_SEQUENCE,
            seqdb: &domain_db,
            lookup: Some(&domain_lookup),
            indexed: None,
        },
        ScopeDatabase {
            sequence: DATABASE_SEQUENCE,
            seqdb: &dual_db,
            lookup: Some(&dual_lookup),
            indexed: None,
        },
    ];
    let query = id("pdb|1AB1|A");
    let none = DomainAsk {
        given: None,
        loaded: None,
    };
    let (found, ask) = found_dropped_query(&query, None, &databases, 1, "DELTABLAST").unwrap();
    assert_eq!((found, ask), (Some(DroppedLoad::Throws(1, 1)), Some(none)));
    let caught = DroppedQuery::new(&query, None, Some(Some(1))).with_domain(ask);
    let report = DroppedReport {
        query: Some(&caught),
        domain: Some(ReportDomain {
            database: &databases[0],
            several_batches: false,
        }),
    };
    let dual = pdbdual_dual(&dual_db);
    let (hit, hit_ask) = report.hit_asking(&dual);
    assert_eq!(hit, DroppedHit::Caught);
    // The `Hit`'s ask is of its Seq-align id (1AB1 chain 321 without a chain-id), not of the
    // query's Seq-id.
    assert_eq!(hit_ask, Some((dual.alignment_id().clone(), none)));
    // The end of the batch of the dropped query, with its own ask of the domain loader
    // (`domain_ask`) or not, and the `Hit`'s ask.
    let ends_batch_asking = |loads: Vec<u32>, domain_ask: Option<DomainAsk>| {
        let dropped = DroppedQueries::default();
        dropped.set(
            vec![(
                0,
                DroppedQuery::new(&query, None, Some(Some(1))).with_domain(domain_ask),
            )],
            true,
        );
        dropped.note_hit_asks(vec![(dual.alignment_id().clone(), none)]);
        dropped.note_domain_loads(loads);
        dropped.refuse_batch_loads(
            0..1,
            Vec::new,
            true,
            &databases[1],
            Some(&databases[0]),
            Vec::new,
            "DELTABLAST",
        )
    };
    let ends_batch = |loads: Vec<u32>| ends_batch_asking(loads, ask);
    assert!(ends_batch(vec![0, 2, 0, 2, 3]).is_ok());
    let refusal = ends_batch(vec![0, 1]).unwrap_err().to_string();
    assert!(
        refusal.starts_with(
            "the query pdb|1AB1|A has the Seq-id of the domain database (-rpsdb) sequence 1, \
             which holds the id or one that the search takes as the same id"
        ),
        "{refusal}"
    );
    assert!(
        refusal.contains("which gives a sequence that the run's domain reports have loaded"),
        "{refusal}"
    );
    assert!(refusal.contains("can show that domain database (-rpsdb) sequence for the query;"));
    // Review 1 of PS-FQBO3-L, R1-5: where the `Hit`'s ask alone meets the load (the query's own
    // ask left out), the refusal names the `Hit`'s Seq-align id as a reported sequence's, not as
    // a query's.
    assert!(ends_batch_asking(vec![0, 2, 0, 2, 3], None).is_ok());
    let refusal = ends_batch_asking(vec![0, 1], None).unwrap_err().to_string();
    let mut label = Vec::new();
    crate::seqid::label::fasta(dual.alignment_id(), &mut label);
    let label = String::from_utf8_lossy(&label);
    assert!(
        refusal.starts_with(&format!(
            "the sequence {label} that a query's report shows has the Seq-id of the domain \
             database (-rpsdb) sequence 1, which holds the id or one that the search takes as the \
             same id"
        )),
        "{refusal}"
    );
    assert!(
        refusal
            .contains("can show that domain database (-rpsdb) sequence in that sequence's place;"),
        "{refusal}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
/// `ScopeDatabase::sequence_length`, through `ScopeLookups` as `SubjectNameCache::make_dropped`
/// asks it: the length that a data loader gives NCBI's scope for the Seq-align id of a dropped
/// query's caught `Hit` (line PS item PS-FQB-O3; rows `db.fqb.o3.dl.dom.it1.15` and
/// `db.fqb.o3.dl.doms.it1.15`, NCBI BLAST+ 2.17.0: deltablast `-show_domain_hits -db pdbdual`
/// writes `len` 220 with the domain database `pdbdualdom` and 200 with `pdbdualdoms` for the `Hit`
/// of `pdbdual`'s dual record, whose own length is 220). The lookup of `pdb|1AB1|A` gives each
/// database's dual record (OID 1, whose load throws): 220 long in `pdbdualdom` and `pdbdual`, 200
/// in `pdbdualdoms`; an id that the lookup does not give has none (the scope asks its next loader).
#[test]
fn a_scope_databases_sequence_length_is_that_of_the_sequence_its_lookup_gives() {
    let dual_db = open_protein_db("pdbchain/pdbdual");
    let dual = pdbdual_dual(&dual_db);
    for (name, length) in [
        ("pdbchain/pdbdualdom", 220),
        ("pdbchain/pdbdualdoms", 200),
        ("pdbchain/pdbdual", 220),
    ] {
        let seqdb = open_protein_db(name);
        let lookups = ScopeLookups::of(&seqdb);
        let database = lookups.database(DOMAIN_DATABASE_SEQUENCE);
        assert_eq!(
            database
                .sequence_length(dual.alignment_id(), "DELTABLAST")
                .unwrap(),
            Some(length),
            "{name}"
        );
        assert_eq!(
            database
                .sequence_length(&id("gb|AB699999.1|"), "DELTABLAST")
                .unwrap(),
            None,
            "{name}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1112
/// `ScopeDatabase::holder_beside`: a sequence that holds the id by any of its lines, exactly or as a
/// weak match (with a name), other than the one shown; `Unsure` without a lookup.
#[test]
fn a_scope_database_names_another_sequence_that_holds_an_id() {
    use HolderBeside::{None as Alone, Sequence};
    for (name, text, shown, expected) in [
        ("pdbchain/pdbtitles", "gb|AB700001.1|", Some(0), Alone),
        ("pdbchain/pdbtitles", "gb|AB700001.1|", None, Sequence(0)),
        ("pdbchain/pdbtitles", "gb|AB700001.1|ABN", None, Sequence(0)),
        ("pdbchain/pdbtitles", "gb|AB700002.1|", None, Alone),
        ("pdbchain/pdbdualdomh", "gb|AB600003.1|", None, Sequence(2)),
        ("pdbchain/pdbdualdomt", "pdb|1AC1|A", Some(0), Alone),
        ("pdbchain/pdbdualdomt", "pdb|1AC1|A", None, Sequence(0)),
    ] {
        let seqdb = open_protein_db(name);
        let lookups = ScopeLookups::of(&seqdb);
        let database = lookups.database(DATABASE_SEQUENCE);
        assert_eq!(
            database.holder_beside(&id(text), shown).unwrap(),
            expected,
            "{name} {text} {shown:?}"
        );
        assert_eq!(
            db_database(&seqdb).holder_beside(&id(text), shown).unwrap(),
            HolderBeside::Unsure
        );
    }
}

/// `ScopeDatabase::visit_holders`: each sequence that holds the id but the one shown, until the
/// visit ends, and `false` without a lookup.
#[test]
fn a_scope_database_visits_each_other_sequence_that_holds_an_id() {
    let seqdb = open_protein_db_list(&["pdbchain/pdbtitlem", "pdbchain/pdbtitlen"]);
    let lookups = ScopeLookups::of(&seqdb);
    for (text, shown, ends, expected) in [
        ("gi|78", None, false, &[0, 1][..]),
        ("gi|78", None, true, &[0]),
        ("gi|78", Some(0), false, &[1]),
        ("gi|77", Some(1), false, &[]),
    ] {
        let mut visited = Vec::new();
        let looked = lookups
            .database(DATABASE_SEQUENCE)
            .visit_holders(&id(text), shown, |oid, _| {
                visited.push(oid);
                Ok(ends)
            })
            .unwrap();
        assert!(looked);
        visited.sort_unstable();
        assert_eq!(visited, expected, "{text} {shown:?} {ends}");
    }
    let looked = db_database(&seqdb).visit_holders(&id("gi|78"), None, |_, _| unreachable!());
    assert!(!looked.unwrap());
}

// Line RG-XT item X7-6 (DESIGN §3.4, probe p812) and X7-6c: the archive of a `-subject` search, in
// which NCBI writes the found query's Bioseq in the subject record's place, writes the finds of
// the program's rule (BLASTX's since X7-6c step 4a, TBLASTN's since step 4b), no find of a rule
// that refuses them (RPSTBLASTN's `WrittenFinds::GeneratedOnly`), and no generated-id find; it
// reads nothing of the found query.
#[test]
fn the_subject_archive_writes_the_finds_of_the_programs_rule() {
    use crate::blastinput::app::Program;
    let writers = |program, writers| FoundWriters {
        program,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    for program in [Program::Blastx, Program::Tblastn] {
        let archive = writers(program, vec![FoundWriter::SubjectArchive]);
        assert!(!archive.needs_found_letters(1));
        assert!(!archive.reads_aligned_rows());
        assert!(archive.shows_shown(), "{program:?}");
        assert!(!archive.writes_found());
        assert!(!archive.describes_found());
        assert_eq!(
            archive.finds_of(&FoundWriter::SubjectArchive),
            WrittenFinds::All,
            "{program:?}"
        );
        // Beside the Seq-annots, which show every find. (The mappers' rows read no found query,
        // `rows_read_found`, so their Seq-annots write none.)
        assert!(!writers(program, vec![FoundWriter::Annots]).writes_found());
        assert!(writers(program, vec![FoundWriter::Annots]).shows_shown());
        let both = writers(
            program,
            vec![FoundWriter::Annots, FoundWriter::SubjectArchive],
        );
        assert!(!both.writes_found());
        assert!(both.shows_shown(), "{program:?}");
        let found = subject("lcl|Query_1");
        let effect = |writers: &FoundWriters<'_>| {
            writers.generated_effect(&found, 1, (false, true, false), &FoundMatch::default)
        };
        assert_eq!(effect(&archive), Some(SUBJECT_ARCHIVE_EFFECT));
        assert_eq!(effect(&both), Some(SUBJECT_ARCHIVE_EFFECT));
        assert_eq!(effect(&writers(program, vec![FoundWriter::Annots])), None);
    }
    // A rule that writes no own or weak find keeps the archive's refusal.
    let refusing = FoundWriters {
        finds: WrittenFinds::GeneratedOnly,
        ..writers(Program::Blastx, vec![FoundWriter::SubjectArchive])
    };
    assert_eq!(
        refusing.finds_of(&FoundWriter::SubjectArchive),
        WrittenFinds::GeneratedOnly
    );
    assert!(!refusing.shows_shown());
}

// Line RG-XT item X7-6 (DESIGN §3.3): `check` of a `-subject` record (`Named::Record`) refuses in
// the words of the read's refusal (`subject_find_refusal`), where a database sequence
// (`Named::Database`) takes the record of the better version that NCBI's scope finds (item b5-2 of
// line RG-KB, rows `db.x73.bp.wsev.v12.*`, `db.x73.bp.wsev.v21.*`), as does a `-subject` record of
// `OfSeveral::FirstAdded` (line RG-XT item X7-2g-R3, row `db.x72g.bp.wver_12.sub.f6`).
#[test]
fn check_refuses_a_subject_record_in_the_words_of_the_read() {
    use crate::blastinput::query_batch::BatchQueries;
    use crate::seqid::id_scope::subject_find_refusal;
    let fasta: &[u8] = b">gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKVL\n";
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = noting_scopes("BLASTP");
    scopes.add_batch(&input, &[false; 2], 0).unwrap();
    let queries = [
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 4),
    ];
    let record = records(&queries);
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers: None,
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let subject = db_record(&[("gb|AAQ00002|", "subject", None)]);
    let named = id("gb|AAQ00002.1|");
    let refusal = |named: Named<'_>| {
        check(
            &mut FoundShown::default(),
            &subject,
            named,
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        )
        .unwrap_err()
        .to_string()
    };
    // The later version, for a database sequence and for a `-subject` record whose several queries
    // the resolution of the batch's finds tells (`OfSeveral::FirstAdded`).
    for named in [
        Named::Database(&oid),
        Named::Record(&named, OfSeveral::FirstAdded),
    ] {
        let mut seen = FoundShown::default();
        check(
            &mut seen,
            &subject,
            named,
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        )
        .unwrap();
        assert_eq!(seen.of(0, 1).map(FoundBioseq::length), Some(4));
    }
    let words = subject_find_refusal(&named, "BLASTP").to_string();
    assert_eq!(refusal(Named::Record(&named, OfSeveral::Refused)), words);
    // A find by a generated id, in the same words.
    let effect = "takes that query for it";
    assert_eq!(
        Named::Record(&named, OfSeveral::Refused)
            .generated_refusal(&subject, "BLASTP", effect)
            .to_string(),
        words
    );
    assert_eq!(
        Named::Database(&oid)
            .generated_refusal(&subject, "BLASTP", effect)
            .to_string(),
        generated_refusal(&subject, oid(), "BLASTP", effect).to_string()
    );
}

// Line RG-XT item X7-6 fix round F2 (review R-a2 B1; probes DS2.f0, DW2.f0, DN2.f0): a `-subject`
// record whose display id alone the scope finds as a query, in a call whose pairwise report
// writes such a find's title (`FoundWriters::describes_found`): `check` notes the one query's
// title for the description line, and of several queries that hold the display id the first
// added's, as a database sequence's (item b5-2 of line RG-KB, rows `db.x73.bp.sevd.*`,
// `db.x76.blastp.disp_several.f0`); a find that is not noted is refused in the words of the read.
#[test]
fn check_refuses_a_subject_records_display_find_that_its_description_line_does_not_write() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    use crate::seqid::id_scope::subject_find_refusal;
    let fasta: &[u8] =
        b">lcl|kcd8 first display query\nMKV\n>lcl|kcd8 second display query\nMKWL\n>lcl|kcd9 one display query\nMKY\n>pir||AB12 packed name query\nMKA\n>gb|KCW91004.1| weak display query\nMKC\n";
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // A record found as a query: the run notes its queries' ids (`ShownIds`), of which none is shown
    // another way here.
    let noted = std::sync::Arc::new(crate::seqid::id_scope::IdScope::new());
    noted.add_record(subject("gi|91008|lcl|kcd8").bioseq_ids(), None, "subject");
    noted.add_record(&believed("lcl|kcd8").ids, None, "query");
    let mut scopes =
        QueryScopes::new(QueryScopeSpan::Batch, "BLASTP").with_subject_ids(Some(&noted));
    scopes.add_batch(&input, &[false; 5], 0).unwrap();
    let queries = [
        (believed("lcl|kcd8"), &b"first display query"[..], 3),
        (believed("lcl|kcd8"), &b"second display query"[..], 4),
        (believed("lcl|kcd9"), &b"one display query"[..], 3),
        (believed("pir||AB12"), &b"packed name query"[..], 3),
        (believed("gb|KCW91004.1|"), &b"weak display query"[..], 3),
    ];
    let record = records(&queries);
    let writers = FoundWriters {
        program: Program::Blastp,
        writers: vec![FoundWriter::Pairwise],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    assert!(writers.describes_found());
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers: Some(&writers),
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let check_of = |seen: &mut FoundShown, subject: &ParsedSubject, named, ordinal| {
        check(
            seen,
            subject,
            named,
            (0, ordinal),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        )
    };
    // One query holds the display id: its title is the description line's.
    let one = subject("gi|91009|lcl|kcd9");
    let mut seen = FoundShown::default();
    let one_named = id("lcl|kcd9");
    check_of(
        &mut seen,
        &one,
        Named::Record(&one_named, OfSeveral::Refused),
        1,
    )
    .unwrap();
    assert_eq!(seen.described_query(0, 1).map(FoundBioseq::length), Some(3));
    // Several queries hold it: the line writes the first added's title (item b5-2 of line RG-KB),
    // whatever the resolution of the finds says of the record's Seq-align id.
    let several = subject("gi|91008|lcl|kcd8");
    let named = id("lcl|kcd8");
    for named in [
        Named::Record(&named, OfSeveral::Refused),
        Named::Record(&named, OfSeveral::FirstAdded),
        Named::Database(&oid),
    ] {
        let mut seen = FoundShown::default();
        check_of(&mut seen, &several, named, 2).unwrap();
        assert_eq!(seen.described_query(0, 2).map(FoundBioseq::length), Some(3));
    }
    // A display id that the scope finds weakly (review RR-a3 of #1991, N3): one that NCBI's exact
    // rule takes (an accession without a version, `gb|KCW91004|` for `gb|KCW91004.1|`) is noted;
    // one that the weak keys alone find (a `pir` accession that packs, `pir|AB12|` for
    // `pir||AB12`, which `relation::weak_match_holds` refuses), which the description line does
    // not note, is refused for a `-subject` record and passes for a database sequence.
    let true_weak = subject("gi|91011|gb|KCW91004|");
    let weak_named = id("gb|KCW91004.1|");
    let mut seen = FoundShown::default();
    check_of(
        &mut seen,
        &true_weak,
        Named::Record(&weak_named, OfSeveral::Refused),
        3,
    )
    .unwrap();
    assert_eq!(seen.described_query(0, 3).map(FoundBioseq::length), Some(3));
    let packed = subject("gi|91010|pir|AB12|");
    let packed_named = id("pir||AB12");
    let mut seen = FoundShown::default();
    assert_eq!(
        check_of(
            &mut seen,
            &packed,
            Named::Record(&packed_named, OfSeveral::Refused),
            4
        )
        .unwrap_err()
        .to_string(),
        subject_find_refusal(&packed_named, "BLASTP").to_string()
    );
    assert!(!seen.describes_any());
    check_of(&mut seen, &packed, Named::Database(&oid), 4).unwrap();
    assert!(!seen.describes_any());
    // Without a writer that writes the title, `check` notes nothing and refuses nothing (the
    // resolution of the batch's finds refuses such a record, `SubjectFinds::resolve` rule 3).
    let tables = SeenRun {
        known: run.known.clone(),
        writers: None,
        shown: Default::default(),
        ..run
    };
    let mut seen = FoundShown::default();
    check(
        &mut seen,
        &several,
        Named::Record(&named, OfSeveral::Refused),
        (0, 2),
        &hsps,
        &BatchQueries::Shown(&scopes),
        &tables,
        "BLASTP",
    )
    .unwrap();
    assert!(!seen.describes_any());
}

/// The checks of the `-subject` record `gi|91011|gb|KCW91004|` (its display id `gb|KCW91004|`) in a
/// run of the query batches `batches` (separated by `|` apart, records by a space: `.1` to `.9` the
/// version of the display id's accession, `.` the id itself, `g` it after a gi, by which NCBI looks
/// the query up, `t` the record's two ids, a repeat of the record, `q` another id, `x` and `y` two
/// that NCBI tells apart and LOSAT does not, `e` an EMBL id of the versioned ones' series, `k` the id with a name and `f` it as a RefSeq id,
/// which have its key and not its handle, after a `*` where DUST masks the query (`ahead` false
/// alone); after `own: `, of the record `gb|KCW91004|`, whose display id is its Seq-align id); then
/// `s` a record that the `-query_loc` range skips, `r` a searched one that reports the record, `u`
/// one that does not, `m` one whose caller does not know whether its description lines write the
/// record, `n` one that reports it past `-num_descriptions`), whose writer looks the id up as
/// `lookup`. `ahead`: the program reads its queries before its search (BLASTP), else batch by batch
/// (BLASTN); `held`: the check of a batch holds the records of the batches before, else its own
/// alone; or those of the run (`described_in_rounds`: DELTABLAST). By reporting query: `=` the
/// record's own title, else the number of the input record whose title its line writes; `!` LOSAT's
/// refusal, which ends the run.
fn described_over_batches(
    batches: &str,
    (ahead, held): (bool, bool),
    lookup: DisplayLookup,
) -> String {
    described_by(batches, (ahead, held, false), lookup)
}

/// [`described_over_batches`] of the description lines of DELTABLAST or of PSIBLAST's rounds, whose
/// check holds the run's queries at every report.
fn described_in_rounds(batches: &str) -> String {
    described_by(batches, (true, true, true), DisplayLookup::Lines)
}

/// [`described_over_batches`], or [`described_in_rounds`] with `rounds`.
fn described_by(
    batches: &str,
    (ahead, held, rounds): (bool, bool, bool),
    lookup: DisplayLookup,
) -> String {
    use crate::blastinput::app::Program;
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let (record_id, batches) = match batches.strip_prefix("own: ") {
        Some(batches) => ("gb|KCW91004|", batches),
        None => ("gi|91011|gb|KCW91004|", batches),
    };
    let cells: Vec<Vec<(&str, char)>> = (batches.split('|'))
        .map(|batch| {
            (batch.split_whitespace())
                .map(|cell| {
                    let (id, kind) = cell.split_at(cell.len() - 1);
                    (id, kind.chars().next().unwrap())
                })
                .collect()
        })
        .collect();
    let input: Vec<(&str, char)> = cells.iter().flatten().copied().collect();
    // Each record has as many letters as its number tells: the title written is known by its length.
    let fasta: String = (input.iter().enumerate())
        .map(|(n, (id, _))| {
            let id = match id.trim_start_matches('*') {
                "." => "gb|KCW91004|".to_string(),
                "g" => "gi|5|gb|KCW91004|".to_string(),
                "q" => format!("lcl|q{n}"),
                "t" => record_id.to_string(),
                "x" => "gb|KCW91010.1|KCNA".to_string(),
                "y" => "gb|KCW91010.1|".to_string(),
                "e" => "emb|KCW91011.1|".to_string(),
                "k" => "gb|KCW91004|NAME".to_string(),
                "f" => "ref|KCW91004|".to_string(),
                version => format!("gb|KCW91004{version}|"),
            };
            format!(">{id} q{n}\n{}\n", "M".repeat(n + 1))
        })
        .collect();
    let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    let skipped: Vec<bool> = input.iter().map(|&(_, kind)| kind == 's').collect();
    let searched_at: Vec<usize> = (0..input.len()).filter(|&n| !skipped[n]).collect();
    // By batch: its input records and its searched queries.
    let (mut spans, mut from) = (Vec::new(), (0, 0));
    for batch in &cells {
        let searched = batch.iter().filter(|&&(_, kind)| kind != 's').count();
        let to = (from.0 + batch.len(), from.1 + searched);
        spans.push((from.0..to.0, from.1..to.1));
        from = to;
    }
    let range = crate::blastinput::seq_range::SequenceRange { from: 0, to: 0 };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_query_range(Some(range));
    let add = |scopes: &mut QueryScopes, batch: usize| {
        let (input, searched) = spans[batch].clone();
        let (records, skipped) = (&records[input.clone()], &skipped[input]);
        // A repeated id is no matter here: the scope keeps the record all the same.
        let _ = scopes.add_batch(records, skipped, searched.start);
    };
    if ahead {
        (0..spans.len()).for_each(|batch| add(&mut scopes, batch));
    }
    let sequence = subject(record_id);
    let named = id("gb|KCW91004.1|");
    let parsed = [None, Some(std::sync::Arc::new(sequence.clone()))];
    let writers = FoundWriters {
        program: Program::Blastp,
        writers: vec![match lookup {
            DisplayLookup::Lines => FoundWriter::Pairwise,
            DisplayLookup::Rows => FoundWriter::Sam {
                target_letters: false,
                subject_reference: false,
            },
        }],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let (mut seen, mut lookups) = (FoundShown::default(), RecordLookups::default());
    let mut shown = String::new();
    for (batch, (input_span, searched)) in spans.iter().enumerate() {
        if !ahead {
            add(&mut scopes, batch);
            let masked = searched.clone();
            let masked = masked.map(|query| input[searched_at[query]].0.starts_with('*'));
            seen.note_dusted(searched.start, masked, &scopes);
        }
        let known = if held { 0 } else { searched.start }..usize::MAX;
        let record = |h: usize| {
            let end = if rounds { usize::MAX } else { searched.end };
            let at = *(searched_at.get(h)).filter(|_| (known.start..end).contains(&h))?;
            Some(QueryRecordRef::of(&records[at]))
        };
        let read = |first: usize, read: std::ops::Range<usize>| {
            let caller = (searched.clone(), input_span.clone());
            batch_skipped((first, read), caller, (&records, &skipped))
        };
        let run = SeenRun {
            placements: NO_PLACEMENTS,
            can_show: true,
            known: known.clone(),
            record: &record,
            skipped: Some(SkippedOf {
                end: input_span.end,
                read: &read,
            }),
            protein: true,
            writers: Some(&writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: NOT_COMPARED,
            other_batches: None,
        };
        let reported: Vec<(usize, u32, Looked)> = (searched.clone())
            .filter_map(|query| {
                let described = match input[searched_at[query]].1 {
                    'r' => Described::Yes,
                    'm' => Described::Maybe,
                    'n' => Described::No,
                    _ => return None,
                };
                let looked = match lookup {
                    DisplayLookup::Lines => Looked {
                        lines: described,
                        ..Looked::NONE
                    },
                    DisplayLookup::Rows => Looked {
                        rows: described,
                        ..Looked::NONE
                    },
                };
                Some((query, 1, looked))
            })
            .collect();
        // A record that a query read repeats (`SubjectFinds::twins`).
        let read_to = if ahead { input.len() } else { input_span.end };
        let twin = input[..read_to].iter().any(|(id, _)| *id == "t");
        let name = match twin {
            true => Named::Twin(&named),
            false => Named::Record(&named, OfSeveral::Refused),
        };
        let found = |scopes: &QueryScopes| {
            let keys = sequence.reported_keys();
            scopes
                .of_query(searched.start)
                .display_found(keys)
                .is_some()
        };
        if !ahead {
            // The records' ids are made at the first batch that holds a query found.
            let made = found(&scopes).then_some(&parsed[..]);
            lookups.note(&mut seen, made, reported.iter().copied(), true);
            if made.is_none() {
                shown.extend(reported.iter().map(|_| '='));
                continue;
            }
            let records = [(name, &sequence)];
            let has_rows = |query: usize| input[searched_at[query]].1 == 'r';
            let start = (&scopes, searched.start);
            let rows = (&has_rows as &dyn Fn(usize) -> bool, None);
            if check_replaced_queries(&seen, records, start, rows, &run, "BLASTP").is_err() {
                return shown + "!";
            }
        }
        for (query, ordinal, looked) in reported {
            if ahead && lookup == DisplayLookup::Lines {
                seen.note_described_report(&sequence, query, looked.lines);
            } else if ahead {
                let keys = sequence.reported_keys();
                seen.first_reports.note_described(keys, query, looked);
            }
            let hsps = ReportedHsps {
                num_ident: 1,
                ranges: &|| vec![0..1],
                minus: false,
            };
            let checked = check(
                &mut seen,
                &sequence,
                name,
                (query, ordinal),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "BLASTP",
            );
            if checked.is_err() {
                return shown + "!";
            }
            let shown_query = match lookup {
                DisplayLookup::Lines => seen.described_query(query, ordinal),
                DisplayLookup::Rows => (seen.numbered_from(0))
                    .row_query(query, ordinal)
                    .map(ShownQuery::bioseq),
            };
            match shown_query {
                Some(bioseq) => shown += &(bioseq.length() - 1).to_string(),
                None => shown.push('='),
            }
        }
    }
    shown
}

// Line RG-XT item qloc-ownid, finding F3 and review RVQLR G1, G2, G4: a `-subject` record whose
// display id several queries match, some of which `-query_loc` skips, in one batch or in several.
// NCBI's scope of a `-subject` search is the run's: the description lines of every query write what
// the first of them that looked the id up found among the records read by then (NCBI BLAST+ 2.17.0,
// rows `db.qlo.*.sub.sevd.*`; probe `n1.py` of h/lead137/QLJ), the same in a program that reads its
// queries before its search and in one that reads them batch by batch.
#[test]
fn the_first_lookup_of_a_subject_records_display_id_names_the_query_of_the_run() {
    for (batches, wanted) in [
        // One batch: the better version, in either order, searched or skipped; the id itself
        // before any version; of one id, the first added.
        (".2s .1r", "0"),
        (".1r .2s", "1"),
        (".1s .2r", "1"),
        (".2r .1s", "0"),
        (".1s qr", "0"),
        ("qr .1s .2s", "2"),
        (".1u .2r", "1"),
        (".1r .s", "1"),
        (".3s .3u qr", "0"),
        // The id itself, skipped or searched, before a version of it wherever it comes, and the first
        // of two (NCBI BLAST+ 2.17.0, rows `db.x76.*.skip_exact.*`, `db.x76.*.skip_ver.*`).
        (".s .1r", "0"),
        (".s .r", "0"),
        (".r .s", "0"),
        (".s .u .r", "0"),
        // The key of the id alone, not the id (review RVQM V1): the version beside it.
        ("ks .1u qr", "1"),
        (".1u ks qr", "0"),
        ("ks qr", "0"),
        // G1: the skipped record of the first batch, not the searched one of a later batch.
        (".1s qr | .2r", "00"),
        // G2: the searched record of the first batch, not a skipped one of a later batch.
        (".2r | .3s qr", "00"),
        // G4: the record itself, where no query read by then matches.
        ("qr | .1s .2r", "=="),
        ("qr | .1r", "=="),
        // A first batch that does not report the record looks nothing up.
        ("qu | .1s .2r | qr", "22"),
        (".1u | .2u | qr", "1"),
        ("qu | .1r | qr", "11"),
        // The id itself: a later batch's query of it, where nothing looked it up before.
        ("qu | .r | qr", "11"),
        (".1u | .u | qr", "1"),
        // One that a report before looked up: NCBI searches what it resolved then.
        ("qr | .u | qr", "=!"),
        (".1r | .r", "0!"),
        // Such a query that the range skips is not searched, so nothing is replaced.
        ("qr | .s qr", "=="),
        (".1r | .s .s qr", "00"),
        // A description line that `-num_descriptions` cuts looks nothing up.
        ("qn | .1r", "=1"),
        ("qn | .r", "=1"),
        (".1n | .2s qr", "=1"),
        (".1n | .s qr", "=1"),
        // One that the caller does not know of: written where either answer finds the same.
        ("qm .1s | qr", "11"),
        (".1m | .1s qr", "00"),
        (".1m | .2r", "0!"),
        ("qm | .1r", "=!"),
        // A query that repeats the record: the first lookup took another query, whose title stays
        // while the repeat, looked up by its own id, is searched itself (`0!` in SAM, below); the
        // repeat, read by then; or the record itself. Not where a query of the display id alone is
        // there too.
        (".1r | tr", "00"),
        (".1r | tr .r", "0!"),
        (".1r tr", "=="),
        ("qr | tr", "=="),
        ("qr | .1r | tr", "==="),
        ("qu | .1r | tr | qr", "111"),
        ("tr | .1r", "=="),
        (".1u | tr | qr", "=="),
        // One that the range skips is not searched: the other query's Bioseq stays.
        (".1r | ts qr", "00"),
        // A record whose display id is its Seq-align id (review RVQLK Q1): no line looks it up
        // again, so a repeat beside another version of it is written as the record.
        ("own: .1r tr qr", "==="),
        ("own: tr .1r qr", "==="),
        ("own: qr | .1u | tr | qr", "==="),
    ] {
        for lookup in [DisplayLookup::Lines, DisplayLookup::Rows] {
            // SAM looks the repeat itself up by the display id, for its own length and letters
            // (review RVQLK Q2): NCBI writes the other query's there, LOSAT refuses the run.
            let wanted = match (lookup, batches) {
                (DisplayLookup::Rows, ".1r | tr") => "0!",
                (DisplayLookup::Rows, "qu | .1r | tr | qr") => "1!",
                _ => wanted,
            };
            assert_first_lookup(batches, wanted, lookup);
        }
    }
}

// Line RG-XT item qloc-ownid: a title that LOSAT refused before, with #2498 or before it, is refused beside
// two queries that LOSAT shows as one (`ShownIds`; cell 247 of plan `wytblaps` of h/lead150/QLX): where the
// id finds several searched queries, a skipped one alone, or queries of a later batch than the first, also
// where no line writes a title (rows `db.qlo.bn.sub.skipdisp.pair.f0.reject`,
// `db.qlo.bp.sub.names.nodesc.f0.reject`). Beside two types of one series, which no line shows, every find is
// written.
#[test]
fn a_title_that_was_refused_stays_so_beside_queries_that_losat_shows_as_one() {
    for (batches, wanted) in [
        (".1s qr xu yu", "!"),
        ("xu yu .1s qr", "!"),
        (".s .1u qn xu yu", "="),
        (".1u .2s qn xu yu", "="),
        (".s qn xu yu", "!"),
        (".1u .2u qn xu yu", "!"),
        (".1u .2s qr xu yu", "!"),
        // `emb` for a series that NCBI read as `gb`.
        (".1s qr eu", "0"),
        ("eu qr .1s", "2"),
        (".1u .2u qr eu", "1"),
        (".s qn eu", "="),
        (".1u .2u qn eu", "="),
        (".1s qr xu", "0"),
        (".1r xu yu", "0"),
        ("qr xu yu", "="),
        // One searched query beside a skipped one, in either order (review RVQLY Y5).
        (".2r .1s xu yu", "0"),
        (".1s .2r xu yu", "1"),
        (".2r .1u xu yu", "!"),
        // A skipped one that a searched one repeats, whose title LOSAT shows for both.
        (".s .u qr xu yu", "0"),
        // The first lookup took none, and the scope finds several of a later batch (V5).
        ("qr xu yu | .1s .2s qr", "=!"),
        ("qr xu yu | .1u .2u qr", "=!"),
        // A later repeat of the record hid the query whose title the first lookup took.
        (".1r | tr xu yu", "0!"),
        (".1r | tr eu", "00"),
    ] {
        assert_first_lookup(batches, wanted, DisplayLookup::Lines);
    }
    // The first lookup took the searched one, before a better one that the range skips was read (review
    // RVQM V2 c): BLASTN refused a report that would find another query than the first.
    let batches = ".1u qr | .2s qr xu yu";
    for (ahead, wanted) in [(true, "00"), (false, "0!")] {
        let shown = described_over_batches(batches, (ahead, true), DisplayLookup::Lines);
        assert_eq!(shown, wanted, "{ahead}");
    }
    // Two types of the accession: NCBI's walk ends at either, by their memory addresses. The one that the
    // id's keys find, before one that it matches weakly, is written, as before (reviews RVQN N5, RVQO N9),
    // where LOSAT wrote the report so before: not where the keys find several, or one query of a later batch
    // than the first (review RVQO N7, N8).
    for (batches, wanted) in [
        ("fu .1s qr", "0"),
        (".1s fu qr", "1"),
        ("fs .1u qr", "0"),
        ("fu .1s qr xu yu", "0"),
        ("fs .1u .2u qr", "0"),
        (".2u fs .1u qr", "1"),
        ("fu .1u qr", "0"),
        (".1u fu qr", "1"),
        (".1u fs qr | .2u qr", "11"),
        (".1u | fs | qr", "!"),
        ("qu | .1s | fu | qr", "!"),
        (".1u fs qr | qr", "11"),
        ("fs .1s qr", "0"),
        ("fu .s fs qr", "1"),
    ] {
        assert_first_lookup(batches, wanted, DisplayLookup::Lines);
    }
    // BLASTP and BLASTN check a batch with the queries read by then; DELTABLAST, and PSIBLAST with
    // several rounds, with the run's, of which the id finds several (review RVQN N3), but where the range
    // skips a record.
    for (batches, wanted, in_rounds) in [
        (".1u qr xu yu | .2u", "0", "!"),
        ("xu yu .1u qr | .2s", "2", "2"),
        (".1u qr | qr .2u xu yu", "0!", "!"),
        (".1u qn xu yu | .2u", "=", "!"),
        (".1u qr | qr .2u", "00", "00"),
        ("fs .1u qr | .2u", "0", "0"),
    ] {
        assert_first_lookup(batches, wanted, DisplayLookup::Lines);
        assert_eq!(described_in_rounds(batches), in_rounds, "{batches}");
    }
    // A `-subject` record found by its Seq-align id as several queries is refused where a report shows it
    // (`OfSeveral::Refused`), skipped ones too.
    for batches in ["own: .1s .2r", "own: qu | .1s .2r", "own: .1u .2r"] {
        assert_first_lookup(batches, "!", DisplayLookup::Lines);
    }
}

// Line RG-XT item qloc-ownid: a later batch's query that has the id a report looked up, but is looked
// up by another id of its own, is searched itself (NCBI BLAST+ 2.17.0, cells blastn 206 and blastx 202
// of `tyfz.py` and `tyfl.py` of h/lead149/QLV).
#[test]
fn a_query_that_is_not_looked_up_by_a_reported_id_is_not_replaced() {
    for (batches, wanted) in [
        ("qr | .u | qr", "=!"),
        ("qr | gu | qr", "=="),
        ("qr | gu .u | qr", "=!"),
        (".1r | gu | qr", "00"),
        (".1r | gr", "00"),
    ] {
        for held in [true, false] {
            // NCBI writes the first batch's title in the later sections too, which a check that holds
            // its own batch's records alone does not have.
            let wanted = match (held, wanted) {
                (false, "00") => "0!",
                _ => wanted,
            };
            let lookup = DisplayLookup::Lines;
            let shown = described_over_batches(batches, (false, held), lookup);
            assert_eq!(shown, wanted, "{batches} {held}");
        }
    }
    // SAM names a query that has rows by its accession, and looks it up by that.
    for (batches, wanted) in [("qr | gu | qr", "=="), ("qr | gr | qr", "=!")] {
        let shown = described_over_batches(batches, (false, true), DisplayLookup::Rows);
        assert_eq!(shown, wanted, "{batches}");
    }
}

// Line RG-XT item qloc-ownid: BLASTX's record cannot be read as the later query that has its id, which
// then has no hits in NCBI (BLAST+ 2.17.0, probe `bxl.py` of h/lead150/QLX: a table without the two
// queries, exit status 0, and a failure of the run where the batch holds no other query): written by a
// table where LOSAT finds none either, refused in every other case.
#[test]
fn a_later_query_that_blastx_cannot_read_as_the_record_is_written_without_rows() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let sequence = subject("gb|KCW91010.1|");
    let named = id("gb|KCW91010.1|");
    let record_name = || [(Named::Record(&named, OfSeveral::Refused), &sequence)];
    let check = |later: [&str; 3], format: &str, rows: &[usize], molecule: bool| {
        let fasta = [["lcl|r"].as_slice(), &later].concat();
        let fasta: String = fasta.iter().map(|id| format!(">{id} q\nACGT\n")).collect();
        let read = parsed_queries(fasta.as_bytes());
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTX");
        scopes.add_batch(&read[..1], &[false], 0).unwrap();
        scopes.add_batch(&read[1..], &[false; 3], 1).unwrap();
        let choice = crate::blastinput::app::parse_formatting_string(format).unwrap();
        let spec = crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastx,
        );
        let writers = FoundWriters {
            program: crate::blastinput::app::Program::Blastx,
            ..blastn_writers(FoundWriter::Table(Some(Box::leak(Box::new(spec.unwrap())))))
        };
        let record = |h: usize| read.get(h).map(QueryRecordRef::of);
        let run = SeenRun {
            known: 1..4,
            protein: false,
            ..one_batch_run(&record, &writers)
        };
        let mut seen = FoundShown::default();
        seen.first_report(sequence.reported_keys(), 0);
        let has_rows = |query: usize| rows.contains(&query);
        let has_letters = |query: usize| later[query - 1] != "lcl|n";
        let molecule: Option<&dyn Fn(usize) -> bool> = molecule.then_some(&has_letters);
        let batch = (&scopes, 1);
        check_replaced_queries(
            &seen,
            record_name(),
            batch,
            (&has_rows, molecule),
            &run,
            "BLASTX",
        )
        .is_ok()
    };
    let two = ["gb|KCW91010.1|", "gb|KCW91010.1|", "lcl|o"];
    assert!(check(two, "6 qseqid sseqid", &[], true));
    assert!(check(two, "10", &[3], true));
    assert!(!check(two, "6 qseqid sseqid", &[2], true));
    assert!(!check(two, "7 qseqid sseqid", &[], true));
    assert!(!check(two, "6 qseqid sseqid", &[], false));
    let alone = ["gb|KCW91010.1|", "gb|KCW91010.1|", "lcl|n"];
    assert!(!check(alone, "6 qseqid sseqid", &[], true));
}

/// Of `the_first_lookup_of_a_subject_records_display_id_names_the_query_of_the_run`: the run of
/// `batches` shows `wanted` ([`described_over_batches`]) in both kinds of program.
fn assert_first_lookup(batches: &str, wanted: &str, lookup: DisplayLookup) {
    let ahead = described_over_batches(batches, (true, true), lookup);
    let by_batch = described_over_batches(batches, (false, true), lookup);
    // A program that reads its queries ahead refuses such a record at its first report.
    let refused = wanted.contains('!');
    assert!(
        ahead == wanted || refused && ahead.ends_with('!'),
        "{batches}: {ahead}"
    );
    assert_eq!(by_batch, wanted, "{batches}");
}

// Line RG-XT item qloc-ownid, review RVQLK M2: a query that BLASTN's DUST masks takes the display id
// that it matches weakly at its batch's set-up, before any report looks the id up (NCBI BLAST+
// 2.17.0, probe `d1.py` of h/lead137/QLM; rows `db.qlo.bn.sub.dust.m1p2.*`), whatever query the first
// lookup's own rule takes.
#[test]
fn a_query_that_dust_masks_takes_a_subject_records_display_id_first() {
    for (batches, wanted) in [
        ("*.1r", "0"),
        ("*.2r .1u", "0"),
        // Not the better version, and not the first of the versions.
        ("*.1r .2u", "0"),
        (".3r *.1u", "1"),
        (".2s *.1r", "1"),
        // Of a batch before the first report too, but not of one after it.
        ("*.1u | .2u | qr", "0"),
        ("qr | *.1u | qr", "=="),
        (".2r | *.1r", "00"),
        // The id itself beside it: BLASTN refuses such a file before (an accession with and
        // without a version), and so do these checks, but where the masked query is the first.
        (".u | *.1u | qr", "!"),
        ("*.1u | .u | qr", "0"),
        ("*.1u | tu | qr", "0"),
        ("tr | *.1r", "=="),
    ] {
        for lookup in [DisplayLookup::Lines, DisplayLookup::Rows] {
            let shown = described_over_batches(batches, (false, true), lookup);
            assert_eq!(shown, wanted, "{batches}");
        }
    }
}

// Line RG-XT item qloc-ownid, P4 of the finds: the run's scope tells a find of one query by its
// number, so the lookup reads no query again into holders, and asks no masked query's ids where the
// id matches that one query weakly; a find of several versions reads both.
#[test]
fn a_display_id_that_one_query_has_reads_no_other_query() {
    use crate::blastinput::query_batch::BatchQueries;
    let sequence = subject("gi|91011|gb|KCW91004|");
    let named = id("gb|KCW91004.1|");
    let writers = blastn_writers(FoundWriter::Pairwise);
    for (queries, wanted, holders) in [
        (["gb|KCW91004.1|", "lcl|r"], 0, false),
        (["lcl|r", "gb|KCW91004.1|"], 1, false),
        (["gb|KCW91004.2|", "gb|KCW91004.1|"], 0, true),
    ] {
        let fasta = queries.map(|id| format!(">{id} q\nACGTACGT\n")).concat();
        let read = parsed_queries(fasta.as_bytes());
        let mut scopes = noting_scopes("BLASTN");
        scopes.add_batch(&read, &[false; 2], 0).unwrap();
        let record = |h: usize| read.get(h).map(QueryRecordRef::of);
        let run = one_batch_run(&record, &writers);
        let mut seen = FoundShown::default();
        seen.note_dusted(0, [wanted == 0, wanted == 1], &scopes);
        let looked = Looked {
            lines: Described::Yes,
            ..Looked::NONE
        };
        let keys = sequence.reported_keys();
        seen.first_reports.note_described(keys, 1, looked);
        let hsps = ReportedHsps {
            num_ident: 1,
            ranges: &Vec::new,
            minus: false,
        };
        check(
            &mut seen,
            &sequence,
            Named::Record(&named, OfSeveral::Refused),
            (1, 0),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTN",
        )
        .unwrap();
        let made: Vec<usize> = seen.made.keys().copied().collect();
        assert!(seen.described_query(1, 0).is_some(), "{queries:?}");
        assert_eq!(made, [wanted], "{queries:?}");
        assert_eq!(!seen.holders.is_empty(), holders, "{queries:?}");
        let read = seen.dusted.0[0].1.read;
        assert_eq!(read > 0, holders, "{queries:?}");
    }
}

// Line RG-XT item qloc-ownid, P4 of the finds: a database sequence that one query has is looked up
// once among the queries of its scope (each lookup asks for the query after those read), whatever
// the number of its finds; only one that several match weakly is looked up again, among the queries
// that NCBI's scope holds at its first lookup.
#[test]
fn a_find_of_one_query_looks_its_scope_up_once() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let writers = blastn_writers(FoundWriter::Table(None));
    let oid = || crate::seqdb::OidMap::unrestricted().oid(7);
    let fasta = b">gb|KCW91004.1| q\nACGTACGT\n>lcl|r q\nACGTACGT\n>gb|KCW91005.1| q\nACGTACGT\n\
                  >gb|KCW91005.2| q\nACGTACGT\n";
    let read = parsed_queries(fasta);
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
    scopes.add_batch(&read, &[false; 4], 0).unwrap();
    let after = std::cell::Cell::new(0);
    let record = |h: usize| {
        after.set(after.get() + usize::from(h == read.len()));
        read.get(h).map(QueryRecordRef::of)
    };
    let run = one_batch_run(&record, &writers);
    let mut seen = FoundShown::default();
    for (ordinal, id, lookups) in [
        (0, "gb|KCW91004.1|", 1),
        (1, "gb|KCW91004.1|", 1),
        (2, "gb|KCW91004|", 1),
        (3, "gb|KCW91005|", 2),
    ] {
        after.set(0);
        check(
            &mut seen,
            &subject(id),
            Named::Database(&oid),
            (1, ordinal),
            &ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            },
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTN",
        )
        .unwrap();
        assert!(seen.of(1, ordinal).is_some(), "{id}");
        assert_eq!(after.get(), lookups, "{ordinal} {id}");
    }
}

// Line RG-XT item qloc-ownid, P4 of the finds: a record whose display id was first looked up before
// any query of it was read is the record itself at every later lookup, which the run's scope tells:
// no query read by then is read again into holders, though a later batch's queries match the id.
#[test]
fn a_display_id_first_looked_up_before_its_queries_reads_none() {
    use crate::blastinput::query_batch::BatchQueries;
    let sequence = subject("gi|91011|gb|KCW91004|");
    let named = id("gb|KCW91004.1|");
    let writers = blastn_writers(FoundWriter::Pairwise);
    let ids = ["lcl|r", "lcl|s", "gb|KCW91004.1|", "gb|KCW91004.2|"];
    let fasta = ids.map(|id| format!(">{id} q\nACGTACGT\n")).concat();
    let read = parsed_queries(fasta.as_bytes());
    let mut scopes = noting_scopes("BLASTN");
    scopes.add_batch(&read[..2], &[false; 2], 0).unwrap();
    scopes.add_batch(&read[2..], &[false; 2], 2).unwrap();
    let record = |h: usize| read.get(h).map(QueryRecordRef::of);
    let run = one_batch_run(&record, &writers);
    let mut seen = FoundShown::default();
    let looked = Looked {
        lines: Described::Yes,
        ..Looked::NONE
    };
    let keys = sequence.reported_keys();
    seen.first_reports.note_described(keys, 0, looked);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    check(
        &mut seen,
        &sequence,
        Named::Record(&named, OfSeveral::Refused),
        (3, 0),
        &hsps,
        &BatchQueries::Shown(&scopes),
        &run,
        "BLASTN",
    )
    .unwrap();
    assert!(seen.described_query(3, 0).is_none());
    assert!(seen.holders.is_empty());
    assert_eq!(seen.first_reports.displays.unwrap().read_picks.len(), 1);
}

// Line RG-XT item qloc-ownid, P4 of the finds: the reports that look no display id up check no pair
// of a record found by it alone (`SubjectFinds::asked_by`); a record found by its Seq-align id, and
// the writers that look a display id up, they check.
#[test]
fn only_the_writers_that_look_a_display_id_up_ask_for_its_finds() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes, SubjectFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let sam = FoundWriter::Sam {
        target_letters: false,
        subject_reference: false,
    };
    for (record, asked) in [
        ("gi|91011|gb|KCW91004|", false),
        ("gb|KCW91004|", true),
        ("lcl|none", false),
    ] {
        let sequence = subject(record);
        let read = parsed_queries(b">gb|KCW91004.1| q\nACGTACGT\n");
        let scope = IdScope::new();
        scope.add_record(sequence.bioseq_ids(), mark(b"TTTT"), "subject");
        let believed = read[0].believed().unwrap();
        scope.add_record(&believed.ids, mark(b"ACGTACGT"), "query");
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
        scopes.add_batch(&read, &[false], 0).unwrap();
        let table = blastn_writers(FoundWriter::Table(None));
        let finds = SubjectFinds::resolve(
            &scope,
            scopes.of_query(0),
            scopes.read_items(true),
            [(0, &sequence)],
            &|h: usize| read.get(h).map(QueryRecordRef::of),
            &table,
            "BLASTN",
        )
        .unwrap();
        let found = !finds.finds().is_empty();
        assert_eq!(found, record != "lcl|none", "{record}");
        assert_eq!(finds.asked_by(&table), asked, "{record}");
        for looks_up in [FoundWriter::Pairwise, FoundWriter::Anchored, sam] {
            assert_eq!(finds.asked_by(&blastn_writers(looks_up)), found, "{record}");
        }
    }
}

/// What a walk of BLASTN's of one batch reads: the queries `record`, for the reports `writers`.
fn one_batch_run<'s, 'r>(
    record: &'s dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    writers: &'s FoundWriters<'s>,
) -> SeenRun<'s, 'r> {
    SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record,
        skipped: None,
        protein: false,
        writers: Some(writers),
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    }
}

/// The scope of a run that notes its ids, as every run does that finds a `-subject` record as a query
/// (`QueryScopes::with_subject_ids`).
fn noting_scopes(program: &'static str) -> crate::blastinput::query_batch::QueryScopes {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let subjects = std::sync::Arc::new(crate::seqid::id_scope::IdScope::new());
    let ids = subject("gi|91011|gb|KCW91004|");
    subjects.add_record(ids.bioseq_ids(), None, "subject");
    subjects.add_record(&believed("gb|KCW91004.1|").ids, None, "query");
    QueryScopes::new(QueryScopeSpan::Run, program).with_subject_ids(Some(&subjects))
}

/// The reports of BLASTN that `writer` alone writes.
fn blastn_writers(writer: FoundWriter<'static>) -> FoundWriters<'static> {
    FoundWriters {
        program: crate::blastinput::app::Program::Blastn,
        writers: vec![writer],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    }
}

/// The queries, by number, whose Bioseqs the SAM records with `SR` of the last of the queries
/// `queries` (ids; after a `*` where DUST masks the query) write for the `-subject` records `records`, all of one batch and one length; `!` LOSAT's refusal.
fn dusted_sam_references(records: &[&str], queries: &[&str]) -> String {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let fasta: String = (queries.iter())
        .map(|id| format!(">{} q\nACGTACGT\n", id.trim_start_matches('*')))
        .collect();
    let read = parsed_queries(fasta.as_bytes());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    scopes
        .add_batch(&read, &vec![false; read.len()], 0)
        .unwrap();
    let mut seen = FoundShown::default();
    let masked = queries.iter().map(|id| id.starts_with('*'));
    seen.note_dusted(0, masked, &scopes);
    let writers = blastn_writers(FoundWriter::Sam {
        target_letters: false,
        subject_reference: true,
    });
    let record = |h: usize| read.get(h).map(QueryRecordRef::of);
    let run = one_batch_run(&record, &writers);
    let (query, named) = (queries.len() - 1, id("gb|KCW91004.1|"));
    let mut shown = String::new();
    for (ordinal, sequence) in (0..).zip(records.iter().map(|ids| subject(ids))) {
        let looked = Looked {
            rows: Described::Yes,
            ..Looked::NONE
        };
        let keys = sequence.reported_keys();
        seen.first_reports.note_described(keys, query, looked);
        let hsps = ReportedHsps {
            num_ident: 1,
            ranges: &Vec::new,
            minus: false,
        };
        let checked = check(
            &mut seen,
            &sequence,
            Named::Record(&named, OfSeveral::Refused),
            (query, ordinal),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTN",
        );
        if checked.is_err() {
            return shown + "!";
        }
        let bioseq = (seen.numbered_from(0).row_query(query, ordinal)).map(ShownQuery::bioseq);
        let holds = |made: &Option<Arc<FoundBioseq>>| {
            let made = made.as_deref();
            made.zip(bioseq)
                .is_some_and(|(made, shown)| std::ptr::eq(made, shown))
        };
        let holder = (0..queries.len()).find(|h| seen.made.get(h).is_some_and(holds));
        shown += &holder.map_or("=".to_string(), |holder| holder.to_string());
    }
    shown
}

// Line RG-XT item qloc-ownid, reviews RVQLK Q5 and RVQLQ R1: SAM with `SR` lists one `@SQ` line for
// the records of one Bioseq, so it shows the query that DUST bound the display id to also where the
// better version has the same length (NCBI BLAST+ 2.17.0, probe `s1.py` of h/lead138/QLS): the one
// that another record finds by another accession, a gi or a name.
#[test]
fn sam_references_are_the_queries_that_dust_bound_the_ids_to() {
    let (own, plain, last) = ("gi|91011|gb|KCW91004|", "gb|KCW91004.2|", "lcl|r");
    for (other, masked, plain, wanted) in [
        ("lcl|s2", "*gb|KCW91004.1|", plain, "0="),
        (
            "gi|7|emb|CAA11111|",
            "*gb|KCW91004.1|emb|CAA11111.1|",
            plain,
            "00",
        ),
        (
            "gi|7|emb|CAA11111|",
            "*gb|KCW91004.1|",
            "gb|KCW91004.2|emb|CAA11111.1|",
            "01",
        ),
        ("gi|5|emb|CAA11111|", "*gi|5|gb|KCW91004.1|", plain, "00"),
        ("gi|7|gb||NMX", "*gb|KCW91004.1|NMX", plain, "00"),
    ] {
        let shown = dusted_sam_references(&[own, other], &[masked, plain, last]);
        assert_eq!(shown, wanted, "{other} beside {masked} {plain}");
    }
    // Without a mask, the better version.
    let queries = ["gb|KCW91004.1|", plain, last];
    assert_eq!(dusted_sam_references(&[own], &queries), "1");
}

/// What the resolution of the finds of the `-subject` records `subjects` (ids, separated by a space)
/// gives for the report `writer` alone after each batch of `batches` (separated by `|` between
/// spaces, the ids of its queries by spaces) is read: `=` no find, `f` a find, `!` LOSAT's refusal,
/// which ends the run, `l` one of the description lines alone. `ahead`: every batch is read before the one
/// resolution. A query `=` and the first record's ids is that record itself; the scope of ids holds every
/// query from the first batch on, as the read before the search leaves it.
fn finds_by_batch(run: (&str, &str), writer: FoundWriter<'static>, ahead: bool) -> String {
    finds_of_writers("BLASTN", run, vec![writer], ahead)
}

/// [`finds_by_batch`] of a call of `program` that writes the reports `writers`.
fn finds_of_writers(
    program: &'static str,
    (subjects, batches): (&str, &str),
    writers: Vec<FoundWriter<'static>>,
    ahead: bool,
) -> String {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes, ShownRefusal, SubjectFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let sequences: Vec<ParsedSubject> = subjects.split(' ').map(subject).collect();
    let scope = Arc::new(IdScope::new());
    for sequence in &sequences {
        scope.add_record(sequence.bioseq_ids(), mark(b"TTTT"), "subject");
    }
    let batches: Vec<Vec<&str>> = (batches.split(" | "))
        .map(|batch| batch.split(' ').collect())
        .collect();
    let ids: Vec<&str> = batches.iter().flatten().copied().collect();
    let titled = ids.iter().enumerate();
    let fasta: String = titled
        .map(|(n, id)| format!(">{} q{n}\nACGTACGT\n", id.trim_start_matches('=')))
        .collect();
    let read = parsed_queries(fasta.as_bytes());
    for (id, query) in ids.iter().zip(&read) {
        let letters: &[u8] = if id.starts_with('=') {
            b"TTTT"
        } else {
            b"ACGTACGT"
        };
        scope.add_record(&query.believed().unwrap().ids, mark(letters), "query");
    }
    let scopes = QueryScopes::new(QueryScopeSpan::Run, program);
    let mut scopes = scopes.with_subject_ids(Some(&scope));
    let writers = FoundWriters {
        writers,
        ..blastn_writers(FoundWriter::Pairwise)
    };
    let (mut start, mut shown) = (0, String::new());
    for (batch, ids) in batches.iter().enumerate() {
        let records = &read[start..start + ids.len()];
        let added = scopes.add_batch(records, &vec![false; records.len()], start);
        match ShownRefusal::split(added) {
            (Ok(()), None) => {}
            // Of none of these reports, or of their description lines alone.
            (Ok(()), Some(refusal)) if !writers.writers.iter().any(|w| refusal.made_by(w)) => {}
            (Ok(()), Some(refusal)) if !refusal.made_by(&FoundWriter::Table(None)) => {
                return shown + "l"
            }
            _ => return shown + "!",
        }
        let first = if ahead { 0 } else { start };
        start += ids.len();
        if ahead && batch + 1 < batches.len() {
            continue;
        }
        let record = |h: usize| read.get(h).filter(|_| h < start).map(QueryRecordRef::of);
        let finds = SubjectFinds::resolve(
            &scope,
            scopes.of_query(first),
            scopes.read_items(!ahead),
            (0..).zip(&sequences),
            &record,
            &writers,
            program,
        );
        match finds {
            Ok(finds) if finds.finds().is_empty() => shown.push('='),
            Ok(_) => shown.push('f'),
            Err(_) => return shown + "!",
        }
    }
    shown
}

// Line RG-XT item qloc-ownid, P4 (review RVQLY B1): the find of a record as several queries names the
// first of them, and SAM's letters are those of each of the batch. Every batch resolves the finds of
// the run's records again, but reads only the first query that a find is of, and for the letters those of
// the batch: the scope's index tells the queries of a key, not the run's queries up to it, for each record
// at each batch.
#[test]
fn a_find_of_several_queries_reads_only_the_queries_that_it_is_of() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes, SubjectFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    const BATCHES: usize = 12;
    let sequences: Vec<ParsedSubject> = (0..BATCHES)
        .map(|n| subject(&format!("gi|{}|gb|KCW91{n:03}|", n + 1)))
        .collect();
    let fasta: String = (0..2 * BATCHES)
        .map(|n| format!(">gb|KCW91{:03}.{}| q\nACGTACGT\n", n / 2, n % 2 + 1))
        .collect();
    let read = parsed_queries(fasta.as_bytes());
    let sam = FoundWriter::Sam {
        target_letters: true,
        subject_reference: false,
    };
    // Of each find: the query that it names; with SAM's letters, both of the batch's.
    for (writer, letters) in [(FoundWriter::Table(None), 0), (sam, 2)] {
        let scope = std::sync::Arc::new(IdScope::new());
        for sequence in &sequences {
            scope.add_record(sequence.bioseq_ids(), mark(b"TTTT"), "subject");
        }
        let writers = blastn_writers(writer);
        let scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
        let mut scopes = scopes.with_subject_ids(Some(&scope));
        let asked = std::cell::Cell::new(0);
        let record = |h: usize| {
            asked.set(asked.get() + 1);
            read.get(h).map(QueryRecordRef::of)
        };
        for batch in 0..BATCHES {
            let start = 2 * batch;
            let queries = &read[start..start + 2];
            for query in queries {
                scope.add_record(&query.believed().unwrap().ids, mark(b"ACGTACGT"), "query");
            }
            scopes.add_batch(queries, &[false; 2], start).unwrap();
            let finds = SubjectFinds::resolve(
                &scope,
                scopes.of_query(start),
                scopes.read_items(true),
                (0..).zip(&sequences),
                &record,
                &writers,
                "BLASTN",
            )
            .unwrap();
            assert_eq!(finds.finds().len(), batch + 1);
            for n in 0..=batch {
                let named = id(&format!("gb|KCW91{n:03}.1|"));
                assert_eq!(finds.named(n as u32), Some(&named));
            }
            let held: Vec<usize> = (start..start + letters).collect();
            assert_eq!(finds.queries(), held);
        }
        let found = BATCHES * (BATCHES + 1) / 2;
        assert_eq!(asked.get(), letters * BATCHES + found);
    }
}

/// The resolutions of the finds of the `-subject` records `subjects` (ids; `=`: with the contents of
/// the queries) after each batch of `batches` (the ids of its queries) of the report `writer`, and
/// with `ahead` again as a search that follows a read of every batch: for each resolution, how many
/// records it finds and how many query records it reads.
fn reads_by_batch(
    subjects: &[String],
    batches: &[Vec<String>],
    writer: FoundWriter<'static>,
    ahead: bool,
) -> Vec<(usize, usize)> {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes, SubjectFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let ids = subjects.iter().map(|ids| ids.trim_start_matches('='));
    let sequences: Vec<ParsedSubject> = ids.map(subject).collect();
    let fasta: String = (batches.iter().flatten())
        .map(|id| format!(">{id} q\nACGTACGT\n"))
        .collect();
    let read = parsed_queries(fasta.as_bytes());
    let writers = blastp_writers(vec![writer]);
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    let mut reads = Vec::new();
    for search in 0..1 + usize::from(ahead) {
        if search == 1 {
            scopes = scopes.read_ahead(Vec::new());
        }
        let scope = Arc::new(IdScope::new());
        for (sequence, ids) in sequences.iter().zip(subjects) {
            let letters: &[u8] = if ids.starts_with('=') {
                b"ACGTACGT"
            } else {
                b"TTTT"
            };
            scope.add_record(sequence.bioseq_ids(), mark(letters), "subject");
        }
        scopes = scopes.with_subject_ids(Some(&scope));
        let mut start = 0;
        for batch in batches {
            let queries = &read[start..start + batch.len()];
            for query in queries {
                scope.add_record(&query.believed().unwrap().ids, mark(b"ACGTACGT"), "query");
            }
            scopes
                .add_batch(queries, &vec![false; queries.len()], start)
                .unwrap();
            let end = start + batch.len();
            let asked = std::cell::Cell::new(0);
            let record = |h: usize| {
                asked.set(asked.get() + 1);
                read.get(h).filter(|_| h < end).map(QueryRecordRef::of)
            };
            let finds = SubjectFinds::resolve(
                &scope,
                scopes.of_query(start),
                scopes.read_items(true),
                (0..).zip(&sequences),
                &record,
                &writers,
                "BLASTP",
            )
            .unwrap();
            reads.push((finds.finds().len(), asked.get()));
            start = end;
        }
    }
    reads
}

// Line RG-XT item qloc-ownid, P4 (decision (i)(b) of the lead, 2026-12-27): a repeat of a query is
// not read again for its find, also by a search whose queries a read before it has read (BLASTX's
// outfmt 5 and 13 to 16): each resolution reads the queries that its finds name, not every query of the
// run at every batch.
#[test]
fn a_repeat_of_a_query_is_read_at_its_own_batch_alone() {
    const BATCHES: usize = 12;
    let subjects: Vec<String> = (0..BATCHES)
        .map(|n| format!("gi|{}|gb|KCW91{n:03}|", n + 1))
        .collect();
    let batches: Vec<Vec<String>> = (0..BATCHES)
        .map(|n| vec![format!("gb|KCW91{n:03}.1|"); 2])
        .collect();
    let reads = reads_by_batch(&subjects, &batches, FoundWriter::Pairwise, true);
    assert_eq!(reads.len(), 2 * BATCHES);
    for (at, &(found, asked)) in reads.iter().enumerate() {
        let batch = at % BATCHES;
        assert_eq!((found, asked), (batch + 1, batch + 1), "{at}");
    }
}

// Line RG-XT item qloc-ownid, P4: a `-subject` record that several queries match weakly, also those
// that are a copy of another `-subject` record (`Collision::SharedAndFound`), is named by the first of
// them, which is looked for once for the run, not at every batch after it.
#[test]
fn a_query_that_names_a_find_is_looked_for_once() {
    const BEFORE: usize = 6;
    let subjects = ["gb|KCW91004|", "=gb|KCW91004.1|"].map(String::from);
    let mut batches = vec![vec!["gb|KCW91004.1|".to_string()]; 2 * BEFORE];
    batches[BEFORE] = vec!["gb|KCW91004.2|".to_string()];
    let reads = reads_by_batch(&subjects, &batches, FoundWriter::Table(None), false);
    // One query is the find itself; the find of several reads both, and the one that names it.
    assert_eq!(reads[..2], [(1, 2), (1, 6)]);
    // Each later batch reads as many: its query, the first one of its handle, and the one that names the
    // find; so does each batch after the other query, whose handle is one more.
    assert!(
        reads[2..BEFORE].iter().all(|&read| read == (1, 5)),
        "{reads:?}"
    );
    let after = reads[BEFORE + 1];
    assert!(
        after.1 <= 6 && reads[BEFORE + 1..].iter().all(|&read| read == after),
        "{reads:?}"
    );
}

// Line RG-XT item qloc-ownid, P4 of the finds: what the first lookup of a display id found is read
// once for the run, also where each call holds notes of its own (psiblast's, one query a call) and
// where a walk of the next format reads the call's batches again: a later call reads the record of
// the query found alone, not the queries up to the first lookup, for each record at each call.
#[test]
fn a_later_call_reads_no_query_again_for_a_first_lookup() {
    use crate::blastinput::query_batch::BatchQueries;
    let sequence = subject("gi|91011|gb|KCW91004|");
    let named = id("gb|KCW91004.1|");
    let writers = blastn_writers(FoundWriter::Pairwise);
    let ids = [
        "lcl|r",
        "gb|KCW91004.1|",
        "gb|KCW91004.2|",
        "lcl|s",
        "lcl|t",
        "lcl|u",
    ];
    let fasta = ids.map(|id| format!(">{id} q\nACGTACGT\n")).concat();
    let read = parsed_queries(fasta.as_bytes());
    let mut scopes = noting_scopes("BLASTN");
    for (at, query) in read.iter().enumerate() {
        let query = std::slice::from_ref(query);
        scopes.add_batch(query, &[false], at).unwrap();
    }
    // The queries read by the report of `reporting`, as BLASTN's batches hold them.
    let (asked, reporting) = (std::cell::Cell::new(0), std::cell::Cell::new(0));
    let record = |h: usize| {
        let found = read.get(h).filter(|_| h <= reporting.get())?;
        asked.set(asked.get() + 1);
        Some(QueryRecordRef::of(found))
    };
    let run = one_batch_run(&record, &writers);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let mut first_reports = FirstReports::default();
    let mut reads = Vec::new();
    for query in 2..read.len() {
        reporting.set(query);
        let mut seen = FoundShown::default();
        seen.with_first_reports(std::mem::take(&mut first_reports));
        let looked = Looked {
            lines: Described::Yes,
            ..Looked::NONE
        };
        let keys = sequence.reported_keys();
        seen.first_reports.note_described(keys, query, looked);
        for walk in 0..2 {
            if walk == 1 {
                seen.walk_again();
            }
            asked.set(0);
            check(
                &mut seen,
                &sequence,
                Named::Record(&named, OfSeveral::Refused),
                (query, 0),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "BLASTN",
            )
            .unwrap();
            assert!(seen.described_query(query, 0).is_some());
            assert_eq!(seen.made.keys().copied().collect::<Vec<_>>(), [2]);
            // The query whose title the line writes, and those that the id finds by now, for what LOSAT
            // showed before; at the first lookup and the first call after it those read by then.
            reads.push(asked.get());
        }
        first_reports = seen.take_first_reports();
    }
    // By query, the first walk and the walk again: as many reads at every later call.
    assert!(
        reads[4..].chunks(2).all(|of| of == &reads[4..6]),
        "{reads:?}"
    );
    assert_eq!(first_reports.displays.unwrap().read_picks.len(), 1);
}

// Line RG-XT item qloc-ownid, review RVI I2: NCBI looks a query up by the best of its own ids, also one that
// repeats a query with a gi, whose ids its record shows (NCBI BLAST+ 2.17.0, rows
// `db.qlo.{ps,dl}.sub.sevd.gibefore.f0.reject`, `db.qlo.bn.sub.sam.gibefore.f17.reject`).
#[test]
fn a_repeated_query_is_looked_up_by_its_own_best_id() {
    use crate::blastinput::query_batch::RepeatQuery;
    let read = parsed_queries(b">gi|5|gb|KCW91004.1| x\nACGT\n>gb|KCW91004.1| x\nACGT\n");
    let mut repeated = read[1].clone();
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 4,
    };
    repeat.set_up_view(&mut repeated, &read[0], true);
    let accession = id("gb|KCW91004.1|");
    let looked_up = |record| QueryRecordRef::of(record).is_looked_up_by(&accession);
    assert_eq!(QueryRecordRef::of(&repeated).bioseq_ids().len(), 2);
    assert!(!looked_up(&read[0]));
    assert!(looked_up(&read[1]));
    assert!(looked_up(&repeated));
}

// Line RG-XT item qloc-ownid, review RVQP P2: nothing that a report of a found record keeps or reads grows
// with the batches of the run before it, whatever its display id finds: one query, one and its repeats, one
// more in each batch, or two of which NCBI's walk ends at either.
#[test]
fn a_report_of_a_found_record_keeps_and_reads_as_much_in_every_batch() {
    use crate::blastinput::query_batch::BatchQueries;
    const BATCHES: usize = 24;
    let sequence = subject("gi|91011|gb|KCW91004|");
    let named = id("gb|KCW91004.1|");
    let writers = blastn_writers(FoundWriter::Pairwise);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    for (first, each) in [
        ("gb|KCW91004.1| lcl|r", "lcl|r"),
        (
            "gb|KCW91004.1| gb|KCW91004.2| gb|KCW91004.1| lcl|r",
            "lcl|r",
        ),
        ("gb|KCW91004.1| gb|KCW91004.2| lcl|r", "gb|KCW91004.1|"),
        ("ref|KCW91004| gb|KCW91004.1| lcl|r", "lcl|r"),
        ("ref|KCW91004| gb|KCW91004.1| lcl|r", "gb|KCW91004.1|"),
    ] {
        for lines in [Described::Yes, Described::Maybe] {
            let ids = first.split(' ').chain([each; BATCHES]);
            let titled = ids.enumerate();
            let fasta: String = titled
                .map(|(n, id)| format!(">{id} q{n}\nACGT\n"))
                .collect();
            let read = parsed_queries(fasta.as_bytes());
            let in_first = read.len() - BATCHES;
            // (BLASTN refuses an accession with and without a version.)
            let mut scopes = noting_scopes("BLASTP");
            let (asked, end) = (std::cell::Cell::new(0), std::cell::Cell::new(0));
            let record = |h: usize| {
                asked.set(asked.get() + 1);
                read.get(h)
                    .filter(|_| h < end.get())
                    .map(QueryRecordRef::of)
            };
            let run = one_batch_run(&record, &writers);
            let mut seen = FoundShown::default();
            let mut kept = Vec::new();
            for to in in_first..=read.len() {
                let from = if to == in_first { 0 } else { to - 1 };
                scopes
                    .add_batch(&read[from..to], &vec![false; to - from], from)
                    .unwrap();
                end.set(to);
                asked.set(0);
                let keys = sequence.reported_keys();
                let looked = Looked {
                    lines,
                    ..Looked::NONE
                };
                seen.first_reports.note_described(keys, to - 1, looked);
                let checked = check(
                    &mut seen,
                    &sequence,
                    Named::Record(&named, OfSeveral::Refused),
                    (to - 1, 0),
                    &hsps,
                    &BatchQueries::Shown(&scopes),
                    &run,
                    "BLASTP",
                );
                assert!(checked.is_ok(), "{first} {each} {lines:?} {to}");
                let picks = &seen.first_reports.displays.as_ref().unwrap().read_picks;
                kept.push((asked.get(), picks.len()));
            }
            // The first batch reads its queries into the holders, the second the first lookup's again.
            let (late, last) = (&kept[2..], kept[BATCHES]);
            assert!(last.1 <= 2, "{first} {each} {lines:?}: {kept:?}");
            assert!(
                late.iter().all(|&of| of == last),
                "{first} {each} {lines:?}: {kept:?}"
            );
        }
    }
}

// Line RG-XT item qloc-ownid, P4 of the finds: a call of its own notes reads the run's queries on
// from the call before for the display ids first looked up at it, not from the first query again.
#[test]
fn a_later_calls_first_lookup_reads_on_from_the_call_before() {
    use crate::blastinput::query_batch::BatchQueries;
    const RECORDS: usize = 8;
    let writers = blastn_writers(FoundWriter::Pairwise);
    let ids = (0..2 * RECORDS).map(|n| format!("gb|KCW91{:03}.{}|", n / 2, n % 2 + 1));
    let fasta: String = (ids.chain(["lcl|r".to_string()]))
        .map(|id| format!(">{id} q\nACGTACGT\n"))
        .collect();
    let read = parsed_queries(fasta.as_bytes());
    let mut scopes = noting_scopes("BLASTN");
    for (at, query) in read.iter().enumerate() {
        let query = std::slice::from_ref(query);
        scopes.add_batch(query, &[false], at).unwrap();
    }
    // The queries read by the report of `reporting`, as BLASTN's batches hold them.
    let (asked, reporting) = (std::cell::Cell::new(0), std::cell::Cell::new(0));
    let record = |h: usize| {
        let found = read.get(h).filter(|_| h <= reporting.get())?;
        asked.set(asked.get() + 1);
        Some(QueryRecordRef::of(found))
    };
    let run = one_batch_run(&record, &writers);
    let mut first_reports = FirstReports::default();
    let mut reads = Vec::new();
    // The second version of each accession reports the record of its display id first.
    for n in 0..RECORDS {
        let query = 2 * n + 1;
        reporting.set(query);
        let sequence = subject(&format!("gi|{}|gb|KCW91{n:03}|", n + 1));
        let mut seen = FoundShown::default();
        seen.with_first_reports(std::mem::take(&mut first_reports));
        let looked = Looked {
            lines: Described::Yes,
            ..Looked::NONE
        };
        let keys = sequence.reported_keys();
        seen.first_reports.note_described(keys, query, looked);
        asked.set(0);
        check(
            &mut seen,
            &sequence,
            Named::Record(&id("lcl|named"), OfSeveral::Refused),
            (query, 0),
            &ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            },
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTN",
        )
        .unwrap();
        assert_eq!(seen.made.keys().copied().collect::<Vec<_>>(), [query]);
        reads.push(asked.get());
        first_reports = seen.take_first_reports();
    }
    // The first call reads its two queries for the handles too.
    assert!(
        reads[1..].iter().all(|&asked| asked == reads[1]),
        "{reads:?}"
    );
    assert!(reads[0] >= reads[1], "{reads:?}");
}

// Line RG-XT item qloc-ownid, reviews RVQLQ S1 and RVQLU N2, N5: a query that repeats an earlier
// one's accession and version under another handle is a sequence of its own to NCBI; LOSAT searches
// it in the first's letters and shows it with the first's title. A run of such a pair is refused where
// a record was found by its display id as one query of a later batch, in every format: the runs that
// were refused before (NCBI BLAST+ 2.17.0 and LOSAT v0.2.0, probes `a1.py` and `a2.py` of
// h/lead139/QLU, `k5.py` of h/lead139/RVQLU); every other is written as before. A repeat of one handle
// is no such query.
#[test]
fn a_find_of_a_later_batch_is_refused_beside_a_repeat_kept_apart() {
    let table = || FoundWriter::Table(None);
    let (own, name) = ("gi|91011|gb|KCW91004|", "gi|5|gb||NMX");
    let two = "gi|91011|gb|KCW91004| gi|91012|gb|KCW91005|";
    for (subjects, batches, wanted) in [
        (own, "lcl|r | gb|KCW91004.1| | gb|KCW91004.1|NMX", "=f!"),
        (own, "lcl|r | gb|KCW91004.1|NMX | gb|KCW91004.1|", "=f!"),
        (
            own,
            "lcl|r | gb|KCW91004.1| gb|KCW91004.1|NMX | lcl|s",
            "=ff",
        ),
        (own, "gb|KCW91004.1| | lcl|r | gb|KCW91004.1|NMX", "fff"),
        (own, "gb|KCW91004.1|NMX gb|KCW91004.1| lcl|r", "f"),
        (own, "ref|KCW91004.1| | gb|KCW91004.1|", "ff"),
        (own, "ref|KCW91004.1| gb|KCW91004.1|", "f"),
        (own, "lcl|r | gb|KCW91004.1| | gb|KCW91004.1|", "=ff"),
        (own, "gb|KCW91004.1| gb|KCW91004.1|", "f"),
        // One best id: NCBI shows the first in the second's section too.
        (
            own,
            "lcl|r gi|5|gb|KCW91004.1|NMX gi|5|gb|KCW91004.1|NMY",
            "f",
        ),
        // The first of the pair is in a batch where two versions match: no find of one query.
        (
            own,
            "lcl|r | gb|KCW91004.1| gb|KCW91004.2| | gb|KCW91004.1|NMX",
            "=ff",
        ),
        // Three queries of one id, two of them in the first's batch.
        (
            own,
            "lcl|r | gb|KCW91004.1| gb|KCW91004.1| | gb|KCW91004.1|",
            "=ff",
        ),
        // By a name, which one of the two alone has: the second, or the first.
        (name, "gb|KCW91004.1| | lcl|r | gb|KCW91004.1|NMX", "==!"),
        (name, "lcl|r | gb|KCW91004.1|NMX | gb|KCW91004.1|", "=f!"),
        (name, "gb|KCW91004.1|NMX | lcl|r | gb|KCW91004.1|", "fff"),
        // Two types of one prefix, digit count and version, which no pair is of, before or after
        // the later batch's find.
        (
            own,
            "gb|KCW91010.1| | emb|KCW91011.1| | gb|KCW91004.1|",
            "==!",
        ),
        (own, "lcl|r | gb|KCW91004.1| | emb|KCW91010.1|", "=f!"),
        // A repeat of the find in another type shows as the find but in the formats of `NamesIn`.
        (own, "lcl|r | gb|KCW91004.1| | emb|KCW91004.1|", "=ff"),
        (own, "gb|KCW91004.1| | emb|KCW91004.1|", "ff"),
        // Another record is found as the one query of a later batch, before or after the pair.
        (
            two,
            "lcl|r | gb|KCW91004.1| gb|KCW91004.1|NMX | gb|KCW91005.1|",
            "=f!",
        ),
        (
            two,
            "lcl|r | gb|KCW91004.1| gb|KCW91004.1|NMX gb|KCW91005.1|",
            "=!",
        ),
    ] {
        let run = (subjects, batches);
        for writer in [table(), FoundWriter::Pairwise] {
            assert_eq!(finds_by_batch(run, writer, false), wanted, "{run:?}");
        }
    }
    // Read before the search, the batches are resolved at once.
    for (subjects, batches, wanted) in [
        (own, "lcl|r | gb|KCW91004.1| | gb|KCW91004.1|NMX", "f"),
        (own, "ref|KCW91004.1| | gb|KCW91004.1|", "f"),
        (own, "lcl|r | gb|KCW91004.1| | gb|KCW91004.1|", "f"),
        (name, "gb|KCW91004.1| | gb|KCW91004.1|NMX", "!"),
        (name, "lcl|r | gb|KCW91004.1|NMX | gb|KCW91004.1|", "!"),
        (
            name,
            "lcl|r | gb|KCW91004.1|NMX | gb|KCW91005.1|NMX gb|KCW91004.1|",
            "f",
        ),
    ] {
        let run = (subjects, batches);
        for writer in [table(), FoundWriter::Pairwise] {
            assert_eq!(finds_by_batch(run, writer, true), wanted, "{run:?}");
        }
    }
}

// Line RG-XT item qloc-ownid, review RVQP P1, P6: what #2498 refused in every run (`refused_with_2498`)
// stays refused beside two queries that LOSAT shows as one, each format as its command line alone: beside a
// record that a query repeats too, by either id, and of several later queries of the id itself. Without such
// a pair, and where #2498 wrote the find, it is written. Of TBLASTX: BLASTN refuses two queries of one
// accession with and without a version by itself (`believed::duplicate_id`).
#[test]
fn what_was_refused_in_every_run_stays_so_beside_a_pair() {
    let (own, one) = ("gi|91011|gb|KCW91004|", "gb|KCW91004|");
    let mut wrong = Vec::new();
    for (subject, batches, in_table, in_lines, in_both) in [
        // The repeat of the record follows a query that the id matches weakly: by the Seq-align id,
        (one, "lcl|r | gb|KCW91004.1| | =gb|KCW91004|", "!", "!", "!"),
        (one, "gb|KCW91004.1| | =gb|KCW91004|", "!", "!", "!"),
        // by the display id, one of the run's first batch,
        (
            own,
            "gb|KCW91004.1| | =gi|91011|gb|KCW91004|",
            "f",
            "l",
            "l",
        ),
        // or of a later one, as which each format found it before the repeat was read.
        (
            own,
            "lcl|r | gb|KCW91004.1| | =gi|91011|gb|KCW91004|",
            "!",
            "!",
            "!",
        ),
        // One other query, or several, of the id itself follow such a query.
        (own, "gb|KCW91004.1| | gb|KCW91004|", "!", "!", "!"),
        (
            own,
            "gb|KCW91004.1| | gb|KCW91004| gb|KCW91004|",
            "f",
            "l",
            "l",
        ),
        // Several queries of a later batch: with the id itself by the Seq-align id, by the display id,
        (one, "lcl|r | gb|KCW91004| gb|KCW91004|", "!", "!", "!"),
        (own, "lcl|r | gb|KCW91004| gb|KCW91004|", "f", "l", "l"),
        // and those that it matches weakly, which the reports' check asks.
        (own, "lcl|r | gb|KCW91004.1| gb|KCW91004.2|", "f", "f", "f"),
        // Of the run's first batch.
        (one, "gb|KCW91004| gb|KCW91004|", "f", "f", "f"),
        (one, "=gb|KCW91004| | gb|KCW91004.1|", "f", "f", "f"),
    ] {
        let calls = [
            (vec![FoundWriter::Table(None)], in_table),
            (vec![FoundWriter::Pairwise], in_lines),
            (
                vec![FoundWriter::Pairwise, FoundWriter::Table(None)],
                in_both,
            ),
        ];
        for (writers, wanted) in calls {
            let shown = |pair: &str| {
                let batches = format!("{batches} | {pair}");
                finds_of_writers("TBLASTX", (subject, &batches), writers.clone(), false)
            };
            let mut ends = |pair: &str, wanted: &str| {
                let shown = shown(pair);
                if !shown.ends_with(wanted) {
                    let run = format!("{subject} {batches} | {pair} {writers:?}");
                    wrong.push(format!("{run}: {shown}, not {wanted}"));
                }
            };
            // A pair kept apart, or two of one series of accessions in other types, which no line shows.
            ends("lcl|p lcl|q", "f");
            ends("gb|KCW91010.1|KCNA gb|KCW91010.1|", wanted);
            if writers.len() == 1 {
                let wanted = if wanted == "l" { "f" } else { wanted };
                ends("gb|KCW91010.1| emb|KCW91011.1|", wanted);
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

// Line RG-XT item qloc-ownid, reviews RVQLK Q4 and RVQLQ R3: NCBI warns in the archive of a second
// masked query that asks for an id bound to the first, not of a repeat of the first with some of its
// ids alone (NCBI BLAST+ 2.17.0, probe `s3.py` of h/lead138/QLS; `arch1.py` of h/lead149/QLV), whose record a batch after the
// first gives as it was read.
#[test]
fn a_masked_repeat_of_a_query_binds_no_id_again() {
    let subject = subject("gi|91011|gb|KCW91004|");
    let writers = blastn_writers(FoundWriter::SubjectArchive);
    for (first, second, refused) in [
        ("gb|KCW91004.1|", "gb|KCW91004.1|", false),
        ("gi|5|gb|KCW91004.1|", "gb|KCW91004.1|", false),
        ("gb|KCW91004.1|emb|CAA11111.1|", "gb|KCW91004.1|", false),
        ("gb|KCW91004.1|", "ref|KCW91004.1|", false),
        ("gb|KCW91004.1|", "gb|KCW91004.2|", true),
        ("gi|5|gb|KCW91004.1|", "gi|6|gb|KCW91004.1|", true),
        ("gb|KCW91004.1|", "gi|5|gb|KCW91004.1|", true),
        // The first's synonyms hold its id without the name, the second's own, not another name.
        ("gb|KCW91004.1|KCNA", "gb|KCW91004.1|", false),
        ("gb|KCW91004.1|", "gb|KCW91004.1|KCNA", true),
        ("gb|KCW91004.1|KCNA", "gb|KCW91004.1|KCNB", true),
    ] {
        let queries = [first, second].map(|ids| (believed(ids), &b"query"[..], 8));
        let record = records(&queries);
        let run = one_batch_run(&record, &writers);
        let (mut seen, scopes) = (FoundShown::default(), noting_scopes("BLASTN"));
        for (batch, refused) in [false, refused].into_iter().enumerate() {
            seen.note_dusted(batch, [true], &scopes);
            let checked =
                check_dusted_archive(&mut seen, ([&subject], []), &scopes, &run, "BLASTN");
            assert_eq!(checked.is_err(), refused, "{first} then {second}");
        }
    }
    // NCBI has read the second's id by the first's set-up in one batch, and an id of a record before:
    // the synonyms of the first hold it then, whatever its name.
    let named = self::subject("gi|91011|gb|KCW91004.1|KCNB");
    for (first, second, subject, batches, refused) in [
        ("gb|KCW91004.1|", "gb|KCW91004.1|KCNA", &subject, 1, false),
        (
            "dbj|KCW91004.1|KCNA",
            "gb|KCW91004.1|KCNB",
            &subject,
            1,
            false,
        ),
        ("gb|KCW91004.1|", "gb|KCW91004.2|", &subject, 1, true),
        ("gb|KCW91004.1|", "gb|KCW91004.1|KCNB", &named, 2, false),
        ("gb|KCW91004.1|", "gb|KCW91004.1|KCNA", &named, 2, true),
    ] {
        let queries = [first, second].map(|ids| (believed(ids), &b"query"[..], 8));
        let record = records(&queries);
        let run = one_batch_run(&record, &writers);
        let (mut seen, scopes) = (FoundShown::default(), noting_scopes("BLASTN"));
        for batch in 0..batches {
            seen.note_dusted(batch, vec![true; 2 / batches], &scopes);
        }
        let checked = check_dusted_archive(&mut seen, ([subject], []), &scopes, &run, "BLASTN");
        assert_eq!(
            checked.is_err(),
            refused,
            "{first} then {second}, {batches}"
        );
    }
}

// Line RG-XT item X7-2g-R3, review RVI I1 (NCBI BLAST+ 2.17.0, 2026-12-30, rows
// `db.x72g.bn.dust_ver.sub.f11`): the archive writes a record that several queries match as the one that DUST
// bound its id to at the first batch's set-up, also where one query alone is masked, and none reports it.
#[test]
fn an_archived_record_is_the_query_that_dust_bound_its_id_to() {
    let subject = subject("gb|KCW91004|");
    let named = subject.alignment_id().clone();
    let writers = blastn_writers(FoundWriter::SubjectArchive);
    let read = parsed_queries(b">gb|KCW91004.1| q\nACGT\n>gb|KCW91004.2| q\nACGT\n");
    let record = |h: usize| read.get(h).map(QueryRecordRef::of);
    let run = one_batch_run(&record, &writers);
    for (masked, batch, refused) in [
        ([false, false], 2, false),
        ([true, false], 2, true),
        ([false, true], 2, false),
        // The second batch's set-up comes after the archive of the first, which looked the id up.
        ([false, true], 1, false),
    ] {
        let mut scopes = noting_scopes("BLASTN");
        let mut seen = FoundShown::default();
        for (at, records) in read.chunks(batch).enumerate() {
            let first = at * batch;
            scopes
                .add_batch(records, &vec![false; records.len()], first)
                .unwrap();
            let masked = masked[first..first + records.len()].iter().copied();
            seen.note_dusted(first, masked, &scopes);
        }
        // Of a second batch no record is given, whatever it masks.
        let archived = (batch == 2).then_some((&named, &subject));
        let checked =
            check_dusted_archive(&mut seen, ([&subject], archived), &scopes, &run, "BLASTN");
        assert_eq!(checked.is_err(), refused, "{masked:?} {batch}");
    }
}

// Line RG-XT item qloc-ownid: NCBI warns so too of an accession without its version that no record has,
// once it has read any id without a version of the accession's series (NCBI BLAST+ 2.17.0, `l10.txt` of
// h/lead151/QLY). LOSAT writes the archive without the warning, as before; a run with a find that was
// refused before stays refused.
#[test]
fn an_archive_that_lacks_a_synonym_warning_is_refused_beside_a_find() {
    let subject = subject("gi|91011|gb|KCW91004.1|");
    let writers = blastn_writers(FoundWriter::SubjectArchive);
    let pair = ["gb|KCW99010.1|KCNA", "gb|KCW99010.2|"];
    for (queries, other, refused) in [
        (pair, "gb|KCW91005|", true),
        (pair, "emb|KCW55555|", true),
        (["gb|KCW99010.2|", "emb|KCW99010.1|"], "gb|KCW91005|", true),
        (pair, "gb|KCW91005|NMX", false),
        (pair, "gb|KCW91005.1|", false),
        (pair, "gb|KCW910050|", false),
        (["gb|KCW99010.1|", "gb|KCW99011.1|"], "gb|KCW91005|", false),
        (["gb|KCW99010.1|", "ref|KCW99010.2|"], "gb|KCW91005|", false),
        // Every other type has a series of its own (`y10_cells.txt` of h/lead151/RVQLY/ws).
        (
            ["ref|NM_000010.1|", "ref|NM_000010.2|"],
            "ref|NM_000099|",
            true,
        ),
        (
            ["ref|NM_000010.1|", "ref|NM_000010.2|"],
            "ref|XM_000099|",
            false,
        ),
        (
            ["tpg|BK000010.1|", "tpg|BK000010.2|"],
            "tpg|BK000099|",
            true,
        ),
        (
            ["tpg|BK000010.1|", "tpg|BK000010.2|"],
            "tpe|BK000099|",
            false,
        ),
        (
            ["tpg|BK000010.1|", "tpg|BK000010.2|"],
            "gb|BK000099|",
            false,
        ),
        (["sp|P00010.1|", "sp|P00010.2|"], "sp|P00099|", false),
        (["prf|AB00010.1|", "prf|AB00010.2|"], "prf|AB00099|", false),
    ] {
        let fasta = [&queries[..], &[other]].concat();
        let fasta: String = fasta.iter().map(|id| format!(">{id} q\nACGT\n")).collect();
        let read = parsed_queries(fasta.as_bytes());
        let record = |h: usize| read.get(h).map(QueryRecordRef::of);
        let run = one_batch_run(&record, &writers);
        for find in [true, false] {
            let refused = refused && find;
            for database in [true, false] {
                let range = crate::blastinput::seq_range::SequenceRange { from: 0, to: 3 };
                let mut scopes = noting_scopes("BLASTN").with_query_range(Some(range));
                scopes.add_batch(&read, &[false; 3], 0).unwrap();
                let shown = scopes.ids_under_range().unwrap();
                let refuses_find = find && shown.note_find(RefusedFormats::Every).refuses_every();
                assert!(!refuses_find, "{queries:?} {other}");
                let mut seen = FoundShown::default();
                seen.note_dusted(0, [true, true, false], &scopes);
                let checked = match database {
                    true => check_unposted_synonyms(&mut seen, (0, record), &scopes),
                    false => {
                        check_dusted_archive(&mut seen, ([&subject], []), &scopes, &run, "BLASTN")
                    }
                };
                assert_eq!(checked.is_err(), refused, "{queries:?} {other} {find}");
            }
        }
    }
}

// Line RG-XT item qloc-ownid, review RVQLJ N4: a query that repeats the `-subject` record, beside
// another that its display id matches weakly, is written as the record also by a check that holds
// its own batch's records alone: the run's keys tell which of the two the first lookup took
// (`QueryScopes::taken_at`), and nothing is read of an earlier batch's query.
#[test]
fn a_repeat_of_a_subject_record_is_written_without_the_records_of_the_batches_before() {
    for (batches, wanted) in [
        (".1u | tr", "="),
        (".1u | tr | qr", "=="),
        ("qr | .1u | tr", "=="),
        ("tr | .1r", "=="),
        ("tu | .1s qr", "="),
        // The other query, taken before the repeat was read, is refused where its record is not
        // held: its title is.
        (".1r | tr", "0!"),
    ] {
        for lookup in [DisplayLookup::Lines, DisplayLookup::Rows] {
            for ahead in [true, false] {
                let shown = described_over_batches(batches, (ahead, false), lookup);
                let refused = ahead && wanted.contains('!') && shown.ends_with('!');
                assert!(shown == wanted || refused, "{batches}: {shown}");
            }
        }
    }
}

// `Described::in_all`: whether every format of a call writes the line, some or none.
#[test]
fn a_description_line_is_told_where_every_format_writes_it_or_none() {
    let of = |formats: Option<&[bool]>| Described::in_all(formats, |&written| written);
    assert_eq!(of(None), Described::Maybe);
    assert_eq!(of(Some(&[true, true])), Described::Yes);
    assert_eq!(of(Some(&[false])), Described::No);
    assert_eq!(of(Some(&[true, false])), Described::Maybe);
}

// Line RG-XT item qloc-ownid, review RVQLK M3: a query that repeats the record, in a batch that the
// scope does not hold yet though the read met it, does not hide the query that the record's id
// matches weakly in this batch (NCBI BLAST+ 2.17.0 tblastx: probe `twx_skip` of h/lead137/RVQLK).
#[test]
fn a_repeat_of_a_later_batch_hides_no_weak_find() {
    let program = (crate::blastinput::app::Program::Tblastx, "TBLASTX");
    let pair = ("gb|KCW91004|", "=gb|KCW91004| ; gb|KCW91004.1|");
    let finds = resolve_subject_finds(pair, vec![FoundWriter::Table(None)], program).unwrap();
    assert_eq!(finds.finds(), &[4]);
    assert!(matches!(finds.check_name(4), Some(Named::Record(..))));
}

/// The resolution of a batch's `-subject` record 4 (`SubjectFinds::resolve`) for a pair of the
/// probe's cells, `(subject ids, query ids)`, the run's `writers` and `program`. The subjects
/// after the first, separated by a space, are other `-subject` records of the scope (not resolved);
/// a leading `~`: a record whose id is generated (`lcl|Subject_N`, read without a mark).
fn resolve_subject_finds(
    pair: (&str, &str),
    writers: Vec<FoundWriter<'static>>,
    program: (crate::blastinput::app::Program, &str),
) -> Result<crate::blastinput::query_batch::SubjectFinds, crate::blastinput::query_batch::RefusedFind>
{
    resolve_subject_finds_with(pair, writers, program, WrittenFinds::All)
}

/// [`resolve_subject_finds`] of a program whose find rule is `finds`.
fn resolve_subject_finds_with(
    (subject_ids, query_ids): (&str, &str),
    writers: Vec<FoundWriter<'static>>,
    program: (crate::blastinput::app::Program, &str),
    finds: WrittenFinds,
) -> Result<crate::blastinput::query_batch::SubjectFinds, crate::blastinput::query_batch::RefusedFind>
{
    resolve_subject_finds_in((subject_ids, query_ids), writers, program, finds).0
}

/// [`resolve_subject_finds_with`], and the run's scopes, which noted the ids of its batches
/// (`QueryScopes::ids_of_several`).
fn resolve_subject_finds_in(
    (subject_ids, query_ids): (&str, &str),
    writers: Vec<FoundWriter<'static>>,
    program: (crate::blastinput::app::Program, &str),
    finds: WrittenFinds,
) -> (
    Result<
        crate::blastinput::query_batch::SubjectFinds,
        crate::blastinput::query_batch::RefusedFind,
    >,
    crate::blastinput::query_batch::QueryScopes,
) {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes, SubjectFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let scope = Arc::new(IdScope::new());
    let mut subjects = subject_ids.split(' ');
    let first_subject = subjects.next().unwrap();
    let subject_record = believed(first_subject.trim_start_matches('~'));
    let subject_mark = if first_subject.starts_with('~') {
        None
    } else {
        mark(b"MKW")
    };
    scope.add_record(&subject_record.ids, subject_mark, "subject");
    for other in subjects {
        scope.add_record(&believed(other).ids, mark(b"MKW"), "subject");
    }
    // The queries, separated by a space; those after a `/` are a later batch's (a leading `/`:
    // a call after others of one run, which holds none of the run's first batch); those
    // before a `;`, the queries of the calls before, which the run's scope holds and the
    // call's does not. A leading `=`: one that repeats the first subject.
    let (before, query_ids) = query_ids.split_once(" ; ").unwrap_or(("", query_ids));
    let read = |ids: &str| {
        let letters = if ids.starts_with('=') { b"MKW" } else { b"MKV" };
        let believed = believed(ids.trim_start_matches('='));
        scope.add_record(&believed.ids, mark(letters), "query");
        believed
    };
    for ids in before.split(' ').filter(|ids| !ids.is_empty()) {
        read(ids);
    }
    let first = query_ids
        .split(' ')
        .position(|ids| ids == "/")
        .unwrap_or_else(|| query_ids.split(' ').count());
    let (mut queries, mut batches) = (Vec::new(), vec![(0, 0)]);
    for ids in query_ids.split(' ') {
        match ids {
            "/" => batches.push((queries.len(), queries.len())),
            _ => queries.push((read(ids), &b"query"[..], 3)),
        }
    }
    let record = records(&queries);
    let index = crate::blastinput::query_batch::index_for_finds(
        queries.iter().map(|(query, ..)| ("", Some(query))),
    );
    let reported = ParsedSubject::of_record(&subject_record, b"subject");
    let writers = FoundWriters {
        program: program.0,
        writers,
        search_reads: SearchReads::None,
        finds,
        alone: false,
        split: false,
    };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_subject_ids(Some(&scope));
    let ends = batches.iter().skip(1).map(|&(first, _)| first);
    for (&(start, _), end) in batches.iter().zip(ends.chain([queries.len()])) {
        if start < end {
            let batch = queries[start..end].iter();
            let _ = scopes.add_batch_ids(batch.map(|(query, ..)| (Some(query), 3)), start);
        }
    }
    let resolved = SubjectFinds::resolve(
        &scope,
        crate::seqid::relation::QueryFinds::Index(&index),
        (
            first..queries.len(),
            scopes.read_items(true).1.of_batches(&batches),
        ),
        [(4, &reported)],
        &record,
        &writers,
        program.1,
    );
    (resolved, scopes)
}

// Line RG-XT item X7-6 (DESIGN §3.2): the resolution of a batch's `-subject` records that the
// scope finds as a query with other contents, rule by rule: none in a run whose reads found none;
// else BLASTX's and TBLASTN's mapper (1), the `-subject` archive (2) and a pairwise or
// query-anchored report that writes no such find (3) refuse, in the words of the read naming the
// found query's id; else the record is found.
#[test]
fn subject_finds_resolve_the_records_found_as_another_query() {
    use crate::blastinput::app::Program;
    use crate::seqid::id_scope::subject_find_refusal;
    let resolve_finds = resolve_subject_finds;
    let resolve = |pair: (&str, &str), writers: Vec<FoundWriter<'static>>, program| {
        resolve_finds(pair, writers, program)
            .map(|finds| {
                (
                    finds.finds().to_vec(),
                    finds.named(4).cloned(),
                    finds.named(3).cloned(),
                )
            })
            .map_err(|refused| refused.error.to_string())
    };
    let own = ("lcl|kco1", "lcl|kco1");
    let display = ("gi|91008|lcl|kcd8", "lcl|kcd8");
    let blastp = (Program::Blastp, "BLASTP");
    let blastx = (Program::Blastx, "BLASTX");
    let words = |text: &str, program| subject_find_refusal(&id(text), program).to_string();
    // Nothing differs (an ordinary run, whose ids differ): no find, no allocation.
    let none = resolve(
        ("lcl|kco1", "lcl|kco2"),
        vec![FoundWriter::Table(None)],
        blastp,
    )
    .unwrap();
    assert_eq!(none, (Vec::new(), None, None));
    // Found, by the Seq-align id and by the display id: the find list and the id named.
    for (pair, named) in [(own, "lcl|kco1"), (display, "lcl|kcd8")] {
        assert_eq!(
            resolve(pair, vec![FoundWriter::Table(None)], blastp),
            Ok((vec![4], Some(id(named)), None)),
            "{pair:?}"
        );
    }
    // A weak find (an accession without a version) names the query's id; several queries found
    // that of the one that NCBI's scope takes, the later version (line RG-XT item X7-2g-R3).
    let weak = ("gb|KCW91004|", "gb|KCW91004.1|");
    let several = ("gb|KCW91004|", "gb|KCW91004.1| gb|KCW91004.2|");
    let reversed = ("gb|KCW91004|", "gb|KCW91004.2| gb|KCW91004.1|");
    for (pair, named) in [
        (weak, "gb|KCW91004.1|"),
        (several, "gb|KCW91004.2|"),
        (reversed, "gb|KCW91004.2|"),
    ] {
        assert_eq!(
            resolve(pair, vec![FoundWriter::Table(None)], blastp),
            Ok((vec![4], Some(id(named)), None)),
            "{pair:?}"
        );
    }
    // BLASTX's archive: the mapper refuses the weak find (rule 1), and several queries, whose
    // later version it takes for the record, are refused without a numbered query (rule 2),
    // naming the first query read that the scope finds as the record, as the read's refusal did
    // (review R-a of #1991, F2).
    for (pair, named) in [
        (weak, "gb|KCW91004.1|"),
        (several, "gb|KCW91004.1|"),
        (reversed, "gb|KCW91004.2|"),
    ] {
        assert_eq!(
            resolve(pair, vec![FoundWriter::SubjectArchive], blastx),
            Err(words(named, "BLASTX")),
            "{pair:?}"
        );
    }
    // 1. BLASTX and TBLASTN: the mapper takes the record and the query for one sequence.
    for program in [(Program::Blastx, "BLASTX"), (Program::Tblastn, "TBLASTN")] {
        assert_eq!(
            resolve(own, vec![FoundWriter::Table(None)], program),
            Err(words("lcl|kco1", program.1)),
            "{program:?}"
        );
    }
    // 2. The `-subject` archive (BLASTX's, whose mapper refuses an own find and a weak find by an
    // accession first: rule 1 above) writes a display find as the record (BLASTP's archive and
    // the finds it writes: `the_subject_archive_keeps_...`).
    assert_eq!(
        resolve(display, vec![FoundWriter::SubjectArchive], blastx),
        Ok((vec![4], Some(id("lcl|kcd8")), None))
    );
    // 3. A pairwise report that refuses the find (TBLASTX's), or that does not write the found
    // query's title (a display find beside psiblast's next PSSM, or of a program that refuses).
    let tblastx = (Program::Tblastx, "TBLASTX");
    assert_eq!(
        resolve(own, vec![FoundWriter::Pairwise], tblastx),
        Err(words("lcl|kco1", "TBLASTX"))
    );
    assert_eq!(
        resolve(display, vec![FoundWriter::Anchored], tblastx),
        Err(words("lcl|kcd8", "TBLASTX"))
    );
    assert_eq!(
        resolve(own, vec![FoundWriter::Pairwise], blastp),
        Ok((vec![4], Some(id("lcl|kco1")), None))
    );
    assert_eq!(
        resolve(display, vec![FoundWriter::Anchored], blastp),
        Ok((vec![4], Some(id("lcl|kcd8")), None))
    );
    // A query of a later batch than the run's first found by the Seq-align id is refused in a
    // report that writes finds; a find of the first batch's query stays (review R-b of #1991,
    // FINDING 1). So is a weak find there, and any find of a call after others of one run. A find
    // by the display id passes: the description lines alone look it up, whose check follows the
    // first lookup (line RG-XT item qloc-ownid).
    assert_eq!(
        resolve(
            ("gi|91008|lcl|kcd8", "lcl|qa / lcl|kcd8"),
            vec![FoundWriter::Pairwise],
            blastp
        ),
        Ok((vec![4], Some(id("lcl|kcd8")), None))
    );
    for (pair, named) in [
        (("lcl|kco1", "lcl|qa / lcl|kco1"), "lcl|kco1"),
        (("gi|91008|lcl|kcd8", "/ lcl|kcd8"), "lcl|kcd8"),
        (("gi|91008|lcl|kcd8", "/ lcl|kcd8 lcl|kcd8"), "lcl|kcd8"),
        (
            ("gb|KCW91004|", "lcl|qa / gb|KCW91004.1|"),
            "gb|KCW91004.1|",
        ),
        (("lcl|kco1", "/ lcl|kco1"), "lcl|kco1"),
        // A record whose id is generated, and a weak pair that the weak keys alone make (review
        // RR-a3 of #1991, N3).
        (
            ("~lcl|Subject_1", "lcl|qa / lcl|Subject_1"),
            "lcl|Subject_1",
        ),
        (("pir|AB12|", "lcl|qa / pir||AB12"), "pir||AB12"),
    ] {
        assert_eq!(
            resolve(pair, vec![FoundWriter::Table(None)], blastp),
            Err(words(named, "BLASTP")),
            "{pair:?}"
        );
    }
    assert_eq!(
        resolve(
            ("lcl|kco1", "lcl|kco1 / lcl|qa"),
            vec![FoundWriter::Table(None)],
            blastp
        ),
        Ok((vec![4], Some(id("lcl|kco1")), None))
    );
    // Several queries of a later batch found: as in the first batch, the find names the first
    // query read that the scope finds as the record, and `check` refuses it where a report looks the
    // record up. So those with the record's id itself, which are searched themselves where none does
    // (row `db.qlo.bn.sub.ownrep.f8`).
    for (queries, named) in [
        ("lcl|qa / gb|KCW91004.1| gb|KCW91004.2|", "gb|KCW91004.1|"),
        (
            "lcl|qa / gb|KCW91004.1| gb|KCW91004.2| lcl|qb",
            "gb|KCW91004.1|",
        ),
        ("lcl|qa / gb|KCW91004.1| / gb|KCW91004.2|", "gb|KCW91004.1|"),
        ("gb|KCW91004.1| / gb|KCW91004.2|", "gb|KCW91004.1|"),
        ("lcl|qa / gb|KCW91004| gb|KCW91004|", "gb|KCW91004|"),
    ] {
        for subject in ["gb|KCW91004|", "gi|990001|gb|KCW91004|"] {
            for writer in [FoundWriter::Table(None), FoundWriter::Pairwise] {
                assert_eq!(
                    resolve((subject, queries), vec![writer], blastp),
                    Ok((vec![4], Some(id(named)), None)),
                    "{subject} {queries}"
                );
            }
        }
    }
    // ... and not a query read before them that the scope finds as another `-subject` record
    // (`lcl|kco1`, whose own find is written; fix round F4 of #1991, input `sev`), in the first
    // batch or a later one.
    for (queries, named) in [
        ("lcl|kco1 / gb|KCW91004.1| gb|KCW91004.2|", "gb|KCW91004.1|"),
        ("lcl|kco1 gb|KCW91004.2| gb|KCW91004.1|", "gb|KCW91004.2|"),
    ] {
        assert_eq!(
            resolve(
                ("gb|KCW91004| lcl|kco1", queries),
                vec![FoundWriter::Table(None)],
                blastp
            ),
            Ok((vec![4], Some(id(named)), None)),
            "{queries}"
        );
    }
    // Fix round F4 of #1991 (review RR-a3, N3; RR3-b, N3): a record whose id is generated
    // (`lcl|Subject_1`, read without a mark) and a weak pair that the weak keys alone make
    // (superset only: a `pir` accession that packs, which `relation::weak_match_holds` refuses)
    // are found as the first batch's query, as an own and a weak find (the reports' `check`
    // judges the weak one as a database sequence's).
    let generated = ("~lcl|Subject_1", "lcl|Subject_1");
    let superset = ("pir|AB12|", "lcl|qa pir||AB12");
    for (pair, named) in [(generated, "lcl|Subject_1"), (superset, "pir||AB12")] {
        assert_eq!(
            resolve(pair, vec![FoundWriter::Table(None)], blastp),
            Ok((vec![4], Some(id(named)), None)),
            "{pair:?}"
        );
    }
    // The queries whose letters a report reads in a record's place (`SubjectFinds::queries`): the
    // found query's number for a find of one query, by the Seq-align id (own, weak, weak by the
    // weak keys alone) or by the display id; of several queries, that of the one that NCBI's
    // scope takes (the later version, the first added of one id), and none where it is in a later
    // batch or the ids tell none (which `check` refuses: `check_name`), or for a refused find. With
    // whether the run's ids refuse that find in a table, and in a Seq-annot (`ShownIds`).
    let several_of = |pair| {
        let table = vec![FoundWriter::Table(None)];
        let (finds, scopes) = resolve_subject_finds_in(pair, table, blastp, WrittenFinds::All);
        let finds = finds.unwrap();
        let Some(Named::Record(_, several)) = finds.check_name(4) else {
            panic!("{pair:?}");
        };
        let verdict = (scopes.ids_of_several().unwrap()).note_find(RefusedFormats::Every);
        let refused =
            [FoundWriter::Table(None), FoundWriter::Annots].map(|writer| verdict.refuses(&writer));
        (finds.queries().to_vec(), several, refused)
    };
    let (told, untold) = (OfSeveral::FirstAdded, OfSeveral::Refused);
    let (shown, other, spelled) = ([false; 2], [true; 2], [false, true]);
    let alike = "gb|KCW91004.1|NAMEA gb|KCW91004.1|NAMEB";
    for (pair, found) in [
        (several, (vec![1], told, shown)),
        (reversed, (vec![0], told, shown)),
        (
            ("lcl|kco1", "lcl|qa lcl|kco1 lcl|kco1"),
            (vec![1], told, shown),
        ),
        // A find by the display id, which the lines' and SAM's check resolves.
        (
            ("gi|91008|lcl|kcd8", "lcl|kcd8 lcl|kcd8"),
            (vec![], untold, shown),
        ),
        (
            ("gb|KCW91004|", "gb|KCW91004.2| / gb|KCW91004.1|"),
            (vec![0], told, shown),
        ),
        (
            ("gb|KCW91004|", "gb|KCW91004.1| / gb|KCW91004.2|"),
            (vec![], untold, shown),
        ),
        (("gb|KCW91004|", alike), (vec![], untold, other)),
        // Queries that do not show the ids that NCBI's scope shows for them: one read as the repeat
        // of another handle, also for a record that only the first query matches, which the check
        // can find for both; one whose handle the record spells otherwise. A repeat in another
        // spelling than the record's shows the first query's id, the record's.
        (("gb||NAMEA", alike), (vec![0], told, other)),
        (
            ("gb||NAMEA", "gb|KCW91004.1|NAMEA gb|KCW91004.2|NAMEB"),
            (vec![0], told, shown),
        ),
        (
            ("emb|KCW91004.1|", "gb|KCW91004.1| gb|KCW91004.1|"),
            (vec![0], told, other),
        ),
        (
            ("emb|KCW91004.1|", "gb|KCW91004.1|"),
            (vec![0], told, other),
        ),
        (
            ("gb|KCW91004.1|", "gb|KCW91004.1| emb|KCW91004.1|"),
            (vec![0], told, spelled),
        ),
        (
            ("gb|KCW91004.1|", "gb|KCW91004.1| gb|kcw91004.1|"),
            (vec![0], told, shown),
        ),
        // Another accession of the record's prefix, number of digits and version has its type,
        // whichever batch brings it (review RVR3H H2).
        (
            (
                "gb|KCW91004.1|",
                "gb|KCW91004.1| gb|KCW91004.1| emb|KCW91009.1|",
            ),
            (vec![0], told, other),
        ),
        (
            (
                "gb|KCW91004.1|",
                "gb|KCW91004.1| gb|KCW91004.1| / emb|KCW91009.1|",
            ),
            (vec![0], told, other),
        ),
        (
            (
                "gb|KCW91004.1|",
                "gb|KCW91004.1| gb|KCW91004.1| emb|KCW91009.2|",
            ),
            (vec![0], told, shown),
        ),
        // The letter case of an accession or a local id is each id's own; that of a name is the
        // record's.
        (
            ("gb|kcw91004.1|", "gb|KCW91004.1| gb|KCW91004.1|"),
            (vec![0], told, shown),
        ),
        (("lcl|KCO1", "lcl|kco1 lcl|kco1"), (vec![0], told, shown)),
        (("gb||namea", "gb||NAMEA gb||NAMEA"), (vec![0], told, other)),
        // One query, which NCBI's scope does not take: another one holds the record's accession.
        (
            ("emb|KCW91004|NAMEC", "gb|KCW91004.1| gb|KCW91004|"),
            (vec![1], untold, other),
        ),
    ] {
        assert_eq!(several_of(pair), found, "{pair:?}");
    }
    let queries_of = |pair| {
        resolve_finds(pair, vec![FoundWriter::Table(None)], blastp)
            .map(|finds| finds.queries().to_vec())
            .map_err(|refused| (refused.query, refused.found.queries().to_vec()))
    };
    for (pair, queries) in [
        (own, Ok(vec![0_usize])),
        (("lcl|kco1", "lcl|qa lcl|kco1"), Ok(vec![1])),
        (display, Ok(vec![0])),
        (weak, Ok(vec![0])),
        (superset, Ok(vec![1])),
        (generated, Ok(vec![0])),
        (("lcl|kco1", "lcl|qa / lcl|kco1"), Err((Some(1), vec![]))),
    ] {
        assert_eq!(queries_of(pair), queries, "{pair:?}");
    }
    // A call after others of one run (a leading `/`) whose queries do not find a record that the
    // run's scope finds as a query of a call before (`unseen`): refused, naming the record's id,
    // with no found query; a later batch whose queries do not find it resolves nothing.
    let unseen = resolve_finds(
        ("lcl|kco1", "lcl|kco1 ; / lcl|qa"),
        vec![FoundWriter::Table(None)],
        blastp,
    )
    .expect_err("refused");
    assert_eq!(
        (unseen.query, unseen.error.to_string()),
        (None, words("lcl|kco1", "BLASTP"))
    );
    assert_eq!(
        resolve(
            ("lcl|kco1", "lcl|kco1 ; lcl|qa / lcl|qb"),
            vec![FoundWriter::Table(None)],
            blastp
        ),
        Ok((Vec::new(), None, None))
    );
}

// Line RG-XT item X7-6 fix round F2 (review R-a2 of #1991, F3): two queries with a `-subject`
// record's id, in both orders. The scope keeps the first query's mark for the id
// (`IdScope::add_record`): the record's contents first (G1, then a query that differs) is the
// record's own query, no find, written as itself (NCBI's scope finds the first query, of the
// record's contents); a query that differs first (G2) finds the record as the first of several
// queries (line RG-XT item X7-2g-R3), which `check` notes.
#[test]
fn two_queries_with_a_subject_records_id_follow_the_first_query() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{BatchQueries, SubjectFinds};
    use crate::seqid::id_scope::{subject_find_refusal, IdScope, RecordMark};
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let subject_record = believed("lcl|kco1");
    let reported = ParsedSubject::of_record(&subject_record, b"subject");
    let queries = [
        (believed("lcl|kco1"), &b"first"[..], 3),
        (believed("lcl|kco1"), &b"second"[..], 3),
    ];
    let record = records(&queries);
    let index = crate::blastinput::query_batch::index_for_finds(
        queries.iter().map(|(query, ..)| ("", Some(query))),
    );
    let writers = FoundWriters {
        program: Program::Blastp,
        writers: vec![FoundWriter::Table(None)],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let resolve = |letters: [&[u8]; 2]| {
        let scope = IdScope::new();
        scope.add_record(&subject_record.ids, mark(b"MKW"), "subject");
        for ((query, ..), letters) in queries.iter().zip(letters) {
            scope.add_record(&query.ids, mark(letters), "query");
        }
        assert!(scope.differs(), "{letters:?}");
        let finds = SubjectFinds::resolve(
            &scope,
            crate::seqid::relation::QueryFinds::Index(&index),
            // The run's first batch holds both.
            (queries.len()..queries.len(), Default::default()),
            [(4, &reported)],
            &record,
            &writers,
            "BLASTP",
        )
        .unwrap();
        (finds.finds().to_vec(), finds.named(4).cloned())
    };
    // G1: the first query is the record's contents, the second differs.
    assert_eq!(resolve([b"MKW", b"MKV"]), (Vec::new(), None));
    // G2: the first query differs: a find of both, named by the first.
    let named = id("lcl|kco1");
    assert_eq!(resolve([b"MKV", b"MKW"]), (vec![4], Some(named.clone())));
    // ... whose first `check` notes, or refuses in the read's words where the resolution of the
    // finds tells no query (`OfSeveral::Refused`).
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let fasta: &[u8] = b">lcl|kco1 first\nMKV\n>lcl|kco1 second\nMKW\n";
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = noting_scopes("BLASTP");
    scopes.add_batch(&input, &[false; 2], 0).unwrap();
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers: Some(&writers),
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let judged = |several| {
        let mut seen = FoundShown::default();
        let judged = check(
            &mut seen,
            &reported,
            Named::Record(&named, several),
            (0, 4),
            &ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            },
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        );
        (judged.map_err(|refusal| refusal.to_string()), seen)
    };
    let (written, seen) = judged(OfSeveral::FirstAdded);
    assert_eq!(written, Ok(()));
    let title = |bioseq: &FoundBioseq| bioseq.record.deflines()[0].title.clone();
    assert_eq!(seen.of(0, 4).and_then(title), Some(b"first".to_vec()));
    let (refused, seen) = judged(OfSeveral::Refused);
    let words = subject_find_refusal(&named, "BLASTP").to_string();
    assert_eq!(refused, Err(words));
    assert!(seen.is_empty());
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
// A `-subject` record beside a query with its id itself in a later batch than another query that the id
// matches weakly (line RG-KB; rows `db.x76.*.hid_later.*`, `db.x76.blastp.hid_empty.f6.reject`): where
// the later query has other contents, a find of the earlier one, refused at that one's batch, but for
// TBLASTN at the later one's; where it repeats the record, the reports' check tells which of the two the
// first lookup took (rows `db.qlo.bp.sub.twin.weakfirst.f11`, `db.qlo.tx.sub.weaklater.*`).
#[test]
fn a_later_query_with_a_subject_records_id_hides_the_find_of_an_earlier_one() {
    use crate::blastinput::app::Program;
    use crate::seqid::id_scope::subject_find_refusal;
    let blastp = (Program::Blastp, "BLASTP");
    let words = |text: &str, program| subject_find_refusal(&id(text), program).to_string();
    let subject = "gb|KCW91004|";
    let resolve = |queries, writer, program| {
        resolve_subject_finds((subject, queries), vec![writer], program)
            .map(|finds| {
                let twin = matches!(finds.check_name(4), Some(Named::Twin(_)));
                (finds.finds().to_vec(), twin)
            })
            .map_err(|refused| (refused.query, refused.error.to_string()))
    };
    let table = || FoundWriter::Table(None);
    let named = || words("gb|KCW91004.1|", "BLASTP");
    let (find, twin) = (|| Ok((vec![4], false)), || Ok((vec![4], true)));
    for (queries, expected) in [
        ("gb|KCW91004.1| / gb|KCW91004|", Err((Some(0), named()))),
        (
            "lcl|qa gb|KCW91004.1| / lcl|qb / gb|KCW91004|",
            Err((Some(1), named())),
        ),
        (
            "lcl|qa / gb|KCW91004.1| / gb|KCW91004|",
            Err((Some(1), named())),
        ),
        // Of the found query's batch or of one before, the later query is the find itself.
        ("gb|KCW91004.1| gb|KCW91004|", find()),
        ("gb|KCW91004| / gb|KCW91004.1|", find()),
        // One that repeats the record.
        ("gb|KCW91004.1| / =gb|KCW91004|", twin()),
        ("lcl|qa / gb|KCW91004.1| / =gb|KCW91004|", twin()),
        ("gb|KCW91004.1| =gb|KCW91004|", twin()),
        ("=gb|KCW91004| / gb|KCW91004.1|", twin()),
        // The repeat is of a batch that is not searched: the scope does not hold it.
        ("=gb|KCW91004| ; gb|KCW91004.1|", find()),
        // A call after others of one run: refused, but not where no query may hold it weakly.
        (
            "gb|KCW91004.1| ; / =gb|KCW91004|",
            Err((Some(0), words(subject, "BLASTP"))),
        ),
    ] {
        assert_eq!(resolve(queries, table(), blastp), expected, "{queries}");
    }
    // The same where another pair of the run differs (`lcl|kco1`): only a query that may hold the
    // record weakly by another id refuses it (a name alone matches itself).
    for (subject, queries, named) in [
        (
            "gb|KCW91004|",
            "lcl|kco1 gb|KCW91005.1| ; / =gb|KCW91004|",
            None,
        ),
        (
            "gb|KCW91004|",
            "lcl|kco1 gb|KCW91004.1| ; / =gb|KCW91004|",
            Some("gb|KCW91004|"),
        ),
        ("gb||KCWNAME", "lcl|kco1 =gb||KCWNAME ; / lcl|qa", None),
        (
            "gb||KCWNAME",
            "lcl|kco1 ; / =gb||KCWNAME =gb||KCWNAME",
            None,
        ),
        (
            "gb||KCWNAME",
            "lcl|kco1 emb||KCWNAME ; / =gb||KCWNAME",
            Some("gb||KCWNAME"),
        ),
        (
            "gb||KCWNAME",
            "lcl|kco1 =gb||KCWNAME ; / emb||KCWNAME",
            Some("emb||KCWNAME"),
        ),
    ] {
        let resolved = resolve_subject_finds(
            (&format!("{subject} lcl|kco1"), queries),
            vec![table()],
            blastp,
        )
        .map(|finds| finds.finds().to_vec())
        .map_err(|refused| refused.error.to_string());
        let expected = named.map_or(Ok(vec![]), |named| Err(words(named, "BLASTP")));
        assert_eq!(resolved, expected, "{subject} {queries}");
    }
    // TBLASTN's refusal is at the batch of the later query with the record's id (NCBI's remap may
    // end the run in a batch before), alike in every format; BLASTX's at the found query's.
    for writer in [table(), FoundWriter::Pairwise, FoundWriter::SubjectArchive] {
        let queries = "gb|KCW91004.1| / lcl|qa / gb|KCW91004|";
        for (program, stop) in [
            ((Program::Tblastn, "TBLASTN"), 2),
            ((Program::Blastx, "BLASTX"), 0),
        ] {
            assert_eq!(
                resolve(queries, writer, program),
                Err((Some(stop), words("gb|KCW91004.1|", program.1))),
                "{writer:?} {}",
                program.1
            );
        }
    }
}

// Line DBID item s7v: the `-subject` records of one weak id family where a report makes titles
// (`FoundWriter::makes_titles`).
mod pairs_with_an_untitled_record {
    use super::*;
    use crate::blastinput::app::Program;
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::blastinput::query_batch::{index_for_finds, RunReads, SubjectFinds};
    use crate::seqid::id_scope::IdScope;

    const TITLED_PAIR: &str = ">gb|LOCUSV| a\nMKV\n>gb|LOCUSV.1| b\nMKW\n";
    const NAMED_PAIR: &str = ">gb|AB000001.1|LOCN a\nMKV\n>gb||LOCN b\nMKW\n";

    /// The scope of the records `subjects` and `queries` as BLASTP reads them, and the records.
    fn read_records(
        subjects: &str,
        queries: &str,
    ) -> (
        std::sync::Arc<IdScope>,
        Vec<ParsedSubject>,
        Vec<crate::record::FastaRecord>,
    ) {
        let scope = std::sync::Arc::new(IdScope::new());
        let read = |config: ReaderConfig, fasta: &str| {
            let config = config.with_parse_deflines(true);
            let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
            source.set_id_scope(Some(scope.clone()));
            read_all(&mut source, &mut |_| Ok(())).unwrap()
        };
        let subjects = read(ReaderConfig::subject("BLASTP", true, false), subjects);
        let queries = read(ReaderConfig::query("BLASTP", true, false), queries);
        let subjects: Vec<_> = subjects
            .iter()
            .map(|record| ParsedSubject::of_record(record.believed().unwrap(), &record.title))
            .collect();
        (scope, subjects, queries)
    }

    /// BLASTP's resolution of the records `subjects` and the one batch `queries`: the refused
    /// query, the refusal and whether it is of a made title.
    fn refusal(
        subjects: &str,
        queries: &str,
        writers: Vec<FoundWriter<'static>>,
        finds: WrittenFinds,
    ) -> Option<(Option<usize>, String, bool)> {
        let (scope, subjects, queries) = read_records(subjects, queries);
        SubjectFinds::resolve(
            &scope,
            crate::seqid::relation::QueryFinds::Index(&index_for_finds(
                (queries.iter()).map(|query| (query.local_id.as_str(), query.believed())),
            )),
            (queries.len()..queries.len(), RunReads::default()),
            (0..).zip(&subjects),
            &|item| queries.get(item).map(QueryRecordRef::of),
            &FoundWriters {
                program: Program::Blastp,
                writers,
                search_reads: SearchReads::None,
                finds,
                alone: false,
                split: false,
            },
            "BLASTP",
        )
        .err()
        .map(|refused| {
            (
                refused.query,
                refused.error.to_string(),
                makes_title(&refused),
            )
        })
    }

    /// Whether the refusal is of the formats that make titles alone.
    fn makes_title(refused: &crate::blastinput::query_batch::RefusedFind) -> bool {
        refused.formats == crate::blastinput::query_batch::RefusedFormats::MakingTitles
    }

    fn pairwise(subjects: &str, queries: &str) -> Option<(Option<usize>, String, bool)> {
        let writers = vec![FoundWriter::Pairwise];
        refusal(subjects, queries, writers, WrittenFinds::All)
    }

    #[test]
    fn a_pair_is_refused_by_the_id_of_its_later_record() {
        let rest =
            "under -parse_deflines, one of them without a title (NCBI BLAST+'s reports make \
                    one and may then show one record in the other's place); this is not supported \
                    by LOSAT's BLASTP";
        for (subjects, what) in [
            // An accession with and without a version.
            (
                ">gb|LOCUSV|\nMKV\n>gb|LOCUSV.1| b\nMKW\n",
                Some("the accession of gb|LOCUSV.1| with and without a version"),
            ),
            (
                ">gb|LOCUSV| a\nMKV\n>gb|LOCUSV.1|\nMKW\n",
                Some("the accession of gb|LOCUSV.1| with and without a version"),
            ),
            (
                ">gb|LOCUSV.1| a\nMKV\n>gb|LOCUSV|\nMKW\n",
                Some("the accession of gb|LOCUSV| with and without a version"),
            ),
            (
                ">gb|LOCUSV.1|\nMKV\n>gb|LOCUSV|\nMKW\n",
                Some("the accession of gb|LOCUSV| with and without a version"),
            ),
            // A name with and without an accession.
            (
                ">gb|AB000001.1|LOCN\nMKV\n>gb||LOCN b\nMKW\n",
                Some("the name of gb||LOCN with and without an accession"),
            ),
            (
                ">gb||LOCN a\nMKV\n>gb|AB000001.1|LOCN\nMKW\n",
                Some("the name of gb|AB000001.1|LOCN with and without an accession"),
            ),
            (
                ">gb||LOCN\nMKV\n>gb|AB000001.1|LOCN\nMKW\n",
                Some("the name of gb|AB000001.1|LOCN with and without an accession"),
            ),
            // Three records: the untitled one with either of the others.
            (
                ">gb|LOCUSV| a\nMKV\n>gb|LOCUSV.1| b\nMKW\n>gb|LOCUSV.2|\nMKL\n",
                Some("the accession of gb|LOCUSV.2| with and without a version"),
            ),
            (
                ">gb|LOCUSV.1| a\nMKV\n>gb|LOCUSV.2|\nMKW\n>gb|LOCUSV| c\nMKL\n",
                Some("the accession of gb|LOCUSV| with and without a version"),
            ),
            // Titled, `.` too; an untitled record outside the pair; two versions.
            (TITLED_PAIR, None),
            (NAMED_PAIR, None),
            (">gb|LOCUSV| .\nMKV\n>gb|LOCUSV.1| b\nMKW\n", None),
            (
                ">gb|LOCUSV| a\nMKV\n>gb|LOCUSV.1| b\nMKW\n>lcl|s3\nMKL\n",
                None,
            ),
            (">gb|LOCUSV.1|\nMKV\n>gb|LOCUSV.2|\nMKW\n", None),
        ] {
            assert_eq!(
                pairwise(subjects, ">q1\nMKV\n"),
                what.map(|what| (
                    None,
                    format!("two subject records have {what} {rest}"),
                    true
                )),
                "{subjects}"
            );
        }
    }

    #[test]
    fn an_untitled_query_of_a_pair_is_refused_at_the_query() {
        let refused = |id: &str| {
            format!(
                "the query {id} has no title and is one sequence to NCBI BLAST+ with one of two \
                 subject records that differ in a version or an accession under -parse_deflines \
                 (NCBI BLAST+'s reports make a title and may then show one record in the other's \
                 place); this is not supported by LOSAT's BLASTP"
            )
        };
        for (subjects, queries, want) in [
            (TITLED_PAIR, ">gb|LOCUSV|\nMKL\n", Some((0, "gb|LOCUSV|"))),
            (
                TITLED_PAIR,
                ">gb|LOCUSV.1|\nMKL\n",
                Some((0, "gb|LOCUSV.1|")),
            ),
            // Weakly: another version; the name of the pair with another accession.
            (
                TITLED_PAIR,
                ">gb|LOCUSV.2|\nMKL\n",
                Some((0, "gb|LOCUSV.2|")),
            ),
            (
                NAMED_PAIR,
                ">gb|AB000009.1|LOCN\nMKL\n",
                Some((0, "gb|AB000009.1|LOCN")),
            ),
            // The earliest of them.
            (
                TITLED_PAIR,
                ">q1\nMKL\n>gb|LOCUSV.1| t\nMKL\n>gb|LOCUSV|\nMKL\n>gb|LOCUSV.2|\nMKL\n",
                Some((2, "gb|LOCUSV|")),
            ),
            (TITLED_PAIR, ">gb|LOCUSV| t\nMKL\n", None),
            (TITLED_PAIR, ">gb|LOCUSW|\nMKL\n", None),
            // No pair: one record; two versions.
            (">gb|LOCUSV.1| a\nMKV\n", ">gb|LOCUSV|\nMKL\n", None),
            (
                ">gb|LOCUSV.1| a\nMKV\n>gb|LOCUSV.2| b\nMKW\n",
                ">gb|LOCUSV|\nMKL\n",
                None,
            ),
        ] {
            assert_eq!(
                pairwise(subjects, queries),
                want.map(|(query, id)| (Some(query), refused(id), true)),
                "{subjects}{queries}"
            );
        }
    }

    #[test]
    fn the_earlier_query_is_refused_beside_a_refused_find() {
        let subjects = format!("{NAMED_PAIR}>lcl|kco1 c\nMKL\n");
        let query = |queries: &str| {
            refusal(
                &subjects,
                queries,
                vec![FoundWriter::Pairwise],
                WrittenFinds::Refused,
            )
            .map(|(query, _, titles)| (query, titles))
        };
        // The pair's records do not find the query `gb|AB000001|`.
        let untitled_first = query(">gb|AB000001|\nMKI\n>lcl|kco1 t\nMKI\n");
        assert_eq!(untitled_first, Some((Some(0), true)));
        let found_first = query(">lcl|kco1 t\nMKI\n>gb|AB000001|\nMKI\n");
        assert_eq!(found_first, Some((Some(0), false)));
    }

    // A program that resolves each batch as it reads it asks the batch's own queries for a title: one
    // of a batch before was judged with its batch, and BLASTX holds no title of it any more.
    #[test]
    fn a_later_batch_judges_the_titles_of_its_own_queries() {
        use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
        for (queries, refused) in [
            (">gb|LOCUSV.2| t\nMKL\n>q1\nMKL\n", None),
            (">gb|LOCUSV.2| t\nMKL\n>gb|LOCUSV.3|\nMKL\n", Some(1)),
        ] {
            let (scope, subjects, queries) = read_records(TITLED_PAIR, queries);
            let scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
            let mut scopes = scopes.with_subject_ids(Some(&scope));
            for (at, query) in queries.iter().enumerate() {
                let query = std::slice::from_ref(query);
                scopes.add_batch(query, &[false], at).unwrap();
            }
            let record = |item: usize| {
                let query = QueryRecordRef::of(queries.get(item)?);
                let title = if item == 0 { &[] } else { query.title };
                Some(QueryRecordRef { title, ..query })
            };
            let writers = FoundWriters {
                program: Program::Blastp,
                writers: vec![FoundWriter::TaxReport],
                search_reads: SearchReads::None,
                finds: WrittenFinds::All,
                alone: false,
                split: false,
            };
            let resolved = SubjectFinds::resolve(
                &scope,
                scopes.of_query(1),
                scopes.read_items(true),
                (0..).zip(&subjects),
                &record,
                &writers,
                "BLASTP",
            );
            let query = resolved.err().filter(makes_title);
            assert_eq!(query.and_then(|refusal| refusal.query), refused);
        }
    }

    #[test]
    fn only_the_reports_that_make_titles_refuse() {
        let untitled = ">gb|LOCUSV| a\nMKV\n>gb|LOCUSV.1|\nMKW\n";
        let refuses = |writers: Vec<FoundWriter<'static>>| {
            refusal(untitled, ">q1\nMKV\n", writers, WrittenFinds::All).is_some()
        };
        let tables = [
            FoundWriter::Table(None),
            FoundWriter::Annots,
            FoundWriter::SubjectArchive,
            FoundWriter::Sam {
                target_letters: true,
                subject_reference: false,
            },
        ];
        assert!(!refuses(tables.to_vec()));
        for writer in [
            FoundWriter::Pairwise,
            FoundWriter::Anchored,
            FoundWriter::Xml,
            FoundWriter::Structured,
            FoundWriter::TaxReport,
        ] {
            assert!(refuses(vec![writer]), "{writer:?}");
            assert!(refuses([&tables[..], &[writer]].concat()), "{writer:?}");
        }
    }
}

// Line RG item X7-2h (step 2): the verdict of each format of one call apart, `shows_one`,
// `writes_one` and `per_format`.
mod each_format_alone {
    use super::*;
    use crate::api::local_blast::FormatRefusal;
    use crate::blastinput::app::Program;

    const PROGRAMS: [Program; 5] = [
        Program::Blastp,
        Program::Blastn,
        Program::Tblastx,
        Program::Tblastn,
        Program::Blastx,
    ];
    const FINDS: [WrittenFinds; 4] = [
        WrittenFinds::All,
        WrittenFinds::GeneratedOnly,
        WrittenFinds::WithoutRows,
        WrittenFinds::Refused,
    ];

    fn spec(text: &str) -> crate::report::tabular::TabularSpec {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Psiblast,
        )
        .expect("a field list")
    }

    fn call(writers: Vec<FoundWriter<'_>>) -> FoundWriters<'_> {
        FoundWriters {
            program: Program::Blastp,
            writers,
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        }
    }

    /// A walk that fails (with the writers it was given in its text) where `fails` says so and
    /// counts its calls.
    fn walk<'c>(
        fails: impl Fn(&FoundWriters<'_>) -> bool + 'c,
        calls: &'c std::cell::RefCell<Vec<FormatWalk>>,
    ) -> impl FnMut(&FoundWriters<'_>, FormatWalk) -> anyhow::Result<usize> + 'c {
        move |writers, which| {
            calls.borrow_mut().push(which);
            if fails(writers) {
                Err(anyhow::anyhow!("refuses {:?}", writers.writers))
            } else {
                Ok(writers.writers.len())
            }
        }
    }

    fn has_pairwise(writers: &FoundWriters<'_>) -> bool {
        writers
            .writers
            .iter()
            .any(|writer| matches!(writer, FoundWriter::Pairwise))
    }

    // `[0, 6]` and `[0, 5]` of BLASTP: the format alone writes the find (`db.x73.bp.own_lcl.mp1d.f0`
    // the pairwise report, `db.x7.bp.qid.same.f6` the table, `db.x7.bp.qid.f5` the structured
    // report), so each format of a call that has them both shows it too.
    #[test]
    fn a_format_beside_another_is_judged_as_itself() {
        let ids = spec("6 qseqid sseqid");
        let letters = spec("6 qseqid sseq");
        let pairs = |first, second| call(vec![first, second]);
        for (first, second) in [
            (FoundWriter::Pairwise, FoundWriter::Table(None)),
            (FoundWriter::Pairwise, FoundWriter::Table(Some(&letters))),
            (FoundWriter::Pairwise, FoundWriter::Structured),
            (FoundWriter::Anchored, FoundWriter::Structured),
            (FoundWriter::Pairwise, FoundWriter::Annots),
            (FoundWriter::Pairwise, FoundWriter::Table(Some(&ids))),
        ] {
            let both = pairs(first, second);
            assert!(both.shows_one(&first), "{first:?} beside {second:?}");
            assert!(both.shows_one(&second), "{second:?} beside {first:?}");
            assert!(both.shows_shown(), "{first:?} beside {second:?}");
        }
        // The `-subject` archive writes the find (line RG-XT item X7-6c), beside the others too.
        let archive = pairs(FoundWriter::Annots, FoundWriter::SubjectArchive);
        assert!(archive.shows_one(&FoundWriter::Annots));
        assert!(archive.shows_one(&FoundWriter::SubjectArchive));
        assert!(archive.shows_shown());
        // Every program's pairwise report writes the find (`finds_of`, line RG item X7-3 PR-D:
        // TBLASTX's `db.x73.tbx.own_lcl.mp2d.f0`, TBLASTN's `db.x73.tbn.own_lcl.mp2d.f0`, BLASTX's
        // `db.x73.bx.own_lcl.mp2d.f0`), beside the others too; a writer that does not write the
        // find still refuses it beside them: TBLASTN's BLAST XML, whose rows do not read the found
        // query (`rows_read_found`), and its default table (`tabular_shows`).
        for program in [Program::Tblastx, Program::Tblastn, Program::Blastx] {
            let set = FoundWriters {
                program,
                ..pairs(FoundWriter::Pairwise, FoundWriter::Table(None))
            };
            assert!(set.shows_one(&FoundWriter::Pairwise), "{program:?}");
            assert_eq!(
                set.shows_one(&FoundWriter::Table(None)),
                program == Program::Tblastx,
                "{program:?}"
            );
            assert_eq!(
                set.shows_shown(),
                program == Program::Tblastx,
                "{program:?}"
            );
        }
        let tblastn = FoundWriters {
            program: Program::Tblastn,
            ..pairs(FoundWriter::Pairwise, FoundWriter::Structured)
        };
        assert!(tblastn.shows_one(&FoundWriter::Pairwise));
        assert!(!tblastn.shows_one(&FoundWriter::Structured));
        assert!(!tblastn.shows_shown());
    }

    #[test]
    fn a_view_keeps_the_formats_named() {
        let both = call(vec![
            FoundWriter::Pairwise,
            FoundWriter::Annots,
            FoundWriter::Structured,
        ]);
        let view = both.view(|format| format != 1);
        assert_eq!(view.writers.len(), 2);
        assert!(matches!(view.writers[0], FoundWriter::Pairwise));
        assert!(matches!(view.writers[1], FoundWriter::Structured));
        assert_eq!(view.finds, both.finds);
        assert_eq!(view.program, both.program);
        assert!(both.view(|_| false).writers.is_empty());
    }

    // The ordinary path: one walk of the call's formats, whatever their number.
    #[test]
    fn the_formats_that_pass_are_walked_once() {
        for formats in 1..=3 {
            let writers = call(vec![FoundWriter::Annots; formats]);
            let mut refusals: Vec<_> = (0..formats).map(|_| FormatRefusal::FailsCall).collect();
            let calls = std::cell::RefCell::new(Vec::new());
            let walked = per_format(&writers, &mut refusals[..], walk(|_| false, &calls));
            assert_eq!(walked.unwrap(), formats);
            assert_eq!(*calls.borrow(), [FormatWalk::Live]);
        }
    }

    // The Web's setting: the format that cannot write the find fails alone, the others stay.
    #[test]
    fn a_format_that_fails_alone_is_refused_and_the_rest_stay() {
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Pairwise,
            FoundWriter::Structured,
        ]);
        let mut refusals = [
            FormatRefusal::FailsCall,
            FormatRefusal::FailsAlone,
            FormatRefusal::FailsAlone,
        ];
        let calls = std::cell::RefCell::new(Vec::new());
        let stays = per_format(&writers, &mut refusals[..], walk(has_pairwise, &calls)).unwrap();
        assert_eq!(stays, 2);
        assert_eq!(
            *calls.borrow(),
            [
                FormatWalk::Live,
                FormatWalk::Alone(0),
                FormatWalk::Alone(1),
                FormatWalk::Alone(2),
                FormatWalk::Passing
            ]
        );
        let refused = refusals[1].take_refused().expect("refused alone");
        assert_eq!(refused.to_string(), "refuses [Pairwise]");
        assert!(!refusals[0].refused() && !refusals[2].refused());
        // The next call (batch) leaves the refused format out of its walks, with one walk when
        // the others pass.
        let calls = std::cell::RefCell::new(Vec::new());
        let mut refusals = [
            FormatRefusal::FailsCall,
            FormatRefusal::Refused(anyhow::anyhow!("earlier")),
            FormatRefusal::FailsAlone,
        ];
        let stays = per_format(&writers, &mut refusals[..], walk(has_pairwise, &calls)).unwrap();
        assert_eq!(stays, 2);
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
    }

    // The library's setting: the call's error is the error of the first format that fails
    // alone, which is that format's command line run alone.
    #[test]
    fn the_call_fails_with_the_error_of_the_first_format_that_fails_alone() {
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Structured,
            FoundWriter::Pairwise,
            FoundWriter::Anchored,
        ]);
        let calls = std::cell::RefCell::new(Vec::new());
        let mut refusals: Vec<_> = (0..4).map(|_| FormatRefusal::FailsCall).collect();
        let fails = |writers: &FoundWriters<'_>| {
            writers
                .writers
                .iter()
                .any(|writer| matches!(writer, FoundWriter::Pairwise | FoundWriter::Anchored))
        };
        let error = per_format(&writers, &mut refusals[..], walk(fails, &calls)).unwrap_err();
        assert_eq!(error.to_string(), "refuses [Pairwise]");
        assert_eq!(calls.borrow().len(), 4);
        // Where every format fails: the first one's.
        let mut refusals: Vec<_> = (0..4).map(|_| FormatRefusal::FailsCall).collect();
        let error = per_format(&writers, &mut refusals[..], walk(|_| true, &calls)).unwrap_err();
        assert_eq!(error.to_string(), "refuses [Annots]");
    }

    // Every format fails alone: none stays, nothing more is walked and the call writes no report,
    // also where the refusal is one that no format's writers change (a walk of no writer fails).
    #[test]
    fn no_format_stays_where_every_format_fails_alone() {
        let writers = call(vec![FoundWriter::Pairwise, FoundWriter::Anchored]);
        let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
        let calls = std::cell::RefCell::new(Vec::new());
        let stays = per_format(
            &writers,
            &mut refusals[..],
            |_: &FoundWriters<'_>, which| {
                calls.borrow_mut().push(which);
                Err::<usize, _>(anyhow::anyhow!("refuses"))
            },
        );
        assert_eq!(stays.unwrap(), 0);
        assert!(refusals.iter().all(FormatRefusal::refused));
        assert_eq!(
            *calls.borrow(),
            [FormatWalk::Live, FormatWalk::Alone(0), FormatWalk::Alone(1)]
        );
        // A later call (batch) of the same formats, which failed alone before: the walk of no
        // writer, which fails, is no error of the call.
        let calls = std::cell::RefCell::new(Vec::new());
        let stays = per_format(
            &writers,
            &mut refusals[..],
            |_: &FoundWriters<'_>, which| {
                calls.borrow_mut().push(which);
                Err::<usize, _>(anyhow::anyhow!("refuses"))
            },
        );
        assert_eq!(stays.unwrap(), 0);
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
        // One format: its error is the union's, no second walk of it.
        let writers = call(vec![FoundWriter::Pairwise]);
        let mut refusals = [FormatRefusal::FailsAlone];
        let calls = std::cell::RefCell::new(Vec::new());
        let stays = per_format(&writers, &mut refusals[..], walk(has_pairwise, &calls)).unwrap();
        assert_eq!(stays, 0);
        assert!(refusals[0].refused());
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
        let mut refusals = [FormatRefusal::FailsCall];
        let calls = std::cell::RefCell::new(Vec::new());
        let error =
            per_format(&writers, &mut refusals[..], walk(has_pairwise, &calls)).unwrap_err();
        assert_eq!(error.to_string(), "refuses [Pairwise]");
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
    }

    // Lead answer L12: BLASTX's and TBLASTN's `-subject` finds. A refusal that no writer makes
    // (the walk of no writer fails: the remap's mapper, a find of a later batch) fails the call,
    // under `FailsAlone` too, with the first live format's error alone, and no format fails alone
    // by it; one that a format's writers make is `per_format`'s; no refusal: one walk.
    #[test]
    fn a_refusal_of_no_writer_fails_the_call_under_fails_alone_too() {
        let writers = call(vec![FoundWriter::Pairwise, FoundWriter::Annots]);
        let run_wide =
            |writers: &FoundWriters<'_>| writers.writers.len() < 2 || has_pairwise(writers);
        for refusal in [FormatRefusal::FailsCall, FormatRefusal::FailsAlone] {
            let mut refusals = [refusal, FormatRefusal::FailsAlone];
            let calls = std::cell::RefCell::new(Vec::new());
            let error = per_format_or_run_wide(&writers, &mut refusals[..], walk(run_wide, &calls))
                .unwrap_err();
            assert_eq!(error.to_string(), "refuses [Pairwise]");
            assert!(refusals.iter().all(|refusal| !refusal.refused()));
            assert_eq!(
                *calls.borrow(),
                [FormatWalk::Live, FormatWalk::Live, FormatWalk::Alone(0)]
            );
        }
        // With one live format (the other failed alone before), and with none, the walk's error.
        let mut refusals = [
            FormatRefusal::FailsAlone,
            FormatRefusal::Refused(anyhow::anyhow!("before")),
        ];
        let calls = std::cell::RefCell::new(Vec::new());
        let error = per_format_or_run_wide(&writers, &mut refusals[..], walk(|_| true, &calls))
            .unwrap_err();
        assert_eq!(error.to_string(), "refuses [Pairwise]");
        assert!(!refusals[0].refused());
        assert_eq!(*calls.borrow(), [FormatWalk::Live, FormatWalk::Live]);
        refusals[0] = FormatRefusal::Refused(anyhow::anyhow!("before"));
        let calls = std::cell::RefCell::new(Vec::new());
        let error = per_format_or_run_wide(&writers, &mut refusals[..], walk(|_| true, &calls))
            .unwrap_err();
        assert_eq!(error.to_string(), "refuses []");
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
        // A refusal of the pairwise report's writer: the other format stays.
        let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
        let calls = std::cell::RefCell::new(Vec::new());
        let stays = per_format_or_run_wide(&writers, &mut refusals[..], walk(has_pairwise, &calls))
            .unwrap();
        assert_eq!(stays, 1);
        assert!(refusals[0].refused() && !refusals[1].refused());
        // No refusal: the one walk.
        let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
        let calls = std::cell::RefCell::new(Vec::new());
        let walked =
            per_format_or_run_wide(&writers, &mut refusals[..], walk(|_| false, &calls)).unwrap();
        assert_eq!(walked, 2);
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
    }

    // A walk that is not monotone (the union fails where every format alone passes) is an error
    // of the call, the union's: a refusal, never other bytes.
    #[test]
    fn a_union_that_fails_beside_formats_that_pass_is_an_error_of_the_call() {
        let writers = call(vec![FoundWriter::Annots, FoundWriter::Structured]);
        for refusal in [FormatRefusal::FailsCall, FormatRefusal::FailsAlone] {
            let mut refusals = [refusal, FormatRefusal::FailsAlone];
            let calls = std::cell::RefCell::new(Vec::new());
            let error = per_format(
                &writers,
                &mut refusals[..],
                walk(|writers| writers.writers.len() > 1, &calls),
            )
            .unwrap_err();
            assert_eq!(error.to_string(), "refuses [Annots, Structured]");
            assert!(refusals.iter().all(|refusal| !refusal.refused()));
            assert_eq!(calls.borrow().len(), 3);
        }
    }

    // Decision KB-65-PERFMT (#2011 item 3): outfmt 5 alone writes a find of several queries of the
    // run's scope (NCBI's first added, item b5-2 of line RG-KB), a table alone that of its batch's
    // scope; the union, which notes one find per sequence, refuses it
    // (`common::database::run_scope_refusal`). The call then walks each format as its command line
    // alone and the passing formats in one walk of both scopes, each noted apart
    // (`FoundWriters::split`, `check`): it writes every format as alone, whether a format's
    // refusal fails it alone (LOSAT Web) or the call (the library), in either list order. A
    // passing format of one scope alone is walked without the split; a union error of another
    // kind stays the call's.
    #[test]
    fn a_union_refusal_of_the_run_scope_writes_each_format_as_alone() {
        // The walk: the union of outfmt 5 and another format refuses unless it notes each scope
        // apart; each alone passes; `table_fails`: the table alone refuses.
        fn walk<'c>(
            oid: crate::seqdb::Oid,
            table_fails: bool,
            calls: &'c std::cell::RefCell<Vec<(FormatWalk, bool)>>,
        ) -> impl FnMut(&FoundWriters<'_>, FormatWalk) -> anyhow::Result<usize> + 'c {
            move |writers, which| {
                calls.borrow_mut().push((which, writers.split));
                let xml = writers
                    .writers
                    .iter()
                    .any(|writer| matches!(writer, FoundWriter::Xml));
                if xml && writers.writers.len() > 1 && !writers.split {
                    return Err(crate::algorithm::common::database::run_scope_refusal(
                        oid,
                        "has several",
                        "BLASTP",
                    ));
                }
                if table_fails && !xml {
                    return Err(anyhow::anyhow!("the table refuses"));
                }
                Ok(writers.writers.len())
            }
        }
        let oid = crate::seqdb::Oid::of_unrestricted(5);
        let text =
            format!("database sequence {oid} has several; this is not supported by LOSAT's BLASTP");
        for (formats, xml_at) in [
            (vec![FoundWriter::Xml, FoundWriter::Table(None)], 0),
            (vec![FoundWriter::Table(None), FoundWriter::Xml], 1),
        ] {
            let table_at = 1 - xml_at;
            let writers = call(formats);
            for fails_call in [false, true] {
                let refusal = || match fails_call {
                    true => FormatRefusal::FailsCall,
                    false => FormatRefusal::FailsAlone,
                };
                let mut refusals = [refusal(), refusal()];
                let calls = std::cell::RefCell::new(Vec::new());
                let stays = per_format(&writers, &mut refusals[..], walk(oid, false, &calls));
                assert_eq!(stays.unwrap(), 2, "fails the call: {fails_call}");
                assert!(refusals.iter().all(|refusal| !refusal.refused()));
                assert_eq!(
                    *calls.borrow(),
                    [
                        (FormatWalk::Live, false),
                        (FormatWalk::Alone(0), true),
                        (FormatWalk::Alone(1), true),
                        (FormatWalk::Passing, true),
                    ]
                );
            }
            // The table refuses alone: LOSAT Web's call writes outfmt 5 alone, unsplit; the
            // library's fails with the table's error.
            let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
            let calls = std::cell::RefCell::new(Vec::new());
            let stays = per_format(&writers, &mut refusals[..], walk(oid, true, &calls)).unwrap();
            assert_eq!(stays, 1);
            assert!(refusals[table_at].refused() && !refusals[xml_at].refused());
            assert_eq!(calls.borrow().last(), Some(&(FormatWalk::Passing, false)));
            let mut refusals = [FormatRefusal::FailsCall, FormatRefusal::FailsCall];
            let calls = std::cell::RefCell::new(Vec::new());
            let error = per_format(&writers, &mut refusals[..], walk(oid, true, &calls));
            assert_eq!(error.unwrap_err().to_string(), "the table refuses");
            // A union error of another kind than the run scope's: the call's (every format
            // passes alone), unsplit.
            let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
            let calls = std::cell::RefCell::new(Vec::new());
            let error = per_format(
                &writers,
                &mut refusals[..],
                |writers: &FoundWriters<'_>, which| {
                    calls.borrow_mut().push((which, writers.split));
                    match writers.writers.len() {
                        1 => Ok(1_usize),
                        _ => Err(anyhow::anyhow!("refuses both")),
                    }
                },
            )
            .unwrap_err();
            assert_eq!(error.to_string(), "refuses both");
            assert!(calls.borrow().iter().all(|&(_, split)| !split));
        }
        // Without a format of one batch's scope beside it, no walk splits: the union's error is
        // the call's (every format passes alone).
        let writers = call(vec![FoundWriter::Xml, FoundWriter::Xml]);
        let mut refusals = [FormatRefusal::FailsAlone, FormatRefusal::FailsAlone];
        let calls = std::cell::RefCell::new(Vec::new());
        let error = per_format(&writers, &mut refusals[..], walk(oid, false, &calls)).unwrap_err();
        assert_eq!(error.to_string(), text);
        assert!(is_run_scope(&error));
        assert!(refusals.iter().all(|refusal| !refusal.refused()));
        assert_eq!(calls.borrow().len(), 3);
        assert!(calls.borrow().iter().all(|&(_, split)| !split));
    }

    /// The old verdict, `shows_shown` of the call as one set (before line RG item X7-2h), without
    /// its refusal of a search that reads the found letters for a PSSM, which now reads the found
    /// query's letters as NCBI's (line RG-XT item X7-2d).
    fn union_shows(writers: &FoundWriters<'_>) -> bool {
        matches!(writers.finds, WrittenFinds::All | WrittenFinds::WithoutRows)
            && (writers.writes_found()
                || writers.writers.iter().all(|writer| match *writer {
                    FoundWriter::Annots | FoundWriter::TaxReport | FoundWriter::SubjectArchive => {
                        true
                    }
                    FoundWriter::Table(spec) => tabular_shows(spec, writers.program),
                    FoundWriter::Pairwise | FoundWriter::Anchored => {
                        writers.finds_of(writer) == WrittenFinds::All
                    }
                    _ => false,
                }))
    }

    /// Every subset of the writers of the table, for each program and rule of finds.
    fn each_call(mut each: impl FnMut(&FoundWriters<'_>)) {
        let ids = spec("6 qseqid sseqid");
        let letters = spec("6 qseqid sseq");
        let all = [
            FoundWriter::Pairwise,
            FoundWriter::Anchored,
            FoundWriter::Structured,
            FoundWriter::Table(None),
            FoundWriter::Table(Some(&ids)),
            FoundWriter::Table(Some(&letters)),
            FoundWriter::TaxReport,
            FoundWriter::Sam {
                target_letters: false,
                subject_reference: false,
            },
            FoundWriter::Sam {
                target_letters: true,
                subject_reference: false,
            },
            FoundWriter::Annots,
            FoundWriter::SubjectArchive,
        ];
        for program in PROGRAMS {
            for finds in FINDS {
                for mask in 1u32..(1 << all.len()) {
                    let writers = all
                        .iter()
                        .enumerate()
                        .filter(|&(index, _)| mask >> index & 1 == 1)
                        .map(|(_, writer)| *writer)
                        .collect();
                    each(&FoundWriters {
                        program,
                        writers,
                        search_reads: SearchReads::None,
                        finds,
                        alone: false,
                        split: false,
                    });
                }
            }
        }
    }

    // Design section 7: the verdict of a set is the AND of its writers' alone, and what the old
    // union admitted every writer admits alone.
    #[test]
    fn the_verdict_of_a_set_is_the_and_of_its_formats_alone() {
        each_call(|writers| {
            let set = format!("{writers:?}");
            let alone: Vec<bool> = (0..writers.writers.len())
                .map(|index| writers.view(|other| other == index).shows_shown())
                .collect();
            for (index, writer) in writers.writers.iter().enumerate() {
                assert_eq!(writers.shows_one(writer), alone[index], "{set}");
                assert_eq!(
                    writers.writes_one(writer),
                    writers.view(|other| other == index).writes_found(),
                    "{set}"
                );
            }
            assert_eq!(
                writers.shows_shown(),
                alone.iter().all(|&shows| shows),
                "{set}"
            );
            assert_eq!(
                writers.writes_found(),
                writers
                    .writers
                    .iter()
                    .all(|writer| writers.writes_one(writer)),
                "{set}"
            );
            if union_shows(writers) {
                assert!(writers.shows_shown(), "{set}");
            }
            // The one-writer set is what it was.
            if writers.writers.len() == 1 {
                assert_eq!(writers.shows_shown(), union_shows(writers), "{set}");
            }
        });
    }

    // The verdict of a generated id is `generated_effect` (or the early return of
    // `writes_found` where the found query's record is given): over every subset, the walk of the
    // set passes if and only if the walk of each of its formats alone passes, for the comparisons
    // of a found query that a report reads.
    #[test]
    fn a_generated_id_passes_for_a_set_if_and_only_if_it_passes_for_each_format() {
        let with_taxid = db_record(&[("lcl|Query_1", "subject", Some(9606))]);
        let without = db_record(&[("lcl|Query_1", "subject", None)]);
        let matches = [
            FoundMatch::default(),
            FoundMatch {
                length: true,
                aligned: false,
                unstraddled: true,
            },
            FoundMatch {
                length: false,
                aligned: true,
                unstraddled: true,
            },
            FoundMatch {
                length: true,
                aligned: true,
                unstraddled: true,
            },
        ];
        let passes = |writers: &FoundWriters<'_>,
                      subject: &ParsedSubject,
                      found: FoundMatch,
                      record: bool,
                      taxdb: bool| {
            if record && writers.writes_found() {
                return true;
            }
            writers
                .generated_effect(subject, 1, (taxdb, true, false), &|| found)
                .is_none()
        };
        each_call(|writers| {
            let set = format!("{writers:?}");
            for subject in [&with_taxid, &without] {
                for found in matches {
                    for (record, taxdb) in [(false, false), (true, true), (false, true)] {
                        let union = passes(writers, subject, found, record, taxdb);
                        let each = (0..writers.writers.len()).all(|index| {
                            passes(
                                &writers.view(|other| other == index),
                                subject,
                                found,
                                record,
                                taxdb,
                            )
                        });
                        assert_eq!(union, each, "{set} {found:?} record {record} taxdb {taxdb}");
                    }
                }
            }
        });
    }

    /// The finds that `seen` holds, as its `Debug` text (the maps hash with `FxHash`: the same
    /// walks give the same text).
    fn noted(seen: &FoundShown) -> String {
        format!("{seen:?}")
    }

    // The walks of one call share the caller's notes (`FoundShown`): the walk of a union that
    // fails, then of the formats that pass, leaves what the walk of the formats that pass alone
    // leaves, for a find by an own id and by a generated id.
    #[test]
    fn the_notes_of_a_failed_union_walk_are_those_of_the_formats_that_pass() {
        use crate::blastinput::query_batch::{
            index_of_generated_ids, BatchQueries, GeneratedQueries, QueryScopeSpan, QueryScopes,
        };
        let input = parsed_queries(b">gb|AAQ00001.1| one\nMKV\n");
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        scopes.add_batch(&input, &[false; 1], 0).unwrap();
        let queries = [(believed("gb|AAQ00001.1|"), &b"one"[..], 3)];
        let record = records(&queries);
        let make = || index_of_generated_ids(["Query_1"]);
        let own = db_record(&[("gb|AAQ00001.1|", "subject", None)]);
        let generated = db_record(&[("lcl|Query_1", "subject", None)]);
        let hsps = ReportedHsps {
            num_ident: 1,
            ranges: &Vec::new,
            minus: false,
        };
        let oid = || crate::seqdb::Oid::of_unrestricted(5);
        // TBLASTN's `[Annots, Structured]` fails as a set (its BLAST XML writes no own-id find,
        // `finds_of`, and no generated-id find, `XML_EFFECT`: its rows do not read the found
        // query, `rows_read_found`), `Annots` passes.
        let set = FoundWriters {
            program: Program::Tblastn,
            ..call(vec![FoundWriter::Annots, FoundWriter::Structured])
        };
        for is_generated in [false, true] {
            let walk_of = |seen: &mut FoundShown, writers: &FoundWriters<'_>| {
                let run = SeenRun {
                    placements: NO_PLACEMENTS,
                    can_show: true,
                    known: 0..usize::MAX,
                    record: &record,
                    skipped: None,
                    protein: true,
                    writers: Some(writers),
                    shown: Default::default(),
                    taxdb: false,
                    loads_found: false,
                    load_texts: false,
                    found: NOT_COMPARED,
                    other_batches: None,
                };
                if is_generated {
                    check(
                        seen,
                        &generated,
                        Named::Database(&oid),
                        (0, 1),
                        &hsps,
                        &BatchQueries::Generated(GeneratedQueries::new(&make, None, 0..1)),
                        &run,
                        "BLASTP",
                    )
                } else {
                    check(
                        seen,
                        &own,
                        Named::Database(&oid),
                        (0, 1),
                        &hsps,
                        &BatchQueries::Shown(&scopes),
                        &run,
                        "BLASTP",
                    )
                }
            };
            let mut polluted = FoundShown::default();
            assert!(walk_of(&mut polluted, &set).is_err(), "{is_generated}");
            walk_of(&mut polluted, &set.view(|format| format == 0)).unwrap();
            let mut fresh = FoundShown::default();
            walk_of(&mut fresh, &set.view(|format| format == 0)).unwrap();
            assert!(fresh.finds_in(0..1, 1), "{is_generated}");
            assert_eq!(noted(&polluted), noted(&fresh), "{is_generated}");
        }
    }
    // REVIEW_CHECKLIST 4 for `shows_one`: `check` of an own id, a weak id that NCBI's pair rule
    // takes (`gb|AAQ00001|` for `gb|AAQ00001.1|`), a superset-only id (`pir|AB12|` for the query
    // `pir||AB12`: a `pir` accession that packs, which `relation::weak_match_holds` does not take)
    // and one found by several queries (`gb|AAQ00002|`) passes for a set of formats if and only if
    // it passes for each format of the set alone; a format that writes no own or weak find
    // (TBLASTN's BLAST XML, whose rows do not read the found query) fails the own and weak finds
    // alone and in its sets, and the `-subject` archive, which writes them (line RG-XT item
    // X7-6c), and TBLASTX's pairwise report, which writes them (line RG item X7-3 PR-D), pass them.
    #[test]
    fn an_own_weak_superset_or_several_find_passes_for_a_set_if_and_only_if_for_each_format() {
        use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
        let input = parsed_queries(
            b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKV\n>pir||AB12 four\nMKV\n",
        );
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        scopes.add_batch(&input, &[false; 4], 0).unwrap();
        let queries = [
            (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
            (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
            (believed("gb|AAQ00002.2|"), &b"three"[..], 3),
            (believed("pir||AB12"), &b"four"[..], 3),
        ];
        let record = records(&queries);
        let hsps = ReportedHsps {
            num_ident: 1,
            ranges: &Vec::new,
            minus: false,
        };
        let oid = || crate::seqdb::Oid::of_unrestricted(5);
        let checked = |id: &str, writers: &FoundWriters<'_>| {
            let run = SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &record,
                skipped: None,
                protein: true,
                writers: Some(writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            };
            check(
                &mut FoundShown::default(),
                &db_record(&[(id, "subject", None)]),
                Named::Database(&oid),
                (0, 1),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "BLASTP",
            )
            .map_err(|refusal| refusal.to_string())
        };
        let ids = [
            "gb|AAQ00001.1|",
            "gb|AAQ00001|",
            "pir|AB12|",
            "gb|AAQ00002|",
            "gb|AAQ00002.1|",
        ];
        let tblastx = |set| FoundWriters {
            program: Program::Tblastx,
            ..call(set)
        };
        let tblastn = |set| FoundWriters {
            program: Program::Tblastn,
            ..call(set)
        };
        let sets = [
            call(vec![FoundWriter::Annots, FoundWriter::SubjectArchive]),
            call(vec![FoundWriter::Annots, FoundWriter::Pairwise]),
            call(vec![FoundWriter::Pairwise, FoundWriter::Structured]),
            call(vec![FoundWriter::Table(None), FoundWriter::Anchored]),
            call(vec![FoundWriter::SubjectArchive, FoundWriter::Pairwise]),
            tblastx(vec![FoundWriter::Annots, FoundWriter::Pairwise]),
            tblastx(vec![FoundWriter::Pairwise, FoundWriter::SubjectArchive]),
            tblastn(vec![FoundWriter::Annots, FoundWriter::Structured]),
            tblastn(vec![FoundWriter::Structured, FoundWriter::Pairwise]),
        ];
        for writers in sets {
            for id in ids {
                let union = checked(id, &writers);
                let each: Vec<_> = (0..writers.writers.len())
                    .map(|index| checked(id, &writers.view(|other| other == index)))
                    .collect();
                assert_eq!(
                    union.is_ok(),
                    each.iter().all(Result::is_ok),
                    "{id} in {:?}: {union:?} / {each:?}",
                    writers.writers
                );
            }
        }
        // TBLASTN's BLAST XML writes no own or weak find: an own and a weak find fail in its sets
        // and alone, and the other format passes alone; the archive of a `-subject` search writes
        // them, alone and beside the Seq-annots, and so does TBLASTX's pairwise report.
        let both = tblastn(vec![FoundWriter::Annots, FoundWriter::Structured]);
        let archive = call(vec![FoundWriter::Annots, FoundWriter::SubjectArchive]);
        let pairwise = tblastx(vec![FoundWriter::Annots, FoundWriter::Pairwise]);
        // `refuse_id_of_a_query`'s words: an own id's and a weak id's.
        for (id, words) in [
            ("gb|AAQ00001.1|", "has the Seq-id of"),
            ("gb|AAQ00001|", "can match weakly"),
        ] {
            assert!(checked(id, &archive).is_ok(), "{id}");
            assert!(
                checked(id, &archive.view(|format| format == 1)).is_ok(),
                "{id}"
            );
            assert!(checked(id, &pairwise).is_ok(), "{id}");
            assert!(
                checked(id, &pairwise.view(|format| format == 1)).is_ok(),
                "{id}"
            );
            let refusal = checked(id, &both).unwrap_err();
            assert!(refusal.contains(words), "{id}: {refusal}");
            assert!(
                checked(id, &both.view(|format| format == 0)).is_ok(),
                "{id}"
            );
            assert!(
                checked(id, &both.view(|format| format == 1)).is_err(),
                "{id}"
            );
        }
    }

    // Line RG item X7-2h, lead answer L14 (`per_answer`): the formats' distinct throw answers,
    // `db_subject::FormatAnswers` of these stand-ins.
    fn answers(of_format: &[u8]) -> crate::report::db_subject::FormatAnswers {
        use crate::report::db_subject::{AfterThrow, FormatThrow, RunThrow, ThrowRefusal};
        let stand_in = |answer: u8| match answer {
            0 => FormatThrow::Unread,
            1 => FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow)),
            2 => FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesHit)),
            _ => FormatThrow::Refused(ThrowRefusal::Format),
        };
        crate::report::db_subject::FormatAnswers::of_formats(
            of_format.iter().map(|&a| stand_in(a).into()),
        )
    }

    /// `walk` whose result is a list, which `per_answer` joins.
    fn listed<'c>(
        fails: impl Fn(&FoundWriters<'_>) -> bool + 'c,
        calls: &'c std::cell::RefCell<Vec<FormatWalk>>,
    ) -> impl FnMut(&FoundWriters<'_>, FormatWalk) -> anyhow::Result<Vec<usize>> + 'c {
        let mut walk = walk(fails, calls);
        move |writers, which| walk(writers, which).map(|walked| vec![walked])
    }

    /// A walk of [`per_format`] as one of [`per_answer`] (which also gives the answer and the
    /// formats walked).
    fn answered<R>(
        mut walk: impl FnMut(&FoundWriters<'_>, FormatWalk) -> R,
    ) -> impl FnMut(&FoundWriters<'_>, FormatWalk, (usize, &dyn Fn(usize) -> bool)) -> R {
        move |writers, which, _| walk(writers, which)
    }

    // One answer (a call of one format, or of formats that answer alike): `per_format` of the
    // call, the same walks in the same order, with the same result.
    #[test]
    fn one_answer_walks_as_the_call_does() {
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Pairwise,
            FoundWriter::Structured,
        ]);
        let none = |_: &FoundWriters<'_>| false;
        let all = |_: &FoundWriters<'_>| true;
        for one in [answers(&[1, 1, 1]), answers(&[])] {
            for alone in [false, true] {
                let refusal = || match alone {
                    false => FormatRefusal::FailsCall,
                    true => FormatRefusal::FailsAlone,
                };
                for fails in [
                    &none as &dyn Fn(&FoundWriters<'_>) -> bool,
                    &has_pairwise,
                    &all,
                ] {
                    let run = |by_answer: bool| {
                        let mut refusals: Vec<_> = (0..3).map(|_| refusal()).collect();
                        let calls = std::cell::RefCell::new(Vec::new());
                        let walked = if by_answer {
                            per_answer(
                                &writers,
                                &one,
                                &mut refusals[..],
                                answered(listed(fails, &calls)),
                            )
                        } else {
                            per_format(&writers, &mut refusals[..], listed(fails, &calls))
                        };
                        let refused: Vec<bool> = (0..3).map(|f| refusals[f].refused()).collect();
                        (
                            walked.map_err(|error| error.to_string()),
                            calls.take(),
                            refused,
                        )
                    };
                    assert_eq!(run(true), run(false), "alone: {alone}");
                }
            }
        }
        // The ordinary path walks once.
        let mut refusals: Vec<_> = (0..3).map(|_| FormatRefusal::FailsCall).collect();
        let calls = std::cell::RefCell::new(Vec::new());
        let walked = per_answer(
            &writers,
            &answers(&[2, 2, 2]),
            &mut refusals[..],
            answered(listed(none, &calls)),
        );
        assert_eq!(walked.unwrap(), [3]);
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
    }

    // FailsCall: the error of the call is the format of lowest position among those that fail,
    // whichever answer it has; an answer whose first live format comes after it is not walked.
    #[test]
    fn the_call_fails_with_its_first_failing_formats_error() {
        let fails = |writers: &FoundWriters<'_>| {
            writers
                .writers
                .iter()
                .any(|writer| matches!(writer, FoundWriter::Pairwise | FoundWriter::Structured))
        };
        // Formats [6, 0, 15], each its own answer, 0 and 15 failing: 0's error; 15 is not walked.
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Pairwise,
            FoundWriter::Structured,
        ]);
        let mut refusals: Vec<_> = (0..3).map(|_| FormatRefusal::FailsCall).collect();
        let calls = std::cell::RefCell::new(Vec::new());
        let error = per_answer(
            &writers,
            &answers(&[0, 1, 2]),
            &mut refusals[..],
            answered(listed(fails, &calls)),
        )
        .unwrap_err();
        assert_eq!(error.to_string(), "refuses [Pairwise]");
        assert_eq!(*calls.borrow(), [FormatWalk::Live, FormatWalk::Live]);
        // Formats [6, 15, 0], 6 and 0 sharing the first answer: the first answer fails at 0
        // (position 2), the second at 15 (position 1), whose error is the call's.
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Structured,
            FoundWriter::Pairwise,
        ]);
        let mut refusals: Vec<_> = (0..3).map(|_| FormatRefusal::FailsCall).collect();
        let error = per_answer(
            &writers,
            &answers(&[1, 2, 1]),
            &mut refusals[..],
            answered(listed(fails, &calls)),
        )
        .unwrap_err();
        assert_eq!(error.to_string(), "refuses [Structured]");
    }

    // FailsAlone: a format that fails alone in its answer's walks is dropped, for the later
    // answers too; the other answers' results are joined in their order.
    #[test]
    fn a_format_fails_alone_in_its_own_answer() {
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Pairwise,
            FoundWriter::Structured,
        ]);
        let mut refusals: Vec<_> = (0..3).map(|_| FormatRefusal::FailsAlone).collect();
        let calls = std::cell::RefCell::new(Vec::new());
        let walked = per_answer(
            &writers,
            &answers(&[0, 1, 2]),
            &mut refusals[..],
            answered(listed(has_pairwise, &calls)),
        );
        assert_eq!(walked.unwrap(), [1, 1]);
        let refused: Vec<bool> = refusals.iter().map(FormatRefusal::refused).collect();
        assert_eq!(refused, [false, true, false]);
        // Every format of the call refused before: `per_format` of the call.
        let calls = std::cell::RefCell::new(Vec::new());
        let walked = per_answer(
            &writers,
            &answers(&[0, 1, 2]),
            &mut [
                FormatRefusal::Refused(anyhow::anyhow!("0")),
                FormatRefusal::Refused(anyhow::anyhow!("1")),
                FormatRefusal::Refused(anyhow::anyhow!("2")),
            ][..],
            answered(listed(|_| false, &calls)),
        );
        assert_eq!(walked.unwrap(), [0]);
        assert_eq!(*calls.borrow(), [FormatWalk::Live]);
    }

    // Each walk of `per_answer` is given its answer and the call's formats that it stands for
    // (`per_format_of`): the answer's live formats, one alone, those that stay; a check that
    // reads more of a format than its writer (blastp's checks of each answer's reports) reads
    // those formats.
    #[test]
    fn each_walk_is_given_its_answer_and_its_formats() {
        let writers = call(vec![
            FoundWriter::Annots,
            FoundWriter::Pairwise,
            FoundWriter::Structured,
        ]);
        let mut refusals: Vec<_> = (0..3).map(|_| FormatRefusal::FailsAlone).collect();
        let mut seen: Vec<(usize, FormatWalk, Vec<usize>)> = Vec::new();
        let walked = per_answer(
            &writers,
            &answers(&[1, 2, 1]),
            &mut refusals[..],
            |writers, which, (answer, kept)| -> anyhow::Result<Vec<usize>> {
                seen.push((
                    answer,
                    which,
                    (0..3).filter(|&format| kept(format)).collect(),
                ));
                if (writers.writers.iter()).any(|writer| matches!(writer, FoundWriter::Structured))
                {
                    return Err(anyhow::anyhow!("structured"));
                }
                Ok(vec![answer])
            },
        );
        assert_eq!(walked.unwrap(), [0, 1]);
        assert_eq!(
            seen,
            [
                (0, FormatWalk::Live, vec![0, 2]),
                (0, FormatWalk::Alone(0), vec![0]),
                (0, FormatWalk::Alone(2), vec![2]),
                (0, FormatWalk::Passing, vec![0]),
                (1, FormatWalk::Live, vec![1]),
            ]
        );
        let refused: Vec<bool> = (0..3).map(|format| refusals[format].refused()).collect();
        assert_eq!(refused, [false, false, true]);
        // One answer: the walks of the call, as answer `FormatAnswers::FIRST`.
        let mut seen: Vec<(usize, Vec<usize>)> = Vec::new();
        let mut refusals: Vec<_> = (0..3).map(|_| FormatRefusal::FailsCall).collect();
        let walked = per_answer(
            &writers,
            &answers(&[1, 1, 1]),
            &mut refusals[..],
            |_, _, (answer, kept)| -> anyhow::Result<Vec<usize>> {
                seen.push((answer, (0..3).filter(|&format| kept(format)).collect()));
                Ok(vec![answer])
            },
        );
        assert_eq!(walked.unwrap(), [0]);
        assert_eq!(seen, [(0, vec![0, 1, 2])]);
    }
}

// Line RG-XT item X7-6c (DESIGN_6c 2.2): the one rule for "a find that NCBI's exact rule surely
// takes", shared by `FoundShown`'s holders and the `-subject` archive's finds: a find by the id
// itself always, a weak find or one by a name-only text id where one of the query's ids passes
// `relation::weak_match_holds`.
#[test]
fn a_holder_is_taken_where_ncbis_exact_rule_takes_it() {
    let held = |text: &str| believed(text);
    // Own, not weak: taken, whatever the ids held.
    assert!(holder_taken(
        false,
        &id("lcl|kco1"),
        Some(&held("lcl|kco1"))
    ));
    assert!(holder_taken(false, &id("lcl|kco1"), None));
    // A record without an id, whose generated id `lcl|Subject_1` the query `lcl|Subject_1` holds:
    // an own find, taken.
    assert!(holder_taken(
        false,
        &id("lcl|Subject_1"),
        Some(&held("lcl|Subject_1"))
    ));
    // Weak, by an accession without a version: taken by the query's versioned id.
    assert!(holder_taken(
        true,
        &id("gb|KCW91004|"),
        Some(&held("gb|KCW91004.1|"))
    ));
    // Weak by the weak keys alone (a `pir` accession that packs): not taken. Not weak, no holder
    // of a weak find: not taken.
    assert!(!holder_taken(
        true,
        &id("pir|AB12|"),
        Some(&held("pir||AB12"))
    ));
    assert!(!holder_taken(true, &id("gb|KCW91004|"), None));
    // A name-only text id (no accession) goes through the rule although it is not weak: a holder
    // of the same Seq-id choice and release is taken, one that is not and none are not taken.
    let name_only = id("sp||NAMEY");
    assert!(name_only
        .textseq()
        .is_some_and(|text| text.accession.is_none() && text.name.is_some()));
    assert!(holder_taken(false, &name_only, Some(&held("sp||NAMEY"))));
    assert!(!holder_taken(false, &name_only, None));
    assert!(!holder_taken(false, &name_only, Some(&held("gb||NAMEY"))));
}

// Line RG-XT item X7-6c (DESIGN_6c 2.3): the predicates of the `-subject` archive follow the
// program's own find rule (`WrittenFinds`) in every program (each program's archive writes its
// finds since step 4b), in every set of the call's writers.
#[test]
fn the_subject_archive_predicates_follow_the_programs_finds() {
    use crate::blastinput::app::Program;
    let writers = |program, writers, finds| FoundWriters {
        program,
        writers,
        search_reads: SearchReads::None,
        finds,
        alone: false,
        split: false,
    };
    let archive_of = |program, finds| writers(program, vec![FoundWriter::SubjectArchive], finds);
    let archive = |finds| archive_of(Program::Blastp, finds);
    let all_values = [
        WrittenFinds::All,
        WrittenFinds::GeneratedOnly,
        WrittenFinds::WithoutRows,
        WrittenFinds::Refused,
    ];
    // Every program's archive (BLASTP's for blastp, psiblast and deltablast): its own rule
    // decides, and the archive alone shows the finds where the rule writes own finds (`All`,
    // `WithoutRows`).
    for program in [
        Program::Blastp,
        Program::Blastn,
        Program::Tblastx,
        Program::Blastx,
        Program::Tblastn,
    ] {
        for finds in all_values {
            let alone = archive_of(program, finds);
            assert_eq!(
                alone.finds_of(&FoundWriter::SubjectArchive),
                finds,
                "{program:?}"
            );
            assert_eq!(
                alone.shows_shown(),
                matches!(finds, WrittenFinds::All | WrittenFinds::WithoutRows),
                "{program:?} {finds:?}"
            );
        }
    }
    // The sets: each writer's own verdict decides (`shows_one`, line RG-XT item X7-2h). The
    // archive alone and beside the Seq-annots show what resolve handed them (where the program's
    // rule writes own finds); a table or a structured report of a program whose rows read the
    // found letters writes the found query (`writes_one`), and BLASTN's default table reads none,
    // so each shows the find beside the archive as alone, BLASTN's structured reports too (rows
    // `db.x76.blastn.own_lcl.p2.f5` and `.p2.f13`, alone).
    let set = |program, with: Vec<FoundWriter<'static>>| {
        let mut all = vec![FoundWriter::SubjectArchive];
        all.extend(with);
        writers(program, all, WrittenFinds::All).shows_shown()
    };
    assert!(set(Program::Blastp, vec![]));
    assert!(set(Program::Blastp, vec![FoundWriter::Annots]));
    assert!(set(Program::Blastp, vec![FoundWriter::Table(None)]));
    assert!(set(Program::Blastn, vec![FoundWriter::Table(None)]));
    assert!(set(Program::Blastp, vec![FoundWriter::Structured]));
    assert!(set(Program::Blastn, vec![FoundWriter::Structured]));
    let alone = |program, writer| writers(program, vec![writer], WrittenFinds::All).shows_shown();
    assert!(alone(Program::Blastn, FoundWriter::Structured));
    // The archive writes the Bioseq and reads no letter of the found query, and writes no
    // generated-id find (`generated_effect` keeps its effect).
    let found = subject("lcl|Query_1");
    let alone = archive(WrittenFinds::All);
    assert!(!alone.needs_found_letters(1) && !alone.reads_aligned_rows() && !alone.writes_found());
    assert_eq!(
        alone.generated_effect(&found, 1, (false, true, false), &FoundMatch::default),
        Some(SUBJECT_ARCHIVE_EFFECT)
    );
}

// Line RG-XT item X7-6c (PLAN_6c step 4): the `-subject` archives of BLASTX and TBLASTN write
// only the weak find that NCBI's mapper does not take for one sequence (the kinds of the probe,
// tests/db_search/x76: BLASTX's subjects kcp.fa, TBLASTN's kcn.fa): rule 1 refuses every other
// kind before the archive, in its own words (the found query's id), and the weak `pir` find is
// archived with its query's number.
#[test]
fn the_mappers_archive_keeps_rule_1_for_each_kind() {
    use crate::blastinput::app::Program;
    use crate::seqid::id_scope::subject_find_refusal;
    for (program, own_ref) in [
        ((Program::Blastx, "BLASTX"), "ref|NP_912002.1|"),
        ((Program::Tblastn, "TBLASTN"), "ref|NM_912002.1|"),
    ] {
        let resolve = |pair| {
            resolve_subject_finds(pair, vec![FoundWriter::SubjectArchive], program)
                .map(|finds| (finds.finds().to_vec(), finds.archived().to_vec()))
                .map_err(|refused| (refused.error.to_string(), refused.found.archived().to_vec()))
        };
        for (kind, pair) in [
            ("own_lcl", ("lcl|kco1", "lcl|kco1")),
            ("own_ref", (own_ref, own_ref)),
            ("own_pdb", ("pdb|9KC3|A", "pdb|9KC3|A")),
            ("weak_unver", ("gb|KCW91004|", "gb|KCW91004.1|")),
            ("weak_name", ("gb|KCW91005.1|KCNAMEE", "gb||KCNAMEE")),
            ("weak_alone", ("gb||KCNAMEF", "gb|KCW91006.1|KCNAMEF")),
        ] {
            assert_eq!(
                resolve(pair),
                Err((
                    subject_find_refusal(&id(pair.1), program.1).to_string(),
                    Vec::new()
                )),
                "{kind} {program:?}"
            );
        }
        assert_eq!(
            resolve(("pir|KCPIR7|", "pir||KCPIR7")),
            Ok((vec![4], vec![(4, 0)])),
            "{program:?}"
        );
    }
}

// Line RG-XT item X7-6c (DESIGN_6c 2.2): `SubjectFinds::resolve` rule 2 where the program's archive
// writes finds. A find of one numbered query by the Seq-align id that NCBI's exact rule takes (own,
// a record without an id found by its generated id `lcl|Subject_1`, weak true) is found and kept
// for the archive (`archived`: the subject index and the query's number), and so is, of several
// queries (`Found::Several`), the one that NCBI's scope takes by their ids (item X7-2g-R3); several
// whose ids tell none, a weak find by the weak keys alone, a query of a later batch, BLASTX's and
// TBLASTN's mapper (rule 1) and the narrower find rules (`WrittenFinds::Refused`, `GeneratedOnly`,
// `WithoutRows`) are refused, and a display find is written with nothing archived. Every program's
// archive writes its finds since step 4b.
#[test]
fn the_subject_archive_keeps_the_finds_that_ncbis_rule_takes() {
    use crate::blastinput::app::Program;
    use crate::seqid::id_scope::subject_find_refusal;
    let blastp = (Program::Blastp, "BLASTP");
    let own = ("lcl|kco1", "lcl|kco1");
    let display = ("gi|91008|lcl|kcd8", "lcl|kcd8");
    let weak = ("gb|KCW91004|", "gb|KCW91004.1|");
    let superset = ("pir|AB12|", "lcl|qa pir||AB12");
    let several = ("gb|KCW91004|", "gb|KCW91004.1| gb|KCW91004.2|");
    let reversed = ("gb|KCW91004|", "gb|KCW91004.2| gb|KCW91004.1|");
    let alike = ("gb|KCW91004|", "gb|KCW91004.1|NAMEA gb|KCW91004.1|NAMEB");
    let later = ("lcl|kco1", "lcl|qa / lcl|kco1");
    // A record without an id (`~`), whose generated id `lcl|Subject_1` is the query's id.
    let generated = ("~lcl|Subject_1", "lcl|Subject_1");
    let words = |text: &str, program| subject_find_refusal(&id(text), program).to_string();
    let resolve = |pair, writers: Vec<FoundWriter<'static>>, program| {
        resolve_subject_finds(pair, writers, program)
            .map(|finds| (finds.finds().to_vec(), finds.archived().to_vec()))
            .map_err(|refused| (refused.error.to_string(), refused.found.archived().to_vec()))
    };
    let archive = || vec![FoundWriter::SubjectArchive];
    // BLASTX's and TBLASTN's mapper (rule 1) refuses an own find (by a generated id too) and a
    // weak find by an accession; a display find is written and not archived.
    for program in [(Program::Tblastn, "TBLASTN"), (Program::Blastx, "BLASTX")] {
        for (pair, named) in [
            (own, "lcl|kco1"),
            (generated, "lcl|Subject_1"),
            (weak, "gb|KCW91004.1|"),
        ] {
            assert_eq!(
                resolve(pair, archive(), program),
                Err((words(named, program.1), Vec::new())),
                "{pair:?} {program:?}"
            );
        }
        assert_eq!(
            resolve(display, archive(), program),
            Ok((vec![4], Vec::new())),
            "{program:?}"
        );
    }
    // BLASTP's, BLASTN's and TBLASTX's archives: their own find is archived, by a generated id
    // too.
    for program in [
        blastp,
        (Program::Blastn, "BLASTN"),
        (Program::Tblastx, "TBLASTX"),
    ] {
        for pair in [own, generated] {
            assert_eq!(
                resolve(pair, archive(), program),
                Ok((vec![4], vec![(4, 0)])),
                "{pair:?} {program:?}"
            );
        }
    }
    // Own, and weak where the exact rule takes it: found and archived, with the found query's
    // number (the query after `lcl|qa` is number 1).
    assert_eq!(resolve(own, archive(), blastp), Ok((vec![4], vec![(4, 0)])));
    assert_eq!(
        resolve(("lcl|kco1", "lcl|qa lcl|kco1"), archive(), blastp),
        Ok((vec![4], vec![(4, 1)]))
    );
    assert_eq!(
        resolve(weak, archive(), blastp),
        Ok((vec![4], vec![(4, 0)]))
    );
    // A record without an id found by its generated id `lcl|Subject_1` (rows
    // `db.x76.*.gen.f11`): found and archived as an own find.
    assert_eq!(
        resolve(generated, archive(), blastp),
        Ok((vec![4], vec![(4, 0)]))
    );
    // A display find changes nothing in the archive.
    assert_eq!(
        resolve(display, archive(), blastp),
        Ok((vec![4], Vec::new()))
    );
    // Several queries: the later version is archived, in either order of the queries, as NCBI
    // BLAST+ 2.17.0 writes it (row `db.x76.blastp.several.f11`; the weak match takes the better
    // handle, scope_info.cpp:865-882, `CSeq_id_Textseq_Tree::IsBetterVersion`).
    for (pair, query) in [(several, 1), (reversed, 0)] {
        assert_eq!(
            resolve(pair, archive(), blastp),
            Ok((vec![4], vec![(4, query)])),
            "{pair:?}"
        );
    }
    // Several queries whose ids tell none, the weak keys alone, a later batch's query: refused.
    assert_eq!(
        resolve(alike, archive(), blastp),
        Err((words("gb|KCW91004.1|NAMEA", "BLASTP"), Vec::new()))
    );
    assert_eq!(
        resolve(superset, archive(), blastp),
        Err((words("pir||AB12", "BLASTP"), Vec::new()))
    );
    assert_eq!(
        resolve(later, archive(), blastp),
        Err((words("lcl|kco1", "BLASTP"), Vec::new()))
    );
    // Beside a table the find is the table's too (the reports' `check` judges the pair): found,
    // archived. Beside a pairwise report that refuses it (TBLASTX's): refused.
    assert_eq!(
        resolve(
            own,
            vec![FoundWriter::SubjectArchive, FoundWriter::Table(None)],
            blastp
        ),
        Ok((vec![4], vec![(4, 0)]))
    );
    assert_eq!(
        resolve(
            own,
            vec![FoundWriter::SubjectArchive, FoundWriter::Pairwise],
            (Program::Tblastx, "TBLASTX")
        ),
        Err((words("lcl|kco1", "TBLASTX"), Vec::new()))
    );
    // A call without the archive keeps nothing for it (`archived` empty), where the program's
    // archive would write the find: BLASTP's own find and BLASTX's weak `pir` find beside a table
    // alone are found, not archived (BLASTX keeps, or reads again, the found records of
    // `archived` for its archive: `blastx::native::archived_records`).
    assert_eq!(
        resolve(own, vec![FoundWriter::Table(None)], blastp),
        Ok((vec![4], Vec::new()))
    );
    assert_eq!(
        resolve(
            ("pir|KCPIR7|", "pir||KCPIR7"),
            vec![FoundWriter::Table(None)],
            (Program::Blastx, "BLASTX")
        ),
        Ok((vec![4], Vec::new()))
    );
    // BLASTX's and TBLASTN's mapper (rule 1) refuses before the archive.
    for program in [(Program::Blastx, "BLASTX"), (Program::Tblastn, "TBLASTN")] {
        assert_eq!(
            resolve(own, archive(), program),
            Err((words("lcl|kco1", program.1), Vec::new())),
            "{program:?}"
        );
    }
    // The program's own find rule. A psiblast or deltablast round that makes a PSSM of the found
    // query's letters archives the find as any other (`WrittenFinds::All`, line RG-XT item
    // X7-2d), and psiblast's searches of a PSSM query keep the refusal (`GeneratedOnly`).
    for finds in [
        WrittenFinds::Refused,
        WrittenFinds::GeneratedOnly,
        WrittenFinds::WithoutRows,
    ] {
        let found = resolve_subject_finds_with(own, archive(), blastp, finds)
            .map(|finds| finds.archived().to_vec())
            .map_err(|refused| refused.error.to_string());
        assert_eq!(found, Err(words("lcl|kco1", "BLASTP")), "{finds:?}");
    }
}

// Review RV2H-1 B2-1 of line RG item X7-2h (F3i): beside outfmt 5, whose scope holds the run's
// queries, a walk of formats that keep one batch's scope finds no later batch's query by the
// Seq-align id. A query of the reporting batch that the later one hides (`pir||KCPIR7`, weakly)
// is noted in that batch's span, also where the caller gives every query of the run (psiblast's),
// whose holders past the batch find the later query by the id itself. Outfmt 5's walks keep the
// later query's refusal (`refuse_id_of_a_query`): the sequence's first lookup, at the reporting
// batch, takes `pir||KCPIR7` for the id `pir|KCPIR7|`, and NCBI's scope, kept for the run, then
// searches that query in the later query's place, whose own id is that one (NCBI BLAST+ 2.17.0
// probe `pir_blastp_b1_f5` of `m87/fx2011x`, also blastn, tblastx and psiblast, `BATCH_SIZE=1`:
// both iterations are `pir||KCPIR7 reporting`).
#[test]
fn check_finds_no_later_batchs_query_in_a_walk_of_one_batchs_formats() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: query 0 (record 0); the second: query 1 (record 1).
    let first = read(b">pir||KCPIR7 reporting\nMKV\n");
    let second = read(b">pir|KCPIR7| later\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false], 0).unwrap();
    scopes.add_batch(&second, &[false], 1).unwrap();
    let queries = [
        (believed("pir||KCPIR7"), &b"reporting"[..], 3),
        (believed("pir|KCPIR7|"), &b"later"[..], 4),
    ];
    let record = records(&queries);
    let table = blastp_writers(vec![FoundWriter::Table(None)]);
    let both = blastp_writers(vec![FoundWriter::Table(None), FoundWriter::Xml]);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    // The first batch's records alone, as the callers of every program but psiblast give them.
    let held = |query: usize| record(query).filter(|_| query < 1);
    let checked = |id: &str, writers, record: &dyn Fn(usize) -> _, seen: &mut FoundShown| {
        check(
            seen,
            &db_record(&[(id, "subject", None)]),
            Named::Database(&oid),
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record,
                skipped: None,
                protein: true,
                writers,
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            },
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string())
    };
    for record in [&record as &dyn Fn(usize) -> _, &held] {
        let mut seen = FoundShown::default();
        assert_eq!(
            checked("pir|KCPIR7|", Some(&table), record, &mut seen),
            Ok(())
        );
        assert_eq!(seen.of(0, 1).map(FoundBioseq::length), Some(3));
    }
    for writers in [Some(&both), None] {
        let refusal =
            checked("pir|KCPIR7|", writers, &held, &mut FoundShown::default()).unwrap_err();
        assert!(
            refusal.contains("in the query batch that reports it"),
            "{refusal}"
        );
    }
}

// A refusal made once for several formats (line RG item X7-2h, review RV2H-1 A3): the first keeps
// the error itself, the others its messages, in both of anyhow's texts.
#[test]
fn a_shared_refusal_gives_the_error_once_and_then_its_messages() {
    let made = || anyhow::Error::new(std::fmt::Error).context("the batch's loads");
    let mut refusal = SharedRefusal::of(made());
    let copy = refusal.copy();
    assert!(!copy.is::<std::fmt::Error>());
    let own = refusal.own();
    assert!(own.is::<std::fmt::Error>());
    let later = refusal.own();
    assert!(!later.is::<std::fmt::Error>());
    for error in [copy, own, later] {
        assert_eq!(error.to_string(), made().to_string());
        assert_eq!(format!("{error:#}"), format!("{:#}", made()));
    }
}

// `refuse_xml2_formats`: the live XML2 and JSON formats alone, in list order; a format that fails
// the call gives the call's error, and one that failed alone before keeps its first error.
#[test]
fn a_refusal_of_the_xml2_formats_leaves_the_others() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    let refuse = |formats: &[(&str, FormatRefusal)]| {
        let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
        let mut outputs: Vec<FormatOutput<'_>> = formats
            .iter()
            .zip(&mut sinks)
            .map(|((outfmt, refusal), sink)| FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: match refusal {
                    FormatRefusal::FailsAlone => FormatRefusal::FailsAlone,
                    FormatRefusal::Refused(error) => {
                        FormatRefusal::Refused(anyhow::anyhow!("{error}"))
                    }
                    _ => FormatRefusal::FailsCall,
                },
                sink: OutputSink::Writer(sink),
            })
            .collect();
        let result = refuse_xml2_formats(&mut outputs, anyhow::anyhow!("dropped"));
        let refused: Vec<Option<String>> = outputs
            .iter_mut()
            .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
            .collect();
        (result.map_err(|error| error.to_string()), refused)
    };
    let dropped = || Some("dropped".to_owned());
    assert_eq!(
        refuse(&[
            ("5", FormatRefusal::FailsCall),
            ("13", FormatRefusal::FailsAlone),
            ("16", FormatRefusal::FailsAlone),
            ("15", FormatRefusal::Refused(anyhow::anyhow!("before"))),
            ("0", FormatRefusal::FailsAlone),
        ]),
        (
            Ok(()),
            vec![None, dropped(), dropped(), Some("before".to_owned()), None]
        )
    );
    assert_eq!(
        refuse(&[
            ("15", FormatRefusal::FailsAlone),
            ("14", FormatRefusal::FailsCall),
            ("16", FormatRefusal::FailsAlone),
        ]),
        (Err("dropped".to_owned()), vec![dropped(), None, None])
    );
    assert_eq!(
        refuse(&[("6", FormatRefusal::FailsCall)]),
        (Ok(()), vec![None])
    );
}

// Line RG item X7-2h (review RV2H-2 N2): beside outfmt 5, a walk of formats that keep one batch's
// scope (no outfmt 5: `FoundWriters::keeps_run_scope`) finds by a Seq-align id that the run's
// scope matches to several queries (`Found::Several`) what the reporting batch's scope alone
// finds, as their command lines alone: of several queries of that batch, the one that the batch's
// scope takes (item b5-2 of line RG-KB; not the words of both outcomes); of one query of it, that
// query; of none, nothing.
#[test]
fn check_finds_what_the_reporting_batch_holds_of_several_queries_beside_outfmt_5() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: queries 0 to 2; the second: queries 3 and 4.
    let first =
        read(b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKV\n");
    let second = read(b">gb|AAQ00001.2| four\nMKV\n>gb|AAQ00005.1| five\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false; 3], 0).unwrap();
    scopes.add_batch(&second, &[false; 2], 3).unwrap();
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 3),
        (believed("gb|AAQ00001.2|"), &b"four"[..], 3),
        (believed("gb|AAQ00005.1|"), &b"five"[..], 3),
    ];
    let record = records(&queries);
    let table = blastp_writers(vec![FoundWriter::Table(None)]);
    let run = SeenRun {
        placements: NO_PLACEMENTS,
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: None,
        protein: true,
        writers: Some(&table),
        shown: Default::default(),
        taxdb: false,
        loads_found: false,
        load_texts: false,
        found: NOT_COMPARED,
        other_batches: None,
    };
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(5);
    let checked = |id: &str, query: usize| {
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &db_record(&[(id, "subject", None)]),
            Named::Database(&oid),
            (query, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string());
        let found = seen
            .of(query, 1)
            .map(|bioseq| bioseq.tabular_ids()[0].clone());
        (checked, found)
    };
    // Both versions in the reporting batch: the query that the batch's scope takes of them (item
    // b5-2 of line RG-KB: `gb|AAQ00002.2|`, whose handle is better than `gb|AAQ00002.1|`'s).
    assert_eq!(
        checked("gb|AAQ00002|", 0),
        (Ok(()), Some(b"gb|AAQ00002.2|".to_vec()))
    );
    // One version in each batch: the reporting batch's query.
    for (query, own) in [(0, "gb|AAQ00001.1|"), (3, "gb|AAQ00001.2|")] {
        let (checked, found) = checked("gb|AAQ00001|", query);
        assert_eq!(checked, Ok(()), "{query}");
        assert_eq!(found, Some(own.as_bytes().to_vec()), "{query}");
    }
    // None in the reporting batch: nothing found, the sequence itself.
    assert_eq!(checked("gb|AAQ00002|", 3), (Ok(()), None));
}

// Line RG-XT item X7-2h-V3 (probe `self3` of h/lead90/SELF.md, NCBI BLAST+ 2.17.0): outfmt 5's
// scope of the run finds a reported database sequence as a query of a later batch (`lcl|v3c`,
// batch 2) by its own Seq-align id. NCBI writes the reporting batch's XML with the sequence itself
// and searches the later query as the sequence: where the query is the sequence's own record
// (`own_record`: one definition line, its ids, title and letters, no taxid) the check lets it
// through (`own_record_of_another_batch`) and notes nothing, in outfmt 5 alone and beside other
// formats; another title, ids, letters or a taxid, letters that the caller dropped, no
// `SeenRun::other_batches` and a weak find keep LOSAT's refusal with its words.
#[test]
fn check_lets_a_later_batchs_query_through_where_it_is_the_sequences_own_record() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: query 0 (record 0); the second: queries 1 and 2 (records 1 and 2).
    let first = read(b">lcl|v3a reporting\nMKVLA\n");
    let second = read(b">lcl|v3b other\nWWWW\n>lcl|v3c later homolog\nMKVLAG\n");
    let records: Vec<&crate::record::FastaRecord> = first.iter().chain(&second).collect();
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false], 0).unwrap();
    scopes.add_batch(&second, &[false, false], 1).unwrap();
    let xml = blastp_writers(vec![FoundWriter::Xml]);
    let call = blastp_writers(vec![
        FoundWriter::Xml,
        FoundWriter::Table(None),
        FoundWriter::Annots,
        FoundWriter::Pairwise,
    ]);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(2);
    // The callers give the reporting batch's queries alone (`query < end`).
    let held = |query: usize| {
        records
            .get(query)
            .filter(|_| query < 1)
            .map(|record| QueryRecordRef::of(record))
    };
    let whole = |item: usize| records.get(item).map(|record| QueryRecordRef::of(record));
    let dropped = |item: usize| {
        records.get(item).map(|record| QueryRecordRef {
            letters: &[],
            ..QueryRecordRef::of(record)
        })
    };
    let checked = |subject: &ParsedSubject,
                   writers,
                   record: &dyn Fn(usize) -> _,
                   stored: &[u8],
                   later: bool| {
        let letters = |_: u32| Some(stored.to_vec());
        let mut seen = FoundShown::default();
        let result = check(
            &mut seen,
            subject,
            Named::Database(&oid),
            (0, 2),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &held,
                skipped: None,
                protein: true,
                writers: Some(writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: later.then_some(OtherBatches {
                    record,
                    letters: &letters,
                    load_throws: &|_, _| false,
                    domain: &no_domain,
                    reloads: &|_, _| true,
                }),
            },
            "BLASTP",
        )
        .map_err(|refusal| refusal.to_string());
        (result, seen.of(0, 2).is_some())
    };
    let own = db_record(&[("lcl|v3c", "later homolog", None)]);
    for writers in [&xml, &call] {
        assert_eq!(
            checked(&own, writers, &whole, b"MKVLAG", true),
            (Ok(()), false)
        );
    }
    let refused = |result: (Result<(), String>, bool)| {
        let (Err(refusal), false) = &result else {
            panic!("{result:?}");
        };
        assert!(
            refusal.starts_with("database sequence 2 has the Seq-id of a query read with")
                && refusal.contains("in the query batch that reports it"),
            "{refusal}"
        );
    };
    for subject in [
        db_record(&[("lcl|v3c", "later homolog", Some(9606))]),
        db_record(&[("lcl|v3c", "another title", None)]),
        db_record(&[
            ("lcl|v3c", "later homolog", None),
            ("lcl|v3x", "later homolog", None),
        ]),
    ] {
        refused(checked(&subject, &xml, &whole, b"MKVLAG", true));
    }
    for letters in [&b"MKVLAA"[..], b"MKVLA", b"MKVLAGG", b""] {
        refused(checked(&own, &xml, &whole, letters, true));
    }
    refused(checked(&own, &xml, &dropped, b"MKVLAG", true));
    refused(checked(&own, &xml, &whole, b"MKVLAG", false));
    // `own_record` itself: the record's letters compare in upper case, and an empty title is the
    // sequence's absent one.
    let lower = read(b">lcl|v3c later homolog\nmkvlag\n");
    assert!(own_record(&own, QueryRecordRef::of(&lower[0]), || Some(
        b"MKVLAG".to_vec()
    )));
    let untitled = read(b">lcl|v3c\nMKVLAG\n");
    let no_title = ParsedSubject::new(crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: None,
            ids: believed("lcl|v3c").ids,
            ..Default::default()
        }],
        utf8: false,
    })
    .unwrap();
    assert!(own_record(
        &no_title,
        QueryRecordRef::of(&untitled[0]),
        || { Some(b"MKVLAG".to_vec()) }
    ));
    assert!(!own_record(
        &own,
        QueryRecordRef::of(&untitled[0]),
        || Some(b"MKVLAG".to_vec())
    ));
    // A sequence with another id beside the record's is not its own record.
    let more_ids = db_record(&[("gi|779|lcl|v3c", "later homolog", None)]);
    assert!(!own_record(
        &more_ids,
        QueryRecordRef::of(&second[1]),
        || Some(b"MKVLAG".to_vec())
    ));
}

// The same find in a deltablast run with `-show_domain_hits` whose domain database serves the
// sequence's Seq-align id while its load from `-db` throws (line PS item PS-FQB-O3, review r9
// R9-2; `pdbdual` with a domain database that holds a plain `pdb|1AB1|A`, outfmt 5 with
// `-parse_deflines`, the prefetch off, NCBI BLAST+ 2.17.0: the later query is written with the
// domain sequence's title and `Hit`s). NCBI's scope asks the domain database's loader first, so
// that Bioseq enters the kept scope and is taken for the later query: `check` refuses the find
// (`ParsedSubject::loaded_by_domain`, then `own_record_of_another_batch`'s `domain`), also where
// the query is the sequence's own record. Where the throw stays (the domain database does not
// serve the id, or its own load throws too), nothing enters the scope and the find passes.
#[test]
fn check_refuses_a_later_batchs_query_whose_sequence_the_domain_database_loads() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let input = parsed_queries(
        b">lcl|qn0 first\nMKVLA\n>pdb|1AB1|A query title\nMKV\n>lcl|v3c later homolog\nMKVLAG\n",
    );
    // The first batch: query 0; the second: queries 1 and 2.
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "DELTABLAST").with_batch_starts(true);
    scopes.add_batch(&input[..1], &[false], 0).unwrap();
    scopes.add_batch(&input[1..], &[false, false], 1).unwrap();
    let writers = blastp_writers(vec![FoundWriter::Xml]);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let whole = |item: usize| input.get(item).map(QueryRecordRef::of);
    let held = |query: usize| whole(query).filter(|_| query < 1);
    let letters = |_: u32| Some(b"MKVLAG".to_vec());
    let checked = |subject: &ParsedSubject, served: bool| {
        let domain = |_: &ParsedSubject| served;
        let mut seen = FoundShown::default();
        let result = check(
            &mut seen,
            subject,
            Named::Database(&|| crate::seqdb::Oid::of_unrestricted(1)),
            (0, 1),
            &hsps,
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                can_show: true,
                known: 0..usize::MAX,
                record: &held,
                skipped: None,
                placements: NO_PLACEMENTS,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: Some(OtherBatches {
                    record: &whole,
                    letters: &letters,
                    load_throws: &|_, _| false,
                    domain: &domain,
                    reloads: &|_, _| true,
                }),
            },
            "DELTABLAST",
        )
        .map_err(|refusal| refusal.to_string());
        assert!(seen.is_empty());
        result
    };
    let refused = |result: Result<(), String>| {
        let refusal = result.unwrap_err();
        assert!(
            refusal.starts_with("database sequence 1 has the Seq-id of a query read with")
                && refusal.contains("in the query batch that reports it"),
            "{refusal}"
        );
    };
    // `pdbdual`'s dual record, whose Bioseq's build throws.
    let dual_db = open_protein_db("pdbchain/pdbdual");
    let dual = pdbdual_dual(&dual_db);
    // The later query's own record, whose lookup throws on the id.
    let own = db_record(&[("lcl|v3c", "later homolog", None)]);
    let own_throws =
        own.clone()
            .found_instead(Some(crate::report::db_subject::FoundInstead::ThrowsOnId(
                crate::ncbi_exception::NcbiException::new(
                    crate::seqdb::isam::OBJECT_ID_GET_ID,
                    "Error: ... is not a valid ordinal id",
                ),
            )));
    for subject in [&dual, &own_throws] {
        assert!(subject.lookup_throws().is_some());
        for served in [false, true] {
            assert_eq!(checked(subject, served), Ok(()), "{served}");
        }
        let loaded = subject.loaded_by_domain();
        assert!(loaded.lookup_throws().is_none() && loaded.prefetch_stops().is_none());
        refused(checked(&loaded, true));
    }
    // The domain database's answer alone decides for the query's own record.
    assert_eq!(checked(&own_throws.loaded_by_domain(), false), Ok(()));
    refused(checked(&own, true));
}

// The same find where the run's scope matches the sequence's id weakly: truly (`gb|AB000002.1|` of
// the later query for the stored `gb|AB000002|`) and only by LOSAT's superset of NCBI's weak keys
// (`pir||AB12` for `pir|AB12|`, which packs), or finds several later queries (`gb|AAQ00002.1|` and
// `gb|AAQ00002.2|` for `gb|AAQ00002|`): NCBI's weak rule is not pinned (checklist item 3), so the
// check keeps its refusal whatever the records hold. A find of a generated id
// (`Found::Later`) is never let through either.
#[test]
fn check_keeps_the_refusal_of_a_later_batchs_query_found_weakly() {
    use crate::blastinput::query_batch::{BatchOfFind, BatchQueries, QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let first = read(b">lcl|v3a reporting\nMKVLA\n");
    let xml = blastp_writers(vec![FoundWriter::Xml]);
    let letters = |_: u32| Some(b"MKVLAG".to_vec());
    let refusal = |later: &[u8], stored: &str| {
        let held = |query: usize| first.get(query).map(QueryRecordRef::of);
        let second = read(later);
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
        scopes.add_batch(&first, &[false], 0).unwrap();
        scopes
            .add_batch(&second, &vec![false; second.len()], 1)
            .unwrap();
        let other = |item: usize| {
            item.checked_sub(1)
                .and_then(|at| second.get(at))
                .map(QueryRecordRef::of)
        };
        let oid = || crate::seqdb::Oid::of_unrestricted(1);
        check(
            &mut FoundShown::default(),
            &db_record(&[(stored, "later", None)]),
            Named::Database(&oid),
            (0, 1),
            &ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            },
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &held,
                skipped: None,
                protein: true,
                writers: Some(&xml),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: Some(OtherBatches {
                    record: &other,
                    letters: &letters,
                    load_throws: &|_, _| false,
                    domain: &no_domain,
                    reloads: &|_, _| true,
                }),
            },
            "BLASTP",
        )
        .unwrap_err()
        .to_string()
    };
    for (later, stored) in [
        (&b">gb|AB000002.1| later\nMKVLAG\n"[..], "gb|AB000002|"),
        (b">pir||AB12 later\nMKVLAG\n", "pir|AB12|"),
        (
            b">gb|AAQ00002.1| later\nMKVLAG\n>gb|AAQ00002.2| later\nMKVLAG\n",
            "gb|AAQ00002|",
        ),
    ] {
        let refusal = refusal(later, stored);
        assert!(
            refusal.contains("NCBI BLAST+'s scope can match weakly"),
            "{stored}: {refusal}"
        );
    }
    // The predicate itself: only one query found by the id itself, of another batch.
    let own = db_record(&[("lcl|v3a", "reporting", None)]);
    let oid = || crate::seqdb::Oid::of_unrestricted(1);
    let whole = |item: usize| first.get(item).map(QueryRecordRef::of);
    let stored = |_: u32| Some(b"MKVLA".to_vec());
    let other = Some(OtherBatches {
        record: &whole,
        letters: &stored,
        load_throws: &|_, _| false,
        domain: &no_domain,
        reloads: &|_, _| true,
    });
    let lets = |found, batch| {
        own_record_of_another_batch(Named::Database(&oid), (&own, 1), (found, batch), other)
            .is_some()
    };
    let query = Found::Query {
        item: 0,
        weak: false,
    };
    assert!(lets(query, BatchOfFind::Later));
    assert!(lets(query, BatchOfFind::Earlier));
    assert!(!lets(query, BatchOfFind::Reporting));
    assert!(!lets(
        Found::Query {
            item: 0,
            weak: true
        },
        BatchOfFind::Later
    ));
    assert!(!lets(Found::Several { weak: false }, BatchOfFind::Untold));
    assert!(!lets(Found::Later, BatchOfFind::Later));
    assert!(!lets(Found::Unnumbered { weak: false }, BatchOfFind::Later));
    // deltablast's `-show_domain_hits` (deltablast_app.cpp:252-256): where the domain database's
    // loader, asked before `-db`'s, answers the sequence's Seq-align id, NCBI's scope holds the
    // domain sequence for it, so the later query is not shown as the `-db` record.
    let asked = std::cell::Cell::new(0);
    let answers = |subject: &ParsedSubject| {
        asked.set(asked.get() + 1);
        subject.alignment_id() == own.alignment_id()
    };
    let with_domain = other.map(|other| OtherBatches {
        domain: &answers,
        reloads: &|_, _| true,
        ..other
    });
    for batch in [BatchOfFind::Later, BatchOfFind::Earlier] {
        assert!(own_record_of_another_batch(
            Named::Database(&oid),
            (&own, 1),
            (query, batch),
            with_domain
        )
        .is_none());
    }
    assert_eq!(asked.get(), 2);
    // Another record is refused without that lookup.
    let titled = db_record(&[("lcl|v3a", "another title", None)]);
    assert!(own_record_of_another_batch(
        Named::Database(&oid),
        (&titled, 1),
        (query, BatchOfFind::Later),
        with_domain
    )
    .is_none());
    assert_eq!(asked.get(), 2);
}

// Line RG-XT items X7-2h-V3 and X7-2g-R3 (review RV_R3FG G2): the find of an EARLIER batch's query
// by the sequence's own Seq-align id beside outfmt 5 (lead answer L17 of line RG item X7-2h): the
// second batch's query `lcl|v3c` reports the database sequence `lcl|v3a`, the first batch's query.
// Outfmt 5's scope of the run shows that query's Bioseq, the reports whose scope holds one batch
// the sequence itself. In a walk of both it is always the run scope's refusal, before the walk notes
// the pair, whether the reports would write other bytes for the two (a heading, `stitle`, other
// letters) or the same (the default table of the sequence's own record, the Seq-annots): no
// comparison is made (review RV_R3FI, whose H1 to H4 are what comparisons left out). The walk that
// notes each scope apart then gives outfmt 5 the query and the others nothing (NCBI BLAST+ 2.17.0:
// `h/lead137/R3FI/pb`). Outfmt 5 alone notes the query as before.
#[test]
fn check_always_takes_an_earlier_batchs_query_apart_beside_outfmt_5() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // The first batch: query 0 (record 0); the second: queries 1 and 2 (records 1 and 2).
    let first = read(b">lcl|v3a first query\nMKVLA\n");
    let second = read(b">lcl|v3b other\nWWWW\n>lcl|v3c homolog\nMKVLAG\n");
    let records: Vec<&crate::record::FastaRecord> = first.iter().chain(&second).collect();
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    scopes.add_batch(&first, &[false], 0).unwrap();
    scopes.add_batch(&second, &[false, false], 1).unwrap();
    let xml = blastp_writers(vec![FoundWriter::Xml]);
    let same = blastp_writers(vec![
        FoundWriter::Xml,
        FoundWriter::Table(None),
        FoundWriter::Annots,
    ]);
    let titled = blastp_writers(vec![FoundWriter::Xml, FoundWriter::Pairwise]);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &|| std::iter::once(0..5).collect(),
        minus: false,
    };
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    // The callers give the queries up to the reporting batch's end.
    let held = |query: usize| records.get(query).map(|record| QueryRecordRef::of(record));
    let checked =
        |subject: &ParsedSubject, writers: &FoundWriters<'_>, stored: &[u8], other: bool| {
            let letters = |_: u32| Some(stored.to_vec());
            let mut seen = FoundShown::default();
            let checked = check(
                &mut seen,
                subject,
                Named::Database(&oid),
                (2, 0),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &SeenRun {
                    placements: NO_PLACEMENTS,
                    can_show: true,
                    known: 0..usize::MAX,
                    record: &held,
                    skipped: None,
                    protein: true,
                    writers: Some(writers),
                    shown: Default::default(),
                    taxdb: false,
                    loads_found: false,
                    load_texts: false,
                    found: NOT_COMPARED,
                    other_batches: other.then_some(OtherBatches {
                        record: &held,
                        letters: &letters,
                        load_throws: &|_, _| false,
                        domain: &no_domain,
                        reloads: &|_, _| true,
                    }),
                },
                "BLASTP",
            );
            (checked, seen)
        };
    let found = |notes: &ScopeNotes| notes.of(2, 0).is_some();
    let passes =
        |subject: &ParsedSubject, writers: &FoundWriters<'_>, stored: &[u8], other: bool| {
            let (checked, seen) = checked(subject, writers, stored, other);
            assert!(checked.is_ok(), "{checked:?}");
            assert!(found(&seen.notes) && seen.run_notes.is_none());
        };
    let apart =
        |subject: &ParsedSubject, writers: &FoundWriters<'_>, stored: &[u8], other: bool| {
            let (refused, seen) = checked(subject, writers, stored, other);
            let refusal = refused.unwrap_err();
            assert!(
            is_run_scope(&refusal)
                && refusal.to_string().contains(
                    "has the Seq-align id lcl|v3a, the id of an earlier query batch's query read \
                     with -parse_deflines"
                ),
            "{refusal}"
        );
            assert!(!found(&seen.notes));
            let split = FoundWriters {
                split: true,
                ..writers.clone()
            };
            let (split, seen) = checked(subject, &split, stored, other);
            assert!(split.is_ok(), "{split:?}");
            assert!(!found(&seen.notes) && seen.run_notes.as_deref().is_some_and(found));
            assert!(seen.notes.as_itself.is_empty());
        };
    let own = db_record(&[("lcl|v3a", "first query", None)]);
    let others = [
        db_record(&[("lcl|v3a", "first query", Some(9606))]),
        db_record(&[("lcl|v3a", "another title", None)]),
    ];
    for subject in std::iter::once(&own).chain(&others) {
        passes(subject, &xml, b"MKVLA", true);
        apart(subject, &same, b"MKVLA", true);
        apart(subject, &titled, b"MKVLA", true);
    }
    for letters in [&b"MKVLG"[..], b"MKVL", b""] {
        apart(&own, &same, letters, true);
    }
    // A call that does not give the other batches' records too; outfmt 5 alone needs none.
    apart(&own, &same, b"MKVLA", false);
    passes(&own, &xml, b"MKVLA", false);
}

// Review RV_R3FG G1 (b) of line RG-XT item X7-2g-R3 (NCBI BLAST+ 2.17.0, `ek3.faa`,
// `h/lead137/R3FI/pb`): the database sequence `pir|AB12|`, its own record in the first batch, and in
// the second `pir||AB12`, which reports it. NCBI's rule may take that query (`HiddenFind::Query`:
// the table's walk refuses it) unless the batch holds an unpacked accession of the prefix in the
// name's tree (`pir|AB34|NAMEX`), which surely blocks it (`HiddenFind::AsItself`): the table and the
// pairwise report, taken apart from outfmt 5, write the sequence itself, whose description line the
// refusal of display ids does not ask (`FoundFrom::writes_itself`).
#[test]
fn a_query_that_the_batchs_own_ids_block_is_no_find_of_the_batch() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let first = read(b">pir|AB12| database sequence\nMKVLA\n");
    let subject = db_record(&[("pir|AB12|", "database sequence", None)]);
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    let choice = crate::blastinput::app::parse_formatting_string("6 qseqid sseqid slen").unwrap();
    let slen: &'static crate::report::tabular::TabularSpec = Box::leak(Box::new(
        crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastp,
        )
        .unwrap(),
    ));
    let table = blastp_writers(vec![FoundWriter::Xml, FoundWriter::Table(Some(slen))]);
    let pairwise = blastp_writers(vec![FoundWriter::Xml, FoundWriter::Pairwise]);
    let blocker: &[u8] = b">pir|AB34|NAMEX other\nWWWW\n>pir||AB12 weak\nMKVL\n";
    let open: &[u8] = b">gb|AB34|NAMEX other\nWWWW\n>pir||AB12 weak\nMKVL\n";
    for (second, blocked) in [(blocker, true), (open, false)] {
        let second = read(second);
        let records: Vec<&crate::record::FastaRecord> = first.iter().chain(&second).collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
        scopes.add_batch(&first, &[false], 0).unwrap();
        scopes.add_batch(&second, &[false; 2], 1).unwrap();
        let held = |query: usize| records.get(query).map(|record| QueryRecordRef::of(record));
        let letters = |_: u32| Some(b"MKVLA".to_vec());
        let checked = |writers: &FoundWriters<'_>| {
            let mut seen = FoundShown::default();
            let run = SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &held,
                skipped: None,
                protein: true,
                writers: Some(writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: Some(OtherBatches {
                    record: &held,
                    letters: &letters,
                    load_throws: &|_, _| false,
                    domain: &no_domain,
                    reloads: &|_, _| true,
                }),
            };
            let checked = check(
                &mut seen,
                &subject,
                Named::Database(&oid),
                (2, 0),
                &ReportedHsps {
                    num_ident: 1,
                    ranges: &|| std::iter::once(0..4).collect(),
                    minus: false,
                },
                &BatchQueries::Shown(&scopes),
                &run,
                "BLASTP",
            );
            (checked, seen)
        };
        let split = |writers: &FoundWriters<'static>| FoundWriters {
            split: true,
            ..writers.clone()
        };
        for writers in [&table, &pairwise] {
            let (walked, seen) = checked(writers);
            assert!(is_run_scope(&walked.unwrap_err()));
            assert!(seen.of(2, 0).is_none());
            let (apart, seen_apart) = checked(&split(writers));
            let batch = seen_apart.numbered_from(0);
            assert_eq!(batch.writes_itself(2, 0), blocked);
            if blocked {
                assert!(apart.is_ok(), "{apart:?}");
                assert!(batch.of(2, 0).is_none() && !batch.writes_itself(1, 0));
            } else {
                let refusal = apart.unwrap_err();
                assert!(
                    refusal.to_string().contains("can match weakly"),
                    "{refusal}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// Line RG-XT item x72h-earlier-batch-own-record, class A1 (NCBI BLAST+ 2.17.0, probes KBE1 to KBE3,
// 2026-12-24): the first batch's query is the database sequence `gb|AAQ00009|`'s own record, the
// second batch's `gb|AAQ00009.1|`, which the id matches weakly, reports the sequence. Outfmt 5's
// scope of the run shows the first and a table's, of one batch, the second, which the first hides
// in the run's index (`hidden_find_of_the_batch`): the walk of both is the run's scope refusal
// (`is_run_scope`), after which each scope's finds are noted apart; the walk of outfmt 5 alone
// notes the first, a walk of the table the second, also where outfmt 5 has failed before (no
// split, no `alone`). Two queries of the reporting batch are the better of them (`.2`).
#[test]
fn an_earlier_batchs_own_record_hides_no_query_of_the_batch_from_one_batchs_formats() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let first = read(b">gb|AAQ00009| nine\nMKVLA\n");
    let subject = db_record(&[("gb|AAQ00009|", "nine", None)]);
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    let hsps = ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    let both = blastp_writers(vec![FoundWriter::Xml, FoundWriter::Table(None)]);
    let split = FoundWriters {
        split: true,
        ..both.clone()
    };
    let one: &[u8] = b">gb|AAQ00009.1| weak one\nMKVLG\n";
    let two: &[u8] = b">gb|AAQ00009.1| weak one\nMKVLG\n>gb|AAQ00009.2| weak two\nMKVLW\n";
    for (second, weak) in [(one, "gb|AAQ00009.1|"), (two, "gb|AAQ00009.2|")] {
        let second = read(second);
        let records: Vec<&crate::record::FastaRecord> = first.iter().chain(&second).collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
        scopes.add_batch(&first, &[false], 0).unwrap();
        scopes
            .add_batch(&second, &vec![false; second.len()], 1)
            .unwrap();
        let held = |query: usize| records.get(query).map(|record| QueryRecordRef::of(record));
        let letters = |_: u32| Some(b"MKVLA".to_vec());
        let checked = |writers: &FoundWriters<'_>| {
            let mut seen = FoundShown::default();
            let run = SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &held,
                skipped: None,
                protein: true,
                writers: Some(writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: Some(OtherBatches {
                    record: &held,
                    letters: &letters,
                    load_throws: &|_, _| false,
                    domain: &no_domain,
                    reloads: &|_, _| true,
                }),
            };
            let checked = check(
                &mut seen,
                &subject,
                Named::Database(&oid),
                (1, 0),
                &hsps,
                &BatchQueries::Shown(&scopes),
                &run,
                "BLASTP",
            );
            (checked, seen)
        };
        let shown = |notes: &ScopeNotes| {
            let found = notes.of(1, 0)?;
            Some(String::from_utf8_lossy(&found.tabular_ids()[0]).into_owned())
        };
        let refusal = checked(&both).0.unwrap_err();
        assert!(is_run_scope(&refusal), "{refusal}");
        for (writers, found) in [
            (both.view(|format| format == 0), "gb|AAQ00009|"),
            (both.view(|format| format == 1), weak),
            (both.alone_view(1), weak),
        ] {
            let (checked, seen) = checked(&writers);
            assert!(checked.is_ok(), "{found}: {checked:?}");
            assert_eq!(shown(&seen.notes).as_deref(), Some(found));
        }
        let (checked, seen) = checked(&split);
        assert!(checked.is_ok(), "{checked:?}");
        let run_notes = seen.run_notes.as_deref().and_then(shown);
        assert_eq!(run_notes.as_deref(), Some("gb|AAQ00009|"));
        assert_eq!(shown(&seen.notes).as_deref(), Some(weak));
    }
}

// What the prefetch of a batch's domain results loaded holds for a `-db` row's Seq-align id
// (`DomainLoads::held`) where the id gives no handle key (a Textseq-id with neither accession nor
// name, a new handle on every lookup) or where the loads give the id two sequences: asked for two
// `-db` sequences, or asked for one and another id of another loaded one. LOSAT cannot tell what
// the scope finds by such an id after that prefetch loaded anything, so the row is refused; blastp's
// tabular test `a_db_reports_light_row_takes_what_the_domain_prefetch_loaded` holds the others.
#[test]
fn the_domain_prefetch_holds_no_one_sequence_for_a_keyless_or_doubly_loaded_id() {
    use crate::report::db_subject::ReportRead;
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let (gi777, gi778) = (id("gi|777"), id("gi|778"));
    let keyless = ParsedSeqId::Genbank(TextseqId {
        name: None,
        accession: None,
        release: Some(b"x".to_vec()),
        version: Some(1),
    });
    assert!(crate::report::db_subject::handle_key(&keyless).is_none());
    let (ran, off) = (Some(ReportRead::from(false)), Some(ReportRead::from(true)));
    let lone: &[ParsedSeqId] = std::slice::from_ref(&gi777);
    let both: &[ParsedSeqId] = &[gi778.clone(), gi777.clone()];
    let nothing: [(&ParsedSeqId, u32, &[ParsedSeqId]); 0] = [];
    let untold = |held: HeldBioseq| matches!(held, HeldBioseq::Untold(_));
    // No handle key: refused where the prefetch ran and loaded something, else nothing held.
    assert!(untold(
        DomainLoads::of(ran, [(&gi777, 0_u32, lone)]).held(&keyless, 0)
    ));
    assert_eq!(
        DomainLoads::of(ran, nothing).held(&keyless, 0),
        HeldBioseq::Nothing
    );
    assert_eq!(
        DomainLoads::of(off, [(&gi777, 0_u32, lone)]).held(&keyless, 0),
        HeldBioseq::Nothing
    );
    // `gi|777` asked for sequence 0 alone: held.
    assert_eq!(
        DomainLoads::of(ran, [(&gi777, 0_u32, lone)]).held(&gi777, 0),
        HeldBioseq::Loaded
    );
    // Also asked for sequence 3, or an id of sequence 3 (asked by `gi|778`): refused.
    for loaded in [
        [(&gi777, 0_u32, lone), (&gi777, 3_u32, lone)],
        [(&gi777, 0_u32, lone), (&gi778, 3_u32, both)],
    ] {
        assert!(untold(DomainLoads::of(ran, loaded).held(&gi777, 0)));
    }
}

// A query that repeats the Seq-id of an earlier record of its batch (`query_batch::RepeatQuery`):
// NCBI's scope finds the earlier record for the query's own Seq-id
// (`blast_fasta_input.cpp:462-463`) as for a reported sequence with that id, and `CAlnMix` keys
// both rows by that one Bioseq (`alnseq.cpp:226-258`): the find is the query's own
// (`FoundShown::of_with_own`), also where the earlier record is one that a `-query_loc` range skips.
// A find of another query, and of another version of the query's id, is not.
#[test]
fn a_find_of_the_record_whose_id_the_query_repeats_is_the_querys_own() {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // What the outfmt 1 to 4 report of the searched query `query` finds for the sequence `id`: the
    // found record's length and whether it is the query's own. The first record is skipped where
    // `skip`.
    let found = |fasta: &[u8], skip: bool, id: &str, query: usize| {
        let input = read(fasta);
        let skipped: Vec<bool> = (0..input.len()).map(|at| skip && at == 0).collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        scopes.add_batch(&input, &skipped, 0).unwrap();
        let searched = &input[usize::from(skip)..];
        let read_skipped = |_: usize, read: std::ops::Range<usize>| {
            scope_skipped(
                (0..input.len(), searched.len()),
                read,
                (0, &skipped),
                |at| input.get(at).map(QueryRecordRef::of),
            )
        };
        let skipped = SkippedOf {
            end: input.len(),
            read: &read_skipped,
        };
        let writers = blastp_writers(vec![FoundWriter::Anchored]);
        let mut seen = FoundShown::default();
        check(
            &mut seen,
            &db_record(&[(id, "subject", None)]),
            Named::Database(&|| crate::seqdb::Oid::of_unrestricted(5)),
            (query, 1),
            &ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            },
            &BatchQueries::Shown(&scopes),
            &SeenRun {
                placements: NO_PLACEMENTS,
                can_show: true,
                known: 0..usize::MAX,
                record: &|h| searched.get(h).map(QueryRecordRef::of),
                skipped: Some(skipped),
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                taxdb: false,
                loads_found: false,
                load_texts: false,
                found: NOT_COMPARED,
                other_batches: None,
            },
            "BLASTP",
        )
        .unwrap();
        let found = seen.numbered_from(0).of_with_own(query, 1);
        found.map(|(bioseq, own)| (bioseq.length(), own))
    };
    let repeated = b">gb|AAQ00001.1| one\nMKVLA\n>gb|AAQ00001.1| repeat\nMKV\n\
        >gb|AAQ00002.1| other\nMKVL\n";
    let id = "gb|AAQ00001.1|";
    assert_eq!(found(repeated, false, id, 0), Some((5, true)));
    assert_eq!(found(repeated, false, id, 1), Some((5, true)));
    assert_eq!(found(repeated, false, id, 2), Some((5, false)));
    assert_eq!(
        found(repeated, false, "gb|AAQ00002.1|", 1),
        Some((4, false))
    );
    // The first record skipped by the range: the searched queries are the second and the third.
    assert_eq!(found(repeated, true, id, 0), Some((5, true)));
    assert_eq!(found(repeated, true, id, 1), Some((5, false)));
    // Two versions of an id, the second one repeated: each version is a Bioseq of its own.
    let versions = b">gb|AAQ00001.1| one\nMKVLA\n>gb|AAQ00001.2| two\nMKVL\n\
        >gb|AAQ00001.2| repeat\nMKV\n";
    for (query, own) in [(0, true), (1, false), (2, false)] {
        assert_eq!(found(versions, false, id, query), Some((5, own)), "{query}");
    }
    for (query, own) in [(0, false), (1, true), (2, true)] {
        let id = "gb|AAQ00001.2|";
        assert_eq!(found(versions, false, id, query), Some((4, own)), "{query}");
    }
}

/// What BLASTN's check gives for the database sequence `sequence`, which the first query of each
/// batch of `batches` reports (separated by `|` between spaces, the ids of its queries by spaces;
/// after a `*` where DUST masks the query, after a `^` of the title of the query before, after a `%` of
/// letters that no other has, after a `-` of which every batch but the first holds the record as it was
/// read, without what it repeats, as BLASTN's of outfmt 5; a batch after a `~` reports nothing, `.`), in the scope of the run (`xml`) or of one batch, for a table: by
/// batch, the number of the query whose Bioseq it writes, `=` the sequence itself, `!` LOSAT's refusal,
/// which ends the run. `ranged`: under a `-query_loc` range. Each query has as many letters as its number tells, fewer than the one before
/// (BLASTN's set-up reads a repeat within the earlier record), or with `alike` as every other. After
/// a `=`, `sequence` is a `-subject` record, whose scope is the run's.
fn found_by_batch(
    run: (&str, &str),
    writer: FoundWriter<'static>,
    flags: (bool, bool, bool),
) -> String {
    found_by_reporter(run, writer, flags, false)
}

/// [`found_by_batch`] of the reports of the last query of each batch where `last`.
fn found_by_reporter(
    (sequence, batches): (&str, &str),
    writer: FoundWriter<'static>,
    (ranged, xml, alike): (bool, bool, bool),
    last: bool,
) -> String {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let batches: Vec<Vec<&str>> = (batches.split(" | "))
        .map(|batch| batch.split(' ').collect())
        .collect();
    let fasta: String = (batches.iter().flatten().enumerate())
        .map(|(n, id)| {
            let unit = if id.contains('%') { "TGCA" } else { "ACGT" };
            let letters = unit.repeat(if alike { 1 } else { 9 - n });
            let title = n - usize::from(id.contains('^'));
            let id = id.trim_start_matches(['~', '*', '^', '%', '-']);
            format!(">{id} q{title}\n{letters}\n")
        })
        .collect();
    let as_read = parsed_queries(fasta.as_bytes());
    let mut read = as_read.clone();
    let ids: Vec<&str> = batches.iter().flatten().copied().collect();
    let is_record = sequence.starts_with('=');
    let sequence = sequence.trim_start_matches('=');
    let span = if xml || is_record {
        QueryScopeSpan::Run
    } else {
        QueryScopeSpan::Batch
    };
    let range = crate::blastinput::seq_range::SequenceRange { from: 0, to: 3 };
    let mut scopes = QueryScopes::new(span, "BLASTN")
        .with_query_range(ranged.then_some(range))
        .with_batch_starts(xml);
    let writers = blastn_writers(writer);
    let oid = || crate::seqdb::OidMap::unrestricted().oid(7);
    let sequence = subject(sequence);
    let named = match is_record {
        true => Named::Record(sequence.alignment_id(), OfSeveral::Refused),
        false => Named::Database(&oid),
    };
    let (mut seen, mut start, mut shown) = (FoundShown::default(), 0, String::new());
    for batch in &batches {
        let records = &read[start..start + batch.len()];
        if (scopes.add_batch(records, &vec![false; records.len()], start)).is_err() {
            return shown + "!";
        }
        let views = crate::blastinput::query_batch::repeat_views(Some(&scopes), &read, |n| n, true);
        read = views.unwrap_or(read);
        let masked = (batch.iter()).map(|id| id.trim_start_matches('~').starts_with('*'));
        seen.note_dusted(start, masked, &scopes);
        let end = start + batch.len();
        if batch[0].starts_with('~') {
            (shown, start) = (shown + ".", end);
            continue;
        }
        let record = |h: usize| {
            let as_was_read = ids.get(h).is_some_and(|id| id.contains('-'));
            let held = match start > 0 && as_was_read {
                true => &as_read,
                false => &read,
            };
            held.get(h).filter(|_| h < end).map(QueryRecordRef::of)
        };
        let run = one_batch_run(&record, &writers);
        let reporter = if last { end - 1 } else { start };
        let checked = check(
            &mut seen,
            &sequence,
            named,
            (reporter, 0),
            &ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            },
            &BatchQueries::Shown(&scopes),
            &run,
            "BLASTN",
        );
        if checked.is_err() {
            return shown + "!";
        }
        let bioseq = seen.of(reporter, 0);
        let holds = |made: &Option<Arc<FoundBioseq>>| {
            (made.as_deref().zip(bioseq)).is_some_and(|(made, shown)| std::ptr::eq(made, shown))
        };
        let holder = (0..end).find(|h| seen.made.get(h).is_some_and(holds));
        shown += &holder.map_or("=".to_string(), |holder| holder.to_string());
        start = end;
    }
    shown
}

// Line RG-XT item qloc-ownid, review PN5 (LOST-1): two queries of one accession and version whose
// ids have two handles are two sequences to NCBI, of which LOSAT holds the first's contents alone. A
// sequence with the second's id is written as the first where NCBI bound the id to it before: at its
// first lookup, in a batch before the second's (outfmt 5, whose scope NCBI keeps; NCBI BLAST+ 2.17.0,
// probe `lost1.py` of h/lead148/PN5), or by BLASTN's DUST (probe tbland 46 of `fz/c.plan` of
// h/lead148/PPOX); in a report that shows no name, also where the two have the same letters or the
// report shows none.
#[test]
fn a_query_kept_apart_is_written_where_its_id_is_the_first_ones() {
    let fields = |text: &str| {
        let choice = crate::blastinput::app::parse_formatting_string(text).unwrap();
        let spec = crate::report::tabular::TabularSpec::of_app(
            crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
            &choice,
            crate::report::archive::options::RequestKind::Blastn,
        );
        FoundWriter::Table(Some(Box::leak(Box::new(spec.expect("a field list")))))
    };
    // A table that shows the found query's name, one that shows its length, and one of neither.
    let (names, lengths) = (|| fields("6 sseqid"), || fields("6 saccver slen"));
    let table = || FoundWriter::Table(None);
    let sam = || FoundWriter::Sam {
        target_letters: true,
        subject_reference: false,
    };
    let (own, named) = ("gb|KCW91010.1|", "gb|KCW91010.1|KCNA");
    let other = "gb|KCW91010.1|KCNB";
    let two = |a: &str, b: &str, sep: &str| format!("{a}{sep}{b}");
    for (first, second) in [(named, own), (own, named), (other, named)] {
        let apart = two(first, second, " | ");
        let of = |id, batches: &str, writer, xml, alike| {
            found_by_batch((id, batches), writer, (false, xml, alike))
        };
        let xml = of(second, &apart, FoundWriter::Xml, true, false);
        assert_eq!(xml, "00", "{apart}");
        // Each batch's own scope finds its own query.
        assert_eq!(of(second, &apart, table(), false, false), "01", "{apart}");
        let one = two(first, second, " ");
        for (writer, apart, alike) in [
            // The second has the sequence's id itself, which the table writes.
            (names(), "1", "1"),
            (lengths(), "!", "1"),
            (table(), "1", "1"),
            (sam(), "!", "1"),
            (FoundWriter::Annots, "1", "1"),
            // It lists no sequence without a taxid.
            (FoundWriter::TaxReport, "1", "1"),
            (FoundWriter::Pairwise, "!", "!"),
        ] {
            assert_eq!(of(second, &one, writer, false, false), apart, "{one}");
            assert_eq!(of(second, &one, writer, false, true), alike, "{one}");
        }
        // DUST binds the ids of one accession and version, whatever their names, to the first that it
        // masks.
        let dusted = format!("*{one}");
        assert_eq!(
            of(second, &dusted, lengths(), false, false),
            "0",
            "{dusted}"
        );
        let dusted = two(first, &format!("*{second}"), " ");
        assert_eq!(
            of(second, &dusted, lengths(), false, false),
            "!",
            "{dusted}"
        );
    }
    // Neither query has the sequence's id, so that NCBI takes one of the two names by the memory
    // address, but where DUST bound both to the first (probe `ord4.py` of h/lead149/QLU).
    for sequence in ["gb|KCW91010.1|", "gb|KCW91010|"] {
        for (batches, wanted) in [
            ("*gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA", "0"),
            ("gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA", "!"),
            ("gb|KCW91010.1|KCNB *gb|KCW91010.1|KCNA", "!"),
            // Another handle tree, which DUST does not bind.
            (
                "*gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA emb|KCW91010.1|KCNC ref|KCW91010.1|KCNA",
                "!",
            ),
        ] {
            let found = found_by_batch((sequence, batches), lengths(), (false, false, false));
            assert_eq!(found, wanted, "{sequence}: {batches}");
            // The table of accessions with their versions shows the same whichever it is.
            let found = found_by_batch((sequence, batches), table(), (false, false, false));
            assert_eq!(found, "0", "{sequence}: {batches}");
        }
        let versions = "gb|KCW91010.1|KCNB gb|KCW91010.2|KCNA gb|KCW91010.1|KCNA";
        let found = found_by_batch(("gb|KCW91010|", versions), table(), (false, false, false));
        assert_eq!(found, "1", "the better version");
    }
    // The second query is searched in its own letters where the first starts with them (NCBI BLAST+
    // 2.17.0 blastn -outfmt 6 of a first query and its first letters, as LOSAT's), but its reports show
    // the first's length; NCBI's rows too where the first holds the id that it is searched by.
    let last = |batches, writer, alike| {
        found_by_reporter((own, batches), writer, (false, false, alike), true)
    };
    let batches = "gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA";
    assert_eq!(last(batches, table(), false), "0");
    assert_eq!(last(batches, table(), true), "0");
    let length = || fields("6 saccver qlen");
    assert_eq!(last(batches, length(), false), "!");
    assert_eq!(last(batches, length(), true), "0");
    let named = || fields("6 qseqid saccver");
    assert_eq!(last(batches, named(), true), "!");
    // So a query of the first's title too, which a table names by the first's id.
    let batches = "gb|KCW91010.1|KCNB ^gb|KCW91010.1|KCNA";
    assert_eq!(last(batches, named(), true), "!");
    assert_eq!(last(batches, length(), true), "0");
    let batches = "gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA";
    assert_eq!(last(batches, FoundWriter::TaxReport, true), "!");
    let batches = "gi|7|gb|KCW91010.1|KCNB gi|7|gb|KCW91010.1|KCNA";
    assert_eq!(last(batches, table(), false), "0");
    // Fields of ids that show nothing of two names of one accession and version, but the GI of one
    // where the other has none; and a coverage of the length that LOSAT searches (review RVQLY Y9).
    let pair = "gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA";
    let of_gi = "gi|7|gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA";
    for (list, batches, wanted) in [
        ("6 sallacc", pair, "0"),
        ("6 sallacc", of_gi, "0"),
        ("6 sgi", pair, "0"),
        ("6 saccver sallgi", pair, "0"),
        ("6 sallgi", of_gi, "!"),
        ("6 sallseqid", pair, "!"),
        ("6 qgi saccver", pair, "0"),
        ("6 qgi saccver", of_gi, "!"),
        ("6 saccver qcovhsp", pair, "0"),
        ("6 saccver qcovs", pair, "!"),
    ] {
        assert_eq!(last(batches, fields(list), false), wanted, "{list}");
    }
    // A query of letters that the first does not have, which LOSAT searches in the first's: a table that
    // shows neither's letters is written as before, but not under a range (review RVQLY Y8).
    let batches = "gb|KCW91010.1|KCNB %gb|KCW91010.1|KCNA";
    for (list, wanted) in [
        ("6 saccver", "0"),
        ("6 slen", "0"),
        ("6 qseq", "!"),
        ("6 sseq", "!"),
    ] {
        assert_eq!(last(batches, fields(list), true), wanted, "{list}");
    }
    let ranged = found_by_reporter((own, batches), table(), (true, false, true), true);
    assert_eq!(ranged, "!");
}

// Line RG-XT item qloc-ownid: NCBI's scope finds a reported sequence for the id of a query that it
// dropped before its report also by a weak match (NCBI BLAST+ 2.17.0 psiblast and deltablast
// `-outfmt 14`: probe tdeltd 92 of `fz/c.plan` of h/lead148/PPOX), as LOSAT finds it by the handle.
#[test]
fn a_dropped_query_takes_a_sequence_by_more_than_its_handle() {
    for (sequence, query, takes) in [
        ("pir||KCPIR7", "pir|KCPIR7|", true),
        ("gb|KCW91010.1|KCNA", "ref|KCW91010.1|", true),
        ("gb|KCW91010.1|", "gb|KCW91010.1|", false),
        ("gi|7|gb|KCW91010.1|", "gb|KCW91010.1|", false),
        ("gb|KCW91010.1|", "gb|KCW91010.2|", false),
        ("lcl|a", "lcl|b", false),
    ] {
        let sequence = subject(sequence);
        let taken = takes_dropped_query(sequence.bioseq_ids().iter(), &id(query));
        assert_eq!(taken, takes, "{query}");
    }
}

// Line RG-XT item qloc-ownid: a `-subject` record found as a query is refused, as before the item,
// where another query repeats that one's ids in another handle (NCBI BLAST+ 2.17.0 shows the two
// apart; probe `z0.plan` deltablast 87 of h/lead149/QLU).
#[test]
fn a_record_found_as_a_query_that_another_repeats_is_refused() {
    let record = "=gi|91011|gb|KCW91004.1|";
    for (batches, wanted) in [
        ("gi|91011|gb|KCW91004.1| lcl|o", "0"),
        ("gi|91011|gb|KCW91004.1| lcl|o gb|KCW91004.1|KCNA", "!"),
        ("gi|91011|gb|KCW91004.1| | gb|KCW91004.1|KCNA", "0!"),
        ("gi|91011|gb|KCW91004.1| lcl|o gb|KCW91004.2|KCNA", "0"),
        // A repeat in the same handle is one sequence to NCBI, which shows the first for both (NCBI
        // BLAST+ 2.17.0 blastn -outfmt "6 qseqid sseqid slen stitle", BATCH_SIZE=1: two lines
        // `gi|91011|gb|KCW91004.1| gi|91011|gb|KCW91004.1| 450 N/A`). LOSAT holds the record's id in
        // both queries then, and refuses a record that several queries find, as before the item.
        ("gi|91011|gb|KCW91004.1| | gb|KCW91004.1|", "0!"),
        // Two other queries' ids.
        (
            "gi|91011|gb|KCW91004.1| gb|KCW91010.1| gb|KCW91010.1|KCNA",
            "0",
        ),
    ] {
        let run = (record, batches);
        let shown = found_by_batch(run, FoundWriter::Table(None), (false, false, false));
        assert_eq!(shown, wanted, "{batches}");
    }
}

// Line RG-XT item qloc-ownid: the finds of a `-query_loc` search, each refused before the item, stay
// refused in a run whose ids NCBI shows another way (`ShownIds`), wherever the two come, and where
// the handles of the ids do not tell that NCBI takes the query that the keys find.
#[test]
fn a_ranged_find_is_written_where_the_run_shows_its_ids_as_ncbi() {
    for (sequence, batches, xml, wanted) in [
        ("gb|KCW91010.1|", "gb|KCW91010.1|", false, "0"),
        (
            "gb|KCW91010.1|",
            "lcl|r | gb|KCW91010.1| | lcl|s",
            false,
            "=1=",
        ),
        ("gb|KCW91010|", "gb|KCW91010.1|", false, "0"),
        ("gb|KCW91010|", "gb|KCW91010.1| gb|KCW91010.2|", false, "1"),
        // Two handles of one accession, whether the find is one of them or not.
        (
            "gb|KCW91010.1|",
            "gb|KCW91010.1| gb|KCW91010.1|KCNA",
            false,
            "!",
        ),
        (
            "lcl|r",
            "lcl|r gb|KCW91010.1| gb|KCW91010.1|KCNA",
            false,
            "!",
        ),
        (
            "lcl|r",
            "lcl|r | gb|KCW91010.1| gb|KCW91010.1|KCNA",
            false,
            "0!",
        ),
        (
            "lcl|r",
            "lcl|r | gb|KCW91010.1| | gb|KCW91010.1|KCNA",
            false,
            "0==",
        ),
        (
            "lcl|r",
            "lcl|r | gb|KCW91010.1| | gb|KCW91010.1|KCNA",
            true,
            "00!",
        ),
        // The type of the accession's first id read, here the sequence's.
        ("gb|KCW91010.1|", "emb|KCW91010.1|", false, "!"),
        (
            "gb|KCW91010.1|",
            "lcl|r | emb|KCW91011.1| | gb|KCW91010.1|",
            false,
            "==!",
        ),
        // The key alone: NCBI takes the version.
        ("gb|KCW91010|", "gb|KCW91010|KCNA", false, "0"),
        (
            "gb|KCW91010|",
            "gb|KCW91010|KCNA gb|KCW91010.1|",
            false,
            "!",
        ),
        // DUST binds the id to the masked query, whatever better version there is.
        ("gb|KCW91010|", "*gb|KCW91010.1| gb|KCW91010.2|", false, "!"),
        ("gb|KCW91010|", "gb|KCW91010.1| *gb|KCW91010.2|", false, "1"),
        // One of a batch before too in outfmt 5, whose scope NCBI keeps (review RVQLY Y1).
        (
            "gb|KCW91010|",
            "~*gb|KCW91010.1| | gb|KCW91010.2|",
            true,
            ".!",
        ),
        (
            "gb|KCW91010|",
            "~*gb|KCW91010.1| | gb|KCW91010.2|",
            false,
            ".1",
        ),
        (
            "gb|KCW91010|",
            "~gb|KCW91010.1| | *gb|KCW91010.2|",
            true,
            ".1",
        ),
        (
            "gb|KCW91010|",
            "~*gb|KCW91010.1| | ~lcl|r | *gb|KCW91010.2|",
            true,
            "..!",
        ),
    ] {
        let run = (sequence, batches);
        let writer = match xml {
            true => FoundWriter::Xml,
            false => FoundWriter::Table(None),
        };
        let shown = found_by_batch(run, writer, (true, xml, false));
        assert_eq!(shown, wanted, "{run:?}");
    }
    // Without a range, the later of two forms of one id is written as the first where DUST bound its
    // id to it, in outfmt 5 in a batch before too, but not after a lookup that found neither.
    let own = "gb|KCW91010.1|";
    let xml =
        |batches: &str| found_by_batch((own, batches), FoundWriter::Xml, (false, true, false));
    // The later one is written as itself where only its ids are other ones, not where NCBI bound the
    // id to the first (`cell.py` of h/lead151/QLZ).
    let titled = "gb|KCW91010.1|KCNA ^gb|KCW91010.1|";
    for (batches, xml, wanted) in [
        (titled.to_string(), false, "1"),
        (format!("*{titled}"), false, "0"),
        (format!("~*{titled} | lcl|r"), true, ".0"),
        (format!("~{titled} | lcl|r"), true, ".1"),
        (
            "gb|KCW91010.1|KCNA | ^gb|KCW91010.1|".to_string(),
            true,
            "00",
        ),
        (
            // LOSAT asks no lookup of a batch before that found no query: as before the item. NCBI
            // writes the sequence itself in the second batch too (`==`); every program refuses such a
            // run before this check.
            "lcl|r | gb|KCW91010.1|KCNA ^gb|KCW91010.1|".to_string(),
            true,
            "=2",
        ),
    ] {
        let writer = || match xml {
            true => FoundWriter::Xml,
            false => FoundWriter::Table(None),
        };
        let found = found_by_batch((own, &batches), writer(), (false, xml, true));
        assert_eq!(found, wanted, "{batches}");
    }
    let pair = "gb|KCW91010.1|KCNB gb|KCW91010.1|KCNA";
    assert_eq!(xml(&format!("~*gb|KCW91010.1|NMX | {pair}")), ".0");
    assert_eq!(xml(&format!("~gb|KCW91010.1|NMX | {pair}")), ".!");
    assert_eq!(
        xml("lcl|r | *-gb|KCW91010.1|KCNB -gb|KCW91010.1|KCNA"),
        "=!"
    );
    // BLASTN holds the queries as they were read there, not that one repeats another, whose title and
    // hits its report may show: refused, as before the item (NCBI BLAST+ 2.17.0 beside n1.txt of
    // h/lead152/QM2).
    for (kept, wanted) in [("", "..0"), ("-", "..!")] {
        let batches = format!("~*gb|KCW91010.1|KCNA | ~{kept}gb|KCW91010.1|KCNB | lcl|r");
        assert_eq!(xml(&batches), wanted, "{batches}");
        let alike = format!("~gb|KCW91010.1|KCNA | ~{kept}^gb|KCW91010.1|KCNB | lcl|r");
        let found = found_by_batch((own, &alike), FoundWriter::Xml, (false, true, true));
        // The names are shown, and NCBI takes one of the two by a memory address.
        assert_eq!(found, "..!", "{alike}");
    }
    // Without a range such a run is written as before.
    let run = ("lcl|r", "lcl|r gb|KCW91010.1| gb|KCW91010.1|KCNA");
    let shown = found_by_batch(run, FoundWriter::Table(None), (false, false, false));
    assert_eq!(shown, "0");
}

/// What the checks of the reports `writers`, one after another in one call, give for the sequences
/// `sequences`, which the last query of the batches `batches` (ids, after a `*` where DUST masks the
/// query) reports in a `-query_loc` search beside outfmt 5: by report, up to its first refusal, `=`
/// what is written, `!` LOSAT's refusal.
fn checked_one_after_another(
    sequences: &[ParsedSubject],
    batches: &[&[&str]],
    writers: Vec<FoundWriter<'static>>,
) -> Vec<String> {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopeSpan, QueryScopes};
    let fasta: String = (batches.iter().copied().flatten())
        .map(|id| format!(">{} q\nACGTACGT\n", id.trim_start_matches('*')))
        .collect();
    let read = parsed_queries(fasta.as_bytes());
    let range = crate::blastinput::seq_range::SequenceRange { from: 0, to: 3 };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN")
        .with_query_range(Some(range))
        .with_batch_starts(true);
    let (mut seen, mut start) = (FoundShown::default(), 0);
    for &batch in batches {
        let records = &read[start..start + batch.len()];
        let skipped = vec![false; records.len()];
        scopes.add_batch(records, &skipped, start).unwrap();
        let masked = batch.iter().map(|id| id.starts_with('*'));
        seen.note_dusted(start, masked, &scopes);
        start += batch.len();
    }
    let record = |h: usize| read.get(h).map(QueryRecordRef::of);
    let oid = || crate::seqdb::OidMap::unrestricted().oid(7);
    let checked = |writer| {
        let writers = blastn_writers(writer);
        let run = one_batch_run(&record, &writers);
        let mut shown = String::new();
        for (ordinal, sequence) in (0..).zip(sequences) {
            let hsps = ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            };
            let queries = BatchQueries::Shown(&scopes);
            let (pair, named) = ((start - 1, ordinal), Named::Database(&oid));
            let checked = check(
                &mut seen, sequence, named, pair, &hsps, &queries, &run, "BLASTN",
            );
            if checked.is_err() {
                return shown + "!";
            }
            shown.push('=');
        }
        shown
    };
    writers.into_iter().map(checked).collect()
}

// Line RG-XT item qloc-ownid: what one format's check of a call notes does not answer for another
// format, whose scope DUST's binds of a batch before are in (review RVQLY Y1), nor for one that comes
// after a refusal.
#[test]
fn a_calls_later_format_asks_what_an_earlier_one_was_told() {
    let (table, xml) = (|| FoundWriter::Table(None), || FoundWriter::Xml);
    let unversioned = [subject("gb|KCW91010|")];
    let batches: [&[&str]; 2] = [&["*gb|KCW91010.1|"], &["gb|KCW91010.2|"]];
    let shown = |writers| checked_one_after_another(&unversioned, &batches, writers);
    assert_eq!(shown(vec![table(), xml()]), ["=", "!"]);
    assert_eq!(shown(vec![xml(), table()]), ["!", "="]);
    // A sequence of two deflines whose ids NCBI shows in the type that it read first.
    let two = [
        subject("gb|KCW91010.1|"),
        db_record(&[
            ("gb|KCW91011.1|", "one", None),
            ("emb|KCW91012.1|", "two", None),
        ]),
    ];
    // Refused after it too, at the first sequence found.
    let shown = checked_one_after_another(&two, &[&["gb|KCW91010.1|"]], vec![table(), table()]);
    assert_eq!(shown, ["=!", "!"]);
}

// Line RG-XT item qloc-ownid: of two queries of one accession and version that differ in their names
// alone, NCBI takes one or the other. SAM shows neither name, so LOSAT writes it; a description line of
// the same call shows the name's title, and stays refused also after SAM's lookup.
#[test]
fn a_lookup_among_queries_alike_to_one_format_is_asked_again_for_another() {
    use crate::blastinput::query_batch::BatchQueries;
    let fasta = b">gb|KCW91004.1|KCNA one\nACGTACGT\n>gb|KCW91004.1|KCNB two\nACGTACGT\n";
    let read = parsed_queries(fasta);
    let mut scopes = noting_scopes("BLASTN");
    scopes.add_batch(&read, &[false; 2], 0).unwrap();
    let views = crate::blastinput::query_batch::repeat_views(Some(&scopes), &read, |n| n, true);
    let read = views.unwrap_or(read);
    let record = |h: usize| read.get(h).map(QueryRecordRef::of);
    let sequence = subject("gi|91011|gb|KCW91004.1|");
    let named = id("gb|KCW91004.1|");
    let sam = || FoundWriter::Sam {
        target_letters: false,
        subject_reference: false,
    };
    for writers in [
        vec![sam(), FoundWriter::Pairwise],
        vec![FoundWriter::Pairwise, sam()],
    ] {
        let mut seen = FoundShown::default();
        for writer in writers {
            let shows_title = matches!(writer, FoundWriter::Pairwise);
            let writers = blastn_writers(writer);
            let run = one_batch_run(&record, &writers);
            let looked = Looked {
                lines: Described::Yes,
                rows: Described::Yes,
            };
            let keys = sequence.reported_keys();
            seen.first_reports.note_described(keys, 0, looked);
            let hsps = ReportedHsps {
                num_ident: 1,
                ranges: &Vec::new,
                minus: false,
            };
            let queries = BatchQueries::Shown(&scopes);
            let named = Named::Record(&named, OfSeveral::Refused);
            let checked = check(
                &mut seen,
                &sequence,
                named,
                (0, 0),
                &hsps,
                &queries,
                &run,
                "BLASTN",
            );
            assert_eq!(checked.is_err(), shows_title);
        }
    }
}
