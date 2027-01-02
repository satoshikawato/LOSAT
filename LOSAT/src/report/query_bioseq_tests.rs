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
    // A result with no such notes keeps none for its reports (`CallPrefetch::subject_seen`).
    assert!(FoundShown::default().kept_from(3).is_none());
    let disp = subject("gi|779|lcl|qd1");
    assert!(disp.display_other_id().is_some());
    seen.note_described(
        (0, 4),
        (&disp, disp.reported_keys()),
        span.clone(),
        (records(&queries), &no_skipped),
        true,
    )
    .unwrap();
    assert!(seen.describes_any());
    assert_eq!(
        seen.described_query(0, 4).map(FoundBioseq::length),
        Some(120)
    );
    // A description alone finds no query (`FoundFrom::any`).
    assert!(!seen.numbered_from(0).any());
    assert!(seen.described_query(1, 4).is_none());
    assert!(seen.of(0, 4).is_none());
    // Several searched queries hold the display id: none is noted.
    let several = subject("gi|780|lcl|qd2");
    assert_eq!(
        seen.note_described(
            (0, 5),
            (&several, several.reported_keys()),
            span.clone(),
            (records(&queries), &no_skipped),
            true,
        ),
        Err(NotNoted::NoHolder)
    );
    assert!(seen.described_query(0, 5).is_none());
    // The display id is the Seq-align id: no second lookup.
    let own = subject("lcl|qd1");
    assert!(own.display_other_id().is_none());
    assert!(seen
        .note_described(
            (0, 6),
            (&own, own.reported_keys()),
            span.clone(),
            (records(&queries), &no_skipped),
            true,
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
            (&disp, disp.reported_keys()),
            span,
            (records(&queries), &no_skipped),
            true,
        )
        .is_err());
    assert!(seen.described_query(0, 7).is_none());
    assert_eq!(seen.of(0, 7).map(FoundBioseq::length), Some(179));
    // Notes with something to show are kept whole.
    let kept = seen.kept_from(2).unwrap();
    assert_eq!(kept.1, 2);
    assert_eq!(kept.0.of(0, 7).map(FoundBioseq::length), Some(179));
}

/// Line RG item X7-3 b-6b (probe `b6b/pr`): a display id that names a record of the span's scope
/// that a `-query_loc` range skips (`SeenRun::skipped`) is noted with that record's Bioseq, made
/// once; without the span's skipped records (`no_skipped`, or those of another span) no query
/// holds it, and the description tables keep their refusal.
#[test]
fn a_skipped_record_found_by_the_display_id_is_noted_for_the_description() {
    let queries = [(believed("lcl|kcd9"), &b"q searched"[..], 360)];
    let skipped_records = [
        (believed("lcl|kcd7"), &b"other skipped"[..], 20),
        (believed("lcl|kcd8"), &b"SKIPPED short rec"[..], 30),
    ];
    let skipped = |first: usize| {
        if first != 0 {
            return SpanSkipped::default();
        }
        let records = skipped_records
            .iter()
            .enumerate()
            .map(|(n, (believed, title, length))| SkippedRecord {
                number: n + 1,
                after: 1,
                record: QueryRecordRef {
                    believed: Some(believed),
                    local_id: "",
                    title,
                    length: *length,
                    letters: &[],
                    source: None,
                },
            })
            .collect();
        SpanSkipped { records, covers: 1 }
    };
    let span = (0..usize::MAX, 0..usize::MAX);
    let disp = subject("gi|91008|lcl|kcd8");
    let mut seen = FoundShown::default();
    seen.note_described(
        (0, 4),
        (&disp, disp.reported_keys()),
        span.clone(),
        (records(&queries), &skipped),
        false,
    )
    .unwrap();
    let found = seen.described_query(0, 4).unwrap();
    assert_eq!(found.length(), 30);
    assert!(seen.of(0, 4).is_none());
    // Another sequence of the same skipped record: the same Bioseq.
    let again = subject("gi|91009|lcl|kcd8");
    seen.note_described(
        (0, 5),
        (&again, again.reported_keys()),
        span.clone(),
        (records(&queries), &skipped),
        false,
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
        (&searched, searched.reported_keys()),
        span.clone(),
        (records(&queries), &skipped),
        false,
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
            (&disp, disp.reported_keys()),
            span.clone(),
            (records(&queries), &no_skipped),
            false,
        ),
        Err(NotNoted::NoHolder)
    );
    assert_eq!(
        unheld.note_described(
            (1, 4),
            (&disp, disp.reported_keys()),
            (1..usize::MAX, 0..usize::MAX),
            (records(&queries), &skipped),
            false,
        ),
        Err(NotNoted::NoHolder)
    );
    assert!(!unheld.describes_any());
}

/// Item b5-2 of line RG-KB: a display id that a skipped record and a searched query of the span
/// both hold (a query file that repeats the id, searched with `-query_loc`) names the record that
/// comes first in the input, as NCBI's reader adds every record to its scope in the input's order
/// (`SkippedRecord::after`): the skipped record where it comes first, else the searched query; no
/// searched query past the batch whose skipped records the span's holders hold
/// (`SpanSkipped::covers`, line RG-KB item b-6b-L2), where the refusal stays.
#[test]
fn a_repeated_display_id_names_the_first_record_of_the_input_skipped_or_searched() {
    let queries = [(believed("lcl|kcd8"), &b"q disp searched"[..], 160)];
    let skipped_believed = believed("lcl|kcd8");
    let skipped_believed = &skipped_believed;
    let skipped_after = |after: usize, covers: usize| {
        move |first: usize| {
            if first != 0 {
                return SpanSkipped::default();
            }
            let records = vec![SkippedRecord {
                number: after,
                after,
                record: QueryRecordRef {
                    believed: Some(skipped_believed),
                    local_id: "",
                    title: b"SKIPPED short rec",
                    length: 5,
                    letters: &[],
                    source: None,
                },
            }];
            SpanSkipped { records, covers }
        }
    };
    let disp = subject("gi|91008|lcl|kcd8");
    let described = |after: usize, covers: usize| {
        let mut seen = FoundShown::default();
        seen.note_described(
            (0, 4),
            (&disp, disp.reported_keys()),
            (0..usize::MAX, 0..usize::MAX),
            (records(&queries), &skipped_after(after, covers)),
            false,
        )
        .map(|()| seen.described_query(0, 4).map(FoundBioseq::length))
    };
    // The skipped record comes first (before the searched query): its Bioseq.
    assert_eq!(described(0, 1), Ok(Some(5)));
    assert_eq!(described(0, 0), Ok(Some(5)));
    // The searched query comes first: its Bioseq, where the skipped records of its batch are given.
    assert_eq!(described(1, 1), Ok(Some(160)));
    assert_eq!(described(1, 0), Err(NotNoted::NoHolder));
}

/// A `-subject` record's description line names the record that NCBI's
/// scope finds by the record's display id among the searched queries and those that `-query_loc`
/// skips: a skipped record with the id itself before a searched query with a version of it, the
/// first of the input where both hold the id itself, and none where several searched queries hold
/// it. Where a later batch of the run finds another record than an earlier one did, it names the
/// earlier one's if NCBI surely wrote that line (`FoundShown::line_written`), else none: NCBI
/// keeps what its first lookup found, and looks the id up only for the lines that it writes.
#[test]
fn a_subject_record_named_by_a_skipped_record_is_refused_where_the_batches_find_others() {
    let versioned = || (believed("gb|KCW91004.1|"), &b"searched_1"[..], 300);
    let bare = || (believed("gb|KCW91004|"), &b"searched_u"[..], 280);
    let other = || (believed("lcl|cq"), &b"searched_c"[..], 260);
    let skipped_believed = believed("gb|KCW91004|");
    let record = subject("gi|990001|gb|KCW91004|");
    // What the line of the searched query `query` names once the reader has read `covers` searched
    // queries; the skipped record comes after `after` of them.
    let line = |seen: &mut FoundShown,
                queries: &[(BelievedIds, &'static [u8], usize)],
                (query, after, covers): (usize, usize, usize)| {
        let skipped = |_: usize| {
            let skipped_record = SkippedRecord {
                number: after,
                after,
                record: QueryRecordRef {
                    believed: Some(&skipped_believed),
                    local_id: "",
                    title: b"skipped_u",
                    length: 33,
                    letters: &[],
                    source: None,
                },
            };
            SpanSkipped {
                records: (after <= covers)
                    .then_some(skipped_record)
                    .into_iter()
                    .collect(),
                covers,
            }
        };
        seen.note_described(
            (query, 4),
            (&record, record.reported_keys()),
            (0..usize::MAX, 0..usize::MAX),
            (records(&queries[..covers]), &skipped),
            false,
        )
        .map(|()| seen.described_query(query, 4).map(FoundBioseq::length))
    };
    let first = |queries: &[(BelievedIds, &'static [u8], usize)], after| {
        line(
            &mut FoundShown::default(),
            queries,
            (0, after, queries.len()),
        )
    };
    // The id itself before a version of it, wherever the skipped record comes.
    assert_eq!(first(&[versioned()], 0), Ok(Some(33)));
    assert_eq!(first(&[versioned()], 1), Ok(Some(33)));
    // Both hold the id itself: the first of the input.
    assert_eq!(first(&[bare()], 0), Ok(Some(33)));
    assert_eq!(first(&[bare()], 1), Ok(Some(280)));
    // Several searched queries hold it: refused, as without a skipped record.
    assert_eq!(first(&[bare(), bare()], 0), Err(NotNoted::NoHolder));
    // Two batches, the skipped record in the second: the first batch's line does not see it, and
    // the second batch's finds another record than that line.
    let batches = [versioned(), other(), other()];
    let mut run = FoundShown::default();
    assert_eq!(line(&mut run, &batches, (0, 2, 1)), Ok(Some(300)));
    assert_eq!(line(&mut run, &batches, (2, 2, 3)), Err(NotNoted::NoHolder));
    // Where NCBI surely wrote the first batch's line, its scope keeps that find for the second
    // batch's; a line written for the same find later settles it too.
    let mut run = FoundShown::default();
    run.line_written(Some(true));
    assert_eq!(line(&mut run, &batches, (0, 2, 1)), Ok(Some(300)));
    run.line_written(None);
    assert_eq!(line(&mut run, &batches, (2, 2, 3)), Ok(Some(300)));
    let mut run = FoundShown::default();
    assert_eq!(line(&mut run, &batches, (0, 2, 1)), Ok(Some(300)));
    run.line_written(Some(true));
    assert_eq!(line(&mut run, &batches, (1, 3, 2)), Ok(Some(300)));
    run.line_written(None);
    assert_eq!(line(&mut run, &batches, (2, 2, 3)), Ok(Some(300)));
    // The later batches find the record of the first.
    let mut run = FoundShown::default();
    assert_eq!(line(&mut run, &batches, (0, 3, 1)), Ok(Some(300)));
    assert_eq!(line(&mut run, &batches, (1, 3, 2)), Ok(Some(300)));
    // The second batch searches another version of the id: several searched queries hold it there,
    // and what the first batch found does not stand for them.
    let versions = [
        versioned(),
        (believed("gb|KCW91004.2|"), &b"searched_2"[..], 290),
    ];
    let mut run = FoundShown::default();
    assert_eq!(line(&mut run, &versions, (0, 9, 1)), Ok(Some(300)));
    assert_eq!(
        line(&mut run, &versions, (1, 9, 2)),
        Err(NotNoted::NoHolder)
    );
    // No line of the first batch looked the id up: the second batch's finds the skipped record.
    let mut run = FoundShown::default();
    assert_eq!(line(&mut run, &batches, (2, 2, 3)), Ok(Some(33)));
}

/// Review rv_b57 LOW-1 of line RG-KB item b5-2: a display id that one searched query of the span
/// holds names it only where it comes before the end of the batch whose skipped records the span's
/// holders hold (`SpanSkipped::covers`), as for the first added of several
/// (`SpanHolders::found_holder`): past it, a skipped record of a later batch that the holders do
/// not hold may hold the id and come first in NCBI's scope, and the refusal stays.
#[test]
fn a_display_id_of_one_searched_query_past_the_skipped_records_held_is_no_holder() {
    let queries = [(believed("lcl|kcd8"), &b"q disp searched"[..], 160)];
    let skipped_believed = believed("lcl|kcd7");
    let skipped_believed = &skipped_believed;
    let skipped = |covers: usize| {
        move |first: usize| {
            if first != 0 {
                return SpanSkipped::default();
            }
            let records = vec![SkippedRecord {
                number: 0,
                after: 0,
                record: QueryRecordRef {
                    believed: Some(skipped_believed),
                    local_id: "",
                    title: b"SKIPPED other id",
                    length: 5,
                    letters: &[],
                    source: None,
                },
            }];
            SpanSkipped { records, covers }
        }
    };
    let disp = subject("gi|91008|lcl|kcd8");
    let described = |covers: usize| {
        let mut seen = FoundShown::default();
        seen.note_described(
            (0, 4),
            (&disp, disp.reported_keys()),
            (0..usize::MAX, 0..usize::MAX),
            (records(&queries), &skipped(covers)),
            false,
        )
        .map(|()| seen.described_query(0, 4).map(FoundBioseq::length))
    };
    assert_eq!(described(1), Ok(Some(160)));
    assert_eq!(described(0), Err(NotNoted::NoHolder));
    // A run that skips no record (`no_skipped`): no bound.
    let mut seen = FoundShown::default();
    seen.note_described(
        (0, 4),
        (&disp, disp.reported_keys()),
        (0..usize::MAX, 0..usize::MAX),
        (records(&queries), &no_skipped),
        false,
    )
    .unwrap();
    assert_eq!(
        seen.described_query(0, 4).map(FoundBioseq::length),
        Some(160)
    );
}

/// Review rv2_b59 LOW-A of line RG-KB item b5-2: a run whose `-query_loc` range skips none of its
/// input records has no skipped record in any span's scope (`span_skipped`, `no_skipped`), so a
/// display id that a later batch's searched query holds names it in outfmt 5's scope of the run,
/// as NCBI's scope finds it; where the range skips a record of the run, the bound of the batch whose
/// skipped records the holders hold stays (`SpanSkipped::covers`), as do the records it gives.
#[test]
fn a_run_that_skips_no_record_bounds_no_searched_query_of_a_span() {
    let queries = [
        (believed("lcl|kcd7"), &b"q batch one"[..], 120),
        (believed("lcl|kcd8"), &b"q batch two"[..], 160),
    ];
    fn title<'a>(record: &'a (BelievedIds, &'static [u8], usize)) -> QueryRecordRef<'a> {
        QueryRecordRef {
            believed: Some(&record.0),
            local_id: "",
            title: record.1,
            length: record.2,
            letters: &[],
            source: None,
        }
    }
    // The batch of the span's first searched query: the first input record, searched.
    let skipped = |run_skipped: &'static [bool]| {
        let queries = &queries;
        move |first: usize| {
            let batch = (first == 0).then(|| {
                run_skipped[..1]
                    .iter()
                    .zip(queries)
                    .enumerate()
                    .map(|(number, (&skip, record))| (number, skip, record))
            });
            span_skipped(Some(run_skipped), batch, 1, title)
        }
    };
    let none: &'static [bool] = &[false, false];
    assert_eq!(skipped(none)(0).covers, usize::MAX);
    assert_eq!(skipped(none)(1).covers, usize::MAX);
    assert!(skipped(none)(0).records.is_empty());
    // A record skipped in the second batch: the first batch's bound, none of its records skipped.
    let later: &'static [bool] = &[false, true];
    assert_eq!(skipped(later)(0).covers, 1);
    assert!(skipped(later)(0).records.is_empty());
    assert_eq!(skipped(later)(1).covers, 0);
    // A record skipped in the first batch: given with the searched queries read before it.
    let first_skipped = skipped(&[true, false])(0);
    assert_eq!(first_skipped.covers, 1);
    assert_eq!(
        first_skipped
            .records
            .iter()
            .map(|skipped| (skipped.number, skipped.after, skipped.record.length))
            .collect::<Vec<_>>(),
        [(0, 0, 120)]
    );
    // A caller that does not hold every record's flag: the bound stays.
    let unknown = span_skipped(
        None,
        None::<std::iter::Empty<(usize, bool, usize)>>,
        0,
        |_| title(&queries[0]),
    );
    assert_eq!(unknown.covers, 0);
    // The second batch's searched query holds the display id, in outfmt 5's scope of the run.
    let disp = subject("gi|91008|lcl|kcd8");
    let described = |run_skipped: &'static [bool]| {
        let mut seen = FoundShown::default();
        seen.note_described(
            (1, 4),
            (&disp, disp.reported_keys()),
            (0..usize::MAX, 0..usize::MAX),
            (records(&queries), &skipped(run_skipped)),
            false,
        )
        .map(|()| seen.described_query(1, 4).map(FoundBioseq::length))
    };
    assert_eq!(described(none), Ok(Some(160)));
    assert_eq!(described(later), Err(NotNoted::NoHolder));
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
    // Two searched queries of the span hold the id (a query file that repeats it).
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
        Err(NotNoted::NoHolder)
    );
    assert!(seen.is_empty());
    // Two searched queries that the id matches weakly, in either order of the records.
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
            Err(NotNoted::NoHolder)
        );
        assert!(seen.is_empty());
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
    // A batch's queries: those of the range alone, in the view's numbering.
    assert!(seen.finds_in(0..1, 3));
    assert!(!seen.finds_in(1..4, 3));
    assert!(!seen.finds_in(0..0, 3));
    assert!(!seen.finds_in(0..1, 4));
    assert!(seen.numbered_from(0).narrow(0..2).finds_in_batch(3));
    assert!(!seen.numbered_from(1).narrow(0..2).finds_in_batch(3));
    assert!(!FoundFrom::default().narrow(0..usize::MAX).finds_in_batch(3));
    assert!(!seen.numbered_from(0).narrow(0..0).finds_in_batch(3));
    // Duplicate and multi-query finds for the same ordinal (`FoundQueries::One` -> `Many`).
    let note_again = |seen: &mut FoundShown, query| {
        seen.note(
            query,
            3,
            (&keys("pdb|1AB1|A"), &id("pdb|1AB1|A")),
            0..1,
            0..1,
            records(&queries),
            true,
        )
        .unwrap();
    };
    note_again(&mut seen, 0);
    assert!(seen.finds_in(0..1, 3));
    assert!(!seen.finds_in(1..4, 3));
    note_again(&mut seen, 3);
    note_again(&mut seen, 7);
    assert!(seen.finds_in(0..1, 3));
    assert!(!seen.finds_in(1..3, 3));
    assert!(seen.finds_in(3..4, 3));
    assert!(!seen.finds_in(4..7, 3));
    assert!(seen.finds_in(5..8, 3));
    assert!(!seen.finds_in(8..10, 3));
    assert!(seen.numbered_from(2).narrow(1..2).finds_in_batch(3));
    assert!(!seen.numbered_from(2).narrow(2..5).finds_in_batch(3));
}

/// A reported database sequence with the ids `text` and no taxid (`ParsedSubject::of_record`).
fn subject(text: &str) -> ParsedSubject {
    ParsedSubject::of_record(&believed(text), b"db sequence")
}

// The reports that show a sequence found by its own id (`shows_shown`): a table of ids with the
// Seq-annots (KB-12's substitution of a `-parse_deflines` id), BLASTN's SAM (line RG item X7-2b,
// `writes_one`) and its pairwise report (X7-3 slice b-3, `finds_of`).
#[test]
fn an_own_id_find_is_shown_by_id_tables_sam_and_the_pairwise_report() {
    use crate::blastinput::app::Program;
    let choice =
        crate::blastinput::app::parse_formatting_string("6 qseqid sseqid sacc evalue").unwrap();
    let ids = crate::report::tabular::TabularSpec::of_app(
        crate::blastinput::app::ReportFormat::from_number(choice.number).unwrap(),
        &choice,
        crate::report::archive::options::RequestKind::Blastn,
    )
    .expect("a field list");
    let sam = FoundWriter::Sam {
        target_letters: false,
    };
    for writers in [
        vec![FoundWriter::Table(Some(&ids)), FoundWriter::Annots],
        vec![sam],
        vec![FoundWriter::Pairwise],
    ] {
        let writers = FoundWriters {
            program: Program::Blastn,
            writers,
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        };
        assert!(writers.shows_shown(), "{writers:?}");
    }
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
    assert!(!blastp.writes_one(&FoundWriter::Pairwise));
    for finds in [WrittenFinds::WithoutRows, WrittenFinds::Refused] {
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
// rule keeps LOSAT's refusal.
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
        assert!(!writes.writes_one(&FoundWriter::Anchored), "{program:?}");
    }
    // PHI-BLAST (`WithoutRows`) and the narrower rules keep the refusal.
    for finds in [WrittenFinds::WithoutRows, WrittenFinds::Refused] {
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
    assert!(!blastn.writes_one(&FoundWriter::Pairwise));
    assert_eq!(blastn.finds_of(&FoundWriter::Anchored), WrittenFinds::All);
    assert!(pairwise(vec![FoundWriter::Pairwise, FoundWriter::Anchored]).shows_shown());
    assert_eq!(
        blastn.finds_of(&FoundWriter::Structured),
        WrittenFinds::Refused
    );
    let run = pairwise(vec![FoundWriter::Pairwise, FoundWriter::Structured]);
    // Line RG item X7-2h: `[0, 5]` of BLASTN shows the find as each format alone does (the pairwise
    // report, `db.x73.bn.own_lcl.mp1d.f0g`, the structured report, `db.x76.blastn.short.f5`).
    assert!(run.shows_shown());
    // The pairwise writer's description lines still read the described titles.
    assert!(run.describes_found());

    let queries = [(believed("lcl|kcd8"), &b"q disp pos1"[..], 360)];
    let span = (0..usize::MAX, 0..usize::MAX);
    let mut seen = FoundShown::default();
    assert!(seen.numbered_from(0).described_query(0, 4).is_none());
    let disp = subject("gi|91008|lcl|kcd8");
    seen.note_described(
        (0, 4),
        (&disp, disp.reported_keys()),
        span,
        (records(&queries), &no_skipped),
        false,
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

/// A found PSSM query of `-in_pssm` whose whole Bioseq's titles LOSAT does not make
/// (`QuerySource::titles` `Err`).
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

/// That PSSM query found by its own id (`-parse_deflines`, `QueryRecordRef::titles_read`):
/// noted with the record of its title where no report writes the title of its whole Bioseq;
/// refused where one does, and where the caller does not give the run's reports
/// (`NotNoted::Untitled`).
#[test]
fn an_own_id_find_of_an_untitled_pssm_query_is_refused_only_where_its_title_is_written() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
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
    let subject = db_record(&[("gb|AAQ00001.1|", "subject", None)]);
    let named = id("gb|AAQ00001.1|");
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
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: &no_skipped,
            protein: true,
            writers: writers.as_ref(),
            shown: Default::default(),
            loads_found: false,
            load_texts: false,
        };
        let mut seen = FoundShown::default();
        let checked = check(&mut seen, &subject, &named, (0, 1), &scopes, &run, "BLASTP")
            .map_err(|refusal| refusal.to_string());
        (checked, seen.of(0, 1).map(FoundBioseq::length))
    };
    let words = crate::seqid::id_scope::subject_find_refusal(&named, "BLASTP").to_string();
    for writer in TITLE_WRITERS.map(Some).into_iter().chain([None]) {
        let (checked, noted) = check_with(writer);
        assert_eq!(checked, Err(words.clone()), "{writer:?}");
        assert_eq!(noted, None, "{writer:?}");
    }
    for writer in UNTITLED_WRITERS {
        assert_eq!(check_with(Some(writer)), (Ok(()), Some(3)), "{writer:?}");
    }
}

/// Line RG item X7-2b (decision XT-X7-2g): a sequence whose id the one query of the span holds
/// weakly (`gb|AAQ00001|` finds the query `gb|AAQ00001.1|`, `relation::weak_keys`) is noted with
/// that query's Bioseq, as one found by its own id; of several searched queries none is.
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
    // Two versions of the accession, both searched (`Found::Several`): none is noted.
    let two = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 10),
        (believed("gb|AAQ00001.2|"), &b"two"[..], 12),
    ];
    let mut seen = FoundShown::default();
    assert_eq!(note(&two, &mut seen), Err(NotNoted::NoHolder));
    assert!(seen.is_empty());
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
    // Whether each of the writers writes it (`writes_one`).
    let all_write = |program, writers| {
        let call = FoundWriters {
            program,
            writers,
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        };
        call.writers.iter().all(|writer| call.writes_one(writer))
    };
    assert!(all_write(
        Program::Blastp,
        vec![
            FoundWriter::Table(None),
            FoundWriter::TaxReport,
            FoundWriter::Annots
        ]
    ));
    // Outfmt 5 and 13 to 16 write the query's names, length and rows (`bp.qid.f5`, `.f15`).
    assert!(all_write(
        Program::Blastp,
        vec![FoundWriter::Table(None), FoundWriter::Structured]
    ));
    assert!(!all_write(
        Program::Blastp,
        vec![FoundWriter::Structured, FoundWriter::Pairwise]
    ));
    assert!(!all_write(Program::Blastp, vec![FoundWriter::Pairwise]));
    assert!(all_write(
        Program::Blastn,
        vec![
            FoundWriter::Table(None),
            FoundWriter::Sam {
                target_letters: true
            },
            FoundWriter::Annots
        ]
    ));
    assert!(!all_write(
        Program::Blastn,
        vec![
            FoundWriter::Sam {
                target_letters: false
            },
            FoundWriter::Anchored
        ]
    ));
    assert!(all_write(Program::Tblastx, vec![FoundWriter::Table(None)]));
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
    assert!(all_write(
        Program::Tblastx,
        vec![FoundWriter::Table(Some(&sseq))]
    ));
    // TBLASTX's `qseq` too.
    assert!(all_write(
        Program::Tblastx,
        vec![FoundWriter::Table(Some(&qseq))]
    ));
    assert!(all_write(
        Program::Blastn,
        vec![FoundWriter::Table(Some(&qseq))]
    ));
    assert!(!all_write(Program::Tblastn, vec![FoundWriter::Table(None)]));
}

/// The program's rule of which finds its reports write (`WrittenFinds`, review 1 of X7-2b, A-B1
/// and A-S1), read by `shows_shown` (own and weak ids under `-parse_deflines`): psiblast's
/// `-phi_pattern` writes non-letter-reading tables and the organism report only (`WithoutRows`,
/// item PS8b; decision XT-X7-2b-12), an `-in_pssm` with lower-case letters writes none (`Refused`).
#[test]
fn the_program_rule_of_written_finds_holds_for_own_ids() {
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
    assert!(writers(WrittenFinds::All, tables()).shows_shown());
    // Non-letter-reading reports only (`-phi_pattern`, item PS8b): own finds pass for tables
    // without letters, organism report and annots; default/letter tables keep LOSAT's
    // refusal.
    assert!(!writers(WrittenFinds::WithoutRows, tables()).shows_shown());
    assert!(writers(
        WrittenFinds::WithoutRows,
        vec![FoundWriter::Table(Some(&meta)), FoundWriter::TaxReport]
    )
    .shows_shown());
    assert!(!writers(WrittenFinds::WithoutRows, vec![FoundWriter::Pairwise]).shows_shown());
    // No find: refused, also where the tables would read only ids (`tabular_shows`).
    assert!(!writers(WrittenFinds::Refused, tables()).shows_shown());
    assert!(!writers(WrittenFinds::Refused, vec![FoundWriter::Annots]).shows_shown());
    assert!(writers(WrittenFinds::All, vec![FoundWriter::Annots]).shows_shown());
}

/// The records of the FASTA text `fasta`, read as BLASTP's queries with `-parse_deflines`.
fn parsed_queries(fasta: &[u8]) -> Vec<crate::blastinput::fasta_reader::FastaRecord> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    read_all(&mut source, &mut |_| Ok(())).unwrap()
}

// Review 1 of line RG item X7-2a-2, N1: where the run's walks load nothing of a sequence that the
// scope finds as a query (`SeenRun::loads_found` false), `check` notes such a sequence whose load
// would post the warning of a UTF8String header or write the taxonomy database's texts; where the
// run loads it, each keeps its refusal (`found_load_effect`).
#[test]
fn a_run_that_loads_no_found_sequence_notes_what_its_load_would_refuse() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let input = parsed_queries(b">gb|AAQ00001.1| one\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 1], 0).unwrap();
    let queries = [(believed("gb|AAQ00001.1|"), &b"one"[..], 3)];
    let record = records(&queries);
    let writers = blastp_writers(vec![FoundWriter::Annots]);
    let named = id("gb|AAQ00001.1|");
    let words = crate::seqid::id_scope::subject_find_refusal(&named, "BLASTP").to_string();
    let of_taxid = |taxid| db_record(&[("gb|AAQ00001.1|", "subject", taxid)]);
    // NCBI's load would read the header of sequence 3 with its warning.
    let utf8 = of_taxid(None).scope_utf8(Some(crate::seqdb::VolumeRecord::of_one_volume(3)));
    for (subject, load_texts, refused) in [
        (&utf8, false, true),
        (&of_taxid(Some(9606)), true, true),
        (&of_taxid(Some(9606)), false, false),
        (&of_taxid(None), true, false),
    ] {
        for loads_found in [true, false] {
            let run = SeenRun {
                can_show: true,
                known: 0..usize::MAX,
                record: &record,
                skipped: &no_skipped,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                loads_found,
                load_texts,
            };
            let mut seen = FoundShown::default();
            let checked = check(&mut seen, subject, &named, (0, 1), &scopes, &run, "BLASTP")
                .map_err(|refusal| refusal.to_string());
            let refused = refused && loads_found;
            let expected = if refused { Err(words.clone()) } else { Ok(()) };
            assert_eq!(checked, expected, "{loads_found} {load_texts}");
            assert_eq!(seen.finds_in(0..1, 1), !refused);
        }
    }
}

// Line RG-KB probe pr70thr (2026-12-23), decision KB-78-70THR: where the run loads a found
// sequence (`SeenRun::loads_found`) whose lookup throws (`gnl|PIG|x001`), BLASTX's and TBLASTN's
// pairwise report and query-anchored formats, which read that load
// (`FoundWriters::reads_found_loads`), keep LOSAT's refusal: NCBI BLAST+ 2.17.0 loads nothing of
// it. The Seq-annots note the find, as do a run that loads nothing, a sequence whose lookup does
// not throw, and BLASTP's engine, whose reports read no load of a found sequence.
#[test]
fn a_found_sequence_whose_load_throws_keeps_the_refusal_where_a_report_reads_its_load() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let input = parsed_queries(b">gnl|PIG|x001 other query\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTX");
    scopes.add_batch(&input, &[false; 1], 0).unwrap();
    let queries = [(believed("gnl|PIG|x001"), &b"other query"[..], 3)];
    let record = records(&queries);
    let named = id("gnl|PIG|x001");
    let plain = db_record(&[("gnl|PIG|x001", "record", None)]);
    assert!(plain.lookup_throws().is_none());
    let thrown = db_record(&[("gnl|PIG|x001", "throwing record", None)]).found_instead(Some(
        crate::report::db_subject::FoundInstead::ThrowsOnId(
            crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ),
        ),
    ));
    assert!(thrown.lookup_throws().is_some());
    let (blastx, blastp) = ((Program::Blastx, "BLASTX"), (Program::Blastp, "PSIBLAST"));
    for ((program, name), writer, subject, loads_found, noted) in [
        (blastx, FoundWriter::Pairwise, &thrown, true, false),
        (blastx, FoundWriter::Anchored, &thrown, true, false),
        (blastx, FoundWriter::Annots, &thrown, true, true),
        (blastx, FoundWriter::Pairwise, &thrown, false, true),
        (blastx, FoundWriter::Pairwise, &plain, true, true),
        (blastp, FoundWriter::Pairwise, &thrown, true, true),
        (blastp, FoundWriter::Anchored, &thrown, true, true),
    ] {
        let case = format!("{name} {writer:?} loads_found={loads_found} noted={noted}");
        let writers = FoundWriters {
            program,
            ..blastp_writers(vec![writer])
        };
        let run = SeenRun {
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: &no_skipped,
            protein: program == Program::Blastp,
            writers: Some(&writers),
            shown: Default::default(),
            loads_found,
            load_texts: false,
        };
        assert!(run.shows(), "{case}");
        let mut seen = FoundShown::default();
        let checked = check(&mut seen, subject, &named, (0, 1), &scopes, &run, name)
            .map_err(|refusal| refusal.to_string());
        let expected = match noted {
            true => Ok(()),
            false => Err(crate::seqid::id_scope::subject_find_refusal(&named, name).to_string()),
        };
        assert_eq!(checked, expected, "{case}");
        assert_eq!(seen.finds_in(0..1, 1), noted, "{case}");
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
                (&disp, disp.reported_keys()),
                (span, run()),
                (records(&queries), &no_skipped),
                true,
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
    let sam = |target_letters| vec![FoundWriter::Sam { target_letters }];
    assert!(reads(Program::Blastn, sam(true)) && !reads(Program::Blastn, sam(false)));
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
    let mut holders = SpanHolders::from(0);
    // The first batch (query 0): its own id and the weak form of it; the second query not yet.
    let read = holders.read(0..usize::MAX, (&upto(1), &no_skipped));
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
    let read = holders.read(0..usize::MAX, (&upto(2), &no_skipped));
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
    let read = holders.read(0..usize::MAX, (&upto(3), &no_skipped));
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
    let mut later = SpanHolders::from(2);
    let read = later.read(2..usize::MAX, (&upto(3), &no_skipped));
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

// Line RG-XT item X7-6 (DESIGN §3.4, probe p812) and X7-6c: the archive of a `-subject` search, in
// which NCBI writes the found query's Bioseq in the subject record's place, writes the finds of
// the program's rule (BLASTX's since X7-6c step 4a, TBLASTN's since step 4b), no find of a rule
// that refuses them (`WrittenFinds::Refused`); it reads nothing of the found query.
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
        assert!(!archive.reads_aligned_rows());
        assert!(archive.shows_shown(), "{program:?}");
        assert!(!archive.writes_one(&FoundWriter::SubjectArchive));
        assert!(!archive.describes_found());
        assert_eq!(
            archive.finds_of(&FoundWriter::SubjectArchive),
            WrittenFinds::All,
            "{program:?}"
        );
        // Beside the Seq-annots, which show every find. (The mappers' rows read no found query,
        // `rows_read_found`, so their Seq-annots write none.)
        assert!(!writers(program, vec![FoundWriter::Annots]).writes_one(&FoundWriter::Annots));
        assert!(writers(program, vec![FoundWriter::Annots]).shows_shown());
        let both = writers(
            program,
            vec![FoundWriter::Annots, FoundWriter::SubjectArchive],
        );
        assert!(both.shows_shown(), "{program:?}");
    }
    // A rule that writes no own or weak find keeps the archive's refusal.
    let refusing = FoundWriters {
        finds: WrittenFinds::Refused,
        ..writers(Program::Blastx, vec![FoundWriter::SubjectArchive])
    };
    assert_eq!(
        refusing.finds_of(&FoundWriter::SubjectArchive),
        WrittenFinds::Refused
    );
    assert!(!refusing.shows_shown());
}

// Line RG-XT item X7-6 (DESIGN §3.3): `check` notes the query that a `-subject` record's Seq-align
// id finds by the id itself, or weakly where NCBI's pair rule holds (`gb|AAQ00001|` for
// `gb|AAQ00001.1|`), and refuses in the words of the read's refusal (`subject_find_refusal`) a weak
// find that the rule does not take (`pir|AB12|`, which packs) and a find of several queries
// (`gb|AAQ00002|`). NCBI's scope does not find `gb||NAMEA_HUMAN` for a name with a release
// (`sp|` sets one; decision XT-X7-2a1-11): nothing is noted or refused.
#[test]
fn check_refuses_a_subject_record_in_the_words_of_the_read() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let input = parsed_queries(
        b">gb|AAQ00001.1| one\nMKV\n>gb|AAQ00002.1| two\nMKV\n>gb|AAQ00002.2| three\nMKVL\n\
          >gb||NAMEA_HUMAN four\nMKV\n>pir||AB12 five\nMKV\n",
    );
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 5], 0).unwrap();
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"one"[..], 3),
        (believed("gb|AAQ00002.1|"), &b"two"[..], 3),
        (believed("gb|AAQ00002.2|"), &b"three"[..], 4),
        (believed("gb||NAMEA_HUMAN"), &b"four"[..], 3),
        (believed("pir||AB12"), &b"five"[..], 3),
    ];
    // The noted query's length, or whether the refusal is the read's.
    let checked = |scopes: &QueryScopes,
                   queries: &[(BelievedIds, &'static [u8], usize)],
                   subject: &str,
                   named: &str| {
        let record = records(queries);
        let run = SeenRun {
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: &no_skipped,
            protein: true,
            writers: None,
            shown: Default::default(),
            loads_found: false,
            load_texts: false,
        };
        let subject = db_record(&[(subject, "subject", None)]);
        let named = id(named);
        let mut seen = FoundShown::default();
        let checked = check(&mut seen, &subject, &named, (0, 1), scopes, &run, "BLASTP");
        let noted = seen.of(0, 1).map(FoundBioseq::length);
        checked.map(|()| noted).map_err(|refusal| {
            assert_eq!(noted, None);
            let words = crate::seqid::id_scope::subject_find_refusal(&named, "BLASTP");
            assert_eq!(refusal.to_string(), words.to_string());
        })
    };
    for (subject, named, expected) in [
        ("gb|AAQ00001.1|", "gb|AAQ00001.1|", Ok(Some(3))),
        ("gb|AAQ00001|", "gb|AAQ00001.1|", Ok(Some(3))),
        ("gb|AAQ00002.2|", "gb|AAQ00002.2|", Ok(Some(4))),
        ("gb|AAQ00002|", "gb|AAQ00002.1|", Err(())),
        ("pir|AB12|", "pir||AB12", Err(())),
        ("sp|P0C000|NAMEA_HUMAN", "gb||NAMEA_HUMAN", Ok(None)),
        ("gb|AAQ00007.1|NAMEA_HUMAN", "gb||NAMEA_HUMAN", Ok(None)),
    ] {
        assert_eq!(
            checked(&scopes, &queries, subject, named),
            expected,
            "{subject}"
        );
    }
    // Review 2 of line XT item X7-2a-1, N3: the scope answers whether it finds a query by the id
    // itself, the walk which query that the caller has holds it. A weak find of the scope stays
    // refused though a query that the scope does not hold (a later batch's) has the id itself.
    let later = [
        (believed("gb|AAQ00001.1|"), &b"four"[..], 3),
        (believed("gb|AAQ00001|"), &b"five"[..], 3),
    ];
    let mut scope = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scope.add_batch(&input[..1], &[false; 1], 0).unwrap();
    let weak = ("gb|AAQ00001|", "gb|AAQ00001.1|");
    assert_eq!(checked(&scope, &later, weak.0, weak.1), Err(()));
    assert_eq!(checked(&scope, &later[..1], weak.0, weak.1), Ok(Some(3)));
}

// Line RG-XT item X7-6 fix round F2 (review R-a2 B1; probes DS2.f0, DW2.f0, DN2.f0): a `-subject`
// record whose display id alone the scope finds as a query, in a call whose pairwise report
// writes such a find's title (`FoundWriters::describes_found`): `check` notes the one query's
// title for the description line; a display id that several searched queries
// hold, which `FoundShown::note_described` does not note, is refused in the words of the read.
#[test]
fn check_refuses_a_subject_records_display_find_that_its_description_line_does_not_write() {
    use crate::blastinput::app::Program;
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    use crate::seqid::id_scope::subject_find_refusal;
    let fasta: &[u8] =
        b">lcl|kcd8 first display query\nMKV\n>lcl|kcd8 second display query\nMKWL\n>lcl|kcd9 one display query\nMKY\n>pir||AB12 packed name query\nMKA\n>gb|KCW91004.1| weak display query\nMKC\n";
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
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
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: &no_skipped,
        protein: true,
        writers: Some(&writers),
        shown: Default::default(),
        loads_found: false,
        load_texts: false,
    };
    let check_of = |seen: &mut FoundShown,
                    subject: &ParsedSubject,
                    named: &crate::seqid::ParsedSeqId,
                    ordinal: u32| {
        check(seen, subject, named, (0, ordinal), &scopes, &run, "BLASTP")
    };
    // One query holds the display id: its title is the description line's.
    let one = subject("gi|91009|lcl|kcd9");
    let mut seen = FoundShown::default();
    let one_named = id("lcl|kcd9");
    check_of(&mut seen, &one, &one_named, 1).unwrap();
    assert_eq!(seen.described_query(0, 1).map(FoundBioseq::length), Some(3));
    // Several queries hold it: not noted, refused.
    let several = subject("gi|91008|lcl|kcd8");
    let named = id("lcl|kcd8");
    let mut seen = FoundShown::default();
    assert_eq!(
        check_of(&mut seen, &several, &named, 2)
            .unwrap_err()
            .to_string(),
        subject_find_refusal(&named, "BLASTP").to_string()
    );
    assert!(!seen.describes_any());
    // A display id that the scope finds weakly (review RR-a3 of #1991, N3): one that NCBI's exact
    // rule takes (an accession without a version, `gb|KCW91004|` for `gb|KCW91004.1|`) is noted;
    // one that the weak keys alone find (a `pir` accession that packs, `pir|AB12|` for
    // `pir||AB12`, which `relation::weak_match_holds` refuses), which the description line does
    // not note, is refused, as several queries.
    let true_weak = subject("gi|91011|gb|KCW91004|");
    let weak_named = id("gb|KCW91004.1|");
    let mut seen = FoundShown::default();
    check_of(&mut seen, &true_weak, &weak_named, 3).unwrap();
    assert_eq!(seen.described_query(0, 3).map(FoundBioseq::length), Some(3));
    let packed = subject("gi|91010|pir|AB12|");
    let packed_named = id("pir||AB12");
    let mut seen = FoundShown::default();
    assert_eq!(
        check_of(&mut seen, &packed, &packed_named, 4)
            .unwrap_err()
            .to_string(),
        subject_find_refusal(&packed_named, "BLASTP").to_string()
    );
    assert!(!seen.describes_any());
    // Without a writer that writes the title, `check` notes nothing and refuses nothing.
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
        &named,
        (0, 2),
        &scopes,
        &tables,
        "BLASTP",
    )
    .unwrap();
    assert!(!seen.describes_any());
}

// Line RG-XT item X7-6 fix round F2 (review R-a2 of #1991, F3): a `-subject` record whose id two
// searched queries have is refused by `check` in the read's words, and nothing is noted.
#[test]
fn two_queries_with_a_subject_records_id_are_refused() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    use crate::seqid::id_scope::subject_find_refusal;
    let subject_record = believed("lcl|kco1");
    let reported = ParsedSubject::of_record(&subject_record, b"subject");
    let queries = [
        (believed("lcl|kco1"), &b"first"[..], 3),
        (believed("lcl|kco1"), &b"second"[..], 3),
    ];
    let record = records(&queries);
    let writers = blastp_writers(vec![FoundWriter::Table(None)]);
    let named = id("lcl|kco1");
    let input = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let fasta: &[u8] = b">lcl|kco1 first\nMKV\n>lcl|kco1 second\nMKW\n";
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&input, &[false; 2], 0).unwrap();
    let run = SeenRun {
        can_show: true,
        known: 0..usize::MAX,
        record: &record,
        skipped: &no_skipped,
        protein: true,
        writers: Some(&writers),
        shown: Default::default(),
        loads_found: false,
        load_texts: false,
    };
    let mut seen = FoundShown::default();
    let refusal = check(
        &mut seen,
        &reported,
        &named,
        (0, 4),
        &scopes,
        &run,
        "BLASTP",
    )
    .unwrap_err();
    assert_eq!(
        refusal.to_string(),
        subject_find_refusal(&named, "BLASTP").to_string()
    );
    assert!(seen.is_empty());
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
// A `-subject` record that the run's scope finds weakly as several queries, one skipped by
// `-query_loc` and one searched, both of the second batch: refused at the reported pair where the
// report looks up an id that finds them (by the display id the pairwise report alone), as a batch
// before may have looked the record up. Of the run's first batch, the line names the skipped one.
#[test]
fn check_refuses_a_subject_record_found_as_several_queries_of_a_later_batch() {
    use crate::blastinput::app::Program;
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let input = {
        let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
        let fasta: &[u8] =
            b">lcl|qa a\nACGT\n>gb|KCW91004.1| skipped_1\nACGA\n>gb|KCW91004.2| second\nACGC\n";
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let skipped_ids = believed("gb|KCW91004.1|");
    let searched = [
        (believed("lcl|qa"), &b"a"[..], 4),
        (believed("gb|KCW91004.2|"), &b"second"[..], 4),
    ];
    let record = records(&searched);
    let skipped = |_: usize| SpanSkipped {
        records: vec![SkippedRecord {
            number: 1,
            after: 1,
            record: QueryRecordRef {
                believed: Some(&skipped_ids),
                local_id: "",
                title: b"skipped_1",
                length: 4,
                letters: &[],
                source: None,
            },
        }],
        covers: 2,
    };
    let named = id("gb|KCW91004.1|");
    // The title of the pair's description line, or the refusal, of a run whose first batch holds
    // the first `first_batch` input records.
    let checked_line = |first_batch: usize, ids: &str, writer: FoundWriter<'static>, line| {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
        let skips = [false, true, false];
        let (first, second) = input.split_at(first_batch);
        scopes.add_batch(first, &skips[..first_batch], 0).unwrap();
        if !second.is_empty() {
            scopes.add_batch(second, &skips[first_batch..], 1).unwrap();
        }
        let writers = FoundWriters {
            program: Program::Blastn,
            writers: vec![writer],
            search_reads: SearchReads::None,
            finds: WrittenFinds::All,
            alone: false,
            split: false,
        };
        let run = SeenRun {
            can_show: true,
            known: 0..usize::MAX,
            record: &record,
            skipped: &skipped,
            protein: false,
            writers: Some(&writers),
            shown: Default::default(),
            loads_found: false,
            load_texts: false,
        };
        let subject_ids = believed(ids);
        let reported = ParsedSubject::of_record(&subject_ids, b"subject");
        let mut seen = FoundShown::default();
        seen.line_written(line);
        check(
            &mut seen,
            &reported,
            &named,
            (1, 4),
            &scopes,
            &run,
            "BLASTN",
        )
        .map(|()| seen.described_query(1, 4).is_some())
        .map_err(|error| error.to_string())
    };
    let checked = |first_batch, ids: &str, writer| checked_line(first_batch, ids, writer, None);
    let refusal = crate::seqid::id_scope::subject_find_refusal(&named, "BLASTN").to_string();
    let with_gi = "gi|990001|gb|KCW91004|";
    let table = || FoundWriter::Table(None);
    assert_eq!(
        checked(1, with_gi, FoundWriter::Pairwise),
        Err(refusal.clone())
    );
    assert_eq!(checked(1, with_gi, table()), Ok(false));
    assert_eq!(checked(1, "gb|KCW91004|", table()), Err(refusal.clone()));
    // A pair whose description line no report writes looks no display id up; its Seq-align id is
    // looked up with or without a line.
    let unwritten =
        |first_batch, ids: &str| checked_line(first_batch, ids, FoundWriter::Pairwise, Some(false));
    assert_eq!(unwritten(1, with_gi), Ok(false));
    assert_eq!(unwritten(3, with_gi), Ok(false));
    assert_eq!(unwritten(1, "gb|KCW91004|"), Err(refusal));
    // One batch.
    assert_eq!(checked(3, with_gi, FoundWriter::Pairwise), Ok(true));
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
    const FINDS: [WrittenFinds; 3] = [
        WrittenFinds::All,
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
        // TBLASTX's `db.x73.tbx.own_lcl.mp1d.f0h`, TBLASTN's `db.x73.tbn.own_lcl.mp2d.f0`, BLASTX's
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

    /// The old verdict, `shows_shown` of the call as one set (before line RG item X7-2h), without
    /// its refusal of a search that reads the found letters for a PSSM, which now reads the found
    /// query's letters as NCBI's (line RG-XT item X7-2d).
    fn union_shows(writers: &FoundWriters<'_>) -> bool {
        matches!(writers.finds, WrittenFinds::All | WrittenFinds::WithoutRows)
            && (writers
                .writers
                .iter()
                .all(|writer| writers.writes_one(writer))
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
            },
            FoundWriter::Sam {
                target_letters: true,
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
            }
            assert_eq!(
                writers.shows_shown(),
                alone.iter().all(|&shows| shows),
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
    // The archive writes the Bioseq and reads no letter of the found query.
    let alone = archive(WrittenFinds::All);
    assert!(!alone.reads_aligned_rows() && !alone.writes_one(&FoundWriter::SubjectArchive));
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

// A query that repeats the Seq-id of an earlier record of its batch (`query_batch::RepeatQuery`):
// NCBI's scope finds the earlier record for the query's own Seq-id
// (`blast_fasta_input.cpp:462-463`) as for a reported sequence with that id, and `CAlnMix` keys
// both rows by that one Bioseq (`alnseq.cpp:226-258`): the find is the query's own
// (`FoundShown::of_with_own`), also where the earlier record is one that a `-query_loc` range skips.
// A find of another query, and of another version of the query's id, is not.
#[test]
fn a_find_of_the_record_whose_id_the_query_repeats_is_the_querys_own() {
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let read = |fasta: &[u8]| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(fasta, config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    // What the outfmt 1 to 4 report of the searched query `query` finds for the sequence `text`:
    // the found record's length and whether it is the query's own; `None` where it is refused. The
    // first record is skipped where `skip`.
    let found = |fasta: &[u8], skip: bool, text: &str, query: usize| {
        let input = read(fasta);
        let skipped: Vec<bool> = (0..input.len()).map(|at| skip && at == 0).collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        scopes.add_batch(&input, &skipped, 0).unwrap();
        let searched = &input[usize::from(skip)..];
        let first = QueryRecordRef::of(&input[0]);
        let skipped = |_: usize| SpanSkipped {
            records: vec![SkippedRecord {
                number: 0,
                after: 0,
                record: first,
            }],
            covers: usize::MAX,
        };
        let skipped: &SkippedOf<'_, '_> = if skip { &skipped } else { &no_skipped };
        let writers = blastp_writers(vec![FoundWriter::Anchored]);
        let mut seen = FoundShown::default();
        let checked = check(
            &mut seen,
            &db_record(&[(text, "subject", None)]),
            &id(text),
            (query, 1),
            &scopes,
            &SeenRun {
                can_show: true,
                known: 0..usize::MAX,
                record: &|h| searched.get(h).map(QueryRecordRef::of),
                skipped,
                protein: true,
                writers: Some(&writers),
                shown: Default::default(),
                loads_found: false,
                load_texts: false,
            },
            "BLASTP",
        );
        let found = seen.numbered_from(0).of_with_own(query, 1);
        let found = found.map(|(bioseq, own)| (bioseq.length(), own));
        assert_eq!(checked.is_ok(), found.is_some(), "{text} {query}");
        found
    };
    let repeated = b">gb|AAQ00001.1| one\nMKVLA\n>gb|AAQ00001.1| repeat\nMKV\n\
        >gb|AAQ00002.1| other\nMKVL\n";
    let first = "gb|AAQ00001.1|";
    // Two searched queries have the id: refused.
    for query in 0..3 {
        assert_eq!(found(repeated, false, first, query), None, "{query}");
    }
    assert_eq!(
        found(repeated, false, "gb|AAQ00002.1|", 1),
        Some((4, false))
    );
    // The first record skipped by the range: the searched queries are the second and the third.
    assert_eq!(found(repeated, true, first, 0), Some((5, true)));
    assert_eq!(found(repeated, true, first, 1), Some((5, false)));
    // Two versions of an id, the second one repeated: each version is a Bioseq of its own.
    let versions = b">gb|AAQ00001.1| one\nMKVLA\n>gb|AAQ00001.2| two\nMKVL\n\
        >gb|AAQ00001.2| repeat\nMKV\n";
    for (query, own) in [(0, true), (1, false), (2, false)] {
        assert_eq!(
            found(versions, false, first, query),
            Some((5, own)),
            "{query}"
        );
    }
}
