use super::{get_query_batch_size, BatchSizeMixer};
use crate::blastinput::seq_range::next_ranged_batch_end;

/// The end of the batch that starts at `start` when no record is skipped. The batch size
/// is a `TSeqPos` (32-bit unsigned): an `Int4` batch size converts to it.
fn next_query_batch_end(lengths: &[usize], start: usize, batch_size: u32) -> usize {
    next_ranged_batch_end(lengths, &vec![false; lengths.len()], start, batch_size)
}

// blast_input.cpp:134-171: a batch takes records until their letters reach the batch
// size; each searched query belongs to the batch that read it.
#[test]
fn every_searched_query_knows_where_its_batch_starts() {
    use super::QueryReading;
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::blastinput::seq_range::QueryInput;
    let records: Vec<FastaRecord> = [4usize, 7, 3, 12, 1]
        .iter()
        .enumerate()
        .map(|(i, &len)| FastaRecord::new(format!("q{i}"), b"", &vec![b'A'; len]))
        .collect();
    let input = QueryInput::whole(&records);
    let batches = super::read_query_batches(
        &records,
        &records,
        &input,
        QueryReading::Records,
        10,
        true,
        None,
    );
    assert!(batches.stop.is_none());
    assert_eq!(batches.starts, vec![(0, 0), (2, 2), (4, 4)]);
    let starts: Vec<(usize, usize)> = (0..5).map(|q| batches.start_of(q)).collect();
    assert_eq!(starts, vec![(0, 0), (0, 0), (2, 2), (2, 2), (4, 4)]);
}

// Probe K4f of line RG (NCBI 2.17.0, `-matrix blosum62`): the strategy's last request is that
// of the batch of the run's first searched query, or of its second where the report is held;
// a held run of one searched query (also one that an empty batch stops) writes every request.
#[test]
fn the_xml_matrix_failure_ends_the_requests_at_its_batch() {
    use super::QueryReading;
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::blastinput::seq_range::QueryInput;
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let batches_of = |lengths: &[usize], batch_size: u32| {
        let records: Vec<FastaRecord> = lengths
            .iter()
            .enumerate()
            .map(|(i, &len)| FastaRecord::new(format!("q{i}"), b"", &vec![b'A'; len]))
            .collect();
        let input = QueryInput::whole(&records);
        super::read_query_batches(
            &records,
            &records,
            &input,
            QueryReading::Records,
            batch_size,
            true,
            None,
        )
    };
    let (first, held) = (
        XmlMatrixFailure::FirstQuery,
        XmlMatrixFailure::SecondQueryOrEnd,
    );
    // Three batches of one query; one batch of three.
    let three = batches_of(&[4, 7, 3], 1);
    assert_eq!(three.xml_matrix_request_end(first), Some(1));
    assert_eq!(three.xml_matrix_request_end(held), Some(2));
    let one_batch = batches_of(&[4, 7, 3], 100);
    assert_eq!(one_batch.xml_matrix_request_end(first), Some(3));
    assert_eq!(one_batch.xml_matrix_request_end(held), Some(3));
    // One query; one query and a batch without letters, which stops the run.
    let alone = batches_of(&[4], 1);
    assert_eq!(alone.xml_matrix_request_end(first), Some(1));
    assert_eq!(alone.xml_matrix_request_end(held), None);
    let stopped = batches_of(&[4, 0], 1);
    assert!(stopped.stop.is_some() && stopped.searched_done == 1);
    assert_eq!(stopped.xml_matrix_request_end(first), Some(1));
    assert_eq!(stopped.xml_matrix_request_end(held), None);
}

/// The records of `fasta` read with `-parse_deflines` (BLASTP's reader).
fn parsed_records(fasta: &[u8]) -> Vec<crate::blastinput::fasta_reader::FastaRecord> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    read_all(&mut source, &mut |_| Ok(())).unwrap()
}

/// `error` is NCBI's set-up failure (`cli::NativeError`, exit 3) with exactly the bytes
/// `expected`, not LOSAT's refusal or another error.
fn expect_native_error(error: &anyhow::Error, expected: &str) {
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .unwrap_or_else(|| panic!("not NCBI's failure: {error}"));
    assert_eq!(native.exit, 3);
    assert_eq!(native.message.as_slice(), expected.as_bytes());
}

/// NCBI's warning of a query read past its earlier record's end at `pos`, as the set-up failure
/// writes it.
fn past_first_failure(pos: usize) -> String {
    format!(
        "{} Warning: CSeqVector_CI: cannot locate segment at {pos} \n",
        crate::wording::ENGINE_ERROR
    )
}

/// The keys of a reported sequence whose Seq-align id is the local id `id`.
fn local_keys(id: &str) -> crate::seqid::relation::ReportedKeys {
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    crate::seqid::relation::ReportedKeys::of(
        &ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec())),
        None,
    )
}

// blast_fasta_input.cpp:364-367 and 395, blast_input.cpp:146-155 (review 2 of line DBID
// loadord, H2 and M2): the scope at a batch's prefetch holds the batch's input records with
// their `Query_N` of the run, the record that `-query_loc` drops included, and with
// `-parse_deflines` the ids of the deflines alone.
#[test]
fn the_scope_of_a_batch_holds_its_input_records() {
    use super::index_of_shown_records;
    let config = crate::blastinput::fasta_reader::ReaderConfig::query("BLASTP", true, false);
    let mut source = crate::blastinput::fasta_reader::FastaInputSource::from_bytes(
        b">qa\nACDEFGHIKL\n>qb\nACD\n>qc\nACDEFGHIKL\n",
        config,
    );
    let records = crate::blastinput::fasta_reader::read_all(&mut source, &mut |_| Ok(())).unwrap();
    let cut = crate::blastinput::seq_range::cut_queries(
        &records,
        &crate::blastinput::seq_range::SequenceRange { from: 5, to: 8 },
    );
    // `qb` (3 letters) is dropped; batches of 10 letters: `qa`, then `qb` and `qc`.
    let batches = cut.input.batches(10);
    assert_eq!(batches.len(), 2);
    assert_eq!(
        (batches[1].input.clone(), batches[1].searched.clone()),
        (1..3, 1..2)
    );
    assert_eq!(cut.records[1].local_id, "Query_3");
    let second = index_of_shown_records(&records[batches[1].input.clone()]);
    assert!(second.found(&local_keys("Query_2")).is_some());
    assert!(second.found(&local_keys("Query_3")).is_some());
    assert!(second.found(&local_keys("Query_1")).is_none());
    // outfmt 5: the batches before too.
    let run = index_of_shown_records(&records[..batches[1].input.end]);
    assert!(run.found(&local_keys("Query_1")).is_some());
    let believed = parsed_records(b">qa x\nAC\n>qb x\nAC\n");
    let scope = index_of_shown_records(&believed);
    assert!(scope.found(&local_keys("qa")).is_some() && scope.found(&local_keys("qb")).is_some());
    assert!(scope.found(&local_keys("Query_1")).is_none());
}

// blast_format.cpp:2310-2313 (outfmt 5 keeps the scope of the batches before): the loads of a
// batch ask the batch's queries and the run's grown index as they would ask one index of all of
// them: a find by the id itself in either is sure, a weak find in one does not hide it, and the
// display id may be a query of the other part.
#[test]
fn the_grown_scope_answers_as_one_index_of_its_batches() {
    use super::{index_of_shown_records, GrownScope, QueryScopeSpan, QueryScopes, ScopeQueries};
    use crate::seqid::relation::ReportedKeys;
    let records = parsed_records(
        b">pir||KCPIR7 x\nAC\n>qa x\nAC\n>gb|AAQ00001.1| x\nAC\n>qb x\nAC\n>sp|P0C001| x\nAC\n",
    );
    let id = |text: &str| {
        let line = format!(">{text} x\nAC\n");
        let record = parsed_records(line.as_bytes()).remove(0);
        record.believed().expect("a believed id").ids[0].clone()
    };
    let texts = [
        "pir||KCPIR7",
        "pir|KCPIR7|",
        "gb|AAQ00001.1|",
        "gb|AAQ00001|",
        "gb|AAQ00001.2|",
        "qa",
        "qb",
        "qc",
        "sp|P0C001|",
        "gb|P0C001|",
    ];
    let mut keys = Vec::new();
    for text in texts {
        keys.push(ReportedKeys::of(&id(text), None));
        for display in texts {
            keys.push(ReportedKeys::of(&id(text), Some(&id(display))));
        }
    }
    let grown = GrownScope::default();
    let (mut sure, mut maybe) = (0, 0);
    // The last call has fewer records than the one before.
    for batch in [0..1, 1..2, 2..4, 4..5, 1..3] {
        let one = ScopeQueries::of_batch(index_of_shown_records(&records[..batch.end]));
        for parts in [
            grown.of_batch(true, &records, batch.clone()),
            ScopeQueries::of_batch(index_of_shown_records(&records[batch.clone()]))
                .and(Some(&index_of_shown_records(&records[..batch.start]))),
        ] {
            for keys in &keys {
                assert_eq!(parts.surely_find_each(keys), one.surely_find_each(keys));
                assert_eq!(parts.may_find(keys), one.may_find(keys));
                sure += usize::from(one.surely_find_each(keys));
                maybe += usize::from(one.may_find(keys) && !one.surely_find_each(keys));
            }
        }
        let alone = grown.of_batch(false, &records, batch.clone());
        assert!(!alone.may_find(&keys[0]) || batch.start == 0);
    }
    assert!(sure > 0 && maybe > 0);
    // Under `-parse_deflines` the run's scopes, which hold the later batches already, answer the
    // same without another index: in outfmt 5 as the grown one, else as the batch's own.
    let batches = [0..1, 1..2, 2..4, 4..5];
    for (span, xml) in [(QueryScopeSpan::Run, true), (QueryScopeSpan::Batch, false)] {
        let mut scopes = QueryScopes::new(span, "BLASTN");
        for batch in &batches {
            let skipped = vec![false; batch.len()];
            scopes
                .add_batch(&records[batch.clone()], &skipped, batch.start)
                .unwrap();
        }
        for batch in &batches {
            let held = ScopeQueries::of_scopes(Some(&scopes), batch.start, || unreachable!());
            let one = GrownScope::default();
            let one = one.of_batch(xml, &records, batch.clone());
            for keys in &keys {
                assert_eq!(held.surely_find_each(keys), one.surely_find_each(keys));
                assert_eq!(held.may_find(keys), one.may_find(keys));
            }
        }
    }
    assert!(
        ScopeQueries::of_scopes(None, 0, || grown.of_batch(true, &records, 0..1))
            .may_find(&keys[0])
    );
}

// seq_id_tree.cpp:1385-1390 and 1480-1487 (line RG-XT probe x72l, cells a_pird/a_gbqd): a
// database sequence `pir|KCPIR7|` finds the queries `pir||KCPIR7` and `gb||KCPIR7` weakly, not
// `sp||KCPIR7` (a release); a batch's scope finds them (its keys, `ScopeKeySet`) as the scope of
// shown records does, as a query found weakly: once its batch is added it keeps only the keys of
// its ids, with no number of the query (fix 4 of line XT item X7-2a-1).
#[test]
fn a_batch_scope_keeps_the_keys_that_a_weak_id_finds() {
    use super::{index_of_shown_records, QueryScopeSpan, QueryScopes};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    use crate::seqid::relation::{Found, ReportedKeys};
    let pir = ParsedSeqId::Pir(TextseqId {
        name: None,
        accession: Some(b"KCPIR7".to_vec()),
        release: None,
        version: None,
    });
    let mut weak = Vec::new();
    crate::seqid::id_scope::weak_keys(&pir, &mut weak);
    let keys = ReportedKeys {
        weak,
        ..ReportedKeys::default()
    };
    let records = parsed_records(b">pir||KCPIR7 x\nAC\n>gb||KCPIR7 x\nAC\n>sp||KCPIR7 x\nAC\n");
    for (at, finds) in [(0, true), (1, true), (2, false)] {
        let found = finds.then_some(Found::Unnumbered { weak: true });
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        scopes.add_batch(&records[at..=at], &[false], 0).unwrap();
        assert_eq!(scopes.of_query(0).found(&keys), found, "batch {at}");
        let shown = index_of_shown_records(&records[at..=at]);
        let found = finds.then_some(Found::Query {
            item: 0,
            weak: true,
        });
        assert_eq!(shown.found(&keys), found, "shown {at}");
    }
}

// Decisions XT-X7-2a1-9, -16 and -17: the scope's one key store (`QueryScope::index`) holds what
// its readers ask (`scope_keys` and the own kinds of `name_keys` and `version_keys`) and the
// only-name key of `kind_keys` by which a `pir` or `prf` accession alone finds a query weakly
// (above), which no reader asks: the keys of the key set that `QueryScope` had before line XT
// item X7-2a-1. Each reader answers as with that set: `meets` and `duplicate_id` take
// `pir|KCPIR7|` and `pir||KCPIR7` for new ids either way round, a repeat by `scope_keys`, a name
// with and without an accession (`name_keys`), BLASTN's accession with and without a version and
// another form of it in any program (`version_keys`).
#[test]
fn a_query_scope_keeps_the_keys_that_its_readers_read() {
    use super::{Meets, QueryScope};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let text = |accession: Option<&[u8]>, name: Option<&[u8]>, version: Option<i32>| TextseqId {
        name: name.map(<[u8]>::to_vec),
        accession: accession.map(<[u8]>::to_vec),
        release: None,
        version,
    };
    let pir_accession = ParsedSeqId::Pir(text(Some(b"KCPIR7"), None, None));
    let pir_name = ParsedSeqId::Pir(text(None, Some(b"KCPIR7"), None));
    let gb_named = ParsedSeqId::Genbank(text(Some(b"AAA00007"), Some(b"NAMEA"), Some(1)));
    let gb_name = ParsedSeqId::Genbank(text(None, Some(b"NAMEA"), None));
    let gb_unversioned = ParsedSeqId::Genbank(text(Some(b"AAA00007"), None, None));
    let one = std::slice::from_ref::<ParsedSeqId>;
    // The scope of the record `held` (number 0, 2 letters): by `add`, or by `add_after_refusal`
    // after a refusal.
    let holding = |held: &ParsedSeqId, program: &str, refused: bool| {
        let mut scope = QueryScope::default();
        if refused {
            assert!(!scope.add_after_refusal(one(held), (0, 2)));
        } else {
            assert!(!scope.add(one(held), (0, 2), program, program).unwrap());
        }
        scope
    };
    for refused in [false, true] {
        for program in ["BLASTP", "BLASTN"] {
            for held in [&pir_name, &pir_accession, &gb_named] {
                // The scope's one key store holds the keys that the reader's questions ask, the
                // first record of its own keys (the reader asks `first_holder` of own keys only),
                // and that record's letters.
                let mut keys = Vec::new();
                crate::seqid::defline_set::scope_keys(held, &mut keys);
                let own = keys.len();
                crate::seqid::id_scope::kind_keys(held, &mut keys);
                let scope = holding(held, program, refused);
                for (at, &key) in keys.iter().enumerate() {
                    assert!(scope.index.holds(key), "{held:?} {program} {refused} {at}");
                }
                for &key in &keys[..own] {
                    assert_eq!(scope.index.first_holder(key), Some(0), "{held:?} {program}");
                }
                assert_eq!(scope.letters, [2]);
            }
            for (held, id) in [(&pir_name, &pir_accession), (&pir_accession, &pir_name)] {
                let mut scope = holding(held, program, refused);
                assert_eq!(
                    scope.meets_with_keys(one(id), program, &mut Vec::new()),
                    Meets::New,
                    "{id:?} {refused}"
                );
                assert!(!scope.add(one(id), (1, 2), program, program).unwrap());
            }
            let scope = holding(&pir_accession, program, refused);
            assert_eq!(
                scope.meets_with_keys(one(&pir_accession), program, &mut Vec::new()),
                Meets::Repeat {
                    first: Some((0, 2))
                }
            );
            let mut scope = holding(&gb_named, program, refused);
            assert_eq!(
                scope.meets_with_keys(one(&gb_name), program, &mut Vec::new()),
                Meets::Other
            );
            let error = scope.add(one(&gb_name), (1, 2), program, program);
            let error = error.unwrap_err().to_string();
            assert!(error.contains("with and without an accession"), "{error}");
            let mut scope = holding(&gb_named, program, refused);
            let meets = scope.meets_with_keys(one(&gb_unversioned), program, &mut Vec::new());
            let added = scope.add(one(&gb_unversioned), (1, 2), program, program);
            if program == "BLASTN" {
                assert_eq!(meets, Meets::Other);
                let error = added.unwrap_err().to_string();
                assert!(error.contains("with and without a version"), "{error}");
            } else {
                assert_eq!(meets, Meets::New);
                assert!(added.unwrap(), "another form of an earlier id");
            }
        }
    }
}

/// Whether nothing of a scope of one batch stays in the scope being added once its batch is
/// added: its keys alone stay (`QueryScopes::finished`), its records' letters go before the
/// batch's search (review 4 of line XT item X7-2a-1, N3).
fn nothing_adding(scopes: &super::QueryScopes) -> bool {
    let adding = &scopes.adding;
    adding.letters.capacity() == 0 && adding.records == 0 && adding.index.key_count() == 0
}

// blast_format.cpp:2295-2313 (series Q of line RG, Q1c): a batch's scope holds its own queries;
// a call that searches from a later query numbers them from there.
#[test]
fn query_scopes_number_the_searched_queries_of_each_batch() {
    use super::{QueryScopeSpan, QueryScopes};
    let records = parsed_records(b">a x\nAC\n>b x\nAC\n>a y\nAC\n>c x\nAC\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    scopes.add_batch(&records[..2], &[false; 2], 0).unwrap();
    assert!(nothing_adding(&scopes));
    scopes.add_batch(&records[2..], &[false; 2], 2).unwrap();
    assert!(nothing_adding(&scopes));
    assert!(scopes.of_query(0).found(&local_keys("b")).is_some());
    assert!(scopes.of_query(1).found(&local_keys("b")).is_some());
    assert!(scopes.of_query(2).found(&local_keys("b")).is_none());
    assert!(scopes.of_query(3).found(&local_keys("c")).is_some());
    assert!(scopes.of_query(1).found(&local_keys("c")).is_none());
    let from = scopes.numbered_from(2);
    assert!(from.of_query(0).found(&local_keys("c")).is_some());
    assert!(from.of_query(1).found(&local_keys("b")).is_none());
    // `-subject` and outfmt 5: one scope, in which the second `a` repeats the first: searched as
    // NCBI searches it, in the first's 2 letters (line RG-KB item 7d). PSIBLAST refuses one read
    // past them (NCBI BLAST+ 2.17.0 crashes, probe 4 of item 7d).
    let mut run = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    run.add_batch(&records[..2], &[false; 2], 0).unwrap();
    run.add_batch(&records[2..], &[false; 2], 2).unwrap();
    assert_eq!(
        QueryScopes::repeat(Some(&run), 2),
        Some(repeat_of(2, None, 0, 2).1)
    );
    assert_eq!(QueryScopes::repeat(Some(&run), 3), None);
    let long = parsed_records(b">a y\nACD\n>c x\nAC\n");
    let mut run = QueryScopes::new(QueryScopeSpan::Run, "PSIBLAST");
    run.add_batch(&records[..2], &[false; 2], 0).unwrap();
    let error = run
        .add_batch(&long, &[false; 2], 2)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("two query records have the Seq-id lcl|a"),
        "{error}"
    );
    // The refused batch's records are in the scope too (`add_after_refusal`, review 1 of line XT
    // item X7-2a-1, N3): its `a`, with the first batch's, several; its `c` after the refusal.
    use crate::seqid::relation::Found;
    assert_eq!(
        run.of_query(2).found(&local_keys("a")),
        Some(Found::Several { weak: false })
    );
    assert_eq!(
        run.of_query(0).found(&local_keys("c")),
        Some(Found::Query {
            item: 3,
            weak: false
        })
    );
    // The ids of every query before the batches add theirs; a read ahead adds nothing again.
    let whole = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_whole_run_of(&records);
    assert!(whole.of_query(0).found(&local_keys("c")).is_some());
    let mut ahead = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    ahead.add_batch(&records[1..], &[false; 3], 0).unwrap();
    let mut ahead = ahead.read_ahead(Vec::new());
    ahead.add_batch(&records[1..], &[false; 3], 0).unwrap();
    // A refusal that the read met comes with the search's add of its batch (the second here).
    let mut ahead = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    ahead.add_batch(&records[..2], &[false; 2], 0).unwrap();
    let mut ahead = ahead.read_ahead(vec![(1, anyhow::anyhow!("refused"))]);
    ahead.add_batch(&records[..2], &[false; 2], 0).unwrap();
    let refused = ahead.add_batch(&records[2..3], &[false], 2).unwrap_err();
    assert_eq!(refused.to_string(), "refused");
    ahead.add_batch(&records[3..], &[false], 3).unwrap();
    // A batch's scope has no ids of the whole run.
    let mut batch = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP").with_whole_run_of(&records);
    batch.add_batch(&records[..2], &[false; 2], 0).unwrap();
    assert!(batch.of_query(0).found(&local_keys("c")).is_none());
    assert!(nothing_adding(&batch));
    // The run's scope reserves the letters of each batch's records, not of the records before
    // again: grown by doubling, its block has room for fewer than twice its records (review 4,
    // N3).
    let mut text = Vec::new();
    for record in 0..80 {
        text.extend_from_slice(format!(">r{record} x\nAC\n").as_bytes());
    }
    let many = parsed_records(&text);
    let mut run = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    for start in (0..80).step_by(10) {
        run.add_batch(&many[start..start + 10], &[false; 10], start)
            .unwrap();
    }
    let letters = &run.adding.letters;
    assert_eq!((letters.len(), run.adding.records), (80, 80));
    assert!(letters.capacity() < 160, "{}", letters.capacity());
}

// The refusal of two queries of one scope stops the run at the batch of the second, after the
// batches before, which NCBI searches first (`QueryBatches::scope_refusal`; line WQA D10
// round 4, 2026-11-20). The second `a` reads past the first's 2 letters: alone in its batch,
// NCBI's set-up of the batch fails (`CSeqVector_CI: cannot locate segment at 2`); beside the
// first, PSIBLAST's stays refused (NCBI BLAST+ 2.17.0 crashes). Within the first's letters it is
// searched as NCBI searches it (line RG-KB item 7d, probes 4 and 5).
#[test]
fn two_queries_of_one_scope_stop_the_run_at_the_second() {
    use super::{QueryReading, QueryScopeSpan, QueryScopes};
    use crate::blastinput::seq_range::QueryInput;
    let read = |fasta: &[u8], batch_size: u32, scopes: QueryScopes| {
        let records = parsed_records(fasta);
        super::read_query_batches(
            &records,
            &records,
            &QueryInput::whole(&records),
            QueryReading::Records,
            batch_size,
            true,
            Some(scopes),
        )
    };
    let past: &[u8] = b">a x\nAC\n>a y\nACD\n";
    for (span, refused) in [(QueryScopeSpan::Batch, false), (QueryScopeSpan::Run, true)] {
        let batches = read(past, 1, QueryScopes::new(span, "BLASTP"));
        assert_eq!(batches.stop.is_some(), refused);
        assert_eq!(batches.scope_refusal, refused);
        assert!(batches.stop_batch.is_none());
        assert_eq!(batches.starts.len(), if refused { 1 } else { 2 });
        assert_eq!(batches.searched_done, if refused { 1 } else { 2 });
        if refused {
            // The stop is NCBI's set-up failure of the second's batch (`CSeqVector_CI: cannot
            // locate segment at 2`, exit 3), not LOSAT's refusal that the stop carries until the
            // batch's set-up is followed (`refused_batch_error`).
            let (_, refusal) = batches.stop.unwrap();
            let error =
                super::refused_batch_error(refusal, false, |_| panic!("no set-up")).unwrap_err();
            expect_native_error(&error, &past_first_failure(2));
        }
    }
    let batches = read(
        past,
        10,
        QueryScopes::new(QueryScopeSpan::Batch, "PSIBLAST"),
    );
    assert!(batches.scope_refusal && batches.starts.is_empty());
    let (_, refusal) = batches.stop.expect("the refusal stops the first batch");
    assert!(refusal
        .to_string()
        .contains("two query records have the Seq-id lcl|a"));
    // Within the first's letters: searched, in a batch of its own or beside the first.
    let within: &[u8] = b">a x\nAC\n>a y\nAC\n";
    for (batch_size, starts) in [(1, 2), (10, 1)] {
        let batches = read(
            within,
            batch_size,
            QueryScopes::new(QueryScopeSpan::Run, "BLASTP"),
        );
        assert!(batches.stop.is_none() && !batches.scope_refusal);
        assert_eq!((batches.starts.len(), batches.searched_done), (starts, 2));
        assert_eq!(
            QueryScopes::repeat(batches.query_scopes.as_ref(), 1),
            Some(repeat_of(1, None, 0, 2).1)
        );
    }
}

/// The refusal of a batch with the id of an earlier record (line WQA D10 round 5, 2026-11-20;
/// round 6): the batches `batches` added to one scope of the run.
fn batch_refusal(
    program: &'static str,
    batches: &[&[u8]],
) -> Option<crate::blastinput::query_batch::ScopeRefusal> {
    use super::{QueryScopeSpan, QueryScopes, ScopeRefusal};
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program);
    let mut first = 0;
    let mut refusal = None;
    for fasta in batches {
        let records = parsed_records(fasta);
        if let Err(error) = scopes.add_batch(&records, &vec![false; records.len()], first) {
            refusal = ScopeRefusal::of(&error).cloned();
            assert!(refusal.is_some(), "{error}");
            break;
        }
        first += records.len();
    }
    refusal
}

/// `batch_refusal`'s records that NCBI's set-up reads with their own letters.
fn setup_records(program: &'static str, batches: &[&[u8]]) -> Option<Vec<bool>> {
    batch_refusal(program, batches)
        .expect("a refusal")
        .setup_records()
}

/// The repeat that the searched query `query` records where NCBI searches it (`RepeatQuery`):
/// read past its earlier record's end at `past_end` (`None`: within that record's letters), the
/// earlier record being the input record `first_input` of `first_length` letters.
fn repeat_of(
    query: usize,
    past_end: Option<usize>,
    first_input: usize,
    first_length: usize,
) -> (usize, super::RepeatQuery) {
    (
        query,
        super::RepeatQuery {
            past_end,
            first_input,
            first_length,
        },
    )
}

/// The repeats that the batches `batches`, added to one scope of the run, record (by the run's
/// searched query, `QueryScopes::repeat`), where every batch is searched as NCBI searches it
/// (line RG-KB item 7d).
fn batch_repeats(program: &'static str, batches: &[&[u8]]) -> Vec<(usize, super::RepeatQuery)> {
    use super::{QueryScopeSpan, QueryScopes};
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program);
    let mut first = 0;
    for fasta in batches {
        let records = parsed_records(fasta);
        if let Err(error) = scopes.add_batch(&records, &vec![false; records.len()], first) {
            panic!("a batch searched as NCBI searches it: {error}");
        }
        first += records.len();
    }
    let repeats = QueryScopes::repeats_in(Some(&scopes), 0..first).to_vec();
    for &(query, repeat) in &repeats {
        assert_eq!(QueryScopes::repeat(Some(&scopes), query), Some(repeat));
    }
    repeats
}

#[test]
fn a_refused_batch_knows_the_records_that_ncbis_set_up_reads_as_their_own() {
    let own = |flags: &[u8]| Some(flags.iter().map(|&flag| flag == 1).collect::<Vec<_>>());
    // NCBI's batch is LOSAT's (`BatchCount`): its set-up reads q1 and q2 with their own
    // letters, the repeat in the letters of the first q1, and searches the batch, as LOSAT does
    // (line RG-KB item 7d). PSIBLAST's batch with the repeat read past those letters stays
    // refused (NCBI BLAST+ 2.17.0 crashes), with the same reads of its records.
    let batch: &[u8] = b">q1\nMKV\n>q2\nMKV\n>q1\nMK\n";
    assert_eq!(
        batch_repeats("BLASTP", &[batch]),
        [repeat_of(2, None, 0, 3)]
    );
    let batch: &[u8] = b">q1\nMK\n>q2\nMKV\n>q1\nMKV\n";
    assert_eq!(setup_records("PSIBLAST", &[batch]), own(&[1, 1, 0]));
    let refusal = batch_refusal("PSIBLAST", &[batch]).unwrap();
    assert!(refusal.to_string().contains("the Seq-id lcl|q1"));
    let batches: [&[u8]; 2] = [b">q0\nMKV\n", b">q3\nMK\n>q1\nMKV\n>q1\nMK\n"];
    assert_eq!(
        batch_repeats("BLASTP", &batches),
        [repeat_of(3, None, 2, 3)]
    );
    let batches: [&[u8]; 2] = [b">q0\nMKV\n", b">q3\nMK\n>q1\nMK\n>q1\nMKV\n"];
    assert_eq!(setup_records("PSIBLAST", &batches), own(&[1, 1, 0]));
    // A record after the repeat is set up with its own letters too
    // (`db.pd.q1c.bp.avgmid.subj.6`, review 4's `g2a`).
    let batch: &[u8] = b">q1\nMKV\n>q1\nMK\n>q2\nMKV\n";
    assert_eq!(
        batch_repeats("BLASTP", &[batch]),
        [repeat_of(1, None, 0, 3)]
    );
    let batch: &[u8] = b">q1\nMK\n>q1\nMKV\n>q2\nMKV\n";
    assert_eq!(setup_records("PSIBLAST", &[batch]), own(&[1, 0, 1]));
    // The repeat of a batch before, within its first record's letters or longer: searched, read
    // past the end of those letters where longer (`RepeatQuery::past_end`), but by PSIBLAST.
    let within: [&[u8]; 2] = [b">q1\nMKV\n", b">q3\nMK\n>q1\nMKV\n"];
    for program in ["BLASTP", "BLASTN", "PSIBLAST"] {
        assert_eq!(batch_repeats(program, &within), [repeat_of(2, None, 0, 3)]);
    }
    let batches: [&[u8]; 2] = [b">q1\nMK\n", b">q3\nMK\n>q1\nMKV\n"];
    for program in ["BLASTP", "BLASTN"] {
        assert_eq!(
            batch_repeats(program, &batches),
            [repeat_of(2, Some(2), 0, 2)]
        );
    }
    assert_eq!(setup_records("PSIBLAST", &batches), own(&[1, 0]));
    // TBLASTX's q3 of 2 letters has no context (below one codon): the set-up of the batch fails
    // (`CSeqVector_CI: cannot locate segment at 2`), and the refusal keeps the reads.
    assert_eq!(setup_records("TBLASTX", &batches), own(&[1, 0]));
    // TBLASTX's and BLASTN's set-ups read the repeat's own interval in the first record's letters
    // as the other programs' do (NCBI 2.17.0: past their end, `CSeqVector_CI: cannot locate
    // segment`; line RG-KB item 7b), and go on with the records of their own.
    let batch: &[u8] = b">q1\nACGT\n>q2\nACGT\n>q1\nACGTACGT\n";
    for program in ["TBLASTX", "BLASTN"] {
        assert_eq!(
            batch_repeats(program, &[batch]),
            [repeat_of(2, Some(4), 0, 4)]
        );
    }
    // Nothing with its own letters (`db.pd.q1c.bp.avgdup2.subj.6`): within the first record's
    // letters the repeat is searched; past their end NCBI's set-up of its batch fails, and the
    // refusal has no record to set up.
    assert_eq!(
        batch_repeats("BLASTP", &[b">q1\nMKV\n", b">q1\nMKV\n"]),
        [repeat_of(1, None, 0, 3)]
    );
    assert_eq!(
        setup_records("BLASTP", &[b">q1\nMK\n", b">q1\nMKV\n"]),
        None
    );
    // A record with a new id and an earlier one, or an earlier one's name with an accession.
    let batch: &[u8] = b">q1\nMKV\n>q2\nMKV\n>gi|5|lcl|q1\nMK\n";
    assert_eq!(setup_records("BLASTP", &[batch]), None);
    let batch: &[u8] = b">gb||NAMEA\nMKV\n>gb|AAA00007.1|NAMEA\nMK\n";
    assert_eq!(setup_records("BLASTP", &[batch]), None);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
/// A repeat that a `-query_loc` range skips is no refusal (decision KB-B52-R1, item b5-2 of line
/// RG-KB; row `db.x73.bp.sevd.sk2.ql.f0`, NCBI BLAST+ 2.17.0: a searched `lcl|kcd8`, then a
/// skipped `lcl|kcd8` of 5 letters, rc 0 with the first record's title): NCBI's reader adds it to
/// the scope and passes over it, so it joins the scope and no query repeats it, in a batch's scope
/// and the run's (`-subject`, outfmt 5), beside the searched record or in a later batch, a repeat
/// longer than its earlier record too (PSIBLAST refuses only a searched one). One that meets the
/// scope otherwise (an id new beside a known one) stays refused, as a searched one.
#[test]
fn a_repeat_that_a_range_skips_is_no_refusal() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    let records = parsed_records(b">a x\nMKVLAMKVLA\n>a y\nMKVLAMKVLAM\n>b x\nMKV\n");
    let skipped = [false, true, false];
    for program in ["BLASTP", "PSIBLAST"] {
        let mut batch = QueryScopes::new(QueryScopeSpan::Batch, program);
        batch.add_batch(&records, &skipped, 0).unwrap();
        assert!(batch.of_query(0).found(&local_keys("a")).is_some());
        let mut run = QueryScopes::new(QueryScopeSpan::Run, program);
        run.add_batch(&records, &skipped, 0).unwrap();
        let mut later = QueryScopes::new(QueryScopeSpan::Run, program);
        later.add_batch(&records[..1], &skipped[..1], 0).unwrap();
        later.add_batch(&records[1..], &skipped[1..], 1).unwrap();
        for scopes in [&run, &later] {
            assert_eq!(
                scopes.of_query(1).found(&local_keys("a")),
                Some(Found::Several { weak: false })
            );
            assert_eq!(QueryScopes::repeat(Some(scopes), 1), None);
        }
    }
    let other = parsed_records(b">a x\nMKV\n>gi|5|lcl|a y\nMK\n");
    let error = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP")
        .add_batch(&other, &[false, true], 0)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("two query records have the Seq-id lcl|a"),
        "{error}"
    );
}

// NCBI BLAST+ 2.17.0 (`fix-reader-error/r6/probe` of line WQA, 2026-11-20): a repeat counts
// the letters of its first record in the scope, which the formatter empties after each batch
// but with `-subject` and outfmt 5; a record that `-query_loc` skips joins the scope and adds
// nothing.
#[test]
fn ncbis_reader_counts_a_repeat_by_its_first_records_letters() {
    use super::{BatchCount, QueryScopeSpan};
    let records = parsed_records(b">q1\nMKVLA\n>q1\nMK\n>q2\nMKV\n>q1\nMKVLAMKVLA\n");
    let lengths: Vec<usize> = records.iter().map(|record| record.seq().len()).collect();
    let none = vec![false; records.len()];
    let batches = |span: QueryScopeSpan, size: u32, skipped: &[bool]| {
        let mut count = Some(BatchCount::new(span, "BLASTP"));
        let mut batches = Vec::new();
        let mut start = 0;
        while start < records.len() {
            let batch = BatchCount::next_batch(
                count.as_mut(),
                &|record| records[record].believed_shared(),
                &lengths,
                skipped,
                start,
                size,
            );
            batches.push(batch);
            start = batch.0;
        }
        batches
    };
    // 5, then the second q1 by 5 (not 2): a batch of 10 letters ends there. The third q1
    // counts the first's 5 in the run's scope (3 + 5, the input ends first), its own 10 after
    // the scope was emptied (3 + 10).
    assert_eq!(
        batches(QueryScopeSpan::Run, 10, &none),
        [(2, true), (4, false)]
    );
    assert_eq!(
        batches(QueryScopeSpan::Batch, 10, &none),
        [(2, true), (4, true)]
    );
    assert_eq!(
        batches(QueryScopeSpan::Run, 11, &none),
        [(3, true), (4, false)]
    );
    assert_eq!(batches(QueryScopeSpan::Run, 14, &none), [(4, true)]);
    // The first q1 skipped: the second counts by its 5 letters all the same, and the skipped
    // record adds nothing.
    let skipped = [true, false, false, false];
    assert_eq!(
        batches(QueryScopeSpan::Run, 8, &skipped),
        [(3, true), (4, false)]
    );
    // Without -parse_deflines each record counts its own letters.
    let batch = BatchCount::next_batch(None, &|_| None, &lengths, &none, 0, 10);
    assert_eq!(batch, (3, true));
}

/// What `BatchCount`'s scope holds beside `QueryScopes`' with the run's scope (`-subject`,
/// outfmt 5), where both keep every query's keys (review 5 of line WQA D10, L2; review 2 of line
/// XT item X7-2a-1, S1): run with `--ignored --nocapture`, it prints the records and the keys, the
/// bytes of the key store (`QueryIndex`) and of the letters of each for 1,000,000 queries `>qN` of
/// 2 letters. The keys are 1,090,000 (`ids_of_q_numbers_have_one_key_or_two`): 11 bytes each in
/// three-byte held numbers (review 3 of line XT item X7-2a-1, N3: 11,990,000 bytes).
#[test]
#[ignore]
fn batch_count_scope_of_a_million_queries() {
    use super::{BatchCount, QueryScopeSpan, QueryScopes};
    let mut text = Vec::new();
    for query in 0..1_000_000 {
        text.extend_from_slice(format!(">q{query}\nMK\n").as_bytes());
    }
    let records = parsed_records(&text);
    let mut count = BatchCount::new(QueryScopeSpan::Run, "BLASTP");
    for record in &records {
        count.count(record.believed(), record.seq().len(), false);
    }
    count.end_batch();
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    scopes
        .add_batch(&records, &vec![false; records.len()], 0)
        .expect("no repeated id");
    for (name, scope) in [
        ("BatchCount", &count.scope),
        ("QueryScopes", &scopes.adding),
    ] {
        println!(
            "{name}: records {} keys {} key bytes {} letters bytes {}",
            scope.letters.len(),
            scope.index.key_count(),
            scope.index.key_bytes(),
            scope.letters.capacity() * std::mem::size_of::<usize>()
        );
        assert_eq!(scope.index.key_count(), 1_090_000, "{name}");
    }
    // One block of the batch's records' letters (review 4 of line XT item X7-2a-1, N3).
    assert_eq!(scopes.adding.letters.capacity(), 1_000_000);
}

// Review 3 of line XT item X7-2a-1, N3: of the ids `>q0` to `>q999999`, `q10000` to `q99999` are
// UniProt accessions (`[OPQ][0-9][A-Z0-9]{3}[0-9]`), each with one weak key (its accession's
// own kind of version, `kind_keys`) beside its own key; the others are local ids with their own
// key alone: 1,000,000 + 90,000 keys (`batch_count_scope_of_a_million_queries`).
#[test]
fn ids_of_q_numbers_have_one_key_or_two() {
    use super::{QueryScopeSpan, QueryScopes};
    for (number, keys) in [
        (0, 1),
        (9999, 1),
        (10000, 2),
        (99999, 2),
        (100000, 1),
        (999999, 1),
    ] {
        let records = parsed_records(format!(">q{number}\nMK\n").as_bytes());
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
        scopes.add_batch(&records, &[false], 0).unwrap();
        assert_eq!(scopes.adding.index.key_count(), keys, "q{number}");
    }
}

#[test]
fn a_refused_batch_gives_ncbis_set_up_error_or_the_refusal() {
    use super::{refused_batch_error, BatchSetUp, ScopeRefusal};
    // PSIBLAST's batch with a repeat read past its first record's end beside records of their
    // own stays refused (NCBI BLAST+ 2.17.0 crashes; line RG-KB item 7d).
    let refusal = || -> anyhow::Error {
        batch_refusal("PSIBLAST", &[b">q1\nMK\n>q2\nMKV\n>q1\nMKV\n"])
            .unwrap()
            .into()
    };
    let native = || -> anyhow::Error {
        crate::blastinput::app::engine_error("The average subject length is too short")
    };
    let is_refusal = |error: &anyhow::Error| ScopeRefusal::of(error).is_some();
    // With -export_search_strategy the refusal comes before the batch's request: no set-up.
    let error = refused_batch_error(refusal(), true, |_| panic!("no set-up")).unwrap_err();
    assert!(is_refusal(&error));
    // NCBI's error of the set-up of the first records, which get it.
    let error = refused_batch_error(refusal(), false, |first| {
        assert_eq!(first, [true, true, false]);
        BatchSetUp::Fails(native())
    })
    .unwrap_err();
    assert!(error.is::<crate::cli::NativeError>(), "{error}");
    // A set-up that passes, or an error that is not NCBI's: the refusal (no XML failure takes it).
    let setups: [fn() -> BatchSetUp; 3] = [
        || BatchSetUp::Searched,
        || BatchSetUp::Unknown,
        || BatchSetUp::Fails(anyhow::anyhow!("LOSAT's")),
    ];
    for setup in setups {
        let error = refused_batch_error(refusal(), false, |_| setup()).unwrap_err();
        assert!(is_refusal(&error));
    }
    // No record of the batch to set up (the repeat alone in its batch, read past its first
    // record's end: NCBI's psiblast crashes): the refusal without a set-up.
    let alone: anyhow::Error = batch_refusal("PSIBLAST", &[b">q1\nMK\n", b">q1\nMKV\n"])
        .unwrap()
        .into();
    assert!(is_refusal(
        &refused_batch_error(alone, false, |_| panic!("no set-up")).unwrap_err()
    ));
}

/// The refusal of the first batch of `batches` (each with its records that a range skips) that
/// has one, under the run's XML failure `failure` with `span` in `program`, as the readers that
/// read on past a refusal that the failure takes add them: whether the failure takes it (`None`:
/// no refusal), and the query whose batch fails (`QueryScopes::xml_failing_query`).
fn xml_refusal(
    program: &'static str,
    failure: Option<crate::report::blast_xml::matrix::XmlMatrixFailure>,
    span: super::QueryScopeSpan,
    batches: &[(&[u8], &[bool])],
) -> (Option<bool>, Option<super::XmlFailingQuery>) {
    use super::{QueryScopes, ScopeRefusal};
    let mut scopes = QueryScopes::new(span, program).with_xml_matrix_failure(failure);
    let mut first = 0;
    let mut taken = None;
    for &(fasta, skipped) in batches {
        let records = parsed_records(fasta);
        if let Err(error) = scopes.add_batch(&records, skipped, first) {
            let refusal = ScopeRefusal::of(&error).expect("a refusal");
            taken.get_or_insert(refusal.xml_takes());
            if !refusal.xml_takes() {
                break;
            }
        }
        first += skipped.iter().filter(|&&skipped| !skipped).count();
    }
    let at = failure.map(|failure| QueryScopes::xml_failing_query(Some(&scopes), failure));
    (taken, at)
}

/// Probe 2 of line RG-KB item 7 and its review (NCBI BLAST+ 2.17.0, `-parse_deflines -matrix
/// blosum62`): the refusal of a repeat gives way to the run's XML failure in every batch that
/// NCBI formats before the failure or fails in (`HeldIds::reaches`), wherever the repeat stands
/// in it; a batch after the failing one keeps the refusal (never
/// read by NCBI, whose failure comes first). The refusals are PSIBLAST's, of repeats one letter
/// longer than their earlier records (read past their end), which stay refused; BLASTP searches
/// such batches as NCBI searches them, the failure at the same query (line RG-KB item 7d).
#[test]
fn the_xml_matrix_failure_takes_a_refusal_in_every_batch_up_to_the_failing_one() {
    use super::QueryScopeSpan::{Batch, Run};
    use super::XmlFailingQuery;
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let psi = "PSIBLAST";
    let first = Some(XmlMatrixFailure::FirstQuery);
    let held = Some(XmlMatrixFailure::SecondQueryOrEnd);
    let at = |query| Some(XmlFailingQuery { query });
    let (one, two, three) = (&[false][..], &[false; 2][..], &[false; 3][..]);
    let dup: &[u8] = b">q1\nMKV\n>q1\nMKVL\n";
    let dup3: &[u8] = b">q1\nMKV\n>q2\nMKV\n>q1\nMKVL\n";
    let (q1, q2): (&[u8], &[u8]) = (b">q1\nMKV\n", b">q2\nMKV\n");
    let q1_long: &[u8] = b">q1\nMKVL\n";
    // FirstQuery: a repeat in the batch of the run's first searched query (`-db`: a scope per
    // batch; outfmt 5: one scope), not in a later batch (never read by NCBI).
    for span in [Batch, Run] {
        assert_eq!(xml_refusal(psi, first, span, &[(dup, two)]).0, Some(true));
        assert_eq!(
            xml_refusal(psi, first, span, &[(dup3, three)]).0,
            Some(true)
        );
    }
    assert_eq!(
        xml_refusal(psi, first, Run, &[(q1, one), (q1_long, one)]).0,
        Some(false)
    );
    // The first searched query is the run's, past the records that a range skips.
    let skipped_first: &[u8] = b">q0\nMKV\n>q1\nMKV\n>q1\nMKVL\n";
    let skips = &[true, false, false][..];
    assert_eq!(
        xml_refusal(psi, first, Run, &[(skipped_first, skips)]).0,
        Some(true)
    );
    // SecondQueryOrEnd (`-subject`: one scope): dup in one batch fails at the end; dup3 at q2.
    assert_eq!(
        xml_refusal(psi, held, Run, &[(dup, two)]),
        (Some(true), at(None))
    );
    assert_eq!(
        xml_refusal(psi, held, Run, &[(dup3, three)]),
        (Some(true), at(Some(1)))
    );
    // `q1 q1 q2`: the results of q1 are accumulated up to q2's batch.
    let dup_then: &[u8] = b">q1\nMKV\n>q1\nMKVL\n>q2\nMKV\n";
    let accumulated = xml_refusal(psi, held, Run, &[(dup_then, three)]);
    assert_eq!(accumulated, (Some(true), at(Some(2))));
    // A repeat after q2 in q2's batch.
    let after: &[u8] = b">q2\nMKV\n>q1\nMKVL\n";
    let later = xml_refusal(psi, held, Run, &[(q1, one), (after, two)]);
    assert_eq!(later, (Some(true), at(Some(1))));
    let repeat_of_second: &[u8] = b">q1\nMKV\n>q2\nMKV\n>q2\nMKVL\n";
    assert_eq!(
        xml_refusal(psi, held, Run, &[(repeat_of_second, three)]).0,
        Some(true)
    );
    // The first's id again in a later batch before q2 (probe 2's dup b1, the review's `short`,
    // `equal` and `mixed`): NCBI formats nothing of it before the failure.
    assert_eq!(
        xml_refusal(psi, held, Run, &[(q1, one), (q1_long, one)]),
        (Some(true), at(None))
    );
    let mixed2: &[u8] = b">q1\nMKVL\n>q3\nMK\n";
    let mixed = xml_refusal(psi, held, Run, &[(dup, two), (mixed2, two)]);
    assert_eq!(mixed, (Some(true), at(Some(3))));
    // Any repeat in a batch after q2's (dup3 b1, `q1 q2 | q1`): never read.
    let dup3_b1 = xml_refusal(psi, held, Run, &[(q1, one), (q2, one), (q1_long, one)]);
    assert_eq!(dup3_b1, (Some(false), at(Some(1))));
    let pair: &[u8] = b">q1\nMKV\n>q2\nMKV\n";
    assert_eq!(
        xml_refusal(psi, held, Run, &[(pair, two), (q1_long, one)]).0,
        Some(false)
    );
    // A repeat that a range skips is never set up, searched or formatted (review F3), and no
    // refusal (decision KB-B52-R1): the held report fails at the end, as with `q1` alone.
    assert_eq!(
        xml_refusal(psi, held, Run, &[(dup, &[false, true])]),
        (None, at(None))
    );
    assert_eq!(
        xml_refusal(psi, first, Run, &[(dup, &[false, true])]).0,
        None
    );
    assert_eq!(
        xml_refusal(psi, None, Run, &[(dup, two)]),
        (Some(false), None)
    );
    // No repeat: the held report fails with the second query of another Seq-id, as without the
    // scopes.
    assert_eq!(
        xml_refusal(psi, held, Run, &[(pair, two)]),
        (None, at(Some(1)))
    );
    // BLASTP searches the batches of those repeats, within their earlier records' letters or
    // past their end beside a record of its own (line RG-KB item 7d): no refusal, the failure at
    // the same query.
    let searched: [(&[(&[u8], &[bool])], Option<usize>); 6] = [
        (&[(dup, two)], None),
        (&[(dup3, three)], Some(1)),
        (&[(dup_then, three)], Some(2)),
        (&[(q1, one), (after, two)], Some(1)),
        (&[(q1, one), (q1, one)], None),
        (&[(dup, two), (mixed2, two)], Some(3)),
    ];
    for (batches, failing) in searched {
        assert_eq!(
            xml_refusal("BLASTP", held, Run, batches),
            (None, at(failing))
        );
    }
    // Alone in its batch and past its earlier record's end, NCBI's set-up of the batch fails
    // (`CSeqVector_CI: cannot locate segment at 3`, exit 3) before any formatting: the refusal,
    // which the failure does not take.
    assert_eq!(
        xml_refusal("BLASTP", held, Run, &[(q1, one), (q1_long, one)]),
        (Some(false), at(None))
    );
    let held = XmlMatrixFailure::SecondQueryOrEnd;
    assert_eq!(
        super::QueryScopes::xml_failing_query(None, held),
        XmlFailingQuery { query: Some(1) }
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2392
/// The held report's Seq-id is the best of the record's ids, matched as `CSeq_id::Match` matches
/// them (review F2 of line RG-KB item 7, probe `subset_empty`): `ref|NP_000001.1|` after
/// `emb|CAA00001.1|ref|NP_000001.1|` is a repeat in the scope and of another Seq-id (its best id),
/// so the held report fails at it, not at the next record.
#[test]
fn the_held_report_matches_the_queries_best_ids() {
    use super::QueryScopeSpan::Run;
    use super::XmlFailingQuery;
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let held = Some(XmlMatrixFailure::SecondQueryOrEnd);
    let at = |query| Some(XmlFailingQuery { query });
    let subset: &[u8] = b">emb|CAA00001.1|ref|NP_000001.1| a\nMKV\n>ref|NP_000001.1| b\nMKV\n";
    let records = parsed_records(subset);
    let best: Vec<String> = records
        .iter()
        .map(|record| {
            let mut label = Vec::new();
            crate::seqid::label::fasta(&record.believed().unwrap().best, &mut label);
            String::from_utf8(label).unwrap()
        })
        .collect();
    assert_eq!(best, ["emb|CAA00001.1|", "ref|NP_000001.1|"]);
    // The second within the first's letters is searched as NCBI searches it (line RG-KB item
    // 7d), and the held report fails at it all the same.
    let empty_after = [
        (subset, &[false; 2][..]),
        (b">q2\n".as_slice(), &[false][..]),
    ];
    assert_eq!(
        xml_refusal("BLASTP", held, Run, &empty_after),
        (None, at(Some(1)))
    );
    // PSIBLAST's refusal of a second read past the first's letters (NCBI BLAST+ 2.17.0 crashes),
    // which the failure takes.
    let longer: &[u8] = b">emb|CAA00001.1|ref|NP_000001.1| a\nMKV\n>ref|NP_000001.1| b\nMKVL\n";
    let empty_after = [
        (longer, &[false; 2][..]),
        (b">q2\n".as_slice(), &[false][..]),
    ];
    assert_eq!(
        xml_refusal("PSIBLAST", held, Run, &empty_after),
        (Some(true), at(Some(1)))
    );
    // An accession with and without its version match.
    let versions: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000001| b\nMKV\n>q2\nMKV\n";
    assert_eq!(
        xml_refusal("BLASTP", held, Run, &[(versions, &[false; 3])]).1,
        at(Some(2))
    );
}

/// Where the run stops (probe K/k4f, NCBI 2.17.0): the batch of the first searched query, or
/// of the second when the report is held (`-subject` 13-16: 3 batches of one query wrote
/// the requests of Query_1 and Query_2), or the end of a run of one query. With queries of one
/// Seq-id (probe 2 of line RG-KB item 7): the batch of the first query of another Seq-id, or the
/// end of a run without one.
#[test]
fn a_held_report_fails_with_the_second_query_or_at_the_end() {
    use super::{QueryScopes, XmlFailingQuery};
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let first = QueryScopes::xml_failing_query(None, XmlMatrixFailure::FirstQuery);
    let held = QueryScopes::xml_failing_query(None, XmlMatrixFailure::SecondQueryOrEnd);
    assert!(first.fails_in(0..1) && first.fails_in(0..3) && !first.fails_in(1..2));
    assert!(!held.fails_in(0..1) && held.fails_in(1..2) && held.fails_in(0..3));
    assert!(!held.fails_in(2..3) && !held.fails_in(1..1));
    assert!(held.fails_at_end(1) && !held.fails_at_end(0) && !held.fails_at_end(2));
    assert!(!first.fails_at_end(1) && !first.fails_at_end(0));
    assert_eq!((first.query(), held.query()), (Some(0), Some(1)));
    // `q1, q1, q2`: the third query's batch; `q1, q1`: the end, whatever was searched.
    let third = XmlFailingQuery { query: Some(2) };
    assert!(!third.fails_in(0..2) && third.fails_in(2..3) && third.fails_in(0..3));
    assert!(third.fails_at_end(2) && !third.fails_at_end(3));
    let end = XmlFailingQuery { query: None };
    assert!(!end.fails_in(0..3) && end.query().is_none());
    assert!(end.fails_at_end(1) && end.fails_at_end(3) && !end.fails_at_end(0));
}

/// A refused batch of repeats (review F1 of line RG-KB item 7): where the run's XML failure takes
/// its refusal, the program sets up the repeats within their earlier records' letters with their
/// own letters (`SetUpRead::InFirst`: NCBI's contexts of them have those lengths), whose
/// `Searched` gives way to the failure; where that set-up does not pass, NCBI's result would
/// depend on the earlier records' letters, and where every repeat has more letters than its
/// earlier record NCBI's set-up fails (`CSeqVector_CI: cannot locate segment`, probe `long_new`):
/// the refusal. The review's batches of repeats are searched as NCBI searches them where the set-up
/// passes (line RG-KB item 7d); PSIBLAST's batch with a repeat read past its earlier record's end
/// beside them stays refused.
#[test]
fn a_batch_of_repeats_is_set_up_with_their_contexts_in_their_earlier_records() {
    use super::{refused_batch_error, BatchSetUp, QueryScopeSpan, QueryScopes, ScopeRefusal};
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let refusal_of = |program: &'static str,
                      failure: Option<XmlMatrixFailure>,
                      batches: &[&[u8]]|
     -> anyhow::Error {
        let mut scopes =
            QueryScopes::new(QueryScopeSpan::Run, program).with_xml_matrix_failure(failure);
        let mut first = 0;
        for fasta in batches {
            let records = parsed_records(fasta);
            if let Err(error) = scopes.add_batch(&records, &vec![false; records.len()], first) {
                return error;
            }
            first += records.len();
        }
        panic!("no refusal")
    };
    let is_refusal = |error: &anyhow::Error| ScopeRefusal::of(error).is_some();
    let held = Some(XmlMatrixFailure::SecondQueryOrEnd);
    let native = || crate::blastinput::app::engine_error("The average subject length is too short");
    // The review's `short` and `equal`: the repeat in a batch of its own, within its earlier
    // record's letters, searched in them as NCBI searches it (line RG-KB item 7d).
    let short: [&[u8]; 2] = [b">q1\nMKVLA\n", b">q1\nMKV\n"];
    let equal: [&[u8]; 2] = [b">q1\nMKV\n", b">q1\nAKV\n"];
    assert_eq!(batch_repeats("BLASTP", &short), [repeat_of(1, None, 0, 5)]);
    assert_eq!(batch_repeats("BLASTP", &equal), [repeat_of(1, None, 0, 3)]);
    // PSIBLAST's: the same repeat beside one read past the earlier record's end (no own letters):
    // the refusal, whose set-up the run's XML failure takes.
    let short: [&[u8]; 2] = [b">q1\nMKVLA\n", b">q1\nMKV\n>q1\nMKVLAM\n"];
    let equal: [&[u8]; 2] = [b">q1\nMKV\n", b">q1\nAKV\n>q1\nAKVL\n"];
    for batches in [short, equal] {
        let searched = |records: &[bool]| {
            assert_eq!(records, [true, false]);
            BatchSetUp::Searched
        };
        refused_batch_error(refusal_of("PSIBLAST", held, &batches), false, searched).unwrap();
        for fails in [false, true] {
            let setup = |_: &[bool]| match fails {
                true => BatchSetUp::Fails(native()),
                false => BatchSetUp::Unknown,
            };
            let error = refused_batch_error(refusal_of("PSIBLAST", held, &batches), false, setup)
                .unwrap_err();
            assert!(is_refusal(&error), "{error}");
        }
        let no_set_up = |_: &[bool]| -> BatchSetUp { panic!("no set-up") };
        let error = refused_batch_error(refusal_of("PSIBLAST", held, &batches), true, no_set_up)
            .unwrap_err();
        assert!(is_refusal(&error));
        let error = refused_batch_error(refusal_of("PSIBLAST", None, &batches), false, no_set_up)
            .unwrap_err();
        assert!(is_refusal(&error));
    }
    // `long_new`: longer than the earlier record and alone in its batch: NCBI's `SetupQueries_OMF`
    // fails with `CSeqVector_CI: cannot locate segment at 2` (exit 3) regardless of XML matrix
    // failure, also under `-export_search_strategy`, after the batch's request, which holds the
    // repeat's view (`QueryScopes::view_failing_batch`).
    let long: [&[u8]; 2] = [b">q1\nMK\n", b">q1\nMKV\n"];
    let error = refused_batch_error(refusal_of("BLASTP", held, &long), false, |_| {
        panic!("no set-up")
    })
    .unwrap_err();
    let native_err = error.downcast_ref::<crate::cli::NativeError>().unwrap();
    assert_eq!(native_err.exit, 3);
    assert_eq!(
        native_err.message.as_slice(),
        format!(
            "{} Warning: CSeqVector_CI: cannot locate segment at 2 \n",
            crate::wording::ENGINE_ERROR
        )
        .as_bytes()
    );
    let error = refused_batch_error(refusal_of("BLASTP", None, &long), false, |_| {
        panic!("no set-up")
    })
    .unwrap_err();
    expect_native_error(&error, &past_first_failure(2));
    let error = refused_batch_error(refusal_of("BLASTP", held, &long), true, |_| {
        panic!("no set-up")
    })
    .unwrap_err();
    expect_native_error(&error, &past_first_failure(2));
    // `mixed`: a record of its own beside it: NCBI invalidates the repeat's context past the end
    // and searches the batch (line RG-KB item 7d); PSIBLAST's refusal is set up as in the first
    // batch.
    let mixed: [&[u8]; 2] = [b">q1\nMK\n", b">q1\nMKV\n>q3\nMK\n"];
    assert_eq!(
        batch_repeats("BLASTP", &mixed),
        [repeat_of(1, Some(2), 0, 2)]
    );
    let own = |records: &[bool]| {
        assert_eq!(records, [false, true]);
        BatchSetUp::Fails(native())
    };
    let error = refused_batch_error(refusal_of("PSIBLAST", held, &mixed), false, own).unwrap_err();
    assert!(error.is::<crate::cli::NativeError>(), "{error}");
}

/// A refusal that the run's XML failure takes is searched where the batch's set-up passes with a
/// valid context; elsewhere it stops the run as other refusals do (`refused_batch_error`,
/// `QueryBatches::resolve_refusals`). Its batches are PSIBLAST's, whose repeats read past their
/// earlier records' ends stay refused; BLASTP's are searched as NCBI searches them (line RG-KB
/// item 7d).
#[test]
fn a_refusal_that_the_xml_failure_takes_waits_for_the_set_up_of_its_batch() {
    use super::ScopeRefusal;
    use super::{refused_batch_error, BatchSetUp, QueryReading, QueryScopeSpan, QueryScopes};
    use crate::blastinput::seq_range::QueryInput;
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let taken = || -> anyhow::Error {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "PSIBLAST")
            .with_xml_matrix_failure(Some(XmlMatrixFailure::FirstQuery));
        let records = parsed_records(b">q1\nMK\n>q2\nMKV\n>q1\nMKV\n");
        scopes.add_batch(&records, &[false; 3], 0).unwrap_err()
    };
    let is_refusal = |error: &anyhow::Error| ScopeRefusal::of(error).is_some();
    let searched = |first: &[bool]| {
        assert_eq!(first, [true, true, false]);
        BatchSetUp::Searched
    };
    refused_batch_error(taken(), false, searched).unwrap();
    let error = refused_batch_error(taken(), true, |_| panic!("no set-up")).unwrap_err();
    assert!(is_refusal(&error));
    let error = refused_batch_error(taken(), false, |_| BatchSetUp::Unknown).unwrap_err();
    assert!(is_refusal(&error));
    let native = || crate::blastinput::app::engine_error("The average subject length is too short");
    let error = refused_batch_error(taken(), false, |_| BatchSetUp::Fails(native())).unwrap_err();
    assert!(error.is::<crate::cli::NativeError>(), "{error}");
    // Two batches of a scope each (`-db`, batches of 6 letters): the first's repeat waits for its
    // set-up, the second's (not the first searched query's) stops the reading.
    let read = |program: &'static str, fasta: &[u8]| {
        let records = parsed_records(fasta);
        let scopes = QueryScopes::new(QueryScopeSpan::Batch, program)
            .with_xml_matrix_failure(Some(XmlMatrixFailure::FirstQuery));
        super::read_query_batches(
            &records,
            &records,
            &QueryInput::whole(&records),
            QueryReading::Records,
            6,
            true,
            Some(scopes),
        )
    };
    // BLASTP's repeats within their earlier records' letters: both batches searched.
    let within = read("BLASTP", b">q1\nMKV\n>q1\nMKV\n>q2\nMKV\n>q2\nMKV\n");
    assert!(within.stop.is_none() && within.xml_refusals.is_empty());
    assert_eq!(within.starts, [(0, 0), (2, 2)]);
    let past: &[u8] = b">q1\nMKV\n>q1\nMKVL\n>q2\nMKV\n>q2\nMKVL\n";
    let mut batches = read("PSIBLAST", past);
    assert_eq!((batches.starts.len(), batches.xml_refusals.len()), (1, 1));
    assert!(batches.scope_refusal && batches.stop.is_some());
    let mut set_ups = Vec::new();
    batches.resolve_refusals(false, |start, _| {
        set_ups.push(start);
        BatchSetUp::Searched
    });
    assert_eq!(set_ups, [(0, 0), (2, 2)]);
    assert_eq!(batches.starts, [(0, 0)]);
    assert!(batches.scope_refusal && is_refusal(&batches.stop.as_ref().unwrap().1));
    // A first batch whose set-up does not pass: the run stops at it.
    let mut batches = read("PSIBLAST", past);
    batches.resolve_refusals(false, |_, _| BatchSetUp::Unknown);
    assert!(batches.starts.is_empty() && batches.xml_refusals.is_empty());
    assert_eq!((batches.input_done, batches.searched_done), (0, 0));
    assert!(batches.scope_refusal && is_refusal(&batches.stop.as_ref().unwrap().1));
    let mut batches = read("PSIBLAST", past);
    batches.resolve_refusals(false, |_, _| BatchSetUp::Fails(native()));
    assert!(batches.starts.is_empty() && !batches.scope_refusal);
    assert!(batches
        .stop
        .as_ref()
        .unwrap()
        .1
        .is::<crate::cli::NativeError>());
}

#[test]
fn a_call_gets_the_refusal_of_its_batch_where_it_adds_the_batch() {
    use super::{QueryScopeSpan, QueryScopes, ScopeRefusal};
    // A repeat read past its earlier record's end alone in its batch: NCBI's set-up fails.
    let refusal = batch_refusal("BLASTP", &[b">q1\nMK\n", b">q1\nMKV\n"]).unwrap();
    let records = parsed_records(b">q1\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_refusal(Some(refusal));
    let error = scopes.add_batch(&records, &[false], 0).unwrap_err();
    assert!(ScopeRefusal::of(&error).is_some());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_refusal(None);
    scopes.add_batch(&records, &[false], 0).unwrap();
}

// psiblast_app.cpp:468 and psiblast_aux_priv.cpp:636-649: a batch of one letter takes one
// query with letters and the queries without letters before it; `CPsiBlast` takes one query
// only (NCBI 2.17.0: `tk, empty, pol` stops with this error after tk's report; a last record
// without residues crashes it).
#[test]
fn a_psiblast_batch_holds_one_query() {
    use super::QueryReading;
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::blastinput::seq_range::QueryInput;
    let records = |lengths: &[usize]| -> Vec<FastaRecord> {
        lengths
            .iter()
            .enumerate()
            .map(|(i, &len)| FastaRecord::new(format!("q{i}"), b"", &vec![b'A'; len]))
            .collect()
    };
    let read = |records: &[FastaRecord]| {
        let input = QueryInput::whole(records);
        super::read_psiblast_query_batches(
            records,
            records,
            &input,
            QueryReading::Records,
            None,
            super::PsiblastPhi::None,
        )
    };
    let whole = records(&[4, 7, 3]);
    let batches = read(&whole);
    assert!(batches.stop.is_none());
    assert_eq!(batches.starts, vec![(0, 0), (1, 1), (2, 2)]);
    let joined = records(&[4, 0, 3]);
    let batches = read(&joined);
    assert_eq!(batches.starts, vec![(0, 0)]);
    assert_eq!((batches.input_done, batches.searched_done), (1, 1));
    let error = batches.stop.expect("two queries in one batch").1;
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("an NCBI error");
    assert_eq!(native.exit, 3);
    assert_eq!(
        native.message,
        b"LOSAT engine error: PSI-BLAST only accepts one protein sequence as query\n"
    );
    for lengths in [&[4, 0][..], &[0][..]] {
        let alone = records(lengths);
        let batches = read(&alone);
        let error = batches.stop.expect("a query without letters alone").1;
        assert!(error.downcast_ref::<crate::cli::NativeError>().is_none());
        assert!(error
            .to_string()
            .contains("a query without letters alone in its batch"));
        assert_eq!(batches.starts.len(), lengths.len() - 1);
    }
    // blastp's batches of the same records: the record without letters is searched with the
    // next one, without an error.
    let input = QueryInput::whole(&joined);
    let blastp = super::read_query_batches(
        &joined,
        &joined,
        &input,
        QueryReading::Records,
        1,
        true,
        None,
    );
    assert!(blastp.stop.is_none());
    assert_eq!(blastp.starts, vec![(0, 0), (1, 1)]);
}

// NCBI BLAST+ 2.17.0 (probe 5 of line RG-KB item 7d, `psiblast.sub.mE.b0.es`): the batch that
// `CPsiBlast` refuses (a record without letters and the next) joined NCBI's scope before its
// search strategy request, which holds the earlier record's Bioseq for the repeat of its ids: the
// repeat joins the scopes' (`repeat_views`), and the XML family's notes stay the batches' before.
#[test]
fn a_stopped_psiblast_batch_views_its_repeats() {
    use super::{QueryReading, QueryScopes, RepeatQuery};
    use crate::blastinput::seq_range::QueryInput;
    let records = parsed_records(b">q1 a\nMKVL\n>q5 e\n>q1 b\nMKVLMKVL\n");
    let input = QueryInput::whole(&records);
    let batches = super::read_psiblast_query_batches(
        &records,
        &records,
        &input,
        QueryReading::Records,
        Some(QueryScopes::new(super::QueryScopeSpan::Run, "PSIBLAST")),
        super::PsiblastPhi::None,
    );
    assert_eq!(batches.starts, vec![(0, 0)]);
    assert_eq!(batches.stop_batch, Some(1..3));
    let scopes = batches.query_scopes.as_ref();
    assert_eq!(
        QueryScopes::repeat(scopes, 2),
        Some(RepeatQuery {
            past_end: Some(4),
            first_input: 0,
            first_length: 4,
        })
    );
    assert_eq!(QueryScopes::repeat(scopes, 1), None);
    assert_eq!(QueryScopes::xml_show(scopes, 2), super::XmlShow::default());
}

// psiblast `-phi_pattern` with one round (CLocalBlast): a record without letters joins the next
// query's batch, and a last record without letters stops the run with blastp's error (NCBI 2.17.0
// `PS/tmp/rev8a/ncbi3/er.first.0`, rc 0, and `er.last.0`, `Sequence contains no data`, rc 3).
#[test]
fn a_phi_batch_holds_the_queries_without_letters_before_the_next() {
    use super::QueryReading;
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::blastinput::seq_range::QueryInput;
    let records = |lengths: &[usize]| -> Vec<FastaRecord> {
        lengths
            .iter()
            .enumerate()
            .map(|(i, &len)| FastaRecord::new(format!("q{i}"), b"", &vec![b'A'; len]))
            .collect()
    };
    let read = |records: &[FastaRecord]| {
        let input = QueryInput::whole(records);
        super::read_psiblast_query_batches(
            records,
            records,
            &input,
            QueryReading::Records,
            None,
            super::PsiblastPhi::Local,
        )
    };
    let joined = records(&[4, 0, 0, 3]);
    let batches = read(&joined);
    assert!(batches.stop.is_none());
    assert_eq!(batches.starts, vec![(0, 0), (1, 1)]);
    let last = records(&[4, 0]);
    let batches = read(&last);
    assert_eq!(batches.starts, vec![(0, 0)]);
    let error = batches.stop.expect("a last query without letters").1;
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("an NCBI error");
    assert_eq!(native.exit, 3);
    assert_eq!(
        native.message,
        b"LOSAT engine error: Warning: Sequence contains no data \n"
    );
}

#[test]
fn the_query_that_reaches_the_batch_size_stays_in_the_batch() {
    assert_eq!(next_query_batch_end(&[19_999, 2, 1], 0, 20_000), 2);
    assert_eq!(next_query_batch_end(&[19_999, 2, 1], 2, 20_000), 3);
}

// NCBI BLAST+ 2.17.0 with `BATCH_SIZE` set (env parity probe h_probe of 2026-11-12, cases
// `BATCH_SIZE.*`): `NStr::StringToInt` with flags 0 takes a sign and no spaces, and stops at
// the line and position of each error.
#[test]
fn batch_size_strings_are_read_as_ncbis_string_to_int() {
    use std::ffi::OsStr;
    for (text, value) in [
        ("100", 100),
        ("+5", 5),
        ("-1", -1),
        ("0", 0),
        ("007", 7),
        ("2147483647", i32::MAX),
        ("-2147483648", i32::MIN),
        // NCBI reads up to a NUL (a loop over the `char` at each `str[pos]`,
        // c++/src/corelib/ncbistr.cpp:841).
        ("12\u{0}x", 12),
    ] {
        assert_eq!(
            get_query_batch_size(Some(OsStr::new(text))),
            Ok(value),
            "{text:?}"
        );
    }
    for (text, line, pos) in [
        ("abc", 861, 0),
        ("", 861, 0),
        (" 5", 861, 0),
        ("5 ", 870, 1),
        ("1.5", 870, 1),
        ("5x", 870, 1),
        ("+", 861, 1),
        ("1,000", 870, 1),
        ("0x10", 870, 1),
        ("99999999999999999999", 852, 18),
        ("-99999999999999999999", 852, 19),
        ("2147483648", 640, 0),
        ("-2147483649", 640, 0),
        ("\u{0}12", 861, 0),
    ] {
        let error = get_query_batch_size(Some(OsStr::new(text))).unwrap_err();
        assert_eq!(error.site().line, line, "{text:?}");
        let what = String::from_utf8(error.what()).unwrap();
        assert!(
            what.ends_with(&format!("(position {pos})\n")),
            "{text:?}: {what}"
        );
    }
    assert_eq!(get_query_batch_size(None), Ok(0));
}

#[test]
fn a_negative_batch_size_is_a_huge_tseqpos() {
    assert_eq!(
        next_query_batch_end(&[3000, 1999, 2, 7], 0, -1i32 as u32),
        4
    );
    assert_eq!(next_query_batch_end(&[3000, 1999, 2, 7], 0, 1), 1);
}

#[test]
fn the_next_batch_takes_queries_until_the_batch_size_is_reached() {
    assert_eq!(next_query_batch_end(&[3000, 1999, 2, 7], 0, 5000), 3);
    assert_eq!(next_query_batch_end(&[3000, 1999, 2, 7], 3, 5000), 4);
    assert_eq!(next_query_batch_end(&[3000, 2000, 2], 0, 5000), 2);
}

// The values follow NCBI's CBatchSizeMixer (blast_app_util.cpp:65-81).
#[test]
fn the_mixer_is_ncbis() {
    let mut mixer = BatchSizeMixer::new(1_000_000 - 1000);
    assert_eq!(mixer.batch_size(None), 5000);
    // 4999 hits: ratio 1.0, 1e6 residues, above the maximum.
    assert_eq!(mixer.batch_size(Some(4999)), 999_000);
    // 999 hits in 999000 residues: ratio 0.001 (reset after the clamp), 1e9, clamped.
    assert_eq!(mixer.batch_size(Some(998)), 999_000);
    // 9999 hits in 5000 residues: ratio 2.0, 500000 residues.
    let mut mixer = BatchSizeMixer::new(4_999_000);
    mixer.batch_size(None);
    assert_eq!(mixer.batch_size(Some(9999)), 500_000);
    // Mixed: 0.3 * (20000 / 500000) + 0.7 * 2.0 = 1.412 -> 708215.
    assert_eq!(mixer.batch_size(Some(19_999)), 708_215);
    // No hits: 1e6 / (1 / 5000) overflows Int4, INT_MIN on x86-64, so the smallest batch.
    let mut mixer = BatchSizeMixer::new(999_000);
    mixer.batch_size(None);
    assert_eq!(mixer.batch_size(Some(0)), 100);
    // A large subject set raises the target and the first batch, within the maximum.
    let mut mixer = BatchSizeMixer::new(4_999_000);
    mixer.set_target_hits(3_000_000_000_i64.min(i64::from(i32::MAX)) as i32);
    assert_eq!(mixer.batch_size(None), 4_999_000);
    let mut mixer = BatchSizeMixer::new(999_000);
    mixer.set_target_hits(60_000_000);
    assert_eq!(mixer.batch_size(None), 300_000);
}

/// `QueryScopes::xml_show` of every query of `fasta`, added in batches of `batch` records to the
/// scopes of `span`, as (label, joins_held), and `held_start_of` of the whole run.
fn xml_shows(
    span: super::QueryScopeSpan,
    fasta: &[u8],
    batch: usize,
) -> (Vec<(Option<usize>, bool)>, usize) {
    let records = parsed_records(fasta);
    let mut scopes = super::QueryScopes::new(span, "BLASTP");
    for (n, chunk) in records.chunks(batch).enumerate() {
        scopes
            .add_batch(chunk, &vec![false; chunk.len()], n * batch)
            .unwrap();
    }
    let shows = (0..records.len())
        .map(|query| {
            let show = super::QueryScopes::xml_show(Some(&scopes), query);
            (show.label, show.joins_held)
        })
        .collect();
    let start = super::held_start_of(Some(scopes.numbered_from(0)), records.len());
    (shows, start)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2413
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:713-719
/// Probes of line RG-KB item 7c (NCBI BLAST+ 2.17.0, `-parse_deflines`, blastp, tblastn, blastx and
/// tblastx alike): a result shows the first query of its batch whose best Seq-id matches its own,
/// with `-db` and `-subject`, in every XML family format; with `-subject` the XML2 and JSON
/// documents join every result whose Seq-id matches that of the held report's first, across
/// batches too (`BATCH_SIZE` 1), and a result of another Seq-id leads the next report.
#[test]
fn xml_results_show_and_join_the_queries_whose_seq_ids_match() {
    use super::QueryScopeSpan::{Batch, Run};
    const NO: (Option<usize>, bool) = (None, false);
    let vpair: &[u8] = b">ref|NP_000001.1| first\nMKV\n>ref|NP_000001| second\nMKVL\n";
    for span in [Run, Batch] {
        assert_eq!(xml_shows(span, vpair, 2), (vec![NO, (Some(0), true)], 0));
        // Batches of one record: the label is the batch's own, the report is still joined.
        assert_eq!(xml_shows(span, vpair, 1), (vec![NO, (None, true)], 0));
    }
    // Both orders, PDB chains, accession case with a version, GenBank and EMBL.
    for pair in [
        &b">ref|NP_000001| second\nMKVL\n>ref|NP_000001.1| first\nMKV\n"[..],
        b">pdb|1ABC|A first\nMKV\n>pdb|1ABC| second\nMKVL\n",
        b">ref|NP_000001.1| first\nMKV\n>ref|np_000001| second\nMKVL\n",
        b">gb|AAB00001.1| first\nMKV\n>emb|AAB00001| second\nMKVL\n",
    ] {
        assert_eq!(xml_shows(Run, pair, 2), (vec![NO, (Some(0), true)], 0));
    }
    // Three records: the third, of another Seq-id, leads the last report (`vpair3a`); one of the
    // first's after another's shows the first and leads a report of its own (`vpair3b`).
    let vpair3a: &[u8] =
        b">ref|NP_000001.1| first\nMKV\n>ref|NP_000001| second\nMKVL\n>ref|NP_000002.1| third\nMKV\n";
    assert_eq!(
        xml_shows(Run, vpair3a, 3),
        (vec![NO, (Some(0), true), NO], 2)
    );
    assert_eq!(xml_shows(Run, vpair3a, 1), (vec![NO, (None, true), NO], 2));
    let vpair3b: &[u8] =
        b">ref|NP_000001.1| first\nMKV\n>ref|NP_000002.1| third\nMKV\n>ref|NP_000001| second\nMKVL\n";
    assert_eq!(
        xml_shows(Run, vpair3b, 3),
        (vec![NO, NO, (Some(0), false)], 2)
    );
    assert_eq!(xml_shows(Run, vpair3b, 1), (vec![NO, NO, NO], 2));
    // The third matches the second, not the first (`vpair3c`): it shows the second, the first
    // query of its batch that it matches, and leads a report of its own.
    let vpair3c: &[u8] =
        b">ref|NP_000001.1| first\nMKV\n>ref|NP_000001| second\nMKVL\n>ref|NP_000001.2| third\nMKV\n";
    for span in [Run, Batch] {
        assert_eq!(
            xml_shows(span, vpair3c, 3),
            (vec![NO, (Some(0), true), (Some(1), false)], 2)
        );
        assert_eq!(xml_shows(span, vpair3c, 1), (vec![NO, (None, true), NO], 2));
    }
    // A shown query keeps its own names, the second of `vpair3c` too when the third is written
    // (NCBI: `Iteration_query-def` `second`); when a stopping run drops the third (`reports = 2`),
    // or when a second query joins across batches under `-subject` XML2/JSON (`holds_back = true`),
    // its names are unshown.
    let unshown = |fasta: &[u8], batch: usize, reports: usize, holds_back: bool| {
        let records = parsed_records(fasta);
        let mut scopes = super::QueryScopes::new(Run, "BLASTP");
        for (n, chunk) in records.chunks(batch).enumerate() {
            scopes
                .add_batch(chunk, &vec![false; chunk.len()], n * batch)
                .unwrap();
        }
        let call = Some(scopes.numbered_from(0));
        (0..reports)
            .map(|query| super::names_unshown_in(call, reports, holds_back, query))
            .collect::<Vec<_>>()
    };
    assert_eq!(unshown(vpair3c, 3, 3, false), [false, false, true]);
    assert_eq!(unshown(vpair3c, 3, 3, true), [false, false, true]);
    assert_eq!(unshown(vpair3c, 3, 2, true), [false, true]);
    assert_eq!(unshown(vpair3a, 3, 3, false), [false, true, false]);
    assert_eq!(unshown(vpair, 1, 2, true), [false, true]);
    assert_eq!(unshown(vpair, 1, 2, false), [false, false]);
    // Cross-batch join where a third query in the second batch labels itself with the second:
    // the second is shown when the third is written, unshown when the third is held unwritten.
    let records = parsed_records(vpair3c);
    let mut split = super::QueryScopes::new(Run, "BLASTP");
    split.add_batch(&records[..1], &[false], 0).unwrap();
    split.add_batch(&records[1..], &[false, false], 1).unwrap();
    let call = Some(split.numbered_from(0));
    assert!(!super::names_unshown_in(call, 3, true, 1));
    assert!(super::names_unshown_in(call, 2, true, 1));
    // A call that starts at a later batch numbers the label and the held report's start as it
    // numbers its queries.
    let later: &[u8] = b">ref|NP_000002.1| a\nMKV\n>ref|NP_000003.1| b\nMKV\n\
        >ref|NP_000001.1| c\nMKV\n>ref|NP_000001| d\nMKVL\n";
    let records = parsed_records(later);
    let mut scopes = super::QueryScopes::new(Run, "BLASTP");
    scopes.add_batch(&records[..2], &[false; 2], 0).unwrap();
    scopes.add_batch(&records[2..], &[false; 2], 2).unwrap();
    let call = scopes.numbered_from(2);
    let show = call.xml_show(1);
    assert_eq!(
        (show.label, show.before, show.joins_held),
        (Some(0), None, true)
    );
    assert_eq!(super::xml_shown_of(Some(call), 1), 0);
    assert_eq!(super::xml_shown_of(Some(call), 0), 0);
    // A call of part of the batch (psiblast's and deltablast's rounds, one query per call) does
    // not hold the label: the result shows the run's query (`XmlShow::before`; NCBI BLAST+ 2.17.0,
    // probe 5 of line RG-KB item 7d and line DBID U1d: deltablast `-num_iterations 1 -outfmt 5`),
    // and its own names are unshown.
    let part = scopes.numbered_from(3);
    let part_show = part.xml_show(0);
    assert_eq!(
        (part_show.label, part_show.before, part_show.joins_held),
        (None, Some(2), true)
    );
    let shown = super::xml_shown_record(Some(part), 0, &records[3..], Some(&records));
    assert!(shown.is_some_and(|record| std::ptr::eq(record, &records[2])));
    assert!(super::xml_shown_record(Some(part), 0, &records[3..], None).is_none());
    assert!(super::names_unshown_in(Some(part), 1, false, 0));
    // The held report of a call that starts at the run's query 1 reaches d (the call's 2) and its
    // join c (the call's 1), which does not join the report before it: the call's 1, where the
    // numbering from the call's start would read the run's 2 (c, joining nothing) and give 2.
    assert_eq!(super::held_start_of(Some(scopes.numbered_from(1)), 3), 1);
    assert_eq!(super::xml_shown_of(None, 3), 3);
    assert_eq!(super::held_start_of(Some(call), 2), 0);
    assert_eq!(super::held_start_of(Some(scopes.numbered_from(0)), 4), 2);
    assert_eq!(super::held_start_of(None, 4), 3);
    assert_eq!(super::xml_show_of(None, 3), super::XmlShow::default());
    // The pairs that the scope holds as one sequence: NCBI searches the first record's letters
    // for the second (accession, `gnl` and `lcl` case, GenBank and EMBL of one version), whose
    // read passes their end; searched as NCBI searches them (line RG-KB item 7d), PSIBLAST's
    // staying refused.
    for pair in [
        &b">ref|NP_000001.1| first\nMKV\n>ref|np_000001.1| second\nMKVL\n"[..],
        b">gnl|db|tag1 first\nMKV\n>gnl|DB|TAG1 second\nMKVL\n",
        b">lcl|q1 first\nMKV\n>lcl|Q1 second\nMKVL\n",
        b">gb|AAB00001.1| first\nMKV\n>emb|AAB00001.1| second\nMKVL\n",
    ] {
        let records = parsed_records(pair);
        let mut scopes = super::QueryScopes::new(Run, "BLASTP");
        scopes.add_batch(&records, &[false; 2], 0).unwrap();
        assert_eq!(
            super::QueryScopes::repeat(Some(&scopes), 1),
            Some(repeat_of(1, Some(3), 0, 3).1)
        );
        let mut scopes = super::QueryScopes::new(Run, "PSIBLAST");
        assert!(scopes.add_batch(&records, &[false; 2], 0).is_err());
    }
}

/// Of the ids with an accession, only one with and without its version, in any case, or a PDB molecule with and
/// without its chain may be an earlier id of the scope in another form
/// (`QueryScope::add_other_form`): two chains of one molecule, two versions or two accessions
/// never are, nor ids of a scope that has none of the other form; and a name without an accession of
/// another type or release (`relation::name_alone_form`). The add after a refusal
/// (`add_after_refusal`) tells another form as `add` does.
#[test]
fn only_another_form_of_a_scope_s_id_may_match_it() {
    let fasta: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000002.1| b\nMKV\n>ref|np_000001| c\nMKV\n>pdb|1ABC|A d\nMKV\n>pdb|1ABC|B e\nMKV\n>pdb|1ABC| f\nMKV\n>ref|NP_000002.2| g\nMKV\n>h x\nMKV\n";
    let records = parsed_records(fasta);
    let ids = |n: usize| &records[n].believed().unwrap().ids;
    let mut scope = super::QueryScope::default();
    let others: Vec<bool> = (0..records.len())
        .map(|n| scope.add(ids(n), (n, 3), "BLASTP", "BLASTP").unwrap())
        .collect();
    assert_eq!(
        others,
        [false, false, true, false, false, true, false, false]
    );
    // A name without an accession, in two handles.
    let names = parsed_records(
        b">gb||NMX a\nMKV\n>gb||NMY b\nMKV\n>emb||NMY c\nMKV\n>emb||NMZ d\nMKV\n>sp||NMZ e\nMKV\n>tr||NMZ f\nMKV\n>gb||NMA g\nMKV\n",
    );
    let mut scope = super::QueryScope::default();
    let others: Vec<bool> = (names.iter().enumerate())
        .map(|(n, name)| {
            let ids = &name.believed().unwrap().ids;
            scope.add(ids, (n, 3), "BLASTP", "BLASTP").unwrap()
        })
        .collect();
    assert_eq!(others, [false, false, true, false, true, true, false]);
    let mut first = super::QueryScope::default();
    assert!(!first.add(ids(2), (0, 3), "BLASTP", "BLASTP").unwrap());
    let mut first = super::QueryScope::default();
    first.add(ids(0), (0, 3), "BLASTP", "BLASTP").unwrap();
    assert!(first.add_after_refusal(ids(2), (1, 3)));
}

/// A run whose queries' Seq-ids all differ keeps nothing per query for the XML family formats
/// (`HeldIds`): no label and no join, and the second query is NCBI's `F`.
#[test]
fn queries_of_different_seq_ids_keep_no_xml_lists() {
    use super::QueryScopeSpan::{Batch, Run};
    let fasta: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000002.1| b\nMKV\n>c x\nMKV\n>pdb|1ABC|A d\nMKV\n>pdb|1ABC|B e\nMKV\n";
    let records = parsed_records(fasta);
    for (span, batch) in [(Run, 5), (Run, 1), (Batch, 2)] {
        let mut scopes = super::QueryScopes::new(span, "BLASTP");
        for (n, chunk) in records.chunks(batch).enumerate() {
            scopes
                .add_batch(chunk, &vec![false; chunk.len()], n * batch)
                .unwrap();
        }
        assert!(scopes.held.joins.is_empty() && scopes.held.labels.is_empty());
        assert_eq!(scopes.held.second, Some(1));
        assert_eq!(xml_shows(span, fasta, batch).1, 4);
    }
}

/// `SetupQueries_OMF` failures on refused batches (`PastFirst` / `Empty` / `< 3` nt in translated
/// queries) emit NCBI's exit-3 `CSeqVector_CI` / `Sequence contains no data` message across
/// programs, `-query_loc` and `-strand minus`, while `PSIBLAST` batches stay refused (line RG-KB
/// item 7b); batches whose set-up passes, mixed `BLASTN` batches without DUST among them, are
/// searched as NCBI searches them (line RG-KB item 7d).
#[test]
fn setup_queries_omf_failures_match_ncbi_across_ranges_strands_and_programs() {
    use super::{
        refused_batch_error, BatchSetUp, QueryMasks, QueryScopeSpan, QueryScopes, ScopeRefusal,
    };
    use crate::blastinput::seq_range::{record_interval, RecordInterval, SequenceRange};
    use crate::wording::ENGINE_ERROR;

    // The batches `batches` added to one scope of the run: the refusal, or the repeats recorded.
    let add_masked = |program: &'static str,
                      range: Option<SequenceRange>,
                      minus: bool,
                      masks: QueryMasks,
                      batches: &[&[u8]]|
     -> anyhow::Result<Vec<(usize, super::RepeatQuery)>> {
        use crate::algorithm::blastn::args::QueryStrand;
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program)
            .with_query_range(range)
            .with_strand(if minus {
                QueryStrand::Minus
            } else {
                QueryStrand::Both
            })
            .with_query_masks(masks);
        let mut first = 0;
        for fasta in batches {
            let records = parsed_records(fasta);
            let skipped: Vec<bool> = records
                .iter()
                .map(|r| {
                    range.is_some_and(|qr| {
                        record_interval(&qr, r.seq().len()) == RecordInterval::PastEnd
                    })
                })
                .collect();
            scopes.add_batch(&records, &skipped, first)?;
            first += skipped.iter().filter(|&&s| !s).count();
        }
        Ok(QueryScopes::repeats_in(Some(&scopes), 0..first).to_vec())
    };
    let run_masked = |program: &'static str,
                      range: Option<SequenceRange>,
                      minus: bool,
                      masks: QueryMasks,
                      batches: &[&[u8]]| {
        add_masked(program, range, minus, masks, batches).expect_err("a refusal")
    };
    let run =
        |program: &'static str, range: Option<SequenceRange>, minus: bool, batches: &[&[u8]]| {
            run_masked(program, range, minus, QueryMasks::None, batches)
        };

    let expect_native = |err: anyhow::Error, expected: &str| {
        let native = err
            .downcast_ref::<crate::cli::NativeError>()
            .unwrap_or_else(|| panic!("expected NativeError, got: {err}"));
        assert_eq!(native.exit, 3);
        assert_eq!(native.message.as_slice(), expected.as_bytes());
    };

    // `-query_loc`: mid-range (earlier record length minus range start), past-end (0), exact-end
    // (`Sequence contains no data`), and in-bounds (`InFirst`: searched in the earlier record's
    // letters as NCBI searches it, line RG-KB item 7d).
    let range_11_50 = Some(SequenceRange { from: 10, to: 49 });
    // The second `q1` has 70 letters, longer than the first's 60: the read of its interval
    // ends at 50, within the first's letters, and the whole record would pass their end at 60.
    let first: &[u8] = b">q1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n";
    let longer = [b">q1\n" as &[u8], &[b'A'; 70], b"\n"].concat();
    assert_eq!(
        add_masked(
            "BLASTP",
            range_11_50,
            false,
            QueryMasks::None,
            &[first, &longer]
        )
        .unwrap(),
        [repeat_of(1, None, 0, 60)]
    );
    // Without the range the whole record passes the first's end at 60: NCBI's set-up fails.
    let err = refused_batch_error(run("BLASTP", None, false, &[first, &longer]), false, |_| {
        panic!("no set-up")
    })
    .unwrap_err();
    expect_native(
        err,
        &format!("{ENGINE_ERROR} Warning: CSeqVector_CI: cannot locate segment at 60 \n"),
    );
    let err = refused_batch_error(
        run(
            "BLASTP",
            range_11_50,
            false,
            &[
                b">q1\nAAAAAAAAAAAAAAAAAAAA\n",
                b">q1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n",
            ],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(
        err,
        &format!("{ENGINE_ERROR} Warning: CSeqVector_CI: cannot locate segment at 10 \n"),
    );

    let err = refused_batch_error(
        run(
            "BLASTX",
            Some(SequenceRange { from: 14, to: 49 }),
            false,
            &[
                b">q1\nACGTACGTAC\n",
                b">q1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n",
            ],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(
        err,
        &format!("{ENGINE_ERROR} Warning: CSeqVector_CI: cannot locate segment at 0 \n"),
    );

    // `-strand minus` locates the reverse end first, failing at position 0.
    let err = refused_batch_error(
        run(
            "BLASTX",
            None,
            true,
            &[b">q1\nACGTACGTAC\n", b">q1\nACGTACGTACGTACGTACGT\n"],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(
        err,
        &format!("{ENGINE_ERROR} Warning: CSeqVector_CI: cannot locate segment at 0 \n"),
    );

    // Multiple failing records (Empty + PastFirst + translated `< 3` nt).
    let err = refused_batch_error(
        run(
            "TBLASTX",
            None,
            false,
            &[
                b">q1\nACGTAC\n>q2\nACG\n",
                b">q3\n\n>q1\nACGTACGTAC\n>q4\nAT\n>q2\nACGTAC\n",
            ],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(
        err,
        &format!(
            "{ENGINE_ERROR} Warning: Sequence contains no data \
             Warning: CSeqVector_CI: cannot locate segment at 6 \
             Warning: CSeqVector_CI: cannot locate segment at 3 \n"
        ),
    );

    // `BLASTN` without filtering of the letters (`-dust no`): each record's own message, and a
    // record of its own beside a repeat past its earlier record keeps a valid context (NCBI then
    // searches the batch with a warning, as LOSAT does: line RG-KB item 7d).
    let err = refused_batch_error(
        run(
            "BLASTN",
            None,
            false,
            &[
                b">q1\nACGTAC\n>q2\nACGTACGT\n",
                b">q1\nACGTACGTAC\n>q2\nACGTACGTACGT\n",
            ],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(
        err,
        &format!(
            "{ENGINE_ERROR} Warning: CSeqVector_CI: cannot locate segment at 6 \
             Warning: CSeqVector_CI: cannot locate segment at 8 \n"
        ),
    );
    let mixed: [&[u8]; 2] = [b">q1\nACGTAC\n", b">q1\nACGTACGTAC\n>q2\nACGTACGTAC\n"];
    assert_eq!(
        add_masked("BLASTN", None, false, QueryMasks::None, &mixed).unwrap(),
        [repeat_of(1, Some(6), 0, 6)]
    );
    // With DUST (NCBI BLAST+ 2.17.0, probe 1 of line RG-KB item 7b): the masks of the batch fail
    // at its first record past its earlier record's end, for every searched record of the batch,
    // also beside a record of its own and one without letters.
    let err = refused_batch_error(
        run_masked(
            "BLASTN",
            None,
            false,
            QueryMasks::Reads {
                then_repeats: false,
            },
            &[
                b">q1\nACGTAC\n>q2\nACGTACGT\n",
                b">q1\nACGTACGTAC\n>q2\nACGTACGTACGT\n",
            ],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    let twice = format!(
        "{ENGINE_ERROR} Warning: CSeqVector_CI: cannot locate segment at 6 \
         Warning: CSeqVector_CI: cannot locate segment at 6 \n"
    );
    expect_native(err, &twice);
    let err = refused_batch_error(
        run_masked(
            "BLASTN",
            None,
            false,
            QueryMasks::Reads {
                then_repeats: false,
            },
            &mixed,
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(err, &twice);
    let err = refused_batch_error(
        run_masked(
            "BLASTN",
            None,
            false,
            QueryMasks::Reads {
                then_repeats: false,
            },
            &[b">q1\nACGTAC\n", b">q3\n\n>q1\nACGTACGTAC\n"],
        ),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    expect_native(err, &twice);
    // Repeat filtering without DUST (NCBI BLAST+ 2.17.0, probe 2 of line RG-KB item 7b): its
    // search's set-up of the batch fails with each record's own message, and that failure is the
    // message of every searched record; where it passes, the batch is set up as without filtering
    // (`mixed`: searched as NCBI searches it, line RG-KB item 7d).
    let both: [&[u8]; 2] = [
        b">q1\nACGTAC\n>q2\nACGTACGT\n",
        b">q1\nACGTACGTAC\n>q2\nACGTACGTACGT\n",
    ];
    let pair = "Warning: CSeqVector_CI: cannot locate segment at 6 \
                Warning: CSeqVector_CI: cannot locate segment at 8 ";
    let err = refused_batch_error(
        run_masked("BLASTN", None, false, QueryMasks::Repeats, &both),
        false,
        |_| panic!("no set-up"),
    )
    .unwrap_err();
    // `pair` ends with its last message's space, and each record's message adds one after it
    // (two spaces in all, as in NCBI's bytes of strategy row `blastn.sub.pd.pastfirst.dnfd.b2.f6`).
    expect_native(
        err,
        &format!("{ENGINE_ERROR} Warning: {pair} Warning: {pair} \n"),
    );
    assert_eq!(
        add_masked("BLASTN", None, false, QueryMasks::Repeats, &mixed).unwrap(),
        [repeat_of(1, Some(6), 0, 6)]
    );
    // DUST, then repeat filtering (NCBI BLAST+ 2.17.0, probe 3 of line RG-KB item 7b,
    // `blastn.sub.pfE.fd.f6`): a batch that DUST passes (no record past its earlier record's end)
    // fails the repeat search where every searched record is empty, each record's message the
    // search's; without repeat filtering, each record's own message.
    let empty: [&[u8]; 2] = [b">q1\nACGTAC\n", b">q1\n\n>q3\n\n"];
    let no_data = "Warning: Sequence contains no data Warning: Sequence contains no data ";
    for (then_repeats, expected) in [
        (
            true,
            format!("{ENGINE_ERROR} Warning: {no_data} Warning: {no_data} \n"),
        ),
        (false, format!("{ENGINE_ERROR} {no_data}\n")),
    ] {
        let err = refused_batch_error(
            run_masked(
                "BLASTN",
                None,
                false,
                QueryMasks::Reads { then_repeats },
                &empty,
            ),
            false,
            |_| panic!("no set-up"),
        )
        .unwrap_err();
        expect_native(err, &expected);
    }
    assert_eq!(
        QueryMasks::of_blastn(true, true, false),
        QueryMasks::Reads { then_repeats: true }
    );
    assert_eq!(
        QueryMasks::of_blastn(true, false, true),
        QueryMasks::Reads {
            then_repeats: false
        }
    );
    assert_eq!(
        QueryMasks::of_blastn(false, false, true),
        QueryMasks::Reads {
            then_repeats: false
        }
    );
    assert_eq!(
        QueryMasks::of_blastn(false, true, false),
        QueryMasks::Repeats
    );
    assert_eq!(QueryMasks::of_blastn(false, false, false), QueryMasks::None);

    // `PSIBLAST` crashes in NCBI 2.17.0 on `PastFirst`: it stays refused. `DELTABLAST`'s domain
    // search fails with `SetupQueries_OMF`'s message (probe 5 of line RG-KB item 7d).
    let past_first = || -> [&[u8]; 2] { [b">q1\nMK\n", b">q1\nMKV\n"] };
    let err = refused_batch_error(run("PSIBLAST", None, false, &past_first()), false, |_| {
        panic!("no set-up")
    })
    .unwrap_err();
    assert!(ScopeRefusal::of(&err).is_some(), "{err}");
    let err = refused_batch_error(run("DELTABLAST", None, false, &past_first()), false, |_| {
        panic!("no set-up")
    })
    .unwrap_err();
    expect_native_error(&err, &past_first_failure(2));

    // `BatchSetUp::NoValidContext` (review 2 B1/B2): proceeds under XML matrix failure only when
    // `subjects_pass` is true. BLASTP's batches of B1/B2 are searched as NCBI searches them (line
    // RG-KB item 7d); PSIBLAST's with a repeat read past its earlier record's end beside them stay
    // refused.
    use crate::report::blast_xml::matrix::XmlMatrixFailure;
    let xml_refusal = |program: &'static str, batches: &[&[u8]]| -> anyhow::Error {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program)
            .with_xml_matrix_failure(Some(XmlMatrixFailure::SecondQueryOrEnd));
        let mut first = 0;
        for fasta in batches {
            let records = parsed_records(fasta);
            if let Err(error) = scopes.add_batch(&records, &vec![false; records.len()], first) {
                return error;
            }
            first += records.len();
        }
        panic!("no refusal")
    };
    // B2 (`Own` has no valid KA context):
    let b2: [&[u8]; 1] = [b">q1\nXXXXXX\n>q1\nMKVLAA\n"];
    assert_eq!(batch_repeats("BLASTP", &b2), [repeat_of(1, None, 0, 6)]);
    let b2: [&[u8]; 1] = [b">q1\nXXXXXX\n>q1\nMKVLAAM\n"];
    refused_batch_error(xml_refusal("PSIBLAST", &b2), false, |_| {
        BatchSetUp::NoValidContext {
            subjects_pass: true,
        }
    })
    .unwrap();
    let err = refused_batch_error(xml_refusal("PSIBLAST", &b2), false, |_| {
        BatchSetUp::NoValidContext {
            subjects_pass: false,
        }
    })
    .unwrap_err();
    assert!(ScopeRefusal::of(&err).is_some(), "{err}");

    // B1 (`InFirst` repeat alone in later batch has no valid KA context):
    let b1: [&[u8]; 2] = [b">q1\nMKVLAA\n", b">q1\nXXXXXX\n"];
    assert_eq!(batch_repeats("BLASTP", &b1), [repeat_of(1, None, 0, 6)]);
    let b1: [&[u8]; 2] = [b">q1\nMKVLAA\n", b">q1\nXXXXXX\n>q1\nXXXXXXX\n"];
    refused_batch_error(xml_refusal("PSIBLAST", &b1), false, |_| {
        BatchSetUp::NoValidContext {
            subjects_pass: true,
        }
    })
    .unwrap();
    let err = refused_batch_error(xml_refusal("PSIBLAST", &b1), false, |_| {
        BatchSetUp::NoValidContext {
            subjects_pass: false,
        }
    })
    .unwrap_err();
    assert!(ScopeRefusal::of(&err).is_some(), "{err}");
}

/// The scope of a run (`QueryScopeSpan::Run`) with the batches of `batches` (FASTA text, each a
/// batch; the searched queries numbered in order) added, with the keys of each batch
/// (`with_batch_keys(keys)`). Every batch is added without a refusal.
fn run_scopes_of_batches(batches: &[&[u8]], keys: bool) -> super::QueryScopes {
    use super::{QueryScopeSpan, QueryScopes};
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_keys(keys);
    let mut first = 0;
    for batch in batches {
        let records = parsed_records(batch);
        scopes
            .add_batch(&records, &vec![false; records.len()], first)
            .unwrap();
        first += records.len();
    }
    scopes
}

/// The keys of a reported `pir|KCPIR7|`, which find `pir||KCPIR7` and `gb||KCPIR7` (not
/// `sp||KCPIR7`) weakly (`a_batch_scope_keeps_the_keys_that_a_weak_id_finds`).
fn weak_pir_keys() -> crate::seqid::relation::ReportedKeys {
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let pir = ParsedSeqId::Pir(TextseqId {
        name: None,
        accession: Some(b"KCPIR7".to_vec()),
        release: None,
        version: None,
    });
    let mut weak = Vec::new();
    crate::seqid::id_scope::weak_keys(&pir, &mut weak);
    crate::seqid::relation::ReportedKeys {
        weak,
        ..crate::seqid::relation::ReportedKeys::default()
    }
}

// blast_format.cpp:2376-2394 (review 32 of line RG item X7-2c, R32a): NCBI's formatter of outfmt
// 13 to 16 empties its scope after each batch, so a run's scope with the batch keys finds an id
// by the records of the query's own batch alone; the run's scope (`of_query`) finds both.
#[test]
fn a_batch_of_a_run_scope_finds_the_ids_of_its_own_records_only() {
    use crate::seqid::relation::Found;
    let scopes = run_scopes_of_batches(&[b">a x\nAC\n>b x\nAC\n", b">c x\nAC\n>d x\nAC\n"], true);
    let unnumbered = Some(Found::Unnumbered { weak: false });
    // A query of the second batch: `c` and `d` are found, `a` and `b` are not.
    assert_eq!(scopes.of_query_batch(3).found(&local_keys("c")), unnumbered);
    assert_eq!(scopes.of_query_batch(3).found(&local_keys("d")), unnumbered);
    assert_eq!(scopes.of_query_batch(3).found(&local_keys("a")), None);
    assert_eq!(scopes.of_query_batch(3).found(&local_keys("b")), None);
    // A query of the first batch: the other way round.
    assert_eq!(scopes.of_query_batch(0).found(&local_keys("a")), unnumbered);
    assert_eq!(scopes.of_query_batch(0).found(&local_keys("c")), None);
    // The run's scope of the same query finds the ids of both batches, by their numbers.
    assert_eq!(
        scopes.of_query(3).found(&local_keys("a")),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    assert_eq!(
        scopes.of_query(3).found(&local_keys("c")),
        Some(Found::Query {
            item: 2,
            weak: false
        })
    );
}

// A record with a generated-style id `Query_N` (an id of the defline under `-parse_deflines`, a
// local string id as the scope keeps them) is found by the batch of its own record only.
#[test]
fn a_batch_of_a_run_scope_finds_a_generated_style_id_in_its_own_batch_only() {
    use crate::seqid::relation::Found;
    let scopes = run_scopes_of_batches(
        &[
            b">Query_1 x\nAC\n>Query_2 x\nAC\n",
            b">Query_3 x\nAC\n>Query_4 x\nAC\n",
        ],
        true,
    );
    let unnumbered = Some(Found::Unnumbered { weak: false });
    assert_eq!(
        scopes.of_query_batch(2).found(&local_keys("Query_3")),
        unnumbered
    );
    assert_eq!(scopes.of_query_batch(2).found(&local_keys("Query_1")), None);
    assert_eq!(
        scopes.of_query_batch(1).found(&local_keys("Query_2")),
        unnumbered
    );
    assert_eq!(scopes.of_query_batch(1).found(&local_keys("Query_4")), None);
    // The run's scope finds the id of the other batch.
    assert!(scopes.of_query(2).found(&local_keys("Query_1")).is_some());
}

// seq_id_tree.cpp:1385-1390 and 1480-1487: `pir|KCPIR7|` finds `pir||KCPIR7` weakly, not
// `sp||KCPIR7`; the batch's scope finds it weakly by a record of its own batch alone.
#[test]
fn a_batch_of_a_run_scope_finds_a_weak_id_in_its_own_batch_only() {
    use crate::seqid::relation::Found;
    let scopes = run_scopes_of_batches(&[b">pir||KCPIR7 x\nAC\n", b">sp||KCPIR7 x\nAC\n"], true);
    let keys = weak_pir_keys();
    // The first batch holds the weak match; the second holds a release, which is no match.
    assert_eq!(
        scopes.of_query_batch(0).found(&keys),
        Some(Found::Unnumbered { weak: true })
    );
    assert_eq!(scopes.of_query_batch(1).found(&keys), None);
    // The run's scope finds the first batch's record weakly from a query of the second batch.
    assert_eq!(
        scopes.of_query(1).found(&keys),
        Some(Found::Query {
            item: 0,
            weak: true
        })
    );
}

// Several records of one batch with the same id, or with ids that a reported one matches weakly:
// the batch's scope answers as `of_query` of a scope of that batch alone (`QueryScopeSpan::Batch`)
// does, not as the run's scope with the other batches' records (`Found::Several`).
#[test]
fn a_batch_of_a_run_scope_answers_for_several_records_as_a_scope_of_the_batch_alone() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    // The same id twice in one batch (the add refuses it, the records are in the scope), and two
    // records that a reported `pir|KCPIR7|` finds weakly, each after a batch of another id.
    let cases = [
        ("same id", &b">a x\nAC\n>a y\nAC\n"[..], local_keys("a")),
        (
            "weak ids",
            &b">pir||KCPIR7 x\nAC\n>gb||KCPIR7 x\nAC\n"[..],
            weak_pir_keys(),
        ),
    ];
    for (name, batch, held) in cases {
        let before = parsed_records(b">z x\nAC\n");
        let records = parsed_records(batch);
        let mut run = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_keys(true);
        run.add_batch(&before, &[false], 0).unwrap();
        // A repeated id is refused, its records stay in the scope.
        let _ = run.add_batch(&records, &[false; 2], 1);
        let mut alone = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        let _ = alone.add_batch(&records, &[false; 2], 1);
        for keys in [&held, &local_keys("z")] {
            for query in [1, 2] {
                assert_eq!(
                    run.of_query_batch(query).found(keys),
                    alone.of_query(1).found(keys),
                    "{name} {query}"
                );
            }
        }
        assert!(
            matches!(
                run.of_query_batch(1).found(&held),
                Some(Found::Unnumbered { .. })
            ),
            "{name}"
        );
        // The run's scope of the same query finds the several records by their numbers.
        assert!(
            matches!(run.of_query(1).found(&held), Some(Found::Several { .. })),
            "{name}"
        );
    }
}

// An id held by a record of the first batch only: the second batch's query does not find it, the
// first batch's query does (also when the run has three batches).
#[test]
fn an_id_of_an_earlier_batch_is_not_found_from_a_later_batch() {
    use crate::seqid::relation::Found;
    let scopes = run_scopes_of_batches(&[b">a x\nAC\n", b">b x\nAC\n", b">c x\nAC\n"], true);
    assert_eq!(
        scopes.of_query_batch(0).found(&local_keys("a")),
        Some(Found::Unnumbered { weak: false })
    );
    assert_eq!(scopes.of_query_batch(1).found(&local_keys("a")), None);
    assert_eq!(scopes.of_query_batch(2).found(&local_keys("a")), None);
    assert_eq!(scopes.of_query_batch(2).found(&local_keys("b")), None);
}

// Without the keys (`with_batch_keys(false)` of a run's scope; the keys of a scope of one batch,
// `with_batch_keys(true)`, which keeps its own `of_query`), `of_query_batch` is `of_query`.
#[test]
fn a_scope_without_batch_keys_answers_as_of_query() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    let batches: [&[u8]; 2] = [b">a x\nAC\n>b x\nAC\n", b">c x\nAC\n>d x\nAC\n"];
    let run = run_scopes_of_batches(&batches, false);
    // The run's scope finds the ids of the first batch from a query of the second.
    assert_eq!(
        run.of_query_batch(3).found(&local_keys("a")),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    let mut by_batch = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP").with_batch_keys(true);
    let mut first = 0;
    for batch in batches {
        let records = parsed_records(batch);
        by_batch.add_batch(&records, &[false; 2], first).unwrap();
        first += 2;
    }
    for id in ["a", "b", "c", "d"] {
        for query in 0..4 {
            assert_eq!(
                run.of_query_batch(query).found(&local_keys(id)),
                run.of_query(query).found(&local_keys(id)),
                "run {id} {query}"
            );
            assert_eq!(
                by_batch.of_query_batch(query).found(&local_keys(id)),
                by_batch.of_query(query).found(&local_keys(id)),
                "batch {id} {query}"
            );
        }
    }
    // The scope of one batch finds its own batch's ids alone, with or without the call.
    assert!(by_batch.of_query_batch(0).found(&local_keys("c")).is_none());
    assert!(by_batch.of_query_batch(2).found(&local_keys("c")).is_some());
}

// Line RG item X7-2h (lead answer L17): a call of a database search has both spans where outfmt 5,
// whose scope NCBI keeps for the run, is beside a format whose scope holds one batch (outfmt 13 to
// 16 among them, whose maker asks its batch's scope).
#[test]
fn a_call_has_both_spans_where_outfmt_5_is_beside_another_format() {
    use super::outfmts_have_both_spans;
    for outfmts in [
        &["5", "6"][..],
        &["0", "5"],
        &["5", "16"],
        &["13", "5", "5"],
        &["7 qseqid sseqid", "5"],
    ] {
        assert!(outfmts_have_both_spans(outfmts), "{outfmts:?}");
    }
    for outfmts in [&["5"][..], &["5", "5"], &["6", "13"], &["0"], &[]] {
        assert!(!outfmts_have_both_spans(outfmts), "{outfmts:?}");
    }
}

// Line RG item X7-2h (lead answer L17, review RV2H-1 B2-1): with both spans, a run's scope tells
// its batches apart (`with_batch_starts`): `batch_of_find` says of which batch a record that the
// scope finds is (its number in the scope, which counts the records that a `-query_loc` range
// skips): the searched query's, one before or one after it, where the scope's records or the run's
// (`with_whole_run_of`) hold it; of several records it tells none. `batch_span_of` is the searched
// query's batch in the run's scope too. A run's scope without them and a scope of one batch tell no
// batches apart: every find is of the batch that reports.
#[test]
fn a_runs_scope_with_batch_starts_knows_the_batch_of_a_find() {
    use super::BatchOfFind::{self, Earlier, Later, Reporting, Untold};
    use super::{QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    // Records a, b | c | d, e (b of the id `pir||KCPIR7`); the searched queries 0 to 4.
    let batches: [&[u8]; 3] = [
        b">a x\nAC\n>pir||KCPIR7 x\nAC\n",
        b">c x\nAC\n",
        b">d x\nAC\n>e x\nAC\n",
    ];
    let scopes_of = |span, both_spans: bool, skip_first: bool| {
        let mut scopes = QueryScopes::new(span, "BLASTP").with_batch_starts(both_spans);
        let mut first = 0;
        for (batch, fasta) in batches.iter().enumerate() {
            let records = parsed_records(fasta);
            let mut skipped = vec![false; records.len()];
            skipped[0] = skip_first && batch == 0;
            let searched = skipped.iter().filter(|&&skipped| !skipped).count();
            scopes.add_batch(&records, &skipped, first).unwrap();
            first += searched;
        }
        scopes
    };
    let of = |scopes: &QueryScopes, query: usize, item: usize| -> BatchOfFind {
        [false, true]
            .map(|weak| scopes.batch_of_find(query, Found::Query { item, weak }))
            .into_iter()
            .reduce(|own, weak| {
                assert_eq!(own, weak, "{query} {item}");
                own
            })
            .unwrap()
    };
    let run = scopes_of(QueryScopeSpan::Run, true, false);
    for (query, batches) in [
        (0, [Reporting, Reporting, Later, Later, Later, Later]),
        (1, [Reporting, Reporting, Later, Later, Later, Later]),
        (2, [Earlier, Earlier, Reporting, Later, Later, Later]),
        // Record 5 is of a batch that the search has not added (`with_whole_run_of`).
        (3, [Earlier, Earlier, Earlier, Reporting, Reporting, Later]),
        (4, [Earlier, Earlier, Earlier, Reporting, Reporting, Later]),
    ] {
        for (item, batch) in batches.into_iter().enumerate() {
            assert_eq!(of(&run, query, item), batch, "{query} {item}");
        }
        for weak in [false, true] {
            let several = Found::Several { weak };
            assert_eq!(run.batch_of_find(query, several), Untold, "{query}");
            // The keys of one batch's scope do not number its queries.
            let unnumbered = Found::Unnumbered { weak };
            assert_eq!(run.batch_of_find(query, unnumbered), Reporting, "{query}");
        }
        assert_eq!(run.batch_of_find(query, Found::Later), Later, "{query}");
    }
    // The span of the batch alone is that of a scope of one batch (`batch_span_of`), where the
    // run's scope spans the run.
    let one_batch = scopes_of(QueryScopeSpan::Batch, true, false);
    for (query, span) in [
        (0, 0..2),
        (1, 0..2),
        (2, 2..3),
        (3, 3..usize::MAX),
        (4, 3..usize::MAX),
    ] {
        assert_eq!(run.batch_span_of(query), span, "{query}");
        assert_eq!(one_batch.batch_span_of(query), span, "{query}");
        assert_eq!(one_batch.span_of(query), span, "{query}");
        assert_eq!(run.span_of(query), 0..usize::MAX, "{query}");
    }
    // The call's queries from 2 on (`numbered_from`): its query 1 is the run's query 3.
    for (item, batch) in [(2, Earlier), (3, Reporting)] {
        let found = Found::Query { item, weak: true };
        let from_2 = run.numbered_from(2);
        assert_eq!(
            from_2.batch_of_display_find(1, &local_keys("a"), found),
            (found, batch)
        );
    }
    // The run's scope finds an earlier batch's record by its own id and weakly (a reported
    // `pir|KCPIR7|` finds b, `weak_pir_keys`).
    assert_eq!(
        run.of_query(3).found(&local_keys("a")),
        Some(Found::Query {
            item: 0,
            weak: false
        })
    );
    assert_eq!(
        run.of_query(3).found(&weak_pir_keys()),
        Some(Found::Query {
            item: 1,
            weak: true
        })
    );
    // That record is of a batch before query 3's (`batch_of_find`): a format whose scope holds one
    // batch does not find it.
    assert_eq!(
        run.batch_of_find(
            3,
            Found::Query {
                item: 1,
                weak: true
            }
        ),
        Earlier
    );
    // The first record skipped (`-query_loc`): b is query 0, c query 1; the records keep their
    // numbers in the scope.
    let skipping = scopes_of(QueryScopeSpan::Run, true, true);
    for (query, batches) in [
        (0, [Reporting, Reporting, Later, Later, Later]),
        (1, [Earlier, Earlier, Reporting, Later, Later]),
        (2, [Earlier, Earlier, Earlier, Reporting, Reporting]),
    ] {
        for (item, batch) in batches.into_iter().enumerate() {
            assert_eq!(of(&skipping, query, item), batch, "skipped {query} {item}");
        }
    }
    for (name, scopes) in [
        ("run", scopes_of(QueryScopeSpan::Run, false, false)),
        ("batch", scopes_of(QueryScopeSpan::Batch, true, false)),
        (
            "batch alone",
            scopes_of(QueryScopeSpan::Batch, false, false),
        ),
    ] {
        for query in 0..5 {
            for item in 0..5 {
                let batch = of(&scopes, query, item);
                assert_eq!(batch, Reporting, "{name} {query} {item}");
            }
            let several = scopes.batch_of_find(query, Found::Several { weak: false });
            assert_eq!(several, Reporting, "{name} {query}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (cited at
// `common::database::stop_lookup_unsure`)
// The queries that NCBI's scope holds at a batch's prefetch (`at_prefetch`): with the run's span
// those of the batch and of the batches before it, whichever later batch has the same id; not
// those of a later batch alone. A weak find is one that is not sure, and a record that a
// `-query_loc` range skips counts.
#[test]
fn a_prefetch_finds_the_queries_of_its_batch_and_of_the_batches_before() {
    use super::{BatchScope, QueryScopeSpan, QueryScopes};
    // Records a, b | c | d, and in the last batch a and c again (b of the id `pir||KCPIR7`).
    let batches: [&[u8]; 3] = [
        b">a x\nAC\n>pir||KCPIR7 x\nAC\n",
        b">c x\nAC\n",
        b">d x\nAC\n>a x\nAC\n>c x\nAC\n",
    ];
    let scopes_of = |span, skip_first: bool| {
        let mut scopes = QueryScopes::new(span, "BLASTX");
        let mut first = 0;
        for (batch, fasta) in batches.iter().enumerate() {
            let records = parsed_records(fasta);
            let mut skipped = vec![false; records.len()];
            skipped[0] = skip_first && batch == 0;
            // The records of a batch with a repeated id join the scope, refused or not.
            let _ = scopes.add_batch(&records, &skipped, first);
            first += skipped.iter().filter(|&&skipped| !skipped).count();
        }
        scopes
    };
    // What the prefetch of the batch of `query` surely finds of a, c and d, and whether it finds
    // b, by an id that matches it weakly.
    let found = |scopes: &QueryScopes, query: usize| {
        let finds = scopes.at_prefetch(query).unwrap();
        let sure = ["a", "c", "d"].map(|id| {
            let keys = local_keys(id);
            assert_eq!(
                finds.surely_finds(&keys),
                finds.finds(&keys),
                "{query} {id}"
            );
            finds.surely_finds(&keys)
        });
        assert!(!finds.surely_finds(&weak_pir_keys()), "{query}");
        (sure, finds.finds(&weak_pir_keys()))
    };
    let run = scopes_of(QueryScopeSpan::Run, false);
    for (query, want) in [
        (0, ([true, false, false], true)),
        (1, ([true, false, false], true)),
        (2, ([true, true, false], true)),
        (3, ([true, true, true], true)),
        (5, ([true, true, true], true)),
    ] {
        assert_eq!(found(&run, query), want, "run {query}");
    }
    // The scope of one batch, which the formatter empties after its reports.
    let one_batch = scopes_of(QueryScopeSpan::Batch, false);
    for (query, want) in [
        (0, ([true, false, false], true)),
        (2, ([false, true, false], false)),
        (3, ([true, true, true], false)),
    ] {
        assert_eq!(found(&one_batch, query), want, "batch {query}");
    }
    // a skipped: b is query 0 and c query 1.
    let skipping = scopes_of(QueryScopeSpan::Run, true);
    assert_eq!(found(&skipping, 0), ([true, false, false], true));
    assert_eq!(found(&skipping, 1), ([true, true, false], true));
    // The call's queries from 2 on (`numbered_from`).
    let from_2 = run.numbered_from(2).at_prefetch().unwrap();
    assert!(from_2.surely_finds(&local_keys("c")));
    assert!(!from_2.finds(&local_keys("d")));
    // No batch added, and a library call whose records hold the views of repeats already: the
    // scopes hold no ids of the batch.
    let none = QueryScopes::new(QueryScopeSpan::Run, "BLASTX");
    assert!(none.at_prefetch(0).is_none());
    let repeat = super::RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 2,
    };
    for span in [QueryScopeSpan::Run, QueryScopeSpan::Batch] {
        let mut views = QueryScopes::new(span, "BLASTX").with_batch_scope(Some(BatchScope {
            repeats: vec![(0, repeat)],
            ..Default::default()
        }));
        let records = parsed_records(batches[1]);
        views.add_batch(&records, &[false], 0).unwrap();
        assert!(views.at_prefetch(0).is_none(), "{span:?}");
    }
}

// Line RG-XT item qloc-ownid, reviews RVQP P2 and RVQR S7: of the queries of a run that notes its ids, those
// alone are read that have an id of an earlier one of their scope, with the first that has it, whether the
// caller holds the records of the batches before (`add_batch_of`, `add_batch_apart`) or its read before the
// search leaves them to the search, which reads them again (`add_deferred`).
#[test]
fn the_ids_of_a_scopes_queries_are_read_where_one_repeats_another() {
    use super::{give_query, QueryScopeSpan, QueryScopes};
    use crate::blastinput::query_batch::RefusedFormats;
    use crate::blastinput::seq_range::SequenceRange;
    let range = Some(SequenceRange { from: 0, to: 1 });
    let (batch, run) = (QueryScopeSpan::Batch, QueryScopeSpan::Run);
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Caller {
        Input,
        Apart,
        Ahead,
    }
    // The queries' ids, by batch; the number read.
    for (span, batches, read, refused) in [
        (batch, "lcl|a lcl|b | lcl|a lcl|c", 0, false),
        (run, "lcl|a lcl|b | lcl|c lcl|d", 0, false),
        (batch, "gb|A00001.1|N lcl|b | gb|A00001.1| lcl|c", 0, false),
        (
            batch,
            "lcl|a | lcl|b gb|A00001.1|N gb|A00001.1| lcl|c | lcl|d",
            2,
            true,
        ),
        (run, "gb|A00001.1|N lcl|b | gb|A00001.1| lcl|c", 2, true),
        (
            run,
            "lcl|a | gb|A00001.1|N | gb|A00001.1| lcl|c | lcl|d",
            2,
            true,
        ),
        (
            run,
            "lcl|a gb|A00001.1| | gb|A00001.1| lcl|c | lcl|d",
            2,
            false,
        ),
        // A repeat of one batch after one that meets a batch before.
        (
            run,
            "lcl|a | lcl|a | gb|A00001.1|N gb|A00001.1| | lcl|d",
            4,
            true,
        ),
        // The third shows in the letters of the second, and is read after it.
        (
            run,
            "gb|A00001.1| | lcl|b gb|A00001.1|N | gb|A00001.1|N lcl|b",
            6,
            true,
        ),
    ] {
        let fasta: String = (batches.split_whitespace())
            .filter(|&id| id != "|")
            .map(|id| format!(">{id} x\nACGT\n"))
            .collect();
        let records = parsed_records(fasta.as_bytes());
        let skipped = vec![false; records.len()];
        let find = |scopes: &QueryScopes| {
            (scopes.ids_under_range().unwrap())
                .note_find(RefusedFormats::Every)
                .refuses_every()
        };
        for caller in [Caller::Input, Caller::Apart, Caller::Ahead] {
            for find_first in [true, false] {
                let context = format!("{span:?} {batches} {caller:?} {find_first}");
                let mut scopes = QueryScopes::new(span, "TBLASTX").with_query_range(range);
                let mut shown = find_first && find(&scopes);
                let mut each = Vec::new();
                for batch in batches.split(" | ") {
                    let start = each
                        .last()
                        .map_or(0, |before: &std::ops::Range<usize>| before.end);
                    each.push(start..start + batch.split(' ').count());
                }
                for of_batch in each.clone() {
                    let own = &records[of_batch.clone()];
                    let start = of_batch.start;
                    let added = match caller {
                        Caller::Input => scopes.add_batch_of((&records, &skipped), of_batch, start),
                        Caller::Apart => scopes.add_batch(own, &skipped[of_batch], start),
                        Caller::Ahead => scopes
                            .add_batch_ids(own.iter().map(|record| (record.believed(), 4)), start),
                    };
                    shown |= added.is_err();
                }
                if caller == Caller::Ahead {
                    scopes = scopes.read_ahead(Vec::new());
                    for of_batch in each {
                        let start = of_batch.start;
                        let own = records[of_batch].iter();
                        let added = scopes.add_batch_records(
                            own.map(|record| (record.believed(), 4, true)),
                            start,
                            Some(&|items, list| {
                                assert!(items.iter().all(|&item| item < start), "{context}");
                                items
                                    .iter()
                                    .for_each(|&item| give_query(&records[item], list));
                            }),
                        );
                        shown |= added.is_err();
                    }
                }
                assert_eq!(shown || find(&scopes), refused, "{context}");
                let count = scopes.ids_under_range().unwrap().listed();
                assert_eq!(count, read, "{context}");
            }
        }
    }
}

// Line RG-XT item qloc-ownid, review RVQR S7: the XML family shows a later query of an id as the first one of
// its batch, whichever queries the range skips before it, and wherever that one stands: found by the scope's
// key of a repeat's id, else among all those before it.
#[test]
fn a_later_query_of_an_id_shows_as_the_first_of_its_batch() {
    use super::{QueryScopeSpan, QueryScopes};
    for (span, batches, wanted) in [
        ("batch", "a b b a a", &[(2, 1), (3, 0), (4, 0)][..]),
        ("run", "a b | b c b a b a", &[(4, 2), (6, 2), (7, 5)]),
        // Skipped by the range (`-`): it is no result, so the number of one is that among the others.
        ("run", "-a b -c a d a", &[(3, 1)]),
        ("run", "-x b c b", &[(2, 0)]),
        ("run", "b -a | -a c a d a", &[(4, 2)]),
        // Another form of an id.
        ("run", "x gb||N emb||N gb||N", &[(2, 1), (3, 1)]),
        (
            "run",
            "x gb|A00001| gb|A00001.1| gb|A00001.1|",
            &[(2, 1), (3, 1)],
        ),
    ] {
        let span = match span {
            "run" => QueryScopeSpan::Run,
            _ => QueryScopeSpan::Batch,
        };
        let mut scopes = QueryScopes::new(span, "TBLASTX");
        let mut searched = 0;
        for batch in batches.split(" | ") {
            let ids: Vec<&str> = batch.split(' ').collect();
            let fasta: String = (ids.iter())
                .map(|id| format!(">{} x\nACGT\n", id.trim_start_matches('-')))
                .collect();
            let records = parsed_records(fasta.as_bytes());
            let skipped: Vec<bool> = ids.iter().map(|id| id.starts_with('-')).collect();
            let _ = scopes.add_batch(&records, &skipped, searched);
            searched += skipped.iter().filter(|&&skipped| !skipped).count();
        }
        let labels: Vec<(usize, usize)> = (scopes.held.labels.iter())
            .map(|label| (label.query, label.shown))
            .collect();
        assert_eq!(labels, wanted, "{batches}");
    }
}

// Line RG-XT item qloc-ownid: LOSAT does not tell how a scope shows whose earlier query the caller no longer
// gives (the query file changed during the search): a find is refused beside it.
#[test]
fn a_query_that_is_not_read_again_is_not_told() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::blastinput::query_batch::RefusedFormats;
    let range = Some(crate::blastinput::seq_range::SequenceRange { from: 0, to: 1 });
    let records = parsed_records(b">gb|A00001.1| x\nACGT\n>gb|A00001.1| x\nACGT\n");
    for given in [true, false] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "TBLASTX").with_query_range(range);
        for start in 0..2 {
            let batch = (&records[start..=start], &[false][..]);
            let earlier = scopes.add_batch_apart(batch, start, &|items, list| {
                assert_eq!(items, [0]);
                if given {
                    super::give_query(&records[0], list);
                }
            });
            earlier.unwrap();
        }
        let shown = scopes.ids_under_range().unwrap();
        assert_eq!(
            shown.note_find(RefusedFormats::Every).refuses_every(),
            !given
        );
    }
}

// Line RG-XT item qloc-ownid: what a run notes of its ids (`ShownIds`): under a `-query_loc` range, or
// where a query finds a `-subject` record as another one, or, in BLASTX, whose queries are not read yet, may
// find one by a display id; nothing in every other run. The calls of the library
// that search one batch each go on in the notes of the calls before (`BatchScope::shown`).
#[test]
fn a_run_notes_its_ids_where_a_find_may_ask_for_them() {
    use super::{BatchScope, QueryScopeSpan, QueryScopes};
    use crate::blastinput::seq_range::SequenceRange;
    use crate::seqid::id_scope::IdScope;
    let range = Some(SequenceRange { from: 0, to: 1 });
    let scopes = || QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    let of_subjects = |program, range, subjects: &[u8], query: &[u8]| {
        let ids = std::sync::Arc::new(IdScope::new());
        for (fasta, role) in [(subjects, "subject"), (query, "query")] {
            for record in parsed_records(fasta) {
                ids.add_record(&record.believed().unwrap().ids, None, role);
            }
        }
        let scopes = QueryScopes::new(QueryScopeSpan::Run, program).with_query_range(range);
        scopes.with_subject_ids(Some(&ids)).shown.is_some()
    };
    assert!(scopes().with_query_range(None).shown.is_none());
    assert!(scopes()
        .with_query_range(range)
        .with_subject_ids(None)
        .shown
        .is_some());
    let one: &[u8] = b">gb|A00001.1| x\nAC\n>lcl|b x\nAC\n";
    let several: &[u8] = b">lcl|b x\nAC\n>gi|7|gb|A00001| x\nAC\n";
    let (found, other): (&[u8], &[u8]) = (b">gb|A00001.1| y\nCA\n", b">gi|5|gb|A00002.1| x\nAC\n");
    for (program, range, subjects, query, notes) in [
        ("BLASTP", None, one, other, false),
        ("BLASTP", None, several, other, false),
        ("BLASTP", range, several, other, false),
        ("BLASTP", None, one, found, true),
        ("BLASTP", None, several, found, true),
        // Its queries are read batch by batch.
        ("BLASTX", None, one, other, true),
        ("BLASTX", range, one, other, true),
        ("BLASTP", range, b"", other, true),
        ("BLASTP", None, b"", other, false),
    ] {
        let context = format!("{program} {range:?}");
        assert_eq!(
            of_subjects(program, range, subjects, query),
            notes,
            "{context}"
        );
    }

    let shown = scopes().with_query_range(range).shown;
    let call = |fasta: &[u8]| {
        let shared = BatchScope {
            shown: shown.clone(),
            ..Default::default()
        };
        let mut call = scopes()
            .with_batch_scope(Some(shared))
            .with_query_range(range);
        call.add_batch(&parsed_records(fasta), &[false], 0)?;
        let shown = call.ids_under_range().unwrap();
        let find = shown.note_find(crate::blastinput::query_batch::RefusedFormats::Every);
        anyhow::Ok(find.refuses_every())
    };
    assert!(!call(b">gb|KCW91010.1| x\nAC\n").unwrap());
    assert!(!call(b">gb|KCW91011.1| x\nAC\n").unwrap());
    assert!(call(b">emb|KCW91012.1| x\nAC\n").is_err());
}

// Line RG-XT item qloc-ownid: a type that NCBI read otherwise refuses a description line's find in
// DELTABLAST alone, whose reports show it under a range in their statistics (NCBI BLAST+ 2.17.0, list `n6` of
// h/lead155/RVQO and `kb/nofind2.txt` of h/lead156/QM7), and not one that #2498 wrote.
#[test]
fn a_type_refuses_a_line_of_deltablast_under_a_range_alone() {
    use super::{QueryScopeSpan, QueryScopes};
    let range = Some(crate::blastinput::seq_range::SequenceRange { from: 0, to: 1 });
    let types = parsed_records(b">gb|KCW91010.1| x\nAC\n>emb|KCW91011.1| y\nCA\n");
    let pair = parsed_records(b">gb|KCW91010.1|KCNA x\nAC\n>gb|KCW91010.1| y\nCA\n");
    for (program, records, written, refused) in [
        ("DELTABLAST", &types, false, true),
        ("DELTABLAST", &types, true, false),
        ("BLASTP", &types, false, false),
        ("DELTABLAST", &pair, true, true),
        ("BLASTP", &pair, true, true),
    ] {
        let scopes = QueryScopes::new(QueryScopeSpan::Run, program);
        let mut scopes = scopes.with_query_range(range);
        // A repeated id is no matter here.
        let _ = scopes.add_batch(records, &[false; 2], 0);
        let refuses = scopes.refuses_shown_line(written);
        assert_eq!(refuses, refused, "{program} {written}");
    }
}

// The last query of a batch and the first query of the next map to their own batches
// (`partition_point` of the batches' first searched queries), in the middle of three batches and
// at the ends.
#[test]
fn the_batches_first_and_last_queries_map_to_their_own_batch() {
    use crate::seqid::relation::Found;
    let scopes = run_scopes_of_batches(
        &[
            b">a x\nAC\n>b x\nAC\n",
            b">c x\nAC\n>d x\nAC\n",
            b">e x\nAC\n>f x\nAC\n",
        ],
        true,
    );
    let unnumbered = Some(Found::Unnumbered { weak: false });
    // Each batch's (first query, last query, an id of its records, an id of the others').
    for (first, last, own, other) in [
        (0, 1, "b", "c"),
        (2, 3, "c", "b"),
        (2, 3, "d", "e"),
        (4, 5, "e", "d"),
    ] {
        for query in [first, last] {
            assert_eq!(
                scopes.of_query_batch(query).found(&local_keys(own)),
                unnumbered,
                "{own} {query}"
            );
            assert_eq!(
                scopes.of_query_batch(query).found(&local_keys(other)),
                None,
                "{other} {query}"
            );
        }
    }
}

// Probe 5 of line RG-KB item 7d (NCBI BLAST+ 2.17.0, deltablast `-parse_deflines -subject`): where
// the domain search's set-up keeps a valid context, the PSSM engine fails the batch at its first
// query without letters (`Bad argument to function detected`) or read past the end of the earlier
// record whose ids it repeats (`Gap found in query sequence`), after NCBI made the batch's query
// factory (`stop_batch`); a query read within that record's letters is searched; a batch without a
// valid context fails the domain search's set-up as blastp's (`-num_iterations 2`: batches of one).
#[test]
fn deltablast_fails_a_batch_at_its_first_query_without_a_profile() {
    use super::{refused_batch_error, QueryReading, QueryScopeSpan, QueryScopes};
    use crate::blastinput::seq_range::QueryInput;
    let read = |fasta: &[u8], batch_size: u32| {
        let records = parsed_records(fasta);
        let input = QueryInput::whole(&records);
        super::read_deltablast_query_batches(
            &records,
            &records,
            &input,
            QueryReading::Records,
            batch_size,
            Some(QueryScopes::new(QueryScopeSpan::Run, "DELTABLAST")),
        )
    };
    let stop = |fasta: &[u8]| {
        let batches = read(fasta, 10_000);
        assert!(!batches.scope_refusal);
        let stop_batch = batches.stop_batch.clone();
        let error = batches.stop.map(|(_, error)| error);
        (error, stop_batch)
    };
    let gap = "LOSAT engine error: Gap found in query sequence\n";
    let bad = "LOSAT engine error: Bad argument to function detected\n";
    let (error, stop_batch) = stop(b">q1 a\nMKV\n>q1 b\nMKVLA\n");
    expect_native_error(&error.unwrap(), gap);
    assert_eq!(stop_batch, Some(0..2));
    // The engine makes the profiles in batch order: the empty query before the repeat's read
    // past the end fails first, and the repeat before the empty one gives the other error.
    let (error, _) = stop(b">q1 a\nMKV\n>q5 e\n>q1 b\nMKVLA\n");
    expect_native_error(&error.unwrap(), bad);
    let (error, stop_batch) = stop(b">q1 a\nMKV\n>q1 b\nMKVLA\n>q5 e\n");
    expect_native_error(&error.unwrap(), gap);
    assert_eq!(stop_batch, Some(0..3));
    let (error, _) = stop(b">q1 a\nMKVLA\n>q1 b\nMKV\n>q2 c\nMKV\n");
    assert!(error.is_none());
    // Without `-parse_deflines`: a query without letters among others.
    let records = parsed_records(b">q1 a\nMKV\n>q5 e\n");
    let batches = super::read_deltablast_query_batches(
        &records,
        &records,
        &QueryInput::whole(&records),
        QueryReading::Records,
        10_000,
        None,
    );
    let (_, error) = batches.stop.expect("the PSSM engine's error");
    assert!(error
        .to_string()
        .contains("Bad argument to function detected"));
    // The repeat alone in its batch: the domain search's set-up fails.
    let mut batches = read(b">q1 a\nMKV\n>q1 b\nMKVLA\n", 1);
    assert!(batches.scope_refusal && batches.searched_done == 1);
    let (_, refusal) = batches.stop.take().expect("the batch of the repeat stops");
    let error = refused_batch_error(refusal, false, |_| panic!("no set-up")).unwrap_err();
    expect_native_error(&error, &past_first_failure(3));
}

// Line RG-KB item 7d, review finding A-F4 (probe `af4`, NCBI BLAST+ 2.17.0, deltablast
// `-parse_deflines`, one batch of 60 letters `L`): `>gi|5|lcl|q1` meets `q1` in part
// (`Meets::Other`), which the scopes refuse. NCBI's domain search passes, and its PSSM engine
// fails the batch at `q5`, a query without letters, wherever `q5` stands (`e1`, `eo`, `oe`). Its
// domain search of the whole batch writes lines from hits (an alias's id list, a title's reopen;
// line RL4 deltablast-rpsdb-nomatrix-row, probe6 a1, a2, u1, u4-u6) of letters that NCBI's scope
// picks for the record LOSAT cannot follow, so the refusal stays before every set-up error, as
// rpsblast's.
#[test]
fn deltablast_keeps_the_scopes_refusal_before_a_batch_set_up_error() {
    use super::{QueryReading, QueryScopeSpan, QueryScopes, ScopeRefusal};
    use crate::blastinput::seq_range::QueryInput;
    let letters = "MKVLAAGIVGLLLAQPLSKVLAAGIVGLLLAQPLSKVLAAGIVGLLLAQPLSKVLAAGIVG";
    let part = &letters[..40];
    let (q5, q1, other) = (
        ">q5 e\n".to_string(),
        format!(">q1 a\n{letters}\n"),
        format!(">gi|5|lcl|q1 b\n{part}\n"),
    );
    let longer = format!(">gi|5|lcl|q1 b\n{letters}A\n");
    let past = format!(">q1 c\n{letters}A\n");
    for fasta in [
        format!("{q5}{q1}{other}"),
        format!("{q1}{q5}{other}"),
        format!("{q1}{other}{q5}"),
        format!("{q1}{other}"),
        format!("{q1}{longer}{q5}"),
        format!("{q1}{q5}{longer}"),
        format!("{q1}{past}{q5}{other}"),
        format!(">q1 a\n{other}"),
    ] {
        let records = parsed_records(fasta.as_bytes());
        let batches = super::read_deltablast_query_batches(
            &records,
            &records,
            &QueryInput::whole(&records),
            QueryReading::Records,
            10_000,
            Some(QueryScopes::new(QueryScopeSpan::Run, "DELTABLAST")),
        );
        assert!(batches.scope_refusal, "{fasta}");
        assert!(
            batches.stop_batch.is_none() && batches.stop_set_up.is_none(),
            "{fasta}"
        );
        let (_, error) = batches.stop.expect("the batch stops");
        assert!(ScopeRefusal::of(&error).is_some(), "{fasta}: {error}");
    }
}

// Line RG-KB item 7d, FIX 4 (finding A-F6 of review rv1: the unit tests of the repeat views).

/// The scopes of the run that hold the batches `batches` of the program `program`, all of which
/// NCBI searches (no refusal).
fn scopes_of(program: &'static str, batches: &[&[u8]]) -> super::QueryScopes {
    let mut scopes = super::QueryScopes::new(super::QueryScopeSpan::Run, program);
    let mut first = 0;
    for fasta in batches {
        let records = parsed_records(fasta);
        scopes
            .add_batch(&records, &vec![false; records.len()], first)
            .unwrap();
        first += records.len();
    }
    scopes
}

/// `query_warnings::IdentityReset::of_call`: the state of the batch that IDENTITY's reset warns,
/// from its valid queries and whether NCBI searches it (`skipped`). A read past its earlier
/// record's end and a record without letters have messages of their own, so they are not queries
/// whose parameters could not be computed; a query after the batch (`warned`) does not count, and
/// without a repeat nothing is read.
#[test]
fn the_state_of_identitys_reset_follows_the_batchs_valid_queries() {
    use crate::report::query_warnings::IdentityReset::{self, *};
    let scopes = scopes_of("BLASTP", &[b">q1\nMK\n>q1\nMKV\n>q3\nXX\n>q4\n"]);
    let of = |warned: usize, valid: [bool; 4]| {
        let skipped = warned > 0 && valid[..warned].iter().all(|valid| !valid);
        let scopes = super::run_scopes(Some(&scopes));
        IdentityReset::of_call(warned, &valid, skipped, scopes, |query| query == 3)
    };
    assert_eq!(of(0, [true, false, true, false]), None);
    assert_eq!(of(4, [true, false, true, false]), Some(Searched));
    assert_eq!(
        of(4, [true, false, false, false]),
        Some(SearchedWithInvalid)
    );
    assert_eq!(of(2, [true, false, false, false]), Some(Searched));
    assert_eq!(of(4, [false; 4]), Some(Skipped));
    assert_eq!(of(2, [false, false, true, false]), Some(Skipped));
    let unread = |_: usize| -> bool { panic!("no query is read") };
    let single = scopes_of("BLASTP", &[b">q1\nXX\n>q2\nMK\n"]);
    for scopes in [None, Some(&single)] {
        let of =
            IdentityReset::of_call(2, &[false, true], false, super::run_scopes(scopes), unread);
        assert_eq!(of, Some(Searched));
    }
}

/// The batch that fails NCBI's set-up (a repeat read past its earlier record's end, alone or
/// beside empty records) puts its repeats in the request that the program writes before its stop,
/// and the number of its searched queries: `view_failing_batch`. Another refusal comes before the
/// request, and no error that is not a refusal has any.
#[test]
fn a_failed_set_up_views_its_repeats_and_no_other_refusal_does() {
    use super::{QueryScopeSpan, QueryScopes};
    let viewed = |program: &'static str, batches: &[&[u8]]| {
        let refusal: anyhow::Error = batch_refusal(program, batches).expect("a refusal").into();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program);
        let searched = scopes.view_failing_batch(&refusal);
        let repeats = QueryScopes::repeats_in(Some(&scopes), 0..9).to_vec();
        (searched, repeats)
    };
    let past = repeat_of(1, Some(2), 0, 2);
    assert_eq!(
        viewed("BLASTP", &[b">q1\nMK\n", b">q1\nMKV\n"]),
        (Some(1), vec![past])
    );
    // The count is of the batch's searched queries, not of its repeats.
    assert_eq!(
        viewed("BLASTP", &[b">q1\nMK\n", b">q1\nMKV\n>q3\n"]),
        (Some(2), vec![past])
    );
    // PSIBLAST's refusal of a batch with two records of one id (NCBI crashes) is no set-up
    // failure: nothing is viewed.
    assert_eq!(
        viewed("PSIBLAST", &[b">q1\nMK\n>q2\nMKV\n>q1\nMKV\n"]),
        (None, vec![])
    );
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    assert_eq!(scopes.view_failing_batch(&anyhow::anyhow!("x")), None);
    assert!(QueryScopes::repeats_in(Some(&scopes), 0..9).is_empty());
}

/// A repeat's view is its record's letters in the earlier record, put at the record of its
/// searched query's ordinal (not at the query's number), whose earlier record is the scope's
/// input record: the other records stay as read.
#[test]
fn repeat_views_set_up_the_record_of_the_searched_querys_ordinal() {
    use super::{repeat_views, QueryScopeSpan, QueryScopes};
    let records = parsed_records(b">qs x\nMKV\n>q1 a\nMKVLA\n>q1 b\nGGG\n>q2 c\nGGG\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    scopes
        .add_batch(&records, &[true, false, false, false], 0)
        .unwrap();
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..9),
        [repeat_of(1, None, 1, 5)]
    );
    let views = repeat_views(Some(&scopes), &records, |query| query + 1, false)
        .expect("a view for the run with a repeat");
    assert_eq!(views.len(), 4);
    assert_eq!(views[2].title, records[1].title);
    assert_eq!(views[2].seq(), b"MKV");
    // A view put at the query's number would change the record 1.
    for other in [0, 1, 3] {
        assert_eq!(views[other], records[other]);
    }
    assert!(repeat_views(None, &records, |query| query + 1, false).is_none());
    let plain = scopes_of("BLASTP", &[b">q1\nMKV\n>q2\nMKV\n"]);
    let records = parsed_records(b">q1\nMKV\n>q2\nMKV\n");
    assert!(repeat_views(Some(&plain), &records, |query| query, false).is_none());
}

/// `add_repeat_views` copies the searched records at the first batch with a repeat and sets up the
/// views of the repeats of the queries it is given (cut to the range of `-query_loc`).
#[test]
fn repeat_views_added_by_batch_copy_the_records_once() {
    use super::{add_repeat_views, QueryScopeSpan, QueryScopes};
    use crate::blastinput::seq_range::SequenceRange;
    let records = parsed_records(b">qs x\nMKV\n>q1 a\nMKVLA\n>q1 b\nGGG\n>q2 c\nGGG\n");
    let searched = &records[1..];
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    scopes
        .add_batch(&records, &[true, false, false, false], 0)
        .unwrap();
    let add = |views: &mut Option<Vec<_>>, range: Option<&SequenceRange>, queries| {
        add_repeat_views(
            views,
            Some(&scopes),
            (&records, searched),
            |query| query + 1,
            range,
            (queries, false),
        )
    };
    let mut views = None;
    add(&mut views, None, 0..1);
    assert!(views.is_none(), "no repeat among the queries 0..1");
    add(&mut views, None, 1..2);
    let made = views
        .clone()
        .expect("the views of the first batch with a repeat");
    assert_eq!(made.len(), 3);
    assert_eq!(
        (made[1].title.as_slice(), made[1].seq()),
        (&b"a"[..], &b"MKV"[..])
    );
    assert_eq!((&made[0], &made[2]), (&searched[0], &searched[2]));
    // A later batch without a repeat keeps the views.
    add(&mut views, None, 2..3);
    assert_eq!(views.as_ref(), Some(&made));
    // With `-query_loc 2-3` the view is the earlier record's letters of that interval.
    let mut views = None;
    add(&mut views, Some(&SequenceRange { from: 1, to: 2 }), 1..2);
    assert_eq!(views.unwrap()[1].seq(), b"KV");
}

/// The reader counts a repeat by its earlier record's letters: `repeat_counted_input` puts them
/// at the repeat's input record (its ordinal), the other records keep theirs.
#[test]
fn a_repeat_is_counted_by_its_earlier_records_letters_at_its_ordinal() {
    use super::{repeat_counted_input, QueryScopeSpan, QueryScopes};
    use crate::blastinput::seq_range::QueryInput;
    let records = parsed_records(b">qs1\nMKV\n>qs2\nMKVLAMKV\n>q1\nMKVLA\n>q1\nMK\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    let skipped = [true, true, false, false];
    scopes.add_batch(&records, &skipped, 0).unwrap();
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..9),
        [repeat_of(1, None, 2, 5)]
    );
    let input = QueryInput {
        ordinals: vec![2, 3],
        input_lengths: vec![3, 8, 5, 2],
        skipped: skipped.to_vec(),
        ..QueryInput::default()
    };
    // A count put at the query's number would change the second record (8).
    let counted = repeat_counted_input(Some(&scopes), input.clone());
    assert_eq!(counted.input_lengths, [3, 8, 5, 5]);
    assert_eq!(counted.ordinals, input.ordinals);
    assert_eq!(counted.skipped, input.skipped);
    let counted = repeat_counted_input(None, input.clone());
    assert_eq!(counted.input_lengths, input.input_lengths);
}

/// NCBI's set-up of a repeat: the title of the earlier record, and the letters of the interval in
/// the earlier record's letters (the case of the repeat's own), the filler (`X`, `N`) beyond their
/// end, or where the read passes their end (`past_end`) all of it.
#[test]
fn a_repeats_set_up_letters_are_the_earlier_records_or_the_filler() {
    use super::RepeatQuery;
    let within = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 4,
    };
    let past = RepeatQuery {
        past_end: Some(4),
        ..within
    };
    let set_up = |repeat: RepeatQuery, letters: &[u8], first: &[u8], nucleotide: bool| {
        let mut title = b"own title".to_vec();
        let mut letters = letters.to_vec();
        repeat.set_up_parts(
            &mut title,
            &mut letters,
            (&b"first title"[..], first),
            nucleotide,
        );
        assert_eq!(title, b"first title");
        letters
    };
    // The repeat's own case decides the case, the earlier record's letters the letters.
    assert_eq!(set_up(within, b"xYzQrs", b"ACDE", false), b"aCdEXX");
    assert_eq!(set_up(within, b"xYzQrs", b"ACDE", true), b"aCdENN");
    // The earlier record's own case is ignored.
    assert_eq!(set_up(within, b"ACDE", b"acde", false), b"ACDE");
    assert_eq!(set_up(within, b"acde", b"ACDE", false), b"acde");
    // Read past the end: all filler, whatever the case.
    assert_eq!(set_up(past, b"AcDeFg", b"ACDE", false), b"XXXXXX");
    assert_eq!(set_up(past, b"AcDeFg", b"ACDE", true), b"NNNNNN");
}

/// `RepeatQuery::set_up_view` of a record held with its source: the earlier record's title,
/// defline and letters (`uncut`), and the repeat's own lower-case runs; without the earlier
/// record's defline (the reader keeps none) neither.
#[test]
fn a_repeats_view_keeps_its_own_lower_case_runs_beside_the_earlier_records_letters() {
    use super::RepeatQuery;
    use crate::blastinput::fasta_reader::{FastaRecord, RecordSource};
    let record = |title: &[u8], letters: &[u8], defline: &[u8]| {
        let mut record = FastaRecord::new("Query_1", title, letters);
        record.source = Some(Box::new(RecordSource {
            defline: defline.to_vec(),
            ..RecordSource::default()
        }));
        record
    };
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 10,
    };
    let first = record(b"a first", b"MKVLAMKVLA", b">q1 a first");
    let mut view = record(b"b second", b"ggAAggg", b">q1 b second");
    repeat.set_up_view(&mut view, &first, false);
    assert_eq!(view.seq(), b"mkVLamk");
    assert_eq!(view.title, b"a first");
    let source = view.source.as_deref().unwrap();
    assert_eq!(source.defline, b">q1 a first");
    assert_eq!(source.uncut_letters(), Some(&b"MKVLAMKVLA"[..]));
    assert_eq!(source.own_runs(), Some(&[(0, 1), (4, 6)][..]));
    assert_eq!(view.archive_lowercase_runs(), [(0, 1), (4, 6)]);
    // The reader keeps no deflines: no whole letters, no own runs.
    let first = record(b"a first", b"MKVLAMKVLA", b"");
    let mut view = record(b"b second", b"ggAAggg", b"");
    repeat.set_up_view(&mut view, &first, false);
    assert_eq!(view.seq(), b"mkVLamk");
    let source = view.source.as_deref().unwrap();
    assert!(source.uncut_letters().is_none() && source.own_runs().is_none());
}

// NCBI BLAST+ 2.17.0 `blastn -db <db> -query <file> -parse_deflines -outfmt 11` of `>rq:10-40 t`
// and a later `>lcl|Query_1 x` (probe U11J of line RG-XT unit U11, 2026-12-24; row
// `db.pd.blastn.range.rep.11`): the archive's Bioseq of the second query is the first's, with the
// Seq-hist alignment that the first's range gave it. A repeat's view takes the earlier record's
// mark of that alignment with its ids (`BelievedIds::hist`), and keeps it once cut (`-query_loc`)
// or split (`RecordSource::without_uncut`); a reader that keeps no deflines marks neither record.
#[test]
fn a_repeats_view_takes_the_seq_hist_mark_of_its_earlier_record() {
    use super::RepeatQuery;
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::report::archive::requests::RequestRecord;
    use crate::report::serial::encoder::Encoder;
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 8,
    };
    for keep_defline in [true, false] {
        let config = ReaderConfig::query("BLASTN", false, false)
            .with_parse_deflines(true)
            .with_defline(keep_defline);
        let fasta: &[u8] = b">rq:10-40 t\nACGTACGT\n>lcl|Query_1 x\nACGTACGT\n";
        let mut records = read_all(
            &mut FastaInputSource::from_bytes(fasta, config),
            &mut |_| Ok(()),
        )
        .unwrap();
        let mut view = records.pop().unwrap();
        let first = records.pop().unwrap();
        assert_eq!(first.archive_hist(), keep_defline);
        assert!(!view.archive_hist());
        repeat.set_up_view(&mut view, &first, true);
        assert_eq!(view.title, b"t");
        assert_eq!(view.archive_hist(), keep_defline, "{keep_defline}");
        if !keep_defline {
            continue;
        }
        assert_eq!(view.archive_defline(), Some(&b">rq:10-40 t"[..]));
        let mut buf = Vec::new();
        let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut buf);
        crate::report::archive::bioseq::write_bioseq(&mut enc, &view.bioseq(false));
        assert_eq!(enc.error(), None);
        let written: String = String::from_utf8(buf).unwrap().split_whitespace().collect();
        assert!(
            written.contains(
                r#"hist{assembly{{typepartial,dim2,segsdenseg{dim2,numseg1,ids{localstr"Query_1",localstr"rq"},starts{0,9},lens{31}}}}}"#
            ),
            "{written}"
        );
        assert!(view.cut(1, 4).archive_hist());
        assert!(view.source.as_deref().unwrap().without_uncut().hist());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
/// A repeat's view (`RepeatQuery::set_up_view`) shows the earlier record's ids (`believed`, the
/// Bioseq that the scope finds) and keeps the best of its own record's as the id of its Seq-loc
/// (`FastaRecord::seq_loc_believed`, `RecordNames::seq_id`; line RG-XT item X7-2c, R7a defect A),
/// whether the reader keeps the deflines or not, and once cut (`cut`, `cut_in_place`, as for
/// `-query_loc`) or split (`RecordSource::without_uncut`). A record that repeats none has its
/// `believed` there and holds nothing more.
#[test]
fn a_repeats_view_keeps_its_own_records_best_id_as_its_seq_loc_id() {
    use super::RepeatQuery;
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, FastaRecord, ReaderConfig};
    let label = |ids: Option<&BelievedIds>| {
        let mut label = Vec::new();
        crate::seqid::label::fasta(&ids.expect("ids").best, &mut label);
        String::from_utf8(label).unwrap()
    };
    let seq_id = |record: &FastaRecord| match record.names().seq_id() {
        crate::report::seqid::SeqId::Db(id) => {
            let mut label = Vec::new();
            crate::seqid::label::fasta(id, &mut label);
            String::from_utf8(label).unwrap()
        }
        crate::report::seqid::SeqId::Local(id) => format!("lcl|{id}"),
        _ => unreachable!("a FASTA record's Seq-id"),
    };
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 6,
    };
    for keep_defline in [true, false] {
        let config = ReaderConfig::query("BLASTP", true, false)
            .with_parse_deflines(true)
            .with_defline(keep_defline);
        let fasta: &[u8] = b">gb|A1.1|ref|NP_1.1| a\nMKVLAW\n>ref|NP_1.1| b\nMKVLAW\n";
        let mut records = read_all(
            &mut FastaInputSource::from_bytes(fasta, config),
            &mut |_| Ok(()),
        )
        .unwrap();
        let mut view = records.pop().unwrap();
        let first = records.pop().unwrap();
        // A record that repeats none: its `believed`, and no cold source.
        assert_eq!(label(first.seq_loc_believed()), "gb|A1.1|");
        assert!(std::ptr::eq(
            first.seq_loc_believed().unwrap(),
            first.believed().unwrap()
        ));
        assert!(first.source.as_deref().unwrap().uncut.is_none());
        assert_eq!(label(view.seq_loc_believed()), "ref|NP_1.1|");
        repeat.set_up_view(&mut view, &first, false);
        assert_eq!(label(view.believed()), "gb|A1.1|");
        assert_eq!(label(view.seq_loc_believed()), "ref|NP_1.1|");
        assert_eq!(seq_id(&view), "ref|NP_1.1|");
        assert_eq!(seq_id(&first), "gb|A1.1|");
        let source = view.source.as_deref().unwrap();
        assert_eq!(source.uncut_letters().is_some(), keep_defline);
        // Cut to an interval (`-query_loc`), in place, or split into chunks.
        let cut = view.cut(1, 4);
        assert_eq!(label(cut.believed()), "gb|A1.1|");
        assert_eq!(label(cut.seq_loc_believed()), "ref|NP_1.1|");
        assert_eq!(
            cut.source.as_deref().unwrap().uncut_letters(),
            Some(&b"MKVLAW"[..])
        );
        let mut in_place = view.clone();
        in_place.cut_in_place(2, 5);
        assert_eq!(label(in_place.seq_loc_believed()), "ref|NP_1.1|");
        assert_eq!(
            in_place.source.as_deref().unwrap().uncut_letters(),
            Some(&b"MKVLAW"[..])
        );
        let mut chunk = view.clone();
        chunk.source = Some(source.without_uncut());
        assert_eq!(label(chunk.seq_loc_believed()), "ref|NP_1.1|");
        assert!(chunk.source.as_deref().unwrap().uncut_letters().is_none());
        // A view whose own record has no ids (its Seq-loc takes its local id).
        let mut bare = FastaRecord::new("Query_3", b"c", b"MKVLAW");
        bare.source = Some(Box::default());
        repeat.set_up_view(&mut bare, &first, false);
        assert_eq!(label(bare.believed()), "gb|A1.1|");
        assert!(bare.seq_loc_believed().is_none());
        assert_eq!(seq_id(&bare), "lcl|Query_3");
    }
}

// Line RG-XT item qloc-ownid, review RVQLK Q7: a query read as a repeat whose id NCBI keeps apart
// from the earlier record's (another handle: another tree, or a name beside one accession and
// version) is a Bioseq of its own in NCBI's scope (`FastaRecord::scope_believed`), also once cut,
// marked with what the view holds of it; one of the same handle, or of one of the earlier record's
// ids, is the earlier record's.
#[test]
fn a_repeats_view_keeps_apart_the_ids_of_another_handle() {
    use super::RepeatQuery;
    use crate::blastinput::fasta_reader::believed::{Apart, Unlike, UnlikeLetters};
    let apart = |title, length, letters| {
        let unlike = Unlike::new(title, length, letters == UnlikeLetters::Other, false);
        assert_eq!(unlike.letters(), letters);
        Apart::Yes(unlike)
    };
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 5,
    };
    for (first, second, rest, apart) in [
        (
            "gb|AB000001.1|",
            "ref|AB000001.1|",
            "b\nMKVLA",
            apart(true, false, UnlikeLetters::Same),
        ),
        (
            "gb|AB000001.1|",
            "gb|AB000001.1|NAMEA",
            "a\nmKVLA",
            apart(false, false, UnlikeLetters::Same),
        ),
        (
            "gb|AB000001.1|",
            "gb|AB000001.1|NAMEA",
            "a\nMKVL",
            apart(false, true, UnlikeLetters::Start),
        ),
        (
            "gb|AB000001.1|",
            "gb|AB000001.1|NAMEA",
            "b\nMKVLK",
            apart(true, false, UnlikeLetters::Other),
        ),
        ("gb|AB000001.1|", "emb|AB000001.1|", "b\nMKVLA", Apart::No),
        (
            "gb|AB000001.1|ref|NP_1.1|",
            "ref|NP_1.1|",
            "b\nMKVLA",
            Apart::No,
        ),
        ("lcl|q1", "lcl|q1", "b\nMKVLA", Apart::No),
    ] {
        let fasta = format!(">{first} a\nMKVLA\n>{second} {rest}\n");
        let mut records = parsed_records(fasta.as_bytes());
        let mut view = records.pop().unwrap();
        let (own, earlier) = (view.believed().unwrap().ids.clone(), records.pop().unwrap());
        // Set up twice, as a batch's view is again for its report.
        for _ in 0..2 {
            repeat.set_up_view(&mut view, &earlier, false);
        }
        let shown = &earlier.believed().unwrap().ids;
        assert_eq!(&view.believed().unwrap().ids, shown, "{second}");
        for record in [&view, &view.cut(1, 4)] {
            let scope = record.scope_believed().unwrap();
            assert_eq!(scope.apart, apart, "{second}");
            let ids = if apart == Apart::No { shown } else { &own };
            assert_eq!(&scope.ids, ids, "{second}");
        }
    }
}

/// `RepeatQuery::set_up_view` of `>ref|NP_000001.1| q two` over the earlier
/// `>gb|AB000001.1|ref|NP_000001.1| q one` of its scope: the reports show the earlier record's id
/// with its title (`Query= AB000001.1 q one`, the XML family's query id `AB000001.1`; NCBI BLAST+
/// 2.17.0, line RG-KB item 7e), while the record's own local id stays the run's key of the query.
#[test]
fn a_repeats_view_shows_the_earlier_records_id_and_keeps_its_own_local_id() {
    use super::RepeatQuery;
    let mut records = parsed_records(
        b">gb|AB000001.1|ref|NP_000001.1| q one\nMKVLAMKVLA\n>ref|NP_000001.1| q two\nMKVLA\n",
    );
    let mut view = records.pop().unwrap();
    let first = records.pop().unwrap();
    assert_eq!(&*view.names().query_id(), b"NP_000001.1");
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 10,
    };
    repeat.set_up_view(&mut view, &first, false);
    assert_eq!(view.local_id, "NP_000001.1");
    assert_eq!(&*view.names().query_id(), b"AB000001.1");
    assert_eq!(&*view.names().query_id(), &*first.names().query_id());
    assert_eq!(&*view.query_line(), b"AB000001.1 q one");
}

/// A batch that NCBI's check stops (`add_stopped_batch`) adds its repeats to the scopes but not
/// its notes of the held XML reports, which no result of the batch comes to format.
#[test]
fn a_stopped_batch_adds_its_repeats_and_leaves_the_held_notes() {
    use super::{QueryScopeSpan, QueryScopes};
    let first = parsed_records(b">ref|NP_000001.1| first\nMKV\n>ref|np_000001.1| second\nMKVL\n");
    let third = parsed_records(b">ref|NP_000001.1| c\nMK\n");
    let mut stopped = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    stopped.add_batch(&first, &[false; 2], 0).unwrap();
    assert_eq!(
        QueryScopes::repeats_in(Some(&stopped), 0..9),
        [repeat_of(1, Some(3), 0, 3)]
    );
    let held_before = format!("{:?}", stopped.held);
    stopped.add_stopped_batch((&third, &[false]), 0..1, 2);
    assert_eq!(format!("{:?}", stopped.held), held_before);
    // The same batch added as a searched one changes the notes: the test is not vacuous.
    let mut added = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    added.add_batch(&first, &[false; 2], 0).unwrap();
    added.add_batch(&third, &[false], 2).unwrap();
    assert_ne!(format!("{:?}", added.held), held_before);
    assert_eq!(
        QueryScopes::repeats_in(Some(&stopped), 0..9),
        [repeat_of(1, Some(3), 0, 3), repeat_of(2, None, 0, 3)]
    );
    assert_eq!(
        QueryScopes::repeats_in(Some(&stopped), 0..9),
        QueryScopes::repeats_in(Some(&added), 0..9)
    );
    // A stopped batch whose own set-up would fail (a repeat read past the end, alone) puts its
    // repeats in the scopes through its refusal.
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    scopes
        .add_batch(&parsed_records(b">q1\nMK\n"), &[false], 0)
        .unwrap();
    let held_before = format!("{:?}", scopes.held);
    scopes.add_stopped_batch((&parsed_records(b">q1\nMKV\n"), &[false]), 0..1, 1);
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..9),
        [repeat_of(1, Some(2), 0, 2)]
    );
    assert_eq!(format!("{:?}", scopes.held), held_before);
}

/// The batch's error of deltablast's PSSM engine (`deltablast_pssm_error`): the first query in
/// batch order that has no letters (`Bad argument`) or was read past its earlier record's end
/// (`Gap found`), at the query's number in the run (`first` + its place in the batch).
#[test]
fn the_pssm_engine_fails_at_the_first_query_without_letters_or_read_past_its_earlier_record() {
    use crate::blastinput::fasta_reader::FastaRecord;
    let batch = |letters: [&[u8]; 3]| -> Vec<FastaRecord> {
        letters
            .iter()
            .enumerate()
            .map(|(at, letters)| FastaRecord::new(format!("Query_{}", at + 6), b"", letters))
            .collect()
    };
    let gap = "LOSAT engine error: Gap found in query sequence\n";
    let bad = "LOSAT engine error: Bad argument to function detected\n";
    let full = batch([b"MKV", b"MKV", b"MKV"]);
    let past = |query: usize| [repeat_of(query, Some(2), 0, 2)];
    // The error comes with its query, counted from the batch's first (`SetUpStop::at`).
    let at = |result: Option<(usize, anyhow::Error)>, query: usize| {
        let (at, error) = result.expect("the batch's set-up error");
        assert_eq!(at, query);
        error
    };
    // The batch starts at the run's query 5: its second query is the run's 6.
    expect_native_error(
        &at(super::deltablast_pssm_error(&full, 5, &past(6)), 1),
        gap,
    );
    // A repeat of another batch, or one read within its earlier record's letters, is no failure.
    assert!(super::deltablast_pssm_error(&full, 5, &past(1)).is_none());
    assert!(super::deltablast_pssm_error(&full, 5, &[repeat_of(6, None, 0, 5)]).is_none());
    assert!(super::deltablast_pssm_error(&full, 0, &past(6)).is_none());
    // The first in batch order fails: the repeat before the empty record, or the reverse.
    let empty_after = batch([b"MKV", b"MKV", b""]);
    expect_native_error(
        &at(super::deltablast_pssm_error(&empty_after, 5, &past(6)), 1),
        gap,
    );
    let empty_before = batch([b"MKV", b"", b"MKV"]);
    expect_native_error(
        &at(super::deltablast_pssm_error(&empty_before, 5, &past(7)), 1),
        bad,
    );
}

/// `repeats_in` gives the repeats of the searched queries in a range of the run's numbers.
#[test]
fn repeats_are_found_in_a_range_of_the_runs_queries() {
    use super::QueryScopes;
    let scopes = scopes_of("BLASTP", &[b">q1\nMKVLA\n>q1\nMK\n>q2\nMKV\n>q1\nMKV\n"]);
    let (r1, r3) = (repeat_of(1, None, 0, 5), repeat_of(3, None, 0, 5));
    let in_range = |queries| QueryScopes::repeats_in(Some(&scopes), queries).to_vec();
    assert!(in_range(0..1).is_empty());
    assert_eq!(in_range(1..2), [r1]);
    assert_eq!(in_range(2..4), [r3]);
    assert_eq!(in_range(0..4), [r1, r3]);
    assert!(in_range(4..9).is_empty());
    // A range that ends before it starts holds none (and does not panic).
    assert!(in_range(std::ops::Range { start: 3, end: 1 }).is_empty());
    assert!(QueryScopes::repeats_in(None, 0..9).is_empty());
}

/// Which programs NCBI's search goes on with past the repeats of a batch whose set-up passes:
/// every program but PSIBLAST, which meets only those read within the earlier record's letters.
#[test]
fn only_psiblast_stops_at_a_repeat_read_past_its_earlier_record() {
    let within = repeat_of(1, None, 0, 5);
    let past = repeat_of(2, Some(5), 0, 5);
    for program in ["BLASTP", "BLASTX", "TBLASTN", "RPSTBLASTN", "DELTABLAST"] {
        for repeats in [&[][..], &[within][..], &[past][..], &[within, past][..]] {
            assert!(super::follows_repeats(program, repeats), "{program}");
        }
    }
    assert!(super::follows_repeats("PSIBLAST", &[]));
    assert!(super::follows_repeats("PSIBLAST", &[within]));
    assert!(!super::follows_repeats("PSIBLAST", &[past]));
    assert!(!super::follows_repeats("PSIBLAST", &[within, past]));
    assert!(!super::follows_repeats("PSIBLAST", &[past, within]));
}

/// The input records whose ids a later record repeats, once each and ascending.
#[test]
fn the_records_a_later_record_repeats_are_listed_once_in_order() {
    use super::repeated_earlier;
    let list = |fasta: &[u8]| repeated_earlier(&parsed_records(fasta), "BLASTP");
    assert_eq!(list(b">a x\nMKV\n>b x\nMKV\n>a y\nMKV\n>a z\nMKV\n"), [0]);
    assert_eq!(list(b">x\nMK\n>q1\nMK\n>y\nMK\n>q1\nMKV\n"), [1]);
    // Two repeated ids, met in the order b, a: ascending.
    assert_eq!(list(b">a\nMK\n>b\nMK\n>b\nMK\n>a\nMK\n"), [0, 1]);
    assert!(list(b">a\nMK\n>b\nMK\n>c\nMK\n").is_empty());
    // Records read without `-parse_deflines` have no ids to repeat.
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let mut source = FastaInputSource::from_bytes(
        b">a\nMK\n>a\nMK\n",
        ReaderConfig::query("BLASTP", true, false),
    );
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    assert!(repeated_earlier(&records, "BLASTP").is_empty());
}

/// Compact 32-bit `QueryScope::letters` storage preserves exact `usize` lengths including the
/// `u32::MAX` sentinel boundary and larger 64-bit lengths without heap allocation on normal sizes.
#[test]
fn query_scope_compact_letters_preserves_small_and_overflow_lengths() {
    let mut scope = super::QueryScope::default();
    scope.note_letters((0, 0));
    scope.note_letters((1, 60));
    scope.note_letters((2, (u32::MAX - 1) as usize));
    assert!(scope.long_letters.is_empty());
    assert_eq!(scope.letter_count(0), 0);
    assert_eq!(scope.letter_count(1), 60);
    assert_eq!(scope.letter_count(2), (u32::MAX - 1) as usize);

    scope.note_letters((3, u32::MAX as usize));
    assert_eq!(scope.letter_count(3), u32::MAX as usize);
    #[cfg(target_pointer_width = "64")]
    {
        let huge = (u32::MAX as usize) + 12345;
        scope.note_letters((4, huge));
        assert_eq!(scope.letter_count(4), huge);
        scope.note_letters((4, huge + 1));
        assert_eq!(scope.letter_count(4), huge + 1);
    }
}

/// The `QueryBatches` of deltablast's `fasta`, every record searched, read in batches of `batch`
/// records with the run's scopes (`-parse_deflines`).
fn scoped_batches(fasta: &[u8], batch: usize) -> super::QueryBatches {
    let records = parsed_records(fasta);
    let mut scopes = super::QueryScopes::new(super::QueryScopeSpan::Run, "DELTABLAST");
    for (n, chunk) in records.chunks(batch).enumerate() {
        scopes
            .add_batch(chunk, &vec![false; chunk.len()], n * batch)
            .unwrap();
    }
    super::QueryBatches {
        warnings: vec![Vec::new(); records.len()],
        input_done: records.len(),
        searched_done: records.len(),
        starts: (0..records.len())
            .step_by(batch)
            .map(|start| (start, start))
            .collect(),
        stop: None,
        stop_batch: None,
        query_scopes: Some(scopes),
        scope_refusal: false,
        stop_set_up: None,
        xml_refusals: Vec::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2394
/// `QueryBatches::dropped_run` and `held_lead` of `fasta` read in batches of `batch` records
/// (`-parse_deflines`): for each batch, its trailing joined run, and the first query of the held
/// report of each query.
fn dropped_runs(fasta: &[u8], batch: usize) -> (Vec<std::ops::Range<usize>>, Vec<usize>) {
    let records = parsed_records(fasta);
    let batches = scoped_batches(fasta, batch);
    let runs = batches
        .starts
        .iter()
        .map(|&(_, first)| {
            let run = batches.dropped_run(batches.searched_span(first));
            assert!((0..records.len())
                .all(|query| run.contains(query) == run.queries().contains(&query)));
            run.queries()
        })
        .collect();
    let leads = (0..records.len())
        .map(|query| batches.held_lead(query))
        .collect();
    (runs, leads)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2394
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:141-156
/// R7a defect C (line RG-XT item X7-2c, R7c): the XML2 and JSON report that NCBI makes after it
/// dropped a batch holds the batch's trailing run of results whose Seq-ids match the run's first
/// (`CSeq_id::Match`: an accession without a version matches each of its versions), so every query of that run is written
/// after the drop with the run's first as the report's query: runs of 1, 2 and 3 queries, a query
/// of another Seq-id between, a third that matches the second but not the run's first, and a run
/// whose first is in an earlier batch.
#[test]
fn a_batch_ends_with_the_trailing_run_of_queries_that_join_one_held_report() {
    // A run of one: the last query's Seq-id is not the one before it.
    let one: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000002.1| b\nMKV\n";
    assert_eq!(dropped_runs(one, 2), (vec![1..2], vec![0, 1]));
    // A run of two: the unversioned accession matches the versioned one before it.
    let two: &[u8] =
        b">ref|NP_000002.1| a\nMKV\n>ref|NP_000001.1| b\nMKV\n>ref|NP_000001| c\nMKV\n";
    assert_eq!(dropped_runs(two, 3), (vec![1..3], vec![0, 1, 1]));
    // A run of three, the whole batch: an unversioned first matches every version.
    let three: &[u8] =
        b">ref|NP_000001| a\nMKV\n>ref|NP_000001.1| b\nMKV\n>ref|NP_000001.2| c\nMKV\n";
    assert_eq!(dropped_runs(three, 3), (vec![0..3], vec![0, 0, 0]));
    // A query of another Seq-id between: the third matches the first, but leads its own report.
    let between: &[u8] =
        b">ref|NP_000001.1| a\nMKV\n>ref|NP_000002.1| b\nMKV\n>ref|NP_000001| c\nMKV\n";
    assert_eq!(dropped_runs(between, 3), (vec![2..3], vec![0, 1, 2]));
    // The third matches the second (unversioned) but not the run's first (another version): NCBI
    // joins by the first held result's Seq-id, so the third leads the batch's last report.
    let other_version: &[u8] =
        b">ref|NP_000001.1| a\nMKV\n>ref|NP_000001| b\nMKV\n>ref|NP_000001.2| c\nMKV\n";
    assert_eq!(dropped_runs(other_version, 3), (vec![2..3], vec![0, 0, 2]));
    // Batches of one: the second batch's query joins the held report of the first's, whose run
    // is the batch's one query, under the first query's report.
    let pair: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000001| b\nMKV\n";
    assert_eq!(dropped_runs(pair, 1), (vec![0..1, 1..2], vec![0, 0]));
    // Batches [a b] [c d]: c joins the report of a, which the first batch's end held; d, of another
    // Seq-id, is the second batch's run.
    let across: &[u8] = b">ref|NP_000001| a\nMKV\n>ref|NP_000001.1| b\nMKV\n\
        >ref|NP_000001.2| c\nMKV\n>ref|NP_000002.1| d\nMKV\n";
    assert_eq!(
        dropped_runs(across, 2),
        (vec![0..2, 3..4], vec![0, 0, 0, 3])
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:466-540
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2401
/// R7c3 (line RG-XT item X7-2c, R7a defect C with rounds, `-num_iterations 0`): the first query's
/// later rounds, formatted after every round 1 of its batch, join the report of the batch's
/// trailing round-1 run where the first query's Seq-id matches that report's lead's
/// (`QueryBatches::rounds_join`, the batch's whole run from its first query or a run of a later
/// lead), else lead their own; the report shows the first query of its lead's batch whose Seq-id
/// matches the lead's (`QueryBatches::report_query`: that first query in R7c3 cells `b2`/`b4`,
/// the lead itself where the report starts in an earlier batch as in R7c cell `k1`).
#[test]
fn with_rounds_the_first_query_joins_the_trailing_runs_report_where_its_id_matches_the_lead() {
    // [ref|A.1|, ref|A|] (R7c3 `qc`): the run is the whole batch, from its first query.
    let whole: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000001| b\nMKV\n";
    let mut batches = scoped_batches(whole, 2);
    assert!(batches.rounds_join(0..2));
    assert_eq!(batches.dropped_run(0..2).queries(), 0..2);
    // Without `-parse_deflines` (no scopes), each query's generated local id is its own.
    let scopes = batches.query_scopes.take();
    assert!(!batches.rounds_join(0..2));
    assert_eq!(batches.report_query(1), 1);
    assert_eq!(batches.rounds_dropped_run(0..2, Some(true)), None);
    batches.query_scopes = scopes;
    // Every round 1 is in the report, with or without the first query's later rounds.
    let run = Some(batches.dropped_run(0..2));
    for first_aligned in [None, Some(true), Some(false)] {
        assert_eq!(batches.rounds_dropped_run(0..2, first_aligned), run);
    }
    assert_eq!(batches.report_query(batches.held_lead(1)), 0);
    // [ref|A.1|, lcl|x, ref|A|] (`qL1`): the run is its lead `ref|A|` alone, whose Seq-id the
    // first query's matches; the report shows that first query, not the lead.
    let later_lead: &[u8] = b">ref|NP_000001.1| a\nMKV\n>lcl|x b\nMKV\n>ref|NP_000001| c\nMKV\n";
    let batches = scoped_batches(later_lead, 3);
    assert!(batches.rounds_join(0..3));
    assert_eq!(batches.dropped_run(0..3).queries(), 2..3);
    assert_eq!(batches.held_lead(2), 2);
    assert_eq!(batches.report_query(2), 0);
    assert_eq!(
        batches.rounds_dropped_run(0..3, Some(true)),
        Some(batches.dropped_run(0..3))
    );
    // [lcl|x, ref|A.1|, ref|A.1|] (`qT`): the first query's Seq-id is another; its later rounds
    // lead their own report.
    let other_first: &[u8] = b">lcl|x a\nMKV\n>ref|NP_000001.1| b\nMKV\n>ref|NP_000001.1| c\nMKV\n";
    let batches = scoped_batches(other_first, 3);
    assert!(!batches.rounds_join(0..3));
    assert_eq!(batches.dropped_run(0..3).queries(), 1..3);
    // The later rounds make the run's report in the scope, unless there are none.
    assert_eq!(batches.rounds_dropped_run(0..3, None), None);
    assert_eq!(batches.rounds_dropped_run(0..3, Some(true)), None);
    assert_eq!(
        batches.rounds_dropped_run(0..3, Some(false)),
        Some(batches.dropped_run(0..3))
    );
    assert_eq!(batches.report_query(batches.held_lead(2)), 1);
    // [lcl|x, ref|A|, ref|A.1|] (`qJ4`'s first batch): the run's lead is `ref|A|`, not its last.
    let lead_not_last: &[u8] = b">lcl|x a\nMKV\n>ref|NP_000001| b\nMKV\n>ref|NP_000001.1| c\nMKV\n";
    let batches = scoped_batches(lead_not_last, 3);
    assert!(!batches.rounds_join(0..3));
    assert_eq!(batches.dropped_run(0..3).queries(), 1..3);
    assert_eq!(batches.held_lead(2), 1);
    // Batches [lcl|y, ref|A|] [ref|A.1|, ref|A.2|]: the second batch joins the report of `ref|A|`,
    // its lead in the first batch, which the report shows (`k1`'s form); the second batch's first
    // query matches that lead, so its later rounds join that report too.
    let earlier_lead: &[u8] = b">lcl|y a\nMKV\n>ref|NP_000001| b\nMKV\n\
        >ref|NP_000001.1| c\nMKV\n>ref|NP_000001.2| d\nMKV\n";
    let batches = scoped_batches(earlier_lead, 2);
    assert!(!batches.rounds_join(0..2));
    assert!(batches.rounds_join(2..4));
    assert_eq!(batches.dropped_run(2..4).queries(), 2..4);
    assert_eq!(batches.held_lead(3), 1);
    assert_eq!(batches.report_query(1), 1);
    // A batch of one query: its later rounds follow its round 1 without `rounds_join`.
    let one: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000001| b\nMKV\n";
    let batches = scoped_batches(one, 1);
    assert!(!batches.rounds_join(0..1));
    assert!(!batches.rounds_join(1..2));
}

// Line RG-XT item qloc-ownid (review RVQLJ N4): what a lookup takes at a report, by the keys of the
// queries that the run's scope holds then, those that a range skips too (`QueryScopes::taken_at`).
#[test]
fn a_lookup_takes_what_the_run_holds_at_its_report() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::ReportedKeys;
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    // By batch: another id; a skipped version of the accession and a searched other id; the id.
    let batches: [(&[u8], &[bool], usize); 3] = [
        (b">lcl|q0\nMKV\n", &[false], 0),
        (b">gb|KCW91004.1|\nMKV\n>lcl|q1\nMKV\n", &[true, false], 1),
        (b">gb|KCW91004|\nMKV\n", &[false], 2),
    ];
    for (fasta, skipped, first) in batches {
        (scopes.add_batch(&parsed_records(fasta), skipped, first)).unwrap();
    }
    let record = &parsed_records(b">gb|KCW91004|\nMKV\n")[0];
    let keys = ReportedKeys::of(&record.believed().unwrap().ids[0], None);
    let taken = |query| scopes.taken_at(query, &keys.own, &keys.weak);
    assert_eq!(
        [taken(0), taken(1), taken(2)],
        [None, Some(true), Some(false)]
    );
}

// Line RG-XT item X7-6 fix round F2 (review R-a2 of #1991, B2): deltablast's round 1 reports each
// record of a `-subject` set as a call of its own, whose HSP lists name it as subject 0
// (`psi_round::subject_results`): each call's finds are its record's alone, at index 0, so a
// found record that is not the set's first is checked, and no other record's find is read for it.
#[test]
fn a_subject_sets_finds_of_one_record_name_it_as_subject_zero() {
    use super::SubjectFinds;
    use crate::report::query_bioseq::{Named, OfSeveral};
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    let local = |id: &str| ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec()));
    let set = SubjectFinds {
        finds: vec![1, 3],
        named: vec![
            (local("s1"), OfSeveral::Refused),
            (local("s3"), OfSeveral::FirstAdded),
        ],
        queries: vec![0, 2],
        twins: vec![3],
        asks_always: true,
        archived: vec![(1, 0), (3, 2)],
        ..SubjectFinds::default()
    };
    assert_eq!(set.queries(), &[0, 2]);
    assert_eq!(set.archived(), &[(1, 0), (3, 2)]);
    let one = set.of_one(3);
    assert_eq!(one.finds(), &[0]);
    assert!(one.queries().is_empty() && one.archived().is_empty());
    assert_eq!(one.named(0), Some(&local("s3")));
    assert_eq!(one.named(3), None);
    // A record that a query repeats stays one there (`SubjectFinds::check_name`).
    assert!(matches!(one.check_name(0), Some(Named::Twin(id)) if *id == local("s3")));
    assert!(matches!(
        set.of_one(1).check_name(0),
        Some(Named::Record(..))
    ));
    assert_eq!(set.of_one(1).named(0), Some(&local("s1")));
    // ... with whether a find of several queries is written.
    let of_several = SubjectFinds {
        twins: Vec::new(),
        ..set.clone()
    };
    let several = |subject| match of_several.of_one(subject).check_name(0) {
        Some(Named::Record(_, several)) => Some(several),
        _ => None,
    };
    assert_eq!(several(1), Some(OfSeveral::Refused));
    assert_eq!(several(3), Some(OfSeveral::FirstAdded));
    for subject in [0, 2, 4, usize::MAX] {
        let none = set.of_one(subject);
        assert!(none.finds().is_empty(), "{subject}");
        assert_eq!(none.named(0), None, "{subject}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (cited at
// `QueryScopeSpan`): outfmt 5 keeps the run's scope, the other formats one batch's.
// Line RG-XT item X7-2h V1: a database search's reader meets in a later batch a record whose ids
// meet an earlier batch's record (`BatchCount::later_batch_meets_earlier`), the one condition on
// which a call of outfmt 5 and a format of one batch's scope searches them apart
// (`api::local_blast::ReportOutputs::search_spans_apart`): own, weak and several finds across
// batches (several and other-kind finds in any batch after the first); none within a batch,
// with generated ids, without ids of the deflines, or without a repeat; BLASTN's mixed sizes past
// their first batch; a record that `-query_loc` skips adds nothing to its batch.
#[test]
fn a_later_batch_meets_an_earlier_batchs_record_only_across_batches() {
    use super::{BatchCount, BatchSizeMixer, LoopBatchSizes};
    use crate::blastinput::seq_range::SequenceRange;
    let meets_in = |program, fasta: &[u8], sizes: LoopBatchSizes, range| {
        BatchCount::later_batch_meets_earlier(program, true, &parsed_records(fasta), range, || {
            Ok(sizes)
        })
    };
    let meets = |fasta: &[u8], sizes: LoopBatchSizes, range: Option<SequenceRange>| {
        meets_in("BLASTP", fasta, sizes, range)
    };
    let fixed = LoopBatchSizes::Fixed;
    let own = b">q1 a\nMKVLA\n>q2\nMKV\n>q1 b\nMK\n";
    // q1 fills the first batch of 5 letters: the second q1 is a later batch's.
    assert!(meets(own, fixed(5), None));
    // One batch: the repeat meets a record of its own batch.
    assert!(!meets(own, fixed(100), None));
    // No repeated id, each record a batch; the sizes are not read (BLASTN's would open the
    // database).
    assert!(!meets(b">q1\nMKVLA\n>q2\nMKV\n>q3\nMK\n", fixed(1), None));
    assert!(!BatchCount::later_batch_meets_earlier(
        "BLASTP",
        true,
        &parsed_records(b">q1\nMKVLA\n>q2\nMKV\n>q3\nMK\n"),
        None,
        || -> anyhow::Result<LoopBatchSizes> { panic!("the sizes of a run without a repeat") },
    ));
    // Without ids of the deflines no record meets another.
    let records = parsed_records(own);
    assert!(!BatchCount::later_batch_meets_earlier(
        "BLASTP",
        false,
        &records,
        None,
        || Ok(fixed(1)),
    ));
    // A size that does not convert: the search fails before its batches.
    assert!(!BatchCount::later_batch_meets_earlier(
        "BLASTP",
        true,
        &records,
        None,
        || Err(anyhow::anyhow!("BATCH_SIZE")),
    ));
    // (Each first record fills a batch of 5 letters alone.) A meeting that finds no one earlier
    // record counts in a later batch (the call searches
    // apart, each format's run alone), not in the first, which no earlier batch precedes:
    // BLASTN's accession without its version meets the earlier record with one (`Meets::Other`;
    // another Bioseq to the other programs' scope), a name without its accession the earlier
    // record with both, and the ids of the third record find the records of two batches before
    // (several).
    let version = b">ref|NM_000001.1| a\nMKVLAMKVLA\n>ref|NM_000001| b\nMKV\n";
    assert!(meets_in("BLASTN", version, fixed(5), None));
    assert!(!meets_in("BLASTN", version, fixed(100), None));
    assert!(!meets(version, fixed(5), None));
    let name = b">sp|P12345|NAMEA_HUMAN a\nMKVLAMKVLA\n>sp||NAMEA_HUMAN b\nMKV\n";
    assert!(meets(name, fixed(5), None));
    assert!(!meets(name, fixed(100), None));
    let several = b">lcl|q1 a\nMKVLAMKVLA\n>gi|5 b\nMKVLAMKVLA\n>gi|5|lcl|q1 c\nMK\n";
    assert!(meets(several, fixed(5), None));
    assert!(!meets(several, fixed(100), None));
    // A superset-only meeting: the other-kind keys find `gb||NAMEA_HUMAN` for the name of
    // `sp|P0C000|NAMEA_HUMAN`, which NCBI's weak match does not take (`relation::weak_match_holds`):
    // it counts too, in a later batch, so the call searches apart, which writes each format as its
    // run alone in either case.
    let superset = b">sp|P0C000|NAMEA_HUMAN a\nMKVLAMKVLA\n>gb||NAMEA_HUMAN b\nMKV\n";
    assert!(meets(superset, fixed(5), None));
    assert!(!meets(superset, fixed(100), None));
    // Generated ids: records whose deflines have no id of their own (`Query_N`, believed none)
    // meet no record, under -parse_deflines too, and records read without it have no ids.
    assert!(!meets(b">\nMKVLA\n>\nMKV\n", fixed(1), None));
    let unparsed = {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = ReaderConfig::query("BLASTP", true, false);
        let mut source = FastaInputSource::from_bytes(b">q1 a\nMKVLA\n>q1 b\nMKV\n", config);
        read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    assert!(!BatchCount::later_batch_meets_earlier(
        "BLASTP",
        true,
        &unparsed,
        None,
        || Ok(fixed(1)),
    ));
    // BLASTN's application's sizes follow the search past the first batch (6 letters here):
    // a repeat within it is of one batch; one past it may be of a later batch.
    let mixed = || LoopBatchSizes::Mixed {
        size: 6,
        mixer: BatchSizeMixer::new(100),
    };
    assert!(!meets(
        b">q1 a\nMKV\n>q1 b\nMK\n>q2\nMKVLAMKVLA\n",
        mixed(),
        None
    ));
    assert!(meets(
        b">q2\nMKVLAMK\n>q1 a\nMKV\n>q1 b\nMK\n",
        mixed(),
        None
    ));
    // A record that `-query_loc` skips (its range starts past its end) joins the scope and adds
    // nothing: q1's repeat after q2 fills one batch of 6 with them; counted, q1 and q2 fill it.
    let skipping = b">q1 a\nM\n>q2\nMKVLA\n>q1 b\nMKVLAMKVLA\n";
    let range = Some(SequenceRange { from: 2, to: 3 });
    assert!(!meets(skipping, fixed(6), range));
    assert!(meets(skipping, fixed(6), None));
}

/// The batches of `batch` letters of the queries `queries` (FASTA texts) after the finds of the
/// `-subject` record `subject` are resolved for a tabular run of `program`
/// (`QueryBatches::resolve_run_finds`), and the finds. `stops`: the last batch stops the run at its
/// set-up (a query without letters), not searched, and its queries are in the scope.
fn run_with_subject(
    subject: &str,
    queries: &[&str],
    read: (usize, bool),
    program: (crate::blastinput::app::Program, &'static str),
) -> (super::QueryBatches, Option<super::SubjectFinds>) {
    let table = vec![crate::report::query_bioseq::FoundWriter::Table(None)];
    let mut refusals = [crate::api::local_blast::FormatRefusal::FailsCall];
    run_of_formats(subject, queries, read, program, (table, &mut refusals))
}

/// [`run_with_subject`] of a call of the reports `writers`, each refused as `refusals` tell.
fn run_of_formats(
    subject: &str,
    queries: &[&str],
    (batch, stops): (usize, bool),
    (program, name): (crate::blastinput::app::Program, &'static str),
    (writers, refusals): (
        Vec<crate::report::query_bioseq::FoundWriter<'_>>,
        &mut [crate::api::local_blast::FormatRefusal],
    ),
) -> (super::QueryBatches, Option<super::SubjectFinds>) {
    use crate::report::query_bioseq::{FoundWriters, SearchReads, WrittenFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let fasta = queries.concat();
    let mut batches = scoped_batches(fasta.as_bytes(), batch);
    if stops {
        let (input, searched) = batches.starts.pop().unwrap();
        (batches.input_done, batches.searched_done) = (input, searched);
    }
    let input = parsed_records(fasta.as_bytes());
    let subjects = parsed_records(subject.as_bytes());
    let scope = std::sync::Arc::new(IdScope::new());
    let protein_subject = program != crate::blastinput::app::Program::Tblastn;
    for (records, role, protein) in [
        (&subjects, "subject", protein_subject),
        (&input, "query", true),
    ] {
        for record in records.iter() {
            let mark = RecordMark::new(&record.title, protein, record.seq(), std::iter::empty());
            scope.add_record(&record.believed().unwrap().ids, Some(mark), role);
        }
    }
    // A run that finds a record notes its ids.
    let scopes = batches.query_scopes.take();
    batches.query_scopes = scopes.map(|scopes| scopes.with_subject_ids(Some(&scope)));
    let parsed = crate::report::db_subject::parsed_records(
        subjects
            .iter()
            .map(|record| (record.believed(), &record.title[..])),
        false,
    );
    let writers = FoundWriters {
        program,
        writers,
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let finds = batches.resolve_run_finds(&scope, &parsed, &input, (&writers, refusals), name);
    (batches, finds)
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
// A run that reads its queries before it searches stops at the batch of the first query that a
// `-subject` record is found as, where that query is of a later batch than the first and where a
// query of a later batch has the record's id itself with other contents: no batch from there on is
// reported. One with the record's contents stops nothing (`SubjectFinds::twins`).
#[test]
fn a_run_stops_at_the_batch_of_the_first_query_that_a_subject_record_is_found_as() {
    const SUBJECT: &str = ">gb|KCW91004| s\nMKVLA\n";
    const VERSIONED: &str = ">gb|KCW91004.1| a\nMKVLAW\n";
    const OTHER: &str = ">gb|KCW91004| b\nMKVLAY\n";
    let (qa, qb) = (">qa\nMKV\n", ">qb\nMKV\n");
    // Each batch's (first input record, first searched query) that stays, the finds, and the id
    // that the refusal names.
    let run_stopped = |queries: &[&str], batch: usize, stops: bool| {
        let program = (crate::blastinput::app::Program::Blastp, "BLASTP");
        let (batches, finds) = run_with_subject(SUBJECT, queries, (batch, stops), program);
        let named = batches.stop.map(|(_, error)| error.to_string());
        assert_eq!(batches.searched_done, batches.input_done);
        let finds = finds.map(|finds| finds.finds().to_vec());
        (batches.starts, batches.searched_done, finds, named)
    };
    let run = |queries: &[&str], batch: usize| run_stopped(queries, batch, false);
    let refusal = crate::seqid::id_scope::subject_find_refusal(
        &parsed_records(VERSIONED.as_bytes())[0]
            .believed()
            .unwrap()
            .ids[0],
        "BLASTP",
    )
    .to_string();
    let stopped =
        |starts: Vec<(usize, usize)>, done: usize| (starts, done, None, Some(refusal.clone()));
    assert_eq!(run(&[qa, VERSIONED, OTHER], 1), stopped(vec![(0, 0)], 1));
    assert_eq!(run(&[VERSIONED, qa, OTHER], 1), stopped(vec![], 0));
    assert_eq!(run(&[VERSIONED, qa, OTHER], 2), stopped(vec![], 0));
    assert_eq!(
        run_stopped(&[VERSIONED, OTHER], 1, true),
        stopped(vec![], 0)
    );
    assert_eq!(
        run_stopped(&[qa, VERSIONED, OTHER], 1, true),
        stopped(vec![(0, 0)], 1)
    );
    assert_eq!(
        run(&[qa, VERSIONED, SUBJECT], 1),
        (vec![(0, 0), (1, 1), (2, 2)], 3, Some(vec![0]), None)
    );
    // Found weakly as two queries of later batches: every batch is searched, and the reports'
    // `check` refuses the find where one reports the record.
    let second = ">gb|KCW91004.2| c\nMKVLAF\n";
    assert_eq!(
        run(&[qa, VERSIONED, second], 1),
        (vec![(0, 0), (1, 1), (2, 2)], 3, Some(vec![0]), None)
    );
    // Found as a query of the first batch, which no later query hides: every batch is searched.
    assert_eq!(
        run(&[VERSIONED, qa, qb], 2),
        (vec![(0, 0), (2, 2)], 3, Some(vec![0]), None)
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:466-492
// TBLASTN stops at the batch of the later query that has the `-subject` record's id, not at that of
// the query that NCBI finds the record as: NCBI's remap ends the run after an earlier batch's
// search (`eBadAlignment`, exit 255: `tblastn -query (gb|KCW91004.1|, gb|KCW91004|) -subject
// (gb|KCW91004|) -parse_deflines` with one query a batch). The batches between refuse the record
// where they report it, and always in the archive, which holds every subject.
#[test]
fn a_tblastn_run_searches_the_batches_before_a_later_query_with_a_subject_records_id() {
    const SUBJECT: &str = ">gb|KCW91004| s\nMKVLA\n";
    const VERSIONED: &str = ">gb|KCW91004.1| a\nMKVLAW\n";
    const OTHER: &str = ">gb|KCW91004| b\nMKVLAY\n";
    const QA: &str = ">qa\nMKV\n";
    let program = (crate::blastinput::app::Program::Tblastn, "TBLASTN");
    let id = &parsed_records(VERSIONED.as_bytes())[0];
    let refusal =
        crate::seqid::id_scope::subject_find_refusal(&id.believed().unwrap().ids[0], "TBLASTN")
            .to_string();
    // The queries, whether the last batch stops the run itself, the batches searched, and the
    // number of input records that the batches before the found query's hold.
    for (queries, stops, searched, before) in [
        (vec![VERSIONED, SUBJECT], false, 1, 0),
        (vec![VERSIONED, OTHER], false, 1, 0),
        (vec![VERSIONED, SUBJECT, QA], false, 1, 0),
        (vec![VERSIONED, QA, SUBJECT], false, 2, 0),
        (vec![QA, VERSIONED, SUBJECT], false, 2, 1),
        (vec![QA, VERSIONED, SUBJECT], true, 2, 1),
    ] {
        let (batches, finds) = run_with_subject(SUBJECT, &queries, (1, stops), program);
        assert_eq!(batches.starts.len(), searched, "{queries:?}");
        assert_eq!(batches.searched_done, searched, "{queries:?}");
        // A run that its last batch stops keeps that stop.
        let stop = batches.stop.map(|(_, error)| error.to_string());
        assert_eq!(stop, (!stops).then(|| refusal.clone()), "{queries:?}");
        let finds = finds.expect("a deferred record");
        assert!(finds.finds().is_empty() && !finds.is_empty(), "{queries:?}");
        let refused = |end: usize, archive: bool, reported: &[u32]| {
            finds
                .deferred_refusal(end, archive, reported.iter().copied(), "TBLASTN")
                .map(|error| error.to_string())
        };
        for end in 1..=searched {
            let shown = (end > before).then(|| refusal.clone());
            assert_eq!(refused(end, false, &[7, 0]), shown, "{queries:?} {end}");
            assert_eq!(refused(end, true, &[]), shown, "{queries:?} {end}");
            assert_eq!(refused(end, false, &[7]), None, "{queries:?} {end}");
        }
    }
    // Both queries of one batch, and the later query alone: a find of the query with the id itself,
    // refused at its batch, and nothing is deferred.
    let id = &parsed_records(SUBJECT.as_bytes())[0];
    let refusal =
        crate::seqid::id_scope::subject_find_refusal(&id.believed().unwrap().ids[0], "TBLASTN")
            .to_string();
    for (queries, batch, searched) in [
        (vec![VERSIONED, SUBJECT], 100, 0),
        (vec![QA, SUBJECT], 1, 1),
    ] {
        let (batches, finds) = run_with_subject(SUBJECT, &queries, (batch, false), program);
        let stop = batches.stop.map(|(_, error)| error.to_string());
        assert_eq!(stop, Some(refusal.clone()), "{queries:?}");
        assert_eq!(batches.starts.len(), searched, "{queries:?}");
        assert!(finds.is_none(), "{queries:?}");
    }
}

/// The ids of each of `texts` (separated by a space).
fn believed_all(texts: &str) -> Vec<crate::blastinput::fasta_reader::believed::BelievedIds> {
    let believed = |text: &str| {
        let ids = crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap();
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            ids.into_iter().flatten().collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    texts.split_whitespace().map(believed).collect()
}

/// The record of a query of the ids `ids`.
fn record_of(
    ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
) -> crate::report::query_bioseq::QueryRecordRef<'_> {
    crate::report::query_bioseq::QueryRecordRef {
        own: None,
        believed: Some(ids),
        local_id: "",
        title: b"",
        length: 3,
        letters: b"MKV",
        source: None,
    }
}

// Line RG-XT item X7-2g-R3: the first added of several queries, batch by batch, is that of the handles
// of every query read (`AddedHandles`): the queries that the index tells to have a key of the id are
// asked for alone, and none where a batch adds no such query. Their numbers are those of every query
// with a key, ascending (`QueryHolders::holding`).
#[test]
fn the_first_added_of_several_is_found_batch_by_batch() {
    use super::QueryHolders;
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::relation::{Found, OwnKeys, QueryFinds};
    let queries = believed_all(
        "lcl|a gb|KCW91004.1| lcl|b gb|KCW91004.1| lcl|A gb|KCW91004.2| gb|KCW91004.2| \
         lcl|c gb||NAMEA pir|AB1234| prf||NAM12 lcl|d gb|KCW91004.3|",
    );
    let records = believed_all(
        "lcl|a gb|KCW91004.1| gb|KCW91004.1|NAMEA gb|KCW91004| pir|AB1234|NAM12 lcl|c",
    );
    let records: Vec<_> = records
        .iter()
        .map(|ids| ParsedSubject::of_record(ids, b"record"))
        .collect();
    let mut holders = QueryHolders::default();
    let asked = std::cell::RefCell::new(Vec::new());
    let mut several = 0;
    for end in 1..=queries.len() {
        let index = super::index_for_finds(queries[..end].iter().map(|query| ("", Some(query))));
        let finds = QueryFinds::Index(&index);
        let of_item = |item: usize| {
            asked.borrow_mut().push(item);
            Some(record_of(queries.get(item)?))
        };
        holders.read_to(end, finds);
        for (at, subject) in (0..).zip(&records) {
            let (id, keys) = (subject.alignment_id(), subject.reported_keys());
            let ids_of = |item: usize| queries[item].ids.iter();
            let every = || (0..end).flat_map(|item| ids_of(item).map(move |id| (item, id)));
            let made = std::cell::OnceCell::new();
            let wanted = finds.first_added((&OwnKeys::of(id), id), &made, every, ids_of);
            let taken = holders.first_added(finds, (at, subject), end, &of_item);
            assert_eq!(taken, wanted, "{id:?} of {end}");
            let found = finds.found(keys);
            several += usize::from(matches!(found, Some(Found::Several { .. })));
            let of_keys: Vec<usize> = holders.holding(finds, &keys.own, 1..end).collect();
            let holds = |item: &usize| {
                ids_of(*item).any(|id| {
                    OwnKeys::of(id)
                        .keys()
                        .iter()
                        .any(|key| keys.own.contains(key))
                })
            };
            assert_eq!(of_keys, (1..end).filter(holds).collect::<Vec<_>>(), "{end}");
        }
    }
    assert!(several > 10, "{several}");
    let asked = asked.into_inner();
    assert!(!asked.contains(&2) && !asked.contains(&11), "{asked:?}");
}

// A find of several, one of which the caller does not give: no query is told, also of those that a
// later batch adds.
#[test]
fn a_query_that_is_gone_is_not_the_first_added() {
    use super::QueryHolders;
    use crate::seqid::relation::QueryFinds;
    let queries = believed_all("gb|KCW91004.1| gb|KCW91004.1|NAMEA lcl|a gb|KCW91004.1|NAMEA");
    let record = believed_all("gb|KCW91004.1|").remove(0);
    let subject = crate::report::db_subject::ParsedSubject::of_record(&record, b"record");
    let index = super::index_for_finds(queries.iter().map(|query| ("", Some(query))));
    let finds = QueryFinds::Index(&index);
    let taken = |holders: &mut QueryHolders, end: usize, first: usize| {
        holders.read_to(end, finds);
        holders.first_added(finds, (0, &subject), end, &|item| {
            (item >= first).then(|| record_of(&queries[item]))
        })
    };
    let mut holders = QueryHolders::default();
    assert_eq!([2, 4].map(|end| taken(&mut holders, end, 0)), [Some(0); 2]);
    let mut holders = QueryHolders::default();
    assert_eq!([2, 4].map(|end| taken(&mut holders, end, 1)), [None; 2]);
}
