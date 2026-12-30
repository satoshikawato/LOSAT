use super::{get_query_batch_size, BatchSizeMixer};
use crate::blastinput::seq_range::next_ranged_batch_end;
use crate::report::query_bioseq::HolderRecord;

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

/// The searched query `query` as the finds name it.
fn searched(query: usize) -> HolderRecord {
    HolderRecord::Searched(query)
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
    // The handles of the ids `ids`, as the count makes them (`BatchCount::count`).
    let made = crate::seqid::relation::RecordHandles::of;
    // The ids of a record with the one id `id`.
    let believed = |id: &ParsedSeqId| {
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            vec![id.clone()],
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    // The scope of the record `held` (number 0, 2 letters): by `add`, or by `add_after_refusal`
    // after a refusal.
    let holding = |held: &ParsedSeqId, program: &str, refused: bool| {
        let mut scope = QueryScope::default();
        if refused {
            assert!(!scope.add_after_refusal(None, one(held), &made(one(held)), (0, 2)));
        } else {
            assert!(!scope
                .add(
                    None,
                    (&believed(held), Meets::Other),
                    &made(one(held)),
                    (0, 2),
                    program,
                    program,
                )
                .unwrap());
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
                    scope.meets_with_keys(
                        None,
                        &believed(id),
                        &made(one(id)),
                        program,
                        &mut Vec::new()
                    ),
                    Meets::New,
                    "{id:?} {refused}"
                );
                assert!(!scope
                    .add(
                        None,
                        (&believed(id), Meets::Other),
                        &made(one(id)),
                        (1, 2),
                        program,
                        program
                    )
                    .unwrap());
            }
            let scope = holding(&pir_accession, program, refused);
            assert_eq!(
                scope.meets_with_keys(
                    None,
                    &believed(&pir_accession),
                    &made(one(&pir_accession)),
                    program,
                    &mut Vec::new()
                ),
                Meets::Repeat {
                    first: Some((0, 2))
                }
            );
            let mut scope = holding(&gb_named, program, refused);
            assert_eq!(
                scope.meets_with_keys(
                    None,
                    &believed(&gb_name),
                    &made(one(&gb_name)),
                    program,
                    &mut Vec::new()
                ),
                Meets::Other
            );
            let error = scope.add(
                None,
                (&believed(&gb_name), Meets::Other),
                &made(one(&gb_name)),
                (1, 2),
                program,
                program,
            );
            let error = error.unwrap_err().to_string();
            assert!(error.contains("with and without an accession"), "{error}");
            let mut scope = holding(&gb_named, program, refused);
            let meets = scope.meets_with_keys(
                None,
                &believed(&gb_unversioned),
                &made(one(&gb_unversioned)),
                program,
                &mut Vec::new(),
            );
            let added = scope.add(
                None,
                (&believed(&gb_unversioned), Meets::Other),
                &made(one(&gb_unversioned)),
                (1, 2),
                program,
                program,
            );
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

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 463
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:157-163
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1447
/// Probe of line RG-XT item pp-names-distinct-bioseq (NCBI BLAST+ 2.17.0, `-parse_deflines`; blastp
/// with `-subject`, the rows `db.ppn.*` in the other programs): a query whose ids an earlier query
/// of its scope has by their own key alone (`seqid::relation::QueryHandles`: the accession with
/// another name, release, alternative or version presence) is a Bioseq of its own: NCBI's reader
/// counts it by its own letters and searches them, as it does `lcl|05` after `lcl|5` (a string tag
/// with a leading zero, a key of its own, as before this item). One of the same handle
/// (a name in another case, `gb|` and `emb|` of an accession that packs, `pgp|` and `pat|`, the
/// Seq-loc id `gi|5` of both) counts the earlier record's; `gb|` and `emb|` of an accession that
/// does not pack (the WGS accession `JAAAAA010000001.1`, a prefix of six letters: two handles,
/// review 5 of the item, the rows `db.ppn.*.embwgs.*`) count their own. So does a record whose
/// other id is an earlier record's by its handle, where that one has the own key of each of its ids
/// (NCBI looks the Seq-loc id up alone); of two earlier records it stays LOSAT's refusal
/// (`Meets::Other`), as does one id twice by its own key in one record.
#[test]
fn a_query_of_another_handle_is_a_bioseq_of_its_own() {
    use super::{BatchCount, QueryScopeSpan, QueryScopes};
    // The ids of the first and the second record, and whether NCBI reads the second in the
    // first's letters.
    let cases: &[(&str, &str, bool)] = &[
        ("gb|KCW99999.1|KCNA", "gb|KCW99999.1|KCNB", false),
        ("gb|KCW99999.1|KCNA", "gb|KCW99999.1|", false),
        ("gb|KCW99999.1|", "gb|KCW99999.1|KCNB", false),
        ("gb|KCW99999.1|KCNA", "emb|KCW99999.1|KCNA", false),
        ("gb|KCW99999.1|KCNA", "dbj|KCW99999.1|KCNB", false),
        ("gb|KCW99999.1|", "ref|KCW99999.1|", false),
        ("ref|KCW99999.1|NA", "ref|KCW99999.1|NB", false),
        ("sp|KCW99999.1|NA_HUMAN", "sp|KCW99999.1|NB_HUMAN", false),
        ("sp|KCW99999.1|NA_HUMAN", "tr|KCW99999.1|NA_HUMAN", false),
        ("gb|KCW99999|KCNA", "gb|KCW99999|KCNB", false),
        ("tpg|KCW99999.1|", "tpe|KCW99999.1|", false),
        ("gb|JAAAAA010000001.1|", "emb|JAAAAA010000001.1|", false),
        ("lcl|5", "lcl|05", false),
        ("gnl|db|5", "gnl|db|05", false),
        ("gi|5|gb|KCW99999.1|KCNA", "gi|6|gb|KCW99999.1|KCNB", false),
        ("gi|5|gb|KCW99999.1|KCNA", "gb|KCW99999.1|KCNB", false),
        ("gb|KCW99999.1|KCNA", "gi|6|gb|KCW99999.1|KCNB", false),
        (
            "gb|KCW99999.1|KCNA|ref|NP_000001.1|NA",
            "gb|KCW99999.1|KCNB|ref|NP_000001.1|NA",
            false,
        ),
        ("gb|KCW99999.1|KCNA", "gb|KCW99999.1|kcna", true),
        ("gb|KCW99999.1|", "emb|KCW99999.1|", true),
        ("gb|KCW99999.1|", "gb|KCW99999.1|", true),
        ("gb|KCW99999.1|KCNA", "gb|KCW99999.1|KCNA", true),
        ("lcl|5", "lcl|5", true),
        ("gnl|db|5", "gnl|db|5", true),
        ("pat|US|RE33188|1", "pgp|US|RE33188|1", true),
        ("gi|5|gb|KCW99999.1|KCNA", "gi|5|gb|KCW99999.1|KCNB", true),
    ];
    // The second record is shorter than the first: a repeat reads within the first's letters.
    let fasta = |first: &str, second: &str| format!(">{first} x\nMKV\n>{second} y\nMK\n");
    for &(first, second, repeat) in cases {
        let records = parsed_records(fasta(first, second).as_bytes());
        for span in [QueryScopeSpan::Batch, QueryScopeSpan::Run] {
            let mut count = BatchCount::new(span, "BLASTP");
            let counted: Vec<usize> = records
                .iter()
                .map(|record| count.count(record.believed(), record.seq().len(), false, None))
                .collect();
            let expected = if repeat { [3, 3] } else { [3, 2] };
            assert_eq!(counted, expected, "{first} {second} {span:?}");
            let mut scopes = QueryScopes::new(span, "BLASTP");
            let added = scopes.add_batch(&records, &[false, false], 0);
            assert!(added.is_ok(), "{first} {second} {span:?}: {added:?}");
        }
    }
    // The Seq-loc id (`gb|`, better than `ref|`) is held by its own key alone, the other id by
    // another record: NCBI searches the record's own letters, LOSAT refuses the batch.
    let other = parsed_records(
        concat!(
            ">gb|KCW99999.1|KCNA x\nMKV\n>ref|NP_000001.1|NA z\nMKVL\n",
            ">gb|KCW99999.1|KCNB|ref|NP_000001.1|NA y\nMK\n"
        )
        .as_bytes(),
    );
    let mut count = BatchCount::new(QueryScopeSpan::Batch, "BLASTP");
    let counted: Vec<usize> = other
        .iter()
        .map(|record| count.count(record.believed(), record.seq().len(), false, None))
        .collect();
    assert_eq!(counted, [3, 4, 2]);
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    assert!(scopes.add_batch(&other, &[false; 3], 0).is_err());
    // One record with two ids of one own key: refused as before.
    let within = parsed_records(b">gb|KCW99999.1|KCNA|gb|KCW99999.1|KCNB x\nMKV\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
    assert!(scopes.add_batch(&within, &[false], 0).is_err());
    // The third record of the second's handle repeats the second, of the first's the first (rows
    // `db.ppn.*.three.*`, `nameback`): it counts that record's letters.
    for (third, letters) in [("gb|KCW99999.1|KCNB", 2), ("gb|KCW99999.1|KCNA", 3)] {
        let three = parsed_records(
            format!(">gb|KCW99999.1|KCNA x\nMKV\n>gb|KCW99999.1|KCNB y\nMK\n>{third} z\nM\n")
                .as_bytes(),
        );
        let mut count = BatchCount::new(QueryScopeSpan::Batch, "BLASTP");
        let counted: Vec<usize> = three
            .iter()
            .map(|record| count.count(record.believed(), record.seq().len(), false, None))
            .collect();
        assert_eq!(counted, [3, 2, letters], "{third}");
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1095 (`x_Equals`: a text
// id's handle compares its name)
/// Review of line RG-XT item pp-names-distinct-bioseq's store (finding (6) of lead ad-RG-XT-115):
/// the reader tells two handles apart by the handles themselves, not by a hash of them. The two
/// names below make two handles of one accession whose `mask_handle_key` bytes share their
/// `FxHash` (`rustc-hash` 2 `hash_bytes` on a 64-bit target: the names differ in the key's third
/// 16-byte block, and in the fifth by the difference that the third left in the hash's state; the
/// rows `db.ppn.*.fxhash.*` hold such a pair, `tests/db_search/ppn/README.md`): to NCBI's scope
/// they are two Bioseqs, so the second record counts its own letters, and the third, of the
/// second's handle, the second's.
#[cfg(target_pointer_width = "64")]
#[test]
fn two_handles_whose_hashes_are_equal_are_two_bioseqs() {
    use super::{BatchCount, QueryScopeSpan, QueryScopes};
    use std::hash::Hasher as _;
    let first = "gb|AB600001.1|ppn________________________________________8_to2_yf__________";
    let second = "gb|AB600001.1|ppn________45a4gozwrelwk1th________________tt_t_d4z__________";
    let records =
        parsed_records(format!(">{first} x\nMKV\n>{second} y\nMK\n>{second} z\nM\n").as_bytes());
    // The premise: two handles, one hash.
    let key = |n: usize| {
        let id = &records[n].believed().expect("-parse_deflines").ids[0];
        crate::seqid::mask_handle::mask_handle_key(id)
            .expect("a text id")
            .expect("an accession")
    };
    let hash = |bytes: &[u8]| {
        let mut hasher = rustc_hash::FxHasher::default();
        hasher.write(bytes);
        hasher.finish()
    };
    assert_ne!(key(0), key(1), "two handles");
    assert_eq!(
        hash(&key(0)),
        hash(&key(1)),
        "one FxHash of the two handles"
    );
    for span in [QueryScopeSpan::Batch, QueryScopeSpan::Run] {
        let mut count = BatchCount::new(span, "BLASTP");
        let counted: Vec<usize> = records
            .iter()
            .map(|record| count.count(record.believed(), record.seq().len(), false, None))
            .collect();
        assert_eq!(counted, [3, 2, 2], "{span:?}");
        let mut scopes = QueryScopes::new(span, "BLASTP");
        let added = scopes.add_batch(&records, &[false, false, false], 0);
        assert!(added.is_ok(), "{span:?}: {added:?}");
    }
}

/// What a batch's count read of its records (`CountedBatch`, line RG-XT item
/// pp-names-distinct-bioseq, the cost round of its p4ab: the records' one reader): the batch's
/// scope takes it instead of reading the records again (`add_counted_batch`), and answers as a
/// scope whose own count reads them (`add_batch`): how the records that are not new ones alone met
/// the scope (a record of another handle, a repeat), the refusal of the repeat, the records'
/// numbers (one without ids of its own among them has one too), and the count's part of the batch:
/// with the batch's span the count's scope itself, with the run's span the batch's records, which
/// the run's scope takes (review 3 of the item, F7: the count asks the run's scope of the records
/// before its batch, `QueryScopes::run_scope`). With the run's span a batch that the count read
/// and no scope took (a run stopped there) is not in the scope that the reports ask.
#[test]
fn a_batch_s_scope_takes_what_its_count_read() {
    use super::{BatchCount, Meets, QueryScopeSpan, QueryScopes};
    use crate::seqid::relation::Found;
    let mut records = parsed_records(
        concat!(
            ">gb|KCW99999.1|KCNA x\nMKV\n>gb|KCW99999.1|KCNB y\nMK\n",
            ">gb|KCW99999.1|kcna z\nM\n>lcl|q4 w\nMKVL\n"
        )
        .as_bytes(),
    );
    records.insert(
        2,
        crate::blastinput::fasta_reader::FastaRecord::new("Query_3", b"", b"MKVLA"),
    );
    assert!(records[2].believed().is_none());
    let lengths: Vec<usize> = records.iter().map(|record| record.seq().len()).collect();
    let skipped = [false; 5];
    for span in [QueryScopeSpan::Batch, QueryScopeSpan::Run] {
        let mut taking = QueryScopes::new(span, "BLASTP");
        let mut making = QueryScopes::new(span, "BLASTP");
        let mut count = BatchCount::new(span, "BLASTP");
        let batch = BatchCount::next_batch(
            Some(&mut count),
            &|record| records[record].believed_shared(),
            &lengths,
            &skipped,
            0,
            100,
            Some(&taking),
        );
        assert_eq!(batch, (5, false), "{span:?}");
        let counted = count.take_counted();
        assert_eq!(counted.records, 5, "{span:?}");
        // The count's part of the batch goes with what it read, the batch's records alone.
        let part = counted.scope.as_ref().expect("the count's part");
        assert_eq!((part.first, part.records), (0, 5), "{span:?}");
        // Every record has its number in the part, the one without ids (number 2) too: the record
        // after it is number 4 in either span. A count that left the record without ids
        // unnumbered (dev's) would hold 4 records here and name that record 3.
        assert_eq!(
            part.index.found(&local_keys("q4")),
            Some(Found::Query {
                item: 4,
                weak: false
            }),
            "{span:?}"
        );
        // The count's next part: of the run's scope after the batch's records, of the batch's span
        // a new scope.
        let next = if span == QueryScopeSpan::Run { 5 } else { 0 };
        assert_eq!(
            (count.scope.first, count.scope.records),
            (next, 0),
            "{span:?}"
        );
        // The second record is of another handle (new, an earlier id of another form); the
        // fourth, after the record without ids (number 2), of the first's handle: a repeat of the
        // first, refused as such, which NCBI's set-up follows.
        let reads: Vec<(usize, Meets, bool)> = counted
            .reads
            .iter()
            .map(|&(at, read)| (at, read.meets, read.other_form))
            .collect();
        let repeat = Meets::Repeat {
            first: Some((0, 3)),
        };
        assert_eq!(
            reads,
            [(1, Meets::New, true), (3, repeat, false)],
            "{span:?}"
        );
        assert!(
            counted
                .refusal
                .as_deref()
                .is_some_and(|refusal| refusal.contains("two query records have the Seq-id")),
            "{span:?}: {:?}",
            counted.refusal
        );
        assert!(!counted.unexplained, "{span:?}");
        let taken = taking.add_counted_batch(&records, &skipped, 0, Some(counted));
        assert!(taken.is_ok(), "{span:?}: {taken:?}");
        assert!(making.add_batch(&records, &skipped, 0).is_ok());
        for query in 0..records.len() {
            assert_eq!(
                QueryScopes::repeat(Some(&taking), query),
                QueryScopes::repeat(Some(&making), query),
                "{span:?} {query}"
            );
            assert_eq!(
                QueryScopes::xml_show(Some(&taking), query),
                QueryScopes::xml_show(Some(&making), query),
                "{span:?} {query}"
            );
            for id in ["q4", "Query_3", "q1"] {
                assert_eq!(
                    taking.of_query(query).found(&local_keys(id)),
                    making.of_query(query).found(&local_keys(id)),
                    "{span:?} {query} {id}"
                );
            }
        }
        assert_eq!(
            QueryScopes::repeat(Some(&taking), 3),
            Some(repeat_of(3, None, 0, 3).1),
            "{span:?}"
        );
        // The scopes keep the count's numbers: the run's scope finds that record as number 4; a
        // scope of one batch, once its batch is added, keeps its keys alone (`QueryIndex::finish`).
        let q4 = match span {
            QueryScopeSpan::Run => Found::Query {
                item: 4,
                weak: false,
            },
            QueryScopeSpan::Batch => Found::Unnumbered { weak: false },
        };
        assert_eq!(
            taking.of_query(0).found(&local_keys("q4")),
            Some(q4),
            "{span:?}"
        );
    }
    // The run's scope: the second batch was read and not taken.
    let first = parsed_records(b">q1 x\nMK\n");
    let stopped = parsed_records(b">q2 x\nMK\n");
    // The records as `QueryScopes::add_batch_records` takes them, all searched.
    fn ids(
        records: &[crate::blastinput::fasta_reader::FastaRecord],
    ) -> Vec<(
        Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
        usize,
        bool,
    )> {
        records
            .iter()
            .map(|record| (record.believed(), record.seq().len(), true))
            .collect()
    }
    let mut count = BatchCount::new(QueryScopeSpan::Run, "BLASTP");
    let mut run = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    let counted = count.count_batch(ids(&first), run.run_scope());
    run.add_counted_batch(&first, &[false], 0, Some(counted))
        .unwrap();
    let read = count.count_batch(ids(&stopped), run.run_scope());
    assert_eq!(read.records, 1);
    assert_eq!(read.scope.as_ref().map(|part| part.first), Some(1));
    assert!(run.of_query(0).found(&local_keys("q1")).is_some());
    assert!(run.of_query(0).found(&local_keys("q2")).is_none());
    // The run's scope is the one store of the run's records: the count kept none of them, the
    // run's scope their letters (for the count's questions) until the reading ends.
    assert_eq!((count.scope.first, count.scope.records), (2, 0));
    assert_eq!(
        (run.adding.letters.as_slice(), run.adding.records),
        (&[2][..], 1)
    );
    run.end_reading();
    assert!(run.adding.letters.is_empty() && run.adding.records == 1);
    assert!(run.of_query(0).found(&local_keys("q1")).is_some());
}

/// Review 3 of line RG-XT item pp-names-distinct-bioseq, F7: the run's scope of the queries is the
/// one store of the run's records (`QueryScopeSpan::Run`). The batches' count adds each batch's
/// records to a part of its own and asks the run's scope of the records before them
/// (`QueryScopes::run_scope`), which takes the part with the batch: the count counts every record
/// as a count that keeps the run's records itself (a count alone), the scopes answer as scopes
/// whose own count read the batches, and the count keeps none of the run's records. A scope read
/// before the search, which holds every record of the run, is asked of the records before the
/// count's batch alone: the count counts alike.
#[test]
fn a_count_of_the_run_asks_the_run_s_scope_of_the_batches_before() {
    use super::{BatchCount, QueryScopeSpan::Run, QueryScopes};
    let records = parsed_records(
        concat!(
            ">gb|KCW99999.1|KCNA a\nMKV\n>q1 b\nMKVLA\n",
            ">gb|KCW99999.1|KCNB c\nMK\n>q1 d\nMK\n>gb|KCW99999.1|kcna e\nM\n",
            ">lcl|q4 f\nMKVL\n>gb|KCW99999.1|KCNB g\nM\n"
        )
        .as_bytes(),
    );
    let batches = [0..2, 2..5, 5..7];
    // The letters by which each record counts: a record of another handle (KCNB) its own, a
    // repeat its earlier record's, in an earlier batch or its own.
    let mut count = BatchCount::new(Run, "BLASTP");
    let mut alone = Vec::new();
    for batch in &batches {
        for record in &records[batch.clone()] {
            alone.push(count.count(record.believed(), record.seq().len(), false, None));
        }
        let _ = count.take_counted();
        count.end_batch();
    }
    assert_eq!(alone, [3, 5, 2, 5, 3, 4, 2]);
    assert_eq!((count.scope.first, count.scope.records), (0, 7));
    // The count that the run's scope takes from, and scopes whose own count reads the batches.
    let mut scopes = QueryScopes::new(Run, "BLASTP");
    let mut making = QueryScopes::new(Run, "BLASTP");
    let mut count = BatchCount::new(Run, "BLASTP");
    let mut letters = Vec::new();
    for batch in &batches {
        for record in &records[batch.clone()] {
            let run = scopes.run_scope();
            letters.push(count.count(record.believed(), record.seq().len(), false, run));
        }
        let counted = count.take_counted();
        count.end_batch();
        let skipped = vec![false; batch.len()];
        let batch_records = &records[batch.clone()];
        scopes
            .add_counted_batch(batch_records, &skipped, batch.start, Some(counted))
            .unwrap();
        making
            .add_batch(batch_records, &skipped, batch.start)
            .unwrap();
    }
    assert_eq!(letters, alone);
    for query in 0..records.len() {
        assert_eq!(
            QueryScopes::repeat(Some(&scopes), query),
            QueryScopes::repeat(Some(&making), query),
            "{query}"
        );
        assert_eq!(
            QueryScopes::xml_show(Some(&scopes), query),
            QueryScopes::xml_show(Some(&making), query),
            "{query}"
        );
        for id in ["q1", "q4", "q9"] {
            assert_eq!(
                scopes.of_query(query).found(&local_keys(id)),
                making.of_query(query).found(&local_keys(id)),
                "{query} {id}"
            );
        }
    }
    assert!(QueryScopes::repeat(Some(&scopes), 6).is_some());
    assert_eq!((count.scope.first, count.scope.records), (7, 0));
    // A scope read before the search: every record of the run.
    let mut ahead = scopes.read_ahead(Vec::new());
    let mut count = BatchCount::new(Run, "BLASTP");
    let mut letters = Vec::new();
    for batch in &batches {
        for record in &records[batch.clone()] {
            let run = ahead.run_scope();
            letters.push(count.count(record.believed(), record.seq().len(), false, run));
        }
        let counted = count.take_counted();
        count.end_batch();
        let skipped = vec![false; batch.len()];
        ahead
            .add_counted_batch(
                &records[batch.clone()],
                &skipped,
                batch.start,
                Some(counted),
            )
            .unwrap();
    }
    assert_eq!(letters, alone);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:713-719
/// The rows `db.ppn.bp.*.f5` of line RG-XT item pp-names-distinct-bioseq (NCBI BLAST+ 2.17.0): a
/// query of another handle than an earlier query of its batch with the same accession is searched
/// with its own letters, and its XML result shows the earlier query where `CSeq_id::Match` takes
/// the earlier Seq-id for its own (another name, `gb|` and `dbj|`), not where it does not
/// (`gb|` and `ref|`): the earlier query's id is noted as one that may match
/// (`QueryHandles::add`).
#[test]
fn a_query_of_another_handle_shows_the_earlier_query_it_matches() {
    use super::QueryScopeSpan::{Batch, Run};
    const NO: (Option<usize>, bool) = (None, false);
    for span in [Run, Batch] {
        for pair in [
            &b">gb|KCW99999.1|KCNA first\nMKV\n>gb|KCW99999.1|KCNB second\nMK\n"[..],
            b">gb|KCW99999.1|KCNA first\nMKV\n>dbj|KCW99999.1|KCNB second\nMK\n",
            b">gb|KCW99999.1|KCNA first\nMKV\n>gb|KCW99999.1| second\nMK\n",
        ] {
            assert_eq!(xml_shows(span, pair, 2), (vec![NO, (Some(0), true)], 0));
        }
        let reft: &[u8] = b">gb|KCW99999.1| first\nMKV\n>ref|KCW99999.1| second\nMK\n";
        assert_eq!(xml_shows(span, reft, 2), (vec![NO, NO], 1));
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
    // The run's scope notes the letters of each batch's records that its count read (the
    // scopes' own count here, `QueryScopes::own_count`), not of the records before again: grown
    // by doubling, its block has room for fewer than twice its records (review 4, N3). The
    // count keeps none of the run's records (line RG-XT item pp-names-distinct-bioseq, review 3
    // F7: one store of them for both readers).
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
    let count = run.own_count.as_deref().expect("the scopes' own count");
    assert_eq!((count.scope.first, count.scope.records), (80, 0));
    assert!(count.scope.letters.is_empty());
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

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
/// Rows `db.ppn.*.gisplit.*` (line RG-XT item pp-names-distinct-bioseq): NCBI's reader and set-up
/// look a record up by its Seq-loc id alone, the best of its ids. So a record whose gi is the first
/// record's repeats that one, also where a record between them holds its other id (its handle, a
/// name of the first's accession or another accession), in the first's letters.
#[test]
fn a_repeat_is_of_the_record_of_its_seq_loc_id() {
    for (second, third) in [
        ("gi|78|gb|KCW99999.1|KCNB", "gi|77|gb|KCW99999.1|KCNB"),
        ("gi|77|gb|KCW99999.1|KCNB", "gi|77|gb|KCW99999.1|KCNB"),
        ("gb|KCW99998.1|", "gi|77|gb|KCW99998.1|"),
    ] {
        let first: &[u8] = b">gi|77|gb|KCW99999.1|KCNA a\nMKVL\n";
        let second = format!(">{second} b\nMKV\n");
        let third = format!(">{third} c\nMK\n");
        let repeats = batch_repeats("BLASTP", &[first, second.as_bytes(), third.as_bytes()]);
        assert_eq!(repeats.last(), Some(&repeat_of(2, None, 0, 4)), "{third}");
    }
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
                None,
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
    let batch = BatchCount::next_batch(None, &|_| None, &lengths, &none, 0, 10, None);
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
    // A count alone (no scopes take its batches) keeps the run's records itself (`alone`).
    let mut count = BatchCount::new(QueryScopeSpan::Run, "BLASTP");
    for record in &records {
        count.count(record.believed(), record.seq().len(), false, None);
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
            scope.records,
            scope.index.key_count(),
            scope.index.key_bytes(),
            scope.letters.capacity() * std::mem::size_of::<u32>()
        );
        assert_eq!(scope.index.key_count(), 1_090_000, "{name}");
    }
    // A count alone keeps the run's records itself; a count that the scopes take from keeps none
    // of them: the run's scope is the one store of them (line RG-XT item
    // pp-names-distinct-bioseq, review 3 F7).
    assert_eq!(count.scope.letters.len(), 1_000_000);
    assert_eq!(scopes.adding.letters.len(), 1_000_000);
    let own = scopes.own_count.as_deref().expect("the scopes' own count");
    assert_eq!((own.scope.first, own.scope.records), (1_000_000, 0));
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

/// Only an accession with and without its version, in any case, or a PDB molecule with and
/// without its chain may be an earlier id of the scope in another form
/// (`QueryScope::add_version_form`): two chains of one molecule, two versions or two accessions
/// never are, nor ids of a scope that has none of the other form. The add after a refusal
/// (`add_after_refusal`) tells another form as `add` does.
#[test]
fn only_another_form_of_a_scope_s_id_may_match_it() {
    let fasta: &[u8] = b">ref|NP_000001.1| a\nMKV\n>ref|NP_000002.1| b\nMKV\n>ref|np_000001| c\nMKV\n>pdb|1ABC|A d\nMKV\n>pdb|1ABC|B e\nMKV\n>pdb|1ABC| f\nMKV\n>ref|NP_000002.2| g\nMKV\n>h x\nMKV\n";
    let records = parsed_records(fasta);
    let believed = |n: usize| records[n].believed().unwrap();
    let ids = |n: usize| &believed(n).ids;
    let made = |n: usize| crate::seqid::relation::RecordHandles::of(ids(n));
    let mut scope = super::QueryScope::default();
    let others: Vec<bool> = (0..records.len())
        .map(|n| {
            scope
                .add(
                    None,
                    (believed(n), super::Meets::Other),
                    &made(n),
                    (n, 3),
                    "BLASTP",
                    "BLASTP",
                )
                .unwrap()
        })
        .collect();
    assert_eq!(
        others,
        [false, false, true, false, false, true, false, false]
    );
    let mut first = super::QueryScope::default();
    assert!(!first
        .add(
            None,
            (believed(2), super::Meets::Other),
            &made(2),
            (0, 3),
            "BLASTP",
            "BLASTP"
        )
        .unwrap());
    let mut first = super::QueryScope::default();
    first
        .add(
            None,
            (believed(0), super::Meets::Other),
            &made(0),
            (0, 3),
            "BLASTP",
            "BLASTP",
        )
        .unwrap();
    assert!(first.add_after_refusal(None, ids(2), &made(2), (1, 3)));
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

// Line RG-XT item pp-names-distinct-bioseq (ws run 21, pair `nameoff` of psiblast outfmt 5): a
// query of a batch after the first lookup's that is the first with the sequence's own handle,
// where an earlier query holds its own key by another (`later_batch_holds`): NCBI's scope of the
// run keeps the earlier query for that id and reads the later one in its letters. The run's scope
// tells it once its reading has ended (blastp's) and from the run's records where the batches are
// read as the search goes (`with_whole_run_of`, blastn's); not where the first lookup's batch, or
// one before, holds the handle, nor of a handle that no query holds, of one that the first query
// of the own key holds, or of an id whose own key is its handle.
#[test]
fn a_later_batch_may_be_first_with_the_handle_of_an_own_key_that_an_earlier_one_holds() {
    use super::{QueryScopeSpan, QueryScopes};
    let batches: [&[u8]; 5] = [
        b">gb|KCW91010.1|KCNA a\nMK\n",
        b">lcl|other b\nMK\n",
        b">gb|KCW91010.1| c\nMK\n",
        b">gb|KCW91010.1| d\nMK\n>lcl|other e\nMK\n",
        b">ref|KCW91010.1| f\nMK\n",
    ];
    let records = batches.map(parsed_records);
    let id = |text: &str| {
        let fasta = format!(">{text} x\nMK\n");
        let record = parsed_records(fasta.as_bytes()).remove(0);
        record.believed().expect("a parsed id").best.clone()
    };
    let mut read = QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_batch_starts(true);
    let whole = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
        .with_whole_run_of(&records.concat())
        .with_batch_starts(true);
    let mut searching = whole;
    let mut first = 0;
    for (batch, records) in records.iter().enumerate() {
        let skipped = vec![false; records.len()];
        read.add_batch(records, &skipped, first).unwrap();
        if batch < 2 {
            searching.add_batch(records, &skipped, first).unwrap();
        }
        first += records.len();
    }
    read.end_reading();
    for (text, holder) in [
        ("gb|KCW91010.1|", Some(2)),
        ("emb|KCW91010.1|", Some(2)),
        ("ref|KCW91010.1|", Some(5)),
        ("gb|KCW91010.1|KCNA", None),
        ("gb|KCW91010.1|KCNB", None),
        ("gb|KCW91010.2|", None),
        ("lcl|other", None),
    ] {
        let id = id(text);
        for query in 0..6 {
            // The batch of queries 3 and 4 is one.
            let end = [1, 2, 3, 5, 5, 6][query];
            let later = holder.is_some_and(|holder| holder >= end);
            assert_eq!(read.later_batch_holds(query, &id), later, "{text} {query}");
            if query < 2 {
                assert_eq!(
                    searching.later_batch_holds(query, &id),
                    later,
                    "{text} {query}, as the search goes"
                );
            }
        }
    }
    // A scope without the batches' starts (`-subject`) tells none.
    let mut subject = QueryScopes::new(QueryScopeSpan::Run, "BLASTP");
    for (at, records) in records[..3].iter().enumerate() {
        subject.add_batch(records, &[false], at).unwrap();
    }
    assert!(!subject.later_batch_holds(0, &id("gb|KCW91010.1|")));
}

// Line RG-XT item pp-names-distinct-bioseq (rows `db.ppn.*.dbnameoff.*f5`, `db.ppn.bp.dbgi.*`): the
// find that a report tells of a Seq-id which a later batch's query holds first (`find_to_keep`,
// `KeptFind`), kept by the run's scope before that query is read (`keep_finds`), in the scope that
// reads its batches as the search goes and in one read again from the first batch: the query whose
// Seq-loc id it is, and every later one of the handle, is counted by the letters of the query found
// and is its repeat; a query that has the id beside a better one is read as itself, and without the
// find the later ones are repeats of that one.
#[test]
fn the_run_s_scope_reads_a_later_query_as_the_query_that_it_keeps_for_its_id() {
    use super::{BatchCount, KeptFind, QueryScopeSpan, QueryScopes, RepeatQuery};
    let batches: [&[u8]; 5] = [
        b">gb|KCW91010.1|KCNA a\nMKVL\n",
        b">lcl|other b\nMK\n",
        b">gi|77|gb|KCW91010.1| c\nMK\n",
        b">gb|KCW91010.1| d\nMK\n",
        b">lcl|valid e\nMKVLA\n>gb|KCW91010.1| f\nMKVLA\n",
    ];
    let records = batches.map(parsed_records);
    let id = &records[3][0].believed().expect("a parsed id").best;
    let scopes = |follows: bool| {
        QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
            .with_batch_starts(true)
            .with_finds_kept(follows)
    };
    // Adds the batches `from` on to `scopes`: the letters that the reader counts of each record.
    let read = |scopes: &mut QueryScopes, from: usize, to: usize| {
        let mut count = BatchCount::of(Some(&*scopes)).unwrap();
        let mut first: usize = records[..from].iter().map(Vec::len).sum();
        let mut letters = Vec::new();
        if from > 0 {
            // A count of its own of a scope that holds batches starts past them.
            count.scope = super::QueryScope::starting_at(first);
        }
        for batch in &records[from..to] {
            for record in batch {
                letters.push(count.count(
                    record.believed(),
                    record.seq().len(),
                    false,
                    scopes.run_scope(),
                ));
            }
            let counted = count.take_counted();
            count.end_batch();
            let skipped = vec![false; batch.len()];
            scopes
                .add_counted_batch(batch, &skipped, first, Some(counted))
                .unwrap();
            first += batch.len();
        }
        letters
    };
    let repeats = |scopes: &QueryScopes| QueryScopes::repeats_in(Some(scopes), 0..6).to_vec();
    // No find: query 2 is the first with the handle, which query 3 and, past its end, query 5 repeat.
    let mut none = scopes(true);
    assert_eq!(read(&mut none, 0, 5), [4, 2, 2, 2, 5, 2]);
    let of_c = |past_end| RepeatQuery {
        past_end,
        first_input: 2,
        first_length: 2,
    };
    assert_eq!(repeats(&none), [(3, of_c(None)), (5, of_c(Some(2)))]);
    assert!(none.may_keep_finds());
    // The report of the first batch finds query 0 for the id: a scope that follows no find tells
    // none, nor does one that did not hold the query found at that lookup.
    assert!(none.later_batch_holds(0, id));
    let find = (none.find_to_keep(0, id, searched(0))).expect("the find of query 0");
    assert_eq!(find.query, 0);
    assert_eq!(none.find_to_keep(0, id, searched(1)), None);
    let mut unfollowed = scopes(false);
    read(&mut unfollowed, 0, 5);
    assert!(!unfollowed.may_keep_finds());
    assert_eq!(unfollowed.find_to_keep(0, id, searched(0)), None);
    // As the `-subject` records ask (`SubjectFinds::resolve`): the later query whose Seq-loc id has
    // the handle (not query 2, whose gi is that), not a query of the first batch, nor an id whose
    // handle the first query of its own key holds.
    let run = records.concat();
    let best = |item: usize| Some(&run.get(item)?.believed()?.best);
    assert_eq!(none.later_own_handle(id, &best), Some(3));
    let held_first = &records[0][0].believed().expect("a parsed id").best;
    assert_eq!(none.later_own_handle(held_first, &best), None);
    let mut together = scopes(true);
    together
        .add_batch(&records[..3].concat(), &[false; 3], 0)
        .unwrap();
    assert_eq!(together.later_own_handle(id, &best), None);
    // Kept from the first batch (a run read again) and after two batches (as the search goes).
    let of_a = |past_end| RepeatQuery {
        past_end,
        first_input: 0,
        first_length: 4,
    };
    let expected = [(3, of_a(None)), (5, of_a(Some(4)))];
    let mut again = scopes(true);
    again.keep_finds(vec![find.clone()]);
    assert_eq!(read(&mut again, 0, 5), [4, 2, 2, 4, 5, 4]);
    assert_eq!(repeats(&again), expected);
    assert!(!again.later_batch_holds(0, id), "the find is kept");
    assert_eq!(again.later_own_handle(id, &best), None, "the find is kept");
    let mut searching = scopes(true).with_whole_run_of(&records.concat());
    assert_eq!(read(&mut searching, 0, 2), [4, 2]);
    assert!(searching.later_batch_holds(0, id));
    searching.keep_finds(vec![find.clone()]);
    assert!(!searching.later_batch_holds(0, id));
    assert_eq!(read(&mut searching, 2, 5), [2, 4, 5, 4]);
    assert_eq!(repeats(&searching), expected);
    // A handle keeps its first find; a run is read by the first finds that its reports tell.
    let second = KeptFind {
        query: 1,
        ..find.clone()
    };
    again.keep_finds(vec![second.clone()]);
    let kept: Vec<_> = again.kept_finds().collect();
    assert_eq!(kept, [(&find.handle[..], 0)]);
    assert!(again.reads_by(&[find.clone(), second.clone(), find.clone()]));
    assert!(!again.reads_by(&[second, find.clone()]) && !again.reads_by(&[]));
    // Another walk of such a run's reports tells the find again.
    let mut ahead = scopes(true);
    ahead.keep_finds_ahead(vec![find.clone()], true);
    read(&mut ahead, 0, 5);
    assert!(ahead.later_batch_holds(0, id));
    // The find that the reports may tell, before the walk: none where the search holds no sequence
    // of the id, or where the scope keeps the find.
    assert_eq!(none.finds_to_expect(&run, |_| true), [find]);
    assert!(none.finds_to_expect(&run, |_| false).is_empty());
    assert!(again.finds_to_expect(&run, |_| true).is_empty());
    // A scope of one batch keeps none.
    let batch = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP").with_finds_kept(true);
    assert!(!batch.finds_kept);
}

// Line RG-XT item pp-names-distinct-bioseq (rows `db.ppn.*.dbnameoff.sub.*`): blastp's `-subject`
// run is read by the find of a record that the first batch's report may tell, and that find holds
// only where a report before the later query's batch tells it.
#[test]
fn a_run_is_read_by_a_records_find_that_its_first_batch_may_tell() {
    use super::{QueryScopeSpan, QueryScopes};
    let records = parsed_records(b">gb|KCW91010.1|KCNA a\nMKVL\n>gb|KCW91010.1| b\nMKV\n");
    let of_record = |ids: &[u8]| {
        let record = &parsed_records(ids)[0];
        let ids = record.believed().expect("parsed ids");
        crate::report::db_subject::ParsedSubject::of_record(ids, b"s")
    };
    let subject = &of_record(b">gb|KCW91010.1| s\nMK\n");
    let id = subject.alignment_id();
    let best = |item: usize| Some(&records.get(item)?.believed()?.best);
    let read_described = |range, finds, ahead, described| {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
            .with_query_range(range)
            .with_record_finds(true, true, described);
        scopes.keep_finds_ahead(finds, ahead);
        for (at, record) in records.iter().enumerate() {
            let batch = std::slice::from_ref(record);
            scopes.add_batch(batch, &[false], at).unwrap();
        }
        scopes
    };
    let read = |range, finds, ahead| read_described(range, finds, ahead, false);
    let base = read(None, Vec::new(), false);
    let expected = base.record_finds_to_expect([(4, subject)], &best);
    assert_eq!(expected.len(), 1);
    assert_eq!((expected[0].record, expected[0].later), (4, 1));
    let expected = vec![expected[0].find.clone()];
    assert_eq!(expected[0].query, 0);
    assert!(!base.record_find_untold(subject, &[], &best));
    // Review RVPPOF F9: a record whose display id is the later query's, where every report looks
    // that id up.
    let gi = &of_record(b">gi|5|gb|KCW91010.1| s\nMK\n");
    assert!(base.record_finds_to_expect([(4, gi)], &best).is_empty());
    assert_eq!(base.display_find_to_keep(id, searched(0)), None);
    let described = read_described(None, Vec::new(), false, true);
    let of_display = described.record_finds_to_expect([(4, gi)], &best);
    assert_eq!((of_display.len(), &of_display[0].find), (1, &expected[0]));
    assert_eq!(
        described.display_find_to_keep(id, searched(0)),
        Some(expected[0].clone())
    );
    let described = read_described(None, expected.clone(), true, true);
    assert!(described.record_find_untold(gi, &[], &best));
    assert!(!described.record_find_untold(gi, &[(expected[0].clone(), 1)], &best));
    let range = crate::blastinput::seq_range::SequenceRange { from: 0, to: 1 };
    let ranged = read(Some(range), Vec::new(), false);
    assert!(ranged
        .record_finds_to_expect([(4, subject)], &best)
        .is_empty());
    let run = read(None, expected.clone(), true);
    assert_eq!(QueryScopes::repeats_in(Some(&run), 0..2).len(), 1);
    // Fuzz ablastpcopy4 379: the first batch has the id itself: the report finds that query, of which
    // the later one is a repeat.
    let records = parsed_records(
        b">gb|KCW91010.1|KCNA a\nMKVL\n>gb|KCW91010.1| b\nMKV\n>gb|KCW91010.1| b\nMKV\n",
    );
    let mut held =
        QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_record_finds(true, true, false);
    held.add_batch(&records[..2], &[false; 2], 0).unwrap();
    held.add_batch(&records[2..], &[false], 2).unwrap();
    let best = |item: usize| Some(&records.get(item)?.believed()?.best);
    assert_eq!(held.later_own_handle(id, &best), Some(2));
    assert!(held
        .record_finds_to_expect([(4, subject)], &best)
        .is_empty());
    assert_eq!((run.record_kept(id), run.record_shown(id)), (Some(0), None));
    let told = (run.record_find_to_keep(id, searched(0))).expect("told again");
    assert_eq!(told, expected[0]);
    assert!(!run.record_find_untold(subject, &[(told.clone(), 1)], &best));
    // The later query is not at hand where its batch is not searched (review RVPPOJ N4).
    let searched = |item: usize| best(item).filter(|_| item == 0);
    assert!(!run.record_find_untold(subject, &[(told.clone(), 1)], &searched));
    assert!(run.record_find_untold(subject, &[], &searched));
    // Told by no report, or by one of the later query's own batch.
    assert!(run.record_find_untold(subject, &[], &best));
    assert!(run.record_find_untold(subject, &[(told, 2)], &best));
}

// Review RVPPOJ N4: the first query of the pair may be past the run's first batch too; the find that
// the reports told is then that query's, which the resolution does not refuse for its batch.
#[test]
fn a_records_find_may_be_of_any_batch_before_the_later_querys() {
    use super::{QueryScopeSpan, QueryScopes, SubjectFinds};
    use crate::report::query_bioseq::{
        FoundWriter, FoundWriters, QueryRecordRef, SearchReads, WrittenFinds,
    };
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let records =
        parsed_records(b">lcl|z z\nMK\n>gb|KCW91010.1|KCNA a\nMKVL\n>gb|KCW91010.1| b\nMKVLA\n");
    let subjects = parsed_records(b">gb|KCW91010.1| s\nMKVLAM\n");
    let ids = subjects[0].believed().unwrap();
    let subject = &crate::report::db_subject::ParsedSubject::of_record(ids, b"s");
    let best = |item: usize| Some(&records.get(item)?.believed()?.best);
    let read = |finds: Vec<super::KeptFind>| {
        let mut scopes =
            QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_record_finds(true, true, false);
        let ahead = !finds.is_empty();
        scopes.keep_finds_ahead(finds, ahead);
        for (at, record) in records.iter().enumerate() {
            let batch = std::slice::from_ref(record);
            // The last batch's set-up fails where the query is read past its earlier record's end.
            assert_eq!(
                scopes.add_batch(batch, &[false], at).is_err(),
                ahead && at == 2
            );
        }
        scopes
    };
    let base = read(Vec::new());
    let expected = base.record_finds_to_expect([(0, subject)], &best);
    assert_eq!(expected.len(), 1);
    assert_eq!((expected[0].find.query, expected[0].later), (1, 2));
    let mark = |record: &crate::blastinput::fasta_reader::FastaRecord| {
        Some(RecordMark::new(
            b">x",
            true,
            record.seq(),
            std::iter::empty(),
        ))
    };
    let scope = IdScope::new();
    scope.add_record(&ids.ids, mark(&subjects[0]), "subject");
    for query in &records {
        scope.add_record(&query.believed().unwrap().ids, mark(query), "query");
    }
    let writers = FoundWriters {
        program: crate::blastinput::app::Program::Blastp,
        writers: vec![FoundWriter::Table(None)],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    // Without the find, the run is followed only where no report shows the record.
    for (finds, unshown) in [(Vec::new(), true), (vec![expected[0].find.clone()], false)] {
        let scopes = read(finds);
        let resolved = SubjectFinds::resolve(
            &scope,
            scopes.read_finds(0, false, false),
            [(0, subject)],
            &|item| records.get(item).map(QueryRecordRef::of),
            &writers,
            "BLASTP",
        )
        .unwrap();
        assert_eq!(resolved.finds(), [0]);
        assert_eq!(
            (resolved.unfollowed([(0, 0)], |_| false, &scopes, "BLASTP")).is_some(),
            unshown
        );
    }
}

/// LOSAT's resolution of the `-subject` record `record` in `outfmts` of `program`, which tells no
/// report, with the queries `queries`, one a batch, and the records `beside` before it: the query (by
/// input record) at which a refusal stops, else whether a report that shows the record is refused.
fn resolved_untold(
    program: &'static str,
    writer: crate::report::query_bioseq::FoundWriter<'static>,
    outfmt: &str,
    queries: &[u8],
    (beside, record): (&[&[u8]], &[u8]),
) -> Result<bool, Option<usize>> {
    use super::{QueryScopeSpan, QueryScopes, SubjectFinds};
    use crate::report::db_subject::ParsedSubject;
    use crate::report::query_bioseq::{FoundWriters, QueryRecordRef, SearchReads, WrittenFinds};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let queries = parsed_records(queries);
    let records: Vec<_> = (beside.iter().chain([&record]))
        .map(|record| parsed_records(record).remove(0))
        .collect();
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let (scope, last) = (IdScope::new(), records.last().unwrap());
    let ids = last.believed().unwrap();
    scope.add_record(&ids.ids, mark(last.seq()), "subject");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program)
        .with_subject_types(
            crate::seqid::mask_handle::TypesWritten::SeqAlignIds,
            records.iter().map(|record| record.believed()),
        )
        .with_record_finds(true, true, false)
        .with_untitled_queries([outfmt], (true, false));
    for (at, query) in queries.iter().enumerate() {
        let ids = &query.believed().unwrap().ids;
        scope.add_record(ids, mark(query.seq()), "query");
        (scopes.add_batch(std::slice::from_ref(query), &[false], at)).unwrap();
    }
    let writers = FoundWriters {
        program: crate::blastinput::app::Program::Blastp,
        writers: vec![writer],
        search_reads: SearchReads::None,
        finds: WrittenFinds::All,
        alone: false,
        split: false,
    };
    let subject = ParsedSubject::of_record(ids, last.title());
    let record = |item: usize| queries.get(item).map(QueryRecordRef::of);
    let read = scopes.read_finds(0, false, false);
    let found = SubjectFinds::resolve(&scope, read, [(4, &subject)], &record, &writers, program);
    let found = found.map_err(|refused| refused.query)?;
    Ok((found.unfollowed([(0, 4)], |_| false, &scopes, program)).is_some())
}

// Fuzz atblastnz4 642: a report writes the title of a `-subject` record without one, for which NCBI
// asks its scope for the synonyms of the record: a later batch's query with one of the record's
// accessions, with its name or without one, is that record to NCBI, and LOSAT refuses it. The held
// documents write the title with the next batch's results, a table none.
#[test]
fn an_untitled_record_that_a_later_batchs_query_is_read_as_is_refused() {
    use crate::report::query_bioseq::FoundWriter::{Structured, Table, TaxReport, Xml};
    let run = |outfmt: &str, queries: &[u8], record: &[u8]| {
        let writer = match outfmt {
            "5" => Xml,
            "18" => TaxReport,
            "15" => Structured,
            _ => Table(None),
        };
        resolved_untold("BLASTP", writer, outfmt, queries, (&[], record))
            .err()
            .flatten()
    };
    let second = |ids: &str| format!(">lcl|a a\nMKVLA\n>{ids} b\nMKW\n").into_bytes();
    let bare = &second("gb|KCW99999.1|");
    let record = b">gi|50|gb|KCW99999.1|KCNB\nMKVLAM\n";
    let other_first = b">gi|50|gb|KCW99999.1|KCNB|ref|NP_000777.1|\nMKVLAM\n";
    for record in [&record[..], other_first, b">gi|50|gb|KCW99999.1|\nMKVLAM\n"] {
        assert_eq!(run("5", bare, record), Some(1));
        assert_eq!(run("18", bare, record), Some(1));
        assert_eq!(run("15", bare, record), None, "not titled yet");
        assert_eq!(run("6", bare, record), None);
    }
    assert_eq!(run("5", &second("gb|KCW99999.1|KCNB"), record), Some(1));
    assert_eq!(
        run("5", bare, b">gi|50|gb|KCW99999.1|KCNB s\nMKVLAM\n"),
        None,
        "a title"
    );
    for ids in [
        "gb|KCW99999.1|KCNA",
        "gb|KCW99999|",
        "ref|KCW99999.1|",
        "gi|7|gb|KCW99999.1|",
    ] {
        assert_eq!(run("5", &second(ids), record), None, "{ids}");
    }
    let third = b">lcl|a a\nMKVLA\n>lcl|b b\nMKVLA\n>gb|KCW99999.1| c\nMKW\n";
    assert_eq!(run("15", third, record), Some(2));
    // A query of the first batch, and one that is read as a query before it.
    assert_eq!(
        run("5", b">gb|KCW99999.1| a\nMKW\n>lcl|b b\nMKVLA\n", record),
        None
    );
    let repeat = b">gb|KCW99999.1|KCNA\nMKVLA\n>gb|KCW99999.1| b\nMKW\n";
    assert_eq!(run("5", repeat, record), None);
}

// Fuzz s3e 1069: NCBI writes a record's own Seq-align id with the type of the first Seq-id of its
// info, here an earlier record's: the reports of Seq-aligns that show the record are refused.
#[test]
fn an_id_with_another_records_type_refuses_the_seq_aligns_that_have_it() {
    use crate::report::query_bioseq::FoundWriter::{Annots, Table};
    let queries = b">dbj|KCW99999.1| a\nMKVLA\n>lcl|b b\nMKW\n";
    let record = b">dbj|KCW99999| s\nMKVLAM\n";
    let refused = |writer, beside: &[&[u8]]| {
        resolved_untold("BLASTP", writer, "9", queries, (beside, record)).unwrap()
    };
    let genbank = &b">gb|KCW88888| r\nMKV\n"[..];
    assert!(refused(Annots, &[genbank]));
    assert!(!refused(Table(None), &[genbank]));
    // So is the query that shares the info of a record that is no find.
    assert!(refused(Annots, &[&b">gb|KCW88888.1| r\nMKV\n"[..]]));
    for beside in [
        &[][..],
        &[&b">dbj|KCW88888| r\nMKV\n"[..]],
        &[&b">gb|KCW88888.2| r\nMKV\n"[..]],
    ] {
        assert!(!refused(Annots, beside));
    }
}

// Reviews RVPPOE E1, RVPPNY H7 and RVPPOF F1, F6, G1: a record that LOSAT follows only while no
// report shows it (`SubjectFinds::unshown`) refuses the reports that show it, and a run whose
// reports before showed it.
#[test]
fn a_record_followed_unshown_refuses_the_reports_that_show_it() {
    use super::{QueryScopeSpan, QueryScopes, SubjectFinds};
    let name = &parsed_records(b">gb|KCW91010.1| s\nMK\n")[0];
    let scopes = &QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    let refuses = |shown: &[u32], before: &[u32]| {
        let finds = SubjectFinds {
            finds: vec![1, 3],
            named: vec![name.believed().unwrap().best.clone(); 2],
            unshown: vec![3],
            ..SubjectFinds::default()
        };
        let shown = shown.iter().map(|&record| (0, record));
        let before = |record| before.contains(&record);
        (finds.unfollowed(shown, before, scopes, "BLASTN")).is_some()
    };
    assert!(!refuses(&[0, 1], &[1]));
    assert!(refuses(&[0, 1, 3], &[]));
    assert!(refuses(&[], &[3]));
    let none = SubjectFinds::default();
    assert!((none.unfollowed([(0, 0)], |_| true, scopes, "BLASTN")).is_none());
    // A query whose id has another type in the Seq-aligns refuses each of its hits, no other's, as
    // does such a record.
    let id = || name.believed().unwrap().best.clone();
    let retyped = SubjectFinds {
        finds: vec![1],
        named: vec![id()],
        retyped: vec![(2, id())],
        retyped_records: vec![(5, id())],
        ..SubjectFinds::default()
    };
    for (finds, hit, refused) in [
        (&retyped, (2, 7), true),
        (&retyped, (1, 1), false),
        (&retyped, (1, 5), true),
        (&retyped.of_one(5), (1, 0), true),
        (&retyped.of_one(7), (1, 0), false),
        (&retyped.of_one(1), (2, 0), true),
        (&retyped.of_one(7), (2, 0), true),
    ] {
        let refusal = finds.unfollowed([hit], |_| false, scopes, "BLASTN");
        assert_eq!(refusal.is_some(), refused, "{hit:?}");
    }
    // A call of one record of the set (deltablast's round 1) refuses it alike.
    let set = SubjectFinds {
        finds: vec![1, 3],
        named: vec![name.believed().unwrap().best.clone(); 2],
        unshown: vec![3],
        ..SubjectFinds::default()
    };
    for (record, refused) in [(1, false), (3, true)] {
        let one = set.of_one(record);
        assert_eq!(one.finds(), [0]);
        let refusal = one.unfollowed([(0, 0)], |_| false, scopes, "DELTABLAST");
        assert_eq!(refusal.is_some(), refused);
    }
}

/// Adds the batches `batches` (FASTA) to `scopes`: the text of the refusal that one meets.
fn read_batches(scopes: &mut super::QueryScopes, batches: &[&[u8]]) -> Option<String> {
    let mut first = scopes.input_records;
    for batch in batches {
        let batch = parsed_records(batch);
        let added = scopes.add_batch(&batch, &vec![false; batch.len()], first);
        if let Err(error) = added {
            return Some(error.to_string());
        }
        first += batch.len();
    }
    None
}

/// `read_batches` of `batches` in new scopes of `program` that span `span`, with the `-subject`
/// records `subjects` (FASTA; empty: none).
fn refusal_of_run(
    program: &'static str,
    span: super::QueryScopeSpan,
    subjects: &[u8],
    batches: &[&[u8]],
) -> Option<String> {
    let subjects = match subjects {
        [] => Vec::new(),
        fasta => parsed_records(fasta),
    };
    let mut scopes = super::QueryScopes::new(span, program).with_subject_types(
        Default::default(),
        subjects.iter().map(|subject| subject.believed()),
    );
    read_batches(&mut scopes, batches)
}

// Two queries of one accession that the handles alone tell apart (`SPLIT`), and Seq-ids of another
// accession with its prefix, number of digits and version: of another type, and of the same.
const SPLIT: &[u8] = b">gb|KCW91010.1| a\nMKVL\n>gi|7|gb|KCW91010.1|KCNB b\nMKV\n";
const EMBL: &[u8] = b">emb|KCW91009.1| d\nMKVL\n";
const GENBANK: &[u8] = b">gb|KCW91009.1| d\nMKVL\n";

// Reviews RVPPOF F12 and G2 (NCBI BLAST+ 2.17.0: `gb|KCW99997.1|` for the query `emb|KCW99997.1|`
// after a loaded `gb|KCW99996.1|`): two queries of one accession that LOSAT reads apart by their
// handles alone are not followed where two Seq-ids of the run with one prefix, number of digits and
// version have two of the types gb, emb and dbj; a pair that their own keys read as a repeat, as
// before the handles, is.
#[test]
fn a_run_read_by_handles_alone_is_refused_where_an_info_has_two_types() {
    use super::{QueryScopeSpan, QueryScopes};
    let subject = |fasta: &[u8]| {
        let record = &parsed_records(fasta)[0];
        crate::report::db_subject::ParsedSubject::of_record(record.believed().unwrap(), b"s")
    };
    let (batch, run) = (QueryScopeSpan::Batch, QueryScopeSpan::Run);
    let (split, embl, genbank) = (SPLIT, EMBL, GENBANK);
    let plain: &[u8] = b">gb|KCW91010.1| a\nMKVL\n>gb|KCW91010.1|KCNB b\nMKV\n";
    let version: &[u8] = b">emb|KCW91009.2| d\nMKVL\n";
    let refused = refusal_of_run("BLASTP", batch, b"", &[split, embl]).expect("a refusal");
    assert!(refused.contains("the Seq-id emb|KCW91009.1|"), "{refused}");
    assert!(refusal_of_run("BLASTP", batch, b"", &[embl, split]).is_some());
    assert!(refusal_of_run("BLASTP", run, embl, &[split]).is_some());
    for others in [genbank, version, b">emb|KCW091009.1| d\nMKVL\n"] {
        assert_eq!(refusal_of_run("BLASTP", batch, b"", &[split, others]), None);
        assert_eq!(refusal_of_run("BLASTP", run, others, &[split]), None);
    }
    assert_eq!(refusal_of_run("BLASTP", batch, b"", &[plain, embl]), None);
    assert_eq!(refusal_of_run("BLASTP", run, embl, &[plain]), None);
    // A pair whose later query the keys read past its earlier record's end: psiblast stops there,
    // the others where no query of the batch has a context.
    let (named, longer): (&[u8], &[u8]) =
        (b">gb|KCW91010.1|KCNA a\nMK\n", b">gb|KCW91010.1| b\nMKVL\n");
    for program in ["PSIBLAST", "BLASTP"] {
        assert!(refusal_of_run(program, run, embl, &[named, longer]).is_some());
        assert_eq!(
            refusal_of_run(program, run, genbank, &[named, longer]),
            None
        );
    }
    let beside = [longer, b">lcl|o c\nMKVL\n"].concat();
    assert_eq!(refusal_of_run("BLASTP", run, embl, &[named, &beside]), None);
    // A record with one Seq-id twice, which NCBI's reader drops (a repeat of an earlier one: alone
    // it is refused as before the handles).
    let doubled: &[u8] = b">gb|KCW91010.1|emb|KCW91010.1| e\nMK\n";
    let refused = refusal_of_run("BLASTP", run, b"", &[split, doubled]).expect("a refusal");
    assert!(refused.contains("emb|KCW91010.1| twice"), "{refused}");
    assert_eq!(refusal_of_run("BLASTP", run, b"", &[plain, doubled]), None);
    // The sequences that the run reports: those of the batches so far where the handles are read,
    // or noted before.
    for (pair, refuses) in [(split, true), (plain, false)] {
        let mut scopes = QueryScopes::new(batch, "BLASTP");
        assert_eq!(read_batches(&mut scopes, &[pair]), None);
        assert!(scopes
            .refuse_reported_types([&subject(genbank)], false)
            .is_ok());
        let reported = scopes.refuse_reported_types([&subject(embl)], false);
        assert_eq!(reported.is_err(), refuses);
        let mut scopes = QueryScopes::new(batch, "BLASTX");
        assert!(scopes.refuse_reported_types([&subject(embl)], true).is_ok());
        assert_eq!(read_batches(&mut scopes, &[pair]).is_some(), refuses);
    }
}

// Review RVPPOG K2: the own keys count the later query of a pair by the earlier one's letters, so
// that a query of the next batch may be in the pair's batch by them.
#[test]
fn a_run_whose_batches_the_accessions_would_cut_elsewhere_is_read_by_handles_alone() {
    let part: &[u8] = b">gi|7|gb|KCW91010.1|KCNB c\nMKV\n";
    for (letters, refuses) in [("MK", true), ("MKVL", false)] {
        let pair = format!(">gb|KCW91010.1| a\nMKVL\n>gb|KCW91010.1|KCNA b\n{letters}\n");
        let refusal = |last| {
            let batches = [pair.as_bytes(), part, last];
            refusal_of_run("BLASTP", super::QueryScopeSpan::Batch, b"", &batches)
        };
        assert_eq!(refusal(EMBL).is_some(), refuses, "{letters}");
        assert_eq!(refusal(GENBANK), None, "{letters}");
    }
    // Review RVPPOJ K2: of the queries of the batches before, one holds every key of the last query
    // here, and a later one a part of them, which the keys' batch may hold alone.
    for (between, refuses) in [("gb|KCW91020.1|", true), ("gb|KCW91021.1|", false)] {
        let pair = b">gb|KCW91010.1|KCNA a\nMK\n>gb|KCW91010.1| b\nMKVL\n";
        let whole = format!(
            ">gi|5|gb|KCW91020.1|K1 c\nMKVL\n>{between} d\nMKVL\n>gi|5|gb|KCW91020.1| e\nMKVL\n"
        );
        let batches = [&pair[..], whole.as_bytes(), EMBL];
        let refusal = refusal_of_run("BLASTP", super::QueryScopeSpan::Batch, b"", &batches);
        assert_eq!(refusal.is_some(), refuses, "{between}: {refusal:?}");
    }
}

/// The refusal that a run of `program` meets in the records of `fasta`, read as the search reads
/// them in batches of `size` letters.
fn refusal_of_cut_run(
    program: &'static str,
    span: super::QueryScopeSpan,
    size: u32,
    fasta: &str,
) -> Option<String> {
    refusal_of_sized_run(program, span, &super::LoopBatchSizes::Fixed(size), fasta)
}

/// `refusal_of_cut_run` in the batches of a loop with the sizes `sizes`, whose size stays.
fn refusal_of_sized_run(
    program: &'static str,
    span: super::QueryScopeSpan,
    sizes: &super::LoopBatchSizes,
    fasta: &str,
) -> Option<String> {
    let records = parsed_records(fasta.as_bytes());
    let lengths: Vec<usize> = records.iter().map(|record| record.seq().len()).collect();
    let skipped = vec![false; records.len()];
    let mut scopes = super::QueryScopes::new(span, program);
    let mut count = (super::BatchCount::of(Some(&scopes)).unwrap()).with_sizes(sizes);
    let mut start = 0;
    while start < records.len() {
        let (end, _) = super::BatchCount::next_batch(
            Some(&mut count),
            &|record| records[record].believed_shared(),
            &lengths,
            &skipped,
            start,
            sizes.current(),
            Some(&scopes),
        );
        let counted = Some(count.take_counted());
        let batch = start..end;
        let added =
            scopes.add_counted_batch(&records[batch.clone()], &skipped[batch], start, counted);
        if let Err(error) = added {
            return Some(error.to_string());
        }
        start = end;
    }
    None
}

// Review RVPPOJ N6: while no batch of the count or of the own keys has ended since they counted a
// query otherwise, both read one batch, and a query longer than the one that its keys find is what
// they read (a warning, as before the handles): the run is not refused for it.
#[test]
fn a_run_of_one_batch_by_either_count_is_read_as_before_the_handles() {
    use super::QueryScopeSpan::{Batch, Run};
    // The later query of the pair has more letters than the first (the keys count 2 for it), or
    // fewer (4); the last query repeats the second.
    let run = |pair: [&str; 2], last: &str| {
        let [first, later] = pair;
        format!(
            ">gb|KCW91011.1| a\nMKVLAMKVLA\n>emb|KCW91012.1| b\nMK\n>gb|KCW91010.1| c\n{first}\n\
             >gb|KCW91010.1|YY d\n{later}\n>lcl|o e\nMK\n>emb|KCW91012.1| f\n{last}\n"
        )
    };
    let (more, fewer) = (["MK", "MKVL"], ["MKVL", "MK"]);
    for span in [Batch, Run] {
        for pair in [more, fewer] {
            let fasta = run(pair, "MKVLAMK");
            assert_eq!(refusal_of_cut_run("BLASTP", span, 100, &fasta), None);
            // The count's batch ends at `e` (20 letters).
            assert!(refusal_of_cut_run("BLASTP", span, 20, &fasta).is_some());
            let shorter = run(pair, "MK");
            assert_eq!(refusal_of_cut_run("BLASTP", span, 20, &shorter), None);
        }
    }
    // The keys' batch ends at `e` too (22 letters), or alone.
    let fasta = run(fewer, "MKVLAMK");
    for (size, refuses) in [(20, true), (21, true), (23, false)] {
        let refusal = refusal_of_cut_run("BLASTP", Batch, size, &fasta);
        assert_eq!(refusal.is_some(), refuses, "{size}: {refusal:?}");
    }
}

// Review RVPPOL L5: where the own keys end their batch at the record that ends the count's, both
// start the next one there: `c` is read by the records of its own batch, as before the handles, but
// where the batch sizes follow the searches (`e`, longer than the `c` whose id it has, may be in its
// batch or not). `b` counts 4 letters by the keys, and 3 by the count.
#[test]
fn batches_that_end_together_by_either_count_start_the_next_one_together() {
    use super::QueryScopeSpan::Batch;
    let fasta = ">gi|6|gb|KCW91010.1| a\nMKVL\n>gb|KCW91010.1|KCNA b\nMKV\n\
                 >gi|6|gb|KCW91010.1|KCNB c\nMK\n>gi|5|emb|KCW91009.1| d\nMKVLA\n\
                 >gi|6|gb|KCW91010.1|KCNB e\nMKVLAM\n";
    for (size, refuses) in [(6, false), (7, false), (8, true), (100, false)] {
        let refusal = refusal_of_cut_run("BLASTP", Batch, size, fasta);
        assert_eq!(refusal.is_some(), refuses, "{size}: {refusal:?}");
        let mixer = super::BatchSizeMixer::new(100);
        let sizes = super::LoopBatchSizes::Mixed { size, mixer };
        let refusal = refusal_of_sized_run("BLASTN", Batch, &sizes, fasta);
        assert_eq!(refusal.is_some(), size < 100, "{size}: {refusal:?}");
    }
}

// A batch that the own keys end within the count's stops the run by them where its set-up fails:
// `c` is past its earlier record's end, and `d`, which they count by 30 letters, shorter than a
// codon.
#[test]
fn a_batch_of_the_keys_whose_set_up_fails_within_the_counts_decides() {
    use super::QueryScopeSpan::Run;
    let codons = "ACG".repeat(10);
    let fasta = format!(
        ">gb|KCW91010.1| a\nACG\n>gb|KCW91012.1| b\n{codons}\n>gb|KCW91010.1|YY c\nACGACG\n\
         >emb|KCW91012.1|YY d\nAC\n>dbj|KCW91013.1| e\n{codons}\n"
    );
    assert!(refusal_of_cut_run("BLASTX", Run, 30, &fasta).is_some());
    assert_eq!(refusal_of_cut_run("BLASTX", Run, 1000, &fasta), None);
}

// Review RVPPOG K3: DUST makes the info of a query's id with a name too.
#[test]
fn a_named_querys_type_counts_where_dust_reads_its_letters() {
    use super::{QueryMasks, QueryScopeSpan, QueryScopes};
    let named: &[u8] = b">emb|KCW91009.1|KCNA d\nMKVL\n";
    let then_repeats = false;
    for (masks, refuses) in [
        (QueryMasks::None, false),
        (QueryMasks::Repeats, false),
        (QueryMasks::Reads { then_repeats }, true),
    ] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN").with_query_masks(masks);
        let refusal = read_batches(&mut scopes, &[named, SPLIT]);
        assert_eq!(refusal.is_some(), refuses, "{masks:?}");
    }
}

// Hand case Z1 of line RG-XT item pp-names-distinct-bioseq: DUST asks for a named id without its name
// once the batch is read, so that another id of the batch made the info before it.
#[test]
fn a_named_querys_type_comes_after_those_of_its_batch() {
    use super::{QueryMasks, QueryScopeSpan, QueryScopes};
    let (named, other): (&[u8], &[u8]) = (
        b">gb|KCW91009.1|KCNB d\nMKVL\n",
        b">dbj|KCW91010.1| e\nMKVL\n",
    );
    let joined = [named, other].concat();
    let other_id = parsed_records(other)[0].believed().unwrap().best.clone();
    for (batches, given) in [(&[&joined[..]][..], false), (&[named, other][..], true)] {
        let mut scopes =
            QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_query_masks(QueryMasks::Reads {
                then_repeats: false,
            });
        assert_eq!(read_batches(&mut scopes, batches), None);
        assert_eq!(scopes.gives_other_type(&other_id), given);
    }
}

// Fuzz h7 183 and d7 72: a query of one Seq-id that repeats an earlier one is written as that one, so
// its type mixes no info where no report writes the queries' own Seq-ids (`with_queries_as_found`).
#[test]
fn the_type_of_a_repeat_counts_where_a_report_writes_its_own_id() {
    use super::{outfmts_write_found_queries, QueryScopeSpan, QueryScopes};
    let (first, repeat): (&[u8], &[u8]) =
        (b">emb|KCW91009.2| d\nMKVL\n", b">dbj|KCW91009.2| e\nMKVL\n");
    for (outfmts, refuses) in [
        (&["5"][..], false),
        (&["0", "6 qseqid", "15", "17"][..], false),
        (&["8"][..], true),
        (&["5", "11"][..], true),
    ] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
            .with_queries_as_found(outfmts_write_found_queries(outfmts));
        let refusal = read_batches(&mut scopes, &[SPLIT, first, repeat]);
        assert_eq!(refusal.is_some(), refuses, "{outfmts:?}: {refusal:?}");
    }
}

// Line RG-XT item pp-names-distinct-bioseq: two types in one info refuse a run only where its output
// writes one of them (`FoundWriters::types_written`).
#[test]
fn an_info_with_two_types_refuses_a_run_that_writes_one_of_them() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::seqid::mask_handle::TypesWritten;
    let behind_gi: &[u8] = b">gi|9|emb|KCW91009.1| d\nMKVL\n";
    // Of `SPLIT`, the Seq-loc id of the first record has the type gb.
    let gis: &[u8] = b">gi|6|gb|KCW91010.1| a\nMKVL\n>gi|7|gb|KCW91010.1|KCNB b\nMKV\n";
    for (written, pair, record, refuses) in [
        (TypesWritten::None, SPLIT, EMBL, false),
        (TypesWritten::SeqAlignIds, SPLIT, behind_gi, true),
        (TypesWritten::SeqAlignIds, gis, EMBL, true),
        (TypesWritten::SeqAlignIds, gis, behind_gi, false),
        (TypesWritten::All, gis, behind_gi, true),
    ] {
        let subjects = parsed_records(record);
        let ids = || subjects.iter().map(|subject| subject.believed());
        let mut scopes =
            QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_subject_types(written, ids());
        let refusal = read_batches(&mut scopes, &[pair]);
        assert_eq!(
            refusal.is_some(),
            refuses,
            "-subject {written:?}: {refusal:?}"
        );
        // The same record as a later query, and as a reported database sequence.
        let mut scopes =
            QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_subject_types(written, []);
        let refusal = read_batches(&mut scopes, &[pair, record]);
        assert_eq!(refusal.is_some(), refuses, "query {written:?}: {refusal:?}");
        let mut scopes =
            QueryScopes::new(QueryScopeSpan::Run, "BLASTP").with_subject_types(written, []);
        assert_eq!(read_batches(&mut scopes, &[pair]), None);
        let reported = crate::report::db_subject::ParsedSubject::of_record(
            ids().next().unwrap().unwrap(),
            b"s",
        );
        let refusal = scopes.refuse_reported_types([&reported], false);
        assert_eq!(refusal.is_err(), refuses, "-db {written:?}: {refusal:?}");
    }
}

// Review RVPPOG K4: NCBI reads the Seq-ids of every definition line of a sequence that it reports.
#[test]
fn the_types_of_a_reported_sequences_other_definition_line_count() {
    use super::{QueryScopeSpan, QueryScopes};
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::{BlastDefline, DeflineSet};
    for (second, refuses) in [(EMBL, true), (GENBANK, false)] {
        let lines = [&b">lcl|first s\nMK\n"[..], second].map(|line| BlastDefline {
            ids: parsed_records(line)[0].believed().unwrap().ids.clone(),
            ..Default::default()
        });
        let reported = ParsedSubject::new(DeflineSet::from(lines.to_vec())).unwrap();
        assert_eq!(reported.bioseq_line(), 0);
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTP");
        assert_eq!(read_batches(&mut scopes, &[SPLIT]), None);
        let refusal = scopes.refuse_reported_types([&reported], false);
        assert_eq!(refusal.is_err(), refuses);
    }
}

// Review RVPPOF F5: SAM of a `-subject` record whose accession a query has is not followed where a
// repeated id joins two queries that differ in another id and have the record's; a repeat of no
// relation to the record, at hand or not, changes nothing.
#[test]
fn sam_of_a_subject_record_asks_the_repeats_of_its_own_ids_alone() {
    use super::{QueryScopeSpan, QueryScopes};
    let record = &parsed_records(b">gb|KCW91010.1| s\nMK\n")[0];
    let ids = record.believed().expect("a parsed id");
    let subject = crate::report::db_subject::ParsedSubject::of_record(ids, b"s");
    let unsure = |fasta: &[u8], at_hand: &[usize]| {
        let queries = parsed_records(fasta);
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
        scopes
            .add_batch(&queries, &vec![false; queries.len()], 0)
            .unwrap();
        scopes.sam_unsure(&subject, &|item| {
            queries
                .get(item)
                .filter(|_| at_hand.contains(&item))?
                .believed()
        })
    };
    let unrelated = b">gb|KCW91010.1| a\nMKV\n>lcl|r b\nMK\n>lcl|r b\nMK\n";
    assert!(!unsure(unrelated, &[0]));
    assert!(!unsure(unrelated, &[0, 1, 2]));
    let related = b">gi|77|gb|KCW91010.1|NMA a\nMKV\n>gi|77|gb|KCW91010.1| b\nMK\n";
    assert!(unsure(related, &[0, 1]));
    assert!(unsure(related, &[0]) && unsure(related, &[1]));
}

// Fact check RVPPNDOC C3: a record that a report before showed as a query is that query in SAM's
// lines too, whichever query joins it by that find. Not where a query of the batch has another id
// for which the scope keeps that query (`gi|5|gb|X.1|`, itself by the gi, which NCBI's SAM looks up
// again by the accession). A record that a `-query_loc` range skips before them changes nothing
// (review RVPPOR S2: the scope numbers it, the run's searched queries do not).
#[test]
fn sam_follows_a_record_that_a_report_before_showed() {
    use super::{KeptFind, QueryScopeSpan, QueryScopes};
    let subject_of = |id: &str| {
        let record = &parsed_records(format!(">{id} s\nMK\n").as_bytes())[0];
        let ids = record.believed().expect("a parsed id");
        crate::report::db_subject::ParsedSubject::of_record(ids, b"s")
    };
    let subject = subject_of("gb|KCW91010.1|");
    let unsure = |first: &str, later: &str, told: bool| {
        let of_skipped = |skips: bool| {
            let fasta = format!(">lcl|skipped s\nM\n>{first} a\nMKV\n>{later} b\nMK\n");
            let queries = &parsed_records(fasta.as_bytes())[usize::from(!skips)..];
            let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN")
                .with_record_finds(true, true, false);
            // The first batch holds the skipped record and the first query.
            let (batch, later) = queries.split_at(queries.len() - 1);
            let skipped = &[true, false][usize::from(!skips)..];
            scopes.add_batch(batch, skipped, 0).unwrap();
            if told {
                let find = scopes.record_find_to_keep(subject.alignment_id(), searched(0));
                let find: KeptFind = find.expect("a find of a query's accession");
                scopes.keep_finds(vec![find]);
            }
            scopes.add_batch(later, &[false], 1).unwrap();
            scopes.sam_unsure(&subject, &|item| queries.get(item)?.believed())
        };
        let unsure = of_skipped(false);
        assert_eq!(of_skipped(true), unsure, "{first} {later}");
        unsure
    };
    for (first, later) in [
        ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|"),
        ("gi|5|gb|KCW91010.1|KCNA", "gb|KCW91010.1|"),
        ("gi|5|gb|KCW91010.1|KCNA", "gi|5|gb|KCW91010.1|"),
    ] {
        assert!(!unsure(first, later, true), "{first} {later}");
    }
    assert!(unsure("gb|KCW91010.1|KCNA", "gi|5|gb|KCW91010.1|", true));
    assert!(unsure(
        "gi|5|gb|KCW91010.1|KCNA",
        "gi|5|gb|KCW91010.1|",
        false
    ));
}

// Review RVPPOE E4: a repeated query is a Bioseq of its own in NCBI's scope too, which a sequence of
// its other id is found as. Its view holds that Bioseq where it has the earlier one's title and
// letters (a record under its old and its new defline).
#[test]
fn a_repeated_query_s_view_holds_its_own_bioseq_where_only_the_ids_differ() {
    use super::RepeatQuery;
    let own_ids = |defline: &str| {
        let fasta = format!(">gi|77|gb|KCW91010.1|NMA t\nMKVL\n>gi|77|gb|KCW91010.1| {defline}\n");
        let records = parsed_records(fasta.as_bytes());
        let repeat = RepeatQuery {
            past_end: None,
            first_input: 0,
            first_length: 4,
        };
        let mut view = records[1].clone();
        repeat.set_up_view(&mut view, &records[0], false);
        assert_eq!(view.believed(), records[0].believed());
        let like = view.source.as_ref().unwrap().own_like();
        let whole = view.own_bioseq_ids() == records[1].believed();
        (whole, [like.title, like.length, like.letters])
    };
    assert_eq!(own_ids("t\nMKvl"), (true, [true, true, true]));
    assert_eq!(own_ids("t\nMKV"), (false, [true, false, false]));
    assert_eq!(own_ids("t\nMKVI"), (false, [true, true, false]));
    assert_eq!(own_ids("u\nMKVL"), (false, [false, true, true]));
}

// #2186 joined with #2244: a scope numbers its records by input record, those that a `-query_loc`
// range skips too, and the reports number the searched queries: the one place that turns the one
// number into the other (`QueryScopes::holder_of`, `item_of`), and the batch of a record.
#[test]
fn a_scope_s_record_is_the_searched_query_after_those_skipped_before_it() {
    use super::{QueryScopeSpan, QueryScopes};
    let batches: [&[bool]; 4] = [
        &[true, true, false],
        &[false],
        &[false, true, false],
        &[true, false],
    ];
    for span in [QueryScopeSpan::Run, QueryScopeSpan::Batch] {
        let mut scopes = QueryScopes::new(span, "BLASTN").with_batch_starts(true);
        let (mut holders, mut batch_of, mut query) = (Vec::new(), Vec::new(), 0);
        for (batch, skipped) in batches.iter().enumerate() {
            let first = holders.len();
            let fasta: String = (0..skipped.len())
                .map(|place| format!(">lcl|r{} r\nMK\n", first + place))
                .collect();
            (scopes.add_batch(&parsed_records(fasta.as_bytes()), skipped, query)).unwrap();
            for &skips in *skipped {
                holders.push(if skips {
                    HolderRecord::Skipped(holders.len())
                } else {
                    query += 1;
                    searched(query - 1)
                });
                batch_of.push(batch);
            }
        }
        for (item, &holder) in holders.iter().enumerate() {
            assert_eq!(scopes.holder_of(item), holder, "{span:?} {item}");
            assert_eq!(scopes.item_of(holder), item, "{span:?} {item}");
            for (other, &reports) in holders.iter().enumerate() {
                let HolderRecord::Searched(reports) = reports else {
                    continue;
                };
                // A scope of one batch does not tell the batches apart.
                let same = span == QueryScopeSpan::Batch || batch_of[item] == batch_of[other];
                assert_eq!(scopes.in_batch_of(reports, holder), same, "{item} {other}");
            }
        }
    }
}

// Reviews RVPPOE E3 and RVPPOC N4: the records that an input read once keeps for the later ones.
#[test]
fn each_first_record_of_a_handle_is_kept_for_a_later_one_of_its_key() {
    let listed = |fasta: &[u8]| super::repeated_earlier(&parsed_records(fasta), "BLASTN");
    let of = |ids: &[&str]| {
        let fasta: String = ids.iter().map(|id| format!(">{id} x\nMK\n")).collect();
        listed(fasta.as_bytes())
    };
    let (named, other) = ("gb|KCW91010.1|KCNA", "emb|KCW91010.1|");
    assert_eq!(of(&[named, other, other]), [0, 1]);
    assert_eq!(of(&[named, other, "gb|KCW91010.1|KCNB"]), [0, 1]);
    assert_eq!(of(&[named, "lcl|a", other]), [0]);
    assert_eq!(of(&[named, "lcl|a", "gb|KCW91011.1|"]), [0; 0]);
    // An accession of another version, or alone: DUST and the reports may bind one to the other.
    for later in ["gb|KCW91010.2|", "gb|KCW91010|", "ref|kcw91010.3|"] {
        assert_eq!(of(&[named, "lcl|a", later]), [0], "{later}");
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
        let mut views = QueryScopes::new(span, "BLASTX")
            .with_batch_scope(Some(BatchScope::Repeats(vec![(0, repeat)])));
        let records = parsed_records(batches[1]);
        views.add_batch(&records, &[false], 0).unwrap();
        assert!(views.at_prefetch(0).is_none(), "{span:?}");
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

// Line RG-XT items qloc-ownid (review RVQLK Q7) and pp-names-distinct-bioseq: a query read as a
// repeat is a Bioseq of its own ids in NCBI's scope (`FastaRecord::seq_loc_believed`), whatever the
// earlier record's, also once cut, where its record shows the earlier one's; with that one's title
// and letters it holds that Bioseq whole (`FastaRecord::own_bioseq_ids`), and its title tells the
// two apart.
#[test]
fn a_repeats_view_keeps_its_own_ids_for_the_scope() {
    use super::RepeatQuery;
    use crate::report::query_bioseq::QueryRecordRef;
    let repeat = RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 5,
    };
    for (first, second) in [
        ("gb|AB000001.1|", "ref|AB000001.1|"),
        ("gb|AB000001.1|", "gb|AB000001.1|NAMEA"),
        ("gb|AB000001.1|", "emb|AB000001.1|"),
        ("gb|AB000001.1|ref|NP_1.1|", "ref|NP_1.1|"),
        ("lcl|q1", "lcl|q1"),
    ] {
        for same_title in [true, false] {
            let title = if same_title { "a" } else { "b" };
            let fasta = format!(">{first} a\nMKVLA\n>{second} {title}\nMKVLA\n");
            let mut records = parsed_records(fasta.as_bytes());
            let mut view = records.pop().unwrap();
            let earlier = records.pop().unwrap();
            let own = view.believed().unwrap().ids.clone();
            // Set up twice, as a batch's view is again for its report.
            for _ in 0..2 {
                repeat.set_up_view(&mut view, &earlier, false);
            }
            let shown = &earlier.believed().unwrap().ids;
            assert_eq!(&view.believed().unwrap().ids, shown, "{second}");
            for record in [&view, &view.cut(1, 4)] {
                assert_eq!(record.seq_loc_believed().unwrap().ids, own, "{second}");
                let held = &record.own_bioseq_ids().unwrap().ids;
                assert_eq!(held, if same_title { &own } else { shown }, "{second}");
                let read = QueryRecordRef::of(record);
                assert_eq!(read.own_ids().unwrap().ids, own, "{second}");
                assert_eq!((read.length, read.letters), (5, &b"MKVLA"[..]), "{second}");
            }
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
    // NCBI's warnings name the query by its Seq-loc's id, its own record's, with the title of the
    // earlier record (rows `db.ppn.*.girep*`), whichever trait or view of the names gives it.
    use crate::blastinput::fasta_reader::InputRecord;
    assert_eq!(view.warning_id(), b"NP_000001");
    assert_eq!(view.believed_warning_id(), Some(&b"NP_000001"[..]));
    assert_eq!(first.warning_id(), b"AB000001");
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
    stopped.add_stopped_batch(&third, &[false], 2, None);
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
    scopes.add_stopped_batch(&parsed_records(b">q1\nMKV\n"), &[false], 1, None);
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
    assert_eq!(scope.letter_count(None, 0), 0);
    assert_eq!(scope.letter_count(None, 1), 60);
    assert_eq!(scope.letter_count(None, 2), (u32::MAX - 1) as usize);

    scope.note_letters((3, u32::MAX as usize));
    assert_eq!(scope.letter_count(None, 3), u32::MAX as usize);
    #[cfg(target_pointer_width = "64")]
    {
        let huge = (u32::MAX as usize) + 12345;
        scope.note_letters((4, huge));
        assert_eq!(scope.letter_count(None, 4), huge);
        scope.note_letters((4, huge + 1));
        assert_eq!(scope.letter_count(None, 4), huge + 1);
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
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    let local = |id: &str| ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec()));
    let set = SubjectFinds {
        finds: vec![1, 3],
        named: vec![local("s1"), local("s3")],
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
    use crate::report::query_bioseq::Named;
    assert!(
        matches!(one.check_name(0), Some(Named::Twin(id, twin)) if *id == local("s3") && twin.weak)
    );
    assert!(matches!(
        set.of_one(1).check_name(0),
        Some(Named::Record(_))
    ));
    assert_eq!(set.of_one(1).named(0), Some(&local("s1")));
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
    // A query that is first with the handle of an own key that an earlier batch's holds by another
    // (a name, then none): outfmt 5 may read it as that one (`QueryScopes::keep_finds`).
    let handle = b">gb|KCW91010.1|KCNA a\nMKVLA\n>gb|KCW91010.1| b\nMKV\n";
    assert!(meets(handle, fixed(5), None));
    assert!(!meets(handle, fixed(100), None));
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
