//! The SAM output format of a BLAST archive (`print_object`): the lengths of its references.
//! The records themselves are `report::sam`'s (`SamDocument::query_aligns`, its tests), and
//! the archives' rows of `tests/blast_formatter` (`of17_*`) run the whole object.

use super::*;
use crate::algorithm::common::database::StoredTitle;
use crate::blast_formatter::tabular::LoaderRun;
use crate::report::serial::seqalign::Strand;
use crate::seqid::id_scope::ScopeIndex;
use crate::seqid::model::ObjectId;

/// The refusal of a Bioseq declaring 4294967295 letters, as the run reports it.
const DECLARES_INVALID_ERROR: &str = "the SAM output format (17) of a BLAST archive with a \
     Bioseq declaring 4294967295 letters is not supported by LOSAT's BLAST_FORMATTER";

/// A database subject (`SubjectSource::Database`) of a stored title.
fn database_subject() -> SubjectSource {
    SubjectSource::Database {
        oid: 0,
        ordinal: 0,
        header: ReportedHeader::Stored(StoredTitle::default()),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:183-186, :208-221
// A query's `GetBioseqLength` is a `TSeqPos`: every length below 4294967295 is written as it
// is; a Bioseq declaring 4294967295 letters, whose length NCBI takes from its sequence map where
// its scope made one, is refused by name, and so is a length that a `TSeqPos` does not hold.
#[test]
fn a_query_reference_length_is_a_32_bit_unsigned_length() {
    for length in [0, 1, i64::from(i32::MAX), 1 << 31, i64::from(u32::MAX) - 1] {
        assert_eq!(
            query_reference_length(length).ok(),
            u32::try_from(length).ok()
        );
    }
    for length in [i64::from(u32::MAX), 1 << 32, (1 << 32) + 5, -1] {
        let error = query_reference_length(length).unwrap_err();
        assert_eq!(error.to_string(), DECLARES_INVALID_ERROR, "{length}");
    }
}

/// A subject's length is its true length (Owner 2026-11-30 Q-LS-OUT=A, as the search's SAM
/// writes it): a database sequence's, 4294967295 and 2^32 or more too; a Bioseq of the request
/// (a `-subject` Bioseq, or a query's that a Seq-align names as its subject) declaring 4294967295
/// letters keeps the query's refusal.
#[test]
fn a_subject_reference_length_is_its_true_length() {
    for source in [
        SubjectSource::Bioseq(0),
        SubjectSource::Query(1),
        database_subject(),
    ] {
        for length in [0, 1 << 31, i64::from(u32::MAX) - 1] {
            assert_eq!(subject_reference_length(&source, length).ok(), Some(length));
        }
    }
    for length in [i64::from(u32::MAX), 1 << 32, (1 << 32) + 5, (1 << 33) + 5] {
        assert_eq!(
            subject_reference_length(&database_subject(), length).ok(),
            Some(length)
        );
    }
    for source in [SubjectSource::Bioseq(0), SubjectSource::Query(1)] {
        let error = subject_reference_length(&source, i64::from(u32::MAX)).unwrap_err();
        assert_eq!(error.to_string(), DECLARES_INVALID_ERROR);
    }
}

/// No letters: the records below write no `SEQ`.
struct NoLetters;

impl SamLetters for NoLetters {
    fn letters(&mut self, _: SamRow, _: usize, _: usize, _: usize, _: &mut Vec<u8>) -> Result<()> {
        unreachable!("no SEQ")
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:183-186, :208-221
/// A database subject of 2^32 + 5 letters (the archive's reader holds a Bioseq's declared length
/// to NCBI's `TSeqPos`) through the object's subject slot (`Slots::slot_of`, `Slots::reference`)
/// into the document: with the subjects as the references (`SR`) its `@SQ` line writes its true
/// length, with the query as the reference its true length gives the record's back clip
/// (`AddRow`), as the search's SAM writes both.
#[test]
fn a_subject_reference_of_2_32_letters_or_more_writes_its_true_length() {
    let mut subjects = Subjects::default();
    subjects.sources.push(database_subject());
    subjects.facts.push((true, (1 << 32) + 5));
    let scope = ScopeBioseqs::new(
        &[],
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
    let id = ParsedSeqId::Local(ObjectId::Str(b"big".to_vec()));
    let query_id = ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()));
    let dense_seg = PairDenseg::new(&[0, 100], [120], [Strand::Plus, Strand::Plus], [1, 1]);
    let text = |spec: &[u8]| {
        let spec = SamSpec::parse(spec);
        let mut slots = Slots::default();
        let slot = slots.slot_of(&id, 0, &subjects, &scope, spec).unwrap();
        let subject = slots.reference(slot, &subjects);
        assert_eq!(subject.length, 4294967301);
        let query = SamSequence {
            record: SamId::Query(QueryRecord {
                id: SeqId::Db(&query_id),
                searched_length: 120,
                offset: 0,
            }),
            key: SamKey::Own(0),
            index: 0,
            length: 120,
        };
        let align = SamAlign {
            subject: 0,
            dense_seg: &dense_seg,
            scores: SamScores {
                score: Some(117),
                ..SamScores::default()
            },
            sort_evalue: None,
        };
        let mut document = SamDocument::new(spec, "2.17.0+", None);
        assert!(document
            .query_aligns(&query, &[subject], &[align], &mut NoLetters)
            .unwrap());
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        String::from_utf8(out).unwrap()
    };
    let text_sr = text(b"SR");
    assert!(
        text_sr.contains("\n@SQ\tSN:big\tLN:4294967301\n"),
        "{text_sr}"
    );
    let text_default = text(b"");
    assert!(
        text_default.contains("\n@SQ\tSN:Query_1\tLN:120\n"),
        "{text_default}"
    );
    assert!(
        text_default.contains("\nbig\t0\tQuery_1\t1\t255\t100H120M4294967081H\t"),
        "{text_default}"
    );
}

/// Review 14 of PR #2182, M3: two Bioseqs of one name are compared in the records' own ranges
/// alone (row `d75_y_17sq`).
#[test]
fn the_letters_of_the_records_own_ranges_are_compared() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::member, table::named};
    let seq = |letters: &str| {
        format!(
            "seq {{ id {{ genbank {{ name \"LOCUSY\" }} }}, inst {{ repr raw, mol aa, length {}, \
             seq-data ncbieaa \"{letters}\" }} }}",
            letters.len()
        )
    };
    let text = format!(
        "Bioseq-set ::= {{ seq-set {{ {}, {} }} }}",
        seq("MKVLMKVL"),
        seq("MKVLMKVA")
    );
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap();
    let set = V::new(named::BIOSEQ_SET, &value).field(member::bioseq_set::SEQ_SET);
    let bioseq = |n| Bioseq::of(set.item(n).unwrap().choice().1);
    let (a, b) = (bioseq(0), bioseq(1));
    let same = |other, ranges: &[Range<usize>]| same_letters(a, other, ranges);
    assert!(same(b, &[]) && same(b, &[0..3, 2..7]));
    assert!(!same(b, &[0..3, 6..8]) && !same(b, &[0..9]));
    assert!(same(a, &[0..8]));

    let gapped = PairDenseg::new(
        &[0, 100, 4, -1, 6, 104],
        [4, 2, 5],
        [Strand::Plus, Strand::Plus],
        [1, 1],
    );
    assert_eq!(subject_range(&gapped), Some(100..109));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
/// Whether the default mode's sort keeps the Seq-aligns' order: by the start of the query row, then
/// the e-value (`print_object`, the lookups of an id that throws; rows `pigl_sam_*`).
#[test]
fn the_sort_of_the_default_mode_keeps_seq_aligns_in_the_order_of_their_starts() {
    let at = |start| PairDenseg::new(&[start, 0], [10], [Strand::Plus, Strand::Plus], [1, 1]);
    let (first, second) = (at(0), at(78));
    let align = |dense_seg, evalue| SamAlign {
        subject: 0,
        dense_seg,
        scores: SamScores::default(),
        sort_evalue: Some(evalue),
    };
    let in_order = |a, b| in_start_order(&[a, b]);
    assert!(in_order(align(&first, 1.0), align(&second, 0.0)));
    assert!(!in_order(align(&second, 0.0), align(&first, 1.0)));
    assert!(in_order(align(&first, 1.0), align(&first, 1.0)));
    assert!(!in_order(align(&first, 1.0), align(&first, 0.0)));
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:222-239
/// Review 21 of PR #2182, M3 a: the record of a subject that no Bioseq holds has an `N` for each
/// letter of its range and no clip after it (archive mb001).
#[test]
fn a_subject_without_a_bioseq_writes_ns() {
    use crate::report::db_subject::ParsedSubject;
    let id = ParsedSeqId::Local(ObjectId::Str(b"z".to_vec()));
    let mut subjects = Subjects::default();
    let unheld = ParsedSubject::no_bioseq(id.clone());
    subjects
        .sources
        .push(SubjectSource::NoBioseq(std::sync::Arc::new(unheld)));
    subjects.facts.push((true, 0));
    let scope = ScopeBioseqs::new(
        &[],
        &[],
        ScopeIndex::default(),
        &LoaderRun::default(),
        false,
    );
    let query_id = ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()));
    let dense_seg = PairDenseg::new(&[0, 100], [12], [Strand::Plus, Strand::Plus], [1, 1]);
    let spec = SamSpec::parse(b"SQ");
    let mut slots = Slots::default();
    let slot = slots.slot_of(&id, 0, &subjects, &scope, spec).unwrap();
    let query = SamSequence {
        record: SamId::Query(QueryRecord {
            id: SeqId::Db(&query_id),
            searched_length: 12,
            offset: 0,
        }),
        key: SamKey::Own(0),
        index: 0,
        length: 12,
    };
    let align = SamAlign {
        subject: 0,
        dense_seg: &dense_seg,
        scores: SamScores::default(),
        sort_evalue: None,
    };
    let mut document = SamDocument::new(spec, "2.17.0+", None);
    let subject = slots.reference(slot, &subjects);
    assert!(document
        .query_aligns(&query, &[subject], &[align], &mut NoLetters)
        .unwrap());
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    assert!(
        text.contains("\nz\t0\tQuery_1\t1\t255\t100H12M\t*\t0\t0\tNNNNNNNNNNNN\t*"),
        "{text}"
    );
}
