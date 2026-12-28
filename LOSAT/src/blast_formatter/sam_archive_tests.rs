//! The SAM output format of a BLAST archive (`print_object`): the lengths of its references.
//! The records themselves are `report::sam`'s (`SamDocument::query_aligns`, its tests), and
//! the archives' rows of `tests/blast_formatter` (`of17_*`) run the whole object.

use std::sync::Arc;

use super::*;
use crate::algorithm::common::database::StoredTitle;
use crate::report::db_subject::ParsedSubject;
use crate::report::serial::seqalign::Strand;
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
/// to NCBI's `TSeqPos`) through the object's subject slot (`Slots::add`, `Slots::reference`)
/// into the document: with the subjects as the references (`SR`) its `@SQ` line writes its true
/// length, with the query as the reference its true length gives the record's back clip
/// (`AddRow`), as the search's SAM writes both.
#[test]
fn a_subject_reference_of_2_32_letters_or_more_writes_its_true_length() {
    let mut subjects = Subjects::default();
    subjects.sources.push(database_subject());
    subjects.facts.push((true, (1 << 32) + 5));
    let id = ParsedSeqId::Local(ObjectId::Str(b"big".to_vec()));
    let query_id = ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()));
    let dense_seg = PairDenseg::new(&[0, 100], [120], [Strand::Plus, Strand::Plus], [1, 1]);
    let text = |spec: &[u8]| {
        let spec = SamSpec::parse(spec);
        let mut slots = Slots::default();
        let slot = slots.add(&id, (id.clone(), 0), &subjects, spec).unwrap();
        let subject = slots.reference(slot, &subjects.sources);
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

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, 206-232
/// A subject that no Bioseq holds (`SubjectSource::NoBioseq`), between two of a Bioseq: with `SQ`
/// its letters are one `N` for each letter of its range on both strands, with no clip after the
/// range; as the reference (`SR`) it ends the query with LOSAT's refusal after the record before
/// it, and is not in `@SQ`. Rows `wkfl3_Vk_17`, `wkfl3_Vl_17`.
#[test]
fn a_subject_that_no_bioseq_holds_has_n_letters_and_ends_the_query_as_a_reference() {
    let local = |id: &str| ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec()));
    let ids = [local("held"), local("none"), local("Query_1")];
    let mut subjects = Subjects::default();
    let none = Arc::new(ParsedSubject::no_bioseq(ids[1].clone()));
    subjects.sources = vec![SubjectSource::Bioseq(0), SubjectSource::NoBioseq(none)];
    subjects.facts = vec![(true, 50), (true, 0)];
    let at = |start, strand| PairDenseg::new(&[start, 5], [4], [Strand::Plus, strand], [1, 1]);
    let dense_segs = [
        (0, at(0, Strand::Plus)),
        (1, at(10, Strand::Plus)),
        (1, at(20, Strand::Minus)),
        (0, at(30, Strand::Plus)),
    ];
    let run = |spec: &[u8]| {
        let spec = SamSpec::parse(spec);
        let mut slots = Slots::default();
        for (at, id) in ids[..2].iter().enumerate() {
            slots.add(id, (id.clone(), at), &subjects, spec).unwrap();
        }
        let references = [0, 1].map(|slot| slots.reference(slot, &subjects.sources));
        let query = SamSequence {
            record: SamId::Query(QueryRecord {
                id: SeqId::Db(&ids[2]),
                searched_length: 60,
                offset: 0,
            }),
            key: SamKey::Own(0),
            index: 0,
            length: 60,
        };
        let aligns = dense_segs.each_ref().map(|(subject, dense_seg)| SamAlign {
            subject: *subject,
            dense_seg,
            scores: SamScores::default(),
            sort_evalue: None,
        });
        let mut document = SamDocument::new(spec, "2.17.0+", None);
        let added = document.query_aligns(&query, &references, &aligns, &mut OfHeld);
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let lines = text
            .lines()
            .filter(|line| !line.starts_with("@HD") && !line.starts_with("@PG"));
        let shown = |line: &str| {
            let fields: Vec<&str> = line.split('\t').collect();
            match fields[..] {
                ["@SQ", name, length] => format!("{name} {length}"),
                _ => [0, 1, 2, 3, 5, 9].map(|at| fields[at]).join(" "),
            }
        };
        let end = added.map_err(|error| error.to_string());
        (lines.map(shown).collect::<Vec<_>>(), end)
    };
    assert_eq!(
        run(b"SQ"),
        (
            [
                "SN:Query_1 LN:60",
                "held 0 Query_1 1 5H4M41H ACGT",
                "none 0 Query_1 11 5H4M NNNN",
                "none 16 Query_1 21 4M5H NNNN",
                "held 0 Query_1 31 5H4M41H ACGT",
            ]
            .map(String::from)
            .to_vec(),
            Ok(true)
        )
    );
    let (lines, end) = run(b"SR");
    assert_eq!(
        lines,
        ["SN:held LN:50", "Query_1 0 held 6 4M56H *"].map(String::from)
    );
    let end = end.unwrap_err();
    assert!(
        end.starts_with(
            "subject Seq-id lcl|none, by which NCBI BLAST+'s scope gets no Bioseq; NCBI BLAST+ \
             stops with a null pointer exception (exit 255) at the @SQ line"
        ),
        "{end}"
    );
}

/// Letters of subject 0 alone.
struct OfHeld;

impl SamLetters for OfHeld {
    fn letters(
        &mut self,
        row: SamRow,
        index: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        assert_eq!((row, index, from, to), (SamRow::Subject, 0, 5, 9));
        out.extend_from_slice(b"ACGT");
        Ok(())
    }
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
