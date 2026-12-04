use super::*;

// A stored gap residue is a `-` at a column where the row has letters; a gap column's `-` is
// not one.
#[test]
fn stored_gap_columns_are_letters_shown_as_gaps() {
    let ds = PairDenseg {
        starts: vec![0, 0, -1, 3, 3, 5],
        lens: vec![3, 2, 2],
        strands: [Strand::Unknown, Strand::Unknown],
        widths: [1, 1],
        first_minus: false,
        wrapped: [false; 2],
        translated: false,
    };
    // Query row: letters, then a gap of 2, then letters; its `-` at column 1 is a residue.
    assert_eq!(stored_gap_columns(&ds, b"A-C--DE", 0), vec![1]);
    // Subject row: letters everywhere; its `-` at columns 3 and 6 are residues.
    assert_eq!(stored_gap_columns(&ds, b"ACD-EF-", 1), vec![3, 6]);
    assert!(stored_gap_columns(&ds, b"ACDEFGH", 1).is_empty());
}

// The subject letters that the rows read (`row_extent` of row 1): from the first to the last
// letter of row 1.
#[test]
fn row_extent_spans_row_one() {
    let ds = PairDenseg {
        starts: vec![10, 20, 13, -1, 15, 23],
        lens: vec![3, 2, 4],
        strands: [Strand::Plus, Strand::Plus],
        widths: [1, 1],
        first_minus: false,
        wrapped: [false; 2],
        translated: false,
    };
    assert_eq!(row_extent(&ds, 1), Some((20, 26)));
}

/// A sink whose writes fail from the `fail_at`th on, recording the regions (`Site`) and flushes
/// that `StreamOut` declares before the failure.
struct FailingSink {
    writes: usize,
    fail_at: usize,
    events: Vec<&'static str>,
}

impl ReportSink for FailingSink {
    fn write(&mut self, _bytes: &[u8]) -> Result<()> {
        self.writes += 1;
        self.events.push("write");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("write failed"));
        }
        Ok(())
    }

    fn lookup(&mut self, _pending: &mut Vec<u8>) -> Result<()> {
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.writes += 1;
        self.events.push("flush");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("flush failed"));
        }
        Ok(())
    }

    fn site(&mut self, site: Site) -> Result<()> {
        self.events.push(match site {
            Site::Alignments => "site:alignments",
            Site::Report => "site:report",
            _ => "site:other",
        });
        Ok(())
    }

    fn post(&mut self, _lines: &[u8]) {}

    fn badbit(&mut self) -> Result<()> {
        self.events.push("badbit");
        Err(anyhow::anyhow!("badbit"))
    }

    fn sam_records(&mut self, _document: crate::report::sam::SamDocument) {
        unreachable!("a pairwise report has no SAM records")
    }
}

#[test]
fn stream_out_forwards_regions_flushes_and_badbit_to_the_sink() {
    use crate::report::ostream::DisplaySeqalign;
    // Entering and leaving `DisplaySeqalign` declares `Site::Alignments` around the alignment
    // writes and flush, then returns to `Site::Report`; a failure stops in that region.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: 3,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        out.write_all(b"heading\n").unwrap();
        display.enter(&mut out).unwrap();
        let written = out
            .write_all(b"alignment\n")
            .and_then(|()| display.leave(&mut out));
        assert!(written.is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["write", "site:alignments", "write", "flush"]
    );

    // A full pass leaves the alignments region and forwards `badbit`.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: usize::MAX,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        display.enter(&mut out).unwrap();
        out.write_all(b"alignment\n").unwrap();
        display.leave(&mut out).unwrap();
        assert!(out.badbit().is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["site:alignments", "write", "flush", "site:report", "badbit"]
    );
}

fn translated_query_hit(row: &str, ends: (usize, usize), frame: i8) -> PairwiseHit {
    PairwiseHit {
        hit: crate::common::Hit {
            identity: 100.0,
            length: row.len(),
            mismatch: 0,
            gapopen: 0,
            q_start: ends.0,
            q_end: ends.1,
            s_start: 1,
            s_end: row.len(),
            e_value: 1e-5,
            bit_score: 30.0,
            num_ident: row.len(),
            query_frame: i32::from(frame),
            query_length: 30,
            q_idx: 0,
            s_idx: 0,
            raw_score: 60,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: row.len(),
        },
        query_seq: Some(row.to_string()),
        subject_seq: Some(row.to_string()),
        query_frame: Some(frame),
        subject_frame: None,
        positives: Some(row.len()),
        gaps: Some(0),
        subject_length: Some(row.len()),
        subject_title: None,
        comp_adjust_method: None,
        sum_n: None,
        subject_stored_gaps: Vec::new(),
        query_stored_gaps: Vec::new(),
        query_case: Default::default(),
        seqalign_num_ident: 0,
        edge: crate::report::pairwise::PairwiseEdge::Normal,
    }
}

// A translated query's row shows the masks of its own frame (record nucleotides, three a
// residue), as the searches' rows do; a mask of another frame never shows. Under `-html` every
// row's masks are kept, in the rows' order.
#[test]
fn translated_rows_show_the_masks_of_their_frame() {
    // Nucleotides 3..=8 (0-based) of frame 1 are residues 1 and 2 of the row of 1..=30.
    let masks = [(3, 8, 1), (0, 29, 2)];
    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (1, 30), 1),
        translated_query_hit("ACDEFGHIK", (2, 28), 2),
    ];
    let mut html = Vec::new();
    blastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        Some(&mut html),
    );
    assert_eq!(hits[0].query_seq.as_deref(), Some("AcdEFGHIKL"));
    assert_eq!(hits[1].query_seq.as_deref(), Some("acdefghik"));
    assert_eq!(html.len(), 2);

    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (1, 30), 1),
        translated_query_hit("ACDEFGHIKL", (1, 30), 3),
    ];
    tblastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        None,
    );
    assert_eq!(hits[0].query_seq.as_deref(), Some("AcdEFGHIKL"));
    assert_eq!(hits[1].query_seq.as_deref(), Some("ACDEFGHIKL"));
}

#[test]
fn s_idx_limit_respects_zero_plain_and_joined_database_copies() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let empty: Vec<Option<Arc<ParsedSubject>>> = vec![None, None, None];
    assert_eq!(s_idx_limit(3, false, &empty, 0), 0);
    assert_eq!(s_idx_limit(3, false, &empty, 1), 1);
    assert_eq!(s_idx_limit(3, false, &empty, 2), 2);
    assert_eq!(s_idx_limit(3, false, &empty, 5), 3);

    let make = |acc: &[u8]| {
        let id = ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(acc.to_vec()),
            release: None,
            version: Some(1),
        });
        let defline = BlastDefline {
            ids: vec![id],
            ..BlastDefline::default()
        };
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![defline],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let copy = make(b"AB000011");
    let other = make(b"AB000012");
    // s_idx 0 and 1 share one parsed GenBank accession and join as copies in a database report.
    let parsed = vec![Some(Arc::clone(&copy)), Some(copy), Some(other)];
    assert_eq!(s_idx_limit(3, true, &parsed, 1), 2);
    assert_eq!(s_idx_limit(3, true, &parsed, 2), 3);
    assert_eq!(s_idx_limit(3, false, &parsed, 1), 1);
}

fn kcd8_gi_subject() -> Arc<ParsedSubject> {
    use crate::seqid::{model::ObjectId, BlastDefline, DeflineSet};
    let set = DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"db own title".to_vec()),
            ids: vec![
                ParsedSeqId::Gi(91008),
                ParsedSeqId::Local(ObjectId::Str(b"kcd8".to_vec())),
            ],
            ..BlastDefline::default()
        }],
        utf8: false,
    };
    Arc::new(ParsedSubject::of_seq_align_id(set, None).unwrap())
}

fn query_seq(id: &str, title: &str, protein: bool) -> String {
    let inst = if protein {
        "repr raw, mol aa, length 4, seq-data iupacaa \"ACDE\""
    } else {
        "repr raw, mol na, length 4, seq-data iupacna \"ACGT\""
    };
    format!(
        "seq {{ id {{ local str \"{id}\" }}, descr {{ title \"{title}\" }}, inst {{ {inst} }} }}"
    )
}

fn parse_query_bioseqs(seqs: &[String]) -> (crate::report::serial::asn_types::Value, usize) {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    (value.unwrap(), seqs.len())
}

fn query_entries_of<'a>(
    value: &'a crate::report::serial::asn_types::Value,
    count: usize,
) -> Vec<QueryEntry<'a>> {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_types::table::{member, named};
    use crate::report::serial::asn_types::view::V;
    let set = V::new(named::BIOSEQ_SET, value);
    (0..count)
        .map(|n| {
            let bioseq = Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            );
            QueryEntry::new(bioseq, true)
        })
        .collect()
}

// In a blastn archive, a database sequence whose display id names a nucleotide query with a
// punctuation-only title `, ,` is not refused and stops at the end of the title (`, `,
// PD-LOSAT-NCBI-DEFECTS exception 2); the same punctuation title on a protein query is refused.
#[test]
fn blastn_described_punctuation_query_title_stops_at_end_without_refusal() {
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    let (nucl_value, nucl_count) = parse_query_bioseqs(&[query_seq("kcd8", ", ,", false)]);
    let nucl_queries = query_entries_of(&nucl_value, nucl_count);
    let nucl_scope = ScopeBioseqs::new(&nucl_queries, &[]);
    let mut nucl_subject = kcd8_gi_subject();
    described_by_query(&mut nucl_subject, &nucl_scope).unwrap();
    assert!(nucl_subject.described_by_other());
    assert!(!nucl_subject.description_protein(false));
    check_pairwise_parsed(&nucl_subject, HitLoad::Loaded, false, false, oid, PROGRAM).unwrap();
    let (_, title, caught) = nucl_subject.description_line(false);
    assert!(!caught);
    assert_eq!(title.text, b", ");

    let (prot_value, prot_count) = parse_query_bioseqs(&[query_seq("kcd8", ", ,", true)]);
    let prot_queries = query_entries_of(&prot_value, prot_count);
    let prot_scope = ScopeBioseqs::new(&prot_queries, &[]);
    let mut prot_subject = kcd8_gi_subject();
    described_by_query(&mut prot_subject, &prot_scope).unwrap();
    let err = check_pairwise_parsed(&prot_subject, HitLoad::Loaded, true, false, oid, PROGRAM)
        .unwrap_err();
    let message = format!("{err:#}");
    assert!(
        message.contains("definition line generator reads past the end of"),
        "{message}"
    );
}

// Where two query Bioseqs of the request share the handle of a database sequence's display id
// (for example `lcl|kcd8` and `lcl|KCD8`), `described_by_query` refuses the ambiguity explicitly.
#[test]
fn described_by_query_refuses_display_id_naming_several_query_bioseqs() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("kcd8", "first", true),
        query_seq("KCD8", "second", true),
    ]);
    let queries = query_entries_of(&value, count);
    let scope = ScopeBioseqs::new(&queries, &[]);
    let mut subject = kcd8_gi_subject();
    let err = described_by_query(&mut subject, &scope).unwrap_err();
    let message = format!("{err:#}");
    assert!(
        message.contains("a display id that names several query Bioseqs of the request"),
        "{message}"
    );
}

// No NCBI counterpart (Owner 2026-11-30 Q-LS-OUT=A, PD-LOSAT-NCBI-DEFECTS exception 40): NCBI
// BLAST+ 2.17.0 writes a subject position of 2^31 or more of an archive as a negative `int`.
/// The HSP of a translated archive's Std-seg (`pairwise_hit`: the pairwise report's, with the
/// rows' letters, and the query-anchored reports', without) whose subject row starts at 2^31 or
/// ends at 2^32 - 2: its subject's ends are their true 1-based positions (from the high end on the
/// minus strand), its frame is that of its first nucleotide in the subject's true length, and the
/// subject's codons past 2^31 are read; the query's row keeps its positions. A TBLASTN Std-seg (a protein query) and a
/// TBLASTX one (a nucleotide query of frame +1).
#[test]
fn translated_archive_hits_keep_subject_positions_past_int4() {
    use crate::core::subject_pos::SubjectPos;
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read_document;
    use crate::report::serial::asn_types::table::named;
    use crate::report::serial::asn_types::view::V;
    use crate::report::serial::seqalign_read::read_set;
    use crate::report::tabular_seqalign::{RowSequence, RowSource};
    // ATG CGT AAA GTT CTG: MRKVL; its reverse complement, held on the plus strand.
    const CODONS: &[u8] = b"ATGCGTAAAGTTCTG";
    const MINUS: &[u8] = b"CAGAACTTTACGCAT";
    let codes = GeneticCodes::new(1, 1);
    for translated in [Translated::Tblastn, Translated::Tblastx] {
        let tblastx = translated == Translated::Tblastx;
        let (query_letters, query_to, query_strand): (&[u8], u64, &str) = if tblastx {
            (CODONS, 14, "plus")
        } else {
            (b"MRKVL", 4, "unknown")
        };
        for s0 in [1u64 << 31, (1u64 << 32) - 16] {
            for minus in [false, true] {
                let text = format!(
                    "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int \
                     61 }}, {{ id str \"e_value\", value real {{ 15, 10, -20 }} }}, {{ id str \
                     \"bit_score\", value real {{ 1105, 10, -1 }} }}, {{ id str \"num_ident\", \
                     value int 5 }} }}, segs std {{ {{ dim 2, ids {{ local str \"q1\", local str \
                     \"s1\" }}, loc {{ int {{ from 0, to {query_to}, strand {query_strand}, id \
                     local str \"q1\" }}, int {{ from {s0}, to {}, strand {}, id local str \"s1\" \
                     }} }} }} }} }}",
                    s0 + 14,
                    if minus { "minus" } else { "plus" }
                );
                let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
                assert!(posts.is_empty(), "{posts:?}");
                let value = value.expect("a Seq-align");
                let read = read_set(&[V::new(named::SEQ_ALIGN, &value)], false);
                let ds = read[0].dense_seg(tblastx).expect("a Dense-seg");
                assert_eq!(ds.widths, translated.widths(), "{translated:?}");
                assert_eq!(ds.starts, [0, s0 as SubjectPos], "{translated:?}");
                let subject_length = usize::try_from(s0 + 15).expect("a 64-bit usize");
                let context = HitContext {
                    nucleotide: false,
                    rows_nucleotide: false,
                    matrix: ScoringMatrix::Blosum62,
                    query_length: query_letters.len(),
                    subject_length,
                    title: b"",
                    translated: Some(translated),
                };
                let letters = RowLetters {
                    query: RowSequence {
                        letters: RowSource::Held(query_letters, 0),
                        size: query_letters.len() as u64,
                        protein: !tblastx,
                    },
                    subject: RowSequence {
                        letters: RowSource::Held(if minus { MINUS } else { CODONS }, s0),
                        size: s0 + 15,
                        protein: false,
                    },
                    codes: codes.display_for_widths(ds.widths),
                };
                let (first, last) = (s0 as usize + 1, s0 as usize + 15);
                let subject_ends = if minus { (last, first) } else { (first, last) };
                let case = format!("{translated:?} {s0} minus {minus}");
                for letters in [Some(&letters), None] {
                    let mut scratch = HspScratch::new();
                    let hit = pairwise_hit(&read[0], &ds, 0, 0, &context, letters, &mut scratch)
                        .unwrap_or_else(|stop| panic!("{case}: {stop:?}"));
                    assert_eq!((hit.hit.s_start, hit.hit.s_end), subject_ends, "{case}");
                    assert_eq!(
                        (hit.hit.q_start, hit.hit.q_end),
                        (1, query_letters.len()),
                        "{case}"
                    );
                    assert_eq!(hit.query_frame, tblastx.then_some(1), "{case}");
                    // The frame of the first nucleotide's position (`GetFrame`): on the minus
                    // strand from the subject's true length, of which the row ends at the last
                    // letter (NCBI's `int` length would give 0 or -2 here).
                    let subject_frame = if minus { -1 } else { (s0 % 3 + 1) as i8 };
                    assert_eq!(hit.subject_frame, Some(subject_frame), "{case}");
                    let rows = letters.map(|_| "MRKVL".to_string());
                    assert_eq!((&hit.query_seq, &hit.subject_seq), (&rows, &rows), "{case}");
                }
            }
        }
    }
}
