//! The producer of the tabular rows of Seq-aligns (`tabular_seqalign`): a row's coordinates,
//! counts and letters, and the coverages of a subject's group.

use super::*;
use crate::blastinput::app::FormatChoice;
use crate::report::archive::read::ArchiveReader;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::read::Built;
use crate::report::serial::asn_types::stream::guess_encoding;
use crate::report::serial::asn_types::table::named;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::{read_document, Value};
use crate::report::serial::seqalign_read::read_set;

fn value(text: &str) -> Value {
    let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap_or_else(|error| panic!("{text}: {error:?}"))
}

fn spec(fields: &str) -> TabularSpec {
    TabularSpec::of_formatter(&FormatChoice {
        number: 6,
        spec: fields.as_bytes().to_vec(),
        delimiter: Vec::new(),
    })
    .expect("a tabular format")
}

/// The row of `align`, as the driver makes it: its scores, its plan, then its letters.
fn hsp<'r>(
    align: &ReadAlign<'_>,
    ctx: &RowContext<'_>,
    sequences: &dyn Sequences,
    buffers: &'r mut RowBuffers,
) -> Result<TabularHsp<'r>, ReadStop> {
    let scores = row_scores(align, ctx.spec)?;
    let plan = row_plan(align, scores, ctx)?;
    row_hsp(&plan, ctx, sequences, buffers)
}

/// The genetic codes of a BLASTN formatter (`m_QueryGenCode` 1, `m_DbGenCode` 0).
static BLASTN_CODES: std::sync::LazyLock<GeneticCodes> =
    std::sync::LazyLock::new(|| GeneticCodes::new(1, 0));

/// What a BLASTN row of a query of 10 letters and a subject of 20 reads besides its Seq-align.
fn blastn_context(spec: &TabularSpec) -> RowContext<'_> {
    RowContext {
        spec,
        no_fetch: true,
        query_length: 10,
        subject_length: 20,
        nucleotide: [true, true],
        codes: &BLASTN_CODES,
        query_found: true,
        subject_found: true,
        subject_is_query: false,
    }
}

/// A gapped Seq-align of `q1` (letters 0..=9) on the minus strand of `s1` (10..=19).
const MINUS: &str = "Seq-align ::= { type partial, dim 2, score { { id str \"score\", value int 8 }, \
    { id str \"e_value\", value real { 2, 10, -3 } }, { id str \"bit_score\", value real { 165, 10, -1 } }, \
    { id str \"num_ident\", value int 7 } }, segs denseg { dim 2, numseg 3, ids { local str \"q1\", \
    local str \"s1\" }, starts { 0, 15, 5, -1, 7, 10 }, lens { 5, 2, 3 }, strands { plus, minus, plus, minus, \
    plus, minus } } }";

#[test]
fn a_row_of_the_minus_strand_counts_its_columns() {
    let align = value(MINUS);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec("qstart qend sstart send length gaps gapopen evalue bitscore score qseq sseq");
    let ctx = blastn_context(&spec);
    // The subject's letters of the row's range only (10..=19), as the driver reads them.
    let scores = row_scores(&read[0], &spec).unwrap();
    let plan = row_plan(&read[0], scores, &ctx).unwrap();
    assert_eq!(plan.subject_range(&ctx), Some((10, 19)));
    let letters = RowLetters {
        query: RowSequence {
            letters: RowSource::Held(b"ACGTACGTAC", 0),
            size: 10,
            protein: false,
            gap_letters: false,
        },
        subject: RowSequence {
            letters: RowSource::Held(b"AAAAAAAAAA", 10),
            size: 20,
            protein: false,
            gap_letters: false,
        },
        codes: [None; 2],
    };
    let mut buffers = RowBuffers::default();
    let row = hsp(&read[0], &ctx, &letters, &mut buffers).unwrap();
    assert_eq!((row.q_start, row.q_end), (1, 10));
    // The subject's coordinates of a minus strand run down.
    assert_eq!((row.s_start, row.s_end), (20, 11));
    assert_eq!((row.length, row.gaps, row.gap_opens), (10, 2, 1));
    assert_eq!(row.score, 8);
    let (query, subject) = row.rows.expect("the rows' letters");
    assert_eq!((query.len(), subject.len()), (10, 10));
    assert_eq!(subject.iter().filter(|&&b| b == b'-').count(), 2);
}

#[test]
fn a_row_without_counted_fields_reads_no_letters() {
    let align = value(MINUS);
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec("qseqid sseqid evalue");
    assert!(!reads_letters(&spec, true));
    let ctx = blastn_context(&spec);
    let empty = RowLetters {
        query: RowSequence::NONE,
        subject: RowSequence::NONE,
        codes: [None; 2],
    };
    let mut buffers = RowBuffers::default();
    let row = hsp(&read[0], &ctx, &empty, &mut buffers).unwrap();
    assert!(row.rows.is_none());
    assert_eq!(row.evalue, 0.002);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// `nident` alone at a Seq-align's count of 0 counts the subject's letters, but not where the
// scope finds a query for the subject's id: that row keeps the archive's 0 and the frames 0. With
// a field that opens NCBI's block it reads the letters as NCBI does.
#[test]
fn nident_alone_counts_no_letters_of_a_query_found_as_the_subject() {
    let align = value(
        "Seq-align ::= { type partial, dim 2, score { { id str \"score\", value int 20 }, \
         { id str \"e_value\", value real { 1, 10, -5 } }, { id str \"bit_score\", value real \
         { 120, 10, -1 } }, { id str \"num_ident\", value int 0 } }, segs denseg { dim 2, \
         numseg 1, ids { local str \"q1\", local str \"s1\" }, starts { 0, 0 }, lens { 4 } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let codes = GeneticCodes::new(1, 0);
    let protein = || RowSequence {
        letters: RowSource::Held(b"MAFK", 0),
        size: 4,
        protein: true,
        gap_letters: false,
    };
    for (fields, subject_is_query, reads) in [
        ("nident frames", false, true),
        ("nident frames", true, false),
        ("nident frames pident", true, true),
    ] {
        let spec = spec(fields);
        let mut ctx = translated_context(&spec, 4, [false, false], &codes);
        ctx.query_length = 4;
        ctx.subject_is_query = subject_is_query;
        let scores = row_scores(&read[0], &spec).unwrap();
        let plan = row_plan(&read[0], scores, &ctx).unwrap();
        let by_identities = plan.looks_up_subject(&spec, SubjectFetch::WithIdentities);
        assert_eq!(by_identities, reads, "{fields}");
        let letters = RowLetters {
            query: protein(),
            subject: protein(),
            codes: [None; 2],
        };
        let mut buffers = RowBuffers::default();
        let row = row_hsp(&plan, &ctx, &letters, &mut buffers).unwrap();
        assert_eq!(row.rows.is_some(), reads, "{fields}");
        assert_eq!((row.num_ident, row.engine_ident), (0, 0));
        let frame = i32::from(reads);
        assert_eq!((row.q_frame, row.s_frame), (frame, frame), "{fields}");
    }
}

#[test]
fn qcovs_is_set_on_the_first_row_of_each_subject() {
    let first = value(MINUS);
    let second = value(&MINUS.replace(
        "starts { 0, 15, 5, -1, 7, 10 }",
        "starts { 2, 15, 7, -1, 9, 10 }",
    ));
    let set = [
        V::new(named::SEQ_ALIGN, &first),
        V::new(named::SEQ_ALIGN, &second),
    ];
    let read = read_set(&set, false);
    let scores = subject_scores(
        &read,
        Some(20),
        &spec("qcovs"),
        (b"qcovs", false),
        |a, b| a == b,
    )
    .unwrap();
    assert_eq!(scores.len(), 2);
    // The union of the query's ranges, 0..=11 of 20 letters: 60 %.
    assert_eq!(scores[0].0, 60);
    assert_eq!(scores[1].0, 60);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4838-4896
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1150-1155
// `GetUniqSeqCoverage` reads the first Seq-align's ranges in every form; a later one whose
// subject range overlaps in part maps through `GetDenseg()` (NCBI's `CInvalidChoiceSelection` on
// another form), or where the first is of Dense-diags through `CreateDensegFromDendiag` (whose
// exception on another form is refused).
#[test]
fn qcovus_maps_a_later_seq_align_by_the_first_seq_align_s_form() {
    let dense = |q: u32, s: u32| {
        format!(
            "{{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ local str \"q1\", \
             local str \"s1\" }}, starts {{ {q}, {s} }}, lens {{ 10 }} }} }}"
        )
    };
    let diag = |q: u32, s: u32| {
        format!(
            "{{ type diags, dim 2, segs dendiag {{ {{ dim 2, ids {{ local str \"q1\", local \
             str \"s1\" }}, starts {{ {q}, {s} }}, len 10 }} }} }}"
        )
    };
    let disc = |inner: String| format!("{{ type partial, dim 2, segs disc {{ {inner} }} }}");
    let coverage = |first: String, later: String| {
        let first = value(&format!("Seq-align ::= {first}"));
        let later = value(&format!("Seq-align ::= {later}"));
        let set = [
            V::new(named::SEQ_ALIGN, &first),
            V::new(named::SEQ_ALIGN, &later),
        ];
        uniq_seq_coverage(&read_set(&set, false))
    };
    // Query 0-9 over subject 10-19, then query 20-29 over subject 15-24: subject 20-24 is new,
    // query 25-29: 15 letters.
    assert_eq!(coverage(dense(0, 10), dense(20, 15)).unwrap(), 15);
    assert_eq!(coverage(disc(dense(0, 10)), dense(20, 15)).unwrap(), 15);
    assert_eq!(coverage(diag(0, 10), diag(20, 15)).unwrap(), 15);
    let thrown = |first: String, later: String| match coverage(first, later) {
        Err(ReadStop::Stop(Stop::InvalidSelection {
            type_name: "Seq-align.segs",
            required: "denseg",
            current,
            ..
        })) => current,
        other => panic!("{other:?}"),
    };
    assert_eq!(thrown(dense(0, 10), disc(dense(20, 15))), "disc");
    assert_eq!(thrown(disc(dense(0, 10)), disc(dense(20, 15))), "disc");
    assert_eq!(thrown(dense(0, 10), diag(20, 15)), "dendiag");
    assert!(matches!(
        coverage(diag(0, 10), dense(20, 15)),
        Err(ReadStop::Unsupported(_))
    ));
    // A later Seq-align of a form NCBI does not map, whose subject letters are all new, adds its
    // query range as it is.
    assert_eq!(coverage(dense(0, 10), disc(dense(20, 30))).unwrap(), 20);
}

/// A Std-seg Seq-align of one segment whose query row is `query` and subject row `subject`.
fn std_seg(query: &str, subject: &str) -> Value {
    value(&format!(
        "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int 20 }}, \
         {{ id str \"e_value\", value real {{ 1, 10, -5 }} }}, {{ id str \"bit_score\", value \
         real {{ 120, 10, -1 }} }}, {{ id str \"num_ident\", value int 3 }} }}, segs std {{ {{ \
         dim 2, loc {{ {query}, {subject} }} }} }} }}"
    ))
}

/// What a row of a translated search reads besides its Seq-align: a query of 12 letters and a
/// subject of `subject_length`, of the molecules `nucleotide`, with `codes`.
fn translated_context<'s>(
    spec: &'s TabularSpec,
    subject_length: i64,
    nucleotide: [bool; 2],
    codes: &'s GeneticCodes,
) -> RowContext<'s> {
    RowContext {
        spec,
        no_fetch: false,
        query_length: 12,
        subject_length,
        nucleotide,
        codes,
        query_found: true,
        subject_found: true,
        subject_is_query: false,
    }
}

const FIELDS: &str = "qstart qend sstart send qframe sframe frames length nident qseq sseq";

#[test]
fn a_blastx_std_seg_reads_its_query_translated_in_its_frame() {
    let align = std_seg(
        "int { from 0, to 8, strand plus, id local str \"q1\" }",
        "int { from 0, to 2, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec(FIELDS);
    let codes = GeneticCodes::new(1, 0);
    let ctx = translated_context(&spec, 4, [true, false], &codes);
    let letters = RowLetters {
        query: RowSequence {
            letters: RowSource::Held(b"ATGGCCTTTAAA", 0),
            size: 12,
            protein: false,
            gap_letters: false,
        },
        subject: RowSequence {
            letters: RowSource::Held(b"MAFK", 0),
            size: 4,
            protein: false,
            gap_letters: false,
        },
        codes: codes.display_for_widths([3, 1]),
    };
    let mut buffers = RowBuffers::default();
    let row = hsp(&read[0], &ctx, &letters, &mut buffers).unwrap();
    assert_eq!(
        (row.q_start, row.q_end, row.s_start, row.s_end),
        (1, 9, 1, 3)
    );
    // The query's frame of its start; a protein row's frame 0.
    assert_eq!((row.q_frame, row.s_frame), (1, 0));
    assert_eq!(row.length, 3);
    let (query, subject) = row.rows.expect("the rows' letters");
    assert_eq!((query, subject), (&b"MAF"[..], &b"MAF"[..]));
}

#[test]
fn a_minus_strand_query_row_runs_down_in_a_negative_frame() {
    let align = std_seg(
        "int { from 3, to 11, strand minus, id local str \"q1\" }",
        "int { from 0, to 2, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec(FIELDS);
    let codes = GeneticCodes::new(1, 0);
    let ctx = translated_context(&spec, 4, [true, false], &codes);
    // Letters 3..=11 are AAAGGCCAT, whose reverse complement is ATGGCCTTT (MAF).
    let letters = RowLetters {
        query: RowSequence {
            letters: RowSource::Held(b"CCCAAAGGCCAT", 0),
            size: 12,
            protein: false,
            gap_letters: false,
        },
        subject: RowSequence {
            letters: RowSource::Held(b"MAFK", 0),
            size: 4,
            protein: false,
            gap_letters: false,
        },
        codes: codes.display_for_widths([3, 1]),
    };
    let mut buffers = RowBuffers::default();
    let row = hsp(&read[0], &ctx, &letters, &mut buffers).unwrap();
    assert_eq!((row.q_start, row.q_end), (12, 4));
    // `GetFrame` of start 11 on the minus strand of 12 letters: -((12 - 11 - 1) % 3 + 1).
    assert_eq!(row.q_frame, -1);
    assert_eq!(row.rows.expect("the rows' letters").0, b"MAF");
}

#[test]
fn a_query_row_without_letters_ends_the_row_at_the_query_block() {
    let align = std_seg(
        "empty local str \"q1\"",
        "int { from 0, to 2, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec("qseqid sseqid evalue qstart length qcovhsp");
    let codes = GeneticCodes::new(1, 0);
    let ctx = translated_context(&spec, 4, [true, false], &codes);
    let scores = row_scores(&read[0], &spec).unwrap();
    let plan = row_plan(&read[0], scores, &ctx).unwrap();
    // `GetSeqRange(0)` throws "Row is empty", which the query block catches.
    assert!(plan.leaves);
    let mut buffers = RowBuffers::default();
    let empty = RowLetters {
        query: RowSequence::NONE,
        subject: RowSequence::NONE,
        codes: [None; 2],
    };
    let row = row_hsp(&plan, &ctx, &empty, &mut buffers).unwrap();
    assert_eq!((row.q_start, row.length, row.qcovhsp), (0, 0, -1));
    assert_eq!(row.score, 20);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:961-1062
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-754
// A TBLASTX Seq-align of a gap's Std-seg (one row without letters) converts as NCBI's does; the
// fields that read that row end the report at NCBI's `CAlnMap` exception (probe btx1 of
// ad-RG-KB-80 on NCBI BLAST+ 2.17.0: rows btx_* of tests/blast_formatter/cases.d/
// bf-strandless-tx-rows.tsv), the others print the row.
#[test]
fn a_row_without_letters_throws_where_the_counts_block_reads_it() {
    let no_subject = std_seg(
        "int { from 59, to 61, id local str \"q1\" }",
        "empty local str \"s1\"",
    );
    let no_query = std_seg(
        "empty local str \"q1\"",
        "int { from 159, to 161, id local str \"s1\" }",
    );
    let codes = GeneticCodes::new(1, 1);
    let read_of = |align: &Value, fields: &str| {
        let read = read_set(&[V::new(named::SEQ_ALIGN, align)], false);
        let spec = spec(fields);
        let ctx = translated_context(&spec, 300, [true, true], &codes);
        let plan = row_plan(&read[0], row_scores(&read[0], &spec).unwrap(), &ctx).unwrap();
        plan.gaps_only_read(&ctx)
    };
    let read = |at, row, left| Some(GapsOnlyRead { at, row, left });
    use CountsRead::*;
    for (align, fields, expected) in [
        // Row 1's chunks in row 0's range never throw; its letters after row 0's; `sstart`
        // reads row 1's start (`GetSeqStart`). `sframe` alone opens no counts' block.
        (&no_subject, "qseqid sseqid length gaps gapopen", None),
        (&no_subject, "qseqid qstart qend qframe", None),
        (&no_subject, "qseqid sframe", None),
        (&no_subject, "qseqid qseq", read(SubjectLetters, 1, true)),
        (&no_subject, "qseqid sstart send", read(Ends, 1, true)),
        (
            &no_subject,
            "qstart qend sstart sstrand",
            read(Ends, 1, true),
        ),
        (
            &no_subject,
            "length sseq qstart",
            read(SubjectLetters, 1, true),
        ),
        // Row 0's range: its stop first; its letters, its start, before any other read.
        (&no_query, "sseqid length", read(BeforeLetters, 0, false)),
        (
            &no_query,
            "sseqid gaps gapopen",
            read(BeforeLetters, 0, false),
        ),
        (&no_query, "sseqid sseq", read(BeforeLetters, 0, true)),
        (&no_query, "sseqid qstart", read(Ends, 0, true)),
        (&no_query, "sseqid qframe", read(Ends, 0, true)),
        (&no_query, "sseqid sstart send sstrand", None),
        (&no_query, "sseqid evalue", None),
    ] {
        assert_eq!(read_of(align, fields), expected, "{fields}");
    }
    let message = |read: Option<GapsOnlyRead>| read.unwrap().exception().get_msg().to_vec();
    assert_eq!(
        message(read_of(&no_query, "sseqid length")),
        b"CAlnVec::x_GetSeqRightSeg(): Invalid Dense-seg: Row 0 contains gaps only."
    );
    assert_eq!(
        message(read_of(&no_subject, "qseqid qseq")),
        b"CAlnVec::x_GetSeqLeftSeg(): Invalid Dense-seg: Row 1 contains gaps only."
    );
    // The rows that read no row without letters: NCBI's values (btx_txq_len, btx_txq_q,
    // btx_txs_s).
    let none = RowLetters {
        query: RowSequence::NONE,
        subject: RowSequence::NONE,
        codes: [None; 2],
    };
    let mut buffers = RowBuffers::default();
    let row_of = |align: &Value, fields: &str, buffers: &mut RowBuffers| {
        let read = read_set(&[V::new(named::SEQ_ALIGN, align)], false);
        let spec = spec(fields);
        let ctx = translated_context(&spec, 300, [true, true], &codes);
        let row = hsp(&read[0], &ctx, &none, buffers).unwrap();
        (
            row.length,
            row.gaps,
            row.gap_opens,
            row.q_start,
            row.q_end,
            row.q_frame,
            row.s_start,
            row.s_end,
        )
    };
    let lengths = row_of(&no_subject, "length gaps gapopen", &mut buffers);
    assert_eq!((lengths.0, lengths.1, lengths.2), (1, 1, 1));
    let query = row_of(&no_subject, "qstart qend qframe", &mut buffers);
    assert_eq!((query.3, query.4, query.5), (60, 62, 0));
    let subject = row_of(&no_query, "sstart send sstrand", &mut buffers);
    assert_eq!((subject.6, subject.7), (160, 162));
}

#[test]
fn a_tblastx_std_seg_is_a_dense_seg_of_codons_on_both_rows() {
    let align = std_seg(
        "int { from 0, to 8, strand plus, id local str \"q1\" }",
        "int { from 3, to 11, strand minus, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let ds = read[0].dense_seg(true).unwrap();
    assert_eq!((ds.lens(), ds.widths), (&[3][..], [3, 3]));
    assert_eq!(ds.strands, [Strand::Plus, Strand::Minus]);
    // A segment of letters that are no whole codons.
    let uneven = std_seg(
        "int { from 0, to 9, strand plus, id local str \"q1\" }",
        "int { from 0, to 9, strand plus, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &uneven)], false);
    match read[0].dense_seg(true) {
        Err(ReadStop::Stop(Stop::Exception(exception))) => {
            assert_eq!(exception.site().line, 985);
            assert!(exception
                .get_msg()
                .ends_with(b"Length of segment 0 is not divisible by 3."));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_translated_row_whose_genetic_code_ncbi_lacks_throws_before_its_letters() {
    // A TBLASTN row (query protein, subject translated) formatted with the db code 0.
    let align = std_seg(
        "int { from 0, to 2, id local str \"q1\" }",
        "int { from 0, to 8, strand plus, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec("qseq sseq");
    let codes = GeneticCodes::new(1, 0);
    let ctx = translated_context(&spec, 9, [false, true], &codes);
    let scores = row_scores(&read[0], &spec).unwrap();
    let plan = row_plan(&read[0], scores, &ctx).unwrap();
    assert!(plan.translation_stop(&ctx, 0).unwrap().is_none());
    let exception = plan
        .translation_stop(&ctx, 1)
        .unwrap()
        .expect("GetTransTable's exception");
    assert_eq!(exception.get_msg(), b"Unable to find genetic code number 0");
    // With code 1 the row reads.
    let codes = GeneticCodes::new(1, 1);
    let ctx = translated_context(&spec, 9, [false, true], &codes);
    assert!(plan.translation_stop(&ctx, 1).unwrap().is_none());
}

#[test]
fn a_translated_row_past_its_sequence_leaves_a_segment_without_whole_codons() {
    // A BLASTX query row of 9 letters on a query of 7 (its Bioseq shorter than the row).
    let align = std_seg(
        "int { from 0, to 8, strand plus, id local str \"q1\" }",
        "int { from 0, to 2, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec("qseq");
    let codes = GeneticCodes::new(1, 0);
    let mut ctx = translated_context(&spec, 3, [true, false], &codes);
    ctx.query_length = 7;
    let scores = row_scores(&read[0], &spec).unwrap();
    let plan = row_plan(&read[0], scores, &ctx).unwrap();
    let exception = plan
        .translation_stop(&ctx, 0)
        .unwrap()
        .expect("TranslateNAToAA's exception");
    assert_eq!(exception.site().line, 898);
}

#[test]
fn a_minus_translated_row_past_its_sequence_reads_no_letters_without_throwing() {
    // A BLASTX minus-strand query row whose `to` (8) is at or past the Bioseq's length (7 or 8):
    // `CAlnVec::GetSeqString` wraps `size - to - 1` past `size` and gets empty NA (divisible by
    // 3), so `TranslateNAToAA` does not throw and `GetWholeAlnSeqString` pads with `-`.
    let align = std_seg(
        "int { from 0, to 8, strand minus, id local str \"q1\" }",
        "int { from 0, to 2, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let spec = spec("qstart qend qframe frames qseq sseq");
    let codes = GeneticCodes::new(1, 0);
    for (query_len, expected_frame) in [(7_i64, 1_i32), (8_i64, 0_i32)] {
        let mut ctx = translated_context(&spec, 3, [true, false], &codes);
        ctx.query_length = query_len;
        let scores = row_scores(&read[0], &spec).unwrap();
        let plan = row_plan(&read[0], scores, &ctx).unwrap();
        assert!(plan.translation_stop(&ctx, 0).unwrap().is_none());
        let letters = RowLetters {
            query: RowSequence {
                letters: RowSource::Held(&b"ATGGCCTTT"[..query_len as usize], 0),
                size: query_len as u64,
                protein: false,
                gap_letters: false,
            },
            subject: RowSequence {
                letters: RowSource::Held(b"MAF", 0),
                size: 3,
                protein: false,
                gap_letters: false,
            },
            codes: codes.display_for_widths([3, 1]),
        };
        let mut buffers = RowBuffers::default();
        let row = row_hsp(&plan, &ctx, &letters, &mut buffers).unwrap();
        assert_eq!(row.q_frame, expected_frame);
        assert_eq!(row.rows.expect("the rows' letters").0, b"---");
    }

    // The subject row of a TBLASTN minus-strand alignment past its subject's length takes the
    // same path without throwing.
    let tblastn = std_seg(
        "int { from 0, to 2, id local str \"q1\" }",
        "int { from 0, to 8, strand minus, id local str \"s1\" }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &tblastn)], false);
    let codes = GeneticCodes::new(1, 1);
    let ctx = translated_context(&spec, 7, [false, true], &codes);
    let scores = row_scores(&read[0], &spec).unwrap();
    let plan = row_plan(&read[0], scores, &ctx).unwrap();
    assert!(plan.translation_stop(&ctx, 1).unwrap().is_none());
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313 (quoted at
// `seq_string_range`): a database subject of 2^31 letters or more (line RG-D2 item ls, Owner
// Q-LS-OUT=A, 2026-11-30) has its row's range (`row_extent`), its vector's range and the letters
// held from a position past 2^32 at their values, as below 2^31.
#[test]
fn a_subject_row_past_int4_reads_its_letters_at_their_positions() {
    use crate::report::row_letters::seq_string_range;
    for base in [
        (1u64 << 31) - 1,
        1 << 31,
        (1 << 32) - 1,
        1 << 32,
        (1 << 33) + 5,
    ] {
        let size = base + 20;
        assert_eq!(
            seq_string_range(size, false, base + 2, base + 5),
            Some((base + 2, base + 6))
        );
        assert_eq!(
            seq_string_range(size, false, base + 15, base + 40),
            Some((base + 15, size))
        );
        assert_eq!(seq_string_range(size, true, base + 2, size), None);
        // A row of 4 letters from `base + 12` and a gap, its subject's letters held from
        // `base + 10`.
        let start = crate::core::subject_pos::SubjectPos::try_from(base).unwrap();
        let ds = PairDenseg::new(
            &[0, start + 12, 4, -1],
            [4, 2],
            [Strand::Plus, Strand::Plus],
            [1, 1],
        );
        assert_eq!(row_extent(&ds, 1), Some((base + 12, base + 15)));
        let letters = RowLetters {
            query: RowSequence::NONE,
            subject: RowSequence {
                letters: RowSource::Held(b"ACGTACGTAC", base + 10),
                size,
                protein: false,
                gap_letters: false,
            },
            codes: [None; 2],
        };
        let mut out = Vec::new();
        letters.letters(SeqKey::Subject(0), base + 12, base + 15, &mut out);
        assert_eq!(out, b"GTAC");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
// (quoted at `frame`): the query's length is NCBI's `int` of its `TSeqPos` (Owner Q-LS-OUT=A,
// 2026-11-30: the query row keeps NCBI's values; `AlignRow`), a subject's its value, as the
// searches' frames of a subject of 2^31 letters or more are (`seq_range::record_frame`).
#[test]
fn a_subjects_minus_frame_counts_from_its_true_length() {
    // A row whose first nucleotide (the high end on the minus strand) is the last letter of a
    // sequence of 2^31 + 15, 2^32 - 1 and 2^32 + 15 letters: frame -1 by the true length.
    for length in [(1i64 << 31) + 15, (1i64 << 32) - 1, (1i64 << 32) + 15] {
        let start = length - 1;
        assert_eq!(
            frame(start, Strand::Minus, length, AlignRow::Subject),
            -1,
            "{length}"
        );
        assert_eq!(
            frame(start, Strand::Plus, length, AlignRow::Subject),
            (start % 3 + 1) as i32
        );
        assert_eq!(frame(start, Strand::Unknown, length, AlignRow::Subject), 0);
    }
    // NCBI's `int` length for the query: 2^31 + 15 is -2^31 + 15, which gives frame 0 here.
    let length = (1i64 << 31) + 15;
    assert_eq!(frame(length - 1, Strand::Minus, length, AlignRow::Query), 0);
    // Below 2^31 both rows give NCBI's frame: -((20 - 10 - 1) % 3 + 1).
    for row in [AlignRow::Query, AlignRow::Subject] {
        assert_eq!(frame(10, Strand::Minus, 20, row), -1);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1031-1062 (quoted at
// `row_hsp`): the query row's first and last positions are NCBI's `int` of its `TSeqPos` plus 1,
// wrapping where the row ends at 2^31 or past it (Owner Q-LS-OUT=A, 2026-11-30: the query row
// keeps NCBI's values; `AlignRow`), a subject row's their values. NCBI 2.17.0's rows of the
// probes N5 and N6 (ls/probe_rvD/out/ncbi.N5.f6.out, ncbi.N6.f6.out), their minus-strand variants
// N5m and N6m (ls/probe_13f/out/ncbi.N5m.f6.out, ncbi.N6m.f6.out) and Q1
// (ls/probe_fixC/Q1.ncbi.out): a Dense-seg of 600 letters from query `q` and subject 50.
#[test]
fn a_query_row_that_ends_past_int4_prints_ncbis_int() {
    let spec = spec("qstart qend sstart send");
    let ctx = blastn_context(&spec);
    let empty = RowLetters {
        query: RowSequence::NONE,
        subject: RowSequence::NONE,
        codes: [None; 2],
    };
    for (q, strands, expected) in [
        (
            2_147_483_600,
            "plus, plus",
            (2_147_483_601, -2_147_483_096, 51, 650),
        ),
        (
            2_147_483_048,
            "plus, plus",
            (2_147_483_049, -2_147_483_648, 51, 650),
        ),
        (
            2_147_483_640,
            "plus, plus",
            (2_147_483_641, -2_147_483_056, 51, 650),
        ),
        (
            2_147_483_600,
            "minus, plus",
            (2_147_483_601, -2_147_483_096, 650, 51),
        ),
        (
            2_147_483_048,
            "minus, plus",
            (2_147_483_049, -2_147_483_648, 650, 51),
        ),
    ] {
        let align = value(&format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"score\", value int 585 }}, \
             {{ id str \"e_value\", value real {{ 0, 10, 0 }} }}, \
             {{ id str \"bit_score\", value real {{ 1081, 10, 0 }} }} }}, segs denseg {{ dim 2, \
             numseg 1, ids {{ local str \"q1\", local str \"s1\" }}, starts {{ {q}, 50 }}, \
             lens {{ 600 }}, strands {{ {strands} }} }} }}"
        ));
        let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
        let mut buffers = RowBuffers::default();
        let row = hsp(&read[0], &ctx, &empty, &mut buffers).unwrap();
        assert_eq!(
            (row.q_start, row.q_end, row.s_start, row.s_end),
            expected,
            "query start {q} ({strands})"
        );
    }
}

/// The text of the archive fixture `rpstblastn_mixnh.asn`, which the tests edit in memory: its
/// first Seq-align is a Std-seg of `Query_1` 79..=126 on the minus strand and CDD 101 135..=150.
fn rpstblastn_archive() -> String {
    std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/archive_read/rpstblastn_mixnh.asn"
    ))
    .expect("the fixture")
}

/// `row` of the first Seq-align of the archive `text`, as the archive reader reads it (a subject
/// row's Std-seg interval may hold a position past 2^32 - 1 only there).
fn first_archive_align<R>(text: &str, row: impl FnOnce(&ReadAlign<'_>) -> R) -> R {
    let guessed = guess_encoding(text.as_bytes());
    let mut reader = ArchiveReader::new(guessed.into_text(
        Names::BLAST_ARCHIVE,
        Built::starting(Names::BLAST_ARCHIVE.start),
    ));
    let (archive, posts) = reader.next_archive().expect("an archive");
    assert!(posts.is_empty(), "{posts:?}");
    let archive = archive.expect("archive read");
    let aligns = archive
        .search
        .as_ref()
        .expect("search")
        .as_ref()
        .expect("some search")
        .results
        .alignments();
    let read = read_set(&aligns[..1], false);
    row(&read[0])
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:780-790
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1031-1062
// A Std-seg row with an interval whose `to` is below `from` (`TXw`, ls/probe_fixC/TXw.ncbi.out:
// `101 99 101 99`): its length wraps in `TSeqPos`, so its stop ends at NCBI's wrapped 32-bit
// position (`PairDenseg::wrapped` and `AlignRow::seq_stop`). The wrap is per row: when only the
// query row runs backwards, a non-reversed subject row past 2^32 keeps its true positions.
#[test]
fn a_std_seg_interval_that_runs_backwards_ends_where_ncbis_does() {
    const P32: i64 = 1 << 32;
    let spec = spec("qstart qend sstart send");
    let ctx = blastn_context(&spec);
    let empty = RowLetters {
        query: RowSequence::NONE,
        subject: RowSequence::NONE,
        codes: [None; 2],
    };
    let align = value(
        "Seq-align ::= { type diags, segs std { { dim 2, ids { local str \"q1\", \
         local str \"s1\" }, loc { int { from 100, to 98, strand plus, id local str \
         \"q1\" }, int { from 100, to 98, strand plus, id local str \"s1\" } }, \
         scores { { id str \"score\", value int 1060 }, { id str \"e_value\", value real \
         { 0, 10, 0 } }, { id str \"bit_score\", value real { 488, 10, 0 } } } } } }",
    );
    let read = read_set(&[V::new(named::SEQ_ALIGN, &align)], false);
    let mut buffers = RowBuffers::default();
    let mut coords = |item: &crate::report::serial::seqalign_read::ReadAlign<'_>| {
        let row = hsp(item, &ctx, &empty, &mut buffers).unwrap();
        (row.q_start, row.q_end, row.s_start, row.s_end)
    };
    assert_eq!(coords(&read[0]), (101, 99, 101, 99));

    // Per-row wrap in an archive: segment 1 aligns 15 bases at subject `P32 + 100..=P32 + 114`;
    // segment 2 runs backwards on the query (`100..98`) opposite a subject gap, so only row 0
    // wraps (`1..99`) while the non-reversed subject row keeps its true positions past 2^32.
    let first_seg = rpstblastn_archive()
        .replacen(
            "from 79,\n                to 126,\n                strand minus",
            "from 0,\n                to 14,\n                strand plus",
            1,
        )
        .replacen(
            "from 135,\n                to 150,\n                strand unknown",
            &format!(
                "from {},\n                to {},\n                strand plus",
                P32 + 100,
                P32 + 114
            ),
            1,
        );
    let marker = "\n          }\n        }\n      },";
    let at = first_seg
        .find(&format!("from {},", P32 + 100))
        .expect("edited subject");
    let end = at + first_seg[at..].find(marker).expect("Std-seg end") + "\n          }".len();
    let archive_text = format!(
        "{},\n          {{ dim 2, loc {{ int {{ from 100, to 98, strand plus, id local str \
         \"Query_1\" }}, empty general {{ db \"CDD\", tag id 101 }} }} }}{}",
        &first_seg[..end],
        &first_seg[end..]
    );
    assert_eq!(
        first_archive_align(&archive_text, coords),
        (1, 99, P32 + 101, P32 + 115)
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1070-1093
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
// (quoted at `row_hsp` and `frame`): a translated subject row's frame is `GetFrame` of its start,
// on the minus strand counted from the subject's length: its value past 2^31 (Owner Q-LS-OUT=A,
// 2026-11-30; PD-LOSAT-NCBI-DEFECTS exception 40), as the searches' frames are
// (`seq_range::record_frame`), where NCBI's `int` of it (the query row's rule) gives 0.
#[test]
fn a_translated_minus_row_of_an_archive_takes_its_frame_from_the_true_subject_length() {
    let spec = spec("qstart qend sstart send sframe");
    let codes = GeneticCodes::new(1, 1);
    let empty = RowLetters {
        query: RowSequence::NONE,
        subject: RowSequence::NONE,
        codes: [None; 2],
    };
    // A TBLASTN Std-seg: 5 letters of the protein query opposite 15 nucleotides of the subject's
    // minus strand, whose first one (the high end) is the subject's last letter, in a subject of
    // 115 letters, 2^31 + 15, 2^32 - 1 and 2^32 + 15.
    let protein_query = rpstblastn_archive().replacen(
        "from 79,\n                to 126,\n                strand minus",
        "from 0,\n                to 4,\n                strand unknown",
        1,
    );
    for s0 in [100, 1i64 << 31, (1 << 32) - 16, 1 << 32] {
        let length = s0 + 15;
        let text = protein_query.replacen(
            "from 135,\n                to 150,\n                strand unknown",
            &format!(
                "from {s0},\n                to {},\n                strand minus",
                s0 + 14
            ),
            1,
        );
        let ctx = translated_context(&spec, length, [false, true], &codes);
        let mut buffers = RowBuffers::default();
        let row = first_archive_align(&text, |align| {
            let row = hsp(align, &ctx, &empty, &mut buffers).unwrap();
            (row.q_start, row.q_end, row.s_start, row.s_end, row.s_frame)
        });
        assert_eq!(row, (1, 5, length, s0 + 1, -1), "subject of {length}");
    }
}

// The rows' buffers hold no Dense-seg until a row sets one (`RowBuffers::denseg`): buffers that
// no row fills (`blast_formatter -outfmt 6`'s pre-pass) keep no block for it, as dev's rows, which
// made one each. The first row makes it; the next ones reuse it.
#[test]
fn row_buffers_make_their_dense_seg_at_the_first_row() {
    let mut buffers = RowBuffers::default();
    assert!(buffers.ds.is_none());
    let made: *const Denseg = RowBuffers::denseg(&mut buffers.ds);
    assert!(std::ptr::eq(made, RowBuffers::denseg(&mut buffers.ds)));
    assert!(buffers.ds.is_some());
}
