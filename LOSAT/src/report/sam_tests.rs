use super::*;
use crate::common::GapEditOp;
use crate::report::record::NO_USE_THIS_SEQID;
use crate::report::seqid::SeqId;
use crate::seqid::ParsedSeqId;

fn g(value: f64) -> String {
    let mut out = Vec::new();
    push_g(&mut out, value);
    String::from_utf8(out).unwrap()
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:2316-2340 (`%g`).
#[test]
fn g_prints_six_significant_digits_as_c_does() {
    assert_eq!(g(0.0), "0");
    assert_eq!(g(1e-180), "1e-180");
    assert_eq!(g(2.60916e-178), "2.60916e-178");
    assert_eq!(g(0.8216932), "0.821693");
    assert_eq!(g(608.6682), "608.668");
    assert_eq!(g(55395.12), "55395.1");
    assert_eq!(g(100000.0), "100000");
    assert_eq!(g(999999.5), "1e+06");
    assert_eq!(g(1e6), "1e+06");
    assert_eq!(g(123456789.0), "1.23457e+08");
    assert_eq!(g(0.0001), "0.0001");
    assert_eq!(g(0.00001), "1e-05");
    assert_eq!(g(0.5), "0.5");
    assert_eq!(g(2.0), "2");
    assert_eq!(g(1.5e-5), "1.5e-05");
    assert_eq!(g(-0.25), "-0.25");
    assert_eq!(g(f64::INFINITY), "inf");
}

#[test]
fn the_specification_words_are_exact() {
    let parse = SamSpec::parse;
    assert_eq!(parse(""), SamSpec::default());
    assert_eq!(
        parse("SQ"),
        SamSpec {
            subject_as_reference: false,
            sequence: true
        }
    );
    assert_eq!(
        parse("SR SQ"),
        SamSpec {
            subject_as_reference: true,
            sequence: true
        }
    );
    for plain in ["sq", "foo SQ,SR", "std", "SQSR", "S R"] {
        assert_eq!(parse(plain), SamSpec::default(), "{plain}");
    }
    assert!(parse("foo SQ").sequence);
    assert!(!parse("SQ  SQ").subject_as_reference);
}

#[test]
fn a_reverse_complement_keeps_the_ambiguity_codes() {
    let mut letters = b"ACGTRYKMBVDHNSW".to_vec();
    reverse_complement(&mut letters);
    assert_eq!(letters, b"WSNDHBVKMRYACGT");
}

/// A document of one query with the given HSP over a subject of length 100; the query
/// has 60 letters.
fn document(
    spec: SamSpec,
    cl: Option<&[u8]>,
    hsp: HspRecord<'_>,
    letters: &mut dyn SamLetters,
) -> String {
    let run = RunRecord {
        program: crate::blastinput::app::Program::Blastn,
        db_title: None,
        gapped: true,
        program_type: None,
    };
    let query = SamSequence {
        record: SamId::Query(QueryRecord {
            id: SeqId::Local("Query_1"),
            searched_length: 60,
            offset: 0,
        }),
        key: SamKey::Own(0),
        index: 0,
        length: 60,
    };
    let subject = SamSequence {
        record: SamId::Subject(SubjectRecord {
            id: SeqId::Local("Subject_1"),
            searched_length: 100,
            offset: 0,
            use_this_seqid: &NO_USE_THIS_SEQID,
        }),
        key: SamKey::Own(0),
        index: 0,
        length: 100,
    };
    let mut document = SamDocument::new(spec, "2.17.0+", cl.map(<[u8]>::to_vec));
    document
        .query(&run, &query, &[subject], &[hsp], letters)
        .unwrap();
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

fn hsp(q: (i32, i32), s: (i32, i32), frame: i8, ident: i32, ops: &[GapEditOp]) -> HspRecord<'_> {
    HspRecord {
        subject: 0,
        q_offset: q.0,
        q_end: q.1,
        q_left_out: 0,
        s_offset: i64::from(s.0),
        s_end: i64::from(s.1),
        q_frame: frame,
        s_frame: 1,
        score: 40,
        num: 0,
        evalue: 2.5e-7,
        bit_score: 75.8,
        num_ident: ident,
        num_positives: 0,
        comp_adjust: 0,
        ops,
        std_seg_nullb: None,
    }
}

struct Fixed;

impl SamLetters for Fixed {
    fn letters(
        &mut self,
        row: SamRow,
        _: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        let alphabet: &[u8] = if row == SamRow::Query {
            b"AACCGGTTAC"
        } else {
            b"ACGTRYACGT"
        };
        out.extend((from..to).map(|at| alphabet[at % alphabet.len()]));
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-298 (AddRow) and
// cigar_formatter.cpp:157-352 (x_FormatLine): the target is the subject, the reference the
// query; a plus-strand HSP with a gap of 3 in the subject (D) and one of 2 in the query (I).
#[test]
fn a_plus_hsp_has_the_subject_as_target_and_clips_it() {
    let ops = [
        GapEditOp::Sub(10),
        GapEditOp::Ins(3),
        GapEditOp::Sub(20),
        GapEditOp::Del(2),
        GapEditOp::Sub(5),
    ];
    // The query consumes 10 + 3 + 20 + 5 = 38 letters, the subject 10 + 20 + 2 + 5 = 37.
    let hsp = hsp((4, 42), (20, 57), 1, 30, &ops);
    let text = document(SamSpec::default(), Some(b"blastn -x "), hsp, &mut NoLetters);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], "@HD\tVN:1.2\tSO:coordinate\tGO:reference");
    assert_eq!(lines[1], "@SQ\tSN:Query_1\tLN:60");
    assert_eq!(lines[2], "@PG\tID:0\tVN:2.17.0+\tCL:blastn -x \tPN:blastn");
    let fields: Vec<&str> = lines[3].split('\t').collect();
    assert_eq!(fields[0], "Subject_1");
    assert_eq!(fields[1], "0");
    assert_eq!(fields[2], "Query_1");
    assert_eq!(fields[3], "5");
    assert_eq!(fields[4], "255");
    // The clips come from the subject range [20, 57) of a length of 100.
    assert_eq!(fields[5], "20H10M3D20M2I5M43H");
    assert_eq!(fields[9], "*");
    assert_eq!(fields[11], "AS:i:40");
    assert_eq!(fields[12], "EV:f:2.5e-07");
    assert_eq!(fields[13], "NM:i:5");
    assert_eq!(fields[14], "PI:f:85.71");
    assert_eq!(fields[15], "BS:f:75.8");
    assert_eq!(lines.len(), 4);
}

#[test]
fn sq_writes_the_target_letters_and_sr_swaps_the_roles() {
    let ops = [GapEditOp::Sub(10), GapEditOp::Ins(3), GapEditOp::Sub(10)];
    let spec = SamSpec::parse("SQ SR");
    let hsp = hsp((4, 27), (20, 40), 1, 20, &ops);
    let text = document(spec, None, hsp, &mut Fixed);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], "@HD\tVN:1.2\tGO:query");
    assert_eq!(lines[1], "@SQ\tSN:Subject_1\tLN:100");
    // No CL tag without a command line.
    assert_eq!(lines[2], "@PG\tID:0\tVN:2.17.0+\tPN:blastn");
    let fields: Vec<&str> = lines[3].split('\t').collect();
    assert_eq!(fields[0], "Query_1");
    assert_eq!(fields[2], "Subject_1");
    assert_eq!(fields[3], "21");
    // The target is the query: its three letters have no subject letters (I).
    assert_eq!(fields[5], "4H10M3I10M33H");
    let expected: String = (4..27).map(|at| b"AACCGGTTAC"[at % 10] as char).collect();
    assert_eq!(fields[9], expected);
}

#[test]
fn a_minus_hsp_is_reversed_and_complemented() {
    let ops = [GapEditOp::Sub(12)];
    // Query row on the minus strand: the HSP covers the query context offsets 8..20 of 60,
    // so the plus-strand range is 40..52.
    let hsp = hsp((8, 20), (30, 42), -1, 12, &ops);
    let text = document(SamSpec::parse("SQ"), None, hsp, &mut Fixed);
    let lines: Vec<&str> = text.lines().collect();
    let fields: Vec<&str> = lines[3].split('\t').collect();
    assert_eq!(fields[1], "16");
    assert_eq!(fields[3], "41");
    // Subject range [30, 42): reverse clip at the back (30H) and the front (58H).
    assert_eq!(fields[5], "58H12M30H");
    assert_eq!(fields[13], "NM:i:0");
    assert_eq!(fields[14], "PI:f:100.00");
    assert_eq!(fields[9].len(), 12);
}

// remaining-gaps X1b-p review 1 (S2): a target whose range passes its end (a query of
// `-outfmt "17 SQ SR"` whose HSP NCBI keeps outside its context). `CSeqVector` reads no letter
// at or past the query's 60 letters (seq_vector_ci.cpp:631-643, 720-728): on the plus strand
// SEQ holds the letters before the end, on the minus strand NCBI's start `length - to` wraps
// as an unsigned `TSeqPos` past its stop and `GetSeqData` gives no letter (seq_vector_ci.hpp:
// 517-525): an empty SEQ, not `*`.
#[test]
fn a_target_past_its_end_has_the_letters_before_the_end() {
    let ops = [GapEditOp::Sub(20)];
    let spec = SamSpec::parse("SQ SR");
    // Plus strand: the query offsets 50..70 of 60.
    let text = document(spec, None, hsp((50, 70), (10, 30), 1, 10, &ops), &mut Fixed);
    let fields: Vec<&str> = text.lines().nth(3).unwrap().split('\t').collect();
    assert_eq!(fields[1], "0");
    assert_eq!(fields[5], "50H20M");
    let expected: String = (50..60).map(|at| b"AACCGGTTAC"[at % 10] as char).collect();
    assert_eq!(fields[9], expected);
    // Minus strand: the context offsets -10..10, the plus-strand range 50..70 of 60.
    let text = document(
        spec,
        None,
        hsp((-10, 10), (10, 30), -1, 10, &ops),
        &mut Fixed,
    );
    let fields: Vec<&str> = text.lines().nth(3).unwrap().split('\t').collect();
    assert_eq!(fields[1], "16");
    assert_eq!(fields[9], "");
}

fn query_seq(index: usize, id: &'static str) -> SamSequence<'static> {
    SamSequence {
        record: SamId::Query(QueryRecord {
            id: SeqId::Local(id),
            searched_length: 60,
            offset: 0,
        }),
        key: SamKey::Own(index as u64),
        index,
        length: 60,
    }
}

fn subject_seq(index: usize, id: &'static str) -> SamSequence<'static> {
    SamSequence {
        record: SamId::Subject(SubjectRecord {
            id: SeqId::Local(id),
            searched_length: 100,
            offset: 0,
            use_this_seqid: &NO_USE_THIS_SEQID,
        }),
        key: SamKey::Own(index as u64),
        index,
        length: 100,
    }
}

fn run_record() -> RunRecord<'static> {
    RunRecord {
        program: crate::blastinput::app::Program::Blastn,
        db_title: None,
        gapped: true,
        program_type: None,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1401-1430
// (`SortHspByMasterStartAscending`): the lowest query coordinate, then the e-value; `list::sort`
// is stable, so HSPs equal in both keep the order of the Seq-align.
#[test]
fn the_default_mode_sorts_a_querys_records_stably_by_start_then_evalue() {
    let ops = [GapEditOp::Sub(10)];
    let mut hsps = Vec::new();
    // (query start, e-value, score): input order 0..4
    for (start, evalue, score) in [
        (30, 1e-5, 11),
        (10, 1e-3, 12),
        (10, 1e-9, 13),
        (30, 1e-5, 14),
        (5, 1.0, 15),
    ] {
        hsps.push(HspRecord {
            evalue,
            score,
            ..hsp((start, start + 10), (0, 10), 1, 10, &ops)
        });
    }
    let mut document = SamDocument::new(SamSpec::default(), "2.17.0+", None);
    document
        .query(
            &run_record(),
            &query_seq(0, "Query_1"),
            &[subject_seq(0, "Subject_1")],
            &hsps,
            &mut NoLetters,
        )
        .unwrap();
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    let scores: Vec<&str> = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').nth(11).unwrap())
        .collect();
    assert_eq!(
        scores,
        ["AS:i:15", "AS:i:13", "AS:i:12", "AS:i:11", "AS:i:14"]
    );
    // `SR` keeps the Seq-align order.
    let mut document = SamDocument::new(SamSpec::parse("SR"), "2.17.0+", None);
    document
        .query(
            &run_record(),
            &query_seq(0, "Query_1"),
            &[subject_seq(0, "Subject_1")],
            &hsps,
            &mut NoLetters,
        )
        .unwrap();
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    let scores: Vec<&str> = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').nth(11).unwrap())
        .collect();
    assert_eq!(
        scores,
        ["AS:i:11", "AS:i:12", "AS:i:13", "AS:i:14", "AS:i:15"]
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-235
// A subject whose Bioseq handle is empty (`SamKey::Empty`, line DBID item pdbblank; the key that
// `database_reference` gives only where the scope finds no query's Bioseq): as the target,
// no clip after its range (NCBI reads no `GetBioseqLength`) and, with `SQ`, an `N` for each letter
// of its range; as the reference (`SR`), NCBI's `@SQ` line reads the length of the empty handle
// (a null pointer exception): LOSAT refuses there, after the records before it.
#[test]
fn a_subject_with_an_empty_handle_has_no_back_clip_n_letters_and_stops_as_a_reference() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::ObjectId;
    use crate::seqid::ParsedSeqId;
    let ops = [GapEditOp::Sub(10)];
    let blank = crate::report::db_subject::ParsedSubject::no_bioseq(ParsedSeqId::Local(
        ObjectId::Str(b"blank".to_vec()),
    ));
    assert!(blank.empty_handle());
    let oids = crate::seqdb::OidMap::unrestricted();
    let (_, key) = database_reference(Some(&blank), None, oids, 4);
    assert!(
        matches!(key, SamKey::Empty(EmptyHandle { subject, oid })
            if std::ptr::eq(subject, &blank) && oid == Some(oids.oid(4))),
        "{key:?}"
    );
    let empty = SamSequence {
        key,
        ..subject_seq(1, "Subject_2")
    };
    // The scope finds a query's Bioseq for the id: that Bioseq is the reference, not empty.
    let query_ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        vec![db_id("gb|AB000002.3|")],
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    let found = crate::report::shown_bioseq::FoundBioseq::of_query(
        crate::report::query_bioseq::QueryRecordRef {
            believed: Some(&query_ids),
            local_id: "Query_1",
            title: b"q",
            length: 8,
            letters: b"ACGTACGT",
            source: None,
        },
        false,
    )
    .expect("a query Bioseq");
    let (_, key) = database_reference(Some(&blank), Some(&found), oids, 4);
    assert!(matches!(key, SamKey::Found { .. }), "{key:?}");
    // A sequence that the scope gets keeps its own key.
    let plain = crate::report::db_subject::ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![db_id("gb|AB000003.1|")],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap();
    assert!(!plain.empty_handle());
    let (_, key) = database_reference(Some(&plain), None, oids, 4);
    assert!(matches!(key, SamKey::Own(4)), "{key:?}");
    let subjects = [subject_seq(0, "Subject_1"), empty];
    let hsps = [
        hsp((0, 10), (5, 15), 1, 10, &ops),
        HspRecord {
            subject: 1,
            ..hsp((20, 30), (5, 15), 1, 10, &ops)
        },
    ];
    let records = |spec: &str| {
        let mut document = SamDocument::new(SamSpec::parse(spec), "2.17.0+", None);
        let added = document.query(
            &run_record(),
            &query_seq(0, "Query_1"),
            &subjects,
            &hsps,
            &mut Fixed,
        );
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        (added, String::from_utf8(out).unwrap())
    };
    let (added, text) = records("SQ");
    added.unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').collect())
        .collect();
    // The subject that the scope gets: both clips; the empty handle: the front clip only.
    assert_eq!((rows[0][0], rows[0][5]), ("Subject_1", "5H10M85H"));
    assert_eq!((rows[1][0], rows[1][5]), ("Subject_2", "5H10M"));
    assert!(
        rows[0][9].len() == 10 && !rows[0][9].contains('N'),
        "{text}"
    );
    assert_eq!(rows[1][9], "NNNNNNNNNN");
    // `SR`: the first record's reference is listed and its record kept, then the stop.
    let (added, text) = records("SR");
    let error = added.unwrap_err().to_string();
    assert!(
        error.contains("at the @SQ line of the subject as a SAM reference (SR)"),
        "{error}"
    );
    assert!(
        error.starts_with("database sequence 4 has the Seq-align id lcl|blank"),
        "{error}"
    );
    assert!(text.contains("@SQ\tSN:Subject_1\tLN:100\n"), "{text}");
    assert!(!text.contains("Subject_2"), "{text}");
    assert_eq!(
        text.lines().filter(|line| !line.starts_with('@')).count(),
        1,
        "{text}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:445-452
// (`AddSequence` drops a reference it has): one `@SQ` per reference of the whole run, in order of
// first appearance, whichever call adds it.
// The default mode's one order of a query's records (`MasterStart::order`, read by the writer and
// by blast_formatter's replay of the formatter's lookups; line RG-F3 item WKF-L3, review 7 L-1):
// by start, then by e-value for the same start, stable; fewer than two records are never
// compared; the sort throws (`None`) where it compares a record whose e-value does not read with
// one of its own start, or where a record's query row is empty.
#[test]
fn the_default_mode_s_record_order_is_by_start_then_evalue() {
    let at = |start: Option<i32>, evalue: Option<f64>| MasterStart { start, evalue };
    let records = [
        at(Some(10), Some(1e-5)),
        at(Some(0), Some(1e-3)),
        at(Some(10), Some(1e-9)),
        at(Some(0), Some(1e-3)),
    ];
    assert_eq!(MasterStart::order(&records), Some(vec![1, 3, 2, 0]));
    // An e-value that does not read, of a start that no other record has: never compared.
    let alone = [at(Some(10), None), at(Some(0), Some(1e-3))];
    assert_eq!(MasterStart::order(&alone), Some(vec![1, 0]));
    // ... of a start that another record has: the sort reads it and throws.
    let shared = [at(Some(10), None), at(Some(10), Some(1e-3))];
    assert_eq!(MasterStart::order(&shared), None);
    // An empty query row among two records throws; one record alone is never compared.
    let empty = [at(None, Some(1e-3)), at(Some(0), Some(1e-3))];
    assert_eq!(MasterStart::order(&empty), None);
    assert_eq!(MasterStart::order(&[at(None, None)]), Some(vec![0]));
    assert_eq!(MasterStart::order(&[]), Some(vec![]));
}

#[test]
fn the_sq_lines_list_each_reference_once_across_calls() {
    let ops = [GapEditOp::Sub(10)];
    let hsps = [
        hsp((0, 10), (0, 10), 1, 10, &ops),
        HspRecord {
            subject: 1,
            ..hsp((20, 30), (5, 15), 1, 10, &ops)
        },
    ];
    let subjects = [subject_seq(0, "Subject_1"), subject_seq(1, "Subject_2")];
    for (spec, expected) in [
        (
            SamSpec::default(),
            vec!["@SQ\tSN:Query_1\tLN:60", "@SQ\tSN:Query_2\tLN:60"],
        ),
        (
            SamSpec::parse("SR"),
            vec!["@SQ\tSN:Subject_1\tLN:100", "@SQ\tSN:Subject_2\tLN:100"],
        ),
    ] {
        let mut document = SamDocument::new(spec, "2.17.0+", None);
        for (index, id) in [(0, "Query_1"), (1, "Query_2"), (2, "Query_1")] {
            // the third call names the first query's reference key again
            let mut query = query_seq(index, id);
            query.key = SamKey::Own(if index == 2 { 0 } else { index as u64 });
            document
                .query(&run_record(), &query, &subjects, &hsps, &mut NoLetters)
                .unwrap();
        }
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let sq: Vec<&str> = text.lines().filter(|l| l.starts_with("@SQ")).collect();
        assert_eq!(sq, expected);
        assert_eq!(text.lines().filter(|l| !l.starts_with('@')).count(), 6);
        // a second finish writes nothing
        let mut again = Vec::new();
        document.finish(&mut again).unwrap();
        assert!(again.is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:416-418, :437-439
// NCBI's formatter inserts each `@SQ` line and each record, then its newline: standard output
// writes a long document a block at a time as NCBI's stream does (`report::ostream`), not in one
// write of its whole blocks.
#[test]
fn finish_inserts_each_line_then_its_newline_as_ncbis_formatter_does() {
    struct Insertions(Vec<Vec<u8>>);
    impl Write for Insertions {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0.push(bytes.to_vec());
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let ops = [GapEditOp::Sub(10)];
    let hsps = [
        hsp((0, 10), (0, 10), 1, 10, &ops),
        HspRecord {
            subject: 1,
            ..hsp((20, 30), (5, 15), 1, 10, &ops)
        },
    ];
    let subjects = [subject_seq(0, "Subject_1"), subject_seq(1, "Subject_2")];
    let mut document = SamDocument::new(SamSpec::default(), "2.17.0+", None);
    for index in 0..2 {
        let mut query = query_seq(index, if index == 0 { "Query_1" } else { "Query_2" });
        query.key = SamKey::Own(index as u64);
        document
            .query(&run_record(), &query, &subjects, &hsps, &mut NoLetters)
            .unwrap();
    }
    let mut out = Insertions(Vec::new());
    document.finish(&mut out).unwrap();
    let text = out.0.concat();
    let records = text
        .split_inclusive(|&byte| byte == b'\n')
        .filter(|line| !line.starts_with(b"@"))
        .count();
    assert_eq!(records, 4);
    // `@HD` and `@PG` are NCBI's short pieces; every `@SQ` line and record is its text, then "\n".
    let listed: Vec<&Vec<u8>> = out
        .0
        .iter()
        .skip_while(|piece| !piece.starts_with(b"@SQ"))
        .take_while(|piece| !piece.starts_with(b"@PG"))
        .collect();
    assert_eq!(listed.len(), 2 * 2);
    let body: Vec<&Vec<u8>> = out.0[out.0.len() - 2 * records..].iter().collect();
    for pair in listed.chunks(2).chain(body.chunks(2)) {
        assert!(!pair[0].contains(&b'\n') && !pair[0].starts_with(b"@PG"));
        assert_eq!(pair[1].as_slice(), b"\n");
    }
}

#[test]
fn an_empty_document_writes_nothing_and_finish_empties_it() {
    let mut document = SamDocument::new(SamSpec::default(), "2.17.0+", None);
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    assert!(out.is_empty());
    assert!(!document.has_records());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:67-82
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1149-1208
// (`CreateDensegFromDendiag`): an ungapped search's Seq-align of a subject holds a Dense-diag per
// HSP, which the formatter joins into one Dense-seg: one record per subject. Its tags are the
// first HSP's (the first of each score, sam_formatter.cpp:247-279), PI over the summed lengths;
// the sort key is the lesser of `GetSeqStart` and `GetSeqStop` of row 0 by the strand of the first
// segment (Dense_seg.cpp:165-238), ties broken by the last HSP's e-value (`s_GetBlastScore` keeps
// the last one, align_format_util.cpp:229-270). NCBI BLAST+ 2.17.0 sorts the same way (a subject
// whose lowest query start is lower sorts after one with a lower key; the tie above).
#[test]
fn an_ungapped_subject_is_one_record_of_its_joined_hsps() {
    let run = RunRecord {
        gapped: false,
        ..run_record()
    };
    let at = |subject: u32, q: (i32, i32), s: (i32, i32), frame: i8, evalue: f64, score: i32| {
        HspRecord {
            subject,
            evalue,
            score,
            ..hsp(q, s, frame, q.1 - q.0, &[])
        }
    };
    let hsps = [
        // Subject_1: key min(30, 20 + 5 - 1) = 24, though an HSP starts at 2.
        HspRecord {
            num_ident: 18,
            ..at(0, (30, 50), (0, 20), 1, 1e-9, 21)
        },
        at(0, (2, 12), (40, 50), 1, 1e-3, 22),
        at(0, (20, 25), (70, 75), 1, 1e-2, 23),
        // Subject_2: key min(10, 40 + 10 - 1) = 10, last e-value 1e-4.
        at(1, (10, 20), (5, 15), 1, 1e-10, 31),
        at(1, (40, 50), (30, 40), 1, 1e-4, 32),
        // Subject_3: the first HSP on the minus strand (query start 60 - 30 = 30), so the key
        // is min(40, 30 + 20 - 1) = 40 and the flag 16.
        at(2, (10, 30), (50, 70), -1, 1e-7, 41),
        at(2, (40, 48), (10, 18), 1, 1e-4, 42),
        // Subject_4: key 10, e-value 1e-8: before Subject_2, whose first e-value is lower.
        at(3, (10, 20), (60, 70), 1, 1e-8, 51),
    ];
    let subjects = [
        subject_seq(0, "Subject_1"),
        subject_seq(1, "Subject_2"),
        subject_seq(2, "Subject_3"),
        subject_seq(3, "Subject_4"),
    ];
    let records = |spec: SamSpec| {
        let mut document = SamDocument::new(spec, "2.17.0+", None);
        document
            .query(
                &run,
                &query_seq(0, "Query_1"),
                &subjects,
                &hsps,
                &mut NoLetters,
            )
            .unwrap();
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('@'))
            .map(str::to_string)
            .collect::<Vec<_>>()
    };
    let lines = records(SamSpec::default());
    let names: Vec<&str> = lines
        .iter()
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(names, ["Subject_4", "Subject_2", "Subject_1", "Subject_3"]);
    let fields: Vec<&str> = lines[2].split('\t').collect();
    // POS: the lowest query start + 1; the clips from the union of the subject rows [0, 75).
    assert_eq!(fields[1..6], ["0", "Query_1", "3", "255", "35M25H"]);
    assert_eq!(
        fields[11..],
        ["AS:i:21", "EV:f:1e-09", "NM:i:0", "PI:f:51.43", "BS:f:75.8"]
    );
    // Reversed: the subject rows [10, 70) clip 100 - 70 in front and 10 behind.
    let fields: Vec<&str> = lines[3].split('\t').collect();
    assert_eq!(fields[1..6], ["16", "Query_1", "31", "255", "30H28M10H"]);
    // `SR` keeps the Seq-align order: one record per subject.
    let lines = records(SamSpec::parse("SR"));
    let names: Vec<&str> = lines
        .iter()
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect();
    assert_eq!(names, ["Subject_1", "Subject_2", "Subject_3", "Subject_4"]);
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:267-276 and
// c++/src/objtools/format/cigar_formatter.cpp:164, :324-346: the aligned length that PI divides
// by is `len`, an `int`, from `GetAlignLength` with false (a `TSeqPos` sum) and the CIGAR count a
// `TSeqPos` sum. NCBI BLAST+ 2.17.0 on a 16-letter unit repeated 11,600 and 16,400 times against
// itself (`-ungapped -dust no`): `2152959968M` with `PI:f:-0.01`, and `8392672M`
// (4303359968 - 2^32) with `PI:f:3.13`.
#[test]
fn an_ungapped_record_sums_its_lengths_in_32_bits() {
    let run = RunRecord {
        gapped: false,
        ..run_record()
    };
    let unit = 1 << 30;
    let record = |copies: i32, ident: i32| {
        let hsps: Vec<HspRecord<'_>> = (0..copies)
            .map(|_| HspRecord {
                num_ident: ident,
                ..hsp((0, unit), (0, unit), 1, ident, &[])
            })
            .collect();
        let mut document = SamDocument::new(SamSpec::default(), "2.17.0+", None);
        document
            .query(
                &run,
                &query_seq(0, "Query_1"),
                &[subject_seq(0, "Subject_1")],
                &hsps,
                &mut NoLetters,
            )
            .unwrap();
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let line = text
            .lines()
            .find(|l| !l.starts_with('@'))
            .unwrap()
            .to_string();
        let fields: Vec<String> = line.split('\t').map(str::to_string).collect();
        (fields[5].clone(), fields[14].clone())
    };
    // 3 * 2^30 = 3221225472 is above 2^31 - 1: as an int it is -1073741824.
    assert_eq!(
        record(3, unit),
        ("3221225472M".to_string(), "PI:f:-100.00".to_string())
    );
    // 5 * 2^30 wraps to 2^30, which the identities then equal.
    assert_eq!(
        record(5, unit),
        ("1073741824M".to_string(), "PI:f:100.00".to_string())
    );
    // 4 * 2^30 wraps to 0: 100 * 1 / 0 is infinity and `min(99.99, inf)` 99.99.
    assert_eq!(record(4, 1), ("0M".to_string(), "PI:f:99.99".to_string()));
}

/// A TBLASTX HSP of subject `subject`: the residues `q` and `s` of the frames `frames`.
fn tbx_hsp(
    subject: u32,
    q: (i32, i32),
    s: (i32, i32),
    frames: (i8, i8),
    evalue: f64,
) -> HspRecord<'static> {
    HspRecord {
        subject,
        q_offset: q.0,
        q_end: q.1,
        q_left_out: 0,
        s_offset: i64::from(s.0),
        s_end: i64::from(s.1),
        q_frame: frames.0,
        s_frame: frames.1,
        score: 40,
        num: 0,
        evalue,
        bit_score: 75.8,
        num_ident: 12,
        num_positives: 20,
        comp_adjust: 0,
        ops: &[],
        std_seg_nullb: None,
    }
}

fn tbx_run() -> RunRecord<'static> {
    RunRecord {
        program: crate::blastinput::app::Program::Tblastx,
        db_title: None,
        gapped: false,
        program_type: None,
    }
}

/// The document of one query (600 letters) with `hsps` over the subjects `Subject_1`, `Subject_2`
/// (700 letters each): the document and the number of Seq-aligns the formatter could not convert.
fn tbx_document(hsps: &[HspRecord<'_>]) -> (String, usize) {
    let query = SamSequence {
        record: SamId::Query(QueryRecord {
            id: SeqId::Local("Query_1"),
            searched_length: 600,
            offset: 0,
        }),
        key: SamKey::Own(0),
        index: 0,
        length: 600,
    };
    let subject = |index: usize, id: &'static str| SamSequence {
        record: SamId::Subject(SubjectRecord {
            id: SeqId::Local(id),
            searched_length: 700,
            offset: 0,
            use_this_seqid: &NO_USE_THIS_SEQID,
        }),
        key: SamKey::Own(index as u64),
        index,
        length: 700,
    };
    let subjects = [subject(0, "Subject_1"), subject(1, "Subject_2")];
    let mut document = SamDocument::new(SamSpec::default(), "2.17.0+", None)
        .for_program(crate::blastinput::app::Program::Tblastx);
    let failed = document
        .query(&tbx_run(), &query, &subjects, hsps, &mut NoLetters)
        .unwrap();
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    (String::from_utf8(out).unwrap(), failed)
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:740-900 (`CreateDensegFromStdseg`)
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:178-299 (`AddRow`)
// A TBLASTX subject with one HSP: nucleotide ranges (3 per residue) of the Std-seg, one record with
// the hard clips of the subject around its range, no score tags (the Seq-align holds none) and
// `@PG` names the options' program.
#[test]
fn a_translated_subject_with_one_hsp_has_one_record_without_score_tags() {
    let (text, failed) = tbx_document(&[tbx_hsp(0, (10, 40), (20, 50), (1, 1), 1e-9)]);
    assert_eq!(failed, 0);
    assert_eq!(
        text,
        "@HD\tVN:1.2\tSO:coordinate\tGO:reference\n\
         @SQ\tSN:Query_1\tLN:600\n\
         @PG\tID:0\tVN:2.17.0+\tPN:tblastx\n\
         Subject_1\t0\tQuery_1\t31\t255\t60H90M550H\t*\t0\t0\t*\t*\tNM:i:0\n"
    );
}

// The CIGAR's count is the sum of the segments' lengths, not the span: two HSPs of one strand pair
// are two segments of one M run, and the ranges are their unions.
#[test]
fn two_hsps_on_one_strand_add_up_in_one_m_count_over_the_union_of_their_ranges() {
    let (text, failed) = tbx_document(&[
        tbx_hsp(0, (10, 40), (20, 50), (1, 1), 1e-9),
        tbx_hsp(0, (100, 120), (200, 220), (1, 1), 1e-5),
    ]);
    assert_eq!(failed, 0);
    assert!(
        text.ends_with("Subject_1\t0\tQuery_1\t31\t255\t60H150M40H\t*\t0\t0\t*\t*\tNM:i:0\n"),
        "{text}"
    );
}

// A subject on the other strand of the subject: flag 16 and the clips swapped. The row's starts are
// those of the frame's interval (`ungapped_interval`).
#[test]
fn a_subject_on_the_minus_strand_is_a_reverse_record() {
    let (text, failed) = tbx_document(&[tbx_hsp(0, (10, 40), (20, 50), (1, -2), 1e-9)]);
    assert_eq!(failed, 0);
    assert!(
        text.ends_with("Subject_1\t16\tQuery_1\t31\t255\t61H90M549H\t*\t0\t0\t*\t*\tNM:i:0\n"),
        "{text}"
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:815-830
// Std-segs that put a row on different strands cannot be a Dense-seg: no record and no `@SQ` for
// that Seq-align, which `query` counts; the other subject is written; a document of failures only
// is empty (`Flush` writes nothing without a record).
#[test]
fn a_subject_whose_hsps_change_a_strand_has_no_record_and_is_counted() {
    let mixed = [
        tbx_hsp(0, (10, 40), (20, 50), (1, 1), 1e-9),
        tbx_hsp(0, (100, 120), (200, 220), (1, -1), 1e-5),
        tbx_hsp(1, (10, 40), (20, 50), (1, 1), 1e-9),
    ];
    let (text, failed) = tbx_document(&mixed);
    assert_eq!(failed, 1);
    assert!(text.contains("Subject_2\t0\tQuery_1\t31\t255\t"), "{text}");
    assert!(!text.contains("Subject_1"), "{text}");
    let (text, failed) = tbx_document(&mixed[..2]);
    assert_eq!(failed, 1);
    assert_eq!(text, "");
    // The query's strand changes too.
    let (text, failed) = tbx_document(&[
        tbx_hsp(0, (10, 40), (20, 50), (1, 1), 1e-9),
        tbx_hsp(0, (100, 120), (200, 220), (-1, 1), 1e-5),
    ]);
    assert_eq!((text.as_str(), failed), ("", 1));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:829-845
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
// The sort reads the lowest query start over the Std-segs, and breaks a tie by the e-value of the
// FIRST Std-seg (the Seq-align has no scores of its own): Subject_1's first HSP has the greater
// e-value (its later one is smaller than Subject_2's), so Subject_2 comes first.
#[test]
fn a_translated_sort_ties_by_the_first_hsps_evalue() {
    let (text, failed) = tbx_document(&[
        tbx_hsp(0, (10, 40), (20, 50), (1, 1), 1e-5),
        tbx_hsp(0, (100, 120), (200, 220), (1, 1), 1e-30),
        tbx_hsp(1, (10, 40), (20, 50), (1, 1), 1e-10),
    ]);
    assert_eq!(failed, 0);
    let subjects: Vec<&str> = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').next().unwrap())
        .collect();
    assert_eq!(subjects, ["Subject_2", "Subject_1"]);
    // A lower start comes before a lower e-value.
    let (text, _) = tbx_document(&[
        tbx_hsp(0, (100, 120), (200, 220), (1, 1), 1e-30),
        tbx_hsp(1, (10, 40), (20, 50), (1, 1), 1.0),
    ]);
    let subjects: Vec<&str> = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').next().unwrap())
        .collect();
    assert_eq!(subjects, ["Subject_2", "Subject_1"]);
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:193-196 (quoted at the
// writer's POS): a subject of 2^31 letters or more (line RG-D2 item ls, Owner Q-LS-OUT=A,
// 2026-11-30) has its start plus 1 as POS when it is the reference (`SR`), its length as LN and
// its clips as their values when it is the target, at starts 2^31-1 (where `TSignedSeqPos`
// would wrap), 2^31, 2^32-1, 2^32 and 2^33+5; only an empty reference range keeps NCBI's wrap.
#[test]
fn a_subject_past_int4_has_its_positions_and_clips_as_values() {
    let ops = [GapEditOp::Sub(12)];
    for start in [
        (1i64 << 31) - 1,
        1 << 31,
        (1 << 32) - 1,
        1 << 32,
        (1 << 33) + 5,
    ] {
        let length = start + 100;
        let text = |spec| {
            let run = RunRecord {
                program: crate::blastinput::app::Program::Blastn,
                db_title: None,
                gapped: true,
                program_type: None,
            };
            let query = SamSequence {
                record: SamId::Query(QueryRecord {
                    id: SeqId::Local("Query_1"),
                    searched_length: 60,
                    offset: 0,
                }),
                key: SamKey::Own(0),
                index: 0,
                length: 60,
            };
            let subject = SamSequence {
                record: SamId::Subject(SubjectRecord {
                    id: SeqId::Local("Subject_1"),
                    searched_length: length,
                    offset: 0,
                    use_this_seqid: &NO_USE_THIS_SEQID,
                }),
                key: SamKey::Own(0),
                index: 0,
                length,
            };
            let hsp = HspRecord {
                s_offset: start,
                s_end: start + 12,
                ..hsp((8, 20), (0, 12), 1, 12, &ops)
            };
            let mut document = SamDocument::new(spec, "2.17.0+", None);
            document
                .query(&run, &query, &[subject], &[hsp], &mut NoLetters)
                .unwrap();
            let mut out = Vec::new();
            document.finish(&mut out).unwrap();
            String::from_utf8(out).unwrap()
        };
        // The subject as the reference: its length and POS.
        let text_sr = text(SamSpec::parse("SR"));
        let lines: Vec<&str> = text_sr.lines().collect();
        assert_eq!(
            lines[1],
            format!("@SQ\tSN:Subject_1\tLN:{length}"),
            "{start}"
        );
        let fields: Vec<&str> = lines[3].split('\t').collect();
        let pos = (start + 1).to_string();
        assert_eq!(fields[2..6], ["Subject_1", pos.as_str(), "255", "8H12M40H"]);
        // The subject as the target: its clips.
        let text_default = text(SamSpec::default());
        let fields: Vec<&str> = text_default.lines().nth(3).unwrap().split('\t').collect();
        assert_eq!(fields[3], "9", "{start}");
        assert_eq!(fields[5], format!("{start}H12M88H"), "{start}");
    }
}

/// A subject whose Bioseq the scope finds as a query reads that query's letters for SEQ; the
/// other subjects and the query row read the run's own letters (`FoundLetters`, one adapter of
/// BLASTN's and TBLASTX's SAM, review 1 of X7-2b, B2-B2).
#[test]
fn a_found_subject_reads_the_found_query_letters() {
    struct Own;
    impl SamLetters for Own {
        fn letters(
            &mut self,
            row: SamRow,
            index: usize,
            from: usize,
            to: usize,
            out: &mut Vec<u8>,
        ) -> Result<()> {
            let fill = match row {
                SamRow::Query => b'q',
                SamRow::Subject => b'0' + index as u8,
            };
            out.extend(std::iter::repeat_n(fill, to - from));
            Ok(())
        }
    }
    let found = crate::report::shown_bioseq::FoundBioseq::of_generated(
        crate::report::query_bioseq::QueryRecordRef {
            believed: None,
            local_id: "Query_1",
            title: b"q",
            length: 6,
            letters: b"acgTNa",
            source: None,
        },
        false,
    )
    .expect("a FASTA record's titles");
    let mut own = Own;
    let mut letters = FoundLetters {
        letters: &mut own,
        found: &[(2, &found)],
    };
    let mut out = Vec::new();
    letters
        .letters(SamRow::Subject, 2, 1, 5, &mut out)
        .expect("within the found query");
    // The found query's Bioseq letters (upper case, as the scope holds them).
    assert_eq!(out, b"CGTN");
    out.clear();
    letters.letters(SamRow::Subject, 1, 0, 3, &mut out).unwrap();
    assert_eq!(out, b"111");
    out.clear();
    letters.letters(SamRow::Query, 2, 0, 2, &mut out).unwrap();
    assert_eq!(out, b"qq");
    // Past the found query's end: an error, never the database sequence's letters.
    assert!(letters
        .letters(SamRow::Subject, 2, 4, 7, &mut Vec::new())
        .is_err());
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-142
/// SAM names a repeat's view by its own Seq-loc id (`FastaRecord::seq_loc_believed`), not the earlier
/// record's that its scope finds (`believed`; line RG-XT item X7-2c, R7a defect A, RG-KB 7e review
/// M1): `@SQ SN` and RNAME of the repeat are its own accession.
#[test]
fn a_repeats_view_is_named_by_its_own_seq_loc_id() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
    let fasta: &[u8] = b">gb|AB000001.1| a\nACGTACGT\n>ref|NM_000001.1| b\nACGTACGT\n";
    let mut records = read_all(
        &mut FastaInputSource::from_bytes(fasta, config),
        &mut |_| Ok(()),
    )
    .unwrap();
    let mut view = records.pop().unwrap();
    let first = records.pop().unwrap();
    crate::blastinput::query_batch::RepeatQuery {
        past_end: None,
        first_input: 0,
        first_length: 8,
    }
    .set_up_view(&mut view, &first, false);
    let name = |record: &crate::blastinput::fasta_reader::FastaRecord| {
        let mut out = Vec::new();
        fasta_sam_id(record).sam_name(&mut out);
        String::from_utf8(out).unwrap()
    };
    assert_eq!(name(&view), "NM_000001.1");
    assert_eq!(name(&first), "AB000001.1");
    // A record that is no repeat, and one without `-parse_deflines`, keep the names they had.
    let plain = crate::blastinput::fasta_reader::FastaRecord::new("Query_1", b"a", b"ACGT");
    assert_eq!(name(&plain), "Query_1");
}

/// The first Seq-id of the FASTA ids `text`.
fn db_id(text: &str) -> ParsedSeqId {
    crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .next()
        .unwrap()
}

/// An `SR` reference named by `id`, told apart in `@SQ` by its length `length`.
fn reference<'a>(length: SubjectPos, id: SeqId<'a>, key: SamKey<'a>) -> SamSequence<'a> {
    SamSequence {
        record: SamId::Subject(SubjectRecord {
            id,
            searched_length: length,
            offset: 0,
            use_this_seqid: &NO_USE_THIS_SEQID,
        }),
        key,
        index: 0,
        length,
    }
}

/// The `@SQ` lines' `LN` values of an `SR` document whose calls (one query each) have one record
/// per reference of `calls`, and the document after `finish`.
fn sr_lengths(calls: &[Vec<SamSequence<'_>>]) -> (Vec<i32>, SamDocument) {
    let ops = [GapEditOp::Sub(10)];
    let mut document = SamDocument::new(SamSpec::parse("SR"), "2.17.0+", None);
    for subjects in calls {
        let hsps: Vec<HspRecord<'_>> = (0..subjects.len())
            .map(|subject| HspRecord {
                subject: subject as _,
                ..hsp((0, 10), (0, 10), 1, 10, &ops)
            })
            .collect();
        document
            .query(
                &run_record(),
                &query_seq(0, "Query_1"),
                subjects,
                &hsps,
                &mut NoLetters,
            )
            .unwrap();
    }
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    let lengths = String::from_utf8(out)
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix("@SQ\t"))
        .map(|line| line.rsplit_once("LN:").unwrap().1.parse().unwrap())
        .collect();
    (lengths, document)
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, :445-452
// `AddRow` lists a reference whose Bioseq its call has not listed (`m_KnownRefSeqs`) and whose
// Seq-id's handle the run has not (`AddSequence`); the Bioseq counts as listed either way. Row
// `sr` of line RG item X7-2b: two database sequences found as one query in one call list one line.
#[test]
fn a_found_bioseq_is_listed_once_per_call() {
    let (d1, d2, d3) = (
        db_id("gb|KCW91005.1|"),
        db_id("gb|KCW91006.1|"),
        db_id("gb|KCW91007.1|"),
    );
    let found = |number| SamKey::Found {
        bioseq: 7,
        own_number: Some(number),
    };
    let (lengths, _) = sr_lengths(&[
        vec![
            reference(10, SeqId::Db(&d1), found(1)),
            // the same Bioseq in the same call: not listed, whatever its handle
            reference(20, SeqId::Db(&d2), found(2)),
        ],
        vec![
            // a new call: the Bioseq is new, so is d2's handle
            reference(30, SeqId::Db(&d2), found(2)),
            reference(40, SeqId::Db(&d1), found(1)),
        ],
        vec![
            // d1's handle is listed, and the Bioseq counts as listed in the call
            reference(50, SeqId::Db(&d1), found(1)),
            reference(60, SeqId::Db(&d3), SamKey::Own(9)),
            reference(70, SeqId::Db(&d3), found(8)),
        ],
    ]);
    assert_eq!(lengths, [10, 30, 60]);
}

// Rows `ya_b1` (the ordinary sequence first) and `yb_b1`, `yc_b1` (the found one first) of line
// RG item X7-2b: a found reference written under the handle of another database sequence's own
// SAM id is one reference with that sequence, in either order.
#[test]
fn a_found_reference_under_another_sequences_handle_is_that_sequence() {
    let k = db_id("gb|KCW91005.1|");
    let other = |bioseq| SamKey::Found {
        bioseq,
        own_number: None,
    };
    let (lengths, _) = sr_lengths(&[
        vec![reference(10, SeqId::Db(&k), SamKey::Own(3))],
        vec![reference(20, SeqId::Db(&k), other(1))],
        vec![reference(30, SeqId::Db(&k), SamKey::Own(3))],
    ]);
    assert_eq!(lengths, [10]);

    let (lengths, _) = sr_lengths(&[
        vec![reference(10, SeqId::Db(&k), other(1))],
        // the handle again (another found Bioseq): deduplicated in `seen_handles`
        vec![reference(20, SeqId::Db(&k), other(2))],
        // the sequence whose own handle it is
        vec![reference(30, SeqId::Db(&k), SamKey::Own(3))],
    ]);
    assert_eq!(lengths, [10]);
}

// Row `b0sr` of line RG item X7-2b: NCBI writes `gb|KCW91005.1|` and `gb|KCW91005.1|KCNAMEE` on
// two lines (the name is part of the handle), and a found reference whose handle no database
// sequence owns is listed.
#[test]
fn a_found_reference_whose_handle_no_sequence_owns_is_listed() {
    let (own, named) = (db_id("gb|KCW91005.1|"), db_id("gb|KCW91005.1|KCNAMEE"));
    let mut handles = HandleSet::default();
    assert_eq!(handles.insert(&own), Some(true));
    assert_eq!(handles.insert(&named), Some(true));
    assert_eq!(handles.insert(&db_id("gb|kcw91005.1|")), Some(false));
    let (lengths, _) = sr_lengths(&[
        vec![reference(10, SeqId::Db(&own), SamKey::Own(0))],
        vec![
            reference(
                20,
                SeqId::Db(&named),
                SamKey::Found {
                    bioseq: 1,
                    own_number: None,
                },
            ),
            reference(30, SeqId::Db(&own), SamKey::Own(0)),
        ],
    ]);
    assert_eq!(lengths, [10, 20]);
}

// Review FIX-2: a parsed Seq-id that shares a `CSeq_id_Handle` with another sequence (`gb|AF000001.1|`
// and `emb|af000001.1|`) is deduplicated in `SR` mode across `Own` and `Found` references alike
// (`CSAM_Headers::AddSequence` holds one handle set for the run).
#[test]
fn a_found_reference_deduplicates_by_seq_id_handle_with_own_and_found_references() {
    let gb = db_id("gb|AF000001.1|");
    let emb = db_id("emb|af000001.1|");
    let (lengths, _) = sr_lengths(&[
        vec![reference(10, SeqId::Db(&gb), SamKey::Own(9))],
        vec![reference(
            20,
            SeqId::Db(&emb),
            SamKey::Found {
                bioseq: 7,
                own_number: Some(8),
            },
        )],
    ]);
    assert_eq!(lengths, [10]);
    let (lengths, _) = sr_lengths(&[
        vec![reference(
            10,
            SeqId::Db(&emb),
            SamKey::Found {
                bioseq: 7,
                own_number: Some(8),
            },
        )],
        vec![reference(20, SeqId::Db(&gb), SamKey::Own(9))],
    ]);
    assert_eq!(lengths, [10]);
    let (lengths, _) = sr_lengths(&[
        vec![reference(
            10,
            SeqId::Db(&emb),
            SamKey::Found {
                bioseq: 7,
                own_number: Some(8),
            },
        )],
        vec![reference(
            20,
            SeqId::Db(&gb),
            SamKey::Found {
                bioseq: 7,
                own_number: Some(9),
            },
        )],
    ]);
    assert_eq!(lengths, [10]);
}

// Line RG-XT item X7-2k (rows `db.x72.bn.sqhash.*`): `lcl|xb87e347fc8958b44` and
// `lcl|x1feb09a6ab8e7be3` are two handles whose `mask_handle_key` bytes have one 64-bit hash
// under std's `DefaultHasher` (SipHash-1-3, a3601f1cf5d439e4), the key by which the run's set of
// handles held them before: one `@SQ` line was written for the two, where NCBI writes two, in
// `SR` and in the default mode, for own and found references alike. The pair collides only under
// that hash: `HandleSet`'s key (`hash_handle_bytes`, FxHash: c5c2e14383e4dd04 and
// dfc88f73b76e09b2) tells the two apart, so here they take the path of two keys;
// `relation_tests.rs`'s `a_handle_set_tells_two_handles_of_one_key_apart` gives handles one key
// and runs the byte comparison.
#[test]
fn the_sq_lines_tell_two_handles_apart_whatever_their_hash() {
    let (a, b) = (
        db_id("lcl|xb87e347fc8958b44"),
        db_id("lcl|x1feb09a6ab8e7be3"),
    );
    let (lengths, _) = sr_lengths(&[vec![
        reference(10, SeqId::Db(&a), SamKey::Own(0)),
        reference(20, SeqId::Db(&b), SamKey::Own(1)),
    ]]);
    assert_eq!(lengths, [10, 20]);
    let found = |bioseq| SamKey::Found {
        bioseq,
        own_number: None,
    };
    let (lengths, _) = sr_lengths(&[
        vec![reference(10, SeqId::Db(&a), found(1))],
        vec![reference(20, SeqId::Db(&b), found(2))],
        vec![reference(30, SeqId::Db(&a), SamKey::Own(3))],
    ]);
    assert_eq!(lengths, [10, 20]);

    let ops = [GapEditOp::Sub(10)];
    let hsps = [hsp((0, 10), (0, 10), 1, 10, &ops)];
    let subjects = [subject_seq(0, "Subject_1")];
    let mut document = SamDocument::new(SamSpec::default(), crate::wording::LOSAT_VERSION, None);
    for (index, id) in [&a, &b, &a].into_iter().enumerate() {
        let query = SamSequence {
            record: SamId::Query(QueryRecord {
                id: SeqId::Db(id),
                searched_length: 60,
                offset: 0,
            }),
            key: SamKey::Own(index as u64),
            index,
            length: 60,
        };
        document
            .query(&run_record(), &query, &subjects, &hsps, &mut NoLetters)
            .unwrap();
    }
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    let sq: Vec<&str> = text.lines().filter(|l| l.starts_with("@SQ")).collect();
    assert_eq!(
        sq,
        [
            "@SQ\tSN:xb87e347fc8958b44\tLN:60",
            "@SQ\tSN:x1feb09a6ab8e7be3\tLN:60",
        ]
    );
    assert_eq!(text.lines().filter(|l| !l.starts_with('@')).count(), 3);
}

// Decision XT-X7-2b-15: an `SR` run with generated local or ordinal ids allocates no handle set.
#[test]
fn an_ordinary_sr_run_allocates_no_handles() {
    let (lengths, document) = sr_lengths(&[
        vec![subject_seq(0, "Subject_1"), subject_seq(1, "Subject_2")],
        vec![subject_seq(1, "Subject_2")],
    ]);
    assert_eq!(lengths, [100, 100]);
    assert_eq!(document.listed.seen_handles.capacity(), 0);
    assert_eq!(document.listed.call_bioseqs.capacity(), 0);
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:445-452
// `CSAM_Headers::AddSequence` deduplicates `@SQ` lines across the run by `CSeq_id_Handle`:
// two queries with distinct keys whose parsed Seq-ids resolve to the same handle (including
// ASCII case differences in local ids and packed GenBank/EMBL accessions) produce one `@SQ` line
// and keep every alignment record. A `Textseq-id` with neither accession nor name (`Ok(None)`)
// gets a fresh handle per call in NCBI (`seq_id_tree.cpp:1187-1198`) and is not deduplicated;
// a `giim` id (`Err(TreeHandle::Giim)`) passes through by `reference.key`.
#[test]
fn the_sq_lines_deduplicate_parsed_ids_by_seq_id_handle() {
    use crate::seqid::model::{GiimportId, ObjectId, ParsedSeqId, TextseqId};

    let ops = [GapEditOp::Sub(10)];
    let hsps = [hsp((0, 10), (0, 10), 1, 10, &ops)];
    let subjects = [subject_seq(0, "Subject_1")];
    let id_u1 = ParsedSeqId::Local(ObjectId::Str(b"u1".to_vec()));
    let id_u2 = ParsedSeqId::Local(ObjectId::Str(b"u2".to_vec()));
    let id_u1_upper = ParsedSeqId::Local(ObjectId::Str(b"U1".to_vec()));
    let id_gb = ParsedSeqId::Genbank(TextseqId {
        accession: Some(b"AF000001".to_vec()),
        version: Some(1),
        ..Default::default()
    });
    let id_emb = ParsedSeqId::Embl(TextseqId {
        accession: Some(b"af000001".to_vec()),
        version: Some(1),
        ..Default::default()
    });
    let id_empty_text = ParsedSeqId::Genbank(TextseqId::default());
    let id_giim = ParsedSeqId::Giim(GiimportId {
        id: 7,
        db: None,
        release: None,
    });
    let mut document = SamDocument::new(SamSpec::default(), crate::wording::LOSAT_VERSION, None);
    for (index, id) in [
        (0, &id_u1),
        (1, &id_u2),
        (2, &id_u1_upper),
        (3, &id_gb),
        (4, &id_emb),
        (5, &id_empty_text),
        (6, &id_empty_text),
        (7, &id_giim),
    ] {
        let query = SamSequence {
            record: SamId::Query(QueryRecord {
                id: SeqId::Db(id),
                searched_length: 60,
                offset: 0,
            }),
            key: SamKey::Own(index as u64),
            index,
            length: 60,
        };
        document
            .query(&run_record(), &query, &subjects, &hsps, &mut NoLetters)
            .unwrap();
    }
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    let sq: Vec<&str> = text.lines().filter(|l| l.starts_with("@SQ")).collect();
    assert_eq!(
        sq,
        [
            "@SQ\tSN:u1\tLN:60",
            "@SQ\tSN:u2\tLN:60",
            "@SQ\tSN:AF000001.1\tLN:60",
            "@SQ\tSN:\tLN:60",
            "@SQ\tSN:\tLN:60",
            "@SQ\tSN:7\tLN:60",
        ]
    );
    assert_eq!(text.lines().filter(|l| !l.starts_with('@')).count(), 8);
}

/// The document of `query_aligns` of one query (`Query_1`, 60 letters) and one subject
/// (`Subject_1`, 100 letters), and whether the records were added.
fn archive_document(
    spec: SamSpec,
    query: SamSequence<'_>,
    subject: SamSequence<'_>,
    aligns: &[SamAlign<'_>],
    letters: &mut dyn SamLetters,
) -> (String, bool) {
    let mut document = SamDocument::new(spec, "2.17.0+", None);
    let added = document
        .query_aligns(&query, &[subject], aligns, letters)
        .unwrap();
    let mut out = Vec::new();
    document.finish(&mut out).unwrap();
    (String::from_utf8(out).unwrap(), added)
}

/// The scores of `hsp` as a BLAST archive's Seq-align lists them.
fn archive_scores() -> SamScores {
    SamScores {
        score: Some(40),
        evalue: Some(2.5e-7),
        bit_score: Some(75.8),
        num_ident: None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-82
// `blast_formatter -outfmt 17` formats the Seq-aligns that the search wrote: the Dense-seg of a
// search's HSP, read back from the archive, gives the search's record.
#[test]
fn an_archive_dense_seg_gives_the_search_s_record() {
    let ops = [
        GapEditOp::Sub(10),
        GapEditOp::Ins(3),
        GapEditOp::Sub(20),
        GapEditOp::Del(2),
        GapEditOp::Sub(5),
    ];
    let searched = document(
        SamSpec::default(),
        None,
        hsp((4, 42), (20, 57), 1, 30, &ops),
        &mut NoLetters,
    );
    let dense_seg = PairDenseg::new(
        &[4, 20, 14, -1, 17, 30, -1, 50, 37, 52],
        [10, 3, 20, 2, 5],
        [Strand::Plus, Strand::Plus],
        [1, 1],
    );
    let align = SamAlign {
        subject: 0,
        dense_seg: &dense_seg,
        scores: SamScores {
            num_ident: Some(30),
            ..archive_scores()
        },
        sort_evalue: Some(2.5e-7),
    };
    let (text, added) = archive_document(
        SamSpec::default(),
        query_seq(0, "Query_1"),
        subject_seq(0, "Subject_1"),
        &[align],
        &mut NoLetters,
    );
    assert!(added);
    assert_eq!(text, searched);
}

// A minus-strand HSP's Dense-seg holds the query row on the plus strand and the subject row on
// the minus strand (the search's `a_minus_hsp_is_reversed_and_complemented`).
#[test]
fn an_archive_dense_seg_on_the_minus_strand_is_a_reverse_record() {
    let ops = [GapEditOp::Sub(12)];
    let searched = document(
        SamSpec::parse("SQ"),
        None,
        hsp((8, 20), (30, 42), -1, 12, &ops),
        &mut Fixed,
    );
    let dense_seg = PairDenseg::new(&[40, 30], [12], [Strand::Plus, Strand::Minus], [1, 1]);
    let align = SamAlign {
        subject: 0,
        dense_seg: &dense_seg,
        scores: SamScores {
            num_ident: Some(12),
            ..archive_scores()
        },
        sort_evalue: Some(2.5e-7),
    };
    let (text, _) = archive_document(
        SamSpec::parse("SQ"),
        query_seq(0, "Query_1"),
        subject_seq(0, "Subject_1"),
        &[align],
        &mut Fixed,
    );
    assert_eq!(text, searched);
    let fields: Vec<&str> = text.lines().nth(3).unwrap().split('\t').collect();
    assert_eq!((fields[1], fields[5]), ("16", "58H12M30H"));
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:247-279
// Each tag only where the Seq-align's scores have it (`GetIntScore`, `GetFloatScore`); NM always.
#[test]
fn an_archive_record_writes_the_scores_that_its_seq_align_has() {
    let dense_seg = PairDenseg::new(&[0, 0], [10], [Strand::Plus, Strand::Plus], [1, 1]);
    let align = SamAlign {
        subject: 0,
        dense_seg: &dense_seg,
        scores: SamScores {
            evalue: Some(1e-3),
            ..SamScores::default()
        },
        sort_evalue: None,
    };
    let (text, added) = archive_document(
        SamSpec::default(),
        query_seq(0, "Query_1"),
        subject_seq(0, "Subject_1"),
        &[align],
        &mut NoLetters,
    );
    assert!(added);
    let fields: Vec<&str> = text.lines().nth(3).unwrap().split('\t').collect();
    assert_eq!(&fields[11..], ["EV:f:0.001", "NM:i:0"]);
}

/// Subject 1 (`Throws`) whose Bioseq handle throws; the others load.
struct SecondThrows;

impl SamLetters for SecondThrows {
    fn letters(&mut self, _: SamRow, _: usize, _: usize, _: usize, _: &mut Vec<u8>) -> Result<()> {
        Ok(())
    }

    fn handle_throws(&mut self, index: usize) -> Option<anyhow::Error> {
        (index == 1).then(|| anyhow::anyhow!("handle"))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-142, 179-211
// A subject whose Bioseq handle throws ends the query at its first record in the formatter's
// order (sorted in the default mode, the Seq-aligns' with `SR`): the records before it stay, and
// it is not listed in `@SQ` where it is the reference; the query is, also with no record.
#[test]
fn a_subject_whose_handle_throws_ends_the_query_at_its_record_in_order() {
    let at = |start: i64| PairDenseg::new(&[start, 0], [10], [Strand::Plus, Strand::Plus], [1, 1]);
    let (first, second, third) = (at(0), at(10), at(20));
    let run = |spec: &str, aligns: &[(usize, &PairDenseg)]| {
        let aligns: Vec<SamAlign<'_>> = aligns
            .iter()
            .map(|&(subject, dense_seg)| SamAlign {
                subject,
                dense_seg,
                scores: archive_scores(),
                sort_evalue: Some(2.5e-7),
            })
            .collect();
        let mut document = SamDocument::new(SamSpec::parse(spec), "2.17.0+", None);
        let error = document
            .query_aligns(
                &query_seq(0, "Query_1"),
                &[subject_seq(0, "Loads"), subject_seq(1, "Throws")],
                &aligns,
                &mut SecondThrows,
            )
            .unwrap_err();
        assert_eq!(error.to_string(), "handle");
        let mut out = Vec::new();
        document.finish(&mut out).unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with("@HD") && !line.starts_with("@PG"))
            .map(|line| line.split('\t').take(4).collect::<Vec<_>>().join(" "))
            .collect::<Vec<_>>()
    };
    let aligns = [(0, &third), (1, &second), (0, &first)];
    // Sorted: `first`, then the throw at `second`; `third` is not reached.
    assert_eq!(
        run("", &aligns),
        ["@SQ SN:Query_1 LN:60", "Loads 0 Query_1 1"]
    );
    // As the Seq-aligns come: `third`, then the throw; the subject that throws is not listed.
    assert_eq!(
        run("SR", &aligns),
        ["@SQ SN:Loads LN:100", "Query_1 0 Loads 1"]
    );
    // The first record throws: the query alone is listed, or nothing is written.
    assert_eq!(run("", &aligns[1..2]), ["@SQ SN:Query_1 LN:60"]);
    assert_eq!(run("SR", &aligns[1..2]), Vec::<String>::new());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
// The default mode's sort reads the e-values (`GetAlnScores`) of two records of the same start;
// where one of them has none NCBI's comparator throws: nothing is added (`Ok(false)`). Records
// of other starts are sorted by start without reading them.
#[test]
fn the_archive_sort_reads_the_evalues_of_records_of_one_start_only() {
    let dense_segs = [[30, 0], [0, 0], [0, 50]]
        .map(|starts| PairDenseg::new(&starts, [10], [Strand::Plus, Strand::Plus], [1, 1]));
    let aligns = |unread: usize| -> Vec<SamAlign<'_>> {
        dense_segs
            .iter()
            .enumerate()
            .map(|(at, dense_seg)| SamAlign {
                subject: 0,
                dense_seg,
                scores: archive_scores(),
                sort_evalue: (at != unread).then_some(1e-5 * (3 - at) as f64),
            })
            .collect()
    };
    let positions = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| line.split('\t').nth(3).unwrap().to_string())
            .collect()
    };
    // The first record's start (30) is its own: its e-value is not read.
    let (text, added) = archive_document(
        SamSpec::default(),
        query_seq(0, "Query_1"),
        subject_seq(0, "Subject_1"),
        &aligns(0),
        &mut NoLetters,
    );
    assert!(added);
    assert_eq!(positions(&text), ["1", "1", "31"]);
    // The second shares its start with the third.
    let (text, added) = archive_document(
        SamSpec::default(),
        query_seq(0, "Query_1"),
        subject_seq(0, "Subject_1"),
        &aligns(1),
        &mut NoLetters,
    );
    assert!(!added);
    assert!(text.is_empty());
    // With the subjects as the references (SR) nothing is sorted.
    let (text, added) = archive_document(
        SamSpec::parse("SR"),
        query_seq(0, "Query_1"),
        subject_seq(0, "Subject_1"),
        &aligns(1),
        &mut NoLetters,
    );
    assert!(added);
    assert_eq!(positions(&text), ["1", "1", "51"]);
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:183-186, :208-221
// A length is a `TSeqPos`: `@SQ LN` and the clips are written unsigned past 2^31.
#[test]
fn lengths_past_2_31_are_written_unsigned() {
    let query = SamSequence {
        length: 3_000_000_000,
        ..query_seq(0, "Query_1")
    };
    let subject = SamSequence {
        length: 4_000_000_000,
        ..subject_seq(0, "Subject_1")
    };
    let dense_seg = PairDenseg::new(&[4, 20], [37], [Strand::Plus, Strand::Plus], [1, 1]);
    let align = SamAlign {
        subject: 0,
        dense_seg: &dense_seg,
        scores: archive_scores(),
        sort_evalue: Some(2.5e-7),
    };
    let (text, _) = archive_document(SamSpec::default(), query, subject, &[align], &mut NoLetters);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[1], "@SQ\tSN:Query_1\tLN:3000000000");
    assert_eq!(lines[3].split('\t').nth(5), Some("20H37M3999999943H"));
}

// Line RG-XT item X7-6 (step 2): a `-subject` record that no scope finds as a query is named and
// keyed as before (`fasta_sam_id`, its own reference by its subject index); one whose Seq-align id
// the scope finds as a query is the found Bioseq's reference (`SamKey::Found`, as
// `database_reference` keys a database sequence), named by `GetAccVer` of its Seq-align id: an
// accession with a version is itself, the record's own SAM id (`own_number` its subject index);
// else the found Bioseq's accession with a version, which is not (no `own_number`).
// Under `-parse_deflines` a record with a generated id (`>` with no id, `lcl|Subject_1`) has it
// as a shown id and is found as the query of that id, named by that id (X7-6 F2 item 12b).
#[test]
fn a_found_subject_record_is_the_found_bioseqs_reference() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::subject("BLASTN", false, false).with_parse_deflines(true);
    let fasta: &[u8] = b">gb|AB000001.1| a\nACGTACGT\n>gb|AB000002| b\nACGTACGT\n";
    let records = read_all(
        &mut FastaInputSource::from_bytes(fasta, config),
        &mut |_| Ok(()),
    )
    .unwrap();
    let name = |id: SeqId<'_>| {
        let mut out = Vec::new();
        id.sam_name(&mut out);
        String::from_utf8(out).unwrap()
    };
    let query_ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        vec![db_id("gb|AB000002.3|")],
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    let found = crate::report::shown_bioseq::FoundBioseq::of_query(
        crate::report::query_bioseq::QueryRecordRef {
            believed: Some(&query_ids),
            local_id: "Query_1",
            title: b"q",
            length: 8,
            letters: b"ACGTACGT",
            source: None,
        },
        false,
    )
    .expect("a query Bioseq");
    let address = std::ptr::from_ref(&found) as usize;

    // No find: today's name and key.
    let plain = crate::blastinput::fasta_reader::FastaRecord::new("Subject_4", b"d", b"ACGT");
    let (id, key) = record_reference(&plain, None, 3);
    assert_eq!(
        (name(id), id),
        ("Subject_4".to_string(), fasta_sam_id(&plain))
    );
    assert!(matches!(key, SamKey::Own(3)));
    for (s_idx, record) in records.iter().enumerate() {
        let (id, key) = record_reference(record, None, s_idx);
        assert_eq!(id, fasta_sam_id(record));
        assert!(matches!(key, SamKey::Own(own) if own == s_idx as u64));
    }
    // A record read without `-parse_deflines` (no shown ids) keeps its own name and key with a
    // find; no find reaches one in a run (only a record with ids is found).
    let (id, key) = record_reference(&plain, Some(&found), 3);
    assert_eq!(id, fasta_sam_id(&plain));
    assert!(matches!(key, SamKey::Own(3)));
    // Found by its generated id under `-parse_deflines` (`>` with no id, `lcl|Subject_1`, a shown
    // id): the query `Subject_1`'s Bioseq is its reference, named by that id, its own SAM id.
    let generated = read_all(
        &mut FastaInputSource::from_bytes(b">\nACGTACGT\n", config),
        &mut |_| Ok(()),
    )
    .unwrap();
    let queries = read_all(
        &mut FastaInputSource::from_bytes(
            b">Subject_1 a\nACGTACGTA\n",
            ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true),
        ),
        &mut |_| Ok(()),
    )
    .unwrap();
    assert!(generated[0].seq_loc_believed().is_some());
    let found_query = crate::report::shown_bioseq::FoundBioseq::of_query(
        crate::report::query_bioseq::QueryRecordRef::of(&queries[0]),
        false,
    )
    .expect("the found query's Bioseq");
    let generated_address = std::ptr::from_ref(&found_query) as usize;
    let (id, key) = record_reference(&generated[0], Some(&found_query), 0);
    assert_eq!(name(id), "Subject_1");
    assert_eq!(id, fasta_sam_id(&generated[0]));
    assert!(matches!(
        key,
        SamKey::Found { bioseq, own_number: Some(0) } if bioseq == generated_address
    ));

    // Found, by an accession with a version: its own id, the found Bioseq's reference.
    let (id, key) = record_reference(&records[0], Some(&found), 0);
    assert_eq!(name(id), "AB000001.1");
    assert_eq!(id, fasta_sam_id(&records[0]));
    assert!(matches!(
        key,
        SamKey::Found { bioseq, own_number: Some(0) } if bioseq == address
    ));
    // Found, by an accession without one: the found Bioseq's accession, not the record's own id.
    let (id, key) = record_reference(&records[1], Some(&found), 1);
    assert_eq!(name(id), "AB000002.3");
    assert_ne!(id, fasta_sam_id(&records[1]));
    assert!(matches!(
        key,
        SamKey::Found { bioseq, own_number: None } if bioseq == address
    ));
}
