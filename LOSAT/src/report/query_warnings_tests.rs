use crate::blastinput::fasta_reader::FastaRecord;

#[test]
fn messages_of_a_query_are_in_ncbis_sorted_order() {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1043-1054 sorts a query's messages (same error id and
    // severity, so by text) and removes repeats.
    let query = FastaRecord::new("Query_1", b"q1", b"OOO");
    let o = replaced_o_message(b"OOO").unwrap();
    let line = query_warning(
        "blastp",
        0,
        &query,
        &[o.clone(), INVALID_QUERY_MESSAGE.to_string(), o.clone()],
    );
    let text = String::from_utf8(line).unwrap();
    assert!(
        text.starts_with("Warning: [blastp] Query_1 q1: Could not calculate"),
        "{text}"
    );
    assert_eq!(text.matches("One or more O").count(), 1, "{text}");
}

use super::*;

// NCBI 2.17.0 (M4a-1b probes s19, s20; M4a-1c E): the list form of `GetSequenceProtein`'s errors.
#[test]
fn the_invalid_residues_error_lists_the_first_twenty_positions() {
    assert_eq!(invalid_residues_error(&[]), None);
    assert_eq!(
        invalid_residues_error(&[26]).unwrap(),
        "Warning: Invalid residues found at positions 26 "
    );
    let twenty: Vec<usize> = (0..20).collect();
    let listed = (0..20)
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    assert_eq!(
        invalid_residues_error(&twenty).unwrap(),
        format!("Warning: Invalid residues found at positions {listed} ")
    );
    let more: Vec<usize> = (0..22).collect();
    assert_eq!(
        invalid_residues_error(&more).unwrap(),
        format!("Warning: Invalid residues found at positions {listed},... (only first 20 shown) ")
    );
}

// Probes C31 and D01 of line DI-8: NCBI adds the empty-database message to the sorted
// messages of the set-up, though "Sequence ..." sorts after "Filtering ...".
#[test]
fn the_empty_database_message_comes_after_the_set_up_messages() {
    let messages = [
        EMPTY_DATABASE_MESSAGE.to_string(),
        "Sequence contains no data".to_string(),
        EMPTY_DATABASE_MESSAGE.to_string(),
    ];
    let query = FastaRecord::new("Query_2", b"empty", b"");
    assert_eq!(
        query_warning("blastp", 1, &query, &messages),
        b"Warning: [blastp] Query_2 empty: Sequence contains no data Filtering resulted in an empty database. \n"
    );
}

// NCBI 2.17.0 psiblast `-in_pssm` (the review of PS4a, S2 and N3; `PS/tmp/fix4a` probes
// s2.idO, n3.localid_O, n3.localneg_O, n3.localid_notitle_O): the label is the PSSM's Seq-id,
// whatever the query's place.
#[test]
fn a_pssm_querys_warning_starts_with_its_seq_id() {
    let o = replaced_o_message(b"MKVOAAOK").unwrap();
    let title = b"YP_009220601.1 TK-TMK, chimeric thymidine and thymidylate kinase";
    for (seq_id, title, shown) in [
        (
            &b"myq"[..],
            &title[..],
            &b"myq YP_009220601.1 TK-TMK.. "[..],
        ),
        (b"5", title, b"5 YP_009220601.1 TK-TMK, .. "),
        (b"-3", title, b"-3 YP_009220601.1 TK-TMK,.. "),
        (b"5", b"", b"5"),
    ] {
        let mut expected = b"Warning: [psiblast] ".to_vec();
        expected.extend_from_slice(shown);
        expected.extend_from_slice(b": ");
        expected.extend_from_slice(o.as_bytes());
        expected.extend_from_slice(b" \n");
        assert_eq!(
            query_warning_with_seq_id("psiblast", seq_id, title, std::slice::from_ref(&o)),
            expected
        );
    }
    assert!(query_warning_with_seq_id("psiblast", b"5", b"", &[]).is_empty());
}

// Query_1 + FASTA title is shortened after 35 bytes, then the invalid-Karlin
// warning keeps NCBI's trailing space and newline.
#[test]
fn invalid_query_warning_matches_ncbi_bytes() {
    let short = FastaRecord::new("Query_1", b"nohit_query", b"W");
    assert_eq!(
        invalid_query_warning("tblastn", 0, &short),
        b"Warning: [tblastn] Query_1 nohit_query: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options \n"
    );
    let long = FastaRecord::new("Query_2", b"long_header abcdefghijklmnopqrstuvwxyz", b"W");
    assert!(invalid_query_warning("blastn", 1, &long)
        .starts_with(b"Warning: [blastn] Query_2 long_header abcde.. : "));
}

// NCBI BLAST+ 2.17.0, the invalid-query warning of BLASTN for one query with each
// defline (inventory range RP, `scratch_RP/warn/iq_*_nuc_q.fa` and
// `warn/out/iq_*_blastn_6.err`): the query ID between `[blastn] ` and `: Could`.
#[test]
fn warning_query_ids_follow_the_ncbi_oracle() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let w = |count: usize| vec![b'w'; count];
    let long = [&b"id "[..], &w(100)].concat();
    let cjk = [&[b'a'; 23][..], b"\xe6\xbc\xa2", &[b'z'; 14]].concat();
    let z27 = vec![b'z'; 27];
    let z28 = vec![b'z'; 28];
    for (defline, shown) in [
        (&b"sid sdesc"[..], &b"Query_1 sid sdesc"[..]),
        (b"", b"Query_1"),
        (b"id \xc3\xa9 x", b"Query_1 id \xc3\xa9 x"),
        (b"id \xe9 x", b"Query_1 id \xe9 x"),
        (b"id\tx", b"Query_1 id"),
        (&long, b"Query_1 id wwwwwwwwwwwwww.. "),
        (&cjk, b"Query_1 aaaaaaaaaaaaaaaaa.. "),
        (b"id x\xff", b"Query_1 id x\xff"),
        (&z27, b"Query_1 zzzzzzzzzzzzzzzzzzzzzzzzzzz"),
        (&z28, b"Query_1 zzzzzzzzzzzzzzzzz.. "),
    ] {
        let bytes = [&b">"[..], defline, b"\nACGTACGT\n"].concat();
        let mut source =
            FastaInputSource::from_bytes(&bytes, ReaderConfig::query("BLASTN", false, false));
        let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
        assert_eq!(
            warning_query_id(records[0].local_id.as_bytes(), &records[0].title),
            shown,
            "{defline:?}"
        );
    }
}

/// The report (`R:`) and the warnings' texts in the order written.
#[derive(Clone, Default)]
struct Log(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl Write for Log {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl crate::report::ostream::ReportWrite for Log {}

#[test]
fn the_texts_of_the_reads_follow_the_report_up_to_each_read() {
    let reads: Vec<QueryReads> = vec![
        vec![
            SubjectRead::of_text(5, b"A\n"),
            SubjectRead::of_text(7, b"B\n"),
            SubjectRead::of_text(8, b"C\n"),
        ],
        vec![SubjectRead::of_text(3, b"D\n")],
        vec![SubjectRead::of_text(4, b"E\n")],
    ];
    let before: Vec<Posts> = [b"W0\n", b"W1\n", b"W2\n"]
        .map(|lines| Posts::of_lines(lines.to_vec()))
        .into();
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings = QueryWarnings::of_posts(&before, None, &mut sink).with_subject_reads(&reads);
    assert!(warnings.reads_with_texts(0) && !warnings.reads_with_texts(3));
    warnings.before_query(0, &mut report).unwrap();
    // A subject without a text writes nothing; a read writes the texts up to its own.
    warnings.subject_read(0, 9, &mut report).unwrap();
    report.write_all(b"R1\n").unwrap();
    warnings.subject_read(0, 7, &mut report).unwrap();
    report.write_all(b"R2\n").unwrap();
    // Read before: nothing again.
    warnings.subject_read(0, 5, &mut report).unwrap();
    warnings.subject_read(0, 7, &mut report).unwrap();
    // C is never read: it comes after query 0's report, before query 1's warnings.
    warnings.before_query(1, &mut report).unwrap();
    report.write_all(b"R3\n").unwrap();
    warnings.subject_read(1, 3, &mut report).unwrap();
    // Query 2's text, never read, comes after the last report.
    warnings.before_query(2, &mut report).unwrap();
    warnings.after_last_query(3, &mut report).unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "W0\nR1\nA\nB\nR2\nC\nW1\nR3\nD\nW2\nE\n");
}

#[test]
fn a_phi_batch_posts_its_queries_once_and_its_reports_read_its_query_with_letters() {
    // PHI-BLAST: a batch of query 0 (no letters) and query 1 (letters, searched), whose reports
    // are numbered as results from 0; query 2 is the next batch's.
    let reads: Vec<QueryReads> = vec![
        vec![],
        vec![
            SubjectRead::of_text(5, b"A\n"),
            SubjectRead::of_text(7, b"B\n"),
        ],
        vec![SubjectRead::of_text(3, b"C\n")],
    ];
    let before: Vec<Posts> = [b"W0\n", b"W1\n", b"W2\n"]
        .map(|lines| Posts::of_lines(lines.to_vec()))
        .into();
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings =
        Some(QueryWarnings::of_posts(&before, None, &mut sink).with_subject_reads(&reads));
    {
        let mut batch = QueryWarnings::phi_batch(warnings.as_mut(), 0..2, 1, &mut report)
            .unwrap()
            .unwrap();
        // The writers' places of a query's posts place nothing in the batch.
        batch.before_query(0, &mut report).unwrap();
        assert!(batch.reads_with_texts(0) && batch.reads_with_texts(1));
        report.write_all(b"R0\n").unwrap();
        batch.subject_read(0, 7, &mut report).unwrap();
        report.write_all(b"R1\n").unwrap();
        // The second result reads what the first read: nothing again.
        batch.before_query(1, &mut report).unwrap();
        batch.subject_read(1, 7, &mut report).unwrap();
        batch.after_last_query(2, &mut report).unwrap();
    }
    // After the batch, each query's posts and reads are its own again.
    let next = warnings.as_mut().unwrap();
    assert!(!next.reads_with_texts(0));
    next.before_query(2, &mut report).unwrap();
    report.write_all(b"R2\n").unwrap();
    next.subject_read(2, 3, &mut report).unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "W0\nW1\nR0\nA\nB\nR1\nW2\nR2\nC\n");
}

#[test]
fn the_posts_of_a_hit_follow_the_report_up_to_the_place_of_its_load() {
    // XML2 and JSON: every `Hit` loads its subject at the report's start, after outfmt 15's
    // separator; the report written before is flushed first (LOSAT's buffer before the stream,
    // `ReportChunks`).
    let log = Log::default();
    let mut report = crate::report::ostream::ReportChunks::new(log.clone());
    let mut sink = log.clone();
    report.write_all(b"{0}\n").unwrap();
    let mut posts = HitPosts::new(false);
    posts
        .mark(2, 1, None, |texts| texts.write_all(b"T1\n"))
        .unwrap();
    posts.mark(2, 2, None, |_| Ok(())).unwrap();
    posts
        .mark(2, 3, None, |texts| texts.write_all(b"T3\n"))
        .unwrap();
    posts
        .write(
            b",\n{1}\n",
            &mut report,
            &mut sink,
            |_, _, _| Ok(()),
            &mut crate::report::ostream::CursorCarry::default(),
            true,
        )
        .unwrap();
    report.flush().unwrap();
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "{0}\n,\nT1\nT3\n{1}\n");
    // BLAST XML: each `Hit` loads its subject at its own start; a query whose model's reads
    // write texts marks every `Hit`, and a `Hit`'s read comes before the texts made there.
    let reads: Vec<QueryReads> = vec![vec![SubjectRead::of_text(5, b"A\n")]];
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut sink).with_subject_reads(&reads);
    let mut posts = HitPosts::new(warnings.reads_with_texts(0));
    posts
        .mark(0, 5, None, |texts| texts.write_all(b"P5\n"))
        .unwrap();
    posts
        .mark(4, 6, None, |texts| texts.write_all(b"P6\n"))
        .unwrap();
    write_hit_posts(b"<H5><H6>", &posts, 0, &mut report, Some(&mut warnings)).unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "A\nP5\n<H5>P6\n<H6>");
    // Without warnings, texts that would be lost are LOSAT's internal error; marks alone
    // write the report.
    let mut alone = Vec::new();
    let lost = write_hit_posts(b"<H5><H6>", &posts, 0, &mut alone, None).unwrap_err();
    assert!(
        lost.to_string().starts_with("LOSAT internal error"),
        "{lost}"
    );
    let mut marks = HitPosts::new(true);
    marks.mark(0, 5, None, |_| Ok(())).unwrap();
    let mut alone = Vec::new();
    write_hit_posts(b"<H5><H6>", &marks, 0, &mut alone, None).unwrap();
    assert_eq!(alone, b"<H5><H6>");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:360-388
// RG-KB 9b-2 (probe `K/kb/i9b2/probe`, `blastp.base.f5`): a `Hit` that loads its subject posts the
// formatter's read of its definition line (`TitleDecodes`, by the writer's key) after the load's
// text and before the writer's texts there (the lookups of its taxids); a `Hit` whose lookup
// throws reads nothing.
#[test]
fn a_hits_title_read_posts_after_its_load_and_before_its_lookups() {
    let reads: Vec<QueryReads> = vec![vec![SubjectRead::of_text(5, b"A\n")]];
    let mut decodes = TitleDecodes::default();
    let ((p5, t5), (p7, t7)) = (title_posts(&["T5"]), title_posts(&["T7"]));
    decodes.insert(5, p5);
    decodes.insert(7, p7);
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut sink)
        .with_subject_reads(&reads)
        .with_title_decodes(Some(&decodes));
    assert!(warnings.reads_titles());
    let titles = warnings.title_decodes();
    let exception =
        crate::report::db_subject::LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO)
            .exception()
            .unwrap();
    let hit = |throws: bool| crate::report::blast_xml::XmlHit {
        id: b"gnl|BL_ORD_ID|5",
        title: b"t",
        accession: b"5",
        len: 10,
        taxid: 0,
        taxonomy: crate::report::blast_xml::records::UNNAMED,
        descriptions: &[],
        defline_thrown: false,
        unloaded: false,
        lookup_throws: throws.then_some(&exception),
    };
    let mut posts = HitPosts::new(false);
    posts
        .hit(0, &hit(false), 5, titles, |texts| texts.write_all(b"P5\n"))
        .unwrap();
    posts.hit(4, &hit(false), 6, titles, |_| Ok(())).unwrap();
    posts
        .hit(8, &hit(true), 7, titles, |_| {
            unreachable!("no text at a throwing Hit")
        })
        .unwrap();
    posts.hit(12, &hit(false), 7, titles, |_| Ok(())).unwrap();
    write_hit_posts(
        b"<H5><H6><H7><H7>",
        &posts,
        0,
        &mut report,
        Some(&mut warnings),
    )
    .unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, format!("A\n{t5}P5\n<H5><H6><H7>{t7}<H7>"));
}

// Line RL4 item xml-hitposts-stream (review 2 of #2056, finding N1): the marks of a query's `Hit`s
// hold no text of their reads' posts, which a long title with k bytes that NCBI replaces makes k
// of, each as long as the title; each is made where it is written, one at a time and in its own
// write, as the other formats write a read's posts (`TitleDecodes::write_read`) and as NCBI posts
// each (objistr.cpp:1884). The writer's own texts stay where it made them.
#[test]
fn a_hits_title_posts_are_made_one_at_a_time_where_they_are_written() {
    use crate::report::serial::encoder::{ReplacedChar, ReplacedPosts, StreamPosition};
    let title: std::sync::Arc<[u8]> = std::sync::Arc::from(&[b'a'; 4096][..]);
    let posts = ReplacedPosts::new(
        "blastn",
        (20..28)
            .map(|byte| ReplacedChar {
                trace: "Blast-def-line-set.E.title".to_string(),
                byte: 0xE9,
                position: StreamPosition::Byte(byte),
                string: title.clone(),
                fixed: 0,
            })
            .collect(),
    );
    let texts: Vec<Vec<u8>> = posts.texts().collect();
    assert!(texts.iter().all(|text| text.len() > 4096));
    let mut decodes = TitleDecodes::default();
    decodes.insert(3, posts);
    let hit = crate::report::blast_xml::XmlHit {
        id: b"gnl|BL_ORD_ID|3",
        title: b"t",
        accession: b"3",
        len: 10,
        taxid: 0,
        taxonomy: crate::report::blast_xml::records::UNNAMED,
        descriptions: &[],
        defline_thrown: false,
        unloaded: false,
        lookup_throws: None,
    };
    let mut marks = HitPosts::new(false);
    marks.hit(0, &hit, 3, Some(&decodes), |_| Ok(())).unwrap();
    marks
        .hit(4, &hit, 4, Some(&decodes), |texts| texts.write_all(b"L4\n"))
        .unwrap();
    marks.hit(8, &hit, 5, Some(&decodes), |_| Ok(())).unwrap();
    assert_eq!(
        marks.texts, b"L4\n",
        "the marks hold no text of a read's posts"
    );
    /// Each write that the diagnostics take.
    #[derive(Default)]
    struct Writes(Vec<Vec<u8>>);
    impl Write for Writes {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0.push(bytes.to_vec());
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let (mut report, mut sink) = (Vec::new(), Writes::default());
    write_posts_to(b"<H3><H4><H5>", &marks, 0, &mut report, &mut sink, None).unwrap();
    assert_eq!(report, b"<H3><H4><H5>");
    let mut want = texts;
    want.push(b"L4\n".to_vec());
    assert_eq!(sink.0, want, "one write for each text, in order");
}

/// A JSON report that raised an exception its report function catches (line DBID pfoff-1: the
/// `Hit` of a subject whose lookup throws): the separator before it stays, the texts of the
/// loads of the `Hit`s before it come after it, the read of the subject that throws and those
/// after it are not written (`cut`: NCBI loads none of them), and the exception's post comes
/// last (blastp 2.17.0, outfmt 15 of `pP pU`, `R/mixdb2/review1/out/ncbi/bp.lim1.U2.15`).
#[test]
fn the_post_of_a_caught_exception_follows_the_loads_before_it() {
    let reads: Vec<QueryReads> = vec![vec![
        SubjectRead::of_text(1, b"R1\n"),
        SubjectRead::of_text(2, b"R2\n"),
    ]];
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut sink).with_subject_reads(&reads);
    let mut posts = HitPosts::new(warnings.reads_with_texts(0));
    posts
        .mark(2, 1, None, |texts| texts.write_all(b"T1\n"))
        .unwrap();
    posts.document(crate::report::blast_xml::DocumentPosts {
        cut: true,
        ..Default::default()
    });
    posts.caught(b"Error: [blastp] E\n".to_vec());
    write_hit_posts(b",\n", &posts, 0, &mut report, Some(&mut warnings)).unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, ",\nR1\nT1\nError: [blastp] E\n");
    // Without warnings the post would be lost: LOSAT's internal error.
    let mut alone = HitPosts::new(false);
    alone.caught(b"Error: [blastp] E\n".to_vec());
    assert!(write_hit_posts(b"", &alone, 0, &mut Vec::new(), None).is_err());
}

/// Document posts that came out of the report's order (a `Hit`'s post added before the writer's
/// post of the query's head, item O-4 of line RG-F3) are written at their places, each once, and
/// posts at one place keep the order they came in.
#[test]
fn document_posts_are_written_in_the_report_s_order() {
    use crate::report::blast_xml::writer::DocumentPost;
    let post = |at: usize, text: &[u8]| crate::report::blast_xml::DocumentPosts {
        posts: vec![DocumentPost {
            at,
            text: text.to_vec(),
            cerr: false,
        }],
        ..Default::default()
    };
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut sink);
    let mut posts = HitPosts::new(false);
    posts.document(post(5, b"H\n"));
    posts.document(post(5, b"T\n"));
    posts.document(post(2, b"Q\n"));
    write_hit_posts(b"abcdefgh", &posts, 0, &mut report, Some(&mut warnings)).unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "abQ\ncdeH\nT\nfgh");
}

/// A read with what its load looks up (`ReadLoad`), the run's texts `texts`.
fn loaded(
    texts: &std::sync::Arc<LoadTexts>,
    subject: u32,
    text: &[u8],
    (volume, offset, opening): (u32, bool, usize),
) -> SubjectRead {
    SubjectRead {
        subject,
        text: text.to_vec(),
        load: Some(ReadLoad {
            texts: std::sync::Arc::clone(texts),
            volume,
            looks_up: true,
            offset,
            lead: 0,
            opening,
            scope_utf8: false,
            cut_refusal: None,
        }),
    }
}

/// A BLAST XML report that made no `Hit` after its last mark (`DocumentPosts::cut`: its
/// `Iteration` or a `Hit` threw) loads none of its later subjects: the texts of their loads go
/// to NCBI's next load that makes the same ask, of whichever subject (NCBI 2.17.0, review 1 of
/// K4h M2, `q3w.faa` with `PRE_FETCH_SEQS_LIMIT=1`: the offset error at query 3's `Hit`, not
/// after query 2's post; agent3 probes m2.*): the texts of opening at the next load that looks
/// a taxid up, a volume's offset error at its next load that looks that taxid up. A text that
/// no later load asks for is never written, and a run that NCBI's XML stream ends writes no
/// text after its posts.
#[test]
fn a_cut_report_leaves_its_texts_to_the_next_load_that_asks() {
    let texts = std::sync::Arc::new(LoadTexts::default());
    // Query 0 reads 5 (the run's first ask: the texts of opening, then volume 0's offset
    // error) and 6 (volume 1's offset error); query 1 reads 9 (volume 1, the offset taxid)
    // and 6 again; query 2 reads 7 (volume 0, another taxid).
    let reads: Vec<QueryReads> = vec![
        vec![
            loaded(&texts, 5, b"O\nE0\n", (0, true, 2)),
            loaded(&texts, 6, b"E1\n", (1, true, 0)),
        ],
        vec![
            loaded(&texts, 9, b"", (1, true, 0)),
            loaded(&texts, 6, b"", (1, true, 0)),
        ],
        vec![loaded(&texts, 7, b"", (0, false, 0))],
    ];
    // Query 0 reads 5, then a `Hit` throws: 6's offset error goes to 9's load.
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut cursor = ReadCursor::new(&reads).unwrap();
    cursor.subject_read(0, 5, &mut report, &mut sink).unwrap();
    cursor.cut(0, &mut report, &mut sink).unwrap();
    cursor.before_query(1, &mut report, &mut sink).unwrap();
    assert!(cursor.has_texts(1));
    report.write_all(b"<Q1>").unwrap();
    cursor.subject_read(1, 9, &mut report, &mut sink).unwrap();
    cursor.subject_read(1, 6, &mut report, &mut sink).unwrap();
    report.write_all(b"<H6>").unwrap();
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "O\nE0\n<Q1>E1\n<H6>");
    // Query 0's `Iteration` throws: its texts of opening and volume 1's offset error go to 9's
    // load, volume 0's offset error waits for a load that looks its taxid up (7 does not).
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut cursor = ReadCursor::new(&reads).unwrap();
    cursor.cut(0, &mut report, &mut sink).unwrap();
    report.write_all(b"<Q1>").unwrap();
    cursor.subject_read(1, 9, &mut report, &mut sink).unwrap();
    cursor.before_query(2, &mut report, &mut sink).unwrap();
    cursor.subject_read(2, 7, &mut report, &mut sink).unwrap();
    assert!(cursor.unwritten().is_empty());
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, "<Q1>O\nE1\n");
    // A batch modelled after that report: its first read of volume 0 that looks the taxid up
    // makes volume 0's ask, whose text then counts as its own (cut again, it moves again).
    let mut load = reads[0][0].load.clone().unwrap();
    load.opening = 0;
    assert_eq!(load.place(b"X\n".to_vec()), b"X\nE0\n");
    assert_eq!(load.opening, 0);
    load.left_out(b"X\nE0\n").unwrap();
    let next = loaded(&texts, 8, b"", (0, true, 0));
    assert_eq!(next.placed(), b"X\nE0\n");
    texts.clear();
    // The end of the run: nothing after it.
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut cursor = ReadCursor::new(&reads).unwrap();
    cursor.cut(0, &mut report, &mut sink).unwrap();
    cursor.end_run();
    cursor.subject_read(1, 9, &mut report, &mut sink).unwrap();
    cursor.before_query(2, &mut report, &mut sink).unwrap();
    assert!(cursor.unwritten().is_empty() && !cursor.has_texts(1));
    assert!(log.0.lock().unwrap().is_empty());
}

/// NCBI's posts of the bytes replaced in a batch's search strategy request follow the reader's
/// messages of the batch in its first query and come before the rest of its lines (NCBI
/// 2.17.0, probe RG K/k4b/probe2 `blastp_b3_f6`: the O warning of query 3 after the posts of
/// its batch); a batch without posts keeps its lines, and the posts are whole posts.
/// A batch whose prefetch is on, modelled before the report of a batch before it that the
/// stream cut (a program that models every batch before it writes): its loads' texts are made
/// where the posts are written (`Posts::loads`), after that report, so the texts that the cut
/// left go to the prefetch's loads that make their asks, in the order of the loads, after the
/// batch's reader messages and request posts (NCBI 2.17.0, agent4 m2 probe `*.qm.*.mix.f5`:
/// the offset error of query 2's prefetch after query 1's `Failed s_BlastXMLAddIteration`).
#[test]
fn a_prefetch_takes_the_texts_that_a_cut_report_before_it_left() {
    let texts = std::sync::Arc::new(LoadTexts::default());
    // Query 0's batch reads 5 (the texts of opening, then volume 0's offset error) one by one;
    // query 1's batch prefetches 6 (volume 1, its offset error) and 7 (volume 0, the offset
    // taxid), whose model gave 7 no text: 5 asked before it.
    let reads: Vec<QueryReads> = vec![vec![loaded(&texts, 5, b"O\nE0\n", (0, true, 2))]];
    let mut prefetch = Posts::new();
    prefetch.loads(vec![
        loaded(&texts, 6, b"E1\n", (1, true, 0)),
        loaded(&texts, 7, b"", (0, true, 0)),
    ]);
    let mut request = Posts::new();
    request.post(crate::report::diag_log::ERROR, b"P1\n".to_vec());
    let posts = query_posts(
        vec![Vec::new(), b"R1\nW1\n".to_vec()],
        vec![(1, request)],
        Vec::new(),
        vec![(1, prefetch)],
        false,
        |query| [0, 3][query],
        |_| 0,
        &[],
        None,
        None,
    );
    let log = Log::default();
    let mut report = log.clone();
    let mut sink = log.clone();
    let mut warnings = QueryWarnings::of_posts(&posts, None, &mut sink).with_subject_reads(&reads);
    warnings.before_query(0, &mut report).unwrap();
    // Query 0's report is cut before its read of 5.
    let (cursor, sink) = warnings.reads_and_sink();
    cursor.unwrap().cut(0, &mut report, sink).unwrap();
    warnings.before_query(1, &mut report).unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    // The opening at 6, the first load that looks a taxid up; volume 0's offset error at 7.
    assert_eq!(text, "R1\nP1\nO\nE1\nE0\nW1\n");
    // Without a cut, the model's texts.
    let texts = std::sync::Arc::new(LoadTexts::default());
    let mut prefetch = Posts::new();
    prefetch.loads(vec![
        loaded(&texts, 6, b"E1\n", (1, true, 0)),
        loaded(&texts, 7, b"", (0, true, 0)),
    ]);
    assert_eq!(prefetch.text(), b"E1\n");
    // A run whose lookups write no text keeps the prefetch's lines as they are.
    let mut plain = Posts::new();
    plain.loads(vec![SubjectRead::of_text(6, b"T\n")]);
    assert_eq!(plain, Posts::of_lines(b"T\n".to_vec()));
}

/// The ledger that `LoadTexts::left_before` models for a stopping batch's prefetch is the one
/// that the writers leave where they have written the reports and posts before it (review 5
/// of line DBID loadord, M1): a cut report's texts, less what the posts and reads after it take
/// (the opening at the first load that looks a taxid up, a volume's offset error at its next
/// load of that taxid); a load of the stop placed from it writes what one placed after the
/// writers writes.
#[test]
fn the_texts_left_before_a_batch_are_those_the_writers_leave() {
    // Query 0's report (cut) reads 5 (the texts of opening, volume 0's offset error) and 6
    // (volume 1's); query 1's batch prefetches 7 (volume 1, the offset taxid: it takes the
    // opening and volume 1's error); query 2's report reads 8 (volume 0, another taxid).
    let shapes = |texts: &std::sync::Arc<LoadTexts>| {
        let reads: Vec<QueryReads> = vec![
            vec![
                loaded(texts, 5, b"O\nE0\n", (0, true, 2)),
                loaded(texts, 6, b"E1\n", (1, true, 0)),
            ],
            Vec::new(),
            vec![loaded(texts, 8, b"", (0, false, 0))],
        ];
        let mut prefetch = Posts::new();
        prefetch.loads(vec![loaded(texts, 7, b"", (1, true, 0))]);
        (reads, prefetch)
    };
    let pending = |texts: &LoadTexts| {
        let pending = texts.pending.lock().unwrap();
        (pending.opening.clone(), pending.offsets.clone())
    };
    // The writers: query 0 cut, then query 1's posts, then query 2's report.
    let texts = std::sync::Arc::new(LoadTexts::default());
    let (reads, prefetch) = shapes(&texts);
    let posts = query_posts(
        vec![Vec::new(), Vec::new(), Vec::new()],
        Vec::new(),
        Vec::new(),
        vec![(1, prefetch.clone())],
        false,
        |_| 0,
        |_| 0,
        &[],
        None,
        None,
    );
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings = QueryWarnings::of_posts(&posts, None, &mut sink).with_subject_reads(&reads);
    warnings.before_query(0, &mut report).unwrap();
    let (cursor, sink) = warnings.reads_and_sink();
    cursor.unwrap().cut(0, &mut report, sink).unwrap();
    warnings.before_query(1, &mut report).unwrap();
    warnings.subject_read(2, 8, &mut report).unwrap();
    warnings.before_query(3, &mut report).unwrap();
    drop(warnings);
    assert_eq!(log.0.lock().unwrap().as_slice(), b"O\nE1\n");
    let written = pending(&texts);
    assert_eq!(written, (Vec::new(), vec![(0, b"E0\n".to_vec())]));
    // The model of the same, before any of it is written, in a run's own ledger.
    let model = std::sync::Arc::new(LoadTexts::default());
    let (reads, prefetch) = shapes(&model);
    let prefetched = |query: usize| (query == 1).then_some(&prefetch);
    let left = LoadTexts::left_before(&reads, &|query| query == 0, &prefetched, 3).unwrap();
    assert_eq!(pending(&left), written);
    assert!(pending(&model) == (Vec::new(), Vec::new()) && !left.is_empty());
    // The stop's load of volume 0 that looks the taxid up writes volume 0's error.
    let mut stop = loaded(&model, 9, b"", (0, true, 0));
    stop.place_left(&left);
    assert_eq!(stop.text, b"E0\n");
    assert!(left.is_empty());
    // Up to query 1 only (a stop in query 1's batch): its prefetch is that batch's own.
    let left = LoadTexts::left_before(&reads, &|query| query == 0, &prefetched, 1).unwrap();
    assert_eq!(
        pending(&left),
        (
            b"O\n".to_vec(),
            vec![(0, b"E0\n".to_vec()), (1, b"E1\n".to_vec())]
        )
    );
    // No cut: nothing left.
    assert!(LoadTexts::left_before(&reads, &|_| false, &prefetched, 3)
        .unwrap()
        .is_empty());
}

#[test]
fn request_posts_follow_the_reader_messages_of_their_batch() {
    use crate::report::diag_log::ERROR;
    let lines = vec![
        b"R0\nW0\n".to_vec(),
        b"W1\n".to_vec(),
        b"R2\nT2\nW2\n".to_vec(),
    ];
    let post = |text: &[u8]| {
        let mut posts = Posts::new();
        posts.post(ERROR, text);
        posts
    };
    let reader = [3, 0, 3];
    let posts = query_posts(
        lines,
        vec![(0, post(b"P0\n")), (2, post(b"P2a\n")), (2, post(b"P2b\n"))],
        Vec::new(),
        Vec::new(),
        false,
        |query| reader[query],
        |_| 0,
        &[],
        None,
        None,
    );
    let texts: Vec<Vec<u8>> = posts.iter().map(Posts::text).collect();
    assert_eq!(
        texts,
        [
            b"R0\nP0\nW0\n".to_vec(),
            b"W1\n".to_vec(),
            b"R2\nP2a\nP2b\nT2\nW2\n".to_vec()
        ]
    );
    let mut whole = Posts::of_lines(b"R2\n".to_vec());
    whole.append(&post(b"P2a\n"));
    whole.append(&post(b"P2b\n"));
    // The rest is the first format's own (`Posts::first_format`).
    whole.first_format_lines(b"T2\nW2\n");
    assert_eq!(posts[2], whole);
    // A request after the last query's lines keeps its posts after them.
    let posts = query_posts(
        vec![b"W0\n".to_vec()],
        vec![(1, post(b"P1\n"))],
        Vec::new(),
        Vec::new(),
        false,
        |_| 0,
        |_| 0,
        &[],
        None,
        None,
    );
    assert_eq!(posts[0].text(), b"W0\nP1\n");
    // NCBI's first read of a UTF8String header (RG-T5d fix 1) after the request's posts of
    // its batch, before the rest; a batch without a request has it after its reader messages.
    let header = || Some((2, Posts::of_lines(b"U2\n".to_vec())));
    let lines = || vec![b"R0\nW0\n".to_vec(), b"W1\n".to_vec(), b"R2\nT2\n".to_vec()];
    let with = query_posts(
        lines(),
        vec![(0, post(b"P0\n")), (2, post(b"P2\n"))],
        Vec::new(),
        vec![(2, Posts::of_lines(b"F2\n".to_vec()))],
        false,
        |q| reader[q],
        |_| 0,
        &[],
        header(),
        None,
    );
    assert_eq!(with[2].text(), b"R2\nP2\nU2\nF2\nT2\n");
    // NCBI's posts of the titles that the batch's Seq-aligns read (H-A of review AP1 of line
    // WUX-3a): after that header read, before the prefetch's posts, and not the first format's
    // own (the archive alone makes them too), where the prefetch's and the rest are.
    let titled = query_posts(
        lines(),
        vec![(0, post(b"P0\n")), (2, post(b"P2\n"))],
        vec![(2, Posts::of_lines(b"S2\n".to_vec()))],
        vec![(2, Posts::of_lines(b"F2\n".to_vec()))],
        false,
        |q| reader[q],
        |_| 0,
        &[],
        header(),
        None,
    );
    let mut whole = Posts::of_lines(b"R2\n".to_vec());
    whole.append(&post(b"P2\n"));
    whole.lines(b"U2\nS2\n");
    whole.first_format_lines(b"F2\nT2\n");
    assert_eq!(titled[2], whole);
    // Where a run of the archive alone prefetches too (psiblast's at `INT_MAX`), the prefetch's
    // posts are the archive's too, at the same place: only the rest is the first format's own.
    let held = query_posts(
        lines(),
        vec![(0, post(b"P0\n")), (2, post(b"P2\n"))],
        vec![(2, Posts::of_lines(b"S2\n".to_vec()))],
        vec![(2, Posts::of_lines(b"F2\n".to_vec()))],
        true,
        |q| reader[q],
        |_| 0,
        &[],
        header(),
        None,
    );
    let mut whole = Posts::of_lines(b"R2\n".to_vec());
    whole.append(&post(b"P2\n"));
    whole.lines(b"U2\nS2\nF2\n");
    whole.first_format_lines(b"T2\n");
    assert_eq!(held[2], whole);
    // NCBI's lines of the alias files' id lists at the search's first request of OIDs (item O-4
    // of line RG-F3): after the batch's reader messages and its request's posts, before the rest.
    let started = query_posts(
        lines(),
        vec![(0, post(b"P0\n")), (2, post(b"P2\n"))],
        Vec::new(),
        Vec::new(),
        false,
        |q| reader[q],
        |_| 0,
        &[],
        header(),
        Some((0, Posts::cerr(vec![b"C0\n".to_vec()]))),
    );
    assert_eq!(started[0].text(), b"R0\nP0\nC0\nW0\n");
    assert_eq!(started[2].text(), b"R2\nP2\nU2\nT2\n");
    let mut shown = Vec::new();
    started[0].write(&mut shown, None).unwrap();
    assert_eq!(shown, b"R0\nP0\nC0\nW0\n");
    let without = query_posts(
        lines(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        false,
        |q| reader[q],
        |_| 0,
        &[],
        header(),
        None,
    );
    assert_eq!(without[2].text(), b"R2\nU2\nT2\n");
    assert_eq!(without[0].text(), b"R0\nW0\n");
}

#[test]
fn a_query_without_texts_reads_nothing() {
    let reads: Vec<QueryReads> = vec![Vec::new(), Vec::new()];
    let mut sink = Vec::new();
    let warnings = QueryWarnings::of_posts(&[], None, &mut sink).with_subject_reads(&reads);
    assert!(!warnings.reads_with_texts(0));
    assert!(ReadCursor::new(&reads).is_none());
}

// Line RG T4a2 fix round 3 (review e S1, N1): a `-html` report's post flushes the report written so
// far first (LOSAT's flush, as every post's: the command line's diagnostics then tie `cout` where the
// post goes to the standard error, `ostream::cerr_post`); the posts go to the caller's sink of them
// where it sets one, else to the diagnostics.
#[test]
fn a_html_post_flushes_the_report_first_where_it_goes_to_the_standard_error() {
    /// A report that records its bytes and how many of them its last flush wrote.
    struct Report {
        bytes: Vec<u8>,
        flushed: usize,
    }
    impl Write for Report {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.bytes.extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            self.flushed = self.bytes.len();
            Ok(())
        }
    }
    // The tests' standard error is not a `-logfile` file (`ncbi_environment::terminal_stderr`).
    assert!(crate::blastinput::ncbi_environment::terminal_stderr().is_none());
    let mut report = Report {
        bytes: b"head\n".to_vec(),
        flushed: 0,
    };
    let mut posts = Vec::new();
    write_html_post(&mut report, &mut posts, b"Warning: post\n").unwrap();
    assert_eq!(
        (report.flushed, posts.as_slice()),
        (5, &b"Warning: post\n"[..])
    );
    // No text, no flush.
    report.bytes.extend_from_slice(b"more\n");
    write_html_post(&mut report, &mut posts, b"").unwrap();
    assert_eq!(report.flushed, 5);
    // The diagnostics as a writer that flushes the report before each post (BLASTX's posts before
    // a batch's reports; review 1 of line DBID pf7, H2).
    let mut after = PostsAfterReport::new(&mut report, &mut posts);
    after
        .write_all(b"Warning: [blastx] Error pre-fetching sequence data\n")
        .unwrap();
    assert_eq!(report.flushed, 10);
    assert!(posts.ends_with(b"post\nWarning: [blastx] Error pre-fetching sequence data\n"));
    let (mut apart, mut diagnostics) = (Vec::new(), Vec::new());
    html_posts_sink(
        Some(&mut apart as &mut dyn Write),
        &mut diagnostics as &mut dyn Write,
    )
    .write_all(b"a")
    .unwrap();
    html_posts_sink(None, &mut diagnostics as &mut dyn Write)
        .write_all(b"d")
        .unwrap();
    assert_eq!((apart, diagnostics), (b"a".to_vec(), b"d".to_vec()));
}

/// A load that LOSAT's model followed through the slot of the taxonomy cache on a database whose
/// volume holds the offset error's taxid and another of its slot (`ReadLoad::cut_refusal`) is
/// LOSAT's refusal where NCBI's XML stream cuts it out: the later loads' texts would follow another
/// slot. Nothing is left in the ledger.
#[test]
fn a_cut_of_a_load_of_the_cache_slot_is_refused() {
    let texts = std::sync::Arc::new(LoadTexts::default());
    let mut read = loaded(&texts, 0, b"E0\n", (0, true, 0));
    read.load.as_mut().unwrap().cut_refusal = Some(std::sync::Arc::from("refused"));
    let reads = vec![vec![read]];
    let mut cursor = ReadCursor::in_ledger(&reads, &texts);
    let error = cursor.cut(0, &mut Vec::new(), &mut Vec::new()).unwrap_err();
    assert_eq!(error.to_string(), "refused");
    // LOSAT's refusal, not a failed write (review 1 of item O4b2-5, H2).
    assert_eq!(CutRefusal::of(&error), Some("refused"));
    assert_eq!(CutRefusal::of(&io::Error::other("refused")), None);
    assert!(texts.is_empty());
}

/// `QueryWarnings::before_query` flushes `report` before the first diagnostic byte emitted by a
/// `Post::Request` release (matching NCBI's `cerr.tie(&cout)` for both `803.7` posts and strategy
/// write failures such as `/dev/full`), while leaving `report` unflushed when a request mark
/// writes no diagnostic bytes (matching NCBI's `SaveSearchStrategy`, which does not flush `cout`).
#[test]
fn request_mark_flushes_report_only_when_writing_diagnostics() {
    use crate::blastinput::app::Program;
    use crate::report::archive::bioseq::BioseqInput;
    use crate::report::archive::options::OptionInputs;
    use crate::report::archive::strategy::{StrategyExport, StrategySink};
    use crate::report::archive::writer::{RequestInputs, RequestQueries};
    use crate::report::archive::{ArchiveHandle, OptionsHandle};
    use crate::report::ostream::{is_strategy_write_fault, StrategyStream};
    use crate::report::serial::encoder::BufferPiece;

    #[derive(Clone, Default)]
    struct MergedLog {
        merged: std::sync::Arc<std::sync::Mutex<Vec<u8>>>,
        buffered: Vec<u8>,
        flushes: usize,
    }

    impl Write for MergedLog {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.buffered.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            self.flushes += 1;
            self.merged
                .lock()
                .unwrap()
                .extend_from_slice(&self.buffered);
            self.buffered.clear();
            Ok(())
        }
    }

    struct ErrWriter(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
    impl Write for ErrWriter {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(data);
            Ok(data.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    struct AlwaysFail;
    impl Write for AlwaysFail {
        fn write(&mut self, _bytes: &[u8]) -> io::Result<usize> {
            Err(io::ErrorKind::WriteZero.into())
        }
        fn flush(&mut self) -> io::Result<()> {
            Err(io::Error::other("full"))
        }
    }

    struct SilentSink;
    impl StrategySink for SilentSink {
        fn write_request(
            &mut self,
            _bytes: &[u8],
            _pieces: &[BufferPiece],
            _posts: &[(u64, Vec<u8>)],
            _diagnostics: &mut dyn Write,
            _archive: Option<&ArchiveHandle>,
        ) -> io::Result<()> {
            Ok(())
        }
        fn write_partial(
            &mut self,
            _bytes: &[u8],
            _pieces: &[crate::report::serial::encoder::BufferPiece],
            _posts: &[(u64, Vec<u8>)],
            _end: crate::report::ostream::DocumentEnd,
            _diagnostics: &mut dyn Write,
            _archive: Option<&ArchiveHandle>,
        ) -> io::Result<()> {
            Ok(())
        }
    }

    let query = [BioseqInput {
        id: "Query_1",
        ids: None,
        seq_loc: None,
        defline: std::borrow::Cow::Borrowed(b">q"),
        title: b"q",
        letters: crate::report::archive::bioseq::BioseqLetters::Ascii(b"MKV"),
        protein: true,
        hist: false,
    }];
    let req = RequestInputs {
        queries: RequestQueries::Bioseqs(&query),
        subjects: &[],
        listed_subjects: crate::report::db_subject::ArchiveListing::own(),
        found_subjects: &[],
        required: None,
        lcase_masks: &[],
    };
    let opts = OptionInputs::new(Program::Blastp, "blastp");

    // 1. Silent request mark does NOT flush `report`.
    let silent_export =
        StrategyExport::new(Box::new(SilentSink), &opts, None, OptionsHandle::default());
    silent_export.write_request(0..1, &req).unwrap();
    let before = vec![silent_export.take_all_posts()];
    let mut report = MergedLog::default();
    report.write_all(b"PROLOG\n").unwrap();
    let mut err = ErrWriter(report.merged.clone());
    let mut warnings = QueryWarnings::of_posts(&before, None, &mut err);
    warnings.before_query(0, &mut report).unwrap();
    assert_eq!(report.flushes, 0);
    assert!(report.merged.lock().unwrap().is_empty());

    // 2. Failing strategy stream (batch 0 Close 4-line chain, batch 1 write fault) flushes
    // buffered report bytes BEFORE each failure diagnostic reaches the merged stream.
    let failing_export = StrategyExport::new(
        Box::new(StrategyStream::new(
            Box::new(AlwaysFail),
            crate::cli::NcbiStdio::File,
            "blastp",
        )),
        &opts,
        None,
        OptionsHandle::default(),
    );
    failing_export.write_request(0..1, &req).unwrap();
    failing_export.note_searched(0..1, None).unwrap();
    failing_export.write_request(1..2, &req).unwrap();
    let taken: Vec<Posts> = failing_export
        .take_posts(usize::MAX)
        .into_iter()
        .map(|(_, p)| p)
        .collect();
    let mut rep = MergedLog::default();
    let mut diag = ErrWriter(rep.merged.clone());
    let mut qw = QueryWarnings::of_posts(&taken, None, &mut diag);
    rep.write_all(b"PROLOG_TAIL\n").unwrap();
    qw.before_query(0, &mut rep).unwrap();
    assert_eq!(rep.flushes, 1);
    rep.write_all(b"FOOTER_0\n").unwrap();
    let fault = qw.before_query(1, &mut rep).unwrap_err();
    assert!(is_strategy_write_fault(&fault));
    assert_eq!(rep.flushes, 2);
    let text = String::from_utf8(rep.merged.lock().unwrap().clone()).unwrap();
    let prolog_pos = text.find("PROLOG_TAIL\n").unwrap();
    let close_pos = text.find("cannot close output stream").unwrap();
    let footer_pos = text.find("FOOTER_0\n").unwrap();
    let fault_pos = text.find("stack is empty: write fault").unwrap();
    assert!(
        prolog_pos < close_pos && close_pos < footer_pos && footer_pos < fault_pos,
        "unexpected merged order:\n{text}"
    );
}

// RG-KB 9b-2: each read of a formatter writes its subject's posts again, after the report up to
// the read; a subject whose read posts nothing writes nothing.
#[test]
fn each_formatter_read_of_a_title_posts_after_the_report_so_far() {
    let mut titles = TitleDecodes::default();
    assert!(titles.is_empty());
    let ((p4, t4), (p9, t9)) = (title_posts(&["T4"]), title_posts(&["T9a", "T9b"]));
    titles.insert(4, p4);
    titles.insert(9, p9);
    let before: Vec<Posts> = vec![Posts::of_lines(b"W0\n".to_vec())];
    let log = Log::default();
    let (mut report, mut sink) = (log.clone(), log.clone());
    let mut warnings =
        QueryWarnings::of_posts(&before, None, &mut sink).with_title_decodes(Some(&titles));
    let posts = |key| {
        warnings
            .title_decodes()
            .is_some_and(|titles| titles.of(key).is_some())
    };
    assert!(posts(4) && posts(9) && !posts(5));
    warnings.before_query(0, &mut report).unwrap();
    warnings.title_read(4, &mut report).unwrap();
    report.write_all(b"R4\n").unwrap();
    warnings.title_read(5, &mut report).unwrap();
    report.write_all(b"R5\n").unwrap();
    warnings.title_read(4, &mut report).unwrap();
    report.write_all(b"R4\n").unwrap();
    warnings.title_read(9, &mut report).unwrap();
    report.write_all(b"R9\n").unwrap();
    drop(warnings);
    let text = String::from_utf8(log.0.lock().unwrap().clone()).unwrap();
    assert_eq!(text, format!("W0\n{t4}R4\nR5\n{t4}R4\n{t9}R9\n"));
    // No table, or an empty one: no read posts.
    let empty = TitleDecodes::default();
    let mut sink = Vec::new();
    let warnings = QueryWarnings::of_posts(&[], None, &mut sink).with_title_decodes(Some(&empty));
    assert!(warnings.title_decodes().is_none());
}

/// The posts of one read of a title (`TitleDecodes` holds posts, whose texts are made where they
/// are written), one for each of `names`, which each text names, and those texts.
fn title_posts(names: &[&str]) -> (crate::report::serial::encoder::ReplacedPosts, String) {
    use crate::report::serial::encoder::{ReplacedChar, ReplacedPosts, StreamPosition};
    let posts = ReplacedPosts::new(
        "blastp",
        names
            .iter()
            .map(|name| ReplacedChar {
                trace: name.to_string(),
                byte: 1,
                position: StreamPosition::Byte(0),
                string: std::sync::Arc::from(&[][..]),
                fixed: 0,
            })
            .collect(),
    );
    let text = String::from_utf8(posts.text()).unwrap();
    (posts, text)
}

// NCBI BLAST+ 2.17.0 (probe A1.1 of line LIB-API's item query-messages, `-parse_deflines`, `>q1 a`
// of 41 letters then `>q1 b` of 82): the second query's warning with the messages of its batch.
// blastp and tblastn `-matrix IDENTITY`: a batch of valid queries, one with a query of X too, and
// one of X only; an id list that empties the database adds its message last.
#[test]
fn a_read_past_the_earlier_record_is_placed_about_identitys_reset_as_ncbi_sorts_them() {
    use crate::blastinput::query_batch::RepeatQuery;
    let query = FastaRecord::new("q1", b"a", b"MKV");
    let repeat = RepeatQuery {
        past_end: Some(41),
        first_input: 0,
        first_length: 41,
    };
    let read = "CSeqVector_CI: cannot locate segment at 41";
    let reset = IDENTITY_CBS_RESET_MESSAGE;
    let empty = EMPTY_DATABASE_MESSAGE;
    let of = |identity, empty_database| {
        let messages = messages_of(
            query.seq(),
            QueryRead::Protein,
            Some(repeat),
            false,
            identity,
            empty_database,
        );
        sorted_query_messages(&messages)
            .into_iter()
            .cloned()
            .collect::<Vec<_>>()
    };
    use IdentityReset::{Searched, SearchedWithInvalid, Skipped};
    assert_eq!(of(Some(Searched), false), [read, reset, read]);
    assert_eq!(of(Some(SearchedWithInvalid), false), [read, reset]);
    assert_eq!(of(Some(Skipped), false), [reset, read]);
    assert_eq!(of(None, false), [read]);
    assert_eq!(of(Some(Searched), true), [read, reset, read, empty]);
    assert_eq!(of(Some(SearchedWithInvalid), true), [read, reset, empty]);
    assert_eq!(of(None, true), [read, empty]);
}

// No NCBI counterpart: `replaced_o_message` first tests all letters for an O at once; its answer is
// that of the list of the places alone, for every length around a vector's and every byte.
#[test]
fn the_o_message_is_that_of_the_places_of_the_o_letters() {
    let of_places = |sequence: &[u8]| {
        let positions: Vec<usize> = (0..sequence.len())
            .filter(|&place| matches!(sequence[place], b'O' | b'o'))
            .collect();
        let list = residue_positions(&positions)?;
        Some(format!(
            "One or more O characters replaced by X for alignment score calculations at positions {list}"
        ))
    };
    for length in 0..=70 {
        let plain = vec![b'M'; length];
        assert_eq!(replaced_o_message(&plain), None, "{length} letters");
        for letter in [b'O', b'o'] {
            for place in 0..length {
                let mut one = plain.clone();
                one[place] = letter;
                let message = replaced_o_message(&one);
                assert!(message.is_some(), "{length} letters, O at {place}");
                assert_eq!(message, of_places(&one));
            }
            let mut ends = plain.clone();
            if let [first, .., last] = &mut ends[..] {
                (*first, *last) = (letter, letter);
            }
            assert_eq!(replaced_o_message(&ends), of_places(&ends), "{length}");
            let all = vec![letter; length];
            assert_eq!(replaced_o_message(&all), of_places(&all), "{length}");
        }
    }
    for byte in 0..=u8::MAX {
        assert_eq!(
            replaced_o_message(&[byte]).is_some(),
            matches!(byte, b'O' | b'o'),
            "byte {byte}"
        );
    }
}

/// `KeptMessages`: a query's messages are replaced, or removed by none; those of the queries that
/// are not reported are dropped; the observer gets each query's, an empty list for a query without
/// messages, in the order and the words of the warning.
#[test]
fn the_kept_messages_are_handed_over_by_query() {
    #[derive(Default)]
    struct Told(Vec<(usize, Vec<String>)>);
    impl crate::api::local_blast::FormatObserver for Told {
        fn hsp_begin(&mut self, _: usize, _: usize) {}
        fn hsp_end(&mut self, _: usize, _: usize) {}
        fn search_messages(&mut self, q_idx: usize, messages: Vec<SearchMessage>) {
            let texts = messages.into_iter().map(|message| message.text).collect();
            self.0.push((q_idx, texts));
        }
    }
    let texts = |texts: &[&str]| -> Vec<String> { texts.iter().map(|&t| t.to_owned()).collect() };
    let mut kept = KeptMessages::default();
    kept.set(0, texts(&[]));
    kept.set(1, texts(&["b", "a", "b"]));
    kept.set(4, texts(&["c"]));
    kept.set(7, texts(&["d"]));
    kept.set(9, texts(&["e"]));
    // Again, for queries that repeat an earlier record's id: other messages, none, a first one.
    kept.set(4, texts(&["f"]));
    kept.set(7, texts(&[]));
    kept.set(2, texts(&[EMPTY_DATABASE_MESSAGE, "g"]));
    kept.set(3, texts(&[]));
    assert_eq!(kept.get(1), texts(&["b", "a", "b"]));
    assert_eq!(kept.get(4), texts(&["f"]));
    assert!(kept.get(0).is_empty() && kept.get(7).is_empty() && kept.get(12).is_empty());
    kept.truncate(9);
    let mut told = Told::default();
    kept.hand_over(6, &mut told);
    let expected = [
        (0, texts(&[])),
        (1, texts(&["a", "b"])),
        (2, texts(&["g", EMPTY_DATABASE_MESSAGE])),
        (3, texts(&[])),
        (4, texts(&["f"])),
        (5, texts(&[])),
    ];
    assert_eq!(told.0, expected);
    kept.truncate(4);
    assert!(kept.get(4).is_empty() && !kept.get(2).is_empty());
}

// No NCBI counterpart: LOSAT's own naming of the reported subjects by rank.
#[test]
fn reads_by_rank_names_the_reported_subjects_and_makes_no_list_without_a_read() {
    let ordinals = [3, 5];
    assert!(reads_by_rank(&[], &ordinals).is_empty());
    assert!(reads_by_rank(&[vec![], vec![]], &ordinals).is_empty());
    // Subject 4 is not reported: its read is left out.
    let reads = [
        vec![],
        vec![
            SubjectRead::of_text(5, b"five"),
            SubjectRead::of_text(4, b"four"),
        ],
    ];
    let by_rank = reads_by_rank(&reads, &ordinals);
    assert_eq!(by_rank, [vec![], vec![SubjectRead::of_text(1, b"five")]]);
}
