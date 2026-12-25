use super::*;

#[test]
fn sanitize_cleans_white_space_like_ncbi() {
    assert_eq!(sanitize(b"  a  b\t\tc \r"), b"a b c");
    assert_eq!(sanitize(b"x\x01\x02y"), b"x y");
    assert_eq!(sanitize(b"caf\xc3\xa9!"), b"caf !");
    assert_eq!(sanitize(b" \t "), b"");
    assert_eq!(
        sanitize(b"File is not accessible:  `a b'"),
        b"File is not accessible: `a b'"
    );
    assert_eq!(sanitize(b"\"quoted\""), b"\"quoted\"");
}

#[test]
fn lines_are_saved_when_complete() {
    let mut log = DiagLog::default();
    log.feed(b"Warning: [blastn] one\nWar");
    log.feed(b"ning: [blastn]  two\n\n");
    log.post(ERROR, b"BLAST query error: x\n");
    // A line keeps the severity of its header: a load's taxonomy database error (NCBI BLAST+
    // 2.17.0 psiblast -outfmt 11: `code 2`).
    log.feed(b"Error: [psiblast] Error: Tax database file has wrong magic number.\n");
    log.feed(b"Critical: (110.6) [blastn] x\nFASTA-Reader: y\n");
    assert_eq!(
        log.take(),
        vec![
            (WARNING, b"Warning: [blastn] one".to_vec()),
            (WARNING, b"Warning: [blastn] two".to_vec()),
            (ERROR, b"BLAST query error: x".to_vec()),
            (
                ERROR,
                b"Error: [psiblast] Error: Tax database file has wrong magic number.".to_vec()
            ),
            (CRITICAL, b"Critical: (110.6) [blastn] x".to_vec()),
            (WARNING, b"FASTA-Reader: y".to_vec()),
        ]
    );
    assert!(log.is_empty());
}

// The later formats' lines of a query (`Posts::later`) are not the diagnostics': they are
// written to a later format's receiver alone, before the query's report
// (`QueryWarnings::with_later`), and kept by the copies of the posts.
#[test]
fn later_lines_go_to_a_later_format_s_receiver_alone() {
    use crate::report::query_warnings::QueryWarnings;
    let mut first = Posts::of_lines(b"Warning: [blastn] reader\n".to_vec());
    first.later(b"Warning: [blastn] Query_1 q: Sequence contains no data \n");
    let mut second = Posts::new();
    second.later(b"");
    assert!(second.is_empty());
    second.later(b"Warning: [blastn] Query_2 r: Sequence contains no data \n");
    assert!(!second.has_text() && second.text().is_empty());
    let posts = vec![first, second, Posts::new()];
    let copies: Vec<Posts> = posts.iter().map(Posts::placed).collect();
    assert_eq!(copies, posts);
    // The first format: the diagnostics get the reader's line, no receiver anything.
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let mut warnings = QueryWarnings::of_posts(&posts, None, &mut diagnostics);
    for query in 0..3 {
        warnings.before_query(query, &mut report).unwrap();
    }
    drop(warnings);
    assert_eq!(diagnostics, b"Warning: [blastn] reader\n");
    // A later format whose report stops after the first query: the diagnostics get nothing,
    // its receiver the first query's line.
    let (mut diagnostics, mut later) = (Vec::new(), Vec::new());
    let mut warnings =
        QueryWarnings::of_posts(&[], None, &mut diagnostics).with_later(&posts, Some(&mut later));
    warnings.before_query(0, &mut report).unwrap();
    drop(warnings);
    assert!(diagnostics.is_empty() && report.is_empty());
    assert_eq!(
        later,
        b"Warning: [blastn] Query_1 q: Sequence contains no data \n"
    );
    // One that writes every query's report: both lines, in the order of the queries.
    let mut later = Vec::new();
    let mut warnings =
        QueryWarnings::of_posts(&[], None, &mut diagnostics).with_later(&posts, Some(&mut later));
    for query in 0..3 {
        warnings.before_query(query, &mut report).unwrap();
    }
    drop(warnings);
    assert_eq!(
        later,
        b"Warning: [blastn] Query_1 q: Sequence contains no data \n\
              Warning: [blastn] Query_2 r: Sequence contains no data \n"
    );
}

// NCBI's warning that a run of the BLAST archive alone posts at the search's read, where a load of
// the first format's posted it before (`Posts::archive_alone`): the own lines of a format whose
// run makes none of the first format's reads (the archive; one whose batches prefetch by the other
// answer) hold it, those of a format that reads as the first does not.
#[test]
fn the_archive_alone_s_lines_are_own_lines_of_a_format_without_the_first_s_reads() {
    use crate::api::local_blast::LaterLines;
    use crate::report::query_warnings::QueryWarnings;
    let line = b"Warning: [blastp] (803.10) read\n";
    let mut prefetched = Posts::new();
    prefetched.first_format_lines(line);
    let posts = vec![prefetched, Posts::archive_alone(line.to_vec())];
    let own = |reads: bool, by_other: Option<usize>| -> Vec<u8> {
        let (mut report, mut receiver) = (Vec::new(), Vec::new());
        let mut warnings = QueryWarnings::of_posts(&[], None, &mut receiver).with_later_lines(
            &posts,
            LaterLines::Own {
                query_warnings: false,
                reads,
                by_other,
            },
        );
        for query in 0..2 {
            warnings.before_query(query, &mut report).unwrap();
        }
        drop(warnings);
        receiver
    };
    // The archive, by the first format's answer and by the other; then outfmt 8 by the other.
    assert_eq!(own(false, None), line);
    assert_eq!(own(false, Some(1)), line);
    assert_eq!(own(true, Some(1)), line);
    // A format that reads as the first: the text of the prefetch, once.
    assert_eq!(own(true, None), line);
    assert!(Posts::archive_alone(line.to_vec()).text().is_empty());
}
