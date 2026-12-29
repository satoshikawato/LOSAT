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
    assert!(log.saved().is_empty());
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
    // A later format whose report stops after the first query: its standard error, which goes to
    // its receiver, gets the first query's line.
    let mut later = Vec::new();
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut later).with_later(&posts);
    warnings.before_query(0, &mut report).unwrap();
    drop(warnings);
    assert!(report.is_empty());
    assert_eq!(
        later,
        b"Warning: [blastn] Query_1 q: Sequence contains no data \n"
    );
    // One that writes every query's report: both lines, in the order of the queries.
    let mut later = Vec::new();
    let mut warnings = QueryWarnings::of_posts(&[], None, &mut later).with_later(&posts);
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
    let posts = vec![prefetched, Posts::archive_alone(line.to_vec(), vec![2])];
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
    // Outfmt 8 of the answer 2, whose run alone posted the line at a load of its own (psiblast's
    // PSSM) before the read: no second one, also where it is the first written format.
    assert_eq!(own(true, Some(2)), b"");
    let led = |answer| crate::report::query_warnings::lead_posts(&posts, Some((answer, true)));
    assert_eq!(led(Some(2))[1].text(), b"");
    assert_eq!(led(Some(1))[1].text(), line);
    // A format that reads as the first: the text of the prefetch, once.
    assert_eq!(own(true, None), line);
    assert!(Posts::archive_alone(line.to_vec(), Vec::new())
        .text()
        .is_empty());
}

// The posts that the first written format writes where the call's first one, which they were made
// for, failed alone (`query_warnings::lead_posts`): what a later format of its answer writes as
// its own lines, with the search's posts, in the diagnostics and in its receiver's copy.
#[test]
fn the_first_written_format_writes_its_own_run_s_posts() {
    let line = |text: &str| format!("Warning: [blastp] {text}\n").into_bytes();
    let mut own = Posts::new();
    own.result_lines(&line("result"));
    own.lines(&line("first"));
    let mut posts = Posts::of_lines(line("reader"));
    posts.first_format(&own);
    posts.later(&line("result"));
    posts.other_answer(1, &Posts::of_lines(line("other 1")));
    posts.other_answer(2, &Posts::of_lines(line("other 2")));
    posts.append(&Posts::once(line("once"), vec![1]));
    posts.append(&Posts::archive_alone(line("archive"), Vec::new()));
    let led = |lead| {
        let posts = [posts.clone()];
        let led = crate::report::query_warnings::lead_posts(&posts, lead);
        let text = String::from_utf8(led[0].text()).unwrap();
        (text.lines())
            .map(|line| line["Warning: [blastp] ".len()..].to_string())
            .collect::<Vec<_>>()
    };
    assert_eq!(led(None), ["reader", "result", "first", "once"]);
    assert_eq!(led(Some((None, true))), led(None));
    assert_eq!(led(Some((None, false))), ["reader", "first", "once"]);
    assert_eq!(
        led(Some((Some(1), true))),
        ["reader", "result", "other 1", "archive"]
    );
    assert_eq!(
        led(Some((Some(2), false))),
        ["reader", "other 2", "once", "archive"]
    );
    // The failed format writes no result warnings, the lead does.
    let mut kept = Posts::of_lines(line("reader"));
    kept.later(&line("result"));
    let kept = [kept];
    let led = crate::report::query_warnings::lead_posts(&kept, Some((None, true)));
    assert_eq!(led[0].text(), [line("reader"), line("result")].concat());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
// The prefetch of the other answer (`Posts::other_answer`) comes where its own run makes it: after
// the reader's messages of the batch and its titles' posts, before the query's result warnings
// (`query_warnings::query_posts`; review R-2426b, L4, 2026-12-27).
#[test]
fn another_answers_prefetch_comes_after_the_readers_messages() {
    let line = |text: &str| format!("Warning: [blastp] {text}\n").into_bytes();
    let (reader, result) = (line("reader"), line("result"));
    let mut other = Posts::new();
    other.other_answer(1, &Posts::of_lines(line("other")));
    let posts = crate::report::query_warnings::query_posts(
        vec![reader.clone()],
        Vec::new(),
        vec![(0, Posts::of_lines(line("title"))), (0, other)],
        Vec::new(),
        false,
        |_| reader.len(),
        |_| 0,
        std::slice::from_ref(&result),
        None,
        None,
    );
    let led = crate::report::query_warnings::lead_posts(&posts, Some((Some(1), true)));
    let expected = [&reader[..], &line("title"), &line("other"), &result].concat();
    assert_eq!(led[0].text(), expected);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// The texts of the other answer's reads one by one (`Posts::reads_after_results`) come after the
// query's result warnings, its prefetch's before them: in a later format's own lines, and in the
// first written format's. A format without result warnings writes the reads alone.
#[test]
fn another_answers_reads_one_by_one_come_after_the_result_warnings() {
    let mut run = Posts::of_lines(b"prefetch\n".to_vec());
    run.reads_after_results(&Posts::of_lines(b"read\n".to_vec()));
    let mut posts = Posts::of_lines(b"reader\n".to_vec());
    posts.other_answer(1, &run);
    posts.later(b"result\n");
    let own = |results| {
        let (mut text, reads) = (Vec::new(), std::sync::Arc::default());
        (posts.write_own(Some(&reads), results, Some(1), &mut text)).unwrap();
        String::from_utf8(text).unwrap()
    };
    assert_eq!(own(true), "prefetch\nresult\nread\n");
    assert_eq!(own(false), "prefetch\nread\n");
    let led = |results| String::from_utf8(posts.led_by(Some(1), results).text()).unwrap();
    assert_eq!(led(true), "reader\nprefetch\nresult\nread\n");
    assert_eq!(led(false), "reader\nprefetch\nread\n");
    let mut none = Posts::new();
    none.reads_after_results(&Posts::new());
    assert!(none.is_empty());
}

// NCBI's warning that comes once per process, at the search's read, where the run alone of the
// throw answer 1 posted it at a load before (`Posts::once`): a line of the diagnostics that the
// first format's receiver takes (it is not shared) and that each later format writes as its own,
// but for those of that answer. Where no answer posted it, it is a line as any other.
#[test]
fn a_once_per_process_post_is_an_own_line_of_the_formats_that_did_not_post_it() {
    let line = b"Warning: [blastp] (803.10) read\n";
    let reader = b"Warning: [blastp] reader\n";
    assert_eq!(
        Posts::once(line.to_vec(), Vec::new()),
        Posts::of_lines(line.to_vec())
    );
    assert!(Posts::once(Vec::new(), vec![1]).is_empty());
    let mut posts = Posts::of_lines(reader.to_vec());
    posts.append(&Posts::once(line.to_vec(), vec![1]));
    let posts = posts.placed();
    assert!(posts.has_text());
    assert_eq!(posts.text(), [&reader[..], line].concat());
    // What is written while the posts are shared (the second), and while they are not.
    struct Split<'s> {
        shared: &'s std::cell::Cell<bool>,
        lines: [Vec<u8>; 2],
    }
    impl std::io::Write for Split<'_> {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.lines[usize::from(self.shared.get())].extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let shared = std::cell::Cell::new(false);
    let mut split = Split {
        shared: &shared,
        lines: Default::default(),
    };
    posts.write_with(&mut split, None, Some(&shared)).unwrap();
    assert_eq!(split.lines, [line.to_vec(), reader.to_vec()]);
    // The archive (no ledger), a format that reads as the first, and those of other answers.
    let ledger = std::sync::Arc::default();
    let own = |reads: bool, by_other: Option<usize>| -> Vec<u8> {
        let mut sink = Vec::new();
        posts
            .write_own(reads.then_some(&ledger), false, by_other, &mut sink)
            .unwrap();
        sink
    };
    assert_eq!(own(false, None), line);
    assert_eq!(own(true, None), line);
    assert_eq!(own(true, Some(2)), line);
    assert!(own(true, Some(1)).is_empty());
}
