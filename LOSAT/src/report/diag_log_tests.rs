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
    let posts = Posts::with_later(vec![first, second, Posts::new()], &[Vec::new()]);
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

// `text_is_empty` answers as `text().is_empty()` for every kind of post, empty and not, and makes
// the pieces of the text only up to the first that is not empty (`each_text`): a load after it
// keeps the texts that the run's loads left out (`SubjectRead::placed`), which `text` takes.
#[test]
fn text_is_empty_answers_as_the_text() {
    use crate::report::archive::strategy::{StrategyExport, StrategySink};
    use crate::report::query_warnings::{LoadTexts, ReadLoad, SubjectRead};
    use crate::report::serial::encoder::{
        BufferPiece, ReplacedChar, ReplacedPosts, StreamPosition,
    };
    use std::sync::Arc;

    struct Silent;
    impl StrategySink for Silent {
        fn write_request(
            &mut self,
            _bytes: &[u8],
            _pieces: &[BufferPiece],
            _posts: &[(u64, Vec<u8>)],
            _diagnostics: &mut dyn std::io::Write,
            _archive: Option<&crate::report::archive::ArchiveHandle>,
        ) -> std::io::Result<()> {
            Ok(())
        }
        fn write_partial(
            &mut self,
            _bytes: &[u8],
            _pieces: &[BufferPiece],
            _posts: &[(u64, Vec<u8>)],
            _end: crate::report::ostream::DocumentEnd,
            _diagnostics: &mut dyn std::io::Write,
            _archive: Option<&crate::report::archive::ArchiveHandle>,
        ) -> std::io::Result<()> {
            Ok(())
        }
    }
    let request = || {
        Posts::request(
            StrategyExport::new(
                Box::new(Silent),
                &crate::report::archive::options::OptionInputs::new(
                    crate::blastinput::app::Program::Blastn,
                    "blastn",
                ),
                None,
                crate::report::archive::OptionsHandle::default(),
            ),
            0,
        )
    };
    // The load of a read whose own text is `own`, in a ledger of its own that holds `left` (the
    // warning of a UTF8String header of a load that NCBI does not make), which the load places.
    let load = |own: &[u8], left: &[u8]| {
        let ledger = Arc::new(LoadTexts::default());
        ReadLoad {
            lead: left.len(),
            ..ReadLoad::of_scope_utf8(Arc::clone(&ledger))
        }
        .left_out(left)
        .unwrap();
        let mut posts = Posts::new();
        posts.loads(vec![SubjectRead {
            subject: 0,
            text: own.to_vec(),
            load: Some(ReadLoad::of_scope_utf8(Arc::clone(&ledger))),
        }]);
        (posts, ledger)
    };
    let replaced = || {
        let string: Arc<[u8]> = Arc::from(&b"t\x01t\x02"[..]);
        let post = |byte, position| ReplacedChar {
            trace: "Blast4-request.title".to_string(),
            byte,
            position: StreamPosition::Line(position),
            string: Arc::clone(&string),
            fixed: 0,
        };
        ReplacedPosts::new("blastn", vec![post(1, 1), post(2, 1)])
    };
    let first_format = |inner: Posts| {
        let mut posts = Posts::new();
        posts.first_format(&inner);
        posts
    };
    let marks = || {
        let mut posts = request();
        posts.later(b"Warning: [blastn] later\n");
        posts.append(&Posts::save(|_| Ok(())));
        posts
    };
    let cases: Vec<(&str, Box<dyn Fn() -> Posts + '_>, bool)> = vec![
        ("no post", Box::new(Posts::new), true),
        (
            "lines",
            Box::new(|| Posts::of_lines(b"w\n".to_vec())),
            false,
        ),
        (
            "empty lines",
            Box::new(|| Posts(vec![Post::Lines(Vec::new())])),
            true,
        ),
        (
            "empty whole post and cerr lines",
            Box::new(|| {
                Posts(vec![
                    Post::Whole {
                        severity: ERROR,
                        text: Vec::new(),
                    },
                    Post::Cerr(Vec::new()),
                ])
            }),
            true,
        ),
        (
            "whole post",
            Box::new(|| {
                let mut posts = Posts::new();
                posts.post(ERROR, b"Error: e\n".to_vec());
                posts
            }),
            false,
        ),
        (
            "cerr lines",
            Box::new(|| Posts::cerr(vec![b"c\n".to_vec()])),
            false,
        ),
        (
            "replaced bytes",
            Box::new(|| {
                let mut posts = Posts::new();
                posts.replaced(replaced());
                posts
            }),
            false,
        ),
        (
            "no replaced byte",
            Box::new(|| Posts(vec![Post::Replaced(ReplacedPosts::default())])),
            true,
        ),
        ("request mark", Box::new(request), true),
        (
            "later lines",
            Box::new(|| {
                let mut posts = Posts::new();
                posts.later(b"Warning: [blastn] later\n");
                posts
            }),
            true,
        ),
        ("save", Box::new(|| Posts::save(|_| Ok(()))), true),
        ("marks", Box::new(marks), true),
        (
            "first format of marks",
            Box::new(move || first_format(marks())),
            true,
        ),
        (
            "first format in a first format",
            Box::new(move || {
                let mut inner = marks();
                inner.first_format(&Posts::of_lines(b"w\n".to_vec()));
                first_format(inner)
            }),
            false,
        ),
        ("load, nothing", Box::new(move || load(b"", b"").0), true),
        (
            "load, own text",
            Box::new(move || load(b"own\n", b"").0),
            false,
        ),
        (
            "load, text left out",
            Box::new(move || load(b"", b"left\n").0),
            false,
        ),
        (
            "first format of a load, text left out",
            Box::new(move || first_format(load(b"", b"left\n").0)),
            false,
        ),
    ];
    for (name, posts, empty) in &cases {
        // Each question on posts of their own: a load's text is made once.
        assert_eq!(posts().text().is_empty(), *empty, "{name}: text");
        assert_eq!(posts().text_is_empty(), *empty, "{name}: text_is_empty");
    }
    // The pieces of `text` in the posts' order.
    let mut posts = Posts::of_lines(b"w\n".to_vec());
    posts.post(ERROR, b"Error: e\n".to_vec());
    posts.replaced(replaced());
    posts.append(&first_format(Posts::of_lines(b"f\n".to_vec())));
    posts.append(&Posts::cerr(vec![b"c\n".to_vec()]));
    let mut expected = b"w\nError: e\n".to_vec();
    expected.extend(replaced().text());
    expected.extend_from_slice(b"f\nc\n");
    assert_eq!(posts.text(), expected);
    // A load after the first piece that is not empty is not made: its ledger keeps the text left
    // out for the place where the posts are written, which `text` makes.
    let (loaded, ledger) = load(b"", b"left\n");
    let mut posts = Posts::of_lines(b"w\n".to_vec());
    posts.append(&loaded);
    assert!(!posts.text_is_empty());
    assert!(!ledger.is_empty());
    assert_eq!(posts.text(), b"w\nleft\n");
    assert!(ledger.is_empty());
}
