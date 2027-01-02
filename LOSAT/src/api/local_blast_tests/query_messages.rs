//! The search messages of the queries that a call hands to its observer
//! (`FormatObserver::search_messages`), for the six programs: they are the texts of the queries'
//! warnings, whichever formats the call writes and in whichever order, each query numbered as its
//! statistics (`FormatObserver::query_stats`) number it.

use super::blastp::drawn_protein;
use super::support::{fixture_sequence, search_called, TempFasta};
use crate::api::local_blast::{FormatObserver, HspIndex};
use crate::lib_child_support;
use crate::report::blast_xml::XmlStats;
use crate::report::query_warnings::{MessageSeverity, SearchMessage};

/// An observer that keeps each query's messages, an empty list too, and which queries' statistics
/// it is told of, by the searched query and psiblast's round (0 in a search without rounds).
#[derive(Default)]
struct Told {
    /// The searched query and the round of psiblast's calls (`FormatObserver::round_begin`).
    round: (usize, u32),
    messages: Vec<((usize, u32), Vec<SearchMessage>)>,
    stats: Vec<(usize, u32)>,
}

impl FormatObserver for Told {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn round_begin(&mut self, query: usize, round: u32, _subject: usize) {
        self.round = (query, round);
    }

    fn query_stats(&mut self, q_idx: usize, _stats: XmlStats) {
        self.stats.push((self.round.0 + q_idx, self.round.1));
    }

    fn search_messages(&mut self, q_idx: usize, messages: Vec<SearchMessage>) {
        self.messages
            .push(((self.round.0 + q_idx, self.round.1), messages));
    }
}

/// The queries' warnings among `posts`: the title of each (the queries here have a title and a
/// `Query_N` id) and its text after the id.
fn query_posts(program: &str, posts: &[u8]) -> Vec<(String, String)> {
    let start = format!("Warning: [{program}] Query_");
    String::from_utf8_lossy(posts)
        .lines()
        .filter_map(|line| line.strip_prefix(&start))
        .map(|line| {
            let (_, titled) = line.split_once(' ').expect("a title");
            let (title, text) = titled.split_once(": ").expect("messages");
            (title.to_owned(), text.to_owned())
        })
        .collect()
}

/// Runs `argv` once per call of `calls` (its formats) with an observer: every call hands over the
/// same messages, one list per query and round, those of the statistics, also where it is empty (a
/// format's run alone counts the events, `api::alone`), and the queries' warnings of the first
/// call, whose first format writes them, are those messages, each followed by a space. `titles` are
/// the titles of the searched queries. Returns the messages of the queries that have some.
fn assert_messages(
    argv: &[&str],
    titles: &[&str],
    calls: &[&[&str]],
    hits: bool,
) -> Vec<((usize, u32), Vec<SearchMessage>)> {
    let mut first: Option<Vec<_>> = None;
    for formats in calls {
        let context = format!("{argv:?} {formats:?}");
        let mut told = Told::default();
        let formats: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
        let called = search_called(argv, &formats, hits, None, Some(&mut told));
        assert_eq!(called.result, Ok(()), "{context}");
        let places: Vec<(usize, u32)> = told.messages.iter().map(|(place, _)| *place).collect();
        assert_eq!(places, told.stats, "{context}: an event for each query");
        assert!(
            places.windows(2).all(|pair| pair[0] < pair[1]),
            "{context}: {places:?} once and in order"
        );
        told.messages.retain(|(_, messages)| !messages.is_empty());
        for (_, messages) in &told.messages {
            assert!(messages
                .iter()
                .all(|message| message.severity == MessageSeverity::Warning));
        }
        match &first {
            Some(first) => assert_eq!(&told.messages, first, "{context}: the first call's"),
            None => {
                let rebuilt: Vec<(String, String)> = told
                    .messages
                    .iter()
                    .map(|((query, _), messages)| {
                        let texts = messages.iter().map(|message| format!("{} ", message.text));
                        (titles[*query].to_owned(), texts.collect())
                    })
                    .collect();
                assert_eq!(
                    rebuilt,
                    query_posts(argv[1], &called.posts),
                    "{context}: the queries' warnings"
                );
                first = Some(told.messages);
            }
        }
    }
    first.expect("a call")
}

/// The calls of a search without rounds: the first writes the queries' warnings (outfmt 6), the
/// others begin with BLAST XML or the archive, or write nothing else.
const CALLS: [&[&str]; 6] = [
    &["6"],
    &["6", "5"],
    &["5", "6"],
    &["11", "6"],
    &["5"],
    &["11"],
];

/// The programs without rounds, and whether the query and the subject are proteins.
const PROGRAMS: [(&str, bool, bool); 5] = [
    ("blastn", false, false),
    ("blastp", true, true),
    ("blastx", false, true),
    ("tblastn", true, false),
    ("tblastx", false, false),
];

/// The subject file of a search: of proteins or of nucleotides.
fn subject(protein: bool) -> TempFasta {
    let letters = match protein {
        true => drawn_protein(3, 300),
        false => fixture_sequence("LC738884.fasta")[..3_000].to_vec(),
    };
    TempFasta::new("query_messages_subject.fa", &[("s1", &letters)])
}

/// `letters` with an O at each of `places`.
fn with_o(mut letters: Vec<u8>, places: &[usize]) -> Vec<u8> {
    for &place in places {
        letters[place] = b'O';
    }
    letters
}

/// The titles and letters of the queries of a search: a query with letters, one of N or X, one
/// without letters, and one with letters; between the last two, for proteins, two with O.
fn queries(protein: bool) -> Vec<(&'static str, Vec<u8>)> {
    if !protein {
        let genome = fixture_sequence("LC738884.fasta");
        return vec![
            ("r0", genome[..120].to_vec()),
            ("r1", vec![b'N'; 120]),
            ("r2", Vec::new()),
            ("r3", genome[600..720].to_vec()),
        ];
    }
    vec![
        ("r0", drawn_protein(3, 120)),
        ("r1", vec![b'X'; 120]),
        ("r2", Vec::new()),
        ("r3", with_o(drawn_protein(5, 120), &[0, 119])),
        (
            "r4",
            with_o(drawn_protein(7, 120), &[60]).to_ascii_lowercase(),
        ),
        ("r5", drawn_protein(9, 120)),
    ]
}

/// `assert_messages` of `program` for `records` with `options`, and which queries have messages.
fn queries_with_messages(
    program: &str,
    protein_subject: bool,
    records: &[(&str, Vec<u8>)],
    titles: &[&str],
    options: &[&str],
) -> Vec<(usize, Vec<SearchMessage>)> {
    let borrowed: Vec<(&str, &[u8])> = records
        .iter()
        .map(|(title, letters)| (*title, letters.as_slice()))
        .collect();
    let query = TempFasta::new("query_messages_query.fa", &borrowed);
    let subject = subject(protein_subject);
    let (query, subject) = (query.0.display(), subject.0.display());
    let (query, subject) = (query.to_string(), subject.to_string());
    let mut argv = vec!["losat", program, "-query", &query, "-subject", &subject];
    argv.extend_from_slice(options);
    assert_messages(&argv, titles, &CALLS, false)
        .into_iter()
        .map(|((query, round), messages)| {
            assert_eq!(round, 0, "{program} has no rounds");
            (query, messages)
        })
        .collect()
}

/// The queries of a list of `queries_with_messages`.
fn places(told: &[(usize, Vec<SearchMessage>)]) -> Vec<usize> {
    told.iter().map(|(query, _)| *query).collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
/// One query batch. A translated query of N in a batch with a valid query has no message, in NCBI
/// either.
#[test]
fn the_messages_are_the_queries_warnings_whichever_formats_are_asked() {
    for (program, protein, protein_subject) in PROGRAMS {
        let records = queries(protein);
        let titles: Vec<&str> = records.iter().map(|(title, _)| *title).collect();
        let told = queries_with_messages(program, protein_subject, &records, &titles, &[]);
        let expected: &[usize] = match program {
            "blastn" => &[1, 2],
            "blastx" | "tblastx" => &[2],
            _ => &[1, 2, 3, 4],
        };
        assert_eq!(places(&told), expected, "{program}");
        assert!(told.iter().all(|(_, messages)| messages.len() == 1));
    }
}

/// Two messages of one query: IDENTITY's reset, which every query of the first batch has, beside
/// the query's own.
#[test]
fn the_messages_of_one_query_are_separate() {
    for program in ["blastp", "tblastn"] {
        let records = queries(true);
        let titles: Vec<&str> = records.iter().map(|(title, _)| *title).collect();
        let options = ["-matrix", "IDENTITY"];
        let told = queries_with_messages(program, program == "blastp", &records, &titles, &options);
        let counts: Vec<usize> = told.iter().map(|(_, messages)| messages.len()).collect();
        assert_eq!(places(&told), [0, 1, 2, 3, 4, 5], "{program}");
        assert_eq!(counts, [1, 2, 2, 2, 2, 1], "{program}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-460
/// `-query_loc` skips the record `short`: the queries are numbered among the searched ones. The
/// record that ends where the range starts is searched, without letters.
#[test]
fn a_record_that_query_loc_skips_is_not_counted() {
    for (program, protein, protein_subject) in PROGRAMS {
        let all = queries(protein);
        let last = if protein { 3 } else { 0 };
        let mut o = all[last].1.clone();
        if protein {
            o = with_o(o, &[70]);
        }
        let records = [
            ("long", all[0].1.clone()),
            ("short", all[0].1[..30].to_vec()),
            ("ends", all[0].1[..60].to_vec()),
            ("last", o),
        ];
        let told = queries_with_messages(
            program,
            protein_subject,
            &records,
            &["long", "ends", "last"],
            &["-query_loc", "61-120"],
        );
        let expected: &[usize] = if protein { &[1, 2] } else { &[1] };
        assert_eq!(places(&told), expected, "{program}");
    }
}

/// Later query batches count from the run's first query, and a translated query of N alone in its
/// batch, which is then not searched, has a message. IDENTITY's reset is the first batch's.
#[test]
fn the_queries_of_later_batches_are_counted_from_the_first_query() {
    let test = "the_queries_of_later_batches_are_counted_from_the_first_query";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "100")]) {
        return;
    }
    for (program, protein, protein_subject) in PROGRAMS {
        let records = queries(protein);
        let titles: Vec<&str> = records.iter().map(|(title, _)| *title).collect();
        let told = queries_with_messages(program, protein_subject, &records, &titles, &[]);
        let expected: &[usize] = if protein { &[1, 2, 3, 4] } else { &[1, 2] };
        assert_eq!(places(&told), expected, "{program}");
        if protein {
            let options = ["-matrix", "IDENTITY"];
            let told = queries_with_messages(program, protein_subject, &records, &titles, &options);
            assert_eq!(places(&told), [0, 1, 2, 3, 4], "{program} IDENTITY");
            assert!(told.iter().all(|(_, messages)| messages.len() == 1));
        }
    }
}

/// blastp's search in blocks of queries (`x_query_blocks.rs`), which a call with the hit records
/// and writers takes for these 90,000 letters: a block's queries count from the run's first. The
/// call without the hit records searches all queries at once (`x_query_block_plan`).
#[test]
fn the_queries_of_blastps_later_blocks_are_counted_from_the_first_query() {
    let titles: Vec<String> = (0..30).map(|index| format!("b{index}")).collect();
    let records: Vec<(&str, Vec<u8>)> = titles
        .iter()
        .enumerate()
        .map(|(index, title)| {
            let letters = drawn_protein(100 + index as u64, 3_000);
            match index {
                0 | 12 | 29 => (title.as_str(), with_o(letters, &[index])),
                _ => (title.as_str(), letters),
            }
        })
        .collect();
    let borrowed: Vec<(&str, &[u8])> = records
        .iter()
        .map(|(title, letters)| (*title, letters.as_slice()))
        .collect();
    let query = TempFasta::new("query_messages_blocks.faa", &borrowed);
    let subject = TempFasta::new(
        "query_messages_block_subject.faa",
        &[("s1", &records[25].1)],
    );
    let (query, subject) = (
        query.0.display().to_string(),
        subject.0.display().to_string(),
    );
    let argv = [
        "losat", "blastp", "-query", &query, "-subject", &subject, "-evalue", "1e-10",
    ];
    let titles: Vec<&str> = titles.iter().map(String::as_str).collect();
    let calls: [&[&str]; 3] = [&["6"], &["6", "5"], &["5"]];
    let blocks = assert_messages(&argv, &titles, &calls, true);
    let whole = assert_messages(&argv, &titles, &calls, false);
    assert_eq!(blocks, whole, "the search of all queries");
    let queries: Vec<usize> = blocks.iter().map(|((query, _), _)| *query).collect();
    assert_eq!(queries, [0, 12, 29]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:250-285
/// psiblast's rounds: a query with messages has them in each round, as its warnings, and from the
/// second round on every query has those of its PSSM's set-up (NCBI BLAST+ 2.17.0, probe of
/// 2026-12-30). A search of one round (`-num_iterations 1`) has no `round_begin`.
#[test]
fn psiblast_gives_a_querys_messages_in_each_round() {
    let first = drawn_protein(3, 200);
    let last = drawn_protein(5, 200);
    let query = TempFasta::new(
        "query_messages_rounds.faa",
        &[
            ("r0", &with_o(first.clone(), &[4])),
            ("r1", &first),
            ("r2", &with_o(last.clone(), &[0, 199])),
        ],
    );
    let subject = TempFasta::new(
        "query_messages_rounds_subject.faa",
        &[("s1", &first), ("s2", &last)],
    );
    let (query, subject) = (
        query.0.display().to_string(),
        subject.0.display().to_string(),
    );
    for (rounds, expected) in [
        ("1", &[(0, 0), (2, 0)][..]),
        ("2", &[(0, 1), (0, 2), (1, 2), (2, 1), (2, 2)]),
    ] {
        let argv = [
            "losat",
            "psiblast",
            "-query",
            &query,
            "-subject",
            &subject,
            "-num_iterations",
            rounds,
        ];
        let calls: [&[&str]; 4] = [&["6"], &["6", "7"], &["7", "6"], &["5"]];
        let told = assert_messages(&argv, &["r0", "r1", "r2"], &calls, false);
        let places: Vec<(usize, u32)> = told.iter().map(|(place, _)| *place).collect();
        assert_eq!(places, expected, "-num_iterations {rounds}");
    }
}
