//! A `-db` call of outfmt 5, whose scope NCBI's formatter keeps for the run, beside formats whose
//! scope holds one query batch, under `-parse_deflines` with two queries of one id in two batches
//! (line RG-XT item X7-2h V1): each format of the call writes as its command line alone, LOSAT
//! Web's call (outfmt 5 its own, failing the call, the others failing alone) and the library's
//! (every format failing the call), in either order, and the later search of the formats of one
//! batch's scope gives their queries' warnings to their receivers.

use super::support::{
    assert_later_receivers_as_alone, assert_receivers_as_alone, search_called, search_called_on,
    search_refusing, search_refusing_posts, TempFasta,
};
use crate::api::local_blast::{FormatObserver, HspIndex};
use crate::lib_child_support;
use crate::report::blast_xml::XmlStats;

/// The formats of LOSAT Web's call of an argv of `-outfmt 5` (the argv's own first, failing the
/// call; the outfmt 0, 6 and 7 and the archive that LOSAT Web writes for every run failing alone),
/// and the library's call of outfmt 6 and 5, every format failing the call.
const CALLS: [&[(&str, bool)]; 2] = [
    &[
        ("5", false),
        ("6", true),
        ("7", true),
        ("11", true),
        ("0", true),
    ],
    &[("6", false), ("5", false)],
];

/// Each call of `CALLS` of the command line `argv` ends well and refuses nothing, and each of its
/// formats holds the bytes of the format's command line alone (`search_refusing`, a call of the
/// format alone failing the call).
fn assert_calls_as_alone(argv: &[&str]) {
    for formats in CALLS {
        let alone: Vec<Vec<u8>> = formats
            .iter()
            .map(|&(outfmt, _)| {
                let (result, mut sinks, _) = search_refusing(argv, &[(outfmt, false)]);
                assert_eq!(result, Ok(()), "{argv:?}: outfmt {outfmt} alone");
                sinks.remove(0)
            })
            .collect();
        let (result, sinks, refused) = search_refusing(argv, formats);
        assert_eq!(result, Ok(()), "{argv:?}: the call of {formats:?}");
        assert_eq!(
            refused,
            vec![None; formats.len()],
            "{argv:?}: the call of {formats:?} refuses nothing"
        );
        for ((&(outfmt, _), sink), alone) in formats.iter().zip(&sinks).zip(&alone) {
            assert!(
                sink == alone,
                "{argv:?}: outfmt {outfmt} of the call of {formats:?} as alone:\n{}\nalone:\n{}",
                String::from_utf8_lossy(sink),
                String::from_utf8_lossy(alone)
            );
        }
    }
}

/// [`assert_calls_as_alone`] of `program` against `db` for each query file of `queries` (under
/// `tests/db_search/q1c/`), with `-parse_deflines`, in a child of the test binary with
/// `BATCH_SIZE=1` (each query a batch of its own), the rows `db.pd.q1c.*.dup2.b1.*` and
/// `db.pd.u1e.*.ivs.b1.*`: the second `lcl|dup2` (or `lcl|u1`) repeats an earlier batch's query,
/// which outfmt 5 alone reads in the earlier record's letters and shows with its title (NCBI's
/// formatter keeps the run's scope for it), and the other formats alone read as itself (their
/// scope holds its batch alone). Until then the call read every format's queries with outfmt 5's
/// scope, so outfmt 0, 6, 7 and 11 showed the earlier query for the later one.
fn assert_two_batches_of_one_id_as_alone(test: &str, program: &str, db: &str, queries: &[&str]) {
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for query in queries {
        let query = format!("tests/db_search/q1c/{query}");
        let argv = [
            "losat",
            program,
            "-db",
            db,
            "-query",
            &query,
            "-parse_deflines",
        ];
        assert_calls_as_alone(&argv);
    }
}

#[test]
fn blastp_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone() {
    assert_two_batches_of_one_id_as_alone(
        "blastp_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone",
        "blastp",
        "tests/db_search/bslice",
        &["dup2_bp.faa", "u1e_ivs_bp.faa"],
    );
}

#[test]
fn blastn_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone() {
    assert_two_batches_of_one_id_as_alone(
        "blastn_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone",
        "blastn",
        "tests/db_search/nslice",
        &["dup2_bn.fna"],
    );
}

#[test]
fn blastx_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone() {
    assert_two_batches_of_one_id_as_alone(
        "blastx_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone",
        "blastx",
        "tests/db_search/bslice",
        &["dup2_bx.fna"],
    );
}

#[test]
fn tblastn_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone() {
    assert_two_batches_of_one_id_as_alone(
        "tblastn_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone",
        "tblastn",
        "tests/db_search/tslice",
        &["dup2_tn.faa", "u1e_ivs_tn.faa"],
    );
}

#[test]
fn tblastx_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone() {
    assert_two_batches_of_one_id_as_alone(
        "tblastx_formats_beside_outfmt_5_read_a_later_batchs_repeat_as_alone",
        "tblastx",
        "tests/db_search/xslice",
        &["dup2_tx.fna"],
    );
}

/// The programs' `-db` searches of the rows `db.pd.q1c.*.dup2.b1.*`: the program, its database and
/// its query file of two records `lcl|dup2` (under `tests/db_search/q1c/`).
const DUP2: [(&str, &str, &str); 5] = [
    ("blastp", "tests/db_search/bslice", "dup2_bp.faa"),
    ("blastn", "tests/db_search/nslice", "dup2_bn.fna"),
    ("blastx", "tests/db_search/bslice", "dup2_bx.fna"),
    ("tblastn", "tests/db_search/tslice", "dup2_tn.faa"),
    ("tblastx", "tests/db_search/xslice", "dup2_tx.fna"),
];

/// The records of the FASTA file `path` (of the crate): each title and its letters.
fn records_of(path: &str) -> Vec<(String, Vec<u8>)> {
    let text = std::fs::read_to_string(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(path))
        .expect(path);
    text.split('>')
        .filter(|record| !record.is_empty())
        .map(|record| {
            let (title, letters) = record.split_once('\n').unwrap_or((record, ""));
            let letters = letters.lines().flat_map(|line| line.trim().bytes());
            (title.to_owned(), letters.collect())
        })
        .collect()
}

/// The argv of `program`'s `-db db` search of `query` under `-parse_deflines`.
fn argv_of<'a>(program: &'a str, db: &'a str, query: &'a str) -> [&'a str; 7] {
    [
        "losat",
        program,
        "-db",
        db,
        "-query",
        query,
        "-parse_deflines",
    ]
}

/// Whether `bytes` hold `part`.
fn holds(bytes: &[u8], part: &[u8]) -> bool {
    part.is_empty() || bytes.windows(part.len()).any(|window| window == part)
}

/// The lines of `alone` (a format's run alone's posts) that `first` (the first format's) lacks.
fn lines_beside(alone: &[u8], first: &[u8]) -> Vec<u8> {
    let first: Vec<&[u8]> = first.split_inclusive(|&byte| byte == b'\n').collect();
    alone
        .split_inclusive(|&byte| byte == b'\n')
        .filter(|line| !first.contains(line))
        .flatten()
        .copied()
        .collect()
}

/// LOSAT Web's call of the argv `argv`'s `-outfmt 5` with outfmt 6 and 0, which takes the later
/// formats' warnings (`ReportOutputs::later_warnings`): its posts are outfmt 5's run alone's, and
/// each later format's receiver holds what its run alone posts beside those, the queries' warnings
/// of its reports (`ReportOutputs::later_search`: the later search of the formats of one batch's
/// scope writes them to their receivers, its first format's too).
fn assert_later_warnings_as_alone(argv: &[&str]) {
    let (_, _, _, xml_posts) = search_refusing_posts(argv, &[("5", false)]);
    let formats = [("5", false), ("6", true), ("0", true)];
    let mut later = vec![Vec::new(); formats.len()];
    let called = search_called(argv, &formats, false, Some(&mut later), None);
    assert_eq!(called.result, Ok(()), "{argv:?}: the call");
    assert_eq!(
        called.refused,
        [None, None, None],
        "{argv:?}: the call refuses nothing"
    );
    assert_eq!(
        String::from_utf8_lossy(&called.posts),
        String::from_utf8_lossy(&xml_posts),
        "{argv:?}: the call's posts as outfmt 5's alone"
    );
    assert_eq!(later[0], b"", "{argv:?}: outfmt 5 gives none");
    for (at, outfmt) in [(1, "6"), (2, "0")] {
        let (_, _, _, alone) = search_refusing_posts(argv, &[(outfmt, false)]);
        let added = lines_beside(&alone, &xml_posts);
        assert!(!added.is_empty(), "{argv:?}: outfmt {outfmt} alone warns");
        assert_eq!(
            String::from_utf8_lossy(&later[at]),
            String::from_utf8_lossy(&added),
            "{argv:?}: outfmt {outfmt}'s receiver as its run alone's posts"
        );
    }
}

// The queries' warnings of the later search of outfmt 5's call (each program, `BATCH_SIZE=1`): a
// query without letters before the repeat of `lcl|dup2` in the second batch, whose warning
// (`Sequence contains no data`) outfmt 6 and 0 alone post and outfmt 5 alone does not. Until then
// they went to the later search's diagnostics, which the call drops (BLASTX wrote them with the
// first format of that search; review RV-V1 findings 2 and 6).
#[test]
fn the_later_search_gives_its_formats_query_warnings_to_their_receivers() {
    let test = "the_later_search_gives_its_formats_query_warnings_to_their_receivers";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for (program, db, query) in DUP2 {
        let records = records_of(&format!("tests/db_search/q1c/{query}"));
        let fasta = TempFasta::new(
            &format!("scope_spans_later_warnings_{program}.fa"),
            &[
                (records[0].0.as_str(), records[0].1.as_slice()),
                ("lcl|qempty no letters", &b""[..]),
                (records[1].0.as_str(), records[1].1.as_slice()),
            ],
        );
        let query = fasta.0.display().to_string();
        assert_later_warnings_as_alone(&argv_of(program, db, &query));
    }
}

// NCBI's archive writer posts each byte of a title that its stream replaces (`Bad char [0x81] in
// string at line N`): here the first query's, which the archive's request holds. In a call of
// outfmt 5 (its own), 11 and 6 whose second batch repeats an earlier batch's query
// (`BATCH_SIZE=1`, each program's `dup2` rows), the archive is the first format of the later search:
// what its run alone posts beside outfmt 5's run alone is in the archive's receiver
// (`later_search`, line WUX D-42-2) or, without receivers, nowhere: the call's diagnostics are
// outfmt 5's run alone's (`OWNER_DECISIONS.d/2285.md`, the row of `ReportOutputs::call_posts`).
#[test]
fn the_archive_of_the_later_search_posts_as_alone() {
    let test = "the_archive_of_the_later_search_posts_as_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for (program, db, query) in DUP2 {
        let records = records_of(&format!("tests/db_search/q1c/{query}"));
        let mut text = b">lcl|dup2 first x\x81y title\n".to_vec();
        text.extend_from_slice(&records[0].1);
        text.extend_from_slice(b"\n>lcl|dup2 second\n");
        text.extend_from_slice(&records[1].1);
        text.push(b'\n');
        let fasta = TempFasta(super::support::temp_path(&format!(
            "scope_spans_archive_{program}.fa"
        )));
        std::fs::write(&fasta.0, text).expect("the query file");
        let query = fasta.0.display().to_string();
        let argv = argv_of(program, db, &query);
        let (xml, _, _, xml_posts) = search_refusing_posts(&argv, &[("5", false)]);
        assert_eq!(xml, Ok(()), "{program}: outfmt 5 alone");
        let (archive, _, _, archive_posts) = search_refusing_posts(&argv, &[("11", false)]);
        assert_eq!(archive, Ok(()), "{program}: outfmt 11 alone");
        let beside = lines_beside(&archive_posts, &xml_posts);
        assert!(
            holds(&beside, b"Bad char"),
            "{program}: the archive alone posts its bytes: {}\noutfmt 5 alone: {}",
            String::from_utf8_lossy(&archive_posts),
            String::from_utf8_lossy(&xml_posts)
        );
        let formats = [("5", false), ("11", true), ("6", true)];
        for receives in [true, false] {
            let mut later = vec![Vec::new(); formats.len()];
            let called = search_called(
                &argv,
                &formats,
                false,
                receives.then_some(&mut later[..]),
                None,
            );
            assert_eq!(called.result, Ok(()), "{program}: the call");
            assert_eq!(called.refused, [None, None, None], "{program}");
            for line in xml_posts.split_inclusive(|&byte| byte == b'\n') {
                assert!(holds(&called.posts, line), "{program}: outfmt 5's posts");
            }
            if !receives {
                assert_eq!(
                    String::from_utf8_lossy(&called.posts),
                    String::from_utf8_lossy(&xml_posts),
                    "{program}: the diagnostics of a call without receivers"
                );
                continue;
            }
            for line in beside.split_inclusive(|&byte| byte == b'\n') {
                // Line WUX's receivers of the archive's posts (#2072, D-42-2): the archive, a
                // later format of the call at the later search's first place too, gives them to
                // its receiver (`local_blast::later_receivers`, `later_search`).
                assert!(
                    holds(&later[1], line),
                    "{program}: the archive's post {:?} in its receiver: {}",
                    String::from_utf8_lossy(line),
                    String::from_utf8_lossy(&later[1])
                );
            }
        }
    }
}

// Of a call whose second batch repeats an earlier batch's query (`BATCH_SIZE=1`), the first format
// of the later search too gives what only its own run writes to its receiver and not to the
// call's diagnostics, whose lines the caller counts as every format's: here a table's warning of
// a taxonomy database that is not there, the archive's posts of the replaced bytes of a title,
// and the queries' result warnings. With the lines of every format's run, each receiver is its
// format's run alone's text, line by line (line WQA's walk F2, review of PR #2426, L3,
// 2026-12-26: a third format's same warning came twice).
#[test]
fn the_later_search_gives_its_first_formats_own_lines_to_its_receiver() {
    let test = "the_later_search_gives_its_first_formats_own_lines_to_its_receiver";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for (program, db, query) in DUP2 {
        let records = records_of(&format!("tests/db_search/q1c/{query}"));
        let mut text = b">lcl|dup2 first x\x81y title\n".to_vec();
        text.extend_from_slice(&records[0].1);
        text.extend_from_slice(b"\n>lcl|qempty no letters\n>lcl|dup2 second\n");
        text.extend_from_slice(&records[1].1);
        text.push(b'\n');
        let fasta = TempFasta(super::support::temp_path(&format!(
            "scope_spans_first_own_{program}.fa"
        )));
        std::fs::write(&fasta.0, text).expect("the query file");
        let query = fasta.0.display().to_string();
        let argv = argv_of(program, db, &query);
        let (six, seven) = ("6 qseqid sscinames", "7 qseqid sscinames");
        let twenty = "20 qseqid sscinames";
        for (formats, own) in [
            (["5", six, seven, "11"], &b"axonomy"[..]),
            (["5", twenty, seven, "11"], b"axonomy"),
            (["5", "11", six, "0"], b"Bad char"),
        ] {
            let later = assert_later_receivers_as_alone(&argv, &formats);
            assert!(
                holds(&later[1], own),
                "{program} {formats:?}: {}",
                String::from_utf8_lossy(&later[1])
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2236
// The formatter that a format's prolog (outfmt 20) or epilog (outfmt 7) makes warns of a taxonomy
// database that is not there, as each query's does: a line of that format's run alone, which its
// receiver holds at any place among the call's formats (BLASTX's went to the diagnostics from the
// first format and nowhere from a later one: line WQA's walk F2, 2026-12-27; the other programs'
// outfmt 20 wrote its prolog's to the diagnostics at any place: line PSIR, 2026-12-29).
#[test]
fn the_receivers_hold_the_warnings_of_prologs_and_epilogs() {
    let (six, seven) = ("6 qseqid sscinames", "7 qseqid sscinames");
    let twenty = "20 qseqid sscinames";
    for (program, db, query) in DUP2 {
        let query = format!("tests/db_search/q1c/{query}");
        let argv = ["losat", program, "-db", db, "-query", &query];
        for formats in [
            [seven, six, twenty],
            [twenty, six, seven],
            ["0", twenty, seven],
            // The archive saves no prolog's warning: its bytes are its run alone's.
            [twenty, six, "11"],
            [six, twenty, "11"],
        ] {
            assert_later_receivers_as_alone(&argv, &formats);
        }
    }
}

/// An observer that keeps each query's statistics and the formats whose HSPs it is told of.
#[derive(Default)]
struct Seen {
    stats: Vec<(usize, XmlStats)>,
    formats: Vec<usize>,
}

impl FormatObserver for Seen {
    fn hsp_begin(&mut self, format: usize, _hsp: HspIndex) {
        if !self.formats.contains(&format) {
            self.formats.push(format);
        }
    }

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.stats.push((q_idx, stats));
    }
}

/// The query file of the split calls of the statistics' tests (blastp, `BATCH_SIZE=50`): the first
/// `lcl|dup2` cut to 50 letters fills the first batch, and the second batch is another query and
/// the second `lcl|dup2`, which outfmt 5 reads past its earlier record's end, an invalid context,
/// and outfmt 6 as its own 146 letters.
fn statistics_queries() -> TempFasta {
    let (_, _, query) = DUP2[0];
    let records = records_of(&format!("tests/db_search/q1c/{query}"));
    TempFasta::new(
        "scope_spans_statistics.faa",
        &[
            (records[0].0.as_str(), &records[0].1[..50]),
            ("lcl|qc another query", &records[1].1[..20]),
            (records[1].0.as_str(), records[1].1.as_slice()),
        ],
    )
}

// A call whose outfmt 5 and outfmt 6 read the repeat of `lcl|dup2` in the second batch apart
// (`statistics_queries`): its observer gets the statistics of each query of the search of outfmt 6,
// the call's second format, once per query, with the HSPs of outfmt 6, whose rows the call's one
// hit list marks (`FormatObserver::query_stats`, `ReportOutputs::hits`; one producer of the records
// and their statistics, review RV-V1b finding 1: round 1 gave outfmt 5's statistics beside them).
#[test]
fn the_split_call_gives_the_statistics_and_the_hits_of_the_rows() {
    let test = "the_split_call_gives_the_statistics_and_the_hits_of_the_rows";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "50")]) {
        return;
    }
    let (program, db, _) = DUP2[0];
    let fasta = statistics_queries();
    let query = fasta.0.display().to_string();
    let argv = argv_of(program, db, &query);
    let mut xml = Seen::default();
    let called = search_called(&argv, &[("5", false)], true, None, Some(&mut xml));
    assert_eq!(called.result, Ok(()), "outfmt 5 alone");
    let mut tabular = Seen::default();
    let called = search_called(&argv, &[("6", false)], true, None, Some(&mut tabular));
    assert_eq!(called.result, Ok(()), "outfmt 6 alone");
    assert_ne!(xml.stats, tabular.stats, "the two reads differ");
    let mut seen = Seen::default();
    let called = search_called(
        &argv,
        &[("5", false), ("6", false)],
        true,
        None,
        Some(&mut seen),
    );
    assert_eq!(called.result, Ok(()), "the call");
    assert_eq!(called.hit_lists, 1, "one hit list");
    assert_eq!(seen.stats.len(), 3, "once per query");
    assert_eq!(
        seen.stats, tabular.stats,
        "the statistics of outfmt 6's search"
    );
    assert_eq!(seen.formats, [1], "the HSPs of outfmt 6");
}

// `api::run_collect` of outfmt 5 and 6 on `statistics_queries`: the HSP records and each query's
// statistics (`Outcome::query_stats`, `rounds`) are those of `run_collect` of outfmt 6 alone, the
// search they come from; the second `lcl|dup2` has records and statistics (review RV-V1b finding
// 1: round 1 gave it outfmt 5's, `None`, beside the five records of outfmt 6).
#[test]
fn run_collect_of_a_split_call_gives_the_statistics_of_its_records() {
    let test = "run_collect_of_a_split_call_gives_the_statistics_of_its_records";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "50")]) {
        return;
    }
    let (_, db, _) = DUP2[0];
    let fasta = statistics_queries();
    let search = crate::api::validate(crate::api::Program::Blastp, &["-parse_deflines"]).unwrap();
    let bytes = std::fs::read(&fasta.0).unwrap();
    let (records, _) = crate::api::read_inputs(&search, &bytes, b"").unwrap();
    let query = fasta.0.display().to_string();
    let inputs = crate::api::Inputs::database(&records, db).named(&query, "ignored");
    let alone = crate::api::run_collect(&search, inputs, &["6"]).unwrap();
    let call = crate::api::run_collect(&search, inputs, &["5", "6"]).unwrap();
    assert!(
        alone.hsps.iter().any(|record| record.q_idx == 2),
        "the second lcl|dup2 has records"
    );
    assert_eq!(call.hsps, alone.hsps, "outfmt 6's records");
    assert!(
        call.query_stats[2].is_some(),
        "statistics beside its records"
    );
    assert_eq!(
        call.query_stats, alone.query_stats,
        "the records' statistics"
    );
    assert_eq!(call.rounds, alone.rounds, "the records' rounds");
}

/// The openings of a search's database (`common::database::SEARCH_OPENINGS`) and of the names of
/// its `-db` list alone for their records (`seqdb::NAME_OPENINGS`) that `call` makes in this
/// process.
fn openings(call: impl FnOnce()) -> [usize; 2] {
    use std::sync::atomic::Ordering::Relaxed;
    let counters = [
        &crate::algorithm::common::database::SEARCH_OPENINGS,
        &crate::seqdb::NAME_OPENINGS,
    ];
    let before = counters.map(|counter| counter.load(Relaxed));
    call();
    [0, 1].map(|at| counters[at].load(Relaxed) - before[at])
}

/// The searches that `call` makes in this process: each opens its database
/// (`common::database::SEARCH_OPENINGS`) or reads the one its call holds
/// (`seqdb::held::HELD_SEARCHES`, line LIB-SESSION `Held`).
fn searches(call: impl FnOnce()) -> usize {
    use std::sync::atomic::Ordering::Relaxed;
    let held = &crate::seqdb::held::HELD_SEARCHES;
    let before = held.load(Relaxed);
    let [opened, _] = openings(call);
    opened + held.load(Relaxed) - before
}

// BLASTN's mixer sizes the first batch from the database's total (no `BATCH_SIZE`: 5,000 letters
// here), which the call reads where a record meets an earlier one: two `lcl|dup2` of 400 letters
// in the first batch, one search; the first 5,200 letters long, the second in the next batch, the
// formats of each span apart. The call opens its database once (line LIB-SESSION `Held`,
// `api::held`): the first search takes the opening of the size (`HeldBlastn::total_length`) and
// the later search reads it, as each format's run alone opens it once; each format writes as its
// run alone. Until then the call opened it once per search (and before line RG-XT item X7-2h V1,
// for the size too). A `-db` of two names (the database's twice) opens each name alone once for
// its record, as each format's run alone (`SeqDb::read_name_records` keeps the records that the
// size read, `common::database::names_total_length`, and the held database keeps them,
// `seqdb::held`).
#[test]
fn a_blastn_call_opens_its_database_once() {
    assert_call_opens_its_database_once_per_search(
        "a_blastn_call_opens_its_database_once",
        DUP2[1],
        &[],
        true,
    );
}

// A BLASTX call opens its database once, and each name of a `-db` of two names once (line
// LIB-SESSION `Held`, `blastx::database::HeldBlastx`; the names' records stay with the held
// database, `seqdb::held`). Red before: where the second `lcl|dup2` is in the second batch of
// 10,002 letters, outfmt 5 and the other formats are two searches, and each opened the database
// and both names again (2 and 4 openings, not 1 and 2).
#[test]
fn a_blastx_call_opens_its_database_once() {
    assert_call_opens_its_database_once_per_search(
        "a_blastx_call_opens_its_database_once",
        DUP2[2],
        &[],
        true,
    );
}

// The same call of BLASTN's application running a TBLASTX strategy (`-import_search_strategy`,
// the TBLASTX search of `tests/db_search/xslice` with `-db` and `-query` given): its mixer sizes
// the first batch as BLASTN's own (`tblastx::blast_engine::library_batch_sizes`), and the call
// opens its database once (line LIB-SESSION `Held`, `tblastx::blast_engine::HeldTblastx`): the first
// search takes the opening of the size (`HeldTblastx::total_length`) and the later search reads
// it. Until then the call opened it once per search (and before line RG-XT item X7-2h's review
// RV-PR2 finding m3 (i), for the size too).
#[test]
fn a_tblastx_strategy_call_of_blastn_opens_its_database_once() {
    let (_, db, query) = DUP2[4];
    assert_call_opens_its_database_once_per_search(
        "a_tblastx_strategy_call_of_blastn_opens_its_database_once",
        ("blastn", db, query),
        &[
            "-import_search_strategy",
            "tests/fixtures/strategy/import/ss/tblastx.db.ss",
        ],
        true,
    );
}

// A TBLASTX call searched apart opens its database once, as BLASTN's
// (`a_blastn_call_opens_its_database_once`; line LIB-SESSION `Held`,
// `tblastx::blast_engine::HeldTblastx`): the later search reads the opening of the first, and each
// format writes as its run alone. Until then the call opened it once per search.
#[test]
fn a_tblastx_call_opens_its_database_once() {
    assert_call_opens_its_database_once_per_search(
        "a_tblastx_call_opens_its_database_once",
        DUP2[4],
        &[],
        true,
    );
}

// The runs alone of the formats that a call's search cannot serve
// (`ReportOutputs::search_formats_alone`) read the call's held database (line LIB-SESSION `Held`):
// the call of `diverge.rs`'s K12, whose search fails for the run after its opening
// (`PRE_FETCH_SEQS_LIMIT`, `check_prefetch_environment`), so that each of its four formats takes
// its run alone, opens the database once for its five searches. That test compares what each
// format writes with its command line alone. (K10's call opens it again: BLASTN's search, refused
// right after its opening, gives no database back.)
#[test]
fn the_runs_alone_of_a_calls_formats_read_its_one_opening() {
    let test = "the_runs_alone_of_a_calls_formats_read_its_one_opening";
    if !lib_child_support::in_child(module_path!(), test, &[("PRE_FETCH_SEQS_LIMIT", "abc")]) {
        return;
    }
    let argv = [
        "losat",
        "blastx",
        "-db",
        "tests/db_search/bslice",
        "-query",
        "tests/db_search/bslice_q.fna",
    ];
    let formats = ["11", "6", "7", "0"].map(|outfmt| (outfmt, true));
    let mut opened = 0;
    let searched = searches(|| {
        [opened, _] = openings(|| {
            let called = super::support::search_owned(&argv, &formats, false, None, None);
            assert_eq!(called.result, Ok(()));
            let refused = called.refused.iter().map(Option::is_some);
            assert!(refused.eq([false, true, true, true]));
        });
    });
    assert_eq!((opened, searched), (1, 5));
}

/// The openings of the calls of `CALLS` of `program` against `db` (once and as a `-db` of two
/// names) for the query file `query`'s two `lcl|dup2` (under `tests/db_search/q1c/`), the first
/// as it is (one batch, one search) and as long as a batch of `program` (`GetQueryBatchSize`: two
/// batches, two searches), with the words `more` (a strategy to import), in a child of the test
/// binary `test` without `BATCH_SIZE`: each format alone opens the database once and each name of
/// the list once, the call once per search, or once where its searches read the call's database
/// (`per_call`: `api::held`), and each format writes as its run alone (`assert_calls_as_alone`).
fn assert_call_opens_its_database_once_per_search(
    test: &str,
    (program, db, query): (&str, &str, &str),
    more: &[&str],
    per_call: bool,
) {
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let twice = format!("{db} {db}");
    let records = records_of(&format!("tests/db_search/q1c/{query}"));
    let batch = match program {
        "blastn" => 5000,
        "blastx" | "tblastx" => 10002,
        "tblastn" => 20000,
        _ => panic!("no batch size of {program}"),
    };
    let long = records[0].1.repeat(batch / records[0].1.len() + 1);
    for (db, names) in [(db, 0), (twice.as_str(), 2)] {
        for (first, searches) in [(records[0].1.clone(), 1), (long.clone(), 2)] {
            let fasta = TempFasta::new(
                "scope_spans_openings.fna",
                &[
                    (records[0].0.as_str(), first.as_slice()),
                    (records[1].0.as_str(), records[1].1.as_slice()),
                ],
            );
            let query = fasta.0.display().to_string();
            let mut argv = argv_of(program, db, &query).to_vec();
            argv.extend_from_slice(more);
            for formats in CALLS {
                for &(outfmt, _) in formats {
                    let alone = openings(|| {
                        let (result, _, _) = search_refusing(&argv, &[(outfmt, false)]);
                        assert_eq!(result, Ok(()), "{db}: outfmt {outfmt} alone");
                    });
                    assert_eq!(
                        alone,
                        [1, names],
                        "{db}: outfmt {outfmt} alone opens the database once"
                    );
                }
                let mut call = [0; 2];
                let searched = self::searches(|| {
                    call = openings(|| {
                        let (result, _, _) = search_refusing(&argv, formats);
                        assert_eq!(result, Ok(()), "{db}: the call of {formats:?}");
                    });
                });
                assert_eq!(searched, searches, "{db}: the searches of {formats:?}");
                let openings = if per_call { 1 } else { searches };
                assert_eq!(
                    call,
                    [openings, names * openings],
                    "{db}: the call of {formats:?}: {searches} search(es)"
                );
            }
            assert_calls_as_alone(&argv);
        }
    }
}

// An imported strategy's warnings (`Overriding ... in saved strategy`) are the first posts of each
// search of a call searched apart (`ReportOutputs::run_records`): the call's diagnostics start with
// them and have them once (`new_posts`), and the archive, a format of the later search, holds them
// as its run alone does. Until then the call's caller wrote them before the call, so no archive
// held them.
#[test]
fn a_call_searched_apart_posts_a_strategys_warnings_once_and_its_archive_holds_them() {
    let test = "a_call_searched_apart_posts_a_strategys_warnings_once_and_its_archive_holds_them";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for (program, db, query) in DUP2 {
        let query = format!("tests/db_search/q1c/{query}");
        let strategy = format!("tests/fixtures/strategy/import/ss/{program}.db.ss");
        let mut argv = argv_of(program, db, &query).to_vec();
        argv.extend_from_slice(&["-import_search_strategy", &strategy]);
        let warnings = ["database/subject", "query"]
            .map(|what| format!("Warning: [{program}] Overriding {what} in saved strategy"));
        let (result, alone, ..) = search_refusing_posts(&argv, &[("11", false)]);
        assert_eq!(result, Ok(()), "{program}: outfmt 11 alone");
        let mut called = None;
        let searches = searches(|| {
            let formats = [("5", false), ("11", false), ("6", false)];
            called = Some(search_refusing_posts(&argv, &formats));
        });
        assert_eq!(searches, 2, "{program}: the call is searched apart");
        let (result, sinks, _, posts) = called.expect("the call ran");
        assert_eq!(result, Ok(()), "{program}: the call");
        assert!(sinks[1] == alone[0], "{program}: the archive as alone");
        let posts = String::from_utf8_lossy(&posts);
        let first: Vec<&str> = posts.lines().take(2).collect();
        assert_eq!(first, warnings, "{program}: the first posts of {posts}");
        // The archive's text wraps its strings.
        let archive = String::from_utf8_lossy(&sinks[1]).replace('\n', "");
        for warning in &warnings {
            let once = [&*posts, archive.as_str()].map(|text| text.matches(warning).count());
            assert_eq!(
                once,
                [1, 1],
                "{program}: {warning} in the posts, the archive"
            );
        }
    }
}

// A call searched apart (`ReportOutputs::search_apart`) whose spans interleave formats that fail
// the call (outfmt 6 and 7 in the first search, at places 0 and 2, outfmt 5 in the later one, at
// place 1; every format failing the call, the library's) fails with the error of the lowest place
// of those with which its searches fail it, also where the first search's error comes in a
// context. Each search
// refuses its formats at `refusing` in their order (its first refusal is its error); the later
// search runs where its format may come before the first search's error. Until then the call
// failed with the first search's error (review RV-PR2 finding N1 of line RG-XT item X7-2h: place
// 2's where outfmt 7 and outfmt 5 refuse in one batch). Each format's refusal is `FailsCall` again
// after the call.
#[test]
fn a_call_searched_apart_fails_with_the_error_of_its_lowest_failing_place() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink, ReportOutputs};
    // (refusing places, the first search's context, the call's error, whether the later search
    // runs)
    let cases: [(&[usize], bool, Option<&str>, bool); 6] = [
        (&[1, 2], false, Some("place 1"), true),
        (&[1, 2], true, Some("place 1"), true),
        (&[2], false, Some("place 2"), true),
        (&[0, 1, 2], false, Some("place 0"), false),
        (&[1], false, Some("place 1"), true),
        (&[], false, None, true),
    ];
    for (refusing, context, expected, later_runs) in cases {
        let mut sinks = vec![Vec::new(); 3];
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: ["6", "5", "7"]
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    sink: OutputSink::Writer(sink),
                    refusal: FormatRefusal::FailsCall,
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let mut searches = Vec::new();
        let result = outputs.search_apart(&mut |search, view| {
            searches.push(search);
            let places: &[usize] = if search == 0 { &[0, 2] } else { &[1] };
            for (format, place) in view.formats.iter_mut().zip(places) {
                let checked = match refusing.contains(place) {
                    false => Ok(()),
                    true => Err(anyhow::anyhow!("place {place}")),
                };
                match format.refusal.check(checked) {
                    Err(error) if context && search == 0 => {
                        return Err(error.context("the first search"));
                    }
                    checked => checked?,
                };
            }
            Ok(())
        });
        let case = format!("{refusing:?}, context {context}");
        let error = result.err().map(|error| match error.chain().last() {
            Some(cause) if error.chain().count() > 1 => cause.to_string(),
            _ => error.to_string(),
        });
        assert_eq!(error.as_deref(), expected, "{case}");
        assert_eq!(searches.len() == 2, later_runs, "{case}: {searches:?}");
        assert!(
            outputs
                .formats
                .iter()
                .all(|format| matches!(format.refusal, FormatRefusal::FailsCall)),
            "{case}: the refusals given back"
        );
    }
}

// An error that replaces a format's error in its search (a format's run alone's error in place of
// LOSAT's refusal of its stop, as BLASTP's `alone_stop_errors` gave it until line RG-XT X7-2h unit
// U1b), given to that format's check, fails the call at that format's place, as the replaced error
// did: the call of
// `a_call_searched_apart_fails_with_the_error_of_its_lowest_failing_place`, whose first search
// replaces its error of place 0 or 2, fails with the error of the lowest place that fails, and
// runs its later search where place 1 may come before. Each format of a search fails the call
// (`FormatRefusal::fails_call`, also `FailsCallAt`), as on the formats given back, and a format
// that fails alone does not. Until then the replacing error of a format whose refusal was
// `FailsCallAt` was not taken (review RVF1 NEW-1 of PR 2105), and unnoted it failed the call first.
#[test]
fn an_error_that_replaces_a_formats_error_fails_the_call_at_its_place() {
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink, ReportOutputs};
    // (refusing places, the call's error, whether the later search runs)
    let cases: [(&[usize], &str, bool); 4] = [
        (&[1, 2], "place 1", true),
        (&[2], "place 2 alone", true),
        (&[0, 1], "place 0 alone", false),
        (&[0], "place 0 alone", false),
    ];
    for (refusing, expected, later_runs) in cases {
        let mut sinks = vec![Vec::new(); 3];
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: ["6", "5", "7"]
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    sink: OutputSink::Writer(sink),
                    refusal: FormatRefusal::FailsCall,
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let mut searches = Vec::new();
        let result = outputs.search_apart(&mut |search, view| {
            searches.push(search);
            let places: &[usize] = if search == 0 { &[0, 2] } else { &[1] };
            for (at, &place) in places.iter().enumerate() {
                let refusal = &mut view.formats[at].refusal;
                assert!(refusal.fails_call(), "place {place} fails the call");
                if !refusing.contains(&place) {
                    continue;
                }
                let error = refusal
                    .check(Err(anyhow::anyhow!("place {place}")))
                    .unwrap_err();
                if search == 1 {
                    return Err(error);
                }
                return refusal
                    .check(Err(anyhow::anyhow!("place {place} alone")))
                    .and(Err(error));
            }
            Ok(())
        });
        let case = format!("{refusing:?}");
        assert_eq!(
            result.err().map(|error| error.to_string()).as_deref(),
            Some(expected),
            "{case}"
        );
        assert_eq!(searches.len() == 2, later_runs, "{case}: {searches:?}");
        assert!(
            outputs
                .formats
                .iter()
                .all(|format| matches!(format.refusal, FormatRefusal::FailsCall)),
            "{case}: the refusals given back"
        );
    }
    let mut alone = FormatRefusal::FailsAlone;
    assert!(FormatRefusal::FailsCall.fails_call() && !alone.fails_call());
    assert!(!alone.check(Err(anyhow::anyhow!("alone"))).unwrap());
    assert!(!alone.fails_call());
}

// The later search's posts that only its formats' runs alone write (`new_posts`) are its posts
// that do not repeat one of the first's, a post of several lines whole: the title post of a
// replaced byte (`Error: (803.7)`, its byte's line and the title, one write) that repeats the
// first search's goes, and one of another title before it, whose header and byte lines are those
// of the first search's post, stays whole, also where its title starts like a post's header. A
// write of several one-line posts (`Warning: ` lines) is each line a post, and a line written in
// pieces is one post. Until then the later search's lines were matched one by one, so the post of
// another title kept only its title line (review RV-PR2 finding N2 of line RG-XT item X7-2h).
#[test]
fn the_later_search_adds_its_new_posts_whole() {
    use crate::api::local_blast::{new_posts, Posted};
    use std::io::Write;
    let post = |title: &str| {
        format!(
            "Error: (803.7) [blastn] Blast-def-line-set.E.title\n\
             Bad char [0xE9] in string at byte 18\n{title}\n"
        )
    };
    let mut first = Posted::default();
    first.write_all(post("w1 fam#one").as_bytes()).unwrap();
    first
        .write_all(b"Warning: [blastn] one\nWarning: [blastn] two\n")
        .unwrap();
    let mut later = Posted::default();
    later.write_all(post("w2 fam#two").as_bytes()).unwrap();
    later.write_all(post("w1 fam#one").as_bytes()).unwrap();
    later
        .write_all(post("Warning: fam#three").as_bytes())
        .unwrap();
    later
        .write_all(b"Warning: [blastn] two\nWarning: [blastn] three\n")
        .unwrap();
    for piece in ["Warning: [blastn] ", "one", "\n"] {
        later.write_all(piece.as_bytes()).unwrap();
    }
    assert_eq!(
        String::from_utf8(new_posts(&first, &later)).unwrap(),
        format!(
            "{}{}Warning: [blastn] three\n",
            post("w2 fam#two"),
            post("Warning: fam#three")
        )
    );
    // The first search's posts are all in the later one's.
    assert_eq!(new_posts(&later, &first), b"");
}

// A BLASTP call opens its database once (line LIB-SESSION `Held`, `api::held`): the batches of
// `run_batches` (`BATCH_SIZE=1`: one batch per query), the two searches of `run_collect` with
// formats of two hit lists (`-num_alignments 5`: formats 0 and 6, `run::search_groups`) and the
// searches apart of one entry call (the long first `lcl|dup2`, `ReportOutputs::search_spans_apart`)
// read the opening of the call's first search, as the command line's run opens its database once
// for all its batches. Until then each batch and each search opened it again; each report stays
// the one of the search that opened it (`assert_calls_as_alone`, the parity tests of the batches).
#[test]
fn a_blastp_call_opens_its_database_once() {
    assert_batches_and_groups_open_the_database_once(
        "a_blastp_call_opens_its_database_once",
        DUP2[0],
        crate::api::Program::Blastp,
    );
}

// The same for BLASTN (line LIB-SESSION `Held`, `blastn::blast_engine::HeldBlastn`): until then
// each batch of `run_batches` and each format group of `run_collect` opened the database again.
#[test]
fn a_blastn_call_of_batches_and_groups_opens_its_database_once() {
    assert_batches_and_groups_open_the_database_once(
        "a_blastn_call_of_batches_and_groups_opens_its_database_once",
        DUP2[1],
        crate::api::Program::Blastn,
    );
}

// The same for BLASTX (line LIB-SESSION `Held`, `blastx::database::HeldBlastx`). Red before: each
// batch of `run_batches`, each format group of `run_collect` and each search apart opened the
// database again (the batches 2 openings, not 1).
#[test]
fn a_blastx_call_of_batches_and_groups_opens_its_database_once() {
    assert_batches_and_groups_open_the_database_once(
        "a_blastx_call_of_batches_and_groups_opens_its_database_once",
        DUP2[2],
        crate::api::Program::Blastx,
    );
}

// The same for TBLASTN (line LIB-SESSION `Held`, `tblastn::HeldTblastn`): until then each batch of
// `run_batches`, each format group of `run_collect` and each search apart opened the database again.
#[test]
fn a_tblastn_call_of_batches_and_groups_opens_its_database_once() {
    assert_batches_and_groups_open_the_database_once(
        "a_tblastn_call_of_batches_and_groups_opens_its_database_once",
        DUP2[3],
        crate::api::Program::Tblastn,
    );
}

// The call of TBLASTN's fixed batch size (no `BATCH_SIZE`), of one search and of two searches
// apart, also with a `-db` of two names: one opening of the database, and of each name for its
// record, per call, each format as its run alone. Until then the call of two searches opened both
// twice.
#[test]
fn a_tblastn_call_opens_its_database_once() {
    assert_call_opens_its_database_once_per_search(
        "a_tblastn_call_opens_its_database_once",
        DUP2[3],
        &[],
        true,
    );
}

// PSI-TBLASTN (`-in_pssm`, `Inputs::pssm_database`) of formats of two hit lists (`-num_alignments
// 5`: outfmt 6's search, then outfmt 0's) reads one opening of the database too, in the three ways
// its PSSM's query joins NCBI's scope: it joins and the object manager's posts fail the diagnostic
// stream (each report as its format alone); the object manager's exception ends each search after
// the opening, as the query joins the scope (`PsiSearch::joins_scope`), and the same with the
// stream failed (the error is a line feed). The search that failed gives the database back, and
// the call goes on to outfmt 0's search, whose error comes first in the call. Each search that
// fails is made again as its format's run alone (`ReportOutputs::search_formats_alone`), on the
// same database: four searches. Until then each search opened the database.
#[test]
fn a_tblastn_call_of_a_pssm_opens_its_database_once() {
    let test = "a_tblastn_call_of_a_pssm_opens_its_database_once";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    use crate::api::{run_collect, validate, Inputs, Program};
    // Removed with the PSSMs when the test ends, passed or failed.
    let dir = crate::utils::test_dir::TempDir::unique("scope-spans-tbn-pssm");
    let search = validate(Program::Tblastn, &["-num_alignments", "5"]).unwrap();
    // (the PSSM, the error of its query's joining)
    let cases: [(&str, Option<&str>); 3] = [
        ("d3bm_s01_size3_hdr3_mute", None),
        ("d3om_t04_dup_partial_id", Some("Duplicate partial column")),
        ("d3om_k02_failed_then_choice_exc", Some("\n")),
    ];
    for (name, stop) in cases {
        let packed = std::fs::read(format!("tests/fixtures/pssm/{name}.asn.gz")).unwrap();
        let mut asn = Vec::new();
        std::io::Read::read_to_end(
            &mut flate2::read::GzDecoder::new(packed.as_slice()),
            &mut asn,
        )
        .unwrap();
        let pssm = dir.join(format!("{name}.asn"));
        std::fs::write(&pssm, asn).unwrap();
        let run = |formats: &[&str]| {
            run_collect(
                &search,
                Inputs::pssm_database(&pssm, "tests/db_search/tslice"),
                formats,
            )
            .map(|outcome| {
                let reports = outcome.reports.into_iter();
                reports.map(|report| report.bytes).collect::<Vec<_>>()
            })
        };
        let [pairwise, tabular] = ["0", "6"].map(|outfmt| run(&[outfmt]));
        let mut called = None;
        let mut opened = [0; 2];
        let searched = searches(|| opened = openings(|| called = Some(run(&["0", "6"]))));
        assert_eq!(opened[0], 1, "{name}: the call opens the database once");
        let expected = if stop.is_some() { 4 } else { 2 };
        assert_eq!(searched, expected, "{name}: the searches of the call");
        let called = called.expect("the call ran");
        let Some(stop) = stop else {
            let alone = [pairwise.unwrap(), tabular.unwrap()].concat();
            assert!(alone.iter().all(|report| !report.is_empty()), "{name}");
            assert!(called.unwrap() == alone, "{name}: each report as alone");
            continue;
        };
        let error = pairwise.unwrap_err();
        assert!(error.to_string().contains(stop), "{name}: {error:?}");
        assert_eq!(called, Err(error), "{name}: the error of outfmt 0 alone");
        assert!(tabular.is_err(), "{name}: outfmt 6 alone");
    }
}

// The same for TBLASTX (line LIB-SESSION `Held`, `tblastx::blast_engine::HeldTblastx`): until then
// each batch of `run_batches` and each format group of `run_collect` opened the database again.
#[test]
fn a_tblastx_call_of_batches_and_groups_opens_its_database_once() {
    assert_batches_and_groups_open_the_database_once(
        "a_tblastx_call_of_batches_and_groups_opens_its_database_once",
        DUP2[4],
        crate::api::Program::Tblastx,
    );
}

// The batches of BLASTN's application running a TBLASTX strategy (`Inputs::strategy`, its three
// queries one batch each with `BATCH_SIZE=1`) read one opening of the strategy's database, made for
// the mixer's size (`HeldTblastx::total_length`), and hold the records of the call of all the
// queries. Until then the size opened the database and each batch opened it again.
#[test]
fn the_batches_of_a_tblastx_strategy_of_blastn_open_the_database_once() {
    let test = "the_batches_of_a_tblastx_strategy_of_blastn_open_the_database_once";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    use crate::api::{run_batches, run_collect, validate, Inputs, Program};
    let file = "tests/fixtures/strategy/import/ss/tblastx.db.ss";
    let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(file);
    let search = validate(Program::Blastn, &[]).unwrap();
    let strategy = search.read_strategy(&std::fs::read(file).unwrap()).unwrap();
    let inputs = Inputs::strategy(&strategy);
    let (mut batches, mut hsps) = (0, Vec::new());
    let opened = openings(|| {
        for batch in run_batches(&search, inputs).unwrap() {
            hsps.extend(batch.unwrap().hsps);
            batches += 1;
        }
    });
    assert_eq!(batches, 3, "one batch per query");
    assert_eq!(
        opened[0], 1,
        "the size and the batches open the database once"
    );
    let call = run_collect(&search, inputs, &["6"]).unwrap();
    assert!(!hsps.is_empty(), "the strategy finds records");
    assert_eq!(hsps, call.hsps, "the records of the call");
}

/// In a child of the test binary `test` with `BATCH_SIZE=1`: `run_batches` of the query file
/// `query`'s records against `db` (one batch per query, several batches), `run_collect` of formats
/// 0 and 6 with `-num_alignments 5` (two searches) and each call of `CALLS` with the first record
/// long (two searches apart) open the database once.
fn assert_batches_and_groups_open_the_database_once(
    test: &str,
    (program, db, query): (&str, &str, &str),
    kind: crate::api::Program,
) {
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    use crate::api::{run_batches, run_collect, validate, FastaRecord, Inputs};
    let records = records_of(&format!("tests/db_search/q1c/{query}"));
    let queries: Vec<FastaRecord> = records
        .iter()
        .map(|(title, letters)| {
            let (id, rest) = title.split_once(' ').unwrap_or((title, ""));
            FastaRecord::new(id.to_owned(), rest.as_bytes(), letters)
        })
        .collect();
    let search = validate(kind, &[]).unwrap();
    let mut batches = 0;
    let opened = openings(|| {
        for batch in run_batches(&search, Inputs::database(&queries, db)).unwrap() {
            batch.unwrap();
            batches += 1;
        }
    });
    assert_eq!(batches, queries.len(), "one batch per query");
    assert!(batches > 1, "several batches");
    assert_eq!(opened[0], 1, "the batches open the database once");
    let search = validate(kind, &["-num_alignments", "5"]).unwrap();
    let opened = openings(|| {
        run_collect(&search, Inputs::database(&queries, db), &["0", "6"]).unwrap();
    });
    assert_eq!(opened[0], 1, "two format groups open the database once");
    // The searches apart of one call (two searches until then).
    let long = records[0].1.repeat(5000 / records[0].1.len() + 1);
    let fasta = TempFasta::new(
        "scope_spans_held_openings.fa",
        &[
            (records[0].0.as_str(), long.as_slice()),
            (records[1].0.as_str(), records[1].1.as_slice()),
        ],
    );
    let query = fasta.0.display().to_string();
    let argv = argv_of(program, db, &query);
    for formats in CALLS {
        let call = openings(|| {
            let (result, _, _) = search_refusing(&argv, formats);
            assert_eq!(result, Ok(()), "the call of {formats:?}");
        });
        assert_eq!(
            call[0], 1,
            "the call of {formats:?} opens its database once"
        );
    }
}

// BLASTN's repeat search of `-filtering_db` (`blastn::repeat_filter`) opens the database of
// repeats once for each search of it, which closes it at its end, as NCBI's `CLocalBlast` of each
// batch (`repeats_filter_cxx.cpp:374-399`), so its files do not add to those that the search's
// scan holds; the call's own database opens once (line LIB-SESSION `Held`). `run_batches` of two
// batches (`BATCH_SIZE=1`), `run_collect` of two format groups and each call of `CALLS` with the
// first record long (searches apart); each format writes as its run alone. Red on dev: each repeat
// search opened the database twice (the check of the alias files' counts, then the search), which
// no output shows.
#[test]
fn a_blastn_call_with_filtering_db_opens_its_repeats_once_for_each_repeat_search() {
    let test = "a_blastn_call_with_filtering_db_opens_its_repeats_once_for_each_repeat_search";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    use crate::api::{run_batches, run_collect, validate, FastaRecord, Inputs, Program};
    let (_, db, query) = DUP2[1];
    let repeats = ["-filtering_db", "tests/db_search/rpt_d4"];
    let records = records_of(&format!("tests/db_search/q1c/{query}"));
    let queries: Vec<FastaRecord> = records
        .iter()
        .map(|(title, letters)| {
            let (id, rest) = title.split_once(' ').unwrap_or((title, ""));
            FastaRecord::new(id.to_owned(), rest.as_bytes(), letters)
        })
        .collect();
    let search = validate(Program::Blastn, &repeats).unwrap();
    let mut batches = 0;
    let mut opened = [0; 2];
    let searched = searches(|| {
        opened = openings(|| {
            for batch in run_batches(&search, Inputs::database(&queries, db)).unwrap() {
                batch.unwrap();
                batches += 1;
            }
        });
    });
    assert_eq!(batches, 2, "one batch per query");
    assert_eq!(searched, 2 * batches, "each batch searches both");
    assert_eq!(
        opened[0],
        1 + batches,
        "the batches open the database once and the repeats once each"
    );
    let search = validate(
        Program::Blastn,
        &["-num_alignments", "5", repeats[0], repeats[1]],
    );
    let search = search.unwrap();
    let searched = searches(|| {
        opened = openings(|| {
            run_collect(&search, Inputs::database(&queries, db), &["0", "6"]).unwrap();
        });
    });
    // Each group's search of the call's database, and the repeat search of each of its two batches.
    assert_eq!((opened[0], searched), (5, 6), "two groups of two batches");
    let long = records[0].1.repeat(5000 / records[0].1.len() + 1);
    let fasta = TempFasta::new(
        "scope_spans_repeat_openings.fna",
        &[
            (records[0].0.as_str(), long.as_slice()),
            (records[1].0.as_str(), records[1].1.as_slice()),
        ],
    );
    let query = fasta.0.display().to_string();
    let without = argv_of("blastn", db, &query).to_vec();
    let argv = [&without[..], &repeats[..]].concat();
    for formats in CALLS {
        let count = |argv: &[&str]| {
            let mut opened = [0; 2];
            let searched = searches(|| {
                opened = openings(|| {
                    let (result, _, _) = search_refusing(argv, formats);
                    assert_eq!(result, Ok(()), "the call of {formats:?}");
                });
            });
            (opened[0], searched)
        };
        let ((_, own), (opened, searched)) = (count(&without), count(&argv));
        // Each search of the call's database has two batches, so two repeat searches.
        assert_eq!(searched, 3 * own, "the call of {formats:?}");
        assert_eq!(opened, 1 + 2 * own, "the call of {formats:?}");
    }
    assert_calls_as_alone(&argv);
}

// The taxonomy database of a call (line LIB-SESSION, `common::database::TaxdbRun::begin_search`):
// its files are opened once for all its searches, as NCBI's process opens them once (the static
// `CTaxDBFileInfo`), and what NCBI writes where it opens them comes once per run. The expected
// bytes are the command line's, LOSAT's and NCBI BLAST+ 2.17.0's alike: `blastp -outfmt 6 -evalue
// 1e-10` of the records of `x16_taxid_q2.faa` in the order qp2 (no hits), qp1, qp3, with
// `BATCH_SIZE=1` and without.

/// `BLASTDB` with the taxonomy database whose files have a wrong magic number.
const BAD_MAGIC: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/seqdb/taxdb/bad_magic");
/// `BLASTDB` with the taxonomy database whose last entry (taxid 99990) ends past the data file.
const SHORT_BTD: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/seqdb/taxdb/offset_last_past_end"
);

/// The rows of the command line for the queries qp2, qp1 and qp3, on `x16_taxid` and on
/// `x16_taxid_99990`.
const TAXID_ROWS: &str = "\
qp1\tst2\t100.000\t135\t0\t0\t6\t140\t1\t135\t4.50e-105\t283
qp1\tst1\t100.000\t130\t0\t0\t1\t130\t1\t130\t1.17e-100\t272
qp3\tst2\t100.000\t120\t0\t0\t1\t120\t1\t120\t7.24e-93\t251
qp3\tst1\t100.000\t120\t0\t0\t1\t120\t6\t125\t2.61e-92\t250
";

/// The openings of a taxonomy database's files (`seqdb::taxdb::TAXDB_OPENINGS`) that `call` makes
/// in this process.
fn taxdb_openings(call: impl FnOnce()) -> usize {
    use std::sync::atomic::Ordering::Relaxed;
    let counter = &crate::seqdb::taxdb::TAXDB_OPENINGS;
    let before = counter.load(Relaxed);
    call();
    counter.load(Relaxed) - before
}

/// The records of `x16_taxid_q2.faa` of the ids `ids`, in that order.
fn taxid_queries(ids: &[&str]) -> Vec<crate::api::FastaRecord> {
    let records = records_of("tests/db_search/x16_taxid_q2.faa");
    ids.iter()
        .map(|id| {
            let (title, letters) = records
                .iter()
                .find(|(title, _)| title.split(' ').next() == Some(*id))
                .expect(id);
            // The title is the whole definition line, whose first word the reports show.
            let id = title.split(' ').next().unwrap_or_default();
            crate::api::FastaRecord::new(id.to_owned(), title.as_bytes(), letters)
        })
        .collect()
}

/// In a child of the test binary `test` with `BATCH_SIZE=1` and `taxdb` as `BLASTDB`: BLASTP's
/// call of the queries qp2, qp1 and qp3 against `db` writes the command line's rows and its
/// `text` once (`run_collect`, one search); `run_batches` of them gives the same records, `text`
/// with the first batch that looks a taxid up (qp1's), and with qp3's batch `third`; and six
/// batches open the files of the taxonomy database as often as three do.
fn assert_batches_read_one_taxonomy_database(
    test: &str,
    taxdb: &str,
    db: &str,
    text: &str,
    third: &str,
) {
    let vars = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb)];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    use crate::api::{run_batches, run_collect, validate, Inputs, Program};
    let search = validate(Program::Blastp, &["-evalue", "1e-10"]).unwrap();
    let queries = taxid_queries(&["qp2", "qp1", "qp3"]);
    let call = run_collect(&search, Inputs::database(&queries, db), &["6"]).unwrap();
    let string = |bytes: &[u8]| String::from_utf8(bytes.to_vec()).unwrap();
    assert_eq!(string(&call.reports[0].bytes), TAXID_ROWS, "the rows");
    assert_eq!(string(&call.diagnostics), text, "the text of one search");
    let (mut hsps, mut diagnostics) = (Vec::new(), Vec::new());
    let three = taxdb_openings(|| {
        for batch in run_batches(&search, Inputs::database(&queries, db)).unwrap() {
            let batch = batch.unwrap();
            hsps.extend(batch.hsps);
            diagnostics.push(string(&batch.diagnostics));
        }
    });
    assert_eq!(hsps, call.hsps, "the records of the call");
    assert_eq!(diagnostics, ["", text, third], "each batch's text");
    assert!(three > 0, "the batches read the taxonomy database");
    let queries = taxid_queries(&["qp2", "qp1", "qp3", "qp1", "qp3", "qp1"]);
    let mut batches = 0;
    let six = taxdb_openings(|| {
        for batch in run_batches(&search, Inputs::database(&queries, db)).unwrap() {
            batch.unwrap();
            batches += 1;
        }
    });
    assert_eq!(batches, 6, "one batch per query");
    assert_eq!(six, three, "a later batch opens no file again");
}

// Red before: each batch read the files again, so the text came with qp3's batch too (twice in the
// call, once on the command line), and six batches opened the files more often than three.
#[test]
fn the_batches_of_a_call_read_one_taxonomy_database_and_write_its_text_once() {
    assert_batches_read_one_taxonomy_database(
        "the_batches_of_a_call_read_one_taxonomy_database_and_write_its_text_once",
        BAD_MAGIC,
        "tests/db_search/x16_taxid",
        "Error: [blastp] Error: Tax database file has wrong magic number.\n",
        "",
    );
}

// The same for LOSAT's warning of a `taxdb.btd` shorter than `taxdb.bti` says: the first batch that
// looks its last taxid up gives it, no later one.
#[test]
fn the_batches_of_a_call_give_the_warning_of_a_short_btd_once() {
    assert_batches_read_one_taxonomy_database(
        "the_batches_of_a_call_give_the_warning_of_a_short_btd_once",
        SHORT_BTD,
        "tests/db_search/x16_taxid_99990",
        &crate::seqdb::taxdb::tests::short_btd_fixture("blastp"),
        "",
    );
}

/// The records of the FASTA file `path` (of the crate), `repeats` times one after the other.
fn queries_of(path: &str, repeats: usize) -> Vec<crate::api::FastaRecord> {
    let records = records_of(path);
    (0..repeats)
        .flat_map(|_| records.iter())
        .map(|(title, letters)| {
            // The title is the whole definition line, whose first word the reports show.
            let id = title.split(' ').next().unwrap_or_default();
            crate::api::FastaRecord::new(id.to_owned(), title.as_bytes(), letters)
        })
        .collect()
}

/// In a child process with `BATCH_SIZE=1`: `run_batches` of `queries` against `db` with `options`
/// makes a batch per query, opens the database once, and gives the records, the statistics, the
/// rounds and, its batches' diagnostics one after the other, the diagnostics of `run_collect`
/// (one search, which reads the queries in the same batches, as the command line). Returns that
/// call's outcome.
fn assert_batches_as_one_search(
    program: crate::api::Program,
    options: &[&str],
    db: &str,
    queries: &[crate::api::FastaRecord],
) -> crate::api::Outcome {
    use crate::api::{run_batches, run_collect, validate, Inputs};
    let context = format!("{program:?} {options:?} {db}");
    let search = validate(program, options).unwrap();
    let inputs = Inputs::database(queries, db);
    let (mut hsps, mut stats, mut rounds) = (Vec::new(), Vec::new(), Vec::new());
    let (mut diagnostics, mut batches) = (Vec::new(), 0);
    let list_reads =
        || crate::blastinput::db_filter::LIST_READS.load(std::sync::atomic::Ordering::Relaxed);
    let lists_before = list_reads();
    let opened = openings(|| {
        for batch in run_batches(&search, inputs).unwrap() {
            let batch = batch.unwrap();
            hsps.extend(batch.hsps);
            stats.extend(batch.query_stats);
            rounds.extend(batch.rounds);
            diagnostics.extend(batch.diagnostics);
            batches += 1;
        }
    });
    assert_eq!(batches, queries.len(), "{context}: one batch per query");
    assert!(batches > 1, "{context}: several batches");
    assert_eq!(opened, [1, 0], "{context}: one opening for the batches");
    let listed = ["-seqidlist", "-taxids"]
        .iter()
        .any(|list| options.contains(list));
    assert_eq!(
        list_reads() - lists_before,
        usize::from(listed),
        "{context}: one read of the list for the batches"
    );
    let call = run_collect(&search, inputs, &["6"]).unwrap();
    assert_eq!(
        String::from_utf8_lossy(&diagnostics),
        String::from_utf8_lossy(&call.diagnostics),
        "{context}: the diagnostics"
    );
    assert_eq!(hsps, call.hsps, "{context}: the records");
    assert_eq!(stats, call.query_stats, "{context}: the statistics");
    assert_eq!(rounds, call.rounds, "{context}: the rounds");
    call
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1979-1988
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
// What NCBI writes once per process or through the caches of its one `CSeqDB` comes in the batches
// of a call as in its one search (`SeqDb::begin_search` with `later_batch`, line LIB-SESSION PR A):
// the warning of a UTF8String title (803.10) and the line of an alias file's id list once, and the
// posts of the titles with bytes outside ' ' to '~' (803.7) where the cache of header records or
// of released blobs does not hold the record. Red before: each batch wrote what its query alone
// writes (`alone`). The fourth case is not "once" either: its third query loads the first's subject
// again, whose header record the cache still holds, so it posts once and not twice.
#[test]
fn the_batches_of_a_call_write_the_posts_of_one_opening_of_the_database() {
    let test = "the_batches_of_a_call_write_the_posts_of_one_opening_of_the_database";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    use crate::api::{run_collect, validate, Inputs, Program};
    let twice = |path: &str, at: usize| {
        let query = queries_of(path, 1).swap_remove(at);
        vec![query.clone(), query]
    };
    let strict: &[&str] = &["-evalue", "1e-10"];
    let none: &[&str] = &[];
    // The letters of OID 258 of `tc_big_p`, whose title posts nothing, then those of OIDs 2 (whose
    // title posts, and whose header record takes the same slot of the volume's cache) and 258,
    // then OID 2's: the second batch does not load OID 258 again, so the third finds OID 2's.
    let cee = queries_of("tests/db_search/tchar/tc_qkeep.faa", 1).swap_remove(0);
    let cee_dee = queries_of("tests/db_search/tchar/tc_qslotu.faa", 1).swap_remove(1);
    let dee = crate::api::FastaRecord::new("dee", b"dee", &cee_dee.seq()[cee.seq().len()..]);
    // (the queries, the database, the options, the text, how often the call writes it, how often
    // its queries alone write it together)
    let cases = [
        (
            twice("tests/db_search/t5/hd_q.faa", 1),
            "tests/db_search/t5/phd_utf8",
            strict,
            "(803.10)",
            1,
            2,
        ),
        (
            twice("tests/db_search/idlist/q.faa", 0),
            "tests/db_search/idlist/g4_sqffn",
            strict,
            "WARNING:  \x0c\x0c is not a valid seqid string.\n",
            1,
            2,
        ),
        (
            queries_of("tests/db_search/tchar/tc_q2.faa", 1),
            "tests/db_search/tchar/tc_p",
            none,
            "(803.7)",
            14,
            28,
        ),
        (
            queries_of("tests/db_search/tchar/tc_qkeep.faa", 1),
            "tests/db_search/tchar/tc_big_p",
            strict,
            "(803.7)",
            3,
            4,
        ),
        (
            vec![dee, cee_dee, cee],
            "tests/db_search/tchar/tc_big_p",
            strict,
            "(803.7)",
            3,
            5,
        ),
    ];
    for (queries, db, options, text, written, alone) in cases {
        let count = |diagnostics: &[u8]| String::from_utf8_lossy(diagnostics).matches(text).count();
        let search = validate(Program::Blastp, options).unwrap();
        let each: usize = queries
            .chunks(1)
            .map(|query| {
                let outcome = run_collect(&search, Inputs::database(query, db), &["6"]);
                count(&outcome.unwrap().diagnostics)
            })
            .sum();
        assert_eq!(each, alone, "{db}: {text:?} of each query alone");
        let call = assert_batches_as_one_search(Program::Blastp, options, db, &queries);
        assert_eq!(count(&call.diagnostics), written, "{db}: {text:?}");
    }
}

// No NCBI counterpart (NCBI opens its database once a run): a search in blocks of one query
// (`LOSAT_X_BPQBLOCK`) of the database that the call's searches before have read (`api::held`), as
// `api::run` makes for formats of two hit list sizes, writes the bytes, the posts and the error of
// a search that opens the database itself. What the blocks keep from block to block starts again
// with each search (`seqdb::held`, `BlastpDatabase::begin_own_fields`): the released header blobs,
// which decide the title posts (803.7), and the warning of a UTF8String title once a run (803.10);
// also after a search that fails in a later block (the title without a Seq-id that `n1` hits, after
// the report of `n0`).
#[test]
fn a_search_in_blocks_of_a_held_database_is_that_of_a_fresh_opening() {
    use crate::api::held::HeldDatabases;
    let test = "a_search_in_blocks_of_a_held_database_is_that_of_a_fresh_opening";
    let sides = super::support::temp_path("held_blocks");
    let vars = [
        ("BATCH_SIZE", "1"),
        ("LOSAT_X_BPQBLOCK", "1"),
        ("LOSAT_X_REACH", sides.to_str().unwrap()),
    ];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        std::fs::remove_dir_all(&sides).unwrap();
        return;
    }
    let g: &[u8] =
        b"MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLH\
        MSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
    let f: &[u8] =
        b"MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSAL\
        SDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";
    let u: &[u8] =
        b"CFNKPDIMGHQNASQQWTCNQRLIYDMMFPYWDRQCFYQAWTSMSRYIFVGNPAVKTCVRKVRHFYKVALDRGMIWIRNMTAKSW\
        PLQKGQCMQENRSRSYGRATHGHCDEIENFTTYIL";
    let fails = TempFasta::new("held_blocks_fails.faa", &[("g1", g), ("f3", f), ("u4", u)]);
    let last_fails = TempFasta::new("held_blocks_last_fails.faa", &[("g1", g), ("u4", u)]);
    let ends = TempFasta::new("held_blocks_ends.faa", &[("g1", g), ("g2", g)]);
    let hd = queries_of("tests/db_search/t5/hd_q.faa", 1).swap_remove(1);
    let utf8 = TempFasta::new(
        "held_blocks_utf8.faa",
        &[("h1", hd.seq()), ("h2", hd.seq())],
    );
    let [fails, last_fails, ends, utf8] =
        [&fails, &last_fails, &ends, &utf8].map(|file| file.0.to_str().unwrap());
    // The hit of the second query has a definition line without a Seq-id, which the format refuses
    // after the row of the first (row `db.il.bp.ln.qwb1.rej.6`).
    const SALLACC: &str = "6 qseqid sallacc";
    let [n0, n1] = ["lnq0", "lnq1"]
        .map(|name| super::support::fixture_letters(&format!("tests/db_search/idlist/{name}.faa")));
    let writes = TempFasta::new("held_blocks_writes.faa", &[("n0", &n0), ("n2", &n0)]);
    let refused = TempFasta::new("held_blocks_refused.faa", &[("n0", &n0), ("n1", &n1)]);
    let [writes, refused] = [&writes, &refused].map(|file| file.0.to_str().unwrap());
    let keep = "tests/db_search/tchar/tc_qkeep.faa";
    let three =
        "tests/db_search/multidb/pa tests/db_search/ids/noacc_v5 tests/db_search/t5/pdo5_same";
    // (the database, the searches of the call: the queries, the format, whether the search ends
    // well, a text that it posts)
    type Search<'a> = (&'a str, &'a str, bool, &'a str);
    let cases: [(&str, &[Search<'_>]); 3] = [
        (
            "tests/db_search/tchar/tc_big_p",
            &[
                (keep, "6", true, "(803.7)"),
                (keep, "0", true, "(803.7)"),
                (keep, "5", true, "(803.7)"),
                (keep, "6", true, "(803.7)"),
            ],
        ),
        (
            three,
            &[
                (ends, "6", true, ""),
                (fails, "6", true, ""),
                (last_fails, "6", true, ""),
                (ends, "0", true, ""),
                (fails, "0", true, ""),
            ],
        ),
        (
            "tests/db_search/t5/phd_utf8",
            &[
                (utf8, "6", true, "(803.10)"),
                (utf8, "0", true, "(803.10)"),
                (utf8, "6", true, "(803.10)"),
            ],
        ),
    ];
    let check = |(db, calls): (&str, &[Search<'_>])| {
        let search = |databases: &mut HeldDatabases, (query, outfmt, ..): Search<'_>| {
            let argv = [
                "losat", "blastp", "-db", db, "-query", query, "-evalue", "1e-10", "-outfmt",
                outfmt,
            ];
            search_called_on(
                databases,
                &argv,
                &[(outfmt, false)],
                false,
                None,
                None,
                false,
            )
        };
        let mut held = HeldDatabases::default();
        let mut opened = 0;
        for (place, &call) in calls.iter().enumerate() {
            let (query, outfmt, ends_well, text) = call;
            let what = format!("search {place}, {query} outfmt {outfmt}");
            let fresh = search(&mut HeldDatabases::default(), call);
            assert_eq!(
                fresh.result.is_ok(),
                ends_well,
                "{what}: {:?}",
                fresh.result
            );
            assert!(!fresh.sinks[0].is_empty(), "{what}: a report");
            let mut later = None;
            opened += openings(|| later = Some(search(&mut held, call)))[0];
            let later = later.unwrap();
            assert_eq!(later.result, fresh.result, "{what}: the end");
            assert_eq!(
                String::from_utf8_lossy(&later.posts),
                String::from_utf8_lossy(&fresh.posts),
                "{what}: the posts"
            );
            assert!(later.sinks == fresh.sinks, "{what}: the report");
            assert!(
                String::from_utf8_lossy(&fresh.posts).contains(text),
                "{what}: posts {text}"
            );
        }
        assert_eq!(opened, 1, "{db}: one opening for the searches of the call");
    };
    cases.into_iter().for_each(check);
    // Every search ran in blocks (`x_query_blocks::x_reach_block_search`).
    crate::utils::xreach::write_report();
    let sides = std::env::var_os("LOSAT_X_REACH").unwrap();
    let report = std::fs::read_dir(sides).unwrap().next();
    let report = std::fs::read_to_string(report.unwrap().unwrap().path()).unwrap();
    let row = report
        .lines()
        .find(|row| row.starts_with("LOSAT_X_BPQBLOCK\t"))
        .expect("the switch's row");
    assert!(row.starts_with("LOSAT_X_BPQBLOCK\t1\t0\t"), "{row}");
    // A block that LOSAT refuses hands the run over to the search of all queries.
    check((
        "tests/db_search/idlist/ln",
        &[
            (writes, SALLACC, true, ""),
            (refused, SALLACC, false, ""),
            (writes, SALLACC, true, ""),
            (refused, SALLACC, false, ""),
        ],
    ));
}

// A database restricted by a list of Seq-ids or taxids, or with a database mask, is restricted
// once, at the opening that the batches of a call read (`seqdb::held`), and each batch searches it
// restricted: the records, the statistics and the diagnostics (the list's warnings, once) are those
// of one search. `tfn` has two volumes, and each TBLASTN query has records in both. The
// `-db_soft_mask` changes no record here but the case of the subject's row, which shows the masked
// letters in lower case as outfmt 0 does; every other option changes the letters or numbers
// (`acts`). At 1 and 2 threads: each batch has a pool of its own.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1580-1585
#[test]
fn the_batches_of_a_call_read_one_restricted_database() {
    let test = "the_batches_of_a_call_read_one_restricted_database";
    let taxfilter = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/db_search/taxfilter");
    let vars = [("BATCH_SIZE", "1"), ("BLASTDB", taxfilter)];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    use crate::api::{run_collect, validate, Inputs, Program};
    let (tfn, tfp) = (
        "tests/db_search/taxfilter/tfn",
        "tests/db_search/taxfilter/tfp",
    );
    let edge = "tests/db_search/dbmask/edge1";
    let [nucleotides, proteins] = ["fna", "faa"]
        .map(|ext| queries_of(&format!("tests/db_search/seqidlist/q_multi.{ext}"), 2));
    let masked = queries_of("tests/db_search/dbmask/q5.fna", 2);
    let list = |name: &str| format!("tests/db_search/seqidlist/{name}.txt");
    let [of_tfn, of_tfp, dropped] = ["sl_tfn", "sl_tfp", "sl_ff"].map(list);
    let none: &[&str] = &[];
    let no_dust: &[&str] = &["-dust", "no"];
    // (the program, its database, its queries, its other options, the restriction, `acts`)
    let cases = [
        (
            Program::Blastn,
            tfn,
            &nucleotides,
            none,
            ["-seqidlist", of_tfn.as_str()],
            true,
        ),
        // A list with dropped tokens, whose lines NCBI writes at the opening.
        (
            Program::Blastn,
            tfn,
            &nucleotides,
            none,
            ["-seqidlist", dropped.as_str()],
            true,
        ),
        (
            Program::Blastn,
            tfn,
            &nucleotides,
            none,
            ["-taxids", "7742"],
            true,
        ),
        (
            Program::Tblastn,
            tfn,
            &proteins,
            none,
            ["-seqidlist", of_tfn.as_str()],
            true,
        ),
        (
            Program::Tblastn,
            tfn,
            &proteins,
            none,
            ["-taxids", "7742"],
            true,
        ),
        (
            Program::Blastp,
            tfp,
            &proteins,
            none,
            ["-seqidlist", of_tfp.as_str()],
            true,
        ),
        (
            Program::Blastp,
            tfp,
            &proteins,
            none,
            ["-taxids", "9443"],
            true,
        ),
        (
            Program::Blastx,
            tfp,
            &nucleotides,
            none,
            ["-seqidlist", of_tfp.as_str()],
            true,
        ),
        (
            Program::Tblastx,
            tfn,
            &nucleotides,
            none,
            ["-seqidlist", of_tfn.as_str()],
            true,
        ),
        (
            Program::Blastn,
            edge,
            &masked,
            no_dust,
            ["-db_soft_mask", "13"],
            false,
        ),
        (
            Program::Blastn,
            edge,
            &masked,
            no_dust,
            ["-db_hard_mask", "13"],
            true,
        ),
    ];
    for (program, db, queries, others, restriction, acts) in cases {
        let options = [others, &restriction[..]].concat();
        let call = assert_batches_as_one_search(program, &options, db, queries);
        #[cfg(feature = "parallel")]
        {
            let options = [&options[..], &["-num_threads", "2"]].concat();
            let threaded = assert_batches_as_one_search(program, &options, db, queries);
            assert_eq!(threaded.hsps, call.hsps, "{options:?}: the records");
        }
        let context = format!("{program:?} {options:?}");
        assert!(!call.hsps.is_empty(), "{context}: records");
        let whole = validate(program, others).unwrap();
        let whole = run_collect(&whole, Inputs::database(queries, db), &["6"]).unwrap();
        // The records with the subject's row in upper case: a mask's lower case is display only.
        let [restricted, unrestricted] = [&call.hsps, &whole.hsps].map(|hsps| {
            let mut hsps = hsps.clone();
            for row in hsps
                .iter_mut()
                .filter_map(|hsp| hsp.subject_aligned.as_mut())
            {
                row.make_ascii_uppercase();
            }
            hsps
        });
        assert_eq!(
            restricted != unrestricted,
            acts,
            "{context}: the restriction"
        );
        if restriction[0] == "-db_soft_mask" {
            // s5's masks 100-200 and 200-300; the records start at its letter 101 (1-based).
            for hsp in &call.hsps {
                let row = hsp.subject_aligned.as_deref().expect("a subject row");
                let (masked, rest) = row.as_bytes().split_at(200);
                assert!(
                    masked.iter().all(u8::is_ascii_lowercase),
                    "{context}: the masked letters"
                );
                assert!(
                    !rest.iter().any(u8::is_ascii_lowercase),
                    "{context}: the other letters"
                );
            }
        }
        if restriction[0] == "-seqidlist" {
            assert!(!call.diagnostics.is_empty(), "{context}: the warnings");
        }
    }
}

// PSIBLAST's batches (one query each) read one opening of the database in every round of every
// query, as BLASTP's (`a_blastp_call_opens_its_database_once`). Red before: an opening per batch.
#[test]
fn the_batches_of_a_psiblast_call_open_its_database_once() {
    let test = "the_batches_of_a_psiblast_call_open_its_database_once";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let (_, db, query) = DUP2[0];
    let queries = queries_of(&format!("tests/db_search/q1c/{query}"), 1);
    let program = crate::api::Program::Psiblast;
    let call = assert_batches_as_one_search(program, &["-num_iterations", "2"], db, &queries);
    for rounds in &call.rounds {
        assert_eq!(rounds.stats.len(), 2, "two rounds of each query");
    }
}

// A call opens the files of the taxonomy database once, as NCBI's process does (`CTaxDBFileInfo`,
// a static): its checks, its lookups and the readers of parsed Seq-ids (where another volume holds
// the same record as a subject, `HeaderReader::copy_of`: `LookupTexts::of`) read the held
// database's (`SeqDb::taxdb`), in every batch. Those openings write nothing, so no output shows
// them. Red on dev for three batches: one opening in each.
#[test]
fn the_openings_of_the_taxonomy_database_on_parsed_seq_ids() {
    let test = "the_openings_of_the_taxonomy_database_on_parsed_seq_ids";
    let good = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/seqdb/taxdb/good");
    let vars = [("BATCH_SIZE", "1"), ("BLASTDB", good)];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    use crate::api::{run_batches, validate, Inputs, Program};
    let search = validate(Program::Blastp, &[]).unwrap();
    // (the database, its query file of one record)
    let cases = [
        (
            "tests/db_search/taxfilter/tfp",
            "tests/db_search/taxfilter/q.faa",
        ),
        (
            "tests/db_search/hr2/pPt4 tests/db_search/hr2/zpApPt4",
            "tests/db_search/multidb/pq_2.faa",
        ),
    ];
    for (db, query) in cases {
        // The one record: a definition line of several ids holds more `>`.
        let query = queries_of(query, 1).pop().expect("a query");
        for batches in [1, 3] {
            let queries = vec![query.clone(); batches];
            let opened = taxdb_openings(|| {
                let searched = run_batches(&search, Inputs::database(&queries, db)).unwrap();
                assert_eq!(searched.map(Result::unwrap).count(), batches);
            });
            assert_eq!(opened, 1, "{db}: {batches} batch(es)");
        }
    }
}

// Two searches of a call for two format groups: psiblast's outfmt 5 cuts its lists before the
// PSSM and the archive's are uncut, so the archive (outfmt 11) is a later search. Red before: the
// call opened the files as often as the calls of its formats alone together. The archive still
// holds the text of the opening, as its command line's (`tests/library_out_taxdb.rs`,
// `an_archive_searched_apart_saves_the_text_of_the_opening`).
#[test]
fn the_format_groups_of_a_call_read_one_taxonomy_database() {
    let test = "the_format_groups_of_a_call_read_one_taxonomy_database";
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", BAD_MAGIC)]) {
        return;
    }
    use crate::api::{run_collect, search_groups, validate, Inputs, Program};
    let search = validate(Program::Psiblast, &["-num_iterations", "2"]).unwrap();
    let queries = taxid_queries(&["qp1", "qp3", "qp2"]);
    let inputs = Inputs::database(&queries, "tests/db_search/x16_taxid");
    let command = search.command_alone(inputs).unwrap();
    assert_eq!(
        search_groups(&command, &[5, 11], None),
        [vec![0], vec![1]],
        "the archive is a later search"
    );
    let count = |formats: &[&str]| {
        taxdb_openings(|| {
            run_collect(&search, inputs, formats).unwrap();
        })
    };
    let opened = [count(&["5"]), count(&["11"]), count(&["5", "11"])];
    assert_eq!(opened, [1; 3], "outfmt 5, 11, both");
}

// Two searches apart of one held database of which outfmt 5's alone looks its subjects' names up
// (`TaxNameReads::of_format`; the archive's does not): two queries of one id in two batches. Outfmt
// 5 after the archive writes the text of the damaged taxonomy database to its receiver, as its run
// alone, so the later search asks for the files again (`TaxdbRun::set_reads_tax_names`). Red where
// it keeps the archive's answer: the receiver is empty. The archive after outfmt 5 has no line.
#[test]
fn a_later_search_looks_names_up_by_its_own_formats() {
    let test = "a_later_search_looks_names_up_by_its_own_formats";
    let vars = [("BATCH_SIZE", "1"), ("BLASTDB", BAD_MAGIC)];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    const WRONG_MAGIC: &[u8] = b"Tax database file has wrong magic number.";
    let db = "tests/db_search/tm_cache_ngi";
    let letters = records_of("tests/db_search/tm_cache_ngi.fna").remove(0).1;
    let fasta = TempFasta::new(
        "scope_spans_names_apart.fna",
        &[("lcl|dup2 a", &letters), ("lcl|dup2 b", &letters)],
    );
    let query = fasta.0.display().to_string();
    let argv = argv_of("blastn", db, &query);
    for formats in [["11", "5"], ["5", "11"]] {
        let mut opened = [0; 2];
        let searched = searches(|| {
            opened = openings(|| {
                let marked = [(formats[0], false), (formats[1], true)];
                let (result, _, refused) = search_refusing(&argv, &marked);
                assert_eq!((result, refused), (Ok(()), vec![None; 2]), "{formats:?}");
            });
        });
        assert_eq!(
            (searched, opened[0]),
            (2, 1),
            "{formats:?}: two searches, one opening"
        );
    }
    let received = assert_later_receivers_as_alone(&argv, &["11", "5"]);
    assert!(holds(&received[1], WRONG_MAGIC), "outfmt 5's receiver");
    let (refused, received) = assert_receivers_as_alone(&argv, &["5", "11"]);
    assert_eq!(refused, vec![None; 2]);
    assert!(!holds(&received[1], WRONG_MAGIC), "the archive's receiver");
}

// A run of LOSAT Web searches its format groups one after another, each with its own parse of the
// argv, on one set of databases (`web_adapter::RunDatabases`, `api::run::search_database`; line
// LIB-SESSION `Held`): two hit list sizes (`-num_alignments 5`: the tables' 5, the pairwise
// report's 500) open the database of `-db` once, and that of `-filtering_db` once for each group's
// repeat search, and each group writes the report, the posts and the hits of its search on
// databases of its own. Until then each group of a run opened the database of `-db`.
#[test]
fn the_searches_of_a_web_run_open_their_databases_once() {
    let test = "the_searches_of_a_web_run_open_their_databases_once";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let repeats = ["-filtering_db", "tests/db_search/rpt_d4"];
    let runs = DUP2
        .iter()
        .map(|&run| (run, &[][..], 1))
        .chain([(DUP2[1], &repeats[..], 2)]);
    for ((program, db, query), more, databases) in runs {
        let query = format!("tests/db_search/q1c/{query}");
        let mut argv = argv_of(program, db, &query)[..6].to_vec();
        argv.extend_from_slice(&["-num_alignments", "5"]);
        argv.extend_from_slice(more);
        let groups: [&[(&str, bool)]; 2] = [&[("6", false), ("7", true)], &[("0", true)]];
        let mut held = crate::api::held::HeldDatabases::default();
        let mut called = Vec::new();
        let mut opened = [0; 2];
        let searched = searches(|| {
            opened = openings(|| {
                for group in groups {
                    called.push(search_called_on(
                        &mut held, &argv, group, true, None, None, false,
                    ));
                }
            });
        });
        let context = format!("{program} {more:?}");
        let opened_by_repeats = 2 * (databases - 1);
        assert_eq!(opened[0], 1 + opened_by_repeats, "{context}: the openings");
        assert_eq!(searched, 2 * databases, "{context}: both groups search");
        for (group, called) in groups.into_iter().zip(called) {
            let alone = search_called(&argv, group, true, None, None);
            assert_eq!(called.result, Ok(()), "{context} {group:?}");
            assert_eq!(called.refused, alone.refused, "{context} {group:?}");
            assert!(called.sinks == alone.sinks, "{context} {group:?}: reports");
            assert_eq!(called.posts, alone.posts, "{context} {group:?}");
            assert!(!called.hit_records.is_empty(), "{context} {group:?}: hits");
            assert_eq!(called.hit_records.len(), alone.hit_records.len());
        }
    }
}
