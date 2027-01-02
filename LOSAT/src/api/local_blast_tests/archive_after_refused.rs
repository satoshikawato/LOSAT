//! The BLAST archive (outfmt 11) in a call whose formats each fail alone, as all but the argv's own
//! do in LOSAT Web: it is the archive of a call of outfmt 11 alone, also where the format before it
//! was refused alone.
//!
//! The database list (`tests/db_search/t5`, `make_t5.py --dup-only`) holds `gb|DUP00001.1|` twice,
//! at OID 0 with a UTF8String title: the reads of the pairwise report, or its prefetch, post NCBI's
//! once-per-run warning of that title (803.10) at the first query, where the archive's own run posts
//! it at the second (`tests/archive_utf8_post.rs`). LOSAT refuses outfmt 0, 5, 6, 7 and 18 on that
//! list. The archive that comes next writes the posts that the refused format left
//! (`diag_log::Posts::first_format`) to the call's diagnostics and saves none of them. The queries
//! of `WARNED` add a warning of the reader and a query without statistics, whose result warnings
//! no archive holds; psiblast's search ends there, with the error archive of outfmt 11 alone.
//!
//! A first format that stops inside its report leaves the posts of the queries after it: the
//! archive has them too (`QueryWarnings::hold_unreached`).

use super::support::{
    assert_rows_show_their_records, fixture_letters, search_called_to, search_owned,
    shows_own_records, OwnRecord, TempFasta,
};
use crate::cli::Commands;
use crate::lib_child_support;

const Q0: &[u8] = b"CFNKPDIMGHQNASQQWTCNQRLIYDMMFPYWDRQCFYQAWTSMSRYIFVGNPAVKTCVRKVRHFYKVALDRGMIWIRNMTAKSWPLQKGQCMQENRSRSYGRATHGHCDEIENFTTYIL";
const Q1: &[u8] = b"RCRKHWDWYRQWCAADKKDLNTRPMSGSNSEQSPKYRHDSTIGDIPWWGLKWYEWDEVSWCLAWYFSYGQTGFDFISVFEEVAQYTIRMIHWKTPTANQQENHVHIFGKFAKGALADFCV";
/// `Q0` with a character that the reader skips, with a warning.
const Q0_DIGIT: &[u8] = b"CFNKPDIMGHQNASQQWTCNQRLIYDMMFPYWDRQCFYQAWTSMSRYIFVGNPAVKTCVR1KVRHFYKVALDRGMIWIRNMTAKSWPLQKGQCMQENRSRSYGRATHGHCDEIENFTTYIL";
const FOUND: [(&str, &[u8]); 2] = [("q0", Q0), ("q1", Q1)];
const WARNED: [(&str, &[u8]); 4] = [
    ("q0", Q0),
    ("q1", Q1),
    ("qr", Q0_DIGIT),
    ("qx", &[b'X'; 40]),
];

/// The calls of the formats of `lists`, each failing alone, of `program` on the list with the UTF8String
/// title: what each format writes (an archive that fails too: its error archive) or is refused with
/// unlike a call of that format alone, one line each.
fn unlike_alone(program: &str, queries: &[(&str, &[u8])], lists: &[&[&str]]) -> Vec<String> {
    let query = TempFasta::new("archive_after_refused.faa", queries);
    let mut argv = vec![
        "losat",
        program,
        "-db",
        "tests/db_search/t5/pdo_none tests/db_search/t5/pds",
        "-evalue",
        "1e-5",
        "-query",
        query.0.to_str().expect("a UTF-8 path"),
    ];
    if program == "psiblast" {
        argv.extend(["-num_iterations", "1"]);
    }
    calls_unlike_alone(&argv, lists)
}

/// The calls of the formats of `lists`, each failing alone, of `argv`: `unlike_alone`.
fn calls_unlike_alone(argv: &[&str], lists: &[&[&str]]) -> Vec<String> {
    let program = argv[1];
    let mut unlike = Vec::new();
    for &list in lists {
        let formats: Vec<(&str, bool)> = list.iter().map(|&outfmt| (outfmt, true)).collect();
        let called = search_owned(argv, &formats, false, None, None);
        for (at, &outfmt) in list.iter().enumerate() {
            let alone = search_called_to(argv, &[(outfmt, false)], false, None, None, false);
            let error = called.result.clone().err().or(called.refused[at].clone());
            if error != alone.result.clone().err() {
                unlike.push(format!(
                    "{program} {list:?}: outfmt {outfmt} gives {error:?}, alone {:?}",
                    alone.result
                ));
            }
            if called.sinks[at] != alone.sinks[0] {
                unlike.push(format!(
                    "{program} {list:?}: outfmt {outfmt} writes {} bytes with {} warnings of 803.10, alone {} with {}",
                    called.sinks[at].len(),
                    utf8_posts(&called.sinks[at]),
                    alone.sinks[0].len(),
                    utf8_posts(&alone.sinks[0]),
                ));
            }
        }
    }
    unlike
}

/// How often `bytes` hold the code of the warning of a UTF8String title.
fn utf8_posts(bytes: &[u8]) -> usize {
    bytes.windows(8).filter(|text| text == b"(803.10)").count()
}

/// Both programs, both query files, in this process's environment.
fn assert_archives_as_alone() {
    let mut unlike = Vec::new();
    for program in ["blastp", "psiblast"] {
        for queries in [&FOUND[..], &WARNED] {
            unlike.extend(unlike_alone(
                program,
                queries,
                &[
                    &["0", "11"],
                    &["5", "11"],
                    &["18", "11"],
                    &["0", "11", "6"],
                    &["6", "7", "11"],
                ],
            ));
        }
    }
    assert!(unlike.is_empty(), "{}", unlike.join("\n"));
}

#[test]
fn an_archive_after_a_refused_format_saves_none_of_its_posts() {
    let test = "an_archive_after_a_refused_format_saves_none_of_its_posts";
    // No variable: the reader's batches, which put blastp's two queries in one.
    if lib_child_support::in_child(module_path!(), test, &[]) {
        assert_archives_as_alone();
    }
}

#[test]
fn an_archive_after_a_refused_format_of_one_query_a_batch_saves_none_of_its_posts() {
    let test = "an_archive_after_a_refused_format_of_one_query_a_batch_saves_none_of_its_posts";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_archives_as_alone();
    }
}

#[test]
fn an_archive_after_a_refused_format_that_reads_one_by_one_saves_none_of_its_posts() {
    let test = "an_archive_after_a_refused_format_that_reads_one_by_one_saves_none_of_its_posts";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if lib_child_support::in_child(module_path!(), test, &vars) {
        assert_archives_as_alone();
    }
}

/// The tables stop at the first query's row of `gnl|PIG|x001`, whose lookup throws (those of BLASTN,
/// BLASTP, BLASTX and TBLASTX, which show each hit's own record, look nothing up and write both
/// queries' rows), and the archive
/// goes on: it has the reader's warning of the last query, whose record holds a character that the
/// reader skips, and NCBI's posts of the bytes of its title that the stream of the batch's search
/// strategy request replaces, as outfmt 11 alone. Every program; also a second archive. The query
/// between them (11,000 residues) fills a batch of blastp, psiblast, blastx and tblastx, so that
/// the last query is in a later batch than the first also without a variable, as in LOSAT Web. And
/// a protein program's outfmt 5 that stops for a matrix name that NCBI's XML does not know
/// (`ReportOutputs::ends_at_xml_failure`): the archive before or after it has all of that, and the
/// strategy file every request where the archive is the first format.
fn assert_archives_have_every_query() {
    let read = |path: &str| {
        let text = std::fs::read(path).expect("a fixture");
        let letters = text.splitn(2, |&byte| byte == b'\n').nth(1);
        let letters = letters.expect("a record's letters").to_vec();
        letters
            .into_iter()
            .filter(|byte| !byte.is_ascii_whitespace())
            .collect::<Vec<u8>>()
    };
    let digit_in = |mut letters: Vec<u8>| {
        letters.insert(60, b'1');
        letters
    };
    // A linear congruential generator's letters.
    let filler = |letters: &[u8], count: usize| {
        let mut state = 1u32;
        std::iter::repeat_with(|| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            letters[(state >> 16) as usize % letters.len()]
        })
        .take(count)
        .collect::<Vec<u8>>()
    };
    let file = super::support::temp_path("archive_unreached.asn");
    let warned = |argv: &[&str], text: &[u8]| {
        let archive = search_called_to(argv, &[("11", false)], false, None, None, false);
        assert_eq!(archive.result, Ok(()), "{}", argv[1]);
        let mut windows = archive.sinks[0].windows(text.len());
        assert!(windows.any(|window| window == text), "{}", argv[1]);
        archive.sinks[0].len()
    };
    let mut unlike = Vec::new();
    for (program, kind, letters) in [
        ("blastp", 'p', "faa"),
        ("psiblast", 'p', "faa"),
        ("tblastn", 'n', "faa"),
        ("blastn", 'n', "fna"),
        ("blastx", 'p', "fna"),
        ("tblastx", 'n', "fna"),
    ] {
        let [q0, q1] =
            ["hd_q0", "hd_q1"].map(|name| read(&format!("tests/db_search/t5/{name}.{letters}")));
        let fill = match letters {
            "faa" => filler(b"ARNDCQEGHILKMFPSTWYV", 11_000),
            _ => filler(b"ACGT", 33_000),
        };
        let query = TempFasta::new(
            "archive_unreached.fa",
            &[
                ("stop", &q1),
                ("fill", &fill),
                ("digit \u{e9}", &digit_in(q0)),
            ],
        );
        let list = format!("tests/db_search/t5/{kind}pig1 tests/db_search/t5/{kind}ds");
        let mut argv = vec![
            "losat",
            program,
            "-db",
            &list,
            "-evalue",
            "1e-5",
            "-query",
            query.0.to_str().expect("a UTF-8 path"),
        ];
        if program == "psiblast" {
            argv.extend(["-num_iterations", "1"]);
        }
        let table = search_called_to(&argv, &[("6", false)], false, None, None, false);
        if shows_own_records(program) {
            assert_eq!(table.result, Ok(()), "{program}: outfmt 6 alone");
            // The protein records' letters, or the nucleotide records'.
            let letters = if kind == 'p' { "faa" } else { "fna" };
            let own = [
                ("gnl|PIG|x001 throwing record", "hd_q1"),
                ("gb|DUP00001.1| subject record", "hd_q0"),
            ]
            .map(|(defline, name)| {
                let path = format!("tests/db_search/t5/{name}.{letters}");
                OwnRecord::new(defline, &fixture_letters(&path))
            });
            assert_rows_show_their_records(&argv, &own, &["gnl|PIG|x001", "gb|DUP00001.1|"]);
        } else {
            assert!(table.result.is_err(), "{program}: outfmt 6 alone writes");
        }
        let length = warned(&argv, b"Ignoring invalid residues");
        let lists: [&[&str]; 3] = [&["6", "11"], &["6", "7", "11"], &["6", "11", "11"]];
        unlike.extend(calls_unlike_alone(&argv, &lists));
        argv.extend([
            "-export_search_strategy",
            file.to_str().expect("a UTF-8 path"),
        ]);
        // The request's posts of the title's byte outside ASCII.
        assert!(warned(&argv, b"(803.7)") > length, "{program}");
        let mut requested = calls_unlike_alone(&argv, &lists);
        if program != "blastn" {
            // Known to the search, not to NCBI's XML, which reads the name as typed.
            argv.extend(["-matrix", "blosum62"]);
            warned(&argv, b"(803.7)");
            let alone = std::fs::read(&file).expect("the strategy file");
            let xml = search_called_to(&argv, &[("5", false)], false, None, None, false);
            let error = xml.result.expect_err("outfmt 5 alone writes");
            assert!(error.contains("unsupported score matrix"), "{error}");
            requested.extend(calls_unlike_alone(&argv, &[&["5", "11"], &["11", "5"]]));
            let formats = [("11", false), ("5", true)];
            assert_eq!(
                search_owned(&argv, &formats, false, None, None).result,
                Ok(())
            );
            if std::fs::read(&file).expect("the strategy file") != alone {
                requested.push(format!("{program}: the strategy file of {formats:?}"));
            }
        }
        unlike.extend(
            requested
                .into_iter()
                .map(|line| format!("-export_search_strategy: {line}")),
        );
        let _ = std::fs::remove_file(&file);
    }
    assert!(unlike.is_empty(), "{}", unlike.join("\n"));
}

#[test]
fn an_archive_after_a_table_that_stops_has_the_posts_of_every_query() {
    let test = "an_archive_after_a_table_that_stops_has_the_posts_of_every_query";
    if lib_child_support::in_child(module_path!(), test, &[]) {
        assert_archives_have_every_query();
    }
}

#[test]
fn an_archive_after_a_table_that_stops_has_the_posts_of_every_batch() {
    let test = "an_archive_after_a_table_that_stops_has_the_posts_of_every_batch";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_archives_have_every_query();
    }
}

/// The library's calls and LOSAT Web's of the pairwise report and the archive on the same list, in
/// the programs whose report LOSAT refuses there: the text of the refusal is that of outfmt 0 alone.
/// And the archive that refuses alone, where one batch's Seq-aligns read a title with a byte outside
/// ASCII (803.7) and the UTF8String title: refused after a format that posted 803.10 before too.
#[test]
fn a_call_refuses_the_report_and_the_archive_as_each_alone() {
    let test = "a_call_refuses_the_report_and_the_archive_as_each_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let tail: &[u8] = b"SAHEFEFYHYQHPDQRMDSHQCTGHCGTGNQQITMDDPCSKHQNPPPPEPNCRFMCLVNT";
    let both = [Q1, tail].concat();
    let protein = TempFasta::new("archive_both_titles.faa", &[("q0", Q0), ("u", &both)]);
    let protein = protein.0.to_str().expect("a UTF-8 path");
    let mut unlike = Vec::new();
    for (program, kind, query) in [
        ("blastp", 'p', "tests/db_search/t5/hd_q.faa"),
        ("psiblast", 'p', "tests/db_search/t5/hd_q.faa"),
        ("tblastn", 'n', "tests/db_search/t5/hd_q.faa"),
        ("blastn", 'n', "tests/db_search/t5/hd_q.fna"),
        ("blastx", 'p', "tests/db_search/t5/hd_q.fna"),
        ("tblastx", 'n', "tests/db_search/t5/hd_q.fna"),
    ] {
        let list = format!("tests/db_search/t5/{kind}do_none tests/db_search/t5/{kind}ds");
        let argv = [
            "losat", program, "-query", query, "-db", &list, "-evalue", "1e-5",
        ];
        unlike.extend(super::diverge::owned_unlike_alone(
            &argv,
            &["0", "11"],
            &[true, false],
        ));
        if query.ends_with(".faa") {
            let list = format!("{list} tests/db_search/tchar/tc_fam5_{kind}");
            let argv = [
                "losat", program, "-query", protein, "-db", &list, "-evalue", "1e-5",
            ];
            let alone = search_called_to(&argv, &[("11", false)], false, None, None, false);
            assert!(alone.result.is_err(), "{program}: outfmt 11 alone writes");
            unlike.extend(super::diverge::owned_unlike_alone(
                &argv,
                &["6 qseqid evalue bitscore", "11"],
                &[true, false],
            ));
        }
    }
    assert!(unlike.is_empty(), "{}", unlike.join("\n"));
}

/// psiblast refuses outfmt 18 in its second round alone, at the subject reads of its PSSM: the
/// archive of that call goes on and writes the bytes of outfmt 11 alone (LOSAT Web's form, the
/// archive the argv's own format, before and after outfmt 18). The PSSM file is that of the call's
/// first format alone, also where that format is refused (`api::alone::rerun_command`).
#[test]
fn a_round_that_refuses_outfmt_18_leaves_the_archive_its_run() {
    let file = super::support::temp_path("archive_round_refusal.asc");
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/psiblast_line_apart/r_q.faa",
        "-db",
        "tests/db_search/psiblast_line_apart/r0 tests/db_search/psiblast_line_apart/r1 tests/db_search/psiblast_line_apart/r2",
        "-num_iterations",
        "3",
        "-evalue",
        "1",
        "-inclusion_ethresh",
        "1e-30",
        "-max_target_seqs",
        "2",
        "-save_pssm_after_last_round",
        "-out_ascii_pssm",
        file.to_str().expect("a UTF-8 path"),
    ];
    let take_file = || {
        let bytes = std::fs::read(&file).unwrap_or_default();
        let _ = std::fs::remove_file(&file);
        bytes
    };
    let report = search_called_to(&argv, &[("18", false)], false, None, None, false);
    let report_pssm = take_file();
    let refusal = report.result.expect_err("outfmt 18 alone writes");
    assert!(refusal.contains("past the last row"), "{refusal}");
    let alone = search_called_to(&argv, &[("11", false)], false, None, None, false);
    assert_eq!(alone.result, Ok(()));
    let archive_pssm = take_file();
    assert!(!report_pssm.is_empty() && report_pssm != archive_pssm);
    for (archive, formats, pssm) in [
        (0, [("11", false), ("18", true)], &archive_pssm),
        (1, [("18", true), ("11", false)], &report_pssm),
    ] {
        let called = search_owned(&argv, &formats, false, None, None);
        assert_eq!(called.result, Ok(()), "{formats:?}");
        assert_eq!(
            called.refused[1 - archive].as_ref(),
            Some(&refusal),
            "{formats:?}"
        );
        assert!(
            called.sinks[archive] == alone.sinks[0],
            "{formats:?}: the archive"
        );
        assert!(take_file() == *pssm, "{formats:?}: the PSSM file");
    }
}

/// The command of a format's run alone in the harness of these tests (`support::call_command`
/// without the call's files) reads no name of the call's strategy file, which its shared search
/// makes on the disk: the command holds the strategy's request, unrefused, whatever the name. A
/// file of the working directory is such a name as the call's file `C:\...` on Windows, which the
/// names of LOSAT Web's run, Linux's, read as one of that directory and refuse: the run alone then
/// ended at its first request, without the posts that the call's shared search had written.
#[test]
fn a_run_alone_of_the_harness_reads_no_name_of_the_strategy_file() {
    for program in [
        "blastp", "psiblast", "tblastn", "blastn", "blastx", "tblastx",
    ] {
        let argv = [
            "losat",
            program,
            "-query",
            "q.fa",
            "-subject",
            "s.fa",
            "-export_search_strategy",
            "Cargo.toml",
        ]
        .map(str::to_owned);
        let strategy = match super::support::call_command(&argv, Some(6), false) {
            Commands::Blastp(args) => args.strategy,
            Commands::Blastn(args) => args.strategy,
            Commands::Blastx(args) => args.strategy,
            Commands::Tblastn(args) => args.strategy,
            Commands::Tblastx(args) => args.strategy,
            _ => None,
        };
        let strategy = strategy.expect("the strategy's request");
        assert!(!strategy.refused(), "{program}");
    }
}
