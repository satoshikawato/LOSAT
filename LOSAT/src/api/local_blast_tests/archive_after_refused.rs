//! The BLAST archive (outfmt 11) in a call whose formats each fail alone, as LOSAT Web's: it is the
//! archive of a call of outfmt 11 alone, also where the format before it was refused alone.
//!
//! The database list (`tests/db_search/t5`, `make_t5.py --dup-only`) holds `gb|DUP00001.1|` twice,
//! at OID 0 with a UTF8String title: the reads of the pairwise report, or its prefetch, post NCBI's
//! once-per-run warning of that title (803.10) at the first query, where the archive's own run posts
//! it at the second (`tests/archive_utf8_post.rs`). LOSAT refuses the pairwise report and outfmt 18
//! on that list. The archive that comes next writes the posts that the refused format left
//! (`diag_log::Posts::first_format`) to the call's diagnostics and saves none of them. The queries
//! of `WARNED` add a warning of the reader and a query without statistics, whose result warnings
//! no archive holds; psiblast's search ends there, with the error archive of outfmt 11 alone.

use super::support::{search_called_to, search_owned, TempFasta};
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
    let mut unlike = Vec::new();
    for &list in lists {
        let formats: Vec<(&str, bool)> = list.iter().map(|&outfmt| (outfmt, true)).collect();
        let called = search_owned(&argv, &formats, false, None, None);
        for (at, &outfmt) in list.iter().enumerate() {
            let alone = search_called_to(&argv, &[(outfmt, false)], false, None, None, false);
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
                &[&["0", "11"], &["5", "11"], &["18", "11"], &["0", "11", "6"]],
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
