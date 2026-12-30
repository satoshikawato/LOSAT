//! A format that a call's shared search cannot serve is its run alone (line RG-XT item X7-2h, unit
//! U1b; PLAN_X72H rules 2, 3 and 5): through the owner of a format's run alone in a call
//! (`ReportOutputs::search_formats_alone`, `support::search_owned`), as the library's `api::run`
//! and LOSAT Web's searches call it, each format of a call of several formats writes, refuses
//! alone or fails the call as its command line alone does. Each cause of PLAN_X72H section 2 by
//! its example there (K1-K4, K8, K10-K12), the kept tests of the parked branches of X7-2h PR 2
//! (section 3: the holder's subject of `tests/db_search/hr2dl` in every program and beside a
//! format that does not prefetch, LOSAT Web's psiblast run W1, the parsed title of
//! `tests/db_search/tchar` in every program, the joined hits of `njoined` and `pfound_v5`, the
//! subject id of `psr_gimn` that one format refuses alone), and one test per error of the run that
//! no format's check gives (K10's archive bail, K12's `PRE_FETCH_SEQS_LIMIT` reading, TX17's
//! outfmt 17 of TBLASTX). Each failed on dev, whose calls refused or failed where each format
//! writes alone; the engines' own calls (`support::search_called`) still refuse there (their
//! callers' owner runs the formats alone), but for K8's finds by a Seq-id that `-parse_deflines`
//! read, which they write or refuse as each format alone since #2258.

use super::support::{call_with_receivers_as_alone, search_called_to, search_owned};
use crate::lib_child_support;

/// What the command line of each format of `outfmts` of `argv` alone writes (`Ok`: its bytes)
/// or fails with (`Err`: its error), and its posts: a call of that format alone.
fn alone(argv: &[&str], outfmts: &[&str]) -> Vec<(Result<Vec<u8>, String>, Vec<u8>)> {
    outfmts
        .iter()
        .map(|&outfmt| {
            let mut called = search_called_to(argv, &[(outfmt, false)], false, None, None, false);
            (called.result.map(|()| called.sinks.remove(0)), called.posts)
        })
        .collect()
}

/// The calls of `outfmts` of `argv` through the owner of a format's run alone, in LOSAT Web's form
/// (its first format, the argv's own, fails the call; the others fail alone) and in the library's
/// (every format fails the call), are each format's command line alone ([`alone`]): the call
/// fails with the error of its first format that fails the call and whose run alone fails, and
/// else each format writes its alone bytes or, failing alone, holds its alone error.
fn assert_owned_as_alone(argv: &[&str], outfmts: &[&str]) {
    assert_alike(owned_unlike_alone(argv, outfmts, &[true, false]));
}

/// [`assert_owned_as_alone`] in the forms `forms` (`true`: LOSAT Web's, `false`: the library's).
fn assert_owned_as_alone_in(argv: &[&str], outfmts: &[&str], forms: &[bool]) {
    assert_alike(owned_unlike_alone(argv, outfmts, forms));
}

/// Fails with every call that `unlike` names (`owned_unlike_alone`, of one or more calls).
fn assert_alike(unlike: Vec<String>) {
    assert!(
        unlike.is_empty(),
        "{} unlike alone:\n{}",
        unlike.len(),
        unlike.join("\n")
    );
}

/// Where `written` first differs from `alone` (their lengths, the first byte that differs and the
/// text around it in each), for a failing comparison that does not print whole reports.
fn first_difference(written: &[u8], alone: &[u8]) -> String {
    let at = written
        .iter()
        .zip(alone)
        .position(|(a, b)| a != b)
        .unwrap_or(written.len().min(alone.len()));
    let around = |bytes: &[u8]| {
        let start = at.saturating_sub(120);
        String::from_utf8_lossy(&bytes[start.min(bytes.len())..(at + 240).min(bytes.len())])
            .into_owned()
    };
    format!(
        "{} bytes, alone {}, first difference at byte {at}:\n--- written\n{}\n--- alone\n{}",
        written.len(),
        alone.len(),
        around(written),
        around(alone)
    )
}

/// The calls of [`assert_owned_as_alone`] in the forms `forms` (`true`: LOSAT Web's, `false`: the
/// library's): what each call does unlike each format's command line alone, one line each (empty
/// where every call is alike), so that a test of several calls names every one that fails.
pub(super) fn owned_unlike_alone(argv: &[&str], outfmts: &[&str], forms: &[bool]) -> Vec<String> {
    let alone = alone(argv, outfmts);
    let mut unlike = Vec::new();
    for &web in forms {
        let formats: Vec<(&str, bool)> = outfmts
            .iter()
            .enumerate()
            .map(|(at, &outfmt)| (outfmt, web && at > 0))
            .collect();
        let label = format!("{argv:?} {outfmts:?} (LOSAT Web's form: {web})");
        unlike.extend(formats_unlike_alone(argv, &formats, &alone, &label));
    }
    unlike
}

/// The call of `formats` (each `-outfmt` value and whether it fails alone) of `argv` through the
/// owner of a format's run alone, against each format's command line alone (`alone`, by place):
/// the call fails with the error of its first format that fails the call and whose run alone fails,
/// and else each format writes its alone bytes or, failing alone, holds its alone error; what it
/// does unlike that, one line each, after `label`.
fn formats_unlike_alone(
    argv: &[&str],
    formats: &[(&str, bool)],
    alone: &[(Result<Vec<u8>, String>, Vec<u8>)],
    label: &str,
) -> Vec<String> {
    let called = search_owned(argv, formats, false, None, None);
    let call_error = alone
        .iter()
        .zip(formats)
        .filter(|(_, format)| !format.1)
        .find_map(|((result, _), _)| result.clone().err());
    if called.result.clone().err() != call_error {
        return vec![format!(
            "{label}: the call {:?}, alone {call_error:?}",
            called.result
        )];
    }
    let mut unlike = Vec::new();
    if called.result.is_err() {
        return unlike;
    }
    for (at, (sink, (result, _))) in called.sinks.iter().zip(alone).enumerate() {
        let outfmt = formats[at].0;
        match result {
            Ok(_) if called.refused[at].is_some() => unlike.push(format!(
                "{label}: outfmt {outfmt} refused ({:?}) where it writes alone",
                called.refused[at]
            )),
            Ok(bytes) if sink != bytes => unlike.push(format!(
                "{label}: outfmt {outfmt} as alone ({})",
                first_difference(sink, bytes)
            )),
            Ok(_) => {}
            Err(error) if called.refused[at].as_ref() != Some(error) => unlike.push(format!(
                "{label}: outfmt {outfmt} holds {:?} where it fails alone with {error:?}",
                called.refused[at]
            )),
            Err(_) => {}
        }
    }
    unlike
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K10: a check of one format made for the whole run (`note_archive_database_filter`: `-dbsize` with
// the archive over a list that keeps no sequence of the database), an error of the run that no
// format's check gives: every format diverges, and each takes its run alone, in which the
// archive alone refuses and the others write (dev failed the call; GRCA row db.cnt.l0.bn.dbsize).
#[test]
fn a_run_level_refusal_of_the_archive_is_the_archives_alone_k10() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/dbcounts/l0",
        "-query",
        "tests/db_search/taxfilter/q.fna",
        "-task",
        "blastn",
        "-dbsize",
        "100000",
    ];
    let own = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score";
    assert_owned_as_alone(&argv, &[own, "6", "7", "11", "0"]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K12: `PRE_FETCH_SEQS_LIMIT` that does not read as a number, an error of the run where NCBI's
// comes only in the formats that prefetch (`s_PreFetchSeqs`): every format diverges and takes its
// run alone, in which the archive (outfmt 11) writes and the formats that prefetch fail (dev failed
// the call; GRCA row db.bxenv.prefetch.abc.6). In a child with the variable.
#[test]
fn a_run_level_prefetch_limit_error_is_each_formats_alone_k12() {
    let test = "a_run_level_prefetch_limit_error_is_each_formats_alone_k12";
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
    assert_owned_as_alone(&argv, &["11", "6", "7", "0"]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2874-2886
// TX17: TBLASTX's outfmt 17 (SAM, which only BLASTN and BLASTP write), whose error NCBI raises in
// the formatting handler of that format's run, an error of the call's run: every format diverges
// and takes its run alone, in which outfmt 17 fails and the others write (dev failed the call).
#[test]
fn a_run_level_format_error_is_that_formats_alone_tx17() {
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/fasta/outfmt11/arch_tbx_q.fna",
        "-subject",
        "tests/fasta/outfmt11/arch_tbx_s.fna",
    ];
    assert_owned_as_alone(&argv, &["6", "17"]);
    assert_owned_as_alone(&argv, &["0", "17", "7"]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K1: one title reading for the call (`TitleReads::of_outfmts`, the strictest for two or more
// formats): a reported sequence whose stored title holds a byte outside ' '..'~' refused in every
// format, where each format alone reads its own title (PLAN_X72H's example, GRCA row
// db.tchar.blastn.0h: `-html`, LOSAT Web's [0*,6,7,11]); and the parsed title of `tc_ps_n` and
// `tc_ps_p`, which outfmt 6 refuses alone and outfmt 8 writes, in every program and both orders
// (the kept tests of 9de768d246, branch -2lt).
#[test]
fn each_format_reads_a_stored_title_as_alone_k1() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/tchar/tc_n",
        "-query",
        "tests/db_search/tchar/tc_q1.fna",
        "-html",
    ];
    let mut unlike = owned_unlike_alone(&argv, &["0", "6", "7", "11"], &[true, false]);
    for (program, db, query) in [
        ("blastn", "tc_ps_n", "tc_q1.fna"),
        ("blastp", "tc_ps_p", "tc_q1.faa"),
        ("tblastn", "tc_ps_n", "tc_q1.faa"),
        ("tblastx", "tc_ps_n", "tc_q1.fna"),
    ] {
        let db = format!("tests/db_search/tchar/{db}");
        let query = format!("tests/db_search/tchar/{query}");
        let argv = ["losat", program, "-db", &db, "-query", &query];
        for outfmts in [["8", "6"], ["6", "8"]] {
            unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
        }
    }
    assert_alike(unlike);
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// K2: one walk of the reported subjects with one merged throw answer and the first format's
// prefetch (`FormatThrow::and`): a list mixing a database of parsed Seq-ids with a plain one, in
// which the formats' runs alone end apart at a lookup that throws, refused in every format
// (PLAN_X72H's example, GRCA row db.mdb.bn.mixed.6: LOSAT Web's [8*,6,7,11,0]).
#[test]
fn each_format_ends_at_a_throwing_lookup_as_alone_k2() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/multidb/na tests/db_search/multidb/nnp",
        "-query",
        "tests/db_search/taxfilter/q.fna",
    ];
    assert_owned_as_alone(&argv, &["8", "6", "7", "11", "0"]);
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// K3: a database sequence whose Seq-align id NCBI BLAST+'s lookup gives another sequence of the
// database first (`tests/db_search/hr2dl`, the `xh` rows of `db.hr2.dl.*`), in a call whose formats
// NCBI ends at different places after a lookup that throws (outfmt 0 beside 6, 15 beside 6): each
// format writes as its command line alone, in every program (the kept tests of 0be6882ddb, branch
// -2lk: the call was refused in every format, although each format writes alone; lead answer L14).
#[test]
fn formats_that_end_apart_after_a_throw_write_a_holders_subject_as_alone_k3() {
    let mut unlike = Vec::new();
    for (program, query, volumes) in [
        ("blastn", "qxh.fna", ["dlnA", "dlnB", "dlnC"]),
        ("tblastx", "qxh.fna", ["dlnA", "dlnB", "dlnC"]),
        ("tblastn", "qxh.faa", ["dlnA", "dlnB", "dlnC"]),
        ("blastx", "qxh.fna", ["dlpA", "dlpB", "dlpC"]),
        ("psiblast", "qxh.faa", ["dlpA", "dlpB", "dlpC"]),
    ] {
        let db = volumes
            .map(|volume| format!("tests/db_search/hr2dl/{volume}"))
            .join(" ");
        let query = format!("tests/db_search/hr2dl/{query}");
        let argv = ["losat", program, "-query", &query, "-db", &db];
        for outfmts in [["6", "15"], ["15", "6"], ["0", "6"], ["6", "0"]] {
            unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
        }
    }
    assert_alike(unlike);
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// K3 in LOSAT Web's psiblast run of two rounds whose own format is outfmt 8 beside the Web's 0, 6,
// 7 and 11 (`tests/db_search/multidb`: `pq_1` on `xpP vpP`, a sequence of `vpP` holding the
// Seq-align id `ref|NP_100001|` of `xpP`'s): each format writes as its command line alone (the
// kept test of 0be6882ddb: the call was refused in every format; lead answer L14).
#[test]
fn a_web_psiblast_call_of_two_rounds_writes_each_format_as_alone_k3() {
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/multidb/pq_1.faa",
        "-db",
        "tests/db_search/multidb/xpP tests/db_search/multidb/vpP",
        "-num_iterations",
        "2",
    ];
    // The library's form: LOSAT Web's joined archive ends after the search (`joined_ends`, the
    // adapter's and `api::run`'s), which this call does not make.
    assert_owned_as_alone_in(&argv, &["8", "0", "6", "7", "11"], &[false]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp (cited at
// `common::database::check_shown_parsed_subject`)
// K4: a sequence that NCBI BLAST+'s formatters do not find (`lcl|s#1` of `tests/db_search/seqannot/
// tdel` under `-parse_deflines`), refused for the call where outfmt 8 alone writes (PLAN_X72H's
// example, GRCA row db.dbtitle.blastn.qdel.8: LOSAT Web's [8*,6,7,11,0]).
#[test]
fn each_format_writes_or_refuses_an_unfound_sequence_as_alone_k4() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/seqannot/tdel",
        "-query",
        "tests/db_search/seqannot/q2n_del.fa",
        "-parse_deflines",
    ];
    assert_owned_as_alone(&argv, &["8", "6", "7", "11", "0"]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp (cited at
// `report::defline` `refuse_punctuation_title`)
// K11: the refusal of a title of punctuation applied to the call where only some formats' runs
// reach it (PLAN_X72H's example, GRCA row db.dxs.blastn.dnar.16: LOSAT Web's [16*,6,7,11,0]).
#[test]
fn each_format_writes_or_refuses_a_title_of_punctuation_as_alone_k11() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/dxs_n",
        "-query",
        "tests/fasta/outfmt0/dxs_na_r.fna",
    ];
    assert_owned_as_alone(&argv, &["16", "6", "7", "11", "0"]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// K8: outfmt 5's run scope beside the batch-scope formats, where a database sequence named like an
// earlier batch's generated query id gets the interim refusal of the batch-scope formats (PLAN_X72H's
// example, GRCA row db.x7.bp.tax.n2: LOSAT Web's [5*,6,7,11,0], `BATCH_SIZE=1` and a taxonomy
// database of a bad magic number). In a child with the variables.
#[test]
fn each_format_reads_an_earlier_batchs_generated_id_as_alone_k8() {
    let test = "each_format_reads_an_earlier_batchs_generated_id_as_alone_k8";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/taxdb/bad_magic")
        .display()
        .to_string();
    let vars = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let argv = [
        "losat",
        "blastp",
        "-db",
        "tests/db_search/x7r/r4ptax",
        "-query",
        "tests/db_search/x7r/r4qna.fa",
    ];
    assert_owned_as_alone(&argv, &["5", "6", "7", "11", "0"]);
}

// An error of a format's own writer with which its run alone ends alike (`AloneExact`: NCBI's XML
// stream at a query title of a byte >= 0x80, outfmt 5's header; R0 of PLAN_X72H, where NCBI BLAST+
// 2.17.0 exits 255 too) fails LOSAT Web's call at once, its own format being the first: the other
// formats are not written whole by a shared search that goes on, and no format is searched again;
// the call's error is that format's alone.
#[test]
fn an_error_of_the_own_formats_writer_fails_the_call_at_once() {
    let query = super::support::temp_path("u1b_utf8_title.fa");
    std::fs::write(
        &query,
        b">q1 \xc3\xa9t\xc3\xa9\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAV\n",
    )
    .expect("the query");
    let path = query.display().to_string();
    let argv = [
        "losat",
        "blastp",
        "-db",
        "tests/db_search/multidb/pP",
        "-query",
        &path,
    ];
    let (alone_five, _) = &alone(&argv, &["5"])[0];
    let error = alone_five
        .clone()
        .expect_err("outfmt 5 alone fails at the query's title");
    let formats = [("5", false), ("6", true), ("7", true), ("0", true)];
    let called = search_owned(&argv, &formats, false, None, None);
    assert_eq!(
        called.result.as_ref().err(),
        Some(&error),
        "the call's error"
    );
    assert!(
        called.sinks[1].is_empty(),
        "the shared search stopped at the own format's error, before outfmt 6's rows"
    );
    let _ = std::fs::remove_file(&query);
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// K3 beside a format whose batches do not prefetch (outfmt 8, 9, 11, 12), before or after it, on
// the holder's subject of `tests/db_search/hr2dl`: the other format is another throw answer and
// writes with its own answer's reported subjects, as its command line alone (the kept tests of
// 497f096fa9 and b260889956, branches -2lk and -2lktx: every format wrote the first format's
// report, whose subjects are not the other format's; the second format's bytes differed, or the
// run stopped on the engine identities of a subject's letters).
#[test]
fn a_format_beside_one_that_does_not_prefetch_writes_its_own_answers_subjects_k3() {
    let db = "tests/db_search/hr2dl/dlnA tests/db_search/hr2dl/dlnB tests/db_search/hr2dl/dlnC";
    let mut unlike = Vec::new();
    for program in ["blastn", "tblastx"] {
        let argv = [
            "losat",
            program,
            "-query",
            "tests/db_search/hr2dl/qxh.fna",
            "-db",
            db,
        ];
        for outfmts in [
            ["8", "0"],
            ["8", "15"],
            ["9", "5"],
            ["9", "6"],
            ["11", "16"],
            ["12", "1"],
            ["0", "8"],
            ["5", "9"],
            ["16", "11"],
            ["6", "12"],
            ["18", "8"],
        ] {
            unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
        }
    }
    assert_alike(unlike);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K3 of one or two throw answers where one format refuses alone the joined hits of two database
// sequences whose Seq-align ids it counts as one sequence (`common::database::refuse_joined_hits`): database
// sequences 1 and 0 of `tests/db_search/ids/njoined` (BLASTN, TBLASTN) and gb|DDD00004| beside
// gb|DDD00004.1| of `pfound_v5` (BLASTX); outfmt 5 beside outfmt 6 (two answers, both
// prefetching) and the same columns with and without qcovs (one answer). Each format writes or
// refuses as its command line alone (the kept tests of a32fa1743a, c8e1c6b55d and 54191c190a,
// branches -2lk, -2lktn and -2lkbx: a refusal of one format failed the whole call).
#[test]
fn formats_of_one_or_two_answers_write_or_refuse_joined_hits_as_alone_k3() {
    let columns = ["6 qseqid evalue", "6 qseqid evalue qcovs"];
    let blastn = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/ids/njoined",
        "-query",
        "tests/seqid/fasta/qnucl.fa",
    ];
    let mut unlike = owned_unlike_alone(&blastn, &columns, &[true, false]);
    let tblastn = [
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/ids/njoined",
        "-query",
        "tests/seqid/fasta/qprot.fa",
        "-max_hsps",
        "1",
    ];
    let blastx = [
        "losat",
        "blastx",
        "-db",
        "tests/db_search/ids/pfound_v5",
        "-query",
        "tests/db_search/ids/pfound_q4.fna",
        "-evalue",
        "1e-20",
    ];
    for argv in [&tblastn, &blastx] {
        for outfmts in [["6", "5"], ["5", "6"], columns] {
            unlike.extend(owned_unlike_alone(argv, &outfmts, &[true, false]));
        }
    }
    assert_alike(unlike);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K3 where every format of the call fails alone in the checks of its answer (database sequences 1
// and 0 of `tests/db_search/ids/njoined`, whose Seq-align ids TBLASTX's outfmt 5 and outfmt 0 show
// as one hit): each format holds its alone error and the bytes that its run alone writes before
// it, and the call, whose formats all fail alone, succeeds (the kept test of 18f106620a, branch
// -2lktx).
#[test]
fn formats_that_all_fail_alone_write_their_alone_bytes_k3() {
    let argv = [
        "losat",
        "tblastx",
        "-db",
        "tests/db_search/ids/njoined",
        "-query",
        "tests/seqid/fasta/qnucl.fa",
        "-max_hsps",
        "1",
    ];
    for outfmts in [["5", "0"], ["0", "5"]] {
        let alone: Vec<(Option<String>, Vec<u8>)> = outfmts
            .iter()
            .map(|&outfmt| {
                let mut called =
                    search_called_to(&argv, &[(outfmt, false)], false, None, None, false);
                (called.result.err(), called.sinks.remove(0))
            })
            .collect();
        assert!(
            alone.iter().all(|(error, _)| error.is_some()),
            "{outfmts:?}: every format refuses alone"
        );
        let formats: Vec<(&str, bool)> = outfmts.iter().map(|&outfmt| (outfmt, true)).collect();
        let called = search_owned(&argv, &formats, false, None, None);
        assert_eq!(called.result, Ok(()), "{outfmts:?}: the call");
        for (at, (error, bytes)) in alone.iter().enumerate() {
            let outfmt = outfmts[at];
            assert_eq!(
                &called.refused[at], error,
                "outfmt {outfmt}: its alone error"
            );
            assert!(
                &called.sinks[at] == bytes,
                "outfmt {outfmt}: the bytes of its run alone"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A format that fails alone on its subject ids is read by no other (review RV-L2K3TX B1): the
// formatters do not find the sequence gim|456 of `tests/db_search/ids/psr_gimn`, so LOSAT refuses
// a table that prints its subject id (rows db.id.psr.gim.bnm6.reject and .bnm6q): outfmt
// "6 qseqid sseqid evalue" refuses alone, "6 qseqid evalue" writes alone, and in one call each does
// as alone, in both orders (the kept test of 497f096fa9, branch -2lk, whose pdb|1ABC| of
// `tests/db_search/kb12i/pn4` LOSAT writes since #2239).
#[test]
fn a_format_that_fails_alone_on_its_subject_ids_is_read_by_no_other_k3() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/ids/psr_gimn",
        "-query",
        "tests/db_search/ids/psr_qm.fna",
    ];
    let (reads, plain) = ("6 qseqid sseqid evalue", "6 qseqid evalue");
    let each = alone(&argv, &[reads, plain]);
    assert!(each[0].0.is_err(), "{reads} refuses alone");
    assert!(each[1].0.is_ok(), "{plain} writes alone");
    let mut unlike = Vec::new();
    for outfmts in [[plain, reads], [reads, plain]] {
        unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
    }
    assert_alike(unlike);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// Kept case 2 (K8, K16): a query of a later query batch (the first record padded past its batch)
// that finds a database sequence by the id of an earlier batch's query (a Seq-id read under
// `-parse_deflines`, or blastp's generated `lcl|Query_1`): NCBI BLAST+ 2.17.0 keeps the run's scope
// for outfmt 5 and one batch's for the other formats, so outfmt 5 shows that query and the others
// the database sequence (BLASTX's and TBLASTN's outfmt 5 refuses it alone). Each format writes or
// refuses as its command line alone, in every program (the kept tests of 4b703127e1 and the
// generated id of 86bec36437, branch -2lk2: the formats of one batch's scope refused the find
// beside outfmt 5). The engines' own call still refuses blastp's generated id
// (`support::assert_refused_beside_outfmt_5`); the finds of the four other programs are each format's
// as alone there too since #2258 (each program's test
// `a_find_of_an_earlier_batchs_query_seq_id_beside_outfmt_5_leaves_each_format_as_alone`).
#[test]
fn a_find_of_an_earlier_batchs_query_beside_outfmt_5_is_each_formats_alone_k8() {
    let mut unlike = Vec::new();
    for (program, fixture, letter, pad, rest) in [
        (
            "blastn",
            "tests/db_search/x72sq/dup_q2.fna",
            b'N',
            5_000,
            &["-db", "tests/db_search/x72sq/dupdb", "-parse_deflines"][..],
        ),
        (
            "blastp",
            "tests/db_search/x7r/two_rev.fa",
            b'X',
            10_000,
            &["-db", "tests/db_search/x7r/pb1", "-evalue", "0.1"][..],
        ),
        (
            "blastx",
            "tests/db_search/x76/qpn_batch_rev.fna",
            b'N',
            10_002,
            &[
                "-db",
                "tests/db_search/kb12c/kcp",
                "-parse_deflines",
                "-evalue",
                "1e-10",
            ][..],
        ),
        (
            "tblastn",
            "tests/db_search/x76/qnp_batch_rev.faa",
            b'X',
            20_000,
            &[
                "-db",
                "tests/db_search/kb12c/kcn",
                "-parse_deflines",
                "-evalue",
                "1e-10",
            ][..],
        ),
        (
            "tblastx",
            "tests/db_search/x76/qnn_batch_rev.fna",
            b'N',
            10_002,
            &[
                "-db",
                "tests/db_search/kb12c/kcn",
                "-parse_deflines",
                "-evalue",
                "1e-10",
            ][..],
        ),
    ] {
        let fasta = super::support::with_padded_first_record(fixture, letter, pad);
        let query = fasta.0.display().to_string();
        let mut argv = vec!["losat", program, "-query", query.as_str()];
        argv.extend_from_slice(rest);
        for outfmts in [["5", "6"], ["0", "5"]] {
            unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
        }
    }
    assert_alike(unlike);
}

/// The frozen output `file` of NCBI BLAST+ 2.17.0 (`tests/unit/helpers/ncbi_reference_data/`) in
/// LOSAT's words (`wording::losat_output_bytes`).
fn ncbi_reference(file: &str) -> Vec<u8> {
    let raw = std::fs::read(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/unit/helpers/ncbi_reference_data")
            .join(file),
    )
    .expect("NCBI reference output");
    crate::wording::losat_output_bytes(&raw).into_owned()
}

/// Fails, after `what`, where `alone` (a format's command line alone, [`alone`]) is not NCBI's
/// bytes `ncbi`, with where they differ.
fn assert_ncbis(alone: &Result<Vec<u8>, String>, ncbi: &[u8], what: &str) {
    match alone {
        Ok(bytes) => assert!(
            bytes == ncbi,
            "{what} alone is not NCBI's: {}",
            first_difference(bytes, ncbi)
        ),
        Err(error) => panic!("{what} alone fails: {error}"),
    }
}

/// The command line `tblastn -db tests/db_search/tchar/tc_pst_n -query <query> -num_threads 1`
/// (`query` under `tests/db_search/tchar/`).
fn pst_argv(query: &str) -> [String; 8] {
    [
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/tchar/tc_pst_n",
        "-query",
        &format!("tests/db_search/tchar/{query}"),
        "-num_threads",
        "1",
    ]
    .map(str::to_owned)
}

/// NCBI's post 803.7 of the 0xE9 of `tc_pst_n`'s second definition line of OID 0, which NCBI's
/// read of that definition line makes: where a batch's Seq-aligns name OID 0, and at each later
/// read (a load of the batch's prefetch, a row that reads the title).
const PST_POSTS: &[u8] = b"Error: (803.7) [tblastn] Blast-def-line-set.E.title\n\
    Bad char [0xE9] in string at byte 55\nfam\xe9one\n";

/// The checks of the TTW calls of `tc_pst_n` on `query` (`pst_argv`): each call of `lists` through
/// the owner is each format's command line alone ([`formats_unlike_alone`]), its archive (outfmt
/// 11, at its place in the list) NCBI's `archive`, and its posts its first format's alone posts
/// (the call's diagnostics are its first format's, `ReportOutputs::call_posts`), where its other
/// formats fail alone and where every format fails alone.
fn assert_pst_calls(query: &str, lists: &[&[(&str, bool)]], archive: &[u8]) -> Vec<String> {
    let argv = pst_argv(query);
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    let mut unlike = Vec::new();
    for &formats in lists {
        let outfmts: Vec<&str> = formats.iter().map(|&(outfmt, _)| outfmt).collect();
        let each = alone(&argv, &outfmts);
        let at = outfmts
            .iter()
            .position(|&outfmt| outfmt == "11")
            .expect("the archive");
        let all_alone: Vec<(&str, bool)> = outfmts.iter().map(|&outfmt| (outfmt, true)).collect();
        for formats in [formats, all_alone.as_slice()] {
            let label = format!("{query} {formats:?}");
            unlike.extend(formats_unlike_alone(&argv, formats, &each, &label));
            let called = search_owned(&argv, formats, false, None, None);
            if called.sinks[at] != archive {
                unlike.push(format!("{label}: outfmt 11 is not NCBI's"));
            }
            if called.posts != each[0].1 {
                unlike.push(format!(
                    "{label}: the call's posts {:?} where its first format alone posts {:?}",
                    String::from_utf8_lossy(&called.posts),
                    String::from_utf8_lossy(&each[0].1)
                ));
            }
        }
    }
    unlike
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1169
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K1 in TBLASTN with parsed Seq-ids and a taxid (the kept tests of 54887df681, branch -2ltw, TTW):
// `tc_pst_n` has OID 0 with an empty first definition line (`lcl|pst1`) and a second (`lcl|pst1b`)
// whose stored title holds 0xE9, and OID 2 (`lcl|pst3`) with a clean empty one. With an empty
// `taxdb.btd` (`btd_empty`) and `BATCH_SIZE=1`, NCBI BLAST+ 2.17.0 faults in `s_PreFetchSeqs` for
// outfmt 0, 6 and 7 (LOSAT's refusals), while outfmt 11 writes the archive (the frozen files) and
// posts 803.7: each of the lists [6, 7, 11, 0], [11, 6, 7, 0] and [0, 6, 7, 11] (LOSAT Web's
// formats, the archive the argv's own, which fails the call, the others failing alone; and every
// format failing alone) writes and refuses as each format's run alone and posts as its first format
// alone. With `tc_qpstn.faa` the second batch ends where outfmt 0 reads taxid 9606 of the empty
// `taxdb.btd` (LOSAT's refusal where NCBI crashes, after the report of the first batch): an error
// of the call's shared search, so every format is its run alone, and the archive's first batch,
// which the shared search wrote, is that of the archive alone (the post of the second batch's
// Seq-aligns is the failed batch's, `tblastn::database::CallReads::fail_titles`). In a child
// with the variables.
#[test]
fn tblastn_formats_of_a_replaced_parsed_title_are_each_formats_alone_k1() {
    let test = "tblastn_formats_of_a_replaced_parsed_title_are_each_formats_alone_k1";
    let taxdb =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/btd_empty");
    let taxdb = taxdb.display().to_string();
    let vars = [("BLASTDB", taxdb.as_str()), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let mut unlike = Vec::new();
    for (query, archive, zero) in [
        (
            "tc_q1.faa",
            "tblastn_tc_pst_q1_btd_empty_f11.out",
            "stored title with a byte outside",
        ),
        (
            "tc_qpst.faa",
            "tblastn_tc_pst_qpst_b1_btd_empty_f11.out",
            "stored title with a byte outside",
        ),
        (
            "tc_qpstn.faa",
            "tblastn_tc_pst_qpstn_b1_btd_empty_f11.out",
            "reaches past the mapped end of the file (0 bytes)",
        ),
    ] {
        let archive = ncbi_reference(archive);
        let argv = pst_argv(query);
        let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
        let each = alone(&argv, &["11", "6", "7", "0"]);
        assert_ncbis(&each[0].0, &archive, &format!("{query}: outfmt 11"));
        assert_eq!(each[0].1, PST_POSTS, "{query}: outfmt 11 alone posts");
        for ((result, _), (outfmt, needle)) in each[1..].iter().zip([
            ("6", "stored title with a byte outside"),
            ("7", "stored title with a byte outside"),
            ("0", zero),
        ]) {
            assert!(
                result.as_ref().is_err_and(|error| error.contains(needle)),
                "{query}: outfmt {outfmt} alone: {result:?}"
            );
        }
        unlike.extend(assert_pst_calls(
            query,
            &[
                &[("6", true), ("7", true), ("11", false), ("0", true)],
                &[("11", false), ("6", true), ("7", true), ("0", true)],
                &[("0", true), ("6", true), ("7", true), ("11", false)],
            ],
            &archive,
        ));
    }
    assert_alike(unlike);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// K1 beside an interim refusal in TBLASTN (the kept test of 54887df681, branch -2ltw, TTW
// `held_batch`): with `BATCH_SIZE=1` and a taxonomy database of a bad magic number, query 2 of
// `tc_qpsth.faa` reports OID 1 (`lcl|Query_2`, which the formats that read its Bioseq refuse as the
// generated id of an earlier batch's query) and OID 0 (`lcl|pst1`, its second definition line's
// title holding 0xE9). Outfmt 8 and 11 write NCBI BLAST+ 2.17.0's bytes and post 803.7 once (the
// batch's Seq-aligns), outfmt 6 refuses `lcl|Query_2` after NCBI's post at the Seq-aligns and at its
// prefetch's load of OID 0 (both before the batch's report, whose first row is `lcl|Query_2`'s);
// [8, 6], [6, 8] and LOSAT Web's lists write and refuse as each format's run alone and post as their
// first format alone. In a child with the variables.
#[test]
fn tblastn_formats_beside_an_interim_refusal_are_each_formats_alone_k1() {
    let test = "tblastn_formats_beside_an_interim_refusal_are_each_formats_alone_k1";
    let taxdb =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let taxdb = taxdb.display().to_string();
    let vars = [("BLASTDB", taxdb.as_str()), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let (eight, archive) = (
        ncbi_reference("tblastn_tc_pst_qpsth_b1_bad_magic_f8.out"),
        ncbi_reference("tblastn_tc_pst_qpsth_b1_bad_magic_f11.out"),
    );
    let argv = pst_argv("tc_qpsth.faa");
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    let each = alone(&argv, &["8", "11", "6"]);
    assert_ncbis(&each[0].0, &eight, "outfmt 8");
    assert_ncbis(&each[1].0, &archive, "outfmt 11");
    assert!(
        each[2]
            .0
            .as_ref()
            .is_err_and(|error| error.contains("has the Seq-id lcl|Query_2")),
        "outfmt 6 alone refuses lcl|Query_2: {:?}",
        each[2].0
    );
    let twice = [PST_POSTS, PST_POSTS].concat();
    for (outfmt, (_, posts), expected) in [
        ("8", &each[0], PST_POSTS),
        ("11", &each[1], PST_POSTS),
        ("6", &each[2], twice.as_slice()),
    ] {
        assert_eq!(
            String::from_utf8_lossy(posts),
            String::from_utf8_lossy(expected),
            "outfmt {outfmt} alone posts"
        );
    }
    let mut unlike = Vec::new();
    for (outfmts, first) in [(["8", "6"], PST_POSTS), (["6", "8"], twice.as_slice())] {
        unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
        for web in [true, false] {
            let formats: Vec<(&str, bool)> = outfmts
                .iter()
                .enumerate()
                .map(|(at, &outfmt)| (outfmt, web && at > 0))
                .collect();
            let called = search_owned(&argv, &formats, false, None, None);
            if called.posts != first {
                unlike.push(format!(
                    "{formats:?}: the call's posts {:?} where its first format alone posts {:?}",
                    String::from_utf8_lossy(&called.posts),
                    String::from_utf8_lossy(first)
                ));
            }
        }
    }
    unlike.extend(assert_pst_calls(
        "tc_qpsth.faa",
        &[
            &[("6", true), ("7", true), ("11", false), ("0", true)],
            &[("11", false), ("6", true), ("7", true), ("0", true)],
            &[("0", true), ("6", true), ("7", true), ("11", false)],
        ],
        &archive,
    ));
    assert_alike(unlike);
}

/// The `-db` value of `ldo_qc.faa`'s stop: `lda`, which has no accession table, before `ldp`.
const LD_STOP_DB: &str = "tests/db_search/multidb/lda tests/db_search/multidb/ldp";

/// LOSAT's text of NCBI's error of a prefetch that stops at a lookup in a list with a database that
/// has no accession table (`BLAST Database error: DB contains no accession info.`, exit status 2).
const NO_ACCESSIONS: &str = "LOSAT database error: DB contains no accession info.";

/// The calls of [`the_first_formats_stop_ends_the_shared_search_and_each_format_is_alone`] (blastp's
/// [6, 11], [6, 8] and [0, 6, 7, 11], psiblast's [6, 8] and [0, 6, 7, 8] of `ldo_qc.faa` on
/// `lda ldp`), each with its stopping formats failing alone and its later format failing the call,
/// in LOSAT Web's form and in the library's: what each does unlike its formats alone. In the
/// library's form the archive of the failed call holds its alone bytes: it takes its run alone
/// after the call's error (`ReportOutputs::end_rest_alone`).
fn first_stop_unlike() -> Vec<String> {
    let mut unlike = Vec::new();
    for program in ["blastp", "psiblast"] {
        let argv = [
            "losat",
            program,
            "-query",
            "tests/db_search/multidb/ldo_qc.faa",
            "-db",
            LD_STOP_DB,
        ];
        let six = alone(&argv, &["6"]).remove(0).0;
        assert_eq!(
            six.as_ref().err().map(|error| error.trim_end()),
            Some(NO_ACCESSIONS),
            "{program}: outfmt 6 alone stops at its prefetch"
        );
        let lists: &[&[&str]] = match program {
            "blastp" => &[&["6", "11"], &["6", "8"], &["0", "6", "7", "11"]],
            _ => &[&["6", "8"], &["0", "6", "7", "8"]],
        };
        for &outfmts in lists {
            let each = alone(&argv, outfmts);
            let last = outfmts.len() - 1;
            let stops_alone: Vec<(&str, bool)> = outfmts
                .iter()
                .enumerate()
                .map(|(at, &outfmt)| (outfmt, at < last))
                .collect();
            let label = format!("{program} {stops_alone:?}");
            unlike.extend(formats_unlike_alone(&argv, &stops_alone, &each, &label));
            unlike.extend(owned_unlike_alone(&argv, outfmts, &[true, false]));
            if let (Ok(archive), "11") = (&each[last].0, outfmts[last]) {
                let fails_call: Vec<(&str, bool)> =
                    outfmts.iter().map(|&outfmt| (outfmt, false)).collect();
                let called = search_owned(&argv, &fails_call, false, None, None);
                if called.sinks[last] != *archive {
                    unlike.push(format!(
                        "{program} {fails_call:?}: the archive of the failed call is not its alone \
                         bytes ({})",
                        first_difference(&called.sinks[last], archive)
                    ));
                }
            }
        }
    }
    unlike
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// The call's first format, whose batches' prefetch stops at the lookup of `ref|NP_000002.1|` in a
// list with a database that has no accession table (`ldo_qc.faa` on `lda ldp`; NCBI BLAST+ 2.17.0
// alone, blastp and psiblast: `BLAST Database error: DB contains no accession info.`, exit status
// 2), ends the call's shared search, an error of the run: each format is then its run alone, so the
// formats that never prefetch (outfmt 8, 11) write their alone bytes and the stopping formats fail
// with their alone errors (the kept test of 423ca96756, branch -2ll4: the first format's stop
// failed the call in every format, and LOSAT Web lost the archive that the command line writes,
// WUX W2b). Where every format fails the call (the library's form), the call fails with the first
// format's alone error, and the archive holds its alone bytes, of its run alone after the call's
// error (until unit U1b's U1BF a start of them, what the shared search wrote of it): no error
// archive of an error that is not its run's.
#[test]
fn the_first_formats_stop_ends_the_shared_search_and_each_format_is_alone() {
    assert_alike(first_stop_unlike());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// `the_first_formats_stop_ends_the_shared_search_and_each_format_is_alone` with `taxdb.bti` on the
// search path (`BLASTDB=tests/seqdb/taxdb/good`), whose run alone of the first format writes texts
// before its stop (NCBI BLAST+ 2.17.0 alone: the same error): the same (the kept test of
// 423ca96756). In a child with the variable.
#[test]
fn the_first_formats_stop_after_texts_ends_the_shared_search_and_each_format_is_alone() {
    let test = "the_first_formats_stop_after_texts_ends_the_shared_search_and_each_format_is_alone";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let taxdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    assert_alike(first_stop_unlike());
}

/// The checks of the reads after the first format's stop
/// ([`the_reads_after_the_first_formats_stop_are_the_later_formats_alone_blastp`]) for `program`
/// with the words `more`: `BATCH_SIZE=1` (the caller's child), the queries ldo_c (of `ldo_qc.faa`)
/// and a second query (blastp: `tchar/tc_qv5.faa`'s letters on `lda ldp tchar/tc_v5_p`; psiblast:
/// `lda`'s own letters, its unparsed record at OID 0, on `lda ldp`, as LOSAT's PSIBLAST refuses
/// `tc_v5_p`'s stored title). Outfmt 0, 6 and 7 alone stop at the first batch's prefetch and post
/// nothing; the later formats (8, and blastp's 11) alone write, reading the second batch's
/// subjects (blastp: the title with 0xE9, NCBI's post 803.7). Each call of the stopping formats
/// before a later one, in the form where they fail alone and the later fails the call, writes and
/// refuses as each format alone, posts as its first format alone (nothing), and gives each later
/// format's receiver (`ReportOutputs::later_warnings`, as LOSAT Web's calls do) its alone posts:
/// none of the stopped formats' reads of the later batch shows. In LOSAT Web's form and the
/// library's the call fails with the first format's alone error, and in the library's it posts
/// what that run alone posts.
fn reads_after_first_stop_unlike(program: &str, more: &[&str]) -> Vec<String> {
    use super::blastp::db_search_letters;
    let (second, database) = match program {
        "blastp" => (
            db_search_letters("tchar/tc_qv5.faa", "qv5 "),
            format!("{LD_STOP_DB} tests/db_search/tchar/tc_v5_p"),
        ),
        _ => (
            db_search_letters("multidb/lda.fa", "loadord "),
            LD_STOP_DB.to_owned(),
        ),
    };
    let query = super::support::TempFasta::new(
        "reads_after_first_stop.faa",
        &[
            ("ldo_c", &db_search_letters("multidb/ldo_qc.faa", "ldo_c ")),
            ("second", &second),
        ],
    );
    let query = query.0.display().to_string();
    let mut argv = vec![
        "losat",
        program,
        "-query",
        query.as_str(),
        "-db",
        database.as_str(),
    ];
    argv.extend_from_slice(more);
    let lossy = |posts: &[u8]| String::from_utf8_lossy(posts).into_owned();
    for (stops, (result, posts)) in ["0", "6", "7"].iter().zip(alone(&argv, &["0", "6", "7"])) {
        assert!(
            result
                .as_ref()
                .is_err_and(|error| error.contains(NO_ACCESSIONS)),
            "{program} {more:?}: outfmt {stops} alone stops at its prefetch: {result:?}"
        );
        assert!(
            posts.is_empty(),
            "{program} {more:?}: outfmt {stops} alone posts {}",
            lossy(&posts)
        );
    }
    let laters: &[&str] = match program {
        "blastp" => &["8", "11"],
        _ => &["8"],
    };
    let mut unlike = Vec::new();
    for &later in laters {
        for stopping in [&["0"][..], &["6"], &["0", "6", "7"]] {
            let outfmts: Vec<&str> = stopping.iter().copied().chain([later]).collect();
            let each = alone(&argv, &outfmts);
            assert!(
                each[outfmts.len() - 1].0.is_ok(),
                "{program} {more:?}: outfmt {later} alone writes"
            );
            let formats: Vec<(&str, bool)> = outfmts
                .iter()
                .enumerate()
                .map(|(at, &outfmt)| (outfmt, at < stopping.len()))
                .collect();
            let label = format!("{program} {more:?} {formats:?}");
            unlike.extend(formats_unlike_alone(&argv, &formats, &each, &label));
            let mut receivers: Vec<Vec<u8>> = vec![Vec::new(); outfmts.len()];
            let called = search_owned(&argv, &formats, false, Some(receivers.as_mut_slice()), None);
            if !called.posts.is_empty() {
                unlike.push(format!(
                    "{label}: the call posts {} where its first format alone posts nothing",
                    lossy(&called.posts)
                ));
            }
            for (at, (receiver, (_, posts))) in receivers.iter().zip(&each).enumerate().skip(1) {
                if receiver != posts {
                    unlike.push(format!(
                        "{label}: outfmt {}'s receiver holds {} where it posts {} alone",
                        outfmts[at],
                        lossy(receiver),
                        lossy(posts)
                    ));
                }
            }
            unlike.extend(owned_unlike_alone(&argv, &outfmts, &[true, false]));
            let fails_call: Vec<(&str, bool)> =
                outfmts.iter().map(|&outfmt| (outfmt, false)).collect();
            let called = search_owned(&argv, &fails_call, false, None, None);
            if called.posts != each[0].1 {
                unlike.push(format!(
                    "{program} {more:?} {fails_call:?}: the failed call posts {} where its first \
                     format alone posts {}",
                    lossy(&called.posts),
                    lossy(&each[0].1)
                ));
            }
        }
    }
    unlike
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// The reads of the batches after the stop of the call's first format's batches are those of the
// later formats' runs alone, which go on (the kept tests of c071ad2937, 0b01e8dfc9 and 1eac1fa5ab,
// branch -2ll4, lead item L2L4): `BATCH_SIZE=1`, blastp ([`reads_after_first_stop_unlike`]). In a
// child with the variable.
#[test]
fn the_reads_after_the_first_formats_stop_are_the_later_formats_alone_blastp() {
    let test = "the_reads_after_the_first_formats_stop_are_the_later_formats_alone_blastp";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_alike(reads_after_first_stop_unlike("blastp", &[]));
    }
}

// `the_reads_after_the_first_formats_stop_are_the_later_formats_alone_blastp` with psiblast: one
// round, three rounds (the later format's PSSM reads and run records of the rounds after the
// stop), and two rounds with a PSSM file (the posts of the PSSM's reads after the call's last
// query are the later format's alone, not the stopped first format's epilog's; the run alone that
// writes the call's PSSM file is the first format's, `alone::alone_command`). In a child with
// `BATCH_SIZE=1`.
#[test]
fn the_reads_after_the_first_formats_stop_are_the_later_formats_alone_psiblast() {
    let test = "the_reads_after_the_first_formats_stop_are_the_later_formats_alone_psiblast";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let pssm = super::support::temp_path("reads_after_first_stop.pssm");
    let pssm = pssm.display().to_string();
    let mut unlike = Vec::new();
    let rounds: [&[&str]; 3] = [
        &[],
        &["-num_iterations", "3"],
        &["-num_iterations", "2", "-out_pssm", pssm.as_str()],
    ];
    for more in rounds {
        unlike.extend(reads_after_first_stop_unlike("psiblast", more));
    }
    let _ = std::fs::remove_file(&pssm);
    assert_alike(unlike);
}

/// The call of `outfmts` of `argv` in LOSAT Web's form (`web`: the first format fails the call; else
/// each format fails alone, as in LOSAT Web's other search) with receivers, each format's text of it
/// that of its run alone (`support::call_with_receivers_as_alone`): by format, whether that text is
/// a run's of its own (`LaterPosts::alone`).
fn ended_alone(argv: &[&str], outfmts: &[&str], web: bool) -> Vec<bool> {
    let marked: Vec<(&str, bool)> = (outfmts.iter().enumerate())
        .map(|(at, &outfmt)| (outfmt, !web || at > 0))
        .collect();
    let (called, _) = call_with_receivers_as_alone(argv, &marked);
    (called.received.iter())
        .map(|posts| posts.alone.is_some())
        .collect()
}

/// The FASTA query `text` with a hyphen after the fourth letter of each record, which NCBI BLAST+'s
/// reader and LOSAT's leave out with a warning at the record's batch (`CFastaReader: Hyphens are
/// invalid`), whatever the format: a line that every format's run alone writes, up to the batch at
/// which it ends.
fn hyphened_query(name: &str, text: &[u8]) -> super::support::TempFasta {
    let mut hyphened = Vec::new();
    let mut first_line = false;
    for line in text.split_inclusive(|&byte| byte == b'\n') {
        match first_line {
            true => hyphened.extend_from_slice(&[&line[..4], b"-", &line[4..]].concat()),
            false => hyphened.extend_from_slice(line),
        }
        first_line = line.starts_with(b">");
    }
    let path = super::support::temp_path(name);
    std::fs::write(&path, hyphened).expect("write the FASTA with hyphens");
    super::support::TempFasta(path)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The query of the receivers' tests on [`LD_STOP_DB`]: outfmt 6 alone stops at the prefetch of
/// the first batch, which the record `first` fills (10000 letters), before the second is read; outfmt 8
/// and 11 prefetch nothing and read both. The lines of outfmt 6's run alone are the first batch's
/// warning, those of the others both batches'.
fn assert_two_batches_of_a_stopping_format(
    outfmts: &[&str],
    web: bool,
    hyphens: &[usize],
    with_alone: &[bool],
) {
    let letters = super::blastp::db_search_letters("multidb/ldo_qc.faa", "ldo_c ");
    let letters = String::from_utf8_lossy(&letters);
    let padding = "X".repeat(10_000);
    let text = format!(">first\n{letters}{padding}\n>second\n{letters}\n");
    let query = hyphened_query("receivers_two_batches.faa", text.as_bytes());
    let query = query.0.display().to_string();
    let argv = ["losat", "blastp", "-query", &query, "-db", LD_STOP_DB];
    let written: Vec<usize> = (alone(&argv, outfmts).iter())
        .map(|(_, posts)| {
            String::from_utf8_lossy(posts)
                .matches("Hyphens are invalid")
                .count()
        })
        .collect();
    assert_eq!(
        written, hyphens,
        "{outfmts:?}: the warnings of each run alone"
    );
    assert_eq!(
        ended_alone(&argv, outfmts, web),
        with_alone,
        "{outfmts:?}: texts of a run alone"
    );
}

/// A later format that the call's shared search cannot serve beside a first format that it does
/// (outfmt 8 beside 6): the later one's text is its run alone's standard error, whole
/// (`LaterPosts::alone`), so that a caller does not count the shared search's lines, which that
/// text holds too, on top of it, nor the later batch's, which that run never reads.
#[test]
fn a_later_format_that_ends_in_its_run_alone_has_that_runs_whole_text() {
    assert_two_batches_of_a_stopping_format(&["8", "6"], true, &[2, 1], &[false, true]);
}

/// Formats after a first one whose stop ends the call's shared search (outfmt 8 and 11 after 6): each
/// ends in its run alone, so its text is that run's, with the lines of both batches, where the call's
/// diagnostics are outfmt 6's run alone's, which ends in the first batch. Formats that the shared
/// search goes on to serve after the first one's stop are in `later_warnings.rs`
/// (`a_served_format_has_the_common_lines_after_the_first_formats_stop`).
#[test]
fn the_formats_after_a_first_that_ends_the_search_have_their_runs_whole_texts() {
    assert_two_batches_of_a_stopping_format(&["6", "8"], false, &[1, 2], &[true, true]);
    assert_two_batches_of_a_stopping_format(&["6", "8", "11"], false, &[1, 2, 2], &[true; 3]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp (cited at
// `common::database::check_shown_parsed_subject`)
/// As [`the_formats_after_a_first_that_ends_the_search_have_their_runs_whole_texts`], with a format
/// whose reports write lines of their own (outfmt 8's Seq-annot over `tdel`): its text holds them
/// once.
#[test]
fn a_format_after_a_first_that_ends_the_search_has_its_own_lines_once() {
    let text = std::fs::read("tests/db_search/seqannot/q2n_del.fa").unwrap();
    let query = hyphened_query("receivers_own_lines.fna", &text);
    let query = query.0.display().to_string();
    let argv = [
        "losat",
        "blastn",
        "-query",
        &query,
        "-db",
        "tests/db_search/seqannot/tdel",
        "-parse_deflines",
    ];
    let eight = alone(&argv, &["8"]).remove(0).1;
    let eight = String::from_utf8_lossy(&eight);
    assert!(
        eight.contains("Hyphens are invalid") && eight.contains("Seq-annot"),
        "outfmt 8 alone writes the reader's warning and lines of its own: {eight:?}"
    );
    assert_eq!(ended_alone(&argv, &["6", "8", "0"], false), [true; 3]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// BLASTP's formats of both answers of NCBI's `s_PreFetchSeqs` in one call (outfmt 0, 5 and 6
/// prefetch; 8 and 11 do not) over a database whose stored titles hold a byte outside ' '..'~': each
/// format's text has the (803.7) posts of its own run's reads of the titles, those of the
/// prefetch's loads too. Each answer's formats alone read them as LOSAT writes, so each answer's
/// check passed, and the call, which reads the titles once for all its formats, wrote the posts of
/// the Seq-aligns' reads only (review of PR #2426, M1: 49 for outfmt 0, 7 for outfmt 6). The counts
/// are NCBI BLAST+ 2.17.0's for each format alone.
#[test]
fn formats_of_both_prefetch_answers_have_their_own_title_posts() {
    let argv = [
        "losat",
        "blastp",
        "-db",
        "tests/db_search/tchar/tc_p",
        "-query",
        "tests/db_search/tchar/tc_q2.faa",
    ];
    let count = |posts: &[u8]| String::from_utf8_lossy(posts).matches("(803.7)").count();
    let ncbi = [("0", 56), ("5", 28), ("6", 14), ("8", 7), ("11", 7)];
    let runs = alone(&argv, &ncbi.map(|(outfmt, _)| outfmt));
    for ((outfmt, posts), (_, run)) in ncbi.into_iter().zip(&runs) {
        assert_eq!(count(run), posts, "outfmt {outfmt} alone");
    }
    let calls: [&[&str]; 10] = [
        &["0", "8"],
        &["6", "8"],
        &["5", "11"],
        &["8", "6"],
        &["8", "0"],
        &["11", "0"],
        &["0", "6", "8"],
        &["8", "11", "0"],
        &["6", "8", "11", "0"],
        // One prefetch answer: one check of the call's titles, as before.
        &["8", "11"],
    ];
    let mut unlike = Vec::new();
    for outfmts in calls {
        // The library's form: the call's diagnostics are its first format's run's.
        let formats: Vec<(&str, bool)> = outfmts.iter().map(|&outfmt| (outfmt, false)).collect();
        let called = search_owned(&argv, &formats, false, None, None);
        let first = ncbi.iter().find(|(outfmt, _)| *outfmt == outfmts[0]);
        let expected = first.expect("a counted format").1;
        if called.result.is_err() || count(&called.posts) != expected {
            unlike.push(format!(
                "{outfmts:?}: {:?}, {} posts, NCBI {expected}",
                called.result,
                count(&called.posts)
            ));
        }
        unlike.extend(owned_unlike_alone(&argv, outfmts, &[true, false]));
    }
    assert_alike(unlike);
    // With receivers: each format's text is its run alone's, in both forms of LOSAT Web's searches.
    for outfmts in calls {
        for web in [true, false] {
            let served = outfmts == ["8", "11"];
            assert_eq!(
                ended_alone(&argv, outfmts, web),
                vec![!served; outfmts.len()],
                "{outfmts:?}: texts of a run alone"
            );
        }
    }
}

/// As [`formats_of_both_prefetch_answers_have_their_own_title_posts`] where one answer's formats
/// refuse the title alone (a database of parsed Seq-ids, `tc_ps_p`): outfmt 6 fails as alone, and
/// outfmt 8 and 11 have the posts of their own runs.
#[test]
fn formats_beside_one_that_refuses_a_title_alone_have_their_own_title_posts() {
    for query in ["tc_q1.faa", "tc_q2.faa"] {
        let query = format!("tests/db_search/tchar/{query}");
        let db = "tests/db_search/tchar/tc_ps_p";
        let argv = ["losat", "blastp", "-db", db, "-query", query.as_str()];
        for outfmts in [&["8", "6"][..], &["8", "6", "11"], &["11", "0", "8"]] {
            ended_alone(&argv, outfmts, true);
            ended_alone(&argv, outfmts, false);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The BLAST archive and the Seq-align text (outfmt 11 and 8) after formats whose batches
/// prefetch their subjects: no run of theirs prefetches, so their text holds none of the prefetch's
/// lines (`FormatBatches::answers_by_other`), also as the first written format after outfmt 6 and 7,
/// which are refused alone (finding L5 of round 5 of PR #2426's review). NCBI BLAST+ 2.17.0, on the
/// inputs of the tests below: outfmt 6 with `qseqid evalue bitscore` writes "Error pre-fetching
/// sequence data" and its rows; 6 and 7 write that line and stop with a null pointer (exit status
/// 255; LOSAT refuses them); 8 and 11 write no such line.
fn assert_archive_without_prefetch_lines(argv: &[&str]) {
    let served = "6 qseqid evalue bitscore";
    let outfmts = [served, "8", "11"];
    for (outfmt, (result, posts)) in outfmts.iter().zip(alone(argv, &outfmts)) {
        assert!(result.is_ok(), "{argv:?}: outfmt {outfmt} alone");
        assert_eq!(
            String::from_utf8_lossy(&posts).contains("Error pre-fetching sequence data"),
            *outfmt == served,
            "{argv:?}: the prefetch's line in the run of outfmt {outfmt} alone"
        );
    }
    // Every format fails alone: the first ones are refused, and the last is written.
    for outfmts in [&["6", "7", "11"][..], &["6", "11"], &["6", "8"]] {
        let marked: Vec<(&str, bool)> = outfmts.iter().map(|&outfmt| (outfmt, true)).collect();
        let (called, _) = call_with_receivers_as_alone(argv, &marked);
        let refused: Vec<bool> = called.refused.iter().map(Option::is_some).collect();
        let last = outfmts.len() - 1;
        let expected: Vec<bool> = (0..=last).map(|at| at < last).collect();
        assert_eq!(refused, expected, "{argv:?}, outfmt {outfmts:?}: refused");
    }
    // After a written format that prefetches.
    for outfmt in ["11", "8"] {
        for web in [true, false] {
            ended_alone(argv, &[served, outfmt], web);
        }
    }
}

/// [`assert_archive_without_prefetch_lines`] of TBLASTN (the query and database of row
/// `db.x73.tbn.thr.b1.f0.reject`: the prefetch throws at a subject's id).
#[test]
fn an_archive_after_refused_formats_has_no_line_of_their_prefetch_tblastn() {
    let test = "an_archive_after_refused_formats_has_no_line_of_their_prefetch_tblastn";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    assert_archive_without_prefetch_lines(&[
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/t5/npig1",
        "-query",
        "tests/db_search/kbx73/thr_qy.faa",
        "-evalue",
        "1e-5",
        "-parse_deflines",
    ]);
}

/// [`assert_archive_without_prefetch_lines`] of `program`, whose queries are translated, against
/// `db`.
fn assert_translated_archive_without_prefetch_lines(program: &str, db: &str) {
    assert_archive_without_prefetch_lines(&[
        "losat",
        program,
        "-db",
        db,
        "-query",
        "tests/db_search/t5/hd_q10.fna",
        "-evalue",
        "1e-5",
        "-max_target_seqs",
        "1",
    ]);
}

/// [`assert_archive_without_prefetch_lines`] of BLASTX (row `db.t5d.blastx.dup5.pig.b2.6e`).
#[test]
fn an_archive_after_refused_formats_has_no_line_of_their_prefetch_blastx() {
    let test = "an_archive_after_refused_formats_has_no_line_of_their_prefetch_blastx";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "720")]) {
        return;
    }
    assert_translated_archive_without_prefetch_lines(
        "blastx",
        "tests/db_search/t5/pdo5_same tests/db_search/t5/pds5 tests/db_search/t5/ppig1",
    );
}

/// [`assert_archive_without_prefetch_lines`] of TBLASTX (row `db.t5d.tblastx.dup5.pig.b2.6e`).
#[test]
fn an_archive_after_refused_formats_has_no_line_of_their_prefetch_tblastx() {
    let test = "an_archive_after_refused_formats_has_no_line_of_their_prefetch_tblastx";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "720")]) {
        return;
    }
    assert_translated_archive_without_prefetch_lines(
        "tblastx",
        "tests/db_search/t5/ndo5_same tests/db_search/t5/nds5 tests/db_search/t5/npig1",
    );
}

/// The databases of the tests below, whose titles hold a UTF8String. The first batch's query hits
/// `DUP00005`, of two copies of which the other one's title is the UTF8String: only a load (a
/// prefetch, or a report's own read) reads that copy there. The second batch's hits `DUP00001`,
/// whose own title is one, which the read of that batch's Seq-aligns meets.
const DUP5: [(&str, &str, &str); 3] = [
    (
        "blastx",
        "tests/db_search/t5/pdo5_same tests/db_search/t5/pds5 tests/db_search/t5/pdo_none",
        "tests/db_search/t5/hd_q.fna",
    ),
    (
        "tblastn",
        "tests/db_search/t5/ndo5_same tests/db_search/t5/nds5 tests/db_search/t5/ndo_none",
        "tests/db_search/t5/hd_q.faa",
    ),
    (
        "tblastx",
        "tests/db_search/t5/ndo5_same tests/db_search/t5/nds5 tests/db_search/t5/ndo_none",
        "tests/db_search/t5/hd_q.fna",
    ),
];

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
/// NCBI's warning (803.10), which comes once per process, in the text of a Seq-align format or the
/// archive (outfmt 8, 11) after a format that prefetches or reads its subjects one by one, whose
/// run posts it at such a load in the first batch: the run alone of outfmt 8 and 11 posts it at
/// the read of the second batch's titles (`Posts::archive_alone`), once in each, as in NCBI BLAST+
/// 2.17.0 (findings M1 and L1 of round 6 of PR #2426's review: BLASTX lost it there, and TBLASTN
/// and TBLASTX wrote it twice without a prefetch).
fn assert_title_warning_once_beside_other_answer() {
    for (program, db, query) in DUP5 {
        let mut argv = vec!["losat", program, "-db", db, "-query", query];
        argv.extend(["-evalue", "1e-5", "-max_target_seqs", "1"]);
        let outfmts = ["0", "5", "6", "7", "8", "11"];
        for (outfmt, (_, posts)) in outfmts.iter().zip(alone(&argv, &outfmts)) {
            let warnings = String::from_utf8_lossy(&posts).matches("(803.10)").count();
            assert_eq!(warnings, 1, "{program}: outfmt {outfmt} alone");
        }
        for formats in [
            &["6", "8"][..],
            &["6", "11"],
            &["6", "7", "11"],
            &["0", "8"],
            &["5", "8"],
        ] {
            for web in [true, false] {
                ended_alone(&argv, formats, web);
            }
        }
    }
}

/// [`assert_title_warning_once_beside_other_answer`] where outfmt 0, 5, 6 and 7 prefetch.
#[test]
fn a_seq_align_format_has_its_own_title_warning_after_a_prefetch() {
    let test = "a_seq_align_format_has_its_own_title_warning_after_a_prefetch";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_title_warning_once_beside_other_answer();
    }
}

/// [`assert_title_warning_once_beside_other_answer`] where they read their subjects one by one.
#[test]
fn a_seq_align_format_has_its_own_title_warning_after_reads_one_by_one() {
    let test = "a_seq_align_format_has_its_own_title_warning_after_reads_one_by_one";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if lib_child_support::in_child(module_path!(), test, &vars) {
        assert_title_warning_once_beside_other_answer();
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The texts of the reads that outfmt 6 and 5 make one by one (without a prefetch) are none of
/// outfmt 8's, whose run reads no subject: the taxonomy database's message, as in NCBI BLAST+
/// 2.17.0 (finding L1 (b) of round 6 of PR #2426's review).
#[test]
fn a_seq_align_format_has_no_text_of_another_format_s_reads_one_by_one() {
    let test = "a_seq_align_format_has_no_text_of_another_format_s_reads_one_by_one";
    let vars = [
        ("BATCH_SIZE", "1"),
        ("PRE_FETCH_SEQS_LIMIT", "0"),
        ("BLASTDB", "tests/seqdb/taxdb/bad_magic"),
    ];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let db = "tests/db_search/multidb/na tests/db_search/multidb/nut";
    let programs = [
        ("tblastn", "tests/db_search/multidb/mix2_qt.faa"),
        ("tblastx", "tests/db_search/multidb/mix2_q.fna"),
    ];
    for (program, query) in programs {
        let mut argv = vec!["losat", program, "-db", db, "-query", query];
        argv.extend(["-evalue", "1e-10"]);
        if program == "tblastx" {
            argv.extend(["-max_hsps", "1"]);
        }
        let outfmts = ["6", "8"];
        for (outfmt, (_, posts)) in outfmts.iter().zip(alone(&argv, &outfmts)) {
            let message = "Tax database file has wrong magic number.";
            assert_eq!(
                String::from_utf8_lossy(&posts).contains(message),
                *outfmt == "6",
                "{program}: outfmt {outfmt} alone"
            );
        }
        for formats in [["6", "8"], ["5", "8"]] {
            for web in [true, false] {
                ended_alone(&argv, &formats, web);
            }
        }
    }
}

/// The query of the tests below: the records of `file` with the definition lines `titles`, the
/// first of which comes again at the end: its id under `-parse_deflines` makes a call of outfmt 5
/// and formats of one batch's scope two searches (`ReportOutputs::search_spans_apart`).
fn repeated_query(name: &str, file: &str, titles: &[&str]) -> super::support::TempFasta {
    let text = std::fs::read_to_string(file).expect("the queries");
    let record = |title: &&str| {
        let mut records = text.split_inclusive('\n').collect::<Vec<_>>();
        let start = (records.iter())
            .position(|line| line.strip_prefix('>').map(str::trim_end) == Some(*title))
            .expect("the record");
        records.drain(..start);
        let end = (records.iter().skip(1)).position(|line| line.starts_with('>'));
        records.truncate(end.map_or(records.len(), |end| end + 1));
        records.concat()
    };
    let path = super::support::temp_path(name);
    let repeated: String = titles.iter().chain(&titles[..1]).map(record).collect();
    std::fs::write(&path, repeated).expect("write the repeated query");
    super::support::TempFasta(path)
}

/// Each of `lists`, of `program` against `db` with [`repeated_query`] of `query`, one query a batch
/// (`BATCH_SIZE=1`): each format has its run alone's bytes and text, which for outfmt 5, 8 and 11
/// hold NCBI's warning (803.10) once, as NCBI BLAST+ 2.17.0's runs of these formats write it.
fn assert_title_warning_once_searched_apart(
    (program, db, query): (&str, &str, &str),
    lists: &[&[&str]],
) {
    let titles = ["q0", "q1", "q2"];
    let query = repeated_query(&format!("repeated_{program}.fa"), query, &titles);
    let query = query.0.display().to_string();
    let mut argv = vec!["losat", program, "-db", db, "-query", query.as_str()];
    argv.extend(["-evalue", "1e-5", "-max_target_seqs", "1"]);
    argv.push("-parse_deflines");
    let outfmts = ["5", "8", "11"];
    for (outfmt, (bytes, posts)) in outfmts.iter().zip(alone(&argv, &outfmts)) {
        let warnings = String::from_utf8_lossy(&posts).matches("(803.10)").count();
        assert_eq!(warnings, 1, "{program}: outfmt {outfmt} alone");
        // The archive wraps its strings.
        let bytes: Vec<u8> = (bytes.expect("the run alone").into_iter())
            .filter(|&byte| byte != b'\n')
            .collect();
        assert_eq!(
            String::from_utf8_lossy(&bytes).matches("(803.10)").count(),
            usize::from(*outfmt == "11"),
            "{program}: the bytes of outfmt {outfmt} alone"
        );
    }
    for formats in lists {
        for web in [true, false] {
            ended_alone(&argv, formats, web);
        }
    }
}

/// The archive of BLASTX's later search saves the warning where a format before it that prefetches
/// has it from its own prefetch, or is refused there (finding M1 of round 7 of PR #2426's review: it
/// was lost).
fn assert_archive_searched_apart_holds_the_title_warning() {
    let db = "tests/db_search/t5/pdo5_same tests/db_search/t5/pds5 \
              tests/db_search/t5/ppig1 tests/db_search/t5/pdo5b_same";
    assert_title_warning_once_searched_apart(
        ("blastx", db, "tests/db_search/t5/hd_q.fna"),
        &[&["5", "6", "11"], &["5", "6", "7", "11"]],
    );
}

/// [`assert_archive_searched_apart_holds_the_title_warning`] where outfmt 5, 6 and 7 prefetch.
#[test]
fn an_archive_searched_apart_holds_its_title_warning_after_a_prefetch() {
    let test = "an_archive_searched_apart_holds_its_title_warning_after_a_prefetch";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_archive_searched_apart_holds_the_title_warning();
    }
}

/// [`assert_archive_searched_apart_holds_the_title_warning`] where they read their subjects one by
/// one.
#[test]
fn an_archive_searched_apart_holds_its_title_warning_after_reads_one_by_one() {
    let test = "an_archive_searched_apart_holds_its_title_warning_after_reads_one_by_one";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if lib_child_support::in_child(module_path!(), test, &vars) {
        assert_archive_searched_apart_holds_the_title_warning();
    }
}

/// The formats of a later search have the warning that outfmt 5's run posts at a load in the first
/// search, and that theirs post at the read of the search, also where none of them loads a subject
/// (`Posted::leave_out`; finding L1 of round 7 of PR #2426's review: outfmt 8 and 11 lost it).
fn assert_later_search_has_the_title_warning() {
    let (blastn, blastp) = (
        ("blastn", DUP5[2].1, DUP5[2].2),
        ("blastp", DUP5[0].1, DUP5[1].2),
    );
    for program in DUP5.into_iter().chain([blastn, blastp]) {
        assert_title_warning_once_searched_apart(
            program,
            &[
                &["5", "8"],
                &["5", "11"],
                &["5", "6", "11"],
                &["6", "5", "8"],
            ],
        );
    }
}

/// [`assert_later_search_has_the_title_warning`] where outfmt 5 and 6 prefetch.
#[test]
fn a_later_search_has_its_title_warning_after_a_prefetch() {
    let test = "a_later_search_has_its_title_warning_after_a_prefetch";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_later_search_has_the_title_warning();
    }
}

/// [`assert_later_search_has_the_title_warning`] where they read their subjects one by one.
#[test]
fn a_later_search_has_its_title_warning_after_reads_one_by_one() {
    let test = "a_later_search_has_its_title_warning_after_reads_one_by_one";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if lib_child_support::in_child(module_path!(), test, &vars) {
        assert_later_search_has_the_title_warning();
    }
}

/// The formats of a first search have the title warning that all their runs alone post, and that
/// outfmt 5, of the later search, does not have twice: its own run posts it at a load, a line of
/// that format's own (finding L2 of round 8 of PR #2426's review: outfmt 5 had it twice).
fn assert_later_format_has_the_title_warning_once() {
    let (blastn, blastp) = (
        ("blastn", DUP5[2].1, DUP5[2].2),
        ("blastp", DUP5[0].1, DUP5[1].2),
    );
    let lists: [&[&str]; 4] = [
        &["8", "5"],
        &["11", "5"],
        &["8", "5", "11"],
        &["8", "5", "6"],
    ];
    for program in DUP5 {
        assert_title_warning_once_searched_apart(program, &lists);
    }
    for program in [blastn, blastp] {
        assert_title_warning_once_searched_apart(program, &lists[..3]);
    }
}

/// [`assert_later_format_has_the_title_warning_once`] where outfmt 5 prefetches.
#[test]
fn a_later_format_has_the_title_warning_of_the_first_search_once_after_a_prefetch() {
    let test = "a_later_format_has_the_title_warning_of_the_first_search_once_after_a_prefetch";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        assert_later_format_has_the_title_warning_once();
    }
}

/// [`assert_later_format_has_the_title_warning_once`] where it reads its subjects one by one.
#[test]
fn a_later_format_has_the_title_warning_of_the_first_search_once_after_reads_one_by_one() {
    let test =
        "a_later_format_has_the_title_warning_of_the_first_search_once_after_reads_one_by_one";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if lib_child_support::in_child(module_path!(), test, &vars) {
        assert_later_format_has_the_title_warning_once();
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// Where outfmt 6, the first written format of its search, stops at the second query's batch, the
/// formats served after it have the reader's warnings of the later queries, which the other search
/// holds: in the later search, and in the first one (finding L1 of round 9 of PR #2426's review:
/// outfmt 8 had none).
#[test]
fn a_search_apart_has_the_reader_s_warnings_after_its_first_format_s_stop() {
    let test = "a_search_apart_has_the_reader_s_warnings_after_its_first_format_s_stop";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let protein = "tests/db_search/t5/pdo5_same tests/db_search/t5/pds5 \
                   tests/db_search/t5/ppig1 tests/db_search/t5/pdo5b_same";
    let nucleotide = "tests/db_search/t5/ndo5_same tests/db_search/t5/nds5 \
                      tests/db_search/t5/npig1";
    let (amino, bases) = ("tests/db_search/t5/hd_q.faa", "tests/db_search/t5/hd_q.fna");
    for (program, db, file) in [
        ("blastp", protein, amino),
        ("blastn", nucleotide, bases),
        ("tblastn", nucleotide, amino),
        ("tblastx", nucleotide, bases),
    ] {
        let repeated = repeated_query("stopped_repeated.fa", file, &["q0", "q1", "q2"]);
        let text = std::fs::read(&repeated.0).expect("the repeated query");
        let query = hyphened_query("stopped_hyphened.fa", &text);
        let query = query.0.display().to_string();
        let mut argv = vec!["losat", program, "-db", db, "-query", query.as_str()];
        argv.extend(["-evalue", "1e-5", "-max_target_seqs", "1"]);
        argv.push("-parse_deflines");
        // The counts of NCBI BLAST+ 2.17.0: its outfmt 6 ends in the second query's batch, the
        // others read the four queries.
        for (outfmt, count) in [("5", 4), ("6", 2), ("8", 4)] {
            let posts = alone(&argv, &[outfmt]).remove(0).1;
            assert_eq!(
                String::from_utf8_lossy(&posts)
                    .matches("Hyphens are invalid")
                    .count(),
                count,
                "{program}: outfmt {outfmt} alone"
            );
        }
        for (formats, web) in [
            (["5", "6", "8"], true),
            (["5", "6", "8"], false),
            (["6", "5", "8"], false),
        ] {
            ended_alone(&argv, &formats, web);
        }
    }
}

/// Each of `lists`, of `argv` with the repeated query `query` ([`repeated_query`]), which searches
/// outfmt 5 apart: each format has its run alone's bytes and text, which hold `message` as often as
/// `counts` says, as NCBI BLAST+ 2.17.0's run of that format does.
fn assert_message_counts_searched_apart(
    argv: &[&str],
    query: &super::support::TempFasta,
    (message, counts): (&str, &[(&str, usize)]),
    lists: &[&[&str]],
) {
    let query = query.0.display().to_string();
    let argv = [argv, &["-query", &query, "-parse_deflines"]].concat();
    for &(outfmt, count) in counts {
        let posts = alone(&argv, &[outfmt]).remove(0).1;
        assert_eq!(
            String::from_utf8_lossy(&posts).matches(message).count(),
            count,
            "{argv:?}: outfmt {outfmt} alone"
        );
    }
    for formats in lists {
        for web in [true, false] {
            ended_alone(&argv, formats, web);
        }
    }
}

/// Outfmt 8's warnings of the replaced bytes of the database's titles are not outfmt 5's, whose run
/// posts more of them, where the later search is outfmt 8's (`db.tchar.blastp.14`'s database and
/// queries; finding L2 of round 8 of PR #2426's review: outfmt 8 had 14).
#[test]
fn a_later_search_has_its_own_replaced_title_posts_only() {
    let test = "a_later_search_has_its_own_replaced_title_posts_only";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let queries = ["q1 query one", "q2 query two"];
    let query = repeated_query("tc_q2.faa", "tests/db_search/tchar/tc_q2.faa", &queries);
    assert_message_counts_searched_apart(
        &["losat", "blastp", "-db", "tests/db_search/tchar/tc_p"],
        &query,
        ("(803.7)", &[("5", 35), ("8", 7)]),
        &[&["5", "8"], &["8", "5"]],
    );
}

/// The same of BLASTX, on the database and taxonomy files of `db.tchar.blastx.h3e.eq.7t`.
#[test]
fn a_later_blastx_search_has_its_own_replaced_title_posts_only() {
    let test = "a_later_blastx_search_has_its_own_replaced_title_posts_only";
    let vars = [
        ("BATCH_SIZE", "1"),
        ("BLASTDB", "tests/db_search/tchar/taxdb_eq_empty"),
    ];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let query = "tests/db_search/tchar/tc_q1.fna";
    let query = repeated_query("tc_q1.fna", query, &["q1 query one"]);
    let db = "tests/db_search/tchar/tc_tax_p";
    assert_message_counts_searched_apart(
        &["losat", "blastx", "-db", db, "-evalue", "1e-10"],
        &query,
        ("(803.7)", &[("5", 28), ("8", 7)]),
        &[&["5", "8"], &["8", "5"]],
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
/// The lines of a PSSM's reads in a later search are in the receivers of its formats alone, once
/// (`psi_round::write_pssm_messages`; `-out_pssm`: `ReportedPrefetch::add_pssm_messages`), as each
/// format's run alone writes them (finding L1 of round 8 of PR #2426's review: twice). Outfmt 13
/// and 14 are not here: their runs alone refuse standard output.
#[test]
fn a_later_search_has_the_warnings_of_its_pssms_reads_once() {
    let test = "a_later_search_has_the_warnings_of_its_pssms_reads_once";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let query = repeated_query("prd_q.faa", "tests/db_search/ids/prd_q.faa", &["q"]);
    let warning = "Failed to retrieve sequence gnl|BL_ORD_ID|0\n";
    let lists: [&[&str]; 4] = [&["5", "15"], &["5", "16"], &["5", "16", "15"], &["15", "5"]];
    let argv = ["losat", "psiblast", "-db", "tests/db_search/ids/prd_otag"];
    let counts = ["5", "15", "16"].map(|outfmt| (outfmt, 2));
    assert_message_counts_searched_apart(
        &[&argv[..], &["-num_iterations", "2"]].concat(),
        &query,
        (warning, &counts),
        &lists,
    );
    let file = super::support::TempFasta(super::support::temp_path("later_search.pssm"));
    let path = file.0.display().to_string();
    assert_message_counts_searched_apart(
        &[
            &argv[..],
            &["-out_pssm", &path, "-save_pssm_after_last_round"],
        ]
        .concat(),
        &query,
        (warning, &counts),
        &lists,
    );
}

// Line RG-XT item qloc-ownid, review RVQLY Y3: BLASTN's description line of a `-subject` record whose
// display id several queries match (the second batch) refuses a run that a later batch gives two queries of
// one accession and version, which LOSAT shows as one. That refusal is the one of outfmt 0's command line alone: SAM, whose
// document the call writes at its end, and the table are not ended by it (the refusal ended the call's
// shared search, whose SAM document then lacked the `@SQ` lines of the batches after it).
#[test]
fn a_later_batch_that_refuses_the_description_lines_leaves_the_other_formats_as_alone() {
    use super::support::{fixture_letters, TempFasta};
    let test = "a_later_batch_that_refuses_the_description_lines_leaves_the_other_formats_as_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "600")]) {
        return;
    }
    let subject = "tests/db_search/qlo/sn_sevd.fa";
    let letters = fixture_letters(subject);
    let own = &letters[..300];
    let mut state = 7_u32;
    let mut other = || -> Vec<u8> {
        let mut letter = || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            b"ACGT"[(state >> 24) as usize % 4]
        };
        (0..300).map(|_| letter()).collect()
    };
    let (first, fifth, sixth) = (other(), other(), other());
    let query = TempFasta::new(
        "late_pair.fna",
        &[
            ("lcl|r", &first),
            ("gb|AAQ00004.1|", own),
            ("gb|AAQ00004.2|", own),
            ("lcl|o", own),
            ("gb|KCW91010.1|KCNA", &fifth),
            ("gb|KCW91010.1|", &sixth),
        ],
    );
    let path = query.0.display().to_string();
    let argv = [
        "losat",
        "blastn",
        "-query",
        &path,
        "-subject",
        subject,
        "-parse_deflines",
        "-evalue",
        "1e-5",
    ];
    let refused = |outfmt| alone(&argv, &[outfmt])[0].0.is_err();
    assert!(refused("0") && !refused("17") && !refused("6"));
    for formats in [["17", "0"], ["0", "17"], ["6", "3"], ["17 SQ", "4"]] {
        assert_owned_as_alone(&argv, &formats);
    }
}

// Line RG-XT item qloc-ownid, merged with line DBID item s7v: a find of a query of a later batch that
// some of the call's formats refuse (`query_batch::RefusedFormats`) ends no other format, in a program
// that resolves the run's finds before it searches. Outfmt 0 refuses two later queries of a record's
// display id beside two queries that LOSAT shows as one, and the archive two that the record's Seq-align
// id finds weakly, which no report shows; the tables write both runs.
#[test]
fn a_find_of_a_later_batch_that_one_format_refuses_leaves_the_others_as_alone() {
    use super::support::{fixture_letters, TempFasta};
    let test = "a_find_of_a_later_batch_that_one_format_refuses_leaves_the_others_as_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "100")]) {
        return;
    }
    let other = fixture_letters("tests/db_search/qlo/qpp_ownlater_pair.faa");
    let weak = TempFasta::new(
        "two_versions_later.faa",
        &[
            ("lcl|other", &other[..100]),
            ("gb|KCW91004.1|", &other[100..170]),
            ("gb|KCW91004.2|", &other[170..240]),
        ],
    );
    let weak = weak.0.display().to_string();
    for (subject, query, refused, written) in [
        (
            "tests/db_search/qlo/sp_sevd.fa",
            "tests/db_search/qlo/qpp_ownlater_pair.faa",
            "0",
            ["7", "11"],
        ),
        (
            "tests/db_search/qlo/sp_sevd_one.fa",
            &weak,
            "11",
            ["7", "6 qseqid sseqid slen"],
        ),
    ] {
        let argv = [
            "losat",
            "blastp",
            "-query",
            query,
            "-subject",
            subject,
            "-parse_deflines",
            "-evalue",
            "1e-10",
        ];
        assert!(alone(&argv, &[refused])[0].0.is_err(), "{refused}");
        for outfmt in written {
            assert!(alone(&argv, &[outfmt])[0].0.is_ok(), "{refused} {outfmt}");
            for formats in [[outfmt, refused], [refused, outfmt]] {
                assert_owned_as_alone(&argv, &formats);
            }
        }
    }
}

// Line RG-XT item X7-2g-R3: beside a query that repeats an earlier one in another spelling, which outfmt 8,
// 9, 11 and 12 alone name otherwise than NCBI (`shown_ids::NamesIn`), the archive refuses a record that two
// queries find, though no report shows it; the tables of the call go on (`query_batch::RefusedFormats::Shown`).
#[test]
fn an_archive_refused_for_a_spelling_leaves_the_tables_as_alone() {
    use super::support::{fixture_letters, TempFasta};
    let other = fixture_letters("tests/db_search/qlo/qpp_ownlater_pair.faa");
    let query = TempFasta::new(
        "two_versions_spelled.faa",
        &[
            ("lcl|other", &other[..100]),
            ("gb|KCW91004.1|", &other[100..170]),
            ("gb|KCW91004.2|", &other[170..240]),
            ("emb|KCW91004.1|", &other[100..170]),
        ],
    );
    let query = query.0.display().to_string();
    let argv = [
        "losat",
        "blastp",
        "-query",
        &query,
        "-subject",
        "tests/db_search/qlo/sp_sevd_one.fa",
        "-parse_deflines",
        "-evalue",
        "1e-10",
    ];
    assert!(alone(&argv, &["11"])[0].0.is_err());
    for outfmt in ["7", "6 qseqid sseqid slen"] {
        assert!(alone(&argv, &[outfmt])[0].0.is_ok(), "{outfmt}");
        for formats in [[outfmt, "11"], ["11", outfmt]] {
            assert_owned_as_alone(&argv, &formats);
        }
    }
}

// Line RG-XT item qloc-ownid, review RVQR S1: psiblast's prefetch looks a `-subject` record up that
// `-max_target_seqs` leaves out of every report, where the format prefetches: of a call's formats each is
// refused at the later query with that id where its own command line is, whatever the first one prefetches;
// and so where a PSSM reads the record.
#[test]
fn a_record_that_no_report_shows_refuses_the_formats_that_look_it_up_alone() {
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/qlo/qpp_looked.faa",
        "-subject",
        "tests/db_search/qlo/sp_looked.fa",
        "-parse_deflines",
        "-evalue",
        "1e-10",
        "-max_target_seqs",
        "1",
    ];
    let table = "6 qseqid sseqid";
    let refused = |argv: &[&str], outfmt| alone(argv, &[outfmt])[0].0.is_err();
    assert!(refused(&argv, table) && !refused(&argv, "8"));
    for formats in [["8", table], [table, "8"], ["12", "0"]] {
        assert_owned_as_alone(&argv, &formats);
    }
    let rounds = [&argv[..], &["-num_iterations", "2"]].concat();
    assert!(refused(&rounds, "8"));
    assert_owned_as_alone(&rounds, &["8", "12"]);
}

// Line RG-XT item qloc-ownid, review RVQR S6: the `-subject` archive shows a record that a later batch's
// query finds as itself, so two queries that LOSAT shows as one in a batch after that refuse the call's
// other formats alone (`query_batch::RefusedFormats::ButArchive`). NCBI BLAST+ 2.17.0 writes this archive as
// the command line of the archive alone does (2026-12-30).
#[test]
fn a_find_that_the_archive_shows_as_itself_leaves_it_to_a_later_batch() {
    use super::support::{fixture_letters, TempFasta};
    let test = "a_find_that_the_archive_shows_as_itself_leaves_it_to_a_later_batch";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let letters = fixture_letters("tests/db_search/qlo/sn_sevd.fa");
    let (own, half) = (&letters[..300], &letters[..200]);
    let subjects = [
        ("gb|K12345.1|", own),
        ("gi|5|gb|K12345|", &letters[150..450]),
    ];
    let subject = TempFasta::new("pair_of_records.fna", &subjects);
    let query = TempFasta::new(
        "pair_after_find.fna",
        &[
            ("lcl|r", own),
            ("gb|K12345.1|", own),
            ("gb|KCW91010.1|KCNA", own),
            ("gb|KCW91010.1|", half),
        ],
    );
    let path = query.0.display().to_string();
    let subject = subject.0.display().to_string();
    let argv = [
        "losat",
        "blastn",
        "-query",
        &path,
        "-subject",
        &subject,
        "-parse_deflines",
        "-evalue",
        "1e-5",
    ];
    let refused = |outfmt| alone(&argv, &[outfmt])[0].0.is_err();
    assert!(refused("6") && !refused("11"));
    for formats in [["11", "6"], ["6", "11"]] {
        assert_owned_as_alone(&argv, &formats);
    }
}
