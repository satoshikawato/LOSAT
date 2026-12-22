//! A format that a call's shared search cannot serve is its run alone (line RG-XT item X7-2h, unit
//! U1b; PLAN_X72H rules 2, 3 and 5): through the owner of a format's run alone in a call
//! (`ReportOutputs::search_formats_alone`, `support::search_owned`), as the library's `api::run`
//! and LOSAT Web's searches call it, each format of a call of several formats writes, refuses
//! alone or fails the call as its command line alone does. Each cause of PLAN_X72H section 2 by
//! its example there (K1-K4, K8, K10-K12), the kept tests of the parked branches of X7-2h PR 2
//! (section 3: the holder's subject of `tests/db_search/hr2dl` in every program and beside a
//! format that does not prefetch, LOSAT Web's psiblast run W1, the parsed title of
//! `tests/db_search/tchar` in every program, the joined hits of `njoined` and `pfound_v5`, the
//! subject ids of `kb12i` that one format refuses alone), and one test per error of the run that
//! no format's check gives (K10's archive bail, K12's `PRE_FETCH_SEQS_LIMIT` reading, TX17's
//! outfmt 17 of TBLASTX). Each failed on dev, whose calls refused or failed where each format
//! writes alone; the engines' own calls (`support::search_called`) still refuse there (their
//! callers' owner runs the formats alone).

use super::lib_child_support;
use super::support::{search_called_to, search_owned};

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
fn owned_unlike_alone(argv: &[&str], outfmts: &[&str], forms: &[bool]) -> Vec<String> {
    let alone = alone(argv, outfmts);
    let mut unlike = Vec::new();
    for &web in forms {
        let formats: Vec<(&str, bool)> = outfmts
            .iter()
            .enumerate()
            .map(|(at, &outfmt)| (outfmt, web && at > 0))
            .collect();
        let called = search_owned(argv, &formats, false, None, None);
        let label = format!("{argv:?} {outfmts:?} (LOSAT Web's form: {web})");
        let call_error = alone
            .iter()
            .enumerate()
            .filter(|&(at, _)| !web || at == 0)
            .find_map(|(_, (result, _))| result.clone().err());
        if called.result.clone().err() != call_error {
            unlike.push(format!(
                "{label}: the call {:?}, alone {call_error:?}",
                called.result
            ));
            continue;
        }
        if called.result.is_err() {
            continue;
        }
        for (at, (sink, (result, _))) in called.sinks.iter().zip(&alone).enumerate() {
            let outfmt = outfmts[at];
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
// A format that fails alone on its subject ids is read by no other (review RV-L2K3TX B1):
// `tests/db_search/kb12i/pn4` reports pdb|1ABC| after pdb|1ABC|AB, whose subject id LOSAT refuses
// where a tabular format prints it (line RG-KB item 12i): outfmt "6 qseqid sseqid evalue" refuses
// alone, "6 qseqid evalue" writes alone, and in one call each does as alone, in both orders (the
// kept test of 497f096fa9, branch -2lk).
#[test]
fn a_format_that_fails_alone_on_its_subject_ids_is_read_by_no_other_k3() {
    let argv = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/kb12i/pn4",
        "-query",
        "tests/db_search/kb12i/zq.fna",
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
