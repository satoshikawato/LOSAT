//! A `-db` call of outfmt 5, whose scope NCBI's formatter keeps for the run, beside formats whose
//! scope holds one query batch, under `-parse_deflines` with two queries of one id in two batches
//! (line RG-XT item X7-2h V1): each format of the call writes as its command line alone, LOSAT
//! Web's call (outfmt 5 its own, failing the call, the others failing alone) and the library's
//! (every format failing the call), in either order, and the later search of the formats of one
//! batch's scope gives their queries' warnings to their receivers.

use super::support::{search_refusing, search_refusing_later, search_refusing_posts, TempFasta};

#[path = "../../../tests/lib_child_support/mod.rs"]
mod lib_child_support;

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

/// LOSAT Web's call of the argv `argv`'s `-outfmt 5` with outfmt 6 and 0, which takes the later
/// formats' warnings (`ReportOutputs::later_warnings`): its posts are outfmt 5's run alone's, and
/// each later format's receiver holds what its run alone posts beside those, the queries' warnings
/// of its reports (`ReportOutputs::later_formats_only`: the later search of the formats of one
/// batch's scope writes them to their receivers, its first format's too).
fn assert_later_warnings_as_alone(argv: &[&str]) {
    let (_, _, _, xml_posts) = search_refusing_posts(argv, &[("5", false)]);
    let xml_lines: Vec<&[u8]> = xml_posts.split_inclusive(|&byte| byte == b'\n').collect();
    let formats = [("5", false), ("6", true), ("0", true)];
    let mut later = vec![Vec::new(); formats.len()];
    let (result, _, refused, posts) =
        search_refusing_later(argv, &formats, false, Some(&mut later));
    assert_eq!(result, Ok(()), "{argv:?}: the call");
    assert_eq!(
        refused,
        [None, None, None],
        "{argv:?}: the call refuses nothing"
    );
    assert_eq!(
        String::from_utf8_lossy(&posts),
        String::from_utf8_lossy(&xml_posts),
        "{argv:?}: the call's posts as outfmt 5's alone"
    );
    assert_eq!(later[0], b"", "{argv:?}: outfmt 5 gives none");
    for (at, outfmt) in [(1, "6"), (2, "0")] {
        let (_, _, _, alone) = search_refusing_posts(argv, &[(outfmt, false)]);
        let added: Vec<u8> = alone
            .split_inclusive(|&byte| byte == b'\n')
            .filter(|line| !xml_lines.contains(line))
            .flatten()
            .copied()
            .collect();
        assert!(!added.is_empty(), "{argv:?}: outfmt {outfmt} alone warns");
        assert_eq!(
            String::from_utf8_lossy(&later[at]),
            String::from_utf8_lossy(&added),
            "{argv:?}: outfmt {outfmt}'s receiver as its run alone's posts"
        );
    }
}

// The queries' warnings of the later search of outfmt 5's call (blastp, `BATCH_SIZE=1`): a query
// without letters before the repeat of `lcl|dup2` in the second batch, whose warning
// (`Sequence contains no data`) outfmt 6 and 0 alone post and outfmt 5 alone does not; until
// then the receivers of the call's later search were never asked for, so they stayed empty.
#[test]
fn the_later_search_gives_its_formats_query_warnings_to_their_receivers() {
    let test = "the_later_search_gives_its_formats_query_warnings_to_their_receivers";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let path =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/q1c/dup2_bp.faa");
    let text = std::fs::read_to_string(&path).expect("dup2_bp.faa");
    let records: Vec<(&str, String)> = text
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| {
            let (title, letters) = record.split_once('\n').unwrap_or((record, ""));
            (title, letters.lines().collect::<String>())
        })
        .collect();
    let fasta = TempFasta::new(
        "scope_spans_later_warnings.faa",
        &[
            (records[0].0, records[0].1.as_bytes()),
            ("lcl|qempty no letters", b""),
            (records[1].0, records[1].1.as_bytes()),
        ],
    );
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "blastp",
        "-db",
        "tests/db_search/bslice",
        "-query",
        &query,
        "-parse_deflines",
    ];
    assert_later_warnings_as_alone(&argv);
}
