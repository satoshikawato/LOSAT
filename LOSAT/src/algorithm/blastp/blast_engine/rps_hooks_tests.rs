use super::*;
use crate::algorithm::blastp::hsp::{BlastpHsp, BlastpHspList};
use crate::algorithm::tblastx::lookup::prepare_matrix_lookup_query_for_word_size;
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::config::ScoringMatrix;
use crate::utils::stop::Stop;

/// A list of one subject whose first Seq-align has the given E-value and bit score.
fn list(oid: u32, e_value: f64, bit_score: f64) -> BlastpHspList {
    let mut hsp = BlastpHsp::from_hit(crate::common::Hit {
        length: 1,
        q_start: 1,
        q_end: 1,
        s_start: 1,
        s_end: 1,
        e_value,
        bit_score,
        s_idx: oid,
        raw_score: 10,
        ..crate::common::Hit::blank()
    });
    hsp.e_value = e_value;
    hsp.bit_score = bit_score;
    BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![hsp],
        best_evalue: e_value,
    }
}

fn hit_list(lists: Vec<BlastpHspList>) -> BlastpHitList {
    let mut hit_list = BlastpHitList::new(100);
    hit_list.hsplist_count = lists.len();
    hit_list.hsplist_array = lists;
    hit_list
}

fn oids(hit_list: &BlastpHitList) -> Vec<u32> {
    hit_list.hsplist_array[..hit_list.hsplist_count]
        .iter()
        .map(|list| list.oid)
        .collect()
}

#[test]
fn volumes_merge_by_the_first_alignment_of_each_subject() {
    // Final: 1 (1e-5), 2 (1e-3), 3 (1e-1). Input: 10 (1e-6), 11 (1e-3, a larger bit score
    // than 2), 12 (1e-3, the same bit score as 2 or less), 13 (5).
    let mut lists = vec![Some(hit_list(vec![
        list(1, 1e-5, 50.0),
        list(2, 1e-3, 40.0),
        list(3, 1e-1, 30.0),
    ]))];
    let input = vec![Some(hit_list(vec![
        list(10, 1e-6, 55.0),
        list(11, 1e-3, 41.0),
        list(12, 1e-3, 40.0),
        list(13, 5.0, 20.0),
    ]))];
    assert_eq!(merge_volume(&mut lists, input, Stop::NONE), None);
    // 10 before 1; at equal E-values 11 (larger bit score) before 2, but 12 (equal) after 2;
    // 13 goes after 3 (the final side runs out: the rest is appended).
    assert_eq!(
        oids(lists[0].as_ref().unwrap()),
        vec![10, 1, 11, 2, 12, 3, 13]
    );
}

#[test]
fn a_volume_without_hits_changes_nothing_and_an_empty_first_volume_takes_the_next() {
    let mut lists = vec![Some(hit_list(vec![list(1, 1e-5, 50.0)])), None];
    let input = vec![
        None,
        Some(hit_list(vec![list(10, 1e-6, 55.0), list(11, 1e-2, 9.0)])),
    ];
    assert_eq!(merge_volume(&mut lists, input, Stop::NONE), None);
    assert_eq!(oids(lists[0].as_ref().unwrap()), vec![1]);
    assert_eq!(oids(lists[1].as_ref().unwrap()), vec![10, 11]);
}

#[test]
fn the_input_is_cut_nowhere_and_volumes_merge_in_order() {
    let mut lists = vec![Some(hit_list(vec![list(1, 1e-2, 10.0)]))];
    let second = vec![Some(hit_list(vec![
        list(10, 1e-3, 10.0),
        list(11, 1e-1, 10.0),
    ]))];
    let third = vec![Some(hit_list(vec![list(20, 1e-2, 10.0)]))];
    assert_eq!(merge_volume(&mut lists, second, Stop::NONE), None);
    assert_eq!(merge_volume(&mut lists, third, Stop::NONE), None);
    // 20 ties with 1 on both values: the final side's (already merged) group goes first.
    assert_eq!(oids(lists[0].as_ref().unwrap()), vec![10, 1, 20, 11]);
}

#[test]
fn volumes_are_ordered_by_file_name_then_path() {
    use crate::seqdb::SeqDb;
    // A database's volume paths have the host's separator alone (`alias::fix_delimiters`).
    let host = |path: &str| path.replace('/', std::path::MAIN_SEPARATOR_STR);
    let mut paths = ["zd/x", "ad/y", "prof_rps2v.01", "b/x", "a/x"].map(host);
    paths.sort_by(|a, b| SeqDb::compare_volume_paths(a.as_ref(), b.as_ref()));
    // prof_rps2v.01, then x (a/x, b/x, zd/x by path), then y.
    let sorted = ["prof_rps2v.01", "a/x", "b/x", "zd/x", "ad/y"].map(host);
    assert_eq!(paths, sorted);
}

#[test]
fn e_values_below_the_smallest_compare_equal_and_the_bit_score_decides() {
    // 1e-189 (535 bits) and 1e-190 (534 bits) are both 0 in the Seq-aligns: the larger bit
    // score first, whichever has the smaller E-value.
    let mut lists = vec![Some(hit_list(vec![
        list(1, 1e-189, 535.0),
        list(2, 1e-100, 300.0),
    ]))];
    let input = vec![Some(hit_list(vec![
        list(10, 1e-190, 534.0),
        list(11, 1e-190, 536.0),
    ]))];
    assert_eq!(merge_volume(&mut lists, input, Stop::NONE), None);
    // 10 (534) after 1 (535); 11 (536) is compared with 2 (1e-100): before it.
    assert_eq!(oids(lists[0].as_ref().unwrap()), vec![1, 10, 11, 2]);
    let mut lists = vec![Some(hit_list(vec![list(1, 1e-189, 535.0)]))];
    let input = vec![Some(hit_list(vec![list(10, 1e-190, 536.0)]))];
    assert_eq!(merge_volume(&mut lists, input, Stop::NONE), None);
    assert_eq!(oids(lists[0].as_ref().unwrap()), vec![10, 1]);
}

/// Every failure of a batch ends the run after the reports of the batches before it, named by
/// the batch's first query: a refusal of its reports (the merge's of a Seq-align without its
/// E-value, or of a profile the reports would not find), NCBI's error of its search and LOSAT's
/// refusal of its search.
#[test]
fn every_refusal_of_a_batch_comes_after_the_batches_before() {
    use crate::blastinput::app::ErrorAfterBatchReports;
    let batches = vec![0..2, 2..3, 3..5];
    let merge = crate::algorithm::rps_search::volumes::merge_evalue_absent_refusal("RPSBLAST");
    let text = merge.to_string();
    let failure = batch_report_error(&batches, 1, merge)
        .downcast::<ErrorAfterBatchReports>()
        .expect("the batch's failure");
    assert_eq!(failure.query, Some(2));
    assert_eq!(failure.error.to_string(), text);
    let failure = batch_report_error(&batches, 2, anyhow::anyhow!("a profile out of the ranges"))
        .downcast::<ErrorAfterBatchReports>()
        .expect("the batch's failure");
    assert_eq!(failure.query, Some(3));
    let native: anyhow::Error = crate::cli::NativeError {
        exit: 2,
        message: b"BLAST Database error".to_vec(),
    }
    .into();
    let failure = batch_report_error(&batches, 2, native)
        .downcast::<ErrorAfterBatchReports>()
        .expect("NCBI's error of the batch's search");
    assert_eq!(failure.query, Some(3));
    assert!(failure.error.is::<crate::cli::NativeError>());
    let failure = batch_report_error(&batches, 1, anyhow::anyhow!("a refusal of the cutoffs"))
        .downcast::<ErrorAfterBatchReports>()
        .expect("LOSAT's refusal of the batch's search");
    assert_eq!(failure.query, Some(2));
    assert_eq!(failure.error.to_string(), "a refusal of the cutoffs");
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:807-840
// NCBI reference (598d8ae6): c++/include/corelib/ncbifile.hpp:4038-4042
/// Line RL4 item rps-files-not-regular (review 1 of docs-refusals-unreadable-rps-files, F3): a
/// first volume whose `.freq` is a directory has no frequency ratios (`CFile::Exists` is
/// `IsFile`): NCBI's warning, and the search goes on without composition-based statistics, where
/// `Path::exists` took the directory for the file and the search then stopped with NCBI's error of
/// a missing `.freq`. Probe r.freq.dir of the review (NCBI BLAST+ 2.17.0): rc 0, the warning, a
/// full report. A regular `.freq` keeps the statistics, with no warning.
#[test]
fn a_freq_that_is_a_directory_on_the_first_volume_warns_and_drops_the_statistics() {
    let dir = crate::utils::test_dir::TempDir::unique("rps-freq-dir");
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    for extension in ["aux", "loo", "rps", "phr", "pin", "psq"] {
        let name = format!("deltatest.{extension}");
        std::fs::copy(fixtures.join(&name), dir.join(&name)).unwrap();
    }
    std::fs::create_dir(dir.join("deltatest.freq")).unwrap();
    let db = dir.join("deltatest");
    let checked = || {
        let argv = [
            std::ffi::OsString::from("losat"),
            "rpsblast".into(),
            "-query".into(),
            "q.faa".into(),
            "-db".into(),
            db.clone().into_os_string(),
        ];
        let crate::cli::Cli {
            command: crate::cli::Commands::Rpsblast(args),
            ..
        } = crate::cli::try_parse_from(argv).unwrap()
        else {
            panic!("not rpsblast");
        };
        let mut resolved = args.into_blastp_args().unwrap().resolve().unwrap();
        assert!(resolved.comp_based_stats.is_enabled());
        let mut diagnostics = Vec::new();
        check_freq_ratio_file(
            &mut resolved,
            &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
            &mut diagnostics,
        )
        .unwrap();
        (resolved.comp_based_stats.is_enabled(), diagnostics)
    };
    let mut warning = b"Warning: [rpsblast] ".to_vec();
    warning.extend_from_slice(&crate::utils::os_bytes::path_bytes(&db));
    warning.extend_from_slice(
        b" contain(s) no freq ratios needed for composition-based statistics.\nRPSBLAST will be run without composition-based statistics.\n",
    );
    assert_eq!(checked(), (false, warning));
    std::fs::remove_dir(dir.join("deltatest.freq")).unwrap();
    std::fs::copy(fixtures.join("deltatest.freq"), dir.join("deltatest.freq")).unwrap();
    assert_eq!(checked(), (true, Vec::new()));
}

/// The blocks that a volume of another matrix gets (`QueryBlocks::of_matrix`) are those that the
/// queries' set-up makes of that matrix (`x_blocks_contexts`).
#[test]
fn a_later_volumes_query_blocks_are_the_set_ups_of_its_matrix() {
    let queries: [Vec<u8>; 4] = [
        (1..=22).chain(5..19).collect(),
        vec![21; 40],
        vec![10, 11, 11, 16, 7, 1, 19, 21, 21, 4, 5],
        vec![20; 30],
    ];
    let frame = |letters: &Vec<u8>| QueryFrame {
        frame: 0,
        aa_seq: [&[0], letters.as_slice(), &[0]].concat().into(),
        aa_seq_nomask: None,
        aa_len: letters.len(),
        orig_len: letters.len(),
        seg_masks: Vec::new(),
    };
    let frames: Vec<Vec<QueryFrame>> = queries.iter().map(|q| vec![frame(q)]).collect();
    let values = |block: &KarlinParams| (block.lambda, block.k, block.h);
    for matrix in [
        ScoringMatrix::Blosum45,
        ScoringMatrix::Blosum62,
        ScoringMatrix::Pam30,
    ] {
        let (_, _, contexts) =
            prepare_matrix_lookup_query_for_word_size(&frames, 3, false, matrix, None);
        let letters = queries.iter().map(|query| Some(query.as_slice()));
        let blocks = QueryBlocks::of_matrix(matrix, letters, &[0, 1, 1, 3], Stop::NONE);
        for (ctx, block) in contexts.iter().zip(&blocks.queries) {
            let set_up = ctx.is_valid.then_some(&ctx.karlin_params);
            assert_eq!(block.as_ref().map(values), set_up.map(values));
        }
    }
}
