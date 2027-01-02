use super::*;
use crate::algorithm::blastp::hsp::BlastpHspList;
use crate::algorithm::blastx::parameters::score_block;
use crate::common::GapEditOp;

fn options(extra: &[&str]) -> ResolvedOptions {
    let mut argv = vec!["losat", "rpstblastn", "-query", "q.fna", "-db", "cdd"];
    argv.extend_from_slice(&["-comp_based_stats", "0"]);
    argv.extend_from_slice(extra);
    let cli: crate::cli::Cli = crate::cli::try_parse_from(argv).unwrap();
    let crate::cli::Commands::Rpstblastn(args) = cli.command else {
        unreachable!()
    };
    args.into_blastx_args().unwrap().resolve().unwrap()
}

fn record(id: &str, letters: &[u8]) -> FastaRecord {
    FastaRecord {
        internal_id: id.to_string(),
        title: Vec::new(),
        sequence: letters.to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    }
}

/// 60 letters of a coding sequence (20 codons) whose six frames all have letters.
const DNA: &[u8] = b"ATGGCTAAAGGTGAACGTCTGATCGCTGTTGCTAAAGAACTGGGTCTGACCGCTAAAGAA";

// blast_engine.c:805-813 (cited at `RpsFrame`): the frames of each query in NCBI's context
// order, their letters at BLASTX's offsets between two sentinels, and the frames of the strand
// that `-strand` leaves out without letters.
#[test]
fn the_frames_of_a_query_are_blastxs_contexts() {
    let options = options(&[]);
    let records = [record("a", DNA), record("b", &DNA[..31])];
    let prepared = prepare_unit_queries(&records, None, &options).unwrap();
    let parameters = score_block(&prepared);
    let masked = vec![None; prepared.contexts.len()];
    let segs = RpsFrameSegs::new(prepared.contexts.len());
    let queries = frame_queries(&prepared, &parameters, &masked, &segs);
    assert_eq!(queries.len(), 2);
    let frames: Vec<i8> = queries[0].frames.iter().map(|f| f.frame).collect();
    assert_eq!(frames, [1, 2, 3, -1, -2, -3]);
    let lengths: Vec<usize> = queries[0].frames.iter().map(RpsFrame::length).collect();
    assert_eq!(lengths, [20, 19, 19, 20, 19, 19]);
    let lengths: Vec<usize> = queries[1].frames.iter().map(RpsFrame::length).collect();
    assert_eq!(lengths, [10, 10, 9, 10, 10, 9]);
    for (query, frame_query) in queries.iter().enumerate() {
        for (i, frame) in frame_query.frames.iter().enumerate() {
            let context = &prepared.contexts[query * NUM_FRAMES + i];
            assert_eq!(frame.aa_seq.first(), Some(&0));
            assert_eq!(frame.aa_seq.last(), Some(&0));
            assert_eq!(
                &frame.aa_seq[1..frame.aa_seq.len() - 1],
                &prepared.sequence_start[context.offset + 1..context.offset + 1 + context.length]
            );
            assert!(frame.valid);
            assert_eq!(frame.aa_seq_nomask, None);
            assert_eq!(frame_to_context(i32::from(frame.frame)), i);
        }
    }
    // The first frame translates the coding sequence (BLASTX's genetic code 1).
    let translated: Vec<u8> = queries[0].frames[0].aa_seq[1..21]
        .iter()
        .map(|&letter| b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"[usize::from(letter)])
        .collect();
    assert_eq!(translated, b"MAKGERLIAVAKELGLTAKE");
    let plus = options_and_frames(&["-strand", "plus"]);
    assert_eq!(plus, [20, 19, 19, 0, 0, 0]);
    let minus = options_and_frames(&["-strand", "minus"]);
    assert_eq!(minus, [0, 0, 0, 20, 19, 19]);
}

fn options_and_frames(extra: &[&str]) -> Vec<usize> {
    let options = options(extra);
    let records = [record("a", DNA)];
    let prepared = prepare_unit_queries(&records, None, &options).unwrap();
    let parameters = score_block(&prepared);
    let masked = vec![None; prepared.contexts.len()];
    let segs = RpsFrameSegs::new(prepared.contexts.len());
    let queries = frame_queries(&prepared, &parameters, &masked, &segs);
    for frame in &queries[0].frames {
        assert_eq!(frame.valid, frame.length() > 0);
    }
    queries[0].frames.iter().map(RpsFrame::length).collect()
}

// blast_engine.c:813 (cited at `RpsFrame`): the last frame with letters.
#[test]
fn the_preliminary_stat_length_is_the_last_frame_with_letters() {
    let options_both = options(&[]);
    let records = [record("a", &DNA[..59])];
    let prepared = prepare_unit_queries(&records, None, &options_both).unwrap();
    let parameters = score_block(&prepared);
    let masked = vec![None; prepared.contexts.len()];
    let segs = RpsFrameSegs::new(prepared.contexts.len());
    let queries = frame_queries(&prepared, &parameters, &masked, &segs);
    // Frames of 59 letters: +1 19, +2 19, +3 19, -1 19, -2 19, -3 19 ((59 - i) / 3).
    assert_eq!(queries[0].stat_length(), queries[0].frames[5].length());
    let options_plus = options(&["-strand", "plus"]);
    let prepared = prepare_unit_queries(&[record("b", DNA)], None, &options_plus).unwrap();
    let parameters = score_block(&prepared);
    let masked = vec![None; prepared.contexts.len()];
    let segs = RpsFrameSegs::new(prepared.contexts.len());
    let queries = frame_queries(&prepared, &parameters, &masked, &segs);
    assert_eq!(queries[0].stat_length(), 19);
    // A query of 4 letters: one letter in frames +1, -1 only (frames +2, +3: (4 - 1) / 3 =
    // 1, (4 - 2) / 3 = 0 letters).
    let prepared = prepare_unit_queries(&[record("c", b"ACGT")], None, &options_both).unwrap();
    let parameters = score_block(&prepared);
    let masked = vec![None; prepared.contexts.len()];
    let segs = RpsFrameSegs::new(prepared.contexts.len());
    let queries = frame_queries(&prepared, &parameters, &masked, &segs);
    let lengths: Vec<usize> = queries[0].frames.iter().map(RpsFrame::length).collect();
    assert_eq!(lengths, [1, 1, 0, 1, 1, 0]);
    assert_eq!(queries[0].stat_length(), 1);
}

// blast_setup_cxx.cpp:72-77 and blast_query_info.c:379-381 (cited at
// `RpsQuery::translation_length`): each context starts one sentinel after the previous one,
// an empty context takes no byte, and the buffer's length is the last context's offset plus
// its length; BLASTX's layout (`prepare_unit_queries`) is NCBI's.
#[test]
fn the_translation_buffer_has_ncbis_layout() {
    let layout = |extra: &[&str], letters: &[u8]| -> (Vec<(usize, usize)>, usize) {
        let options = options(extra);
        let prepared = prepare_unit_queries(&[record("a", letters)], None, &options).unwrap();
        let parameters = score_block(&prepared);
        let masked = vec![None; prepared.contexts.len()];
        let segs = RpsFrameSegs::new(prepared.contexts.len());
        let queries = frame_queries(&prepared, &parameters, &masked, &segs);
        let first = prepared.contexts[0].offset;
        let contexts: Vec<(usize, usize)> = prepared.contexts[..NUM_FRAMES]
            .iter()
            .map(|c| (c.offset - first, c.length))
            .collect();
        let (offset, length) = contexts[NUM_FRAMES - 1];
        assert_eq!(
            queries[0].translation_length(),
            offset + length,
            "{extra:?}"
        );
        (contexts, queries[0].translation_length())
    };
    // Both strands: six frames of 20, 19, 19 letters.
    let (both, length) = layout(&[], DNA);
    assert_eq!(
        both,
        [(0, 20), (21, 19), (41, 19), (61, 20), (82, 19), (102, 19)]
    );
    assert_eq!(length, 121);
    // -strand plus: the minus frames are empty and start where the last plus frame ends.
    let (plus, length) = layout(&["-strand", "plus"], DNA);
    assert_eq!(
        plus,
        [(0, 20), (21, 19), (41, 19), (61, 0), (61, 0), (61, 0)]
    );
    assert_eq!(length, 61);
    // -strand minus: the plus frames take no byte.
    let (minus, length) = layout(&["-strand", "minus"], DNA);
    assert_eq!(minus, [(0, 0), (0, 0), (0, 0), (0, 20), (21, 19), (41, 19)]);
    assert_eq!(length, 60);
    // A query of 4 letters: frames +3 and -3 are empty.
    let (short, length) = layout(&[], b"ACGT");
    assert_eq!(short, [(0, 1), (2, 1), (4, 0), (4, 1), (6, 1), (8, 0)]);
    assert_eq!(length, 8);
}

fn hsp(frame: i32, score: i32, q: (usize, usize), s: (usize, usize)) -> BlastpHsp {
    BlastpHsp {
        num: 1,
        identity: 50.0,
        length: q.1 - q.0 + 2,
        mismatch: 1,
        gapopen: 1,
        q_start: q.0,
        q_end: q.1,
        s_start: s.0,
        s_end: s.1,
        gapped_q_start: (q.0 + 2) as i32,
        gapped_s_start: (s.0 + 2) as i32,
        e_value: 1e-5,
        bit_score: 30.5,
        num_ident: 7,
        query_context: 0,
        query_frame: frame,
        subject_frame: 0,
        query_length: 100,
        q_idx: 0,
        s_idx: 0,
        raw_score: score,
        // The query's columns (1-based closed), with one deletion after the fifth.
        gap_info: Some(match (q.1 - q.0 + 1) as u32 {
            columns if columns > 5 => vec![
                GapEditOp::Sub(5),
                GapEditOp::Del(1),
                GapEditOp::Sub(columns - 5),
            ],
            columns => vec![GapEditOp::Sub(columns)],
        }),
        num_positives: 9,
        comp_adjustment_method: 0,
        seqalign_ends_from_ops: false,
        engine_uncounted: false,
    }
}

// The conversion of the RPS traceback's final HSPs (1-based closed coordinates after the role
// swap, `traceback::swap_roles`) into BLASTX's (0-based half-open, context = query * 6 +
// the frame's context).
#[test]
fn rps_hsps_become_blastx_hsps() {
    let converted = blastx_hsp(&hsp(-2, 41, (11, 30), (3, 23)), 2);
    assert_eq!(
        converted.hsp,
        PreliminaryHsp {
            context: 2 * 6 + 4,
            frame: -2,
            score: 41,
            q_start: 10,
            q_end: 30,
            q_gapped_start: 13,
            s_start: 2,
            s_end: 23,
            s_gapped_start: 5,
        }
    );
    assert_eq!(
        (
            converted.evalue,
            converted.bit_score,
            converted.identity,
            converted.positive,
            converted.num,
            converted.composition_method
        ),
        (1e-5, 30.5, 7, 9, 0, 0)
    );
    assert_eq!(
        converted.edit_script,
        [GapEditOp::Sub(5), GapEditOp::Del(1), GapEditOp::Sub(15)]
    );
    // Every frame's context.
    for (frame, context) in [(1, 0), (2, 1), (3, 2), (-1, 3), (-2, 4), (-3, 5)] {
        assert_eq!(
            blastx_hsp(&hsp(frame, 1, (1, 2), (1, 2)), 0).hsp.context,
            context
        );
    }
    let mut method = hsp(1, 1, (1, 2), (1, 2));
    method.comp_adjustment_method = 1;
    assert_eq!(blastx_hsp(&method, 0).composition_method, 1);
    // `found_end` FALSE (blast_gapalign.c:4650-4653, cited at `Hsp::seqalign_ends`): the
    // HSP's ends stop before its starts while its edit script runs on. The HSP keeps them; its
    // Seq-align ends where the script does.
    let mut short = hsp(-2, 41, (11, 30), (3, 23));
    short.q_end = 10;
    short.s_end = 2;
    let converted = blastx_hsp(&short, 0);
    assert_eq!((converted.hsp.q_end, converted.hsp.s_end), (10, 2));
    assert_eq!(converted.seqalign_ends(), (30, 23));
}

// NCBI sorts a list's HSPs before it makes their Seq-aligns (`Blast_HSPListSortByEvalue`,
// blast_seqalign.cpp:1577), on the HSPs' own ends. Of two HSPs with the same e-value, score
// and starts, the one whose profile end is higher comes first (`ScoreCompareHSPs`): here the
// HSP that ends on profile letter 22, before the `found_end` FALSE HSP whose Seq-align ends
// on letter 23 but whose own end is letter 2.
#[test]
fn the_sort_before_the_seqaligns_reads_the_hsps_own_ends() {
    let mut short = hsp(-2, 41, (11, 30), (3, 23));
    short.q_end = 10;
    short.s_end = 2;
    let mut whole = hsp(-2, 41, (11, 30), (3, 22));
    whole.gap_info = Some(vec![GapEditOp::Sub(20)]);
    for order in [[&short, &whole], [&whole, &short]] {
        let mut list = HspList {
            query_index: 0,
            oid: 0,
            hsps: order.iter().map(|h| blastx_hsp(h, 0)).collect(),
            best_evalue: 0.0,
        };
        list.sort_evalue();
        let ends: Vec<_> = list.hsps.iter().map(Hsp::seqalign_ends).collect();
        assert_eq!(ends, [(30, 22), (30, 23)]);
    }
}

// A query's hit list: one BLASTX list per profile with HSPs, in the hit list's order, named
// by the profile's ordinal id; the best e-value refreshed (`HspList::refresh`).
#[test]
fn a_hit_list_becomes_blastx_lists_in_its_order() {
    let list = |oid: u32, evalues: &[f64]| BlastpHspList {
        oid,
        query_index: 0,
        hsps: evalues
            .iter()
            .map(|&e| BlastpHsp {
                num: 1,
                e_value: e,
                ..hsp(1, 10, (1, 9), (1, 9))
            })
            .collect(),
        best_evalue: 0.0,
    };
    let hit_list = BlastpHitList {
        hsplist_count: 3,
        hsplist_max: 3,
        worst_evalue: 0.0,
        low_score: 0,
        heapified: false,
        hsplist_array: vec![
            list(5, &[1e-3, 1e-9]),
            list(1, &[]),
            list(2, &[0.5]),
            list(9, &[1e-30]),
        ],
        hsplist_current: 0,
        num_hits: 0,
    };
    let lists = blastx_lists(Some(hit_list), 3);
    let oids: Vec<usize> = lists.iter().map(|l| l.oid).collect();
    assert_eq!(oids, [5, 2]);
    assert!(lists.iter().all(|l| l.query_index == 3));
    assert_eq!(lists[0].best_evalue, 1e-9);
    assert_eq!(lists[0].hsps.len(), 2);
    assert_eq!(lists[0].hsps[0].hsp.context, 3 * 6);
    assert!(blastx_lists(None, 0).is_empty());
}

// local_blast.cpp:176-181 (cited at `search_window`): a batch without a valid frame is not
// searched; its results are BLASTX's skipped batch.
#[test]
fn a_batch_without_a_valid_frame_is_not_searched() {
    let options = options(&[]);
    let records = [record("n", b"NNNNNN"), record("a", b"AC")];
    let prepared = prepare_unit_queries(&records, None, &options).unwrap();
    let parameters = score_block(&prepared);
    assert!(!parameters.iter().any(|p| p.valid));
    let results = unsearched_batch(&prepared, parameters);
    assert!(results.search_skipped);
    assert_eq!(results.queries.len(), 2);
    assert!(results.queries.iter().all(Vec::is_empty));
    assert_eq!(results.parameters.len(), 12);
}

// LOSAT's refusal of `-ungapped` (`check_options`), which the first batch with a valid frame
// meets (`search_window`); `-sum_stats true` is refused in the search of a query whose
// preliminary list keeps an HSP (`RpsSearch::sum_stats`).
#[test]
fn an_ungapped_search_is_refused() {
    let mut search = TranslatedRpsSearch {
        search: RpsSearch::default(),
        ungapped: false,
        several_volumes: false,
        strategy_db_length: None,
        units: None,
        strategy: false,
    };
    assert!(search.check_options().is_ok());
    search.search.sum_stats = true;
    assert!(search.check_options().is_ok());
    search.search.sum_stats = false;
    search.ungapped = true;
    assert!(search
        .check_options()
        .unwrap_err()
        .to_string()
        .contains("crashes after an ungapped search"));
    assert!(!search.merges_volumes());
}

// D1 of PS12s: a window's events are replayed in the reader's order, each warning written and
// each batch reported, up to the first batch that failed, whose error ends the replay after the
// events before it (the warnings and batches after it are not written, as NCBI's loop never
// reads them); a window without a failure writes everything.
#[test]
fn a_window_replays_the_readers_events_up_to_the_first_failed_batch() {
    let events = vec![
        RpsEvent::Warn(b"w0\n".to_vec()),
        RpsEvent::Batch(vec![record("a", DNA)]),
        RpsEvent::Batch(vec![record("b", DNA), record("c", DNA)]),
        RpsEvent::Warn(b"w1\n".to_vec()),
        RpsEvent::Batch(vec![record("d", DNA)]),
        RpsEvent::Warn(b"w2\n".to_vec()),
        RpsEvent::Batch(vec![record("e", DNA)]),
    ];
    // The log of a replay: warnings, each batch's request (`take:` and its first query) and
    // report; `take_fails` names the first query of a batch whose request fails.
    let run = |searched: Vec<Option<Result<u32>>>,
               take_fails: Option<&str>|
     -> (Vec<String>, Option<String>) {
        let log = std::cell::RefCell::new(Vec::new());
        let result = replay(
            &events,
            searched,
            &mut |bytes| {
                log.borrow_mut()
                    .push(String::from_utf8_lossy(bytes).trim().to_string());
                Ok(())
            },
            &mut |queries| {
                let first = queries[0].internal_id.as_str();
                if take_fails == Some(first) {
                    anyhow::bail!("request {first} failed");
                }
                log.borrow_mut().push(format!("take:{first}"));
                Ok(())
            },
            &mut |queries, results| {
                let ids: Vec<&str> = queries.iter().map(|q| q.internal_id.as_str()).collect();
                log.borrow_mut()
                    .push(format!("{}={results}", ids.join("+")));
                Ok(())
            },
            &mut || Ok(()),
        );
        (
            log.into_inner(),
            result.err().map(|error| error.to_string()),
        )
    };
    let lines =
        |lines: &[&str]| -> Vec<String> { lines.iter().map(|line| line.to_string()).collect() };
    let all = run(
        vec![Some(Ok(1)), Some(Ok(2)), Some(Ok(3)), Some(Ok(4))],
        None,
    );
    let expected = lines(&[
        "w0", "take:a", "a=1", "take:b", "b+c=2", "w1", "take:d", "d=3", "w2", "take:e", "e=4",
    ]);
    assert_eq!(all, (expected, None));
    // A failing batch has its request; the batches after it have none.
    let failed = run(
        vec![
            Some(Ok(1)),
            Some(Ok(2)),
            Some(Err(anyhow::anyhow!("batch 3 failed"))),
            None,
        ],
        None,
    );
    assert_eq!(
        failed,
        (
            lines(&["w0", "take:a", "a=1", "take:b", "b+c=2", "w1", "take:d"]),
            Some("batch 3 failed".to_string())
        )
    );
    let first = run(
        vec![
            Some(Err(anyhow::anyhow!("batch 1 failed"))),
            None,
            None,
            None,
        ],
        None,
    );
    assert_eq!(
        first,
        (lines(&["w0", "take:a"]), Some("batch 1 failed".to_string()))
    );
    // A batch's failing request comes after the batches before it and before the batch's
    // own error.
    let request = run(
        vec![
            Some(Ok(1)),
            Some(Ok(2)),
            Some(Err(anyhow::anyhow!("batch 3 failed"))),
            None,
        ],
        Some("d"),
    );
    assert_eq!(
        request,
        (
            lines(&["w0", "take:a", "a=1", "take:b", "b+c=2", "w1"]),
            Some("request d failed".to_string())
        )
    );
}

/// The files of the fixture database `name` (tests/db_search/rps/NAME.*.gz) inflated into a
/// directory of this test but those whose names end with one of `left_out`, and the database
/// opened.
fn rps_database(name: &str, left_out: &[&str], test: &str) -> (std::path::PathBuf, BlastxDatabase) {
    use std::io::Read;
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/rps");
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-rpstbn-{test}-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for entry in std::fs::read_dir(&fixtures).unwrap() {
        let file = entry.unwrap().file_name().into_string().unwrap();
        let Some(inflated) = file.strip_suffix(".gz") else {
            continue;
        };
        let Some(extension) = inflated.strip_prefix(name) else {
            continue;
        };
        if !extension.starts_with('.') || left_out.contains(&extension) {
            continue;
        }
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(std::fs::read(fixtures.join(&file)).unwrap().as_slice())
            .read_to_end(&mut bytes)
            .unwrap();
        std::fs::write(dir.join(inflated), bytes).unwrap();
    }
    let database = BlastxDatabase::open(
        dir.join(name).to_str().unwrap(),
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    )
    .unwrap();
    (dir, database)
}

/// `search_window` of `batches` with the RPS options `search` on `database`, serially.
fn window_errors(
    search: &TranslatedRpsSearch,
    database: &BlastxDatabase,
    batches: &[&[FastaRecord]],
) -> Vec<Option<std::result::Result<(), String>>> {
    next_window_errors(search, database, batches, &mut RpsVolumeSetup::new(PROGRAM))
}

/// `window_errors` of a window of a run whose windows before have left `setup`.
fn next_window_errors(
    search: &TranslatedRpsSearch,
    database: &BlastxDatabase,
    batches: &[&[FastaRecord]],
    setup: &mut RpsVolumeSetup,
) -> Vec<Option<std::result::Result<(), String>>> {
    let options = options(&[]);
    let volumes = RpsVolumeSet::of(database.x_seqdb());
    let units = RpsUnits::of(database.x_seqdb(), database.statistics(), 0, 0, PROGRAM).unwrap();
    search
        .search_window(
            batches,
            &options,
            database,
            &volumes,
            &units,
            setup,
            &crate::utils::threading::SearchPool::x_serial(),
            &RpsWorkers::new(1),
        )
        .into_iter()
        .map(|outcome| outcome.map(|result| result.map(|_| ()).map_err(|e| e.to_string())))
        .collect()
}

/// The record `w45` of nwin.fna (build_nq.py: a back-translated window of a profile's
/// fragment, which hits `rps_mini`).
fn hit_record() -> FastaRecord {
    let text = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/nwin.fna"),
    )
    .unwrap();
    let block = text
        .split('>')
        .find(|block| block.starts_with("w45 "))
        .unwrap();
    let letters: String = block.lines().skip(1).collect();
    record("w45", letters.as_bytes())
}

// B1 of the review of PS12s: a volume's refusal met by a later batch of the window does not
// end the volume loop for the batches before it (without a valid frame), which set up every
// volume as NCBI's loop of one batch at a time does and meet NCBI's error of a later volume's
// missing file first (rpsblast_local.cpp:384-399: one `CLocalBlast` per volume, whose set-up
// maps the RPS files; probe e1 of the review: NCBI rc 3).
#[test]
fn a_volumes_refusal_leaves_the_earlier_batches_to_meet_later_volumes() {
    let (dir, database) = rps_database("rps_mini3v", &[".01.loo"], "b1");
    let mut search = TranslatedRpsSearch {
        search: RpsSearch::default(),
        ungapped: false,
        several_volumes: true,
        strategy_db_length: None,
        units: None,
        strategy: false,
    };
    search.search.x_drop_gapped_bits = Some(1e9);
    let n_only = [record("n", &[b'N'; 210])];
    let valid = [hit_record()];
    let outcome = window_errors(&search, &database, &[&n_only, &valid]);
    let Some(Err(error)) = &outcome[0] else {
        panic!("{outcome:?}");
    };
    assert!(
        error.contains("Cannot memory map RPS-BLAST database file")
            && error.contains("rps_mini3v.01.loo"),
        "{error}"
    );
    assert!(outcome[1].is_none(), "{outcome:?}");
    // With every file the X-drop's refusal is the valid batch's, after the first batch's
    // results.
    let (whole_dir, whole) = rps_database("rps_mini3v", &[], "b1w");
    let outcome = window_errors(&search, &whole, &[&n_only, &valid]);
    assert!(matches!(outcome[0], Some(Ok(()))), "{outcome:?}");
    assert!(
        matches!(&outcome[1], Some(Err(error)) if error.contains("an -xdrop_gap of 1000000000.0 bits")),
        "{outcome:?}"
    );
    let _ = std::fs::remove_dir_all(dir);
    let _ = std::fs::remove_dir_all(whole_dir);
}

// local_blast.cpp:177 (cited at `check_options`): NCBI searches no batch without a valid frame,
// so its crash with `-ungapped` comes at the first batch with one, with HSPs or without (probe
// ta_ung of the fix round of line RL4 item rps-later-batch-search-refusal-reports: a valid frame
// without HSPs, SIGSEGV before any byte), after the batches before (probes b and e of
// GAP_rpstblastn_check_options: NCBI writes the N-only query's report, then crashes), and a window
// without a valid frame is not refused (probes a and d: NCBI's exit status 0). The refusal of
// `-ungapped` is the volume's (`RpsRun::refused_volume`), so a batch before it still meets a later
// volume's error first. `-sum_stats true` fails only a query whose preliminary list keeps an HSP
// (blast_engine.c:870-873, cited at `RpsRun::search_volume`; probe ta_ss: a valid frame without
// HSPs is NCBI's report, exit status 0).
#[test]
fn the_options_refusals_come_at_the_first_batch_with_a_valid_frame() {
    let (dir, database) = rps_database("rps_mini", &[], "opts");
    let n_only = [record("n", &[b'N'; 90])];
    // Valid frames without HSPs on rps_mini (K's and F's).
    let quiet = [record("a90", &[b'A'; 90])];
    let valid = [hit_record()];
    for (sum_stats, ungapped, refusal) in [
        (true, false, "-sum_stats true"),
        (false, true, "crashes after an ungapped search"),
    ] {
        let mut search = TranslatedRpsSearch {
            search: RpsSearch::default(),
            ungapped,
            several_volumes: false,
            strategy_db_length: None,
            units: None,
            strategy: false,
        };
        search.search.sum_stats = sum_stats;
        let outcome = window_errors(&search, &database, &[&n_only, &valid]);
        assert!(matches!(outcome[0], Some(Ok(()))), "{refusal}: {outcome:?}");
        assert!(
            matches!(&outcome[1], Some(Err(error)) if error.contains(refusal)),
            "{refusal}: {outcome:?}"
        );
        // The valid query first: its batch is refused and the next is not reached.
        let outcome = window_errors(&search, &database, &[&valid, &n_only]);
        assert!(
            matches!(&outcome[0], Some(Err(error)) if error.contains(refusal)),
            "{refusal}: {outcome:?}"
        );
        assert!(outcome[1].is_none(), "{refusal}: {outcome:?}");
        // No batch with a valid frame: no refusal.
        let outcome = window_errors(&search, &database, &[&n_only, &n_only]);
        assert!(
            outcome.iter().all(|batch| matches!(batch, Some(Ok(())))),
            "{refusal}: {outcome:?}"
        );
        // Valid frames without HSPs first: `-ungapped` refuses that batch, `-sum_stats true`
        // the next, whose query has HSPs.
        let outcome = window_errors(&search, &database, &[&quiet, &valid]);
        let refused = usize::from(sum_stats);
        assert!(
            matches!(&outcome[refused], Some(Err(error)) if error.contains(refusal)),
            "{refusal}: {outcome:?}"
        );
        if sum_stats {
            assert!(matches!(outcome[0], Some(Ok(()))), "{refusal}: {outcome:?}");
        } else {
            assert!(outcome[1].is_none(), "{refusal}: {outcome:?}");
        }
    }
    // With a later volume's file missing, the N-only batch meets NCBI's error of that file
    // before the valid batch's refusal.
    let (missing_dir, missing) = rps_database("rps_mini3v", &[".01.loo"], "optsv");
    let search = TranslatedRpsSearch {
        search: RpsSearch::default(),
        ungapped: true,
        several_volumes: true,
        strategy_db_length: None,
        units: None,
        strategy: false,
    };
    let outcome = window_errors(&search, &missing, &[&n_only, &valid]);
    assert!(
        matches!(&outcome[0], Some(Err(error)) if error.contains("rps_mini3v.01.loo")),
        "{outcome:?}"
    );
    assert!(outcome[1].is_none(), "{outcome:?}");
    let _ = std::fs::remove_dir_all(dir);
    let _ = std::fs::remove_dir_all(missing_dir);
}

// blast_aux_priv.cpp:158-164 (cited at `search_window`): NCBI opens a batch's RPS files, the
// `.freq` with composition-based statistics, before its search. A missing `.freq` passes
// `for_database` and is the first batch's error, before LOSAT's refusal of `-sum_stats true`;
// without composition-based statistics it is not opened, and `-ungapped` is refused.
#[test]
fn a_missing_freq_file_fails_the_first_batch_before_the_options_refusals() {
    let (dir, database) = rps_database("rps_mini", &[".freq"], "optsf");
    let n_only = [record("n", &[b'N'; 90])];
    let valid = [hit_record()];
    let mut search = TranslatedRpsSearch {
        search: RpsSearch::default(),
        ungapped: false,
        several_volumes: false,
        strategy_db_length: None,
        units: None,
        strategy: false,
    };
    search.search.sum_stats = true;
    search.search.requested_cbs = 1;
    assert!(search
        .for_database(&options(&[]), Some(&database), false)
        .is_ok());
    let outcome = window_errors(&search, &database, &[&n_only, &valid]);
    assert!(
        matches!(&outcome[0], Some(Err(error)) if error.contains("frequency ratios")),
        "{outcome:?}"
    );
    assert!(outcome[1].is_none(), "{outcome:?}");
    search.search.sum_stats = false;
    search.search.requested_cbs = 0;
    search.ungapped = true;
    assert!(search
        .for_database(&options(&[]), Some(&database), false)
        .is_ok());
    let outcome = window_errors(&search, &database, &[&n_only, &valid]);
    assert!(matches!(outcome[0], Some(Ok(()))), "{outcome:?}");
    assert!(
        matches!(&outcome[1], Some(Err(error)) if error.contains("crashes after an ungapped search")),
        "{outcome:?}"
    );
    let _ = std::fs::remove_dir_all(dir);
}

// Line RG D1a-4 fix round 2: NCBI's cut of a merged list to the hit list size counts following
// profiles of one Seq-align id as one subject (`PruneSeqalign`; `report_ordinal_ids`'s
// `formatter_kept`), and its reports find a reported profile that the range leaves out by its
// Seq-align id among the included ones (`found_as_copy`). `-db "ex12 dup/rps_mini3v.01"`:
// rps_mini3v.00 (gnl|CDD|101), rps_mini3v.01 (gnl|CDD|102) and a copy of rps_mini3v.01; the
// alias's `LAST_OID 2` is the range of the whole -db (the copy out), `LAST_OID 1` leaves both
// gnl|CDD|102 out. With the cut at 1, a profile of the reported Seq-id past the cut is
// reported: as its included copy (NCBI's rows of both, exit 0: probe dup6), or LOSAT's refusal
// where no included profile holds the id (NCBI's `Unknown` or null pointer exception: probe
// dup4_y1); after another profile it leaves the list past the cut, its HSPs counted.
#[test]
fn a_profile_of_the_reported_seq_id_past_the_cut_is_reported() {
    let (dir, _) = rps_database("rps_mini3v", &[], "dupcut");
    std::fs::create_dir_all(dir.join("dup")).unwrap();
    for entry in std::fs::read_dir(&dir).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        if name.starts_with("rps_mini3v.01.") {
            std::fs::copy(dir.join(&name), dir.join("dup").join(&name)).unwrap();
        }
    }
    let open = |last_oid: u32, copy_dir: &str| {
        std::fs::write(
            dir.join(format!("ex{last_oid}.pal")),
            format!("TITLE t\nDBLIST rps_mini3v.00 rps_mini3v.01\nLAST_OID {last_oid}\n"),
        )
        .unwrap();
        let name = format!(
            "{} {}",
            dir.join(format!("ex{last_oid}")).display(),
            dir.join(copy_dir).join("rps_mini3v.01").display()
        );
        BlastxDatabase::open(
            &name,
            &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        )
        .unwrap()
    };
    let list = |oid: u32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![hsp(1, 10, (1, 9), (1, 9))],
        best_evalue: 0.0,
    };
    let hit_list = |oids: &[u32]| BlastpHitList {
        hsplist_count: oids.len(),
        hsplist_max: oids.len(),
        worst_evalue: 0.0,
        low_score: 0,
        heapified: false,
        hsplist_array: oids.iter().map(|&oid| list(oid)).collect(),
        hsplist_current: 0,
        num_hits: 0,
    };
    let oids = |lists: &[Option<BlastpHitList>]| -> Vec<u32> {
        lists[0]
            .as_ref()
            .unwrap()
            .hsplist_array
            .iter()
            .map(|l| l.oid)
            .collect()
    };
    // The OIDs: the -db names in order, rps_mini3v.00, .01 and the copy.
    let (other, twin, copy) = (0, 1, 2);
    let database = open(2, "dup");
    let db = database.x_seqdb();
    assert_eq!(
        (0..3)
            .map(|oid| db.included_ordinal(oid))
            .collect::<Vec<_>>(),
        [Some(0), Some(1), None]
    );
    let mut joined = vec![Some(hit_list(&[twin, copy, other]))];
    assert_eq!(
        report_ordinal_ids(db, &mut joined, 1, PROGRAM, true, false).unwrap(),
        None
    );
    assert_eq!(oids(&joined), [1, 1, 0]);
    // A program that shows every hit as its own sequence keeps the copy out of the range as
    // itself, on either side of the cut.
    let mut joined = vec![Some(hit_list(&[twin, copy, other]))];
    assert_eq!(
        report_ordinal_ids(db, &mut joined, 1, PROGRAM, true, true).unwrap(),
        None
    );
    assert_eq!(oids(&joined), [1, db.outside_ordinal(copy).unwrap(), 0]);
    let mut apart = vec![Some(hit_list(&[twin, other, copy]))];
    assert_eq!(
        report_ordinal_ids(db, &mut apart, 1, PROGRAM, true, false)
            .unwrap()
            .map(|dropped| dropped.hsps),
        Some(vec![1])
    );
    assert_eq!(oids(&apart), [1, 0]);
    let database = open(1, "dup");
    let db = database.x_seqdb();
    let mut unfound = vec![Some(hit_list(&[twin, copy, other]))];
    let error = report_ordinal_ids(db, &mut unfound, 1, PROGRAM, true, false).unwrap_err();
    assert!(
        error.to_string().contains(&format!(
            "a hit of the profile of OID {twin} outside the RPS-BLAST database's alias files' FIRST_OID, LAST_OID and OIDLIST (NCBI BLAST+ 2.17.0's report does not find it"
        )),
        "{error}"
    );
    drop(database);
    // Review C of D1a-4 (SF2 d, N4): where the included profile of the Seq-id is another
    // record (another title: `duph`) or holds other letters (`dupl`), NCBI shows that
    // profile's names or letters with the HSPs of the one out of the range: LOSAT's refusal
    // (`Found::Other`), not the copy's rows.
    for (copy_dir, file, at, byte) in [
        ("dupl", "rps_mini3v.01.psq", 1, 0x0a),
        ("duph", "rps_mini3v.01.phr", 0x0f, b'R'),
    ] {
        std::fs::create_dir_all(dir.join(copy_dir)).unwrap();
        for entry in std::fs::read_dir(dir.join("dup")).unwrap() {
            let name = entry.unwrap().file_name();
            std::fs::copy(dir.join("dup").join(&name), dir.join(copy_dir).join(&name)).unwrap();
        }
        let path = dir.join(copy_dir).join(file);
        let mut bytes = std::fs::read(&path).unwrap();
        assert_ne!(bytes[at], byte, "{copy_dir}");
        bytes[at] = byte;
        std::fs::write(&path, bytes).unwrap();
        let database = open(2, copy_dir);
        let db = database.x_seqdb();
        let mut found_other = vec![Some(hit_list(&[twin, copy, other]))];
        let error = report_ordinal_ids(db, &mut found_other, 1, PROGRAM, true, false).unwrap_err();
        assert!(
            error.to_string().contains(&format!(
                "a hit of the profile of OID {copy} outside the RPS-BLAST database's alias files' FIRST_OID, LAST_OID and OIDLIST, whose Seq-id NCBI BLAST+ 2.17.0's report finds in another record or other letters (the profile of OID {twin})"
            )),
            "{copy_dir}: {error}"
        );
        // A program that shows every hit as its own sequence keeps the second as itself: its
        // list is there for the archive (how the cut counts the two: the test below).
        let mut two = vec![Some(hit_list(&[twin, copy, other]))];
        assert_eq!(
            report_ordinal_ids(db, &mut two, 1, PROGRAM, true, true).unwrap(),
            None,
            "{copy_dir}"
        );
        let outside = db.outside_ordinal(copy).unwrap();
        assert_eq!(oids(&two), [1, outside, 0], "{copy_dir}");
    }
    let _ = std::fs::remove_dir_all(dir);
}

// PD-LOSAT-NCBI-DEFECTS #2709, section 11, and #2788: in a program that shows every hit as its
// own sequence, following profiles of one Seq-id count as one subject for the cut only where they
// are copies of one record (`formatter_kept`, `are_copies`). The cut decides there about a profile
// of bare volumes whose definition lines the alias files remove: `-db "rps_mini3v.00
// rps_mini3v.01 mb"`, where `mb` is a second rps_mini3v.01 (gnl|CDD|102) under `MEMB_BIT 1`, which
// no line of it has. With the cut at 1, after the first gnl|CDD|102, it is past the cut with other
// letters (its list leaves, its HSP counted) and reported as a copy (LOSAT's refusal).
#[test]
fn the_cut_counts_following_profiles_of_one_seq_id_as_one_where_they_are_copies() {
    let (dir, _) = rps_database("rps_mini3v", &[], "cutcopies");
    std::fs::create_dir_all(dir.join("dup")).unwrap();
    for entry in std::fs::read_dir(&dir).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        if name.starts_with("rps_mini3v.01.") {
            std::fs::copy(dir.join(&name), dir.join("dup").join(&name)).unwrap();
        }
    }
    std::fs::write(
        dir.join("dup/mb.pal"),
        "TITLE t\nDBLIST rps_mini3v.01\nMEMB_BIT 1\n",
    )
    .unwrap();
    let list_of = |oid: u32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![hsp(1, 10, (1, 9), (1, 9))],
        best_evalue: 0.0,
    };
    // The OIDs, in the order of the volumes' names, not of `-db`: rps_mini3v.00, the profile of
    // `mb`, rps_mini3v.01.
    let (other, bare, twin) = (0, 1, 2);
    let report = || {
        let names = ["rps_mini3v.00", "rps_mini3v.01", "dup/mb"];
        let database = BlastxDatabase::open(
            names
                .map(|name| dir.join(name).display().to_string())
                .join(" "),
            &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        )
        .unwrap();
        let db = database.x_seqdb();
        assert_eq!(
            [other, bare, twin].map(|oid| db.erases_a_line_of_oid(oid).unwrap()),
            [false, true, false]
        );
        let mut lists = vec![Some(BlastpHitList {
            hsplist_count: 3,
            hsplist_max: 3,
            worst_evalue: 0.0,
            low_score: 0,
            heapified: false,
            hsplist_array: vec![list_of(twin), list_of(bare), list_of(other)],
            hsplist_current: 0,
            num_hits: 0,
        })];
        report_ordinal_ids(db, &mut lists, 1, PROGRAM, true, true).map(|unlisted| {
            let list = lists[0].as_ref().unwrap();
            let oids = list.hsplist_array.iter().map(|list| db.oid(list.oid).get());
            (unlisted.map(|left| left.hsps), oids.collect::<Vec<_>>())
        })
    };
    let error = report().unwrap_err().to_string();
    assert!(
        error.contains(&format!(
            "a hit of the profile of OID {bare} whose definition lines"
        )),
        "{error}"
    );
    let letters = dir.join("dup/rps_mini3v.01.psq");
    let mut bytes = std::fs::read(&letters).unwrap();
    assert_ne!(bytes[1], 0x0a);
    bytes[1] = 0x0a;
    std::fs::write(&letters, bytes).unwrap();
    assert_eq!(report().unwrap(), (Some(vec![1]), vec![twin, other]));
    let _ = std::fs::remove_dir_all(dir);
}

// Line DBID pig-rps-range: a reported profile that the alias files' range (`dpig_r23`:
// `FIRST_OID 2`, `LAST_OID 3`) or OID list (`dpig_ol`: OIDs 1 and 2) leaves out, whose Seq-align
// id `gnl|PIG|abc` NCBI's lookup throws on (`CObject_id::GetId`), is kept as an included profile
// whose id throws (NCBI's reports: `Unknown`, as over `dpig` itself): under the ordinal id past
// the included ones (`SeqDb::outside_ordinal`), which every read by ordinal id maps back to its
// OID; an ordinal id past the included ones that names an included OID, or none, reads nothing.
#[test]
fn a_profile_out_of_the_range_whose_id_lookup_throws_is_kept_by_its_oid() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dlz");
    for alias in ["dpig_r23", "dpig_ol"] {
        let db = crate::seqdb::SeqDb::open(
            fixtures.join(alias).to_str().unwrap(),
            crate::seqdb::SeqType::Protein,
        )
        .unwrap();
        assert_eq!(
            (0..3)
                .map(|oid| db.included_ordinal(oid))
                .collect::<Vec<_>>(),
            [None, Some(0), Some(1)],
            "{alias}"
        );
        assert_eq!(db.outside_ordinal(0), Some(2), "{alias}");
        let mut lists = vec![Some(BlastpHitList {
            hsplist_count: 1,
            hsplist_max: 1,
            worst_evalue: 0.0,
            low_score: 0,
            heapified: false,
            hsplist_array: vec![BlastpHspList {
                oid: 0,
                query_index: 0,
                hsps: vec![hsp(1, 10, (1, 9), (1, 9))],
                best_evalue: 0.0,
            }],
            hsplist_current: 0,
            num_hits: 0,
        })];
        assert_eq!(
            report_ordinal_ids(&db, &mut lists, 1, PROGRAM, false, false).unwrap(),
            None,
            "{alias}"
        );
        assert_eq!(
            lists[0]
                .as_ref()
                .unwrap()
                .hsplist_array
                .iter()
                .map(|list| list.oid)
                .collect::<Vec<_>>(),
            [2],
            "{alias}"
        );
        assert_eq!(db.oid(2).get(), 0, "{alias}");
        assert_eq!(
            db.read_header(2).unwrap(),
            db.read_header_of_oid(0).unwrap(),
            "{alias}"
        );
        for ordinal in [3, 4, 5] {
            assert!(db.read_header(ordinal).is_err(), "{alias} {ordinal}");
        }
    }
}

// Review 1 of line DBID pig-rps-range, S2: past the formatter's cut, a profile that the alias
// files' range leaves out keeps its list where its Seq-align id's lookup throws on the id
// (`dmx2_f3`, `FIRST_OID 3`: OID 1, `gnl|PIG|abc`, under the ordinal id past the included ones),
// which NCBI's prefetch meets as an included one (its warning); one whose lookup does not throw
// (OID 0, `lcl|one`) leaves it, its HSPs counted (`Unlisted`).
#[test]
fn a_profile_out_of_the_range_past_the_cut_keeps_its_list_where_its_id_lookup_throws() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dlz");
    let db = crate::seqdb::SeqDb::open(
        fixtures.join("dmx2_f3").to_str().unwrap(),
        crate::seqdb::SeqType::Protein,
    )
    .unwrap();
    let list_of = |oid: u32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![hsp(1, 10, (1, 9), (1, 9))],
        best_evalue: 0.0,
    };
    let mut lists = vec![Some(BlastpHitList {
        hsplist_count: 3,
        hsplist_max: 3,
        worst_evalue: 0.0,
        low_score: 0,
        heapified: false,
        hsplist_array: vec![list_of(2), list_of(0), list_of(1)],
        hsplist_current: 0,
        num_hits: 0,
    })];
    let unlisted = report_ordinal_ids(&db, &mut lists, 1, PROGRAM, false, false)
        .unwrap()
        .unwrap();
    assert_eq!(unlisted.hsps, [1]);
    assert!(!unlisted.subject_row_throws);
    let list = lists[0].as_ref().unwrap();
    assert_eq!(list.hsplist_count, 2);
    assert_eq!(
        list.hsplist_array
            .iter()
            .map(|list| (list.oid, list.hsps[0].s_idx))
            .collect::<Vec<_>>(),
        [(0, 0), (2, 2)]
    );
    assert_eq!(db.outside_ordinal(1), Some(2));
    assert_eq!(db.oid(2).get(), 1);
}

// S1 of the review of PS12s: in a batch, a query's refusal of its cutoffs comes before an
// earlier query's search error (base's and NCBI's order, blast_engine.c:1372-1374). `w45`'s
// traceback reads the consensus letters, whose file is missing (NCBI's error); `p_tgg`'s frames
// have a Lambda whose ungapped X-drop of 9e6 bits leaves 32 bits (LOSAT's refusal).
#[test]
fn a_batchs_cutoff_refusal_comes_before_an_earlier_querys_search_error() {
    let (dir, database) = rps_database("rps_mini", &[".psq"], "s1");
    let mut search = TranslatedRpsSearch {
        search: RpsSearch::default(),
        ungapped: false,
        several_volumes: false,
        strategy_db_length: None,
        units: None,
        strategy: false,
    };
    search.search.x_drop_ungapped_bits = Some(9e6);
    let repeat = b"TGGTGTTGC".repeat(20);
    let both = [hit_record(), record("p_tgg", &repeat)];
    let outcome = window_errors(&search, &database, &[&both]);
    assert!(
        matches!(&outcome[0], Some(Err(error)) if error.contains("an -xdrop_ungap of 9000000.0 bits")),
        "{outcome:?}"
    );
    // In batches of their own the hit record's batch fails first, with NCBI's error.
    let hit = [hit_record()];
    let tgg = [record("p_tgg", &repeat)];
    let outcome = window_errors(&search, &database, &[&hit, &tgg]);
    assert!(
        matches!(&outcome[0], Some(Err(error)) if error.contains("rps_mini.psq")),
        "{outcome:?}"
    );
    assert!(outcome[1].is_none(), "{outcome:?}");
    let _ = std::fs::remove_dir_all(dir);
}

// blast_results.cpp:82-104 (cited at `footer_gapped_k`): only the first query's footer reads
// `kbp_gap[0]`, which the batch's last redo wrote (the highest profile: the stream reads the
// lists by ordinal id), and only where frame +1 is valid.
#[test]
fn only_the_first_footer_shows_the_redos_k() {
    let marks = [Some(2), None, Some(0)];
    let karlin_k = [0.1, 0.2, 0.3];
    let k = footer_gapped_k(&marks, &karlin_k, 0.041, true);
    assert_eq!(k, [1.2 * 0.3, 0.041, 0.041]);
    assert_eq!(footer_gapped_k(&marks, &karlin_k, 0.041, false), [0.041; 3]);
    assert_eq!(
        footer_gapped_k(&[None, None], &karlin_k, 0.041, true),
        [0.041; 2]
    );
}

// A window opens each volume's files anew: a file that changed since the window before is read
// and checked again (`RpsVolumeSetup::open`; `reopen` would search on with what is kept). Another
// scoring of the first or the last volume is refused, which the run took before its first window;
// a volume between them is searched with its new one.
#[test]
fn a_file_changed_between_two_windows_of_a_run_is_checked_again() {
    for (name, volume, searched) in [
        ("rps_mini", "rps_mini", false),
        ("rps_mini3v", "rps_mini3v.00", false),
        ("rps_mini3v", "rps_mini3v.01", true),
        ("rps_mini3v", "rps_mini3v.02", false),
    ] {
        let (dir, database) = rps_database(name, &[], &format!("win_{volume}"));
        let search = TranslatedRpsSearch {
            search: RpsSearch::default(),
            ungapped: false,
            several_volumes: name != volume,
            strategy_db_length: None,
            units: None,
            strategy: false,
        };
        let hit = [hit_record()];
        let mut setup = RpsVolumeSetup::new(PROGRAM);
        for _ in 0..2 {
            let outcome = next_window_errors(&search, &database, &[&hit], &mut setup);
            assert!(matches!(outcome[0], Some(Ok(()))), "{volume}: {outcome:?}");
        }
        let aux = dir.join(format!("{volume}.aux"));
        let text = std::fs::read_to_string(&aux).unwrap();
        let values = text.strip_prefix("BLOSUM62\n11\n1\n").unwrap();
        // The set-up reads a file again where its times differ.
        std::thread::sleep(std::time::Duration::from_millis(40));
        std::fs::write(&aux, format!("BLOSUM45\n14\n2\n{values}")).unwrap();
        let outcome = next_window_errors(&search, &database, &[&hit], &mut setup);
        let expected = match &outcome[0] {
            Some(Ok(())) => searched,
            Some(Err(error)) => !searched && error.contains("or changes during the run"),
            None => false,
        };
        assert!(expected, "{volume}: {outcome:?}");
        let _ = std::fs::remove_dir_all(dir);
    }
}
