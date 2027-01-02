use super::*;

// C11 6.3.1.4: a double converts to `int` truncated toward zero when the truncated value is
// representable; otherwise (and for NaN) the behaviour is undefined, which `int4_of` refuses.
#[test]
fn int4_conversions_truncate_toward_zero_inside_32_bits_only() {
    assert_eq!(int4_of(2_147_483_647.9), Some(i32::MAX));
    assert_eq!(int4_of(2_147_483_648.0), None);
    assert_eq!(int4_of(-2_147_483_648.9), Some(i32::MIN));
    assert_eq!(int4_of(-2_147_483_649.0), None);
    assert_eq!(int4_of(-0.9), Some(0));
    assert_eq!(int4_of(-2.596), Some(-2));
    assert_eq!(int4_of(64.9), Some(64));
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e300, -1e300] {
        assert_eq!(int4_of(value), None, "{value}");
    }
}

// blast_parameters.c:216-221: `scale_factor` times the ceiling of `x_dropoff` times `LN2` over
// `Lambda`, converted to `Int4`: the ceiling before the scale, one conversion of the product.
#[test]
fn the_ungapped_x_drop_is_the_ceiling_times_the_scale() {
    let lambda = 0.3176;
    // 7 bits: ceil(15.28) = 16 raw, 1,600 at scale 100.
    assert_eq!(ungapped_x_dropoff(7.0, lambda, 1.0), Some(16));
    assert_eq!(ungapped_x_dropoff(7.0, lambda, 100.0), Some(1600));
    // A tiny X-drop is still one raw unit.
    assert_eq!(ungapped_x_dropoff(1e-300, lambda, 200.0), Some(200));
    // ceil(x) * scale just inside and just outside 32 bits.
    let bits_for = |raw: f64| raw * lambda / std::f64::consts::LN_2;
    assert_eq!(
        ungapped_x_dropoff(bits_for(21_474_836.0) - 1e-6, lambda, 100.0),
        Some(2_147_483_600)
    );
    assert_eq!(
        ungapped_x_dropoff(bits_for(21_474_837.0), lambda, 100.0),
        None
    );
    assert_eq!(ungapped_x_dropoff(1e300, lambda, 1.0), None);
}

/// An `RpsRun` of no query with the given X-drops in bits, BLOSUM62 11/1's gapped block and
/// no composition-based statistics.
fn x_drop_run<'a>(
    gumbel: &'a BlastGumbelBlk,
    options: &'a RpsSearch,
    gapped_bits: f64,
    final_bits: f64,
) -> RpsRun<'a> {
    RpsRun {
        queries: Vec::new(),
        batches: &[],
        matrix: crate::config::ScoringMatrix::Blosum62,
        gapped: KarlinParams {
            lambda: 0.267,
            k: 0.041,
            h: 0.14,
            alpha: 1.9,
            beta: -30.0,
        },
        gumbel: Some(gumbel),
        cutoff_subject_length: 0,
        eff_lengths: (0, 0),
        evalue: 10.0,
        prelim_evalue: 10.0,
        cbs: 0,
        sbp: None,
        hitlist_size: 500,
        prelim_hitlist_size: 500,
        window: 40,
        // rps_mini's rows: 190 + 180 + 190 letters and 3 sentinel rows.
        concat_length: 563,
        sorts_results: true,
        prelim_spaces: None,
        x_drop_ungapped_bits: 7.0,
        x_drop_gapped_bits: gapped_bits,
        x_drop_final_bits: final_bits,
        gap_trigger_bits: 22.0,
        options,
        program: "RPSBLAST",
    }
}

/// A valid query of `len` letters (between two sentinels) with BLOSUM62's ungapped block.
fn cutoff_query(letters: &[u8], search_space: i64) -> RpsQuery<'_> {
    let kbp = KarlinParams {
        lambda: 0.3176,
        k: 0.134,
        h: 0.4012,
        alpha: 0.0,
        beta: 0.0,
    };
    RpsQuery {
        frames: vec![RpsFrame {
            frame: 0,
            aa_seq: letters,
            aa_seq_nomask: None,
            valid: true,
            kbp_std: kbp,
            search_space,
            first_query_length: letters.len() - 2,
        }],
        batch_kbp: kbp,
        segs: &[],
    }
}

// blast_parameters.c:922-945 and 978-990 (cited at `RpsCutoffs`): with the Gumbel block the
// hit cutoff is `BLAST_SpougeEtoS` of the preliminary e-value, without it
// `BLAST_Cutoffs` of `kbp_gap` and `eff_searchsp`, both times the scale (100 here).
#[test]
fn the_hit_cutoff_reads_the_gumbel_block_or_the_search_space_at_the_scale() {
    use crate::config::ProteinScoringSpec;
    let letters = vec![1u8; 302];
    let options = RpsSearch::default();
    let gumbel =
        crate::stats::lookup_protein_gumbel_params(&ProteinScoringSpec::default(), 3_234_567)
            .unwrap();
    let mut run = x_drop_run(&gumbel, &options, 15.0, 25.0);
    run.cutoff_subject_length = 250;
    let query = cutoff_query(&letters, 1_000_000);
    let with_block = run
        .cutoffs(
            &query.frames[0],
            query.frames[0].search_space,
            1,
            100.0,
            None,
        )
        .unwrap();
    assert_eq!(
        with_block.hit_cutoff,
        crate::stats::blast_spouge_etos(10.0, &run.gapped, &gumbel, 300, 250) * 100
    );
    // Without the block: ceil(ln(K * searchsp / E) / Lambda) = ceil(ln(4100) / 0.267) = 32.
    run.gumbel = None;
    let without = run
        .cutoffs(
            &query.frames[0],
            query.frames[0].search_space,
            1,
            100.0,
            None,
        )
        .unwrap();
    assert_eq!(without.hit_cutoff, 3_200);
    // The search space is the query's, not a constant.
    let other = cutoff_query(&letters, 1_000_000_000);
    assert_eq!(
        run.cutoffs(
            &other.frames[0],
            other.frames[0].search_space,
            1,
            100.0,
            None
        )
        .unwrap()
        .hit_cutoff,
        5_800
    );
    // The word cutoff is the gap trigger, at most the hit cutoff (blast_parameters.c:370).
    assert!(without.word_cutoff <= without.hit_cutoff);
    // The preliminary e-value is `-evalue` as given (the stretch is the caller's).
    run.prelim_evalue = 1e300;
    assert_eq!(
        run.cutoffs(
            &query.frames[0],
            query.frames[0].search_space,
            1,
            100.0,
            None
        )
        .unwrap()
        .hit_cutoff,
        100
    );
}

// blast_parameters.c:949-990 and 371-373 (cited at `RpsCutoffs`): the cutoff with sum statistics
// lowers the hit cutoff (`cutoff_score`) to the smaller of the two before the scale, and never
// raises it; the word cutoff reads `cutoff_score_max`, the e-value's (line RL4 item
// rps-later-batch-search-refusal-reports, fix round 2, N1).
#[test]
fn the_sum_statistics_cutoff_lowers_the_hit_cutoff_but_not_the_word_cutoff() {
    let letters = vec![1u8; 302];
    let options = RpsSearch::default();
    let gumbel = crate::stats::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        3_234_567,
    )
    .unwrap();
    let mut run = x_drop_run(&gumbel, &options, 15.0, 25.0);
    run.gumbel = None;
    // At -evalue 1e-200 the e-value's hit cutoff is far above the word cutoff (the gap
    // trigger's, 22 bits); a sum statistics' cutoff of 20 lowers the hit cutoff to 2,000 and
    // leaves the word cutoff, now above it.
    run.prelim_evalue = 1e-200;
    let query = cutoff_query(&letters, 1_000_000);
    let space = query.frames[0].search_space;
    let plain = run
        .cutoffs(&query.frames[0], space, 1, 100.0, None)
        .unwrap();
    assert!(plain.hit_cutoff > 2_000, "{}", plain.hit_cutoff);
    let lowered = run
        .cutoffs(&query.frames[0], space, 1, 100.0, Some(20))
        .unwrap();
    assert_eq!(lowered.hit_cutoff, 2_000);
    assert_eq!(lowered.word_cutoff, plain.word_cutoff);
    assert!(lowered.word_cutoff > lowered.hit_cutoff);
    assert_eq!(lowered.x_dropoff, plain.x_dropoff);
    // A sum statistics' cutoff above the e-value's keeps the e-value's.
    let kept = run
        .cutoffs(&query.frames[0], space, 1, 100.0, Some(i32::MAX))
        .unwrap();
    assert_eq!(kept.hit_cutoff, plain.hit_cutoff);
    assert_eq!(kept.word_cutoff, plain.word_cutoff);
}

// blast_setup_cxx.cpp:72-77 (cited at `concatenated_length`): each context starts one sentinel
// after the previous one, an empty context taking no byte.
#[test]
fn the_concatenated_length_skips_the_sentinel_after_an_empty_context() {
    let frame = |letters: &'static [u8]| RpsFrame {
        frame: 0,
        aa_seq: letters,
        aa_seq_nomask: None,
        valid: true,
        kbp_std: KarlinParams {
            lambda: 0.3176,
            k: 0.134,
            h: 0.4012,
            alpha: 0.0,
            beta: 0.0,
        },
        search_space: 0,
        first_query_length: 0,
    };
    let lengths = |frames: &[RpsFrame<'_>]| concatenated_length(frames);
    let sentinels: &[u8] = &[0, 0];
    let five: &[u8] = &[0, 1, 1, 1, 1, 1, 0];
    let seven: &[u8] = &[0, 1, 1, 1, 1, 1, 1, 1, 0];
    assert_eq!(lengths(&[]), 0);
    assert_eq!(lengths(&[frame(five)]), 5);
    assert_eq!(lengths(&[frame(five), frame(seven)]), 13);
    assert_eq!(lengths(&[frame(sentinels), frame(five)]), 5);
    assert_eq!(
        lengths(&[
            frame(five),
            frame(sentinels),
            frame(sentinels),
            frame(seven)
        ]),
        13
    );
    assert_eq!(lengths(&[frame(five), frame(sentinels)]), 6);
}

// blast_parameters.c:949-977 (cited at `RpsRun::sum_stats_cutoffs`): one `SumStatsCutoffs` per
// query batch, over the batch's concatenated length divided by its number of contexts, stepped
// once per valid context in order; an invalid context's cutoff is `INT4_MAX` (line RL4 item
// rps-later-batch-search-refusal-reports, fix round 2, N1).
#[test]
fn the_sum_statistics_cutoffs_are_per_query_batch() {
    use crate::stats::cutoffs::SumStatsCutoffs;
    let gumbel = crate::stats::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let options = RpsSearch::default();
    let eighty = vec![1u8; 82];
    let four = vec![1u8; 6];
    let queries = || {
        let mut queries = vec![
            cutoff_query(&eighty, 1_000_000),
            cutoff_query(&four, 1_000_000),
            cutoff_query(&eighty, 1_000_000),
        ];
        queries[0].frames[0].valid = false;
        queries
    };
    let decay = crate::core::link_hsps::BLAST_GAP_DECAY_RATE_GAPPED;
    for subject_length in [180, 3, 10_000] {
        let gapped = x_drop_run(&gumbel, &options, 15.0, 25.0).gapped;
        let cutoffs = |batches: &[usize]| {
            RpsRun {
                queries: queries(),
                batches,
                cutoff_subject_length: subject_length,
                ..x_drop_run(&gumbel, &options, 15.0, 25.0)
            }
            .sum_stats_cutoffs()
        };
        // One batch: 80 + 1 + 4 + 1 + 80 = 166 letters over 3 contexts, 55.
        let mut one = SumStatsCutoffs::new(55, subject_length, decay);
        let first = one.next_valid_context(&gapped);
        let second = one.next_valid_context(&gapped);
        assert_eq!(cutoffs(&[3]), [[i32::MAX], [first], [second]]);
        // Two batches: the invalid query alone (80), then 4 + 1 + 80 = 85 letters over 2, 42.
        let mut two = SumStatsCutoffs::new(42, subject_length, decay);
        let first = two.next_valid_context(&gapped);
        let second = two.next_valid_context(&gapped);
        assert_eq!(cutoffs(&[1, 2]), [[i32::MAX], [first], [second]]);
    }
}

// blast_parameters.c:949-977 (cited at `RpsRun::sum_stats_cutoffs`): rpstblastn's six frames per
// query, an empty frame (two sentinels, no Karlin block) among them, which counts among the
// batch's contexts, takes no byte of its concatenated length and steps no cutoff; the cutoffs by
// query and frame, as the search reads them (`cutoffs[q_idx][context]`). The subject length
// without the Gumbel block is the unit's total over its count (`RpsUnit::setup_subject_length`),
// not its shortest length (line RL4 item rps-later-batch-search-refusal-reports, fix round 3, N7).
#[test]
fn the_sum_statistics_cutoffs_of_six_frames_are_by_query_and_frame() {
    use crate::stats::cutoffs::SumStatsCutoffs;
    let gumbel = crate::stats::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let options = RpsSearch::default();
    let unit = crate::algorithm::rps_search::volumes::RpsUnit {
        total: 563,
        setup_total: 563,
        setup_count: 3,
        request_count: 3,
        min_length: 10,
        engine_size: 563,
        sorts_results: true,
    };
    let subject_length = unit.setup_subject_length(false).unwrap();
    assert_eq!(subject_length, 187);
    let (thirty, twenty_nine, ten, empty) =
        (vec![1u8; 32], vec![1u8; 31], vec![1u8; 12], vec![0u8; 2]);
    fn six(lengths: [&[u8]; 6]) -> RpsQuery<'_> {
        let mut query = cutoff_query(lengths[0], 1_000_000);
        let first = query.frames[0];
        query.frames = (0..6)
            .map(|context| RpsFrame {
                frame: [1, 2, 3, -1, -2, -3][context],
                aa_seq: lengths[context],
                valid: lengths[context].len() > 2,
                ..first
            })
            .collect();
        query
    }
    let queries = || {
        vec![
            six([
                &thirty,
                &thirty,
                &empty,
                &twenty_nine,
                &twenty_nine,
                &twenty_nine,
            ]),
            six([&ten; 6]),
        ]
    };
    let decay = crate::core::link_hsps::BLAST_GAP_DECAY_RATE_GAPPED;
    let gapped = x_drop_run(&gumbel, &options, 15.0, 25.0).gapped;
    let cutoffs = |batches: &[usize], subject_length: i32| {
        RpsRun {
            queries: queries(),
            batches,
            gumbel: None,
            cutoff_subject_length: subject_length,
            ..x_drop_run(&gumbel, &options, 15.0, 25.0)
        }
        .sum_stats_cutoffs()
    };
    // The expected cutoffs of each query and frame: the valid frames step `SumStatsCutoffs` of
    // each batch in order.
    let expected = |batches: &[(i32, usize)], subject_length: i32| {
        let valid = [[true, true, false, true, true, true], [true; 6]];
        let mut by_query = Vec::new();
        let mut query = 0;
        for &(avg_qlen, count) in batches {
            let mut steps = SumStatsCutoffs::new(avg_qlen, subject_length, decay);
            for _ in 0..count {
                by_query.push(
                    valid[query]
                        .iter()
                        .map(|&valid| match valid {
                            true => steps.next_valid_context(&gapped),
                            false => i32::MAX,
                        })
                        .collect::<Vec<_>>(),
                );
                query += 1;
            }
        }
        by_query
    };
    // One batch: 30 + 1 + 30 + 1 + 29 + 1 + 29 + 1 + 29 + 1 + 10 x 6 + 5 = 217 letters over 12
    // contexts, 18.
    let one = cutoffs(&[2], subject_length);
    assert_eq!(one, expected(&[(18, 2)], subject_length));
    assert_eq!(one[0][2], i32::MAX);
    // Two batches: 30 + 1 + 30 + 1 + 29 + 1 + 29 + 1 + 29 = 151 over 6, 25; 65 over 6, 10.
    let two = cutoffs(&[1, 1], subject_length);
    assert_eq!(two, expected(&[(25, 1), (10, 1)], subject_length));
    // The batches' averages give both queries other cutoffs (19 in one batch; 21 and 17 in two:
    // ceil(ln(0.041 x 18 x 187 / 0.9) / 0.267), and 25 and 10 in place of 18), and the shortest
    // length others again (6: 10 x 10 in place of 18 x 187).
    assert_eq!(
        (one[0][0], one[1][0], two[0][0], two[1][0]),
        (19, 19, 21, 17)
    );
    assert_ne!(one[0], two[0]);
    assert_ne!(one[1], two[1]);
    assert_eq!(cutoffs(&[2], unit.min_length)[0][0], 6);
}

// blast_parameters.c:455-469 (cited at `RpsRun::gapped_x_drops`): each X-drop truncated
// toward zero, the final one the larger of its own and the preliminary one (compared as
// doubles), both times the scale above 1; the values NCBI's probes give (DESIGN_ps11c §2).
#[test]
fn gapped_x_drops_are_ncbis_conversions_at_the_scale() {
    let gumbel = BlastGumbelBlk {
        lambda: 0.267,
        c: 0.0,
        g: 0.0,
        a: 0.0,
        alpha: 0.0,
        sigma: 0.0,
        a_un: 0.0,
        alpha_un: 0.0,
        b: 0.0,
        beta: 0.0,
        tau: 0.0,
        db_length: 0,
    };
    // The X-drops as given on the command line (the refusals name them).
    let given = |gapped: f64, last: f64| RpsSearch {
        x_drop_gapped_bits: Some(gapped),
        x_drop_final_bits: Some(last),
        ..RpsSearch::default()
    };
    // BLOSUM62 11/1 at the scale.
    let drops = |gapped: f64, last: f64, scale: f64| {
        let options = given(gapped, last);
        x_drop_run(&gumbel, &options, gapped, last)
            .gapped_x_drops(0.267, scale, 11 * scale as i32, scale as i32)
            .map_err(|error| error.to_string())
    };
    // The defaults: 15 bits = 38 raw, 25 bits = 64 raw.
    assert_eq!(drops(15.0, 25.0, 1.0), Ok((38, 64)));
    assert_eq!(drops(15.0, 25.0, 100.0), Ok((3800, 6400)));
    // 0 and negative gapped X-drops are kept as they are (the kernels raise them).
    assert_eq!(drops(0.0, 25.0, 1.0), Ok((0, 64)));
    assert_eq!(drops(-1.0, -1.0, 100.0), Ok((-200, -200)));
    assert_eq!(drops(-1.0, 25.0, 100.0), Ok((-200, 6400)));
    // The final X-drop is at least the preliminary one: 40 and 10 bits give 103 and 103.
    assert_eq!(drops(40.0, 10.0, 1.0), Ok((103, 103)));
    // A final X-drop far below 32 bits takes the preliminary one: no undefined conversion.
    assert_eq!(drops(15.0, -1e300, 100.0), Ok((3800, 3800)));
    for (gapped, last, scale, option) in [
        (1e300, 25.0, 1.0, "-xdrop_gap of 1e300 bits"),
        (-1e300, 25.0, 1.0, "-xdrop_gap of -1e300 bits"),
        (15.0, 1e300, 1.0, "-xdrop_gap_final of 1e300 bits"),
        // 1e7 bits = 25,960,568 raw: inside 32 bits at scale 1, outside at scale 100.
        (1e7, 25.0, 100.0, "-xdrop_gap of 10000000.0 bits"),
        (15.0, 1e7, 100.0, "-xdrop_gap_final of 10000000.0 bits"),
    ] {
        let error = drops(gapped, last, scale).unwrap_err();
        assert!(
            error.contains(option) && error.contains(&format!("scale {scale}")),
            "{error}"
        );
    }
    assert_eq!(drops(1e7, 1e7, 1.0), Ok((25_960_568, 25_960_568)));
    // The kernels' window: 4.1e8 bits = 1,064,383,310 raw, below 2^30 - 103 over a gap
    // extension of 1; 4.2e8 bits = 1,090,343,879 raw, above it: refused for the preliminary
    // X-drop, and for the final one where the CBS 0 traceback runs (this run, no redo). At
    // scale 2 the product with the scale already leaves 32 bits.
    assert!(drops(4.1e8, 25.0, 1.0).is_ok());
    assert!(drops(15.0, 4.1e8, 1.0).is_ok());
    for scale in [1.0, 2.0] {
        let error = drops(4.2e8, 25.0, scale).unwrap_err();
        assert!(error.contains("-xdrop_gap of 420000000.0 bits"), "{error}");
        let error = drops(15.0, 4.2e8, scale).unwrap_err();
        assert!(
            error.contains("-xdrop_gap_final of 420000000.0 bits"),
            "{error}"
        );
    }
    // NCBI's defaults never leave 32 bits but at an extreme scale, which the refusal names.
    let defaults = RpsSearch::default();
    let error = x_drop_run(&gumbel, &defaults, 15.0, 25.0)
        .gapped_x_drops(0.267, 1e8, 1_100_000_000, 100_000_000)
        .unwrap_err()
        .to_string();
    assert!(
        error.starts_with("a profile database of the scale 100000000 (its scaled gap costs"),
        "{error}"
    );
}

// blast_gapalign.c:426-429, 457-464, 641-644 (cited at `kernel_x_drop_fits`): the X-drop
// raised to the gap costs, over the gap extension, plus 103 is the DP window; twice a window
// of 2^30 leaves `Int4`.
#[test]
fn the_kernels_window_of_an_x_drop_stays_in_32_bits() {
    assert_eq!(
        crate::core::x_drop::KERNEL_X_DROP_QUOTIENT_LIMIT,
        1_073_741_721
    );
    assert!(kernel_x_drop_fits(1_073_741_720, 11, 1));
    assert!(!kernel_x_drop_fits(1_073_741_721, 11, 1));
    // Scale 2: the quotient truncates.
    assert!(kernel_x_drop_fits(2_147_483_441, 22, 2));
    assert!(!kernel_x_drop_fits(2_147_483_442, 22, 2));
    // From scale 3 on no `Int4` X-drop reaches it.
    assert!(kernel_x_drop_fits(i32::MAX, 33, 3));
    // An X-drop below the gap costs is raised to them; negative ones too.
    assert!(kernel_x_drop_fits(0, 11, 1));
    assert!(kernel_x_drop_fits(i32::MIN, 11, 1));
}

// blast_traceback.c:1241-1261: with composition-based statistics only the redo runs after
// the preliminary stage, whose gap extension is 32 times the database's: the final X-drop
// then never reaches the kernels' window limit, the preliminary one still does.
#[test]
fn the_final_x_drop_reaches_the_kernels_only_without_the_redo() {
    static FREQ_RATIOS: [[f64; crate::core::blast_util::BLASTAA_SIZE];
        crate::core::blast_util::BLASTAA_SIZE] =
        [[0.0; crate::core::blast_util::BLASTAA_SIZE]; crate::core::blast_util::BLASTAA_SIZE];
    static BACKGROUND: [f64; 20] = [0.05; 20];
    let sbp = crate::core::psi::PsiScoreBlk {
        matrix: [[0; crate::core::blast_util::BLASTAA_SIZE]; crate::core::blast_util::BLASTAA_SIZE],
        ideal_lambda: 0.3176,
        ideal_k: 0.134,
        gap_std_k: 0.041,
        gap_psi: crate::core::psi::KarlinBlk {
            lambda: 0.267,
            k: 0.041,
            h: 0.14,
        },
        freq_ratios: &FREQ_RATIOS,
        bit_scale_factor: 2,
        background: &BACKGROUND,
    };
    let gumbel = BlastGumbelBlk {
        lambda: 0.267,
        c: 0.0,
        g: 0.0,
        a: 0.0,
        alpha: 0.0,
        sigma: 0.0,
        a_un: 0.0,
        alpha_un: 0.0,
        b: 0.0,
        beta: 0.0,
        tau: 0.0,
        db_length: 0,
    };
    let options = RpsSearch {
        x_drop_gapped_bits: Some(15.0),
        x_drop_final_bits: Some(4.2e8),
        ..RpsSearch::default()
    };
    let mut run = x_drop_run(&gumbel, &options, 15.0, 4.2e8);
    run.cbs = 1;
    run.sbp = Some(&sbp);
    // A final X-drop of 4.2e8 bits leaves 32 bits at the redo's Lambda: the redo's check.
    let error = run
        .gapped_x_drops(0.267, 1.0, 11, 1)
        .unwrap_err()
        .to_string();
    assert!(error.contains("an -xdrop_gap_final of"), "{error}");
    // (At the redo's Lambda a final X-drop is about 32 times its raw value, so one above the
    // kernels' window limit is always refused by this conversion.) 1.5e7 bits are
    // 1,246,107,290 at the redo's Lambda: accepted.
    run.x_drop_final_bits = 1.5e7;
    assert!(run.gapped_x_drops(0.267, 1.0, 11, 1).is_ok());
    // The preliminary X-drop is checked at every mode.
    run.x_drop_gapped_bits = 4.2e8;
    let error = run
        .gapped_x_drops(0.267, 1.0, 11, 1)
        .unwrap_err()
        .to_string();
    assert!(error.contains("an -xdrop_gap of"), "{error}");
}

// blast_kappa.c:2381-2383 (cited at `RedoRun::new`): the redo's X-drop at Lambda over the
// scaling factor 32; 25 bits give 2,076 raw, below the scaled final X-drop 6,400 of scale 100.
#[test]
fn the_redo_x_drop_is_the_larger_of_the_bits_at_the_redo_lambda_and_the_final_one() {
    let lambda = 0.267 / SCALING_FACTOR;
    assert_eq!(
        int4_of(RedoRun::x_dropoff_of(25.0, lambda, 6400)),
        Some(6400)
    );
    assert_eq!(int4_of(RedoRun::x_dropoff_of(25.0, lambda, 64)), Some(2076));
    assert_eq!(
        int4_of(RedoRun::x_dropoff_of(-1.0, lambda, -200)),
        Some(-83)
    );
    // 2.5e7 bits = 2,076,845,484 raw: inside; 1e8 bits: outside.
    assert!(int4_of(RedoRun::x_dropoff_of(2.5e7, lambda, 64)).is_some());
    assert_eq!(int4_of(RedoRun::x_dropoff_of(1e8, lambda, 64)), None);
    assert_eq!(int4_of(RedoRun::x_dropoff_of(-1e300, lambda, 64)), Some(64));
}

#[test]
fn the_first_query_of_a_batch_gets_the_k_of_the_highest_mark() {
    let marks = [Some(2), None, Some(5), None, None, Some(1)];
    let karlin_k = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06];
    let k = batch_gapped_k(&[0..3, 3..5, 5..6], &marks, &karlin_k, 0.041, false);
    assert_eq!(k[0], RPS_K_MULT * 0.06);
    assert_eq!(k[1], 0.041);
    assert_eq!(k[2], 0.041);
    assert_eq!(k[3], 0.041);
    assert_eq!(k[5], RPS_K_MULT * 0.02);
    // Read by score (rpsblast with composition-based statistics): the mark of the last query
    // that has one, whatever its ordinal id.
    let marks = [Some(5), None, Some(2), None, None, Some(1)];
    let k = batch_gapped_k(&[0..3, 3..5, 5..6], &marks, &karlin_k, 0.041, true);
    assert_eq!(k[0], RPS_K_MULT * 0.03);
    assert_eq!(k[3], 0.041);
    assert_eq!(k[5], RPS_K_MULT * 0.02);
    let k = batch_gapped_k(&[0..3, 3..5, 5..6], &marks, &karlin_k, 0.041, false);
    assert_eq!(k[0], RPS_K_MULT * 0.06);
}

fn hsp(
    oid: u32,
    e_value: f64,
    q_start: usize,
    q_end: usize,
) -> crate::algorithm::blastp::hsp::BlastpHsp {
    let mut hsp = crate::algorithm::blastp::hsp::BlastpHsp::from_hit(crate::common::Hit {
        identity: 0.0,
        length: q_end - q_start + 1,
        mismatch: 0,
        gapopen: 0,
        q_start,
        q_end,
        s_start: 1,
        s_end: 10,
        e_value,
        bit_score: 10.0,
        num_ident: 0,
        query_frame: 0,
        query_length: 100,
        q_idx: 0,
        s_idx: oid,
        raw_score: 20,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 0,
    });
    hsp.e_value = e_value;
    hsp
}

// tabular.cpp:973-1007 and showalign.cpp:2120-2135 (cited at `formatter_identities`): the
// reports count the identities on the query as read and the profile's `.psq` letters, across the
// gaps of the edit script (after `swap_roles`: Del steps the profile, Ins the query).
#[test]
fn the_reports_identities_count_the_letters_as_read() {
    use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHspList};
    use crate::common::GapEditOp;
    // The `.psq` letters of profiles 0 and 1 (`ProfileLetters::of`).
    let enc = |text: &str| -> Vec<u8> {
        text.bytes()
            .map(crate::utils::matrix::aa_char_to_ncbistdaa)
            .collect()
    };
    let profiles = [enc("AAAAA"), enc("MKTAYWWIAKQ")];
    let profile_letters = |oid: u32| -> anyhow::Result<&[u8]> { Ok(&profiles[oid as usize]) };
    // The query as read (its searched letters could have had X over KTAY, a lower-case run;
    // the traceback's count of 5 below is that of the masked letters).
    let letters = enc("GMKTAYIAKQ");
    // The letters as read between two sentinels (`RpsFrame::aa_seq_nomask`).
    let mut nomask = vec![0u8];
    nomask.extend(&letters);
    nomask.push(0);
    let query = RpsQuery {
        frames: vec![RpsFrame {
            frame: 0,
            aa_seq: &nomask,
            aa_seq_nomask: Some(&nomask),
            valid: true,
            kbp_std: KarlinParams::default(),
            search_space: 0,
            first_query_length: letters.len(),
        }],
        batch_kbp: KarlinParams::default(),
        segs: &[],
    };
    // Query 2..10 against profile 1..11: MKTAY / MKTAY, a gap of WW in the query, IAKQ / IAKQ.
    let mut aligned = hsp(1, 1e-5, 2, 10);
    aligned.s_start = 1;
    aligned.s_end = 11;
    aligned.length = 11;
    aligned.num_ident = 5;
    aligned.mismatch = 4;
    aligned.gap_info = Some(vec![
        GapEditOp::Sub(5),
        GapEditOp::Del(2),
        GapEditOp::Sub(4),
    ]);
    let mut hit_list = BlastpHitList::new(10);
    hit_list.update(BlastpHspList {
        oid: 1,
        query_index: 0,
        hsps: vec![aligned],
        best_evalue: 1e-5,
    });
    formatter_identities(&mut hit_list, &query, profile_letters).unwrap();
    let counted = &hit_list.hsplist_array[0].hsps[0];
    assert_eq!(counted.num_ident, 9);
    assert_eq!(counted.mismatch, 0);
    assert_eq!(counted.identity, 900.0 / 11.0);
    // The engine's count, for the Seq-align.
    assert_eq!(counted.clone().take_replaced_num_ident(), Some(5));
    // An Ins steps the query alone.
    let mut inserted = hsp(1, 1e-5, 1, 6);
    inserted.s_start = 1;
    inserted.s_end = 5;
    inserted.length = 6;
    inserted.num_ident = 3;
    inserted.num_positives = 4;
    inserted.gap_info = Some(vec![GapEditOp::Ins(1), GapEditOp::Sub(5)]);
    // The same alignment in a list that the redo handed back raw: the engine handed it back
    // uncounted (`BlastpHsp::engine_uncounted`), and the counts stay 0 for the reports' recount
    // (blast_kappa.c:3724-3733, cited at `redo1::Kept::hand_back_counts`).
    let mut raw = inserted.clone();
    (raw.num_ident, raw.num_positives, raw.engine_uncounted) = (0, 0, true);
    let mut hit_list = BlastpHitList::new(10);
    hit_list.update(BlastpHspList {
        oid: 1,
        query_index: 0,
        hsps: vec![inserted, raw],
        best_evalue: 1e-5,
    });
    formatter_identities(&mut hit_list, &query, profile_letters).unwrap();
    let hsps = &mut hit_list.hsplist_array[0].hsps;
    assert_eq!(hsps[0].num_ident, 5);
    assert_eq!((hsps[1].num_ident, hsps[1].num_positives), (0, 0));
    assert_eq!(hsps[0].take_replaced_num_ident(), Some(3));
    assert_eq!(hsps[0].take_replaced_num_ident(), None);
    assert_eq!(hsps[1].take_replaced_num_ident(), None);
}

#[test]
fn a_coverage_filter_that_removes_a_best_hsp_reorders_and_cuts_the_volumes_list() {
    // The batch's first query has 100 letters.
    let letters = [0u8; 102];
    let query = RpsQuery {
        frames: vec![RpsFrame {
            frame: 0,
            aa_seq: &letters,
            aa_seq_nomask: None,
            valid: true,
            kbp_std: KarlinParams::default(),
            search_space: 0,
            first_query_length: 100,
        }],
        batch_kbp: KarlinParams::default(),
        segs: &[],
    };
    use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHspList};
    let list = |oid: u32, hsps: Vec<_>, best: f64| BlastpHspList {
        oid,
        query_index: 0,
        hsps,
        best_evalue: best,
    };
    let build = || {
        let mut hit_list = BlastpHitList::new(10);
        // Subject 1: its best HSP covers 10 % of the 100-letter query, its second 80 %.
        hit_list.update(list(
            1,
            vec![hsp(1, 1e-10, 1, 10), hsp(1, 1e-3, 11, 90)],
            1e-10,
        ));
        hit_list.update(list(2, vec![hsp(2, 1e-5, 1, 90)], 1e-5));
        hit_list
    };
    let oids = |hit_list: &BlastpHitList| -> Vec<u32> {
        hit_list.hsplist_array[..hit_list.hsplist_count]
            .iter()
            .map(|list| list.oid)
            .collect()
    };
    let mut hit_list = build();
    hit_list.sort_by_evalue();
    assert_eq!(oids(&hit_list), vec![1, 2]);
    // 50 % coverage drops subject 1's best HSP: its best E-value becomes 1e-3, after 2's.
    let mut hit_list = build();
    finish_volume_list(&mut hit_list, 0, 50.0, &query, 10, true);
    assert_eq!(oids(&hit_list), vec![2, 1]);
    // And the list is cut to the hit list size after the sort.
    let mut hit_list = build();
    finish_volume_list(&mut hit_list, 0, 50.0, &query, 1, true);
    assert_eq!(oids(&hit_list), vec![2]);
    // Without a filter the order is the list's own.
    let mut hit_list = build();
    finish_volume_list(&mut hit_list, 0, 0.0, &query, 10, true);
    assert_eq!(oids(&hit_list), vec![1, 2]);
    // A unit whose total length is 0 or negative keeps the order of the filtered list
    // (blast_traceback.c:1768-1771): subject 1 stays first, then the cut.
    let mut hit_list = build();
    finish_volume_list(&mut hit_list, 0, 50.0, &query, 10, false);
    assert_eq!(oids(&hit_list), vec![1, 2]);
    let mut hit_list = build();
    finish_volume_list(&mut hit_list, 0, 50.0, &query, 1, false);
    assert_eq!(oids(&hit_list), vec![1]);
}

/// The files of the fixture database `rps_mini` (tests/db_search/rps/, three profiles)
/// inflated into a directory of this test, and the database opened.
fn rps_mini(name: &str) -> (std::path::PathBuf, crate::seqdb::SeqDb) {
    rps_mini_without(name, &[])
}

/// `rps_mini` without the files of the extensions `left_out`.
fn rps_mini_without(name: &str, left_out: &[&str]) -> (std::path::PathBuf, crate::seqdb::SeqDb) {
    use std::io::Read;
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/rps");
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-rps-engine-{name}-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for extension in [
        "aux", "loo", "rps", "pin", "psq", "phr", "pdb", "pos", "pot", "ptf", "pto", "freq",
    ] {
        if left_out.contains(&extension) {
            continue;
        }
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(
            std::fs::read(fixtures.join(format!("rps_mini.{extension}.gz")))
                .unwrap()
                .as_slice(),
        )
        .read_to_end(&mut bytes)
        .unwrap();
        std::fs::write(dir.join(format!("rps_mini.{extension}")), bytes).unwrap();
    }
    let db = crate::seqdb::SeqDb::open(
        dir.join("rps_mini").to_str().unwrap(),
        crate::seqdb::SeqType::Protein,
    )
    .unwrap();
    (dir, db)
}

/// NCBIstdaa letters of `text` between two sentinels.
fn encoded(text: &str) -> Vec<u8> {
    const LETTERS: &[u8] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    let mut letters = vec![0u8];
    letters.extend(text.bytes().map(|letter| {
        LETTERS
            .iter()
            .position(|&l| l == letter.to_ascii_uppercase())
            .unwrap_or(21) as u8
    }));
    letters.push(0);
    letters
}

// D2 of PS12s: a volume's search with every valid context of every query a unit of the pool
// (the query finished by the worker that searches its last context) gives each query the
// results of the search one context after another on one worker; a query whose cutoffs are
// refused gets that refusal as its result, the others theirs.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn units_of_contexts_give_the_results_of_the_search_in_order() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    let (dir, db) = rps_mini("units");
    let volumes = RpsVolumeSet::of(&db);
    let volume = &volumes.volumes[0];
    let mut setup = RpsVolumeSetup::new("RPSTBLASTN");
    assert!(setup.check(volume, false).unwrap().is_ok());
    let Ok((files, _)) = setup.reopen(volume, false).unwrap() else {
        panic!("rps_mini opens");
    };
    // The profiles' fragments (tests/db_search/rps/build.sh) as the frames of queries: windows
    // of the WSSV proteins with the profiles' letters, and two queries of other letters.
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let sequences: Vec<String> = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| record.lines().skip(1).collect())
        .collect();
    let windows = [
        (32, 0, 80),
        (32, 60, 190),
        (18, 300, 400),
        (18, 380, 480),
        (4, 1100, 1200),
        (4, 1180, 1290),
        (0, 0, 120),
        (1, 10, 90),
    ];
    let frames: Vec<Vec<u8>> = (0..18)
        .map(|i| {
            let (record, start, end) = windows[i % windows.len()];
            let sequence = &sequences[record];
            encoded(&sequence[start.min(sequence.len())..end.min(sequence.len())])
        })
        .collect();
    let kbp = KarlinParams {
        lambda: 0.3176,
        k: 0.134,
        h: 0.4012,
        alpha: 0.0,
        beta: 0.0,
    };
    let options = RpsSearch::default();
    // BLOSUM62 11/1's Gumbel block (the database's 1,000,000 letters).
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec {
            matrix: crate::config::ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        1_000_000,
    )
    .unwrap();
    // Six queries of six frames (one of them invalid), the second with a Lambda that makes its
    // ungapped X-drop leave 32 bits (refused: NCBI's default X-drop, so the refusal names the
    // database's scale).
    let queries: Vec<RpsQuery<'_>> = (0..6)
        .map(|q| RpsQuery {
            frames: (0..NUM_FRAMES)
                .map(|f| {
                    let aa_seq = &frames[(q * NUM_FRAMES + f) % frames.len()];
                    RpsFrame {
                        frame: [1, 2, 3, -1, -2, -3][f],
                        aa_seq,
                        aa_seq_nomask: None,
                        valid: f != 4,
                        kbp_std: KarlinParams {
                            lambda: if q == 1 { 1e-300 } else { kbp.lambda },
                            ..kbp
                        },
                        search_space: 20_000_000,
                        first_query_length: aa_seq.len() - 2,
                    }
                })
                .collect(),
            batch_kbp: kbp,
            segs: &[],
        })
        .collect();
    let run = RpsRun {
        queries,
        batches: &[6],
        matrix: crate::config::ScoringMatrix::Blosum62,
        gapped: KarlinParams {
            lambda: 0.267,
            k: 0.041,
            h: 0.14,
            alpha: 1.9,
            beta: -30.0,
        },
        gumbel: Some(&gumbel),
        cutoff_subject_length: 180,
        eff_lengths: (0, 0),
        evalue: 10.0,
        prelim_evalue: 10.0,
        cbs: 0,
        sbp: None,
        hitlist_size: 500,
        prelim_hitlist_size: 500,
        window: 40,
        // rps_mini's rows: 190 + 180 + 190 letters and 3 sentinel rows.
        concat_length: 563,
        sorts_results: true,
        prelim_spaces: None,
        x_drop_ungapped_bits: 7.0,
        x_drop_gapped_bits: 15.0,
        x_drop_final_bits: 25.0,
        gap_trigger_bits: 22.0,
        options: &options,
        program: "RPSTBLASTN",
    };
    let consensus = ProfileLetters::new(&setup, volume, 0);
    let shown = |results: RpsVolumeResults| -> Vec<String> {
        results
            .refused
            .into_iter()
            .zip(results.searched)
            .map(|(refusal, result)| match (refusal, result) {
                (Some(refusal), None) => format!("refused: {refusal}"),
                (None, Some(Ok(traced))) => {
                    format!("{:?} {:?}", traced.hit_list, traced.k_mark)
                }
                (None, Some(Err(error))) => format!("failed: {error}"),
                _ => unreachable!("a query is refused or searched"),
            })
            .collect()
    };
    let serial = shown(run.search_volume(
        &files,
        &consensus,
        &crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE),
        &RpsWorkers::new(1),
    ));
    assert_eq!(serial.len(), 6);
    assert!(
        serial[1].starts_with("refused: a profile database of the scale 100"),
        "{}",
        serial[1]
    );
    let with_hits = serial
        .iter()
        .filter(|shown| shown.starts_with("Some(BlastpHitList"))
        .count();
    assert!(with_hits >= 4, "{serial:?}");
    for threads in [2, 4] {
        let workers = RpsWorkers::new(threads);
        let parallel = crate::utils::threading::with_search_pool(threads, "RPSTBLASTN", |pool| {
            // Twice on the same workers: the kept scratch gives the same results.
            let first = shown(run.search_volume(&files, &consensus, pool, &workers));
            let again = shown(run.search_volume(&files, &consensus, pool, &workers));
            assert_eq!(first, again);
            Ok(first)
        })
        .unwrap();
        assert_eq!(parallel, serial, "{threads} threads");
    }
    let _ = std::fs::remove_dir_all(dir);
}

// blast_traceback.c:1210-1235: without composition-based statistics each list whose rescaled PSSM
// exists writes its profile's K, and the stream gives the lists by ordinal id (blast_hspstream.c:196-203),
// so the K of the highest profile stays (`batch_gapped_k`), also where threads share the lists.
// The query holds the letters of rps_mini's three profiles, the highest profile's first.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn the_marked_profile_is_that_of_the_last_list_at_every_thread_count() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let sequences: Vec<String> = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| record.lines().skip(1).collect())
        .collect();
    let letters: String = [(4, 1100, 1290), (32, 0, 190), (18, 300, 480)]
        .iter()
        .map(|&(record, start, end): &(usize, usize, usize)| &sequences[record][start..end])
        .collect();
    let letters = encoded(&letters);
    let options = RpsSearch::default();
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let run = RpsRun {
        queries: vec![cutoff_query(&letters, 20_000_000)],
        batches: &[1],
        cutoff_subject_length: 180,
        ..x_drop_run(&gumbel, &options, 15.0, 25.0)
    };
    let (dir, db) = rps_mini("mark");
    let volumes = RpsVolumeSet::of(&db);
    let volume = &volumes.volumes[0];
    let mut setup = RpsVolumeSetup::new("RPSBLAST");
    assert!(setup.check(volume, false).unwrap().is_ok());
    let Ok((files, _)) = setup.reopen(volume, false).unwrap() else {
        panic!("rps_mini opens");
    };
    let consensus = ProfileLetters::new(&setup, volume, 0);
    for threads in [1, 4] {
        crate::utils::threading::with_search_pool(threads, "RPSBLAST", |pool| {
            let workers = RpsWorkers::new(threads);
            let results = run.search_volume(&files, &consensus, pool, &workers);
            let traced = results.all()?.remove(0);
            let hit_list = traced.hit_list.expect("the query has hits");
            let mut oids: Vec<u32> = hit_list.hsplist_array.iter().map(|list| list.oid).collect();
            oids.sort_unstable();
            assert_eq!(oids, [0, 1, 2], "{threads} threads");
            assert_eq!(traced.k_mark, Some(2), "{threads} threads");
            Ok(())
        })
        .unwrap();
    }
    let _ = std::fs::remove_dir_all(dir);
}

// S1 and N1 of the review of PS12s: a batch's refusal of a query's cutoffs comes before the
// search errors of the batch's earlier queries (NCBI sets the cutoffs of the whole batch before
// its scan, blast_engine.c:1372-1374, cited at `search_volume`). Query 0 has hits, so its traceback reads the
// consensus letters, whose file (.psq) is missing: its search fails; query 1's ungapped X-drop
// leaves 32 bits: refused at its cutoffs.
#[test]
fn a_batchs_cutoff_refusal_comes_before_its_search_errors() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let record: String = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .nth(32)
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    let letters = encoded(&record[..80]);
    let options = RpsSearch::default();
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let queries = || {
        let mut queries = vec![
            cutoff_query(&letters, 20_000_000),
            cutoff_query(&letters, 20_000_000),
        ];
        queries[1].frames[0].kbp_std.lambda = 1e-300;
        queries
    };
    let run = || RpsRun {
        queries: queries(),
        matrix: crate::config::ScoringMatrix::Blosum62,
        gapped: KarlinParams {
            lambda: 0.267,
            ..x_drop_run(&gumbel, &options, 15.0, 25.0).gapped
        },
        cutoff_subject_length: 180,
        ..x_drop_run(&gumbel, &options, 15.0, 25.0)
    };
    let search = |left_out: &[&str]| {
        let (dir, db) = rps_mini_without("cutoffs", left_out);
        let volumes = RpsVolumeSet::of(&db);
        let volume = &volumes.volumes[0];
        let mut setup = RpsVolumeSetup::new("RPSBLAST");
        assert!(setup.check(volume, false).unwrap().is_ok());
        let Ok((files, _)) = setup.reopen(volume, false).unwrap() else {
            panic!("rps_mini opens");
        };
        let consensus = ProfileLetters::new(&setup, volume, 0);
        let results = run().search_volume(
            &files,
            &consensus,
            &crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &RpsWorkers::new(1),
        );
        let _ = std::fs::remove_dir_all(dir);
        results
    };
    let errors = |results: RpsVolumeResults, spans: &[usize]| -> Vec<String> {
        results
            .batches(spans)
            .into_iter()
            .map(|batch| match batch {
                Ok(traced) => format!("{} lists", traced.len()),
                Err(error) => error.to_string(),
            })
            .collect()
    };
    // With every file: query 0 has a hit list, query 1 is refused.
    let whole = search(&[]);
    assert!(whole.refused[1].is_some() && whole.refused[0].is_none());
    assert!(matches!(&whole.searched[0], Some(Ok(traced)) if traced.hit_list.is_some()));
    let scale_refusal = "a profile database of the scale 100 (its scaled";
    assert!(errors(whole, &[2])[0].starts_with(scale_refusal));
    // Without the consensus letters: query 0's search fails; in one batch query 1's refusal
    // still comes first, in a batch of its own query 0's error ends the batches.
    let missing = |spans: &[usize]| errors(search(&["psq"]), spans);
    assert!(
        missing(&[2])[0].starts_with(scale_refusal),
        "{:?}",
        missing(&[2])
    );
    let alone = missing(&[1, 1]);
    assert_eq!(alone.len(), 1);
    assert!(alone[0].contains("rps_mini.psq"), "{alone:?}");
    // `all` reads the run's queries as one batch (rpsblast's).
    let Err(error) = search(&[]).all() else {
        panic!("the run's queries are refused");
    };
    assert!(error.to_string().starts_with(scale_refusal), "{error}");
}

// Line ANONMEM, item ANON-RPSQ: rpsblast's search of a volume leaves every query's hit list with
// an array of exactly its lists (`RpsTraceScratch::keep_exact`; the lists of all queries live
// until the report), and the array the lists grew in stays with the worker, whose next query
// (of this search and of the next) builds its list on it; the results are the same.
#[test]
fn a_volumes_hit_lists_leave_exact_and_the_worker_keeps_the_array() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let sequences: Vec<String> = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| record.lines().skip(1).collect())
        .collect();
    // The windows of `units_of_contexts_give_the_results_of_the_search_in_order` as protein
    // queries: the profiles' fragments, and two of other letters.
    let letters: Vec<Vec<u8>> = [
        (32, 0, 80),
        (0, 0, 120),
        (32, 60, 190),
        (18, 300, 400),
        (18, 380, 480),
        (1, 10, 90),
        (4, 1100, 1200),
        (4, 1180, 1290),
    ]
    .iter()
    .map(|&(record, start, end)| {
        let sequence = &sequences[record];
        encoded(&sequence[start.min(sequence.len())..end.min(sequence.len())])
    })
    .collect();
    let options = RpsSearch::default();
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let run = RpsRun {
        queries: letters
            .iter()
            .map(|letters| cutoff_query(letters, 20_000_000))
            .collect(),
        cutoff_subject_length: 180,
        ..x_drop_run(&gumbel, &options, 15.0, 25.0)
    };
    let (dir, db) = rps_mini("exact");
    let volumes = RpsVolumeSet::of(&db);
    let volume = &volumes.volumes[0];
    let mut setup = RpsVolumeSetup::new("RPSBLAST");
    assert!(setup.check(volume, false).unwrap().is_ok());
    let Ok((files, _)) = setup.reopen(volume, false).unwrap() else {
        panic!("rps_mini opens");
    };
    let consensus = ProfileLetters::new(&setup, volume, 0);
    let workers = RpsWorkers::new(1);
    let search = || {
        run.search_volume(
            &files,
            &consensus,
            &crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &workers,
        )
    };
    let kept = || {
        let free = workers.ranges.0.lock().unwrap();
        assert_eq!(free.len(), 1);
        let lists = &free[0].trace.lists;
        assert!(lists.is_empty());
        // NCBI's first reservation of the pointer array: 100 lists.
        assert!(lists.capacity() >= 100, "{}", lists.capacity());
        lists.as_ptr()
    };
    let shown = |results: RpsVolumeResults| -> Vec<String> {
        let mut with_hits = 0;
        let lines: Vec<String> = results
            .searched
            .into_iter()
            .map(|result| {
                let traced = result
                    .expect("every query is searched")
                    .expect("every search ends");
                if let Some(hit_list) = traced.hit_list.as_ref() {
                    assert_eq!(hit_list.hsplist_array.len(), hit_list.hsplist_count);
                    assert_eq!(hit_list.hsplist_array.capacity(), hit_list.hsplist_count);
                    with_hits += 1;
                }
                format!("{:?} {:?}", traced.hit_list, traced.k_mark)
            })
            .collect();
        assert!(with_hits >= 1, "{lines:?}");
        lines
    };
    let first = shown(search());
    assert!(first[0].starts_with("Some(BlastpHitList"), "{}", first[0]);
    let array = kept();
    assert_eq!(shown(search()), first);
    assert_eq!(kept(), array);
    let _ = std::fs::remove_dir_all(dir);
}

// Line RL4 item rps-later-batch-search-refusal-reports: the volume's refusal before the queries'
// cutoffs (`RpsRun::refused_volume`; here the gapped X-drop at the scale) goes to the batch of the
// first valid query, the first batch that NCBI searches (it searches no batch of invalid queries
// only, cited at `refused_volume`); a run without a valid query never meets it. A query whose
// preliminary list keeps an HSP fails its own search under `-sum_stats true`; a valid query without
// HSPs gets NCBI's report (fix round 1, findings 1, 1b and 4), and one above `MAX_DBSEQ_LEN` letters
// its search; under `-sum_stats true` the list is cut at NCBI's hit cutoff with sum statistics (fix
// round 2, N1).
#[test]
fn a_volumes_refusal_goes_to_the_first_batch_with_a_valid_query() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    use crate::core::subject_split::MAX_DBSEQ_LEN;
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let record: String = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .nth(32)
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    let letters = encoded(&record[..80]);
    // A valid query without hits on rps_mini (q_w.faa's), and one of `MAX_DBSEQ_LEN` + 1 letters:
    // X up to the letters of the query with hits, across the first chunk's end.
    let quiet = encoded("WWWW");
    let long = encoded(&("X".repeat(MAX_DBSEQ_LEN + 1 - 80) + &record[..80]));
    let options = RpsSearch::default();
    let sum_stats = RpsSearch {
        sum_stats: true,
        ..RpsSearch::default()
    };
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let (dir, db) = rps_mini("first-valid");
    let volumes = RpsVolumeSet::of(&db);
    let volume = &volumes.volumes[0];
    let mut setup = RpsVolumeSetup::new("RPSBLAST");
    assert!(setup.check(volume, false).unwrap().is_ok());
    let Ok((files, _)) = setup.reopen(volume, false).unwrap() else {
        panic!("rps_mini opens");
    };
    let consensus = ProfileLetters::new(&setup, volume, 0);
    // A query: invalid, valid with hits, valid without, or above `MAX_DBSEQ_LEN` letters (valid
    // or not).
    #[derive(Clone, Copy)]
    enum Q {
        Invalid,
        Hits,
        Quiet,
        Long,
        LongInvalid,
    }
    use Q::{Hits, Invalid, Long, LongInvalid, Quiet};
    // Each batch's queries with hits (`true`) or without (`false`), or its error.
    struct Case<'c> {
        queries: &'c [Q],
        lambda: f64,
        gapped_bits: f64,
        sum_stats: bool,
        spans: &'c [usize],
        // `-evalue` (and the preliminary e-value).
        evalue: f64,
    }
    let search = |case: Case<'_>| -> Vec<String> {
        let queries = case
            .queries
            .iter()
            .map(|&kind| {
                let mut query = cutoff_query(
                    match kind {
                        Invalid | Hits => &letters,
                        Quiet => &quiet,
                        Long | LongInvalid => &long,
                    },
                    20_000_000,
                );
                query.frames[0].valid = !matches!(kind, Invalid | LongInvalid);
                query
            })
            .collect();
        let options = if case.sum_stats { &sum_stats } else { &options };
        let base = x_drop_run(&gumbel, options, case.gapped_bits, 25.0);
        let run = RpsRun {
            queries,
            batches: case.spans,
            matrix: crate::config::ScoringMatrix::Blosum62,
            gapped: KarlinParams {
                lambda: case.lambda,
                ..base.gapped
            },
            cutoff_subject_length: 180,
            evalue: case.evalue,
            prelim_evalue: case.evalue,
            ..base
        };
        run.search_volume(
            &files,
            &consensus,
            &crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &RpsWorkers::new(1),
        )
        .batches(case.spans)
        .into_iter()
        .map(|batch| match batch {
            Ok(traced) => format!(
                "{:?}",
                traced
                    .iter()
                    .map(|traced| traced.hit_list.is_some())
                    .collect::<Vec<_>>()
            ),
            Err(error) => error.to_string(),
        })
        .collect()
    };
    fn case<'c>(queries: &'c [Q], lambda: f64, spans: &'c [usize]) -> Case<'c> {
        Case {
            queries,
            lambda,
            gapped_bits: 15.0,
            sum_stats: false,
            spans,
            evalue: 10.0,
        }
    }
    let lambda = 0.267;
    let late = 0.438_973_494_774_893_1;
    let scale_refusal = "a profile database of the scale 100 (its scaled";
    let sum_stats_refusal = "-sum_stats true (NCBI BLAST+ 2.17.0's rpsblast links HSPs with the profiles' contexts as query indexes";
    // An invalid query, then a valid one with hits, in batches of their own.
    let searched = search(case(&[Invalid, Hits], lambda, &[1, 1]));
    assert_eq!(searched, ["[false]", "[true]"]);
    // The volume's refusal before the cutoffs waits for the second batch, the first with a valid
    // query, with hits or without; in one batch, the batch is refused; without a valid query
    // nothing is refused.
    let before = |queries: &[Q], spans: &[usize]| {
        search(Case {
            gapped_bits: 1e300,
            ..case(queries, lambda, spans)
        })
    };
    let refused = before(&[Invalid, Hits], &[1, 1]);
    assert_eq!(refused.len(), 2, "{refused:?}");
    assert_eq!(refused[0], "[false]");
    assert!(refused[1].starts_with(scale_refusal), "{refused:?}");
    let quiet_first = before(&[Quiet, Hits], &[1, 1]);
    assert_eq!(quiet_first.len(), 1, "{quiet_first:?}");
    assert!(quiet_first[0].starts_with(scale_refusal), "{quiet_first:?}");
    let one = before(&[Invalid, Hits], &[2]);
    assert!(one[0].starts_with(scale_refusal), "{one:?}");
    assert_eq!(before(&[Invalid, Invalid], &[1, 1]), ["[false]", "[false]"]);
    // A query's refusal where its preliminary list keeps an HSP (`-sum_stats true`), also at a
    // Lambda that the scale does not give back (0.4389734947748931 / 100 * 100 differs).
    for lambda in [lambda, late] {
        let refusal = sum_stats_refusal;
        let per_query = |queries: &[Q], spans: &[usize]| {
            search(Case {
                sum_stats: true,
                ..case(queries, lambda, spans)
            })
        };
        let refused = per_query(&[Invalid, Hits], &[1, 1]);
        assert_eq!(refused.len(), 2, "{refused:?}");
        assert_eq!(refused[0], "[false]");
        assert!(refused[1].starts_with(refusal), "{refused:?}");
        let one = per_query(&[Invalid, Hits], &[2]);
        assert!(one[0].starts_with(refusal), "{one:?}");
        assert_eq!(
            per_query(&[Invalid, Invalid], &[1, 1]),
            ["[false]", "[false]"]
        );
        // A valid query without HSPs gets its report, alone or in the batch before.
        assert_eq!(per_query(&[Quiet], &[1]), ["[false]"]);
        let quiet_first = per_query(&[Quiet, Hits], &[1, 1]);
        assert_eq!(quiet_first.len(), 2, "{quiet_first:?}");
        assert_eq!(quiet_first[0], "[false]");
        assert!(quiet_first[1].starts_with(refusal), "{quiet_first:?}");
        let together = per_query(&[Hits, Quiet], &[2]);
        assert!(together[0].starts_with(refusal), "{together:?}");
    }
    // Under `-sum_stats true` the preliminary list is cut at NCBI's hit cutoff with sum
    // statistics, below the e-value's: at -evalue 1e-200 a query with hits keeps no HSP at the
    // e-value's cutoff (its report, without the option) but keeps one at that cutoff (refused),
    // alone or after a query without HSPs (fix round 2, N1).
    let tight = |queries: &[Q], spans: &[usize], links: bool| {
        search(Case {
            sum_stats: links,
            evalue: 1e-200,
            ..case(queries, lambda, spans)
        })
    };
    assert_eq!(tight(&[Hits], &[1], false), ["[false]"]);
    let linked = tight(&[Hits], &[1], true);
    assert!(linked[0].starts_with(sum_stats_refusal), "{linked:?}");
    assert_eq!(
        tight(&[Quiet, Hits], &[1, 1], false),
        ["[false]", "[false]"]
    );
    let after = tight(&[Quiet, Hits], &[1, 1], true);
    assert_eq!(after.len(), 2, "{after:?}");
    assert_eq!(after[0], "[false]");
    assert!(after[1].starts_with(sum_stats_refusal), "{after:?}");
    // A valid query above `MAX_DBSEQ_LEN` letters is searched (in NCBI's chunks), in its own batch
    // or with others; an invalid one gets no hits.
    assert_eq!(
        search(case(&[Hits, Long, LongInvalid], lambda, &[1, 1, 1])),
        ["[true]", "[true]", "[false]"]
    );
    assert_eq!(
        search(case(&[Long, Quiet, Hits], lambda, &[3])),
        ["[true, false, true]"]
    );
    drop(files);
    let _ = std::fs::remove_dir_all(dir);
}

// Line RL4 item rps-late-lambda-reproduce: NCBI's first e-value at the scale moves the stored
// Lambda L0 to L1 = L0 / scale * scale (blast_hits.c:1862-1895), and L1 / scale * scale is L1. So a
// search with L0 gives the hits, bit scores included, of a search whose table Lambda is L1, but
// without the Gumbel block and with the redo: no e-value at the scale comes before it
// (blast_engine.c:874-891, blast_kappa.c:419-427), and its bit scores read L0.
#[test]
fn the_bit_scores_read_lambda_as_the_first_e_value_at_the_scale_leaves_it() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let record: String = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .nth(32)
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    let letters = encoded(&record[..80]);
    let options = RpsSearch::default();
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let first = 0.438_973_494_774_893_1;
    let moved = first / 100.0 * 100.0;
    assert_ne!(moved, first);
    assert_eq!(moved / 100.0 * 100.0, moved);
    let sbp = crate::algorithm::rps_search::redo::redo_score_block(
        crate::config::ScoringMatrix::Blosum62,
        crate::core::psi::KarlinBlk {
            lambda: first,
            k: 0.041,
            h: 0.14,
        },
    )
    .unwrap();
    let (dir, db) = rps_mini("lambda-place");
    let volumes = RpsVolumeSet::of(&db);
    let volume = &volumes.volumes[0];
    let mut setup = RpsVolumeSetup::new("RPSBLAST");
    assert!(setup.check(volume, true).unwrap().is_ok());
    let Ok((files, _)) = setup.reopen(volume, true).unwrap() else {
        panic!("rps_mini opens");
    };
    let consensus = ProfileLetters::new(&setup, volume, 0);
    // Each HSP's profile, raw score, e-value and bit score.
    let search = |lambda: f64, block: Option<&BlastGumbelBlk>, cbs: u8| {
        let base = x_drop_run(&gumbel, &options, 15.0, 25.0);
        let run = RpsRun {
            queries: vec![cutoff_query(&letters, 20_000_000)],
            batches: &[1],
            matrix: crate::config::ScoringMatrix::Blosum62,
            gapped: KarlinParams {
                lambda,
                ..base.gapped
            },
            gumbel: block,
            cbs,
            sbp: (cbs > 0).then_some(&sbp),
            cutoff_subject_length: 180,
            ..base
        };
        let mut results = run.search_volume(
            &files,
            &consensus,
            &crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &RpsWorkers::new(1),
        );
        let traced = results.searched.remove(0).expect("searched").unwrap();
        let hits: Vec<(u32, i32, f64, f64)> = traced
            .hit_list
            .expect("a hit")
            .hsplist_array
            .iter()
            .flat_map(|list| &list.hsps)
            .map(|hsp| (hsp.s_idx, hsp.raw_score, hsp.e_value, hsp.bit_score))
            .collect();
        assert!(!hits.is_empty());
        hits
    };
    for (block, cbs) in [(Some(&gumbel), 0), (Some(&gumbel), 1), (None, 0)] {
        assert_eq!(
            search(first, block, cbs),
            search(moved, block, cbs),
            "{} {cbs}",
            block.is_some()
        );
    }
    assert_ne!(search(first, None, 1), search(moved, None, 1));
    // The bit score of the traceback without the redo, written out.
    for (profile, score, _, bits) in search(first, Some(&gumbel), 0) {
        use crate::utils::glibc_fma_libm::GlibcLibm;
        let log_k = (crate::algorithm::rps_search::RPS_K_MULT
            * files.aux.karlin_k[profile as usize])
            .glibc_ln();
        assert_eq!(
            bits,
            (f64::from(score) * moved - log_k) / std::f64::consts::LN_2
        );
    }
    drop(files);
    let _ = std::fs::remove_dir_all(dir);
}

// `RpsRun::lambda_after`: BLOSUM62 11/1's 0.267 moves by one step at the scale 531 and stays at
// 100. `RpsRun::traceback_set_ups`: the X-drop reads the smallest Lambda of a batch's valid
// contexts, of which the preliminary e-values moved the first one (only with the Gumbel block);
// that context's effective lengths are computed again.
#[test]
fn the_traceback_set_up_reads_the_lambdas_that_the_e_values_left() {
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let options = RpsSearch::default();
    // The length of xoj.faa's query 2.
    let letters = vec![1u8; 400];
    // The set-ups of an invalid query and a valid one in one batch, then of two valid ones in
    // another.
    let set_ups = |last: f64, block: Option<&BlastGumbelBlk>, scale: i32, db: (i64, i32)| {
        let mut invalid = cutoff_query(&letters, 0);
        invalid.frames[0].valid = false;
        let valid = || cutoff_query(&letters, 1_000_000);
        let run = RpsRun {
            queries: vec![invalid, valid(), valid(), valid()],
            batches: &[2, 2],
            gumbel: block,
            eff_lengths: db,
            ..x_drop_run(&gumbel, &options, 15.0, last)
        };
        let costs = (11 * scale, scale);
        let at = f64::from(scale);
        let (_, first) = run.gapped_x_drops(0.267, at, costs.0, costs.1).unwrap();
        let after = run.lambda_after(at);
        (after, run.traceback_set_ups(after, at, costs, first))
    };
    // Each query's X-drop in its batch's set-up at the moved Lambda; nothing is held where no
    // Lambda moved.
    let raw = |last: f64, block: Option<&BlastGumbelBlk>, scale: i32| {
        let (after, set_ups) = set_ups(last, block, scale, (0, 0));
        assert!(set_ups
            .iter()
            .all(|set_up| set_up.lengths.is_none() && set_up.refused.is_none()));
        let x_drop = |query| MovedSetUp::of(&set_ups, query).map(|own| own.x_drop_final / scale);
        let raw: Vec<i32> = (0..4).filter_map(x_drop).collect();
        assert_eq!(set_ups.len() * 2, raw.len());
        (after, raw)
    };
    let up = 0.267 / 531.0 * 531.0;
    assert!(up > 0.267);
    assert_eq!(raw(25.0, Some(&gumbel), 100), (0.267, vec![]));
    // 65 raw at 0.267, 64 at the moved Lambda, which is the smallest only where it is alone.
    let edge = 25.037_972_434_627_96;
    assert_eq!(raw(edge, None, 531), (up, vec![]));
    assert_eq!(raw(edge, Some(&gumbel), 531), (up, vec![64, 64, 65, 65]));
    // A Lambda that moves down is the smallest of any batch.
    let edge = 15.793_182_612_611_48;
    let down = 0.267 / 1033.0 * 1033.0;
    assert!(down < 0.267);
    assert_eq!(raw(edge, None, 1033), (down, vec![]));
    assert_eq!(raw(edge, Some(&gumbel), 1033), (down, vec![41; 4]));
    // NCBI BLAST+ 2.17.0's values (rps_mini at the scales 100 and 531, `-dbsize`).
    let moved = |block: Option<&BlastGumbelBlk>, scale: i32| {
        let (_, set_ups) = set_ups(25.0, block, scale, (66_612_722_295_906, 3));
        let lengths = |set_up: &MovedSetUp| {
            set_up.lengths.map(|moved| {
                let lengths = moved.lengths;
                (
                    (moved.query, moved.context),
                    lengths.length_adjustment,
                    lengths.eff_searchsp,
                )
            })
        };
        set_ups.iter().map(lengths).collect::<Vec<_>>()
    };
    let at_531 = |query| Some(((query, 0), 210, 12_523_191_791_511_888));
    assert_eq!(moved(Some(&gumbel), 531), [at_531(1), at_531(2)]);
    assert!(moved(Some(&gumbel), 100).is_empty());
    assert!(moved(None, 531).is_empty());
}

// `RpsVolumeResults::moved_lengths` holds the lengths only of a batch in which a query's
// preliminary list had an HSP (row `db.rpstbn.s531.dbsize.e101.0`: also where the e-values then
// drop every one); only such a batch meets the set-up's refusal (`MovedSetUp::refused`).
#[test]
fn only_a_batch_with_preliminary_e_values_has_moved_lengths() {
    use crate::algorithm::rps_search::volumes::{ProfileLetters, RpsVolumeSet, RpsVolumeSetup};
    let proteins = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/rps/q40.faa"),
    )
    .unwrap();
    let record: String = proteins
        .split('>')
        .filter(|record| !record.is_empty())
        .nth(32)
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    let letters = encoded(&record[..80]);
    let quiet = encoded("WWWW");
    let options = RpsSearch::default();
    let gumbel = crate::stats::spouge::lookup_protein_gumbel_params(
        &crate::config::ProteinScoringSpec::default(),
        1_000_000,
    )
    .unwrap();
    let (dir, db) = rps_mini("moved-lengths");
    let volumes = RpsVolumeSet::of(&db);
    let volume = &volumes.volumes[0];
    let mut setup = RpsVolumeSetup::new("RPSBLAST");
    assert!(setup.check(volume, false).unwrap().is_ok());
    let Ok((files, _)) = setup.reopen(volume, false).unwrap() else {
        panic!("rps_mini opens");
    };
    let consensus = ProfileLetters::new(&setup, volume, 0);
    // Each batch's queries: whether they have hits and moved lengths; or the batch's error.
    let search = |lambda: f64, evalue: f64, db_length: i64| -> Vec<String> {
        let base = x_drop_run(&gumbel, &options, 15.0, 25.0);
        let run = RpsRun {
            queries: [&quiet, &letters, &quiet, &letters]
                .map(|letters| cutoff_query(letters, 20_000_000))
                .into(),
            batches: &[1, 1, 2],
            matrix: crate::config::ScoringMatrix::Blosum62,
            gapped: KarlinParams {
                lambda,
                ..base.gapped
            },
            cutoff_subject_length: 180,
            eff_lengths: (db_length, 3),
            evalue,
            prelim_evalue: evalue,
            ..base
        };
        let results = run.search_volume(
            &files,
            &consensus,
            &crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &RpsWorkers::new(1),
        );
        let moved_lengths = results.moved_lengths();
        let mut query_of = 0..;
        (results.batches(run.batches).into_iter())
            .map(|batch| match batch {
                Ok(traced) => traced
                    .iter()
                    .zip(&mut query_of)
                    .map(|(query, number)| {
                        let hits = if query.hit_list.is_some() {
                            "hits"
                        } else {
                            "-"
                        };
                        let moved = moved_lengths.iter().any(|moved| moved.query == number);
                        format!("{hits} {moved}")
                    })
                    .collect::<Vec<_>>()
                    .join(", "),
                Err(error) => error.to_string(),
            })
            .collect()
    };
    // A Lambda that moves at rps_mini's scale of 100, and one that does not.
    let moves = 0.438_973_494_774_893_1;
    assert_ne!(moves / 100.0 * 100.0, moves);
    assert_eq!(
        search(moves, 10.0, 560),
        ["- false", "hits true", "- true, hits false"]
    );
    assert_eq!(
        search(moves, 1e-300, 560),
        ["- false", "- false", "- false, - false"]
    );
    assert_eq!(
        search(0.267, 10.0, 560),
        ["- false", "hits false", "- false, hits false"]
    );
    assert_eq!(
        search(moves, 1e-300, i64::MAX),
        ["- false", "- false", "- false, - false"]
    );
    let refused = search(moves, 10.0, i64::MAX);
    assert_eq!(refused.len(), 2);
    assert_eq!(refused[0], "- false");
    assert!(
        refused[1].contains("a query of 80 letters overflows NCBI"),
        "{refused:?}"
    );
    assert_eq!(
        search(0.267, 10.0, i64::MAX),
        ["- false", "hits false", "- false, hits false"]
    );
    drop(files);
    let _ = std::fs::remove_dir_all(dir);
}

// Line PS item PS12d: RPSTBLASTN refuses a Smith-Waterman alignment (switched back) that starts
// with a gap in the query's row (`Del` first) and reports one that starts with a gap in the
// profile's row (`Ins` first, nest_p.fna's, written as NCBI BLAST+ 2.17.0's).
#[test]
fn only_a_query_row_gap_start_is_refused() {
    use crate::report::serial::seqalign::AlignRow;
    let starts_with_query_gap = |hsp: &crate::algorithm::blastp::hsp::BlastpHsp| {
        super::super::redo::starts_with_row_gap(hsp, AlignRow::Query)
    };
    use crate::common::GapEditOp::{Del, Ins, Sub};
    let with = |ops: Vec<crate::common::GapEditOp>| {
        let mut hsp = hsp(0, 1e-5, 0, 99);
        hsp.gap_info = Some(ops);
        hsp
    };
    assert!(starts_with_query_gap(&with(vec![Del(3), Sub(97)])));
    assert!(!starts_with_query_gap(&with(vec![Ins(95), Sub(5)])));
    assert!(!starts_with_query_gap(&with(vec![Sub(97), Del(3)])));
    assert!(!starts_with_query_gap(&hsp(0, 1e-5, 0, 99)));
}

/// The set-up gives each volume its own matrix and gap costs, also after a volume of others; a run
/// that read others before the set-up (`RpsScoring::of_database`: none in an `.aux` whose values lie
/// past the bytes read first) is refused.
#[test]
fn a_volume_has_the_scoring_of_its_own_aux() {
    use crate::algorithm::rps_search::scoring::RpsScoring;
    use crate::algorithm::rps_search::volumes::{RpsVolumeSet, RpsVolumeSetup};
    use crate::config::{ProteinScoringSpec, ScoringMatrix};
    let (dir, db) = rps_mini("scoring");
    let volumes = RpsVolumeSet::of(&db);
    let volume = volumes.first();
    let aux = dir.join("rps_mini.aux");
    let text = std::fs::read_to_string(&aux).unwrap();
    let values = text.strip_prefix("BLOSUM62\n11\n1\n").unwrap();
    // An only volume is the first and the last one.
    let read = || {
        let scorings = RpsScoring::of_database(&db, "RPSBLAST");
        assert_eq!(scorings.first, scorings.last);
        scorings.last
    };

    let mut setup = RpsVolumeSetup::new("RPSBLAST");
    let mut set_up = || {
        // The set-up reads a file again where its times differ.
        std::thread::sleep(std::time::Duration::from_millis(40));
        setup.check(volume, false).unwrap().ok().unwrap()
    };
    assert_eq!(set_up(), RpsScoring::default());
    for header in ["BLOSUM45\n14\n2\n", "BLOSUM45\x0b14\x0b2\x0b"] {
        std::fs::write(&aux, format!("{header}{values}")).unwrap();
        let scoring = set_up();
        assert_eq!(scoring.spec.matrix, ScoringMatrix::Blosum45);
        assert_eq!(read().as_ref(), Some(&scoring));
        let checked = scoring.check_read_before((0, 1), &scoring.spec, &scoring, "RPSBLAST");
        assert!(checked.is_ok());
    }
    let (first, last) = (ProteinScoringSpec::default(), RpsScoring::default());
    let refused = |scoring: RpsScoring, place| {
        let checked = scoring.check_read_before(place, &first, &last, "RPSBLAST");
        checked.is_err_and(|refusal| refusal.to_string().contains("in its first 4096 bytes"))
    };
    for header in ["BLOSUM45\n14\n2\n", "BLOSUM62\n9\n2\n"] {
        let late = "\n".repeat(5000);
        std::fs::write(&aux, format!("{late}{header}{values}")).unwrap();
        assert_eq!(read(), None);
        for place in [(0, 1), (0, 3), (2, 3)] {
            assert!(refused(set_up(), place), "{header:?} {place:?}");
        }
        assert!(!refused(set_up(), (1, 3)), "{header:?}");
    }
    // Another spelling of the default's name is the last volume's alone, whose name is shown.
    let late = "\n".repeat(5000);
    std::fs::write(&aux, format!("{late}blosum62\n11\n1\n{values}")).unwrap();
    assert_eq!(read(), None);
    for (place, refusal) in [
        ((0, 1), true),
        ((0, 3), false),
        ((1, 3), false),
        ((2, 3), true),
    ] {
        assert_eq!(refused(set_up(), place), refusal, "{place:?}");
    }
    // One of the run's defaults needs no read before the set-up.
    std::fs::write(&aux, format!("{}{text}", "\n".repeat(5000))).unwrap();
    assert_eq!(read(), None);
    assert!(!refused(set_up(), (0, 1)));
    let _ = std::fs::remove_dir_all(&dir);
}
