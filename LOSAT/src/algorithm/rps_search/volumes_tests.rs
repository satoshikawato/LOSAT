use super::{RpsUnit, RpsUnits};

/// A unit of `total` letters (before the fallback) whose setup reads `setup` (`T`, `n`).
fn unit(total: i64, setup: (i64, i32), request_count: i32, engine_size: i128) -> RpsUnit {
    RpsUnit {
        total,
        setup_total: setup.0,
        setup_count: setup.1,
        request_count,
        min_length: 10,
        engine_size,
        sorts_results: total > 0,
    }
}

fn units(units: Vec<RpsUnit>, adjusted: Option<(i64, i32)>, dbsize: i64) -> RpsUnits {
    let (db_length, db_num_seqs) = adjusted.unwrap_or((dbsize, 0));
    let order = (0..units.len()).collect();
    RpsUnits {
        units,
        adjusted,
        db_length,
        db_num_seqs,
        order,
    }
}

fn blosum62_gapped() -> crate::stats::KarlinParams {
    crate::stats::KarlinParams {
        lambda: 0.267,
        k: 0.041,
        h: 0.14,
        alpha: 1.9,
        beta: -30.0,
    }
}

/// Model M2 of line RG D1a-4: `D` and `M` above 0 replace each unit's length and count, at
/// 0 or below each unit reads its own (and, at 0, its own Gumbel length); `-dbsize` replaces
/// the lengths, never the counts.
#[test]
fn each_unit_reads_its_own_numbers_under_the_options() {
    let volume = unit(190, (190, 1), 1, 191);
    for (adjusted, eff, gumbel) in [
        (Some((560, 3)), (560, 3), 560),
        (Some((5000, 7)), (5000, 7), 5000),
        (Some((0, 0)), (190, 1), 190),
        (Some((0, -5)), (190, 1), 190),
        (
            Some((-9_223_372_036_854_775_807, 3)),
            (190, 3),
            -9_223_372_036_854_775_807,
        ),
    ] {
        let all = units(vec![volume; 3], adjusted, 0);
        assert_eq!(all.eff_lengths(&volume), eff, "{adjusted:?}");
        assert_eq!(all.gumbel_length(&volume), gumbel, "{adjusted:?}");
    }
    let dbsize = units(vec![volume; 3], None, 100_000);
    assert_eq!(dbsize.eff_lengths(&volume), (100_000, 1));
    assert_eq!(dbsize.gumbel_length(&volume), 100_000);
    let negative = units(vec![volume; 3], None, -5);
    assert_eq!(negative.eff_lengths(&volume), (190, 1));
    assert_eq!(negative.gumbel_length(&volume), -5);
    // One volume, LENGTH 0 and NSEQ 600: the setup's fallback to OID 0 and one sequence.
    let fallback = unit(0, (190, 1), 600, 600);
    let one = units(vec![fallback], None, 0);
    assert_eq!(one.eff_lengths(&fallback), (190, 1));
    assert_eq!(one.gumbel_length(&fallback), 0);
}

/// Model M6: the request's search space is the last unit's, with its total and count before
/// the fallback: 0 for a total of 0, the query length for a negative one.
#[test]
fn the_request_space_is_the_last_units_before_the_fallback() {
    let gapped = blosum62_gapped();
    let first = unit(190, (190, 1), 1, 191);
    let last = unit(180, (180, 1), 1, 181);
    let two = units(vec![first, last], Some((0, 0)), 0);
    assert_eq!(
        two.request_space(208, &gapped, "RPSBLAST").unwrap(),
        two.search_space(&last, 208, &gapped, 0, "RPSBLAST")
            .unwrap()
    );
    assert_ne!(
        two.request_space(208, &gapped, "RPSBLAST").unwrap(),
        two.search_space(&first, 208, &gapped, 0, "RPSBLAST")
            .unwrap()
    );
    let zero = units(vec![unit(0, (190, 1), 600, 600)], None, 0);
    assert_eq!(zero.request_space(208, &gapped, "RPSBLAST").unwrap(), 0);
    let negative = units(
        vec![unit(-9_223_372_036_854_775_807, (190, 1), 600, 601)],
        None,
        0,
    );
    assert_eq!(
        negative.request_space(208, &gapped, "RPSBLAST").unwrap(),
        208
    );
    assert_eq!(negative.request_space(0, &gapped, "RPSBLAST").unwrap(), 0);
}

// prelim_stage.cpp:219-221 (cited at `RpsUnits::prelim_lengths`): the preliminary stage reads
// SplitQuery's space, whose lengths are the setup's except for a negative total (review A of
// D1a-4, MF1): `LENGTH` 2^63 + 1 and `NSEQ` 600 over one volume, SplitQuery's 208 (1 times the
// query's 208 letters less no adjustment) where the setup reads OID 0's 190 letters and 1.
#[test]
fn the_preliminary_lengths_differ_from_the_setups_for_a_negative_total_only() {
    let negative = unit(-9_223_372_036_854_775_807, (190, 1), 600, 601);
    let one = |unit: RpsUnit| units(vec![unit], None, 0);
    assert_eq!(
        one(negative).prelim_lengths(&negative, 0),
        Some((-9_223_372_036_854_775_807, 600))
    );
    // `-searchsp`: both stages read it.
    assert_eq!(one(negative).prelim_lengths(&negative, 1_000_000), None);
    // `LENGTH 0`: SplitQuery sets no space, the setup computes its own.
    let zero = unit(0, (190, 1), 600, 600);
    assert_eq!(one(zero).prelim_lengths(&zero, 0), None);
    // A positive total: the same lengths (also `STATS_NSEQ`'s count, and under D and M).
    let plain = unit(560, (560, 7), 7, 563);
    assert_eq!(one(plain).prelim_lengths(&plain, 0), None);
    let volume = unit(190, (190, 1), 1, 191);
    let several = units(vec![volume, volume], Some((-5, -3)), 0);
    assert_eq!(several.prelim_lengths(&volume, 0), None);
    let several = units(vec![volume, volume], Some((5000, 7)), 0);
    assert_eq!(several.prelim_lengths(&volume, 0), None);
}

// blast_setup.c:826-846 (cited at `stats::setup::calc_eff_lengths`): with `-dbsize` each
// volume's space reads the given length and its own sequence count; an effective database
// length of 0 or below is 1; a product past `Int8` is refused.
#[test]
fn a_units_search_space_reads_its_own_sequence_count() {
    use crate::stats::length_adjustment::compute_length_adjustment_ncbi;
    let gapped = blosum62_gapped();
    for (query, db_length, seqs) in [(302i64, 5_000i64, 1i32), (302, 5_000, 3), (40, 100_000, 7)] {
        let volume = unit(190, (190, seqs), seqs, 191);
        let adjustment = compute_length_adjustment_ncbi(query, db_length, i64::from(seqs), &gapped)
            .length_adjustment;
        assert_eq!(
            units(vec![volume; 3], None, db_length)
                .search_space(&volume, query, &gapped, 0, "RPSBLAST")
                .unwrap(),
            (db_length - i64::from(seqs) * adjustment) * (query - adjustment),
            "{query} {db_length} {seqs}"
        );
    }
    let volume = unit(190, (190, 1), 1, 191);
    assert_eq!(
        units(vec![volume], None, 0)
            .search_space(&volume, 302, &gapped, 1_000_000, "RPSBLAST")
            .unwrap(),
        1_000_000
    );
    assert!(units(vec![volume; 3], None, i64::MAX)
        .search_space(&volume, 302, &gapped, 0, "RPSBLAST")
        .unwrap_err()
        .to_string()
        .contains("overflows NCBI BLAST+'s 64-bit effective search space"));
}

/// The strategy's `DbLength`: `D` of any sign where `x_AdjustDbSize` runs, -2^63 too, which the
/// requests write as its digits where NCBI writes `-0` (PD-LOSAT-NCBI-DEFECTS approved
/// exception 17, Int8 -2^63 written as digits; NCBI's `big-integer -0` of probe r2_3v_l2p63#2 of line RG D1a-4's review A;
/// the request's bytes: `report::archive::strategy`'s test
/// `a_big_integer_of_minus_two_to_the_63_is_written_as_its_digits`).
#[test]
fn the_strategy_db_length_is_d_of_any_sign() {
    let volume = unit(190, (190, 1), 1, 191);
    for length in [0, -1, 5000, -9_223_372_036_854_775_807, i64::MIN] {
        assert_eq!(
            units(vec![volume; 3], Some((length, 3)), 0).strategy_db_length(),
            Some(length)
        );
    }
    assert_eq!(units(vec![volume], None, 0).strategy_db_length(), None);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-987 (cited at
// `RpsUnit::setup_error`)
/// The hit-saving parameters of `-sum_stats true` fail on a negative average (a total of 560 over
/// an alias file's `NSEQ -5`: -112 as NCBI's `Int4`) without the Gumbel block, in a gapped search
/// only; with the block the shortest length is the setup's (NCBI 2.17.0 rpsblast
/// `-searchsp 1000000 -sum_stats true` over `NSEQ -5`: `Unknown error code 1`, exit 3; without
/// `-searchsp`, or without `-sum_stats true`, its report: probe N6 of review 3 of line RL4 item
/// rps-later-batch-search-refusal-reports). The first failing unit in the search order is the
/// error.
#[test]
fn sum_statistics_fail_the_setup_of_a_negative_average() {
    let negative = units(vec![unit(560, (560, -5), -5, 555)], None, 0);
    assert_eq!(negative.first().setup_subject_length(false), Some(-112));
    let hit_saving = Some(crate::stats::setup::HIT_SAVING_PARAMETERS_ERROR);
    assert_eq!(negative.setup_error(false, true, true), hit_saving);
    assert_eq!(negative.setup_error(false, false, true), None);
    assert_eq!(negative.setup_error(false, true, false), None);
    assert_eq!(negative.setup_error(true, true, true), None);
    let too_short = unit(560, (560, 1000), 1000, 1560);
    let both = units(vec![unit(560, (560, -5), -5, 555), too_short], None, 0);
    assert_eq!(both.setup_error(false, true, true), hit_saving);
    let both = units(vec![too_short, unit(560, (560, -5), -5, 555)], None, 0);
    assert_eq!(
        both.setup_error(false, true, true),
        Some(crate::stats::setup::SUBJECT_LENGTH_TOO_SHORT)
    );
}

/// The setup's division by 0 without the Gumbel block, and the concatenated lengths.
#[test]
fn counts_of_zero_and_concatenated_lengths_are_refused() {
    let zero = units(vec![unit(560, (560, 0), 0, 560)], None, 0);
    assert!(zero.first().check_setup_count(true, "RPSBLAST").is_ok());
    assert!(zero.first().check_setup_count(false, "RPSBLAST").is_err());
    // The average of `NSEQ 1000` over 560 letters is 0 without the Gumbel block: NCBI's "too
    // short" (review A of D1a-4, MF5); the shortest length 10 with it.
    let short = units(vec![unit(560, (560, 1000), 1000, 1560)], None, 0);
    let too_short = Some(crate::stats::setup::SUBJECT_LENGTH_TOO_SHORT);
    assert_eq!(short.setup_error(false, false, true), too_short);
    assert_eq!(short.setup_error(false, true, true), too_short);
    assert_eq!(short.setup_error(true, false, true), None);
    assert_eq!(short.first().setup_subject_length(true), Some(10));
    assert_eq!(
        units(vec![unit(560, (560, 3), 3, 563)], None, 0).setup_error(false, true, true),
        None
    );
    let check = |engine_size: i128| {
        unit(560, (560, 3), 3, engine_size)
            .check_engine_length(40, "RPSBLAST")
            .map_err(|error| error.to_string())
    };
    assert!(check(563).is_ok());
    assert!(check(1003).is_ok());
    // LENGTH 0 and NSEQ -300 over the 563 rows of three profiles: searched (an `Lc` below the
    // rows, `RpsRun::concat_length`), also a negative one (LENGTH 0, NSEQ -5).
    assert!(check(3).is_ok());
    assert!(check(260).is_ok());
    assert!(check(-2).is_ok());
    // LENGTH 2^63 + 1 and NSEQ 600: `(Int4)` keeps 601.
    assert!(check(-9_223_372_036_854_775_807 + 600).is_ok());
    // The diagonal table: NCBI's loop ends at 2^30 (`Lc` plus the window 40 of exactly 2^30,
    // also with `(Int4)` of a negative sum) and never past it (LENGTH 2^30).
    assert!(check((1 << 30) - 40).is_ok());
    assert!(check((1 << 30) - 40 - (1i128 << 32)).is_ok());
    assert!(check((1 << 30) - 39)
        .unwrap_err()
        .contains("never stops growing"));
    assert!(check(1_073_741_827)
        .unwrap_err()
        .contains("of 1073741827 concatenated positions"));
    // LENGTH 2^31 - 4 and NSEQ 3: `Lc` is INT4_MAX, whose sum with the window overflows NCBI's
    // `Int4`; the widened sum is above 2^30.
    assert!(check(2_147_483_647)
        .unwrap_err()
        .contains("never stops growing"));
    // LENGTH 2^31: above INT4_MAX (the double free comes first in NCBI's engine).
    assert!(check(2_147_483_651)
        .unwrap_err()
        .contains("above 2147483647"));
    // The window of the one-hit finder (`-window_size 0`): the sum is `Lc` alone.
    let one_hit = |engine_size: i128| {
        unit(560, (560, 3), 3, engine_size)
            .check_engine_length(0, "RPSBLAST")
            .is_ok()
    };
    assert!(one_hit(1 << 30));
    assert!(!one_hit((1 << 30) + 1));
    // A negative `Lc` does not let a window above 2^30 through.
    let wide = |window: i32| {
        unit(560, (560, 3), 3, -100)
            .check_engine_length(window, "RPSBLAST")
            .map_err(|error| error.to_string())
    };
    assert!(wide(1 << 30).is_ok());
    assert!(wide((1 << 30) + 1)
        .unwrap_err()
        .contains("a -window_size of 1073741825 (above 2^30"));
}

/// A hit list of one query whose groups are one Seq-align each: subject `oid`, E-value
/// `e_value`, bit score `bit_score` (-1 where the Seq-align has none, `seqalign_scores`).
fn one_hsp_lists(hits: &[(u32, f64, f64)]) -> crate::algorithm::blastp::hsp::BlastpHitList {
    use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHsp, BlastpHspList};
    let hsplist_array: Vec<BlastpHspList> = hits
        .iter()
        .map(|&(oid, e_value, bit_score)| BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![BlastpHsp {
                identity: 90.0,
                length: 10,
                mismatch: 1,
                q_start: 1,
                q_end: 10,
                s_start: 1,
                s_end: 10,
                e_value,
                bit_score,
                num_ident: 9,
                query_length: 12,
                s_idx: oid,
                raw_score: 50,
                num_positives: 9,
                comp_adjustment_method: 2,
                ..BlastpHsp::blank()
            }],
            best_evalue: e_value,
        })
        .collect();
    let mut list = BlastpHitList::<BlastpHsp>::new(500);
    list.hsplist_count = hsplist_array.len();
    list.hsplist_array = hsplist_array;
    list
}

/// At equal E-values a side whose Seq-align has no bit score keeps its E-value in the comparison
/// (`GetNamedScore` leaves the variable): the final side without one stays first against an input
/// bit score of the E-value or below (the readers' -1 in its place would put the input first),
/// and goes after a larger one; two sides with bit scores or without compare as before.
#[test]
fn a_seqalign_without_a_bit_score_keeps_its_e_value_in_the_merge() {
    // (final E-value and bit score, input E-value and bit score, the subjects' order after).
    let cases: [((f64, f64), (f64, f64), [u32; 2]); 7] = [
        ((0.0, -1.0), (0.0, 0.0), [1, 2]),
        ((5.0, -1.0), (5.0, 3.0), [1, 2]),
        ((5.0, -1.0), (5.0, 7.0), [2, 1]),
        ((5.0, 3.0), (5.0, -1.0), [2, 1]),
        ((5.0, 7.0), (5.0, -1.0), [1, 2]),
        ((0.0, -1.0), (0.0, -1.0), [1, 2]),
        ((0.0, 30.0), (0.0, 40.0), [2, 1]),
    ];
    for ((final_e, final_bit), (input_e, input_bit), order) in cases {
        let mut final_list = one_hsp_lists(&[(1, final_e, final_bit)]);
        assert!(!super::merge_align_set(
            &mut final_list,
            one_hsp_lists(&[(2, input_e, input_bit)]),
            &|_, _| false
        ));
        let oids: Vec<u32> = final_list
            .hsplist_array
            .iter()
            .map(|list| list.oid)
            .collect();
        assert_eq!(
            oids, order,
            "final ({final_e}, {final_bit}) against input ({input_e}, {input_bit})"
        );
    }
}

/// A compared Seq-align without its E-value (a NaN, `seqalign_evalue_absent`), on either side,
/// makes the merge report its query for the refusal of its batch (`merge_evalue_absent_refusal`),
/// whatever the other side holds; one that the merge does not compare (after the first of the
/// input's groups that follows the final side's last, or in a later query's lists that hold no
/// such Seq-align) does not.
#[test]
fn a_compared_seqalign_without_an_e_value_refuses_the_merge() {
    let nan = f64::NAN;
    // (final hits, input hits, the query reported).
    let cases: [(&[(u32, f64, f64)], &[(u32, f64, f64)], Option<usize>); 6] = [
        (&[(1, nan, -1.0)], &[(2, 1e-5, 40.0)], Some(0)),
        (&[(1, 1e-5, 40.0)], &[(2, nan, -1.0)], Some(0)),
        (&[(1, nan, -1.0)], &[(2, nan, -1.0)], Some(0)),
        (&[(1, 0.0, -1.0)], &[(2, nan, 50.0)], Some(0)),
        // The input's 1e-3 goes after the final 1e-5, which ends the final side: the input's
        // NaN after it is appended without a comparison.
        (&[(1, 1e-5, 40.0)], &[(2, 1e-3, 30.0), (3, nan, -1.0)], None),
        (&[(1, 1e-5, 40.0)], &[(2, 1e-3, 30.0)], None),
    ];
    for (final_hits, input_hits, reported) in cases {
        let mut lists = vec![
            Some(one_hsp_lists(&[(9, 1e-9, 60.0)])),
            Some(one_hsp_lists(final_hits)),
        ];
        let volume = vec![
            Some(one_hsp_lists(&[(8, 1e-8, 55.0)])),
            Some(one_hsp_lists(input_hits)),
        ];
        assert_eq!(
            super::merge_volume(&mut lists, volume, &|_, _| false),
            reported.map(|query| query + 1),
            "final {final_hits:?} against input {input_hits:?}"
        );
    }
    // The order of the appended input is kept where nothing was refused.
    let mut lists = vec![Some(one_hsp_lists(&[(1, 1e-5, 40.0)]))];
    let volume = vec![Some(one_hsp_lists(&[(2, 1e-3, 30.0), (3, nan, -1.0)]))];
    assert_eq!(super::merge_volume(&mut lists, volume, &|_, _| false), None);
    let oids: Vec<u32> = lists[0]
        .as_ref()
        .expect("merged")
        .hsplist_array
        .iter()
        .map(|list| list.oid)
        .collect();
    assert_eq!(oids, [1, 2, 3]);
}

/// A subject whose HSPs all have score 0 is compared with none in the merge and keeps its place
/// among its own volume's lists, where NCBI read its id.
#[test]
fn a_subject_without_a_seqalign_keeps_its_place_in_its_volume() {
    let lists_of = |hits: &[(u32, f64)], zero: &[u32]| {
        let hits: Vec<_> = hits.iter().map(|&(oid, e)| (oid, e, 40.0)).collect();
        let mut lists = one_hsp_lists(&hits);
        for list in &mut lists.hsplist_array {
            let score = if zero.contains(&list.oid) { 0 } else { 50 };
            list.hsps[0].raw_score = score;
        }
        lists
    };
    let merged = |last: &[(u32, f64)], input: &[(u32, f64)], zero: &[u32]| -> Vec<u32> {
        let mut lists = vec![Some(lists_of(last, zero))];
        let volume = vec![Some(lists_of(input, zero))];
        assert_eq!(super::merge_volume(&mut lists, volume, &|_, _| false), None);
        let list = lists[0].as_ref().expect("merged");
        assert_eq!(list.hsplist_count, list.hsplist_array.len());
        list.hsplist_array.iter().map(|list| list.oid).collect()
    };
    // 1, 3 and 5 are the first volume's; 11 to 14 the second's.
    let first = [(1, 1e-5), (3, 1.0), (5, 2.0)];
    let second = [(11, 1e-9), (12, 1e-3), (13, 5.0), (14, 6.0)];
    for zero in [
        &[][..],
        &[1],
        &[3, 12],
        &[5, 14],
        &[1, 3, 5],
        &[11, 12, 13, 14],
    ] {
        let oids = merged(&first, &second, zero);
        let of = |from: u32| oids.iter().copied().filter(move |oid| oid / 10 == from);
        assert!(of(0).eq([1, 3, 5]), "{zero:?}: {oids:?}");
        assert!(of(1).eq([11, 12, 13, 14]), "{zero:?}: {oids:?}");
        let aligned = oids.iter().copied().filter(|oid| !zero.contains(oid));
        let ranked = [11, 1, 12, 3, 5, 13, 14];
        assert!(
            aligned.eq(ranked.into_iter().filter(|oid| !zero.contains(oid))),
            "{zero:?}: {oids:?}"
        );
    }
}

/// Neighbouring copies of one record are one group on either side of the merge, and only the
/// group's first values are compared: the second copy goes with the first before a better list of
/// the other side, and its missing E-value is not met. Of two lists that are no copies each has
/// its own place.
#[test]
fn neighbouring_copies_are_one_group_of_the_merge() {
    type Hits<'a> = &'a [(u32, f64, f64)];
    let nan = f64::NAN;
    // (final hits, input hits, the order where OIDs of one ten are copies, and where none are).
    let cases: [(Hits, Hits, &[u32], &[u32]); 5] = [
        // A group of the final side, of three copies.
        (
            &[
                (11, 1e-9, 60.0),
                (12, 2.0, 20.0),
                (13, 3.0, 19.0),
                (31, 9.0, 9.0),
            ],
            &[(21, 1e-3, 30.0)],
            &[11, 12, 13, 21, 31],
            &[11, 21, 12, 13, 31],
        ),
        // A group of the input.
        (
            &[(11, 1e-3, 30.0), (21, 5.0, 10.0)],
            &[(31, 1e-9, 60.0), (32, 2.0, 20.0)],
            &[31, 32, 11, 21],
            &[31, 11, 32, 21],
        ),
        // The copy goes first by its own values too: nothing changes.
        (
            &[(11, 1e-9, 60.0), (12, 1e-8, 50.0)],
            &[(21, 1e-3, 30.0)],
            &[11, 12, 21],
            &[11, 12, 21],
        ),
        // Copies on both sides are two groups.
        (
            &[(11, 1e-3, 30.0), (21, 5.0, 10.0)],
            &[(12, 1e-9, 60.0), (22, 1e-2, 20.0)],
            &[12, 11, 22, 21],
            &[12, 11, 22, 21],
        ),
        (
            &[(11, 1e-9, 60.0), (12, nan, -1.0), (31, 9.0, 9.0)],
            &[(21, 1e-3, 30.0)],
            &[11, 12, 21, 31],
            &[],
        ),
    ];
    for (final_hits, input_hits, together, apart) in cases {
        let merged = |copies: &dyn Fn(u32, u32) -> bool| -> Vec<u32> {
            let mut list = one_hsp_lists(final_hits);
            if super::merge_align_set(&mut list, one_hsp_lists(input_hits), copies) {
                return Vec::new();
            }
            list.hsplist_array.iter().map(|list| list.oid).collect()
        };
        assert_eq!(merged(&|a, b| a / 10 == b / 10), together, "{final_hits:?}");
        assert_eq!(merged(&|_, _| false), apart, "{final_hits:?}");
    }
}
