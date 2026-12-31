use super::*;
use crate::algorithm::pssm_search::lookup::build_pssm_lookup;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::core::blast_util::BLASTAA_SIZE;

/// The initial HSPs (query and subject offset of the word, ungapped alignment) of `word_finder`
/// with a table of its own: one-hit (`window` 0) or two-hit, those of `word_cutoff` or more. The
/// diagonal table stands at `diag_offset`, as after other subjects.
fn init_hsps(
    rows: &QueryPssm,
    subject: &[u8],
    window: i32,
    diag_offset: i32,
    word_cutoff: i32,
    ranges: Option<&[(i32, i32)]>,
) -> Vec<(i32, i32, BlastpUngappedData)> {
    let lookup = BlastpRuntimeLookup::Aa(build_pssm_lookup(rows, 3, 11));
    let karlin = KarlinParams {
        lambda: 0.267,
        k: 0.041,
        h: 0.14,
        alpha: 1.9,
        beta: -30.0,
    };
    let prelim = PssmPrelim {
        rows,
        lookup: &lookup,
        word_size: 3,
        window,
        x_dropoff: 16,
        word_cutoff,
        hit_cutoff: 30,
        gap_open: 11,
        gap_extend: 1,
        x_drop_gapped: 38,
        karlin: &karlin,
        stats: EvalueStats::new(None, 1),
        prelim_evalue: 10.0,
        link: None,
        subject_besthit: false,
    };
    let raw: Vec<u8> = [&[0], subject, &[0]].concat();
    let mut found = Vec::new();
    prelim.word_finder(
        &mut found,
        &mut [OffsetPair::default(); 64],
        &mut [DiagStruct::clear(window); 256],
        255,
        diag_offset,
        &raw[1..],
        subject,
        subject.len(),
        ranges,
    );
    found
        .iter()
        .map(|hsp| (hsp.q_off, hsp.s_off, hsp.ungapped))
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-509, 762-772
// The word finders with a PSSM scan the subject's ranges (`-lcase_masking`): no word inside its
// lower-case letters starts an alignment, and an extension from a word outside them goes through
// them as it does through the others.
#[test]
fn a_pssm_word_finder_scans_the_ranges_and_extends_past_them() {
    // Query letters 1..=20 at offsets 0..20; the subject holds them at offsets 30..50, among X.
    let mut rows = vec![[-4i32; BLASTAA_SIZE]; 20];
    for (pos, row) in rows.iter_mut().enumerate() {
        row[pos + 1] = 5;
    }
    let rows = QueryPssm::new(rows);
    let mut subject = [21u8; 60];
    for (letter, place) in (1..).zip(&mut subject[30..50]) {
        *place = letter;
    }
    let aligned = BlastpUngappedData {
        q_start: 0,
        s_start: 30,
        length: 20,
        score: 100,
    };
    for (window, first, after_run) in [(0, 0, 11), (40, 3, 14)] {
        let whole = init_hsps(&rows, &subject, window, window, 30, None);
        assert_eq!(whole, [(first, 30 + first, aligned)], "window {window}");
        assert_eq!(
            init_hsps(&rows, &subject, window, window, 30, Some(&[(0, 60)])),
            whole,
            "window {window}: one range of the whole subject"
        );
        // Letters 31 to 42 in lower case: the scan starts again at the last of them.
        assert_eq!(
            init_hsps(
                &rows,
                &subject,
                window,
                window,
                30,
                Some(&[(0, 30), (41, 60)])
            ),
            [(after_run, 30 + after_run, aligned)],
            "window {window}: a run at the start of the alignment"
        );
        assert!(
            init_hsps(
                &rows,
                &subject,
                window,
                window,
                30,
                Some(&[(0, 30), (49, 60)])
            )
            .is_empty(),
            "window {window}: the whole alignment in lower case"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:551-603, 681-802
// NCBI has one word finder for a whole subject and for its ranges. The one-hit rule of LOSAT's
// stands twice (`word_finder`, `word_finder_ranges`): one range of the whole subject finds what the
// scan without ranges finds, on a used diagonal table, over diagonals with several hits, and at
// each score as the cutoff.
#[test]
fn a_pssm_word_finder_finds_the_same_with_one_range_of_the_whole_subject() {
    const QUERY: usize = 60;
    let mut state = 20_261_231_u64;
    let mut below = |bound: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % bound
    };
    let query: Vec<u8> = (0..QUERY).map(|_| 1 + below(20) as u8).collect();
    let mut rows = vec![[0i32; BLASTAA_SIZE]; QUERY];
    for (row, &letter) in rows.iter_mut().zip(&query) {
        row.fill_with(|| below(5) as i32 - 4);
        row[letter as usize] = 5 + below(4) as i32;
    }
    let rows = QueryPssm::new(rows);
    let mut subject: Vec<u8> = (0..2000).map(|_| 1 + below(20) as u8).collect();
    for start in [100, 163, 700, 1201, 1935] {
        // A copy of the query with about one letter in four changed.
        for (place, &letter) in subject[start..].iter_mut().zip(&query) {
            if below(4) > 0 {
                *place = letter;
            }
        }
    }
    let one_range = [(0, subject.len() as i32)];
    for window in [0, 40] {
        let found = |cutoff, ranges| init_hsps(&rows, &subject, window, 5000, cutoff, ranges);
        let all = found(20, None);
        let diagonals: std::collections::BTreeSet<i32> =
            all.iter().map(|&(q, s, _)| s - q).collect();
        assert!(diagonals.len() > 4, "window {window}: {all:?}");
        let mut cutoffs: Vec<i32> = all.iter().map(|&(_, _, hit)| hit.score).collect();
        cutoffs.push(20);
        for cutoff in cutoffs {
            assert_eq!(
                found(cutoff, Some(&one_range)),
                found(cutoff, None),
                "window {window}, cutoff {cutoff}"
            );
        }
    }
}
