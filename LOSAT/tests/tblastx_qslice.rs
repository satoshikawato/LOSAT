//! The unit scan of TBLASTX in slices of the query group (`LOSAT_X_TBXQSLICE`,
//! `src/algorithm/tblastx/x_tbx_qslice.rs`, module doc) on whole searches.
//!
//! The switch is a value switch of the strict set (`src/utils/xswitch.rs`): on unless it is `0`;
//! its number is the most letters of a slice (`1` gives the built-in). It acts on x86-64 and
//! aarch64 (on other targets every search runs the unsliced scan).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:500-516
//! NCBI scans each subject range once with the whole query's table; the path scans it once per
//! slice, with the same hits in the same order on each diagonal (the module's argument), so the
//! property under test is that the report does not depend on it. That reports equal NCBI's is the
//! business of the fixture comparisons. The input (150,000 bases of MelaMJNV against 150,000 of
//! PemoMJNVA) has frames of about 50,000 letters, below the built-in, so the default cuts nothing
//! and `=4096` cuts each group into about 13 slices: the tests compare `=4096` (with the compact
//! records and with today's lists, with the reference table builder, with `LOSAT_X_TBXEXTBATCH` and
//! `LOSAT_X_TBXPREFETCH` on every unit) and the default with `=0`; the reach rows (`LOSAT_X_REACH`,
//! `tests/reach_support`) show that the groups were cut.

use crate::support::{GenomePieces, Reach};

const SLICES: (&str, &str) = ("LOSAT_X_TBXQSLICE", "4096");
const OFF: (&str, &str) = ("LOSAT_X_TBXQSLICE", "0");
/// Today's `InitHSP` lists instead of the compact records (`run_unit_sliced`).
const FULL_LISTS: (&str, &str) = ("LOSAT_X_SEEDCOMPACT", "0");
/// The batched extensions on every unit of 2 Ki letters or more.
const BATCHED: (&str, &str) = ("LOSAT_X_TBXEXTBATCH", "2");
/// The prefetch on every table of 2 KiB or more.
const PREFETCH: (&str, &str) = ("LOSAT_X_TBXPREFETCH", "2");
/// The bases of each piece: frames of about 50,000 letters, so the unit path runs.
const BASES: usize = 150_000;

#[test]
fn sliced_units_give_the_same_report() {
    let inputs = GenomePieces::new("losat-tblastx-qslice", BASES, BASES);
    for threads in [1, 2] {
        let (off, _) = inputs.tblastx(threads, &[OFF]);
        assert!(!off.is_empty(), "threads {threads}: no hits");
        for switches in [
            &[SLICES][..],
            &[SLICES, FULL_LISTS][..],
            &[SLICES, BATCHED][..],
            &[SLICES, PREFETCH][..],
            &[][..],
        ] {
            // `=4096` cuts each group on x86-64 and aarch64; the default cuts nothing on this input.
            let reach = Reach::new("slices");
            let mut arm: Vec<(&str, &str)> = switches.to_vec();
            arm.push(reach.var());
            let (report, _) = inputs.tblastx(threads, &arm);
            assert_eq!(report, off, "threads {threads} {switches:?}: against =0");
            let sides = reach.sides("LOSAT_X_TBXQSLICE");
            assert_eq!(
                sides.0,
                cfg!(any(target_arch = "x86_64", target_arch = "aarch64"))
                    && switches.contains(&SLICES),
                "threads {threads} {switches:?}: sides {sides:?}"
            );
        }
    }
}
