//! Damaged copies of the GI-mask files (`.gni`, `.gno`, `.gnd`), of the GI index of a volume
//! (`.?og`) and of the alias file that names the masks, read by `gi_mask::exercise_tests`; the damage
//! and the conditions of a case are those of `seqid_taxid_damaged_tests.rs`.

use std::path::Path;

use super::damaged_files_tests::copy_fixtures;
use super::gi_mask::exercise_tests::read_gi_masks;
use super::seqid_taxid_damaged_tests::sweep;
use super::SeqType;
use crate::utils::test_dir::TempDir;

#[test]
fn damaged_gi_mask_files_never_panic() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb");
    for (from, seqtype, mask, targets) in [
        (
            "gi_mask_read/db/sv4",
            SeqType::Nucleotide,
            "gm1",
            &["gm1.gni", "gm1.gno", "gm1.gnd", "db.nog", "db.nal"][..],
        ),
        (
            "gi_mask_read/db/m09",
            SeqType::Protein,
            "pm1",
            &["pm1.gni", "pm1.gno", "pm1.gnd", "db.00.pog", "db.pal"],
        ),
    ] {
        let dir = TempDir::unique("damaged-gi-mask");
        copy_fixtures(&dir, &tests.join(from), &["db", mask]);
        // The database, its masks and their descriptions.
        sweep(from, &dir, targets, 3, |dir, trace| {
            read_gi_masks(&dir.join("db"), seqtype, mask, trace)
        });
    }
}
