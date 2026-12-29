//! Damaged copies of the files of a MegaBLAST index (`.shd`, `.NN.idx`), read by `exercise_tests.rs`;
//! the damage and the conditions of a case are those of `seqdb/seqid_taxid_damaged_tests.rs`.

use super::exercise_tests::{index_files, read_index};
use crate::seqdb::seqid_taxid_damaged_tests::sweep_with;
use crate::utils::test_dir::TempDir;

#[test]
fn damaged_index_files_never_panic() {
    for (name, files) in index_files() {
        let dir = TempDir::unique("damaged-dbindex");
        for (file, bytes) in &files {
            std::fs::write(dir.join(file), bytes).unwrap();
        }
        let targets: Vec<&str> = files.iter().map(|(file, _)| file.as_str()).collect();
        sweep_with((64, 400), name, &dir, &targets, 1, read_index);
    }
}
