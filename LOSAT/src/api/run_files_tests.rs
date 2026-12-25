//! The room that a library call's search makes for its files (`restrict_database`,
//! `SeqDb::reserve_on_demand_files`) before the threads of the call's pool start
//! (`utils::threading::with_run_pool`, whose threads start at the call's first search, after that
//! search's preparation of its database), on Linux, in a child process of its own, where no other
//! test opens a file (`lib_child_support`): the table of open files does not grow once the call's
//! threads exist, where Linux makes them wait about 100 ms for its growth (the kernel's
//! `expand_fdtable`).

use std::path::Path;

use super::*;
use crate::api::{validate, Program};
use crate::lib_child_support::{self, table_size};
use crate::utils::test_dir::TempDir;
use crate::utils::threading::TABLE_AT_THREAD_START;

/// The databases of the call: copies of the fixture `mask_nucl_v4` (its sequence, header and index
/// files), each in a directory of its own. Their room (`SeqDb::on_demand_files`: the files that each
/// volume and the taxonomy database may open) passes the table of 64 descriptors that the process
/// starts with: the room grows the table, before the threads start or, made after, while they run.
const COPIES: usize = 10;

/// The first 120 letters of the fixture's first sequence (OID 0): one hit in each copy (NCBI
/// BLAST+ 2.17.0 `blastn -outfmt 6`, one line for each copy).
const QUERY: &[u8] = b"ACCGCTTCGTATTGGCTGAGACAGACCTCGCACCGCGCTGCGCCATTTTTGACCTTGGATTCGAGAAGTGGGCTATCTTGACATAACTGTTTTGGCGCATACGATCTCCGCCCGGAGGAT";

// A library call with threads built its pool, threads and all, before its search opened its
// databases (#2162, review 6, B1): the search made its room while the threads ran, and with 5 to 19
// databases the table of open files grew there, about 0.1 s of waiting where the openings alone
// did not grow it.
#[test]
fn a_call_with_threads_makes_the_room_for_its_files_before_they_start() {
    let test = "a_call_with_threads_makes_the_room_for_its_files_before_they_start";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/mask_nucl_v4");
    let base = source.file_name().expect("a file name").to_owned();
    let mut dirs = Vec::new();
    let mut names = Vec::new();
    for _ in 0..COPIES {
        let dir = TempDir::unique("call-files");
        for ext in ["nin", "nsq", "nhr"] {
            let mut file = base.clone();
            file.push(format!(".{ext}"));
            std::fs::copy(source.with_file_name(&file), dir.join(&file)).expect("copy a file");
        }
        names.push(dir.join(&base).to_str().expect("a UTF-8 path").to_string());
        dirs.push(dir);
    }
    let name = names.join(" ");
    let query = [FastaRecord::new("query", b"", QUERY)];
    let search = validate(Program::Blastn, &["-num_threads", "4"]).expect("the options");
    let before = table_size();
    *TABLE_AT_THREAD_START.lock().expect("the note") = Some(0);
    let outcome =
        run_collect(&search, Inputs::database(&query, &name), &["6"]).expect("the call searches");
    let at_start = TABLE_AT_THREAD_START
        .lock()
        .expect("the note")
        .take()
        .expect("the note");
    assert!(at_start > 0, "the call's threads did not start");
    assert_eq!(outcome.hsps.len(), COPIES, "one hit in each copy");
    assert!(
        at_start > before,
        "the table of {before} open files had not grown for the room when the call's threads \
         started ({at_start})"
    );
    assert_eq!(
        table_size(),
        at_start,
        "the table of open files grew after the call's threads started at a table of {at_start}"
    );
}
