//! The room that a library call's search makes for its files (`restrict_database`,
//! `SeqDb::reserve_on_demand_files`), and blastn's for those of its `-filtering_db` repeat database
//! too (`RepeatFilter::open_before_threads`), before the threads of the call's pool start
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

/// The databases of a list: copies of the fixture `mask_nucl_v4` (its sequence, header and index
/// files), each in a directory of its own (`copies`). Their room (`SeqDb::on_demand_files`: the
/// files that each volume and the taxonomy database may open, 11 for each volume and 2) passes the
/// table of 64 descriptors that the process starts with: the room grows the table, before the
/// threads start or, made after, while they run. The room of one copy (13) stays inside it.
const COPIES: usize = 10;

/// The first 120 letters of the fixture's first sequence (OID 0): one hit in each copy (NCBI
/// BLAST+ 2.17.0 `blastn -outfmt 6`, one line for each copy).
const QUERY: &[u8] = b"ACCGCTTCGTATTGGCTGAGACAGACCTCGCACCGCGCTGCGCCATTTTTGACCTTGGATTCGAGAAGTGGGCTATCTTGACATAACTGTTTTGGCGCATACGATCTCCGCCCGGAGGAT";

/// `count` copies of the fixture `mask_nucl_v4`, each in a directory of its own, which lives as
/// long as the first value, and the list of their names, separated by spaces.
fn copies(count: usize) -> (Vec<TempDir>, String) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/mask_nucl_v4");
    let base = source.file_name().expect("a file name").to_owned();
    let mut dirs = Vec::new();
    let mut names = Vec::new();
    for _ in 0..count {
        let dir = TempDir::unique("call-files");
        for ext in ["nin", "nsq", "nhr"] {
            let mut file = base.clone();
            file.push(format!(".{ext}"));
            std::fs::copy(source.with_file_name(&file), dir.join(&file)).expect("copy a file");
        }
        names.push(dir.join(&base).to_str().expect("a UTF-8 path").to_string());
        dirs.push(dir);
    }
    (dirs, names.join(" "))
}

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
    let (_dirs, name) = copies(COPIES);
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

// blastn's `-filtering_db` repeat database was prepared at each query batch's repeat search, in the
// pool of the search, threads and all (#2162, review 6, B1: one of the three preparations made
// while a pool runs): its room grew the table of open files while the threads ran. It opens before
// they start now, and its room holds the files of both databases: one copy against `-db` (13, in
// the table of 64), a list of `COPIES` copies as the repeat database (112 and more beside them).
#[test]
fn a_call_with_threads_makes_the_room_for_its_repeat_database_before_they_start() {
    let test = "a_call_with_threads_makes_the_room_for_its_repeat_database_before_they_start";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let (_main_dirs, main) = copies(1);
    let (_repeat_dirs, repeat) = copies(COPIES);
    let query = [FastaRecord::new("query", b"", QUERY)];
    let search = validate(
        Program::Blastn,
        &["-num_threads", "4", "-filtering_db", repeat.as_str()],
    )
    .expect("the options");
    let before = table_size();
    *TABLE_AT_THREAD_START.lock().expect("the note") = Some(0);
    let outcome =
        run_collect(&search, Inputs::database(&query, &main), &["6"]).expect("the call searches");
    let at_start = TABLE_AT_THREAD_START
        .lock()
        .expect("the note")
        .take()
        .expect("the note");
    assert!(at_start > 0, "the call's threads did not start");
    // NCBI BLAST+ 2.17.0 (`blastn -db <one copy> -filtering_db "<the copies>" -num_threads 4
    // -outfmt 6`): no hit; the repeat database masks the whole query.
    assert!(
        outcome.hsps.is_empty(),
        "the repeat database masks the query"
    );
    assert!(
        at_start > before,
        "the table of {before} open files had not grown for the repeat database's room when the \
         call's threads started ({at_start})"
    );
    assert_eq!(
        table_size(),
        at_start,
        "the table of open files grew after the call's threads started at a table of {at_start}"
    );
}
