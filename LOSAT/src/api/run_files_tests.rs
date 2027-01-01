//! The room that a library call's search makes for its files (`restrict_database`,
//! `SeqDb::reserve_on_demand_files`), and blastn's for those of its `-filtering_db` repeat database
//! too (`RepeatFilter::open_before_threads`), before the threads of the call's pool start
//! (`utils::threading::with_run_pool`, whose threads start at the call's first search, after that
//! search's preparation of its database), on Linux, in a child process of its own, where no other
//! test opens a file (`lib_child_support`): the table of open files does not grow once the call's
//! threads exist, where Linux makes them wait about 100 ms for its growth (the kernel's
//! `expand_fdtable`); in a process with a thread of its own, the table grows only where the files
//! that the search opens whatever its hits reach past it. The room of an RPS search is tested
//! with rpsblast's own `run` in such a process, not with a library call.

use std::fs::File;
use std::path::Path;

use super::*;
use crate::api::{validate, Program};
use crate::lib_child_support::{self, table_size};
use crate::utils::test_dir::TempDir;
use crate::utils::threading::TABLE_AT_THREAD_START;

/// The databases of a list: copies of the fixture `PLAIN`, each in a directory of its own
/// (`copies`). Their room (`SeqDb::on_demand_files`: the header and sequence files of each volume,
/// 44), beside their 22 index files, passes the table of 64 descriptors that the process starts
/// with: the room grows the table, before the threads start or, made after, while they run. The
/// room of one copy (2, beside its index file) stays inside it.
const COPIES: usize = 22;

/// The copies of a call whose files stay inside the table of 64 (`the_calls_keep_the_table`):
/// their index, header and sequence files (30) beside the process's own. The room that counted 11
/// files for each volume and 2 (112) passed it.
const STAY: usize = 10;

/// A database of one volume under the crate's directory, and the extensions of its files.
struct Fixture {
    path: &'static str,
    exts: &'static [&'static str],
}

/// `mask_nucl_v4` (version 4, without `-parse_seqids`): its sequence, header and index files.
const PLAIN: Fixture = Fixture {
    path: "tests/seqdb/db/mask_nucl_v4",
    exts: &["nin", "nsq", "nhr"],
};

/// `n4` (version 4, made with `-parse_seqids`): with its lookups' ISAMs and its `.nog`.
const PARSED: Fixture = Fixture {
    path: "tests/db_search/idlist/n4",
    exts: &["nin", "nsq", "nhr", "nni", "nnd", "nsi", "nsd", "nog"],
};

/// `deltatest` (an RPS database of `makeprofiledb`, with `.freq`): the files that rpsblast reads.
const PROFILES: Fixture = Fixture {
    path: "tests/db_search/delta/deltatest",
    exts: &[
        "pin", "phr", "psq", "psi", "psd", "rps", "loo", "aux", "freq",
    ],
};

/// The first 120 letters of the fixture's first sequence (OID 0): one hit in each copy (NCBI
/// BLAST+ 2.17.0 `blastn -outfmt 6`, one line for each copy).
const QUERY: &[u8] = b"ACCGCTTCGTATTGGCTGAGACAGACCTCGCACCGCGCTGCGCCATTTTTGACCTTGGATTCGAGAAGTGGGCTATCTTGACATAACTGTTTTGGCGCATACGATCTCCGCCCGGAGGAT";

/// `count` copies of `fixture`, each in a directory of its own, which lives as long as the first
/// value, and the list of their names, separated by spaces.
fn copies(fixture: &Fixture, count: usize) -> (Vec<TempDir>, String) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join(fixture.path);
    let base = source.file_name().expect("a file name").to_owned();
    let mut dirs = Vec::new();
    let mut names = Vec::new();
    for _ in 0..count {
        let dir = TempDir::unique("call-files");
        for ext in fixture.exts {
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
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let (_dirs, name) = copies(&PLAIN, COPIES);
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
// they start now, and the table holds the larger of its room and that of `-db`: one copy against
// `-db` (its room of 2 beside its index file, in the table of 64), a list of `COPIES` copies as the
// repeat database (their room of 44, beside the 23 index files, past it).
#[test]
fn a_call_with_threads_makes_the_room_for_its_repeat_database_before_they_start() {
    let test = "a_call_with_threads_makes_the_room_for_its_repeat_database_before_they_start";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let (_main_dirs, main) = copies(&PLAIN, 1);
    let (_repeat_dirs, repeat) = copies(&PLAIN, COPIES);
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

/// The number of descriptors that the process holds open (`/proc/self/fd`, without the one that
/// lists them).
fn open_descriptors() -> usize {
    std::fs::read_dir("/proc/self/fd")
        .expect("/proc/self/fd")
        .count()
        - 1
}

/// A thread of the process's own (a host's idle thread), which shares its table of open files,
/// parked until the first value drops.
fn host_thread() -> (std::sync::mpsc::Sender<()>, std::thread::JoinHandle<()>) {
    let (stop, parked) = std::sync::mpsc::channel::<()>();
    let host = std::thread::spawn(move || {
        let _ = parked.recv();
    });
    (stop, host)
}

/// The hits of a call with one thread of its own (`-num_threads 1`) against `count` copies of
/// `fixture` for `query`, with `-outfmt 6`.
fn call_with_one_thread(fixture: &Fixture, count: usize, query: &[u8]) -> usize {
    let (_dirs, name) = copies(fixture, count);
    let query = [FastaRecord::new("query", b"", query)];
    let search = validate(Program::Blastn, &["-num_threads", "1"]).expect("the options");
    run_collect(&search, Inputs::database(&query, &name), &["6"])
        .expect("the call searches")
        .hsps
        .len()
}

/// In a process with a thread of its own (parked until the end, as a host's idle thread), calls
/// with one thread (`call_with_one_thread`), each of `hits` hits in each copy, keep the table of
/// 64 descriptors that the process starts with: against `STAY` copies of `fixture`, and against as
/// many as end the files that the search opens whatever its hits (each volume's index, header and
/// sequence files) at the end of the table, after the process's descriptors and `/dev/null` for
/// the rest. A count of one file more for each volume, or one more for the search, grows the
/// table.
fn the_calls_keep_the_table(fixture: &Fixture, query: &[u8], hits: usize) {
    let (stop, host) = host_thread();
    let before = table_size();
    assert_eq!(before, 64, "the process starts with the table of 64");
    assert_eq!(
        call_with_one_thread(fixture, STAY, query),
        hits * STAY,
        "{hits} hits in each of {STAY} copies"
    );
    assert_eq!(
        table_size(),
        before,
        "the call against {STAY} copies grew the table of {before}"
    );
    let own = open_descriptors();
    let edge = (before - own) / 3;
    let _rest: Vec<File> = (own..before - 3 * edge)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    assert_eq!(
        call_with_one_thread(fixture, edge, query),
        hits * edge,
        "{hits} hits in each of {edge} copies"
    );
    assert_eq!(
        table_size(),
        before,
        "the call against {edge} copies, whose files end at the end of the table after {} held, \
         grew the table of {before}",
        before - 3 * edge
    );
    drop(stop);
    host.join().expect("the host's thread");
}

// A library call from a process that has a thread of its own (a Jupyter kernel, a Rust host with
// its own runtime), even with `-num_threads 1`, grows a table of open files that two threads
// share, and Linux makes it wait about 0.1 s there (#2162, review 7, B-1): its room counted 11
// files for each volume and 2, more than its search opens, and grew the table of 64 where the
// search's own files did not reach its end. The room counts the files that the search opens
// whatever its hits (`SeqDb::on_demand_files`): the table grows only where those reach past it.
#[test]
fn a_call_in_a_host_with_a_thread_grows_the_table_only_where_its_files_need_it() {
    let test = "a_call_in_a_host_with_a_thread_grows_the_table_only_where_its_files_need_it";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    the_calls_keep_the_table(&PLAIN, QUERY, 1);
}

// The reports' lookups of Seq-ids (the ISAMs of a database made with `-parse_seqids`) open at
// their first use for a reported subject: a search without hits opens none, and the room, which
// does not count them, keeps the table where the search's own files keep it.
#[test]
fn a_call_in_a_host_with_a_thread_and_no_hit_makes_no_room_for_the_lookups() {
    let test = "a_call_in_a_host_with_a_thread_and_no_hit_makes_no_room_for_the_lookups";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    // NCBI BLAST+ 2.17.0 (`blastn -db n4 -outfmt 6` with this query): no hit.
    the_calls_keep_the_table(&PARSED, QUERY, 0);
}

// The room of blastn's `-filtering_db` repeat database held its files and the files that the
// search's own database had not opened yet, their sum (#2162, ENG3Z2B): in the first query batch
// the first repeat search closes the repeat database's files before the search's scan opens its
// own database's, so a call in a process with a thread of its own grew the table of 64 where the
// files never reached its end together (`RepeatFilter::open_before_threads`). The table holds the
// larger of the two rooms: `edge` copies against `-db` whose index, header and sequence files end
// at the end of the table after the process's descriptors and `/dev/null` for the rest, and one
// copy as the repeat database (its index file, then its room of 2, inside the room of `-db`); the
// sum (3 files more) passed it.
#[test]
fn a_call_in_a_host_with_a_thread_holds_the_larger_room_of_its_two_databases() {
    let test = "a_call_in_a_host_with_a_thread_holds_the_larger_room_of_its_two_databases";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let (stop, host) = host_thread();
    let before = table_size();
    assert_eq!(before, 64, "the process starts with the table of 64");
    // A first call against one copy, with one as the repeat database, keeps the table and leaves
    // open what a call leaves open in the process.
    assert_eq!(
        call_with_repeat_database(1),
        0,
        "the repeat database masks the query"
    );
    assert_eq!(
        table_size(),
        before,
        "the call against one copy grew the table"
    );
    let own = open_descriptors();
    let edge = (before - own) / 3;
    // With 3 copies or more the scan's files (3 for each) are also dev's peak, which opens the
    // files at their first use: in the repeat search's phase it holds each copy's index and header
    // file and the repeat database's 3, fewer; the table stays at dev's size.
    assert!(edge >= 3, "{edge} copies");
    let _rest: Vec<File> = (own..before - 3 * edge)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    assert_eq!(
        call_with_repeat_database(edge),
        0,
        "the repeat database masks the query"
    );
    assert_eq!(
        table_size(),
        before,
        "the call against {edge} copies with one copy as the repeat database, whose files end at \
         the end of the table after {} held, grew the table of {before}",
        before - 3 * edge
    );
    drop(stop);
    host.join().expect("the host's thread");
}

/// The hits of a call with one thread of its own (`-num_threads 1`) against `count` copies of
/// `PLAIN`, with one copy as the `-filtering_db` repeat database, for `QUERY`, with `-outfmt 6`.
/// NCBI BLAST+ 2.17.0 (`blastn -db <one copy> -filtering_db <one copy> -num_threads 1 -outfmt 6`):
/// no hit; the repeat database masks the whole query.
fn call_with_repeat_database(count: usize) -> usize {
    let (_main_dirs, main) = copies(&PLAIN, count);
    let (_repeat_dirs, repeat) = copies(&PLAIN, 1);
    let query = [FastaRecord::new("query", b"", QUERY)];
    let search = validate(
        Program::Blastn,
        &["-num_threads", "1", "-filtering_db", repeat.as_str()],
    )
    .expect("the options");
    run_collect(&search, Inputs::database(&query, &main), &["6"])
        .expect("the call searches")
        .hsps
        .len()
}

/// Runs `rpsblast -num_threads 1 -outfmt 6` against `count` copies of `PROFILES`, in this process,
/// for a query without a hit (NCBI BLAST+ 2.17.0: no line).
fn rpsblast_without_a_hit(count: usize) {
    let (_dirs, name) = copies(&PROFILES, count);
    let dir = TempDir::unique("rps-call-files");
    let (query, out) = (dir.join("q.faa"), dir.join("out"));
    std::fs::write(&query, ">q\nGGGGGGGGGGSSSSSSSSSSGGGGGGGGGGSSSSSSSSSS\n").expect("the query");
    let argv: [std::ffi::OsString; 12] = [
        "losat".into(),
        "rpsblast".into(),
        "-query".into(),
        query.into_os_string(),
        "-db".into(),
        name.into(),
        "-out".into(),
        out.clone().into_os_string(),
        "-outfmt".into(),
        "6".into(),
        "-num_threads".into(),
        "1".into(),
    ];
    let crate::cli::Cli {
        command: crate::cli::Commands::Rpsblast(args),
        ..
    } = crate::cli::try_parse_from(argv).expect("the options")
    else {
        panic!("not rpsblast");
    };
    let settings = crate::blastinput::ncbi_environment::ApplicationSettings::default();
    crate::algorithm::rpsblast::run(args, settings).expect("the search");
    assert_eq!(std::fs::read(&out).expect("the report"), b"", "no hit");
}

// rpsblast's room counted three profile files for each volume (#2162, review 8, B-1), where its
// search holds one for the whole database, the `.freq` of the volume that it searches: in a
// process with a thread of its own, the table of open files grew where the search's files did not
// reach its end. Against V = 10 copies LOSAT before the room holds, after the H descriptors held
// before the search, its `-out` file, each volume's index and header files, one `.freq` and, while
// it is read, one `.rps`: H + 1 + 2V + 2 = 64 with H = 41, the whole table (with H = 3 it needs a
// limit of 26 open files, and fails at 25). The room is made while the `-query` file is open too
// and ends there: H + 2 + V + (V + 1) = 64; that of three files for each volume, with 4V for the
// last part, ended at 93 and grew the table.
#[test]
fn rpsblast_in_a_host_with_a_thread_makes_room_for_one_profile_file() {
    const VOLUMES: usize = 10;
    let test = "rpsblast_in_a_host_with_a_thread_makes_room_for_one_profile_file";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let (stop, host) = host_thread();
    let before = table_size();
    assert_eq!(before, 64, "the process starts with the table of 64");
    // A first search leaves open what a search leaves open in the process.
    rpsblast_without_a_hit(1);
    assert_eq!(
        table_size(),
        before,
        "the search of one copy grew the table"
    );
    let held = before - (1 + 2 * VOLUMES + 2);
    let own = open_descriptors();
    assert!(own <= held, "the process holds {own} descriptors");
    let _rest: Vec<File> = (own..held)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    rpsblast_without_a_hit(VOLUMES);
    assert_eq!(
        table_size(),
        before,
        "the search of {VOLUMES} copies, whose files end at the end of the table after {held} \
         held, grew the table of {before}"
    );
    drop(stop);
    host.join().expect("the host's thread");
}
