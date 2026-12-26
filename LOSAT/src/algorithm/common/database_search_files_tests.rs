//! The room that a search's preparation of its database makes for the files that the search opens
//! while its threads run (`restrict_database`, `SeqDb::reserve_on_demand_files`), on Linux, each
//! test in a child process of its own, where no other test opens a file (`lib_child_support`):
//! after the preparation, the search's reads of every volume take descriptors that the process's
//! table of open files already holds, so the table does not grow while the threads run (where Linux
//! makes them wait about 100 ms, the kernel's `expand_fdtable`); the reports' lookups of Seq-ids
//! open past the room, as without it.

use std::fs::File;
use std::path::Path;

use super::{open_names_at_formatter, open_search_database, restrict_database};
use crate::blastinput::db_mask::{DbMaskOption, FilteringAlgorithm, MaskKind};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::lib_child_support::{self, table_size};
use crate::report::archive::RunDiagnostics;
use crate::seqdb::{SearchProfiles, SeqType};
use crate::utils::test_dir::TempDir;

/// The volumes of the search: one database of one volume in each of 30 directories. The room for
/// their files (`SeqDb::on_demand_files`: the header and sequence files of each volume, 60, and
/// the masks' files with a database mask) passes the end of the table where the test ends the
/// files that it holds before it.
const VOLUMES: usize = 30;

/// The descriptors that the test takes before it opens the databases (the process's own, and
/// `/dev/null` for the rest).
const FIRST_FREE: usize = 16;

/// The size of the table of open files that holds the descriptors 0 to `n - 1`: Linux's table
/// holds 64 at first and grows to powers of two (the kernel's `alloc_fdtable`).
fn table_holding(n: usize) -> usize {
    n.next_power_of_two().max(64)
}

/// The number of descriptors that the process holds open (`/proc/self/fd`, without the one that
/// lists them).
fn open_descriptors() -> usize {
    std::fs::read_dir("/proc/self/fd")
        .expect("/proc/self/fd")
        .count()
        - 1
}

/// A `-db` value of `VOLUMES` names: copies of the files `exts` of the fixture database `fixture`
/// (`tests/<fixture>.<ext>`), each in a directory of its own, which `dirs` holds for the test.
fn copies(fixture: &str, exts: &[&str], dirs: &mut Vec<TempDir>) -> String {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(fixture);
    let base = source.file_name().expect("a file name").to_owned();
    let mut names = Vec::new();
    for _ in 0..VOLUMES {
        let dir = TempDir::unique("search-files");
        for ext in exts {
            let mut file = base.clone();
            file.push(format!(".{ext}"));
            std::fs::copy(source.with_file_name(&file), dir.join(&file)).expect("copy a file");
        }
        names.push(dir.join(&base).to_str().expect("a UTF-8 path").to_string());
        dirs.push(dir);
    }
    names.join(" ")
}

/// Prepares the search of the nucleotide databases `name` as BLASTN does (`open_search_database`,
/// then `restrict_database` with the database mask `mask`, then the formatter's opening of the
/// names, `open_names_at_formatter`), then reads each volume's sequences and headers: the files
/// that the formatter and the reads open are those that the room counted
/// (`SeqDb::on_demand_files`), no more and no fewer, and the table of open files does not grow.
/// With `lookups`, the lookups of each sequence's Seq-id as the reports make them
/// (`SeqDb::seqid_lookup`) then open their files past the room, which does not count them: they
/// open at their first use for a reported subject, as without the room, and the table grows only
/// to hold them.
///
/// Before the preparation the test opens `/dev/null` until the descriptors held after it (with
/// the files that it opens and keeps, an id mask's columns: `DbMaskOption::validate_at_open`) end
/// one below the end of a table: each file that opens after the preparation but the first takes a
/// descriptor past it, so a room made from a smaller count, or none, leaves those openings to grow
/// the table. The free descriptor below the end, and one below the end of the room's table, take
/// the counts of the descriptors and of the table (`open_descriptors`, `table_size`), which open a
/// file each.
fn the_search_opens_its_files_in_the_room(name: &str, mask: Option<&DbMaskOption>, lookups: bool) {
    let own = open_descriptors();
    assert!(own <= FIRST_FREE, "the process holds {own} descriptors");
    let _first: Vec<File> = (own..FIRST_FREE)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    let settings = ApplicationSettings::default();
    let mut db = open_search_database(name.as_bytes(), SeqType::Nucleotide, &settings)
        .expect("the databases open");
    assert_eq!(db.volumes().len(), VOLUMES, "one volume for each name");
    let choice = mask.map(|mask| mask.algorithm.choice());
    // The files that the preparation opens and keeps: the columns of a mask given by its id, which
    // the count holds with the mask and not without it; a mask given by the name of its algorithm
    // opens them where the search makes its formatter.
    let prepared = match mask {
        Some(mask) if !matches!(mask.algorithm, FilteringAlgorithm::Name(_)) => {
            db.on_demand_files(choice, SearchProfiles::None)
                - db.on_demand_files(None, SearchProfiles::None)
        }
        _ => 0,
    };
    let before = open_descriptors();
    let edge = table_holding(before + prepared + 1);
    let padding: Vec<File> = (before + prepared..edge - 1)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    restrict_database(
        &mut db,
        name.as_bytes(),
        None,
        mask,
        SearchProfiles::None,
        &mut RunDiagnostics::new(&mut std::io::sink(), None),
        "blastn",
        "blastn",
    )
    .expect("the search's database is prepared");
    let held = open_descriptors();
    assert_eq!(
        held,
        edge - 1,
        "the {before} descriptors held before the preparation, its {prepared} files and {} more \
         end one below the end of the table of {edge}",
        padding.len()
    );
    // The count of the room made at the preparation's end (nothing has opened since).
    let room = db.on_demand_files(choice, SearchProfiles::None);
    let size = table_size();
    assert!(
        size > edge && size == table_holding(held + room),
        "the room of {room} after the {held} descriptors held grew the table of {edge} to hold it \
         before the openings after the preparation: {size}"
    );
    assert!(
        held + room < size,
        "a descriptor below the end of the table of {size} is left for the counts"
    );
    // A mask given by the name of its algorithm opens the columns of every volume here.
    open_names_at_formatter(
        &db,
        name.as_bytes(),
        mask,
        "blastn",
        "blastn",
        None,
        None,
        &mut std::io::sink(),
    )
    .expect("the formatter's opening of the names");
    for ordinal in 0..db.num_oids() {
        db.read_sequence(ordinal).expect("a sequence");
        db.defline_set(ordinal).expect("a header");
    }
    // The files that the formatter keeps (a mask's columns, where its name opens them) and the
    // sequence and header files of every volume: the room's count.
    let opened = open_descriptors() - held;
    assert!(
        opened >= 2 * VOLUMES,
        "the reads opened the files of every volume: {opened}"
    );
    assert_eq!(
        opened, room,
        "the formatter and the reads keep {opened} files open, the room counted {room}"
    );
    assert_eq!(
        table_size(),
        size,
        "the {opened} files opened after the preparation, after {held} held, took no growth of \
         the table of {size}"
    );
    if !lookups {
        return;
    }
    let lookup = db.seqid_lookup().expect("the lookup of Seq-ids");
    for ordinal in 0..db.num_oids() {
        // Every holder of the Seq-id: the lookup reaches the ISAMs of every volume, as that of a
        // hit in the last volume does (the first holder stops the lookup).
        let set = db.defline_set(ordinal).expect("a header");
        let id = set.alignment_id().expect("a parsed Seq-id");
        let holders = lookup.seqid_to_oids(id, true).expect("a lookup");
        assert!(
            holders.len() >= VOLUMES,
            "each copy holds the Seq-id of {ordinal}: {holders:?}"
        );
    }
    let all = open_descriptors();
    let looked_up = all - held - opened;
    assert!(
        looked_up >= 2 * VOLUMES,
        "the lookups opened an ISAM's two files of every volume past the room: {looked_up}"
    );
    // The table that the files held need, with the file that the count of the table opens: the
    // room ends below the lookups' files and grew the table no further than they do.
    assert_eq!(
        table_size(),
        table_holding(all + 1),
        "the {all} descriptors held after the lookups need the table, not the room of {room} \
         after {held}"
    );
}

/// The database `mask_nucl_v4` (version 4, a mask column of the algorithms 11 and 30).
const MASKED: &str = "seqdb/db/mask_nucl_v4";
const MASKED_FILES: [&str; 6] = ["nin", "nsq", "nhr", "naa", "nab", "nac"];

// A search of 30 databases with 4 threads opened its 64th descriptor (a volume's header file) at
// its first report, after its threads started, and every thread waited about 100 ms there (ws
// p4ab row bnn30t4 of #2162).
#[test]
fn a_search_opens_the_files_of_its_volumes_in_the_room() {
    let test = "a_search_opens_the_files_of_its_volumes_in_the_room";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let mut dirs = Vec::new();
    let name = copies(MASKED, &MASKED_FILES, &mut dirs);
    the_search_opens_its_files_in_the_room(&name, None, false);
}

// With `-db_soft_mask 11`, the mask's column files of every volume open in the preparation
// (`DbMaskOption::validate_at_open`) and stay open: the count holds the columns not yet open, and
// the room made after them holds the volumes' files (the threads of a search of 38 masked
// databases waited about 100 ms at those files where it did not).
#[test]
fn a_masked_search_opens_the_files_of_its_volumes_in_the_room() {
    let test = "a_masked_search_opens_the_files_of_its_volumes_in_the_room";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let mut dirs = Vec::new();
    let name = copies(MASKED, &MASKED_FILES, &mut dirs);
    let mask = DbMaskOption {
        kind: MaskKind::Soft,
        algorithm: FilteringAlgorithm::parse(b"11"),
    };
    the_search_opens_its_files_in_the_room(&name, Some(&mask), false);
}

// With a mask given by the name of its algorithm (`-db_soft_mask 30:`, the name of the algorithm 30
// of `mask_nucl_v4`: `seqdb::mask_tests`), the mask's column files of every volume open where the
// search makes its formatter, after the room (NCBI resolves the name there): the room counts them.
#[test]
fn a_search_masked_by_name_opens_the_mask_files_in_the_room() {
    let test = "a_search_masked_by_name_opens_the_mask_files_in_the_room";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let mut dirs = Vec::new();
    let name = copies(MASKED, &MASKED_FILES, &mut dirs);
    let mask = DbMaskOption {
        kind: MaskKind::Soft,
        algorithm: FilteringAlgorithm::parse(b"30:"),
    };
    assert!(matches!(mask.algorithm, FilteringAlgorithm::Name(_)));
    the_search_opens_its_files_in_the_room(&name, Some(&mask), false);
}

// The reports' lookups of the Seq-ids of a version 4 database made with `-parse_seqids` open an
// ISAM of each volume that they reach, its index and data files, at their first use for a reported
// subject, which the room made before the threads start cannot know: a room that counted them
// for every volume grew the table past the files of a search whose hits did not reach every
// volume (#2162, review 7, B-1). The room ends below them, and they grow the table only as their
// files need it, as they do without the room.
#[test]
fn the_lookups_of_the_reports_open_their_files_past_the_room() {
    let test = "the_lookups_of_the_reports_open_their_files_past_the_room";
    if !lib_child_support::in_child_of_small_process(module_path!(), test) {
        return;
    }
    let mut dirs = Vec::new();
    let name = copies(
        "db_search/idlist/n4",
        &["nin", "nsq", "nhr", "nni", "nnd", "nsi", "nsd", "nog"],
        &mut dirs,
    );
    the_search_opens_its_files_in_the_room(&name, None, true);
}
