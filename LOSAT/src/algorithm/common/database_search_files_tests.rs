//! The room that a search's preparation of its database makes for the files that the search opens
//! while its threads run (`restrict_database`, `SeqDb::reserve_on_demand_files`), on Linux, each
//! test in a child process of its own, where no other test opens a file (`lib_child_support`):
//! after the preparation, the search's reads of every volume, and the openings of the rest of the
//! room, take descriptors that the process's table of open files already holds, so the table does
//! not grow while the threads run (where Linux makes them wait about 100 ms, the kernel's
//! `expand_fdtable`).

use std::fs::File;
use std::path::Path;

use super::{open_search_database, restrict_database};
use crate::blastinput::db_mask::{DbMaskOption, FilteringAlgorithm, MaskKind};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::lib_child_support::{self, table_size};
use crate::report::archive::RunDiagnostics;
use crate::seqdb::SeqType;
use crate::utils::test_dir::TempDir;

/// The volumes of the search: one database of one volume in each of 40 directories. The room for
/// their files is 444 descriptors (`SeqDb::on_demand_files`), and a database mask opens 2 column
/// files of each volume before it: a room made before the mask's files ends below the table of 512
/// descriptors, and the openings after them cross it.
const VOLUMES: usize = 40;

/// The descriptors that the test takes before it opens the databases (the process's own, and
/// `/dev/null` for the rest), so that the table sizes it meets do not depend on what the process
/// holds.
const FIRST_FREE: usize = 16;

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
/// then `restrict_database` with the database mask `mask`), then reads each volume's sequences and
/// headers, with `lookups` also the lookup of each sequence's Seq-id as the reports make it
/// (`SeqDb::seqid_lookup`), and opens `/dev/null` for the rest of the room: the files that the
/// reads keep open are within the room, and the table of open files does not grow.
fn the_search_opens_its_files_in_the_room(name: &str, mask: Option<&DbMaskOption>, lookups: bool) {
    let own = open_descriptors();
    assert!(own <= FIRST_FREE, "the process holds {own} descriptors");
    let _first: Vec<File> = (own..FIRST_FREE)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    let settings = ApplicationSettings::default();
    let mut db = open_search_database(name.as_bytes(), SeqType::Nucleotide, &settings)
        .expect("the databases open");
    restrict_database(
        &mut db,
        name.as_bytes(),
        None,
        mask,
        crate::seqdb::SearchProfiles::None,
        &mut RunDiagnostics::new(&mut std::io::sink(), None),
        "blastn",
        "blastn",
    )
    .expect("the search's database is prepared");
    assert_eq!(db.volumes().len(), VOLUMES, "one volume for each name");
    let size = table_size();
    let held = open_descriptors();
    let lookup = lookups.then(|| db.seqid_lookup().expect("the lookup of Seq-ids"));
    for ordinal in 0..db.num_oids() {
        db.read_sequence(ordinal).expect("a sequence");
        let set = db.defline_set(ordinal).expect("a header");
        if let Some(lookup) = &lookup {
            // Every holder of the Seq-id: the lookup reaches the ISAMs of every volume, as that
            // of a hit in the last volume does (the first holder stops the lookup).
            let id = set.alignment_id().expect("a parsed Seq-id");
            let holders = lookup.seqid_to_oids(id, true).expect("a lookup");
            assert!(
                holders.len() >= VOLUMES,
                "each copy holds the Seq-id of {ordinal}: {holders:?}"
            );
        }
    }
    let opened = open_descriptors() - held;
    let room = db.on_demand_files(mask.is_some(), crate::seqdb::SearchProfiles::None);
    // The sequence and header files of every volume, and with the lookups an ISAM's two.
    let least = if lookups { 4 * VOLUMES } else { 2 * VOLUMES };
    assert!(
        opened >= least,
        "the reads opened the files of every volume: {opened}"
    );
    assert!(
        opened <= room,
        "the reads keep {opened} files open, more than the room of {room}"
    );
    let rest: Vec<File> = (opened..room)
        .map(|_| File::open("/dev/null").expect("/dev/null"))
        .collect();
    assert_eq!(
        table_size(),
        size,
        "the {opened} files of the reads and {} more of the room, after {held} held, took no \
         growth of the table of {size}",
        rest.len()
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
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let mut dirs = Vec::new();
    let name = copies(MASKED, &MASKED_FILES, &mut dirs);
    the_search_opens_its_files_in_the_room(&name, None, false);
}

// With `-db_soft_mask 11`, the mask's column files of every volume open in the preparation
// (`DbMaskOption::validate_at_open`) and stay open: a room made before them was taken by them, and
// the threads of a search of 38 masked databases waited about 100 ms at the volumes' files.
#[test]
fn a_masked_search_opens_the_files_of_its_volumes_in_the_room() {
    let test = "a_masked_search_opens_the_files_of_its_volumes_in_the_room";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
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

// The reports' lookups of the Seq-ids of a version 4 database made with `-parse_seqids` open an
// ISAM of each volume that they reach, its index and data files, while the threads run: the
// threads of a search of 35 such databases with `-seqidlist` or `-negative_seqidlist` waited about
// 100 ms at them.
#[test]
fn the_lookups_of_a_search_open_their_files_in_the_room() {
    let test = "the_lookups_of_a_search_open_their_files_in_the_room";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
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
