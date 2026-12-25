//! The count of the files that a search of a database opens whatever its hits
//! (`SeqDb::on_demand_files`) against the files that the reads of every sequence and header open,
//! with a database mask also the reads of the masks of every sequence, on Linux, in a child
//! process of its own, where no other test opens a file (`lib_child_support`): the count is those
//! files, no more and no fewer, for each form of the database (version 4 or 5, made with
//! `-parse_seqids` or not, mask columns or GI masks, whose `.nog` each volume's reads open). The
//! lookups of Seq-ids and the taxonomy database, which open at their first use for a reported
//! subject, are neither read here nor counted.

use std::path::Path;

use super::{MaskChoice, SearchPath, SearchProfiles, SeqDb, SeqType};
use crate::lib_child_support;

/// The number of descriptors that the process holds open (`/proc/self/fd`, without the one that
/// lists them).
fn open_descriptors() -> usize {
    std::fs::read_dir("/proc/self/fd")
        .expect("/proc/self/fd")
        .count()
        - 1
}

/// The count (`SeqDb::on_demand_files` with `mask`) of the nucleotide database `name` of the
/// directory `tests/<dir>`, opened along that directory, and the files that the reads of each of
/// its sequences and headers then open, with `mask` also the reads of the masks of each sequence
/// for that algorithm, as a search reads them (whose table opens the volumes' mask columns where it is built).
fn counted_and_opened(dir: &str, name: &str, mask: Option<MaskChoice<'_>>) -> (usize, usize) {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(dir);
    let search = SearchPath::new(&dir, None, None);
    let db =
        SeqDb::open_in(name.as_bytes(), SeqType::Nucleotide, &search).expect("the database opens");
    let count = db.on_demand_files(mask, SearchProfiles::None);
    let before = open_descriptors();
    let ids = if let Some(mask) = mask {
        let table = db.mask_algorithms().expect("the algorithms");
        mask.id_in(Some(table)).into_iter().collect()
    } else {
        Vec::new()
    };
    for oid in 0..db.num_oids() {
        db.read_sequence(oid).expect("a sequence");
        db.defline_set(oid).expect("a header");
        let at = db.locate_oid(oid).expect("the place of a sequence");
        for &id in &ids {
            db.mask_ranges_at(at, id).expect("the masks of a sequence");
        }
    }
    (count, open_descriptors() - before)
}

// The room made before a search's threads start counted 11 files for each volume and 2 for every
// form of the database (#2162, review 7, B-1), more than the search opens: in a process with a
// thread of its own, the table of open files grew where the search's files did not reach.
#[test]
fn the_count_is_the_files_that_the_reads_open() {
    let test = "the_count_is_the_files_that_the_reads_open";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    let forms: [(&str, &str, &str, Option<MaskChoice<'_>>); 7] = [
        ("version 4, two volumes", "seqdb/db", "mask_nucl_mv", None),
        (
            "version 4, mask columns",
            "seqdb/db",
            "mask_nucl_mv",
            Some(MaskChoice::Id(11)),
        ),
        ("version 4, -parse_seqids", "db_search/idlist", "n4", None),
        ("version 5, -parse_seqids", "db_search/idlist", "n", None),
        (
            "version 4, GI masks",
            "seqdb/gi_mask_read/db/g01",
            "db",
            Some(MaskChoice::Id(0)),
        ),
        (
            "version 5, GI masks",
            "seqdb/gi_mask_read/db/m01",
            "db",
            Some(MaskChoice::Id(1)),
        ),
        (
            "version 5, GI masks not read",
            "seqdb/gi_mask_read/db/m01",
            "db",
            None,
        ),
    ];
    let differ: Vec<String> = forms
        .iter()
        .filter_map(|&(form, dir, name, mask)| {
            let (count, opened) = counted_and_opened(dir, name, mask);
            (count != opened).then(|| format!("{form}: counted {count}, opened {opened}"))
        })
        .collect();
    assert!(
        differ.is_empty(),
        "the count differs from the files that the reads open: {differ:?}"
    );
}

/// The count (`SeqDb::on_demand_files`, without a mask) of a copy of `mask_nucl_v4` (version 4,
/// one volume) whose files are those of `exts` only, and the files that the check of the first
/// headers (`SeqDb::has_parsed_seqids`, which skips a header file that it does not find) and the
/// reads of each sequence and header then open, where they succeed.
fn counted_and_opened_without(exts: &[&str]) -> (usize, usize) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/mask_nucl_v4");
    let dir = crate::utils::test_dir::TempDir::unique("on-demand-files");
    for ext in exts {
        let file = format!("mask_nucl_v4.{ext}");
        std::fs::copy(source.with_file_name(&file), dir.join(&file)).expect("copy a file");
    }
    let search = SearchPath::new(&dir, None, None);
    let db =
        SeqDb::open_in(b"mask_nucl_v4", SeqType::Nucleotide, &search).expect("the database opens");
    let count = db.on_demand_files(None, SearchProfiles::None);
    let before = open_descriptors();
    db.has_parsed_seqids()
        .expect("the check of the first headers");
    for oid in 0..db.num_oids() {
        let _ = db.read_sequence(oid);
        let _ = db.defline_set(oid);
    }
    (count, open_descriptors() - before)
}

// The count held each volume's header file and sequence file whether or not it was on disk
// (#2162, ENG3Z2B (a)): a file that is not there opens nowhere, so the room passed the files that
// the search opens by one for each missing file.
#[test]
fn the_count_holds_only_the_files_on_disk() {
    let test = "the_count_holds_only_the_files_on_disk";
    if !lib_child_support::in_child(module_path!(), test, &[]) {
        return;
    }
    for (missing, exts) in [("nhr", ["nin", "nsq"]), ("nsq", ["nin", "nhr"])] {
        assert_eq!(
            counted_and_opened_without(&exts),
            (1, 1),
            "without the .{missing}: counted, opened"
        );
    }
}
