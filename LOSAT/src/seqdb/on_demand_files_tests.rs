//! The count of the files that a search of a database opens whatever its hits
//! (`SeqDb::on_demand_files`) against the files that the reads of every sequence and header open,
//! with a database mask also the reads of the masks of every sequence, on Linux, in a child
//! process of its own, where no other test opens a file (`lib_child_support`): the count is those
//! files, no more and no fewer, for each form of the database (version 4 or 5, made with
//! `-parse_seqids` or not, mask columns or GI masks, whose `.nog` each volume's reads open). The
//! lookups of Seq-ids and the taxonomy database, which open at their first use for a reported
//! subject, are neither read here nor counted.

use std::path::Path;

use super::{SearchPath, SearchProfiles, SeqDb, SeqType};
use crate::lib_child_support;

/// The number of descriptors that the process holds open (`/proc/self/fd`, without the one that
/// lists them).
fn open_descriptors() -> usize {
    std::fs::read_dir("/proc/self/fd")
        .expect("/proc/self/fd")
        .count()
        - 1
}

/// The count (`SeqDb::on_demand_files` with `masked`) of the nucleotide database `name` of the
/// directory `tests/<dir>`, opened along that directory, and the files that the reads of each of
/// its sequences and headers then open, with `masked` also the reads of the masks of each sequence
/// for each of its algorithms (whose table opens the volumes' mask columns where it is built).
fn counted_and_opened(dir: &str, name: &str, masked: bool) -> (usize, usize) {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(dir);
    let search = SearchPath::new(&dir, None, None);
    let db =
        SeqDb::open_in(name.as_bytes(), SeqType::Nucleotide, &search).expect("the database opens");
    let count = db.on_demand_files(masked, SearchProfiles::None);
    let before = open_descriptors();
    let ids = if masked {
        db.mask_algorithms().expect("the algorithms").ids()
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
    let forms: [(&str, &str, &str, bool); 7] = [
        ("version 4, two volumes", "seqdb/db", "mask_nucl_mv", false),
        ("version 4, mask columns", "seqdb/db", "mask_nucl_mv", true),
        ("version 4, -parse_seqids", "db_search/idlist", "n4", false),
        ("version 5, -parse_seqids", "db_search/idlist", "n", false),
        (
            "version 4, GI masks",
            "seqdb/gi_mask_read/db/g01",
            "db",
            true,
        ),
        (
            "version 5, GI masks",
            "seqdb/gi_mask_read/db/m01",
            "db",
            true,
        ),
        (
            "version 5, GI masks not read",
            "seqdb/gi_mask_read/db/m01",
            "db",
            false,
        ),
    ];
    let differ: Vec<String> = forms
        .iter()
        .filter_map(|&(form, dir, name, masked)| {
            let (count, opened) = counted_and_opened(dir, name, masked);
            (count != opened).then(|| format!("{form}: counted {count}, opened {opened}"))
        })
        .collect();
    assert!(
        differ.is_empty(),
        "the count differs from the files that the reads open: {differ:?}"
    );
}
