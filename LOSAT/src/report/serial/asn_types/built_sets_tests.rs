//! The classes of NCBI's registry at each build point of the programs that keep it (line WQA-AR
//! item D60, stage B; decision 176 of the line): the sets of `read::ClassSet` and the starts of
//! `Names` against the registry of NCBI 2.17.0 as a log of each `class not found` showed it,
//! `tests/fixtures/asn1/built_sets.tsv` (program, point, class; `(empty)` for a point with no
//! class). The order in which a program notes them is tested where it notes them
//! (`blast_formatter::archive`'s tests).

use std::collections::{BTreeMap, BTreeSet};

use super::read::{Built, ClassSet, ObjectStream};
use super::table::{named, TYPES};
use super::type_info;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_text_reader::SliceSource;

/// The fixture: the class names that NCBI's registry held at each point of each program.
const SETS: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/asn1/built_sets.tsv"
));

/// The classes of blast_formatter's walk after an archive that NCBI's registry held in every probe
/// before the archive was formatted, built by the reading of the archive itself: not in the
/// fixture's `after_archive`, which holds what the formatting added.
const READ_WITH_THE_ARCHIVE: [&str; 18] = [
    "Bioseq",
    "Bioseq-set",
    "Date",
    "Dbtag",
    "Int-fuzz",
    "Object-id",
    "Seq-align",
    "Seq-align-set",
    "Seq-data",
    "Seq-descr",
    "Seq-entry",
    "Seq-ext",
    "Seq-hist",
    "Seq-id",
    "Seq-inst",
    "Seqdesc",
    "User-field",
    "User-object",
];

/// The classes of each (program, point) of the fixture, by name.
fn measured() -> BTreeMap<(&'static str, &'static str), BTreeSet<&'static str>> {
    let mut sets: BTreeMap<_, BTreeSet<_>> = BTreeMap::new();
    let mut lines = SETS.lines();
    assert_eq!(lines.next(), Some("program\tpoint\tclass"));
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let [program, point, class] = fields[..] else {
            panic!("a row of three fields: {line:?}");
        };
        let set = sets.entry((program, point)).or_default();
        if class != "(empty)" {
            assert!(set.insert(class), "{line:?} twice");
        }
    }
    sets
}

/// The named classes of `set`.
fn names(set: &ClassSet) -> BTreeSet<&'static str> {
    (0..TYPES.len() as u16)
        .filter(|&ty| set.contains(ty))
        .map(|ty| type_info(ty).name())
        .filter(|name| !name.is_empty())
        .collect()
}

/// The classes that `built` finds by name (`class_named`, NCBI's `MapType` of `:name`).
fn found(built: &Built) -> BTreeSet<&'static str> {
    (0..TYPES.len() as u16)
        .map(|ty| type_info(ty).name())
        .filter(|name| !name.is_empty() && built.class_named(name.as_bytes()).is_some())
        .collect()
}

/// The names `names` as a set.
fn set_of(names: &[&'static str]) -> BTreeSet<&'static str> {
    names.iter().copied().collect()
}

// The points of probe P-D60m1 (the archives of a PSSM and of a Seq-loc-list, `read_archive_<A>` and
// `after_archive_<A>_outfmt<n>`) are checked where blast_formatter notes them
// (`blast_formatter::archive`'s tests).
#[test]
fn the_fixture_holds_the_points_these_tests_check() {
    let points: Vec<(&str, &str)> = measured()
        .into_keys()
        .filter(|(_, point)| {
            !point.starts_with("read_archive_")
                && !point
                    .strip_prefix("after_archive_")
                    .is_some_and(|rest| rest.contains("_outfmt"))
        })
        .collect();
    assert_eq!(
        points,
        [
            ("blast_formatter", "after_archive"),
            ("blast_formatter", "after_archive_db_hits"),
            ("blast_formatter", "after_archive_outfmt5"),
            ("blast_formatter", "after_archive_outfmt5_no_hits"),
            ("blast_formatter", "start"),
            ("blastp", "import_start"),
            ("makeblastdb", "after_entry"),
            ("makeblastdb", "start"),
            ("psiblast", "import_start"),
            ("psiblast", "in_pssm_start"),
            ("tblastn", "import_start"),
            ("tblastn", "in_pssm_start"),
        ]
    );
}

// Each program starts with the classes of `Names::start` (none but `-in_pssm`'s, the genetic code
// singleton's six).
#[test]
fn the_programs_start_with_the_classes_of_the_fixture() {
    let sets = measured();
    for reader in [Names::BIOSEQ, Names::BLAST_ARCHIVE, Names::STRATEGY] {
        assert!(reader.start.is_empty(), "{}", reader.document);
    }
    for point in [
        ("makeblastdb", "start"),
        ("blast_formatter", "start"),
        ("blastp", "import_start"),
        ("tblastn", "import_start"),
        ("psiblast", "import_start"),
    ] {
        assert!(sets[&point].is_empty(), "{point:?}");
    }
    for program in ["psiblast", "tblastn"] {
        let start = &sets[&(program, "in_pssm_start")];
        assert_eq!(&found(&Built::starting(Names::PSSM.start)), start);
        assert_eq!(&names(&ClassSet::of(Names::PSSM.start)), start);
    }
}

// makeblastdb, after each entry it reads: the walk of the Seq-entry's types (`CSeqEntrySource`),
// then the definition lines' classes where it adds a sequence (`x_EditAndAddBioseq`); the two
// together are what NCBI's registry held after the first entry.
#[test]
fn makeblastdb_builds_the_walk_of_an_entry_and_the_classes_of_its_definition_lines() {
    let sets = measured();
    let walk = names(&ClassSet::SEQ_ENTRY_WALK);
    let deflines = names(&ClassSet::DEFLINES);
    assert_eq!(walk.len(), 176);
    assert!(walk.contains("Seq-entry") && walk.contains("Bioseq") && walk.contains("Seq-feat"));
    assert_eq!(deflines, set_of(&["Blast-def-line", "Blast-def-line-set"]));
    assert!(walk.is_disjoint(&deflines));
    let after_entry = &sets[&("makeblastdb", "after_entry")];
    assert_eq!(
        &walk.union(&deflines).copied().collect::<BTreeSet<_>>(),
        after_entry
    );

    let mut built = Built::starting(Names::BIOSEQ.start);
    assert!(found(&built).is_empty());
    built.note_set(&ClassSet::SEQ_ENTRY_WALK);
    assert_eq!(found(&built), walk);
    built.note_set(&ClassSet::DEFLINES);
    assert_eq!(&found(&built), after_entry);
    // Noting a set again changes nothing.
    built.note_set(&ClassSet::SEQ_ENTRY_WALK);
    assert_eq!(&found(&built), after_entry);
}

// blast_formatter, after each archive whose queries are a Bioseq-set it formats: the walk of a
// Seq-entry's types and the genetic code singleton's classes; the definition lines' where the hits
// come from a database; the XML's after an archive of `-outfmt 5`, its hits' only where the
// archive holds a Seq-align. The measure holds all of the first set except the 18 classes that the
// reading of each archive probed had built before it was formatted.
#[test]
fn blast_formatter_builds_the_walk_and_the_genetic_code_after_each_archive_it_formats() {
    let sets = measured();
    let formatted = names(&ClassSet::OPTIONS.union(ClassSet::BIOSEQ_SET_QUERIES));
    let after_archive = &sets[&("blast_formatter", "after_archive")];
    assert_eq!(
        formatted,
        names(&ClassSet::SEQ_ENTRY_WALK)
            .union(&names(&ClassSet::of(Names::PSSM.start)))
            .copied()
            .collect::<BTreeSet<_>>()
    );
    assert!(
        after_archive.is_subset(&formatted),
        "{:?}",
        after_archive.difference(&formatted).collect::<Vec<_>>()
    );
    assert_eq!(
        formatted
            .difference(after_archive)
            .copied()
            .collect::<BTreeSet<_>>(),
        set_of(&READ_WITH_THE_ARCHIVE)
    );
    let deflines = names(&ClassSet::DEFLINES);
    let xml = names(&ClassSet::BLAST_OUTPUT);
    let hits = names(&ClassSet::BLAST_OUTPUT_HITS);
    assert_eq!(
        &deflines,
        &sets[&("blast_formatter", "after_archive_db_hits")]
    );
    assert_eq!(
        &xml,
        &sets[&("blast_formatter", "after_archive_outfmt5_no_hits")]
    );
    assert_eq!(
        &xml.union(&hits).copied().collect::<BTreeSet<_>>(),
        &sets[&("blast_formatter", "after_archive_outfmt5")]
    );
    assert!(formatted.is_disjoint(&deflines) && formatted.is_disjoint(&xml));
    assert!(formatted.is_disjoint(&hits) && xml.is_disjoint(&hits));
    assert_eq!(
        names(
            &ClassSet::EMPTY
                .union(ClassSet::DEFLINES)
                .union(ClassSet::BLAST_OUTPUT)
                .union(ClassSet::BLAST_OUTPUT_HITS)
        ),
        deflines
            .union(&xml)
            .chain(&hits)
            .copied()
            .collect::<BTreeSet<_>>()
    );
}

// The 18 classes that the measure left out are built by the reading of an archive: a blastn
// archive of three queries (a Bioseq-set of them with descriptors, `tests/fixtures/archive_read`).
#[test]
fn reading_an_archive_builds_the_classes_of_the_walk_that_the_measure_left_out() {
    let text = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/archive_read/blastn_multi.asn"
    ))
    .unwrap();
    let mut stream = ObjectStream::text_with(
        SliceSource::new(&text),
        Names::BLAST_ARCHIVE,
        Built::starting(Names::BLAST_ARCHIVE.start),
    );
    let (read, _) = stream.read_object(named::BLAST4_ARCHIVE);
    read.expect("the fixture archive reads");
    let built = found(&stream.into_classes());
    let missing: Vec<&str> = READ_WITH_THE_ARCHIVE
        .into_iter()
        .filter(|class| !built.contains(class))
        .collect();
    assert!(missing.is_empty(), "{missing:?}");
}

// NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:355-372
// A `CTypeConstIterator` builds the types of a class's members in order up to the first that is or
// may contain the type it looks for, and no member after it (`ClassSet::search`): the pairwise
// report's search of a Dense-seg in a Seq-align stops at `segs.denseg`, before `std` (Std-seg and
// its Seq-locs); the query-anchored reports' search of a Seq-align stops at `segs.disc`, before
// `spliced` and `sparse`; neither enters a Seq-feat. The classes that formatting added at -outfmt 0
// and 1 after the PSSM's archive of probe P-D60m1 are those (`after_archive_P1_outfmt<n>`).
#[test]
fn the_search_of_a_type_builds_the_members_up_to_the_first_that_may_hold_it() {
    let sets = measured();
    let pairwise = names(&ClassSet::PAIRWISE);
    let anchored = names(&ClassSet::QUERY_ANCHORED);
    assert!(pairwise.is_subset(&anchored));
    for class in [
        "Seq-align",
        "Score",
        "Dense-diag",
        "Seq-id",
        "Textseq-id",
        "Date",
        "Dense-seg",
    ] {
        assert!(pairwise.contains(class), "{class}");
    }
    for class in ["Std-seg", "Seq-loc", "Packed-seg", "Seq-align-set"] {
        assert!(
            !pairwise.contains(class) && anchored.contains(class),
            "{class}"
        );
    }
    for class in ["Spliced-seg", "Sparse-seg", "Seq-feat", "User-object"] {
        assert!(!anchored.contains(class), "{class}");
    }
    let added = |point: &str| {
        sets[&("blast_formatter", point)]
            .difference(&names(&ClassSet::OPTIONS.union(ClassSet::DEFLINES)))
            .copied()
            .collect::<BTreeSet<_>>()
    };
    let f0 = added("after_archive_P1_outfmt0");
    let f1 = added("after_archive_P1_outfmt1");
    assert!(f0.is_subset(&pairwise) && f1.is_subset(&anchored));
    // What the query-anchored search adds is what -outfmt 1 added, but the classes that the
    // reading of the archive had built (Seq-align-set, Int-fuzz).
    let read = &sets[&("blast_formatter", "read_archive_P1")];
    assert_eq!(
        anchored
            .difference(&pairwise)
            .filter(|class| !read.contains(*class))
            .copied()
            .collect::<BTreeSet<_>>(),
        f1.difference(&f0).copied().collect::<BTreeSet<_>>()
    );
}
