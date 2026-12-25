//! Tests of the mask-column reader (`column.rs`, `mask.rs`).
//!
//! The fixtures `db/mask_*` were written by makeblastdb 2.17.0 with `-mask_data`
//! (`make_mask_fixtures.py`); `expected/mask_*.algorithms.txt` and `expected/mask_*.masks.tsv`
//! are what NCBI's blastdbcmd reads back from them. Damaged and hand-made column files are
//! built in a temporary directory from the same databases.

use std::path::{Path, PathBuf};

use super::mask::{ncbi_split, FilterProgram, FILTER_PROGRAMS};
use super::*;
use crate::utils::test_dir::TempDir;

/// The table of `Blast-filter-program` is blastdb.asn's (blastdb.asn:51-59), each row the name and
/// value of the variant at that position.
#[test]
fn the_filter_program_table_is_blastdb_asn_s() {
    assert_eq!(
        FILTER_PROGRAMS,
        [
            ("not-set", 0),
            ("dust", 10),
            ("seg", 20),
            ("windowmasker", 30),
            ("repeat", 40),
            ("other", 100),
            ("max", 255),
        ]
    );
    for (program, row) in FilterProgram::ALL.iter().zip(FILTER_PROGRAMS) {
        assert_eq!((program.name(), program.value()), row);
    }
    assert_eq!(FilterProgram::Windowmasker.name(), "windowmasker");
    assert_eq!(FilterProgram::Other.value(), 100);
}

/// `GetMaskData` with `oid` and `algo`: the masks of NCBI's OID `oid` (`SeqDb::locate_oid`).
fn oid_mask_ranges(db: &SeqDb, oid: u32, algo: i32) -> Result<MaskRanges, SeqDbError> {
    db.mask_ranges_at(db.locate_oid(oid)?, algo)
}

fn fixture_dir() -> PathBuf {
    Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/..")).join("tests/seqdb")
}

fn db_name(name: &str) -> String {
    fixture_dir()
        .join("db")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

fn read_expected(file: &str) -> String {
    std::fs::read_to_string(fixture_dir().join("expected").join(file))
        .unwrap_or_else(|error| panic!("read {file}: {error}"))
}

/// The path of the database `db` in `dir`, as the text the database reader takes.
fn db_in(dir: &Path, db: &str) -> String {
    dir.join(db).to_str().unwrap().to_string()
}

fn copy_files(db: &str, exts: &[&str], dir: &TempDir) {
    for ext in exts {
        let file = format!("{db}.{ext}");
        std::fs::copy(fixture_dir().join("db").join(&file), dir.join(&file)).unwrap();
    }
}

/// Copy of the files of `mask_nucl_v4`: the sequence files and the column `a`.
fn copy_v4(exts: &[&str]) -> TempDir {
    let dir = TempDir::unique("seqdb-mask-v4");
    copy_files("mask_nucl_v4", exts, &dir);
    dir
}

const V4_ALL: [&str; 6] = ["nin", "nsq", "nhr", "naa", "nab", "nac"];

fn patch(path: &Path, at: usize, bytes: &[u8]) {
    let mut data = std::fs::read(path).unwrap();
    data[at..at + bytes.len()].copy_from_slice(bytes);
    std::fs::write(path, data).unwrap();
}

fn truncate(path: &Path, len: usize) {
    let mut data = std::fs::read(path).unwrap();
    data.truncate(len);
    std::fs::write(path, data).unwrap();
}

fn open_masked(name: &str) -> Result<SeqDb, SeqDbError> {
    SeqDb::open(name, SeqType::Nucleotide)
}

fn format_message(error: &SeqDbError) -> &str {
    match error {
        SeqDbError::Format { message, .. } | SeqDbError::Integrity { message, .. } => message,
        other => panic!("expected a format error, got {other}"),
    }
}

/// The text of a `Ranges` result as `blastdbcmd -outfmt %m<algo>` prints it.
fn ranges_text(result: &MaskRanges) -> Option<String> {
    match result {
        MaskRanges::Ranges(ranges) if ranges.is_empty() => Some("none".to_string()),
        MaskRanges::Ranges(ranges) => Some(
            ranges
                .iter()
                .map(|(start, end)| format!("{start}-{end};"))
                .collect(),
        ),
        MaskRanges::AlgorithmNotInVolume { .. } => None,
    }
}

/// The databases of `expected/`: name and sequence type.
const DATABASES: [(&str, SeqType); 11] = [
    ("mask_nucl_v4", SeqType::Nucleotide),
    ("mask_nucl_v5", SeqType::Nucleotide),
    ("mask_nucl_mv", SeqType::Nucleotide),
    ("mask_nucl_ids", SeqType::Nucleotide),
    ("mask_nucl_z", SeqType::Nucleotide),
    ("mask_nucl_y", SeqType::Nucleotide),
    ("mask_nucl_opts", SeqType::Nucleotide),
    ("mask_prot_v4", SeqType::Protein),
    ("mask_remap", SeqType::Nucleotide),
    ("mask_nucl_colon", SeqType::Nucleotide),
    ("mask_nucl_colon_id", SeqType::Nucleotide),
];

/// The ids that the table of `expected/<db>.algorithms.txt` lists.
fn expected_ids(text: &str) -> Vec<i32> {
    text.lines()
        .skip(4)
        .map(|line| line.split_whitespace().next().unwrap().parse().unwrap())
        .collect()
}

#[test]
fn descriptions_and_ids_equal_ncbi_for_every_fixture() {
    for (name, seqtype) in DATABASES {
        let db =
            SeqDb::open(&db_name(name), seqtype).unwrap_or_else(|error| panic!("{name}: {error}"));
        let algorithms = db.mask_algorithms().unwrap();
        let expected = read_expected(&format!("{name}.algorithms.txt"));
        assert_eq!(algorithms.descriptions().unwrap(), expected, "{name}");
        assert_eq!(algorithms.ids(), expected_ids(&expected), "{name}");
        assert!(!algorithms.ids().is_empty(), "{name}");
    }
}

/// The rows of `expected/<db>.masks.tsv`: algorithm, ordinal id, ranges.
fn expected_rows(name: &str) -> Vec<(i32, u32, String)> {
    read_expected(&format!("{name}.masks.tsv"))
        .lines()
        .map(|line| {
            let mut fields = line.split('\t');
            let algo = fields.next().unwrap().parse().unwrap();
            let oid = fields.next().unwrap().parse().unwrap();
            let ranges = fields.next().unwrap().to_string();
            assert!(fields.next().is_none(), "{line}");
            (algo, oid, ranges)
        })
        .collect()
}

/// Name of the volume of the sequence `ordinal`, without directory.
fn volume_name(db: &SeqDb, ordinal: u32) -> String {
    let volume = db.find_volume(ordinal).unwrap().volume;
    db.volumes()[volume]
        .base()
        .file_name()
        .unwrap()
        .to_string_lossy()
        .into_owned()
}

#[test]
fn mask_ranges_equal_ncbi_for_every_fixture_row() {
    for (name, seqtype) in DATABASES {
        let db = SeqDb::open(&db_name(name), seqtype).unwrap();
        let rows = expected_rows(name);
        assert!(!rows.is_empty(), "{name}");
        let mut not_in_volume: Vec<(i32, String)> = Vec::new();
        let mut compared = 0;
        for (algo, oid, expected) in &rows {
            let result = oid_mask_ranges(&db, *oid, *algo).unwrap();
            match ranges_text(&result) {
                Some(text) => {
                    assert_eq!(&text, expected, "{name}: algorithm {algo}, sequence {oid}");
                    compared += 1;
                }
                None => {
                    let pair = (*algo, volume_name(&db, *oid));
                    if !not_in_volume.contains(&pair) {
                        not_in_volume.push(pair);
                    }
                }
            }
        }
        // Only mask_remap has volumes that lack an algorithm that other volumes have.
        if name == "mask_remap" {
            assert!(compared > 0);
        } else {
            assert!(not_in_volume.is_empty(), "{name}: {not_in_volume:?}");
            assert_eq!(compared, rows.len());
        }
    }
}

/// `mask_remap` is an alias of five volumes (NCBI's order: ids, plain, v4, y, z) with
/// different ids for the same algorithms. In a volume that has a mask column but not the
/// algorithm, NCBI's rows come from its stale cache (for example `101 37 0-100;` in volume
/// z); LOSAT answers `AlgorithmNotInVolume` there and equals the file everywhere else.
#[test]
fn mask_remap_algorithm_not_in_volume_pairs() {
    let db = SeqDb::open(&db_name("mask_remap"), SeqType::Nucleotide).unwrap();
    let volumes: Vec<String> = (0..db.num_seqs())
        .step_by(8)
        .map(|ordinal| volume_name(&db, ordinal))
        .collect();
    assert_eq!(
        volumes,
        [
            "mask_nucl_ids",
            "mask_nucl_plain",
            "mask_nucl_v4",
            "mask_nucl_y",
            "mask_nucl_z"
        ]
    );
    let mut pairs: Vec<(i32, String)> = Vec::new();
    for (algo, oid, expected) in expected_rows("mask_remap") {
        let result = oid_mask_ranges(&db, oid, algo).unwrap();
        match result {
            MaskRanges::AlgorithmNotInVolume { volume } => {
                let name = volume.file_name().unwrap().to_string_lossy().into_owned();
                assert_eq!(name, volume_name(&db, oid));
                // A volume without a mask column never gets here.
                assert_ne!(name, "mask_nucl_plain");
                let pair = (algo, name);
                if !pairs.contains(&pair) {
                    pairs.push(pair);
                }
            }
            MaskRanges::Ranges(_) => {
                assert_eq!(ranges_text(&result).unwrap(), expected, "{algo} {oid}");
            }
        }
    }
    pairs.sort();
    // Each volume knows the algorithms its own metadata lists:
    // ids: 100 (dustX) and 101 (wmY); v4: 11 and 30; y: 101 (wmY); z: 102 (wmZ).
    let owners: [(&str, &[i32]); 4] = [
        ("mask_nucl_ids", &[100, 101]),
        ("mask_nucl_v4", &[11, 30]),
        ("mask_nucl_y", &[101]),
        ("mask_nucl_z", &[102]),
    ];
    let mut expected_pairs: Vec<(i32, String)> = Vec::new();
    for (volume, known) in owners {
        for algo in [11, 30, 100, 101, 102] {
            if !known.contains(&algo) {
                expected_pairs.push((algo, volume.to_string()));
            }
        }
    }
    // Rows of an algorithm that the volume lacks are `AlgorithmNotInVolume` only for the
    // sequences that have mask data, so the pairs seen are a subset of the lacking ones, and
    // every volume that has any mask data shows at least one pair.
    for pair in &pairs {
        assert!(expected_pairs.contains(pair), "{pair:?}");
    }
    assert_eq!(
        pairs,
        [
            (11, "mask_nucl_ids".to_string()),
            (11, "mask_nucl_y".to_string()),
            (11, "mask_nucl_z".to_string()),
            (30, "mask_nucl_ids".to_string()),
            (30, "mask_nucl_y".to_string()),
            (30, "mask_nucl_z".to_string()),
            (100, "mask_nucl_v4".to_string()),
            (100, "mask_nucl_y".to_string()),
            (100, "mask_nucl_z".to_string()),
            (101, "mask_nucl_v4".to_string()),
            (101, "mask_nucl_z".to_string()),
            (102, "mask_nucl_ids".to_string()),
            (102, "mask_nucl_v4".to_string()),
            (102, "mask_nucl_y".to_string()),
        ]
    );
}

#[test]
fn unknown_algorithm_and_names_of_algorithms() {
    let db = SeqDb::open(&db_name("mask_nucl_ids"), SeqType::Nucleotide).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    let table = read_expected("mask_nucl_ids.algorithms.txt");
    let error = algorithms.details(77).unwrap_err();
    assert!(matches!(&error, SeqDbError::Range(_)), "{error}");
    assert_eq!(
        error.to_string(),
        format!("Filtering algorithm ID 77 is not supported.\n{table}")
    );
    assert_eq!(
        algorithms.details(100).unwrap(),
        MaskAlgorithm {
            id: 100,
            program: "100".to_string(),
            program_name: "dustX".to_string(),
            options: "window=64; level=20; linker=1".to_string(),
        }
    );
    assert_eq!(algorithms.id_of(b"dustX").ok(), Some(100));
    assert_eq!(algorithms.id_of(b"wmY").ok(), Some(101));
    assert_eq!(algorithms.id_of(b"nothing").ok(), None);

    // A description of two items is its own name: the key is the whole text.
    let db = SeqDb::open(&db_name("mask_nucl_v4"), SeqType::Nucleotide).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.id_of(b"30:").ok(), Some(30));
    assert_eq!(
        algorithms.details(30).unwrap(),
        MaskAlgorithm {
            id: 30,
            program: "30".to_string(),
            program_name: "windowmasker".to_string(),
            options: String::new(),
        }
    );
    assert_eq!(algorithms.details(11).unwrap().program_name, "dust");

    let db = SeqDb::open(&db_name("mask_remap"), SeqType::Nucleotide).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.id_of(b"dustX").ok(), Some(100));
    assert_eq!(algorithms.id_of(b"wmY").ok(), Some(101));
    assert_eq!(algorithms.id_of(b"wmZ").ok(), Some(102));
}

/// An OID past the volumes fails at the locator (`SeqDb::locate_oid`, NCBI's `FindVol`) with
/// `OID not found`, which every caller of `mask_ranges_at` meets before it asks for the masks.
#[test]
fn an_oid_past_the_volumes_is_not_found_by_the_locator() {
    let db = SeqDb::open(&db_name("mask_remap"), SeqType::Nucleotide).unwrap();
    assert!(matches!(
        oid_mask_ranges(&db, db.num_oids(), 100),
        Err(SeqDbError::Range(message)) if message == "OID not found"
    ));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:3394-3401
/// The columns are opened by their readers only (`x_OpenAllColumns`), never when the database
/// is opened or its sequences and headers are read, as a search reads them: a column whose index
/// is not a column index changes nothing until the masks are asked for (line SW, SW8 follow-up 2;
/// NCBI's searches of such a copy write the bytes of the copy without columns).
#[test]
fn a_search_reads_no_column_file() {
    for (name, seqtype) in DATABASES {
        assert!(SeqDb::open(&db_name(name), seqtype).is_ok(), "{name}");
    }
    let intact = SeqDb::open(&db_name("mask_prot_v4"), SeqType::Protein).unwrap();
    let dir = TempDir::unique("seqdb-mask-junk-index");
    copy_files(
        "mask_prot_v4",
        &["pin", "psq", "phr", "paa", "pab", "pac"],
        &dir,
    );
    std::fs::write(dir.join("mask_prot_v4.paa"), b"column").unwrap();
    let db = SeqDb::open(&db_in(&dir, "mask_prot_v4"), SeqType::Protein).unwrap();
    assert_eq!(db.num_seqs(), intact.num_seqs());
    for ordinal in 0..db.num_seqs() {
        let (block, intact_block) = (
            db.read_sequence(ordinal).unwrap(),
            intact.read_sequence(ordinal).unwrap(),
        );
        assert_eq!(block.protein(0), intact_block.protein(0), "{ordinal}");
        db.read_header(ordinal).unwrap();
    }
    assert!(db.mask_algorithms().is_err());
    assert_eq!(intact.mask_algorithms().unwrap().ids(), [21]);
}

#[test]
fn a_database_without_columns_has_no_masks() {
    let db = SeqDb::open(&db_name("mask_nucl_plain"), SeqType::Nucleotide).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert!(algorithms.ids().is_empty());
    assert_eq!(algorithms.descriptions().unwrap(), "");
    assert_eq!(algorithms.id_of(b"dust").ok(), None);
    assert_eq!(
        oid_mask_ranges(&db, 0, 11).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
    // Also when opened to keep columns.
    let db = open_masked(&db_name("mask_nucl_plain")).unwrap();
    assert!(db.mask_algorithms().unwrap().ids().is_empty());
    assert_eq!(
        oid_mask_ranges(&db, 7, 30).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
    assert!(db.volumes()[0].columns().unwrap().is_empty());
}

#[test]
fn the_column_of_mask_nucl_v4_is_read_as_ncbi_wrote_it() {
    let db = open_masked(&db_name("mask_nucl_v4")).unwrap();
    let columns = db.volumes()[0].columns().unwrap();
    assert_eq!(columns.len(), 1);
    let column = &columns[0];
    assert_eq!(column.title(), b"BlastDb/MaskData");
    assert_eq!(column.num_oids(), 8);
    assert_eq!(column.data_length(), 236);
    assert_eq!(column.date(), b"10/20/2026 12:54:21");
    let metadata: Vec<(&[u8], &[u8])> = column
        .metadata()
        .iter()
        .map(|(key, value)| (key.as_slice(), value.as_slice()))
        .collect();
    assert_eq!(
        metadata,
        [
            (
                b"11".as_slice(),
                b"10:window=64; level=20; linker=1".as_slice()
            ),
            (b"30".as_slice(), b"30:".as_slice())
        ]
    );
}

// Damaged index files. Offsets are those of mask_nucl_v4.naa (hexdump in the comments of
// `make_mask_fixtures.py`'s output): 32 fixed bytes, the title at 32, the date, metadata at
// 0x45, offsets from 0x78.

#[test]
fn damaged_column_index_gives_ncbis_messages() {
    let cases: [(&str, usize, &[u8], &str); 5] = [
        (
            "format_version",
            3,
            &[2],
            "Column file uses unknown format_version.",
        ),
        (
            "column_type",
            7,
            &[2],
            "Column file uses unknown data type.",
        ),
        (
            "offset_size",
            11,
            &[8],
            "Column file uses unsupported offset size.",
        ),
        // The metadata start moves one byte: the title and date no longer end there.
        (
            "metadata_start",
            27,
            &[0x46],
            "CSeqDBColumn: File format error.",
        ),
        // A negative metadata count (the single byte 0x42 is -2).
        (
            "metadata_count",
            0x45,
            &[0x42],
            "CSeqDBColumn: File format error.",
        ),
    ];
    for (tag, at, bytes, message) in cases {
        let dir = copy_v4(&V4_ALL);
        patch(&dir.join("mask_nucl_v4.naa"), at, bytes);
        let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
        let error = db.mask_algorithms().unwrap_err();
        assert_eq!(format_message(&error), message, "{tag}");
        // The next call tries again and fails alike.
        assert_eq!(format_message(&db.mask_algorithms().unwrap_err()), message);
    }
}

#[test]
fn damaged_metadata_gives_ncbis_messages() {
    // The second key "30" (at 0x6b) becomes the first key "11".
    let dir = copy_v4(&V4_ALL);
    let index = dir.join("mask_nucl_v4.naa");
    let bytes = std::fs::read(&index).unwrap();
    assert_eq!(&bytes[0x6b..0x6d], b"30");
    assert_eq!(bytes[0x77], 0);
    patch(&index, 0x6b, b"11");
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "CSeqDBColumn: Error; duplicate metadata key."
    );

    // The NUL that ends the padding is gone.
    let dir = copy_v4(&V4_ALL);
    patch(&dir.join("mask_nucl_v4.naa"), 0x77, b"#");
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "CBlastDbBlob::ReadString: Unterminated string."
    );

    // A string cut by the end of the metadata (the value of "30" grows past it).
    let dir = copy_v4(&V4_ALL);
    patch(&dir.join("mask_nucl_v4.naa"), 0x6d, &[0x20]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "CBlastDbBlob::x_ReadRaw: hit end of data"
    );

    // The metadata count states more pairs than the metadata holds.
    let dir = copy_v4(&V4_ALL);
    patch(&dir.join("mask_nucl_v4.naa"), 0x45, &[0x05]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "CBlastDbBlob::x_ReadRaw: hit end of data"
    );

    // A varint that never ends.
    let dir = copy_v4(&V4_ALL);
    let index = dir.join("mask_nucl_v4.naa");
    let mut data = std::fs::read(&index).unwrap();
    for byte in &mut data[0x45..0x78] {
        *byte = 0x82;
    }
    std::fs::write(&index, data).unwrap();
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "CBlastDbBlob::ReadVarInt: eof while reading integer."
    );
}

#[test]
fn a_column_with_the_wrong_number_of_sequences_is_refused() {
    let dir = copy_v4(&V4_ALL);
    patch(&dir.join("mask_nucl_v4.naa"), 15, &[7]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "Error: column has wrong #oids [7 vs 8]."
    );
}

#[test]
fn two_columns_with_one_title_are_refused() {
    let dir = copy_v4(&V4_ALL);
    std::fs::copy(dir.join("mask_nucl_v4.naa"), dir.join("mask_nucl_v4.nba")).unwrap();
    std::fs::copy(dir.join("mask_nucl_v4.nac"), dir.join("mask_nucl_v4.nbc")).unwrap();
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "Error: duplicate column title [BlastDb/MaskData]."
    );

    // Both faults in one column: the text about the number of sequences wins.
    patch(&dir.join("mask_nucl_v4.nba"), 15, &[7]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(
        format_message(&db.mask_algorithms().unwrap_err()),
        "Error: column has wrong #oids [7 vs 8]."
    );
}

/// The text of a row of `expected/<db>.masks.tsv` with the bytes of each number reversed: the
/// ranges NCBI reads from the big-endian data file of a column (`s_ReadRanges` copies them
/// in the order of its little-endian host).
fn byte_reversed(ranges: &str) -> String {
    if ranges == "none" {
        return ranges.to_string();
    }
    ranges
        .split_terminator(';')
        .map(|range| {
            let (start, end) = range.split_once('-').unwrap();
            let reversed = |n: &str| n.parse::<u32>().unwrap().swap_bytes();
            format!("{}-{};", reversed(start), reversed(end))
        })
        .collect()
}

/// The data file `x_OpenAllColumns` reads: none without data files; the little-endian `.nac`
/// when it exists; else the big-endian `.nab`, whose ranges NCBI reads with the bytes of each
/// number reversed (line BDC's probe M784: `120-161` is `2013265920-2701131776`). The
/// expectations are those of a little-endian host, every host of NCBI BLAST+ 2.17.0 and of
/// LOSAT (as for the other columns made here: a big-endian NCBI reads no `.?xc`).
#[test]
fn a_column_reads_its_little_endian_data_file_or_else_the_big_endian_one() {
    // An index file without any data file is skipped.
    let dir = copy_v4(&["nin", "nsq", "nhr", "naa"]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert!(db.mask_algorithms().unwrap().ids().is_empty());
    assert_eq!(
        oid_mask_ranges(&db, 0, 11).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );

    // Only the big-endian data file: the algorithms of the index, the ranges byte-reversed.
    let dir = copy_v4(&["nin", "nsq", "nhr", "naa", "nab"]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.ids(), [11, 30]);
    assert_eq!(
        algorithms.descriptions().unwrap(),
        read_expected("mask_nucl_v4.algorithms.txt")
    );
    let column = db.volumes()[0].mask_column().unwrap().unwrap();
    assert!(column.data_path().ends_with("mask_nucl_v4.nab"));
    assert_eq!(
        oid_mask_ranges(&db, 0, 11).unwrap(),
        MaskRanges::Ranges(vec![(199u32.swap_bytes(), 281u32.swap_bytes())])
    );
    for (algo, oid, expected) in expected_rows("mask_nucl_v4") {
        let text = ranges_text(&oid_mask_ranges(&db, oid, algo).unwrap()).unwrap();
        assert_eq!(text, byte_reversed(&expected), "{algo} {oid}");
    }

    // Only the little-endian data file: the ranges as stored.
    let dir = copy_v4(&["nin", "nsq", "nhr", "naa", "nac"]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert_eq!(db.mask_algorithms().unwrap().ids(), [11, 30]);
    for (algo, oid, expected) in expected_rows("mask_nucl_v4") {
        let text = ranges_text(&oid_mask_ranges(&db, oid, algo).unwrap()).unwrap();
        assert_eq!(text, expected, "{algo} {oid}");
    }

    // Both: the big-endian file is not read, even when it holds other bytes.
    let dir = copy_v4(&V4_ALL);
    let big = dir.join("mask_nucl_v4.nab");
    let length = std::fs::metadata(&big).unwrap().len() as usize;
    std::fs::write(&big, vec![0xa5; length]).unwrap();
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert!(db.volumes()[0].columns().unwrap()[0]
        .data_path()
        .ends_with("mask_nucl_v4.nac"));
    for (algo, oid, expected) in expected_rows("mask_nucl_v4") {
        let text = ranges_text(&oid_mask_ranges(&db, oid, algo).unwrap()).unwrap();
        assert_eq!(text, expected, "{algo} {oid}");
    }

    // A protein mask column alike (seg, 21): `.pab` alone gives the ranges byte-reversed
    // (line SW8's probe Q01, NCBI's `%o\t%m21` of this copy, 2026-11-08).
    let dir = TempDir::unique("seqdb-mask-prot-big");
    copy_files("mask_prot_v4", &["pin", "psq", "phr", "paa", "pab"], &dir);
    let db = SeqDb::open(&db_in(&dir, "mask_prot_v4"), SeqType::Protein).unwrap();
    assert_eq!(db.mask_algorithms().unwrap().ids(), [21]);
    assert!(db.volumes()[0].columns().unwrap()[0]
        .data_path()
        .ends_with("mask_prot_v4.pab"));
    for (algo, oid, expected) in expected_rows("mask_prot_v4") {
        let text = ranges_text(&oid_mask_ranges(&db, oid, algo).unwrap()).unwrap();
        assert_eq!(text, byte_reversed(&expected), "{algo} {oid}");
    }
}

// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_unit_test.cpp:3698-3783 UserDefinedColumns
/// NCBI's `data/user-column-db` (a copy in `db/`, its `.pin .psq .phr .paa .pab`): a user
/// column has the big-endian data file alone, which NCBI reads (`x_OpenAllColumns`). The
/// column of the volume, its title, metadata and blobs are those that the case asserts; the
/// database has no masks. LOSAT has no database-wide `ListColumns`, `GetColumnId` or
/// `GetColumnValue`, and no `CSeqDB_ColumnReader` of a lone column: no LOSAT program reads
/// a user column's values.
#[test]
fn ncbi_s_user_column_reads_from_its_big_endian_data_file() {
    let db = SeqDb::open(&db_name("user-column-db"), SeqType::Protein).unwrap();
    let columns = db.volumes()[0].columns().unwrap();
    assert_eq!(columns.len(), 1);
    let column = &columns[0];
    assert_eq!(column.title(), b"comedy");
    assert!(column.data_path().ends_with("user-column-db.pab"));
    let metadata: Vec<(&[u8], &[u8])> = column
        .metadata()
        .iter()
        .map(|(key, value)| (key.as_slice(), value.as_slice()))
        .collect();
    assert_eq!(
        metadata,
        [
            (b"created-by".as_slice(), b"unit test".as_slice()),
            (b"format".as_slice(), b"text".as_slice()),
            (b"purpose".as_slice(), b"none".as_slice()),
        ]
    );
    let mut seinfeld = b"Jerry Seinfeld".to_vec();
    seinfeld[5] = 0;
    let column_data: [&[u8]; 6] = [
        b"Groucho Marx",
        b"Charlie Chaplain",
        b"",
        b"Abbott and Costello",
        b"Jackie Gleason",
        seinfeld.as_slice(),
    ];
    assert_eq!(db.num_seqs(), 6);
    assert_eq!(column.num_oids(), 6);
    for (oid, text) in column_data.iter().enumerate() {
        assert_eq!(column.blob(oid as u32).unwrap(), *text, "{oid}");
    }
    // The database has no mask column.
    assert!(db.volumes()[0].mask_column().unwrap().is_none());
    assert!(db.mask_algorithms().unwrap().ids().is_empty());
    assert_eq!(db.mask_algorithms().unwrap().descriptions().unwrap(), "");
}

/// A user column with its big-endian data file alone after the mask column (NCBI's
/// `x_OpenAllColumns` opens both; line SW8's probe X01-X03 (2026-11-08): `-info` and `%m11` as without
/// it).
#[test]
fn a_user_column_beside_the_masks_reads_its_big_endian_data_file() {
    let dir = copy_v4(&V4_ALL);
    let blobs: Vec<Vec<u8>> = (0..8)
        .map(|oid| format!("row {oid}").into_bytes())
        .collect();
    write_column(
        &dir,
        "mask_nucl_v4",
        'b',
        "comedy",
        &[("format", "text")],
        &blobs,
    );
    std::fs::rename(dir.join("mask_nucl_v4.nbc"), dir.join("mask_nucl_v4.nbb")).unwrap();
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    let columns = db.volumes()[0].columns().unwrap();
    assert_eq!(columns.len(), 2);
    assert!(columns[0].data_path().ends_with("mask_nucl_v4.nac"));
    assert_eq!(columns[1].title(), b"comedy");
    assert!(columns[1].data_path().ends_with("mask_nucl_v4.nbb"));
    assert_eq!(columns[1].blob(7).unwrap(), b"row 7");
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(
        algorithms.descriptions().unwrap(),
        read_expected("mask_nucl_v4.algorithms.txt")
    );
    for (algo, oid, expected) in expected_rows("mask_nucl_v4") {
        let text = ranges_text(&oid_mask_ranges(&db, oid, algo).unwrap()).unwrap();
        assert_eq!(text, expected, "{algo} {oid}");
    }
}

// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/seqdb_reader/seqdb_unit_test.cpp:3841-3848 CheckColumnFailureCleanup
/// NCBI's `data/broken-mask-data-db` has an empty `.paa` beside a `.pab` alone, and the case
/// asserts that `GetAvailableMaskAlgorithms` throws: the empty index is opened (the
/// big-endian data file is enough) and fails NCBI's check `SEQDB_FILE_ASSERT` that `m_Length` is at
/// least `end`, whose text names NCBI's source line, so LOSAT's error is its own. Rust has no
/// cleanup to check.
#[test]
fn an_empty_index_beside_a_big_endian_data_file_fails() {
    let dir = copy_v4(&["nin", "nsq", "nhr", "naa", "nab"]);
    truncate(&dir.join("mask_nucl_v4.naa"), 0);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    for _ in 0..2 {
        let error = db.mask_algorithms().unwrap_err();
        assert_eq!(
            format_message(&error),
            "the column index file has 0 bytes, fewer than its 32 fixed bytes"
        );
    }
}

#[test]
fn damaged_index_and_data_files_are_format_errors() {
    // An index file shorter than its fixed fields, than the start of its offset array.
    for (len, text) in [
        (20, "fewer than its 32 fixed bytes"),
        (100, "fewer than the start of its offset array"),
    ] {
        let dir = copy_v4(&V4_ALL);
        truncate(&dir.join("mask_nucl_v4.naa"), len);
        let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
        let error = db.mask_algorithms().unwrap_err();
        assert!(format_message(&error).contains(text), "{len}: {error}");
    }

    // The offset array cut after the metadata is read: the last sequence has no entry.
    let dir = copy_v4(&V4_ALL);
    truncate(&dir.join("mask_nucl_v4.naa"), 0x78 + 4 * 8);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert!(db.mask_algorithms().is_ok());
    assert!(oid_mask_ranges(&db, 6, 11).is_ok());
    let error = oid_mask_ranges(&db, 7, 11).unwrap_err();
    assert!(
        format_message(&error)
            .contains("offset array of the column ends before the entry of sequence 7"),
        "{error}"
    );

    // A blob range past the end of the data file.
    let dir = copy_v4(&V4_ALL);
    let data = dir.join("mask_nucl_v4.nac");
    let len = std::fs::metadata(&data).unwrap().len() as usize;
    truncate(&data, len - 4);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    assert!(oid_mask_ranges(&db, 0, 11).is_ok());
    let error = oid_mask_ranges(&db, 7, 11).unwrap_err();
    assert!(
        format_message(&error).contains("passes the end of the file"),
        "{error}"
    );

    // The data range of a sequence ends before it starts; or starts below 0.
    let dir = copy_v4(&V4_ALL);
    patch(
        &dir.join("mask_nucl_v4.naa"),
        0x78 + 4 * 3,
        &0x1000i32.to_be_bytes(),
    );
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    let error = oid_mask_ranges(&db, 3, 11).unwrap_err();
    assert!(
        format_message(&error).contains("ends (140) before it starts (4096)"),
        "{error}"
    );
    patch(
        &dir.join("mask_nucl_v4.naa"),
        0x78 + 4 * 3,
        &(-4i32).to_be_bytes(),
    );
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    let error = oid_mask_ranges(&db, 3, 11).unwrap_err();
    assert!(format_message(&error).contains("starts at -4"), "{error}");

    // Data for no sequences; a negative, zero or too small start of the metadata or of the
    // offset array.
    for (at, bytes, text) in [
        (
            12usize,
            [0u8, 0, 0, 0],
            "states 236 data bytes for no sequences",
        ),
        (24, [0xff, 0xff, 0xff, 0xff], "negative metadata start"),
        (24, [0, 0, 0, 0], "metadata start of 0"),
        (
            28,
            [0, 0, 0, 0x40],
            "starts its offset array (64) before its metadata (69)",
        ),
        (28, [0, 0, 0, 0x45], "has no metadata"),
    ] {
        let dir = copy_v4(&V4_ALL);
        patch(&dir.join("mask_nucl_v4.naa"), at, &bytes);
        let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
        let error = db.mask_algorithms().unwrap_err();
        assert!(format_message(&error).contains(text), "{text}: {error}");
        // Both sites of NCBI's `start < end` check (seqdbfile.hpp:128) give the word table's
        // sentence for that check.
        if text == "metadata start of 0" || text == "has no metadata" {
            let what = String::from_utf8(error.integrity_exception().unwrap().what()).unwrap();
            assert_eq!(
                what.rsplit(" - ").next().unwrap().trim_end(),
                "Validation failed: a range of bytes read from a database file is empty",
                "{text}: {what}"
            );
        }
    }

    // A date of length 0 (a title of length 0 is made below).
    let dir = copy_v4(&V4_ALL);
    patch(&dir.join("mask_nucl_v4.naa"), 0x31, &[0]);
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    let error = db.mask_algorithms().unwrap_err();
    assert!(format_message(&error).contains("empty date"), "{error}");
}

// Hand-made columns.

fn varint(value: i64) -> Vec<u8> {
    assert!(value >= 0);
    let mut groups = Vec::new();
    let mut rest = value >> 6;
    while rest > 0 {
        groups.push((rest & 0x7f) as u8 | 0x80);
        rest >>= 7;
    }
    groups.reverse();
    groups.push((value & 0x3f) as u8);
    groups
}

fn var_string(text: &[u8]) -> Vec<u8> {
    let mut out = varint(text.len() as i64);
    out.extend_from_slice(text);
    out
}

/// A mask blob: `(algorithm id, ranges)` per algorithm, ranges as little-endian pairs.
fn mask_blob(entries: &[(i32, &[(u32, u32)])]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(&(entries.len() as i32).to_be_bytes());
    for (algo, ranges) in entries {
        out.extend_from_slice(&algo.to_be_bytes());
        out.extend_from_slice(&(ranges.len() as i32).to_be_bytes());
        for (start, end) in *ranges {
            out.extend_from_slice(&start.to_le_bytes());
            out.extend_from_slice(&end.to_le_bytes());
        }
    }
    out
}

/// Writes `<base>.n<letter>a` and `<base>.n<letter>c` the way makeblastdb does.
fn write_column(
    dir: &TempDir,
    base: &str,
    letter: char,
    title: &str,
    metadata: &[(&str, &str)],
    blobs: &[Vec<u8>],
) {
    let mut head = Vec::new();
    head.extend_from_slice(&var_string(title.as_bytes()));
    head.extend_from_slice(&var_string(b"10/20/2026 12:00:00"));
    let meta_data_start = 32 + head.len();
    let mut meta = varint(metadata.len() as i64);
    for (key, value) in metadata {
        meta.extend_from_slice(&var_string(key.as_bytes()));
        meta.extend_from_slice(&var_string(value.as_bytes()));
    }
    // Pad with '#' and one NUL to a multiple of 8 in the file.
    let end = meta_data_start + meta.len();
    let pad = 8 - end % 8;
    meta.extend(std::iter::repeat_n(b'#', pad - 1));
    meta.push(0);
    let offset_array_start = meta_data_start + meta.len();

    let mut data = Vec::new();
    let mut offsets = vec![0i32];
    for blob in blobs {
        data.extend_from_slice(blob);
        offsets.push(data.len() as i32);
    }

    let mut index = Vec::new();
    for value in [1i32, 1, 4, blobs.len() as i32] {
        index.extend_from_slice(&value.to_be_bytes());
    }
    index.extend_from_slice(&(data.len() as i64).to_be_bytes());
    index.extend_from_slice(&(meta_data_start as i32).to_be_bytes());
    index.extend_from_slice(&(offset_array_start as i32).to_be_bytes());
    index.extend_from_slice(&head);
    index.extend_from_slice(&meta);
    for offset in offsets {
        index.extend_from_slice(&offset.to_be_bytes());
    }
    std::fs::write(dir.join(format!("{base}.n{letter}a")), index).unwrap();
    std::fs::write(dir.join(format!("{base}.n{letter}c")), data).unwrap();
}

/// A copy of mask_nucl_v4's sequence files (8 sequences) with a column made here.
fn made_column(metadata: &[(&str, &str)], blobs: &[Vec<u8>]) -> (TempDir, String) {
    let dir = TempDir::unique("seqdb-mask-made");
    copy_files("mask_nucl_v4", &["nin", "nsq", "nhr"], &dir);
    write_column(
        &dir,
        "mask_nucl_v4",
        'a',
        "BlastDb/MaskData",
        metadata,
        blobs,
    );
    let name = db_in(&dir, "mask_nucl_v4");
    (dir, name)
}

fn eight_empty_blobs() -> Vec<Vec<u8>> {
    vec![Vec::new(); 8]
}

#[test]
fn a_made_column_reads_like_a_fixture() {
    let mut blobs = eight_empty_blobs();
    blobs[2] = mask_blob(&[(7, &[(3, 9), (20, 25)]), (8, &[(1, 2)])]);
    blobs[5] = mask_blob(&[(8, &[(10, 11)])]);
    let (_dir, name) = made_column(&[("7", "20:window=12"), ("8", "10:")], &blobs);
    let db = open_masked(&name).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.ids(), [7, 8]);
    assert_eq!(
        oid_mask_ranges(&db, 2, 7).unwrap(),
        MaskRanges::Ranges(vec![(3, 9), (20, 25)])
    );
    assert_eq!(
        oid_mask_ranges(&db, 2, 8).unwrap(),
        MaskRanges::Ranges(vec![(1, 2)])
    );
    assert_eq!(
        oid_mask_ranges(&db, 5, 7).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
    assert_eq!(
        oid_mask_ranges(&db, 5, 8).unwrap(),
        MaskRanges::Ranges(vec![(10, 11)])
    );
    // An empty blob: no ranges, whatever the algorithm.
    assert_eq!(
        oid_mask_ranges(&db, 0, 7).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
    assert_eq!(
        oid_mask_ranges(&db, 0, 99).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
    // A blob with data in a volume that does not know the algorithm.
    assert!(matches!(
        oid_mask_ranges(&db, 2, 99).unwrap(),
        MaskRanges::AlgorithmNotInVolume { .. }
    ));
    let text = algorithms.descriptions().unwrap();
    assert!(text.contains(&format!("\n{:<13}{:<40}window=12", 7, "seg")));
    assert!(text.contains(&format!("\n{:<13}{:<40}default options used", 8, "dust")));
}

#[test]
fn an_empty_title_is_refused() {
    let dir = TempDir::unique("seqdb-mask-title");
    copy_files("mask_nucl_v4", &["nin", "nsq", "nhr"], &dir);
    write_column(
        &dir,
        "mask_nucl_v4",
        'a',
        "",
        &[("1", "10:")],
        &eight_empty_blobs(),
    );
    let db = open_masked(&db_in(&dir, "mask_nucl_v4")).unwrap();
    let error = db.mask_algorithms().unwrap_err();
    assert!(format_message(&error).contains("empty title"), "{error}");
}

#[test]
fn a_non_integer_algorithm_key_is_refused() {
    let (_dir, name) = made_column(&[("x", "10:")], &eight_empty_blobs());
    let db = open_masked(&name).unwrap();
    let error = db.mask_algorithms().unwrap_err();
    assert!(
        format_message(&error).contains("\"x\" is not an integer"),
        "{error}"
    );
    // Keys that NStr::StringToInt takes.
    let (_dir, name) = made_column(&[("+7", "10:"), ("-3", "20:")], &eight_empty_blobs());
    let db = open_masked(&name).unwrap();
    assert_eq!(db.mask_algorithms().unwrap().ids(), [-3, 7]);
}

#[test]
fn equal_descriptions_in_a_volume_are_refused() {
    // Item 3 of a four-item description is compared, not the whole text.
    let (_dir, name) = made_column(
        &[("1", "5:a:same:x"), ("2", "6:b:same:y")],
        &eight_empty_blobs(),
    );
    let db = open_masked(&name).unwrap();
    let error = db.mask_algorithms().unwrap_err();
    let message = String::from_utf8(error.ncbi_message().unwrap()).unwrap();
    assert!(
        message.starts_with("Error: volume (")
            && message.ends_with(") mask data has duplicates value (6:b:same:y)"),
        "{error}"
    );
    assert!(message.contains("mask_nucl_v4"), "{error}");

    let (_dir, name) = made_column(&[("1", "10:"), ("2", "10:")], &eight_empty_blobs());
    let db = open_masked(&name).unwrap();
    let error = db.mask_algorithms().unwrap_err();
    assert!(String::from_utf8(error.ncbi_message().unwrap())
        .unwrap()
        .ends_with("duplicates value (10:)"));
}

#[test]
fn stored_descriptions_that_cannot_be_read_are_refused() {
    // Unknown program number; text that is no number; three and one items; none.
    for (description, text) in [
        ("99:opts", "program 99 of the mask algorithm description"),
        ("seg:opts", "is not an integer"),
        ("10:a:b", "Error in stored mask algorithm description data."),
        ("10", "Error in stored mask algorithm description data."),
        ("", "Error in stored mask algorithm description data."),
        (
            "1:2:3:4:5",
            "Error in stored mask algorithm description data.",
        ),
    ] {
        let (_dir, name) = made_column(&[("4", description)], &eight_empty_blobs());
        let db = open_masked(&name).unwrap();
        let algorithms = db.mask_algorithms().unwrap();
        assert_eq!(algorithms.ids(), [4], "{description}");
        let error = algorithms.details(4).unwrap_err();
        assert!(
            format_message(&error).contains(text),
            "{description}: {error}"
        );
        let error = algorithms.descriptions().unwrap_err();
        assert!(
            format_message(&error).contains(text),
            "{description}: {error}"
        );
        // An unknown id names the table, which cannot be built.
        let error = algorithms.details(5).unwrap_err();
        assert!(
            format_message(&error).contains(text),
            "{description}: {error}"
        );
    }
}

#[test]
fn a_description_that_is_not_utf8_is_unsupported_not_damaged() {
    // Latin-1 bytes in place of the placeholder "ZZ" (same length, so the file stays valid).
    let (dir, name) = made_column(&[("4", "10:optsZZ")], &eight_empty_blobs());
    let index = dir.join("mask_nucl_v4.naa");
    let mut bytes = std::fs::read(&index).unwrap();
    let at = bytes.windows(2).position(|w| w == b"ZZ").unwrap();
    bytes[at..at + 2].copy_from_slice(&[0xe9, 0xe8]);
    std::fs::write(&index, bytes).unwrap();
    let db = open_masked(&name).unwrap();
    let error = db.mask_algorithms().unwrap_err();
    assert!(
        matches!(&error, SeqDbError::Unsupported { message, .. }
            if message.contains("not UTF-8") && message.contains("does not read it")),
        "{error}"
    );
}

#[test]
fn descriptions_of_four_items_and_wide_columns() {
    let long_name = "n".repeat(45);
    let description = format!("tool\u{1}x:o1\u{1}y:{long_name}:text");
    let (_dir, name) = made_column(&[("3", &description)], &eight_empty_blobs());
    let db = open_masked(&name).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    // A program that is not a number is the name; ':' comes back from 0x01.
    assert_eq!(
        algorithms.details(3).unwrap(),
        MaskAlgorithm {
            id: 3,
            program: "tool:x".to_string(),
            program_name: long_name.clone(),
            options: "o1:y".to_string(),
        }
    );
    assert_eq!(algorithms.id_of(long_name.as_bytes()).ok(), Some(3));
    // setw(40) does not cut a longer text.
    assert_eq!(
        algorithms.descriptions().unwrap(),
        format!(
            "\nAvailable filtering algorithms applied to database sequences:\n\n\
             {:<13}{:<40}{:<40}\n{:<13}{:<40}{:<40}\n",
            "Algorithm ID", "Algorithm name", "Algorithm options", 3, "tool:x", "o1:y"
        )
    );
}

#[test]
fn a_backwards_skip_ends_the_pass_loop_at_once() {
    // 2^31-1 entries; the first (algorithm 99, -1 pairs) moves the read offset back to
    // itself. NCBI re-reads it for 2^31 passes and ends with no ranges; this must return
    // without making those passes.
    let mut blob = Vec::new();
    for value in [0x7fff_ffffi32, 99, -1] {
        blob.extend_from_slice(&value.to_be_bytes());
    }
    let mut blobs = eight_empty_blobs();
    blobs[0] = blob;
    let (_dir, name) = made_column(&[("4", "10:opts")], &blobs);
    let db = open_masked(&name).unwrap();
    assert_eq!(
        oid_mask_ranges(&db, 0, 4).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
}

#[test]
fn mask_blobs_that_end_early_are_format_errors() {
    let mut blobs = eight_empty_blobs();
    // Entry count 2 but only one entry (the algorithm sought is the missing second one).
    blobs[0] = mask_blob(&[(8, &[(1, 2)])]);
    blobs[0][3] = 2;
    // A count of ranges that passes the end of the blob.
    blobs[1] = mask_blob(&[(7, &[(1, 2)])]);
    blobs[1][11] = 9;
    // A negative count of ranges.
    blobs[2] = mask_blob(&[(7, &[(1, 2)])]);
    blobs[2][8..12].copy_from_slice(&(-1i32).to_be_bytes());
    // The entry of another algorithm is skipped past the end; the count then ends the loop.
    blobs[3] = mask_blob(&[(8, &[(1, 2)])]);
    blobs[3][11] = 100;
    // Two entries, the first skipped past the end: the read of the second fails.
    blobs[4] = mask_blob(&[(8, &[(1, 2)]), (7, &[(3, 4)])]);
    blobs[4][11] = 100;
    // A negative number of entries: nothing is read.
    blobs[5] = mask_blob(&[(7, &[(1, 2)])]);
    blobs[5][0..4].copy_from_slice(&(-1i32).to_be_bytes());
    // A blob of fewer than four bytes.
    blobs[6] = vec![0, 0];
    let (_dir, name) = made_column(&[("7", "10:")], &blobs);
    let db = open_masked(&name).unwrap();
    let end = "CBlastDbBlob::x_ReadRaw: hit end of data";
    for oid in [0, 1, 2, 4, 6] {
        let error = oid_mask_ranges(&db, oid, 7).unwrap_err();
        assert_eq!(format_message(&error), end, "sequence {oid}");
    }
    assert_eq!(
        oid_mask_ranges(&db, 3, 7).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
    assert_eq!(
        oid_mask_ranges(&db, 5, 7).unwrap(),
        MaskRanges::Ranges(Vec::new())
    );
}

#[test]
fn volumes_with_different_ids_for_one_algorithm_are_remapped() {
    // Two volumes: id 30 means "30:" in the first and "10:" in the second, which also has
    // "30:" as id 31. The table keeps 30 for "30:" and gives "10:" the synthetic id 100.
    let dir = TempDir::unique("seqdb-mask-remap");
    for volume in ["mask_nucl_mv.00", "mask_nucl_mv.01"] {
        copy_files(volume, &["nin", "nsq", "nhr"], &dir);
    }
    copy_files("mask_nucl_mv", &["nal"], &dir);
    let mut first = vec![Vec::new(); 4];
    first[1] = mask_blob(&[(30, &[(1, 2)])]);
    let mut second = vec![Vec::new(); 4];
    second[0] = mask_blob(&[(30, &[(5, 6)]), (31, &[(7, 8)])]);
    write_column(
        &dir,
        "mask_nucl_mv.00",
        'a',
        "BlastDb/MaskData",
        &[("30", "30:")],
        &first,
    );
    write_column(
        &dir,
        "mask_nucl_mv.01",
        'a',
        "BlastDb/MaskData",
        &[("30", "10:"), ("31", "30:")],
        &second,
    );
    let db = open_masked(&db_in(&dir, "mask_nucl_mv")).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.ids(), [30, 100]);
    assert_eq!(algorithms.details(100).unwrap().program_name, "dust");
    assert_eq!(
        oid_mask_ranges(&db, 1, 30).unwrap(),
        MaskRanges::Ranges(vec![(1, 2)])
    );
    // The first volume has 4 sequences: sequence 4 is the first of the second volume.
    assert_eq!(
        oid_mask_ranges(&db, 4, 30).unwrap(),
        MaskRanges::Ranges(vec![(7, 8)])
    );
    assert_eq!(
        oid_mask_ranges(&db, 4, 100).unwrap(),
        MaskRanges::Ranges(vec![(5, 6)])
    );
    // The first volume does not know 100.
    assert!(matches!(
        oid_mask_ranges(&db, 1, 100).unwrap(),
        MaskRanges::AlgorithmNotInVolume { .. }
    ));
}

#[test]
fn the_other_volumes_columns_are_opened_first() {
    // A fault in the second volume's column is reported for a request in the first volume
    // (x_GetColumnId opens the columns of every volume).
    let dir = TempDir::unique("seqdb-mask-order");
    for volume in ["mask_nucl_mv.00", "mask_nucl_mv.01"] {
        copy_files(volume, &["nin", "nsq", "nhr", "naa", "nab", "nac"], &dir);
    }
    copy_files("mask_nucl_mv", &["nal"], &dir);
    patch(&dir.join("mask_nucl_mv.01.naa"), 3, &[9]);
    let db = open_masked(&db_in(&dir, "mask_nucl_mv")).unwrap();
    let error = oid_mask_ranges(&db, 0, 30).unwrap_err();
    assert_eq!(
        format_message(&error),
        "Column file uses unknown format_version."
    );
}

// The integers (`NStr::StringToInt`) are tested with `crate::ncbi_str`.
#[test]
fn splits_follow_ncbi() {
    let split: [(&str, &[&str]); 9] = [
        ("", &[]),
        ("30", &["30"]),
        ("30:", &["30", ""]),
        (":", &["", ""]),
        (":a", &["", "a"]),
        ("a::b", &["a", "", "b"]),
        ("a:b:c:d", &["a", "b", "c", "d"]),
        ("a:b:c:d:", &["a", "b", "c", "d", ""]),
        ("::", &["", "", ""]),
    ];
    for (text, items) in split {
        assert_eq!(ncbi_split(text), items, "{text:?}");
    }
}

// Review 1 F3 of M4a-2a: a search reads the blobs of a block of sequences with one read of the
// offset array's entries and one of the data (`Column::read_blobs`); each sequence's blob, or
// error, is the one `Column::blob` reads alone (NCBI's `GetBlob`, seqdbcol.cpp:322-352): the
// sequences before the first that fails read, it and those after it give its error.
#[test]
fn a_block_of_blobs_gives_each_sequence_s_blob_or_the_first_error() {
    let blobs: Vec<Vec<u8>> = [&b"aa"[..], b"", b"bbb", b"c", b"", b"dddd", b"e", b"ff"]
        .iter()
        .map(|blob| blob.to_vec())
        .collect();
    let (dir, name) = made_column(&[("7", "20:window=12")], &blobs);
    let index = dir.join("mask_nucl_v4.naa");
    let same_as_alone = |what: &str| {
        let db = open_masked(&name).unwrap();
        let column = db.volumes()[0].mask_column().unwrap().unwrap();
        let alone: Vec<Result<Vec<u8>, String>> = (0..8)
            .map(|oid| column.blob(oid).map_err(|error| error.to_string()))
            .collect();
        let mut block = column::ColumnBlobs::default();
        for first in 0..8u32 {
            for end in first + 1..=8 {
                column.read_blobs(first, end, &mut block);
                let first_error = alone[first as usize..end as usize]
                    .iter()
                    .position(|blob| blob.is_err())
                    .map(|at| first + at as u32);
                for oid in first..end {
                    let expected = match first_error {
                        Some(failed) if oid >= failed => {
                            Err(alone[failed as usize].clone().unwrap_err())
                        }
                        _ => alone[oid as usize].clone(),
                    };
                    let read = block
                        .blob(oid)
                        .map(<[u8]>::to_vec)
                        .map_err(|error| error.to_string());
                    assert_eq!(
                        read, expected,
                        "{what}: block {first}..{end}, sequence {oid}"
                    );
                }
            }
        }
        alone
    };
    let alone = same_as_alone("as written");
    assert!(alone
        .iter()
        .zip(&blobs)
        .all(|(read, blob)| read.as_ref() == Ok(blob)));
    // The data file cut inside the blob of sequence 7.
    let data = dir.join("mask_nucl_v4.nac");
    let written = std::fs::read(&data).unwrap();
    std::fs::write(&data, &written[..written.len() - 1]).unwrap();
    let alone = same_as_alone("a cut data file");
    assert!(alone[6].is_ok());
    assert!(alone[7]
        .as_ref()
        .unwrap_err()
        .contains("passes the end of the file"));
    std::fs::write(&data, &written).unwrap();
    // The entry of sequence 6 below that of 5: sequence 5's range ends before it starts.
    let mut bytes = std::fs::read(&index).unwrap();
    let entries = bytes.len() - 4 * 9;
    let six = entries + 4 * 6;
    bytes[six..six + 4].copy_from_slice(&2i32.to_be_bytes());
    std::fs::write(&index, &bytes).unwrap();
    let alone = same_as_alone("an entry below the one before it");
    assert!(alone[5]
        .as_ref()
        .unwrap_err()
        .contains("the data range of sequence 5 ends (2)"));
    assert!(alone[4].is_ok() && alone[6].is_ok());
    // The offset array cut after the entry of sequence 4: sequences 4 to 7 lack their end.
    bytes.truncate(entries + 4 * 5);
    std::fs::write(&index, &bytes).unwrap();
    let alone = same_as_alone("a cut offset array");
    assert!(alone[3].is_ok());
    assert!(alone[4]
        .as_ref()
        .unwrap_err()
        .contains("the offset array of the column ends before the entry of sequence 4"));
}

/// A mask column of `num_oids` sequences written by the column writer of `makeblastdb
/// -mask_data` into `dir` (`edge.naa`, `edge.nab`, `edge.nac`), whose sequences `with_blob`
/// have a blob of 8 bytes and the others none.
fn write_edge_column(dir: &TempDir, num_oids: u32, with_blob: &[u32]) -> super::column::Column {
    let base = db_in(dir, "edge");
    let mut column = crate::writedb::column::Column::new(
        base.as_bytes(),
        false,
        0,
        0,
        super::column::MASK_DATA_TITLE,
        &Default::default(),
        b"Fri Nov 14 12:00:00 2026",
        0,
    );
    for oid in 0..num_oids {
        let blob: &[u8] = if with_blob.contains(&oid) {
            &[0, 0, 0, 1, 0, 0, 0, 2]
        } else {
            &[]
        };
        column.add_blob(blob, blob).unwrap();
    }
    column.close().unwrap();
    column.rename_single();
    super::column::Column::open(&dir.join("edge.naa"), &dir.join("edge.nac")).unwrap()
}

// No NCBI counterpart (reads only): the window of `Column::first_blob_in` (16,384 entries per
// read of the offset array) is LOSAT's; NCBI's search reads the blob of each searched sequence
// (seqsrc_seqdb.cpp:318-321).
/// `Column::first_blob_in` (the D5 scan of a search with `-db_soft_mask`) reads the offset array
/// 16,384 entries at a time: a blob on either side of a window's edge is found from a start at,
/// before and after a window's start, a range that ends at the blob finds none, and a damaged
/// entry past the edge ends the scan as `Column::read_blobs` meets it, with an integrity error
/// that a search reports as NCBI's (review 2 T3 and F1 of series NP, M4a-2a).
#[test]
fn the_offset_scan_finds_a_blob_on_either_side_of_its_window_edge() {
    const WINDOW: u32 = 1 << 14;
    let num_oids = 2 * WINDOW + 10;
    for at in [WINDOW - 1, WINDOW, WINDOW + 1, 2 * WINDOW] {
        let dir = TempDir::unique("seqdb-mask-edge");
        let column = write_edge_column(&dir, num_oids, &[at]);
        for first in [0, 1, WINDOW - 1, at] {
            assert_eq!(
                column.first_blob_in(first, num_oids),
                Some(true),
                "{at} from {first}"
            );
        }
        assert_eq!(column.first_blob_in(0, at), None, "{at}: before it");
        assert_eq!(
            column.first_blob_in(at + 1, num_oids),
            None,
            "{at}: after it"
        );
        assert_eq!(column.first_blob_in(at, at + 1), Some(true), "{at}: itself");
        let mut blobs = super::column::ColumnBlobs::default();
        column.read_blobs(0, num_oids, &mut blobs);
        assert_eq!(blobs.blob(at).unwrap().len(), 8);
        assert!(blobs.blob(at - 1).unwrap().is_empty());
    }
    // The entry that ends the blob of WINDOW + 1 (and starts the next) set past the data file:
    // the scan from before the edge stops there without a blob (`Some(false)`), and the reader
    // of the blobs fails that sequence with an integrity error.
    let dir = TempDir::unique("seqdb-mask-edge");
    drop(write_edge_column(&dir, num_oids, &[2 * WINDOW]));
    let offsets_end = std::fs::metadata(dir.join("edge.naa")).unwrap().len() as usize;
    let entry = offsets_end - 4 * (num_oids - (WINDOW + 1)) as usize;
    patch(&dir.join("edge.naa"), entry, &1000i32.to_be_bytes());
    let column = super::column::Column::open(&dir.join("edge.naa"), &dir.join("edge.nac")).unwrap();
    assert_eq!(column.first_blob_in(0, num_oids), Some(false));
    assert_eq!(column.first_blob_in(WINDOW + 2, num_oids), Some(false));
    let mut blobs = super::column::ColumnBlobs::default();
    column.read_blobs(WINDOW - 5, WINDOW + 5, &mut blobs);
    assert!(blobs.blob(WINDOW).unwrap().is_empty());
    let error = blobs.blob(WINDOW + 1).unwrap_err();
    assert!(matches!(error, SeqDbError::Integrity { .. }), "{error}");
    assert_eq!(
        format_message(error),
        "byte range 0..1000 passes the end of the file (8 bytes)"
    );
    assert_eq!(error.ncbi_message(), None);
    assert_eq!(
        error.ncbi_search_message(),
        Some("Database memory map file error")
    );
}
