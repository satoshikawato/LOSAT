//! Damaged copies of the database files that [`SeqDb`] opens and reads: the index (`.pin`,
//! `.nin`), sequence (`.psq`, `.nsq`) and header (`.phr`, `.nhr`) files of versions 4 and 5, two
//! alias files (`.pal`, `.nal`) and a volume index that one of them names, and the index (`.?aa`)
//! and little-endian data (`.?ac`) files of the mask columns. Each target file of a fixture under
//! `LOSAT/tests/seqdb/db` is cut at many lengths, then damaged in rounds drawn from a fixed seed:
//! bits flipped, a 4-byte word (a length, a count or an offset) rewritten, or some of its first
//! 64 bytes written. After each damage the database is opened, and its sequences, headers,
//! blocks and masks are read through the calls that the searches and `blastdbcmd` make
//! (`exercise`). Any result but a panic or a hang is accepted: an error or, where the damage
//! leaves a readable file, a value. The loops stop at `MAX_ORDINALS` sequences and `MAX_BLOCKS`
//! ranges, so a damaged count cannot keep a case going. A panic is caught and named with its
//! file and case, and the test fails listing them all. Each target must also have seeded rounds
//! that opened and seeded rounds whose outcome (opened or not, the number of errors) differs from
//! the intact copy's, so that the damage reaches the reader.
//!
//! The LMDB files (`.pdb`, `.ndb`) are damaged by `corrupt_files_give_errors_not_panics`
//! (`lmdb_read.rs`), and the index files on the `LOSAT_X_DBIDXREAD=0` path by
//! `open_gives_the_errors_of_parse` (`x_dbidxread_tests.rs`). The form follows those tests and
//! `damaged_files_never_panic` (`tax_sqlite.rs`); the generator is the xorshift of
//! `isam_tests.rs`. The generator, the damage and the temporary directory are shared with
//! `seqid_taxid_damaged_tests.rs`.

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};

use super::alias::SearchPath;
use super::volume::SequenceBlock;
use super::{RebuildDna, SeqDb, SeqDbError, SeqType};
use crate::utils::test_dir::{ncbi_path, TempDir};

/// Seeded rounds of damage per target file, after the cuts.
const ROUNDS: usize = 1000;
/// The most sequences read of a damaged database. The fixtures hold at most 30 (`alias_nested`).
const MAX_ORDINALS: u32 = 64;
/// The most block or header ranges read of a damaged database.
const MAX_BLOCKS: usize = 64;

fn fixture_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db")
}

/// Marsaglia's xorshift64, as in `isam_tests.rs`.
pub(super) struct Rng(u64);

impl Rng {
    /// A generator seeded from the bytes of `name`: the v4 and v5 fixtures have files of the
    /// same bytes and the same length of name, which then get different damage.
    pub(super) fn seeded(name: &str) -> Self {
        let seed = name.bytes().fold(0x5eed_0000_0000_0001u64, |seed, byte| {
            seed.rotate_left(7) ^ u64::from(byte)
        });
        Self(seed | 1)
    }

    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

/// Copies every file of `from` whose name starts with one of `stems` followed by a dot.
pub(super) fn copy_fixtures(dir: &Path, from: &Path, stems: &[&str]) {
    let mut copied = 0;
    for entry in std::fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().into_string().unwrap();
        if stems.iter().any(|stem| {
            name.strip_prefix(stem)
                .is_some_and(|rest| rest.starts_with('.'))
        }) {
            std::fs::copy(entry.path(), dir.join(&name)).unwrap();
            copied += 1;
        }
    }
    assert!(copied > 0, "no fixture files for {stems:?}");
}

/// The path of `stem` in `dir`, as the text the database reader takes.
pub(super) fn name(dir: &Path, stem: &str) -> String {
    dir.join(stem).to_str().unwrap().to_string()
}

/// How a seeded round damages a file.
#[derive(Clone, Copy, Debug)]
pub(super) enum Damage {
    /// The file cut to a length drawn below its length.
    Cut,
    /// One to four bits flipped anywhere.
    Bits,
    /// A 4-byte word at a multiple of 4 set, in either byte order, to a value that breaks a
    /// length, count or offset: 0, 1, 2^31 - 1, 2^31, 2^32 - 1, the file length minus one, the
    /// file length, plus one or doubled, or the old value plus or minus one.
    Word,
    /// One to four of the first 64 bytes set to drawn values.
    Head,
}

fn damage(orig: &[u8], rng: &mut Rng, round: usize) -> (Damage, Vec<u8>) {
    let mut bytes = orig.to_vec();
    let kind = [Damage::Cut, Damage::Bits, Damage::Word, Damage::Head][round % 4];
    if bytes.is_empty() {
        return (kind, bytes);
    }
    match kind {
        Damage::Cut => bytes.truncate(rng.below(orig.len())),
        Damage::Bits => {
            for _ in 0..1 + rng.below(4) {
                let at = rng.below(bytes.len());
                bytes[at] ^= 1 << rng.below(8);
            }
        }
        Damage::Word => {
            if bytes.len() >= 4 {
                let at = rng.below(bytes.len() / 4) * 4;
                let big_endian = rng.next().is_multiple_of(2);
                let word: [u8; 4] = bytes[at..at + 4].try_into().unwrap();
                let old = if big_endian {
                    u32::from_be_bytes(word)
                } else {
                    u32::from_le_bytes(word)
                };
                let len = orig.len() as u32;
                let values = [
                    0,
                    1,
                    i32::MAX as u32,
                    1 << 31,
                    u32::MAX,
                    len - 1,
                    len,
                    len + 1,
                    len.wrapping_mul(2),
                    old.wrapping_add(1),
                    old.wrapping_sub(1),
                ];
                let value = values[rng.below(values.len())];
                let new = if big_endian {
                    value.to_be_bytes()
                } else {
                    value.to_le_bytes()
                };
                bytes[at..at + 4].copy_from_slice(&new);
            }
        }
        Damage::Head => {
            let head = bytes.len().min(64);
            for _ in 0..1 + rng.below(4) {
                let at = rng.below(head);
                bytes[at] = rng.next() as u8;
            }
        }
    }
    (kind, bytes)
}

/// A damaged copy of a target file.
pub(super) struct Case {
    /// `None` for a cut of the intact file, else the seeded round and its damage.
    pub(super) round: Option<(usize, Damage)>,
    pub(super) bytes: Vec<u8>,
}

impl Case {
    pub(super) fn describe(&self) -> String {
        match self.round {
            None => format!("cut to {} bytes", self.bytes.len()),
            Some((round, kind)) => format!("round {round} ({kind:?})"),
        }
    }
}

/// The cases of a target file: every cut length of a small file and a spread of them for a
/// larger one, then `ROUNDS` seeded rounds of damage.
pub(super) fn cases(orig: &[u8], rng: &mut Rng) -> Vec<Case> {
    let step = orig.len().div_ceil(256).max(1);
    let mut cases: Vec<Case> = (0..orig.len())
        .step_by(step)
        .map(|cut| Case {
            round: None,
            bytes: orig[..cut].to_vec(),
        })
        .collect();
    for round in 0..ROUNDS {
        let (kind, bytes) = damage(orig, rng, round);
        cases.push(Case {
            round: Some((round, kind)),
            bytes,
        });
    }
    cases
}

/// What the cases of one target file gave.
#[derive(Default)]
struct Tally {
    opened: usize,
    errors: usize,
    digest: u64,
}

impl Tally {
    fn mix(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.digest = (self.digest ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    /// The value of `result`, or `None` after counting its error. The text and NCBI's form of
    /// the error are made for every error, damaged file or not.
    fn check<T>(&mut self, result: Result<T, SeqDbError>) -> Option<T> {
        match result {
            Ok(value) => Some(value),
            Err(error) => {
                let _ = error.to_string();
                let _ = error.ncbi_message();
                let _ = error.ncbi_search_message();
                self.errors += 1;
                None
            }
        }
    }
}

/// Opens the database `name` (in the directory `dir`) and reads it through the calls of the
/// searches and of `blastdbcmd`.
fn exercise(dir: &Path, name: &str, seqtype: SeqType, masks: bool, tally: &mut Tally) {
    // `blastdbcmd -info` and the metadata read the alias files again, without the volumes.
    let path = SearchPath::new(dir, None, None);
    tally.check(SeqDb::info_volumes(name.as_bytes(), seqtype, &path));
    tally.check(SeqDb::volume_and_alias_paths(
        name.as_bytes(),
        seqtype,
        &path,
    ));
    let Some(db) = tally.check(SeqDb::open(name, seqtype)) else {
        return;
    };
    tally.opened += 1;
    let _ = (db.title(), db.date(), db.total_length());
    tally.check(db.max_length());
    let _ = (db.min_length(), db.is_version5());
    tally.check(db.statistics_numbers());
    tally.check(db.has_parsed_seqids());
    let ordinals = db.num_seqs().min(MAX_ORDINALS);
    for ordinal in 0..ordinals {
        if let Some(block) = tally.check(db.read_sequence(ordinal)) {
            read_letters(&block, seqtype, tally);
        }
        if let Some(block) = tally.check(db.x_read_sequence_mapped(ordinal)) {
            read_letters(&block, seqtype, tally);
        }
        match seqtype {
            SeqType::Protein => {
                tally.check(db.protein_length(ordinal));
            }
            SeqType::Nucleotide => {
                listed_as_whole(&db, ordinal);
                if let Some(length) = tally.check(db.nucleotide_length(ordinal)) {
                    let ranges = [
                        (0, length.min(40)),
                        (length / 2, length),
                        (length, length + 1),
                    ];
                    for (from, to) in ranges {
                        for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
                            tally.check(db.nucleotide_iupac_range(ordinal, from, to, rebuild));
                        }
                    }
                    if let Some(ambiguity) =
                        tally.check(db.nucleotide_ambiguity(ordinal, RebuildDna::Na8))
                    {
                        tally.check(db.nucleotide_iupac_range_with(ordinal, 0, length, &ambiguity));
                    }
                }
            }
        }
        tally.check(db.deflines(ordinal));
        tally.check(db.read_header(ordinal));
        tally.check(db.defline_set(ordinal));
        tally.check(db.defline_taxids(ordinal));
    }
    // The blocks of the sequence file, of 1 KiB each: one at a time as `next_block` gives them
    // and as `x_next_blocks` lists them, read by each of the block readers.
    let mut ranges = Vec::new();
    let mut first = 0;
    while ranges.len() < MAX_BLOCKS {
        let Some(range) = db.next_block(first, 1024) else {
            break;
        };
        ranges.push(range);
        let next = range.first_ordinal.saturating_add(range.len().max(1));
        if next <= first {
            break;
        }
        first = next;
    }
    ranges.extend(db.x_next_blocks(0, 1024, MAX_BLOCKS));
    ranges.extend(db.x_block_range(0, ordinals));
    // A worker's buffer, read again from one block to the next.
    let mut kept = Vec::new();
    for range in ranges {
        if let Some(block) = tally.check(db.read_block(range)) {
            read_letters(&block, seqtype, tally);
        }
        if let Some(block) = tally.check(db.x_read_block_into(range, &mut kept)) {
            read_letters(&block, seqtype, tally);
            block.x_into_kept(&mut kept);
        }
        tally.check(db.x_read_block_into(range, &mut Vec::new()));
        let end = range.first_ordinal.saturating_add(range.len());
        match seqtype {
            SeqType::Protein => {
                tally.check(db.x_protein_lengths(range.first_ordinal, end));
            }
            SeqType::Nucleotide => {
                tally.check(db.check_nucleotide_search_block(range));
            }
        }
    }
    // The header ranges that the searches visit before they report. A damaged count opens up to
    // 2^31 - 1 sequences whose offsets lie past the mapping (NCBI's constructor reads none of
    // them, line RG item T8k): the first `MAX_BLOCKS` ranges are taken without the list of all.
    for max_seqs in [2, 1024] {
        let ranges = if db.x_header_range_count(max_seqs) <= MAX_BLOCKS {
            db.header_ranges(max_seqs)
        } else {
            (0..MAX_BLOCKS)
                .map(|index| db.x_header_range(max_seqs, index))
                .collect()
        };
        for range in ranges {
            db.visit_deflines(range, |_, result| {
                tally.check(result);
                true
            });
            db.visit_defline_taxids(range, |_, result| {
                tally.check(result);
                true
            });
            db.visit_defline_set_taxids(range, |_, result| {
                tally.check(result);
                true
            });
        }
    }
    if masks {
        if let Some(algorithms) = tally.check(db.mask_algorithms()) {
            tally.check(algorithms.descriptions());
            for id in algorithms.ids().into_iter().take(8) {
                tally.check(algorithms.details(id));
                for ordinal in 0..ordinals {
                    tally.check(
                        db.locate_oid(ordinal)
                            .and_then(|at| db.mask_ranges_at(at, id)),
                    );
                }
            }
        }
    }
}

/// The traceback's read of nucleotide `ordinal` with its packed bytes in the file
/// (`SeqDb::x_read_listed_letters`) gives the letters and errors of the sequence read whole.
fn listed_as_whole(db: &SeqDb, ordinal: u32) {
    let read = |min_bases: Option<u64>| -> Result<_, String> {
        let text = |error: SeqDbError| error.to_string();
        let stored = db
            .x_read_listed_letters(
                ordinal,
                min_bases.map(|min| (min, (|| true) as fn() -> bool)),
                false,
            )
            .map_err(text)?;
        let length = stored.block().nucleotide_len(0).map_err(text)?;
        let (_, runs, reach) = stored.block().nucleotide_stored_reach(0).map_err(text)?;
        let ranges = [(0, length / 3), (length / 2, length - length / 8)];
        let slices = [true, false]
            .map(|slices| stored.x_blastna_ranges(&ranges, slices, None).map_err(text));
        let whole = stored.x_blastna_whole(false, length, &runs).map_err(text)?;
        let overrun = stored.block().overrun_error(0).to_string();
        Ok((length, runs, reach, slices, whole, overrun))
    };
    let (listed, whole) = (read(Some(0)), read(None));
    assert!(
        listed == whole,
        "sequence {ordinal} in the file: {:?}, whole: {:?}",
        listed.map(|read| (read.0, read.1)),
        whole.map(|read| (read.0, read.1))
    );
}

/// Decodes every sequence of a block in each form the searches take.
fn read_letters(block: &SequenceBlock, seqtype: SeqType, tally: &mut Tally) {
    for i in 0..block.len() {
        match seqtype {
            SeqType::Protein => {
                tally.mix(block.protein(i));
                // The searches' view, whose blocks (`read_protein_search_block`) hold the byte
                // before every protein; a block of `read_block` whose first protein starts the
                // sequence file holds none before it (line RG item T8p).
                let starts_the_bytes =
                    std::ptr::eq(block.protein(0).as_ptr(), block.protein_bytes().as_ptr());
                if i > 0 || !starts_the_bytes {
                    let _ = block.protein_with_sentinels(i).len();
                }
            }
            SeqType::Nucleotide => {
                tally.mix(block.nucleotide_packed(i));
                tally.mix(block.ambiguity_bytes(i));
                tally.check(block.nucleotide_len(i));
                if let Ok(length) = block.nucleotide_len(i) {
                    tally.check(block.ambiguity_runs(i, RebuildDna::Na8, length));
                    tally.check(block.ambiguity_runs(i, RebuildDna::Na4, length));
                }
                tally.check(block.nucleotide_blastna(i));
                tally.check(block.x_nucleotide_blastna_mapped(i));
                tally.check(block.nucleotide_iupac(i));
                tally.check(block.nucleotide_stored(i));
            }
        }
    }
}

/// Damages each file of `targets` (in turn, the others intact) of the databases `stems`, and
/// reads the database `open` after each damage. Fails listing every case that panicked and
/// every target whose damage did not reach the reader.
fn sweep(tag: &str, stems: &[&str], open: &str, seqtype: SeqType, masks: bool, targets: &[&str]) {
    let dir = TempDir::unique(&format!("damaged-{tag}"));
    copy_fixtures(&dir, &fixture_dir(), stems);
    let name = name(&dir, open);
    let mut intact = Tally::default();
    exercise(&dir, &name, seqtype, masks, &mut intact);
    assert_eq!(intact.opened, 1, "{tag}: the intact copy must open");
    let mut problems = Vec::new();
    for target in targets {
        let path = dir.join(target);
        let orig = std::fs::read(&path).unwrap();
        let mut rng = Rng::seeded(&format!("{tag}/{target}"));
        let mut tally = Tally::default();
        let (mut seeded_opened, mut seeded_changed) = (0, 0);
        for case in cases(&orig, &mut rng) {
            std::fs::write(&path, &case.bytes).unwrap();
            let (opened, errors) = (tally.opened, tally.errors);
            tally.digest = 0;
            let outcome = catch_unwind(AssertUnwindSafe(|| {
                exercise(&dir, &name, seqtype, masks, &mut tally)
            }));
            if case.round.is_some() {
                seeded_opened += usize::from(tally.opened > opened);
                if tally.opened == opened
                    || tally.errors - errors != intact.errors
                    || tally.digest != intact.digest
                {
                    seeded_changed += 1;
                }
            }
            if outcome.is_err() {
                problems.push(format!("{target}: {} panicked", case.describe()));
            }
        }
        std::fs::write(&path, &orig).unwrap();
        if seeded_opened == 0 || seeded_changed == 0 {
            problems.push(format!(
                "{target}: the seeded damage did not reach the reader (opened {seeded_opened}, \
                 changed {seeded_changed} of {ROUNDS})"
            ));
        }
    }
    assert!(
        problems.is_empty(),
        "{tag}: {} problems:\n{}",
        problems.len(),
        problems.join("\n")
    );
}

#[test]
fn damaged_protein_volume_files_never_panic() {
    sweep(
        "p4",
        &["prot_v4"],
        "prot_v4",
        SeqType::Protein,
        false,
        &["prot_v4.pin", "prot_v4.psq", "prot_v4.phr"],
    );
    sweep(
        "p5",
        &["prot_v5"],
        "prot_v5",
        SeqType::Protein,
        false,
        &["prot_v5.pin", "prot_v5.psq", "prot_v5.phr"],
    );
}

#[test]
fn damaged_nucleotide_volume_files_never_panic() {
    sweep(
        "n4",
        &["nucl_v4"],
        "nucl_v4",
        SeqType::Nucleotide,
        false,
        &["nucl_v4.nin", "nucl_v4.nsq", "nucl_v4.nhr"],
    );
    sweep(
        "n5",
        &["nucl_v5"],
        "nucl_v5",
        SeqType::Nucleotide,
        false,
        &["nucl_v5.nin", "nucl_v5.nsq", "nucl_v5.nhr"],
    );
}

#[test]
fn damaged_alias_files_never_panic() {
    sweep(
        "nal",
        &["nucl_mv"],
        "nucl_mv",
        SeqType::Nucleotide,
        false,
        &["nucl_mv.nal", "nucl_mv.03.nin"],
    );
    sweep(
        "pal",
        &["alias_nested", "prot_v4", "prot_mv", "prot_old"],
        "alias_nested",
        SeqType::Protein,
        false,
        &["alias_nested.pal", "prot_mv.pal"],
    );
}

/// The index (`.?aa`) and the little-endian data (`.?ac`) of the mask column. The big-endian
/// data file (`.?ab`) is not read when the little-endian one exists (`column::open_all`).
#[test]
fn damaged_column_files_of_masks_never_panic() {
    sweep(
        "nmask",
        &["mask_nucl_v4"],
        "mask_nucl_v4",
        SeqType::Nucleotide,
        true,
        &["mask_nucl_v4.naa", "mask_nucl_v4.nac"],
    );
    sweep(
        "pmask",
        &["mask_prot_v4"],
        "mask_prot_v4",
        SeqType::Protein,
        true,
        &["mask_prot_v4.paa", "mask_prot_v4.pac"],
    );
}

/// A version 4 protein index file: the title `in.fa`, no date, 7 sequences of 1,234 letters in
/// all, and the longest of 9.
fn index_bytes() -> Vec<u8> {
    let mut bytes = Vec::new();
    bytes.extend(4u32.to_be_bytes());
    bytes.extend(1u32.to_be_bytes());
    bytes.extend(5u32.to_be_bytes());
    bytes.extend(b"in.fa");
    bytes.extend(0u32.to_be_bytes());
    bytes.extend(7u32.to_be_bytes());
    bytes.extend(1234u64.to_le_bytes());
    bytes.extend(9u32.to_be_bytes());
    bytes
}

/// The header of an index file as NCBI's constructor of `CSeqDBIdxFile` reads it through the
/// mapping (`IndexFile::read_mapped_header`): a file that ends early reads as zeros up to the end
/// of its last page, a file of no bytes is mapped as a null pointer (NCBI crashes), and a read past the page leaves
/// the mapping (what NCBI reads there depends on its memory).
#[test]
fn a_mapped_index_header_reads_zeros_to_the_end_of_the_page() {
    use super::index::IndexFile;
    let dir = TempDir::unique("damaged-mappedheader");
    let read = |bytes: &[u8]| {
        let path = dir.join("db.pin");
        std::fs::write(&path, bytes).unwrap();
        IndexFile::read_mapped_header(&super::file::DbFile::open(&path).unwrap(), SeqType::Protein)
    };
    let whole = index_bytes();
    let header = read(&whole).unwrap();
    assert_eq!(
        (
            header.title.as_slice(),
            header.date.as_slice(),
            header.num_oids,
            header.volume_length,
            header.lmdb_file
        ),
        (b"in.fa".as_slice(), b"".as_slice(), 7, 1234, None)
    );
    // Cut inside the title's length: the title is empty and every count after it is 0.
    let header = read(&whole[..10]).unwrap();
    assert_eq!(
        (header.title.len(), header.num_oids, header.volume_length),
        (0, 0, 0)
    );
    // Cut before the last byte of the count of sequences: the missing byte is 0, so is the count.
    let header = read(&whole[..24]).unwrap();
    assert_eq!(
        (
            header.title.as_slice(),
            header.num_oids,
            header.volume_length
        ),
        (b"in.fa".as_slice(), 0, 0)
    );
    // Cut after the count: the length is 0.
    let header = read(&whole[..25]).unwrap();
    assert_eq!((header.num_oids, header.volume_length), (7, 0));
    // A file that is no version of the format.
    for cut in [1, 2, 3] {
        assert!(matches!(
            read(&whole[..cut]),
            Err(SeqDbError::Format { message, .. })
                if message == "Error: Not a valid version 4 or 5 database."
        ));
    }
    // Of the wrong type: 7 bytes hold the version and 3 of the 4 bytes of the type (a protein
    // index file is type 1: its last byte is the one that is missing).
    assert!(matches!(
        read(&whole[..7]),
        Err(SeqDbError::Format { message, .. })
            if message == "Error: requested sequence type does not match DB."
    ));
    // No bytes: no mapping, NCBI maps a null pointer and crashes. A title that is longer than
    // the page leaves the mapping: what NCBI reads there depends on its memory.
    assert!(matches!(read(&[]), Err(SeqDbError::NcbiCrashes { .. })));
    let mut long = whole.clone();
    long[8..12].copy_from_slice(&5000u32.to_be_bytes());
    assert!(matches!(read(&long), Err(SeqDbError::Unsupported { .. })));
}

/// What every reader of an index file gives for the volume `stem` of `seqtype` in `dir`, whose
/// index file is `index`: makeblastdb's open of the database it wrote
/// (`IndexFile::read_mapped_header`), the parse of the file's bytes and its open with the arrays
/// left in it (`IndexFile::parse`, `IndexFile::open`), the open of the volume with its arrays held
/// or read where they are needed (`LOSAT_X_DBIDXREAD`), and the open of the database by name of
/// the searches, blastdbcmd and makeblastdb's `-input_type blastdb`.
fn index_readers(
    dir: &Path,
    stem: &str,
    seqtype: SeqType,
    index: &Path,
) -> [(&'static str, Result<(), SeqDbError>); 6] {
    use super::file::DbFile;
    use super::index::IndexFile;
    use super::volume::Volume;
    use super::XDbIdxRead;
    fn unit<T>(result: Result<T, SeqDbError>) -> Result<(), SeqDbError> {
        result.map(|_| ())
    }
    let bytes = std::fs::read(index).unwrap();
    let base = dir.join(stem);
    let search = SearchPath::new(dir, None, None);
    [
        (
            "read_mapped_header",
            unit(IndexFile::read_mapped_header(
                &DbFile::open(index).unwrap(),
                seqtype,
            )),
        ),
        ("parse", unit(IndexFile::parse(&bytes, seqtype, index))),
        (
            "open",
            unit(IndexFile::open(
                DbFile::open(index).unwrap().zero_pad_last_page(),
                seqtype,
            )),
        ),
        (
            "volume held",
            unit(Volume::open_as(&base, seqtype, XDbIdxRead::Off)),
        ),
        (
            "volume read",
            unit(Volume::open_as(&base, seqtype, XDbIdxRead::On)),
        ),
        (
            "database",
            unit(SeqDb::open_in(stem.as_bytes(), seqtype, &search)),
        ),
    ]
}

/// The index file `index` as the reader `reader` of [`index_readers`] names it in a refusal: the
/// open of the database by name names its volumes' files as NCBI's database reader names them
/// ([`ncbi_path`]: under `/private/var` for macOS's temporary directory); the readers given the
/// file or the volume's path name it as given.
fn named_by(reader: &str, index: &Path) -> PathBuf {
    match reader {
        "database" => ncbi_path(index),
        _ => index.to_path_buf(),
    }
}

/// An index file of no bytes (line RG item T8h): NCBI maps it as a null pointer and crashes at
/// its first read (SIGSEGV in every program that opens the database), and every reader of LOSAT's
/// gives the one refusal (`IndexFile::read_header`, readers as `index_readers` names them). Both
/// types, the other files of the volume as built or empty (the files a failed build leaves).
#[test]
fn an_empty_index_file_is_one_refusal_for_every_reader() {
    for (stem, seqtype, ext) in [
        ("prot_v4", SeqType::Protein, "pin"),
        ("nucl_v5", SeqType::Nucleotide, "nin"),
    ] {
        for others_empty in [false, true] {
            let dir = TempDir::unique("damaged-emptyindex");
            copy_fixtures(&dir, &fixture_dir(), &[stem]);
            for entry in std::fs::read_dir(&*dir).unwrap() {
                let path = entry.unwrap().path();
                if others_empty || path.extension().is_some_and(|x| x == ext) {
                    std::fs::write(&path, b"").unwrap();
                }
            }
            let index = dir.join(format!("{stem}.{ext}"));
            for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
                let want = format!(
                    "{}: unsupported database: the index file has no bytes, which NCBI maps as a \
                     null pointer {}",
                    named_by(reader, &index).display(),
                    super::NCBI_CRASHES_ON_IT
                );
                let error = result.expect_err(reader);
                assert!(
                    error.ncbi_crashes(),
                    "{stem} {others_empty} {reader}: {error:?}"
                );
                assert_eq!(error.to_string(), want, "{stem} {others_empty} {reader}");
            }
        }
    }
}

/// The volumes of `index_header_past_the_page`: (stem, type, extension, offset of the title's
/// length, number of strings in the header: the title, the LMDB file's name of version 5, the
/// date).
const HEADER_FIXTURES: [(&str, SeqType, &str, usize, usize); 2] = [
    ("prot_v4", SeqType::Protein, "pin", 8, 2),
    ("nucl_v5", SeqType::Nucleotide, "nin", 12, 3),
];

/// A copy of the volume `stem` in a new directory whose index file has `value` (big-endian) at
/// `at`; the directory, and the path of the index file.
fn index_with_u32(stem: &str, ext: &str, at: usize, value: u32) -> (TempDir, PathBuf) {
    let dir = TempDir::unique("damaged-indexheader");
    copy_fixtures(&dir, &fixture_dir(), &[stem]);
    let index = dir.join(format!("{stem}.{ext}"));
    let mut bytes = std::fs::read(&index).unwrap();
    bytes[at..at + 4].copy_from_slice(&value.to_be_bytes());
    std::fs::write(&index, bytes).unwrap();
    (dir, index)
}

/// The text of the refusal of the index file `index` of `file_len` bytes (mapped to 4096) whose
/// header read of `wanted` bytes at `at` passes the page (`index::past_mapping`).
fn header_past_text(index: &Path, wanted: usize, at: usize, file_len: u64) -> String {
    format!(
        "{}: unsupported database: the index file ends inside its header ({wanted} bytes wanted \
         at offset {at}, the file has {file_len} bytes) and NCBI BLAST+'s mapping of it ends at \
         4096: NCBI reads memory past its mapping there, whose bytes, or whether NCBI faults, \
         depend on its memory map",
        index.display()
    )
}

/// An index file whose header ends past the last 4 KiB page of its mapping (line RG items T8j
/// and T8t): NCBI reads memory past the mapping there (NCBI BLAST+ 2.17.0 with a file of one
/// page: a title of 5,000 bytes ends in SIGSEGV in most programs and `blastdbcmd -info` prints
/// counts that are not in the file; with 65,536 bytes SIGBUS or `Could not construct all
/// volumes.` from run to run; with 8,192 bytes, or with only the last byte of the longest length
/// past the page, the programs complete). The fields before the first read that passes the page
/// are known, and so is a title or a date that NCBI cuts at a NUL inside the page; each reader
/// refuses the first field past them it needs, with the one text of that read (readers as
/// `index_readers` names them): the open of a database for its searches needs every field up to
/// the total length, `blastdbcmd -list` only those of its letters (and, in version 5, the LMDB
/// file's name), the longest length is refused where it is read. Both versions.
#[test]
fn an_index_header_past_its_page_is_refused_at_the_first_field_past_it_a_reader_needs() {
    use super::index::{HeaderField, IndexFile};
    let fields = [
        HeaderField::Title,
        HeaderField::LmdbFile,
        HeaderField::Date,
        HeaderField::NumOids,
        HeaderField::VolumeLength,
        HeaderField::MaxLength,
    ];
    let unsupported = |error: &SeqDbError, want: &str, case: &str| {
        assert!(
            matches!(error, SeqDbError::Unsupported { .. }) && error.ncbi_message().is_none(),
            "{case}: {error:?}"
        );
        assert_eq!(error.to_string(), want, "{case}");
    };
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        let fixture = fixture_dir().join(format!("{stem}.{ext}"));
        let bytes = std::fs::read(&fixture).unwrap();
        let file_len = bytes.len() as u64;
        assert!(file_len < 4000, "{stem}: {file_len}");
        let whole = IndexFile::parse(&bytes, seqtype, &fixture).unwrap();
        let v5 = whole.lmdb_file.is_some();
        assert_eq!(v5, strings == 3, "{stem}");
        let plain = SeqDb::open_in(
            stem.as_bytes(),
            seqtype,
            &SearchPath::new(&fixture_dir(), None, None),
        )
        .unwrap();
        let title = title_at + 4;
        let date_at =
            title + whole.title.len() + whole.lmdb_file.as_ref().map_or(0, |n| 4 + n.len());
        let using = |dir: &Path, uses: Option<HeaderField>| {
            SeqDb::open_in_using(
                stem.as_bytes(),
                seqtype,
                &SearchPath::new(dir, None, None),
                uses,
            )
        };
        let parsed = |index: &Path| {
            IndexFile::parse(&std::fs::read(index).unwrap(), seqtype, index).unwrap()
        };
        // A title of 5,000 bytes: the page holds a NUL after the fixture's title (the high byte of
        // the next length), so the title is known; every field after it is not.
        let (dir, index) = index_with_u32(stem, ext, title_at, 5000);
        let want = header_past_text(&index, 5000, title, file_len);
        let want_db = header_past_text(&ncbi_path(&index), 5000, title, file_len);
        for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
            let case = format!("{stem} title {reader}");
            match reader {
                "read_mapped_header" => unsupported(&result.expect_err(&case), &want, &case),
                "database" => unsupported(&result.expect_err(&case), &want_db, &case),
                _ => result.unwrap_or_else(|error| panic!("{case}: {error:?}")),
            }
        }
        let header = parsed(&index);
        assert_eq!(
            header.title,
            [whole.title.as_slice(), b"\0"].concat(),
            "{stem}"
        );
        for field in fields {
            let case = format!("{stem} title {field:?}");
            match header.require(field) {
                Ok(()) => assert_eq!(field, HeaderField::Title, "{case}"),
                Err(error) => unsupported(&error, &want, &case),
            }
        }
        unsupported(&header.max_length().unwrap_err(), &want, stem);
        // `-list "%t"`: the title alone; in version 5 the LMDB file's name too, which is not known.
        let titled = using(&dir, Some(HeaderField::Title));
        let named = using(&dir, None);
        if v5 {
            unsupported(&titled.err().unwrap(), &want_db, stem);
            unsupported(&named.err().unwrap(), &want_db, stem);
        } else {
            assert_eq!(titled.unwrap().title(), plain.title(), "{stem}");
            assert!(!named.unwrap().is_version5(), "{stem}");
        }
        unsupported(
            &using(&dir, Some(HeaderField::Date)).err().unwrap(),
            &want_db,
            stem,
        );

        // A title of 5,000 bytes whose bytes in the page hold no NUL: the title is not known.
        let mut bytes_a = bytes[..title].to_vec();
        bytes_a[title_at..title].copy_from_slice(&5000u32.to_be_bytes());
        bytes_a.resize(4096, b'A');
        std::fs::write(&index, &bytes_a).unwrap();
        let want_a = header_past_text(&index, 5000, title, 4096);
        let want_a_db = header_past_text(&ncbi_path(&index), 5000, title, 4096);
        let header = parsed(&index);
        assert!(header.title.is_empty(), "{stem}");
        unsupported(
            &header.require(HeaderField::Title).unwrap_err(),
            &want_a,
            stem,
        );
        unsupported(
            &using(&dir, Some(HeaderField::Title)).err().unwrap(),
            &want_a_db,
            stem,
        );
        match using(&dir, None) {
            Ok(db) => assert!(!v5 && !db.is_version5(), "{stem}"),
            Err(error) => {
                assert!(v5, "{stem}");
                unsupported(&error, &want_a_db, stem)
            }
        }
        drop(dir);

        // A date of 5,000 bytes: the page holds a NUL at or after the fixture's date (its trailing
        // padding or the high byte of the count), so the title and the date are known; the counts
        // are not.
        let (dir, index) = index_with_u32(stem, ext, date_at, 5000);
        let want = header_past_text(&index, 5000, date_at + 4, file_len);
        let want_db = header_past_text(&ncbi_path(&index), 5000, date_at + 4, file_len);
        for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
            let case = format!("{stem} date {reader}");
            match reader {
                "read_mapped_header" => unsupported(&result.expect_err(&case), &want, &case),
                "database" => unsupported(&result.expect_err(&case), &want_db, &case),
                _ => result.unwrap_or_else(|error| panic!("{case}: {error:?}")),
            }
        }
        let header = parsed(&index);
        let date_cut = whole
            .date
            .iter()
            .position(|&byte| byte == 0)
            .unwrap_or(whole.date.len());
        assert_eq!(
            header.date,
            [&whole.date[..date_cut], b"\0"].concat(),
            "{stem}"
        );
        header.require(HeaderField::Date).unwrap();
        unsupported(
            &header.require(HeaderField::NumOids).unwrap_err(),
            &want,
            stem,
        );
        let dated = using(&dir, Some(HeaderField::Date)).unwrap();
        assert_eq!(
            (dated.title(), dated.date()),
            (plain.title(), plain.date()),
            "{stem}"
        );
        unsupported(
            &using(&dir, Some(HeaderField::NumOids)).err().unwrap(),
            &want_db,
            stem,
        );
        drop(dir);

        // Only the last byte of the longest length passes the page: the strings after the title
        // and the counts read as empty and 0 from the zeros of the page, and every reader opens;
        // the longest length is refused where it is read.
        let after = 4 * (strings - 1) + 16;
        let (dir, index) = index_with_u32(stem, ext, title_at, (4097 - title - after) as u32);
        let want = header_past_text(&index, 4, 4093, file_len);
        let want_db = header_past_text(&ncbi_path(&index), 4, 4093, file_len);
        for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
            result.unwrap_or_else(|error| panic!("{stem} longest {reader}: {error:?}"));
        }
        let header = parsed(&index);
        header.require(HeaderField::VolumeLength).unwrap();
        assert_eq!((header.num_oids, header.volume_length), (0, 0), "{stem}");
        unsupported(&header.max_length().unwrap_err(), &want, stem);
        let db = using(&dir, super::OPEN_USES).unwrap();
        assert_eq!((db.num_seqs(), db.total_length()), (0, 0), "{stem}");
        unsupported(&db.max_length().unwrap_err(), &want_db, stem);
        unsupported(&db.exact_totals().unwrap_err(), &want_db, stem);
    }
}

/// A string of an index file whose length has its bit 31 set (line RG item T8j): NCBI copies it
/// with the length cast to a signed 32-bit `int`, which is negative, so `std::string` throws
/// `std::length_error` before it reads a byte, and the volume set gives its own error for it
/// (NCBI BLAST+ 2.17.0 with a title of 2^31 bytes: `BLAST Database error: Error: Could not
/// construct all volumes.`, exit status 2, in the searches, blastdbcmd, blastdb_aliastool and
/// makeblastdb's `-input_type blastdb`; segmasker names seqdbvolset.cpp, line 83). Every reader of
/// LOSAT's gives NCBI's error, for every string of the header; a length of 2^31 - 1 is a read past
/// the page, refused by the readers that need the fields up to the total length (makeblastdb's
/// metadata and the open of the database) and not by the readers of the index file alone.
#[test]
fn an_index_string_of_2_31_bytes_or_more_is_ncbis_volume_error_for_every_reader() {
    use super::VOLUMES_NOT_CONSTRUCTED;
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        let bytes = std::fs::read(fixture_dir().join(format!("{stem}.{ext}"))).unwrap();
        let mut length_at = title_at;
        for _ in 0..strings {
            let len = u32::from_be_bytes(bytes[length_at..length_at + 4].try_into().unwrap());
            for value in [1 << 31, u32::MAX, (1 << 31) - 1] {
                let (dir, index) = index_with_u32(stem, ext, length_at, value);
                for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
                    if value == (1 << 31) - 1
                        && !matches!(reader, "read_mapped_header" | "database")
                    {
                        result.unwrap_or_else(|e| panic!("{stem} {length_at} {reader}: {e:?}"));
                        continue;
                    }
                    let error = result.expect_err(reader);
                    let case = format!("{stem} {length_at} {value} {reader}: {error:?}");
                    if value == (1 << 31) - 1 {
                        assert!(matches!(error, SeqDbError::Unsupported { .. }), "{case}");
                        continue;
                    }
                    assert!(
                        matches!(&error, SeqDbError::Format { message, .. }
                            if message == VOLUMES_NOT_CONSTRUCTED),
                        "{case}"
                    );
                    assert_eq!(
                        error.ncbi_message().as_deref(),
                        Some(VOLUMES_NOT_CONSTRUCTED.as_bytes()),
                        "{case}"
                    );
                    let site = error.throw_site().unwrap();
                    assert_eq!(
                        (site.file, site.line, site.function),
                        (
                            "src/objtools/blast/seqdb_reader/seqdbvolset.cpp",
                            83,
                            Some("BLASTDB::ncbi::CSeqDBVolSet::CSeqDBVolSet")
                        ),
                        "{case}"
                    );
                }
            }
            length_at += 4 + len as usize;
        }
    }
}

/// The offset of the count of sequences in the index file `bytes`, whose title's length is at
/// `title_at`: after the `strings` strings (the title, the LMDB file's name of version 5, the
/// date).
fn count_offset(bytes: &[u8], title_at: usize, strings: usize) -> usize {
    let mut at = title_at;
    for _ in 0..strings {
        at += 4 + u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    }
    at
}

/// An index file whose count of sequences is 2^31 or more (line RG item T8m): NCBI reads the
/// stored `Uint4` as an `int` (`GetNumOIDs`), which is negative, and computes the bytes of each
/// offset array in `Uint4` (4 bytes for 2^31, none for 2^32 - 1); the volume holds no OID and
/// every program completes with the negative count (NCBI BLAST+ 2.17.0: `blastdbcmd -info`
/// prints "-2,147,483,648 sequences" and "-1 sequences"). Every reader of LOSAT's opens the file
/// (readers as `index_readers` names them), the volume and the database hold no OID, and the
/// database's count is NCBI's. Both types (version 4).
#[test]
fn an_index_count_2_31_or_more_is_ncbis_negative_count_for_every_reader() {
    use super::volume::Volume;
    use super::XDbIdxRead;
    for (stem, seqtype, ext) in [
        ("prot_v4", SeqType::Protein, "pin"),
        ("nucl_v4", SeqType::Nucleotide, "nin"),
    ] {
        let bytes = std::fs::read(fixture_dir().join(format!("{stem}.{ext}"))).unwrap();
        let count_at = count_offset(&bytes, 8, 2);
        for (value, count) in [(1u32 << 31, i32::MIN), (u32::MAX, -1)] {
            let (dir, index) = index_with_u32(stem, ext, count_at, value);
            for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
                if let Err(error) = result {
                    panic!("{stem} {value} {reader}: {error:?}");
                }
            }
            for mode in [XDbIdxRead::Off, XDbIdxRead::On] {
                let volume = Volume::open_as(&dir.join(stem), seqtype, mode).unwrap();
                assert_eq!(
                    (volume.index().num_oids, volume.num_oids()),
                    (value, 0),
                    "{stem} {value} {mode:?}"
                );
            }
            let search = SearchPath::new(&dir, None, None);
            let db = SeqDb::open_in(stem.as_bytes(), seqtype, &search).unwrap();
            assert_eq!(
                (db.num_oids(), db.ncbi_num_seqs()),
                (0, count),
                "{stem} {value}"
            );
        }
    }
}

/// The volumes of `prot_mv` (6) and their counts of sequences.
const MV_COUNTS: [u32; 6] = [3, 1, 1, 1, 3, 1];

/// A count of 2^31 or more in one volume of `prot_mv` beside volumes that hold sequences (line
/// RG items T8m and T8m-MIX): NCBI gives each volume the OIDs `[start, start + count)` of its
/// `int` count, `start` the sum of the counts before it, and iterates `0..` the sum of every
/// count (NCBI BLAST+ 2.17.0, `T/t8m/mix/report.md`). 2^31 (`int` -2^31) leaves no OID
/// wherever the volume is; 2^32 - 1 (-1) first starts the next volume at OID -1, so that its
/// first sequence has none and OID `o` is the sequence of plain OID `o + 4`; last, it ends
/// the volume before it one sequence short. LOSAT opens each database as NCBI's OIDs, and reads
/// each OID's sequence where NCBI does.
#[test]
fn an_index_count_2_31_or_more_beside_volumes_with_sequences_is_ncbis_oids() {
    let plain = SeqDb::open_in(
        b"prot_mv",
        SeqType::Protein,
        &SearchPath::new(&fixture_dir(), None, None),
    )
    .unwrap();
    let place = |db: &SeqDb, oid: u32| {
        let at = db.locate_oid(oid).unwrap();
        (at.volume, at.vol_oid)
    };
    let total: u32 = MV_COUNTS.iter().sum();
    // (volume, stored count, NCBI's sum of the counts, OID 0's plain OID, number of OIDs)
    for (volume, value, sum, shift, oids) in [
        (0, 1u32 << 31, i32::MIN + 7, 0, 0),
        (2, 1 << 31, i32::MIN + 9, 0, 0),
        (5, 1 << 31, i32::MIN + 9, 0, 0),
        (0, u32::MAX, 6, 4, 6),
        (5, u32::MAX, 8, 0, 8),
    ] {
        let case = format!("{volume} {value}");
        let ext = format!("0{volume}.pin");
        let bytes = std::fs::read(fixture_dir().join(format!("prot_mv.{ext}"))).unwrap();
        let count_at = count_offset(&bytes, 8, 2);
        let (dir, _) = index_with_u32("prot_mv", &ext, count_at, value);
        let db = SeqDb::open_in(
            b"prot_mv",
            SeqType::Protein,
            &SearchPath::new(&dir, None, None),
        )
        .unwrap();
        assert_eq!(
            (db.num_oids(), db.ncbi_num_oids(), db.ncbi_num_seqs()),
            (oids, sum, sum),
            "{case}"
        );
        assert!(oids + shift <= total, "{case}");
        for oid in 0..oids {
            assert_eq!(place(&db, oid), place(&plain, oid + shift), "{case} {oid}");
            assert_eq!(
                db.read_sequence(oid).unwrap().protein(0).to_vec(),
                plain
                    .read_sequence(oid + shift)
                    .unwrap()
                    .protein(0)
                    .to_vec(),
                "{case} {oid}"
            );
        }
        // Past `oids`, `locate_oid` follows NCBI's `CSeqDBVolSet::FindVol`: an earlier volume's
        // `[OIDStart, OIDEnd)` still covers its un-clamped OIDs (such as OID 8 in volume 4 when
        // volume 5 has count -1), while OIDs past every volume's range fail with `OID not found`.
        assert!(db.locate_oid(total).is_err(), "{case}");
        if volume == 5 && value == u32::MAX {
            assert_eq!(place(&db, 8), (4, 2), "{case} FindVol(8)");
            assert!(db.locate_oid(9).is_err(), "{case} past vol 4");
        } else if volume == 0 {
            assert!(db.locate_oid(oids).is_err(), "{case}");
        }
        // Every record of the volumes, by its volume and local OID as an id lookup's version
        // check reads it (`super::VolumeRecord`): the OID that names it, where one does, is the
        // OID found at its place; no OID names the others (Q-T8mx-UNHELD).
        let mut named = 0;
        for (volume, &count) in MV_COUNTS.iter().enumerate() {
            for vol_oid in 0..count {
                let record = super::VolumeRecord {
                    volume: u32::try_from(volume).unwrap(),
                    vol_oid,
                };
                let name = db.record_name(record);
                match db.record_oid(record) {
                    Some(oid) => {
                        assert_eq!(place(&db, oid), (volume, vol_oid), "{case}");
                        assert_eq!(name, format!("database sequence {oid}"), "{case}");
                        named += 1;
                    }
                    None => assert_eq!(
                        name,
                        format!(
                            "the sequence of local OID {vol_oid} in volume {} of the database \
                             (no OID names it)",
                            volume + 1
                        ),
                        "{case}"
                    ),
                }
            }
        }
        assert_eq!(named, oids, "{case}");
        // The searches' blocks (`next_block`, `x_next_blocks`) read the OIDs `0..oids` once,
        // each block cut at the end of its volume's OIDs (-1 last: the volume before it holds
        // one sequence more than its OIDs).
        for max_bytes in [0, u64::MAX] {
            let mut blocks = Vec::new();
            let mut next = 0;
            while let Some(range) = db.next_block(next, max_bytes) {
                blocks.push(range);
                next = range.end_ordinal();
            }
            assert_eq!(next, oids, "{case} {max_bytes}");
            assert_eq!(
                db.x_next_blocks(0, max_bytes, usize::MAX),
                blocks,
                "{case} {max_bytes}"
            );
            for range in blocks {
                let block = db.read_block(range).unwrap();
                for (i, oid) in (range.first_ordinal..range.end_ordinal()).enumerate() {
                    assert_eq!(
                        block.protein(i).to_vec(),
                        plain
                            .read_sequence(oid + shift)
                            .unwrap()
                            .protein(0)
                            .to_vec(),
                        "{case} {max_bytes} {oid}"
                    );
                }
            }
        }
    }
}

/// The volume `stem` (`HEADER_FIXTURES`) opened from the fixtures with its arrays held and read
/// from the file, and its count of sequences as built.
fn built_volumes(stem: &str, seqtype: SeqType) -> ([super::volume::Volume; 2], u32) {
    use super::volume::Volume;
    use super::XDbIdxRead;
    let base = fixture_dir().join(stem);
    let held = Volume::open_as(&base, seqtype, XDbIdxRead::Off).unwrap();
    let read = Volume::open_as(&base, seqtype, XDbIdxRead::On).unwrap();
    let count = held.num_oids();
    ([held, read], count)
}

/// An index file whose count of sequences is 2^30 more than the volume holds (line RG item T8j,
/// review finding 1): NCBI computes the bytes of each offset array as `4 * (count + 1)` in
/// `Uint4` (`seqdbfile.cpp:207`), which wraps to the bytes of the built arrays, so its arrays
/// start where the built ones do (NCBI BLAST+ 2.17.0 with 2 sequences and a count of 2^30 + 2:
/// `blastdbcmd -info` prints "1,073,741,826 sequences" and `-entry` each sequence as from the
/// built volume, 3 runs each; `tests/index_count_2p31.rs`). Every reader of LOSAT's opens the
/// file (`index_readers`), the header, sequence and ambiguity ranges of the built OIDs are the
/// built volume's, alike with the arrays held and read, and the database reads each built
/// sequence and its titles as the built one does, with the stored count.
#[test]
fn an_index_count_2_30_above_the_built_one_reads_the_built_arrays() {
    use super::volume::Volume;
    use super::XDbIdxRead;
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        let bytes = std::fs::read(fixture_dir().join(format!("{stem}.{ext}"))).unwrap();
        let count_at = count_offset(&bytes, title_at, strings);
        let (wants, built) = built_volumes(stem, seqtype);
        let count = built + (1 << 30);
        let (dir, index) = index_with_u32(stem, ext, count_at, count);
        for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
            assert!(result.is_ok(), "{stem} {reader}: {result:?}");
        }
        for (mode, want) in [XDbIdxRead::Off, XDbIdxRead::On].into_iter().zip(&wants) {
            let volume = Volume::open_as(&dir.join(stem), seqtype, mode).unwrap();
            assert_eq!(volume.num_oids(), count, "{stem} {mode:?}");
            let (got, want) = (volume.index(), want.index());
            for oid in 0..built {
                let case = format!("{stem} {mode:?} {oid}");
                assert_eq!(
                    got.header_range(oid).unwrap(),
                    want.header_range(oid).unwrap(),
                    "{case}"
                );
                assert_eq!(
                    got.sequence_range(oid).unwrap(),
                    want.sequence_range(oid).unwrap(),
                    "{case}"
                );
                assert_eq!(
                    got.ambiguity_range(oid).unwrap(),
                    want.ambiguity_range(oid).unwrap(),
                    "{case}"
                );
            }
        }
        let db = SeqDb::open_in(stem.as_bytes(), seqtype, &SearchPath::new(&dir, None, None));
        let db = db.unwrap();
        let fixtures = SearchPath::new(&fixture_dir(), None, None);
        let intact = SeqDb::open_in(stem.as_bytes(), seqtype, &fixtures).unwrap();
        assert_eq!(
            (db.num_oids(), db.printed_num_seqs()),
            (count, count as i32),
            "{stem}"
        );
        for oid in 0..built {
            let case = format!("{stem} {oid}");
            assert_eq!(
                db.deflines(oid).unwrap(),
                intact.deflines(oid).unwrap(),
                "{case}"
            );
            let (got, want) = (
                db.read_sequence(oid).unwrap(),
                intact.read_sequence(oid).unwrap(),
            );
            match seqtype {
                SeqType::Protein => assert_eq!(got.protein(0), want.protein(0), "{case}"),
                SeqType::Nucleotide => assert_eq!(
                    got.nucleotide_iupac(0).unwrap(),
                    want.nucleotide_iupac(0).unwrap(),
                    "{case}"
                ),
            }
        }
    }
}

/// An index file whose count of sequences is 2^30 - 1 (line RG item T8j, review finding 1):
/// NCBI's `Uint4` bytes of each offset array, `4 * (count + 1)`, are 0, so the three arrays start
/// at the header array (`seqdbfile.cpp:207-235`: `off1 == off2 == off3`). NCBI reads the header
/// entries of an OID as its sequence entries and as its ambiguity entries (`seqdbfile.hpp:
/// 651-681`): a protein's sequence over its header's range; a nucleotide's sequence as the empty
/// range at its header's start and its ambiguity data over its header's range (NCBI BLAST+ 2.17.0
/// with 2 sequences: `blastdbcmd -info` prints "1,073,741,823 sequences" and `-entry` of the second
/// protein the sequence file's bytes over its header's range, 3 runs each;
/// `tests/index_count_2p31.rs`). Every reader of LOSAT's opens the file (`index_readers`) and
/// reads those ranges, alike with the arrays held and read.
#[test]
fn an_index_count_2_30_minus_1_reads_every_array_at_the_header_array() {
    use super::volume::Volume;
    use super::XDbIdxRead;
    let count = (1u32 << 30) - 1;
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        let bytes = std::fs::read(fixture_dir().join(format!("{stem}.{ext}"))).unwrap();
        let count_at = count_offset(&bytes, title_at, strings);
        let (wants, built) = built_volumes(stem, seqtype);
        let (dir, index) = index_with_u32(stem, ext, count_at, count);
        for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
            assert!(result.is_ok(), "{stem} {reader}: {result:?}");
        }
        for (mode, want) in [XDbIdxRead::Off, XDbIdxRead::On].into_iter().zip(&wants) {
            let volume = Volume::open_as(&dir.join(stem), seqtype, mode).unwrap();
            assert_eq!(volume.num_oids(), count, "{stem} {mode:?}");
            let (got, want) = (volume.index(), want.index());
            for oid in 0..built {
                let case = format!("{stem} {mode:?} {oid}");
                let header = want.header_range(oid).unwrap();
                assert_eq!(got.header_range(oid).unwrap(), header, "{case}");
                let (sequence, ambiguity) = match seqtype {
                    SeqType::Protein => (header, None),
                    SeqType::Nucleotide => ((header.0, header.0), Some(header)),
                };
                assert_eq!(got.sequence_range(oid).unwrap(), sequence, "{case}");
                assert_eq!(got.ambiguity_range(oid).unwrap(), ambiguity, "{case}");
            }
        }
        let db = SeqDb::open_in(stem.as_bytes(), seqtype, &SearchPath::new(&dir, None, None));
        let db = db.unwrap();
        assert_eq!(
            (db.num_oids(), db.printed_num_seqs()),
            (count, count as i32),
            "{stem}"
        );
    }
}

/// A count of 2^32 - 1 (`int` -1) in a middle volume of `prot_mv` (line RG item T8m-MIX): the
/// volume after it starts at the last OID of the volume before it, so that NCBI reads that OID
/// from either volume (`FindVol`'s cache of the last volume used, which its threads share): its
/// searches vary from run to run. LOSAT refuses the database, naming the later volume, as the
/// Owner decided (question Q-T8m-MIX, option A, 2026-12-01; PD-LOSAT-NCBI-DEFECTS 1.149).
#[test]
fn an_index_count_2_32_minus_1_that_makes_two_volumes_overlap_is_refused() {
    let bytes = std::fs::read(fixture_dir().join("prot_mv.02.pin")).unwrap();
    let count_at = count_offset(&bytes, 8, 2);
    let (dir, _) = index_with_u32("prot_mv", "02.pin", count_at, u32::MAX);
    let search = SearchPath::new(&dir, None, None);
    let error = SeqDb::open_in(b"prot_mv", SeqType::Protein, &search)
        .map(|_| ())
        .expect_err("overlap");
    assert!(
        matches!(&error, SeqDbError::Unsupported { path, message }
            if path == &ncbi_path(&dir.join("prot_mv.03"))
                && message == "a volume of 2^31 sequences or more before it makes its OIDs \
                               overlap those of an earlier volume"),
        "{error:?}"
    );
}

/// A copy of the volume `stem` (`HEADER_FIXTURES`) in a new directory whose index file has its
/// title padded with NULs so that `inside` bytes of its offset arrays lie inside its first 4 KiB
/// page, cut at 4096 (the other entries past the page), and its count of sequences set to
/// `count` (`None`: as built); the directory, the index file and its count of sequences.
fn index_with_arrays_at_the_page_end(
    stem: &str,
    ext: &str,
    title_at: usize,
    strings: usize,
    inside: usize,
    count: Option<u32>,
) -> (TempDir, PathBuf, u32) {
    let dir = TempDir::unique("damaged-indexarrays");
    copy_fixtures(&dir, &fixture_dir(), &[stem]);
    let index = dir.join(format!("{stem}.{ext}"));
    let bytes = std::fs::read(&index).unwrap();
    let word = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap());
    let title_end = title_at + 4 + word(title_at) as usize;
    let mut count_at = title_at;
    for _ in 0..strings {
        count_at += 4 + word(count_at) as usize;
    }
    // After the count: the total length (8 bytes) and the longest length.
    let pad = 4096 - inside - (count_at + 16);
    let mut padded = bytes[..title_at].to_vec();
    padded.extend((word(title_at) + pad as u32).to_be_bytes());
    padded.extend(&bytes[title_at + 4..title_end]);
    padded.extend(vec![0u8; pad]);
    padded.extend(&bytes[title_end..]);
    padded.truncate(4096);
    let count_at = count_at + pad;
    if let Some(count) = count {
        padded[count_at..count_at + 4].copy_from_slice(&count.to_be_bytes());
    }
    let count = u32::from_be_bytes(padded[count_at..count_at + 4].try_into().unwrap());
    std::fs::write(&index, padded).unwrap();
    (dir, index, count)
}

/// The refusal of `entries` offsets read at `at` of the index file `index` of one page whose
/// arrays pass it (`IndexFile::entries_at`).
fn arrays_past_the_page(index: &Path, entries: u64, at: u64) -> String {
    format!(
        "{}: unsupported database: the index file ends inside its offset arrays ({} bytes \
         wanted at offset {at}, the file has 4096 bytes) and NCBI BLAST+'s mapping of it ends at \
         4096: NCBI reads memory past its mapping there, whose bytes, or whether NCBI faults, \
         depend on its memory map",
        index.display(),
        4 * entries
    )
}

/// An index file whose header ends at the end of its one page and whose offset arrays lie past
/// it (line RG item T8k): NCBI's constructor computes where the arrays start and reads none of
/// them (NCBI BLAST+ 2.17.0: with 0 sequences every program completes, `blastdbcmd -info` with
/// "0 sequences; 0 total residues"; with 2, `blastdbcmd -info` and `-list` and
/// `blastdb_aliastool` complete and the readers of a sequence fault or not from run to run).
/// Every reader of LOSAT's opens the volume with the count of its header, and an entry of the
/// arrays is refused where it is read, alike with the arrays held and read from the file.
#[test]
fn an_index_whose_arrays_lie_past_its_page_opens_and_refuses_them_where_read() {
    use super::volume::Volume;
    use super::XDbIdxRead;
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        for count in [Some(0), None] {
            let (dir, index, count) =
                index_with_arrays_at_the_page_end(stem, ext, title_at, strings, 0, count);
            for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
                assert!(result.is_ok(), "{stem} {count} {reader}: {result:?}");
            }
            let search = SearchPath::new(&dir, None, None);
            let db = SeqDb::open_in(stem.as_bytes(), seqtype, &search).unwrap();
            assert_eq!(db.num_seqs(), count, "{stem}");
            if count == 0 {
                // The header's total length stays as built (NCBI's `blastdbcmd -info` prints it).
                let built = SearchPath::new(&fixture_dir(), None, None);
                let built = SeqDb::open_in(stem.as_bytes(), seqtype, &built).unwrap();
                assert_eq!(db.total_length(), built.total_length(), "{stem}");
                continue;
            }
            let base = dir.join(stem);
            let arrays = |at: u64| arrays_past_the_page(&index, 2, at);
            let seq_at = 4096 + 4 * (u64::from(count) + 1);
            for mode in [XDbIdxRead::Off, XDbIdxRead::On] {
                let volume = Volume::open_as(&base, seqtype, mode).unwrap();
                let file = volume.index();
                let case = format!("{stem} {count} {mode:?}");
                assert_eq!(
                    file.header_range(0).unwrap_err().to_string(),
                    arrays(4096),
                    "{case}"
                );
                let sequence = match seqtype {
                    SeqType::Protein => arrays(seq_at),
                    SeqType::Nucleotide => arrays_past_the_page(&index, 1, seq_at),
                };
                assert_eq!(
                    file.sequence_range(0).unwrap_err().to_string(),
                    sequence,
                    "{case}"
                );
                assert_eq!(
                    volume.read_block(0, count, 0, 0).unwrap_err().to_string(),
                    arrays_past_the_page(&index, u64::from(count) + 1, seq_at),
                    "{case}"
                );
            }
            assert_eq!(
                db.deflines(0).unwrap_err().to_string(),
                arrays_past_the_page(&ncbi_path(&index), 2, 4096),
                "{stem}"
            );
            let error = db.read_sequence(0).unwrap_err();
            assert!(
                matches!(error, SeqDbError::Unsupported { .. }),
                "{stem}: {error:?}"
            );
        }
    }
}

/// The index file `index` of the volume `HEADER_FIXTURES` gives the title of at `title_at`,
/// with `strings` strings before its count, with the header's total length (the 8 bytes after
/// the count) written as 0.
fn with_total_length_0(index: &Path, title_at: usize, strings: usize) {
    let mut bytes = std::fs::read(index).unwrap();
    let mut count_at = title_at;
    for _ in 0..strings {
        count_at +=
            4 + u32::from_be_bytes(bytes[count_at..count_at + 4].try_into().unwrap()) as usize;
    }
    assert_ne!(bytes[count_at + 4..count_at + 12], [0; 8]);
    bytes[count_at + 4..count_at + 12].fill(0);
    std::fs::write(index, bytes).unwrap();
}

/// An index file whose header gives 2 or more sequences and a total length of 0 and whose offset
/// arrays lie past its one page (line RG item T8n): NCBI reads the length of OID 0 only in the
/// setup of a search (`BLAST_GapAlignSetUp`), so its open, `blastdbcmd -info` ("2 sequences; 0
/// total residues"), `-list` and `blastdb_aliastool` complete (NCBI BLAST+ 2.17.0), and its
/// searches read that length past the page (SIGSEGV, or bytes of other memory). LOSAT opens the
/// volume without the read and its statistics refuse it where they read it
/// (`SeqDb::statistics`, which the searches take where they open their database): every array
/// past the page, or the header array inside it; with only the last offset past the page, the
/// statistics read OID 0's length as NCBI's setup does.
#[test]
fn an_index_with_a_total_length_of_0_reads_oid_0_only_in_the_statistics() {
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        let built = SearchPath::new(&fixture_dir(), None, None);
        let built = SeqDb::open_in(stem.as_bytes(), seqtype, &built).unwrap();
        let count = u64::from(built.num_seqs());
        assert!(count >= 2, "{stem}");
        let (per_oid, first, oid_entries) = match seqtype {
            SeqType::Protein => (2, i64::from(built.protein_length(0).unwrap()), 2),
            SeqType::Nucleotide => (3, built.nucleotide_length(0).unwrap() as i64, 1),
        };
        let arrays = 4 * per_oid * (count + 1);
        let header_array = 4 * (count + 1);
        for (inside, oid_at) in [
            (0, Some(4096 + header_array)),
            (header_array, Some(4096)),
            (arrays - 4, None),
        ] {
            let (dir, index, _) = index_with_arrays_at_the_page_end(
                stem,
                ext,
                title_at,
                strings,
                inside as usize,
                None,
            );
            with_total_length_0(&index, title_at, strings);
            let case = format!("{stem} {inside}");
            for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
                assert!(result.is_ok(), "{case} {reader}: {result:?}");
            }
            let search = SearchPath::new(&dir, None, None);
            let db = SeqDb::open_in(stem.as_bytes(), seqtype, &search)
                .unwrap_or_else(|error| panic!("{case}: {error}"));
            assert_eq!(
                (u64::from(db.num_seqs()), db.total_length()),
                (count, 0),
                "{case}"
            );
            assert!(db.statistics_length_is_empty(), "{case}");
            assert!(!db.first_oid_read_fails() && !db.filtered_empty(), "{case}");
            match oid_at {
                Some(at) => assert_eq!(
                    db.statistics().unwrap_err().to_string(),
                    arrays_past_the_page(&ncbi_path(&index), oid_entries, at),
                    "{case}"
                ),
                None => assert_eq!(db.statistics_numbers().unwrap(), (first, 1), "{case}"),
            }
        }
    }
}

/// An index file of one page whose last offset alone lies past it (line RG item T8k): for a
/// nucleotide the ambiguity start after the last sequence, which NCBI never reads (NCBI BLAST+
/// 2.17.0 completes every program on such a database as on the intact one), for a protein the end
/// of the last sequence, which every reader of the sequence reads (SIGSEGV in every run). LOSAT
/// reads every sequence and header of the nucleotide as from the intact volume, and of the
/// protein all but the last sequence, which is refused; alike with the arrays held and read.
#[test]
fn an_index_whose_last_offset_alone_lies_past_its_page_reads_what_ncbi_reads() {
    use super::volume::Volume;
    use super::XDbIdxRead;
    for (stem, seqtype, ext, title_at, strings) in HEADER_FIXTURES {
        let intact = TempDir::unique("damaged-indexintact");
        copy_fixtures(&intact, &fixture_dir(), &[stem]);
        let len = std::fs::metadata(intact.join(format!("{stem}.{ext}")))
            .unwrap()
            .len();
        let arrays_len = {
            let probe = Volume::open_as(&intact.join(stem), seqtype, XDbIdxRead::On).unwrap();
            let entries = u64::from(probe.num_oids()) + 1;
            entries * 4 * if seqtype == SeqType::Protein { 2 } else { 3 }
        };
        assert!(arrays_len < len);
        let (dir, index, count) = index_with_arrays_at_the_page_end(
            stem,
            ext,
            title_at,
            strings,
            arrays_len as usize - 4,
            None,
        );
        for (reader, result) in index_readers(&dir, stem, seqtype, &index) {
            assert!(result.is_ok(), "{stem} {reader}: {result:?}");
        }
        for mode in [XDbIdxRead::Off, XDbIdxRead::On] {
            let want = Volume::open_as(&intact.join(stem), seqtype, mode).unwrap();
            let got = Volume::open_as(&dir.join(stem), seqtype, mode).unwrap();
            let case = format!("{stem} {mode:?}");
            for oid in 0..count {
                assert_eq!(
                    got.index().header_range(oid).unwrap(),
                    want.index().header_range(oid).unwrap(),
                    "{case} {oid}"
                );
                let last = oid + 1 == count;
                match seqtype {
                    SeqType::Nucleotide => assert_eq!(
                        got.nucleotide_iupac(oid, oid, RebuildDna::Na4).unwrap(),
                        want.nucleotide_iupac(oid, oid, RebuildDna::Na4).unwrap(),
                        "{case} {oid}"
                    ),
                    SeqType::Protein if last => assert_eq!(
                        got.index().sequence_range(oid).unwrap_err().to_string(),
                        arrays_past_the_page(&index, 2, 4092),
                        "{case}"
                    ),
                    SeqType::Protein => {
                        let block = got.read_block(oid, oid + 1, oid, oid).unwrap();
                        let intact_block = want.read_block(oid, oid + 1, oid, oid).unwrap();
                        assert_eq!(block.protein(0), intact_block.protein(0), "{case} {oid}");
                    }
                }
            }
            if seqtype == SeqType::Nucleotide {
                let block = got.read_block(0, count, 0, 0).unwrap();
                let intact_block = want.read_block(0, count, 0, 0).unwrap();
                for i in 0..count as usize {
                    assert_eq!(
                        block.nucleotide_iupac(i).unwrap(),
                        intact_block.nucleotide_iupac(i).unwrap(),
                        "{case} block {i}"
                    );
                }
            }
        }
    }
}

/// A copy of the volume `stem` of `seqtype` in a new directory whose index file has the first
/// entry of each of the offset arrays `zeroed` (1: the sequence offsets, 2: the ambiguity
/// offsets) set to 0; the directory and the volume's count of sequences. As built, the first
/// sequence starts at 1 (after the sentinel byte that starts the sequence file) and its
/// ambiguity data after its bases. The offset arrays (the header offsets first) end the index
/// file.
fn index_with_first_offsets_0(stem: &str, seqtype: SeqType, zeroed: &[usize]) -> (TempDir, u32) {
    use super::volume::Volume;
    use super::XDbIdxRead;
    let (ext, arrays) = match seqtype {
        SeqType::Protein => ("pin", 2),
        SeqType::Nucleotide => ("nin", 3),
    };
    let count = Volume::open_as(&fixture_dir().join(stem), seqtype, XDbIdxRead::Off)
        .unwrap()
        .num_oids();
    let dir = TempDir::unique("damaged-start0");
    copy_fixtures(&dir, &fixture_dir(), &[stem]);
    let index = dir.join(format!("{stem}.{ext}"));
    let mut bytes = std::fs::read(&index).unwrap();
    let entries = 4 * (count as usize + 1);
    let arrays_at = bytes.len() - arrays * entries;
    assert_eq!(bytes[arrays_at..arrays_at + 4], [0; 4], "{stem}");
    let first_sequence = arrays_at + entries;
    assert_eq!(
        bytes[first_sequence..first_sequence + 4],
        1u32.to_be_bytes(),
        "{stem}"
    );
    for &array in zeroed {
        let at = arrays_at + array * entries;
        bytes[at..at + 4].copy_from_slice(&[0; 4]);
    }
    std::fs::write(&index, bytes).unwrap();
    (dir, count)
}

fn open_in_dir(dir: &Path, stem: &str, seqtype: SeqType) -> SeqDb {
    let path = SearchPath::new(dir, None, None);
    SeqDb::open_in(stem.as_bytes(), seqtype, &path).unwrap()
}

/// A protein whose sequence starts at offset 0 of the sequence file (line RG item T8p): NCBI's
/// `x_GetSequence` points at the file's first byte, so a reader that copies the residues
/// (`GetBioseq`, `GetSequenceAsString`, blastdbcheck, makeblastdb's `-input_type blastdb`,
/// segmasker) reads that byte, the sentinel NUL, as a first residue (NCBIstdaa 0, a gap) and the
/// residues as built after it (NCBI BLAST+ 2.17.0: `blastdbcmd -entry` prints `-MKTAY...`,
/// blastdbcheck passes, 3 runs each). Its blastp, blastx and psiblast read the byte before it,
/// outside the mapping, where the left extension reaches the first residue (`SIGSEGV`); LOSAT's
/// searches refuse the protein, which leaves no byte for the leading sentinel of their block, in
/// LOSAT's words alone. Versions 4 and 5, with the arrays held and read.
#[test]
fn a_protein_at_offset_0_reads_from_the_first_byte_and_the_searches_refuse_it() {
    use super::volume::Volume;
    use super::XDbIdxRead;
    for stem in ["prot_v4", "prot_v5"] {
        let (dir, count) = index_with_first_offsets_0(stem, SeqType::Protein, &[1]);
        let intact = open_in_dir(&fixture_dir(), stem, SeqType::Protein);
        let db = open_in_dir(&dir, stem, SeqType::Protein);
        let mut first = vec![0u8];
        first.extend(intact.read_sequence(0).unwrap().protein(0));
        let built = |oid: u32| intact.read_sequence(oid).unwrap().protein(0).to_vec();
        assert_eq!(db.read_sequence(0).unwrap().protein(0), first, "{stem}");
        for oid in 1..count {
            assert_eq!(
                db.read_sequence(oid).unwrap().protein(0),
                built(oid),
                "{stem} {oid}"
            );
        }
        let range = db.x_block_range(0, count).unwrap();
        let block = db.read_block(range).unwrap();
        assert_eq!(block.protein(0), first, "{stem}");
        for oid in 1..count {
            assert_eq!(block.protein(oid as usize), built(oid), "{stem} {oid}");
        }
        let at = db.locate_oid(0).unwrap();
        assert_eq!(
            db.protein_sequence_len_at(at).unwrap(),
            first.len() as i32,
            "{stem}"
        );
        assert_eq!(
            db.read_protein_slice_at(at, 0, 3).unwrap(),
            first[..3],
            "{stem}"
        );
        let refusal = format!(
            "{}: unsupported database: sequence 0: start offset 0 leaves no byte before the \
             sequence for the leading sentinel of LOSAT's search",
            crate::utils::test_dir::ncbi_platform_path(&format!("/{stem}.psq"))
        );
        for search in [
            db.read_protein_search_block(range),
            db.read_protein_search_sequence(0),
        ] {
            let error = search.unwrap_err();
            assert!(
                matches!(error, SeqDbError::Unsupported { .. })
                    && error.to_string().ends_with(&refusal),
                "{stem}: {error}"
            );
        }
        for mode in [XDbIdxRead::Off, XDbIdxRead::On] {
            let volume = Volume::open_as(&dir.join(stem), SeqType::Protein, mode).unwrap();
            let block = volume.read_block(0, count, 0, 0).unwrap();
            assert_eq!(block.protein(0), first, "{stem} {mode:?}");
            assert!(
                matches!(
                    volume.read_protein_search_block(0, count, 0, 0),
                    Err(SeqDbError::Unsupported { .. })
                ),
                "{stem} {mode:?}"
            );
        }
    }
}

/// A nucleotide whose sequence and ambiguity data both start at offset 0 of the sequence file
/// (line RG item T8p): NCBI reads the byte before the ambiguity data, which lies before the
/// mapping (NCBI BLAST+ 2.17.0: `SIGSEGV` in the searches and blastdbcheck, an empty entry in
/// `blastdbcmd -entry`, from the memory there), and every reader of LOSAT's refuses it; the other
/// sequence reads as built. With the sequence offset alone at 0 (the ambiguity data where built),
/// the sequence takes in the file's first byte as NCBI's does. Versions 4 and 5.
#[test]
fn a_nucleotide_at_offset_0_with_its_ambiguity_data_there_is_refused() {
    for stem in ["nucl_v4", "nucl_v5"] {
        let intact = open_in_dir(&fixture_dir(), stem, SeqType::Nucleotide);
        let (dir, count) = index_with_first_offsets_0(stem, SeqType::Nucleotide, &[1, 2]);
        let db = open_in_dir(&dir, stem, SeqType::Nucleotide);
        let refusal = "sequence 0: ambiguity offset 0 causes NCBI to read before the start of \
                       the sequence file mapping";
        for (reader, result) in [
            ("search", db.read_nucleotide_search_sequence(0).map(drop)),
            ("length", db.nucleotide_length_i64(0).map(drop)),
        ] {
            let error = result.unwrap_err();
            assert!(
                matches!(error, SeqDbError::NcbiCrashes { .. })
                    && error.to_string().contains(refusal),
                "{stem} {reader}: {error}"
            );
        }
        assert!(db.read_sequence(0).is_err(), "{stem}");
        for oid in 1..count {
            assert_eq!(
                db.read_sequence(oid).unwrap().nucleotide_iupac(0).unwrap(),
                intact
                    .read_sequence(oid)
                    .unwrap()
                    .nucleotide_iupac(0)
                    .unwrap(),
                "{stem} {oid}"
            );
        }
        let (dir, _) = index_with_first_offsets_0(stem, SeqType::Nucleotide, &[1]);
        let seq_only = open_in_dir(&dir, stem, SeqType::Nucleotide);
        let (got, want) = (
            seq_only.read_nucleotide_search_sequence(0).unwrap(),
            intact.read_nucleotide_search_sequence(0).unwrap(),
        );
        assert_eq!(
            got.nucleotide_packed(0)[1..],
            *want.nucleotide_packed(0),
            "{stem}"
        );
    }
}
