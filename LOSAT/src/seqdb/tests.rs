//! Tests of the database reader.
//!
//! The fixtures under `LOSAT/tests/seqdb` were written by NCBI BLAST+ 2.17.0
//! (`make_fixtures.py`): the databases by makeblastdb, `expected/*.tsv` by
//! blastdbcmd. The tests compare what LOSAT reads with the FASTA files the
//! databases were built from and with what NCBI reads back.

use std::collections::HashMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};

use super::alias::{split_quoted, test_read_value, test_read_values};
use super::header::{decode_defline_set, decode_defline_taxids, holds_a_seqid};
use super::index::IndexFile;
use super::*;
use crate::core::blast_encoding::{encode_iupac_to_blastna, iupacna_to_ncbi4na};
use crate::utils::random_tests::Random;
use crate::utils::test_dir::ncbi_dir;

/// NCBIstdaa: the residue at position `i` has the code `i`
/// (c++/src/algo/blast/core/blast_encoding.c:115-118, `NCBISTDAA_TO_AMINOACID`).
const NCBISTDAA: &[u8; 28] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

fn fixture_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb")
}

fn db_name(name: &str) -> String {
    fixture_dir()
        .join("db")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

struct Record {
    title: Vec<u8>,
    seq: Vec<u8>,
}

fn read_fasta(path: &Path) -> Vec<Record> {
    let mut records: Vec<Record> = Vec::new();
    let file = std::io::BufReader::new(std::fs::File::open(path).expect("open FASTA"));
    for line in file.split(b'\n') {
        let mut line = line.expect("read FASTA");
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        if let Some(title) = line.strip_prefix(b">") {
            records.push(Record {
                title: title.to_vec(),
                seq: Vec::new(),
            });
        } else if let Some(record) = records.last_mut() {
            record
                .seq
                .extend(line.iter().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    records
}

/// One line of `expected/NAME.entries.tsv`: blastdbcmd `%o %l %i %s %t`.
struct Entry {
    ordinal: u32,
    length: usize,
    id: Vec<u8>,
    seq: Vec<u8>,
    title: Vec<u8>,
}

fn expected_entries(name: &str) -> Vec<Entry> {
    let path = fixture_dir()
        .join("expected")
        .join(format!("{name}.entries.tsv"));
    let bytes = std::fs::read(&path).expect("read expected entries");
    bytes
        .split(|&b| b == b'\n')
        .filter(|line| !line.is_empty())
        .map(|line| {
            let cols: Vec<&[u8]> = line.splitn(5, |&b| b == b'\t').collect();
            assert_eq!(cols.len(), 5, "{name}: five columns");
            let number = |col: &[u8]| std::str::from_utf8(col).unwrap().parse::<u64>().unwrap();
            Entry {
                ordinal: number(cols[0]) as u32,
                length: number(cols[1]) as usize,
                id: cols[2].to_vec(),
                seq: cols[3].to_vec(),
                title: cols[4].to_vec(),
            }
        })
        .collect()
}

fn expected_info(name: &str) -> HashMap<String, String> {
    let path = fixture_dir()
        .join("expected")
        .join(format!("{name}.info.tsv"));
    std::fs::read_to_string(&path)
        .expect("read expected info")
        .lines()
        .map(|line| {
            let (key, value) = line.split_once('\t').expect("key and value");
            (key.to_string(), value.to_string())
        })
        .collect()
}

fn protein_codes(letters: &[u8]) -> Vec<u8> {
    letters
        .iter()
        .map(|letter| {
            let upper = letter.to_ascii_uppercase();
            NCBISTDAA
                .iter()
                .position(|&aa| aa == upper)
                .unwrap_or_else(|| panic!("letter {:?} is not in NCBIstdaa", upper as char))
                as u8
        })
        .collect()
}

/// Checks sequence `i` of `block` against the letters of the source.
fn check_sequence(block: &SequenceBlock, i: usize, letters: &[u8], what: &str) {
    match block.seqtype() {
        SeqType::Protein => {
            let codes = protein_codes(letters);
            assert_eq!(block.protein(i), codes.as_slice(), "{what}: residues");
            let with_sentinels = block.protein_with_sentinels(i);
            assert_eq!(with_sentinels.len(), codes.len() + 2, "{what}: sentinels");
            assert_eq!(with_sentinels[0], 0, "{what}: sentinel before");
            assert_eq!(with_sentinels[codes.len() + 1], 0, "{what}: sentinel after");
            assert_eq!(&with_sentinels[1..=codes.len()], codes.as_slice());
        }
        SeqType::Nucleotide => {
            let upper = letters.to_ascii_uppercase();
            assert_eq!(
                block.nucleotide_len(i).unwrap(),
                upper.len(),
                "{what}: length"
            );
            // The sequence with its ambiguity codes, as the `-subject` path encodes it.
            let blastna = block.nucleotide_blastna(i).expect("BLASTNA");
            assert_eq!(blastna.len(), upper.len() + 2, "{what}: BLASTNA length");
            assert_eq!(blastna[0], BLASTNA_SENTINEL);
            assert_eq!(blastna[upper.len() + 1], BLASTNA_SENTINEL);
            assert_eq!(
                &blastna[1..=upper.len()],
                encode_iupac_to_blastna(&upper).as_slice(),
                "{what}: BLASTNA"
            );
            assert_eq!(
                block.nucleotide_iupac(i).expect("IUPAC"),
                upper,
                "{what}: IUPAC"
            );
            // The 2-bit data: the base itself, or for an ambiguity code one of
            // the bases it stands for (makeblastdb picks one at random).
            let packed = block.nucleotide_packed(i);
            assert_eq!(packed.len(), upper.len() / 4 + 1, "{what}: packed bytes");
            assert_eq!(usize::from(packed[packed.len() - 1] & 3), upper.len() % 4);
            let mut ambiguous = 0;
            for (position, &letter) in upper.iter().enumerate() {
                let code = (packed[position >> 2] >> (6 - 2 * (position & 3))) & 3;
                let allowed = iupacna_to_ncbi4na(letter).expect("IUPAC letter");
                assert!(
                    allowed & (1 << code) != 0,
                    "{what}: base {position} ({}) stored as {code}",
                    letter as char
                );
                if !matches!(letter, b'A' | b'C' | b'G' | b'T') {
                    ambiguous += 1;
                }
            }
            let covered: u32 = block
                .ambiguity_runs(i, RebuildDna::Na8, upper.len())
                .expect("ambiguity runs")
                .iter()
                .map(|run| run.length)
                .sum();
            assert_eq!(covered as usize, ambiguous, "{what}: ambiguous bases");
            // A sequence without ambiguous bases normally has no ambiguity
            // data; makeblastdb gives some of them a count of zero (see
            // `both_ambiguity_formats_are_read`).
            if ambiguous > 0 {
                assert!(
                    !block.ambiguity_bytes(i).is_empty(),
                    "{what}: ambiguity data"
                );
            }
        }
    }
}

/// Reads the whole database in blocks of at most `max_bytes` and checks every
/// sequence against `entries`. Each block is read a second time into `kept`, a worker's buffer
/// read again from one block to the next (`x_read_block_into`, LOSAT_X_BPDBKEEP and
/// LOSAT_X_BNMAPPED), whose sequences must be the same.
fn check_database(db: &SeqDb, entries: &[Entry], max_bytes: u64, name: &str, kept: &mut Vec<u8>) {
    assert_eq!(db.num_seqs() as usize, entries.len(), "{name}: sequences");
    let mut next = 0u32;
    let mut blocks = 0;
    let mut listed = Vec::new();
    while let Some(range) = db.next_block(next, max_bytes) {
        listed.push(range);
        assert_eq!(range.first_ordinal, next, "{name}: blocks are contiguous");
        assert!(!range.is_empty(), "{name}: a block holds a sequence");
        let volume = &db.volumes()[range.volume];
        assert!(
            range.end <= volume.num_oids(),
            "{name}: block inside its volume"
        );
        if range.len() > 1 {
            assert!(
                volume.block_bytes(range.first, range.end).unwrap() <= max_bytes,
                "{name}: block within the budget"
            );
        }
        let block = db.read_block(range).expect("read block");
        assert_eq!(block.len(), range.len() as usize);
        assert_eq!(block.first_ordinal(), next);
        let given = db
            .x_read_block_into(range, kept)
            .expect("read block into kept");
        assert_eq!(given.len(), block.len());
        for i in 0..block.len() {
            let entry = &entries[next as usize + i];
            let what = format!("{name} ordinal {}", entry.ordinal);
            assert_eq!(entry.ordinal as usize, next as usize + i);
            assert_eq!(entry.seq.len(), entry.length, "{what}: NCBI length");
            check_sequence(&block, i, &entry.seq, &what);
            check_sequence(&given, i, &entry.seq, &format!("{what}, kept buffer"));
        }
        given.x_into_kept(kept);
        next = range.end_ordinal();
        blocks += 1;
    }
    assert_eq!(next, db.num_seqs(), "{name}: every sequence read");
    assert!(db.next_block(next, max_bytes).is_none());
    if max_bytes == 0 {
        assert_eq!(blocks, entries.len(), "{name}: one sequence per block");
    }
    check_listed_blocks(db, &listed, max_bytes, name);
}

/// LOSAT_X_BNDBSMALL: `x_next_blocks` lists the blocks of `next_block` (`listed`), whole or
/// from any of them on, in runs of 1 offset to the whole volume.
fn check_listed_blocks(db: &SeqDb, listed: &[BlockRange], max_bytes: u64, name: &str) {
    assert_eq!(db.x_next_blocks(0, max_bytes, usize::MAX), listed, "{name}");
    for entries in [1, 2, 3, 5, 1 << 14] {
        let what = format!("{name} within {max_bytes}, runs of {entries}");
        assert_eq!(
            db.x_next_blocks_in(0, max_bytes, usize::MAX, entries),
            listed,
            "{what}"
        );
        for (k, range) in listed.iter().enumerate() {
            for max in [1, 2, usize::MAX] {
                let want = &listed[k..listed.len().min(k.saturating_add(max))];
                let got = db.x_next_blocks_in(range.first_ordinal, max_bytes, max, entries);
                assert_eq!(got, want, "{what} from {} max {max}", range.first_ordinal);
            }
        }
        assert!(db
            .x_next_blocks_in(db.num_seqs(), max_bytes, usize::MAX, entries)
            .is_empty());
    }
}

fn check_deflines_and_single_reads(db: &SeqDb, entries: &[Entry], name: &str) {
    for entry in entries {
        let what = format!("{name} ordinal {}", entry.ordinal);
        let deflines = db.deflines(entry.ordinal).expect("deflines");
        assert_eq!(deflines.len(), 1, "{what}: one definition line");
        assert_eq!(deflines[0].title, entry.title, "{what}: title");
        assert_eq!(deflines[0].bl_ord_id, entry.ordinal, "{what}: BL_ORD_ID");
        assert_eq!(
            entry.id,
            format!("gnl|BL_ORD_ID|{}", entry.ordinal).into_bytes(),
            "{what}: NCBI id"
        );
        // The full decoder reads the same definition line, with the BL_ORD_ID tag of the
        // database (the volume start added) and the taxid that `defline_taxids` reads.
        let set = db.defline_set(entry.ordinal).expect("defline set");
        let taxids = db.defline_taxids(entry.ordinal).expect("taxids");
        assert_eq!(set.deflines.len(), 1, "{what}: full decoder");
        let full = &set.deflines[0];
        assert_eq!(
            full.ids,
            [crate::seqid::ParsedSeqId::General(
                crate::seqid::model::Dbtag {
                    db: b"BL_ORD_ID".to_vec(),
                    tag: crate::seqid::model::ObjectId::Id(deflines[0].bl_ord_id as i32),
                }
            )],
            "{what}: full decoder id"
        );
        assert_eq!(
            full.title.as_deref(),
            Some(&deflines[0].title[..]),
            "{what}"
        );
        assert_eq!(
            full.replaced_title_bytes, deflines[0].replaced_title_bytes,
            "{what}"
        );
        assert_eq!(full.taxid.unwrap_or(0), taxids[0], "{what}: taxid");
        let block = db.read_sequence(entry.ordinal).expect("read sequence");
        assert_eq!(block.len(), 1);
        check_sequence(&block, 0, &entry.seq, &what);
        // PS8a-3c: pooled single-sequence reads match `read_sequence`.
        let pooled = db
            .x_read_sequence_pooled(entry.ordinal)
            .expect("read sequence into the pool");
        assert_eq!(pooled.len(), 1);
        check_sequence(&pooled, 0, &entry.seq, &format!("{what}, pooled read"));
    }
    assert!(matches!(
        db.deflines(db.num_seqs()),
        Err(SeqDbError::Range(_))
    ));
    assert!(matches!(
        db.defline_set(db.num_seqs()),
        Err(SeqDbError::Range(_))
    ));
    assert!(matches!(
        db.read_sequence(db.num_seqs()),
        Err(SeqDbError::Range(_))
    ));
    assert!(matches!(
        db.x_read_sequence_pooled(db.num_seqs()),
        Err(SeqDbError::Range(_))
    ));
}

/// The length and the letters of ranges of a nucleotide sequence, read without the rest of
/// the sequence, are those NCBI reads back (the whole sequence, ambiguity codes included).
fn check_nucleotide_ranges(db: &SeqDb, entries: &[Entry], name: &str) {
    for entry in entries {
        let what = format!("{name} ordinal {}", entry.ordinal);
        assert_eq!(
            db.nucleotide_length(entry.ordinal).unwrap(),
            entry.seq.len(),
            "{what}: length"
        );
        let n = entry.seq.len();
        let mut ranges = vec![(0, n), (0, 0), (n, n)];
        for (from, to) in [
            (0, 1),
            (1, 5),
            (3, 4),
            (2, 9),
            (n / 2, n),
            (n.saturating_sub(7), n),
        ] {
            if from <= to && to <= n {
                ranges.push((from, to));
            }
        }
        for step in [1usize, 3, 5, 61] {
            for from in (0..n).step_by(step.max(1)) {
                ranges.push((from, (from + step + 2).min(n)));
            }
        }
        let ambiguity = db
            .nucleotide_ambiguity(entry.ordinal, RebuildDna::Na8)
            .unwrap();
        assert_eq!(ambiguity.length(), n, "{what}: cached length");
        for (from, to) in ranges {
            for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
                assert_eq!(
                    db.nucleotide_iupac_range(entry.ordinal, from, to, rebuild)
                        .unwrap(),
                    entry.seq[from..to],
                    "{what}: letters {from}..{to} ({rebuild:?})"
                );
            }
            assert_eq!(
                db.nucleotide_iupac_range_with(entry.ordinal, from, to, &ambiguity)
                    .unwrap(),
                entry.seq[from..to],
                "{what}: cached letters {from}..{to}"
            );
        }
        assert!(db
            .nucleotide_iupac_range_with(entry.ordinal, 0, n + 1, &ambiguity)
            .is_err());
        for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
            assert!(db
                .nucleotide_iupac_range(entry.ordinal, 0, n + 1, rebuild)
                .is_err());
            assert!(db
                .nucleotide_iupac_range(entry.ordinal, 2, 1, rebuild)
                .is_err());
        }
    }
}

fn check_info(db: &SeqDb, name: &str) {
    let info = expected_info(name);
    assert_eq!(db.title(), info["title"].as_bytes(), "{name}: title");
    assert_eq!(
        db.num_seqs().to_string(),
        info["sequences"],
        "{name}: sequences"
    );
    assert_eq!(
        db.total_length().to_string(),
        info["letters"],
        "{name}: letters"
    );
    assert_eq!(
        db.max_length().unwrap().to_string(),
        info["longest"],
        "{name}: longest"
    );
    assert_eq!(db.date(), Ok(info["date"].as_bytes()), "{name}: date");
    for volume in db.volumes() {
        assert_eq!(volume.index().version.to_string(), info["version"]);
    }
}

fn check_against_ncbi(name: &str, seqtype: SeqType) -> (SeqDb, Vec<Entry>) {
    let db = SeqDb::open(&db_name(name), seqtype).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(db.seqtype(), seqtype);
    let entries = expected_entries(name);
    check_info(&db, name);
    // The kept buffer starts with three other bytes; it grows for the blocks that hold more than
    // any before them (one sequence, then the whole database) and keeps its length past the next
    // block after the whole database.
    let mut kept = vec![0xA5u8; 3];
    for max_bytes in [0, 64, 400, 1 << 20, 0] {
        check_database(&db, &entries, max_bytes, name, &mut kept);
    }
    check_deflines_and_single_reads(&db, &entries, name);
    if seqtype == SeqType::Nucleotide {
        check_nucleotide_ranges(&db, &entries, name);
    }
    (db, entries)
}

/// The sequences and titles NCBI reads back are those of the FASTA, in order.
fn check_entries_against_fasta(entries: &[Entry], fasta: &str, name: &str) {
    let records = read_fasta(&fixture_dir().join(fasta));
    assert_eq!(entries.len(), records.len(), "{name}: FASTA records");
    for (entry, record) in entries.iter().zip(&records) {
        assert_eq!(entry.title, record.title, "{name}: FASTA title");
        assert_eq!(
            entry.seq,
            record.seq.to_ascii_uppercase(),
            "{name}: FASTA sequence"
        );
    }
}

fn volume_names(db: &SeqDb) -> Vec<String> {
    db.volumes()
        .iter()
        .map(|v| v.base().file_name().unwrap().to_str().unwrap().to_string())
        .collect()
}

#[test]
fn single_volume_databases_match_ncbi_and_the_fasta() {
    for (name, seqtype, fasta) in [
        ("prot_v4", SeqType::Protein, "prot.faa"),
        ("prot_v5", SeqType::Protein, "prot.faa"),
        ("nucl_v4", SeqType::Nucleotide, "nucl.fna"),
        ("nucl_v5", SeqType::Nucleotide, "nucl.fna"),
    ] {
        let (db, entries) = check_against_ncbi(name, seqtype);
        check_entries_against_fasta(&entries, fasta, name);
        assert_eq!(db.volumes().len(), 1);
        let index = db.volumes()[0].index();
        let version5 = name.ends_with("v5");
        assert_eq!(index.version, if version5 { 5 } else { 4 });
        assert_eq!(index.volume_number.is_some(), version5);
        assert_eq!(index.lmdb_file.is_some(), version5);
    }
}

#[test]
fn version_4_and_5_store_the_same_sequence_and_header_bytes() {
    let dir = fixture_dir().join("db");
    for (a, b) in [
        ("prot_v4.psq", "prot_v5.psq"),
        ("prot_v4.phr", "prot_v5.phr"),
        ("nucl_v4.nhr", "nucl_v5.nhr"),
    ] {
        assert_eq!(
            std::fs::read(dir.join(a)).unwrap(),
            std::fs::read(dir.join(b)).unwrap(),
            "{a} = {b}"
        );
    }
}

#[test]
fn multi_volume_databases_match_ncbi_and_the_fasta() {
    for (name, seqtype, fasta, version) in [
        ("prot_mv", SeqType::Protein, "prot.faa", 4),
        ("nucl_mv", SeqType::Nucleotide, "nucl.fna", 5),
    ] {
        let (db, entries) = check_against_ncbi(name, seqtype);
        check_entries_against_fasta(&entries, fasta, name);
        assert!(db.volumes().len() > 2, "{name}: several volumes");
        let info = expected_info(name);
        assert_eq!(
            volume_names(&db).join(" "),
            info["volumes"],
            "{name}: volume order"
        );
        for volume in db.volumes() {
            assert_eq!(volume.index().version, version);
        }
        // A block never crosses a volume, whatever the budget.
        let whole = db.next_block(0, u64::MAX).unwrap();
        assert_eq!(whole.end, db.volumes()[0].num_oids());
    }
}

#[test]
fn alias_files_give_ncbis_volume_order_title_and_date() {
    // No TITLE: the titles below are joined with "; ". The volumes are opened
    // in the order of their names, not in DBLIST order (prot_v4 is listed
    // first and read last).
    let (db, entries) = check_against_ncbi("alias_nested", SeqType::Protein);
    assert_eq!(
        volume_names(&db),
        [
            "prot_mv.00",
            "prot_mv.01",
            "prot_mv.02",
            "prot_mv.03",
            "prot_mv.04",
            "prot_mv.05",
            "prot_old",
            "prot_v4"
        ]
    );
    assert_eq!(entries.len(), 30);
    assert_eq!(
        db.title(),
        b"protein in volumes; LOSAT seqdb fixture, protein, version 4; LOSAT seqdb fixture, protein, version 4"
    );

    // TITLE given twice (the later line wins), tabs, CR LF, an unknown key.
    // prot_old carries an earlier date than prot_v4: the later date is reported.
    let (db, _) = check_against_ncbi("alias_titled", SeqType::Protein);
    assert_eq!(db.title(), b"the second TITLE line wins");
    assert_eq!(volume_names(&db), ["prot_old", "prot_v4"]);
    let old = SeqDb::open(&db_name("prot_old"), SeqType::Protein).unwrap();
    assert_eq!(old.date(), Ok(b"Jan 5, 2020  11:07 PM".as_slice()));
    assert_ne!(db.date(), old.date());
    check_against_ncbi("prot_old", SeqType::Protein);

    // Volumes with different proteins. NCBI compares volume names without a
    // final ".pdb" (and ".pal", ".pin", ...): "ord.pdb" comes before
    // "ord-extra", although the DBLIST and plain byte order say otherwise.
    // The title still follows the DBLIST. One name carries a directory.
    let (db, entries) = check_against_ncbi("alias_order", SeqType::Protein);
    assert_eq!(volume_names(&db), ["ord.pdb", "ord-extra"]);
    assert_eq!(db.title(), b"next three proteins; first four proteins");
    let titles: Vec<&[u8]> = entries.iter().map(|e| &e.title[..3]).collect();
    assert_eq!(
        titles,
        [b"p01", b"p02", b"p03", b"p04", b"p05", b"p06", b"p07"]
    );

    // A volume without sequences, first in the order.
    let (db, _) = check_against_ncbi("alias_emptyvol", SeqType::Protein);
    assert_eq!(volume_names(&db), ["empty", "prot_v4"]);
    assert_eq!(db.volumes()[0].num_oids(), 0);
    assert_eq!(db.next_block(0, 0).unwrap().volume, 1);
}

#[test]
fn both_ambiguity_formats_are_read() {
    let db = SeqDb::open(&db_name("nucl_v4"), SeqType::Nucleotide).unwrap();
    let block = db.read_block(db.next_block(0, u64::MAX).unwrap()).unwrap();
    assert_eq!(block.len(), 12);
    // n05: runs of 5, 1 and 1 fit the old format (four bytes per run).
    let old = block.ambiguity_bytes(4);
    assert_eq!(old[0] & 0x80, 0, "old format");
    assert_eq!(
        block
            .ambiguity_runs(4, RebuildDna::Na8, block.nucleotide_len(4).unwrap())
            .unwrap(),
        [
            AmbiguityRun {
                offset: 30,
                length: 5,
                ncbi4na: 15
            },
            AmbiguityRun {
                offset: 55,
                length: 1,
                ncbi4na: 5
            },
            AmbiguityRun {
                offset: 59,
                length: 1,
                ncbi4na: 10
            },
        ]
    );
    // n06: a run of 40 takes the new format (eight bytes per run).
    let new = block.ambiguity_bytes(5);
    assert_eq!(new[0] & 0x80, 0x80, "new format");
    let runs = block
        .ambiguity_runs(5, RebuildDna::Na8, block.nucleotide_len(5).unwrap())
        .unwrap();
    assert_eq!(runs.len() * 8 + 4, new.len());
    assert!(runs.contains(&AmbiguityRun {
        offset: 37,
        length: 40,
        ncbi4na: 15
    }));
    // n01: no ambiguity data.
    assert!(block.ambiguity_bytes(0).is_empty());
    assert!(block
        .ambiguity_runs(0, RebuildDna::Na8, block.nucleotide_len(0).unwrap())
        .unwrap()
        .is_empty());
    // n07, the one base "G": makeblastdb 2.17.0 writes ambiguity data that
    // hold the count zero.
    assert_eq!(block.ambiguity_bytes(6), [0, 0, 0, 0]);
    assert!(block
        .ambiguity_runs(6, RebuildDna::Na8, 1)
        .unwrap()
        .is_empty());
    assert_eq!(block.nucleotide_blastna(6).unwrap(), [15, 2, 15]);
    assert_eq!(block.nucleotide_iupac(6).unwrap(), b"G");
}

fn open_error(name: &str, seqtype: SeqType) -> SeqDbError {
    match SeqDb::open(&db_name(name), seqtype) {
        Ok(_) => panic!("{name} opened"),
        Err(error) => error,
    }
}

#[test]
fn the_first_header_check_reads_the_stored_lines() {
    // Line RG D1a-2 (E): search programs check the first headers after the list
    // (`common::database::restrict_database`). A seqid rule that keeps no line of OID 0 refuses
    // the reads of that sequence, not the check of a database without parsed Seq-ids.
    let mut db = SeqDb::open(&db_name("prot_v4"), SeqType::Protein).unwrap();
    let rule = std::sync::Arc::new(super::filter::DeflineRule::Seqids(vec![
        b"NOSUCH_1".to_vec()
    ]));
    for (volume, range) in db.volumes.iter_mut().zip(&db.volume_ranges) {
        volume.set_defline_rule(rule.clone(), range.start());
    }
    assert!(db.deflines(0).is_err());
    assert!(!db.has_parsed_seqids().unwrap());
}

#[test]
fn a_seqid_rule_reads_ordinal_ids_as_oids_in_the_database() {
    // Line DBID ordsl: NCBI's filtered header read adds the volume's first OID to the tag of each
    // `BL_ORD_ID` before the list's rule reads the Seq-ids (`x_GetHdrAsn1` with `adjust_oids`),
    // so a list's `gnl|BL_ORD_ID|n` keeps the line of OID n, not that of the n-th sequence of a
    // later volume (prot_mv: six volumes, each record's stored tag its number in the volume).
    let mut db = SeqDb::open(&db_name("prot_mv"), SeqType::Protein).unwrap();
    let later = db.volume_ranges[1].first();
    assert!(later > 0);
    let with_rule = |db: &mut SeqDb, id: String| {
        let rule = std::sync::Arc::new(super::filter::DeflineRule::Seqids(vec![id.into_bytes()]));
        let ranges = db.volume_ranges.clone();
        for (volume, range) in db.volumes.iter_mut().zip(ranges) {
            volume.set_defline_rule(rule.clone(), range.start());
        }
    };
    with_rule(&mut db, format!("BL_ORD_ID:{later}"));
    assert_eq!(db.deflines(later).unwrap()[0].bl_ord_id, later);
    assert!(db.deflines(0).is_err());
    with_rule(&mut db, "BL_ORD_ID:0".to_string());
    assert_eq!(db.deflines(0).unwrap()[0].bl_ord_id, 0);
    assert!(db.deflines(later).is_err());
    // A negative list removes the line whose tag plus the volume's first OID it names.
    let with_negative = |db: &mut SeqDb, id: String| {
        let rule = std::sync::Arc::new(super::filter::DeflineRule::NegativeSeqids(vec![
            id.into_bytes()
        ]));
        let ranges = db.volume_ranges.clone();
        for (volume, range) in db.volumes.iter_mut().zip(ranges) {
            volume.set_defline_rule(rule.clone(), range.start());
        }
    };
    with_negative(&mut db, format!("BL_ORD_ID:{later}"));
    assert!(db.deflines(later).is_err());
    assert_eq!(db.deflines(0).unwrap()[0].bl_ord_id, 0);
    with_negative(&mut db, "BL_ORD_ID:0".to_string());
    assert!(db.deflines(0).is_err());
    assert_eq!(db.deflines(later).unwrap()[0].bl_ord_id, later);
}

#[test]
fn volume_ranges_are_ncbis_signed_starts_cut_to_the_iteration() {
    // Line RG item T8m-MIX: NCBI's `int` counts (a stored count of 2^31 or more is negative)
    // give each volume `[start, start + count)`, iterated `0..` the sum of the counts; LOSAT's
    // ranges are those OIDs, and a volume whose OIDs meet those of a volume before it is named.
    let range = |start: i32, first: u32, end: u32| VolumeRange {
        start,
        first,
        end,
        skip: if end > first {
            (i64::from(first) - i64::from(start)) as u32
        } else {
            0
        },
    };
    let locals_of =
        |ranges: &[VolumeRange]| -> Vec<_> { ranges.iter().map(|range| range.locals()).collect() };
    // -1 first: the next volume starts at OID -1, so that its first sequence has none.
    let ranges = VolumeRange::partition(&[-1, 2, 2]).unwrap();
    assert_eq!(ranges, [range(0, 0, 0), range(-1, 0, 1), range(1, 1, 3)]);
    assert_eq!(locals_of(&ranges), [0..0, 1..2, 0..2]);
    assert_eq!((ranges[1].oid(1), ranges[1].local(0)), (0, 1));
    assert_eq!((ranges[2].oid(0), ranges[2].local(2)), (1, 1));
    assert_eq!(ranges[1].found_oid(0), None);
    assert_eq!(ranges[1].found_oid(1), Some(0));
    // -1 last: the sum ends the volume before it one sequence short.
    let ranges = VolumeRange::partition(&[2, 2, -1]).unwrap();
    assert_eq!(ranges, [range(0, 0, 2), range(2, 2, 3), range(4, 3, 3)]);
    assert_eq!(locals_of(&ranges), [0..2, 0..1, 0..0]);
    assert_eq!(ranges[2].found_oid(0), Some(4));
    // 2^31 first: the sum is negative and the database holds no OID.
    let ranges = VolumeRange::partition(&[i32::MIN, 2, 2]).unwrap();
    assert_eq!(
        ranges,
        [
            range(0, 0, 0),
            range(i32::MIN, 0, 0),
            range(i32::MIN + 2, 0, 0)
        ]
    );
    assert!(ranges.iter().all(|range| range.is_empty()));
    // -1 in the middle: the third volume starts at the second OID of the first.
    assert_eq!(VolumeRange::partition(&[2, -1, 2]), Err(2));
    assert_eq!(VolumeRange::partition(&[5, -3, 5]), Err(2));
    // Plain counts: one range after the other.
    let ranges = VolumeRange::partition(&[3, 0, 1]).unwrap();
    assert_eq!(ranges, [range(0, 0, 3), range(3, 3, 3), range(3, 3, 4)]);
    // `VolumeRange::locate` resolves every OID across single, empty, negative-adjacent, and
    // multi-volume layouts, matching `local` and inverting `oid`.
    for counts in [
        &[4][..],
        &[-1, 2, 2][..],
        &[2, 2, -1][..],
        &[3, 0, 1][..],
        &[-2, 4, 0, 2, 1, 0, 3, 2, 1, 4, 2, -1][..],
    ] {
        let ranges = VolumeRange::partition(counts).unwrap();
        let num_oids = ranges.last().map_or(0, |r| r.end());
        for oid in 0..num_oids {
            let (vol, local) = VolumeRange::locate(&ranges, oid);
            assert!(
                oid >= ranges[vol].first() && oid < ranges[vol].end(),
                "counts={counts:?} oid={oid} vol={vol}"
            );
            assert_eq!(local, ranges[vol].local(oid), "counts={counts:?} oid={oid}");
            assert_eq!(ranges[vol].oid(local), oid, "counts={counts:?} oid={oid}");
        }
    }
}

#[test]
fn databases_that_need_unread_data_are_rejected() {
    // A database with parsed Seq-ids opens and says so; the decoder of the ordinal ids
    // refuses its headers, as the reader's open did before.
    for name in ["prot_ids_v4", "prot_ids_v5"] {
        let db =
            SeqDb::open(&db_name(name), SeqType::Protein).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(db.has_parsed_seqids().unwrap(), "{name}");
        let error = db.deflines(0).expect_err("parsed Seq-ids");
        assert!(error.is_parsed_seqids(), "{name}: {error}");
        assert!(
            matches!(&error, SeqDbError::Unsupported { message, .. } if message.contains("parsed Seq-ids")),
            "{name}: {error}"
        );
        assert!(
            error.to_string().ends_with(&format!(
                "{name}.phr: unsupported database: the database stores parsed Seq-ids \
                 (makeblastdb -parse_seqids, or a database distributed by NCBI), which the \
                 decoder of the ordinal ids does not read"
            )),
            "{name}: {error}"
        );
        assert_eq!(db.defline_set(0).unwrap().deflines.len(), 1, "{name}");
    }
    let db = SeqDb::open(&db_name("prot_v4"), SeqType::Protein).unwrap();
    assert!(!db.has_parsed_seqids().unwrap());
    // A GILIST without NSEQ and LENGTH is read where the database opens (the scan of its
    // totals): its missing file is NCBI's memory map error.
    let name = "alias_gilist";
    let error = open_error(name, SeqType::Protein);
    assert!(
        matches!(&error, SeqDbError::MemoryMap(message)
            if String::from_utf8_lossy(message).ends_with("some.gil'")),
        "{name}: {error}"
    );
    // NCBI counts prot_v4 twice here (30 sequences reported, 20 read): the volume is opened
    // once, the walks count it for each alias node that names it (line RG, D1a).
    let db = SeqDb::open(&db_name("alias_twice"), SeqType::Protein).unwrap();
    assert_eq!((db.num_seqs(), db.num_oids()), (20, 20));
    assert_eq!((db.ncbi_num_seqs(), db.printed_num_seqs()), (30, 30));
    assert_eq!(db.statistics_numbers().unwrap(), (2403, 30));
}

#[test]
fn alias_nseq_and_length_that_equal_the_sums_are_read() {
    // blastdb_aliastool writes NSEQ 20 and LENGTH 1602, the sums over prot_v4
    // and prot_old. NCBI's walk takes the values instead of the sums of
    // that node, so the database is the two volumes.
    let (db, entries) = check_against_ncbi("alias_nseq", SeqType::Protein);
    assert_eq!(db.num_seqs(), 20);
    assert_eq!(db.total_length(), 1602);
    assert_eq!(db.title(), b"alias with NSEQ and LENGTH");
    assert_eq!(volume_names(&db), ["prot_old", "prot_v4"]);
    let mut volume_entries = expected_entries("prot_old");
    volume_entries.extend(expected_entries("prot_v4"));
    assert_eq!(entries.len(), volume_entries.len());
    for (entry, volume_entry) in entries.iter().zip(&volume_entries) {
        // The id of a record is its ordinal id, which differs.
        assert_eq!(entry.length, volume_entry.length);
        assert_eq!(entry.seq, volume_entry.seq);
        assert_eq!(entry.title, volume_entry.title);
    }

    // A nested alias file whose inner and outer nodes both have right values
    // (20 and 1602 inside; 30 and 2403 over the inner node and prot_mv).
    let (db, entries) = check_against_ncbi("alias_sums_nested", SeqType::Protein);
    assert_eq!(db.num_seqs(), 30);
    assert_eq!(db.total_length(), 2403);
    assert_eq!(entries.len(), 30);
    assert_eq!(db.volumes().len(), 8);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1575-1595
// (`WalkNodes`, cited at `alias::walk_nodes`): a node with the key gives its value and is not
// descended into; NCBI's `NStr` functions convert it, and a value that does not convert is the
// `CStringException` of `Error: <what()>` (exit status 255).
#[test]
fn alias_nseq_and_length_are_ncbis_walks() {
    // NSEQ and LENGTH that are not the sums are NCBI's counts (line RG, D1a); the volumes and
    // their ordinal ids stay those of the volumes.
    for (name, counts) in [
        ("alias_nseq_high", (21, 1602)),
        ("alias_length_low", (20, 1601)),
        // `NStr::StringToInt8` reads a leading plus sign.
        ("alias_nseq_plus", (20, 1602)),
        ("alias_sums_nested_bad", (30, 2402)),
        // The outer node's values stop the walk: the inner node's NSEQ 21 is never read.
        ("alias_sums_inner_bad", (31, 2403)),
    ] {
        let db = SeqDb::open(&db_name(name), SeqType::Protein)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(
            (db.ncbi_num_seqs(), db.total_length()),
            counts,
            "{name}: GetNumSeqs and GetTotalLength"
        );
        assert_eq!(
            (db.printed_num_seqs(), db.printed_total_length()),
            (counts.0, counts.1),
            "{name}: the reports' counts"
        );
        assert_eq!(
            db.statistics_numbers().unwrap(),
            (counts.1 as i64, counts.0),
            "{name}"
        );
        assert_eq!(
            db.num_seqs(),
            db.num_oids(),
            "{name}: every OID is included"
        );
    }
    for (name, value, kind) in [
        ("alias_nseq_exp", "2e1", "Int8"),
        ("alias_length_space", "1 602", "Uint8"),
    ] {
        let error = open_error(name, SeqType::Protein);
        let exception = error
            .ncbi_exception()
            .unwrap_or_else(|| panic!("{name}: {error}"));
        let what = String::from_utf8(exception.what()).unwrap();
        assert!(
            what.contains(&format!("Cannot convert string '{value}' to {kind}")),
            "{name}: {what}"
        );
    }
}

#[test]
fn alias_count_keys_follow_ncbis_walks() {
    // prot_v4: 10 sequences, 801 letters, the longest 300.
    let dir = temp_dir("walks");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let open = |text: &str| {
        std::fs::write(dir.join("w.pal"), text).unwrap();
        SeqDb::open(dir.join("w").to_str().unwrap(), SeqType::Protein)
    };
    let both = |inner: &str| {
        std::fs::write(dir.join("inner.pal"), inner).unwrap();
    };
    // Siblings add up; a branch without the key counts its volumes.
    both("DBLIST prot_v4\nNSEQ 7\nLENGTH 70\n");
    let db = open("DBLIST inner prot_v4\n").unwrap();
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (17, 871));
    assert_eq!((db.num_seqs(), db.num_oids()), (10, 10));
    // `(int)` of the Int8 walk: 2^32 + 1 is 1.
    let db = open("DBLIST prot_v4\nNSEQ 4294967297\n").unwrap();
    assert_eq!(db.ncbi_num_seqs(), 1);
    // MIN_SEQ_LENGTH: the smallest value, 0 (then BLAST_SEQSRC_MINLENGTH) for a branch of
    // volumes alone; never changed by a list-less search otherwise.
    assert_eq!(
        open("DBLIST prot_v4\nMIN_SEQ_LENGTH 50\n")
            .unwrap()
            .min_length(),
        50
    );
    both("DBLIST prot_v4\nMIN_SEQ_LENGTH 50\n");
    assert_eq!(open("DBLIST inner prot_v4\n").unwrap().min_length(), 10);
    assert_eq!(open("DBLIST prot_v4\n").unwrap().min_length(), 10);
    // STATS_*: 0 for a branch without the key, a sibling's value is still used; they replace
    // the statistics' numbers only when positive.
    both("DBLIST prot_v4\nSTATS_NSEQ 40\nSTATS_TOTLEN 4000\n");
    let db = open("DBLIST inner prot_v4\n").unwrap();
    assert_eq!((db.num_seqs_stats(), db.total_length_stats()), (40, 4000));
    assert_eq!(db.statistics_numbers().unwrap(), (4000, 40));
    assert_eq!(
        (db.printed_num_seqs(), db.printed_total_length()),
        (20, 1602)
    );
    let db = open("DBLIST prot_v4\nSTATS_NSEQ 0\nSTATS_TOTLEN 0\n").unwrap();
    assert_eq!(db.statistics_numbers().unwrap(), (801, 10));
    let db = open("DBLIST prot_v4\nSTATS_TOTLEN 5000\n").unwrap();
    assert_eq!(db.statistics_numbers().unwrap(), (5000, 10));
    // NSEQ 0: NCBI warns that the database is empty and searches its sequences; the statistics
    // count no sequence.
    let db = open("DBLIST prot_v4\nNSEQ 0\n").unwrap();
    assert!(db.filtered_empty());
    assert_eq!(
        (db.num_seqs(), db.statistics_numbers().unwrap()),
        (10, (801, 0))
    );
    // The average length reads no STATS_* key and divides by at least one.
    assert_eq!(db.average_length(), 801);
    // A repeated key takes the later value (seqdbalias.cpp:446-449).
    let db = open("DBLIST prot_v4\nNSEQ 10\nNSEQ 99\n").unwrap();
    assert_eq!(db.ncbi_num_seqs(), 99);
    // NCBI's `int` and `Int8` through the statistics (line RG D1a-3): a negative NSEQ, one of
    // 2^31 (INT_MIN), a LENGTH of 2^63 or more (negative: the setup reads OID 0's length and one
    // sequence, the Gumbel block the negative total, and the results are not sorted).
    let db = open("DBLIST prot_v4\nNSEQ -1\n").unwrap();
    assert_eq!(db.statistics_numbers().unwrap(), (801, -1));
    assert_eq!((db.printed_num_seqs(), db.average_length()), (-1, 801));
    let db = open("DBLIST prot_v4\nNSEQ 2147483648\n").unwrap();
    assert_eq!(db.statistics_numbers().unwrap(), (801, i32::MIN));
    let db = open("DBLIST prot_v4\nLENGTH 9223372036854775809\n").unwrap();
    let statistics = db.statistics().unwrap();
    assert_eq!(statistics.setup_count, 1);
    assert_eq!(statistics.gumbel_db_length, i64::MIN + 1);
    assert_eq!(statistics.engine_db_length, i64::MIN + 1);
    assert!(!statistics.per_subject() && !statistics.sorts_results());
    assert_eq!(db.printed_total_length(), 9_223_372_036_854_775_809);
    let db = open("DBLIST prot_v4\nLENGTH 4294967296000000000\n").unwrap();
    assert!(db.statistics().unwrap().sorts_results());
    // `LENGTH 0` over sequences: NCBI's statistics of each subject (line RG D1a-3 part 2), with the
    // setup's fallback to OID 0 and one sequence; no sort of the results.
    let db = open("DBLIST prot_v4\nLENGTH 0\n").unwrap();
    let statistics = db.statistics().unwrap();
    assert!(statistics.per_subject() && !statistics.sorts_results());
    assert_eq!(
        (statistics.setup_count, statistics.gumbel_db_length),
        (1, 0)
    );
    assert_eq!(statistics.request_count, 10);
    // FIRST_OID 2^31 is NCBI's INT_MAX (D1a-2 part 2): no OID listed, the range [10, 10), the
    // walks' counts.
    let db = open("DBLIST prot_v4\nFIRST_OID 2147483648\n").unwrap();
    assert_eq!((db.num_seqs(), db.ncbi_num_seqs()), (0, 10));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:110-139
// (cited at `SeqDb::read_alias_tree`): without a list the walks run in the order NSEQ, LENGTH,
// MIN_SEQ_LENGTH, STATS_NSEQ, STATS_TOTLEN after the ranges; with one NCBI scans the totals and
// walks STATS_* only, and the reports' database, opened again without the list, meets the
// others (probes p2_err_order and p3_q1 of remaining-gaps-20261112/D).
#[test]
fn alias_value_errors_come_in_ncbis_order() {
    let dir = temp_dir("order");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    std::fs::write(
        dir.join("o.pal"),
        "DBLIST prot_v4\nSTATS_NSEQ s1\nMIN_SEQ_LENGTH m1\nLENGTH l1\nNSEQ n1\n",
    )
    .unwrap();
    let name = dir.join("o").to_str().unwrap().to_string();
    let what = |error: SeqDbError| {
        let what = error
            .ncbi_exception()
            .unwrap_or_else(|| panic!("{error}"))
            .what();
        String::from_utf8(what).unwrap()
    };
    let error = SeqDb::open(&name, SeqType::Protein).unwrap_err();
    assert!(what(error).contains("'n1'"));
    let mut db = SeqDb::open_search_in(
        name.as_bytes(),
        SeqType::Protein,
        &SearchPath::new(&std::env::current_dir().unwrap(), None, None),
    )
    .unwrap();
    db.x_keep_oids(|oid| oid < 3);
    assert!(what(db.check_alias_values().unwrap_err()).contains("'s1'"));
    std::fs::write(
        dir.join("o.pal"),
        "DBLIST prot_v4\nMIN_SEQ_LENGTH m1\nLENGTH l1\nNSEQ n1\nFIRST_OID f1\n",
    )
    .unwrap();
    // The ranges come first, at the open.
    let error = SeqDb::open_search_in(
        name.as_bytes(),
        SeqType::Protein,
        &SearchPath::new(&std::env::current_dir().unwrap(), None, None),
    )
    .unwrap_err();
    assert!(what(error).contains("'f1'"));
    std::fs::write(
        dir.join("o.pal"),
        "DBLIST prot_v4\nMIN_SEQ_LENGTH m1\nLENGTH l1\nNSEQ n1\n",
    )
    .unwrap();
    let mut db = SeqDb::open_search_in(
        name.as_bytes(),
        SeqType::Protein,
        &SearchPath::new(&std::env::current_dir().unwrap(), None, None),
    )
    .unwrap();
    db.x_keep_oids(|oid| oid < 3);
    db.check_alias_values().unwrap();
    assert!(what(db.read_name_records(name.as_bytes(), false).unwrap_err()).contains("'n1'"));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:131-206
// (cited at `alias::alias_oids`): a node's range is ANDed with its parent's, the paths to one
// volume are ORed, and the OIDs count the whole volume set.
#[test]
fn alias_oid_ranges_select_ncbis_oids() {
    let dir = temp_dir("ranges");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    copy_database("prot_old", &["pin", "psq", "phr"], &dir);
    let write = |file: &str, text: &str| std::fs::write(dir.join(file), text).unwrap();
    let open = |name: &str| SeqDb::open(dir.join(name).to_str().unwrap(), SeqType::Protein);
    let oids = |db: &SeqDb| {
        (0..db.num_seqs())
            .map(|at| db.oid(at).get())
            .collect::<Vec<u32>>()
    };
    // FIRST_OID and LAST_OID are 1-based and inclusive; the walks are not the range's.
    write("r.pal", "DBLIST prot_v4\nFIRST_OID 3\nLAST_OID 7\n");
    let db = open("r").unwrap();
    assert_eq!(oids(&db), [2, 3, 4, 5, 6]);
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (10, 801));
    assert!(!db.is_restricted());
    // The schedules read the length of the included sequences, not NCBI's walk.
    let lengths = |db: &SeqDb| {
        (0..db.num_seqs())
            .map(|at| u64::from(db.protein_length(at).unwrap()))
            .sum::<u64>()
    };
    assert_eq!(db.included_length().unwrap(), lengths(&db));
    assert!(lengths(&db) < 801);
    assert_eq!(open("prot_v4").unwrap().included_length().unwrap(), 801);
    // Nested ranges: the intersection.
    write("n.pal", "DBLIST r\nFIRST_OID 5\n");
    assert_eq!(oids(&open("n").unwrap()), [4, 5, 6]);
    // Two alias files over one volume: the union.
    write("a.pal", "DBLIST prot_v4\nLAST_OID 2\n");
    write("u.pal", "DBLIST a r\n");
    let db = open("u").unwrap();
    assert_eq!(oids(&db), [0, 1, 2, 3, 4, 5, 6]);
    assert_eq!(db.ncbi_num_seqs(), 20);
    // FIRST_OID 0 is FIRST_OID 1; a range past the end or empty includes nothing.
    write("z.pal", "DBLIST prot_v4\nFIRST_OID 0\nLAST_OID 1\n");
    assert_eq!(oids(&open("z").unwrap()), [0]);
    write("e.pal", "DBLIST prot_v4\nFIRST_OID 8\nLAST_OID 4\n");
    let db = open("e").unwrap();
    assert_eq!((db.num_seqs(), db.ncbi_num_seqs()), (0, 10));
    assert!(!db.filtered_empty());
    // The OIDs of a range count the whole volume set (prot_old's are 0-9, prot_v4's 10-19).
    write(
        "g.pal",
        "DBLIST prot_old prot_v4\nFIRST_OID 9\nLAST_OID 12\n",
    );
    assert_eq!(oids(&open("g").unwrap()), [8, 9, 10, 11]);
    // A list narrows the range's OIDs.
    let mut db = open("r").unwrap();
    db.x_keep_oids(|oid| oid % 2 == 0);
    assert_eq!(oids(&db), [2, 4, 6]);
    assert_eq!(db.ncbi_num_seqs(), 3);
    assert_eq!(db.included_length().unwrap(), lengths(&db));
    // The range of the only alias file of the -db with another name (D1a-2, survey A): the
    // OID list holds every OID of prot_v4, the iteration range is r's. A search reads the
    // listed OIDs inside the range; NCBI's loop from OID 0 also passes the first listed OID at
    // its first check, made before the list is set up, and the checks after that keep the
    // included OIDs.
    let names = |a: &str, b: &str| format!("{} {}", dir.join(a).display(), dir.join(b).display());
    let db = SeqDb::open(&names("r", "prot_v4"), SeqType::Protein).unwrap();
    assert_eq!(oids(&db), [2, 3, 4, 5, 6]);
    assert_eq!(db.included_length().unwrap(), lengths(&db));
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (20, 1602));
    assert_eq!(
        db.oid_walk().unwrap().collect::<Vec<u32>>(),
        [0, 2, 3, 4, 5, 6]
    );
    assert_eq!(
        db.oid_walk().unwrap().collect::<Vec<u32>>(),
        [2, 3, 4, 5, 6]
    );
    assert!(!db.check_oid(0).unwrap() && db.check_oid(2).unwrap() && !db.check_oid(7).unwrap());
    assert!((0..20).all(|oid| db.includes_oid(oid) == db.check_oid(oid).unwrap()));
    let db = SeqDb::open(&names("r", "prot_v4"), SeqType::Protein).unwrap();
    assert!(db.check_oid(0).unwrap() && !db.check_oid(0).unwrap());
    // With a list the constructor's scan of the totals follows that loop over the listed OIDs,
    // and the search reads every listed OID (the constructor sets the range back).
    let mut db = SeqDb::open_search_in(
        names("r", "prot_v4").as_bytes(),
        SeqType::Protein,
        &SearchPath::new(&std::env::current_dir().unwrap(), None, None),
    )
    .unwrap();
    db.x_keep_oids(|oid| [0, 4, 8].contains(&oid));
    assert_eq!(oids(&db), [0, 4, 8]);
    assert_eq!(db.ncbi_num_seqs(), 2);
    assert_eq!(db.included_length().unwrap(), lengths(&db));
    assert_eq!(db.oid_walk().unwrap().collect::<Vec<u32>>(), [0, 4, 8]);
    // The loop passes the OID at the range's end when the list holds it and not the OID before
    // it (`x_CheckOrFindOID` tests whether `next_oid` is above `m_RestrictEnd`).
    write("b.pal", "DBLIST prot_old\nFIRST_OID 1\nLAST_OID 5\n");
    write("t.pal", "DBLIST b\nFIRST_OID 1\nLAST_OID 10\n");
    let db = SeqDb::open(&names("t", "prot_v4"), SeqType::Protein).unwrap();
    assert_eq!(oids(&db), [0, 1, 2, 3, 4]);
    let walk = [0, 1, 2, 3, 4, 10];
    assert_eq!(db.oid_walk().unwrap().collect::<Vec<u32>>(), walk);
    assert_eq!(db.oid_walk().unwrap().collect::<Vec<u32>>(), walk);
    // FIRST_OID and LAST_OID of 2^31 or more are NCBI's negative ints: a negative first OID
    // keeps no OID, a negative last OID is no bound for the list and the end 0 of the range.
    write("l3g.pal", "DBLIST prot_v4\nLAST_OID 3000000000\n");
    let db = open("l3g").unwrap();
    assert_eq!((db.num_seqs(), db.ncbi_num_seqs()), (0, 10));
    assert_eq!(db.oid_walk().unwrap().collect::<Vec<u32>>(), [0]);
    write("f3g.pal", "DBLIST prot_v4\nFIRST_OID 3000000000\n");
    let db = open("f3g").unwrap();
    assert_eq!(db.oid_walk().unwrap().count(), 0);
    write(
        "f3l3g.pal",
        "DBLIST prot_v4\nFIRST_OID 3\nLAST_OID 3000000000\n",
    );
    let db = open("f3l3g").unwrap();
    assert_eq!((db.num_seqs(), db.oid_walk().unwrap().count()), (0, 0));
    write("nest.pal", "DBLIST f3l3g\n");
    assert_eq!(oids(&open("nest").unwrap()), [2, 3, 4, 5, 6, 7, 8, 9]);
    // FIRST_OID 2^31: NCBI's decrement of `INT_MIN` gives INT_MAX, the range [N, N).
    write("f31.pal", "DBLIST prot_old\nFIRST_OID 2147483648\n");
    let db = SeqDb::open(&names("f31", "prot_v4"), SeqType::Protein).unwrap();
    assert_eq!(oids(&db), Vec::<u32>::new());
    assert_eq!(db.oid_walk().unwrap().collect::<Vec<u32>>(), [10]);
    write("f31p1.pal", "DBLIST prot_old\nFIRST_OID 2147483649\n");
    let db = SeqDb::open(&names("f31p1", "prot_v4"), SeqType::Protein).unwrap();
    assert_eq!(oids(&db), (10..20).collect::<Vec<u32>>());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:191-234
// (cited at `alias::alias_oids`): an OID list is ANDed after the node's range, relative to
// each volume; with one the constructor scans the totals of the included OIDs
// (`alias::needs_totals_scan`) and the counts are that scan's.
#[test]
fn alias_oid_lists_select_ncbis_oids() {
    let dir = temp_dir("oidlist");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    copy_database("prot_old", &["pin", "psq", "phr"], &dir);
    let write = |file: &str, bytes: &[u8]| std::fs::write(dir.join(file), bytes).unwrap();
    let open = |name: &str| SeqDb::open(dir.join(name).to_str().unwrap(), SeqType::Protein);
    let oids = |db: &SeqDb| {
        (0..db.num_seqs())
            .map(|at| db.oid(at).get())
            .collect::<Vec<u32>>()
    };
    let lengths = |db: &SeqDb| {
        (0..db.num_seqs())
            .map(|at| u64::from(db.protein_length(at).unwrap()))
            .sum::<u64>()
    };
    // OIDs 0, 2 and 9 of each volume.
    write("m.msk", &[0, 0, 0, 9, 0b1010_0000, 0b0100_0000]);
    write("o.pal", b"DBLIST prot_v4\nOIDLIST m.msk\n");
    let db = open("o").unwrap();
    assert_eq!(oids(&db), [0, 2, 9]);
    assert_eq!(db.ncbi_num_seqs(), 3);
    assert_eq!(db.total_length(), lengths(&db));
    assert_eq!(db.included_length().unwrap(), lengths(&db));
    // The scan's counts are printed; the walks of NSEQ and LENGTH are not made.
    write("on.pal", b"DBLIST prot_v4\nOIDLIST m.msk\nNSEQ 5\n");
    let db = open("on").unwrap();
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (3, lengths(&db)));
    // Relative to each volume.
    write("v.pal", b"DBLIST prot_old prot_v4\nOIDLIST m.msk\n");
    assert_eq!(oids(&open("v").unwrap()), [0, 2, 9, 10, 12, 19]);
    // The node's range, then its list.
    write("r.pal", b"DBLIST prot_v4\nOIDLIST m.msk\nFIRST_OID 2\n");
    assert_eq!(oids(&open("r").unwrap()), [2, 9]);
    // Two alias files over one volume: the union, with a range of another node.
    write("g.pal", b"DBLIST prot_v4\nFIRST_OID 4\nLAST_OID 6\n");
    write("u.pal", b"DBLIST o g\n");
    let db = open("u").unwrap();
    assert_eq!(oids(&db), [0, 2, 3, 4, 5, 9]);
    assert_eq!(db.ncbi_num_seqs(), 6);
    // A missing file is the constructor's error when it scans. Its path is the directory of the
    // first volume, which NCBI names with its links followed (seqdbalias.cpp:851-862, 2001-2005).
    write("x.pal", b"DBLIST prot_v4\nOIDLIST none.msk\n");
    let missing = ncbi_dir(&dir).join("none.msk");
    let missing = crate::utils::test_dir::ncbi_mapped_path(missing.to_str().unwrap());
    let text = format!("To be memory mapped the file must exist: '{missing}'");
    let error = open("x").unwrap_err();
    assert!(
        matches!(&error, SeqDbError::MemoryMap(message) if message == text.as_bytes()),
        "{error}"
    );
    // NSEQ and LENGTH on the node end the scan: the error comes at the list's first use, and
    // the first read of a sequence.
    write(
        "l.pal",
        b"DBLIST prot_v4\nOIDLIST none.msk\nNSEQ 7\nLENGTH 70\n",
    );
    let mut db = open("l").unwrap();
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (7, 70));
    assert!(matches!(db.build_oid_list(), Err(SeqDbError::MemoryMap(_))));
    assert!(matches!(db.oid_walk(), Err(SeqDbError::MemoryMap(_))));
    // A sequence is read without the list (blastdbcmd `-ipg`), but not by a search.
    assert!(db.volumes()[0].open_sequence_file().is_ok());
    db.fail_search_reads_with_oid_list();
    assert!(matches!(
        db.volumes()[0].open_sequence_file(),
        Err(SeqDbError::MemoryMap(_))
    ));
    // A node above them with NSEQ and LENGTH also ends it; one without does not.
    write("ab.pal", b"DBLIST x\nNSEQ 1\nLENGTH 2\n");
    assert_eq!(open("ab").unwrap().ncbi_num_seqs(), 1);
    write("an.pal", b"DBLIST x\nNSEQ 1\n");
    assert!(matches!(open("an"), Err(SeqDbError::MemoryMap(_))));
    // The scan's error comes after a list (`restrict`), else before the walks of the counts.
    let path = SearchPath::new(&dir, None, None);
    let db = SeqDb::open_search_in(b"x", SeqType::Protein, &path).unwrap();
    assert!(matches!(
        db.check_alias_values(),
        Err(SeqDbError::MemoryMap(_))
    ));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:404-426
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:925-938
/// A nucleotide alias file whose `OIDLIST` is missing, with `NSEQ` and a `LENGTH` of 0 (line RG
/// T8n, review B1): a search's statistics read the length of OID 0 as NCBI's setup does
/// (`GetSeqLength`, which builds no OID list), also after the open gave the search's reads the
/// list's failure; the search's first read of a sequence meets that failure (NCBI BLAST+ 2.17.0:
/// `BLAST engine error: Database memory map file error`, exit status 3, after the outfmt 0
/// prolog; `tests/db_statistics_first_oid.rs` runs the programs).
#[test]
fn a_failing_oid_list_does_not_fail_the_statistics_read_of_oid_0() {
    let dir = temp_dir("ol0");
    copy_database("nucl_v4", &["nin", "nhr", "nsq"], &dir);
    std::fs::write(
        dir.join("ol0.nal"),
        b"DBLIST nucl_v4\nOIDLIST missing.msk\nNSEQ 3\nLENGTH 0\n",
    )
    .unwrap();
    let first = SeqDb::open(dir.join("nucl_v4").to_str().unwrap(), SeqType::Nucleotide)
        .unwrap()
        .nucleotide_length_i64(0)
        .unwrap();
    assert!(first > 0);
    let path = SearchPath::new(&dir, None, None);
    let mut db = SeqDb::open_search_in(b"ol0", SeqType::Nucleotide, &path).unwrap();
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (3, 0));
    db.fail_search_reads_with_oid_list();
    assert_eq!(db.statistics_numbers().unwrap(), (first, 1));
    let error = db.volumes()[0].open_sequence_file().unwrap_err();
    assert_eq!(
        error.ncbi_preliminary_message().as_deref(),
        Some(b"Database memory map file error".as_slice()),
        "{error}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbbitset.cpp:191-294
// (cited at `alias::OidSet::intersect_with`): an OID list over sub-nodes whose union is a bit
// array that starts at another OID or has other bytes than the list's keeps the union's OIDs up
// to the list's last OID (NCBI 2.17.0, probes B1 of review A of line RG D1b-1); the same start
// and bytes are ANDed.
#[test]
fn oid_lists_over_unions_of_ranges_keep_ncbis_oids() {
    let dir = temp_dir("oidlist-union");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let write = |file: &str, bytes: &[u8]| std::fs::write(dir.join(file), bytes).unwrap();
    let oids = |name: &str| {
        let db = SeqDb::open(dir.join(name).to_str().unwrap(), SeqType::Protein).unwrap();
        (0..db.num_seqs())
            .map(|at| db.oid(at).get())
            .collect::<Vec<u32>>()
    };
    write("c1.pal", b"DBLIST prot_v4\nFIRST_OID 2\nLAST_OID 4\n");
    write("c2.pal", b"DBLIST prot_v4\nFIRST_OID 8\nLAST_OID 10\n");
    write("d1.pal", b"DBLIST prot_v4\nFIRST_OID 1\nLAST_OID 2\n");
    write("d2.pal", b"DBLIST prot_v4\nFIRST_OID 5\nLAST_OID 6\n");
    write("e2.pal", b"DBLIST prot_v4\nFIRST_OID 9\nLAST_OID 10\n");
    // The union of OIDs 1-3 and 7-9 is a bit array over OIDs 1-9.
    write("m2.msk", &[0, 0, 0, 9, 0b0010_0000, 0]);
    write("m8.msk", &[0, 0, 0, 9, 0, 0b1000_0000]);
    write("m29.msk", &[0, 0, 0, 9, 0b0010_0000, 0b0100_0000]);
    write("m0.msk", &[0, 0, 0, 9, 0, 0]);
    for (mask, kept) in [
        ("m2", &[1, 2][..]),
        ("m8", &[1, 2, 3, 7, 8]),
        ("m29", &[1, 2, 3, 7, 8, 9]),
        ("m0", &[]),
    ] {
        write(
            &format!("p{mask}.pal"),
            format!("DBLIST c1 c2\nOIDLIST {mask}.msk\n").as_bytes(),
        );
        assert_eq!(oids(&format!("p{mask}")), kept, "{mask}");
    }
    // OIDs 0-1 and 4-5: a bit array of 1 byte from OID 0, the list's has 2.
    write("m4.msk", &[0, 0, 0, 9, 0b0000_1000, 0]);
    write("q.pal", b"DBLIST d1 d2\nOIDLIST m4.msk\n");
    assert_eq!(oids("q"), [0, 1, 4]);
    // OIDs 0-1 and 8-9: the bit array of the list's start and bytes, ANDed.
    write("m19.msk", &[0, 0, 0, 9, 0b0100_0000, 0b0100_0000]);
    write("r.pal", b"DBLIST d1 e2\nOIDLIST m19.msk\n");
    assert_eq!(oids("r"), [1, 9]);
    // A range that ends before the union's bit array (OIDs 5 and 7): NCBI clears bits below the
    // array and crashes where it builds the list (probes D1a_P, D1a_R); one that starts past the
    // array inside its byte keeps no OID (D1a_Q).
    write("c3.pal", b"DBLIST prot_v4\nFIRST_OID 6\nLAST_OID 6\n");
    write("c4.pal", b"DBLIST prot_v4\nFIRST_OID 8\nLAST_OID 8\n");
    write("pb.pal", b"DBLIST c3 c4\nFIRST_OID 1\nLAST_OID 3\n");
    let db = SeqDb::open(dir.join("pb").to_str().unwrap(), SeqType::Protein).unwrap();
    let error = db.build_oid_list().unwrap_err();
    assert!(error.ncbi_crashes(), "{error}");
    // The alias file under the name NCBI resolves it to, its links followed (`ncbi_dir`).
    assert!(
        error
            .to_string()
            .starts_with(&format!("{}:", ncbi_dir(&dir).join("pb.pal").display())),
        "{error}"
    );
    write("pa.pal", b"DBLIST c3 c4\nFIRST_OID 10\nLAST_OID 10\n");
    assert_eq!(oids("pa"), []);
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:709-719
// (cited at `SeqDbError::memory_map_message`): an OID list file that cannot be opened is NCBI's
// NCBI tests the whole message of a file it cannot map for "Too many open files", also a missing
// file's, which names its path (review B of line RG D1b-1, N2).
#[test]
fn a_memory_map_message_naming_too_many_open_files_is_ncbis_emfile_text() {
    let error = SeqDbError::MemoryMap(
        b"To be memory mapped the file must exist: '/x/Too many open files.msk'".to_vec(),
    );
    assert_eq!(
        error.ncbi_message().as_deref(),
        Some(b"Too many open files, please raise the open file limit".as_slice())
    );
    let message = error.ncbi_request_message().unwrap();
    assert!(throw_site(&message).is_none());
}

// A failed integrity check is a `CSeqDBException` that NCBI's guess of the type catches, and a
// refusal of LOSAT's is not (review B of line RG D1b-1, S1).
#[test]
fn integrity_errors_are_ncbis_seqdb_exceptions_and_refusals_are_not() {
    let integrity = SeqDbError::Integrity {
        path: PathBuf::from("h4.msk"),
        message: "header alone".to_string(),
        assert: Some(super::SeqDbAssert {
            cond: "start < end",
            file: "include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp",
            line: 128,
        }),
    };
    assert!(integrity.is_seqdb_exception());
    let exc = integrity.integrity_exception().unwrap();
    let text = String::from_utf8(exc.ncbi_what()).unwrap();
    assert!(text.contains("seqdbatlas.cpp\", line 77"), "{text}");
    assert!(text.contains("Validation failed: [start < end]"), "{text}");
    assert!(text.contains("seqdbfile.hpp:128"), "{text}");
    // The check whose NCBI text a frozen file holds keeps NCBI's text, which the report writes in
    // the word table's words; another check is `Validation failed: ` and its sentence.
    let what = String::from_utf8(exc.what()).unwrap();
    assert!(
        what.contains("Validation failed: a range of bytes read from a database file is empty"),
        "{what}"
    );
    assert!(!what.contains("[start < end]"), "{what}");
    let other = SeqDbError::Integrity {
        path: PathBuf::from("h4.msk"),
        message: "header alone".to_string(),
        assert: Some(super::SeqDbAssert {
            cond: "m_Length >= end",
            file: "include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp",
            line: 129,
        }),
    };
    let exc = other.integrity_exception().unwrap();
    let text = String::from_utf8(exc.ncbi_what()).unwrap();
    assert!(text.contains("Validation failed: header alone\n"), "{text}");
    assert!(!text.contains("[m_Length"), "{text}");
    assert!(!text.contains("seqdbfile.hpp"), "{text}");
    let refusal = SeqDbError::NcbiCrashes {
        path: PathBuf::from("e.msk"),
        message: "empty".to_string(),
    };
    assert!(!refusal.is_seqdb_exception());
    assert!(SeqDbError::MemoryMap(b"x".to_vec()).is_seqdb_exception());
}

// `CMemoryFile` text (probe S2 of review A of line RG D1b-1).
#[cfg(unix)]
#[test]
fn an_unreadable_oid_list_file_is_ncbis_memory_map_error() {
    use std::os::unix::fs::PermissionsExt;
    let dir = temp_dir("oidlist-perm");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let mask = dir.join("np.msk");
    std::fs::write(&mask, [0, 0, 0, 9, 0xFF, 0xC0]).unwrap();
    std::fs::set_permissions(&mask, std::fs::Permissions::from_mode(0o000)).unwrap();
    if std::fs::File::open(&mask).is_ok() {
        // A user that reads any file (root) cannot see the error.
        std::fs::set_permissions(&mask, std::fs::Permissions::from_mode(0o600)).unwrap();
        return;
    }
    std::fs::write(dir.join("np.pal"), b"DBLIST prot_v4\nOIDLIST np.msk\n").unwrap();
    let error = SeqDb::open(dir.join("np").to_str().unwrap(), SeqType::Protein).unwrap_err();
    // The list beside the alias file, in the directory NCBI names with its links followed
    // (seqdbalias.cpp:325-335, 2001-2005).
    let text = format!(
        "CMemoryFile: Cannot memory map file '{}':Permission denied",
        ncbi_dir(&dir).join("np.msk").display()
    );
    assert_eq!(error.ncbi_request_message().unwrap(), text.as_bytes());
    assert_eq!(
        error.ncbi_message().unwrap(),
        format!("Database memory map file error - {text}").as_bytes()
    );
    assert_eq!(
        error.ncbi_search_message(),
        Some("Database memory map file error")
    );
    let site = throw_site(text.as_bytes()).unwrap();
    assert_eq!(
        (site.line, site.function),
        (718, Some("ncbi::CSeqDBFileMemMap::Init"))
    );
    std::fs::set_permissions(&mask, std::fs::Permissions::from_mode(0o600)).unwrap();
}

#[test]
fn invalid_databases_give_ncbis_errors() {
    let error = open_error("alias_mixed", SeqType::Protein);
    assert!(
        matches!(&error, SeqDbError::MixedVersions { .. })
            && error.ncbi_message().as_deref() == Some(MIXED_VERSIONS.as_bytes()),
        "{error}"
    );
    let error = open_error("alias_loop_a", SeqType::Protein);
    assert!(
        matches!(&error, SeqDbError::Format { message, .. }
            if message == "Illegal configuration: DB alias files are mutually recursive."),
        "{error}"
    );
    let error = open_error("alias_empty", SeqType::Protein);
    assert!(
        matches!(&error, SeqDbError::NotFound(message)
            if message.starts_with(b"No database names were found in alias file [")),
        "{error}"
    );
    let error = open_error("alias_missing", SeqType::Protein);
    assert!(
        matches!(&error, SeqDbError::NotFound(message)
            if message.starts_with(b"Could not find volume or alias file (no_such_volume) referenced in alias file (")),
        "{error}"
    );
    let error = open_error("no_such_database", SeqType::Protein);
    assert!(
        matches!(&error, SeqDbError::NotFound(message)
            if message.starts_with(b"No alias or index file found for protein database [")),
        "{error}"
    );
    // A protein database asked for as nucleotide has no .nin file.
    let error = open_error("prot_v4", SeqType::Nucleotide);
    assert!(
        matches!(&error, SeqDbError::NotFound(message)
            if message.starts_with(b"No alias or index file found for nucleotide database [")),
        "{error}"
    );
}

#[test]
fn index_file_errors() {
    let path = fixture_dir().join("db/prot_v4.pin");
    let bytes = std::fs::read(&path).unwrap();
    let index = IndexFile::parse(&bytes, SeqType::Protein, &path).unwrap();
    assert_eq!(index.num_oids, 10);
    assert_eq!(index.volume_length, 801);
    assert_eq!(index.max_length().unwrap(), 300);
    assert_eq!(index.title, b"LOSAT seqdb fixture, protein, version 4");
    assert_eq!(index.sequence_range(0).unwrap(), (1, 63));
    assert_eq!(index.ambiguity_range(0).unwrap(), None);

    let message = |result: Result<IndexFile, SeqDbError>| match result {
        Err(SeqDbError::Format { message, .. }) => message,
        other => panic!("expected a format error, got {other:?}"),
    };
    assert_eq!(
        message(IndexFile::parse(&bytes, SeqType::Nucleotide, &path)),
        "Error: requested sequence type does not match DB."
    );
    let mut version3 = bytes.clone();
    version3[3] = 3;
    assert_eq!(
        message(IndexFile::parse(&version3, SeqType::Protein, &path)),
        "Error: Not a valid version 4 or 5 database."
    );
    // A 0-byte index has no page: NCBI maps it as a null pointer and crashes, LOSAT refuses it
    // (`SeqDbError::NcbiCrashes`, the one refusal of every reader); a 3-byte index reads zeros
    // from its first 4 KiB page and fails the version check; 20 bytes and len-1 read zero-filled
    // fields inside the 4 KiB page.
    assert!(matches!(
        IndexFile::parse(&bytes[..0], SeqType::Protein, &path),
        Err(SeqDbError::NcbiCrashes { message, .. })
            if message == "the index file has no bytes, which NCBI maps as a null pointer"
    ));
    assert_eq!(
        message(IndexFile::parse(&bytes[..3], SeqType::Protein, &path)),
        "Error: Not a valid version 4 or 5 database."
    );
    let cut20 = IndexFile::parse(&bytes[..20], SeqType::Protein, &path).unwrap();
    assert_eq!(cut20.num_oids, 0);
    let cutm1 = IndexFile::parse(&bytes[..bytes.len() - 1], SeqType::Protein, &path).unwrap();
    assert_eq!(cutm1.num_oids, 10);
    // An index whose offset arrays pass the mapped 4 KiB page opens, as NCBI's constructor reads
    // none of them (line RG item T8k); an entry past the page is refused where it is read.
    let mut past_page = bytes.clone();
    // num_oids is right after version (4), seqtype (4), title (4+39), date (4+25) -> offset 80.
    let num_oids_at = 4 + 4 + (4 + index.title.len()) + (4 + index.date.len());
    past_page[num_oids_at..num_oids_at + 4].copy_from_slice(&2000u32.to_be_bytes());
    let past = IndexFile::parse(&past_page, SeqType::Protein, &path).unwrap();
    assert_eq!(past.num_oids, 2000);
    // The header array starts at 96: its entries up to 999 lie inside the page.
    assert_eq!(
        past.header_range(0).unwrap(),
        index.header_range(0).unwrap()
    );
    let refused = |result: Result<(u64, u64), SeqDbError>, at: u64| match result {
        Err(SeqDbError::Unsupported { message, .. }) => assert_eq!(
            message,
            format!(
                "the index file ends inside its offset arrays (8 bytes wanted at offset {at}, \
                 the file has 184 bytes) and NCBI BLAST+'s mapping of it ends at 4096: NCBI \
                 reads memory past its mapping there, whose bytes, or whether NCBI faults, \
                 depend on its memory map"
            )
        ),
        other => panic!("{other:?}"),
    };
    refused(past.header_range(999), 4092);
    refused(past.sequence_range(0), 8100);
    // Offsets that go backwards are accepted by CSeqDBIdxFile and returned as stored.
    let mut backwards = bytes.clone();
    let last = backwards.len() - 4;
    backwards[last..].copy_from_slice(&0u32.to_be_bytes());
    let backwards_idx = IndexFile::parse(&backwards, SeqType::Protein, &path).unwrap();
    let (start, end) = backwards_idx.sequence_range(9).unwrap();
    assert!(end < start, "expected end < start, got ({start}, {end})");

    let path = fixture_dir().join("db/nucl_v5.nin");
    let bytes = std::fs::read(&path).unwrap();
    let index = IndexFile::parse(&bytes, SeqType::Nucleotide, &path).unwrap();
    assert_eq!(index.version, 5);
    assert_eq!(index.lmdb_file.as_deref(), Some(b"nucl_v5.ndb".as_slice()));
    assert_eq!(index.sequence_range(0).unwrap(), (1, 12));
    assert_eq!(index.ambiguity_range(0).unwrap(), Some((12, 12)));
}

fn temp_dir(tag: &str) -> crate::utils::test_dir::TempDir {
    crate::utils::test_dir::TempDir::unique(&format!("seqdb-{tag}"))
}

fn copy_database(name: &str, exts: &[&str], dir: &Path) {
    for ext in exts {
        let file = format!("{name}.{ext}");
        std::fs::copy(fixture_dir().join("db").join(&file), dir.join(&file)).unwrap();
    }
}

// The lengths of a whole volume from one read of the offsets are those of one read for each
// sequence, and offsets that are not in order give the same error.
#[test]
fn the_lengths_of_a_volume_are_those_of_each_protein() {
    let dir = temp_dir("lengths");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let pin = dir.join("prot_v4.pin");
    let whole = std::fs::read(&pin).unwrap();
    let ends_at = |oid: usize| whole.len() - 4 * (11 - oid);
    let compare = || {
        let db = SeqDb::open(dir.join("prot_v4").to_str().unwrap(), SeqType::Protein).unwrap();
        let volume = &db.volumes()[0];
        let each: Result<Vec<u32>, String> = (0..volume.num_oids())
            .map(|oid| {
                volume
                    .protein_length(oid)
                    .map_err(|error| error.to_string())
            })
            .collect();
        let lengths = volume.protein_lengths().map_err(|error| error.to_string());
        assert_eq!(lengths, each);
        lengths
    };
    let lengths = compare().unwrap();
    assert_eq!((lengths.len(), lengths.iter().sum::<u32>()), (10, 801));
    for oid in [1, 4, 10] {
        let mut bytes = whole.clone();
        bytes[ends_at(oid)..ends_at(oid) + 4].copy_from_slice(&0u32.to_be_bytes());
        std::fs::write(&pin, bytes).unwrap();
        compare().unwrap_err();
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:369-374
/// `makeprofiledb -index true` deletes its `.pog`, so a version 5 database of parsed Seq-ids keeps
/// `.pos` alone, which counts as an index of Seq-ids (`SeqDb::has_seqid_index`); a database without
/// one has none.
#[test]
fn a_version_5_string_index_alone_is_an_index_of_seqids() {
    let dir = temp_dir("pos");
    let name = dir.join("psort_h2").to_str().unwrap().to_string();
    let ids = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids");
    let index = || {
        let db = SeqDb::open(&name, SeqType::Protein).unwrap();
        db.has_seqid_index()
    };
    for ext in ["pin", "psq", "phr", "pdb", "pot", "ptf", "pto"] {
        let file = format!("psort_h2.{ext}");
        std::fs::copy(ids.join(&file), dir.join(&file)).unwrap();
    }
    assert!(!index());
    for ext in ["pos", "pog"] {
        let file = dir.join(format!("psort_h2.{ext}"));
        std::fs::copy(ids.join(format!("psort_h2.{ext}")), &file).unwrap();
        assert!(index(), "{ext}");
        std::fs::remove_file(&file).unwrap();
    }
}

#[test]
fn column_files_and_missing_files() {
    let dir = temp_dir("files");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let name = dir.join("prot_v4").to_str().unwrap().to_string();
    assert!(SeqDb::open(&name, SeqType::Protein).is_ok());

    // A column file (mask data), here not even a column index: not read when the database is
    // opened (`CSeqDBVol::x_OpenAllColumns` runs for the column readers only, `mask_tests.rs`
    // `a_search_reads_no_column_file`).
    std::fs::write(dir.join("prot_v4.paa"), b"column").unwrap();
    assert!(SeqDb::open(&name, SeqType::Protein).is_ok());
    std::fs::remove_file(dir.join("prot_v4.paa")).unwrap();

    // No sequence file: the database opens (its headers are read) and the
    // first block read gives NCBI's message.
    std::fs::remove_file(dir.join("prot_v4.psq")).unwrap();
    {
        let db = SeqDb::open(&name, SeqType::Protein).unwrap();
        let error = db.read_sequence(0).unwrap_err();
        assert!(
            matches!(&error, SeqDbError::NotFound(message)
                if message.starts_with(b"Error: File (") && message.ends_with(b"prot_v4.psq) not found.")),
            "{error}"
        );
    }

    // A sequence file cut short inside its last 4 KiB page reads zero-filled bytes, matching
    // NCBI's memory-mapped page; a range past the mapped 4 KiB page gives a format error.
    copy_database("prot_v4", &["psq"], &dir);
    let whole = std::fs::read(dir.join("prot_v4.psq")).unwrap();
    std::fs::write(dir.join("prot_v4.psq"), &whole[..whole.len() - 5]).unwrap();
    {
        let db = SeqDb::open(&name, SeqType::Protein).unwrap();
        assert!(db.read_sequence(0).is_ok());
        let seq9 = db.read_sequence(9).unwrap();
        assert!(seq9.protein(0).ends_with(&[0, 0, 0, 0]));
    }
    let mut pin = std::fs::read(dir.join("prot_v4.pin")).unwrap();
    let last = pin.len() - 4;
    pin[last..].copy_from_slice(&8192u32.to_be_bytes());
    std::fs::write(dir.join("prot_v4.pin"), &pin).unwrap();
    {
        let db = SeqDb::open(&name, SeqType::Protein).unwrap();
        assert!(matches!(
            db.read_sequence(9),
            Err(SeqDbError::Format { message, .. }) if message.contains("passes the end of the file")
        ));
    }
    // The databases are closed before their files are removed (Windows).
}

#[test]
fn an_alias_that_names_itself_reads_the_volume_beside_it() {
    // DBLIST naming the alias file's own name means the volume of that name
    // (seqdbalias.cpp:774-803), as in NCBI's own "nt.nal".
    let dir = temp_dir("self");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    std::fs::write(
        dir.join("prot_v4.pal"),
        b"TITLE through the alias\nDBLIST prot_v4\n",
    )
    .unwrap();
    {
        let db = SeqDb::open(dir.join("prot_v4").to_str().unwrap(), SeqType::Protein).unwrap();
        assert_eq!(db.title(), b"through the alias");
        assert_eq!(db.num_seqs(), 10);
    }
}

// NCBI keeps the values in a `map<string, string>` (`m_Values`, seqdbalias.hpp:938): the pairs
// in the order of their keys' bytes.
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:400-449
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:689-710
// NCBI reads the bytes of an alias file as they are (`std::string`): a NUL byte or a byte that
// is not UTF-8 stays in a name or a value, a carriage return ends a line as a newline does
// (`SEQDB_ISEOL`, seqdbgeneral.hpp:192), and a line of one NUL byte is a key without a value.
#[test]
fn alias_lines_keep_the_bytes_that_are_not_text() {
    let values = test_read_values(b"K\x00ey v\x00al\xff \rK\xfe\t1\n\x00\n\xffDBLIST x\r\r");
    let pairs: Vec<(&[u8], &[u8])> = values
        .iter()
        .map(|(k, v)| (k.as_slice(), v.as_slice()))
        .collect();
    assert_eq!(
        pairs,
        [
            (b"\x00".as_slice(), b"".as_slice()),
            (b"K\x00ey".as_slice(), b"v\x00al\xff".as_slice()),
            (b"K\xfe".as_slice(), b"1".as_slice()),
            (b"\xffDBLIST".as_slice(), b"x".as_slice()),
        ]
    );
}

// RL4 s48 (2026-12-10): a large file that is not an alias file (a running program read as the
// alias file of `blastdb_aliastool -logfile`) has many lines whose first words differ. A search
// through the keys read so far for each line made the read take the square of the lines (a
// debug build: 1 MiB of such lines 25.7 s, 16 MiB of random bytes 57.2 s); NCBI's map
// (`m_Values`, seqdbalias.cpp:446-449) takes O(log n) a line, and LOSAT's match of each key with
// the keys it reads one step a line. 400,000 distinct keys take well under a second this way in a
// test build, and the square search 8e10 comparisons, minutes on any machine (100,000 took
// 8.3 s): the bound is that far from both. The last `DBLIST` is the one kept.
#[test]
fn a_large_file_of_distinct_keys_is_read_without_a_search_per_line() {
    let lines = 400_000u32;
    let mut bytes = Vec::with_capacity(lines as usize * 11 + 18);
    for i in 0..lines {
        bytes.extend_from_slice(format!("K{i:09}\n").as_bytes());
        if i == lines / 2 {
            bytes.extend_from_slice(b"DBLIST a\n");
        }
    }
    bytes.extend_from_slice(b"DBLIST b\n");
    let start = std::time::Instant::now();
    let dblist = test_read_value(&bytes, b"DBLIST");
    let took = start.elapsed();
    assert_eq!(dblist.as_deref(), Some(b"b".as_slice()));
    assert_eq!(test_read_value(&bytes, b"K000123456"), None);
    assert!(took < std::time::Duration::from_secs(30), "{took:?}");
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:740-752
// A file of random bytes given as an alias file names no database: NCBI's
// `No database names were found in alias file [<path>].`
#[test]
fn a_file_of_random_bytes_as_an_alias_file_names_no_database() {
    let dir = temp_dir("alias-random");
    let mut random = Random::xorshift(0x2545_f491_4f6c_dd1d);
    let bytes: Vec<u8> = (0..65_536).map(|_| (random.next() >> 24) as u8).collect();
    let bytes: Vec<u8> = [b"#\x00\r".as_slice(), &bytes].concat();
    std::fs::write(dir.join("junk.nal"), &bytes).unwrap();
    let name = dir.join("junk");
    let name = name.to_str().unwrap();
    let error = match SeqDb::open(name, SeqType::Nucleotide) {
        Ok(_) => panic!("junk opened"),
        Err(error) => error,
    };
    let expected = format!(
        "No database names were found in alias file [{}].",
        ncbi_dir(&dir).join("junk").display()
    );
    assert!(
        matches!(&error, SeqDbError::NotFound(message) if message == expected.as_bytes()),
        "{error}"
    );
}

#[test]
fn alias_lines_are_read_as_ncbi_reads_them() {
    let values = test_read_values(
        b"#comment\n  # indented comment\nTITLE  a\ttitle \t\n\n\tignored line\nDBLIST \"a b\" c\r\nKEY\nTITLE again\n",
    );
    let pairs: Vec<(&[u8], &[u8])> = values
        .iter()
        .map(|(k, v)| (k.as_slice(), v.as_slice()))
        .collect();
    assert_eq!(
        pairs,
        [
            (b"DBLIST".as_slice(), b"\"a b\" c".as_slice()),
            (b"KEY".as_slice(), b"".as_slice()),
            (b"TITLE".as_slice(), b"again".as_slice()),
        ]
    );
    assert_eq!(
        split_quoted(b"one \"two words\"  three\"four\" five", false),
        [b"one".as_slice(), b"two words", b"three", b"four", b"five"]
    );
    assert!(split_quoted(b"  ", false).is_empty());
    assert_eq!(
        split_quoted(b"\"open quote", false),
        [b"open quote".as_slice()]
    );
    // The reports keep the quotes (`SeqDB_SplitQuoted` with true), and NCBI's step of `i` past a
    // closing quote also skips the byte after it.
    assert_eq!(
        split_quoted(b"\"a b\" \"c\"", true),
        [b"\"a b\"".as_slice(), b"\"c\""]
    );
    assert_eq!(split_quoted(b"\"a\"b c", true), [b"\"a\"".as_slice(), b"c"]);
    assert_eq!(split_quoted(b"x\"open", true), [b"x".as_slice(), b"\"open"]);
    // The names the reports open alone: white space at their ends dropped, empty ones left
    // out (probe DI-8f K01, K02: `<db>` of XML2).
    assert_eq!(
        super::alias::report_names(b" db/n5t  db/nc5 "),
        [b"db/n5t".to_vec(), b"db/nc5".to_vec()]
    );
    assert_eq!(
        super::alias::report_names(b"\"db/n5t\" \"db/nc5\""),
        [b"\"db/n5t\"".to_vec(), b"\"db/nc5\"".to_vec()]
    );
    assert_eq!(
        super::alias::report_names(b"a\t b"),
        [b"a".to_vec(), b"b".to_vec()]
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
#[test]
fn a_list_of_names_is_split_at_spaces_and_double_quotes() {
    let rows: [(&[u8], &[&[u8]]); 11] = [
        (b"", &[]),
        (b"a.fa", &[b"a.fa"]),
        (b"a.fa b.fa", &[b"a.fa", b"b.fa"]),
        (b"  a.fa  ", &[b"a.fa"]),
        (b"\"a b.fa\"", &[b"a b.fa"]),
        (b"\"a b.fa\" c.fa", &[b"a b.fa", b"c.fa"]),
        // A quote ends the name before it: no name has a quoted and an unquoted part.
        (b"a\"b c\"", &[b"a", b"b c"]),
        (b"\"b c\"a", &[b"b c", b"a"]),
        (b"a\"\"b", &[b"a", b"b"]),
        // No other white space splits, and a name need not be UTF-8.
        (b"a\tb c", &[b"a\tb", b"c"]),
        (b"d\xe9 e", &[b"d\xe9", b"e"]),
    ];
    for (list, names) in rows {
        assert_eq!(split_quoted(list, false), names, "{}", list.escape_ascii());
    }
}

/// BER bytes of one `Blast-def-line-set` with one definition line.
fn defline_record(title: &[u8], seqid: &[u8]) -> Vec<u8> {
    let mut record = vec![0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a];
    if title.len() < 128 {
        record.push(title.len() as u8);
    } else {
        record.extend_from_slice(&[0x82, (title.len() >> 8) as u8, title.len() as u8]);
    }
    record.extend_from_slice(title);
    record.extend_from_slice(&[0, 0, 0xa1, 0x80, 0x30, 0x80]);
    record.extend_from_slice(seqid);
    record.extend_from_slice(&[0, 0, 0, 0, 0xa2, 0x80, 0x02, 0x01, 0x00, 0, 0, 0, 0, 0, 0]);
    record
}

fn bl_ord_id(integer: &[u8]) -> Vec<u8> {
    let mut seqid = vec![0xaa, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x09];
    seqid.extend_from_slice(b"BL_ORD_ID");
    seqid.extend_from_slice(&[0, 0, 0xa1, 0x80, 0xa0, 0x80, 0x02, integer.len() as u8]);
    seqid.extend_from_slice(integer);
    seqid.extend_from_slice(&[0, 0, 0, 0, 0, 0, 0, 0]);
    seqid
}

/// The taxid of a definition line is skipped by `decode_defline_set` and read apart by
/// `decode_defline_taxids` (the XML2 and JSON formats write it).
#[test]
fn the_taxid_of_a_definition_line_is_read_apart() {
    let path = Path::new("test.phr");
    let plain = defline_record(b"t1 title", &bl_ord_id(&[0x05]));
    // `taxid [2] INTEGER` 0, then 9606 (0x2586), then a negative value read as it is
    let mut tagged = Vec::new();
    for (taxid, bytes) in [(0, vec![0x00]), (9606, vec![0x25, 0x86]), (-1, vec![0xff])] {
        let mut record = plain.clone();
        let at = record
            .windows(5)
            .position(|window| window == [0xa2, 0x80, 0x02, 0x01, 0x00])
            .unwrap();
        let mut member = vec![0xa2, 0x80, 0x02, bytes.len() as u8];
        member.extend_from_slice(&bytes);
        record.splice(at..at + 5, member);
        tagged.push((taxid, record));
    }
    for (taxid, record) in &tagged {
        assert_eq!(decode_defline_taxids(record, path, 5).unwrap(), [*taxid]);
        // the title and ordinal id are read the same, and the default decode leaves the taxid 0
        let deflines = decode_defline_set(record, path, 5).unwrap();
        assert_eq!(deflines[0].title, b"t1 title");
        assert_eq!(deflines[0].volume_ordinal, 5);
        assert_eq!(deflines[0].taxid, 0);
    }
    // a definition line without the member
    let mut record = defline_record(b"t1", &bl_ord_id(&[0x05]));
    let at = record
        .windows(5)
        .position(|window| window == [0xa2, 0x80, 0x02, 0x01, 0x00])
        .unwrap();
    record.drain(at..at + 7);
    assert_eq!(decode_defline_taxids(&record, path, 5).unwrap(), [0]);
}

/// NCBI's Seq-align builder takes the ids of every definition line and makes no Seq-align of a
/// sequence whose lines hold none (`holds_a_seqid`, line RG D1c-1c-b): the walk stops at the
/// first Seq-id, wherever its line is, and skips the other members by their lengths.
#[test]
fn a_record_holds_a_seqid_where_any_line_has_one() {
    let path = Path::new("test.phr");
    let with_id = defline_record(b"a title", &bl_ord_id(&[0x05]));
    let without = defline_record(b"no id", &[]);
    assert!(holds_a_seqid(&with_id, path).unwrap());
    assert!(!holds_a_seqid(&without, path).unwrap());
    // Two lines in one set: the inner `Blast-def-line` of each record, either order.
    let line = |record: &[u8]| record[2..record.len() - 2].to_vec();
    let set = |lines: &[&[u8]]| {
        let mut record = vec![0x30, 0x80];
        for one in lines {
            record.extend_from_slice(&line(one));
        }
        record.extend_from_slice(&[0, 0]);
        record
    };
    assert!(holds_a_seqid(&set(&[&without, &with_id]), path).unwrap());
    assert!(holds_a_seqid(&set(&[&with_id, &without]), path).unwrap());
    assert!(!holds_a_seqid(&set(&[&without, &without]), path).unwrap());
    // A line without a title member; definite lengths (NCBI reads both forms).
    assert!(!holds_a_seqid(&[0x30, 0x06, 0x30, 0x04, 0xa1, 0x02, 0x30, 0x00], path).unwrap());
    assert!(holds_a_seqid(
        &[0x30, 0x0b, 0x30, 0x09, 0xa1, 0x07, 0x30, 0x05, 0xab, 0x03, 0x02, 0x01, 0x07],
        path
    )
    .unwrap());
    // A line without its mandatory `seqid` member (a title only; a title and then a taxid; no
    // member) or with a member out of order fails NCBI's read check: the full read reports it,
    // so the walk counts it as holding one, even after a line whose list is empty.
    let title_only = [
        0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x01, b't', 0, 0, 0, 0, 0, 0,
    ];
    assert!(holds_a_seqid(&title_only, path).unwrap());
    assert!(holds_a_seqid(&set(&[&without, &title_only]), path).unwrap());
    let title_taxid = [
        0x30, 0x0c, 0x30, 0x0a, 0xa0, 0x03, 0x1a, 0x01, b't', 0xa2, 0x03, 0x02, 0x01, 0x07,
    ];
    assert!(holds_a_seqid(&title_taxid, path).unwrap());
    assert!(holds_a_seqid(&[0x30, 0x02, 0x30, 0x00], path).unwrap());
    let taxid_then_ids = [
        0x30, 0x0b, 0x30, 0x09, 0xa2, 0x03, 0x02, 0x01, 0x07, 0xa1, 0x02, 0x30, 0x00,
    ];
    assert!(holds_a_seqid(&taxid_then_ids, path).unwrap());
    // An empty record is read as before; one cut short is the reader's error.
    assert!(holds_a_seqid(&[], path).unwrap());
    assert!(holds_a_seqid(&without[..without.len() - 4], path).is_err());
}

#[test]
fn header_records_are_decoded() {
    let path = Path::new("test.phr");
    let decode = |record: &[u8]| decode_defline_set(record, path, 0);

    // The first record of the fixture, byte for byte.
    let fixture = std::fs::read(fixture_dir().join("db/prot_v4.phr")).unwrap();
    let first = defline_record(b"p01 first protein [Test organism]", &bl_ord_id(&[0]));
    assert_eq!(&fixture[..first.len()], first.as_slice());
    let deflines = decode(&first).unwrap();
    assert_eq!(deflines.len(), 1);
    assert_eq!(deflines[0].title, b"p01 first protein [Test organism]");
    assert_eq!(deflines[0].volume_ordinal, 0);

    // Ordinal ids of one to four content bytes; a long title (two length bytes).
    for (integer, value) in [
        (vec![0x7f], 127u32),
        (vec![0x00, 0x80], 128),
        (vec![0x01, 0x00, 0x00], 65_536),
        (vec![0x7f, 0xff, 0xff, 0xff], i32::MAX as u32),
    ] {
        let title = vec![b't'; 300];
        let record = defline_record(&title, &bl_ord_id(&integer));
        let deflines = decode_defline_set(&record, path, value).unwrap();
        assert_eq!(deflines[0].volume_ordinal, value);
        assert_eq!(deflines[0].title, title);
    }
    assert!(decode(&[]).unwrap().is_empty());

    // Definite lengths for the constructed values (NCBI reads both forms).
    // The db is "BL", not "BL_ORD_ID": a parsed Seq-id.
    let definite = [
        0x30, 0x1c, 0x30, 0x1a, 0xa0, 0x03, 0x1a, 0x01, b'x', 0xa1, 0x13, 0x30, 0x11, 0xaa, 0x0f,
        0x30, 0x0d, 0xa0, 0x04, 0x1a, 0x02, b'B', b'L', 0xa1, 0x05, 0xa0, 0x03, 0x02, 0x01, 0x07,
    ];
    assert!(matches!(
        decode(&definite),
        Err(SeqDbError::Unsupported { .. })
    ));

    // A local id (makeblastdb -parse_seqids): unsupported, not a format error.
    let local = [
        0xa0, 0x80, 0xa1, 0x80, 0x1a, 0x03, b'p', b'0', b'1', 0, 0, 0, 0,
    ];
    assert!(matches!(
        decode(&defline_record(b"title", &local)),
        Err(SeqDbError::Unsupported { .. })
    ));
    // Two ids in one definition line: unsupported.
    let mut two = bl_ord_id(&[1]);
    two.extend_from_slice(&bl_ord_id(&[2]));
    assert!(matches!(
        decode(&defline_record(b"title", &two)),
        Err(SeqDbError::Unsupported { .. })
    ));
    // The id of another number than the sequence's in the volume: a FASTA id that makeblastdb
    // -parse_seqids stored as written, unsupported (a parsed Seq-id) whatever the other number.
    for (stored, oid) in [(5u8, 3u32), (3, 5), (0, 1), (1, 0)] {
        let record = defline_record(b"title", &bl_ord_id(&[stored]));
        assert!(decode_defline_set(&record, path, u32::from(stored)).is_ok());
        let error = decode_defline_set(&record, path, oid).unwrap_err();
        assert!(error.is_parsed_seqids(), "{stored} at {oid}: {error}");
        assert!(decode_defline_taxids(&record, path, oid)
            .unwrap_err()
            .is_parsed_seqids());
    }
    // A record with bytes after the set and such an id is a parsed one here; the bytes after the
    // set are not read, as NCBI's `EndOfRead` does not (line RG item T5d).
    let mut trailing = defline_record(b"title", &bl_ord_id(&[5]));
    trailing.push(0);
    assert!(decode_defline_set(&trailing, path, 0)
        .unwrap_err()
        .is_parsed_seqids());
    assert!(decode_defline_set(&trailing, path, 5).is_ok());
    // A negative ordinal id, a cut record, bytes after the record.
    assert!(matches!(
        decode(&defline_record(b"title", &bl_ord_id(&[0xff]))),
        Err(SeqDbError::Format { .. })
    ));
    // A cut record is NCBI's error of its stream's end (`HandleEOF`, line RG item T5d).
    for cut in 1..first.len() {
        assert!(
            matches!(decode(&first[..cut]), Err(SeqDbError::Ncbi(_))),
            "record cut at {cut}"
        );
    }
    let mut trailing = first.clone();
    trailing.push(0);
    assert_eq!(decode(&trailing).unwrap(), decode(&first).unwrap());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:117-139
// (`alias::gi_mask_list`).
/// `MASKLIST` in the alias file of a database given as one name makes its filtering algorithms
/// the GI masks it names (ids 0 to N-1 in its order, no file read before one is asked for); over
/// it in another alias file, or with the database named twice, it is passed over.
#[test]
fn masklist_names_the_gi_masks_of_a_database_of_one_name() {
    let dir = temp_dir("masklist");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    std::fs::write(
        dir.join("gm.pal"),
        "TITLE t\nDBLIST prot_v4\nMASKLIST a b \n",
    )
    .unwrap();
    std::fs::write(dir.join("over.pal"), "TITLE o\nDBLIST gm\n").unwrap();
    let name = dir.join("gm").to_str().unwrap().to_string();
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.ids(), vec![0, 1]);
    assert_eq!(algorithms.id_of(b"b"), Ok(1));
    let table = "\nAvailable filtering algorithm(s):\n\nAlgorithm ID  Algorithm name                          \n    0         a                                       \n    1         b                                       \n";
    assert_eq!(
        algorithms.id_of(b"dust"),
        Err(format!("Filtering algorithm dust does not exist.\n{table}").into_bytes())
    );
    // The files are looked for along the search path (here the current directory), where
    // there are none.
    let error = algorithms.details(0).unwrap_err();
    assert_eq!(
        error.ncbi_message().as_deref(),
        Some(b"Could not open gi-mask index files.".as_slice())
    );
    match algorithms.details(2).unwrap_err() {
        SeqDbError::Range(text) => {
            assert_eq!(
                text,
                format!("Filtering algorithm ID 2 does not exist.\n{table}")
            )
        }
        other => panic!("{other}"),
    }
    let over = dir.join("over").to_str().unwrap().to_string();
    let twice = format!("{name} {name}");
    for passed_over in [over.as_str(), twice.as_str()] {
        let db = SeqDb::open(passed_over, SeqType::Protein).unwrap();
        assert!(
            db.mask_algorithms().unwrap().ids().is_empty(),
            "{passed_over}"
        );
    }
}

/// A `MASKLIST` name that is not UTF-8 is its bytes, as NCBI's `std::string` is: the name finds
/// its id, and NCBI's names table keeps its bytes, padded to 40 bytes (item K10a of line RG; the
/// files of such a name: `tests/non_utf8_names`, `K10_bd_gimask_*`).
#[test]
fn a_masklist_name_not_utf8_is_read_by_its_bytes() {
    let dir = temp_dir("masklist-bytes");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    std::fs::write(
        dir.join("gm.pal"),
        b"TITLE t\nDBLIST prot_v4\nMASKLIST a \xff\n".as_slice(),
    )
    .unwrap();
    let name = dir.join("gm").to_str().unwrap().to_string();
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    assert_eq!(db.num_seqs(), 10);
    let algorithms = db.mask_algorithms().unwrap();
    assert_eq!(algorithms.ids(), vec![0, 1]);
    assert_eq!(algorithms.id_of(b"\xff"), Ok(1));
    let table = [
        b"\nAvailable filtering algorithm(s):\n\nAlgorithm ID  Algorithm name".as_slice(),
        &[b' '; 26],
        b"\n    0         a",
        &[b' '; 39],
        b"\n    1         \xff",
        &[b' '; 39],
        b"\n",
    ]
    .concat();
    assert_eq!(
        algorithms.id_of(b"dust"),
        Err([
            b"Filtering algorithm dust does not exist.\n".as_slice(),
            &table
        ]
        .concat())
    );
}

#[test]
fn alias_filter_keys_open_or_refuse_as_ncbi() {
    let dir = temp_dir("keys");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    copy_database("prot_v5", &["pin", "psq", "phr", "pdb"], &dir);
    let name = dir.join("keyed").to_str().unwrap().to_string();
    // The id lists are read: a missing file is NCBI's memory map error (its path has `/` on
    // Windows too, `oid_list::not_a_file`), and a version 4 database reads no TAXIDLIST (it
    // still makes NCBI scan the totals).
    for key in ["GILIST", "TILIST", "SEQIDLIST"] {
        std::fs::write(
            dir.join("keyed.pal"),
            format!("TITLE t\nDBLIST prot_v4\n{key} 1\n"),
        )
        .unwrap();
        let error = SeqDb::open(&name, SeqType::Protein).unwrap_err();
        assert!(
            matches!(&error, SeqDbError::MemoryMap(message)
                if String::from_utf8_lossy(message).ends_with("/1'")),
            "{key}: {error}"
        );
    }
    std::fs::write(
        dir.join("keyed.pal"),
        "TITLE t\nDBLIST prot_v4\nTAXIDLIST 1\n",
    )
    .unwrap();
    assert_eq!(SeqDb::open(&name, SeqType::Protein).unwrap().num_seqs(), 10);
    // On a version 5 database, GILIST, TILIST, SEQIDLIST and TAXIDLIST are all read (a missing
    // file is NCBI's memory map error).
    let name_v5 = dir.join("keyed_v5").to_str().unwrap().to_string();
    for key in ["GILIST", "TILIST"] {
        std::fs::write(
            dir.join("keyed_v5.pal"),
            format!("TITLE t\nDBLIST prot_v5\n{key} 1\n"),
        )
        .unwrap();
        let error = SeqDb::open(&name_v5, SeqType::Protein).unwrap_err();
        assert!(
            matches!(&error, SeqDbError::MemoryMap(message)
                if String::from_utf8_lossy(message).ends_with("/1'")),
            "v5 {key}: {error}"
        );
    }
    for key in ["SEQIDLIST", "TAXIDLIST"] {
        std::fs::write(
            dir.join("keyed_v5.pal"),
            format!("TITLE t\nDBLIST prot_v5\n{key} 1\n"),
        )
        .unwrap();
        let error = SeqDb::open(&name_v5, SeqType::Protein).unwrap_err();
        assert!(
            matches!(&error, SeqDbError::Ncbi(_)) && error.to_string().ends_with("/1'"),
            "v5 {key}: {error}"
        );
    }
    // MASKLIST is read (the GI-indexed masks, `gi_mask_list`); MEMB_BIT is read on both v4 and
    // v5 and enables definition-line filtering (`drops_lineless_hits`) when non-zero.
    for (alias_file, db_name, base) in [
        ("keyed.pal", &name, "prot_v4"),
        ("keyed_v5.pal", &name_v5, "prot_v5"),
    ] {
        for (bit, drops) in [(1, true), (0, false)] {
            std::fs::write(
                dir.join(alias_file),
                format!("TITLE t\nDBLIST {base}\nMEMB_BIT {bit}\n"),
            )
            .unwrap();
            let db = SeqDb::open(db_name, SeqType::Protein).unwrap();
            assert_eq!(db.num_seqs(), 10);
            assert_eq!(db.drops_lineless_hits(), drops);
        }
    }
    // Keys NCBI's CSeqDB does not apply are ignored: an unknown key, MAX_SEQ_LENGTH and
    // VDBLIST.
    std::fs::write(
        dir.join("keyed.pal"),
        b"TITLE t\nDBLIST prot_v4\nMAX_SEQ_LENGTH 5\nSOME_KEY x\nVDBLIST SRR1\n",
    )
    .unwrap();
    assert_eq!(
        SeqDb::open(&name, SeqType::Protein)
            .unwrap()
            .max_length()
            .unwrap(),
        300
    );

    // A repeated key takes the later value (seqdbalias.cpp:446-449).
    std::fs::write(
        dir.join("keyed.pal"),
        b"TITLE t\nDBLIST prot_v4\nNSEQ 99\nLENGTH 801\nNSEQ 10\n",
    )
    .unwrap();
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    assert_eq!((db.ncbi_num_seqs(), db.total_length()), (10, 801));

    // A group alias file in the directory: rejected for an alias file and for
    // a plain volume alike.
    std::fs::write(dir.join("index.alx"), b"ALIAS_FILE keyed.pal\n").unwrap();
    for database in ["keyed", "prot_v4"] {
        let error =
            SeqDb::open(dir.join(database).to_str().unwrap(), SeqType::Protein).unwrap_err();
        assert!(
            matches!(&error, SeqDbError::Unsupported { message, .. } if message.contains("group alias file")),
            "{database}: {error}"
        );
    }
}

#[test]
fn a_name_is_a_list_as_for_ncbi() {
    let prot_v4 = db_name("prot_v4");
    // Double quotes keep one name together and are removed.
    let quoted = format!("\"{prot_v4}\"");
    assert_eq!(
        SeqDb::open(&quoted, SeqType::Protein).unwrap().num_seqs(),
        10
    );
    // Two names: the databases of both are searched as one, and the reports keep one record
    // per name in the order of the list (DI-8 DECISIONS 29).
    let prot_old = db_name("prot_old");
    let alone = |name: &str| {
        let db = SeqDb::open(name, SeqType::Protein).unwrap();
        db.read_name_records(name.as_bytes(), false).unwrap();
        db
    };
    // What the reports show of a record (its table is read only with masks).
    let shown = |records: &[super::NameRecord]| {
        records
            .iter()
            .map(|record| {
                assert!(record.mask_algorithms.is_none());
                (
                    record.name.clone(),
                    record.title.clone(),
                    record.date.clone(),
                    record.num_seqs,
                    record.total_length,
                )
            })
            .collect::<Vec<_>>()
    };
    let (v4, old) = (alone(&prot_v4), alone(&prot_old));
    for (list, first, second) in [
        (format!("{prot_v4} {prot_old}"), &v4, &old),
        (format!("{prot_old} {prot_v4}"), &old, &v4),
    ] {
        let both = alone(&list);
        assert_eq!(both.num_seqs(), v4.num_seqs() + old.num_seqs(), "{list}");
        assert_eq!(
            both.total_length(),
            v4.total_length() + old.total_length(),
            "{list}"
        );
        assert_eq!(
            shown(both.name_records()),
            [shown(first.name_records()), shown(second.name_records())].concat(),
            "{list}"
        );
    }
    // The same name twice: its volume is opened (and searched) once, the reports show it
    // twice (probe DI-8f P25, F38).
    let twice = alone(&format!("{prot_v4} {prot_v4}"));
    assert_eq!(twice.num_seqs(), v4.num_seqs());
    assert_eq!(twice.name_records().len(), 2);
    assert_eq!(shown(&twice.name_records()[1..]), shown(v4.name_records()));
    // A quoted name keeps its quotes in its record (`GetBlastDbInfo` splits with them).
    let quoted_db = alone(&quoted);
    assert_eq!(quoted_db.name_records()[0].name, quoted.as_bytes());
    let error = SeqDb::open("  ", SeqType::Protein).unwrap_err();
    assert!(
        matches!(&error, SeqDbError::NotFound(message)
            if message == b"No database names were passed to CSeqDB::CSeqDB()."),
        "{error}"
    );
}

/// One database name is a path taken as it is: a space or a double quote in
/// it does not split it (the entry point of `losat makeblastdb`, whose output name
/// is one name).
#[test]
fn one_name_is_not_a_list() {
    let mut names = vec!["my data"];
    if cfg!(unix) {
        names.push("q\"d");
    }
    for name in names {
        let root = temp_dir("one-name");
        let dir = root.join(name);
        std::fs::create_dir_all(&dir).unwrap();
        copy_database("prot_v4", &["pin", "phr", "psq"], &dir);
        let path = dir.join("prot_v4").to_str().unwrap().to_string();
        assert!(SeqDb::open(&path, SeqType::Protein).is_err(), "{name}");
        let db = SeqDb::open_one_name(&path, SeqType::Protein).unwrap();
        assert_eq!(db.num_seqs(), 10, "{name}");
        let (_, listed) = super::alias::find_volume_paths(
            path.as_bytes(),
            SeqType::Protein,
            &SearchPath::current_dir,
            |_| (),
        )
        .expect("the database is there");
        let listed = listed.unwrap();
        assert_eq!(
            listed.files,
            (vec![path.into_bytes()], Vec::new()),
            "{name}"
        );
        assert!(listed.local_copies.is_empty(), "{name}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-848
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// A volume that an alias file names is taken from the current directory
/// when a volume of that name is there (NCBI's rule, for reading). The
/// removal of a database before a build must not follow it: it lists the
/// volumes beside the alias file, and notes the current directory's volume
/// that NCBI takes (`OldDbFiles::local_copies`), which the removal keeps. A
/// volume missing beside the alias file but there is NCBI's, found: the
/// database is listed without it (D41OA-B4-MISS); one missing in both is
/// restarted along the search path: what that finds along `BLASTDB` is set
/// apart, what it finds along the working directory joins the database;
/// found nowhere, the database is not listed and nothing is removed. The
/// current directory of the test process is not changed; the resolver takes
/// the directory as an argument.
#[test]
fn volumes_to_remove_are_those_beside_the_alias_file() {
    let root = temp_dir("local-copy");
    let (sub, here) = (root.join("sub"), root.join("here"));
    for dir in [&sub, &here] {
        std::fs::create_dir(dir).unwrap();
    }
    std::fs::write(sub.join("db.pal"), b"TITLE t\nDBLIST db.00 db.01\n").unwrap();
    // The resolver looks for the index files only.
    for file in [
        sub.join("db.00.pin"),
        sub.join("db.01.pin"),
        here.join("db.00.pin"),
    ] {
        std::fs::write(file, b"").unwrap();
    }
    let path = |dir: &Path, name: &str| dir.join(name).to_str().unwrap().to_string();
    let name = path(&sub, "db");
    let here_bytes = here.to_str().unwrap().as_bytes();

    let read = super::alias::resolve_one_name(
        name.as_bytes(),
        SeqType::Protein,
        super::alias::LocalCopy::Dir(here_bytes),
        &SearchPath::current_dir,
    )
    .unwrap();
    assert_eq!(
        read.volumes,
        [path(&here, "db.00"), path(&sub, "db.01")].map(String::into_bytes)
    );

    let list = || {
        super::alias::list_volume_paths(
            name.as_bytes(),
            SeqType::Protein,
            super::alias::LocalCopy::NotedIn(here_bytes),
            &SearchPath::current_dir,
            |_| (),
        )
        .expect("the alias file is there")
        .1
    };
    let listed = list().unwrap();
    assert_eq!(
        listed.files,
        (
            [path(&sub, "db.00"), path(&sub, "db.01")]
                .map(String::into_bytes)
                .to_vec(),
            vec![path(&sub, "db.pal").into_bytes()]
        )
    );
    assert_eq!(listed.local_copies, [path(&here, "db.00").into_bytes()]);

    // The current directory is the alias file's folder: the local copy of each volume is the
    // volume beside the alias file, checked once as that volume and not noted.
    let (_, in_sub) = super::alias::list_volume_paths(
        name.as_bytes(),
        SeqType::Protein,
        super::alias::LocalCopy::NotedIn(sub.to_str().unwrap().as_bytes()),
        &SearchPath::current_dir,
        |_| (),
    )
    .expect("the alias file is there");
    let in_sub = in_sub.unwrap();
    assert_eq!(in_sub.files, listed.files);
    assert!(in_sub.local_copies.is_empty(), "{:?}", in_sub.local_copies);

    // A volume missing beside the alias file and there in the current directory: NCBI's
    // look-up takes it there, so the database is listed, the alias file with it.
    std::fs::remove_file(sub.join("db.00.pin")).unwrap();
    let listed = list().unwrap();
    assert_eq!(
        listed.files,
        (
            vec![path(&sub, "db.01").into_bytes()],
            vec![path(&sub, "db.pal").into_bytes()]
        )
    );
    assert_eq!(listed.local_copies, [path(&here, "db.00").into_bytes()]);

    // A volume missing in both is not found: the database cannot be listed,
    // and nothing is removed.
    std::fs::remove_file(here.join("db.00.pin")).unwrap();
    let error = list().unwrap_err();
    assert!(
        matches!(&error, SeqDbError::NotFound(message) if message
            == format!("Could not find volume or alias file (db.00) referenced in alias file ({name}).").as_bytes()),
        "{error}"
    );

    // PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917
    // NCBI's look-up restarts a name missing in both along the search path: what that finds
    // along `BLASTDB` (another database's volume, or an alias file with its volumes) is set
    // apart (`OldDbFiles::restarted`) and the database is listed without it; what it finds
    // along the working directory joins the database, as NCBI's does.
    let (cwd, x) = (root.join("cwd"), root.join("x"));
    for dir in [&cwd, &x] {
        std::fs::create_dir(dir).unwrap();
    }
    std::fs::write(x.join("db.00.pin"), b"").unwrap();
    let x_os = x.clone().into_os_string();
    // The search path names its folders with their links followed (`SearchPath::new`), and so
    // the restart's finds: as the reader names them (`ncbi_dir`).
    let ncbi = |dir: &Path, name: &str| path(&ncbi_dir(dir), name).into_bytes();
    let restart = |cwd: &Path| {
        let search = || SearchPath::new(cwd, Some(x_os.as_os_str()), None);
        super::alias::list_volume_paths(
            name.as_bytes(),
            SeqType::Protein,
            super::alias::LocalCopy::NotedIn(here_bytes),
            &search,
            |_| (),
        )
        .expect("the alias file is there")
        .1
        .unwrap()
    };
    let beside = (
        vec![path(&sub, "db.01").into_bytes()],
        vec![path(&sub, "db.pal").into_bytes()],
    );
    let listed = restart(&cwd);
    assert_eq!(listed.files, beside);
    assert!(listed.local_copies.is_empty(), "{:?}", listed.local_copies);
    assert_eq!(listed.restarted, (vec![ncbi(&x, "db.00")], Vec::new()));
    // An alias file found so is set apart with its volumes.
    std::fs::remove_file(x.join("db.00.pin")).unwrap();
    std::fs::write(x.join("db.00.pal"), b"TITLE t\nDBLIST v\n").unwrap();
    std::fs::write(x.join("v.pin"), b"").unwrap();
    let listed = restart(&cwd);
    assert_eq!(listed.files, beside);
    assert_eq!(
        listed.restarted,
        (vec![ncbi(&x, "v")], vec![ncbi(&x, "db.00.pal")])
    );
    // Found along the working directory: the database's own volume.
    std::fs::write(cwd.join("db.00.pin"), b"").unwrap();
    let listed = restart(&cwd);
    assert_eq!(
        listed.files,
        (
            vec![ncbi(&cwd, "db.00"), path(&sub, "db.01").into_bytes()],
            vec![path(&sub, "db.pal").into_bytes()]
        )
    );
    assert_eq!(listed.restarted, Default::default());
}

#[test]
fn resolve_one_name_as_rewrites_host_folder_in_alias_errors() {
    let dir = crate::utils::test_dir::TempDir::unique("resolve-one-name-as");
    let host = dir.join("0");
    std::fs::create_dir(&host).unwrap();
    let host_db = host.join("db");
    let host_db_bytes = host_db.to_str().unwrap().as_bytes();
    let search = SearchPath::current_dir;
    // The local copy's directory holds no volume.
    let no_volumes = dir.to_str().unwrap().as_bytes();

    // Missing volume referenced by an alias file: reports NCBI's folder (both non-root and `/`).
    std::fs::write(host.join("db.nal"), b"TITLE t\nDBLIST db.00 db.01\n").unwrap();
    for report in [b"/parent/dir/db".as_slice(), b"/db".as_slice()] {
        let error = super::alias::resolve_one_name_as(
            host_db_bytes,
            report,
            SeqType::Nucleotide,
            super::alias::LocalCopy::Dir(no_volumes),
            &super::alias::NO_FILES,
            &search,
        )
        .unwrap_err();
        // NCBI's names of the databases with its separator of the platform (`x_Tokenize`:
        // `FixDelimiters`, seqdbalias.cpp:85-97), `\` on Windows.
        assert_eq!(
            error.to_string(),
            format!(
                "Could not find volume or alias file (db.00) referenced in alias file ({}).",
                crate::utils::test_dir::ncbi_platform_path(std::str::from_utf8(report).unwrap())
            )
        );
    }

    // Empty DBLIST in alias file: reports NCBI's folder.
    std::fs::write(host.join("db.nal"), b"TITLE t\n").unwrap();
    for report in [b"/parent/dir/db".as_slice(), b"/db".as_slice()] {
        let error = super::alias::resolve_one_name_as(
            host_db_bytes,
            report,
            SeqType::Nucleotide,
            super::alias::LocalCopy::Dir(no_volumes),
            &super::alias::NO_FILES,
            &search,
        )
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            format!(
                "No database names were found in alias file [{}].",
                crate::utils::test_dir::ncbi_platform_path(std::str::from_utf8(report).unwrap())
            )
        );
    }
}

#[test]
fn a_version_5_database_needs_its_lmdb_file() {
    let dir = temp_dir("lmdb");
    copy_database("nucl_v5", &["nin", "nsq", "nhr"], &dir);
    let name = dir.join("nucl_v5").to_str().unwrap().to_string();
    let error = SeqDb::open(&name, SeqType::Nucleotide).unwrap_err();
    assert!(
        matches!(&error, SeqDbError::NotFound(message)
            if message.starts_with(b"File ")
                && message
                    .windows(b"nucl_v5.ndb not found. If you renamed".len())
                    .any(|window| window == b"nucl_v5.ndb not found. If you renamed")),
        "{error}"
    );
    copy_database("nucl_v5", &["ndb"], &dir);
    assert_eq!(
        SeqDb::open(&name, SeqType::Nucleotide).unwrap().num_seqs(),
        12
    );
}

#[test]
fn ambiguity_data_that_do_not_fit_the_sequence() {
    // n05 of the fixture (74 bases) has the ambiguity words
    // 00000003 f400001e 50000037 a000003b at offset 64 of the sequence file:
    // three runs in the old format (N x 5 at 30, R at 55, Y at 59).
    let dir = temp_dir("ambiguity");
    copy_database("nucl_v4", &["nin", "nsq", "nhr"], &dir);
    let name = dir.join("nucl_v4").to_str().unwrap().to_string();
    let path = dir.join("nucl_v4.nsq");
    let original = std::fs::read(&path).unwrap();
    assert_eq!(
        original[64..80],
        [0, 0, 0, 3, 0xf4, 0, 0, 0x1e, 0x50, 0, 0, 0x37, 0xa0, 0, 0, 0x3b]
    );
    let read = |bytes: &[u8]| {
        std::fs::write(&path, bytes).unwrap();
        let db = SeqDb::open(&name, SeqType::Nucleotide).unwrap();
        db.read_sequence(4).unwrap()
    };
    // The letters of the BLASTNA decode (the formatter's: `BLASTNA_TO_IUPACNA`).
    let letters_of = |blastna: &[u8]| -> Vec<u8> {
        blastna[1..blastna.len() - 1]
            .iter()
            .map(|&code| b"ACGTRYMKWSBDHVN-"[usize::from(code & 0xF)])
            .collect()
    };
    let intact = read(&original).nucleotide_blastna(0).unwrap();
    assert_eq!(
        read(&original).nucleotide_iupac(0).unwrap(),
        letters_of(&intact)
    );
    // BLASTNA: N = 14, R = 4, Y = 5; the stored 2-bit bases are 0..=3.
    assert_eq!(intact[1 + 30..1 + 35], [14; 5]);
    assert_eq!((intact[1 + 55], intact[1 + 59]), (4, 5));

    // A run that starts past the end of the sequence ends NCBI's loop of the searches
    // (`RebuildDna::Na8`): the run after it is not applied either. NCBI's rebuild of the
    // Seq-data (`RebuildDna::Na4`, blastdbcmd's FASTA) writes it past its buffer.
    // Runs now: N x 5 at 30, R at 74 (the sequence has 74 bases), Y at 59.
    let mut past_end = original.clone();
    past_end[72..76].copy_from_slice(&[0x50, 0, 0, 74]);
    let clipped = read(&past_end).nucleotide_blastna(0).unwrap();
    assert!(matches!(
        read(&past_end).nucleotide_seq_data(0),
        Err(SeqDbError::Format { message, .. }) if message.contains("outside NCBI's buffer")
    ));
    assert_eq!(
        read(&past_end).nucleotide_iupac(0).unwrap(),
        letters_of(&clipped)
    );
    assert_eq!(clipped[1 + 30..1 + 35], [14; 5]);
    assert!(clipped[1 + 55] < 4, "R is not restored");
    assert!(
        clipped[1 + 59] < 4,
        "the run after the break is not applied"
    );

    // A run that crosses the end is applied up to the end by `Na8`; `Na4` writes past its
    // buffer of 37 bytes.
    let mut crossing = original.clone();
    crossing[76..80].copy_from_slice(&[0xf4, 0, 0, 72]);
    let crossed = read(&crossing).nucleotide_blastna(0).unwrap();
    assert!(read(&crossing).nucleotide_seq_data(0).is_err());
    assert_eq!(
        read(&crossing).nucleotide_iupac(0).unwrap(),
        letters_of(&crossed)
    );
    let mut inside = original.clone();
    inside[76..80].copy_from_slice(&[0xf1, 0, 0, 72]);
    assert!(read(&inside).nucleotide_seq_data(0).is_ok());
    assert_eq!(
        read(&inside).nucleotide_iupac(0).unwrap(),
        letters_of(&read(&inside).nucleotide_blastna(0).unwrap())
    );
    assert_eq!(crossed.len(), 74 + 2);
    assert_eq!(crossed[1 + 72..1 + 74], [14, 14]);
    assert_eq!(crossed[75], BLASTNA_SENTINEL);

    // A count that passes the end of the ambiguity data.
    let mut long_count = original.clone();
    long_count[64..68].copy_from_slice(&[0, 0, 0, 9]);
    let block = read(&long_count);
    assert!(matches!(
        block.nucleotide_blastna(0),
        Err(SeqDbError::Format { message, .. }) if message.contains("shorter than their count")
    ));
    assert_eq!(
        block.nucleotide_iupac(0).unwrap_err().to_string(),
        block.nucleotide_blastna(0).unwrap_err().to_string()
    );
}

/// `SeqDb::check_nucleotide_search_block` of `range` gives what the search's read of the block
/// (`read_nucleotide_search_block`) and the lengths of its sequences (`nucleotide_len`) give: the
/// number of sequences, whether the scan stops, and the longest length and the sum of all, each
/// length at most 3 bases above the stored one, or the same error. Returns that number and that
/// stop, or `None` where they failed.
fn check_as_search_block(db: &SeqDb, range: BlockRange, what: &str) -> Option<(usize, bool)> {
    let read = db.read_nucleotide_search_block(range).and_then(|block| {
        let lengths: Result<Vec<usize>, _> =
            (0..block.len()).map(|i| block.nucleotide_len(i)).collect();
        Ok((lengths?, block.stopped_at_negative()))
    });
    let check = db.check_nucleotide_search_block(range);
    let (lengths, stopped, check) = match (read, check) {
        (Ok((lengths, stopped)), Ok(check)) => (lengths, stopped, check),
        (read, check) => {
            assert_eq!(
                read.map(|_| ()).map_err(|error| error.to_string()),
                check.map(|_| ()).map_err(|error| error.to_string()),
                "{what}"
            );
            return None;
        }
    };
    assert_eq!(
        (check.count, check.stopped),
        (lengths.len(), stopped),
        "{what}"
    );
    let longest = lengths.iter().copied().max().unwrap_or(0) as u64;
    let total: u64 = lengths.iter().map(|&length| length as u64).sum();
    let above = |checked: u64, stored: u64, most: u64| {
        assert!(
            (stored..=stored + most).contains(&checked),
            "{what}: {checked} for {stored}"
        );
    };
    above(check.longest, longest, 3);
    above(check.total, total, 3 * check.count as u64);
    Some((check.count, check.stopped))
}

/// `check_as_search_block` of every block of `db` of at most `max_bytes`, as the search takes them
/// (up to the scan's stop): the number of sequences before the stop, or `None` where a block fails.
fn check_as_search_blocks(db: &SeqDb, max_bytes: u64, what: &str) -> Option<usize> {
    let mut count = 0;
    let mut next = 0;
    while let Some(range) = db.next_block(next, max_bytes) {
        let what = format!("{what}, block of {max_bytes} at {next}");
        let (sequences, stopped) = check_as_search_block(db, range, &what)?;
        count += sequences;
        if stopped {
            break;
        }
        next = range.end_ordinal();
    }
    Some(count)
}

/// Blocks of one sequence, of a few and of a whole volume.
const CHECKED_BLOCKS: [u64; 3] = [0, 64, u64::MAX];

#[test]
fn the_check_of_a_block_gives_what_its_read_gives() {
    // The nucleotide fixtures: both ambiguity formats, the count zero, one base, version 4 and 5
    // volumes.
    for name in ["nucl_v4", "nucl_v5", "nucl_mv"] {
        let db = SeqDb::open(&db_name(name), SeqType::Nucleotide).unwrap();
        for max_bytes in CHECKED_BLOCKS {
            assert_eq!(
                check_as_search_blocks(&db, max_bytes, name),
                Some(db.num_seqs() as usize)
            );
        }
    }
    // The sequence file cut inside the 2-bit data of n05 of nucl_v4 (its ambiguity data are at
    // 64..80 of the file), inside its ambiguity data and before it: the file stays in its first
    // 4 KiB page, whose rest NCBI reads as zeros.
    let dir = temp_dir("x-check");
    copy_database("nucl_v4", &["nin", "nsq", "nhr"], &dir);
    let name = dir.join("nucl_v4").to_str().unwrap().to_string();
    let path = dir.join("nucl_v4.nsq");
    let original = std::fs::read(&path).unwrap();
    for cut in [70, 50, 40] {
        std::fs::write(&path, &original[..cut]).unwrap();
        let db = SeqDb::open(&name, SeqType::Nucleotide).unwrap();
        for max_bytes in CHECKED_BLOCKS {
            assert_eq!(
                check_as_search_blocks(&db, max_bytes, &format!("cut at {cut}")),
                Some(db.num_seqs() as usize)
            );
        }
    }
    // A sequence whose stored end passes that page.
    std::fs::write(&path, &original).unwrap();
    let nin_path = dir.join("nucl_v4.nin");
    let mut nin = std::fs::read(&nin_path).unwrap();
    let idx = IndexFile::parse(&nin, SeqType::Nucleotide, &nin_path).unwrap();
    // Nucleotide `.nin` ends with 3 arrays of (num_oids + 1) u32s: header, sequence, ambiguity.
    let stride = 4 * (idx.num_oids as usize + 1);
    let seq_end_4 = nin.len() - 2 * stride + 5 * 4;
    nin[seq_end_4..seq_end_4 + 4].copy_from_slice(&8192u32.to_be_bytes());
    std::fs::write(&nin_path, &nin).unwrap();
    let db = SeqDb::open(&name, SeqType::Nucleotide).unwrap();
    for max_bytes in CHECKED_BLOCKS {
        assert_eq!(
            check_as_search_blocks(&db, max_bytes, "past the page"),
            None
        );
    }
    let range = db.next_block(4, 0).unwrap();
    assert_eq!(check_as_search_block(&db, range, "past the page"), None);
}

/// Ambiguity offsets outside their sequence, in blocks of one sequence and of several. With
/// `mt_stop_at_negative` (NCBI's multithreaded scan) a negative length (the ambiguity offset at
/// or below the start) stops the scan; without it the sequence has no bases. An ambiguity offset
/// past the next sequence is no error of the check: the search reads the 2-bit data, and the fetch
/// of the letters fails.
#[test]
fn the_check_of_a_block_stops_where_its_read_stops() {
    let dir = temp_dir("x-search-check");
    copy_database("nucl_v4", &["nin", "nsq", "nhr"], &dir);
    let name = dir.join("nucl_v4").to_str().unwrap().to_string();
    let nin_path = dir.join("nucl_v4.nin");
    let original = std::fs::read(&nin_path).unwrap();
    let count = SeqDb::open(&name, SeqType::Nucleotide).unwrap().num_seqs() as usize;
    // Nucleotide `.nin` ends with 3 arrays of (num_oids + 1) u32s: header, sequence, ambiguity.
    let stride = 4 * (count + 1);
    let word = |at: usize| u32::from_be_bytes(original[at..at + 4].try_into().unwrap());
    let seq_at = |ordinal: usize| original.len() - 2 * stride + 4 * ordinal;
    let amb_at = |ordinal: usize| original.len() - stride + 4 * ordinal;
    // Sequence 3 has no ambiguity data, the last one has some.
    for ordinal in [3, count - 1] {
        let start = word(seq_at(ordinal));
        let next = word(seq_at(ordinal + 1));
        for (what, amb) in [
            ("intact", None),
            ("amb = start", Some(start)),
            ("amb < start", Some(start - 4)),
            ("amb > next", Some(next + 4)),
        ] {
            let mut nin = original.clone();
            if let Some(amb) = amb {
                nin[amb_at(ordinal)..amb_at(ordinal) + 4].copy_from_slice(&amb.to_be_bytes());
            }
            std::fs::write(&nin_path, &nin).unwrap();
            let negative = amb.is_some_and(|amb| amb <= start);
            for stop in [false, true] {
                let what = format!("{what} at {ordinal}, stop {stop}");
                let mut db = SeqDb::open(&name, SeqType::Nucleotide).unwrap();
                db.set_mt_stop_at_negative(stop);
                let expected = if stop && negative { ordinal } else { count };
                for max_bytes in CHECKED_BLOCKS {
                    assert_eq!(
                        check_as_search_blocks(&db, max_bytes, &what),
                        Some(expected),
                        "{what}"
                    );
                }
                let range = db.next_block(ordinal as u32, 0).unwrap();
                assert_eq!(range.len(), 1, "{what}");
                let check = db.check_nucleotide_search_block(range).unwrap();
                assert_eq!(check.stopped, stop && negative, "{what}");
                assert_eq!(check.longest == 0, negative, "{what}");
            }
        }
    }
    // A sequence file of no bytes, whose first sequence starts at offset 0: the check is the
    // search's read (NCBI's null pointer, the length -1: with `mt_stop_at_negative` the scan
    // stops at offset 0, else it is a sequence of no bases; the read of any other offset fails
    // with the read's error, `x_empty_file_nucleotide`).
    let mut nin = original.clone();
    nin[seq_at(0)..seq_at(0) + 4].copy_from_slice(&0u32.to_be_bytes());
    std::fs::write(&nin_path, &nin).unwrap();
    std::fs::write(dir.join("nucl_v4.nsq"), b"").unwrap();
    for stop in [false, true] {
        let mut db = SeqDb::open(&name, SeqType::Nucleotide).unwrap();
        db.set_mt_stop_at_negative(stop);
        let one = |ordinal| {
            let range = db.next_block(ordinal, 0).unwrap();
            check_as_search_block(&db, range, &format!("empty file at {ordinal}, stop {stop}"))
        };
        assert_eq!(one(0), Some((usize::from(!stop), stop)));
        assert_eq!(one(1), None);
        let all = check_as_search_blocks(&db, u64::MAX, &format!("empty file, stop {stop}"));
        assert_eq!(all, stop.then_some(0));
    }
}

/// The check refuses a sequence past 2^31 - 1 bases as the read of its length does, from its
/// whole bytes alone: 2^29 of them, whatever the count of the last byte. The sequence file is
/// sparse, and only the check reads the block (not its half gigabyte).
#[test]
fn the_check_of_a_block_refuses_a_sequence_past_32_bits() {
    let dir = temp_dir("x-check-long");
    copy_database("nucl_v4", &["nin", "nsq", "nhr"], &dir);
    let name = dir.join("nucl_v4").to_str().unwrap().to_string();
    let nin_path = dir.join("nucl_v4.nin");
    let mut nin = std::fs::read(&nin_path).unwrap();
    let count = SeqDb::open(&name, SeqType::Nucleotide).unwrap().num_seqs() as usize;
    let stride = 4 * (count + 1);
    let (seq, amb) = (nin.len() - 2 * stride, nin.len() - stride);
    let last = count - 1;
    let start = u32::from_be_bytes(nin[seq + 4 * last..][..4].try_into().unwrap());
    for (whole, fits) in [((1u32 << 29) - 1, true), (1 << 29, false)] {
        let end = start + whole + 1;
        nin[amb + 4 * last..][..4].copy_from_slice(&end.to_be_bytes());
        nin[seq + 4 * count..][..4].copy_from_slice(&end.to_be_bytes());
        std::fs::write(&nin_path, &nin).unwrap();
        let file = std::fs::OpenOptions::new()
            .write(true)
            .open(dir.join("nucl_v4.nsq"))
            .unwrap();
        file.set_len(u64::from(end)).unwrap();
        let db = SeqDb::open(&name, SeqType::Nucleotide).unwrap();
        for first in [0, last as u32] {
            let range = db.next_block(first, u64::MAX).unwrap();
            let check = db.check_nucleotide_search_block(range);
            // The refusal of the letters' readers, from the last byte only.
            let read = db.nucleotide_length(last as u32);
            assert_eq!(check.is_ok(), fits, "{whole} whole bytes from {first}");
            match (check, read) {
                (Ok(check), Ok(length)) => {
                    assert_eq!(length as u64, 4 * u64::from(whole));
                    assert_eq!(check.longest, i32::MAX as u64);
                }
                (check, read) => assert_eq!(
                    check.unwrap_err().to_string(),
                    read.unwrap_err().to_string()
                ),
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// A file replaced between its look-up and its opening: the bytes read are of the second one, which
// the record of a session's files holds from the opened file, whatever the name gives later.
#[test]
fn the_opening_of_a_file_records_the_file_that_it_opened() {
    use crate::utils::files_read::{enter, FilesRead};
    let dir = temp_dir("files-read");
    let [path, first] = ["name", "first"].map(|name| dir.join(name));
    std::fs::write(&path, b"one").unwrap();
    let files = std::sync::Arc::new(FilesRead::default());
    let run = enter(Some(files.clone()));
    assert!(alias::exists(&path));
    std::fs::rename(&path, &first).unwrap();
    std::fs::write(&path, b"second").unwrap();
    assert_eq!(file::DbFile::open_existing(&path).unwrap().len(), 6);
    drop(run);
    assert!(files.changed());
    std::fs::remove_file(&path).unwrap();
    std::fs::rename(&first, &path).unwrap();
    assert!(files.changed());
}

// Each refusal of the system marks the record of a session's files, whose next call then opens the
// database again: a file that does not open, one whose first byte is not read, and a later read,
// also one that goes past the file's end to the end of its page.
#[cfg(target_os = "linux")]
#[test]
fn a_file_that_the_system_refuses_marks_the_record() {
    use crate::utils::files_read::{enter, FilesRead};
    let dir = temp_dir("files-refused");
    let path = dir.join("name");
    std::fs::write(&path, [7; 9000]).unwrap();
    let files = std::sync::Arc::new(FilesRead::default());
    let _run = enter(Some(files.clone()));
    let marked = |refused: bool| {
        assert!(refused && files.changed());
        files.forget();
    };
    let opened = file::DbFile::open(&path).unwrap().zero_pad_last_page();
    file::failing_ranges::fail(&path, 4096, 4100);
    file::failing_ranges::fail(&path, 8990, 8995);
    assert!(opened.read_range(0, 4096).is_ok() && opened.read_range(8995, 9005).is_ok());
    assert!(!files.changed());
    marked(opened.read_range(4090, 4100).is_err());
    marked(opened.read_range(8980, 9005).is_err());
    marked(file::DbFile::open_existing(&dir.join("none")).is_err());
    file::refused_reads::refuse(&path, &dir);
    marked(file::DbFile::open(&path).is_err());
}

#[test]
fn x_check_range_gives_the_errors_of_read_range() {
    let dir = temp_dir("x-check-range");
    let path = dir.join("ten");
    std::fs::write(&path, [7u8; 10]).unwrap();
    let file = file::DbFile::open(&path).unwrap();
    for (start, end) in [(3, 2), (0, 11), (10, 11), (0, 10), (10, 10), (4, 6)] {
        assert_eq!(
            file.x_check_range(start, end).map_err(|e| e.to_string()),
            file.read_range(start, end)
                .map(|_| ())
                .map_err(|e| e.to_string()),
            "{start}..{end}"
        );
    }
}

#[test]
fn with_range_lends_the_bytes_and_errors_of_read_range() {
    let dir = temp_dir("with-range");
    let path = dir.join("ten");
    let bytes: Vec<u8> = (0..10).collect();
    std::fs::write(&path, &bytes).unwrap();
    let file = file::DbFile::open(&path).unwrap();
    // The longest range first: a later, shorter range is lent its own bytes only.
    for (start, end) in [
        (0, 10),
        (3, 2),
        (0, 11),
        (10, 11),
        (10, 10),
        (4, 6),
        (9, 10),
        (0, 3),
    ] {
        assert_eq!(
            file.with_range(start, end, <[u8]>::to_vec)
                .map_err(|e| e.to_string()),
            file.read_range(start, end).map_err(|e| e.to_string()),
            "{start}..{end}"
        );
    }
    // A read inside the reader's read is lent a buffer of its own, and the outer bytes stay.
    let nested = file
        .with_range(2, 8, |outer| {
            let inner = file.with_range(5, 7, <[u8]>::to_vec).unwrap();
            (inner, outer.to_vec())
        })
        .unwrap();
    assert_eq!(nested, (bytes[5..7].to_vec(), bytes[2..8].to_vec()));
    assert_eq!(
        file.with_range(1, 4, <[u8]>::to_vec).unwrap(),
        bytes[1..4].to_vec()
    );
}

/// Reads in OID order (`file::in_order_reads`) give every range the bytes and the errors of the
/// file's own read, through a window of the file: ranges forward, back, across the end of a
/// window, at the end of the file, longer than a window, and outside the file. The window serves
/// a read inside it (a change of the file after the window was read is not seen), a file not
/// opened `read_in_order` is read as before, and the windows go with the last guard.
#[test]
fn in_order_reads_give_the_files_bytes_and_errors_from_a_window() {
    let dir = temp_dir("in-order");
    let path = dir.join("long");
    let bytes: Vec<u8> = (0..40_000u32).map(|i| (i * 7 % 251) as u8).collect();
    std::fs::write(&path, &bytes).unwrap();
    let plain = file::DbFile::open(&path).unwrap();
    let ordered = file::DbFile::open(&path).unwrap().read_in_order();
    let ranges = [
        (0, 345),
        (345, 700),
        (16_000, 16_500),
        (100, 108),
        (39_990, 40_000),
        (40_000, 40_000),
        (20_000, 20_000),
        (1_000, 30_000),
        (39_000, 40_001),
        (9, 3),
        (16_383, 16_385),
    ];
    {
        let _in_order = file::in_order_reads();
        let _nested = file::in_order_reads();
        for (start, end) in ranges {
            let read = |file: &file::DbFile| {
                (
                    file.read_range(start, end).map_err(|e| e.to_string()),
                    file.with_range(start, end, <[u8]>::to_vec)
                        .map_err(|e| e.to_string()),
                )
            };
            assert_eq!(read(&ordered), read(&plain), "{start}..{end}");
        }
        let mut word = [0u8; 4];
        ordered.read_exact_at(&mut word, 39_996).unwrap();
        assert_eq!(word[..], bytes[39_996..]);
    }
    let changed = |at: usize| {
        let mut now = bytes.clone();
        now[at..at + 4].copy_from_slice(b"XXXX");
        std::fs::write(&path, &now).unwrap();
    };
    {
        let _in_order = file::in_order_reads();
        assert_eq!(
            ordered.read_range(2_000, 2_010).unwrap(),
            bytes[2_000..2_010]
        );
        changed(2_100);
        // Inside the window of the read before: the bytes the window took.
        assert_eq!(
            ordered.read_range(2_100, 2_104).unwrap(),
            bytes[2_100..2_104]
        );
        // A file not opened `read_in_order`, and a range past the window, read the file.
        assert_eq!(plain.read_range(2_100, 2_104).unwrap(), b"XXXX");
        changed(30_000);
        assert_eq!(ordered.read_range(30_000, 30_004).unwrap(), b"XXXX");
    }
    changed(2_100);
    // The guard is gone: the read goes to the file.
    assert_eq!(ordered.read_range(2_100, 2_104).unwrap(), b"XXXX");
}

/// A window that cannot be read (here the file is shorter than its length when it was opened, so
/// the window passes its end) leaves the read to the file: a range the file still holds is read.
#[cfg(target_os = "linux")]
#[test]
fn an_in_order_window_that_cannot_be_read_leaves_the_read_to_the_file() {
    let dir = temp_dir("in-order-short");
    let path = dir.join("short");
    let bytes: Vec<u8> = (0..1_000u32).map(|i| (i % 256) as u8).collect();
    std::fs::write(&path, &bytes).unwrap();
    let handle = std::fs::File::open(&path).unwrap();
    let file = file::DbFile::with_handle(&path, handle, 30_000)
        .unwrap()
        .read_in_order();
    let _in_order = file::in_order_reads();
    assert_eq!(file.read_range(10, 20).unwrap(), bytes[10..20]);
    assert!(matches!(
        file.read_range(990, 1_010),
        Err(SeqDbError::Read { .. })
    ));
}

#[test]
fn header_members_lengths_and_bytes() {
    let path = Path::new("test.phr");
    let decode = |record: &[u8]| decode_defline_set(record, path, 0);

    // Definite lengths throughout, and no title (it is optional).
    let seqid = [
        0xaa, 0x18, 0x30, 0x16, 0xa0, 0x0b, 0x1a, 0x09, b'B', b'L', b'_', b'O', b'R', b'D', b'_',
        b'I', b'D', 0xa1, 0x07, 0xa0, 0x05, 0x02, 0x03, 0x01, 0x00, 0x01,
    ];
    let mut record = vec![0x30, 0x20, 0x30, 0x1e, 0xa1, 0x1c, 0x30, 0x1a];
    record.extend_from_slice(&seqid);
    let deflines = decode_defline_set(&record, path, 65_537).unwrap();
    assert_eq!(deflines.len(), 1);
    assert!(deflines[0].title.is_empty());
    assert_eq!(deflines[0].volume_ordinal, 65_537);

    // taxid, memberships, links and other-info are skipped.
    let mut members = vec![0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x01, b't', 0, 0];
    members.extend_from_slice(&[0xa1, 0x80, 0x30, 0x80]);
    members.extend_from_slice(&bl_ord_id(&[3]));
    members.extend_from_slice(&[0, 0, 0, 0]);
    members.extend_from_slice(&[0xa2, 0x80, 0x02, 0x02, 0x25, 0x8a, 0, 0]);
    for member in [0xa3, 0xa4, 0xa5] {
        members.extend_from_slice(&[member, 0x80, 0x30, 0x80, 0x02, 0x01, 0x01, 0x02, 0x01, 0x02]);
        members.extend_from_slice(&[0, 0, 0, 0]);
    }
    members.extend_from_slice(&[0, 0, 0, 0]);
    let deflines = decode_defline_set(&members, path, 3).unwrap();
    assert_eq!(deflines[0].title, b"t");
    assert_eq!(deflines[0].volume_ordinal, 3);

    // Members out of order, and values nested too deeply in a skipped member: NCBI's read of the
    // record stops before them, at the taxid that follows no seqid (line RG item T5d).
    let mut out_of_order = vec![0x30, 0x80, 0x30, 0x80, 0xa2, 0x80, 0x02, 0x01, 0x00, 0, 0];
    out_of_order.extend_from_slice(&[0xa0, 0x80, 0x1a, 0x01, b't', 0, 0]);
    assert!(matches!(
        decode(&out_of_order),
        Err(SeqDbError::Ncbi(exception))
            if exception.text() == b"byte 6: member seqid expected ( at Blast-def-line-set.[].[].taxid)"
    ));
    let mut deep = vec![0x30, 0x80, 0x30, 0x80, 0xa2, 0x80];
    deep.extend(std::iter::repeat_n([0x30u8, 0x80], 100_000).flatten());
    assert!(matches!(
        decode(&deep),
        Err(SeqDbError::Ncbi(exception)) if exception.get_msg() == b"byte 6: member seqid expected"
    ));

    // Bytes outside ' ' ..= '~' in a title are read as '#', as NCBI reads them.
    let deflines = decode(&defline_record(
        b"p10\tlast \xc2\xb5 protein\x7f",
        &bl_ord_id(&[0]),
    ))
    .unwrap();
    assert_eq!(deflines[0].title, b"p10#last ## protein#");
}

// A header record without its mandatory seqid fails with NCBI's "member seqid expected" error
// (`read_header`, `defline_set`). The decoder of the ordinal ids takes such a record for one of
// parsed Seq-ids, and its readers then read the whole set (`Volume::decode_header`).
#[test]
fn a_record_without_its_seqid_reports_expected_member() {
    let dir = temp_dir("missing-seqid");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let path = dir.join("prot_v4.phr");
    let mut bytes = std::fs::read(&path).unwrap();
    // The first record, rewritten at its length with a longer title in place of the Seq-ids.
    let first = defline_record(b"p01 first protein [Test organism]", &bl_ord_id(&[0]));
    assert_eq!(&bytes[..first.len()], first.as_slice());
    let title = first.len() - 14;
    let mut record = vec![0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, title as u8];
    record.extend(std::iter::repeat_n(b't', title));
    record.extend_from_slice(&[0; 6]);
    bytes[..first.len()].copy_from_slice(&record);
    std::fs::write(&path, bytes).unwrap();
    let name = dir.join("prot_v4").display().to_string();
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    let ordinal = db.deflines(0).unwrap_err();
    assert!(ordinal.is_parsed_seqids(), "{ordinal}");
    let errors = [
        db.read_header(0).unwrap_err(),
        db.defline_set(0).unwrap_err(),
    ];
    for error in &errors {
        match error {
            SeqDbError::Ncbi(exception) => {
                assert!(exception.get_msg().ends_with(b"member seqid expected"));
            }
            other => panic!("{other:?}"),
        }
    }
    assert!(db.read_header(1).is_ok());
    assert_eq!(db.deflines(1).unwrap().len(), 1);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `expected/date_pairs.tsv`: the date NCBI's blastdbcmd reports for a database
/// of two volumes with the given date strings, or `ERROR` where it fails.
#[test]
fn the_database_date_is_the_one_ncbi_reports() {
    let path = fixture_dir().join("expected/date_pairs.tsv");
    let text = std::fs::read_to_string(&path).unwrap();
    let mut errors = 0;
    for line in text.lines() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 3, "{line:?}");
        let got = date::database_date([cols[0].as_bytes(), cols[1].as_bytes()]);
        match cols[2] {
            "ERROR" => {
                assert!(got.is_err(), "{line:?}: NCBI fails, LOSAT gives {got:?}");
                errors += 1;
            }
            reported => assert_eq!(got, Ok(reported.as_bytes()), "{line:?}"),
        }
    }
    assert_eq!(text.lines().count(), 29);
    assert_eq!(errors, 14);
}

/// NCBI's `GetDate` runs where a caller asks for it: volumes whose dates differ, one of them not a
/// time, open and are read, and only their common date is the exception.
#[test]
fn a_date_that_does_not_read_fails_where_it_is_asked() {
    let dir = temp_dir("date-asked-late");
    let whole = SeqDb::open(&db_name("prot_v4"), SeqType::Protein).unwrap();
    let old = whole.date().unwrap();
    let copy = |name: &str, date: &[u8]| {
        copy_database("prot_v4", &["pin", "phr", "psq"], &dir);
        for ext in ["pin", "phr", "psq"] {
            std::fs::rename(
                dir.join(format!("prot_v4.{ext}")),
                dir.join(format!("{name}.{ext}")),
            )
            .unwrap();
        }
        let index = dir.join(format!("{name}.pin"));
        let mut bytes = std::fs::read(&index).unwrap();
        let at = bytes.windows(old.len()).position(|w| w == old).unwrap();
        bytes[at..at + date.len()].copy_from_slice(date);
        std::fs::write(&index, bytes).unwrap();
        dir.join(name).to_str().unwrap().to_string()
    };
    let (good, bad) = (copy("good", b""), copy("bad", b"\xff\xc3"));
    std::fs::write(dir.join("both.pal"), "TITLE both\nDBLIST good bad\n").unwrap();
    let both = dir.join("both").to_str().unwrap().to_string();

    let alone = SeqDb::open(&bad, SeqType::Protein).unwrap();
    assert!(alone.date().unwrap().starts_with(b"\xff\xc3"));
    for name in [format!("{good} {bad}"), both.clone()] {
        let db = SeqDb::open(&name, SeqType::Protein).unwrap();
        assert_eq!(db.num_seqs(), 2 * alone.num_seqs(), "{name}");
        let error = db.date().unwrap_err();
        assert!(
            error.get_msg().starts_with(b"Time string '\xff\xc3"),
            "{name}"
        );
        // The reports ask the date of each name alone: a name of both volumes fails there.
        let records = db.read_name_records(name.as_bytes(), false);
        if name == both {
            assert!(matches!(records, Err(SeqDbError::Ncbi(_))), "{records:?}");
        } else {
            records.unwrap();
            assert!(db.name_records()[1].date.starts_with(b"\xff\xc3"));
        }
    }
}

/// Compares whole databases outside the repository with their FASTA files.
///
/// `LOSAT_SEQDB_FULL_CHECK` lists `prot|nucl,DATABASE,FASTA` triples separated
/// by `;`. Every sequence is read in blocks of 16 MiB and compared with the
/// FASTA record of the same position; every title is compared too.
#[test]
#[ignore = "needs LOSAT_SEQDB_FULL_CHECK (databases outside the repository)"]
fn full_databases_match_their_fasta() {
    let spec = std::env::var("LOSAT_SEQDB_FULL_CHECK").expect("LOSAT_SEQDB_FULL_CHECK");
    for triple in spec.split(';').filter(|s| !s.is_empty()) {
        let parts: Vec<&str> = triple.split(',').collect();
        assert_eq!(parts.len(), 3, "prot|nucl,DATABASE,FASTA");
        let seqtype = match parts[0] {
            "prot" => SeqType::Protein,
            "nucl" => SeqType::Nucleotide,
            other => panic!("unknown sequence type {other}"),
        };
        let db = SeqDb::open(parts[1], seqtype).unwrap_or_else(|e| panic!("{}: {e}", parts[1]));
        let records = read_fasta(Path::new(parts[2]));
        assert_eq!(
            db.num_seqs() as usize,
            records.len(),
            "{}: sequences",
            parts[1]
        );
        let mut next = 0u32;
        let mut blocks = 0u32;
        let mut letters = 0u64;
        let mut longest = 0usize;
        let mut ambiguous_sequences = 0u32;
        while let Some(range) = db.next_block(next, 16 << 20) {
            let block = db.read_block(range).expect("read block");
            for i in 0..block.len() {
                let ordinal = next + i as u32;
                let record = &records[ordinal as usize];
                let what = format!("{} ordinal {ordinal}", parts[1]);
                check_sequence(&block, i, &record.seq, &what);
                letters += record.seq.len() as u64;
                longest = longest.max(record.seq.len());
                if seqtype == SeqType::Nucleotide && !block.ambiguity_bytes(i).is_empty() {
                    ambiguous_sequences += 1;
                }
                let deflines = db.deflines(ordinal).expect("deflines");
                assert_eq!(deflines.len(), 1, "{what}: one definition line");
                assert_eq!(deflines[0].title, record.title, "{what}: title");
                assert_eq!(deflines[0].bl_ord_id, ordinal, "{what}: BL_ORD_ID");
            }
            next = range.end_ordinal();
            blocks += 1;
        }
        assert_eq!(next, db.num_seqs());
        assert_eq!(db.total_length(), letters, "{}: letters", parts[1]);
        assert_eq!(
            db.max_length().unwrap() as usize,
            longest,
            "{}: longest",
            parts[1]
        );
        println!(
            "{}: {} sequences, {} letters, longest {}, {} volumes, {} blocks, {} sequences with ambiguity data, title {:?}, date {:?}: all equal to {}",
            parts[1],
            db.num_seqs(),
            letters,
            longest,
            db.volumes().len(),
            blocks,
            ambiguous_sequences,
            String::from_utf8_lossy(db.title()),
            db.date().map(String::from_utf8_lossy),
            parts[2]
        );
    }
}

// ---------------------------------------------------------------------------
// The database search path: what NCBI BLAST+ 2.17.0 does with the name given
// to `-db`. `expected/search_path/*.tsv` were written from runs of NCBI's
// blastp and blastdbcmd (script `db3_path_cases.py` of the campaign's task
// folder; see `tests/seqdb/README.md`). The tests build the same directory
// tree and never change the current directory or the environment of the test
// process: the search path is a value. They run on Unix: the directory
// names, the symbolic links and the file modes of the tables are Unix's.

/// A field of the tables: backslash escapes, `\s` for a space at either end
/// and `\e` for an empty field.
#[cfg(unix)]
fn unescape(field: &str) -> String {
    let mut out = String::with_capacity(field.len());
    let mut chars = field.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('r') => out.push('\r'),
            Some('s') => out.push(' '),
            Some('e') => {}
            Some(other) => out.push(other),
            None => out.push('\\'),
        }
    }
    out
}

/// The rows of `expected/search_path/NAME` (`header`: the first line names the
/// columns and is left out).
#[cfg(unix)]
fn search_path_table(name: &str, header: bool) -> Vec<Vec<String>> {
    let path = fixture_dir().join("expected/search_path").join(name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{name}: {e}"));
    text.split('\n')
        .skip(usize::from(header))
        .filter(|line| !line.is_empty())
        .map(|line| line.split('\t').map(unescape).collect())
        .collect()
}

/// Builds the directory tree of `expected/search_path/layout.tsv` under a new
/// temporary directory and returns its guard and its path without symbolic
/// links, as the operating system reports a current directory.
#[cfg(unix)]
fn search_path_sandbox(tag: &str, layout: &str) -> (crate::utils::test_dir::TempDir, PathBuf) {
    use std::os::unix::fs::PermissionsExt;
    let dir = temp_dir(tag);
    let root = dir.canonicalize().unwrap();
    let root_str = root.to_str().expect("temporary directory is UTF-8");
    let source = fixture_dir().join("db");
    for op in search_path_table(layout, false) {
        let op: Vec<&str> = op.iter().map(String::as_str).collect();
        match op.as_slice() {
            ["dir", path] => std::fs::create_dir_all(root.join(path)).unwrap(),
            ["copy", from, to] => {
                std::fs::copy(source.join(from), root.join(to)).unwrap();
            }
            ["text", to, content] => {
                std::fs::write(root.join(to), content.replace("{R}", root_str)).unwrap();
            }
            ["symlink", target, to] => {
                std::os::unix::fs::symlink(target.replace("{R}", root_str), root.join(to)).unwrap();
            }
            ["mode", path, bits] => {
                let mode = u32::from_str_radix(bits, 8).unwrap();
                std::fs::set_permissions(root.join(path), std::fs::Permissions::from_mode(mode))
                    .unwrap();
            }
            ["patch", from, to, offset, byte] => {
                let mut bytes = std::fs::read(source.join(from)).unwrap();
                bytes[offset.parse::<usize>().unwrap()] = u8::from_str_radix(byte, 16).unwrap();
                std::fs::write(root.join(to), bytes).unwrap();
            }
            ["trunc", from, to, length] => {
                let bytes = std::fs::read(source.join(from)).unwrap();
                let length: i64 = length.parse().unwrap();
                let keep = if length >= 0 {
                    length as usize
                } else {
                    bytes.len() - length.unsigned_abs() as usize
                };
                std::fs::write(root.join(to), &bytes[..keep]).unwrap();
            }
            other => panic!("unknown layout line {other:?}"),
        }
    }
    (dir, root)
}

/// The search path of a table row: `<unset>` and `<none>` stand for a
/// variable that is not set and a registry without the entry.
#[cfg(unix)]
fn row_search_path(cwd: &Path, blastdb: &str, registry: &str) -> SearchPath {
    SearchPath::new(
        cwd,
        (blastdb != "<unset>").then(|| std::ffi::OsStr::new(blastdb)),
        (registry != "<none>").then_some(registry.as_bytes()),
    )
}

/// Compares what LOSAT does with one row with what NCBI did.
/// `row`: NCBI's outcome, title, sequences, volumes, error, exit status.
#[cfg(unix)]
fn check_search_path_row(
    id: &str,
    name: &str,
    search: &SearchPath,
    row: &[String],
    losat: &str,
    place: &dyn Fn(&str) -> String,
) {
    let (ncbi, title, sequences, volumes, error, status) =
        (&row[0], &row[1], &row[2], &row[3], &row[4], &row[5]);
    // The tables hold the value of blastp's `-db`, which the program trims. A
    // search program reads the first header of each volume where NCBI makes its formatter,
    // after the check of the XInclude formats (`algorithm::common::database::FormatterReads`).
    let name = db_argument_name(name);
    let opened = SeqDb::open_in(name.as_bytes(), SeqType::Protein, search)
        .and_then(|db| db.has_parsed_seqids().map(|parsed| (db, parsed)));
    // A database with parsed Seq-ids, which the search programs read (line DBID); NCBI's
    // outcome is that of its formatters (an `other` row).
    if losat == "parsed" {
        let (_, parsed) = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        assert!(parsed, "{id}: parsed Seq-ids");
        return;
    }
    let opened = opened.map(|(db, parsed)| {
        assert!(!parsed, "{id}: parsed Seq-ids");
        db
    });

    // A volume without its sequence file: NCBI's search fails when it reads
    // the first sequence, with the search stage's own text and exit status.
    if let Some(text) = losat.strip_prefix("search:") {
        let db = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        let read = db.read_sequence(0).expect_err("the first read fails");
        assert_eq!(read.ncbi_search_message(), Some(text), "{id}: {read:?}");
        assert_eq!(*error, format!("BLAST engine error: {text}"), "{id}");
        assert_eq!(status, "3", "{id}: exit status of an engine error");
        return;
    }
    // A volume without its header file: NCBI opens the file at the first read of
    // a header, which a search makes after its search (`SeqDb::open_in`); the
    // error is the reader's.
    if losat == "header" {
        let db = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        db.read_sequence(0)
            .unwrap_or_else(|e| panic!("{id}: the sequence file: {e:?}"));
        let read = db.deflines(0).expect_err("the first header read fails");
        assert_eq!(
            read.ncbi_message(),
            Some(place(error).into_bytes()),
            "{id}: {read:?}"
        );
        assert_eq!(status, "2", "{id}: exit status of a database error");
        return;
    }
    // A cut index inside the first 4 KiB page that NCBI opens with 0 sequences (`blastp` then
    // reports `BLAST engine error: Database memory map file error`, exit 3).
    if losat == "zero_oids" {
        let db = opened.unwrap_or_else(|e| panic!("{id}: LOSAT does not open it: {e:?}"));
        assert_eq!(db.num_seqs(), 0, "{id}: expected 0 sequences");
        return;
    }
    // Databases LOSAT refuses on purpose, whatever NCBI does with them.
    if let Some((kind, text)) = losat.split_once(':') {
        let error = match opened {
            Ok(_) => panic!("{id}: opened, expected {losat}"),
            Err(error) => error,
        };
        let matches = match (kind, &error) {
            ("unsupported", SeqDbError::Unsupported { message, .. })
            | ("ncbi_crashes", SeqDbError::NcbiCrashes { message, .. })
            | ("format", SeqDbError::Format { message, .. }) => message.contains(text),
            _ => false,
        };
        assert!(matches, "{id}: expected {losat}, got {error:?}");
        assert_eq!(error.ncbi_message(), None, "{id}: a refusal of LOSAT");
        return;
    }

    match ncbi.as_str() {
        "ok" => {
            let db = opened.unwrap_or_else(|e| panic!("{id}: NCBI opens it, LOSAT: {e:?}"));
            assert_eq!(String::from_utf8_lossy(db.title()), *title, "{id}: title");
            // blastdbcmd -info prints `GetNumSeqs`: the walk of NSEQ (line RG, D1a).
            assert_eq!(
                db.printed_num_seqs().to_string(),
                *sequences,
                "{id}: sequences"
            );
            let listed =
                super::alias::info_volumes(name.as_bytes(), SeqType::Protein, search).unwrap();
            let expected: Vec<Vec<u8>> = volumes
                .split(" | ")
                .map(|v| place(v).into_bytes())
                .collect();
            assert_eq!(listed, expected, "{id}: volumes");
        }
        "error" => {
            assert_eq!(status, "2", "{id}: exit status of a database error");
            let error_text = match opened {
                Ok(_) => panic!("{id}: LOSAT opens it, NCBI: {error}"),
                Err(e) => e
                    .ncbi_message()
                    .unwrap_or_else(|| panic!("{id}: not an NCBI error: {e:?}")),
            };
            assert_eq!(error_text, place(error).into_bytes(), "{id}: error text");
        }
        other => panic!("{id}: outcome {other} needs a `losat` column"),
    }
}

/// `expected/search_path/cases.tsv`: one row per `-db` name with a current
/// directory, `BLASTDB` and the registry value.
#[cfg(unix)]
#[test]
fn a_name_is_found_where_ncbi_finds_it() {
    let (_dir, root) = search_path_sandbox("search-path", "layout.tsv");
    let root_str = root.to_str().unwrap().to_string();
    let place = |value: &str| value.replace("{R}", &root_str);
    let rows = search_path_table("cases.tsv", true);
    for row in &rows {
        assert_eq!(row.len(), 13, "{row:?}");
        let (id, cwd, blastdb, registry, name) = (&row[0], &row[1], &row[2], &row[3], &row[4]);
        let search = row_search_path(&root.join(cwd), &place(blastdb), &place(registry));
        check_search_path_row(id, &place(name), &search, &row[5..11], &row[12], &place);
    }
    assert!(rows.len() > 100, "{} cases", rows.len());
}

/// `expected/search_path/relative.tsv`: relative directories in `BLASTDB` and
/// in the registry value, run from the crate root, where Cargo runs the tests
/// of the crate. The fixtures of `tests/seqdb/db` are read in place.
#[cfg(unix)]
#[test]
fn relative_directories_are_used_as_they_are_written() {
    let cwd = std::env::current_dir().unwrap();
    let crate_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    if cwd.canonicalize().ok() != crate_root.canonicalize().ok() {
        eprintln!("skipped: the tests do not run in the crate root");
        return;
    }
    let cwd_str = cwd.to_str().unwrap().to_string();
    let place = |value: &str| value.replace("{P}", &cwd_str);
    let rows = search_path_table("relative.tsv", true);
    for row in &rows {
        assert_eq!(row.len(), 11, "{row:?}");
        let (id, blastdb, registry, name) = (&row[0], &row[1], &row[2], &row[3]);
        let search = row_search_path(&cwd, blastdb, registry);
        check_search_path_row(id, name, &search, &row[4..10], "", &place);
    }
    assert!(rows.len() >= 15, "{} cases", rows.len());
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5932-5946 and
// c++/src/app/blast/blast_app_util.hpp:185-203 (cited at `DbFile::open` and
// at `SeqDbError::ncbi_message`).
/// `expected/search_path/open_cases.tsv`: files without read permission and a
/// directory that cannot be searched. LOSAT opens a volume's files at other
/// moments than NCBI (NCBI maps the sequence and header files when the
/// search reads them), so the text compared is that of the first error LOSAT
/// meets when it opens the database and reads its first sequence and title.
/// The rows with a limit of open files are not run here (the limit belongs
/// to the process); `ncbis_errors_are_told_from_losats` covers their text.
#[cfg(unix)]
#[test]
fn files_that_cannot_be_opened_give_ncbis_errors() {
    use std::os::unix::fs::PermissionsExt;
    let (_dir, root) = search_path_sandbox("search-path-open", "open_layout.tsv");
    let root_str = root.to_str().unwrap().to_string();
    let place = |value: &str| value.replace("{R}", &root_str);
    // The administrator reads files of any mode: nothing to compare then.
    let readable_anyway = std::fs::File::open(root.join("d/nopin.pin")).is_ok();
    let rows = search_path_table("open_cases.tsv", true);
    let mut compared = 0;
    for row in &rows {
        assert_eq!(row.len(), 12, "{row:?}");
        let (id, cwd, blastdb, name, limit) = (&row[0], &row[1], &row[2], &row[3], &row[4]);
        let (blastp, blastp_error, losat) = (&row[5], &row[6], &row[11]);
        if !limit.is_empty() || readable_anyway {
            continue;
        }
        let search = row_search_path(&root.join(cwd), &place(blastdb), "<none>");
        let first_error = SeqDb::open_in(place(name).as_bytes(), SeqType::Protein, &search)
            .and_then(|db| {
                db.read_sequence(0)?;
                db.deflines(0).map(|_| db.num_seqs())
            });
        if let Some(text) = losat.strip_prefix("search:") {
            // The sequence file: NCBI's search stage reports the failure in
            // its own words and with exit status 3.
            let error = first_error.expect_err("the first read fails");
            assert_eq!(error.ncbi_search_message(), Some(text), "{id}: {error:?}");
            assert_eq!(*blastp_error, format!("BLAST engine error: {text}"), "{id}");
            assert_eq!(row[7], "3", "{id}: exit status of an engine error");
        } else if let Some((_, text)) = losat.split_once(':') {
            assert!(
                matches!(&first_error, Err(SeqDbError::Unsupported { message, .. }) if message.contains(text)),
                "{id}: expected {losat}, got {first_error:?}"
            );
        } else if blastp == "ok" {
            assert!(first_error.is_ok(), "{id}: {first_error:?}");
        } else {
            assert_eq!(
                blastp, "error",
                "{id}: an outcome that needs a `losat` column"
            );
            let message = first_error
                .err()
                .and_then(|error| error.ncbi_message())
                .unwrap_or_else(|| panic!("{id}: no NCBI error"));
            assert_eq!(message, place(blastp_error).into_bytes(), "{id}");
            assert_eq!(row[7], "2", "{id}: exit status of a database error");
        }
        compared += 1;
    }
    assert!(readable_anyway || compared >= 8, "{compared} cases");
    // Directories are opened again before the tree is removed.
    let closed = root.join("d/closed");
    std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o755)).unwrap();
}

/// The string of the search path, and the errors of a search path that
/// cannot be used.
#[test]
fn the_search_path_string_and_its_errors() {
    let cwd = std::env::current_dir().unwrap();
    let cwd_str = cwd.to_str().unwrap();
    let search = SearchPath::new(&cwd, None, None);
    // The directory is the one the operating system reports; its spelling
    // is compared on Unix only (the Windows rules of NCBI's path
    // normalisation are ported from the source and have no oracle run).
    if cfg!(unix) {
        assert_eq!(search.as_bytes(), format!("{cwd_str}::").as_bytes());
    }
    // The path of the process starts with the same directory, whatever
    // `BLASTDB` holds.
    assert!(SearchPath::from_environment(None)
        .as_bytes()
        .starts_with(cwd_str.as_bytes()));
    // A registry entry adds its value and a separator, also when it is empty.
    let with_entry = SearchPath::new(&cwd, None, Some(b"".as_slice()));
    let separator = if cfg!(windows) { b';' } else { b':' };
    assert_eq!(
        with_entry.as_bytes(),
        [search.as_bytes(), &[separator]].concat()
    );

    // `CSeqDB::CSeqDB` (seqdb.cpp:155-165) and `x_ExpandAliases` on an empty
    // list (seqdbalias.cpp:740-754).
    let message = |name: &str| {
        SeqDb::open_in(name.as_bytes(), SeqType::Protein, &search)
            .unwrap_err()
            .ncbi_message()
    };
    assert_eq!(
        message("").as_deref(),
        Some(b"Database name is required.".as_slice())
    );
    assert_eq!(
        message("  ").as_deref(),
        Some(b"No database names were passed to CSeqDB::CSeqDB().".as_slice())
    );
    // A program trims the value of `-db` before it opens the database
    // (blast_args.cpp:2472-2476).
    assert_eq!(db_argument_name(" \t db one\r\n\x0b\x0c "), "db one");
    assert_eq!(db_argument_name(" \t "), "");
    assert_eq!(db_argument_name("\u{a0}db"), "\u{a0}db");
    let error = SeqDb::open_in(b"no_such_database", SeqType::Nucleotide, &search).unwrap_err();
    assert_eq!(
        error.ncbi_message(),
        Some(
            format!(
                "No alias or index file found for nucleotide database [no_such_database] in \
                 search path [{}]. Please verify the spelling of the BLAST database and its \
                 molecule type.",
                String::from_utf8_lossy(search.as_bytes())
            )
            .into_bytes()
        )
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
// (the texts of `eTooManyOpenFiles` and `eMemoryMappingFailure`, cited at
// `SeqDbError::ncbi_message`).
/// Which errors are NCBI's own, and their texts.
#[test]
fn ncbis_errors_are_told_from_losats() {
    let path = PathBuf::from("/data/db.pin");
    let format = |message: &str| SeqDbError::Format {
        path: path.clone(),
        message: message.to_string(),
    };
    for message in [
        "Error: Not a valid version 4 or 5 database.",
        "Error: requested sequence type does not match DB.",
        "Illegal configuration: DB alias files are mutually recursive.",
    ] {
        assert_eq!(
            format(message).ncbi_message().as_deref(),
            Some(message.as_bytes())
        );
    }
    assert_eq!(
        format("index file ends inside a field").ncbi_message(),
        None
    );
    assert_eq!(
        SeqDbError::NotFound("Error: File (/data/db.psq) not found.".to_string().into())
            .ncbi_message(),
        Some(b"Error: File (/data/db.psq) not found.".to_vec())
    );
    let unsupported = SeqDbError::Unsupported {
        path: path.clone(),
        message: "x".to_string(),
    };
    assert_eq!(unsupported.ncbi_message(), None);
    assert_eq!(unsupported.ncbi_search_message(), None);
    assert_eq!(SeqDbError::Range("x".to_string()).ncbi_message(), None);
    // Inside the search NCBI replaces the reader's text (local_blast.cpp:240-252).
    assert_eq!(
        SeqDbError::NotFound("Error: File (/data/db.psq) not found.".to_string().into())
            .ncbi_search_message(),
        Some("Database memory map file error")
    );
    let io = |code: i32| std::io::Error::from_raw_os_error(code);
    assert_eq!(
        SeqDbError::Io {
            path: path.clone(),
            source: io(5)
        }
        .ncbi_message(),
        None
    );
    // An error without an operating system code is LOSAT's.
    assert_eq!(
        SeqDbError::Open {
            path: path.clone(),
            source: std::io::Error::other("x")
        }
        .ncbi_message(),
        None
    );
    // A read that ended early (the file became shorter after it was opened) is LOSAT's: NCBI ends
    // by SIGBUS where its mapped bytes are gone (line WQA D18), in LOSAT's words of a file that
    // cannot be read, not a refusal of the database (`is_unreadable`, review M1).
    let short = SeqDbError::Read {
        path: path.clone(),
        source: std::io::Error::from(std::io::ErrorKind::UnexpectedEof),
    };
    assert_eq!(short.ncbi_message(), None);
    assert_eq!(short.ncbi_search_message(), None);
    assert_eq!(short.ncbi_request_message(), None);
    assert!(short.is_unreadable());
    assert!(short
        .to_string()
        .starts_with("/data/db.pin cannot be read: "));
    // The same at the first byte (no system code, so no NCBI text).
    let first = SeqDbError::Map {
        path: path.clone(),
        len: 768,
        source: std::io::Error::from(std::io::ErrorKind::UnexpectedEof),
    };
    assert_eq!(first.ncbi_message(), None);
    assert!(first.is_unreadable());
    #[cfg(unix)]
    {
        // EACCES (13), EMFILE (24) and ENFILE (23) on Linux and macOS.
        assert_eq!(
            SeqDbError::Open {
                path: path.clone(),
                source: io(13)
            }
            .ncbi_message()
            .as_deref(),
            Some(
                b"Database memory map file error - CMemoryFile: Cannot memory map file \
                  '/data/db.pin':Permission denied"
                    .as_slice()
            )
        );
        assert_eq!(
            SeqDbError::Open {
                path: path.clone(),
                source: io(13)
            }
            .ncbi_search_message(),
            Some("Database memory map file error")
        );
        for code in [23, 24] {
            let error = SeqDbError::Open {
                path: path.clone(),
                source: io(code),
            };
            let text = "Too many open files, please raise the open file limit";
            assert_eq!(error.ncbi_message().as_deref(), Some(text.as_bytes()));
            assert_eq!(error.ncbi_search_message(), Some(text));
        }
        // blastdbcmd's request writes the exception's own message, without the search programs'
        // words around it (NCBI BLAST+ 2.17.0, line WQA D18 probe 8).
        for (code, strerror) in [(13, "Permission denied"), (24, "Too many open files")] {
            let error = SeqDbError::Open {
                path: path.clone(),
                source: io(code),
            };
            assert_eq!(
                error.ncbi_request_message(),
                Some(
                    format!("CMemoryFile: Cannot memory map file '/data/db.pin':{strerror}")
                        .into_bytes()
                )
            );
        }
        assert_eq!(
            SeqDbError::NotFound(b"LMDB runtime error: mdb_env_open: Permission denied".to_vec())
                .ncbi_request_message()
                .as_deref(),
            Some(b"LMDB runtime error: mdb_env_open: Permission denied".as_slice())
        );
        // A first byte that the system refuses to read where the file is opened (EIO, 5) is
        // NCBI's failed mapping of the whole file (NCBI BLAST+ 2.17.0 with `mmap()` failing with
        // EIO, line WQA D18 probe 3).
        let read = SeqDbError::Map {
            path: path.clone(),
            len: 768,
            source: io(5),
        };
        assert_eq!(
            read.ncbi_message().as_deref(),
            Some(
                b"Database memory map file error - Cannot map file '/data/db.pin' to memory \
                  (offset=0, length=768): Input/output error"
                    .as_slice()
            )
        );
        assert_eq!(
            read.ncbi_search_message(),
            Some("Database memory map file error")
        );
        assert!(!read.is_unreadable());
        // A later read that the system refuses: where NCBI's mapped bytes are not given (SIGBUS),
        // LOSAT's own error (review M1 of D18).
        let later = SeqDbError::Read {
            path: path.clone(),
            source: io(5),
        };
        assert_eq!(later.ncbi_message(), None);
        assert_eq!(later.ncbi_search_message(), None);
        assert_eq!(later.ncbi_request_message(), None);
        assert!(later.is_unreadable());
        assert_eq!(
            later.to_string(),
            "/data/db.pin cannot be read: Input/output error (os error 5)"
        );
    }
    // LOSAT Web: the WASI codes give the native CLI's texts on Linux (EACCES 2, EIO 29, EMFILE 33),
    // not wasi-libc's (`I/O error`).
    #[cfg(target_os = "wasi")]
    {
        let wasi = std::io::Error::from_raw_os_error;
        let open = |code: i32| SeqDbError::Open {
            path: path.clone(),
            source: wasi(code),
        };
        assert_eq!(
            open(2).ncbi_message().as_deref(),
            Some(
                b"Database memory map file error - CMemoryFile: Cannot memory map file \
                  '/data/db.pin':Permission denied"
                    .as_slice()
            )
        );
        assert_eq!(
            open(33).ncbi_message().as_deref(),
            Some(b"Too many open files, please raise the open file limit".as_slice())
        );
        let read = SeqDbError::Map {
            path: path.clone(),
            len: 768,
            source: wasi(29),
        };
        assert_eq!(
            read.ncbi_message().as_deref(),
            Some(
                b"Database memory map file error - Cannot map file '/data/db.pin' to memory \
                  (offset=0, length=768): Input/output error"
                    .as_slice()
            )
        );
    }
}

/// A database file whose first byte the system does not give where it is opened (a picked file
/// of LOSAT Web that changed after the pick, a failing disk) is NCBI's error of a file it cannot
/// map, not LOSAT's refusal of the database (line WQA D18, 2026-11-21): the read of the one
/// constructor of `DbFile` (`with_handle`, `open`) through a handle that the system refuses to
/// read (a directory's, EISDIR). A read that fails after the first byte is LOSAT's own error.
#[cfg(target_os = "linux")]
#[test]
fn a_file_whose_bytes_cannot_be_read_gives_ncbis_mapping_error() {
    let dir = temp_dir("read-refused");
    let mapping = |path: &Path, len: u64| {
        format!(
            "Database memory map file error - Cannot map file '{}' to memory (offset=0, \
             length={len}): Is a directory",
            path.display()
        )
        .into_bytes()
    };
    let path = dir.join("db.phr");
    let handle = std::fs::File::open(&dir).unwrap();
    let error = file::DbFile::with_handle(&path, handle, 10849)
        .expect_err("a directory's handle is not read");
    assert!(
        matches!(error, SeqDbError::Map { len: 10849, .. }),
        "{error:?}"
    );
    assert_eq!(error.ncbi_message(), Some(mapping(&path, 10849)));
    assert_eq!(
        error.ncbi_search_message(),
        Some("Database memory map file error")
    );
    // `DbFile::open` reads through the same constructor.
    let path = dir.join("db.psq");
    std::fs::write(&path, [7u8; 40]).unwrap();
    file::refused_reads::refuse(&path, &dir);
    let error = file::DbFile::open(&path).expect_err("the first byte is not read");
    assert_eq!(error.ncbi_message(), Some(mapping(&path, 40)));
    // A file whose first byte is read, and whose later bytes are not.
    let path = dir.join("db.pin");
    let short = dir.join("short");
    std::fs::write(&path, [7u8; 40]).unwrap();
    std::fs::write(&short, [7u8]).unwrap();
    file::refused_reads::refuse(&path, &short);
    let opened = file::DbFile::open(&path).expect("the first byte is read");
    let error = opened
        .read_exact_at(&mut [0u8; 4], 4)
        .expect_err("not read");
    assert!(matches!(error, SeqDbError::Read { .. }), "{error:?}");
    assert_eq!(error.ncbi_message(), None);
    assert!(error.is_unreadable());
}

/// `has_parsed_seqids` leaves a header file whose bytes cannot be read to the first read of a
/// header, where NCBI maps the file (after the outfmt 0 prolog; line WQA D18 review M2): a first
/// byte that the system refuses ([`SeqDbError::Map`], NCBI's text there) and a later read
/// ([`SeqDbError::Read`], LOSAT's own error).
#[cfg(target_os = "linux")]
#[test]
fn has_parsed_seqids_leaves_an_unreadable_header_file_to_its_first_read() {
    let dir = temp_dir("parsed-unreadable");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let name = dir.join("prot_v4").to_str().unwrap().to_string();
    // The header file under the name the reader opens it by, its links followed (`ncbi_dir`).
    let phr = ncbi_dir(&dir).join("prot_v4.phr");
    let len = std::fs::metadata(&phr).unwrap().len();
    file::refused_reads::refuse(&phr, &dir);
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    assert!(!db.has_parsed_seqids().unwrap());
    let error = db.deflines(0).expect_err("the header file is not read");
    assert_eq!(
        error.ncbi_message(),
        Some(
            format!(
                "Database memory map file error - Cannot map file '{}' to memory (offset=0, \
                 length={len}): Is a directory",
                phr.display()
            )
            .into_bytes()
        )
    );
    let later = temp_dir("parsed-unreadable-later");
    copy_database("prot_v4", &["pin", "psq", "phr"], &later);
    let name = later.join("prot_v4").to_str().unwrap().to_string();
    let short = later.join("short");
    std::fs::write(
        &short,
        &std::fs::read(later.join("prot_v4.phr")).unwrap()[..1],
    )
    .unwrap();
    file::refused_reads::refuse(&ncbi_dir(&later).join("prot_v4.phr"), &short);
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    assert!(!db.has_parsed_seqids().unwrap());
    let error = db.deflines(0).expect_err("the header is not read");
    assert!(matches!(error, SeqDbError::Read { .. }), "{error:?}");
    assert!(error.is_unreadable());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:126-133 (cited at
// `SeqDb::has_parsed_seqids`)
/// The check of a database's Seq-ids leaves no header file of a volume open, whether the volumes
/// store parsed Seq-ids or not, and a read of a header opens the file of its volume alone: NCBI
/// opens a header file at the first read of a header of its volume, so a `-db` of many names or
/// volumes holds the files of the volumes with hits. A second question opens nothing.
#[cfg(target_os = "linux")]
#[test]
fn has_parsed_seqids_leaves_no_header_file_open() {
    let dir = temp_dir("parsed-open-files");
    copy_database("prot_mv", &["pal"], &dir);
    for volume in 0..6 {
        copy_database(
            &format!("prot_mv.{volume:02}"),
            &["pin", "psq", "phr"],
            &dir,
        );
    }
    copy_database("prot_ids_v4", &["pin", "psq", "phr"], &dir);
    // The header files of `dir` that this process holds (the tests of other threads have
    // folders of their own).
    let open_headers = || {
        let mut open: Vec<String> = std::fs::read_dir("/proc/self/fd")
            .unwrap()
            .filter_map(|entry| std::fs::read_link(entry.ok()?.path()).ok())
            .filter(|file| file.starts_with(std::fs::canonicalize(&*dir).unwrap()))
            .filter(|file| file.extension().is_some_and(|ext| ext == "phr"))
            .map(|file| file.file_name().unwrap().to_str().unwrap().to_string())
            .collect();
        open.sort();
        open
    };
    for (name, parsed) in [("prot_mv", false), ("prot_ids_v4", true)] {
        let path = dir.join(name).to_str().unwrap().to_string();
        let db = SeqDb::open(&path, SeqType::Protein).unwrap();
        assert_eq!(db.has_parsed_seqids().unwrap(), parsed, "{name}");
        assert_eq!(open_headers(), [""; 0], "{name}");
        // A report's read of the last sequence's header: its volume's file, which stays open.
        db.defline_set(db.num_seqs() - 1).unwrap();
        let last = db.volumes().last().unwrap().base().file_name().unwrap();
        let last = format!("{}.phr", last.to_str().unwrap());
        assert_eq!(open_headers(), [last.as_str()], "{name}");
        assert_eq!(db.has_parsed_seqids().unwrap(), parsed, "{name}");
        assert_eq!(open_headers(), [last.as_str()], "{name}");
    }
    // The answer is kept: without its header file a volume counts as one without parsed Seq-ids
    // where it is asked first, and a database that was asked before answers as before.
    let path = dir.join("prot_ids_v4").to_str().unwrap().to_string();
    let asked = SeqDb::open(&path, SeqType::Protein).unwrap();
    assert!(asked.has_parsed_seqids().unwrap());
    std::fs::remove_file(dir.join("prot_ids_v4.phr")).unwrap();
    assert!(asked.has_parsed_seqids().unwrap());
    let unasked = SeqDb::open(&path, SeqType::Protein).unwrap();
    assert!(!unasked.has_parsed_seqids().unwrap());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:117-134
/// Threads that read a volume first at the same time open its header file once, and its sequence
/// file once (`Volume::lazy_file`), as NCBI's do; before, such a search could fail at a limit of
/// open files that holds each file once. With threads, NCBI and LOSAT open the sequence file of
/// every volume of the range that a thread takes, also of one that a negative seqid list leaves out
/// whole, so such a search can still need more open files than one with one thread.
#[cfg(target_os = "linux")]
#[test]
fn threads_that_read_a_volume_first_open_its_files_once() {
    const THREADS: usize = 4;
    let dir = temp_dir("open-once");
    copy_database("prot_v4", &["pin", "psq", "phr"], &dir);
    let name = dir.join("prot_v4").to_str().unwrap().to_string();
    let db = SeqDb::open(&name, SeqType::Protein).unwrap();
    let read_header = || db.deflines(0).map(|_| ());
    let read_sequence = || db.volumes()[0].open_sequence_file();
    let reads: [(&str, &(dyn Fn() -> Result<(), SeqDbError> + Sync)); 2] =
        [("phr", &read_header), ("psq", &read_sequence)];
    for (extension, read) in reads {
        let file = ncbi_dir(&dir).join(format!("prot_v4.{extension}"));
        file::refused_reads::watch(&file);
        let start = std::sync::Barrier::new(THREADS);
        std::thread::scope(|scope| {
            for _ in 0..THREADS {
                scope.spawn(|| {
                    start.wait();
                    read().unwrap();
                });
            }
        });
        assert_eq!(file::refused_reads::openings(&file), Some(1), "{extension}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:213-262
/// The opening of a database of one name keeps nothing of what its LMDB files list: it reads the
/// file of each run of volumes that names it, as NCBI makes an entry of each run (a file named by
/// two runs is read twice). The opening of a list keeps it for the reports, whose openings of each
/// name alone then read none of the files again.
#[cfg(target_os = "linux")]
#[test]
fn only_a_list_keeps_what_its_lmdb_files_list() {
    let dir = temp_dir("lmdb-runs");
    for (sub, volumes) in [
        ("d1", ["nucl_mv.00", "nucl_mv.01"].as_slice()),
        ("d2", ["nucl_mv.00"].as_slice()),
    ] {
        let into = dir.join(sub);
        std::fs::create_dir(&into).unwrap();
        for volume in volumes {
            copy_database(volume, &["nin", "nsq", "nhr"], &into);
        }
        copy_database("nucl_mv", &["ndb"], &into);
    }
    // In NCBI's order of the volumes, d2/nucl_mv.00 comes between the two of d1.
    std::fs::write(
        dir.join("runs.nal"),
        "DBLIST d1/nucl_mv.00 d2/nucl_mv.00 d1/nucl_mv.01\n",
    )
    .unwrap();
    let lmdb = ncbi_dir(&dir).join("d1").join("nucl_mv.ndb");
    file::refused_reads::watch(&lmdb);
    let runs = dir.join("runs").to_str().unwrap().to_string();
    let one = SeqDb::open(&runs, SeqType::Nucleotide).unwrap();
    assert_eq!(one.volumes().len(), 3);
    assert_eq!(file::refused_reads::openings(&lmdb), Some(2));
    let list = format!("{runs} {runs}");
    let db = SeqDb::open(&list, SeqType::Nucleotide).unwrap();
    assert_eq!(file::refused_reads::openings(&lmdb), Some(3));
    db.read_name_records(list.as_bytes(), false).unwrap();
    assert_eq!(db.name_records().len(), 2);
    assert_eq!(file::refused_reads::openings(&lmdb), Some(3));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
/// The record of a name of a `-db` list, opened alone, reads the header of its volume's index file
/// that the list's opening read (`Volume::open_again`), and opens the file again only where the
/// name's alias file makes it scan its totals (an id list), whose lengths the arrays of the file
/// hold, as NCBI's opening of the name opens it again; held arrays are shared and read again from
/// no file.
#[cfg(target_os = "linux")]
#[test]
fn a_name_opened_alone_opens_its_index_file_again_only_for_its_scan() {
    let idlist = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let dir = temp_dir("names-alone-index");
    for file in [
        "g4.pin",
        "g4.phr",
        "g4.psq",
        "g4.psd",
        "g4.psi",
        "g4_sqff.pal",
        "sq_ff.txt",
    ] {
        std::fs::copy(idlist.join(file), dir.join(file)).unwrap();
    }
    let index = ncbi_dir(&dir).join("g4.pin");
    file::refused_reads::watch(&index);
    let name = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let mut openings = 0;
    for (names, scans) in [(["g4", "g4"], false), (["g4", "g4_sqff"], true)] {
        let list = names.map(name).join(" ");
        let db = SeqDb::open(&list, SeqType::Protein).unwrap();
        openings += 1;
        assert_eq!(
            file::refused_reads::openings(&index),
            Some(openings),
            "{list}: the list's opening"
        );
        if scans && !db.volumes()[0].index().holds_offsets() {
            openings += 1;
        }
        db.read_name_records(list.as_bytes(), false).unwrap();
        assert_eq!(db.name_records().len(), 2, "{list}");
        assert_eq!(
            file::refused_reads::openings(&index),
            Some(openings),
            "{list}: the records"
        );
    }
}

/// Opens a database as a search program would and prints what a program
/// would report, for checks by hand against NCBI that need a property of the
/// process (its current directory, `BLASTDB`, its limit of open files).
///
/// `LOSAT_SEQDB_OPEN_PROBE` is `prot|nucl,NAME`; the registry value comes
/// from `LOSAT_SEQDB_OPEN_PROBE_REGISTRY` when it is set. Every sequence and
/// title is read, so that all the files of all the volumes are opened.
#[test]
#[ignore = "needs LOSAT_SEQDB_OPEN_PROBE (a check by hand)"]
fn open_probe() {
    let spec = std::env::var("LOSAT_SEQDB_OPEN_PROBE").expect("LOSAT_SEQDB_OPEN_PROBE");
    let (kind, name) = spec.split_once(',').expect("prot|nucl,NAME");
    let seqtype = match kind {
        "prot" => SeqType::Protein,
        "nucl" => SeqType::Nucleotide,
        other => panic!("unknown sequence type {other}"),
    };
    let registry = std::env::var("LOSAT_SEQDB_OPEN_PROBE_REGISTRY").ok();
    let search = SearchPath::from_environment(registry.as_deref().map(str::as_bytes));
    let outcome =
        SeqDb::open_in(db_argument_name(name).as_bytes(), seqtype, &search).and_then(|db| {
            for ordinal in 0..db.num_seqs() {
                db.read_sequence(ordinal)?;
                db.deflines(ordinal)?;
            }
            Ok(db)
        });
    match outcome {
        Ok(db) => println!(
            "probe: ok: {} sequences in {} volume(s), title {:?}",
            db.num_seqs(),
            db.volumes().len(),
            String::from_utf8_lossy(db.title())
        ),
        Err(error) => match error.ncbi_message() {
            Some(text) => println!(
                "probe: BLAST Database error: {}",
                String::from_utf8_lossy(&text)
            ),
            None => println!("probe: LOSAT: {error}"),
        },
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbisam.cpp:1201-1209 (quoted
// at `isam::index_exists`): `IndexExists` is `CFile::Exists` of both files, `IsFile`.
/// Review 4 of line DBID loadord, H1: a directory in place of a file of a version 4 volume's
/// string ISAM (`.psi`, `.psd`) or PIG ISAM (`.ppi`, `.ppd`) is no ISAM, as NCBI's `IndexExists`
/// says: the lookup finds nothing in the volume, with no error. An index file that is a regular
/// file and does not open (mode 000) is NCBI's `Could not open input file` at the lookup.
#[test]
fn a_directory_in_place_of_an_isam_file_is_no_isam() {
    use super::damaged_files_tests::{copy_fixtures, name};
    use crate::utils::test_dir::TempDir;
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/blastdbcmd/db/m");
    let accession = super::seqidlist::parse_list_id(b"ref|XP_1001.1|").unwrap();
    // The lookups of `pmg` (XP_1001.1 and PIG 1001 at OID 0): the string ISAM's, then the PIG
    // ISAM's.
    let lookups = |db: &SeqDb| {
        (
            db.seqid_lookup()
                .unwrap()
                .seqid_to_oids(&accession, true)
                .map_err(|error| error.to_string()),
            db.id_lookup()
                .unwrap()
                .pig_to_oid(1001)
                .map_err(|error| error.to_string()),
        )
    };
    let intact = TempDir::unique("damaged-isamdir");
    copy_fixtures(&intact, &source, &["pmg"]);
    let db = SeqDb::open(&name(&intact, "pmg"), SeqType::Protein).unwrap();
    assert_eq!(lookups(&db), (Ok(vec![0]), Ok(Some(Some(0)))));
    for ext in ["psi", "psd", "ppi", "ppd"] {
        let dir = TempDir::unique("damaged-isamdir");
        copy_fixtures(&dir, &source, &["pmg"]);
        let file = dir.join(format!("pmg.{ext}"));
        std::fs::remove_file(&file).unwrap();
        std::fs::create_dir(&file).unwrap();
        std::fs::write(file.join("placeholder"), b"").unwrap();
        let db = SeqDb::open(&name(&dir, "pmg"), SeqType::Protein).unwrap();
        let (string, pig) = lookups(&db);
        if ext.starts_with("ps") {
            assert_eq!((string, pig), (Ok(Vec::new()), Ok(Some(Some(0)))), "{ext}");
        } else {
            // No volume has PIG files: NCBI's OID is never set.
            assert_eq!((string, pig), (Ok(vec![0]), Ok(None)), "{ext}");
        }
    }
    #[cfg(unix)]
    for ext in ["psi", "ppi"] {
        use std::os::unix::fs::PermissionsExt;
        let dir = TempDir::unique("damaged-isamdir");
        copy_fixtures(&dir, &source, &["pmg"]);
        let file = dir.join(format!("pmg.{ext}"));
        std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o000)).unwrap();
        if std::fs::File::open(&file).is_ok() {
            // A user that reads every file (root): nothing fails to open.
            continue;
        }
        let db = SeqDb::open(&name(&dir, "pmg"), SeqType::Protein).unwrap();
        let (string, pig) = lookups(&db);
        let failed = if ext == "psi" {
            string.unwrap_err()
        } else {
            pig.unwrap_err()
        };
        assert!(
            failed.starts_with("Error: Could not open input file ("),
            "{ext}: {failed}"
        );
        std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o644)).unwrap();
    }
}

// Line DBID pfoff-1 (DECISIONS 62): the places of NCBI's throws of the reader's texts, of which
// segmasker 2.17.0 names those of the alias reader, `CSeqDB` and `CSeqDBExtFile` (review of line
// RG item K2, L2), and of a lookup's, of which blastp 2.17.0 names `GetDbi` for the accession
// table (outfmt 15 of `pP pU`, `R/mixdb2/review1/out/ncbi/bp.lim1.U2.15.err`); every place
// reports `eInvalid`. The reader never throws `GetDbi`'s texts (review 1 of item pfoff-1, L4: its
// read-only open throws lmdb's `mdb_dbi_open` error for a missing `volname` or `volinfo` first,
// `seqdb::DATABASE_ERROR_SITES`), and no lookup was seen to throw another text.
#[test]
fn the_places_of_ncbis_throws_are_known_by_the_start_of_their_texts() {
    let place = |text: &str| {
        let site = throw_site(text.as_bytes()).unwrap_or_else(|| panic!("{text}"));
        assert_eq!(site.kind, "CSeqDBException::eInvalid", "{text}");
        (site.file, site.line, site.function.unwrap())
    };
    let get_dbi = super::lookup_throw_site(b"DB contains no accession info.").unwrap();
    assert_eq!(get_dbi.kind, "CSeqDBException::eInvalid");
    assert_eq!(
        (get_dbi.file, get_dbi.line, get_dbi.function.unwrap()),
        (
            "src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp",
            142,
            "BLASTDB::ncbi::CBlastLMDBManager::CBlastEnv::GetDbi"
        )
    );
    for text in [
        "DB contains no accession info.",
        "DB contains no vol info.",
        "DB contains no tax id info",
    ] {
        assert_eq!(throw_site(text.as_bytes()), None, "{text}");
    }
    for text in [
        "DB contains no vol info.",
        "DB contains no tax id info",
        "Database name is required.",
        "Error: File (x.pos) not found.",
    ] {
        assert_eq!(super::lookup_throw_site(text.as_bytes()), None, "{text}");
    }
    assert_eq!(
        place("No alias or index file found for protein database [x] in search path [y]."),
        (
            "src/objtools/blast/seqdb_reader/seqdbalias.cpp",
            320,
            "BLASTDB::ncbi::CSeqDBAliasNode::x_ResolveNames"
        )
    );
    assert_eq!(place("Error: File (x.pin) not found.").1, 128);
    assert_eq!(place("Database name is required.").1, 162);
    // The message of an OID list file that is not a file (`SeqDbError::MemoryMap`), as segmasker
    // 2.17.0 names its place (probe mk of line RG D1b).
    assert_eq!(
        place("To be memory mapped the file must exist: '/x/none.msk'"),
        (
            "include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp",
            718,
            "ncbi::CSeqDBFileMemMap::Init"
        )
    );
    // The texts of `CATCH_ALL` for the codes `eTooManyOpenFiles` and `eMemoryMappingFailure`
    // (`SeqDbError::ncbi_message`), and every other text, have no known place.
    for text in [
        "Too many open files, please raise the open file limit",
        "Database memory map file error - CMemoryFile: Cannot memory map file 'x':No such file",
        "Illegal configuration: DB alias files are mutually recursive.",
        "Accessions to Oids lookup error in x",
    ] {
        assert_eq!(throw_site(text.as_bytes()), None, "{text}");
    }
    // The places that blastdbcheck 2.17.0 names (rows pp_p4_ver7, d_p4_pin_nucl_prot, a_gizero,
    // pp_p5_pdb_cut and d_n5_no_ndb of row RG-D2b).
    assert_eq!(place("Error: Not a valid version 4 or 5 database.").1, 182);
    assert_eq!(
        place("Error: requested sequence type does not match DB."),
        (
            "src/objtools/blast/seqdb_reader/seqdbfile.cpp",
            223,
            "BLASTDB::ncbi::CSeqDBIdxFile::CSeqDBIdxFile"
        )
    );
    assert_eq!(place("Specified file is empty.").1, 864);
    assert_eq!(place("LMDB runtime error: MDB_INVALID").1, 95);
    let missing = missing_lmdb_file(Path::new("/x/p5.pdb"));
    let text = missing.ncbi_request_message().unwrap();
    assert_eq!(throw_site(&text).map(|site| site.line), Some(88));
    // A list of volumes of both versions names one of two throws (rows mix45_v4 and mix45_v5).
    for (version4_after_version5, line) in [(true, 225), (false, 232)] {
        let error = SeqDbError::MixedVersions {
            path: PathBuf::from("/x/p4"),
            version4_after_version5,
        };
        assert_eq!(
            error.ncbi_message().as_deref(),
            Some(MIXED_VERSIONS.as_bytes())
        );
        let site = error.throw_site().unwrap();
        assert_eq!(
            (site.line, site.function),
            (line, Some("BLASTDB::ncbi::CSeqDBLMDBSet::CSeqDBLMDBSet"))
        );
    }
}

// NCBI's cache of a volume's header records (`SeqDb::read_header_record`, cited there): a read
// finds the record that its slot (the OID in the volume modulo 256, by volume) holds, else reads
// it, and the record holds the slot after either.
#[test]
fn header_reads_go_through_256_slots_per_volume() {
    let db = SeqDb::open(&db_name("prot_mv"), SeqType::Protein).unwrap();
    assert!(!db.replaced_titles());
    db.note_replaced_title();
    assert!(db.replaced_titles());
    let at = |volume, vol_oid| SeqLocation {
        volume,
        vol_oid,
        id: vol_oid,
    };
    assert_eq!(db.read_header_record(at(0, 1)), HeaderRead::Read);
    assert_eq!(db.read_header_record(at(0, 1)), HeaderRead::Cached);
    // Another volume has its own slots.
    assert_eq!(db.read_header_record(at(1, 1)), HeaderRead::Read);
    assert_eq!(db.read_header_record(at(0, 1)), HeaderRead::Cached);
    // OIDs 256 apart share a slot; the last read holds it.
    assert_eq!(db.read_header_record(at(0, 257)), HeaderRead::Read);
    assert_eq!(db.read_header_record(at(0, 1)), HeaderRead::Read);
    assert_eq!(db.read_header_record(at(0, 1)), HeaderRead::Cached);
    assert_eq!(db.read_header_record(at(1, 1)), HeaderRead::Cached);
    assert_eq!(db.read_header_record(at(0, 2)), HeaderRead::Read);
}

// A load that NCBI may have made or not leaves its slot with what it held or with the load's record:
// a read of either is open, with the other one named (none where the run's loads are not modelled),
// a read of a third record is a sure read, and the slot is known after each.
#[test]
fn a_load_that_may_not_be_made_leaves_its_header_slot_open() {
    let db = SeqDb::open(&db_name("prot_mv"), SeqType::Protein).unwrap();
    let at = |vol_oid| SeqLocation {
        volume: 0,
        vol_oid,
        id: vol_oid,
    };
    let after_load = |loaded, read, modelled| {
        db.restart_header_reads();
        assert_eq!(db.read_header_record(at(2)), HeaderRead::Read);
        db.header_load_unsure(at(loaded), modelled);
        let first = db.read_header_record(at(read));
        assert_eq!(db.read_header_record(at(read)), HeaderRead::Cached);
        first
    };
    assert_eq!(after_load(258, 2, true), HeaderRead::Unsure(Some(at(258))));
    assert_eq!(after_load(258, 258, true), HeaderRead::Unsure(Some(at(2))));
    assert_eq!(after_load(258, 2, false), HeaderRead::Unsure(None));
    assert_eq!(after_load(258, 514, true), HeaderRead::Read);
    // A load of the record that the slot holds changes nothing.
    assert_eq!(after_load(2, 2, true), HeaderRead::Cached);
    assert_eq!(after_load(2, 258, true), HeaderRead::Read);
}

// The loads that LOSAT does not model wait for the next read of a header record, which they come
// before: until then the walk of their batch's reports leaves out those that no load reads.
#[test]
fn a_pending_load_opens_its_header_slot_unless_it_is_left_out() {
    let db = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_big_p");
    let db = SeqDb::open(db.to_str().unwrap(), SeqType::Protein).unwrap();
    let read = |ordinal| db.read_header_record(db.location_of(ordinal).unwrap());
    let pending = || {
        let mut held = Vec::new();
        db.narrow_header_loads(|loads| held.clone_from(loads));
        held
    };
    // The next read of the sequence 2 after a batch that read it and 258, of one slot, with the
    // loads of 2 and of the subject 3, whose lookup gives 258, pending, of which those of the
    // subjects `kept` are left (all where the walk does not narrow them).
    let by_lookup = HeaderLoad {
        read: 258,
        subject: 3,
    };
    let loads = [HeaderLoad::own(2), by_lookup];
    let next = |kept: Option<&[u32]>| {
        db.restart_header_reads();
        assert!(pending().is_empty());
        assert_eq!(read(2), HeaderRead::Read);
        assert_eq!(read(258), HeaderRead::Read);
        db.pend_header_loads(&loads);
        assert_eq!(pending(), loads);
        if let Some(kept) = kept {
            db.narrow_header_loads(|loads| loads.retain(|load| kept.contains(&load.subject)));
        }
        let next = read(2);
        assert!(pending().is_empty());
        assert_eq!(read(2), HeaderRead::Cached);
        next
    };
    assert_eq!(next(None), HeaderRead::Unsure(None));
    assert_eq!(next(Some(&[2])), HeaderRead::Unsure(None));
    // The load that reads 258 finds its record in the slot.
    assert_eq!(next(Some(&[3])), HeaderRead::Read);
    assert_eq!(next(Some(&[])), HeaderRead::Read);
    // A run's start again forgets what is pending.
    db.pend_header_loads(&[by_lookup]);
    db.restart_header_reads();
    assert!(pending().is_empty());
}
