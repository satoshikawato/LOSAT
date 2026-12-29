//! The reading of damaged database files that the damaged-input tests (`damaged_files_tests.rs`,
//! `seqid_taxid_damaged_tests.rs`, `tax_sqlite_tests.rs`) and the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) share: each function opens the files and reads them through the calls that
//! the programs make, and takes every error as an answer. Compiled for tests and under
//! `cfg(losat_fuzz)`, never in a build of the product.
//!
//! No NCBI counterpart: test plumbing.

use std::collections::BTreeSet;
use std::fmt::Debug;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::path::{Path, PathBuf};

use super::alias::SearchPath;
use super::filter::{DbList, PigList, SeqidList, TaxidList};
use super::isam::{seqdb_simplify_accession, NegativeOids, SiOid, StringIsam};
use super::isam_num::NumericIsam;
use super::lmdb_read::{Env, ReadError};
use super::seqidlist::{parse_list_id, read_si_list};
use super::tax_files::{self, OidSeqIds, OidTaxIds, TaxError};
use super::tax_sqlite::TaxonomySqlite;
use super::taxdb::TaxDb;
use super::volume::SequenceBlock;
use super::{id_list, seqidlist};
use super::{RebuildDna, SeqDb, SeqDbError, SeqType};

/// The most sequences read of a damaged database. The fixtures hold at most 30 (`alias_nested`).
const MAX_ORDINALS: u32 = 64;
/// The most block or header ranges read of a damaged database.
const MAX_BLOCKS: usize = 64;

/// What the cases of one target file gave.
#[derive(Default)]
pub(crate) struct Tally {
    pub(crate) opened: usize,
    pub(crate) errors: usize,
    pub(crate) digest: u64,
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
pub(crate) fn exercise(dir: &Path, name: &str, seqtype: SeqType, masks: bool, tally: &mut Tally) {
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
        // Each of the three visits ends after `MAX_ORDINALS` sequences: the ranges of a damaged
        // count hold up to 65,536, each an error of the same kind.
        let mut left = [MAX_ORDINALS; 3];
        for range in ranges {
            db.visit_deflines(range, |_, result| {
                tally.check(result);
                left[0] -= 1;
                left[0] > 0
            });
            db.visit_defline_taxids(range, |_, result| {
                tally.check(result);
                left[1] -= 1;
                left[1] > 0
            });
            db.visit_defline_set_taxids(range, |_, result| {
                tally.check(result);
                left[2] -= 1;
                left[2] > 0
            });
            if left.contains(&0) {
                break;
            }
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

pub(crate) fn taxsqlite_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxsqlite")
}

/// The most OIDs read from a damaged OID-to-taxids or OID-to-seqids file (besides its last OID,
/// the one past it and `u32::MAX`), and the most ordinal ids of a restricted database listed. The
/// fixtures hold at most 14 OIDs (`tx`).
const MAX_OIDS: u64 = 16;

/// The text of an error, with the forms in which LOSAT reports it.
trait ErrorText {
    fn text(&self) -> String;
}

impl ErrorText for SeqDbError {
    fn text(&self) -> String {
        format!(
            "{self} {:?} {:?}",
            self.ncbi_message(),
            self.ncbi_search_message()
        )
    }
}

impl ErrorText for String {
    fn text(&self) -> String {
        self.clone()
    }
}

impl ErrorText for ReadError {
    fn text(&self) -> String {
        self.to_string()
    }
}

impl ErrorText for TaxError {
    fn text(&self) -> String {
        format!(
            "{self} {} {}",
            String::from_utf8_lossy(&self.message(b"db")),
            self.detail()
        )
    }
}

/// The header record of each sequence of the database at `path` (its name without an extension),
/// cut by the offsets of the index. The database is a good one.
pub(crate) fn header_records(path: &Path, protein: bool) -> Vec<Vec<u8>> {
    let seqtype = if protein {
        SeqType::Protein
    } else {
        SeqType::Nucleotide
    };
    let db =
        SeqDb::open(path.to_str().expect("a UTF-8 path"), seqtype).expect("the database opens");
    let mut records = Vec::new();
    for volume in &db.volumes {
        for oid in 0..volume.num_oids() {
            records.push(volume.header_bytes(oid).expect("the record reads"));
        }
    }
    records
}

/// What the readers of one case gave: how many opened, and a digest (`DefaultHasher::new`, whose
/// keys are fixed) of every value read and every error text.
#[derive(Default)]
pub(crate) struct Trace {
    pub(crate) opened: usize,
    digest: DefaultHasher,
}

impl Trace {
    /// An opened reader, or `None` after adding the error to the digest.
    fn open<T, E: ErrorText>(&mut self, result: Result<T, E>) -> Option<T> {
        match result {
            Ok(value) => {
                self.opened += 1;
                Some(value)
            }
            Err(error) => {
                error.text().hash(&mut self.digest);
                None
            }
        }
    }

    /// A reader that may be absent (`Ok(None)`, which is not counted as opened).
    fn open_some<T, E: ErrorText>(&mut self, result: Result<Option<T>, E>) -> Option<T> {
        match result {
            Ok(None) => {
                "absent".hash(&mut self.digest);
                None
            }
            result => self.open(result).flatten(),
        }
    }

    /// A value read, or the error, added to the digest.
    fn read<T: Debug, E: ErrorText>(&mut self, result: Result<T, E>) {
        match result {
            Ok(value) => self.note(&value),
            Err(error) => error.text().hash(&mut self.digest),
        }
    }

    pub(crate) fn note<T: Debug + ?Sized>(&mut self, value: &T) {
        // Hashed piece by piece: the text of a large value is no allocation of the reader's.
        struct Text<'a>(&'a mut DefaultHasher);
        impl std::fmt::Write for Text<'_> {
            fn write_str(&mut self, piece: &str) -> std::fmt::Result {
                self.0.write(piece.as_bytes());
                Ok(())
            }
        }
        std::fmt::Write::write_fmt(&mut Text(&mut self.digest), format_args!("{value:?}"))
            .expect("the text of a value");
        // The end of a value, as `str` marks it.
        self.digest.write_u8(0xff);
    }

    /// A long run of bytes read, without the text of `note`, which takes about a microsecond a byte
    /// in the sanitized build. The text of a post is one: a damaged file can have a post for each byte.
    pub(crate) fn note_bytes(&mut self, bytes: &[u8]) {
        bytes.hash(&mut self.digest);
    }

    pub(crate) fn finish(&self) -> (usize, u64) {
        (self.opened, self.digest.finish())
    }
}

/// The ids of the lines of a string ISAM data file (`key 0x02 oid 0x0a`): about eight spread over
/// the file and the last, then ids before the first and after the last line, an accession with a
/// version the file does not hold, and one (of `prot_v4`) with and without its version.
pub(crate) fn string_keys(data: &[u8]) -> Vec<Vec<u8>> {
    let lines: Vec<&[u8]> = data
        .split(|&byte| byte == b'\n')
        .filter_map(|line| line.split(|&byte| byte == 2).next())
        .filter(|key| !key.is_empty())
        .collect();
    let step = lines.len().div_ceil(8).max(1);
    let mut keys: Vec<Vec<u8>> = lines.iter().step_by(step).map(|key| key.to_vec()).collect();
    keys.push(lines.last().unwrap().to_vec());
    for key in [
        &b"0"[..],
        b"zzzz",
        b"aaa00001.9",
        b"xp_000011.2",
        b"xp_000011",
    ] {
        keys.push(key.to_vec());
    }
    keys
}

/// The GIs of a numeric ISAM data file of 4-byte keys (big-endian pairs of an unsigned GI and an
/// OID).
pub(crate) fn file_gis(data: &[u8]) -> Vec<i64> {
    data.chunks_exact(8)
        .map(|pair| i64::from(u32::from_be_bytes(pair[..4].try_into().unwrap())))
        .collect()
}

/// What the ISAM sweep of a database looks up.
pub(crate) struct IsamQueries {
    /// Ids of the string ISAM ([`string_keys`]).
    keys: Vec<Vec<u8>>,
    /// The GIs of the numeric ISAM, each with its neighbours, and numbers outside every file.
    gis: Vec<i64>,
    /// Up to 5 of the `keys`, two ids that neither file holds and 4 of the file's GIs (as `gi|N`),
    /// of those that parse as the ids of a seqid list.
    pub(crate) list: Vec<Vec<u8>>,
    /// The OID count of the volume, for the negative scan.
    vol_end: u32,
}

impl IsamQueries {
    pub(crate) fn new(keys: Vec<Vec<u8>>, file_gis: &[i64], vol_end: u32) -> Self {
        let mut gis = vec![0, -5, i64::from(u32::MAX) + 1, i64::MAX];
        gis.extend(file_gis.iter().flat_map(|&gi| [gi - 1, gi, gi + 1]));
        let parses = |id: &Vec<u8>| parse_list_id(id).is_ok();
        let mut list: Vec<Vec<u8>> = keys
            .iter()
            .filter(|id| parses(id))
            .take(5)
            .cloned()
            .collect();
        let absent = [&b"zzzz"[..], b"aaa00001.9"].map(<[u8]>::to_vec);
        list.extend(absent.into_iter().filter(parses));
        let gi_ids = file_gis.iter().map(|gi| format!("gi|{gi}").into_bytes());
        list.extend(gi_ids.filter(parses).take(4));
        Self {
            keys,
            gis,
            list,
            vol_end,
        }
    }
}

/// The string and numeric ISAMs of the version 4 database `stem` in `dir`, read directly and
/// through the lookups of [`SeqDb`]: `blastdbcmd -entry` with a GI or an accession, the search's
/// lookup of the reported Seq-ids, and `-seqidlist` and `-negative_seqidlist` (`restrict`).
pub(crate) fn read_isams(
    dir: &Path,
    stem: &str,
    seqtype: SeqType,
    queries: &IsamQueries,
    trace: &mut Trace,
) {
    let IsamQueries {
        keys,
        gis,
        list,
        vol_end,
    } = queries;
    let letter = match seqtype {
        SeqType::Protein => 'p',
        SeqType::Nucleotide => 'n',
    };
    let file = |ext: &str| dir.join(format!("{stem}.{letter}{ext}"));
    if let Some(isam) = trace.open(StringIsam::open(&file("si"), &file("sd"))) {
        trace.note(&isam.id_bounds());
        for key in keys {
            trace.read(isam.string_search(key));
            trace.read(isam.string_to_oids(key, false, true));
            trace.read(isam.string_to_oids(key, true, false));
        }
        let mut ids: Vec<SiOid> = keys.iter().map(|key| SiOid::new(key.clone())).collect();
        trace.read(isam.ids_to_oids(0, &mut ids, &mut false));
        trace.note(&ids);
        let mut negative_ids = keys.to_vec();
        let mut negative = NegativeOids::new();
        trace.read(isam.negative_scan(
            0,
            i32::try_from(*vol_end).unwrap(),
            &mut negative_ids,
            &mut negative,
        ));
        trace.note(&negative);
        // The search programs look ids up in the index kept in memory (`lookup.rs`).
        if let Some(kept) = trace.open(isam.keep_index()) {
            for key in keys {
                trace.read(kept.string_search(key));
            }
        }
    }
    if let Some(isam) = trace.open_some(NumericIsam::open_volume(&dir.join(stem), seqtype)) {
        for &gi in gis {
            trace.read(isam.id_to_oid(gi));
        }
    }
    let name = dir.join(stem);
    let Some(db) = trace.open(SeqDb::open(name.to_str().unwrap(), seqtype)) else {
        return;
    };
    let Some(lookup) = trace.open(db.id_lookup()) else {
        return;
    };
    for &gi in gis {
        trace.read(lookup.gi_to_oid(gi));
    }
    for key in keys {
        if let Ok(simplified) = seqdb_simplify_accession(key) {
            trace.read(lookup.accession_to_oids_v4(key, &simplified));
        }
    }
    read_seqid_lookups(&db, list, trace);
    read_seqid_lists(name.to_str().unwrap(), seqtype, list, trace);
}

/// The search's lookup of the Seq-ids of the reported sequences (`seqid_to_oids`).
fn read_seqid_lookups(db: &SeqDb, ids: &[Vec<u8>], trace: &mut Trace) {
    let Some(lookup) = trace.open(db.seqid_lookup()) else {
        return;
    };
    for id in ids {
        if let Ok(id) = parse_list_id(id) {
            trace.read(lookup.seqid_to_oids(&id, true));
        }
    }
}

/// `-seqidlist` and `-negative_seqidlist`: the database `name` restricted to a text list of `ids`.
fn read_seqid_lists(name: &str, seqtype: SeqType, ids: &[Vec<u8>], trace: &mut Trace) {
    let mut text = Vec::new();
    for id in ids {
        text.extend_from_slice(id);
        text.push(b'\n');
    }
    for negative in [false, true] {
        let mut warnings = Vec::new();
        let file = read_si_list(&text, &mut warnings).unwrap();
        let list = DbList::Seqids(SeqidList { negative, file });
        read_restricted(name, seqtype, &list, trace);
    }
}

/// The database `name` restricted to `list`, and the OIDs of its first ordinal ids.
fn read_restricted(name: &str, seqtype: SeqType, list: &DbList, trace: &mut Trace) {
    let Ok(mut db) = SeqDb::open(name, seqtype) else {
        return;
    };
    let mut warnings = Vec::new();
    trace.read(db.restrict(list, &mut warnings));
    trace.note(&warnings);
    let ordinals = db.num_seqs().min(MAX_OIDS as u32);
    let oids: Vec<u32> = (0..ordinals).map(|ordinal| db.oid(ordinal).get()).collect();
    trace.note(&oids);
}

/// The PIGs of `gp` (1001, 1002, 1005 and 2147483649) and numbers that it does not hold.
const GP_PIGS: [u32; 10] = [
    0,
    1,
    1000,
    1001,
    1002,
    1003,
    1005,
    2_147_483_649,
    2_147_483_650,
    u32::MAX,
];

/// The PIG ISAM of the database `gp` (`tests/db_search/idlist`) in `dir`, read directly and through
/// [`SeqDb`]: `blastdbcmd -ipg`, and `-ipglist` and `-negative_ipglist` (`restrict`).
pub(crate) fn read_pigs(dir: &Path, trace: &mut Trace) {
    let name = dir.join("gp");
    if let Some(isam) = trace.open_some(NumericIsam::open_pig_volume(&name, SeqType::Protein)) {
        for pig in GP_PIGS {
            trace.read(isam.id_to_oid(i64::from(pig)));
        }
    }
    let name = name.to_str().unwrap();
    let Some(db) = trace.open(SeqDb::open(name, SeqType::Protein)) else {
        return;
    };
    if let Some(lookup) = trace.open(db.id_lookup()) {
        for pig in GP_PIGS {
            trace.read(lookup.pig_to_oid(pig as i32));
        }
    }
    for negative in [false, true] {
        let pigs = GP_PIGS.to_vec();
        read_restricted(
            name,
            SeqType::Protein,
            &DbList::Pigs(PigList { negative, pigs }),
            trace,
        );
    }
}

/// The accessions of `p5.pdb` (`tests/seqdb/lmdb/expected/p5.pdb.txt`) with and without their
/// versions, a key of other case and keys it does not hold.
const P5_ACCESSIONS: [&[u8]; 12] = [
    b"AAA00001",
    b"AAA00001.1",
    b"AAA00001.2",
    b"BBB00001.1",
    b"CCC00001",
    b"myprot9",
    b"MYPROT9",
    b"NP_000002",
    b"P12345.2",
    b"XP_000009.1",
    b"aaa00001",
    b"ZZZ00001",
];

/// Sets of the taxids of `p5` (`expected/p5.tax.txt`: 0, 7227, 9606, 10090), with a taxid it
/// does not hold.
fn p5_tax_sets() -> Vec<BTreeSet<i32>> {
    [
        &[9606][..],
        &[10090],
        &[7227, 9606],
        &[0],
        &[1],
        &[0, 7227, 9606, 10090],
    ]
    .iter()
    .map(|set| set.iter().copied().collect())
    .collect()
}

/// The first `MAX_OIDS` OIDs of a file that claims `num_oids`, its last OID, the one past it and
/// `u32::MAX`.
fn oids_to_read(num_oids: u64) -> impl Iterator<Item = u32> {
    let past = u32::try_from(num_oids).unwrap_or(u32::MAX);
    (0..num_oids.min(MAX_OIDS) as u32).chain([past.saturating_sub(1), past, u32::MAX])
}

/// The lookup files of the LMDB database `p5`, read by the `tax_files` functions on bytes:
/// accessions to OIDs (`.pdb`), taxids to OIDs (`.ptf`, `.pto`, and `.pot` for a negative list),
/// OIDs to taxids (`.pot`) and OIDs to seqids (`.pos`). `num_oids` is the intact count (a damaged
/// volume table can claim 2^32 OIDs, whose bitmap `get_oids_for_tax_ids` would allocate).
pub(crate) fn read_lmdb_files(dir: &Path, num_oids: u32, trace: &mut Trace) {
    let file = |ext: &str| std::fs::read(dir.join(format!("p5.{ext}"))).unwrap();
    let (pdb, ptf, pto, pot, pos) = (
        file("pdb"),
        file("ptf"),
        file("pto"),
        file("pot"),
        file("pos"),
    );
    if let Some(env) = trace.open(Env::open(&pdb)) {
        trace.read(tax_files::volumes(&env));
        for acc in P5_ACCESSIONS {
            trace.read(tax_files::acc_first_oid(&env, acc));
            trace.read(tax_files::acc_oids(&env, acc));
        }
    }
    if let Some(ntf) = trace.open(Env::open(&ptf)) {
        trace.read(tax_files::get_db_tax_ids(&ntf));
        for set in p5_tax_sets() {
            trace.read(tax_files::get_oids_for_tax_ids(&ntf, &pto, num_oids, &set));
            trace.read(tax_files::negative_tax_ids_to_oids(
                &ntf, &pto, &pot, num_oids, &set,
            ));
        }
    }
    if let Some(lookup) = trace.open(OidTaxIds::open(&pot)) {
        trace.note(&lookup.num_oids());
        for oid in oids_to_read(lookup.num_oids()) {
            trace.read(lookup.taxids(oid));
        }
    }
    if let Some(lookup) = trace.open(OidSeqIds::open(&pos)) {
        trace.note(&lookup.num_oids());
        for oid in oids_to_read(lookup.num_oids()) {
            trace.read(lookup.seqids(oid));
        }
    }
}

/// The accessions of `tx` (`tests/seqdb/lmdb/tx.map`), with and without versions, and one it
/// does not hold.
const TX_ACCESSIONS: [&[u8]; 5] = [
    b"AAA00001.1",
    b"AAA00002",
    b"BBB00001.1",
    b"aaa00003.1",
    b"ZZZ00001",
];

/// The taxids of `tx` (100 to 500), with one it does not hold.
fn tx_tax_sets() -> Vec<BTreeSet<i32>> {
    [&[100][..], &[200], &[100, 200], &[500], &[999]]
        .iter()
        .map(|set| set.iter().copied().collect())
        .collect()
}

/// The database `tx` (version 5) opened by [`SeqDb`] and read through the lookups of
/// `blastdbcmd -entry` and `-entry_batch` (`accession_to_oids`, `accessions_to_oids`),
/// `blastdbcmd -tax_info` (`db_tax_ids`), the search's lookup of the reported Seq-ids,
/// `-seqidlist` and `-negative_seqidlist` (`restrict`, which reads `tx.pos` for a negative list),
/// and `-taxids` and `-negative_taxids` (`restrict_taxids`).
pub(crate) fn read_tx(dir: &Path, trace: &mut Trace) {
    let name = dir.join("tx");
    let name = name.to_str().unwrap();
    let ids: Vec<Vec<u8>> = TX_ACCESSIONS.iter().map(|acc| acc.to_vec()).collect();
    if let Some(db) = trace.open(SeqDb::open(name, SeqType::Protein)) {
        if let Some(lookup) = trace.open(db.id_lookup()) {
            for acc in TX_ACCESSIONS {
                trace.read(lookup.accession_to_oids(acc));
            }
            let mut oids = Vec::new();
            trace.read(lookup.accessions_to_oids(&ids, &mut oids));
            trace.note(&oids);
        }
        if let Some(lookup) = trace.open(db.tax_id_lookup()) {
            trace.read(lookup.db_tax_ids());
            for set in tx_tax_sets() {
                trace.read(lookup.tax_ids_to_oids(&set));
            }
        }
        read_seqid_lookups(&db, &ids, trace);
    }
    read_seqid_lists(name, SeqType::Protein, &ids, trace);
    for set in [&[100][..], &[100, 200], &[999]] {
        let set: BTreeSet<i32> = set.iter().copied().collect();
        for list in [TaxidList::Positive(set.clone()), TaxidList::Negative(set)] {
            let Ok(mut db) = SeqDb::open(name, SeqType::Protein) else {
                continue;
            };
            trace.read(db.restrict_taxids(&list));
            let ordinals = db.num_seqs().min(MAX_OIDS as u32);
            let oids: Vec<u32> = (0..ordinals).map(|ordinal| db.oid(ordinal).get()).collect();
            trace.note(&oids);
        }
    }
}

/// The taxids of `taxdb/good` (`taxdb.bti`) and taxids it does not hold.
const TAXDB_TAXIDS: [i32; 11] = [
    562,
    7777,
    9606,
    10090,
    12908,
    32630,
    99990,
    0,
    1,
    -1,
    i32::MAX,
];

/// The taxonomy name files on the search path, read by the lookups of the taxonomy columns
/// (`names`) and of the checks before a search (`offset_error_taxid`, `any_lookup_may_fail`).
pub(crate) fn read_taxdb(dir: &Path, trace: &mut Trace) {
    let search = SearchPath::new(dir, Some(dir.as_os_str()), None);
    match TaxDb::open(&search) {
        // A database that NCBI treats as missing.
        Ok(db) if db.is_missing() => trace.note(db.open_messages()),
        result => {
            let Some(db) = trace.open(result) else {
                return;
            };
            trace.note(db.open_messages());
            trace.note(&db.entry_count());
            trace.read(db.offset_error_taxid());
            trace.read(db.any_lookup_may_fail());
            for tax_id in TAXDB_TAXIDS {
                let mut messages = Vec::new();
                trace.read(db.names(tax_id, &mut messages));
                trace.note(&messages);
            }
        }
    }
}

/// The taxids whose descendants are read of the taxonomy SQLite fixture `name` (`p512.sqlite3`):
/// the root, a node without children, one it does not hold, and the three with the largest
/// subtrees of its `.ref` file.
pub(crate) fn sqlite_taxids(name: &str) -> Vec<i32> {
    let refs = taxsqlite_dir().join(name.replace(".sqlite3", ".ref"));
    let refs = std::fs::read_to_string(refs).unwrap();
    let mut big: Vec<(usize, i32)> = refs
        .lines()
        .filter(|l| !l.starts_with("wide") && !l.starts_with("full"))
        .filter_map(|l| {
            let f: Vec<&str> = l.split(' ').collect();
            Some((
                f.get(1)?.parse().ok()?,
                i32::try_from(f[0].parse::<i64>().ok()?).ok()?,
            ))
        })
        .collect();
    big.sort_unstable_by(|a, b| b.cmp(a));
    let mut ids: Vec<i32> = vec![1, 2, 705_032_704];
    ids.extend(big.iter().take(3).map(|b| b.1));
    ids
}

/// Opens the bytes of a taxonomy SQLite file and reads the descendants of `taxids`; whether it
/// opened.
pub(crate) fn read_sqlite(bytes: &[u8], taxids: &[i32]) -> bool {
    let Ok(db) = TaxonomySqlite::open(bytes) else {
        return false;
    };
    for &taxid in taxids {
        let _ = db.descendants(taxid);
    }
    true
}

/// Id list files of every kind under `tests/db_search/idlist`: text and binary, GIs, TIs, IPGs, taxids
/// and Seq-ids.
pub(crate) const ID_LIST_FILES: [&str; 16] = [
    "gi_a.txt",
    "gi_a.bin",
    "gi_long.bin",
    "gi_badcnt.bin",
    "ti_a.txt",
    "ti_a4.bin",
    "ti_a8.bin",
    "ipg_a.bin",
    "tx_a.txt",
    "tx_big.txt",
    "sq_a.txt",
    "sq_c.txt",
    "sq_ff.txt",
    "sq_v5.bsl",
    "sq_v5_zero.bsl",
    "sq_v5_zero1.bsl",
];

/// The bytes of an id list file read as each kind of list, whatever kind it is: GIs, TIs, IPGs
/// (PIGs), taxids and Seq-ids (`blastdb_aliastool -seqid_file_info` too), and each Seq-id parsed as
/// the searches parse it.
pub(crate) fn read_lists(bytes: &[u8], trace: &mut Trace) {
    trace.read(id_list::is_binary_gi_list(bytes));
    trace.read(id_list::read_gi_list(bytes));
    trace.read(id_list::read_ti_list(bytes));
    trace.read(id_list::read_pig_list(bytes));
    trace.read(id_list::read_tax_id_list(bytes));
    trace.read(seqidlist::info_text(bytes));
    let mut warnings = Vec::new();
    if let Some(list) = trace.open(read_si_list(bytes, &mut warnings)) {
        trace.note(&list.ids);
        for id in &list.ids {
            trace.note(&parse_list_id(id).is_ok());
        }
    }
    trace.note(&warnings);
    let mut warnings = Vec::new();
    if let Some(list) = trace.open(seqidlist::read_si_list_packed(bytes, &mut warnings)) {
        trace.note(&list.ids.len());
    }
}
