//! One database volume: its index, sequence and header files, and blocks of
//! sequences read by position.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, OnceLock};

use super::column::{self, Column, MASK_DATA_TITLE};
use super::file::DbFile;
use super::filter::{DeflineList, DeflineRule};
use super::header::{
    decode_defline_taxids, decode_deflines_as, decode_full, decode_full_in, holds_a_seqid, Defline,
};
use super::index::IndexFile;
use super::{SeqBlockResult, SeqDbError, SeqType, XDbIdxRead};

/// One volume of a database (`NAME.pin` / `.psq` / `.phr`, or the `n` files).
#[derive(Debug)]
pub struct Volume {
    base: PathBuf,
    /// The index file, whose header and held offset arrays the volume's openings for the records
    /// of the names of a `-db` list share ([`Volume::open_again`]).
    index: IndexFile,
    seq: OnceLock<DbFile>,
    hdr: OnceLock<DbFile>,
    /// Held while one of the two files is opened (`lazy_file`).
    opening: Mutex<()>,
    /// The definition lines a taxid or seqid list keeps (`SeqDb::restrict_taxids`,
    /// `restrict_seqids`), none without one.
    defline_rule: Option<LineRule>,
    /// Whether the alias files' `OID_MASK_TYPE` of the volume erases the definition lines of
    /// model sequences after `defline_rule` (the `fExcludeModel` bit of `m_OidMaskType`,
    /// `oid_mask::excludes_models`; `SeqDb::read_alias_tree`).
    exclude_model: bool,
    /// The id lists of the alias files that reach the volume (`m_VolumeGiLists`,
    /// `alias::AliasOids::lists`), none without one.
    alias_lines: Option<AliasLines>,
    /// The volume's `OID_MASK_TYPE` itself, 0 without one (`m_OidMaskType`): any type makes the
    /// header reads go through NCBI's filter, which needs a set (`Volume::has_oid_mask_type`).
    oid_mask_type: u32,
    /// The volume's `MEMB_BIT`, 0 without one (`m_MemBit`): a non-zero bit filters definition
    /// lines by the first entry of `Blast-def-line.memberships` before the id lists and
    /// `OID_MASK_TYPE` (`Volume::has_memb_bit`).
    memb_bit: u32,
    /// The column files (`.?xa`...), opened on first use (`m_HaveColumns`).
    columns: OnceLock<Vec<Column>>,
    /// The failure of NCBI's OID list that a search meets at its first read of a sequence
    /// (`Volume::set_sequence_read_failure`), none when the list can be built.
    read_failure: Option<super::oid_list::OidListError>,
    /// Whether a read of a header of the volume failed, and no failed RPS batch took it yet
    /// (`Volume::failed_header_read`, `Volume::take_header_read_failed`): NCBI built its OID list
    /// before it.
    header_read_failed: AtomicBool,
}

// Every read of a sequence or header indexes the volumes, one multiplication by this size:
// a field that takes the size past it costs each of them another instruction. Asserted on Linux
// alone: `PathBuf` (Windows) and `Mutex` (macOS) have other sizes elsewhere. The unit tests' build
// has fields of its own.
#[cfg(all(target_os = "linux", target_pointer_width = "64", not(test)))]
const _: () = assert!(std::mem::size_of::<Volume>() == 568);

/// The most files that the opening of a database keeps open for one volume: its index file
/// (`.nin` or `.pin`), from which the offset arrays are read by position (`IndexFile::open`); the
/// alias files are read and closed. Counted where a database opens after the room is made
/// (deltablast's domain database: `seqdb::DOMAIN_FILES`).
pub(super) const OPEN_FILES: usize = 1;

/// The files of one volume of an RPS database that `Volume::unopened_search_files` counts before
/// any of them is open: its header file; the search reads the profiles of the mapped `.rps`, not
/// the sequence file. Counted where an RPS database opens after the room is made (deltablast's
/// domain database: `seqdb::DOMAIN_FILES`).
pub(super) const RPS_SEARCH_FILES: usize = 1;

/// A list's rule for the definition lines of a volume's sequences, with the volume's `OIDStart` in
/// the database (`m_VolStart`), which NCBI adds to the tag of each `BL_ORD_ID` before the rule
/// reads the Seq-ids (`Volume::line_mask`).
#[derive(Debug)]
struct LineRule {
    rule: std::sync::Arc<DeflineRule>,
    volume_start: i32,
}

/// The alias files' id lists attached to a volume, with the volume's `OIDStart` in the database,
/// which NCBI adds to the tag of each `BL_ORD_ID` before the lists read the Seq-ids.
#[derive(Debug)]
struct AliasLines {
    lists: Vec<std::sync::Arc<super::id_list::AliasIdList>>,
    volume_start: i32,
}

/// File name of `base` with the three-letter extension `{p|n}{ext}`.
pub(super) fn with_extension(base: &Path, seqtype: SeqType, ext: &str) -> PathBuf {
    // One allocation: the name's room is reserved before the extension is added.
    let base = base.as_os_str();
    let mut name = std::ffi::OsString::with_capacity(base.len() + 2 + ext.len());
    name.push(base);
    name.push(".");
    name.push(seqtype.letter());
    name.push(ext);
    PathBuf::from(name)
}

/// The header of a sequence of a volume, with its ordinal ids still relative to the volume
/// (`Volume::header`, `SeqDb::read_header`).
#[derive(Debug)]
pub enum VolumeHeader {
    /// A record whose only Seq-ids are `gnl|BL_ORD_ID|n` of the sequence's number n in its volume
    /// (`Volume::deflines`).
    Ordinal(Vec<Defline>),
    /// A record with parsed Seq-ids (`Volume::defline_set`).
    Parsed(crate::seqid::DeflineSet),
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1804
/// The signed 32-bit length that NCBI's `CSeqDBVol::GetSeqLengthProt` and `x_GetSequence` return
/// for a protein of `residues` stored bytes: a defined 32-bit signed truncation of the stored
/// residue count, so a protein of `2^31` or more residues wraps to a negative `i32`. Nucleotide
/// lengths do not pass through here (their four-bases-per-byte overflow in NCBI is undefined
/// behaviour and LOSAT keeps them widened).
#[inline]
pub(crate) const fn ncbi_protein_length(residues: u32) -> i32 {
    residues as i32
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-344
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1828-1838
/// The whole bytes of the packed bases of a nucleotide whose bases start at offset `start` and
/// whose ambiguity data start at offset `amb`, as NCBI's `GetSeqLengthApprox`,
/// `GetSeqLengthExact` and `x_GetSequence` take them: the offsets' 64-bit difference less one,
/// narrowed to a signed 32-bit `int` (a defined conversion, kept as a protein's length keeps it:
/// `ncbi_protein_length`). It is negative where `amb <= start` and where the offsets lie `2^31`
/// bytes or more apart.
#[inline]
pub(crate) const fn ncbi_whole_bytes(start: u32, amb: u32) -> i32 {
    (amb as i32).wrapping_sub(start as i32).wrapping_sub(1)
}

/// The stored length in bases `length` of a nucleotide whose letters a reader holds, refused
/// past NCBI's signed 32-bit `int` (`refusal` names the sequence with the message): the one owner
/// of that limit (D4) and of its words. LOSAT's readers of the letters hold a position in 32 bits
/// as NCBI's do (NCBI's own length wraps there, `ncbi_nucleotide_length`); every reader that
/// keeps the limit calls this, and a reader that takes a longer sequence stops calling it.
#[inline(always)]
fn refuse_long_letters(
    length: u64,
    refusal: impl FnOnce(&str) -> SeqDbError,
) -> Result<usize, SeqDbError> {
    if length <= i32::MAX as u64 {
        Ok(length as usize)
    } else {
        Err(long_letters_refusal(refusal))
    }
}

/// The refusal of `refuse_long_letters`, its words given to `refusal`: out of line and cold, so
/// that the readers that check the limit keep only the comparison and stay small enough to
/// inline into their callers.
#[cold]
#[inline(never)]
fn long_letters_refusal(refusal: impl FnOnce(&str) -> SeqDbError) -> SeqDbError {
    refusal("the sequence is longer than a signed 32-bit length")
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-344
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1828-1838
/// The length of a nucleotide of NCBI's `whole_bytes` (`ncbi_whole_bytes`) whose last byte holds
/// `remainder` more bases (its two low bits; `oid & 3` in `GetSeqLengthApprox`): four bases a
/// whole byte plus the remainder, in 64 bits. NCBI multiplies in its 32-bit `int`, which
/// overflows (undefined in C++; NCBI's build wraps) from `2^29` whole bytes on, the sequences of
/// `2^31` bases or more; LOSAT keeps the value (PD-LOSAT-NCBI-DEFECTS approved exception 40,
/// Owner 2026-11-28, Q-D2T-APPROX=B). Every nucleotide length of the database readers is this
/// one: the approximate length of the list scan's totals, the exact one, `x_GetSequence`'s and
/// the multithreaded scan's stop. It is negative exactly where `whole_bytes` is (a remainder
/// adds at most 3), which keeps NCBI's rules for a negative length.
#[inline]
pub(crate) const fn ncbi_nucleotide_length(whole_bytes: i32, remainder: u8) -> i64 {
    whole_bytes as i64 * 4 + (remainder & 3) as i64
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-323 (cited at
// `Volume::nucleotide_length_bounds`)
/// `GetSeqLengthExact`'s length of a nucleotide whose packed bases start at `start` and whose
/// ambiguity data start at `amb_start` (`start < amb_start`), the last byte of its bases being
/// `last`: the whole bytes times four plus the count in the last byte's low two bits.
fn packed_length(start: u64, amb_start: u64, last: u8) -> u64 {
    (amb_start - start - 1) * 4 + u64::from(last & 3)
}

impl Volume {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:104-109
    /// Opens the volume `base` (a path without extension) by reading its
    /// index file. The sequence and header files are opened on first use.
    /// EXPERIMENT (LOSAT_X_DBIDXREAD): the index file stays open and its arrays
    /// are read where they are needed (`IndexFile::open`); without the switch
    /// the whole file is read and its arrays are held (`IndexFile::parse`).
    pub fn open(base: &Path, seqtype: SeqType) -> Result<Self, SeqDbError> {
        Self::open_as(base, seqtype, super::x_dbidxread())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:90
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:3311-3318
    // Opening a volume reads its index file only (seqdbvol.cpp:104-109, above `Volume::open`). Its
    // column files (`.?Xa` index, `.?Xb` / `.?Xc` data: the masks of `makeblastdb -mask_data`,
    // user columns) are opened by `x_OpenAllColumns`, which only `GetColumnBlob`,
    // `GetColumnMetaData`, `ListColumns` and `GetColumnId` call (seqdbvol.cpp:3282-3283,
    // 3300-3301, 3316-3317, 3399-3400). A search calls them only for a masking algorithm that
    // `-db_soft_mask` or `-db_hard_mask` names (blast_args.cpp:2519-2522), or an imported search
    // strategy (`-import_search_strategy`, blast_app_util.cpp:498-511; blast_formatter.cpp:370
    // likewise); without one `GetFilteringAlgorithm` is -1 (uniform_search.cpp:198, 225,
    // 303-308; seqsrc_seqdb.cpp:318-320, 727-729; seqinfosrc_seqdb.cpp:113-123;
    // align_format_util.cpp:396-403). LOSAT refuses the imported strategy and the database masks
    // but BLASTN's (series NP, M4a-2), so a search without them reads no column file, whatever
    // the files hold; BLASTN's masked search, `losat blastdbcmd` and `losat blast_formatter` with
    // an archive's filtering algorithm (`blast_formatter::archive`, the formatter's
    // `GetMaskAlgorithmDetails`) open them on first use ([`Volume::columns`]).
    /// `open` with the index read as `mode` says.
    pub(super) fn open_as(
        base: &Path,
        seqtype: SeqType,
        mode: XDbIdxRead,
    ) -> Result<Self, SeqDbError> {
        let index_path = with_extension(base, seqtype, "in");
        let index_file = IndexFile::open_file(&index_path)?;
        let index = match mode {
            XDbIdxRead::Off => IndexFile::parse(&index_file.read_all()?, seqtype, &index_path)?,
            XDbIdxRead::On => IndexFile::open(index_file, seqtype)?,
        };
        Ok(Self::of_index(base, index))
    }

    /// The volume opened again without reading the header of its index file again: as
    /// [`Volume::open`] leaves it, with no list and no file of its own open; an index file whose
    /// arrays are read from it is opened again at the first read of them, as NCBI opens it again.
    pub(super) fn open_again(&self) -> Self {
        Self::of_index(&self.base, self.index.clone())
    }

    /// The volume `base` of the index file `index`, whose other files are opened on first use.
    fn of_index(base: &Path, index: IndexFile) -> Self {
        Self {
            base: base.to_path_buf(),
            index,
            seq: OnceLock::new(),
            hdr: OnceLock::new(),
            opening: Mutex::new(()),
            defline_rule: None,
            exclude_model: false,
            alias_lines: None,
            oid_mask_type: 0,
            memb_bit: 0,
            columns: OnceLock::new(),
            read_failure: None,
            header_read_failed: AtomicBool::new(false),
        }
    }

    /// The columns of the volume, opened on first use (`CSeqDBVol::x_OpenAllColumns`); none
    /// for a volume without column files. A failed open is repeated by the next call.
    pub fn columns(&self) -> Result<&[Column], SeqDbError> {
        if let Some(columns) = self.columns.get() {
            return Ok(columns);
        }
        let columns = column::open_all(&self.base, self.index.seqtype, self.index.num_oids)?;
        Ok(self.columns.get_or_init(|| columns))
    }

    /// The files that the opening of the volume's columns keeps open (`columns`: the index file and
    /// one data file of each). It looks for the files as the opening does and opens none.
    pub(super) fn column_files(&self) -> usize {
        2 * column::found_columns(&self.base, self.index.seqtype)
    }

    /// `column_files`, 0 once the columns are open (they are then below the room's first
    /// descriptor).
    pub(super) fn unopened_column_files(&self) -> usize {
        if self.columns.get().is_some() {
            return 0;
        }
        self.column_files()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:117-134
    /// The files of the volume that a search opens after its preparation whatever its hits, where
    /// they are not open yet (they are then below the room's first descriptor:
    /// `SeqDb::on_demand_files`); it opens none. The names are those of a nucleotide database (`p`
    /// in place of `n` for a protein one), each opened at its first use (`Volume::lazy_file`), as
    /// NCBI's `x_OpenSeqFile` and `x_OpenHdrFile` open them:
    /// - the header file `.nhr` (`hdr`) where the volume has sequences: the check of the first
    ///   headers where the search makes its formatter opens it whatever the hits, reads it and
    ///   closes it again (`SeqDb::has_parsed_seqids`), and the reports open it again at their
    ///   first read of a header of the volume and keep it to the search's end (for each volume
    ///   with a reported subject);
    /// - with `sequences`, the sequence file `.nsq` (`seq`), which the search's scan opens at its
    ///   first read of a sequence of the volume (`SeqDb::search_scan_open_error`): the caller
    ///   gives it for a volume that holds a sequence of the search.
    ///
    /// Each only where it is on disk (`unopened_file`): a file that is not there opens nowhere
    /// (the check of the first headers skips a header file that it does not find).
    pub(super) fn unopened_search_files(&self, sequences: bool) -> usize {
        let header = self.num_oids() != 0 && self.unopened_file(&self.hdr, "hr");
        let sequence = sequences && self.unopened_file(&self.seq, "sq");
        usize::from(header).saturating_add(usize::from(sequence))
    }

    /// Whether the volume's file `ext` of `slot` (`lazy_file`) is not open yet and is on disk, as
    /// the count of the masks' files looks for their files (`alias::exists`); it opens none.
    fn unopened_file(&self, slot: &OnceLock<DbFile>, ext: &str) -> bool {
        slot.get().is_none()
            && super::alias::exists(&with_extension(&self.base, self.index.seqtype, ext))
    }

    /// The column titled `BlastDb/MaskData` (`CSeqDBVol::GetColumnId`), if the volume has one.
    pub fn mask_column(&self) -> Result<Option<&Column>, SeqDbError> {
        Ok(self
            .columns()?
            .iter()
            .find(|column| column.title() == MASK_DATA_TITLE))
    }

    /// Path of the volume without extension.
    pub fn base(&self) -> &Path {
        &self.base
    }

    /// The parsed index file.
    pub fn index(&self) -> &IndexFile {
        &self.index
    }

    /// Whether the volume has an index of Seq-ids (`SeqDb::has_seqid_index`).
    pub(super) fn has_seqid_index(&self) -> bool {
        ["og", "os", "si", "ni"]
            .iter()
            .any(|ext| super::alias::exists(&with_extension(&self.base, self.index.seqtype, ext)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:97-101
    // NCBI gives the volume the OIDs `[start, start + GetNumOIDs())`: none for a negative count
    // (a stored count of 2^31 or more), whose loops `0..GetNumOIDs()` run zero times and whose
    // `FindVol` finds no OID (line RG item T8m).
    /// The number of sequences the volume holds as NCBI reads them: its count
    /// ([`Volume::ncbi_num_oids`]), 0 when that is negative.
    pub fn num_oids(&self) -> u32 {
        u32::try_from(self.ncbi_num_oids()).unwrap_or(0)
    }

    /// `CSeqDBVol::GetNumOIDs`: the count of the index file as NCBI's `int`
    /// ([`IndexFile::ncbi_num_oids`]), negative for a stored count of 2^31 or more.
    pub fn ncbi_num_oids(&self) -> i32 {
        self.index.ncbi_num_oids()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:117-134
    /// The volume's file `ext`, opened in `slot` at its first read. The threads of a search that
    /// read a volume first at the same time open the file once, as NCBI's do (`m_MtxSeq`,
    /// `m_MtxHdr`): a second descriptor of it, held for a moment, would fail the search at a limit
    /// of open files that holds each file once. Inlined: every read of a block or a header comes
    /// here, and a file already open costs its caller one load and one test; the opening is out
    /// of line ([`Volume::open_lazy_file`]).
    #[inline]
    fn lazy_file<'a>(
        &self,
        slot: &'a OnceLock<DbFile>,
        ext: &str,
    ) -> Result<&'a DbFile, SeqDbError> {
        match slot.get() {
            Some(file) => Ok(file),
            None => self.open_lazy_file(slot, ext),
        }
    }

    /// The first opening of the file `ext` of [`Volume::lazy_file`], under the volume's lock, so
    /// that the threads that come at once open it once.
    #[cold]
    #[inline(never)]
    fn open_lazy_file<'a>(
        &self,
        slot: &'a OnceLock<DbFile>,
        ext: &str,
    ) -> Result<&'a DbFile, SeqDbError> {
        let _opening = self
            .opening
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(file) = slot.get() {
            return Ok(file);
        }
        let file = DbFile::open(&with_extension(&self.base, self.index.seqtype, ext))?
            .read_in_order()
            .zero_pad_last_page();
        Ok(slot.get_or_init(|| file))
    }

    fn seq_file(&self) -> Result<&DbFile, SeqDbError> {
        if let Some(failure) = &self.read_failure {
            return Err(failure.to_error());
        }
        self.lazy_file(&self.seq, "sq")
    }

    /// Makes every read of a sequence fail with `failure`, the failure of NCBI's OID list of the
    /// database, before which a search reads no sequence, or no read fail where the list is
    /// built (`None`; `SeqDb::fail_search_reads_with_oid_list`). The read of a length
    /// (`nucleotide_length_i64`, NCBI's `GetSeqLength`) builds no list and meets no failure.
    pub(super) fn set_sequence_read_failure(
        &mut self,
        failure: Option<super::oid_list::OidListError>,
    ) {
        self.read_failure = failure;
    }

    /// Opens the sequence file, as the first read of a sequence does (`seq_file`): its error
    /// where it cannot be opened, as NCBI's first read of the volume throws it.
    pub fn open_sequence_file(&self) -> Result<(), SeqDbError> {
        self.seq_file().map(|_| ())
    }

    /// The failure of NCBI's OID list that every read of a sequence of the volume meets
    /// (`set_sequence_read_failure`), none where the list is built.
    pub(super) fn sequence_read_failure(&self) -> Option<SeqDbError> {
        self.read_failure
            .as_ref()
            .map(super::oid_list::OidListError::to_error)
    }

    pub(super) fn hdr_file(&self) -> Result<&DbFile, SeqDbError> {
        self.lazy_file(&self.hdr, "hr")
    }

    fn check_range(&self, first: u32, end: u32) -> Result<(), SeqDbError> {
        if first >= end || end > self.num_oids() {
            return Err(SeqDbError::Range(format!(
                "sequences {first}..{end} are not a non-empty range of the {} sequences of {}",
                self.num_oids(),
                self.base.display()
            )));
        }
        Ok(())
    }

    /// Bytes before the first sequence that a block reads with it: the
    /// protein sentinel byte.
    fn lead(&self) -> u64 {
        match self.index.seqtype {
            SeqType::Protein => 1,
            SeqType::Nucleotide => 0,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1804
    /// The first byte of the sequence file that a block or a retrieval reads for a first
    /// sequence that starts at `start`: `start - lead()`, or 0 where the protein's residues start
    /// the file (`start` 0, no byte before them; NCBI's copying readers, `GetBioseq`,
    /// `GetSequenceAsString` and blastdbcheck's, read the residues only, so its letters are the
    /// file's first bytes, the leading NUL included). The one owner of that byte; a search refuses
    /// a protein at `start` 0 (`x_protein_read_range`).
    fn block_start(&self, start: u64) -> u64 {
        start.saturating_sub(self.lead())
    }

    /// The number of residues of protein `oid` (volume-relative), read
    /// from the index alone: `read_block(oid, oid + 1, _)`'s `protein(0).len()`.
    pub fn protein_length(&self, oid: u32) -> Result<u32, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein length of a nucleotide volume"
        );
        self.check_range(oid, oid.saturating_add(1))?;
        // One read of the two offsets, as `read_block` reads them, into a pair rather than a
        // vector (no allocation for each sequence); the residues end before the sentinel byte at
        // the start of the next sequence's offset.
        let (start, end) = self.index.sequence_range(oid)?;
        end.checked_sub(start)
            .and_then(|bytes| bytes.checked_sub(1))
            .and_then(|residues| u32::try_from(residues).ok())
            .ok_or_else(|| self.index.sequence_changed(oid, 2))
    }

    /// `protein_length` of every sequence of the volume, from one read of their offsets. Offsets that
    /// one read does not give are read one by one, for the error of the first sequence that has one.
    pub(crate) fn protein_lengths(&self) -> Result<Vec<u32>, SeqDbError> {
        let count = self.num_oids();
        let offsets = self.index.sequence_offsets(0, count).unwrap_or_default();
        let lengths: Option<Vec<u32>> = offsets
            .windows(2)
            .map(|ends| ends[1].checked_sub(ends[0])?.checked_sub(1))
            .collect();
        match lengths {
            Some(lengths) if lengths.len() == count as usize => Ok(lengths),
            _ => (0..count).map(|oid| self.protein_length(oid)).collect(),
        }
    }

    fn protein_seq_bounds(&self, oid: u32) -> Result<(u64, u64), SeqDbError> {
        self.check_range(oid, oid.saturating_add(1))?;
        self.index.sequence_range(oid)
    }

    /// The bytes of the sequence file that NCBI maps (the last page to its end,
    /// `DbFile::readable_len`), `[first, end)` in the coordinates of protein `oid`'s residues;
    /// `None` where the index or the file cannot be read.
    pub(crate) fn protein_mapped_bytes(&self, oid: u32) -> Option<(i64, i64)> {
        let (start, _) = self.protein_seq_bounds(oid).ok()?;
        let start = i64::try_from(start).ok()?;
        let end = i64::try_from(self.seq_file().ok()?.readable_len()).ok()?;
        Some((-start, end - start))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1838
    /// The refusal of NCBI's read of a byte of this volume's sequence file when the file has no
    /// bytes: NCBI maps it as a null pointer and crashes where it reads through it (the bytes of a
    /// protein of positive length, the last byte of a nucleotide that does not start at offset 0,
    /// `x_empty_file_nucleotide`). The one producer of that refusal.
    fn x_empty_file_crash(&self) -> SeqDbError {
        SeqDbError::NcbiCrashes {
            path: with_extension(&self.base, self.index.seqtype, "sq"),
            message: "the sequence file has no bytes, which NCBI maps as a null pointer"
                .to_string(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1838
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:694-710
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:375-378
    /// NCBI's read of the nucleotide that starts at offset `start` of this volume's sequence
    /// file, which has no bytes: the file maps a null pointer, so a sequence at offset 0 gets the
    /// null pointer itself, a length of -1 (`Ok`: the multithreaded scan stops there, one thread
    /// skips it, as a negative length); any other start adds its offset to the null pointer and
    /// NCBI's read of the sequence's last byte crashes (`x_empty_file_crash`). The one owner of
    /// that rule (the scan's walk, `x_first_negative_nucleotide_in`, and the block reader,
    /// `read_nucleotide_irregular_block`).
    fn x_empty_file_nucleotide(&self, start: u32) -> Result<(), SeqDbError> {
        if start == 0 {
            return Ok(());
        }
        Err(self.x_empty_file_crash())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:375-380
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4281-4287
    /// The bytes of `file` that NCBI's search reads in place for protein `named` (its OID in the
    /// messages) of positive NCBI length `len` that starts at offset `start`: the residues with
    /// the sentinel bytes around them, `start - 1 .. start + len + 1` (the preliminary stage's
    /// left extension reads the leading sentinel, `B[-1]`, where its band reaches the first
    /// residue). The copying readers' refusals hold (`x_protein_copy_range`). At `start` 0 the
    /// file has no byte before the residues for the leading sentinel that LOSAT's search block
    /// holds, refused here in LOSAT's words alone: what NCBI BLAST+ 2.17.0 does there depends on
    /// the search (in blastp, blastx and psiblast its read of the byte before the mapping ends by
    /// `SIGSEGV` where the extension reaches it, and the search completes where none does; its
    /// rpstblastn completes; probe of line RG item T8p).
    fn x_protein_read_range(
        &self,
        file: &DbFile,
        start: u64,
        len: i32,
        named: u64,
    ) -> Result<(u64, u64), SeqDbError> {
        let (_, read_end) = self.x_protein_copy_range(file, start, len)?;
        let Some(lead_start) = start.checked_sub(1) else {
            return Err(SeqDbError::Unsupported {
                path: file.path().to_path_buf(),
                message: format!(
                    "sequence {named}: start offset 0 leaves no byte before the sequence for the \
                     leading sentinel of LOSAT's search"
                ),
            });
        };
        Ok((lead_start, read_end))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1784-1804
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:755-758
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    /// Relative index of the first protein in `first..end` whose NCBI `x_GetSequence` length is
    /// negative (signed 32-bit `end - 1 - start < 0`), or `None`.
    pub(super) fn x_first_negative_protein_in(
        &self,
        first: u32,
        end: u32,
    ) -> Result<Option<u32>, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein lengths of a nucleotide volume"
        );
        self.check_range(first, end)?;
        let offsets = self.index.sequence_offsets(first, end)?;
        for (i, pair) in offsets.windows(2).enumerate() {
            let len_i32 = (pair[1] as i32)
                .wrapping_sub(1)
                .wrapping_sub(pair[0] as i32);
            if len_i32 < 0 {
                return Ok(Some(i as u32));
            }
        }
        Ok(None)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:694-710
    /// Relative index of the first nucleotide in `first..end` whose `x_GetSequence` length
    /// (`ncbi_nucleotide_length`) is negative, or `None`. Checks that the byte NCBI reads
    /// (`file[start + whole_bytes]`) lies within the mapped readable length for every scanned OID;
    /// the byte's value never decides, as the length is negative exactly where the whole bytes
    /// are (NCBI's 32-bit product, which wraps from `2^29` whole bytes on, is not kept: approved
    /// exception 40). A sequence file of no bytes maps a null pointer, which decides at the first
    /// OID (`x_empty_file_nucleotide`).
    pub(super) fn x_first_negative_nucleotide_in(
        &self,
        first: u32,
        end: u32,
        first_oid: u32,
    ) -> Result<Option<u32>, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Nucleotide,
            "nucleotide lengths of a protein volume"
        );
        self.check_range(first, end)?;
        let seq_offsets = self.index.sequence_offsets(first, end)?;
        let amb_offsets = self.index.ambiguity_offsets(first, end)?;
        let file = self.seq_file()?;
        if file.is_empty() {
            self.x_empty_file_nucleotide(seq_offsets[0])?;
            return Ok(Some(0));
        }
        let readable = file.readable_len();
        for (i, &amb) in amb_offsets.iter().enumerate() {
            let start = seq_offsets[i];
            let whole_bytes = ncbi_whole_bytes(start, amb);
            let last_pos = i64::from(start) + i64::from(whole_bytes);
            if last_pos < 0 {
                return Err(SeqDbError::NcbiCrashes {
                    path: file.path().to_path_buf(),
                    message: format!(
                        "sequence {}: ambiguity offset {amb} causes NCBI to read before the \
                         start of the sequence file mapping",
                        u64::from(first_oid) + i as u64
                    ),
                });
            }
            if (last_pos as u64) >= readable {
                file.x_check_range(last_pos as u64, last_pos as u64 + 1)?;
            }
            if whole_bytes < 0 {
                return Ok(Some(i as u32));
            }
        }
        Ok(None)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    /// An empty `SequenceBlock` of the volume marked `stopped_at_negative`: NCBI's scan stopped
    /// before the block and reads none of its sequences, so it opens no file of the volume here
    /// (the scan opened the sequence file of each volume it read, `x_OpenSeqFile`, where the
    /// readers of the OIDs before the stop did: `SeqDb::x_has_negative_in_oid_range`, the block
    /// readers).
    pub(super) fn empty_stopped_block(&self, first_ordinal: u32, first_oid: u32) -> SequenceBlock {
        SequenceBlock::empty_stopped(
            self.index.seqtype,
            first_ordinal,
            first_oid,
            with_extension(&self.base, self.index.seqtype, "sq"),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
    /// The signed 32-bit length of protein `oid` (volume-relative) as NCBI's `GetSeqLengthProt`
    /// returns it: `end_offset - 1 - start_offset` in 32-bit signed arithmetic (negative for
    /// `2^31` or more residues or non-ascending offsets).
    pub fn protein_length_i32(&self, oid: u32) -> Result<i32, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein length of a nucleotide volume"
        );
        let (start, end) = self.protein_seq_bounds(oid)?;
        Ok((end as i32).wrapping_sub(1).wrapping_sub(start as i32))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1804
    /// Opens `.psq` and returns NCBI's `x_GetSequence` signed 32-bit length for protein `oid`
    /// (volume-relative). When `length <= 0`, NCBI performs only pointer arithmetic without
    /// dereferencing `.psq` (also where the file has no bytes); when `length > 0`, the bytes that
    /// NCBI's copying readers read (`x_protein_copy_range`: refused where the file has no bytes,
    /// as the 2.17.0 binary crashes there also at start offset 1) are checked against the mapped
    /// 4 KiB page. Its reader is blastdbcheck's `GetSequence` and `GetBioseq`.
    pub fn protein_sequence_len_i32(&self, oid: u32) -> Result<i32, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein sequence length of a nucleotide volume"
        );
        let (start, end) = self.protein_seq_bounds(oid)?;
        let file = self.seq_file()?;
        let len = (end as i32).wrapping_sub(1).wrapping_sub(start as i32);
        if len <= 0 {
            return Ok(len);
        }
        let (first, read_end) = self.x_protein_copy_range(file, start, len)?;
        file.x_check_range(first, read_end)?;
        Ok(len)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1804
    /// The bytes of `file` that a copying reader of NCBI's (`GetBioseq`, `GetSequenceAsString`,
    /// blastdbcheck) reads for a protein of positive NCBI length `len` that starts at offset
    /// `start`, with the sentinel bytes that LOSAT's block holds around them where the file has
    /// them: `block_start(start) .. start + len + 1`. NCBI crashes where the file has no bytes
    /// (`x_empty_file_crash`) and reads no byte of a protein whose length is not positive. Read as
    /// source, the cited lines return -1 for a protein whose leading sentinel is the null pointer
    /// (start offset 1 of a file of no bytes, the first protein of a volume), but the NCBI BLAST+
    /// 2.17.0 binary has that test compiled away and crashes there (the frozen row
    /// `p2_emptyv1_skipfirst_t2` of `nonasc_xprog`, `SIGSEGV`); LOSAT follows the binary.
    fn x_protein_copy_range(
        &self,
        file: &DbFile,
        start: u64,
        len: i32,
    ) -> Result<(u64, u64), SeqDbError> {
        if file.is_empty() {
            return Err(self.x_empty_file_crash());
        }
        Ok((self.block_start(start), start + len as u64 + 1))
    }

    fn checked_protein_range(&self, oid: u32) -> Result<(&DbFile, u64, u64), SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein range check of a nucleotide volume"
        );
        self.check_range(oid, oid.saturating_add(1))?;
        let (start, end) = self.index.sequence_range(oid)?;
        if end <= start {
            return Err(self.index.sequence_changed(oid, 2));
        }
        let file = self.seq_file()?;
        file.x_check_range(self.block_start(start), end)?;
        Ok((file, start, end))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1784-1804
    /// Opens the protein sequence file and validates that protein `oid` (volume-relative) lies
    /// within the file without reading its bytes when `length > 0`; when `length <= 0`, NCBI's
    /// `x_GetSequence` performs only pointer arithmetic without dereferencing `.psq`
    /// (`protein_sequence_len_i32`, whose checks these are).
    pub fn check_protein_range(&self, oid: u32) -> Result<(), SeqDbError> {
        self.protein_sequence_len_i32(oid).map(drop)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1630-1635
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1784-1804
    /// Reads `len` NCBIstdaa residue bytes starting at residue `offset` of protein `oid`
    /// (volume-relative) without reading the full sequence: validates the full protein range in
    /// `.psq` first (matching `x_GetSequence`) and then reads only `[offset..offset + len]`.
    pub fn read_protein_slice(
        &self,
        oid: u32,
        offset: u64,
        len: usize,
    ) -> Result<Vec<u8>, SeqDbError> {
        let (file, start, end) = self.checked_protein_range(oid)?;
        let raw_len = end - start - 1;
        let slice_end = offset
            .checked_add(len as u64)
            .filter(|&end_off| end_off <= raw_len)
            .ok_or_else(|| {
                SeqDbError::Range(format!(
                    "protein slice {offset}..+{len} exceeds sequence length {raw_len} in {}",
                    self.base.display()
                ))
            })?;
        file.read_range(start + offset, start + slice_end)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1784-1804
    /// No NCBI counterpart (only where the bytes are kept): the first `end` residues of protein
    /// `oid` (volume-relative; all of them where it has fewer) between two `sentinel` bytes, in a
    /// new buffer of exactly those bytes, or of `least` residues and the two bytes where that is
    /// more, with the protein's number of residues. The checks of `protein_length`, then those of
    /// the whole protein's range in `.psq` (`read_protein_slice`'s, as `x_GetSequence` makes
    /// them), before the buffer is allocated; then the read of those residues alone.
    pub(crate) fn x_read_protein_head(
        &self,
        oid: u32,
        end: usize,
        (sentinel, least): (u8, usize),
    ) -> Result<(Vec<u8>, usize), SeqDbError> {
        let residues = self.protein_length(oid)? as usize;
        let (file, start, _) = self.checked_protein_range(oid)?;
        let read = residues.min(end);
        let mut bytes = Vec::new();
        bytes.reserve_exact(read.max(least) + 2);
        bytes.push(sentinel);
        bytes.resize(read + 1, 0);
        file.read_exact_at(&mut bytes[1..], start)?;
        bytes.push(sentinel);
        Ok((bytes, residues))
    }

    /// Bytes of the sequence file that a block of the sequences `first..end`
    /// occupies (protein: with the sentinel bytes around them; nucleotide:
    /// with their ambiguity data).
    #[cfg(test)]
    pub fn block_bytes(&self, first: u32, end: u32) -> Result<u64, SeqDbError> {
        let (start, stop) = (
            self.index.sequence_start(first)?,
            self.index.sequence_start(end)?,
        );
        // The open does not check that the offsets ascend: a pair that does not is refused here,
        // where the block is read (`checked_sub`), as the offsets are read from the file.
        let bytes = stop.checked_sub(start).ok_or_else(|| {
            self.index
                .sequence_changed(first, (end - first) as usize + 1)
        })?;
        Ok(bytes + self.lead())
    }

    /// The end of the block that starts at `first` (`SeqDb::next_block`): the
    /// last end in `first + 1 ..= num_oids` whose `block_bytes` fit
    /// `max_bytes`, at least `first + 1`. The offsets ascend, so the ends that
    /// fit form a prefix.
    pub(super) fn block_end(&self, first: u32, max_bytes: u64) -> Result<u32, SeqDbError> {
        if let Some(offsets) = self.index.held_sequence_offsets() {
            return Ok(held_block_end(offsets, first, max_bytes, self.lead()));
        }
        self.x_read_block_end(first, max_bytes, X_BLOCK_END_WINDOW)
    }

    /// EXPERIMENT (LOSAT_X_DBIDXREAD): `block_end` over the offsets in the
    /// file: the end of the volume when it fits (one entry read), else the
    /// offsets after `first` read forward in windows of `window` entries,
    /// doubled up to `X_BLOCK_END_MAX_WINDOW`, to the first end that does not
    /// fit.
    pub(super) fn x_read_block_end(
        &self,
        first: u32,
        max_bytes: u64,
        window: usize,
    ) -> Result<u32, SeqDbError> {
        let n = self.num_oids();
        let lead = self.lead();
        if max_bytes < lead {
            return Ok(first + 1);
        }
        // `block_bytes(first, end) <= max_bytes` is `sequence_start(end) <= limit`.
        let first_start = self.index.sequence_start(first)?;
        let limit = first_start.saturating_add(max_bytes - lead);
        let last_start = self.index.sequence_start(n)?;
        if last_start >= first_start && last_start <= limit {
            return Ok(n);
        }
        let mut window = window.max(1);
        let mut next = first + 1;
        let mut prev = first_start;
        loop {
            // The end `n` does not fit, so the scan stops at or before it, unless the file
            // changed after the open and the entry of `n` reads differently.
            if next > n {
                return Err(self.index.sequence_changed(first, (n - first) as usize + 1));
            }
            let count = window.min((n + 1 - next) as usize);
            let offsets = self.index.sequence_offsets(next, next + count as u32 - 1)?;
            for (at, &offset) in offsets.iter().enumerate() {
                let offset = u64::from(offset);
                if offset < prev || offset > limit {
                    return Ok((next + at as u32).saturating_sub(1).max(first + 1));
                }
                prev = offset;
            }
            next += count as u32;
            window = (window * 2).min(X_BLOCK_END_MAX_WINDOW);
        }
    }

    /// EXPERIMENT (LOSAT_X_BNDBSMALL): `block_end` for a list of consecutive blocks
    /// (`SeqDb::x_next_blocks`, `BlockLister`): the sequence offsets from `first` on are read `entries` at a time
    /// into `window` and kept for the blocks after it, where `x_read_block_end` reads two entries
    /// and a window of its own for every block. A block that passes the end of a window that
    /// starts at `first` is cut by `x_read_block_end`. The end is the one `block_end` gives
    /// (the same comparisons on the same entries) where the entries can be read; a read error
    /// leaves `window` empty.
    pub(super) fn x_listed_block_end(
        &self,
        first: u32,
        max_bytes: u64,
        window: &mut XOffsetWindow,
        entries: usize,
    ) -> Result<u32, SeqDbError> {
        if self.index.held_sequence_offsets().is_some() {
            return self.block_end(first, max_bytes);
        }
        let n = self.num_oids();
        let lead = self.lead();
        if max_bytes < lead {
            return Ok(first + 1);
        }
        loop {
            if !window.holds(first) {
                window.offsets.clear();
                let count = entries.max(1).min((n + 1 - first) as usize);
                window.offsets = self
                    .index
                    .sequence_offsets(first, first + count as u32 - 1)?;
                window.first = first;
            }
            let base = (first - window.first) as usize;
            let first_start = u64::from(window.offsets[base]);
            let limit = first_start.saturating_add(max_bytes - lead);
            let after = &window.offsets[base + 1..];
            let mut prev = first_start;
            for (at, &offset) in after.iter().enumerate() {
                let offset = u64::from(offset);
                if offset < prev || offset > limit {
                    return Ok((first + at as u32).max(first + 1));
                }
                prev = offset;
            }
            if window.first as usize + window.offsets.len() == n as usize + 1 {
                return Ok(n);
            }
            if base == 0 {
                return self.x_read_block_end(first, max_bytes, entries);
            }
            window.offsets.clear();
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1838
    // NCBI points into the mapped file one sequence at a time; LOSAT copies
    // the bytes of a contiguous range of sequences with one positioned read.
    // The protein range starts one byte early, so every sequence of the block
    // has its sentinel byte on both sides as in NCBI's buffer, except a first
    // protein at offset 0 of the file, which has no byte before it
    // (`block_start`; the searches read `read_protein_search_block`).
    /// Reads the sequences `first..end` (volume-relative, non-empty) as one
    /// block. `first_ordinal` is the database ordinal id of `first`, `first_oid` its OID in the
    /// database, which the block's messages name (the sequences of a block have consecutive OIDs).
    pub fn read_block(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_block_in(first, end, first_ordinal, first_oid, BlockBuffer::New)
    }

    /// Reads the protein sequences `first..end` (volume-relative, non-empty) for a database
    /// search: any protein whose NCBI 32-bit length ([`ncbi_protein_length`]) is not positive
    /// (`0` or `>= 2^31` residues, which NCBI's `s_SeqDbGetSequence` skips) has its file range
    /// validated without allocating its bytes and is represented as an empty `[0, 0]` sentinel
    /// pair in the returned block.
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1784-1804
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:375-378
    pub fn read_protein_search_block(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_protein_search_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::New,
            false,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// [`Self::read_protein_search_block`] with `stop_at_negative` for multithreaded DB-split
    /// scans where NCBI's `x_FillSeqBuffer` stops at the first OID whose `GetSequence` length is
    /// negative.
    pub(super) fn read_protein_search_block_mt(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        stop_at_negative: bool,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_protein_search_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::New,
            stop_at_negative,
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): `read_block` with the bytes in a
    /// buffer of `DbFile::x_read_range_mapped` (pooled via `X_BYTES` from `X_MAPPED_FROM` bytes
    /// on 64-bit glibc; a new buffer otherwise). Used by `LOSAT_X_BNMAPPED` and
    /// `SeqDb::x_read_sequence_pooled`.
    pub fn x_read_block_mapped(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_block_in(first, end, first_ordinal, first_oid, BlockBuffer::Mapped)
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): `read_block` with the bytes in the
    /// worker's buffer `kept` (`File::x_read_range_into`; `SequenceBlock::x_into_kept` gives the
    /// buffer back). Also `SeqDb::x_read_sequence_into`'s read.
    pub fn x_read_block_into(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        kept: &mut Vec<u8>,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::Given(kept),
        )
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): [`Self::read_protein_search_block`] with
    /// the bytes in the worker's buffer `kept` when no sequence in the block has `>= 2^31`
    /// residues.
    pub fn x_read_protein_search_block_into(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        kept: &mut Vec<u8>,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_protein_search_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::Given(kept),
            false,
        )
    }

    pub(super) fn x_read_protein_search_block_into_mt(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        kept: &mut Vec<u8>,
        stop_at_negative: bool,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.read_protein_search_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::Given(kept),
            stop_at_negative,
        )
    }

    fn read_protein_search_block_in(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        buffer: BlockBuffer<'_>,
        stop_at_negative: bool,
    ) -> std::result::Result<SequenceBlock, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein search block of a nucleotide volume"
        );
        self.check_range(first, end)?;
        let seq_offsets = self.index.sequence_offsets(first, end)?;
        let mut all_positive = seq_offsets[0] >= 1;
        let mut all_non_negative = all_positive;
        for pair in seq_offsets.windows(2) {
            let len = pair[1]
                .checked_sub(pair[0])
                .and_then(|bytes| bytes.checked_sub(1))
                .map(ncbi_protein_length);
            match len {
                Some(n) if n > 0 => {}
                Some(0) => all_positive = false,
                _ => {
                    all_positive = false;
                    all_non_negative = false;
                    break;
                }
            }
        }
        // A sequence file of no bytes takes the cold path, whose reads it refuses
        // (`x_protein_read_range`) and which reads nothing of a non-positive length.
        let file = self.seq_file()?;
        if !file.is_empty()
            && (all_positive
                || (all_non_negative
                    && u64::from(seq_offsets[seq_offsets.len() - 1]) <= file.readable_len()))
        {
            return self.read_checked_block_with_offsets(
                first_ordinal,
                first_oid,
                seq_offsets,
                Vec::new(),
                buffer,
            );
        }
        // Cold path: at least one sequence has NCBI 32-bit length < 0 (>= 2^31 residues or
        // non-monotonic offsets), start == 0, or an offset past readable_len. Follow NCBI's
        // `x_GetSequence` / `s_SeqDbGetSequence` / `x_FillSeqBuffer` order: for length <= 0 NCBI
        // only computes pointer arithmetic without dereferencing `.psq`; negative lengths end
        // iteration in multithreaded DB-split mode (`seqdbimpl.cpp:699-707`), length 0 is skipped
        // in both single-thread and multithreaded modes, and a positive length is refused where
        // the file has no bytes (NCBI crashes) or no byte before it (`start == 0`: no leading
        // sentinel) (`x_protein_read_range`).
        let count = seq_offsets.len() - 1;
        let mut data = vec![0u8];
        let mut packed_offsets = Vec::with_capacity(seq_offsets.len());
        packed_offsets.push(1u32);
        let mut prev_skipped = false;
        let mut stopped_at_negative = false;
        for i in 0..count {
            let start = seq_offsets[i];
            let next = seq_offsets[i + 1];
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1804
            // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:755-758
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
            let len_i32 = (next as i32).wrapping_sub(1).wrapping_sub(start as i32);
            if len_i32 < 0 {
                if stop_at_negative {
                    stopped_at_negative = true;
                    break;
                }
                data.push(0);
                packed_offsets.push(data.len() as u32);
                prev_skipped = true;
            } else if len_i32 == 0 {
                data.push(0);
                packed_offsets.push(data.len() as u32);
                prev_skipped = true;
            } else {
                let (lead_start, read_end) = self.x_protein_read_range(
                    file,
                    u64::from(start),
                    len_i32,
                    u64::from(first_oid) + i as u64,
                )?;
                let raw = file.read_range(lead_start, read_end)?;
                if i == 0 || prev_skipped {
                    let last = data.len() - 1;
                    data[last] = raw[0];
                }
                data.extend_from_slice(&raw[1..]);
                packed_offsets.push(data.len() as u32);
                prev_skipped = false;
            }
        }
        Ok(SequenceBlock {
            seqtype: SeqType::Protein,
            first_ordinal,
            first_oid,
            path: file.path().to_path_buf(),
            data,
            data_start: 0,
            seq_offsets: packed_offsets,
            amb_offsets: Vec::new(),
            stopped_at_negative,
            amb_error: None,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841,2350-2363
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// Reads the nucleotide sequences `first..end` (volume-relative, non-empty) for a search or
    /// retrieval: normal ascending blocks take the contiguous fast path; irregular ambiguity
    /// offsets (`amb <= start` with `amb >= 1`, or `amb > next`) follow NCBI's `x_GetSequence`
    /// and defer `x_GetAmbChar`'s `File error: could not get ambiguity data.` until ambiguity
    /// data are requested. Offsets that read before the mapping (`amb == 0`) are refused.
    pub(super) fn read_nucleotide_search_block_mt(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        stop_at_negative: bool,
    ) -> SeqBlockResult {
        self.read_nucleotide_search_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::New,
            stop_at_negative,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841,2350-2363
    /// [`Self::read_nucleotide_search_block_mt`] into a mapped buffer for traceback / retrieval.
    pub(super) fn x_read_nucleotide_search_block_mapped(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
    ) -> SeqBlockResult {
        self.read_nucleotide_search_block_in(
            first,
            end,
            first_ordinal,
            first_oid,
            BlockBuffer::Mapped,
            false,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1839
    fn read_nucleotide_search_block_in(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        buffer: BlockBuffer<'_>,
        stop_at_negative: bool,
    ) -> SeqBlockResult {
        let (seq_offsets, amb_offsets, contiguous) = self.x_nucleotide_offsets(first, end)?;
        if contiguous {
            return self.read_checked_block_with_offsets(
                first_ordinal,
                first_oid,
                seq_offsets,
                amb_offsets,
                buffer,
            );
        }
        self.read_nucleotide_irregular_block(
            first_ordinal,
            first_oid,
            &seq_offsets,
            &amb_offsets,
            stop_at_negative,
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): [`Self::read_nucleotide_search_block_mt`]
    /// as blastn's preliminary stage reads a block (`SeqDb::x_read_nucleotide_stage_block`): where
    /// the data of the block's last sequence pass `whole` bytes, without that sequence's ambiguity
    /// data, and without its stored bytes too where these pass `whole` bytes (it is deferred,
    /// `XStageBlock`), if the function given with `whole`, called for a block with such a sequence
    /// only, returns true; `None`: the whole block. Into `kept` (`x_read_range_into`) or a new
    /// buffer. The checks and their order are those of `read_nucleotide_search_block_in`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn x_read_nucleotide_stage_block_mt(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        whole: Option<(u64, fn() -> bool)>,
        kept: Option<&mut Vec<u8>>,
        stop_at_negative: bool,
    ) -> Result<XStageBlock, SeqDbError> {
        let buffer = match kept {
            Some(kept) => BlockBuffer::Given(kept),
            None => BlockBuffer::New,
        };
        let (seq_offsets, amb_offsets, contiguous) = self.x_nucleotide_offsets(first, end)?;
        if contiguous {
            return self.read_checked_stage_block(
                first_ordinal,
                first_oid,
                seq_offsets,
                amb_offsets,
                buffer,
                whole,
            );
        }
        // Only a damaged database comes here (makeblastdb writes `start < amb <= next` and a
        // leading byte in the sequence file): its blocks are read whole.
        self.read_nucleotide_irregular_block(
            first_ordinal,
            first_oid,
            &seq_offsets,
            &amb_offsets,
            stop_at_negative,
        )
        .map(XStageBlock::whole)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1839
    /// The sequence offsets of the nucleotides `first..end` (one more than sequences), their
    /// ambiguity offsets, and whether one read of the file gives them all (`contiguous_offsets`):
    /// the checks before every read of nucleotides for a search or its traceback. Inlined, so that
    /// a read of a block does not copy the three through memory.
    #[inline(always)]
    fn x_nucleotide_offsets(
        &self,
        first: u32,
        end: u32,
    ) -> Result<(Vec<u32>, Vec<u32>, bool), SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Nucleotide,
            "nucleotide search block of a protein volume"
        );
        self.check_range(first, end)?;
        let seq_offsets = self.index.sequence_offsets(first, end)?;
        let amb_offsets = self.index.ambiguity_offsets(first, end)?;
        // A sequence file of no bytes takes the irregular path, which reads it as NCBI maps it
        // (`x_empty_file_nucleotide`).
        let contiguous =
            contiguous_offsets(&seq_offsets, &amb_offsets) && !self.seq_file()?.is_empty();
        Ok((seq_offsets, amb_offsets, contiguous))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1540-1592
    // NCBI's fetches take a pointer into the mapping of the file and touch the stored bytes of the
    // bases they decode only.
    /// The nucleotide `oid` for the traceback (`XListedLetters`), with the checks and errors of
    /// [`Self::read_nucleotide_search_block_mt`] in its order. Where its stored whole bytes hold
    /// `min_bases` bases or more and the function given with it, called for such a sequence only,
    /// returns true, its packed bytes stay in the file; else, with `None` and for a damaged
    /// database's irregular offsets it is read whole, with `mapped` into a mapped buffer.
    pub(super) fn x_read_listed_letters(
        &self,
        oid: u32,
        ordinal: u32,
        named: u32,
        min_bases: Option<(u64, fn() -> bool)>,
        mapped: bool,
    ) -> Result<XListedLetters<'_>, SeqDbError> {
        let (seq_offsets, amb_offsets, contiguous) = self.x_nucleotide_offsets(oid, oid + 1)?;
        if !contiguous {
            return self
                .read_nucleotide_irregular_block(ordinal, named, &seq_offsets, &amb_offsets, false)
                .map(XListedLetters::whole);
        }
        let start = u64::from(seq_offsets[0]);
        let amb = u64::from(amb_offsets[0]);
        let next = u64::from(seq_offsets[1]);
        let in_file = min_bases.is_some_and(|(min, on)| (amb - start - 1) * 4 >= min && on());
        if !in_file {
            let buffer = match mapped {
                true => BlockBuffer::Mapped,
                false => BlockBuffer::New,
            };
            return self
                .read_checked_block_with_offsets(ordinal, named, seq_offsets, amb_offsets, buffer)
                .map(XListedLetters::whole);
        }
        let file = self.seq_file()?;
        // The whole range's checks, with the errors of a read of it (`read_range`).
        file.x_check_range(start, next)?;
        let data_start = amb - 1;
        let block = SequenceBlock {
            seqtype: SeqType::Nucleotide,
            first_ordinal: ordinal,
            first_oid: named,
            path: file.path().to_path_buf(),
            data: file.read_range(data_start, next)?,
            data_start,
            seq_offsets,
            amb_offsets,
            stopped_at_negative: false,
            amb_error: None,
        };
        let file = Some(XPackedInFile {
            file,
            start,
            stored: (amb - start) as usize,
        });
        Ok(XListedLetters { block, file })
    }

    /// No NCBI counterpart (only where the bytes are kept): the stored bytes of this volume's
    /// sequence file from `from_byte` into `buf`, one positioned read (`DbFile::read_exact_at`):
    /// the reads of a deferred sequence of `XStageBlock` (`SeqDb::x_read_nucleotide_job`).
    pub(super) fn x_read_stage_bytes(
        &self,
        from_byte: u64,
        buf: &mut [u8],
    ) -> Result<(), SeqDbError> {
        self.seq_file()?.read_exact_at(buf, from_byte)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841,2358-2363
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    fn read_nucleotide_irregular_block(
        &self,
        first_ordinal: u32,
        first_oid: u32,
        seq_offsets: &[u32],
        amb_offsets: &[u32],
        stop_at_negative: bool,
    ) -> Result<SequenceBlock, SeqDbError> {
        let file = self.seq_file()?;
        let empty = file.is_empty();
        let count = seq_offsets.len() - 1;
        let mut data = Vec::new();
        let mut packed_seq = Vec::with_capacity(seq_offsets.len());
        let mut packed_amb = Vec::with_capacity(count);
        let mut amb_invalid = Vec::with_capacity(count);
        let mut any_amb_invalid = false;
        let mut stopped_at_negative = false;
        packed_seq.push(0u32);
        for i in 0..count {
            let (start, amb, next) = (seq_offsets[i], amb_offsets[i], seq_offsets[i + 1]);
            let whole_bytes = if empty {
                // The null pointer of a file of no bytes: a length of -1 at offset 0, read as a
                // negative length below; NCBI crashes at any other offset.
                self.x_empty_file_nucleotide(start)?;
                -1
            } else {
                let whole_bytes = ncbi_whole_bytes(start, amb);
                let last_pos = i64::from(start) + i64::from(whole_bytes);
                if last_pos < 0 {
                    return Err(SeqDbError::NcbiCrashes {
                        path: file.path().to_path_buf(),
                        message: format!(
                            "sequence {}: ambiguity offset {amb} causes NCBI to read before the \
                             start of the sequence file mapping",
                            u64::from(first_oid) + i as u64
                        ),
                    });
                }
                // NCBI's `x_GetSequence` (`seqdbvol.cpp:1817-1838`) does pointer arithmetic on
                // `start` and dereferences only `file[start + whole_bytes]` to compute the length.
                file.x_check_range(last_pos as u64, last_pos as u64 + 1)?;
                whole_bytes
            };
            if whole_bytes < 0 {
                if stop_at_negative {
                    stopped_at_negative = true;
                    break;
                }
                data.push(0);
                let end_off = data.len() as u32;
                packed_amb.push(end_off);
                packed_seq.push(end_off);
                amb_invalid.push(false);
            } else {
                let packed_end = u64::from(start) + whole_bytes as u64 + 1;
                let packed = file.read_range(u64::from(start), packed_end)?;
                data.extend_from_slice(&packed);
                packed_amb.push(data.len() as u32);
                if amb <= next {
                    if amb < next {
                        let amb_bytes = file.read_range(u64::from(amb), u64::from(next))?;
                        data.extend_from_slice(&amb_bytes);
                    }
                    amb_invalid.push(false);
                } else {
                    any_amb_invalid = true;
                    amb_invalid.push(true);
                }
                packed_seq.push(data.len() as u32);
            }
        }
        Ok(SequenceBlock {
            seqtype: SeqType::Nucleotide,
            first_ordinal,
            first_oid,
            path: file.path().to_path_buf(),
            data,
            data_start: 0,
            seq_offsets: packed_seq,
            amb_offsets: packed_amb,
            stopped_at_negative,
            amb_error: any_amb_invalid.then(|| amb_invalid.into_boxed_slice()),
        })
    }

    fn read_block_in(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        buffer: BlockBuffer<'_>,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.check_range(first, end)?;
        let seq_offsets = self.index.sequence_offsets(first, end)?;
        let amb_offsets = self.index.ambiguity_offsets(first, end)?;
        self.read_block_with_offsets(
            first,
            first_ordinal,
            first_oid,
            seq_offsets,
            amb_offsets,
            buffer,
        )
    }

    fn read_block_with_offsets(
        &self,
        first: u32,
        first_ordinal: u32,
        first_oid: u32,
        seq_offsets: Vec<u32>,
        amb_offsets: Vec<u32>,
        buffer: BlockBuffer<'_>,
    ) -> Result<SequenceBlock, SeqDbError> {
        let seqtype = self.index.seqtype;
        let valid_seq = match seqtype {
            SeqType::Protein => seq_offsets.windows(2).all(|pair| pair[0] < pair[1]),
            SeqType::Nucleotide => seq_offsets.windows(2).all(|pair| pair[0] <= pair[1]),
        };
        if !valid_seq {
            return Err(self.index.sequence_changed(first, seq_offsets.len()));
        }
        // For `amb <= start`, NCBI reads byte `start - 1` (inside the mapping when `amb >= 1`,
        // before the mapping when `amb == 0`); for `amb > next`, NCBI reads into the next
        // sequence's bytes (and multithreaded `blastn` aborts on traceback). `read_block` refuses
        // any `!(start < amb <= next)` (see `refusals.md`); of its callers `SeqDb::read_block` and
        // `SeqDb::read_sequence_at`, only `makeblastdb -input_type blastdb`
        // (`writedb::raw_source`) reads nucleotides. `blastn`, `tblastn`, `tblastx`, `blastdbcmd`,
        // and `blastdbcheck` use `read_nucleotide_search_block` /
        // `read_nucleotide_search_sequence` / `nucleotide_length_i64`.
        if !contiguous_offsets(&seq_offsets, &amb_offsets) {
            return Err(self.index.ambiguity_changed(first, amb_offsets.len()));
        }
        self.read_checked_block_with_offsets(
            first_ordinal,
            first_oid,
            seq_offsets,
            amb_offsets,
            buffer,
        )
    }

    fn read_checked_block_with_offsets(
        &self,
        first_ordinal: u32,
        first_oid: u32,
        seq_offsets: Vec<u32>,
        amb_offsets: Vec<u32>,
        buffer: BlockBuffer<'_>,
    ) -> Result<SequenceBlock, SeqDbError> {
        let data_start = self.block_start(u64::from(seq_offsets[0]));
        let data_end = u64::from(seq_offsets[seq_offsets.len() - 1]);
        let file = self.seq_file()?;
        let data = buffer.read(file, data_start, data_end)?;
        Ok(self.block_of_data(
            file,
            first_ordinal,
            first_oid,
            data,
            data_start,
            seq_offsets,
            amb_offsets,
        ))
    }

    /// The block of `data`, the bytes of the sequence file `file` from `data_start` on. Inlined, so
    /// that a read of a block writes it once.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn block_of_data(
        &self,
        file: &DbFile,
        first_ordinal: u32,
        first_oid: u32,
        data: Vec<u8>,
        data_start: u64,
        seq_offsets: Vec<u32>,
        amb_offsets: Vec<u32>,
    ) -> SequenceBlock {
        SequenceBlock {
            seqtype: self.index.seqtype,
            first_ordinal,
            first_oid,
            path: file.path().to_path_buf(),
            data,
            data_start,
            seq_offsets,
            amb_offsets,
            stopped_at_negative: false,
            amb_error: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1838
    // NCBI's search lends each sequence's bytes in its mapping of the file and reads its length
    // from its last stored byte (cited above `XStageBlock`).
    /// `read_checked_block_with_offsets`; with `whole` (a nucleotide block of blastn's preliminary
    /// stage), after the checks of the whole range: where the data of the block's last sequence pass
    /// `whole` bytes, not its ambiguity data, and where its stored bytes pass them, of these the last
    /// one only (`XStageBlock`).
    fn read_checked_stage_block(
        &self,
        first_ordinal: u32,
        first_oid: u32,
        seq_offsets: Vec<u32>,
        amb_offsets: Vec<u32>,
        buffer: BlockBuffer<'_>,
        whole: Option<(u64, fn() -> bool)>,
    ) -> Result<XStageBlock, SeqDbError> {
        let data_start = self.block_start(u64::from(seq_offsets[0]));
        let data_end = u64::from(seq_offsets[seq_offsets.len() - 1]);
        let file = self.seq_file()?;
        // Where the last sequence's data pass `whole` bytes (only there the caller's switch is
        // read): its start and the end of its stored bytes (a block holds one sequence or more,
        // `contiguous_offsets`: `start < amb <= next`), and whether those pass them too.
        let last = whole.and_then(|(whole, on)| {
            let count = seq_offsets.len() - 1;
            let start = u64::from(seq_offsets[count - 1]);
            let whole_end = start.saturating_add(whole);
            (data_end > whole_end && on()).then(|| {
                let amb = u64::from(amb_offsets[count - 1]);
                (start, amb, amb > whole_end)
            })
        });
        let read_end = match last {
            Some((start, _, true)) => start,
            Some((_, amb, false)) => amb,
            None => data_end,
        };
        if read_end < data_end {
            // The whole range's checks, with the errors of a read of it (`read_range`).
            file.x_check_range(data_start, data_end)?;
        }
        let data = if read_end == data_start {
            // The block of one deferred sequence: a worker's buffer stays as it is
            // (`XStageBlock::x_into_kept`).
            Vec::new()
        } else {
            buffer.read(file, data_start, read_end)?
        };
        let deferred = match last {
            Some((start, amb, true)) => {
                let mut last_byte = [0u8];
                file.read_exact_at(&mut last_byte, amb - 1)?;
                Some(XDeferred {
                    start,
                    stored: (amb - start) as usize,
                    last: last_byte[0],
                })
            }
            _ => None,
        };
        let block = self.block_of_data(
            file,
            first_ordinal,
            first_oid,
            data,
            data_start,
            seq_offsets,
            amb_offsets,
        );
        Ok(XStageBlock {
            block,
            deferred,
            holds_last: read_end == data_end,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841,2350-2363
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    /// The checks that `read_nucleotide_search_block_mt(first, end, first_ordinal, first_oid,
    /// stop_at_negative)` and `nucleotide_len` of each of its sequences make, with their errors in
    /// their order (the scan's checks of the excluded OIDs after the block follow both,
    /// `SeqDb::mt_scan`), and what the index says of those sequences' lengths. Sequences that the search
    /// reads with one read of their bytes (`contiguous_offsets`) are checked from the index and the
    /// length of the sequence file, without a read of that file: an error of the system in their
    /// bytes is met by the search's own read. Any other block is that read itself (a negative
    /// length is a sequence of no bases, which NCBI's search skips, or the scan's stop; an ambiguity
    /// offset past the next sequence gives ambiguity data that cannot be read; a sequence file of
    /// no bytes is read as NCBI maps it), so the rules of the irregular offsets have one owner.
    pub(super) fn check_nucleotide_search_block_mt(
        &self,
        first: u32,
        end: u32,
        first_ordinal: u32,
        first_oid: u32,
        stop_at_negative: bool,
    ) -> Result<CheckedBlock, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Nucleotide,
            "nucleotide search block of a protein volume"
        );
        self.check_range(first, end)?;
        let seq_offsets = self.index.sequence_offsets(first, end)?;
        let amb_offsets = self.index.ambiguity_offsets(first, end)?;
        let mut checked = CheckedBlock::default();
        let file = self.seq_file()?;
        if contiguous_offsets(&seq_offsets, &amb_offsets) && !file.is_empty() {
            file.x_check_range(
                self.block_start(u64::from(seq_offsets[0])),
                u64::from(seq_offsets[seq_offsets.len() - 1]),
            )?;
            for (named, (&start, &amb)) in (first_oid..).zip(seq_offsets.iter().zip(&amb_offsets)) {
                // The most bases that the last byte can count (3) decide the limit as the stored
                // count does: a length passes 2^31 - 1 exactly from 2^29 whole bytes on.
                let most = stored_bases_of(u64::from(amb - start - 1), 3);
                checked.add(refuse_long_letters(most, |message| {
                    self.x_sequence_format(named, message)
                })?);
            }
            return Ok(checked);
        }
        let block = self.read_nucleotide_irregular_block(
            first_ordinal,
            first_oid,
            &seq_offsets,
            &amb_offsets,
            stop_at_negative,
        )?;
        for i in 0..block.len() {
            checked.add(block.nucleotide_len(i)?);
        }
        checked.stopped = block.stopped_at_negative();
        Ok(checked)
    }

    /// The numbers of residues of the proteins `first..end`
    /// (volume-relative, non-empty), read from the index alone with one read of their offsets:
    /// `read_block(first, end, _)`'s `protein(i).len()`.
    pub fn x_protein_lengths(&self, first: u32, end: u32) -> Result<Vec<u32>, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein lengths of a nucleotide volume"
        );
        self.check_range(first, end)?;
        let offsets = self.index.sequence_offsets(first, end)?;
        // The residues end before the sentinel byte at the start of the next sequence's offset;
        // the open does not check the order of the offsets, so a pair that breaks it (or leaves
        // no room for the sentinel) is refused here, where the lengths are read.
        offsets
            .windows(2)
            .map(|pair| {
                pair[1]
                    .checked_sub(pair[0])
                    .and_then(|bytes| bytes.checked_sub(1))
            })
            .collect::<Option<Vec<u32>>>()
            .ok_or_else(|| self.index.sequence_changed(first, offsets.len()))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
    /// [`Self::x_protein_lengths`] as NCBI's signed 32-bit `GetSeqLengthProt` lengths
    /// (`end - 1 - start`, including negative lengths for `>= 2^31` or non-ascending offsets).
    pub fn x_protein_lengths_i32(&self, first: u32, end: u32) -> Result<Vec<i32>, SeqDbError> {
        assert!(
            self.index.seqtype == SeqType::Protein,
            "protein lengths of a nucleotide volume"
        );
        self.check_range(first, end)?;
        let offsets = self.index.sequence_offsets(first, end)?;
        Ok(offsets
            .windows(2)
            .map(|pair| {
                (pair[1] as i32)
                    .wrapping_sub(1)
                    .wrapping_sub(pair[0] as i32)
            })
            .collect())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2302-2316
    /// The encoded `Blast-def-line-set` of the sequence `oid` (volume-relative;
    /// `read_header_record`'s: a read again for a post, after NCBI's own).
    pub fn header_bytes(&self, oid: u32) -> Result<Vec<u8>, SeqDbError> {
        self.read_header_record(oid, &self.hdr, |record, _| Ok(record.to_vec()))
    }

    /// `read` of the encoded `Blast-def-line-set` of the sequence `oid` (volume-relative) and the
    /// path of the header file, which the messages of its decode name: the open file's own, not a
    /// name built again for each record. The record is lent from the thread's buffer of the reads
    /// of a range (`DbFile::with_range`): a read of one header per sequence allocates no record.
    /// The reads that stand for NCBI's own `GetHdr` and `GetSeqIDs` (`header`, `defline_set`,
    /// `header_set_in`, `line_read`) come here, and only here a failure marks the volume
    /// (`failed_header_read`): `read` holds the whole of such a read, its filter of the lines too.
    fn with_header_record<T>(
        &self,
        oid: u32,
        read: impl FnOnce(&[u8], &Path) -> Result<T, SeqDbError>,
    ) -> Result<T, SeqDbError> {
        self.read_header_record(oid, &self.hdr, read)
            .map_err(|error| self.failed_header_read(error))
    }

    /// `with_header_record`'s read of the record without the mark, from the header file of `slot`,
    /// opened there at its first read: the volume's own (`hdr`), which stays open as NCBI's does,
    /// or that of a check that closes it again (`stored_deflines`). LOSAT's own reads that NCBI
    /// does not make come here, such as those of the titles and the taxids (`deflines`,
    /// `defline_taxids` and the visits), with which LOSAT looks through a database before its
    /// search. `deflines`, `defline_taxids` and their two visits answer an error for every record
    /// with parsed Seq-ids.
    fn read_header_record<T>(
        &self,
        oid: u32,
        slot: &OnceLock<DbFile>,
        read: impl FnOnce(&[u8], &Path) -> Result<T, SeqDbError>,
    ) -> Result<T, SeqDbError> {
        self.check_range(oid, oid.saturating_add(1))?;
        let (start, end) = self.index.header_range(oid)?;
        let file = self.lazy_file(slot, "hr")?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2208-2220
        // When `end < start`, `raw_data.size()` is non-zero (negative length cast to size), so
        // `CObjectIStreamAsnBinary` runs and immediately hits EOF in `Blast-def-line-set`.
        if end < start {
            file.x_check_range(start, start)?;
            return Err(SeqDbError::Ncbi(crate::seqid::ber::negative_length_eof()));
        }
        file.with_range(start, end, |record| read(record, file.path()))?
    }

    /// Cold-path collection of `Error: (803.7)` `Bad char [0x..]` posts emitted by NCBI's binary
    /// ASN.1 reader while reading the header record of `oid` (volume-relative), whether decoding
    /// succeeds or stops at a subsequent BER error.
    #[cold]
    #[inline(never)]
    pub fn header_replaced_char_posts(
        &self,
        oid: u32,
    ) -> Vec<crate::report::serial::encoder::ReplacedChar> {
        let Ok(()) = self.check_range(oid, oid.saturating_add(1)) else {
            return Vec::new();
        };
        let Ok((start, end)) = self.index.header_range(oid) else {
            return Vec::new();
        };
        if end <= start {
            return Vec::new();
        }
        let Ok(file) = self.hdr_file() else {
            return Vec::new();
        };
        file.with_range(start, end, crate::seqid::ber::replaced_char_posts)
            .unwrap_or_default()
    }

    /// The header of the sequence `oid` (volume-relative) from one read of its record
    /// (`SeqDb::read_header`).
    pub fn header(&self, oid: u32) -> Result<VolumeHeader, SeqDbError> {
        self.with_header_record(oid, |record, path| self.decode_header(oid, record, path))
    }

    /// The `taxid` of each definition line of the sequence `oid` (volume-relative), 0 for none.
    pub fn defline_taxids(&self, oid: u32) -> Result<Vec<i32>, SeqDbError> {
        self.read_header_record(oid, &self.hdr, |record, path| {
            self.kept_lines(oid, record, path, decode_defline_taxids(record, path, oid))
        })
    }

    /// The definition lines of the sequence `oid` (volume-relative) with every member and
    /// every Seq-id (`header::decode_full`); a `general` id `BL_ORD_ID` keeps its
    /// volume-relative tag.
    pub fn defline_set(&self, oid: u32) -> Result<crate::seqid::DeflineSet, SeqDbError> {
        self.with_header_record(oid, |record, path| self.decode_kept_set(oid, record, path))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2202-2212
    /// `defline_set` written over `set`, whose buffers are kept (`header::decode_full_in`):
    /// `None` for a stored header of no bytes, which NCBI's read gives as no set
    /// (`x_GetHdrAsn1`), where `defline_set` gives a set of no lines (`SeqDb::header_set_in`);
    /// else whether the definition-line rule dropped a line of the record
    /// (`x_GetFilteredHeader`'s `changed`). With `record`, the stored record the set was decoded
    /// from is written there where no line was dropped (`SeqDb::defline_set_with_header_in`).
    pub fn header_set_in(
        &self,
        oid: u32,
        set: &mut crate::seqid::DeflineSet,
        record: Option<&mut Vec<u8>>,
    ) -> Result<Option<bool>, SeqDbError> {
        self.with_header_record(oid, |stored, path| {
            if stored.is_empty() {
                set.deflines.clear();
                set.utf8 = false;
                return Ok(None);
            }
            let dropped = self.decode_kept_set_in(oid, stored, path, set)?;
            if let Some(record) = record.filter(|_| !dropped) {
                record.clear();
                record.extend_from_slice(stored);
            }
            Ok(Some(dropped))
        })
    }

    /// Restricts the definition lines that the reads of this volume give to those `rule`
    /// keeps (`SeqDb::restrict_taxids`, `restrict_seqids`); `volume_start` is the volume's
    /// `OIDStart` in the database (`VolumeRange::start`).
    pub(super) fn set_defline_rule(
        &mut self,
        rule: std::sync::Arc<DeflineRule>,
        volume_start: i32,
    ) {
        self.defline_rule = Some(LineRule { rule, volume_start });
    }

    /// Sets the volume's `OID_MASK_TYPE` (`SeqDb::read_alias_tree`) and with it whether the reads
    /// of this volume erase the definition lines of model sequences (`oid_mask::excludes_models`).
    pub(super) fn set_oid_mask_type(&mut self, mask_type: u32) {
        self.oid_mask_type = mask_type;
        self.exclude_model = super::oid_mask::excludes_models(mask_type);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1995-1999
    /// Whether the volume has an `OID_MASK_TYPE` other than 0, of any bits: NCBI's header read
    /// then filters the set it read (`SeqDb::filters_header_sets`).
    pub(super) fn has_oid_mask_type(&self) -> bool {
        self.oid_mask_type != 0
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:879-885
    /// Sets the volume's `MEMB_BIT` (`SeqDb::set_tree_oids`).
    pub(super) fn set_memb_bit(&mut self, memb_bit: u32) {
        self.memb_bit = memb_bit;
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1995-1999
    /// Whether the volume has a non-zero `MEMB_BIT`: NCBI's header read then filters the set it
    /// read (`SeqDb::filters_header_sets`).
    pub(super) fn has_memb_bit(&self) -> bool {
        self.memb_bit != 0
    }

    /// Attaches the alias files' id lists that reach this volume (`SeqDb::read_alias_tree`), or
    /// clears them when `lists` is empty; `volume_start` is the volume's `OIDStart` in the
    /// database (`VolumeRange::start`).
    pub(super) fn set_alias_lists(
        &mut self,
        lists: Vec<std::sync::Arc<super::id_list::AliasIdList>>,
        volume_start: i32,
    ) {
        self.alias_lines = (!lists.is_empty()).then_some(AliasLines {
            lists,
            volume_start,
        });
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    // NCBI's readers of a header (`GetHdr`, `GetSeqIDs`, `GetBioseq`) build the OID list
    // (`x_GetOidList`) before `x_GetFilteredHeader` filters its lines, which may throw (an id
    // list's test of a Seq-id, `filter::line_mask`): the lines of the alias files' id lists come
    // before the error, at a first use of the list (probes of line DBID dlz-alias-sl: blastp,
    // psiblast, rpsblast, rpstblastn, tblastn and deltablast on a first-use alias file).
    /// The `error` of a read that stands for NCBI's of a header (one that cannot be read or
    /// decoded, or whose lines the volume cannot filter), after the mark that NCBI built the OID
    /// list before it, which the database asks its volumes for (`SeqDb::take_cerr`). Called by
    /// `with_header_record` alone, on its cold path: a read that succeeds tests nothing for the
    /// mark, and LOSAT's own reads (`read_header_record`) set none.
    #[cold]
    #[inline(never)]
    fn failed_header_read(&self, error: SeqDbError) -> SeqDbError {
        self.header_read_failed.store(true, Ordering::Relaxed);
        error
    }

    /// Whether a read of a header of the volume failed since the last `take_header_read_failed`.
    pub(super) fn header_read_failed(&self) -> bool {
        self.header_read_failed.load(Ordering::Relaxed)
    }

    /// What a search changes in the volume, for a held database's later search
    /// (`SeqDb::search_state`, `seqdb::held`): whether a read of a header failed. The other fields
    /// are database data, set at the opening or read from the files at first use. Every field, so
    /// that a new one is put in one kind before it builds.
    pub(super) fn search_state(&mut self) -> &mut bool {
        let Volume {
            base: _,
            index: _,
            seq: _,
            hdr: _,
            opening: _,
            defline_rule: _,
            exclude_model: _,
            alias_lines: _,
            oid_mask_type: _,
            memb_bit: _,
            columns: _,
            read_failure: _,
            header_read_failed,
        } = self;
        header_read_failed.get_mut()
    }

    /// `header_read_failed`, cleared.
    pub(super) fn take_header_read_failed(&self) -> bool {
        self.header_read_failed.swap(false, Ordering::Relaxed)
    }

    /// Whether the alias files attached id lists to this volume (`m_VolumeGiLists` not empty).
    pub(super) fn has_alias_lists(&self) -> bool {
        self.alias_lines.is_some()
    }

    /// Whether the reads of this volume remove definition lines: a list's rule (any list erases
    /// the lines without a Seq-id, a taxid list those of other taxids), the alias files' id
    /// lists, the membership bit (`MEMB_BIT`) or the erasure of model lines. Each may leave a
    /// sequence without a line (`SeqDb::drops_lineless_hits`).
    pub(super) fn filters_lines(&self) -> bool {
        self.defline_rule.is_some()
            || self.alias_lines.is_some()
            || self.exclude_model
            || self.memb_bit != 0
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2008-2022
    // NCBI tests `m_MemBit` on each line before `x_FilterHasId`, taxids and `OID_MASK_TYPE`: a
    // line without memberships or with an empty list fails, and otherwise only the first entry of
    // its memberships list is tested against the bit one below `m_MemBit`. Values above 32 shift
    // past a 32-bit signed integer in C++ (undefined behaviour), refused where a line carries
    // memberships whose test depends on the shift.
    /// Which definition lines of `set` pass the volume's `MEMB_BIT` (`m_MemBit`): `None` when
    /// `m_MemBit` is 0, else one flag per line.
    fn memb_mask(&self, set: &crate::seqid::DeflineSet) -> Result<Option<Vec<bool>>, SeqDbError> {
        if self.memb_bit == 0 {
            return Ok(None);
        }
        let bit_mask = (self.memb_bit <= 32).then(|| 1u32 << (self.memb_bit - 1));
        let mut mask = Vec::with_capacity(set.deflines.len());
        for defline in &set.deflines {
            let Some(&first) = defline.memberships.as_deref().and_then(<[i32]>::first) else {
                mask.push(false);
                continue;
            };
            let Some(bit_mask) = bit_mask else {
                return Err(SeqDbError::Unsupported {
                    path: self.base.clone(),
                    message: format!(
                        "alias file MEMB_BIT {} is past the 32 bits of a membership bitmask \
                         (NCBI shifts a 32-bit integer by {}, which is undefined behaviour)",
                        self.memb_bit,
                        self.memb_bit - 1,
                    ),
                });
            };
            mask.push(((first as u32) & bit_mask) != 0);
        }
        Ok(Some(mask))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1990-1995
    // This is the read of `GetBioseq` (seqdbvol.cpp:1324-1325); the overload with a stream, for
    // `GetSeqIDs`, does the same (2106-2111). The lists read the Seq-ids of a volume whose first
    // OID is not 0 with the tags of `BL_ORD_ID` made OIDs in the database
    // (`super::adjust_ordinal_tags`): a list's `gnl|BL_ORD_ID|n` keeps a line whose stored tag plus
    // the volume's first OID is n. The lookup that selected the OID read the stored number (the
    // accession table of `makeblastdb -input_type blastdb`, or a FASTA id `gnl|BL_ORD_ID|n` of
    // `-parse_seqids`), so on a list of databases or a database of several volumes the OID it
    // found may keep no line, and a line with another id may be kept or removed by the sum
    // (line DBID ordsl, DECISIONS 55). The read adjusts every line before any test, under every
    // list (a taxid list too): a string tag on a line that the list then erases ends the read
    // (review 2 G1 of line RG D1c-1b).
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2023-2034
    // The search's list and the alias files' lists attached to the volume test each line's
    // Seq-ids as NCBI's filtered header read does (`filter::line_mask`): an exception of
    // NCBI's lookups (a `ti` id whose string tag is no number, a `BL_ORD_ID` or `PIG` id with a
    // string tag) ends the read with NCBI's exception (`SeqDbError::Ncbi`). Lines that `memb_kept`
    // already rejected are skipped before any list lookup or taxid test.
    /// Which definition lines of the sequence `oid` (volume-relative), decoded as `set`, the
    /// membership bit (`memb_kept`), the search's list rule and the alias files' id lists keep, as
    /// NCBI's filtered header read tests them: `None` where a seqid rule keeps none; the reader's
    /// error for a tag NCBI's read cannot adjust, NCBI's exception of a lookup.
    fn list_mask(
        &self,
        oid: u32,
        set: &crate::seqid::DeflineSet,
        memb_kept: Option<&[bool]>,
    ) -> Result<Option<Vec<bool>>, SeqDbError> {
        let user = self.defline_rule.as_ref();
        let alias = self.alias_lines.as_ref();
        let volume_start = match (user, alias) {
            (Some(line_rule), _) => line_rule.volume_start,
            (None, Some(lines)) => lines.volume_start,
            (None, None) => {
                return Ok(Some(
                    memb_kept.map_or_else(|| vec![true; set.deflines.len()], <[bool]>::to_vec),
                ));
            }
        };
        let reads_seqids = alias.is_some() || user.is_some_and(|rule| rule.rule.reads_seqids());
        let adjusted;
        let set = if volume_start != 0 && super::has_ordinal_tag(set) {
            let mut copy = set.clone();
            match super::adjust_ordinal_tags(&mut copy, volume_start) {
                Ok(_) => {
                    adjusted = copy;
                    &adjusted
                }
                // A taxid rule compares no Seq-id: NCBI's sum past a signed 32-bit id raises no
                // exception and changes none of its tests, and the reports adjust the kept lines
                // again where they read them.
                Err(super::OrdinalTagError::PastSigned32) if !reads_seqids => set,
                Err(error) => {
                    let named = i64::from(volume_start) + i64::from(oid);
                    return Err(error.error(&self.base, named));
                }
            }
        } else {
            set
        };
        let lists = alias.map_or(&[][..], |lines| lines.lists.as_slice());
        super::filter::line_mask(
            user.map(|line_rule| &*line_rule.rule),
            lists,
            set,
            memb_kept,
        )
        .map_err(SeqDbError::Ncbi)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2006-2058
    // `MEMB_BIT` runs first, then the lists' tests on the lines it keeps, and the erasure of model
    // lines last on the lines they keep; a line whose every test passes is kept. A sequence whose
    // every line is erased is read with none, as NCBI's `GetHdr` gives it (probes A2, A7a of line
    // RG D1b): its hits get no Seq-align (`SeqDb::line_read`), and `GetBioseq` gives none. The
    // accession guide's warning about an id (`oid_mask::is_predicted`) is posted at each of NCBI's
    // header reads that is not served by its cache of filtered headers (seqdbvol.cpp:1977-1988, a
    // cache of the main thread): LOSAT does not count those reads and refuses such an id. NCBI
    // decodes the whole header before it removes a line (seqdbvol.cpp:1993, 2057), and its
    // decoder writes an error for each byte it reads as '#' in a line it then removes too (probe b1
    // of line RG D1b-2): refused as the bytes of a kept line are where they are read.
    /// Which definition lines of the sequence `oid` (volume-relative), decoded as `set`, the reads
    /// keep, as NCBI's filtered header read tests them (`MEMB_BIT`, then the search's list rule
    /// and the alias files' id lists, `list_mask`, then the erasure of model lines): `None` where
    /// a seqid rule keeps none; the reader's error for a tag NCBI's read cannot adjust, NCBI's
    /// exception of a lookup, LOSAT's refusals of a removed line with bytes NCBI reads as '#', of
    /// an id the accession guide warns about, and of `MEMB_BIT` past 32 bits on memberships.
    fn filtered_mask(
        &self,
        oid: u32,
        set: &crate::seqid::DeflineSet,
    ) -> Result<Option<Vec<bool>>, SeqDbError> {
        let memb_kept = self.memb_mask(set)?;
        let mut mask = match self.list_mask(oid, set, memb_kept.as_deref())? {
            Some(mask) => mask,
            None => {
                self.refuse_removed_replaced_bytes(oid, set, &vec![false; set.deflines.len()])?;
                return Ok(None);
            }
        };
        let mut warned = false;
        if self.exclude_model {
            for (keep, defline) in mask.iter_mut().zip(&set.deflines) {
                if *keep {
                    *keep = !super::oid_mask::is_model_line(&defline.ids, &mut |_| warned = true);
                }
            }
        }
        self.refuse_removed_replaced_bytes(oid, set, &mask)?;
        if warned {
            return Err(SeqDbError::Unsupported {
                path: self.base.clone(),
                message: format!(
                    "sequence {oid} of the volume: a Seq-id that NCBI's accession guide warns \
                     about, under the alias files' OID_MASK_TYPE (NCBI writes the warning at each \
                     of its uncached reads of the header)"
                ),
            });
        }
        Ok(Some(mask))
    }

    /// LOSAT's refusal of the sequence `oid` (volume-relative) where a line of `set` that `mask`
    /// removes has bytes NCBI reads as '#' (`filtered_mask`).
    fn refuse_removed_replaced_bytes(
        &self,
        oid: u32,
        set: &crate::seqid::DeflineSet,
        mask: &[bool],
    ) -> Result<(), SeqDbError> {
        let removed_replaced = set.deflines.iter().zip(mask).any(|(defline, &keep)| {
            !keep && (defline.replaced_title_bytes > 0 || defline.replaced_id_bytes > 0)
        });
        if removed_replaced {
            let what = if self.memb_bit != 0 {
                "a list, MEMB_BIT or the alias files' OID_MASK_TYPE"
            } else {
                "a list or the alias files' OID_MASK_TYPE"
            };
            return Err(SeqDbError::Unsupported {
                path: self.base.clone(),
                message: format!(
                    "sequence {oid} of the volume: a definition line that {what} removes, with \
                     bytes NCBI reads as '#' (it writes an error each time it reads them)"
                ),
            });
        }
        Ok(())
    }

    /// [`Volume::filtered_mask`] for a read of the sequence `oid` (volume-relative): LOSAT's
    /// refusal (`no_line_kept`) where a seqid rule keeps no line.
    fn line_mask(&self, oid: u32, set: &crate::seqid::DeflineSet) -> Result<Vec<bool>, SeqDbError> {
        self.filtered_mask(oid, set)?
            .ok_or_else(|| self.no_line_kept(oid))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1909-1946
    /// Whether the volume's rule fills NCBI's `CSeqDBIdSet` (`x_InitIdSet`): a negative seqid
    /// list (also one version 5 processing emptied), a positive GI list, or a negative GI list
    /// (`SeqDb::excludes_lineless_at_fetch`).
    pub(super) fn has_fetch_exclusion_list(&self) -> bool {
        self.defline_rule.as_ref().is_some_and(|line_rule| {
            matches!(
                &*line_rule.rule,
                super::filter::DeflineRule::NegativeSeqids(_)
                    | super::filter::DeflineRule::Gis(_)
                    | super::filter::DeflineRule::NegativeGis(_)
            )
        })
    }

    /// Whether the volume's reads keep a line with a Seq-id of the sequence `oid`
    /// (volume-relative; `SeqDb::line_read`): false where the list's rule or the alias files'
    /// lists keep none with a Seq-id (an alias `TAXIDLIST` can rescue a line without a Seq-id,
    /// which still gives `GetSeqIDs` nothing) or the erasure of model lines leaves none, and where
    /// the volume filters no line, where none of its lines holds a Seq-id
    /// (`header::holds_a_seqid`); the reader's error for a tag that NCBI's read cannot adjust
    /// (NCBI's `GetSeqIDs` of the Seq-align throws there), LOSAT's refusal of `filtered_mask`.
    /// With it, whether the record holds a UTF8String where a VisibleString is expected
    /// (`DeflineSet::utf8`; false where the volume filters no line, whose walk of the record does
    /// not read the strings).
    pub(super) fn line_read(&self, oid: u32) -> Result<(bool, bool), SeqDbError> {
        if !self.filters_lines() {
            let kept = self.with_header_record(oid, holds_a_seqid)?;
            return Ok((kept, false));
        }
        self.with_header_record(oid, |record, path| {
            let set = decode_full(record, path)?;
            let kept = self.filtered_mask(oid, &set)?.is_some_and(|mask| {
                mask.iter()
                    .zip(&set.deflines)
                    .any(|(&keep, defline)| keep && !defline.ids.is_empty())
            });
            Ok((kept, set.utf8))
        })
    }

    /// `decoded`, the definition lines of `record` (one sequence's header), without those
    /// that the volume's `DeflineRule` removes; `decoded` itself without a rule.
    fn kept_lines<T: DeflineList>(
        &self,
        oid: u32,
        record: &[u8],
        path: &Path,
        decoded: Result<T, SeqDbError>,
    ) -> Result<T, SeqDbError> {
        if !self.filters_lines() {
            return decoded;
        }
        let mut decoded = decoded?;
        let keep = self.line_mask(oid, &decode_full(record, path)?)?;
        decoded.retain_lines(&keep);
        Ok(decoded)
    }

    /// The header of the sequence `oid` (volume-relative) in the bytes `record` (`header`): the
    /// definition lines of a record without parsed Seq-ids with their `taxid` (`deflines`).
    fn decode_header(
        &self,
        oid: u32,
        record: &[u8],
        path: &Path,
    ) -> Result<VolumeHeader, SeqDbError> {
        match decode_deflines_as(record, path, oid, true) {
            Err(error) if error.is_parsed_seqids() => self
                .decode_kept_set(oid, record, path)
                .map(VolumeHeader::Parsed),
            read => self
                .kept_lines(oid, record, path, read)
                .map(VolumeHeader::Ordinal),
        }
    }

    /// The header of the sequence `oid` (volume-relative) with every definition line it stores:
    /// no list's rule and no erasure of model lines, as NCBI reads the volume searched bare
    /// (`SeqDb::read_stored_header_of_oid`).
    pub fn stored_header(&self, oid: u32) -> Result<VolumeHeader, SeqDbError> {
        self.read_header_record(oid, &self.hdr, |record, path| {
            match decode_deflines_as(record, path, oid, true) {
                Err(error) if error.is_parsed_seqids() => {
                    decode_full(record, path).map(VolumeHeader::Parsed)
                }
                read => read.map(VolumeHeader::Ordinal),
            }
        })
    }

    /// Whether the volume's reads remove a definition line of the sequence `oid`
    /// (volume-relative): its list's rule, the alias files' id lists or the erasure of model
    /// lines (`SeqDb::erases_a_line_of_oid`). The bytes of the removed lines and the accession
    /// guide's warnings are not looked at, as a read of the volume searched bare tests none; the
    /// reader's error for a header that cannot be read or a tag NCBI's read cannot adjust stays,
    /// and so does NCBI's exception of a lookup of the id test (`list_mask`).
    pub(super) fn erases_a_line(&self, oid: u32) -> Result<bool, SeqDbError> {
        if !self.filters_lines() {
            return Ok(false);
        }
        // Not NCBI's read through the alias files, so its failure marks nothing.
        let set = self.read_header_record(oid, &self.hdr, decode_full)?;
        let memb_kept = self.memb_mask(&set)?;
        let Some(mask) = self.list_mask(oid, &set, memb_kept.as_deref())? else {
            return Ok(true);
        };
        Ok(mask.iter().zip(&set.deflines).any(|(&keep, defline)| {
            !keep
                || (self.exclude_model && super::oid_mask::is_model_line(&defline.ids, &mut |_| {}))
        }))
    }

    /// LOSAT's refusal of the sequence `oid` (volume-relative) whose every definition line
    /// the seqid list removes (`filter::no_line_kept`).
    fn no_line_kept(&self, oid: u32) -> SeqDbError {
        SeqDbError::Unsupported {
            path: self.base.clone(),
            message: super::filter::no_line_kept(oid),
        }
    }

    /// `decode_full(record, path)` without the definition lines that the volume's
    /// `DeflineRule` removes.
    fn decode_kept_set(
        &self,
        oid: u32,
        record: &[u8],
        path: &Path,
    ) -> Result<crate::seqid::DeflineSet, SeqDbError> {
        let mut set = crate::seqid::DeflineSet::default();
        self.decode_kept_set_in(oid, record, path, &mut set)?;
        Ok(set)
    }

    /// `decode_kept_set` written over `set`, whose buffers are kept; whether the rule dropped a
    /// line of the record.
    fn decode_kept_set_in(
        &self,
        oid: u32,
        record: &[u8],
        path: &Path,
        set: &mut crate::seqid::DeflineSet,
    ) -> Result<bool, SeqDbError> {
        decode_full_in(record, path, set)?;
        let stored_lines = set.deflines.len();
        if self.filters_lines() {
            let keep = self.line_mask(oid, set)?;
            set.retain_lines(&keep);
        }
        Ok(set.deflines.len() != stored_lines)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2208-2218
    // NCBI decodes every member of the header for each report (`x_GetFilteredHeader`); the
    // reports read the title and the taxid of a record without parsed Seq-ids (its source,
    // `algorithm::common::database::HeaderReader::stored_source`) from this one decode.
    /// The definition lines of the sequence `oid` (volume-relative), with
    /// their ordinal ids still relative to the volume and their `taxid`.
    pub fn deflines(&self, oid: u32) -> Result<Vec<Defline>, SeqDbError> {
        self.deflines_as(oid, true)
    }

    /// `deflines` with every definition line of the stored header: the volume's `DeflineRule` is
    /// not applied (`SeqDb::has_parsed_seqids`, which checks the stored first header of each
    /// volume). The header file is opened in `slot`, the caller's, and closed with it: the volume
    /// itself opens none.
    pub(super) fn stored_deflines(
        &self,
        oid: u32,
        slot: &OnceLock<DbFile>,
    ) -> Result<Vec<Defline>, SeqDbError> {
        self.read_header_record(oid, slot, |record, path| {
            decode_deflines_as(record, path, oid, false)
        })
    }

    /// `deflines`, with the `taxid` of each definition line decoded when `want_taxid`, as NCBI's
    /// `x_GetHdrAsn1` reads the record (`header::decode_deflines_as`; `defline_taxids` keeps the
    /// taxids of the same decode). The reads of the stored titles (`deflines`, `visit_deflines_as`)
    /// decode the taxid; only `stored_deflines` skips it.
    pub fn deflines_as(&self, oid: u32, want_taxid: bool) -> Result<Vec<Defline>, SeqDbError> {
        self.read_header_record(oid, &self.hdr, |record, path| {
            self.kept_lines(
                oid,
                record,
                path,
                decode_deflines_as(record, path, oid, want_taxid),
            )
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-323
    /// The lengths that the index alone gives for the nucleotides `first..end` (volume-relative),
    /// one read of each offset array for the range: `GetSeqLengthExact`'s whole bytes times four
    /// plus 0 and plus 3 (the count that the last byte holds), so the length that
    /// [`Volume::nucleotide_length`] reads lies between them; `None` for a sequence whose length
    /// that read would not give (offsets out of order, past the end of the sequence file, or a
    /// length that may pass a signed 32-bit length), where `nucleotide_length` reports the error.
    /// No read of the sequence file. For the walk of the database's masks (`SeqDb::
    /// first_searched_masks`, review 2 S4 of M4a-2b), which reads the last byte only where the
    /// refusal differs within the bounds.
    pub fn nucleotide_length_bounds(
        &self,
        first: u32,
        end: u32,
    ) -> Result<Vec<Option<(usize, usize)>>, SeqDbError> {
        self.check_range(first, end)?;
        let seq = self.index.sequence_offsets(first, end)?;
        let amb = self.index.ambiguity_offsets(first, end)?;
        let file_len = self.seq_file()?.readable_len();
        Ok(seq
            .windows(2)
            .zip(&amb)
            .map(|(pair, &amb_start)| {
                let (start, amb_start, next) =
                    (u64::from(pair[0]), u64::from(amb_start), u64::from(pair[1]));
                if !(start < amb_start && amb_start <= next) || amb_start > file_len {
                    return None;
                }
                let high = packed_length(start, amb_start, 3);
                (high <= i32::MAX as u64)
                    .then(|| (packed_length(start, amb_start, 0) as usize, high as usize))
            })
            .collect())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-323
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:404-426
    // `GetSeqLength` finds the volume and reads the length; it builds no OID list, so a list that
    // fails to build (an alias file's missing `OIDLIST`) does not fail it: a search's setup reads
    // OID 0's length there, and the search fails at its first read of a sequence (line RG T8n,
    // review B1).
    /// The exact length of nucleotide `oid` (volume-relative; `named` its OID in the database) as
    /// NCBI's `GetSeqLengthExact` computes it (`GetSeqLength`: blastdbcmd's `-outfmt %l` and
    /// `-exact_length`, the first OID's length of a search), without the overflow of its 32-bit
    /// product (`ncbi_nucleotide_length`). It copies the byte before the ambiguity offset
    /// (`end_offset - 1`) out of the file, which crashes NCBI on a file of no bytes at any offset
    /// (`x_empty_file_crash`); for an ambiguity offset of 0 that byte lies before the mapping, an
    /// undefined read (what NCBI gives there depends on the memory before the mapping), refused. It
    /// opens the sequence file without the failure of the search's OID list
    /// (`set_sequence_read_failure`), which NCBI's read of a length does not meet.
    pub fn nucleotide_length_i64(&self, oid: u32, named: u32) -> Result<i64, SeqDbError> {
        let (start, amb_start) = self.x_nucleotide_start_and_ambiguity(oid)?;
        let file = self.lazy_file(&self.seq, "sq")?;
        if file.is_empty() {
            return Err(self.x_empty_file_crash());
        }
        let at = i64::from(amb_start) - 1;
        self.x_nucleotide_length_from_byte(file, start, amb_start, at, named)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841
    /// The length of nucleotide `oid` (volume-relative; `named` its OID in the database) as
    /// NCBI's `x_GetSequence` gives it to the readers of the letters (`GetBioseq`,
    /// `x_GetAmbigSeq`, the maskers' and SAM's IUPAC readers): [`Self::nucleotide_sequence_or_null_i64`],
    /// with NCBI's null pointer as its length of -1. A positive length past NCBI's signed 32-bit
    /// `int` is refused: LOSAT's readers of the letters, as NCBI's, hold a position in 32 bits
    /// (NCBI's own length wraps there, `ncbi_nucleotide_length`).
    #[inline]
    pub fn nucleotide_letters_len(&self, oid: u32, named: u32) -> Result<i64, SeqDbError> {
        let length = self
            .nucleotide_sequence_or_null_i64(oid, named)?
            .unwrap_or(-1);
        if let Ok(stored) = u64::try_from(length) {
            refuse_long_letters(stored, |message| self.x_sequence_format(named, message))?;
        }
        Ok(length)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841
    /// NCBI's `x_GetSequence` of nucleotide `oid` (volume-relative; `named` its OID in the
    /// database): `None` where it returns the null pointer (with a length of -1), which a file of
    /// no bytes maps at offset 0, the crash at any other offset of that file
    /// (`x_empty_file_nucleotide`); otherwise the length of [`ncbi_nucleotide_length`] from the
    /// byte NCBI reads, `file[start + whole_bytes]` (before the sequence's start where its offsets
    /// lie `2^31` bytes or more apart, so NCBI crashes there). The one owner of the reader, for
    /// the callers that test the pointer itself (`GetSequence` in blastdbcheck).
    pub fn nucleotide_sequence_or_null_i64(
        &self,
        oid: u32,
        named: u32,
    ) -> Result<Option<i64>, SeqDbError> {
        let (start, amb_start) = self.x_nucleotide_start_and_ambiguity(oid)?;
        let file = self.seq_file()?;
        if file.is_empty() {
            self.x_empty_file_nucleotide(start)?;
            return Ok(None);
        }
        let at = i64::from(start) + i64::from(ncbi_whole_bytes(start, amb_start));
        self.x_nucleotide_length_from_byte(file, start, amb_start, at, named)
            .map(Some)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:671-681
    /// The sequence offset and the ambiguity offset of nucleotide `oid` (volume-relative), read
    /// as NCBI's `GetSeqStartEnd` reads them ([`IndexFile::nucleotide_words`]): the sequence
    /// offset, then the ambiguity offset, so an offset past the index file's mapping is refused
    /// at the first one NCBI reads there.
    fn x_nucleotide_start_and_ambiguity(&self, oid: u32) -> Result<(u32, u32), SeqDbError> {
        self.check_range(oid, oid.saturating_add(1))?;
        self.index.nucleotide_words(oid)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:312-323
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1828-1838
    /// The length of a nucleotide that starts at `start` of the non-empty `file` and whose
    /// ambiguity data starts at `amb_start`, where NCBI reads the byte of the bases' count at
    /// `at` (`GetSeqLengthExact`: `amb_start - 1`; `x_GetSequence`: `start + whole_bytes`):
    /// [`ncbi_nucleotide_length`] of the whole bytes and that byte. Refuses an `at` before the
    /// sequence file mapping (e.g. `amb_start == 0`), an undefined read in NCBI (a crash or
    /// not, from the memory before the mapping), or past its end, where NCBI crashes.
    fn x_nucleotide_length_from_byte(
        &self,
        file: &DbFile,
        start: u32,
        amb_start: u32,
        at: i64,
        named: u32,
    ) -> Result<i64, SeqDbError> {
        if at < 0 {
            return Err(SeqDbError::NcbiCrashes {
                path: file.path().to_path_buf(),
                message: format!(
                    "sequence {named}: ambiguity offset {amb_start} causes NCBI to read before \
                     the start of the sequence file mapping"
                ),
            });
        }
        let last = file.with_range(at as u64, at as u64 + 1, |b| b[0])?;
        Ok(ncbi_nucleotide_length(
            ncbi_whole_bytes(start, amb_start),
            last,
        ))
    }

    /// The format error `message` of sequence `named` (its OID in the database) of this volume's
    /// sequence file (`refuse_long_letters`).
    fn x_sequence_format(&self, named: u32, message: &str) -> SeqDbError {
        SeqDbError::Format {
            path: with_extension(&self.base, self.index.seqtype, "sq"),
            message: format!("sequence {named}: {message}"),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-323 (quoted
    // at `nucleotide_length_bounds`)
    /// The length in bases of nucleotide `oid` (volume-relative; `named` its OID in the database,
    /// which the messages name), from the last byte of its packed bases only.
    pub fn nucleotide_length(&self, oid: u32, named: u32) -> Result<usize, SeqDbError> {
        self.check_range(oid, oid.saturating_add(1))?;
        let amb = self.index.ambiguity_offsets(oid, oid + 1)?;
        let seq = self.index.sequence_offsets(oid, oid + 1)?;
        let (start, amb_start, next) = (u64::from(seq[0]), u64::from(amb[0]), u64::from(seq[1]));
        let file = self.seq_file()?;
        if !(start < amb_start && amb_start <= next) {
            return Err(SeqDbError::Format {
                path: file.path().to_path_buf(),
                message: format!("sequence {named}: the ambiguity offset lies outside its data"),
            });
        }
        let last = file.with_range(amb_start - 1, amb_start, |last| last[0])?;
        refuse_long_letters(packed_length(start, amb_start, last), |message| {
            self.x_sequence_format(named, message)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1647
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1380-1424
    /// The IUPAC letters `[from, to)` of nucleotide `oid` (volume-relative; `named` its OID in
    /// the database, which the messages name), as its stored data give them: the 2-bit bases of
    /// the range and the ambiguity runs that overlap it, as NCBI's `rebuild` writes them:
    /// `RebuildDna::Na8` rebuilds the region up to `to` (`GetAmbigSeq` of a range), `Na4` the
    /// whole sequence (`GetBioseq`, whose letters of the range are written). Only the bytes of the
    /// range and the sequence's ambiguity data are read.
    pub fn nucleotide_iupac_range(
        &self,
        oid: u32,
        named: u32,
        from: usize,
        to: usize,
        rebuild: RebuildDna,
    ) -> Result<Vec<u8>, SeqDbError> {
        let region_end = match rebuild {
            RebuildDna::Na8 => Some(to),
            RebuildDna::Na4 => None,
        };
        let ambiguity = self.x_nucleotide_ambiguity(oid, named, rebuild, region_end)?;
        self.nucleotide_iupac_range_with(oid, named, from, to, &ambiguity)
    }

    /// The IUPAC letters of the whole nucleotide `oid` (volume-relative; `named` its OID in the
    /// database) as NCBI's `rebuild` writes them: [`Volume::nucleotide_iupac_range`] of
    /// `[0, length)` with the length that [`Volume::nucleotide_ambiguity`] reads, not read a second
    /// time.
    pub fn nucleotide_iupac(
        &self,
        oid: u32,
        named: u32,
        rebuild: RebuildDna,
    ) -> Result<Vec<u8>, SeqDbError> {
        let ambiguity = self.nucleotide_ambiguity(oid, named, rebuild)?;
        self.nucleotide_iupac_range_with(oid, named, 0, ambiguity.length, &ambiguity)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1647,2350-2386
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:652-662
    /// The length of nucleotide `oid` (volume-relative; `named` its OID in the database), as
    /// `x_GetSequence` gives it to the readers of the letters ([`Volume::nucleotide_letters_len`]),
    /// and the ambiguity runs that NCBI's `rebuild` of the whole sequence writes
    /// (`decode_ambiguity_runs`), read once for any number of
    /// [`Volume::nucleotide_iupac_range_with`] calls on the same sequence.
    pub fn nucleotide_ambiguity(
        &self,
        oid: u32,
        named: u32,
        rebuild: RebuildDna,
    ) -> Result<NucleotideAmbiguity, SeqDbError> {
        self.x_nucleotide_ambiguity(oid, named, rebuild, None)
    }

    /// [`Volume::nucleotide_ambiguity`] of the rebuild of the bases before `region_end` (none:
    /// the whole sequence), at most the length.
    fn x_nucleotide_ambiguity(
        &self,
        oid: u32,
        named: u32,
        rebuild: RebuildDna,
        region_end: Option<usize>,
    ) -> Result<NucleotideAmbiguity, SeqDbError> {
        let length = self.nucleotide_letters_len(oid, named)?;
        let file = self.seq_file()?;
        let seq = self.index.sequence_offsets(oid, oid + 1)?;
        if length < 1 {
            return Ok(NucleotideAmbiguity::new(
                0,
                u64::from(seq[0]),
                Vec::new(),
                None,
            ));
        }
        let length = length as usize;
        let amb = self.index.ambiguity_offsets(oid, oid + 1)?;
        let (packed_start, amb_start, next) = (seq[0], amb[0], seq[1]);
        if amb_start > next {
            return Err(SeqDbError::Format {
                path: file.path().to_path_buf(),
                message: super::AMBIGUITY_DATA_ERROR.to_string(),
            });
        }
        let (mut runs, mut reach) = (Vec::new(), None);
        if u64::from(amb_start) < u64::from(next) {
            let words: Vec<u32> =
                file.with_range(u64::from(amb_start), u64::from(next), |data| {
                    data.chunks_exact(4)
                        .map(|word| u32::from_be_bytes([word[0], word[1], word[2], word[3]]))
                        .collect()
                })?;
            let end = region_end.map_or(length, |end| end.min(length));
            // The length that places the entries (`ambiguity_entry`) is NCBI's here, below 2^31
            // (each offset is then NCBI's `Int4`), the stored one (`stored_length`) in
            // `SequenceBlock::ambiguity_runs`: equal for a well-formed sequence; one owner once
            // D4's limit lifts.
            (runs, reach) = x_decode_ambiguity_runs(&words, rebuild, end, length as u64)
                .map_err(|message| x_sequence_format_error(file.path(), named, message))?;
        }
        Ok(NucleotideAmbiguity::new(
            length,
            u64::from(packed_start),
            runs,
            reach,
        ))
    }

    /// The error of a read of nucleotide `oid` (`named` its OID in the database) whose rebuild
    /// reads past its ambiguity data (`NucleotideAmbiguity::reach`), the error of
    /// `decode_ambiguity_runs` there.
    fn x_overrun_error(&self, named: u32) -> SeqDbError {
        match self.seq_file() {
            Ok(file) => x_sequence_format_error(file.path(), named, AMBIGUITY_OVERRUN),
            Err(error) => error,
        }
    }

    /// [`Volume::nucleotide_iupac_range`] with the length and the ambiguity runs that
    /// [`Volume::nucleotide_ambiguity`] read for the same `oid`: one read of the range's packed
    /// bytes, and a binary search for the first run that can overlap the range.
    pub fn nucleotide_iupac_range_with(
        &self,
        oid: u32,
        named: u32,
        from: usize,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<Vec<u8>, SeqDbError> {
        // The rebuild of the region that `ambiguity` was read for reads past the data.
        if ambiguity.reach.is_some() {
            return Err(self.x_overrun_error(named));
        }
        self.x_iupac_range(oid, named, from, to, ambiguity)
    }

    /// The letters `[from, to)` of `ambiguity`'s rebuild, without the test of its reach.
    fn x_iupac_range(
        &self,
        oid: u32,
        named: u32,
        from: usize,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<Vec<u8>, SeqDbError> {
        x_check_letters(named, from, to, ambiguity.length)?;
        let mut letters = self.x_iupac_bases(oid, from, to, ambiguity)?;
        ambiguity.overlay(from, to, &mut letters);
        Ok(letters)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-842
    /// [`Volume::nucleotide_iupac_range_with`] as NCBI's formatters read a database nucleotide
    /// (its data loader, `CCachedSequence::SplitSeqData` with fixed slices): in the slices of
    /// `loader_slices`, each rebuilt as its own region (`GetAmbigSeq` of the slice,
    /// `x_overlay_runs_in_ranges`) and read whole; where those letters are the whole sequence's
    /// (`loader_slices` gives none), `nucleotide_iupac_range_with`'s. Ambiguity data shorter than
    /// their count fail where the slices up to the one that holds the range's last base read past
    /// them (`loader_read_check`); the slices before give their letters.
    pub fn loader_iupac_range_with(
        &self,
        oid: u32,
        named: u32,
        from: usize,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<Vec<u8>, SeqDbError> {
        if from < to {
            self.loader_read_check(named, to, ambiguity)?;
        }
        let length = ambiguity.length;
        if !x_loader_sliced(length, || ambiguity.descend) || from >= to {
            return self.x_iupac_range(oid, named, from, to, ambiguity);
        }
        x_check_letters(named, from, to, length)?;
        // The slices that hold the range, read whole: each is its own region.
        let (first, end) = ambiguity.loader_span(from, to);
        let mut letters = self.x_iupac_bases(oid, first, end, ambiguity)?;
        ambiguity.loader_overlay(first, end, &mut letters);
        letters.truncate(to - first);
        letters.drain(..from - first);
        Ok(letters)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-842
    /// NCBI's data loader's read of the bases before `to` of the nucleotide whose `ambiguity`
    /// [`Volume::nucleotide_ambiguity`] read (`named` its OID in the database): its slices up to
    /// the one that holds base `to - 1` (`loader_end`) read ambiguity data shorter than their
    /// count up to their end, an error where they read past them (`AmbiguityReach::reads_past`),
    /// as NCBI's loader does. The one test of such reads (`loader_iupac_range_with`, and the
    /// searches' checks of the sequences their reports show).
    pub fn loader_read_check(
        &self,
        named: u32,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<(), SeqDbError> {
        let length = ambiguity.length;
        match ambiguity.reach {
            Some(reach) if reach.reads_past(loader_end(length, to.min(length))) => {
                Err(self.x_overrun_error(named))
            }
            _ => Ok(()),
        }
    }

    /// The IUPAC letters of the 2-bit bases `[from, to)` (inside the sequence) of nucleotide `oid`
    /// of `ambiguity`, without its runs: one read of the range's packed bytes.
    fn x_iupac_bases(
        &self,
        oid: u32,
        from: usize,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.check_range(oid, oid.saturating_add(1))?;
        let first_byte = (from / 4) as u64;
        let end_byte = (to as u64).div_ceil(4);
        let packed = self.seq_file()?.read_range(
            ambiguity.packed_start + first_byte,
            ambiguity.packed_start + end_byte,
        )?;
        Ok((from..to)
            .map(|at| {
                let byte = packed[at / 4 - first_byte as usize];
                b"ACGT"[usize::from((byte >> (6 - 2 * (at % 4))) & 3)]
            })
            .collect())
    }

    /// EXPERIMENT (LOSAT_X_DBIDXREAD): calls `visit(oid, self.deflines(oid))`
    /// for the sequences `first..end` (volume-relative, non-empty) in order
    /// until `visit` returns false; returns whether every call returned true.
    /// The header offsets of the range are read at once and the records in
    /// pieces of at most `piece_bytes` (one longer record alone), each with one
    /// read; a record is decoded from its piece as `deflines` decodes it. A
    /// sequence whose record passes the end of the header file, and every
    /// sequence of a range or piece that cannot be read, goes through
    /// `deflines`, which gives its own result.
    #[cfg(test)]
    pub(super) fn visit_deflines(
        &self,
        first: u32,
        end: u32,
        piece_bytes: u64,
        visit: &mut dyn FnMut(u32, Result<Vec<Defline>, SeqDbError>) -> bool,
    ) -> bool {
        self.visit_deflines_as(first, end, piece_bytes, true, visit)
    }

    /// `visit_deflines`, with the `taxid` of each definition line decoded when `want_taxid`
    /// (the results of `deflines_as`): one pass over the headers gives the titles and the taxids.
    pub(super) fn visit_deflines_as(
        &self,
        first: u32,
        end: u32,
        piece_bytes: u64,
        want_taxid: bool,
        visit: &mut dyn FnMut(u32, Result<Vec<Defline>, SeqDbError>) -> bool,
    ) -> bool {
        self.visit_headers(
            first,
            end,
            piece_bytes,
            &|oid| self.deflines_as(oid, want_taxid),
            &|oid, record, path| {
                self.kept_lines(
                    oid,
                    record,
                    path,
                    decode_deflines_as(record, path, oid, want_taxid),
                )
            },
            visit,
        )
    }

    /// `visit_deflines` for `defline_taxids` (OF5b: the taxdb pre-pass of BLASTX 15/16 reads the
    /// taxid of every sequence's first definition line): the same pieces and fallbacks, with
    /// the decoder of `defline_taxids`.
    pub(super) fn visit_defline_taxids(
        &self,
        first: u32,
        end: u32,
        piece_bytes: u64,
        visit: &mut dyn FnMut(u32, Result<Vec<i32>, SeqDbError>) -> bool,
    ) -> bool {
        self.visit_headers(
            first,
            end,
            piece_bytes,
            &|oid| self.defline_taxids(oid),
            &|oid, record, path| {
                self.kept_lines(oid, record, path, decode_defline_taxids(record, path, oid))
            },
            visit,
        )
    }

    /// The shared walk of `visit_deflines` and `visit_defline_taxids`: `single(oid)` is the
    /// one-sequence read that gives the result for a sequence that is not read in a piece,
    /// `decode(oid, record, path)` decodes a record read in a piece.
    fn visit_headers<T>(
        &self,
        first: u32,
        end: u32,
        piece_bytes: u64,
        single: &dyn Fn(u32) -> Result<T, SeqDbError>,
        decode: &dyn Fn(u32, &[u8], &Path) -> Result<T, SeqDbError>,
        visit: &mut dyn FnMut(u32, Result<T, SeqDbError>) -> bool,
    ) -> bool {
        let one_by_one =
            |oids: std::ops::Range<u32>,
             visit: &mut dyn FnMut(u32, Result<T, SeqDbError>) -> bool| {
                oids.into_iter().all(|oid| visit(oid, single(oid)))
            };
        if self.check_range(first, end).is_err() {
            return one_by_one(first..end, visit);
        }
        let (Ok(offsets), Ok(file)) = (self.index.header_offsets(first, end), self.hdr_file())
        else {
            return one_by_one(first..end, visit);
        };
        let hr_path = with_extension(&self.base, self.index.seqtype, "hr");
        let mut i = 0usize;
        let count = (end - first) as usize;
        while i < count {
            let start = u64::from(offsets[i]);
            if offsets[i + 1] < offsets[i] || u64::from(offsets[i + 1]) > file.len() {
                // Non-ascending or zero-page record: `deflines` gives its exact result.
                if !one_by_one(first + i as u32..first + i as u32 + 1, visit) {
                    return false;
                }
                i += 1;
                continue;
            }
            let mut stop = i + 1;
            while stop < count
                && offsets[stop + 1] >= offsets[stop]
                && u64::from(offsets[stop + 1]) <= file.len()
                && u64::from(offsets[stop + 1]) - start <= piece_bytes
            {
                stop += 1;
            }
            let piece_end = u64::from(offsets[stop]);
            let Ok(data) = file.read_range(start, piece_end) else {
                if !one_by_one(first + i as u32..first + stop as u32, visit) {
                    return false;
                }
                i = stop;
                continue;
            };
            for j in i..stop {
                let lo = (u64::from(offsets[j]) - start) as usize;
                let hi = (u64::from(offsets[j + 1]) - start) as usize;
                if !visit(
                    first + j as u32,
                    decode(first + j as u32, &data[lo..hi], &hr_path),
                ) {
                    return false;
                }
            }
            i = stop;
        }
        true
    }
}

/// EXPERIMENT (LOSAT_X_BNDBSMALL): sequence offsets of one volume from `first` on, kept by
/// `BlockLister` for `Volume::x_listed_block_end`.
#[derive(Debug, Default)]
pub(super) struct XOffsetWindow {
    first: u32,
    offsets: Vec<u32>,
}

impl XOffsetWindow {
    /// Whether the window holds the offset of `oid`.
    pub(super) fn holds(&self, oid: u32) -> bool {
        oid >= self.first && ((oid - self.first) as usize) < self.offsets.len()
    }

    /// The offsets of `first..=end` when the window holds them all.
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    pub(super) fn held(&self, first: u32, end: u32) -> Option<&[u32]> {
        (self.holds(first) && self.holds(end))
            .then(|| &self.offsets[(first - self.first) as usize..=(end - self.first) as usize])
    }
}

/// Entries of the first window that `Volume::x_read_block_end` reads.
const X_BLOCK_END_WINDOW: usize = 1024;
/// The largest window of `Volume::x_read_block_end` (1 MiB of offsets).
const X_BLOCK_END_MAX_WINDOW: usize = 1 << 18;

/// `Volume::block_end` over the held sequence offsets (`lead`: `Volume::lead`).
pub(super) fn held_block_end(offsets: &[u32], first: u32, max_bytes: u64, lead: u64) -> u32 {
    let n = (offsets.len() - 1) as u32;
    if max_bytes < lead {
        return first + 1;
    }
    let first_start = u64::from(offsets[first as usize]);
    let limit = first_start.saturating_add(max_bytes - lead);
    let last_start = u64::from(offsets[n as usize]);
    if last_start >= first_start && last_start <= limit {
        return n;
    }
    let mut prev = first_start;
    for end in first + 1..=n {
        let offset = u64::from(offsets[end as usize]);
        if offset < prev || offset > limit {
            return (end - 1).max(first + 1);
        }
        prev = offset;
    }
    n
}

/// Where `Volume::read_block_in` puts the bytes of a block.
enum BlockBuffer<'a> {
    /// A new buffer (`read_block`).
    New,
    /// `DbFile::x_read_range_mapped`'s buffer (pooled via `X_BYTES` from `X_MAPPED_FROM` bytes
    /// on 64-bit glibc; a new buffer otherwise).
    Mapped,
    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): the worker's buffer
    /// (`File::x_read_range_into`).
    Given(&'a mut Vec<u8>),
}

impl BlockBuffer<'_> {
    /// The bytes `start..end` of `file` in this buffer.
    #[inline(always)]
    fn read(self, file: &DbFile, start: u64, end: u64) -> Result<Vec<u8>, SeqDbError> {
        match self {
            Self::New => file.read_range(start, end),
            Self::Mapped => file.x_read_range_mapped(start, end),
            Self::Given(kept) => file.x_read_range_into(start, end, kept),
        }
    }
}

/// What the index says of the nucleotides of a block that a search reads
/// (`SeqDb::check_nucleotide_search_block`): their number before the scan's stop and their lengths,
/// each at most 3 bases more than the stored one (the last byte's count is not read).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CheckedBlock {
    pub count: usize,
    pub longest: u64,
    pub total: u64,
    /// Whether NCBI's multithreaded scan stops in the block or before it
    /// (`SequenceBlock::stopped_at_negative`).
    pub stopped: bool,
}

impl CheckedBlock {
    fn add(&mut self, length: usize) {
        self.count += 1;
        self.longest = self.longest.max(length as u64);
        self.total += length as u64;
    }
}

/// A contiguous range of sequences of one volume, held in memory.
///
/// Sequences are addressed by their position `i` in the block
/// (`0..self.len()`); the database ordinal id of position `i` is
/// `self.first_ordinal() + i`, its OID `first_oid + i`, by which the messages name it.
#[derive(Debug, Clone)]
pub struct SequenceBlock {
    seqtype: SeqType,
    first_ordinal: u32,
    first_oid: u32,
    path: PathBuf,
    data: Vec<u8>,
    data_start: u64,
    /// Start offsets of the block's sequences in the file, plus the end.
    seq_offsets: Vec<u32>,
    /// Ambiguity start offsets of the block's sequences (nucleotide).
    amb_offsets: Vec<u32>,
    /// Whether a multithreaded DB-split scan stopped early at a negative-length sequence
    /// (`CSeqDBImpl::x_FillSeqBuffer`, seqdbimpl.cpp:699-707).
    stopped_at_negative: bool,
    /// Per-sequence flag for nucleotide sequences with `amb > next` whose ambiguity read throws
    /// NCBI's `File error: could not get ambiguity data.` (`seqdbvol.cpp:2358-2363`); `None` on
    /// every normal block.
    amb_error: Option<Box<[bool]>>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:323-328,375
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1838
// NCBI's preliminary stage lends each sequence's bytes in its mapping of the volume and copies
// none; its length comes from the sequence's last stored byte.
/// No NCBI counterpart (only where the bytes are kept): a block of nucleotides as blastn's
/// preliminary stage reads it (`SeqDb::x_read_nucleotide_stage_block`): the stored bytes of its
/// sequences, all of a block of several sequences (each shorter than the block's cut) and of a
/// sequence whose data are no more than the caller's number of bytes. A last sequence with more
/// stored bytes is deferred: the block holds its last stored byte (its length), and its bytes are
/// read where they are needed (`SeqDb::x_read_nucleotide_job`). The ambiguity data of a last
/// sequence whose data pass that number are not read: the scan does not use them, and an `-ungapped`
/// search's re-evaluation reads them from the files (`x_holding`).
#[derive(Debug)]
pub struct XStageBlock {
    block: SequenceBlock,
    deferred: Option<XDeferred>,
    /// Whether the block holds all data of its last sequence too (the stored bytes and the
    /// ambiguity data).
    holds_last: bool,
}

/// The deferred last sequence of an `XStageBlock`.
#[derive(Debug, Clone, Copy)]
pub struct XDeferred {
    /// The offset of its stored bytes in the volume's sequence file.
    pub start: u64,
    /// The number of its stored bytes (whole bytes and the last byte with the count of its bases).
    pub stored: usize,
    /// Its last stored byte.
    last: u8,
}

impl XStageBlock {
    /// The empty block of a scan that stopped before it (`SeqDb::mt_scan`).
    pub(super) fn stopped(block: SequenceBlock) -> Self {
        Self::whole(block)
    }

    /// A block read whole.
    fn whole(block: SequenceBlock) -> Self {
        Self {
            block,
            deferred: None,
            holds_last: true,
        }
    }

    /// The number of sequences.
    pub fn len(&self) -> usize {
        self.block.len()
    }

    /// Whether the block holds no sequence.
    pub fn is_empty(&self) -> bool {
        self.block.len() == 0
    }

    /// `SequenceBlock::stopped_at_negative`.
    pub fn stopped_at_negative(&self) -> bool {
        self.block.stopped_at_negative()
    }

    /// `SequenceBlock::x_into_kept`; a block that read no bytes (one deferred sequence) did not
    /// take `kept`, which stays.
    pub fn x_into_kept(self, kept: &mut Vec<u8>) {
        if !self.block.data.is_empty() {
            self.block.x_into_kept(kept);
        }
    }

    /// Whether sequence `i` is the deferred one.
    #[inline]
    pub fn is_deferred(&self, i: usize) -> bool {
        self.deferred.is_some() && i + 1 == self.block.len()
    }

    /// `SequenceBlock::nucleotide_packed_len` of a sequence that is not deferred (`is_deferred`).
    #[inline(always)]
    pub fn nucleotide_packed_len(&self, i: usize) -> Result<(&[u8], usize), SeqDbError> {
        debug_assert!(!self.is_deferred(i));
        self.block.nucleotide_packed_len(i)
    }

    /// The sequences, where the block holds all data of sequence `i`; `None` for a last one whose
    /// ambiguity data, or stored bytes too (`is_deferred`), were not read.
    pub fn x_holding(&self, i: usize) -> Option<&SequenceBlock> {
        (self.holds_last || i + 1 < self.block.len()).then_some(&self.block)
    }

    /// The deferred sequence's length in bases from its last stored byte, refused above NCBI's
    /// signed 32-bit `int` as `nucleotide_packed_len` refuses it.
    #[cold]
    #[inline(never)]
    pub fn deferred_len(&self) -> Result<usize, SeqDbError> {
        let deferred = self.deferred.expect("a deferred sequence");
        let i = self.block.len() - 1;
        let length = stored_bases_of(deferred.stored as u64 - 1, deferred.last);
        refuse_long_letters(length, |message| self.block.format(i, message))
    }

    /// The deferred sequence; `None` in a block without one.
    pub fn deferred(&self) -> Option<XDeferred> {
        self.deferred
    }
}

/// The packed bytes of a nucleotide that stay in its volume's sequence file: their offset there
/// and their number (whole bytes and the last byte with the count of its bases).
#[derive(Debug, Clone, Copy)]
struct XPackedInFile<'db> {
    file: &'db DbFile,
    start: u64,
    stored: usize,
}

/// The most packed bytes that a decode from the file holds at once (`x_packed_pieces`).
const X_PIECE: usize = 64 << 10;

/// Where a decode takes a nucleotide's packed bytes from: a block that holds them, or the file.
#[derive(Clone, Copy)]
enum XPacked<'a> {
    Held(&'a [u8]),
    InFile(XPackedInFile<'a>),
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1540-1592
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
// NCBI's partial fetch reads the ambiguity data and the packed bytes of its ranges in the mapping
// of the file; its fetch after a fence reads the whole sequence there.
/// No NCBI counterpart (only where the bytes are kept): one nucleotide as the traceback reads it
/// (`SeqDb::x_read_listed_letters`): a block that holds it whole, or, for a long one, only its
/// last stored byte (its length) and its ambiguity data, the packed bytes being read from the
/// file by each decode a piece at a time. `nucleotide_packed` of such a block panics.
#[derive(Debug)]
pub struct XListedLetters<'db> {
    block: SequenceBlock,
    file: Option<XPackedInFile<'db>>,
}

impl XListedLetters<'_> {
    /// A sequence read whole.
    fn whole(block: SequenceBlock) -> Self {
        Self { block, file: None }
    }

    /// The block, for the sequence's length, ambiguity runs and errors.
    pub fn block(&self) -> &SequenceBlock {
        &self.block
    }

    /// Whether the packed bytes stay in the file.
    #[cfg(test)]
    pub fn x_in_file(&self) -> bool {
        self.file.is_some()
    }

    /// The block of a sequence read whole (`SequenceBlock::x_recycle`); `None` where the packed
    /// bytes stay in the file.
    pub fn x_into_whole(self) -> Option<SequenceBlock> {
        self.file.is_none().then_some(self.block)
    }

    fn packed(&self) -> XPacked<'_> {
        match self.file {
            Some(file) => XPacked::InFile(file),
            None => XPacked::Held(self.block.nucleotide_packed(0)),
        }
    }

    /// `SequenceBlock::x_nucleotide_blastna_ranges`, with the runs of the whole sequence where the
    /// caller has them (`whole_runs`, `SequenceBlock::x_nucleotide_blastna_ranges_in`).
    pub fn x_blastna_ranges(
        &self,
        ranges: &[(usize, usize)],
        pieces: &BasePieces,
        slices: bool,
        whole_runs: Option<&[AmbiguityRun]>,
    ) -> Result<Vec<u8>, SeqDbError> {
        debug_assert!(whole_runs.is_none_or(|runs| !na8_runs_descend(runs)));
        self.block.x_nucleotide_blastna_ranges_in(
            0,
            self.packed(),
            ranges,
            pieces,
            slices,
            whole_runs,
        )
    }

    /// `SequenceBlock::x_stored_letters`, the packed bytes read from the file where they stay there.
    pub(crate) fn x_stored_letters(&self) -> Result<XStoredLetters<'_>, SeqDbError> {
        self.block.x_stored_letters_of(0, self.packed())
    }

    /// `SequenceBlock::nucleotide_blastna` from the length and runs that
    /// `SequenceBlock::nucleotide_stored` of [`Self::block`] gave; with `mapped`
    /// (LOSAT_X_BNMAPPED) in a buffer of `utils::x_mapped::X_BYTES`.
    pub fn x_blastna_whole(
        &self,
        mapped: bool,
        base_length: usize,
        runs: &[AmbiguityRun],
    ) -> Result<Vec<u8>, SeqDbError> {
        x_nucleotide_blastna_of(self.packed(), mapped, base_length, runs)
    }
}

/// No NCBI counterpart (NCBI unpacks the whole sequence into one buffer): a stored nucleotide whose
/// BLASTNA letters its reader takes a range at a time (`blastna_into`), on any thread: its packed
/// bytes, held or in the file, its length, and its ambiguity runs, decoded once. The `-ungapped`
/// re-evaluation reads a database's sequence and a packed subject (`PackedNucleotide`) this way.
pub(crate) struct XStoredLetters<'a> {
    packed: XPacked<'a>,
    length: usize,
    runs: std::borrow::Cow<'a, [AmbiguityRun]>,
    /// Whether the runs are in order (`runs_in_order`) and no offset is negative as NCBI's `Int4`:
    /// then a run writes only its own bases, and the runs over a range are found by binary search.
    ordered: bool,
}

impl<'a> XStoredLetters<'a> {
    fn new(packed: XPacked<'a>, length: usize, runs: std::borrow::Cow<'a, [AmbiguityRun]>) -> Self {
        let last = runs.last().map_or(0, |run| run.offset);
        let ordered = i32::try_from(last).is_ok() && runs_in_order(&runs);
        Self {
            packed,
            length,
            runs,
            ordered,
        }
    }

    /// A sequence of `length` bases held as `packed` (four bases per byte from the high bits) with
    /// its ambiguity `runs` in stored order.
    pub(crate) fn held(packed: &'a [u8], length: usize, runs: &'a [AmbiguityRun]) -> Self {
        Self::new(XPacked::Held(packed), length, runs.into())
    }

    /// The number of bases.
    pub(crate) fn length(&self) -> usize {
        self.length
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1707
    /// The letters of the bases `[from, to)` (`to` at most the length) of NCBI's fetch of the whole
    /// sequence in BLASTNA into `letters`, one byte each and every one written: the runs are those
    /// of the whole sequence with its region tests (`x_overlay_runs_in_ranges` without slices), so
    /// the bytes are the whole decode's (`SequenceBlock::nucleotide_blastna`) without its
    /// sentinels, and no fence stands beside them. It fails only where a read of the file does.
    /// Of runs in order only those over the range are walked (a reader of many short ranges would
    /// walk all of them for each).
    pub(crate) fn blastna_into(
        &self,
        from: usize,
        to: usize,
        letters: &mut [u8],
    ) -> Result<(), SeqDbError> {
        assert!(from <= to && to <= self.length && letters.len() == to - from);
        if from == to {
            return Ok(());
        }
        let (length, mut runs, ranges) = (self.length, &*self.runs, [(from, to)]);
        if self.ordered {
            let end = |run: &AmbiguityRun| run.offset as usize + run.length as usize;
            runs = &runs[runs.partition_point(|run| end(run) <= from)..];
            runs = &runs[..runs.partition_point(|run| (run.offset as usize) < to)];
        }
        let place = |at: usize| at - from;
        match self.packed {
            XPacked::InFile(packed) => {
                x_blastna_from_file(packed, length, runs, &ranges, letters, place, false)?;
            }
            XPacked::Held(packed) => {
                x_blastna_by_byte(packed, length, runs, &ranges, letters, place, false);
            }
        }
        Ok(())
    }
}

/// No NCBI counterpart (NCBI's partial fetch allocates the whole length and leaves it unwritten
/// outside the slices): the parts of a sequence that a decode in ranges holds
/// (`SequenceBlock::x_nucleotide_blastna_ranges`), one after another: sorted, disjoint and not
/// touching, each of one base or more.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BasePieces {
    /// The bases `[from, to)` of each piece and the place of its first base in the buffer.
    pieces: Vec<(usize, usize, usize)>,
}

impl BasePieces {
    /// The pieces of a sequence of `length` bases that hold every base of `parts` (`[from, to)`,
    /// in any order, cut at the sequence's end).
    pub fn new(mut parts: Vec<(usize, usize)>, length: usize) -> Self {
        parts.sort_unstable_by_key(|part| part.0);
        let mut pieces: Vec<(usize, usize, usize)> = Vec::new();
        for (from, to) in parts {
            let to = to.min(length);
            if from >= to {
                continue;
            }
            match pieces.last_mut() {
                Some(last) if from <= last.1 => last.1 = last.1.max(to),
                last => {
                    let at = last.map_or(0, |last| last.2 + (last.1 - last.0));
                    pieces.push((from, to, at));
                }
            }
        }
        Self { pieces }
    }

    /// The pieces that hold each of `spans` (`[from, to)`, in any order) and `pad` bases on both
    /// sides of it, within a sequence of `length` bases: the runs of the blocks of 128 bases that
    /// these have a base in. The spans are marked in a map of one bit a block, not listed and sorted:
    /// one thread makes the pieces for every query batch, and of a long sequence there can be
    /// thousands of spans. Two pieces are a block apart at least, so the tables of the finished
    /// pieces take no more than the bases that they leave out.
    pub fn around(
        spans: impl IntoIterator<Item = (usize, usize)>,
        pad: usize,
        length: usize,
    ) -> Self {
        const BLOCK: usize = 128;
        /// The first block from `at` on that is marked in `held` (`marked`) or is not; the end of
        /// the map where there is none.
        fn next(held: &[u64], at: usize, marked: bool) -> usize {
            let mut from = !0u64 << (at % 64);
            for (word, &bits) in held.iter().enumerate().skip(at / 64) {
                let found = (if marked { bits } else { !bits }) & from;
                if found != 0 {
                    return word * 64 + found.trailing_zeros() as usize;
                }
                from = !0;
            }
            held.len() * 64
        }
        let mut held = vec![0u64; length.div_ceil(64 * BLOCK)];
        for (from, to) in spans {
            let (from, to) = (from.saturating_sub(pad), (to + pad).min(length));
            if from >= to {
                continue;
            }
            let (first, last) = (from / BLOCK, (to - 1) / BLOCK);
            let (low, high) = (!0u64 << (first % 64), !0u64 >> (63 - last % 64));
            if first / 64 == last / 64 {
                held[first / 64] |= low & high;
            } else {
                held[first / 64] |= low;
                held[first / 64 + 1..last / 64].fill(!0);
                held[last / 64] |= high;
            }
        }
        let mut before = 0;
        let count = held.iter().map(|&bits| {
            let starts = bits & !(bits << 1 | before);
            before = bits >> 63;
            starts.count_ones() as usize
        });
        let mut pieces = Vec::with_capacity(count.sum());
        let (mut block, mut place) = (next(&held, 0, true), 0);
        while block < held.len() * 64 {
            let end = next(&held, block, false);
            let (from, to) = (block * BLOCK, (end * BLOCK).min(length));
            pieces.push((from, to, place));
            place += to - from;
            block = next(&held, end, true);
        }
        Self { pieces }
    }

    /// The pieces that have a letter at the places `[from, to)` of the buffer: the bases
    /// `[from, to)` of each and the place of its first one, in order.
    pub fn at_places(
        &self,
        from: usize,
        to: usize,
    ) -> impl Iterator<Item = (usize, usize, usize)> + '_ {
        let first = self
            .pieces
            .partition_point(|piece| piece.2 + (piece.1 - piece.0) <= from);
        let pieces = self.pieces[first..].iter().copied();
        pieces.take_while(move |piece| piece.2 < to)
    }

    /// The bases `[from, to)` of each piece, in order.
    pub fn iter(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.pieces.iter().map(|&(from, to, _)| (from, to))
    }

    /// The whole of a sequence of `length` bases.
    #[cfg(test)]
    pub fn whole(length: usize) -> Self {
        Self::new(vec![(0, length)], length)
    }

    /// The number of bases that the pieces hold.
    pub fn bases(&self) -> usize {
        self.pieces
            .last()
            .map_or(0, |last| last.2 + (last.1 - last.0))
    }

    /// The place in the buffer of base `at`, which a piece holds.
    pub fn place(&self, at: usize) -> usize {
        let piece = self.pieces[self.pieces.partition_point(|piece| piece.1 <= at)];
        debug_assert!(piece.0 <= at);
        at - piece.0 + piece.2
    }

    /// The number of the piece that holds the bases `[from, to)`; `None` where no piece holds them
    /// all. An empty range is held by the piece that it lies in or at an end of (an alignment of no
    /// letters at the sequence's end).
    pub fn piece_with(&self, from: usize, to: usize) -> Option<usize> {
        let piece = self.pieces.partition_point(|piece| piece.1 < to);
        (self.pieces.get(piece)?.0 <= from).then_some(piece)
    }

    /// Whether the piece `piece` holds the bases `[from, to)`.
    #[inline]
    pub fn covers(&self, piece: usize, from: usize, to: usize) -> bool {
        let (first, end, _) = self.pieces[piece];
        first <= from && to <= end
    }

    /// The letters of the piece `piece` in `buffer`, and the base of its first letter.
    #[inline]
    pub fn letters<'b>(&self, buffer: &'b [u8], piece: usize) -> (&'b [u8], usize) {
        let (first, end, at) = self.pieces[piece];
        (&buffer[at..at + (end - first)], first)
    }
}

/// The packed bytes `[from, to)` that a decode of the bases of `ranges` (sorted, disjoint,
/// non-empty) reads from the file, in pieces of at most `piece` bytes, each with the ranges that
/// have bases in it: a piece starts at the first byte still needed and ends at the last one needed
/// within `piece` of it. The pieces are disjoint, and two starts are `piece` bytes or more apart.
fn x_packed_pieces(
    mut ranges: &[(usize, usize)],
    piece: usize,
) -> impl Iterator<Item = (usize, usize, &[(usize, usize)])> {
    let mut read = 0usize;
    std::iter::from_fn(move || {
        let from = read.max(ranges.first()?.0 / 4);
        let limit = from + piece;
        // At least the first range; all of them but the last end within `piece`.
        let held = &ranges[..ranges.partition_point(|range| range.0 / 4 < limit)];
        let end = held[held.len() - 1].1.div_ceil(4);
        read = end.min(limit);
        ranges = &ranges[held.len() - usize::from(end > limit)..];
        Some((from, read, held))
    })
}

/// A run of one ambiguity code in a nucleotide sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AmbiguityRun {
    /// Offset of the first base of the run.
    pub offset: u32,
    /// Number of bases.
    pub length: u32,
    /// The ambiguity code (NCBI4na, 0-15).
    pub ncbi4na: u8,
}

impl AmbiguityRun {
    /// Whether `runs` hold the NCBI4na code 0, the only one whose IUPAC letter is the gap
    /// character `-` (`NCBI4NA_TO_IUPAC`): the letters read through runs hold no `-` otherwise.
    /// The one test of it, for a database's stored runs (`NucleotideAmbiguity::holds_gap_code`)
    /// and a packed subject's (`PackedNucleotide::holds_gap_code_in`).
    pub fn hold_gap_code(runs: &[Self]) -> bool {
        runs.iter().any(|run| run.ncbi4na & 0xF == 0)
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/data_loaders/blastdb/bdbloader.hpp:67
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
/// The bases of a slice of NCBI's data loader (`kSequenceSliceSize`; fixed slices, its default),
/// `loader_slices`.
const LOADER_SLICE: usize = 65_536;

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
/// The slices of NCBI's data loader, through which its formatters read a database nucleotide of
/// `length` bases whose ambiguity runs are `runs` (in stored order, as `decode_ambiguity_runs`
/// gives them): `LOADER_SLICE` bases each from the start, the last one cut at the end, each
/// rebuilt as its own region (`x_overlay_runs_in_ranges`). `None` where those letters are the
/// whole sequence's: a sequence of at most `LOADER_SLICE` bases (one region, the whole
/// sequence) or whose runs' offsets do not decrease (`na8_runs_descend` false; makeblastdb
/// writes them so). Every reader of the letters that LOSAT's reports show takes the slices from
/// here (`Volume::loader_iupac_range_with`, `PackedNucleotide::loader`).
pub fn loader_slices(length: usize, runs: &[AmbiguityRun]) -> Option<Vec<(usize, usize)>> {
    x_loader_sliced(length, || na8_runs_descend(runs)).then(|| x_loader_slices_in(0, length))
}

/// Whether the slices of NCBI's data loader of a sequence of `length` bases can give other letters
/// than the whole sequence's (`loader_slices`), where `descend` tells whether its runs' offsets
/// decrease (`na8_runs_descend`), asked only of a sequence of more than one slice (a shorter one
/// skips the scan of its runs).
fn x_loader_sliced(length: usize, descend: impl FnOnce() -> bool) -> bool {
    length > LOADER_SLICE && descend()
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
/// The end of the last slice of NCBI's data loader (`loader_slices`) that holds the bases before
/// `to` (`0 < to <= length`) of a sequence of `length` bases: the end of the region that its
/// rebuild of the slices reads the ambiguity data to (`AmbiguityReach::reads_past`; a sequence of
/// at most `LOADER_SLICE` bases is one region, its own).
pub fn loader_end(length: usize, to: usize) -> usize {
    to.div_ceil(LOADER_SLICE)
        .saturating_mul(LOADER_SLICE)
        .min(length)
}

/// The slices of NCBI's data loader (`loader_slices`) from base `first` (a slice's start) to the
/// base `end` (a slice's end, or the sequence's).
fn x_loader_slices_in(first: usize, end: usize) -> Vec<(usize, usize)> {
    (first..end)
        .step_by(LOADER_SLICE)
        .map(|start| (start, (start + LOADER_SLICE).min(end)))
        .collect()
}

/// The error of a read of the letters `[from, to)` of sequence `named` of `length` bases outside
/// it.
fn x_check_letters(named: u32, from: usize, to: usize, length: usize) -> Result<(), SeqDbError> {
    if from > to || to > length {
        return Err(SeqDbError::Range(format!(
            "letters {from}..{to} are outside sequence {named}, which has {length}"
        )));
    }
    Ok(())
}

/// The length of one nucleotide sequence and its ambiguity runs, read once by
/// [`Volume::nucleotide_ambiguity`] for any number of range reads
/// ([`Volume::nucleotide_iupac_range_with`]).
#[derive(Debug, Clone)]
pub struct NucleotideAmbiguity {
    length: usize,
    /// Offset in the sequence file of the first packed byte.
    packed_start: u64,
    /// The runs in stored order: a later run overwrites an earlier one.
    runs: Vec<AmbiguityRun>,
    /// Whether the runs are in increasing order of offset and do not overlap, as NCBI writes
    /// them: then the runs that overlap a range are found by binary search. Otherwise every run
    /// is applied in stored order.
    ordered: bool,
    /// Whether some run starts before an earlier one (`na8_runs_descend`): only then can a
    /// region's rebuild leave out a run (`Volume::loader_iupac_range_with`).
    descend: bool,
    /// Where `Na8`'s rebuild reads past ambiguity data shorter than their count, when the
    /// rebuild of the region read (the whole sequence, or up to the end of a range) does
    /// (`x_decode_ambiguity_runs`; `runs` are then every entry the data hold): the readers of
    /// that region fail (`Volume::nucleotide_iupac_range_with`), those of NCBI's data loader where
    /// their slices read past them (`Volume::loader_iupac_range_with`).
    reach: Option<AmbiguityReach>,
}

impl NucleotideAmbiguity {
    /// The ambiguity of a sequence without letters, which nothing reads (`seqmasks_io`'s record of
    /// a sequence that NCBI's `GetBioseq` gives no Bioseq for).
    pub(crate) fn none() -> Self {
        Self::new(0, 0, Vec::new(), None)
    }

    fn new(
        length: usize,
        packed_start: u64,
        runs: Vec<AmbiguityRun>,
        reach: Option<AmbiguityReach>,
    ) -> Self {
        let ordered = runs_in_order(&runs);
        let descend = !ordered && na8_runs_descend(&runs);
        Self {
            length,
            packed_start,
            runs,
            ordered,
            descend,
            reach,
        }
    }

    /// The length of the sequence in bases.
    pub fn length(&self) -> usize {
        self.length
    }

    /// Whether a run holds the NCBI4na code 0, the only one whose IUPAC letter is the gap
    /// character `-` (`NCBI4NA_TO_IUPAC`): the letters that the readers give of the sequence
    /// hold no `-` otherwise.
    pub fn holds_gap_code(&self) -> bool {
        AmbiguityRun::hold_gap_code(&self.runs)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
    /// The bases that NCBI's data loader reads without reading past ambiguity data shorter than
    /// their count: the end of its slices (`loader_end`) before the first that reads past them
    /// (`AmbiguityReach::reads_past`; `Volume::loader_read_check`), the whole sequence where none
    /// does.
    pub fn loader_readable(&self) -> usize {
        match self.reach {
            Some(reach) if reach.reads_past(self.length) => (1..)
                .map(|slices: usize| slices * LOADER_SLICE)
                .take_while(|&end| end < self.length && !reach.reads_past(end))
                .last()
                .unwrap_or(0),
            _ => self.length,
        }
    }

    /// Writes the IUPAC letters of the runs that overlap `[from, to)` into `letters`, which
    /// holds the bases of that range.
    fn overlay(&self, from: usize, to: usize, letters: &mut [u8]) {
        overlay_ambiguity_runs(&self.runs, self.ordered, from, to, letters);
    }

    /// The bases `[first, end)` of the slices of NCBI's data loader (`LOADER_SLICE` bases from
    /// the sequence's start, the last one cut at its end) that hold the bases `[from, to)`
    /// (`from < to`, inside the sequence).
    fn loader_span(&self, from: usize, to: usize) -> (usize, usize) {
        let first = from / LOADER_SLICE * LOADER_SLICE;
        (first, loader_end(self.length, to))
    }

    /// Writes the IUPAC letters of the runs into `letters`, which holds the bases `[first, end)`
    /// of `loader_span`, as NCBI's rebuild of each slice as its own region writes them
    /// (`x_overlay_runs_in_ranges`).
    fn loader_overlay(&self, first: usize, end: usize, letters: &mut [u8]) {
        let slices = x_loader_slices_in(first, end);
        let (place, end) = (|at: usize| at - first, first + letters.len());
        let letter = &NCBI4NA_TO_IUPAC;
        x_overlay_runs_in_ranges(&self.runs, &slices, letters, place, end, letter, true);
    }
}

/// Whether `runs` are in increasing order of offset and do not overlap, as NCBI writes them.
fn runs_in_order(runs: &[AmbiguityRun]) -> bool {
    runs.windows(2).all(|pair| {
        u64::from(pair[0].offset) + u64::from(pair[0].length) <= u64::from(pair[1].offset)
    })
}

/// Writes the IUPAC letters of `runs` over `letters` (the bases `[from, to)`), a later run over
/// an earlier one. With `ordered` runs (increasing offsets, no overlap) only those from the
/// first run that ends after `from` to the first that starts at or after `to` are visited.
fn overlay_ambiguity_runs(
    runs: &[AmbiguityRun],
    ordered: bool,
    from: usize,
    to: usize,
    letters: &mut [u8],
) {
    let first = if ordered {
        runs.partition_point(|run| (run.offset as usize + run.length as usize) <= from)
    } else {
        0
    };
    for run in &runs[first..] {
        if ordered && run.offset as usize >= to {
            break;
        }
        let run_from = (run.offset as usize).max(from);
        let run_to = (run.offset as usize + run.length as usize).min(to);
        for at in run_from..run_to.max(run_from) {
            letters[at - from] = NCBI4NA_TO_IUPAC[usize::from(run.ncbi4na & 0xF)];
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-842
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1574-1589
// NCBI's loop over a region skips a run that ends at or before the region's start and stops at
// the first run that starts at or after its end; a skipped run starts before the end, so the loop
// of region `[begin, end)` writes run `j` exactly when the highest start of runs `0..=j` is below
// `end` and the run overlaps the region. One pass over the runs in stored order applies each to
// the ranges that pass that test (later runs overwrite earlier ones, as in each region's loop).
/// The ambiguity codes of `runs` (in stored order) over the bases of `ranges` (sorted, disjoint,
/// non-empty) in `seq` (which holds those bases), with NCBI's region tests: each range is its
/// own region when `slices` (the slices of NCBI's partial fetch, `GetAmbigPartialSeq`; the chunks
/// of its formatter's reads), the whole sequence otherwise (NCBI's whole fetch, kept in `ranges`).
/// When the runs' offsets do not decrease (`na8_runs_descend` false; makeblastdb writes them so),
/// the highest start is the run's own and both give the same bytes. A run writes
/// `letter[ncbi4na & 0xF]`: `X_NCBI4NA` (its code) for `na8_slice_codes`, `NCBINA8_TO_BLASTNA8`
/// (its BLASTNA letter) for `x_blastna_by_byte` and `x_blastna_from_file`.
/// `seq` holds the bases of each range together, base `at` of the sequence at `place(at)`;
/// `region_end` is the end of the bases it may hold: the sequence's length, which the
/// whole-sequence test needs, or for slices at least the last range's end.
fn x_overlay_runs_in_ranges(
    runs: &[AmbiguityRun],
    ranges: &[(usize, usize)],
    seq: &mut [u8],
    place: impl Fn(usize) -> usize,
    region_end: usize,
    letter: &[u8; 16],
    slices: bool,
) {
    let region_end = region_end as i64;
    let last_end = match ranges.last() {
        Some(&(_, to)) if slices => to as i64,
        _ => region_end,
    };
    let mut highest = i64::MIN;
    for run in runs {
        let position = i64::from(run.offset as i32);
        highest = highest.max(position);
        if highest >= last_end {
            break;
        }
        let row_end = position + i64::from(run.length);
        if row_end <= 0 {
            continue;
        }
        let run_from = position.max(0);
        let run_to = row_end.min(region_end) as usize;
        let past = (if slices {
            highest.max(run_from)
        } else {
            run_from
        }) as usize;
        let first = ranges.partition_point(|r| r.1 <= past);
        let letter = letter[usize::from(run.ncbi4na & 0xF)];
        for &(from, to) in &ranges[first..] {
            if from >= run_to {
                break;
            }
            let (from, to) = (from.max(run_from as usize), to.min(run_to));
            let at = place(from);
            seq[at..at + (to - from)].fill(letter);
        }
    }
}

/// Whether some run of `runs` (in stored order, as `decode_ambiguity_runs` gives them) starts
/// before an earlier one: only then can NCBI's rebuild of a region that ends before the
/// sequence does (a slice of its partial fetch, a chunk of its formatter's reads) leave out a
/// run that the whole sequence's rebuild writes there (`x_overlay_runs_in_ranges`). With
/// offsets that never decrease, every run after the first one that starts at or past a region's
/// end starts there too, so it writes no base of the region. No NCBI counterpart: the test
/// that tells LOSAT's readers of the whole sequence when its letters are a region's.
pub fn na8_runs_descend(runs: &[AmbiguityRun]) -> bool {
    runs.windows(2)
        .any(|pair| (pair[1].offset as i32) < (pair[0].offset as i32))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1565-1595
/// The NCBI4na codes of the bases `[from, to)` of a stored sequence (`packed`: four bases per
/// byte from the high bits, as `SequenceBlock::nucleotide_packed`; `runs`: its ambiguity runs in
/// stored order, as `decode_ambiguity_runs` gives them) as one slice of NCBI's partial fetch
/// (`GetAmbigPartialSeq`) reads them: each base `1 << p` from its two bits, then the runs with the
/// slice's own region tests (`x_overlay_runs_in_ranges`). One byte per base, `to - from` bytes.
pub fn na8_slice_codes(packed: &[u8], runs: &[AmbiguityRun], from: usize, to: usize) -> Vec<u8> {
    let mut codes: Vec<u8> = (from..to)
        .map(|position| 1 << ((packed[position >> 2] >> (6 - 2 * (position & 3))) & 3))
        .collect();
    if from < to {
        let place = |at: usize| at - from;
        x_overlay_runs_in_ranges(runs, &[(from, to)], &mut codes, place, to, &X_NCBI4NA, true);
    }
    codes
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:590-607
const NCBINA8_TO_BLASTNA8: [u8; 16] = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];

/// No NCBI counterpart: each NCBI4na code as itself (`x_overlay_runs_in_ranges`'s letters for
/// `na8_slice_codes`).
const X_NCBI4NA: [u8; 16] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];

/// The four bases of each stored 2-bit byte, from the high bits down, as the BLASTNA letters
/// NCBI's decode makes of them: `s_SeqDBMapNA2ToNA8` (cited above `nucleotide_blastna`) turns code
/// `p` into `1 << p`, `s_SeqDBMapNcbiNA8ToBlastNA8` that into `NCBINA8_TO_BLASTNA8[1 << p]` (which
/// is `p`: BLASTNA's A, C, G and T are 0 to 3).
const X_PACKED_TO_BLASTNA: [[u8; 4]; 256] = {
    let mut table = [[0u8; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut base = 0;
        while base < 4 {
            table[byte][base] = NCBINA8_TO_BLASTNA8[1 << ((byte >> (6 - 2 * base)) & 3)];
            base += 1;
        }
        byte += 1;
    }
    table
};

/// The BLASTNA letters of the bases `from .. to` of a stored sequence (`packed`: four bases per
/// byte, from the high bits down) into `letters` (one byte per base, `to - from` of them): the
/// letters of each stored byte whose four bases are all in the range at once, the bases of a byte
/// the range cuts one by one.
fn x_blastna_bases(packed: &[u8], from: usize, to: usize, letters: &mut [u8]) {
    let head_end = from.next_multiple_of(4).min(to);
    for at in from..head_end {
        letters[at - from] = X_PACKED_TO_BLASTNA[usize::from(packed[at >> 2])][at & 3];
    }
    let body_end = head_end + (to - head_end) / 4 * 4;
    let bytes = &packed[head_end >> 2..body_end >> 2];
    let body = &mut letters[head_end - from..body_end - from];
    for (bases, &byte) in body.chunks_exact_mut(4).zip(bytes) {
        bases.copy_from_slice(&X_PACKED_TO_BLASTNA[usize::from(byte)]);
    }
    for at in body_end..to {
        letters[at - from] = X_PACKED_TO_BLASTNA[usize::from(packed[at >> 2])][at & 3];
    }
}

/// The BLASTNA letters of the bases of `ranges` (sorted, disjoint, non-empty) of a stored sequence
/// of `length` bases in `seq` (`x_overlay_runs_in_ranges`: base `at` at `place(at)`) with its
/// ambiguity `runs` in stored order: the bases four per stored byte (`x_blastna_bases`), then each
/// run's BLASTNA letter over the ranges it overlaps (`x_overlay_runs_in_ranges`). NCBI writes the
/// bases' NCBI8na values and the runs' NCBI4na codes and then maps each byte with
/// `NCBINA8_TO_BLASTNA8`: that map is per byte, so mapping each letter where it is written gives
/// the same byte.
fn x_blastna_by_byte(
    packed: &[u8],
    length: usize,
    runs: &[AmbiguityRun],
    ranges: &[(usize, usize)],
    seq: &mut [u8],
    place: impl Fn(usize) -> usize,
    slices: bool,
) {
    for &(from, to) in ranges {
        let at = place(from);
        x_blastna_bases(packed, from, to, &mut seq[at..at + (to - from)]);
    }
    let letter = &NCBINA8_TO_BLASTNA8;
    x_overlay_runs_in_ranges(runs, ranges, seq, place, length, letter, slices);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1574-1589
/// `x_blastna_by_byte` with the packed bytes read from the file (`x_packed_pieces`). A byte that a
/// piece or a range cuts gives each of its bases to the range that holds it. `inline(never)`: its
/// buffer is not part of the frames of the decodes of letters held in memory.
#[inline(never)]
fn x_blastna_from_file(
    packed: XPackedInFile<'_>,
    length: usize,
    runs: &[AmbiguityRun],
    ranges: &[(usize, usize)],
    seq: &mut [u8],
    place: impl Fn(usize) -> usize,
    slices: bool,
) -> Result<(), SeqDbError> {
    // On the stack: a heap buffer of this size makes glibc merge its small free blocks
    // (`malloc_consolidate`).
    let mut buffer = [std::mem::MaybeUninit::<u8>::uninit(); X_PIECE];
    let mut set = 0;
    for (from, to, held) in x_packed_pieces(ranges, X_PIECE) {
        debug_assert!(to <= packed.stored);
        // Only what the reads fill is set first, once: most runs of HSPs are short.
        if set < to - from {
            buffer[set..to - from].fill(std::mem::MaybeUninit::new(0));
            set = to - from;
        }
        let bytes = &mut buffer[..to - from];
        // SAFETY: the first `set` bytes of `buffer` are written, `bytes` are among them, and
        // `MaybeUninit<u8>` has the layout of `u8`.
        let bytes = unsafe { &mut *(bytes as *mut [std::mem::MaybeUninit<u8>] as *mut [u8]) };
        packed
            .file
            .read_exact_at(bytes, packed.start + from as u64)?;
        let (first, end) = (from * 4, to * 4);
        for range in held {
            let (from, to) = (range.0.max(first), range.1.min(end));
            let at = place(from);
            let letters = &mut seq[at..at + (to - from)];
            x_blastna_bases(bytes, from - first, to - first, letters);
        }
    }
    let letter = &NCBINA8_TO_BLASTNA8;
    x_overlay_runs_in_ranges(runs, ranges, seq, place, length, letter, slices);
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1707
/// The BLASTNA letters of a whole nucleotide of `base_length` bases with its ambiguity `runs`,
/// between sentinel bytes (`SequenceBlock::nucleotide_blastna`), with `mapped` in a buffer taken
/// from or sized by `utils::x_mapped::X_BYTES.reserve` (mapped from 1 MiB on, given back with
/// `X_BYTES.give`). It fails only where a read of the file does.
fn x_nucleotide_blastna_of(
    packed: XPacked<'_>,
    mapped: bool,
    base_length: usize,
    runs: &[AmbiguityRun],
) -> Result<Vec<u8>, SeqDbError> {
    let mut buffer = if mapped {
        let mut buffer = Vec::new();
        crate::utils::x_mapped::X_BYTES.reserve(&mut buffer, base_length + 2);
        buffer.resize(base_length + 2, 0u8);
        buffer
    } else {
        vec![0u8; base_length + 2]
    };
    let seq = &mut buffer[1..=base_length];
    match packed {
        XPacked::InFile(packed) => {
            let whole = [(0, base_length)];
            x_blastna_from_file(packed, base_length, runs, &whole, seq, |at| at, false)?;
        }
        XPacked::Held(packed) => {
            let whole = [(0, base_length)];
            x_blastna_by_byte(packed, base_length, runs, &whole, seq, |at| at, false);
        }
    }
    buffer[0] = BLASTNA_SENTINEL;
    buffer[base_length + 1] = BLASTNA_SENTINEL;
    Ok(buffer)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:455-471
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:804-832
/// `s_SeqDBMapNA2ToNA8` and `s_SeqDBRebuildDNA_NA8` over the whole sequence: each base's NCBI8na
/// value `1 << p` from its two bits, then the ambiguity `runs` in stored order (a run that ends
/// before the sequence is skipped, the first that starts at or after its end stops the loop) write
/// their NCBI4na codes (`seq` holds one byte per base).
fn ncbi4na_by_base(packed: &[u8], runs: &[AmbiguityRun], seq: &mut [u8]) {
    for (position, base) in seq.iter_mut().enumerate() {
        let code = (packed[position >> 2] >> (6 - 2 * (position & 3))) & 3;
        *base = 1 << code;
    }
    let region_end = seq.len() as i64;
    for run in runs {
        let mut position = i64::from(run.offset as i32);
        let row_len = i64::from(run.length);
        if position + row_len <= 0 {
            continue;
        }
        if position >= region_end {
            break;
        }
        for _ in 0..row_len {
            if position >= 0 && position < region_end {
                seq[position as usize] = run.ncbi4na;
            }
            position += 1;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1716-1771
// The ambiguity words are read whole (a last partial word is not read, as
// `SequenceBlock::ambiguity_runs`), and a count that passes their end is an error where NCBI
// reads past its vector. A sequence of no base gives no base before its ambiguity data are read.
/// `SeqDB_UnpackAmbiguities`: the bases of a stored nucleotide (`packed`: four bases per byte,
/// the last byte holding the count of its bases; `ambig`: the stored ambiguity data) as NCBI4na
/// codes, one byte per base. The error is the message of a malformed sequence.
pub(crate) fn unpack_ambiguities(packed: &[u8], ambig: &[u8]) -> Result<Vec<u8>, &'static str> {
    let Some(&last) = packed.last() else {
        return Err("Error: packed sequence data is not valid.");
    };
    let base_length = (packed.len() - 1) * 4 + usize::from(last & 3);
    if base_length == 0 {
        return Ok(Vec::new());
    }
    let words: Vec<u32> = ambig
        .chunks_exact(4)
        .map(|word| u32::from_be_bytes([word[0], word[1], word[2], word[3]]))
        .collect();
    let runs = decode_ambiguity_runs(&words, RebuildDna::Na8, base_length, base_length as u64)?;
    let mut na8 = vec![0u8; base_length];
    ncbi4na_by_base(packed, &runs, &mut na8);
    Ok(na8)
}

/// `NCBI4NA_TO_IUPACNA` (c++/src/algo/blast/core/blast_encoding.c:80-83).
const NCBI4NA_TO_IUPAC: [u8; 16] = *b"-ACMGRSVTWYHKDBN";

/// The four bases of each stored 2-bit byte as two NCBI4na bytes, two bases a byte from the high
/// bits (`s_SeqDBMapNA2ToNA4Setup`: A 1, C 2, G 4, T 8).
const PACKED_TO_NCBI4NA: [[u8; 2]; 256] = {
    const NCBI4NA: [u8; 4] = [1, 2, 4, 8];
    let mut table = [[0u8; 2]; 256];
    let mut byte = 0;
    while byte < 256 {
        let [b0, b1, b2, b3] = [
            NCBI4NA[(byte >> 6) & 3],
            NCBI4NA[(byte >> 4) & 3],
            NCBI4NA[(byte >> 2) & 3],
            NCBI4NA[byte & 3],
        ];
        table[byte] = [(b0 << 4) | b1, (b2 << 4) | b3];
        byte += 1;
    }
    table
};

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:728-786
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-844
/// Calls `set(position, ncbi4na)` for each base of the ambiguity runs `runs` (in stored order)
/// inside a sequence of `length` bases, as NCBI's rebuilds of the 4-bit (`s_SeqDBRebuildDNA_NA4`,
/// [`SequenceBlock::nucleotide_seq_data`]) and 8-bit letters (`s_SeqDBRebuildDNA_NA8`,
/// [`SequenceBlock::nucleotide_iupac`]) place them: the bases of a run outside it are skipped, and
/// the runs after one that starts at or past its end are not read.
fn for_each_ambiguous_base(runs: &[AmbiguityRun], length: usize, mut set: impl FnMut(usize, u8)) {
    let region_end = length as i64;
    for run in runs {
        let mut position = i64::from(run.offset as i32);
        let row_len = i64::from(run.length);
        if position + row_len <= 0 {
            continue;
        }
        if position >= region_end {
            break;
        }
        for _ in 0..row_len {
            if position >= 0 && position < region_end {
                set(position as usize, run.ncbi4na & 0xF);
            }
            position += 1;
        }
    }
}

/// The four bases of each stored 2-bit byte, from the high bits down, as IUPAC letters.
const PACKED_TO_IUPAC: [[u8; 4]; 256] = {
    let mut table = [[0u8; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut base = 0;
        while base < 4 {
            table[byte][base] = b"ACGT"[(byte >> (6 - 2 * base)) & 3];
            base += 1;
        }
        byte += 1;
    }
    table
};

/// Sentinel byte NCBI puts before and after a BLASTNA sequence.
pub const BLASTNA_SENTINEL: u8 = 15;

/// EXPERIMENT (LOSAT_X_BNTBRANGE): NCBI's `FENCE_SENTRY` (seqdbgeneral.hpp:1229, blast_util.h:364),
/// the byte around each range of a partly decoded sequence (`x_nucleotide_blastna_ranges`).
pub const FENCE_SENTRY: u8 = 201;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:728-786
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-832
/// NCBI's two rebuilds of a nucleotide's letters from its ambiguity data, which read a different
/// number of the data's entries (`decode_ambiguity_runs`, the one reader of the data).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RebuildDna {
    /// `s_SeqDBRebuildDNA_NA4`, the NCBI4na `Seq-data` of `GetBioseq` (blastdbcmd's FASTA,
    /// blastdbcheck, and the `-infmt blastdb` readers of windowmasker, dustmasker and
    /// makembindex): every entry of the count, each written into the sequence's buffer of
    /// `(length + 1) / 2` bytes, without a test of its offset.
    Na4,
    /// `s_SeqDBRebuildDNA_NA8` (`GetAmbigSeq`, `GetAmbigPartialSeq`, `SeqDB_UnpackAmbiguities`:
    /// the searches, the formatter, blastdbcmd's `%s` and `%h`, makeblastdb's `-hash_index`): the
    /// entries up to the first one that starts at or past the end of its region, where its loop
    /// stops; the bases of a run outside the region are not written.
    Na8,
}

/// The text of the error of ambiguity data that NCBI's rebuild reads past (`decode_ambiguity_runs`).
const AMBIGUITY_OVERRUN: &str = "the ambiguity data are shorter than their count";

/// The error `message` of the ambiguity data of nucleotide `named` (its OID in the database) of
/// the sequence file `path` (`Volume::nucleotide_ambiguity`).
fn x_sequence_format_error(path: &Path, named: u32, message: &str) -> SeqDbError {
    SeqDbError::Format {
        path: path.to_path_buf(),
        message: format!("sequence {named}: {message}"),
    }
}

/// Where NCBI's `Na8` rebuild of a sequence whose ambiguity data are shorter than their count
/// reads past the data (`x_decode_ambiguity_runs`): the rebuild of a region that ends at `end`
/// reads past them unless some entry of the data starts at or past `end`, where its loop stops
/// (`reads_past`). `R`, one past the greatest offset of the entries the data hold (the region
/// ends from `R` on read past them; every region does where the data hold no entry); `R` is at
/// most the sequence's length, so a fetch of the whole sequence always reads past them. No NCBI
/// counterpart: NCBI reads past its vector; LOSAT refuses each read that does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AmbiguityReach(i64);

impl AmbiguityReach {
    /// Whether NCBI's rebuild of a region that ends at base `end` reads past the ambiguity data
    /// (a region of no base reads nothing).
    pub fn reads_past(self, end: usize) -> bool {
        end > 0 && end as i64 >= self.0
    }
}

/// Whether every nucleotide of a block has its ambiguity offset (`amb_offsets`) past its start and
/// not past the next one's (`seq_offsets`, one entry more): the starts then ascend, so one pass
/// checks both arrays of the blocks that are read with one read of their bytes.
fn contiguous_offsets(seq_offsets: &[u32], amb_offsets: &[u32]) -> bool {
    amb_offsets
        .iter()
        .zip(seq_offsets.windows(2))
        .all(|(&amb, pair)| pair[0] < amb && amb <= pair[1])
}

/// The bases of a stored nucleotide of `whole_bytes` whole bytes whose last byte is `last`: four
/// a whole byte and the count in the low two bits of the last byte.
#[inline(always)]
fn stored_bases_of(whole_bytes: u64, last: u8) -> u64 {
    whole_bytes * 4 + u64::from(last & 3)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:310-322
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1833-1838
// Of a sequence of no byte NCBI's whole bytes are -1 and it reads the count from the byte before
// the sequence: its length is negative (`ncbi_nucleotide_length`).
/// The bases of a nucleotide of `stored` packed bytes whose last one is `last` (`stored_bases_of`
/// its whole bytes and last byte), 0 where it holds no byte (`last` `None`). Where it places
/// ambiguity entries (`ambiguity_entry`) a length of 0 is NCBI's negative one: no offset lies
/// inside the sequence, each is NCBI's `Int4`.
#[inline(always)]
fn stored_bases(stored: u64, last: Option<u8>) -> u64 {
    last.map_or(0, |last| stored_bases_of(stored - 1, last))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:728-786
/// The ambiguity entry of `words` at word `index` (`index + 1` and `index + 2` must be in
/// `words` in the new format) of a sequence of `length` bases: its NCBI4na code, its number of
/// bases and its offset. The offset is the stored one (an unsigned 32-bit word) where it lies
/// inside the sequence (below `length`), NCBI's signed `Int4` elsewhere (decision D-LS-AMB of
/// line RG-D2, Owner-delegated 2026-11-30): NCBI reads every offset as `Int4`, so a run at base
/// 2^31 or later of a sequence of 2^31 bases or more, which NCBI cannot search, is read where it
/// is stored. Every offset of a shorter sequence that lies inside it is below 2^31, where the
/// two readings are equal; a `length` of 0 (no offset inside) reads every offset as `Int4`,
/// which is how `x_decode_ambiguity_runs` places those of a sequence of 2^31 bases or fewer.
/// Inlined, so that a constant `length` folds the comparison out of the caller's loop.
#[inline(always)]
fn ambiguity_entry(words: &[u32], index: usize, new_format: bool, length: u64) -> (u8, i64, i64) {
    let word = words[index];
    let ncbi4na = ((word >> 28) & 0xF) as u8;
    let (bases, offset) = if new_format {
        (((word >> 16) & 0xFFF) + 1, words[index + 1])
    } else {
        (((word >> 24) & 0xF) + 1, word & 0x00FF_FFFF)
    };
    let position = if u64::from(offset) < length {
        i64::from(offset)
    } else {
        i64::from(offset as i32)
    };
    (ncbi4na, i64::from(bases), position)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:642-713
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:728-786
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-832
/// The ambiguity runs that NCBI's `rebuild` writes over the bases `[0, end)` of one sequence
/// from its ambiguity words (`SequenceBlock::ambiguity_runs`), in stored order, each cut to the
/// bases it writes there: `end` is the sequence's length, or for `Na8` the end of the region
/// rebuilt (the last of its slices). Every reader of the runs applies them over that range the
/// same way, a later run over an earlier one. The entries are read as NCBI's loop reads them:
/// `Na8` reads up to the first that starts at or past `end` (its `break`) and skips one that ends
/// at or before 0; `Na4` reads every entry of the count, and the error is NCBI's write outside its
/// buffer (an entry whose bases leave the `(end + 1) / 2` bytes; an offset of -1 writes from the
/// second base, as NCBI's half of a signed offset rounds to 0). Both read nothing of a sequence
/// of no base (NCBI rebuilds none). An entry to read past the data is NCBI's read past its
/// vector (`x_decode_ambiguity_runs`). The offsets are widened to 64 bits (`Int4` sums in NCBI);
/// `length` is the sequence's stored length in bases, which places each entry's offset
/// (`ambiguity_entry`). The error is its message.
fn decode_ambiguity_runs(
    words: &[u32],
    rebuild: RebuildDna,
    end: usize,
    length: u64,
) -> Result<Vec<AmbiguityRun>, &'static str> {
    match x_decode_ambiguity_runs(words, rebuild, end, length)? {
        (runs, None) => Ok(runs),
        (_, Some(_)) => Err(AMBIGUITY_OVERRUN),
    }
}

/// `decode_ambiguity_runs` with the read past the data of `Na8` (NCBI's read past its vector,
/// `AMBIGUITY_OVERRUN`) given as the runs of every entry the data hold (all start before `end`)
/// and where a rebuild reads past them (`AmbiguityReach`), for the readers of NCBI's slices,
/// which read the data up to their own end. `Na4`'s read past them is the error. The placement
/// of the offsets (`ambiguity_entry`, D-LS-AMB) is chosen here once per sequence, not per entry:
/// every offset that lies inside a sequence of 2^31 bases or fewer is below 2^31, where the
/// stored and NCBI's `Int4` readings are equal, so its entries are read as `Int4` with no
/// comparison with `length` (NCBI's reading); only those of a longer sequence are compared with
/// its length (`x_decode_placed_ambiguity_runs`).
fn x_decode_ambiguity_runs(
    words: &[u32],
    rebuild: RebuildDna,
    end: usize,
    length: u64,
) -> Result<(Vec<AmbiguityRun>, Option<AmbiguityReach>), &'static str> {
    if length > 1 << 31 {
        x_decode_placed_ambiguity_runs::<true>(words, rebuild, end, length)
    } else {
        x_decode_placed_ambiguity_runs::<false>(words, rebuild, end, length)
    }
}

/// `x_decode_ambiguity_runs` of a sequence of `length` bases whose offsets are placed by
/// `ambiguity_entry` with that length where `LONG` (a sequence longer than 2^31 bases), with a
/// length of 0 (each offset NCBI's `Int4`) elsewhere. The two give the same runs for every
/// sequence of 2^31 bases or fewer; one source, two instances.
fn x_decode_placed_ambiguity_runs<const LONG: bool>(
    words: &[u32],
    rebuild: RebuildDna,
    end: usize,
    length: u64,
) -> Result<(Vec<AmbiguityRun>, Option<AmbiguityReach>), &'static str> {
    let length = if LONG { length } else { 0 };
    let mut runs = Vec::new();
    let Some(&first) = words.first() else {
        return Ok((runs, None));
    };
    if end == 0 {
        return Ok((runs, None));
    }
    let new_format = first & 0x8000_0000 != 0;
    let amb_num = (first & 0x7FFF_FFFF) as usize;
    let words_per_entry = if new_format { 2 } else { 1 };
    runs.reserve(amb_num.min(words.len()) / words_per_entry);
    let end = end as i64;
    let mut index = 1;
    // In the new format the loop above advances `i` by two per entry, so
    // there `amb_num` counts 32-bit words, not entries.
    while index < amb_num + 1 {
        if index + words_per_entry > words.len() {
            if rebuild == RebuildDna::Na4 {
                return Err(AMBIGUITY_OVERRUN);
            }
            // Every entry the data hold was read, each before `end` (no `break`): the region
            // ends that read past them are those past every offset.
            let reach = words[1..]
                .chunks_exact(words_per_entry)
                .map(|entry| ambiguity_entry(entry, 0, new_format, length).2)
                .max()
                .map_or(i64::MIN, |offset| offset + 1);
            return Ok((runs, Some(AmbiguityReach(reach))));
        }
        let (ncbi4na, bases, position) = ambiguity_entry(words, index, new_format, length);
        index += words_per_entry;
        let start = match rebuild {
            RebuildDna::Na8 => {
                if position + bases <= 0 {
                    continue;
                }
                if position >= end {
                    break;
                }
                position
            }
            RebuildDna::Na4 => {
                // NCBI's byte `position / 2` (rounded toward 0), from its high half for an even
                // offset, its low half for an odd one.
                let byte = position / 2;
                let start = 2 * byte + (position & 1);
                if byte < 0 || (start + bases - 1) / 2 >= (end + 1) / 2 {
                    return Err("an ambiguity entry writes outside NCBI's buffer of the sequence");
                }
                start
            }
        };
        // The half byte after the last base of an odd length (`Na4`) is no base.
        let (from, to) = (start.max(0), (start + bases).min(end));
        if from < to {
            runs.push(AmbiguityRun {
                offset: from as u32,
                length: (to - from) as u32,
                ncbi4na,
            });
        }
    }
    Ok((runs, None))
}

impl SequenceBlock {
    /// EXPERIMENT (LOSAT_X_BNMAPPED): gives the block's bytes to `utils::x_mapped::X_BYTES` (a
    /// buffer of `File::x_read_range_mapped` of 1 MiB or more; smaller ones are dropped). No NCBI
    /// counterpart: only where the bytes go.
    pub fn x_recycle(mut self) {
        self.x_give_back();
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): gives the buffer of a block of
    /// `x_read_block_into` back for the worker's next block: into `kept` below 1 MiB, else to
    /// `utils::x_mapped::X_BYTES` (`x_mapped::X_BYTES.x_keep`). No NCBI counterpart: only where
    /// the bytes are kept.
    pub fn x_into_kept(self, kept: &mut Vec<u8>) {
        crate::utils::x_mapped::X_BYTES.x_keep(kept, self.data);
    }

    /// No NCBI counterpart (only where the bytes are kept): the residues of the block's one
    /// protein between two `sentinel` bytes, in the block's own buffer, without a copy: the byte
    /// before the residues and the one after them (the file's sentinels, NUL in a well-formed
    /// volume) are set to `sentinel`. Where the residues start the sequence file (no byte before
    /// them, `Volume::block_start`; a search refuses such a protein) the buffer moves them one
    /// byte up, in place when its capacity holds one byte more (a buffer of
    /// `SeqDb::x_read_sequence_into` with room for the residues and two bytes), else growing as
    /// `x_reserve_mapped` grows a buffer.
    pub(crate) fn x_into_protein_between(mut self, sentinel: u8) -> Vec<u8> {
        self.expect(SeqType::Protein);
        assert_eq!(self.len(), 1, "the residues of a block of one protein");
        let start = u64::from(self.seq_offsets[0]);
        let residues = (u64::from(self.seq_offsets[1]) - 1 - start) as usize;
        // `[lead][residues][sentinel]`: the block reads its last protein's sentinel byte.
        let mut bytes = std::mem::take(&mut self.data);
        if self.data_start == start {
            crate::utils::x_mapped::x_reserve_mapped(&mut bytes, 1);
            bytes.insert(0, sentinel);
        }
        debug_assert_eq!(bytes.len(), residues + 2);
        bytes[0] = sentinel;
        bytes[residues + 1] = sentinel;
        bytes
    }

    /// No NCBI counterpart (only where the bytes are kept): gives the block's buffer to
    /// `utils::x_mapped::X_BYTES` when its capacity is `X_MAPPED_FROM` bytes or more
    /// (`XPool::give`; the block is left without bytes). Must only be called on a block read with
    /// `BlockBuffer::Mapped` or `BlockBuffer::Given` (whose long buffer was mapped with
    /// `x_mapped_capacity`), never on a cloned or `read_sequence` block.
    fn x_give_back(&mut self) {
        crate::utils::x_mapped::X_BYTES.give(&mut self.data);
    }

    /// The bytes of a block of one nucleotide cut to its 2-bit
    /// data (`nucleotide_packed(0)`, which starts the block), in the block's buffer with its
    /// capacity. No NCBI counterpart: only where the bytes are kept.
    pub fn x_into_nucleotide_packed(mut self) -> Vec<u8> {
        self.expect(SeqType::Nucleotide);
        assert_eq!(self.len(), 1, "the packed bytes of a block of one sequence");
        assert_eq!(
            u64::from(self.seq_offsets[0]),
            self.data_start,
            "a nucleotide block starts with its first sequence"
        );
        let end = self.nucleotide_packed(0).len();
        self.data.truncate(end);
        self.data
    }

    /// Sequence type of the block.
    #[cfg(test)]
    pub fn seqtype(&self) -> SeqType {
        self.seqtype
    }

    /// Database ordinal id of the first sequence of the block.
    pub fn first_ordinal(&self) -> u32 {
        self.first_ordinal
    }

    /// Number of sequences in the block.
    pub fn len(&self) -> usize {
        self.seq_offsets.len() - 1
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    /// Constructs an empty block marked `stopped_at_negative` when a multithreaded scan stopped
    /// before this block (for example at an excluded OID).
    pub(super) fn empty_stopped(
        seqtype: SeqType,
        first_ordinal: u32,
        first_oid: u32,
        path: PathBuf,
    ) -> Self {
        let (data, seq_offsets) = match seqtype {
            SeqType::Protein => (vec![0u8], vec![1u32]),
            SeqType::Nucleotide => (Vec::new(), vec![0u32]),
        };
        Self {
            seqtype,
            first_ordinal,
            first_oid,
            path,
            data,
            data_start: 0,
            seq_offsets,
            amb_offsets: Vec::new(),
            stopped_at_negative: true,
            amb_error: None,
        }
    }

    /// Whether a multithreaded DB-split scan stopped at a negative-length sequence before the
    /// end of the requested range (`CSeqDBImpl::x_FillSeqBuffer`, seqdbimpl.cpp:699-707).
    pub fn stopped_at_negative(&self) -> bool {
        self.stopped_at_negative
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2358-2363
    /// Checks whether nucleotide `i` had `amb > next` (`GetAmbStartEnd` false) and returns NCBI's
    /// `File error: could not get ambiguity data.` (`seqdbvol.cpp:2358-2363`).
    fn check_amb_valid(&self, i: usize) -> Result<(), SeqDbError> {
        if self
            .amb_error
            .as_deref()
            .and_then(|flags| flags.get(i))
            .copied()
            .unwrap_or(false)
        {
            return Err(SeqDbError::Format {
                path: self.path.clone(),
                message: super::AMBIGUITY_DATA_ERROR.to_string(),
            });
        }
        Ok(())
    }

    fn slice(&self, start: u64, end: u64) -> &[u8] {
        let lo = (start - self.data_start) as usize;
        let hi = (end - self.data_start) as usize;
        &self.data[lo..hi]
    }

    fn format(&self, i: usize, message: &str) -> SeqDbError {
        SeqDbError::Format {
            path: self.path.clone(),
            message: format!(
                "sequence {}: {message}",
                u64::from(self.first_oid) + i as u64
            ),
        }
    }

    fn expect(&self, seqtype: SeqType) {
        assert!(
            self.seqtype == seqtype,
            "sequence block of the other sequence type"
        );
    }

    /// The residues of protein `i` in NCBIstdaa, one byte each.
    pub fn protein(&self, i: usize) -> &[u8] {
        self.expect(SeqType::Protein);
        self.slice(
            u64::from(self.seq_offsets[i]),
            u64::from(self.seq_offsets[i + 1]) - 1,
        )
    }

    /// The residues of protein `i`, to be changed in place: the copy that a fetch after the
    /// preliminary stage of a search with `-db_hard_mask` masks
    /// (`algorithm::common::db_mask_search::mask_protein_letters`).
    pub fn protein_mut(&mut self, i: usize) -> &mut [u8] {
        self.expect(SeqType::Protein);
        let lo = (u64::from(self.seq_offsets[i]) - self.data_start) as usize;
        let hi = (u64::from(self.seq_offsets[i + 1]) - 1 - self.data_start) as usize;
        &mut self.data[lo..hi]
    }

    /// Protein `i` with the sentinel byte (NUL in a well-formed volume)
    /// before and after its residues, as NCBI's buffer has them. A block of a
    /// search has them for every protein (`Volume::read_protein_search_block`
    /// refuses a protein at offset 0 of the file, which has no byte before it).
    ///
    /// # Panics
    /// For protein 0 of a block of `read_block` whose first protein starts the
    /// sequence file (no byte before it, `Volume::block_start`).
    pub fn protein_with_sentinels(&self, i: usize) -> &[u8] {
        self.expect(SeqType::Protein);
        self.slice(
            u64::from(self.seq_offsets[i]) - 1,
            u64::from(self.seq_offsets[i + 1]),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1803
    // NCBI's search reads these bytes in place, and so does LOSAT's (a block
    // is a private copy of them in the layout of the file).
    /// The bytes of a protein block as read: the sentinel byte before the
    /// first sequence (none where `read_block` read a first sequence at offset 0
    /// of the file), then every sequence followed by its sentinel byte
    /// (`protein_with_sentinels(i)` is a window of them).
    pub fn protein_bytes(&self) -> &[u8] {
        self.expect(SeqType::Protein);
        &self.data
    }

    /// `protein_bytes`, writable: the tests write bytes that a file could hold.
    #[cfg(test)]
    pub fn protein_bytes_mut(&mut self) -> &mut [u8] {
        self.expect(SeqType::Protein);
        &mut self.data
    }

    /// The 2-bit data of nucleotide `i` as stored: four bases per byte from
    /// the high bits down, the last byte holding the remaining bases and,
    /// in its two low bits, their count. `inline(always)`: see `nucleotide_packed_len`.
    #[inline(always)]
    pub fn nucleotide_packed(&self, i: usize) -> &[u8] {
        self.expect(SeqType::Nucleotide);
        self.slice(
            u64::from(self.seq_offsets[i]),
            u64::from(self.amb_offsets[i]),
        )
    }

    /// Length of nucleotide `i` in bases. A length above NCBI's signed
    /// 32-bit `int` is a format error.
    pub fn nucleotide_len(&self, i: usize) -> Result<usize, SeqDbError> {
        refuse_long_letters(self.stored_length(i), |message| self.format(i, message))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1833-1841
    // NCBI's `x_GetSequence` returns the data (`*buffer`) and the length from one pair of
    // offsets; a database search reads both for every sequence (`blastn` `block_subject`).
    /// `nucleotide_packed(i)` and `nucleotide_len(i)`, from one read of the block's offsets.
    /// `inline(always)`: `blastn -db` calls it for every sequence that a block holds whole. Out of
    /// line, as the compiler left it among its other callers, half of its 45 instructions pass the
    /// arguments and the result.
    #[inline(always)]
    pub fn nucleotide_packed_len(&self, i: usize) -> Result<(&[u8], usize), SeqDbError> {
        let packed = self.nucleotide_packed(i);
        let whole_bytes = packed.len() - 1;
        let length = stored_bases_of(whole_bytes as u64, packed[whole_bytes]);
        let length = refuse_long_letters(length, |message| self.format(i, message))?;
        Ok((packed, length))
    }

    /// The stored length in bases of nucleotide `i` (its whole bytes and the count of its last
    /// byte; 0 for letters of no byte), with no limit: what places its ambiguity entries
    /// (`ambiguity_entry`).
    fn stored_length(&self, i: usize) -> u64 {
        self.expect(SeqType::Nucleotide);
        let start = u64::from(self.seq_offsets[i]);
        let end = u64::from(self.amb_offsets[i]);
        // The last stored byte alone: a block of `XListedLetters` may hold no other.
        let last = self.slice(end.saturating_sub(1).max(start), end).last();
        stored_bases(end - start, last.copied())
    }

    /// The ambiguity data of nucleotide `i` as stored (empty when the
    /// sequence has no ambiguous base).
    pub fn ambiguity_bytes(&self, i: usize) -> &[u8] {
        self.expect(SeqType::Nucleotide);
        self.slice(
            u64::from(self.amb_offsets[i]),
            u64::from(self.seq_offsets[i + 1]),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2364-2384
    fn ambiguity_words(&self, i: usize) -> Vec<u32> {
        self.ambiguity_bytes(i)
            .chunks_exact(4)
            .map(|word| u32::from_be_bytes([word[0], word[1], word[2], word[3]]))
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:642-713
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:810-832
    // The entry count comes from the data; an entry that `rebuild` reads past the end of the
    // ambiguity data, where NCBI reads past its vector, is a format error.
    /// The ambiguity runs that NCBI's `rebuild` writes over the bases `[0, end)` of nucleotide
    /// `i` (`end`: its length, or for `Na8` the end of the region rebuilt), in stored order
    /// (`decode_ambiguity_runs`).
    pub fn ambiguity_runs(
        &self,
        i: usize,
        rebuild: RebuildDna,
        end: usize,
    ) -> Result<Vec<AmbiguityRun>, SeqDbError> {
        self.check_amb_valid(i)?;
        if self.ambiguity_bytes(i).len() < 4 {
            return Ok(Vec::new());
        }
        decode_ambiguity_runs(
            &self.ambiguity_words(i),
            rebuild,
            end,
            self.stored_length(i),
        )
        .map_err(|message| self.format(i, message))
    }

    /// `ambiguity_runs` of `Na8` with ambiguity data that NCBI's rebuild reads past given as the
    /// runs of every entry they hold and where a rebuild reads past them
    /// (`x_decode_ambiguity_runs`; `overrun_error` is the error of such a read), for a reader of
    /// NCBI's slices, which read the data up to their own end.
    pub fn ambiguity_runs_reach(
        &self,
        i: usize,
        end: usize,
    ) -> Result<(Vec<AmbiguityRun>, Option<AmbiguityReach>), SeqDbError> {
        self.check_amb_valid(i)?;
        if self.ambiguity_bytes(i).len() < 4 {
            return Ok((Vec::new(), None));
        }
        x_decode_ambiguity_runs(
            &self.ambiguity_words(i),
            RebuildDna::Na8,
            end,
            self.stored_length(i),
        )
        .map_err(|message| self.format(i, message))
    }

    /// The error of a read of nucleotide `i` that NCBI's rebuild reads past its ambiguity data
    /// (`ambiguity_runs`' error, `ambiguity_runs_reach`).
    pub fn overrun_error(&self, i: usize) -> SeqDbError {
        self.format(i, AMBIGUITY_OVERRUN)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1707
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:834-842
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:619-625
    // The whole sequence is the range; no mask is applied (LOSAT reads no
    // mask data). `s_SeqDBMapNA2ToNA8` (seqdbvol.cpp:455-471) turns each
    // 2-bit code `p` into the NCBI8na value `1 << p`.
    /// Nucleotide `i` in BLASTNA, one byte per base with the ambiguity codes
    /// restored, and the sentinel byte 15 before and after the bases (the
    /// buffer NCBI's traceback gets): `len + 2` bytes. The tests' whole decode, which the readers
    /// of ranges are compared with (`XStoredLetters`, `x_nucleotide_blastna_ranges`).
    #[cfg(test)]
    pub fn nucleotide_blastna(&self, i: usize) -> Result<Vec<u8>, SeqDbError> {
        let (base_length, runs) = self.nucleotide_stored(i)?;
        let packed = XPacked::Held(self.nucleotide_packed(i));
        x_nucleotide_blastna_of(packed, false, base_length, &runs)
    }

    /// Nucleotide `i` for a reader of ranges of its BLASTNA letters, with the errors of a whole
    /// decode of them (`nucleotide_stored`).
    pub(crate) fn x_stored_letters(&self, i: usize) -> Result<XStoredLetters<'_>, SeqDbError> {
        self.x_stored_letters_of(i, XPacked::Held(self.nucleotide_packed(i)))
    }

    /// `x_stored_letters` of nucleotide `i`, whose packed bytes are `packed`.
    fn x_stored_letters_of<'a>(
        &self,
        i: usize,
        packed: XPacked<'a>,
    ) -> Result<XStoredLetters<'a>, SeqDbError> {
        let (length, runs) = self.nucleotide_stored(i)?;
        Ok(XStoredLetters::new(packed, length, runs.into()))
    }

    // No NCBI counterpart: the formatter's letters of a database sequence (`CSeqVector`) as
    // `nucleotide_blastna` gives them, without the BLASTNA buffer in between.
    /// The IUPAC letters of nucleotide `i`, the letters of the whole decode in BLASTNA without its
    /// sentinels (the same runs in the same order, the same errors), made from each stored byte's
    /// four bases at once.
    pub fn nucleotide_iupac(&self, i: usize) -> Result<Vec<u8>, SeqDbError> {
        let packed = self.nucleotide_packed(i);
        let (base_length, runs) = self.nucleotide_stored(i)?;
        let mut letters = vec![0u8; base_length];
        for (bases, &byte) in letters.chunks_mut(4).zip(packed) {
            bases.copy_from_slice(&PACKED_TO_IUPAC[usize::from(byte)][..bases.len()]);
        }
        for_each_ambiguous_base(&runs, base_length, |position, ncbi4na| {
            letters[position] = NCBI4NA_TO_IUPAC[usize::from(ncbi4na)];
        });
        Ok(letters)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1380-1424
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2350-2385
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:896-945
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:403-442
    /// The `Seq-data` of nucleotide `i` in the Bioseq that NCBI's `GetBioseq` makes: with fewer
    /// than 4 bytes of ambiguity data (`x_GetAmbChar` reads whole 4-byte words: none), the stored
    /// 2-bit bytes of its bases with the count bits of the last byte cleared and its bits after
    /// the last base as stored (`ncbi2na`, `true`); with a word (even a count of no run), NCBI4na
    /// (`false`), two bases a
    /// byte from the high bits, made from the stored bytes whose bits past the length are
    /// cleared first (`s_SeqDBMapNA2ToNA4`: the half byte after the last base of an odd length
    /// is the A of those bits), with each ambiguity run written over it
    /// (`s_SeqDBRebuildDNA_NA4`, the runs as [`Self::nucleotide_iupac`] places them).
    pub fn nucleotide_seq_data(&self, i: usize) -> Result<(bool, Vec<u8>), SeqDbError> {
        let (packed, length) = self.nucleotide_packed_len(i)?;
        self.check_amb_valid(i)?;
        let whole = length / 4;
        let remainder = length % 4;
        if self.ambiguity_bytes(i).len() < 4 {
            // The last stored byte of a length not a multiple of 4 with its count bits cleared:
            // the bits after the last base stay as stored.
            let mut data = Vec::with_capacity(whole + 1);
            data.extend_from_slice(&packed[..whole]);
            if remainder != 0 {
                data.push(packed[whole] & 0xFC);
            }
            return Ok((true, data));
        }
        // The bases of the last stored byte up to the length, the bits after them cleared.
        let last = (remainder != 0).then(|| packed[whole] & (0xFFu8 << (8 - 2 * remainder)));
        let runs = self.ambiguity_runs(i, RebuildDna::Na4, length)?;
        let mut data = Vec::with_capacity(length.div_ceil(2));
        for &byte in &packed[..whole] {
            data.extend_from_slice(&PACKED_TO_NCBI4NA[usize::from(byte)]);
        }
        if let Some(byte) = last {
            let pair = PACKED_TO_NCBI4NA[usize::from(byte)];
            data.push(pair[0]);
            if remainder > 2 {
                data.push(pair[1]);
            }
        }
        for_each_ambiguous_base(&runs, length, |position, ncbi4na| {
            let byte = &mut data[position / 2];
            *byte = if position % 2 == 0 {
                (*byte & 0x0F) | (ncbi4na << 4)
            } else {
                (*byte & 0xF0) | ncbi4na
            };
        });
        Ok((false, data))
    }

    // NCBI: the checks of `x_GetSequence` cited above `nucleotide_blastna`
    // (seqdbvol.cpp:1619-1707: `base_length < 1` is "Error: could not get sequence or range.").
    /// The length of nucleotide `i` and its ambiguity runs in stored order, as
    /// [`Self::nucleotide_iupac`] reads them before it makes the letters (the same errors in the
    /// same order: the length, a sequence without bases, the ambiguity data), for a store of the
    /// stored data (`PackedNucleotide::from_stored`) that gives the same letters.
    pub fn nucleotide_stored(&self, i: usize) -> Result<(usize, Vec<AmbiguityRun>), SeqDbError> {
        match self.nucleotide_stored_reach(i)? {
            (base_length, runs, None) => Ok((base_length, runs)),
            (_, _, Some(_)) => Err(self.overrun_error(i)),
        }
    }

    /// `nucleotide_stored` with ambiguity data that NCBI's rebuild reads past given as the runs
    /// of every entry they hold and where a rebuild reads past them (`ambiguity_runs_reach`): a
    /// fetch of the whole sequence reads past them, NCBI's slices that end before
    /// `AmbiguityReach` do not.
    pub fn nucleotide_stored_reach(
        &self,
        i: usize,
    ) -> Result<(usize, Vec<AmbiguityRun>, Option<AmbiguityReach>), SeqDbError> {
        let base_length = self.nucleotide_len(i)?;
        if base_length < 1 {
            return Err(self.format(i, "Error: could not get sequence or range."));
        }
        let (runs, reach) = self.ambiguity_runs_reach(i, base_length)?;
        Ok((base_length, runs, reach))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1565-1595
    // Each range is rebuilt in turn with its own end (`x_overlay_runs_in_ranges`): the runs are
    // read up to the last range's end, and each range's loop stops at the first run at or past
    // its end.
    /// `nucleotide_blastna` of the bases of `ranges` only, NCBI's partial fetch
    /// (`GetAmbigPartialSeq`; the traceback of BLASTN, and EXPERIMENT LOSAT_X_BNTBRANGE)
    /// (`[from, to)`, sorted and disjoint, as NCBI's partial-fetch ranges are; a range past the
    /// end is cut there), with `FENCE_SENTRY` before and after
    /// each range that does not reach an end of the sequence (`GetAmbigPartialSeq`): the bases of
    /// `pieces` alone, one byte each (`BasePieces::place`), zero outside the ranges. Each range
    /// lies in one piece, with the bases of its fences. The buffer is zeroed by the allocator; from
    /// `x_mapped::X_MAPPED_FROM` on its capacity is above glibc's mmap ceiling, so glibc maps it
    /// (unless an arena has a free chunk that large) and writes none of it: the pages outside the
    /// ranges are not resident. Other allocators may zero the whole buffer (Wasm's dlmalloc does),
    /// so the pieces, not the sequence, are what the buffer holds.
    pub fn x_nucleotide_blastna_ranges(
        &self,
        i: usize,
        ranges: &[(usize, usize)],
        pieces: &BasePieces,
        slices: bool,
    ) -> Result<Vec<u8>, SeqDbError> {
        let packed = XPacked::Held(self.nucleotide_packed(i));
        self.x_nucleotide_blastna_ranges_in(i, packed, ranges, pieces, slices, None)
    }

    /// `x_nucleotide_blastna_ranges` of nucleotide `i`, whose packed bytes are `packed`. With
    /// `whole_runs`, the runs of the whole sequence (those of `nucleotide_stored_reach` without a
    /// reach) where they do not descend (`na8_runs_descend` false), for a reader that has them
    /// already (the traceback of BLASTN, EXPERIMENT LOSAT_X_BNTBRANGE): the same bytes. Where
    /// `slices` the runs read up to the last range's end are the first of them, the one that
    /// crosses that end cut there; the later ones start at or past it, where
    /// `x_overlay_runs_in_ranges` stops, and the crossing one writes the same bases of the ranges,
    /// which end there or before. Without `slices` the runs are the same.
    fn x_nucleotide_blastna_ranges_in(
        &self,
        i: usize,
        packed: XPacked<'_>,
        ranges: &[(usize, usize)],
        pieces: &BasePieces,
        slices: bool,
        whole_runs: Option<&[AmbiguityRun]>,
    ) -> Result<Vec<u8>, SeqDbError> {
        debug_assert!(ranges.windows(2).all(|pair| pair[0].1 <= pair[1].0));
        let base_length = self.nucleotide_len(i)?;
        if base_length < 1 {
            return Err(self.format(i, "Error: could not get sequence or range."));
        }
        let held = pieces.bases();
        let mut buffer = vec![0u8; crate::utils::x_mapped::x_mapped_capacity(held, 1)];
        buffer.truncate(held);
        {
            let seq = &mut buffer[..];
            let place = |at: usize| pieces.place(at);
            let ranges = ranges
                .iter()
                .map(|&(from, to)| (from.min(base_length), to.min(base_length)));
            for (from, to) in ranges.clone() {
                if from > 0 {
                    seq[place(from - 1)] = FENCE_SENTRY;
                }
                if to < base_length {
                    seq[place(to)] = FENCE_SENTRY;
                }
            }
            // NCBI's slices read the runs up to the last range's end, each range's loop stopping
            // at its own; its whole fetch reads them up to the sequence's end.
            let end = match slices {
                true => ranges.clone().map(|r| r.1).max().unwrap_or(0),
                false => base_length,
            };
            let ranges: Vec<(usize, usize)> = ranges.filter(|r| r.0 < r.1).collect();
            let decoded;
            let runs = match whole_runs {
                Some(runs) => runs,
                None => {
                    decoded = self.ambiguity_runs(i, RebuildDna::Na8, end)?;
                    &decoded[..]
                }
            };
            match packed {
                XPacked::InFile(packed) => {
                    x_blastna_from_file(packed, base_length, runs, &ranges, seq, place, slices)?;
                }
                XPacked::Held(packed) => {
                    x_blastna_by_byte(packed, base_length, runs, &ranges, seq, place, slices);
                }
            }
        }
        Ok(buffer)
    }
}

/// No NCBI counterpart (only where the bytes are kept): a [`SequenceBlock`] returned by
/// [`super::SeqDb::x_read_sequence_pooled`] for a transient single-sequence read. On 64-bit glibc,
/// a read of `utils::x_mapped::X_MAPPED_FROM` bytes or more uses a mapped buffer from
/// `utils::x_mapped::X_BYTES` and returns it to the pool on drop; smaller reads (and all reads on
/// other targets) use a normal buffer that is freed on drop. Intentionally not `Clone` so an
/// unpadded copy cannot enter `X_BYTES`.
#[derive(Debug)]
pub(crate) struct XPooledBlock(SequenceBlock);

impl XPooledBlock {
    /// Wraps a block produced by `Volume::x_read_block_mapped`.
    pub(super) fn new(block: SequenceBlock) -> Self {
        Self(block)
    }
}

impl std::ops::Deref for XPooledBlock {
    type Target = SequenceBlock;

    #[inline]
    fn deref(&self) -> &SequenceBlock {
        &self.0
    }
}

impl std::ops::DerefMut for XPooledBlock {
    #[inline]
    fn deref_mut(&mut self) -> &mut SequenceBlock {
        &mut self.0
    }
}

impl Drop for XPooledBlock {
    fn drop(&mut self) {
        self.0.x_give_back();
    }
}

#[cfg(test)]
#[path = "volume_tests.rs"]
mod tests;
