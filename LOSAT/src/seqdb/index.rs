//! Index file of a database volume (`.pin` / `.nin`), format versions 4 and 5.
//!
//! EXPERIMENT (LOSAT_X_DBIDXREAD, in the strict set): the offset arrays stay in the file and
//! are read by position when a range of them is needed (`IndexFile::open`); without the switch
//! the whole file is read and the arrays are held (`IndexFile::parse`). Neither form reads an
//! entry of the arrays when the volume is opened, as NCBI's constructor does not: an entry is
//! read where it is needed, and one that lies past NCBI's mapping of the file is refused there
//! (`IndexFile::entries_at`). Both forms give the same values and the same errors.

use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

use super::file::{mapped_length, DbFile};
use super::{SeqDbError, SeqType, VOLUMES_NOT_CONSTRUCTED};

/// Parsed index file: the volume's summary values and its offset arrays. A clone shares the held
/// arrays with the original; one whose arrays are read from the file opens the file again at its
/// first read of them (`Volume::open_again`).
#[derive(Debug, Clone)]
pub struct IndexFile {
    /// Format version, 4 or 5.
    #[cfg(test)]
    pub version: u32,
    /// Sequence type stored in the file.
    pub seqtype: SeqType,
    /// Volume number (version 5 only).
    #[cfg(test)]
    pub volume_number: Option<u32>,
    /// Volume title, as stored.
    pub title: Vec<u8>,
    /// Name of the LMDB file (version 5 only). LOSAT does not read that file.
    pub lmdb_file: Option<Vec<u8>>,
    /// Creation date, as stored (may end in NUL padding).
    pub date: Vec<u8>,
    /// The number of sequences (ordinal ids), the stored `Uint4` (NCBI reads it as an `int`:
    /// [`IndexFile::ncbi_num_oids`]).
    pub num_oids: u32,
    /// Total number of residues or bases in the volume.
    pub volume_length: u64,
    /// Length of the longest sequence ([`IndexFile::max_length`]).
    max_length: u32,
    /// The first read of the header that passes NCBI's mapping of the file, if one does: the
    /// fields from there on hold no value of the file (`IndexFile::require`).
    past: Option<HeaderPast>,
    layout: ArrayLayout,
    offsets: Offsets,
}

/// Where the offset arrays of an index file start, and the mapping NCBI reads them through.
#[derive(Debug, Clone)]
struct ArrayLayout {
    path: PathBuf,
    hdr_at: u64,
    seq_at: u64,
    amb_at: u64,
    /// The length of the file.
    file_len: u64,
    /// The length of NCBI's mapping of the file (`file::mapped_length`).
    mapped_len: u64,
}

/// The three offset arrays (`num_oids + 1` entries each; the ambiguity array is empty for
/// protein), each cut where it passes the mapping of the file (`IndexFile::parse`); shared by the
/// clones of the index file.
#[derive(Debug, Clone)]
struct HeldOffsets {
    hdr: Arc<[u32]>,
    seq: Arc<[u32]>,
    amb: Arc<[u32]>,
}

/// EXPERIMENT (LOSAT_X_DBIDXREAD): where the offset arrays are read from.
#[derive(Debug)]
enum Offsets {
    /// Read with the file and held (`IndexFile::parse`).
    Held(HeldOffsets),
    /// Read by position from the index file the volume opened (`IndexFile::open`).
    Read(ReadOffsets),
    /// Read by position from the index file of a clone (`Volume::open_again`), which the clone
    /// opens again at its first read of the arrays.
    ReadAgain(ReadAgainOffsets),
}

impl Clone for Offsets {
    /// A clone shares held arrays with the original. One whose arrays are read from the file
    /// opens the file again at its first read of them, as NCBI's opening of the volume again
    /// opens it (`IndexFile::open_file`): a clone that reads none, as the record of a name of a
    /// `-db` list whose alias files make no scan of its totals, opens none.
    fn clone(&self) -> Self {
        match self {
            Offsets::Held(held) => Offsets::Held(held.clone()),
            Offsets::Read(_) | Offsets::ReadAgain(_) => Offsets::ReadAgain(ReadAgainOffsets {
                file: OnceLock::new(),
            }),
        }
    }
}

/// EXPERIMENT (LOSAT_X_DBIDXREAD): the index file the arrays are read from, opened with the
/// volume ([`IndexFile::open`]).
#[derive(Debug)]
struct ReadOffsets {
    file: DbFile,
}

/// EXPERIMENT (LOSAT_X_DBIDXREAD): the index file of a clone of the volume's index file
/// (`Volume::open_again`), opened at the first read of its arrays.
#[derive(Debug)]
struct ReadAgainOffsets {
    file: OnceLock<DbFile>,
}

impl ReadAgainOffsets {
    /// [`IndexFile::read_words_apart`] of a clone: fills `out` with the words at `at` of the
    /// index file at `path`, which the first read opens.
    fn read_words(
        &self,
        path: &Path,
        at: u64,
        out: &mut [u32],
        scratch: &mut Vec<u8>,
    ) -> Result<(), SeqDbError> {
        let file = match self.file.get() {
            Some(file) => file,
            None => self.open_again(path)?,
        };
        read_file_words(file, at, out, scratch)
    }

    /// The first opening of a clone's file ([`ReadAgainOffsets::read_words`]). The clone of a
    /// volume is read on one thread (the reports' opening of a name alone); were two to read it
    /// first at once, each would open the file, and the first one stored is used.
    #[cold]
    #[inline(never)]
    fn open_again(&self, path: &Path) -> Result<&DbFile, SeqDbError> {
        let file = IndexFile::open_file(path)?;
        Ok(self.file.get_or_init(|| file))
    }
}

/// One of the three offset arrays.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Region {
    Header,
    Sequence,
    Ambiguity,
}

impl HeldOffsets {
    fn get(&self, region: Region) -> &[u32] {
        match region {
            Region::Header => &self.hdr,
            Region::Sequence => &self.seq,
            Region::Ambiguity => &self.amb,
        }
    }
}

/// Why a read of the index file's fixed part fails.
#[derive(Debug)]
enum ReadFault {
    /// The read passes the end of the bytes: `wanted` bytes at offset `at`, of `len`.
    PastEnd { wanted: usize, at: u64, len: u64 },
    /// Any other error.
    Error(SeqDbError),
}

impl From<SeqDbError> for ReadFault {
    fn from(error: SeqDbError) -> Self {
        Self::Error(error)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:175-206
/// A field of an index file's header that can lie past NCBI's mapping of the file, in the order
/// NCBI's constructor reads them. The version, the type, the volume number and the length of the
/// title lie in the first 16 bytes, inside the first 4 KiB page of every mapping.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum HeaderField {
    /// The title.
    Title,
    /// The name of the LMDB file (version 5 only).
    LmdbFile,
    /// The date.
    Date,
    /// The number of sequences (from here on NCBI's offset arrays follow).
    NumOids,
    /// The total length of the sequences.
    VolumeLength,
    /// The length of the longest sequence.
    MaxLength,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:984-988
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:999-1013
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1093-1102
// NCBI cuts the title and each volume's date at their first NUL (`x_FixString`) before any use,
// so when such a string passes the mapping after a NUL inside it, the bytes past the mapping are
// never used: the value is known up to that NUL (kept, so that the volumes' titles joined by the
// alias walk are cut where NCBI cuts them).
/// The first read of an index file's header that passes NCBI's mapping of the file: what NCBI
/// reads there, and every field after it, comes from the memory that follows its mapping (or it
/// faults). A field before it is known; the field itself is known when it is a string NCBI cuts
/// at its first NUL and the bytes inside the mapping hold one (`cut`: the value ends after it).
#[derive(Debug, Clone)]
struct HeaderPast {
    field: HeaderField,
    cut: bool,
    wanted: u64,
    at: u64,
    file_len: u64,
    mapped_len: u64,
}

impl HeaderPast {
    /// Whether `field` holds the value NCBI uses, whatever the memory past the mapping holds.
    fn knows(&self, field: HeaderField) -> bool {
        field < self.field || (field == self.field && self.cut)
    }

    /// The refusal of a read of `field` (`past_mapping` of the read that passed the mapping).
    fn require(&self, field: HeaderField, path: &Path) -> Result<(), SeqDbError> {
        if self.knows(field) {
            return Ok(());
        }
        Err(past_mapping(
            path,
            "header",
            self.wanted,
            self.at,
            self.file_len,
            self.mapped_len,
        ))
    }
}

/// The one refusal of a read of the index file `path` that passes NCBI's mapping of it:
/// `wanted` bytes at `at` of its `part` (its header, `IndexFile::read_header`, or its offset
/// arrays, `IndexFile::entries_at`), the file having `file_len` bytes and the mapping
/// `mapped_len`.
fn past_mapping(
    path: &Path,
    part: &str,
    wanted: u64,
    at: u64,
    file_len: u64,
    mapped_len: u64,
) -> SeqDbError {
    SeqDbError::Unsupported {
        path: path.to_path_buf(),
        message: format!(
            "the index file ends inside its {part} ({wanted} bytes wanted at offset {at}, the \
             file has {file_len} bytes) and NCBI BLAST+'s mapping of it ends at {mapped_len}: \
             NCBI reads memory past its mapping there, whose bytes, or whether NCBI faults, \
             depend on its memory map"
        ),
    }
}

/// Why `IndexFile::read_fields` stops before the end of the header.
enum FieldFault {
    /// A read passes the mapping of the file.
    Past(HeaderPast),
    /// Any other error.
    Error(SeqDbError),
}

impl FieldFault {
    /// The stop of `fault`, a read of `field` (`cut`: `HeaderPast::cut`) in a file of `file_len`
    /// bytes.
    fn of(field: HeaderField, cut: bool, fault: ReadFault, file_len: u64) -> Self {
        match fault {
            ReadFault::PastEnd { wanted, at, len } => Self::Past(HeaderPast {
                field,
                cut,
                wanted: wanted as u64,
                at,
                file_len,
                mapped_len: len,
            }),
            ReadFault::Error(error) => Self::Error(error),
        }
    }
}

/// Where the bytes of an index file come from while its fixed part is parsed: the file as NCBI's
/// reader maps it ([`Mapped`], [`MappedSlice`]).
trait Source {
    /// The length of the mapping: the file's bytes, then zeros to the end of its last 4 KiB page.
    fn len(&self) -> u64;
    /// The length of the file itself.
    fn file_len(&self) -> u64;
    /// Fills `buf` from `offset`; the range lies inside `len()`.
    fn read_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError>;
}

struct Cursor<'a, S: Source + ?Sized> {
    source: &'a S,
    pos: u64,
    path: &'a Path,
}

impl<'a, S: Source + ?Sized> Cursor<'a, S> {
    /// The offset of the `len` bytes at the cursor, which it moves past them.
    fn skip(&mut self, len: usize) -> Result<u64, ReadFault> {
        let end = self
            .pos
            .checked_add(len as u64)
            .filter(|&end| end <= self.source.len());
        let Some(end) = end else {
            return Err(ReadFault::PastEnd {
                wanted: len,
                at: self.pos,
                len: self.source.len(),
            });
        };
        let start = self.pos;
        self.pos = end;
        Ok(start)
    }

    fn fill(&mut self, buf: &mut [u8]) -> Result<(), ReadFault> {
        let at = self.skip(buf.len())?;
        Ok(self.source.read_at(buf, at)?)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:71-79
    fn be_u32(&mut self) -> Result<u32, ReadFault> {
        let mut bytes = [0u8; 4];
        self.fill(&mut bytes)?;
        Ok(u32::from_be_bytes(bytes))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:81-89
    // `SeqDB_GetBroken` reads the one little-endian field of the format.
    fn broken_u64(&mut self) -> Result<u64, ReadFault> {
        let mut raw = [0u8; 8];
        self.fill(&mut raw)?;
        Ok(u64::from_le_bytes(raw))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:91-104
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.cpp:76-84
    // NCBI copies the string with its length cast to a signed 32-bit `int`: a length of 2^31 or
    // more is negative there, so `std::string` throws `std::length_error` before it reads a byte,
    // and the volume set gives its own error for it (NCBI BLAST+ 2.17.0, every program: rows pg4
    // and ng4 of line RG item T8j).
    /// The length of the string at the cursor.
    fn string_len(&mut self) -> Result<usize, ReadFault> {
        let len = self.be_u32()?;
        if i32::try_from(len).is_err() {
            return Err(ReadFault::Error(SeqDbError::Format {
                path: self.path.to_path_buf(),
                message: VOLUMES_NOT_CONSTRUCTED.to_string(),
            }));
        }
        Ok(len as usize)
    }

    /// The `len` bytes of a string at the cursor (after its length, `string_len`).
    fn string_body(&mut self, len: usize) -> Result<Vec<u8>, ReadFault> {
        // The length is checked before the buffer is allocated.
        let at = self.skip(len)?;
        let mut value = vec![0u8; len];
        self.source.read_at(&mut value, at)?;
        Ok(value)
    }

    /// The bytes of the mapping from the cursor up to its first NUL, the NUL included, if one
    /// lies there (read 4 KiB at a time: the length that passed the mapping is not allocated).
    fn up_to_nul(&self) -> Result<Option<Vec<u8>>, SeqDbError> {
        let end = self.source.len();
        let mut chunk = [0u8; 4096];
        let mut at = self.pos;
        while at < end {
            let len = (end - at).min(chunk.len() as u64) as usize;
            self.source.read_at(&mut chunk[..len], at)?;
            if let Some(nul) = chunk[..len].iter().position(|&byte| byte == 0) {
                let mut value = vec![0u8; (at - self.pos) as usize + nul + 1];
                self.source.read_at(&mut value, self.pos)?;
                return Ok(Some(value));
            }
            at += len as u64;
        }
        Ok(None)
    }
}

/// The values of an index file before its arrays, and where the arrays start.
struct Fixed {
    #[cfg(test)]
    version: u32,
    #[cfg(test)]
    volume_number: Option<u32>,
    title: Vec<u8>,
    lmdb_file: Option<Vec<u8>>,
    date: Vec<u8>,
    num_oids: u32,
    volume_length: u64,
    max_length: u32,
    past: Option<HeaderPast>,
    layout: ArrayLayout,
}

/// The index file as NCBI's reader sees it through its memory mapping: the bytes of the file,
/// then zeros up to the end of the file's last 4 KiB page (`file::mapped_length`). A read past
/// the last page is outside the mapping: not data of the file.
struct Mapped<'a>(&'a DbFile);

impl Source for Mapped<'_> {
    fn len(&self) -> u64 {
        mapped_length(self.0.len())
    }

    fn file_len(&self) -> u64 {
        self.0.len()
    }

    fn read_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        let held = self.0.len().saturating_sub(offset).min(buf.len() as u64) as usize;
        if held > 0 {
            self.0.read_exact_at(&mut buf[..held], offset)?;
        }
        buf[held..].fill(0);
        Ok(())
    }
}

/// A byte slice padded with zeros to its last 4 KiB mapped page (`file::mapped_length`), matching
/// [`Mapped`] for `IndexFile::parse` (`LOSAT_X_DBIDXREAD=0`).
struct MappedSlice<'a>(&'a [u8]);

impl Source for MappedSlice<'_> {
    fn len(&self) -> u64 {
        mapped_length(self.0.len() as u64)
    }

    fn file_len(&self) -> u64 {
        self.0.len() as u64
    }

    fn read_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        let at = usize::try_from(offset).unwrap_or(usize::MAX);
        let held = self.0.len().saturating_sub(at).min(buf.len());
        if held > 0 {
            buf[..held].copy_from_slice(&self.0[at..at + held]);
        }
        buf[held..].fill(0);
        Ok(())
    }
}

/// The bytes at the start of an index file that one read takes where the file is opened
/// ([`Front`]): the header that `makeblastdb` writes takes about a hundred bytes, most of them its
/// title and its date.
const FRONT_BYTES: usize = 1024;

// No NCBI counterpart: NCBI reads the header through its mapping of the file.
/// The source `S` of an index file with its first bytes ([`FRONT_BYTES`], all of them in a
/// shorter file) read at once: a read that lies inside them is copied from them, any other is
/// `S`'s. Where that first read fails, every read is `S`'s, so that each field of the header
/// meets the error that it meets read alone.
struct Front<S> {
    source: S,
    bytes: [u8; FRONT_BYTES],
    /// The first bytes of `bytes` that hold the file's: none where the read failed.
    held: usize,
}

impl<S: Source> Front<S> {
    /// `source` with its first bytes read.
    fn read(source: S) -> Self {
        let mut bytes = [0u8; FRONT_BYTES];
        let wanted = source.file_len().min(FRONT_BYTES as u64) as usize;
        let held = match source.read_at(&mut bytes[..wanted], 0) {
            Ok(()) => wanted,
            Err(_) => 0,
        };
        Self {
            source,
            bytes,
            held,
        }
    }
}

impl<S: Source> Source for Front<S> {
    fn len(&self) -> u64 {
        self.source.len()
    }

    fn file_len(&self) -> u64 {
        self.source.file_len()
    }

    fn read_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        let end = offset.checked_add(buf.len() as u64);
        if end.is_some_and(|end| end <= self.held as u64) {
            let at = offset as usize;
            buf.copy_from_slice(&self.bytes[at..at + buf.len()]);
            return Ok(());
        }
        self.source.read_at(buf, offset)
    }
}

/// What a volume's index file holds before its offset arrays, as NCBI reads it when it opens
/// the database (`CSeqDBIdxFile::CSeqDBIdxFile`).
#[derive(Debug)]
pub(crate) struct VolumeHeader {
    /// The title, as stored.
    pub title: Vec<u8>,
    /// The name of the LMDB file (version 5 only), as stored.
    pub lmdb_file: Option<Vec<u8>>,
    /// The date, as stored.
    pub date: Vec<u8>,
    /// The number of sequences.
    pub num_oids: u32,
    /// The total length of the sequences.
    pub volume_length: u64,
}

/// The fields of an index file before its offset arrays.
struct Header {
    #[cfg_attr(not(test), allow(dead_code))]
    version: u32,
    db_seqtype: u32,
    #[cfg_attr(not(test), allow(dead_code))]
    volume_number: Option<u32>,
    title: Vec<u8>,
    lmdb_file: Option<Vec<u8>>,
    date: Vec<u8>,
    num_oids: u32,
    volume_length: u64,
    max_length: u32,
    past: Option<HeaderPast>,
}

impl VolumeHeader {
    /// `CSeqDBIdxFile::GetNumOIDs` of the header (the free `ncbi_num_oids`).
    pub(crate) fn ncbi_num_oids(&self) -> i32 {
        ncbi_num_oids(self.num_oids)
    }
}

/// The big-endian offsets in `bytes`.
fn decode_words(bytes: &[u8], out: &mut [u32]) {
    for (word, raw) in out.iter_mut().zip(bytes.chunks_exact(4)) {
        *word = u32::from_be_bytes([raw[0], raw[1], raw[2], raw[3]]);
    }
}

/// Fills `out` with the big-endian words at `at` of `file` (`IndexFile::read_words`), read into
/// a buffer on the stack when they fit in it, else into `scratch`.
#[inline]
fn read_file_words(
    file: &DbFile,
    at: u64,
    out: &mut [u32],
    scratch: &mut Vec<u8>,
) -> Result<(), SeqDbError> {
    let mut stack = [0u8; 64];
    let bytes = if out.len() * 4 <= stack.len() {
        &mut stack[..out.len() * 4]
    } else {
        scratch.resize(out.len() * 4, 0);
        &mut scratch[..]
    };
    file.read_exact_at(bytes, at)?;
    decode_words(bytes, out);
    Ok(())
}

impl IndexFile {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:134-236
    // The constructor reads the values through the mapped file and checks nothing but the
    // version and the type. A file that ends before its header does (a write that failed)
    // reads as zeros up to the end of the last page: the version of a file of fewer than 4 bytes
    // is not 4 or 5, a missing string is empty, a missing count is 0. A file of no bytes has
    // no page: NCBI maps it as a null pointer and crashes. A read beyond the last page is outside
    // the mapping: it reads whatever memory follows, which LOSAT cannot know.
    /// The header of the index file `file` of a database of `seqtype`, as NCBI's constructor
    /// reads it, whatever follows it (the arrays are not looked at).
    ///
    /// The errors are those of [`IndexFile::read_header`], the type's, and the refusal of a
    /// header whose fields up to the total length are not all inside NCBI's mapping of the file
    /// (`HeaderPast`).
    pub(crate) fn read_mapped_header(
        file: &DbFile,
        seqtype: SeqType,
    ) -> Result<VolumeHeader, SeqDbError> {
        let path = file.path();
        let mut cursor = Cursor {
            source: &Front::read(Mapped(file)),
            pos: 0,
            path,
        };
        let header = Self::read_header(&mut cursor, path)?;
        let file_seqtype = if header.db_seqtype == 1 {
            SeqType::Protein
        } else {
            SeqType::Nucleotide
        };
        if file_seqtype != seqtype {
            return Err(SeqDbError::Format {
                path: path.to_path_buf(),
                message: "Error: requested sequence type does not match DB.".to_string(),
            });
        }
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1706-1730
        // The metadata read the totals, the title and the date, not the longest length.
        if let Some(past) = &header.past {
            past.require(HeaderField::VolumeLength, path)?;
        }
        Ok(VolumeHeader {
            title: header.title,
            lmdb_file: header.lmdb_file,
            date: header.date,
            num_oids: header.num_oids,
            volume_length: header.volume_length,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:171-175
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:700-753
    // The first read is the version at offset 0, through the pointer of the file's mapping. A
    // file of no bytes has no page: its mapping is a null pointer, which that read faults on. A
    // field that ends past the last page of the mapping is read from whatever memory follows it
    // (NCBI BLAST+ 2.17.0 with a title of 5,000 bytes in a file of one page: SIGSEGV in most
    // programs, values that are not in the file in `blastdbcmd -info`; with 8,192 bytes it
    // completes: line RG item T8j; with 65,536 bytes SIGBUS or `Could not construct all
    // volumes.` from run to run, as the memory map lies: item T8t).
    /// The values before the arrays: what the constructor of `CSeqDBIdxFile` reads, in its
    /// order, up to the longest sequence's length. Every reader of an index file reads it here
    /// first, so this is the one producer of the refusal of a file of no bytes
    /// ([`SeqDbError::NcbiCrashes`]), of NCBI's error of a string whose length has its bit 31
    /// set ([`VOLUMES_NOT_CONSTRUCTED`], `Cursor::string_len`) and of the first read that passes
    /// the mapping of the file ([`HeaderPast`]): the fields from there on are unknown, and each
    /// reader refuses the first one it needs ([`past_mapping`], as for an entry of the arrays:
    /// what NCBI reads there, or whether it faults, depends on its memory; `IndexFile::require`).
    fn read_header<S: Source + ?Sized>(
        cursor: &mut Cursor<'_, S>,
        path: &Path,
    ) -> Result<Header, SeqDbError> {
        if cursor.source.len() == 0 {
            return Err(SeqDbError::NcbiCrashes {
                path: path.to_path_buf(),
                message: "the index file has no bytes, which NCBI maps as a null pointer"
                    .to_string(),
            });
        }
        let file_len = cursor.source.file_len();
        // The first 16 bytes lie inside the first page of the mapping.
        let fault = |fault: ReadFault| match fault {
            ReadFault::PastEnd { wanted, at, len } => {
                past_mapping(path, "header", wanted as u64, at, file_len, len)
            }
            ReadFault::Error(error) => error,
        };
        let version = cursor.be_u32().map_err(fault)?;
        let dbv5 = version == 5;
        if !dbv5 && version != 4 {
            return Err(SeqDbError::Format {
                path: path.to_path_buf(),
                message: "Error: Not a valid version 4 or 5 database.".to_string(),
            });
        }
        let db_seqtype = cursor.be_u32().map_err(fault)?;
        let volume_number = if dbv5 {
            Some(cursor.be_u32().map_err(fault)?)
        } else {
            None
        };
        let mut header = Header {
            version,
            db_seqtype,
            volume_number,
            title: Vec::new(),
            lmdb_file: dbv5.then(Vec::new),
            date: Vec::new(),
            num_oids: 0,
            volume_length: 0,
            max_length: 0,
            past: None,
        };
        match Self::read_fields(cursor, &mut header) {
            Ok(()) => {}
            Err(FieldFault::Past(past)) => header.past = Some(past),
            Err(FieldFault::Error(error)) => return Err(error),
        }
        Ok(header)
    }

    /// The fields of [`IndexFile::read_header`] after the volume number, read from the cursor
    /// into `header` in NCBI's order up to the first that passes the mapping.
    fn read_fields<S: Source + ?Sized>(
        cursor: &mut Cursor<'_, S>,
        header: &mut Header,
    ) -> Result<(), FieldFault> {
        let file_len = cursor.source.file_len();
        let at = move |field| move |fault| FieldFault::of(field, false, fault, file_len);
        // The title and the date: NCBI uses them up to their first NUL (`HeaderPast`).
        let len = cursor.string_len().map_err(at(HeaderField::Title))?;
        Self::fixed_string(cursor, HeaderField::Title, len, &mut header.title)?;
        if let Some(lmdb_file) = &mut header.lmdb_file {
            let len = cursor.string_len().map_err(at(HeaderField::LmdbFile))?;
            *lmdb_file = cursor.string_body(len).map_err(at(HeaderField::LmdbFile))?;
        }
        let len = cursor.string_len().map_err(at(HeaderField::Date))?;
        Self::fixed_string(cursor, HeaderField::Date, len, &mut header.date)?;
        header.num_oids = cursor.be_u32().map_err(at(HeaderField::NumOids))?;
        header.volume_length = cursor.broken_u64().map_err(at(HeaderField::VolumeLength))?;
        header.max_length = cursor.be_u32().map_err(at(HeaderField::MaxLength))?;
        Ok(())
    }

    /// Reads into `value` the `len` bytes of the string `field` at the cursor, which NCBI cuts
    /// at its first NUL. When they pass the mapping, `value` is the bytes inside it up to a NUL
    /// there, which is the value NCBI uses (`HeaderPast::cut`), if one lies there.
    fn fixed_string<S: Source + ?Sized>(
        cursor: &mut Cursor<'_, S>,
        field: HeaderField,
        len: usize,
        value: &mut Vec<u8>,
    ) -> Result<(), FieldFault> {
        let file_len = cursor.source.file_len();
        match cursor.string_body(len) {
            Ok(read) => {
                *value = read;
                Ok(())
            }
            Err(fault @ ReadFault::PastEnd { .. }) => {
                let cut = cursor.up_to_nul().map_err(FieldFault::Error)?;
                let known = cut.is_some();
                if let Some(cut) = cut {
                    *value = cut;
                }
                Err(FieldFault::of(field, known, fault, file_len))
            }
            Err(error) => Err(FieldFault::of(field, false, error, file_len)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:175-235
    // NCBI computes where the three arrays start (four bytes for each sequence and four more in
    // each, in `Uint4`, which wraps for a count of 2^30 - 1 or more) and reads none of them: an
    // entry is read where an OID needs it (`IndexFile::entries_at`). NCBI BLAST+ 2.17.0 with the
    // arrays past the page of a file of one page: 0 sequences, every program completes; 2
    // sequences, `blastdbcmd -info` and `-list` and `blastdb_aliastool` complete and the readers
    // of a sequence fault or not from run to run (line RG item T8k).
    /// The values before the arrays and where the arrays start, which are not read here.
    fn parse_fixed<S: Source + ?Sized>(
        source: &S,
        seqtype: SeqType,
        path: &Path,
    ) -> Result<Fixed, SeqDbError> {
        let format = |message: &str| SeqDbError::Format {
            path: path.to_path_buf(),
            message: message.to_string(),
        };
        let mut cursor = Cursor {
            source,
            pos: 0,
            path,
        };
        let Header {
            version,
            db_seqtype,
            volume_number,
            title,
            lmdb_file,
            date,
            num_oids,
            volume_length,
            max_length,
            past,
        } = Self::read_header(&mut cursor, path)?;
        // Only the tests look at the version and the volume number.
        #[cfg(not(test))]
        let _ = (version, volume_number);

        let file_seqtype = if db_seqtype == 1 {
            SeqType::Protein
        } else {
            SeqType::Nucleotide
        };
        if file_seqtype != seqtype {
            return Err(format("Error: requested sequence type does not match DB."));
        }
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:206-212
        // NCBI computes the bytes of an array in `Uint4`, four for each sequence and four more (a
        // defined wrap for a count of 2^30 - 1 or more: 4 bytes for 2^31, none for 2^32 - 1), and
        // the arrays start where those bytes put them. A count of 2^31 or more is negative as
        // NCBI's `int` (`IndexFile::ncbi_num_oids`): its volume holds no OID, and no entry is
        // read (NCBI BLAST+ 2.17.0 with 2^31 and 2^32 - 1: line RG item T8m).
        let region_bytes = u64::from(num_oids.wrapping_add(1).wrapping_mul(4));
        // Past a read that passed the mapping the arrays start past it too: no entry of them lies
        // inside the mapping (`entries_at` refuses every one).
        let hdr_at = match &past {
            Some(past) => past.at + past.wanted,
            None => cursor.pos,
        };
        let seq_at = hdr_at + region_bytes;
        let amb_at = match seqtype {
            SeqType::Nucleotide => seq_at + region_bytes,
            SeqType::Protein => 0,
        };
        Ok(Fixed {
            #[cfg(test)]
            version,
            #[cfg(test)]
            volume_number,
            title,
            lmdb_file,
            date,
            num_oids,
            volume_length,
            max_length,
            past,
            layout: ArrayLayout {
                path: path.to_path_buf(),
                hdr_at,
                seq_at,
                amb_at,
                file_len: source.file_len(),
                mapped_len: source.len(),
            },
        })
    }

    fn with_offsets(fixed: Fixed, seqtype: SeqType, offsets: Offsets) -> Self {
        Self {
            #[cfg(test)]
            version: fixed.version,
            seqtype,
            #[cfg(test)]
            volume_number: fixed.volume_number,
            title: fixed.title,
            lmdb_file: fixed.lmdb_file,
            date: fixed.date,
            num_oids: fixed.num_oids,
            volume_length: fixed.volume_length,
            max_length: fixed.max_length,
            past: fixed.past,
            layout: fixed.layout,
            offsets,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:134-236
    // NCBI maps the index file (zeros to the end of the last 4 KiB page) and does not validate
    // offset monotonicity at open: non-ascending offsets are handled at sequence/header read time.
    /// Parses the bytes of an index file opened as `seqtype`, and holds its arrays: the entries
    /// of each that lie inside the mapping of the file (`IndexFile::entries_at` refuses the
    /// others).
    pub fn parse(bytes: &[u8], seqtype: SeqType, path: &Path) -> Result<Self, SeqDbError> {
        let mapped = MappedSlice(bytes);
        let fixed = Self::parse_fixed(&mapped, seqtype, path)?;
        let region = u64::from(fixed.num_oids) + 1;
        let array = |at: u64| -> Result<Arc<[u32]>, SeqDbError> {
            let held = (mapped.len().saturating_sub(at) / 4).min(region) as usize;
            let mut raw = vec![0u8; 4 * held];
            mapped.read_at(&mut raw, at)?;
            Ok(raw
                .chunks_exact(4)
                .map(|raw| u32::from_be_bytes([raw[0], raw[1], raw[2], raw[3]]))
                .collect())
        };
        let held = HeldOffsets {
            hdr: array(fixed.layout.hdr_at)?,
            seq: array(fixed.layout.seq_at)?,
            amb: match seqtype {
                SeqType::Nucleotide => array(fixed.layout.amb_at)?,
                SeqType::Protein => Arc::new([]),
            },
        };
        Ok(Self::with_offsets(fixed, seqtype, Offsets::Held(held)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:134-236
    // NCBI maps the index file and reads an offset where it needs one (`x_GetHdr()[oid]`, cited
    // at `header_range`). LOSAT reads the fixed part when it opens the file (zero-filling the
    // last 4 KiB mapped page) and then the ranges of the arrays it needs with positioned reads.
    /// EXPERIMENT (LOSAT_X_DBIDXREAD): opens the index file `file` as `seqtype`, the arrays left
    /// in the file. The errors are those of `parse`. The header is read from the first bytes of
    /// the file, which one read takes (`Front`).
    pub fn open(file: DbFile, seqtype: SeqType) -> Result<Self, SeqDbError> {
        let file = file.zero_pad_last_page();
        let fixed = Self::parse_fixed(&Front::read(Mapped(&file)), seqtype, file.path())?;
        Ok(Self::with_offsets(
            fixed,
            seqtype,
            Offsets::Read(ReadOffsets { file }),
        ))
    }

    /// Opens the index file at `path` as a volume opens it (`Volume::open`, and the clone of
    /// its index file at its first read of the arrays): read in OID order, its last 4 KiB page
    /// read as zeros past the end of the file.
    pub(super) fn open_file(path: &Path) -> Result<DbFile, SeqDbError> {
        Ok(DbFile::open(path)?.read_in_order().zero_pad_last_page())
    }

    #[cfg(test)]
    pub(super) fn open_checked(
        file: DbFile,
        seqtype: SeqType,
        _chunk_entries: usize,
    ) -> Result<Self, SeqDbError> {
        Self::open(file, seqtype)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:604-624
    // NCBI reads an entry through the pointer of the file's mapping at the array's start, with no
    // bound: an entry past the last page of the mapping is read from whatever memory follows.
    /// The offset in the file of the entries `first..first + count` of `region`, which lie
    /// inside the array. Entries that pass the mapping of the file are refused
    /// ([`past_mapping`]): what NCBI reads there, or whether it faults, depends on its memory.
    fn entries_at(&self, region: Region, first: usize, count: usize) -> Result<u64, SeqDbError> {
        // The count of entries is not known past the mapping either.
        self.require(HeaderField::NumOids)?;
        let entries = match (region, self.seqtype) {
            (Region::Ambiguity, SeqType::Protein) => 0,
            _ => u64::from(self.num_oids) + 1,
        };
        assert!(
            first as u64 <= entries && count as u64 <= entries - first as u64,
            "index entries {first}..{} outside the {entries} of the array",
            first + count
        );
        let layout = &self.layout;
        let at = match region {
            Region::Header => layout.hdr_at,
            Region::Sequence => layout.seq_at,
            Region::Ambiguity => layout.amb_at,
        } + 4 * first as u64;
        let wanted = 4 * count as u64;
        if wanted > 0 && at + wanted > layout.mapped_len {
            return Err(past_mapping(
                &layout.path,
                "offset arrays",
                wanted,
                at,
                layout.file_len,
                layout.mapped_len,
            ));
        }
        Ok(at)
    }

    /// Fills `out` with the entries `first..first + out.len()` of `region` (`entries_at`).
    #[inline]
    fn read_words(
        &self,
        region: Region,
        first: usize,
        out: &mut [u32],
        scratch: &mut Vec<u8>,
    ) -> Result<(), SeqDbError> {
        let at = self.entries_at(region, first, out.len())?;
        if out.is_empty() {
            return Ok(());
        }
        // The volume's own file (the search's reads, `Volume::x_read_block_end`) is read here;
        // the held arrays and a clone's file in one call out of line. A third arm here (the
        // clone's call, 8 arguments) made this function too large for LLVM to inline into
        // `word` and `pair` and from them into the search's loop; with one call in place of the
        // held arm it is as large as it was before clones opened their own file.
        match &self.offsets {
            Offsets::Read(read) => read_file_words(&read.file, at, out, scratch),
            Offsets::Held(_) | Offsets::ReadAgain(_) => {
                self.read_words_apart(region, first, at, out, scratch)
            }
        }
    }

    /// [`IndexFile::read_words`] out of line, for the entries at `at` (`entries_at`): from the
    /// held arrays (`LOSAT_X_DBIDXREAD=0`), from a clone's file, which its first read opens,
    /// or from the volume's own file.
    #[inline(never)]
    fn read_words_apart(
        &self,
        region: Region,
        first: usize,
        at: u64,
        out: &mut [u32],
        scratch: &mut Vec<u8>,
    ) -> Result<(), SeqDbError> {
        match &self.offsets {
            Offsets::Held(held) => {
                out.copy_from_slice(&held.get(region)[first..first + out.len()]);
                Ok(())
            }
            Offsets::Read(read) => read_file_words(&read.file, at, out, scratch),
            Offsets::ReadAgain(again) => again.read_words(&self.layout.path, at, out, scratch),
        }
    }

    /// The error of an index offset range that cannot be read as ascending sequence or ambiguity
    /// bounds (`Volume::block_bytes`, `Volume::x_read_block_end`, `Volume::read_block`).
    fn changed(&self, region: Region, first: usize, count: usize) -> SeqDbError {
        let path = match &self.offsets {
            Offsets::Read(_) | Offsets::ReadAgain(_) => self.layout.path.clone(),
            Offsets::Held(_) => std::path::PathBuf::new(),
        };
        SeqDbError::Format {
            path,
            message: format!(
                "{region:?} offsets {first}..{} are not in ascending order",
                first + count
            ),
        }
    }

    /// The error of `changed` for the sequence offsets `first..first + count`.
    pub(super) fn sequence_changed(&self, first: u32, count: usize) -> SeqDbError {
        self.changed(Region::Sequence, first as usize, count)
    }

    /// The error of `changed` for the ambiguity offsets `first..first + count`.
    pub(super) fn ambiguity_changed(&self, first: u32, count: usize) -> SeqDbError {
        self.changed(Region::Ambiguity, first as usize, count)
    }

    /// The entries `first..first + count` of `region`, checked (`entries_at`) before they are
    /// allocated.
    fn words(&self, region: Region, first: u32, count: usize) -> Result<Vec<u32>, SeqDbError> {
        self.entries_at(region, first as usize, count)?;
        let mut out = vec![0u32; count];
        self.read_words(region, first as usize, &mut out, &mut Vec::new())?;
        Ok(out)
    }

    fn pair(&self, region: Region, first: u32) -> Result<(u64, u64), SeqDbError> {
        let mut out = [0u32; 2];
        self.read_words(region, first as usize, &mut out, &mut Vec::new())?;
        Ok((u64::from(out[0]), u64::from(out[1])))
    }

    fn word(&self, region: Region, at: u32) -> Result<u32, SeqDbError> {
        let mut out = [0u32; 1];
        self.read_words(region, at as usize, &mut out, &mut Vec::new())?;
        Ok(out[0])
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:664-669
    /// Byte range of the header (`Blast-def-line-set`) of `oid` in the header file.
    pub fn header_range(&self, oid: u32) -> Result<(u64, u64), SeqDbError> {
        self.pair(Region::Header, oid)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:671-681
    /// Byte range of the sequence data of `oid` in the sequence file. For a
    /// protein the range includes the NUL byte that follows the residues; for
    /// a nucleotide it ends where the ambiguity data start.
    pub fn sequence_range(&self, oid: u32) -> Result<(u64, u64), SeqDbError> {
        match self.seqtype {
            SeqType::Protein => self.pair(Region::Sequence, oid),
            SeqType::Nucleotide => {
                let (start, ambiguity) = self.nucleotide_words(oid)?;
                Ok((u64::from(start), u64::from(ambiguity)))
            }
        }
    }

    /// The sequence offset and the ambiguity offset of nucleotide `oid` as stored (the 32-bit
    /// words of [`IndexFile::sequence_range`]), read in NCBI's order: the sequence offset first.
    pub(super) fn nucleotide_words(&self, oid: u32) -> Result<(u32, u32), SeqDbError> {
        let start = self.word(Region::Sequence, oid)?;
        Ok((start, self.word(Region::Ambiguity, oid)?))
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:651-662
    /// Byte range of the ambiguity data of `oid` (nucleotide volumes only).
    #[cfg(test)]
    pub fn ambiguity_range(&self, oid: u32) -> Result<Option<(u64, u64)>, SeqDbError> {
        Ok(self
            .ambiguity_words(oid)?
            .map(|(start, end)| (u64::from(start), u64::from(end))))
    }

    /// The ambiguity range of `oid` as stored (`ambiguity_range`).
    #[cfg(test)]
    pub(super) fn ambiguity_words(&self, oid: u32) -> Result<Option<(u32, u32)>, SeqDbError> {
        match self.seqtype {
            SeqType::Protein => Ok(None),
            SeqType::Nucleotide => Ok(Some((
                self.word(Region::Ambiguity, oid)?,
                self.word(Region::Sequence, oid + 1)?,
            ))),
        }
    }

    /// Offset in the sequence file where the data of `oid` start; `oid` may be
    /// `num_oids`, which gives the end of the last sequence's data.
    pub fn sequence_start(&self, oid: u32) -> Result<u64, SeqDbError> {
        Ok(u64::from(self.word(Region::Sequence, oid)?))
    }

    /// The sequence start offsets of `first..=end` (`end` may be `num_oids`): the starts of
    /// the sequences `first..end` and the end of the last one's data.
    pub fn sequence_offsets(&self, first: u32, end: u32) -> Result<Vec<u32>, SeqDbError> {
        self.words(Region::Sequence, first, (end - first) as usize + 1)
    }

    /// The ambiguity start offsets of the sequences `first..end` (empty for protein).
    pub fn ambiguity_offsets(&self, first: u32, end: u32) -> Result<Vec<u32>, SeqDbError> {
        match self.seqtype {
            SeqType::Protein => Ok(Vec::new()),
            SeqType::Nucleotide => self.words(Region::Ambiguity, first, (end - first) as usize),
        }
    }

    /// The header start offsets of `first..=end` (`end` may be `num_oids`): the starts of the
    /// headers of the sequences `first..end` and the end of the last one's.
    pub fn header_offsets(&self, first: u32, end: u32) -> Result<Vec<u32>, SeqDbError> {
        self.words(Region::Header, first, (end - first) as usize + 1)
    }

    /// The sequence start offsets, `num_oids + 1` entries, when the arrays are held
    /// (`parse`, `LOSAT_X_DBIDXREAD=0`) and none of them passes the mapping of the file.
    pub(super) fn held_sequence_offsets(&self) -> Option<&[u32]> {
        match &self.offsets {
            Offsets::Held(held) if held.seq.len() as u64 == u64::from(self.num_oids) + 1 => {
                Some(&held.seq[..])
            }
            Offsets::Held(_) | Offsets::Read(_) | Offsets::ReadAgain(_) => None,
        }
    }

    /// Whether the arrays are held in memory (`parse`) rather than read from the file.
    pub fn holds_offsets(&self) -> bool {
        matches!(self.offsets, Offsets::Held(_))
    }

    /// Whether `field` of the header and every field before it hold what NCBI reads (not past
    /// NCBI's mapping of the file, `HeaderPast`): else the refusal of the first read of the header
    /// that passed the mapping ([`past_mapping`]), the one refusal of every reader that needs a
    /// field from there on.
    pub(crate) fn require(&self, field: HeaderField) -> Result<(), SeqDbError> {
        match &self.past {
            Some(past) => past.require(field, &self.layout.path),
            None => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:175-206
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:217-233
    /// What opening the database needs of this volume's header: the fields up to `uses` (`None`:
    /// none past the volume number; a database opened for its searches, its counts or its
    /// sequences needs the total length, `HeaderField::VolumeLength`) and, in version 5, the name
    /// of the LMDB file, which NCBI's open compares across the volumes.
    pub(crate) fn require_open(&self, uses: Option<HeaderField>) -> Result<(), SeqDbError> {
        let lmdb = self.lmdb_file.is_some().then_some(HeaderField::LmdbFile);
        match uses.max(lmdb) {
            Some(field) => self.require(field),
            None => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:557-560
    /// `CSeqDBIdxFile::GetMaxLength`: the stored length of the longest sequence, refused
    /// where it lies past NCBI's mapping of the file (`require`).
    pub(crate) fn max_length(&self) -> Result<u32, SeqDbError> {
        self.require(HeaderField::MaxLength)?;
        Ok(self.max_length)
    }

    /// `CSeqDBIdxFile::GetNumOIDs`: the stored count as NCBI's `int` (the free `ncbi_num_oids`).
    pub fn ncbi_num_oids(&self) -> i32 {
        ncbi_num_oids(self.num_oids)
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:544-548
/// The stored count of sequences `stored` as NCBI's `int` (`CSeqDBIdxFile::GetNumOIDs`),
/// negative for a count of 2^31 or more.
fn ncbi_num_oids(stored: u32) -> i32 {
    stored as i32
}

#[cfg(test)]
#[path = "index_tests.rs"]
mod tests;
