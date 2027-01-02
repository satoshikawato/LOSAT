//! Reader of NCBI BLAST databases (the volume layout that makeblastdb writes,
//! format versions 4 and 5).
//!
//! NCBI's reader is `c++/src/objtools/blast/seqdb_reader/` (CSeqDB). This
//! module reads the same files with positioned reads instead of memory
//! mapping, and hands out sequences in blocks: contiguous ranges of ordinal
//! ids whose bytes are read with one call.
//!
//! Read: the index file (`.pin` / `.nin`), the sequence file (`.psq`:
//! NCBIstdaa; `.nsq`: 2-bit bases followed by ambiguity data), the header
//! file (`.phr` / `.nhr`: title and `gnl|BL_ORD_ID|n` with `deflines`, every
//! member and Seq-id with `defline_set`), and alias files (`.pal` / `.nal`:
//! `TITLE` and `DBLIST`).
//!
//! Not read: the LMDB file and the id and taxonomy files of version 5, the
//! ISAM files of `-parse_seqids`, column files (mask data and user columns: the
//! mask reader of `losat blastdbcmd` opens them on first use, see [`mask`]; LOSAT's
//! searches never do, as NCBI's do not without a database mask, whose options
//! LOSAT refuses), group alias files, and alias keys that filter
//! sequences or replace the totals. A database
//! that needs one of these to give NCBI's result is rejected with
//! [`SeqDbError::Unsupported`]; the version 5 files that only serve lookups
//! by id or taxonomy are left unread. The LMDB file of a version 5 database
//! must exist, as for NCBI, but its contents are not checked.
//!
//! EXPERIMENT (LOSAT_X_DBIDXREAD, in the strict set): an index file stays open
//! after it is checked, and the ranges of its offset arrays that a block, a
//! header or a planned block needs are read by position, so the arrays take
//! no memory (NCBI maps the file). Without the switch the arrays are held
//! (4 bytes per sequence each).
//!
//! A search program opens the database named by its `-db` with
//! [`SeqDb::open_in`] and a [`SearchPath`]: the name is looked for as NCBI
//! BLAST+ looks for it (current directory, `BLASTDB`, the registry value
//! `[BLAST] BLASTDB`). [`SeqDbError::ncbi_message`] tells NCBI's own errors,
//! which a search program reports as `BLAST Database error: <text>` with exit
//! status 2, from LOSAT's refusals.

pub mod alias;
pub mod column;
pub mod date;
pub(crate) mod db_use;
pub mod file;
pub mod filter;
pub(crate) mod find;
pub mod gi_mask;
pub mod header;
pub(crate) mod held;
pub(crate) mod id_list;
pub mod index;
pub mod isam;
pub mod isam_num;
pub mod lmdb_read;
pub mod lookup;
pub mod mask;
pub(crate) mod oid_list;
pub(crate) mod oid_mask;
pub(crate) mod rps;
pub mod seqidlist;
pub mod tax_files;
pub mod tax_sqlite;
pub mod taxdb;

/// Result of reading a [`SequenceBlock`].
pub type SeqBlockResult = Result<SequenceBlock, SeqDbError>;
pub mod volume;

pub(crate) use db_use::{DbUse, TaxonomyRead};
pub use filter::{DbList, GiList, ListWarning, PigList, SeqidList, TaxidList};
pub(crate) use filter::{DbSequence, Oid, OidMap};

#[cfg(test)]
mod blob_cache_tests;
#[cfg(test)]
pub(crate) mod damaged_files_tests;
#[cfg(any(test, losat_fuzz))]
pub(crate) mod exercise_tests;
#[cfg(test)]
mod gi_mask_damaged_tests;
#[cfg(test)]
mod mask_tests;
// The count of the files that a search opens whatever its hits against those that the reads of a
// database open, on Linux, in a child process of its own.
#[cfg(all(test, target_os = "linux"))]
mod on_demand_files_tests;
#[cfg(test)]
pub(crate) mod seqid_taxid_damaged_tests;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod x_dbidxread_tests;

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU8};
use std::sync::OnceLock;

use crate::ncbi_exception::ThrowSite;
use crate::seqid::model::ObjectId;
use crate::seqid::{DeflineSet, ParsedSeqId};
use crate::utils::os_bytes::{path_from_bytes, path_of_bytes};

pub use alias::SearchPath;
pub use column::ColumnBlock;
pub use header::Defline;
pub(crate) use mask::MaskChoice;
pub use mask::{BlockMasks, MaskAlgorithm, MaskAlgorithms, MaskBlock, MaskRanges, NameMaskError};
pub use volume::{loader_end, loader_slices, na8_runs_descend, na8_slice_codes};
pub(crate) use volume::{
    ncbi_nucleotide_length, ncbi_protein_length, ncbi_whole_bytes, XPooledBlock,
};
pub use volume::{
    AmbiguityReach, AmbiguityRun, BasePieces, CheckedBlock, NucleotideAmbiguity, RebuildDna,
    SequenceBlock, Volume, VolumeHeader, XDeferred, XListedLetters, XStageBlock,
};
#[cfg(test)]
pub use volume::{BLASTNA_SENTINEL, FENCE_SENTRY};

/// The most offsets per read of `BlockLister` (64 KiB).
const X_LIST_ENTRIES: usize = 1 << 14;

/// The offsets of the first read of `BlockLister` in a volume (4 KiB, as `next_block` reads).
const X_LIST_FIRST_ENTRIES: usize = 1 << 10;

/// EXPERIMENT (LOSAT_X_DBIDXREAD): how the volumes read their index files.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum XDbIdxRead {
    /// The whole file is read and the offset arrays are held (`IndexFile::parse`).
    Off,
    /// The arrays are read from the open file where they are needed (`IndexFile::open`).
    On,
}

// No NCBI counterpart: reads the LOSAT_X_DBIDXREAD switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_DBIDXREAD): a strict-set switch, on unless it is `0`.
pub(crate) fn x_dbidxread() -> XDbIdxRead {
    static MODE: OnceLock<XDbIdxRead> = OnceLock::new();
    *MODE.get_or_init(|| {
        if crate::utils::xswitch::on("LOSAT_X_DBIDXREAD") {
            XDbIdxRead::On
        } else {
            XDbIdxRead::Off
        }
    })
}

// No NCBI counterpart: reads the LOSAT_X_BPDBKEEP switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPDBKEEP): a strict-set switch, on unless it is `0`
/// (`algorithm/blastp/blast_engine/database/x_db_keep.rs`).
pub(crate) fn x_bp_db_keep() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPDBKEEP"))
}

/// EXPERIMENT (LOSAT_X_DBIDXREAD): the most sequences of a range of
/// `SeqDb::header_ranges` that the checks of every title read at once.
pub const HEADER_RANGE_SEQS: u32 = 1024;

/// EXPERIMENT (LOSAT_X_DBIDXREAD): the most bytes of the header file that
/// `SeqDb::visit_deflines` reads at once (one longer record alone).
const HEADER_PIECE_BYTES: u64 = 1 << 20;

/// EXPERIMENT (LOSAT_X_BPDBKEEP): `HEADER_PIECE_BYTES` with the switch (64 KiB): the reads stay
/// below glibc's first mmap threshold (128 KiB), so that freeing them does not raise it (a range
/// of 1,024 UniRef50 headers is about 190 KiB). The size changes nothing but the number of reads.
const X_KEEP_HEADER_PIECE_BYTES: u64 = 1 << 16;

/// EXPERIMENT (LOSAT_X_BPDBKEEP): the header piece size (`X_KEEP_HEADER_PIECE_BYTES` with the
/// switch).
fn header_piece_bytes() -> u64 {
    if x_bp_db_keep() {
        X_KEEP_HEADER_PIECE_BYTES
    } else {
        HEADER_PIECE_BYTES
    }
}

/// Sequence type of a database.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqType {
    Protein,
    Nucleotide,
}

impl SeqType {
    /// First letter of the file extensions: `p` or `n`.
    pub fn letter(self) -> &'static str {
        match self {
            SeqType::Protein => "p",
            SeqType::Nucleotide => "n",
        }
    }

    /// The word NCBI's messages use.
    pub fn name(self) -> &'static str {
        match self {
            SeqType::Protein => "protein",
            SeqType::Nucleotide => "nucleotide",
        }
    }
}

/// The `SEQDB_FILE_ASSERT` site that raised a [`SeqDbError::Integrity`]: its asserted expression
/// and source location (`SeqDB_FileIntegrityAssert`, `seqdbcommon.cpp:2255-2262`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeqDbAssert {
    pub cond: &'static str,
    pub file: &'static str,
    pub line: u32,
}

impl SeqDbAssert {
    /// The exception thrown from `SeqDB_ThrowException` (`seqdbatlas.cpp:77`), whose text NCBI
    /// writes as `Validation failed: [<cond>] at <NCBI_BUILD_ROOT>/<file>:<line>`: in LOSAT's
    /// words `Validation failed: ` and `check`, the check in words (the site's sentence,
    /// [`SeqDbError::Integrity`]'s message), or NCBI's text where the word table holds LOSAT's
    /// words for it (`crate::wording`, the check whose text a frozen file of NCBI's holds), which
    /// the report maps (`NcbiException::what`).
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2255-2262
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:70-82
    pub(crate) fn exception(self, check: &str) -> crate::ncbi_exception::NcbiException {
        let ncbi = format!(
            "Validation failed: [{}] at {}/{}:{}",
            self.cond,
            crate::ncbi_exception::NCBI_BUILD_ROOT,
            self.file,
            self.line
        );
        let message = match crate::wording::internal_names_text(&ncbi) {
            std::borrow::Cow::Owned(_) => ncbi,
            std::borrow::Cow::Borrowed(_) => format!("Validation failed: {check}"),
        };
        crate::ncbi_exception::NcbiException::new(
            seqdb_site(
                "src/objtools/blast/seqdb_reader/seqdbatlas.cpp",
                77,
                "BLASTDB::ncbi::SeqDB_ThrowException",
            ),
            message,
        )
    }
}

/// Error of the database reader.
///
/// [`SeqDbError::ncbi_message`] says whether an error is one that NCBI BLAST+
/// raises too, and with which text.
#[derive(Debug)]
pub enum SeqDbError {
    /// A database, volume or file was not found, or no database was named.
    /// The message is the text of NCBI's exception, as bytes: a name it holds keeps the bytes
    /// of NCBI's `std::string` (a seqid list's word, an LMDB file's name that is not UTF-8:
    /// probes R3 and R8 of line LIB-B).
    NotFound(Vec<u8>),
    /// A file that exists could not be opened.
    Open {
        path: PathBuf,
        source: std::io::Error,
    },
    /// The operating system failed to tell the length of a file that it opened.
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    /// The operating system failed to read the first byte of a file of `len` bytes where it was
    /// opened (`file::DbFile::open`): what NCBI meets where it maps the file
    /// ([`SeqDbError::ncbi_message`]).
    Map {
        path: PathBuf,
        len: u64,
        source: std::io::Error,
    },
    /// The operating system failed to read bytes of a file after its first byte was read where
    /// it was opened (a file that a disk or the network stopped giving, a file that became
    /// shorter): where NCBI reads mapped bytes that the system no longer gives and ends by
    /// SIGBUS. LOSAT's own error ("cannot be read"; line WQA D18, 2026-11-21).
    Read {
        path: PathBuf,
        source: std::io::Error,
    },
    /// A file is not a valid database file.
    Format { path: PathBuf, message: String },
    /// A list of volumes of both version 4 and version 5 (`CSeqDBLMDBSet`): NCBI's text
    /// [`MIXED_VERSIONS`], from one of two throws, which the volume `path`, the first whose
    /// version is not the first volume's, chooses: a version 4 volume after version 5 ones
    /// (`version4_after_version5`), or a version 5 volume after version 4 ones.
    MixedVersions {
        path: PathBuf,
        version4_after_version5: bool,
    },
    /// A file fails one of the integrity checks of NCBI's reader (`SEQDB_FILE_ASSERT`, a
    /// `CSeqDBException` whose text names a line of NCBI's source): LOSAT's words, its NCBI
    /// assert site when known ([`SeqDbError::integrity_exception`]), and NCBI's text where NCBI's
    /// search replaces it ([`SeqDbError::ncbi_search_message`]).
    Integrity {
        path: PathBuf,
        message: String,
        assert: Option<SeqDbAssert>,
    },
    /// A valid database that needs something LOSAT does not read.
    Unsupported { path: PathBuf, message: String },
    /// A file that NCBI BLAST+ crashes on where it reads it (an ISAM whose header does not fit its
    /// files, as an empty `.psi` or `.psd`: NCBI's constructor reads its index bounds whatever
    /// `x_InitSearch` returned, `isam_num::NumericIsam::open_volume`; probe I of line BDC, review 4
    /// of line DBID loadord), which LOSAT refuses as an `Unsupported` database: the text of one
    /// whose message is `message` followed by [`NCBI_CRASHES_ON_IT`]
    /// ([`SeqDbError::ncbi_crashes`]).
    NcbiCrashes { path: PathBuf, message: String },
    /// An exception that NCBI's reader throws and whose report LOSAT does not give (the
    /// `CSeqIdException` of NCBI's simplification of a seqid list's id,
    /// `SeqDB_SimplifyAccession`): LOSAT's refusal wherever a program reports it, in the words of an
    /// `Unsupported` database; a caller that catches every exception of NCBI's (the alias file
    /// writer's catch of any exception, `writedb::alias_file`) takes it for NCBI's failure
    /// ([`SeqDbError::ncbi_throws`]).
    NcbiThrows { path: PathBuf, message: String },
    /// A lookup that reads a record of an empty `taxdb.btd` (`taxdb::TaxDb::lookup`), which NCBI
    /// BLAST+ maps as a null pointer and crashes reading: LOSAT's refusal in the words of an
    /// `Unsupported` database. The variant, not the text, says that NCBI crashes there, so that a
    /// search program refuses the lookup of a query batch's loads where NCBI's run ends, after
    /// the reports of the batches before (`algorithm::common::database::batch_loads_error`).
    TaxdbNullMap { path: PathBuf, message: String },
    /// A `CSeqDBException` of the code `eMemoryMappingFailure` whose message is NCBI's (an OID
    /// list file of an alias file's `OIDLIST` that is not a file, `oid_list::OidListError`; the
    /// GI-mask data file of a volume that is not found, `gi_mask::GiMaskFiles::open`): a
    /// search program reports `Database memory map file error - <message>`
    /// ([`SeqDbError::ncbi_message`]), blastdbcmd the message alone
    /// ([`SeqDbError::ncbi_request_message`]).
    MemoryMap(Vec<u8>),
    /// A request outside the database (ordinal id, block range).
    Range(String),
    /// A LOSAT internal error: a caller asked for what it did not read (a sequence outside the
    /// block of masks it read, `mask::MaskBlock`). LOSAT's words, never a database error of
    /// NCBI's ([`SeqDbError::ncbi_message`] is `None`).
    Internal(String),
    /// An exception of NCBI's C++ Toolkit that is not a `CSeqDBException`: the
    /// `CStringException` of an alias file value that does not convert (`alias::walk_totals`,
    /// `alias::compute_masks`), or the `CTimeException` of a volume's date ([`SeqDb::date`]).
    /// NCBI's programs report it as `Error: <what()>` with exit status 255
    /// ([`SeqDbError::ncbi_exception`]).
    Ncbi(crate::ncbi_exception::NcbiException),
    /// A file of the taxonomy database (`taxdb.bti`, `taxdb.btd`) that does not open or whose
    /// first byte cannot be read (`taxdb::TaxDb::open`), with the system's text `reason`: NCBI's
    /// taxonomy file object throws `CMemoryFile`'s exception `exception`
    /// ([`SeqDbError::memory_file_exception`]) at every name lookup of the run, and so does every
    /// load of a database sequence with a positive taxid (line WQA D18b, 2026-11-21). Where
    /// nothing catches it, NCBI's programs report it as `Error: <what()>` with exit status 255
    /// ([`SeqDbError::ncbi_exception`]). The exception is boxed: the error stays small.
    TaxdbThrows {
        path: PathBuf,
        reason: String,
        exception: Box<crate::ncbi_exception::NcbiException>,
    },
}

impl std::fmt::Display for SeqDbError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SeqDbError::NotFound(message) | SeqDbError::MemoryMap(message) => {
                f.write_str(&String::from_utf8_lossy(message))
            }
            SeqDbError::Range(message) | SeqDbError::Internal(message) => f.write_str(message),
            SeqDbError::Open { path, source } | SeqDbError::Io { path, source } => {
                write!(f, "{}: {}", path.display(), source)
            }
            SeqDbError::Map { path, source, .. } | SeqDbError::Read { path, source } => {
                write!(f, "{} cannot be read: {}", path.display(), source)
            }
            SeqDbError::Format { path, message } | SeqDbError::Integrity { path, message, .. } => {
                write!(f, "{}: {}", path.display(), message)
            }
            SeqDbError::MixedVersions { path, .. } => {
                write!(f, "{}: {MIXED_VERSIONS}", path.display())
            }
            SeqDbError::Unsupported { path, message }
            | SeqDbError::TaxdbNullMap { path, message }
            | SeqDbError::NcbiThrows { path, message } => {
                if path.as_os_str().is_empty() {
                    write!(f, "unsupported database: {message}")
                } else {
                    write!(f, "{}: unsupported database: {}", path.display(), message)
                }
            }
            SeqDbError::NcbiCrashes { path, message } => write!(
                f,
                "{}: unsupported database: {} {NCBI_CRASHES_ON_IT}",
                path.display(),
                message
            ),
            SeqDbError::Ncbi(exception) => {
                f.write_str(String::from_utf8_lossy(&exception.what()).trim_end())
            }
            SeqDbError::TaxdbThrows { path, reason, .. } => {
                write!(f, "{} cannot be opened: {reason}", path.display())
            }
        }
    }
}

/// The text of LOSAT's refusal of an id list or alias filter over a database with a volume of
/// 2^31 sequences or more where NCBI BLAST+ 2.17.0 crashes, runs out of memory, or writes outside
/// its OID bit set (`PD-LOSAT-NCBI-DEFECTS`, rule 3).
pub(crate) const NEGATIVE_OID_LIST_REFUSAL: &str = "an id list or alias filter over a database \
    with a volume of 2^31 sequences or more reaches a negative OID or goes outside the OID bit set";

/// The end of the text of LOSAT's refusal of a database file that NCBI BLAST+ crashes on where it
/// reads it ([`SeqDbError::NcbiCrashes`]).
pub const NCBI_CRASHES_ON_IT: &str = "(NCBI crashes on it)";

impl SeqDbError {
    /// Replaces the host folder prefix `host` with NCBI's database folder prefix `shown` in any
    /// path or diagnostic text carried by this error (used when locating a host-placed database in
    /// LOSAT Web so diagnostics name NCBI's `m_OutputDbName` folder rather than `/outside/N/`).
    pub(super) fn replace_path_prefix(self, host: &[u8], shown: &[u8]) -> Self {
        if host.is_empty() || host == shown {
            return self;
        }
        let map_path = |path: PathBuf| -> PathBuf {
            let bytes = crate::utils::os_bytes::path_bytes(&path);
            match bytes.strip_prefix(host) {
                Some(rest) => path_from_bytes([shown, rest].concat()),
                None => path,
            }
        };
        let map_bytes = |text: Vec<u8>| -> Vec<u8> {
            let mut out = Vec::with_capacity(text.len());
            let mut i = 0;
            while i < text.len() {
                if text[i..].starts_with(host) {
                    out.extend_from_slice(shown);
                    i += host.len();
                } else {
                    out.push(text[i]);
                    i += 1;
                }
            }
            out
        };
        match self {
            SeqDbError::NotFound(message) => SeqDbError::NotFound(map_bytes(message)),
            SeqDbError::MemoryMap(message) => SeqDbError::MemoryMap(map_bytes(message)),
            SeqDbError::Open { path, source } => SeqDbError::Open {
                path: map_path(path),
                source,
            },
            SeqDbError::Io { path, source } => SeqDbError::Io {
                path: map_path(path),
                source,
            },
            SeqDbError::Map { path, len, source } => SeqDbError::Map {
                path: map_path(path),
                len,
                source,
            },
            SeqDbError::Read { path, source } => SeqDbError::Read {
                path: map_path(path),
                source,
            },
            SeqDbError::Format { path, message } => SeqDbError::Format {
                path: map_path(path),
                message,
            },
            SeqDbError::MixedVersions {
                path,
                version4_after_version5,
            } => SeqDbError::MixedVersions {
                path: map_path(path),
                version4_after_version5,
            },
            SeqDbError::Integrity {
                path,
                message,
                assert,
            } => SeqDbError::Integrity {
                path: map_path(path),
                message,
                assert,
            },
            SeqDbError::Unsupported { path, message } => SeqDbError::Unsupported {
                path: map_path(path),
                message,
            },
            SeqDbError::NcbiThrows { path, message } => SeqDbError::NcbiThrows {
                path: map_path(path),
                message,
            },
            SeqDbError::NcbiCrashes { path, message } => SeqDbError::NcbiCrashes {
                path: map_path(path),
                message,
            },
            SeqDbError::TaxdbThrows {
                path,
                reason,
                exception,
            } => SeqDbError::TaxdbThrows {
                path: map_path(path),
                reason,
                exception,
            },
            SeqDbError::TaxdbNullMap { path, message } => SeqDbError::TaxdbNullMap {
                path: map_path(path),
                message,
            },
            other @ (SeqDbError::Range(_) | SeqDbError::Internal(_) | SeqDbError::Ncbi(_)) => other,
        }
    }

    /// A copy of the error, met again later (`oid_list::OidListError::Reader`): the system's
    /// error of an I/O failure is copied as its code, else as its kind and text.
    pub(super) fn duplicate(&self) -> SeqDbError {
        let io = |source: &std::io::Error| match source.raw_os_error() {
            Some(code) => std::io::Error::from_raw_os_error(code),
            None => std::io::Error::new(source.kind(), source.to_string()),
        };
        match self {
            SeqDbError::NotFound(message) => SeqDbError::NotFound(message.clone()),
            SeqDbError::MemoryMap(message) => SeqDbError::MemoryMap(message.clone()),
            SeqDbError::Open { path, source } => SeqDbError::Open {
                path: path.clone(),
                source: io(source),
            },
            SeqDbError::Io { path, source } => SeqDbError::Io {
                path: path.clone(),
                source: io(source),
            },
            SeqDbError::Map { path, len, source } => SeqDbError::Map {
                path: path.clone(),
                len: *len,
                source: io(source),
            },
            SeqDbError::Read { path, source } => SeqDbError::Read {
                path: path.clone(),
                source: io(source),
            },
            SeqDbError::Format { path, message } => SeqDbError::Format {
                path: path.clone(),
                message: message.clone(),
            },
            SeqDbError::MixedVersions {
                path,
                version4_after_version5,
            } => SeqDbError::MixedVersions {
                path: path.clone(),
                version4_after_version5: *version4_after_version5,
            },
            SeqDbError::Integrity {
                path,
                message,
                assert,
            } => SeqDbError::Integrity {
                path: path.clone(),
                message: message.clone(),
                assert: *assert,
            },
            SeqDbError::Unsupported { path, message } => SeqDbError::Unsupported {
                path: path.clone(),
                message: message.clone(),
            },
            SeqDbError::NcbiCrashes { path, message } => SeqDbError::NcbiCrashes {
                path: path.clone(),
                message: message.clone(),
            },
            SeqDbError::TaxdbNullMap { path, message } => SeqDbError::TaxdbNullMap {
                path: path.clone(),
                message: message.clone(),
            },
            SeqDbError::NcbiThrows { path, message } => SeqDbError::NcbiThrows {
                path: path.clone(),
                message: message.clone(),
            },
            SeqDbError::Range(message) => SeqDbError::Range(message.clone()),
            SeqDbError::Internal(message) => SeqDbError::Internal(message.clone()),
            SeqDbError::Ncbi(exception) => SeqDbError::Ncbi(exception.clone()),
            SeqDbError::TaxdbThrows {
                path,
                reason,
                exception,
            } => SeqDbError::TaxdbThrows {
                path: path.clone(),
                reason: reason.clone(),
                exception: exception.clone(),
            },
        }
    }

    /// Whether this is the error of the ordinal-id decoders for a record with a Seq-id other
    /// than the `gnl|BL_ORD_ID|n` of the sequence's own number in its volume (a database built
    /// with `-parse_seqids`; `SeqDb::read_header`).
    pub fn is_parsed_seqids(&self) -> bool {
        matches!(self, SeqDbError::Unsupported { message, .. } if message == header::PARSED_SEQIDS)
    }

    /// Whether this is NCBI's `x_GetAmbChar` error (`AMBIGUITY_DATA_ERROR`) for out-of-order
    /// nucleotide ambiguity offsets (`amb > next`).
    pub(crate) fn is_ambiguity_data_error(&self) -> bool {
        matches!(self, SeqDbError::Format { message, .. } if message == AMBIGUITY_DATA_ERROR)
    }

    /// Whether this is LOSAT's refusal of a file that NCBI BLAST+ crashes on where it reads it
    /// ([`SeqDbError::NcbiCrashes`]; review 5 of line DBID loadord, L4: the variant, not the text,
    /// says it).
    pub fn ncbi_crashes(&self) -> bool {
        matches!(self, SeqDbError::NcbiCrashes { .. })
    }

    /// Whether this is LOSAT's refusal of an exception that NCBI's reader throws
    /// ([`SeqDbError::NcbiThrows`]): the variant, not the text, says it.
    pub fn ncbi_throws(&self) -> bool {
        matches!(self, SeqDbError::NcbiThrows { .. })
    }

    /// Whether this is a file whose bytes the system does not give, in LOSAT's words: a read
    /// that fails after the file's first byte was read ([`SeqDbError::Read`], where NCBI ends by
    /// SIGBUS), or a first byte that cannot be read without NCBI's text for it
    /// ([`SeqDbError::Map`] whose [`SeqDbError::ncbi_message`] is `None`). A program reports it
    /// as LOSAT's error, not as a database that LOSAT does not read (line WQA D18 review M1,
    /// 2026-11-21).
    pub fn is_unreadable(&self) -> bool {
        match self {
            SeqDbError::Read { .. } => true,
            SeqDbError::Map { .. } => self.ncbi_message().is_none(),
            _ => false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:247-250
    // `BLAST_UNKNOWN_ERROR` is 255 (blast_app_util.hpp:161); blastdbcmd catches the exception the
    // same way (`CATCH_ALL`). NCBI's guess of a database type moves on to the nucleotide
    // database only after a `CSeqDBException` (seqdb.cpp:121-123), so not after this one.
    /// The NCBI exception of this error when it is not a database error of NCBI's: a search
    /// program or blastdbcmd writes `Error: <what()>` and ends with exit status 255.
    pub fn ncbi_exception(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        match self {
            SeqDbError::Ncbi(exception) => Some(exception),
            SeqDbError::TaxdbThrows { exception, .. } => Some(exception.as_ref()),
            _ => None,
        }
    }
}

impl std::error::Error for SeqDbError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            SeqDbError::Open { source, .. }
            | SeqDbError::Io { source, .. }
            | SeqDbError::Map { source, .. }
            | SeqDbError::Read { source, .. } => Some(source),
            _ => None,
        }
    }
}

/// seqdbvol.cpp:2361: NCBI's `x_GetAmbChar` message when a nucleotide sequence's ambiguity
/// offset exceeds the next sequence's offset (`amb > next`).
pub(crate) const AMBIGUITY_DATA_ERROR: &str = "File error: could not get ambiguity data.";

/// seqdbvolset.cpp:83: NCBI's text when the constructor of a volume throws an error that is not
/// the reader's own (`CSeqDBVolSet::CSeqDBVolSet`, its handler of any other exception): the
/// `std::length_error` of a string of an index file whose length has its bit 31 set
/// (`IndexFile::read_header`).
pub(crate) const VOLUMES_NOT_CONSTRUCTED: &str = "Error: Could not construct all volumes.";

/// What a database opened for its searches, its counts or its sequences needs of each volume's
/// index header (`index::IndexFile::require_open`): every field up to the total length (the
/// longest length is checked where it is read, `SeqDb::max_length`).
pub(crate) const OPEN_USES: Option<index::HeaderField> = Some(index::HeaderField::VolumeLength);

/// The texts of `SeqDbError::Format` that are NCBI's own: the errors NCBI
/// raises for the same file with the same words. Every other format error is
/// LOSAT's (a damaged file that NCBI reads past the end of its mapping).
const NCBI_FORMAT_MESSAGES: [&str; 18] = [
    // seqdbfile.cpp:181-185
    "Error: Not a valid version 4 or 5 database.",
    // seqdbfile.cpp:222-226
    "Error: requested sequence type does not match DB.",
    // seqdbalias.cpp:810-814
    "Illegal configuration: DB alias files are mutually recursive.",
    // seqdbvolset.cpp:76-84
    VOLUMES_NOT_CONSTRUCTED,
    // seqdbcol.cpp:220-238
    "Column file uses unknown format_version.",
    "Column file uses unknown data type.",
    "Column file uses unsupported offset size.",
    // seqdbcol.cpp:267-269, 288-290, 316-318
    "CSeqDBColumn: File format error.",
    // seqdbcol.cpp:300-302
    "CSeqDBColumn: Error; duplicate metadata key.",
    // seqdbblob.cpp:112-114, 193-195, 220-222
    "CBlastDbBlob::ReadVarInt: eof while reading integer.",
    "CBlastDbBlob::ReadString: Unterminated string.",
    "CBlastDbBlob::x_ReadRaw: hit end of data",
    // seqdbimpl.cpp:2375-2376
    "Error in stored mask algorithm description data.",
    // seqdb_lmdb.cpp:418-420, 678-680: an empty `.pos`/`.nos` or `.pot`/`.not`
    // (`tax_files::OidIndex::open`; NCBI BLAST+ 2.17.0 with -negative_seqidlist
    // and -negative_taxids: line WQA D18 review M4, probe 10 of round 2).
    "Failed to open oid-to-seqid lookup file",
    "Failed to open oid-to-taxids lookup file",
    // seqdbgimask.cpp:213-217
    "Gi-mask file uses unknown format_version.",
    // seqdbvol.cpp:2361: `x_GetAmbChar` when `amb > next`.
    AMBIGUITY_DATA_ERROR,
    // seqdbvol.cpp:1555-1557,1627-1628: `x_GetAmbigPartialSeq` / `x_GetAmbigSeq` when `base_length < 1`.
    "Error: could not get sequence or range.",
];

/// seqdblmdbset.cpp:224, 231: NCBI's text of a list of volumes of both versions
/// ([`SeqDbError::MixedVersions`]).
pub(crate) const MIXED_VERSIONS: &str = "DB list contains both Version 4 and Version 5 dbs";

/// seqdbvol.cpp:3365-3382 (the title or the counts follow). The duplicate of seqdbimpl.cpp:2456-2459,
/// whose text holds the volume's path, is a [`SeqDbError::NotFound`] of its bytes (`mask.rs`).
const NCBI_COLUMN_MESSAGE_PREFIXES: [&str; 2] = [
    "Error: duplicate column title [",
    "Error: column has wrong #oids [",
];

/// ncbifile.cpp:5893-5943: `CMemoryFile`'s text for a file it cannot open; the path, `':` and the
/// `strerror` text follow (`SeqDbError::memory_map_message`).
const MEMORY_FILE_PREFIX: &str = "CMemoryFile: Cannot memory map file '";

/// The place of a throw of NCBI's `CMemoryFile` (`CFileException::eMemoryMap`): the line and the
/// function of one of its three throws ([`memory_file_missing`],
/// [`SeqDbError::memory_file_exception`]).
const fn memory_file_site(line: u32, function: &'static str) -> ThrowSite {
    ThrowSite {
        file: "src/corelib/ncbifile.cpp",
        line,
        kind: "CFileException::eMemoryMap",
        function: Some(function),
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5735-5756
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
// `CMemoryFileMap`'s constructor throws before it opens the file when `GetFileSize()` is below 0:
// `CFile::GetLength` is -1 when `stat` fails (a missing path, the empty name) and for an entry
// that is no regular file (a directory). NCBI BLAST+ 2.17.0 writes `Error: NCBI C++ Exception:\n
// T0 "<build root>/src/corelib/ncbifile.cpp", line 5754: Error: (CFileException::eMemoryMap)
// ncbi::CMemoryFileMap::CMemoryFileMap() - To be memory mapped the file must exist: '<path>'\n\n`
// (its conda build and its official Linux x64 build, for a seqid list file that is not found,
// which NCBI maps by the empty name; the official build for a lookup file of a version 5 database
// that is missing or a directory, tests/seqdb/expected/unreadable_files.tsv). LOSAT names the
// build tree of the official Linux x64 release (`ncbi_exception::NCBI_BUILD_ROOT`, which
// `NcbiException::what` writes), as the Seq-id parser's exceptions do.
/// NCBI's exception of a file that it maps with `CMemoryFile` and that is no regular file (`path`,
/// its bytes; empty for the empty name), the message [`oid_list::not_a_file`]'s: the one producer
/// of this exception, for a seqid list file and the lookup files of a version 5 database
/// (`file::DbFile::open_memory_file`) and for a file of a profile database
/// (`rps::read_mapped_rps_header`).
pub(crate) fn memory_file_missing(path: &[u8]) -> crate::ncbi_exception::NcbiException {
    crate::ncbi_exception::NcbiException::new(
        memory_file_site(5754, "ncbi::CMemoryFileMap::CMemoryFileMap"),
        oid_list::not_a_file(path),
    )
}

/// The text of `strerror` for EMFILE and ENFILE, which makes NCBI's exception of a file it cannot
/// map `eTooManyOpenFiles` (seqdbatlas.hpp:713-715).
const TOO_MANY_OPEN_FILES: &[u8] = b"Too many open files";

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:712-718
/// Whether NCBI's exception of a file it cannot map, whose message is `message`, is
/// `eTooManyOpenFiles`: whatever the message names, also a path (a missing file's message holds
/// it), NCBI tests the whole text.
fn too_many_open_files(message: &[u8]) -> bool {
    message
        .windows(TOO_MANY_OPEN_FILES.len())
        .any(|window| window == TOO_MANY_OPEN_FILES)
}

impl SeqDbError {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:709-720
    // `BLAST_DATABASE_ERROR` is 2 (blast_app_util.hpp:153). A database file
    // that cannot be opened or mapped (`file::DbFile::open`) is the reader's
    // rethrow of `CMemoryFile`'s exception (`memory_file_exception`): its code
    // is `eTooManyOpenFiles` when that text holds "Too many open files" (the
    // `strerror` text of EMFILE and of ENFILE), the text then NCBI's own, and
    // `eMemoryMappingFailure` otherwise, `Database memory map file error - `
    // and the exception's text. NCBI maps a file whole where it opens it:
    // LOSAT reads the file's first byte there, and a first byte that the
    // system does not give has the text of that mapping (NCBI BLAST+ 2.17.0
    // with `mmap()` failing with EIO, and a 3 GiB header file:
    // `length=3221225472`; line WQA D18 probe 3, 2026-11-21). A read that
    // fails later ([`SeqDbError::Read`]: the system stopped giving the bytes,
    // the file became shorter) is where NCBI reads mapped bytes that are gone
    // and ends by SIGBUS: LOSAT's own error (review M1 of D18, 2026-11-21). On
    // Windows NCBI's text comes from another call, which LOSAT does not
    // reproduce: the error is LOSAT's there.
    /// The text NCBI BLAST+ gives for this error, when it is one of NCBI's
    /// own: a search program prints `BLAST Database error: <text>` and ends
    /// with exit status 2. `None`: the error is LOSAT's (a database that
    /// LOSAT refuses, a damaged file, a read that fails after the file's
    /// first byte: [`SeqDbError::is_unreadable`]), to be reported
    /// in LOSAT's words. The text is bytes ([`SeqDbError::NotFound`]).
    pub fn ncbi_message(&self) -> Option<Vec<u8>> {
        match self {
            SeqDbError::NotFound(message) => Some(message.clone()),
            SeqDbError::Format { message, .. } => (NCBI_FORMAT_MESSAGES
                .contains(&message.as_str())
                || NCBI_COLUMN_MESSAGE_PREFIXES
                    .iter()
                    .any(|prefix| message.starts_with(prefix)))
            .then(|| message.clone().into_bytes()),
            SeqDbError::MixedVersions { .. } => Some(MIXED_VERSIONS.as_bytes().to_vec()),
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-197
            SeqDbError::MemoryMap(_) | SeqDbError::Open { .. } | SeqDbError::Map { .. } => {
                let message = self.memory_map_message()?;
                if too_many_open_files(&message) {
                    Some(b"Too many open files, please raise the open file limit".to_vec())
                } else {
                    Some([b"Database memory map file error - ".as_slice(), &message].concat())
                }
            }
            SeqDbError::Io { .. }
            | SeqDbError::Read { .. }
            | SeqDbError::Integrity { .. }
            | SeqDbError::Unsupported { .. }
            | SeqDbError::TaxdbNullMap { .. }
            | SeqDbError::NcbiCrashes { .. }
            | SeqDbError::NcbiThrows { .. }
            | SeqDbError::Range(_)
            | SeqDbError::Internal(_)
            | SeqDbError::Ncbi(_)
            | SeqDbError::TaxdbThrows { .. } => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5893-5947
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5600-5656
    /// The `CFileException` (`eMemoryMap`) of NCBI's `CMemoryFile` for this error, where it is
    /// one: a file that does not open ([`SeqDbError::Open`], `CMemoryFileMap::x_Open`) or whose
    /// first byte cannot be had where it was opened ([`SeqDbError::Map`], the mapping of the
    /// whole file, `CMemoryFileSegment`), with the system's text (`utils::os_error_text::ncbi_strerror`;
    /// `None` without one). The database reader's atlas rethrows it as its own error
    /// ([`SeqDbError::ncbi_message`]); the lookup files that NCBI maps without the atlas give it
    /// to the program as it is (`file::DbFile::open_memory_file`).
    pub(crate) fn memory_file_exception(&self) -> Option<crate::ncbi_exception::NcbiException> {
        let (path, strerror) = match self {
            SeqDbError::Open { path, source } | SeqDbError::Map { path, source, .. } => {
                (path, crate::utils::os_error_text::ncbi_strerror(source)?)
            }
            _ => return None,
        };
        let path = crate::utils::os_bytes::path_bytes(path);
        let (line, function, message) = match self {
            SeqDbError::Map { len, .. } => (
                5650,
                "ncbi::CMemoryFileSegment::CMemoryFileSegment",
                [
                    b"Cannot map file '".as_slice(),
                    &path,
                    format!("' to memory (offset=0, length={len}): {strerror}").as_bytes(),
                ]
                .concat(),
            ),
            _ => (
                5945,
                "ncbi::CMemoryFileMap::x_Open",
                [
                    MEMORY_FILE_PREFIX.as_bytes(),
                    &path,
                    b"':",
                    strerror.as_bytes(),
                ]
                .concat(),
            ),
        };
        Some(crate::ncbi_exception::NcbiException::new(
            memory_file_site(line, function),
            message,
        ))
    }

    /// This error where NCBI maps the file itself with `CMemoryFile`, outside the reader's atlas
    /// (`file::DbFile::open_memory_file`): the exception of [`Self::memory_file_exception`]
    /// ([`SeqDbError::Ncbi`]) where it is one, else the error as it is.
    pub(crate) fn into_memory_file_error(self) -> SeqDbError {
        match self.memory_file_exception() {
            Some(exception) => SeqDbError::Ncbi(exception),
            None => self,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:110-153
    /// Whether NCBI's constructor fails here with a `CSeqDBException`, which NCBI's guess of a
    /// database's type catches to look for the name as a nucleotide database: an error in NCBI's
    /// words ([`Self::ncbi_message`]) or a failed integrity check ([`SeqDbError::Integrity`], as an
    /// OID list file of its header alone at the constructor's scan: probes RB_G3 and RB_G4 of
    /// review B of line RG D1b-1). LOSAT's refusals are not: NCBI may open that database.
    pub fn is_seqdb_exception(&self) -> bool {
        self.ncbi_message().is_some() || matches!(self, SeqDbError::Integrity { .. })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:229-252
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:227-236
    // A reader error inside NCBI's preliminary search loses its own text: the
    // search stage replaces it by one of two messages, and the program
    // reports a `CBlastException` (`BLAST engine error: <text>`, exit status
    // `BLAST_ENGINE_ERROR`, 3; blast_app_util.hpp:155, 216-219). A volume
    // whose sequence file is missing is reported this way, because NCBI opens
    // that file when the search reads its first sequence, and so is a failed
    // integrity check of a file the search reads (`SeqDbError::Integrity`: the
    // mask column's offsets and blobs, seqsrc_seqdb.cpp:318-321).
    /// The text NCBI BLAST+ gives when this error is raised while the search
    /// reads the sequences (or their masks) of the database: a search program
    /// prints `BLAST engine error: <text>` and ends with exit status 3. `None`:
    /// the error is LOSAT's ([`Self::ncbi_message`] is `None` too).
    pub fn ncbi_search_message(&self) -> Option<&'static str> {
        const TOO_MANY: &str = "Too many open files, please raise the open file limit";
        if let SeqDbError::Integrity { .. } = self {
            return Some("Database memory map file error");
        }
        match self.ncbi_message()? {
            message if message == TOO_MANY.as_bytes() => Some(TOO_MANY),
            _ => Some("Database memory map file error"),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:241-256
    // `CLocalBlast::Run` catches `CSeqDBException` into `Database memory map file error` (or
    // `Too many open files`), and catches any other `std::exception` (such as `CMemoryFile`'s
    // `CFileException` on a lazy alias `SEQIDLIST`/`TAXIDLIST` or `CSeqIdException`) into a
    // `CBlastException` with code `eSystem` carrying its `what` text: engine error, exit status 3.
    /// The bytes after `BLAST engine error: ` when this error is raised during `CLocalBlast`'s
    /// preliminary stage: [`Self::ncbi_search_message`], or `what()` of a known NCBI exception
    /// ([`Self::ncbi_exception`]). `None`: the error is LOSAT's.
    pub fn ncbi_preliminary_message(&self) -> Option<std::borrow::Cow<'static, [u8]>> {
        if let Some(text) = self.ncbi_search_message() {
            return Some(std::borrow::Cow::Borrowed(text.as_bytes()));
        }
        self.ncbi_exception()
            .filter(|exception| exception.places_known())
            .map(|exception| std::borrow::Cow::Owned(exception.what()))
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:709-719
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5893-5943
    // A file that NCBI cannot map is one exception of `CSeqDBFileMemMap::Init`, whose message is
    // the text of `CMemoryFile` (`eMemoryMappingFailure`, or `eTooManyOpenFiles` when that text
    // holds "Too many open files"): `To be memory mapped the file must exist: '<path>'` for a path
    // that is not a file (`SeqDbError::MemoryMap`), `CMemoryFile: Cannot memory map file
    // '<path>':<strerror>` for one that cannot be opened (`SeqDbError::Open`, cited at
    // `file::DbFile::open`; probe S2 of review A of line RG D1b-1: an OID list file of mode 000),
    // `Cannot map file '<path>' to memory (offset=0, length=<bytes>): <strerror>` for one whose
    // first byte cannot be read where it was opened (`SeqDbError::Map`; line WQA D18). Both of
    // these are the message of `memory_file_exception`, with the system's text of
    // `utils::os_error_text::ncbi_strerror` (Linux's on WASI too); on Windows NCBI's text comes
    // from another call (`WIN_LAST_ERROR_STR`), which LOSAT does not reproduce: the error is then
    // LOSAT's own.
    /// The message of NCBI's exception for a file it cannot map, without the text that the
    /// programs' `catch` puts before it; `None` for another error.
    fn memory_map_message(&self) -> Option<Vec<u8>> {
        match self {
            SeqDbError::MemoryMap(message) => Some(message.clone()),
            SeqDbError::Open { .. } | SeqDbError::Map { .. } => self
                .memory_file_exception()
                .map(|exception| exception.get_msg().to_vec()),
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:888-895
    /// The text blastdbcmd gives for this error where a request meets it (its `catch` posts
    /// `Error: [blastdbcmd] <GetMsg()>`, exit status 1), which is also the message of NCBI's
    /// exception that dustmasker and segmasker report (`throw_site`): the message of a file NCBI
    /// cannot map without the search programs' text before it (`memory_map_message`), the message
    /// of an exception of NCBI's that is not a `CSeqDBException` (`SeqDbError::Ncbi`: a lookup
    /// file's `CFileException`, `file::DbFile::open_memory_file`; NCBI BLAST+ 2.17.0's blastdbcmd
    /// with a `.pto` of mode 000: line WQA D18 probe 8, 2026-11-21) or of a taxonomy file
    /// (`SeqDbError::TaxdbThrows`, made by `memory_file_exception`: blastdbcmd's FASTA of a
    /// sequence with a taxid, line WQA D18b probe 12), else [`Self::ncbi_message`].
    pub fn ncbi_request_message(&self) -> Option<Vec<u8>> {
        match self {
            SeqDbError::Ncbi(exception) => Some(exception.get_msg().to_vec()),
            SeqDbError::TaxdbThrows { exception, .. } => Some(exception.get_msg().to_vec()),
            _ => self.memory_map_message().or_else(|| self.ncbi_message()),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiexpt.cpp:444-450
// (`CSeqDBException`, seqdbcommon.hpp:73-100, does not name its codes, so every one is reported
// as `eInvalid`: `(CSeqDBException::eInvalid) No alias or index file found ...` for the
// `eFileErr` of seqdbalias.cpp:311-321, fixture db_missing.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:311-322
// (`NCBI_THROW` is on line 320; its function is `BLASTDB::ncbi::CSeqDBAliasNode::x_ResolveNames`,
// the module `BLASTDB` before it: segmasker 2.17.0's `e.what()`, fixture db_missing.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:740-752, 921-925
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:155-164 (the
// constructor of `CSeqDB` from `dbname` and `seqtype`)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-128
// (Each of these texts has this one place in NCBI's database reader; segmasker 2.17.0 names the
// lines 750, 925, 162 and 128 and these functions, fixtures db_alias_*, db_empty_name,
// db_space_name; review of line RG item K2, L2.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:124-142
// (The three texts of a version 5 database without the table, `seqdb::tax_files::NO_VOLUME_INFO`
// and `NO_ACCESSION_INFO`, come from the one throw after the `switch`; NCBI's official build
// names its line 142, not the 141 of the source of 598d8ae6, and the module and class before the
// function: blastp 2.17.0's `Error: [blastp] DB contains no accession info.NCBI C++ Exception:`
// of outfmt 15 at a lookup of a list of version 5 databases with and without the accession table,
// `blastdb-ids-20261021/R/mixdb2/review1/out/ncbi/bp.lim1.U2.15.err`, DECISIONS 62 of line DBID.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:56-66
// (A reader opens each LMDB file read-only through `InitDbi`, which leaves only the accession
// table unset: a file without `volname` or `volinfo` throws lmdb's `mdb_dbi_open: MDB_NOTFOUND:
// No matching key/data pair found` there, before `GetDbi` can throw `DB contains no vol info.`
// (segmasker and dustmasker 2.17.0: `Error: (106.7) Application's execution failed: mdb_dbi_open:
// ...`, exit 3; blastp and blastn: `Error: mdb_dbi_open: ...`, exit 255; review 1 of line DBID
// pfoff-1, L4). So no text of the reader's table below is GetDbi's: its one throw that NCBI's
// programs reach is the lookup's (`lookup_throw_site`).)
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:699-722
// (The OID list file of an alias file's `OIDLIST` that is not a file, `SeqDbError::MemoryMap`:
// segmasker 2.17.0 names the line 718 of the official build and the function without a module,
// probe mk of line RG D1b.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:178-182
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:218-226
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:861-864
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:78-96
// (An index file of another format version, an index of the other molecule type, an empty binary
// list file, and the LMDB file of a version 5 volume that is missing or not an LMDB file:
// blastdbcheck 2.17.0 names these lines and functions, rows pp_p4_ver7, d_p4_pin_nucl_prot,
// a_gizero, d_n5_no_ndb and pp_p5_pdb_cut of row RG-D2b. The missing
// LMDB file's text starts with its path: `LMDB_MISSING_TAIL`.)
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:879-885
// (`SetMemBit` throws in the inline header without a function name in NCBI's report; blastdbcheck
// 2.17.0 at verbosity 3/4 reports `include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp`, line
// 881, with no function prefix.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2358-2363
// (`x_GetAmbChar` throws `CSeqDBException::eFileErr` with `AMBIGUITY_DATA_ERROR` at line 2361.)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.cpp:76-84
// (A volume constructor's error that is not a `CSeqDBException` becomes `VOLUMES_NOT_CONSTRUCTED`
// at line 83: segmasker 2.17.0 names that line and `CSeqDBVolSet::CSeqDBVolSet`, rows pg4 and ng4
// of line RG item T8j.)
/// The places of NCBI's throws of a database error of the reader, by the start of its text.
const DATABASE_ERROR_SITES: [(&str, ThrowSite); 14] = [
    (
        AMBIGUITY_DATA_ERROR,
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdbvol.cpp",
            2361,
            "BLASTDB::ncbi::CSeqDBVol::x_GetAmbChar",
        ),
    ),
    (
        "MEMB_BIT error: conflicting bit found.",
        ThrowSite {
            file: "include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp",
            line: 881,
            kind: "CSeqDBException::eInvalid",
            function: None,
        },
    ),
    (
        "Error: requested sequence type does not match DB.",
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdbfile.cpp",
            223,
            "BLASTDB::ncbi::CSeqDBIdxFile::CSeqDBIdxFile",
        ),
    ),
    (
        "Error: Not a valid version 4 or 5 database.",
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdbfile.cpp",
            182,
            "BLASTDB::ncbi::CSeqDBIdxFile::CSeqDBIdxFile",
        ),
    ),
    (
        VOLUMES_NOT_CONSTRUCTED,
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdbvolset.cpp",
            83,
            "BLASTDB::ncbi::CSeqDBVolSet::CSeqDBVolSet",
        ),
    ),
    (
        "Specified file is empty.",
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdbcommon.cpp",
            864,
            "BLASTDB::ncbi::s_SeqDB_IsBinaryNumericList",
        ),
    ),
    (
        "LMDB runtime error: ",
        seqdb_site(SEQDB_LMDB, 95, LMDB_ENV_OPEN),
    ),
    (
        "No alias or index file found for ",
        seqdb_site(
            SEQDBALIAS,
            320,
            "BLASTDB::ncbi::CSeqDBAliasNode::x_ResolveNames",
        ),
    ),
    (
        "Could not find volume or alias file (",
        seqdb_site(
            SEQDBALIAS,
            925,
            "BLASTDB::ncbi::CSeqDBAliasNode::x_ExpandAliases",
        ),
    ),
    (
        "No database names were ",
        seqdb_site(
            SEQDBALIAS,
            750,
            "BLASTDB::ncbi::CSeqDBAliasNode::x_ExpandAliases",
        ),
    ),
    (
        "Database name is required.",
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdb.cpp",
            162,
            "BLASTDB::ncbi::CSeqDB::CSeqDB",
        ),
    ),
    (
        "Error: File (",
        seqdb_site(
            "src/objtools/blast/seqdb_reader/seqdbfile.cpp",
            128,
            "BLASTDB::ncbi::CSeqDBExtFile::CSeqDBExtFile",
        ),
    ),
    (
        oid_list::NOT_A_FILE_PREFIX,
        seqdb_site(SEQDBATLAS, 718, "ncbi::CSeqDBFileMemMap::Init"),
    ),
    (
        MEMORY_FILE_PREFIX,
        seqdb_site(SEQDBATLAS, 718, "ncbi::CSeqDBFileMemMap::Init"),
    ),
];

/// NCBI's reader of the LMDB files of version 5 volumes.
const SEQDB_LMDB: &str = "src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp";

/// The function that opens a version 5 volume's LMDB file for reading.
const LMDB_ENV_OPEN: &str = "BLASTDB::ncbi::CBlastLMDBManager::CBlastEnv::CBlastEnv";

/// The end of the text of a version 5 volume's missing LMDB file, after `File <path>`.
const LMDB_MISSING_TAIL: &str = " not found. If you renamed any BLAST database files, please use \
original file names, and makeblastdb to rename the database. If you deleted any BLAST database \
files, you need to recreate the database.";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:84-89
/// NCBI's error of a version 5 volume's LMDB file `path` that is not there (`CBlastEnv`): the one
/// producer of its text, which `throw_site` places.
pub(crate) fn missing_lmdb_file(path: &Path) -> SeqDbError {
    SeqDbError::NotFound(
        [
            b"File ".as_slice(),
            &crate::utils::os_bytes::path_bytes(path),
            LMDB_MISSING_TAIL.as_bytes(),
        ]
        .concat(),
    )
}

/// NCBI's header of the memory-mapped files of the reader.
const SEQDBATLAS: &str = "include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp";

/// The place of `CBlastLMDBManager::CBlastEnv::GetDbi`'s throw of a version 5 database's missing
/// table (`DB contains no ...`).
const GET_DBI_SITE: ThrowSite = seqdb_site(
    "src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp",
    142,
    "BLASTDB::ncbi::CBlastLMDBManager::CBlastEnv::GetDbi",
);

/// NCBI's alias reader.
const SEQDBALIAS: &str = "src/objtools/blast/seqdb_reader/seqdbalias.cpp";

/// The place of a `CSeqDBException` (its codes are all reported as `eInvalid`).
const fn seqdb_site(file: &'static str, line: u32, function: &'static str) -> ThrowSite {
    ThrowSite {
        file,
        line,
        kind: "CSeqDBException::eInvalid",
        function: Some(function),
    }
}

/// The place in NCBI's database reader that throws the `CSeqDBException` whose message is
/// `message` (a text of [`SeqDbError::ncbi_message`]), where LOSAT knows it: the one owner of
/// those places (dustmasker's and segmasker's reports of the reader's errors,
/// `seqmasks_io::bdb_reader`; a lookup's own throw is [`lookup_throw_site`]'s). Each place
/// reports the code `eInvalid` (`CSeqDBException` names none). `None` for every other text, of
/// which LOSAT does not know the place: also the texts that `ncbi_message` gives of the codes
/// `eTooManyOpenFiles` and `eMemoryMappingFailure` (but the exception's own message of a file
/// NCBI cannot map, `ncbi_request_message`), which are the texts of the programs' `CATCH_ALL`
/// and not the exception's own message, the message of `eTooManyOpenFiles` (another line of
/// `CSeqDBFileMemMap::Init`), and `DB contains no ...`, which NCBI's reader never throws (it
/// throws lmdb's error first, `InitDbi` cited above).
pub(crate) fn throw_site(message: &[u8]) -> Option<ThrowSite> {
    if too_many_open_files(message) {
        return None;
    }
    if message.starts_with(b"File ") && message.ends_with(LMDB_MISSING_TAIL.as_bytes()) {
        return Some(seqdb_site(SEQDB_LMDB, 88, LMDB_ENV_OPEN));
    }
    DATABASE_ERROR_SITES
        .iter()
        .find(|(start, _)| message.starts_with(start.as_bytes()))
        .map(|&(_, site)| site)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:213-233
// (A version 4 volume after version 5 ones throws on line 225, a version 5 volume after version 4
// ones on line 232: blastdbcheck 2.17.0 names these lines, rows mix45_v4 and mix45_v5 of row
// RG-D2b.)
impl SeqDbError {
    /// The `CSeqDBException` of a failed `SEQDB_FILE_ASSERT` ([`SeqDbError::Integrity`]), when
    /// its NCBI assert site is known.
    pub(crate) fn integrity_exception(&self) -> Option<crate::ncbi_exception::NcbiException> {
        match self {
            SeqDbError::Integrity {
                message,
                assert: Some(site),
                ..
            } => Some(site.exception(message)),
            _ => None,
        }
    }

    /// The place in NCBI's database reader that throws this error's `CSeqDBException`, where
    /// LOSAT knows it: the throw that [`SeqDbError::MixedVersions`] names, else the place of its
    /// text ([`throw_site`]).
    pub(crate) fn throw_site(&self) -> Option<ThrowSite> {
        if let SeqDbError::MixedVersions {
            version4_after_version5,
            ..
        } = self
        {
            let line = if *version4_after_version5 { 225 } else { 232 };
            return Some(seqdb_site(
                "src/objtools/blast/seqdb_reader/seqdblmdbset.cpp",
                line,
                "BLASTDB::ncbi::CSeqDBLMDBSet::CSeqDBLMDBSet",
            ));
        }
        throw_site(&self.ncbi_request_message()?)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1352-1355
/// The message of the `CSeqDBException` that `CSeqDBVol::GetBioseq` throws where no definition
/// line of the OID holds an id that matches the target Seq-id (`blastdbcmd -target_only`, the
/// data loader's Bioseq of a search's subject, `report::db_subject::ParsedSubject::
/// bioseq_load_throws`), at [`GET_BIOSEQ_SITE`].
pub(crate) const NO_TARGET_IN_HEADERS: &str = "Error: oid headers do not contain target gi/seq_id.";

/// The place of the throw of [`NO_TARGET_IN_HEADERS`].
pub(crate) const GET_BIOSEQ_SITE: ThrowSite = seqdb_site(
    "src/objtools/blast/seqdb_reader/seqdbvol.cpp",
    1353,
    "BLASTDB::ncbi::CSeqDBVol::GetBioseq",
);

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:167-172
/// The place of NCBI's throw where its lookup of a Seq-align id fails with the message `message`
/// (a text of `report::db_subject::LookupFailure::ncbi_message`), for the texts that NCBI's
/// lookup was seen to throw: the accession table of a version 5 database (`GetReadEnvAcc`'s
/// `GetDbi`, "DB contains no accession info.": blastp 2.17.0's outfmt 15 at a lookup of a list of
/// version 5 databases with and without the table, DECISIONS 62 (1) and (2) of line DBID). `None`
/// for every other text, also those of [`throw_site`], which no lookup was seen to throw.
pub(crate) fn lookup_throw_site(message: &[u8]) -> Option<ThrowSite> {
    (message == tax_files::NO_ACCESSION_INFO.as_bytes()).then_some(GET_DBI_SITE)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
// `NStr::TruncateSpaces` (`eTrunc_Both`) is `ncbi_str::truncate_spaces_str`: the `isspace` of
// the "C" locale (space, tab, line feed, vertical tab, form feed and carriage return). The
// reader itself (`CSeqDB`, `SeqDb::open_in`) takes the name as it is given: a name of spaces
// alone is "No database names were passed to CSeqDB::CSeqDB()." there, while the programs,
// which trim first, report "Database name is required.".
/// The database name that a BLAST program hands to the reader for the value
/// of its `-db` argument: the value without the white space at its ends.
/// A search program passes the result to [`SeqDb::open_in`].
#[cfg(test)]
pub fn db_argument_name(value: &str) -> &str {
    crate::ncbi_str::truncate_spaces_str(value)
}

/// The `-db` value without ASCII `isspace` bytes at its ends, as NCBI trims it (`NStr::TruncateSpaces`).
///
/// A search program passes the result to [`SeqDb::open_in`].
pub fn db_argument_name_bytes(value: &[u8]) -> &[u8] {
    crate::ncbi_str::truncate_spaces(value)
}

/// A run's state of NCBI's warning of a UTF8String header that the order of its posts and loads
/// decides, kept apart from the database's for another run of the same search
/// ([`SeqDb::swap_utf8_run`]): a new run's has none of them.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Utf8RunState {
    posted: bool,
    claimed: u8,
    archive_posted: bool,
    ended: bool,
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:307-308
// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
/// NCBI's state of its warning of a UTF8String read for a VisibleString member: one flag of the
/// ASN.1 reader's one post of it (`ERR_POST_X_ONCE`: once per process), whichever database the
/// read is of, so the databases of a run share it ([`SeqDb::share_utf8_post_of`]; deltablast's
/// `-db` and `-rpsdb`).
#[derive(Debug, Default)]
struct Utf8Post {
    /// Whether the run posted it (`SeqDb::take_utf8_post`).
    posted: AtomicBool,
    /// The load of the model of the run's loads that posts it (`SeqDb::claim_utf8_post`): its
    /// `Utf8Load`, 0 where none does.
    claimed: AtomicU8,
    /// Whether a header read decided that warning for the BLAST archive alone, after a load that a
    /// run of the archive alone may not make (a report's or a prefetch's, `Utf8Load`) posted it
    /// (`SeqDb::take_archive_utf8_post`, whose first read decides it whether it posts or not).
    archive_posted: AtomicBool,
    /// The throw answers of later formats whose run alone posted it at a load
    /// (`SeqDb::note_utf8_answer`), each once.
    answers: std::sync::Mutex<Vec<usize>>,
}

// No NCBI counterpart (scheduling only): NCBI reads the offsets in its mapping of the index
// (`CSeqDBIdxFile::GetSeqStartEnd`); which blocks are cut does not depend on how they are read.
/// Cuts the blocks of [`SeqDb::next_block`] one after another with the index entries of the last
/// read kept for the next blocks, where `next_block` reads the index three times for each block.
/// With a list of scattered sequences a block is often one sequence.
#[derive(Debug)]
pub(crate) struct BlockLister {
    /// The sequence offsets last read, of `volume`.
    window: volume::XOffsetWindow,
    volume: usize,
    /// The end of the last block, in `volume`.
    end: u32,
    /// The entries of the next read, and the most of them: doubled while the blocks follow each
    /// other within one read, and back to `X_LIST_FIRST_ENTRIES` at a longer jump, so that far
    /// apart sequences do not read what no block needs.
    entries: usize,
    most: usize,
}

impl BlockLister {
    /// Reads of up to `X_LIST_ENTRIES` entries.
    pub(crate) fn new() -> Self {
        Self::with_most(X_LIST_ENTRIES)
    }

    /// Reads of up to `most` entries.
    fn with_most(most: usize) -> Self {
        Self {
            window: volume::XOffsetWindow::default(),
            volume: usize::MAX,
            end: 0,
            entries: X_LIST_FIRST_ENTRIES.min(most),
            most,
        }
    }

    /// The block `db.next_block(first_ordinal, max_bytes)`. The offsets kept are those of `db`:
    /// one lister serves one database. Where the index file ends before the entries of a read, the
    /// two can cut elsewhere; the search meets the index's error at the same sequence.
    pub(crate) fn next(
        &mut self,
        db: &SeqDb,
        first_ordinal: u32,
        max_bytes: u64,
    ) -> Option<BlockRange> {
        let SeqLocation {
            volume,
            vol_oid: first,
            ..
        } = db.find_block_start(first_ordinal)?;
        if volume != self.volume {
            self.window = volume::XOffsetWindow::default();
            self.volume = volume;
            self.entries = X_LIST_FIRST_ENTRIES.min(self.most);
        } else if !self.window.holds(first) {
            self.entries = if first.abs_diff(self.end) as usize <= self.entries {
                self.entries.saturating_mul(2).min(self.most)
            } else {
                X_LIST_FIRST_ENTRIES.min(self.most)
            };
        }
        let end = db.volumes[volume]
            .x_listed_block_end(first, max_bytes, &mut self.window, self.entries)
            .unwrap_or(first + 1)
            .min(db.volume_ranges[volume].locals().end);
        self.end = db.included_end(volume, first, end);
        Some(BlockRange {
            volume,
            first,
            end: self.end,
            first_ordinal,
        })
    }

    /// The sequence offsets of `range` (`IndexFile::sequence_offsets`), from the kept entries when
    /// they hold them.
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    pub(crate) fn offsets(
        &self,
        db: &SeqDb,
        range: BlockRange,
    ) -> Result<std::borrow::Cow<'_, [u32]>, SeqDbError> {
        if range.volume == self.volume {
            if let Some(held) = self.window.held(range.first, range.end) {
                return Ok(held.into());
            }
        }
        db.volumes[range.volume]
            .index()
            .sequence_offsets(range.first, range.end)
            .map(Into::into)
    }
}

/// A contiguous range of sequences inside one volume, as planned by
/// [`SeqDb::next_block`] and read by [`SeqDb::read_block`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BlockRange {
    /// Index of the volume in the database.
    pub volume: usize,
    /// First sequence of the range, relative to the volume.
    pub first: u32,
    /// One past the last sequence of the range, relative to the volume.
    pub end: u32,
    /// Database ordinal id of the first sequence.
    pub first_ordinal: u32,
}

impl BlockRange {
    /// Number of sequences in the range.
    pub fn len(&self) -> u32 {
        self.end - self.first
    }

    /// Whether the range holds no sequence (never true for a planned range).
    pub fn is_empty(&self) -> bool {
        self.end == self.first
    }

    /// Database ordinal id one past the last sequence of the range.
    pub fn end_ordinal(&self) -> u32 {
        self.first_ordinal + self.len()
    }

    /// The part of the range before the ordinal id `end`; `None` when it starts there or past it.
    pub(crate) fn before(self, end: u32) -> Option<Self> {
        let len = end.checked_sub(self.first_ordinal).filter(|&n| n > 0)?;
        Some(BlockRange {
            end: self.end.min(self.first.saturating_add(len)),
            ..self
        })
    }
}

/// Where the reads of one sequence find it (NCBI's `CSeqDBVolSet::FindVol`): its volume, its
/// OID in the volume, and the id that the readers' messages and blocks name (the ordinal id or
/// the OID that the caller asked for). [`SeqDb::locate_oid`] finds it by NCBI's OID, as every
/// read of NCBI's `CSeqDB` does; `SeqDb::find_volume` by ordinal id.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeqLocation {
    /// Index of the volume in the database.
    pub(crate) volume: usize,
    /// The sequence's OID in the volume.
    vol_oid: u32,
    /// The id the caller gave (an ordinal id or an OID): the first ordinal id of the block that
    /// `read_sequence_at` reads. The messages name the OID (`SeqDb::location_oid`).
    id: u32,
}

impl SeqLocation {
    /// The header record at this place.
    pub(crate) fn record(self) -> VolumeRecord {
        VolumeRecord {
            volume: u32::try_from(self.volume).expect("a database of fewer than 2^32 volumes"),
            vol_oid: self.vol_oid,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2768-2770
/// One record of a volume, by its volume and its OID in the volume, as NCBI's volume reads it:
/// also where no OID of the database names it (a volume beside a count of 2^32 - 1, line RG
/// item T8m-MIX: `VolumeRange::locals`) or where a list or the alias files' ranges leave its OID
/// out. An id lookup's version check of an accession reads the header of every candidate that
/// the volume's ISAM gives (`x_CheckVersions`), so NCBI's warning of a UTF8String read there
/// names such a record's member (`SeqDb::record_utf8_string_path`). In 8 bytes: a subject's
/// `report::db_subject::ScopeResolution` holds one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VolumeRecord {
    volume: u32,
    vol_oid: u32,
}

impl VolumeRecord {
    /// The record of OID `oid` of a test's database of one volume.
    #[cfg(test)]
    pub(crate) fn of_one_volume(oid: u32) -> Self {
        VolumeRecord {
            volume: 0,
            vol_oid: oid,
        }
    }
}

/// A database resolved with only the headers of its volumes read
/// ([`SeqDb::locate_one_name_metadata`]).
#[derive(Debug)]
pub(crate) struct LocatedDatabase {
    /// `GetTitle()`.
    pub title: Vec<u8>,
    /// `GetDate()`, or the exception it throws where NCBI's `GetDBMetaData` asks for it.
    pub date: Result<Vec<u8>, crate::ncbi_exception::NcbiException>,
    /// Whether every volume names an LMDB file: a version 5 database.
    pub version5: bool,
    /// The volume paths without extension, in NCBI's order.
    pub volumes: Vec<Vec<u8>>,
    /// The number of sequences and the total length that the header of each volume holds,
    /// in the order of `volumes`.
    pub volume_totals: Vec<(u32, u64)>,
    /// The alias files (paths with extension), sorted.
    pub alias_files: Vec<Vec<u8>>,
    /// `GetLMDBFileNames`: the LMDB files of a version 5 database where NCBI's reader opens them
    /// (`filter::lmdb_groups`), which the opening opened (`filter::lmdb_set`); none for version
    /// 4.
    pub lmdb_files: Vec<PathBuf>,
    /// The host folder prefix and NCBI's prefix of the messages (`alias::host_display_dir`).
    display_dir: Option<(Vec<u8>, Vec<u8>)>,
}

impl LocatedDatabase {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1307-1325
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:356-366
    // Without an OID list (the alias files that makeblastdb writes have no OID ranges) NCBI
    // reads every key of each LMDB entry's taxid file (`TaxIdLookup::db_tax_ids` of an opened
    // database without a filter).
    /// `GetDBTaxIds`: the taxids of the taxid files beside `lmdb_files`, ascending, with the
    /// reader's errors.
    pub(crate) fn db_tax_ids(&self) -> Result<std::collections::BTreeSet<i32>, SeqDbError> {
        let mut tax_ids = std::collections::BTreeSet::new();
        for lmdb in &self.lmdb_files {
            match filter::lmdb_db_tax_ids(lmdb) {
                Ok(found) => tax_ids.extend(found),
                Err(error) => return Err(self.map_error(error)),
            }
        }
        Ok(tax_ids)
    }

    /// `error` with the host folder of its paths shown as NCBI's (`alias::host_display_dir`).
    fn map_error(&self, error: SeqDbError) -> SeqDbError {
        match &self.display_dir {
            Some((host, shown)) => error.replace_path_prefix(host, shown),
            None => error,
        }
    }
}

/// The lines that another `CSeqDB` of a database's name writes when it builds its OID list, and
/// when ([`SeqDb::reopen_cerr`]).
#[derive(Debug, Clone, Copy)]
pub struct ReopenCerr<'a> {
    /// The lines (standard error), each with its line feed.
    pub lines: &'a [Vec<u8>],
    /// Whether its constructor builds the list (else its first use of the list does).
    pub at_open: bool,
}

impl ReopenCerr<'_> {
    /// The lines of such a `CSeqDB` opened now that uses its OID list where `uses` (none where
    /// its constructor does not build the list and it does not use it).
    pub fn lines_if(&self, uses: bool) -> Vec<Vec<u8>> {
        if self.at_open || uses {
            self.lines.to_vec()
        } else {
            Vec::new()
        }
    }

    /// The lines in the two places where such a `CSeqDB` writes them, one of the two empty: at
    /// its open (where its constructor builds the list), and at its first use of the list (where
    /// it does not, and it uses the list, `uses`). Its two users write the first where the
    /// database opens again and the second at the list's first use: NCBI's RPS search of a
    /// batch (`common::database::rps_batch_posts`, whose `start` and `read` are written
    /// together) and deltablast's PSSM input (`delta_hooks`, with the profile files between
    /// them).
    pub fn at_open_and_first_use(&self, uses: bool) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
        let lines = self.lines_if(uses);
        if self.at_open {
            (lines, Vec::new())
        } else {
            (Vec::new(), lines)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:375-391
/// What NCBI's reports read of one name of a `-db` list (`CAlignFormatUtil::SDbInfo`): the
/// database of that name opened alone and without a list. The `Database:` lines of the
/// pairwise report, the database counts of XML and JSON and the title of the Seq-annot
/// formats are made of these, one per name.
#[derive(Debug)]
pub struct NameRecord {
    /// The name as the reports take it (`alias::report_names`): `GetDBNameList`.
    pub name: Vec<u8>,
    /// The title of the database (`GetTitle`), empty when it has none.
    pub title: Vec<u8>,
    /// `GetDate`: the bytes of the index file.
    pub date: Vec<u8>,
    /// `GetNumSeqs`: NCBI's `int` (the walk of `NSEQ` converted, so negative for a negative
    /// `NSEQ` or one of 2^31 or more).
    pub num_seqs: i32,
    /// `GetTotalLength`: NCBI's `Uint8`.
    pub total_length: u64,
    /// The filtering algorithms of the name's database, which the formatter of a search with a
    /// database mask reads (`GetMaskAlgorithmDetails`, `SeqDb::name_mask_details`), or the error
    /// of reading them, met only where the formatter asks for them; read with the record when
    /// the search has a database mask (`read_name_records`), `None` otherwise.
    pub mask_algorithms: Option<Result<MaskAlgorithms, SeqDbError>>,
    /// The lines that this opening of the name writes to NCBI's standard error stream (the alias
    /// files' id lists, where its constructor builds the OID list: `SeqDb::reopen_cerr`), which a
    /// report that reads the record again writes again (BLAST XML's report of each query,
    /// `PairwiseDatabase::reopen_cerr`).
    pub open_cerr: Vec<Vec<u8>>,
}

/// The openings of a name alone for its record (`SeqDb::read_name_records`) in this process,
/// which a test of a call's openings counts in a child process of its own: each name of a `-db`
/// list once per opened database (line RG-XT item X7-2h V1), so once per call where the call's
/// searches read one held database (line LIB-SESSION `Held`, `seqdb::held`).
#[cfg(test)]
pub(crate) static NAME_OPENINGS: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// The read of the records of the names of a `-db` value (`SeqDb::read_name_records`) that
/// ended well and set `SeqDb::name_records`: its value, whether it read the names' masks and,
/// where it opened each name alone (a `-db` list of several names), its lines
/// (`SeqDb::take_name_cerr`), which a later read gives again without opening the names.
#[derive(Debug)]
struct NamesRead {
    /// The value of a `-db` list of several names; `None` for a database of one name, whose one
    /// record holds it (`NameRecord::name`, `NamesRead::name`).
    list: Option<Vec<u8>>,
    masks: bool,
    cerr: Vec<Vec<u8>>,
}

/// What a search opens beside its database's own files, for the room made before its threads
/// start (`SeqDb::on_demand_files`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum SearchProfiles {
    /// Nothing more: blastn, blastp, psiblast, blastx, tblastn, tblastx.
    #[default]
    None,
    /// rpsblast and rpstblastn: the volumes are RPS volumes, whose search reads the profiles of the
    /// mapped `.rps`, not the sequence file, and holds the profile files of one volume at a time
    /// (`rps::PROFILE_FILES`).
    Rps,
    /// deltablast's domain database itself: an RPS volume as `Rps`, with the profile files that
    /// deltablast reads (`rps::DOMAIN_PROFILE_FILES`), whose room its domain search
    /// makes after LOSAT's refusal of several volumes (`DeltaRun::cdd_domains`), not its
    /// preparation (`restrict_database`).
    DomainDatabase,
    /// deltablast: its domain database (`-rpsdb`), which opens at the first round, while the
    /// threads run (`DOMAIN_FILES`).
    Domain,
}

/// The most files that deltablast's domain database holds open at one time in the first batch of
/// queries of those that its search opens whatever its hits, for its one volume (LOSAT refuses
/// several: `blast_engine::delta_hooks`), 4: its opening's (`volume::OPEN_FILES`), its header file
/// (`volume::RPS_SEARCH_FILES`), and its `.wcounts` and `.obsr` (`rps::DOMAIN_PROFILE_FILES`),
/// which open after its `.freq` has closed. Counted in the room of the main database, so that the
/// domain database's own room (`SearchProfiles::DomainDatabase`), made while the threads run, ends
/// inside this one. The lookups of its reported Seq-ids and the taxonomy database, whose files it
/// shares with `-db` (`SeqDb::share_taxdb_of`), open at their first use, as those of `-db` do.
pub(crate) const DOMAIN_FILES: usize =
    volume::OPEN_FILES + volume::RPS_SEARCH_FILES + rps::DOMAIN_PROFILE_FILES;

/// The volume of `open` (volumes in the database's order) whose path without extension is
/// `volume_name`, which a name of a `-db` list opened alone opens again (`SeqDb::open_tree`).
fn held_volume<'v>(open: &'v [Volume], volume_name: &[u8]) -> Option<&'v Volume> {
    open.binary_search_by(|volume| {
        alias::volume_order(
            &crate::utils::os_bytes::path_bytes(volume.base()),
            volume_name,
        )
    })
    .ok()
    .map(|at| &open[at])
}

// No NCBI counterpart: NCBI's formatter reads the files of each name again.
/// What the opening of a `-db` list has read that the opening of each of its names alone reads
/// too, beside the index files of its volumes: the alias files, and the volumes that the LMDB
/// files list.
#[derive(Debug, Default)]
struct OpenedNames {
    trees: alias::NameTrees,
    lmdb: filter::LmdbLists,
    /// The names that the reports open alone (`alias::report_names`), a name given twice twice:
    /// what the room for the search's files counts of their openings (`SeqDb::name_files`).
    names: Vec<Vec<u8>>,
}

impl NamesRead {
    /// The `-db` value of the read, whose records are `records` (`SeqDb::name_records`).
    fn name<'a>(&'a self, records: &'a [NameRecord]) -> &'a [u8] {
        match &self.list {
            Some(list) => list,
            None => &records[0].name,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:163-209
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:905-938 (cited at
// `SeqDb::statistics_total_length`) and c++/src/algo/blast/core/blast_engine.c:1407, 1434
/// The numbers of a database that NCBI's statistics read, with NCBI's types (line RG D1a-3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DbStatistics {
    /// The setup's total length (`BLAST_GapAlignSetUp`, `Int8`): `STATS_TOTLEN`, else
    /// `GetTotalLength`, when positive; else the length of OID 0 (0 without an OID:
    /// `SeqDb::first_oid_read_fails`).
    pub setup_total: i64,
    /// The setup's number of sequences (`Int4`): `STATS_NSEQ`, else `GetNumSeqs`, with a
    /// positive total; else 1 (0 without an OID). Negative for a negative `NSEQ` or one of 2^31
    /// or more (the `int` of NCBI's walk).
    pub setup_count: i32,
    /// The Gumbel block's database length before `-dbsize` (`sbp->gbp->db_length`, before the
    /// division of a translated subject): the setup's total before its fallback to OID 0, so 0
    /// for a `LENGTH` of 0 and negative for one of 2^63 or more.
    pub gumbel_db_length: i64,
    /// `BlastSeqSrcGetTotLen` (`Int8` of `GetTotalLength`), which the preliminary search and the
    /// traceback read: 0 computes the statistics of each subject on its own, and only a
    /// positive one sorts the results by e-value at the end of the traceback.
    pub engine_db_length: i64,
    /// The number of sequences of the requests' effective search space (`STATS_NSEQ`, else
    /// `GetNumSeqs`, without the setup's fallback to 1; split_query_aux_priv.cpp:164-173, quoted
    /// at `OptionsHandle::set_database_filter`).
    pub request_count: i32,
    /// `GetMinLength` (`SeqDb::min_length`).
    pub min_length: i32,
    /// `BlastSeqSrcGetAvgSeqLen` (`SeqDb::average_length`).
    pub average: i32,
}

/// The numbers of the statistics that read no sequence (`SeqDb::request_numbers`), with NCBI's
/// types: those of `DbStatistics` that the requests take where the search opens its database.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RequestNumbers {
    /// `DbStatistics::gumbel_db_length`: the setup's total before its fallback to OID 0.
    pub gumbel_db_length: i64,
    /// `DbStatistics::request_count`: `STATS_NSEQ`, else `GetNumSeqs`.
    pub request_count: i32,
}

impl DbStatistics {
    /// Whether NCBI's preliminary search computes the statistics of each subject on its own
    /// (`db_length == 0`, blast_engine.c:1434).
    pub fn per_subject(&self) -> bool {
        self.engine_db_length == 0
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1768-1772
    /// Whether NCBI's traceback sorts each query's hit list by e-value at its end: not for a
    /// total length of 0 or of 2^63 or more, where the hit lists keep the traceback's order.
    pub fn sorts_results(&self) -> bool {
        self.engine_db_length > 0
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_seqsrc.h:205
/// What NCBI's `CSeqDB` answers for the shortest length when the alias walk gives none
/// (`SeqDb::min_length`).
pub(crate) const BLAST_SEQSRC_MINLENGTH: i32 = 10;

/// An alias tree after NCBI's `ComputeMasks` and the paths of its volumes in the order of
/// `SeqDb::volumes` (`SeqDb::listed_tree`).
#[derive(Debug)]
struct ListedTree {
    root: alias::AliasNode,
    names: Vec<Vec<u8>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:97-101
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:245-275
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:556-562
// NCBI gives each volume the OIDs `[start, start + count)` of `int`s, `start` the sum of the
// counts of the volumes before it (`OIDStart`), and iterates the OIDs `0..` the sum of every
// count (the last volume's `OIDEnd`). A count of 2^31 or more is negative as NCBI's `int`: its
// volume holds no OID and the volumes after it start that much lower, so that a volume can hold
// fewer OIDs than its sequences, at either end, and the sum can be 0 or less (no OID; line RG
// items T8m and T8m-MIX). Where no two of the ranges share an OID inside the iteration, every
// OID is in one range (`VolumeRange::partition`).
/// The OIDs of one volume as NCBI's volume set gives them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct VolumeRange {
    /// NCBI's `OIDStart`: the OID of the volume's local OID `l` is `start + l`, which NCBI's id
    /// lookups compute for any `l` the volume's files give (`VolumeRange::found_oid`).
    start: i32,
    /// The OIDs of the volume that the iteration reaches, `first..end`: its range inside the
    /// iteration; an empty one sits at the end of the volumes before it.
    first: u32,
    end: u32,
    /// The local OID of `first`, `first - start` (0 for an empty range): the volume's local
    /// OIDs `skip..` are its OIDs `first..` (`VolumeRange::locals`).
    skip: u32,
}

impl VolumeRange {
    /// The ranges of the volumes of NCBI's counts `counts` (each partial sum an `int`), whose
    /// OIDs run from 0 to the last one's end. `Err(at)` names the volume whose range shares an OID
    /// with the range of a volume before it inside the iteration.
    fn partition(counts: &[i32]) -> Result<Vec<Self>, usize> {
        let starts: Vec<i64> = counts
            .iter()
            .scan(0i64, |sum, &count| {
                let start = *sum;
                *sum += i64::from(count);
                Some(start)
            })
            .collect();
        let bound = (counts.iter().map(|&count| i64::from(count)).sum::<i64>()).max(0);
        let mut ranges = Vec::with_capacity(counts.len());
        let mut reached = 0i64;
        for (at, (&start, &count)) in starts.iter().zip(counts).enumerate() {
            let first = start.clamp(0, bound);
            let end = (start + i64::from(count)).clamp(first, bound);
            let first = if end > first {
                // The OIDs `0..reached` are those of the volumes before: a range that starts
                // below shares them, and none starts above (the starts step by the counts).
                if first < reached {
                    return Err(at);
                }
                debug_assert_eq!(first, reached);
                std::mem::replace(&mut reached, end)
            } else {
                reached
            };
            // Each partial sum of the counts is an `int` (`SeqDb::open_tree` refuses a database
            // whose sums pass one), so `start` is one, `first` and `reached` are OIDs of
            // `0..=i32::MAX`, and `first - start` (where the range holds an OID, `start <=
            // first`) is a local OID of the volume.
            let unsigned = |value: i64| u32::try_from(value).expect("an OID or a local OID");
            ranges.push(Self {
                start: i32::try_from(start).expect("a partial sum of int counts"),
                first: unsigned(first),
                end: unsigned(reached),
                skip: if reached > first {
                    unsigned(first - start)
                } else {
                    0
                },
            });
        }
        debug_assert_eq!(reached, bound);
        Ok(ranges)
    }

    /// The first OID of the volume (its end when it holds none).
    pub(crate) fn first(self) -> u32 {
        self.first
    }

    /// The OID after the volume's last.
    pub(crate) fn end(self) -> u32 {
        self.end
    }

    /// The number of the volume's OIDs.
    pub(crate) fn len(self) -> u32 {
        self.end - self.first
    }

    /// Whether the volume holds no OID.
    pub(crate) fn is_empty(self) -> bool {
        self.first == self.end
    }

    /// NCBI's `OIDStart`.
    pub(crate) fn start(self) -> i32 {
        self.start
    }

    /// The local OIDs of the volume's OIDs.
    pub(crate) fn locals(self) -> std::ops::Range<u32> {
        self.skip..self.skip + (self.end - self.first)
    }

    /// The OID of the volume's local OID `local` (of `locals`, or its end).
    pub(crate) fn oid(self, local: u32) -> u32 {
        self.first + (local - self.skip)
    }

    /// The local OID of the volume's OID `oid` (of `first..=end`).
    pub(crate) fn local(self, oid: u32) -> u32 {
        self.skip + (oid - self.first)
    }

    /// The volume index and local OID of an in-range `oid` (`oid < ranges.last().end`).
    #[inline]
    pub(crate) fn locate(ranges: &[Self], oid: u32) -> (usize, u32) {
        // The last volume whose first OID is not above `oid`; empty volumes share their
        // start with the next volume. For every non-empty range, `local(oid)` equals `oid - start`.
        let volume = ranges.partition_point(|range| range.first() <= oid) - 1;
        (
            volume,
            oid.wrapping_sub(ranges[volume].start.cast_unsigned()),
        )
    }

    /// NCBI's id lookups (`CSeqDBImpl::AccessionToOids` and the others): the OID `start +
    /// local` of a local OID that the volume's files give, whether the volume holds it or not;
    /// `None` below 0, which NCBI's check of the OID refuses.
    pub(crate) fn found_oid(self, local: i64) -> Option<u32> {
        u32::try_from(i64::from(self.start) + local).ok()
    }
}

/// An open database: one volume, or the volumes of an alias file.
#[derive(Debug)]
pub struct SeqDb {
    seqtype: SeqType,
    volumes: Vec<Volume>,
    /// The OIDs of each volume (`VolumeRange`): their firsts ascend and their ends are the next
    /// firsts, the last one's end the number of OIDs.
    volume_ranges: Vec<VolumeRange>,
    /// The number of OIDs across the volumes (the last volume range's `end`, 0 if empty).
    num_oids: u32,
    title: Vec<u8>,
    /// The number of included OIDs: ordinal ids run from 0 to it (the OIDs of the alias files'
    /// ranges and of a list, `filter`). Iterations and schedules count these; NCBI's counts are
    /// `counts`.
    num_seqs: u32,
    /// What NCBI's `CSeqDB` of the search answers (`GetNumSeqs`, `GetTotalLength`,
    /// `GetMaxLength`, `GetMinLength`): the walks of the alias tree without a list
    /// (`alias::walk_totals`; the longest length is the volumes'), the scan of the included OIDs
    /// with one (`scan_totals`).
    counts: Counts,
    /// `GetNumSeqsStats` and `GetTotalLengthStats`: the walks of `STATS_NSEQ` and
    /// `STATS_TOTLEN`, 0 without the keys; a list does not change them.
    stats_num_seqs: i32,
    stats_total_length: u64,
    /// `GetNumSeqs` and `GetTotalLength` of the database opened again without a list, which the
    /// reports print (`printed_num_seqs`, `printed_total_length`): the walks.
    printed_num_seqs: i32,
    printed_total_length: u64,
    /// The sum of the volumes' lengths (`CSeqDBVolSet::GetVolumeSetLength`).
    volume_set_length: u64,
    /// `SeqDb::included_length` of a `filter`, made at its first use (none before). The
    /// schedules of the searches read it (`SeqDb::set_included_length`).
    included_length: OnceLock<u64>,
    /// The answer of [`SeqDb::has_parsed_seqids`], once given.
    parsed_seqids: OnceLock<bool>,
    /// The walks of the alias tree, with the exception of each one whose value does not
    /// convert (`check_alias_values`).
    alias_totals: alias::AliasTotals,
    /// The shape of NCBI's `m_AllBits` after the alias tree's filters (`alias::AliasOids`): its
    /// range, special-case kind, and allocated byte count govern how a user list intersects or
    /// clears bits (`SeqDb::apply_filter`).
    all_bits_shape: alias::BitSetShape,
    /// NCBI's `m_OidListSetup`: whether its OID list was built, which a database opened
    /// without a list does at its first use (`SeqDb::check_or_find_oid`). A read of a header
    /// that fails builds it too, and marks its volume (`SeqDb::header_read_failed`).
    oid_list_set_up: oid_list::OidListMark,
    /// Whether a list was applied (`SeqDb::restrict`): NCBI's `CSeqDB` then scans the totals.
    list_applied: bool,
    /// Whether the alias files make NCBI's `CSeqDB` scan the totals without a list (an
    /// `OIDLIST` not covered by `NSEQ` and `LENGTH`, `alias::needs_totals_scan`): the counts and
    /// the printed counts are then the scan of the included OIDs.
    alias_scanned: bool,
    /// The iteration range that NCBI's first build of the alias files' OID list sets
    /// (`alias::top_iteration_range`, every OID without it), inside which a list's scan starts
    /// (`SeqDb::restrict`).
    alias_range: (u32, u32),
    /// The failure of an OID list file of the alias files, which every build of NCBI's OID list
    /// meets (`SeqDb::build_oid_list`; a search's reads, `SeqDb::fail_search_reads_with_oid_list`).
    oid_list_error: Option<oid_list::OidListError>,
    /// Whether NCBI's constructor builds the list to scan the totals
    /// (`alias::needs_totals_scan`) and so fails with `oid_list_error`: after the warnings and
    /// errors of a list (`SeqDb::restrict`), else before the walks of the alias files' counts
    /// (`SeqDb::check_alias_values`).
    oid_list_fails_scan: bool,
    /// The alias tree, kept where it names id lists that NCBI's OID list translates
    /// (`alias::reads_id_lists`): a positive list translates them again (`SeqDb::restrict`).
    listed_tree: Option<Box<ListedTree>>,
    /// The failure of the alias files' OID list without a list, kept where a positive list then
    /// translated the alias files' id lists without failing and NCBI's constructor scans the
    /// totals without a list (`oid_list_fails_scan`): the reports' database, opened again without
    /// the list, meets it (`SeqDb::read_name_records`).
    unlisted_oid_list_error: Option<oid_list::OidListError>,
    /// Whether the volumes' reads meet `oid_list_error` (a search's database,
    /// `SeqDb::fail_search_reads_with_oid_list`): each change of it is given to them.
    search_reads_meet_oid_list: bool,
    /// The lines that NCBI's build of this database's OID list writes to its standard error stream while it
    /// reads the alias files' id lists (a dropped token of a `SEQIDLIST`,
    /// `alias::alias_oids`): one build per `CSeqDB`, in its constructor where it scans the totals
    /// or has a list, else at the list's first use (`SeqDb::take_cerr`).
    alias_cerr: Vec<Vec<u8>>,
    /// Whether `alias_cerr` was taken (`SeqDb::take_cerr`): NCBI builds the list once.
    alias_cerr_taken: AtomicBool,
    /// The lines of the formatter's opening of each name (`SeqDb::read_name_records`,
    /// `SeqDb::take_name_cerr`). A `Mutex`: the searches that make the formatter's opening hold
    /// the database shared (BLASTP's `make_formatter`, TBLASTN's PSSM search).
    name_cerr: std::sync::Mutex<Vec<Vec<u8>>>,
    /// NCBI's OID list (the alias files' ranges, a list) and its iteration range, when there
    /// is one: ordinal id `i` is the `i`-th OID of the list inside the range.
    filter: Option<Box<filter::OidFilter>>,
    /// The search path the database was found on (`open_in`), for files NCBI looks for
    /// beside it (`taxdb.bti`).
    search_path: Option<SearchPath>,
    /// The taxonomy database of `search_path` (`SeqDb::taxdb`), made at its first use.
    taxdb: OnceLock<std::sync::Arc<taxdb::TaxDbFiles>>,
    /// `-show_gis` of the search that reads the headers for its reports.
    reports_show_gis: bool,
    /// Whether the run looks the names of the subjects' taxids up (`SeqDb::taxdb_found`).
    reads_tax_names: bool,
    /// Whether the database was opened with a positive list (`SeqDb::restrict`).
    positive_list: bool,
    /// `SeqDb::list_taxids`.
    list_taxids: Vec<i32>,
    /// `SeqDb::list_gis`.
    list_gis: Vec<i64>,
    /// `SeqDb::name_records`, set by the first read that ended well (`SeqDb::read_name_records`).
    name_records: OnceLock<Vec<NameRecord>>,
    /// That read (`NamesRead`), set with `name_records`.
    names_read: OnceLock<NamesRead>,
    /// What the opening of a `-db` list of several names has read of each name, for the first
    /// read of their records (`SeqDb::read_name_records`, which takes it through `&self`).
    opened_names: std::sync::Mutex<Option<Box<OpenedNames>>>,
    /// The LMDB files of a version 5 database for `SeqDb::seqid_lookup`, opened at its first use.
    lookup_files: OnceLock<lookup::LookupFiles>,
    /// The ISAMs of the volumes for `SeqDb::seqid_lookup`, each opened at its first use.
    lookup_isams: OnceLock<lookup::VolumeIsams>,
    /// The filtering algorithms of the mask columns, built on first use (`mask.rs`).
    mask_algorithms: OnceLock<MaskAlgorithms>,
    /// NCBI's one state of its warning of a UTF8String read for a VisibleString, which the run's
    /// databases share (`Utf8Post`, `SeqDb::share_utf8_post_of`).
    utf8_post: std::sync::Arc<Utf8Post>,
    /// Whether a reader met a reported sequence whose Seq-align id the lookup gives first to
    /// another sequence with such a header (`SeqDb::note_scope_utf8`).
    scope_utf8: AtomicBool,
    /// Whether the model of the run's loads has reached the batch whose own reads post that
    /// warning (`SeqDb::end_scope_utf8_loads`).
    scope_utf8_ended: AtomicBool,
    /// Whether the loads modelled now are not NCBI's (`SeqDb::without_scope_utf8_loads`).
    scope_utf8_held: AtomicBool,
    /// NCBI's DB-split scan stop when `m_NumThreads` is positive (`seqdbimpl.cpp:339-344,699-707`):
    /// when true, preliminary block reads stop at the first OID whose `GetSequence` length is
    /// negative.
    mt_stop_at_negative: bool,
    /// Whether a reader read the title of a reported sequence that holds a byte outside
    /// ' ' ..= '~' (`SeqDb::note_replaced_title`): only then are the reads of NCBI's cache of
    /// header records modelled, and the posts of the reads asked (`title_caches`).
    replaced_titles: AtomicBool,
    /// Whether the lookup of a reported sequence's Seq-align id gave another sequence
    /// (`SeqDb::note_other_given`).
    other_given: AtomicBool,
    /// By reported sequence, the others whose versions its lookup compared (`version_reads`).
    version_reads: std::sync::Mutex<std::collections::BTreeMap<u32, Vec<u32>>>,
    /// The models of NCBI's caches of header records and of released blobs ([`TitleCaches`]),
    /// made at their first use: the first read of such a title, or the first batch's prefetch
    /// (`SeqDb::batch_blobs` or `SeqDb::prefetch_blobs`, which every prefetch meets from the run's
    /// start); a run without either holds no model, only this pointer.
    title_caches: std::sync::Mutex<Option<Box<TitleCaches>>>,
    /// Whether NCBI's formatter keeps its scope across the query batches (BLAST XML, outfmt 5;
    /// `SeqDb::set_formatter_keeps_scope`), so that no release reaches the cache of released
    /// blobs (`TitleCaches::blobs`).
    formatter_keeps_scope: bool,
}

/// The blobs that NCBI's data source keeps after the formatter's scope released them
/// (`CDataSource::m_Blob_Cache`; `OBJMGR_BLOB_CACHE`, 10 by default), as a query batch's
/// prefetch meets them ([`SeqDb::batch_blobs`]).
pub(crate) const RELEASED_BLOBS: usize = 10;

/// Where NCBI's object manager holds a subject's blob when a query batch's prefetch asks for it
/// ([`SeqDb::batch_blobs`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BlobHeld {
    /// In the data source's cache: the prefetch loads nothing.
    Held,
    /// Nowhere: the prefetch loads it.
    Out,
    /// Held or not, by an order of NCBI's that LOSAT does not know (a release of more than the
    /// cache holds), or after a load of a sequence that it cannot name
    /// ([`SeqDb::note_unsure_blobs`]).
    Unsure,
}

/// The reads of a database at a query block's start ([`SeqDb::reads_mark`]).
#[derive(Debug)]
pub struct ReadsMark {
    utf8_claimed: u8,
    utf8_answers: Vec<usize>,
    scope_utf8_ended: bool,
    title_caches: Option<Box<TitleCaches>>,
}

// No NCBI counterpart: BLASTP's block search that ends in a refusal of LOSAT hands the run to the
// search of all queries (`algorithm::blastp` `x_hand_over`), which reads the database from its start.
/// Everything that a run's reads of a database change, at the run's start ([`SeqDb::run_mark`]):
/// the reads of [`ReadsMark`], the texts that NCBI writes once in a run, and what the readers noted
/// of the subjects.
#[derive(Debug)]
pub struct RunReadsMark {
    reads: ReadsMark,
    utf8_posted: bool,
    utf8_archive_posted: bool,
    alias_cerr_taken: bool,
    oid_list_set_up: u8,
    scope_utf8: bool,
    replaced_titles: bool,
    other_given: bool,
    version_reads: std::collections::BTreeMap<u32, Vec<u32>>,
}

/// A load that may read a header record ([`SeqDb::pend_header_loads`]), by ordinal ids.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HeaderLoad {
    /// The sequence whose record it reads.
    pub read: u32,
    /// The subject that is loaded: `read`, or the one whose lookup gives or may give `read`.
    pub subject: u32,
}

impl HeaderLoad {
    /// The load of the subject `subject` that reads its own record.
    pub fn own(subject: u32) -> Self {
        Self {
            read: subject,
            subject,
        }
    }
}

/// The models of NCBI's caches that the reads of a title with a byte outside ' ' ..= '~' meet
/// (`SeqDb::title_caches`).
#[derive(Clone, Debug, Default)]
struct TitleCaches {
    /// NCBI's cache of read header records ([`SeqDb::read_header_record`]).
    headers: HeaderCache,
    /// Whether loads that LOSAT does not model may have read header records
    /// ([`SeqDb::header_load_unsure`]).
    unmodelled_loads: bool,
    /// The loads that LOSAT does not model, after the last batch's Seq-align reads
    /// ([`SeqDb::pend_header_loads`]).
    pending_loads: Vec<HeaderLoad>,
    /// NCBI's cache of the blobs that the formatter's scope released ([`SeqDb::batch_blobs`]).
    blobs: BlobCache,
}

impl TitleCaches {
    /// A load of the sequence at `at` that NCBI may make or not ([`SeqDb::header_load_unsure`]).
    fn load_unsure(&mut self, at: SeqLocation, modelled: bool) {
        self.unmodelled_loads |= !modelled;
        // Empty where no Seq-align read it: a load that reads another sequence than its subject,
        // whose title does not post (`algorithm::common::database::LoadedRecords`), so the record
        // may stand there as read.
        let slot = self.headers.slot(at);
        if slot.iter().all(|held| held.vol_oid != at.vol_oid) {
            slot.push(at);
        }
    }
}

/// The model of NCBI's cache of released blobs ([`SeqDb::batch_blobs`]).
#[derive(Clone, Debug, Default)]
struct BlobCache {
    /// The subjects of each batch's release that the cache may still hold, oldest first.
    releases: std::collections::VecDeque<Release>,
    /// The subjects that a batch's prefetch loaded in a run whose formatter keeps its scope
    /// (`batch_kept`).
    kept: rustc_hash::FxHashSet<u32>,
    /// Whether a load kept the blob of a sequence that LOSAT cannot name
    /// ([`SeqDb::note_unsure_blobs`]): no answer after it is known.
    unsure: bool,
}

/// The subjects of one batch's release that NCBI's cache of released blobs may still hold
/// ([`BlobCache`]).
#[derive(Clone, Debug)]
struct Release {
    /// Its subjects as the batch gave them, until a later batch asks for one (`take`): most
    /// releases are never asked, and make no set.
    listed: Vec<u32>,
    /// Those of a release that a later batch asked.
    subjects: rustc_hash::FxHashSet<u32>,
    /// At most how many of them (`listed` and `subjects`) it holds.
    kept: usize,
    /// Whether it holds them all: no release after it pushed out some, which ones LOSAT
    /// does not know, and none of them was asked again while some may be out.
    whole: bool,
}

impl BlobCache {
    /// [`SeqDb::batch_blobs`].
    fn batch(&mut self, subjects: &[u32]) -> Vec<BlobHeld> {
        let states = subjects.iter().map(|&ordinal| self.take(ordinal)).collect();
        self.release(subjects);
        states
    }

    /// Whether the release of a batch of `subjects` subjects fills the cache: it pushes out all of
    /// every release before it.
    fn filled_by(subjects: usize) -> bool {
        subjects >= RELEASED_BLOBS
    }

    /// [`SeqDb::prefetch_blobs`]: `batch` whose answer nobody reads. Where the release fills the
    /// cache, none of those before it is asked.
    fn prefetch(&mut self, subjects: &[u32]) {
        if !Self::filled_by(subjects.len()) {
            for &ordinal in subjects {
                self.take(ordinal);
            }
        }
        self.release(subjects);
    }

    /// The reset after a batch releases its subjects.
    fn release(&mut self, subjects: &[u32]) {
        if self.unsure {
            return;
        }
        self.releases
            .retain(|release| !(release.listed.is_empty() && release.subjects.is_empty()));
        // The reset releases the batch's subjects, in an order that LOSAT does not know: the
        // cache drops its oldest while it holds more than it keeps, all of an older release
        // before any of a later one.
        self.releases.push_back(Release {
            listed: subjects.to_vec(),
            subjects: Default::default(),
            kept: subjects.len(),
            whole: true,
        });
        let mut excess = self
            .releases
            .iter()
            .map(|r| r.kept)
            .sum::<usize>()
            .saturating_sub(RELEASED_BLOBS);
        while excess > 0 {
            let oldest = self
                .releases
                .front_mut()
                .expect("a release holds the excess");
            let dropped = excess.min(oldest.kept);
            oldest.kept -= dropped;
            oldest.whole = false;
            excess -= dropped;
            if oldest.kept == 0 {
                self.releases.pop_front();
            }
        }
    }

    /// [`SeqDb::batch_blobs`] of a run whose formatter keeps its scope: a subject that a batch's
    /// prefetch loaded before is held; one never loaded is not.
    fn batch_kept(&mut self, subjects: &[u32]) -> Vec<BlobHeld> {
        subjects
            .iter()
            .map(|&ordinal| {
                if self.unsure {
                    BlobHeld::Unsure
                } else if self.kept.insert(ordinal) {
                    BlobHeld::Out
                } else {
                    BlobHeld::Held
                }
            })
            .collect()
    }

    /// Where the cache holds the blob of `ordinal` as a batch's prefetch asks for it; it leaves
    /// the cache, locked again.
    fn take(&mut self, ordinal: u32) -> BlobHeld {
        if self.unsure {
            return BlobHeld::Unsure;
        }
        let Some(release) = self.releases.iter_mut().find_map(|release| {
            release.subjects.extend(release.listed.drain(..));
            release.subjects.remove(&ordinal).then_some(release)
        }) else {
            return BlobHeld::Out;
        };
        if release.whole {
            release.kept -= 1;
            BlobHeld::Held
        } else {
            // Held or not: at most as many as before are still held.
            release.kept = release.kept.min(release.subjects.len());
            BlobHeld::Unsure
        }
    }
}

/// NCBI's cache of the header records that a volume read (`CSeqDBVol::m_DeflineCache`): by volume,
/// 256 slots, the slot of a record that of its OID in the volume modulo 256. A slot is the list of
/// the records it may hold, each once: none yet, the record read last there, or that one first and
/// then those of the loads since that NCBI may have made or not
/// ([`SeqDb::header_load_unsure`]). Allocated at its first read.
#[derive(Clone, Debug, Default)]
struct HeaderCache(std::collections::HashMap<usize, Box<[Vec<SeqLocation>; HEADER_CACHE_SLOTS]>>);

impl HeaderCache {
    /// The slot of the record at `at`.
    fn slot(&mut self, at: SeqLocation) -> &mut Vec<SeqLocation> {
        let slots = self
            .0
            .entry(at.volume)
            .or_insert_with(|| Box::new(std::array::from_fn(|_| Vec::new())));
        &mut slots[at.vol_oid as usize % HEADER_CACHE_SLOTS]
    }
}

/// What a read of a header record through NCBI's cache does ([`SeqDb::read_header_record`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HeaderRead {
    /// The slot holds the record: nothing is read.
    Cached,
    /// The slot holds another record or none: the record is read.
    Read,
    /// Either, by a load that NCBI may have made or not: of this other record of the slot, or
    /// (`None`) one that LOSAT does not model.
    Unsure(Option<SeqLocation>),
}

/// The slots of NCBI's cache of a volume's header records (`m_DeflineCache`, made with 256).
const HEADER_CACHE_SLOTS: usize = 256;

/// NCBI's counts of a database (`CSeqDBImpl::m_NumSeqs`, `m_TotalLength`, `m_MaxLength`,
/// `m_MinLength`). NCBI's `m_MaxLength` is an `int`; the longest of a scan of the totals is a
/// nucleotide's length, which passes it for one of `2^31` bases or more (approved exception 40).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Counts {
    num_seqs: i32,
    total_length: u64,
    /// `None` where a volume's lies past NCBI's mapping of its index file (`SeqDb::max_length`).
    max_length: Option<u64>,
    min_length: i32,
}

/// The walks of the alias files' counts that NCBI's `CSeqDB` constructor makes without a list,
/// in its order (seqdbimpl.cpp:117-139, cited at [`SeqDb::open_every_oid_in`]).
const UNLISTED_WALK_KEYS: &[alias::WalkKey] = &[
    alias::WalkKey::Nseq,
    alias::WalkKey::Length,
    alias::WalkKey::MinSeqLength,
    alias::WalkKey::StatsNseq,
    alias::WalkKey::StatsTotlen,
];

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1093-1102
fn fix_string(s: &[u8]) -> &[u8] {
    match s.iter().position(|&byte| byte == 0) {
        Some(at) => &s[..at],
        None => s,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:217-233
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:85-89
// NCBI opens the LMDB file of a version 5 database when it opens the
// database (seqdblmdbset.cpp:235-262, 35-74) and compares the file's
// volume list with the volumes: `lmdb_entries`.
/// The checks of `CSeqDBLMDBSet`'s constructor on the volumes' `bases` (paths without
/// extension) and the names of the LMDB files their indexes hold: a version 4 volume among
/// version 5 ones (or the other way round), and an LMDB file that is not there. A volume is
/// version 5 when its index names an LMDB file.
fn check_lmdb_names(volumes: &[(PathBuf, Option<&[u8]>)]) -> Result<(), SeqDbError> {
    let names_lmdb = |name: &Option<&[u8]>| name.is_some_and(|name| !name.is_empty());
    if let Some((_, first)) = volumes.first() {
        let version5 = names_lmdb(first);
        if let Some((other, _)) = volumes
            .iter()
            .find(|(_, name)| names_lmdb(name) != version5)
        {
            return Err(SeqDbError::MixedVersions {
                path: other.clone(),
                version4_after_version5: version5,
            });
        }
    }
    for (base, name) in volumes {
        if !names_lmdb(name) {
            continue;
        }
        // The name's bytes, as the volume's header holds them (probe R8 of line LIB-B: a
        // name that is not UTF-8), joined to the volume's directory as NCBI joins them
        // (`alias::lmdb_path`).
        let lmdb_name = name.unwrap_or_default();
        let base = crate::utils::os_bytes::path_bytes(base);
        let lmdb_path = path_from_bytes(alias::lmdb_path(&base, lmdb_name));
        if !alias::exists(&lmdb_path) {
            return Err(missing_lmdb_file(&lmdb_path));
        }
    }
    Ok(())
}

/// Resolved volume bases and file paths that reading a BLAST database checks or opens
/// ([`SeqDb::read_paths`]).
#[derive(Debug, Default)]
pub(crate) struct DbReadPaths {
    /// Resolved volume paths without extension, in NCBI's `FindVolumePaths` order (none when
    /// the name does not resolve).
    pub(crate) volumes: Vec<Vec<u8>>,
    /// Every file that reading the database checks or opens for a run of the given [`DbUse`],
    /// each once: first the files that the resolution and `ComputeMasks` check or open, in their
    /// order (the lookup candidates of each name along the search path up to the one found,
    /// missing ones included, the group alias files, the alias files and their `DBLIST` targets,
    /// the `OIDLIST` path, and its fallback beside the first volume only where the primary path
    /// is not a file, and the id lists); then the files of what they found that the run can open:
    /// each volume's index, header and sequence files and the LMDB file that its index names, and
    /// as the run's program, its options and the alias files' id lists ask the id-lookup files,
    /// the column files and `MASKLIST` GI-mask files of the masks, and the RPS files (`DbUse`).
    pub(crate) files: Vec<Vec<u8>>,
    /// How many of the first `files` the resolution and `ComputeMasks` check or open: the files
    /// whose presence decides what the opening reads, so a file made there changes the run. The
    /// rest are the files of what they found, which a run that only reads the sequences may
    /// never open (`windowmasker -out`, `windowmasker::read_files`).
    pub(crate) looked_up: usize,
    /// The error that ends the opening: that of the resolution, when the name does not resolve
    /// (`files` then holds what the resolution checked up to it, and `volumes` is empty), or that
    /// of `ComputeMasks`, which comes after the volumes are read.
    pub(crate) error: Option<SeqDbError>,
    /// The files of what the resolution found that the run reads only if what the check has not
    /// read says so ([`PendingRead`]), none of them in `files`.
    pub(crate) pending: Vec<PendingRead>,
    /// Whether reading the database reaches a sequence, as the run's retrieval by ids decides it
    /// ([`EntryReach`], line WQA D35, WQA DECISIONS 198).
    pub(crate) reach: EntryReach,
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:375-485
// NCBI reference (598d8ae6): c++/src/objtools/blast/blastdb_format/seq_formatter.cpp:436-451
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1465-1466
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-220
// `blastdbcmd`'s retrieval writes each OID that its ids find (`fmt.Write`), and the writing
// looks the taxonomy names of that sequence up (`GetBioseq`, `x_GetTaxonomy`, `GetTaxNames`),
// whose first call opens `taxdb.bti` (`static CTaxDBFileInfo`): an id that finds no OID is
// skipped before it, so a run whose ids find none opens no taxonomy file.
/// Whether reading a database reaches a sequence, as far as the run's retrieval by ids decides it
/// ([`DbReadPaths::reach`]): a run whose ids no volume can yield looks no taxonomy name up for the
/// database (line WQA D35, WQA DECISIONS 198).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum EntryReach {
    /// The run can reach a sequence: it reads otherwise than by ids alone, a volume found can
    /// yield one of its ids, or no volume was found.
    #[default]
    Sequences,
    /// The run retrieves sequences by their ids alone and no volume found can yield one
    /// ([`DbUse::volume_can_yield_entries`]: `blastdbcmd -entry` of an ordinal id on version 5
    /// volumes, of an id kind whose index the volumes lack; an `-entry_batch` without `-get_dups`
    /// on version 4 volumes whose ids stop a version 4 lookup).
    NoSequence,
    /// The run's `-entry_batch`, whose ids are not read, decides: a volume can yield a sequence
    /// where the batch asks every kind and none where it asks none, as for
    /// [`PendingRead::EntryBatch`]. The `-logfile` check reads the batch only where its `-logfile`
    /// names a taxonomy file that the run looks for if the batch reaches a sequence.
    Batch,
}

impl EntryReach {
    /// The reach of a reading whose volumes yield no entry where `yields_no_entry` says so.
    fn of(yields_no_entry: bool) -> Self {
        if yields_no_entry {
            Self::NoSequence
        } else {
            Self::Sequences
        }
    }

    /// Whether the reading can reach a sequence: where the batch decides, the most it reads.
    pub(crate) fn can_reach(self) -> bool {
        self != Self::NoSequence
    }
}

/// A file of a database that the run reads only if what the check does not read unless
/// `-logfile` names the file says so (line WQA D41): the reader of the `-logfile` check reads
/// it then ([`PendingRead::read`]), so a run whose `-logfile` names none of these files (or that
/// has none, as at every start of a LOSAT Web run) reads no header and no batch file for it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum PendingRead {
    /// The file `.<mol><ext>` of an id-index pair of `volume` that a run which looks up the ids
    /// that the sequences hold opens where the volume's headers hold that kind: the missing file
    /// of a half pair (`db_use::IndexRead::IfHeld`), or a file of a complete pair
    /// (`db_use::IndexRead::UnlessUnheld`, `complete`).
    Headers {
        file: Vec<u8>,
        volume: Vec<u8>,
        seqtype: SeqType,
        ext: &'static str,
        /// The file's pair is complete, so the file is in `DbReadPaths::files` and stays there
        /// unless the run's `-logfile` names it and the headers hold no id of its kind
        /// (`db_use::IndexRead::UnlessUnheld`).
        complete: bool,
        /// The volume has both files of its trace-id pair, where a trace id is looked up
        /// instead of in the string index (`db_use::HeldIdKinds::open`).
        ti_pair: bool,
    },
    /// A file that `blastdbcmd` opens where its `-entry_batch` asks the kinds of ids that decide
    /// it (an id index, or the header and sequence files of a volume where it finds the ids):
    /// read where the run asks every kind and not where it asks none
    /// (`DbUse::has_unread_entry_batch`).
    EntryBatch { file: Vec<u8> },
    /// The file `.<mol><ext>` of the string-index pair of a version 4 volume that `blastdbcmd`
    /// opens where a bare number that it asks is no GI that the database (`seqtype`) finds
    /// (`db_use::IndexRead::IfGiMisses`): the missing file of a half pair, or a file of a
    /// complete pair (`complete`: in `DbReadPaths::files`, and out of them where the run's
    /// `-logfile` names it and the database finds every number as a GI).
    GiMiss {
        file: Vec<u8>,
        seqtype: SeqType,
        complete: bool,
    },
}

impl PendingRead {
    /// Whether the file is one of `DbReadPaths::files` that the check can take out of the read
    /// set for a `-logfile` that names it (a file of a complete pair).
    pub(crate) fn in_files(&self) -> bool {
        matches!(
            self,
            PendingRead::Headers { complete: true, .. }
                | PendingRead::GiMiss { complete: true, .. }
        )
    }

    /// The file.
    pub(crate) fn file(&self) -> &[u8] {
        match self {
            PendingRead::Headers { file, .. }
            | PendingRead::EntryBatch { file }
            | PendingRead::GiMiss { file, .. } => file,
        }
    }

    /// Whether the run reads the file: for [`PendingRead::Headers`], whether the volume's
    /// headers hold the file's kind of id (`SeqDb::volume_held_id_kinds`); for
    /// [`PendingRead::EntryBatch`], `with_batch()`, which reads the batch; for
    /// [`PendingRead::GiMiss`], `gi_misses(seqtype)`, which looks the run's bare numbers up as
    /// GIs of the database (`blastdbcmd::bare_number_misses_gis`).
    pub(crate) fn read(
        &self,
        with_batch: impl FnOnce() -> bool,
        gi_misses: impl FnOnce(SeqType) -> bool,
    ) -> bool {
        match self {
            PendingRead::Headers {
                volume,
                seqtype,
                ext,
                ti_pair,
                ..
            } => SeqDb::volume_held_id_kinds(volume, *seqtype, |kinds| kinds.open(ext, *ti_pair))
                .open(ext, *ti_pair),
            PendingRead::EntryBatch { .. } => with_batch(),
            PendingRead::GiMiss { seqtype, .. } => gi_misses(*seqtype),
        }
    }
}

fn push_mol_extensions(
    out: &mut std::collections::BTreeSet<Vec<u8>>,
    base: &[u8],
    mol: &[u8],
    extensions: &[&str],
) {
    for ext in extensions {
        out.insert([base, b".", mol, ext.as_bytes()].concat());
    }
}

fn strip_ascii_suffix<'a>(bytes: &'a [u8], suffix: &[u8]) -> Option<&'a [u8]> {
    let len = bytes.len().checked_sub(suffix.len())?;
    let (head, tail) = bytes.split_at(len);
    tail.eq_ignore_ascii_case(suffix).then_some(head)
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:1129-1154
/// The names of a database's volumes and alias files (`FindVolumePaths`, recursive: each once, in
/// NCBI's order, `SeqDb::compare_volume_paths`).
#[derive(Debug, Default)]
pub(crate) struct VolumePaths {
    /// The volumes' paths, without extension.
    pub(crate) volumes: Vec<Vec<u8>>,
    /// The alias files' paths, those that an alias file names too.
    pub(crate) alias_files: Vec<Vec<u8>>,
}

impl SeqDb {
    /// Opens the database `name`: a path without extension, absolute or
    /// relative to the current directory. `name.{p|n}al` is read when it
    /// exists, else the single volume `name.{p|n}in`. This is
    /// [`SeqDb::open_in`] with a search path that holds the current directory
    /// only: `BLASTDB` and the registry are not consulted.
    #[cfg(any(test, losat_fuzz))]
    pub fn open(name: &str, seqtype: SeqType) -> Result<Self, SeqDbError> {
        let cwd = std::env::current_dir().unwrap_or_default();
        Self::open_in(name.as_bytes(), seqtype, &SearchPath::new(&cwd, None, None))
    }

    /// Opens the database that a search program's `-db NAME` names, as NCBI
    /// BLAST+ finds it: `name` is looked for in the directories of `path`
    /// (`alias::resolve_in`). The name is a list in NCBI's syntax (spaces
    /// separate names, double quotes keep one name together): the databases of
    /// several names are searched as one. A name carries no file extension.
    ///
    /// A database that stores parsed Seq-ids opens; `has_parsed_seqids` tells
    /// it from one that holds only the ordinal ids.
    ///
    /// Column files (the mask data of `makeblastdb -mask_data`, user columns) are not read
    /// when the database is opened: [`SeqDb::mask_algorithms`] and [`SeqDb::mask_ranges_at`]
    /// (`losat blastdbcmd`) open them on first use, as NCBI does, and LOSAT's searches never
    /// ask for them (`Volume::open_as`). The name is the bytes of NCBI's `std::string`
    /// (`utils::os_bytes`), UTF-8 or not.
    pub fn open_in(name: &[u8], seqtype: SeqType, path: &SearchPath) -> Result<Self, SeqDbError> {
        Self::open_in_using(name, seqtype, path, OPEN_USES)
    }

    /// [`SeqDb::open_in`] for a reader that uses the fields of a volume's index header up to
    /// `uses` alone (`None`: none of them; `blastdbcmd -list` of its letters): where one volume
    /// is named, a field after them may lie past NCBI's mapping of the file
    /// (`index::IndexFile::require_open`).
    pub(crate) fn open_in_using(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
        uses: Option<index::HeaderField>,
    ) -> Result<Self, SeqDbError> {
        let db = Self::open_search_using(name, seqtype, path, uses, None)?;
        db.check_alias_values()?;
        Ok(db)
    }

    /// [`SeqDb::open_in`] with the lines that NCBI's constructor writes while it builds the OID
    /// list ([`SeqDb::take_cerr`]) appended to `cerr`, also where the open then fails: NCBI writes
    /// the line of an alias file's id list before the error of a later list (probe O4-4 of line
    /// RG-F3: `blastdb_aliastool -db g4_sqff -seqidlist` of a list the new file does not find).
    pub fn open_in_cerr(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
        cerr: &mut Vec<Vec<u8>>,
    ) -> Result<Self, SeqDbError> {
        let db = Self::open_search_in(name, seqtype, path)?;
        cerr.extend(db.take_cerr());
        db.check_alias_values()?;
        Ok(db)
    }

    /// [`SeqDb::open_in`] without the errors of the alias files' counts, which depend on a
    /// list that the caller applies next ([`SeqDb::restrict`]); the caller then calls
    /// [`SeqDb::check_alias_values`] before it reads the database. The errors of the OID
    /// ranges (`FIRST_OID`, `LAST_OID`) come here, as NCBI's `ComputeMasks` runs first; those of
    /// the alias files' OID lists where NCBI's constructor scans the totals come after the list
    /// (`restrict`) or in `check_alias_values`.
    pub fn open_search_in(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
    ) -> Result<Self, SeqDbError> {
        Self::open_search_using(name, seqtype, path, OPEN_USES, None)
    }

    /// [`SeqDb::open_search_in`], which gives `paths` the volumes and the alias files that it
    /// found, before it opens the volumes.
    pub(crate) fn open_search_naming(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
        paths: &mut VolumePaths,
    ) -> Result<Self, SeqDbError> {
        Self::open_search_using(name, seqtype, path, OPEN_USES, Some(paths))
    }

    /// [`SeqDb::open_search_in`] with the fields `uses` of [`SeqDb::open_in_using`] and the
    /// `paths` of [`SeqDb::open_search_naming`].
    fn open_search_using(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
        uses: Option<index::HeaderField>,
        paths: Option<&mut VolumePaths>,
    ) -> Result<Self, SeqDbError> {
        let mut tree = alias::resolve_in(name, seqtype, path)?;
        if let Some(paths) = paths {
            *paths = Self::tree_paths(&tree);
        }
        let trees = std::mem::take(&mut tree.names);
        // The volumes that the LMDB files list are kept only where the reports open names of
        // the list alone (`read_name_records`); a database of one name reads its files as NCBI.
        let mut lmdb = (!trees.is_empty()).then(filter::LmdbLists::default);
        let mut db = Self::open_resolved(tree, seqtype, path, uses, &[], lmdb.as_mut())?;
        if let Some(lmdb) = lmdb {
            db.opened_names = std::sync::Mutex::new(Some(Box::new(OpenedNames {
                trees,
                lmdb,
                names: alias::report_names(name),
            })));
        }
        Ok(db)
    }

    /// Opens the database that `path` resolved to `tree` (`open_tree`).
    fn open_resolved(
        mut tree: alias::AliasTree,
        seqtype: SeqType,
        path: &SearchPath,
        uses: Option<index::HeaderField>,
        open: &[Volume],
        lmdb: Option<&mut filter::LmdbLists>,
    ) -> Result<Self, SeqDbError> {
        let gi_masks = tree.gi_masks.take();
        let mut db = Self::open_tree(tree, seqtype, uses, open, lmdb)?;
        db.search_path = Some(path.clone());
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:81-91
        // (`m_UseGiMask` from the alias file's mask list): a database whose alias file names GI
        // masks has them as its filtering algorithms, and its mask columns are not read. The mask
        // files are looked for along the search path; nothing is read here.
        if let Some(names) = gi_masks {
            let masks = gi_mask::GiMasks::new(names, path.clone(), seqtype, db.volumes.len());
            db.mask_algorithms = OnceLock::from(MaskAlgorithms::gi(std::sync::Arc::new(masks)));
        }
        Ok(db)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:150-153
    // In NCBI's formatter (`CBlastFormat`), made by a search program after it opened the
    // database with its lists and after `Query is Empty!`; `blastdbcmd` makes none.
    /// Reads what the reports show of each name of the `-db` value `name` (`NameRecord`,
    /// `name_records`): each name of the list is opened again, alone, along the search path
    /// the database was opened with, from the files that the opening of the list read
    /// (`OpenedNames`, the index files of the volumes); a database of one name is this one,
    /// before any list. With
    /// `masks` (a search with `-db_soft_mask` or `-db_hard_mask`) each record also keeps its
    /// database's filtering algorithms (`NameRecord::mask_algorithms`): the one opening of each
    /// name of the formatter (`GetBlastDbInfo`).
    ///
    /// The lines that the formatter's opening of each name writes ([`SeqDb::take_cerr`] of that
    /// opening: its constructor builds the OID list where it scans the totals) are kept for
    /// [`SeqDb::take_name_cerr`], before an error too.
    ///
    /// The records are read once: the names opened alone do not see this database's list, and a
    /// name's record is read before any list, so a later read of the same `name` and `masks`
    /// (BLASTN's mixer reads them for its first size before the search,
    /// `algorithm::common::database::names_total_length`) keeps the first's records. A `-db` list
    /// of several names is then not opened again: the first read's lines come again (one opening
    /// of each name per opened database; line RG-XT item X7-2h V1), also for each later search
    /// that reads a held database (`seqdb::held`). The database of one name meets the errors of
    /// its walks again where a list was applied since. A read of another `name` or
    /// `masks` after one that ended well is LOSAT's internal error (a panic): no search does it.
    ///
    /// The read takes `&self`: NCBI's formatter makes it where the search holds its database
    /// shared (line D35-E1 step 3b: BLASTP's `make_formatter`, TBLASTN's PSSM search).
    pub fn read_name_records(&self, name: &[u8], masks: bool) -> Result<(), SeqDbError> {
        let names = alias::report_names(name);
        let earlier = self.names_read.get();
        if let Some(read) = earlier {
            assert!(
                read.name(self.name_records()) == name && read.masks == masks,
                "LOSAT internal error: a database's names were read again for another -db value or masks"
            );
        }
        let mut cerr = self
            .name_cerr
            .lock()
            .expect("the lines of the names' opening");
        cerr.clear();
        match names.as_slice() {
            [one] if one.as_slice() == name => {
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
                // The formatter's `CSeqDB` of the name, opened without the list, builds its OID
                // list in its constructor only where the alias files make it scan the totals.
                let lines = self.reopen_cerr().lines_if(false);
                cerr.extend(lines.iter().cloned());
                // The reports' database is this one opened again without the list: after a
                // list, its walks of the counts meet their errors here (`check_alias_values`),
                // unless its alias files make it scan the totals too, where the build of its OID
                // list without the list fails first.
                if self.list_applied {
                    if let Some(failure) = &self.unlisted_oid_list_error {
                        return Err(failure.to_error());
                    }
                    if !self.alias_scanned {
                        use alias::WalkKey;
                        self.walk_errors(&[WalkKey::Nseq, WalkKey::Length, WalkKey::MinSeqLength])?;
                    }
                }
                if earlier.is_none() {
                    let mut record = self.name_record(one, masks)?;
                    record.open_cerr = lines;
                    self.set_name_records(None, masks, Vec::new(), vec![record]);
                }
            }
            _ => {
                if let Some(read) = earlier {
                    // `name_records` are that read's.
                    cerr.clone_from(&read.cerr);
                    return Ok(());
                }
                let path = match &self.search_path {
                    Some(path) => path.clone(),
                    None => SearchPath::current_dir(),
                };
                let mut opened = self
                    .opened_names
                    .lock()
                    .expect("the files that the opening of the list read")
                    .take()
                    .unwrap_or_default();
                let mut records = Vec::with_capacity(names.len());
                for one in &names {
                    #[cfg(test)]
                    NAME_OPENINGS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let volume = |at: usize| {
                        crate::utils::os_bytes::path_bytes(self.volumes[at].base()).into_owned()
                    };
                    let tree = match opened.trees.tree(one, volume) {
                        Some(tree) => tree,
                        None => alias::resolve_in(one, self.seqtype, &path)?,
                    };
                    let mut alone = Self::open_resolved(
                        tree,
                        self.seqtype,
                        &path,
                        OPEN_USES,
                        &self.volumes,
                        Some(&mut opened.lmdb),
                    )?;
                    alone.check_alias_values()?;
                    let read = alone.read_name_records(one, masks);
                    cerr.append(&mut alone.take_name_cerr());
                    read?;
                    records.append(alone.name_records.get_mut().expect("read above"));
                }
                self.set_name_records(Some(name), masks, cerr.clone(), records);
            }
        }
        Ok(())
    }

    /// Sets `name_records` and `names_read` of the read that ended well of the `-db` list `list`
    /// (`None`: the database of one name, which its one record holds) and `masks`.
    fn set_name_records(
        &self,
        list: Option<&[u8]>,
        masks: bool,
        cerr: Vec<Vec<u8>>,
        records: Vec<NameRecord>,
    ) {
        let read = NamesRead {
            list: list.map(<[u8]>::to_vec),
            masks,
            cerr,
        };
        // One read sets them: a second read finds `names_read` and sets nothing.
        let _ = self.name_records.set(records);
        let _ = self.names_read.set(read);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    // `CSeqDB` builds its OID list in its constructor where it scans the totals (a list, or alias
    // files that need the scan), else at its first use (`x_GetOidList`, `SeqDb::build_oid_list`):
    // the lines of the alias files' id lists come then, once (probe O4 of line RG-F3: 2 lines of
    // a search whose alias file scans, 1 where `NSEQ` and `LENGTH` cover it; `blastdbcmd -info`
    // and a formatter's report without hits none there).
    /// The lines (standard error) that NCBI's build of this database's OID list has written by now and
    /// that were not taken yet: where its constructor built the list or a reader built it
    /// ([`SeqDb::build_oid_list`]), a read of a sequence's header that the alias files filter
    /// and that failed among them (`SeqDb::header_read_failed`: NCBI's `GetHdr` and `GetSeqIDs`
    /// build the list before they filter the lines, so its lines come before the read's error).
    pub fn take_cerr(&self) -> Vec<Vec<u8>> {
        if self.oid_list_set_up.is_built() || self.oid_list_fails_scan || self.header_read_failed()
        {
            self.take_all_cerr()
        } else {
            Vec::new()
        }
    }

    /// Whether NCBI's search of this database built its OID list by now: its constructor, its
    /// first request of OIDs ([`SeqDb::set_up_search_oid_list`]) or a read of a header that
    /// failed; not a build that LOSAT's own lookups made ([`SeqDb::build_oid_list`]).
    pub fn search_built_oid_list(&self) -> bool {
        self.oid_list_set_up.is_searched() || self.oid_list_fails_scan || self.header_read_failed()
    }

    /// Whether a read of a header of a volume failed, and no failed RPS batch took it yet: NCBI
    /// built the OID list before it (`Volume::failed_header_read`). Asked after the database's
    /// own marks, which a run sets at its first use of the list.
    pub(super) fn header_read_failed(&self) -> bool {
        self.volumes.iter().any(Volume::header_read_failed)
    }

    /// The lines of a search that failed, before its error: every line not taken yet where NCBI's
    /// search built the list before the failure ([`SeqDb::search_built_oid_list`]), none where it
    /// failed before (a set-up error). `common::database::failed_search_posts` writes them.
    pub fn take_failed_search_cerr(&self) -> Vec<Vec<u8>> {
        if self.search_built_oid_list() {
            self.take_all_cerr()
        } else {
            Vec::new()
        }
    }

    /// Whether a read of a header of this database failed since the last call: the RPS batch that
    /// fails for it built the list of its own opening of the database there
    /// (`common::database::failed_rps_read_posts`).
    pub fn take_failed_header_read(&self) -> bool {
        let mut failed = false;
        for volume in &self.volumes {
            failed |= volume.take_header_read_failed();
        }
        if failed {
            // The list stays built for the database's other readers.
            self.oid_list_set_up.search();
        }
        failed
    }

    /// [`SeqDb::take_cerr`] of a search's database, which builds its OID list at its first
    /// request of OIDs (`GetNextOIDChunk`): every line not taken yet.
    pub fn take_search_cerr(&self) -> Vec<Vec<u8>> {
        self.take_all_cerr()
    }

    /// The lines that one build of this database's OID list writes, taken or not: those that
    /// another `CSeqDB` of the same name writes again when it builds its own (makeblastdb's copy of
    /// `-input_type blastdb` reads the input through a second one).
    pub fn oid_list_cerr(&self) -> &[Vec<u8>] {
        &self.alias_cerr
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:793-803
    /// What another `CSeqDB` of this database's name, opened without a list (the formatter's
    /// opening of each name, the RPS search of each query batch, deltablast's PSSM input), writes
    /// when it builds its own OID list: the lines of the alias files' id lists, at its
    /// constructor where the alias files make it scan the totals (`at_open`), else at its first
    /// use of the list (a read of a sequence's Seq-ids or headers, a lookup of a Seq-id, a request
    /// of OIDs). Probes O4-5 and O4-6 of line RG-F3.
    pub fn reopen_cerr(&self) -> ReopenCerr<'_> {
        ReopenCerr {
            lines: &self.alias_cerr,
            at_open: self.alias_scanned || self.oid_list_fails_scan,
        }
    }

    /// The lines of `alias_cerr` the first time, none after.
    fn take_all_cerr(&self) -> Vec<Vec<u8>> {
        if self
            .alias_cerr_taken
            .swap(true, std::sync::atomic::Ordering::Relaxed)
        {
            return Vec::new();
        }
        self.alias_cerr.clone()
    }

    /// The lines that the formatter's opening of each name wrote ([`SeqDb::read_name_records`]),
    /// in their order, taken.
    pub fn take_name_cerr(&self) -> Vec<Vec<u8>> {
        std::mem::take(
            &mut *self
                .name_cerr
                .lock()
                .expect("the lines of the names' opening"),
        )
    }

    /// What the reports read of this database under the name `name`, before any list; with
    /// `masks`, its filtering algorithms too ([`SeqDb::mask_algorithms`], a copy of the table).
    /// `Err` where the dates of its volumes differ and one does not read ([`SeqDb::date`]).
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:385-391
    fn name_record(&self, name: &[u8], masks: bool) -> Result<NameRecord, SeqDbError> {
        Ok(NameRecord {
            name: name.to_vec(),
            title: self.title.clone(),
            date: self.date().map_err(SeqDbError::Ncbi)?.to_vec(),
            num_seqs: self.printed_num_seqs(),
            total_length: self.printed_total_length(),
            mask_algorithms: masks.then(|| self.mask_algorithms().cloned()),
            open_cerr: Vec::new(),
        })
    }

    /// One record per name of the `-db` list in the order of the list, a name given twice
    /// twice (`NameRecord`). LOSAT's internal error (a panic) before a read that ended well
    /// (`read_name_records`): the path that asks skipped the formatter's opening of each name
    /// (line D35-E1 step 3b).
    pub fn name_records(&self) -> &[NameRecord] {
        self.name_records.get().expect(
            "LOSAT internal error: a database's names were asked for before the formatter's opening of each name (`SeqDb::read_name_records`)",
        )
    }

    /// Whether `taxdb.bti` is found on the search path the database was opened with
    /// (`SeqDB_ResolveDbPath` of `"taxdb.bti"`, data4xml2format.cpp:x_InitCommon): NCBI's XML2 and
    /// JSON formats then write the scientific name of a taxid. False, and no file looked for, in a
    /// run that looks no name up (`SeqDb::set_reads_tax_names`).
    pub fn taxdb_found(&self) -> bool {
        self.reads_tax_names
            && self
                .search_path
                .as_ref()
                .is_some_and(|path| path.resolve_file(taxdb::INDEX_FILE.as_bytes()).is_some())
    }

    /// Sets whether the run looks the names of the subjects' taxids up in NCBI's taxonomy name
    /// database (`common::database::TaxNameReads::of_formats`; it does until this says otherwise):
    /// before the first `taxdb_found`, whose answer a run keeps.
    pub(crate) fn set_reads_tax_names(&mut self, reads_tax_names: bool) {
        self.reads_tax_names = reads_tax_names;
    }

    /// Whether the reports of the search show the headers it reads with `-show_gis`.
    pub fn reports_show_gis(&self) -> bool {
        self.reports_show_gis
    }

    /// Sets `reports_show_gis`.
    pub fn set_reports_show_gis(&mut self, show_gis: bool) {
        self.reports_show_gis = show_gis;
    }

    /// Whether the database was opened with a positive list (`CSeqDB::GetGiList` is set), whatever
    /// the list then selects: a list of GIs alone also searches the whole database of version 5.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:87-90
    pub fn has_positive_list(&self) -> bool {
        self.positive_list
    }

    /// The taxids of the search's list object after the volumes opened, ascending, which the
    /// BLAST archive writes (`DbFilterArgs::archive_parameters`): of a positive list those the
    /// database holds (`CSeqDBLMDBSet::TaxIdsToOids`, `tax_ids.swap` with `rv_tax_ids`), of a
    /// negative list all (`CSearchDatabase::x_InitializeDb` opens the database with a copy of
    /// it). Empty without a taxid list.
    pub fn list_taxids(&self) -> &[i32] {
        &self.list_taxids
    }

    /// The GIs of the search's list object after the volumes opened, which the BLAST archive and
    /// search strategy write (`DbFilterArgs::archive_parameters`): sorted ascending (with
    /// duplicates) for a positive `-gilist` (`InsureOrder` ran when the database opened), in file
    /// order (with duplicates) for `-negative_gilist` (`CSearchDatabase::x_InitializeDb` opened
    /// the database with a `CSeqDBIdSet` copy). Empty without a GI list or for a 0-GI file.
    pub fn list_gis(&self) -> &[i64] {
        &self.list_gis
    }

    /// The search path the database was opened with (`open_in`), none for a database opened
    /// by another way.
    pub fn search_path(&self) -> Option<&SearchPath> {
        self.search_path.as_ref()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:218-221
    /// The taxonomy database of the search path (NCBI's one `CTaxDBFileInfo` of the process,
    /// `static`, made at the first `GetTaxNames`): its files, opened once at the first name asked
    /// for, for the lookups of each run that searches the database (the run's handle over them,
    /// `LazyTaxDb::over`, which hands the texts of opening to the run's first lookup:
    /// `algorithm::common::database::TaxdbRun`) and every other read of it while the search runs
    /// (its readers of titles, its checks), which open nothing of their own and take no text of
    /// opening (`TaxDbFiles::database`). Its two files open at the first name asked for, for a
    /// reported subject, which the room made before the threads start cannot know: they are not
    /// counted there (`SeqDb::on_demand_files`). `None` without a search path.
    pub(crate) fn taxdb(&self) -> Option<&std::sync::Arc<taxdb::TaxDbFiles>> {
        let search = self.search_path.as_ref()?;
        Some(
            self.taxdb
                .get_or_init(|| std::sync::Arc::new(taxdb::TaxDbFiles::new(search.clone()))),
        )
    }

    /// Takes the taxonomy database of `other` for this database's ([`SeqDb::taxdb`]): deltablast's
    /// domain database (`-rpsdb`) reads the files of `-db`, as NCBI's process has one database, so
    /// the domain search opens no taxonomy file of its own; the domain run shares `-db`'s run
    /// handle too, so the texts of opening come once, at the first lookup of either
    /// (`algorithm::common::database::TaxdbRun::share_taxdb_of`). A database that has used its own
    /// already keeps it; nothing where `other` has no search path.
    pub(crate) fn share_taxdb_of(&self, other: &SeqDb) {
        if let Some(taxdb) = other.taxdb() {
            let _ = self.taxdb.set(std::sync::Arc::clone(taxdb));
        }
    }

    /// The end of a search of a held database that took another database's state
    /// ([`SeqDb::share_utf8_post_of`], [`SeqDb::share_taxdb_of`]): this database has its own again,
    /// as its opening made it, so that starting its next search (`SeqDb::begin_search`) leaves the
    /// other's, whose search may have begun, as it is.
    pub(crate) fn end_sharing(&mut self) {
        self.utf8_post = Default::default();
        self.taxdb.take();
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:566-572
    /// What `blastdbcmd -info` lists under "Volumes:" for the database that
    /// [`SeqDb::open_in`] opens with the same arguments: the volumes of the first two levels
    /// of its alias tree and the alias files of the third, sorted by base name
    /// (`alias::info_volumes`). The alias files are read again; no volume file is opened.
    pub fn info_volumes(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
    ) -> Result<Vec<Vec<u8>>, SeqDbError> {
        alias::info_volumes(name, seqtype, path)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:110-153
    /// NCBI's guess of a database's type (`CSeqDB` of `eUnknown`, the programs' `guess`): `open`
    /// of each type of `types` in order. An exception of NCBI's reader
    /// ([`SeqDbError::is_seqdb_exception`]) moves on to the next type, and the last type's error is
    /// the one reported; a refusal of LOSAT's is reported at once, since NCBI may open that
    /// database as the type it tried.
    pub(crate) fn open_guessing<T>(
        types: &[SeqType],
        mut open: impl FnMut(SeqType) -> Result<T, SeqDbError>,
    ) -> Result<T, SeqDbError> {
        let mut types = types.iter().peekable();
        while let Some(&seqtype) = types.next() {
            match open(seqtype) {
                Err(error) if types.peek().is_some() && error.is_seqdb_exception() => {}
                opened => return opened,
            }
        }
        Err(SeqDbError::Internal(
            "no sequence type to open the database as".to_string(),
        ))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:929-936
    /// `FindVolumePaths` (with `paths`, `alias` and true) of the database that [`SeqDb::open_in`]
    /// opens with the same arguments: every volume path (without extension) and every alias file
    /// of its alias tree, each once, in NCBI's order (`SeqDB_CompareVolume`:
    /// [`SeqDb::compare_volume_paths`]). No volume file is opened.
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:952-966
    pub fn volume_and_alias_paths(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
    ) -> Result<(Vec<Vec<u8>>, Vec<Vec<u8>>), SeqDbError> {
        let paths = Self::tree_paths(&alias::resolve_in(name, seqtype, path)?);
        Ok((paths.volumes, paths.alias_files))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:929-982
    /// The names of the alias tree `tree`: the one owner of `volume_and_alias_paths` and of the
    /// names that an opening gives ([`SeqDb::open_search_naming`]).
    fn tree_paths(tree: &alias::AliasTree) -> VolumePaths {
        let mut alias_files = std::collections::BTreeSet::new();
        alias::collect_alias_files(&tree.root, &mut alias_files);
        VolumePaths {
            volumes: Self::sort_volume_set(tree.volumes.iter().cloned().collect()),
            alias_files: Self::sort_volume_set(alias_files),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:929-966
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2629-2668
    // No NCBI counterpart: the files that `-logfile` must not name (line WQA D23 on the command
    // line, D19b in LOSAT Web; one producer since D26). `ComputeMasks` runs after the volumes are
    // opened (`read_alias_tree`), so its error still leaves the volumes' files read.
    /// Single owner of the files that reading the BLAST database `name` (`seqtype`, `path`) checks
    /// or opens ([`DbReadPaths`]): the engine's own resolution and `ComputeMasks`
    /// (`alias::resolve_in_recording`, `alias::compute_masks_recording`), which record what they
    /// check or open, then the files of the alias files, the GI masks and the volumes found.
    pub(crate) fn read_paths(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
        db_use: DbUse,
    ) -> DbReadPaths {
        Self::read_paths_written(name, seqtype, path, db_use, None)
    }

    /// [`SeqDb::read_paths`] of a run that writes the alias file `written` before it opens
    /// `name` (`blastdb_aliastool`'s new alias file, `writedb::alias_file::read_paths`): the
    /// resolution finds that file and reads it as what the run writes ([`alias::WrittenAlias`]).
    pub(crate) fn read_paths_written(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
        db_use: DbUse,
        written: Option<&alias::WrittenAlias<'_>>,
    ) -> DbReadPaths {
        if !db_use.opens_database() {
            return DbReadPaths::default();
        }
        let mut recorded = Vec::new();
        let resolved =
            alias::resolve_in_recording(name, seqtype, path, Some(&mut recorded), written);
        let mut tree = match resolved {
            Ok(tree) => tree,
            Err(error) => {
                return DbReadPaths {
                    volumes: Vec::new(),
                    looked_up: recorded.len(),
                    files: recorded,
                    error: Some(error),
                    pending: Vec::new(),
                    reach: EntryReach::Sequences,
                }
            }
        };
        let masks = alias::compute_masks_recording(&mut tree.root, Some(&mut recorded));
        let volumes =
            Self::sort_volume_set(std::mem::take(&mut tree.volumes).into_iter().collect());
        let (mut found, mut pending, yields_no_entry) =
            Self::found_files(&tree, &volumes, seqtype, path, db_use);
        let mut reach = EntryReach::of(yields_no_entry);
        if db_use.has_unread_entry_batch() {
            // What the run reads where its batch asks every kind and not where it asks none
            // waits for the batch (`PendingRead::EntryBatch`), and so does whether it reaches a
            // sequence where those two answers differ (`EntryReach::Batch`).
            let floor = db_use.with_entry_batch(crate::blastdbcmd::EntryLookups::NONE);
            let (floor, _, floor_yields_no_entry) =
                Self::found_files(&tree, &volumes, seqtype, path, floor);
            if floor_yields_no_entry != yields_no_entry {
                reach = EntryReach::Batch;
            }
            pending.extend(
                found
                    .difference(&floor)
                    .map(|file| PendingRead::EntryBatch { file: file.clone() }),
            );
            found = floor;
        }
        let seen: std::collections::HashSet<Vec<u8>> = recorded.iter().cloned().collect();
        let looked_up = recorded.len();
        let mut files = recorded;
        files.extend(found.into_iter().filter(|file| !seen.contains(file)));
        pending.retain(|read| !seen.contains(read.file()));
        DbReadPaths {
            volumes,
            files,
            looked_up,
            error: masks.err(),
            pending,
            reach,
        }
    }

    /// The files of the resolved alias tree `tree` that [`SeqDb::read_paths`] adds to what the
    /// resolution recorded and that a run of `db_use` can open ([`DbUse::resolved`]): the alias
    /// files' metadata, the masks ([`db_use::MaskUse::files`]: the `MASKLIST` GI-mask files and
    /// each volume's `.nog`, or each volume's columns), and the component files of each of
    /// `volumes`, its id indexes as [`DbUse::reads_id_index`] tells from the files it has (line
    /// WQA D41: the missing file of a half pair that the volume's headers decide goes to the
    /// second set, [`PendingRead::Headers`], unread; a file of a complete pair goes to both, and
    /// the headers can take it out for a `-logfile` that names it; of a version 4 volume the use of
    /// the ids before the first that stops its lookup, [`DbUse::of_version4`], made apart only
    /// where it differs from `db_use`, as a `blastdbcmd` run's alone can: where the two are equal,
    /// the volume takes `db_use`, the same by construction, since an equal use resolves to the same
    /// use and takes the same lists). A run that opens no database ([`DbUse::opens_database`])
    /// reads none of them. The id lists of the alias files (`GILIST`, `TILIST`, `SEQIDLIST`,
    /// `TAXIDLIST`) add the files that look their ids up
    /// ([`DbUse::note_list`]), for every volume of the tree, and a filter of theirs the lookups of
    /// the profiles that it leaves out ([`DbUse::note_alias_filters`], of a search alone). The LMDB file of a version 5 volume is
    /// the one that its index file names ([`SeqDb::volume_lmdb_file`]), with the files beside it;
    /// a version 4 volume has none; where the index does not read, the run stops at it and the
    /// names beside the volume are counted. With them, whether `volumes` are some and none of
    /// them can yield a sequence ([`EntryReach::NoSequence`]).
    fn found_files(
        tree: &alias::AliasTree,
        volumes: &[Vec<u8>],
        seqtype: SeqType,
        path: &SearchPath,
        mut db_use: DbUse,
    ) -> (std::collections::BTreeSet<Vec<u8>>, Vec<PendingRead>, bool) {
        use crate::writedb::build_db::{LMDB_EXTENSIONS, VOLUME_EXTENSIONS};
        // A volume of version 4 looks up the ids before the first that stops its lookup
        // (`DbUse::of_version4`, row D35-ORD0); where that is `db_use` itself, it takes `db_use`.
        let v4 = db_use.of_version4();
        let mut db_use_v4 = (v4 != db_use).then(|| v4.resolved());
        db_use = db_use.resolved();
        alias::for_each_list_kind(&tree.root, &mut |kind| {
            db_use.note_list(kind);
            if let Some(use_v4) = db_use_v4.as_mut() {
                use_v4.note_list(kind);
            }
        });
        if alias::has_filters(&tree.root) {
            db_use.note_alias_filters();
        }
        let (columns, gi_mask_files, gi_of_oids) = db_use.masks().files(tree.gi_masks.is_some());
        let mut alias_files = std::collections::BTreeSet::new();
        alias::collect_alias_files(&tree.root, &mut alias_files);
        let mut files = std::collections::BTreeSet::new();
        let mut pending = Vec::new();
        let mol = seqtype.letter().as_bytes();
        let alias_suffix = match seqtype {
            SeqType::Nucleotide => b".nal".as_slice(),
            SeqType::Protein => b".pal".as_slice(),
        };
        let read = |extensions: &[&'static str]| -> Vec<&'static str> {
            extensions
                .iter()
                .copied()
                .filter(|ext| db_use.reads_extension(ext, seqtype))
                .collect()
        };
        for alias in &alias_files {
            files.insert(alias.clone());
            if db_use.reads_alias_metadata() {
                if let Some(stem) = strip_ascii_suffix(alias, alias_suffix) {
                    files.insert([stem, b".", mol, b"js"].concat());
                }
            }
        }
        if gi_mask_files {
            for mask_name in tree.gi_masks.iter().flatten() {
                gi_mask::read_paths(mask_name, path, &mut files);
            }
        }
        let (volume_read, lmdb_read) = (read(&VOLUME_EXTENSIONS), read(&LMDB_EXTENSIONS));
        let mut yields_no_entry = !volumes.is_empty();
        for volume in volumes {
            let lmdb_file = Self::volume_lmdb_file(volume, seqtype);
            let version5 = matches!(lmdb_file, Ok(Some(_)));
            let has = |ext: &str| {
                let file = [volume.as_slice(), b".", mol, ext.as_bytes()].concat();
                std::fs::metadata(path_of_bytes(&file)).is_ok_and(|meta| meta.is_file())
            };
            let volume_use = match db_use_v4 {
                Some(use_v4) if matches!(lmdb_file, Ok(None)) => use_v4,
                _ => db_use,
            };
            let yields = volume_use.volume_can_yield_entries(version5, lmdb_file.is_ok(), &has);
            yields_no_entry &= !yields;
            if yields {
                push_mol_extensions(&mut files, volume, mol, &volume_read);
            } else {
                let filtered: Vec<&str> = volume_read
                    .iter()
                    .copied()
                    .filter(|ext| !matches!(*ext, "hr" | "sq"))
                    .collect();
                push_mol_extensions(&mut files, volume, mol, &filtered);
            }
            for ext in ["si", "sd", "ni", "nd", "ti", "td"] {
                let file = || [volume.as_slice(), b".", mol, ext.as_bytes()].concat();
                match volume_use.reads_id_index(ext, version5, &has) {
                    db_use::IndexRead::No => {}
                    db_use::IndexRead::Yes => push_mol_extensions(&mut files, volume, mol, &[ext]),
                    kind @ (db_use::IndexRead::IfHeld | db_use::IndexRead::UnlessUnheld) => {
                        let complete = kind == db_use::IndexRead::UnlessUnheld;
                        if complete {
                            push_mol_extensions(&mut files, volume, mol, &[ext]);
                        }
                        pending.push(PendingRead::Headers {
                            file: file(),
                            volume: volume.clone(),
                            seqtype,
                            ext,
                            complete,
                            ti_pair: has("ti") && has("td"),
                        });
                    }
                    db_use::IndexRead::IfGiMisses => {
                        let complete = has(ext);
                        if complete {
                            push_mol_extensions(&mut files, volume, mol, &[ext]);
                        }
                        pending.push(PendingRead::GiMiss {
                            file: file(),
                            seqtype,
                            complete,
                        });
                    }
                }
            }
            match lmdb_file {
                Ok(Some(lmdb)) => {
                    for ext in &lmdb_read {
                        files.insert(filter::lmdb_file_beside(&lmdb, ext));
                    }
                }
                Ok(None) => {}
                Err(_) => push_mol_extensions(&mut files, volume, mol, &lmdb_read),
            }
            if columns {
                column::read_paths(&path_of_bytes(volume), seqtype, &mut files);
            }
            if gi_of_oids {
                push_mol_extensions(&mut files, volume, mol, &["og"]);
            }
            for ext in rps::RPS_EXTENSIONS {
                if db_use.reads_rps_file(ext) {
                    files.insert([volume.as_slice(), b".", ext.as_bytes()].concat());
                }
            }
            if db_use.reads_cdd_delta() {
                for kind in rps::CDD_DELTA_FILES {
                    files.insert([volume.as_slice(), kind.ext().as_bytes()].concat());
                }
            }
        }
        (files, pending, yields_no_entry)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2805-2817
    /// Scans a volume's `.nhr`/`.phr` headers to find which id-ISAM kinds (`string`, `gi`, `ti`)
    /// its sequences hold, and stops once `enough` says that those seen decide (a held id of the
    /// kind of the file that `-logfile` names, [`PendingRead::read`]): only for a file of an
    /// id-index pair that `-logfile` names. Falls back to
    /// [`db_use::HeldIdKinds::ALL`] if the volume or a header cannot be read.
    fn volume_held_id_kinds(
        volume: &[u8],
        seqtype: SeqType,
        enough: impl Fn(db_use::HeldIdKinds) -> bool,
    ) -> db_use::HeldIdKinds {
        let base = path_of_bytes(volume);
        let Ok(vol) = volume::Volume::open(&base, seqtype) else {
            return db_use::HeldIdKinds::ALL;
        };
        let mut kinds = db_use::HeldIdKinds::default();
        for oid in 0..vol.num_oids() {
            let Ok(set) = vol.defline_set(oid) else {
                return db_use::HeldIdKinds::ALL;
            };
            for defline in &set.deflines {
                for id in &defline.ids {
                    if let Ok(simplified) = isam::seqdb_simplify_seqid(id) {
                        match simplified.id_type {
                            isam::SeqDbIdType::String => kinds.string = true,
                            isam::SeqDbIdType::Gi => kinds.gi = true,
                            isam::SeqDbIdType::Ti => kinds.ti = true,
                            isam::SeqDbIdType::Pig | isam::SeqDbIdType::Oid => {}
                        }
                    }
                }
            }
            if enough(kinds) {
                break;
            }
        }
        kinds
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:217-233
    /// The LMDB file that the index file of the volume `volume` (its path without extension, as
    /// bytes) names, as the opening of the database finds it (`check_lmdb_names`: the name joined
    /// to the volume's directory, `alias::lmdb_path`): `None` for a version 4 volume, whose index
    /// names none. The error of an index file that does not read.
    fn volume_lmdb_file(volume: &[u8], seqtype: SeqType) -> Result<Option<Vec<u8>>, SeqDbError> {
        let base = path_of_bytes(volume);
        let index_path = volume::with_extension(&base, seqtype, "in");
        let header =
            index::IndexFile::read_mapped_header(&file::DbFile::open(&index_path)?, seqtype)?;
        Ok(header
            .lmdb_file
            .filter(|name| !name.is_empty())
            .map(|name| alias::lmdb_path(volume, &name)))
    }

    fn sort_volume_set(set: std::collections::BTreeSet<Vec<u8>>) -> Vec<Vec<u8>> {
        // `std::sort` of the set's (distinct) members: no two compare equal, so the order is
        // that of the comparison alone.
        let mut paths: Vec<Vec<u8>> = set.into_iter().collect();
        paths.sort_by(|a, b| alias::volume_order(a, b));
        paths
    }

    /// The order in which NCBI searches and numbers the volumes of a database
    /// (`SeqDB_CompareVolume`, the sort at the end of `FindVolumePaths`): by base name (the
    /// text after the last path separator, without an extension `.nal`, `.pal`, `.nin`,
    /// `.pin`, `.ndb` or `.pdb` after at least one other byte), then by the whole path. For
    /// volumes in one directory it is the byte order of the paths.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:190-197
    /// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbgeneral.hpp:975-979
    /// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:76-108
    pub fn compare_volume_paths(a: &Path, b: &Path) -> std::cmp::Ordering {
        alias::volume_order(
            a.as_os_str().as_encoded_bytes(),
            b.as_os_str().as_encoded_bytes(),
        )
    }

    /// The number of the volume that holds `ordinal` (`CSeqDBVolSet::FindVol`).
    pub fn volume_index(&self, ordinal: u32) -> Result<usize, SeqDbError> {
        self.find_volume(ordinal).map(|at| at.volume)
    }

    /// Opens the one database at the path `name` (without extension), taken
    /// as it is: a space or a double quote in it is a character of the path
    /// (`alias::resolve_one_name`). Everything else is as in [`SeqDb::open`],
    /// including NCBI's rule that a volume named in an alias file is looked
    /// for in the current directory first.
    #[cfg(test)]
    pub(crate) fn open_one_name(name: &str, seqtype: SeqType) -> Result<Self, SeqDbError> {
        let tree = alias::resolve_one_name(
            name.as_bytes(),
            seqtype,
            alias::LocalCopy::CurrentDir,
            &SearchPath::current_dir,
        )?;
        Self::open_tree(tree, seqtype, OPEN_USES, &[], None)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1612-1616
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1726
    /// Resolves the one database at the path `name` as `SeqDb::open_one_name` does and reads
    /// the header of each volume's index file as NCBI's constructor of `CSeqDB` reads it
    /// ([`index::IndexFile::read_mapped_header`]: a file that ends early reads as zeros to the end of
    /// its page), without opening the other files of the volumes and without reading the
    /// offset arrays: the cost does not grow with the number of sequences. Returns what
    /// `CSeqDB::GetDBMetaData` reads of the opened database: the title (`GetTitle`: the alias
    /// files' `TITLE`, else the volumes' titles), the date, the volume paths with their totals
    /// and the paths of the alias files (`FindVolumePaths` with `paths`, `alias` and true).
    /// `search` makes the search path whose directories `name` is looked for in
    /// (`alias::resolve_one_name`, made only where the answer depends on it) and that the message
    /// of a database which is not there names, while `report_name` is the database name named in
    /// NCBI's not-found diagnostic (NCBI's `m_OutputDbName` when files are placed at a host
    /// folder). The files `absent` are taken for absent: those that the removal of a database
    /// before the build kept (`writedb::build_db::delete_blast_db`), which NCBI's removal takes.
    pub(crate) fn locate_one_name_metadata(
        name: &[u8],
        report_name: &[u8],
        seqtype: SeqType,
        absent: &alias::AbsentFiles,
        search: &dyn Fn() -> SearchPath,
    ) -> Result<LocatedDatabase, SeqDbError> {
        let tree = alias::resolve_one_name_as(
            name,
            report_name,
            seqtype,
            alias::LocalCopy::CurrentDir,
            absent,
            search,
        )?;
        let display_dir = alias::host_display_dir(name, report_name);
        let map_error = |error: SeqDbError| match &display_dir {
            Some((host, shown)) => error.replace_path_prefix(host, shown),
            None => error,
        };
        let mut headers = Vec::with_capacity(tree.volumes.len());
        for volume_name in &tree.volumes {
            let index_path = volume::with_extension(&path_of_bytes(volume_name), seqtype, "in");
            let file = file::DbFile::open(&index_path).map_err(&map_error)?;
            headers.push(index::IndexFile::read_mapped_header(&file, seqtype).map_err(&map_error)?);
        }
        let bases: Vec<(PathBuf, Option<&[u8]>)> = tree
            .volumes
            .iter()
            .zip(&headers)
            .map(|(name, header)| {
                (
                    path_from_bytes(name.as_slice()),
                    header.lmdb_file.as_deref(),
                )
            })
            .collect();
        check_lmdb_names(&bases).map_err(&map_error)?;
        let version5 = headers.first().is_some_and(|header| {
            header
                .lmdb_file
                .as_ref()
                .is_some_and(|name| !name.is_empty())
        });
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:213-262
        // The opening opens the LMDB file of each run of volumes, at NCBI's join of the volume's
        // directory and the name its index holds, and compares the file's volume list with the
        // volumes, as `SeqDb::open_tree` does: the file the metadata counts and whose taxid file
        // it reads, which need not be the one makeblastdb wrote (a volume in the root directory,
        // a volume of the alias file found in the current directory).
        let lmdb_files = if version5 {
            let counts: Vec<i32> = headers
                .iter()
                .map(index::VolumeHeader::ncbi_num_oids)
                .collect();
            let ranges = VolumeRange::partition(&counts).map_err(|at| {
                map_error(SeqDbError::Unsupported {
                    path: bases[at].0.clone(),
                    message: "a volume of 2^31 sequences or more before it makes its OIDs overlap \
                              those of an earlier volume"
                        .to_string(),
                })
            })?;
            // Each volume's count as `Volume::num_oids` reads it: 0 where it is negative.
            let set_volumes: Vec<filter::LmdbSetVolume<'_>> = bases
                .iter()
                .zip(&counts)
                .zip(&ranges)
                .map(|(((base, name), &count), range)| filter::LmdbSetVolume {
                    base,
                    lmdb_name: name.unwrap_or_default(),
                    num_oids: u32::try_from(count).unwrap_or(0),
                    first_oid: range.first(),
                })
                .collect();
            // The opened entries are those of the runs, one each in their order.
            match filter::lmdb_set(&set_volumes, None) {
                Ok(entries) => entries
                    .into_iter()
                    .map(filter::LmdbEntry::into_lmdb)
                    .collect(),
                Err(SeqDbError::Unsupported { .. } | SeqDbError::NcbiCrashes { .. }) => {
                    filter::lmdb_groups(&set_volumes)
                        .into_iter()
                        .map(|(path, _)| path)
                        .collect()
                }
                Err(error) => return Err(map_error(error)),
            }
        } else {
            Vec::new()
        };
        let mut title = Vec::new();
        alias::walk_title(
            &tree.root,
            &|volume_name| {
                tree.volumes
                    .iter()
                    .position(|name| name == volume_name)
                    .map(|at| headers[at].title.clone())
            },
            &mut title,
        );
        let title = fix_string(&title).to_vec();
        let date = date::database_date(headers.iter().map(|header| fix_string(&header.date)))
            .map(<[u8]>::to_vec);
        let mut alias_files = std::collections::BTreeSet::new();
        alias::collect_alias_files(&tree.root, &mut alias_files);
        Ok(LocatedDatabase {
            title,
            date,
            version5,
            volume_totals: headers
                .iter()
                .map(|header| (header.num_oids, header.volume_length))
                .collect(),
            volumes: tree.volumes,
            alias_files: alias_files.into_iter().collect(),
            lmdb_files,
            display_dir,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.cpp:101-116
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:503-523
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:984-988
    // The number of sequences and the total length that NCBI takes from its
    // alias walk (seqdbalias.cpp:1189-1192, 1290-1293, 1575-1596) are the sums
    // over the volumes when no alias file has the keys NSEQ and LENGTH, or
    // when their values equal the sums below their nodes (`alias::check_sums`,
    // which rejects every other value).
    /// Opens the volumes of a resolved database, whose readers use the
    /// fields `uses` of the volumes' index headers ([`SeqDb::open_in_using`]). The index file of a
    /// volume of `open` (the volumes of an open database, in its order) is not read again, nor,
    /// with `lmdb`, an LMDB file whose volumes it holds; the LMDB files read here are added to it.
    fn open_tree(
        tree: alias::AliasTree,
        seqtype: SeqType,
        uses: Option<index::HeaderField>,
        open: &[Volume],
        lmdb: Option<&mut filter::LmdbLists>,
    ) -> Result<Self, SeqDbError> {
        let mut volumes = Vec::with_capacity(tree.volumes.len());
        let mut counts = Vec::with_capacity(tree.volumes.len());
        let mut ncbi_num_oids: i64 = 0;
        let mut total_length: u64 = 0;
        let mut max_length: Option<i32> = Some(0);
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1189-1192
        // NCBI's constructor walks every volume's counts. For one volume named alone they reach
        // nothing but what its reader writes; below an alias file they meet its values
        // (`alias::check_sums`), so every volume's must be known.
        let uses = if tree.volumes.len() == 1 && tree.root.subnodes.is_empty() {
            uses
        } else {
            uses.max(OPEN_USES)
        };
        for volume_name in &tree.volumes {
            let volume = match held_volume(open, volume_name) {
                Some(held) => held.open_again(),
                None => Volume::open(&path_of_bytes(volume_name), seqtype)?,
            };
            volume.index().require_open(uses)?;
            counts.push(volume.ncbi_num_oids());
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.cpp:101-116
            // NCBI holds the number of sequences in a signed 32-bit `int`
            // (seqdbimpl.cpp:948-949): each volume's range ends at its start plus its `int` count
            // (`SetStartAndEnd`), with signed overflow past `int` undefined.
            ncbi_num_oids += i64::from(volume.ncbi_num_oids());
            if i32::try_from(ncbi_num_oids).is_err() {
                return Err(SeqDbError::Unsupported {
                    path: volume.base().to_path_buf(),
                    message: "the database holds more sequences than a signed 32-bit count"
                        .to_string(),
                });
            }
            total_length = total_length
                .checked_add(volume.index().volume_length)
                .ok_or_else(|| SeqDbError::Format {
                    path: volume.base().to_path_buf(),
                    message: "the total length of the volumes overflows".to_string(),
                })?;
            // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:557-560
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:514-523
            // Each volume's `GetMaxLength()` returns its index file's `Uint4` `m_MaxLen` as a
            // signed `int` (a defined conversion, as `ncbi_protein_length`), and the volume set
            // starts its maximum at `0`, so a volume whose stored longest length is `2^31` or more
            // contributes `0`, for a protein and a nucleotide database alike (blastdbcmd `-info`:
            // `Longest sequence: 0 bases`, frozen row `hm_info` of `nonasc_xprog`).
            max_length = match volume.index().max_length() {
                Ok(longest) => max_length.map(|max| max.max(longest as i32)),
                Err(_) => None,
            };
            volumes.push(volume);
        }
        // Where a volume of a negative count makes two volumes' ranges share OIDs, NCBI reads
        // either volume for them (`FindVol`'s cache of the last volume used, which its threads
        // share): its searches vary from run to run (line RG item T8m-MIX).
        let volume_ranges =
            VolumeRange::partition(&counts).map_err(|at| SeqDbError::Unsupported {
                path: volumes[at].base().to_path_buf(),
                message: "a volume of 2^31 sequences or more before it makes its OIDs overlap \
                          those of an earlier volume"
                    .to_string(),
            })?;
        let num_oids = volume_ranges.last().map_or(0, |range| range.end());

        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdblmdbset.cpp:217-233
        let bases: Vec<(PathBuf, Option<&[u8]>)> = volumes
            .iter()
            .map(|volume| {
                (
                    volume.base().to_path_buf(),
                    volume.index().lmdb_file.as_deref(),
                )
            })
            .collect();
        check_lmdb_names(&bases)?;

        let mut title = Vec::new();
        alias::walk_title(
            &tree.root,
            &|volume_name| {
                tree.volumes
                    .iter()
                    .position(|name| name == volume_name)
                    .map(|at| volumes[at].index().title.clone())
            },
            &mut title,
        );
        let title = fix_string(&title).to_vec();

        let counts = Counts {
            num_seqs: ncbi_num_oids as i32,
            total_length,
            max_length: max_length.map(|max| max as u64),
            min_length: BLAST_SEQSRC_MINLENGTH,
        };
        let mut db = Self {
            seqtype,
            volumes,
            volume_ranges,
            num_oids,
            title,
            num_seqs: num_oids,
            counts,
            stats_num_seqs: 0,
            stats_total_length: 0,
            printed_num_seqs: counts.num_seqs,
            printed_total_length: total_length,
            volume_set_length: total_length,
            included_length: OnceLock::new(),
            parsed_seqids: OnceLock::new(),
            alias_totals: alias::AliasTotals::default(),
            all_bits_shape: alias::BitSetShape::new(
                0,
                u64::from(num_oids),
                alias::BitSetSpecial::None,
            ),
            oid_list_set_up: oid_list::OidListMark::default(),
            list_applied: false,
            alias_scanned: false,
            alias_range: (0, num_oids),
            oid_list_error: None,
            oid_list_fails_scan: false,
            listed_tree: None,
            unlisted_oid_list_error: None,
            search_reads_meet_oid_list: false,
            alias_cerr: Vec::new(),
            alias_cerr_taken: AtomicBool::new(false),
            name_cerr: std::sync::Mutex::new(Vec::new()),
            filter: None,
            search_path: None,
            taxdb: OnceLock::new(),
            reports_show_gis: false,
            reads_tax_names: true,
            positive_list: false,
            list_taxids: Vec::new(),
            list_gis: Vec::new(),
            name_records: OnceLock::new(),
            names_read: OnceLock::new(),
            opened_names: std::sync::Mutex::new(None),
            lookup_files: OnceLock::new(),
            lookup_isams: OnceLock::new(),
            mask_algorithms: OnceLock::new(),
            utf8_post: Default::default(),
            scope_utf8: AtomicBool::new(false),
            scope_utf8_ended: AtomicBool::new(false),
            scope_utf8_held: AtomicBool::new(false),
            mt_stop_at_negative: false,
            replaced_titles: AtomicBool::new(false),
            other_given: AtomicBool::new(false),
            version_reads: Default::default(),
            title_caches: Default::default(),
            formatter_keeps_scope: false,
        };
        // A volume list that NCBI opens and whose OIDs it then gets wrong
        // (`SeqDbError::Unsupported`) is refused by the lookups that need them, not here.
        if db.is_version5() {
            match db.lmdb_entries_of(lmdb) {
                Ok(_) | Err(SeqDbError::Unsupported { .. } | SeqDbError::NcbiCrashes { .. }) => {}
                Err(error) => return Err(error),
            }
        }
        db.read_alias_tree(tree.root, tree.volumes)?;
        Ok(db)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:94-139
    // `HasFilters` runs `ComputeMasks` (the OID ranges and the paths of the OID lists,
    // `alias::compute_masks`) after the volumes and the LMDB files are open. The walks of a value
    // that does not convert fail where NCBI's constructor reaches them, which depends on the list
    // and on the scan (`check_alias_values`). `x_GetNumSeqs` and `x_GetNumSeqsStats` are the `int`
    // of the walks' `Int8` (seqdbimpl.cpp:948-949); the filters make the OID list
    // (`alias::alias_oids`), which a list later intersects (`restrict`), and the iteration
    // range that its first build sets (`alias::top_iteration_range`), inside which a search reads
    // the list's OIDs. An `OIDLIST` that no node with both `NSEQ` and `LENGTH` covers makes the
    // constructor build the list and scan the totals (`alias::needs_totals_scan`, `scan_alias`):
    // an OID list file that fails is then the constructor's error (probes G1, G3, G6, G7 of line
    // RG D1b, exit status 2), which comes after a list's warnings and errors (`CSeqDBGiListSet`
    // resolves the list before the alias files' OID lists are read; probe S1 of review A of line
    // RG D1b-1) and before the walks of the counts (`oid_list_fails_scan`); else NCBI builds the
    // list at its first use, where that error comes (`build_oid_list`: `-info` never meets it,
    // probe G2a).
    /// Reads the counts, the OID ranges and lists and their errors from the alias tree `root` of
    /// the volumes `names` (the volume paths in the order of `self.volumes`).
    fn read_alias_tree(
        &mut self,
        mut root: alias::AliasNode,
        names: Vec<Vec<u8>>,
    ) -> Result<(), SeqDbError> {
        alias::compute_masks(&mut root)?;
        let tree = ListedTree { root, names };
        let read = self.read_listed_tree(&tree);
        if alias::reads_id_lists(&tree.root, self.is_version5()) {
            self.listed_tree = Some(Box::new(tree));
        }
        read
    }

    /// [`SeqDb::read_alias_tree`] of the alias tree `tree`, after NCBI's `ComputeMasks`.
    fn read_listed_tree(&mut self, tree: &ListedTree) -> Result<(), SeqDbError> {
        let (root, names) = (&tree.root, tree.names.as_slice());
        let at = |path: &[u8]| {
            names
                .iter()
                .position(|name| name == path)
                .expect("every volume of the alias tree is open")
        };
        let totals = alias::walk_totals(root, &|path| {
            let volume = &self.volumes[at(path)];
            (volume.ncbi_num_oids(), volume.index().volume_length)
        });
        let num_oids = self.num_oids();
        let scan = alias::needs_totals_scan(root);
        let mut cerr = Vec::new();
        let tree_oids = self.tree_oids(tree, alias::UserList::None, None, &mut cerr);
        self.alias_cerr = cerr;
        let oids = match tree_oids {
            Ok(oids) => oids,
            Err(failure) => {
                self.oid_list_error = Some(failure);
                self.oid_list_fails_scan = scan;
                alias::AliasOids {
                    words: None,
                    all_bits_shape: alias::BitSetShape::new(
                        0,
                        u64::from(num_oids),
                        alias::BitSetSpecial::None,
                    ),
                    mask_types: Vec::new(),
                    memb_bits: Vec::new(),
                    lists: Vec::new(),
                }
            }
        };
        let oids = self.set_tree_oids(oids);
        // `(int)` of the `Int8` walks.
        let nseq = totals.nseq.as_ref().map_or(0, |&value| value as i32);
        let length = totals.length.as_ref().map_or(0, |&value| value);
        let min = totals.min_seq_length.as_ref().map_or(0, |&value| value);
        self.counts = Counts {
            num_seqs: nseq,
            total_length: length,
            max_length: self.counts.max_length,
            min_length: if min <= 0 {
                BLAST_SEQSRC_MINLENGTH
            } else {
                min
            },
        };
        self.stats_num_seqs = totals.stats_nseq.as_ref().map_or(0, |&value| value as i32);
        self.stats_total_length = totals.stats_totlen.as_ref().map_or(0, |&value| value);
        self.printed_num_seqs = nseq;
        self.printed_total_length = length;
        self.alias_totals = totals;
        if self.oid_list_fails_scan {
            return Ok(());
        }
        if let Some(words) = oids.words {
            let range = alias::top_iteration_range(root, num_oids).unwrap_or((0, num_oids));
            self.alias_range = range;
            let bitset_end = oids.all_bits_shape.bitset_end(num_oids);
            let filter = filter::OidFilter::new_with_bitset_end(words, num_oids, bitset_end)
                .with_range(range);
            if scan {
                return self.scan_alias(filter);
            }
            self.num_seqs = filter.count();
            self.filter = Some(Box::new(filter));
            self.set_included_length(None);
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:556-562
    // `CSeqDBVolSet::GetNumOIDs`: the signed sum of every volume's `int` count (last volume's
    // `OIDEnd`, 0 if empty), which `CSeqDBOIDList` passes as the upper bound of `CSeqDB_BitSet`.
    pub(crate) fn volume_signed_oids(&self) -> i32 {
        self.volume_ranges
            .last()
            .zip(self.volumes.last())
            .map_or(0, |(range, volume)| range.start() + volume.ncbi_num_oids())
    }

    /// NCBI's OID list of the alias tree `tree` ([`alias::alias_oids`]) under the search's
    /// Pass 1 positive list `user` and Pass 2 rule `user_rule`; the lines of its reads of the id
    /// lists go to `cerr`.
    fn tree_oids(
        &self,
        tree: &ListedTree,
        user: alias::UserList<'_>,
        user_rule: Option<&filter::DeflineRule>,
        cerr: &mut Vec<Vec<u8>>,
    ) -> Result<alias::AliasOids, oid_list::OidListError> {
        let volumes: Vec<alias::TreeVolume<'_>> = tree
            .names
            .iter()
            .enumerate()
            .map(|(at, name)| alias::TreeVolume {
                name: name.as_slice(),
                range: self.volume_ranges[at],
                count: self.volumes[at].ncbi_num_oids(),
            })
            .collect();
        alias::alias_oids(
            &tree.root,
            &volumes,
            self.num_oids(),
            self.volume_signed_oids(),
            self.seqtype,
            self.is_version5(),
            user,
            user_rule,
            &|| self.lmdb_entries(),
            cerr,
        )
    }

    /// Gives the volumes their `OID_MASK_TYPE`, `MEMB_BIT` and the id lists of `oids`, and the
    /// database the shape of NCBI's bit set; returns `oids` without them.
    fn set_tree_oids(&mut self, mut oids: alias::AliasOids) -> alias::AliasOids {
        for (volume, &mask_type) in self.volumes.iter_mut().zip(&oids.mask_types) {
            volume.set_oid_mask_type(mask_type);
        }
        for (volume, &memb_bit) in self.volumes.iter_mut().zip(&oids.memb_bits) {
            volume.set_memb_bit(memb_bit);
        }
        for (at, lists) in std::mem::take(&mut oids.lists).into_iter().enumerate() {
            let start = self.volume_ranges[at].start();
            self.volumes[at].set_alias_lists(lists, start);
        }
        self.all_bits_shape = oids.all_bits_shape;
        oids
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:394-466
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:578-716
    // NCBI's `CSeqDB` opened with a list translates the alias files' id lists under it
    // (positive lists in Pass 1; both positive and negative seqid/taxid lists in version 5 Pass 2),
    // when its constructor builds the OID list to scan the totals, after the
    // list's own resolution: the alias files' OID list is made again under the list. Its failure
    // is the constructor's (`build_oid_list`); the failure without the list stays the reports'
    // where their database scans the totals (`unlisted_oid_list_error`).
    /// Makes the alias files' OID list again under the search's Pass 1 list `user` and Pass 2 rule
    /// `user_rule` of a database whose alias tree names id lists (`listed_tree`): the alias files'
    /// bits and iteration range (`filter`), the volumes' id lists and the shape of NCBI's bit set,
    /// or the failure (`oid_list_error`). Nothing changes for any other database.
    fn translate_alias_lists(
        &mut self,
        user: alias::UserList<'_>,
        user_rule: Option<&filter::DeflineRule>,
    ) {
        let Some(tree) = self.listed_tree.take() else {
            return;
        };
        let unlisted = self.oid_list_error.take();
        self.unlisted_oid_list_error = unlisted.filter(|_| self.oid_list_fails_scan);
        // NCBI builds the list once, under the search's list: its lines are those of the open
        // (`alias_cerr`), which read the same files.
        match self.tree_oids(&tree, user, user_rule, &mut Vec::new()) {
            Ok(oids) => {
                let oids = self.set_tree_oids(oids);
                if let Some(words) = oids.words {
                    let num_oids = self.num_oids();
                    let range =
                        alias::top_iteration_range(&tree.root, num_oids).unwrap_or((0, num_oids));
                    let bitset_end = oids.all_bits_shape.bitset_end(num_oids);
                    self.alias_range = range;
                    self.filter = Some(Box::new(
                        filter::OidFilter::new_with_bitset_end(words, num_oids, bitset_end)
                            .with_range(range),
                    ));
                }
            }
            Err(failure) => self.oid_list_error = Some(failure),
        }
        self.x_give_search_reads_oid_list_error();
        self.listed_tree = Some(tree);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:925-938 (at
    // `statistics`)
    // NCBI reads this length only in the searches' `BLAST_GapAlignSetUp` (blast_engine.c:1665,
    // 1752; blast_traceback_mt_priv.c:220), never where it opens a database: so neither the open
    // nor a program that does not search reads it (line RG T8n).
    /// The length of OID 0 that the statistics read when their total is not positive, read now:
    /// `None` when the total is positive or the volumes have no OID; the error of a read that
    /// NCBI's does not complete (`index::IndexFile`'s offset arrays past the mapped page). The
    /// read meets no failure of the search's OID list (`fail_search_reads_with_oid_list`), as
    /// NCBI's `GetSeqLength` builds no list.
    fn first_oid_length(&self) -> Result<Option<i64>, SeqDbError> {
        if self.statistics_total_length() > 0 {
            return Ok(None);
        }
        let Ok(SeqLocation {
            volume, vol_oid, ..
        }) = self.locate_oid(0)
        else {
            return Ok(None);
        };
        let volume = &self.volumes[volume];
        Ok(Some(match self.seqtype {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:932-938
            // `BlastSeqSrcGetSeqLen` returns NCBI's signed 32-bit `GetSeqLengthProt`, or a
            // nucleotide's `GetSeqLengthExact` (without its 32-bit overflow, approved
            // exception 40); any negative length becomes `-1`.
            SeqType::Protein => i64::from(volume.protein_length_i32(vol_oid)?).max(-1),
            SeqType::Nucleotide => volume.nucleotide_length_i64(vol_oid, 0)?.max(-1),
        }))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:126-133
    // NCBI opens a header file at the first read of a header of its volume
    // (`x_GetHdrAsn1Binary`, seqdbvol.cpp:2302-2310): a search program reads
    // the first one after its search, so a header file that is missing or
    // cannot be opened fails there, not here (`Volume::lazy_file`).
    /// Whether the database holds parsed Seq-ids, which a search program asks where NCBI makes its
    /// formatter, after the check of the XInclude formats
    /// (`algorithm::common::database::FormatterReads`): the first header of every volume is decoded
    /// with the ordinal-id decoder (`deflines`), whose error for any other Seq-id is
    /// `SeqDbError::Unsupported` (`SeqDbError::is_parsed_seqids`). `Ok(true)` when some volume's
    /// first header holds parsed Seq-ids; any other error of a first header is returned. A volume
    /// whose header file cannot be opened, mapped or read (missing, an `open` that fails, a first
    /// byte that the system does not give: [`SeqDbError::Map`], or a later read:
    /// [`SeqDbError::Read`]) is not checked: NCBI opens and maps a header file at its first read,
    /// and its error, or its SIGBUS, comes there (after the outfmt 0 prolog; line WQA D18). NCBI
    /// reads no header when it opens a database: a header that its read fails on
    /// (`SeqDbError::Ncbi`) fails where a report reads it, so the volume is classified by its next
    /// header (`first_deflines`).
    /// The check leaves no header file open: NCBI opens the header file of a volume only where a
    /// report reads a header of it, so that a search holds one of them for each volume with a hit,
    /// not for each volume. The answer is kept, so that a second question reads nothing.
    pub fn has_parsed_seqids(&self) -> Result<bool, SeqDbError> {
        if let Some(&parsed) = self.parsed_seqids.get() {
            return Ok(parsed);
        }
        let mut parsed = false;
        for (at, range) in self.volume_ranges.iter().enumerate() {
            if !range.is_empty() {
                match self.first_deflines(at) {
                    Ok(_)
                    | Err(
                        SeqDbError::NotFound(_)
                        | SeqDbError::Open { .. }
                        | SeqDbError::Map { .. }
                        | SeqDbError::Read { .. },
                    ) => {}
                    Err(error) if error.is_parsed_seqids() => parsed = true,
                    Err(error) => return Err(error),
                }
            }
        }
        Ok(*self.parsed_seqids.get_or_init(|| parsed))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_volume.cpp:88-137
    /// Whether some volume has an index of Seq-ids (`.pog`, a string or GI index, or version 5's
    /// `.pos`), which makeblastdb writes where it keeps parsed Seq-ids (`-parse_seqids`, or
    /// `-input_type blastdb` of a database that has them). makeprofiledb `-index true` deletes its
    /// `.pog` (makeprofiledb.cpp:369-374), so version 5 keeps `.pos` alone. So also for a volume of
    /// which a later sequence has them and the first, which alone [`SeqDb::has_parsed_seqids`] asks,
    /// has none. It reads no file.
    pub(crate) fn has_seqid_index(&self) -> bool {
        self.volumes.iter().any(Volume::has_seqid_index)
    }

    /// `deflines` of the first sequence of volume `at` (non-empty) whose header NCBI's read does
    /// not fail on, whether a list includes it or not, and with every definition line: the check
    /// reads the header as stored, before a taxid list's `DeflineRule`
    /// (`Volume::stored_deflines`), which would refuse a first sequence that the list leaves out.
    /// Its messages name the sequence's OID. No definition line when NCBI's read fails on every
    /// header of the volume (each report of them fails).
    fn first_deflines(&self, at: usize) -> Result<Vec<OrdinalDefline>, SeqDbError> {
        let volume = &self.volumes[at];
        let range = self.volume_ranges[at];
        // The check's own opening of the volume's header file, closed on return.
        let header_file = OnceLock::new();
        for vol_oid in range.locals() {
            let oid = range.oid(vol_oid);
            match self.ordinal_deflines(at, oid, volume.stored_deflines(vol_oid, &header_file)) {
                Err(SeqDbError::Ncbi(_)) => {}
                other => return other,
            }
        }
        Ok(Vec::new())
    }

    /// Whether the database is of format version 5 (its volumes' index files name an LMDB
    /// file; `open` refuses a mix of versions).
    pub fn is_version5(&self) -> bool {
        self.volumes.first().is_some_and(|volume| {
            volume
                .index()
                .lmdb_file
                .as_ref()
                .is_some_and(|name| !name.is_empty())
        })
    }

    /// Sequence type of the database.
    pub fn seqtype(&self) -> SeqType {
        self.seqtype
    }

    /// The number of included OIDs, the sequences a search reads: ordinal ids run from 0 to
    /// this number minus one. They are the OIDs of the volumes that the alias files' ranges
    /// (`FIRST_OID`, `LAST_OID`) and a list ([`SeqDb::restrict`]) include, inside the iteration
    /// range NCBI sets for the only alias file of a `-db` (without a list); iterations and
    /// schedules count them. NCBI's `GetNumSeqs` is another number, which the statistics
    /// ([`SeqDb::statistics`]) and the warning of [`SeqDb::filtered_empty`] read.
    pub fn num_seqs(&self) -> u32 {
        self.num_seqs
    }

    /// The OIDs of the volumes (`CSeqDB::GetNumOIDs`), included or not: the volume set holds
    /// no sequence when it is 0.
    pub fn num_oids(&self) -> u32 {
        self.num_oids
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:97-101
    /// `CSeqDB::GetNumOIDs` as NCBI's `int`: the end of the last volume's range, the signed sum
    /// of the volumes' counts ([`Volume::ncbi_num_oids`], negative for a stored count of 2^31 or
    /// more); [`SeqDb::num_oids`] is its part above 0, which the volumes' ranges share out
    /// (`VolumeRange`).
    pub fn ncbi_num_oids(&self) -> i32 {
        let sum: i64 = self
            .volumes
            .iter()
            .map(|volume| i64::from(volume.ncbi_num_oids()))
            .sum();
        // `open_tree` refuses a sum outside `int`.
        sum as i32
    }

    // NCBI reference (598d8ae6): c++/src/objtools/seqmasks_io/mask_bdb_reader.cpp:44-49
    /// Every OID of the volumes as an ordinal id ([`SeqDb::num_oids`] of them): the alias
    /// files' OID ranges (`FIRST_OID`, `LAST_OID`) no longer leave any out. For a reader that
    /// loops `GetNumOIDs` and reads each OID with `GetBioseq` of `oid`, which reads an OID outside
    /// the ranges too (dustmasker's `CMaskBDBReader`). Only before a list
    /// ([`SeqDb::restrict`]): the alias keys of lists are refused when the database opens.
    fn include_every_oid(&mut self) {
        debug_assert!(!self.list_applied, "include_every_oid after a list");
        self.filter = None;
        self.set_included_length(None);
        self.num_seqs = self.num_oids();
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:117-139
    /// Opens the database `name` for a reader that loops `GetNumOIDs` and reads each OID with
    /// `GetBioseq` of `oid` (dustmasker's `CMaskBDBReader`, which makes `CSeqDB` from `name` and
    /// `type`): [`SeqDb::open_search_in`], the errors of the walks of the alias files' counts that
    /// NCBI's constructor makes (those of [`SeqDb::check_alias_values`] without a list), and
    /// `include_every_oid`. LOSAT's refusals of the values that only a search reads
    /// differently are not made, as such a reader reads none of them: a negative `NSEQ`, a
    /// `LENGTH` of 0 or of 2^63 or more (NCBI 2.17.0 dustmasker reads them as it reads the
    /// database without the alias file: review 2 of line RG item K1, F5).
    pub fn open_every_oid_in(
        name: &[u8],
        seqtype: SeqType,
        path: &SearchPath,
    ) -> Result<Self, SeqDbError> {
        let mut db = Self::open_search_in(name, seqtype, path)?;
        db.check_alias_values()?;
        db.include_every_oid();
        Ok(db)
    }

    /// `CSeqDB::GetNumSeqs` of the search: the walk of `NSEQ` (the volumes' OIDs below the
    /// alias files without the key) without a list, the included OIDs with one. It is not the
    /// number of included OIDs ([`SeqDb::num_seqs`]) when an alias file has `NSEQ` or a range.
    pub fn ncbi_num_seqs(&self) -> i32 {
        self.counts.num_seqs
    }

    /// `CSeqDB::GetTotalLength` of the search: the walk of `LENGTH` (the volumes' lengths below
    /// the alias files without the key) without a list, NCBI's scanned total of the included
    /// OIDs with one (approximate for nucleotides: `restrict_taxids`).
    pub fn total_length(&self) -> u64 {
        self.counts.total_length
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:872-876
    /// `CSeqDB::GetVolumeLength`: the total length of the volumes, whatever the alias files and a
    /// list include (blastdbcheck's metadata test).
    pub fn volume_length(&self) -> u64 {
        self.volume_set_length
    }

    /// `CSeqDB::GetMaxLength`: the longest length of the volumes (an alias file's
    /// `MAX_SEQ_LENGTH` is never read), with a list of NCBI's scan as `total_length` (an `int` in
    /// NCBI, which a nucleotide of `2^31` bases or more passes: approved exception 40).
    /// A volume's that lies past NCBI's mapping of its index file is refused here
    /// (`index::IndexFile::max_length`), where NCBI reads it.
    pub fn max_length(&self) -> Result<u64, SeqDbError> {
        match self.counts.max_length {
            Some(longest) => Ok(longest),
            None => Err(self
                .volumes
                .iter()
                .find_map(|volume| volume.index().max_length().err())
                .expect("a volume's longest length is unknown")),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:231-261
    /// Whether NCBI's traceback fetches only parts of a sequence of this database
    /// (`s_SeqDbGetSupportsPartialFetching`): a nucleotide database whose longest sequence has
    /// 5000 bases or more and whose mean length (`GetTotalLength` over `GetNumSeqs`, at least 1,
    /// cut to NCBI's `Int4`) is 2048 or more. The error is that of `max_length`, which a
    /// protein database does not read.
    pub fn supports_partial_fetching(&self) -> Result<bool, SeqDbError> {
        if self.seqtype != SeqType::Nucleotide || (self.max_length()? as i32) < 5000 {
            return Ok(false);
        }
        let num_seqs = i64::from(self.ncbi_num_seqs().max(1));
        Ok(((self.total_length() as i64) / num_seqs) as i32 >= 2048)
    }

    /// `CSeqDB::GetMinLength`: without a list the walk of `MIN_SEQ_LENGTH` (0 for a branch of
    /// volumes alone: NCBI's index files store no shortest length), `BLAST_SEQSRC_MINLENGTH`
    /// when that is not positive; with a list the scanned shortest length of the included OIDs
    /// (`INT4_MAX` without any), which the preliminary cutoff of the protein programs reads
    /// (`BLAST_GapAlignSetUp`, `min_subject_length`).
    pub fn min_length(&self) -> i32 {
        self.counts.min_length
    }

    /// `CSeqDB::GetNumSeqsStats`: the walk of `STATS_NSEQ`, 0 without the key.
    pub fn num_seqs_stats(&self) -> i32 {
        self.stats_num_seqs
    }

    /// `CSeqDB::GetTotalLengthStats`: the walk of `STATS_TOTLEN`, 0 without the key.
    pub fn total_length_stats(&self) -> u64 {
        self.stats_total_length
    }

    // NCBI's reports open the database again without the list (`CBlastFormatUtil::
    // GetBlastDbInfo` reads a `CSeqDB` of the name alone): the `Database:` lines of the
    // pairwise report and the database counts of XML and JSON are the walks of the alias tree.
    /// The number of sequences the reports print: `GetNumSeqs` of the database without a list,
    /// NCBI's `int` (negative for a negative `NSEQ` or one of 2^31 or more).
    pub fn printed_num_seqs(&self) -> i32 {
        self.printed_num_seqs
    }

    /// The total length the reports print: `GetTotalLength` of the database without a list.
    pub fn printed_total_length(&self) -> u64 {
        self.printed_total_length
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:206-215
    /// Whether NCBI warns that the database is empty (`GetNumSeqs` of the search is 0:
    /// `report::query_warnings::EMPTY_DATABASE_MESSAGE` for each query): a list that kept no
    /// sequence of a database that has some, an alias file's `NSEQ 0`, or its `LENGTH` or
    /// `STATS_TOTLEN` over volumes without sequences. The search goes on over the included OIDs,
    /// which may be none. Where the first query batch fails instead
    /// ([`SeqDb::first_oid_read_fails`]), NCBI writes no warning.
    pub fn filtered_empty(&self) -> bool {
        self.counts.num_seqs == 0 && !self.first_oid_read_fails()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:905-938
    // `BlastSeqSrcGetTotLenStats` and `BlastSeqSrcGetTotLen` are the `Int8` of NCBI's `Uint8`
    // (seqsrc_seqdb.cpp:183-197). `CSeqDB::GetSeqLength` of OID 0 does not ask the list or the
    // ranges.
    /// The total length the statistics read before the OID 0 fallback: `STATS_TOTLEN`, else
    /// `GetTotalLength`, as NCBI's `Int8`.
    fn statistics_total_length(&self) -> i64 {
        let stats = self.stats_total_length as i64;
        if stats > 0 {
            stats
        } else {
            self.counts.total_length as i64
        }
    }

    /// The numbers of the database that NCBI's statistics read, with NCBI's types
    /// (`DbStatistics`): the setup's total and count (`BLAST_GapAlignSetUp`), the Gumbel block's
    /// length, the engine's `BlastSeqSrcGetTotLen`, the shortest and the average length. A total
    /// that is not positive reads the length of OID 0 here, as NCBI's setup does: its error is
    /// that read's (`SeqDb::first_oid_length`). The searches take them where NCBI makes its
    /// formatter, not where they open their database
    /// (`algorithm::common::database::FormatterReads`): a search that ends before reads no
    /// sequence file (line D35-E1).
    pub fn statistics(&self) -> Result<DbStatistics, SeqDbError> {
        let RequestNumbers {
            gumbel_db_length: total,
            request_count,
        } = self.request_numbers();
        let (setup_total, setup_count) = if total > 0 {
            (total, request_count)
        } else {
            match self.first_oid_length()? {
                Some(length) => (length, 1),
                None => (0, 0),
            }
        };
        Ok(DbStatistics {
            setup_total,
            setup_count,
            gumbel_db_length: total,
            engine_db_length: self.counts.total_length as i64,
            request_count,
            min_length: self.counts.min_length,
            average: self.average_length(),
        })
    }

    /// The numbers of the statistics that read no sequence (`DbStatistics::gumbel_db_length`,
    /// `DbStatistics::request_count`): what the BLAST archive's and the search strategy's requests
    /// take where the search opens its database, before NCBI makes its formatter.
    pub fn request_numbers(&self) -> RequestNumbers {
        RequestNumbers {
            gumbel_db_length: self.statistics_total_length(),
            request_count: if self.stats_num_seqs > 0 {
                self.stats_num_seqs
            } else {
                self.counts.num_seqs
            },
        }
    }

    /// The total length and the number of sequences that the statistics of a search read
    /// (`BLAST_CalcEffLengths`, `BlastSetup_GetScoreBlock`): `DbStatistics::setup_total` and
    /// `setup_count`, NCBI's `Int8` and `Int4`. The number is 0 for an alias file's `NSEQ 0`,
    /// which NCBI's average subject length divides by (`common::database::setup_count_refused`), and
    /// negative for a negative `NSEQ` or one of 2^31 or more (for unit tests).
    #[cfg(any(test, losat_fuzz))]
    pub fn statistics_numbers(&self) -> Result<(i64, i32), SeqDbError> {
        let statistics = self.statistics()?;
        Ok((statistics.setup_total, statistics.setup_count))
    }

    /// Whether every OID of the volumes is included and is its own ordinal id: no alias file's OID
    /// range (`FIRST_OID`, `LAST_OID`) and no list (`SeqDb::included_ordinal`).
    pub fn ordinal_ids_are_oids(&self) -> bool {
        self.filter.is_none()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:164-173
    /// Whether the total length of the statistics is not positive before their fallback to the
    /// length of OID 0 (`STATS_TOTLEN` and `GetTotalLength` are not: a list that kept no
    /// sequence, without `STATS_TOTLEN`, or of 2^63 or more): with no OID either, the first query
    /// batch's setup fails (`first_oid_read_fails`).
    pub fn statistics_length_is_empty(&self) -> bool {
        self.statistics_total_length() <= 0
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:932-936 (at
    // `statistics`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:240-251 (at
    // `common::database::PreliminaryReadError`): the `CSeqDBException` of that read is
    // `BLAST engine error: Database memory map file error` (exit status 3; psiblast's
    // `BLAST Database error: OID not found`, exit status 2).
    /// Whether the setup of the first query batch with a valid context fails: the statistics'
    /// total is not positive ([`SeqDb::statistics_length_is_empty`]), so NCBI reads the length of
    /// OID 0 (`GetSeqLength` of 0, which asks the volumes, not the list), and the volumes have no
    /// OID. An alias file's `LENGTH` or `STATS_TOTLEN` over such volumes makes the total positive:
    /// NCBI then reads no sequence and reports no hit (probes p4c_dp, p4c_dn of line RG D1a-2).
    pub fn first_oid_read_fails(&self) -> bool {
        self.statistics_length_is_empty() && self.num_oids() == 0
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:199-209
    /// `BlastSeqSrcGetAvgSeqLen`: `GetTotalLength` divided by the larger of 1 and `GetNumSeqs` (the
    /// alias files' `STATS_*` keys are not read), as NCBI's `Int4`.
    pub fn average_length(&self) -> i32 {
        let total = self.counts.total_length as i64;
        (total / i64::from(self.counts.num_seqs.max(1))) as i32
    }

    /// The errors and LOSAT's refusals of the alias files' values that NCBI's `CSeqDB` of the
    /// search meets (`read_alias_tree`): without a list the walks of `NSEQ`, `LENGTH`,
    /// `MIN_SEQ_LENGTH`, `STATS_NSEQ`, `STATS_TOTLEN` in that order; after a list
    /// ([`SeqDb::restrict`]) or with an `OIDLIST` that makes NCBI scan the totals
    /// (`alias::needs_totals_scan`), those of `STATS_NSEQ` and `STATS_TOTLEN` (the reports'
    /// database, opened again without the list, reads the others unless it scans too:
    /// [`SeqDb::read_name_records`]). NCBI's error is `SeqDbError::Ncbi`. Before them, an alias
    /// file's OID list file that fails where NCBI's constructor scans the totals (its build of
    /// the OID list, [`SeqDb::build_oid_list`]). [`SeqDb::open_in`] calls this; a search program
    /// opens with [`SeqDb::open_search_in`] and calls it after its list.
    pub fn check_alias_values(&self) -> Result<(), SeqDbError> {
        use alias::WalkKey;
        if self.oid_list_fails_scan {
            self.build_oid_list()?;
        }
        let keys: &[WalkKey] = if self.list_applied || self.alias_scanned {
            &[WalkKey::StatsNseq, WalkKey::StatsTotlen]
        } else {
            UNLISTED_WALK_KEYS
        };
        self.walk_errors(keys)
    }

    /// The first exception of the walks of `keys`, in that order.
    fn walk_errors(&self, keys: &[alias::WalkKey]) -> Result<(), SeqDbError> {
        match keys.iter().find_map(|&key| self.alias_totals.error(key)) {
            Some(exception) => Err(SeqDbError::Ncbi(exception.clone())),
            None => Ok(()),
        }
    }

    /// Title of the database.
    pub fn title(&self) -> &[u8] {
        &self.title
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:999-1035
    /// Date of the database, the latest date of its volumes (`date`), in the bytes of the index
    /// files; the exception of NCBI's `GetDate` where the dates of two volumes differ and one does
    /// not read as a time. It is worked out where it is asked, as NCBI's, and not at the opening:
    /// a search asks it of each name of its list alone, for every format
    /// ([`SeqDb::read_name_records`]), blastdbcmd once of the whole list (`blastdbcmd::open`).
    pub fn date(&self) -> Result<&[u8], crate::ncbi_exception::NcbiException> {
        date::database_date(
            self.volumes
                .iter()
                .map(|volume| fix_string(&volume.index().date)),
        )
    }

    /// The volumes, in the order of their ordinal ids.
    pub fn volumes(&self) -> &[Volume] {
        &self.volumes
    }

    /// The OIDs of each of [`Self::volumes`].
    pub(crate) fn volume_ranges(&self) -> &[VolumeRange] {
        &self.volume_ranges
    }

    // No NCBI counterpart: the process's room for the files that a search opens whatever its hits,
    // at their first use while its threads run (`SeqDb::on_demand_files`), made before the threads
    // start (`file::reserve_descriptors`); no file is opened.
    /// Makes room, before a search's threads start (those of a library call's run pool start at
    /// its first search too: `utils::threading::with_run_pool`), for the files that the search
    /// opens after this whatever its hits (`on_demand_files`, `mask` and `profiles` as there).
    /// The last step of a search's preparation of its database (`restrict_database` of the search
    /// programs), after its list and its mask.
    /// Deltablast's domain database is prepared while the pool of the search runs, the CLI's too:
    /// the room of `-db` holds its files (`DOMAIN_FILES`), and its own room comes after LOSAT's
    /// refusal of several volumes (`SearchProfiles::DomainDatabase`).
    /// Blastn's `-filtering_db` repeat database opens after this and before the threads start; its
    /// files and the search's own database's are never open at the same time in the first query
    /// batch, or lie below the room where an earlier search of a held database opened them, so the
    /// table holds the larger of their two rooms, not their sum
    /// (`RepeatFilter::open_before_threads`).
    /// Elsewhere than on Unix nothing is reserved, and nothing is counted (the count looks for the
    /// masks' files).
    pub(crate) fn reserve_on_demand_files(
        &self,
        mask: Option<MaskChoice<'_>>,
        profiles: SearchProfiles,
    ) {
        if cfg!(unix) {
            file::reserve_descriptors(self.on_demand_files(mask, profiles));
        }
    }

    /// The count of the files that a search of this database opens after its preparation whatever
    /// its hits (`reserve_on_demand_files`), where they are not open yet (they are then below the
    /// room's first descriptor), the one sum of its parts:
    /// - for each volume its header file, and where the volume holds a sequence of the search
    ///   (the alias files' ranges and the list applied: `OidMap::any_in`) its sequence file, each
    ///   only where it is on disk (`Volume::unopened_search_files`), but no sequence file of an RPS
    ///   volume, whose search reads the mapped `.rps` (`profiles` `SearchProfiles::Rps`,
    ///   `SearchProfiles::DomainDatabase`); there too, with a database mask by one of the GI masks
    ///   that the alias file names, the volume's `.nog` (`GiMasks::unopened_gi_index_file`), which
    ///   the reads of the masks of its sequences open;
    /// - with a database mask (`mask`: `-db_soft_mask`, `-db_hard_mask`) the files of the masks
    ///   that are not open yet (`unopened_mask_files`), which a name of an algorithm opens where
    ///   the search makes its formatter; none for the id -1 of a `-db` list, which no search looks
    ///   up (the record of a database of one name opens its columns whatever the id);
    /// - the files that the reports' opening of each name of a `-db` list alone opens there
    ///   (`name_files`): the GI masks that the names' records keep, and the most files that the
    ///   opening of one name holds until the next name's, which close before the search reads its
    ///   first header or sequence: the larger of those and of the volumes' files with the next
    ///   part's;
    /// - the profile files that an RPS search keeps open, for the database, not for each
    ///   volume (`rps::PROFILE_FILES`), or the files of deltablast's domain database
    ///   (`DOMAIN_FILES`), by `profiles`.
    ///
    /// A search whose queries are all invalid opens no sequence file, and the count holds them all
    /// the same: whether a query is valid is known where the search is set up, after the room.
    ///
    /// Not counted, as they open at their first use for a reported subject, which the room cannot
    /// know before the search: the lookups of the subjects' Seq-ids (each volume's ISAMs,
    /// `lookup::VolumeIsams`, and a version 5 database's LMDB file, `lookup::LookupFiles`, which
    /// the batches' prefetch keeps too) and the two files of the taxonomy database (`taxdb.bti`,
    /// `taxdb.btd`, opened once for the database: `SeqDb::taxdb`). A search of many volumes with
    /// threads can wait at the first of those openings as it would without the room. A list's
    /// lookups (`-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, `-ipglist`,
    /// `-negative_ipglist`, `-taxids`, `-negative_taxids`) open and close where the preparation
    /// applies the list, before the room (`SeqDb::restrict`).
    /// The room costs kernel memory only, not the process's resident memory: for 1,000 volumes
    /// without a mask a table of 4,096 descriptors, 32 KiB for its array of files and 512 bytes for
    /// each of its two bitmaps; never past the limit of open files (by default 1,024: a table of
    /// 1,024 descriptors, 8 KiB).
    pub(crate) fn on_demand_files(
        &self,
        mask: Option<MaskChoice<'_>>,
        profiles: SearchProfiles,
    ) -> usize {
        let table = self.mask_algorithms.get();
        // The algorithm that the search uses; a name's is not known before the table is read.
        let algorithm = mask.and_then(|mask| mask.id_in(table));
        let masks = match mask {
            None => 0,
            Some(MaskChoice::Id(-1)) if self.is_name_list() => 0,
            Some(_) => self.unopened_mask_files(algorithm),
        };
        let rps = matches!(
            profiles,
            SearchProfiles::Rps | SearchProfiles::DomainDatabase
        );
        let gi_masks = table
            .and_then(MaskAlgorithms::gi_masks)
            .filter(|masks| algorithm.is_some_and(|id| masks.has(id)));
        let included = self.oid_map();
        let volumes = self
            .volumes
            .iter()
            .enumerate()
            .map(|(at, volume)| {
                let range = self.volume_ranges[at];
                let searched = included.any_in(range.first(), range.end());
                let gi_index = match gi_masks {
                    Some(masks) if searched => masks.unopened_gi_index_file(at, volume),
                    _ => 0,
                };
                volume
                    .unopened_search_files(searched && !rps)
                    .saturating_add(gi_index)
            })
            .fold(0, usize::saturating_add);
        let beside = match profiles {
            SearchProfiles::None => 0,
            SearchProfiles::Rps => rps::PROFILE_FILES,
            SearchProfiles::DomainDatabase => rps::DOMAIN_PROFILE_FILES,
            SearchProfiles::Domain => DOMAIN_FILES,
        };
        let (kept, one_name) = self.name_files(mask.is_some(), algorithm);
        masks
            .saturating_add(kept)
            .saturating_add(one_name.max(volumes.saturating_add(beside)))
    }

    /// The files that the reports' opening of each name of a `-db` list alone opens where the
    /// search makes its formatter (`read_name_records`), counted from what the opening of the list
    /// read (`OpenedNames`; a name whose nodes it does not hold is looked for again, as that
    /// opening does), with `masked` for a search with a database mask and the database-wide id
    /// `algorithm` of its algorithm, where it is known, as two parts:
    /// - kept: the GI mask of that id of each name whose alias file names GI masks (`MASKLIST`,
    ///   `gi_mask::mask_place`, `gi_mask::mask_files`), once for each time the list gives the
    ///   name: its record keeps it, and the formatter opens it (`name_mask_details`); none for an
    ///   algorithm given by its name while the table of the list's mask columns, which gives its
    ///   id, is not read (reading it opens the columns);
    /// - one name's: the most files that the opening of one name holds until the next name's (the
    ///   last name's close before the search reads its first header or sequence): the index file
    ///   of each of its volumes where the volume opened again reads its arrays from that file
    ///   (`Volume::open_again`, `IndexFile::holds_offsets`) or where the database does not hold
    ///   the volume, and with `masked`, where the name has no GI masks, the files of its volumes'
    ///   mask columns, which the name's table of algorithms opens (`Volume::column_files`).
    ///
    /// Once the records are read, that GI mask of their tables where it is not open yet, and no
    /// name's; none for a database of one name, which is its own record.
    fn name_files(&self, masked: bool, algorithm: Option<i32>) -> (usize, usize) {
        if let Some(read) = self.names_read.get() {
            if read.list.is_none() {
                return (0, 0);
            }
            let kept = self
                .name_records()
                .iter()
                .filter_map(|record| match &record.mask_algorithms {
                    Some(Ok(table)) => table.gi_masks(),
                    Some(Err(_)) | None => None,
                })
                .map(|masks| algorithm.map_or(0, |id| masks.unopened_files(id)))
                .fold(0, usize::saturating_add);
            return (kept, 0);
        }
        let opened = self
            .opened_names
            .lock()
            .expect("the files that the opening of the list read");
        let Some(opened) = opened.as_deref() else {
            return (0, 0);
        };
        let path = match &self.search_path {
            Some(path) => path.clone(),
            None => SearchPath::current_dir(),
        };
        let volume =
            |at: usize| crate::utils::os_bytes::path_bytes(self.volumes[at].base()).into_owned();
        let mut kept = 0usize;
        let mut one_name = 0usize;
        for one in &opened.names {
            let Some(tree) = opened
                .trees
                .tree(one, volume)
                .or_else(|| alias::resolve_in(one, self.seqtype, &path).ok())
            else {
                continue;
            };
            if let (Some(id), Some(masks)) = (algorithm, &tree.gi_masks) {
                kept = kept.saturating_add(
                    gi_mask::mask_place(id, masks.len())
                        .map_or(0, |at| gi_mask::mask_files(&masks[at], &path)),
                );
            }
            let columns = masked && tree.gi_masks.is_none();
            let mut held = 0usize;
            for volume_name in &tree.volumes {
                let (index, column_files) = match held_volume(&self.volumes, volume_name) {
                    Some(volume) => (
                        !volume.index().holds_offsets(),
                        columns.then(|| volume.column_files()),
                    ),
                    None => (
                        true,
                        columns.then(|| {
                            2 * column::found_columns(&path_of_bytes(volume_name), self.seqtype)
                        }),
                    ),
                };
                held = held
                    .saturating_add(usize::from(index))
                    .saturating_add(column_files.unwrap_or(0));
            }
            one_name = one_name.max(held);
        }
        (kept, one_name)
    }

    /// Whether the database is a `-db` list of several names (`read_name_records`).
    fn is_name_list(&self) -> bool {
        match self.names_read.get() {
            Some(read) => read.list.is_some(),
            None => self
                .opened_names
                .lock()
                .expect("the files that the opening of the list read")
                .is_some(),
        }
    }

    /// The files that the masks of the database keep once open and that are not open yet: those of
    /// the GI mask of the id `algorithm` (`GiMasks::unopened_files`; none without an id) where the
    /// alias file names GI masks, else 2 for each column of each volume
    /// (`Volume::unopened_column_files`; 0 once the table of the algorithms is built, which opens
    /// them: `mask_algorithms`). The file names are looked for as their openings look for them;
    /// none is opened.
    fn unopened_mask_files(&self, algorithm: Option<i32>) -> usize {
        match self.mask_algorithms.get() {
            Some(table) => match (table.gi_masks(), algorithm) {
                (Some(masks), Some(id)) => masks.unopened_files(id),
                (_, _) => 0,
            },
            None => self
                .volumes
                .iter()
                .map(Volume::unopened_column_files)
                .fold(0, usize::saturating_add),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:245-275
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:416-425
    /// The place of NCBI's OID `oid` (`FindVol`), whether the alias files' ranges and a list
    /// include it or not: NCBI's reads by OID do not ask them. `OID not found` (`kOidNotFound`,
    /// seqdb.cpp:53) when no volume covers `oid`.
    pub fn locate_oid(&self, oid: u32) -> Result<SeqLocation, SeqDbError> {
        if oid < self.num_oids {
            let (volume, vol_oid) = VolumeRange::locate(&self.volume_ranges, oid);
            return Ok(SeqLocation {
                volume,
                vol_oid,
                id: oid,
            });
        }
        self.locate_raw_oid_past_end(oid)
            .ok_or_else(|| SeqDbError::Range("OID not found".to_string()))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvolset.hpp:262-275
    /// Cold fallback for `locate_oid` when `oid` is at or past `self.num_oids`: when a later
    /// negative-count volume cuts `m_NumOIDs` below an earlier volume's `OIDEnd`, `FindVol` still
    /// finds the first volume whose `[OIDStart, OIDEnd)` contains `oid` (such as `x_ScanTotals`
    /// or `blastdbcmd -entry all` visiting `m_RestrictEnd`).
    #[cold]
    fn locate_raw_oid_past_end(&self, oid: u32) -> Option<SeqLocation> {
        let oid_i32 = i32::try_from(oid).ok()?;
        for (volume, (vol, range)) in self.volumes.iter().zip(&self.volume_ranges).enumerate() {
            let start = range.start();
            let end = start + vol.ncbi_num_oids();
            if start <= oid_i32 && oid_i32 < end {
                return Some(SeqLocation {
                    volume,
                    vol_oid: u32::try_from(oid_i32 - start).ok()?,
                    id: oid,
                });
            }
        }
        None
    }

    /// The place of the ordinal id `ordinal`: the place of its OID ([`SeqDb::locate_oid`]),
    /// named by `ordinal`; also of an ordinal id past the included ones that names a profile the
    /// filter leaves out ([`SeqDb::outside_ordinal`], `find_outside`).
    fn find_volume(&self, ordinal: u32) -> Result<SeqLocation, SeqDbError> {
        if ordinal >= self.num_seqs {
            return self.find_outside(ordinal);
        }
        self.find_included(ordinal)
    }

    /// The place of the included ordinal id `ordinal` (below `num_seqs`), named by it.
    #[inline]
    fn find_included(&self, ordinal: u32) -> Result<SeqLocation, SeqDbError> {
        let at = self.locate_oid(self.oid(ordinal).get())?;
        Ok(SeqLocation { id: ordinal, ..at })
    }

    /// `find_volume` of an ordinal id past the included ones, out of line (only RPS-BLAST's
    /// reports read one, and the errors): the place of the OID that it names past them
    /// (`OidFilter::outside_oid`, [`SeqDb::outside_ordinal`]), else the error of an ordinal id
    /// outside the database.
    #[cold]
    #[inline(never)]
    fn find_outside(&self, ordinal: u32) -> Result<SeqLocation, SeqDbError> {
        match self
            .filter
            .as_deref()
            .and_then(|filter| filter.outside_oid(ordinal))
        {
            Some(oid) => {
                let at = self.locate_oid(oid)?;
                Ok(SeqLocation { id: ordinal, ..at })
            }
            None => Err(SeqDbError::Range(format!(
                "ordinal id {ordinal} is outside the database ({} sequences)",
                self.num_seqs
            ))),
        }
    }

    /// The place of the ordinal id `ordinal` where a block starts ([`SeqDb::next_block`],
    /// `x_next_blocks`, [`SeqDb::x_block_range`]): an included one only (below `num_seqs`), so
    /// that the blocks hold the sequences the search reads and end at the last of them. An
    /// ordinal id past the included ones that names a profile the filter leaves out
    /// ([`SeqDb::outside_ordinal`], which [`SeqDb::find_volume`] finds for the reports' reads of
    /// one sequence) starts none: its block would end where it starts, at its excluded OID
    /// (`included_end`), and the loops that read blocks until there is none would never end.
    fn find_block_start(&self, ordinal: u32) -> Option<SeqLocation> {
        if ordinal >= self.num_seqs {
            return None;
        }
        self.find_included(ordinal).ok()
    }

    /// The ordinal id of the OID `oid` (`SeqDb::locate_oid`), `None` where the alias files' ranges
    /// or a list leave it out (NCBI's `x_CheckOrFindOID` of a lookup by Seq-id, which then finds
    /// nothing: seqdbimpl.cpp:1414-1418) or past the volumes. RPS-BLAST searches every profile of
    /// its volumes by OID and its reports look them up by ordinal id
    /// (`rps_search::volumes::report_ordinal_ids`).
    pub fn included_ordinal(&self, oid: u32) -> Option<u32> {
        match &self.filter {
            None => (oid < self.num_oids()).then_some(oid),
            Some(filter) => filter.contains(oid).then(|| filter.rank(oid)),
        }
    }

    /// The ordinal id by which the reports read the profile of the OID `oid` that the alias
    /// files' ranges or a list leave out (`included_ordinal` gives none): one whose Seq-align id's
    /// lookup throws on the id itself, so that NCBI's reports write it as they write an included
    /// profile whose id throws, and one without a Seq-align, whose header alone is read
    /// (`rps_search::volumes::report_ordinal_ids`): an ordinal id
    /// past the included ones (`OidFilter::outside_ordinal`), which [`SeqDb::oid`] maps back to
    /// `oid` and every read by ordinal id takes. `None` for an included OID or one past the
    /// volumes.
    pub fn outside_ordinal(&self, oid: u32) -> Option<u32> {
        self.filter.as_deref()?.outside_ordinal(oid)
    }

    /// The OID in the database of the sequence at `at`, which the readers' messages name (the id
    /// that `at` was found by can be an ordinal id).
    pub(crate) fn location_oid(&self, at: &SeqLocation) -> u32 {
        self.volume_ranges[at.volume]
            .found_oid(i64::from(at.vol_oid))
            .unwrap_or(at.id)
    }

    /// `end` cut at the first OID of `volume` from `first` on that a taxid list excludes:
    /// a block of a restricted database holds consecutive OIDs.
    fn included_end(&self, volume: usize, first: u32, end: u32) -> u32 {
        match &self.filter {
            Some(filter) => {
                let range = self.volume_ranges[volume];
                range.local(filter.run_end(range.oid(first), range.oid(end)))
            }
            None => end,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:328-350
    // NCBI hands its search threads chunks of consecutive ordinal ids of a
    // fixed count. A LOSAT block is such a chunk cut by bytes instead: it
    // ends before the sequence that would pass `max_bytes`, and at the end of
    // its volume's OIDs, because one block is one read of one file. The cut does not
    // change which sequences are searched or their order.
    /// The block that starts at `first_ordinal`: as many following sequences
    /// of the same volume as fit `max_bytes` of the sequence file, at least
    /// one, up to the end of the volume's OIDs (`VolumeRange`, which a volume before one of a
    /// negative count ends short of its sequences). `None` when `first_ordinal` is past the last
    /// sequence.
    ///
    /// When the index file cannot be read here (`LOSAT_X_DBIDXREAD`), the
    /// block is the one sequence `first_ordinal`: reading it
    /// ([`SeqDb::read_block`]) reads the same index entries and returns the
    /// error where a block's read errors are reported.
    pub fn next_block(&self, first_ordinal: u32, max_bytes: u64) -> Option<BlockRange> {
        let SeqLocation {
            volume,
            vol_oid: first,
            ..
        } = self.find_block_start(first_ordinal)?;
        let end = self.volumes[volume]
            .block_end(first, max_bytes)
            .unwrap_or(first + 1)
            .min(self.volume_ranges[volume].locals().end);
        let end = self.included_end(volume, first, end);
        Some(BlockRange {
            volume,
            first,
            end,
            first_ordinal,
        })
    }

    /// EXPERIMENT (LOSAT_X_BNDBSMALL): the blocks that `next_block` gives from `first_ordinal`
    /// on, one after the other, up to `max` of them. The sequence offsets of a volume are read up to
    /// `X_LIST_ENTRIES` at a time (64 KiB; `BlockLister`) and kept for the next blocks, where `next_block` reads
    /// two entries and 1,024 more from the file for each block (`LOSAT_X_DBIDXREAD`; with the
    /// arrays held, both cut in memory): listing the 81,218 blocks of 256 KiB of
    /// ref_prok_rep_genomes took 183 ms, on one thread while the others waited, at every query
    /// batch (`v4-D12/STATE.md`, s30). The blocks are those of `next_block` (the same ends,
    /// `Volume::x_listed_block_end`, and the same cut at excluded OIDs).
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    pub fn x_next_blocks(&self, first_ordinal: u32, max_bytes: u64, max: usize) -> Vec<BlockRange> {
        self.x_next_blocks_in(first_ordinal, max_bytes, max, X_LIST_ENTRIES)
    }

    /// `x_next_blocks` with windows of at most `entries` offsets.
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    fn x_next_blocks_in(
        &self,
        first_ordinal: u32,
        max_bytes: u64,
        max: usize,
        entries: usize,
    ) -> Vec<BlockRange> {
        let mut blocks = Vec::new();
        let mut lister = BlockLister::with_most(entries);
        let mut next_ordinal = first_ordinal;
        while blocks.len() < max {
            let Some(range) = lister.next(self, next_ordinal, max_bytes) else {
                break;
            };
            blocks.push(range);
            next_ordinal = range.end_ordinal();
        }
        blocks
    }

    /// The block of the sequences `first_ordinal..end_ordinal`
    /// that the volume of `first_ordinal` holds (to `end_ordinal` or to the end of the volume),
    /// found without reading the index (`next_block` reads it to cut by bytes). `None` when the
    /// range is empty or `first_ordinal` is past the last sequence.
    pub fn x_block_range(&self, first_ordinal: u32, end_ordinal: u32) -> Option<BlockRange> {
        if first_ordinal >= end_ordinal {
            return None;
        }
        let SeqLocation {
            volume,
            vol_oid: first,
            ..
        } = self.find_block_start(first_ordinal)?;
        let end = self.volume_ranges[volume]
            .locals()
            .end
            .min(first.saturating_add(end_ordinal - first_ordinal));
        let end = self.included_end(volume, first, end);
        Some(BlockRange {
            volume,
            first,
            end,
            first_ordinal,
        })
    }

    /// The numbers of residues of the proteins of
    /// `x_block_range(first_ordinal, end_ordinal)`, from the index alone
    /// (`Volume::x_protein_lengths`).
    pub fn x_protein_lengths(
        &self,
        first_ordinal: u32,
        end_ordinal: u32,
    ) -> Result<Vec<u32>, SeqDbError> {
        let Some(range) = self.x_block_range(first_ordinal, end_ordinal) else {
            return Err(SeqDbError::Range(format!(
                "ordinal ids {first_ordinal}..{end_ordinal} are not a non-empty range of the database ({} sequences)",
                self.num_seqs()
            )));
        };
        self.volumes[range.volume].x_protein_lengths(range.first, range.end)
    }

    /// [`Self::x_protein_lengths_i32`] for an already-computed [`BlockRange`].
    pub fn x_protein_lengths_i32_range(&self, range: BlockRange) -> Result<Vec<i32>, SeqDbError> {
        let (volume, _) = self.volume_and_first_oid(range)?;
        volume.x_protein_lengths_i32(range.first, range.end)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
    /// [`Self::x_protein_lengths`] as NCBI's signed 32-bit `GetSeqLengthProt` lengths
    /// (`Volume::x_protein_lengths_i32`).
    pub fn x_protein_lengths_i32(
        &self,
        first_ordinal: u32,
        end_ordinal: u32,
    ) -> Result<Vec<i32>, SeqDbError> {
        let Some(range) = self.x_block_range(first_ordinal, end_ordinal) else {
            return Err(SeqDbError::Range(format!(
                "ordinal ids {first_ordinal}..{end_ordinal} are not a non-empty range of the database ({} sequences)",
                self.num_seqs()
            )));
        };
        self.volumes[range.volume].x_protein_lengths_i32(range.first, range.end)
    }

    /// Reads the sequences of `range` with one positioned read.
    pub fn read_block(&self, range: BlockRange) -> Result<SequenceBlock, SeqDbError> {
        let Some(volume) = self.volumes.get(range.volume) else {
            return Err(SeqDbError::Range(format!(
                "volume {} is outside the database ({} volumes)",
                range.volume,
                self.volumes.len()
            )));
        };
        volume.read_block(
            range.first,
            range.end,
            range.first_ordinal,
            self.volume_ranges[range.volume].oid(range.first),
        )
    }

    fn volume_and_first_oid(&self, range: BlockRange) -> Result<(&Volume, u32), SeqDbError> {
        let Some(volume) = self.volumes.get(range.volume) else {
            return Err(SeqDbError::Range(format!(
                "volume {} is outside the database ({} volumes)",
                range.volume,
                self.volumes.len()
            )));
        };
        Ok((volume, self.volume_ranges[range.volume].oid(range.first)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    /// Sets whether multithreaded DB-split scans stop at the first OID whose `GetSequence` length
    /// is negative (mirroring NCBI's `CSeqDBImpl::x_FillSeqBuffer` when `m_NumThreads` is positive).
    pub fn set_mt_stop_at_negative(&mut self, stop: bool) {
        self.mt_stop_at_negative = stop;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Sets whether NCBI's formatter keeps its scope across the query batches (`keeps`: BLAST XML,
    /// outfmt 5, which does not call `ResetScopeHistory`; `report::db_subject::FormatThrow::
    /// first_keeps_scope`), for the model of the blobs that a batch's prefetch meets (`batch_blobs`).
    pub fn set_formatter_keeps_scope(&mut self, keeps: bool) {
        self.formatter_keeps_scope = keeps;
    }

    /// Whether multithreaded DB-split scans stop at the first negative-length OID
    /// (`Self::set_mt_stop_at_negative`).
    pub fn mt_stop_at_negative(&self) -> bool {
        self.mt_stop_at_negative
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
    /// Checks raw OIDs in `start_oid..end_oid` for the first negative-length OID (and validates
    /// each scanned nucleotide's tail byte against its readable length).
    fn x_has_negative_in_oid_range(
        &self,
        start_oid: u32,
        end_oid: u32,
    ) -> Result<bool, SeqDbError> {
        const CHUNK: u32 = 131_072;
        if start_oid >= end_oid {
            return Ok(false);
        }
        let first_vol = self
            .volume_ranges
            .partition_point(|range| range.first() <= start_oid)
            .saturating_sub(1);
        for (vol_idx, volume) in self.volumes.iter().enumerate().skip(first_vol) {
            let range = self.volume_ranges[vol_idx];
            if range.is_empty() || range.end() <= start_oid {
                continue;
            }
            if range.first() >= end_oid {
                break;
            }
            let mut cur = range.local(start_oid.max(range.first()));
            let stop = range.local(end_oid.min(range.end()));
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1785
            // The scan's first read of an OID of the volume opens its sequence file, whose error
            // (a missing file) ends the search; a protein's length then comes from the index.
            if cur < stop {
                volume.open_sequence_file()?;
            }
            while cur < stop {
                let hi = stop.min(cur.saturating_add(CHUNK));
                let found = match self.seqtype {
                    SeqType::Protein => volume.x_first_negative_protein_in(cur, hi)?,
                    SeqType::Nucleotide => {
                        volume.x_first_negative_nucleotide_in(cur, hi, range.oid(cur))?
                    }
                };
                if found.is_some() {
                    return Ok(true);
                }
                cur = hi;
            }
        }
        Ok(false)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
    /// Checks the excluded OID span immediately preceding `range` (`gap_start..first_oid`) when
    /// [`Self::mt_stop_at_negative`] is enabled on a list-filtered database. Each block checks
    /// only its own preceding gap in parallel with block reads, leaving one stop mechanism across
    /// unfiltered and filtered searches.
    fn mt_gap_stopped_before_at(
        &self,
        range: BlockRange,
        first_oid: u32,
    ) -> Result<bool, SeqDbError> {
        if !self.mt_stop_at_negative {
            return Ok(false);
        }
        let Some(filter) = self.filter.as_deref() else {
            return Ok(false);
        };
        let (begin, _end) = filter.range();
        let gap_start = if range.first_ordinal == 0 {
            begin
        } else {
            filter.select(range.first_ordinal - 1) + 1
        };
        if gap_start >= first_oid {
            return Ok(false);
        }
        self.x_has_negative_in_oid_range(gap_start, first_oid)
    }

    /// [`Self::mt_gap_stopped_before_at`] for callers holding a [`BlockRange`].
    pub fn x_mt_gap_stopped_before(&self, range: BlockRange) -> Result<bool, SeqDbError> {
        let (_, first_oid) = self.volume_and_first_oid(range)?;
        self.mt_gap_stopped_before_at(range, first_oid)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1802
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1838
    // In a multithreaded DB-split scan of a list-filtered database, NCBI hands out chunks of raw
    // OIDs until the iteration range's end and reads every OID of a chunk, so it also reads the
    // excluded OIDs after the last included one, up to the first negative length. A negative
    // length there changes nothing (no included OID is left), so only the reads' errors matter.
    // The first read of an OID of a volume opens the volume's sequence file, so a later volume
    // whose file cannot be opened (missing) is NCBI's error where no negative length stops the
    // scan before it. A nucleotide's read also reads its last byte (`file[start + whole_bytes]`),
    // which LOSAT checks against the readable length (`Volume::x_first_negative_nucleotide_in`);
    // a protein's read reads no byte of the file (its length comes from the index), so for a
    // protein database LOSAT opens the files of the volumes the scan reaches first, and walks the
    // index for the stop only before a volume whose file does not open (no walk of the index of a
    // big list database, such as `nr` with a taxid list, whose files open).
    // NCBI's loop also reads the OID at the iteration range's end (before comparing it with the
    // end) and, in a volume after the first, compares the volume-relative OID with the DB-wide
    // range end and reads on past it as far as the chunk's byte budget goes. Under
    // PD-LOSAT-NCBI-DEFECTS approved exception 38 (Owner 2026-11-28, Q-D2-PASTEND=A), LOSAT never
    // reads the OID at or past the iteration range's end, so alias `FIRST_OID`/`LAST_OID` ranges
    // produce the range's valid result (NCBI's `-num_threads 1` bytes) at every thread count.
    /// The errors of NCBI's reads of the excluded OIDs in `from_oid..end` (where `end` is the
    /// exclusive end of the iteration range of a list-filtered database), up to the first
    /// negative length, when [`Self::mt_stop_at_negative`] is enabled; `Ok` in every other case.
    fn mt_check_trailing_excluded(&self, from_oid: u32) -> Result<(), SeqDbError> {
        if !self.mt_stop_at_negative {
            return Ok(());
        }
        let Some(filter) = self.filter.as_deref() else {
            return Ok(());
        };
        let (begin, end) = filter.range();
        if begin >= end || from_oid >= end {
            return Ok(());
        }
        if self.seqtype == SeqType::Protein {
            return self.x_open_reached_volumes(from_oid, end);
        }
        self.x_has_negative_in_oid_range(from_oid, end).map(|_| ())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:300-373
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1802
    // A search's scan asks for chunks of OIDs (`GetNextOIDChunk`, whose first call builds the OID
    // list) and reads their sequences; the first read of an OID of a volume opens the volume's
    // sequence file. One thread reads the included OIDs only, so it opens the volumes that hold
    // one, in order, and no other. The multithreaded scan (`x_FillSeqBuffer`, where `m_NumThreads`
    // is set: [`Self::mt_stop_at_negative`]) reads every raw OID of the iteration range from its
    // start, so it opens each volume of the range, in order, until the first negative length
    // stops it (`x_open_reached_volumes`, the walk of `mt_check_trailing_excluded`); under
    // PD-LOSAT-NCBI-DEFECTS approved exception 38 no read reaches the range's end.
    /// The error of the first read of NCBI's scan of a search that fails to open a sequence file,
    /// in the order of the scan's reads, after the failure of the OID list's build that every read
    /// meets ([`Self::fail_search_reads_with_oid_list`]); `None` where every file it opens opens.
    pub fn search_scan_open_error(&self) -> Option<SeqDbError> {
        if let Some(failure) = self.volumes.iter().find_map(Volume::sequence_read_failure) {
            return Some(failure);
        }
        if self.mt_stop_at_negative {
            let (begin, end) = self
                .filter
                .as_deref()
                .map_or((0, self.num_oids()), filter::OidFilter::range);
            return self.x_open_reached_volumes(begin, end).err();
        }
        let included = self.oid_map();
        self.volumes.iter().enumerate().find_map(|(at, volume)| {
            let range = self.volume_ranges[at];
            if !included.any_in(range.first(), range.end()) {
                return None;
            }
            volume.open_sequence_file().err()
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1802
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:694-710
    /// The errors of the opening of the sequence files by NCBI's reads of the raw OIDs
    /// `from_oid..scan_end` of the multithreaded scan (`mt_check_trailing_excluded`,
    /// `search_scan_open_error`): the file of each volume that holds one of them, in order, where
    /// no negative length before that volume stops the scan (`x_has_negative_in_oid_range`, walked
    /// only when a file does not open: also a nucleotide's check of its last byte before it).
    fn x_open_reached_volumes(&self, from_oid: u32, scan_end: u32) -> Result<(), SeqDbError> {
        if from_oid >= scan_end {
            return Ok(());
        }
        for (at, volume) in self.volumes.iter().enumerate() {
            let range = self.volume_ranges[at];
            if range.first() >= scan_end {
                break;
            }
            // NCBI's scan never reads in a volume of no OIDs (`FindVol`).
            if range.is_empty() || range.end() <= from_oid {
                continue;
            }
            if let Err(error) = volume.open_sequence_file() {
                let first = from_oid.max(range.first());
                if self.x_has_negative_in_oid_range(from_oid, first)? {
                    return Ok(());
                }
                return Err(error);
            }
        }
        Ok(())
    }

    /// [`Self::mt_check_trailing_excluded`] after the block `range` that holds the last included
    /// ordinal id (`range.end_ordinal()` is the number of included OIDs), read without stopping
    /// at a negative length (`stopped` false): NCBI reads on from the OID after the block.
    fn mt_check_after_last_block(
        &self,
        range: BlockRange,
        first_oid: u32,
        stopped: bool,
    ) -> Result<(), SeqDbError> {
        if stopped
            || self
                .filter
                .as_deref()
                .is_none_or(|filter| range.end_ordinal() != filter.count())
        {
            return Ok(());
        }
        self.mt_check_trailing_excluded(first_oid + range.len())
    }

    /// The errors of NCBI's multithreaded DB-split scan of a list-filtered database whose list
    /// includes no OID: the scan reads the raw OIDs of the whole iteration range
    /// (`mt_check_trailing_excluded` from its start), where LOSAT has no block to read. `Ok`
    /// when an OID is included (the block that holds the last one checks the OIDs after it),
    /// without a list, or without [`Self::mt_stop_at_negative`].
    pub fn mt_check_scan_without_blocks(&self) -> Result<(), SeqDbError> {
        match self.filter.as_deref() {
            Some(filter) if filter.count() == 0 => {
                self.mt_check_trailing_excluded(filter.range().0)
            }
            _ => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
    /// NCBI's multithreaded DB-split scan over the block `range`: `stopped` of the volume and the
    /// OID of the block's first sequence where the excluded OIDs before the block stop the scan
    /// (`mt_gap_stopped_before_at`), else what `read` reads of the block, with the errors of
    /// NCBI's reads of the excluded OIDs after the last included one where `read` did not stop at
    /// a negative length (`is_stopped`, `mt_check_after_last_block`). The one owner of the scan's
    /// order around a block, for the search's blocks (`mt_search_block`) and the check of one
    /// block of nucleotides (`check_nucleotide_search_block`).
    fn mt_scan<T>(
        &self,
        range: BlockRange,
        read: impl FnOnce(&Volume, u32) -> Result<T, SeqDbError>,
        stopped: impl FnOnce(&Volume, u32) -> T,
        is_stopped: impl FnOnce(&T) -> bool,
    ) -> Result<T, SeqDbError> {
        let (volume, first_oid) = self.volume_and_first_oid(range)?;
        if self.mt_gap_stopped_before_at(range, first_oid)? {
            return Ok(stopped(volume, first_oid));
        }
        let read = read(volume, first_oid)?;
        self.mt_check_after_last_block(range, first_oid, is_stopped(&read))?;
        Ok(read)
    }

    /// The search block of `range` that `read` reads from the volume (given the OID of the
    /// block's first sequence), in NCBI's scan (`mt_scan`): empty and stopped where the excluded
    /// OIDs before it stop the scan.
    fn mt_search_block(
        &self,
        range: BlockRange,
        read: impl FnOnce(&Volume, u32) -> SeqBlockResult,
    ) -> SeqBlockResult {
        self.mt_scan(
            range,
            read,
            |volume, first_oid| volume.empty_stopped_block(range.first_ordinal, first_oid),
            SequenceBlock::stopped_at_negative,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
    /// The checks of the nucleotides of `range` as the search reads them
    /// ([`Self::read_nucleotide_search_block`], honoring [`Self::mt_stop_at_negative`]), with the
    /// errors of that read, and their number and lengths, without a read of the sequence file
    /// where the offsets are in order (`Volume::check_nucleotide_search_block_mt`), in NCBI's scan
    /// (`mt_scan`).
    pub fn check_nucleotide_search_block(
        &self,
        range: BlockRange,
    ) -> Result<CheckedBlock, SeqDbError> {
        self.mt_scan(
            range,
            |volume, first_oid| {
                volume.check_nucleotide_search_block_mt(
                    range.first,
                    range.end,
                    range.first_ordinal,
                    first_oid,
                    self.mt_stop_at_negative,
                )
            },
            |_, _| CheckedBlock {
                stopped: true,
                ..CheckedBlock::default()
            },
            |checked| checked.stopped,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
    /// The block of `range` as the volume's search read gives it
    /// (`Volume::read_nucleotide_search_block_mt`, which stops at a negative length with
    /// [`Self::mt_stop_at_negative`]), without the scan's checks of the excluded OIDs around it
    /// (`mt_scan`): the reads of a database whose scan was checked once for the run
    /// (`algorithm::common::x_db_stream`, whose check is [`Self::check_nucleotide_search_block`]).
    pub fn x_read_nucleotide_scanned_block(&self, range: BlockRange) -> SeqBlockResult {
        let (volume, first_oid) = self.volume_and_first_oid(range)?;
        volume.read_nucleotide_search_block_mt(
            range.first,
            range.end,
            range.first_ordinal,
            first_oid,
            self.mt_stop_at_negative,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1784-1804
    /// Reads the protein sequences of `range` for a search (`Volume::read_protein_search_block`),
    /// validating `.psq` ranges without allocating bytes for proteins whose NCBI 32-bit length is
    /// not positive (`<= 0`).
    pub fn read_protein_search_block(
        &self,
        range: BlockRange,
    ) -> Result<SequenceBlock, SeqDbError> {
        self.mt_search_block(range, |volume, first_oid| {
            volume.read_protein_search_block_mt(
                range.first,
                range.end,
                range.first_ordinal,
                first_oid,
                self.mt_stop_at_negative,
            )
        })
    }

    /// Reads the one protein sequence `ordinal` for a search, skipping byte reads when its NCBI
    /// 32-bit length is not positive (`Volume::read_protein_search_block`).
    pub fn read_protein_search_sequence(&self, ordinal: u32) -> Result<SequenceBlock, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].read_protein_search_block(
            at.vol_oid,
            at.vol_oid + 1,
            at.id,
            self.location_oid(&at),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841,2350-2363
    /// Reads the nucleotide sequences of `range` for a search
    /// (`Volume::read_nucleotide_search_block_mt`), honoring [`Self::mt_stop_at_negative`].
    pub fn read_nucleotide_search_block(&self, range: BlockRange) -> SeqBlockResult {
        self.mt_search_block(range, |volume, first_oid| {
            volume.read_nucleotide_search_block_mt(
                range.first,
                range.end,
                range.first_ordinal,
                first_oid,
                self.mt_stop_at_negative,
            )
        })
    }

    /// Reads the one nucleotide sequence `ordinal` for search traceback or retrieval
    /// (`Volume::read_nucleotide_search_block_mt`, without stopping at negative lengths).
    pub fn read_nucleotide_search_sequence(&self, ordinal: u32) -> SeqBlockResult {
        self.read_nucleotide_search_sequence_at(self.find_volume(ordinal)?)
    }

    /// [`Self::read_nucleotide_search_sequence`] at `at`.
    pub fn read_nucleotide_search_sequence_at(&self, at: SeqLocation) -> SeqBlockResult {
        self.volumes[at.volume].read_nucleotide_search_block_mt(
            at.vol_oid,
            at.vol_oid + 1,
            at.id,
            self.location_oid(&at),
            false,
        )
    }

    /// Reads the one sequence `ordinal` (for traceback and reports).
    pub fn read_sequence(&self, ordinal: u32) -> Result<SequenceBlock, SeqDbError> {
        self.read_sequence_at(self.find_volume(ordinal)?)
    }

    /// Reads the one sequence at `at` (a block of one sequence whose first ordinal id is the id
    /// `at` was found by).
    pub fn read_sequence_at(&self, at: SeqLocation) -> Result<SequenceBlock, SeqDbError> {
        self.volumes[at.volume].read_block(
            at.vol_oid,
            at.vol_oid + 1,
            at.id,
            self.location_oid(&at),
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): [`SeqDb::read_sequence`] for a
    /// transient read of one sequence (`Volume::x_read_block_mapped`): a sequence whose file range
    /// is `utils::x_mapped::X_MAPPED_FROM` bytes or more on 64-bit glibc takes a buffer of
    /// `utils::x_mapped::X_BYTES` (an idle one with resident pages where there is one) and returns
    /// it when the [`XPooledBlock`] is dropped; a smaller sequence (or any sequence elsewhere) is
    /// read into a new buffer, as `read_sequence` does. The reads, checks and errors of
    /// `read_sequence`.
    pub(crate) fn x_read_sequence_pooled(&self, ordinal: u32) -> Result<XPooledBlock, SeqDbError> {
        self.x_read_sequence_mapped(ordinal).map(XPooledBlock::new)
    }

    /// No NCBI counterpart (only where the bytes are kept): [`SeqDb::read_sequence`] into
    /// `buffer` (taken, with the bytes its last user left in it, which the read writes over;
    /// `Volume::x_read_block_into`), which must hold the sequence's file range: the caller picks
    /// where the bytes are kept (BLASTP's reports, `ListedSubjects::x_read_shown`). The reads,
    /// checks and errors of `read_sequence`.
    pub(crate) fn x_read_sequence_into(
        &self,
        ordinal: u32,
        buffer: &mut Vec<u8>,
    ) -> Result<SequenceBlock, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].x_read_block_into(
            at.vol_oid,
            at.vol_oid + 1,
            ordinal,
            self.location_oid(&at),
            buffer,
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): the first `end` residues of protein
    /// `ordinal` (all of them where it has fewer, `usize::MAX`: the whole protein) between two
    /// `sentinel` bytes, in a new buffer of exactly those bytes, or of `least` residues and the
    /// two bytes where that is more, with the protein's number of residues
    /// (`Volume::x_read_protein_head`: the checks of `protein_length`, then those of the whole
    /// protein's range, before the buffer is allocated; then the read of those residues alone).
    /// Never a buffer of `utils::x_mapped::X_BYTES`, and no copy. For the reads of BLASTP's
    /// reports that keep a sequence's letters while the reports keep the pool's idle buffers for
    /// the subjects they show (`ListedSubjects::x_read_shown`): another sequence's letters shown
    /// for a subject (`report_prep::HeldLetters`) and those of psiblast's PSSM
    /// (`ListedTitles::pssm_letters`), each up to the end of the subject's positions that its
    /// readers read, and a found query's whole sequence (`report::query_bioseq::found_letters`):
    /// a long sequence then maps no buffer of the pool, and is not read past that end.
    pub(crate) fn x_read_protein_head(
        &self,
        ordinal: u32,
        end: usize,
        (sentinel, least): (u8, usize),
    ) -> Result<(Vec<u8>, usize), SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].x_read_protein_head(at.vol_oid, end, (sentinel, least))
    }

    /// The number of residues of protein `ordinal`, read from the index
    /// alone (`read_sequence(ordinal)`'s `protein(0).len()`).
    pub fn protein_length(&self, ordinal: u32) -> Result<u32, SeqDbError> {
        self.protein_length_at(self.find_volume(ordinal)?)
    }

    /// [`SeqDb::protein_length`] of the protein at `at`.
    pub fn protein_length_at(&self, at: SeqLocation) -> Result<u32, SeqDbError> {
        self.volumes[at.volume].protein_length(at.vol_oid)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
    /// The signed 32-bit length of protein `ordinal` as NCBI's `GetSeqLengthProt` returns it
    /// (`Volume::protein_length_i32`).
    pub fn protein_length_i32(&self, ordinal: u32) -> Result<i32, SeqDbError> {
        self.protein_length_i32_at(self.find_volume(ordinal)?)
    }

    /// [`SeqDb::protein_length_i32`] of the protein at `at`.
    pub fn protein_length_i32_at(&self, at: SeqLocation) -> Result<i32, SeqDbError> {
        self.volumes[at.volume].protein_length_i32(at.vol_oid)
    }

    /// [`Volume::protein_sequence_len_i32`] of the protein at `at`.
    pub fn protein_sequence_len_at(&self, at: SeqLocation) -> Result<i32, SeqDbError> {
        self.volumes[at.volume].protein_sequence_len_i32(at.vol_oid)
    }

    /// Validates that the sequence file opens and covers protein `ordinal` without reading its
    /// bytes (`Volume::check_protein_range`).
    pub fn check_protein_range(&self, ordinal: u32) -> Result<(), SeqDbError> {
        self.check_protein_range_at(self.find_volume(ordinal)?)
    }

    /// [`SeqDb::check_protein_range`] of the protein at `at`.
    pub fn check_protein_range_at(&self, at: SeqLocation) -> Result<(), SeqDbError> {
        self.volumes[at.volume].check_protein_range(at.vol_oid)
    }

    /// Reads `len` NCBIstdaa bytes from residue `offset` of the protein at `at` without reading
    /// the whole sequence (`Volume::read_protein_slice`).
    pub fn read_protein_slice_at(
        &self,
        at: SeqLocation,
        offset: u64,
        len: usize,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.volumes[at.volume].read_protein_slice(at.vol_oid, offset, len)
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): `read_block` with the bytes in the
    /// buffer that a worker keeps from one block to the next, `kept` (`Volume::x_read_block_into`;
    /// a block of 1 MiB or more that `kept` does not hold, in a buffer of `utils::x_mapped::X_BYTES`);
    /// `SequenceBlock::x_into_kept` gives the buffer back.
    pub fn x_read_block_into(
        &self,
        range: BlockRange,
        kept: &mut Vec<u8>,
    ) -> Result<SequenceBlock, SeqDbError> {
        let Some(volume) = self.volumes.get(range.volume) else {
            return Err(SeqDbError::Range(format!(
                "volume {} is outside the database ({} volumes)",
                range.volume,
                self.volumes.len()
            )));
        };
        volume.x_read_block_into(
            range.first,
            range.end,
            range.first_ordinal,
            self.volume_ranges[range.volume].oid(range.first),
            kept,
        )
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): [`Self::read_protein_search_block`] into
    /// the worker's buffer `kept` (`Volume::x_read_protein_search_block_into_mt`).
    pub fn x_read_protein_search_block_into(
        &self,
        range: BlockRange,
        kept: &mut Vec<u8>,
    ) -> SeqBlockResult {
        self.mt_search_block(range, |volume, first_oid| {
            volume.x_read_protein_search_block_into_mt(
                range.first,
                range.end,
                range.first_ordinal,
                first_oid,
                kept,
                self.mt_stop_at_negative,
            )
        })
    }

    /// No NCBI counterpart (only where the bytes are kept; NCBI lends its mapping of the file,
    /// `XStageBlock`): [`Self::read_nucleotide_search_block`] as blastn's preliminary stage reads
    /// a block: a last sequence whose stored bytes pass `whole` bytes deferred
    /// (`Volume::x_read_nucleotide_stage_block_mt`, with the checks and errors of that read in its
    /// order); `None`, or a function given with `whole` that returns false (LOSAT_X_BNREAD at `0`;
    /// called only for a block whose last sequence's data pass them): the whole block. With
    /// LOSAT_X_BNMAPPED, into the worker's buffer `kept`
    /// (`DbFile::x_read_range_into`), else into a new buffer.
    pub fn x_read_nucleotide_stage_block(
        &self,
        range: BlockRange,
        whole: Option<(u64, fn() -> bool)>,
        kept: Option<&mut Vec<u8>>,
    ) -> Result<XStageBlock, SeqDbError> {
        self.mt_scan(
            range,
            |volume, first_oid| {
                volume.x_read_nucleotide_stage_block_mt(
                    range.first,
                    range.end,
                    range.first_ordinal,
                    first_oid,
                    whole,
                    kept,
                    self.mt_stop_at_negative,
                )
            },
            |volume, first_oid| {
                XStageBlock::stopped(volume.empty_stopped_block(range.first_ordinal, first_oid))
            },
            XStageBlock::stopped_at_negative,
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): the stored bytes of a deferred
    /// sequence of a block of `range` (`XStageBlock`) from byte `from_byte` of its volume's
    /// sequence file into `buf`: one positioned read (`DbFile::read_exact_at`, also in
    /// WebAssembly), whose error is the reader's (`SeqDbError::Read`: the block's checks of its
    /// whole range passed).
    pub fn x_read_nucleotide_job(
        &self,
        range: &BlockRange,
        from_byte: u64,
        buf: &mut [u8],
    ) -> Result<(), SeqDbError> {
        self.volumes[range.volume].x_read_stage_bytes(from_byte, buf)
    }

    /// EXPERIMENT (LOSAT_X_BNMAPPED): [`Self::read_nucleotide_search_sequence`] with the bytes
    /// in a buffer that glibc maps from 1 MiB on.
    pub fn x_read_nucleotide_search_sequence_mapped(&self, ordinal: u32) -> SeqBlockResult {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].x_read_nucleotide_search_block_mapped(
            at.vol_oid,
            at.vol_oid + 1,
            ordinal,
            self.location_oid(&at),
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): the nucleotide `ordinal` for the
    /// traceback, its packed bytes left in the file where it has `min_bases` bases or more and the
    /// function given with it (called for such a sequence only) returns true
    /// (`Volume::x_read_listed_letters`), else read whole as
    /// [`Self::read_nucleotide_search_sequence`] does, or with `mapped` as
    /// [`Self::x_read_nucleotide_search_sequence_mapped`] does. Its checks and errors are theirs.
    pub fn x_read_listed_letters(
        &self,
        ordinal: u32,
        min_bases: Option<(u64, fn() -> bool)>,
        mapped: bool,
    ) -> Result<XListedLetters<'_>, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].x_read_listed_letters(
            at.vol_oid,
            ordinal,
            self.location_oid(&at),
            min_bases,
            mapped,
        )
    }

    /// No NCBI counterpart (only where the bytes are kept): `read_sequence` with the bytes in a
    /// buffer that glibc maps and pools via `utils::x_mapped::X_BYTES` from `X_MAPPED_FROM` bytes
    /// on (`Volume::x_read_block_mapped`). Used by `LOSAT_X_BNMAPPED` and
    /// `SeqDb::x_read_sequence_pooled`.
    pub fn x_read_sequence_mapped(&self, ordinal: u32) -> Result<SequenceBlock, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].x_read_block_mapped(
            at.vol_oid,
            at.vol_oid + 1,
            ordinal,
            self.location_oid(&at),
        )
    }

    /// The length in bases of nucleotide `ordinal`, read from the index and the last byte of
    /// its packed bases (no letters).
    pub fn nucleotide_length(&self, ordinal: u32) -> Result<usize, SeqDbError> {
        self.nucleotide_length_at(self.find_volume(ordinal)?)
    }

    /// [`SeqDb::nucleotide_length`] of the nucleotide at `at`.
    pub fn nucleotide_length_at(&self, at: SeqLocation) -> Result<usize, SeqDbError> {
        self.volumes[at.volume].nucleotide_length(at.vol_oid, self.location_oid(&at))
    }

    /// The length of nucleotide `ordinal` as NCBI's `GetSeqLengthExact` computes it, without the
    /// overflow of its 32-bit product (`Volume::nucleotide_length_i64`).
    pub fn nucleotide_length_i64(&self, ordinal: u32) -> Result<i64, SeqDbError> {
        self.nucleotide_length_i64_at(self.find_volume(ordinal)?)
    }

    /// [`SeqDb::nucleotide_length_i64`] of the nucleotide at `at`.
    pub fn nucleotide_length_i64_at(&self, at: SeqLocation) -> Result<i64, SeqDbError> {
        self.volumes[at.volume].nucleotide_length_i64(at.vol_oid, self.location_oid(&at))
    }

    /// The length of nucleotide `ordinal` as NCBI's `x_GetSequence` gives it to the readers of
    /// the letters (`Volume::nucleotide_letters_len`).
    pub fn nucleotide_letters_len(&self, ordinal: u32) -> Result<i64, SeqDbError> {
        self.nucleotide_letters_len_at(self.find_volume(ordinal)?)
    }

    /// The length of the nucleotide at `at` as NCBI's `x_GetSequence` gives it to the readers of
    /// the letters (`Volume::nucleotide_letters_len`). Inlined into each caller with the volume's
    /// reader (blastdbcmd reads it twice per sequence); its refusal stays out of line and cold.
    #[inline(always)]
    pub fn nucleotide_letters_len_at(&self, at: SeqLocation) -> Result<i64, SeqDbError> {
        self.volumes[at.volume].nucleotide_letters_len(at.vol_oid, self.location_oid(&at))
    }

    /// NCBI's `x_GetSequence` of the nucleotide at `at`: `None` for its null pointer, else the
    /// length (`Volume::nucleotide_sequence_or_null_i64`).
    pub fn nucleotide_sequence_or_null_i64_at(
        &self,
        at: SeqLocation,
    ) -> Result<Option<i64>, SeqDbError> {
        self.volumes[at.volume].nucleotide_sequence_or_null_i64(at.vol_oid, self.location_oid(&at))
    }

    /// [`SeqDb::nucleotide_iupac_range_at`] of nucleotide `ordinal`.
    #[cfg(any(test, losat_fuzz))]
    pub fn nucleotide_iupac_range(
        &self,
        ordinal: u32,
        from: usize,
        to: usize,
        rebuild: RebuildDna,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.nucleotide_iupac_range_at(self.find_volume(ordinal)?, from, to, rebuild)
    }

    /// The IUPAC letters `[from, to)` of the nucleotide at `at` as NCBI's `rebuild` writes them:
    /// the bases of the range and the ambiguity runs that overlap it, read without the rest of
    /// the sequence (`Volume::nucleotide_iupac_range`).
    pub fn nucleotide_iupac_range_at(
        &self,
        at: SeqLocation,
        from: usize,
        to: usize,
        rebuild: RebuildDna,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.volumes[at.volume].nucleotide_iupac_range(
            at.vol_oid,
            self.location_oid(&at),
            from,
            to,
            rebuild,
        )
    }

    /// [`SeqDb::nucleotide_iupac_at`] of nucleotide `ordinal`.
    pub fn nucleotide_iupac(
        &self,
        ordinal: u32,
        rebuild: RebuildDna,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.nucleotide_iupac_at(self.find_volume(ordinal)?, rebuild)
    }

    /// The IUPAC letters of the whole nucleotide at `at` as NCBI's `rebuild` writes them:
    /// [`SeqDb::nucleotide_iupac_range_at`] of `[0, length)`, the length read once, with the
    /// sequence's ambiguity data (`Volume::nucleotide_iupac`).
    pub fn nucleotide_iupac_at(
        &self,
        at: SeqLocation,
        rebuild: RebuildDna,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.volumes[at.volume].nucleotide_iupac(at.vol_oid, self.location_oid(&at), rebuild)
    }

    /// The length and the ambiguity runs that NCBI's `rebuild` of nucleotide `ordinal` writes,
    /// read once for any number of [`SeqDb::nucleotide_iupac_range_with`] calls on it.
    pub fn nucleotide_ambiguity(
        &self,
        ordinal: u32,
        rebuild: RebuildDna,
    ) -> Result<NucleotideAmbiguity, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].nucleotide_ambiguity(at.vol_oid, self.location_oid(&at), rebuild)
    }

    /// [`SeqDb::nucleotide_iupac_range_at`] of nucleotide `ordinal` with the length and the runs
    /// of [`SeqDb::nucleotide_ambiguity`] for the same `ordinal`: one read of the range's bytes.
    pub fn nucleotide_iupac_range_with(
        &self,
        ordinal: u32,
        from: usize,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<Vec<u8>, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].nucleotide_iupac_range_with(
            at.vol_oid,
            self.location_oid(&at),
            from,
            to,
            ambiguity,
        )
    }

    /// [`SeqDb::nucleotide_iupac_range_with`] as NCBI's formatters read the letters through its
    /// data loader (`Volume::loader_iupac_range_with`: slices of 65,536 bases).
    pub fn loader_iupac_range_with(
        &self,
        ordinal: u32,
        from: usize,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<Vec<u8>, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].loader_iupac_range_with(
            at.vol_oid,
            self.location_oid(&at),
            from,
            to,
            ambiguity,
        )
    }

    /// [`Volume::loader_read_check`] of nucleotide `ordinal` with the `ambiguity` that
    /// [`SeqDb::nucleotide_ambiguity`] read for it: the error of NCBI's data loader's read of the
    /// bases before `to` where it reads past ambiguity data shorter than their count.
    pub fn loader_read_check(
        &self,
        ordinal: u32,
        to: usize,
        ambiguity: &NucleotideAmbiguity,
    ) -> Result<(), SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].loader_read_check(self.location_oid(&at), to, ambiguity)
    }

    /// The IUPAC letters of the whole nucleotide `ordinal` as NCBI's formatters read them
    /// through its data loader (`SeqDb::loader_iupac_range_with` of `[0, length)`, the runs of
    /// NCBI's `Na8` rebuild).
    pub fn loader_iupac(&self, ordinal: u32) -> Result<Vec<u8>, SeqDbError> {
        let ambiguity = self.nucleotide_ambiguity(ordinal, RebuildDna::Na8)?;
        self.loader_iupac_range_with(ordinal, 0, ambiguity.length(), &ambiguity)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2222-2241
    /// The definition lines of `ordinal`: the title, `n` of `gnl|BL_ORD_ID|n`, where `n` is the
    /// stored number plus the first OID of the volume, as NCBI reports it, and the taxid (a
    /// record whose taxid does not decode is an `Err`, as in `defline_taxids`).
    pub fn deflines(&self, ordinal: u32) -> Result<Vec<OrdinalDefline>, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.ordinal_deflines(
            at.volume,
            self.location_oid(&at),
            self.volumes[at.volume].deflines(at.vol_oid),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2221-2240
    /// The header of `ordinal` as a report reads it: the ordinal-id definition lines
    /// (`deflines`, with their taxids), or every member and Seq-id (`defline_set`) of a record
    /// with parsed Seq-ids.
    pub fn read_header(&self, ordinal: u32) -> Result<SequenceHeader, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.sequence_header(
            at.volume,
            self.location_oid(&at),
            self.volumes[at.volume].header(at.vol_oid),
        )
    }

    /// The header of the OID `oid` (`locate_oid`), whether the alias files' ranges and a list
    /// include it or not, as NCBI's `GetSeqIDs` reads it (seqdbimpl.cpp:793-813, cited at
    /// `rps_search::volumes::report_ordinal_ids`): RPS-BLAST's Seq-aligns name every profile of a
    /// volume's results by it.
    pub fn read_header_of_oid(&self, oid: u32) -> Result<SequenceHeader, SeqDbError> {
        let at = self.locate_oid(oid)?;
        self.sequence_header(at.volume, oid, self.volumes[at.volume].header(at.vol_oid))
    }

    /// [`SeqDb::read_header_of_oid`] with every definition line the header stores
    /// (`Volume::stored_header`): the read of a volume that NCBI's RPS search of a database of
    /// several volumes searches bare, where neither a list nor the alias files' `OID_MASK_TYPE`
    /// reaches the Seq-aligns' ids.
    pub fn read_stored_header_of_oid(&self, oid: u32) -> Result<SequenceHeader, SeqDbError> {
        let at = self.locate_oid(oid)?;
        self.sequence_header(
            at.volume,
            oid,
            self.volumes[at.volume].stored_header(at.vol_oid),
        )
    }

    /// The `SequenceHeader` of the header `header` of the sequence `oid` (its OID, which the
    /// messages name) in `volume`.
    fn sequence_header(
        &self,
        volume: usize,
        oid: u32,
        header: Result<VolumeHeader, SeqDbError>,
    ) -> Result<SequenceHeader, SeqDbError> {
        match header? {
            VolumeHeader::Ordinal(deflines) => self
                .ordinal_deflines(volume, oid, Ok(deflines))
                .map(SequenceHeader::Ordinal),
            VolumeHeader::Parsed(set) => self
                .ordinal_set(volume, oid, set)
                .map(SequenceHeader::Parsed),
        }
    }

    /// The definition lines of `ordinal` with every member and every Seq-id
    /// (`seqid::ber::decode_full_set`), as NCBI's `GetHdr` gives them: the
    /// tag of a `general` id `BL_ORD_ID` is its OID in the database (the
    /// stored number plus the first OID of the volume).
    pub fn defline_set(&self, ordinal: u32) -> Result<DeflineSet, SeqDbError> {
        self.defline_set_at(self.find_volume(ordinal)?)
    }

    /// [`SeqDb::defline_set`] written over `set`, whose buffers are kept from one sequence to the
    /// next (`seqid::ber::decode_full_set_in`: sequential readers such as `seqmasks_io`).
    pub fn defline_set_in(&self, ordinal: u32, set: &mut DeflineSet) -> Result<(), SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.header_set_in(at, set)?;
        Ok(())
    }

    /// The member that NCBI's warning of a UTF8String read where a VisibleString is expected
    /// names (`seqid::ber::utf8_string_path`) for the header of `ordinal`: where NCBI's read of
    /// the record meets one before any failure. `None` also where the record cannot be read.
    /// The record is read again: for a read that noted such a string (`OrdinalDefline::utf8`,
    /// `DeflineSet::utf8`) or failed.
    #[cold]
    pub fn utf8_string_path(&self, ordinal: u32) -> Option<String> {
        self.utf8_string_path_at(self.find_volume(ordinal).ok()?)
    }

    // NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
    /// Whether NCBI's warning of a UTF8String read for a VisibleString is to be posted now:
    /// true once, at the first call (`ERR_POST_X_ONCE` posts once per process; a search opens
    /// its database once, so once per run of a program, whose other database shares the state:
    /// `share_utf8_post_of`).
    pub fn take_utf8_post(&self) -> bool {
        self.utf8_post
            .claimed
            .load(std::sync::atomic::Ordering::Relaxed)
            == 0
            && !self
                .utf8_post
                .posted
                .swap(true, std::sync::atomic::Ordering::Relaxed)
    }

    /// Whether the run has posted that warning (`take_utf8_post`), or a load of the model of its
    /// loads posts it (`claim_utf8_post`).
    pub fn utf8_posted(&self) -> bool {
        self.utf8_post
            .posted
            .load(std::sync::atomic::Ordering::Relaxed)
            || self
                .utf8_post
                .claimed
                .load(std::sync::atomic::Ordering::Relaxed)
                != 0
    }

    /// Whether a read of a header still names the member of that warning
    /// (`algorithm::common::database::HeaderReader::first_utf8`): the run has not posted it
    /// (`utf8_posted`), or the load that posts it is one that a run of the BLAST archive alone may
    /// not make (a prefetch's or a report's, `Utf8Load`) and no header read has decided it for that
    /// archive yet (`take_archive_utf8_post`).
    pub fn names_utf8_reads(&self) -> bool {
        if self
            .utf8_post
            .posted
            .load(std::sync::atomic::Ordering::Relaxed)
        {
            return false;
        }
        match self
            .utf8_post
            .claimed
            .load(std::sync::atomic::Ordering::Relaxed)
        {
            0 => true,
            claimed if claimed == Utf8Load::Pssm as u8 => false,
            _ => !self
                .utf8_post
                .archive_posted
                .load(std::sync::atomic::Ordering::Relaxed),
        }
    }

    /// `take_utf8_post` for a load of `kind` of the model of the run's loads
    /// (`scope_utf8_loads`), which writes the warning with the load's text where the program
    /// writes it: true once, and none of the run's other posts is taken after (`take_utf8_post`).
    /// A search of the batches again from the start forgets it (`restart_utf8_loads`).
    pub fn claim_utf8_post(&self, kind: Utf8Load) -> bool {
        !self
            .utf8_post
            .posted
            .load(std::sync::atomic::Ordering::Relaxed)
            && self
                .utf8_post
                .claimed
                .compare_exchange(
                    0,
                    kind as u8,
                    std::sync::atomic::Ordering::Relaxed,
                    std::sync::atomic::Ordering::Relaxed,
                )
                .is_ok()
    }

    /// Whether a call's first read of a header with such a string, whose warning a load of the
    /// model posted (`claim_utf8_post`, so `take_utf8_post` is false), posts it for the BLAST
    /// archive written after another format of the same search: the archive is that of a run of
    /// it alone, which makes the read and not that load where the load is a report's, or a
    /// prefetch's whose posts the archive does not save (not `archive_prefetches`: psiblast's
    /// archive alone prefetches at `INT_MAX`, and multi-round deltablast's,
    /// `report::query_warnings::query_posts`); a PSSM's read is the archive's own. True once. The
    /// first such read decides it, whatever the answer: no read after it names the member of
    /// that warning (`names_utf8_reads`).
    pub fn take_archive_utf8_post(&self, archive_prefetches: bool) -> bool {
        let claimed = self
            .utf8_post
            .claimed
            .load(std::sync::atomic::Ordering::Relaxed);
        if claimed != Utf8Load::Report as u8 && claimed != Utf8Load::Prefetch as u8 {
            return false;
        }
        let alone_unmade = claimed == Utf8Load::Report as u8 || !archive_prefetches;
        !self
            .utf8_post
            .archive_posted
            .swap(true, std::sync::atomic::Ordering::Relaxed)
            && alone_unmade
    }

    /// Whether a read of a header with such a string that a call has named
    /// (`names_utf8_reads`) posts that warning on the diagnostics where the call writes it: no
    /// load of the model of the run's loads has posted it (`claim_utf8_post`; else the read
    /// posts it for the BLAST archive alone at most, `take_archive_utf8_post`). What a batch's
    /// posts of its titles ask before the call's posts of that read are made (BLASTP's
    /// `ListedTitles::title_posts`), as the other callers ask the read's posts
    /// (`Posts::has_text`).
    pub fn utf8_read_posts(&self) -> bool {
        self.utf8_post
            .claimed
            .load(std::sync::atomic::Ordering::Relaxed)
            == 0
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:307-308
    /// Makes the state of NCBI's warning of a UTF8String read for a VisibleString `other`'s
    /// (`Utf8Post`): the warning comes once per process, of whichever database the read is
    /// (deltablast's `-rpsdb`, which takes `-db`'s where the domain search opens it). Called where
    /// this database opens, before any read of it has posted or claimed the warning.
    pub fn share_utf8_post_of(&mut self, other: &SeqDb) {
        debug_assert!(
            !self.utf8_posted(),
            "the UTF8String post shared after a read posted it"
        );
        self.utf8_post = std::sync::Arc::clone(&other.utf8_post);
    }

    /// The batches are searched and their loads modelled again from the start, nothing of the
    /// first model written (BLASTP's search of the batches before a failed one): no load posts
    /// the warning yet, of the run (`claim_utf8_post`, `end_scope_utf8_loads`) or of another
    /// answer's (`note_utf8_answer`).
    pub fn restart_utf8_loads(&self) {
        self.utf8_post
            .claimed
            .store(0, std::sync::atomic::Ordering::Relaxed);
        self.scope_utf8_ended
            .store(false, std::sync::atomic::Ordering::Relaxed);
        self.utf8_post
            .answers
            .lock()
            .expect("the answers that posted")
            .clear();
    }

    /// Notes the throw answer `answer`, whose formats' run alone (its state `run`, as
    /// `swap_utf8_run` took it out) posted NCBI's warning of a UTF8String header at one of its
    /// loads; nothing where none did.
    pub fn note_utf8_answer(&self, answer: usize, run: &Utf8RunState) {
        if run.claimed == 0 {
            return;
        }
        let mut answers = (self.utf8_post.answers.lock()).expect("the answers that posted");
        if !answers.contains(&answer) {
            answers.push(answer);
        }
    }

    /// The throw answers whose run alone posted that warning at a load so far
    /// (`note_utf8_answer`): the search's read posts it for the others only.
    pub fn utf8_answers(&self) -> Vec<usize> {
        (self.utf8_post.answers.lock())
            .expect("the answers that posted")
            .clone()
    }

    /// Swaps the run's state of NCBI's warning of a UTF8String header that the order of its posts
    /// and loads decides (`take_utf8_post`, `claim_utf8_post`, `end_scope_utf8_loads`) with
    /// `state`: the state of another run of the same search, NCBI's run alone of the formats of
    /// another answer (`algorithm::common::database::TaxdbRun::as_answer_run`); the posted and
    /// claimed warning are those of every database that shares them (`share_utf8_post_of`). What a
    /// reader met (`note_scope_utf8`) is the search's and stays.
    pub fn swap_utf8_run(&self, state: &mut Utf8RunState) {
        use std::sync::atomic::Ordering::Relaxed;
        state.posted = self.utf8_post.posted.swap(state.posted, Relaxed);
        state.claimed = self.utf8_post.claimed.swap(state.claimed, Relaxed);
        state.archive_posted = (self.utf8_post.archive_posted).swap(state.archive_posted, Relaxed);
        state.ended = self.scope_utf8_ended.swap(state.ended, Relaxed);
    }

    /// The state that `swap_utf8_run` swaps, as it is now (`SeqDb::search_state`).
    fn utf8_run_state(&self) -> Utf8RunState {
        use std::sync::atomic::Ordering::Relaxed;
        // Every field, so that a new one is decided here; `restart_utf8_loads` clears `answers`.
        let Utf8Post {
            posted,
            claimed,
            archive_posted,
            answers: _,
        } = &*self.utf8_post;
        Utf8RunState {
            posted: posted.load(Relaxed),
            claimed: claimed.load(Relaxed),
            archive_posted: archive_posted.load(Relaxed),
            ended: self.scope_utf8_ended.load(Relaxed),
        }
    }

    /// Notes that a reader read a title that holds a byte outside ' ' ..= '~' (a reported
    /// sequence's, `algorithm::common::database::HeaderReader`; a failed read's,
    /// `ErrorAfterBatchReports::title_posts`): the reads of NCBI's cache of header records are modelled from here
    /// on (`read_header_record`).
    #[cold]
    #[inline(never)]
    pub fn note_replaced_title(&self) {
        self.replaced_titles
            .store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// Notes that NCBI's lookup of a reported sequence's Seq-align id gives another sequence
    /// first (`algorithm::common::database::HeaderReader`): the loads of the batches' subjects
    /// may then read other sequences than those (`LoadedRecords` there).
    #[cold]
    pub fn note_other_given(&self) {
        self.other_given
            .store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// Notes that the lookup of the Seq-align id of the reported sequence `ordinal` read the
    /// headers of the sequences `oids` too (`lookup::SeqidLookup::take_versions`), as
    /// `note_other_given` does of the one that it gives.
    #[cold]
    pub fn note_version_reads(&self, ordinal: u32, oids: Vec<u32>) {
        let read = oids.into_iter().map(|oid| self.ordinal_of(oid)).collect();
        let mut noted = self
            .version_reads
            .lock()
            .unwrap_or_else(|held| held.into_inner());
        noted.insert(ordinal, read);
        self.note_other_given();
    }

    /// The sequences that `note_version_reads` noted for the reported sequence `ordinal`.
    #[cold]
    pub fn version_reads(&self, ordinal: u32) -> Vec<u32> {
        let noted = self
            .version_reads
            .lock()
            .unwrap_or_else(|held| held.into_inner());
        noted.get(&ordinal).cloned().unwrap_or_default()
    }

    /// Whether a lookup gave another sequence or read one's version (`note_other_given`).
    pub fn other_given(&self) -> bool {
        self.other_given.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Whether a reader read such a title (`note_replaced_title`).
    pub fn replaced_titles(&self) -> bool {
        self.replaced_titles
            .load(std::sync::atomic::Ordering::Relaxed)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1979-1988
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2071-2080
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbgeneral.hpp:1184-1195
    /// NCBI's read of the header record of the sequence at `at` through its volume's cache
    /// (`x_GetFilteredHeader` on the main thread, where NCBI makes the Seq-aligns of a search's
    /// results): whether it reads the record or finds it in its slot ([`HeaderRead`]), which the
    /// record holds after it in any case. The model starts at the first read of a title
    /// with a byte outside ' ' ..= '~' (`note_replaced_title`): every read after it leaves its
    /// record in its slot, whether it was there or not, and that title's own first read is a read
    /// of the record in any case, so the slots read before do not change an answer that matters.
    /// The loads still pending ([`SeqDb::pend_header_loads`]) come before it.
    #[cold]
    #[inline(never)]
    pub fn read_header_record(&self, at: SeqLocation) -> HeaderRead {
        self.with_title_caches(|caches| {
            for load in std::mem::take(&mut caches.pending_loads) {
                if let Some(loaded) = self.location_of(load.read) {
                    caches.load_unsure(loaded, false);
                }
            }
            let slot = caches.headers.slot(at);
            let read = if slot.iter().all(|held| held.vol_oid != at.vol_oid) {
                HeaderRead::Read
            } else {
                match slot.iter().find(|held| held.vol_oid != at.vol_oid) {
                    None => HeaderRead::Cached,
                    Some(other) => HeaderRead::Unsure((!caches.unmodelled_loads).then_some(*other)),
                }
            };
            slot.clear();
            slot.push(at);
            read
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
    /// NCBI's caches of header records empty again: rpsblast and rpstblastn open each volume anew
    /// for each query batch, and no load of the reports reads through what they open. The loads
    /// still pending go too.
    #[cold]
    #[inline(never)]
    pub(crate) fn reopen_header_caches(&self) {
        self.with_title_caches(|caches| {
            caches.headers = HeaderCache::default();
            caches.pending_loads.clear();
        });
    }

    /// A load of the sequence at `at` that NCBI may make or not, after the Seq-align reads of its
    /// batch: its slot may hold its header record from here on, or what it held (`HeaderCache`).
    /// `modelled`: whether LOSAT models the loads of the run ([`HeaderRead::Unsure`]).
    #[cold]
    #[inline(never)]
    pub fn header_load_unsure(&self, at: SeqLocation, modelled: bool) {
        self.with_title_caches(|caches| caches.load_unsure(at, modelled));
    }

    /// The loads `loads` that LOSAT does not model, after the Seq-align reads of their batch: each
    /// opens the slot of the sequence it reads ([`SeqDb::header_load_unsure`]) at the next read of
    /// a header record, but those that the walk of the batch's reports leaves out before it
    /// ([`SeqDb::narrow_header_loads`]).
    #[cold]
    #[inline(never)]
    pub fn pend_header_loads(&self, loads: &[HeaderLoad]) {
        self.with_title_caches(|caches| caches.pending_loads.extend_from_slice(loads));
    }

    /// Runs `narrow` on the loads still pending ([`SeqDb::pend_header_loads`]), which leaves out
    /// those that NCBI does not make.
    #[cold]
    #[inline(never)]
    pub fn narrow_header_loads(&self, narrow: impl FnOnce(&mut Vec<HeaderLoad>)) {
        self.with_title_caches(|caches| narrow(&mut caches.pending_loads));
    }

    /// Runs `use_caches` on the models of NCBI's caches that the reads of titles that post meet
    /// ([`TitleCaches`]), made at their first use.
    fn with_title_caches<T>(&self, use_caches: impl FnOnce(&mut TitleCaches) -> T) -> T {
        let mut caches = self
            .title_caches
            .lock()
            .expect("the title caches are not poisoned");
        use_caches(caches.get_or_insert_with(Box::default))
    }

    /// The model of NCBI's cache of header records (`read_header_record`), and of its cache of
    /// released blobs (`batch_blobs`), back to a run's start, for a search again of batches whose
    /// reads NCBI made once (BLASTP's batches before a failed one).
    #[cold]
    #[inline(never)]
    pub fn restart_header_reads(&self) {
        *self
            .title_caches
            .lock()
            .expect("the title caches are not poisoned") = None;
    }

    // No NCBI counterpart: NCBI searches and formats each query batch once; LOSAT searches a query
    // block's batches before a failed one again (`algorithm::blastp` `search_after_formatter`).
    /// The loads' posts of NCBI's warning of a UTF8String header and the model of NCBI's caches
    /// of header records at a query block's start ([`ReadsMark`]), to which
    /// [`SeqDb::restore_reads`] goes back, as [`SeqDb::restart_utf8_loads`] and
    /// [`SeqDb::restart_header_reads`] go back to the run's start.
    pub fn reads_mark(&self) -> ReadsMark {
        use std::sync::atomic::Ordering;
        ReadsMark {
            utf8_claimed: self.utf8_post.claimed.load(Ordering::Relaxed),
            utf8_answers: self.utf8_answers(),
            scope_utf8_ended: self.scope_utf8_ended.load(Ordering::Relaxed),
            title_caches: self
                .title_caches
                .lock()
                .expect("the title caches are not poisoned")
                .clone(),
        }
    }

    /// Back to the reads of `mark` ([`SeqDb::reads_mark`]).
    pub fn restore_reads(&self, mark: ReadsMark) {
        use std::sync::atomic::Ordering;
        (self.utf8_post.claimed).store(mark.utf8_claimed, Ordering::Relaxed);
        *(self.utf8_post.answers.lock()).expect("the answers that posted") = mark.utf8_answers;
        self.scope_utf8_ended
            .store(mark.scope_utf8_ended, Ordering::Relaxed);
        *self
            .title_caches
            .lock()
            .expect("the title caches are not poisoned") = mark.title_caches;
    }

    /// The run's start, before its first search ([`RunReadsMark`]), to which
    /// [`SeqDb::restart_run`] goes back.
    pub fn run_mark(&self) -> RunReadsMark {
        use std::sync::atomic::Ordering::Relaxed;
        RunReadsMark {
            reads: self.reads_mark(),
            utf8_posted: self.utf8_post.posted.load(Relaxed),
            utf8_archive_posted: self.utf8_post.archive_posted.load(Relaxed),
            alias_cerr_taken: self.alias_cerr_taken.load(Relaxed),
            oid_list_set_up: self.oid_list_set_up.bits(),
            scope_utf8: self.scope_utf8.load(Relaxed),
            replaced_titles: self.replaced_titles.load(Relaxed),
            other_given: self.other_given.load(Relaxed),
            version_reads: (self.version_reads.lock())
                .expect("the version reads are not poisoned")
                .clone(),
        }
    }

    /// Back to the run's start `mark` ([`SeqDb::run_mark`]): a search from here on makes every
    /// text of the run again, those too that are written once. [`SeqDb::restore_reads`] keeps
    /// these, as a return to a query block's start does not write the blocks before again.
    pub fn restart_run(&self, mark: RunReadsMark) {
        use std::sync::atomic::Ordering::Relaxed;
        self.restore_reads(mark.reads);
        self.utf8_post.posted.store(mark.utf8_posted, Relaxed);
        (self.utf8_post.archive_posted).store(mark.utf8_archive_posted, Relaxed);
        self.alias_cerr_taken.store(mark.alias_cerr_taken, Relaxed);
        self.oid_list_set_up.restore(mark.oid_list_set_up);
        self.scope_utf8.store(mark.scope_utf8, Relaxed);
        self.replaced_titles.store(mark.replaced_titles, Relaxed);
        self.other_given.store(mark.other_given, Relaxed);
        *(self.version_reads.lock()).expect("the version reads are not poisoned") =
            mark.version_reads;
    }

    /// What NCBI's read of the header record of the sequence at `at` posts for the bytes outside
    /// ' ' ..= '~' of its titles (`seqid::ber::title_replaced_chars`), with the post prefix
    /// `prefix` (`blastp`), each text made where it is written; none where the record cannot be
    /// read (its reader fails elsewhere).
    #[cold]
    #[inline(never)]
    pub fn title_posts_at(
        &self,
        at: SeqLocation,
        prefix: &str,
    ) -> crate::report::serial::encoder::ReplacedPosts {
        let Ok(record) = self.volumes[at.volume].header_bytes(at.vol_oid) else {
            return Default::default();
        };
        crate::report::serial::encoder::ReplacedPosts::new(
            prefix,
            crate::seqid::ber::title_replaced_chars(&record),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2318-2347
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2224-2240
    /// Whether the Bioseq that NCBI loads for the sequence at `at` holds its header written again
    /// from the set it read (`x_GetFilteredBinaryHeader`: the read changed the set), not the stored
    /// bytes: a volume after the first makes the tag of each `BL_ORD_ID` id its OID in the database
    /// (`adjust_ordinal_tags`), so its titles hold `#` for the bytes the read replaced, and a read
    /// of that header posts nothing. `false` where the record cannot be read (its reader fails
    /// elsewhere). The filters of a volume ([`SeqDb::filters_header_sets`]) are not asked here.
    #[cold]
    #[inline(never)]
    pub fn rewrites_header_at(&self, at: SeqLocation) -> bool {
        let start = self.volume_ranges[at.volume].start();
        if start == 0 {
            return false;
        }
        self.volumes[at.volume]
            .defline_set(at.vol_oid)
            .is_ok_and(|mut set| adjust_ordinal_tags(&mut set, start).unwrap_or(false))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2369
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:622-648
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2638-2653
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Where NCBI's object manager holds the blob of each of `subjects` (distinct ordinal ids) when
    /// a query batch's prefetch asks for it ([`BlobHeld`]); then the batch, as the model sees it:
    /// the prefetch holds every subject to the reset of the formatter's scope after the batch,
    /// which releases them all at once into the data source's cache of [`RELEASED_BLOBS`], in an
    /// order that comes from the addresses of NCBI's objects (`ResetDS`), and the cache drops its
    /// oldest while it holds more. A subject that the cache held leaves it (`x_SetLock`). The
    /// model meets every batch's prefetch from the run's start, also one before any title that
    /// posts was met ([`SeqDb::prefetch_blobs`]), so what the cache holds at a batch is known
    /// wherever no release of more than it keeps came before. In a run whose
    /// formatter keeps its scope (`set_formatter_keeps_scope`: BLAST XML), the prefetch links what
    /// it loads to that scope, which no batch resets: a subject loaded once is held to the run's
    /// end.
    pub fn batch_blobs(&self, subjects: &[u32]) -> Vec<BlobHeld> {
        let keeps_scope = self.formatter_keeps_scope;
        self.with_title_caches(|caches| {
            if keeps_scope {
                caches.blobs.batch_kept(subjects)
            } else {
                caches.blobs.batch(subjects)
            }
        })
    }

    /// Whether [`SeqDb::prefetch_blobs`] of a batch of `subjects` distinct subjects leaves nothing
    /// in the model of the batches before it: its release fills the cache.
    pub fn prefetch_fills_blobs(&self, subjects: usize) -> bool {
        !self.formatter_keeps_scope && BlobCache::filled_by(subjects)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2369
    /// [`SeqDb::batch_blobs`] of a batch where no reader met a title that posts yet
    /// (`replaced_titles`), so nothing of its loads posts and nobody asks where its blobs are: the
    /// model meets its prefetch as that of a batch whose loads post, so that a later batch, of this
    /// call or of a later one (BLASTP's query blocks), finds what the cache holds from it.
    /// `subjects` are the batch's distinct subjects with a Seq-align, which the reader of its titles
    /// listed (`algorithm::common::database::BatchSubjects`): no walk of its Seq-aligns is made for
    /// them.
    pub fn prefetch_blobs(&self, subjects: &[u32]) {
        let keeps_scope = self.formatter_keeps_scope;
        self.with_title_caches(|caches| {
            if keeps_scope {
                caches.blobs.kept.extend(subjects);
            } else {
                caches.blobs.prefetch(subjects);
            }
        });
    }

    /// Notes that a load kept the blob of a sequence that LOSAT cannot name (one of several that
    /// hold the Seq-align id, `algorithm::common::database::LoadedRecords`): whether NCBI's data
    /// source holds the blob of any sequence is not known for the rest of the run
    /// ([`BlobHeld::Unsure`]).
    #[cold]
    pub fn note_unsure_blobs(&self) {
        self.with_title_caches(|caches| {
            caches.blobs = BlobCache {
                unsure: true,
                ..Default::default()
            }
        });
    }

    /// Whether the models of NCBI's caches are made (`title_caches`).
    #[cfg(test)]
    pub(crate) fn has_title_caches(&self) -> bool {
        (self.title_caches.lock())
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .is_some()
    }

    /// Notes that a reader met a reported sequence whose Seq-align id the lookup gives first to
    /// another sequence whose header holds a UTF8String where a VisibleString is expected
    /// (`algorithm::common::database::HeaderReader`'s scope read, `ParsedSubject::scope_utf8`).
    pub fn note_scope_utf8(&self) {
        self.scope_utf8
            .store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// The model of the run's loads reaches a batch whose own reads (its fetches, Seq-aligns and
    /// the reads of its reported sequences, `algorithm::common::database::Utf8Read`) post NCBI's
    /// warning of a UTF8String header, before any load of the batch: no load posts it after
    /// (`scope_utf8_loads`), whether the run has written it yet or not (a program that models
    /// every batch before it writes a report).
    pub fn end_scope_utf8_loads(&self) {
        self.scope_utf8_ended
            .store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// Whether a load whose Seq-align id's lookup reads such a header may post NCBI's warning: a
    /// reader met such a subject (`scope_utf8_seen`), the run has not posted it
    /// (`take_utf8_post`), no batch before the load posts it with its own reads
    /// (`end_scope_utf8_loads`), and NCBI makes the loads modelled now
    /// (`without_scope_utf8_loads`).
    pub fn scope_utf8_loads(&self) -> bool {
        self.scope_utf8_seen()
            && !self.utf8_posted()
            && !self
                .scope_utf8_ended
                .load(std::sync::atomic::Ordering::Relaxed)
            && !self
                .scope_utf8_held
                .load(std::sync::atomic::Ordering::Relaxed)
    }

    /// `model` (a model of loads, `algorithm::common::database::batch_prefetch`) where NCBI does
    /// not make the loads whose Seq-align id's lookup reads such a header: none of them posts the
    /// warning (`scope_utf8_loads`), which a later load or read may still post.
    #[cold]
    #[inline(never)]
    pub fn without_scope_utf8_loads<T>(&self, model: impl FnOnce() -> T) -> T {
        let held = self
            .scope_utf8_held
            .swap(true, std::sync::atomic::Ordering::Relaxed);
        let modelled = model();
        self.scope_utf8_held
            .store(held, std::sync::atomic::Ordering::Relaxed);
        modelled
    }

    /// Whether a reader noted such a sequence (`note_scope_utf8`): only then do the batches'
    /// prefetches look for it among their subjects (`prefetch_messages`).
    pub fn scope_utf8_seen(&self) -> bool {
        self.scope_utf8.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// The member of NCBI's warning of a read of the header at `at` that took a UTF8String for a
    /// VisibleString (`Utf8Reads`), where the run posts it now (`take_utf8_post`, once per
    /// process): `None` once posted, or where the record holds no such string before a failure.
    #[cold]
    #[inline(never)]
    pub fn take_utf8_post_at(&self, at: SeqLocation) -> Option<String> {
        if self.utf8_posted() {
            return None;
        }
        let path = self.utf8_string_path_at(at)?;
        self.take_utf8_post().then_some(path)
    }

    /// [`SeqDb::utf8_string_path`] of the sequence at `at`.
    #[cold]
    pub fn utf8_string_path_at(&self, at: SeqLocation) -> Option<String> {
        self.record_utf8_string_path(at.record())
    }

    /// [`SeqDb::utf8_string_path`] of the header record `record`, which no OID of the database
    /// need name (an id lookup's candidate).
    #[cold]
    pub fn record_utf8_string_path(&self, record: VolumeRecord) -> Option<String> {
        let bytes = self.volumes[record.volume as usize]
            .header_bytes(record.vol_oid)
            .ok()?;
        crate::seqid::ber::utf8_string_path(&bytes)
    }

    /// The OID of the header record `record`, `None` where no OID of the database names it
    /// (`VolumeRange::locals`).
    pub fn record_oid(&self, record: VolumeRecord) -> Option<u32> {
        let range = self.volume_ranges[record.volume as usize];
        range
            .locals()
            .contains(&record.vol_oid)
            .then(|| range.oid(record.vol_oid))
    }

    /// How LOSAT's refusals name the header record `record`: `database sequence <OID>`, or where
    /// no OID of the database names it, its OID in its volume and the volume (counted from 1).
    pub fn record_name(&self, record: VolumeRecord) -> String {
        match self.record_oid(record) {
            Some(oid) => format!("database sequence {oid}"),
            None => format!(
                "the sequence of local OID {} in volume {} of the database (no OID names it)",
                record.vol_oid,
                u64::from(record.volume) + 1
            ),
        }
    }

    /// The place of the sequence `ordinal` (`None` outside the database).
    pub fn location_of(&self, ordinal: u32) -> Option<SeqLocation> {
        self.find_volume(ordinal).ok()
    }

    /// [`SeqDb::defline_set`] of the sequence at `at`.
    pub fn defline_set_at(&self, at: SeqLocation) -> Result<DeflineSet, SeqDbError> {
        let set = self.volumes[at.volume].defline_set(at.vol_oid)?;
        self.ordinal_set(at.volume, self.location_oid(&at), set)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1995-1999
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbvol.hpp:907-922
    /// Whether NCBI's header read of the sequence at `at` filters the set it read
    /// (`x_GetFilteredHeader`): the database is restricted by a list or the alias files attached
    /// an id list to the volume (`x_HaveIdFilter`, a list attached even where it kept nothing),
    /// the volume has a non-zero `MEMB_BIT`, or the volume has an `OID_MASK_TYPE`. The filter
    /// needs a set: a stored header of no bytes, no set, makes NCBI's read throw there
    /// (`Source::null_set` of blastdbcmd).
    pub fn filters_header_sets(&self, at: SeqLocation) -> bool {
        let volume = &self.volumes[at.volume];
        self.is_restricted()
            || volume.has_alias_lists()
            || volume.has_memb_bit()
            || volume.has_oid_mask_type()
    }

    /// [`Volume::header_replaced_char_posts`] of the sequence at `at`.
    pub fn header_replaced_char_posts_at(
        &self,
        at: SeqLocation,
    ) -> Vec<crate::report::serial::encoder::ReplacedChar> {
        self.volumes[at.volume].header_replaced_char_posts(at.vol_oid)
    }

    /// [`SeqDb::defline_set_at`] as NCBI's `GetHdr` gives it, written over `set`, whose buffers
    /// are kept from one sequence to the next (`seqid::ber::decode_full_set_in`: blastdbcmd
    /// reads the header of one sequence after another): false where the stored header has no
    /// bytes, which `defline_set_at` gives as a set of no lines (`Volume::header_set_in`).
    pub fn header_set_in(&self, at: SeqLocation, set: &mut DeflineSet) -> Result<bool, SeqDbError> {
        let volume = at.volume;
        if self.volumes[volume]
            .header_set_in(at.vol_oid, set, None)?
            .is_none()
        {
            return Ok(false);
        }
        self.adjust_ordinals_at(at, set)?;
        Ok(true)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2319-2346
    /// The definition lines of the sequence at `at` (`defline_set_at`) and the header that
    /// NCBI's `GetBioseq` keeps in the Bioseq's `ASN1_BlastDefLine` user object
    /// (`x_GetFilteredBinaryHeader`): the stored record, or the set serialized again
    /// (`writedb::header::encode_defline_set`, NCBI's `CObjectOStreamAsnBinary`) where NCBI's read
    /// changed it: a `general` id `BL_ORD_ID` of a volume after the first, whose tag the read made
    /// the OID in the database (`x_GetHdrAsn1`), or a line that the definition-line rule dropped
    /// (`x_GetFilteredHeader`). `None` where the stored header has no bytes: NCBI's `GetHdr` gives
    /// no set there (`Volume::header_set_in`). The set is written over `set`, as
    /// [`SeqDb::header_set_in`] writes it.
    pub fn defline_set_with_header_in(
        &self,
        at: SeqLocation,
        set: &mut DeflineSet,
    ) -> Result<Option<Vec<u8>>, SeqDbError> {
        let volume = at.volume;
        let mut record = Vec::new();
        let Some(dropped) =
            self.volumes[volume].header_set_in(at.vol_oid, set, Some(&mut record))?
        else {
            return Ok(None);
        };
        let adjusted = self.adjust_ordinals_at(at, set)?;
        if dropped || adjusted {
            record = crate::writedb::header::encode_defline_set(set, &mut Vec::new());
        }
        Ok(Some(record))
    }

    /// `set`, the definition lines of the sequence `oid` (its OID, which the messages name) in
    /// `volume`, with the tag of a `general` id `BL_ORD_ID` made its OID in the database
    /// (`defline_set`).
    fn ordinal_set(
        &self,
        volume: usize,
        oid: u32,
        mut set: DeflineSet,
    ) -> Result<DeflineSet, SeqDbError> {
        self.adjust_ordinals(volume, oid, &mut set)?;
        Ok(set)
    }

    /// Makes the tag of each `general` id `BL_ORD_ID` of `set`, the definition lines of the
    /// sequence at `at`, its OID in the database, computing the OID only on error.
    fn adjust_ordinals_at(
        &self,
        at: SeqLocation,
        set: &mut DeflineSet,
    ) -> Result<bool, SeqDbError> {
        let volume = at.volume;
        adjust_ordinal_tags(set, self.volume_ranges[volume].start()).map_err(|error| {
            error.error(
                self.volumes[volume].base(),
                i64::from(self.location_oid(&at)),
            )
        })
    }

    /// Makes the tag of each `general` id `BL_ORD_ID` of `set`, the definition lines of the
    /// sequence `oid` in `volume`, its OID in the database (`adjust_ordinal_tags`, with the
    /// reader's error naming `oid`); whether a tag changed.
    fn adjust_ordinals(
        &self,
        volume: usize,
        oid: u32,
        set: &mut DeflineSet,
    ) -> Result<bool, SeqDbError> {
        adjust_ordinal_tags(set, self.volume_ranges[volume].start())
            .map_err(|error| error.error(self.volumes[volume].base(), i64::from(oid)))
    }

    /// The Blast-def-line `taxid` of each definition line of `ordinal`, 0 for none: read
    /// apart from `deflines`, for the XML2 and JSON formats, the prefetch's taxonomy lookups and
    /// an empty stored title made from its source (`HeaderReader::stored_source`).
    pub fn defline_taxids(&self, ordinal: u32) -> Result<Vec<i32>, SeqDbError> {
        let at = self.find_volume(ordinal)?;
        self.volumes[at.volume].defline_taxids(at.vol_oid)
    }

    /// The definition lines of a volume's sequence as `deflines` gives them for the sequence
    /// `oid` (its OID, which the messages name).
    fn ordinal_deflines(
        &self,
        volume: usize,
        oid: u32,
        deflines: Result<Vec<Defline>, SeqDbError>,
    ) -> Result<Vec<OrdinalDefline>, SeqDbError> {
        let volume_start = self.volume_ranges[volume].start();
        let vol = &self.volumes[volume];
        deflines?
            .into_iter()
            .map(|defline| {
                let bl_ord_id = i64::from(volume_start) + i64::from(defline.volume_ordinal);
                if !(0..=i64::from(i32::MAX)).contains(&bl_ord_id) {
                    return Err(SeqDbError::Format {
                        path: vol.base().to_path_buf(),
                        message: format!("BL_ORD_ID of sequence {oid} passes a signed 32-bit id"),
                    });
                }
                Ok(OrdinalDefline {
                    title: defline.title,
                    bl_ord_id: bl_ord_id as u32,
                    replaced_title_bytes: defline.replaced_title_bytes,
                    taxid: defline.taxid,
                    utf8: defline.utf8,
                })
            })
            .collect()
    }

    /// EXPERIMENT (LOSAT_X_DBIDXREAD): the ordinal ids of the database cut
    /// into ranges of at most `max_seqs` sequences (at least one) inside one
    /// volume each, in order: the ranges that a check of every sequence's
    /// header reads one at a time ([`SeqDb::visit_deflines`]).
    ///
    /// With a taxid list (`restrict_taxids`) a range is still `max_seqs` OIDs of a volume:
    /// the visits skip the OIDs that the list excludes, `first_ordinal` is the ordinal id of
    /// the first included OID from `first` on, and a range without one is left out.
    pub fn header_ranges(&self, max_seqs: u32) -> Vec<BlockRange> {
        let max_seqs = max_seqs.max(1);
        let mut ranges = Vec::new();
        for (volume, range) in self.volume_ranges.iter().enumerate() {
            let locals = range.locals();
            let mut first = locals.start;
            while first < locals.end {
                let end = first + max_seqs.min(locals.end - first);
                let range = self.oid_range(volume, first, end);
                if !self.excludes_all(range) {
                    ranges.push(range);
                }
                first = end;
            }
        }
        ranges
    }

    /// The range of the OIDs `first..end` of `volume` (`header_ranges`).
    fn oid_range(&self, volume: usize, first: u32, end: u32) -> BlockRange {
        let oid = self.volume_ranges[volume].oid(first);
        BlockRange {
            volume,
            first,
            end,
            first_ordinal: match &self.filter {
                Some(filter) => filter.rank(oid),
                None => oid,
            },
        }
    }

    /// Whether a taxid list excludes every OID of `range` (a range of `header_ranges`).
    fn excludes_all(&self, range: BlockRange) -> bool {
        let Some(filter) = &self.filter else {
            return false;
        };
        let Some(volume) = self.volume_ranges.get(range.volume) else {
            return false;
        };
        filter.rank(volume.oid(range.end)) == range.first_ordinal
    }

    /// The ordinal id of the sequence `oid` (volume-relative) of `range` (a range of
    /// `header_ranges`); `None` for an OID that a taxid list excludes.
    fn range_ordinal(&self, range: BlockRange, oid: u32) -> Option<u32> {
        match &self.filter {
            None => Some(range.first_ordinal + (oid - range.first)),
            Some(filter) => {
                let oid = self.volume_ranges[range.volume].oid(oid);
                filter.contains(oid).then(|| filter.rank(oid))
            }
        }
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP): the number of ranges of `header_ranges(max_seqs)`.
    pub fn x_header_range_count(&self, max_seqs: u32) -> usize {
        let max_seqs = max_seqs.max(1);
        self.volume_ranges
            .iter()
            .map(|range| range.len().div_ceil(max_seqs) as usize)
            .sum()
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP): `header_ranges(max_seqs)[index]`, without the list (a list
    /// of UniRef50's 65,000 ranges is 1.5 MiB, whose free raises glibc's mmap threshold).
    pub fn x_header_range(&self, max_seqs: u32, index: usize) -> BlockRange {
        let max_seqs = max_seqs.max(1);
        let mut index = index;
        for (volume, range) in self.volume_ranges.iter().enumerate() {
            let locals = range.locals();
            let count = range.len().div_ceil(max_seqs) as usize;
            if index < count {
                let first = locals.start + index as u32 * max_seqs;
                let end = first + max_seqs.min(locals.end - first);
                return self.oid_range(volume, first, end);
            }
            index -= count;
        }
        panic!("header range {index} past the database's ranges");
    }

    /// EXPERIMENT (LOSAT_X_DBIDXREAD): calls `visit(ordinal, self.deflines(ordinal))` for
    /// the sequences of `range` in order until `visit` returns false; returns whether every
    /// call returned true. The headers of the range are read with one read of the index file
    /// and one read of the header file per MiB (`Volume::visit_deflines`) instead of two reads
    /// per sequence.
    /// The titles and the taxids of a range come in one pass over its headers (a record whose
    /// taxid does not decode is an `Err`, as in `defline_taxids`).
    pub fn visit_deflines(
        &self,
        range: BlockRange,
        mut visit: impl FnMut(u32, Result<Vec<OrdinalDefline>, SeqDbError>) -> bool,
    ) -> bool {
        let Some(vol) = self.volumes.get(range.volume) else {
            return if range.is_empty() {
                true
            } else {
                visit(range.first_ordinal, Err(volume_range_error(range, self)))
            };
        };
        if self.excludes_all(range) {
            return true;
        }
        vol.visit_deflines_as(
            range.first,
            range.end,
            header_piece_bytes(),
            true,
            &mut |oid, deflines| {
                let Some(ordinal) = self.range_ordinal(range, oid) else {
                    return true;
                };
                let deflines = self.ordinal_deflines(
                    range.volume,
                    self.volume_ranges[range.volume].oid(oid),
                    deflines,
                );
                visit(ordinal, deflines)
            },
        )
    }

    /// `visit(ordinal, self.defline_taxids(ordinal))` for the sequences of `range` in order until
    /// `visit` returns false; returns whether every call returned true. The headers of the range
    /// are read as [`SeqDb::visit_deflines`] reads them (one read of the index file and one read of
    /// the header file per MiB), decoded as `defline_taxids` decodes them: the taxdb pre-pass of
    /// BLASTX 15/16 (`algorithm::common::database::taxdb_may_refuse`) walks the database with it.
    pub fn visit_defline_taxids(
        &self,
        range: BlockRange,
        mut visit: impl FnMut(u32, Result<Vec<i32>, SeqDbError>) -> bool,
    ) -> bool {
        let Some(vol) = self.volumes.get(range.volume) else {
            return if range.is_empty() {
                true
            } else {
                visit(range.first_ordinal, Err(volume_range_error(range, self)))
            };
        };
        if self.excludes_all(range) {
            return true;
        }
        vol.visit_defline_taxids(
            range.first,
            range.end,
            header_piece_bytes(),
            &mut |oid, taxids| match self.range_ordinal(range, oid) {
                Some(ordinal) => visit(ordinal, taxids),
                None => true,
            },
        )
    }
}

fn volume_range_error(range: BlockRange, db: &SeqDb) -> SeqDbError {
    SeqDbError::Range(format!(
        "volume {} is outside the database ({} volumes)",
        range.volume,
        db.volumes.len()
    ))
}

/// The header of one sequence (`SeqDb::read_header`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SequenceHeader {
    /// A record whose only Seq-ids are `gnl|BL_ORD_ID|n` of the sequence's number n in its volume
    /// (`SeqDb::deflines`).
    Ordinal(Vec<OrdinalDefline>),
    /// A record with parsed Seq-ids (`SeqDb::defline_set`).
    Parsed(DeflineSet),
}

/// Whether a definition line of `set` holds a `general` id `BL_ORD_ID`, whose tag NCBI's
/// header reads of a volume after the first change (`adjust_ordinal_tags`).
pub(super) fn has_ordinal_tag(set: &DeflineSet) -> bool {
    set.deflines
        .iter()
        .flat_map(|defline| &defline.ids)
        .any(|id| matches!(id, ParsedSeqId::General(dbtag) if dbtag.db == b"BL_ORD_ID"))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2222-2236
// The overload with a stream (seqdbvol.cpp:2275-2289, for `GetSeqIDs`) does the same. The filtered
// header read (`x_GetFilteredHeader`, seqdbvol.cpp:1992-1993 for `GetBioseq`, 2108-2109 for
// `GetSeqIDs`) asks for this change before a list's rule reads the Seq-ids (`Volume::line_mask`),
// as `GetHdr` does for the reports.
/// `set`, the definition lines of a sequence of a volume whose first OID is `volume_start`, with
/// the tag of each `general` id `BL_ORD_ID` made the stored tag plus `volume_start` (`x_GetHdrAsn1`
/// with `adjust_oids`): the OID in the database where makeblastdb stored the number in the volume.
/// Fails where NCBI's `GetId` throws (a string tag) and where the sum passes a signed 32-bit id
/// (`OrdinalTagError`), with `set` then partly changed. Ok: whether a tag was changed (NCBI's
/// `changed`, which makes `x_GetFilteredBinaryHeader` serialize the set again).
pub(super) fn adjust_ordinal_tags(
    set: &mut DeflineSet,
    volume_start: i32,
) -> Result<bool, OrdinalTagError> {
    let mut changed = false;
    if volume_start == 0 {
        return Ok(changed);
    }
    for id in set
        .deflines
        .iter_mut()
        .flat_map(|defline| defline.ids.iter_mut())
    {
        let ParsedSeqId::General(dbtag) = id else {
            continue;
        };
        if dbtag.db != b"BL_ORD_ID" {
            continue;
        }
        // `GetId` of a string tag throws in NCBI (an invalid CHOICE selection). makeblastdb
        // -parse_seqids stores a FASTA tag with a leading 0 (`gnl|BL_ORD_ID|0`) as a string.
        let ObjectId::Id(tag) = dbtag.tag else {
            return Err(OrdinalTagError::StringTag);
        };
        let Ok(adjusted) = i32::try_from(i64::from(volume_start) + i64::from(tag)) else {
            return Err(OrdinalTagError::PastSigned32);
        };
        dbtag.tag = ObjectId::Id(adjusted);
        changed = true;
    }
    Ok(changed)
}

/// A `BL_ORD_ID` tag that NCBI's header read of a volume after the first cannot make an OID in
/// the database (`adjust_ordinal_tags`). NCBI makes that read only for a sequence it reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum OrdinalTagError {
    /// A string tag: NCBI's `GetId` throws.
    StringTag,
    /// The stored tag plus the volume's first OID passes `i32::MAX`.
    PastSigned32,
}

impl OrdinalTagError {
    /// The reader's error for the sequence `oid` (its OID in the database, NCBI's `int` start
    /// plus the volume's local OID, which the message names) of the volume `path`.
    pub(super) fn error(self, path: &Path, oid: i64) -> SeqDbError {
        let message = match self {
            OrdinalTagError::StringTag => format!("BL_ORD_ID of sequence {oid} has a string tag"),
            OrdinalTagError::PastSigned32 => {
                format!("BL_ORD_ID of sequence {oid} passes a signed 32-bit id")
            }
        };
        SeqDbError::Format {
            path: path.to_path_buf(),
            message,
        }
    }
}

/// The load of the model of a run's loads that posts NCBI's warning of a UTF8String read for a
/// VisibleString (`SeqDb::claim_utf8_post`): whether a run of the BLAST archive alone, written
/// after another format of the same search, makes it too decides where that archive's warning is
/// (`SeqDb::take_archive_utf8_post`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Utf8Load {
    /// A load of a batch's prefetch (and of the loads before a stop): the archive's run alone
    /// makes it where it prefetches too.
    Prefetch = 1,
    /// A load of a report's reads of its subjects one by one: the archive's writer loads none.
    Report = 2,
    /// A load of psiblast's PSSM reads: the archive's run alone makes it too.
    Pssm = 3,
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:304-309 (cited at
// `algorithm::common::database::Utf8Read`)
/// The first, in NCBI's order, of a reader's reads of header records that hold a UTF8String
/// where a VisibleString is expected (`DeflineSet::utf8`, `OrdinalDefline::utf8`). NCBI's reader
/// posts its warning at the first such read of the process (`ERR_POST_X_ONCE`,
/// [`SeqDb::take_utf8_post`]), naming the member the record holds
/// ([`SeqDb::utf8_string_path`]), wherever the read is: this is the one note of every LOSAT read
/// that stands for one of NCBI's reads of a header. Its readers: a search's reads of its
/// reported sequences and of the other sequences its scope reads
/// (`algorithm::common::database::HeaderReader`), the fetches with `check_oid_exclusion` and the
/// Seq-aligns under a seqid list (`LineCheck`), the lookups of an accession whose version NCBI
/// checks against the candidates' Seq-ids (`IdLookup`, `x_CheckVersions`), and blastdbcmd's
/// reads (`Source`). A reader gives each read its place in NCBI's order (`order`, the least
/// first; of equal places the one noted first), so that reads on several threads note the same
/// first; a record is noted only where its read found the string (cold).
#[derive(Debug, Default)]
pub struct Utf8Reads {
    first: std::sync::Mutex<Option<Utf8Note>>,
    /// Whether `first` may hold a read (a reader asks this before it locks).
    noted: AtomicBool,
}

/// A read that `Utf8Reads` noted: its place in the reader's order and the sequence read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Utf8Note {
    pub order: u128,
    pub at: SeqLocation,
}

impl Utf8Reads {
    /// Notes the read of the sequence at `at` at `order`, where it comes before the reads noted
    /// so far.
    #[cold]
    #[inline(never)]
    pub fn note(&self, order: u128, at: SeqLocation) {
        let mut first = self
            .first
            .lock()
            .expect("the UTF8String note is not poisoned");
        if first.is_none_or(|first| order < first.order) {
            *first = Some(Utf8Note { order, at });
        }
        self.noted.store(true, std::sync::atomic::Ordering::Release);
    }

    /// [`Utf8Reads::note`] of the sequence `ordinal` of `db` (none outside the database).
    #[cold]
    #[inline(never)]
    pub fn note_ordinal(&self, db: &SeqDb, order: u128, ordinal: u32) {
        if let Ok(at) = db.find_volume(ordinal) {
            self.note(order, at);
        }
    }

    /// The first read noted.
    pub fn first(&self) -> Option<Utf8Note> {
        if !self.noted.load(std::sync::atomic::Ordering::Acquire) {
            return None;
        }
        *self
            .first
            .lock()
            .expect("the UTF8String note is not poisoned")
    }

    /// `first`, which the reader then forgets (each batch of a search takes its own).
    pub fn take(&self) -> Option<Utf8Note> {
        if !self.noted.load(std::sync::atomic::Ordering::Acquire) {
            return None;
        }
        self.take_noted()
    }

    #[cold]
    #[inline(never)]
    fn take_noted(&self) -> Option<Utf8Note> {
        let mut first = self
            .first
            .lock()
            .expect("the UTF8String note is not poisoned");
        self.noted
            .store(false, std::sync::atomic::Ordering::Release);
        first.take()
    }
}

/// A definition line with its database-wide `BL_ORD_ID`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OrdinalDefline {
    /// The title: the whole FASTA definition line after `>`.
    pub title: Vec<u8>,
    /// `n` of `gnl|BL_ORD_ID|n`.
    pub bl_ord_id: u32,
    /// Number of stored title bytes outside ' ' ..= '~' that were read as '#'
    /// (`Defline::replaced_title_bytes`).
    pub replaced_title_bytes: usize,
    /// `Defline::taxid` (0 for none), read with the title by [`SeqDb::deflines`],
    /// [`SeqDb::visit_deflines`] and [`SeqDb::read_header`].
    pub taxid: i32,
    /// `Defline::utf8`: the record holds a UTF8String where a VisibleString is expected
    /// ([`SeqDb::utf8_string_path`] names the member of NCBI's warning).
    pub utf8: bool,
}
