//! Writer of NCBI BLAST databases (format version 5, makeblastdb's default,
//! and version 4) and the `losat makeblastdb` command.
//!
//! NCBI's writer is `c++/src/objtools/blast/seqdb_writer/` (CWriteDB,
//! CBuildDatabase) under the application `c++/src/app/blastdb/makeblastdb.cpp`.
//! The files written are those makeblastdb writes for a FASTA input without
//! parsed Seq-ids: the index file (`.pin` / `.nin`), the sequence file
//! (`.psq` / `.nsq`), the header file (`.phr` / `.nhr`), an alias file
//! (`.pal` / `.nal`) when the database has more than one volume, the JSON
//! metadata file (`.pjs` / `.njs`), and for version 5 the LMDB files
//! (`.pdb` / `.ndb` with the volume tables, `.ptf` / `.ntf` with the tax ids)
//! and the tax id lookup files (`.pot` / `.not`, `.pto` / `.nto`).
//!
//! With `-parse_seqids` and `-hash_index`, the volumes also get their ISAM
//! files (`.psi`/`.psd` of the Seq-ids in version 4, `.pni`/`.pnd` of the GIs,
//! `.phi`/`.phd` of the sequence hashes), their OID to GI file (`.pog`), in
//! version 5 the acc2oid keys of the Seq-ids (in `.pdb` / `.ndb`) and the OID to
//! Seq-ids file (`.pos` / `.nos`), and the duplicate check of their Seq-ids
//! (`volume`, `isam`, `id_set`); `-taxid` and `-taxid_map` (which requires
//! `-parse_seqids`) put tax ids on the definition lines and into the version 5
//! tax id files (`taxid_set`).
//!
//! Mask data (`-mask_data`, `-mask_id`, `-mask_desc`): the library writes the mask column of a
//! volume (the files `.?aa`, `.?ab`, `.?ac`, version 4 and 5 alike) from the mask files that
//! `mask_info` reads (ASN.1 text or binary, as dustmasker, segmasker, windowmasker and
//! convert2blastmask write them) and `mask_data` turns into ranges per sequence, with or without
//! `-parse_seqids`. With `-gi_mask` (and `-gi_mask_name`) the masks go instead to the GI-indexed
//! files of each algorithm (`gi_mask`), and the database gets an alias file that names them.
//! `losat makeblastdb` refuses no option of makeblastdb 2.17.0 by name today (no row of
//! `ncbi_app::args::refusal`); `-oid_masks` writes the OID mask files (`oid_list`);
//! `-metadata_output_prefix` names the files of the metadata file
//! (`metadata::metadata_user_path`).
//!
//! `-input_type blastdb` copies existing databases (`raw_source`, `CRawSeqDBSource`): each
//! sequence in the form of the sequence file with its definition lines (and their PIG), the
//! ranges of its masking algorithms and the blobs of its other columns, through the same
//! `BuildDatabase` and `WriteDb` as a FASTA input; with `-randomize`, in the order of NCBI's
//! shuffle (`crate::utils::std_shuffle`).

pub(crate) mod alias_file;
pub(crate) mod asn_autodef;
pub(crate) mod asn_defline;
pub(crate) mod asn_source;
pub(crate) mod binary_list;
pub mod bioseq;
pub mod build_db;
pub(crate) mod column;
pub mod convert;
pub(crate) mod cout;
pub mod data_size;
pub mod deflines;
pub(crate) mod dir_entry;
pub mod fasta_source;
pub mod files;
pub mod format_guess;
pub(crate) mod gi_mask;
pub mod header;
pub(crate) mod id_set;
pub(crate) mod isam;
pub(crate) mod lmdb;
pub mod local_offset;
pub mod makeblastdb;
pub(crate) mod mask_data;
pub(crate) mod mask_info;
#[allow(dead_code)]
pub(crate) mod mdb;
pub(crate) mod metadata;
pub(crate) mod ofstream;
pub(crate) mod oid_list;
pub mod platform;
pub(crate) mod raw_source;
pub(crate) mod seqidlist_writer;
pub mod taxid_set;
pub mod time;
pub mod volume;
mod windows_zone;
pub mod writer;

#[cfg(test)]
mod tests;

use crate::wording::{DATABASE_CREATION_ERROR, DATABASE_ERROR, OPTIONS_ERROR};
use std::path::PathBuf;

use crate::ncbi_exception::NcbiException;

pub use platform::Platform;

/// Error of the database writer.
#[derive(Debug)]
pub enum WriteDbError {
    /// NCBI's `CWriteDBException`: the text makeblastdb prints after
    /// "BLAST Database creation error: ".
    Creation(String),
    /// `Creation` whose text holds bytes that are not UTF-8 (a Seq-id label of the
    /// duplicate check), which makeblastdb prints as they are.
    CreationBytes(Vec<u8>),
    /// LOSAT's refusal of a version 5 database with parsed Seq-ids in which the sequence of OID
    /// `oid` (first id `name`, its FASTA label) has GIs only and lies between sequences with
    /// other ids: NCBI's writer aborts at its close (`writer::gi_only_between_keys_error`).
    /// makeblastdb reports it as a creation error; as every refusal of LOSAT's, it leaves no
    /// file of the build.
    GiOnlyBetweenKeys { oid: u32, name: Vec<u8> },
    /// A `std::exception` of NCBI's with its `what()`, which makeblastdb's general handler
    /// reports as "Error: " and the text, exit status 255, the volumes written so far kept (an
    /// NCBI end, not LOSAT's refusal): the `std::invalid_argument` of `BuildLMDBFileName` for an
    /// empty database name (`writer::build_lmdb_file_name`); the `std::length_error` of
    /// `CWriteDB_Impl::AddSequence` assigning a protein sequence whose signed 32-bit
    /// `GetRawSeqAndAmbig` length wrapped negative (`>= 2^31` residues) to `std::string`; the
    /// `std::length_error` of NCBI's serial reader (`asn_types::read::ReadError::Std`) in an
    /// ASN.1 input object, a binary definition line header and a mask file; the
    /// `std::out_of_range` of the FASTA reader; and the object manager's
    /// (`objmgr::annot_index::End::Std`).
    Std(String),
    /// LOSAT's refusal of given definition lines whose first line has no Seq-id in a database
    /// without parsed Seq-ids: NCBI's writer puts the `gnl|BL_ORD_ID` id past the end of the
    /// empty list (undefined behaviour). makeprofiledb gives such lines (a query without ids);
    /// makeblastdb's lines always have an id.
    OrdinalIdWithoutIds,
    /// NCBI's `CInvalidDataException`: the text makeblastdb prints after
    /// "BLAST options error: ".
    Options(String),
    /// `Options` whose text holds bytes that are not UTF-8 (a file name of `-in`), which
    /// makeblastdb prints as they are.
    OptionsBytes(Vec<u8>),
    /// An exception of NCBI's C++ Toolkit that makeblastdb reports through the `CException`
    /// clause of its general handler: "Error: " and the exception's report
    /// (`CException::what()`), exit status 255.
    Exception(NcbiException),
    /// An end of makeblastdb's run by its general handler (`CATCH_ALL`) that no other variant
    /// holds, as `cli::NativeError` gives its report and exit status (`makeblastdb::finish`
    /// writes the report through `cli::catch_all_text`): on the ASN.1 input, a null pointer that
    /// NCBI dereferences after the main thread's diagnostic stream failed (the report is its line
    /// feed alone; `asn_source::null_pointer`) and the failed write of an object's text, which
    /// NCBI ends with no report and exit status 0 and LOSAT as a failed write, its line feed and
    /// exit status 6 (`objmgr::annot_index::End`; Owner decision RGCUT-1, 2026-12-04,
    /// Q-RGCUT=A). The volumes
    /// written so far stay, as at an `Exception`.
    Native(crate::cli::NativeError),
    /// NCBI's `CSeqDBException` (the LMDB environment that could not be opened, `CBlastEnv`):
    /// the text makeblastdb prints after "BLAST Database error: ", exit status 2. At the close
    /// it is a creation error, as `EndBuild` makes every exception of `Close`.
    Database(String),
    /// LOSAT's own refusals (an input on which makeblastdb crashes, does not end or cannot be
    /// followed), printed after "Error: " with exit status 255. NCBI's `std::exception`s are
    /// `Std`, the errors of its LMDB layer `Lmdb`.
    Other(String),
    /// An error of NCBI's LMDB layer after its environment is open (`lmdb::lmdb_error`): an
    /// error of lmdb++ (a `std::runtime_error`) or a `CSeqDBException` text of `CWriteDB_LMDB`.
    /// It occurs only in the close: `EndBuild` makes one of `InsertVolumesInfo` a creation error
    /// and the build leaves NCBI's files; one of the LMDB writers' destructors is a
    /// `CloseRefusal`. Where nothing makes it either (the destructors after a failed close,
    /// makeprofiledb), "Error: " and the text, exit status 255.
    Lmdb(String),
    /// The error that leaves a destructor of the LMDB writers inside `Close`
    /// (`writer::destructor_refusal`): makeblastdb 2.17.0 does not survive it (`std::terminate`)
    /// or, with `MAX_LMDB_TXN_ENTRY=0` or a split chunk of 0 or 1, never ends, and LOSAT refuses
    /// the database there. Reported as the creation error that `EndBuild` makes of an exception
    /// of `Close` (exit status 1), and, as every refusal of LOSAT's, it leaves no file of the
    /// build (`BuildDatabase::end_build`). It holds the error as the destructor raised it, which
    /// makeprofiledb reports as before.
    CloseRefusal(Box<WriteDbError>),
    /// LOSAT's refusal of an input that makeblastdb reads, raised inside the build (mask data
    /// whose ranges NCBI orders by memory addresses, `mask_data::range_set`, at the close of a
    /// build that would otherwise succeed; a mask column created after the first volume): "losat
    /// makeblastdb: " and the message, exit status 1, like `MakedbError::Unsupported`. Both end
    /// the build as an error of NCBI's build at that point does (`EndBuild` with `erase` true: its
    /// files are removed); a registration after the first volume (makeblastdb registers every
    /// algorithm before the input) is refused before anything changes and leaves the build open.
    Unsupported(String),
    /// An allocation failed (`std::bad_alloc`): makeblastdb prints "BLAST ran
    /// out of memory".
    OutOfMemory,
    /// The operating system failed to open an input file, or to write a data file of
    /// LMDB (`mdb`). The other output files of the database are not tested, as in
    /// makeblastdb (`ofstream`).
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    /// A line of the log found the pipe closed where SIGPIPE ends NCBI's process
    /// (`build_db::endl`): makeblastdb ends at once with LOSAT's end of a failed write ("BLAST
    /// failed to write output", exit status 6; Owner 2026-12-04 Q-RGT-PIPE=A) and no message of
    /// its own, and nothing more is read, written, removed or reported (no `EndBuild`, no close of
    /// the writer, no message of `~CBuildDatabase`; PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception
    /// 10).
    ClosedPipe,
}

impl From<crate::seqid::rank::RankError> for WriteDbError {
    /// A failed rank of a `gi` (an unreadable `SEQ_ID_*` value) in makeblastdb's writer: NCBI's
    /// post and `CATCH_ALL`'s report of the exception, exit status 255, the volumes written
    /// before it kept (`cli::NativeError::rank`; NCBI 2.17.0 row mk_parse).
    fn from(error: crate::seqid::rank::RankError) -> Self {
        WriteDbError::Native(crate::cli::NativeError::rank("makeblastdb", &error))
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:248-259
// NCBI's writer does not test whether an output file opened, a write succeeded or a
// rename took place, so makeblastdb has no message for these failures, and LOSAT's writer
// does not test them either (`ofstream`, `dir_entry`). An input file that cannot be opened
// or read, and an error of LMDB's own writes, LOSAT reports in the form of makeblastdb's
// "other" errors ("Error: " and exit status 255, `makeblastdb::MakedbError::exit_code`),
// with the path and the system's message; they are not errors of the database's contents
// ("BLAST Database creation error").
impl WriteDbError {
    /// Whether this is the end at a closed pipe ([`WriteDbError::ClosedPipe`]).
    pub(crate) fn is_closed_pipe(&self) -> bool {
        matches!(self, WriteDbError::ClosedPipe)
    }

    /// Whether this is LOSAT's own error (a refusal, a failed write of LOSAT's), not one of
    /// NCBI's: a build that ends with it leaves no file (`BuildDatabase::erase_after_refusal`).
    pub(crate) fn is_losat_own(&self) -> bool {
        matches!(
            self,
            WriteDbError::Unsupported(_)
                | WriteDbError::OrdinalIdWithoutIds
                | WriteDbError::Other(_)
                | WriteDbError::CloseRefusal(_)
                | WriteDbError::GiOnlyBetweenKeys { .. }
                | WriteDbError::Io { .. }
        )
    }

    /// The error as the destructor of an LMDB writer raised it, for a `CloseRefusal`
    /// (makeprofiledb and the close of makeblastdb's writer by its destructor report it as it
    /// is); the error itself otherwise.
    pub(crate) fn destructor_error(self) -> WriteDbError {
        match self {
            WriteDbError::CloseRefusal(error) => *error,
            error => error,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1423-1475
    /// The message of the creation error that `EndBuild` makes of this error when `Close` throws
    /// it (the message of the exception, without its report).
    pub(crate) fn close_message(&self) -> Vec<u8> {
        match self {
            WriteDbError::Creation(message)
            | WriteDbError::Options(message)
            | WriteDbError::Database(message)
            | WriteDbError::Lmdb(message)
            | WriteDbError::Other(message) => message.as_bytes().to_vec(),
            WriteDbError::Exception(e) => e.get_msg().to_vec(),
            WriteDbError::CloseRefusal(error) => error.close_message(),
            other => other.message(),
        }
    }

    /// A creation error with the message `message`, whose bytes are kept when they are not UTF-8.
    pub(crate) fn creation(message: Vec<u8>) -> Self {
        match String::from_utf8(message) {
            Ok(text) => WriteDbError::Creation(text),
            Err(error) => WriteDbError::CreationBytes(error.into_bytes()),
        }
    }

    /// The message makeblastdb prints for the error (without the line feed that ends it), as
    /// bytes: a name or a word of the input that is not UTF-8 keeps its bytes, as in NCBI's
    /// `std::string`. NCBI's texts that name NCBI's C++ Toolkit read in LOSAT's words
    /// (`crate::wording::internal_names_bytes`, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
    pub fn message(&self) -> Vec<u8> {
        crate::wording::internal_names_bytes(&self.ncbi_message()).into_owned()
    }

    /// [`WriteDbError::message`] before LOSAT's words: NCBI's texts as the producers hold them.
    fn ncbi_message(&self) -> Vec<u8> {
        let text = |prefix: &str, message: &[u8]| [prefix.as_bytes(), message].concat();
        // LOSAT's prefixes (`crate::wording`) and a space, as NCBI's `BLAST ... error: `.
        let losat = |prefix: &str, message: &[u8]| [prefix.as_bytes(), b" ", message].concat();
        match self {
            WriteDbError::Creation(message) => losat(DATABASE_CREATION_ERROR, message.as_bytes()),
            WriteDbError::CreationBytes(message) => losat(DATABASE_CREATION_ERROR, message),
            WriteDbError::GiOnlyBetweenKeys { oid, name } => losat(
                DATABASE_CREATION_ERROR,
                &writer::gi_only_between_keys_message(*oid, name),
            ),
            WriteDbError::Std(what) => text("Error: ", what.as_bytes()),
            WriteDbError::OrdinalIdWithoutIds => text(
                "losat makeblastdb: ",
                b"a first definition line without a Seq-id, whose gnl|BL_ORD_ID id NCBI's writer \
                  puts past the end of the empty list",
            ),
            WriteDbError::Options(message) => losat(OPTIONS_ERROR, message.as_bytes()),
            WriteDbError::OptionsBytes(message) => losat(OPTIONS_ERROR, message),
            WriteDbError::Database(message) => losat(DATABASE_ERROR, message.as_bytes()),
            // `what()` ends with a line feed and the message gets one more: the report ends
            // with an empty line.
            WriteDbError::Exception(e) => text("Error: ", &e.what()),
            WriteDbError::Native(native) => native
                .message
                .strip_suffix(b"\n")
                .unwrap_or(&native.message)
                .to_vec(),
            WriteDbError::Other(message) | WriteDbError::Lmdb(message) => {
                text("Error: ", message.as_bytes())
            }
            WriteDbError::CloseRefusal(error) => {
                losat(DATABASE_CREATION_ERROR, &error.close_message())
            }
            WriteDbError::Unsupported(message) => text("losat makeblastdb: ", message.as_bytes()),
            WriteDbError::OutOfMemory => crate::wording::OUT_OF_MEMORY.as_bytes().to_vec(),
            WriteDbError::Io { path, source } => [
                b"Error: ".as_slice(),
                &crate::utils::os_bytes::path_bytes(path),
                format!(": {source}").as_bytes(),
            ]
            .concat(),
            // Never printed: the run ends without a message (`makeblastdb::finish`).
            WriteDbError::ClosedPipe => Vec::new(),
        }
    }
}

impl std::fmt::Display for WriteDbError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.message()))
    }
}

impl std::error::Error for WriteDbError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            WriteDbError::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}
