//! A database build (`CBuildDatabase`,
//! `c++/src/objtools/blast/seqdb_writer/build_db.cpp`): the log of
//! makeblastdb, the removal of an existing database of the same name, the
//! loop that hands the sequences of a FASTA input to the writer, and the end
//! of the build, which removes the files of a failed one.

use std::collections::BTreeSet;
use std::io::{Read, Write};

use super::asn_defline::title_pick_refusal;
use super::asn_source::{
    fix_asn_delta, null_pointer, unset_inst_length, write_serial_posts, AsnBioseq, AsnFormat,
    AsnStream, SeqEntrySource,
};
use super::bioseq::{Bioseq, DeltaFix, ParsedIds};
use super::convert::{short_nucleotide_data, ShortNucleotideData};
use super::deflines;
use super::dir_entry;
use super::fasta_source::{FixDelta, ResidueStore, SourceErrorKind, TypedBioseqSource, Warn};
use super::header::encode_defline_set;
use super::mask_data::range_set::address_order_refusal;
use super::mask_data::{ranges_are_empty, MaskedRangeSet};
use super::platform::Platform;
use super::raw_source::{LeafTaxIds, RawCopyError, RawSeqDbSource};
use super::taxid_set::{seq_id_key, TaxIdSet};
use super::time::LocalTime;
use super::writer::{DbVersion, Indices, WriteDb};
use super::WriteDbError;
use crate::blastinput::ncbi_environment::PathRules;
use crate::ncbi_app::files::ends_like_sigpipe;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::run_files::{MadeFolder, OpenFiles};
use crate::report::serial::asn_input::{Names, Utf8TagOnce};
use crate::report::serial::asn_types::read::{Built, ClassSet};
use crate::report::serial::asn_types::ReadError;
use crate::seqdb::alias::{AbsentFiles, FoundOutside, OutputFolder};
use crate::seqdb::column::MASK_DATA_TITLE;
use crate::seqdb::{SearchPath, SeqDbError, SeqType};
use crate::seqid::model::ObjectId;
use crate::seqid::rank::{best_rank_score, find_best};
use crate::seqid::{DeflineSet, ParsedSeqId};
use crate::utils::os_bytes::path_of_bytes;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1167-1177
/// The end of a line of the log, as every line of NCBI's log ends: the new line, then a flush.
/// The log on standard output (`super::makeblastdb::CoutLog`) is NCBI's `cout`, whose flush
/// writes what its buffer holds. Its buffer takes the new line, an insertion of one byte, as it
/// takes `put`'s (`cli::NcbiBuffer`). The other writers of the log (`-logfile`'s file, the
/// library's) are flushed at each line too.
///
/// A write of the line that found the pipe closed, where SIGPIPE ends NCBI's process
/// (`ncbi_app::files::ends_like_sigpipe`; NCBI 2.17.0 exits with status 141 at the line's flush),
/// ends makeblastdb at once: [`WriteDbError::ClosedPipe`] (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES
/// exception 10), the database's file buffers losing what they hold
/// (`super::ofstream::end_at_closed_pipe`). Each line is made of values computed before its
/// first insertion, so the end of the line is where NCBI's process ends. Any other failure of the
/// log is not looked at, as makeblastdb does not read the stream's state.
pub(crate) fn endl(log: &mut dyn Write) -> Result<(), WriteDbError> {
    match log.write_all(b"\n").and_then(|()| log.flush()) {
        Err(error) if ends_like_sigpipe(&error) => {
            super::ofstream::end_at_closed_pipe();
            Err(WriteDbError::ClosedPipe)
        }
        _ => Ok(()),
    }
}

/// The end of makeblastdb at a post that met a closed pipe (its diagnostic stream,
/// `super::makeblastdb::Posts`, where SIGPIPE ends NCBI's process at the post: NCBI BLAST+ 2.17.0
/// makeblastdb with its standard error a pipe whose reader has closed, no `-logfile`, line RG item
/// T8c round 4): [`WriteDbError::ClosedPipe`] once the run has ended there
/// (`super::ofstream::ended_at_closed_pipe`). The build looks at it before each sequence is added
/// and before `EndBuild`, so that no file is written after the post; a line of the log after it
/// ends at `endl`.
pub(crate) fn stop_at_closed_pipe() -> Result<(), WriteDbError> {
    match super::ofstream::ended_at_closed_pipe() {
        true => Err(WriteDbError::ClosedPipe),
        false => Ok(()),
    }
}

/// `CBuildDatabase`: a FASTA input (`add_fasta`), ASN.1 `Seq-entry` / `Bioseq-set` input
/// (`add_seq_entries`), or the sequences of existing databases (`add_raw_sequences`).
pub struct BuildDatabase<'a> {
    is_protein: bool,
    log: &'a mut dyn Write,
    /// Real process standard output when `log` is redirected to `-logfile` (`WriteDB_Ncbi4naToBinary`
    /// writes `ib=...,n4sz=...` directly to `cout`, not to the log file).
    cout: Option<&'a mut dyn Write>,
    output_db: WriteDb,
    /// NCBI's name of the database (`m_OutputDbName`, the absolute name): reported in logs,
    /// deletion lines, and post-build lookup errors.
    output_dbname: Vec<u8>,
    /// The path of the database's files: `output_dbname`, or where the run's files place them
    /// (`OpenFiles::place`: LOSAT Web's database outside the run's directory).
    database_path: Vec<u8>,
    /// The files that the removal of the old database kept and NCBI's removal takes
    /// ([`delete_blast_db`]), which the open of the new database takes for absent
    /// (`makeblastdb::open_new_database`).
    kept: AbsentFiles,
    /// The run's files (`new`), which place the files of the GI masks too.
    files: OpenFiles,
    /// `m_ParseIDs` (`-parse_seqids`).
    parse_ids: bool,
    /// `m_Taxids` (`SetTaxids`).
    taxids: TaxIdSet,
    /// `m_MaskData`: the masked ranges of the sequences, when makeblastdb read mask data
    /// (`SetMaskDataSource`).
    mask_data: Option<MaskedRangeSet>,
    /// `m_FoundMatchingMasks`.
    found_matching_masks: bool,
    /// LOSAT's refusal of the first sequence whose masks NCBI writes in the order of memory
    /// addresses (`mask_data::range_set`). It is raised by `end_build` only when the build would
    /// otherwise succeed, so that every error of NCBI that comes later in the run comes first.
    address_order: Option<WriteDbError>,
    /// `m_Id2Leafs` (`SetLeafTaxIds`, with `m_KeepLeafs` set): the leaf taxids of a copied
    /// database's definition lines by the first Seq-id's `AsFastaString`.
    leaf_tax_ids: LeafTaxIds,
    /// `ERR_POST_X_ONCE` of the run's warning 803.10 of a UTF8String tag (one run is one NCBI
    /// process): the mask files (`mask_data::process`) and the input database's headers
    /// (`raw_source::scan_leaf_tax_ids`) post it once between them.
    utf8_once: Utf8TagOnce,
    /// NCBI's registry of classes of the run (one process): what the mask data of `-mask_data`
    /// (read first), the ASN.1 entries of `-input_type asn1_txt`/`asn1_bin` and their Bioseqs'
    /// definition lines have built, for a value of another class (`:OtherType`) read after them
    /// (`read::Built`).
    built: Built,
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:674-675
// The throw of `CreateAbsolutePath` for a name with a disk's ':' on Windows (`C:db`), which
// makeblastdb's general handler prints as "Error: " and the report (exit status 255).
const DISK_SEPARATOR: ThrowSite = ThrowSite {
    file: "src/corelib/ncbifile.cpp",
    line: 674,
    kind: "CFileException::eRelativePath",
    function: Some("ncbi::CDirEntry::CreateAbsolutePath"),
};

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1103
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3708-3716
// The WASI targets take Unix's rule: their current directory is the C library's (wasi-libc's
// `getcwd`), which the command sets from the `PWD` that its host gives (`cli::main_entry`) and
// which is `/` when the host gives none.
/// `CDirEntry::CreateAbsolutePath` of `dbname` by the rules of this build's platform
/// (`PathRules::create_absolute_path`) in the working directory as `CDir::GetCwd` reads it
/// (`ncbi_cwd`, read for a name that is not absolute only): a relative name stays relative where
/// it cannot be read (one of 4095 bytes or more). On Windows a name from a separator follows the disk of the working directory as it is
/// (`/tmp/x/db` is `C:\/tmp/x/db`), and a name with a disk's ':' that is not a disk's path
/// (`C:db`) is NCBI's exception. makeblastdb's `-logfile` check takes the output database's name
/// from here too (`report::log_inputs`), as the build's removal and opening use it.
pub(crate) fn create_absolute_path(dbname: &[u8]) -> Result<Vec<u8>, WriteDbError> {
    let cwd = || {
        crate::blastinput::ncbi_environment::ncbi_cwd()
            .map(|cwd| crate::utils::os_bytes::os_str_bytes(&cwd).into_owned())
            .unwrap_or_default()
    };
    PathRules::HOST
        .create_absolute_path(dbname, cwd)
        .ok_or_else(|| {
            WriteDbError::Exception(NcbiException::new(
                DISK_SEPARATOR,
                [b"Path must not contain disk separator: ".as_slice(), dbname].concat(),
            ))
        })
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:4021-4046,4056-4067
// The mode is the default of a `CDir`, rwxr-xr-x. `[NCBI] FileAPIHonorUmask`
// is false unless the registry sets it (ncbifile.cpp:161; LOSAT refuses a
// registry that does, `crate::blastinput::ncbi_environment`), so the new
// directory gets exactly that mode, whatever the umask.
/// `s_DirCreate` of `path` with `fCreate_Default` and `mode`: makes one directory; `true`
/// also when it is there already.
fn dir_create(path: &[u8]) -> bool {
    let path = path_of_bytes(path);
    if crate::report::run_files::check_disk_path(&path).is_err() {
        return false;
    }
    match std::fs::create_dir(&path) {
        Ok(()) => {}
        Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
            // `GetType()` does not follow a link: a link to a directory
            // is not a directory here.
            return std::fs::symlink_metadata(&path).is_ok_and(|meta| meta.is_dir());
        }
        Err(_) => return false,
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).is_ok()
    }
    #[cfg(not(unix))]
    {
        true
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:4106-4139,4165-4186
// `CDirEntry::Exists` is true for an entry of any type, a link that leads
// nowhere included (`GetType()` without following links).
/// `CreatePath` of the `CDir` of `dir`: makes the directory `dir` and its missing
/// parents, after the path was made absolute and normalized without
/// following links (`a/b/../c` is `a/c`: `a/b` is not made). `Err` where making it absolute
/// throws (`create_absolute_path`), which leaves `CreateDirectories` with NCBI's exception.
fn create_path(dir: &[u8]) -> Result<bool, WriteDbError> {
    if dir.is_empty() {
        return Ok(false);
    }
    let mut path = create_absolute_path(dir)?;
    if path.is_empty() {
        return Ok(false);
    }
    if path
        .last()
        .is_some_and(|&c| PathRules::HOST.is_dir_separator(c))
        && !(cfg!(windows) && path.len() == 3)
    {
        path.pop();
    }
    let mut tmp = path.as_slice();
    let mut missed_parts: Vec<&[u8]> = Vec::new();
    while !tmp.is_empty() && std::fs::symlink_metadata(path_of_bytes(tmp)).is_err() {
        let Some(pos) = tmp
            .iter()
            .rposition(|&c| PathRules::HOST.is_dir_separator(c))
        else {
            break;
        };
        missed_parts.push(&tmp[pos + 1..]);
        tmp = &tmp[..pos];
    }
    if missed_parts.is_empty() {
        return Ok(dir_create(&path));
    }
    let mut p = tmp.to_vec();
    for part in missed_parts.iter().rev() {
        p.push(PathRules::HOST.separator());
        p.extend_from_slice(part);
        if !dir_create(&p) {
            return Ok(false);
        }
    }
    Ok(true)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1051-1071
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:358-368
// The directory is the part of `dbname` up to its last separator, after the
// trailing separators of `dbname` are dropped: `-out sub/` names the
// database `sub` of the current directory and makes no directory.
// `d.GetName()` is what follows the last separator of the directory's path
// as it was given (`..` for `nodir/..`), and `d.Exists()` is true for a
// directory, also through a link.
//
// `CreatePath` makes the normalized path, but `CheckAccess` then tests the
// path as it was given: with `-out nodir/../db` and no `nodir`, the current
// directory "is created" (it exists), `nodir/..` does not resolve, and
// makeblastdb stops with the write-permission message.
//
// On Unix LOSAT asks the question of `euidaccess` for write access to `path`
// (`check_access_write`): a path that does not resolve and a directory that exists and cannot be
// written to (by its mode, an ACL, a read-only file system) both stop it here, before the log. On
// Windows NCBI reads the effective rights of the directory's ACL
// (`CWinSecurity::GetFilePermissions`), which LOSAT does not: it stops here only for a path that
// does not resolve, and for a directory it cannot write to it goes on, writes the log header and
// fails when it creates the first file of the first volume, with the system's message for that file
// and the same exit status 255. The library is built with `-DNCBI_MODULE=BLASTDB`
// (Makefile.writedb.lib:15), so the report names the function
// `BLASTDB::ncbi::CBuildDatabase::CreateDirectories`; the error code `eOutputFileError` has no name
// of its own (`CMultisourceException::GetErrCodeString` names `eArg` only,
// multisource_util.hpp:66-72) and prints as `eInvalid`.
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/multisource_util.hpp:65-72
const CREATE_PATH_FAILED: ThrowSite = create_directories_site(1063);
/// `s_FixBioseqDeltas`' throw for a protein delta (`CBuildDatabase::delta_fix`).
const PROTEIN_DELTA: ThrowSite = ThrowSite {
    file: "src/objtools/blast/seqdb_writer/build_db.cpp",
    line: 303,
    kind: "CMultisourceException::eArgErr",
    function: Some("BLASTDB::ncbi::s_FixBioseqDeltas"),
};
const NO_WRITE_ACCESS: ThrowSite = create_directories_site(1069);

/// The throws of `AddSequences` of an `IRawSequenceSource` for raw data it cannot add
/// (`CMultisourceException::eArg`).
const fn raw_data_site(line: u32) -> ThrowSite {
    ThrowSite {
        file: "src/objtools/blast/seqdb_writer/build_db.cpp",
        line,
        kind: "CMultisourceException::eArgErr",
        function: Some("BLASTDB::ncbi::CBuildDatabase::AddSequences"),
    }
}

/// The exception of `AddSequences` of an `IRawSequenceSource` for raw data it cannot add, thrown at
/// `line` of build_db.cpp.
fn raw_data_error(line: u32, message: &str) -> WriteDbError {
    WriteDbError::Exception(NcbiException::new(raw_data_site(line), message))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:418-426
/// `x_AddPig`: the PIG of a copied sequence, the first value of its first definition line's
/// `other-info` (0 without one). An `other-info` without values, whose first value NCBI reads
/// all the same, is LOSAT's refusal.
fn raw_pig(headers: &DeflineSet) -> Result<i32, WriteDbError> {
    let Some(first) = headers.deflines.first() else {
        return Ok(0);
    };
    match &first.other_info {
        None => Ok(0),
        Some(values) => values.first().copied().ok_or_else(|| {
            let mut id = Vec::new();
            if let Some(seq_id) = first.ids.first() {
                crate::seqid::label::fasta(seq_id, &mut id);
            }
            WriteDbError::Unsupported(format!(
                "the first definition line of the input sequence {} has an empty other-info, \
                 whose first value NCBI makeblastdb reads as the PIG (no defined result)",
                String::from_utf8_lossy(&id)
            ))
        }),
    }
}

/// A throw of `CMultisourceException` (`eOutputFileError`) at `line` of build_db.cpp.
const fn create_directories_site(line: u32) -> ThrowSite {
    ThrowSite {
        file: "src/objtools/blast/seqdb_writer/build_db.cpp",
        line,
        kind: "CMultisourceException::eInvalid",
        function: Some("BLASTDB::ncbi::CBuildDatabase::CreateDirectories"),
    }
}

/// `CBuildDatabase::CreateDirectories` on the file system (makeprofiledb's, and makeblastdb's of
/// the command line: `create_directories_in` with `OpenFiles::disk`).
pub(crate) fn create_directories(dbname: &[u8]) -> Result<(), WriteDbError> {
    create_directories_in(dbname, &OpenFiles::disk())
}

// No NCBI counterpart for `files`: LOSAT Web's run answers NCBI's questions of the folder on the
// model of its other tools' outputs (`OpenFiles::folder_is_directory`, `OpenFiles::make_folder`,
// `OpenFiles::folder_writable`; line NP WW4i, 2026-11-28); the file system answers those that
// `files` leaves to it (`Disk`, a folder made in the run's directory).
/// `CBuildDatabase::CreateDirectories` of the run whose files are `files`.
pub(crate) fn create_directories_in(dbname: &[u8], files: &OpenFiles) -> Result<(), WriteDbError> {
    let dir_entry = PathRules::HOST.reset(dbname);
    let Some(at) = dir_entry
        .iter()
        .rposition(|&c| PathRules::HOST.is_separator(c))
    else {
        return Ok(());
    };
    let d = PathRules::HOST.reset(&dir_entry[..=at]);
    let name = d
        .iter()
        .rposition(|&c| PathRules::HOST.is_separator(c))
        .map_or(d, |at| &d[at + 1..]);
    let is_dir = files
        .folder_is_directory(d)
        .unwrap_or_else(|| path_of_bytes(d).is_dir());
    let made = || -> Result<bool, WriteDbError> {
        Ok(match files.make_folder(d) {
            None => create_path(d)?,
            Some(MadeFolder::InRunDirectory(path)) => create_path(&path)?,
            Some(MadeFolder::Outside(made)) => {
                made && crate::report::run_files::fits_path(&create_absolute_path(d)?)
            }
        })
    };
    if !is_dir && !made()? {
        return Err(WriteDbError::Exception(NcbiException::new(
            CREATE_PATH_FAILED,
            [b"Failed to create directory '".as_slice(), name, b"'"].concat(),
        )));
    }
    if !files
        .folder_writable(d)
        .unwrap_or_else(|| check_access_write(d))
    {
        return Err(WriteDbError::Exception(NcbiException::new(
            NO_WRITE_ACCESS,
            [
                b"You do not have write permissions on '".as_slice(),
                name,
                b"'",
            ]
            .concat(),
        )));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:1735-1748
/// `CDirEntry::CheckAccess` for `fWrite` of the path as it was given: `euidaccess` of
/// the path with `F_OK` and `W_OK`. glibc's `euidaccess` calls `access` with the same mode when
/// the process's real and effective user and group ids are equal, and LOSAT makes that call (`F_OK`
/// is 0). For a set-user-ID or set-group-ID process glibc compares the mode bits with the effective
/// ids instead; `access` asks with the real ids there.
#[cfg(unix)]
fn check_access_write(path: &[u8]) -> bool {
    rustix::fs::access(&*path_of_bytes(path), rustix::fs::Access::WRITE_OK).is_ok()
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:1722-1732
/// `CDirEntry::CheckAccess` for `fWrite` without the rights of the ACL (see
/// `create_directories`): only whether the path resolves.
#[cfg(not(unix))]
fn check_access_write(path: &[u8]) -> bool {
    std::fs::metadata(path_of_bytes(path)).is_ok()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2629-2641
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2647-2656
/// `SeqDB_GetFileExtensions` for version 4 (`eBDB_Version4`) without the
/// letter of the molecule.
pub(crate) const VOLUME_EXTENSIONS: [&str; 20] = [
    "al", "in", "hr", "sq", "ni", "nd", "si", "sd", "pi", "pd", "js", "aa", "ab", "ac", "og", "hi",
    "hd", "ti", "td", "xm",
];

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2663-2668
/// `SeqDB_GetLMDBFileExtensions` without the letter of the molecule.
pub(crate) const LMDB_EXTENSIONS: [&str; 7] = ["db", "os", "ot", "tf", "to", "db-lock", "tf-lock"];

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
// NCBI finds the volumes of the existing database with its reader and
// ignores a database it cannot read. LOSAT's reader refuses some alias files
// that NCBI reads (filters, replaced totals, group alias files); leaving
// such an alias file in place would hide the new database behind it, so an
// existing database of that kind stops the build before anything is removed.
//
// Four departures from `DeleteBlastDb`, all in how the existing database is
// found (`crate::seqdb::alias::find_volume_paths`), recorded as
// PD-LOSAT-NCBI-DEFECTS exceptions #2199, #2199-2 and #2342 (tests:
// `tests/makeblastdb_replaced_database.rs`, `tests/makeblastdb_kept_volumes.rs`,
// `tests/makeblastdb_long_cwd.rs`):
//
// * `dbpath` is one database name. NCBI's reader splits the name at spaces
//   and double quotes, so where makeblastdb's absolute output name (the
//   working directory and `-out`, links in `-out` not resolved) has a double
//   quote, or a space from the working directory's path (`my data` and
//   `-out db`), its look-up of the volumes fails and the failure is ignored:
//   only the LMDB files removed before it are gone, the volume files stay,
//   the new files are written over or beside them (an old alias file then
//   hides the new database), and makeblastdb ends with exit status 2 when it
//   opens its result. LOSAT removes the whole existing database of that path
//   (its own files, not another database that its alias file names:
//   `OutputFolder::removal`) and the build ends with status 0. A space typed
//   in `-out` itself is refused at makeblastdb's option check, by NCBI and by
//   LOSAT, before anything is removed: not a departure.
// * The volumes that an alias file names are those in the alias file's own
//   directory. NCBI takes a volume of the same name in the current directory
//   first, and so removes files of another database there, which do not
//   belong to the database being replaced, and leaves the volume files
//   (index, header, sequence, ISAM, mask, `.pog`) of those volumes of that
//   one which the new build does not write over orphaned. LOSAT keeps the other
//   database's files there (PD-LOSAT-NCBI-DEFECTS exception #2199-2), and the
//   run's later look-ups (of the name, and makeblastdb's open of an input
//   database) take them for absent, as NCBI's run finds them gone
//   (`OutputFolder::removal`; not the open of an input where NCBI's look-up
//   splits the output's name, whose removal takes no volume); a volume that is
//   there only is NCBI's, found, so the alias file that names it and the
//   volumes beside it are removed.
// * A volume that an alias file names and that is neither in the current
//   directory nor beside the alias file NCBI's look-up restarts along the
//   search path, and its removal unlinks what that finds, also another
//   database's files in a folder of `BLASTDB`. LOSAT restarts it too and
//   keeps what the restart finds along `BLASTDB` or the registry's entry
//   outside the output's folder (PD-LOSAT-NCBI-DEFECTS exception #2342),
//   which the run's later look-ups take for absent, as NCBI's run finds it
//   gone; the old alias file and the volumes beside it are removed, so the
//   new database opens and the build ends with exit status 0, as NCBI's.
// * In a working directory that NCBI cannot read (4095 bytes or more) with a
//   `.` on the search path (`BLASTDB` or the registry's `[BLAST] BLASTDB`),
//   NCBI finds the database of an `-out` without a folder (`db`, not `sub/db`)
//   through that `.` but looks for its volume files as `/db.pin` and so on, and
//   removes only the alias file and the LMDB files. The volume files that the
//   new build does not write over stay (of an old database of one volume the
//   ID index files of `-parse_seqids` and of makeprofiledb and the
//   `-hash_index` files, and its `.phr`, `.pin` and `.psq` files where the new
//   one has several volumes), and where nothing was removed (an old version 4
//   database of one volume) it writes no "Deleted existing" line. LOSAT
//   removes the database whole (exception #2199-2, Q-DELDB-LONG=A,
//   Q-DELDB-LONG1=A, Q-DELDB-LONG3=A, Q-DELDB-LONGCFG=A and, for
//   makeprofiledb, nucleotide databases and the `-hash_index` files,
//   Q-DELDB-LONG3B=A; one volume built again as several, Q-DELDB-LONG4=A).
//
// makeprofiledb's removal (`delete_makeprofile_db`) finds the existing
// database through the same look-up, with its name as typed: the first point
// with a space or a double quote typed in `-out` ("makeprofiledb" in the
// record). It is this one after its RPS files; of its relative `-out`, a
// database found outside the output's folder keeps its files outside that
// folder (`FoundOutside::Split`, PD-LOSAT-NCBI-DEFECTS exception #2082).
// makeblastdb removes the database it finds whole (`FoundOutside::Removed`):
// its name is from the root (`create_absolute_path`), found by its spelling,
// except in a working directory that NCBI cannot read, where the relative name
// is found along `BLASTDB` and NCBI's removal takes that database.
//
// Not a departure, for both programs: a volume outside the output's folder
// whose index file the working directory holds too (that of a name without a
// path separator, or one that an alias file names) is left, wherever the
// database was found, as NCBI's look-up passes over it (seqdbalias.cpp:255-259,
// :831-859; `OldDbFiles::passed_over`; tests/makeblastdb_kept_volumes.rs and
// tests/makeblastdb_long_cwd.rs). A database outside the output's folder whose
// name holds a double quote is kept too, as NCBI's look-up does not find it.
/// `DeleteBlastDb`: removes the files of the database `dbpath` (and a directory
/// of one of their names, with its contents), found along the search path that `search` makes
/// (`find_volume_paths`), of one found outside the output's folder what the program's rule
/// `rule` takes; whether one was removed, and the files that NCBI's removal takes and
/// LOSAT keeps, which the run's later look-ups take for absent
/// (`OutputFolder::removal`; none, with nothing allocated, where nothing is kept). A database
/// that the path does not hold, or whose name does not resolve (NCBI's ignored exception), loses
/// its LMDB files only; one whose files LOSAT cannot list stops the build before anything is
/// removed.
pub(crate) fn delete_blast_db(
    dbpath: &[u8],
    is_protein: bool,
    rule: FoundOutside,
    search: &dyn Fn() -> SearchPath,
) -> Result<(bool, AbsentFiles), WriteDbError> {
    let seqtype = if is_protein {
        SeqType::Protein
    } else {
        SeqType::Nucleotide
    };
    let found = crate::seqdb::alias::find_volume_paths(dbpath, seqtype, search, |found| {
        OutputFolder::removing(dbpath, found, rule)
    });
    let ((volumes, alias_files), kept) = match found {
        Some(((mut output, outside), Ok(listed))) => output.removal(listed, outside, seqtype),
        Some(((_, outside), Err(SeqDbError::Unsupported { path, message }))) => {
            // N-new-1 of #2082's review: one found outside the output's folder is not this run's
            // to remove, so the refusal says where it is.
            let place = if outside {
                " (it is in a folder of BLASTDB or of the registry's [BLAST] BLASTDB: building \
                 under another name leaves it as it is)"
            } else {
                ""
            };
            return Err(WriteDbError::Other(format!(
                "an existing database is in the way and LOSAT cannot list its files ({}: \
                 {message}); remove it before building {}{place}",
                path.display(),
                String::from_utf8_lossy(dbpath)
            )));
        }
        Some((_, Err(_))) | None => Default::default(),
    };
    let deleted = remove_blast_db(dbpath, is_protein, &volumes, &alias_files);
    Ok((deleted, kept))
}

/// The removals of `DeleteBlastDb` of the database `dbpath`: the LMDB files of the name, then the
/// files of each volume of `volumes` (`VOLUME_EXTENSIONS`, in NCBI's order), then the alias files
/// `alias_files` ([`delete_blast_db`]); `true` when one was removed.
pub(crate) fn remove_blast_db(
    dbpath: &[u8],
    is_protein: bool,
    volumes: &[Vec<u8>],
    alias_files: &[Vec<u8>],
) -> bool {
    let letter = if is_protein { b'p' } else { b'n' };
    // `Remove` of a `CFile` is `CDirEntry::Remove` with `eRecursive` (`super::dir_entry`): a
    // directory of the name is removed with its contents, a symbolic link is removed and its
    // target kept.
    let mut num_files_removed = 0;
    let mut remove = |name: &[u8]| {
        let removed = dir_entry::remove(&path_of_bytes(name));
        num_files_removed += u32::from(removed);
        removed
    };
    // Every name is made in one buffer, reserved once for the longest path and suffix (an LMDB
    // file of a volume, `.00.ptf-lock`): a path, then its suffix written over the last one, with
    // no allocation per name (a volume number of three digits or more grows it).
    const SUFFIX_ROOM: usize = ".00.p".len() + "tf-lock".len();
    let longest = volumes.iter().map(Vec::len).fold(dbpath.len(), usize::max);
    let mut name = Vec::with_capacity(longest + SUFFIX_ROOM);
    for lmdb in LMDB_EXTENSIONS {
        name.clear();
        name.extend_from_slice(dbpath);
        name.extend_from_slice(&[b'.', letter]);
        name.extend_from_slice(lmdb.as_bytes());
        if !remove(&name) {
            let mut index = 0u32;
            // The removals of the volume files are not counted by NCBI.
            loop {
                // `.{index / 10}{index % 10}.{letter}{lmdb}`
                name.truncate(dbpath.len());
                name.push(b'.');
                push_decimal(&mut name, index / 10);
                push_decimal(&mut name, index % 10);
                name.extend_from_slice(&[b'.', letter]);
                name.extend_from_slice(lmdb.as_bytes());
                if !dir_entry::remove(&path_of_bytes(&name)) {
                    break;
                }
                index += 1;
            }
        }
    }
    for file in volumes {
        name.clear();
        name.extend_from_slice(file);
        name.extend_from_slice(&[b'.', letter]);
        let stem = name.len();
        for extension in VOLUME_EXTENSIONS {
            name.truncate(stem);
            name.extend_from_slice(extension.as_bytes());
            remove(&name);
        }
    }
    for file in alias_files {
        remove(file);
    }
    num_files_removed != 0
}

/// Appends the decimal digits of `value` to `name`.
fn push_decimal(name: &mut Vec<u8>, value: u32) {
    if value >= 10 {
        push_decimal(name, value / 10);
    }
    name.push(b'0' + (value % 10) as u8);
}

/// The stream output of a `double` with the default format (six significant digits,
/// `%g`): the seconds of the "Adding sequences" line.
fn format_seconds(value: f64) -> String {
    if value == 0.0 || !value.is_finite() {
        return "0".to_string();
    }
    let scientific = format!("{value:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').unwrap_or((&scientific, "0"));
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let strip = |text: &str| {
        if text.contains('.') {
            text.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            text.to_string()
        }
    };
    if !(-4..6).contains(&exponent) {
        let sign = if exponent < 0 { '-' } else { '+' };
        return format!("{}e{sign}{:02}", strip(mantissa), exponent.abs());
    }
    strip(&format!("{value:.*}", (5 - exponent) as usize))
}

impl<'a> BuildDatabase<'a> {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1114,1133
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1270-1273
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1094
    /// The constructor, then `SetMembBits` with no bits and the lines' own kept, as makeblastdb
    /// calls it. `now` is the time of the build, `version` the format version
    /// (`dbver`), `platform` the platform whose makeblastdb the files follow,
    /// `indices` `indexing` (`eFullIndex` for `-parse_seqids`, `eAddHash` for
    /// `-hash_index`). `title` is bytes: the title of an input database (`-input_type
    /// blastdb`) is copied as it is stored.
    ///
    /// The folder of the database is checked and made as the run's `files` answer
    /// (`create_directories_in`), and its files are made where `files` places them
    /// (`OpenFiles::place`: LOSAT Web's database outside the run's directory, in a folder of the
    /// host's, whose files the run hands back under their names, `OpenFiles::hand_back`); the
    /// command line's `files` (`OpenFiles::disk`) leave both to the file system. The name in the
    /// log and in the deletion's message is NCBI's (`m_OutputDbName`) wherever the files are.
    /// `registry_blastdb` is the registry entry `[BLAST] BLASTDB` of the search path along which
    /// the old database is found (`delete_blast_db`, `SearchPath::from_environment`).
    // No NCBI counterpart for `files` (line NP WW4i, 2026-11-28): see `create_directories_in` and
    // `OpenFiles::place`.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        dbname: &[u8],
        title: &[u8],
        is_protein: bool,
        log: &'a mut dyn Write,
        now: &LocalTime,
        version: DbVersion,
        platform: Platform,
        indices: Indices,
        files: OpenFiles,
        registry_blastdb: Option<&[u8]>,
    ) -> Result<Self, WriteDbError> {
        create_directories_in(dbname, &files)?;
        // The name is the bytes of NCBI's `std::string`: the current directory's bytes joined with
        // `-out`, in the log line, the deletion and the files.
        let output_dbname = create_absolute_path(dbname)?;
        // The name that `create_absolute_path` reads (an absolute name as it is, a relative one
        // without the C spaces at its ends), without its final separators.
        let typed = if dbname.starts_with(b"/") {
            dbname
        } else {
            crate::ncbi_str::truncate_spaces(dbname)
        };
        let database_path = files
            .place(PathRules::HOST.reset(typed), &output_dbname, false)
            .map_err(|source| WriteDbError::Io {
                path: crate::utils::os_bytes::path_from_bytes(output_dbname.clone()),
                source,
            })?
            .unwrap_or_else(|| output_dbname.clone());
        let mol_type = if is_protein { "Protein" } else { "Nucleotide" };
        let _ = write!(
            log,
            "\n\nBuilding a new DB, current time: {}",
            now.log_time()
        );
        endl(log)?;
        let _ = log
            .write_all(b"New DB name:   ")
            .and_then(|()| log.write_all(&output_dbname));
        endl(log)?;
        // The label and the title are two insertions, then the line's end, as NCBI writes them.
        let _ = log
            .write_all(b"New DB title:  ")
            .and_then(|()| log.write_all(title));
        endl(log)?;
        let _ = write!(log, "Sequence type: {mol_type}");
        endl(log)?;
        let search = || SearchPath::from_environment(registry_blastdb);
        let (deleted, kept) =
            delete_blast_db(&database_path, is_protein, FoundOutside::Removed, &search)?;
        if deleted {
            let _ = write!(log, "Deleted existing {mol_type} BLAST database named ")
                .and_then(|()| log.write_all(&output_dbname));
            endl(log)?;
        }
        let _ = write!(log, "Keep MBits: T");
        endl(log)?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1119-1132
        // The limit of 1000*1000*1000 that the constructor sets is replaced
        // by makeblastdb before a sequence is added.
        let output_db = WriteDb::new(
            &database_path,
            is_protein,
            title,
            now.index_date().as_bytes(),
            1000 * 1000 * 1000,
            version,
            platform,
            indices,
        );
        let mut output_db = output_db;
        output_db.set_column_date_fallback(now.log_time().as_bytes());
        output_db.set_index_base_name(&output_dbname);
        Ok(Self {
            is_protein,
            log,
            cout: None,
            output_db,
            output_dbname,
            database_path,
            kept,
            files,
            parse_ids: indices.full,
            taxids: TaxIdSet::default(),
            mask_data: None,
            found_matching_masks: false,
            address_order: None,
            leaf_tax_ids: LeafTaxIds::new(),
            utf8_once: Utf8TagOnce::default(),
            built: Built::starting(Names::BIOSEQ.start),
        })
    }

    /// Sets the real standard output stream for writer stdout messages (`ib=...,n4sz=...`) when
    /// `log` is a `-logfile` file rather than standard output.
    pub(crate) fn set_cout(&mut self, cout: &'a mut dyn Write) {
        self.cout = Some(cout);
    }

    /// `oid_masks` of the `CBuildDatabase` constructor (`-oid_masks`): the OID mask files the
    /// volumes write (`writedb::oid_list`).
    pub fn set_oid_masks(&mut self, oid_masks: u64) {
        self.output_db.set_oid_masks(oid_masks);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1216-1219
    /// `SetTaxids`: the taxids of `-taxid` or `-taxid_map`.
    pub fn set_taxids(&mut self, taxids: TaxIdSet) {
        self.taxids = taxids;
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1211-1213
    /// The message of `~CBuildDatabase` about the taxids: `Some` when `-taxid_map` matched no
    /// sequence.
    pub fn taxid_message(&self) -> Option<Vec<u8>> {
        (!self.taxids.has_ever_fixed_id()).then(|| {
            crate::ncbi_exception::post_text(
                b"Error: [makeblastdb] ",
                b"No sequences matched any of the taxids provided.",
            )
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1583-1594
    /// `RegisterMaskingAlgorithm` of a program, its options and a name: see
    /// [`WriteDb::register_mask_algorithm_at`].
    ///
    /// With `-gi_mask` the files of the algorithm's GI masks are made where the run's files place
    /// `name` (`OpenFiles::place`: LOSAT Web's names outside the run's directory, as the
    /// database's files; line NP WW4i, 2026-11-28).
    pub fn register_masking_algorithm(
        &mut self,
        program: i32,
        options: &[u8],
        name: &[u8],
    ) -> Result<i32, WriteDbError> {
        let placed = if self.output_db.uses_gi_masks() {
            self.files
                .place(name, name, true)
                .map_err(|source| WriteDbError::Io {
                    path: crate::utils::os_bytes::path_from_bytes(name.to_vec()),
                    source,
                })?
        } else {
            None
        };
        self.output_db.register_mask_algorithm_at(
            program,
            options,
            name,
            placed.as_deref().unwrap_or(name),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1596-1607
    // The first argument of this overload is the id of `-mask_id` (the call
    // in makeblastdb.cpp:966 passes `id_list[i], desc_list[i], opts`).
    /// `RegisterMaskingAlgorithm` of an id, a description and options: see
    /// [`WriteDb::register_mask_algorithm_id`].
    pub fn register_masking_algorithm_id(
        &mut self,
        id: &[u8],
        description: &[u8],
        options: &[u8],
    ) -> Result<i32, WriteDbError> {
        self.output_db
            .register_mask_algorithm_id(id, description, options)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1609-1612
    // The masks are looked up by the Seq-ids of each sequence (`bs->GetId()`): with
    // `-parse_seqids` the parsed ids, else its `local id` (`add_masks_for_seq_id`).
    /// `SetMaskDataSource`: the masked ranges of the sequences. makeblastdb calls it when it
    /// reads the first mask list that has masks, with an empty set, and goes on inserting into
    /// it through [`Self::mask_data_source_mut`] (`process_mask_data` does the same); every
    /// insert comes before the first sequence is added.
    pub fn set_mask_data_source(&mut self, ranges: MaskedRangeSet) {
        self.mask_data = Some(ranges);
    }

    /// The set that `set_mask_data_source` handed over, to insert into.
    pub fn mask_data_source_mut(&mut self) -> Option<&mut MaskedRangeSet> {
        self.mask_data.as_mut()
    }

    /// `m_FoundMatchingMasks`: whether a sequence has been given mask data.
    #[cfg(test)]
    pub fn found_matching_masks(&self) -> bool {
        self.found_matching_masks
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1204-1210
    // The message is posted when the `CBuildDatabase` is destroyed: in makeblastdb, when the
    // application object goes (`m_DB` is a member), so after the log of `EndBuild`, after the
    // exception message of a failed build and after the metadata file. The caller of LOSAT's
    // build calls this at that point.
    /// The destructor's diagnostic: `warn` gets the message (without its final newline)
    /// when mask data were read and no sequence matched.
    pub fn post_destruction_diagnostics(&self, warn: Warn<'_>) {
        if self.mask_data.is_some() && !self.found_matching_masks {
            warn(&crate::ncbi_exception::post_text(
                b"Error: [makeblastdb] ",
                b"No sequences matched any of the masks provided.\n\
                  Please ensure that the -parse_seqids option is used in the\n\
                  filtering program as well as makeblastdb.",
            ));
        }
    }

    /// Test hook: see [`WriteDb::set_column_date`].
    #[cfg(test)]
    pub(crate) fn set_column_date(&mut self, index: usize, date: &[u8]) {
        self.output_db.set_column_date(index, date);
    }

    /// NCBI's name of the database (`m_OutputDbName`, `GetOutputDbName`).
    pub(crate) fn output_dbname(&self) -> &[u8] {
        &self.output_dbname
    }

    /// The platform whose makeblastdb the files follow (the database writer's).
    pub(crate) fn platform(&self) -> Platform {
        self.output_db.platform()
    }

    /// The run's files (`OpenFiles`), which note a failed write of an output of the build.
    pub(crate) fn files(&self) -> &OpenFiles {
        &self.files
    }

    /// The path of the database's files (`new`): NCBI's name of the database
    /// (`GetOutputDbName`), or where the run's files placed them.
    pub(crate) fn database_path(&self) -> &[u8] {
        &self.database_path
    }

    /// The files that the removal of the old database kept ([`Self::kept`]).
    pub(crate) fn kept_files(&self) -> &AbsentFiles {
        &self.kept
    }

    /// The log stream (`m_LogFile`).
    pub fn log(&mut self) -> &mut dyn Write {
        self.log
    }

    /// `SetMaxFileSize`.
    pub fn set_max_file_size(&mut self, max_file_size: u64) {
        self.output_db.set_max_file_size(max_file_size);
    }

    /// The constructor's `use_gi_mask` (`makeblastdb -gi_mask`): see [`WriteDb::use_gi_masks`].
    /// Called before the masking algorithms are registered.
    pub fn use_gi_masks(&mut self) {
        self.output_db.use_gi_masks();
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:859-876
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:473-487
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:894-901
    // The FASTA source applies `s_FixBioseqDeltas` before it hands a
    // sequence over; its errors arrive as errors of the source. What it makes of a delta
    // that `Seq-inst.length` does not describe meets the sequence here (`delta_fix`).
    /// `AddSequences` of an `IBioseqSource`: `true` when a sequence was added.
    fn add_sequences<R: Read, S: ResidueStore, F: FixDelta<S::Delta>>(
        &mut self,
        source: &mut TypedBioseqSource<R, S, F>,
        warn: Warn<'_>,
    ) -> Result<bool, WriteDbError> {
        let mut found = false;
        let start = std::time::Instant::now();
        let mut count = 0u64;
        while let Some(mut bioseq) = source.next_bioseq(warn).map_err(|error| match error.kind {
            SourceErrorKind::Creation => WriteDbError::creation(error.message),
            SourceErrorKind::OutOfMemory => WriteDbError::OutOfMemory,
            SourceErrorKind::Std => {
                WriteDbError::Std(String::from_utf8_lossy(&error.message).into_owned())
            }
            SourceErrorKind::Refused => {
                WriteDbError::Unsupported(String::from_utf8_lossy(&error.message).into_owned())
            }
        })? {
            // The reader's posts of this record may have ended the run.
            stop_at_closed_pipe()?;
            let bioseq_id = bioseq.first_id_fasta();
            if let Some(parsed) = bioseq.parsed.as_mut() {
                if let Some(gi) = deflines::large_gi_to_skip(&parsed.ids, &mut *warn) {
                    let _ = write!(
                        self.log,
                        "Ignoring gi '{gi}' as it has value larger then 4294967295"
                    );
                    endl(self.log)?;
                    continue;
                }
                deflines::localize_other_molecule(&mut parsed.ids, self.is_protein, &mut *warn);
            }
            if bioseq.is_aa != self.is_protein {
                continue;
            }
            if bioseq.length > 0x7fff_ffff {
                return Err(WriteDbError::Creation(format!(
                    "Sequences longer than 2,147,483,647 bases are not supported.  Offending \
                     sequence is {bioseq_id}"
                )));
            }
            let mut added = false;
            if bioseq.length != 0 {
                if self.parse_ids {
                    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:473-477,497
                    // `x_EditHeaders` sets the taxids (`FixTaxId`); its other edits do
                    // nothing for makeblastdb's FASTA input (no GIs removed, no
                    // membership bits or leaf taxids given).
                    let mut headers = deflines::extract_bioseq_deflines(&bioseq, &mut *warn);
                    self.output_db.post_extracted_deflines(&headers);
                    self.post_extracted(&mut *warn)?;
                    self.taxids.fix_tax_id(&mut headers);
                    if let Some(fix) = bioseq.delta_fix.take() {
                        self.delta_fix(fix, &mut bioseq, &mut *warn)?;
                    }
                    if bioseq.seq_data.is_some() {
                        // `bs->GetId()`: the ids after `AddSequences`' edit of the ones of the
                        // other molecule type (`localize_other_molecule`, above).
                        let ids = self
                            .mask_data
                            .is_some()
                            .then(|| bioseq.parsed.as_ref().map(|parsed| parsed.ids.clone()))
                            .flatten();
                        stop_at_closed_pipe()?;
                        self.output_db.add_sequence(bioseq)?;
                        self.output_db.set_deflines(headers);
                        added = true;
                        if let Some(ids) = ids {
                            self.add_masks_for_seq_id(&ids, &bioseq_id)?;
                        }
                    }
                } else {
                    // The definition line without `-parse_seqids` gets the global taxid
                    // of `-taxid` (or 0); `-taxid_map` requires `-parse_seqids`.
                    self.output_db.extract_bioseq_deflines(&bioseq);
                    self.post_extracted(&mut *warn)?;
                    if let Some(fix) = bioseq.delta_fix.take() {
                        self.delta_fix(fix, &mut bioseq, &mut *warn)?;
                    }
                    if bioseq.seq_data.is_some() {
                        // `bs->GetId()` is the `local id N` that `CFastaReader` numbers the
                        // sequences by (`CSeqIdGenerator::GenerateID` without a prefix); a
                        // number that is no `int` matches none.
                        let ids: Vec<ParsedSeqId> = self
                            .mask_data
                            .is_some()
                            .then(|| bioseq.local_id.parse::<i32>().ok())
                            .flatten()
                            .map(|number| ParsedSeqId::Local(ObjectId::Id(number)))
                            .into_iter()
                            .collect();
                        stop_at_closed_pipe()?;
                        self.output_db.add_sequence(bioseq)?;
                        self.output_db.set_taxid(self.taxids.global_taxid());
                        added = true;
                        self.add_masks_for_seq_id(&ids, &bioseq_id)?;
                    }
                }
            }
            // The serializer's posts of the publication of the sequence before this one
            // (`AddSequence`'s `x_Publish`), before the reader reads (and warns about) the next
            // record; both go to the standard error stream in that order.
            self.post_diagnostics(warn);
            if !added {
                let _ = write!(
                    self.log,
                    "Ignoring sequence '{bioseq_id}' as it has no sequence data"
                );
                endl(self.log)?;
                continue;
            }
            found = true;
            count += 1;
        }
        if count != 0 {
            let _ = write!(
                self.log,
                "Adding sequences from FASTA; added {count} sequences in {} seconds.",
                format_seconds(start.elapsed().as_secs_f64())
            );
            endl(self.log)?;
        }
        Ok(found)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:446-466
    // The Seq-ids are `bs->GetId()`: the parsed ids of a sequence with `-parse_seqids`, its
    // `local id` without it. A sequence with no 31-bit local id has none. The GIs are those of
    // the first definition line (the Bioseq's ids), in its order; `-gi_mask` requires
    // `-parse_seqids`.
    //
    // Where NCBI's order of the ranges is the memory addresses', LOSAT's order is written, so that
    // `SetMaskData`'s checks of all the algorithms and the rest of the build run as in NCBI; the
    // first such sequence is kept (`sequence`: its first Seq-id) for `end_build`. With `-gi_mask`
    // the ranges of a sequence without a GI are written nowhere, and their order does not matter.
    fn add_masks_for_seq_id(
        &mut self,
        ids: &[ParsedSeqId],
        sequence: &str,
    ) -> Result<(), WriteDbError> {
        let Some(mask_data) = self.mask_data.as_mut() else {
            return Ok(());
        };
        let found = mask_data.get_ranges(ids);
        if ranges_are_empty(found.ranges) {
            return Ok(());
        }
        let gi_masks = self.output_db.uses_gi_masks();
        let gis: Vec<i64> = match gi_masks {
            true => ids.iter().filter_map(ParsedSeqId::gi).collect(),
            false => Vec::new(),
        };
        self.output_db.set_mask_data(found.ranges, &gis)?;
        self.found_matching_masks = true;
        let written = !gi_masks || !gis.is_empty();
        if let (None, Some(seq_ids), true) = (&self.address_order, &found.address_ordered, written)
        {
            self.address_order = Some(address_order_refusal(seq_ids, sequence));
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1403-1420
    /// `AddFasta`: adds the sequences of one FASTA input. An error ends the
    /// build and removes its files. A closed pipe at a line of the log (`endl`) ends the build
    /// at once, without `EndBuild`, as SIGPIPE ends NCBI's process inside `AddSequences` or
    /// inside the `EndBuild` of its handler, before the files are removed.
    pub fn add_fasta<R: Read>(
        &mut self,
        fasta_file: R,
        warn: Warn<'_>,
    ) -> Result<(), WriteDbError> {
        let added = if self.is_protein {
            let mut source = TypedBioseqSource::protein(fasta_file, self.parse_ids);
            self.add_sequences(&mut source, &mut *warn)
        } else {
            let mut source = TypedBioseqSource::nucleotide(fasta_file, self.parse_ids);
            self.add_sequences(&mut source, &mut *warn)
        };
        let result = match added {
            Ok(true) => Ok(()),
            Ok(false) => Err(WriteDbError::Creation("No sequences added".to_string())),
            Err(error) => Err(error),
        };
        // A post that met a closed pipe ended the run (`stop_at_closed_pipe`): what the build
        // gave after it, an error included, is not looked at.
        stop_at_closed_pipe()?;
        match result {
            Err(error) if !error.is_closed_pipe() => match self.end_build(true, warn) {
                Err(stop) if stop.is_closed_pipe() => {
                    // A refusal of LOSAT's leaves no file of the build, also where a closed pipe
                    // ends the run at the log of that `EndBuild` (makeblastdb removes them
                    // after the refusal it returns otherwise).
                    if error.is_losat_own() {
                        self.erase_after_refusal();
                    }
                    Err(stop)
                }
                // The error of the build is the one already in hand.
                _ => Err(error),
            },
            result => result,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:559-578
    /// `CMakeBlastDBApp::x_AddSeqEntries`: reads top-level `Seq-entry` / `Bioseq-set` objects in
    /// `format` until EOF; once any object yields a sequence (`found` is true), subsequent objects
    /// are still parsed and scope-checked (matching NCBI's short-circuit of `AddSequences`)
    /// without calling `AddSequences` again. Posts `No sequences written` if none were added from
    /// this input.
    pub(crate) fn add_seq_entries(
        &mut self,
        input: &mut dyn Read,
        format: AsnFormat,
        skip_unver: bool,
        scan_cfastareader: bool,
        warn: Warn<'_>,
    ) -> Result<(), WriteDbError> {
        // The stream reads with the run's registry and hands it back after its last object.
        let mut stream = AsnStream::new(input, format, std::mem::take(&mut self.built));
        let mut found = false;
        let read = loop {
            let mut source = match stream.next_source(skip_unver, warn, &mut self.utf8_once) {
                Ok(Some(source)) => source,
                Ok(None) => break Ok(()),
                Err(error) => break Err(error),
            };
            if !found {
                match self.add_asn_bioseqs(&mut source, stream.classes(), scan_cfastareader, warn) {
                    Ok(added) => found = added,
                    Err(error) => break Err(error),
                }
            }
        };
        self.built = stream.into_classes();
        read?;
        if !found {
            warn(&crate::ncbi_exception::post_text(
                b"Warning: [makeblastdb] ",
                b"No sequences written",
            ));
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:469-505,806-902
    /// `AddSequences` over one `CSeqEntrySource`.
    fn add_asn_bioseqs(
        &mut self,
        source: &mut SeqEntrySource,
        built: &mut Built,
        scan_cfastareader: bool,
        warn: Warn<'_>,
    ) -> Result<bool, WriteDbError> {
        let mut found = false;
        let start = std::time::Instant::now();
        let mut count = 0u64;
        while let Some(mut bioseq) = source.next_bioseq(warn)? {
            // The reader's posts of this object may have ended the run.
            stop_at_closed_pipe()?;
            let bioseq_id = bioseq.first_id_fasta();
            if !bioseq.ids.is_empty() {
                if let Some(gi) = deflines::large_gi_to_skip(&bioseq.ids, &mut *warn) {
                    let _ = write!(
                        self.log,
                        "Ignoring gi '{gi}' as it has value larger then 4294967295"
                    );
                    endl(self.log)?;
                    continue;
                }
                deflines::localize_other_molecule(&mut bioseq.ids, self.is_protein, &mut *warn);
            }
            if bioseq.is_aa != self.is_protein {
                continue;
            }
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:859-866
            // `bs->GetLength()` reads `Seq-inst.length` itself, not the map's length the title
            // took.
            if bioseq.unset_length {
                return Err(unset_inst_length());
            }
            if bioseq.length > 0x7fff_ffff {
                return Err(WriteDbError::Creation(format!(
                    "Sequences longer than 2,147,483,647 bases are not supported.  Offending \
                     sequence is {bioseq_id}"
                )));
            }
            let mut added = false;
            if bioseq.length != 0 {
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:469-505
                // `x_EditAndAddBioseq` makes the sequence's definition lines
                // (`ExtractBioseqDeflines`), which builds their classes.
                built.note_set(&ClassSet::DEFLINES);
                let (mut headers, binary) =
                    self.extract_asn_deflines(&mut bioseq, built, scan_cfastareader, warn)?;
                if !binary {
                    self.output_db.post_extracted_deflines(&headers);
                    self.post_extracted(warn)?;
                }
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:477,1478-1512
                // `x_EditHeaders`: `FixTaxId`, and `s_SetDeflineLeafs` with `m_KeepLeafs` false
                // clears `links` while keeping `memberships` and `other-info`.
                self.taxids.fix_tax_id(&mut headers);
                for defline in &mut headers.deflines {
                    defline.links = None;
                }
                if let Err(error) = fix_asn_delta(&mut bioseq) {
                    self.post_diagnostics(warn);
                    return Err(error);
                }
                if bioseq.seq_data.is_some() {
                    if !bioseq.title_alternatives.is_empty() {
                        return Err(title_pick_refusal(bioseq.title_pick_order));
                    }
                    let seq_len = bioseq.length as u32;
                    let short = bioseq
                        .seq_data
                        .as_ref()
                        .and_then(|data| short_nucleotide_data(data, seq_len));
                    let mask_ids = self.mask_data.is_some().then(|| bioseq.ids.clone());
                    let writer_bioseq = Bioseq {
                        local_id: String::new(),
                        title: Vec::new(),
                        is_aa: bioseq.is_aa,
                        length: bioseq.length,
                        seq_data: bioseq.seq_data,
                        parsed: Some(ParsedIds {
                            ids: bioseq.ids,
                            hist_old_id: None,
                            defline_field: Vec::new(),
                            title_descr: None,
                        }),
                        delta_fix: None,
                    };
                    stop_at_closed_pipe()?;
                    let add_res = self.output_db.add_sequence(writer_bioseq);
                    self.post_diagnostics(warn);
                    add_res?;
                    if let Some(short) = short {
                        return Err(short_nucleotide_refusal(short, seq_len));
                    }
                    self.output_db.set_deflines(headers);
                    added = true;
                    if let Some(ids) = mask_ids {
                        self.add_masks_for_seq_id(&ids, &bioseq_id)?;
                    }
                }
            }
            self.post_diagnostics(warn);
            if !added {
                let _ = write!(
                    self.log,
                    "Ignoring sequence '{bioseq_id}' as it has no sequence data"
                );
                endl(self.log)?;
                continue;
            }
            found = true;
            count += 1;
        }
        if count != 0 {
            let _ = write!(
                self.log,
                "Adding sequences from FASTA; added {count} sequences in {} seconds.",
                format_seconds(start.elapsed().as_secs_f64())
            );
            endl(self.log)?;
        }
        Ok(found)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:777-837
    /// `ExtractBioseqDeflines` for an ASN.1 Bioseq (priority: `ASN1_BlastDefLine` binary header,
    /// `CFastaReader` user object when `scan_cfastareader` is true, then `x_BuildDeflinesFromBioseq`).
    fn extract_asn_deflines(
        &mut self,
        bioseq: &mut AsnBioseq,
        built: &mut Built,
        scan_cfastareader: bool,
        warn: Warn<'_>,
    ) -> Result<(DeflineSet, bool), WriteDbError> {
        // The other titles matter only where the title is used.
        let alternatives = std::mem::take(&mut bioseq.title_alternatives);
        if let Some(bin_hdr) = bioseq.binary_header.take() {
            let (decoded, posts) =
                deflines::decode_binary_deflines_with_names(&bin_hdr, Names::DEFLINE_HEADER, built);
            write_serial_posts(posts, warn, &mut self.utf8_once);
            let mut decoded = match decoded {
                Ok(inner) => inner,
                Err(ReadError::Serial(e) | ReadError::Exception(e)) => {
                    return Err(WriteDbError::Exception(e));
                }
                Err(ReadError::OutOfMemory) => return Err(WriteDbError::OutOfMemory),
                Err(ReadError::Std(what)) => return Err(WriteDbError::Std(what.to_string())),
                Err(ReadError::Unsupported(what)) => return Err(WriteDbError::Unsupported(what)),
                Err(ReadError::Eof) => {
                    return Err(WriteDbError::Unsupported(
                        "unexpected end of ASN1_BlastDefLine binary header".to_string(),
                    ));
                }
            };
            // A NULL definition line (`x_SetDeflinesFromBinary`) or Seq-id of one (`GetDeflineKeys`
            // of `x_SetLinkAndMbit`): `CRef`'s dereference (probe D3c-6a b1, b3: an address report;
            // b2, b4: after the stream failed, its line feed).
            if decoded.null_defline || !decoded.null_seqids.is_empty() {
                return Err(null_pointer(crate::ncbi_exception::main_diag_failbit()));
            }
            deflines::strip_empty_lists(&mut decoded.set);
            return Ok((decoded.set, true));
        }
        if scan_cfastareader {
            if let Some(field) = bioseq.cfastareader_defline.as_deref() {
                if let Some(set) = deflines::second_parse_field(field, bioseq.is_aa, warn) {
                    if deflines::use_fasta_reader_deflines(
                        &bioseq.ids,
                        bioseq.hist_old_id.as_ref(),
                        &set,
                    ) {
                        return Ok((set, false));
                    }
                }
            }
        }
        let set = deflines::deflines_of_bioseq(
            bioseq.ids.clone(),
            std::mem::take(&mut bioseq.title),
            &bioseq.descr_taxids,
        )
        .ok_or_else(|| WriteDbError::Creation("Error: No deflines provided.".to_string()))?;
        // A title whose text NCBI picks by memory order is used from here on: the bad characters
        // `post_extracted_deflines` posts must be the same for every text, and the text is stored
        // with the sequence (`add_asn_bioseqs`); with no sequence data it is not.
        bioseq.title_alternatives = alternatives;
        if !bioseq.title_alternatives.is_empty() {
            let bad_chars = |set: &DeflineSet| {
                let mut bad = Vec::new();
                encode_defline_set(set, &mut bad);
                bad
            };
            let bad = bad_chars(&set);
            for title in &bioseq.title_alternatives {
                let mut other = set.clone();
                other.deflines[0].title = Some(title.clone());
                if bad_chars(&other) != bad {
                    return Err(title_pick_refusal(bioseq.title_pick_order));
                }
            }
        }
        Ok((set, false))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1278-1286
    /// `SetLeafTaxIds` of `taxids` with the second argument true: the leaf taxids of a copied
    /// database's definition lines (`raw_source::scan_leaf_tax_ids`), which the copy adds to a
    /// line's own. A closed pipe at the log line ends the build there (`endl`).
    pub(crate) fn set_leaf_tax_ids(&mut self, taxids: LeafTaxIds) -> Result<(), WriteDbError> {
        let _ = write!(self.log, "Keep Leaf Taxids: T");
        endl(self.log)?;
        self.leaf_tax_ids = taxids;
        Ok(())
    }

    /// The run's flag of the UTF8String warning, which posts once in a run.
    pub(crate) fn utf8_once(&mut self) -> &mut Utf8TagOnce {
        &mut self.utf8_once
    }

    /// The run's registry of classes (`built`), for the reader of the mask data, which notes in
    /// it the classes of what it reads before the entries are read
    /// (`MaskFileReader::noting`).
    pub(crate) fn classes_mut(&mut self) -> &mut Built {
        &mut self.built
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:428-442
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1478-1512
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1562-1575
    // makeblastdb gives no membership bits and keeps a line's own (`SetMembBits`), and removes
    // no GI: those edits change nothing. A line some of whose keys
    // (`GetDeflineKeys`, `GetSeqIdKey` of each Seq-id) are in the map of leaf taxids gets the
    // ascending union of its own leaf taxids and the map's; any other keeps its own as stored.
    /// `x_EditHeaders` of a copied sequence: `FixTaxId`, then the leaf taxids.
    fn edit_raw_headers(&mut self, headers: &mut DeflineSet) {
        self.taxids.fix_tax_id(headers);
        if self.leaf_tax_ids.is_empty() {
            return;
        }
        for defline in &mut headers.deflines {
            let mut found: Option<BTreeSet<i32>> = None;
            for id in &defline.ids {
                let key = seq_id_key(id);
                if key.is_empty() {
                    continue;
                }
                if let Some(leafs) = self.leaf_tax_ids.get(&key) {
                    found.get_or_insert_with(BTreeSet::new).extend(leafs);
                }
            }
            if let Some(mut taxids) = found {
                taxids.extend(defline.links.iter().flatten().copied());
                defline.links = Some(taxids.into_iter().collect());
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:904-1048
    // The columns of the input other than its mask column are made in the output (`FindColumn`,
    // else `CreateUserColumn`) with all their metadata before the first sequence. Each sequence
    // is checked, its definition lines edited, and it is added in the form of the sequence file
    // with its PIG, its definition lines, the blobs of its columns that are not empty and its
    // masks: the input's ranges, then, for each definition line whose Seq-ids `-mask_data` has
    // ranges of, all the algorithms of that lookup (`GetRanges`), which makes the masks
    // matched. The masks are set when an algorithm has a range.
    //
    // Unlike `add_fasta`, an error does not end the build: makeblastdb leaves it open, and its
    // writer is closed when it is destroyed (`close_at_destruction`).
    /// `AddSequences` of an `IRawSequenceSource`: copies the sequences of `source`, then logs their
    /// count when there were any. `warn` gets the writer's diagnostics as they are posted.
    pub(crate) fn add_raw_sequences(
        &mut self,
        source: &mut RawSeqDbSource<'_>,
        warn: Warn<'_>,
    ) -> Result<(), RawCopyError> {
        let start = std::time::Instant::now();
        let mut output_columns = Vec::with_capacity(source.column_titles().len());
        for index in 0..source.column_titles().len() {
            let title = source.column_titles()[index].clone();
            if title == MASK_DATA_TITLE {
                output_columns.push(None);
                continue;
            }
            let output_id = match self.output_db.find_column(&title) {
                Some(id) => id,
                None => self.output_db.create_user_column(&title)?,
            };
            for (key, value) in source.column_meta_data(index)? {
                self.output_db
                    .add_column_meta_data(output_id, &key, &value)?;
            }
            output_columns.push(Some(output_id));
        }

        let mut count = 0u64;
        while let Some(raw) = source.next()? {
            stop_at_closed_pipe()?;
            if raw.negative_length {
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:969-988
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:139-149
                // A negative 32-bit protein length produces a non-empty `CTempString`, so
                // `x_EditHeaders` runs and `CWriteDB_Impl::AddSequence` publishes the prior
                // sequence before `std::string::assign` throws `basic_string::_M_create`.
                let mut headers = raw.deflines;
                self.edit_raw_headers(&mut headers);
                return Err(self.output_db.add_raw_negative_length().into());
            }
            if raw.sequence.is_empty() {
                return Err(raw_data_error(970, "Error in raw data: no sequence").into());
            }
            if !raw.ambiguities.is_empty() && self.is_protein {
                return Err(raw_data_error(
                    975,
                    "Error in raw data: protein db cannot with ambiguities",
                )
                .into());
            }
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:979-983
            // NCBI's error for a sequence without header is its empty header, which LOSAT's
            // reader gives as a set without lines and the scan of the leaf taxids refused.
            let mut headers = raw.deflines;
            self.edit_raw_headers(&mut headers);
            self.output_db
                .add_raw_sequence(raw.sequence, raw.ambiguities)?;
            self.output_db.set_pig(raw_pig(&headers)?);

            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1010-1031
            // With `-gi_mask` the masks of a copied sequence go under the GIs of all its
            // definition lines, in their order; a sequence without a GI writes none, and the
            // order of its ranges does not matter.
            let gis: Vec<i64> = match self.output_db.uses_gi_masks() {
                true => headers
                    .deflines
                    .iter()
                    .flat_map(|defline| defline.ids.iter().filter_map(ParsedSeqId::gi))
                    .collect(),
                false => Vec::new(),
            };
            let written = !self.output_db.uses_gi_masks() || !gis.is_empty();
            let mut masks = raw.masks;
            if let Some(mask_data) = self.mask_data.as_mut() {
                for defline in &headers.deflines {
                    let found = mask_data.get_ranges(&defline.ids);
                    if ranges_are_empty(found.ranges) {
                        continue;
                    }
                    masks.extend(found.ranges.iter().cloned());
                    self.found_matching_masks = true;
                    if let (None, Some(seq_ids), true) =
                        (&self.address_order, &found.address_ordered, written)
                    {
                        let mut sequence = Vec::new();
                        if let Some(id) = headers.deflines[0].ids.first() {
                            crate::seqid::label::fasta(id, &mut sequence);
                        }
                        self.address_order = Some(address_order_refusal(
                            seq_ids,
                            &String::from_utf8_lossy(&sequence),
                        ));
                    }
                }
            }
            self.output_db.set_deflines(headers);
            for (blob, output_id) in raw.column_blobs.iter().zip(&output_columns) {
                let Some(output_id) = *output_id else {
                    continue;
                };
                if !blob.is_empty() {
                    self.output_db.set_blob_data(output_id, blob)?;
                }
            }
            if !ranges_are_empty(&masks) {
                self.output_db.set_mask_data(&masks, &gis)?;
            }
            self.post_diagnostics(warn);
            count += 1;
        }
        if count != 0 {
            let _ = write!(
                self.log,
                "Adding sequences from raw db source; added {count} sequences in {} seconds.",
                format_seconds(start.elapsed().as_secs_f64())
            );
            endl(self.log)?;
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:100-108
    // An error that ends makeblastdb outside `AddFasta` (which ends its build and removes its
    // files) leaves the build open: the writer is closed when makeblastdb's application is
    // destroyed, after the error's message and `~CBuildDatabase`'s, and writes what was added,
    // the sequence added last included. A `CWriteDBException` of that close is posted; NCBI's
    // destructor lets any other exception end the process, where LOSAT posts the error's
    // message. A refusal of LOSAT's there (`WriteDbError::is_losat_own`) removes every file of
    // the build, as `erase_after_refusal` does.
    /// The close of the writer by its destructor after an error: the messages it posts (the
    /// diagnostics of the sequence written last, the error of the close), each without its final
    /// newline.
    pub(crate) fn close_at_destruction(&mut self) -> Vec<Vec<u8>> {
        let mut messages = Vec::new();
        let error = self.output_db.close().err();
        self.flush_writer_stdout();
        let diagnostics = self.output_db.take_diagnostics();
        if !diagnostics.is_empty() {
            messages.push(
                diagnostics
                    .strip_suffix(b"\n")
                    .unwrap_or(&diagnostics)
                    .to_vec(),
            );
        }
        if let Some(error) = error {
            let _ = self.output_db.destroy_after_failed_close();
            if error.is_losat_own() {
                for file in &self.output_db.every_file() {
                    let _ = dir_entry::remove(&path_of_bytes(file));
                }
            }
            messages.push(match error {
                WriteDbError::Creation(_)
                | WriteDbError::CreationBytes(_)
                | WriteDbError::GiOnlyBetweenKeys { .. } => {
                    crate::ncbi_exception::post_text(b"Error: [makeblastdb] ", &error.message())
                }
                other => other.destructor_error().message(),
            });
        }
        messages
    }

    /// Closes the writer, when it is open, without writing `EndBuild`'s log lines, and removes
    /// every file of the build: those that NCBI's `ListFiles` leaves out too
    /// (`WriteDb::every_file`). The end of a build that LOSAT refuses, whatever its input and
    /// wherever the refusal comes (`makeblastdb::is_losat_error`): no file of the build remains.
    pub(crate) fn erase_after_refusal(&mut self) {
        // The writers that a failed close left alive write their files when they are destroyed:
        // before the removal, so that none of them remains.
        if self.output_db.close().is_err() {
            let _ = self.output_db.destroy_after_failed_close();
        }
        for file in &self.output_db.every_file() {
            let _ = dir_entry::remove(&path_of_bytes(file));
        }
    }

    /// `s_FixBioseqDeltas` on a delta that `Seq-inst.length` does not describe
    /// (`Bioseq::delta_fix`), after the definition lines (`x_EditAndAddBioseq`), whose
    /// diagnostics come first where it throws: the length of the raw sequence it made, or its
    /// throw for a protein delta.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:297-304,370,395-397
    #[cold]
    fn delta_fix(
        &mut self,
        fix: DeltaFix,
        bioseq: &mut Bioseq,
        warn: Warn<'_>,
    ) -> Result<(), WriteDbError> {
        let error = match fix {
            DeltaFix::Length(length) => {
                bioseq.length = length;
                return Ok(());
            }
            DeltaFix::ProteinDelta => {
                let best_id = match &bioseq.parsed {
                    Some(parsed) => {
                        let mut out = Vec::new();
                        if let Some(id) = find_best(&parsed.ids, best_rank_score) {
                            crate::seqid::label::fasta(id, &mut out);
                        }
                        out
                    }
                    None => format!("lcl|{}", bioseq.local_id).into_bytes(),
                };
                WriteDbError::Exception(NcbiException::new(
                    PROTEIN_DELTA,
                    [
                        best_id.as_slice(),
                        b": Protein delta sequences are not supported.",
                    ]
                    .concat(),
                ))
            }
        };
        self.post_diagnostics(warn);
        Err(error)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:473-485
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:158-161,887-893
    /// The posts of `ExtractBioseqDeflines`' serialization of a sequence's definition lines, at
    /// that point: before `AddSequence` publishes the sequence before it (`x_Publish`, which makes
    /// the database's first files and closes a full volume). A post that meets a closed pipe ends
    /// the run there, as SIGPIPE ends NCBI's process (`stop_at_closed_pipe`): the sequence before
    /// it is not written.
    fn post_extracted(&mut self, warn: Warn<'_>) -> Result<(), WriteDbError> {
        self.post_diagnostics(warn);
        stop_at_closed_pipe()
    }

    /// Hands the diagnostics that the writer posted since the last call to
    /// `warn`, the sink of the standard error stream, and flushes any writer stdout (`ib=...`).
    fn post_diagnostics(&mut self, warn: Warn<'_>) {
        if !self.output_db.has_posts() {
            return;
        }
        let diagnostics = self.output_db.take_diagnostics();
        if !diagnostics.is_empty() {
            warn(diagnostics.strip_suffix(b"\n").unwrap_or(&diagnostics));
        }
        self.flush_writer_stdout();
    }

    /// Writes `WriteDb::take_stdout()` (`WriteDB_Ncbi4naToBinary`'s `ib=...,n4sz=...` line on
    /// truncated `iupacna`/`ncbi4na` data) to real standard output (`cout` when `-logfile` is
    /// set, else `log`).
    fn flush_writer_stdout(&mut self) {
        let stdout = self.output_db.take_stdout();
        if !stdout.is_empty() {
            let sink: &mut dyn Write = match self.cout.as_deref_mut() {
                Some(cout) => cout,
                None => self.log,
            };
            let _ = sink.write_all(&stdout);
            let _ = sink.flush();
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1423-1475
    // `Close` publishes the sequence that was added last, and the
    // serializer posts the diagnostics of its title then: before the lines
    // that `x_EndBuild` writes to the log. `warn` gets them at that point, so
    // that the log and the messages keep makeblastdb's order when both
    // streams have one destination.
    //
    // A `Close` that threw leaves files open: they are removed open (their later writes go to
    // the removed files), and the writer's destructors run after the removal
    // (`WriteDb::destroy_after_failed_close`).
    //
    // LOSAT's refusals end the build here in two ways. One that the close raises (a LOSAT error,
    // `WriteDbError::is_losat_own`: the LMDB writers' destructors that makeblastdb does not
    // survive or that never end, `WriteDbError::CloseRefusal`; a version 5 database with a
    // GI-only sequence between sequences with other ids; a refusal of the last sequence, which
    // the close publishes). And the refusal of masks whose order NCBI takes from memory
    // addresses (`address_order`), when the build would otherwise succeed: after a close that
    // did not fail, in an `EndBuild` without `erase`. Either ends the build as an error of
    // NCBI's build ends it (`EndBuild` with `erase` true in `AddFasta`, build_db.cpp:1415-1417:
    // the log lines, the files removed), and removes every file of the build, those that
    // `ListFiles` leaves out too (`WriteDb::every_file`, as `erase_after_refusal`): a build that
    // LOSAT refuses leaves no file. The writers that a refused close left alive are destroyed
    // first, so that the files their destructors write are removed too. The other refusal
    // raised inside the build, `mask_data`'s column that is created too late, comes from
    // `SetMaskData` inside `AddFasta`. A build that ends with an error (`erase`, a failed close)
    // reports that error and drops the address-order refusal: NCBI's order never reaches a file
    // there.
    /// `EndBuild`: closes the database; with `erase`, or when closing fails,
    /// removes its files. `Ok(false)` when no volume was created. `warn`
    /// takes the diagnostics of the close. A refusal of LOSAT's that the close raises, or a
    /// pending one (`address_order`) after a close without `erase` that did not fail, is raised
    /// with every file of the build removed.
    pub fn end_build(&mut self, erase: bool, warn: Warn<'_>) -> Result<bool, WriteDbError> {
        stop_at_closed_pipe()?;
        let closed = self.output_db.close();
        self.post_diagnostics(warn);
        let address_order = self.address_order.take();
        let (close_error, refusal) = match closed {
            Err(error) if error.is_losat_own() => {
                let _ = self.output_db.destroy_after_failed_close();
                (None, Some(error))
            }
            Err(error) => (Some(error), None),
            Ok(()) => (None, address_order.filter(|_| !erase)),
        };
        let erase = erase || close_error.is_some();
        let vols = self.output_db.list_volumes();
        // `Remove` of a `CFile` is `CDirEntry::Remove` with `eRecursive`.
        let remove_files = |files: Vec<Vec<u8>>| {
            for file in &files {
                let _ = dir_entry::remove(&path_of_bytes(file));
            }
        };
        // A build that LOSAT refuses leaves no file of its own (`erase_after_refusal`), whatever
        // the log lines meet: they are removed before them, since a closed pipe ends the run at
        // a line of the log (`endl`, where SIGPIPE ends NCBI's process before its removals).
        if refusal.is_some() {
            remove_files(self.output_db.every_file());
        }
        endl(self.log)?;
        let mut success = true;
        if vols.is_empty() {
            let _ = write!(self.log, "No volumes were created.");
            endl(self.log)?;
            success = false;
        } else if erase {
            // NCBI's `EndBuild` removes the files of `ListFiles`.
            remove_files(self.output_db.list_files());
        }
        endl(self.log)?;
        if let Some(refusal) = refusal {
            return Err(refusal);
        }
        if close_error.is_some() {
            let _ = self.output_db.destroy_after_failed_close();
        }
        // `NCBI_RETHROW` of the close exception as a `CWriteDBException` of `eArgErr` with the
        // message of the close exception: an exception of the close becomes a creation error with
        // its message only (no report, `WriteDbError::close_message`).
        match close_error {
            Some(
                error @ (WriteDbError::Creation(_)
                | WriteDbError::Options(_)
                | WriteDbError::Database(_)
                | WriteDbError::Lmdb(_)
                | WriteDbError::Exception(_)),
            ) => Err(WriteDbError::creation(error.close_message())),
            // A creation error whose text is not UTF-8 and a failed allocation keep their kind.
            Some(error) => Err(error),
            None => Ok(success),
        }
    }
}

/// Refusal for an ASN.1 Bioseq whose nucleotide `Seq-data` is shorter than `Seq-inst.length`
/// (NCBI's `WriteDB_*ToBinary` reads past the buffer).
fn short_nucleotide_refusal(short: ShortNucleotideData, length: u32) -> WriteDbError {
    let ShortNucleotideData {
        coding,
        text,
        held,
        read,
    } = short;
    let count = |n: usize, unit: &str| match n {
        1 => format!("1 {unit}"),
        _ => format!("{n} {unit}s"),
    };
    let (held, read) = if text {
        (
            count(held, "letter"),
            format!("{} of their ncbi4na form", count(read, "byte")),
        )
    } else {
        (count(held, "byte"), count(read, "byte"))
    };
    WriteDbError::Unsupported(format!(
        "a sequence with {held} of {coding} data for a length of {length} (NCBI's makeblastdb \
         reads {read} there, past the data)"
    ))
}

#[cfg(test)]
#[path = "build_db_tests.rs"]
mod tests;
