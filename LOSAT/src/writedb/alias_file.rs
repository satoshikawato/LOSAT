//! NCBI's writer of alias files (`CWriteDB_CreateAliasFile` and `CWriteDB_CreateOidMaskDB`,
//! c++/src/objtools/blast/seqdb_writer/writedb.cpp), which `blastdb_aliastool` and
//! `makeprofiledb` call, and whose files the reader reads (`seqdb::alias`): the header and its
//! date, `TITLE`, `DBLIST`, the key of a list (`GILIST`, `SEQIDLIST`, `TAXIDLIST`) or of an OID
//! mask (`OIDLIST`, `OID_MASK_TYPE`), and the counts `NSEQ` and `LENGTH` that the reader finds
//! when it opens the new alias file. A write that fails is not reported, as NCBI's `ofstream`
//! does not report it: the reader's open of the new file then fails. NCBI's `ofstream` is in text
//! mode, so on Windows each line of the file ends in `\r\n` (`text_file`).

use std::fs::{File, OpenOptions};
use std::io::Write;

use super::dir_entry;
use super::time::LocalTime;
use crate::ncbi_app::files::LineEnds;
use crate::report::run_files::OpenFiles;
use crate::seqdb::alias::{path_base_name, WrittenAlias};
use crate::seqdb::oid_mask;
use crate::seqdb::{DbReadPaths, DbUse, SearchPath, SeqDb, SeqDbError, SeqType};
use crate::utils::os_bytes::{path_from_bytes, path_of_bytes};

/// The key of the list that an alias file names (`EAliasFileFilterType`): its text is also the
/// name in the error of a list that keeps no sequence. `None` is makeprofiledb's
/// (`eNoAliasFilterType`). blastdb_aliastool 2.17.0 has no `-process_as_tis` (`NCBI_TI` is not
/// defined), so `TILIST` is never written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FilterType {
    None,
    GiList,
    SeqIdList,
    TaxIdList,
}

impl FilterType {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:342-355
    /// `s_AliasFileFilterTypeToString`: the key of the list.
    fn key(self) -> &'static str {
        match self {
            FilterType::None => "",
            FilterType::GiList => "GILIST",
            FilterType::SeqIdList => "SEQIDLIST",
            FilterType::TaxIdList => "TAXIDLIST",
        }
    }
}

/// An alias file that was not made.
#[derive(Debug)]
pub(crate) enum AliasError {
    /// A `CSeqDBException` of the writer: its text, which the programs write after
    /// `BLAST Database error:` (a name in it as its bytes).
    SeqDb(Vec<u8>),
    /// The reader's error where NCBI's reader throws it out of the writer (the open of an OID
    /// mask database), or LOSAT's refusal of a database that NCBI's reader opens: the caller
    /// reports it as its other reader errors.
    Reader(SeqDbError),
    /// LOSAT's error: the clock cannot be read for the header's date.
    Clock,
}

/// The message of `AliasError::Clock`.
pub(crate) const CLOCK_ERROR: &str = "the clock cannot be read for the alias file's date";

/// `Created protein ` or `Created nucleotide `, the start of the log line.
fn molecule(seqtype: SeqType) -> &'static str {
    match seqtype {
        SeqType::Protein => "protein ",
        SeqType::Nucleotide => "nucleotide ",
    }
}

/// The extension of an alias file of `seqtype`.
fn alias_extension(seqtype: SeqType) -> &'static str {
    match seqtype {
        SeqType::Protein => ".pal",
        SeqType::Nucleotide => ".nal",
    }
}

/// The header of an alias file made at `now` (the current `CTime` in its default format).
pub(crate) fn header(now: &LocalTime) -> String {
    format!("#\n# Alias file created {}\n#\n", now.log_time())
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbifile.hpp:3917-3922
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:358-377
// `SplitPath` cuts after the last of `ALL_SEPARATORS`: `/` on Unix, `:`, `/` and `\` on Windows.
/// `CDirEntry::GetName` of `path`: what follows the last path separator of `path`.
pub(crate) fn dir_entry_name(path: &[u8]) -> &[u8] {
    let separator = |c: &u8| *c == b'/' || (cfg!(windows) && (*c == b'\\' || *c == b':'));
    path.iter()
        .rposition(separator)
        .map_or(path, |at| &path[at + 1..])
}

/// Whether a reader error is one that NCBI's reader throws too (a `CSeqDBException`:
/// `SeqDbError::is_seqdb_exception`, its own text or a failed integrity check; another exception
/// of NCBI's; or one whose report LOSAT refuses: `SeqDbError::ncbi_throws`): the writer's catch of
/// any exception then takes it for a database that does not open. LOSAT's other refusals go to the
/// caller.
fn ncbi_error(error: &SeqDbError) -> bool {
    error.is_seqdb_exception() || error.ncbi_exception().is_some() || error.ncbi_throws()
}

/// `NSEQ` and `LENGTH` of the database `name` as NCBI's reader opens it (`CSeqDB` of the name
/// and type: `GetTotals` of `eFilteredAll`, `GetNumSeqs` and `GetTotalLength`). `Ok(None)` is
/// NCBI's failure to open it. The lines of the open go to `cerr` ([`SeqDb::open_in_cerr`]).
fn totals(
    name: &[u8],
    seqtype: SeqType,
    path: &SearchPath,
    cerr: &mut Vec<Vec<u8>>,
) -> Result<Option<(i32, u64)>, AliasError> {
    match SeqDb::open_in_cerr(name, seqtype, path, cerr) {
        Ok(db) => Ok(Some((db.ncbi_num_seqs(), db.total_length()))),
        Err(error) if ncbi_error(&error) => Ok(None),
        Err(error) => Err(AliasError::Reader(error)),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:378-393
// Each name of `DBLIST` is in double quotes and followed by a space: the reader splits the value
// as it splits a database name (`SeqDB_SplitQuoted`), so a name with a space stays one name.
/// The lines of the alias file of `databases` after its header ([`create_alias_file`]): `title`
/// (none when empty), the names quoted, and the list `list_file` under the key of `filter` (none
/// when empty).
fn alias_body(databases: &[&[u8]], title: &[u8], list_file: &[u8], filter: FilterType) -> Vec<u8> {
    let mut text = Vec::new();
    if !title.is_empty() {
        text.extend_from_slice(&[b"TITLE ".as_slice(), title, b"\n"].concat());
    }
    text.extend_from_slice(b"DBLIST ");
    for name in databases {
        text.extend_from_slice(&[b"\"".as_slice(), name, b"\" "].concat());
    }
    text.push(b'\n');
    if !list_file.is_empty() {
        text.extend_from_slice(&[filter.key().as_bytes(), b" ", list_file, b"\n"].concat());
    }
    text
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:374
/// The bytes that NCBI's `ofstream` of an alias file, in text mode, writes to the file for
/// `text` on LOSAT's platform (`LineEnds::text_file_bytes`).
fn text_file(text: &[u8]) -> std::borrow::Cow<'_, [u8]> {
    LineEnds::HOST.text_file_bytes(text)
}

/// The alias file `<file_name>.pal` (or `.nal`) of `seqtype`, as its bytes.
fn alias_file_name(file_name: &[u8], seqtype: SeqType) -> Vec<u8> {
    [file_name, alias_extension(seqtype).as_bytes()].concat()
}

// No NCBI counterpart: the `-logfile` check (`report::log_inputs`, line WQA D26) counts the files
// of the run's reading of the new alias file before the run writes it. The header is left out:
// its lines are comments, which the reader skips.
/// The files that [`create_alias_file`] of `databases` with the list `list_file` under the key
/// of `filter` and `title` reads for a run of `db_use` when it opens the alias file `file_name`
/// that it has written ([`SeqDb::read_paths_written`]): the reader on the search path `path`
/// finds the new file, and its databases from its folder, as it finds them once the file is
/// there. `databases` is `None` where they are not known (a list that the run reads once): the
/// files are then those of the new file and of its list, without its databases.
#[allow(clippy::too_many_arguments)]
pub(crate) fn read_paths(
    file_name: &[u8],
    databases: Option<&[&[u8]]>,
    seqtype: SeqType,
    list_file: &[u8],
    filter: FilterType,
    title: &[u8],
    path: &SearchPath,
    db_use: DbUse,
) -> DbReadPaths {
    let body = alias_body(databases.unwrap_or_default(), title, list_file, filter);
    let alias = alias_file_name(file_name, seqtype);
    let written = WrittenAlias::new(&alias, &body, databases.is_none(), path);
    SeqDb::read_paths_written(file_name, seqtype, path, db_use, written.as_ref())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:358-414
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:284-328
// The file is written before the reader opens it by `file_name` (a name with a space is several
// databases to the reader, which then fails), and it is removed when that fails or finds no
// sequence. `CDirEntry::Remove` reports nothing.
/// `CWriteDB_CreateAliasFile` of the databases `databases`: the alias file `<file_name>.pal` (or
/// `.nal`) with `title` (none when empty), the names quoted, the list `list_file` under the key of
/// `filter` (none when empty), then its counts; `Ok` is the log line (`LOG_POST`). The reader
/// opens the new file on the search path `path`; the lines its open writes go to `cerr`, also
/// before an error. The names, the list and the title are their bytes (NCBI's `std::string`).
/// A write of the file that fails (NCBI's `ofstream` drops it) is noted in the run's files
/// `files` (`OpenFiles::note_write`), whose end reports it.
pub(crate) fn create_alias_file(
    file_name: &[u8],
    databases: &[&[u8]],
    seqtype: SeqType,
    list_file: &[u8],
    title: &[u8],
    filter: FilterType,
    path: &SearchPath,
    cerr: &mut Vec<Vec<u8>>,
    files: &OpenFiles,
) -> Result<Vec<u8>, AliasError> {
    let now = LocalTime::now().ok_or(AliasError::Clock)?;
    let fname = path_from_bytes(alias_file_name(file_name, seqtype));
    let mut text = header(&now).into_bytes();
    text.extend_from_slice(&alias_body(databases, title, list_file, filter));
    let _ = files.note_write(std::fs::write(&fname, text_file(&text)));
    let counts = totals(file_name, seqtype, path, cerr).inspect_err(|_| {
        dir_entry::remove(&fname);
    })?;
    let Some((num_seqs, length)) = counts else {
        dir_entry::remove(&fname);
        return Err(AliasError::SeqDb(
            b"BLASTDB alias file creation failed.  Some referenced files may be missing".to_vec(),
        ));
    };
    if num_seqs == 0 {
        dir_entry::remove(&fname);
        return Err(AliasError::SeqDb(
            format!("No seqs in {} were found in BLAST database", filter.key()).into_bytes(),
        ));
    }
    let appended = OpenOptions::new()
        .append(true)
        .open(&fname)
        .and_then(|mut file| {
            let counts = format!("NSEQ {num_seqs}\nLENGTH {length}\n");
            file.write_all(&text_file(counts.as_bytes()))
        });
    let _ = files.note_write(appended);
    Ok([
        b"Created ".as_slice(),
        molecule(seqtype).as_bytes(),
        b"BLAST (alias) database ",
        file_name,
        format!(" with {num_seqs} sequences").as_bytes(),
    ]
    .concat())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:420-429
/// `s_GetNumOfDigits`: the digits of `n`, at least 2 (the volume numbers' width).
fn num_digits(n: usize) -> usize {
    n.to_string().len().max(2)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:432-474
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:257-271
// The vector of names starts with `num_volumes` empty names, to which the volumes are added
// (`push_back`), so `DBLIST` begins with one space for each. The volumes' names are not
// quoted. The counts are those of the names joined by spaces (one after each name), and are 0
// when they do not open; the log names that joined text.
/// `CWriteDB_CreateAliasFile` of `num_volumes` volumes `<file_name>.NN`: each must be found on
/// the search path `path` (NCBI's error names the first that is not), then the alias file
/// `<file_name>.pal` (or `.nal`) of their names, its title and counts; `Ok` is the log line. The
/// lines of the counts' open go to `cerr`. A failed write of the file is noted in `files`
/// (`create_alias_file`).
pub(crate) fn create_volumes_alias_file(
    file_name: &[u8],
    num_volumes: u32,
    seqtype: SeqType,
    title: &[u8],
    path: &SearchPath,
    cerr: &mut Vec<Vec<u8>>,
    files: &OpenFiles,
) -> Result<Vec<u8>, AliasError> {
    let (volume_names, all_found) = found_volumes(file_name, num_volumes, seqtype, path, None);
    if !all_found {
        let vol_name = volume_names.last().map(Vec::as_slice).unwrap_or_default();
        return Err(AliasError::SeqDb(
            [
                b"Failed to find ".as_slice(),
                molecule(seqtype).as_bytes(),
                vol_name,
                b" BLAST database",
            ]
            .concat(),
        ));
    }
    let concatenated = joined_volumes(&volume_names);
    let (num_seqs, length) = totals(&concatenated, seqtype, path, cerr)?.unwrap_or((0, 0));
    let now = LocalTime::now().ok_or(AliasError::Clock)?;
    let mut text = header(&now).into_bytes();
    if !title.is_empty() {
        text.extend_from_slice(&[b"TITLE ".as_slice(), title, b"\n"].concat());
    }
    text.extend_from_slice(b"DBLIST ");
    text.extend_from_slice(" ".repeat(num_volumes as usize).as_bytes());
    for name in &volume_names {
        text.extend_from_slice(dir_entry_name(name));
        text.push(b' ');
    }
    text.push(b'\n');
    text.extend_from_slice(format!("NSEQ {num_seqs}\nLENGTH {length}\n").as_bytes());
    let fname = path_from_bytes([file_name, alias_extension(seqtype).as_bytes()].concat());
    let _ = files.note_write(std::fs::write(fname, text_file(&text)));
    Ok([
        b"Created ".as_slice(),
        molecule(seqtype).as_bytes(),
        b"BLAST (alias) database ",
        &concatenated,
        format!(" with {num_seqs} sequences").as_bytes(),
    ]
    .concat())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:432-450
// NCBI makes the `num_volumes` empty names first (out of memory for a count of about 2^31);
// LOSAT gives the result NCBI gives with the memory for them, holding the names found.
/// The volumes `<file_name>.NN` of `num_volumes` ([`create_volumes_alias_file`]) up to the first
/// that the search path `path` does not find (the last name then), and whether all are found;
/// each path that the lookups check goes into `record`.
fn found_volumes(
    file_name: &[u8],
    num_volumes: u32,
    seqtype: SeqType,
    path: &SearchPath,
    mut record: Option<&mut Vec<Vec<u8>>>,
) -> (Vec<Vec<u8>>, bool) {
    let width = num_digits(num_volumes as usize);
    let mut volume_names = Vec::new();
    for i in 0..num_volumes {
        let vol_name = [file_name, format!(".{i:0width$}").as_bytes()].concat();
        let found = match record.as_deref_mut() {
            Some(record) => path.resolve_db_recording(&vol_name, seqtype, record),
            None => path.resolve_db(&vol_name, seqtype),
        }
        .is_some();
        volume_names.push(vol_name);
        if !found {
            return (volume_names, false);
        }
    }
    (volume_names, true)
}

/// The names of `volume_names` joined, each followed by a space: the name that
/// [`create_volumes_alias_file`] opens for the counts.
fn joined_volumes(volume_names: &[Vec<u8>]) -> Vec<u8> {
    let mut concatenated = Vec::new();
    for name in volume_names {
        concatenated.extend_from_slice(name);
        concatenated.push(b' ');
    }
    concatenated
}

// No NCBI counterpart: the `-logfile` check (`report::log_inputs`, line WQA D26) counts the files
// that [`create_volumes_alias_file`] reads: the lookups of its volumes up to the first that is
// not found, then, when all are found, their reading as one database (it then writes the alias
// file, which it does not read).
/// The files that [`create_volumes_alias_file`] of `num_volumes` volumes of `file_name` reads for
/// a run of `db_use` on the search path `path`.
pub(crate) fn volumes_read_paths(
    file_name: &[u8],
    num_volumes: u32,
    seqtype: SeqType,
    path: &SearchPath,
    db_use: DbUse,
) -> Vec<Vec<u8>> {
    let mut files = Vec::new();
    let (volume_names, all_found) =
        found_volumes(file_name, num_volumes, seqtype, path, Some(&mut files));
    if all_found {
        let joined = joined_volumes(&volume_names);
        files.append(&mut SeqDb::read_paths(&joined, seqtype, path, db_use).files);
    }
    files
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:548-624
// NCBI's errors are `CSeqDBException`s: the input that does not open (any exception), the volume
// without its mask file (after `TITLE` is written, and the earlier volumes' files). The open of the
// new database is not caught: its errors are the reader's. Each line ends with `endl`. The
// `DBLIST` of several volumes names `<output_db>.NN` as given, which the reader resolves.
/// `CWriteDB_CreateOidMaskDB`: the alias file `<output_db>.pal` (or `.nal`) of the volumes of
/// `input_db` with the OID masks of `mask` (`OID_MASK_TYPE`; with its exclude-model bit, each
/// volume's mask file under `OIDLIST`), one alias file `<output_db>.NN.pal` for each volume when
/// there are several, then the counts of the new database. The lines of both opens go to `cerr`.
/// A file that is not made or written (NCBI's `ofstream` drops the failure) is noted in `files`
/// (`create_alias_file`).
pub(crate) fn create_oid_mask_db(
    input_db: &[u8],
    output_db: &[u8],
    seqtype: SeqType,
    mask: i32,
    title: &[u8],
    path: &SearchPath,
    cerr: &mut Vec<Vec<u8>>,
    files: &OpenFiles,
) -> Result<(), AliasError> {
    match SeqDb::open_in_cerr(input_db, seqtype, path, cerr) {
        Ok(_) => {}
        Err(error) if ncbi_error(&error) => {
            return Err(AliasError::SeqDb(b"Invalid input db".to_vec()))
        }
        Err(error) => return Err(AliasError::Reader(error)),
    }
    let (vols, _) =
        SeqDb::volume_and_alias_paths(input_db, seqtype, path).map_err(AliasError::Reader)?;
    if vols.is_empty() {
        return Err(AliasError::SeqDb(
            [b"no vol found for ".as_slice(), input_db].concat(),
        ));
    }
    let masks = oid_mask_files(&vols, output_db, seqtype, mask, title);
    let create = |name: &[u8]| files.note_write(File::create(path_from_bytes(name))).ok();
    let write = |file: &mut Option<File>, text: &[u8]| {
        if let Some(file) = file {
            let _ = files.note_write(file.write_all(&text_file(text)));
        }
    };
    let mut ofs = create(&alias_file_name(output_db, seqtype));
    write(&mut ofs, &masks.main);
    for (name, lines) in &masks.volumes {
        let mut ovs = create(name);
        write(&mut ovs, lines);
    }
    if let Some(vol) = masks.missing_mask {
        return Err(AliasError::SeqDb(
            [b"Exclude oid mask file not found for ".as_slice(), &vol].concat(),
        ));
    }
    let db = SeqDb::open_in_cerr(output_db, seqtype, path, cerr).map_err(AliasError::Reader)?;
    write(
        &mut ofs,
        format!(
            "NSEQ {}\nLENGTH {}\n",
            db.ncbi_num_seqs(),
            db.total_length()
        )
        .as_bytes(),
    );
    Ok(())
}

/// What [`create_oid_mask_db`] writes before it opens the new database ([`oid_mask_files`]).
struct OidMaskFiles {
    /// The lines of the alias file `<output_db>.pal` (or `.nal`) before its counts.
    main: Vec<u8>,
    /// The alias file `<output_db>.NN.pal` of each volume and its lines, when there are several.
    volumes: Vec<(Vec<u8>, Vec<u8>)>,
    /// The exclude-model mask files that the run checks, in order.
    masks: Vec<Vec<u8>>,
    /// The volume whose mask file is not there: the run stops after it has written the files
    /// of the volumes before it (and the main file's title).
    missing_mask: Option<Vec<u8>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:570-616
// The main file gets `TITLE`, then the lines of the one volume, or, after the files of the
// volumes, a `DBLIST` of `<output_db>.NN`. A volume's lines are written once its mask file is
// found.
/// The files of [`create_oid_mask_db`] of the volumes `vols` of the input database, for the run
/// that writes them and for the `-logfile` check that reads them before they are there
/// ([`oid_mask_read_paths`]).
fn oid_mask_files(
    vols: &[Vec<u8>],
    output_db: &[u8],
    seqtype: SeqType,
    mask: i32,
    title: &[u8],
) -> OidMaskFiles {
    let ext = alias_extension(seqtype);
    let width = num_digits(vols.len());
    let mut files = OidMaskFiles {
        main: [b"TITLE ".as_slice(), title, b"\n"].concat(),
        volumes: Vec::new(),
        masks: Vec::new(),
        missing_mask: None,
    };
    for (i, vol) in vols.iter().enumerate() {
        let mut lines = [b"DBLIST ".as_slice(), path_base_name(vol), b"\nOIDLIST "].concat();
        // NCBI tests the exclude-model bit of the mask as an `int`: a negative value has the bit.
        if (mask as u64) & oid_mask::EXCLUDE_MODEL != 0 {
            let full_path = [
                vol.as_slice(),
                b".",
                oid_mask::exclude_model_extension(seqtype == SeqType::Protein).as_bytes(),
            ]
            .concat();
            files.masks.push(full_path.clone());
            // `CFile::Exists`: a regular file, also through a link.
            if !path_of_bytes(&full_path).is_file() {
                files.missing_mask = Some(vol.clone());
                return files;
            }
            lines.extend_from_slice(dir_entry_name(&full_path));
        }
        lines.extend_from_slice(format!("\nOID_MASK_TYPE {mask}\n").as_bytes());
        if vols.len() > 1 {
            let name = [output_db, format!(".{i:0width$}{ext}").as_bytes()].concat();
            files.volumes.push((name, lines));
        } else {
            files.main.extend_from_slice(&lines);
        }
    }
    if vols.len() > 1 {
        let mut dblist = b"DBLIST".to_vec();
        for i in 0..vols.len() {
            dblist.push(b' ');
            dblist.extend_from_slice(output_db);
            dblist.extend_from_slice(format!(".{i:0width$}").as_bytes());
        }
        dblist.push(b'\n');
        files.main.extend_from_slice(&dblist);
    }
    files
}

// No NCBI counterpart: the `-logfile` check (`report::log_inputs`, line WQA D26) counts the files
// that [`create_oid_mask_db`] reads: those of the input database, the mask files it checks, and
// the reading of the new database, whose alias files it has written then
// ([`WrittenAlias::of_files`]).
/// The files that [`create_oid_mask_db`] of `input_db`, `output_db`, `mask` and `title` reads
/// for a run of `db_use` on the search path `path`.
pub(crate) fn oid_mask_read_paths(
    input_db: &[u8],
    output_db: &[u8],
    seqtype: SeqType,
    mask: i32,
    title: &[u8],
    path: &SearchPath,
    db_use: DbUse,
) -> Vec<Vec<u8>> {
    let input = SeqDb::read_paths(input_db, seqtype, path, db_use);
    let mut read = input.files;
    if input.error.is_some() {
        return read;
    }
    let vols = match SeqDb::volume_and_alias_paths(input_db, seqtype, path) {
        Ok((vols, _)) if !vols.is_empty() => vols,
        _ => return read,
    };
    let files = oid_mask_files(&vols, output_db, seqtype, mask, title);
    read.extend(files.masks.iter().cloned());
    if files.missing_mask.is_some() {
        return read;
    }
    let main_name = alias_file_name(output_db, seqtype);
    let mut written = vec![(main_name.as_slice(), files.main.as_slice())];
    written.extend(
        files
            .volumes
            .iter()
            .map(|(name, lines)| (name.as_slice(), lines.as_slice())),
    );
    let written = WrittenAlias::of_files(&written, path);
    let opened = SeqDb::read_paths_written(output_db, seqtype, path, db_use, written.as_ref());
    read.extend(opened.files);
    read
}

#[cfg(test)]
#[path = "alias_file_tests.rs"]
mod tests;
