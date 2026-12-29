//! `losat blastdbcmd`: NCBI BLAST+ 2.17.0 blastdbcmd, of which LOSAT serves `-info` (the
//! information of a database: `-db`, `-dbtype`, `-exact_length`, `-out`, `-logfile`), the
//! retrieval of sequences (`retrieve`: `-entry all`, `-entry`, `-entry_batch`, `-ipg`,
//! `-ipg_batch`, `-taxids`, `-taxidlist`, every `-outfmt` but the ASN.1 texts, `-range`,
//! `-strand`, `-line_length`, `-ctrl_a`, `-target_only`, `-get_dups`, `-long_seqids`), the
//! taxids of a database (`taxonomy`: `-tax_info`), its metadata (`metadata`: `-metadata`,
//! `-metadata_output_prefix`), the databases of a directory (`list`: `-list`,
//! `-list_outfmt`, `-recursive`, `-remove_redundant_dbs`), `-show_blastdb_search_path`, `-h`,
//! `-help` and `-version`. Its command line is NCBI's (`args`, NCBI's argument reader): `main`
//! hands it the words after `blastdbcmd`. The masks of `makeblastdb -mask_data`
//! are read (`-info`, `-mask_sequence_with`, `%m`). A `-db` of several names is read as NCBI's
//! reader reads it, as one database (`SeqDb::open_in`).

mod args;
mod bioseq;
mod fasta;
mod format;
mod letters;
mod list;
mod metadata;
mod range;
mod retrieve;
mod taxonomy;

pub(crate) use list::list_outfmt_opens;
pub(crate) use retrieve::{
    bare_number_misses_gis, entry_batch_lookups, entry_lookups, EntryLookups, OutputReads,
};

use std::ffi::OsString;
use std::io::{Read, Write};

use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::ncbi_app::args::Args;
use crate::ncbi_app::files::Cin;
use crate::ncbi_app::{database_error, Diag, Tool};
use crate::ncbi_str::{int_with_commas, with_commas};
use crate::report::ostream::CutBuffer;
use crate::seqdb::{SearchPath, SeqDb, SeqDbError, SeqType, TaxidList};

/// The name in LOSAT's refusals.
const PROGRAM: &str = "BLASTDBCMD";

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:907-909
/// The text of `blastdbcmd -help` (NCBI 2.17.0's, `CArgDescriptions::PrintUsage` of the
/// descriptions of `CBlastDBCmdApp::Init`). Its part before `OPTIONAL ARGUMENTS` is the usage
/// that `-h` and the argument errors print.
const HELP: &str = include_str!("help.txt");

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1175-1177
/// blastdbcmd as NCBI's application runs it (`ncbi_app`): its `-version` states LOSAT's version
/// where NCBI's states BLAST+'s (`CBlastDBCmdApp` sets `CBlastVersion`), its diagnostics carry the
/// prefix `[blastdbcmd]`.
pub(crate) static TOOL: Tool = Tool {
    program: "blastdbcmd",
    refusal_name: PROGRAM,
    help: HELP,
    post_prefix: Some("blastdbcmd"),
    ncbi_version: crate::wording::NCBI_VERSION,
    components: &[],
    help_full: None,
    short_description: None,
    dry_run: None,
    closed_pipe_ends_run: true,
};

/// Runs `blastdbcmd` with `words` (the command line after `losat blastdbcmd`), after its
/// application start `start`, on the process's standard streams; the exit status.
pub fn run(
    words: &[OsString],
    start: &crate::blastinput::ncbi_environment::ApplicationStart,
) -> i32 {
    crate::ncbi_app::run(&TOOL, words, start, run_body)
}

/// The run of one command line with `input` as its standard input (a batch file `-`), its
/// output on `out` and its errors on `err`; the exit status (NCBI's application around
/// blastdbcmd's `Run`: `ncbi_app::run_with`).
pub(crate) fn run_with(
    words: &[OsString],
    input: &mut dyn Read,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    crate::ncbi_app::run_with(&TOOL, words, input, out, err, run_body)
}

/// `run_with` of LOSAT Web's run (`ncbi_app::run_in`; line WPUB item S14, 2026-12-21): the files
/// that the run writes (`-out FILE`, `-logfile FILE`) go to `files`, and `-xmlhelp` prints NCBI's
/// XML, as on the command line.
pub(crate) fn run_in(
    words: &[OsString],
    files: &crate::report::run_files::RunFiles,
    input: &mut dyn Read,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    crate::ncbi_app::run_in(&TOOL, words, files, (input, out, err), run_body)
}

/// The checks of a blastdbcmd run up to its opening of `-out`, which comes before the database and
/// every other input (LOSAT Web's validation of the words, `web_adapter::check_blastdbcmd`):
/// `run_in` with the body `check_body`. The standard input is empty; the exit status, with the
/// standard error on `err` and the file of `-logfile` to `files`.
pub(crate) fn check_in(
    words: &[OsString],
    files: &crate::report::run_files::RunFiles,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    crate::ncbi_app::run_in(
        &TOOL,
        words,
        files,
        (&mut std::io::empty(), out, err),
        check_body,
    )
}

/// `run_body` up to where `-out` is opened, by its device (`Args::output_device`: the opening of
/// every mode, `Args::output_file` is its stream): NCBI's error of a file that does not open, or
/// LOSAT Web's refusal of an output that it does not write.
fn check_body(
    args: &Args,
    _settings: &ApplicationSettings,
    _stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    match args.output_device("out", out) {
        Ok(crate::ncbi_app::files::OutputDevice::Refused(reason)) => {
            diag.refuse(&output_refusal(&reason))
        }
        Ok(_) => 0,
        Err(error) => {
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:177-180
            diag.post_arg_error(error.message());
            1
        }
    }
}

// No NCBI counterpart: LOSAT Web refuses a `-logfile` or `-out` that names a missing input of the
// run, which the command line makes and then reads (line WQA D19).
/// Which of the files that a `blastdbcmd` run with `words` makes it reads (`-entry_batch`,
/// `-ipg_batch`, `-taxidlist`, the files of the database, a database that `-list` finds, the
/// taxonomy files that it looks for along its search path: `taxdb.bti` and the `taxdb.btd` beside
/// it where it prints taxonomy names, `taxonomy4blast.sqlite3` for `-taxids`/`-taxidlist`):
/// `(for_logfile, for_out)` (`log_inputs::outputs_read_back`; `-out` is opened first).
pub(crate) fn read_files<S: AsRef<std::ffi::OsStr> + Clone>(
    words: &[S],
) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::report::log_inputs::outputs_read_back(TOOL.program, words)
}

/// blastdbcmd's `Run` (`CBlastDBCmdApp::Run`) on the arguments that NCBI's reader read.
///
/// LOSAT's refusals come where NCBI would start the work they stand for, and before anything is
/// written: the program's other uses after the arguments are read, the database where it is
/// opened (after `-out` is opened, as NCBI's `Run` opens it first).
fn run_body(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1179-1180
    // `-metadata` (when no mode before it in NCBI's `Run` is given) writes through its own model
    // of NCBI's serializer and stream (`metadata::metadata`); every other mode through NCBI's
    // stream of `-out` (`files::OutputFile`).
    let metadata_mode = args.given("metadata")
        && !["show_blastdb_search_path", "list", "info"]
            .into_iter()
            .any(|mode| args.given(mode));
    let arg_error = |diag: &mut Diag, error: crate::ncbi_app::args::ArgException| {
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:177-180
        diag.post_arg_error(error.message());
        1
    };
    if metadata_mode {
        let device = match args.output_device("out", out) {
            Ok(device) => device,
            Err(error) => return arg_error(diag, error),
        };
        if let crate::ncbi_app::files::OutputDevice::Refused(reason) = &device {
            return diag.refuse(&output_refusal(reason));
        }
        let path = SearchPath::from_environment(settings.blastdb.as_deref());
        let dbtype = args.value("dbtype").unwrap_or("guess");
        let name = match args.as_bytes("db") {
            Ok(name) => name,
            Err(error) => return arg_error(diag, error),
        };
        let Opened { db, date, .. } = match open(&name, dbtype, &path, diag, &|_| Ok(())) {
            Ok(opened) => opened,
            Err(status) => return status,
        };
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1739-1745
        // The metadata of a version 5 database read its OID list (`GetDBMetaData`'s
        // `GetDBTaxIds`): a database whose constructor did not build it builds it here; a version
        // 4 database's metadata read no list (probes O4-20 and O4-21, rows `-metadata` of lazy
        // v5 and v4 aliases).
        if db.is_version5() {
            if let Err(error) = db.build_oid_list() {
                return database_error(diag, error);
            }
            write_alias_cerr(&db, diag);
        }
        return metadata::metadata(&db, &date, &name, args, &path, diag, device);
    }
    let mut out_file = match args.output_file("out", out) {
        Ok(out) => out,
        Err(error) => return arg_error(diag, error),
    };
    // LOSAT Web's refusal of an output that it does not write (`OpenFiles::create`), as soon as
    // `-out` is opened, before the database (windowmasker's and makeprofiledb's place and words).
    if let Some(reason) = out_file.refusal() {
        return diag.refuse(&output_refusal(reason));
    }
    // NCBI's `ostream` of `-out` (`files::OutputFile`): a failed write drops the later ones, and
    // a closed pipe ends the program where SIGPIPE ends NCBI's; the texts on standard error come
    // after NCBI's writes of it (`Diag`).
    let out = &mut out_file;
    let path = SearchPath::from_environment(settings.blastdb.as_deref());
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1181-1184
    if args.given("show_blastdb_search_path") {
        // The path's insertion, then `NcbiEndl`.
        let mut text = CutBuffer::default();
        text.insertion(path.as_bytes());
        text.endl();
        let _ = text.write_to(out);
        return 0;
    }
    if args.given("list") {
        return list::list(args, &path, diag, out);
    }
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:524-530
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:360-370
    // The database's name is the bytes of NCBI's `std::string` (its default `nr`), read where
    // NCBI's `x_InitBlastDB` reads it: an option that excludes `-db` (`-recursive`,
    // `-remove_redundant_dbs`, `-list_outfmt` without `-list`) is then NCBI's
    // `eExcludedValue`.
    let db_name = |diag: &mut Diag| args.as_bytes("db").map_err(|error| arg_error(diag, error));
    let dbtype = args.value("dbtype").unwrap_or("guess");
    let selected = ["info", "metadata", "tax_info"]
        .into_iter()
        .any(|selector| args.given(selector));
    if !selected && (args.given("taxids") || args.given("taxidlist")) {
        // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:358-369
        // With `-target_only` the list's errors are those of the open, inside NCBI's guess
        // of the type: a protein database the list fails on is then looked for as a
        // nucleotide one (probe J111 of line BDC: `No alias or index file found for
        // nucleotide database [db/p4]`).
        let tax_ids = match taxonomy::tax_id_list(args, &path, diag, stdin) {
            Ok(tax_ids) => tax_ids,
            Err(taxonomy::Ended(status)) => return status,
        };
        let name = match db_name(diag) {
            Ok(name) => name,
            Err(status) => return status,
        };
        let target_only = args.given("target_only");
        let list = TaxidList::Positive(tax_ids.clone());
        let restrict = |db: &mut SeqDb| -> Result<(), SeqDbError> {
            if target_only {
                db.restrict_taxids(&list)?;
            }
            Ok(())
        };
        let db = match open(&name, dbtype, &path, diag, &restrict) {
            Ok(opened) => opened.db,
            Err(status) => return status,
        };
        let dbtype_protein = dbtype == "prot";
        return retrieve::process(&db, args, diag, stdin, out, Some(&tax_ids), dbtype_protein);
    }
    let name = match db_name(diag) {
        Ok(name) => name,
        Err(status) => return status,
    };
    let Opened { db, volumes, date } = match open(&name, dbtype, &path, diag, &|_| Ok(())) {
        Ok(opened) => opened,
        Err(status) => return status,
    };
    if !args.given("info") {
        if args.given("tax_info") {
            return taxonomy::tax_info(&db, args, diag, out);
        }
        let protein = db.seqtype() == SeqType::Protein;
        return retrieve::process(&db, args, diag, stdin, out, None, protein);
    }
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:533-558
    // The longest length is printed after the title, but NCBI's open read it
    // (seqdbfile.cpp:206): one past the mapping of an index file is refused before the
    // first line, as the open of a database that needs it is.
    let totals = if args.given("exact_length") {
        db.exact_totals()
    } else {
        db.max_length()
            .map(|longest| (db.printed_total_length(), longest))
    };
    let totals = match totals {
        Ok(totals) => totals,
        Err(error) => return database_error(diag, error),
    };
    let mut text = CutBuffer::default();
    write_info_head(&mut text, &db, &date, totals);
    let masks = db
        .mask_algorithms()
        .and_then(|algorithms| algorithms.descriptions());
    let tail = match &masks {
        Ok(masks) => {
            text.insertion(masks.as_bytes());
            write_info_volumes(&mut text, &volumes);
            None
        }
        Err(error) => Some(error),
    };
    // NCBI's stream ignores a failed write (no exception is enabled on it), so does this.
    // The lines before a bad mask column are written when the error is NCBI's own; its text
    // comes after NCBI's writes of them (`Diag`), and a closed pipe ends the program there.
    if tail.is_none_or(|error| error.ncbi_message().is_some()) && text.write_to(out).is_err() {
        return 0;
    }
    match masks {
        Ok(_) => 0,
        Err(error) => database_error(diag, error),
    }
}

/// LOSAT's refusal of a database (`algorithm::common::database::refusal`).
fn refusal(reason: &str) -> String {
    crate::algorithm::common::database::refusal(reason, PROGRAM).to_string()
}

/// LOSAT's refusal of the database `name` whose date NCBI does not read for `reason`: NCBI's
/// exception names its source files (PD-LOSAT-BLASTDBCMD-DEVIATIONS, Scope).
fn date_refusal(name: &[u8], reason: &str) -> String {
    refusal(&format!(
        "{}: NCBI does not read the date of the database ({reason}) and ends with an exception \
         that names its source files (exit status 255)",
        String::from_utf8_lossy(name)
    ))
}

/// LOSAT's refusal of a `-out` that LOSAT Web does not write (`OutputFile::Refused`), in the words
/// of the other programs' refusal of it (`seqmasks_io::run::unsupported`), not a database's.
fn output_refusal(reason: &str) -> String {
    crate::seqmasks_io::run::unsupported(reason, PROGRAM)
}

/// The database of a run, as [`open`] opens it.
struct Opened {
    db: SeqDb,
    /// The list of its volumes for `-info`.
    volumes: Vec<Vec<u8>>,
    /// Its date (`SeqDb::date`).
    date: Vec<u8>,
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1289
/// Opens the database `name` ([`open_database`]) and writes the lines of its opening
/// ([`write_alias_cerr`]); the exit status where the run ends there.
///
/// NCBI asks the date of the database after every request that did not fail (`x_AddCmdOptions`),
/// so where its volumes' dates differ and one does not read, such a run ends with the exception,
/// after what it wrote. LOSAT refuses such a database here, before any output, for every option (probes
/// N525-N548 of line BDC).
fn open(
    name: &[u8],
    dbtype: &str,
    path: &SearchPath,
    diag: &mut Diag,
    prepare: &dyn Fn(&mut SeqDb) -> Result<(), SeqDbError>,
) -> Result<Opened, i32> {
    let (db, volumes) =
        open_database(name, dbtype, path, prepare).map_err(|error| database_error(diag, error))?;
    write_alias_cerr(&db, diag);
    let date = db.date().map(<[u8]>::to_vec).map_err(|exception| {
        let reason = crate::wording::quoted_ncbi_message(exception.get_msg());
        diag.refuse(&date_refusal(name, &reason))
    })?;
    Ok(Opened { db, volumes, date })
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:110-153
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:524-531
/// Opens the database `name` (the `-db` value as given, one name or several: blastdbcmd does not
/// trim it) of the type `dbtype` (`prot`, `nucl`, or `guess`: protein first, then nucleotide),
/// with the list of its volumes for `-info`, and `prepare`s it (the taxid list of `-target_only`, which NCBI's
/// constructor applies). `guess` is NCBI's guess of the type (`SeqDb::open_guessing`).
fn open_database(
    name: &[u8],
    dbtype: &str,
    path: &SearchPath,
    prepare: &dyn Fn(&mut SeqDb) -> Result<(), SeqDbError>,
) -> Result<(SeqDb, Vec<Vec<u8>>), SeqDbError> {
    let types: &[SeqType] = match dbtype {
        "prot" => &[SeqType::Protein],
        "nucl" => &[SeqType::Nucleotide],
        _ => &[SeqType::Protein, SeqType::Nucleotide],
    };
    SeqDb::open_guessing(types, |seqtype| {
        // The alias files' counts fail where NCBI's constructor reaches them, which the list of
        // `-target_only` moves (`SeqDb::check_alias_values`).
        let mut db = SeqDb::open_search_in(name, seqtype, path)?;
        let volumes = SeqDb::info_volumes(name, seqtype, path)?;
        prepare(&mut db)?;
        db.check_alias_values()?;
        Ok((db, volumes))
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
// The build of NCBI's OID list writes these lines to its standard error stream: in the constructor where the
// alias files make it scan the totals, else at the list's first use (an entry's lookup, the
// walk of `-entry all`; `-info` none), before the retrieval's posts (probe O4 of line RG-F3:
// `-entry X` writes the line before `Entry not found`).
/// Writes the lines that NCBI's build of `db`'s OID list has inserted into `cerr` by now and that
/// were not written yet (`SeqDb::take_cerr`: a token of an alias file's `SEQIDLIST` that is not a
/// Seq-id): the opening (`open`) and the retrieval (`retrieve::process`) write them.
pub(super) fn write_alias_cerr(db: &SeqDb, diag: &mut Diag) {
    for line in db.take_cerr() {
        diag.cerr(&line);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:533-573
/// The text of `-info` for `db`, whose date is `date`, up to its filtering algorithms.
///
/// The counts are `GetNumSeqs` and `GetTotalLength` of the database opened without a list:
/// the walks of the alias tree, or the scan of the included OIDs that an alias file's
/// `OIDLIST` asks for (`SeqDb::printed_num_seqs`). `totals` are the total and the longest
/// length: `SeqDb::printed_total_length` and `SeqDb::max_length`, or `-exact_length`'s exact
/// total and the longest length after it (`SeqDb::exact_totals`), which differ from the others
/// only where NCBI scanned the totals (the OID ranges `FIRST_OID`, `LAST_OID` do not make it
/// scan).
///
/// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:545-558
/// Each string and number is one of NCBI's insertions, each line end an `endl`.
fn write_info_head(out: &mut CutBuffer, db: &SeqDb, date: &[u8], (total, longest): (u64, u64)) {
    let letters: &[u8] = match db.seqtype() {
        SeqType::Protein => b"residues",
        SeqType::Nucleotide => b"bases",
    };
    out.insertion(b"Database: ");
    out.insertion(db.title());
    out.endl();
    out.insertion(b"\t");
    out.insertion(int_with_commas(db.printed_num_seqs()).as_bytes());
    out.insertion(b" sequences; ");
    out.insertion(with_commas(total).as_bytes());
    out.insertion(b" total ");
    out.insertion(letters);
    out.endl();
    out.endl();
    out.insertion(b"Date: ");
    out.insertion(date);
    out.insertion(b"\tLongest sequence: ");
    // `GetMaxLength` is NCBI's `int` of the index files' longest length (0 for one of 2^31 or
    // more, `SeqDb::max_length`), or of the scan's, which a nucleotide of 2^31 bases or more
    // passes (approved exception 40): its digits as NCBI's `IntToString` prints them.
    out.insertion(with_commas(longest).as_bytes());
    out.insertion(b" ");
    out.insertion(letters);
    out.endl();
    out.endl();
    out.insertion(b"BLASTDB Version: ");
    out.insertion(if db.is_version5() { b"5" } else { b"4" });
    out.endl();
}

/// The text of `-info` after the filtering algorithms: the `Volumes:` are `volumes`.
///
/// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:566-572
fn write_info_volumes(out: &mut CutBuffer, volumes: &[Vec<u8>]) {
    out.endl();
    out.insertion(b"Volumes:");
    out.endl();
    for volume in volumes {
        out.insertion(b"\t");
        out.insertion(volume);
        out.endl();
    }
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
