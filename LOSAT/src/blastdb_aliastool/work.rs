//! blastdb_aliastool's `Run` (`CBlastDBAliasApp::Run`): the mode its arguments choose, the files
//! it writes, and its errors as `CATCH_ALL` reports them.

use std::borrow::Cow;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::ncbi_app::args::{ArgException, Args};
use crate::ncbi_app::files::{self, Cin, LineEnds};
use crate::ncbi_app::{database_error, Diag};
use crate::ncbi_exception::NcbiException;
use crate::ncbi_str::{string_to_int8, truncate_spaces};
use crate::seqdb::alias::{base_name, path_base_name};
use crate::seqdb::{id_list, seqidlist, SearchPath, SeqDb, SeqDbError, SeqType};
use crate::utils::os_bytes::{os_str_bytes, path_bytes, path_from_bytes, path_of_bytes};
use crate::wording::{DATABASE_ERROR, QUERY_OPTIONS_ERROR, USER_MANUAL_FOOTER};
use crate::writedb::alias_file::{self, AliasError, FilterType, CLOCK_ERROR};
use crate::writedb::binary_list::write_gi_list;
use crate::writedb::ofstream::OfStream;
use crate::writedb::seqidlist_writer::{seqidlist_bytes, SeqidlistError};
use crate::writedb::time::LocalTime;

/// What ends `Run` before its end, as `CATCH_ALL` reports it (blast_app_util.hpp).
enum Failure {
    /// A `CSeqDBException` of the program or of the writer: `BLAST Database error: <text>`,
    /// exit status 2.
    SeqDb(Vec<u8>),
    /// The reader's error (`ncbi_app::database_error`).
    Reader(SeqDbError),
    /// A `CInputException`: `BLAST query/options error: <text>` and the manual's line, exit
    /// status 1.
    Input(&'static str),
    /// A `CArgException` thrown in `Run` (`AsInputFile`, an excluded value):
    /// `Command line argument error: <text>`, exit status 1.
    Arg(Vec<u8>),
    /// Another exception of NCBI's: `Error: <what()>`, exit status 255.
    Exception(NcbiException),
    /// LOSAT's refusal (a registry value LOSAT does not read) or error (the clock).
    Refused(String),
}

impl From<ArgException> for Failure {
    fn from(error: ArgException) -> Self {
        Failure::Arg(error.message().to_vec())
    }
}

impl From<AliasError> for Failure {
    fn from(error: AliasError) -> Self {
        match error {
            AliasError::SeqDb(text) => Failure::SeqDb(text),
            AliasError::Reader(error) => Failure::Reader(error),
            AliasError::Clock => Failure::Refused(CLOCK_ERROR.to_string()),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:628-665
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:167-255
/// `CBlastDBAliasApp::Run` on `args`; the exit status. Its files are written on the file system.
/// Every value but those of `-dbtype` and `-seqid_dbtype` (a choice) and of `-num_volumes` and
/// `-oid_masks` (a number) is read as its bytes, as NCBI's `std::string` holds it: the names are
/// opened by their bytes, and the files and messages hold them.
pub(super) fn run(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> i32 {
    match run_mode(args, settings, stdin, out, diag) {
        Ok(status) => status,
        Err(Failure::SeqDb(text)) => {
            diag.post_bytes(&[DATABASE_ERROR.as_bytes(), b" ", &text].concat());
            2
        }
        Err(Failure::Reader(error)) => database_error(diag, error),
        Err(Failure::Input(text)) => {
            diag.post(&format!("{QUERY_OPTIONS_ERROR} {text}"));
            diag.post(USER_MANUAL_FOOTER);
            1
        }
        Err(Failure::Arg(text)) => {
            diag.post_arg_error(&text);
            1
        }
        Err(Failure::Exception(exception)) => {
            diag.post_bytes(&[b"Error: ".as_slice(), &exception.what()].concat());
            255
        }
        Err(Failure::Refused(reason)) => diag.refuse(&reason),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:106-118
/// The mode of `x_GetOperationMode` (its last test that holds wins), then its work.
fn run_mode(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    out: &mut dyn Write,
    diag: &mut Diag,
) -> Result<i32, Failure> {
    if args.given("seqid_file_info") {
        seqid_file_info(args, settings, out)?;
        Ok(0)
    } else if args.given("seqid_file_in") {
        convert_seqid_file(args, settings, stdin, diag)
    } else if args.given("gi_file_in") {
        convert_gi_file(args, stdin, diag)?;
        Ok(0)
    } else {
        create_alias_file(args, settings, stdin, diag)?;
        Ok(0)
    }
}

/// The database search path of NCBI's reader (`CSeqDBAtlas::GenerateSearchPath`: the current
/// directory, `BLASTDB`, the registry's `[BLAST] BLASTDB`), made where a mode first needs it.
fn search_path(settings: &ApplicationSettings) -> SearchPath {
    SearchPath::from_environment(settings.blastdb.as_deref())
}

/// The bytes of the input file of the argument `name` (`AsInputFile`, `-` is `stdin`), as the
/// program's loop reads them; a file that does not open is the `CArgException` of `Run`.
fn input_file(args: &Args, name: &str, stdin: &mut Cin<'_>) -> Result<Vec<u8>, Failure> {
    let value = args.os_value(name).unwrap_or_default();
    let mut file = files::open_input_file(name, value, stdin)?;
    let mut bytes = Vec::new();
    // NCBI's loop ends at the stream's failure: the bytes read before it are the input.
    let _ = file.read_to_end(&mut bytes);
    Ok(bytes)
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:345-384
// `NcbiGetlineEOL` reads the lines (on Unix a `\r` stays in the line, and `StringToInt8` of its
// default flags then fails); a line that does not convert is a warning, which blastdb_aliastool's
// post level does not show, and is skipped.
/// The GIs of a text GI list's bytes (`ConvertGiFile`): each line that is not empty and does not
/// start with `#`, as an `Int8`.
fn gi_ids(bytes: &[u8]) -> Vec<i64> {
    files::input_lines(bytes, LineEnds::HOST)
        .into_iter()
        .filter(|line| !line.starts_with(b"#"))
        .filter_map(|line| string_to_int8(line, 0).ok())
        .collect()
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:343-384
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:446-450
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:644-648
// The output (`CNcbiOfstream` in binary mode, whose failure is not reported) is made, or emptied,
// after the input is opened and before it is read: an output that is the input leaves nothing to
// read. `ConvertGiFile` writes the list into the stream a word at a time and then posts its
// count, and the stream closes at the end of the caller's scope, after the post: the bytes that
// the stream's buffer still holds reach the file after the line (over its start where `-logfile`
// names the list), and the post that meets a closed pipe ends NCBI's process with them unwritten
// (an empty file for a list of fewer than 8,192 bytes; NCBI BLAST+ 2.17.0, line RG item T8c
// round 3).
/// `ConvertGiFile` of the opened input `input` into the binary GI list file `output`: the stream,
/// still open (its caller posts the count, then drops it), and the number of GIs.
fn convert_gi_list(mut input: impl Read, output: &Path) -> (OfStream, usize) {
    let mut file = OfStream::create(output);
    let mut bytes = Vec::new();
    // NCBI's loop ends at the stream's failure: the bytes read before it are the input.
    let _ = input.read_to_end(&mut bytes);
    let ids = gi_ids(&bytes);
    write_gi_list(&ids, &mut |word| file.write(word));
    (file, ids.len())
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:634-651
// `-gi_file_out` was made or emptied as the reader read it (`fPreOpen`); `Run` opens its name
// again. `CFile::Exists` is true for a regular file.
/// `-gi_file_in`: the binary GI list `-gi_file_out` (or `<gi_file_in>.bgl`) of the text list.
fn convert_gi_file(args: &Args, stdin: &mut Cin<'_>, diag: &mut Diag) -> Result<(), Failure> {
    let gi_file_in = args.os_value("gi_file_in").unwrap_or_default();
    let input = files::open_input_file("gi_file_in", gi_file_in, stdin)?;
    let gi_file_out: PathBuf = match args.os_value("gi_file_out") {
        Some(name) => PathBuf::from(name),
        None => path_from_bytes([&*os_str_bytes(gi_file_in), b".bgl"].concat()),
    };
    let (file, count) = convert_gi_list(input, &gi_file_out);
    diag.post(&format!("Converted {count} GIs into binary GI file"));
    if file.end_failed() {
        args.files().note_failed_write();
    }
    // A post that met a closed pipe ended NCBI's process there (`Diag::closed`).
    if diag.closed() {
        return Ok(());
    }
    if !gi_file_out.is_file() {
        return Err(Failure::SeqDb(
            [&*path_bytes(&gi_file_out), b" not written"].concat(),
        ));
    }
    Ok(())
}

/// The sequence type of `-dbtype` (`prot`, else `nucl`), read as `Run` reads it: excluded by a
/// given argument, it is the reader's exception.
fn seq_type(args: &Args) -> Result<SeqType, Failure> {
    Ok(match args.as_string("dbtype")? {
        "prot" => SeqType::Protein,
        _ => SeqType::Nucleotide,
    })
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:3439-3470
// With the default flags an empty piece between two spaces, or before the first or after the
// last, is kept; an empty text has no piece.
/// `NStr::Split` of the bytes `text` at single spaces with its default flags.
fn split_names(text: &[u8]) -> Vec<&[u8]> {
    if text.is_empty() {
        return Vec::new();
    }
    text.split(|&byte| byte == b' ').collect()
}

/// `x_GetDbsToAggregate` of the arguments `dbs` and `file` ([`aggregate_names`]).
fn names_to_aggregate(
    args: &Args,
    dbs: &str,
    file: &str,
    stdin: &mut Cin<'_>,
) -> Result<Vec<Vec<u8>>, Failure> {
    aggregate_names(args.bytes(dbs).as_deref(), || input_file(args, file, stdin))
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:548-570
/// `x_GetDbsToAggregate`: the names of the value `dbs` (`None`: not given) split at spaces, else
/// the names of the list file whose bytes `list` reads ([`list_file_names`]), as bytes. Also the
/// databases of the new alias file that the `-logfile` check reads (`report::log_inputs`).
pub(crate) fn aggregate_names<E>(
    dbs: Option<&[u8]>,
    list: impl FnOnce() -> Result<Vec<u8>, E>,
) -> Result<Vec<Vec<u8>>, E> {
    if let Some(names) = dbs {
        return Ok(split_names(names).into_iter().map(<[u8]>::to_vec).collect());
    }
    let bytes = list()?;
    Ok(list_file_names(&bytes)
        .into_iter()
        .map(<[u8]>::to_vec)
        .collect())
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:556-564
// The lines are read by `getline` and their white space is cut (`NStr::TruncateSpaces`); a line
// that is then empty is skipped, and every other line is a name (no comment lines).
/// The names in the bytes `bytes` of a `-dblist_file` or `-vdblist_file`: its lines that are not
/// empty once their white space is cut.
fn list_file_names(bytes: &[u8]) -> Vec<&[u8]> {
    bytes
        .split(|&byte| byte == b'\n')
        .map(truncate_spaces)
        .filter(|line| !line.is_empty())
        .collect()
}

/// Whether the argument `name` has a value (`HasValue`, also the `bool` of `args[name]`).
fn has(args: &Args, name: &str) -> bool {
    args.given(name)
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:386-517
// The text GI list given to `-gilist` is converted first to `<out>.<p|n>.gil`, which the alias
// file names (`ConvertGiFile` with the names: its log line names both files). A `-dblist` is
// opened by the reader before the alias file is made (`CSeqDBExpert`); the databases of a
// `-dblist_file` are opened only after it is made, when the reader opens the new alias file for
// its counts (`alias_file::create_alias_file`).
// `-seqidlist`, `-taxidlist` and `-oid_masks` are ignored with `-dblist` or `-dblist_file`.
/// `CreateAliasFile`: the alias file that the arguments name, then the VDB names.
fn create_alias_file(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    diag: &mut Diag,
) -> Result<(), Failure> {
    let options = AliasOptions::of_args(args);
    options.require_list()?;
    let seqtype = seq_type(args)?;
    let out = args.bytes("out").unwrap_or_default();
    let AliasPlan {
        gi_text,
        title,
        mode,
    } = alias_plan(&options, &out, seqtype)?;
    if let Some((ifname, gilist)) = gi_text {
        // An input that does not open reads as empty (`ifstream`).
        let input = files::open_text_file(path_of_bytes(&ifname).as_os_str())
            .unwrap_or_else(|_| Box::new(std::io::empty()));
        let (file, count) = convert_gi_list(input, &path_of_bytes(&gilist));
        let converted = format!("Converted {count} GIs from ");
        let line = [
            converted.as_bytes(),
            ifname.as_slice(),
            b" to binary format in ",
            gilist.as_slice(),
        ];
        diag.post_bytes(&line.concat());
        if file.end_failed() {
            args.files().note_failed_write();
        }
        if diag.closed() {
            return Ok(());
        }
    }
    // Each `CSeqDB` writes the lines of the alias files' id lists it reads as it builds its OID
    // list (`SeqDb::open_in_cerr`), before the log line or the error that follows.
    if let Some(dblist) = args.bytes("dblist") {
        let mut cerr = Vec::new();
        let opened = SeqDb::open_in_cerr(&dblist, seqtype, &search_path(settings), &mut cerr);
        diag.cerr_lines(cerr);
        opened.map_err(Failure::Reader)?;
    }
    let mut cerr = Vec::new();
    let created = create_alias_from_mode(
        mode, args, settings, stdin, seqtype, &out, &title, &mut cerr,
    );
    diag.cerr_lines(cerr);
    if let Some(line) = created? {
        diag.post_bytes(&line);
        if diag.closed() {
            return Ok(());
        }
    }
    if has(args, "vdblist") || has(args, "vdblist_file") {
        let (extension, append) = match (seqtype, has(args, "dblist") || has(args, "dblist_file")) {
            (SeqType::Protein, true) => (".pal", true),
            (SeqType::Nucleotide, true) => (".nal", true),
            (SeqType::Protein, false) => (".pvl", false),
            (SeqType::Nucleotide, false) => (".nvl", false),
        };
        let title = match append {
            true => Cow::Borrowed(b"".as_slice()),
            false => args.bytes("title").unwrap_or_default(),
        };
        let filename = [&*out, extension.as_bytes()].concat();
        add_vdbs(args, &filename, append, &title, stdin)?;
    }
    Ok(())
}

/// The alias file of `mode` (`-dblist`, `-dblist_file`, `-num_volumes` or `-db`); `Ok(Some)` is
/// the log line, the lines of the reader's opens go to `cerr`.
fn create_alias_from_mode(
    mode: AliasMode,
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    seqtype: SeqType,
    out: &[u8],
    title: &[u8],
    cerr: &mut Vec<Vec<u8>>,
) -> Result<Option<Vec<u8>>, Failure> {
    Ok(match mode {
        AliasMode::Names {
            names,
            list,
            filter,
        } => {
            let names = match names {
                Some(names) => names,
                None => names_to_aggregate(args, "dblist", "dblist_file", stdin)?,
            };
            let names: Vec<&[u8]> = names.iter().map(Vec::as_slice).collect();
            Some(alias_file::create_alias_file(
                out,
                &names,
                seqtype,
                &list,
                title,
                filter,
                &search_path(settings),
                cerr,
                args.files(),
            )?)
        }
        AliasMode::Volumes(num_volumes) => Some(alias_file::create_volumes_alias_file(
            out,
            u32::try_from(num_volumes).unwrap_or_default(),
            seqtype,
            title,
            &search_path(settings),
            cerr,
            args.files(),
        )?),
        AliasMode::OidMasks { db, mask } => {
            alias_file::create_oid_mask_db(
                &db,
                out,
                seqtype,
                mask,
                title,
                &search_path(settings),
                cerr,
                args.files(),
            )?;
            None
        }
        AliasMode::None => None,
    })
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:440-445
// The letter is the first of `-dbtype`, whose only values are `prot` and `nucl`.
/// The binary GI list `<out>.p.gil` (`<out>.n.gil` for a nucleotide database, `seqtype`) that a
/// text `-gilist` is converted to, which the alias file names.
fn converted_gi_list(out: &[u8], seqtype: SeqType) -> Vec<u8> {
    let letter = match seqtype {
        SeqType::Protein => b'p',
        SeqType::Nucleotide => b'n',
    };
    [out, b".", &[letter], b".gil"].concat()
}

/// Whether `-oid_masks` names the exclude-model masks (`fExcludeModel` of NCBI's `int`).
fn exclude_model(mask: i32) -> bool {
    (mask as u64) & crate::seqdb::oid_mask::EXCLUDE_MODEL != 0
}

/// The options of blastdb_aliastool that choose the alias file that its run makes and opens
/// ([`alias_plan`]): their values as the run reads them ([`AliasOptions::of_args`]), also those
/// of the command line that the `-logfile` check reads (`report::log_inputs`). `None`: not given.
#[derive(Debug, Default)]
pub(crate) struct AliasOptions {
    pub(crate) db: Option<Vec<u8>>,
    pub(crate) dblist: Option<Vec<u8>>,
    pub(crate) dblist_file: bool,
    pub(crate) gilist: Option<Vec<u8>>,
    pub(crate) seqidlist: Option<Vec<u8>>,
    pub(crate) taxidlist: Option<Vec<u8>>,
    pub(crate) oid_masks: Option<i32>,
    pub(crate) num_volumes: Option<i32>,
    pub(crate) title: Option<Vec<u8>>,
    /// One of `-seqid_file_info`, `-seqid_file_in` and `-gi_file_in`, whose operations come
    /// before `CreateAliasFile` (`run`).
    pub(crate) converts: bool,
}

impl AliasOptions {
    /// The options of the run's arguments `args`.
    fn of_args(args: &Args) -> Self {
        let bytes = |name: &str| args.bytes(name).map(Cow::into_owned);
        Self {
            db: bytes("db"),
            dblist: bytes("dblist"),
            dblist_file: has(args, "dblist_file"),
            gilist: bytes("gilist"),
            seqidlist: bytes("seqidlist"),
            taxidlist: bytes("taxidlist"),
            oid_masks: args.integer("oid_masks"),
            num_volumes: args.integer("num_volumes"),
            title: bytes("title"),
            converts: ["seqid_file_info", "seqid_file_in", "gi_file_in"]
                .iter()
                .any(|&name| args.given(name)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:396-402
    /// The run's stop when `-db` is given without a list or OID masks, before it reads anything.
    fn require_list(&self) -> Result<(), Failure> {
        let has_list = self.gilist.is_some()
            || self.seqidlist.is_some()
            || self.taxidlist.is_some()
            || self.oid_masks.is_some();
        if self.db.is_some() && !has_list {
            return Err(Failure::Input(
                "Either gilist, seqid_list, taxidlist or oid_masks must be specified if database \
                 name is used",
            ));
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:404-426
    /// The title of the alias file: `-title`, else for `-db` its base name `limited by` its list.
    fn title(&self) -> Vec<u8> {
        if let Some(title) = &self.title {
            return title.clone();
        }
        let Some(db) = &self.db else {
            return Vec::new();
        };
        let limit: &[u8] = if let Some(list) = &self.gilist {
            list
        } else if let Some(list) = &self.seqidlist {
            list
        } else if let Some(list) = &self.taxidlist {
            list
        } else if self.oid_masks.is_some_and(exclude_model) {
            b"exclude model oid masks"
        } else {
            b""
        };
        [path_base_name(db), b" limited by ", limit].concat()
    }
}

/// The alias file that the run makes ([`alias_plan`]).
pub(crate) struct AliasPlan {
    /// The text GI list of `-gilist` and the binary list that the run converts it to first.
    gi_text: Option<(Vec<u8>, Vec<u8>)>,
    /// Its title ([`AliasOptions::title`]).
    pub(crate) title: Vec<u8>,
    pub(crate) mode: AliasMode,
}

/// How the run makes its alias file ([`alias_plan`]).
#[derive(Debug)]
pub(crate) enum AliasMode {
    /// `alias_file::create_alias_file`, which writes the alias file and then opens it: the
    /// databases that it names (`-dblist`, or `-db` split at spaces; `None`: the names of the
    /// list file of `-dblist_file`, read then), and the list `list` under the key of `filter`
    /// (empty: none).
    Names {
        names: Option<Vec<Vec<u8>>>,
        list: Vec<u8>,
        filter: FilterType,
    },
    /// `alias_file::create_volumes_alias_file` of `-num_volumes`, which opens the volumes before
    /// it writes the alias file.
    Volumes(i32),
    /// `alias_file::create_oid_mask_db` of `-db` and `-oid_masks`.
    OidMasks { db: Vec<u8>, mask: i32 },
    /// No alias file.
    None,
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:433-500
// A `-gilist` must be a regular file (`CFile::Exists`); NCBI maps it with `CMemoryFile` outside
// the reader (`SeqDB_IsBinaryGiList`), whose exception reaches the application as it is, and a
// text list is converted to `<out>.p.gil` or `<out>.n.gil`, which the alias file names. Then the
// mode: `-dblist` or `-dblist_file`, else `-num_volumes`, else `-db` with `-gilist`, else
// `-seqidlist` (a file that must exist), else `-taxidlist` (the same), else `-oid_masks`. `-db` is
// split at spaces as `-dblist` is (the overload of `CWriteDB_CreateAliasFile` with a name,
// writedb.cpp:330-340); `-seqidlist`, `-taxidlist` and `-oid_masks` are ignored with `-dblist`,
// `-dblist_file` or `-num_volumes`.
/// The one reader of what `CreateAliasFile` makes of `options` for the alias file `out` of
/// `seqtype`, for the run and for the `-logfile` check ([`alias_mode`]): `Err` where the run stops
/// before it writes or opens anything (a `-gilist` that is not a regular file or not a GI list, a
/// `-seqidlist` or `-taxidlist` that is not a regular file).
fn alias_plan(options: &AliasOptions, out: &[u8], seqtype: SeqType) -> Result<AliasPlan, Failure> {
    let mut gilist = options.gilist.clone().unwrap_or_default();
    let mut gi_text = None;
    if !gilist.is_empty() {
        if !path_of_bytes(&gilist).is_file() {
            return Err(Failure::SeqDb([gilist.as_slice(), b" not found"].concat()));
        }
        let bytes = std::fs::read(path_of_bytes(&gilist)).map_err(|source| {
            let error = SeqDbError::Open {
                path: path_from_bytes(gilist.as_slice()),
                source,
            };
            match error.memory_file_exception() {
                Some(exception) => Failure::Exception(exception),
                None => Failure::Reader(error),
            }
        })?;
        let binary =
            id_list::is_binary_gi_list(&bytes).map_err(|text| Failure::SeqDb(text.into_bytes()))?;
        if !binary {
            let gil = converted_gi_list(out, seqtype);
            gi_text = Some((std::mem::replace(&mut gilist, gil.clone()), gil));
        }
    }
    let names = |text: &[u8]| -> Vec<Vec<u8>> {
        split_names(text).into_iter().map(<[u8]>::to_vec).collect()
    };
    let mode = if options.dblist.is_some() || options.dblist_file {
        AliasMode::Names {
            names: options.dblist.as_deref().map(names),
            list: gilist,
            filter: FilterType::GiList,
        }
    } else if let Some(num_volumes) = options.num_volumes {
        AliasMode::Volumes(num_volumes)
    } else if let Some(db) = &options.db {
        let (list, filter) = if options.gilist.is_some() {
            (gilist, FilterType::GiList)
        } else if let Some(list) = &options.seqidlist {
            (list.clone(), FilterType::SeqIdList)
        } else if let Some(list) = &options.taxidlist {
            (list.clone(), FilterType::TaxIdList)
        } else if let Some(mask) = options.oid_masks {
            return Ok(AliasPlan {
                gi_text,
                title: options.title(),
                mode: AliasMode::OidMasks {
                    db: db.clone(),
                    mask,
                },
            });
        } else {
            return Ok(AliasPlan {
                gi_text,
                title: options.title(),
                mode: AliasMode::None,
            });
        };
        if filter != FilterType::GiList && !list.is_empty() && !path_of_bytes(&list).is_file() {
            return Err(Failure::SeqDb([&*list, b" not found"].concat()));
        }
        AliasMode::Names {
            names: Some(names(db)),
            list,
            filter,
        }
    } else {
        AliasMode::None
    };
    Ok(AliasPlan {
        gi_text,
        title: options.title(),
        mode,
    })
}

/// [`alias_plan`] for the `-logfile` check: `None` where the run does another operation (`run`)
/// or stops before it writes or opens anything ([`AliasOptions::require_list`]).
pub(crate) fn alias_mode(
    options: &AliasOptions,
    out: &[u8],
    seqtype: SeqType,
) -> Option<AliasPlan> {
    if options.converts {
        return None;
    }
    options.require_list().ok()?;
    alias_plan(options, out, seqtype).ok()
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:519-546
// An empty list posts a warning, which blastdb_aliastool's post level does not show, and writes
// nothing. A file that does not open drops the writes. The `CNcbiOfstream` is in text mode
// (blastdb_aliastool.cpp:531): on Windows each line ends in `\r\n`.
/// `x_AddVDBsToAliasFile`: the VDB names appended to the alias file `filename` (`append`), or a
/// new VDB alias file with its header and `title` (none when empty).
fn add_vdbs(
    args: &Args,
    filename: &[u8],
    append: bool,
    title: &[u8],
    stdin: &mut Cin<'_>,
) -> Result<(), Failure> {
    let vdbs = names_to_aggregate(args, "vdblist", "vdblist_file", stdin)?;
    if vdbs.is_empty() {
        return Ok(());
    }
    let mut text = Vec::new();
    if !append {
        let now = LocalTime::now().ok_or_else(|| Failure::Refused(CLOCK_ERROR.to_string()))?;
        text.extend_from_slice(alias_file::header(&now).as_bytes());
    }
    if !title.is_empty() {
        text.extend_from_slice(&[b"TITLE ".as_slice(), title, b"\n"].concat());
    }
    text.extend_from_slice(b"VDBLIST ");
    for name in &vdbs {
        text.push(b'"');
        text.extend_from_slice(name);
        text.extend_from_slice(b"\" ");
    }
    text.push(b'\n');
    let written = std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .append(append)
        .truncate(!append)
        .open(path_of_bytes(filename))
        .and_then(|mut file| file.write_all(&LineEnds::HOST.text_file_bytes(&text)));
    // NCBI's `ofstream` drops a failure (a closed pipe ends it by SIGPIPE); the run's end reports
    // both (`OpenFiles::note_write`).
    let _ = args.files().note_write(written);
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:572-618
// The output file is made before the input is read and checked: a list that fails leaves it
// empty. The default title is the input's name after its last path separator
// (`CSeqDB_Path::FindFileName`). With `-seqid_db` and no `-seqid_dbtype` the reader tries a
// protein database, then a nucleotide one (`CSeqDB` of `eUnknown`).
/// `-seqid_file_in`: the binary seqid list `-seqid_file_out` (or `<seqid_file_in>.bsl`); the exit
/// status (255 for a list without ids, which NCBI's writer returns as -1).
fn convert_seqid_file(
    args: &Args,
    settings: &ApplicationSettings,
    stdin: &mut Cin<'_>,
    diag: &mut Diag,
) -> Result<i32, Failure> {
    let input_name = args.os_value("seqid_file_in").unwrap_or_default();
    let mut input = files::open_input_file("seqid_file_in", input_name, stdin)?;
    let input_name = os_str_bytes(input_name);
    let out_filename: PathBuf = match args.os_value("seqid_file_out") {
        Some(name) => PathBuf::from(name),
        None => path_from_bytes([&*input_name, b".bsl"].concat()),
    };
    let title: Vec<u8> = match args.bytes("seqid_title") {
        Some(title) => title.into_owned(),
        None => base_name(&input_name).to_vec(),
    };
    // A list that is made or written as NCBI's `ofstream` fails (its failure dropped, or a closed
    // pipe, where SIGPIPE ends NCBI's run) ends the run with "BLAST failed to write output"
    // (`OpenFiles::note_write`).
    let mut output = args
        .files()
        .note_write(std::fs::File::create(&out_filename));
    // The input is read after the output is made: an output of the input's name leaves nothing
    // to read.
    let mut bytes = Vec::new();
    let _ = input.read_to_end(&mut bytes);
    let seqid_list: Vec<Vec<u8>> = files::input_lines(&bytes, LineEnds::HOST)
        .into_iter()
        .filter(|line| !line.starts_with(b"#"))
        .map(<[u8]>::to_vec)
        .collect();
    let db = match args.bytes("seqid_db") {
        Some(name) => {
            let path = search_path(settings);
            let types: &[SeqType] = match args.value("seqid_dbtype") {
                Some(dbtype) if dbtype.starts_with('p') => &[SeqType::Protein],
                Some(_) => &[SeqType::Nucleotide],
                None => &[SeqType::Protein, SeqType::Nucleotide],
            };
            let db = SeqDb::open_guessing(types, |seqtype| SeqDb::open_in(&name, seqtype, &path))
                .map_err(Failure::Reader)?;
            let (volumes, _) = SeqDb::volume_and_alias_paths(&name, db.seqtype(), &path)
                .map_err(Failure::Reader)?;
            Some((db, volumes))
        }
        None => None,
    };
    let db = db.as_ref().map(|(db, volumes)| (db, volumes.as_slice()));
    match seqidlist_bytes(&seqid_list, &title, db) {
        Ok(list) => {
            if let Ok(output) = &mut output {
                let _ = args.files().note_write(output.write_all(&list));
            }
            Ok(0)
        }
        Err(SeqidlistError::SeqDb(text)) => Err(Failure::SeqDb(text)),
        Err(SeqidlistError::InvalidId { posted, message }) => {
            diag.err_post_bytes(&posted);
            Err(Failure::SeqDb(message))
        }
        Err(SeqidlistError::Empty) => {
            diag.err_post("Empty seqid list");
            Ok(255)
        }
        Err(SeqidlistError::Reader(error)) => Err(Failure::Reader(error)),
        Err(SeqidlistError::Clock) => Err(Failure::Refused(CLOCK_ERROR.to_string())),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:620-626
/// `-seqid_file_info`: what the binary seqid list on the search path says of itself, on `out`.
fn seqid_file_info(
    args: &Args,
    settings: &ApplicationSettings,
    out: &mut dyn Write,
) -> Result<(), Failure> {
    let name = args.bytes("seqid_file_info").unwrap_or_default();
    let bytes =
        seqidlist::read_resolved(&name, &search_path(settings)).map_err(|error| match error {
            SeqDbError::Ncbi(exception) => Failure::Exception(exception),
            error => Failure::Reader(error),
        })?;
    let text = seqidlist::info_text(&bytes).map_err(|text| Failure::SeqDb(text.into_bytes()))?;
    // A failed write (`cout`'s, which NCBI drops) or a closed pipe (where SIGPIPE ends NCBI's
    // run) ends the run with "BLAST failed to write output" (`OpenFiles::note_write`).
    let _ = args
        .files()
        .note_write(out.write_all(&text).and_then(|()| out.flush()));
    Ok(())
}

#[cfg(test)]
#[path = "work_tests.rs"]
mod tests;
