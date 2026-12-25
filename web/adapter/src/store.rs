//! Registered inputs (docs/web/abi_v2.md §4 `register`, plan §4.6 R1): the records
//! read by the program's own FASTA reader (the engine's port of NCBI BLAST+'s
//! `CBlastFastaInputSource`), kept under a handle so that one subject serves several runs; and
//! the inputs of one run read together for its argv (`register_inputs`, a run with
//! `-parse_deflines`).

use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::{Arc, Mutex};

use losat::api::{FastaRecord, QueryEnd};
use losat::web_adapter::{
    input_id_scope, read_all, read_query_records, FastaInputSource, IdScope, ParseErrorCode,
    ReadError, ReaderConfig, RecordSource,
};

use crate::imported::Supplied;
use crate::json;
use crate::run::Program;
use crate::scan;

pub const ROLE_QUERY: u32 = 0;
pub const ROLE_SUBJECT: u32 = 1;

/// Deflines by record index, in the order of the records.
pub type KeptDeflines = Vec<(usize, Box<[u8]>)>;

pub struct Registered {
    pub role: u32,
    /// The program whose reader read the records; only its runs use them.
    pub program: Program,
    pub records: Vec<FastaRecord>,
    /// How the reading of a query ended after `records` (`QueryEnd::Input` for a subject): a run
    /// meets it where the CLI's query batches meet it, a reader's error in the batch that reads
    /// the record after `records` (line WQA's D10, 2026-11-19).
    pub end: QueryEnd,
    /// The deflines that the BLAST archive cannot make from the title (`read_deflines`); the
    /// records themselves keep no source.
    pub deflines: KeptDeflines,
    /// The argv of the one run whose inputs `register_inputs` read for it: the records are what the
    /// CLI's reader gives that argv (the ids of the deflines, the deflines that its archive shows),
    /// and only that run takes them. `None` for the records of `register`.
    pub run: Option<Vec<String>>,
    /// Whether the reader read the records with NCBI's data loaders on: then it refused a first
    /// line that NCBI would fetch as a Seq-id, and the records are those of a reader with them off
    /// too; read with them off, such a line is data, which a run with them on refuses
    /// (`with_inputs`).
    pub data_loaders: bool,
    /// Whether the reader read the records with `-parse_deflines` on: a handle from `register`
    /// with `parse_deflines` on is used by the form's input check and refused by a plain run.
    pub parse_deflines: bool,
    /// With `-parse_deflines`, the ids of the one reading of `register_inputs` (`read_search_inputs`),
    /// the same on its query handle and its subject handle: their run resolves a query that the
    /// reading found as a subject record with other contents in them, as the CLI does
    /// (`with_inputs`, `run::run_with_ids`; line RG-XT item X7-6). `None` for `register`.
    pub id_scope: Option<Arc<IdScope>>,
}

#[derive(Default)]
struct Store {
    next: u32,
    entries: HashMap<u32, Registered>,
}

fn store() -> &'static Mutex<Store> {
    static STORE: std::sync::OnceLock<Mutex<Store>> = std::sync::OnceLock::new();
    STORE.get_or_init(Mutex::default)
}

/// The reader of a program's input of `role`: the program's name in LOSAT's messages and
/// whether the input is protein (scan kind 2) or nucleotide (scan kind 1).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:328-330
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/tblastn_args.cpp:51,106
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2554
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:50,106
/// BLASTN and TBLASTX read nucleotides in both roles, BLASTP proteins in both, TBLASTN a
/// protein query and nucleotide subjects, BLASTX a nucleotide query and protein subjects.
fn reader_of(program: Program, role: u32) -> (&'static str, bool) {
    match (program, role) {
        (Program::Blastn, _) => ("BLASTN", false),
        (Program::Tblastx, _) => ("TBLASTX", false),
        (Program::Tblastn, ROLE_SUBJECT) => ("TBLASTN", false),
        (Program::Tblastn, _) => ("TBLASTN", true),
        (Program::Blastp, _) => ("BLASTP", true),
        (Program::Psiblast, _) => ("PSIBLAST", true),
        (Program::Blastx, ROLE_SUBJECT) => ("BLASTX", true),
        (Program::Blastx, _) => ("BLASTX", false),
    }
}

/// The record ID of the *register* and *scan* responses: the title up to its first space
/// (empty without a title), with bytes that are not UTF-8 as U+FFFD.
pub fn record_id(title: &[u8]) -> String {
    let end = title
        .iter()
        .position(|&byte| byte == b' ')
        .unwrap_or(title.len());
    String::from_utf8_lossy(&title[..end]).into_owned()
}

/// The reader of `program`'s input of `role` (`reader_of`), with NCBI's data loaders on or off
/// (`data_loaders`: the run's `ApplicationSettings::data_loaders`, which *validation* reports):
/// what `register` reads with and `scan_begin` scans with.
pub fn reader_config(program: Program, role: u32, data_loaders: bool) -> ReaderConfig {
    let (name, protein) = reader_of(program, role);
    if role == ROLE_QUERY {
        ReaderConfig::query(name, protein, data_loaders)
    } else {
        ReaderConfig::subject(name, protein, data_loaders)
    }
}

/// The reader of `program`'s input of `role` with the reader settings of a run (docs/web/abi_v2.md
/// §4): NCBI's data loaders on or off (`data_loaders`), `-parse_deflines` on or off
/// (`parse_deflines`) and whether the run searches a BLAST database (`database`,
/// `losat::web_adapter::database_of`: its query reader refuses a query `gnl|BL_ORD_ID|n`; the
/// reader of a subject has no such refusal, `ReaderConfig::with_database`). The settings that
/// *validation* reports for the run's argv, which `register`, `scan_begin` and `letters_begin`
/// take, and which `register_inputs` takes from the argv: the input check reads a query as the run
/// reads it (line WQA-AR item D76-QORD, 2026-12-25).
pub fn input_config(
    program: Program,
    role: u32,
    data_loaders: bool,
    parse_deflines: bool,
    database: bool,
) -> ReaderConfig {
    reader_config(program, role, data_loaders)
        .with_parse_deflines(parse_deflines)
        .with_database(database)
}

/// The name of an input role (`ROLE_QUERY`, `ROLE_SUBJECT`), or the error of another number.
pub fn role_name(role: u32) -> Result<&'static str, String> {
    match role {
        ROLE_QUERY => Ok("query"),
        ROLE_SUBJECT => Ok("subject"),
        other => Err(format!("unknown input role {other}")),
    }
}

/// An error of the engine's reader as the CLI reports it, without the CLI's line end.
pub(crate) fn reader_error(error: ReadError) -> String {
    format!("{:#}", error.into_app_error())
        .trim_end_matches('\n')
        .to_string()
}

/// The deflines that the BLAST archive (outfmt 11) cannot make from the title, by record index: the
/// archive's Bioseq shows the defline as read (`report::archive::defline_of`), which the CLI's
/// reader keeps when the run writes the archive (`ReaderConfig::with_defline`), and else `>` and
/// the title, which the title does not give for a defline with a control byte (the title ends
/// there), white space after the `>` or at the end. The index scan (`scanned`, which `check_scan`
/// matched with the records) tells the deflines whose line is not `>` and the title (a line never
/// holds a line end, so the line without its line end is the defline as read when it is `>` and the
/// title). The reader reads each of those lines alone, keeping the defline; the letters are not
/// read again, so the registration of any input holds what a reader without the archive holds. A
/// line that the reader alone reads as another title is read in the whole input instead.
fn read_deflines(
    bytes: &[u8],
    config: ReaderConfig,
    scanned: &[scan::ScanRecord],
    records: &[FastaRecord],
) -> Result<KeptDeflines, ReadError> {
    let made = |line: &[u8], title: &[u8]| line.first() == Some(&b'>') && &line[1..] == title;
    let mut quiet = |_: &[u8]| Ok(());
    let mut deflines = Vec::new();
    for (index, (scan, record)) in scanned.iter().zip(records).enumerate() {
        let range = scan.header_offset as usize..scan.sequence_offset as usize;
        let line = &bytes[range.clone()];
        let line = line.strip_suffix(b"\n").unwrap_or(line);
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || made(line, &record.title) {
            continue;
        }
        let mut alone = FastaInputSource::from_bytes(&bytes[range], config.with_defline(true));
        let read = alone.next_sequence(&mut quiet).ok();
        let Some(kept) = read.filter(|kept| kept.title == record.title) else {
            return read_all_deflines(bytes, config, records.len());
        };
        if let Some(defline) = kept
            .archive_defline()
            .filter(|defline| !made(defline, &record.title))
        {
            deflines.push((index, defline.into()));
        }
    }
    Ok(deflines)
}

/// `read_deflines` over the whole input: the `count` records read again, one at a time, keeping the
/// deflines that `>` and the title do not give.
#[cold]
fn read_all_deflines(
    bytes: &[u8],
    config: ReaderConfig,
    count: usize,
) -> Result<KeptDeflines, ReadError> {
    let made = |line: &[u8], title: &[u8]| line.first() == Some(&b'>') && &line[1..] == title;
    let mut source = FastaInputSource::from_bytes(bytes, config.with_defline(true));
    let mut quiet = |_: &[u8]| Ok(());
    let mut deflines = Vec::new();
    let mut index = 0;
    while index < count && !source.end() {
        match source.next_sequence(&mut quiet) {
            Ok(record) => {
                if let Some(defline) = record
                    .archive_defline()
                    .filter(|defline| !made(defline, &record.title))
                {
                    deflines.push((index, defline.into()));
                }
                index += 1;
            }
            Err(ReadError::Parse {
                code: ParseErrorCode::Eof,
                ..
            }) => break,
            Err(error) => return Err(error),
        }
    }
    Ok(deflines)
}

/// Reads `bytes` with the program's reader for `role`, with NCBI's data loaders on or off
/// (`data_loaders`, the run's setting: `[BLAST] DATA_LOADERS` of its registry), `-parse_deflines`
/// and the reader of a run of `-db` or not (`input_config`), checks the records
/// against the index scan of the same bytes (plan TD-8), keeps them, and returns the handle and the
/// *register* JSON.
///
/// The scan (`scan/ncbi.rs`, with the same reader) comes first: it fails on the reader's refusals,
/// in the CLI's words (a first line that NCBI's data loaders would fetch as a Seq-id, a record
/// longer than LOSAT reads), before the reader holds such a record, and ends at the reader's own
/// error (`CheckDataLine`). The engine's reader then reads the records: a subject's every record,
/// or the reader's own error with the CLI's text (`LOSAT query error: ...`), as the CLI reads every
/// subject before its first query; a query's records as the CLI's query batches read them
/// (`read_query_records`): the records before the reader's error, and the error (`QueryEnd`),
/// which a run meets in the batch that reads the record, after the reports of the batches before,
/// and which the response gives (`reader_error`, line WQA's D10, 2026-11-19).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_scope_src.cpp:78-80
pub fn register(
    program: &str,
    role: u32,
    data_loaders: bool,
    parse_deflines: bool,
    database: bool,
    bytes: &[u8],
) -> Result<(u32, String), String> {
    let program = Program::parse(program)?;
    let role_name = role_name(role)?;
    let config = input_config(program, role, data_loaders, parse_deflines, database);
    // The reader's refusal, in its words: the reader refuses there too, after it held what it read
    // of the record (a record of 2^31 letters does not fit in the browser).
    let scanned = scan::scan_ncbi(bytes, config).map_err(|error| error.message().to_string())?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:211-216
    // A query of white space only is NCBI's `Query is Empty!` at run time; a query of blank and
    // comment lines only has a first batch without a query, NCBI's `Empty CBlastQueryVector`
    // at run time too (`QueryEnd::BlankLines`).
    let (records, end) = if role == ROLE_QUERY {
        read_query_records(bytes, config)
    } else {
        let records = read_all(
            &mut FastaInputSource::from_bytes(bytes, config),
            &mut |_| Ok(()),
        )
        .map_err(reader_error)?;
        (records, QueryEnd::Input)
    };
    check_scan(role_name, &scanned, &records, &end)?;
    let deflines = read_deflines(
        bytes,
        config.with_archive_unknown(),
        &scanned.records,
        &records,
    )
    .map_err(reader_error)?;
    let mut response = String::new();
    let mut store = store().lock().expect("input store");
    let handle = store.next_handle()?;
    write_records(
        &mut response,
        handle,
        &scanned.records,
        &records,
        &end,
        None,
    );
    store.entries.insert(
        handle,
        Registered {
            role,
            program,
            records,
            end,
            deflines,
            run: None,
            data_loaders,
            parse_deflines,
            id_scope: None,
        },
    );
    Ok((handle, response))
}

/// NCBI's `BLAST engine error: Empty CBlastQueryVector`: the error of a subject input without
/// records, which ends the CLI before it reads the query (`register_inputs`).
fn empty_query_vector() -> String {
    format!(
        "{:#}",
        losat::web_adapter::engine_error("Empty CBlastQueryVector")
    )
}

impl Store {
    /// A handle that no input has had.
    fn next_handle(&mut self) -> Result<u32, String> {
        self.next = self
            .next
            .checked_add(1)
            .ok_or_else(|| "input handle space exhausted".to_string())?;
        Ok(self.next)
    }
}

/// The handle and the records of a *register* response (docs/web/abi_v2.md §9), `{"handle":…,
/// "records":[…]}`: each record's index, ID (the index scan's: the title up to its first space) and
/// length, and with `shown` (`register_inputs`) the ID that the tabular outputs show for it
/// (`tabular_id`). The records are the scan's: past a reader's error that the scan does not meet
/// (an id under `-parse_deflines`), the scan's records that no run reads, with the scan's length and
/// no `shown_id` (`null`), as the host's record table lists them. A reader's error that ends the
/// query's records is `reader_error`, the CLI's text (line WQA's D10, 2026-11-19).
fn write_records(
    out: &mut String,
    handle: u32,
    scanned: &[scan::ScanRecord],
    records: &[FastaRecord],
    end: &QueryEnd,
    shown: Option<(u32, bool)>,
) {
    let _ = write!(out, "{{\"handle\":{handle},\"records\":[");
    for (index, scan) in scanned.iter().enumerate() {
        if index > 0 {
            out.push(',');
        }
        let record = records.get(index);
        let _ = write!(out, "{{\"index\":{index},\"id\":");
        json::string(out, &scan.id);
        let length = record.map_or(scan.length, |record| record.seq().len() as u64);
        let _ = write!(out, ",\"length\":{length}");
        if let Some((role, protein)) = shown {
            out.push_str(",\"shown_id\":");
            match record {
                Some(record) => json::string(out, &tabular_id(record, role, protein)),
                None => out.push_str("null"),
            }
        }
        out.push('}');
    }
    out.push(']');
    if let QueryEnd::Error(error) = end {
        out.push_str(",\"reader_error\":");
        json::string(out, &String::from_utf8_lossy(error.message()));
    }
    out.push('}');
}

/// The ID that the tabular outputs (outfmt 6 and 7) show for a record of `role` read by the reader
/// of `protein` letters: the `qaccver` of a query (`FastaRecord::shown_id`; with `-parse_deflines`
/// the accession and version of the ids that the reader read, `AB000001.1` of
/// `>gb|AB000001.1| ...`) and the `saccver` of a subject (`FastaRecord::subject_tabular_id`), the
/// first two columns of the CLI's default fields. Where the engine gives no `saccver` (a record
/// whose title NCBI cannot decode, or whose ids LOSAT refuses, which a report of it shows or refuses
/// as the CLI does), the subject's `shown_id`. A subject that the engine finds as a query under
/// `-parse_deflines` is shown as that query in every row of the run, which the engine resolves in the
/// search from the run's first query batch: this reading, before the search, gives the record's own
/// id, and the run reports the other (*found*, `run::found_response`; decision D-53-1). Bytes that
/// are not UTF-8 become U+FFFD.
fn tabular_id(record: &FastaRecord, role: u32, protein: bool) -> String {
    let saccver = match role {
        ROLE_SUBJECT => record.subject_tabular_id(protein).ok().flatten(),
        _ => None,
    };
    match saccver {
        Some(id) => String::from_utf8_lossy(&id).into_owned(),
        None => String::from_utf8_lossy(record.shown_id()).into_owned(),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:188-213
/// Reads the query and subject FASTA bytes of the run of `words` (program name first) together, as
/// the CLI reads its `-query` and `-subject` files for that argv: the library's reading of the
/// inputs of a search (`read_search_inputs`, which the library API's `read_inputs` reads with):
/// with `-parse_deflines` the ids of the deflines, read in one scope of ids, the subjects first,
/// and the query's `-strand`; and as the argv's reader, which refuses a ranged id as it reads it
/// when the argv writes the BLAST archive or a search strategy, and reads two subject records of
/// one weak id family only for the archive; the records keep the deflines for the archive that
/// every run writes (stream 13) too (`run::record_files`). The records are checked
/// against the index scans of the same bytes, as `register` checks them, and kept under a query
/// handle and a subject handle that only the run of `words` takes (`with_inputs`). Returns the
/// handles and the *inputs* JSON (docs/web/abi_v2.md §9): the *register* response of each, with
/// each record's `shown_id` (`tabular_id`).
///
/// The errors are the CLI's texts, in the CLI's order. A subject's error fails here, as the CLI
/// reads every subject before any query. The query's records are those that the CLI's query
/// batches read before a reader's error (a refused id under `-parse_deflines`, a
/// line that is not plausible data), and the error is kept with the query handle (`QueryEnd`): the
/// run meets it in the batch that reads the record, after the reports of the batches before, as
/// the CLI does (review of line WQA's D7, L1, 2026-11-19; line WQA's D10). The reader has NCBI's
/// data loaders on or off as the argv's registry sets them (`run::data_loaders`: `[BLAST]
/// DATA_LOADERS` of `-conffile`). The scans come first: the reader's refusals, as in `register`.
/// A scan that fails gives the error of the reading when the reading fails or ends with an error
/// (the CLI fails with that error, whatever the scan found), and its own error otherwise; where the
/// scan refused a record (a Seq-id first line, a record longer than LOSAT reads), the reading stops
/// before that record, as the CLI's reader does there (line WQA's D13, 2026-11-20). A subject
/// without records ends the run with NCBI's `Empty CBlastQueryVector` before the query is read, as
/// it ends the CLI (`register` registers it, and the run gives the error).
///
/// A run of `-db` (`run::searches_database`) has no subject input: its subject bytes must be empty,
/// the query is read alone (with the ids of its deflines and the argv's data loaders), and the subject handle is 0, with `null`
/// for the subject in the JSON (line WQA D12a, 2026-11-20).
///
/// The run of an argv whose search strategy file fails to import ends at the import, at the start
/// of its run, before it reads any input (`run::import_failure`): where the command line's run
/// writes the error archive (`Failure::has_output`) nothing is read (`register_unread`); without
/// one the import's error is the error here, as in `validate`.
pub fn register_inputs(
    words: &[&str],
    query: &[u8],
    subject: &[u8],
) -> Result<(u32, u32, String), String> {
    // An import that fails with an output (the error archive) reads no input; without one it is
    // the argv's error (`parse_imported`), as in `validate`.
    if crate::run::import_failure(words).is_some_and(|failure| failure.has_output()) {
        return register_unread(words);
    }
    let (program, command, supplied) = crate::run::parse_imported(words)?;
    // The handles belong to the argv's program, whose run takes them (`losat_web2_run`); the
    // records are read as the program of the arguments reads them (with a search strategy of
    // another program that the argv's runs, the strategy's).
    let owner = Program::parse(words.first().copied().unwrap_or(""))?;
    let database = crate::run::searches_database(words);
    let file_query = crate::run::has_file_query(words);
    if database && !subject.is_empty() {
        return Err("a run of -db has no subject input: give no subject bytes".to_string());
    }
    if file_query && !query.is_empty() {
        return Err(
            "a run of -in_pssm or -in_msa has no FASTA query input: give no query bytes"
                .to_string(),
        );
    }
    if database && file_query {
        return Ok((0, 0, "{\"query\":null,\"subject\":null}".to_string()));
    }
    let data_loaders = crate::run::data_loaders(words)?;
    // An argv with `-import_search_strategy` takes the inputs that the strategy carries and the
    // argv does not override (`Supplied`), in place of the bytes that the host gives for them (it
    // gives none: the argv has no `-query` or `-subject` of its own).
    let texts = supplied.as_ref().map(Supplied::take).transpose()?;
    let (query, subject) = match &texts {
        Some(texts) => (
            if texts.queries.is_empty() {
                query
            } else {
                &texts.queries
            },
            if texts.subjects.is_empty() {
                subject
            } else {
                &texts.subjects
            },
        ),
        None => (query, subject),
    };
    let read = |query: &[u8], subject: &[u8]| {
        losat::web_adapter::read_search_inputs(
            program.api(),
            &command,
            Some(crate::run::record_files(words)),
            data_loaders,
            query,
            subject,
        )
        .map_err(|error| String::from_utf8_lossy(&error.text()).into_owned())
    };
    // The errors of the subjects and of the queries, each in the form of a run's error, with what
    // the run of an imported strategy writes before them.
    let subject_error = |error| crate::run::input_error(&command, false, error);
    let query_error = |error| crate::run::input_error(&command, true, error);
    let parse_deflines = losat::web_adapter::parse_deflines_of(&command);
    // The reader of a run of `-db`, whose query `read_search_inputs` reads with it too
    // (`database_of`, which counts rpsblast's and rpstblastn's database too; not `database`, the
    // run's lack of a subject input).
    let reads_database = losat::web_adapter::database_of(&command);
    let scan = |role: u32| {
        let bytes = if role == ROLE_QUERY { query } else { subject };
        scan::scan_ncbi(
            bytes,
            input_config(program, role, data_loaders, parse_deflines, reads_database),
        )
    };
    // A database is read by the run, not here: its subject scan is empty and is not checked.
    let subject_scan = if database {
        Ok(scan::Scanned {
            records: Vec::new(),
            stop: None,
        })
    } else {
        scan(ROLE_SUBJECT)
    };
    if !database
        && subject_scan
            .as_ref()
            .is_ok_and(|scanned| scanned.records.is_empty() && scanned.stop.is_none())
    {
        return Err(subject_error(empty_query_vector()));
    }
    let query_scan = if file_query {
        Ok(scan::Scanned {
            records: Vec::new(),
            stop: None,
        })
    } else {
        scan(ROLE_QUERY)
    };
    let (subject_scan, query_scan) = match (subject_scan, query_scan) {
        (Ok(subject_scan), Ok(query_scan)) => (subject_scan, query_scan),
        (Err(scan::ScanError::Refused { message, record }), _) => {
            // The CLI reads the subjects whole first: the query is not read.
            return Err(subject_error(
                read(b"", &subject[..record as usize])
                    .err()
                    .unwrap_or(message),
            ));
        }
        (Ok(_), Err(scan::ScanError::Refused { message, record })) => {
            // The query records before the refused one: an error that ends them comes first.
            return Err(match read(&query[..record as usize], subject) {
                Err(error) => subject_error(error),
                Ok(records) => query_error(match records.query_end {
                    QueryEnd::Error(error) => {
                        let text = losat::web_adapter::query_error_text(&error);
                        String::from_utf8_lossy(&text).into_owned()
                    }
                    QueryEnd::Input | QueryEnd::BlankLines => message,
                }),
            });
        }
    };
    let records = read(query, subject).map_err(subject_error)?;
    let id_scope = input_id_scope(&records);
    let losat::api::InputRecords {
        query: queries,
        query_end,
        subject: subjects,
        ..
    } = records;
    if !file_query {
        check_scan("query", &query_scan, &queries, &query_end)?;
    }
    if !database {
        check_scan("subject", &subject_scan, &subjects, &QueryEnd::Input)?;
    }
    let run: Vec<String> = words.iter().map(|word| word.to_string()).collect();
    let mut store = store().lock().expect("input store");
    let query_handle = if file_query { 0 } else { store.next_handle()? };
    let subject_handle = if database { 0 } else { store.next_handle()? };
    let mut response = String::from("{\"query\":");
    let shown = |role: u32| Some((role, reader_of(program, role).1));
    if file_query {
        response.push_str("null");
    } else {
        write_records(
            &mut response,
            query_handle,
            &query_scan.records,
            &queries,
            &query_end,
            shown(ROLE_QUERY),
        );
    }
    response.push_str(",\"subject\":");
    if database {
        response.push_str("null");
    } else {
        write_records(
            &mut response,
            subject_handle,
            &subject_scan.records,
            &subjects,
            &QueryEnd::Input,
            shown(ROLE_SUBJECT),
        );
    }
    response.push('}');
    let inputs = [
        (query_handle, ROLE_QUERY, queries, query_end),
        (subject_handle, ROLE_SUBJECT, subjects, QueryEnd::Input),
    ];
    for (handle, role, records, end) in inputs.into_iter().filter(|(handle, ..)| *handle != 0) {
        store.entries.insert(
            handle,
            Registered {
                role,
                program: owner,
                records,
                end,
                deflines: Vec::new(),
                run: Some(run.clone()),
                data_loaders,
                parse_deflines,
                id_scope: id_scope.clone(),
            },
        );
    }
    Ok((query_handle, subject_handle, response))
}

/// `register_inputs` of an argv whose run reads no input, as its search strategy file fails to
/// import (`run::import_failure`): the host's bytes are not read, and the two handles of the argv's
/// program hold no records for that run.
fn register_unread(words: &[&str]) -> Result<(u32, u32, String), String> {
    let owner = Program::parse(words.first().copied().unwrap_or(""))?;
    let data_loaders = crate::run::data_loaders(words)?;
    let run: Vec<String> = words.iter().map(|word| word.to_string()).collect();
    let mut store = store().lock().expect("input store");
    let mut handles = [0; 2];
    let mut response = String::from("{");
    for (index, (role, name)) in [(ROLE_QUERY, "query"), (ROLE_SUBJECT, "subject")]
        .into_iter()
        .enumerate()
    {
        let handle = store.next_handle()?;
        handles[index] = handle;
        if index > 0 {
            response.push(',');
        }
        let _ = write!(response, "\"{name}\":");
        let shown = Some((role, reader_of(owner, role).1));
        write_records(&mut response, handle, &[], &[], &QueryEnd::Input, shown);
        store.entries.insert(
            handle,
            Registered {
                role,
                program: owner,
                records: Vec::new(),
                end: QueryEnd::Input,
                deflines: Vec::new(),
                run: Some(run.clone()),
                data_loaders,
                parse_deflines: false,
                id_scope: None,
            },
        );
    }
    response.push('}');
    Ok((handles[0], handles[1], response))
}

/// Fails unless the index scan found the reader's records: for each record the same ID, length and
/// residue counts (the stored residues upper-cased; plan TD-8) and the same number, or where the
/// reader's error ended the records (`end`), at least as many: the scan's records past an error
/// that it does not meet (an id under `-parse_deflines`), before its own stop (`Scanned::stop`)
/// or without one, and as many where the scan met the reader's own error. A reader that stops
/// where the scan reads on has no error (review M1, 2026-11-20).
fn check_scan(
    role: &str,
    scanned: &scan::Scanned,
    records: &[FastaRecord],
    end: &QueryEnd,
) -> Result<(), String> {
    let stopped = matches!(end, QueryEnd::Error(_));
    let count = match (stopped, &scanned.stop) {
        (true, _) => scanned.records.len() >= records.len(),
        (false, Some(_)) => false,
        (false, None) => scanned.records.len() == records.len(),
    };
    // A record whose ids the reader read from its defline (`-parse_deflines`) has the title after
    // them: the scan's ID, the defline's first word, is not the title's.
    // `letters` counts only the letters and `*`: the record holds no other byte because the
    // scan's length, the sum of its counts, is the record's length too.
    let mut tally = scan::Tally::new();
    let mut agrees = |scan: &scan::ScanRecord, record: &FastaRecord| {
        (record.believed().is_some() || scan.id == record_id(record.title()))
            && scan.length == record.seq().len() as u64
            && scan.residue_counts == tally.letters(record.seq())
    };
    if !count
        || scanned
            .records
            .iter()
            .zip(records)
            .any(|(scan, record)| !agrees(scan, record))
    {
        return Err(format!(
            "the index scan of the {role} FASTA disagrees with the reader"
        ));
    }
    Ok(())
}

pub fn release(handle: u32) -> Result<(), String> {
    store()
        .lock()
        .expect("input store")
        .entries
        .remove(&handle)
        .map(|_| ())
        .ok_or_else(|| format!("unknown input handle {handle}"))
}

/// Calls `work` with the records of a query handle and a subject handle registered for
/// `program`, for the run of the argv `words`. The run writes the BLAST archive, as its argv's own
/// output or besides it (stream 13), and maybe a search strategy file (`run::record_files`), so
/// every record of `register` has a source while `work` runs, as the CLI's reader gives each record
/// when the run writes either (`ReaderConfig::with_defline`): its defline where `>` and the title
/// do not give it (`read_deflines`), and a record that a range cuts keeps its whole letters for the
/// Bioseq of the archive and of the strategy's request (`FastaRecord::cut`, `archive_letters`).
/// Afterwards the records have no source again: between runs the store holds the deflines that the
/// titles do not give, and none for the others.
///
/// The handles of `register_inputs` are the inputs of the run of their argv alone, both of them,
/// and the records are as its reader gave them; a run that reads the ids of the deflines
/// (`run::inputs_together`) takes no other: its report would be that of a search without the option.
/// A run with NCBI's data loaders on (`data_loaders`, `run::data_loaders` of the argv) takes no
/// records read with them off, which may hold a first line that its reader refuses as a Seq-id
/// (line WQA's D13 and D16, 2026-11-20); `None` where the argv's start fails, which fails the run.
/// `work` takes the query's end with its records (`Registered::end`), and the ids of the reading
/// of both handles (`Registered::id_scope`) when they hold the same, from one `register_inputs`:
/// a run of the handles of two readings of the argv is refused, as a run of one of them with a
/// handle of `register` is; a run of one handle (`-db`, `-in_pssm`, `-in_msa`) gets none.
///
/// A run of `-db` (`run::searches_database`) takes the subject handle 0: the engine reads the
/// database, and `work` gets no subject records (line WQA D12a, 2026-11-20).
pub fn with_inputs<R>(
    program: Program,
    query: u32,
    subject: u32,
    words: &[&str],
    data_loaders: Option<bool>,
    work: impl FnOnce(&[FastaRecord], &QueryEnd, &[FastaRecord], Option<&Arc<IdScope>>) -> R,
) -> Result<R, String> {
    let database = crate::run::searches_database(words);
    let file_query = crate::run::has_file_query(words);
    if database && subject != 0 {
        return Err(format!(
            "a run of -db takes no subject handle: give 0, not {subject}"
        ));
    }
    if file_query && query != 0 {
        return Err(format!(
            "a run of -in_pssm or -in_msa takes no query handle: give 0, not {query}"
        ));
    }
    if database && file_query {
        return Ok(work(&[], &QueryEnd::Input, &[], None));
    }
    let mut store = store().lock().expect("input store");
    let roles = [
        (query, ROLE_QUERY, "query"),
        (subject, ROLE_SUBJECT, "subject"),
    ];
    // A run of -db has no subject (handle 0); a run of -in_pssm/-in_msa has no query (handle 0).
    for &(handle, role, name) in roles.iter().filter(|(_, role, _)| {
        !(database && *role == ROLE_SUBJECT || file_query && *role == ROLE_QUERY)
    }) {
        let entry = store
            .entries
            .get(&handle)
            .filter(|entry| entry.role == role)
            .ok_or_else(|| format!("{handle} is not a registered {name} handle"))?;
        if entry.program != program {
            return Err(format!(
                "{name} handle {handle} was registered for {}, not {}",
                entry.program.name(),
                program.name()
            ));
        }
        if data_loaders == Some(true) && !entry.data_loaders {
            return Err(format!(
                "{name} handle {handle} was read with the data loaders off (DATA_LOADERS=none), which this run has on"
            ));
        }
        if entry.parse_deflines && entry.run.is_none() && !crate::run::inputs_together(words) {
            return Err(format!(
                "{name} handle {handle} was read with -parse_deflines, which this run does not have"
            ));
        }
    }
    let read_for = |handle: u32| store.entries[&handle].run.as_deref();
    let query_read = if file_query {
        read_for(subject)
    } else {
        read_for(query)
    };
    let subject_read = if database {
        read_for(query)
    } else {
        read_for(subject)
    };
    let not_read_together = || {
        format!(
            "query handle {query} and subject handle {subject} are not the inputs that register_inputs read for this argv"
        )
    };
    let read_together = match (query_read, subject_read) {
        (None, None) if crate::run::inputs_together(words) => {
            return Err(
                "-parse_deflines needs the inputs of register_inputs, which reads the ids of the deflines"
                    .to_string(),
            )
        }
        (None, None) => false,
        (Some(query_run), Some(subject_run)) if query_run == words && subject_run == words => true,
        _ => return Err(not_read_together()),
    };
    // The ids of the one reading of both handles: two readings of the argv hold two.
    let id_scope = if read_together && !file_query && !database {
        let scope_of = |handle: u32| store.entries[&handle].id_scope.as_ref();
        match (scope_of(query), scope_of(subject)) {
            (None, None) => None,
            (Some(query_ids), Some(subject_ids)) if Arc::ptr_eq(query_ids, subject_ids) => {
                Some(Arc::clone(query_ids))
            }
            _ => return Err(not_read_together()),
        }
    } else {
        None
    };
    let whole = !read_together && crate::run::record_files(words).keeps_deflines();
    let mut handles: Vec<u32> = Vec::with_capacity(2);
    if !file_query {
        handles.push(query);
    }
    if !database {
        handles.push(subject);
    }
    if whole {
        set_sources(&mut store, &handles, true);
    }
    let empty_end = QueryEnd::Input;
    let (queries, query_end): (&[FastaRecord], &QueryEnd) = if file_query {
        (&[], &empty_end)
    } else {
        let entry = &store.entries[&query];
        (&entry.records, &entry.end)
    };
    let subjects: &[FastaRecord] = if database {
        &[]
    } else {
        &store.entries[&subject].records
    };
    let result = work(queries, query_end, subjects, id_scope.as_ref());
    if whole {
        set_sources(&mut store, &handles, false);
    }
    Ok(result)
}

/// Gives every record of `handles` a source with its kept defline (`give`), or takes the sources
/// back.
fn set_sources(store: &mut Store, handles: &[u32], give: bool) {
    for &handle in handles {
        let entry = store.entries.get_mut(&handle).expect("a registered handle");
        let mut kept = entry.deflines.iter().peekable();
        for (index, record) in entry.records.iter_mut().enumerate() {
            record.source = give.then(|| {
                let defline = kept
                    .next_if(|(at, _)| *at == index)
                    .map(|(_, defline)| defline.to_vec())
                    .unwrap_or_default();
                Box::new(RecordSource {
                    defline,
                    ..RecordSource::default()
                })
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// NCBI's text in LOSAT's words (`losat::web_adapter::losat_text`): the tests state what NCBI
    /// writes and compare it with what LOSAT writes.
    fn ncbi_in_losat_words(ncbi: &str) -> String {
        losat::web_adapter::losat_text(ncbi).into_owned()
    }

    // `register` stops when the scan and the reader disagree on the records.
    #[test]
    fn a_scan_that_disagrees_with_the_reader_fails_register() {
        let bytes = b">a one\nACGT\n>b\nGG\n";
        let records = read_all(
            &mut FastaInputSource::from_bytes(bytes, ReaderConfig::query("BLASTN", false, true)),
            &mut |_| Ok(()),
        )
        .unwrap();
        let scanned =
            scan::scan_ncbi(bytes, reader_config(Program::Blastn, ROLE_QUERY, true)).unwrap();
        let input = QueryEnd::Input;
        assert!(check_scan("query", &scanned, &records, &input).is_ok());

        let mut fewer = scanned.clone();
        fewer.records.truncate(1);
        assert!(check_scan("query", &fewer, &records, &input).is_err());
        let mut renamed = scanned.clone();
        renamed.records[1].id = "c".to_string();
        assert!(check_scan("query", &renamed, &records, &input).is_err());
        let mut longer = scanned.clone();
        longer.records[0].length += 1;
        assert!(check_scan("query", &longer, &records, &input).is_err());
        // A count that differs, a letter that the record does not have, and a letter missing.
        for (letter, change) in [(b'A', 1), (b'Z', 1), (b'A', -1i64)] {
            let mut recounted = scanned.clone();
            let mut counts = recounted.records[0].residue_counts.to_counts();
            counts[letter as usize] = counts[letter as usize].saturating_add_signed(change);
            recounted.records[0].residue_counts = scan::ResidueCounts::from_counts(&counts);
            assert_ne!(recounted, scanned);
            assert!(check_scan("query", &recounted, &records, &input).is_err());
        }

        // Where the reader's error ends the records: the records before it, and the scan's stop
        // where the scan meets that error too (line WQA's D10, 2026-11-19).
        let bad = b">a one\nACGT\n>b\nGG\n>c\nACGT%%%%\n";
        let (read, end) = read_query_records(bad, ReaderConfig::query("BLASTN", false, true));
        assert!(matches!(end, QueryEnd::Error(_)));
        let stopped =
            scan::scan_ncbi(bad, reader_config(Program::Blastn, ROLE_QUERY, true)).unwrap();
        assert_eq!(stopped.records, scanned.records);
        assert_eq!(stopped.stop.as_ref().map(|stop| stop.offset), Some(18));
        assert!(check_scan("query", &stopped, &read, &end).is_ok());
        assert!(check_scan("query", &stopped, &read, &input).is_err());
        assert!(check_scan("query", &scanned, &read, &input).is_ok());
        // An error that the scan does not meet: the scan has more records, never fewer.
        assert!(check_scan("query", &scanned, &read[..1], &end).is_ok());
        assert!(check_scan("query", &fewer, &read, &end).is_err());
        let mut stopped_early = stopped.clone();
        stopped_early.records.truncate(1);
        assert!(check_scan("query", &stopped_early, &read[..1], &end).is_ok());
        assert!(check_scan("query", &stopped_early, &read, &end).is_err());
        // The reader's error before the scan's own stop (an id under `-parse_deflines`): the scan
        // has more records (review M1, 2026-11-20).
        assert!(check_scan("query", &stopped, &read[..1], &end).is_ok());
    }

    /// The `records` of a *register* response.
    fn records(program: &str, role: u32, bytes: &[u8]) -> String {
        let (_, response) = register(program, role, true, false, false, bytes).unwrap();
        let at = response.find("\"records\":").unwrap();
        response[at..].to_string()
    }

    // The records are those of NCBI's reader: records without residues, a first record
    // without a defline and invalid residues (skipped with a warning) are read; the title
    // ends at a byte below 0x20; the ID is the title's first word, empty without a title,
    // lossy only in JSON.
    #[test]
    fn register_reads_what_ncbi_reads() {
        assert_eq!(
            records("blastn", ROLE_QUERY, b">q\tt\nACXGU\n"),
            r#""records":[{"index":0,"id":"q","length":4}]}"#
        );
        assert_eq!(
            records("tblastx", ROLE_SUBJECT, b">s0\n>s1 x\nACGT\n"),
            r#""records":[{"index":0,"id":"s0","length":0},{"index":1,"id":"s1","length":4}]}"#
        );
        assert_eq!(
            records("blastp", ROLE_QUERY, b"ACGT\n>x\nAC\n"),
            r#""records":[{"index":0,"id":"","length":4},{"index":1,"id":"x","length":2}]}"#
        );
        // BLASTX reads a nucleotide query (X is not a nucleotide letter) and protein subjects.
        assert_eq!(
            records("blastx", ROLE_QUERY, b">q\nACXGU\n"),
            r#""records":[{"index":0,"id":"q","length":4}]}"#
        );
        assert_eq!(
            records("blastx", ROLE_SUBJECT, b">s\nACXGU\n"),
            r#""records":[{"index":0,"id":"s","length":5}]}"#
        );
        assert_eq!(
            records("tblastn", ROLE_SUBJECT, b"\n>\xff\xfe a\nACGT\n"),
            "\"records\":[{\"index\":0,\"id\":\"\u{fffd}\u{fffd}\",\"length\":4}]}"
        );
        // White space only: no record (`Query is Empty!` at run time); comment lines only:
        // no record, and the run's `Empty CBlastQueryVector` (a subject without records; a
        // query whose first batch has none, `QueryEnd::BlankLines`, line WQA's D10, 2026-11-19).
        assert_eq!(
            records("blastn", ROLE_QUERY, b" \n\t\n"),
            r#""records":[]}"#
        );
        assert_eq!(
            records("blastp", ROLE_SUBJECT, b";c\n\n"),
            r#""records":[]}"#
        );
        assert_eq!(records("blastp", ROLE_QUERY, b";c\n\n"), r#""records":[]}"#);
    }

    // A `>?` gap line and the lines that NCBI's line reader joins are read as the CLI reads them,
    // where the scan refused them (line WQA's D13 (a) and (b), 2026-11-20): the gap's letters are
    // the record's (N for nucleotide input, X for protein input).
    #[test]
    fn register_reads_gap_lines_and_joined_lines() {
        assert_eq!(
            records("blastn", ROLE_SUBJECT, b">s\nACGT\n>?10\nACGT\n"),
            r#""records":[{"index":0,"id":"s","length":18}]}"#
        );
        assert_eq!(
            records("blastp", ROLE_QUERY, b">?5\nMKT\n>p\n>?unk3\nAC\n"),
            r#""records":[{"index":0,"id":"","length":8},{"index":1,"id":"p","length":5}]}"#
        );
        // The fixtures of NCBI's line reader whose lines it joins (`LOSAT/tests/fixtures/fasta_input`,
        // which the CLI reads as NCBI BLAST+ 2.17.0 does): `register` checks the scan's records
        // against the reader's.
        let fixtures = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../LOSAT/tests/fixtures/fasta_input"
        );
        for (name, program, role) in [
            ("eol_lfcr.q.nuc.fa", "blastn", ROLE_QUERY),
            ("eol_lfcr_defline.s.prot.faa", "blastp", ROLE_SUBJECT),
            ("eol_mixed_lf_cr.q.nuc.fa", "tblastx", ROLE_QUERY),
            ("eol_mixed_crlf_cr.s.prot.faa", "blastx", ROLE_SUBJECT),
            ("eol_mixed_lf_crlf_cr.q.prot.faa", "tblastn", ROLE_QUERY),
        ] {
            let bytes = std::fs::read(format!("{fixtures}/{name}")).unwrap();
            let (handle, _) = register(program, role, true, false, false, &bytes)
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            release(handle).unwrap();
        }
        // A CR line end that NCBI's line reader joins to the `!` line after it, in a file of LF line ends,
        // within a record of six lines, which the scan refused ("NCBI BLAST+ reads two of its lines as one");
        // the CLI drops the joined line's residues (210 of 240 letters).
        assert_eq!(
            records(
                "blastn",
                ROLE_QUERY,
                b">q\nAAAAAAAAAA\nCCCCCCCCCC\r!x\nGGGGGGGGGG\nTTTTTTTTTT\nACGTA\n"
            ),
            records(
                "blastn",
                ROLE_QUERY,
                b">q\nAAAAAAAAAA\nCCCCCCCCCC\nTTTTTTTTTT\nACGTA\n"
            ),
        );
        let joined = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/d13/joined.nuc.fa"
        );
        assert_eq!(
            records("blastn", ROLE_SUBJECT, &std::fs::read(joined).unwrap()),
            r#""records":[{"index":0,"id":"q1","length":210}]}"#
        );
    }

    // The reader's error with the CLI's text, and its refusals in the CLI's words, not LOSAT Web's
    // (line WQA's D13 (c), 2026-11-20); with the data loaders off (`DATA_LOADERS=none`) a first line
    // that may be a Seq-id is data, as the CLI reads it (D16).
    #[test]
    fn register_refuses_what_the_cli_refuses_in_its_words() {
        let seq_id = register(
            "tblastx",
            ROLE_QUERY,
            true,
            false,
            false,
            b"AB123456\nACGT\n",
        )
        .unwrap_err();
        assert_eq!(
            seq_id,
            "the first line of the query (\"AB123456\") is not a defline and may be a sequence identifier that NCBI BLAST+ fetches through a data loader (from GenBank or a BLAST database), which is not supported by LOSAT's TBLASTX (start the query with a '>' defline, or set DATA_LOADERS=none in the [BLAST] section of .ncbirc)"
        );
        let subject = register(
            "blastp",
            ROLE_SUBJECT,
            true,
            false,
            false,
            b"2HHB\nMKTAYIAKQR\n",
        )
        .unwrap_err();
        assert!(
            subject.contains("the first line of the subject (\"2HHB\")")
                && subject.contains("LOSAT's BLASTP"),
            "{subject}"
        );
        let (handle, response) = register(
            "blastp",
            ROLE_SUBJECT,
            false,
            false,
            false,
            b"2HHB\nMKTAYIAKQR\n",
        )
        .unwrap();
        assert!(
            response.ends_with(r#""records":[{"index":0,"id":"","length":13}]}"#),
            "{response}"
        );
        release(handle).unwrap();
        // A subject's reader error fails `register`; a query's ends its records, and a run meets it
        // in its batch (line WQA's D10, 2026-11-19): the response says it.
        let cli = ncbi_in_losat_words("BLAST query error: CFastaReader: Near line 4, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.");
        let bad = b">p\nMKV\n>q\n1234567890123456789012345\n>r\nMKV\n";
        assert_eq!(
            register("blastp", ROLE_SUBJECT, true, false, false, bad).unwrap_err(),
            cli
        );
        let (handle, response) = register("blastp", ROLE_QUERY, true, false, false, bad).unwrap();
        assert_eq!(
            &response[response.find("\"records\":").unwrap()..],
            format!(r#""records":[{{"index":0,"id":"p","length":3}}],"reader_error":"{cli}"}}"#)
        );
        release(handle).unwrap();
        // With the loaders off the reader's check of the data line ends the records, as the CLI's:
        // a subject's fails `register`, a query's is its first record's error.
        let data = ncbi_in_losat_words("BLAST query error: CFastaReader: Near line 1, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.");
        assert_eq!(
            register(
                "blastn",
                ROLE_SUBJECT,
                false,
                false,
                false,
                b"NM_000518.5\n"
            )
            .unwrap_err(),
            data
        );
        let (handle, response) =
            register("blastn", ROLE_QUERY, false, false, false, b"NM_000518.5\n").unwrap();
        assert!(
            response.ends_with(&format!(r#""records":[],"reader_error":"{data}"}}"#)),
            "{response}"
        );
        release(handle).unwrap();
    }

    // A run reads its inputs with the data loaders that its registry sets (`-conffile` with
    // `[BLAST] DATA_LOADERS=none`; line WQA's D16, 2026-11-20): `register_inputs` reads such a first
    // line as data, and a run with them on takes no records read with them off.
    #[test]
    fn a_run_reads_with_the_data_loaders_of_its_registry() {
        let registry = b"[BLAST]\nDATA_LOADERS=none\n";
        let file =
            crate::files::begin(crate::files::KIND_REGISTRY, "d16-store.ini", registry.len())
                .unwrap();
        crate::files::chunk(file, registry).unwrap();
        crate::files::end(file).unwrap();
        let off = [
            "blastp",
            "-conffile",
            "d16-store.ini",
            "-query",
            "q",
            "-subject",
            "s",
        ];
        let on = [&off[..1], &off[3..]].concat();
        let (query, subject) = (&b"2HHB\nMKTAYIAKQR\n"[..], &b">s\nMKTAYIAKQR\n"[..]);
        assert_eq!(crate::run::data_loaders(&off), Ok(false));
        assert_eq!(crate::run::data_loaders(&on), Ok(true));
        let (query_handle, subject_handle, response) =
            register_inputs(&off, query, subject).unwrap();
        assert!(response.contains(r#""length":13"#), "{response}");
        let error = register_inputs(&on, query, subject).unwrap_err();
        assert!(
            error.contains("the first line of the query (\"2HHB\")"),
            "{error}"
        );
        release(query_handle).unwrap();
        release(subject_handle).unwrap();
        let (query_handle, _) = register("blastp", ROLE_QUERY, false, false, false, query).unwrap();
        let (subject_handle, _) =
            register("blastp", ROLE_SUBJECT, false, false, false, subject).unwrap();
        let plain = ["blastp", "-query", "q", "-subject", "s"];
        let refused = with_inputs(
            Program::Blastp,
            query_handle,
            subject_handle,
            &plain,
            Some(true),
            |_, _, _, _| (),
        )
        .unwrap_err();
        assert!(
            refused.contains("read with the data loaders off"),
            "{refused}"
        );
        assert!(with_inputs(
            Program::Blastp,
            query_handle,
            subject_handle,
            &plain,
            Some(false),
            |_, _, _, _| ()
        )
        .is_ok());
        release(query_handle).unwrap();
        release(subject_handle).unwrap();
    }

    // The handles of `register_inputs` are the inputs of the run of their argv alone, and a run with
    // `-parse_deflines` takes no others (line WQA's sweep, D7, 2026-11-19): handles of `register`
    // would bring records without the ids, a mix would pair inputs read apart, also the handles of
    // two readings of the argv, whose ids are two (line RG-XT item X7-6). The run of one reading
    // gets the ids of that reading.
    #[test]
    fn inputs_read_together_belong_to_their_argv() {
        let words = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
        // Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
        let (query_bytes, subject_bytes) =
            (b">gb|AB000001.1| q\nMKTAYIAKQR\n", b">s1 t\nMKTAYIAKQR\n");
        let (query, subject, response) =
            register_inputs(&words, query_bytes, subject_bytes).unwrap();
        assert!(
            response.contains(r#""id":"gb|AB000001.1|","length":10,"shown_id":"AB000001.1""#),
            "{response}"
        );
        assert!(
            response.contains(r#""id":"s1","length":10,"shown_id":"s1""#),
            "{response}"
        );
        let ids = |queries: &[FastaRecord],
                   _: &QueryEnd,
                   subjects: &[FastaRecord],
                   id_scope: Option<&Arc<IdScope>>| {
            (
                queries[0].believed().is_some(),
                subjects[0].believed().is_some(),
                id_scope.is_some(),
            )
        };
        assert_eq!(
            with_inputs(Program::Blastp, query, subject, &words, Some(true), ids),
            Ok((true, true, true))
        );
        let (again_query, again_subject, _) =
            register_inputs(&words, query_bytes, subject_bytes).unwrap();
        for (query, subject) in [(query, again_subject), (again_query, subject)] {
            let error = with_inputs(
                Program::Blastp,
                query,
                subject,
                &words,
                Some(true),
                |_, _, _, _| (),
            )
            .unwrap_err();
            assert_eq!(
                error,
                format!(
                    "query handle {query} and subject handle {subject} are not the inputs that register_inputs read for this argv"
                )
            );
        }
        release(again_query).unwrap();
        release(again_subject).unwrap();
        let other = [
            "blastp",
            "-query",
            "q",
            "-subject",
            "s",
            "-parse_deflines",
            "-seg",
            "yes",
        ];
        let error = with_inputs(
            Program::Blastp,
            query,
            subject,
            &other,
            Some(true),
            |_, _, _, _| (),
        )
        .unwrap_err();
        assert!(
            error.contains("are not the inputs that register_inputs read for this argv"),
            "{error}"
        );
        let (plain_query, _) =
            register("blastp", ROLE_QUERY, true, false, false, query_bytes).unwrap();
        let (plain_subject, _) =
            register("blastp", ROLE_SUBJECT, true, false, false, subject_bytes).unwrap();
        let mixed = with_inputs(
            Program::Blastp,
            plain_query,
            subject,
            &words,
            Some(true),
            |_, _, _, _| (),
        )
        .unwrap_err();
        assert!(
            mixed.contains("are not the inputs that register_inputs read for this argv"),
            "{mixed}"
        );
        assert_eq!(
            with_inputs(Program::Blastp, plain_query, plain_subject, &words, Some(true), |_, _, _, _| ()).unwrap_err(),
            "-parse_deflines needs the inputs of register_inputs, which reads the ids of the deflines"
        );
        // Without the option the handles of `register` are the inputs, as before.
        let plain = &words[..5];
        assert!(with_inputs(
            Program::Blastp,
            plain_query,
            plain_subject,
            plain,
            Some(true),
            |_, _, _, _| ()
        )
        .is_ok());
        for handle in [query, subject, plain_query, plain_subject] {
            release(handle).unwrap();
        }
    }

    // Under `-parse_deflines` the reader's error can come before the scan's own stop (review M1,
    // 2026-11-20): a refused Seq-id (`blastp -parse_deflines`: "Error: the query Seq-id gim|1 ...
    // is a Geninfo import id" on the command line), or a first record without a defline, before a
    // line that the scan stops at too. The inputs register with the reader's error, as the command
    // line ends there. A query `gnl|BL_ORD_ID|1` of a `-subject` run is kept (line WQA-AR item
    // D76-QORD, 2026-12-25: NCBI's scope of a `-subject` run has no database loader), and the
    // reader's error is then that of the later line the scan stops at.
    #[test]
    fn the_readers_error_can_come_before_the_scans_stop() {
        let words = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
        let subject = b">s1\nMKVLAAGIVA\n";
        let cases: [(&[u8], &str, usize); 3] = [
            (
                b">p1\nMKVLAAGIVA\n>gim|1\nMKVLAAGIVA\n>bad\nMKVL%%%%\n",
                "is a Geninfo import id",
                1,
            ),
            (
                b">p1\nMKVLAAGIVA\n>gnl|BL_ORD_ID|1\nMKVLAAGIVA\n>bad\nMKVL%%%%\n",
                "Near line 6",
                2,
            ),
            (
                b"MKVLAAGIVA\n>p2\nMKVLAAGIVA\n>bad\nMKVL%%%%\n",
                "doesn't start with a defline",
                0,
            ),
        ];
        for (query, message, read) in cases {
            let scanned =
                scan::scan_ncbi(query, reader_config(Program::Blastp, ROLE_QUERY, true)).unwrap();
            assert_eq!(scanned.records.len(), 2);
            assert!(scanned.stop.is_some());
            let (query_handle, subject_handle, response) =
                register_inputs(&words, query, subject).unwrap();
            assert!(response.contains(message), "{response}");
            let read_records =
                |queries: &[FastaRecord], end: &QueryEnd, _: &[FastaRecord], _: Option<&_>| {
                    (queries.len(), matches!(end, QueryEnd::Error(_)))
                };
            assert_eq!(
                with_inputs(
                    Program::Blastp,
                    query_handle,
                    subject_handle,
                    &words,
                    Some(true),
                    read_records
                ),
                Ok((read, true))
            );
            for handle in [query_handle, subject_handle] {
                release(handle).unwrap();
            }
        }
    }

    // The input check reads a query as the run reads it (line WQA-AR item D76-QORD, 2026-12-25;
    // review r1 M1): `register` with the reader settings of a run of `-subject` (`database` 0)
    // keeps a query `gnl|BL_ORD_ID|7` under `-parse_deflines`, as `register_inputs` and the
    // command line do (NCBI adds the database's data loader for `-db` only); with those of a run
    // of `-db` (`database` 1) the reader refuses it, as the run of `-db` does. The scan lists every
    // record with either reader, and the reader of a subject has no such refusal.
    #[test]
    fn the_input_check_takes_the_runs_database_verdict() {
        let query = b">q1 query\nMKVLAAGIVA\n>gnl|BL_ORD_ID|7 q1 query one\nMKVLAAGIVA\n";
        let (handle, response) = register("blastp", ROLE_QUERY, true, true, false, query).unwrap();
        release(handle).unwrap();
        assert!(
            response.ends_with(r#""records":[{"index":0,"id":"q1","length":10},{"index":1,"id":"gnl|BL_ORD_ID|7","length":10}]}"#),
            "{response}"
        );
        let words = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
        let (query_handle, subject_handle, together) =
            register_inputs(&words, query, b">s1\nMKVLAAGIVA\n").unwrap();
        for handle in [query_handle, subject_handle] {
            release(handle).unwrap();
        }
        assert!(
            together.contains(r#"{"index":1,"id":"gnl|BL_ORD_ID|7","length":10,"shown_id":"#),
            "{together}"
        );
        assert!(!together.contains("reader_error"), "{together}");
        let (handle, refused) = register("blastp", ROLE_QUERY, true, true, true, query).unwrap();
        release(handle).unwrap();
        assert!(
            refused.contains(r#""records":[{"index":0,"id":"q1","length":10}"#),
            "{refused}"
        );
        assert!(
            refused.contains(
                "the query Seq-id gnl|BL_ORD_ID|7 of -parse_deflines names a database ordinal"
            ),
            "{refused}"
        );
        for database in [false, true] {
            let config = input_config(Program::Blastp, ROLE_QUERY, true, true, database);
            let scanned = scan::scan_ncbi(query, config).unwrap();
            assert_eq!(
                (scanned.records.len(), scanned.stop),
                (2, None),
                "{database}"
            );
            let (handle, subject) =
                register("blastp", ROLE_SUBJECT, true, true, database, query).unwrap();
            release(handle).unwrap();
            assert!(!subject.contains("reader_error"), "{subject}");
        }
    }

    // Under `-parse_deflines`, a Seq-id that names the other molecule is read with that molecule's
    // alphabet (line RG-XT item X7-5): `check_scan` accepts the resulting length and counts, and
    // the response reports the reader's length.
    #[test]
    fn other_molecule_parse_deflines_registers_with_readers_length() {
        let bp_words = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
        let (qh, sh, resp) = register_inputs(
            &bp_words,
            b">p1\nMKVLAAGIVA\n",
            b">gnl|TI|12345 trace\nMKVLEFAAGIVA\n",
        )
        .unwrap();
        // M, K, V, A, A, G, V, A kept (8); L, E, F, I dropped by nucleotide alphabet.
        assert!(resp.contains(r#""length":8"#), "blastp: {resp}");
        release(qh).unwrap();
        release(sh).unwrap();

        let bn_words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
        let (qh, sh, resp) = register_inputs(
            &bn_words,
            b">n1\nACGTACGT\n",
            b">sp|P99995.1|NAME_W\nACGEFLPQ\n",
        )
        .unwrap();
        // All 8 letters kept by protein alphabet; E, F, L, P, Q become N.
        assert!(resp.contains(r#""length":8"#), "blastn: {resp}");
        release(qh).unwrap();
        release(sh).unwrap();

        // Protein-only letters on the first data line of a protein-named nucleotide record fill
        // `m_SeqData`, so a later non-plausible line skips `CheckDataLine` (NCBI exit 0).
        let (qh, sh, resp) = register_inputs(
            &bn_words,
            b">sp|P99995.1|NAME_W\nEEEEEE\n%%%%%%\n",
            b">sp|P99996.1|NAME_S\nEEEEEE\n%%%%%%\n",
        )
        .unwrap();
        assert!(resp.contains(r#""length":6"#), "{resp}");
        assert!(!resp.contains("reader_error"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();

        // Conversely, a nucleotide-named protein record drops `EEEEEE` (`m_SeqData` stays empty),
        // so `%%%%%%` triggers `CheckDataLine` (subject fails registration; query records error).
        let bad_ti = b">gnl|TI|12345 trace\nEEEEEE\n%%%%%%\n";
        assert!(register_inputs(&bp_words, b">p1\nMKVLAAGIVA\n", bad_ti).is_err());
        let (qh, sh, resp) = register_inputs(&bp_words, bad_ti, b">p1\nMKVLAAGIVA\n").unwrap();
        assert!(resp.contains("doesn't look like plausible data"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();
    }

    // Finding 2 (line RG-XT item X7-5 round R1): with `-parse_deflines`, the index scan stops at
    // `CheckDataLine` exactly where NCBI's reader stops for every Seq-id class (local/no-molecule,
    // same-molecule, other-molecule in nucleotide and protein programs), and without
    // `-parse_deflines` keeps the program-alphabet scan. Also checks R0's `s_sp_nucx_bn.fa` and
    // `s_ti_prot.fa` against the engine's reader.
    #[test]
    fn parse_deflines_scan_matches_reader_stops_and_lengths() {
        let local_junk = b">n1\nEEEEEE\n%%%%%%\n";
        let ti_junk = b">gnl|TI|1\nEEEEEE\n%%%%%%\n";
        let bp_ti_junk = b">gnl|TI|12400\nEEEEEE\n%%%%%%\n";
        let sp_junk = b">sp|P99987.1|NAME_J\nEEEEEE\n%%%%%%\n";

        let bn_words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
        let bp_words = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];

        // 1. BLASTN local (`>n1`): E dropped -> m_SeqData empty -> CheckDataLine stops on line 3.
        let scanned = scan::scan_ncbi(
            local_junk,
            reader_config(Program::Blastn, ROLE_QUERY, true).with_parse_deflines(true),
        )
        .unwrap();
        assert!(scanned.records.is_empty());
        assert!(scanned
            .stop
            .as_ref()
            .is_some_and(|s| s.message.contains("Near line 3")));
        let (qh, sh, resp) = register_inputs(&bn_words, local_junk, b">s\nACGTACGT\n").unwrap();
        assert!(resp.contains("Near line 3"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();
        assert!(register_inputs(&bn_words, b">q\nACGTACGT\n", local_junk).is_err());

        // 2. BLASTN nucleotide-named (`>gnl|TI|1`): same stop on line 3.
        let scanned = scan::scan_ncbi(
            ti_junk,
            reader_config(Program::Blastn, ROLE_QUERY, true).with_parse_deflines(true),
        )
        .unwrap();
        assert!(scanned.records.is_empty());
        assert!(scanned
            .stop
            .as_ref()
            .is_some_and(|s| s.message.contains("Near line 3")));
        let (qh, sh, resp) = register_inputs(&bn_words, ti_junk, b">s\nACGTACGT\n").unwrap();
        assert!(resp.contains("Near line 3"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();
        assert!(register_inputs(&bn_words, b">q\nACGTACGT\n", ti_junk).is_err());

        // 3. BLASTP nucleotide-named (`>gnl|TI|12400`): E dropped -> stop on line 3 under
        //    `-parse_deflines`; without `-parse_deflines`, protein scan keeps E (length 6, no stop).
        let scanned_pd = scan::scan_ncbi(
            bp_ti_junk,
            reader_config(Program::Blastp, ROLE_QUERY, true).with_parse_deflines(true),
        )
        .unwrap();
        assert!(scanned_pd.records.is_empty());
        assert!(scanned_pd
            .stop
            .as_ref()
            .is_some_and(|s| s.message.contains("Near line 3")));
        let scanned_plain =
            scan::scan_ncbi(bp_ti_junk, reader_config(Program::Blastp, ROLE_QUERY, true)).unwrap();
        assert_eq!(scanned_plain.records.len(), 1);
        assert_eq!(scanned_plain.records[0].length, 6);
        assert!(scanned_plain.stop.is_none());
        let (qh, sh, resp) = register_inputs(&bp_words, bp_ti_junk, b">p\nMKVLAAGIVA\n").unwrap();
        assert!(resp.contains("Near line 3"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();
        assert!(register_inputs(&bp_words, b">p\nMKVLAAGIVA\n", bp_ti_junk).is_err());

        // 4. BLASTN protein-named (`>sp|P99987.1|NAME_J`): E kept as N under `-parse_deflines`
        //    (length 6, no stop); without `-parse_deflines`, nucleotide scan drops E and stops.
        let scanned_pd = scan::scan_ncbi(
            sp_junk,
            reader_config(Program::Blastn, ROLE_QUERY, true).with_parse_deflines(true),
        )
        .unwrap();
        assert_eq!(scanned_pd.records.len(), 1);
        assert_eq!(scanned_pd.records[0].length, 6);
        assert_eq!(scanned_pd.records[0].residue_counts.get(b'N'), 6);
        assert!(scanned_pd.stop.is_none());
        let scanned_plain =
            scan::scan_ncbi(sp_junk, reader_config(Program::Blastn, ROLE_QUERY, true)).unwrap();
        assert!(scanned_plain.records.is_empty());
        assert!(scanned_plain
            .stop
            .as_ref()
            .is_some_and(|s| s.message.contains("Near line 3")));
        let (qh, sh, resp) = register_inputs(&bn_words, sp_junk, sp_junk).unwrap();
        assert!(!resp.contains("reader_error"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();

        // R0's inputs: scan with `-parse_deflines` equals the engine reader's exact lengths and
        // residue counts, while scan without `-parse_deflines` matches the plain reader.
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../LOSAT");
        for (program, path) in [
            (
                Program::Blastn,
                "tests/fasta/outfmt0/pd_mol/s_sp_nucx_bn.fa",
            ),
            (Program::Blastp, "tests/fasta/outfmt0/pd_mol/s_ti_prot.fa"),
        ] {
            let bytes = std::fs::read(format!("{root}/{path}")).unwrap();
            for parse_deflines in [false, true] {
                let config =
                    reader_config(program, ROLE_SUBJECT, true).with_parse_deflines(parse_deflines);
                let scanned = scan::scan_ncbi(&bytes, config).unwrap();
                let records = read_all(
                    &mut FastaInputSource::from_bytes(&bytes, config),
                    &mut |_| Ok(()),
                )
                .unwrap();
                check_scan("subject", &scanned, &records, &QueryEnd::Input).unwrap();
            }
            let plain_lens: Vec<u64> =
                scan::scan_ncbi(&bytes, reader_config(program, ROLE_SUBJECT, true))
                    .unwrap()
                    .records
                    .iter()
                    .map(|r| r.length)
                    .collect();
            let pd_lens: Vec<u64> = scan::scan_ncbi(
                &bytes,
                reader_config(program, ROLE_SUBJECT, true).with_parse_deflines(true),
            )
            .unwrap()
            .records
            .iter()
            .map(|r| r.length)
            .collect();
            assert_ne!(
                plain_lens, pd_lens,
                "{path}: parse_deflines changes lengths"
            );
        }

        // Finding 3: `-parse_deflines` as an option's value (e.g. `-query -parse_deflines`) is
        // not the `-parse_deflines` flag; `register_inputs` reads from the parsed command so scan
        // and reader agree (plain nucleotide length 287, not 300).
        let sp_bytes =
            std::fs::read(format!("{root}/tests/fasta/outfmt0/pd_mol/s_sp_nucx_bn.fa")).unwrap();
        let value_words = ["blastn", "-query", "-parse_deflines", "-subject", "s"];
        let (qh, sh, resp) = register_inputs(&value_words, &sp_bytes, b">s\nACGTACGT\n").unwrap();
        assert!(resp.contains("\"length\":287"), "{resp}");
        release(qh).unwrap();
        release(sh).unwrap();
    }

    // Finding 2 (line RG-XT item X7-5 round R2): `register` with `parse_deflines` gives the same
    // refusal, reader_error and record lengths as `register_inputs`, while `parse_deflines = false`
    // keeps the plain reading; handles registered with `parse_deflines = true` are refused by a
    // plain run.
    #[test]
    fn register_with_parse_deflines_matches_register_inputs() {
        let sp_junk = b">sp|P99987.1|NAME_J\nEEEEEE\n%%%%%%\n";
        let sp_p53 =
            b">sp|P99995.1|X\nMEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP\n";
        let ti_junk = b">gnl|TI|12400\nEEEEEE\n%%%%%%\n";
        let bn = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
        let bp = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
        let nq = b">q\nACGTACGTACGTACGTACGT\n";
        let pq = b">p\nMKVLAAGIVAMKVLAAGIVA\n";

        let reg_ok = |prog: &str, role: u32, pd: bool, bytes: &[u8]| -> String {
            let (h, resp) = register(prog, role, true, pd, false, bytes).unwrap();
            release(h).unwrap();
            resp
        };
        let run_ok = |words: &[&str], q: &[u8], s: &[u8]| -> String {
            let (qh, sh, resp) = register_inputs(words, q, s).unwrap();
            release(qh).unwrap();
            release(sh).unwrap();
            resp
        };

        // Rows 1 & 2: blastn -subject and -query sp_junk — read (length 6, no reader_error) with
        // parse_deflines; without it subject is refused and query ends with reader_error.
        for (role, q, s) in [
            (ROLE_SUBJECT, &nq[..], &sp_junk[..]),
            (ROLE_QUERY, &sp_junk[..], &nq[..]),
        ] {
            let check_resp = reg_ok("blastn", role, true, sp_junk);
            let run_resp = run_ok(&bn, q, s);
            for resp in [&check_resp, &run_resp] {
                assert!(
                    resp.contains(r#""id":"sp|P99987.1|NAME_J","length":6"#)
                        && !resp.contains("reader_error"),
                    "role={role}: {resp}"
                );
            }
        }
        let plain_subj_err =
            register("blastn", ROLE_SUBJECT, true, false, false, sp_junk).unwrap_err();
        assert!(plain_subj_err.contains("Near line 3"), "{plain_subj_err}");
        let plain_query_resp = reg_ok("blastn", ROLE_QUERY, false, sp_junk);
        assert!(
            plain_query_resp.contains(r#""records":[]"#)
                && plain_query_resp.contains("Near line 3"),
            "{plain_query_resp}"
        );

        // Row 3: blastn -subject sp_p53 — length 60 with parse_deflines, length 28 without.
        let p53_check = reg_ok("blastn", ROLE_SUBJECT, true, sp_p53);
        let p53_run = run_ok(&bn, nq, sp_p53);
        assert!(p53_check.contains(r#""length":60"#), "{p53_check}");
        assert!(p53_run.contains(r#""length":60"#), "{p53_run}");
        let p53_plain = reg_ok("blastn", ROLE_SUBJECT, false, sp_p53);
        assert!(p53_plain.contains(r#""length":28"#), "{p53_plain}");

        // Row 4: blastp -subject and -query ti_junk — Near line 3 with parse_deflines, length 6
        // without.
        let ti_subj_err = register("blastp", ROLE_SUBJECT, true, true, false, ti_junk).unwrap_err();
        let ti_run_err = register_inputs(&bp, pq, ti_junk).unwrap_err();
        assert_eq!(ti_subj_err, ti_run_err);
        assert!(ti_subj_err.contains("Near line 3"), "{ti_subj_err}");
        let ti_query_pd = reg_ok("blastp", ROLE_QUERY, true, ti_junk);
        assert!(
            ti_query_pd.contains(r#""records":[]"#) && ti_query_pd.contains("Near line 3"),
            "{ti_query_pd}"
        );
        for role in [ROLE_SUBJECT, ROLE_QUERY] {
            let ti_plain = reg_ok("blastp", role, false, ti_junk);
            assert!(
                ti_plain.contains(r#""length":6"#) && !ti_plain.contains("reader_error"),
                "role={role}: {ti_plain}"
            );
        }

        // A ranged Seq-id (`>x:10-40`) under `-parse_deflines` is accepted by `register` (the
        // archive-only refusal applies only when outfmt 11 is requested).
        let (h, resp) = register(
            "blastn",
            ROLE_SUBJECT,
            true,
            true,
            false,
            b">x:10-40\nACGTACGT\n",
        )
        .unwrap();
        assert!(resp.contains(r#""length":8"#), "{resp}");
        // A handle registered with `parse_deflines = true` cannot enter a plain run.
        let (qh, _) = register("blastn", ROLE_QUERY, true, false, false, nq).unwrap();
        let plain_words = ["blastn", "-query", "q", "-subject", "s"];
        let refused = with_inputs(
            Program::Blastn,
            qh,
            h,
            &plain_words,
            Some(true),
            |_, _, _, _| (),
        )
        .unwrap_err();
        assert!(refused.contains("read with -parse_deflines"), "{refused}");
        release(qh).unwrap();
        release(h).unwrap();
    }

    // Another program's handle cannot bring a record to a run.
    #[test]
    fn a_handle_belongs_to_its_program() {
        let (query, _) =
            register("blastp", ROLE_QUERY, true, false, false, b">q t\nACXGT\n").unwrap();
        let (subject, _) =
            register("blastn", ROLE_SUBJECT, true, false, false, b">s\nACGT\n").unwrap();
        let words = ["blastn", "-query", "q", "-subject", "s"];
        let error = with_inputs(
            Program::Blastn,
            query,
            subject,
            &words,
            Some(true),
            |_, _, _, _| (),
        )
        .unwrap_err();
        assert!(
            error.contains("registered for blastp, not blastn"),
            "{error}"
        );
        let words = ["blastp", "-query", "q", "-subject", "s"];
        assert!(with_inputs(
            Program::Blastp,
            query,
            subject,
            &words,
            Some(true),
            |_, _, _, _| ()
        )
        .is_err());
    }

    // Two subject records of one name with and without an accession, or of one accession with
    // and without a version, are read only by a run that writes the BLAST archive (outfmt 11),
    // whose list of the `-subject` records answers them (`believed::duplicate_id`). A run that
    // writes a search strategy keeps the deflines too, but its reports list only the first record
    // in NCBI BLAST+ (outfmt 0 and 5): the reader refuses the family there, as the CLI's reader
    // does (review 2 of line DBID item s7wk-a11, B1, 2026-12-05).
    #[test]
    fn a_weak_id_family_is_read_only_for_the_archive() {
        let families = [
            (
                ["gb|AB000001.1|LOCN record 0", "gb||LOCN record 2"],
                "with and without an accession",
            ),
            (
                ["gb|LOCUSV.1| first", "gb|LOCUSV| no version"],
                "with and without a version",
            ),
        ];
        let strategy = ["-export_search_strategy", "s.asn"];
        let protein = "MKVLAAGIVA";
        let nucleotide = "ACGTACGTACGTAC";
        for (program, query, letters) in [
            ("blastp", protein, protein),
            ("blastn", nucleotide, nucleotide),
            ("tblastn", protein, nucleotide),
        ] {
            let base = [program, "-query", "q", "-subject", "s", "-parse_deflines"];
            let query = format!(">q\n{query}\n");
            for (deflines, family) in families {
                let subject = deflines
                    .map(|defline| format!(">{defline}\n{letters}\n"))
                    .concat();
                let (query, subject) = (query.as_bytes(), subject.as_bytes());
                for extra in [
                    &[][..],
                    &strategy,
                    &[&strategy[..], &["-outfmt", "5"]].concat(),
                ] {
                    let words = [&base[..], extra].concat();
                    match register_inputs(&words, query, subject) {
                        Err(error) => assert!(error.contains(family), "{words:?}: {error}"),
                        Ok(read) => panic!("{words:?} read the family: {read:?}"),
                    }
                }
                for extra in [
                    &["-outfmt", "11"][..],
                    &[&strategy[..], &["-outfmt", "11"]].concat(),
                ] {
                    let words = [&base[..], extra].concat();
                    let (query, subject, response) = register_inputs(&words, query, subject)
                        .unwrap_or_else(|error| panic!("{words:?}: {error}"));
                    release(query).unwrap();
                    release(subject).unwrap();
                    assert!(response.contains(r#""index":1,"#), "{words:?}: {response}");
                }
            }
        }
    }

    // The archive that every run of a search writes besides its outputs (stream 13, line WUX's
    // WUX-3 W1) is not the argv's own `-outfmt 11`: the reader keeps dev's reading
    // (`run::record_files`), so a run of LOSAT Web's outputs (0, 6, 7, no `-outfmt`) refuses the
    // weak id family with dev's error before any search, and none of its outputs, the archive
    // included, is written. The argv's own 11 reads it, and its archive is its output (stream 4).
    #[test]
    fn the_web_s_archive_does_not_read_a_weak_id_family() {
        let base = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
        let query = b">q\nMKVLAAGIVA\n";
        let subject = b">gb|AB000001.1|LOCN record 0\nMKVLAAGIVA\n>gb||LOCN record 2\nMKVLAAGIVA\n";
        let streams = |words: &[&str]| -> Vec<u32> {
            let (program, _, requested) = crate::run::parse_run(words).unwrap();
            crate::run::outputs(program, &requested)
                .iter()
                .map(|output| output.stream)
                .collect()
        };
        assert_eq!(streams(&base), [0, 6, 7, crate::emit::STREAM_ARCHIVE]);
        assert!(!crate::run::record_files(&base).archive);
        crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
        let error = register_inputs(&base, query, subject).unwrap_err();
        assert!(error.contains("with and without an accession"), "{error}");
        assert!(crate::emit::EMITTED.with(|emitted| emitted.borrow().is_empty()));
        let own = [&base[..], &["-outfmt", "11"]].concat();
        assert_eq!(streams(&own), [crate::emit::STREAM_CUSTOM, 0, 6, 7]);
        assert!(crate::run::record_files(&own).archive);
        let (query, subject, _) = register_inputs(&own, query, subject).unwrap();
        release(query).unwrap();
        release(subject).unwrap();
    }
}
