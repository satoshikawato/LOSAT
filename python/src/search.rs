//! A search from Python: the inputs are read and the search runs with the GIL released.
//!
//! Python cannot stop a thread inside its process, so a search stops where `losat::api` lets a
//! caller stop: between two of NCBI's query batches. `Batches` returns to Python after each
//! batch, and `run` without reports looks for a signal between them (Ctrl-C). A report that
//! cannot be written ends a search too: `run_into`'s object can fail (`sink`).

use std::borrow::Cow;
use std::io::{Read, Write};
use std::mem;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use losat::api::{self, HspRecord, InputRecords, Inputs, Program, Queries, Role, Search};
use pyo3::prelude::*;
use pyo3::pybacked::PyBackedBytes;
use pyo3::types::{PyBytes, PyList, PySlice, PyTuple};
use self_cell::{self_cell, MutBorrow};

use crate::session::{Refusal, Turn};
use crate::table::{of_records, HspTable, SubjectRow};
use crate::table_row::TableRow;
use crate::{exception, message_list, sink, Failure, Written};

/// A FASTA input: its bytes, or the name of a file.
#[derive(FromPyObject)]
pub enum Source {
    Bytes(PyBackedBytes),
    Path(PathBuf),
}

impl Source {
    fn bytes(&self, role: Role) -> Result<Cow<'_, [u8]>, api::Error> {
        match self {
            Source::Bytes(bytes) => Ok(Cow::Borrowed(bytes)),
            Source::Path(path) => api::read_input_file(role, path).map(Cow::Owned),
        }
    }
}

/// An input and the name that the reports show for it.
type NamedSource = (Source, String);

/// The query of a search: a FASTA input and its name, or a PSSM file (`-in_pssm` of psiblast and
/// tblastn, `api::Inputs::pssm`), or an alignment file (`-in_msa` of psiblast, `api::Inputs::msa`),
/// which the search reads. `_api.py` gives an alignment as the dict `{"alignment": path}`, a PSSM
/// as the path alone.
#[derive(FromPyObject)]
pub enum NamedQuery {
    Alignment {
        #[pyo3(item("alignment"))]
        path: PathBuf,
    },
    Fasta(NamedSource),
    Pssm(PathBuf),
}

/// The file that holds the query of a search, in place of query records.
enum QueryFile {
    Pssm(PathBuf),
    Alignment(PathBuf),
}

/// The subject of a search: a FASTA input and its name, or no input and the name of a database.
type NamedSubject = (Option<Source>, String);

/// The search of `program` with `argv`, checked by the command line's parser.
pub fn checked(program: &str, argv: &[String]) -> Result<Search, api::Error> {
    let words: Vec<&str> = argv.iter().map(String::as_str).collect();
    api::validate(Program::parse(program)?, &words)
}

/// A checked search and its records.
pub struct Loaded {
    search: Search,
    /// The PSSM or alignment file of a query that a file holds; the query records are then none.
    file: Option<QueryFile>,
    /// The records of the inputs (`api::read_input_records`), kept whole: the query records read
    /// before the end of the query input and how that reading ended (a search of the records
    /// meets a reader error, or blank lines where a record should be, in the query batch that
    /// reads it, after the batches before, as the command line does), the subject records, and
    /// with `-parse_deflines` the ids of their reading, which the search keeps as the command
    /// line does (`InputRecords::inputs`; line RG-XT item X7-6).
    records: InputRecords,
    query_name: String,
    subject_name: String,
    /// Whether `subject_name` is a database.
    database: bool,
    /// psiblast's PHI-BLAST pattern file, its bytes (`api::Inputs::phi_pattern`).
    phi_pattern: Option<Vec<u8>>,
}

impl Loaded {
    fn read(
        search: Search,
        query: NamedQuery,
        (subject, subject_name): NamedSubject,
        phi_pattern: Option<Vec<u8>>,
    ) -> Result<Self, api::Error> {
        let database = subject.is_none();
        let (query, query_name, file) = match query {
            NamedQuery::Fasta((query, query_name)) => (Some(query), query_name, None),
            NamedQuery::Pssm(path) => (None, String::new(), Some(QueryFile::Pssm(path))),
            NamedQuery::Alignment { path } => {
                (None, String::new(), Some(QueryFile::Alignment(path)))
            }
        };
        // A dry run reads no record, as the command line's does not (`Search::dry_run`).
        if search.dry_run() {
            return Ok(Self {
                search,
                file,
                records: InputRecords::default(),
                query_name,
                subject_name,
                database,
                phi_pattern,
            });
        }
        // The command line reads its subjects before it opens its query: a subject that does not
        // open, or a subject record that the reader refuses, is the error where both fail. A PSSM
        // or alignment query is read by the search, as the command line's `-in_pssm` and
        // `-in_msa`.
        let subject_bytes = match &subject {
            Some(subject) => subject.bytes(Role::Subject)?,
            None => Cow::Borrowed(&[][..]),
        };
        let query_bytes = match &query {
            Some(query) => match query.bytes(Role::Query) {
                Ok(bytes) => bytes,
                Err(unopened) => {
                    api::read_input_records(&search, &[], &subject_bytes)?;
                    return Err(unopened);
                }
            },
            None => Cow::Borrowed(&[][..]),
        };
        // A query record that the reader refuses ends the search in its batch, not here: the
        // command line reads its queries one batch at a time (line WQA's D10). A subject's
        // error fails here, as the command line reads every subject before the first query.
        let records = api::read_input_records(&search, &query_bytes, &subject_bytes)?;
        Ok(Self {
            search,
            file,
            records,
            query_name,
            subject_name,
            database,
            phi_pattern,
        })
    }

    /// The inputs of the search; `subject_rows`: whether its results carry the values of each
    /// subject's row in NCBI's description table (`api::Inputs::subject_rows`).
    fn inputs(&self, subject_rows: bool) -> Inputs<'_> {
        let inputs = match (self.database, self.file.as_ref()) {
            (true, Some(QueryFile::Pssm(pssm))) => Inputs::pssm_database(pssm, &self.subject_name),
            (false, Some(QueryFile::Pssm(pssm))) => Inputs::pssm(pssm, &self.records.subject),
            (true, Some(QueryFile::Alignment(msa))) => {
                Inputs::msa_database(msa, &self.subject_name)
            }
            (false, Some(QueryFile::Alignment(msa))) => Inputs::msa(msa, &self.records.subject),
            (true, None) => self.records.database(&self.subject_name),
            (false, None) => self.records.inputs(),
        };
        let inputs = inputs.named(&self.query_name, &self.subject_name);
        let inputs = match self.phi_pattern.as_deref() {
            Some(pattern) => inputs.phi_pattern(pattern),
            None => inputs,
        };
        inputs.subject_rows(subject_rows)
    }

    /// The queries of a session's call, whose database the session has open; `subject_rows` as
    /// `inputs`'.
    fn queries(&self, subject_rows: bool) -> Queries<'_> {
        let queries = match self.file.as_ref() {
            Some(QueryFile::Pssm(pssm)) => Queries::pssm(pssm),
            Some(QueryFile::Alignment(msa)) => Queries::msa(msa),
            None => self.records.queries(),
        };
        let queries = queries.named(&self.query_name);
        let queries = match self.phi_pattern.as_deref() {
            Some(pattern) => queries.phi_pattern(pattern),
            None => queries,
        };
        queries.subject_rows(subject_rows)
    }
}

/// A search ready to run: its inputs and, for a call of a session, the session, which goes back
/// when the call drops.
pub struct Call {
    loaded: Loaded,
    turn: Option<MutBorrow<Turn>>,
}

impl Call {
    /// Reads the inputs of `search`, which `turn`'s session makes if there is one: `subject` then
    /// names its database.
    pub fn read(
        search: Search,
        query: NamedQuery,
        subject: NamedSubject,
        phi_pattern: Option<PyBackedBytes>,
        turn: Option<Turn>,
    ) -> Result<Self, api::Error> {
        let phi_pattern = phi_pattern.map(|bytes| bytes.to_vec());
        Ok(Self {
            loaded: Loaded::read(search, query, subject, phi_pattern)?,
            turn: turn.map(MutBorrow::new),
        })
    }

    /// The session of the call. Each of the methods below takes it once (`MutBorrow`).
    fn session(&self) -> Option<&mut api::Session> {
        Some(self.turn.as_ref()?.borrow_mut().session())
    }

    fn run_collect(
        self,
        formats: &[&str],
        subject_rows: bool,
    ) -> Result<api::Outcome, api::Failed> {
        let loaded = &self.loaded;
        match self.session() {
            Some(session) => session.run_collect_written(loaded.queries(subject_rows), formats),
            None => api::run_collect_written(&loaded.search, loaded.inputs(subject_rows), formats),
        }
    }

    fn run_to_file(
        self,
        outfmt: &str,
        path: &Path,
        diagnostics: &mut Vec<u8>,
    ) -> Result<(), api::Error> {
        let loaded = &self.loaded;
        match self.session() {
            Some(session) => session.run_to_file(loaded.queries(false), outfmt, path, diagnostics),
            None => {
                let inputs = loaded.inputs(false);
                api::run_to_file(&loaded.search, inputs, outfmt, path, diagnostics)
            }
        }
    }

    /// By reference: the caller ends the call.
    fn run_into(
        &self,
        outfmt: &str,
        report: &mut (dyn Write + Send),
        diagnostics: &mut Vec<u8>,
    ) -> Result<(), api::Error> {
        let loaded = &self.loaded;
        let reports: &mut [(&str, &mut (dyn Write + Send))] = &mut [(outfmt, report)];
        match self.session() {
            Some(session) => session.run(loaded.queries(false), reports, diagnostics),
            None => api::run(&loaded.search, loaded.inputs(false), reports, diagnostics),
        }
    }

    fn batches(self, subject_rows: bool) -> Result<Running, Failure> {
        Running::try_new(self, |call| {
            let loaded = &call.loaded;
            match call.session() {
                Some(session) => session.batches_written(loaded.queries(subject_rows)),
                None => api::run_batches_written(&loaded.search, loaded.inputs(subject_rows)),
            }
            .map_err(Failure::from)
        })
    }
}

/// The statistics of a query, as `QueryStats` of `_api.py` takes them.
type StatsRow = (i64, i32, f64, f64, f64);

fn stats_rows(stats: &[Option<api::QueryStats>]) -> Vec<Option<StatsRow>> {
    stats
        .iter()
        .map(|stats| {
            stats.map(|stats| {
                (
                    stats.eff_space,
                    stats.hsp_len,
                    stats.lambda,
                    stats.kappa,
                    stats.entropy,
                )
            })
        })
        .collect()
}

/// The rounds of a query, as `QueryRounds` of `_api.py` takes them: each round's statistics and
/// whether the rounds converged.
type RoundsRow = (Vec<Option<StatsRow>>, bool);

fn rounds_rows(rounds: &[api::QueryRounds]) -> Vec<RoundsRow> {
    rounds
        .iter()
        .map(|rounds| (stats_rows(&rounds.stats), rounds.converged))
        .collect()
}

/// The subjects of `queries`, the views of a result, that have a row in NCBI's description table,
/// which `row` looks up in that result (`api::Outcome::subject_row`, `api::Batch::subject_row`):
/// the `index` of each one's first HSP, and the row's values, in the order of the records.
fn table_rows<'a>(
    queries: impl Iterator<Item = api::QueryHits<'a>>,
    row: impl Fn(&api::SubjectHits<'a>) -> Option<&'a api::TableRow>,
) -> Vec<SubjectRow> {
    queries
        .flat_map(|query| query.subjects())
        .filter_map(|subject| {
            Some(SubjectRow {
                first: subject.hsps[0].index as i64,
                row: TableRow::of(row(&subject)?),
            })
        })
        .collect()
}

/// A list of byte ranges of a report, as Python slices of its bytes.
fn slices<'py>(
    py: Python<'py>,
    ranges: &[Option<std::ops::Range<usize>>],
) -> PyResult<Bound<'py, PyList>> {
    let slices = ranges.iter().map(|range| {
        range
            .as_ref()
            .map(|range| PySlice::new(py, range.start as isize, range.end as isize, 1))
    });
    PyList::new(py, slices)
}

/// `(reports, hsps, query stats, rounds, query messages, diagnostics)` of a search, which `_api.py`
/// turns into an `Outcome`. The reports need one call of the engine (`run_collect_written`).
/// Without reports the search runs one query batch at a time, which gives the same records
/// (`run_batches_written`), and a signal stops it between two batches. `phi_pattern`: psiblast's
/// PHI-BLAST pattern file, its bytes. `subject_rows`: whether the search hands over the values of
/// each subject's row in NCBI's description table (`api::Inputs::subject_rows`), which the table of
/// the HSPs then holds (`table_rows`); without it the search makes none. An error carries what the
/// call wrote before it (`Written`): its diagnostics, the queries' messages, and with reports the
/// bytes of each requested format's report, empty for an error before the search (an input that is
/// not read).
#[pyfunction]
#[pyo3(signature = (program, argv, query, subject, formats, phi_pattern=None, subject_rows=false))]
#[allow(clippy::too_many_arguments)]
pub fn run<'py>(
    py: Python<'py>,
    program: &str,
    argv: Vec<String>,
    query: NamedQuery,
    subject: NamedSubject,
    formats: Vec<String>,
    phi_pattern: Option<PyBackedBytes>,
    subject_rows: bool,
) -> PyResult<Bound<'py, PyTuple>> {
    let read = || Call::read(checked(program, &argv)?, query, subject, phi_pattern, None);
    outcome(py, read, formats, subject_rows)
}

/// The outcome of the call that `read` gives, as `run` returns it.
pub fn outcome<'py>(
    py: Python<'py>,
    read: impl FnOnce() -> Result<Call, api::Error> + Send,
    formats: Vec<String>,
    subject_rows: bool,
) -> PyResult<Bound<'py, PyTuple>> {
    let call = match py.detach(read) {
        Ok(call) => call,
        Err(error) => {
            // Nothing written: each requested report is empty, as the engine's are for an error
            // before its search.
            let reports = formats.into_iter().map(|outfmt| (outfmt, Vec::new()));
            let written = Box::new(Written {
                reports: reports.collect(),
                ..Written::default()
            });
            return Err(exception(Failure { error, written }));
        }
    };
    if formats.is_empty() {
        return typed_outcome(py, call, subject_rows);
    }
    let formats: Vec<&str> = formats.iter().map(String::as_str).collect();
    let (outcome, table) = py
        .detach(|| {
            let outcome = call.run_collect(&formats, subject_rows)?;
            let rows = subject_rows
                .then(|| table_rows(outcome.queries(), |subject| outcome.subject_row(subject)));
            let table = HspTable::with_subject_rows(of_records(&outcome.hsps), rows);
            Ok::<_, api::Failed>((outcome, table))
        })
        .map_err(exception)?;
    let reports = outcome
        .reports
        .iter()
        .map(|report| {
            Ok((
                report.outfmt.as_str(),
                PyBytes::new(py, &report.bytes),
                slices(py, &report.spans)?,
                slices(py, &report.subject_headings)?,
            ))
        })
        .collect::<PyResult<Vec<_>>>()?;
    (
        reports,
        table,
        stats_rows(&outcome.query_stats),
        rounds_rows(&outcome.rounds),
        message_list(py, &outcome.query_messages)?,
        PyBytes::new(py, &outcome.diagnostics),
    )
        .into_pyobject(py)
}

/// The report of `outfmt` written to the file `path`, as the command line's `-out` writes it, with
/// the side files of outfmt 13 and 14 next to it; returns the bytes that the command line writes
/// to its standard error. `phi_pattern` as `run`'s. An error carries the diagnostics written
/// before it; the report written before it is in the file.
#[pyfunction]
#[pyo3(signature = (program, argv, query, subject, outfmt, path, phi_pattern=None))]
#[allow(clippy::too_many_arguments)]
pub fn run_to_file<'py>(
    py: Python<'py>,
    program: &str,
    argv: Vec<String>,
    query: NamedQuery,
    subject: NamedSubject,
    outfmt: &str,
    path: PathBuf,
    phi_pattern: Option<PyBackedBytes>,
) -> PyResult<Bound<'py, PyBytes>> {
    let read = || Call::read(checked(program, &argv)?, query, subject, phi_pattern, None);
    report_file(py, read, outfmt, path)
}

/// The report of the call that `read` gives in the file `path`, as `run_to_file` writes it.
pub fn report_file<'py>(
    py: Python<'py>,
    read: impl FnOnce() -> Result<Call, api::Error> + Send,
    outfmt: &str,
    path: PathBuf,
) -> PyResult<Bound<'py, PyBytes>> {
    let mut diagnostics = Vec::new();
    let ran = py.detach(|| read()?.run_to_file(outfmt, &path, &mut diagnostics));
    if let Err(error) = ran {
        let written = Box::new(Written {
            diagnostics,
            ..Written::default()
        });
        return Err(exception(Failure { error, written }));
    }
    Ok(PyBytes::new(py, &diagnostics))
}

/// The report of `outfmt` written to `output`, a Python object with a `write` method, as the search
/// makes it (`sink`); returns the bytes that the command line writes to its standard error.
/// `phi_pattern` as `run`'s. An error of the search carries the diagnostics written before it and
/// the count of the bytes that `output` took; an error of `output` comes back as it is, with that
/// count.
#[pyfunction]
#[pyo3(signature = (program, argv, query, subject, outfmt, output, phi_pattern=None))]
#[allow(clippy::too_many_arguments)]
pub fn run_into<'py>(
    program: &str,
    argv: Vec<String>,
    query: NamedQuery,
    subject: NamedSubject,
    outfmt: &str,
    output: &Bound<'py, PyAny>,
    phi_pattern: Option<PyBackedBytes>,
) -> PyResult<Bound<'py, PyBytes>> {
    let read = || Call::read(checked(program, &argv)?, query, subject, phi_pattern, None);
    report_into(read, outfmt, output)
}

/// The report of the call that `read` gives in the object `output`, as `run_into` writes it. The
/// call ends after the last use of `output`, so its session is taken for every one of them.
pub fn report_into<'py>(
    read: impl FnOnce() -> Result<Call, api::Error> + Send,
    outfmt: &str,
    output: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyBytes>> {
    sink::run_into(output, |report| {
        let mut diagnostics = Vec::new();
        let (ran, call) = match read() {
            Ok(call) => (call.run_into(outfmt, report, &mut diagnostics), Some(call)),
            Err(error) => (Err(error), None),
        };
        let ran = match ran {
            Ok(()) => Ok(diagnostics),
            Err(error) => {
                let written = Box::new(Written {
                    diagnostics,
                    ..Written::default()
                });
                Err(Failure { error, written })
            }
        };
        (ran, call)
    })
}

/// A tool of the library API (`api::run_makeblastdb` and the others).
type Tool = fn(&[&str], &mut dyn Read, &mut dyn Write, &mut dyn Write) -> Result<(), api::Error>;

/// The bytes that a tool writes to standard output and to standard error.
type ToolBytes<'py> = (Bound<'py, PyBytes>, Bound<'py, PyBytes>);

/// `tool` with the command line's words and `input` as its standard input, without the GIL:
/// what it writes to standard output and to standard error. An error carries both, as the tool
/// wrote them (its diagnostics end with the error's text).
fn run_tool<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
    tool: Tool,
) -> PyResult<ToolBytes<'py>> {
    let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
    let ran = py.detach(|| {
        let words: Vec<&str> = argv.iter().map(String::as_str).collect();
        tool(&words, &mut &*input, &mut output, &mut diagnostics)
    });
    if let Err(error) = ran {
        let written = Box::new(Written {
            diagnostics,
            output,
            ..Written::default()
        });
        return Err(exception(Failure { error, written }));
    }
    Ok((PyBytes::new(py, &output), PyBytes::new(py, &diagnostics)))
}

/// `makeblastdb` with the command line's words: `input` is its standard input. Returns what it
/// writes to standard output and to standard error.
#[pyfunction]
pub fn makeblastdb<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_makeblastdb)
}

/// `blastdbcmd` with the command line's words: `input` is its standard input (a batch file `-`).
/// Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn blastdbcmd<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_blastdbcmd)
}

/// `dustmasker` with the command line's words: `input` is its standard input (`-in -`, and
/// without `-in`). Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn dustmasker<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_dustmasker)
}

/// `segmasker` with the command line's words: `input` is its standard input (`-in -`, and
/// without `-in`). Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn segmasker<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_segmasker)
}

/// `windowmasker` with the command line's words: `input` is its standard input (`-in -`, and
/// without `-in`). Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn windowmasker<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_windowmasker)
}

/// `convert2blastmask` with the command line's words: `input` is its standard input (`-in -`,
/// and without `-in`). Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn convert2blastmask<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_convert2blastmask)
}

/// `makembindex` with the command line's words: `input` is its standard input (FASTA input of
/// `-old_style_index true` without `-input`). Returns what it writes to standard output and to
/// standard error; the index files are written where the command line writes them.
#[pyfunction]
pub fn makembindex<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_makembindex)
}

/// `makeprofiledb` with the command line's words: `input` is its standard input (`-in -`,
/// `-taxid_map -`). Returns what it writes to standard output and to standard error; the database's
/// files are written where the command line writes them.
#[pyfunction]
pub fn makeprofiledb<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_makeprofiledb)
}

/// `blastdb_aliastool` with the command line's words: `input` is its standard input (`-` for
/// `-gi_file_in`, `-seqid_file_in`, `-dblist_file` or `-vdblist_file`). Returns what it writes to
/// standard output and to standard error; the alias file and the binary lists are written where the
/// command line writes them.
#[pyfunction]
pub fn blastdb_aliastool<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_blastdb_aliastool)
}

/// `blastdbcheck` with the command line's words: it reads no standard input, so `input` is not
/// read. Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn blastdbcheck<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_blastdbcheck)
}

/// `blast_formatter` with the command line's words: `input` is its standard input (`-archive -`).
/// Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn blast_formatter<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_blast_formatter)
}

/// `rpsbproc` with the command line's words: `input` is its standard input (the BLAST archive,
/// without `-i`). Returns what it writes to standard output and to standard error.
#[pyfunction]
pub fn rpsbproc<'py>(
    py: Python<'py>,
    argv: Vec<String>,
    input: PyBackedBytes,
) -> PyResult<ToolBytes<'py>> {
    run_tool(py, argv, input, api::run_rpsbproc)
}

/// `outcome` without reports. An error carries the diagnostics and the queries' messages of the
/// batches before it and those that its own batch gave before it (`next_batch`); a signal between
/// two batches (`KeyboardInterrupt`) carries nothing.
fn typed_outcome<'py>(
    py: Python<'py>,
    call: Call,
    subject_rows: bool,
) -> PyResult<Bound<'py, PyTuple>> {
    let mut running = py
        .detach(|| call.batches(subject_rows))
        .map_err(exception)?;
    let mut hsps: Vec<HspRecord> = Vec::new();
    let mut stats = Vec::new();
    let mut rounds = Vec::new();
    let mut query_messages = Vec::new();
    let mut diagnostics = Vec::new();
    let mut rows = subject_rows.then(Vec::new);
    loop {
        py.check_signals()?;
        let Some(batch) = py.detach(|| next_batch(&mut running)) else {
            break;
        };
        let mut batch = match batch {
            Ok(batch) => batch,
            Err(mut failure) => {
                let written = &mut failure.written;
                diagnostics.append(&mut written.diagnostics);
                query_messages.append(&mut written.query_messages);
                written.diagnostics = diagnostics;
                written.query_messages = query_messages;
                return Err(exception(failure));
            }
        };
        // `index` counts over the batches, so the rows of the batches one after the other are
        // those of the whole search.
        if let Some(rows) = rows.as_mut() {
            rows.append(
                &mut py
                    .detach(|| table_rows(batch.queries(), |subject| batch.subject_row(subject))),
            );
        }
        hsps.append(&mut batch.hsps);
        stats.append(&mut batch.query_stats);
        rounds.append(&mut batch.rounds);
        query_messages.append(&mut batch.query_messages);
        diagnostics.append(&mut batch.diagnostics);
    }
    let table = py.detach(|| {
        drop(running);
        HspTable::with_subject_rows(of_records(&hsps), rows)
    });
    let reports: Vec<Bound<'py, PyAny>> = Vec::new();
    (
        reports,
        table,
        stats_rows(&stats),
        rounds_rows(&rounds),
        message_list(py, &query_messages)?,
        PyBytes::new(py, &diagnostics),
    )
        .into_pyobject(py)
}

type BatchIterator<'a> = api::Batches<'a>;

self_cell!(
    /// A `Batches` of the API with the call that it borrows (the search, the records, the
    /// session), so that it can live in a Python object.
    pub struct Running {
        owner: Call,

        #[covariant]
        dependent: BatchIterator,
    }
);

/// The next batch of `running`. An error carries what its own batch wrote before it
/// (`Batches::failed_diagnostics`) and its queries' messages given before it
/// (`Batches::failed_query_messages`).
fn next_batch(running: &mut Running) -> Option<Result<api::Batch, Failure>> {
    running.with_dependent_mut(|_, batches| {
        let batch = batches.next()?;
        Some(batch.map_err(|error| {
            let written = Box::new(Written {
                diagnostics: batches.failed_diagnostics().to_vec(),
                query_messages: batches.failed_query_messages().to_vec(),
                ..Written::default()
            });
            Failure { error, written }
        }))
    })
}

/// `(first query, end of the queries, hsps, query stats, rounds, query messages, diagnostics)` of a
/// batch.
type BatchRow = (
    usize,
    usize,
    HspTable,
    Vec<Option<StatsRow>>,
    Vec<RoundsRow>,
    Vec<api::QueryMessage>,
    Vec<u8>,
);

/// What a `Batches` has left to search.
pub enum Steps {
    Running(Running),
    /// The batches ended or one failed: the call is over, and its session, if it is a session's
    /// call, is free for the next.
    Ended,
    /// The session of the batches was closed before they ended.
    Closed,
}

impl Steps {
    /// Ends the batches that have not ended, after the one that another thread searches. Called
    /// without the GIL.
    pub fn close(steps: &Mutex<Self>) {
        let mut steps = steps.lock().unwrap_or_else(PoisonError::into_inner);
        if matches!(*steps, Steps::Running(_)) {
            *steps = Steps::Closed;
        }
    }
}

/// The search of one query batch at a time. Each `next` searches a batch with the GIL released;
/// dropping the object stops the search, and a signal stops it before the next batch. An error
/// of a batch carries what its own batch wrote before it (`Batches::failed_diagnostics`) and its
/// queries' messages given before it (`Batches::failed_query_messages`), not the diagnostics and
/// messages of the batches before, which each of them gave (the call's are those of the batches
/// it returned and then the error's; holding them here would keep the bytes of every batch for the
/// life of the object).
#[pyclass(frozen, module = "pylosat._pylosat")]
pub struct Batches {
    /// Locked without the GIL only (`crate::session`, on its locks).
    steps: Arc<Mutex<Steps>>,
    query_count: usize,
    /// Whether the batches hand over the values of each subject's row in NCBI's description
    /// table (`run`'s `subject_rows`).
    subject_rows: bool,
}

impl Batches {
    /// The batches of the call that `read` gives.
    pub fn start(
        py: Python<'_>,
        read: impl FnOnce() -> Result<Call, api::Error> + Send,
        subject_rows: bool,
    ) -> PyResult<Self> {
        let running = py
            .detach(|| read()?.batches(subject_rows))
            .map_err(exception)?;
        Ok(Self {
            query_count: running.borrow_dependent().query_count(),
            steps: Arc::new(Mutex::new(Steps::Running(running))),
            subject_rows,
        })
    }

    pub fn steps(&self) -> &Arc<Mutex<Steps>> {
        &self.steps
    }

    /// Searches the next batch, without the GIL. The last step, a batch that fails and one that
    /// panics drop the call here, which gives its session back.
    fn step(&self) -> Result<Option<Result<BatchRow, Failure>>, Refusal> {
        let mut steps = self.steps.lock().expect("a batch panicked");
        let mut running = match mem::replace(&mut *steps, Steps::Ended) {
            Steps::Running(running) => running,
            Steps::Ended => return Ok(None),
            Steps::Closed => {
                *steps = Steps::Closed;
                return Err(Refusal::Closed);
            }
        };
        let batch = next_batch(&mut running);
        if matches!(batch, Some(Ok(_))) {
            *steps = Steps::Running(running);
        }
        Ok(batch.map(|batch| batch.map(|batch| batch_row(batch, self.subject_rows))))
    }
}

#[pymethods]
impl Batches {
    /// `phi_pattern` and `subject_rows` as `run`'s.
    #[new]
    #[pyo3(signature = (program, argv, query, subject, phi_pattern=None, subject_rows=false))]
    fn new(
        py: Python<'_>,
        program: &str,
        argv: Vec<String>,
        query: NamedQuery,
        subject: NamedSubject,
        phi_pattern: Option<PyBackedBytes>,
        subject_rows: bool,
    ) -> PyResult<Self> {
        let read = || Call::read(checked(program, &argv)?, query, subject, phi_pattern, None);
        Self::start(py, read, subject_rows)
    }

    /// How many queries the inputs hold: the records, or the one sequence of a PSSM file.
    #[getter]
    fn query_count(&self) -> usize {
        self.query_count
    }

    fn __iter__(this: PyRef<'_, Self>) -> PyRef<'_, Self> {
        this
    }

    fn __next__<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyTuple>>> {
        py.check_signals()?;
        let batch = py.detach(|| self.step())?.transpose().map_err(exception)?;
        batch
            .map(
                |(start, end, table, stats, rounds, messages, diagnostics)| {
                    let messages = message_list(py, &messages)?;
                    let diagnostics = PyBytes::new(py, &diagnostics);
                    (start, end, table, stats, rounds, messages, diagnostics).into_pyobject(py)
                },
            )
            .transpose()
    }
}

/// The batch's results; `subject_rows`: whether the search hands over the rows of its subjects.
fn batch_row(batch: api::Batch, subject_rows: bool) -> BatchRow {
    let rows =
        subject_rows.then(|| table_rows(batch.queries(), |subject| batch.subject_row(subject)));
    (
        batch.query_indices.start,
        batch.query_indices.end,
        HspTable::with_subject_rows(of_records(&batch.hsps), rows),
        stats_rows(&batch.query_stats),
        rounds_rows(&batch.rounds),
        batch.query_messages,
        batch.diagnostics,
    )
}
