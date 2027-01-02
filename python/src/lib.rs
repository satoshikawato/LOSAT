//! The Python binding of LOSAT's library API: `pylosat._pylosat`, which `pylosat/_api.py` wraps.
//!
//! This crate hands `losat::api` its inputs and hands Python what comes back. It computes no
//! BLAST-defined value and writes no report (`PD-LOSAT-PYTHON-BINDING-BOUNDARY`); what NCBI does
//! not have, Arrow and pickle, stays here and out of `LOSAT/`.

mod columns;
mod records;
mod resolve;
mod search;
mod session;
mod sink;
mod table;
mod table_row;

use losat::api::{self, Program, ValueKind};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBytes, PyList, PyType};

pyo3::create_exception!(
    pylosat,
    LosatError,
    pyo3::exceptions::PyException,
    "A failure that LOSAT reports. The message is the command line's text for the same failure, \
     with one U+FFFD per maximal ill-formed subpart of its bytes; `message_bytes` holds the bytes \
     and `exit_status` the command line's exit status. `diagnostics_bytes`, `output_bytes` and \
     `reports` hold what the call wrote before the failure: its diagnostics, a tool's standard \
     output, and the reports of `Search.run`. \
     `query_messages` holds the search messages of the queries that `Search.run`, or the failing \
     step of `Search.batches`, had given before it, and `bytes_written` how many bytes of the \
     report the object of `Search.run_into` had taken."
);
pyo3::create_exception!(
    pylosat,
    ArgumentError,
    LosatError,
    "An option that the command line's parser refuses, or one the library does not take."
);
pyo3::create_exception!(
    pylosat,
    InputError,
    LosatError,
    "A FASTA input that the command line's reader refuses or cannot open."
);
pyo3::create_exception!(
    pylosat,
    SearchError,
    LosatError,
    "A search that fails, with the command line's message."
);

/// What a call wrote before its error, which its exception carries: the diagnostics (what the
/// command line writes to its standard error up to the error), a tool's standard output, and the
/// reports of `run` with reports, one `(outfmt, bytes)` per requested format; and the search
/// messages of the queries that `run`, or the failing step of `Batches`, had given before it. Empty
/// where the call wrote nothing: an error before the call ran (a search's argv, an input that is
/// not read). `bytes_written`: of `run_into`, the bytes of the report that the caller's object took.
#[derive(Default)]
pub(crate) struct Written {
    pub(crate) diagnostics: Vec<u8>,
    pub(crate) output: Vec<u8>,
    pub(crate) reports: Vec<(String, Vec<u8>)>,
    pub(crate) query_messages: Vec<api::QueryMessage>,
    pub(crate) bytes_written: Option<u64>,
}

impl Written {
    /// What a call has written before its search: an empty report per requested format.
    pub(crate) fn nothing(formats: Vec<String>) -> Self {
        let reports = formats.into_iter().map(|outfmt| (outfmt, Vec::new()));
        Written {
            reports: reports.collect(),
            ..Written::default()
        }
    }
}

/// An API error and what its call wrote before it (`Written`, boxed: a `Result` of a call that
/// succeeds is not larger for it).
pub(crate) struct Failure {
    pub(crate) error: api::Error,
    pub(crate) written: Box<Written>,
}

impl From<api::Error> for Failure {
    fn from(error: api::Error) -> Self {
        Failure {
            error,
            written: Box::default(),
        }
    }
}

impl From<api::Failed> for Failure {
    /// What the engine's writers held at the error, and the queries' messages given before it
    /// (`api::run_collect_written`, `api::run_batches_written`).
    fn from(failed: api::Failed) -> Self {
        let reports = failed
            .reports
            .into_iter()
            .map(|report| (report.outfmt, report.bytes))
            .collect();
        Failure {
            error: failed.error,
            written: Box::new(Written {
                diagnostics: failed.diagnostics,
                output: Vec::new(),
                reports,
                query_messages: failed.query_messages,
                bytes_written: None,
            }),
        }
    }
}

/// `messages` as `pylosat.QueryMessage`s, for a result and for an exception alike.
pub(crate) fn message_list<'py>(
    py: Python<'py>,
    messages: &[api::QueryMessage],
) -> PyResult<Bound<'py, PyList>> {
    static CLASS: PyOnceLock<Py<PyType>> = PyOnceLock::new();
    let list = PyList::empty(py);
    for message in messages {
        // `MessageSeverity` has these two values; it is open to more (`non_exhaustive`).
        let severity = match message.severity {
            api::MessageSeverity::Warning => "Warning",
            _ => "Error",
        };
        let values = (message.q_idx, message.round, severity, &message.text);
        let class = CLASS.import(py, "pylosat._api", "QueryMessage")?;
        list.append(class.call1(values)?)?;
    }
    Ok(list)
}

/// The Python exception of an API error: its message is the error's text (`Display`: one U+FFFD
/// per maximal ill-formed subpart), its attribute `message_bytes` the error's bytes
/// (`Error::message`, made from what the command line writes by the rules of `api::Error`),
/// `exit_status` the command line's exit status for the failure (`Error::exit_status`), and
/// `diagnostics_bytes`, `output_bytes` and `reports` what the call wrote before the error
/// (`Written`), the bytes of the engine's writers, `query_messages` the queries' messages before
/// it, and `bytes_written` the count of `run_into`, `None` for every other call.
pub(crate) fn exception(failure: impl Into<Failure>) -> PyErr {
    let Failure { error, written } = failure.into();
    let text = error.to_string();
    let raised = match &error {
        api::Error::Argv(_) => ArgumentError::new_err(text),
        api::Error::Input(_) => InputError::new_err(text),
        api::Error::Search(_) => SearchError::new_err(text),
        _ => LosatError::new_err(text),
    };
    Python::attach(|py| {
        let value = raised.value(py);
        let reports = written
            .reports
            .iter()
            .map(|(outfmt, bytes)| (outfmt.as_str(), PyBytes::new(py, bytes)));
        let set = PyList::new(py, reports).and_then(|reports| {
            value.setattr("message_bytes", PyBytes::new(py, error.message()))?;
            value.setattr("exit_status", error.exit_status())?;
            value.setattr("diagnostics_bytes", PyBytes::new(py, &written.diagnostics))?;
            value.setattr("output_bytes", PyBytes::new(py, &written.output))?;
            value.setattr("query_messages", message_list(py, &written.query_messages)?)?;
            value.setattr("bytes_written", written.bytes_written)?;
            value.setattr("reports", reports)
        });
        match set {
            Ok(()) => raised,
            Err(failed) => failed,
        }
    })
}

/// One option of a program: flag, help, whether it takes a value, the kind of the value, the
/// default of the parser, the listed values.
type ParameterRow = (
    String,
    String,
    bool,
    &'static str,
    Option<String>,
    Vec<String>,
);

/// The name that `pylosat` gives a `ValueKind`.
fn kind_name(kind: ValueKind) -> &'static str {
    match kind {
        ValueKind::Flag => "flag",
        ValueKind::Boolean => "boolean",
        ValueKind::Integer => "integer",
        ValueKind::Real => "real",
        ValueKind::Path => "path",
        _ => "text",
    }
}

/// The options of `program` from the engine's own table, and the genetic codes it accepts.
#[pyfunction]
fn describe(program: &str) -> PyResult<(Vec<ParameterRow>, Vec<u32>, Vec<u32>)> {
    let description = api::describe(Program::parse(program).map_err(exception)?);
    let parameters = description
        .parameters
        .into_iter()
        .map(|parameter| {
            (
                parameter.flag,
                parameter.help,
                parameter.takes_value,
                kind_name(parameter.value_kind),
                parameter.default,
                parameter.choices,
            )
        })
        .collect();
    Ok((
        parameters,
        description.query_gencodes,
        description.subject_gencodes,
    ))
}

/// Checks an argv with the command line's parser.
#[pyfunction]
fn validate(program: &str, argv: Vec<String>) -> PyResult<()> {
    search::checked(program, &argv).map_err(exception)?;
    Ok(())
}

/// Whether a checked argv has `-dryrun` (`api::Search::dry_run`).
#[pyfunction]
fn dry_run(program: &str, argv: Vec<String>) -> PyResult<bool> {
    Ok(search::checked(program, &argv)
        .map_err(exception)?
        .dry_run())
}

#[pymodule]
fn _pylosat(module: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = module.py();
    module.add("LosatError", py.get_type::<LosatError>())?;
    module.add("ArgumentError", py.get_type::<ArgumentError>())?;
    module.add("InputError", py.get_type::<InputError>())?;
    module.add("SearchError", py.get_type::<SearchError>())?;
    module.add("ENGINE_VERSION", api::VERSION)?;
    module.add_class::<columns::TableColumns>()?;
    module.add_class::<table::Hsp>()?;
    module.add_class::<table::HspTable>()?;
    module.add_class::<table_row::TableRow>()?;
    module.add_class::<table_row::TableRowText>()?;
    module.add_class::<records::Records>()?;
    module.add_class::<records::Record>()?;
    module.add_class::<search::Batches>()?;
    module.add_class::<session::Session>()?;
    module.add_function(wrap_pyfunction!(describe, module)?)?;
    module.add_function(wrap_pyfunction!(validate, module)?)?;
    module.add_function(wrap_pyfunction!(dry_run, module)?)?;
    module.add_function(wrap_pyfunction!(records::read, module)?)?;
    module.add_function(wrap_pyfunction!(search::run, module)?)?;
    module.add_function(wrap_pyfunction!(search::run_to_file, module)?)?;
    module.add_function(wrap_pyfunction!(search::run_into, module)?)?;
    module.add_function(wrap_pyfunction!(resolve::resolve, module)?)?;
    module.add_function(wrap_pyfunction!(search::makeblastdb, module)?)?;
    module.add_function(wrap_pyfunction!(search::blastdbcmd, module)?)?;
    module.add_function(wrap_pyfunction!(search::dustmasker, module)?)?;
    module.add_function(wrap_pyfunction!(search::segmasker, module)?)?;
    module.add_function(wrap_pyfunction!(search::windowmasker, module)?)?;
    module.add_function(wrap_pyfunction!(search::convert2blastmask, module)?)?;
    module.add_function(wrap_pyfunction!(search::makembindex, module)?)?;
    module.add_function(wrap_pyfunction!(search::makeprofiledb, module)?)?;
    module.add_function(wrap_pyfunction!(search::blastdb_aliastool, module)?)?;
    module.add_function(wrap_pyfunction!(search::blastdbcheck, module)?)?;
    module.add_function(wrap_pyfunction!(search::blast_formatter, module)?)?;
    module.add_function(wrap_pyfunction!(search::rpsbproc, module)?)?;
    Ok(())
}
