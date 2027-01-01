//! `Search.read`: the records of a search's FASTA inputs, read once for the searches of many calls.
//!
//! The records stay in the engine's own value (`api::InputRecords`) behind an `Arc`, which every
//! search of them borrows: none is copied. That value carries the options of its reading, and the
//! engine refuses a search of others; the one rule here is that query records are a query and
//! subject records a subject (`_api.py`).

use std::borrow::Cow;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Arc;

use losat::api::{self, FastaRecord, InputRecords, QueryEnd, Role, Search};
use pyo3::exceptions::PyIndexError;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyList, PySlice};

use crate::exception;
use crate::search::{checked, NamedSource, Source};

/// The records of the FASTA inputs of a search, of one reading of both; an input that is not given
/// has none. Every call of `search.rs` reads here, so `Search.read` fails as they do. A dry run
/// reads no record, as the command line's does not (`Search::dry_run`).
pub fn read_inputs(
    search: &Search,
    query: Option<&Source>,
    subject: Option<&Source>,
) -> Result<Arc<InputRecords>, api::Error> {
    if search.dry_run() || (query.is_none() && subject.is_none()) {
        return Ok(Arc::default());
    }
    // The command line reads its subjects before it opens its query: a subject that does not
    // open, or a subject record that the reader refuses, is the error where both fail.
    let subject_bytes = match subject {
        Some(subject) => subject.bytes(Role::Subject)?,
        None => Cow::Borrowed(&[][..]),
    };
    let query_bytes = match query {
        Some(query) => match query.bytes(Role::Query) {
            Ok(bytes) => bytes,
            Err(unopened) => {
                api::read_input_records(search, &[], &subject_bytes)?;
                return Err(unopened);
            }
        },
        None => Cow::Borrowed(&[][..]),
    };
    // A query record that the reader refuses ends the search in its batch, not here: the
    // command line reads its queries one batch at a time (line WQA's D10). A subject's
    // error fails here, as the command line reads every subject before the first query.
    api::read_input_records(search, &query_bytes, &subject_bytes).map(Arc::new)
}

/// One input of a reading, in the place of a FASTA input.
#[pyclass(frozen, sequence, from_py_object, module = "pylosat._pylosat")]
#[derive(Clone)]
pub struct Records {
    /// The whole reading, which the records of its other input share.
    pub reading: Arc<InputRecords>,
    /// The search that read them, for the ids of its reports.
    search: Arc<Search>,
    role: Role,
    /// What the reports show for the input, as `NamedSource`'s.
    pub name: Arc<str>,
}

impl Records {
    fn records(&self) -> &[FastaRecord] {
        match self.role {
            Role::Query => &self.reading.query,
            Role::Subject => &self.reading.subject,
        }
    }
}

#[pymethods]
impl Records {
    #[getter]
    fn role(&self) -> &'static str {
        match self.role {
            Role::Query => "query",
            Role::Subject => "subject",
        }
    }

    #[getter]
    fn name(&self) -> &str {
        &self.name
    }

    fn __len__(&self) -> usize {
        self.records().len()
    }

    fn __getitem__<'py>(
        this: &Bound<'py, Self>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let py = this.py();
        let record = |index| Record {
            records: this.clone().unbind(),
            index,
        };
        let length = this.get().__len__() as isize;
        if let Ok(slice) = key.cast::<PySlice>() {
            let range = slice.indices(length)?;
            let indices = (0..range.slicelength as isize).map(|n| range.start + n * range.step);
            let list = PyList::empty(py);
            for index in indices {
                list.append(record(index as usize))?;
            }
            return Ok(list.into_any());
        }
        let index: isize = key.extract()?;
        let index = if index < 0 { index + length } else { index };
        if !(0..length).contains(&index) {
            return Err(PyIndexError::new_err("the input has no such record"));
        }
        Ok(record(index as usize).into_pyobject(py)?.into_any())
    }

    fn __repr__(&self) -> String {
        format!("<Records: {} {} records>", self.__len__(), self.role())
    }
}

/// One of `Records`, which it keeps: each value is read from the engine's record when asked for.
#[pyclass(frozen, module = "pylosat._pylosat")]
pub struct Record {
    records: Py<Records>,
    index: usize,
}

impl Record {
    fn record(&self) -> &FastaRecord {
        &self.records.get().records()[self.index]
    }

    /// The reading, whether a subject's, and the number: what makes it one record.
    fn place(&self) -> (*const InputRecords, bool, usize) {
        let records = self.records.get();
        let subject = matches!(records.role, Role::Subject);
        (Arc::as_ptr(&records.reading), subject, self.index)
    }

    /// The id that the reports of the search write for the record.
    fn report_id(&self) -> api::Id {
        let records = self.records.get();
        records.search.record_id(records.role, self.record())
    }
}

#[pymethods]
impl Record {
    #[getter]
    fn index(&self) -> usize {
        self.index
    }

    #[getter]
    fn id(&self) -> String {
        self.report_id().to_string_lossy().into_owned()
    }

    #[getter]
    fn id_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.report_id().as_bytes())
    }

    #[getter]
    fn title(&self) -> Cow<'_, str> {
        String::from_utf8_lossy(self.record().title())
    }

    #[getter]
    fn title_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.record().title())
    }

    #[getter]
    fn length(&self) -> usize {
        self.record().seq().len()
    }

    #[getter]
    fn warnings(&self) -> Cow<'_, str> {
        String::from_utf8_lossy(&self.record().warnings)
    }

    #[getter]
    fn warnings_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.record().warnings)
    }

    /// Whether both are the same record of one reading.
    fn __eq__(&self, other: &Self) -> bool {
        self.place() == other.place()
    }

    fn __hash__(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        self.place().hash(&mut hasher);
        hasher.finish()
    }

    fn __repr__(&self) -> String {
        format!(
            "Record(index={}, id={:?}, length={})",
            self.index,
            self.id(),
            self.length()
        )
    }
}

/// `(query, subject, query error, its warnings)`, as `InputRecords` of `_api.py` takes them.
type ReadRow<'py> = (
    Option<Records>,
    Option<Records>,
    Option<Bound<'py, PyAny>>,
    Bound<'py, PyBytes>,
);

/// Reads the FASTA inputs of the search of `program` with `argv`; `None` for an input that is not
/// given. An error is the one that a search of the inputs raises for them. The reader's error on a
/// query record, which a search meets in a query batch, comes as the exception that it raises then
/// (`QueryError::search_error`), with the reader's messages about that record.
#[pyfunction]
pub fn read<'py>(
    py: Python<'py>,
    program: &str,
    argv: Vec<String>,
    query: Option<NamedSource>,
    subject: Option<NamedSource>,
) -> PyResult<ReadRow<'py>> {
    let (search, reading) = py
        .detach(|| {
            let search = checked(program, &argv)?;
            let query = query.as_ref().map(|(source, _)| source);
            let subject = subject.as_ref().map(|(source, _)| source);
            let reading = read_inputs(&search, query, subject)?;
            Ok::<_, api::Error>((Arc::new(search), reading))
        })
        .map_err(exception)?;
    let (query_error, warnings) = match &reading.query_end {
        QueryEnd::Error(error) => {
            let raised = exception(error.search_error()).into_value(py);
            (Some(raised.into_bound(py).into_any()), error.warnings())
        }
        _ => (None, &[][..]),
    };
    let side = |input: Option<NamedSource>, role| {
        input.map(|(_, name)| Records {
            reading: Arc::clone(&reading),
            search: Arc::clone(&search),
            role,
            name: name.into(),
        })
    };
    Ok((
        side(query, Role::Query),
        side(subject, Role::Subject),
        query_error,
        PyBytes::new(py, warnings),
    ))
}
