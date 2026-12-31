//! A subject's row in NCBI's description table, as `SubjectHits.row` hands it to Python: the
//! values of `losat::api::TableRow` as they are, and their text as the engine writes it
//! (`api::TableRow::text`). Nothing here computes, rounds or formats a value.

use losat::api;
use pyo3::prelude::*;
use pyo3::types::{PyFloat, PyString, PyType};

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1560
/// A subject's row in NCBI's description table of a query (`SubjectHits.row`): the values of its
/// columns Max Score, Total Score, Query Cover, E value and Per. Ident, as NCBI's Web table names
/// them (`-outfmt 0 -sorthits` writes them as Score (Bits), Total Score, Query cover, E Value and
/// Max Ident, the identity as a whole number). `max_score`, `total_score`, `e_value` and
/// `percent_identity` are not rounded, `query_cover` is a whole percent (99 where the rounded
/// value is above 100; `None` for a query of length 0, under which `psiblast`'s PHI-BLAST round can
/// report hits).
#[pyclass(frozen, eq, get_all, module = "pylosat._pylosat")]
#[derive(Clone, Copy, PartialEq)]
pub struct TableRow {
    /// The highest bit score of the subject's HSPs (0 where none is above 0).
    max_score: f64,
    /// The sum of the bit scores of the subject's HSPs.
    total_score: f64,
    /// The part of the query that the subject's HSPs cover together, in percent of the query
    /// record's length (not of a `query_loc` range), rounded to a whole number; 99 where that is
    /// above 100, as NCBI's table writes it. `None` for a query of length 0.
    query_cover: Option<i64>,
    /// The E-value of the HSP of the highest bit score, the first of equals.
    e_value: f64,
    /// The identity of that HSP in percent, not rounded.
    percent_identity: f64,
}

/// The fields of a `TableRow`, in their order.
type TableRowValues = (f64, f64, Option<i64>, f64, f64);

impl TableRow {
    /// The engine's row, its values as they are.
    pub fn of(row: &api::TableRow) -> Self {
        Self {
            max_score: row.max_score,
            total_score: row.total_score,
            query_cover: row.query_cover,
            e_value: row.e_value,
            percent_identity: row.percent_identity,
        }
    }

    pub fn values(&self) -> TableRowValues {
        (
            self.max_score,
            self.total_score,
            self.query_cover,
            self.e_value,
            self.percent_identity,
        )
    }
}

#[pymethods]
impl TableRow {
    /// The row of these values (pickle).
    #[new]
    pub fn new(
        max_score: f64,
        total_score: f64,
        query_cover: Option<i64>,
        e_value: f64,
        percent_identity: f64,
    ) -> Self {
        Self {
            max_score,
            total_score,
            query_cover,
            e_value,
            percent_identity,
        }
    }

    /// The values as the engine writes them: the scores and the E-value as the table does, the
    /// cover as `N%` (`N/A` where it is `None`), and the identity as NCBI's Web table does (two
    /// decimals and `%`).
    fn text(&self) -> TableRowText {
        let text = api::TableRow::from_parts(
            self.max_score,
            self.total_score,
            self.query_cover,
            self.e_value,
            self.percent_identity,
        )
        .text();
        TableRowText {
            max_score: text.max_score,
            total_score: text.total_score,
            query_cover: text.query_cover,
            e_value: text.e_value,
            percent_identity: text.percent_identity,
        }
    }

    /// The hash of the tuple of the values, so that equal rows hash alike.
    fn __hash__(&self, py: Python<'_>) -> PyResult<isize> {
        self.values().into_pyobject(py)?.hash()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let float = |value: f64| PyFloat::new(py, value).repr();
        let cover = self.query_cover.into_pyobject(py)?.repr()?;
        Ok(format!(
            "TableRow(max_score={}, total_score={}, query_cover={}, e_value={}, \
             percent_identity={})",
            float(self.max_score)?,
            float(self.total_score)?,
            cover,
            float(self.e_value)?,
            float(self.percent_identity)?,
        ))
    }

    fn __reduce__<'py>(&self, py: Python<'py>) -> (Bound<'py, PyType>, TableRowValues) {
        (py.get_type::<Self>(), self.values())
    }
}

/// The values of a `TableRow` as the engine writes them (`TableRow.text`).
#[pyclass(frozen, eq, get_all, module = "pylosat._pylosat")]
#[derive(Clone, PartialEq)]
pub struct TableRowText {
    /// Max Score, as the table writes a bit score (below 10 with a space before it).
    max_score: String,
    /// Total Score, as the table writes a total bit score.
    total_score: String,
    /// Query Cover: the whole number and `%`; `N/A` for a query of length 0.
    query_cover: String,
    /// E value, as the table writes an E-value.
    e_value: String,
    /// Per. Ident as NCBI's Web table writes it: two decimals and `%` (`-outfmt 0 -sorthits`
    /// writes it as Max Ident, rounded to a whole number).
    percent_identity: String,
}

/// The fields of a `TableRowText`, in their order.
type TableRowTexts = (String, String, String, String, String);

impl TableRowText {
    fn values(&self) -> TableRowTexts {
        (
            self.max_score.clone(),
            self.total_score.clone(),
            self.query_cover.clone(),
            self.e_value.clone(),
            self.percent_identity.clone(),
        )
    }
}

#[pymethods]
impl TableRowText {
    /// The text of these values (pickle).
    #[new]
    fn new(
        max_score: String,
        total_score: String,
        query_cover: String,
        e_value: String,
        percent_identity: String,
    ) -> Self {
        Self {
            max_score,
            total_score,
            query_cover,
            e_value,
            percent_identity,
        }
    }

    /// The hash of the tuple of the values, so that equal texts hash alike.
    fn __hash__(&self, py: Python<'_>) -> PyResult<isize> {
        self.values().into_pyobject(py)?.hash()
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let text = |value: &str| PyString::new(py, value).repr();
        Ok(format!(
            "TableRowText(max_score={}, total_score={}, query_cover={}, e_value={}, \
             percent_identity={})",
            text(&self.max_score)?,
            text(&self.total_score)?,
            text(&self.query_cover)?,
            text(&self.e_value)?,
            text(&self.percent_identity)?,
        ))
    }

    fn __reduce__<'py>(&self, py: Python<'py>) -> (Bound<'py, PyType>, TableRowTexts) {
        (py.get_type::<Self>(), self.values())
    }
}
