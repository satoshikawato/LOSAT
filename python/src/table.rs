//! The HSPs of a search as one Arrow record batch.
//!
//! The batch is the only store of the HSPs on this side: `HspTable` hands it to Arrow's
//! consumers without a copy, an `Hsp` is a row of it, and pickle writes it as an Arrow IPC stream.
//! A table of a search asked for the rows of its subjects in NCBI's description table also holds
//! those (`SubjectRow`), which `QueryHits.subjects()` hands on.
//! Its columns are named as `-outfmt` names them, the default report's first (the `HspRecord`
//! fields that have no column keep their names); an `Hsp` has `HspRecord`'s field names. Each
//! value is the `HspRecord`'s, not rounded and never formatted here.

use std::io::Cursor;
use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::ffi_stream::FFI_ArrowArrayStream;
use arrow_array::types::{Float64Type, Int64Type};
use arrow_array::{
    Array, ArrayRef, Float64Array, Int64Array, LargeStringArray, RecordBatch, RecordBatchIterator,
};
use arrow_ipc::reader::StreamReader;
use arrow_ipc::writer::StreamWriter;
use arrow_schema::ArrowError;
use losat::api::{HspRecord, Strand};
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyCapsule, PySlice, PyTuple, PyType};

use crate::table_row::TableRow;

fn ints(hsps: &[HspRecord], value: impl Fn(&HspRecord) -> usize) -> ArrayRef {
    Arc::new(Int64Array::from_iter_values(
        hsps.iter().map(|hsp| value(hsp) as i64),
    ))
}

fn optional_ints(hsps: &[HspRecord], value: impl Fn(&HspRecord) -> Option<i64>) -> ArrayRef {
    Arc::new(hsps.iter().map(value).collect::<Int64Array>())
}

fn floats(hsps: &[HspRecord], value: impl Fn(&HspRecord) -> f64) -> ArrayRef {
    Arc::new(Float64Array::from_iter_values(hsps.iter().map(value)))
}

fn texts<'a, T: AsRef<str>>(
    hsps: &'a [HspRecord],
    value: impl Fn(&'a HspRecord) -> Option<T>,
) -> ArrayRef {
    Arc::new(hsps.iter().map(value).collect::<LargeStringArray>())
}

fn strand_name(strand: Option<Strand>) -> Option<&'static str> {
    strand.map(|strand| match strand {
        Strand::Plus => "plus",
        Strand::Minus => "minus",
    })
}

/// The table of `hsps`.
pub fn of_records(hsps: &[HspRecord]) -> RecordBatch {
    RecordBatch::try_from_iter_with_nullable([
        // The columns of `-outfmt 6`, in its order. The ids are text here: one U+FFFD per
        // maximal ill-formed subpart of their bytes (`Id::to_string_lossy`); the reports keep
        // the bytes.
        (
            "qaccver",
            texts(hsps, |hsp| Some(hsp.query_id.to_string_lossy())),
            false,
        ),
        (
            "saccver",
            texts(hsps, |hsp| Some(hsp.subject_id.to_string_lossy())),
            false,
        ),
        ("pident", floats(hsps, HspRecord::percent_identity), false),
        ("length", ints(hsps, |hsp| hsp.length), false),
        (
            "mismatch",
            optional_ints(hsps, |hsp| Some(hsp.mismatch)),
            false,
        ),
        ("gapopen", ints(hsps, |hsp| hsp.gap_open), false),
        ("qstart", ints(hsps, |hsp| hsp.q_start), false),
        ("qend", ints(hsps, |hsp| hsp.q_end), false),
        ("sstart", ints(hsps, |hsp| hsp.s_start), false),
        ("send", ints(hsps, |hsp| hsp.s_end), false),
        ("evalue", floats(hsps, |hsp| hsp.e_value), false),
        ("bitscore", floats(hsps, |hsp| hsp.bit_score), false),
        // Other columns of `-outfmt`.
        (
            "score",
            optional_ints(hsps, |hsp| Some(i64::from(hsp.raw_score))),
            false,
        ),
        ("nident", ints(hsps, |hsp| hsp.num_ident), false),
        ("positive", ints(hsps, |hsp| hsp.num_positives), false),
        ("gaps", ints(hsps, |hsp| hsp.gaps), false),
        ("qlen", ints(hsps, |hsp| hsp.query_length), false),
        ("slen", ints(hsps, |hsp| hsp.subject_length), false),
        (
            "qframe",
            optional_ints(hsps, |hsp| hsp.query_frame.map(i64::from)),
            true,
        ),
        (
            "sframe",
            optional_ints(hsps, |hsp| hsp.subject_frame.map(i64::from)),
            true,
        ),
        (
            "sstrand",
            texts(hsps, |hsp| strand_name(hsp.subject_strand)),
            true,
        ),
        (
            "qseq",
            texts(hsps, |hsp| hsp.query_aligned.as_deref()),
            true,
        ),
        (
            "sseq",
            texts(hsps, |hsp| hsp.subject_aligned.as_deref()),
            true,
        ),
        // The fields of `HspRecord` without a column.
        (
            "query_strand",
            texts(hsps, |hsp| strand_name(hsp.query_strand)),
            true,
        ),
        (
            "sum_n",
            optional_ints(hsps, |hsp| hsp.sum_n.map(i64::from)),
            true,
        ),
        (
            "comp_adjust_method",
            optional_ints(hsps, |hsp| hsp.comp_adjust_method.map(i64::from)),
            true,
        ),
        ("index", ints(hsps, |hsp| hsp.index), false),
        ("q_idx", ints(hsps, |hsp| hsp.q_idx), false),
        ("s_idx", ints(hsps, |hsp| hsp.s_idx), false),
        ("rank", ints(hsps, |hsp| hsp.rank), false),
        ("round", ints(hsps, |hsp| hsp.round as usize), false),
        (
            "occurrence",
            optional_ints(hsps, |hsp| hsp.occurrence.map(i64::from)),
            true,
        ),
    ])
    .expect("the columns have one length")
}

/// The batch as the bytes of an Arrow IPC stream.
fn ipc_bytes(batch: &RecordBatch) -> Result<Vec<u8>, ArrowError> {
    let mut bytes = Vec::new();
    let mut writer = StreamWriter::try_new(&mut bytes, batch.schema_ref())?;
    writer.write(batch)?;
    writer.finish()?;
    drop(writer);
    Ok(bytes)
}

/// The batch that `ipc_bytes` wrote.
fn of_ipc_bytes(bytes: &[u8]) -> Result<RecordBatch, ArrowError> {
    let mut reader = StreamReader::try_new(Cursor::new(bytes), None)?;
    reader
        .next()
        .ok_or_else(|| ArrowError::IpcError("no batch in the stream".to_string()))?
}

fn value_error(error: ArrowError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

/// The sorted positions where the values of a sorted column change, as `(value, start, end)`.
fn runs<T: PartialEq + Copy>(values: &[T]) -> impl Iterator<Item = (T, usize, usize)> + '_ {
    let mut start = 0;
    values
        .chunk_by(|left, right| left == right)
        .map(move |run| {
            let this = (run[0], start, start + run.len());
            start += run.len();
            this
        })
}

/// A subject's row in NCBI's description table (`SubjectHits.row`): the subject whose first HSP
/// has the `index` `first`.
#[derive(Clone, Copy, PartialEq)]
pub struct SubjectRow {
    pub first: i64,
    pub row: TableRow,
}

/// What pickle keeps of a `SubjectRow`: `first` and the fields of the row.
type PickledRow = (i64, f64, f64, Option<i64>, f64, f64);

/// The HSPs of a search: one row per HSP, in the order of the final hit list.
///
/// A table has `len`, indexing (an `Hsp`), slicing (a table) and iteration, and any Arrow
/// consumer reads it without a copy through `__arrow_c_stream__`: `pyarrow.table`,
/// `polars.DataFrame` and `pandas.DataFrame.from_arrow`, given the table.
///
/// The ids (`qaccver`, `saccver`) are text, with one U+FFFD per maximal ill-formed subpart of
/// their bytes, as `bytes.decode("utf-8", "replace")` gives; the exact bytes are those of the
/// HSP's row in a report, `report.bytes[report.spans[hsp.index]]`.
///
/// A part of a table (a slice, a query's, a subject's, a round's) shares the search's columns and
/// copies nothing; Arrow, pickle and equality take out its rows alone.
#[pyclass(frozen, sequence, module = "pylosat._pylosat")]
pub struct HspTable {
    // A table is rows `start..start + len` of the search's batch, which the tables of its
    // queries, subjects and rounds share: a part is made without slicing the batch's columns,
    // which are sliced where a caller takes the rows out (`sliced`).
    batch: Arc<RecordBatch>,
    start: usize,
    len: usize,
    /// The rows of the search's subjects in NCBI's description table, in the order of `first`
    /// (`SubjectHits.row`), which the parts of the table share; `None` where the search was not
    /// asked for them.
    subject_rows: Option<Arc<[SubjectRow]>>,
}

impl HspTable {
    pub fn new(batch: RecordBatch) -> Self {
        Self::with_subject_rows(batch, None)
    }

    /// The table of `batch`, with the rows of its subjects in the description table
    /// (`subject_rows`, in the order of `first`) where the search was asked for them.
    pub fn with_subject_rows(batch: RecordBatch, subject_rows: Option<Vec<SubjectRow>>) -> Self {
        Self {
            len: batch.num_rows(),
            batch: Arc::new(batch),
            start: 0,
            subject_rows: subject_rows.map(Arc::from),
        }
    }

    /// Rows `start..end` of the table, which shares its batch and its subjects' rows.
    fn rows(&self, start: usize, end: usize) -> Self {
        Self {
            batch: self.batch.clone(),
            start: self.start + start,
            len: end - start,
            subject_rows: self.subject_rows.clone(),
        }
    }

    /// The table's rows of the batch.
    fn sliced(&self) -> RecordBatch {
        self.batch.slice(self.start, self.len)
    }

    fn sorted_ints(&self, name: &str) -> &[i64] {
        let values: &[i64] = self
            .batch
            .column_by_name(name)
            .expect("a column of the table")
            .as_primitive::<Int64Type>()
            .values();
        &values[self.start..self.start + self.len]
    }

    /// The description table's rows of the subjects whose first HSP is a row of the table: those
    /// from its first `index` to its last, which grows with the rows.
    fn own_subject_rows(&self) -> &[SubjectRow] {
        let Some(rows) = self.subject_rows.as_deref() else {
            return &[];
        };
        let indices = self.sorted_ints("index");
        let (Some(&first), Some(&last)) = (indices.first(), indices.last()) else {
            return &[];
        };
        let start = rows.partition_point(|row| row.first < first);
        let end = rows.partition_point(|row| row.first <= last).max(start);
        &rows[start..end]
    }
}

/// The row of the subject whose first HSP has the `index` `first` in `rows` (in the order of
/// `first`), where it has one.
fn subject_row(rows: &[SubjectRow], first: i64) -> Option<TableRow> {
    rows.binary_search_by_key(&first, |row| row.first)
        .ok()
        .map(|at| rows[at].row)
}

#[pymethods]
impl HspTable {
    /// The table of an Arrow IPC stream of a table, with the rows of its subjects in the
    /// description table where its search was asked for them (pickle).
    #[new]
    #[pyo3(signature = (bytes, subject_rows=None))]
    fn from_ipc(bytes: &[u8], subject_rows: Option<Vec<PickledRow>>) -> PyResult<Self> {
        let batch = of_ipc_bytes(bytes).map_err(value_error)?;
        if batch.schema() != of_records(&[]).schema() {
            return Err(PyValueError::new_err(
                "the stream does not hold a table of this version of pylosat",
            ));
        }
        let subject_rows = subject_rows.map(|rows| {
            let mut rows: Vec<SubjectRow> = rows
                .into_iter()
                .map(|(first, max, total, cover, e_value, identity)| SubjectRow {
                    first,
                    row: TableRow::new(max, total, cover, e_value, identity),
                })
                .collect();
            rows.sort_by_key(|row| row.first);
            rows
        });
        Ok(Self::with_subject_rows(batch, subject_rows))
    }

    /// The column names.
    #[getter]
    fn columns(&self) -> Vec<String> {
        let schema = self.batch.schema();
        schema
            .fields()
            .iter()
            .map(|field| field.name().clone())
            .collect()
    }

    fn __len__(&self) -> usize {
        self.len
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        if let Ok(slice) = key.cast::<PySlice>() {
            let indices = slice.indices(self.__len__() as isize)?;
            if indices.step != 1 {
                return Err(PyValueError::new_err("a table slices with step 1"));
            }
            let start = indices.start as usize;
            let table = self.rows(start, start + indices.slicelength);
            return Ok(table.into_pyobject(py)?.into_any().unbind());
        }
        let index: isize = key.extract()?;
        let length = self.__len__() as isize;
        let row = if index < 0 { index + length } else { index };
        if !(0..length).contains(&row) {
            return Err(PyIndexError::new_err("the table has no such row"));
        }
        let hsp = Hsp {
            batch: self.batch.clone(),
            row: self.start + row as usize,
        };
        Ok(hsp.into_pyobject(py)?.into_any().unbind())
    }

    /// Equal tables have the same HSPs and the same rows of their subjects in the description
    /// table.
    fn __eq__(&self, other: &Self) -> bool {
        self.sliced() == other.sliced() && self.own_subject_rows() == other.own_subject_rows()
    }

    fn __repr__(&self) -> String {
        format!("<HspTable: {} HSPs>", self.__len__())
    }

    /// The Arrow PyCapsule interface. A requested schema may be ignored (best effort, as the
    /// interface says): the columns have one type each.
    #[pyo3(signature = (requested_schema=None))]
    fn __arrow_c_stream__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyCapsule>> {
        let _ = requested_schema;
        let schema = self.batch.schema();
        let batches = [Ok(self.sliced())];
        let reader = RecordBatchIterator::new(batches, schema);
        let stream = FFI_ArrowArrayStream::new(Box::new(reader));
        PyCapsule::new_with_value(py, stream, c"arrow_array_stream")
    }

    /// The class and the arguments of `from_ipc`: the table's rows, and the rows of its subjects
    /// in the description table where its search was asked for them.
    fn __reduce__<'py>(
        &self,
        py: Python<'py>,
    ) -> PyResult<(Bound<'py, PyType>, Bound<'py, PyTuple>)> {
        let bytes = py
            .detach(|| ipc_bytes(&self.sliced()))
            .map_err(value_error)?;
        let bytes = PyBytes::new(py, &bytes);
        let arguments = match self.subject_rows {
            None => (bytes,).into_pyobject(py)?,
            Some(_) => {
                let rows: Vec<PickledRow> = self
                    .own_subject_rows()
                    .iter()
                    .map(|row| {
                        let (max, total, cover, e_value, identity) = row.row.values();
                        (row.first, max, total, cover, e_value, identity)
                    })
                    .collect();
                (bytes, rows).into_pyobject(py)?
            }
        };
        Ok((py.get_type::<Self>(), arguments))
    }

    /// The rows of query `q_idx`: the rows of a query lie together, in the order of the queries.
    fn _query(&self, q_idx: i64) -> Self {
        let values = self.sorted_ints("q_idx");
        let start = values.partition_point(|&value| value < q_idx);
        let end = values.partition_point(|&value| value <= q_idx);
        self.rows(start, end)
    }

    /// `(s_idx, round, rows, row)` of each run of consecutive rows of a query with one subject,
    /// round and pattern occurrence (`Hsp.occurrence`), in their order: `row` is the subject's row
    /// in the description table (`SubjectHits.row`), where the search was asked for them and the
    /// table has one.
    fn _subjects(&self) -> Vec<(i64, i64, Self, Option<TableRow>)> {
        let occurrences = self
            .batch
            .column_by_name("occurrence")
            .expect("a column of the table")
            .as_primitive::<Int64Type>();
        let keys: Vec<(i64, i64, Option<i64>)> = self
            .sorted_ints("s_idx")
            .iter()
            .copied()
            .zip(self.sorted_ints("round").iter().copied())
            .enumerate()
            .map(|(at, (s_idx, round))| {
                let at = self.start + at;
                let occurrence = occurrences.is_valid(at).then(|| occurrences.value(at));
                (s_idx, round, occurrence)
            })
            .collect();
        let rows = self
            .subject_rows
            .as_deref()
            .map(|rows| (rows, self.sorted_ints("index")));
        runs(&keys)
            .map(|((s_idx, round, _), start, end)| {
                let row = rows.and_then(|(rows, indices)| subject_row(rows, indices[start]));
                (s_idx, round, self.rows(start, end), row)
            })
            .collect()
    }

    /// The rows of round `round` of a query's rows, which hold each round together in order.
    fn _round(&self, round: i64) -> Self {
        let values = self.sorted_ints("round");
        let start = values.partition_point(|&value| value < round);
        let end = values.partition_point(|&value| value <= round);
        self.rows(start, end)
    }
}

/// What pickle calls to make an `Hsp` again: the class, its table of one row, the row.
type HspReduction<'py> = (Bound<'py, PyType>, (Py<HspTable>, usize));

/// One HSP: a row of its table, with the field names of LOSAT's `HspRecord`.
#[pyclass(frozen, module = "pylosat._pylosat")]
pub struct Hsp {
    batch: Arc<RecordBatch>,
    row: usize,
}

impl Hsp {
    fn column(&self, name: &str) -> &dyn Array {
        self.batch
            .column_by_name(name)
            .expect("a column of the table")
            .as_ref()
    }

    fn int(&self, name: &str) -> i64 {
        self.column(name)
            .as_primitive::<Int64Type>()
            .value(self.row)
    }

    fn float(&self, name: &str) -> f64 {
        self.column(name)
            .as_primitive::<Float64Type>()
            .value(self.row)
    }

    fn optional_int(&self, name: &str) -> Option<i64> {
        let column = self.column(name).as_primitive::<Int64Type>();
        column.is_valid(self.row).then(|| column.value(self.row))
    }

    fn text(&self, name: &str) -> Option<String> {
        let column = self.column(name).as_string::<i64>();
        column
            .is_valid(self.row)
            .then(|| column.value(self.row).to_string())
    }

    fn required_text(&self, name: &str) -> String {
        self.column(name)
            .as_string::<i64>()
            .value(self.row)
            .to_string()
    }

    fn one_row(&self) -> RecordBatch {
        self.batch.slice(self.row, 1)
    }

    /// The 0-based half-open interval of a row's `start` and `end` on the plus strand, as
    /// `HspRecord::query_range` and `subject_range` give it.
    fn plus_interval<'py>(&self, py: Python<'py>, start: i64, end: i64) -> Bound<'py, PySlice> {
        PySlice::new(
            py,
            (start.min(end) - 1) as isize,
            start.max(end) as isize,
            1,
        )
    }
}

#[pymethods]
impl Hsp {
    /// Row `row` of `table` (pickle).
    #[new]
    fn new(table: &HspTable, row: usize) -> PyResult<Self> {
        if row >= table.len {
            return Err(PyIndexError::new_err("the table has no such row"));
        }
        Ok(Self {
            batch: table.batch.clone(),
            row: table.start + row,
        })
    }

    #[getter]
    fn index(&self) -> i64 {
        self.int("index")
    }

    #[getter]
    fn q_idx(&self) -> i64 {
        self.int("q_idx")
    }

    #[getter]
    fn s_idx(&self) -> i64 {
        self.int("s_idx")
    }

    #[getter]
    fn rank(&self) -> i64 {
        self.int("rank")
    }

    #[getter]
    fn round(&self) -> i64 {
        self.int("round")
    }

    /// psiblast's PHI-BLAST round (`phi_pattern`): the pattern occurrence in the query whose
    /// result holds the HSP (1-based); `None` in every other search and round.
    #[getter]
    fn occurrence(&self) -> Option<i64> {
        self.optional_int("occurrence")
    }

    /// `qaccver`, as text: its bytes with one U+FFFD per maximal ill-formed subpart, as
    /// `bytes.decode("utf-8", "replace")` gives; `report.bytes[report.spans[hsp.index]]` holds
    /// the row with the exact bytes.
    #[getter]
    fn query_id(&self) -> String {
        self.required_text("qaccver")
    }

    /// `saccver`, as text, as `query_id`.
    #[getter]
    fn subject_id(&self) -> String {
        self.required_text("saccver")
    }

    #[getter]
    fn raw_score(&self) -> i64 {
        self.int("score")
    }

    #[getter]
    fn bit_score(&self) -> f64 {
        self.float("bitscore")
    }

    #[getter]
    fn e_value(&self) -> f64 {
        self.float("evalue")
    }

    #[getter]
    fn percent_identity(&self) -> f64 {
        self.float("pident")
    }

    #[getter]
    fn q_start(&self) -> i64 {
        self.int("qstart")
    }

    #[getter]
    fn q_end(&self) -> i64 {
        self.int("qend")
    }

    #[getter]
    fn s_start(&self) -> i64 {
        self.int("sstart")
    }

    #[getter]
    fn s_end(&self) -> i64 {
        self.int("send")
    }

    #[getter]
    fn query_strand(&self) -> Option<String> {
        self.text("query_strand")
    }

    #[getter]
    fn subject_strand(&self) -> Option<String> {
        self.text("sstrand")
    }

    #[getter]
    fn query_frame(&self) -> Option<i64> {
        self.optional_int("qframe")
    }

    #[getter]
    fn subject_frame(&self) -> Option<i64> {
        self.optional_int("sframe")
    }

    #[getter]
    fn query_length(&self) -> i64 {
        self.int("qlen")
    }

    #[getter]
    fn subject_length(&self) -> i64 {
        self.int("slen")
    }

    #[getter]
    fn length(&self) -> i64 {
        self.int("length")
    }

    #[getter]
    fn num_ident(&self) -> i64 {
        self.int("nident")
    }

    #[getter]
    fn num_positives(&self) -> i64 {
        self.int("positive")
    }

    #[getter]
    fn mismatch(&self) -> i64 {
        self.int("mismatch")
    }

    #[getter]
    fn gap_open(&self) -> i64 {
        self.int("gapopen")
    }

    #[getter]
    fn gaps(&self) -> i64 {
        self.int("gaps")
    }

    #[getter]
    fn sum_n(&self) -> Option<i64> {
        self.optional_int("sum_n")
    }

    #[getter]
    fn comp_adjust_method(&self) -> Option<i64> {
        self.optional_int("comp_adjust_method")
    }

    #[getter]
    fn query_aligned(&self) -> Option<String> {
        self.text("qseq")
    }

    #[getter]
    fn subject_aligned(&self) -> Option<String> {
        self.text("sseq")
    }

    /// The query interval as a 0-based slice on the record's plus strand.
    #[getter]
    fn query_range<'py>(&self, py: Python<'py>) -> Bound<'py, PySlice> {
        self.plus_interval(py, self.q_start(), self.q_end())
    }

    /// The subject interval as a 0-based slice on the record's plus strand.
    #[getter]
    fn subject_range<'py>(&self, py: Python<'py>) -> Bound<'py, PySlice> {
        self.plus_interval(py, self.s_start(), self.s_end())
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.one_row() == other.one_row()
    }

    fn __repr__(&self) -> String {
        format!(
            "Hsp(query_id={:?}, subject_id={:?}, q_start={}, q_end={}, s_start={}, s_end={}, \
             raw_score={}, e_value={:?})",
            self.query_id(),
            self.subject_id(),
            self.q_start(),
            self.q_end(),
            self.s_start(),
            self.s_end(),
            self.raw_score(),
            self.e_value(),
        )
    }

    fn __reduce__<'py>(&self, py: Python<'py>) -> PyResult<HspReduction<'py>> {
        let table = Py::new(py, HspTable::new(self.one_row()))?;
        Ok((py.get_type::<Self>(), (table, 0)))
    }
}
