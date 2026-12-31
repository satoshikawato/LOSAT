//! The columns that a caller names for the table of the HSPs (`columns=`): which they are, and
//! the values of those that `HspRecord` does not hold.
//!
//! Those come from the engine, batch after batch (`api::Batches::take_columns`), and go into the
//! table as they are: numbers as int64, text as the ids (`table::of_records`).

use std::sync::Arc;

use arrow_array::builder::{Int64Builder, LargeStringBuilder};
use arrow_array::ArrayRef;
use losat::api::{self, Column, ColumnData, ColumnValues};
use pyo3::prelude::*;

use crate::table::{record_column, RecordColumn, IDENTITY};
use crate::{exception, Failure, Written};

/// A column of the table, by where its values come from.
#[derive(Clone, Copy)]
pub enum TableColumn {
    /// The records hold them.
    Record(&'static RecordColumn),
    /// The engine cuts them from a report (`api::Batches::with_columns`).
    Report(Column),
}

impl TableColumn {
    fn name(&self) -> &'static str {
        match self {
            TableColumn::Record(column) => column.name,
            TableColumn::Report(column) => column.name(),
        }
    }
}

/// The names of a `columns=`, checked: the columns in the order asked, each once, without the
/// identity columns, which every table has.
#[pyclass(frozen, from_py_object, module = "pylosat._pylosat")]
#[derive(Clone)]
pub struct TableColumns {
    chosen: Vec<TableColumn>,
    /// Those that the records do not hold; `None` where there are none.
    report: Option<api::Columns>,
}

impl TableColumns {
    fn parse(names: &[String], with_reports: bool) -> Result<Self, api::Error> {
        let mut chosen: Vec<TableColumn> = Vec::new();
        for name in names {
            if IDENTITY.iter().any(|column| column.name == name) {
                continue;
            }
            let columns = match record_column(name) {
                Some(column) => vec![TableColumn::Record(column)],
                None => api::Columns::parse([name])
                    .map_err(|_| unknown(name))?
                    .iter()
                    .map(|column| match record_column(column.name()) {
                        Some(column) => TableColumn::Record(column),
                        None => TableColumn::Report(column),
                    })
                    .collect(),
            };
            for column in columns {
                if !chosen.iter().any(|own| own.name() == column.name()) {
                    chosen.push(column);
                }
            }
        }
        let report: Vec<&str> = chosen
            .iter()
            .filter(|column| matches!(column, TableColumn::Report(_)))
            .map(TableColumn::name)
            .collect();
        if with_reports && !report.is_empty() {
            return Err(report_only(&report));
        }
        let report = match report.is_empty() {
            true => None,
            false => Some(api::Columns::parse(report)?),
        };
        Ok(Self { chosen, report })
    }

    pub fn chosen(&self) -> &[TableColumn] {
        &self.chosen
    }

    pub fn report(&self) -> Option<&api::Columns> {
        self.report.as_ref()
    }
}

fn unknown(name: &str) -> api::Error {
    let text = format!(
        "'{name}' is not a column: columns= takes the field names of -outfmt 6, 'std', and the \
         table's own query_strand, sum_n and comp_adjust_method"
    );
    api::Error::Argv(text.into())
}

fn report_only(names: &[&str]) -> api::Error {
    let text = format!(
        "columns= cannot give {} in a call with outfmt=: leave out outfmt=, or ask for the column \
         in the report (outfmt=\"6 std {}\")",
        names.join(", "),
        names.join(" ")
    );
    api::Error::Argv(text.into())
}

#[pymethods]
impl TableColumns {
    /// The columns of `names` for a call that writes the reports `formats`. A name that is no
    /// column, or one that no call with reports has, is an `ArgumentError`, with an empty report
    /// for each format as every error before the search.
    #[new]
    fn new(names: Vec<String>, formats: Vec<String>) -> PyResult<Self> {
        Self::parse(&names, !formats.is_empty()).map_err(|error| {
            exception(Failure {
                error,
                written: Box::new(Written::nothing(formats)),
            })
        })
    }
}

enum Values {
    Int(Int64Builder),
    Text(LargeStringBuilder),
}

/// The values of the chosen columns that the records do not hold, of the batches so far.
#[derive(Default)]
pub struct ReportValues(Vec<(Column, Values)>);

impl ReportValues {
    /// Adds the values of the next batch for each column of `columns`.
    pub fn add(&mut self, columns: &api::Columns, batch: &ColumnValues) {
        for column in columns.iter() {
            let Some(data) = batch.get(column) else {
                continue;
            };
            let at = match self.0.iter().position(|(own, _)| *own == column) {
                Some(at) => at,
                None => {
                    let values = match data {
                        ColumnData::Int(_) => Values::Int(Int64Builder::new()),
                        _ => Values::Text(LargeStringBuilder::new()),
                    };
                    self.0.push((column, values));
                    self.0.len() - 1
                }
            };
            match (&mut self.0[at].1, data) {
                (Values::Int(values), ColumnData::Int(numbers)) => {
                    values.extend(numbers.iter().copied());
                }
                // The text as the ids': one U+FFFD per maximal ill-formed subpart of the bytes.
                (Values::Text(values), ColumnData::Text(text)) => text
                    .iter()
                    .for_each(|value| values.append_value(String::from_utf8_lossy(value))),
                _ => unreachable!("a column has numbers or text"),
            }
        }
    }

    /// The values of `column`, once, and whether they may be null.
    pub fn take(&mut self, column: Column) -> (ArrayRef, bool) {
        let at = self.0.iter().position(|(own, _)| *own == column);
        match self
            .0
            .swap_remove(at.expect("the batches gave the asked columns"))
            .1
        {
            Values::Int(mut values) => (Arc::new(values.finish()), true),
            Values::Text(mut values) => (Arc::new(values.finish()), false),
        }
    }
}
