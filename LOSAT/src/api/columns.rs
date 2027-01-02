//! The columns of `-outfmt 6` that a caller of `run_batches` names (`Batches::with_columns`),
//! among them those that `HspRecord` does not hold: titles, taxonomy, coverage, BTOP, the ids'
//! other forms.
//!
//! The batch's search writes them as an ordinary tabular report into memory, in place of the
//! default one that it writes to nothing, and each value is cut from its HSP's row. The formatter
//! stays the one producer of the values: nothing here computes or formats one. The report holds
//! the default fields too, so that the search takes, refuses and counts what it does without
//! columns (`ColumnReport::of`).
//!
//! A row with a tab between its fields and nowhere else has one reading, and so has a row of
//! which one field alone may hold a tab. Where the caller's own records hold one and two or more
//! fields may show it, the search writes these fields with commas as well (outfmt 10; psiblast
//! ignores another delimiter, `delim=`, `TabularSpec::of_app`): the two rows of an HSP then end
//! with the same bytes but for their delimiters (`split_as`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
#![warn(missing_docs, unused)]

use std::io::{self, Write};
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use super::error::Error;
use super::input::Inputs;
use super::local_blast::{
    FormatObserver, FormatOutput, FormatRefusal, FoundSubject, HspIndex, OutputSink, PhiOccurrence,
    ReportedSubject,
};
use super::program::Program;
use super::run::CountingWriter;
use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
use crate::report::defline::first_word;
use crate::report::query_warnings::SearchMessage;
use crate::report::subject_scores::SubjectScores;
use crate::report::tabular::TabularField::{self, *};
use crate::report::tabular::STD_FIELDS;

/// A column of `-outfmt 6`, by its field name (`qseqid`, `stitle`, `qcovs`, ...).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Column(TabularField);

impl Column {
    /// The column of a field name of `-outfmt 6`; `None` for another word.
    pub fn from_name(name: &str) -> Option<Self> {
        TabularField::from_name(name).map(Column)
    }

    /// The field name.
    pub fn name(self) -> &'static str {
        self.0.name()
    }

    /// Whether an [`HspRecord`](super::HspRecord) holds the value, as a field or as a method
    /// ([`percent_identity`](super::HspRecord::percent_identity),
    /// [`percent_positives`](super::HspRecord::percent_positives)). The other columns come from
    /// [`ColumnValues`]. In two cases the report's row has other values than the record: an HSP of
    /// the length 0 (`-ungapped`), and a subject that the report cannot look up, whose row has no
    /// counts.
    pub fn in_record(self) -> bool {
        matches!(
            self.0,
            QueryAccessionVersion
                | SubjectAccessionVersion
                | PercentIdentical
                | PercentPositives
                | AlignmentLength
                | Mismatches
                | GapOpenings
                | QueryStart
                | QueryEnd
                | SubjectStart
                | SubjectEnd
                | Evalue
                | BitScore
                | Score
                | NumIdentical
                | Positives
                | Gaps
                | QueryLength
                | SubjectLength
                | QueryFrame
                | SubjectFrame
                | SubjectStrand
                | QuerySeq
                | SubjectSeq
        )
    }

    /// Whether the column's values are numbers (`ColumnData::Int`).
    fn is_number(self) -> bool {
        matches!(
            self.0,
            QueryGi
                | SubjectGi
                | SubjectTaxId
                | QueryCovHsp
                | QueryCovSubject
                | QueryCovUniqSubject
        )
    }

    /// The part of a search from which the text may get a tab; `None` for text without one.
    /// The titles have none: a caller's subject record has `N/A`, and the reports refuse a
    /// database's title with such a byte or show it with another
    /// (`common::database::check_reported_title`).
    fn tabs_from(self) -> Option<TabSource> {
        match self.0 {
            QuerySeqId | QueryAccession | QueryAccessionVersion => Some(TabSource::QueryId),
            SubjectSeqId | SubjectAccession | SubjectAccessionVersion => Some(TabSource::SubjectId),
            SubjectAllSeqIds | SubjectAllAccessions => Some(TabSource::EveryId),
            Btop => Some(TabSource::Letters),
            SubjectSuperKingdom | SubjectSuperKingdoms => Some(TabSource::Taxonomy),
            _ => None,
        }
    }
}

/// What may give a column a tab. The report with commas writes each of these columns as the one
/// with tabs does; it quotes others, the scientific, common and BLAST names (`x_IsCsv`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TabSource {
    /// The query's id: the title's text before its first space.
    QueryId,
    /// The subject's id, as the query's. The reports refuse a database's id with such a byte or
    /// show it with another (`common::database::check_reported_title`).
    SubjectId,
    /// The ids of every definition line of the subject: its own, or the query's, whose record a
    /// row shows where the scope finds the query by its generated id (`report::shown_bioseq`).
    EveryId,
    /// The letters, which BLASTN writes as the record holds them.
    Letters,
    /// The super kingdom, the rest of its line of the taxonomy database after three tabs
    /// (`seqdb::taxdb`).
    Taxonomy,
}

/// Whether a source holds a tab in a call.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Tabs {
    No,
    /// Not known: a taxonomy database, a file whose sequence is the query.
    Unknown,
    /// A record of the caller holds one.
    Yes,
}

impl Tabs {
    fn of(found: bool) -> Self {
        match found {
            true => Tabs::Yes,
            false => Tabs::No,
        }
    }
}

impl TabSource {
    /// Whether the source holds a tab in a search of `inputs` by `program`: one pass over the
    /// records' titles, for `Letters` over their letters.
    fn tabs(self, program: Program, inputs: &Inputs) -> Tabs {
        let holds = |bytes: &[u8]| bytes.contains(&b'\t');
        // Leading spaces are none of a title's.
        let id = |record: &FastaRecord| {
            holds(record.local_id.as_bytes())
                || (holds(record.title()) && {
                    let title = record.title();
                    let start = title.iter().position(|&byte| byte != b' ').unwrap_or(0);
                    holds(first_word(&title[start..]))
                })
        };
        match self {
            TabSource::QueryId if inputs.query_file.is_some() => Tabs::Unknown,
            TabSource::QueryId => Tabs::of(inputs.query.iter().any(id)),
            TabSource::SubjectId => Tabs::of(inputs.subject.iter().any(id)),
            TabSource::EveryId => {
                let of = |source: TabSource| source.tabs(program, inputs);
                of(TabSource::QueryId).max(of(TabSource::SubjectId))
            }
            TabSource::Letters => Tabs::of(
                program == Program::Blastn
                    && [inputs.query, inputs.subject]
                        .into_iter()
                        .flatten()
                        .any(|record| holds(record.seq())),
            ),
            TabSource::Taxonomy if inputs.database => Tabs::Unknown,
            TabSource::Taxonomy => Tabs::No,
        }
    }
}

/// The columns that a caller asks for ([`Batches::with_columns`](super::Batches::with_columns)),
/// in the order asked, each once.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Columns {
    asked: Vec<Column>,
    /// The asked columns that the records do not hold, in the order asked.
    cut: Vec<Column>,
}

impl Columns {
    /// The columns of these names, each a field name of `-outfmt 6` or `std`, the twelve default
    /// fields. A repeated name counts once. Another word, and a name with the `-` that takes a
    /// field out of an `-outfmt` value, is refused ([`Error::Argv`]), where the command line
    /// ignores it.
    pub fn parse<I>(names: I) -> Result<Self, Error>
    where
        I: IntoIterator,
        I::Item: AsRef<str>,
    {
        let mut asked: Vec<Column> = Vec::new();
        for name in names {
            let name = name.as_ref();
            let one;
            let fields: &[TabularField] = if name == "std" {
                &STD_FIELDS
            } else {
                one = [TabularField::from_name(name).ok_or_else(|| {
                    Error::Argv(format!("'{name}' is not a column of -outfmt 6").into())
                })?];
                &one
            };
            for &field in fields {
                if !asked.contains(&Column(field)) {
                    asked.push(Column(field));
                }
            }
        }
        let cut = asked
            .iter()
            .copied()
            .filter(|column| !column.in_record())
            .collect();
        Ok(Columns { asked, cut })
    }

    /// The columns, in the order asked.
    pub fn iter(&self) -> impl Iterator<Item = Column> + '_ {
        self.asked.iter().copied()
    }

    /// The columns of a batch without HSPs.
    pub(super) fn no_values(&self) -> ColumnValues {
        ColumnValues {
            rows: 0,
            columns: self
                .cut
                .iter()
                .map(|&column| {
                    let data = if column.is_number() {
                        ColumnData::Int(Vec::new())
                    } else {
                        ColumnData::Text(TextColumn::default())
                    };
                    (column, data)
                })
                .collect(),
        }
    }
}

/// The tabular report of a search from which the columns of its batches are cut.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ColumnReport {
    /// The report's fields: the place of each in `Columns::cut`, `None` for one that was not
    /// asked for. Empty where nothing is to be cut.
    fields: Vec<Option<usize>>,
    /// How many of the last fields may hold a tab.
    may_hold_tabs: usize,
    /// Whether a row with more tabs still has one reading: one field alone may hold them, or none
    /// of those that may was asked for.
    one_reading: bool,
    /// The `-outfmt` values of the search: the report with tabs and, where a row could have two
    /// readings, the one with commas. None where nothing is to be cut.
    outfmts: Vec<Vec<u8>>,
}

impl ColumnReport {
    /// The report that holds the columns `cut` in a search of `inputs` by `program`: the fields
    /// that hold no tab there, then those that may.
    ///
    /// The fields of `std` are always there. With them the search is that of the default report
    /// that a batch without columns writes: what it refuses, how it ends at a subject whose load throws
    /// (`FormatThrow`). `staxids` stands with `sscinames` and `scomnames`, which then have an entry
    /// for each taxid without a name (`report::tabular`'s `RowNames::of`).
    fn of(cut: &[Column], program: Program, inputs: &Inputs) -> Self {
        if cut.is_empty() {
            return ColumnReport {
                fields: Vec::new(),
                may_hold_tabs: 0,
                one_reading: true,
                outfmts: Vec::new(),
            };
        }
        let asked = |field| cut.iter().any(|column| column.0 == field);
        // The records are read only where a column that may hold a tab is asked for: else the
        // ids of `std`, then the last fields, need no cut.
        let reads_records = cut.iter().any(|column| column.tabs_from().is_some());
        let mut known: Vec<(TabSource, Tabs)> = Vec::new();
        let mut tabs = |column: Column| match column.tabs_from() {
            None => Tabs::No,
            Some(_) if !reads_records => Tabs::Unknown,
            Some(source) => match known.iter().find(|(own, _)| *own == source) {
                Some(&(_, tabs)) => tabs,
                None => {
                    let tabs = source.tabs(program, inputs);
                    known.push((source, tabs));
                    tabs
                }
            },
        };
        let names = asked(SubjectSciNames) || asked(SubjectCommonNames);
        let staxids = (names && !asked(SubjectTaxIds)).then_some(SubjectTaxIds);
        let mut fields: Vec<(Column, Option<usize>, Tabs)> = STD_FIELDS
            .into_iter()
            .chain(staxids)
            .map(|field| (Column(field), None))
            .chain(cut.iter().enumerate().map(|(at, &cut)| (cut, Some(at))))
            .map(|(column, at)| (column, at, tabs(column)))
            .collect();
        fields.sort_by_key(|(_, _, tabs)| *tabs != Tabs::No);
        let first = fields.partition_point(|(_, _, tabs)| *tabs == Tabs::No);
        let (safe, last) = fields.split_at(first);
        let one_reading = last.len() == 1
            || (!last.is_empty() && last.iter().all(|(_, place, _)| place.is_none()));
        let outfmt = |number: &str, columns: &mut dyn Iterator<Item = Column>| {
            columns.fold(number.as_bytes().to_vec(), |mut outfmt, column| {
                outfmt.push(b' ');
                outfmt.extend_from_slice(column.name().as_bytes());
                outfmt
            })
        };
        let column = |(column, ..): &(Column, Option<usize>, Tabs)| *column;
        let mut outfmts = vec![outfmt("6", &mut fields.iter().map(column))];
        if !one_reading && last.iter().any(|(_, _, tabs)| *tabs == Tabs::Yes) {
            // A field before the first comma, and the ids of `std`, with which the two reports
            // have one answer to a load that throws.
            let before = safe.iter().map(column).filter(|column| {
                matches!(
                    column.0,
                    QueryAccessionVersion | SubjectAccessionVersion | AlignmentLength
                )
            });
            outfmts.push(outfmt("10", &mut before.chain(last.iter().map(column))));
        }
        ColumnReport {
            may_hold_tabs: last.len(),
            one_reading,
            outfmts,
            fields: fields.into_iter().map(|(_, at, _)| at).collect(),
        }
    }

    /// A writer for each report; none where the records hold every column asked.
    pub(super) fn writers(&self) -> Vec<ReportWriter> {
        (0..self.outfmts.len())
            .map(|report| ReportWriter {
                kept: CountingWriter::new(),
                rows_with_tabs: report > 0,
            })
            .collect()
    }

    /// The search's outputs for the reports, into `writers`.
    pub(super) fn outputs<'a>(&'a self, writers: &'a mut [ReportWriter]) -> Vec<FormatOutput<'a>> {
        self.outfmts
            .iter()
            .zip(writers)
            .map(|(outfmt, writer)| FormatOutput {
                outfmt,
                refusal: FormatRefusal::FailsCall,
                sink: OutputSink::Writer(writer),
            })
            .collect()
    }

    /// The values of `columns` for the `hsps` records of a batch, which are those of the parts
    /// `lengths` of the search in turn (`parts::Finished`), from the reports in `writers` whose
    /// rows `rows` names.
    pub(super) fn cut(
        &self,
        columns: &Columns,
        writers: Vec<ReportWriter>,
        rows: RowRanges,
        hsps: usize,
        lengths: &[(usize, usize)],
    ) -> Result<ColumnValues, Error> {
        if let Some(text) = &rows.fault {
            return Err(fault(text));
        }
        let mut values = columns.no_values();
        values.rows = hsps;
        if self.outfmts.is_empty() {
            return Ok(values);
        }
        let written = |part: usize| rows.parts.get(part).map_or(0, |reports| reports[0].len());
        let paired = lengths
            .iter()
            .all(|&(part, length)| written(part) == length);
        let rows_written: usize = (0..rows.parts.len()).map(written).sum();
        let records: usize = lengths.iter().map(|&(_, length)| length).sum();
        if !paired || rows_written != records || records != hsps {
            return Err(fault("not a row for each HSP"));
        }
        let mut row_values: Vec<&[u8]> = Vec::with_capacity(self.fields.len());
        for &(part, length) in lengths {
            for index in 0..length {
                let row = |report: usize| -> Option<&[u8]> {
                    let range = rows.parts[part].get(report)?.get(index)?.clone()?;
                    writers[report].kept.bytes.get(range)?.strip_suffix(b"\n")
                };
                let tabs = row(0).ok_or_else(|| fault("an HSP without a row"))?;
                self.split(tabs, || row(1), &mut row_values)?;
                for (&at, value) in self.fields.iter().zip(&row_values) {
                    if let Some(at) = at {
                        let (_, data) = &mut values.columns[at];
                        data.push(value).ok_or_else(|| fault("no number"))?;
                    }
                }
            }
        }
        Ok(values)
    }

    /// Puts the values of `row`, a row with tabs, into `values`; `commas` gives the HSP's row with
    /// commas, for a row with a tab in a value.
    fn split<'r>(
        &self,
        row: &'r [u8],
        commas: impl FnOnce() -> Option<&'r [u8]>,
        values: &mut Vec<&'r [u8]>,
    ) -> Result<(), Error> {
        values.clear();
        values.extend(row.splitn(self.fields.len(), |&byte| byte == b'\t'));
        if values.len() != self.fields.len() {
            return Err(fault("a row without its fields"));
        }
        let more_tabs = values.last().is_some_and(|last| last.contains(&b'\t'));
        if !more_tabs || self.one_reading {
            return Ok(());
        }
        let first = self.fields.len() - self.may_hold_tabs;
        let start: usize = values[..first].iter().map(|value| value.len() + 1).sum();
        values.truncate(first);
        commas()
            .and_then(|commas| split_as(&row[start..], commas, values))
            .filter(|()| values.len() == self.fields.len())
            .ok_or_else(|| {
                let text = b"a value with a tab leaves the columns of a row without one reading: ";
                Error::Search([text, row].concat().into())
            })
    }
}

/// The error of a batch whose rows are not the report's: a fault of the engine.
fn fault(text: &str) -> Error {
    Error::Search(format!("internal error in the search's columns: {text}").into())
}

/// Adds the values of `tabs`, fields with a tab between them, to `values`; `commas` ends with the
/// same fields with commas between them, after another field. The bytes that differ are the
/// delimiters. `None` where they differ otherwise.
fn split_as<'r>(tabs: &'r [u8], commas: &[u8], values: &mut Vec<&'r [u8]>) -> Option<()> {
    let start = commas.len().checked_sub(tabs.len())?;
    if commas.get(..start)?.last() != Some(&b',') {
        return None;
    }
    let mut value = 0;
    for (at, bytes) in tabs.iter().zip(&commas[start..]).enumerate() {
        match bytes {
            (tab, comma) if tab == comma => {}
            (b'\t', b',') => {
                values.push(&tabs[value..at]);
                value = at + 1;
            }
            _ => return None,
        }
    }
    values.push(&tabs[value..]);
    Some(())
}

/// The writer of a report of the columns. The report with commas is read only for a row with a
/// tab in a value: with `rows_with_tabs`, the other rows are not kept. (The formatter writes a row
/// at once, `FormatProbe::whole_row`.)
pub(super) struct ReportWriter {
    kept: CountingWriter,
    rows_with_tabs: bool,
}

impl Write for ReportWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if self.rows_with_tabs && !data.contains(&b'\t') {
            return Ok(data.len());
        }
        self.kept.write(data)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.kept.flush()
    }
}

/// The values of the asked columns that the records do not hold, for the HSPs of one batch
/// ([`Batches::take_columns`](super::Batches::take_columns)): entry `n` of each column belongs to
/// `Batch::hsps[n]`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ColumnValues {
    rows: usize,
    columns: Vec<(Column, ColumnData)>,
}

impl ColumnValues {
    /// The values of `column`; `None` where it was not asked for or the records hold it
    /// ([`Column::in_record`]).
    pub fn get(&self, column: Column) -> Option<&ColumnData> {
        self.columns
            .iter()
            .find(|(own, _)| *own == column)
            .map(|(_, data)| data)
    }

    /// The number of HSPs of the batch.
    pub fn len(&self) -> usize {
        self.rows
    }

    /// Whether the batch has no HSPs.
    pub fn is_empty(&self) -> bool {
        self.rows == 0
    }
}

/// The values of one column, one per HSP.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ColumnData {
    /// The numbers of `qgi`, `sgi`, `staxid`, `qcovhsp`, `qcovs` and `qcovus`; `None` where the
    /// report writes `N/A`.
    Int(Vec<Option<i64>>),
    /// The text of every other column, as the report writes it: `N/A` for a missing value, the
    /// entries of `sallseqid`, `staxids`, `sscinames` and the like joined by `;`, those of
    /// `salltitles` by `<>`.
    Text(TextColumn),
}

impl ColumnData {
    /// Adds a report's value; `None` where a number is none.
    fn push(&mut self, value: &[u8]) -> Option<()> {
        match self {
            ColumnData::Int(values) => values.push(match value {
                b"N/A" => None,
                _ => Some(std::str::from_utf8(value).ok()?.parse().ok()?),
            }),
            ColumnData::Text(text) => {
                text.bytes.extend_from_slice(value);
                text.ends.push(text.bytes.len());
            }
        }
        Some(())
    }
}

/// The values of a text column: the bytes of the report, also those that are not UTF-8 (the
/// id of a record of a Latin-1 file, for example).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TextColumn {
    /// The values, one after the other.
    bytes: Vec<u8>,
    /// By value: where it ends in `bytes`.
    ends: Vec<usize>,
}

impl TextColumn {
    /// The number of values.
    pub fn len(&self) -> usize {
        self.ends.len()
    }

    /// Whether the column has no values.
    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    /// The value of HSP `index` of the batch; `None` past the last.
    pub fn get(&self, index: usize) -> Option<&[u8]> {
        let end = *self.ends.get(index)?;
        let start = index.checked_sub(1).map_or(0, |before| self.ends[before]);
        Some(&self.bytes[start..end])
    }

    /// The values, in the order of the HSPs.
    pub fn iter(&self) -> impl Iterator<Item = &[u8]> + '_ {
        (0..self.len()).filter_map(|index| self.get(index))
    }
}

/// The columns that the caller of a search's batches asked for (`Batches::with_columns`), and
/// those of the batch returned last until the caller takes them.
pub(super) struct BatchColumns {
    pub(super) columns: Columns,
    pub(super) report: ColumnReport,
    pub(super) values: Option<ColumnValues>,
}

impl BatchColumns {
    pub(super) fn new(columns: Columns, program: Program, inputs: &Inputs) -> Self {
        BatchColumns {
            report: ColumnReport::of(&columns.cut, program, inputs),
            columns,
            values: None,
        }
    }
}

/// Where the rows of the column reports are.
pub(super) struct RowRanges {
    positions: Vec<Arc<AtomicUsize>>,
    /// By report: the HSP whose row is being written, and where it started.
    open: Vec<Option<(HspIndex, usize)>>,
    /// By part of the search (`Parts`), report and HSP of the part: the row.
    parts: Vec<Vec<Vec<Option<Range<usize>>>>>,
    /// The part that the events now belong to.
    current: usize,
    /// The first event that does not fit `FormatObserver`'s contract.
    fault: Option<String>,
}

impl RowRanges {
    pub(super) fn new(writers: &[ReportWriter]) -> Self {
        RowRanges {
            positions: writers
                .iter()
                .map(|writer| writer.kept.position.clone())
                .collect(),
            open: vec![None; writers.len()],
            parts: vec![vec![Vec::new(); writers.len()]],
            current: 0,
            fault: None,
        }
    }

    /// The search's next events belong to part `part`, a new one or one that began before.
    fn part_begin(&mut self, part: usize) {
        if self.parts.len() <= part {
            self.parts
                .resize(part + 1, vec![Vec::new(); self.positions.len()]);
        }
        self.current = part;
    }

    fn row_begin(&mut self, format: usize, hsp: HspIndex) {
        let start = self.positions[format].load(Ordering::SeqCst);
        if self.open[format].replace((hsp, start)).is_some() {
            self.fault
                .get_or_insert(format!("the row of HSP {hsp} started inside another"));
        }
    }

    fn row_end(&mut self, format: usize, hsp: HspIndex) {
        let end = self.positions[format].load(Ordering::SeqCst);
        let begun = self.open[format].take();
        let rows = &mut self.parts[self.current][format];
        if rows.len() <= hsp {
            rows.resize(hsp + 1, None);
        }
        let stored = match begun {
            Some((open, start)) if open == hsp => rows[hsp].replace(start..end).is_none(),
            _ => false,
        };
        if !stored {
            self.fault.get_or_insert(format!(
                "the row of HSP {hsp} ended without a start, or twice"
            ));
        }
    }
}

/// The observer of a batch whose caller asked for columns: the batch's own, which gets every
/// event, and the rows of the column reports. `part` tells the part of the search that the
/// batch's observer fills now.
pub(super) struct ColumnObserver<'a, O> {
    pub(super) batch: &'a mut O,
    pub(super) part: fn(&O) -> usize,
    pub(super) rows: &'a mut RowRanges,
}

impl<O: FormatObserver> FormatObserver for ColumnObserver<'_, O> {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.batch.hsp_begin(format, hsp);
        self.rows.row_begin(format, hsp);
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        self.batch.hsp_end(format, hsp);
        self.rows.row_end(format, hsp);
    }

    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        self.batch.subject_begin(format, first_hsp);
    }

    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        self.batch.subject_end(format, first_hsp);
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.batch.query_stats(q_idx, stats);
    }

    fn search_messages(&mut self, q_idx: usize, messages: Vec<SearchMessage>) {
        self.batch.search_messages(q_idx, messages);
    }

    fn queries_begin(&mut self) {
        self.batch.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.batch.batch_extensions(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>, listed: bool) {
        self.batch.database_subjects(subjects, listed);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.batch.found_subjects(subjects);
    }

    fn wants_subject_scores(&self) -> bool {
        self.batch.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        self.batch.subject_scores(scores);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.batch.pssm_query(query);
    }

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        self.batch.round_begin(query, round, subject);
        self.rows.part_begin((self.part)(self.batch));
    }

    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        self.batch.round_result(query, round, subject);
        self.rows.part_begin((self.part)(self.batch));
    }

    fn round_again(&mut self, nth: usize) {
        self.batch.round_again(nth);
        self.rows.part_begin((self.part)(self.batch));
    }

    fn rounds_converged(&mut self, query: usize) {
        self.batch.rounds_converged(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.batch.phi_occurrences(occurrences);
    }

    fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
        self.batch.phi_pattern_positions(query, positions);
    }
}

#[cfg(test)]
#[path = "columns_tests.rs"]
mod tests;
