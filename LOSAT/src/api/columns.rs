//! The columns of `-outfmt 6` that a caller of `run_batches` names (`Batches::with_columns`),
//! among them those that `HspRecord` does not hold: titles, taxonomy, coverage, BTOP, the ids'
//! other forms.
//!
//! The batch's search writes them as an ordinary tabular report into memory, in place of the
//! default one that it writes to nothing, and each value is cut from its HSP's row. The formatter
//! stays the one producer of the values: nothing here computes or formats one.
//!
//! A row with a tab between its fields and nowhere else has one reading. A value can hold a tab
//! too (`may_hold_a_tab`), so where two of the fields may, the search writes the same report with
//! commas as well (outfmt 10; psiblast ignores another delimiter, `delim=`, `TabularSpec::of_app`).
//! The two rows of an HSP then have the same bytes but for their delimiters, whatever the values
//! hold. Such a value is rare, so the comma rows without a tab are not kept (`ReportWriter`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
#![warn(missing_docs, unused)]

use std::io::{self, Write};
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use super::error::Error;
use super::local_blast::{
    FormatObserver, FormatOutput, FormatRefusal, FoundSubject, HspIndex, OutputSink, PhiOccurrence,
    ReportedSubject,
};
use super::run::{CountingWriter, HspRecord};
use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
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

    /// Whether every [`HspRecord`] holds the value, as a field or as a method
    /// ([`HspRecord::percent_identity`], [`HspRecord::percent_positives`]). The other columns
    /// come from [`ColumnValues`].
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

    /// Whether the text may hold a tab: an id of a record that the caller makes, where it is not
    /// parsed (the title's text before its first space, `report::defline::first_word`); a super
    /// kingdom, the rest of its line of the taxonomy database after three tabs (`seqdb::taxdb`);
    /// a title, though today's searches show or refuse such a byte of a database's title
    /// (`common::database`'s `check_reported_title`). The comma report writes each of them as the
    /// tab report does; it quotes other names (`x_IsCsv`).
    fn may_hold_a_tab(self) -> bool {
        matches!(
            self.0,
            QuerySeqId
                | QueryAccession
                | SubjectSeqId
                | SubjectAccession
                | SubjectAccessionVersion
                | SubjectAllSeqIds
                | SubjectAllAccessions
                | SubjectSuperKingdom
                | SubjectSuperKingdoms
                | SubjectTitle
                | SubjectAllTitles
        )
    }
}

/// The columns that a caller asks for ([`Batches::with_columns`](super::Batches::with_columns)),
/// in the order asked, each once.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Columns {
    asked: Vec<Column>,
    /// The asked columns that the records do not hold, in the order asked.
    cut: Vec<Column>,
    /// The report's fields: the place of each in `cut`, `None` for a field that is there for the
    /// sake of another (`Columns::report`). Empty where `cut` is.
    fields: Vec<Option<usize>>,
    /// How many of the last fields may hold a tab.
    may_hold_tabs: usize,
    /// The `-outfmt` values of the search: none where `cut` is empty, else the report with tabs
    /// and, where more than one field may hold a tab, the one with commas.
    outfmts: Vec<Vec<u8>>,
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
                    Error::Argv(format!("'{name}' is not a column of -outfmt 6").into_bytes())
                })?];
                &one
            };
            for &field in fields {
                if !asked.contains(&Column(field)) {
                    asked.push(Column(field));
                }
            }
        }
        let cut: Vec<Column> = asked
            .iter()
            .copied()
            .filter(|column| !column.in_record())
            .collect();
        let mut columns = Columns {
            asked,
            cut,
            fields: Vec::new(),
            may_hold_tabs: 0,
            outfmts: Vec::new(),
        };
        columns.report();
        Ok(columns)
    }

    /// The columns, in the order asked.
    pub fn iter(&self) -> impl Iterator<Item = Column> + '_ {
        self.asked.iter().copied()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1093-1094
    // (`frames` is set with the counts, `length` one of them)
    /// Sets the report that holds `cut`: the fields that cannot hold a tab, then those that may.
    /// What the fields change in each other's values is the same whatever is asked: `length` is
    /// always there (without a field of the counts `frames` is `0/0`), and `staxids` stands with
    /// `sscinames` and `scomnames`, which then have an entry for each taxid without a name
    /// (`report::tabular`'s `RowNames::of`). `saccver` is always there, so that a subject whose
    /// load throws ends or passes a batch as it does without columns (`FormatThrow`).
    fn report(&mut self) {
        if self.cut.is_empty() {
            return;
        }
        let asked = |field| self.cut.iter().any(|column| column.0 == field);
        let mut fields = vec![(Column(AlignmentLength), None)];
        if !asked(SubjectTaxIds) && (asked(SubjectSciNames) || asked(SubjectCommonNames)) {
            fields.push((Column(SubjectTaxIds), None));
        }
        fields.push((Column(SubjectAccessionVersion), None));
        fields.extend(
            self.cut
                .iter()
                .enumerate()
                .map(|(at, &cut)| (cut, Some(at))),
        );
        fields.sort_by_key(|(column, _)| column.may_hold_a_tab());
        self.may_hold_tabs = fields
            .iter()
            .filter(|(column, _)| column.may_hold_a_tab())
            .count();
        let numbers: &[&[u8]] = match self.may_hold_tabs {
            1 => &[b"6"],
            _ => &[b"6", b"10"],
        };
        self.outfmts = numbers
            .iter()
            .map(|number| {
                let mut outfmt = number.to_vec();
                for (column, _) in &fields {
                    outfmt.push(b' ');
                    outfmt.extend_from_slice(column.name().as_bytes());
                }
                outfmt
            })
            .collect();
        self.fields = fields.into_iter().map(|(_, at)| at).collect();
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

    /// The columns of the records `hsps`, `lengths` of them in each part of the search
    /// (`parts::Finished`), from the reports in `writers` whose rows `rows` names. The error is a
    /// fault of the engine: a record without a row, a row that is not its record's.
    pub(super) fn cut(
        &self,
        writers: Vec<ReportWriter>,
        rows: RowRanges,
        hsps: &[HspRecord],
        lengths: &[usize],
    ) -> Result<ColumnValues, String> {
        if let Some(fault) = rows.fault {
            return Err(fault);
        }
        let mut values = self.no_values();
        values.rows = hsps.len();
        if self.outfmts.is_empty() {
            return Ok(values);
        }
        let mut row_values: Vec<&[u8]> = Vec::with_capacity(self.fields.len());
        let mut records = hsps.iter();
        for (part, &length) in lengths.iter().enumerate() {
            for (index, hsp) in records.by_ref().take(length).enumerate() {
                let row = |report: usize| -> Option<&[u8]> {
                    let range = rows.parts.get(part)?.get(report)?.get(index)?.clone()?;
                    writers[report].kept.bytes.get(range)?.strip_suffix(b"\n")
                };
                let tabs = row(0).ok_or_else(|| format!("HSP {} has no row", hsp.index))?;
                self.cut_row(tabs, || row(1), hsp, &mut row_values, &mut values.columns)
                    .ok_or_else(|| {
                        format!(
                            "the row of HSP {} is not its record's: {}",
                            hsp.index,
                            String::from_utf8_lossy(tabs)
                        )
                    })?;
            }
        }
        Ok(values)
    }

    /// Adds the values of `row`, the row of `hsp` with tabs, to `columns` (by `Columns::cut`);
    /// `commas` gives the one with commas, for a row with a tab in a value. `None` where the rows
    /// do not have the report's fields. `values` is the room for the row's values.
    fn cut_row<'r>(
        &self,
        row: &'r [u8],
        commas: impl FnOnce() -> Option<&'r [u8]>,
        hsp: &HspRecord,
        values: &mut Vec<&'r [u8]>,
        columns: &mut [(Column, ColumnData)],
    ) -> Option<()> {
        values.clear();
        values.extend(row.splitn(self.fields.len(), |&byte| byte == b'\t'));
        if self.may_hold_tabs > 1 && values.last()?.contains(&b'\t') {
            let first = self.fields.len() - self.may_hold_tabs;
            values.truncate(first);
            let start: usize = values.iter().map(|value| value.len() + 1).sum();
            split_as(row.get(start..)?, commas()?, values)?;
        }
        // The row of a subject whose load throws has the length 0 (`failed_row`).
        let length: usize = std::str::from_utf8(values.first()?).ok()?.parse().ok()?;
        if values.len() != self.fields.len() || (length != hsp.length && length != 0) {
            return None;
        }
        for (&at, value) in self.fields.iter().zip(values) {
            if let Some(at) = at {
                columns[at].1.push(value)?;
            }
        }
        Some(())
    }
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
    pub(super) values: Option<ColumnValues>,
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

    fn round_begin(&mut self, query: usize, round: u32) {
        self.batch.round_begin(query, round);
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
