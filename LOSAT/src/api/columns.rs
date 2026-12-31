//! The columns of `-outfmt 6` that a caller of `run_batches` names (`Batches::with_columns`),
//! among them those that `HspRecord` does not hold: titles, taxonomy, coverage, BTOP, the ids'
//! other forms.
//!
//! The batch's search writes them as ordinary tabular reports into memory, in place of the
//! default one that it writes to nothing, and each value is cut from its HSP's row. The formatter
//! stays the one producer of the values: nothing here computes or formats one.
//!
//! Every report starts with the `std` fields and has at most one column whose text may hold a tab,
//! as its last (`may_hold_a_tab`), so each row has one reading: the two ids, which are the
//! record's, ten fields without a tab, the asked fields, and the rest of the row. (Other programs'
//! reports could have a delimiter of their own, `delim=`; psiblast's are written with a tab
//! whatever is asked, `TabularSpec::of_app`.)
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
#![warn(missing_docs, unused)]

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

    /// Whether the text may hold a tab, the reports' delimiter: a title; an id, which is the
    /// title's text before its first space (`report::defline::first_word`) where it is not parsed;
    /// a super kingdom, the rest of its line of the taxonomy database after three tabs
    /// (`seqdb::taxdb`).
    fn may_hold_a_tab(self) -> bool {
        matches!(
            self.0,
            QuerySeqId
                | QueryAccession
                | SubjectSeqId
                | SubjectAccession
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
    /// The reports that hold `cut`; none where it is empty.
    formats: Vec<ColumnFormat>,
}

/// One tabular report of a batch's search that columns are cut from.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ColumnFormat {
    /// The `-outfmt` value.
    outfmt: Vec<u8>,
    /// The fields after those of `std`: the place of each in `Columns::cut`; `None` for a field
    /// that is there for the sake of another (`Columns::formats`).
    fields: Vec<Option<usize>>,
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
        let formats = Self::formats(&cut);
        Ok(Columns {
            asked,
            cut,
            formats,
        })
    }

    /// The columns, in the order asked.
    pub fn iter(&self) -> impl Iterator<Item = Column> + '_ {
        self.asked.iter().copied()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1071-1085
    // (`frames` is set with the counts, whose fields `std` has)
    /// The reports that hold the columns `cut`: the first with every column that cannot hold a
    /// tab, and one for each that may, as the last field (of the first report too). What a
    /// report's fields change in each other's values is the same whatever is asked: `std` is in
    /// each (without a field of the counts `frames` is `0/0`), and `staxids` stands with
    /// `sscinames` and `scomnames`, which then have an entry for each taxid without a name
    /// (`report::tabular`'s `RowNames::of`). A search writes the warning about a missing taxonomy
    /// database for its first report alone, so a super kingdom comes before the other columns
    /// that may hold a tab, the plural first.
    fn formats(cut: &[Column]) -> Vec<ColumnFormat> {
        let (mut last, first): (Vec<usize>, Vec<usize>) =
            (0..cut.len()).partition(|&at| cut[at].may_hold_a_tab());
        last.sort_by_key(|&at| match cut[at].0 {
            SubjectSuperKingdoms => 0,
            SubjectSuperKingdom => 1,
            _ => 2,
        });
        let mut shared: Vec<(Column, Option<usize>)> =
            first.iter().map(|&at| (cut[at], Some(at))).collect();
        let lists_names = |&(column, _): &(Column, Option<usize>)| {
            matches!(column.0, SubjectSciNames | SubjectCommonNames)
        };
        let has_taxids = |&(column, _): &(Column, Option<usize>)| column.0 == SubjectTaxIds;
        if shared.iter().any(lists_names) && !shared.iter().any(has_taxids) {
            shared.push((Column(SubjectTaxIds), None));
        }
        let mut last = last.into_iter().map(|at| (cut[at], Some(at)));
        let mut formats = Vec::new();
        loop {
            shared.extend(last.next());
            if shared.is_empty() {
                return formats;
            }
            let mut outfmt = b"6 std".to_vec();
            for (column, _) in &shared {
                outfmt.push(b' ');
                outfmt.extend_from_slice(column.name().as_bytes());
            }
            formats.push(ColumnFormat {
                outfmt,
                fields: shared.drain(..).map(|(_, at)| at).collect(),
            });
        }
    }

    /// A writer for each report; none where the records hold every column asked.
    pub(super) fn writers(&self) -> Vec<CountingWriter> {
        self.formats.iter().map(|_| CountingWriter::new()).collect()
    }

    /// The search's outputs for the reports, into `writers`.
    pub(super) fn outputs<'a>(
        &'a self,
        writers: &'a mut [CountingWriter],
    ) -> Vec<FormatOutput<'a>> {
        self.formats
            .iter()
            .zip(writers)
            .map(|(format, writer)| FormatOutput {
                outfmt: &format.outfmt,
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
        writers: Vec<CountingWriter>,
        rows: RowRanges,
        hsps: &[HspRecord],
        lengths: &[usize],
    ) -> Result<ColumnValues, String> {
        if let Some(fault) = rows.fault {
            return Err(fault);
        }
        let mut values = self.no_values();
        values.rows = hsps.len();
        for (at, (format, writer)) in self.formats.iter().zip(writers).enumerate() {
            let mut records = hsps.iter();
            let mut found: &[u8] = b"";
            for (part, &length) in lengths.iter().enumerate() {
                let ranges = rows.parts.get(part).map_or(&[][..], |formats| &formats[at]);
                for (index, hsp) in records.by_ref().take(length).enumerate() {
                    let row = ranges
                        .get(index)
                        .cloned()
                        .flatten()
                        .and_then(|range| writer.bytes.get(range))
                        .ok_or_else(|| format!("HSP {} has no row", hsp.index))?;
                    format
                        .cut_row(row, hsp, &mut found, &mut values.columns)
                        .ok_or_else(|| {
                            format!(
                                "the row of HSP {} is not its record's: {}",
                                hsp.index,
                                String::from_utf8_lossy(row).trim_end()
                            )
                        })?;
                }
            }
        }
        Ok(values)
    }
}

impl ColumnFormat {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:771-797
    /// Adds the values of `row`, the row of `hsp`, to `columns` (by `Columns::cut`); `None` where
    /// the row does not have the report's fields. `found` is the `saccver` of the last row that
    /// showed its record's: a row whose subject's load fails shows it again, or none
    /// (`report::tabular`'s `failed_row`).
    fn cut_row<'h>(
        &self,
        row: &[u8],
        hsp: &'h HspRecord,
        found: &mut &'h [u8],
        columns: &mut [(Column, ColumnData)],
    ) -> Option<()> {
        // `qaccver` and `saccver`, which may hold a tab, are the record's ids.
        let after = |text: &[u8], id: &[u8]| -> Option<usize> {
            (text.strip_prefix(id)?.first() == Some(&b'\t')).then_some(id.len() + 1)
        };
        let row = row.strip_suffix(b"\n")?;
        let subject = &row[after(row, hsp.query_id.as_bytes())?..];
        let own = hsp.subject_id.as_bytes();
        let numbers = match after(subject, own) {
            Some(end) => {
                *found = own;
                &subject[end..]
            }
            None => &subject[after(subject, found).or_else(|| after(subject, b""))?..],
        };
        let skipped = STD_FIELDS.len() - 2;
        let mut values = numbers
            .splitn(skipped + self.fields.len(), |&byte| byte == b'\t')
            .skip(skipped);
        let mut last_may_hold_a_tab = false;
        let mut last: &[u8] = b"";
        for &field in &self.fields {
            last = values.next()?;
            last_may_hold_a_tab = false;
            if let Some(at) = field {
                let (column, data) = &mut columns[at];
                last_may_hold_a_tab = column.may_hold_a_tab();
                data.push(last)?;
            }
        }
        (last_may_hold_a_tab || !last.contains(&b'\t')).then_some(())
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

/// The values of a text column: the bytes of the report, also those that are not UTF-8 (a title
/// read from a Latin-1 file, for example).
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
    pub(super) fn new(writers: &[CountingWriter]) -> Self {
        RowRanges {
            positions: writers
                .iter()
                .map(|writer| writer.position.clone())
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
