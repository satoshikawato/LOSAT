//! Running a search from memory: `run` writes each report to the caller's writer, `run_collect`
//! gathers the reports, the HSP records, the statistics of each query and the diagnostics.
//!
//! NCBI's application searches once and prints the result set with one formatter per
//! requested output; LOSAT's `run_local` entries do the same for records in memory, and this
//! module hands them the caller's inputs and outputs.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
#![warn(missing_docs, unused)]

use std::io::{self, Write};
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use super::alone::{self, SpanCalls};
use super::error::{CallersWriteFailure, Error};
use super::held::HeldDatabases;
use super::id::Id;
use super::input::{is_protein, report_id, Inputs, ReadOptions, Role};
use super::local_blast::{
    run_local_blastp, run_local_blastx, run_local_database_blastn, run_local_database_blastp,
    run_local_database_blastx, run_local_database_tblastn, run_local_database_tblastx,
    run_local_letters_blastn, run_local_tblastn, run_local_tblastx, FormatObserver, FormatOutput,
    FoundSubject, HspIndex, OutFile, OutputSink, PhiOccurrence, PostsFirst, ReportOutputs,
    ReportedSubject,
};
use super::parts::Parts;
use super::program::Program;
use super::search::Search;
use super::start::{CallStart, Opening, RunLog, RunSink};
use super::view::SubjectRow;
use crate::algorithm::blastp::args::BlastpApp;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::blastinput::packed_records::PackedSide;
use crate::blastinput::seq_range::{
    parse_optional_range, record_interval, RangeRole, RecordInterval, SequenceRange,
};
use crate::cli::Commands;
use crate::report::blast_xml::XmlStats;
use crate::report::pairwise::SumN;
use crate::report::query_warnings::{MessageSeverity, SearchMessage};
use crate::report::subject_scores::SubjectScores;
use crate::report::PairwiseHit;

/// One report of a search: the bytes that the command line writes to `-out` for this
/// `-outfmt`, and where each HSP of `Outcome::hsps` lies in them.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Report {
    /// The `-outfmt` value, as requested.
    pub outfmt: String,
    /// The report's bytes.
    pub bytes: Vec<u8>,
    /// By `HspRecord::index`: the byte range in `bytes` of the HSP's row in a tabular format or
    /// of its section in the pairwise format (its score lines and alignment, without the
    /// subject's heading). `None` where the report does not show the HSP or came from another
    /// search than the records (`run_collect`).
    pub spans: Vec<Option<Range<usize>>>,
    /// By `HspRecord::index`: the byte range in `bytes` of the heading of the HSP's subject (the
    /// defline and `Length=` line that the pairwise format writes before the first HSP of each
    /// subject); every HSP of the subject in that query has the same range, but where the report
    /// writes the subject's heading again between them. An HSP that the report shows without a
    /// heading of its own, its Seq-id matching that of the HSP shown before it, has the range of
    /// the heading above it, and one whose subject cannot be shown (`alignment skipped`) an empty
    /// range. `None` for the formats without headings.
    pub subject_headings: Vec<Option<Range<usize>>>,
}

/// A strand of a nucleotide sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Strand {
    /// The sequence as read.
    Plus,
    /// Its reverse complement.
    Minus,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1061-1067
/// The strand that NCBI's `sstrand` column gives a row of a nucleotide sequence, and no strand
/// for a protein: an end before the start is the minus strand.
fn strand(protein: bool, start: usize, end: usize) -> Option<Strand> {
    (!protein).then_some(if start > end {
        Strand::Minus
    } else {
        Strand::Plus
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
// Every output format prints from the same final result set, so a position in that result
// identifies an HSP in every format (`HspIndex`).
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:126-132
/// One HSP of the final, sorted hit list of a search, with the engine's values. Each field that
/// names a column of `-outfmt 6` holds the number that the column prints for the HSP's row, not
/// rounded (`tests/library_api.rs` holds them to the columns); the text of a report is its
/// tabular row (`Report::spans`), not the values here formatted again.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct HspRecord {
    /// 0-based position of the HSP in the final, sorted hit list; the same HSP has the same
    /// index in every report (`Report::spans`). With psiblast's or deltablast's rounds the hit
    /// lists of the rounds of each query follow one another, as the reports write them (but
    /// deltablast's with `-num_iterations 0`, which write round 1 of every query of a batch first).
    pub index: usize,
    /// 0-based index of the query record in the inputs (records without residues count; with
    /// `-query_loc`, a query record that NCBI skips because it ends two letters or more before the
    /// interval starts keeps its place). In psiblast's PHI-BLAST round (`occurrence`), the query
    /// whose result holds the HSP, as NCBI's reports name it: the first record of the query's
    /// batch, where records without residues before the query join its batch (NCBI's `Query=` of a
    /// record without residues, `Length=0`, heads the results of the next query's search);
    /// `query_id` and `query_length` are that record's, and `rank` counts its HSPs.
    pub q_idx: usize,
    /// 0-based index of the subject record in the inputs; for a database
    /// (`Inputs::database`), the sequence's OID (the `n` of `gnl|BL_ORD_ID|n`).
    pub s_idx: usize,
    /// 0-based position of the HSP among the HSPs of its query in its round (`round`).
    pub rank: usize,
    /// The round of psiblast or deltablast that found the HSP (1-based, NCBI's `Results from round
    /// N` and outfmt 7's `# Iteration: N`); 1 in a search without rounds. The HSPs of each round of a query follow
    /// those of the round before, each round's in the order of its own hit list.
    pub round: u32,
    /// psiblast's PHI-BLAST round (`Inputs::phi_pattern`): the pattern occurrence in the query
    /// whose result holds the HSP (1-based, NCBI's `Significant alignments for pattern occurrence
    /// N`); each occurrence's HSPs follow those of the occurrence before, as the reports write
    /// them. `None` in every other search and round.
    pub occurrence: Option<u32>,
    /// The query's id (`qaccver`): the first word of its title, its generated `Query_N` without a
    /// title, and with `-parse_deflines` the accession and version of its id; the bytes of the
    /// reports, also those that are not UTF-8 ([`Id`]). Cloning is cheap; it does not copy the
    /// bytes.
    pub query_id: Id,
    /// The subject's id (`saccver`), by the same rules, but a protein subject whose definition line
    /// is empty (no title and, with `-parse_deflines`, no id) is `unnamed`, the first word of the
    /// title that NCBI makes for it; for a database, the `saccver` of the sequence. Where NCBI
    /// writes no `saccver` for the subject (its lookup fails: a title whose encoding it cannot tell,
    /// or `-parse_deflines` ids that LOSAT refuses), the id by the query's rules; for a database
    /// sequence, the first word of its title. Cloning is cheap; it does not copy the bytes.
    pub subject_id: Id,
    /// The raw alignment score (`score`).
    pub raw_score: i32,
    /// The bit score (`bitscore`), not rounded.
    pub bit_score: f64,
    /// The E-value (`evalue`), not rounded. It is a value of the whole search: the same pair
    /// has another E-value among other subjects (`QueryStats::eff_space`).
    pub e_value: f64,
    /// 1-based query start (`qstart`).
    pub q_start: usize,
    /// 1-based query end (`qend`): before `q_start` on the minus strand.
    pub q_end: usize,
    /// 1-based subject start (`sstart`).
    pub s_start: usize,
    /// 1-based subject end (`send`): before `s_start` on the minus strand.
    pub s_end: usize,
    /// The strand of the query row: `None` for a protein query. BLASTN shows every query row on
    /// the plus strand and turns the subject instead, as NCBI's reports do.
    pub query_strand: Option<Strand>,
    /// The strand of the subject row (`sstrand`): `None` for a protein subject. A row of one
    /// letter has its start at its end, and NCBI's rule calls it plus.
    pub subject_strand: Option<Strand>,
    /// The query's translation frame (`qframe`): `None` where the program does not translate
    /// the query.
    pub query_frame: Option<i32>,
    /// The subject's translation frame (`sframe`): `None` where the program does not translate
    /// the subject.
    pub subject_frame: Option<i32>,
    /// The query's length (`qlen`) in the letters of the record, nucleotides for a translated
    /// query: with `-query_loc` the length of the interval as given, even where it ends past
    /// the record.
    pub query_length: usize,
    /// The subject's length (`slen`) in the letters of the record or the database sequence,
    /// nucleotides for a translated subject: the whole record's, also with `-subject_loc`.
    pub subject_length: usize,
    /// The alignment's columns, gaps included (`length`), inside the query row's aligned range as
    /// the tables count them: the gaps before the query's first letter or after its last (a
    /// Smith-Waterman alignment of `-use_sw_tback` may start with some) are left out, also of
    /// `gap_open` and `gaps`.
    pub length: usize,
    /// The columns of identical letters (`nident`).
    pub num_ident: usize,
    /// The columns of a positive score (`positive`): the identities in a nucleotide search,
    /// which has no scoring matrix, and in rpsblast and rpstblastn, whose tables have none either
    /// (the `Positives` of their outfmt 0 can be more).
    pub num_positives: usize,
    /// The columns of different letters (`mismatch`): `length - num_ident - gaps`, as NCBI
    /// computes it. Below zero where a subject's stored gap character faces a gap of the query,
    /// which counts as an identity and as a gap.
    pub mismatch: i64,
    /// The gap openings (`gapopen`).
    pub gap_open: usize,
    /// The gap columns (`gaps`).
    pub gaps: usize,
    /// How many HSPs NCBI's sum statistics linked with this one (the `n` of `Expect` in the
    /// pairwise format), where the program links HSPs; `None` otherwise. 0 and 1 both mean an HSP
    /// on its own (`BlastHSP::num`).
    pub sum_n: Option<i32>,
    /// The composition-based statistics method that scored the HSP, where the program has one:
    /// 0 none, 1 `Composition-based stats`, 2 `Compositional matrix adjust`.
    pub comp_adjust_method: Option<u8>,
    /// The aligned query row, `-` for gaps, where the search renders it. Its masked letters are in
    /// lower case where outfmt 0 shows them so: in every program but psiblast and deltablast, whose
    /// rounds show none of the query (psiblast's PHI-BLAST round does), and tblastn with a PSSM. To
    /// compare the letters of the two rows, compare them in one case.
    pub query_aligned: Option<String>,
    /// The aligned subject row, `-` for gaps, where the search renders it. Its masked letters
    /// (`-lcase_masking`, `-db_soft_mask`, `-db_hard_mask`) are in lower case where outfmt 0 shows
    /// them so (tblastn, tblastx and psiblast's PHI-BLAST round show none of the subjects' masks).
    pub subject_aligned: Option<String>,
}

impl HspRecord {
    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:437-442
    /// The percentage of identical columns (`pident`), not rounded.
    pub fn percent_identity(&self) -> f64 {
        crate::report::outfmt6::percent_identity_ncbi(self.num_ident, self.length)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:444-449
    /// The percentage of columns of a positive score (`ppos`), not rounded.
    pub fn percent_positives(&self) -> f64 {
        crate::report::outfmt6::percent_identity_ncbi(self.num_positives, self.length)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1109-1120
    // The reports' coordinates are 1-based offsets of a `BlastSeg`, whose `offset` and `end` are
    // a 0-based half-open interval; the methods below give that form, on the plus strand.
    /// The query interval as a 0-based half-open range on the record's plus strand, whichever
    /// strand the row reads: `q_start` and `q_end` in the order of the record.
    pub fn query_range(&self) -> Range<usize> {
        self.q_start.min(self.q_end).saturating_sub(1)..self.q_start.max(self.q_end)
    }

    /// The subject interval as a 0-based half-open range on the record's plus strand, whichever
    /// strand the row reads: `s_start` and `s_end` in the order of the record.
    pub fn subject_range(&self) -> Range<usize> {
        self.s_start.min(self.s_end).saturating_sub(1)..self.s_start.max(self.s_end)
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_results.hpp:115-122
/// The statistics of one query of a search (NCBI's `CBlastAncillaryData`): the values that the
/// `Statistics` of the query's `Iteration` in outfmt 5 shows. The E-values of the query's HSPs
/// follow from them and the raw scores, so they say what an E-value of this search means. Where
/// `run_collect`'s outfmt 5 and formats of one query batch's scope read the queries apart, they
/// are the statistics of the latter formats' search, whose HSP records they come with, and
/// outfmt 5 may show others. In psiblast's PHI-BLAST round, the HSPs of a query that is searched
/// with records without residues before it are under the first of these (`HspRecord::q_idx`),
/// which has no statistics: those of their search are the searched query's, which has no HSPs.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct QueryStats {
    /// The effective search space (`Statistics_eff-space`), in protein letters where the query
    /// or the subject is translated.
    pub eff_space: i64,
    /// The length adjustment (`Statistics_hsp-len`).
    pub hsp_len: i32,
    /// Karlin-Altschul lambda (`Statistics_lambda`).
    pub lambda: f64,
    /// Karlin-Altschul K (`Statistics_kappa`).
    pub kappa: f64,
    /// Karlin-Altschul H (`Statistics_entropy`).
    pub entropy: f64,
}

impl QueryStats {
    /// The statistics of a query, or `None` for the values of a query without a valid context.
    pub(super) fn of_context(stats: XmlStats) -> Option<Self> {
        (stats != XmlStats::NONE).then_some(Self {
            eff_space: stats.eff_space,
            hsp_len: stats.hsp_len,
            lambda: stats.lambda,
            kappa: stats.kappa,
            entropy: stats.entropy,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_iteration.cpp:76-91
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_results.hpp:211-215
// Each round of psiblast is a result set of its own, with its own ancillary data: a PSSM round's
// Karlin-Altschul values are the PSSM's.
/// The rounds of one query of a search: those of psiblast or deltablast (`-num_iterations` other
/// than 1), one round for the other searches.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct QueryRounds {
    /// The statistics of each round of the query, round 1 first: what fixed the E-values of the
    /// HSPs of that round (`HspRecord::round`), in the search that the HSP records come from
    /// (`QueryStats`). The first is `Outcome::query_stats`'s; a search without rounds, and a query
    /// that was not searched, have that one only.
    pub stats: Vec<Option<QueryStats>>,
    /// Whether the query's rounds converged (NCBI's `Search has CONVERGED!`, `HasConverged`):
    /// after two rounds or more, every subject below `-inclusion_ethresh` in the last round was
    /// below it in the round before too (`algorithm::psiblast::rounds::IterationState`). False
    /// without rounds.
    pub converged: bool,
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:212-249
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
/// A message that the search keeps with one query's result (NCBI's `TQueryMessages`): why the
/// query was not searched, or what the search changed for it.
///
/// The command line writes the messages of a query as one warning, `Warning: [PROGRAM] ID TITLE: `
/// and each text with a space after it, and outfmt 5 and 13 to 16 show the same texts for the
/// query. A structured report writes no such warning; the messages are here all the same.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct QueryMessage {
    /// 0-based index of the query record in the inputs, as `HspRecord::q_idx`.
    pub q_idx: usize,
    /// The round whose result has the message, as `HspRecord::round`: in psiblast a query has its
    /// messages again in each round, in deltablast in round 1 only. 1 in a search without rounds.
    pub round: u32,
    /// The severity of the message: `MessageSeverity::Warning` in every result of LOSAT, as NCBI
    /// ends the search at an error, or LOSAT refuses it.
    pub severity: MessageSeverity,
    /// The text of the message, in the words of LOSAT's warning, without the query's id.
    pub text: String,
}

/// What `run_collect` gathers from a search.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Outcome {
    /// One report per requested format, in the requested order.
    pub reports: Vec<Report>,
    /// The HSPs of the final hit list. Their places in the reports are in `Report::spans`.
    pub hsps: Vec<HspRecord>,
    /// One entry per query record of the inputs, in their order (`HspRecord::q_idx`). `None` for
    /// a query that has no statistics: no valid context (no residues, all `N` or all `X`, masked
    /// whole with `-soft_masking false`, or a translated query shorter than 3 letters), or not
    /// searched (it ends two letters or more before its `-query_loc` interval starts, or NCBI
    /// searches no query of its batch). With psiblast's or deltablast's rounds, round 1's
    /// (`rounds`). The statistics are those of the search that `hsps` come from (`QueryStats`).
    pub query_stats: Vec<Option<QueryStats>>,
    /// One entry per query record of the inputs, in their order: the statistics of each of its
    /// rounds and whether they converged.
    pub rounds: Vec<QueryRounds>,
    /// The search messages of the queries, by `QueryMessage::q_idx` and `QueryMessage::round`,
    /// those of one query and round in the order of its warning (`Outcome::messages_of` gives
    /// them); from the search that `hsps` come from, whichever formats were asked for. A call of
    /// outfmt 5 alone can have others: with a database and `-parse_deflines`, its search reads a
    /// query of an earlier query batch's id by that earlier record ([`run_collect`]). One text can
    /// stand twice in a query's list, as in its warning: that of a query read past the end of an
    /// earlier query of the same id, before and after the message of `-matrix IDENTITY`. A warning
    /// that belongs to no query (of the reader, an option or the database) is in `diagnostics`
    /// only.
    ///
    /// With `query_stats` they tell a query that was not searched from one searched without a hit:
    /// the first has no statistics, and its message, where NCBI has one, says why; the second has
    /// statistics. A message alone does not tell it, as a query that was searched can have one too
    /// (an `O` that the search replaced by `X`). Two cases of a completed search have neither
    /// statistics nor a message, as NCBI has no message for them: a translated query without a
    /// valid frame (all `N`, shorter than 3 letters, or masked whole) in a query batch that has a
    /// query to search, and a query that ends two letters or more before its `-query_loc` interval
    /// starts. rpsblast and rpstblastn against a profile database of several volumes (such as CDD)
    /// have no message of any query, as NCBI's write none there.
    ///
    /// The pattern round of a `-phi_pattern` search writes its queries' messages in the report
    /// (outfmt 0 to 4, 6, 7, 10), not in `diagnostics`; its later rounds (`-num_iterations`) write
    /// them there, as any search. They are here in each round.
    pub query_messages: Vec<QueryMessage>,
    /// What the command line writes to its standard error for the search: the warnings of the
    /// reader and of the search, each once. Empty for a search without warnings.
    pub diagnostics: Vec<u8>,
    /// The rows of the description table of the subjects of `hsps` (`Outcome::subject_row`);
    /// empty where the call does not ask for them (`Inputs::subject_rows`).
    pub(super) subject_rows: Vec<SubjectRow>,
}

/// A writer into memory that tells its position, for the observer of its report.
pub(super) struct CountingWriter {
    pub(super) bytes: Vec<u8>,
    pub(super) position: Arc<AtomicUsize>,
    /// Where `bytes` holds texts that NCBI inserts into `cerr` itself
    /// (`ostream::writing_cerr`), in order: a run's gathered messages keep them apart from its
    /// posts (`RunLog::route`).
    cerr: Vec<Range<usize>>,
}

impl CountingWriter {
    pub(super) fn new() -> Self {
        Self {
            bytes: Vec::new(),
            position: Arc::new(AtomicUsize::new(0)),
            cerr: Vec::new(),
        }
    }

    /// The bytes from `start` on, and where their `cerr` texts are (`cerr`, counted from `start`).
    pub(super) fn since(mut self, start: usize) -> (Vec<u8>, Vec<Range<usize>>) {
        let start = start.min(self.bytes.len());
        self.bytes.drain(..start);
        let cerr = self
            .cerr
            .into_iter()
            .filter(|range| range.end > start)
            .map(|range| range.start.max(start) - start..range.end - start)
            .collect();
        (self.bytes, cerr)
    }
}

impl Write for CountingWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let at = self.bytes.len();
        if crate::report::ostream::writing_cerr() && !data.is_empty() {
            match self.cerr.last_mut() {
                Some(last) if last.end == at => last.end += data.len(),
                _ => self.cerr.push(at..at + data.len()),
            }
        }
        self.bytes.extend_from_slice(data);
        self.position.fetch_add(data.len(), Ordering::SeqCst);
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3613-3632
/// Records, for every report of one search, the byte range of each HSP's row or section and
/// of the heading of each HSP's subject, from the formatter's observer events; and the parts of
/// the search's results (`Parts`: with psiblast's or deltablast's rounds, each round's call numbers
/// its HSPs from 0).
struct RangeRecorder {
    positions: Vec<Arc<AtomicUsize>>,
    /// Per report: the HSP whose row or section is being written, and where it started.
    open: Vec<Option<(HspIndex, usize)>>,
    /// Per part, per report, per HSP of the part: the row or section.
    spans: Vec<Vec<Vec<Option<Range<usize>>>>>,
    /// Per part, per report, per HSP of the part: the heading of the HSP's subject.
    headings: Vec<Vec<Vec<Option<Range<usize>>>>>,
    /// Per report: the start of the heading being written, and the last complete heading.
    heading_start: Vec<Option<usize>>,
    heading: Vec<Option<Range<usize>>>,
    /// The statistics, database ranks and rounds of each part.
    parts: Parts,
    /// The first observer event that does not fit the formatter contract; the search fails.
    fault: Option<String>,
}

impl RangeRecorder {
    /// `rows`: whether the search hands over the values of the description table of each subject
    /// (`Inputs::subject_rows`).
    fn new(positions: Vec<Arc<AtomicUsize>>, rows: bool) -> Self {
        let reports = positions.len();
        Self {
            positions,
            open: vec![None; reports],
            spans: vec![vec![Vec::new(); reports]],
            headings: vec![vec![Vec::new(); reports]],
            heading_start: vec![None; reports],
            heading: vec![None; reports],
            parts: Parts::new(rows),
            fault: None,
        }
    }

    /// The places of part `part`'s HSPs in report `slot`, `length` of them.
    fn places(
        recorded: &mut [Vec<Vec<Option<Range<usize>>>>],
        part: usize,
        slot: usize,
        length: usize,
    ) -> Vec<Option<Range<usize>>> {
        let mut places = recorded
            .get_mut(part)
            .map(|reports| std::mem::take(&mut reports[slot]))
            .unwrap_or_default();
        places.resize(length, None);
        places
    }

    fn position(&self, report: usize) -> usize {
        self.positions[report].load(Ordering::SeqCst)
    }

    fn fault(&mut self, message: String) {
        self.fault.get_or_insert(message);
    }
}

/// Stores `range` for `hsp`; a second range for the same HSP is a fault.
fn store(
    ranges: &mut Vec<Option<Range<usize>>>,
    hsp: HspIndex,
    range: Range<usize>,
) -> Result<(), String> {
    if ranges.len() <= hsp {
        ranges.resize(hsp + 1, None);
    }
    match ranges[hsp].replace(range) {
        None => Ok(()),
        Some(_) => Err(format!("HSP {hsp} was reported twice in one format")),
    }
}

impl FormatObserver for RangeRecorder {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        let start = self.position(format);
        if let Some((open, _)) = self.open[format].replace((hsp, start)) {
            self.fault(format!("HSP {hsp} started before HSP {open} ended"));
        }
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        let Some((begun, start)) = self.open[format].take() else {
            self.fault(format!("HSP {hsp} ended without a start"));
            return;
        };
        if begun != hsp {
            self.fault(format!("HSP {begun} started but HSP {hsp} ended"));
            return;
        }
        let end = self.position(format);
        let part = self.parts.current();
        let stored =
            store(&mut self.spans[part][format], hsp, start..end).and_then(|()| {
                match self.heading[format].clone() {
                    Some(heading) => store(&mut self.headings[part][format], hsp, heading),
                    None => Ok(()),
                }
            });
        if let Err(fault) = stored {
            self.fault(fault);
        }
    }

    fn subject_begin(&mut self, format: usize, _first_hsp: HspIndex) {
        self.heading_start[format] = Some(self.position(format));
    }

    // An HSP `first_hsp` written already: its heading stands above the next HSPs too.
    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        if let Some(start) = self.heading_start[format].take() {
            let written = self.headings[self.parts.current()][format].get(first_hsp);
            self.heading[format] = match written {
                Some(Some(heading)) => Some(heading.clone()),
                _ => Some(start..self.position(format)),
            };
        }
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.parts.query_stats(q_idx, stats);
    }

    fn search_messages(&mut self, q_idx: usize, messages: Vec<SearchMessage>) {
        self.parts.search_messages(q_idx, messages);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>, _listed: bool) {
        self.parts.database_subjects(subjects);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.parts.found_subjects(subjects);
    }

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        self.parts.round_begin(query, round, subject);
        // A round's report starts its subjects' headings again.
        self.heading_start.fill(None);
        self.heading.fill(None);
        let reports = self.positions.len();
        self.spans
            .resize(self.parts.current() + 1, vec![Vec::new(); reports]);
        self.headings
            .resize(self.parts.current() + 1, vec![Vec::new(); reports]);
    }

    fn round_again(&mut self, nth: usize) {
        self.parts.round_again(nth);
        // The round's report of a format's run alone starts its subjects' headings again.
        self.heading_start.fill(None);
        self.heading.fill(None);
    }

    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        self.parts.round_result(query, round, subject);
        // The result's report starts its subjects' headings again.
        self.heading_start.fill(None);
        self.heading.fill(None);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.parts.rounds_converged(query);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.parts.pssm_query(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.parts.phi_occurrences(occurrences);
    }

    fn wants_subject_scores(&self) -> bool {
        self.parts.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        self.parts.subject_scores(scores);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-155
/// The index in the inputs of each query that the engine searches: NCBI's batch reader skips a
/// query whose `-query_loc` interval starts more than one letter past its end
/// (`seq_range::cut_queries`), so the engine's `q_idx` counts the searched queries, and the
/// records give the index in the inputs. `None` without `-query_loc` (every query is searched).
pub(super) fn searched_queries(
    range: Option<SequenceRange>,
    inputs: Inputs<'_>,
) -> Option<Vec<usize>> {
    let range = range?;
    Some(
        inputs
            .lengths(Role::Query)
            .enumerate()
            .filter(|&(_, length)| record_interval(&range, length) != RecordInterval::PastEnd)
            .map(|(index, _)| index)
            .collect(),
    )
}

/// The `-query_loc` of the program's arguments.
fn query_loc(command: &Commands) -> Option<&std::ffi::OsStr> {
    match command {
        Commands::Blastp(a) => a.query_loc.as_deref(),
        Commands::Tblastn(a) => a.query_loc.as_deref(),
        Commands::Blastn(a) => a.query_loc.as_deref(),
        Commands::Tblastx(a) => a.query_loc.as_deref(),
        Commands::Blastx(a) => a.query_loc.as_deref(),
        Commands::Psiblast(a) => a.query_loc.as_deref(),
        Commands::Rpsblast(a) => a.query_loc.as_deref(),
        Commands::Rpstblastn(a) => a.query_loc.as_deref(),
        Commands::Deltablast(a) => a.query_loc.as_deref(),
        Commands::Makedb(_) | Commands::Rpsbproc(_) => None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
/// The `-query_loc` interval of the program's arguments, or the query range of the strategy they
/// import. A value that the search will refuse has no interval here.
pub(super) fn query_range_of(command: &Commands) -> Option<SequenceRange> {
    // An imported strategy's range stands for `-query_loc`'s (`strategy::query_range`).
    super::strategy::query_range(command).or_else(|| {
        parse_optional_range(query_loc(command), RangeRole::Query)
            .ok()
            .flatten()
    })
}

/// `-num_threads` of the program's arguments.
fn num_threads(command: &Commands) -> usize {
    match command {
        Commands::Blastp(a) => a.num_threads,
        Commands::Tblastn(a) => a.num_threads,
        Commands::Blastn(a) => a.num_threads,
        Commands::Tblastx(a) => a.num_threads,
        // A positive `i32` (the parser's `positive`).
        Commands::Blastx(a) => a.num_threads as usize,
        Commands::Psiblast(a) => a.num_threads,
        Commands::Rpsblast(a) => usize::try_from(a.num_threads.max(1)).unwrap_or(1),
        Commands::Rpstblastn(a) => usize::try_from(a.num_threads.max(1)).unwrap_or(1),
        Commands::Deltablast(a) => a.num_threads,
        Commands::Makedb(_) | Commands::Rpsbproc(_) => 1,
    }
}

/// The options that set the hit list size: `-max_target_seqs`, `-num_descriptions` and
/// `-num_alignments` of the program's arguments.
fn count_options(command: &Commands) -> [Option<usize>; 3] {
    match command {
        Commands::Blastp(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Tblastn(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Blastn(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Tblastx(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        // A positive `i32` (the parser's `positive`).
        Commands::Blastx(a) => [
            a.max_target_seqs.map(|n| n as usize),
            a.num_descriptions,
            a.num_alignments,
        ],
        Commands::Psiblast(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Rpsblast(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Rpstblastn(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Deltablast(a) => [a.max_target_seqs, a.num_descriptions, a.num_alignments],
        Commands::Makedb(_) | Commands::Rpsbproc(_) => [None; 3],
    }
}

/// The formatting options of the program's arguments, whose `hitlist_start` an imported search
/// strategy's `HitlistSize` sets (`import::apply`).
fn formatting_of(command: &Commands) -> Option<&crate::blastinput::report_counts::FormattingArgs> {
    match command {
        Commands::Blastp(a) => Some(&a.formatting),
        Commands::Tblastn(a) => Some(&a.formatting),
        Commands::Blastn(a) => Some(&a.formatting),
        Commands::Tblastx(a) => Some(&a.formatting),
        Commands::Blastx(a) => Some(&a.formatting),
        Commands::Psiblast(a) => Some(&a.formatting),
        Commands::Rpsblast(a) => Some(&a.formatting),
        Commands::Rpstblastn(a) => Some(&a.formatting),
        Commands::Deltablast(a) => Some(&a.formatting),
        Commands::Makedb(_) | Commands::Rpsbproc(_) => None,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2894-2973
/// The counts that the command line derives for the output format `number` from the options of
/// `command`, from the hit list size that its options start from (an imported strategy's
/// `HitlistSize`, which the handler keeps for the formats up to 4 without `-num_descriptions` and
/// `-num_alignments`: `report_counts_from`), as each program's option check counts the format
/// (`report_counts_in_run`). Also the Web adapter's (`web_adapter`).
pub(crate) fn report_counts_of(
    command: &Commands,
    number: i32,
) -> crate::blastinput::report_counts::ReportCounts {
    use crate::blastinput::report_counts::{report_counts_from, BLAST_HITLIST_SIZE};
    let [max_target_seqs, descriptions, alignments] = count_options(command);
    let start = formatting_of(command).map_or(BLAST_HITLIST_SIZE, |formatting| {
        formatting.hitlist_start_count()
    });
    report_counts_from(start, number, max_target_seqs, descriptions, alignments)
}

/// The cuts by which the output formats `numbers` (the formats of one hit list size, in the order
/// in which their search writes them) are searched with others (`BlastpApp::search_cuts`:
/// psiblast's, deltablast's, rpsblast's and rpstblastn's lists; the other programs' are not cut),
/// the archive's join decided by the options of `command` (`BlastpArgs::archive_joins`; options
/// that do not convert keep the archive's own search, which then fails as the formats' searches do)
/// where it may join (`may_join`; else it keeps its own search, the cuts of `LOSAT_X_PSIARCH=0`).
fn cuts_of(
    command: &Commands,
    numbers: &[i32],
    may_join: bool,
) -> Vec<crate::algorithm::blastp::args::ListCut> {
    use crate::algorithm::blastp::args::ListCut;
    match command {
        Commands::Psiblast(args) => BlastpApp::Psiblast.search_cuts(numbers, || {
            may_join
                && args
                    .clone()
                    .into_blastp_args()
                    .is_ok_and(|args| args.archive_joins())
        }),
        // rpstblastn's formatter cuts the lists for the same formats
        // (`blastx::args::ResolvedOptions::shown_lists`).
        Commands::Rpsblast(_) | Commands::Rpstblastn(_) => {
            BlastpApp::Rpsblast.search_cuts(numbers, || false)
        }
        // Its archives join no other format's search (`BlastpArgs::archive_join`).
        Commands::Deltablast(_) => BlastpApp::Deltablast.search_cuts(numbers, || false),
        Commands::Blastp(_)
        | Commands::Tblastn(_)
        | Commands::Blastn(_)
        | Commands::Tblastx(_)
        | Commands::Blastx(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => vec![ListCut::Uncut; numbers.len()],
    }
}

/// The searches of a run: the output formats `numbers` (in the caller's order) grouped by hit
/// list size and by the cut of the hit lists, each group the positions in `numbers` of its formats
/// in the order in which its search writes them. One group is one search (`run_local` call; the
/// searches of a database read the one that the run opened, `api::held`), and every
/// format of it is written from that search, as the command line writes it alone: the
/// command line's search depends on the hit list size, which `-num_descriptions` and
/// `-num_alignments` (without `-max_target_seqs`) can make differ between the pairwise formats (0
/// to 4) and the tabular ones, and on how the format's formatter cuts the hit lists (`cuts_of`):
/// psiblast's and deltablast's XML, XML2 and JSON cut each round's results before its PSSM (so its
/// rounds can differ from the other formats'), and the archive and organism report of psiblast,
/// deltablast, rpsblast and rpstblastn keep the uncut lists; psiblast's archive after a format that
/// cuts a copy of the lists after the round's PSSM shares that format's search, which keeps the
/// uncut lists for it, where the options allow it (LOSAT_X_PSIARCH, `BlastpArgs::archive_joins`).
/// Each format's hit list size is the one that its run alone takes (`report_counts_of`): an
/// imported strategy's `HitlistSize` above 500 stays that of the formats up to 4 without the count
/// options, where `-max_target_seqs` sets the others' (WUX-3 W1 review A Low-3). Without the count
/// options and such a strategy the sizes are equal, and the formats of one cut are one search.
///
/// The searches come in the order of their formats, where the count options put the tabular
/// formats first: the warnings that the formats share belong to the first search's diagnostics,
/// and the command line writes the tabular formats' (`ReportCounts::warnings`). Each search writes
/// its formats in that order, after `lead` where it is one of them: the format whose warnings the
/// caller writes as the run's own, LOSAT Web's argv format (`web/adapter/src/run.rs`
/// `search_groups`, which gives its formats tabular first). The library's call has none: the first
/// group's first format is the first one requested, or with the count options the first tabular
/// one requested where there is one.
///
/// The cuts are taken of the formats of each hit list size in their order of writing, as the
/// engine checks the cuts of a search's formats (`resolve_for_formats`), so that the archive joins
/// a search only after a format of that search that cuts after the round's PSSM; the formats of
/// another size are in other searches. This is the one producer of LOSAT Web's searches, and of the
/// library's before `call_groups` splits rpsblast's and deltablast's (line WUX's WUX-GROUP-ONE): the
/// library took the cuts of all its formats in one list, and the Web its own grouping of these cuts.
/// Where the sizes differ by the count options, which put the tabular formats (the archive and the organism
/// report among them) before the pairwise ones, the cuts are the same either way; they would differ
/// only where the archive comes after a pairwise format of another size without the count options
/// (an imported strategy's `HitlistSize`), which no call reaches: psiblast refuses
/// `-import_search_strategy`, the archives of rpsblast, rpstblastn and deltablast never join, and the
/// other programs cut nothing.
pub(crate) fn search_groups(
    command: &Commands,
    numbers: &[i32],
    lead: Option<usize>,
) -> Vec<Vec<usize>> {
    grouped(command, numbers, lead, true)
}

/// `search_groups`, where the archive may join a search (`may_join`, decided by the options) or
/// keeps its own (the searches of `LOSAT_X_PSIARCH=0`, in their order).
pub(super) fn grouped(
    command: &Commands,
    numbers: &[i32],
    lead: Option<usize>,
    may_join: bool,
) -> Vec<Vec<usize>> {
    let [_, descriptions, alignments] = count_options(command);
    let mut ordered: Vec<usize> = (0..numbers.len()).collect();
    if descriptions.is_some() || alignments.is_some() {
        ordered.sort_by_key(|&position| numbers[position] <= 4);
    }
    let mut written = ordered.clone();
    written.sort_by_key(|&position| Some(position) != lead);
    let sizes: Vec<usize> = numbers
        .iter()
        .map(|&number| report_counts_of(command, number).hitlist_size)
        .collect();
    let mut cuts = vec![crate::algorithm::blastp::args::ListCut::Uncut; numbers.len()];
    let mut classes = sizes.clone();
    classes.sort_unstable();
    classes.dedup();
    for size in classes {
        let searched: Vec<usize> = written
            .iter()
            .copied()
            .filter(|&position| sizes[position] == size)
            .collect();
        let searched_numbers: Vec<i32> =
            searched.iter().map(|&position| numbers[position]).collect();
        for (position, cut) in
            searched
                .into_iter()
                .zip(cuts_of(command, &searched_numbers, may_join))
        {
            cuts[position] = cut;
        }
    }
    let key = |position: usize| (sizes[position], cuts[position]);
    let mut keys = Vec::new();
    for &position in &ordered {
        if !keys.contains(&key(position)) {
            keys.push(key(position));
        }
    }
    keys.into_iter()
        .map(|group| {
            written
                .iter()
                .copied()
                .filter(|&position| key(position) == group)
                .collect()
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,409-418
/// The answer of the format `outfmt` (its number `number`) by which a search with the options of
/// `command`, which takes one answer for all its formats, is searched apart from the formats of the
/// other answer (`call_groups`):
///
/// - rpsblast: whether the search counts its identities again for its reports (`rps_counts_again`);
/// - deltablast: whether the format is the archive (outfmt 11), for which NCBI's run of one round
///   makes no domain section and its run of more writes them as pairwise reports
///   (`blast_engine::section_in_archive`, one answer for a search's sections). Only the organism
///   report (outfmt 18) would share its search (`BlastpApp::search_cuts`).
///
/// `None` for the other programs.
fn searched_apart_by(command: &Commands, outfmt: &str, number: i32) -> Option<bool> {
    use crate::algorithm::blastp::blast_engine::rps_counts_again;
    use crate::blastinput::app::output_format::ARCHIVE_FORMAT;
    match command {
        Commands::Rpsblast(_) => Some(rps_counts_again(BlastpApp::Rpsblast, outfmt)),
        Commands::Deltablast(_) => Some(number == ARCHIVE_FORMAT),
        Commands::Blastp(_)
        | Commands::Tblastn(_)
        | Commands::Blastn(_)
        | Commands::Tblastx(_)
        | Commands::Blastx(_)
        | Commands::Psiblast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => None,
    }
}

// No NCBI counterpart: the command line writes one format per run.
/// The one producer of the searches of a library call of `formats` (their `-outfmt` numbers
/// `numbers`): the groups of `search_groups`, each whose formats `searched_apart_by` answers in two
/// ways as two searches, the first format's first, so that each format shows what its run alone
/// shows: rpsblast's identities of a masked query, deltablast's domain sections.
fn call_groups(command: &Commands, formats: &[&str], numbers: &[i32]) -> Vec<Vec<usize>> {
    let groups = search_groups(command, numbers, None);
    let answer = |position: usize| searched_apart_by(command, formats[position], numbers[position]);
    let mut split = Vec::with_capacity(groups.len());
    for group in groups {
        let first = group.first().and_then(|&position| answer(position));
        let (same, other): (Vec<usize>, Vec<usize>) = group
            .into_iter()
            .partition(|&position| answer(position) == first);
        split.push(same);
        if !other.is_empty() {
            split.push(other);
        }
    }
    split
}

/// The `-outfmt` values of `formats` that the search of the positions `group` (a group of
/// `call_groups`) does not write, in the call's order: those of the call's other searches, over
/// which, with its own, a search of the programs that decide them so decides the call's refusals
/// (`ReportOutputs::other_outfmts`). Empty where the call is one search.
fn other_formats<'f>(formats: &[&'f str], group: &[usize]) -> Vec<&'f str> {
    formats
        .iter()
        .enumerate()
        .filter(|(position, _)| !group.contains(position))
        .map(|(_, outfmt)| *outfmt)
        .collect()
}

/// The steps of a call (`SpanCalls`) whose formats `formats` (their `-outfmt` numbers `numbers`)
/// fall into the searches `groups` (`call_groups`), by which the call fails with the alone error
/// of its first format, in the call's order, that fails alone (the rule of 2026-12-14,
/// docs/decisions/OWNER_DECISIONS.d/2098.md; its limit at a format's own error:
/// `ReportOutputs::end_alone`): each search's error is that of the first of its
/// formats, in the call's order, that fails alone (`ReportOutputs::search_formats_alone`), and of
/// those the call gives the one of the lowest place (`SpanCalls::key`). The steps are the search of
/// each group, step `2 * g`, whose order is its group's (under `-num_descriptions` or
/// `-num_alignments` the formats above 4 come before 0 to 4, which share a group where every
/// format gets one hit list size), and the end of the archives that join it
/// (`alone::joined_archives`), step `2 * after + 1` after the search of the group `after` where it
/// is handled (`alone::archive_end_group`). A step of a search writes its formats as before, also
/// where an earlier one failed (the call's failed reports are the caller's to drop); the call runs
/// it only where a format of it or of a later step may come before that failure
/// (`SpanCalls::after_step`). `None` where the steps take the formats in the call's order.
fn call_steps(
    command: &Commands,
    formats: &[&str],
    numbers: &[i32],
    groups: &[Vec<usize>],
) -> Option<SpanCalls> {
    let mut steps = vec![None; formats.len()];
    for (ordinal, group) in groups.iter().enumerate() {
        let joined = alone::joined_archives(command, formats, group);
        for (slot, &position) in group.iter().enumerate() {
            let step = match joined.contains(&position) {
                true => {
                    2 * alone::archive_end_group(command, numbers, groups, ordinal, position) + 1
                }
                false => 2 * ordinal,
            };
            steps[position] = Some((step, slot));
        }
    }
    SpanCalls::of_steps(steps)
}

// NCBI's application layer reads its environment and registry files before its own code runs,
// and a database is found by them (the `BLASTDB` search path); LOSAT rejects the settings that
// change the output. A search of records reads them where NCBI's library looks something up
// itself: the directory of BLASTN's `-window_masker_taxid`, the taxonomy database of the plural
// names and the organism report (outfmt 18) and the file of a `-matrix` that NCBI's tables do not
// have (TBLASTX, ungapped BLASTX). The settings are the call's application start's
// (`start::CallStart::settings`).
/// How a `run_local` call's run ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RunEnd {
    /// After its last query.
    Searched,
    /// Where NCBI's `CATCH_ALL` ends the run with exit status 0 and no word (a `CEofException`:
    /// a header record's, `common::database::database_error_of`, or the `-in_pssm` reader's,
    /// `pssm_search::in_pssm`): the reports written before it are the run's, and no query is
    /// searched after it (`batches::Batches`).
    WithoutPost,
}

/// One `run_local` call: the program's entry for the parsed arguments and `inputs`
/// (`run_local_entry`), whose end is the command line's run's (`run_end`): a run that NCBI ends
/// with exit status 0 and no word ends the call without an error (`RunEnd::WithoutPost`), and an
/// NCBI error after NCBI's main-thread diagnostic stream failed is the text that the command line
/// writes for it.
pub(super) fn run_local(
    command: Commands,
    inputs: Inputs<'_>,
    outputs: &mut ReportOutputs<'_>,
    start: &mut CallStart<'_>,
) -> anyhow::Result<RunEnd> {
    // The call's code runs on this thread with the call's own diagnostic stream (one batch of
    // `run_batches` after another's of another call, too), and its searches' workers with it
    // (`utils::threading::with_search_pool`, or the pool that the call's searches share,
    // `CallStart::with_pool`).
    let _run = start.enter();
    let pssm_streams = own_pssm_streams(&command);
    let result = run_local_entry(command, inputs, outputs, start);
    // The `-out` file of `run_to_file` ends as the command line's run ends its `-out` stream
    // (`ReportOutputs::end_out`), before the run's error is written as `CATCH_ALL` writes it.
    // Then a call that is a run of its own ends its PSSM streams, as the command line's
    // application object deletes them after a run that ended without an error
    // (`PssmVersions::end`: `BLAST failed to write output`, exit status 6, where a save failed).
    let result = outputs.end_out(result);
    run_end(result.and_then(|()| pssm_streams.map_or(Ok(()), |streams| streams.end())))
}

/// The PSSM streams of psiblast's or deltablast's `command` where its call is a run of its own
/// (`PssmCheckScope::Call`); the batches of `run_batches` share the run's, which the batches end
/// after the last (`batches::Batches`).
fn own_pssm_streams(command: &Commands) -> Option<crate::algorithm::psiblast::pssm::PssmVersions> {
    use crate::algorithm::psiblast::pssm::PssmCheckScope;
    match command {
        Commands::Psiblast(args) if args.pssm_check == PssmCheckScope::Call => {
            Some(args.pssm_versions.clone())
        }
        Commands::Deltablast(args) if args.pssm_check == PssmCheckScope::Call => {
            Some(args.pssm_versions.clone())
        }
        _ => None,
    }
}

/// The end of a call whose run ended with `result` (`run_local`), or of the batches' run
/// (`batches::Batches`), as the command line's run's ends.
pub(super) fn run_end(result: anyhow::Result<()>) -> anyhow::Result<RunEnd> {
    let Err(error) = result else {
        return Ok(RunEnd::Searched);
    };
    let Some(native) = error.downcast_ref::<crate::cli::NativeError>() else {
        return Err(error);
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
    // `CATCH_ALL`'s silent end (`cli::NativeError::silent_end`: a `CEofException` of the `-in_pssm`
    // reader's, `pssm_search::in_pssm`, or of a header record's,
    // `common::database::database_error_of`): NCBI's run returns 0 without a word, so the call
    // succeeds with what it wrote (tblastn's error archive of the saved messages,
    // `report::archive::silent_end_lines`, or nothing).
    if crate::cli::is_silent_end(&error) {
        return Ok(RunEnd::WithoutPost);
    }
    // After NCBI's object manager failed the stream (`ncbi_exception::main_diag_failbit`, this
    // call's run, `CallStart::new`), `CATCH_ALL` writes its line feeds alone
    // (`cli::catch_all_text`), as the command line writes the error.
    if crate::ncbi_exception::main_diag_failbit() {
        let message = crate::cli::catch_all_text(&native.message).to_vec();
        return Err(crate::cli::NativeError {
            exit: native.exit,
            message,
        }
        .into());
    }
    Err(error)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:173-220
/// One search of the records `query` against the database of `command`'s `-db`: the one dispatch
/// of the library's calls (`run_local_entry`) and of LOSAT Web's runs
/// (`web_adapter::run_database`) to the program's `run_local_database`. `settings` are the
/// application settings of the run's start, which find the database, and `databases` the databases
/// that the run's searches share (`api::held`): the first search opens them, each later one reads
/// them. `packed` holds the letters of packed records, which BLASTN alone searches (the others'
/// calls refuse them, `packed::check_call`).
pub(crate) fn search_database(
    command: Commands,
    query: &[FastaRecord],
    packed: Option<PackedSide<'_>>,
    end: &super::QueryEnd,
    settings: ApplicationSettings,
    databases: &mut HeldDatabases,
    outputs: &mut ReportOutputs<'_>,
) -> anyhow::Result<()> {
    match command {
        Commands::Blastp(args) => {
            run_local_database_blastp(args, query, end, settings, &mut databases.blastp, outputs)
        }
        Commands::Tblastn(args) => {
            run_local_database_tblastn(args, query, end, settings, &mut databases.tblastn, outputs)
        }
        Commands::Blastn(args) => {
            let held = &mut databases.blastn;
            run_local_database_blastn(args, query, packed, end, settings, held, outputs)
        }
        Commands::Tblastx(args) => {
            run_local_database_tblastx(args, query, end, settings, &mut databases.tblastx, outputs)
        }
        Commands::Blastx(args) => {
            run_local_database_blastx(args, query, end, settings, &mut databases.blastx, outputs)
        }
        Commands::Psiblast(args) => {
            let args = psiblast_args(args, outputs)?;
            run_local_database_blastp(args, query, end, settings, &mut databases.blastp, outputs)
        }
        Commands::Rpsblast(args) => {
            let args = args.into_blastp_args()?;
            run_local_database_blastp(args, query, end, settings, &mut databases.blastp, outputs)
        }
        Commands::Rpstblastn(args) => {
            let args = args.into_blastx_args()?;
            run_local_database_blastx(args, query, end, settings, &mut databases.blastx, outputs)
        }
        Commands::Deltablast(args) => {
            let args = deltablast_args(args, outputs)?;
            run_local_database_blastp(args, query, end, settings, &mut databases.blastp, outputs)
        }
        Commands::Makedb(_) | Commands::Rpsbproc(_) => {
            unreachable!("Program::parse admits the search programs only")
        }
    }
}

/// The program's entry of a `run_local` call.
fn run_local_entry(
    mut command: Commands,
    inputs: Inputs<'_>,
    outputs: &mut ReportOutputs<'_>,
    start: &mut CallStart<'_>,
) -> anyhow::Result<()> {
    let (query, subject) = (inputs.query, inputs.subject);
    // How the reading of the query records ended, which the search meets in its batch
    // (`Inputs::query_end`).
    let end = inputs.end();
    // The ids of the records' reading, which the search resolves its `-subject` finds in as the
    // command line does (`InputRecords::id_scope`); a database search reads no subject record.
    super::input::set_id_scope(&mut command, inputs.id_scope);
    if inputs.database {
        let settings = start.settings();
        let packed = inputs.packed.and_then(|packed| packed.query);
        let databases = start.databases();
        return search_database(command, query, packed, end, settings, databases, outputs);
    }
    // The file of a `-matrix` that NCBI's tables do not have, looked up with the call's settings
    // where each program's search looks it up, as on the command line (`start::
    // give_subject_matrix_search`, which LOSAT Web's run gives from its own start).
    start.give_subject_matrix_search(&mut command);
    // The taxonomy database of a `-subject` search's reports: the call's settings, which LOSAT
    // Web's run gives from its own start (`start::give_subject_taxdb`).
    start.give_subject_taxdb(&mut command);
    match command {
        Commands::Blastp(args) => run_local_blastp(args, query, end, subject, "", "", outputs),
        Commands::Tblastn(args) => run_local_tblastn(args, query, end, subject, outputs),
        Commands::Blastn(mut args) => {
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:446-448
            // The counts file of `-window_masker_db` is read from the file system, as on the
            // command line (LOSAT Web's host gives its own source).
            if args.window_masker_db.is_some() {
                args.window_masker_counts = Some(Arc::new(crate::utils::winmask::FileCounts));
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/winmask_filter.cpp:381-388
            // The directory of `-window_masker_taxid` is looked for by NCBI's library itself, in
            // the environment and `.ncbirc`; LOSAT reads it with the application settings, as
            // a database search of the library does.
            if args.window_masker_taxid.is_some_and(|taxid| taxid != 0) {
                let settings = start.settings();
                args.window_masker_registry = Some(settings.window_masker_registry);
                args.window_masker_counts = Some(Arc::new(crate::utils::winmask::FileCounts));
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:368-372
            // The database of `-filtering_db` is looked up as the database of `-db` (the call's
            // settings), by the repeat search of each query batch.
            if args.filtering_db.is_some() {
                let settings = start.settings();
                args.resolve_repeat_filter(&settings);
            }
            run_local_letters_blastn(args, query, end, subject, inputs.packed, outputs)
        }
        Commands::Tblastx(args) => run_local_tblastx(args, query, end, subject, outputs),
        Commands::Blastx(args) => run_local_blastx(args, query, end, subject, outputs),
        Commands::Psiblast(args) => {
            let args = psiblast_args(args, outputs)?;
            run_local_blastp(args, query, end, subject, "", "", outputs)
        }
        Commands::Deltablast(args) => {
            let args = deltablast_args(args, outputs)?;
            run_local_blastp(args, query, end, subject, "", "", outputs)
        }
        Commands::Rpsblast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => {
            unreachable!(
                "the RPS programs' parsers have no -subject, Program::parse refuses the others"
            )
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:233-241
/// blastp's arguments for psiblast's search and its rounds (`algorithm::psiblast`,
/// `PsiblastArgs::into_blastp_args`), after LOSAT's refusals of each requested format.
fn psiblast_args(
    args: crate::algorithm::psiblast::PsiblastArgs,
    outputs: &ReportOutputs<'_>,
) -> anyhow::Result<crate::algorithm::blastp::args::BlastpArgs> {
    check_outfmts(args.out.as_deref(), outputs, BlastpApp::Psiblast)?;
    args.into_blastp_args()
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-242
/// blastp's arguments for deltablast's search (`DeltablastArgs::into_blastp_args`), after LOSAT's
/// refusals of each requested format.
fn deltablast_args(
    args: crate::algorithm::deltablast::DeltablastArgs,
    outputs: &ReportOutputs<'_>,
) -> anyhow::Result<crate::algorithm::blastp::args::BlastpArgs> {
    check_outfmts(args.out.as_deref(), outputs, BlastpApp::Deltablast)?;
    args.into_blastp_args()
}

/// LOSAT's refusals of each requested format in a search of `app` with psiblast's options
/// (`PsiblastArgs::check_outfmt`), `out` its `-out`.
fn check_outfmts(
    out: Option<&std::path::Path>,
    outputs: &ReportOutputs<'_>,
    app: BlastpApp,
) -> anyhow::Result<()> {
    for format in &outputs.formats {
        // The library writes no search strategy file (`search::validate`).
        crate::algorithm::psiblast::PsiblastArgs::check_outfmt(
            format.outfmt,
            format.side_out(out),
            false,
            app,
        )?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
// No NCBI counterpart: NCBI's application reads its records itself, with the option, for the one
// format of its run.
/// The refusals of a call's records before its searches, which the formats `numbers` (the
/// `-outfmt` numbers of the call) decide: the one check of every search of read records (`run`,
/// `run_to_file`, `run_collect` through `searches`, and `run_batches`, whose batches write the
/// tabular format). Records that carry the options of their reading (`InputRecords`) are refused
/// first where those differ from the search's (`ReadOptions::refusal`, `Error::Argv`): the
/// query's, then the subject's. Records read without their ids for a search with `-parse_deflines`
/// are refused (the reports would show the local ids of a search without the option). These are the
/// call's own refusals, which no run of the command line meets: the call ends with them at once,
/// without what the run of an imported strategy writes before its inputs. So does the reader's
/// refusal of two subject records of one Seq-id under `-parse_deflines` (`Error::Search`,
/// `input::subject_pair`), which records of two readings may join; two of one weak family pass,
/// whatever the formats: the search refuses a pair with an untitled record in the formats that make
/// titles (`query_batch::SubjectFinds::resolve`), in the scope that the call gives
/// (`CallQueries::scope`).
/// Records that pass are searched as the query records it gives (`CallQueries`). Records that carry
/// the ids of a reading (`Inputs::id_scope`) of which one is not that reading's, as a subject or a
/// query that another reading's gave (`InputRecords::subject`, `InputRecords::query`), are searched
/// in the ids of the call's own reading of them all (`call_reading`), where the search writes or
/// refuses the finds as the command line does for the same records in one file. Without the ids of
/// any reading (`Inputs::new`), a query that the subjects find as a record with other contents ends
/// the queries, except in the programs whose hits are their own records
/// (`input::hits_are_own_records`). A query that is one record with a subject carries that mark in a
/// call of a query-anchored format (outfmt 1 to 4), as in one reading of both.
pub(super) fn check_inputs(
    search: &Search,
    inputs: Inputs<'_>,
    numbers: &[i32],
) -> Result<CallQueries, Error> {
    let records = || inputs.query.iter().chain(inputs.subject);
    // One parse of the command line (`Search::any_subject` parses it at each call).
    let options = ReadOptions::of(search.program(), &search.any_subject());
    // Records that carry the options of their reading (`InputRecords`) and were read with others:
    // the query's, then the subject's.
    for (read, role) in [
        (inputs.query_read, Role::Query),
        (inputs.subject_read, Role::Subject),
    ] {
        if let Some(refusal) = read.and_then(|read| read.refusal(&options, role)) {
            return Err(Error::Argv(refusal.into()));
        }
    }
    let parse_deflines = options.parse_deflines();
    if parse_deflines
        && records().next().is_some()
        && records().all(|record| record.believed().is_none())
    {
        return Err(Error::Argv(
            "-parse_deflines needs the records of read_inputs, which reads the ids".into(),
        ));
    }
    // The `-subject` records of the call under `-parse_deflines`, whose finds NCBI's scope of one
    // reading decides:
    // - with the scope of a reading that holds them all, no pair of one weak family among them: that
    //   scope (a pair is judged for the call's subjects, once a scope, and the reading's may be
    //   others);
    // - with the scope of a reading that does not: the scope of the call's reading of them;
    // - without one (`Inputs::new` from the fields of `InputRecords`, or from the records of two
    //   readings): `left_reading`.
    // A strategy's records are those of its reading: none can join them (`Inputs::strategy`).
    let of_strategy = inputs.strategy.is_some() && inputs.id_scope.is_some();
    let mut reading = CallReading::default();
    if parse_deflines && !inputs.database && !inputs.subject.is_empty() && !of_strategy {
        let program = search.program();
        let paired = super::input::subject_pair(program, inputs.subject)?;
        match inputs.id_scope {
            Some(scope) => {
                let held = !paired
                    && !scope.has_subject_pair()
                    && scope.has_read(call_records(inputs).map(|(role, _, record, ids)| {
                        let mark = move || record_mark(program, role, record, ids);
                        (role == Role::Query, ids.ids.as_slice(), mark)
                    }));
                if !held {
                    reading = call_reading(program, inputs, paired);
                }
            }
            None => reading = left_reading(search, inputs, paired),
        }
    }
    Ok(CallQueries::new(inputs.query, reading, numbers))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:134,199-200 (`SetOptions` reads
// the `-subject` records, then checks the options and the format, before the first query batch)
/// The query records that a call searches and the scope of ids that it searches them in
/// (`check_inputs`): the caller's, or, where the records are not those of one reading whose ids they
/// carry, the records and the scope as the call's reading of them gives them (`CallReading`), as one
/// reading of both gives them.
///
/// Where it refuses a query of records without the ids of a reading (`left_reading`) that the
/// subjects find as a record with other contents (`input::subject_find_end`), the records before
/// it, which end with that refusal as with a reader's error on it (`QueryEnd::Error`, the end of
/// the records of `read_input_records` whose reader failed on a query). The search meets it where
/// the command line's batches meet a query that the reader refuses: after the checks of the options
/// and of the formats, which NCBI's application makes before it reads the first query (its refusal
/// of `-outfmt 17` of a program other than BLASTN comes first, as on LOSAT's command line), and
/// after the reports of the query batches before its batch, which is not searched (line RG-XT item
/// lib-refusal-order-fmt).
///
/// Where it finds a query (before such a refusal) that is one record with a subject which its own
/// reading did not mark (one reading of the queries and another of the subjects: neither had
/// records of the other role), or one that its reading marked and that is not one with a subject of
/// the call (whose subject another replaced), copies of them with the call's mark
/// (`BelievedIds::shared`), as one reading of both gives them (`reader::add_to_id_scope`). The mark
/// changes only the reports of the query-anchored formats (outfmt 1 to 4, which stack the subject's
/// rows on the query's or refuse the section that NCBI BLAST+ aborts on:
/// `query_anchored::subject_is_query_record`, `query_anchored::subject_section_asked`; BLASTX's
/// held records read it too, whose queries, of the other molecule type, are never one record with a
/// subject), so the copies are made only for a call that asks one of them: one copy of the call's
/// queries, dropped at the call's end (line RG-XT item lib-two-read-tx-anchored).
///
/// None of these, and no allocation, in every other call.
#[derive(Debug, Default)]
pub(super) struct CallQueries {
    /// The number of the queries before the refused query, and the end that the refusal gives
    /// them; `None`: the caller's records and their end.
    end: Option<(usize, super::input::QueryEnd)>,
    /// Copies of the query records (before the refused query) with the call's marks of one record
    /// with a subject; `None`: the caller's records.
    marked: Option<Vec<FastaRecord>>,
    /// The scope that the search takes in place of the inputs' (`CallReading::scope`); `None`: the
    /// inputs'.
    scope: Option<Arc<crate::seqid::id_scope::IdScope>>,
}

impl CallQueries {
    /// The query records of a call of the formats `numbers` whose queries `query` the call's
    /// reading `reading` ends or marks.
    fn new(query: &[FastaRecord], reading: CallReading, numbers: &[i32]) -> Self {
        let CallReading { end, marks, scope } = reading;
        let searched = end.as_ref().map_or(query, |(count, _)| &query[..*count]);
        let marked = Self::marked(searched, &marks, numbers);
        Self { end, marked, scope }
    }

    /// Copies of the query records `query` of a call of the formats `numbers`, with the marks
    /// `marks` (`CallReading::marks`; those past `query`, after a refused query, are not searched),
    /// where there are some and a format is query-anchored; none otherwise.
    fn marked(
        query: &[FastaRecord],
        marks: &[QueryMark],
        numbers: &[i32],
    ) -> Option<Vec<FastaRecord>> {
        use crate::blastinput::app::output_format::{
            FLAT_QUERY_ANCHORED_NO_IDENTITIES, QUERY_ANCHORED_IDENTITIES,
        };
        let anchored = QUERY_ANCHORED_IDENTITIES..=FLAT_QUERY_ANCHORED_NO_IDENTITIES;
        let marks = &marks[..marks.partition_point(|&(index, _)| index < query.len())];
        if marks.is_empty() || !numbers.iter().any(|number| anchored.contains(number)) {
            return None;
        }
        Some(Self::copies(query, marks))
    }

    /// Copies of `query` with the marks `marks`.
    #[cold]
    #[inline(never)]
    fn copies(query: &[FastaRecord], marks: &[QueryMark]) -> Vec<FastaRecord> {
        let mut records = query.to_vec();
        for &(index, shared) in marks {
            let believed = records[index]
                .source
                .as_mut()
                .and_then(|source| source.believed.as_mut());
            if let Some(ids) = believed {
                Arc::make_mut(ids).shared = shared;
            }
        }
        records
    }

    /// `inputs` with these query records, their end and the scope in place of the caller's, where
    /// the call gives them.
    pub(super) fn of<'a>(&'a self, inputs: Inputs<'a>) -> Inputs<'a> {
        let inputs = Inputs {
            id_scope: self.scope.as_ref().or(inputs.id_scope),
            ..inputs
        };
        let query = self.marked.as_deref().unwrap_or(inputs.query);
        match &self.end {
            Some((count, end)) => Inputs {
                query: &query[..*count],
                query_end: Some(end),
                ..inputs
            },
            None => Inputs { query, ..inputs },
        }
    }

    /// `inputs` with these query records, and the end and the scope that the call gives in place of
    /// theirs (`of`), for the batches of `run_batches`, which hold both. Their search writes the
    /// tabular format, which reads no mark of one record with a subject (the call made no copies).
    pub(super) fn into_parts<'a>(self, inputs: Inputs<'a>) -> (Inputs<'a>, CallParts) {
        debug_assert!(self.marked.is_none(), "copies of a tabular search");
        let (count, end) = self.end.unzip();
        let inputs = Inputs {
            query: &inputs.query[..count.unwrap_or(inputs.query.len())],
            ..inputs
        };
        let scope = self.scope;
        (inputs, CallParts { end, scope })
    }
}

/// What a call gives in place of its inputs' (`CallQueries::into_parts`); `None`: the inputs'.
#[derive(Default)]
pub(super) struct CallParts {
    /// The end of the query records.
    pub(super) end: Option<super::input::QueryEnd>,
    /// The scope of the ids that the search takes.
    pub(super) scope: Option<Arc<crate::seqid::id_scope::IdScope>>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
/// The call's reading of the records of `inputs`, searched without the ids of a reading
/// (`check_inputs`), as one reading of both reads them (`call_reading`): `read_inputs`' refusal
/// (`input::subject_find_end`, the search's program's words) of the first query that the subjects
/// find as a record with other contents, with the number of the queries before it, where it ends
/// them (none where the program's hits are their own records), and the queries that it marks as one
/// record with a subject and their own reading did not (`CallReading`); none where the ids of the
/// subjects find no query
/// (`pssm_search::scope_of_subjects`): the ordinary call ends there. `paired`: two subjects are of
/// one weak family (`input::subject_pair`), which the search judges in the scope of the subjects,
/// or where they find a query, in the scope of the reading of the queries searched
/// (`CallReading::scope`), as the command line judges a query of a later batch.
#[inline(never)]
fn left_reading(search: &Search, inputs: Inputs<'_>, paired: bool) -> CallReading {
    use crate::seqid::id_scope::Collision;
    let Some(subjects) = crate::algorithm::pssm_search::scope_of_subjects(true, inputs.subject)
    else {
        return CallReading::default();
    };
    let found = inputs
        .query
        .iter()
        .filter_map(FastaRecord::believed)
        .any(|believed| !matches!(subjects.collision(&believed.ids, "query"), Collision::None));
    if !found {
        let scope = paired.then(|| {
            subjects.note_subject_pair();
            Arc::new(subjects)
        });
        return CallReading {
            scope,
            ..CallReading::default()
        };
    }
    // The queries before the refused one are read again without it and those after it, so that the
    // scope and the marks are of the queries searched. The refusal compares a query with the
    // subjects alone, so that second reading refuses none.
    let (program, mut inputs, mut end) = (search.program(), inputs, None);
    loop {
        let reading = call_reading(program, inputs, paired);
        let refused = reading
            .scope
            .as_deref()
            .and_then(|scope| super::input::subject_find_end(scope, program, inputs.query));
        let Some((at, refusal)) = refused else {
            return CallReading { end, ..reading };
        };
        inputs.query = &inputs.query[..at];
        end = Some((at, refusal));
    }
}

/// The mark of a query (its index) in a call: whether it is one record with a subject.
type QueryMark = (usize, Option<crate::seqid::id_scope::SharedRecord>);

/// What one reading of the records of a call finds (`call_reading`).
#[derive(Default)]
struct CallReading {
    /// `read_inputs`' refusal (`input::subject_find_end`) of the first query that the subjects
    /// find as a record with other contents, as `read_inputs` finds it in one reading of them
    /// (`refuse_subject_finds`), with the number of the queries before it: the scope's answer for
    /// the query's ids after the reading (`IdScope::collision`), so a later query of the ids of a
    /// query that is one record with a subject is not refused either. For records without the ids of
    /// a reading only (`left_reading`): the search resolves the finds of the others in `scope`.
    end: Option<(usize, super::input::QueryEnd)>,
    /// The queries (ascending) whose mark of one record with a subject (`BelievedIds::shared`) is
    /// not the one that the scope gave as it read them (`IdScope::add_record`:
    /// `Collision::shared`), which the reader of one reading gives (`reader::add_to_id_scope`), and
    /// that mark.
    marks: Vec<QueryMark>,
    /// The scope that the search takes in place of the inputs': the call's reading's, or of the
    /// subjects alone where two of them are of one weak family and find no query (`left_reading`);
    /// `None`: the inputs'.
    scope: Option<Arc<crate::seqid::id_scope::IdScope>>,
}

/// The records of `inputs` that have ids under `-parse_deflines`, in the order in which a reading
/// takes them, the subjects first: the role, the index in the role's records, the record, its ids.
fn call_records<'a>(
    inputs: Inputs<'a>,
) -> impl Iterator<
    Item = (
        Role,
        usize,
        &'a FastaRecord,
        &'a crate::blastinput::fasta_reader::believed::BelievedIds,
    ),
> {
    let of = |role, records: &'a [FastaRecord]| {
        let records = records.iter().enumerate();
        records.filter_map(move |(index, record)| Some((role, index, record, record.believed()?)))
    };
    of(Role::Subject, inputs.subject).chain(of(Role::Query, inputs.query))
}

/// The mark that a reading of `program` gives the record `record` of the role `role` with the ids
/// `ids` (`RecordMark`: the defline that the library's readings keep, the record's whole letters,
/// `archive_letters`, also of a cut record, which the mark takes in upper case; its gaps are runs
/// among them, as the reader's mark takes them, `RecordMark::new`); none for ids not written on the
/// defline.
fn record_mark(
    program: Program,
    role: Role,
    record: &FastaRecord,
    ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
) -> Option<crate::seqid::id_scope::RecordMark> {
    let source = record.source.as_deref();
    let defline = source.map_or(&[][..], |source| &source.defline);
    (ids.written_ids && !defline.is_empty()).then(|| {
        crate::seqid::id_scope::RecordMark::new(
            defline,
            is_protein(program, role),
            record.archive_letters(),
            std::iter::empty(),
        )
    })
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// One reading of the records of `inputs`, as `read_input_records` reads them: the scope of the
/// subjects' ids, then the queries', each record with its mark (`record_mark`), so a query of a
/// subject's defline and letters is one record with it (`Collision::Shared`), and so is a later
/// query of that query's ids; with the pair noted where two subjects are of one weak family
/// (`paired`), as the reader notes it. Rare: a call comes here only where its records are not those
/// of the reading whose ids they carry, where two subjects are such a pair (`check_inputs`), or
/// where the subjects of records without such ids find a query (`left_reading`).
#[cold]
#[inline(never)]
fn call_reading(program: Program, inputs: Inputs<'_>, paired: bool) -> CallReading {
    let scope = crate::seqid::id_scope::IdScope::new();
    let mut marks = Vec::new();
    for (role, index, record, believed) in call_records(inputs) {
        let mark = record_mark(program, role, record, believed);
        let name = match role {
            Role::Query => "query",
            Role::Subject => "subject",
        };
        let shared = scope.add_record(&believed.ids, mark, name).shared();
        if role == Role::Query && shared != believed.shared {
            marks.push((index, shared));
        }
    }
    if paired {
        scope.note_subject_pair();
    }
    CallReading {
        end: None,
        marks,
        scope: Some(Arc::new(scope)),
    }
}

/// The searches of a call: `formats` grouped by hit list size, cut and identities (`call_groups`),
/// the threads of the pool they share, the formats' `-outfmt` numbers, and the query records that
/// the searches read (`CallQueries::of`). A `-outfmt` value that the command line rejects, and a
/// call without formats (the engines refuse one), fail here, before any search; the command line's
/// error of a value goes to the `-logfile` file of a program whose run's messages go there
/// (`run_messages_follow_log`), as there (`RunLog::post`). The records are
/// checked for the formats after their values, as the command line reads its records after its
/// arguments (`check_inputs`).
///
/// A search of an imported strategy that ends here writes first what the command line's run writes
/// before its inputs (`strategy::before_inputs`): the import's warnings, to `diagnostics`, and the
/// errors that come before the refusal of a value here (`-query_loc`'s, the `-out` file's, which
/// `open` makes, and an earlier format's), which are then the call's. The call's own refusal of its
/// records ends it here, without those lines (`check_inputs`). A query that the subjects find as a
/// record with other contents is refused in the search's run, which meets the end of the query
/// records that `CallQueries` gives after what the run writes after its database arguments
/// (`strategy::after_database`: the index arguments' error, the warnings of the options that the
/// strategy replaces). A search that goes on writes the lines before its inputs in its run.
fn searches(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
    start: &CallStart<'_>,
    log: &mut RunLog,
    diagnostics: &mut (dyn Write + Send),
    open: impl FnOnce() -> anyhow::Result<()>,
) -> Result<(Vec<Vec<usize>>, usize, Vec<i32>, CallQueries), Error> {
    use super::error::{chain_bytes, ErrorMessage};
    use crate::blastinput::app::parse_formatting_string;
    if formats.is_empty() {
        return Err(Error::Argv("no output format was requested".into()));
    }
    let command = start.command_ref();
    let outfmts: Vec<&[u8]> = formats.iter().map(|outfmt| outfmt.as_bytes()).collect();
    let before_inputs =
        |lines: &mut dyn Write| super::strategy::before_inputs(command, &outfmts, lines, open);
    let numbers: anyhow::Result<Vec<i32>> = formats
        .iter()
        .map(|outfmt| parse_formatting_string(outfmt).map(|choice| choice.number))
        .collect();
    let numbers = match numbers {
        Ok(numbers) => numbers,
        Err(refusal) => {
            return Err(match before_inputs(&mut log.sink(diagnostics, true)) {
                // An error that comes before the value's.
                Err(error) if chain_bytes(&error) != chain_bytes(&refusal) => log.failed(&error),
                // The value's own, which the import's run gives too.
                Ok(()) | Err(_) => {
                    log.post(&refusal);
                    Error::Argv(ErrorMessage::of_run(
                        chain_bytes(&refusal),
                        crate::cli::exit_status(&refusal),
                    ))
                }
            });
        }
    };
    let queries = check_inputs(search, inputs, &numbers)?;
    let groups = call_groups(command, formats, &numbers);
    if groups.len() > 1 {
        if let Some(option) = pssm_file_option(command) {
            return Err(Error::Argv(format!(
                "{option} is not accepted by the library API with formats that take two searches (two hit list sizes, or psiblast's or deltablast's outfmt 5 and 13 to 16, its outfmt 18, or its outfmt 11 where it does not share another format's search, each with other formats): the PSSM files are one search's; search those formats in calls of their own"
            ).into()));
        }
    }
    Ok((groups, num_threads(command), numbers, queries))
}

// No NCBI counterpart: the command line writes one format per run, so one search writes its PSSM
// files; the library's call of formats that take two searches searches twice (`call_groups`).
/// The PSSM file option (`-out_pssm`, else `-out_ascii_pssm`) of a psiblast or deltablast search
/// that can write one (`PsiblastPssmOptions::writes_files`).
fn pssm_file_option(command: &Commands) -> Option<&'static str> {
    let args = match command {
        Commands::Psiblast(args) => args.clone().into_blastp_args(),
        Commands::Deltablast(args) => args.clone().into_blastp_args(),
        _ => return None,
    };
    let options = args.ok()?.psiblast_pssm?;
    options.writes_files().then(|| {
        if options.out_pssm.is_some() {
            "-out_pssm"
        } else {
            "-out_ascii_pssm"
        }
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:286-288
// The formatters print to their streams as each result comes; here the streams are the caller's.
/// Runs the search and writes each report to its writer as the search makes it, and the command
/// line's warnings to `diagnostics`. `reports` holds an `-outfmt` value and a writer per report.
/// Each writer receives the bytes that the command line writes to `-out` for that `-outfmt` alone.
/// The formats are grouped as in `run_collect`, which says when that takes two searches and whose
/// warnings the diagnostics are. The writers are not buffered here, so a file's writer should be a
/// `BufWriter`.
///
/// The error is the command line's: the message of its parser or of the engine
/// (`Error::Search`). The search writes nothing to the process's standard output or error, and
/// never ends the process. Where a writer of `reports` fails, the error is the writer's, with the
/// exit status 6 of the command line's failed write. An error ends the call before its later
/// searches, but for those of a format that stands before the failing one in the call
/// (`run_collect`). What was written before an error stays in the writers;
/// [`run_collect_written`] returns the same bytes with the error ([`Failed`]).
pub fn run(
    search: &Search,
    inputs: Inputs<'_>,
    reports: &mut [(&str, &mut (dyn Write + Send))],
    diagnostics: &mut (dyn Write + Send),
) -> Result<(), Error> {
    run_in(search, inputs, reports, diagnostics, None)
}

/// [`run`] over `opening`.
pub(super) fn run_in(
    search: &Search,
    inputs: Inputs<'_>,
    reports: &mut [(&str, &mut (dyn Write + Send))],
    diagnostics: &mut (dyn Write + Send),
    opening: Opening<'_>,
) -> Result<(), Error> {
    let mut writers: Vec<(&str, CallersWriter<'_>)> = reports
        .iter_mut()
        .map(|(outfmt, writer)| (*outfmt, CallersWriter(&mut **writer)))
        .collect();
    let mut reports: Vec<(&str, &mut (dyn Write + Send))> = writers
        .iter_mut()
        .map(|(outfmt, writer)| (*outfmt, writer as &mut (dyn Write + Send)))
        .collect();
    run_to_writers(search, inputs, &mut reports, diagnostics, opening)
}

/// A report's writer that the caller gave (`run`): its failure is marked
/// (`error::CallersWriteFailure`), so that the call's error has the exit status of a failed write.
/// A write that takes nothing is such a failure already here (`write_all`'s `WriteZero`): the
/// engine's writers around this one (`alone::CountingWriter`) would make the error themselves,
/// without the mark.
struct CallersWriter<'a>(&'a mut (dyn Write + Send));

impl Write for CallersWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        match self.0.write(bytes) {
            Ok(0) if !bytes.is_empty() => Err(CallersWriteFailure::of(std::io::Error::new(
                std::io::ErrorKind::WriteZero,
                "failed to write whole buffer",
            ))),
            written => written.map_err(CallersWriteFailure::of),
        }
    }

    fn write_all(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.0.write_all(bytes).map_err(CallersWriteFailure::of)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.flush().map_err(CallersWriteFailure::of)
    }
}

/// [`run_in`] to the writers `reports`.
fn run_to_writers(
    search: &Search,
    inputs: Inputs<'_>,
    reports: &mut [(&str, &mut (dyn Write + Send))],
    diagnostics: &mut (dyn Write + Send),
    opening: Opening<'_>,
) -> Result<(), Error> {
    super::packed::check_call(search, inputs)?;
    let formats: Vec<&str> = reports.iter().map(|(outfmt, _)| *outfmt).collect();
    let mut start = CallStart::new(search, inputs, &formats, opening, &mut *diagnostics)?;
    if start.dry_run() {
        return start.take_log().end();
    }
    let mut log = start.take_log();
    let (groups, threads, numbers, queries) = searches(
        search,
        inputs,
        &formats,
        &start,
        &mut log,
        &mut *diagnostics,
        || Ok(()),
    )?;
    // The query records as the call reads them (`check_inputs`).
    let inputs = queries.of(inputs);
    let mut writers: Vec<Option<&mut (dyn Write + Send)>> = reports
        .iter_mut()
        .map(|(_, writer)| Some(&mut **writer))
        .collect();
    // The call's error over its searches: that of its first format that fails alone.
    let calls = call_steps(start.command_ref(), &formats, &numbers, &groups);
    let app = search.program().name();
    CallStart::with_pool(start.enter(), threads, app, || -> Result<(), Error> {
        // The joined archives whose end waits for the searches that `LOSAT_X_PSIARCH=0` runs
        // before the archives' own search: the group after which it comes
        // (`alone::archive_end_group`), and the archives' counted writers and refusals.
        let mut waiting = None;
        // The error of an earlier search that a format of a later one may come before.
        let mut held = None;
        for (ordinal, group) in groups.iter().enumerate() {
            let command = start.command();
            // The warnings of the first search include the reader's and the queries' warnings
            // that the next searches repeat; the command line writes them once. A later search's
            // `-html` posts are its reports' own (`later_html_posts`).
            let mut repeated = Vec::new();
            let mut later_posts = Vec::new();
            // The formats of the other searches, of which the programs that decide them so decide
            // the call's refusals (`ReportOutputs::other_outfmts`).
            let others = other_formats(&formats, group);
            // The archives that share the search of the formats before them, where it makes a
            // PSSM of its subjects: the writer of each counts its bytes, and each fails alone
            // (`alone::joined_archives`).
            let joined = alone::joined_archives(start.command_ref(), &formats, group);
            let mut counted: Vec<(usize, alone::CountingWriter<_>)> = joined
                .iter()
                .map(|&position| {
                    let writer = writers[position].take().expect("one group per format");
                    (position, alone::CountingWriter::new(writer))
                })
                .collect();
            let (result, refused) = {
                let mut sink = if ordinal == 0 {
                    log.sink(&mut *diagnostics, true)
                } else {
                    log.sink(&mut repeated, false)
                };
                let mut archive_sinks = counted.iter_mut();
                let mut outputs = ReportOutputs {
                    other_outfmts: &others,
                    html_posts: (ordinal > 0)
                        .then_some(&mut later_posts as &mut (dyn Write + Send)),
                    formats: group
                        .iter()
                        .map(|&position| match joined.contains(&position) {
                            true => FormatOutput {
                                outfmt: formats[position].as_bytes(),
                                refusal: crate::api::local_blast::FormatRefusal::FailsAlone,
                                sink: OutputSink::Writer(
                                    &mut archive_sinks
                                        .next()
                                        .expect("one counted writer per joined archive")
                                        .1,
                                ),
                            },
                            false => FormatOutput {
                                outfmt: formats[position].as_bytes(),
                                refusal: SpanCalls::refusal(
                                    calls.as_ref(),
                                    position,
                                    crate::api::local_blast::FormatRefusal::FailsCall,
                                ),
                                sink: OutputSink::Writer(
                                    writers[position].take().expect("one group per format"),
                                ),
                            },
                        })
                        .collect(),
                    diagnostics: &mut sink,
                    later_warnings: None,
                    hits: None,
                    observer: None,
                };
                // Each format that the search cannot serve takes its run alone, of a copy of the
                // call's command made for it (`alone::alone_command`; `search_formats_alone`):
                // that of the first format of the first search writes the call's PSSM files.
                let mut command = Some(command);
                let result = outputs.search_formats_alone(&mut |place, outputs| {
                    let command = match place {
                        None => command.take().expect("the call's search runs once"),
                        Some(place) => {
                            alone::alone_command(start.command(), place == 0 && ordinal == 0)
                        }
                    };
                    run_local(command, inputs, outputs, &mut start).map(drop)
                });
                let refused: Vec<Option<(u64, anyhow::Error)>> = group
                    .iter()
                    .zip(outputs.formats.iter_mut())
                    .filter(|(position, _)| joined.contains(position))
                    .map(|(_, format)| format.refusal.take_refusal())
                    .collect();
                (result, refused)
            };
            let posted = later_html_posts(&mut log, &mut *diagnostics, &later_posts);
            SpanCalls::after_step(calls.as_ref(), 2 * ordinal, &mut held, result.map(drop))
                .map_err(|error| log.failed(&error))?;
            posted?;
            if let Some(&(archive, _)) = counted.first() {
                let after = alone::archive_end_group(
                    start.command_ref(),
                    &numbers,
                    &groups,
                    ordinal,
                    archive,
                );
                waiting = Some((after, counted, refused));
            }
            let Some((_, counted, refused)) = waiting.take_if(|(after, ..)| *after == ordinal)
            else {
                continue;
            };
            // The archives' end, where their own search runs: whole, failed on its own (the call's
            // error, after the formats of the searches before it and their posts), or stopped where
            // its own run may differ (`alone::joined_ends`).
            let ends = alone::joined_ends(
                counted
                    .iter()
                    .zip(refused)
                    .map(|((position, writer), refused)| (*position, refused, writer.written())),
            );
            let diverged = match ends {
                Ok(diverged) if !diverged.is_empty() => diverged,
                ends => {
                    let ended = ends.map(drop);
                    SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, ended)
                        .map_err(|error| log.failed(&error))?;
                    continue;
                }
            };
            // The stopped archives' run alone (`alone::rerun_archives`), each written to its
            // writer after the bytes that the shared search wrote there, and its place in the call.
            let (places, archives): (Vec<usize>, Vec<_>) = counted
                .into_iter()
                .filter_map(|(position, writer)| {
                    let &(_, written) = diverged.iter().find(|(at, _)| *at == position)?;
                    let archive = (formats[position].as_bytes(), writer.into_inner(), written);
                    Some((position, archive))
                })
                .unzip();
            let mut repeated = Vec::new();
            let mut later_posts = Vec::new();
            let result = {
                let mut sink = log.sink(&mut repeated, false);
                alone::rerun_archives(
                    start.command(),
                    archives,
                    &mut sink,
                    None,
                    Some(&mut later_posts as &mut (dyn Write + Send)),
                    |command, outputs| {
                        // Each archive fails the call at its place, by which the call orders the
                        // errors of its steps (`call_steps`).
                        for (format, &place) in outputs.formats.iter_mut().zip(&places) {
                            format.refusal = SpanCalls::refusal(
                                calls.as_ref(),
                                place,
                                std::mem::take(&mut format.refusal),
                            );
                        }
                        run_local(command, inputs, outputs, &mut start).map(drop)
                    },
                )
            };
            let posted = later_html_posts(&mut log, &mut *diagnostics, &later_posts);
            SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, result)
                .map_err(|error| log.failed(&error))?;
            posted?;
        }
        held.map_or(Ok(()), |(_, error)| Err(log.failed(&error)))
    })?;
    log.end()
}

/// `posts`, the `-html` posts of the reports of a call's later search (`ReportOutputs::html_posts`),
/// written to the call's diagnostics (`diagnostics`) as the first search's messages are
/// (`RunLog::sink`), after the search and before its error: each report posts what a run of its
/// format alone posts, also where its search is not the call's first (line RG T4a2 fix round 2,
/// review c C3 = review d D5: formats 6 and 0 with `-num_alignments 5 -html`).
fn later_html_posts(
    log: &mut RunLog,
    diagnostics: &mut (dyn Write + Send),
    posts: &[u8],
) -> Result<(), Error> {
    if posts.is_empty() {
        return Ok(());
    }
    let written = log.sink(diagnostics, true).write_all(posts);
    written.map_err(|error| log.failed(&error.into()))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3478-3480
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:255-257
/// Runs the search and writes the report of one `-outfmt` to the file `path`, as the command
/// line's `-out path` does, and the command line's warnings to `diagnostics`. Outfmt 13 and 14
/// come through here: the file is the master file, which names the side files that the search
/// writes next to it (`path_1.json` or `path_1.xml`, ...). The error is the command line's, as in
/// [`run`].
///
/// `path` is the command line's `-out`: its parser checks the name (NCBI's `Illegal value` for a
/// file name of 256 bytes or more, dry run or not), and the search makes the file where the
/// command line makes `-out`, after it has read the subjects (or the taxid or seqid list of `-db`)
/// and before it processes the options: an error before that point leaves no file, an error after
/// it an empty one, and the subjects' warnings come before an error of a file that cannot be made.
/// With an imported strategy the command line makes it earlier, after `-query_loc` and before it
/// reads the `-outfmt` value and the subjects (`strategy::before_inputs`), so an error of those
/// leaves an empty file and comes after an error of a file that cannot be made. A dry run makes no
/// file.
pub fn run_to_file(
    search: &Search,
    inputs: Inputs<'_>,
    outfmt: &str,
    path: &Path,
    diagnostics: &mut (dyn Write + Send),
) -> Result<(), Error> {
    run_to_file_in(search, inputs, outfmt, path, diagnostics, None)
}

/// [`run_to_file`] over `opening`.
pub(super) fn run_to_file_in(
    search: &Search,
    inputs: Inputs<'_>,
    outfmt: &str,
    path: &Path,
    diagnostics: &mut (dyn Write + Send),
    opening: Opening<'_>,
) -> Result<(), Error> {
    // `-` is the command line's standard output, which the library does not write.
    if path.as_os_str() == "-" {
        return Err(Error::Argv(
            "run_to_file writes a file: `run` gives a report to a writer".into(),
        ));
    }
    super::packed::check_call(search, inputs)?;
    let search = &search.writing_to(path);
    let mut start = CallStart::new(search, inputs, &[outfmt], opening, &mut *diagnostics)?;
    // The command line's dry run does not make the `-out` file (line RG item E1b).
    if start.dry_run() {
        return start.take_log().end();
    }
    // A program whose run's messages follow `-logfile` writes the errors of an `-outfmt` value and
    // of an `-out` it cannot make to that file, as its other errors (`RunLog::failed`).
    let mut log = start.take_log();
    let app = search.program().name();
    let mut file = OutFile::new(path, app, outfmt);
    let (_, threads, _, queries) = searches(
        search,
        inputs,
        &[outfmt],
        &start,
        &mut log,
        &mut *diagnostics,
        || file.make(),
    )?;
    // The query records as the call reads them (`check_inputs`).
    let inputs = queries.of(inputs);
    let command = start.command();
    let posts = file.posts();
    CallStart::with_pool(start.enter(), threads, app, || -> Result<(), Error> {
        let mut sink = log.sink(&mut *diagnostics, true);
        let result = {
            // The file's posts, in their place among the run's messages (`PostsFirst`).
            let mut messages = PostsFirst::new(posts, &mut sink);
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: vec![FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Out(&mut file),
                }],
                diagnostics: &mut messages,
                later_warnings: None,
                hits: None,
                observer: None,
            };
            let result = run_local(command, inputs, &mut outputs, &mut start);
            drop(outputs);
            let _ = messages.drain();
            result
        };
        result.map(drop).map_err(|error| sink.failed(&error))
    })?;
    log.end()
}

/// What one search of `run_collect` gathered.
struct Searched {
    /// Per format of the group: the report's bytes.
    writers: Vec<CountingWriter>,
    recorder: RangeRecorder,
    /// The hit list of each search call (`Parts`).
    hits: Vec<Arc<Vec<PairwiseHit>>>,
    /// The `-query_loc` interval.
    query_range: Option<SequenceRange>,
    ordinals: Option<Vec<usize>>,
    /// Of each archive that shared the search (`alone::joined_archives`, in its order), the error
    /// it failed alone with, with its place in the order of the refusals (`alone::joined_ends`).
    refused: Vec<Option<(u64, anyhow::Error)>>,
}

/// One search of `run_collect`, of `command`: the formats at `positions` of `formats`, where the
/// call's other searches write `others` (`ReportOutputs::other_outfmts`); the values of the
/// description table of each subject where `inputs` asks for them (`Inputs::subject_rows`);
/// `html_posts` receives the `-html` posts of a later search's reports
/// (`ReportOutputs::html_posts`, `later_html_posts`).
/// `joined`: the positions of the archives that share the search and fail alone
/// (`alone::joined_archives`); the others fail the call, at their places where `calls` orders its
/// searches' errors (`call_steps`). What the search gathered, with its result, whose error the
/// caller takes (`SpanCalls::after_step`); `Err`, a fault of the output ranges of a search that
/// ended.
fn collect_one(
    command: Commands,
    inputs: Inputs<'_>,
    (formats, positions, others): (&[&str], &[usize], &[&str]),
    start: &mut CallStart<'_>,
    mut sink: RunSink<'_>,
    html_posts: Option<&mut Vec<u8>>,
    (joined, calls): (&[usize], Option<&SpanCalls>),
) -> Result<(Searched, anyhow::Result<()>), Error> {
    let query_range = query_range_of(&command);
    let ordinals = searched_queries(query_range, inputs);
    let mut writers: Vec<CountingWriter> =
        positions.iter().map(|_| CountingWriter::new()).collect();
    let mut recorder = RangeRecorder::new(
        writers.iter().map(|w| w.position.clone()).collect(),
        inputs.subject_rows,
    );
    let mut collected: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
    // The first search of the call (no later search's `-html` posts), whose first format's run
    // alone writes the call's PSSM files (`alone::alone_command`).
    let first_search = html_posts.is_none();
    let result = {
        let mut on_hits = |hits| collected.push(hits);
        let mut outputs = ReportOutputs {
            other_outfmts: others,
            formats: positions
                .iter()
                .zip(writers.iter_mut())
                .map(|(&position, writer)| FormatOutput {
                    outfmt: formats[position].as_bytes(),
                    refusal: match joined.contains(&position) {
                        true => crate::api::local_blast::FormatRefusal::FailsAlone,
                        false => SpanCalls::refusal(
                            calls,
                            position,
                            crate::api::local_blast::FormatRefusal::FailsCall,
                        ),
                    },
                    sink: OutputSink::Writer(writer),
                })
                .collect(),
            diagnostics: &mut sink,
            later_warnings: None,
            html_posts: html_posts.map(|posts| posts as &mut (dyn Write + Send)),
            hits: Some(&mut on_hits),
            observer: Some(&mut recorder),
        };
        // Each format that the search cannot serve takes its run alone, of a copy of the call's
        // command made for it (`alone::alone_command`; `search_formats_alone`): that of the first
        // format of the first search writes the call's PSSM files.
        let mut command = Some(command);
        let result = outputs.search_formats_alone(&mut |place, outputs| {
            let command = match place {
                None => command.take().expect("the call's search runs once"),
                Some(place) => alone::alone_command(start.command(), place == 0 && first_search),
            };
            run_local(command, inputs, outputs, &mut *start).map(drop)
        });
        let refused: Vec<Option<(u64, anyhow::Error)>> = positions
            .iter()
            .zip(outputs.formats.iter_mut())
            .filter(|(position, _)| joined.contains(position))
            .map(|(_, format)| format.refusal.take_refusal())
            .collect();
        (result, refused)
    };
    let (result, refused) = result;
    if result.is_ok() {
        if let Some((hsp, _)) = recorder.open.iter().flatten().next() {
            recorder.fault(format!("HSP {hsp} started but did not end"));
        }
        if let Some(fault) = recorder.fault.take() {
            return Err(Error::Search(
                format!("internal error in the output ranges: {fault}").into(),
            ));
        }
    }
    let searched = Searched {
        writers,
        recorder,
        hits: collected,
        query_range,
        ordinals,
        refused,
    };
    Ok((searched, result.map(drop)))
}

/// The index in the inputs of the engine's query `q_idx` (`searched_queries`).
pub(super) fn query_ordinal(ordinals: Option<&[usize]>, q_idx: usize) -> usize {
    ordinals
        .and_then(|ordinals| ordinals.get(q_idx).copied())
        .unwrap_or(q_idx)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1071-1077
// The `-outfmt` columns print a frame for every row (1 for an untranslated row of BLASTP and
// BLASTN, the row's strand for BLASTN's subject, 0 for the protein row of BLASTX and TBLASTN); a
// translation frame exists where the program translates, the rest is the strand.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:880-887
// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40
// `shown_id` and `subject_tabular_id` are the first two columns of the default report, whose
// bytes `Id` keeps (`api::id`).
/// The id of a record, read once: many HSPs show it.
fn shared_id(ids: &mut [Option<Id>], index: usize, read: impl FnOnce() -> Vec<u8>) -> Id {
    ids[index].get_or_insert_with(|| Id::new(&read())).clone()
}

/// A row of a hit that its record takes, without the room that the row's builder left.
fn taken_row(row: Option<String>) -> Option<String> {
    row.map(|mut row| {
        row.shrink_to_fit();
        row
    })
}

/// What the records of a search's hit lists share (`records`): the ids, each read once, and how many
/// records each query has so far in the round of the list.
pub(super) struct SharedRecords {
    query_ids: Vec<Option<Id>>,
    subject_ids: Vec<Option<Id>>,
    ranks: std::collections::HashMap<usize, usize>,
}

impl SharedRecords {
    /// Those of a search of `inputs`, before its first list.
    pub(super) fn new(inputs: Inputs<'_>) -> Self {
        Self {
            query_ids: vec![None; inputs.query.len()],
            subject_ids: vec![None; inputs.subject.len()],
            ranks: std::collections::HashMap::new(),
        }
    }
}

/// The HSP records of the final hit list of a search of `inputs`, which take the hits' aligned
/// rows: a copy would hold the two rows of each HSP twice, for long alignments most of the list's
/// memory. `qlen` is the record's length
/// or the length of the `-query_loc` interval as given; `slen` is the record's, or the database
/// sequence's (`database_subjects`, which the hit list's subject numbers index), or, where the
/// reports write the subject with another sequence's record (`found_subjects`: a query that the
/// scope finds for the subject), that record's, with its id, as the tables write them.
///
/// `query_base` is the searched query that the hit list numbers 0: a round of psiblast searches
/// one query (`parts::Parts`), a search without rounds numbers the searched queries (0).
/// `subject_base` is the `-subject` record that it numbers 0: deltablast's round 1 has a hit list
/// for each record, and the ranks of a query go on over the lists of a round, which come in the
/// order of the records (0 in every other search, whose lists each start the ranks again).
/// `shared`: what the lists of the search share.
/// `occurrences`: PHI-BLAST's result of each HSP by its index (`FormatObserver::phi_occurrences`),
/// whose query is the record's (the query that NCBI's reports name, `PhiOccurrence::query`, with
/// its `query_length`) and whose pattern occurrence is its `occurrence`; `None` in every other search.
#[allow(clippy::too_many_arguments)]
pub(super) fn records(
    program: Program,
    inputs: Inputs<'_>,
    hits: Vec<PairwiseHit>,
    query_range: Option<SequenceRange>,
    ordinals: Option<&[usize]>,
    (database_subjects, found_subjects): (Option<&[ReportedSubject]>, Option<&[FoundSubject]>),
    (query_base, subject_base, occurrences): (usize, usize, Option<&[PhiOccurrence]>),
    shared: &mut SharedRecords,
) -> Vec<HspRecord> {
    let query_protein = is_protein(program, Role::Query);
    let subject_protein = is_protein(program, Role::Subject);
    let translated_query = matches!(
        program,
        Program::Blastx | Program::Tblastx | Program::Rpstblastn
    );
    let translated_subject = matches!(program, Program::Tblastn | Program::Tblastx);
    let SharedRecords {
        query_ids,
        subject_ids,
        ranks,
    } = shared;
    if subject_base == 0 {
        ranks.clear();
    }
    let mut records: Vec<HspRecord> = hits
        .into_iter()
        .enumerate()
        .map(|(index, record)| {
            let hit = &record.hit;
            let occurrence = occurrences.and_then(|occurrences| occurrences.get(index));
            // A PHI-BLAST HSP is the record of the query whose result reports it; the lookups of
            // the search's own tables (`found_subjects`) keep the hit list's query.
            let reported = occurrence.map_or(hit.q_idx, |occurrence| occurrence.query);
            let q_idx = query_ordinal(ordinals, query_base + reported as usize);
            let s_idx = hit.s_idx as usize;
            let length = |role: Role, index: usize| inputs.length(role, index).unwrap_or(0);
            let rank = ranks.entry(q_idx).or_default();
            let this_rank = *rank;
            *rank += 1;
            // A database's sequences are the hit list's (`FormatObserver::database_subjects`).
            let record_index = subject_base + s_idx;
            let (subject_index, subject_id, subject_length) = match database_subjects {
                Some(subjects) => {
                    let subject = &subjects[s_idx];
                    (subject.oid as usize, subject.id.clone(), subject.length)
                }
                None => (
                    record_index,
                    shared_id(subject_ids, record_index, || {
                        report_id(
                            &inputs.subject[record_index],
                            Role::Subject,
                            subject_protein,
                        )
                    }),
                    length(Role::Subject, record_index),
                ),
            };
            let (subject_id, subject_length) = match found_subjects
                .and_then(|found| FoundSubject::of(found, hit.q_idx, hit.s_idx))
            {
                Some(found) => (found.id.clone(), found.length),
                None => (subject_id, subject_length),
            };
            // The counts of the table (`-outfmt 6`): a Smith-Waterman alignment's end gaps in the
            // query's row are left out; `mismatch` stays.
            let counts = record.query_range_lengths(0);
            // The RPS programs' hits may keep the identities of the searched letters, which are
            // fewer where the query is masked (rpsblast's in the searches that do not count them
            // again, `searched_apart_by`), and have the positives of outfmt 0: the record
            // counts both on the rows, as the tables do, whose positives are the identities. The
            // query's row shows its masked letters in lower case; the tables count them as the
            // letters they are.
            let on_rows = match program {
                Program::Rpsblast | Program::Rpstblastn => record
                    .query_seq
                    .as_ref()
                    .zip(record.subject_seq.as_ref())
                    .map(|(query, subject)| {
                        crate::report::tabular::row_counts(
                            query.to_ascii_uppercase().as_bytes(),
                            subject.as_bytes(),
                            hit.gap_info.as_deref().unwrap_or_default(),
                            crate::report::tabular::RPS_FORMATTER_MATRIX,
                        )
                    }),
                Program::Blastn
                | Program::Blastp
                | Program::Blastx
                | Program::Tblastn
                | Program::Tblastx
                | Program::Psiblast
                | Program::Deltablast => None,
            };
            // BLASTN's hits have no positives: its reports show the identities.
            let (num_ident, num_positives) =
                on_rows.unwrap_or((hit.num_ident, record.positives.unwrap_or(hit.num_ident)));
            HspRecord {
                index,
                q_idx,
                s_idx: subject_index,
                rank: this_rank,
                round: 1,
                occurrence: occurrence.map(|occurrence| occurrence.number),
                query_id: shared_id(query_ids, q_idx, || inputs.query_report_id(q_idx)),
                subject_id,
                raw_score: hit.raw_score,
                bit_score: hit.bit_score,
                e_value: hit.e_value,
                q_start: hit.q_start,
                q_end: hit.q_end,
                s_start: hit.s_start,
                s_end: hit.s_end,
                query_strand: strand(query_protein, hit.q_start, hit.q_end),
                subject_strand: strand(subject_protein, hit.s_start, hit.s_end),
                query_frame: record
                    .query_frame
                    .filter(|_| translated_query)
                    .map(i32::from),
                subject_frame: record
                    .subject_frame
                    .filter(|_| translated_subject)
                    .map(i32::from),
                query_length: match (occurrence, query_range) {
                    (Some(occurrence), _) => occurrence.query_length,
                    (None, Some(range)) => range.length(),
                    (None, None) => length(Role::Query, q_idx),
                },
                subject_length,
                length: counts.length,
                num_ident,
                num_positives,
                mismatch: match on_rows {
                    Some((ident, _)) => counts.length as i64 - (ident + counts.gaps) as i64,
                    None => hit.mismatch,
                },
                gap_open: counts.gap_opens,
                gaps: counts.gaps,
                sum_n: record.sum_n.map(SumN::value),
                comp_adjust_method: record.comp_adjust_method,
                query_aligned: taken_row(record.query_seq),
                subject_aligned: taken_row(record.subject_seq),
            }
        })
        .collect();
    // Collected in the hit list's own buffer, whose items are larger: a caller that keeps the
    // records would hold that room too.
    records.shrink_to_fit();
    records
}

/// Runs the search and gathers the report of each requested `-outfmt` value, the HSP records,
/// the statistics and the search messages of each query and the diagnostics.
///
/// Each report is what the command line writes to `-out` for that `-outfmt` alone: the formats
/// are grouped by hit list size and by the cut of the hit lists (`call_groups`), one search per
/// group, so a run with `-num_descriptions` or `-num_alignments`, and psiblast's or deltablast's
/// outfmt 5 or 11 with other formats, may search twice. deltablast's outfmt 11 is always a search
/// of its own. The outfmt 11 and 18 of rpsblast and rpstblastn are a search of their own; of
/// rpsblast's other formats, those that count the identities again (0 to 7 without a field list, 13
/// to 16) and those that do not (field lists, 8, 9, 10, 12, 20) are one search each. The HSP
/// records, the statistics and the search messages are those of the first search (that of the first
/// format above 4 where `-num_descriptions` or `-num_alignments` is given and the call has one,
/// else the first requested format's), with their rows and sections in the reports of that search;
/// the reports of another search give them no span. A search whose outfmt 5 and formats of one
/// query batch's scope read a later batch's repeat of an earlier query apart
/// (`ReportOutputs::search_spans_apart`) gives the records of the latter formats, whose rows they
/// mark, with the statistics and the messages of that search. The diagnostics are the first
/// search's: the command line's standard error for its first format (the first format above 4 where
/// `-num_descriptions` or `-num_alignments` is given and the call has one, the first requested
/// format otherwise), which holds the warnings the command line writes once for the run; then the
/// posts of the `-html` reports of the later searches (their reads of NCBI's formatter registries),
/// which only their search writes. Each `-html` report posts what the command line's run of its
/// format alone posts.
///
/// Any failure fails the call with the command line's message of one format alone: that of the
/// first format, in the call's order, that fails alone (`call_steps`). One limit: some errors of
/// a format's own document (such as outfmt 5's at the first query's title, where its XML cannot
/// hold it) end the search at once. A format that the search takes before the one that failed so,
/// and that it was writing without an error, is not searched again, so an error that it would
/// alone meet only later (in a later query batch, for example) does not come before that format's
/// (`PD-LOSAT-DATABASE-SEARCH #2285`). In rare cases a format of a call of several is written, and
/// fails no call, where its command line stops, or with other bytes than its command line's
/// (`PD-LOSAT-NCBI-DEFECTS #2285`, "What stays"): run that format alone on the command line to be
/// sure. A `-outfmt` value that the command line rejects, and a call without formats, fail before
/// any search (`Error::Argv`). [`run_collect_written`] gives, with the error, what the call wrote
/// before it.
pub fn run_collect(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) -> Result<Outcome, Error> {
    run_collect_written(search, inputs, formats).map_err(|failed| failed.error)
}

/// A call that failed, and what it wrote before its error: what the writers of [`run`] hold when
/// it returns the error. The command line writes the same, as its run of one `-outfmt` without
/// `-out` writes the report to its standard output, and then writes the error to its standard
/// error, after the diagnostics. Of [`run_batches_written`](super::run_batches_written), an error
/// of the query batch size from the environment (`BATCH_SIZE`; blastn's `CHUNK_SIZE`)
/// comes without the run's warnings that `run` writes before it.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Failed {
    /// The call's error.
    pub error: Error,
    /// One per requested format, in the requested order: the `-outfmt` value and the bytes that
    /// the call wrote to its report before the error, without spans and headings (no HSP record
    /// comes with a failure). A format whose search did not start has no bytes, and psiblast's
    /// archive (outfmt 11) that shared another format's search and left it between rounds to end in
    /// a search of its own has the first bytes of its report where the error came before that
    /// search, also an error that comes after the other reports (an ASCII PSSM file that cannot be
    /// written).
    /// [`run_batches_written`](super::run_batches_written) gives no report: the batches write
    /// none.
    pub reports: Vec<Report>,
    /// What the call wrote to its standard error before the error, as `Outcome::diagnostics`;
    /// the error's own text is not in it.
    pub diagnostics: Vec<u8>,
    /// The search messages of the queries that the call's first search had given before the error,
    /// as `Outcome::query_messages`: none where that search did not come to its queries' results,
    /// and none of [`run_batches_written`](super::run_batches_written), which fails before a
    /// search.
    pub query_messages: Vec<QueryMessage>,
}

impl From<Failed> for Error {
    fn from(failed: Failed) -> Self {
        failed.error
    }
}

/// The error's text: a `Failed` reads as its error.
impl std::fmt::Display for Failed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.error, f)
    }
}

/// Transparent over its error (its source is the error's), so that `?` takes a `Failed` into a
/// `Box<dyn std::error::Error>`; the written bytes stay in the fields.
impl std::error::Error for Failed {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        std::error::Error::source(&self.error)
    }
}

/// [`run_collect`], whose failure ([`Failed`]) holds what the call wrote before its error: its
/// diagnostics and the bytes of each report, those of `run`'s writers for the same call.
pub fn run_collect_written(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) -> Result<Outcome, Failed> {
    run_collect_written_in(search, inputs, formats, None)
}

/// [`run_collect_written`] over `opening`.
pub(super) fn run_collect_written_in(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
    opening: Opening<'_>,
) -> Result<Outcome, Failed> {
    let mut diagnostics = Vec::new();
    let mut groups = Vec::new();
    let mut searched = Vec::new();
    collect(
        search,
        inputs,
        formats,
        (&mut diagnostics, &mut groups, &mut searched),
        opening,
    )
    .map_err(|error| {
        let mut reports: Vec<Report> = formats
            .iter()
            .map(|outfmt| Report {
                outfmt: outfmt.to_string(),
                bytes: Vec::new(),
                spans: Vec::new(),
                subject_headings: Vec::new(),
            })
            .collect();
        let query_messages = searched.first_mut().map_or_else(Vec::new, |first| {
            let ordinals = first.ordinals.as_deref();
            first.recorder.parts.take_messages(ordinals)
        });
        for (group, done) in groups.iter().zip(searched) {
            for (&position, writer) in group.iter().zip(done.writers) {
                reports[position].bytes = writer.bytes;
            }
        }
        Failed {
            error,
            reports,
            diagnostics,
            query_messages,
        }
    })
}

/// `run_collect` over `opening`, writing to `diagnostics`, `groups` (the call's searches,
/// `call_groups`) and `searched` (what each search that started gathered, its writers too) as it
/// goes, which hold what the call wrote where it fails (`run_collect_written`).
fn collect(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
    (diagnostics, groups, searched): (&mut Vec<u8>, &mut Vec<Vec<usize>>, &mut Vec<Searched>),
    opening: Opening<'_>,
) -> Result<Outcome, Error> {
    super::packed::check_call(search, inputs)?;
    let mut start = CallStart::new(search, inputs, formats, opening, &mut *diagnostics)?;
    if start.dry_run() {
        start.take_log().end()?;
        return Ok(Outcome {
            reports: formats
                .iter()
                .map(|outfmt| Report {
                    outfmt: outfmt.to_string(),
                    bytes: Vec::new(),
                    spans: Vec::new(),
                    subject_headings: Vec::new(),
                })
                .collect(),
            hsps: Vec::new(),
            query_stats: vec![None; inputs.query_count()],
            rounds: vec![
                QueryRounds {
                    stats: vec![None],
                    converged: false,
                };
                inputs.query_count()
            ],
            query_messages: Vec::new(),
            diagnostics: std::mem::take(diagnostics),
            subject_rows: Vec::new(),
        });
    }
    let mut log = start.take_log();
    let (found, threads, numbers, queries) = searches(
        search,
        inputs,
        formats,
        &start,
        &mut log,
        &mut *diagnostics,
        || Ok(()),
    )?;
    *groups = found;
    let groups: &[Vec<usize>] = groups;
    // The query records as the call reads them (`check_inputs`).
    let inputs = queries.of(inputs);
    // The call's error over its searches: that of its first format that fails alone.
    let calls = call_steps(start.command_ref(), formats, &numbers, groups);
    // The searches of one call share one thread pool (`CallStart::with_pool`), as the command
    // line's one search has one.
    let app = search.program().name();
    CallStart::with_pool(start.enter(), threads, app, || -> Result<(), Error> {
        // The joined archives whose end waits for the searches that `LOSAT_X_PSIARCH=0` runs
        // before the archives' own search: the group after which it comes
        // (`alone::archive_end_group`), the group whose search collected them, and their ends.
        let mut waiting = None;
        // The error of an earlier search that a format of a later one may come before.
        let mut held = None;
        // The slot in `groups[at]` of the format at `position`.
        let slot = |at: usize, position: usize| {
            groups[at]
                .iter()
                .position(|&member| member == position)
                .expect("the archive is in its group")
        };
        for (ordinal, group) in groups.iter().enumerate() {
            // The warnings of the first search include the reader's and the queries' warnings
            // that the next searches repeat; the command line writes them once (the next
            // searches' do not go to the `-logfile` file either; a failure does, as in `run`).
            let mut repeated = Vec::new();
            let mut later_posts = Vec::new();
            let joined = alone::joined_archives(start.command_ref(), formats, group);
            let collected = {
                let sink = if ordinal == 0 {
                    log.sink(&mut *diagnostics, true)
                } else {
                    log.sink(&mut repeated, false)
                };
                // A later search's `-html` posts are its reports' own (`later_html_posts`).
                let posts = (ordinal > 0).then_some(&mut later_posts);
                let others = other_formats(formats, group);
                // The records are the first search's: only it makes the subjects' rows.
                let inputs = Inputs {
                    subject_rows: inputs.subject_rows && ordinal == 0,
                    ..inputs
                };
                collect_one(
                    start.command(),
                    inputs,
                    (formats, group, &others),
                    &mut start,
                    sink,
                    posts,
                    (&joined, calls.as_ref()),
                )
            };
            let posted = later_html_posts(&mut log, &mut *diagnostics, &later_posts);
            // What the search wrote stays in `searched`, also where it failed
            // (`run_collect_written`).
            let (mut collected, result) = collected?;
            // The records are the first search's: nothing reads a later one's hit lists.
            if ordinal > 0 {
                collected.hits = Vec::new();
            }
            searched.push(collected);
            let collected = searched.last_mut().expect("the search was pushed");
            SpanCalls::after_step(calls.as_ref(), 2 * ordinal, &mut held, result)
                .map_err(|error| log.failed(&error))?;
            posted?;
            if let Some(&archive) = joined.first() {
                let ends: Vec<(usize, Option<(u64, anyhow::Error)>, u64)> = joined
                    .iter()
                    .zip(std::mem::take(&mut collected.refused))
                    .map(|(&position, refused)| {
                        let written = collected.writers[slot(ordinal, position)].bytes.len() as u64;
                        (position, refused, written)
                    })
                    .collect();
                let after = alone::archive_end_group(
                    start.command_ref(),
                    &numbers,
                    groups,
                    ordinal,
                    archive,
                );
                waiting = Some((after, ordinal, ends));
            }
            let Some((_, at, ends)) = waiting.take_if(|(after, ..)| *after == ordinal) else {
                continue;
            };
            // The joined archives' end, where their own search runs: whole, failed on its own (the
            // call's error), or stopped where its own run may differ (`alone::joined_ends`): those
            // archives are collected in one search of them alone, of the command of their rerun
            // (`alone::rerun_command`), and the bytes of each after those that the shared search
            // wrote are written after its partial bytes (`alone::SkippingWriter`).
            let diverged = match alone::joined_ends(ends) {
                Ok(diverged) if !diverged.is_empty() => diverged,
                ends => {
                    let ended = ends.map(drop);
                    SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, ended)
                        .map_err(|error| log.failed(&error))?;
                    continue;
                }
            };
            let archives: Vec<usize> = diverged.iter().map(|(position, _)| *position).collect();
            let mut repeated = Vec::new();
            let mut later_posts = Vec::new();
            let own = {
                let sink = log.sink(&mut repeated, false);
                collect_one(
                    alone::rerun_command(start.command()),
                    Inputs {
                        subject_rows: false,
                        ..inputs
                    },
                    (formats, &archives, &[]),
                    &mut start,
                    sink,
                    Some(&mut later_posts),
                    (&[], calls.as_ref()),
                )
            };
            let posted = later_html_posts(&mut log, &mut *diagnostics, &later_posts);
            let (own, result) = own?;
            // The archives' own bytes after those of the shared search, also those written before
            // the archives' own search failed, as `run` writes them (`run_collect_written`). A
            // writer into memory does not fail.
            for ((position, written), rest) in diverged.into_iter().zip(own.writers) {
                let partial = &mut searched[at].writers[slot(at, position)];
                alone::SkippingWriter::new(partial, written)
                    .write_all(&rest.bytes)
                    .map_err(|error| log.failed(&error.into()))?;
            }
            SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, result)
                .map_err(|error| log.failed(&error))?;
            posted?;
        }
        held.map_or(Ok(()), |(_, error)| Err(log.failed(&error)))
    })?;
    // The end of the run's posts to the file of `-logfile` before the records take the search's
    // parts and the reports the writers' bytes, which its error keeps (`run_collect_written`).
    log.end()?;
    // The records, statistics, rounds and messages of the first search.
    let (finished, subject_rows) = match searched.first_mut() {
        Some(first) => std::mem::replace(&mut first.recorder.parts, Parts::new(false))
            .finish_with_rows(
                search.program(),
                inputs,
                std::mem::take(&mut first.hits),
                first.query_range,
                first.ordinals.as_deref(),
                0,
            )
            .map_err(|fault| {
                Error::Search(format!("internal error in the search's parts: {fault}").into())
            })?,
        None => Parts::new(false)
            .finish_with_rows(search.program(), inputs, Vec::new(), None, None, 0)
            .expect("no hit list"),
    };
    let hsps = finished.hsps;
    let mut reports: Vec<Option<Report>> = (0..formats.len()).map(|_| None).collect();
    for (ordinal, (group, done)) in groups.iter().zip(searched.iter_mut()).enumerate() {
        for (slot, (&position, writer)) in group.iter().zip(done.writers.drain(..)).enumerate() {
            // The places of the records' HSPs: those of the records' search, by part and HSP.
            let places = |recorded: &mut Vec<Vec<Vec<Option<Range<usize>>>>>| {
                let mut places = Vec::with_capacity(hsps.len());
                if ordinal == 0 {
                    for &(part, length) in &finished.lengths {
                        places.extend(RangeRecorder::places(recorded, part, slot, length));
                    }
                }
                places.resize(hsps.len(), None);
                places
            };
            reports[position] = Some(Report {
                outfmt: formats[position].to_string(),
                bytes: writer.bytes,
                spans: places(&mut done.recorder.spans),
                subject_headings: places(&mut done.recorder.headings),
            });
        }
    }
    Ok(Outcome {
        reports: reports
            .into_iter()
            .map(|report| report.expect("every requested format belongs to one group"))
            .collect(),
        hsps,
        query_stats: finished.query_stats,
        rounds: finished.rounds,
        query_messages: finished.query_messages,
        diagnostics: std::mem::take(diagnostics),
        subject_rows,
    })
}

#[cfg(test)]
#[path = "run_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "delta_records_tests.rs"]
mod delta_records_tests;

#[cfg(test)]
#[path = "deltablast_tests.rs"]
mod deltablast_tests;

// The room for a call's files before its threads start (`with_run_pool`), on Linux.
#[cfg(all(test, target_os = "linux", feature = "parallel"))]
#[path = "run_files_tests.rs"]
mod files_tests;
