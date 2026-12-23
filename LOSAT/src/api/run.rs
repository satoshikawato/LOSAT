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

use super::archive_rerun::{self, ArchiveEnd};
use super::error::Error;
use super::id::Id;
use super::input::{check_archive_inputs, check_subject_id_families, is_protein, Inputs, Role};
use super::local_blast::{
    run_local_blastn, run_local_blastp, run_local_blastx, run_local_database_blastn,
    run_local_database_blastp, run_local_database_blastx, run_local_database_tblastn,
    run_local_database_tblastx, run_local_tblastn, run_local_tblastx, with_run_pool,
    FormatObserver, FormatOutput, FoundSubject, HspIndex, OutFile, OutputSink, PostsFirst,
    ReportOutputs, ReportedSubject, SpanCalls,
};
use super::parts::Parts;
use super::program::Program;
use super::search::Search;
use super::start::{CallStart, RunLog, RunSink};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::{
    parse_optional_range, record_interval, RangeRole, RecordInterval, SequenceRange,
};
use crate::cli::Commands;
use crate::report::archive::options::RequestKind;
use crate::report::blast_xml::XmlStats;
use crate::report::pairwise::SumN;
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
    /// subject); every HSP of the subject in that query has the same range. `None` for the
    /// formats without headings.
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
    /// index in every report (`Report::spans`). With psiblast's rounds the hit lists of the
    /// rounds of each query follow one another, as the reports write them.
    pub index: usize,
    /// 0-based index of the query record in the inputs (records without residues count; with
    /// `-query_loc`, a query record that NCBI skips because its interval starts past its end
    /// keeps its place).
    pub q_idx: usize,
    /// 0-based index of the subject record in the inputs; for a database
    /// (`Inputs::database`), the sequence's OID (the `n` of `gnl|BL_ORD_ID|n`).
    pub s_idx: usize,
    /// 0-based position of the HSP among the HSPs of its query in its round (`round`).
    pub rank: usize,
    /// psiblast's round that found the HSP (1-based, NCBI's `Results from round N` and outfmt 7's
    /// `# Iteration: N`); 1 in a search without rounds. The HSPs of each round of a query follow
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
    /// The subject's id (`saccver`), by the same rules; for a database, the `saccver` of the
    /// sequence. Where NCBI writes no `saccver` for the subject (its lookup fails: a title whose
    /// encoding it cannot tell, or `-parse_deflines` ids that LOSAT refuses), the id by the
    /// query's rules; for a database sequence, the first word of its title. Cloning is cheap; it
    /// does not copy the bytes.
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
    /// which has no scoring matrix.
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
    /// The aligned query row, `-` for gaps, where the search renders it.
    pub query_aligned: Option<String>,
    /// The aligned subject row, `-` for gaps, where the search renders it.
    pub subject_aligned: Option<String>,
}

impl HspRecord {
    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:437-442
    /// The percentage of identical columns (`pident`), not rounded.
    pub fn percent_identity(&self) -> f64 {
        crate::report::outfmt6::percent_identity_ncbi(self.num_ident, self.length)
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
/// outfmt 5 may show others.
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
/// The rounds of one query of a search: psiblast's rounds (`-num_iterations` other than 1),
/// one round for the other searches.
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

/// What `run_collect` gathers from a search.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Outcome {
    /// One report per requested format, in the requested order.
    pub reports: Vec<Report>,
    /// The HSPs of the final hit list. Their places in the reports are in `Report::spans`.
    pub hsps: Vec<HspRecord>,
    /// One entry per query record of the inputs, in their order (`HspRecord::q_idx`). `None` for
    /// a query that has no statistics: no valid context (no residues, all `N` or all `X`), or
    /// not searched (its `-query_loc` interval starts past its end, or NCBI searches no query of
    /// its batch). With psiblast's rounds, round 1's (`rounds`). The statistics are those of the
    /// search that `hsps` come from (`QueryStats`).
    pub query_stats: Vec<Option<QueryStats>>,
    /// One entry per query record of the inputs, in their order: the statistics of each of its
    /// rounds and whether they converged.
    pub rounds: Vec<QueryRounds>,
    /// What the command line writes to its standard error for the search: the warnings of the
    /// reader and of the search, each once. Empty for a search without warnings.
    pub diagnostics: Vec<u8>,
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
/// the search's results (`Parts`: with psiblast's rounds, each round's call numbers its HSPs
/// from 0).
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
    fn new(positions: Vec<Arc<AtomicUsize>>) -> Self {
        let reports = positions.len();
        Self {
            positions,
            open: vec![None; reports],
            spans: vec![vec![Vec::new(); reports]],
            headings: vec![vec![Vec::new(); reports]],
            heading_start: vec![None; reports],
            heading: vec![None; reports],
            parts: Parts::new(),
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

    fn subject_end(&mut self, format: usize, _first_hsp: HspIndex) {
        if let Some(start) = self.heading_start[format].take() {
            self.heading[format] = Some(start..self.position(format));
        }
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.parts.query_stats(q_idx, stats);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>) {
        self.parts.database_subjects(subjects);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.parts.found_subjects(subjects);
    }

    fn round_begin(&mut self, query: usize, round: u32) {
        self.parts.round_begin(query, round);
        // A round's report starts its subjects' headings again.
        self.heading_start.fill(None);
        self.heading.fill(None);
        let reports = self.positions.len();
        self.spans
            .resize(self.parts.current() + 1, vec![Vec::new(); reports]);
        self.headings
            .resize(self.parts.current() + 1, vec![Vec::new(); reports]);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.parts.rounds_converged(query);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.parts.pssm_query(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<u32>) {
        self.parts.phi_occurrences(occurrences);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-155
/// The index in the inputs of each query that the engine searches: NCBI's batch reader skips a
/// query whose `-query_loc` interval starts more than one letter past its end
/// (`seq_range::cut_queries`), so the engine's `q_idx` counts the searched queries, and the
/// records give the index in the inputs. `None` without `-query_loc` (every query is searched).
pub(super) fn searched_queries(
    range: Option<SequenceRange>,
    records: &[FastaRecord],
) -> Option<Vec<usize>> {
    let range = range?;
    Some(
        records
            .iter()
            .enumerate()
            .filter(|(_, record)| {
                record_interval(&range, record.seq().len()) != RecordInterval::PastEnd
            })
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
        Commands::Deltablast(_) | Commands::Makedb(_) | Commands::Rpsbproc(_) => None,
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
        Commands::Deltablast(_) | Commands::Makedb(_) | Commands::Rpsbproc(_) => 1,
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
        Commands::Deltablast(_) | Commands::Makedb(_) | Commands::Rpsbproc(_) => [None; 3],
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
        Commands::Deltablast(_) | Commands::Makedb(_) | Commands::Rpsbproc(_) => None,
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

/// The cuts by which the output formats `numbers` (in the order of the call's searches) are
/// searched with others (`BlastpApp::search_cuts`: psiblast's and rpsblast's lists; the other
/// programs' are not cut), the archive's join decided by the options of `command`
/// (`BlastpArgs::archive_joins`; options that do not convert keep the archive's own search, which
/// then fails as the formats' searches do). Also the Web adapter's (`web_adapter`): the one
/// grouping of the library and the Web.
pub(crate) fn search_cuts(
    command: &Commands,
    numbers: &[i32],
) -> Vec<crate::algorithm::blastp::args::ListCut> {
    cuts_of(command, numbers, true)
}

/// `search_cuts`, where the archive may join (`may_join`, decided by the options) or keeps its own
/// search (the cuts of `LOSAT_X_PSIARCH=0`).
fn cuts_of(
    command: &Commands,
    numbers: &[i32],
    may_join: bool,
) -> Vec<crate::algorithm::blastp::args::ListCut> {
    use crate::algorithm::blastp::args::{BlastpApp, ListCut};
    match command {
        Commands::Psiblast(args) => BlastpApp::Psiblast.search_cuts(numbers, || {
            may_join
                && args
                    .clone()
                    .into_blastp_args()
                    .is_ok_and(|args| args.archive_joins())
        }),
        Commands::Rpsblast(_) => BlastpApp::Rpsblast.search_cuts(numbers, || false),
        _ => vec![ListCut::Uncut; numbers.len()],
    }
}

/// The searches of a run: the requested output formats grouped by hit list size and by the cut
/// of the hit lists, each group a list of positions in `numbers`. One group is one search
/// (`run_local` call), and every format of it is written from that search, as the command line
/// writes it alone: the command line's search depends on the hit list size, which
/// `-num_descriptions` and `-num_alignments` (without `-max_target_seqs`) can make differ
/// between the pairwise formats (0 to 4) and the tabular ones, and on how the format's
/// formatter cuts the hit lists (`search_cuts`): psiblast's XML, XML2 and JSON cut each round's
/// results before its PSSM (so its rounds can differ from the other formats'), and psiblast's and
/// rpsblast's archive and organism report keep the uncut lists; an archive after a format that
/// cuts a copy of the lists after the round's PSSM shares that format's search, which keeps the
/// uncut lists for it, where the options allow it (LOSAT_X_PSIARCH, `BlastpArgs::archive_joins`).
/// Each format's hit list size is the one that its run alone takes (`report_counts_of`): an
/// imported strategy's `HitlistSize` above 500 stays that of the formats up to 4 without the count
/// options, where `-max_target_seqs` sets the others' (WUX-3 W1 review A Low-3). Without the
/// count options and such a strategy the sizes are equal, and
/// formats of one cut are one group in the requested order (the first group's first format is the
/// first requested one). With the count options the tabular groups go first because the warnings
/// that the formats share belong to the first search's diagnostics, and the command line writes the
/// tabular formats' (`ReportCounts::warnings`).
///
/// LOSAT Web ABI v2 groups its searches by hit list size the same way (`web/adapter/src/run.rs`
/// `search_groups`, which takes psiblast's cuts per hit list size from `psiblast_search_cuts`;
/// it runs no rpsblast).
pub(crate) fn search_groups(command: &Commands, numbers: &[i32]) -> Vec<Vec<usize>> {
    grouped(command, numbers, true)
}

/// `search_groups`, where the archive may join a search (`may_join`, decided by the options) or
/// keeps its own (the searches of `LOSAT_X_PSIARCH=0`, in their order).
fn grouped(command: &Commands, numbers: &[i32], may_join: bool) -> Vec<Vec<usize>> {
    let [_, descriptions, alignments] = count_options(command);
    let counted = descriptions.is_some() || alignments.is_some();
    let mut ordered: Vec<usize> = (0..numbers.len()).collect();
    if counted {
        ordered.sort_by_key(|&position| numbers[position] <= 4);
    }
    // The cuts of the formats in that order: a format that the archive follows into a search is
    // one of the tabular formats as the archive is (the pairwise ones go last where the sizes
    // differ), so it is in the archive's group, before it, as the engine checks them.
    let cuts = cuts_of(
        command,
        &ordered
            .iter()
            .map(|&position| numbers[position])
            .collect::<Vec<_>>(),
        may_join,
    );
    let mut groups: Vec<(_, Vec<usize>)> = Vec::new();
    for (position, cut) in ordered.into_iter().zip(cuts) {
        let number = numbers[position];
        let key = (report_counts_of(command, number).hitlist_size, cut);
        match groups.iter_mut().find(|(group, _)| *group == key) {
            Some((_, group)) => group.push(position),
            None => groups.push((key, vec![position])),
        }
    }
    groups.into_iter().map(|(_, group)| group).collect()
}

/// The positions in `formats` of the archives (`-outfmt 11`) that share the search of `group` (a
/// group of `search_groups`) with the formats before them, where the search has rounds:
/// psiblast's search of `-num_iterations` other than 1 (`BlastpArgs::archive_has_rounds`) whose
/// first format, which decides the search's reads of the subjects, is not an archive, under the
/// LOSAT_X_PSIARCH (`BlastpArgs::archive_share`, which the engine reads too): the archives that
/// joined a format that cuts a copy of the lists after the round's PSSM under the rule of
/// `BlastpArgs::archive_joins`, and those after the organism report (outfmt 18), whose search they
/// share whatever the rule (`BlastpApp::search_cuts`; `=0` writes them of the report's reads).
/// Each such archive stops where its own run may differ from the shared search
/// (`archive_rerun::ArchiveDiverged`: the round driver's check of the archives that share the
/// reads under the rule, `ArchiveShare::Checked`; before round 1 where the rule refuses,
/// `ArchiveShare::Alone`) or fails on its own (`-subject`'s second round), so each fails alone:
/// the other formats of the search are written whole. Every archive of the group is
/// treated alike: a repeated archive is one more run of `-outfmt 11` alone. The archive of a
/// search of one round keeps its failing the call (`FormatRefusal::FailsCall`).
fn joined_archives(command: &Commands, formats: &[&str], group: &[usize]) -> Vec<usize> {
    use crate::blastinput::app::output_format::ARCHIVE_FORMAT;
    let Commands::Psiblast(args) = command else {
        return Vec::new();
    };
    let number = |position: usize| {
        crate::blastinput::app::parse_formatting_string(formats[position])
            .ok()
            .map(|choice| choice.number)
    };
    let Some(numbers) = group
        .iter()
        .map(|&position| number(position))
        .collect::<Option<Vec<i32>>>()
    else {
        return Vec::new();
    };
    // The engine's owner of the fact, which asks the rule last (it records its side, `x_reach!`,
    // only where it decides).
    let joins = numbers.contains(&ARCHIVE_FORMAT)
        && args
            .clone()
            .into_blastp_args()
            .is_ok_and(|args| args.archive_share(&numbers).is_some());
    match joins {
        true => group
            .iter()
            .zip(&numbers)
            .filter(|&(_, &number)| number == ARCHIVE_FORMAT)
            .map(|(&position, _)| position)
            .collect(),
        false => Vec::new(),
    }
}

/// The ends of the joined archives of a search (`joined_archives`, by their positions, with the
/// refusal each failed alone with, in the order of the refusals (`FormatRefusal::take_refusal`),
/// and the bytes each wrote): the call's error, where one failed on its own (the first to fail,
/// at which the archives' own search of `LOSAT_X_PSIARCH=0`, writing them round by round in the
/// same order, stops), else the archives that stopped where their own run may differ, each with
/// the bytes that the shared search wrote of it, for one search of them alone (the grouping of
/// `LOSAT_X_PSIARCH=0`, where the archives share their own search).
fn joined_ends(
    ends: impl IntoIterator<Item = (usize, Option<(u64, anyhow::Error)>, u64)>,
) -> Result<Vec<(usize, u64)>, anyhow::Error> {
    let (mut diverged, mut failed) = (Vec::new(), Vec::new());
    for (position, refused, written) in ends {
        let (order, refused) = refused.unzip();
        match archive_rerun::archive_end(refused, written) {
            ArchiveEnd::Whole => {}
            ArchiveEnd::Failed(error) => failed.push((order, error)),
            ArchiveEnd::Diverged { written } => diverged.push((position, written)),
        }
    }
    match failed.into_iter().min_by_key(|(order, _)| *order) {
        Some((_, error)) => Err(error),
        None => Ok(diverged),
    }
}

/// The group of `groups` (the call's searches, `search_groups` of the `-outfmt` numbers
/// `numbers`) after whose search the end of the archive at the position `archive`, joined to the
/// search of the group `joined` (`joined_archives`), is handled (`joined_ends`: the call's error,
/// or the archive's run alone): where `LOSAT_X_PSIARCH=0` runs the archive's own search, after the
/// searches of every format that it runs before that search, and not before the joined search
/// itself. A search of formats that cut the lists before the PSSM (psiblast's XML, XML2 and JSON)
/// can come between: it runs before the archive's error ends the call, as it does there. The
/// archives of one call join one search, of their hit list size and cut, so they end together.
fn archive_end_group(
    command: &Commands,
    numbers: &[i32],
    groups: &[Vec<usize>],
    joined: usize,
    archive: usize,
) -> usize {
    grouped(command, numbers, false)
        .iter()
        .take_while(|own| !own.contains(&archive))
        .flatten()
        .filter_map(|position| groups.iter().position(|group| group.contains(position)))
        .fold(joined, usize::max)
}

/// The `-outfmt` values of `formats` that the search of the positions `group` (a group of
/// `search_groups`) does not write, in the call's order: those of the call's other searches, over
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
/// fall into the searches `groups` (`search_groups`), by which the call fails with one of the
/// errors with which its searches fail: each search's error is the one that its formats alone
/// give, at that search's own first check that refuses one of them (the error that the first of
/// the formats that check refuses, in the search's order, gives alone: the rule of 2026-12-14,
/// docs/decisions/OWNER_DECISIONS.d/2098.md), and of those the call gives the error of the first
/// format in the call's order, a refusal before the round's reports before one after them
/// (`SpanCalls::key`). That is the error of one search of the formats in the call's order where
/// they meet their refusals at the same check; where they meet them at different checks of their
/// searches it can differ (BLASTN `[6, 0]` with `-num_descriptions 3`, where outfmt 0 alone fails
/// at the check of the `-db` list's sums before the search and outfmt 6 alone at a batch's lookup,
/// gives outfmt 6's error). The steps are the search of each group, step `2 * g`, and the end of
/// the archives that join it (`joined_archives`), step `2 * after + 1` after the search of the
/// group `after` where it is handled (`archive_end_group`). A step of a search writes its formats
/// as before, also where an earlier one failed (the call's failed reports are the caller's to
/// drop); the call runs it only where a format of it or of a later step may come before that
/// failure (`SpanCalls::after_step`). `None` where one step holds every format that fails the call:
/// that search's own order decides. A search's order is its group's: under `-num_descriptions` or
/// `-num_alignments` the formats above 4 come before 0 to 4, which share a group only where every
/// format gets one hit list size (`-num_descriptions` alone where the larger of it and 250 is the
/// tables' size, 500 by default; `-num_alignments` alone of 500 or more; both, with
/// `-num_alignments` at least `-num_descriptions`), so a search of both then gives the error of the
/// first of them, in that order, that fails (a known difference of the rule of 2026-12-14).
fn call_steps(
    command: &Commands,
    formats: &[&str],
    numbers: &[i32],
    groups: &[Vec<usize>],
) -> Option<SpanCalls> {
    let mut steps = vec![None; formats.len()];
    for (ordinal, group) in groups.iter().enumerate() {
        let joined = joined_archives(command, formats, group);
        for &position in group {
            steps[position] = Some(match joined.contains(&position) {
                true => 2 * archive_end_group(command, numbers, groups, ordinal, position) + 1,
                false => 2 * ordinal,
            });
        }
    }
    SpanCalls::of_steps(steps)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:277-279
// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1031-1044
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-220
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-133
// The formatters of the plural names (`x_CheckTaxDB`) and the organism report (outfmt 18) look
// the taxonomy database up themselves, through the search path of NCBI's databases: a search of
// records reads the application settings for them, as the command line does, and the search asks
// where the command line asks (`common::database::subject_taxonomy`).
/// The `[BLAST] BLASTDB` setting of the call (`start`) when a report of `outputs` (as `app`'s
/// formatter writes it, `TabularSpec::of_app`) looks every taxid up (the plural names of the
/// taxonomy database, the organism report); `None` otherwise.
fn taxdb_setting(
    outputs: &ReportOutputs<'_>,
    start: &CallStart,
    app: RequestKind,
) -> Option<crate::algorithm::common::database::TaxdbSetting> {
    let looks_up = crate::algorithm::common::database::outfmts_need_subject_taxdb(
        outputs.formats.iter().map(|format| format.outfmt),
        app,
    );
    looks_up.then(|| crate::algorithm::common::database::TaxdbSetting::of(&start.settings()))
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
    start: &mut CallStart,
) -> anyhow::Result<RunEnd> {
    // The call's code runs on this thread with the call's own diagnostic stream (one batch of
    // `run_batches` after another's of another call, too), and its searches' workers with it
    // (`utils::threading::with_search_pool`).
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

/// The PSSM streams of psiblast's `command` where its call is a run of its own
/// (`PssmCheckScope::Call`); the batches of `run_batches` share the run's, which the batches end
/// after the last (`batches::Batches`).
fn own_pssm_streams(command: &Commands) -> Option<crate::algorithm::psiblast::pssm::PssmVersions> {
    use crate::algorithm::psiblast::pssm::PssmCheckScope;
    match command {
        Commands::Psiblast(args) if args.pssm_check == PssmCheckScope::Call => {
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

/// The program's entry of a `run_local` call.
fn run_local_entry(
    mut command: Commands,
    inputs: Inputs<'_>,
    outputs: &mut ReportOutputs<'_>,
    start: &mut CallStart,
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
        return match command {
            Commands::Blastp(args) => {
                run_local_database_blastp(args, query, end, settings, outputs)
            }
            Commands::Tblastn(args) => {
                run_local_database_tblastn(args, query, end, settings, outputs)
            }
            Commands::Blastn(args) => {
                run_local_database_blastn(args, query, end, settings, outputs)
            }
            Commands::Tblastx(args) => {
                run_local_database_tblastx(args, query, end, settings, outputs)
            }
            Commands::Blastx(args) => {
                run_local_database_blastx(args, query, end, settings, outputs)
            }
            Commands::Psiblast(args) => {
                let args = psiblast_args(args, outputs)?;
                run_local_database_blastp(args, query, end, settings, outputs)
            }
            Commands::Rpsblast(_)
            | Commands::Deltablast(_)
            | Commands::Rpstblastn(_)
            | Commands::Makedb(_)
            | Commands::Rpsbproc(_) => {
                unreachable!("Program::parse admits the search programs only")
            }
        };
    }
    match command {
        Commands::Blastp(mut args) => {
            args.taxdb_setting = taxdb_setting(outputs, start, RequestKind::Blastp);
            // The file of an ungapped search's `-matrix` that NCBI's tables do not have, looked up
            // where the options are resolved, as on the command line (`BlastpArgs::matrix_search`).
            if args.unknown_matrix_name() {
                args.matrix_search = Some(start.settings().matrix_search);
            }
            run_local_blastp(args, query, end, subject, "", "", outputs)
        }
        Commands::Tblastn(mut args) => {
            // The file of an ungapped search's `-matrix` that NCBI's tables do not have, looked up
            // at the entry, as on the command line (`TblastnArgs::matrix_search`).
            if args.unknown_matrix_name()
                == Some(crate::algorithm::tblastx::args::TblastxMatrix::Unknown)
            {
                args.matrix_search = Some(start.settings().matrix_search);
            }
            args.taxdb_setting = taxdb_setting(outputs, start, RequestKind::Tblastn);
            run_local_tblastn(args, query, end, subject, outputs)
        }
        Commands::Blastn(mut args) => {
            args.taxdb_setting = taxdb_setting(outputs, start, RequestKind::Blastn);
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
            run_local_blastn(args, query, end, subject, outputs)
        }
        Commands::Tblastx(mut args) => {
            // The file of a `-matrix` that NCBI's tables do not have, looked up at the entry, as
            // on the command line (`TblastxArgs::matrix_search`).
            if args.scoring_matrix() == crate::algorithm::tblastx::args::TblastxMatrix::Unknown {
                args.matrix_search = Some(start.settings().matrix_search);
            }
            args.taxdb_setting = taxdb_setting(outputs, start, RequestKind::Tblastx);
            run_local_tblastx(args, query, end, subject, outputs)
        }
        Commands::Blastx(mut args) => {
            args.taxdb_setting = taxdb_setting(outputs, start, RequestKind::Blastx);
            // The file of a `-matrix` that NCBI's tables do not have, looked up after the options
            // are resolved, as on the command line (`ResolvedOptions::find_matrix_file`).
            if args.unknown_matrix_name() {
                args.matrix_search = Some(start.settings().matrix_search);
            }
            run_local_blastx(args, query, end, subject, outputs)
        }
        Commands::Psiblast(args) => {
            let mut args = psiblast_args(args, outputs)?;
            args.taxdb_setting = taxdb_setting(outputs, start, RequestKind::Psiblast);
            run_local_blastp(args, query, end, subject, "", "", outputs)
        }
        Commands::Rpsblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => {
            unreachable!("Program::parse admits the search programs only")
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
    for format in &outputs.formats {
        // The library writes no search strategy file (`search::validate`).
        crate::algorithm::psiblast::PsiblastArgs::check_outfmt(
            format.outfmt,
            format.side_out(args.out.as_deref()),
            false,
            crate::algorithm::blastp::args::BlastpApp::Psiblast,
        )?;
    }
    args.into_blastp_args()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
// No NCBI counterpart: NCBI's application reads its records itself, with the option, for the one
// format of its run.
/// The refusals of a call's records before its searches, which the formats `numbers` (the
/// `-outfmt` numbers of the call) decide: the one check of every search of read records (`run`,
/// `run_to_file`, `run_collect` through `searches`, and `run_batches`, whose batches write the
/// tabular format). Records read without their ids for a search with `-parse_deflines` are refused
/// (the reports would show the local ids of a search without the option), and so is what the
/// command line's reader of those formats refuses as it reads it, which the reader of
/// `read_inputs` leaves to the search, not knowing the formats: an id with a range of a search
/// that writes the archive (`check_archive_inputs`), and two subject records of one weak id family
/// of a search that writes another format (`check_subject_id_families`), both `Error::Search`.
/// The reading of `read_input_records` goes on where the command line's reader of the format
/// stops, so a reader error of a later subject record (with `read_inputs`, of any query record) is
/// what it returns (`Error::Input`), where the command line gives this refusal: both refuse the
/// input (exit status 1), with another text. The refusal comes with the input whose records it
/// refuses, which tells how far the command line's run has come when its reader refuses them
/// (`refusal_end`): it reads the subjects before the database arguments, the queries after them.
/// None for the call's own refusal (`Error::Argv`), which no run of the command line meets.
/// Records that pass are searched as the query records it gives (`CallQueries`).
pub(super) fn check_inputs(
    search: &Search,
    inputs: Inputs<'_>,
    numbers: &[i32],
) -> Result<CallQueries, (Error, Option<Role>)> {
    use crate::blastinput::app::output_format::ARCHIVE_FORMAT;
    let records = || inputs.query.iter().chain(inputs.subject);
    // One parse of the command line (`Search::parse_deflines` parses it at each call).
    let parse_deflines = search.parse_deflines();
    if parse_deflines
        && records().next().is_some()
        && records().all(|record| record.believed().is_none())
    {
        return Err((
            Error::Argv(
                "-parse_deflines needs the records of read_inputs, which reads the ids".into(),
            ),
            None,
        ));
    }
    // The command line reads the subjects before the queries: the refusals of the subjects come
    // first, those of the archive's reader (a range) and of the reader of another format (two
    // records of one weak id family), then those of the queries.
    let archived = match numbers.contains(&ARCHIVE_FORMAT) {
        true => check_archive_inputs(search.program(), inputs).err(),
        false => None,
    };
    if let Some((refusal, Role::Subject)) = archived {
        return Err((refusal, Some(Role::Subject)));
    }
    if numbers.iter().any(|&number| number != ARCHIVE_FORMAT) {
        check_subject_id_families(search.program(), inputs)
            .map_err(|refusal| (refusal, Some(Role::Subject)))?;
    }
    // Records that left the ids of their reading (`Inputs::new` from the fields of
    // `InputRecords`, or from the records of two readings, one of the queries and one of the
    // subjects): a query that the subjects find as a record with other contents cannot be
    // resolved without the ids of one reading, and is refused as `read_inputs` refuses it as it
    // reads the query; a query that is one record with a subject is marked as one reading of
    // both marks it (`left_reading`).
    let mut shared = Vec::new();
    if parse_deflines && !inputs.database && inputs.id_scope.is_none() && !inputs.subject.is_empty()
    {
        shared = left_reading(search, inputs).map_err(|refusal| (refusal, Some(Role::Query)))?;
    }
    match archived {
        Some((refusal, role)) => Err((refusal, Some(role))),
        None => Ok(CallQueries::marked(inputs.query, &shared, numbers)),
    }
}

/// The query records that a call searches (`check_inputs`): the caller's, or, where they left the
/// ids of their reading and the call's reading of them (`left_reading`) finds a query that is one
/// record with a subject which its own reading did not mark (one reading of the queries and
/// another of the subjects: neither had records of the other role), copies of them with that mark
/// (`BelievedIds::shared`), as one reading of both gives them (`reader::add_to_id_scope`). The
/// mark changes only the reports of the query-anchored formats (outfmt 1 to 4, which stack the
/// subject's rows on the query's or refuse the section that NCBI BLAST+ aborts on:
/// `query_anchored::subject_is_query_record`, `query_anchored::subject_section_asked`; BLASTX's
/// held records read it too, whose queries, of the other molecule type, are never one record
/// with a subject), so the copies are made only for a call that asks one of them: one copy of the
/// call's queries, dropped at the call's end; none, and no allocation, in every other call.
#[derive(Debug, Default)]
pub(super) struct CallQueries(Option<Vec<FastaRecord>>);

impl CallQueries {
    /// The query records of a call of the formats `numbers` whose queries `query` at `shared`
    /// (ascending) are one record with a subject without the mark of one.
    fn marked(query: &[FastaRecord], shared: &[usize], numbers: &[i32]) -> Self {
        use crate::blastinput::app::output_format::{
            FLAT_QUERY_ANCHORED_NO_IDENTITIES, QUERY_ANCHORED_IDENTITIES,
        };
        let anchored = QUERY_ANCHORED_IDENTITIES..=FLAT_QUERY_ANCHORED_NO_IDENTITIES;
        if shared.is_empty() || !numbers.iter().any(|number| anchored.contains(number)) {
            return Self::default();
        }
        Self(Some(Self::copies(query, shared)))
    }

    /// Copies of `query` whose records at `shared` carry the mark of one record with a subject.
    #[cold]
    #[inline(never)]
    fn copies(query: &[FastaRecord], shared: &[usize]) -> Vec<FastaRecord> {
        let mut records = query.to_vec();
        for &index in shared {
            let believed = records[index]
                .source
                .as_mut()
                .and_then(|source| source.believed.as_mut());
            if let Some(ids) = believed {
                Arc::make_mut(ids).shared = Some(crate::seqid::id_scope::SharedRecord);
            }
        }
        records
    }

    /// `inputs` with these query records in place of the caller's, where there are copies.
    pub(super) fn of<'a>(&'a self, inputs: Inputs<'a>) -> Inputs<'a> {
        match &self.0 {
            Some(query) => Inputs { query, ..inputs },
            None => inputs,
        }
    }
}

/// How a search ends whose records `check_inputs` refuses (`refused`): where the command line's
/// reader meets them, after what the run of an imported strategy writes before, which `lines` gets
/// (the lines before the inputs, written by `before` (`strategy::before_inputs`), and for a query
/// the lines after the database arguments, `strategy::after_database`). `Some(Ok(refusal))` ends
/// the search with the refusal, `Some(Err(error))` with the error of the thread count, which the
/// command line checks before the others and the search's run after `-query_loc`; `None` where the
/// command line's run ends with an earlier error of the import: the search goes on, and its run
/// meets that error where the command line's does, with what the command line writes for it (the
/// error archive of `-outfmt 11`).
fn refusal_end(
    command: &Commands,
    (refusal, role): (Error, Option<Role>),
    lines: &mut Vec<u8>,
    before: impl FnOnce(&mut dyn Write) -> anyhow::Result<()>,
) -> Option<Result<Error, anyhow::Error>> {
    use crate::utils::threading::validate_threads;
    let Some(role) = role else {
        return Some(Ok(refusal));
    };
    let mut run = before(lines);
    if run.is_ok() && role == Role::Query {
        run = super::strategy::after_database(command, lines);
    }
    match run {
        Ok(()) => Some(Ok(refusal)),
        Err(error) if validate_threads(num_threads(command)).is_err() => Some(Err(error)),
        Err(_) => None,
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
/// The call's reading of the records of `inputs`, searched without the ids of a reading
/// (`check_inputs`), as one reading of both reads them (`call_reading`): `read_inputs`' refusal
/// (`id_scope::subject_find_refusal`, the search's program's words) of the first query that the
/// subjects find as a record with other contents, else the queries that it marks as one record
/// with a subject and their own reading did not (`CallReading::shared`); none where the ids of
/// the subjects find no query (`pssm_search::scope_of_subjects`): the ordinary call ends there.
#[inline(never)]
fn left_reading(search: &Search, inputs: Inputs<'_>) -> Result<Vec<usize>, Error> {
    use crate::seqid::id_scope::Collision;
    let Some(scope) = crate::algorithm::pssm_search::scope_of_subjects(true, inputs.subject) else {
        return Ok(Vec::new());
    };
    let found = inputs
        .query
        .iter()
        .filter_map(FastaRecord::believed)
        .any(|believed| !matches!(scope.collision(&believed.ids, "query"), Collision::None));
    if !found {
        return Ok(Vec::new());
    }
    let reading = call_reading(search.program(), inputs);
    match reading.refused {
        Some(id) => {
            let program = search.program().reader_name();
            let refusal = crate::seqid::id_scope::subject_find_refusal(id, program);
            Err(Error::Input(refusal.to_string().into_bytes()))
        }
        None => Ok(reading.shared),
    }
}

/// What one reading of the records of a call finds (`call_reading`).
struct CallReading<'a> {
    /// The Seq-id that LOSAT's refusal names (`id_scope::subject_find_refusal`) of the first query
    /// that the subjects find as a record with other contents, as `read_inputs` finds it in one
    /// reading of them (`refuse_subject_finds`): the scope's answer for the query's ids after the
    /// reading (`IdScope::collision`), so a later query of the ids of a query that is one record
    /// with a subject is not refused either.
    refused: Option<&'a crate::seqid::ParsedSeqId>,
    /// The indices (ascending) of the queries that the scope found as one record with a subject as
    /// it read them (`IdScope::add_record`: `Collision::Shared`), the queries that the reader of
    /// one reading marks (`BelievedIds::shared`, `reader::add_to_id_scope`), whose own reading did
    /// not mark them.
    shared: Vec<usize>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// One reading of the records of `inputs` (`left_reading`), as `read_inputs` reads them: the scope
/// of the subjects' ids, then the queries', each record with its mark (`RecordMark`: the defline
/// that `read_inputs` keeps, the record's whole letters in upper case; none for ids not written on
/// the defline), so a query of a subject's defline and letters is one record with it
/// (`Collision::Shared`), and so is a later query of that query's ids. Rare: a call comes here only
/// where the subjects find a query.
#[cold]
#[inline(never)]
fn call_reading<'a>(program: Program, inputs: Inputs<'a>) -> CallReading<'a> {
    use crate::seqid::id_scope::{Collision, IdScope, RecordMark};
    let scope = IdScope::new();
    let mut shared = Vec::new();
    for (role, records, name) in [
        (Role::Subject, inputs.subject, "subject"),
        (Role::Query, inputs.query, "query"),
    ] {
        for (index, record) in records.iter().enumerate() {
            let Some(believed) = record.believed() else {
                continue;
            };
            let defline = record
                .source
                .as_deref()
                .map_or(&[][..], |source| &source.defline);
            // The reading's mark: the record's whole letters (`archive_letters`, also of a cut
            // record), which the mark takes in upper case; its gaps are runs among them, as the
            // reader's mark takes them (`RecordMark::new`).
            let mark = (believed.written_ids && !defline.is_empty()).then(|| {
                RecordMark::new(
                    defline,
                    is_protein(program, role),
                    record.archive_letters(),
                    std::iter::empty(),
                )
            });
            let collision = scope.add_record(&believed.ids, mark, name);
            if role == Role::Query
                && matches!(collision, Collision::Shared(_))
                && believed.shared.is_none()
            {
                shared.push(index);
            }
        }
    }
    let refused = inputs.query.iter().find_map(|record| {
        let believed = record.believed()?;
        match scope.collision(&believed.ids, "query") {
            Collision::Differs { id } => believed.ids.get(id),
            Collision::None | Collision::Shared(_) => None,
        }
    });
    CallReading { refused, shared }
}

/// The searches of a call: `formats` grouped by hit list size and cut (`search_groups`), the
/// threads of the pool they share, the formats' `-outfmt` numbers, and the query records that the
/// searches read (`CallQueries::of`). A `-outfmt` value that the command line rejects, and a call
/// without formats (the engines refuse one), fail here, before any search; the command line's
/// error of a value goes to tblastx's `-logfile` file, as there (`RunLog::post`). The records are
/// checked for the formats after their values, as the command line reads its records after its
/// arguments (`check_inputs`).
///
/// A search of an imported strategy that ends here writes first what the command line's run writes
/// before its inputs (`strategy::before_inputs`): the import's warnings, to `diagnostics`, and the
/// errors that come before the refusal of a value here (`-query_loc`'s, the `-out` file's, which
/// `open` makes, and an earlier format's), which are then the call's. A refusal of its records
/// comes where the command line's reader meets them: of a subject after those lines, of a query
/// also after what the run writes after its database arguments (`strategy::after_database`: the
/// index arguments' error, the warnings of the options that the strategy replaces). Where the run
/// fails before that point, the search goes on and its run meets that error, with what the command
/// line writes for it (the error archive of `-outfmt 11`); the thread count, which the search
/// checks after `-query_loc`, fails here. A search that goes on writes those lines in its run.
fn searches(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
    start: &CallStart,
    log: &mut RunLog,
    diagnostics: &mut (dyn Write + Send),
    open: impl FnOnce() -> anyhow::Result<()>,
) -> Result<(Vec<Vec<usize>>, usize, Vec<i32>, CallQueries), Error> {
    use super::error::chain_bytes;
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
                    Error::Argv(chain_bytes(&refusal))
                }
            });
        }
    };
    let queries = match check_inputs(search, inputs, &numbers) {
        Ok(queries) => queries,
        Err(refused) => {
            let mut lines = Vec::new();
            let end = refusal_end(command, refused, &mut lines, before_inputs);
            if end.is_some() && !lines.is_empty() {
                let _ = log.sink(diagnostics, true).write_all(&lines);
            }
            match end {
                Some(Ok(refusal)) => return Err(refusal),
                Some(Err(error)) => return Err(log.failed(&error)),
                None => CallQueries::default(),
            }
        }
    };
    let groups = search_groups(command, &numbers);
    if groups.len() > 1 {
        if let Some(option) = pssm_file_option(command) {
            return Err(Error::Argv(format!(
                "{option} is not accepted by the library API with formats that take two searches (two hit list sizes, or psiblast's outfmt 5 or 11 with other formats): the PSSM files are one search's; search those formats in calls of their own"
            ).into()));
        }
    }
    Ok((groups, num_threads(command), numbers, queries))
}

// No NCBI counterpart: the command line writes one format per run, so one search writes its PSSM
// files; the library's call of formats that take two searches searches twice (`search_groups`).
/// The PSSM file option (`-out_pssm`, else `-out_ascii_pssm`) of a psiblast search that can write
/// one (`PsiblastPssmOptions::writes_files`).
fn pssm_file_option(command: &Commands) -> Option<&'static str> {
    let Commands::Psiblast(args) = command else {
        return None;
    };
    let options = args.clone().into_blastp_args().ok()?.psiblast_pssm?;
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
/// never ends the process. What was written before an error stays in the writers.
pub fn run(
    search: &Search,
    inputs: Inputs<'_>,
    reports: &mut [(&str, &mut (dyn Write + Send))],
    diagnostics: &mut (dyn Write + Send),
) -> Result<(), Error> {
    let mut start = CallStart::new(search, inputs, &mut *diagnostics)?;
    if start.dry_run() {
        return start.take_log().end();
    }
    let mut log = start.take_log();
    let formats: Vec<&str> = reports.iter().map(|(outfmt, _)| *outfmt).collect();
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
    with_run_pool(threads, search.program().name(), || -> Result<(), Error> {
        // The joined archives whose end waits for the searches that `LOSAT_X_PSIARCH=0` runs
        // before the archives' own search: the group after which it comes (`archive_end_group`),
        // and the archives' counted writers and refusals.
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
            // The archives that share the search of the formats before them, at rounds: the
            // writer of each counts its bytes, and each fails alone (`joined_archives`).
            let joined = joined_archives(start.command_ref(), &formats, group);
            let mut counted: Vec<(usize, archive_rerun::CountingWriter<_>)> = joined
                .iter()
                .map(|&position| {
                    let writer = writers[position].take().expect("one group per format");
                    (position, archive_rerun::CountingWriter::new(writer))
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
                let result = run_local(command, inputs, &mut outputs, &mut start);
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
                let after =
                    archive_end_group(start.command_ref(), &numbers, &groups, ordinal, archive);
                waiting = Some((after, counted, refused));
            }
            let Some((_, counted, refused)) = waiting.take_if(|(after, ..)| *after == ordinal)
            else {
                continue;
            };
            // The archives' end, where their own search runs: whole, failed on its own (the call's
            // error, after the formats of the searches before it and their posts), or stopped where
            // its own run may differ.
            let ends = joined_ends(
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
            // The path of `LOSAT_X_PSIARCH=0`, taken with the switch on: the archives' own search,
            // whose first `written` bytes of each the shared search wrote.
            crate::utils::xreach::x_reach!("LOSAT_X_PSIARCH", false);
            let mut skipping: Vec<(usize, archive_rerun::SkippingWriter<_>)> = counted
                .into_iter()
                .filter_map(|(position, writer)| {
                    let &(_, written) = diverged.iter().find(|(at, _)| *at == position)?;
                    Some((
                        position,
                        archive_rerun::SkippingWriter::new(writer.into_inner(), written),
                    ))
                })
                .collect();
            let mut repeated = Vec::new();
            let mut later_posts = Vec::new();
            let result = {
                let mut sink = log.sink(&mut repeated, false);
                // The archives' call alone (`archive_rerun`): no other format, and the command
                // of the rerun.
                let mut outputs = ReportOutputs {
                    other_outfmts: &[],
                    html_posts: Some(&mut later_posts as &mut (dyn Write + Send)),
                    formats: skipping
                        .iter_mut()
                        .map(|(position, writer)| FormatOutput {
                            outfmt: formats[*position].as_bytes(),
                            refusal: SpanCalls::refusal(
                                calls.as_ref(),
                                *position,
                                crate::api::local_blast::FormatRefusal::FailsCall,
                            ),
                            sink: OutputSink::Writer(writer),
                        })
                        .collect(),
                    diagnostics: &mut sink,
                    later_warnings: None,
                    hits: None,
                    observer: None,
                };
                run_local(
                    archive_rerun::rerun_command(start.command()),
                    inputs,
                    &mut outputs,
                    &mut start,
                )
            };
            let posted = later_html_posts(&mut log, &mut *diagnostics, &later_posts);
            SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, result.map(drop))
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
    // `-` is the command line's standard output, which the library does not write.
    if path.as_os_str() == "-" {
        return Err(Error::Argv(
            "run_to_file writes a file: `run` gives a report to a writer".into(),
        ));
    }
    let search = &search.writing_to(path);
    let mut start = CallStart::new(search, inputs, &mut *diagnostics)?;
    // The command line's dry run does not make the `-out` file (line RG item E1b).
    if start.dry_run() {
        return start.take_log().end();
    }
    // tblastx writes the errors of an `-outfmt` value and of an `-out` it cannot make to its
    // `-logfile` file, as its other errors (`RunLog::failed`).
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
    with_run_pool(threads, app, || -> Result<(), Error> {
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
    /// Of each archive that shared the search (`joined_archives`, in its order), the error it
    /// failed alone with, with its place in the order of the refusals (`joined_ends`).
    refused: Vec<Option<(u64, anyhow::Error)>>,
}

/// One search of `run_collect`, of `command`: the formats at `positions` of `formats`, where the
/// call's other searches write `others` (`ReportOutputs::other_outfmts`); `html_posts` receives the
/// `-html` posts of a later search's reports (`ReportOutputs::html_posts`, `later_html_posts`).
/// `joined`: the positions of the archives that share the search and fail alone
/// (`joined_archives`); the others fail the call, at their places where `calls` orders its
/// searches' errors (`call_steps`). What the search gathered, with its result, whose error the
/// caller takes (`SpanCalls::after_step`); `Err`, a fault of the output ranges of a search that
/// ended.
fn collect_one(
    command: Commands,
    inputs: Inputs<'_>,
    (formats, positions, others): (&[&str], &[usize], &[&str]),
    start: &mut CallStart,
    mut sink: RunSink<'_>,
    html_posts: Option<&mut Vec<u8>>,
    (joined, calls): (&[usize], Option<&SpanCalls>),
) -> Result<(Searched, anyhow::Result<()>), Error> {
    let query_range = query_range_of(&command);
    let ordinals = searched_queries(query_range, inputs.query);
    let mut writers: Vec<CountingWriter> =
        positions.iter().map(|_| CountingWriter::new()).collect();
    let mut recorder = RangeRecorder::new(writers.iter().map(|w| w.position.clone()).collect());
    let mut collected: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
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
        let result = run_local(command, inputs, &mut outputs, start);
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

/// The HSP records of the final hit list of a search of `inputs`. `qlen` is the record's length
/// or the length of the `-query_loc` interval as given; `slen` is the record's, or the database
/// sequence's (`database_subjects`, which the hit list's subject numbers index), or, where the
/// scope finds the subject as a query (`found_subjects`), that query's, with its id, as the
/// tables write them.
///
/// `query_base` is the searched query that the hit list numbers 0: a round of psiblast searches
/// one query (`parts::Parts`), a search without rounds numbers the searched queries (0).
pub(super) fn records(
    program: Program,
    inputs: Inputs<'_>,
    hits: &[PairwiseHit],
    query_range: Option<SequenceRange>,
    ordinals: Option<&[usize]>,
    (database_subjects, found_subjects): (Option<&[ReportedSubject]>, Option<&[FoundSubject]>),
    query_base: usize,
) -> Vec<HspRecord> {
    let query_protein = is_protein(program, Role::Query);
    let subject_protein = is_protein(program, Role::Subject);
    let translated_query = matches!(program, Program::Blastx | Program::Tblastx);
    let translated_subject = matches!(program, Program::Tblastn | Program::Tblastx);
    let mut ranks: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    let mut query_ids = vec![None; inputs.query.len()];
    let mut subject_ids = vec![None; inputs.subject.len()];
    hits.iter()
        .enumerate()
        .map(|(index, record)| {
            let hit = &record.hit;
            let q_idx = query_ordinal(ordinals, query_base + hit.q_idx as usize);
            let s_idx = hit.s_idx as usize;
            let length = |records: &[FastaRecord], index: usize| {
                records.get(index).map_or(0, |record| record.seq().len())
            };
            let rank = ranks.entry(q_idx).or_default();
            let this_rank = *rank;
            *rank += 1;
            // A database's sequences are the hit list's (`FormatObserver::database_subjects`).
            let (subject_index, subject_id, subject_length) = match database_subjects {
                Some(subjects) => {
                    let subject = &subjects[s_idx];
                    (subject.oid as usize, subject.id.clone(), subject.length)
                }
                None => (
                    s_idx,
                    shared_id(&mut subject_ids, s_idx, || {
                        let subject = &inputs.subject[s_idx];
                        subject
                            .subject_tabular_id(subject_protein)
                            .ok()
                            .flatten()
                            .unwrap_or_else(|| subject.shown_id().to_vec())
                    }),
                    length(inputs.subject, s_idx),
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
            let counts = record.query_range_lengths();
            HspRecord {
                index,
                q_idx,
                s_idx: subject_index,
                rank: this_rank,
                round: 1,
                occurrence: None,
                query_id: shared_id(&mut query_ids, q_idx, || {
                    inputs.query[q_idx].shown_id().to_vec()
                }),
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
                query_length: query_range
                    .map_or_else(|| length(inputs.query, q_idx), |range| range.length()),
                subject_length,
                length: counts.length,
                num_ident: hit.num_ident,
                // BLASTN's hits have no positives: its reports show the identities.
                num_positives: record.positives.unwrap_or(hit.num_ident),
                mismatch: hit.mismatch,
                gap_open: counts.gap_opens,
                gaps: counts.gaps,
                sum_n: record.sum_n.map(SumN::value),
                comp_adjust_method: record.comp_adjust_method,
                query_aligned: record.query_seq.clone(),
                subject_aligned: record.subject_seq.clone(),
            }
        })
        .collect()
}

/// Runs the search and gathers the report of each requested `-outfmt` value, the HSP records,
/// the statistics of each query and the diagnostics.
///
/// Each report is what the command line writes to `-out` for that `-outfmt` alone: the formats
/// are grouped by hit list size and by the cut of the hit lists (`search_groups`), one search per
/// group, so a run with `-num_descriptions` or `-num_alignments`, and psiblast's outfmt 5 or 11
/// (rpsblast's 11) with other formats, may search twice. The HSP records and the statistics
/// are those of the first search (that of the first format above 4 where `-num_descriptions` or
/// `-num_alignments` is given and the call has one, else the first requested format's), with their
/// rows and sections in the reports of that search; the reports of another search give them no
/// span. A search whose outfmt 5 and formats of one query batch's scope read a later batch's
/// repeat of an earlier query apart (`ReportOutputs::search_spans_apart`) gives the records of the
/// latter formats, whose rows they mark, with the statistics of that search. The diagnostics are
/// the first search's: the command line's standard error for its first format (the first format
/// above 4 where `-num_descriptions` or `-num_alignments` is given and the call has one, the first
/// requested format otherwise), which holds the warnings the command line writes once for the
/// run; then the posts of the `-html` reports of the later searches (their reads of NCBI's
/// formatter registries), which only their search writes. Each `-html` report posts what the
/// command line's run of its format alone posts.
///
/// Any failure fails the call with the command line's message of one format alone: where
/// formats fail, of the errors with which the call's searches fail (each at that search's own
/// first check that refuses one of its formats), that of the first format in the call's order, a
/// refusal before the round's reports before one after them (`call_steps`, which names where
/// this differs from one search of the formats and where a search's own order decides). A
/// `-outfmt` value that the command line rejects, and a call without formats, fail before any
/// search (`Error::Argv`).
pub fn run_collect(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) -> Result<Outcome, Error> {
    let mut diagnostics: Vec<u8> = Vec::new();
    let mut start = CallStart::new(search, inputs, &mut diagnostics)?;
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
            diagnostics,
        });
    }
    let mut log = start.take_log();
    let (groups, threads, numbers, queries) = searches(
        search,
        inputs,
        formats,
        &start,
        &mut log,
        &mut diagnostics,
        || Ok(()),
    )?;
    // The query records as the call reads them (`check_inputs`).
    let inputs = queries.of(inputs);
    let mut searched: Vec<Searched> = Vec::new();
    // The call's error over its searches: that of its first format that fails alone.
    let calls = call_steps(start.command_ref(), formats, &numbers, &groups);
    // The searches of one call share one thread pool (`with_run_pool`), as the command line's
    // one search has one.
    with_run_pool(threads, search.program().name(), || -> Result<(), Error> {
        // The joined archives whose end waits for the searches that `LOSAT_X_PSIARCH=0` runs
        // before the archives' own search: the group after which it comes (`archive_end_group`),
        // the group whose search collected them, and their ends.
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
            let joined = joined_archives(start.command_ref(), formats, group);
            let collected = {
                let sink = if ordinal == 0 {
                    log.sink(&mut diagnostics, true)
                } else {
                    log.sink(&mut repeated, false)
                };
                // A later search's `-html` posts are its reports' own (`later_html_posts`).
                let posts = (ordinal > 0).then_some(&mut later_posts);
                let others = other_formats(formats, group);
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
            let posted = later_html_posts(&mut log, &mut diagnostics, &later_posts);
            let (mut collected, result) = collected?;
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
                let after =
                    archive_end_group(start.command_ref(), &numbers, &groups, ordinal, archive);
                waiting = Some((after, ordinal, ends));
            }
            searched.push(collected);
            let Some((_, at, ends)) = waiting.take_if(|(after, ..)| *after == ordinal) else {
                continue;
            };
            // The joined archives' end, where their own search runs: whole, failed on its own (the
            // call's error), or stopped where its own run may differ (`archive_rerun`): those
            // archives are collected in one search of them alone, and the bytes of each after
            // those the shared search wrote are appended to its partial bytes.
            let diverged = match joined_ends(ends) {
                Ok(diverged) if !diverged.is_empty() => diverged,
                ends => {
                    let ended = ends.map(drop);
                    SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, ended)
                        .map_err(|error| log.failed(&error))?;
                    continue;
                }
            };
            crate::utils::xreach::x_reach!("LOSAT_X_PSIARCH", false);
            let archives: Vec<usize> = diverged.iter().map(|(position, _)| *position).collect();
            let mut repeated = Vec::new();
            let mut later_posts = Vec::new();
            let alone = {
                let sink = log.sink(&mut repeated, false);
                // The archives' call alone (`archive_rerun`): no other format, and the
                // command of the rerun.
                collect_one(
                    archive_rerun::rerun_command(start.command()),
                    inputs,
                    (formats, &archives, &[]),
                    &mut start,
                    sink,
                    Some(&mut later_posts),
                    (&[], calls.as_ref()),
                )
            };
            let posted = later_html_posts(&mut log, &mut diagnostics, &later_posts);
            let (alone, result) = alone?;
            SpanCalls::after_step(calls.as_ref(), 2 * ordinal + 1, &mut held, result)
                .map_err(|error| log.failed(&error))?;
            posted?;
            for ((position, written), rest) in diverged.into_iter().zip(alone.writers) {
                let rest = rest.bytes;
                searched[at].writers[slot(at, position)]
                    .bytes
                    .extend_from_slice(&rest[(written as usize).min(rest.len())..]);
            }
        }
        held.map_or(Ok(()), |(_, error)| Err(log.failed(&error)))
    })?;
    // The records, statistics and rounds of the first search.
    let finished = match searched.first_mut() {
        Some(first) => std::mem::replace(&mut first.recorder.parts, Parts::new())
            .finish(
                search.program(),
                inputs,
                &first.hits,
                first.query_range,
                first.ordinals.as_deref(),
                0,
            )
            .map_err(|fault| {
                Error::Search(format!("internal error in the search's parts: {fault}").into())
            })?,
        None => Parts::new()
            .finish(search.program(), inputs, &[], None, None, 0)
            .expect("no hit list"),
    };
    let hsps = finished.hsps;
    let mut reports: Vec<Option<Report>> = (0..formats.len()).map(|_| None).collect();
    for (ordinal, (group, done)) in groups.iter().zip(&mut searched).enumerate() {
        for (slot, (&position, writer)) in group.iter().zip(done.writers.drain(..)).enumerate() {
            // The places of the records' HSPs: those of the records' search, by part and HSP.
            let places = |recorded: &mut Vec<Vec<Vec<Option<Range<usize>>>>>| {
                let mut places = Vec::with_capacity(hsps.len());
                if ordinal == 0 {
                    for (part, &length) in finished.lengths.iter().enumerate() {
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
    log.end()?;
    Ok(Outcome {
        reports: reports
            .into_iter()
            .map(|report| report.expect("every requested format belongs to one group"))
            .collect(),
        hsps,
        query_stats: finished.query_stats,
        rounds: finished.rounds,
        diagnostics,
    })
}

#[cfg(test)]
#[path = "run_tests.rs"]
mod tests;
