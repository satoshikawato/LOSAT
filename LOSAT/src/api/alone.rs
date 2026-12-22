//! The one owner of a format's run alone in a call of several formats (line RG-XT item X7-2h,
//! unit U1a): the command line writes one format per run, and where a call's shared search cannot
//! serve a format as its run alone does, the format is searched in a search of its own, by the
//! program's own search of the call's arguments (each program's `run_local_database` ends in
//! `ReportOutputs::search_spans_apart`, which holds them), so that its result is that run's.
//! Four such runs are made here:
//! - the split of the scope spans (`ReportOutputs::search_spans_apart`, `search_apart`): outfmt 5,
//!   whose scope NCBI's formatter keeps for the run, and the formats whose scope holds one query
//!   batch, searched apart where a later batch reads a record that meets an earlier batch's (line
//!   RG-XT item X7-2h V1), the call failing with the error of the formats' lowest place
//!   (`SpanCalls`, `CallPlace`);
//! - the error of a format's run alone where only that run decides it (`AloneStop`: BLASTP's later
//!   format whose batches' prefetch stops where the call's first format goes on), made by the
//!   search of that format alone (`ReportOutputs::alone_stop_errors`), its sink of the kind of the
//!   format's (`alone_sink`);
//! - the rerun of psiblast's archive (`-outfmt 11`) that shared another format's search of rounds
//!   and had to stop (`LOSAT_X_PSIARCH`, `BlastpArgs::archive_joins`), below;
//! - the run alone of each format that a call's shared search cannot serve
//!   (`ReportOutputs::search_formats_alone`, unit U1b): a format whose check meets an error in
//!   the shared search diverges and writes no more, and its run alone after the search decides its
//!   bytes, posts and error, but for an error of its own writer with which its run alone ends alike
//!   (`local_blast::AloneExact`).
//!
//! The joined search writes the archive round by round and stops it at the first round boundary
//! where the reads of the PSSM may differ from those of the archive's own run (`ArchiveDiverged`,
//! raised by the round driver, `blast_engine::psi_round::run_queries`). What it wrote until then is
//! the archive's own run's (the boundary's verdict is made before the next round's archive, whose
//! messages carry the boundary's reads), so the caller runs the archive alone and drops the bytes
//! already written (`SkippingWriter`, as many as `CountingWriter` counted; `rerun_archives`).
//!
//! The rerun is the archive's call alone, a call of `-outfmt 11` with the call's options, as the
//! command line runs each format in a run of its own:
//! - its search has no other format (`ReportOutputs::other_outfmts` empty): the call's refusal of
//!   a lookup's throw over all of its formats (`report::db_subject::FormatThrow::of_search`) is
//!   made by the searches that write the other formats, which ran before it; the archive looks no
//!   subject up (`FormatThrow::Unread`), so its run never ends at such a throw, and the other
//!   formats would only make its PSSM reads walk the subjects out of their order
//!   (`HitLoads::unordered`), where a read whose id another subject holds is refused that its own
//!   run makes;
//! - its command keeps every option of the call's and writes no PSSM file (`rerun_command`).
//!
//! The call's arguments are copied for a format's run alone only where the call has one to make
//! (PLAN_X72H rule 4): the later search of the split takes a copy only where the spans are searched
//! apart, a run alone of a format whose error is its own takes one only for such a format (BLASTP's
//! search keeps the call's arguments for it), and the library's rerun of an archive takes the
//! call's command only where an archive stopped (`api::run` keeps it). LOSAT Web's search takes its
//! command, so the adapter parses the argv again for a run alone, only where one is made. The run
//! alone of a diverged format takes a copy of the call's command only for such a format.
//!
//! No NCBI counterpart: NCBI's applications write one format per run.

use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;

use super::local_blast::{
    FormatObserver, FormatOutput, FormatRefusal, FoundSubject, HitsSink, HspIndex, OutputSink,
    ReportOutputs, ReportedSubject,
};
use crate::cli::Commands;
use crate::record::FastaRecord;
use crate::report::blast_xml::XmlStats;
use crate::report::subject_scores::SubjectScores;

// The call alone of formats.

impl<'a> ReportOutputs<'a> {
    /// The outputs of the call alone of `formats` (each an `-outfmt` value and its sink), the
    /// command line's run of each format alone, in one search: no other format of the call
    /// (`other_outfmts` empty), each format failing that run (`FormatRefusal::FailsCall`), no
    /// receivers of the later formats' warnings, no hit list and no observer; its posts go to
    /// `diagnostics` and its `-html` posts to `html_posts` (`None`: the diagnostics). The searches
    /// of a format's run alone in a call (`alone_stop_errors`, `rerun_archives`) write into them.
    pub(crate) fn alone(
        formats: Vec<(&'a [u8], OutputSink<'a>)>,
        diagnostics: &'a mut (dyn Write + Send),
        html_posts: Option<&'a mut (dyn Write + Send)>,
    ) -> Self {
        ReportOutputs {
            other_outfmts: &[],
            formats: formats
                .into_iter()
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt,
                    sink,
                    refusal: FormatRefusal::FailsCall,
                })
                .collect(),
            diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
            html_posts,
        }
    }
}

// The run alone of each format that the call's shared search cannot serve (line RG-XT item X7-2h,
// unit U1b; PLAN_X72H rules 2, 3 and 5).

/// The state of a call's shared search that the marks of its formats share (`Diverging`).
#[derive(Debug)]
struct CallDiverging {
    /// Whether the call's diagnostics are held (`HeldPosts`): from the divergence of the call's
    /// first format, or of a format that fails the call, on: such a format's run alone may give
    /// the call's diagnostics after what the shared search wrote before
    /// (`ReportOutputs::search_formats_alone`).
    holds: AtomicBool,
    /// The lowest place of a format that failed the call with an error of its own writer, with
    /// which its run alone ends alike (`FormatRefusal::check` of an `AloneExact` error,
    /// `Diverging::fail_call`); `usize::MAX` where none did.
    failed_at: AtomicUsize,
}

impl Default for CallDiverging {
    fn default() -> Self {
        CallDiverging {
            holds: AtomicBool::new(false),
            failed_at: AtomicUsize::new(usize::MAX),
        }
    }
}

impl CallDiverging {
    /// The place of the format whose own error failed the call (`failed_at`), if any.
    fn failed_at(&self) -> Option<usize> {
        let at = self.failed_at.load(Ordering::SeqCst);
        (at != usize::MAX).then_some(at)
    }
}

/// The mark of a format of a call of several formats in the call's shared search
/// (`FormatRefusal::Diverges`, and `FormatRefusal::Diverged` once an error diverged it): its
/// place in the call, whether the caller's refusal fails the call (`FormatRefusal::FailsCall`,
/// else `FailsAlone`), and the call's state (`CallDiverging`).
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct Diverging {
    call: Arc<CallDiverging>,
    place: usize,
    fails_call: bool,
}

impl Diverging {
    /// Whether the caller's refusal of the format fails the call (`FormatRefusal::FailsCall`).
    pub(super) fn fails_call(&self) -> bool {
        self.fails_call
    }

    /// The mark of the format once an error diverged it (`FormatRefusal::Diverged`): where it is
    /// the call's first format or fails the call, the call's diagnostics are held from here on.
    pub(super) fn diverge(&self) -> Self {
        if self.fails_call || self.place == 0 {
            self.call.holds.store(true, Ordering::SeqCst);
        }
        self.clone()
    }

    /// Notes that an error of the format's own writer (`AloneExact`) fails the call at the
    /// format's place: its run alone ends with it alike, so the format is not searched again
    /// (`ReportOutputs::search_formats_alone`).
    pub(super) fn fail_call(&self) {
        self.call.failed_at.fetch_min(self.place, Ordering::SeqCst);
    }

    /// The error that diverges a format of a call's shared search where a walk held its refusal
    /// (`query_bioseq::HeldRefusals`, given to the format's check by `apply_alone`).
    pub(crate) fn mark() -> anyhow::Error {
        anyhow::Error::new(DivergedMark)
    }
}

/// The error of `Diverging::mark`: what it says is never shown, as the format's check diverges
/// it (`FormatRefusal::check`).
#[derive(Debug)]
struct DivergedMark;

impl std::fmt::Display for DivergedMark {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the format's run alone decides it")
    }
}

impl std::error::Error for DivergedMark {}

/// The command of a format's run alone in a call (`ReportOutputs::search_formats_alone`), of the
/// call's `command` (a copy of it, made only for that run): every option kept, as the command
/// line of that format runs, and the search strategy written nowhere
/// (`StrategyExport::later_search`, which keeps LOSAT's refusal of it, raised where the run alone
/// raises it): the call's strategy file is its shared search's, of the same request. psiblast's
/// PSSM files (`-out_pssm`, `-out_ascii_pssm`) are the run's of the call's first format: where
/// `first` (the run alone of the first format of the search that writes the call's files), the
/// run alone writes them again from their start, numbered anew (`PssmVersions`), as that format's
/// command line writes them; any other run alone keeps none (`rerun_command`), as V1's later
/// search (`ReportOutputs::search_spans_apart`).
pub fn alone_command(command: Commands, first: bool) -> Commands {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::archive::strategy::StrategyExport;
    let command = match first {
        true => command,
        false => rerun_command(command),
    };
    match command {
        Commands::Psiblast(mut args) => {
            if first {
                args.pssm_versions = PssmVersions::default();
            }
            Commands::Psiblast(args)
        }
        Commands::Blastp(mut args) => {
            StrategyExport::later_search(&mut args.strategy);
            if first {
                args.renumber_pssm_files();
            }
            Commands::Blastp(args)
        }
        Commands::Blastn(mut args) => {
            StrategyExport::later_search(&mut args.strategy);
            Commands::Blastn(args)
        }
        Commands::Blastx(mut args) => {
            StrategyExport::later_search(&mut args.strategy);
            Commands::Blastx(args)
        }
        Commands::Tblastn(mut args) => {
            StrategyExport::later_search(&mut args.strategy);
            Commands::Tblastn(args)
        }
        Commands::Tblastx(mut args) => {
            StrategyExport::later_search(&mut args.strategy);
            Commands::Tblastx(args)
        }
        other => other,
    }
}

/// The start of the FNV-1a hash of `Streamed`.
const FNV_START: u64 = 0xcbf2_9ce4_8422_2325;

/// `hash` (FNV-1a, 64 bits) after `bytes`: the hash of a text written in pieces is that of the
/// text (`Streamed`).
fn fnv(mut hash: u64, bytes: &[u8]) -> u64 {
    for &byte in bytes {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0100_0000_01b3);
    }
    hash
}

/// The bytes of the call's diagnostics that its shared search wrote through (`HeldPosts`), by
/// their count and hash, so that no copy of them is kept: a run alone's posts are placed after
/// them where they begin with the same bytes (`rest`).
#[derive(Clone, Copy, Debug)]
struct Streamed {
    len: usize,
    hash: u64,
}

impl Default for Streamed {
    fn default() -> Self {
        Streamed {
            len: 0,
            hash: FNV_START,
        }
    }
}

impl Streamed {
    /// Notes `written`, bytes written through.
    fn note(&mut self, written: &[u8]) {
        self.len += written.len();
        self.hash = fnv(self.hash, written);
    }

    /// The posts of `posts` (a run alone's whole diagnostics) after the bytes written through,
    /// where `posts` begin with them (their count and hash); `None` where they do not: the call's
    /// diagnostics before the divergence then hold posts that the run alone does not make (a later
    /// format's writer's own lines), and its posts cannot be placed after them.
    fn rest<'p>(&self, posts: &'p [u8]) -> Option<&'p [u8]> {
        let prefix = posts.get(..self.len)?;
        (fnv(FNV_START, prefix) == self.hash).then(|| &posts[self.len..])
    }
}

/// The call's diagnostics in its shared search (`ReportOutputs::search_formats_alone`): written
/// through until the call holds them (`CallDiverging::holds`), then kept (`held`), each write as
/// its search wrote it (`Posted`).
struct HeldPosts<'d> {
    inner: &'d mut (dyn Write + Send),
    call: &'d CallDiverging,
    streamed: Streamed,
    held: Posted,
}

impl Write for HeldPosts<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.call.holds.load(Ordering::SeqCst) {
            self.held.note(buf);
            return Ok(buf.len());
        }
        let written = self.inner.write(buf)?;
        self.streamed.note(&buf[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// The call's observer in its shared search (`ReportOutputs::search_formats_alone`): every event
/// passed on, the events of each format's rows and headings counted by its place (`counts`), which
/// a diverged format's run alone skips (`AloneObserver`), and the search's own events (its
/// queries' statistics, subjects, rounds: no format's) counted (`shared`), which the runs alone
/// give the observer after those (`Given`). A count, not the bytes written: a held run (BLASTX's
/// `blast_xml::HeldFormats`) gives its events before its bytes reach their sinks, and drops a
/// diverged format's bytes with the hold.
struct CountedObserver<'o> {
    observer: &'o mut (dyn FormatObserver + Send),
    counts: Vec<usize>,
    shared: usize,
}

impl CountedObserver<'_> {
    fn count(&mut self, format: usize) {
        if let Some(count) = self.counts.get_mut(format) {
            *count += 1;
        }
    }
}

impl FormatObserver for CountedObserver<'_> {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.count(format);
        self.observer.hsp_begin(format, hsp);
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        self.count(format);
        self.observer.hsp_end(format, hsp);
    }

    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        self.count(format);
        self.observer.subject_begin(format, first_hsp);
    }

    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        self.count(format);
        self.observer.subject_end(format, first_hsp);
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.shared += 1;
        self.observer.query_stats(q_idx, stats);
    }

    fn queries_begin(&mut self) {
        self.shared += 1;
        self.observer.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.shared += 1;
        self.observer.batch_extensions(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>) {
        self.shared += 1;
        self.observer.database_subjects(subjects);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.shared += 1;
        self.observer.found_subjects(subjects);
    }

    fn wants_subject_scores(&self) -> bool {
        self.observer.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        self.shared += 1;
        self.observer.subject_scores(scores);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.shared += 1;
        self.observer.pssm_query(query);
    }

    fn round_begin(&mut self, query: usize, round: u32) {
        self.shared += 1;
        self.observer.round_begin(query, round);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.shared += 1;
        self.observer.rounds_converged(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<u32>) {
        self.shared += 1;
        self.observer.phi_occurrences(occurrences);
    }
}

/// The observer of a diverged format's run alone (`ReportOutputs::search_formats_alone`): the
/// events of its rows and headings after the `skip` that the shared search gave of the format
/// (`CountedObserver`), at the format's place in the call, and the search's own events (no
/// format's) after the `shared` that the call's searches gave (`Given`), counted in `passed`: a
/// run alone is a search of the call's search group, whose own events are the call's, so each
/// comes once, from the search that gives it first (the shared search, else a run alone where the
/// shared search ended at an error of its own).
struct AloneObserver<'o> {
    observer: &'o mut (dyn FormatObserver + Send),
    place: usize,
    skip: usize,
    shared: usize,
    passed: usize,
}

impl AloneObserver<'_> {
    /// Whether this event of the run alone comes after those that the shared search gave (the
    /// count of those left goes down).
    fn past(&mut self) -> bool {
        match self.skip {
            0 => true,
            _ => {
                self.skip -= 1;
                false
            }
        }
    }

    /// Whether this event of the search's own comes after those that the call's searches gave
    /// (`shared`, which goes down; else it is counted in `passed`).
    fn passes(&mut self) -> bool {
        match self.shared {
            0 => {
                self.passed += 1;
                true
            }
            _ => {
                self.shared -= 1;
                false
            }
        }
    }
}

impl FormatObserver for AloneObserver<'_> {
    fn hsp_begin(&mut self, _format: usize, hsp: HspIndex) {
        if self.past() {
            self.observer.hsp_begin(self.place, hsp);
        }
    }

    fn hsp_end(&mut self, _format: usize, hsp: HspIndex) {
        if self.past() {
            self.observer.hsp_end(self.place, hsp);
        }
    }

    fn subject_begin(&mut self, _format: usize, first_hsp: HspIndex) {
        if self.past() {
            self.observer.subject_begin(self.place, first_hsp);
        }
    }

    fn subject_end(&mut self, _format: usize, first_hsp: HspIndex) {
        if self.past() {
            self.observer.subject_end(self.place, first_hsp);
        }
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        if self.passes() {
            self.observer.query_stats(q_idx, stats);
        }
    }

    fn queries_begin(&mut self) {
        if self.passes() {
            self.observer.queries_begin();
        }
    }

    fn batch_extensions(&mut self, extensions: i32) {
        if self.passes() {
            self.observer.batch_extensions(extensions);
        }
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>) {
        if self.passes() {
            self.observer.database_subjects(subjects);
        }
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        if self.passes() {
            self.observer.found_subjects(subjects);
        }
    }

    fn wants_subject_scores(&self) -> bool {
        self.observer.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        if self.passes() {
            self.observer.subject_scores(scores);
        }
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        if self.passes() {
            self.observer.pssm_query(query);
        }
    }

    fn round_begin(&mut self, query: usize, round: u32) {
        if self.passes() {
            self.observer.round_begin(query, round);
        }
    }

    fn rounds_converged(&mut self, query: usize) {
        if self.passes() {
            self.observer.rounds_converged(query);
        }
    }

    fn phi_occurrences(&mut self, occurrences: Vec<u32>) {
        if self.passes() {
            self.observer.phi_occurrences(occurrences);
        }
    }
}

/// What the call's searches gave of its search's own (no format's) of the call's hit list (`lists`,
/// `ReportOutputs::hits`) and of its observer's events (`events`, `AloneObserver`), so far
/// (`ReportOutputs::search_formats_alone`): a run alone gives only those after these, so that each
/// comes once where the shared search ended at an error of its own before giving them all (K10's
/// archive bail, K12's prefetch limit, TX17's outfmt 17), and none where it gave them all.
#[derive(Clone, Copy, Debug, Default)]
struct Given {
    lists: usize,
    events: usize,
}

/// The hit list of a run alone (`ReportOutputs::search_formats_alone`): the lists after the `skip`
/// that the call's searches gave (`Given::lists`) are handed on and counted (`passed`).
struct PassedLists {
    skip: usize,
    passed: usize,
}

impl PassedLists {
    /// Hands `list` on to `hits` where it comes after those given.
    fn pass(&mut self, list: Arc<Vec<crate::report::PairwiseHit>>, hits: &mut HitsSink<'_>) {
        match self.skip {
            0 => {
                self.passed += 1;
                hits(list);
            }
            _ => self.skip -= 1,
        }
    }
}

/// A format of a call while its shared search runs (`ReportOutputs::search_formats_alone`): its
/// `-outfmt` value, its sink (`SharedSink`) and its refusal.
struct SharedFormat<'f, 'a> {
    outfmt: &'a [u8],
    sink: SharedSink<'f, 'a>,
    refusal: FormatRefusal,
}

/// The sink of a format of a call while its shared search runs (`SharedFormat`): its writer
/// counted (`Writer`, and `Files`'s master file) with the receiver of its side files counted
/// (`Files`), or its file (`File`), which its run alone writes anew.
enum SharedSink<'f, 'a> {
    Writer(
        CountingWriter<&'f mut (dyn Write + Send + 'a)>,
        Option<(crate::report::blast_xml2::SideFileSink, Arc<AtomicUsize>)>,
    ),
    File(&'a std::path::Path),
}

/// What the shared search wrote of a format whose refusal is the caller's
/// (`ReportOutputs::search_formats_alone`): the refusal's kind (`fails_call`), the bytes `written`,
/// the side files `given` and the events of its rows and headings (`CountedObserver`).
#[derive(Clone, Copy, Debug)]
struct Spliced {
    fails_call: bool,
    written: u64,
    given: usize,
    events: usize,
}

/// What a format's place in a call is after the call's shared search
/// (`ReportOutputs::search_formats_alone`).
enum Shared {
    /// Its shared search wrote it: whole, where the search ended well.
    Written(Spliced),
    /// The shared search cannot serve it: its run alone decides it, after what the shared search
    /// wrote of it.
    Diverged(Spliced),
    /// Its refusal as the shared search left it: a refusal made before the call, one of the
    /// format's own errors (`AloneExact`), or the stop of a joined archive (`joined_ends`).
    Kept(FormatRefusal),
}

/// What the shared search of `ReportOutputs::search_formats_alone` left: its result, each
/// format's place after it, the bytes of the call's diagnostics written through, the posts held,
/// the place of the format whose own error failed the call (`Diverging::fail_call`), and what it
/// gave of the search's own (`Given`).
struct SharedEnd {
    result: anyhow::Result<()>,
    shared: Vec<Shared>,
    streamed: Streamed,
    held: Posted,
    failed_at: Option<usize>,
    given: Given,
}

/// The run alone of a diverged format (`ReportOutputs::search_formats_alone`): its result and its
/// posts.
struct AloneRun {
    result: anyhow::Result<()>,
    posts: Posted,
}

impl<'a> ReportOutputs<'a> {
    /// The search of a call's formats (`run(None, outputs)`: the caller's search, of the call's
    /// command, into these outputs), in which each format that the call's shared search cannot
    /// serve takes its run alone (`run(Some(place), outputs)`: the caller's search of the call's
    /// command for that run, `alone_command`, into the outputs of the format alone), so that its
    /// bytes, posts and error are that run's (line RG-XT item X7-2h, PLAN_X72H rules 2 and 3).
    /// The owner of every format's run alone in a call (with the joined archive's, `rerun_archives`,
    /// and V1's later search, `search_spans_apart`): the library's searches (`api::run`) and LOSAT
    /// Web's (`web/adapter` `search`) call it. A call of one format and no other search is the
    /// command line's run: `run(None, self)`, as is a call one of whose sinks a run alone cannot go
    /// on (`diverges`).
    ///
    /// 1. The shared search: each format whose refusal is the caller's (`FailsCall`,
    ///    `FailsAlone`) diverges at an error (`FormatRefusal::Diverges`): it writes no more and the
    ///    search goes on for the others. Its bytes, side files and events are counted, and the
    ///    call's diagnostics are written through until its first format or a format that fails the
    ///    call diverges, then held (`HeldPosts`). An error of the format's own writer, with which
    ///    its run alone ends alike (`AloneExact`), does not diverge it: it fails the call at the
    ///    format's place, or the format alone, at once. An error of the shared search itself (no
    ///    format's check gives one back) diverges every format that it did not refuse.
    /// 2. The formats that fail the call, in their order (before the format whose own error failed
    ///    the call, where one did), each in its run alone: the first whose run alone fails gives
    ///    the call's error, else the own error that failed it. The call's diagnostics are then what
    ///    the shared search wrote through and, where the failing run alone is the call's first
    ///    format's, its posts after those bytes (as its command line's standard error), else the
    ///    posts that the shared search held.
    /// 3. Else the formats that fail alone, in their order, each in its run alone, which writes
    ///    the format or refuses it (`FormatRefusal::Refused`); the call's diagnostics are the first
    ///    format's run alone's posts after what was written through, where it diverged, and the
    ///    held posts that it did not make (`new_posts`), else the held posts; each later diverged
    ///    format's posts are its receiver's (`later_warnings`; none in a later search, whose formats
    ///    write their queries' warnings there themselves), its `-html` posts the call's
    ///    (`html_posts`).
    ///
    /// A run alone writes the format to its sink after the bytes that the shared search wrote
    /// (`SkippingWriter`; the side files of outfmt 13 and 14 after those given; a `File` sink's
    /// file anew) and gives the call's observer the events of its rows after those that the shared
    /// search gave, at the format's place (`AloneObserver`). The call's hit list and the search's
    /// own events are the shared search's: a run alone, of the same search group, gives only those
    /// after the ones that the call's searches gave (`Given`), where the shared search ended at an
    /// error of its own before it gave them all.
    pub fn search_formats_alone(
        &mut self,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        if !self.diverges() {
            return run(None, self);
        }
        let SharedEnd {
            result,
            mut shared,
            streamed,
            held,
            failed_at,
            given,
        } = self.shared_search(run);
        let failed = match (result, failed_at) {
            (Ok(()), _) => None,
            // A format's own error failed the call at its place: only the formats before it that
            // fail the call can come before it.
            (Err(error), Some(at)) => Some((at, error)),
            // The shared search's own error: every format that it did not refuse diverges, after
            // what the search wrote of it.
            (Err(error), None) => {
                let mut any = false;
                for state in shared.iter_mut() {
                    if let Shared::Written(spliced) = *state {
                        *state = Shared::Diverged(spliced);
                    }
                    any |= matches!(state, Shared::Diverged(_));
                }
                if !any {
                    self.take_shared(shared);
                    return Err(error);
                }
                None
            }
        };
        self.end_alone(shared, run, (streamed, held, given), failed)
    }

    /// Whether the formats of these outputs diverge in their search
    /// (`search_formats_alone`): a call of several formats, or one search of several of a call
    /// (`other_outfmts`), with a format whose refusal is the caller's, whose every sink a run alone
    /// can go on: after the bytes written (`Writer` and `Files`: the library's and LOSAT Web's), or
    /// written anew (`File`), where no other format's sink names that file
    /// (`local_blast::kept_key`: the sinks of one name share it, `KeptFile::of`).
    fn diverges(&self) -> bool {
        let shapes = (self.formats.len() > 1 || !self.other_outfmts.is_empty())
            && self.formats.iter().any(|format| {
                matches!(
                    format.refusal,
                    FormatRefusal::FailsCall | FormatRefusal::FailsAlone
                )
            })
            && self.formats.iter().all(|format| {
                matches!(
                    format.sink,
                    OutputSink::Writer(_) | OutputSink::Files(..) | OutputSink::File(_)
                )
            });
        if !shapes {
            return false;
        }
        let files: Vec<std::path::PathBuf> = self
            .formats
            .iter()
            .filter_map(|format| match format.sink {
                OutputSink::File(path) => Some(super::local_blast::kept_key(path)),
                _ => None,
            })
            .collect();
        files
            .iter()
            .enumerate()
            .all(|(at, file)| !files[..at].contains(file))
    }

    /// The shared search of `search_formats_alone` (`SharedEnd`).
    fn shared_search(
        &mut self,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> SharedEnd {
        let call_state = Arc::new(CallDiverging::default());
        let ReportOutputs {
            other_outfmts,
            formats,
            diagnostics,
            later_warnings,
            hits,
            observer,
            html_posts,
        } = self;
        let mut kinds: Vec<Option<bool>> = Vec::with_capacity(formats.len());
        let mut parts: Vec<SharedFormat<'_, 'a>> = Vec::with_capacity(formats.len());
        for (place, format) in formats.iter_mut().enumerate() {
            let kind = match format.refusal {
                FormatRefusal::FailsCall => Some(true),
                FormatRefusal::FailsAlone => Some(false),
                _ => None,
            };
            let refusal = match kind {
                Some(fails_call) => FormatRefusal::Diverges(Diverging {
                    call: call_state.clone(),
                    place,
                    fails_call,
                }),
                None => std::mem::take(&mut format.refusal),
            };
            kinds.push(kind);
            let outfmt = format.outfmt;
            let sink = match &mut format.sink {
                OutputSink::Writer(writer) => {
                    SharedSink::Writer(CountingWriter::new(&mut **writer), None)
                }
                OutputSink::Files(writer, side) => {
                    let given = Arc::new(AtomicUsize::new(0));
                    SharedSink::Writer(
                        CountingWriter::new(&mut **writer),
                        Some((side.counting(given.clone()), given)),
                    )
                }
                OutputSink::File(path) => SharedSink::File(*path),
                _ => unreachable!("a call that diverges has these sinks only (`diverges`)"),
            };
            parts.push(SharedFormat {
                outfmt,
                sink,
                refusal,
            });
        }
        let mut posts = HeldPosts {
            inner: &mut **diagnostics,
            call: &call_state,
            streamed: Streamed::default(),
            held: Posted::default(),
        };
        let mut counted = observer.as_deref_mut().map(|observer| CountedObserver {
            observer,
            counts: vec![0; parts.len()],
            shared: 0,
        });
        // The hit lists given, which a run alone gives after (`Given::lists`).
        let mut lists = 0;
        let mut counted_hits = hits.as_deref_mut().map(|hits| {
            let lists = &mut lists;
            move |list| {
                *lists += 1;
                hits(list);
            }
        });
        let (result, refusals) = {
            let mut view = ReportOutputs {
                other_outfmts: *other_outfmts,
                formats: parts
                    .iter_mut()
                    .map(|part| FormatOutput {
                        outfmt: part.outfmt,
                        sink: match &mut part.sink {
                            SharedSink::Writer(writer, Some((side, _))) => {
                                OutputSink::Files(writer, side.clone())
                            }
                            SharedSink::Writer(writer, None) => OutputSink::Writer(writer),
                            SharedSink::File(path) => OutputSink::File(*path),
                        },
                        refusal: std::mem::take(&mut part.refusal),
                    })
                    .collect(),
                diagnostics: &mut posts,
                later_warnings: later_warnings.as_deref_mut(),
                hits: counted_hits.as_mut().map(|hits| hits as &mut HitsSink<'_>),
                observer: counted
                    .as_mut()
                    .map(|counted| counted as &mut (dyn FormatObserver + Send)),
                html_posts: html_posts
                    .as_deref_mut()
                    .map(|posts| posts as &mut (dyn Write + Send)),
            };
            let result = run(None, &mut view);
            (result, view.into_refusals())
        };
        drop(counted_hits);
        let (events, shared_events) = counted.map_or_else(
            || (vec![0; parts.len()], 0),
            |counted| (counted.counts, counted.shared),
        );
        let shared = parts
            .iter()
            .zip(kinds)
            .zip(refusals)
            .zip(events)
            .map(|(((part, kind), refusal), events)| {
                let (written, given) = match &part.sink {
                    SharedSink::Writer(writer, side) => (
                        writer.written(),
                        side.as_ref()
                            .map_or(0, |(_, given)| given.load(Ordering::SeqCst)),
                    ),
                    SharedSink::File(_) => (0, 0),
                };
                let spliced = |fails_call| Spliced {
                    fails_call,
                    written,
                    given,
                    events,
                };
                match (kind, refusal) {
                    (Some(fails_call), FormatRefusal::Diverged(_)) => {
                        Shared::Diverged(spliced(fails_call))
                    }
                    (Some(fails_call), FormatRefusal::Diverges(_)) => {
                        Shared::Written(spliced(fails_call))
                    }
                    (_, refusal) => Shared::Kept(refusal),
                }
            })
            .collect();
        let HeldPosts { streamed, held, .. } = posts;
        SharedEnd {
            result,
            shared,
            streamed,
            held,
            failed_at: call_state.failed_at(),
            given: Given {
                lists,
                events: shared_events,
            },
        }
    }

    /// Gives each format its refusal after the call (`search_formats_alone`): the caller's where
    /// it was written (by the shared search or its run alone), its kept refusal else; the error of
    /// a format's run alone that fails alone is given to its check after this (`end_alone`).
    fn take_shared(&mut self, shared: Vec<Shared>) {
        for (format, state) in self.formats.iter_mut().zip(shared) {
            format.refusal = match state {
                Shared::Written(spliced) | Shared::Diverged(spliced) => match spliced.fails_call {
                    true => FormatRefusal::FailsCall,
                    false => FormatRefusal::FailsAlone,
                },
                Shared::Kept(refusal) => refusal,
            };
        }
    }

    /// Steps 2 and 3 of `search_formats_alone`, after the shared search: `streamed` bytes of the
    /// call's diagnostics written through, `held` the posts held after them, `given` what the
    /// shared search gave of the search's own; `failed`: the place of the format whose own error
    /// failed the call, and that error.
    fn end_alone(
        &mut self,
        shared: Vec<Shared>,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
        (streamed, held, mut given): (Streamed, Posted, Given),
        failed: Option<(usize, anyhow::Error)>,
    ) -> anyhow::Result<()> {
        let diverged = |shared: &[Shared], call: bool| -> Vec<usize> {
            (0..shared.len())
                .filter(|&place| {
                    matches!(shared[place], Shared::Diverged(spliced) if spliced.fails_call == call)
                })
                .collect()
        };
        // 2. The formats that fail the call, in their order, before the place of the own error
        // that failed it.
        let before = failed.as_ref().map_or(usize::MAX, |&(at, _)| at);
        let mut posts: Vec<Option<AloneRun>> = (0..shared.len()).map(|_| None).collect();
        for place in diverged(&shared, true)
            .into_iter()
            .take_while(|&place| place < before)
        {
            let alone = self.run_alone(place, &shared[place], &mut given, run);
            if let Err(error) = alone.result {
                // The call's error, with the first format's run alone's posts after what was
                // written through (its command line's standard error), else the held posts.
                let rest = match place {
                    0 => streamed.rest(&alone.posts.bytes),
                    _ => None,
                };
                let written = self
                    .diagnostics
                    .write_all(rest.unwrap_or(held.bytes.as_slice()));
                self.take_shared(shared);
                written?;
                return Err(error);
            }
            posts[place] = Some(alone);
        }
        if let Some((_, error)) = failed {
            let written = self.diagnostics.write_all(&held.bytes);
            self.take_shared(shared);
            written?;
            return Err(error);
        }
        // 3. The formats that fail alone, in their order.
        let mut refused: Vec<Option<anyhow::Error>> = (0..shared.len()).map(|_| None).collect();
        for place in diverged(&shared, false) {
            let mut alone = self.run_alone(place, &shared[place], &mut given, run);
            refused[place] = std::mem::replace(&mut alone.result, Ok(())).err();
            posts[place] = Some(alone);
        }
        self.take_shared(shared);
        for (format, error) in self.formats.iter_mut().zip(refused) {
            if let Some(error) = error {
                format.refusal.check(Err(error))?;
            }
        }
        self.alone_posts(posts, streamed, held)
    }

    /// The posts of step 3 of `search_formats_alone`: the call's diagnostics after what was
    /// written through (`streamed`) and each later format's receiver, of the runs alone `posts`
    /// (by place) and the posts `held`.
    fn alone_posts(
        &mut self,
        mut posts: Vec<Option<AloneRun>>,
        streamed: Streamed,
        held: Posted,
    ) -> anyhow::Result<()> {
        match posts.first_mut().and_then(Option::take) {
            Some(first) => match streamed.rest(&first.posts.bytes) {
                Some(rest) => {
                    self.diagnostics.write_all(rest)?;
                    self.diagnostics
                        .write_all(&new_posts(&first.posts, &held))?;
                }
                None => self.diagnostics.write_all(&held.bytes)?,
            },
            None => self.diagnostics.write_all(&held.bytes)?,
        }
        if self.later_search() {
            return Ok(());
        }
        if let Some(receivers) = self.later_warnings.as_deref_mut() {
            for (receiver, alone) in receivers.iter_mut().zip(posts) {
                if let Some(alone) = alone {
                    *receiver = alone.posts.bytes;
                }
            }
        }
        Ok(())
    }

    /// The run alone of the diverged format at `place` (`search_formats_alone`, `state` its
    /// `Shared::Diverged`): the format alone (no other format, `FailsCall`), its sink of its kind
    /// after what the shared search wrote, the call's observer at its place after the events that
    /// the shared search gave of the format (`AloneObserver`), the call's hit list and the
    /// search's own events after those that the call's searches gave (`given`, which it moves on),
    /// its posts apart (`AloneRun::posts`).
    /// In a later search of the call (`later_search`) it runs as a later format (its queries'
    /// warnings to its receiver, which it writes anew, or nowhere) with its `-html` posts given to
    /// the call's.
    fn run_alone(
        &mut self,
        place: usize,
        state: &Shared,
        given: &mut Given,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> AloneRun {
        let Shared::Diverged(spliced) = *state else {
            unreachable!("a diverged format's run alone")
        };
        let later_search = self.later_search();
        let ReportOutputs {
            formats,
            later_warnings,
            hits,
            observer,
            html_posts,
            ..
        } = self;
        let format = &mut formats[place];
        let (writer, side, file) = match &mut format.sink {
            OutputSink::Writer(writer) => (Some(&mut **writer), None, None),
            OutputSink::Files(writer, side) => (
                Some(&mut **writer),
                Some(side.skipping(spliced.given)),
                None,
            ),
            OutputSink::File(path) => (None, None, Some(*path)),
            _ => unreachable!("a call that diverges has these sinks only (`diverges`)"),
        };
        let mut skipping = writer.map(|writer| SkippingWriter::new(writer, spliced.written));
        let sink = match (skipping.as_mut(), side, file) {
            (Some(writer), Some(side), _) => OutputSink::Files(writer, side),
            (Some(writer), None, _) => OutputSink::Writer(writer),
            (None, _, Some(path)) => OutputSink::File(path),
            (None, _, None) => unreachable!("every sink is kept (`diverges`)"),
        };
        let mut placed = observer.as_deref_mut().map(|observer| AloneObserver {
            observer,
            place,
            skip: spliced.events,
            shared: given.events,
            passed: 0,
        });
        let mut lists = PassedLists {
            skip: given.lists,
            passed: 0,
        };
        // A later search's format writes its queries' warnings to its receiver anew.
        let mut receiver = match later_search {
            true => later_warnings
                .as_deref_mut()
                .and_then(|receivers| receivers.get_mut(place..=place)),
            false => None,
        };
        if let Some(receiver) = receiver.as_deref_mut() {
            receiver[0].clear();
        }
        let mut alone_posts = Posted::default();
        let mut later_posts = Vec::new();
        let result = {
            let mut on_hits = hits.as_deref_mut().map(|hits| {
                let lists = &mut lists;
                move |list| lists.pass(list, &mut *hits)
            });
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                formats: vec![FormatOutput {
                    outfmt: format.outfmt,
                    sink,
                    refusal: FormatRefusal::FailsCall,
                }],
                diagnostics: &mut alone_posts,
                later_warnings: receiver,
                hits: on_hits.as_mut().map(|hits| hits as &mut HitsSink<'_>),
                observer: placed
                    .as_mut()
                    .map(|placed| placed as &mut (dyn FormatObserver + Send)),
                html_posts: later_search.then_some(&mut later_posts as &mut (dyn Write + Send)),
            };
            run(Some(place), &mut outputs)
        };
        given.lists += lists.passed;
        given.events += placed.map_or(0, |placed| placed.passed);
        let posted = match html_posts.as_deref_mut() {
            Some(posts) if !later_posts.is_empty() => posts.write_all(&later_posts),
            _ => Ok(()),
        };
        AloneRun {
            result: result.and(posted.map_err(anyhow::Error::from)),
            posts: alone_posts,
        }
    }
}

// The split of the scope spans (line RG-XT item X7-2h V1).

/// The place of a format in a call whose formats are searched apart (`FormatRefusal::FailsCallAt`)
/// and the errors that the checks of the call's formats failed the call with, each noted with its
/// format's place (`CallPlace::note`). One pointer, so that a refusal keeps the size of its error
/// and tag.
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct CallPlace(std::sync::Arc<PlacedFormat>);

/// What a `CallPlace` points to.
#[derive(Debug)]
struct PlacedFormat {
    place: usize,
    failed: CallFailures,
}

/// The errors with which the checks of a call's formats failed it (`CallPlace`): each error's
/// object, by its address and text, and its format's place in the call.
type CallFailures = std::sync::Arc<std::sync::Mutex<Vec<(usize, String, usize)>>>;

impl CallPlace {
    /// Notes that `error` fails the call at this format's place.
    pub(super) fn note(&self, error: &anyhow::Error) {
        let cause: &(dyn std::error::Error + 'static) = &**error;
        let mut failed = self
            .0
            .failed
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        // An error whose object took the place of a dropped one replaces its note.
        failed.retain(|(at, ..)| *at != error_address(cause));
        failed.push((error_address(cause), cause.to_string(), self.0.place));
    }

    /// The place of the format whose check failed the call with `error` (`note`; the error, or a
    /// cause of it that a context wraps), `None` for an error that no format's check gave.
    fn of(failed: &CallFailures, error: &anyhow::Error) -> Option<usize> {
        let failed = failed
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        error.chain().find_map(|cause| {
            failed
                .iter()
                .find(|(at, text, _)| *at == error_address(cause) && *text == cause.to_string())
                .map(|&(.., place)| place)
        })
    }
}

/// The address of the error object `error` (in its allocation, which stays where the
/// `anyhow::Error` that holds it moves).
fn error_address(error: &(dyn std::error::Error + 'static)) -> usize {
    (error as *const dyn std::error::Error).cast::<()>() as usize
}

/// The posts of `later` (a later search's diagnostics, `ReportOutputs::search_apart`) that do
/// not repeat a post of `first` (the first search's), whole (`Posted::posts`: a post of several
/// lines is one): each post of `first` matches one repeat of it, so a post that the later search
/// makes more often than the first keeps the rest, and a post that shares lines with one of the
/// first's but is not it (the title post of another title) stays whole.
pub(super) fn new_posts(first: &Posted, later: &Posted) -> Vec<u8> {
    let mut repeats: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
    for post in first.posts() {
        *repeats.entry(post).or_default() += 1;
    }
    let mut posts = Vec::new();
    for post in later.posts() {
        match repeats.get_mut(post).filter(|count| **count > 0) {
            Some(count) => *count -= 1,
            None => posts.extend_from_slice(post),
        }
    }
    posts
}

/// A search's diagnostics as `ReportOutputs::search_apart` compares them (`new_posts`): what the
/// search wrote, and where each of its writes that ended a line ended (a post is written whole,
/// or in pieces of a line; `diag_log::Posts::write`).
#[derive(Default)]
pub(super) struct Posted {
    bytes: Vec<u8>,
    ends: Vec<usize>,
}

impl Posted {
    /// Notes `written`, the bytes of one write.
    fn note(&mut self, written: &[u8]) {
        self.bytes.extend_from_slice(written);
        if written.ends_with(b"\n") {
            self.ends.push(self.bytes.len());
        }
    }

    /// The posts, in their order: a write that ends a line ends a post, and a line that starts
    /// with a post's header (`diag_log::severity_header`: `Warning: `, `Error: `, `Critical: `)
    /// starts one, but where it follows the line of a replaced byte (`Bad char [0x..] in string at
    /// ..`), whose post's string it is (`serial::encoder::ReplacedChar::message`). Lines end at
    /// `\n` (a last line without one is a line).
    fn posts(&self) -> Vec<&[u8]> {
        let mut posts = Vec::new();
        let (mut start, mut at, mut ends) = (0, 0, self.ends.iter().peekable());
        let mut previous: &[u8] = b"";
        for line in self.bytes.split_inclusive(|&byte| byte == b'\n') {
            let ended = ends.next_if_eq(&&at).is_some();
            let header = crate::report::diag_log::severity_header(line).is_some()
                && !previous.starts_with(b"Bad char [0x");
            if at > start && (ended || header) {
                posts.push(&self.bytes[start..at]);
                start = at;
            }
            at += line.len();
            previous = line;
        }
        if at > start {
            posts.push(&self.bytes[start..at]);
        }
        posts
    }
}

impl Write for Posted {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.note(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The formats that fail the call (`FormatRefusal::FailsCall`) in both searches of
/// `ReportOutputs::search_apart`: each one's place in the call goes into its search
/// (`FormatRefusal::FailsCallAt`), and the errors with which their checks fail the call are noted
/// by place (`failed`), so that the call fails with the error of the lowest place, as one
/// search's `query_bioseq::per_format` (a refusal before the round's reports before one after
/// them). `lowest_later`: the lowest place of such a format of the later search. A call whose
/// later search has none (LOSAT Web's, whose own format fails the call and is the first) or
/// whose first search has none has no `SpanCalls`: its searches see their refusals as they are.
struct SpanCalls {
    failed: CallFailures,
    lowest_later: usize,
}

impl SpanCalls {
    /// The `SpanCalls` of `formats`, whose span is `run_span` (that of the first format the first
    /// search's), where both searches have a format that fails the call.
    fn of(formats: &[FormatOutput<'_>], run_span: &[bool]) -> Option<Self> {
        let fails_call = |at: &usize| formats[*at].refusal.fails_call();
        let mut places = (0..formats.len()).filter(fails_call);
        places.clone().find(|&at| run_span[at] == run_span[0])?;
        let lowest_later = places.find(|&at| run_span[at] != run_span[0])?;
        Some(Self {
            failed: CallFailures::default(),
            lowest_later,
        })
    }

    /// The refusal of the format at `place` of the call in its search: `FailsCallAt` for
    /// `FailsCall` where `calls` notes the errors, else `refusal`.
    fn refusal(calls: Option<&Self>, place: usize, refusal: FormatRefusal) -> FormatRefusal {
        match (calls, refusal) {
            (Some(calls), FormatRefusal::FailsCall) => {
                FormatRefusal::FailsCallAt(CallPlace(std::sync::Arc::new(PlacedFormat {
                    place,
                    failed: calls.failed.clone(),
                })))
            }
            (_, refusal) => refusal,
        }
    }

    /// The order of the call's error `error`: whether it comes after the round's reports, and its
    /// format's place; `None` for an error that no format's check gave.
    fn key(&self, error: &anyhow::Error) -> Option<(bool, usize)> {
        let place = CallPlace::of(&self.failed, error)?;
        Some((
            error.is::<crate::report::query_bioseq::AfterRoundReport>(),
            place,
        ))
    }

    /// Whether a format of the later search that fails the call may come before the first
    /// search's error of order `key`.
    fn later_before(&self, key: (bool, usize)) -> bool {
        (false, self.lowest_later) < key
    }
}

/// The diagnostics of the first search of `ReportOutputs::search_apart`: the call's, and a copy
/// of what that search writes there, which the later search's repeats match (`new_posts`).
struct Copied<'a> {
    inner: &'a mut (dyn Write + Send),
    copy: &'a mut Posted,
}

impl Write for Copied<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(buf)?;
        self.copy.note(&buf[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// The observer of the search of the formats of one batch's scope in
/// `ReportOutputs::search_apart`: the events of its format `i` are those of the call's format
/// `places[i]`.
struct PlacedObserver<'a> {
    observer: &'a mut (dyn FormatObserver + Send),
    places: &'a [usize],
}

impl PlacedObserver<'_> {
    fn place(&self, format: usize) -> usize {
        self.places.get(format).copied().unwrap_or(format)
    }
}

impl FormatObserver for PlacedObserver<'_> {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        let format = self.place(format);
        self.observer.hsp_begin(format, hsp);
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        let format = self.place(format);
        self.observer.hsp_end(format, hsp);
    }

    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        let format = self.place(format);
        self.observer.subject_begin(format, first_hsp);
    }

    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        let format = self.place(format);
        self.observer.subject_end(format, first_hsp);
    }

    fn query_stats(&mut self, q_idx: usize, stats: XmlStats) {
        self.observer.query_stats(q_idx, stats);
    }

    fn queries_begin(&mut self) {
        self.observer.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.observer.batch_extensions(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>) {
        self.observer.database_subjects(subjects);
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        self.observer.found_subjects(subjects);
    }

    fn wants_subject_scores(&self) -> bool {
        self.observer.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        self.observer.subject_scores(scores);
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        self.observer.pssm_query(query);
    }

    fn round_begin(&mut self, query: usize, round: u32) {
        self.observer.round_begin(query, round);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.observer.rounds_converged(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<u32>) {
        self.observer.phi_occurrences(occurrences);
    }
}

impl ReportOutputs<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (cited at
    // `query_batch::QueryScopeSpan`): NCBI's formatter empties its scope after each query batch,
    // but in outfmt 5, whose scope holds every batch's queries.
    /// A database search of these outputs (each program's `run_local_database`): `search` runs the
    /// program with its arguments `args` (the call's, with its settings) and outputs. Where the
    /// formats have both scope spans (outfmt 5, whose scope NCBI keeps for the run, beside a
    /// format whose scope holds one batch, `query_batch::outfmts_have_both_spans`) and `apart` of
    /// the arguments (the program's `query_batch::BatchCount::later_batch_meets_earlier`: a later
    /// batch reads a record that meets an earlier batch's), the formats of each span are searched
    /// apart (`search_apart`), as each one's command line alone reads its queries (line RG-XT item
    /// X7-2h V1), the later search with the arguments that `later` makes of a copy (its search
    /// strategy written nowhere, `StrategyExport::nowhere`, and no PSSM file kept). Else one
    /// search, as before: the arguments are not copied, and `apart` is not asked of a call
    /// without both spans.
    pub(crate) fn search_spans_apart<A: Clone>(
        &mut self,
        args: A,
        apart: impl FnOnce(&A) -> bool,
        later: impl FnOnce(&mut A),
        mut search: impl FnMut(A, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        if self.formats.len() < 2
            || !crate::blastinput::query_batch::outfmts_have_both_spans(
                self.formats.iter().map(|format| format.outfmt),
            )
            || !apart(&args)
        {
            return search(args, self);
        }
        let mut later_args = args.clone();
        later(&mut later_args);
        let mut searches = [Some(args), Some(later_args)];
        // The files of the call are kept across its searches (`KeptFile`).
        self.with_kept_files(|outputs| {
            outputs.search_apart(&mut |at: usize, outputs: &mut ReportOutputs<'_>| {
                let args = searches[at].take().expect("each search runs once");
                search(args, outputs)
            })
        })
    }

    /// `search_spans_apart`'s two searches, one of the formats of each span. The search of the
    /// call's first format has the call's diagnostics; the other is a later search of the call
    /// (`later_search`: its `-html` posts kept apart, `html_posts`, and its formats' queries'
    /// warnings going to their receivers, `later_warnings`, or nowhere), whose diagnostics repeat
    /// the first's but for the posts that only its formats make (a later format's writer's own
    /// lines, the archive's posts where it has no receiver): those follow the first search's in
    /// the call's diagnostics, each post of the first search's matching one repeat (`new_posts`),
    /// then its `-html` posts. The hit list and the observer's events, each query's statistics
    /// among them (`FormatObserver::query_stats`), are those of the search of the formats of one
    /// batch's scope, whose rows they mark. Each format's refusal is its own search's. The search
    /// of the call's first format runs first. The call fails with the error of the formats' lowest
    /// place that fails it, as one search's (`query_bioseq::per_format`: a refusal before the
    /// round's reports before one after them), of its two searches (`SpanCalls`): an error of the
    /// first search where no format of the later one that fails the call comes before it (the
    /// later search does not run then), else the later search runs too and its error is the
    /// call's where it comes before; an error that no format's check gave (the run's) is the
    /// call's where it comes first.
    pub(super) fn search_apart(
        &mut self,
        search: &mut dyn FnMut(usize, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let run_span: Vec<bool> = self
            .formats
            .iter()
            .map(|format| crate::blastinput::query_batch::outfmts_have_xml([format.outfmt]))
            .collect();
        let calls = SpanCalls::of(&self.formats, &run_span);
        let ReportOutputs {
            other_outfmts,
            formats,
            diagnostics,
            later_warnings,
            hits,
            observer,
            html_posts,
        } = self;
        // The first search's diagnostics, and the later search's diagnostics and `-html` posts.
        let mut first_copy = Posted::default();
        let (mut later_lines, mut later_posts) = (Posted::default(), Vec::new());
        // The first search's error, which a format of the later search may come before.
        let mut first_failed: Option<((bool, usize), anyhow::Error)> = None;
        for later in [false, true] {
            // The formats of this search: those of the first format's span, then the others.
            let span = run_span[0] != later;
            let places: Vec<usize> = (0..formats.len())
                .filter(|&at| run_span[at] == span)
                .collect();
            // The call's other searches, of which its refusals are decided
            // (`ReportOutputs::other_outfmts`): its caller's and the formats of the other span.
            let others: Vec<&str> = other_outfmts
                .iter()
                .copied()
                .chain(
                    formats
                        .iter()
                        .zip(&run_span)
                        .filter(|&(_, &run)| run != span)
                        .filter_map(|(format, _)| std::str::from_utf8(format.outfmt).ok()),
                )
                .collect();
            let mut warnings: Vec<Vec<u8>> = vec![Vec::new(); places.len()];
            let mut copied = Copied {
                inner: &mut **diagnostics,
                copy: &mut first_copy,
            };
            let (result, refusals) = {
                let mut placed =
                    observer
                        .as_deref_mut()
                        .filter(|_| !span)
                        .map(|observer| PlacedObserver {
                            observer,
                            places: &places,
                        });
                let mut view = ReportOutputs {
                    other_outfmts: &others,
                    formats: formats
                        .iter_mut()
                        .enumerate()
                        .zip(&run_span)
                        .filter(|&(_, &run)| run == span)
                        .map(|((at, format), _)| FormatOutput {
                            outfmt: format.outfmt,
                            sink: format.sink.reborrow(),
                            // Moved into the view and back after the search, with its place
                            // where the call notes it (`SpanCalls::refusal`).
                            refusal: SpanCalls::refusal(
                                calls.as_ref(),
                                at,
                                std::mem::take(&mut format.refusal),
                            ),
                        })
                        .collect(),
                    diagnostics: match later {
                        false => &mut copied,
                        true => &mut later_lines as &mut (dyn Write + Send),
                    },
                    later_warnings: later_warnings.as_ref().map(|_| warnings.as_mut_slice()),
                    hits: hits
                        .as_mut()
                        .filter(|_| !span)
                        .map(|hits| &mut **hits as &mut HitsSink<'_>),
                    observer: placed
                        .as_mut()
                        .map(|placed| placed as &mut (dyn FormatObserver + Send)),
                    html_posts: match later {
                        false => html_posts
                            .as_deref_mut()
                            .map(|posts| posts as &mut (dyn Write + Send)),
                        true => Some(&mut later_posts as &mut (dyn Write + Send)),
                    },
                };
                let result = search(usize::from(later), &mut view);
                (result, view.into_refusals())
            };
            for (&at, refusal) in places.iter().zip(refusals) {
                formats[at].refusal = match refusal {
                    FormatRefusal::FailsCallAt(_) => FormatRefusal::FailsCall,
                    refusal => refusal,
                };
            }
            if let Some(receivers) = later_warnings.as_deref_mut() {
                for (&at, text) in places.iter().zip(warnings) {
                    if let Some(receiver) = receivers.get_mut(at) {
                        receiver.extend_from_slice(&text);
                    }
                }
            }
            // The later search's lines, after its search and before its error.
            if later {
                Self::later_lines(
                    &mut **diagnostics,
                    html_posts,
                    &first_copy,
                    &later_lines,
                    &later_posts,
                )?;
            }
            let Err(error) = result else {
                continue;
            };
            let key = calls.as_ref().and_then(|calls| calls.key(&error));
            match (first_failed.take(), key) {
                (None, Some(key))
                    if !later && calls.as_ref().is_some_and(|calls| calls.later_before(key)) =>
                {
                    first_failed = Some((key, error));
                }
                (Some((first_key, first)), key) => {
                    return Err(match key {
                        Some(key) if key < first_key => error,
                        _ => first,
                    });
                }
                (None, _) => return Err(error),
            }
        }
        first_failed.map_or(Ok(()), |(_, error)| Err(error))
    }

    /// The later search's posts that the call's diagnostics take after the first search's
    /// (`first`, what it wrote there): those of `later` that do not repeat one of the first's
    /// (`new_posts`), then its `-html` posts `posts`, which go to the call's receiver of them
    /// where it has one (`html_posts`).
    fn later_lines(
        diagnostics: &mut (dyn Write + Send),
        html_posts: &mut Option<&mut (dyn Write + Send)>,
        first: &Posted,
        later: &Posted,
        posts: &[u8],
    ) -> anyhow::Result<()> {
        diagnostics.write_all(&new_posts(first, later))?;
        if !posts.is_empty() {
            match html_posts.as_deref_mut() {
                Some(earlier) => earlier.write_all(posts)?,
                None => diagnostics.write_all(posts)?,
            }
        }
        Ok(())
    }
}

// The error of a format's run alone.

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The failure of the formats `formats` (positions in the call, ascending) of a call of several
/// formats whose error is that of their run alone, which the call does not model: BLASTP's
/// formats of a throw answer whose batches prefetch by the other answer and whose run alone stops
/// at a batch's prefetch where the call's first format goes on
/// (`blastp::blast_engine::report_prep::other_stop_error`). The program's entry runs such a format
/// alone for its error (`ReportOutputs::alone_stop_errors`), before the call's archive ends. It
/// reads as `refusal`, LOSAT's refusal of that stop (`ListedTitles::stop_refusal`), which stays
/// where that run writes its report.
#[derive(Debug)]
pub(crate) struct AloneStop {
    pub(crate) formats: Vec<usize>,
    pub(crate) refusal: anyhow::Error,
}

impl std::fmt::Display for AloneStop {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.refusal, f)
    }
}

impl std::error::Error for AloneStop {}

/// The sink of a format's run alone whose bytes are not the format's (its error only,
/// `ReportOutputs::alone_stop_errors`): `scratch`, of the kind of the format's sink `sink` (review
/// RV-PORTS0 M6 of line RG-XT X7-2h): where `sink` gives the side files of outfmt 13 and 14 to the
/// caller's receiver (`OutputSink::Files`), the run alone gives them to a receiver of the same
/// names that keeps none (`SideFileSink::discarding`), so that it checks and names them as the
/// format's run in the call does (a writer without them stopped at NCBI's XInclude error, "Please
/// provide a file name", where the format's own run goes on); every other sink is a writer, as the
/// caller's writers are and as the library's files of the call are written. Only a caller of the
/// program's entries meets it: LOSAT Web gives that sink only to the argv's own format, the first
/// of its search, whose batches this stop never meets, and the library's calls have none.
fn alone_sink<'s>(sink: &OutputSink<'_>, scratch: &'s mut (dyn Write + Send)) -> OutputSink<'s> {
    match sink.side_files() {
        Some(side) => OutputSink::Files(scratch, side.discarding()),
        None => OutputSink::Writer(scratch),
    }
}

impl ReportOutputs<'_> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
    /// The result `called` of the search of these outputs, a call of several formats, with each
    /// error of a format whose run alone decides it (`AloneStop`) replaced by the error of that run:
    /// `alone` searches the format alone into the outputs that it is given (`ReportOutputs::alone`;
    /// the program's search of the call's arguments for the format alone), which hold the format's
    /// `-outfmt` value and a sink of the kind of the format's (`alone_sink`), and whose posts and
    /// bytes are not the call's (the format failed). Under `FailsAlone` the error is that format's
    /// (`FormatRefusal::Refused`, at the place of its refusal in the order of the refusals), under
    /// `FailsCall` the call's, which is that of the first of the stopping formats that fails the
    /// call (`fails_call`; in the search of a call whose formats are searched apart, `FailsCallAt`,
    /// the error noted at that format's place, as the stop's was: review RVF1 NEW-1 of PR 2105).
    /// P2: each format refuses as its run alone does, with every text that run writes before its
    /// stop (lead items L2-STOPTEXT of line RG item X7-2h PR 2, ad-RG-XT-78, and Left 2 of
    /// ad-RG-XT-80). The program calls it inside the call's run of records (`run_records`), before
    /// the call's archive ends, whose error archive is then that error's. Where that run writes its
    /// report after all, LOSAT's refusal stays (`AloneStop::refusal`). Only a call of several
    /// formats with such a refusal searches again; any other call's result is `called`.
    pub(crate) fn alone_stop_errors(
        &mut self,
        called: anyhow::Result<()>,
        alone: &mut dyn FnMut(&mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let stops = |error: &anyhow::Error| error.downcast_ref::<AloneStop>().is_some();
        let refused_stop = |refusal: &FormatRefusal| refusal.refused_error().is_some_and(stops);
        if self.formats.len() < 2
            || (!called.as_ref().is_err_and(stops)
                && !self
                    .formats
                    .iter()
                    .any(|format| refused_stop(&format.refusal)))
        {
            return called;
        }
        let mut alone_error = |outfmt: &[u8], sink: &OutputSink<'_>| -> Option<anyhow::Error> {
            let mut scratch = Vec::new();
            let mut diagnostics = Vec::new();
            let mut outputs = ReportOutputs::alone(
                vec![(outfmt, alone_sink(sink, &mut scratch))],
                &mut diagnostics,
                None,
            );
            alone(&mut outputs).err()
        };
        // The refusal's error, inside the place of the refusal in the order of the call's refusals
        // (`FormatRefusal::refused_error_mut`).
        for format in &mut self.formats {
            if let Some(error) = format
                .refusal
                .refused_error_mut()
                .filter(|error| stops(error))
            {
                if let Some(own) = alone_error(format.outfmt, &format.sink) {
                    *error = own;
                }
            }
        }
        let Err(error) = called else {
            return called;
        };
        let Some(stop) = error.downcast_ref::<AloneStop>() else {
            return Err(error);
        };
        let failing = stop.formats.iter().copied().find(|&at| {
            self.formats
                .get(at)
                .is_some_and(|format| format.refusal.fails_call())
        });
        let Some((at, own)) = failing.and_then(|at| {
            let format = &self.formats[at];
            Some((at, alone_error(format.outfmt, &format.sink)?))
        }) else {
            return Err(error);
        };
        // The format's check of that error, which gives it back: the call's, noted at the format's
        // place in a call whose formats are searched apart (`FormatRefusal::FailsCallAt`), so that
        // the call orders it among its searches' errors as the stop's.
        self.formats[at].refusal.check(Err(own)).and(Err(error))
    }
}

// The rerun of a joined archive.

/// The error of a joined archive that the round driver stopped (`FormatRefusal::FailsAlone`
/// stores it as the format's refusal; for one that fails the call, `FailsCall`, it is the call's
/// error): the archive's own run may differ from the shared search, so the caller runs the
/// archive alone (`archive_end`).
#[derive(Debug)]
pub struct ArchiveDiverged;

impl std::fmt::Display for ArchiveDiverged {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the archive's own run may differ from the shared search")
    }
}

impl std::error::Error for ArchiveDiverged {}

/// A writer that passes its bytes through and counts them.
pub struct CountingWriter<W: Write> {
    inner: W,
    written: u64,
}

impl<W: Write> CountingWriter<W> {
    /// Counts what is written to `inner`.
    pub fn new(inner: W) -> Self {
        CountingWriter { inner, written: 0 }
    }

    /// The bytes that `inner` accepted.
    pub fn written(&self) -> u64 {
        self.written
    }

    /// The writer that was counted.
    pub fn into_inner(self) -> W {
        self.inner
    }
}

impl<W: Write> Write for CountingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let accepted = self.inner.write(buf)?;
        self.written += accepted as u64;
        Ok(accepted)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// A writer that drops its first `skip` bytes and passes the rest through: the archive's own run,
/// whose first bytes the joined search wrote already, and a diverged format's run alone
/// (`ReportOutputs::search_formats_alone`).
pub struct SkippingWriter<W: Write> {
    inner: W,
    skip: u64,
}

impl<W: Write> SkippingWriter<W> {
    /// Drops the first `skip` bytes written to it.
    pub fn new(inner: W, skip: u64) -> Self {
        SkippingWriter { inner, skip }
    }
}

impl<W: Write> Write for SkippingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.skip == 0 {
            return self.inner.write(buf);
        }
        let dropped = buf
            .len()
            .min(usize::try_from(self.skip).unwrap_or(usize::MAX));
        if dropped == buf.len() {
            self.skip -= dropped as u64;
            return Ok(dropped);
        }
        // The skip ends inside `buf`: it is spent only once the rest is taken, so a write of `buf`
        // again after an error of the inner writer (`write_all` after `Interrupted`) drops the
        // same bytes.
        let accepted = self.inner.write(&buf[dropped..])?;
        self.skip -= dropped as u64;
        Ok(dropped + accepted)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// How a joined archive ended.
#[derive(Debug)]
pub enum ArchiveEnd {
    /// The archive is whole: the shared search wrote all of it.
    Whole,
    /// The round driver stopped it (`ArchiveDiverged`) after `written` bytes: the caller runs it
    /// alone into a `SkippingWriter` of that many bytes.
    Diverged {
        /// The bytes the joined search wrote to the archive's writer.
        written: u64,
    },
    /// The archive failed on its own (an error of its report, such as `-subject`'s second
    /// round): the error is the call's, after the other formats of its search are whole.
    Failed(anyhow::Error),
}

/// Classifies the end of a joined archive: `refused` is the archive's
/// `FormatOutput::refusal.take_refused()` after the joined search, `written` the count of the
/// archive writer's `CountingWriter`.
pub fn archive_end(refused: Option<anyhow::Error>, written: u64) -> ArchiveEnd {
    match refused {
        None => ArchiveEnd::Whole,
        Some(error) if error.downcast_ref::<ArchiveDiverged>().is_some() => {
            ArchiveEnd::Diverged { written }
        }
        Some(error) => ArchiveEnd::Failed(error),
    }
}

/// The command of the rerun of the archive of a call whose command is `command` (psiblast's, or
/// blastp's arguments of a psiblast search; any other command is returned as it is): every option
/// is kept, as the options of the PSSM files change the archive (`-out_ascii_pssm` the PSSM it
/// saves, the saves their posts in its messages), but the run keeps none of its PSSM files
/// (`RunFiles::unkept`) and numbers them in streams of its own (`PssmVersions`). The call's PSSM
/// files are those that the search before the rerun wrote, as with `LOSAT_X_PSIARCH=0`, whose
/// call writes them in its one search: the rerun neither writes them again nor moves on the
/// numbers of `-save_each_pssm` or the state of the `-out_ascii_pssm` stream that the call's
/// command shares with its other searches.
pub fn rerun_command(command: Commands) -> Commands {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::run_files::RunFiles;
    match command {
        Commands::Psiblast(mut args) => {
            args.pssm_run_files = RunFiles::unkept();
            args.pssm_versions = PssmVersions::default();
            Commands::Psiblast(args)
        }
        Commands::Blastp(mut args) => {
            args.keep_no_pssm_files();
            Commands::Blastp(args)
        }
        other => other,
    }
}

/// The places in `numbers` (the `-outfmt` numbers of a psiblast search's formats, in the order in
/// which the search writes them) of the archives (`-outfmt 11`) that share that search with the
/// formats before them, where it has rounds: psiblast's search of `-num_iterations` other than 1
/// (`BlastpArgs::archive_has_rounds`) whose first format, which decides the search's reads of the
/// subjects, is not an archive, under the LOSAT_X_PSIARCH (`BlastpArgs::archive_share`, which the
/// engine reads too, `args` being blastp's arguments of the search): the archives that joined a
/// format that cuts a copy of the lists after the round's PSSM under the rule of
/// `BlastpArgs::archive_joins`, and those after the organism report (outfmt 18), whose search they
/// share whatever the rule (`BlastpApp::search_cuts`; `=0` writes them of the report's reads).
/// Each such archive stops where its own run may differ from the shared search
/// (`ArchiveDiverged`: the round driver's check of the archives that share the reads under the
/// rule, `ArchiveShare::Checked`; before round 1 where the rule refuses, `ArchiveShare::Alone`) or
/// fails on its own (`-subject`'s second round), so each fails alone: the other formats of the
/// search are written whole, and the archive ends with `joined_ends`. Every archive of the search
/// is treated alike: a repeated archive is one more run of `-outfmt 11` alone. The archive of a
/// search of one round keeps its failing the call (`FormatRefusal::FailsCall`). The one rule of
/// the library's calls (`joined_archives`) and of LOSAT Web's (`web/adapter` `search`).
pub fn joined_archives_of(
    args: &crate::algorithm::blastp::BlastpArgs,
    numbers: &[i32],
) -> Vec<usize> {
    use crate::blastinput::app::output_format::ARCHIVE_FORMAT;
    let archives = || {
        numbers
            .iter()
            .enumerate()
            .filter(|&(_, &number)| number == ARCHIVE_FORMAT)
            .map(|(at, _)| at)
    };
    // The engine's owner of the fact, which asks the rule last (it records its side, `x_reach!`,
    // only where it decides).
    match archives().next().is_some() && args.archive_share(numbers).is_some() {
        true => archives().collect(),
        false => Vec::new(),
    }
}

/// The positions in `formats` of the archives that share the search of `group` (a group of
/// `api::run::search_groups`) with the formats before them, where the search has rounds
/// (`joined_archives_of`, of blastp's arguments of psiblast's `command`, made only where the
/// search has an archive). None where a format's value does not parse (the search fails).
pub(super) fn joined_archives(command: &Commands, formats: &[&str], group: &[usize]) -> Vec<usize> {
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
    if !numbers.contains(&ARCHIVE_FORMAT) {
        return Vec::new();
    }
    let Ok(args) = args.clone().into_blastp_args() else {
        return Vec::new();
    };
    joined_archives_of(&args, &numbers)
        .into_iter()
        .map(|at| group[at])
        .collect()
}

/// The ends of the joined archives of a search (`joined_archives_of`, by their positions, with the
/// refusal each failed alone with, in the order of the refusals (`FormatRefusal::take_refusal`),
/// and the bytes each wrote): the call's error, where one failed on its own (the first to fail,
/// at which the archives' own search of `LOSAT_X_PSIARCH=0`, writing them round by round in the
/// same order, stops; for LOSAT Web's archive, which fails alone, its error), else the archives
/// that stopped where their own run may differ, each with the bytes that the shared search wrote
/// of it, for one search of them alone (`rerun_archives`: the grouping of `LOSAT_X_PSIARCH=0`,
/// where the archives share their own search).
pub fn joined_ends(
    ends: impl IntoIterator<Item = (usize, Option<(u64, anyhow::Error)>, u64)>,
) -> Result<Vec<(usize, u64)>, anyhow::Error> {
    let (mut diverged, mut failed) = (Vec::new(), Vec::new());
    for (position, refused, written) in ends {
        let (order, refused) = refused.unzip();
        match archive_end(refused, written) {
            ArchiveEnd::Whole => {}
            ArchiveEnd::Failed(error) => failed.push((order, error)),
            ArchiveEnd::Diverged { written } => diverged.push((position, written)),
        }
    }
    if let Some((_, error)) = failed.into_iter().min_by_key(|(order, _)| *order) {
        return Err(error);
    }
    if !diverged.is_empty() {
        // The path of `LOSAT_X_PSIARCH=0`, taken with the switch on: the archives' own search,
        // whose first `written` bytes of each the shared search wrote.
        crate::utils::xreach::x_reach!("LOSAT_X_PSIARCH", false);
    }
    Ok(diverged)
}

/// The group of `groups` (the call's searches, `api::run::search_groups` of the `-outfmt` numbers
/// `numbers`) after whose search the end of the archive at the position `archive`, joined to the
/// search of the group `joined` (`joined_archives`), is handled (`joined_ends`: the call's error,
/// or the archive's run alone): where `LOSAT_X_PSIARCH=0` runs the archive's own search, after the
/// searches of every format that it runs before that search, and not before the joined search
/// itself. A search of formats that cut the lists before the PSSM (psiblast's XML, XML2 and JSON)
/// can come between: it runs before the archive's error ends the call, as it does there. The
/// archives of one call join one search, of their hit list size and cut, so they end together.
pub(super) fn archive_end_group(
    command: &Commands,
    numbers: &[i32],
    groups: &[Vec<usize>],
    joined: usize,
    archive: usize,
) -> usize {
    super::run::grouped(command, numbers, false)
        .iter()
        .take_while(|own| !own.contains(&archive))
        .flatten()
        .filter_map(|position| groups.iter().position(|group| group.contains(position)))
        .fold(joined, usize::max)
}

/// The run alone of the joined archives that stopped where their own run may differ
/// (`joined_ends`), `archives`, each its `-outfmt` value, the writer that the shared search wrote
/// it to and the bytes that it wrote there: one search of them alone, the call alone of the
/// archives (`ReportOutputs::alone`) of the call's `command` as the rerun takes it
/// (`rerun_command`), which `run` searches, each archive written to its writer after those bytes
/// (`SkippingWriter`), as the archives' own search of `LOSAT_X_PSIARCH=0` writes them; its posts
/// go to `diagnostics` and its `-html` posts to `html_posts` (`None`: the diagnostics). The result
/// is that run's. The one run alone of a joined archive of the library's calls (`api::run`) and of
/// LOSAT Web's (`web/adapter` `search`).
pub fn rerun_archives<W: Write + Send>(
    command: Commands,
    archives: Vec<(&[u8], W, u64)>,
    diagnostics: &mut (dyn Write + Send),
    html_posts: Option<&mut (dyn Write + Send)>,
    run: impl FnOnce(Commands, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let mut skipping: Vec<(&[u8], SkippingWriter<W>)> = archives
        .into_iter()
        .map(|(outfmt, writer, written)| (outfmt, SkippingWriter::new(writer, written)))
        .collect();
    let mut outputs = ReportOutputs::alone(
        skipping
            .iter_mut()
            .map(|(outfmt, writer)| (*outfmt, OutputSink::Writer(writer)))
            .collect(),
        diagnostics,
        html_posts.map(|posts| posts as &mut (dyn Write + Send)),
    );
    run(rerun_command(command), &mut outputs)
}

#[cfg(test)]
#[path = "alone_tests.rs"]
mod tests;
