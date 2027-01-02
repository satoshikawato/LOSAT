//! The one owner of a format's run alone in a call of several formats (line RG-XT item X7-2h,
//! unit U1a): the command line writes one format per run, and where a call's shared search cannot
//! serve a format as its run alone does, the format is searched in a search of its own, by the
//! program's own search of the call's arguments (each program's `run_local_database` ends in
//! `ReportOutputs::search_spans_apart`, which holds them), so that its result is that run's.
//! Three such runs are made here:
//! - the run alone of each format that a call's shared search cannot serve
//!   (`ReportOutputs::search_formats_alone`, unit U1b): a format whose check meets an error in
//!   the shared search diverges and writes no more, and its run alone after the search decides its
//!   bytes, posts and error, but for an error of its own writer with which its run alone ends alike
//!   (`local_blast::AloneExact`); BLASTP's later format whose batches' prefetch stops where the
//!   call's first format goes on is one (its run alone made its error in `alone_stop_errors` until
//!   unit U1b), its sink of the kind of the format's (review RV-PORTS0 M6);
//! - the split of the scope spans (`ReportOutputs::search_spans_apart`, `search_apart`): outfmt 5,
//!   whose scope NCBI's formatter keeps for the run, and the formats whose scope holds one query
//!   batch, searched apart where a later batch reads a record that meets an earlier batch's (line
//!   RG-XT item X7-2h V1), the call failing with the error of the formats' lowest place
//!   (`SpanCalls`, `CallPlace`, by which `api::run` also orders the errors of its searches);
//! - the rerun of psiblast's archive (`-outfmt 11`) that shared another format's search
//!   and had to stop (`LOSAT_X_PSIARCH`, `BlastpArgs::archive_joins`), below.
//!
//! The joined search writes the archive round by round and stops it at the first round boundary
//! where the reads of the PSSM may differ from those of the archive's own run (`ArchiveDiverged`,
//! raised by the round driver, `blast_engine::psi_round::run_queries`). What it wrote until then is
//! the archive's own run's (the boundary's verdict is made before the next round's archive, whose
//! messages carry the boundary's reads), so the caller runs the archive alone and drops the bytes
//! already written (`SkippingWriter`, as many as `CountingWriter` counted; `rerun_archives`). Where
//! the rule refuses an archive after the organism report (`ArchiveShare::Alone`), at rounds or at one
//! round that saves its PSSM, the engine stops it before the search, with nothing written.
//!
//! The rerun is the archive's call alone, a call of `-outfmt 11` with the call's options, as the
//! command line runs each format in a run of its own:
//! - its search has no other format (`ReportOutputs::other_outfmts` empty), as every search of
//!   psiblast's calls answers a lookup's throw with its own formats' runs alone
//!   (`blastp::report_prep::run_answers`); the archive looks no subject up
//!   (`FormatThrow::Unread`), so its run never ends at such a throw;
//! - its command keeps every option of the call's and writes no PSSM file (`rerun_command`).
//!
//! The call's arguments are copied for a format's run alone only where the call has one to make
//! (PLAN_X72H rule 4): the later search of the split takes a copy only where the spans are searched
//! apart, the run alone of a diverged format takes a copy of the call's command only for such a
//! format, and the library's rerun of an archive takes the call's command only where an archive
//! stopped (`api::run` keeps it). LOSAT Web's search takes its command, so the adapter parses the
//! argv again for a run alone, only where one is made.
//!
//! No NCBI counterpart: NCBI's applications write one format per run.

use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;

use super::local_blast::{
    common_lines, AlonePosts, FormatObserver, FormatOutput, FormatRefusal, FoundSubject, HitsSink,
    HspIndex, LaterPosts, OutputSink, PhiOccurrence, ReportOutputs, ReportedSubject,
};
use crate::cli::Commands;
use crate::record::FastaRecord;
use crate::report::archive::strategy::CallStrategy;
use crate::report::blast_xml::XmlStats;
use crate::report::subject_scores::SubjectScores;

// The call alone of formats.

impl<'a> ReportOutputs<'a> {
    /// The outputs of the call alone of `formats` (each an `-outfmt` value and its sink), the
    /// command line's run of each format alone, in one search: no other format of the call
    /// (`other_outfmts` empty), each format failing that run (`FormatRefusal::FailsCall`), no
    /// receivers of the later formats' warnings, no hit list and no observer; its posts go to
    /// `diagnostics` and its `-html` posts to `html_posts` (`None`: the diagnostics). The search of
    /// the joined archives' run alone (`rerun_archives`) writes into them.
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
    /// The place of the format, the first in the call's order (`order`), that failed the call with
    /// an error of its own writer, with which its run alone ends alike (`FormatRefusal::check` of
    /// an `AloneExact` error, `Diverging::fail_call`); `usize::MAX` where none did.
    failed_at: AtomicUsize,
    /// The call's strategy file (`strategy::CallStrategy`), which the run of the call's shared
    /// search and that of its first format's run alone take where they start
    /// (`ReportOutputs::run_records`, `call_strategy`): it notes where the first format ends in
    /// its run alone (`Diverging::diverge`), and the shared search's posts reach the call's
    /// diagnostics while its run writes the file (`HeldPosts`).
    strategy: Arc<CallStrategy>,
    /// By the place of each format here, its place in the call around this search where the
    /// caller's refusal of it fails that call at its place (`FormatRefusal::FailsCallAt`:
    /// `api::run`'s searches of its groups, `SpanCalls`), else `None`; empty where no format's
    /// does. It gives the format's place in the call's order where this search takes the formats in
    /// another (`order`). The error with which such a format fails the call (its run alone's, or
    /// its own writer's) is noted there (`CallDiverging::note`), by which that call orders the
    /// errors of its searches, and the format gets that refusal back after the call (`fails_call`).
    outer: Vec<Option<CallPlace>>,
    /// Whether the shared search took the formats of its two scope spans in two searches
    /// (`ReportOutputs::search_apart`), the first format's span first
    /// (`ReportOutputs::search_order`).
    apart: AtomicBool,
}

impl Default for CallDiverging {
    fn default() -> Self {
        CallDiverging {
            failed_at: AtomicUsize::new(usize::MAX),
            strategy: Arc::default(),
            outer: Vec::new(),
            apart: AtomicBool::new(false),
        }
    }
}

impl CallDiverging {
    /// The place of the format whose own error failed the call (`failed_at`), if any.
    fn failed_at(&self) -> Option<usize> {
        let at = self.failed_at.load(Ordering::SeqCst);
        (at != usize::MAX).then_some(at)
    }

    /// The place in the call's order of the format at `place` of this search: its place in the
    /// call around the search (`outer`: under the count options a search takes the formats above 4
    /// before 0 to 4, `api::run::search_groups`), else `place`. Of the formats that fail alone, the
    /// call fails with the error of the first in this order, but for the limit that a format's own
    /// error sets (`ReportOutputs::end_alone`).
    fn order(&self, place: usize) -> usize {
        match self.outer.get(place) {
            Some(Some(outer)) => outer.0.place,
            _ => place,
        }
    }

    /// Notes that `error` fails the call at the format at `place`, in the call around this search
    /// where that format fails it at its place there (`outer`, `CallPlace::note`).
    fn note(&self, place: usize, error: &anyhow::Error) {
        if let Some(Some(outer)) = self.outer.get(place) {
            outer.note(error);
        }
    }

    /// The caller's refusal of the format at `place` that fails the call: `FailsCallAt` of its
    /// place in the call around this search (`outer`), else `FailsCall`.
    fn fails_call(&self, place: usize) -> FormatRefusal {
        match self.outer.get(place) {
            Some(Some(outer)) => FormatRefusal::FailsCallAt(outer.clone()),
            _ => FormatRefusal::FailsCall,
        }
    }
}

/// The mark of a format of a call of several formats in the call's shared search
/// (`FormatRefusal::Diverges`, and `FormatRefusal::Diverged` once an error diverged it): its
/// place in the call, whether the caller's refusal fails the call (`FormatRefusal::FailsCall` or
/// `FailsCallAt`, else `FailsAlone`), and the call's state (`CallDiverging`). One pointer, so that
/// a refusal keeps the size of its error and tag (as `CallPlace`).
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct Diverging(Arc<DivergingFormat>);

/// What a `Diverging` points to.
#[derive(Debug)]
struct DivergingFormat {
    call: Arc<CallDiverging>,
    place: usize,
    fails_call: bool,
    /// Whether the caller's writer of the format failed a write (`NotedSink`).
    sink_failed: AtomicBool,
}

impl Diverging {
    /// The mark of the format at `place` of the call whose state is `call`; `fails_call`: the
    /// caller's refusal of it fails the call.
    fn new(call: &Arc<CallDiverging>, place: usize, fails_call: bool) -> Self {
        Diverging(Arc::new(DivergingFormat {
            call: Arc::clone(call),
            place,
            fails_call,
            sink_failed: AtomicBool::new(false),
        }))
    }

    /// Whether the caller's refusal of the format fails the call (`FormatRefusal::FailsCall`).
    pub(super) fn fails_call(&self) -> bool {
        self.0.fails_call
    }

    /// Whether the caller's writer of the format failed a write in the call's shared search
    /// (`NotedSink`): the format's error is then its own, with which its run alone ends alike (its
    /// run alone writes into the same writer after the same bytes), as an `AloneExact` error
    /// (`FormatRefusal::check`).
    pub(super) fn sink_failed(&self) -> bool {
        self.0.sink_failed.load(Ordering::SeqCst)
    }

    /// The mark of the format once an error diverged it (`FormatRefusal::Diverged`): where it is
    /// the call's first format, that format ends in its run alone, which writes the call's
    /// strategy file from here (`strategy::CallStrategy::first_alone`), and the posts that the
    /// shared search holds from here on stay held (`HeldPosts`).
    pub(super) fn diverge(&self) -> Self {
        if self.0.place == 0 {
            self.0.call.strategy.first_alone();
        }
        self.clone()
    }

    /// Notes that an error of the format's own writer (`AloneExact`) fails the call at the
    /// format's place: its run alone ends with it alike, so the format is not searched again
    /// (`ReportOutputs::search_formats_alone`).
    pub(super) fn fail_call(&self) {
        let (call, place) = (&self.0.call, self.0.place);
        let before = |at| (call.order(place) < call.order(at)).then_some(place);
        let _ = (call.failed_at).fetch_update(Ordering::SeqCst, Ordering::SeqCst, before);
    }

    /// Notes that the call's shared search takes its scope spans apart (`CallDiverging::apart`).
    fn note_apart(&self) {
        self.0.call.apart.store(true, Ordering::SeqCst);
    }

    /// Whether the run's error `error` diverges the format: an error of the shared search itself,
    /// not one of a format's own writer that failed the call (`fail_call`), which diverges every
    /// format that the search did not refuse (`ReportOutputs::search_formats_alone`), but NCBI's
    /// silent end (`cli::is_silent_end`), with which the call's run ends well (`api::run`'s
    /// `run_end`, LOSAT Web's search).
    pub(super) fn diverged_by(&self, error: &anyhow::Error) -> bool {
        self.0.call.failed_at().is_none() && !crate::cli::is_silent_end(error)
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
/// raises it): the call's strategy file, of the same request, is written by its shared search and,
/// from where the call's first format ends in its run alone, by that run alone, whose run takes it
/// where it starts (`strategy::CallStrategy`, `ReportOutputs::run_records`). psiblast's and
/// deltablast's PSSM files (`-out_pssm`, `-out_ascii_pssm`) are the run's of the call's first
/// format: where `first` (the run alone of the first format of the search that writes the call's
/// files), the run alone writes them again from their start, numbered anew (`PssmVersions`), as
/// that format's command line writes them; any other run alone keeps none (`rerun_command`), as
/// V1's later search (`ReportOutputs::search_spans_apart`).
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
        Commands::Deltablast(mut args) => {
            if first {
                args.pssm_versions = PssmVersions::default();
            }
            Commands::Deltablast(args)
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

/// The posts that the call's shared search wrote through to the call's diagnostics (`HeldPosts`),
/// by their count and hash, so that no copy of them is kept: the posts of the first format's run
/// alone come after them where they begin with them (`FirstPosts`).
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
    /// Notes `written`, posts written through.
    fn note(&mut self, written: &[u8]) {
        self.len += written.len();
        self.hash = fnv(self.hash, written);
    }
}

/// The diagnostics of the call's shared search (`ReportOutputs::search_formats_alone`): its posts
/// are held (`held`), as a run-level error late in the search, or the call's model in a batch
/// where its first format then diverges, may make posts that the first format's run alone, which
/// then gives the call's diagnostics, does not make. While the run writes the call's strategy file
/// (`strategy::CallStrategy::writing`, which an empty write starts) and the call's first format
/// does not end in its run alone, the posts held and those of the write go through (`streamed`):
/// the posts before a batch's start, of the batches that the first format was written in and of
/// the batch's reading, which its command line writes before the request, and the request's posts
/// of its replaced bytes, which it writes as it writes the request, into a file that may be its
/// `-logfile`'s too.
struct HeldPosts<'d> {
    inner: &'d mut (dyn Write + Send),
    call: &'d CallDiverging,
    streamed: Streamed,
    /// The bytes of `streamed`, where the caller has receivers (`common_lines` reads them).
    through: Option<Vec<u8>>,
    held: Posted,
}

impl Write for HeldPosts<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let strategy = &self.call.strategy;
        if strategy.writing() && !strategy.first_ends_alone() {
            let held = std::mem::take(&mut self.held);
            self.inner.write_all(&held.bytes)?;
            self.streamed.note(&held.bytes);
            self.inner.write_all(buf)?;
            self.streamed.note(buf);
            if let Some(through) = &mut self.through {
                through.extend_from_slice(&held.bytes);
                through.extend_from_slice(buf);
            }
        } else {
            self.held.note(buf);
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The diagnostics of the run alone of the call's first format (`ReportOutputs::run_alone`): its
/// posts are the call's (`ReportOutputs::call_posts`, PLAN_X72H U7b), so they go to the call's
/// diagnostics as the run makes them, after those that the shared search wrote through
/// (`prefix`, `HeldPosts`), with which they begin: the run's requests of the call's strategy file,
/// which it writes after those of the shared search (`strategy::CallStrategy`), come after the
/// posts before them and with their own posts, as on the format's command line. Posts that do not
/// begin with the prefix (`matched`) are LOSAT's internal error (`unlike`, `call_posts`): none of
/// them is written.
struct FirstPosts<'d> {
    inner: &'d mut (dyn Write + Send),
    prefix: Streamed,
    matched: Streamed,
    unlike: bool,
    /// All that the run wrote, where the caller has receivers (`AlonePosts::whole`).
    whole: Option<Vec<u8>>,
}

impl FirstPosts<'_> {
    /// Whether the run's posts began with the posts that the shared search wrote through.
    fn alike(&self) -> bool {
        !self.unlike && self.matched.len == self.prefix.len
    }
}

impl Write for FirstPosts<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if let Some(whole) = &mut self.whole {
            whole.extend_from_slice(buf);
        }
        if self.unlike {
            return Ok(buf.len());
        }
        let (head, rest) = buf.split_at(buf.len().min(self.prefix.len - self.matched.len));
        if !head.is_empty() {
            self.matched.note(head);
            self.unlike =
                self.matched.len == self.prefix.len && self.matched.hash != self.prefix.hash;
        }
        if !self.unlike && !rest.is_empty() {
            self.inner.write_all(rest)?;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// The posts of the call's shared search after it (`HeldPosts`): those written through
/// (`streamed`, whose bytes are `through` where the caller has receivers) and those held after
/// them (`held`).
struct SharedPosts {
    streamed: Streamed,
    through: Option<Vec<u8>>,
    held: Posted,
}

/// The call's observer in its shared search (`ReportOutputs::search_formats_alone`): every event
/// passed on, the events of each format's rows and headings counted by its place (`counts`), which
/// a diverged format's run alone skips (`AloneObserver`), and the search's own events (its
/// queries' statistics and messages, subjects, rounds: no format's) counted (`shared`), which the
/// runs alone give the observer after those (`Given`). A count, not the bytes written: a report's
/// events may come before its bytes reach their sink.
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

    fn search_messages(
        &mut self,
        q_idx: usize,
        messages: Vec<crate::report::query_warnings::SearchMessage>,
    ) {
        self.shared += 1;
        self.observer.search_messages(q_idx, messages);
    }

    fn queries_begin(&mut self) {
        self.shared += 1;
        self.observer.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.shared += 1;
        self.observer.batch_extensions(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>, listed: bool) {
        self.shared += 1;
        self.observer.database_subjects(subjects, listed);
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

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        self.shared += 1;
        self.observer.round_begin(query, round, subject);
    }

    // Not counted: it gives nothing itself, and a run alone gives it again for its own rows.
    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        self.observer.round_result(query, round, subject);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.shared += 1;
        self.observer.rounds_converged(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.shared += 1;
        self.observer.phi_occurrences(occurrences);
    }

    fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
        self.shared += 1;
        self.observer.phi_pattern_positions(query, positions);
    }
}

/// The observer of a diverged format's run alone (`ReportOutputs::search_formats_alone`): the
/// events of its rows and headings after the `skip` that the shared search gave of the format
/// (`CountedObserver`), at the format's place in the call, and the search's own events (no
/// format's) after the `shared` that the call's searches gave (`Given`), counted in `passed`: a
/// run alone is a search of the call's search group, whose own events are the call's, so each
/// comes once, from the search that gives it first (the shared search, else a run alone where the
/// shared search ended at an error of its own). A round of psiblast that the call's searches gave
/// begins again for the events of the format's rows in it (`FormatObserver::round_again`, the
/// `rounds`th round of the run alone), whose part the call's observer fills then.
struct AloneObserver<'o> {
    observer: &'o mut (dyn FormatObserver + Send),
    place: usize,
    skip: usize,
    shared: usize,
    passed: usize,
    rounds: usize,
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
    fn after_given(&mut self) -> bool {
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
        if self.after_given() {
            self.observer.query_stats(q_idx, stats);
        }
    }

    fn search_messages(
        &mut self,
        q_idx: usize,
        messages: Vec<crate::report::query_warnings::SearchMessage>,
    ) {
        if self.after_given() {
            self.observer.search_messages(q_idx, messages);
        }
    }

    fn queries_begin(&mut self) {
        if self.after_given() {
            self.observer.queries_begin();
        }
    }

    fn batch_extensions(&mut self, extensions: i32) {
        if self.after_given() {
            self.observer.batch_extensions(extensions);
        }
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>, listed: bool) {
        if self.after_given() {
            self.observer.database_subjects(subjects, listed);
        }
    }

    fn found_subjects(&mut self, subjects: Vec<FoundSubject>) {
        if self.after_given() {
            self.observer.found_subjects(subjects);
        }
    }

    fn wants_subject_scores(&self) -> bool {
        self.observer.wants_subject_scores()
    }

    fn subject_scores(&mut self, scores: Vec<SubjectScores>) {
        if self.after_given() {
            self.observer.subject_scores(scores);
        }
    }

    fn pssm_query(&mut self, query: &FastaRecord) {
        if self.after_given() {
            self.observer.pssm_query(query);
        }
    }

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        // A round that the call's searches gave begins again: the events of the format's rows
        // after it fill its part.
        match self.after_given() {
            true => self.observer.round_begin(query, round, subject),
            false => self.observer.round_again(self.rounds),
        }
        self.rounds += 1;
    }

    // Also of a result that the call's searches gave: the rows after it fill its part.
    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        self.observer.round_result(query, round, subject);
    }

    fn rounds_converged(&mut self, query: usize) {
        if self.after_given() {
            self.observer.rounds_converged(query);
        }
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        if self.after_given() {
            self.observer.phi_occurrences(occurrences);
        }
    }

    fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
        if self.after_given() {
            self.observer.phi_pattern_positions(query, positions);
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
/// counted (`Writer`, and `Files`'s master file), whose failure is noted (`NotedSink`), with the
/// receiver of its side files counted (`Files`), or its file (`File`), which its run alone writes
/// anew.
enum SharedSink<'f, 'a> {
    Writer(
        CountingWriter<NotedSink<'f, 'a>>,
        Option<(crate::report::blast_xml2::SideFileSink, Arc<AtomicUsize>)>,
    ),
    File(&'a std::path::Path),
}

/// The caller's writer of a format in a call's shared search (`SharedSink::Writer`), which notes
/// in the format's mark (`mark`, `None` for a format whose refusal is not the caller's) that a
/// write failed (`Diverging::sink_failed`; `Interrupted`, which a writer's caller writes again, is
/// no failure): a failure of the caller's writer is the format's own, at the same byte in its run
/// alone, which writes into that writer after the bytes already written.
struct NotedSink<'f, 'a> {
    inner: &'f mut (dyn Write + Send + 'a),
    mark: Option<Diverging>,
}

impl NotedSink<'_, '_> {
    /// `result`, noted in the format's mark where it is a failure.
    fn noted<T>(&self, result: io::Result<T>) -> io::Result<T> {
        if let (Err(error), Some(mark)) = (&result, &self.mark) {
            if error.kind() != io::ErrorKind::Interrupted {
                mark.0.sink_failed.store(true, Ordering::SeqCst);
            }
        }
        result
    }
}

impl Write for NotedSink<'_, '_> {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let result = self.inner.write(buf);
        self.noted(result)
    }

    fn flush(&mut self) -> io::Result<()> {
        let result = self.inner.flush();
        self.noted(result)
    }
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
/// format's place after it, its posts (`SharedPosts`: those written through at the writes of its
/// strategy file and those held after them, `ReportOutputs::call_posts`), the place of the format
/// whose own error failed the call (`Diverging::fail_call`), what it gave of the search's own
/// (`Given`), and the call's state, whose marks its runs alone take
/// (`FormatRefusal::FailsCallAlone`) with the call's strategy file.
struct SharedEnd {
    result: anyhow::Result<()>,
    shared: Vec<Shared>,
    posts: SharedPosts,
    failed_at: Option<usize>,
    given: Given,
    call: Arc<CallDiverging>,
}

/// The run alone of a diverged format (`ReportOutputs::search_formats_alone`): its result and its
/// posts for the format's receiver; and of the call's first format, whose posts went to the call's
/// diagnostics as the run made them (`FirstPosts`), whether they did not begin with those that the
/// shared search wrote through (`unlike`).
struct AloneRun {
    result: anyhow::Result<()>,
    posts: AlonePosts,
    /// The parts of `posts.own` that the run's diagnostics hold (`LaterPosts::copied`).
    copied: Vec<std::ops::Range<usize>>,
    unlike: bool,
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
    ///    `FailsCallAt`, `FailsAlone`) diverges at an error (`FormatRefusal::Diverges`): it writes
    ///    no more and the search goes on for the others. Its bytes, side files and events are
    ///    counted, and the search's posts are held (`HeldPosts`), but those before a write of its
    ///    strategy file while its first format has not diverged. An error of the format's own
    ///    writer, with which its run alone ends alike (`AloneExact`), does not diverge it: it
    ///    fails the call at the format's place, or the format alone, at once. An error of the
    ///    shared search itself (no format's check gives one back) diverges every format that it
    ///    did not refuse.
    /// 2. The diverged formats that fail the call, in the call's order (`CallDiverging::order`),
    ///    each in its run alone; where a format's own error failed the call, only those before that
    ///    format, and with them those there that the search takes after it (`end_alone`). The first
    ///    whose run alone fails gives the call's error, else the own error that failed it. In a
    ///    search of a call that takes its formats in another order than its searches do
    ///    (`FailsCallAt`: `api::run`'s searches of its groups), that error is noted at its format's
    ///    place there, by which that call orders the errors of its searches (`SpanCalls`). Where
    ///    the call fails, the diverged formats whose end or posts the call still takes from their
    ///    runs alone take them then too (`end_rest_alone`: the first format of the call's first
    ///    search, whose posts are the call's, and each archive).
    /// 3. Else the formats that fail alone, in their order, each in its run alone, which writes
    ///    the format or refuses it (`FormatRefusal::Refused`); each later diverged format's posts
    ///    are its receiver's (`later_warnings`; none in a later search, whose formats write their
    ///    queries' warnings there themselves), its `-html` posts the call's (`html_posts`).
    ///
    /// The call's diagnostics, whatever its end, are its first format's posts (`call_posts`): its
    /// run alone's, where it diverged (the command line's standard error of that format, PLAN_X72H
    /// U7b), else the shared search's, which wrote it. The shared search's posts are held until
    /// then, as a run-level error late in the search (a later batch's crash, after the reports of
    /// the batches before) diverges the first format after the search posted what its run alone,
    /// stopped earlier, does not post; where the run writes its strategy file, those before are
    /// written through first while the first format has not diverged (`HeldPosts`), and the first
    /// format's run alone gives the posts after them.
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
            posts,
            failed_at,
            given,
            call,
        } = self.shared_search(run);
        // A search that the caller stopped ends the call: no format is run alone, and the call's
        // diagnostics hold what the search posted before the stop.
        let result = match result {
            Err(error) if error.is::<crate::utils::stop::Stopped>() => {
                let written = self.call_posts(None, &posts);
                self.take_shared(shared, &call);
                call.strategy.end();
                written?;
                return Err(error);
            }
            result => result,
        };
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
                    let written = self.call_posts(None, &posts);
                    self.take_shared(shared, &call);
                    written?;
                    return Err(error);
                }
                None
            }
        };
        let ended = self.end_alone(shared, run, (posts, given), failed, &call);
        // A strategy file that the first format's run alone did not take ends as the shared
        // search left it.
        call.strategy.end();
        ended
    }

    /// The strategy file of the call (`strategy::CallStrategy`) whose shared search these outputs
    /// are (`false`: they hold the call's first format, marked `Diverges` or `Diverged`; a later
    /// search of the call, `search_apart`, writes its strategy nowhere), or whose first format's run
    /// alone they are (`true`: `FailsCallAlone` of the first place). The run's export takes it where
    /// the run starts (`run_records`).
    pub(super) fn call_strategy(&self) -> Option<(Arc<CallStrategy>, bool)> {
        self.formats
            .iter()
            .find_map(|format| match &format.refusal {
                FormatRefusal::Diverges(mark) | FormatRefusal::Diverged(mark)
                    if mark.0.place == 0 =>
                {
                    Some((Arc::clone(&mark.0.call.strategy), false))
                }
                FormatRefusal::FailsCallAlone(mark) if mark.0.place == 0 => {
                    Some((Arc::clone(&mark.0.call.strategy), true))
                }
                _ => None,
            })
    }

    /// Whether the call's first format, of these outputs of the call's shared search, ends in its
    /// run alone after the run's result `result` (`FormatRefusal::ends_alone`): an error diverged
    /// it, or the run's error is the shared search's own (`run_records`).
    pub(super) fn first_ends_alone(&self, result: &anyhow::Result<()>) -> bool {
        self.formats.iter().any(|format| match &format.refusal {
            FormatRefusal::Diverges(mark) | FormatRefusal::Diverged(mark) => {
                mark.0.place == 0 && format.refusal.ends_alone(result)
            }
            _ => false,
        })
    }

    /// Whether the formats of these outputs diverge in their search
    /// (`search_formats_alone`): a call of several formats, or one search of several of a call
    /// (`other_outfmts`), with a format whose refusal is the caller's (`FailsCall`, `FailsCallAt`
    /// of `api::run`'s searches of its groups, `FailsAlone`), whose every sink a run alone can go
    /// on: after the bytes written (`Writer` and `Files`: the library's and LOSAT Web's), or
    /// written anew (`File`), where no other format's sink names that file
    /// (`local_blast::kept_key`: the sinks of one name share it, `KeptFile::of`).
    fn diverges(&self) -> bool {
        let shapes = (self.formats.len() > 1 || !self.other_outfmts.is_empty())
            && self.formats.iter().any(|format| {
                matches!(
                    format.refusal,
                    FormatRefusal::FailsCall
                        | FormatRefusal::FailsCallAt(_)
                        | FormatRefusal::FailsAlone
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
        // The places in the call around this search of the formats that fail it at theirs
        // (`CallDiverging::outer`).
        let outer: Vec<Option<CallPlace>> = match self
            .formats
            .iter()
            .any(|format| matches!(format.refusal, FormatRefusal::FailsCallAt(_)))
        {
            true => (self.formats.iter())
                .map(|format| match &format.refusal {
                    FormatRefusal::FailsCallAt(place) => Some(place.clone()),
                    _ => None,
                })
                .collect(),
            false => Vec::new(),
        };
        let call_state = Arc::new(CallDiverging {
            outer,
            ..CallDiverging::default()
        });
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
                FormatRefusal::FailsCall | FormatRefusal::FailsCallAt(_) => Some(true),
                FormatRefusal::FailsAlone => Some(false),
                _ => None,
            };
            let mark = kind.map(|fails_call| Diverging::new(&call_state, place, fails_call));
            let refusal = match &mark {
                Some(mark) => FormatRefusal::Diverges(mark.clone()),
                None => std::mem::take(&mut format.refusal),
            };
            kinds.push(kind);
            let outfmt = format.outfmt;
            let sink = match &mut format.sink {
                OutputSink::Writer(writer) => SharedSink::Writer(
                    CountingWriter::new(NotedSink {
                        inner: &mut **writer,
                        mark,
                    }),
                    None,
                ),
                OutputSink::Files(writer, side) => {
                    let given = Arc::new(AtomicUsize::new(0));
                    SharedSink::Writer(
                        CountingWriter::new(NotedSink {
                            inner: &mut **writer,
                            mark,
                        }),
                        Some((side.counting(given.clone(), Default::default()), given)),
                    )
                }
                OutputSink::File(path) => SharedSink::File(path),
                _ => unreachable!("a call that diverges has these sinks only (`diverges`)"),
            };
            parts.push(SharedFormat {
                outfmt,
                sink,
                refusal,
            });
        }
        // The search's posts, held but before a write of its strategy file (`HeldPosts`).
        let mut posts = HeldPosts {
            inner: &mut **diagnostics,
            call: &call_state,
            streamed: Streamed::default(),
            through: later_warnings.is_some().then(Vec::new),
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
                other_outfmts,
                formats: parts
                    .iter_mut()
                    .map(|part| FormatOutput {
                        outfmt: part.outfmt,
                        sink: match &mut part.sink {
                            SharedSink::Writer(writer, Some((side, _))) => {
                                OutputSink::Files(writer, side.clone())
                            }
                            SharedSink::Writer(writer, None) => OutputSink::Writer(writer),
                            SharedSink::File(path) => OutputSink::File(path),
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
        let HeldPosts {
            streamed,
            through,
            held,
            ..
        } = posts;
        SharedEnd {
            result,
            shared,
            posts: SharedPosts {
                streamed,
                through,
                held,
            },
            failed_at: call_state.failed_at(),
            given: Given {
                lists,
                events: shared_events,
            },
            call: call_state,
        }
    }

    /// Gives each format its refusal after the call (`search_formats_alone`): the caller's where
    /// it was written (by the shared search or its run alone; `FailsCallAt` of its place in the
    /// call around this search, `call`), its kept refusal else; the error of a format's run alone
    /// that fails alone is given to its check after this (`end_alone`).
    fn take_shared(&mut self, shared: Vec<Shared>, call: &CallDiverging) {
        for (place, (format, state)) in self.formats.iter_mut().zip(shared).enumerate() {
            format.refusal = match state {
                Shared::Written(spliced) | Shared::Diverged(spliced) => match spliced.fails_call {
                    true => call.fails_call(place),
                    false => FormatRefusal::FailsAlone,
                },
                Shared::Kept(refusal) => refusal,
            };
        }
    }

    /// Steps 2 and 3 of `search_formats_alone`, after the shared search: `held` its posts, `given`
    /// what it gave of the search's own; `failed`: the place of the format whose own error failed
    /// the call, and that error; `call` the call's state (`run_alone`), whose order of the formats
    /// (`CallDiverging::order`) the runs alone take, and where the call's error is noted at its
    /// format's place in the call around this search (`CallDiverging::note`).
    ///
    /// A format's own error (`AloneExact`, or a failed write of its writer) ended the shared
    /// search at once. A format that fails the call, that the call has before that one and that
    /// the search takes after it (`search_order`) takes its run alone, in the call's order up to
    /// the first that fails, whose error comes first, whatever the search had written of it in
    /// earlier batches. One that the search takes before it, and was writing without an error, does
    /// not: where its run alone would fail only later (in a later query batch or round), the call's
    /// error is the own error (L2 of `docs/decisions/OWNER_DECISIONS.d/2285.md`). A format that
    /// fails alone, and one that the call has after the own error, is left as the search left it.
    fn end_alone(
        &mut self,
        mut shared: Vec<Shared>,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
        (held, mut given): (SharedPosts, Given),
        mut failed: Option<(usize, anyhow::Error)>,
        call: &Arc<CallDiverging>,
    ) -> anyhow::Result<()> {
        let diverged = |shared: &[Shared], fails_call: bool| -> Vec<usize> {
            let mut places: Vec<usize> = (0..shared.len())
                .filter(|&place| {
                    matches!(
                        shared[place],
                        Shared::Diverged(spliced) if spliced.fails_call == fails_call
                    )
                })
                .collect();
            places.sort_by_key(|&place| call.order(place));
            places
        };
        // 2. The formats that fail the call, in the call's order, before the format whose own
        // error failed it, those that the shared search takes after that one among them.
        let mut before = usize::MAX;
        if let Some((at, _)) = failed {
            before = call.order(at);
            let order = self.search_order(call);
            for (place, state) in shared.iter_mut().enumerate() {
                match *state {
                    Shared::Written(spliced)
                        if spliced.fails_call
                            && order[place] > order[at]
                            && call.order(place) < before =>
                    {
                        *state = Shared::Diverged(spliced);
                    }
                    _ => {}
                }
            }
        }
        let mut posts: Vec<Option<AloneRun>> = (0..shared.len()).map(|_| None).collect();
        for place in diverged(&shared, true)
            .into_iter()
            .take_while(|&place| call.order(place) < before)
        {
            let mut alone =
                self.run_alone(place, &shared[place], &mut given, call, held.streamed, run);
            let result = std::mem::replace(&mut alone.result, Ok(()));
            posts[place] = Some(alone);
            if let Err(error) = result {
                failed = Some((place, error));
                break;
            }
        }
        if let Some((at, error)) = failed {
            // The call's error, with its first format's posts.
            call.note(at, &error);
            let (refused, stopped) =
                self.end_rest_alone(&shared, &mut posts, &mut given, call, held.streamed, run);
            let written = self.call_posts(posts.first().and_then(Option::as_ref), &held);
            self.take_shared(shared, call);
            // The archives that fail alone hold their runs' errors; the call's stays the call's.
            let _ = self.refuse_alone(refused);
            written?;
            // A stop of the caller's ends the call as one, as in `SpanCalls::after_step`.
            return Err(stopped.unwrap_or(error));
        }
        // 3. The formats that fail alone, in their order.
        let mut refused: Vec<Option<anyhow::Error>> = (0..shared.len()).map(|_| None).collect();
        for place in diverged(&shared, false) {
            let mut alone =
                self.run_alone(place, &shared[place], &mut given, call, held.streamed, run);
            refused[place] = std::mem::replace(&mut alone.result, Ok(())).err();
            posts[place] = Some(alone);
        }
        self.take_shared(shared, call);
        self.refuse_alone(refused)?;
        self.alone_posts(posts, held)
    }

    /// By the place of each format, its place in the order in which the call's shared search took
    /// the formats: whether the later search of the two scope spans took it (`search_apart`, where
    /// the shared search took them apart, `CallDiverging::apart`), then its place in that search.
    fn search_order(&self, call: &CallDiverging) -> Vec<(bool, usize)> {
        let apart = call.apart.load(Ordering::SeqCst);
        let run_span = run_spans(&self.formats);
        (run_span.iter().enumerate())
            .map(|(place, &run)| (apart && run != run_span[0], place))
            .collect()
    }

    /// The runs alone that a failed call still takes, made after its error, which stays the call's,
    /// of the diverged formats that had none (`posts`, by place, the runs alone made):
    /// - the first format of the call's first search where it fails the call: its posts are the
    ///   call's, whatever the call's end (`call_posts`; no one's in a later search, `later_search`,
    ///   where it takes none), and the call's order can put the format that failed the call
    ///   before it (`CallDiverging::order`: under the count options a search's first format is one
    ///   above 4, whose posts are the call's, and the call's first can be one of 0 to 4);
    /// - each archive (outfmt 11), those that fail the call and those that fail alone (step 3 of
    ///   `search_formats_alone`, which a failed call does not reach: the library's joined archive of
    ///   psiblast's rounds). The shared search writes no end of a diverged archive (the error
    ///   archive, `finish_archive`, `FormatRefusal::ends_alone`): its run alone writes it, also
    ///   where the call fails, so the archive holds what its command line alone writes (the error
    ///   archive of its own run's error, or the whole archive), not a start of it without its end
    ///   (#2222's `utf8_post_later_then_search_fails` of `tests/psiblast_archive_join.rs`; the lead's
    ///   ruling of 2026-12-24 on review RV_U1B B1).
    ///
    /// The posts of the archives' runs are no one's; the errors of those that fail alone are given
    /// back by place, for their refusals (`refuse_alone`). No other format is run: its sink holds
    /// what the shared search wrote of it, a start of its alone bytes, as the command line's `-out`
    /// holds what was written before an error.
    ///
    /// The second value is the caller's stop of a library call (`utils::stop::Stopped`) where one of
    /// these runs ended with it: the runs left are not made.
    fn end_rest_alone(
        &mut self,
        shared: &[Shared],
        posts: &mut [Option<AloneRun>],
        given: &mut Given,
        call: &Arc<CallDiverging>,
        prefix: Streamed,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> (Vec<Option<anyhow::Error>>, Option<anyhow::Error>) {
        let mut refused: Vec<Option<anyhow::Error>> = (0..shared.len()).map(|_| None).collect();
        let gives_posts = !self.later_search();
        for (place, state) in shared.iter().enumerate() {
            let Shared::Diverged(spliced) = *state else {
                continue;
            };
            let taken = self.formats[place].is_archive()
                || (place == 0 && gives_posts && spliced.fails_call);
            if !taken || posts[place].is_some() {
                continue;
            }
            let mut alone = self.run_alone(place, state, given, call, prefix, run);
            let result = std::mem::replace(&mut alone.result, Ok(()));
            posts[place] = Some(alone);
            match result {
                Err(error) if error.is::<crate::utils::stop::Stopped>() => {
                    return (refused, Some(error));
                }
                result if !spliced.fails_call => refused[place] = result.err(),
                _ => {}
            }
        }
        (refused, None)
    }

    /// Gives each format that failed alone in its run alone (`refused`, by place) its error, after
    /// the formats got their refusals back (`take_shared`): `FormatRefusal::Refused`.
    fn refuse_alone(&mut self, refused: Vec<Option<anyhow::Error>>) -> anyhow::Result<()> {
        for (format, error) in self.formats.iter_mut().zip(refused) {
            if let Some(error) = error {
                format.refusal.check(Err(error))?;
            }
        }
        Ok(())
    }

    /// The call's diagnostics after its search (`search_formats_alone`): its first format's posts,
    /// those of its run alone where it diverged (`first`), which went to them as the run made them
    /// (`FirstPosts`), else `shared`'s (the shared search's, which wrote it), after the posts that
    /// the shared search wrote through while its run wrote the call's strategy file and the first
    /// format did not end in its run alone (`HeldPosts`), with which the first format's run alone
    /// begins. A shared search's posts that its first format's run alone does not make (another
    /// format's reads, a search that went on past where that run stopped) are not the call's: each
    /// format's own posts are its receiver's (`later_warnings`). A first format's run alone whose
    /// posts do not begin with those that the shared search wrote through is LOSAT's internal
    /// error, not other posts.
    fn call_posts(&mut self, first: Option<&AloneRun>, shared: &SharedPosts) -> io::Result<()> {
        match first {
            Some(first) if first.unlike => Err(io::Error::other(
                "LOSAT internal error: the posts that a call's shared search wrote before a write \
                 of its strategy file are not those of its first format's run alone",
            )),
            Some(_) => Ok(()),
            None => self.diagnostics.write_all(&shared.held.bytes),
        }
    }

    /// The posts of step 3 of `search_formats_alone`: the call's diagnostics (`call_posts`) and
    /// the formats' receivers, of the runs alone `posts` (by place) and the shared search's posts
    /// `held`.
    ///
    /// A format that ended in its run alone has that run's standard error as its text
    /// (`LaterPosts::alone`). Where the call's first format did, the diagnostics are its run's, and
    /// the lines that the shared search wrote for every format's run are in nothing that the caller
    /// has: each format that the shared search served gets them with its own lines so too. The
    /// diagnostics then hold none of the copies that the shared search noted, but those of the first
    /// format's run (`LaterPosts::copied`).
    fn alone_posts(
        &mut self,
        posts: Vec<Option<AloneRun>>,
        held: SharedPosts,
    ) -> anyhow::Result<()> {
        let first = posts.first().and_then(Option::as_ref);
        self.call_posts(first, &held)?;
        let first_alone = first.is_some();
        let Some(receivers) = self.later_warnings.as_deref_mut() else {
            return Ok(());
        };
        let common = if first_alone {
            let written = [
                held.through.as_deref().unwrap_or_default(),
                &held.held.bytes,
            ]
            .concat();
            common_lines(&written, receivers.iter().flat_map(LaterPosts::copies)).concat()
        } else {
            Vec::new()
        };
        for (place, (receiver, alone)) in receivers.iter_mut().zip(posts).enumerate() {
            if first_alone {
                receiver.copied.clear();
            }
            match alone {
                Some(alone) => {
                    if place == 0 {
                        receiver.own.clone_from(&alone.posts.own);
                        receiver.copied = alone.copied;
                    }
                    receiver.alone = Some(alone.posts);
                }
                None if first_alone => {
                    receiver.alone = Some(AlonePosts {
                        whole: [common.as_slice(), &receiver.own].concat(),
                        own: receiver.own.clone(),
                    });
                }
                None => {}
            }
        }
        Ok(())
    }

    /// The run alone of the diverged format at `place` (`search_formats_alone`, `state` its
    /// `Shared::Diverged`): the format alone (no other format; `FailsCallAlone`, `FailsCall` with
    /// the mark of its place in the call `call`), its sink of its kind after what the shared search
    /// wrote, the call's observer at its place after the events that the shared search gave of the
    /// format (`AloneObserver`), the call's hit list and the search's own events after those that
    /// the call's searches gave (`given`, which it moves on), its posts apart (`AloneRun::posts`),
    /// but the call's first format's, which go to the call's diagnostics as the run makes them,
    /// after those that the shared search wrote through (`prefix`, `FirstPosts`), while the run
    /// writes the call's strategy file after the shared search (`strategy::CallStrategy`).
    /// In a later search of the call (`later_search`) it runs as a later format (what its reports
    /// write goes to its receiver alone, or nowhere) with its `-html` posts given to the call's.
    /// Where the caller has receivers the run has one, which tells its reports' lines from the
    /// others of its standard error (`AlonePosts::own`).
    fn run_alone(
        &mut self,
        place: usize,
        state: &Shared,
        given: &mut Given,
        call: &Arc<CallDiverging>,
        prefix: Streamed,
        run: &mut dyn FnMut(Option<usize>, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> AloneRun {
        let Shared::Diverged(spliced) = *state else {
            unreachable!("a diverged format's run alone")
        };
        let later_search = self.later_search();
        let ReportOutputs {
            formats,
            diagnostics,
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
            rounds: 0,
        });
        let mut lists = PassedLists {
            skip: given.lists,
            passed: 0,
        };
        let mut receiver = [LaterPosts::default()];
        let receives = later_warnings.is_some();
        let mut alone_posts = Posted::default();
        // The call's first format's posts are the call's diagnostics (`FirstPosts`).
        let mut first_posts = match place {
            0 => Some(FirstPosts {
                inner: &mut **diagnostics,
                prefix,
                matched: Streamed::default(),
                unlike: false,
                whole: receives.then(Vec::new),
            }),
            _ => None,
        };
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
                    refusal: FormatRefusal::FailsCallAlone(Diverging::new(call, place, true)),
                }],
                diagnostics: match first_posts.as_mut() {
                    Some(first) => first as &mut (dyn Write + Send),
                    None => &mut alone_posts,
                },
                later_warnings: receives.then_some(&mut receiver[..]),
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
        let unlike = first_posts.as_ref().is_some_and(|first| !first.alike());
        let posted = match html_posts.as_deref_mut() {
            Some(posts) if !later_posts.is_empty() => posts.write_all(&later_posts),
            _ => Ok(()),
        };
        let [LaterPosts { own, copied, .. }] = receiver;
        let mut whole = match first_posts {
            Some(first) => first.whole.unwrap_or_default(),
            None => alone_posts.bytes,
        };
        if later_search {
            // The run's reports wrote them to its receiver alone (`ReportStderr::Apart`).
            whole.extend_from_slice(&own);
        }
        AloneRun {
            result: result.and(posted.map_err(anyhow::Error::from)),
            posts: AlonePosts { whole, own },
            copied,
            unlike,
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

/// What a `CallPlace` points to: the format's place and the call's errors, and the place of the
/// format in the call around this one (`outer`: `api::run`'s, around a search apart inside one of
/// its searches), where its errors are noted too.
#[derive(Debug)]
struct PlacedFormat {
    place: usize,
    failed: CallFailures,
    outer: Option<CallPlace>,
}

/// The errors with which the checks of a call's formats failed it (`CallPlace`): each error's
/// object, by its address and text, and its format's place in the call.
type CallFailures = std::sync::Arc<std::sync::Mutex<Vec<(usize, String, usize)>>>;

impl CallPlace {
    /// Notes that `error` fails the call at this format's place.
    pub(super) fn note(&self, error: &anyhow::Error) {
        let cause: &(dyn std::error::Error + 'static) = &**error;
        {
            let mut failed = self
                .0
                .failed
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            // An error whose object took the place of a dropped one replaces its note.
            failed.retain(|(at, ..)| *at != error_address(cause));
            failed.push((error_address(cause), cause.to_string(), self.0.place));
        }
        if let Some(outer) = &self.0.outer {
            outer.note(error);
        }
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

/// The posts of `search` (one search's diagnostics, `ReportOutputs::search_apart`) that do not
/// repeat a post of `other` (the other search's), whole (`Posted::posts`: a post of several lines
/// is one): each post of `other` matches one repeat of it, so a post that `search` makes more often
/// than `other` keeps the rest, and a post that shares lines with one of the other's but is not it
/// (the title post of another title) stays whole.
pub(super) fn new_posts(other: &Posted, search: &Posted) -> Vec<u8> {
    let mut repeats: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
    for post in other.posts() {
        *repeats.entry(post).or_default() += 1;
    }
    let mut posts = Vec::new();
    for post in search.posts() {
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

    /// Leaves out the posts whose lines are those of `copies`, each line as many times as they hold
    /// it: what one format's run writes there (`LaterPosts::copies`), which no post of the later
    /// search repeats, since those are lines of the run of every format of that search.
    fn leave_out<'c>(&mut self, copies: impl Iterator<Item = &'c [u8]>) {
        let mut copied: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
        for line in copies.flat_map(|copy| copy.split_inclusive(|&byte| byte == b'\n')) {
            *copied.entry(line).or_default() += 1;
        }
        if copied.is_empty() {
            return;
        }
        let mut kept = Self::default();
        for post in self.posts() {
            let lines = || post.split_inclusive(|&byte| byte == b'\n');
            let mut taken = 0;
            for line in lines() {
                match copied.get_mut(line).filter(|count| **count > 0) {
                    Some(count) => *count -= 1,
                    None => break,
                }
                taken += 1;
            }
            if taken < lines().count() {
                for line in lines().take(taken) {
                    *copied.entry(line).or_default() += 1;
                }
                kept.note(post);
            }
        }
        *self = kept;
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

/// By the place of each of `formats`, whether its scope span is the run's (outfmt 5), not one query
/// batch's (`ReportOutputs::search_spans_apart`).
fn run_spans(formats: &[FormatOutput<'_>]) -> Vec<bool> {
    (formats.iter())
        .map(|format| crate::blastinput::query_batch::outfmts_have_xml([format.outfmt]))
        .collect()
}

/// The formats that fail the call (`FormatRefusal::FailsCall`) in the steps of a call whose steps
/// take them in another order than the call's: the two searches of `ReportOutputs::search_apart`,
/// or `api::run`'s searches of its groups (one search too, where the count options put its formats
/// above 4 before 0 to 4) and its joined archives' ends. Each one's place in the call goes into its
/// search (`FormatRefusal::FailsCallAt`), which orders its formats' runs alone by it
/// (`CallDiverging::order`), and the errors with which their checks fail the call are noted by
/// place (`failed`). Each step fails with its own error, the alone error of the first of its
/// formats, in the call's order, that fails alone, and the call fails with that of the lowest place
/// of those (`key`, `after_step`): the alone error of the first format, in the call's order, that
/// fails alone, but for the limit that a format's own error sets (`ReportOutputs::end_alone`).
/// `steps`: of each place whose format fails the call, its step and its place in that step's
/// order, else `None`. A call whose steps take the formats that fail it in the call's order (one of
/// LOSAT Web, whose own format alone fails the call, among them) has no `SpanCalls`: its searches
/// see their refusals as they are, and its first step that fails is its error.
pub(crate) struct SpanCalls {
    failed: CallFailures,
    steps: Vec<Option<(usize, usize)>>,
}

impl SpanCalls {
    /// The `SpanCalls` of a call whose format at each place fails the call in the step and at the
    /// place in that step's order `steps[place]` (`None`: it does not fail the call), where the
    /// steps take those formats in another order than the call's.
    pub(crate) fn of_steps(steps: Vec<Option<(usize, usize)>>) -> Option<Self> {
        let in_order = steps.iter().flatten().is_sorted();
        (!in_order).then(|| Self {
            failed: CallFailures::default(),
            steps,
        })
    }

    /// The `SpanCalls` of `formats`, whose span is `run_span`, searched apart: the first step is
    /// the search of the first format's span.
    fn of(formats: &[FormatOutput<'_>], run_span: &[bool]) -> Option<Self> {
        Self::of_steps(
            formats
                .iter()
                .zip(run_span)
                .enumerate()
                .map(|(place, (format, &run))| {
                    // A span's search takes its formats in the call's order.
                    (format.refusal.fails_call())
                        .then_some((usize::from(run != run_span[0]), place))
                })
                .collect(),
        )
    }

    /// The refusal of the format at `place` of the call in its search: `FailsCallAt` for
    /// `FailsCall` where `calls` notes the errors (and for the `FailsCallAt` of the call around
    /// it, whose place notes them too), else `refusal`.
    pub(crate) fn refusal(
        calls: Option<&Self>,
        place: usize,
        refusal: FormatRefusal,
    ) -> FormatRefusal {
        let (calls, outer) = match (calls, refusal) {
            (Some(calls), FormatRefusal::FailsCall) => (calls, None),
            (Some(calls), FormatRefusal::FailsCallAt(outer)) => (calls, Some(outer)),
            (_, refusal) => return refusal,
        };
        FormatRefusal::FailsCallAt(CallPlace(std::sync::Arc::new(PlacedFormat {
            place,
            failed: calls.failed.clone(),
            outer,
        })))
    }

    /// The refusal that `refusal` (`SpanCalls::refusal` of `calls`) was given for, after the
    /// search.
    fn given_back(calls: Option<&Self>, refusal: FormatRefusal) -> FormatRefusal {
        match (calls, refusal) {
            (Some(_), FormatRefusal::FailsCallAt(placed)) => placed
                .0
                .outer
                .clone()
                .map_or(FormatRefusal::FailsCall, FormatRefusal::FailsCallAt),
            (_, refusal) => refusal,
        }
    }

    /// The place in the call of the format whose error is the call's error `error` of its step
    /// `step`. An error that no format's check gave is the step's own, which the run of its first
    /// format that fails the call meets alone too: that format's place (`None` where the step has
    /// none).
    fn key(&self, step: usize, error: &anyhow::Error) -> Option<usize> {
        let of_step = |at: &Option<(usize, usize)>| at.is_some_and(|(at, _)| at == step);
        CallPlace::of(&self.failed, error).or_else(|| self.steps.iter().position(of_step))
    }

    /// Whether a format of a step after `step` that fails the call comes before the place `key`.
    fn later_before(&self, step: usize, key: usize) -> bool {
        self.steps
            .iter()
            .position(|at| at.is_some_and(|(at, _)| at > step))
            .is_some_and(|place| place < key)
    }

    /// The call's error after its step `step` ended with `result`: `Err`, the error that ends the
    /// call now (the lowest of its steps' errors so far, where no format of a later step that
    /// fails the call may come before it, `later_before`); `Ok`, the call goes on to its next
    /// step, holding in `held` the error that such a format may come before. A step that fails
    /// is the call's error at once where `calls` is `None` (the steps take the formats that fail
    /// the call in its order) or where no format's check gave it and its step has no format that
    /// fails the call.
    pub(crate) fn after_step(
        calls: Option<&Self>,
        step: usize,
        held: &mut Option<(usize, anyhow::Error)>,
        result: anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        // A stop of the caller's ends the call now, whatever a later search would give.
        if matches!(&result, Err(error) if error.is::<crate::utils::stop::Stopped>()) {
            return result;
        }
        let Some(calls) = calls else {
            return result;
        };
        let lowest = match result {
            Ok(()) => held.take(),
            Err(error) => match (held.take(), calls.key(step, &error)) {
                (None, None) => return Err(error),
                (Some(first), None) => Some(first),
                (Some(first), Some(key)) if first.0 <= key => Some(first),
                (_, Some(key)) => Some((key, error)),
            },
        };
        match lowest {
            Some((key, error)) if !calls.later_before(step, key) => Err(error),
            lowest => {
                *held = lowest;
                Ok(())
            }
        }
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

    fn search_messages(
        &mut self,
        q_idx: usize,
        messages: Vec<crate::report::query_warnings::SearchMessage>,
    ) {
        self.observer.search_messages(q_idx, messages);
    }

    fn queries_begin(&mut self) {
        self.observer.queries_begin();
    }

    fn batch_extensions(&mut self, extensions: i32) {
        self.observer.batch_extensions(extensions);
    }

    fn database_subjects(&mut self, subjects: Vec<ReportedSubject>, listed: bool) {
        self.observer.database_subjects(subjects, listed);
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

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        self.observer.round_begin(query, round, subject);
    }

    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        self.observer.round_result(query, round, subject);
    }

    fn rounds_converged(&mut self, query: usize) {
        self.observer.rounds_converged(query);
    }

    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.observer.phi_occurrences(occurrences);
    }

    fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
        self.observer.phi_pattern_positions(query, positions);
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
    /// the first's but for the posts that only its formats make, each post of the one search
    /// matching one repeat in the other (`new_posts`). The posts of either search without a match
    /// go to the receiver of each of that search's formats, whose runs alone all write them, and
    /// the other's formats' do not; the first search's, which the call's diagnostics hold, are a
    /// copy in its first format's (`LaterPosts::copy`). Not where the other search's first written
    /// format (`FormatRefusal::first_written`) stopped in it: that search can then lack the lines
    /// that every format's run writes at the queries after the stop (not in BLASTX, whose reader
    /// writes them, nor where the format is refused before its first report). The posts without a
    /// match are then in the call's diagnostics, as lines of every format's run, so the other
    /// search's formats lack none of those lines, but would have a post of this search's formats
    /// alone too (finding L1 of round 9 of PR #2426's review). A line that one format's run wrote
    /// in the first search (`LaterPosts::copies`) is no such match (`Posted::leave_out`: NCBI's
    /// warning of a UTF8String header at outfmt 5's prefetch, which the later search's formats
    /// post at its read); the later search's diagnostics hold no such line where the caller has
    /// receivers (`later_receivers`). Where it has none the later search's posts without a match go
    /// nowhere, as every later format's own lines (`LaterReceivers::dropped`), but where the first
    /// search's first written format stopped, as above. Its `-html` posts come after them. The hit
    /// list and the observer's events, each query's statistics among them
    /// (`FormatObserver::query_stats`), are those of the search of the formats of one batch's
    /// scope, whose rows they mark. Each format's refusal is its own search's. The search of the
    /// call's first format runs first. Of the errors with which
    /// its two searches fail the call, each at its own first check that refuses one of its formats,
    /// the call fails with the one of the lowest place (`SpanCalls`): an error of the first search
    /// where no format of the later one that fails the call comes before it (the later search does
    /// not run then), else the later search runs too and its error is the call's where it comes
    /// before; an error that no format's check gave (the run's) is that of its search's first
    /// format that fails the call (`SpanCalls::after_step`). In a call's shared search
    /// (`FormatRefusal::Diverges`) an error of the first search ends both, and the formats' runs
    /// alone after it decide the call's error (`end_alone`).
    pub(super) fn search_apart(
        &mut self,
        search: &mut dyn FnMut(usize, &mut ReportOutputs<'_>) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        let run_span = run_spans(&self.formats);
        for format in &self.formats {
            if let FormatRefusal::Diverges(mark) = &format.refusal {
                mark.note_apart();
            }
        }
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
        let mut held: Option<(usize, anyhow::Error)> = None;
        // Whether the first written format of the first search, and of the later one, stopped.
        let mut stopped = [false; 2];
        for later in [false, true] {
            // The formats of this search: those of the first format's span, then the others.
            let span = run_span[0] != later;
            let places: Vec<usize> = (0..formats.len())
                .filter(|&at| run_span[at] == span)
                .collect();
            // The call's other searches, of which the programs that decide them so decide its
            // refusals (`ReportOutputs::other_outfmts`): its caller's and the formats of the other
            // span.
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
            let lead = FormatRefusal::first_written(places.iter().map(|&at| &formats[at].refusal));
            // What the search gives the receivers: its formats' own lines (`LaterPosts::own`; the
            // formats' runs alone come after the call's searches, `search_formats_alone`).
            let mut warnings = vec![LaterPosts::default(); places.len()];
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
                formats[at].refusal = SpanCalls::given_back(calls.as_ref(), refusal);
            }
            stopped[usize::from(later)] =
                lead.is_some_and(|lead| formats[places[lead]].refusal.refused());
            let [first_stopped, later_stopped] = stopped;
            // The later search's lines, after its search and before its error.
            let mut new = match later {
                false => Vec::new(),
                true => new_posts(&first_copy, &later_lines),
            };
            if let Some(receivers) = later_warnings.as_deref_mut() {
                for (&at, posts) in places.iter().zip(&warnings) {
                    if let Some(receiver) = receivers.get_mut(at) {
                        if !first_stopped {
                            receiver.own.extend_from_slice(&new);
                        }
                        receiver.append(posts);
                    }
                }
                if later && !later_stopped {
                    let of_first = new_posts(&later_lines, &first_copy);
                    for (at, receiver) in receivers.iter_mut().enumerate().take(run_span.len()) {
                        match at {
                            // The call's first format, whose search is the first.
                            0 => receiver.copy(&of_first),
                            _ if run_span[at] == run_span[0] => {
                                receiver.own.extend_from_slice(&of_first);
                            }
                            _ => {}
                        }
                    }
                }
            }
            // They are lines of every format's run where the first search's first format stopped, else
            // of the later search's formats alone: the call's diagnostics are its first format's.
            if !first_stopped {
                new.clear();
            }
            match later {
                false => first_copy.leave_out(warnings.iter().flat_map(LaterPosts::copies)),
                true => {
                    Self::later_lines(&mut **diagnostics, html_posts, &new, &later_posts)?;
                }
            }
            SpanCalls::after_step(calls.as_ref(), usize::from(later), &mut held, result)?;
        }
        Ok(())
    }

    /// The later search's posts that the call's diagnostics take after the first search's: `new`,
    /// those that do not repeat one of the first's (`new_posts`; none, `search_apart`, but where
    /// the first search's first written format stopped), then its `-html` posts `posts`, which go
    /// to the call's receiver of them where it has one (`html_posts`).
    fn later_lines(
        diagnostics: &mut (dyn Write + Send),
        html_posts: &mut Option<&mut (dyn Write + Send)>,
        new: &[u8],
        posts: &[u8],
    ) -> anyhow::Result<()> {
        diagnostics.write_all(new)?;
        if !posts.is_empty() {
            match html_posts.as_deref_mut() {
                Some(earlier) => earlier.write_all(posts)?,
                None => diagnostics.write_all(posts)?,
            }
        }
        Ok(())
    }
}

// The rerun of a joined archive.

/// The error of a joined archive that the engine stopped (`FormatRefusal::FailsAlone`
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

    /// The rest of `write_all` of `buf` after its first write gave `first`: written until the
    /// inner writer took every byte, again after `Interrupted`; an error, or a write that takes
    /// nothing (`WriteZero`), ends it.
    #[cold]
    #[inline(never)]
    fn write_rest(&mut self, buf: &[u8], first: io::Result<usize>) -> io::Result<()> {
        let (mut rest, mut written) = (buf, first);
        loop {
            match written {
                Ok(0) => {
                    return Err(io::Error::new(
                        io::ErrorKind::WriteZero,
                        "failed to write whole buffer",
                    ))
                }
                Ok(accepted) => rest = &rest[accepted..],
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
            if rest.is_empty() {
                return Ok(());
            }
            written = self.write(rest);
        }
    }
}

impl<W: Write> Write for CountingWriter<W> {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let accepted = self.inner.write(buf)?;
        self.written += accepted as u64;
        Ok(accepted)
    }

    /// The trait's `write_all`, whose first write, which mostly takes `buf` whole, is made here: a
    /// write of a report's piece is then one call of the inner writer, not two loops over it. The
    /// count stays that of the bytes that the inner writer accepted, also where a write fails.
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        if buf.is_empty() {
            return Ok(());
        }
        match self.write(buf) {
            Ok(accepted) if accepted == buf.len() => Ok(()),
            first => self.write_rest(buf, first),
        }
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
    /// The engine stopped it (`ArchiveDiverged`) after `written` bytes: the caller runs it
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

/// The command of the rerun of the archive of a call whose command is `command` (psiblast's,
/// deltablast's, or blastp's arguments of a search of theirs; any other command is returned as it
/// is): every option is kept, as the options of the PSSM files change the archive
/// (`-out_ascii_pssm` the PSSM it saves, the saves their posts in its messages), but the run keeps
/// none of its PSSM files (`RunFiles::unkept`) and numbers them in streams of its own
/// (`PssmVersions`). The call's PSSM files are those that the search before the rerun wrote, its
/// first format's: the rerun neither writes them again nor moves on the numbers of
/// `-save_each_pssm` or the state of the `-out_ascii_pssm` stream that the call's command shares
/// with its other searches.
pub fn rerun_command(command: Commands) -> Commands {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::run_files::RunFiles;
    match command {
        Commands::Psiblast(mut args) => {
            args.pssm_run_files = RunFiles::unkept();
            args.pssm_versions = PssmVersions::default();
            Commands::Psiblast(args)
        }
        Commands::Deltablast(mut args) => {
            args.pssm_run_files = RunFiles::unkept();
            args.pssm_versions = PssmVersions::default();
            Commands::Deltablast(args)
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
/// formats before them, where it makes a PSSM of its subjects: psiblast's search of
/// `-num_iterations` other than 1, or of one round that saves its PSSM
/// (`BlastpArgs::makes_subjects_pssm`), whose first format, which decides the search's reads of the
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
/// search of one round that saves no PSSM keeps its failing the call (`FormatRefusal::FailsCall`). The one rule of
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
/// `api::run::search_groups`) with the formats before them, where the search makes a PSSM
/// of its subjects (`joined_archives_of`, of blastp's arguments of psiblast's `command`, made only
/// where the search has an archive). None where a format's value does not parse (the search fails).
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
    super::run::grouped(command, numbers, None, false)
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
/// go to `diagnostics` and its `-html` posts to `html_posts` (`None`: the diagnostics). Where
/// `receivers` are given, one for each archive, what the run's reports write of an archive goes to
/// its receiver too (`ReportOutputs::later_warnings`): `diagnostics` alone does not tell it from
/// the posts that the run of every format makes. The library's caller gives none. The result is
/// that run's. The one run alone of a joined archive of the library's calls (`api::run`, whose
/// `run` gives each archive its place in the call, `SpanCalls::refusal`, by which the call orders
/// the errors of its searches) and of LOSAT Web's (`web/adapter` `search`).
pub fn rerun_archives<W: Write + Send>(
    command: Commands,
    archives: Vec<(&[u8], W, u64)>,
    diagnostics: &mut (dyn Write + Send),
    receivers: Option<&mut [LaterPosts]>,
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
    outputs.later_warnings = receivers;
    run(rerun_command(command), &mut outputs)
}

#[cfg(test)]
#[path = "alone_tests.rs"]
mod tests;
