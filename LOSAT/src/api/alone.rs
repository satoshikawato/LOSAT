//! The one owner of a format's run alone in a call of several formats (line RG-XT item X7-2h,
//! unit U1a): the command line writes one format per run, and where a call's shared search cannot
//! serve a format as its run alone does, the format is searched in a search of its own, by the
//! program's own search of the call's arguments (each program's `run_local_database` ends in
//! `ReportOutputs::search_spans_apart`, which holds them), so that its result is that run's.
//! Three such runs are made here:
//! - the split of the scope spans (`ReportOutputs::search_spans_apart`, `search_apart`): outfmt 5,
//!   whose scope NCBI's formatter keeps for the run, and the formats whose scope holds one query
//!   batch, searched apart where a later batch reads a record that meets an earlier batch's (line
//!   RG-XT item X7-2h V1), the call failing with the error of the formats' lowest place
//!   (`SpanCalls`, `CallPlace`, by which `api::run` also orders the errors of its searches);
//! - the error of a format's run alone where only that run decides it (`AloneStop`: BLASTP's later
//!   format whose batches' prefetch stops where the call's first format goes on), made by the
//!   search of that format alone (`ReportOutputs::alone_stop_errors`), its sink of the kind of the
//!   format's (`alone_sink`);
//! - the rerun of psiblast's archive (`-outfmt 11`) that shared another format's search of rounds
//!   and had to stop (`LOSAT_X_PSIARCH`, `BlastpArgs::archive_joins`), below.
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
//! - its search has no other format (`ReportOutputs::other_outfmts` empty), as every search of
//!   psiblast's calls answers a lookup's throw with its own formats' runs alone
//!   (`blastp::report_prep::run_answers`); the archive looks no subject up
//!   (`FormatThrow::Unread`), so its run never ends at such a throw;
//! - its command keeps every option of the call's and writes no PSSM file (`rerun_command`).
//!
//! The call's arguments are copied for a format's run alone only where the call has one to make
//! (PLAN_X72H rule 4): the later search of the split takes a copy only where the spans are searched
//! apart, a run alone of a format whose error is its own takes one only for such a format (BLASTP's
//! search keeps the call's arguments for it), and the library's rerun of an archive takes the
//! call's command only where an archive stopped (`api::run` keeps it). LOSAT Web's search takes its
//! command, so the adapter keeps a copy for the rerun where the archive joins a search of rounds.
//!
//! No NCBI counterpart: NCBI's applications write one format per run.

use std::io::{self, Write};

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

/// The formats that fail the call (`FormatRefusal::FailsCall`) in the steps of a call whose
/// formats are searched apart, where two steps have one: the two searches of
/// `ReportOutputs::search_apart`, or `api::run`'s searches of its groups and its joined archives'
/// ends. Each one's place in the call goes into its search (`FormatRefusal::FailsCallAt`), and the
/// errors with which their checks fail the call are noted by place (`failed`). Each step fails
/// with its own error, the one that its formats alone give at its own first check that refuses
/// one of them, and the call fails with the error of the lowest place of those, a refusal before
/// the round's reports before one after them (`key`, `after_step`): the error of one search's
/// `query_bioseq::per_format` of the formats in the call's order where they meet their refusals
/// at the same check, not always where they meet them at different checks of their steps.
/// `steps`: the step of each place whose format fails the call, else `None`. A call whose formats
/// that fail the call are all in one step (one of LOSAT Web, whose own format fails the call) has
/// no `SpanCalls`: its searches see their refusals as they are.
pub(crate) struct SpanCalls {
    failed: CallFailures,
    steps: Vec<Option<usize>>,
}

impl SpanCalls {
    /// The `SpanCalls` of a call whose format at each place fails the call in the step
    /// `steps[place]` (`None`: it does not fail the call), where two steps have such a format.
    pub(crate) fn of_steps(steps: Vec<Option<usize>>) -> Option<Self> {
        let mut held = steps.iter().flatten();
        let first = *held.next()?;
        held.any(|&step| step != first).then(|| Self {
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
                .map(|(format, &run)| {
                    format
                        .refusal
                        .fails_call()
                        .then_some(usize::from(run != run_span[0]))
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

    /// The order of the call's error `error` of its step `step`: whether it comes after the
    /// round's reports, and the place of its format. An error that no format's check gave is the
    /// step's own, which the run of its first format that fails the call meets alone too: that
    /// format's place (`None` where the step has none).
    fn key(&self, step: usize, error: &anyhow::Error) -> Option<(bool, usize)> {
        let place = CallPlace::of(&self.failed, error)
            .or_else(|| self.steps.iter().position(|&at| at == Some(step)))?;
        Some((
            error.is::<crate::report::query_bioseq::AfterRoundReport>(),
            place,
        ))
    }

    /// Whether a format of a step after `step` that fails the call may come before an error of
    /// order `key`.
    fn later_before(&self, step: usize, key: (bool, usize)) -> bool {
        self.steps
            .iter()
            .position(|&at| at.is_some_and(|at| at > step))
            .is_some_and(|place| (false, place) < key)
    }

    /// The call's error after its step `step` ended with `result`: `Err`, the error that ends the
    /// call now (the lowest of its steps' errors so far, where no format of a later step that
    /// fails the call may come before it, `later_before`); `Ok`, the call goes on to its next
    /// step, holding in `held` the error that such a format may come before. A step that fails
    /// is the call's error at once where `calls` is `None` (one step has every format that fails
    /// the call) or where no format's check gave it and its step has no format that fails the call.
    pub(crate) fn after_step(
        calls: Option<&Self>,
        step: usize,
        held: &mut Option<((bool, usize), anyhow::Error)>,
        result: anyhow::Result<()>,
    ) -> anyhow::Result<()> {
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
    /// of the call's first format runs first. Of the errors with which its two searches fail the
    /// call, each at its own first check that refuses one of its formats, the call fails with the
    /// one of the lowest place (a refusal before the round's reports before one after them,
    /// `SpanCalls`): an error of the first search where no format of the later one that fails the
    /// call comes before it (the later search does not run then), else the later search runs too
    /// and its error is the call's where it comes before; an error that no format's check gave
    /// (the run's) is that of its search's first format that fails the call
    /// (`SpanCalls::after_step`).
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
        let mut held: Option<((bool, usize), anyhow::Error)> = None;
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
                formats[at].refusal = SpanCalls::given_back(calls.as_ref(), refusal);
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
            SpanCalls::after_step(calls.as_ref(), usize::from(later), &mut held, result)?;
        }
        Ok(())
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
/// whose first bytes the joined search wrote already.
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
    receivers: Option<&mut [Vec<u8>]>,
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
