//! psiblast's rounds of a FASTA query (`-num_iterations` other than 1; series PS, item PS5a) and of
//! a PSSM query (`-in_pssm` with `-num_iterations` other than 1 or a PSSM file, item PS5b):
//! the plan of a run (`PsiRoundPlan`), NCBI's iteration state (`IterationState`, a port of
//! `CPsiBlastIterationState`), the inclusion set of a round (`InclusionSet`), what one round's
//! search hands the round driver (`PsiRoundIo`, `RoundOutcome`) and the PSSM files the driver
//! writes between rounds (`RoundFiles`). The driver itself runs blastp's engine once per round per
//! query (`blastp::blast_engine::psi_round`).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-321

use std::collections::BTreeMap;
use std::io::Write as _;
use std::sync::Arc;

use anyhow::Result;

use super::in_pssm_files::InPssmRounds;
use super::pssm::{OutputFileReset, PsiblastPssmOptions, PssmFileCheck, PssmRequest};
use crate::algorithm::pssm_search::in_pssm::InPssmFile;
use crate::report::db_subject::ParsedSubject;

/// The rounds of a psiblast run of FASTA queries or of a PSSM query: `-num_iterations` (0: until
/// convergence), the PSSM engine's options and files (`-pseudocount`, `-out_pssm`,
/// `-out_ascii_pssm`, `-save_each_pssm`), `-save_pssm_after_last_round`, and the input PSSM of
/// `-in_pssm` (`input`).
#[derive(Debug, Clone, PartialEq)]
pub struct PsiRoundPlan {
    pub(crate) num_iterations: u32,
    pub(crate) request: std::sync::Arc<PssmRequest>,
    pub(crate) save_last: bool,
    pub(crate) input: Option<InPssmRounds>,
}

impl PsiRoundPlan {
    /// The plan of psiblast's options with rounds (`PsiblastPssmOptions::rounds`; `None`
    /// without), with the PSSM file of `-in_pssm` (`file`) and LOSAT's refusal of a file it cannot
    /// write back as NCBI does, made once the database is opened (`in_pssm_files::rounds_input`).
    pub(crate) fn of(options: &PsiblastPssmOptions, file: Option<InPssmFile>) -> Option<Self> {
        let num_iterations = options.rounds?;
        let request = PssmRequest {
            asn_path: options.out_pssm.clone(),
            ascii_path: options.out_ascii_pssm.clone(),
            save_each: options.save_each_pssm,
            pseudocount: options.pseudocount,
            versions: options.versions.clone(),
            run_files: options.run_files.clone(),
        };
        let input = file.map(|file| super::in_pssm_files::rounds_input(file, &request));
        Some(Self {
            num_iterations,
            request: std::sync::Arc::new(request),
            save_last: options.save_pssm_after_last_round,
            input,
        })
    }

    /// The PSSM files of the run, for the check before the search (`check_pssm_files`); `None`
    /// without `-out_pssm` and `-out_ascii_pssm`.
    pub(crate) fn file_request(&self) -> Option<&PssmRequest> {
        (self.request.asn_path.is_some() || self.request.ascii_path.is_some())
            .then_some(&self.request)
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/psiblast_iteration.hpp:89
// NCBI keeps the handles of the Seq-align ids (`set<CSeq_id_Handle>`), so two sequences of one id
// are one entry there: the second is "found again" when it is new, and the search converges before
// it is in the model. LOSAT keeps the sequences.
/// A round's inclusion set (`CPsiBlastIterationState::TSeqIds`): the records of the subjects that
/// it includes. A record is the ordinal id of a sequence that stands for its copies (a `-subject`
/// record's index), the same one over a query's rounds (`common::database::EarlierRecords`); with
/// it, the definition lines by which a later round knows a copy.
#[derive(Debug, Clone, Default)]
pub(crate) struct InclusionSet(BTreeMap<u32, Option<Arc<ParsedSubject>>>);

impl InclusionSet {
    /// Adds the record `record`, of which `subject` is a copy (`None` without parsed Seq-ids).
    pub(crate) fn insert(&mut self, record: u32, subject: Option<Arc<ParsedSubject>>) {
        self.0.entry(record).or_insert(subject);
    }

    pub(crate) fn contains(&self, record: u32) -> bool {
        self.0.contains_key(&record)
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn is_subset(&self, other: &Self) -> bool {
        self.0.keys().all(|&record| other.contains(record))
    }

    /// The records with parsed Seq-ids, each with a copy of it.
    pub(crate) fn parsed(&self) -> impl Iterator<Item = (u32, &ParsedSubject)> {
        (self.0.iter()).filter_map(|(&record, subject)| Some((record, subject.as_deref()?)))
    }
}

impl PartialEq for InclusionSet {
    fn eq(&self, other: &Self) -> bool {
        self.0.keys().eq(other.0.keys())
    }
}

impl Eq for InclusionSet {}

/// `CPsiBlastIterationState`.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_iteration.cpp:49-131
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct IterationState {
    total: u32,
    done: u32,
    previous: InclusionSet,
    current: InclusionSet,
}

impl IterationState {
    pub(crate) fn new(num_iterations: u32) -> Self {
        Self {
            total: num_iterations,
            ..Self::default()
        }
    }

    pub(crate) fn has_more_iterations(&self) -> bool {
        Self::more(self.total, self.done)
    }

    pub(crate) fn has_converged(&self) -> bool {
        Self::converged(self.done, &self.previous, &self.current)
    }

    /// `HasMoreIterations` of a plan of `total` rounds with `done` done.
    fn more(total: u32, done: u32) -> bool {
        total == 0 || done < total
    }

    /// `HasConverged` with `done` rounds done, the last two sets being `previous` and `current`.
    fn converged(done: u32, previous: &InclusionSet, current: &InclusionSet) -> bool {
        if done <= 1 {
            return false;
        }
        if !previous.is_empty() && current.is_empty() {
            return true;
        }
        current.is_subset(previous)
    }

    /// `operator bool`: another round follows.
    pub(crate) fn go(&self) -> bool {
        self.has_more_iterations() && !self.has_converged()
    }

    /// Whether another round follows the `Advance` of `set` ([`Self::go`] of the state that
    /// [`Self::advance`] makes of it), read without making that state.
    pub(crate) fn goes_after(&self, set: &InclusionSet) -> bool {
        let done = self.done + 1;
        Self::more(self.total, done) && !Self::converged(done, &self.current, set)
    }

    /// `Advance` (`x_ThrowExceptionOnLogicError` is never reached: the driver advances only
    /// while `go`).
    pub(crate) fn advance(&mut self, set: InclusionSet) {
        debug_assert!(self.go());
        self.previous = std::mem::replace(&mut self.current, set);
        self.done += 1;
    }

    /// `GetIterationNumber`: the number of the round to run.
    pub(crate) fn number(&self) -> u32 {
        self.done + 1
    }

    /// `GetPreviouslyFoundSeqIds`: the inclusion set of the round before the current one.
    pub(crate) fn previously_found(&self) -> &InclusionSet {
        &self.current
    }
}

/// What the round driver hands one round's search (`BlastpReports::psi_round`), and what the
/// search hands back (`outcome`, filled by `blast_engine::psi_round::round_outcome` from the
/// round's Seq-aligns before the formatter's cut). What is the query's (`PsiRoundShared`) is held
/// once for all of its calls, deltablast's round 1 of a `-subject` set holding one for each
/// query and record; the call's own is here. The query's fields are read through `Deref`.
pub(crate) struct PsiRoundIo {
    pub(crate) shared: std::sync::Arc<PsiRoundShared>,
    /// deltablast's round 1, a result after the batch's first (`CDeltaBlast::Run` makes the
    /// results of the batch's queries one after another, and `CPsiBl2Seq`'s search of `-subject`
    /// one for each subject; the round's inclusion set and next PSSM are made of the first,
    /// `(*results)[0]`): this call reports its query and subject only.
    pub(crate) extra_result: bool,
    /// deltablast's round 1 of a subject set (`-subject` of two records or more), the result of a
    /// subject after the first: the messages of the search's query (its warnings, those of
    /// `PsiBlastSetupScoreBlock` too) are the first subject's result's only
    /// (`BlastBuildSearchResultSet` sizes the query's messages to the results), so this one
    /// writes none.
    pub(crate) later_subject: bool,
    /// psiblast's query that repeats an earlier record's ids (`query_batch::RepeatQuery`): that
    /// record's whole letters (the Bioseq of the scope), of which its next PSSMs are made where
    /// `pssm_letters` is `None`; its rounds search the record's (`searched_letters`).
    pub(crate) scope_letters: Option<Vec<u8>>,
    /// Boxed, and made by no later subject's result of deltablast's round 1 of a subject set
    /// (`later_subject`): only a query's first result's outcome is its round's.
    pub(crate) outcome: std::sync::Mutex<Option<Box<RoundOutcome>>>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2389
    /// The run's result reported before this call's is its query's (its round before, its
    /// subject before in deltablast's round 1 of `-subject`, or its section of deltablast's
    /// `-show_domain_hits` before round 1): the result joins the XML2 and JSON report that NCBI's
    /// formatter holds for its Seq-id (`BlastpXml::follows_query`), as the next `Iteration` of
    /// that report. Not deltablast's round 2 after round 1 of a batch of several queries, which
    /// ends with the batch's last query's result.
    pub(crate) follows_query: bool,
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:357-378
    /// deltablast's `-show_domain_hits`: the result reported before this call's is its query's
    /// domain section (`follows_query` too), whose arrival made the `-db` report held before it
    /// (the section's `Hit`s are the domain database's): this call's walk makes that report at its
    /// arrival, after the batch's prefetch as the section's arrival was with one round.
    pub(crate) follows_section: bool,
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-368
    /// deltablast's `-show_domain_hits` with one round, a `-db` call: the `-db` Bioseqs that the
    /// prefetch of the batch's domain results, which NCBI runs in the batch's scope before the
    /// batch's sections and `-db` reports, loads there (`DomainLoads`, one for the batch), which
    /// a row of the call's report that reads a subject's length alone takes
    /// (`HeldBioseq::of`); `None` for the other calls.
    pub(crate) domain_loads: Option<std::sync::Arc<crate::report::query_bioseq::DomainLoads>>,
    /// psiblast `-phi_pattern`'s rounds after round 1 (item PS8b): the batch's context 0 that
    /// PHI-BLAST's round 1 left in the options handle of the archive (`RoundOutcome::phi_handle`);
    /// `None` for the other rounds.
    pub(crate) phi_handle: Option<crate::report::archive::SearchedContext0>,
    /// psiblast's call whose archive shares the search of the formats before it at rounds
    /// (`LOSAT_X_PSIARCH`, `ArchiveShare::Checked`), in a query's first line of rounds: the next
    /// PSSM keeps the reads of the subjects that make it (`RoundOutcome::archive_keys`), with which
    /// the round driver tells whether the archive's own run would make the same
    /// (`blastp::blast_engine::psi_round::archives_at_boundary`); `false` for every other call.
    pub(crate) archive_keys: bool,
}

/// What a round's calls of one query have the same (`PsiRoundIo::shared`).
pub(crate) struct PsiRoundShared {
    /// The iteration state before this round's `Advance` (its number and previous set).
    pub(crate) state: IterationState,
    pub(crate) save_last: bool,
    /// The PSSM engine's options and the files' requests (`PsiRoundPlan::request`).
    pub(crate) request: std::sync::Arc<PssmRequest>,
    /// The Seq-id of the next PSSM's query: the PSSM query's of `-in_pssm`, `None` for a FASTA
    /// query (`Query_<n>`).
    pub(crate) query_id: Option<Box<crate::seqid::ParsedSeqId>>,
    /// Whether the query is a FASTA query (`-query`), not the PSSM's of `-in_pssm` or `-in_msa`:
    /// NCBI's loop drops it from the scope after its rounds, before its XML2 and JSON report is
    /// made (`blast_xml2::queries_dropped`).
    pub(crate) fasta_query: bool,
    /// deltablast `-num_iterations 1`: the round writes the report of a search without rounds
    /// (no "Results from round" line, no `# Iteration:` line), whose PSSM files and next PSSM
    /// the round driver still makes.
    pub(crate) silent: bool,
    /// deltablast: the letters of the round's query and of the next PSSM's, the query of the
    /// domains' PSSM's Bioseq (the record's with each O and the lower case of `-lcase_masking` as
    /// X, `delta_hooks::CddPssm`); `None` for psiblast (the record's).
    pub(crate) pssm_letters: Option<std::sync::Arc<[u8]>>,
    /// deltablast from round 2 on: round 1's ancillary data (of the first query of the batch),
    /// with which NCBI makes the last PSSM of `-save_pssm_after_last_round`
    /// (deltablast_app.cpp:569-577 reads the function's round-1 result, `results_1st_query`).
    pub(crate) first_round_ancillary: Option<Box<super::pssm::PssmAncillary>>,
}

impl std::ops::Deref for PsiRoundIo {
    type Target = PsiRoundShared;

    fn deref(&self) -> &PsiRoundShared {
        &self.shared
    }
}

impl PsiRoundIo {
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:384-398,507-524
    /// Whether the round can make a PSSM, whatever its inclusion set: another round can follow it
    /// (`-num_iterations` 0, or a round before the last) or the last PSSM is saved, and the call
    /// is not an extra result of a deltablast batch (`!extra_result`, whose results never build a
    /// PSSM). Before the round's outcome (whether it makes one, `RoundOutcome::next`), a round that
    /// cannot reads no letter of its subjects from NCBI's scope (`report::query_bioseq`).
    pub(crate) fn may_make_next(&self) -> bool {
        !self.extra_result
            && (self.save_last || self.state.total == 0 || self.state.done + 1 < self.state.total)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-166
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:114-119,172-181
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:608-623,893-896
/// The letters of the query that the search of query record `record` (`record.seq()`) searched,
/// whose O letters its result's messages name (`query_messages`): the set-up of the search's query
/// factory replaces each O with X and adds that message to the query's. deltablast's rounds
/// (`round`) search the query of the PSSM's Bioseq (`CPsiBlast` and `CPsiBl2Seq` make their query
/// factory of it), whose letters are the domain search's query block, where every O is already X
/// (`PsiRoundIo::pssm_letters`), so their results carry no O message; psiblast's later rounds keep
/// round 1's query factory (`SetPssm`), and every other search searches the record.
pub(crate) fn searched_letters<'a>(round: Option<&'a PsiRoundIo>, record: &'a [u8]) -> &'a [u8] {
    round
        .and_then(|io| io.pssm_letters.as_deref())
        .unwrap_or(record)
}

/// The outcome of a round: whether it has alignments (`HasAlignments`), its inclusion set
/// (`GetSeqIds`), the PSSM made from its Seq-aligns where NCBI makes one (after `Advance`,
/// when `itr` continues or `save_last` is set), with NCBI's error of the PSSM engine, which comes after the round's
/// report, and for a round that searched a PSSM the blocks that NCBI writes back into it
/// (`kbp_psi[0]`, `kbp_gap_psi[0]`; `in_pssm_files::InPssmRounds::written_back`).
pub(crate) struct RoundOutcome {
    pub(crate) has_alignments: bool,
    pub(crate) set: InclusionSet,
    pub(crate) next: Option<Result<super::pssm::QueryPssm>>,
    /// NCBI's warnings of the next PSSM's reads (`Failed to retrieve sequence` for each Seq-align
    /// whose read fails), which come after the round's report, before the PSSM's error, with the
    /// texts of its loads (`read_messages`).
    pub(crate) next_warnings: super::pssm::PssmReadMessages,
    /// The taxonomy texts of the next PSSM's loads in the run of some formats of the call (their
    /// positions), by read (`report_prep::give_round_texts`; none for the other formats).
    pub(crate) load_texts: Vec<(Vec<usize>, Vec<(u32, Vec<u8>)>)>,
    pub(crate) searched: Option<(crate::core::psi::KarlinBlk, crate::core::psi::KarlinBlk)>,
    /// The result sets of the round (BLAST XML's `Iteration`s): 1, or PHI-BLAST's results (item
    /// PS8b, `PhiCall::results`: its pattern occurrences, one for a query that is not searched).
    pub(crate) result_sets: usize,
    /// PHI-BLAST's round 1 (item PS8b): its batch's context 0 as the options handle keeps it
    /// (`phi_hooks::request_searched`). NCBI's archive of each later round is written with that
    /// handle (`opts_hndl`), which the later rounds, searching with the second `SetOptions`' handle,
    /// leave as it is: its `EffectiveSearchSpace` is round 1's and it has no composition-based
    /// mode (`report_write::psi_archive`).
    pub(crate) phi_handle: Option<crate::report::archive::SearchedContext0>,
    /// deltablast: the round's ancillary data (`PsiRoundIo::first_round_ancillary` of the later
    /// rounds, and the data that the ASCII PSSM after the last PSSM prints).
    pub(crate) ancillary: Option<super::pssm::PssmAncillary>,
    /// deltablast from round 2 on, where another round follows and the last PSSM is saved: the
    /// last PSSM that NCBI saves if the next round has no alignments (this round's Seq-aligns
    /// with round 1's ancillary data), with its messages.
    pub(crate) last: Option<(
        Result<super::pssm::QueryPssm>,
        super::pssm::PssmReadMessages,
    )>,
    /// The next PSSMs of the formats of a library call whose runs read other letters for it than
    /// the call's lead walk (`next`; line RG item X7-2h PR 2, lead item b2p, option B1): the
    /// query's later rounds run once for each, with its formats only.
    pub(crate) apart: Vec<ApartPssm>,
    /// A call whose archive shares the search (`PsiRoundIo::archive_keys`): the reads of the
    /// subjects that make the PSSM made after this round (`next`; set where it is made,
    /// `PssmMaking::make`), with which the round driver tells whether the archives' own run would
    /// make the same, and stops them after this round where it may not
    /// (`api::alone::ArchiveDiverged`), as it stops those of `apart`; `None` where the round makes
    /// no PSSM or the call keeps no reads.
    pub(crate) archive_keys:
        Option<Vec<crate::algorithm::blastp::blast_engine::archive_reads::ReadKeys>>,
}

impl RoundOutcome {
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
    /// What the run alone of each of the call's `formats` formats writes while it makes its next
    /// PSSM (a call of no format: one entry, the call's): the warnings of the reads of that
    /// format's PSSM (`next_warnings`, or an apart one's) with the texts of its loads in that
    /// format's run (`load_texts`). The one place that tells whose lines they are.
    pub(crate) fn read_messages(&self, formats: usize) -> Vec<Vec<u8>> {
        (0..formats.max(1))
            .map(|format| {
                let apart = (self.apart.iter()).find(|apart| apart.formats.contains(&format));
                let warnings = apart.map_or(&self.next_warnings, |apart| &apart.next_warnings);
                let texts = (self.load_texts.iter()).find(|(of, _)| of.contains(&format));
                match texts {
                    Some((_, texts)) => {
                        let mut messages = warnings.clone();
                        messages.add_load_texts(texts.iter().cloned());
                        messages.bytes()
                    }
                    None => warnings.bytes(),
                }
            })
            .collect()
    }
}

/// A next PSSM of some formats of a round's call (`RoundOutcome::apart`): their positions in the
/// call (`formats`), the PSSM with its read messages and deltablast's last PSSM, as
/// `RoundOutcome::next`, `next_warnings` and `last` are of the call's other formats.
pub(crate) struct ApartPssm {
    pub(crate) formats: Vec<usize>,
    pub(crate) next: Result<super::pssm::QueryPssm>,
    pub(crate) next_warnings: super::pssm::PssmReadMessages,
    pub(crate) last: Option<(
        Result<super::pssm::QueryPssm>,
        super::pssm::PssmReadMessages,
    )>,
}

/// The PSSM files of a run (`SavePssmToFile`), written between the rounds: each option's
/// `CAutoOutputFileReset` (one run-level `F.N` counter each), the ASN.1 file then the ASCII one.
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:385-407 (cited at
// `pssm::PssmFiles`)
pub(crate) struct RoundFiles {
    asn: Option<OutputFileReset>,
    ascii: Option<OutputFileReset>,
    check: PssmFileCheck,
    run_files: crate::report::run_files::RunFiles,
    /// The run's `-out_ascii_pssm` stream and its failed saves (`pssm_save::AsciiStream`).
    ascii_stream: super::pssm_save::AsciiStream,
}

impl RoundFiles {
    /// `app`: the program's name in NCBI's posts and the refusals (`BlastpApp::ncbi_name`).
    pub(crate) fn new(request: &PssmRequest, app: &'static str) -> Self {
        let [asn, ascii] = request.streams();
        Self {
            asn,
            ascii,
            check: PssmFileCheck::new(app),
            run_files: request.run_files.clone(),
            ascii_stream: request.ascii_stream(),
        }
    }

    /// `SavePssmToFile` of a PSSM whose ASN.1 text is `asn` and ASCII PSSM `ascii` (each as
    /// requested), through `pssm_save`, in a run whose diagnostics are `diagnostics`. An ASN.1
    /// file that cannot be opened or written ends the run with NCBI's post and `BLAST failed to
    /// write output`, exit status 6, where NCBI's run stops with exit status 0 (after the report
    /// of the round before, or with `-in_pssm` before round 1, after the prolog;
    /// `pssm_save::save_asn`); one whose object stream fails only at its `Close` gets NCBI's posts
    /// on `diagnostics` and the run goes on, as NCBI's, to end with the write failure after its
    /// reports (`end`). An ASCII file that cannot be opened or written gets nothing and the run
    /// goes on, as with NCBI's unchecked `ofstream`, to end so too. LOSAT Web's run gives the
    /// bytes to its run files, where the null device takes them and `/dev/full` or a name that the
    /// command line cannot open fails as there.
    pub(crate) fn write(
        &mut self,
        asn: Option<super::pssm_save::AsnText<'_>>,
        ascii: Option<&super::pssm_save::InsertedText>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    ) -> Result<()> {
        use crate::report::run_files::RunFiles;
        let app = self.check.app();
        if let RunFiles::Receiver(_) = &self.run_files {
            if let (Some(stream), Some(asn)) = (self.asn.as_mut(), asn) {
                let file = stream.next_file();
                let opened =
                    self.receiver_open(crate::report::run_files::RunFileOption::OutPssm, &file)?;
                super::pssm_save::save_asn_into(
                    &self.ascii_stream,
                    opened,
                    crate::cli::NcbiStdio::receiver(),
                    asn,
                    app,
                    diagnostics,
                )?;
            }
            if let (Some(stream), Some(text)) = (self.ascii.as_mut(), ascii) {
                let file = stream.next_file();
                let written = self
                    .receiver_open(crate::report::run_files::RunFileOption::OutAsciiPssm, &file)?
                    .and_then(|mut out| out.write_all(&text.bytes));
                if written.is_err() {
                    self.ascii_stream.note_failure();
                }
            }
            return Ok(());
        }
        if let (Some(stream), Some(asn)) = (self.asn.as_mut(), asn) {
            let file = stream.next_file();
            self.check.check("-out_pssm", &file.path)?;
            super::pssm_save::save_asn(&self.ascii_stream, &file, asn, app, diagnostics)?;
        }
        if let (Some(stream), Some(text)) = (self.ascii.as_mut(), ascii) {
            let file = stream.next_file();
            self.check.check("-out_ascii_pssm", &file.path)?;
            super::pssm_save::save_ascii(&self.ascii_stream, &file, text)?;
        }
        Ok(())
    }

    /// The open of `file` of `option` in LOSAT Web's run (`RunFiles::pssm_target`): its run file
    /// (the standard output or the standard error, a pipe there: every save appends to the run's
    /// file of the stream), the null device (`io::sink`), `/dev/full` (every write fails) or the
    /// command line's open error. `Err`: LOSAT Web's refusal of the name (also before the search,
    /// `check_pssm_files`).
    fn receiver_open(
        &self,
        option: crate::report::run_files::RunFileOption,
        file: &super::pssm::PssmFile,
    ) -> Result<std::io::Result<Box<dyn std::io::Write>>> {
        use crate::report::run_files::{Opening, PssmTarget};
        let opened: std::io::Result<Box<dyn std::io::Write>> = match self
            .run_files
            .pssm_target(option.flag(), file.path.as_os_str())
        {
            PssmTarget::File(target) => file
                .open_in(&self.run_files, &target, option)
                .map(|out| Box::new(out) as Box<dyn std::io::Write>),
            PssmTarget::Stream(target) => self
                .run_files
                .open_file(&target, Opening::Append, option)
                .map(|out| Box::new(out) as Box<dyn std::io::Write>),
            PssmTarget::Discard => Ok(Box::new(std::io::sink())),
            PssmTarget::Full => Ok(Box::new(FullDevice)),
            PssmTarget::Unopened(failure) => Err(failure.error()),
            PssmTarget::Refused(reason) => anyhow::bail!("{reason}"),
        };
        Ok(opened)
    }

    /// The end of the run's rounds, after its reports and the stop of its last batch: `Err`
    /// (`BLAST failed to write output`, exit status 6) where a save of the run failed and the run
    /// went on (`pssm_save::AsciiStream::failure`); `Ok` in a batch of the library's batches, whose
    /// run's end gives the error (`AsciiStream::of_batches`).
    pub(crate) fn end(&self) -> Result<()> {
        self.ascii_stream.failure()
    }
}

/// `/dev/full` in LOSAT Web's run: every write fails.
struct FullDevice;

impl std::io::Write for FullDevice {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::from(std::io::ErrorKind::StorageFull))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
#[path = "rounds_tests.rs"]
mod tests;
