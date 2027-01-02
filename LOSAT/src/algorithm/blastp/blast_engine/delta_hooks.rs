//! deltablast's domain search and its PSSM of conserved domains (series PR, item PS13a): the part
//! of `CDeltaBlast::Run` before round 1. The domain search is the RPS engine on `-rpsdb`
//! (`rps_hooks`) run as a call of the preliminary stage only (`PrelimOnly::Domain`: for RPS-BLAST
//! the whole engine, traceback included, is that stage); `algorithm::rps_search::cdd_input` makes
//! the alignment of the domains of its hits, `core::psi::cd_stages` the PSSM, and the round driver
//! (`psi_round::run_queries`) searches it as a later round of psiblast. Cold and out of line:
//! blastp's default path only tests `ResolvedBlastpArgs::delta`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-215

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use anyhow::{anyhow, bail, Result};

use super::{
    database, open_search_database, run_resolved_in_pool, BlastpRanges, BlastpReports,
    BlastpSubjectSource, PrelimOnly,
};
use crate::algorithm::blastp::args::{
    BlastpArgs, BlastpCompositionMode, DeltaOptions, ResolvedBlastpArgs,
};
use crate::algorithm::blastp::hsp::BlastpHitList;
use crate::algorithm::psiblast::pssm::{cdd_query_pssm, PssmQueryRecord, PssmRequest, QueryPssm};
use crate::algorithm::pssm_search::in_pssm::{engine_score_block, query_ungapped_block};
use crate::algorithm::rps_search::cdd_input::{self, open_error, Hit};
use crate::api::local_blast::ReportOutputs;
use crate::blastinput::app::{engine_error, ErrorAfterBatchReports};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::blastinput::seq_range;
use crate::common::GapEditOp;
use crate::config::ScoringMatrix;
use crate::core::blast_hits::has_seqalign;
use crate::core::psi::{create_pssm_from_cdd, validate_cd_msa, KarlinBlk};
use crate::report::pairwise::PairwiseDatabase;
use crate::seqdb::rps::CdProfileFiles;
use crate::seqid::model::{Dbtag, ObjectId, ParsedSeqId};
use crate::stats::setup::ContextEffLengths;

/// deltablast's own part of a run: its options, and, once the first domain search needs them, the
/// domain database with the files of its profiles. Shared by the rounds of every query through
/// `ResolvedBlastpArgs::delta`.
pub(crate) struct DeltaRun {
    options: DeltaOptions,
    /// The run's `ResolvedBlastpArgs::first_query_ordinal`: above 0, a later query batch of the
    /// library's `run_batches`.
    first_query_ordinal: usize,
    lcase_masking: bool,
    /// The run's `ResolvedBlastpArgs::old_fsc`: `-searchsp` sets the process's OLD_FSC
    /// (blast_args.cpp:303-307), which the domain search reads too (blast_stat.c:922-923), though
    /// its options take neither `-searchsp`'s value nor deltablast's other options.
    old_fsc: bool,
    /// The application's settings (`set_settings`), which the domain database is opened with.
    settings: Mutex<Option<ApplicationSettings>>,
    side: Mutex<Option<Arc<DomainSide>>>,
    /// Whether the run looks the names of its subjects' taxids up (`looks_tax_names_up`), which the
    /// domain database does with `-show_domain_hits` (`open_side`).
    looks_tax_names_up: std::sync::atomic::AtomicBool,
}

/// What the searches of a run share of deltablast's domain search (`DeltaOptions::domain_run`).
/// Its clones share one state, as those of `PssmVersions` do: each search of a run resolves its own
/// clone of the run's arguments. The command line's run has one of its own; the library's calls
/// share that of their databases (`api::start::give_domain_run`).
#[derive(Clone, Default)]
pub(crate) struct DomainRun {
    /// The settings of the run's application start, which a search of records has from here; `None`
    /// on the command line, which gives its own (`give_delta_settings`).
    settings: Option<Arc<ApplicationSettings>>,
    held: Arc<Mutex<HeldDomain>>,
    /// `-show_domain_hits`: the lines of the domain database of deltablast's scope that its open
    /// did not write ([`ScopeLines`]), once a run: a later query batch takes those that the batches
    /// before it left.
    scope_lines: Arc<ScopeLines>,
}

/// The domain database of a run ([`DomainRun`]).
#[derive(Default)]
struct HeldDomain {
    database: super::HeldBlastp,
    /// Whether a search of this run opened the database: a later query batch then goes on with it.
    /// The batches before one can open none, and a session's call before is another run
    /// ([`DomainRun::begin_run`]).
    opened_in_run: bool,
    /// What the run has shown so far for the ids that its scope asked for ([`DomainSide::answers`]),
    /// for its next query batch, whose asks join those of the batches before; no other search's.
    answers: database::LoaderAnswers,
    /// `-show_domain_hits`: what the run opened for its report (`DeltaRun::open_shown_database`).
    shown: Option<ShownDomain>,
    /// What the run's query batches so far left to the next one.
    carried: Carried,
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:127-146
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:196-205
/// What NCBI's application and its options keep from one query batch to the next: the command
/// line's run searches all its batches in one search, each of the library's query batches is
/// one (`DeltaRun::take_carried`). psiblast keeps neither: it resets both after each query
/// (psiblast_app.cpp:530-532).
#[derive(Default)]
pub(super) struct Carried {
    /// Whether a PSSM search reset composition-based statistics 2 or 3 in the run's options to 1,
    /// with its warning.
    pub(super) mode_reset: bool,
    /// The Karlin-Altschul blocks that the next ASCII PSSM of a batch's first query prints
    /// (`m_AncillaryData`; `None`: that PSSM's own).
    pub(super) ascii: Option<Vec<(&'static str, KarlinBlk)>>,
}

/// `-show_domain_hits`: the domain database as the run's formatter shows it
/// (`DeltaRun::open_shown_database`).
struct ShownDomain {
    /// Its report, which the outfmt 0 prolog and epilog show before `-db`'s.
    report: Arc<PairwiseDatabase>,
    /// Whether NCBI's scope has a data loader of its own for it (`-rpsdb` does not name `-db`),
    /// which the scope asks before `-db`'s (`DeltaRun::scope_domain`).
    own_loader: bool,
}

/// Its name only: it is the run's state, not an option of it (`cli::reader::options_tests`).
impl std::fmt::Debug for DomainRun {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("DomainRun")
    }
}

impl DomainRun {
    /// This state for a search of a run whose application start has the settings `settings`.
    pub(crate) fn with_settings(&self, settings: &ApplicationSettings) -> Self {
        Self {
            settings: Some(Arc::new(settings.clone())),
            ..self.clone()
        }
    }

    /// The settings of the run's start ([`DomainRun::with_settings`]).
    pub(super) fn settings(&self) -> Option<&ApplicationSettings> {
        self.settings.as_deref()
    }

    /// A new run on the held database: a session's call after another
    /// (`api::start::HeldStart::begin_call`), or a query batch after one that panicked
    /// ([`DeltaRun`]'s `drop`).
    pub(crate) fn begin_run(&self) {
        let mut held = self.held();
        held.opened_in_run = false;
        held.answers = Default::default();
        held.shown = None;
        held.carried = Carried::default();
    }

    /// The run's state. A search that panics drops the database that it reads and starts the run
    /// anew ([`DeltaRun`]'s `drop`), so the state after a panic is good.
    fn held(&self) -> std::sync::MutexGuard<'_, HeldDomain> {
        self.held
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:677-744
/// What a domain section of `-show_domain_hits` takes of deltablast's formatter (NCBI formats the
/// domain search's results with the application's `CBlastFormat`, `PrintOneResultSet`), where
/// the section is otherwise rpsblast's report of the domain search (`DomainReports`): the
/// application's name (`ResolvedBlastpArgs::formatter_app`), `-db`'s name and report (outfmt 7's
/// `# Database:`, outfmt 5's `<BlastOutput_db>` / `<Statistics_db-*>`, and outfmt 8/9/12's
/// `Blast Database Title`), deltablast's `-matrix` (positives, middle line, and XML parameters),
/// its XML search parameters (`-evalue`, gap costs, `-seg` / `-soft_masking`,
/// `-comp_based_stats`), and whether `-outfmt 11` skips the domain section (`-num_iterations 1`,
/// `deltablast_app.cpp:360-362`) or formats it as pairwise (`-num_iterations` other than 1,
/// `deltablast_app.cpp:409-418`).
#[derive(Debug)]
pub(crate) struct DomainFormatter {
    /// `-db` as NCBI keeps it (`# Database:` in outfmt 7, `<BlastOutput_db>` in outfmt 5).
    pub(crate) database_name: Vec<u8>,
    /// deltablast's `-db` report (`<Statistics_db-num>`, `<Statistics_db-len>` in outfmt 5 and
    /// `Blast Database Title` in outfmt 8, 9 and 12).
    pub(crate) database: Option<PairwiseDatabase>,
    /// deltablast's `-matrix`.
    pub(crate) matrix: ScoringMatrix,
    /// deltablast's `-matrix` name as typed (outfmt 5 `<Parameters_matrix>` and matrix check).
    pub(crate) matrix_name: String,
    /// deltablast's `-evalue` (outfmt 5 `<Parameters_expect>`).
    pub(crate) evalue: f64,
    /// deltablast's gap costs (outfmt 5 `<Parameters_gap-open>`, `<Parameters_gap-extend>`).
    pub(crate) gap_open: i32,
    pub(crate) gap_extend: i32,
    /// deltablast's `-seg` / `-soft_masking` filter string (outfmt 5 `<Parameters_filter>`).
    pub(crate) filter: Vec<u8>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:196-199
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:544-545
    /// deltablast's `-comp_based_stats` (`cbs` in outfmt 13 to 16), not the domain search's own.
    /// 2 and 3 are 1: the search of the query's PSSM, which runs before the domain sections are
    /// written, resets them in the options that the formatter reads
    /// (`in_pssm::position_based_mode`).
    pub(crate) cbs: i32,
    /// Whether the section is a pairwise report in the run's BLAST archive
    /// ([`section_in_archive`]).
    pub(crate) in_archive: bool,
    /// The lines of the domain database of deltablast's scope not written at its open
    /// (`DomainRun::scope_lines`).
    scope_cerr: Arc<ScopeLines>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,409-418
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1472
/// Whether a domain section of `-show_domain_hits` is a pairwise report in the BLAST archive of a
/// run with `-outfmt` `outfmt`: NCBI gives the domain results of a run of rounds (not of
/// `one_round`) to `PrintOneResultSet` for every format, and that function knows no archive and
/// goes on to the pairwise report. The one place that decides it.
pub(crate) fn section_in_archive(outfmt: impl AsRef<[u8]>, one_round: bool) -> bool {
    !one_round && super::blastp_is_archive(outfmt)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
/// `-show_domain_hits`: the lines of the alias files' id lists of the domain database that
/// deltablast opens for its scope (`DeltaRun::open_shown_database`) where its open did not build
/// the OID list (an alias with `NSEQ`). NCBI's scope asks that database's data loader for every
/// subject whose Seq-align id it does not find as a query, of a domain section (whose subjects
/// are that database's) and of the main report (before `-db`'s loader, `DeltaRun::scope_domain`):
/// its first ask builds the list and posts the lines, once, at the first batch whose domain
/// section or, where the section read nothing, whose main report or PSSM reads such a subject
/// (`DomainFormatter::scope_posts`, `DeltaRun::scope_lines`; probes `gxn.*` and `pg2n.f6c` of
/// review 2 of item dlz, S2).
#[derive(Debug, Default)]
pub(crate) struct ScopeLines(Mutex<Vec<Vec<u8>>>);

impl ScopeLines {
    /// Whether lines wait for the first ask (none took them, and the open left some).
    pub(crate) fn pending(&self) -> bool {
        !self.0.lock().expect("deltablast's scope lines").is_empty()
    }

    /// The posts of an ask of the domain loader by a batch (`asks`): the lines where no ask
    /// before took them.
    pub(crate) fn posts(&self, asks: bool) -> crate::report::diag_log::Posts {
        if !asks {
            return crate::report::diag_log::Posts::default();
        }
        crate::report::diag_log::Posts::cerr(std::mem::take(
            &mut *self.0.lock().expect("deltablast's scope lines"),
        ))
    }
}

impl DomainFormatter {
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-369
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    /// The posts of a domain section's batch where the scope reads its subjects (`reads`: the
    /// batch has a hit, and the prefetch of the domain results runs or, where it is off, a row
    /// of the section's report reads one, `common::database::rps_scope_reads`): NCBI formats the
    /// domain search's results (no RPS search of the section's own), whose subjects the scope
    /// reads through the domain database deltablast opened for it
    /// (`DeltaRun::open_shown_database`). That database builds its OID list there where its open
    /// did not: its lines once, at the first such batch (probes O4-6 and O4-8 of line RG-F3,
    /// `dlts`, `dpfs`).
    pub(crate) fn scope_posts(&self, reads: bool) -> crate::report::diag_log::Posts {
        self.scope_cerr.posts(reads)
    }
}

/// The domain sections of a batch of `-show_domain_hits` (`DeltaRun::domain_reports`): each is
/// a call of rpsblast's on the domain database (`subject_source`) with `args`, the domain search's
/// resolved arguments with deltablast's formatting options and its `DomainFormatter`, whose RPS
/// step takes the query's hit list of the batch's domain search (`CddDomains::list`,
/// `BlastpReports::domain_results`).
pub(super) struct DomainReports {
    side: Arc<DomainSide>,
    pub(super) args: ResolvedBlastpArgs,
}

impl DomainReports {
    /// The domain database, the subjects of the domain sections.
    pub(super) fn subject_source(&self) -> BlastpSubjectSource<'_> {
        BlastpSubjectSource::Database(&self.side.database)
    }
}

impl std::fmt::Debug for DeltaRun {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("DeltaRun")
            .field("options", &self.options)
            .field("first_query_ordinal", &self.first_query_ordinal)
            .field("lcase_masking", &self.lcase_masking)
            .field("old_fsc", &self.old_fsc)
            .finish_non_exhaustive()
    }
}

// No NCBI counterpart: NCBI's deltablast is one search.
/// The end of the search gives its domain database to the run's next one ([`DomainRun`]), after an
/// error too. A search that panics drops it, as it drops the database of `-db`
/// (`common::held_database::HeldDatabase`), and a query batch after it starts as a run's first.
impl Drop for DeltaRun {
    fn drop(&mut self) {
        let side = self
            .side
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take();
        if std::thread::panicking() {
            self.options.domain_run.begin_run();
            return;
        }
        let Some(side) = side else {
            return;
        };
        let side = Arc::try_unwrap(side);
        debug_assert!(
            side.is_ok(),
            "deltablast's domain database outlives its search: the next one opens it again"
        );
        if let Ok(DomainSide {
            mut database,
            shares_db,
            answers,
            ..
        }) = side
        {
            if shares_db {
                database.end_sharing();
            }
            let mut held = self.options.domain_run.held();
            held.database.give_back(database);
            held.answers = answers
                .into_inner()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
        }
    }
}

/// The domain database and the RPS search's options (NCBI's factory of the RPS-BLAST options
/// handle, with the domain inclusion threshold as its E-value and no filter).
pub(super) struct DomainSide {
    args: ResolvedBlastpArgs,
    database: database::BlastpDatabase,
    /// Whether the run has a `-db`, whose state of the warning of a UTF8String (`open_side`) and
    /// whose taxonomy database (`DeltaRun::cdd_domains`) the domain database takes.
    shares_db: bool,
    /// `.wcounts` and `.obsr`, opened by the first query's PSSM (`x_FillHitsData`), after the
    /// domain search whether it found a domain or not.
    files: Mutex<Option<Arc<CdProfileFiles>>>,
    /// `-show_domain_hits` where the scope has a loader of the domain database's own
    /// (`DeltaRun::scope_domain`): the sequences shown for the Seq-align ids asked through the
    /// run, by handle (`database::LoaderAnswers`).
    answers: Mutex<database::LoaderAnswers>,
    /// The room for the files that the domain search opens while the threads run, made once,
    /// after LOSAT's refusal of several volumes (`DeltaRun::cdd_domains`).
    room: std::sync::Once,
}

impl DomainSide {
    /// The domain database (`-rpsdb`).
    pub(super) fn database(&self) -> &database::BlastpDatabase {
        &self.database
    }

    /// Whether the domain database has several volumes, whose domain search LOSAT refuses
    /// (`DeltaRun::cdd_domains`) after their first volume's set-up (`DeltaRun::batch_set_up`).
    pub(super) fn several_volumes(&self) -> bool {
        self.database.seqdb().volumes().len() > 1
    }

    /// The sequences shown for the Seq-align ids that the scope's loaders were asked for
    /// (`database::LoaderAnswers`).
    pub(super) fn answers(&self) -> &Mutex<database::LoaderAnswers> {
        &self.answers
    }
}

/// LOSAT's refusal of a query whose letters give no Karlin-Altschul parameters in a query batch
/// of several queries, where NCBI's deltablast crashes as it makes the query's profile
/// (`DeltaRun::cdd_pssm`).
fn several_queries_invalid_refusal() -> anyhow::Error {
    anyhow!(
        "a query whose letters give no Karlin-Altschul parameters read together with other queries (with one round or -num_iterations 0 queries are read together up to 10000 letters; NCBI BLAST+'s deltablast crashes there) is not supported by LOSAT's DELTABLAST"
    )
}

/// One query's PSSM of conserved domains: what `CDeltaBlast::Run` makes for it before round 1.
pub(super) struct CddQuery<'a> {
    /// The searched query as the reader kept it (its lower case is `-lcase_masking`'s): the
    /// record, or its `-query_loc` range.
    pub(super) record: &'a FastaRecord,
    /// The query's whole record.
    pub(super) input: &'a FastaRecord,
    /// Where `record` lies in `input` (`None` without `-query_loc`).
    pub(super) placement: Option<seq_range::RecordPlacement>,
    /// The query's Seq-align id (`Query_<n>`, or the id `-parse_deflines` read).
    pub(super) id: &'a ParsedSeqId,
    /// Whether the query is alone in its query batch.
    pub(super) alone: bool,
}

/// The domain search's results of a query (`DeltaRun::cdd_domains`), which its PSSM is made of
/// (`DeltaRun::cdd_pssm`): the query's letters as the domain search's set-up leaves them in the
/// query block that the PSSM engine reads, whether they give Karlin-Altschul parameters, and the
/// final hit list of the domain search (`None` for an invalid query or one without hits).
pub(super) struct CddDomains {
    side: Arc<DomainSide>,
    letters: Vec<u8>,
    valid: bool,
    list: Option<BlastpHitList>,
    gapped_k: Option<f64>,
}

impl CddDomains {
    /// The query's final hit list of the domain search (`None` for an invalid query or one
    /// without hits), which `-show_domain_hits` reports (`DomainReports`).
    pub(super) fn list(&self) -> &Option<BlastpHitList> {
        &self.list
    }

    /// The query's RPS gapped K from the domain search (`kbp_gap_std->K`, printed in XML by
    /// `CCmdLineBlastXMLReportData::GetKappa`).
    pub(super) fn gapped_k(&self) -> Option<&f64> {
        self.gapped_k.as_ref()
    }
}

/// The PSSM of a query's conserved domains and the query of the PSSM's Bioseq, which every later
/// round reads (`bioseq_query`): the letters of the domain search's query block, the record's with
/// each O as X and the lower case of `-lcase_masking` as X. NCBI's later rounds start from that
/// Bioseq (deltablast_app.cpp:420-431): its later PSSMs are made of those letters
/// (`PsiBlastComputePssmFromAlignment`), and its round queries are made of them, without a
/// lower-case mask (`CPsiBlast` makes its query factory of the PSSM's Bioseq,
/// psiblast_impl.cpp:59-68 and 114-119), so their results carry no O message
/// (`PsiRoundIo::searched_letters`).
pub(super) struct CddPssm {
    pub(super) pssm: QueryPssm,
    pub(super) query: FastaRecord,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:196-205
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:297,326
/// What deltablast's first PSSM search resets in the shared options handle when composition-based
/// statistics 2 or 3 were given (`PsiBlastSetupScoreBlock` resets mode to 1): batch 1's search
/// strategy request keeps the given mode, while batch 1's archive and every later batch's search
/// strategy request hold 1.
#[cold]
#[inline(never)]
pub(super) fn note_handle_sets(handle: &crate::report::archive::OptionsHandle) -> Result<()> {
    use crate::report::archive::fields;
    use crate::report::archive::options::{Param, ParamValue};
    handle.set_search_sets(
        Vec::new(),
        Vec::new(),
        vec![Param::new(
            fields::COMPOSITION_BASED_STATS,
            ParamValue::Integer(1),
        )],
    )
}

impl DeltaRun {
    pub(crate) fn new(
        options: DeltaOptions,
        first_query_ordinal: usize,
        lcase_masking: bool,
        old_fsc: bool,
    ) -> Self {
        Self {
            options,
            first_query_ordinal,
            lcase_masking,
            old_fsc,
            settings: Mutex::new(None),
            side: Mutex::new(None),
            looks_tax_names_up: std::sync::atomic::AtomicBool::new(false),
        }
    }

    /// The application's settings and whether the run looks the names of its subjects' taxids up
    /// (`looks_tax_names_up`), given before the first domain search (`give_delta_settings`).
    pub(super) fn set_settings(&self, settings: ApplicationSettings, looks_tax_names_up: bool) {
        *self.settings.lock().expect("deltablast's settings") = Some(settings);
        self.looks_tax_names_up
            .store(looks_tax_names_up, std::sync::atomic::Ordering::Relaxed);
    }

    /// The application's settings (`set_settings`).
    fn settings(&self) -> Result<ApplicationSettings> {
        self.settings
            .lock()
            .expect("deltablast's settings")
            .clone()
            .ok_or_else(|| anyhow!("LOSAT internal error: deltablast has no application settings"))
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:185-193
    /// `-show_domain_hits`: NCBI opens `-rpsdb` as a sequence database after the query input and
    /// `-db`, before its formatter, which reads the database's report for the outfmt 0 prolog
    /// (`shown_database`); a database that does not open stops the run there (exit status 2,
    /// nothing written). `make_formatter` calls this where NCBI makes its formatter, before the
    /// prolog.
    /// The lines of the alias files' id lists go to `diagnostics` (`RunDiagnostics::cerr`): those
    /// of the open where it builds the OID list, then those of the formatter's opening of each name
    /// (before its error too); the open's others wait for the scope's first read
    /// (`DomainFormatter::scope_posts`). Probe O4-6 of line RG-F3 (`dlts`, `dlts2r`). NCBI's
    /// scope names a database's loader by the name and the type of the database: where `-rpsdb`
    /// is `-db`'s name (`search_db`, the same string), the scope takes `-db`'s loader, whose
    /// database is the search's (its lines are the search's), and reads the domain sections'
    /// subjects through it, so the open's other lines never come (probe O4-11 of line RG-F3:
    /// `-db dt_sqffn -rpsdb dt_sqffn` 3 lines, `-rpsdb ./dt_sqffn` 4).
    /// Once a run: a later query batch of the library shows what the batches before it opened
    /// (`HeldDomain::shown`), and the lines that wait are those that they left.
    pub(super) fn open_shown_database(
        &self,
        search_db: Option<&[u8]>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    ) -> Result<()> {
        if self.first_query_ordinal > 0 && self.options.domain_run.held().shown.is_some() {
            return Ok(());
        }
        let settings = self.settings()?;
        let Some(name) = self.options.domain.db.as_deref() else {
            return Ok(());
        };
        let name_bytes = crate::utils::os_bytes::os_str_bytes(name);
        let name = crate::seqdb::db_argument_name_bytes(&name_bytes);
        let db = crate::algorithm::common::database::open_database(
            name,
            crate::seqdb::SeqType::Protein,
            &settings,
            "DELTABLAST",
        )?;
        crate::algorithm::common::database::write_cerr_lines(diagnostics, db.take_cerr())?;
        let read = db.read_name_records(name, false);
        crate::algorithm::common::database::write_cerr_lines(diagnostics, db.take_name_cerr())?;
        read.map_err(|error| {
            crate::algorithm::common::database::database_error(error, "DELTABLAST")
        })?;
        let own_loader = search_db != Some(name);
        let scope_cerr = db.take_search_cerr();
        let run = &self.options.domain_run;
        *run.scope_lines.0.lock().expect("deltablast's scope lines") =
            if own_loader { scope_cerr } else { Vec::new() };
        let report = Arc::new(crate::algorithm::common::database::pairwise_database(&db));
        run.held().shown = Some(ShownDomain { report, own_loader });
        Ok(())
    }

    /// `-show_domain_hits` with a domain loader of the scope's own (`ShownDomain::own_loader`).
    fn own_loader(&self) -> bool {
        self.options.show_domain_hits
            && (self.options.domain_run.held().shown.as_ref()).is_some_and(|shown| shown.own_loader)
    }

    /// Whether the run reports each query's domain search (`-show_domain_hits`).
    pub(super) fn show_domain_hits(&self) -> bool {
        self.options.show_domain_hits
    }

    /// What the query batches before this search left to it: nothing in a run's first search, which
    /// is no later query batch. (A batch in which `-query_loc` leaves no query is the run's last: a
    /// record left out adds nothing to the size of its batch, `seq_range::next_ranged_batch`.)
    pub(super) fn take_carried(&self) -> Carried {
        let carried = std::mem::take(&mut self.options.domain_run.held().carried);
        match self.first_query_ordinal {
            0 => Carried::default(),
            _ => carried,
        }
    }

    /// Leaves `carried` to the run's next query batch.
    pub(super) fn leave_carried(&self, carried: Carried) {
        self.options.domain_run.held().carried = carried;
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    /// `-show_domain_hits`: the domain database whose BLAST database data loader NCBI's scope asks
    /// before `-db`'s (priority 9 before 10) for the Seq-align id of a subject of the main search
    /// (`ListedTitles::domain_shown`); `None` without the option, before the domain search opened
    /// it, and where `-rpsdb` names `-db` (the scope then takes `-db`'s loader,
    /// `open_shown_database`).
    pub(super) fn scope_domain(&self) -> Option<Arc<DomainSide>> {
        if !self.own_loader() {
            return None;
        }
        self.opened_side()
    }

    /// The domain search's side, where the run's first query opened it (`side`).
    pub(super) fn opened_side(&self) -> Option<Arc<DomainSide>> {
        self.side
            .lock()
            .expect("deltablast's domain database")
            .clone()
    }

    /// `-show_domain_hits` with a domain loader of the scope's own (`scope_domain`): the lines that
    /// its first ask posts ([`ScopeLines`]), for the main report's batches.
    pub(super) fn scope_lines(&self) -> Option<&ScopeLines> {
        self.own_loader()
            .then_some(&*self.options.domain_run.scope_lines)
    }

    /// `-show_domain_hits`: the domain database's report for the outfmt 0 prolog and epilog
    /// (`open_shown_database`); `None` without the option.
    pub(crate) fn shown_database(&self) -> Option<Arc<PairwiseDatabase>> {
        let held = self.options.domain_run.held();
        held.shown.as_ref().map(|shown| Arc::clone(&shown.report))
    }

    /// `-show_domain_hits`: the domain sections' calls of a batch whose domain search gave
    /// `domains` (`DomainReports`), for deltablast's arguments `args`, its `-db` (`database`),
    /// and whether the run is one round (`one_round`, [`section_in_archive`]); `None` without the
    /// option (or a batch without a searched query).
    pub(super) fn domain_reports(
        &self,
        args: &ResolvedBlastpArgs,
        database: Option<&database::BlastpDatabase>,
        domains: &[CddDomains],
        one_round: bool,
    ) -> Option<DomainReports> {
        if !self.options.show_domain_hits {
            return None;
        }
        let side = Arc::clone(&domains.first()?.side);
        let mut report = side.args.clone();
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
        // The formatter's options are deltablast's; the search's (and so the statistics of the
        // footer, the identities and rpsblast's table writer) stay the domain search's.
        report.parse_deflines = args.parse_deflines;
        report.subject_ids_read = args.subject_ids_read;
        report.show_gis = args.show_gis;
        report.html = args.html.clone();
        report.is_html = args.is_html;
        report.out = args.out.clone();
        report.outfmt = args.outfmt.clone();
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:492-496
        // The run's archive saves what its handler posts of the section, as of any report.
        report.archive = args.archive.clone();
        report.max_target_seqs = args.max_target_seqs;
        report.num_descriptions = args.num_descriptions;
        report.num_alignments = args.num_alignments;
        report.formatting = args.formatting;
        report.sort = args.sort;
        report.num_threads = args.num_threads;
        report.first_query_ordinal = args.first_query_ordinal;
        // What the scope gives the queries it drops before the reports
        // (`refuse_held_xml2_reports`), which the domain sections show as the run's reports do.
        report.dropped_queries = Arc::clone(&args.dropped_queries);
        let database_name = database.map_or_else(Vec::new, |db| db.name().to_vec());
        let shown_db = database.map(|db| db.pairwise_database());
        let filter = crate::report::blast_xml::filter::filter_string(
            None,
            args.seg.filter_options(),
            None,
            None,
            args.soft_masking,
        );
        report.domain_formatter = Some(Arc::new(DomainFormatter {
            database_name,
            database: shown_db,
            matrix: args.scoring.matrix,
            matrix_name: args.matrix_name.clone(),
            evalue: args.evalue,
            gap_open: args.scoring.gap_open,
            gap_extend: args.scoring.gap_extend,
            filter,
            cbs: i32::from(
                args.comp_based_stats.mode != BlastpCompositionMode::NoCompositionBasedStats,
            ),
            in_archive: section_in_archive(
                crate::utils::os_bytes::os_str_bytes(&args.outfmt),
                one_round,
            ),
            scope_cerr: Arc::clone(&self.options.domain_run.scope_lines),
        }));
        Some(DomainReports { side, args: report })
    }

    /// Opens `-rpsdb` and checks the domain search options (`-domain_inclusion_ethresh`), as
    /// `CDeltaBlast::x_FindDomainHits` does before the query splitter and query setup checks.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-90,195-215
    pub(super) fn open_domain_side(
        &self,
        diagnostics: &mut (dyn std::io::Write + Send),
        archive: Option<&crate::report::archive::ArchiveHandle>,
        main_database: Option<&database::BlastpDatabase>,
    ) -> Result<()> {
        let _ = self.side(diagnostics, archive, main_database)?;
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-90
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:158-164
    /// The set-up of the domain search of a query batch (`records`: the batch's searched queries,
    /// the first of them the run's query `start`; `scopes`: the run's, as
    /// `rps_hooks::rps_volume_error`'s) where the search does not set it up: a batch whose PSSM
    /// engine fails (`stop`, `QueryBatches::stop_set_up`; its domain search and each query's steps
    /// up to the failing one follow, `psi_round::search_delta_batch` with its stop), and every
    /// batch of a domain database of several volumes (`DomainSide::several_volumes`), whose search
    /// LOSAT refuses (`cdd_domains`): its RPS files and score block (`rps_hooks::rps_set_up`, the
    /// first volume's, as NCBI's `CLocalBlast` of `-rpsdb` sets them up before it searches) with
    /// the reader's messages of the run's scopes (no batch the scopes refuse comes here: its
    /// refusal comes first). NCBI's errors of those files come in every batch before LOSAT's
    /// refusal; those of the profile files (`.wcounts`, `.obsr`), which NCBI opens after the
    /// domain search, do not (`cdd_domains`). Another batch's set-up is its search's
    /// (`rps_hooks::rps_search`). Out of line: it runs once per batch, and inlined into the
    /// per-query driver (`psi_round::search_delta_batch`) it changed which of that driver's
    /// per-query callees LLVM inlines (review of #2333's cost).
    #[inline(never)]
    pub(super) fn batch_set_up(
        &self,
        args: &ResolvedBlastpArgs,
        (records, scopes, start): (
            &[FastaRecord],
            Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
            usize,
        ),
        stop: bool,
        diagnostics: &mut (dyn std::io::Write + Send),
        main_database: Option<&database::BlastpDatabase>,
    ) -> Result<()> {
        let side = self.side(&mut *diagnostics, args.archive.as_ref(), main_database)?;
        if !stop && !side.several_volumes() {
            return Ok(());
        }
        super::rps_hooks::rps_set_up(&side.args, &side.database, records, scopes, start)
    }

    /// The domain search's side, opened by the first query. The lines of the open that NCBI
    /// writes to its standard error stream are no messages of the run's BLAST archive
    /// (`archive`, whose handle saves what `diagnostics` writes).
    fn side(
        &self,
        diagnostics: &mut (dyn std::io::Write + Send),
        archive: Option<&crate::report::archive::ArchiveHandle>,
        main_database: Option<&database::BlastpDatabase>,
    ) -> Result<Arc<DomainSide>> {
        let mut side = self.side.lock().expect("deltablast's domain database");
        if let Some(side) = side.as_ref() {
            return Ok(Arc::clone(side));
        }
        let settings = self.settings()?;
        let opened = Arc::new(self.open_side(&settings, diagnostics, archive, main_database)?);
        *side = Some(Arc::clone(&opened));
        Ok(opened)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:53-78
    /// The domain search's side on the run's held domain database ([`DomainRun`]): a search that
    /// stands for a run of its own (another format's) writes what the opening wrote again
    /// (`common::held_database::HeldDatabase::open`); a later query batch of the run, whose batches
    /// before opened the database, goes on with it and writes nothing of the opening again.
    fn open_side(
        &self,
        settings: &ApplicationSettings,
        diagnostics: &mut (dyn std::io::Write + Send),
        archive: Option<&crate::report::archive::ArchiveHandle>,
        main_database: Option<&database::BlastpDatabase>,
    ) -> Result<DomainSide> {
        // deltablast made the domain search's arguments (`DeltaOptions::domain`). A threshold of 0
        // or less is NCBI's options error of the domain search, which comes after the domain
        // database is opened (below): the check of its options runs where the search does.
        let ethresh = self.options.domain_inclusion_ethresh;
        let mut held = self.options.domain_run.held();
        let goes_on = self.first_query_ordinal > 0 && held.opened_in_run;
        let mut unwritten = std::io::sink();
        let diagnostics: &mut (dyn std::io::Write + Send) =
            if goes_on { &mut unwritten } else { diagnostics };
        let archive = archive.filter(|_| !goes_on);
        let mut args: BlastpArgs = (*self.options.domain).clone();
        args.matrix_search = Some(settings.matrix_search.clone());
        let mut resolved = args.check_options(diagnostics)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:922-923
        // The process's OLD_FSC, which deltablast's `-searchsp` sets (row `db.dl.fsc.6`): the
        // domain search then has no Gumbel block, as its own resolve gives only for the variable.
        resolved.old_fsc = self.old_fsc;
        // The opening's alone (`BlastpDatabase::open_held`): the domain search numbers its queries
        // from 0 in every batch (`resolved`).
        if goes_on {
            args.first_query_ordinal = self.first_query_ordinal;
        }
        let mut outputs = ReportOutputs {
            formats: Vec::new(),
            diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        };
        let mut database = open_search_database(
            &args,
            &mut resolved,
            None,
            settings,
            &mut outputs,
            archive,
            &mut held.database,
        )?
        .ok_or_else(|| anyhow!("LOSAT internal error: deltablast opened no domain database"))?
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259,360-380
        // The run's rule in place of that of a call without formats: `-show_domain_hits`
        // puts the domain database in the scope, whose loader then looks names up where a
        // report, a prefetch or a PSSM of the run loads a subject; without it no loader
        // reads the domain database.
        .reading_tax_names(
            self.options.show_domain_hits
                && self
                    .looks_tax_names_up
                    .load(std::sync::atomic::Ordering::Relaxed),
        );
        held.opened_in_run = true;
        // The batches before asked NCBI's loaders, which keep what they found through the run.
        let answers = Some(std::mem::take(&mut held.answers)).filter(|_| goes_on);
        drop(held);
        // NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:307-308
        // NCBI's warning of a UTF8String header comes once per process, of `-db`'s reads or of
        // the domain database's (the domain search's, a domain section's): the two databases have
        // one state of it from here (`SeqDb::share_utf8_post_of`; WQA walk F2, BATCH_SIZE=1 with
        // `-db`'s post in a batch before the domain search's).
        if let Some(main) = main_database {
            database.share_utf8_post_of(main);
        }
        // The domain search makes no formatter and is opened after the prolog (its first round):
        // its names are opened again at its opening, without their lines
        // (`BlastpDatabase::open_names_without_formatter`), and its database's headers are read
        // there (`BlastpDatabase::read_at_formatter`; line D35-E1), where its refusal of a Seq-id
        // variable came before.
        database.open_names_without_formatter(resolved.db_mask.is_some())?;
        database.read_at_formatter()?;
        super::rps_hooks::take_scoring(&mut resolved, &database);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1518-1523
        if ethresh <= 0.0 {
            return Err(crate::algorithm::psiblast::pssm::blast_options_error(
                "expect value or cutoff score must be greater than zero",
            ));
        }
        Ok(DomainSide {
            args: resolved,
            database,
            shares_db: main_database.is_some(),
            files: Mutex::new(None),
            answers: Mutex::new(answers.unwrap_or_default()),
            room: std::sync::Once::new(),
        })
    }

    /// The domain search of a query batch's queries (`CDeltaBlast::x_FindDomainHits`: one
    /// `CLocalBlast` of the batch's query factory), before the first query's PSSM: each query's
    /// letters and final hit list, which its PSSM is made of (`cdd_pssm`). A query whose letters
    /// give no Karlin-Altschul parameters has no hit list (the RPS engine searches no invalid
    /// query, and the redo reads the batch's first valid query) and fails at its own place
    /// (`cdd_pssm`). With them, the queries' moved effective lengths
    /// (`rps_hooks::RpsSearched::moved_lengths`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:89-90
    #[allow(clippy::too_many_arguments)]
    pub(super) fn cdd_domains(
        &self,
        queries: &[CddQuery<'_>],
        range_length: Option<usize>,
        pool: &crate::utils::threading::SearchPool<'_>,
        diagnostics: &mut (dyn std::io::Write + Send),
        archive: Option<&crate::report::archive::ArchiveHandle>,
        main_database: Option<&database::BlastpDatabase>,
    ) -> Result<(Vec<CddDomains>, Vec<(usize, ContextEffLengths)>)> {
        let side = self.side(&mut *diagnostics, archive, main_database)?;
        // NCBI's process has one taxonomy database (`static CTaxDBFileInfo`): the domain
        // database's lookups use `-db`'s, so its texts of opening come once (review 1 of line DBID
        // item dlz, S2).
        if let Some(main) = main_database {
            side.database.share_taxdb_of(main);
        }
        // LOSAT's refusal of a domain database of several volumes (NCBI 2.17.0 searches them,
        // probes `delta2`, `delta2_0` of PS13a's fix round 2a), where NCBI's domain search starts
        // reading them: after the open and the options' check (`open_side`), so NCBI's errors of
        // those come first (#1664's review of R6, S1: probe `d2_dih0`), and after the set-up of
        // the first volume that every such batch runs first (`DeltaRun::batch_set_up`), so NCBI's
        // errors of its `.aux`, `.loo`, `.rps` and `.freq` come first too, in every batch. The
        // errors of the first volume's `.wcounts` and `.obsr` stay behind the refusal: NCBI meets
        // them at the first query's PSSM (`fill_hits_data`), after what it writes of a domain
        // search of several volumes.
        if side.several_volumes() {
            bail!("a domain database of several volumes is not supported by LOSAT's DELTABLAST");
        }
        // Its preparation made no room (`SearchProfiles::DomainDatabase`), so that a database of
        // several volumes is refused above before its room grows the table of open files while
        // the threads run; that of one volume finds the room of `-db` (`seqdb::DOMAIN_FILES`).
        // DELTABLAST has no database mask.
        side.room.call_once(|| {
            side.database
                .seqdb()
                .reserve_on_demand_files(None, crate::seqdb::SearchProfiles::DomainDatabase);
        });
        let letters: Vec<Vec<u8>> = queries
            .iter()
            .map(|query| self.letters(query.record))
            .collect();
        let valid: Vec<bool> = letters
            .iter()
            .map(|letters| query_ungapped_block(side.args.scoring.matrix, letters).is_some())
            .collect();
        // Every query of the batch goes to the domain search, as NCBI's `CLocalBlast` of the
        // batch's query factory: its set-up (the RPS files, the score block of the `.aux`'s
        // matrix) fails for the batch whatever its queries' validity, an `.aux` without a matrix
        // name with each query's error and reader messages (`rps_hooks::rps_search`), and the
        // RPS engine searches no invalid query.
        let (lists, gapped_ks, moved_lengths) =
            match side.search(queries, range_length, pool, diagnostics) {
                Ok(found) => found,
                Err(error) => {
                    let seqdb = side.database.seqdb();
                    return Err(domain_search_error(
                        error,
                        seqdb,
                        &mut *diagnostics,
                        archive,
                    )?);
                }
            };
        let mut lists = lists.into_iter();
        let mut gapped_ks = gapped_ks.into_iter();
        let mut domains = Vec::with_capacity(queries.len());
        for (letters, valid) in letters.into_iter().zip(valid) {
            let list = lists.next().flatten().filter(|_| valid);
            let gapped_k = gapped_ks.next().filter(|_| valid);
            domains.push(CddDomains {
                side: Arc::clone(&side),
                letters,
                valid,
                list,
                gapped_k,
            });
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:89-90
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:267-275
        // `CDeltaBlast::x_FindDomainHits` builds Seq-aligns for the domain search and reads each
        // hit profile's header from `-rpsdb` before building any query's PSSM, posting NCBI's
        // UTF8String warning once per process under `[deltablast]` (and into the archive): not
        // where `-db`'s reads posted it, whose state the domain database shares (`open_side`).
        let seqdb = side.database.seqdb();
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
        // The domain search's database (`-rpsdb`, opened at the run's first domain search,
        // `open_side`, which writes its lines where its open builds the OID list) builds the list at
        // the first reads of its hits' Seq-ids: its lines once, at the first batch with a domain
        // hit, before the posts of those reads (probe O4-6 of line RG-F3).
        if domains.iter().any(|domain| {
            domain
                .list
                .as_ref()
                .is_some_and(|list| list.hsplist_count.min(list.hsplist_array.len()) > 0)
        }) {
            crate::report::diag_log::Posts::cerr(seqdb.take_search_cerr())
                .write(&mut *diagnostics, archive)?;
        }
        if !seqdb.utf8_posted() {
            'utf8: for domain in &domains {
                let Some(list) = domain.list.as_ref() else {
                    continue;
                };
                let count = list.hsplist_count.min(list.hsplist_array.len());
                for hsp_list in &list.hsplist_array[..count] {
                    if let Some(path) = seqdb
                        .location_of(hsp_list.oid)
                        .and_then(|at| seqdb.take_utf8_post_at(at))
                    {
                        let posts = crate::report::diag_log::Posts::of_lines(
                            crate::seqid::ber::utf8_string_warning(Some("deltablast"), &path),
                        );
                        posts.write(&mut *diagnostics, archive)?;
                        break 'utf8;
                    }
                }
            }
        }
        Ok((domains, moved_lengths))
    }

    /// The query's letters as the domain search's set-up leaves them in the query block that the
    /// PSSM engine reads: with `-lcase_masking` its lower case is hard-masked.
    fn letters(&self, record: &FastaRecord) -> Vec<u8> {
        if self.lcase_masking {
            let frame = crate::algorithm::blastp::encoding::encode_protein_query_frame_lcase(
                record.seq(),
                None,
                false,
                false,
            );
            frame.aa_seq[1..=record.seq().len()].to_vec()
        } else {
            let encoded = crate::algorithm::blastp::encoding::encode_protein_sequence(record.seq());
            encoded.aa_seq[1..=encoded.aa_len].to_vec()
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:151-165
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:412-432
    /// `CCddInputData::Process` of the query's domain hits (`domains`), which the PSSM engine runs
    /// before it validates the query and makes the PSSM: the query's kept hits, the open of
    /// `-rpsdb`, its profile files and the lookup of the hits' Seq-ids
    /// (`DomainSide::fill_hits_data`), and the multiple alignment of the hits' profiles.
    fn cdd_msa(
        &self,
        args: &ResolvedBlastpArgs,
        query: &CddQuery<'_>,
        domains: &CddDomains,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<crate::core::psi::PsiCdMsa> {
        let CddDomains {
            side,
            letters,
            list,
            ..
        } = domains;
        let range_start = query.placement.map_or(0, |placement| placement.offset);
        let hits = side.hits(list.as_ref(), range_start)?;
        // A Seq-align without its E-value is NCBI's error (exit 3), before `-rpsdb` opens again.
        let hits = cdd_input::included_hits(hits, self.options.domain_inclusion_ethresh)
            .map_err(engine_error)?;
        let hits = cdd_input::remove_multiple_cd_hits(hits)
            .map_err(|refusal| anyhow!(refusal.message()))?;
        // The files open after the domain search, also for a query without a hit.
        let files = side.fill_hits_data(&hits, &mut *diagnostics, args.archive.as_ref())?;
        cdd_input::build_msa(letters, &hits, &files, range_start)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:412-432
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi.c:233-260
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:220-236
    /// The query of a batch whose PSSM engine fails at it (`SetUpStop::at`: no letters, or a read
    /// past the end of an earlier record): `CCddInputData::Process` runs first (`cdd_msa`,
    /// `DomainSide::fill_hits_data`): the reopen of `-rpsdb`, whose lines come as that function
    /// says (where the query keeps a hit in row `db.aff.dl.dtn.srep.6`), and the profile files,
    /// whose failure is NCBI's error (NCBI 2.17.0 probes of review 1 of line RL4 item
    /// deltablast-rpsdb-nomatrix-row, rows `db.dl.rpsonly.efirst.6`, `db.aff.dl.dtn.srep.6`), then
    /// the lookup of the kept hits' Seq-ids (from the source: no row has a stopping query with a
    /// kept hit); the engine's error that follows is the batch's (the caller's).
    pub(super) fn cdd_stop(
        &self,
        args: &ResolvedBlastpArgs,
        query: &CddQuery<'_>,
        domains: &CddDomains,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<()> {
        self.cdd_msa(args, query, domains, diagnostics).map(|_| ())
    }

    /// The PSSM of the query's conserved domains, from its domain search's results (`domains`,
    /// `cdd_domains`), made right before the query's round 1 (`CDeltaBlast::Run`, after the search
    /// of the query before): `CCddInputData` and the PSSM engine, with the PSSM's files as the
    /// options ask (`request`); the lines of its database's reopening go to `diagnostics`.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:93-150
    pub(super) fn cdd_pssm(
        &self,
        args: &ResolvedBlastpArgs,
        request: &PssmRequest,
        query: &CddQuery<'_>,
        domains: &CddDomains,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<CddPssm> {
        let CddDomains {
            side,
            letters,
            valid,
            list: _,
            gapped_k: _,
        } = domains;
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:95-97
        // A query whose letters give no Karlin-Altschul parameters has no Seq-align set in the
        // domain search's results, which `CCddInputData` refuses (`NULL alignments`, exit 3; NCBI
        // 2.17.0 probes `x1`, `x1_it2`, `x2_it2`, `xs_it2` of PS13a's fix round 1) where the query is
        // alone in its batch. In a batch of several queries NCBI's deltablast crashes there
        // (exit 139, probes `x2`, `xs`, `sxs`).
        if !*valid {
            if query.alone {
                return Err(engine_error("NULL alignments"));
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:220-236
            // There NCBI's `x_FillHitsData` runs before it crashes, without a hit: `-rpsdb`
            // opened again, with the lines of that open where it builds the OID list (no hit to
            // look up, so none at a first lookup; probes `e2ax`, `e2xa` of O4-9 of line RG-F3),
            // then the profile files (`CBlastRPSInfo` of `fDeltaBlast`), whose failure is NCBI's
            // error (an RPS-only `-rpsdb` without `.wcounts`: NCBI 2.17.0 probe `xs` of line RL4
            // item deltablast-rpsdb-nomatrix-row, row `db.dl.rpsonly.xs.6`), then LOSAT's refusal.
            side.fill_hits_data(&[], &mut *diagnostics, args.archive.as_ref())?;
            return Err(several_queries_invalid_refusal());
        }
        let msa = self.cdd_msa(args, query, domains, diagnostics)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:412-445
        let (matrix, sbp) = engine_score_block(
            &args.matrix_name,
            args.scoring.gap_open,
            args.scoring.gap_extend,
            letters,
        )?
        .map_err(|message| engine_error(&message))?;
        let Some(sbp) = sbp else {
            bail!(
                "-matrix IDENTITY is not supported by LOSAT's DELTABLAST (the matrix has no frequency ratios)"
            );
        };
        // The search's matrix gives the query Karlin-Altschul parameters where the domain search's
        // did (above); a matrix where it does not is LOSAT's refusal, not reached with NCBI's
        // matrices (`tests::every_letter_set_gives_a_karlin_block_under_every_matrix_or_none`).
        if query_ungapped_block(matrix, letters).is_none() {
            bail!(
                "a query whose letters give Karlin-Altschul parameters with the domain search's matrix but not with -matrix is not supported by LOSAT's DELTABLAST"
            );
        }
        // Validate the CD alignment before checking zero-count `.wcounts` columns so NCBI's own
        // `BadProfile` errors (e.g. `iobsr < 1e-4`) come first.
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:895-903,2245-2248,2438-2440
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/ncbi_math.c:437-441
        validate_cd_msa(&msa).map_err(|error| {
            engine_error(crate::algorithm::psiblast::pssm::error_code_to_string(
                error,
            ))
        })?;
        // A `.wcounts` column whose counts sum to 0 yields NaN frequencies (0.0 divided by 0.0).
        // On a query `X` residue (NCBISTDAA 21), `_PSIComputeFreqRatiosFromCDs` sets frequency
        // ratios to 0 without using `wfreqs` (defined). On any other query residue, NaN reaches
        // `BLAST_Nint`, converting NaN to `long` (undefined behaviour in C).
        for domain in 0..msa.rows.len() {
            for (pos, &residue) in msa.query.iter().enumerate() {
                if residue != 21
                    && msa
                        .column(domain, pos)
                        .is_some_and(|col| col.wfreqs[0].is_nan())
                {
                    bail!(
                        "a profile database whose .wcounts file has a column of zero counts aligned to a non-X query residue (NCBI BLAST+ converts NaN to integer with undefined behaviour) is not supported by LOSAT's DELTABLAST"
                    );
                }
            }
        }
        let pssm = create_pssm_from_cdd(&msa, 0, &sbp).map_err(|error| {
            engine_error(crate::algorithm::psiblast::pssm::error_code_to_string(
                error,
            ))
        })?;
        let defline = crate::report::archive::defline_of(query.record);
        let pssm = cdd_query_pssm(
            request,
            pssm,
            letters,
            PssmQueryRecord {
                letters: query.record.seq(),
                id: query.id,
                title: query.record.title(),
            },
            &defline,
            &args.matrix_name,
        )?;
        Ok(CddPssm {
            pssm,
            query: bioseq_query(query.record, letters),
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:461-466
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:893-896
/// The query of the PSSM's Bioseq (`CddPssm::query`) of query record `record`: `CCddInputData`
/// copies the letters of the domain search's query block (`letters`, NCBIstdaa,
/// `DeltaRun::letters`) into the Bioseq, so its letters are the record's as the set-up left them:
/// each O an X (`GetSequenceProtein`), and with `-lcase_masking` the lower case X. The Bioseq has
/// none of the reader's messages.
fn bioseq_query(record: &FastaRecord, letters: &[u8]) -> FastaRecord {
    let mut bioseq = record.clone();
    bioseq.warnings.clear();
    bioseq.sequence = letters
        .iter()
        .map(|&letter| crate::algorithm::blastp::encoding::ncbistdaa_to_ascii(letter) as u8)
        .collect();
    bioseq
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-176 (`CATCH_ALL`)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
/// The run's error of a domain search that failed (`DomainSide::search`) on the domain database
/// `seqdb`: the error of the search's batch (`ErrorAfterBatchReports`,
/// `rps_hooks::batch_report_error`: NCBI's own, or LOSAT's refusal of a step of it) ends the run
/// as itself (NCBI's exception: exit status 255 and its archive, `cli::exit_on_native_error`, not
/// a LOSAT error that names it twice), after the lines of the domain database's OID list where
/// the failed read built it (a read of a header,
/// `common::database::failed_search_posts`; none for a failure before that, a profile's letters;
/// probes of line DBID dlz-alias-sl). Its batch error holds no read's posts
/// (`ErrorAfterBatchReports::of_batch`). Any other error as it is.
fn domain_search_error(
    error: anyhow::Error,
    seqdb: &crate::seqdb::SeqDb,
    diagnostics: &mut dyn std::io::Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> Result<anyhow::Error> {
    let failure = match error.downcast::<ErrorAfterBatchReports>() {
        Ok(failure) => failure,
        Err(error) => return Ok(error),
    };
    crate::algorithm::common::database::failed_search_posts(seqdb).write(diagnostics, archive)?;
    Ok(failure.error)
}

/// A batch's domain search (`PrelimOnly::Domain`): each query's hit list and gapped K, and the
/// queries' moved effective lengths.
type DomainSearched = (
    Vec<Option<BlastpHitList>>,
    Vec<f64>,
    Vec<(usize, ContextEffLengths)>,
);

impl DomainSide {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
    /// The domain search of the queries `queries`, one batch (`PrelimOnly::Domain`): the final
    /// hit list of each query of the RPS engine, in the coordinates of the searched letters (a
    /// `-query_loc` range's, `range_length` its length as given), as the run's searches of a
    /// range read their records.
    fn search(
        &self,
        queries: &[CddQuery<'_>],
        range_length: Option<usize>,
        pool: &crate::utils::threading::SearchPool<'_>,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<DomainSearched> {
        let records: Vec<FastaRecord> = queries.iter().map(|query| query.record.clone()).collect();
        let inputs: Vec<FastaRecord> = queries.iter().map(|query| query.input.clone()).collect();
        let placements: Option<Vec<seq_range::RecordPlacement>> =
            queries.iter().map(|query| query.placement).collect();
        let query_input = seq_range::QueryInput {
            placements: seq_range::Placements(placements.unwrap_or_default()),
            ordinals: (0..queries.len()).collect(),
            input_lengths: inputs.iter().map(|input| input.seq().len()).collect(),
            skipped: vec![false; queries.len()],
            range_length,
        };
        let mut outputs = ReportOutputs {
            formats: Vec::new(),
            diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        };
        let mut lists = Vec::new();
        let mut gapped_k = Vec::new();
        let mut moved_lengths = Vec::new();
        run_resolved_in_pool(
            self.args.clone(),
            &records,
            BlastpSubjectSource::Database(&self.database),
            "",
            "",
            &mut outputs,
            pool,
            Some(PrelimOnly::Domain {
                lists: &mut lists,
                gapped_k: &mut gapped_k,
                moved_lengths: &mut moved_lengths,
            }),
            &BlastpRanges {
                input_records: &inputs,
                query_input: &query_input,
                subject_placements: &seq_range::Placements::default(),
                subject_kept: seq_range::KeptSearched::none(),
                x_ordinal_base: 0,
                shared_batch: None,
                searched_base: 0,
                split_search_spaces: None,
            },
            &BlastpReports::prelim_only(false),
            super::x_lookup_ahead::XAheadBlock::none(),
        )?;
        Ok((lists, gapped_k, moved_lengths))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:151-165
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:335-376
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1569-1582 and 1630-1637
    /// The Seq-aligns of the domain search (one for each HSP that has one, in the lists' order) as `CHit`s: the
    /// domain's OID and Seq-align id (`domain_profile`), the HSP's E-value as the Seq-align stores
    /// it, and its aligned runs (the gaps of either sequence are dropped), at the record's query
    /// positions: the list's searched positions plus `offset`, the start of a `-query_loc` range in
    /// its record (0 without one).
    fn hits(&self, list: Option<&BlastpHitList>, offset: usize) -> Result<Vec<Hit>> {
        let offset = i32::try_from(offset)
            .map_err(|_| anyhow!("LOSAT internal error: a query range past i32 positions"))?;
        let Some(list) = list else {
            return Ok(Vec::new());
        };
        let count = list.hsplist_count.min(list.hsplist_array.len());
        let seqdb = self.database.seqdb();
        let mut ids: BTreeMap<u32, (u32, ParsedSeqId)> = BTreeMap::new();
        let mut hits = Vec::new();
        for hsp_list in &list.hsplist_array[..count] {
            let (oid, id) = match ids.entry(hsp_list.oid) {
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(domain_profile(seqdb, hsp_list.oid)?)
                }
            };
            // One of score 0 gets no Seq-align; the id of its list is read above all the same.
            for hsp in hsp_list
                .hsps
                .iter()
                .filter(|hsp| has_seqalign(hsp.raw_score))
            {
                let mut aligned = Vec::new();
                match hsp.gap_info.as_deref() {
                    None => aligned.push((
                        hsp.q_start as i32 - 1 + offset,
                        hsp.s_start as i32 - 1,
                        (hsp.q_end + 1 - hsp.q_start) as i32,
                    )),
                    Some(ops) => {
                        let mut query = hsp.q_start as i32 - 1 + offset;
                        let mut subject = hsp.s_start as i32 - 1;
                        for op in ops {
                            match *op {
                                GapEditOp::Sub(n) => {
                                    aligned.push((query, subject, n as i32));
                                    query += n as i32;
                                    subject += n as i32;
                                }
                                GapEditOp::Del(n) => subject += n as i32,
                                GapEditOp::Ins(n) => query += n as i32,
                            }
                        }
                    }
                }
                hits.push(cdd_input::hit_of_segments(
                    id.clone(),
                    *oid,
                    crate::report::serial::seqalign::seqalign_evalue(hsp.e_value),
                    aligned,
                ));
            }
        }
        Ok(hits)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:220-236
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:417-423
    /// `CCddInputData::x_FillHitsData` of a query's kept hits (`hits`, empty where it keeps none):
    /// `-rpsdb` opened again, without a list, then the profile files (`profile_files`), whose
    /// failure is NCBI's error, then each kept hit's Seq-id looked up (`SeqidToOid`, `fill_oids`).
    /// The lines of that open (`SeqDb::reopen_cerr`) come at the open where it builds the OID list
    /// (probe O4-6 of line RG-F3), else at the first lookup, after the files (none there where no
    /// hit is looked up; without `.wcounts` NCBI writes the domain search's line, then the files'
    /// error: probe `dtn.nowc` of line DBID item dlzpig255).
    fn fill_hits_data(
        &self,
        hits: &[Hit],
        diagnostics: &mut (dyn std::io::Write + Send),
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> Result<Arc<CdProfileFiles>> {
        let seqdb = self.database.seqdb();
        let (at_open, at_first_use) = seqdb.reopen_cerr().at_open_and_first_use(!hits.is_empty());
        crate::report::diag_log::Posts::cerr(at_open).write(&mut *diagnostics, archive)?;
        let files = self.profile_files()?;
        crate::report::diag_log::Posts::cerr(at_first_use).write(&mut *diagnostics, archive)?;
        fill_oids(seqdb, hits)?;
        Ok(files)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:576-592
    /// `.wcounts` and `.obsr` of the domain database, opened once.
    fn profile_files(&self) -> Result<Arc<CdProfileFiles>> {
        let mut files = self.files.lock().expect("deltablast's profile files");
        if let Some(files) = files.as_ref() {
            return Ok(Arc::clone(files));
        }
        let base = self.database.seqdb().volumes()[0].base().to_path_buf();
        let opened = CdProfileFiles::open(&base, "DELTABLAST").map_err(open_error)?;
        let opened = Arc::new(opened);
        *files = Some(Arc::clone(&opened));
        Ok(opened)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:51-69
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:793-813 (cited at
// `rps_search::volumes::report_ordinal_ids`)
/// The OID and the Seq-align id of the profile that the domain search's hit list names by the
/// ordinal id `ordinal` (`rps_search::volumes::report_ordinal_ids` renamed the lists' OIDs so for
/// the reports: an included profile's ordinal id, or one past the included ones for a profile that
/// the alias files' ranges or list leave out, `SeqDb::outside_ordinal`), the one place where
/// deltablast maps it back (`SeqDb::oid`): NCBI's Seq-aligns name every profile by the header
/// that its OID reads, whatever the ranges include, and the PSSM's lookup (`fill_oids`) and
/// columns (`cdd_input::build_msa`, `.wcounts` and `.obsr` by OID) read that OID's. A database
/// whose profiles have no parsed Seq-ids names them `gnl|BL_ORD_ID|<OID>`.
fn domain_profile(seqdb: &crate::seqdb::SeqDb, ordinal: u32) -> Result<(u32, ParsedSeqId)> {
    use crate::seqdb::SequenceHeader;
    let oid = seqdb.oid(ordinal).get();
    let header = seqdb
        .read_header_of_oid(oid)
        .map_err(|error| anyhow!("{error}"))?;
    let id = match header {
        SequenceHeader::Parsed(set) => set.alignment_id().cloned().ok_or_else(|| {
            anyhow!("a domain whose header has no Seq-id is not supported by LOSAT's DELTABLAST")
        })?,
        SequenceHeader::Ordinal(_) => ParsedSeqId::General(Dbtag {
            db: b"BL_ORD_ID".to_vec(),
            tag: ObjectId::Id(oid as i32),
        }),
    };
    Ok((oid, id))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:220-236
// NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:417-423
/// `CCddInputData::x_FillHitsData` after the profile files open: each kept hit's Seq-align id
/// looked up in the domain database `seqdb` (`CHit::FillData`'s `SeqidToOid`), in the hits' order,
/// whose OID's columns the PSSM reads. A lookup that throws on the id
/// (`SeqidLookup::throws_on_id`, such as on a `PIG` or `BL_ORD_ID` id with a string tag) ends the
/// run with NCBI's exception (`cli::NativeError::exception`, exit status 255), one that fails on a
/// file with the reader's error (`common::database::database_error_of`); an id that finds another
/// profile or none is LOSAT's refusal (NCBI reads another profile's columns). One lookup for each
/// run of hits of one profile: `cdd_input::remove_multiple_cd_hits` sorts the hits by id and a
/// profile's hits have one id (a later run of the same profile looks it up again, with the same
/// answer).
fn fill_oids(seqdb: &crate::seqdb::SeqDb, hits: &[Hit]) -> Result<()> {
    use crate::algorithm::common::database::database_error_of;
    use crate::cli::NativeError;
    if hits.is_empty() {
        return Ok(());
    }
    let lookup = seqdb
        .seqid_lookup()
        .map_err(|error| database_error_of(&error, "DELTABLAST"))?;
    let mut previous = None;
    for hit in hits {
        if previous == Some(hit.oid) {
            continue;
        }
        previous = Some(hit.oid);
        let found = match lookup.seqid_to_oid(&hit.id) {
            Ok(found) => found,
            Err(error) => {
                return Err(match lookup.throws_on_id(&hit.id) {
                    Some(exception) => NativeError::exception(&exception).into(),
                    None => database_error_of(&error, "DELTABLAST"),
                })
            }
        };
        if found != Some(hit.oid) {
            bail!(
                "a domain database in which the Seq-align id of a profile finds another profile or none is not supported by LOSAT's DELTABLAST"
            );
        }
    }
    Ok(())
}

#[cfg(test)]
#[path = "delta_hooks_tests.rs"]
mod tests;
