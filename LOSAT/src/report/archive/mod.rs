//! The BLAST archive (outfmt 11, `Blast4-archive`), shared by the programs.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1051-1064
//! One `Blast4-archive` per query batch is written after the batch's search, one error
//! archive when the application stops with a diagnostic (`PrintErrorArchive`). Each archive
//! is written straight to the sink, element by element (`writer`), from data the program
//! holds for its other formats.
//!
//! - `options`: the request's `algorithm-options` (the fold of NCBI's `Set*` calls);
//! - `fields`: the Blast4 parameters' names and value types, which the writer and the reader share;
//! - `bioseq`: the Bioseq of a query or subject record;
//! - `masks`: the `Blast4-mask` lists (results and the `LCaseMask` options);
//! - `writer`: the document;
//! - `read`: the reader of an archive file (`blast_formatter -archive`): its objects one after
//!   another, each as the typed request and results NCBI's `CRemoteBlast` reads; and what NCBI
//!   makes of a stored request (the options and queries of a search strategy).
//!
//! What a run keeps from one archive to the next is `RunState`: the diagnostics saved since the
//! last archive (`DiagLog`) and what the searches have set in the options handle so far
//! (`HandleCarry`); what the run's database makes of every request is the run's `OptionsHandle`,
//! which the archive and the search strategy share.
//! - `requests`: the request inputs of a batch from its records.

pub mod bioseq;
pub mod fields;
pub(crate) mod filter_string;
pub mod masks;
pub mod options;
pub(crate) mod read;
pub mod requests;
pub mod strategy;
pub mod writer;

#[cfg(test)]
mod option_walk_tests;

use crate::wording::{ERROR_PREFIXES, OUT_OF_MEMORY};
use std::borrow::Cow;
use std::ffi::OsStr;
use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::diag_log::{DiagLog, Message, ERROR, WARNING};
use crate::stats::tables::KarlinParams;
use options::OptionInputs;

pub use writer::{
    write_archive, write_error_archive, AlignSource, ArchiveRound, BatchArchive, KaBlock,
    RequestInputs, SearchedContext0,
};

/// The Karlin-Altschul block of the results (`Blast4-ka-block`) that `params` makes: the missing
/// one (-1) for a block that the ancillary data does not keep (`stats::tables::ancillary_kept`).
pub(crate) fn ka_block(params: &KarlinParams, gapped: bool) -> KaBlock {
    if !crate::stats::tables::ancillary_kept(params.lambda) {
        return KaBlock::missing(gapped);
    }
    KaBlock {
        lambda: params.lambda,
        k: params.k,
        h: params.h,
        gapped,
    }
}

/// The defline line of the Bioseq: the line as read, else `>` and the title.
pub(crate) fn defline_of(record: &FastaRecord) -> Cow<'_, [u8]> {
    match record.archive_defline() {
        Some(defline) => Cow::Borrowed(defline),
        None => {
            let mut line = vec![b'>'];
            line.extend_from_slice(&record.title);
            Cow::Owned(line)
        }
    }
}

/// How `ARCHIVE_FORMAT` makes NCBI write the archive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ArchiveEncoding {
    /// ASN.1 text (the variable is unset or empty).
    Text,
    /// ASN.1 binary (a value that starts with `bin`, in any case).
    Binary,
    /// XML (the value `xml` in any case): NCBI's XML object stream (`XmlEncoder::archive`).
    Xml,
    /// Any other value: NCBI writes nothing.
    Nothing,
}

impl ArchiveEncoding {
    /// `PrintArchive`'s reading of `ARCHIVE_FORMAT`.
    pub fn of(value: Option<&OsStr>) -> Self {
        let Some(value) = value else {
            return ArchiveEncoding::Text;
        };
        let value = value.to_string_lossy();
        if value.is_empty() {
            ArchiveEncoding::Text
        } else if value.eq_ignore_ascii_case("xml") {
            ArchiveEncoding::Xml
        } else if value.len() >= 3 && value.as_bytes()[..3].eq_ignore_ascii_case(b"bin") {
            ArchiveEncoding::Binary
        } else {
            ArchiveEncoding::Nothing
        }
    }

    /// The format of the delay buffers that the archive's stream copies as they were read
    /// (`Encoder::data_format` of its encoder); `None` where NCBI writes nothing.
    pub(crate) fn data_format(self) -> Option<crate::report::serial::asn_input::Encoding> {
        use crate::report::serial::asn_input::Encoding;
        match self {
            ArchiveEncoding::Text => Some(Encoding::Text),
            ArchiveEncoding::Binary => Some(Encoding::Binary),
            ArchiveEncoding::Xml => Some(Encoding::Xml),
            ArchiveEncoding::Nothing => None,
        }
    }

    /// The encoding the environment asks for.
    pub fn from_env() -> Self {
        Self::of(std::env::var_os("ARCHIVE_FORMAT").as_deref())
    }
}

/// Whether NCBI's `PrintErrorArchive` writes the error archive for this `-outfmt` text.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-929
/// The conversion throws (and nothing is written) for text after the number, such as
/// `11 qseqid`; the batches' archives accept such a text (`-outfmt "11 <spec>"`), only the
/// error archive does not. `TruncateSpaces` (`eTrunc_Both`) and `StringToInt` (flags 0) are
/// `ncbi_str::truncate_spaces` and `ncbi_str::string_to_int`.
pub fn writes_error_archive(outfmt: impl AsRef<[u8]>) -> bool {
    use crate::ncbi_str::{string_to_int, truncate_spaces};
    string_to_int(truncate_spaces(outfmt.as_ref()), 0)
        .is_ok_and(|value| value == crate::blastinput::app::output_format::ARCHIVE_FORMAT)
}

/// The `queue-search` request of a run, as the options handle and the arguments make it.
#[derive(Clone, Debug)]
pub struct ArchiveRequest {
    /// `blastn`, `blastp`, ...
    pub program: &'static str,
    /// The application that writes the request (`options::RequestKind::application`): the
    /// prefix of NCBI's posts of the bytes its stream replaces in it (`psiblast` for psiblast,
    /// whose `program` is `blastp`).
    pub application: &'static str,
    /// `megablast`, `psi`, `rpsblast` or `plain` (`options::service`).
    pub service: &'static str,
    /// The `algorithm-options` of the command line (what the search sets after them is the
    /// writer's `HandleCarry`).
    pub algorithm: Vec<options::Param>,
    /// `subject database "<-db as typed>"`; `None` for `-subject` (the sequences are written
    /// from the records).
    pub database: Option<Vec<u8>>,
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:359-366
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1077-1086
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:101-105
    /// `subject sequences` of a run whose subjects are an imported strategy's: its Bioseqs as
    /// read, one for each subject. NCBI adds them to the scope as they are and its archive takes
    /// them from there, whatever `-parse_deflines` says and whatever descriptors and letter
    /// coding they have, while the search reads them as `-subject` records. `None`: the
    /// Bioseqs are made from the records.
    pub(crate) subjects: Option<Arc<Vec<crate::report::serial::asn_types::Value>>>,
    /// The `Web_StepNumber` format option: psiblast's `-num_iterations` with `-db`, when it is not
    /// 0 (the search strategy's; psiblast's archive of a round has the round's number,
    /// `writer::ArchiveRound`).
    pub step_number: Option<i32>,
}

impl ArchiveRequest {
    /// The request of a run of `inputs.kind`: `database` is the `-db` argument as typed (`None`
    /// for `-subject`).
    pub(crate) fn for_inputs(inputs: &OptionInputs, database: Option<&[u8]>) -> Self {
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:289-295,305-309
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:745-751
        // psiblast's `-num_iterations` (1 by default) with `-db` (`p9.ps.q.db.itdef.f6`), none
        // for 0 or with `-subject` (`p9.ps.q.db.it0.f6`, `p9.ps.q.sub.it2.f6`).
        let step_number = inputs
            .num_iterations
            .filter(|&iterations| iterations != 0 && database.is_some());
        Self {
            program: inputs.kind.program(),
            application: inputs
                .application
                .unwrap_or_else(|| inputs.kind.application()),
            service: options::service(inputs.kind, &inputs.task),
            algorithm: options::algorithm_options(inputs),
            database: database.map(<[u8]>::to_vec),
            subjects: inputs.imported_subjects.clone(),
            step_number,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:164-173 (quoted
// at `OptionsHandle::set_database_filter`) and c++/src/algo/blast/api/effsearchspace_calc.cpp:111-121
// The request's `EffectiveSearchSpace` is `BLAST_CalcEffLengths` with the statistics' length and
// count before the setup's fallback to OID 0 (`BLAST_GapAlignSetUp`, blast_setup.c:929-937): the
// search's own value where the length is positive; nothing (0) for a length of 0 (blast_setup.c:
// 729-732); for a negative one (an alias file's `LENGTH` of 2^63 or more), no length adjustment
// (`BLAST_ComputeLengthAdjustment`'s `c < 0`, whatever the Karlin block) and an effective database
// length of 1, so the context's query length (NCBI 2.17.0: blastp 142, blastn 577 with
// `LENGTH 9223372036854775809`, probe run2 of line RG D1a-3, impl1).
/// How the `EffectiveSearchSpace` option of a searched batch's request is made.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum RequestLength {
    /// The search's own value of the batch's context 0: a positive statistics length, or
    /// `-searchsp`.
    #[default]
    Search,
    /// `BLAST_CalcEffLengths` of context 0 with the database numbers that
    /// `stats::setup::eff_lengths_database` gives for the statistics' length before the fallback
    /// (`None`: it returns at once, the option is 0), a length that is not positive
    /// (`note_archive_database_filter` refuses `-dbsize` there).
    Lengths(Option<(i64, i32)>),
}

impl RequestLength {
    /// The `EffectiveSearchSpace` option of a searched batch whose context 0 is `context0`.
    pub fn space(self, context0: writer::SearchedContext0) -> i64 {
        match self {
            Self::Search => context0.space,
            Self::Lengths(None) => 0,
            Self::Lengths(Some(_)) if context0.query_length <= 0 => 0,
            Self::Lengths(Some((db_length, num_seqs))) => {
                debug_assert!(db_length <= 0, "a request length that is not positive");
                // The Karlin block is not read for a database length that is not positive.
                crate::stats::setup::calc_eff_lengths(
                    context0.query_length,
                    db_length,
                    num_seqs,
                    &crate::stats::KarlinParams::default(),
                    0,
                    "",
                )
                .map_or(0, |lengths| lengths.eff_searchsp)
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:280-282,304-306
/// What NCBI's options handle (`m_OptsHndl`) holds for the requests of a run beyond the options
/// of the command line: the database list's parameter and how the database's statistics make the
/// `EffectiveSearchSpace` option of a searched batch (`RequestLength`), and the parameters that
/// the application and each batch's set-up set in it (`set_search_sets`). One
/// handle per run, which the archive (`ArchiveHandle`) and the search strategy
/// (`strategy::StrategyExport`) share, as NCBI's applications hand the one handle to
/// `SaveSearchStrategy` and `WriteArchive`; it is set once, where the database is opened
/// (`common::database::note_archive_database_filter`). What the searches set in the handle batch
/// by batch is carried by each writer (`HandleCarry`): the strategy's request of a batch is
/// written before the batch's search and its archive after it, and LOSAT writes some archives
/// after the searches of later batches, so each writer passes the batches at its own place.
#[derive(Clone, Debug, Default)]
pub struct OptionsHandle(Arc<HandleSets>);

/// What `OptionsHandle` holds: the database list's parameter, set where the database is opened;
/// the application's search parameters (`set_search_sets`); and the database masking's, set where
/// the formatter resolves it (after `Query is Empty!`).
#[derive(Debug, Default)]
struct HandleSets {
    filter: OnceLock<DatabaseFilter>,
    search: OnceLock<SearchSets>,
    /// `DbFilteringAlgorithmId` or `DbFilteringAlgorithmKey`, then `SubjectMaskingType`: the
    /// archive's (`blastinput::db_mask::ResolvedMask::archive_params`) and the search strategy's
    /// (`DbMaskOption::strategy_params`).
    masking: OnceLock<DatabaseMasking>,
}

/// The database masking's program options of the archive and of the search strategy, which
/// differ after the formatter's warning (`DbMaskOption::strategy_params`).
#[derive(Debug)]
struct DatabaseMasking {
    archive: Vec<options::Param>,
    strategy: Vec<options::Param>,
}

#[derive(Debug)]
struct DatabaseFilter {
    /// The `GiList`/`NegativeGiList` and `TaxidList`/`NegativeTaxidList` program options.
    list: Vec<options::Param>,
    /// How the `EffectiveSearchSpace` option of a searched batch is made.
    request_length: RequestLength,
}

/// The parameters that a run sets in the handle besides the command line's and the batches'
/// `EffectiveSearchSpace` (`OptionsHandle::set_search_sets`).
#[derive(Debug)]
struct SearchSets {
    /// Set by the application once, before the first batch.
    before_batches: Vec<options::Param>,
    /// Set by each batch's set-up, before its search space.
    each_batch: Vec<options::Param>,
    /// Set by the application after each batch, after its search space.
    after_batch: Vec<options::Param>,
}

/// What the searches of the batches that one writer of a run's requests (the archive, the search
/// strategy) has passed set in the options handle (`OptionsHandle::pass`): the parameters in the
/// order NCBI's `x_AttachValue` keeps them (appended when first set, replaced in place), which the
/// writer applies by the same rule onto the request's options (`OptionsHandle::request_sets`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HandleCarry(options::ParamList);

impl OptionsHandle {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:164-173
    /// What the database's list and statistics make of the requests: its `program-options`
    /// parameter (`DbFilterArgs::archive_parameters`), and how the `EffectiveSearchSpace` option
    /// of a searched batch is made (`RequestLength`, `common::database::note_archive_database_filter`):
    /// for a statistics length that is not positive it is not the search's own value, though the
    /// statistics of the results read the length of OID 0 (`SeqDb::statistics`). Set once per
    /// run, where the database is opened; a second setting is LOSAT's internal error.
    pub fn set_database_filter(
        &self,
        list: Vec<options::Param>,
        request_length: RequestLength,
    ) -> anyhow::Result<()> {
        let set = self.0.filter.set(DatabaseFilter {
            list,
            request_length,
        });
        anyhow::ensure!(
            set.is_ok(),
            "LOSAT internal error: the database's list is set twice in one run"
        );
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:499-504
    /// The database masking's program options of the archive (`ResolvedMask::archive_params`)
    /// and of the search strategy (`DbMaskOption::strategy_params`), which follow the list's: set
    /// once per run, where the formatter resolves the masking; a second setting is LOSAT's
    /// internal error.
    pub fn set_database_masking(
        &self,
        archive: Vec<options::Param>,
        strategy: Vec<options::Param>,
    ) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.0
                .masking
                .set(DatabaseMasking { archive, strategy })
                .is_ok(),
            "LOSAT internal error: the database masking is set twice in one run"
        );
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:257-269
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:532
    /// The parameters that the run sets in the handle after the command line's options and
    /// besides the batches' `EffectiveSearchSpace`: `before_batches` once, before the first batch
    /// (rpsblast's `CompositionBasedStats` 0 for a database without frequency ratios),
    /// `each_batch` at each batch's set-up (the RPS database's length and `.aux` costs,
    /// `rps_search::volumes::search_sets`), and `after_batch` after each batch (psiblast's reset of
    /// the composition-based statistics after PHI-BLAST's batch, `phi_hooks::note_handle_sets`, and
    /// deltablast's reset of modes 2 and 3 to 1, `delta_hooks::note_handle_sets`).
    /// Set once per run, where the database is opened (rpsblast and rpstblastn: after their
    /// formatter has read the database, whose search units give the length: `make_formatter`,
    /// `blastx::native`); a second setting is LOSAT's internal error.
    pub fn set_search_sets(
        &self,
        before_batches: Vec<options::Param>,
        each_batch: Vec<options::Param>,
        after_batch: Vec<options::Param>,
    ) -> anyhow::Result<()> {
        let set = self.0.search.set(SearchSets {
            before_batches,
            each_batch,
            after_batch,
        });
        anyhow::ensure!(
            set.is_ok(),
            "LOSAT internal error: the search's options are set twice in one run"
        );
        Ok(())
    }

    /// The archive's program options of the database: the `TaxidList` or `NegativeTaxidList`
    /// option (`set_database_filter`), then the masking's (`set_database_masking`).
    pub fn database_params(&self) -> Vec<options::Param> {
        self.params_with(|masking| &masking.archive)
    }

    /// `database_params` of the search strategy, whose masking options are its own.
    pub fn strategy_database_params(&self) -> Vec<options::Param> {
        self.params_with(|masking| &masking.strategy)
    }

    fn params_with(
        &self,
        masking: impl Fn(&DatabaseMasking) -> &Vec<options::Param>,
    ) -> Vec<options::Param> {
        self.0
            .filter
            .get()
            .map(|filter| &filter.list)
            .into_iter()
            .flatten()
            .cloned()
            .chain(
                self.0
                    .masking
                    .get()
                    .map(masking)
                    .into_iter()
                    .flatten()
                    .cloned(),
            )
            .collect()
    }

    /// What a request holds of the handle beyond the command line's options, after the batches
    /// that `carry` has passed: the application's parameters set before the batches, then the
    /// carried ones, folded by `x_AttachValue`. The writer applies them onto the request's options
    /// by the same rule (`writer::write_request_body`).
    pub fn request_sets(&self, carry: &HandleCarry) -> Vec<options::Param> {
        let mut sets = options::ParamList::default();
        if let Some(search) = self.0.search.get() {
            for param in &search.before_batches {
                sets.set(param.field(), param.value.clone());
            }
        }
        for param in carry.0.params() {
            sets.set(param.field(), param.value.clone());
        }
        sets.into_params()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:177-181
    /// Moves `carry` past a batch: what the batch's set-up sets in the handle (`set_search_sets`'s
    /// `each_batch`), then the batch's `EffectiveSearchSpace` option when the batch was searched
    /// (`SplitQuery_SetEffectiveSearchSpace` writes it into the handle): `searched` is the batch's
    /// context 0 (the option is the search's own value, or what `RequestLength` makes of it),
    /// `None` for a batch NCBI does not search, which leaves the option as the batch before left
    /// it (`pass_search`); then what the application sets after the batch (`after_batch`).
    pub fn pass(&self, carry: &mut HandleCarry, searched: Option<SearchedContext0>) {
        self.pass_search(carry, searched);
        if let Some(search) = self.0.search.get() {
            for param in &search.after_batch {
                carry.0.set(param.field(), param.value.clone());
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:507-532
    /// `pass` up to the batch's `EffectiveSearchSpace`, without what the application sets after
    /// the batch: an archive's request (`ArchiveHandle::request_sets`), which NCBI writes within
    /// its batch. The sets after a batch are psiblast's reset of the composition-based statistics
    /// after the rounds of a PHI-BLAST batch (`phi_hooks::note_handle_sets`), whose archives are
    /// the later rounds of its one query (two queries with rounds are refused), and deltablast's
    /// reset of modes 2 and 3 to 1 (`delta_hooks::note_handle_sets`), whose archives name the
    /// round's mode themselves (`ArchiveRound::comp_based_stats`).
    pub fn pass_search(&self, carry: &mut HandleCarry, searched: Option<SearchedContext0>) {
        if let Some(search) = self.0.search.get() {
            for param in &search.each_batch {
                carry.0.set(param.field(), param.value.clone());
            }
        }
        if let Some(context0) = searched {
            let length = self
                .0
                .filter
                .get()
                .map_or(RequestLength::Search, |filter| filter.request_length);
            carry.0.set(
                fields::EFFECTIVE_SEARCH_SPACE,
                options::ParamValue::BigInteger(length.space(context0)),
            );
        }
    }

    /// Whether `self` and `other` are the same handle.
    pub fn same(&self, other: &OptionsHandle) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

/// A run's state between two archives (`ArchiveHandle::mark`).
pub(crate) struct ArchiveMark(RunState);

#[derive(Clone, Debug, Default)]
struct RunState {
    log: DiagLog,
    /// What the searches set in the options handle, after the archives written so far.
    carry: HandleCarry,
    /// Whether the diagnostics that are written now are not the archive's (the warnings that
    /// another format of the same search writes, which a run of the archive alone does not).
    muted: bool,
    /// Whether the archive failed alone (`ArchiveHandle::end_run`): its own run ended there, and
    /// nothing that the search writes later is among its messages.
    ended: bool,
    /// The query whose posts the search's first format writes now with the handle muted
    /// (`ArchiveHandle::at_query`): what is saved while it is set goes to `held` under it.
    holding: Option<usize>,
    /// The posts of each query (by the query's index) that the first format of a search with
    /// several formats wrote, muted, and that a run of the archive alone saves: the archive, a
    /// later format, saves them where it reaches the query (`ArchiveHandle::at_query`); the end
    /// of the formats drops those of the queries it did not reach (`SearchFormats`).
    held: Vec<(usize, DiagLog)>,
}

impl RunState {
    /// The log that what is written now goes to: the archive's, the held posts of a query
    /// (`holding`), or none while muted and after the archive's own run ended.
    fn saving(&mut self) -> Option<&mut DiagLog> {
        if self.ended {
            return None;
        }
        match (self.muted, self.holding) {
            (false, _) => Some(&mut self.log),
            (true, Some(query)) => {
                if self.held.last().is_none_or(|&(last, _)| last != query) {
                    self.held.push((query, DiagLog::default()));
                }
                self.held.last_mut().map(|(_, log)| log)
            }
            (true, None) => None,
        }
    }

    /// Saves the held posts of the queries up to `query` as the archive's, in the order of their
    /// queries. A held post is whole lines (`DiagLog::take` moves no partial line).
    fn release_held(&mut self, query: usize) {
        if self.held.is_empty() {
            return;
        }
        self.held.sort_by_key(|&(key, _)| key);
        let at = self.held.partition_point(|&(key, _)| key <= query);
        for (_, mut log) in self.held.drain(..at) {
            self.log.append(log.take());
        }
    }
}

/// The archives of a search with several archive formats (`ArchiveHandle::with_archives`). Each
/// is the archive of a run of it alone, so each takes the same messages at the same turn (the
/// archives of its batches, then its error archive): the first archive that reaches a turn takes
/// them from the log, and every other archive's turn is a copy of them (one producer). An archive
/// that failed leaves the turns with the messages of its own error archive (`leave`).
#[derive(Debug, Default)]
struct ArchiveTurns {
    /// Each archive format (its index among the call's formats) and the turns it took.
    archives: Vec<(usize, usize)>,
    /// The archives that failed, each with the messages of its error archive.
    failed: Vec<(usize, Vec<Message>)>,
    /// The archive format written now (`ArchiveHandle::set_format`).
    current: Option<usize>,
    /// The messages of the turns from `first` on, until every archive took them.
    taken: std::collections::VecDeque<Vec<Message>>,
    first: usize,
    /// The log while an archive writes a copied turn: what is saved while it writes is dropped
    /// after it (`ArchiveHandle::reset_messages`), as the first archive's posts are, and the log
    /// is back.
    aside: Option<DiagLog>,
}

impl ArchiveTurns {
    /// The archive written now among `archives`, and its next turn.
    fn turn(&self) -> Option<(usize, usize)> {
        let current = self.current?;
        let at = self
            .archives
            .iter()
            .position(|&(index, _)| index == current)?;
        Some((at, self.archives[at].1))
    }

    /// The messages that wait for the archive written now, where they are not the log's: its own
    /// after it failed, or a copy of its turn where another archive took it.
    fn waiting(&self) -> Option<&Vec<Message>> {
        let failed = self
            .failed
            .iter()
            .find(|&&(index, _)| Some(index) == self.current);
        match (failed, self.turn()) {
            (Some((_, messages)), _) => Some(messages),
            (None, Some((_, turn))) => self.taken.get(turn - self.first),
            (None, None) => None,
        }
    }

    /// The archive written now failed: it leaves the turns with `messages` for its error archive.
    /// Whether it was the last one.
    fn leave(&mut self, messages: Vec<Message>) -> bool {
        if let Some((at, _)) = self.turn() {
            let (index, _) = self.archives.remove(at);
            self.failed.push((index, messages));
        }
        self.archives.is_empty()
    }

    /// The messages of the archive written now: those that wait for it (`waiting`), else those of
    /// `log`.
    fn take(&mut self, log: &mut DiagLog) -> Vec<Message> {
        let Some((at, turn)) = self.turn() else {
            return match self.waiting() {
                Some(own) => own.clone(),
                None => log.take(),
            };
        };
        self.archives[at].1 += 1;
        let messages = match self.taken.get(turn - self.first) {
            Some(copy) => {
                self.aside = Some(std::mem::take(log));
                copy.clone()
            }
            None => {
                let messages = log.take();
                self.taken.push_back(messages.clone());
                messages
            }
        };
        let passed = self.archives.iter().map(|&(_, turns)| turns).min();
        while passed.is_some_and(|passed| self.first < passed) {
            self.taken.pop_front();
            self.first += 1;
        }
        messages
    }
}

#[derive(Default)]
struct Inner {
    real: RunState,
    turns: ArchiveTurns,
}

impl Inner {
    fn state(&mut self) -> &mut RunState {
        &mut self.real
    }
}

struct Shared {
    encoding: ArchiveEncoding,
    request: ArchiveRequest,
    /// The run's options handle (shared with the search strategy, `OptionsHandle`).
    options: OptionsHandle,
    /// Whether the error archives are written (`writes_error_archive` of the `-outfmt` text;
    /// true when the run has no such text).
    error_archive: AtomicBool,
    state: Mutex<Inner>,
}

/// What an archive-writing run shares between its diagnostics stream and its writer.
#[derive(Clone)]
pub struct ArchiveHandle(Arc<Shared>);

/// The formats of a search with the archive among them (`ArchiveHandle::formats`). Their end
/// (`end`), or the guard's drop where an error returns before it, is the same in every program:
/// what is written after them is the archive's again (`ArchiveHandle::set_muted`), whichever
/// format came last, and the posts held for the archive (`ArchiveHandle::at_query`) that it did
/// not reach are dropped, as the archive alone saves a query's posts only where it reaches the
/// query.
#[must_use = "the end of the formats unmutes the handle (`SearchFormats::end`)"]
pub struct SearchFormats<'h>(&'h ArchiveHandle);

impl SearchFormats<'_> {
    /// The end of the formats (the guard's drop).
    pub fn end(self) {}
}

impl Drop for SearchFormats<'_> {
    fn drop(&mut self) {
        self.0.end_formats();
    }
}

impl std::fmt::Debug for ArchiveHandle {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ArchiveHandle")
            .field("encoding", &self.0.encoding)
            .finish_non_exhaustive()
    }
}

impl ArchiveHandle {
    /// The handle of a run of `inputs.kind` that writes the archive (`-outfmt 11`): the
    /// request from the recorded options, `ARCHIVE_FORMAT` read once. `database` is the
    /// `-db` argument as typed (`None` for `-subject`); `options` is the run's options handle
    /// (made once per run; its search strategy shares it).
    pub fn for_program(
        inputs: &OptionInputs,
        database: Option<&[u8]>,
        options: &OptionsHandle,
    ) -> Self {
        Self::for_encoding(ArchiveEncoding::from_env(), inputs, database, options)
    }

    /// `for_program` for a given encoding (`ARCHIVE_FORMAT` read by the caller).
    pub fn for_encoding(
        encoding: ArchiveEncoding,
        inputs: &OptionInputs,
        database: Option<&[u8]>,
        options: &OptionsHandle,
    ) -> Self {
        Self::new(
            encoding,
            ArchiveRequest::for_inputs(inputs, database),
            options.clone(),
        )
    }

    /// The handle of a run's archive, with the run's options handle `options`.
    pub fn new(encoding: ArchiveEncoding, request: ArchiveRequest, options: OptionsHandle) -> Self {
        Self(Arc::new(Shared {
            encoding,
            request,
            options,
            error_archive: AtomicBool::new(true),
            state: Mutex::new(Inner::default()),
        }))
    }

    /// The run's options handle, which the run's search strategy shares
    /// (`strategy::StrategyExport::for_run`).
    pub fn options(&self) -> &OptionsHandle {
        &self.0.options
    }

    pub fn encoding(&self) -> ArchiveEncoding {
        self.0.encoding
    }

    /// Ties the error archives to the `-outfmt` text of the command line
    /// (`writes_error_archive`): NCBI's `PrintErrorArchive` writes none for `11 <spec>`.
    /// The archives of the batches are not affected.
    #[must_use]
    pub fn with_outfmt_text(self, outfmt: impl AsRef<[u8]>) -> Self {
        self.0
            .error_archive
            .store(writes_error_archive(outfmt), Ordering::Relaxed);
        self
    }

    /// Whether `write_error_archive` writes (see `with_outfmt_text`).
    pub fn error_archive_enabled(&self) -> bool {
        self.0.error_archive.load(Ordering::Relaxed)
    }

    pub fn request(&self) -> &ArchiveRequest {
        &self.0.request
    }

    fn with_state<R>(&self, f: impl FnOnce(&mut RunState) -> R) -> R {
        self.with_inner(|inner| f(inner.state()))
    }

    fn with_inner<R>(&self, f: impl FnOnce(&mut Inner) -> R) -> R {
        let mut inner = self
            .0
            .state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        f(&mut inner)
    }

    /// The archive formats of a call (their indices among its formats), where it has several
    /// (`api::local_blast`): each takes the messages of a run of it alone (`archive_messages`).
    #[must_use]
    pub fn with_archives(self, archives: impl IntoIterator<Item = usize>) -> Self {
        let archives: Vec<(usize, usize)> = archives.into_iter().map(|index| (index, 0)).collect();
        if archives.len() > 1 {
            self.with_inner(|inner| inner.turns.archives = archives);
        }
        self
    }

    /// The format of a search written next, its index among the call's formats: the archive
    /// (`archive`), or another format, which mutes the handle (`set_muted`).
    pub fn set_format(&self, index: usize, archive: bool) {
        self.with_inner(|inner| {
            inner.real.muted = !archive;
            inner.turns.current = archive.then_some(index);
        });
    }

    /// The run's state, for a run that starts again from here (`restore`; BLASTP's `x_hand_over`).
    /// No NCBI counterpart.
    pub(crate) fn mark(&self) -> ArchiveMark {
        ArchiveMark(self.with_state(|state| state.clone()))
    }

    /// Back to the state of `mark` (`mark`).
    pub(crate) fn restore(&self, mark: ArchiveMark) {
        self.with_state(|state| *state = mark.0);
    }

    /// Saves the lines that a write to the diagnostics stream completes.
    pub fn feed(&self, bytes: &[u8]) {
        self.with_state(|state| {
            if let Some(log) = state.saving() {
                log.feed(bytes);
            }
        });
    }

    /// While muted, what is written to the diagnostics stream is not saved. The report of a
    /// format other than the archive is written with the handle muted: a search with several
    /// formats writes the warnings of the first one once, and the archive of the same search
    /// alone has none of them; the posts of its queries that the first format writes and the
    /// archive alone writes too are held for the archive (`at_query`).
    pub fn set_muted(&self, muted: bool) {
        self.with_state(|state| state.muted = muted);
    }

    /// The archive failed alone (`api::local_blast::FormatRefusal`): its own run ended with that
    /// error, so its error archive holds the messages saved until now, and what the search writes
    /// for the other formats and the later queries is not saved. Where the call has several
    /// archives (`with_archives`), it is saved until the last of them failed.
    pub fn end_run(&self) {
        self.with_inner(|inner| {
            let saved = || inner.real.log.clone().take();
            let own = inner.turns.waiting().cloned().unwrap_or_else(saved);
            inner.real.ended = inner.turns.leave(own);
        });
    }

    /// The formats of a search, written one after the other, each muting the handle unless it
    /// is the archive (`set_format`): the guard returned ends them (`SearchFormats::end`), also
    /// where an error returns before their end (its drop).
    pub fn formats(&self) -> SearchFormats<'_> {
        SearchFormats(self)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-282
    /// `write` writes the posts of query `query` that a search writes once, with its first format,
    /// and that a run of the archive alone writes where it reaches the query: the reader's
    /// messages of its batch, its search strategy request's posts, the posts of the search's
    /// start and of its first reads of the headers, psiblast's PSSM posts
    /// (`QueryWarnings::before_query`). The archive alone saves them as the messages of the
    /// query's batch (NCBI's application writes them before the batch's archive). Muted (the
    /// first format is another), what `write` saves is held under `query`; unmuted (the archive),
    /// the posts held of the queries up to `query` are saved first, where the archive alone saves
    /// them. What `write` writes of the first format alone (`unsaved`) is not held.
    pub fn at_query<R>(&self, query: usize, write: impl FnOnce() -> R) -> R {
        let held = self.with_state(|state| {
            if state.muted {
                Some(state.holding.replace(query))
            } else {
                state.release_held(query);
                None
            }
        });
        let written = write();
        if let Some(before) = held {
            self.with_state(|state| state.holding = before);
        }
        written
    }

    /// Runs `write`, whose saved posts are held under `query` for the archives that reach it, as
    /// `at_query` holds those of a muted format, whether the format written now is an archive or
    /// not, in place of what is held of the query (a write that failed in its middle; the posts of
    /// a search strategy request that such a write took are not made again).
    pub(crate) fn hold<R>(&self, query: usize, write: impl FnOnce() -> R) -> R {
        let saving = self.with_state(|state| {
            state.held.retain(|&(held, _)| held != query);
            (
                std::mem::replace(&mut state.muted, true),
                state.holding.replace(query),
            )
        });
        let written = write();
        self.with_state(|state| (state.muted, state.holding) = saving);
        written
    }

    /// Runs `write` with the handle muted and holding nothing (`at_query`), so that no archive
    /// saves what it writes: posts that a run of the archive alone does not make, because the
    /// search's first format reads the subjects or its format alone writes them
    /// (`diag_log::Posts::first_format`: its fetches one by one, its batch prefetch where a run
    /// of the archive alone does not prefetch, `query_warnings::query_posts`, the query's result
    /// warnings). The archive's turn may write them too, where the first format was refused
    /// before it did.
    pub fn unsaved<R>(&self, write: impl FnOnce() -> R) -> R {
        let saving = self.with_state(|state| {
            (
                std::mem::replace(&mut state.muted, true),
                state.holding.take(),
            )
        });
        let written = write();
        self.with_state(|state| (state.muted, state.holding) = saving);
        written
    }

    /// The end of a search's formats (`SearchFormats`): unmuted, and what is held (`at_query`)
    /// dropped, the posts of the queries that the archive did not reach, which a run of the
    /// archive alone does not save there either.
    fn end_formats(&self) {
        self.with_inner(|inner| {
            let state = &mut inner.real;
            state.muted = false;
            state.holding = None;
            state.held.clear();
            inner.turns.current = None;
        });
    }

    /// Saves a post that is not written to the diagnostics stream again, such as the 802.4 post
    /// of a deltablast PSSM round whose `Close` alone failed (`writer::write_archive`), in the
    /// words that standard error showed for it: NCBI's texts that name NCBI's C++ Toolkit in
    /// LOSAT's words (`crate::wording::internal_names_bytes`, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`
    /// exception 12), as `report::ostream` posts them. Every other saved message is what the
    /// stream wrote (`feed`, `write_post`), whose writers put it in LOSAT's words, so each message
    /// is mapped once, and a text that a post quotes from the input stays as it is.
    pub fn post(&self, severity: i32, line: &[u8]) {
        let line = crate::wording::internal_names_bytes(line);
        self.with_state(|state| state.log.post(severity, &line));
    }

    /// Writes `text`, one warning whose text has several lines (an `ERR_POST` of an
    /// exception's `what()`), to `diagnostics`, and saves it as one message, as NCBI's handler
    /// saves one `SDiagMessage` (`diag_log`); the diagnostics stream (`DiagTee`) would save
    /// each line. Nothing is saved while the handle is muted.
    pub fn write_warning(&self, diagnostics: &mut dyn Write, text: &[u8]) -> std::io::Result<()> {
        self.write_post(diagnostics, WARNING, text)
    }

    /// `write_warning` of a post of `severity` (`diag_log::Posts`).
    pub fn write_post(
        &self,
        diagnostics: &mut dyn Write,
        severity: i32,
        text: &[u8],
    ) -> std::io::Result<()> {
        let written = self.write_unsaved(diagnostics, text);
        self.with_state(|state| {
            if let Some(log) = state.saving() {
                log.post(severity, text);
            }
        });
        written
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
    /// Writes `text`, which NCBI writes to standard error itself, outside its diagnostics handler,
    /// to `diagnostics` without saving it: the handler saves only its posts as the archive's
    /// messages (`RunDiagnostics::cerr`).
    fn write_cerr(&self, diagnostics: &mut dyn Write, text: &[u8]) -> std::io::Result<()> {
        self.write_unsaved(diagnostics, text)
    }

    /// Writes `text` to `diagnostics`, whose stream saves none of it (`unsaved`; also the
    /// formatting handler's lines of a format other than the archive, `HandlerLines::write`).
    pub(crate) fn write_unsaved(
        &self,
        diagnostics: &mut dyn Write,
        text: &[u8],
    ) -> std::io::Result<()> {
        self.unsaved(|| diagnostics.write_all(text))
    }

    /// Whether messages are saved since the last archive: of the archive written now, where
    /// the call has several (`with_archives`).
    pub fn has_messages(&self) -> bool {
        self.any_message(|_| true)
    }

    /// Whether one of the messages of [`ArchiveHandle::has_messages`] is `wanted`.
    fn any_message(&self, wanted: impl Fn(&[u8]) -> bool) -> bool {
        self.with_inner(|inner| {
            inner
                .turns
                .waiting()
                .map_or(inner.real.log.saved(), Vec::as_slice)
                .iter()
                .any(|(_, text)| wanted(text))
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-276
    /// LOSAT's error where the messages saved for the archive written now, or for the error archive
    /// that ends the run, hold its warning of a short `taxdb.btd`: NCBI's archive holds a message of
    /// every lookup that the file's end cuts off, and LOSAT warns once a run
    /// (`seqdb::taxdb::LazyTaxDb::warned`), so its archive would be another one. Only psiblast's and
    /// deltablast's lookups come before their archive (`ResolvedBlastpArgs::archive_prefetches`).
    pub(crate) fn refuse_short_btd(&self) -> anyhow::Result<()> {
        if self.any_message(crate::seqdb::taxdb::is_short_btd_line) {
            anyhow::bail!(
                "the taxonomy database is damaged or its two files (taxdb.bti, taxdb.btd) are of \
                 different releases: NCBI BLAST+ 2.17.0 saves a message of it in the BLAST archive \
                 (-outfmt 11) at each lookup, which LOSAT does not support. Download \
                 taxdb.tar.gz again and put both files in place together, or move them off the \
                 BLASTDB path."
            );
        }
        Ok(())
    }

    /// The messages of the archive written now (NCBI's `WriteArchive` copies them into the
    /// archive, blast_format.cpp:1114-1116, and the error archive's `PrintErrorArchive`): those
    /// saved since the last archive, or where the call has several archives (`with_archives`),
    /// those of the archive's turn, which the first archive that reached it took.
    pub fn archive_messages(&self) -> Vec<Message> {
        self.with_inner(|inner| inner.turns.take(&mut inner.real.log))
    }

    /// The end of an archive's write that returned (`ResetMessages`): the posts made while it was
    /// written are dropped, and the log of an archive's copied turn is back (`archive_messages`).
    pub fn reset_messages(&self) {
        self.with_inner(|inner| {
            drop(inner.real.log.take());
            if let Some(aside) = inner.turns.aside.take() {
                inner.real.log = aside;
            }
        });
    }

    /// The messages saved since the last archive. An archive that takes messages
    /// (`ArchiveRound::takes_messages`, every search program and deltablast's round 1) takes them
    /// before its write (NCBI's `WriteArchive` copies them into the archive,
    /// blast_format.cpp:1114-1116) and again after a write that returned, to drop the posts made
    /// while it was written (`ResetMessages`, `writer::write_archive`).
    pub fn take_messages(&self) -> Vec<Message> {
        self.with_state(|state| state.log.take())
    }

    /// The messages of an archive whose write failed, saved again (`DiagLog::restore`) before the
    /// posts made while it was written, for its error archive. Where the call has several archives
    /// (`with_archives`) they are that archive's alone: the log goes on for the others.
    pub fn restore_messages(&self, messages: Vec<Message>) {
        self.with_inner(|inner| {
            inner.real.log.restore(messages);
            if inner.turns.turn().is_some() {
                let own = inner.real.log.take();
                inner.turns.leave(own);
                if let Some(aside) = inner.turns.aside.take() {
                    inner.real.log = aside;
                }
            }
        });
    }

    /// What the next archive's request holds of the options handle beyond the command line's
    /// options, after its batch (`OptionsHandle::request_sets`): its `EffectiveSearchSpace` option
    /// is the batch's own value when the batch was searched (`searched`, its context 0; kept for
    /// the batches after it), else the one of the last searched batch, which is absent before one
    /// (`OptionsHandle::pass_search`).
    pub fn request_sets(&self, searched: Option<writer::SearchedContext0>) -> Vec<options::Param> {
        self.with_state(|state| {
            self.0.options.pass_search(&mut state.carry, searched);
            self.0.options.request_sets(&state.carry)
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
/// Posts error 803.7 of each byte that NCBI's stream replaced in an archive of the run of the
/// application `application` (`encoder::ReplacedChar`, with its prefix: `SetDiagPostPrefix`
/// of the application name, such as "blastn"; `ArchiveRequest::application`) on `diagnostics`,
/// and saves each as one message of the run's archive `archive` (`ArchiveHandle::write_post`), as
/// NCBI's handler saves every post. They come after the archive took its messages, so they are
/// not in it: the application's `ResetMessages` after a written archive drops them (except in
/// deltablast's PSSM rounds 2+, where `ArchiveRound::takes_messages` is false so they stay for a
/// later archive or end-of-run error archive), and where the write throws they stay, after the
/// archive's messages, for the error archive (`writer::write_archive`). The search strategy's
/// posts are saved too (`strategy::StrategyExport::take_posts`).
pub(crate) fn post_replaced(
    diagnostics: &mut dyn Write,
    archive: &ArchiveHandle,
    application: &str,
    replaced: &[crate::report::serial::encoder::ReplacedChar],
) -> std::io::Result<()> {
    for byte in replaced {
        archive.write_post(diagnostics, ERROR, &byte.post(Some(application)))?;
    }
    Ok(())
}

/// An encoder that writes nothing and finds the first value of a PSSM file's members (the values
/// of the generic reader, `report::serial::asn_types::write`) that LOSAT's stream of the archive
/// in `encoding` does not write as NCBI's does yet: a member that the reader kept in a delay
/// buffer of another format (`Auth-list.names` of a binary or XML file in ASN.1 text, of a text
/// or XML file in ASN.1 binary, of a text or binary file in XML), which NCBI's
/// `CDelayBuffer::Update` reads again before it writes it, when LOSAT's reader does not report
/// that read as NCBI's or it posts another message than a replaced byte
/// (`Encoder::unread_delayed`), or when it fails in the XML stream with an exception other than a
/// `CSerialException` (`Encoder::delayed_read_failed`; none of LOSAT's inputs reaches these). A
/// read that fails is written through `Traced`, which ends with NCBI's exception after the part
/// of the archive that NCBI's buffer had written (`encoder::Thrown::DelayedRead`, line RG-F3 item
/// O-2). A read that posts a replaced byte is written: through `Traced`, which posts it where NCBI does, while it writes the archive, so the
/// archive's messages do not hold it (line RG-F3, PR 2: probe AR dlpost). A buffer of the
/// stream's own format is copied (`Encoder::delayed`); the other values are written as NCBI
/// writes them (line RG-F3, PR 2: the XML stream's anonymous SEQUENCE and CHOICE, NULL and
/// UTF8String, the binary stream's UTF8String and its NaN and infinite REALs; line PS item
/// PS15b-1's probe XA, 2026-11-23). A list element stated as `NULL` is no gap: every stream of
/// NCBI's throws there in the middle of the archive, as LOSAT's does through `Traced`
/// (`encoder::NullElement`, `writer::write_archive`).
struct PssmGaps {
    encoding: ArchiveEncoding,
    gap: Option<PssmGap>,
}

/// What an archive's stream does not write yet of a PSSM file's members (`pssm_unwritten`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PssmGap {
    /// A member read into a delay buffer of another format that NCBI's `CDelayBuffer::Update`
    /// reads again in a way that no writer of LOSAT writes (`PssmGaps`).
    ReadAgain,
}

impl PssmGap {
    /// The gap in the words of LOSAT's refusal.
    pub(crate) fn what(self) -> &'static str {
        match self {
            PssmGap::ReadAgain => {
                "a member read into a delay buffer of another format whose read by NCBI LOSAT does not report as NCBI does"
            }
        }
    }
}

impl crate::report::serial::encoder::Encoder for PssmGaps {
    fn data_format(&self) -> Option<crate::report::serial::asn_input::Encoding> {
        self.encoding.data_format()
    }
    fn begin_document(&mut self, _: &str) {}
    fn end_document(&mut self) {}
    fn begin_sequence(&mut self, _: &'static str) {}
    fn end_sequence(&mut self) {}
    fn member(&mut self, _: &'static str, _: u8) {}
    fn end_member(&mut self) {}
    fn begin_list(&mut self, _: bool) {}
    fn element(&mut self) {}
    fn end_list(&mut self) {}
    fn variant(&mut self, _: &'static str, _: &'static str, _: u8) {}
    fn end_variant(&mut self) {}
    fn int(&mut self, _: i32) {}
    fn big_int(&mut self, _: i64) {}
    fn enumerated(&mut self, _: &str, _: i32) {}
    fn named_int(&mut self, _: &str, _: i32) {}
    fn boolean(&mut self, _: bool) {}
    fn visible_str(&mut self, _: &[u8]) {}
    fn real(&mut self, _: f64) {}
    fn octets(&mut self, _: &[u8]) {}
    fn null(&mut self) {}
    /// A list element stated as `NULL` is no gap (`PssmGaps`).
    fn null_element(&mut self, _: &str) {}
    fn utf8_str(&mut self, _: &[u8]) {}
    fn delayed(&mut self, _: &[u8]) {}
    fn unread_delayed(&mut self) {
        if self.gap.is_none() && self.encoding != ArchiveEncoding::Nothing {
            self.gap = Some(PssmGap::ReadAgain);
        }
    }
    /// Written through `Traced`, which throws where NCBI's stream does
    /// (`Traced::delayed_read_failed`), but in the XML stream an exception other than a
    /// `CSerialException`, whose frames LOSAT does not place there.
    fn delayed_read_failed(&mut self, error: &crate::report::serial::encoder::DelayedReadError) {
        if self.encoding == ArchiveEncoding::Xml
            && matches!(
                error,
                crate::report::serial::encoder::DelayedReadError::Other(_)
            )
        {
            self.unread_delayed();
        }
    }
    /// Written through `Traced`, which posts them.
    fn delayed_posts(&mut self, _: &[crate::report::serial::encoder::ReplacedChar]) {}
    fn error(&self) -> Option<crate::report::serial::encoder::SerialError> {
        None
    }
}

/// What the archive's stream of `encoding` does not write yet of `pssm`, the PSSM that a
/// request holds (`queries pssm`, `report::serial::pssm::write_value`; `PssmGaps`): `None` when
/// it writes all of it as NCBI's does. The PSSMs that LOSAT makes (a FASTA query's later rounds,
/// `-in_msa`) have none; a PSSM file's members can.
pub(crate) fn pssm_unwritten(
    encoding: ArchiveEncoding,
    pssm: &crate::report::serial::pssm::PssmWithParameters,
) -> Option<PssmGap> {
    let mut check = PssmGaps {
        encoding,
        gap: None,
    };
    crate::report::serial::pssm::write_value(&mut check, pssm, &mut |_| {});
    check.gap
}

/// The error lines of a run that stopped with `error`, when NCBI writes an error archive for
/// it (`PrintErrorArchive` after its `CATCH_ALL`): the errors of the application's `Run`,
/// i.e. NCBI's own error texts, one message per diagnostic, severity `eDiag_Error`. LOSAT's own
/// refusals (and the argument errors raised before the application runs) write none, but for its
/// report of a failed allocation (`NativeError::out_of_memory`), whose text is NCBI's.
/// `subject_file` is whether the error came before the output was opened (the taxid or seqid
/// list, opening the `-query` file, reading the `-subject` file); NCBI raises the "Command line
/// argument error" of those files inside `Run`.
pub fn error_lines(error: &anyhow::Error, subject_file: bool) -> Option<Vec<Message>> {
    let native = error.downcast_ref::<crate::cli::NativeError>()?;
    // The text in LOSAT's words, as the standard error has it (`cli::NativeError::text`).
    let message = native.text();
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:167-229
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:256-259
    // Heads of texts that `CATCH_ALL` posts for the exceptions it names: the `... error:` prefixes
    // that LOSAT rewords (`wording::ERROR_PREFIXES`) and a failed allocation's text. (An
    // exception report, `Error: ` and NCBI's `what()` in LOSAT's words, has exit status 255:
    // `catch_all` below, `cli::NativeError::exception`.)
    let named = ERROR_PREFIXES
        .iter()
        .map(|(_, losat)| *losat)
        .chain([OUT_OF_MEMORY])
        .any(|head| message.starts_with(head.as_bytes()));
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255
    // The report stream's failure (`ostream::ReportStream::finish`): NCBI's handler saves the
    // posts of the exception's region (802.4 of `~CObjectOStream`) and that post, one message
    // each (`CBlastAppDiagHandler::Post`, blast_aux.cpp:1155-1170).
    if native.exit == 6 && message.ends_with(b"BLAST failed to write output\n") {
        return Some(
            message
                .split(|&byte| byte == b'\n')
                .filter_map(|line| {
                    let text = crate::report::diag_log::sanitize(line);
                    (!text.is_empty()).then_some((ERROR, text))
                })
                .collect(),
        );
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:260-263
    // `CATCH_ALL`'s two reports of an exception, a `CException`'s and a `std::exception`'s
    // (`NativeError::exception`, `NativeError::std_exception`: exit status 255, `Error: `): the
    // latter is `Error: vector::reserve` of the `-in_pssm` reader's Dense-seg hook (NCBI BLAST+
    // 2.17.0 tblastn -outfmt 11, line RG D3-1 `e09_densereserve`). After NCBI's object manager
    // failed the main thread's diagnostic stream, that report is its line feed alone
    // (`cli::catch_all_text`).
    let catch_all = native.exit == 255
        && (message.starts_with(b"Error: ") || crate::ncbi_exception::main_diag_failbit());
    // LOSAT's end of the failed write of an object's text after the object manager failed that
    // stream (`objmgr::annot_index::End::FailedWrite`, exit status 6; NCBI's run ends there with
    // exit status 0 and its archive of the messages saved before, `silent_end_lines`): its text
    // is the line feed, which saves an empty message as `CATCH_ALL`'s post does (Owner decision
    // RGCUT-1, 2026-12-04).
    let failed_write_after_failed_stream =
        native.exit == 6 && crate::ncbi_exception::main_diag_failbit();
    let known = catch_all
        || failed_write_after_failed_stream
        || named
        || (subject_file && message.starts_with(b"Command line argument error:"));
    if !known {
        return None;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172 (cited in
    // `report::diag_log`: `Write` of `mess` for each post)
    // In a failed stream every post writes its header only (`ncbi_exception::post_line`) and saves
    // that text: `CATCH_ALL`'s posts, which have no header, save empty messages, one per line
    // feed that `cli::catch_all_text` writes (NCBI BLAST+ 2.17.0 tblastn -outfmt 11 of line RG
    // D3-1 `k02_failed_then_choice_exc`: `message ""`).
    if crate::ncbi_exception::main_diag_failbit() {
        let written = crate::cli::catch_all_text(&message);
        // One post per line feed (`split_terminator('\n')`: a final empty piece is not one).
        let pieces = if written.is_empty() {
            0
        } else {
            written
                .strip_suffix(b"\n")
                .unwrap_or(written)
                .split(|&byte| byte == b'\n')
                .count()
        };
        return Some((0..pieces).map(|_| (ERROR, Vec::new())).collect());
    }
    // One diagnostic per `ERR_POST`: the text of an error is one message even when it has
    // several lines (an exception's chain), and the macro of an invalid input posts the user
    // manual footer (`USER_MANUAL_FOOTER`, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12) as a
    // second one.
    // The post of a stream's failure that `cli::NativeError::thrown` writes before
    // `CATCH_ALL`'s report (`encoder::NullElement::post`) is a post of its own too.
    let refer_line = crate::wording::USER_MANUAL_FOOTER.as_bytes();
    let (stream_post, report) = crate::report::serial::encoder::NullElement::split_post(&message);
    let text = &report[..report
        .iter()
        .rposition(|&byte| byte != b'\n')
        .map_or(0, |last| last + 1)];
    let (first, refer) = match text.strip_suffix(refer_line) {
        Some(head) if head.ends_with(b"\n") => (head, Some(refer_line)),
        _ => (text, None),
    };
    Some(
        stream_post
            .into_iter()
            .chain(std::iter::once(first))
            .chain(refer)
            .filter_map(|part| {
                let text = crate::report::diag_log::sanitize(part);
                (!text.is_empty()).then_some((ERROR, text))
            })
            .collect(),
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:351-355
/// The error lines of a run that `CATCH_ALL` ended without a post (`cli::NativeError::silent_end`:
/// a PSSM file or a database header record that ends early): none, and NCBI writes the error
/// archive of the messages saved before when there are some (`PrintErrorArchive` whatever the
/// status). The command line's and the library's ends of a run both read it after `error_lines`.
pub fn silent_end_lines(handle: &ArchiveHandle, error: &anyhow::Error) -> Option<Vec<Message>> {
    (crate::cli::is_silent_end(error) && handle.has_messages()).then(Vec::new)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
/// Writes the error archive of a command line run that stopped with `error` (`error_lines` of it:
/// `lines`) into `sink`, after the error's text. NCBI's `CATCH_ALL` writes the text to standard
/// error before `PrintErrorArchive` writes the archive (`cli::post_native_error`), so in one
/// stream of both (`2>&1`) the text comes between what the run wrote before into `sink` (the
/// archives of the batches before, flushed first) and the error archive. Without an error archive
/// (`11 <spec>`: `writes_error_archive`) the text is left to `main`, after the run's output; a
/// library caller of the command line entries (no `cli::post_errors_in_run`) gets the archive
/// alone and the text in the error, as before.
pub fn write_error_archive_after_post(
    handle: &ArchiveHandle,
    error: &anyhow::Error,
    lines: &[Message],
    sink: &mut dyn crate::report::ostream::ReportWrite,
) -> anyhow::Result<()> {
    if handle.error_archive_enabled() {
        let _ = sink.flush();
        crate::cli::post_native_error(error);
    }
    write_error_archive(handle, lines, sink)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-929
/// The error archive of a command line run that stopped in `Run` with `error` before its search
/// wrote anything, when NCBI writes one (`PrintErrorArchive`): into `out` (`-out`; `None` or `-`
/// is the standard output), or nothing when that cannot be opened (NCBI's call swallows that).
/// `app` is the running application and `outfmt` its `-outfmt` text. Whether it is written is
/// `handle`'s (`ArchiveHandle::with_outfmt_text` of that text: `-outfmt "11 qseqid"` stops NCBI's
/// call at the number, before it opens `-out`; a handle that has no `-outfmt` text writes it).
pub(crate) fn write_run_error_archive(
    handle: Option<&ArchiveHandle>,
    error: &anyhow::Error,
    out: Option<&std::path::Path>,
    app: &'static str,
    outfmt: &std::ffi::OsStr,
) {
    write_run_error_archive_with(handle, error, || {
        let out_file = match out.filter(|path| path.as_os_str() != "-") {
            Some(path) => Some(crate::cli::create_out_file(path).ok()?),
            None => None,
        };
        Some(crate::cli::ReportStream::of_cli(
            out_file,
            app,
            crate::utils::os_bytes::os_str_bytes(outfmt),
            None,
        ))
    });
}

/// [`write_run_error_archive`] into the bytes `out` of a caller that names no file (the library
/// API and LOSAT Web: the import of a strategy, `import::apply_in_run`).
pub(crate) fn write_run_error_archive_into(
    handle: &ArchiveHandle,
    error: &anyhow::Error,
    out: &mut Vec<u8>,
) {
    write_run_error_archive_with(Some(handle), error, || Some(out));
}

/// The one writer of [`write_run_error_archive`] and [`write_run_error_archive_into`]: the error
/// archive of `error` when `handle` writes one, on the stream that `open` opens (`None`: it does
/// not open, and nothing is written).
fn write_run_error_archive_with<W: RunErrorArchiveOut>(
    handle: Option<&ArchiveHandle>,
    error: &anyhow::Error,
    open: impl FnOnce() -> Option<W>,
) {
    let Some(handle) = handle.filter(|handle| handle.error_archive_enabled()) else {
        return;
    };
    let Some(lines) = error_lines(error, true) else {
        return;
    };
    let Some(mut out) = open() else {
        return;
    };
    let _ = write_error_archive_after_post(handle, error, &lines, &mut out);
    out.end();
}

/// A stream of [`write_run_error_archive_with`]: the command line's report stream, which ends
/// as the run's output ends, or a caller's bytes.
trait RunErrorArchiveOut: crate::report::ostream::ReportWrite {
    fn end(self);
}

impl RunErrorArchiveOut for crate::cli::ReportStream {
    fn end(mut self) {
        let _ = self.finish(Ok(()));
    }
}

impl RunErrorArchiveOut for &mut Vec<u8> {
    fn end(self) {}
}

/// A diagnostics stream that saves what it writes as the messages of the next archive.
pub struct DiagTee<'a> {
    inner: &'a mut (dyn Write + Send),
    handle: ArchiveHandle,
}

impl<'a> DiagTee<'a> {
    pub fn new(inner: &'a mut (dyn Write + Send), handle: ArchiveHandle) -> Self {
        Self { inner, handle }
    }
}

impl Write for DiagTee<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let written = self.inner.write(buf)?;
        self.handle.feed(&buf[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

/// A search program's diagnostics stream (standard error; with the BLAST archive, its `DiagTee`)
/// with the archive whose messages the stream saves, typed by how NCBI writes each text: a post of
/// its diagnostics handler (`post`), which the archive saves as one message, or a text it writes
/// to standard error itself (`cerr`), which the archive never has. Both reach the stream in the
/// order written.
pub struct RunDiagnostics<'a> {
    stream: &'a mut dyn Write,
    archive: Option<&'a ArchiveHandle>,
    kept: Option<&'a mut DiagnosticWrites>,
}

impl<'a> RunDiagnostics<'a> {
    /// `stream` of a run whose archive (`-outfmt 11`) is `archive` (`None`: no archive).
    pub fn new(stream: &'a mut dyn Write, archive: Option<&'a ArchiveHandle>) -> Self {
        Self {
            stream,
            archive,
            kept: None,
        }
    }

    /// `new`, which also keeps each write with its kind in `kept`, for a handler that NCBI runs
    /// again and whose writes come again as this run wrote them (`DiagnosticWrites::write_again`).
    pub fn keeping(
        stream: &'a mut dyn Write,
        archive: Option<&'a ArchiveHandle>,
        kept: &'a mut DiagnosticWrites,
    ) -> Self {
        Self {
            stream,
            archive,
            kept: Some(kept),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1167
    /// A post of NCBI's diagnostics handler (`ERR_POST`, `LOG_POST`, `STD_CATCH_ALL`) of
    /// `severity` (`diag_log::WARNING`, `diag_log::ERROR`): on the stream, and one message of the
    /// archive whatever its number of lines, as the handler saves one `CBlast4_error` per post
    /// (`ArchiveHandle::write_post`).
    pub fn post(&mut self, severity: i32, text: &[u8]) -> std::io::Result<()> {
        if let Some(kept) = self.kept.as_deref_mut() {
            kept.0.push(DiagnosticWrite::Post(severity, text.to_vec()));
        }
        match self.archive {
            Some(handle) => handle.write_post(self.stream, severity, text),
            None => self.stream.write_all(text),
        }
    }

    /// A text that NCBI writes to standard error itself, not through its diagnostics handler: on
    /// the stream, not among the archive's messages (`ArchiveHandle::write_cerr`); on the
    /// terminal where the stream is the file of `-logfile`, and as a `cerr` text of the stream
    /// otherwise (a library call's sink of a `-logfile` sends it to its caller's diagnostics):
    /// `ostream::write_cerr_text`, the one writer of such texts.
    pub fn cerr(&mut self, text: &[u8]) -> std::io::Result<()> {
        if let Some(kept) = self.kept.as_deref_mut() {
            kept.0.push(DiagnosticWrite::Cerr(text.to_vec()));
        }
        let archive = self.archive;
        crate::report::ostream::write_cerr_text(&mut *self.stream, text, |stream, text| {
            match archive {
                Some(handle) => handle.write_cerr(stream, text),
                None => stream.write_all(text),
            }
        })
    }
}

/// The writes of a `RunDiagnostics` (`RunDiagnostics::keeping`) in their order, each with its
/// kind: a post, which the archive saves, or a text written to standard error, which it never
/// has. Written again through a `RunDiagnostics` (`write_again`), each keeps its kind, so a
/// handler that NCBI runs a second time (psiblast's second `SetOptions` of a PHI-BLAST search with
/// rounds) saves its posts again and never its standard error texts.
#[derive(Debug, Clone, Default)]
pub struct DiagnosticWrites(Vec<DiagnosticWrite>);

#[derive(Debug, Clone)]
enum DiagnosticWrite {
    Post(i32, Vec<u8>),
    Cerr(Vec<u8>),
}

impl DiagnosticWrites {
    /// Writes the kept writes to `diagnostics` in their order, each as its kind.
    pub fn write_again(&self, diagnostics: &mut RunDiagnostics<'_>) -> std::io::Result<()> {
        for write in &self.0 {
            match write {
                DiagnosticWrite::Post(severity, text) => diagnostics.post(*severity, text)?,
                DiagnosticWrite::Cerr(text) => diagnostics.cerr(text)?,
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
