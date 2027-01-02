//! The database path of BLASTP (`-db NAME`): the search of an NCBI BLAST database read
//! in blocks through `crate::seqdb`, as NCBI BLAST+ 2.17.0 `blastp -db NAME
//! -num_threads 1` searches it (PD-LOSAT-DATABASE-SEARCH, P1 and P1.1).
//!
//! What differs from the search of a FASTA subject set (`-subject`):
//!
//! - the set-level numbers come from the index files (`BlastpDatabase`): the number of
//!   sequences, the total length, and 10 for the shortest sequence behind the hit-saving
//!   cutoff (`BLAST_SEQSRC_MINLENGTH`);
//! - the preliminary stage reads the sequences in blocks and searches them in the order
//!   of their ordinal ids (`search_blocks`); nothing but the hit lists is kept;
//! - the sequences of the hit lists are read again by ordinal id after the preliminary
//!   stage (`ListedSubjects`) for the redo, and the definition lines of the final hit
//!   lists after the redo (`ListedSubjects::read_titles`) for the reports;
//! - the reports show the database (`BlastpDatabase::pairwise_database`, `name`) and
//!   the subject ids and titles of sequences without parsed Seq-ids
//!   (`ListedTitles::tabular_subject_ids`, `stitles`).
//!
//! The per-subject kernel, the composition redo and the report writers are those of the
//! `-subject` path. The opening of the database, the reader's errors and the rules for the
//! stored titles are shared with BLASTN (`algorithm::common::database`).

use std::collections::BTreeSet;
use std::sync::Arc;

use anyhow::{bail, Result};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

use crate::algorithm::blastp::hsp::{hit_list_to_seqalign_order, BlastCompoHeap, BlastpHspList};
use crate::algorithm::blastp::seqalign::EngineCounts;
use crate::algorithm::common::database::{self as shared, ScanEnd};
pub(super) use crate::algorithm::common::database::{PreliminaryReadError, Utf8Read};
use crate::algorithm::common::held_database::{HeldDatabase, SearchDatabase};
use crate::blastinput::app::ErrorAfterBatchReports;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::blastinput::query_batch::QueryScopeSpan;
#[cfg(all(test, unix))]
use crate::cli::NativeError;
use crate::core::blast_hits::has_seqalign;
use crate::report::blast_xml::HitTaxonomy;
use crate::report::db_subject::{HitLoads, ParsedSubject, ShownBy};
use crate::report::pairwise::PairwiseDatabase;
use crate::report::query_bioseq::{HolderBeside, LoaderLoads};
use crate::report::subject_titles::SubjectTitle;
use crate::seqdb::{BlockRange, HeaderLoad, SeqDb, SeqType, SequenceBlock};
use crate::stats::search_space::SearchSpace;
use crate::stats::KarlinParams;
use crate::utils::matrix::BLASTAA_SIZE;

use super::{
    ncbistdaa_to_ascii, BlastpHitList, BlastpSubjectRef, BlastpSubjectResult, BlastpSubjectScratch,
    EncodedProtein, PrelimSink, XPrelimHsp,
};

// EXPERIMENT (LOSAT_X_BPDBCUT): the blocks of the preliminary stage cut by the database size and
// the thread count.
mod x_db_cut;
// EXPERIMENT (LOSAT_X_BPDBKEEP): one search scratch and one block buffer per worker for the whole
// preliminary stage; the parallel stage's window of blocks is in `x_db_window`.
mod x_db_keep;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod x_db_window;
mod x_listed_lean;
mod x_redo_db_subjects;
#[cfg(test)]
pub(super) use x_listed_lean::x_assert_same_titles_and_letters;
pub(super) use x_listed_lean::x_bp_listed_lean;
#[cfg(test)]
use x_redo_db_subjects::XShownPool;
pub(super) use x_redo_db_subjects::{XShownEncoded, XShownResidues};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:115-119
/// NCBIstdaa code of the gap character (`-`), which is also the sentinel byte.
const NCBISTDAA_GAP: u8 = 0;

/// Bytes of the sequence file that one block of the preliminary stage holds at most
/// (`SeqDb::next_block`; a longer sequence is a block of its own). No NCBI counterpart:
/// NCBI maps the volume files and hands its threads chunks of ordinal ids
/// (seqdbimpl.cpp:328-350). The size does not change which sequences are searched or
/// their order.
const BLOCK_BYTES: u64 = 1 << 20;

/// Blocks that one parallel round of the preliminary stage reads and searches per
/// thread before their results are merged in ordinal order (a build without threads has no
/// round). No NCBI counterpart (as `BLOCK_BYTES`).
const BLOCKS_PER_THREAD: usize = 8;

/// The state of a `-db` run at a query block's start (`BlastpDatabase::run_mark`). The records of
/// the block calls (`finds_before`, `shown_before`) are marked in place ([`BlockRecord::mark`]);
/// `marks` is their number of marks then, the one mark that a return may go back to.
pub(super) struct RunMark {
    taxdb: shared::TaxdbMark,
    reads: crate::seqdb::ReadsMark,
    marks: u64,
}

/// The state of a `-db` run before its first block (`BlastpDatabase::run_start`).
pub(super) struct RunStart {
    taxdb: shared::TaxdbMark,
    reads: crate::seqdb::RunReadsMark,
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): a record of the block search's calls by ordinal id, in two
/// layers: what the calls before the last query block's start wrote (`before`) and what the
/// calls since wrote (`since`, read first). A block's start (`mark`) moves the second into the
/// first, which costs the entries of one block, not of the run, and a return to that start
/// (`restore`) drops the second (`BlastpDatabase::run_mark`, `restore_run`).
#[derive(Default)]
struct BlockRecord<V> {
    before: rustc_hash::FxHashMap<u32, V>,
    since: rustc_hash::FxHashMap<u32, V>,
    /// The number of marks taken (`mark`).
    marks: u64,
}

impl<V: Copy> BlockRecord<V> {
    /// What the record holds for the ordinal id `ordinal`.
    fn get(&self, ordinal: u32) -> Option<V> {
        self.since
            .get(&ordinal)
            .or_else(|| self.before.get(&ordinal))
            .copied()
    }

    /// Records `value` for the ordinal id `ordinal`.
    fn insert(&mut self, ordinal: u32, value: V) {
        self.since.insert(ordinal, value);
    }

    /// A query block's start: what the calls before it wrote is the record that a return to it
    /// keeps. Returns the number of marks, which names this one.
    fn mark(&mut self) -> u64 {
        self.before.extend(self.since.drain());
        self.marks += 1;
        self.marks
    }

    /// Back to the record of the last mark (`mark`, which returned `marks`).
    fn restore(&mut self, marks: u64) {
        debug_assert_eq!(marks, self.marks, "a return to the last block's start only");
        self.since.clear();
    }
}

/// The BLASTP (and psiblast) database of a call (line LIB-SESSION `Held`,
/// `api::held::HeldDatabases`): opened by the call's first search and read by each later one
/// (`BlastpDatabase::open_held`).
pub(crate) type HeldBlastp = HeldDatabase<BlastpDatabase>;

/// The database of a `-db` search: the opened database and its name as NCBI keeps it
/// (`ResolvedBlastpArgs::db`: the `-db` value without white space at its ends).
pub(crate) struct BlastpDatabase {
    db: SeqDb,
    name: Vec<u8>,
    /// The taxonomy database of this run, opened at the first name asked for (outfmt 15 and 16,
    /// and the batches' prefetch of outfmt 0, 5, 6 and 7).
    taxdb: shared::TaxdbRun,
    /// The program that LOSAT's refusals name: BLASTP or PSIBLAST (`BlastpApp::name`).
    program: &'static str,
    /// Whether the search shows every hit as its own sequence
    /// (`ResolvedBlastpArgs::shows_own_records`, `showing_own_records`): the reads of its titles
    /// then make the subjects their own (`ParsedSubjects::read`), and no other record is looked
    /// for (`ListedTitles::own`).
    own_records: bool,
    /// The reads where NCBI makes its formatter (`shared::FormatterReads`, `read_at_formatter`):
    /// the check of the database's Seq-ids, whose only effect here is LOSAT's refusal, and the
    /// numbers the statistics read (`SeqDb::statistics`: a total that is not positive reads the
    /// length of OID 0 there, line RG T8n).
    formatter_reads: shared::FormatterReads,
    /// rpsblast: the search units of the database and their statistics (`RpsUnitsAtFormatter`:
    /// the options set where the database opens, `rps_hooks::with_units`; the units built from
    /// the statistics read at the formatter, `read_at_formatter`); `None` for every other search.
    rps_units: Option<RpsUnitsAtFormatter>,
    /// rpsblast: what the RPS searches of this database keep from search to search (its
    /// volumes' set-up and the workers' scratch; `rps_hooks::rps_search`).
    rps_state: std::sync::Mutex<crate::algorithm::rps_search::engine::RpsRunState>,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the subjects with parsed Seq-ids (by ordinal id) for which
    /// the scope of a reporting query of the block search's calls before finds a query by a
    /// generated id (`report::query_bioseq::ScopeFinds::generated`; `finds_after_calls`), so that a
    /// later block's checks of the records that the reports write refuse what the search of all
    /// queries' one call refuses for it. Empty in every other run.
    finds_before: std::sync::Mutex<BlockRecord<()>>,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): what the loads of the block search's calls before gave
    /// each subject with parsed Seq-ids that they report (`report::db_subject::RunShown`, by
    /// ordinal id; `shown_after_calls`), which the search of all queries' one call merges in its
    /// record (a throw of one batch keeps the holder of another unwritten). Empty in every other
    /// run.
    shown_before: std::sync::Mutex<BlockRecord<crate::report::db_subject::RunShown>>,
}

impl SearchDatabase for BlastpDatabase {
    const SEQTYPE: SeqType = SeqType::Protein;

    fn db(&self) -> &SeqDb {
        &self.db
    }

    fn db_mut(&mut self) -> &mut SeqDb {
        &mut self.db
    }

    fn db_name(&self) -> &[u8] {
        &self.name
    }

    fn taxdb_mut(&mut self) -> &mut shared::TaxdbRun {
        &mut self.taxdb
    }

    /// `program` is the opening's. `rps_units` needs nothing here: each search puts in units of its
    /// own options (`open_search_database`: `rps_hooks::with_units`). `rps_state` stays: it holds
    /// what the searches before have checked of the profile files, and what those files were, so that
    /// a search checks a changed one again (`RpsVolumeSetup::open`); each search opens the
    /// files itself and gives their errors and warnings. The records of the block search's calls
    /// before are made again (`finds_before`, `shown_before`), which are one search's, also in a
    /// later query batch of the run, as the records of its loads are
    /// (`shared::TaxdbRun::begin_search`).
    fn begin_own_fields(&mut self) {
        let Self {
            db: _,
            name: _,
            taxdb: _,
            formatter_reads: _,
            program: _,
            own_records: _,
            rps_units: _,
            rps_state: _,
            finds_before,
            shown_before,
        } = self;
        *finds_before = Default::default();
        *shown_before = Default::default();
    }
}

/// rpsblast's search units of its database (`rps_search::volumes::RpsUnits`): the run's options
/// that they read, set where the database opens, and the units, built once from the statistics
/// that the reads at the formatter read (`BlastpDatabase::read_at_formatter`; line WQA-LOG item
/// D35-RPSOID0), as rpstblastn builds its own (`RpsTblastnSearch::for_database`). NCBI reads the
/// database's numbers for its search units at their search (`CLocalRPSBlast::Run`, the setup's
/// read of OID 0), after its formatter: a search that ends before (an empty query, the error of
/// an XInclude format written to standard output) reads none.
struct RpsUnitsAtFormatter {
    /// `-searchsp` (0: none).
    searchsp: i64,
    /// `-dbsize` (0: none).
    dbsize: i64,
    /// The units, once `read_at_formatter` has run.
    units: std::sync::OnceLock<crate::algorithm::rps_search::volumes::RpsUnits>,
}

impl BlastpDatabase {
    /// The database of rpsblast's search, with the options of its search units, `-searchsp`
    /// (`searchsp`, 0: none) and `-dbsize` (`dbsize`): the units are built where the search reads
    /// the database at its formatter (`read_at_formatter`; `rps_hooks::with_units`).
    pub(super) fn with_rps_search(mut self, searchsp: i64, dbsize: i64) -> Self {
        self.rps_units = Some(RpsUnitsAtFormatter {
            searchsp,
            dbsize,
            units: std::sync::OnceLock::new(),
        });
        self
    }

    /// rpsblast's search units (`with_rps_search`), `None` for every other search. LOSAT's
    /// internal error (a panic) where the reads at the formatter have not run
    /// (`read_at_formatter`), as `FormatterReads::statistics`.
    pub(super) fn rps_units(&self) -> Option<&crate::algorithm::rps_search::volumes::RpsUnits> {
        self.rps_units.as_ref().map(|rps| {
            rps.units.get().expect(
                "LOSAT internal error: rpsblast's search units were asked for before the reads at its database's formatter (`BlastpDatabase::read_at_formatter`)",
            )
        })
    }

    /// What the RPS searches of this database keep from search to search (`RpsRunState`), held
    /// by one search at a time.
    pub(super) fn rps_state(
        &self,
    ) -> std::sync::MutexGuard<'_, crate::algorithm::rps_search::engine::RpsRunState> {
        self.rps_state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    /// Whether a load of a sequence with a positive taxid can write a text or throw in this run
    /// (`shared::TaxdbRun::loads_write_texts`).
    pub(super) fn loads_write_texts(&self) -> bool {
        self.taxdb.loads_write_texts(&self.db)
    }

    /// The same, or LOSAT's warning of a short `taxdb.btd` (`shared::TaxdbRun::loads_can_post`): for
    /// the loads that LOSAT does not model, which would lose it.
    pub(super) fn loads_can_post(&self) -> bool {
        self.taxdb.loads_can_post(&self.db)
    }

    /// The run's warning of a short `taxdb.btd` at the load of a sequence with the taxids `taxids`
    /// that no model of the loads holds (`shared::TaxdbRun::short_btd_line`).
    pub(super) fn short_btd_line(&self, taxids: &[i32]) -> Result<String> {
        self.taxdb.short_btd_line(&self.db, taxids, self.program)
    }

    /// Whether a load of a sequence can post a text in this run, which a run of the same search
    /// would post at another place: a load that writes a text or throws
    /// (`shared::TaxdbRun::loads_can_post`, which holds `load_throws`) or a UTF8String header
    /// that a read posts or noted (`SeqDb::scope_utf8_seen`, `SeqDb::utf8_posted`): (d) of the
    /// check of `archive_reads`.
    pub(super) fn loads_may_post(&self) -> bool {
        self.loads_can_post() || self.db.scope_utf8_seen() || self.db.utf8_posted()
    }

    /// NCBI's posts of the titles that the failed batch of `failure` read where it made its
    /// Seq-aligns, which posted NCBI's warning of a UTF8String header or not (`utf8_posted`;
    /// `ErrorAfterBatchReports::title_posts`).
    pub(super) fn failed_title_posts(
        &self,
        failure: &ErrorAfterBatchReports,
        utf8_posted: bool,
    ) -> Result<crate::report::diag_log::Posts> {
        failure.title_posts(&self.db, utf8_posted, self.program)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
    /// NCBI's lines of the OID list builds that a batch (or round) failing after the reports of
    /// those before made before its error, after its reader messages and its request's posts:
    /// the database's where the search built the list before it failed
    /// (`common::database::failed_search_posts`; a set-up error writes none); rpsblast's, those of
    /// the batch's RPS search, which opens the database again (`RpsBatchPosts::start`, every
    /// batch whose search starts, `searched`) and builds its list at the read of a hit's Seq-ids,
    /// where that read failed (`failed_rps_read_posts`); none for a domain section of deltablast's
    /// `-show_domain_hits` (`domain`), which makes no search (as `report_prep`'s batch posts).
    /// Probes of line DBID dlz-alias-sl (NCBI 2.17.0: a first-use alias file whose list throws
    /// at a header read).
    pub(super) fn failed_batch_posts(
        &self,
        domain: bool,
        searched: bool,
    ) -> crate::report::diag_log::Posts {
        use crate::algorithm::common::database::{
            failed_rps_read_posts, failed_search_posts, rps_batch_posts,
        };
        if domain {
            return Default::default();
        }
        if self.rps_units.is_none() {
            return failed_search_posts(&self.db);
        }
        let mut posts = match searched {
            true => rps_batch_posts(&self.db, false, false).start,
            false => Default::default(),
        };
        posts.append(&failed_rps_read_posts(&self.db));
        posts
    }

    /// The taxonomy database's lookups back to a run's start (`shared::TaxdbRun::restart`), the
    /// loads' posts of NCBI's warning of a UTF8String header (`SeqDb::restart_utf8_loads`) and the
    /// model of NCBI's cache of header records (`SeqDb::restart_header_reads`), for the search
    /// again of the batches before a failed one.
    pub(super) fn restart_taxonomy(&self) {
        self.taxdb.restart();
        self.db.restart_utf8_loads();
        self.db.restart_header_reads();
    }

    /// What `restart_taxonomy` goes back from, at a query block's start (`shared::TaxdbRun::mark`,
    /// `SeqDb::reads_mark`): the state that the block's search again of its batches before a
    /// failed one starts from (`restore_run`; `blast_engine.rs` `search_after_formatter`).
    pub(super) fn run_mark(&self) -> RunMark {
        let marks = self.finds_before.lock().expect("the finds before").mark();
        let shown_marks = self.shown_before.lock().expect("the loads before").mark();
        debug_assert_eq!(marks, shown_marks, "the block records are marked together");
        RunMark {
            taxdb: self.taxdb.mark(),
            reads: self.db.reads_mark(),
            marks,
        }
    }

    /// The run's start, before its first block, for `restart_run`.
    pub(super) fn run_start(&self) -> RunStart {
        RunStart {
            taxdb: self.taxdb.mark(),
            reads: self.db.run_mark(),
        }
    }

    /// Back to the run's start `start` (`run_start`), however many blocks ran since: the texts that
    /// a run writes once are written again, and the records of the block calls are empty again
    /// (`x_hand_over`).
    pub(super) fn restart_run(&self, start: RunStart) {
        self.taxdb.restore(start.taxdb);
        self.db.restart_run(start.reads);
        *self.finds_before.lock().expect("the finds before") = BlockRecord::default();
        *self.shown_before.lock().expect("the loads before") = BlockRecord::default();
    }

    /// Back to the state of `mark` (`run_mark`), as `restart_taxonomy` goes back to the run's
    /// start.
    pub(super) fn restore_run(&self, mark: RunMark) {
        self.taxdb.restore(mark.taxdb);
        self.db.restore_reads(mark.reads);
        self.finds_before
            .lock()
            .expect("the finds before")
            .restore(mark.marks);
        self.shown_before
            .lock()
            .expect("the loads before")
            .restore(mark.marks);
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the finds `finds` of a block call's reporting queries for
    /// the subject `ordinal` with those by a generated id of the block search's calls before,
    /// which the run's record then holds (`finds_before`). Whether every scope finds a query
    /// (`ScopeFinds::every`) is the call's own answer: its reports load the subject by the scopes
    /// of its own batches, and where each of them finds a query none does, whatever a batch of a
    /// block before did. The same call asks again (one ask per throw answer) and gets the same
    /// answer.
    pub(super) fn finds_after_calls(
        &self,
        ordinal: u32,
        finds: crate::report::query_bioseq::ScopeFinds,
    ) -> crate::report::query_bioseq::ScopeFinds {
        let mut before = self.finds_before.lock().expect("the finds before");
        let generated = finds.generated || before.get(ordinal).is_some();
        if finds.generated {
            before.insert(ordinal, ());
        }
        crate::report::query_bioseq::ScopeFinds { generated, ..finds }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the loads `now` of a block call for the subject `ordinal`
    /// after those of the block search's calls before (`RunShown::after`; `keeps_scope`: a run
    /// that keeps one scope), which the run's record then holds (`shown_before`; nothing where
    /// they gave nothing), with the record before (`None`: no call before gave the subject
    /// anything). The same call asks again (one ask per throw answer) and gets the same merge.
    pub(super) fn shown_after_calls(
        &self,
        ordinal: u32,
        now: crate::report::db_subject::RunShown,
        keeps_scope: bool,
    ) -> (
        Option<crate::report::db_subject::RunShown>,
        crate::report::db_subject::RunShown,
    ) {
        let mut before = self.shown_before.lock().expect("the loads before");
        let prior = before.get(ordinal);
        let merged = prior.map_or(now, |prior| now.after(prior, keeps_scope));
        if !merged.is_empty() {
            before.insert(ordinal, merged);
        }
        (prior, merged)
    }

    /// The OIDs of the database's ordinal ids, which name the reported sequences without
    /// parsed Seq-ids (`gnl|BL_ORD_ID|n`).
    pub(super) fn oid_map(&self) -> crate::seqdb::OidMap<'_> {
        self.db.oid_map()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
    /// The walk of a call whose reports give it no keys of their own (no listed subjects;
    /// `reports` reports read as `prefetch` says, numbered from `batch_base`), or of the rounds'
    /// epilog (no report, no prefetch): only the later calls' subjects of its batch's one prefetch
    /// that it takes (`CallReads::batch_pass`) and the `Hit`s of the held report that the calls
    /// before handed on (`CallReads::held_in`) load, at the call's first arrival or at the epilog,
    /// after the loads of the calls before on this database in the run record of the throw answer
    /// `answer` (`db_subject::FormatAnswers`), whose walk it is; with the walk's order of those
    /// loads for the call's record (`HitLoads::of_noted`, `BlastpDatabase::note_call_loads`).
    pub(super) fn held_loads(
        &self,
        (batch_base, prefetch, answer): (usize, Option<&shared::BatchPrefetch>, usize),
        reports: usize,
        (run, call): (
            crate::report::db_subject::FormatThrow,
            &crate::report::db_subject::CallReads,
        ),
    ) -> (HitLoads, Option<crate::report::db_subject::WalkIds>) {
        let read = |query: usize| {
            prefetch.map_or_else(
                || crate::report::db_subject::ReportRead::from(false),
                |prefetch| prefetch.report_read(query, batch_base),
            )
        };
        HitLoads::of_noted(
            self.taxdb
                .loads_before(answer, prefetch.and_then(|_| read(0).batch)),
            run,
            (0..reports).map(|query| {
                (
                    read(query),
                    crate::report::db_subject::ReportKeys::Entries(Vec::new()),
                )
            }),
            |_| None,
            |_, _| 0,
            (call, &|holder| shared::holder_lines(&self.db, holder)),
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
    /// The texts of the loads of a held report's `Hit`s (`hits`, the subjects of `made.hits` in
    /// order) where NCBI makes the report (`made`, `HitLoads::made`: the arrival of a report of the
    /// call, after its batch's prefetch, or the epilog): each `Hit` loads its subject, up to the
    /// one whose load throws and fails the report (`made.thrown`; a `Hit` that the `catch` writes
    /// goes on to the next), and the first that asks the taxonomy database opens
    /// it where the run's lookups have not (`shared::RowLookups::Taxids`). The run's record takes
    /// those loads with the call's own, in the order of the call's walk
    /// (`BlastpDatabase::note_call_loads`).
    pub(super) fn held_arrival(
        &self,
        made: &crate::report::db_subject::HeldMade,
        hits: &[crate::report::db_subject::HeldHit],
        held_found: &std::collections::HashSet<(usize, crate::report::db_subject::HeldKey)>,
    ) -> Result<crate::report::blast_xml2::HeldArrival> {
        let made_hits = &hits[..made
            .thrown
            .map_or(hits.len(), |thrown| thrown + 1)
            .min(hits.len())];
        // A `Hit` that the arrival's scope finds as a query loads nothing
        // (`CallReads::held_found`), a carried one and a call's own alike.
        let found = |place: usize| {
            made.hits
                .get(place)
                .is_some_and(|&hit| held_found.contains(&(made.at, hit)))
        };
        let reads = shared::subject_read_texts(
            &self.db,
            &self.taxdb,
            made_hits
                .iter()
                .enumerate()
                .filter(|&(place, _)| !found(place))
                .map(|(place, hit)| (place as u32, hit.ordinal, hit.subject.as_deref())),
            (shared::RowLookups::Taxids, &shared::nothing_found),
            self.program,
        )?;
        let opening = self.taxdb.take_rows_opening(self.program);
        Ok(crate::report::blast_xml2::HeldArrival {
            at: made.at,
            reads,
            opening,
            thrown: made.thrown,
        })
    }

    /// The run's record of what NCBI's BLAST database data loader loaded for a call of
    /// psiblast's or deltablast's rounds (`shared::TaxdbRun::note_loaded_with`), for the stop of
    /// a later round's or query's prefetch and the walks of the later calls and of the epilog:
    /// its own subjects (`own`, `ListedTitles::noted_subjects`) and the subjects of the held
    /// report's `Hit`s that it made at an arrival (`arrived`, each loaded once; not one that the
    /// arrival's scope finds as a query, which loads nothing, `CallReads::held_found`), as one
    /// note of the call's batch `batch`, with the call's walk's loads that NCBI's places answered
    /// with another sequence (`held`, `HitLoads::held_loads`) and the walk's order of all of them
    /// (`order`, `HitLoads::of_noted`): it tells which sequence registered an id last, also where
    /// a sequence that the held report loads holds another's id. In the run record of the throw
    /// answer `answer` (`db_subject::FormatAnswers`), whose walk the note is.
    pub(super) fn note_call_loads<'s, I: IntoIterator<Item = shared::PrefetchSubject<'s>>>(
        &self,
        (answer, batch): (usize, usize),
        (own, arrived): (impl FnOnce() -> I, &'s [crate::report::db_subject::HeldHit]),
        (held, order): (
            &[&crate::report::db_subject::HeldLoad],
            Option<crate::report::db_subject::WalkIds>,
        ),
    ) {
        self.taxdb.note_loaded_with(
            answer,
            batch,
            || {
                let mut noted = rustc_hash::FxHashSet::default();
                own()
                    .into_iter()
                    .chain(arrived.iter().map(|hit| {
                        shared::PrefetchSubject::unflipped(hit.ordinal, hit.subject.as_deref())
                    }))
                    .filter(move |subject| arrived.is_empty() || noted.insert(subject.ordinal))
            },
            (held, order),
        );
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the walk of a call of the block search as the state that the
    /// next block goes on from, in the run record `record` (`shared::TaxdbRun::take_walk`).
    pub(super) fn take_call_walk(&self, record: usize, walk: crate::report::db_subject::WalkIds) {
        self.taxdb.take_walk(record, walk);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410 (cited at
    // `report::db_subject::HitLoads::make_held`: the `Hit`s load in order until a throw fails
    // the report)
    /// LOSAT's refusal of a `Hit` of the held report that the calls before handed on (`held_in`,
    /// `CallReads::held_in`) whose load where this call made the report (`loads`,
    /// `HitLoads::made`) does not give the record that the call of its report wrote for it
    /// (`HeldHit::written`), or is refused (`HitLoad::Refused`), as `HeldHit::check_load` tells.
    /// Where the report is written, the load gives the record of its `Hit`: another sequence's
    /// (`HitLoad::Shown`) is the holder whose record that call wrote (`ShownInstead::written`;
    /// that call checked the holder's record, `ListedTitles::check_parsed_reports`), else it is
    /// refused as a call's own `Hit`s are (`ParsedSubject::fetched`; the XML2 and JSON `Hit`s
    /// show the taxonomy); one that finds the subject (checked in the call of its report) where
    /// that call wrote a holder's record is refused as the subject's own load where its lookup
    /// refuses it, else as a load of that holder (`HeldHitCheck::Fetched`). Where
    /// a later `Hit`'s throw fails the report (`HeldMade::thrown`), no record of it is written (no
    /// check of which record a load gives; a `Hit` before the throw that the scope finds as a
    /// query still gets that query's record, which the writer asks for). In
    /// both, the load of another sequence is its blob, whose taxonomy texts can differ from the
    /// subject's (`shared::check_prefetched_parsed`, as a batch's prefetch's load of such a
    /// subject; `HeldArrival` writes the subject's texts). The `Hit`s after the one whose throw
    /// fails the report load nothing; a `Hit` that the `catch` writes (`HitLoad::Throws`, the
    /// Bioseq's build alone throwing) is checked as the subject's own load (the record that its
    /// call wrote), and the next `Hit` loads. `others_made` (the program that LOSAT's refusal
    /// names): the report's other `Hit`s were made before this walk (deltablast's domain
    /// section, whose report's `-db` `Hit`s the batch's `-db` calls made first): a carried `Hit`
    /// whose throw here fails NCBI's report before them, so that NCBI loads none of them,
    /// which LOSAT refuses.
    /// Returns, where `making` is given (a call's walk), the records of the queries that the
    /// scope there finds for `Hit`s (`HeldMaking::arrival`, `MadeRecord::of_found`); a load that
    /// gives another record than the one that the call of its report wrote is refused.
    pub(super) fn check_held_in(
        &self,
        held_in: &[crate::report::db_subject::HeldHit],
        loads: &HitLoads,
        others_made: Option<&str>,
        making: Option<&HeldMaking<'_>>,
    ) -> Result<Vec<crate::algorithm::blastp::held_report::MadeRecord>> {
        use crate::algorithm::blastp::held_report::{HeldRecord, MadeRecord};
        use crate::report::db_subject::HeldHitCheck;
        let mut records = Vec::new();
        for made in loads.made() {
            if let Some(program) = others_made.filter(|_| made.failure().is_some()) {
                anyhow::bail!(
                    "-outfmt 13 to 16 with -show_domain_hits where a domain database sequence's \
                     load fails in a report that NCBI BLAST+ makes at a later query's domain \
                     section or at the end of the run: NCBI BLAST+ then loads none of that \
                     report's database sequences; this is not supported by LOSAT's {program}"
                );
            }
            let loaded = &made.hits[..made.thrown.unwrap_or(made.hits.len())];
            for &key in loaded {
                // The scope of the arrival finds a query for the `Hit`'s Seq-align id: nothing of
                // the database sequence is loaded (`CallReads::held_found`), and the report
                // writes the query's record, for a carried `Hit` and a call's own alike; also in
                // a report that a later `Hit` fails, whose writer asks each `Hit` before the one
                // that throws for its record (`held_report::write_held_report`).
                let found = making.and_then(|making| making.arrival.get(&(made.at, key)));
                if let Some(find) = found {
                    let record = MadeRecord::of_found(
                        (made.at, key, find.ordinal),
                        find.query,
                        find.subject.alignment_fasta(),
                    )
                    .map_err(|reason| {
                        shared::parsed_refusal(
                            self.oid_map().oid(find.ordinal),
                            &reason,
                            self.program,
                        )
                    })?;
                    records.push(record);
                    continue;
                }
                // The call's own `Hit`s are checked with its reports
                // (`ListedTitles::check_parsed_reports`).
                let crate::report::db_subject::HeldKey::Carried(place) = key else {
                    continue;
                };
                let load = loads.carried(place);
                let hit = &held_in[place];
                let Some(subject) = hit.subject.as_deref() else {
                    continue;
                };
                let refused = |reason: &str| {
                    shared::parsed_refusal(self.oid_map().oid(hit.ordinal), reason, self.program)
                };
                match hit.check_load(load, made.thrown.is_some()) {
                    HeldHitCheck::Nothing => {}
                    HeldHitCheck::Texts => shared::check_prefetched_parsed(
                        &self.db,
                        subject,
                        load,
                        (hit.ordinal, shared::PrefetchLookups::unknown(&self.taxdb)),
                        false,
                        self.program,
                    )?,
                    HeldHitCheck::Fetched(load) => subject
                        .fetched(true, load)
                        .map_err(|reason| refused(&reason))?,
                }
                let kept = hit.written.map_or(HeldRecord::Own, |(holder, line)| {
                    HeldRecord::Holder(holder, line)
                });
                // The checks above refuse every load that gives another record than the one that
                // its call wrote (`HeldHitCheck`): a refused load (`HitLoad::Refused`), which gives
                // the subject's own record, comes only where the call wrote that record too
                // (`HeldHit::written` None).
                if making.is_some() && made.thrown.is_none() && HeldRecord::written(load) != kept {
                    return Err(refused(
                        "gives, where NCBI BLAST+ makes the held report of -outfmt 13 to 16, \
                         another record than the one that its search wrote",
                    ));
                }
            }
        }
        Ok(records)
    }

    /// `-show_gis` for the subjects of the reports (`ParsedSubject::showing_gis`).
    pub(super) fn showing_gis(mut self, show_gis: bool) -> Self {
        self.db.set_reports_show_gis(show_gis);
        self
    }

    /// The database of a search that shows every hit as its own sequence, or not (`own_records`).
    pub(super) fn showing_own_records(mut self, own: bool) -> Self {
        self.own_records = own;
        self
    }

    /// Whether the search looks its subjects' names up (`shared::TaxdbRun::set_reads_tax_names`).
    pub(super) fn reading_tax_names(mut self, reads_tax_names: bool) -> Self {
        self.taxdb
            .set_reads_tax_names(&mut self.db, reads_tax_names);
        self
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// Sets whether multithreaded DB-split scans stop at the first negative-length OID.
    pub(super) fn with_mt_stop_at_negative(mut self, stop: bool) -> Self {
        self.db.set_mt_stop_at_negative(stop);
        self
    }

    /// Whether NCBI's formatter keeps its scope across query batches (`SeqDb::set_formatter_keeps_scope`: BLAST XML, outfmt 5); one run record per throw answer of the run
    /// (`report_prep::run_answers`), each keeping earlier batches' scopes as its formats alone do
    /// (`record_keeps`, by answer; `shared::TaxdbRun::set_record_keeps_scope`).
    pub(super) fn keeping_scope(
        mut self,
        keeps: bool,
        record_keeps: impl IntoIterator<Item = Option<bool>>,
    ) -> Self {
        self.db.set_formatter_keeps_scope(keeps);
        self.taxdb.set_record_keeps_scope(record_keeps);
        self
    }

    /// The number of the run's throw answers that its records hold, those of a call of `answers`
    /// answers made (`shared::TaxdbRun::answer_records`).
    pub(super) fn answer_records(&self, answers: usize) -> usize {
        self.taxdb.answer_records(answers)
    }

    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch (or of a query's
    /// rounds in psiblast; `shared::TaxdbRun::reset_scope`).
    pub(super) fn reset_scope(&self) {
        self.taxdb.reset_scope();
    }

    /// LOSAT's check of the dropped queries (`dropped`) of the batch whose searched queries are
    /// `batch` against this database's sequences that the batch loads
    /// (`report::query_bioseq::DroppedQueries::refuse_batch_loads`, the one owner of its rule: once
    /// per batch, at its end): `call_loads`, the OIDs that the call loads for the batch, and
    /// `ends_batch`, whether the batch ends with the call; in a run of one batch the check adds the
    /// run's record of the database's loads (`shared::TaxdbRun::loaded`, noted by every psiblast
    /// and deltablast round call before its reports, `ListedTitles::note_loaded`). `domain`:
    /// deltablast's domain database of `-show_domain_hits` (`DeltaRun::scope_domain`), whose
    /// loader's loads the end of the batch checks too.
    pub(super) fn refuse_dropped_loads(
        &self,
        dropped: &crate::report::query_bioseq::DroppedQueries,
        batch: std::ops::Range<usize>,
        call_loads: impl FnOnce() -> Vec<u32>,
        ends_batch: bool,
        domain: Option<&BlastpDatabase>,
    ) -> Result<()> {
        use crate::report::query_bioseq::{
            ScopeDatabase, DATABASE_SEQUENCE, DOMAIN_DATABASE_SEQUENCE,
        };
        let domain = domain.map(|domain| ScopeDatabase {
            sequence: DOMAIN_DATABASE_SEQUENCE,
            seqdb: &domain.db,
            lookup: None,
            indexed: None,
        });
        dropped.refuse_batch_loads(
            batch,
            call_loads,
            ends_batch,
            &ScopeDatabase {
                sequence: DATABASE_SEQUENCE,
                seqdb: &self.db,
                lookup: None,
                indexed: None,
            },
            domain.as_ref(),
            || {
                let oids = self.oid_map();
                let recorded = self.taxdb.loaded();
                recorded
                    .into_iter()
                    .map(|ordinal| oids.oid(ordinal).get())
                    .collect()
            },
            self.program,
        )
    }

    /// Opens the database of `-db name` (`algorithm::common::database::open_database`)
    /// with the command line's errors, which name `program`. The formatter's opening of each name
    /// and its reads are made too (`open_at_formatter`, `read_at_formatter`), as a search makes
    /// them before it searches.
    #[cfg(test)]
    pub(super) fn open(
        name: impl AsRef<[u8]>,
        settings: &ApplicationSettings,
        program: &'static str,
    ) -> Result<Self> {
        let database = Self::open_restricted(
            name.as_ref(),
            settings,
            program,
            None,
            None,
            crate::seqdb::SearchProfiles::None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
        )?;
        database.open_at_formatter(None, program, None, None, &mut std::io::sink())?;
        database.read_at_formatter()?;
        Ok(database)
    }

    /// `open` with the database restricted to the taxid or seqid list `list` of the command
    /// line, and with the id of the database mask `mask` checked (`-db_soft_mask`,
    /// `-db_hard_mask`; series NP, M4b) (`shared::restrict_database`, whose warnings go to
    /// `diagnostics`). No name is opened again (`open_at_formatter`) and no header is read: the
    /// search reads the first headers where NCBI makes its formatter (`read_at_formatter`).
    /// `profiles` says what else the search opens (rpsblast's RPS volumes, deltablast's domain
    /// database), for the room made for its files (`SeqDb::on_demand_files`).
    pub(super) fn open_restricted(
        name: &[u8],
        settings: &ApplicationSettings,
        program: &'static str,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        profiles: crate::seqdb::SearchProfiles,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    ) -> Result<Self> {
        let db = shared::open_restricted(
            &shared::SearchOpening {
                name,
                seqtype: Self::SEQTYPE,
                settings,
                list,
                mask,
                profiles,
                program,
                app: program,
            },
            None,
            diagnostics,
        )?;
        Ok(Self {
            db,
            name: name.to_vec(),
            taxdb: shared::TaxdbRun::default(),
            program,
            own_records: false,
            formatter_reads: shared::FormatterReads::of(settings),
            rps_units: None,
            rps_state: Default::default(),
            finds_before: Default::default(),
            shown_before: Default::default(),
        })
    }

    /// The database of the search in `held` (line LIB-SESSION `Held`, [`HeldDatabase::open`]): the
    /// one opened by an earlier search of the call, as a fresh opening, else `open_restricted`,
    /// kept in `held` for the later searches. `stream` and `archive` take the opening's writes;
    /// `first_query_ordinal` is the run's place of the search's first query.
    pub(super) fn open_held(
        held: &mut HeldBlastp,
        name: &[u8],
        first_query_ordinal: usize,
        settings: &ApplicationSettings,
        program: &'static str,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        profiles: crate::seqdb::SearchProfiles,
        stream: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> Result<Self> {
        // No opening is made before the search: BLASTN's mixer sizes no batch of this program.
        held.open(
            name,
            first_query_ordinal,
            stream,
            archive,
            |diagnostics, _| {
                Self::open_restricted(name, settings, program, list, mask, profiles, diagnostics)
            },
        )
    }

    /// The formatter's opening of each name of the database, with the database masking `option`
    /// (`shared::open_names_at_formatter`; line D35-E1 step 3b; `app`: the running application,
    /// the prefix of its warnings): its warnings and lines go to `diagnostics` (as messages of the
    /// archive `archive`), and the masking's program options to `archive` and `strategy`. Every
    /// search of the database that makes a formatter makes it, masked or not, before it asks for
    /// the names' records (`pairwise_database`); deltablast's domain search, which makes none, at
    /// its opening (`open_names_without_formatter`).
    pub(super) fn open_at_formatter(
        &self,
        option: Option<&crate::blastinput::db_mask::DbMaskOption>,
        app: &str,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<Option<crate::blastinput::db_mask::ResolvedMask>> {
        shared::open_names_at_formatter(
            &self.db,
            &self.name,
            option,
            self.program,
            app,
            archive,
            strategy,
            diagnostics,
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
    /// The opening of each name of the database (`SeqDb::read_name_records`, with the names' masks
    /// where the search has a database mask, `masks`) of a search that makes no formatter:
    /// deltablast's domain search (`CDeltaBlast::x_FindDomainHits`, `delta_hooks::open_side`),
    /// right after its opening (`open_restricted`): the records its reports read, its error
    /// (`shared::database_error`), not its lines, which only a formatter's opening writes (probe
    /// O4-6 of line RG-F3).
    pub(super) fn open_names_without_formatter(&self, masks: bool) -> Result<()> {
        let read = self.db.read_name_records(&self.name, masks);
        self.db.take_name_cerr();
        read.map_err(|error| shared::database_error(error, self.program))
    }

    /// The reads of the database where NCBI makes its formatter (`shared::FormatterReads::read`:
    /// the check of its Seq-ids; a database with parsed Seq-ids, line DBID: BLASTP (ID2a) and
    /// psiblast read it): once, right after the search's check of the XInclude formats
    /// (`make_formatter`), or where deltablast opens its domain database
    /// (`delta_hooks::open_side`). rpsblast's search units are built here, from the statistics
    /// read (`RpsUnits::of`, with the refusals of its volumes' own reads of OID 0), once: the one
    /// read of the statistics of every search of the database.
    pub(super) fn read_at_formatter(&self) -> Result<()> {
        self.formatter_reads.read(&self.db, self.program)?;
        if let Some(rps) = self
            .rps_units
            .as_ref()
            .filter(|rps| rps.units.get().is_none())
        {
            let units = crate::algorithm::rps_search::volumes::RpsUnits::of(
                &self.db,
                self.statistics(),
                rps.searchsp,
                rps.dbsize,
                self.program,
            )?;
            // Set once: a later call skips the build (`filter` above).
            let _ = rps.units.set(units);
        }
        Ok(())
    }

    /// Whether the database has parsed Seq-ids, as read at the formatter (`read_at_formatter`).
    pub(super) fn parsed_seqids(&self) -> bool {
        self.formatter_reads.parsed_seqids()
    }

    /// Whether the `Hit`s of XML2 and JSON may load a sequence by a parsed Seq-id, whose lookup can
    /// give another sequence: some sequence has parsed Seq-ids, not only a volume's first.
    pub(super) fn hits_load_by_id(&self) -> bool {
        self.parsed_seqids() || self.db.has_seqid_index()
    }

    /// Whether a lookup of a `Hit`'s taxid in the taxonomy database may be refused, at any batch
    /// (`shared::taxdb_may_refuse`).
    pub(super) fn hit_taxids_may_refuse(&self) -> bool {
        self.taxdb_found() && shared::taxdb_may_refuse(&self.db)
    }

    /// The opened database: rpsblast reads its volume's path and its profiles' consensus
    /// sequences (`rps_hooks`).
    pub(super) fn seqdb(&self) -> &SeqDb {
        &self.db
    }

    /// The `-db` value as NCBI keeps it.
    pub(super) fn name(&self) -> &[u8] {
        &self.name
    }

    /// Whether `taxdb.bti` is on the search path, asked once for the run
    /// (`shared::TaxdbRun::found`): the batches' prefetch reads the taxonomy database only then
    /// (`ListedTitles::prefetch_messages`).
    pub(super) fn taxdb_found(&self) -> bool {
        self.taxdb.found(&self.db)
    }

    /// `model` in the state of NCBI's run alone of the formats of the throw answer `answer`, which
    /// prefetch by the other answer of `s_PreFetchSeqs` than the call's first format
    /// (`shared::TaxdbRun::as_answer_run`).
    pub(super) fn as_answer_run<T>(&self, answer: usize, model: impl FnOnce() -> T) -> T {
        self.taxdb.as_answer_run(&self.db, answer, model)
    }

    /// Takes `main`'s state of NCBI's warning of a UTF8String header for this database's reads
    /// (`SeqDb::share_utf8_post_of`): deltablast's domain database, where it opens, shares
    /// `-db`'s, as NCBI posts the warning once per process.
    pub(super) fn share_utf8_post_of(&mut self, main: &BlastpDatabase) {
        self.db.share_utf8_post_of(&main.db);
    }

    /// Takes `main`'s taxonomy database for this database's lookups and other reads of it:
    /// deltablast's domain database shares `-db`'s, as NCBI's process has one: its readers read
    /// the files of `-db` (`SeqDb::share_taxdb_of`), and its run's lookups go through the handle
    /// of `-db`'s run, so the texts of opening come once (`shared::TaxdbRun::share_taxdb_of`).
    pub(super) fn share_taxdb_of(&self, main: &BlastpDatabase) {
        self.db.share_taxdb_of(&main.db);
        self.taxdb.share_taxdb_of(&main.taxdb, &main.db);
    }

    /// The end of a search in which this database shared `-db`'s states (`share_utf8_post_of`,
    /// `share_taxdb_of`): it has its own again, before the run's next search starts it
    /// (`HeldDatabase::open`) and it shares `-db`'s of that search.
    pub(super) fn end_sharing(&mut self) {
        self.db.end_sharing();
        self.taxdb.end_sharing();
    }

    /// The number of included sequences (`SeqDb::num_seqs`: the OIDs that the alias files'
    /// ranges and a list include, not NCBI's `GetNumSeqs`).
    pub(super) fn num_sequences(&self) -> u32 {
        self.db.num_seqs()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:145-150
    /// The shortest sequence length of the preliminary hit cutoff (`BlastSeqSrcGetMinSeqLen`,
    /// `min_subject_length` of `BLAST_GapAlignSetUp`): `CSeqDB::GetMinLength`
    /// (`SeqDb::min_length`: the alias files' `MIN_SEQ_LENGTH` or `BLAST_SEQSRC_MINLENGTH`
    /// without a list, the scanned shortest length with one, line DI-8).
    pub(super) fn cutoff_subject_length(&self) -> i32 {
        self.db.min_length()
    }

    /// The numbers the statistics read, with NCBI's types (`SeqDb::statistics`), as read at the
    /// formatter (`read_at_formatter`).
    pub(super) fn statistics(&self) -> crate::seqdb::DbStatistics {
        self.formatter_reads.statistics()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:904-906
    /// The total length the statistics' setup reads (`DbStatistics::setup_total`), NCBI's `Int8`
    /// on every target: an alias file's `LENGTH` declares it, so it is not bounded by the
    /// letters LOSAT holds (2^32 or more on a 32-bit target).
    pub(super) fn total_letters(&self) -> i64 {
        self.statistics().setup_total
    }

    /// The length of the included sequences (`SeqDb::included_length`), which the schedules read.
    pub(super) fn included_letters(&self) -> Result<u64, crate::seqdb::SeqDbError> {
        self.db.included_length()
    }

    /// Whether a list kept no sequence of the database (`SeqDb::filtered_empty`).
    pub(super) fn filtered_empty(&self) -> bool {
        self.db.filtered_empty()
    }

    /// The taxids of the search's list (`SeqDb::list_taxids`).
    pub(super) fn list_taxids(&self) -> &[i32] {
        self.db.list_taxids()
    }

    /// The GIs of the search's list (`SeqDb::list_gis`).
    pub(super) fn list_gis(&self) -> &[i64] {
        self.db.list_gis()
    }

    /// The number of sequences the statistics' setup reads (`DbStatistics::setup_count`), NCBI's
    /// `Int4`.
    pub(super) fn statistics_num_sequences(&self) -> i32 {
        self.statistics().setup_count
    }

    /// Whether the first query batch with a valid context fails with NCBI's `Database memory map
    /// file error` (`SeqDb::first_oid_read_fails`: no OID, and statistics that read OID 0).
    pub(super) fn first_oid_read_fails(&self) -> bool {
        self.db.first_oid_read_fails()
    }

    /// The error of the preliminary search's first read of the sequences after a batch's set-up
    /// checks, where a sequence file cannot be opened (`shared::sequence_file_read_error`).
    pub(super) fn sequence_file_read_error(&self, program: &str) -> Option<anyhow::Error> {
        shared::sequence_file_read_error(&self.db, program)
    }

    /// What the `Database:` lines of the pairwise report show
    /// (`algorithm::common::database::pairwise_database`): the title (the name as given
    /// for an empty title), the date and the real totals, also with `-dbsize`.
    pub(super) fn pairwise_database(&self) -> PairwiseDatabase {
        shared::pairwise_database(&self.db)
    }

    /// `pairwise_database` of a search masked with `mask` (`None`: not masked): each name's
    /// algorithm, which the `Masked using:` lines show (`shared::pairwise_database_masked`).
    pub(super) fn pairwise_database_masked(
        &self,
        mask: Option<&crate::blastinput::db_mask::ResolvedMask>,
    ) -> PairwiseDatabase {
        shared::pairwise_database_masked(&self.db, mask.map(|mask| mask.shown.as_slice()))
    }

    /// The names of the taxonomy database that the rows of the custom tabular report `spec`
    /// look up for the subjects' and their batch holders' taxonomies `taxonomy`
    /// (`shared::tabular_names`, with the run's `TaxdbRun`); `program` names NCBI's messages and
    /// LOSAT's refusals (`BLASTP`, `PSIBLAST`).
    pub(super) fn tabular_names<'t>(
        &self,
        spec: &crate::report::tabular::TabularSpec,
        taxonomy: impl IntoIterator<Item = &'t crate::report::tabular::TabularTaxonomy>,
        program: &str,
    ) -> Result<Option<crate::report::tabular::TabularNames>> {
        shared::tabular_names(&self.db, &self.taxdb, spec, taxonomy, program)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:821-848
/// The length adjustment and the effective search space of a query of `query_len`
/// letters against a database of `db_length` letters (the real total, or `-dbsize`) and
/// `db_num_seqs` sequences (NCBI's `Int4`), in NCBI's `Int8` (`stats::setup::calc_eff_lengths`):
/// the search space as the reports print it, and as the statistics read it (a `double`). A
/// product that does not fit `Int8`, where NCBI's arithmetic overflows, is rejected (the refusal
/// names `program`).
pub(super) fn blastp_database_search_space(
    query_len: usize,
    db_length: i64,
    db_num_seqs: i32,
    params: &KarlinParams,
    program: &str,
) -> Result<(SearchSpace, i64)> {
    let query_length = i64::try_from(query_len).unwrap_or(i64::MAX);
    let lengths = crate::stats::setup::calc_eff_lengths(
        query_length,
        db_length,
        db_num_seqs,
        params,
        0,
        program,
    )?;
    Ok((
        SearchSpace {
            effective_space: lengths.eff_searchsp as f64,
            length_adjustment: i64::from(lengths.length_adjustment),
        },
        lengths.eff_searchsp,
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1559-1593
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:494-508
// NCBI searches the stored bytes in place, O (26) included. Its lookup table indexes all 28 letters
// (blast_aalookup.c:244), and the query never holds O (the query encoder reads it as X,
// blast_setup_cxx.cpp:894-898), so a stored O meets a query word only as a neighbour: a word whose
// score with O's row and column (those of X, blast_stat.c:1583-1593) is at the threshold or more. A
// query word whose self score is under the threshold sits under its own letters only, so `AXA` (7
// with BLOSUM62, threshold 11) meets a stored `AXA` and not a stored `AOA`. The search therefore
// reads a stored O as it is: the score rows of the extension give it X's row and column, a PSSM its
// own column O, and the redo and the reports read the stored letter (`ListedSubjects`). A stored
// gap character (0, which makeblastdb writes for `-` in a protein FASTA) is searched as the residue
// it is in NCBI: row and column 0 stay `BLAST_SCORE_MIN`, so an ungapped extension stops at it and
// a gapped alignment goes round it with a gap, and NCBI's reports show it as `-`
// (`recount_shown_identities`). A byte that is no NCBIstdaa residue (28 or more) indexes NCBI's
// matrix past its rows and is rejected.
/// Checks the block `block` (the sequences from the ordinal id `range.first_ordinal`) for the
/// search, which reads its bytes as they are stored: a sequence that LOSAT cannot search as NCBI
/// does is an error that names its OID (`oids`, the database's) and `program`.
fn prepare_search_block(
    block: &SequenceBlock,
    oids: crate::seqdb::OidMap<'_>,
    program: &str,
) -> Result<()> {
    let sequences = block.len();
    let invalid = holds_non_residue_byte(block.protein_bytes());
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
    // A well-formed block holds one sentinel byte before its first sequence and one
    // after every sequence. Sequences with NCBI 32-bit length <= 0 (empty or >= 2^31) are
    // skipped by NCBI and stored as `[0, 0]`.
    let sentinels_in_place = (0..sequences).all(|i| {
        let with_sentinels = block.protein_with_sentinels(i);
        with_sentinels.len() == 2
            || (with_sentinels[0] == NCBISTDAA_GAP
                && with_sentinels[with_sentinels.len() - 1] == NCBISTDAA_GAP)
    });
    if !invalid && sentinels_in_place {
        return Ok(());
    }
    for i in 0..sequences {
        let with_sentinels = block.protein_with_sentinels(i);
        if with_sentinels.len() == 2 {
            continue;
        }
        let ordinal = block.first_ordinal() + i as u32;
        shared::protein_defect(with_sentinels)
            .map_err(|defect| defect.refusal(oids.oid(ordinal), program))?;
    }
    bail!("a database block is not well-formed, which is not supported by LOSAT's {program}")
}

// No NCBI counterpart: LOSAT's check of a block's bytes (`prepare_search_block`). The flag is made
// with `u8` lanes and no branch per byte, so the compiler works on 16 bytes (32 with AVX2) at a
// time; a loop with a branch per byte and a `usize` count of the gap bytes had taken 38 % of the
// cycles of a one-thread blastp-fast `-db` search (one 357-residue query against UniRef50 volume
// 00).
/// Whether a byte of `bytes` is no NCBIstdaa residue (28 or more).
fn holds_non_residue_byte(bytes: &[u8]) -> bool {
    const _: () = assert!(BLASTAA_SIZE <= u8::MAX as usize);
    const BLASTAA_SIZE_U8: u8 = BLASTAA_SIZE as u8;
    let mut invalid = 0u8;
    for &byte in bytes {
        invalid |= u8::from(byte >= BLASTAA_SIZE_U8);
    }
    invalid != 0
}

/// Reads the block `range` and prepares it for the search (`prepare_search_block`); the errors
/// name `program`.
fn read_search_block(db: &SeqDb, range: BlockRange, program: &str) -> Result<SequenceBlock> {
    let block = db
        .read_protein_search_block(range)
        .map_err(|error| shared::search_read_error(error, program))?;
    prepare_search_block(&block, db.oid_map(), program)?;
    Ok(block)
}

/// Sequence `i` of a prepared block as the kernel reads it.
fn block_subject(block: &SequenceBlock, i: usize) -> BlastpSubjectRef<'_> {
    let aa_seq = block.protein_with_sentinels(i);
    BlastpSubjectRef {
        aa_seq,
        aa_len: aa_seq.len() - 2,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:160-172
/// The offset of the diagonal table after the sequences of `range` when it is
/// `diag_offset` before them: the recurrence of `BlastpSubjectScratch::finish_subject`
/// over the sequence lengths of the index. A sequence without letters is not searched
/// (blast_engine.c:1429-1432), so the offset does not move for it.
///
/// (`diag_offset_over` on those lengths.)
///
/// No search result depends on this value: from a cleared table, every starting offset
/// from `window` up to INT4_MAX / 4 gives the same decisions (a cleared entry reads as
/// `diff >= window`, or `diff >= 0` for one hit, and its flag is 0). A block starts at
/// the one-thread offset so that its table holds the values of the one-thread table and
/// the INT4_MAX / 4 reset (which keeps the 31-bit `last_hit` in range) falls on the
/// same sequences.
///
/// The lengths come from the index entries that the block's read reads (`Volume::read_block`):
/// when they cannot be read here, the offset is returned unchanged, and the block's read meets
/// the same error, which the round returns.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn diag_offset_after(db: &SeqDb, range: BlockRange, diag_offset: i32, window: i32) -> i32 {
    db.volumes()[range.volume]
        .index()
        .sequence_offsets(range.first, range.end)
        .map_or(diag_offset, |offsets| {
            diag_offset_over(&offsets, diag_offset, window)
        })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:160-172
/// `diag_offset_after` over the sequence offsets `offsets` of a block
/// (`IndexFile::sequence_offsets`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn diag_offset_over(offsets: &[u32], mut diag_offset: i32, window: i32) -> i32 {
    for bounds in offsets.windows(2) {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
        // The sequence and the sentinel byte after it; proteins whose NCBI 32-bit length is <= 0
        // (`0`, `>= 2^31`, or non-ascending offsets) are skipped and do not advance the diagonal
        // offset.
        let subject_length =
            crate::seqdb::ncbi_protein_length(bounds[1].wrapping_sub(bounds[0]).wrapping_sub(1));
        if subject_length <= 0 {
            continue;
        }
        if diag_offset >= i32::MAX / 4 {
            diag_offset = window;
        } else {
            diag_offset += subject_length + window;
        }
    }
    diag_offset
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1426
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1553-1554
/// The preliminary stage of a database search: every sequence, in the order of its
/// ordinal id, through the per-subject kernel `process_subject`, with its HSP lists put
/// into `x_compact_hit_lists` in that order (NCBI's loop with one thread).
///
/// One thread, or a build without threads: the blocks in order, one scratch (one diagonal table)
/// for the whole database, the hit lists updated after every subject, as the one-thread loop of
/// the `-subject` path.
///
/// More threads: rounds of blocks. The blocks of a round are read and searched in
/// parallel; each worker starts its block from a cleared diagonal table at the offset
/// that the one-thread order gives the block's first sequence
/// (`prepare_independent_subject`, `diag_offset_after`) and advances it inside the block
/// as the one-thread path does. A table entry left by an earlier subject is below the
/// offset of every later subject by at least the window, so it reads as a cleared entry
/// does (the property the parallel `-subject` path uses per subject). The round's
/// results are put into the hit lists in ordinal order, and its blocks are dropped
/// before the next round is read: during this stage a worker holds one block at a
/// time, so the sequence memory is bounded by the threads and the block size, not by
/// the database (the results of a round wait for the merge; after the stage,
/// `ListedSubjects` holds the sequences of the listed subjects). A block that cannot be
/// read or searched does not stop the other blocks of its round; the round's first
/// error in ordinal order is returned, the error of the one-thread order (the blocks
/// are cut alike). The hit lists hold the compact element (`x_prelim_compact.rs`).
/// EXPERIMENT (LOSAT_X_BPDBCUT): with more than one thread the blocks are cut by the
/// database size and the thread count, and a failed search returns the one-thread order's
/// error (`database/x_db_cut.rs`, exactness argument in its header).
///
/// Returns where a negative length stopped the scan, and what the search counted of the blocks up
/// to there (`ScanEnd`). With more threads they can have searched later blocks by then: nothing of
/// them reaches `sink` or the count, and what `process_subject` noted elsewhere of a sequence from
/// that ordinal id on is the caller's to drop.
#[allow(clippy::too_many_arguments)]
pub(super) fn search_blocks<S, K, P>(
    database: &BlastpDatabase,
    pool: &crate::utils::threading::SearchPool<'_>,
    window: i32,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
) -> Result<ScanEnd>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
    // The search's first request of OIDs builds NCBI's OID list (`SeqDb::start_search_scan`: a
    // read that fails after it writes the alias files' lines first, `preliminary_search_error`).
    // A list that includes no OID leaves no block, but NCBI's multithreaded DB-split scan still
    // reads the raw OIDs of the iteration range (`SeqDb::mt_check_scan_without_blocks`), whose
    // error replaces the warning of the empty database.
    database
        .seqdb()
        .start_search_scan()
        .map_err(|error| shared::search_read_error(error, database.program))?;
    // EXPERIMENT (LOSAT_X_BPDBCUT): `database/x_db_cut.rs`.
    let end = if x_db_cut::x_bp_db_cut() {
        x_db_cut::x_search_blocks_cut(
            database,
            pool,
            window,
            BLOCKS_PER_THREAD,
            new_scratch,
            process_subject,
            sink,
        )?
    } else {
        search_blocks_of(
            database,
            pool,
            window,
            BLOCK_BYTES,
            BLOCKS_PER_THREAD,
            new_scratch,
            process_subject,
            sink,
        )?
    };
    // The loops end as at the last block when the caller asks to stop: outside them, so that the
    // cut does not take the stop for a block that cannot be read.
    pool.stop().check()?;
    Ok(end)
}

/// `search_blocks` with blocks of at most `block_bytes` and rounds of `blocks_per_thread`
/// blocks per thread. Returns what `search_blocks` returns.
#[allow(clippy::too_many_arguments)]
fn search_blocks_of<S, K, P>(
    database: &BlastpDatabase,
    pool: &crate::utils::threading::SearchPool<'_>,
    window: i32,
    block_bytes: u64,
    blocks_per_thread: usize,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
) -> Result<ScanEnd>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    // EXPERIMENT (LOSAT_X_BPDBKEEP): `database/x_db_keep.rs`.
    if x_db_keep::x_bp_db_keep() {
        return x_db_keep::x_search_blocks_kept(
            database,
            pool,
            window,
            block_bytes,
            blocks_per_thread,
            new_scratch,
            process_subject,
            sink,
        );
    }
    search_blocks_made(
        database,
        pool,
        window,
        block_bytes,
        blocks_per_thread,
        new_scratch,
        process_subject,
        sink,
    )
}

/// `search_blocks_of` without LOSAT_X_BPDBKEEP: each task makes its scratch and reads its block
/// into a new buffer.
#[allow(clippy::too_many_arguments)]
fn search_blocks_made<S, K, P>(
    database: &BlastpDatabase,
    pool: &crate::utils::threading::SearchPool<'_>,
    window: i32,
    block_bytes: u64,
    blocks_per_thread: usize,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
) -> Result<ScanEnd>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink,
{
    let db = &database.db;
    let stop = pool.stop();
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if super::blastp_should_parallelize_stage(
        "prelim",
        pool.threads(),
        pool.threads(),
        db.num_seqs() as usize,
        db.num_seqs() as usize,
    ) && pool.enabled()
    {
        let round_blocks = pool.threads().saturating_mul(blocks_per_thread).max(1);
        let mut end = ScanEnd::default();
        let mut next_ordinal = 0u32;
        let mut diag_offset = window;
        loop {
            // The blocks of the round and the diagonal offset of each one's first
            // sequence in the one-thread order.
            let mut round: Vec<(BlockRange, i32)> = Vec::with_capacity(round_blocks);
            while round.len() < round_blocks {
                let Some(range) = db.next_block(next_ordinal, block_bytes) else {
                    break;
                };
                round.push((range, diag_offset));
                diag_offset = diag_offset_after(db, range, diag_offset, window);
                next_ordinal = range.end_ordinal();
            }
            if round.is_empty() {
                break;
            }
            let found: Vec<Result<(Vec<BlastpSubjectResult>, ScanEnd)>> = pool.install(|| {
                round
                    .par_iter()
                    .map_init(
                        new_scratch,
                        |scratch,
                         &(range, first_diag_offset)|
                         -> Result<(Vec<BlastpSubjectResult>, ScanEnd)> {
                            let block = read_search_block(db, range, database.program)?;
                            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
                            let (read, stopped) = (block.len(), block.stopped_at_negative());
                            scratch.prepare_independent_subject(first_diag_offset);
                            let mut with_hits = Vec::new();
                            let mut subject_result = BlastpSubjectResult::new(0);
                            for i in 0..block.len() {
                                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1580-1583
                                if stop.asked() {
                                    break;
                                }
                                let s_idx = range.first_ordinal as usize + i;
                                process_subject(
                                    scratch,
                                    s_idx,
                                    block_subject(&block, i),
                                    &mut subject_result,
                                );
                                if !subject_result.x_compact_hsp_lists.is_empty() {
                                    with_hits.push(std::mem::replace(
                                        &mut subject_result,
                                        BlastpSubjectResult::new(0),
                                    ));
                                }
                            }
                            let counted = std::mem::take(&mut scratch.counted);
                            Ok((with_hits, ScanEnd::of_block(range, read, stopped, counted)))
                        },
                    )
                    .collect()
            });
            if stop.asked() {
                return Ok(end);
            }
            // The subjects without HSP lists change no hit list, so the order of the
            // updates is the one-thread order.
            for block_results in found {
                let (results, block_end) = block_results?;
                for mut subject_result in results {
                    sink.add(&mut subject_result);
                }
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
                if end.extend(block_end) {
                    return Ok(end);
                }
            }
        }
        return Ok(end);
    }
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let _ = (window, blocks_per_thread);

    let mut scratch = new_scratch();
    let mut subject_result = BlastpSubjectResult::new(0);
    let mut end = ScanEnd::default();
    let mut next_ordinal = 0u32;
    'blocks: while let Some(range) = db.next_block(next_ordinal, block_bytes) {
        let block = read_search_block(db, range, database.program)?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        let (read, stopped) = (block.len(), block.stopped_at_negative());
        for i in 0..block.len() {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1580-1583
            if stop.asked() {
                break 'blocks;
            }
            process_subject(
                &mut scratch,
                range.first_ordinal as usize + i,
                block_subject(&block, i),
                &mut subject_result,
            );
            sink.add(&mut subject_result);
        }
        let counted = std::mem::take(&mut scratch.counted);
        if end.extend(ScanEnd::of_block(range, read, stopped, counted)) {
            break;
        }
        next_ordinal = range.end_ordinal();
    }
    Ok(end)
}

/// The database sequences that the preliminary hit lists name, read by ordinal id after
/// the preliminary stage: they stand for the subject set in the composition redo. Their
/// definition lines are read after the redo, for the final hit lists only
/// (`read_titles`).
///
/// From here on a hit list names a sequence by its rank among the listed ordinal ids
/// (`ordinals[rank]`), so that the code of the `-subject` path indexes these vectors as
/// it indexes the encoded subject set. The rank grows with the ordinal id, so every
/// comparison that breaks a tie by the ordinal id (`s_EvalueCompareHSPLists`,
/// `ScoreCompareHSPs`; `hsp.rs`) gives the same order.
pub(super) struct ListedSubjects {
    /// The listed ordinal ids, ascending.
    pub(super) ordinals: Vec<u32>,
    /// The sequences as stored (O stays O), between two sentinel bytes, by rank: empty
    /// until the redo has run (it reads each match's subject from the database, `x_list`), and
    /// then what the reports read (`x_read_shown`): a subject whose residues no report reads holds
    /// its length only (`aa_seq` empty). Each subject read is in its read's buffer, without a
    /// copy (`XShownEncoded`).
    pub(super) encoded: XShownEncoded,
    /// The number of residues of each subject, by rank (`x_list`).
    x_lengths: Vec<u32>,
    /// Whether a read of the redo or of the first Newton problems found a pyrrolysine (O) or a
    /// gap character, by rank (`x_list`).
    x_recounted: Vec<std::sync::atomic::AtomicBool>,
    /// The subjects of the preliminary hit lists whose header holds a UTF8String where a
    /// VisibleString is expected, which NCBI's fetches with `check_oid_exclusion` read
    /// (`exclude_fetched`; `note_fetched`).
    fetched_utf8: XFetchedUtf8,
    /// The call's reads before those of its reported sequences that took a UTF8String for a
    /// VisibleString: of its fetches (`note_fetched`) and of its Seq-aligns (`drop_unaligned`).
    earlier_utf8: std::sync::Mutex<shared::EarlierUtf8>,
    /// The places of the lists that the redo reaches and its fetch excludes, which left the
    /// preliminary hit lists (`exclude_fetched`), by query and place.
    pub(super) fetch_excluded: Vec<FetchExcludedMatch>,
}

/// A preliminary hit list that NCBI's composition-based redo reaches in its stream and whose
/// subject the redo's fetch then excludes (`exclude_fetched`): the list leaves the query's hit
/// list, and this mark keeps its place, `position` kept lists of the query before it, its database
/// `ordinal` (for the subject-order stream of `-comp_based_stats 0 -use_sw_tback`, item X4-c0),
/// and what the redo reads of it there (its best e-value, the early termination test's). The
/// Smith-Waterman redo's status reads the marks, in the one-thread loop
/// (`redo_run::one_thread_redo`, `sw_c0::sw_c0_one_thread`) and in the replay of the parallel
/// redo's windows (`x_redo_par.rs`, `XSwBatch`, and `sw_c0::sw_c0_windows`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(in crate::algorithm::blastp) struct FetchExcludedMatch {
    pub(in crate::algorithm::blastp) query: usize,
    pub(in crate::algorithm::blastp) position: usize,
    pub(in crate::algorithm::blastp) ordinal: u32,
    pub(in crate::algorithm::blastp) best_evalue: f64,
}

/// What `exclude_fetched` keeps of the subjects whose header holds a UTF8String where a
/// VisibleString is expected (`reads`) or cannot be read (`unreadable`, whose lists stay:
/// `shared::FetchedReads::unreadable`): each with its query and its place in the order in which
/// the redo takes its query's lists (`XRedoKey`), and, for each query with one, the ordinal ids
/// of its kept lists in that order (the redo's positions of its heap's records, `note_fetched`).
#[derive(Debug, Default)]
struct XFetchedUtf8 {
    reads: Vec<XFetchedRead>,
    unreadable: Vec<XFetchedRead>,
    orders: Vec<(usize, Vec<u32>)>,
}

/// One subject of `XFetchedUtf8`: the query of its list, its key in the redo's order, and the
/// kept lists of its query that come before it there (`shared::redo_fetches`).
#[derive(Clone, Copy, Debug)]
struct XFetchedRead {
    query: usize,
    key: XRedoKey,
    kept: bool,
    before: usize,
}

/// What `compare_hsp_lists` (`Blast_HitListSortByEvalue`, the order in which the redo takes a
/// query's lists, cited at `BlastpHitList::sort_by_evalue`) reads of a list: lists without HSPs
/// last, then the best E-value (`s_EvalueComp`), the first HSP's score, larger first, and the
/// subject, larger first (the ordinal id: the ranks that the lists hold after `x_list` keep its
/// order).
#[derive(Clone, Copy, Debug, PartialEq)]
struct XRedoKey {
    has_hsps: bool,
    best_evalue: f64,
    score: i32,
    ordinal: u32,
}

impl XRedoKey {
    fn of<H: crate::algorithm::blastp::hsp::HitListHsp>(
        list: &crate::algorithm::blastp::hsp::BlastpHspList<H>,
    ) -> Self {
        XRedoKey {
            has_hsps: !list.hsps.is_empty(),
            best_evalue: list.best_evalue,
            score: list.hsps.first().map_or(0, |hsp| hsp.raw_score()),
            ordinal: list.oid,
        }
    }

    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other
            .has_hsps
            .cmp(&self.has_hsps)
            .then_with(|| crate::common::evalue_comp(self.best_evalue, other.best_evalue))
            .then_with(|| other.score.cmp(&self.score))
            .then_with(|| other.ordinal.cmp(&self.ordinal))
    }
}

impl XFetchedUtf8 {
    /// Keeps the subjects `found` of the list of `query` (whose kept lists are `kept`).
    #[cold]
    #[inline(never)]
    fn add<H: crate::algorithm::blastp::hsp::HitListHsp>(
        &mut self,
        query: usize,
        kept: &[crate::algorithm::blastp::hsp::BlastpHspList<H>],
        found: shared::FetchedReads<XRedoKey>,
    ) {
        let mut keys: Vec<XRedoKey> = kept.iter().map(XRedoKey::of).collect();
        keys.sort_unstable_by(XRedoKey::cmp);
        let place = |(read, key): (shared::FetchedUtf8, XRedoKey)| XFetchedRead {
            query,
            key,
            kept: read.kept,
            before: keys.partition_point(|other| other.cmp(&key).is_lt()),
        };
        self.reads.extend(found.utf8.into_iter().map(place));
        self.unreadable
            .extend(found.unreadable.into_iter().map(place));
        self.orders
            .push((query, keys.iter().map(|key| key.ordinal).collect()));
    }

    /// The first, in NCBI's order of the fetches, of the reads `reads` (`self.reads` or
    /// `self.unreadable`) that the ordinary traceback (`shared::FetchedUtf8::traceback_first`:
    /// every subject, in increasing ordinal) or, with `heaps` (as the redo left them), the
    /// composition-based redo makes (`shared::redo_fetches`: query by query in its lists' order
    /// when `!oid_order`, or by `(ordinal ASC, query DESC)` per batch when `oid_order`, item
    /// X4-c0), the batches of the queries (`batch_of`) one after the other: its query and ordinal
    /// id.
    #[cold]
    #[inline(never)]
    fn first(
        &self,
        reads: &[XFetchedRead],
        heaps: Option<&[BlastCompoHeap]>,
        batch_of: &dyn Fn(usize) -> std::ops::Range<usize>,
        ordinals: &[u32],
        oid_order: bool,
    ) -> Option<(usize, u32)> {
        let Some(heaps) = heaps else {
            // A batch's traceback, then the next batch's.
            return reads
                .iter()
                .min_by_key(|read| (batch_of(read.query).start, read.key.ordinal))
                .map(|read| (read.query, read.key.ordinal));
        };
        if oid_order {
            self.first_redone_oid(reads, heaps, batch_of, ordinals, &|_| true)
        } else {
            self.first_redone(reads, heaps, batch_of, ordinals, &|_| true)
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:678-686
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3575
    /// `first` of `reads` in the Smith-Waterman redo without composition-based statistics
    /// (`-comp_based_stats 0 -use_sw_tback`, item X4-c0), where each batch's stream runs in
    /// `(ordinal ASC, query DESC)` order across all queries of the batch.
    fn first_redone_oid(
        &self,
        reads: &[XFetchedRead],
        heaps: &[BlastCompoHeap],
        batch_of: &dyn Fn(usize) -> std::ops::Range<usize>,
        ordinals: &[u32],
        reached: &dyn Fn(&XFetchedRead) -> bool,
    ) -> Option<(usize, u32)> {
        reads
            .iter()
            .filter(|read| read.key.has_hsps && reached(read))
            .filter(|read| {
                let turn = (read.key.ordinal, std::cmp::Reverse(read.query));
                let redo_heaps: Vec<shared::RedoHeap> = batch_of(read.query)
                    .map(|query| {
                        let heap = &heaps[query];
                        let inserted_before = heap
                            .records()
                            .iter()
                            .filter(|record| record.best_evalue <= heap.ecutoff)
                            .filter(|record| {
                                let ord = ordinals[record.subject_index as usize];
                                (ord, std::cmp::Reverse(query)) < turn
                            })
                            .count();
                        shared::RedoHeap {
                            ecutoff: heap.ecutoff,
                            heap_threshold: heap.heap_threshold,
                            inserted_before,
                            ends_early: heap.x_ends_early,
                        }
                    })
                    .collect();
                shared::redo_fetches(read.key.best_evalue, &redo_heaps)
            })
            .min_by_key(|read| {
                (
                    batch_of(read.query).start,
                    read.key.ordinal,
                    std::cmp::Reverse(read.query),
                )
            })
            .map(|read| (read.query, read.key.ordinal))
    }

    /// `first` of `reads` in the composition-based redo with `heaps`, among the reads that
    /// `reached` keeps (the fetches before the failure of a batch's redo,
    /// `ListedSubjects::fetched_before_failure`).
    fn first_redone(
        &self,
        reads: &[XFetchedRead],
        heaps: &[BlastCompoHeap],
        batch_of: &dyn Fn(usize) -> std::ops::Range<usize>,
        ordinals: &[u32],
        reached: &dyn Fn(&XFetchedRead) -> bool,
    ) -> Option<(usize, u32)> {
        // The heap of `query` at the turn of a match after `before` of its lists (`order`), as
        // `shared::redo_fetches` reads it.
        let heap_at = |query: usize, before: Option<(&[u32], usize)>| {
            let heap = &heaps[query];
            let inserted = |record: &&crate::algorithm::blastp::hsp::BlastCompoHeapRecord| {
                before.is_none_or(|(order, before)| {
                    let ordinal = ordinals[record.subject_index as usize];
                    order[..before.min(order.len())].contains(&ordinal)
                })
            };
            shared::RedoHeap {
                ecutoff: heap.ecutoff,
                heap_threshold: heap.heap_threshold,
                inserted_before: heap
                    .records()
                    .iter()
                    .filter(|record| record.best_evalue <= heap.ecutoff)
                    .filter(inserted)
                    .count(),
                ends_early: heap.x_ends_early,
            }
        };
        reads
            .iter()
            .filter(|read| read.key.has_hsps && reached(read))
            .filter(|read| {
                let order = &self
                    .orders
                    .iter()
                    .find(|(of, _)| *of == read.query)
                    .expect("a query with a read has its order")
                    .1;
                // The heaps of the queries before the match's are as the redo left them, those
                // after it untouched (the redo takes the lists query by query).
                let redo_heaps: Vec<shared::RedoHeap> = batch_of(read.query)
                    .filter(|&query| query <= read.query)
                    .map(|query| {
                        heap_at(
                            query,
                            (query == read.query).then_some((order.as_slice(), read.before)),
                        )
                    })
                    .chain(
                        batch_of(read.query)
                            .filter(|&query| query > read.query)
                            .map(|query| shared::RedoHeap {
                                inserted_before: 0,
                                ..heap_at(query, None)
                            }),
                    )
                    .collect();
                shared::redo_fetches(read.key.best_evalue, &redo_heaps)
            })
            .min_by(|a, b| {
                a.query
                    .cmp(&b.query)
                    .then(a.before.cmp(&b.before))
                    .then(a.kept.cmp(&b.kept))
                    .then_with(|| a.key.cmp(&b.key))
            })
            .map(|read| (read.query, read.key.ordinal))
    }
}

/// The notes of the subjects that a call's fetches with `check_oid_exclusion` read (a seqid
/// list's, `ListedSubjects::note_fetched`) around its traceback: the PSSM's position-based redo
/// notes those of its own heaps (`pssm_redo`, `pssm_hooks::pssm_traceback`); after the traceback
/// (`after`) every subject of the ordinary traceback, or those that the composition-based redo's
/// early termination test leaves (its heaps as it left them). The replay of the parallel redo's
/// windows (`x_redo_par.rs` `XSwBatch`) reads `refused_before_failure` and `fetched_before_failure`
/// through the one-thread loop's errors (`redo_run::sw_batch_failed_after`,
/// `redo_run::sw_endless_after`).
pub(in crate::algorithm::blastp) struct FetchNotes<'a> {
    listed: Option<&'a ListedSubjects>,
    database: Option<&'a BlastpDatabase>,
    /// Whether the redo runs in batch OID order (`-comp_based_stats 0 -use_sw_tback`, item X4-c0;
    /// `ResolvedBlastpArgs::sw_redo_in_oid_order`, PSIBLAST's PSSM rounds included).
    sw_oid_order: bool,
    /// Whether the PSSM's position-based redo ran and noted its own.
    pssm_redone: std::cell::Cell<bool>,
    /// What the Smith-Waterman redo's errors name (`redo_run::SwErrorText`).
    sw_text: super::redo_run::SwErrorText,
}

impl<'a> FetchNotes<'a> {
    pub(super) fn new(
        listed: Option<&'a ListedSubjects>,
        database: Option<&'a BlastpDatabase>,
        sw_oid_order: bool,
        sw_text: super::redo_run::SwErrorText,
    ) -> Self {
        Self {
            listed,
            database,
            sw_oid_order,
            pssm_redone: std::cell::Cell::new(false),
            sw_text,
        }
    }

    /// What the Smith-Waterman redo's errors name: the search's application and whether it links
    /// HSPs (`redo_run::SwErrorText`).
    #[inline]
    pub(super) fn sw_text(&self) -> super::redo_run::SwErrorText {
        self.sw_text
    }

    /// The notes of a search with neither a seqid list nor a database: none to read.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(in crate::algorithm::blastp) fn none() -> FetchNotes<'static> {
        FetchNotes::new(None, None, false, super::redo_run::SwErrorText::BLASTP)
    }

    /// The PSSM's position-based redo (modes 1 to 3, and `-use_sw_tback`) ran, whose heaps `heaps`
    /// tell which subjects its fetches read, in the redo's order (OID order at
    /// `-comp_based_stats 0 -use_sw_tback`); LOSAT's refusal where one of them has a header that
    /// cannot be read (`ListedSubjects::note_fetched`).
    pub(super) fn pssm_redo(&self, heaps: &[BlastCompoHeap]) -> Result<()> {
        self.pssm_redone.set(true);
        if let (Some(listed), Some(database)) = (self.listed, self.database) {
            let all = |_: usize| 0..heaps.len();
            listed.note_fetched(database, Some(heaps), &all, self.sw_oid_order)?;
        }
        Ok(())
    }

    /// The error of a PSSM round (PSIBLAST and DELTABLAST, one query: `pssm_hooks::pssm_redo`)
    /// whose last redone match failed its Smith-Waterman redo, with `heaps` as the redo left them,
    /// the fetches before it taken in the redo's order (`sw_oid_order`).
    pub(super) fn pssm_batch_failed(&self, heaps: &[BlastCompoHeap]) -> anyhow::Error {
        self.pssm_batch_end(heaps, |utf8| {
            super::redo_run::sw_batch_failed(self.sw_text(), 0, &heaps[0], utf8)
        })
    }

    /// The refusal of a PSSM round whose Smith-Waterman redo, at status 0, left a list without
    /// HSPs in its heap under the `-evalue` `evalue` (`redo_run::sw_list_without_hsps`), in the
    /// order of `pssm_batch_failed`.
    pub(super) fn pssm_list_without_hsps(
        &self,
        heaps: &[BlastCompoHeap],
        evalue: f64,
    ) -> anyhow::Error {
        self.pssm_batch_end(heaps, |utf8| {
            super::redo_run::sw_list_without_hsps(self.sw_text(), 0, evalue, utf8)
        })
    }

    /// The error `error` at the end of a PSSM round's redo (one query), the fetches before it
    /// taken in the redo's order (`sw_oid_order`).
    fn pssm_batch_end(
        &self,
        heaps: &[BlastCompoHeap],
        error: impl FnOnce(Option<Utf8Read>) -> anyhow::Error,
    ) -> anyhow::Error {
        let batch = 0..heaps.len();
        if self.sw_oid_order {
            super::redo_run::sw_batch_end_after_oid(self, batch, heaps, error)
        } else {
            let last = heaps.len().saturating_sub(1);
            super::redo_run::sw_batch_end_after(self, batch, heaps, last, error)
        }
    }

    /// The refusal of a PSSM round's match whose Smith-Waterman redo NCBI never ends: the match
    /// after `position` lists of the query's list, of the subject `oid` (in a `-db` search its rank
    /// among the listed subjects, which `listed` maps to its OID; with `-subject` the OID itself),
    /// with `heaps` as the redo left them before it, the fetches before it taken in the redo's
    /// order (`sw_oid_order`).
    pub(super) fn pssm_endless(
        &self,
        heaps: &[BlastCompoHeap],
        position: usize,
        oid: u32,
    ) -> anyhow::Error {
        let batch = 0..heaps.len();
        if self.sw_oid_order {
            let ordinal = self
                .listed
                .map_or(oid, |listed| listed.ordinals[oid as usize]);
            super::redo_run::sw_endless_after_oid(self, batch, heaps, ordinal, 0)
        } else {
            super::redo_run::sw_endless_after(self, batch, heaps, 0, position)
        }
    }

    /// LOSAT's refusal where the composition-based redo of the batch `batch`, before its
    /// Smith-Waterman redo failed or did not end at the turn of the list after `before` of the
    /// kept lists of query `query` (as `fetched_before_failure`), with `heaps` as the redo left
    /// them, fetched a subject whose header cannot be read: NCBI's search ended there
    /// (`shared::FetchExcluded::refusal_at`).
    pub(super) fn refused_before_failure(
        &self,
        heaps: &[BlastCompoHeap],
        batch: std::ops::Range<usize>,
        query: usize,
        before: usize,
    ) -> Option<anyhow::Error> {
        let (listed, database) = (self.listed?, self.database?);
        if listed.fetched_utf8.unreadable.is_empty() {
            return None;
        }
        let batch_of = |_: usize| batch.clone();
        let reached = |read: &XFetchedRead| {
            batch.contains(&read.query)
                && (read.query < query || (read.query == query && read.before <= before))
        };
        let (query, ordinal) = listed.fetched_utf8.first_redone(
            &listed.fetched_utf8.unreadable,
            heaps,
            &batch_of,
            &listed.ordinals,
            &reached,
        )?;
        Some(fetch_refused(database, query, ordinal))
    }

    /// The first fetch of the composition-based redo of the batch `batch` that read a header with a
    /// UTF8String where a VisibleString is expected, before the batch's Smith-Waterman redo
    /// failed (`redo_run::sw_batch_failed`) or did not end (`redo_run::sw_endless`) at the turn of
    /// the list after `before` of the kept lists of query `query` (`usize::MAX`: after the batch's
    /// last list), with `heaps` as the redo left them: NCBI posted its warning before its error,
    /// its crash or its endless redo (`ErrorAfterBatchReports::utf8`).
    pub(in crate::algorithm::blastp) fn fetched_before_failure(
        &self,
        heaps: &[BlastCompoHeap],
        batch: std::ops::Range<usize>,
        query: usize,
        before: usize,
    ) -> Option<Utf8Read> {
        let (listed, database) = (self.listed?, self.database?);
        if listed.fetched_utf8.reads.is_empty() {
            return None;
        }
        let batch_of = |_: usize| batch.clone();
        let reached = |read: &XFetchedRead| {
            batch.contains(&read.query)
                && (read.query < query || (read.query == query && read.before <= before))
        };
        let (_, ordinal) = listed.fetched_utf8.first_redone(
            &listed.fetched_utf8.reads,
            heaps,
            &batch_of,
            &listed.ordinals,
            &reached,
        )?;
        let at = database.db.location_of(ordinal)?;
        Some(Utf8Read {
            query: batch.start,
            path: database.db.utf8_string_path_at(at)?,
        })
    }

    /// First read of `select(&listed.fetched_utf8)` reached in `(ordinal ASC, query DESC)` order
    /// inside `batch` up to `at` (`Some((ordinal, query))` for an endless redo, `None` at batch
    /// end).
    fn first_oid_before(
        &self,
        select: fn(&XFetchedUtf8) -> &[XFetchedRead],
        heaps: &[BlastCompoHeap],
        batch: &std::ops::Range<usize>,
        at: Option<(u32, usize)>,
    ) -> Option<(&BlastpDatabase, usize, u32)> {
        let (listed, database) = (self.listed?, self.database?);
        let reads = select(&listed.fetched_utf8);
        if reads.is_empty() {
            return None;
        }
        let batch_of = |_: usize| batch.clone();
        let reached = |read: &XFetchedRead| {
            batch.contains(&read.query)
                && at.is_none_or(|(ordinal, query)| {
                    (read.key.ordinal, std::cmp::Reverse(read.query))
                        <= (ordinal, std::cmp::Reverse(query))
                })
        };
        let (query, ordinal) = listed.fetched_utf8.first_redone_oid(
            reads,
            heaps,
            &batch_of,
            &listed.ordinals,
            &reached,
        )?;
        Some((database, query, ordinal))
    }

    /// `refused_before_failure` for `-comp_based_stats 0 -use_sw_tback` (item X4-c0).
    pub(super) fn refused_before_failure_oid(
        &self,
        heaps: &[BlastCompoHeap],
        batch: std::ops::Range<usize>,
        at: Option<(u32, usize)>,
    ) -> Option<anyhow::Error> {
        let (database, query, ordinal) =
            self.first_oid_before(|u| &u.unreadable, heaps, &batch, at)?;
        Some(fetch_refused(database, query, ordinal))
    }

    /// `fetched_before_failure` for `-comp_based_stats 0 -use_sw_tback` (item X4-c0).
    pub(super) fn fetched_before_failure_oid(
        &self,
        heaps: &[BlastCompoHeap],
        batch: std::ops::Range<usize>,
        at: Option<(u32, usize)>,
    ) -> Option<Utf8Read> {
        let (database, _, ordinal) = self.first_oid_before(|u| &u.reads, heaps, &batch, at)?;
        let at = database.db.location_of(ordinal)?;
        Some(Utf8Read {
            query: batch.start,
            path: database.db.utf8_string_path_at(at)?,
        })
    }

    /// After the traceback: `heaps`, the composition-based redo's, which made the hit lists where
    /// the ordinary traceback made none (`ordinary`), the batch of each query being in `batches`
    /// (`redo_run::kappa_query_batches`); LOSAT's refusal where a fetch read a header that
    /// cannot be read (`ListedSubjects::note_fetched`).
    pub(super) fn after<T>(
        &self,
        heaps: &[BlastCompoHeap],
        ordinary: &Option<T>,
        batches: &[std::ops::Range<usize>],
    ) -> Result<()> {
        let (Some(listed), Some(database)) = (self.listed, self.database) else {
            return Ok(());
        };
        let batch_of = |q_idx: usize| batches[q_idx].clone();
        if ordinary.is_none() {
            listed.note_fetched(database, Some(heaps), &batch_of, self.sw_oid_order)?;
        } else if !self.pssm_redone.get() {
            listed.note_fetched(database, None, &batch_of, false)?;
        }
        Ok(())
    }
}

/// LOSAT's refusal of a search whose redo or traceback fetches the sequence `ordinal`, whose
/// header cannot be read (`shared::FetchExcluded::refusal_at`), from the list of query `query`:
/// NCBI's search ends in that query's batch, after the reports of the batches before, so the
/// refusal fails that batch (`ErrorAfterBatchReports`, whose batches before are searched again and
/// reported), as `-use_sw_tback`'s failed batch does (drop-in survey DECISIONS 44, the Owner's
/// 2026-11-03 (b): no check before the search, extended to BLASTP, Owner-delegated; the form the
/// Owner chose for TBLASTX's X2c refusal, Q-X2c, 2026-11-16).
#[cold]
#[inline(never)]
fn fetch_refused(database: &BlastpDatabase, query: usize, ordinal: u32) -> anyhow::Error {
    ErrorAfterBatchReports::of_batch(
        query,
        shared::FetchExcluded::refusal_at(&database.db, ordinal, database.program),
    )
    .into()
}

/// The reads of a call's reported subjects' titles (`titles`), one batch after the other, and
/// their first read of a header with a UTF8String where a VisibleString is expected, the call's
/// (`utf8`, `shared::CallUtf8`).
pub(super) struct CallTitles<'a> {
    database: Option<&'a BlastpDatabase>,
    /// The call's query batches, each with its searched queries.
    batches: &'a [crate::blastinput::seq_range::RangedBatch],
    utf8: shared::CallUtf8,
}

impl<'a> CallTitles<'a> {
    pub(super) fn new(
        database: Option<&'a BlastpDatabase>,
        batches: &'a [crate::blastinput::seq_range::RangedBatch],
    ) -> Self {
        Self {
            database,
            batches,
            utf8: shared::CallUtf8::default(),
        }
    }

    /// The titles of the call's reported database subjects, the `listed` ones
    /// (`ListedSubjects::read_titles`, or with LOSAT_X_BPLISTEDLEAN `x_lean`,
    /// `x_read_titles_lean`), read one batch after the other: the first queries of the call's
    /// batches (`shared::HeaderReader::batch_starts`). Their `utf8` is NCBI's first read, in the
    /// Seq-aligns of the call's batches, of a header with a UTF8String where a VisibleString is
    /// expected, the call's (`utf8`): its warning comes before anything the batch writes after its
    /// search (`header_read`), and before an error of the batch's prefetch
    /// (`ErrorAfterBatchReports::after_reads`).
    pub(super) fn titles<'l>(
        &self,
        listed: Option<&'l ListedSubjects>,
        hit_lists: &[Option<BlastpHitList>],
        x_lean: bool,
    ) -> Result<Option<ListedTitles<'l>>>
    where
        'a: 'l,
    {
        let (Some(listed), Some(database)) = (listed, self.database) else {
            return Ok(None);
        };
        let starts: Vec<usize> = self
            .batches
            .iter()
            .map(|batch| batch.searched.start)
            .collect();
        let titles = if x_lean {
            listed.x_read_titles_lean(database, hit_lists, &starts)
        } else {
            listed.read_titles(database, hit_lists, &starts)
        }
        .map_err(|error| self.after_seq_aligns(error, listed, hit_lists))?;
        // LOSAT's refusal of a read of the call's first batch: the run reaches that batch (the calls
        // before passed their reports), so it comes now; a later batch's waits for the run's end
        // (`ListedTitles::title_refusal`).
        if titles.refused_batch() == starts.first().copied() {
            if let Some(refusal) = titles.take_title_refusal() {
                return Err(refusal);
            }
        }
        if let Some(read) = &titles.utf8 {
            let batch = self
                .batches
                .iter()
                .find(|batch| batch.searched.contains(&read.query))
                .map_or(read.query, |batch| batch.searched.start);
            self.utf8.note(batch, Some(read));
        }
        Ok(Some(titles))
    }

    /// `ErrorAfterBatchReports::after_seq_aligns` of `error` with the Seq-align reads of the batch
    /// whose read failed (`ListedSubjects::header_reads` of its final hit lists of `hit_lists`):
    /// the failed batch writes their posts before its error (`ErrorAfterBatchReports::title_posts`).
    #[cold]
    #[inline(never)]
    fn after_seq_aligns(
        &self,
        error: anyhow::Error,
        listed: &ListedSubjects,
        hit_lists: &[Option<BlastpHitList>],
    ) -> anyhow::Error {
        let Some(batch) = error
            .downcast_ref::<ErrorAfterBatchReports>()
            .and_then(|failure| failure.query)
            .and_then(|query| {
                self.batches
                    .iter()
                    .find(|batch| batch.searched.contains(&query))
            })
            .map(|batch| batch.searched.clone())
        else {
            return error;
        };
        ErrorAfterBatchReports::after_seq_aligns(
            error,
            listed.header_reads(hit_lists.get(batch).unwrap_or_default()),
        )
    }

    /// The call's first read of such a header in its batches' Seq-aligns (`titles`).
    pub(super) fn utf8(&self) -> Option<&Utf8Read> {
        self.utf8.read()
    }

    /// The reads' record of that read, which a call held between its search and its prefetch keeps
    /// (`SearchedCall`; `held_again` makes the reads again of it).
    pub(super) fn into_held(self) -> shared::CallUtf8 {
        self.utf8
    }

    /// The reads of a call whose titles were read before (`into_held`).
    pub(super) fn held_again(
        database: Option<&'a BlastpDatabase>,
        batches: &'a [crate::blastinput::seq_range::RangedBatch],
        utf8: shared::CallUtf8,
    ) -> Self {
        Self {
            database,
            batches,
            utf8,
        }
    }

    /// NCBI's warning of that read in the first query of the batch whose Seq-aligns read it, with
    /// the posts that follow the reader's messages of the batch (`query_warnings::query_posts`),
    /// where the run has not posted it (a load of the model of the loads may have,
    /// `shared::load_read_texts`: then for the BLAST archive alone, where its run makes the read
    /// and not that load, of `archive_prefetches`, `shared::CallUtf8::post`), with the post
    /// prefix `program`.
    pub(super) fn header_read(
        &self,
        program: &str,
        archive_prefetches: bool,
    ) -> Option<(usize, crate::report::diag_log::Posts)> {
        self.utf8.post(
            self.database.map(BlastpDatabase::seqdb),
            Some(program),
            usize::MAX,
            archive_prefetches,
        )
    }
}

impl ListedSubjects {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1381-1385
    // NCBI's redo fetches each sequence of the hit lists again from the database, in the
    // encoding of the search: the stored bytes.
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1620-1636
    // Here the stored letter matters: a stored O (26) is not the X (21) that the query
    // holds for its own O (blast_setup_cxx.cpp:894-898), so an O aligned to an O counts
    // against "near identical" and the subject is then SEG-filtered, where the same
    // records given as `-subject` (O read as X on both sides) are near identical. Shown
    // with the oracle (campaign dbsearch-20261012, `$BUILD_ROOT/dbsearch/db3/exp_o_near`;
    // fixture rows `db.o_stored.*`): NCBI `-db` gives 266 bits where `-subject` gives
    // 307. So the redo reads the stored bytes; its matrices score O as X
    // (`adjust_scores.rs`, composition_adjustment.c:681-703). The preliminary stage reads the
    // stored bytes too (`prepare_search_block`).
    /// The listed subjects of a search with every residue read, as the reports of a search
    /// that makes records read them after the redo (`x_list`, then `x_read_shown` with
    /// `XShownResidues::Listed`); the unit tests of the titles start here. The searches
    /// themselves read each match's subject from the database in the redo (`x_list`).
    #[cfg(test)]
    pub(super) fn read(
        database: &BlastpDatabase,
        hit_lists: &mut [Option<BlastpHitList>],
        x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
    ) -> Result<Self> {
        let mut listed = Self::x_list(database, hit_lists, x_compact_hit_lists, true)?;
        listed.x_read_shown(database, &[], XShownResidues::Listed, &[])?;
        Ok(listed)
    }

    /// The final hit lists of the call (subjects named by rank) without the subjects that
    /// NCBI makes no Seq-align of (`shared::SeqAligned`): right after the cut to the hit list
    /// size, before the reads of the reported subjects. `fetched`: whether the search fetched
    /// its subjects with `check_oid_exclusion` (`x_list`).
    pub(super) fn drop_unaligned(
        &self,
        database: &BlastpDatabase,
        hit_lists: &mut [Option<BlastpHitList>],
        fetched: bool,
    ) {
        // A gapped search fetched every subject of the redo or the traceback with
        // `check_oid_exclusion` (`exclude_fetched`); an ungapped one fetches no subject.
        let Some(mut aligned) = shared::SeqAligned::of(&database.db, fetched) else {
            return;
        };
        let ordinal = |list: &crate::algorithm::blastp::hsp::BlastpHspList| {
            Some(self.ordinals[list.oid as usize])
        };
        for hit_list in hit_lists.iter_mut().flatten() {
            hit_list.hsplist_array.truncate(hit_list.hsplist_count);
        }
        // Each subject once, at its first hit.
        let mut named = vec![false; self.ordinals.len()];
        aligned.read_in_file_order(
            hit_lists
                .iter()
                .flatten()
                .map(|hit_list| hit_list.hsplist_array.as_slice()),
            |list: &BlastpHspList| {
                let first = !std::mem::replace(&mut named[list.oid as usize], true);
                first.then(|| self.ordinals[list.oid as usize])
            },
        );
        drop(named);
        let mut first = None;
        for (query, hit_list) in hit_lists.iter_mut().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            aligned.retain(&mut hit_list.hsplist_array, ordinal);
            hit_list.hsplist_count = hit_list.hsplist_array.len();
            if first.is_none() {
                first = aligned.first_utf8().map(|at| (query, at));
            }
        }
        self.earlier_utf8
            .lock()
            .expect("the UTF8String reads are not poisoned")
            .aligned = first;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3575 (cited at
    // `exclude_fetched`) and blast_traceback.c:1567-1577
    /// Notes the call's first fetch with `check_oid_exclusion` that read a header with a
    /// UTF8String where a VisibleString is expected (`XFetchedUtf8::first`): of the ordinary
    /// traceback, or with `heaps` of the composition-based redo (its heaps as it left them, by
    /// query), the batch of each query being `batch_of` (`redo_run::kappa_query_batches`). NCBI
    /// posts its warning there, before the reads of the batch's Seq-aligns (`read_titles`).
    /// Where these fetches read a header that cannot be read (`XFetchedUtf8::unreadable`), NCBI's
    /// search ends there: LOSAT's refusal (`shared::FetchExcluded::refusal_at`), as the failure of
    /// the batch of the query whose list it is (`fetch_refused`).
    pub(super) fn note_fetched(
        &self,
        database: &BlastpDatabase,
        heaps: Option<&[BlastCompoHeap]>,
        batch_of: &dyn Fn(usize) -> std::ops::Range<usize>,
        oid_order: bool,
    ) -> Result<()> {
        if !self.fetched_utf8.unreadable.is_empty() {
            if let Some((query, ordinal)) = self.fetched_utf8.first(
                &self.fetched_utf8.unreadable,
                heaps,
                batch_of,
                &self.ordinals,
                oid_order,
            ) {
                return Err(fetch_refused(database, query, ordinal));
            }
        }
        if self.fetched_utf8.reads.is_empty() {
            return Ok(());
        }
        if let Some((query, ordinal)) = self.fetched_utf8.first(
            &self.fetched_utf8.reads,
            heaps,
            batch_of,
            &self.ordinals,
            oid_order,
        ) {
            self.earlier_utf8
                .lock()
                .expect("the UTF8String reads are not poisoned")
                .fetched = database.db.location_of(ordinal).map(|at| (query, at));
        }
        Ok(())
    }

    /// The reads of the headers of the subjects of the hit lists `lists` (of one batch): the
    /// ordinal id of each subject of each list, query by query in the order of each list, as
    /// `read_titles` reads them. After it the subjects without a Seq-align leave the lists:
    /// `ListedTitles::seq_align_reads`.
    pub(super) fn header_reads<'h>(
        &'h self,
        lists: &'h [Option<BlastpHitList>],
    ) -> impl Iterator<Item = u32> + Clone + 'h {
        lists.iter().flatten().flat_map(|hit_list| {
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            hit_list.hsplist_array[..count]
                .iter()
                .map(|hsp_list| self.ordinals[hsp_list.oid as usize])
        })
    }

    /// The reader of the reported sequences' headers of the call (`read_titles`), whose batches
    /// start at the queries `batch_starts`, with the call's reads before them that took a
    /// UTF8String for a VisibleString (`note_fetched`, `drop_unaligned`).
    fn header_reader<'a>(
        &self,
        database: &'a BlastpDatabase,
        batch_starts: &[usize],
    ) -> shared::HeaderReader<'a> {
        let headers = shared::HeaderReader::new(&database.db, database.taxdb.unrecorded_calls());
        headers.batch_starts(batch_starts.to_vec());
        headers.note_earlier(
            *self
                .earlier_utf8
                .lock()
                .expect("the UTF8String reads are not poisoned"),
        );
        headers
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:264-275
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1569-1582
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2302-2310
    // NCBI first reads a header file (and opens it, c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:127-133) when the
    // traceback's results become Seq-aligns: after the batch's traceback, for the final
    // hit lists only, query by query and in the order of each hit list. A header file
    // that is missing or cannot be read fails the batch there (`BLAST Database error`,
    // exit status 2, blast_app_util.hpp:185-203, outside the search stage's handler of
    // local_blast.cpp:240-251), after the outfmt 0 prolog and the reports of the batches
    // before; a batch without hits reads no header. Shown with the oracle (campaign
    // dbsearch-20261012, `scripts/db3_nophr_probe.py`; comparison cases `cli.path.no_phr*`).
    //
    // NCBI reference for the titles:
    // c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:970-1017 (`s_GetBioseqTitle`: the
    // title of the first definition line, the others appended as ` >id title`).
    /// Reads the definition lines of the subjects of the final hit lists (`hit_lists`,
    /// after the redo and before anything is dropped from them), in NCBI's order. A reader
    /// error of NCBI's own is an `ErrorAfterBatchReports` that names the query whose hit list
    /// reached it; LOSAT's refusal of a read ends the reads and is held with its batch
    /// (`ParsedSubjects::hold`, `ListedTitles::title_refusal`).
    pub(super) fn read_titles<'a>(
        &'a self,
        database: &'a BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        batch_starts: &[usize],
    ) -> Result<ListedTitles<'a>> {
        let mut titles: Vec<Option<ReadTitle>> = vec![None; self.ordinals.len()];
        let mut parsed = ParsedSubjects::default();
        let mut reads = TitleWalk::new(&database.db, batch_starts, self.ordinals.len());
        let headers = self.header_reader(database, batch_starts);
        'reads: for (query, hit_list) in hit_lists.iter().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            reads.query(query);
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for hsp_list in &hit_list.hsplist_array[..count] {
                let rank = hsp_list.oid as usize;
                if !reads.first_read(&self.ordinals, hsp_list) {
                    continue;
                }
                match parsed.read(database, &headers, rank, query, &self.ordinals) {
                    Ok(stored) => titles[rank] = Some(stored),
                    Err(error) => {
                        parsed.hold(error, headers.batch_start(query))?;
                        break 'reads;
                    }
                }
            }
        }
        let mut records = Vec::with_capacity(self.ordinals.len());
        let mut replaced_title_bytes = Vec::with_capacity(self.ordinals.len());
        let mut sources = Vec::new();
        for (rank, ((&ordinal, encoded), title)) in self
            .ordinals
            .iter()
            .zip(self.encoded.iter())
            .zip(titles)
            .enumerate()
        {
            let letters: Vec<u8> = encoded.aa_seq[1..=encoded.aa_len]
                .iter()
                .map(|&residue| ncbistdaa_to_ascii(residue) as u8)
                .collect();
            // A subject that is in no final hit list keeps an empty title: no report
            // shows it.
            let stored = title.unwrap_or_else(ReadTitle::unread);
            replaced_title_bytes.push(stored.replaced_bytes);
            shared::keep_source(&mut sources, rank, self.ordinals.len(), stored.source);
            records.push(FastaRecord::new(
                // A taxid list's ordinal ids are its included OIDs in order; NCBI prints the
                // OID (line DI-8).
                database.db.oid(ordinal).fasta_id(),
                &stored.title,
                &letters,
            ));
        }
        Ok(ListedTitles {
            listed: self,
            oids: database.oid_map(),
            shown: ListedShown::Records(records),
            replaced_title_bytes,
            sources,
            parsed: parsed.by_rank,
            title_refusal: parsed.refused,
            program: database.program,
            own: database.own_records,
            utf8: headers.first_utf8(),
            seen: Default::default(),
            seen_first: 0,
            ordinal_taxonomy: Vec::new(),
            prefetch_warning: shared::PrefetchWarning::Own,
            seq_aligns: reads.seq_aligns(),
        })
    }
}

/// What a call's titles know of its batches' Seq-aligns, for `ListedTitles::title_posts`.
#[derive(Clone, Default)]
struct BatchSeqAligns {
    /// The distinct subjects (ordinal ids) with a Seq-align of each batch with a hit, from the last
    /// one whose prefetch leaves nothing of those before it in the model of NCBI's cache of
    /// released blobs (`SeqDb::prefetch_fills_blobs`); the readers of the titles find them
    /// (`TitleWalk`).
    subjects: Vec<Vec<u32>>,
    /// The reads of the subjects without one, in the call's order, from the step that drops them
    /// (`ListedTitles::seqalign_order`).
    unaligned: Vec<UnalignedRead>,
}

/// A subject of a final hit list whose HSPs all have score 0: NCBI reads its id and makes no
/// Seq-align of it (`core::blast_hits::has_seqalign`), and it leaves the list
/// (`hit_list_to_seqalign_order`).
#[derive(Clone)]
struct UnalignedRead {
    query: usize,
    /// Its place in the query's list before any left it.
    place: usize,
    ordinal: u32,
}

/// The reads of `ListedSubjects::read_titles` by the call's batches: whether each is the call's
/// first of its subject, and the subjects of the batches' Seq-aligns.
struct TitleWalk<'a> {
    db: &'a crate::seqdb::SeqDb,
    /// The first queries of the batches not begun yet, ascending.
    starts: &'a [usize],
    /// By rank, the number of batches begun at its last read with a Seq-align (`READ`: read without
    /// one alone; 0: not read yet).
    last: Vec<u32>,
    begun: u32,
    /// `BatchSeqAligns::subjects`.
    subjects: Vec<Vec<u32>>,
}

impl<'a> TitleWalk<'a> {
    const READ: u32 = u32::MAX;

    fn seq_aligns(self) -> BatchSeqAligns {
        BatchSeqAligns {
            subjects: self.subjects,
            unaligned: Vec::new(),
        }
    }

    fn new(db: &'a crate::seqdb::SeqDb, starts: &'a [usize], ranks: usize) -> Self {
        Self {
            db,
            starts,
            last: vec![0; ranks],
            begun: 0,
            subjects: Vec::new(),
        }
    }

    /// The reads that follow are those of the query `query`, in the call's order.
    fn query(&mut self, query: usize) {
        let batches = &mut self.subjects;
        if !batches.is_empty() && self.starts.first().is_none_or(|&next| query < next) {
            return;
        }
        let begun = self.starts.partition_point(|&start| start <= query);
        self.starts = &self.starts[begun..];
        self.begun += 1;
        // The model of a batch that fills NCBI's cache needs none of the batches before it.
        if batches
            .last()
            .is_some_and(|batch| self.db.prefetch_fills_blobs(batch.len()))
        {
            batches.drain(..batches.len() - 1);
        }
        batches.push(Vec::new());
    }

    /// Whether this read of the subject of `hsp_list` (its rank in `ordinals`) is its first in the
    /// call. Nearly every read is of a subject that the batch has a Seq-align of already, which
    /// asks nothing of the list.
    #[inline]
    fn first_read(&mut self, ordinals: &[u32], hsp_list: &BlastpHspList) -> bool {
        let rank = hsp_list.oid as usize;
        let last = self.last[rank];
        if last == self.begun {
            return false;
        }
        if hsp_list.hsps.iter().any(|hsp| has_seqalign(hsp.raw_score)) {
            self.last[rank] = self.begun;
            if let Some(batch) = self.subjects.last_mut() {
                batch.push(ordinals[rank]);
            }
        } else {
            self.last[rank] = Self::READ;
        }
        last == 0
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3560-3575
// `s_MatchingSequenceInitialize` fetches with `check_oid_exclusion` (blast_kappa.c:1378), as
// the ordinary traceback does (blast_traceback.c:1567-1577): a subject that the negative seqid
// list keeps without a line (`shared::FetchExcluded`) leaves the redo or the traceback before
// it is aligned, after the early termination test of its match (which reads only the heaps,
// where it never enters), so it takes no place in the final hit lists. LOSAT removes it from
// the preliminary hit lists before they are listed (after the trim of `ADAPTIVE_CBS` and the
// sort into the redo's order).
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3540
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:306-314
// The redo's loop reaches such a list in its stream: when the early termination test holds it
// frees the list and goes on, and otherwise the excluded fetch sets the status back to 0
// (blast_kappa.c:3560-3575). With `-use_sw_tback` the status of the batch is the last reached
// match's (`redo_run::one_thread_redo`), so the list's place counts: each list that the fetch
// excludes (`shared::FetchMarks`) is removed and leaves a mark (`FetchExcludedMatch`) with its
// place in its query's list, in the order the redo reads them (the lists are sorted before they
// are listed). Shown on ws with NCBI 2.17.0 (rows
// `db.x4excl.*`: an excluded match after a failed Smith-Waterman redo ends the batch with
// status 0).
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1526-1576
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1705-1777
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1582-1586
// BLASTP's `-ungapped` search fetches no subject (`perform_traceback` is the gapped mode), so
// such a subject stays in its hit list through the traceback's cut to the hit list size, where
// it takes a place, its pipes (`-culling_limit`, `-best_hit_*`: its HSPs cull those of other
// subjects) and the prune, and leaves at its Seq-align, as BLASTX's does
// (`blastx::database::ReportedSubjects::drop_unaligned`); here `ListedSubjects::x_list` without
// `fetched` and `ListedSubjects::drop_unaligned`. psiblast is always gapped.
/// The preliminary hit lists of a call (subjects named by ordinal id, each list in the redo's
/// order) without the subjects that NCBI's fetches of the redo or the traceback exclude, in
/// their order, and the marks of the removed lists, by query and place.
/// The subjects whose header holds a UTF8String where a VisibleString is expected or cannot be
/// read come with them (`XFetchedUtf8`): NCBI's fetches read them, and the lists of the latter
/// stay; the call refuses the search where a fetch reaches one (`ListedSubjects::note_fetched`).
fn exclude_fetched(
    database: &BlastpDatabase,
    hit_lists: &mut [Option<BlastpHitList>],
    x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
) -> (Vec<FetchExcludedMatch>, XFetchedUtf8) {
    let mut fetched = XFetchedUtf8::default();
    // Without a negative seqid list the fetches exclude nothing: no list is read here.
    let Some(excluded) = shared::FetchExcluded::of(&database.db) else {
        return (Vec::new(), fetched);
    };
    // `leave_fetched` reads the subjects query by query in the redo's order: their headers are
    // read in the files' order first (`shared::FetchExcluded::read_in_file_order`).
    fn listed<H>(hit_list: &BlastpHitList<H>) -> impl Iterator<Item = u32> + '_ {
        hit_list.hsplist_array[..hit_list.hsplist_count]
            .iter()
            .map(|list| list.oid)
    }
    excluded.read_in_file_order(
        hit_lists
            .iter()
            .flatten()
            .flat_map(listed)
            .chain(x_compact_hit_lists.iter().flatten().flat_map(listed)),
    );
    let excluded = Some(&excluded);
    let mut marks = Vec::new();
    for (query, hit_list) in hit_lists.iter_mut().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        // The redo reads a query's compact list where it has one (`x_expand_hit_list`).
        let read = x_compact_hit_lists
            .get(query)
            .is_none_or(|compact| compact.is_none());
        leave_fetched(
            excluded,
            query,
            hit_list,
            read.then_some(&mut marks),
            &mut fetched,
        );
    }
    for (query, hit_list) in x_compact_hit_lists.iter_mut().enumerate() {
        if let Some(hit_list) = hit_list {
            leave_fetched(excluded, query, hit_list, Some(&mut marks), &mut fetched);
        }
    }
    // By query; the marks of a query are in place order already (a stable sort).
    marks.sort_by_key(|mark| mark.query);
    (marks, fetched)
}

/// `hit_list` (query `query`'s) without the lists whose subject the fetch excludes
/// (`shared::FetchMarks`), in their order, each removed list leaving its mark in `marks` (where
/// the redo reads this list) with the number of kept lists before it; nothing changes where
/// none is excluded. The lists whose header holds a UTF8String where a VisibleString is expected
/// or cannot be read go to `fetched` (read in the same pass, `shared::FetchExcluded::marks_noting`;
/// the latter stay in `hit_list`).
///
/// No NCBI counterpart: NCBI keeps these lists in the redo's stream, and its fetch excludes each
/// subject when the redo reaches it (the reference lines are at `exclude_fetched`).
fn leave_fetched<H: crate::algorithm::blastp::hsp::HitListHsp>(
    excluded: Option<&shared::FetchExcluded<'_>>,
    query: usize,
    hit_list: &mut BlastpHitList<H>,
    mut marks: Option<&mut Vec<FetchExcludedMatch>>,
    fetched: &mut XFetchedUtf8,
) {
    let lists = &hit_list.hsplist_array[..hit_list.hsplist_count];
    let (fetch, found) =
        shared::FetchMarks::of_noting(excluded, lists, |list| Some(list.oid), XRedoKey::of);
    let mut kept = 0;
    let mut removed = false;
    for (index, list) in lists.iter().enumerate() {
        if !fetch.excluded(index) {
            kept += 1;
            continue;
        }
        removed = true;
        if let Some(marks) = marks.as_deref_mut() {
            marks.push(FetchExcludedMatch {
                query,
                position: kept,
                ordinal: list.oid,
                best_evalue: list.best_evalue,
            });
        }
    }
    if removed {
        hit_list.hsplist_array.truncate(hit_list.hsplist_count);
        let mut index = 0;
        hit_list.hsplist_array.retain(|_| {
            index += 1;
            !fetch.excluded(index - 1)
        });
        hit_list.hsplist_count = hit_list.hsplist_array.len();
    }
    if !found.utf8.is_empty() || !found.unreadable.is_empty() {
        fetched.add(
            query,
            &hit_list.hsplist_array[..hit_list.hsplist_count],
            found,
        );
    }
}

/// The ordinal ids of the subjects of `hit_lists` and `x_compact_hit_lists`, ascending, each once.
fn listed_ordinals(
    hit_lists: &[Option<BlastpHitList>],
    x_compact_hit_lists: &[Option<BlastpHitList<XPrelimHsp>>],
) -> Vec<u32> {
    let mut ordinals: Vec<u32> = hit_lists
        .iter()
        .flatten()
        .flat_map(|hit_list| hit_list.hsplist_array.iter().map(|hsp_list| hsp_list.oid))
        .chain(
            x_compact_hit_lists
                .iter()
                .flatten()
                .flat_map(|hit_list| hit_list.hsplist_array.iter().map(|hsp_list| hsp_list.oid)),
        )
        .collect();
    ordinals.sort_unstable();
    ordinals.dedup();
    ordinals
}

/// Renames the subjects of `hit_lists` and `x_compact_hit_lists` to their ranks among `ordinals`.
fn rename_to_ranks(
    ordinals: &[u32],
    hit_lists: &mut [Option<BlastpHitList>],
    x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
) {
    let rank = |ordinal: u32| -> u32 {
        ordinals
            .binary_search(&ordinal)
            .expect("every subject of the hit lists was listed") as u32
    };
    for hit_list in hit_lists.iter_mut().flatten() {
        for hsp_list in &mut hit_list.hsplist_array {
            hsp_list.oid = rank(hsp_list.oid);
            for hsp in &mut hsp_list.hsps {
                hsp.s_idx = rank(hsp.s_idx);
            }
        }
    }
    for hit_list in x_compact_hit_lists.iter_mut().flatten() {
        for hsp_list in &mut hit_list.hsplist_array {
            hsp_list.oid = rank(hsp_list.oid);
            for hsp in &mut hsp_list.hsps {
                hsp.hsp.s_idx = rank(hsp.hsp.s_idx);
            }
        }
    }
}

/// The records of holders and domain sequences that the reports write in place of subjects' own
/// (`ListedTitles::check_parsed_reports`), by rank (ascending).
#[derive(Clone, Debug, Default)]
pub(super) struct ShownRecords {
    /// The records that every query batch's reports write (every record of a call whose reports
    /// are of one query batch), which `show_holders` puts in the subjects' places.
    pub(super) call: Vec<(usize, crate::report::shown_bioseq::ShownBioseq)>,
    /// The records that the reports of some query batches only write, with the scopes of those
    /// batches (`HitLoads::scope_of`, ascending): the other batches write another record of the
    /// subject, as NCBI's formatter empties its scope after each batch (line DBID hlb). The
    /// pairwise and query-anchored writers read them by the pair of a query of those batches and
    /// the subject (`report_prep::HeldLetters::recounted`); LOSAT refuses them where a format
    /// that reads a subject's record by rank is written (`report_prep::refuse_scoped_records`).
    pub(super) scoped: Vec<(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)>,
}

/// The record that a subject's checks made in a scope (`ScopeLoads::scope`; `None`: the call's
/// record) in place of the subject's own (`None`: its own).
pub(super) type ScopeRecord = (
    Option<u32>,
    Option<crate::report::shown_bioseq::ShownBioseq>,
);

impl ShownRecords {
    /// Keeps the records `first` and `others` (left empty) that the checks of the subject of
    /// rank `rank` made in the scopes that read it: the one record that every scope writes in
    /// `call` (none where that is the subject's own), else each record with the scopes that
    /// write it in `scoped`. Returns the places in `scoped` of the records kept there.
    pub(super) fn keep(
        &mut self,
        rank: usize,
        first: Option<ScopeRecord>,
        others: &mut Vec<ScopeRecord>,
    ) -> std::ops::Range<usize> {
        let start = self.scoped.len();
        let Some((scope, record)) = first else {
            return start..start;
        };
        if others.iter().all(|(_, other)| *other == record) {
            others.clear();
            self.call.extend(record.map(|bioseq| (rank, bioseq)));
            return start..start;
        }
        for (scope, record) in std::iter::once((scope, record)).chain(others.drain(..)) {
            let Some(bioseq) = record else {
                continue;
            };
            match self.scoped[start..]
                .iter_mut()
                .find(|(_, _, kept)| *kept == bioseq)
            {
                Some((_, scopes, _)) => scopes.extend(scope),
                None => self
                    .scoped
                    .push((rank, scope.into_iter().collect(), bioseq)),
            }
        }
        start..self.scoped.len()
    }
}

/// The stored titles and letters of the listed subjects as the reports read them, by rank
/// (`ListedSubjects::read_titles`).
pub(super) struct ListedTitles<'a> {
    listed: &'a ListedSubjects,
    /// The OIDs of the database (`SeqDb::oid_map`), by which LOSAT's refusals name the subjects.
    oids: crate::seqdb::OidMap<'a>,
    /// The titles (and letters) as the reports read them, by rank.
    pub(super) shown: ListedShown,
    /// Whether the stored title of a subject holds a byte outside ' ' ..= '~' (read as
    /// '#'), by rank (`check_reported_titles`).
    replaced_title_bytes: Vec<bool>,
    /// The sources from which NCBI makes the empty stored titles of the subjects without parsed
    /// Seq-ids, by rank (`shared::StoredTitle::source`; empty when none has one).
    pub(super) sources: Vec<crate::report::defline::SourceTaxname>,
    /// The subjects with parsed Seq-ids, by rank (empty when no reported subject has them;
    /// their entry of `shown` is the title of their first definition line).
    pub(super) parsed: Vec<Option<Arc<ParsedSubject>>>,
    /// LOSAT's refusal of a read above, which ended the reads (`ParsedSubjects::hold`):
    /// raised where NCBI's run reaches its batch (`report_prep::prefetch_reported_subjects`);
    /// otherwise the run ends before that batch, whose reads and later ones no report makes
    /// (`read_taxids`). Boxed (`HeldTitleRefusal`): one pointer where no read was refused.
    title_refusal: Option<Box<HeldTitleRefusal>>,
    /// The program that LOSAT's refusals name (`BlastpDatabase::program`).
    program: &'static str,
    /// Whether the reports show every subject as its own sequence (`BlastpDatabase::own_records`):
    /// no query is found for one, no load gives another, and the doors below that look for either
    /// (`note_generated_ids`, `refuse_generated_ids`, `refuse_display_ids`,
    /// `hit_loads`, `check_joined_hits`) are closed.
    own: bool,
    /// The first read of the reads above, in NCBI's order, of a record that holds a UTF8String
    /// where a VisibleString is expected (`shared::HeaderReader::first_utf8`): NCBI posts its
    /// warning there, once per process (`shared::Utf8Read::post`).
    pub(super) utf8: Option<shared::Utf8Read>,
    /// The query Bioseqs that NCBI's scope finds for the reported subjects
    /// (`report::query_bioseq`, filled by `refuse_ids_of_queries`), by the run's searched query
    /// and the ordinal id.
    seen: crate::report::query_bioseq::FoundShown,
    /// The run's searched query of the call's first query (`refuse_ids_of_queries`).
    seen_first: usize,
    /// deltablast's `-show_domain_hits`: the taxonomies of the domain sequences without parsed
    /// Seq-ids shown in the places of subjects without them (`show_ordinals`), by rank
    /// (ascending; `tabular_taxonomy`).
    ordinal_taxonomy: Vec<(usize, crate::report::tabular::TabularTaxonomy)>,
    /// Which call writes the warning of its batch's failed prefetch (`shared::PrefetchWarning`:
    /// deltablast's round-1 calls of a batch of several queries, `HeldTitles::share_prefetch`).
    prefetch_warning: shared::PrefetchWarning,
    /// The call's batches' subjects with a Seq-align, and the reads of those without one.
    seq_aligns: BatchSeqAligns,
}

/// What NCBI's Seq-aligns of one query's traceback hit list read of the subjects' titles, for an
/// app that cuts the list to `-max_target_seqs` after them (psiblast, deltablast, rpsblast;
/// `ListedTitles::traceback_titles`).
pub(super) struct TracebackTitles {
    /// The rank of the first subject whose stored title holds a byte outside ' ' ..= '~'.
    pub(super) replaced: Option<usize>,
    /// The ordinals of the header reads (`ListedTitles::seq_align_reads`).
    reads: Vec<u32>,
    /// Those of the subjects with a Seq-align.
    aligned: Vec<u32>,
}

/// `ListedTitles` without its borrows of the listed subjects and of the database's OIDs
/// (`ListedTitles::held`), which a call holds between its search and its reports
/// (`SearchedCall`): `listed` borrows them again.
pub(super) struct HeldTitles {
    shown: ListedShown,
    replaced_title_bytes: Vec<bool>,
    sources: Vec<crate::report::defline::SourceTaxname>,
    parsed: Vec<Option<Arc<ParsedSubject>>>,
    title_refusal: Option<Box<HeldTitleRefusal>>,
    program: &'static str,
    own: bool,
    utf8: Option<shared::Utf8Read>,
    seen: crate::report::query_bioseq::FoundShown,
    seen_first: usize,
    ordinal_taxonomy: Vec<(usize, crate::report::tabular::TabularTaxonomy)>,
    prefetch_warning: shared::PrefetchWarning,
    seq_aligns: BatchSeqAligns,
}

impl ListedTitles<'_> {
    /// The first query of the batch whose read LOSAT refused (`title_refusal`), where one did.
    pub(super) fn refused_batch(&self) -> Option<usize> {
        self.title_refusal.as_ref().map(|held| held.batch)
    }

    /// LOSAT's refusal of a read of the batch `refused_batch`, where the run reaches it: taken once.
    pub(super) fn take_title_refusal(&self) -> Option<anyhow::Error> {
        self.title_refusal
            .as_deref()
            .and_then(HeldTitleRefusal::take)
    }

    /// The titles without their borrows (`HeldTitles`).
    pub(super) fn held(self) -> HeldTitles {
        HeldTitles {
            shown: self.shown,
            replaced_title_bytes: self.replaced_title_bytes,
            sources: self.sources,
            parsed: self.parsed,
            title_refusal: self.title_refusal,
            program: self.program,
            own: self.own,
            utf8: self.utf8,
            seen: self.seen,
            seen_first: self.seen_first,
            ordinal_taxonomy: self.ordinal_taxonomy,
            prefetch_warning: self.prefetch_warning,
            seq_aligns: self.seq_aligns,
        }
    }
}

impl HeldTitles {
    /// The call's part in its batch's one prefetch (`shared::PrefetchWarning`), which decides
    /// whether it writes the warning of the batch's failed prefetch.
    pub(super) fn share_prefetch(&mut self, warning: shared::PrefetchWarning) {
        self.prefetch_warning = warning;
    }

    /// The reported subjects with parsed Seq-ids by rank.
    pub(super) fn parsed(&self) -> &[Option<Arc<ParsedSubject>>] {
        &self.parsed
    }

    /// These titles with the subjects' places `parsed` (`ListedTitles::parsed`) of another record
    /// set of the call (`blast_engine::SetWrites`, line RG item X7-2h, lead answer L14): the
    /// titles that the formats of that set's throw answers read.
    pub(super) fn with_parsed(&self, parsed: Vec<Option<Arc<ParsedSubject>>>) -> Self {
        Self {
            shown: self.shown.clone(),
            replaced_title_bytes: self.replaced_title_bytes.clone(),
            sources: self.sources.clone(),
            parsed,
            // Made after the call's prefetch, which raised or dropped the refusal: its batch
            // alone, where the reads end (`ListedTitles::read_taxids`).
            title_refusal: self
                .title_refusal
                .as_ref()
                .map(|held| Box::new(HeldTitleRefusal::raised_or_dropped(held.batch))),
            program: self.program,
            own: self.own,
            utf8: self.utf8.clone(),
            seen: self.seen.clone(),
            seen_first: self.seen_first,
            ordinal_taxonomy: self.ordinal_taxonomy.clone(),
            prefetch_warning: self.prefetch_warning,
            seq_aligns: self.seq_aligns.clone(),
        }
    }

    /// The titles of the subjects `listed` of `database`, which they were read of.
    pub(super) fn listed<'a>(
        self,
        listed: &'a ListedSubjects,
        database: &'a BlastpDatabase,
    ) -> ListedTitles<'a> {
        ListedTitles {
            listed,
            oids: database.oid_map(),
            shown: self.shown,
            replaced_title_bytes: self.replaced_title_bytes,
            sources: self.sources,
            parsed: self.parsed,
            title_refusal: self.title_refusal,
            program: self.program,
            own: self.own,
            utf8: self.utf8,
            seen: self.seen,
            seen_first: self.seen_first,
            ordinal_taxonomy: self.ordinal_taxonomy,
            prefetch_warning: self.prefetch_warning,
            seq_aligns: self.seq_aligns,
        }
    }
}

/// LOSAT's refusal of a read of a call's reported subjects' titles (`ParsedSubjects::hold`),
/// held with the first query of the batch whose Seq-aligns make the read (`batch`, in the call's
/// numbering): raised once, where NCBI's run reaches that batch
/// (`report_prep::prefetch_reported_subjects`); a run that ends before it never makes the read.
/// Held boxed (`ListedTitles::title_refusal`): its `Mutex` leaves an `Option` of it no niche, so
/// inline it took 32 bytes of every call's titles, also where no read was refused (each
/// `SearchedCall` that deltablast's round 1 holds on the heap, `psi_round::search_delta_batch`;
/// line RG-XT item X7-2h-U12, DHAT of row dl2); boxed, one pointer (8 bytes).
pub(super) struct HeldTitleRefusal {
    batch: usize,
    refusal: std::sync::Mutex<Option<anyhow::Error>>,
}

impl HeldTitleRefusal {
    fn of(batch: usize, refusal: anyhow::Error) -> Self {
        Self {
            batch,
            refusal: std::sync::Mutex::new(Some(refusal)),
        }
    }

    /// The batch `batch` of a refusal that the call's prefetch raised or dropped (a record set's
    /// titles made after it, `HeldTitles::with_parsed`).
    fn raised_or_dropped(batch: usize) -> Self {
        Self {
            batch,
            refusal: std::sync::Mutex::new(None),
        }
    }

    /// The refusal, taken (the call that raises it ends).
    fn take(&self) -> Option<anyhow::Error> {
        self.refusal
            .lock()
            .expect("the held refusal is not poisoned")
            .take()
    }
}

/// Each (query, rank) of the rows of the final hit lists `hit_lists` (subjects named by rank,
/// `ListedTitles::reported_ranks`), the reports of `shared::RunReads`.
pub(super) fn report_pairs(
    hit_lists: &[Option<BlastpHitList>],
) -> impl Iterator<Item = (usize, usize)> + '_ {
    hit_lists.iter().enumerate().flat_map(|(query, hit_list)| {
        ListedTitles::reported_ranks(std::slice::from_ref(hit_list)).map(move |rank| (query, rank))
    })
}

/// The title of a reported subject as [`ParsedSubjects::read`] gives it.
#[derive(Clone)]
pub(super) struct ReadTitle {
    title: SubjectTitle,
    /// `StoredTitle::replaced_bytes`, of any title of a subject with parsed Seq-ids.
    replaced_bytes: bool,
    /// `StoredTitle::source`; `Unnamed` for a subject with parsed Seq-ids, whose record has it.
    source: crate::report::defline::SourceTaxname,
}

impl ReadTitle {
    /// That of a subject that no read reached.
    fn unread() -> Self {
        Self {
            title: SubjectTitle::empty(),
            replaced_bytes: false,
            source: Default::default(),
        }
    }
}

/// The reported subjects with parsed Seq-ids of `ListedSubjects::read_titles`, by rank, and
/// LOSAT's refusal of a read that ended the reads (`hold`).
#[derive(Default)]
pub(super) struct ParsedSubjects {
    pub(super) by_rank: Vec<Option<Arc<ParsedSubject>>>,
    /// The records of those subjects in a search that shows every hit as its own sequence.
    records: shared::OwnRecords,
    pub(super) refused: Option<Box<HeldTitleRefusal>>,
}

impl ParsedSubjects {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
    // `db_subject::HitLoads::reaches`)
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
    /// The error `error` of [`Self::read`] in the reads of a call's titles, which BLASTP makes for
    /// every batch of the call at once (`ListedSubjects::read_titles`): NCBI makes a batch's reads
    /// where it makes the batch's Seq-aligns, after the reports of the batches before, and its run
    /// ends where a batch before stops at its prefetch or a report's load throws. So LOSAT's
    /// refusal of a read is held with `batch`, the first query of its batch
    /// (`HeaderReader::batch_start`), and ends the reads (`Ok`): the run raises it where it
    /// reaches that batch (`report_prep::prefetch_reported_subjects`, line RG-XT item X7-2h-U12,
    /// K-B). NCBI's reader error (`ErrorAfterBatchReports`) is returned, as the failure of its
    /// batch, and so is the end of a stopped call, which reads no more. Off the reads' path: the
    /// reads match [`Self::read`]'s result as dev did (a wrapper
    /// that returned and moved each title cost the reads time, p4ab of 61a8bb1dd6, row spbp).
    #[cold]
    #[inline(never)]
    pub(super) fn hold(&mut self, error: anyhow::Error, batch: usize) -> Result<()> {
        if error.is::<ErrorAfterBatchReports>() || error.is::<crate::utils::stop::Stopped>() {
            return Err(error);
        }
        self.refused = Some(Box::new(HeldTitleRefusal::of(batch, error)));
        Ok(())
    }

    /// Reads the header of the subject `ordinal` of rank `rank` (of `ranks`) of `database` with
    /// `headers` (its reader), where the hit list of query `query` reaches it
    /// (`shared::read_header`): its stored title (`shared::StoredTitle`), or for a sequence with
    /// parsed Seq-ids, whose record is kept here, that of its first definition line in the record
    /// (whose `replaced_bytes` say whether any of its titles held a byte read as '#',
    /// `check_reported_titles`). In a search that shows every hit as its own sequence
    /// (`BlastpDatabase::own_records`) no other sequence is looked for, and its copies among the
    /// subjects `ordinals` (by rank, ascending) that were read before are one record with it
    /// (`shared::read_own_header`).
    pub(super) fn read(
        &mut self,
        database: &BlastpDatabase,
        headers: &shared::HeaderReader<'_>,
        rank: usize,
        query: usize,
        ordinals: &[u32],
    ) -> Result<ReadTitle> {
        let (ordinal, ranks) = (ordinals[rank], ordinals.len());
        let header = if database.own_records {
            let by_rank = &self.by_rank;
            let read = |first: u32| {
                let rank = ordinals.binary_search(&first).ok()?;
                by_rank.get(rank)?.as_deref()
            };
            shared::read_own_header(
                headers,
                (&read, &mut self.records),
                ordinal,
                query,
                database.program,
            )?
        } else {
            shared::read_header(headers, ordinal, query, database.program)?
        };
        match header {
            shared::ReportedHeader::Stored(stored) => Ok(ReadTitle {
                title: stored.title.into(),
                replaced_bytes: stored.replaced_bytes,
                source: stored.source,
            }),
            shared::ReportedHeader::Parsed(subject) => {
                let title = SubjectTitle::from(&subject);
                let replaced_bytes = subject.replaced_title_bytes();
                if self.by_rank.is_empty() {
                    self.by_rank = vec![None; ranks];
                }
                self.by_rank[rank] = Some(subject);
                Ok(ReadTitle {
                    title,
                    replaced_bytes,
                    source: Default::default(),
                })
            }
        }
    }
}

/// What `ListedTitles::domain_shown` returns: the subjects whose Seq-align id the domain
/// database's loader serves, by rank, with parsed Seq-ids (the domain sequence's record) and
/// without them (`OrdinalShown`).
pub(super) type DomainShown = (
    Vec<(usize, crate::report::shown_bioseq::ShownBioseq)>,
    Vec<(usize, OrdinalShown)>,
);

/// What `ListedTitles::section_shown` returns: the subjects of a domain section that `-db`'s
/// loader shows, by rank, with `-db`'s sequence's record, and the ranks (ascending) of those whose
/// `-db` load throws and stay the domain database's, which every format of the call writes as
/// NCBI's catch (`ListedTitles::throw_caught`; a table's rows by
/// `report::db_subject::HitLoads::section_thrown`).
pub(super) type SectionShown = (
    Vec<(usize, crate::report::shown_bioseq::ShownBioseq)>,
    Vec<usize>,
);

/// What one ask of a BLAST database data loader serves for a subject's Seq-align id
/// (`ListedTitles::loader_shown`).
enum LoaderShown {
    /// The loader's sequence with parsed Seq-ids, viewed as the reports read it for the id.
    Bioseq(crate::report::shown_bioseq::ShownBioseq),
    /// The loader's sequence without parsed Seq-ids, for a subject without them.
    Ordinal(OrdinalShown),
    /// The sequence that the loader keeps for the id, none of whose definition lines holds it or
    /// its local form: the build of its Bioseq throws `crate::seqdb::NO_TARGET_IN_HEADERS`
    /// (`shared::ScopeBioseq::throws`), which ends the scope's walk of its loaders there.
    Throws,
}

/// A subject of a call's main reports that a loader answers in `ListedTitles::domain_walk`.
struct DomainAnswer<'w> {
    rank: usize,
    /// The Seq-align id asked for (`gnl|BL_ORD_ID|<OID>` for a subject without parsed Seq-ids).
    id: &'w crate::seqid::ParsedSeqId,
    /// What the domain database's loader serves for it; `None` where `-db`'s does.
    served: Option<&'w LoaderShown>,
    /// Whether a PSSM of the batch reads the subject (`LoaderAsk::pssm_read`).
    pssm_read: bool,
    /// Whether only a PSSM's read reaches it, no report or further prefetched subject.
    read_after: bool,
}

/// A `Hit` written as a load of its Seq-align id that gives NCBI's scope no sequence, by what of
/// the run can show another sequence for the id (`LoaderAnswers::holder_reads`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum UnloadedHit {
    /// A domain section's, whose load throws or which neither loader serves.
    Section,
    /// A `-db` subject's whose load throws.
    MainThrown,
    /// A `-db` subject's that neither loader serves (`ParsedSubject::empty_handle`).
    MainMissing,
}

/// The load of a subject's Seq-align id that gives NCBI's scope no sequence, whose `Hit`
/// `ListedTitles::refuse_held_catch` checks: which databases' other sequences of the id NCBI can
/// show in its place.
#[derive(Clone, Copy)]
enum CaughtLoad {
    /// A sequence of either database: a load that throws and is written as its catch, of a `-db`
    /// subject or, by `-db`'s loader, of a domain section's, and a subject of either report that
    /// neither loader serves (its own record too, which the run can load by another of its ids).
    /// (Where the domain loader's build throws for a `-db` subject NCBI does not ask `-db`;
    /// LOSAT's own walk of `-db`'s loads would show its sequence.)
    Reported,
    /// A sequence of the domain database alone: the domain loader's build of a domain section's
    /// subject throws, so that the scope does not ask `-db`'s loader, or the lookup of a `-db`
    /// subject's id in `-db` throws (`FoundInstead::Failed`, `FoundInstead::ThrowsOnId`), which
    /// would answer this check for `-db`'s other sequences too; or that lookup gives another
    /// sequence first, which the scope does not get (`ParsedSubject::scope_finds_none_of_other`):
    /// the walk of `-db`'s loads (`report::db_subject::ScopeWalk`) shows a `-db` sequence that an
    /// earlier load of `-db`'s registers for the id, the subject's own too.
    DomainAlone,
    /// Another sequence of `-db` alone: no failed load, but a domain section's subject that `-db`'s
    /// loader serves by its lookup, in whose place NCBI shows such a sequence once a main report's
    /// load by another of its ids, which the section's walk does not know, has registered the id
    /// for it (`LoaderLoads::ServedOfRun`).
    MainServed,
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3408-3460
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:53-66
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2313
/// deltablast's `-show_domain_hits` where `-rpsdb` is not `-db` (`DeltaRun::scope_domain`): the
/// sequences that LOSAT shows for the Seq-align ids that NCBI's scope asks its two BLAST database
/// data loaders for through the run (the main reports' subjects, `ListedTitles::domain_shown`;
/// the domain sections' hits, `ListedTitles::section_shown`), by NCBI's Seq-id handle
/// (`db_subject::handle_key`). The scope takes two ids of one handle for one Seq-id and serves for
/// both the Bioseq that it loaded first, while a loader's test of an id compares it as it is: a
/// PDB molecule name's case counts there (`CPDB_seq_id::Match`), not in the handle
/// (`CSeq_id_PDB_Info::Normalize`). So `pdb|2xyz|B` of `-db`, which the domain database's
/// `pdb|2XYZ|B` does not answer, and that domain hit show one sequence in NCBI's reports where one
/// query batch asks both: `-db`'s where the main report's prefetch loads it first, the domain
/// sequence where the domain section is formatted first (probes `pr.dm2.*`, `pp.dm3.*`,
/// `pq.dmb1.*` of review 3b of line DBID item dlz). NCBI resets the scope after each batch but
/// with `-outfmt 5` (`CBlastFormat::ResetScopeHistory`); each loader keeps the sequences that it
/// has found by handle (`x_GetOid`'s `m_Ids`), so a later batch's ask gets the domain sequence
/// that an earlier one got, and `-db`'s only where the domain database does not answer it (review
/// 1 of line DBID item dlzpdb, `xb.*`: `-db`'s `pdb|2xyz|B` in batch 1 and the domain hit
/// `pdb|2XYZ|B` in batch 2 each show their own). The domain loader's data source, which the scope
/// asks first (priority 9), also answers each later ask by the other ids of a Bioseq that it has
/// loaded, those of the definition line that it builds the Bioseq from: a domain hit
/// `sp|P00002.1|MAIN2|pdb|2XYZ|B` answers `-db`'s `pdb|2xyz|B` where the domain section is
/// formatted first, and the PSSM of `-num_iterations 2` reads it after the main report's prefetch
/// (where NCBI's `GetBioseq` throws; probes `px.dm7.*` of line DBID item dlzpdb; so does a later
/// batch's ask, fix round 1's `xh.ba.*`), but not an ask made before that load (`px.dm7.f6c`: the
/// prefetch of one round loads the main report's subjects before the domain sections; `xh.ab.*`,
/// an earlier batch). `-db`'s loader is asked only where the domain's declines
/// (`py.dm2.*`: EQUAL). With outfmt 13 to 16, NCBI keeps the report of each query of an iterative
/// program until the next query's results come or the run ends (`x_PrintXML2Report`), so the
/// batch's last report reads the scope of the next batch, after that batch's prefetches, or the
/// empty scope of the epilog after the last batch (fix round 2 of line DBID item dlzpdb:
/// `BATCH_SIZE=1`'s `xb.ab.f13`, `xh.ab.f15`, batch 1's `-db` hit `pdb|2xyz|B` shows batch 2's
/// domain sequence; `px.dm7.f15`, one batch, the domain hit `sp|P00002.1|MAIN2|pdb|2XYZ|B` that
/// the batch's prefetch loads after `-db`'s `pdb|2xyz|B` answers it there); its own batch's scope
/// asks for that report's ids only through a load of the batch, its prefetch or a PSSM's read
/// (fix round 3, review 3's B2: with `PRE_FETCH_SEQS_LIMIT=0`, `xb.ab.f15.pf0`, or for a domain
/// section where rounds follow, `it.xb.ab.f15`, batch 1's `-db` hit and batch 2's domain hit
/// each show their own sequence; `LoaderAnswers::entry`), whose sequence answers only the
/// batch's asks that come after it (fix round 4, review 4's S2: one batch, one round,
/// `1b.ab.f15`: the main reports' prefetch loads `-db`'s `pdb|2xyz|B` before the domain
/// prefetch loads the last report's domain hit `pdb|2XYZ|B`, and each shows its own sequence;
/// `AskEntry::shows_load_of`), but where a PSSM of the batch reads it, which reads the sequence
/// that the batch's scope loaded first for its handle (fix round 5, review 5's S1: with rounds
/// the next round's PSSM reads the first query's subjects of the last report, every round where
/// the batch has one query, from round 2 on where it has several; `LoaderAsk::pssm_read`).
/// LOSAT refuses by name where an ask gets another sequence than an earlier
/// one of its handle in NCBI's scope (`LoaderAnswers::joins`), and where the order of the domain
/// Bioseq's load and the ask of one of its other ids is not known, but for two asks of one kind
/// of call that its own database answers, whose walk owns them (`report::db_subject::ScopeWalk`).
#[derive(Debug, Default)]
pub(super) struct LoaderAnswers {
    by_handle: std::collections::HashMap<crate::report::db_subject::HandleKey, Vec<AskRecord>>,
    /// The asks of ids with an accession, by the handle of the accession alone: the ids of the
    /// answering sequences with a version, and the asked ids without one
    /// (`LoaderAnswers::version_joins`). Of this batch and the reports of the batches before that
    /// are made in its scope or later, or of the run where NCBI keeps the scope.
    versions: std::collections::HashMap<crate::report::db_subject::HandleKey, VersionAsks>,
    /// The number of ids recorded so far (`AskRecord::first_join`).
    recorded: u64,
    /// The query batch of the asks to come, numbered from 1 (`LoaderAnswers::next_batch`).
    batch: u32,
    /// Whether the batch formats its domain sections before its main reports load their
    /// subjects (rounds follow, `-num_iterations` other than 1).
    sections_first: bool,
    /// Whether NCBI keeps the scope through the run (`-outfmt 5`).
    keeps_scope: bool,
    /// Where NCBI formats the batch's last report: in the next batch's scope with `-outfmt` 13 to
    /// 16 (`x_PrintXML2Report`; `AskEntry::scopes`).
    last_report: LastReport,
    /// Whether NCBI's run of each format of the call alone goes on after `-db`'s load of a domain
    /// section `Hit`'s Seq-align id throws (`LoaderAnswers::catch_sections`,
    /// `ListedTitles::throw_caught`).
    section_catch: bool,
    /// Whether the run of a format of the call loads a reported subject's Bioseq
    /// (`FormatThrow::loads_bioseq`; set with `section_catch`, as the two below).
    formats_load: bool,
    /// Whether a format of the call reads anything of a reported subject, its length included
    /// (not `FormatThrow::Unread`).
    formats_read: bool,
    /// Whether the run makes a PSSM of `-db`'s reported subjects, whatever the formats.
    pssm_reads: bool,
    /// Whether a format of the call writes a description table (`FormatThrow::describes`), whose
    /// titles NCBI looks up by the ids that it shows (`ListedTitles::describe_shown`): of the
    /// domain sections, and of the main reports.
    describes: (bool, bool),
}

/// The asks of one accession in `LoaderAnswers::versions`.
#[derive(Debug, Default)]
struct VersionAsks {
    /// The ids with a version of the sequences that answered, asked or held.
    loaded: Vec<AskRecord>,
    /// The asked ids without a version.
    bare: Vec<AskRecord>,
}

impl VersionAsks {
    /// Starts the batch `batch`: with `joined`, the reports that were to be made in its scope are
    /// made in the next batch's (`LoaderAnswers::next_batch`). Without `keeps_scope` drops the asks
    /// that no scope from this batch's on holds, and returns whether any is left.
    fn next_batch(&mut self, batch: u32, joined: bool, keeps_scope: bool) -> bool {
        for records in [&mut self.loaded, &mut self.bare] {
            records.retain_mut(|record| {
                for (_, entry) in [&mut record.first, &mut record.latest] {
                    if joined && entry.deferred == Some(batch) {
                        entry.deferred = Some(batch + 1);
                    }
                }
                let held = |entry: AskEntry| keeps_scope || entry.deferred >= Some(batch);
                if !held(record.first.1) {
                    record.first = record.latest;
                }
                held(record.first.1)
            });
        }
        !(self.loaded.is_empty() && self.bare.is_empty())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2399
/// Where the formats of a deltablast call make the report of a query batch's last query
/// (`LoaderAnswers::next_batch`, `AskEntry::scopes`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) enum LastReport {
    /// In the batch's scope, as the batch's other reports.
    #[default]
    InBatch,
    /// In the next batch's scope (`-outfmt` 13 to 16: `x_PrintXML2Report` keeps an iterative
    /// program's report of a query until the next query's result comes, or the epilog).
    NextBatch,
    /// In both: the call's formats are of the two kinds (the library's calls of several formats).
    Both,
}

impl LastReport {
    /// Where the formats of a call, `xml2` (whether each is `-outfmt` 13 to 16), make the batch's
    /// last report.
    pub(super) fn of(xml2: impl IntoIterator<Item = bool>) -> Self {
        let (mut next, mut own) = (false, false);
        for xml2 in xml2 {
            next |= xml2;
            own |= !xml2;
        }
        match (next, own) {
            (true, true) => LastReport::Both,
            (true, false) => LastReport::NextBatch,
            (false, _) => LastReport::InBatch,
        }
    }
}

/// One ask of `LoaderAnswers`: the kind of call that asked and the sequence that answered.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct LoaderAsk {
    /// Whether a domain section asked (`section_shown`), else a main report (`domain_shown`).
    section: bool,
    /// Whether the domain database's sequence answered, else `-db`'s.
    domain: bool,
    /// The answering sequence's ordinal id in its database.
    ordinal: u32,
    /// The definition line of that sequence that its loader builds the Bioseq of: another line is
    /// another Bioseq (0 for a sequence without parsed Seq-ids).
    line: u32,
    /// Whether a sequence answered; else `ordinal` is the subject's own, which no loader gives for
    /// the id, so that a sequence loaded for another id shows in its place and none in its.
    served: bool,
    /// For a main report's ask: whether the batch's prefetch makes it (the subjects of the
    /// reports, and psiblast's further prefetched ones; not the PSSMs' later reads).
    prefetched: bool,
    /// Whether a load of the batch makes the ask in the batch's scope, wherever NCBI formats the
    /// report (`LoaderAnswers::entry`): the batch's prefetch where it runs
    /// (`BatchPrefetch::prefetches`, also one that fails after some loads; a domain section's
    /// counts the batch's domain results, and none runs with rounds: `DomainPrefetch`), or a
    /// PSSM's read (`pssm_read`).
    batch_load: bool,
    /// For a main report's ask: whether a PSSM of the batch reads its subject in the batch's scope
    /// (`ListedTitles::pssm_reads`), the next round's of the batch's first query or the one that
    /// `-save_pssm_after_last_round` saves after the last round, each from the first query's
    /// alignments (`LoaderAnswers::entry`).
    pssm_read: bool,
    /// Whether the batch's last report asks (`ScopeRecords::dropped`, the batch's trailing joined
    /// run: `BlastpReports::made_after_drop`).
    last_report: bool,
}

/// An id of an ask in `LoaderAnswers`: the ask, its batch, whether it comes before the batch's
/// asks of the other kind of call, whether the id is another id of the domain Bioseq that
/// answered the ask rather than the Seq-align id that it asked for, and how NCBI asks it in its
/// batch's scope and in which later batch's, if any (`AskEntry::scopes`). For an ask that `-db`
/// answers for a domain section, the other ids are all those of the sequence that its loader loads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct AskEntry {
    ask: LoaderAsk,
    batch: u32,
    early: bool,
    held: bool,
    in_batch: InBatch,
    /// The batch in whose scope NCBI makes the ask's report, where that is a later one: the next,
    /// or for `LoaderAnswers::versions` the one after the batches that the report goes on through
    /// (`VersionAsks::next_batch`).
    deferred: Option<u32>,
}

/// How NCBI asks the id of an `AskEntry` in the scope of the entry's batch
/// (`LoaderAnswers::entry`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum InBatch {
    /// Not there: the ask of a report that NCBI makes in the next batch's scope, which no load of
    /// the batch makes.
    No,
    /// Only through a load of the batch, for a report that NCBI makes in the next batch's scope:
    /// the loaded sequence answers the batch's asks that come after the load, and nothing of the
    /// batch reads what answered the load, neither a report nor a PSSM
    /// (`AskEntry::shows_load_of`).
    Loaded,
    /// By a report that NCBI makes there (and the loads of its ids), or a PSSM of the batch that
    /// reads the ask's sequence there (`LoaderAsk::pssm_read`), whose letters decide the next
    /// round or the PSSM file.
    Shown,
}

/// The asks in `LoaderAnswers` of the ids of one handle that one sequence answered for one kind of
/// call, as asked or as held ids: one record per handle and answer whatever the number of query
/// batches, as each NCBI loader keeps one sequence per handle (`m_Ids`), and whether NCBI also
/// asks them in the next batch's scope. Of its asks only the first and the first of its latest
/// batch decide (`AskRecord::first_join`), each with its place among the ids recorded
/// (`LoaderAnswers::recorded`).
#[derive(Clone, Copy, Debug)]
struct AskRecord {
    first: (u64, AskEntry),
    latest: (u64, AskEntry),
}

impl AskRecord {
    /// An ask of the record that `joins` holds for, where one does: its first, else the first of
    /// its latest batch. The record's asks differ only in their batch, their order in it
    /// (`AskEntry::early`) and, for a deferred one, how its batch's scope asks it (`InBatch`;
    /// both where rounds follow in some batches only), and the asks of one batch are one. Against
    /// the ask to come, of batch B, the scopes of an ask before B (`AskEntry::scopes`) join or not
    /// alike, whatever their batch, order and `InBatch` (`LoaderAnswers::joins_in`: across
    /// batches two asked ids join by the databases that answered them, else only the later
    /// side, the ask to come's, may show the other's load), and the first has one there unless
    /// it is of B - 1 (a deferred ask has its copy in the next batch's scope, another its own
    /// batch's): so the first joins wherever a scope before B of the record does. B - 1's
    /// deferred ask also joins
    /// through its copy in B's scope (shown, not early): an asked id there joins the ask to come
    /// whatever its order, and then the latest, of B, joins through its copy in B + 1's across
    /// batches the other way, but for the ask to come answered by `-db` and the record by the
    /// domain database, where the first joins across batches (or is of B - 1); a held id there
    /// joins a shown ask to come not made early, as the latest's held id does in B's scope where
    /// B asks it, else the first (across batches, or of B - 1). So `LoaderAnswers::ask_joins` may
    /// name a later joining ask than the earliest, never one that does not join.
    fn first_join(&self, joins: impl Fn(AskEntry) -> bool) -> Option<(u64, AskEntry)> {
        [self.first, self.latest]
            .into_iter()
            .find(|&(_, entry)| joins(entry))
    }

    /// Records `later`, an ask of the record's answer, recorded as the `at`th: the first of its
    /// batch becomes the latest.
    fn record(&mut self, later: AskEntry, at: u64) {
        if self.latest.1.batch != later.batch {
            self.latest = (at, later);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2399
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2204-2222
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
impl AskEntry {
    /// The asks of `self` in NCBI's scopes: in its batch's (`in_batch`), and for an ask of the
    /// batch's last report with outfmt 13 to 16 (`deferred`) in the next batch's, where NCBI makes
    /// that report when the next batch's first result comes or, after the last batch, in the
    /// epilog, each after the reset of the batch's scope; there after the next batch's prefetches
    /// (with rounds before its loads, whose order LOSAT takes as not known). `x_PrintXML2Report`
    /// only keeps the results, so a deferred ask is in its batch's scope too only where a load of
    /// the batch makes it (`InBatch::Loaded`), or another format of the call formats the report
    /// there (`LoaderAnswers::entry`).
    fn scopes(self) -> impl Iterator<Item = AskEntry> {
        let next = self.deferred.map(|batch| AskEntry {
            batch,
            early: false,
            in_batch: InBatch::Shown,
            deferred: None,
            ..self
        });
        (self.in_batch != InBatch::No)
            .then_some(self)
            .into_iter()
            .chain(next)
    }

    /// Whether NCBI makes `self` before `other` for certain: in an earlier batch, or in one
    /// batch the main report's prefetch of one round before the domain sections, the domain
    /// sections before the main reports' loads where rounds follow.
    fn before(self, other: AskEntry) -> bool {
        self.batch < other.batch || (self.batch == other.batch && self.early && !other.early)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2361-2375
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:518-539
    /// Whether a report or a PSSM shows, for the asked id of `self`, the sequence that NCBI's
    /// scope loaded for `load` (an ask of one scope, or a held id, whose data source answers
    /// across resets): where NCBI asks `self` after that load or in an order not known, and a
    /// report shows its answer there or a PSSM reads it there (`InBatch::Shown`). Not for a held
    /// id, which no report asks, nor where only a load of the batch asks it and nothing of the
    /// batch reads it (`InBatch::Loaded`): the report is made in the next batch's scope, and what
    /// answered the load is not shown (review 4 of line DBID item dlzpdb, S2: in one batch of
    /// `lcl|qa` and `lcl|zzq` with one round, `1b.ab.f15`, the main reports' prefetch loads
    /// `lcl|qa`'s `-db` hit `pdb|2xyz|B` before the domain prefetch loads the domain hit
    /// `pdb|2XYZ|B` of the batch's last report, which NCBI writes in the epilog: each shows its
    /// own sequence). Where rounds follow, the PSSM of the next round reads the first query's
    /// subjects of a round in the batch's scope after that round's prefetch, also those of the
    /// batch's last report (review 5 of line DBID item dlzpdb, S1: with `-num_iterations 0` and
    /// several queries in one batch, a later query's domain section loads `-db`'s `pdb|2xyz|B`
    /// before the first query's round 2 asks for its subject `pdb|2XYZ|B`, which the domain
    /// database answers, and round 3's PSSM reads the `-db` sequence's letters).
    fn shows_load_of(self, load: AskEntry) -> bool {
        load.ask.served && !self.held && self.in_batch == InBatch::Shown && !self.before(load)
    }

    /// The scopes of `self` (`AskEntry::scopes`) in which NCBI reads its id alone, not in a
    /// prefetch, which loads a blob for each id whatever the scope holds: every one but its
    /// batch's where the prefetch asks there.
    fn one_by_one(self) -> impl Iterator<Item = AskEntry> {
        let prefetched = match self.ask.section {
            true => self.ask.batch_load,
            false => self.ask.prefetched,
        };
        self.scopes()
            .filter(move |scope| !prefetched || scope.batch != self.batch)
    }

    /// Whether the ask `self` of an accession without a version, answered by one Bioseq, may
    /// show another of the same database, `load`, whose id has the accession and a version
    /// (`LoaderAnswers::version_joins`; the scope asks each loader's sequences apart, the domain
    /// database's first, so a version that `-db` gave changes nothing of the domain database's
    /// answer: rows `db.fqb.o3.dl.copy.dc.*`): in one scope, one batch's or the run's where NCBI
    /// keeps it (`keeps_scope`), as the scope knows only the Bioseqs that it holds. Two domain
    /// sections are made in the order of their asks (`load_first`: `load` was recorded before
    /// `self`), but where one of the two is made in the next batch's scope. The order of a section
    /// and the main reports' loads is not taken as known with outfmt 13 to 16, which write a
    /// section when the next query's result comes (`LoaderAnswers::version_joins`). Not for two main
    /// reports' subjects that `-db` answers: the walk's (`report::db_subject::ScopeWalk`), which
    /// goes through all reports of a call, while each domain section is a call of its own.
    fn shows_version_of(self, load: AskEntry, load_first: bool, keeps_scope: bool) -> bool {
        let (x, y) = (self.ask, load.ask);
        if x.domain != y.domain
            || (x.ordinal, x.line) == (y.ordinal, y.line)
            || !(x.section || y.section || x.domain)
        {
            return false;
        }
        self.one_by_one().any(|ask| {
            load.scopes().any(|loaded| {
                let deferred = (ask.batch != self.batch, loaded.batch != load.batch);
                (keeps_scope || ask.batch == loaded.batch)
                    && (load_first || !(x.section && y.section) || deferred.0 != deferred.1)
                    && ask.shows_load_of(loaded)
            })
        })
    }
}

impl LoaderAsk {
    /// Whether the asking call's own database answered (a main report's subject by `-db`, a
    /// domain hit by the domain database).
    fn own(self) -> bool {
        self.section == self.domain
    }

    /// The answering sequence, in the words of LOSAT's refusals: `domain` is the domain
    /// database, `main` `-db`.
    fn sequence(self, (domain, main): (&BlastpDatabase, &BlastpDatabase)) -> String {
        if !self.served {
            return "no sequence".to_owned();
        }
        match self.domain {
            true => format!(
                "the domain database's sequence {}",
                domain.seqdb().oid(self.ordinal)
            ),
            false => format!("-db's sequence {}", main.seqdb().oid(self.ordinal)),
        }
    }
}

impl LoaderAnswers {
    /// Starts the asks of the next query batch (`search_delta_batch`): `sections_first` where it
    /// formats its domain sections before its main reports load their subjects, `keeps_scope`
    /// where NCBI keeps the scope through the run (`-outfmt 5`), `last_report` where the call's
    /// formats make the report of a batch's last query (`LastReport::of`), `joined` where the
    /// report that the batch before left to be made holds every query of this one too, so that NCBI
    /// makes it in a later batch's scope with this batch's last report (`QueryBatches::held_lead`).
    pub(super) fn next_batch(
        &mut self,
        sections_first: bool,
        keeps_scope: bool,
        last_report: LastReport,
        joined: bool,
    ) {
        self.batch += 1;
        self.sections_first = sections_first;
        self.keeps_scope = keeps_scope;
        self.last_report = last_report;
        if joined || !keeps_scope {
            let batch = self.batch;
            (self.versions).retain(|_, asks| asks.next_batch(batch, joined, keeps_scope));
        }
    }

    /// Whether a format of the call writes a description table in the domain sections (`sections`)
    /// and in the main reports (`mains`).
    pub(super) fn note_describes(&mut self, sections: bool, mains: bool) {
        self.describes = (sections, mains);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:359-415
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-877
    /// Takes each format's own answer `formats` to a load that throws (`FormatThrow::of_outfmt`
    /// of each of the call's formats and of its other searches'): whether NCBI's run of each
    /// format alone goes on after `-db`'s load of a domain section `Hit`'s Seq-align id throws,
    /// where only `-db`'s build of the Bioseq throws and the domain loader reads the length
    /// (`FormatThrow::goes_on_after_bioseq_throw`, `ListedTitles::throw_caught`): a format that
    /// reads nothing of the subject (outfmt 8, 9, 11, 12, a table such as `6 qseqid evalue`)
    /// never meets the throw (11 in one round: with rounds NCBI writes the section as a pairwise
    /// report, and the caller gives outfmt 0's answer), and XML2 and JSON, outfmt 5, a table with a field of the subject
    /// block or whose rows read the length alone (`slen`, the domain record's) and the organism
    /// report write it. NCBI's pairwise reports, the default
    /// outfmt 6, 7 and 10 (whose `saccver` reads NCBI's null accession) and the tables whose rows
    /// read the Bioseq after the subject block end there, so a call of one of them refuses the
    /// `Hit` (`loader_throws_reason`). Also what the formats and the PSSMs read of the subjects
    /// (`holder_reads`); `pssm_reads`: whether the run makes a PSSM of `-db`'s
    /// reported subjects, the next round's or the one that `-save_pssm_after_last_round` saves.
    pub(super) fn catch_sections(
        &mut self,
        formats: impl IntoIterator<Item = crate::report::db_subject::FormatThrow>,
        pssm_reads: bool,
    ) {
        self.section_catch = true;
        (self.formats_load, self.formats_read) = (false, false);
        self.pssm_reads = pssm_reads;
        for format in formats {
            self.section_catch &= format.goes_on_after_bioseq_throw();
            self.formats_load |= format.loads_bioseq();
            self.formats_read |= format != crate::report::db_subject::FormatThrow::Unread;
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The other holders of the Seq-align id of a `Hit` `hit` written as a load of it that gives no
    /// sequence, which `refuse_held_catch` counts: any (`LoaderLoads::AnyOfRun`) where the run
    /// shows what a load of the id gave, those whose load by the id throws
    /// (`LoaderLoads::ThrownOfRun`) where only the batch's prefetch asks for it, which ends NCBI's
    /// run whatever the format, none where nothing does. The run shows it where a format of the
    /// call loads the Bioseq, a PSSM reads it (a `-db` subject's alone), or the batch's prefetch
    /// asked the scope for the id (`batch_load`) and a format reads anything of the subject, as
    /// `slen`, which `CScope::GetSequenceLength` takes from the Bioseq that the scope has for the
    /// id, else from the database's lookup, never from the loader's record of its loads; and where
    /// that prefetch's own load of a `-db` subject throws, which any other holder spares it. No
    /// PSSM reads a domain section's subject, and NCBI makes each after the sections of its scope
    /// (NCBI BLAST+ 2.17.0, deltablast `-db pdbdual -rpsdb pdbdualdomh -show_domain_hits`,
    /// `-outfmt "6 qseqid slen evalue"`: the domain record's length 200 with `-num_iterations 2`,
    /// also after a query whose PSSM reads the sequence that also holds the id; that sequence's
    /// 220 with the prefetch of one round). A `-db` subject that neither database gives: `-db
    /// pdbonly -rpsdb pdbdualdomh`, one round, `-outfmt "6 qseqid evalue"` writes the same rows
    /// whatever the run has loaded, and `"6 qseqid sseqid slen"` with the prefetch off the row
    /// `qh pdb|1AB1|A 220` once it has loaded the other holder; so does `-db kb12i/pv4`, whose
    /// lookup of the `Hit`'s `pdb|1ABC|` gives `pdb|1ABC|A`, with a domain database of the
    /// sequences `pdb|1ABC|A` and `gb|AB600001.1| ^A pdb|1ABC|`: the row `psq1 pdb|1ABC| 211`, the
    /// second one's length, and `psq1 Unknown 0` without its second line.
    fn holder_reads(&self, hit: UnloadedHit, batch_load: bool) -> Option<LoaderLoads> {
        let prefetch_shows = self.formats_read || hit == UnloadedHit::MainThrown;
        let pssm_shows = self.pssm_reads && hit != UnloadedHit::Section;
        if self.formats_load || pssm_shows || (batch_load && prefetch_shows) {
            Some(LoaderLoads::AnyOfRun)
        } else {
            batch_load.then_some(LoaderLoads::ThrownOfRun)
        }
    }

    /// Records that `ask` answered the Seq-align id `id` and, where the domain database answers,
    /// the other ids `held` of the Bioseq that its loader builds (where `-db`'s does for a domain
    /// section, those of the sequence that it loads), and returns the first of them
    /// with an earlier ask of its handle that NCBI's scope joins to it (`joins`), with whether one of
    /// the two is another id of a domain Bioseq (`held`). An id without a
    /// handle of its own (a `giim` id, a Textseq-id with neither accession nor name) joins no
    /// other.
    fn ask_joins<'a>(
        &mut self,
        id: &'a crate::seqid::ParsedSeqId,
        held: impl IntoIterator<Item = &'a crate::seqid::ParsedSeqId>,
        ask: LoaderAsk,
    ) -> Option<(&'a crate::seqid::ParsedSeqId, LoaderAsk, bool)> {
        use crate::report::db_subject::handle_key;
        let entry = |held| self.entry(ask, held);
        // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1112
        // An id also under the handle of its accession and version without the name, by which the
        // scope matches `gb|AB600003.1|` and `gb|AB600003.1|ABN` (a weak match).
        let nameless = |id: &crate::seqid::ParsedSeqId| {
            id.textseq()
                .filter(|text| text.accession.is_some() && text.name.is_some())?;
            let mut id = id.clone();
            id.textseq_mut()?.name = None;
            handle_key(&id)
        };
        let mut keyed: Vec<(_, _, AskEntry)> = Vec::new();
        for (id, held) in std::iter::once((id, false)).chain(held.into_iter().map(|id| (id, true)))
        {
            for key in handle_key(id).into_iter().chain(nameless(id)) {
                if !keyed.iter().any(|&(_, known, _)| known == key) {
                    keyed.push((id, key, entry(held)));
                }
            }
        }
        for &(id, key, later) in &keyed {
            let earlier = self.by_handle.get(&key).and_then(|records| {
                records
                    .iter()
                    .filter_map(|record| record.first_join(|earlier| self.joins(earlier, later)))
                    .min_by_key(|&(at, _)| at)
            });
            if let Some((_, earlier)) = earlier {
                return Some((id, earlier.ask, earlier.held || later.held));
            }
        }
        for (_, key, later) in keyed {
            Self::record(
                &mut self.recorded,
                self.by_handle.entry(key).or_default(),
                later,
            );
        }
        None
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:858-880
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1564-1572
    /// Records the asked id `id` of the ask `ask` and the ids `held` of the Bioseqs that answer it
    /// (`bioseq_ids`), those that have an accession, and returns an earlier ask of another version
    /// of one of them where one of the two asks for the accession without a version and reads one
    /// by one (`AskEntry::one_by_one`) what the scope holds for it: the scope finds such an id in
    /// each Bioseq of that accession that it holds from the database (until its reset,
    /// `AskEntry::shows_version_of`) and takes the highest version, not the one that the loader's
    /// lookup gives first, which LOSAT shows. NCBI BLAST+ 2.17.0 with `PRE_FETCH_SEQS_LIMIT=0`,
    /// deltablast `-show_domain_hits` with the domain sequences `gb|AB600003.1|` and
    /// `gb|AB600003.3|`: `-db`'s `gb|AB600003|` shows the second.
    /// Joined also where the lookup's sequence has the highest version, or NCBI may make the ask
    /// before the other version's load: LOSAT does not know the order of the loads of one batch.
    fn version_joins<'a>(
        &mut self,
        id: &'a crate::seqid::ParsedSeqId,
        held: impl IntoIterator<Item = &'a crate::seqid::ParsedSeqId>,
        ask: LoaderAsk,
    ) -> Option<LoaderAsk> {
        let ids = std::iter::once((id, false)).chain(held.into_iter().map(|id| (id, true)));
        for (id, held) in ids {
            let Some(key) = crate::report::db_subject::accession_key(id) else {
                continue;
            };
            let versioned = id.textseq().is_some_and(|text| text.version.is_some());
            // An id of a loaded sequence answers as its other ids do, also the asked one.
            let mut later = self.entry(ask, versioned);
            // With outfmt 13 to 16 the batch's last section is written after round 1's prefetch, and
            // the last report of the batch before when this batch's first section comes.
            later.early &= self.last_report == LastReport::InBatch;
            // An asked id that no sequence answers (`LoaderAsk::served`) loads no version.
            if (held && !versioned) || (versioned && !held && !ask.served) {
                continue;
            }
            let asks = self.versions.entry(key).or_default();
            let earlier = match versioned {
                true => &asks.bare,
                false => &asks.loaded,
            };
            let joined = earlier.iter().find_map(|record| {
                record.first_join(|earlier| match versioned {
                    true => earlier.shows_version_of(later, false, self.keeps_scope),
                    false => later.shows_version_of(earlier, true, self.keeps_scope),
                })
            });
            if let Some((_, earlier)) = joined {
                return Some(earlier.ask);
            }
            let records = match versioned {
                true => &mut asks.loaded,
                false => &mut asks.bare,
            };
            Self::record(&mut self.recorded, records, later);
        }
        None
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2361-2375
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-418
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:384-396
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:518-539
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:569-577
    /// The batch's ask `ask` of an id (`AskEntry`), `held` for another id of the domain Bioseq
    /// that answers it. An ask of the batch's last report that NCBI makes in the next batch's
    /// scope (`deferred`, `LastReport`) is in its own batch's scope too only where a load of the
    /// batch makes it there (`LoaderAsk::batch_load`): `x_PrintXML2Report` only stores the
    /// results, the batch's prefetch loads the reports' subjects, and a domain section's only
    /// with one round (with rounds NCBI prefetches the main reports' subjects alone, the
    /// section's `BatchPrefetch` none: `DomainPrefetch::None`), or a PSSM reads it; or where
    /// another format of the call formats the report in the batch's scope (`LastReport::Both`).
    /// With `PRE_FETCH_SEQS_LIMIT=0` or a batch over the limit, no prefetch
    /// runs. What answered such a load is read in the batch only where a PSSM of the batch reads
    /// it (`LoaderAsk::pssm_read`: the next round's PSSM reads the first query's subjects of the
    /// round, which with rounds make the batch's last report (every round where the batch has one
    /// query, from round 2 on where it has several), after the round's prefetch, and
    /// `-save_pssm_after_last_round`'s those of the last round, or of one round's first query,
    /// after the batch's reports), which counts as shown there (`InBatch::Shown`);
    /// else nothing of the batch reads it (`InBatch::Loaded`: the last round's subjects without
    /// `-save_pssm_after_last_round`, the last query's round 1 where the first has no alignments,
    /// a load for a later query's report of one round).
    fn entry(&self, ask: LoaderAsk, held: bool) -> AskEntry {
        let deferred = ask.last_report && self.last_report != LastReport::InBatch;
        let shown = !deferred || self.last_report == LastReport::Both || ask.pssm_read;
        // The other ids of an ask are those of a sequence that a loader has loaded for it, also
        // where the scope does not get that sequence for the asked id.
        let served = ask.served || held;
        AskEntry {
            ask: LoaderAsk { served, ..ask },
            batch: self.batch,
            early: match ask.section {
                true => self.sections_first,
                false => ask.prefetched && !self.sections_first,
            },
            held,
            in_batch: match (shown, ask.batch_load) {
                (true, _) => InBatch::Shown,
                (false, true) => InBatch::Loaded,
                (false, false) => InBatch::No,
            },
            deferred: deferred.then_some(self.batch + 1),
        }
    }

    /// Records the ask `later` of an id in its record (`AskRecord`) among `records`, those of its
    /// handle, as the next of the `recorded` ids.
    fn record(recorded: &mut u64, records: &mut Vec<AskRecord>, later: AskEntry) {
        let at = *recorded;
        *recorded += 1;
        if records.is_empty() {
            // Most handles have one record.
            records.reserve_exact(1);
        }
        let answer = |entry: AskEntry| (entry.ask, entry.held);
        match records
            .iter_mut()
            .find(|record| answer(record.first.1) == answer(later))
        {
            Some(record) => record.record(later, at),
            None => records.push(AskRecord {
                first: (at, later),
                latest: (at, later),
            }),
        }
    }

    /// Whether NCBI's scope may show for two ids of one handle, of the asks `earlier` and
    /// `later`, one sequence where LOSAT shows two. Not where one sequence answers both, nor for
    /// two asks of one kind of call that its own database answers (the walk's). In one scope
    /// (one batch, or any with `-outfmt 5`) an asked id shows the sequence of the other ask where
    /// NCBI asks it after that ask's load or in an order not known, and a report shows it there
    /// (`AskEntry::shows_load_of`): two asked ids of reports made there join, an ask that only a
    /// load of the batch makes for a report made in the next batch's scope joins those that come
    /// after the load or in an order not known. Across a reset, the domain loader answers a later
    /// ask by the sequence that it found for an earlier one, and `-db`'s loader a later ask that
    /// the domain database does not answer. Another id of a domain Bioseq joins an id that a
    /// report asks after its load, or where that order is not known, there or in a later batch
    /// (its data source keeps it); two such ids are asked for by neither ask. Two asks join where
    /// they do in one of the scopes that NCBI asks each in (`AskEntry::scopes`). Another id of a
    /// sequence that `-db`'s loader loads for a domain section's hit (`section_shown`) joins an id
    /// asked for after that load alike, but where the domain database answers the ask; an ask that
    /// no sequence answers (`LoaderAsk::served`) loads none that another could show.
    fn joins(&self, earlier: AskEntry, later: AskEntry) -> bool {
        earlier
            .scopes()
            .any(|earlier| later.scopes().any(|later| self.joins_in(earlier, later)))
    }

    /// `joins` for the asks `earlier` and `later` in the scopes of their batches.
    fn joins_in(&self, earlier: AskEntry, later: AskEntry) -> bool {
        let (x, y) = (earlier.ask, later.ask);
        if (x.domain, x.ordinal, x.served) == (y.domain, y.ordinal, y.served)
            || (x.section == y.section && x.own() && y.own())
        {
            return false;
        }
        match (earlier.held, later.held) {
            (false, false) if earlier.batch != later.batch && !self.keeps_scope => {
                let (first, second) = match earlier.batch < later.batch {
                    true => (x, y),
                    false => (y, x),
                };
                first.served && (first.domain || !second.domain)
            }
            // The scope asks `-db`'s data source only where the domain's does not answer.
            (true, false) if y.domain && !x.domain => false,
            (false, true) if x.domain && !y.domain => false,
            _ => later.shows_load_of(earlier) || earlier.shows_load_of(later),
        }
    }
}

/// The ids of the Bioseq that the domain loader builds of the definition lines `set` of a
/// sequence that it keeps for the id `id` and whose Bioseq the scope finds by the id's handle
/// (`shared::scope_bioseq`'s `ScopeBioseq::letters`, a sure answer: `LoadedFind::Unsure` is
/// refused there): the first line that holds `id` or its local form and its ids; none where no
/// line does (the load throws).
fn served_bioseq_ids<'s>(
    set: &'s crate::seqid::DeflineSet,
    id: &crate::seqid::ParsedSeqId,
) -> (usize, &'s [crate::seqid::ParsedSeqId]) {
    set.bioseq_defline(id)
        .map_or((0, &[]), |line| (line, set.deflines[line].ids.as_slice()))
}

/// The ids that the domain loader answers by a sequence that it has loaded: those of the line
/// `line` that its Bioseq is built of, and with `every_line` all those of its definition lines
/// `set`, which the load registers (`RegisterIds`), where the run shows what a later load gives
/// (`LoaderAnswers::holder_reads`).
fn held_ids<'s>(
    set: &'s crate::seqid::DeflineSet,
    line: &'s [crate::seqid::ParsedSeqId],
    every_line: bool,
) -> impl Iterator<Item = &'s crate::seqid::ParsedSeqId> {
    let rest = every_line.then(|| set.ids()).into_iter().flatten();
    line.iter().chain(rest)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// The ids of the Bioseqs that NCBI's scope makes of one loaded sequence with the definition lines
/// `set`: those of the line `line` that the Seq-align id is found in, and, where a description
/// table shows the sequence by another id `shown` (`ParsedSubject::display_other_id`), those of
/// that id's line, as the title's lookup by it loads the sequence again as another Bioseq.
fn bioseq_ids<'s>(
    set: &'s crate::seqid::DeflineSet,
    line: &'s [crate::seqid::ParsedSeqId],
    shown: Option<&crate::seqid::ParsedSeqId>,
) -> std::iter::Chain<
    std::slice::Iter<'s, crate::seqid::ParsedSeqId>,
    std::slice::Iter<'s, crate::seqid::ParsedSeqId>,
> {
    let shown = shown.map_or(&[][..], |id| {
        served_bioseq_ids(set, &crate::report::db_subject::loader_seq_id(id)).1
    });
    line.iter().chain(shown)
}

/// The two databases of the scope of deltablast's `-show_domain_hits` with their lookups, opened
/// once for the reports of a call where a description line's id asks (`ListedTitles::describe_shown`).
struct DescribedHolders<'d> {
    domain: DescribedDatabase<'d>,
    main: DescribedDatabase<'d>,
}

/// What [`DescribedHolders::shown_beside`] finds: the OID of the `-db` sequence, the id of its
/// description line and the holder of that id.
type HeldBeside = (Option<u32>, crate::seqid::ParsedSeqId, HolderBeside);

/// A database of [`DescribedHolders`] and its lookups.
type DescribedDatabase<'d> = (
    &'d BlastpDatabase,
    std::cell::OnceCell<crate::report::query_bioseq::ScopeLookups<'d>>,
);

impl DescribedHolders<'_> {
    /// `-db` (`main`) or the domain database, and its name in the refusal.
    fn database(
        &self,
        main: bool,
    ) -> (
        crate::report::query_bioseq::ScopeDatabase<'_, '_>,
        &'static str,
    ) {
        use crate::report::query_bioseq::{
            ScopeLookups, DATABASE_SEQUENCE, DOMAIN_DATABASE_SEQUENCE,
        };
        let ((database, lookups), sequence, place) = match main {
            true => (&self.main, DATABASE_SEQUENCE, "-db"),
            false => (
                &self.domain,
                DOMAIN_DATABASE_SEQUENCE,
                "the domain database (-rpsdb)",
            ),
        };
        let database = lookups
            .get_or_init(|| ScopeLookups::of(database.seqdb()))
            .database(sequence);
        (database, place)
    }

    /// Whether a sequence of `-db` (`main`), or of the domain database, other than its OID `own`
    /// holds the id (`ScopeDatabase::holder_beside`), and the database's name in the refusal.
    fn beside(
        &self,
        id: &crate::seqid::ParsedSeqId,
        main: bool,
        own: Option<u32>,
    ) -> (Result<HolderBeside, crate::seqdb::SeqDbError>, &'static str) {
        let (database, place) = self.database(main);
        (database.holder_beside(id, own), place)
    }

    /// The first sequence of `-db` other than the OID `own` of `subject`, which `-db` serves, that
    /// holds its Seq-align id and whose description line for it shows an id that the domain
    /// database holds, with that id: a load of the sequence by another of its ids registers the
    /// Seq-align id for it, and the report then shows it in the subject's place. Without an OID and
    /// with the Seq-align id where `-db`'s lookup fails.
    fn shown_beside(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        own: u32,
    ) -> Result<Option<HeldBeside>, crate::seqdb::SeqDbError> {
        let mut found = None;
        let (main, _) = self.database(true);
        let looked = main.visit_holders(subject.alignment_id(), Some(own), |oid, header| {
            let crate::seqdb::SequenceHeader::Parsed(set) = header else {
                return Ok(false);
            };
            let Some(id) = subject.display_other_id_in(set) else {
                return Ok(false);
            };
            let holder = self.beside(id, false, None).0?;
            if holder != HolderBeside::None {
                found = Some((Some(oid), id.clone(), holder));
            }
            Ok(found.is_some())
        })?;
        if !looked {
            return Ok(Some((
                None,
                subject.alignment_id().clone(),
                HolderBeside::Unsure,
            )));
        }
        Ok(found)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:732-748
/// Whether the prefetch of a batch of the call's `queries` queries runs
/// (`shared::BatchPrefetch::prefetches`; also one that fails after some loads, which made those in
/// the batch's scope): `LoaderAsk::batch_load`. With `PRE_FETCH_SEQS_LIMIT=0`, or a batch over
/// the limit, none does.
fn prefetch_runs(batch_prefetch: &shared::BatchPrefetch, queries: usize) -> bool {
    (0..queries).any(|query| batch_prefetch.prefetches(query))
}

/// Where a call, or the rounds' epilog, makes held reports (`BlastpDatabase::check_held_in`): the
/// `Hit`s of those reports, carried ones that the calls before handed on and the call's own, for
/// which the scope where a report is made finds a query (`arrival`: `report_prep::arrival_finds`,
/// the epilog's `report_prep::epilog_finds`).
pub(super) struct HeldMaking<'m> {
    pub(super) arrival: &'m ArrivalFinds<'m>,
}

/// The `Hit`s of the held reports that a call makes, each by the arrival that makes its report
/// and the `Hit` (`HeldMade::at`, `HeldKey`), whose Seq-align id the scope there finds as a query
/// (`ArrivalFind`); one look-up per `Hit` of a made report (`BlastpDatabase::check_held_in`).
pub(super) type ArrivalFinds<'m> =
    std::collections::HashMap<(usize, crate::report::db_subject::HeldKey), ArrivalFind<'m>>;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-360
/// A `Hit` of a held report (one that the calls before handed on, at its place of
/// `CallReads::held_in`, or one of the call's own reports; `ArrivalFinds`' key) whose Seq-align id
/// the scope of the call's query whose report's arrival makes the report finds as a query
/// (`report_prep::MakingScope::arrival_found`, the one lookup): the `Hit`'s subject and its
/// ordinal id, and that query's record (`None`: several queries of the batch, which LOSAT refuses,
/// `MadeRecord::of_found`).
#[derive(Clone)]
pub(super) struct ArrivalFind<'m> {
    pub(super) subject: std::sync::Arc<crate::report::db_subject::ParsedSubject>,
    pub(super) ordinal: u32,
    pub(super) query: Option<crate::report::query_bioseq::QueryRecordRef<'m>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:397-414
/// deltablast's `-show_domain_hits`: the domain sequence without parsed Seq-ids that NCBI's scope
/// gives for the `gnl|BL_ORD_ID|<OID>` of a reported `-db` subject without them (probe `nn` of
/// item dlz fix 1; `ListedTitles::ordinal_shown`). Every report writes it in the subject's place:
/// its stored title (`sseqid` its first word, `stitle`, the description lines) and its source,
/// put in the subject's place of the listed titles (`ListedTitles::show_ordinals`), its taxonomy
/// (`ListedTitles::tabular_taxonomy`), and its letters and length
/// (`report_prep::HeldLetters`, read by `ordinal` from the domain database); the Seq-align's
/// coordinates, scores and gaps stay the subject's.
#[derive(Clone, Debug)]
pub(super) struct OrdinalShown {
    /// The domain sequence's ordinal id.
    pub(super) ordinal: u32,
    /// Its stored title and source, as the reports read a subject's own (`shared::stored_title`).
    title: shared::StoredTitle,
    /// Its taxonomy of the custom tabular fields (`staxid`, `staxids`).
    taxonomy: crate::report::tabular::TabularTaxonomy,
}

/// The titles (and letters) of the listed subjects as the reports read them, by rank.
#[derive(Clone)]
pub(super) enum ListedShown {
    /// The stored titles (empty for a subject in no final hit list) and the stored letters.
    Records(Vec<FastaRecord>),
    /// EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the stored titles, where the subjects in no final hit
    /// list share one empty title; the letters are the stored residues
    /// (`ListedSubjects::encoded`, `x_listed_lean.rs`).
    Lean(Vec<SubjectTitle>),
}

impl ListedTitles<'_> {
    /// With `-parse_deflines`, the check of line RG item X7 (`report::query_bioseq::check` with
    /// `run`) of each subject with parsed Seq-ids of the final hit lists `hit_lists` of the call's
    /// queries `searched`, with the scope of the query whose list reaches it (`scopes`): the
    /// reports of each query batch ask for the batch's own, also of a subject that a list of
    /// another batch reached first. Where the pairwise report writes a found query's title in a
    /// description line (`run.writers`, `FoundWriters::describes_found`), the check also notes the
    /// query that the scope finds by the subject's display id (`FoundShown::note_described`, line
    /// RG item X7-3; `refuse_display_ids_of_queries` refuses what it does not note).
    pub(super) fn refuse_ids_of_queries(
        &mut self,
        hit_lists: &[Option<BlastpHitList>],
        searched: std::ops::Range<usize>,
        scopes: crate::blastinput::query_batch::QueryScopesFrom<'_>,
        run: &crate::report::query_bioseq::SeenRun<'_, '_>,
    ) -> Result<()> {
        if self.parsed.is_empty() {
            return Ok(());
        }
        self.seen_first = scopes.first();
        for query in searched {
            let Some(Some(hit_list)) = hit_lists.get(query) else {
                continue;
            };
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for hsp_list in &hit_list.hsplist_array[..count] {
                let rank = hsp_list.oid as usize;
                if let Some(subject) = &self.parsed[rank] {
                    // No report shows a subject without a Seq-align (`seqalign_order`).
                    if !crate::algorithm::blastp::hsp::list_has_seqalign(hsp_list) {
                        continue;
                    }
                    let ordinal = self.listed.ordinals[rank];
                    crate::report::query_bioseq::check(
                        &mut self.seen,
                        subject,
                        crate::report::query_bioseq::Named::Database(&|| self.oids.oid(ordinal)),
                        (scopes.first() + query, ordinal),
                        &crate::report::query_bioseq::ReportedHsps {
                            num_ident: 1,
                            ranges: &Vec::<std::ops::Range<usize>>::new,
                            minus: false,
                        },
                        &crate::blastinput::query_batch::BatchQueries::Shown(scopes.run()),
                        run,
                        self.program,
                    )?;
                }
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:411-416
    /// LOSAT's refusals of the subjects with parsed Seq-ids of the final hit lists `hit_lists` of
    /// the call's queries, whose XML2 and JSON reports NCBI makes after it dropped the queries from
    /// its scope (`report_write::xml2_query_dropped`): what the report of the call's query `q`
    /// shows for each (`report(q)`, `report::query_bioseq::DroppedReport::hit`) where the report
    /// cannot show it (`DroppedHit::refuse`). The report's domain database
    /// (`DroppedReport::domain`) is asked only for the subjects that the scope of `q` found as a
    /// query when the call loaded them (`queries_finding`, `DroppedReport::narrowed`): the
    /// others' Bioseqs the owner of the domain loader's answers (`domain_shown`, which asks the
    /// domain database before `-db` as NCBI's scope does after the drop too) has decided for
    /// every report of the call. `Ok`: the domain loader's answers that the run checks at the end
    /// of the batch (`DroppedReport::hit_asking`, `DroppedQueries::note_hit_asks`).
    pub(super) fn refuse_dropped_hits<'r>(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        report: impl Fn(usize) -> crate::report::query_bioseq::DroppedReport<'r>,
    ) -> Result<Vec<crate::report::query_bioseq::HitAsk>> {
        let mut asks = Vec::new();
        if self.parsed.is_empty() {
            return Ok(asks);
        }
        for (query, hit_list) in hit_lists.iter().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            let report = report(query);
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for hsp_list in &hit_list.hsplist_array[..count] {
                let rank = hsp_list.oid as usize;
                if let Some(Some(subject)) = self.parsed.get(rank) {
                    let report =
                        report.narrowed(|| self.queries_finding(|| std::iter::once(query), rank));
                    let (hit, ask) = report.hit_asking(subject);
                    hit.refuse(|| self.oids.oid(self.listed.ordinals[rank]), self.program)?;
                    asks.extend(ask);
                }
            }
        }
        Ok(asks)
    }

    /// The OIDs of the subjects of ranks `ranks` (`report_prep::ReportedPrefetch::dropped_loads`, a
    /// call's loads for a batch of dropped queries; `BlastpDatabase::refuse_dropped_loads`).
    pub(super) fn loaded_oids(&self, ranks: &[usize]) -> Vec<u32> {
        ranks
            .iter()
            .map(|&rank| self.oids.oid(self.listed.ordinals[rank]).get())
            .collect()
    }

    /// Queries read without `-parse_deflines`: notes in `seen` each subject with parsed Seq-ids of
    /// the final hit lists `hit_lists` of the batch's searched queries `searched` whose Seq-align
    /// id the batch's scope finds as a generated id (`queries`,
    /// `report::query_bioseq::note_generated_find`), before `check_parsed_reports` decides the
    /// holders (`report_prep::note_generated_ids`).
    pub(super) fn note_generated_ids(
        &mut self,
        hit_lists: &[Option<BlastpHitList>],
        searched: std::ops::Range<usize>,
        queries: &crate::blastinput::query_batch::BatchQueries<'_>,
    ) {
        let crate::blastinput::query_batch::BatchQueries::Generated(generated) = queries else {
            return;
        };
        if self.own || self.parsed.is_empty() {
            return;
        }
        for query in searched {
            let Some(Some(hit_list)) = hit_lists.get(query) else {
                continue;
            };
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for hsp_list in &hit_list.hsplist_array[..count] {
                let rank = hsp_list.oid as usize;
                if let Some(Some(subject)) = self.parsed.get(rank) {
                    crate::report::query_bioseq::note_generated_find(
                        &mut self.seen,
                        subject,
                        (query, self.listed.ordinals[rank]),
                        generated,
                    );
                }
            }
        }
    }

    /// Before a walk of `refuse_ids_of_queries` over the call's batches again from its first
    /// (`FoundShown::walk_again`).
    pub(super) fn walk_again(&mut self) {
        self.seen.walk_again();
    }

    /// The query Bioseqs that NCBI's scope finds for the reported subjects (`seen`), as the
    /// reports of the call ask them (by the call's query).
    pub(super) fn seen(&self) -> crate::report::query_bioseq::FoundFrom<'_> {
        self.seen.numbered_from(self.seen_first)
    }

    /// The query Bioseq that the scope of the call's query `query` finds for the subject of rank
    /// `rank` (`seen`), whose letters and record its reports read in the subject's place (line RG
    /// item X7-2b, `report_prep::HeldLetters`), with whether it is that query's own
    /// (`FoundFrom::of_with_own`): its query-anchored section (outfmt 1 to 4) has that Bioseq on
    /// both rows (line RG item X7-3).
    pub(super) fn found_at(
        &self,
        query: usize,
        rank: usize,
    ) -> Option<(&crate::report::shown_bioseq::FoundBioseq, bool)> {
        self.found_at_in(QueryScopeSpan::Batch, query, rank)
    }

    /// [`ListedTitles::found_at`] in the notes of the scope `scope` that a report keeps
    /// (`FoundFrom::in_scope`): outfmt 5's rows of a call that keeps the run's scope apart from
    /// one batch's read the run's (decision KB-65-PERFMT, review rv2011b H1).
    pub(super) fn found_at_in(
        &self,
        scope: QueryScopeSpan,
        query: usize,
        rank: usize,
    ) -> Option<(&crate::report::shown_bioseq::FoundBioseq, bool)> {
        self.seen()
            .in_scope(scope)
            .of_with_own(query, *self.listed.ordinals.get(rank)?)
    }

    /// The Seq-align id of the subject of rank `rank` (`report::pairwise::subject_alignment_id`),
    /// which the record of a query that the scope finds for it keeps (`found_at`,
    /// `report::pairwise::found_record`).
    pub(super) fn alignment_id(
        &self,
        rank: usize,
    ) -> std::borrow::Cow<'_, crate::seqid::ParsedSeqId> {
        crate::report::pairwise::subject_alignment_id(
            &self.parsed,
            Some(&self.listed.ordinals),
            rank as u32,
        )
    }

    /// Whether the call keeps the run's scope's notes apart from one batch's
    /// (`FoundShown::keeps_scopes_apart`): its outfmt 5 then reads rows of its own
    /// (`report_prep::format_record_sets`).
    pub(super) fn keeps_scopes_apart(&self) -> bool {
        self.seen.keeps_scopes_apart()
    }

    /// The query Bioseq that the scope of the call's query `query` finds by the display id of the
    /// subject of rank `rank` only (`seen`, `FoundShown::note_described`), in the notes of the
    /// scope `scope` (`FoundFrom::in_scope`): the Bioseq whose title the subject's description
    /// line in the pairwise report writes (line RG item X7-3).
    pub(super) fn described_at(
        &self,
        scope: QueryScopeSpan,
        query: usize,
        rank: usize,
    ) -> Option<&crate::report::shown_bioseq::FoundBioseq> {
        self.seen()
            .in_scope(scope)
            .described_query(query, *self.listed.ordinals.get(rank)?)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// The record of the subject of rank `rank` whose description line in the pairwise report of
    /// the call's query `query` writes the title of the query Bioseq that the scope finds by its
    /// display id (`described_at` in the notes of `scope`): the subject's own record with that
    /// title (`ParsedSubject::set_described_as`; its id, heading, `Length=` and rows stay the
    /// subject's).
    fn described_subject(
        &self,
        scope: QueryScopeSpan,
        query: usize,
        rank: usize,
    ) -> Option<ParsedSubject> {
        let bioseq = self.described_at(scope, query, rank)?;
        Some(crate::report::pairwise::described_record(
            self.parsed.get(rank)?.as_deref()?,
            bioseq,
        ))
    }

    /// The record that the description line of the subject of rank `rank` in the pairwise report
    /// of the call's query `query` writes in place of the subject's own: the record of the query
    /// Bioseq that the scope finds by the subject's Seq-align id (`found_at`, whose record the
    /// reports write, line RG item X7-2b) or the subject's with the title of the query that its
    /// display id names (`described_subject`, X7-3).
    fn shown_query_record(&self, query: usize, rank: usize) -> Option<Arc<ParsedSubject>> {
        match self.found_at(query, rank) {
            Some((bioseq, _)) => Some(Arc::clone(&bioseq.record)),
            None => self
                .described_subject(QueryScopeSpan::Batch, query, rank)
                .map(Arc::new),
        }
    }

    /// The records that the pairwise reports write for the subjects of the final hit lists
    /// `hit_lists` whose description line shows a found query's title (`described_subject`), by
    /// (the call's query, rank), ascending, in the notes of the scope `scope` of the record set
    /// that recounts them (`report_prep::format_record_sets`). Not for a subject found by its
    /// Seq-align id (`found_at_in`, whose record the reports write) nor one whose loads give
    /// another sequence (`held`, `ReportedPrefetch::shown_records`: refused, line DBID hr2dl D-6).
    /// Empty where no description line shows one.
    pub(super) fn described_records(
        &self,
        scope: QueryScopeSpan,
        hit_lists: &[Option<BlastpHitList>],
        held: &[(usize, crate::report::shown_bioseq::ShownBioseq)],
    ) -> Vec<crate::report::pairwise::FoundRecord> {
        if !self.seen().in_scope(scope).describes_any() {
            return Vec::new();
        }
        let mut records = Vec::new();
        for (query, hit_list) in hit_lists.iter().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for hsp_list in &hit_list.hsplist_array[..count] {
                let Some(rank) = hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize) else {
                    continue;
                };
                if held.iter().any(|&(held_rank, _)| held_rank == rank)
                    || self.found_at_in(scope, query, rank).is_some()
                {
                    continue;
                }
                if let Some(record) = self.described_subject(scope, query, rank) {
                    records.push(((query as u32, rank as u32), Arc::new(record)));
                }
            }
        }
        records.sort_unstable_by_key(|&(pair, _)| pair);
        records.dedup_by_key(|&mut (pair, _)| pair);
        records
    }

    /// The subjects that the call's one walk leaves out of its loads
    /// (`report::db_subject::CallReads::found`), by report and rank: those of the final hit lists
    /// `hit_lists` (in the order of the reports) and of each report's further prefetched subjects
    /// (`prefetched`, psiblast's traceback hit lists beyond `-max_target_seqs`) whose Seq-align id
    /// the scope of the report's query finds as a query (`seen`, `FoundFrom::hides_ordinal`).
    /// Empty where no reported subject is found.
    pub(super) fn found_keys(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        prefetched: &[Vec<usize>],
    ) -> std::collections::HashSet<(usize, usize)> {
        let seen = self.seen();
        let mut found = std::collections::HashSet::new();
        if !seen.any() {
            return found;
        }
        for (query, rank) in Self::walked_subjects(hit_lists, prefetched) {
            let ordinal = self.listed.ordinals[rank];
            if seen.hides_ordinal([query], ordinal) {
                found.insert((query, rank));
            }
        }
        found
    }

    /// The subjects of the call's one walk, by report and rank: those of the final hit lists
    /// `hit_lists` (in the order of the reports) and each report's further prefetched subjects
    /// (`prefetched`), of which `found_keys` and `report_prep::DomainRecords::of` take those that
    /// another place than `-db`'s loader gives out of the walk's loads.
    pub(super) fn walked_subjects<'h>(
        hit_lists: &'h [Option<BlastpHitList>],
        prefetched: &'h [Vec<usize>],
    ) -> impl Iterator<Item = (usize, usize)> + 'h {
        hit_lists
            .iter()
            .enumerate()
            .flat_map(move |(query, hit_list)| {
                let reported = hit_list.iter().flat_map(|hit_list| {
                    hit_list.hsplist_array
                        [..hit_list.hsplist_count.min(hit_list.hsplist_array.len())]
                        .iter()
                        .filter_map(|hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize))
                });
                let further = prefetched.get(query).into_iter().flatten().copied();
                reported.chain(further).map(move |rank| (query, rank))
            })
    }

    /// The query Bioseqs noted so far (`seen`, `seen_first`), which `blast_engine::call_share`
    /// gives back (`restore_seen`) after it asks the call's finds before the call's own steps do.
    pub(super) fn seen_state(&self) -> (crate::report::query_bioseq::FoundShown, usize) {
        (self.seen.clone(), self.seen_first)
    }

    /// The run's first reports noted so far (`query_bioseq::FirstReports`, `seen`'s), which
    /// `blast_engine::resolve_seen_queries` gives the run's next call.
    pub(super) fn first_reports(&self) -> &crate::report::query_bioseq::FirstReports {
        self.seen.first_reports()
    }

    /// Takes the run's first reports noted by its calls before (`first_reports`).
    pub(super) fn with_first_reports(
        &mut self,
        first_reports: crate::report::query_bioseq::FirstReports,
    ) {
        self.seen.with_first_reports(first_reports);
    }

    /// Puts back the query Bioseqs noted before (`seen_state`).
    pub(super) fn restore_seen(
        &mut self,
        (seen, seen_first): (crate::report::query_bioseq::FoundShown, usize),
    ) {
        self.seen = seen;
        self.seen_first = seen_first;
    }

    /// The subjects with parsed Seq-ids that the call's prefetch loads from `-db` with the
    /// subjects of its batch's other calls (`report::db_subject::CallReads::batch_pass`): every
    /// subject of the hit lists `hit_lists` (all the Seq-aligns of the call's results, as
    /// `walked_subjects` takes them) but those that the scope finds as a query (`found`, by query
    /// and rank, `found_keys`) or in the domain database (`domain`, by rank,
    /// `report_prep::DomainRecords::of`), once each, by ordinal id, without `skip`'s.
    pub(super) fn pass_subjects(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        (found, domain): (
            &std::collections::HashSet<(usize, usize)>,
            &dyn Fn(usize) -> bool,
        ),
        skip: &mut std::collections::HashSet<u32>,
    ) -> Vec<crate::report::db_subject::PassSubject> {
        Self::walked_subjects(hit_lists, &[])
            .filter(|&(query, rank)| !found.contains(&(query, rank)) && !domain(rank))
            .filter_map(|(_, rank)| {
                let subject = self.parsed.get(rank)?.as_ref()?;
                let ordinal = self.listed.ordinals[rank];
                skip.insert(ordinal).then(|| (ordinal, Arc::clone(subject)))
            })
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
    /// deltablast's `-show_domain_hits` where `-rpsdb` is not `-db` (`DeltaRun::scope_domain`):
    /// NCBI's scope asks the domain database's BLAST database data loader (priority 9) before
    /// `-db`'s (10) for each subject's Seq-align id. That loader serves the sequence that the
    /// domain database's lookup of the id gives (`SeqidLookup::seqid_to_oid`) only where one of
    /// that sequence's ids compares equal to it (`x_GetOid`, `shared::loader_keeps_header`: no
    /// local form of a content label counts; probes `pl` and `pll` of review 1 of line DBID item
    /// dlz), and where the Bioseq it builds of the line that holds the id or its local form holds
    /// the id (probes `dg2.*` of review 2); else the scope asks `-db`'s (after the domain load's
    /// taxonomy lookup). Where it serves it, every report that reads the
    /// subject's Bioseq writes that domain sequence's (ids, title, taxid, length and letters at
    /// the Seq-align's coordinates; `report_prep::HeldLetters`) and `-db`'s loader is never asked
    /// for the id (`report::db_subject::CallReads::found`). Returns those subjects of the final
    /// hit lists `hit_lists`, of the further prefetched subjects `prefetched` (psiblast's, by
    /// report) and of the PSSMs' reads `after` (by report, `ListedTitles::pssm_holds`, which read
    /// the domain sequence's letters), by rank, with the domain sequence's record (`ShownBioseq`
    /// of the domain database's sequence, `shared::parsed_record` of its lines as NCBI's loader
    /// reads them, `shared::bioseq_lines`), and apart those without parsed Seq-ids that the
    /// loader serves a sequence without them for (`OrdinalShown`). A subject without parsed
    /// Seq-ids is looked up by its `gnl|BL_ORD_ID|<OID>`, which the lookup gives as the domain
    /// sequence of that OID (probes `pz`, `pzc`, `pzn` of item dlz), served where that sequence
    /// has no parsed Seq-ids either (probe `nn` of item dlz fix 1: NCBI shows the domain sequence
    /// in the subject's place); so is a parsed `gnl|BL_ORD_ID|n` of a subject, served as the
    /// domain sequence of OID `n` where that has no parsed Seq-ids (line RG-KB item 12i-b, rows
    /// `db.dlz.pbo.*`). LOSAT refuses by name where
    /// the domain database's lookup does not answer as NCBI's (its files do not open, the lookup
    /// fails), where none of the definition lines of the sequence it serves holds the id or its
    /// local form (its build throws, `LoaderShown::Throws`, and the scope asks no further) and
    /// the subject's own load by `-db`'s loader does not throw alike
    /// (`ParsedSubject::bioseq_load_throws`: NCBI writes the catch, and its prefetch stops, where
    /// LOSAT's model of the subject's load is `-db`'s; where it throws alike, the catch is that of
    /// the own load, which the subject's record writes), where the subject has no parsed Seq-ids
    /// and that sequence has (`loader_shown`), where a stored title of
    /// the two holds a byte outside ' ' to '~' for a subject without them (`ordinal_shown`), where
    /// a header that the loader or its lookup's version check reads holds a UTF8String and the run
    /// has not posted NCBI's warning of one (`main`'s or the domain database's
    /// `SeqDb::utf8_posted`; NCBI's read of it posts it, probe `u8b`), and where the scope of one query that reports or reads the subject finds a
    /// query for the id and that of another does not (`queries_finding`). A subject that the
    /// scope of every query reporting or reading it finds as a query is the query's
    /// (`found_keys`). Each subject that a loader answers is an ask of the run's `answers`
    /// (`LoaderAnswers`), refused where one of its handle shows another sequence
    /// (`joined_ask`); the batch's prefetch (`batch_prefetch`, where it runs and does not fail)
    /// asks for the subjects of the reports and the further prefetched ones before the PSSMs'
    /// reads, and where it runs, or a PSSM reads the subject, the batch's scope asks for it
    /// whatever the formats (`LoaderAsk::batch_load`), a PSSM's read reading the answer there
    /// (`LoaderAsk::pssm_read`); `last_report`, whether the reports are the batch's last
    /// (`LoaderAsk::last_report`). The report call's (`report_prep::call_domain_records`), the
    /// one that records the call's asks; the batch's prefetch pass asks the same walk without them
    /// (`domain_served`).
    /// The OIDs of the domain database sequences that the loader loads for those subjects with
    /// parsed Seq-ids (`loader_shown`) go to `loads`.
    pub(super) fn domain_shown(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        (prefetched, after): (&[Vec<usize>], &[Vec<usize>]),
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
        loads: &mut Vec<u32>,
        (answers, batch_prefetch): (&std::sync::Mutex<LoaderAnswers>, &shared::BatchPrefetch),
        last_report: bool,
    ) -> Result<DomainShown> {
        let mut answers = answers.lock().expect("deltablast's loader answers");
        let batch_prefetches =
            (0..hit_lists.len()).all(|query| !batch_prefetch.loads_one_by_one(query));
        let prefetch_runs = prefetch_runs(batch_prefetch, hit_lists.len());
        self.domain_walk(
            hit_lists,
            (prefetched, after),
            (domain, main),
            loads,
            |answer| {
                let mut served = true;
                let (ordinal, line) = match answer.served {
                    Some(LoaderShown::Bioseq(bioseq)) => {
                        (bioseq.ordinal(), bioseq.record.bioseq_line())
                    }
                    Some(LoaderShown::Ordinal(sequence)) => (sequence.ordinal, 0),
                    // The `Hit` is written as the catch of the load, no sequence's ask.
                    Some(LoaderShown::Throws) => {
                        return self.refuse_held_catch(
                            answers.holder_reads(UnloadedHit::MainThrown, prefetch_runs),
                            (answer.rank, answer.id),
                            (domain, main),
                            CaughtLoad::Reported,
                        )
                    }
                    // `-db`'s loader is asked, whose load of the id throws: the same catch; or gives
                    // no sequence either, so that the `Hit` is written as a missing one.
                    None => {
                        let subject = self.parsed.get(answer.rank).and_then(Option::as_ref);
                        let unloaded = subject.and_then(|subject| Self::unloaded(subject));
                        served = unloaded.is_none();
                        if let Some((hit, load)) = unloaded {
                            self.refuse_held_catch(
                                answers.holder_reads(hit, prefetch_runs),
                                (answer.rank, answer.id),
                                (domain, main),
                                load,
                            )?;
                        }
                        // The sequence that the reports show: another one that the lookup gives (its
                        // line is not asked for: taken as the first), else the subject's own.
                        match subject.and_then(|subject| subject.lookup_holder()) {
                            Some(holder) => (holder.ordinal(), 0),
                            None => (
                                self.listed.ordinals[answer.rank],
                                subject.map_or(0, |subject| subject.bioseq_line()),
                            ),
                        }
                    }
                };
                let ask = LoaderAsk {
                    section: false,
                    domain: answer.served.is_some(),
                    ordinal,
                    line: line as u32,
                    served,
                    prefetched: batch_prefetches && !answer.read_after,
                    batch_load: prefetch_runs || answer.pssm_read,
                    pssm_read: answer.pssm_read,
                    last_report,
                };
                // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
                // The load registers the ids of every line of the domain sequence (`RegisterIds`),
                // as `-db`'s does at `section_shown`; the Bioseq holds its own line's.
                let every_line =
                    (answers.holder_reads(UnloadedHit::MainMissing, prefetch_runs)).is_some();
                let record = match answer.served {
                    Some(LoaderShown::Bioseq(bioseq)) => Some(&bioseq.record),
                    _ => None,
                };
                let line = record.map_or(&[][..], |record| record.bioseq_defline().ids.as_slice());
                let held = (record.into_iter())
                    .flat_map(|record| held_ids(record.defline_set(), line, every_line));
                let described = answers.describes.1;
                let bioseqs = record.into_iter().flat_map(|record| {
                    let shown = record.display_other_id().filter(|_| described);
                    bioseq_ids(record.defline_set(), line, shown)
                });
                let asked = (answer.rank, (answer.id, bioseqs, held), ask);
                self.joined_ask(&mut answers, asked, (domain, main))
            },
        )
    }

    /// How `-db`'s loader, asked where the domain database's serves no sequence for a main report's
    /// subject, gives no sequence for it either: its load of the id throws, the same catch, or it
    /// finds none; `None` where it serves one.
    fn unloaded(
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> Option<(UnloadedHit, CaughtLoad)> {
        if subject.bioseq_load_throws() {
            Some((UnloadedHit::MainThrown, CaughtLoad::Reported))
        } else if subject.load_throws_by_id() {
            Some((UnloadedHit::MainThrown, CaughtLoad::DomainAlone))
        } else if subject.scope_finds_none() {
            Some((UnloadedHit::MainMissing, CaughtLoad::Reported))
        } else if subject.empty_handle() {
            Some((UnloadedHit::MainMissing, CaughtLoad::DomainAlone))
        } else {
            None
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
    /// deltablast's `-show_domain_hits` where `-rpsdb` is not `-db`: what the scope's load of the
    /// Seq-align id of each subject whose load from `-db` throws
    /// (`ParsedSubject::load_throws_by_id`) does, NCBI's scope asking the domain database's
    /// loader first. Where that loader serves a sequence, `-db`'s load is never made and nothing
    /// throws (`ParsedSubject::loaded_by_domain`); where that loader's own lookup or load throws,
    /// the scope asks no other, and its throw is the subject's
    /// (`ParsedSubject::thrown_by_domain`, where it is not the same one as `-db`'s); else
    /// `-db`'s throw stays, and where the domain database's lookup gives a sequence that its
    /// loader does not serve, the length read by the id succeeds
    /// (`ParsedSubject::length_by_domain`). Made once, where the titles are read, so that the
    /// batch's prefetch (`prefetch_stop`), the reports' loads (`HitLoads`) and the find
    /// of a later batch's query (`query_bioseq::check`) all read the one answer; it is asked as
    /// if the run had posted NCBI's warning of a UTF8String header, on which the answer does not
    /// depend, so that it stays the one that `domain_shown` gets after the post (a post that is
    /// still due there or at the prefetch's stop is refused: `loader_shown`,
    /// `refuse_unposted_stop`). A lookup whose files do not open, a header that cannot be read
    /// and a find that LOSAT cannot tell throw nothing here, so that `domain_shown` refuses them.
    pub(super) fn note_domain_loads(&mut self, domain: &BlastpDatabase) {
        use crate::report::db_subject::{FoundInstead, LookupFailure};
        use shared::LoaderOid;
        let db = domain.seqdb();
        let mut lookup = None;
        let shown = &mut self.shown;
        // The changed copy of a subject's record in its place, and its title by rank, the same
        // text, of that copy: nothing keeps the record before.
        let mut put = |rank: usize, place: &mut Arc<ParsedSubject>, changed: ParsedSubject| {
            *place = Arc::new(changed);
            if let ListedShown::Lean(titles) = &mut *shown {
                titles[rank] = SubjectTitle::from(&*place);
            }
        };
        for (rank, subject) in self.parsed.iter_mut().enumerate() {
            let Some(subject) = subject else {
                continue;
            };
            if !subject.load_throws_by_id() {
                continue;
            }
            let Ok(lookup) = lookup.get_or_insert_with(|| db.seqid_lookup()) else {
                let changed = subject.loaded_by_domain();
                put(rank, subject, changed);
                continue;
            };
            let answer = {
                let loader_id = subject.loader_id();
                let id = subject.alignment_id();
                match shared::loader_oid(db, lookup, id, &loader_id, true) {
                    Ok(LoaderOid::NotFound) => continue,
                    Ok(LoaderOid::NotKept) => subject.length_by_domain(),
                    Ok(LoaderOid::LookupFails(error)) => {
                        let found = match lookup.throws_on_id(id) {
                            Some(exception) => FoundInstead::ThrowsOnId(exception),
                            None => FoundInstead::Failed(LookupFailure::of_error(&error)),
                        };
                        if subject.found() == Some(&found) {
                            continue;
                        }
                        subject.thrown_by_domain(Some(found))
                    }
                    Ok(LoaderOid::Kept(kept)) => {
                        match kept.header.into_bioseq(db, kept.ordinal, &loader_id) {
                            Ok((_, read)) if read.throws => {
                                if subject.bioseq_load_throws() {
                                    continue;
                                }
                                subject.thrown_by_domain(None)
                            }
                            Ok((_, read)) if read.sure().is_some_and(|read| !read.bioseq) => {
                                subject.length_by_domain()
                            }
                            Ok(_) | Err(_) => subject.loaded_by_domain(),
                        }
                    }
                    Ok(LoaderOid::LookupUtf8(_) | LoaderOid::HeaderUtf8(_)) | Err(_) => {
                        subject.loaded_by_domain()
                    }
                }
            };
            put(rank, subject, answer);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:397-414
    /// LOSAT's refusal where the prefetch of a batch of the subjects of ranks `ranks` stops the
    /// run (`prefetch_stop`) and the domain database's loader (`-show_domain_hits`), which NCBI's
    /// scope asks first, reads a header that holds a UTF8String for one of them while the run has
    /// not posted NCBI's warning of it: NCBI posts it there, before its error, and LOSAT models
    /// no post of that loader (`loader_shown` refuses the same where the batch goes on). The
    /// domain database shares `-db`'s state of that warning (`SeqDb::share_utf8_post_of`).
    pub(super) fn refuse_unposted_stop(
        &self,
        ranks: impl IntoIterator<Item = usize>,
        domain: &BlastpDatabase,
    ) -> Result<()> {
        use shared::LoaderOid;
        let db = domain.seqdb();
        if db.utf8_posted() {
            return Ok(());
        }
        let Ok(lookup) = db.seqid_lookup() else {
            return Ok(());
        };
        for rank in ranks {
            let Some(subject) = self.parsed_subject(rank) else {
                continue;
            };
            let id = subject.alignment_id();
            if let Ok(LoaderOid::LookupUtf8(_) | LoaderOid::HeaderUtf8(_)) =
                shared::loader_oid(db, &lookup, id, &subject.loader_id(), false)
            {
                return Err(shared::parsed_refusal(
                    self.oid(rank),
                    "has a Seq-align id for which the domain database (-rpsdb) reads a header \
                     that holds a UTF8String, whose warning NCBI BLAST+ posts before its prefetch \
                     stops with a BLAST Database error (deltablast -show_domain_hits)",
                    self.program,
                ));
            }
        }
        Ok(())
    }

    /// `domain_shown`'s subjects without its asks of the run's `LoaderAnswers`, for the batch's
    /// prefetch pass (`blast_engine::call_share`), which leaves the subjects of a later call of
    /// the batch that the domain loader serves out of `-db`'s pass before that call's report asks
    /// for them (`domain_shown`, which records each ask once, in the run's order). NCBI's one
    /// prefetch of the batch (`BlastFormatter_PreFetchSequenceData`, `LoadSequencesToScope` of
    /// every Seq-align id of the batch's results) is the load that those asks already hold
    /// (`LoaderAsk::prefetched`, `LoaderAsk::batch_load`), so the pass records none. What a loader
    /// serves for an id is that loader's own answer (`loader_shown`), not the run's asks', so the
    /// pass gives for its ranks the split of the report call; where NCBI's scope shows another
    /// sequence for a handle after an earlier ask of the run, of this batch or an earlier one (the
    /// domain loader's kept sequences, the other ids of a domain Bioseq that it loaded), the
    /// report call refuses (`joined_ask`), and no ask of a later batch changes what an earlier
    /// batch's pass gives.
    pub(super) fn domain_served(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        (prefetched, after): (&[Vec<usize>], &[Vec<usize>]),
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
    ) -> Result<DomainShown> {
        // The call's own step records the domain loader's loads
        // (`report_prep::call_domain_records`).
        let loads = &mut Vec::new();
        self.domain_walk(
            hit_lists,
            (prefetched, after),
            (domain, main),
            loads,
            |_| Ok(()),
        )
    }

    /// The walk of `domain_shown` and `domain_served` (the rules at `domain_shown`): gives each
    /// subject that a loader answers to `answered` (`DomainAnswer`) right after that loader's
    /// answer, before the next subject's, so a refusal of `answered` comes where the walk makes
    /// it.
    fn domain_walk(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        (prefetched, after): (&[Vec<usize>], &[Vec<usize>]),
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
        loads: &mut Vec<u32>,
        mut answered: impl FnMut(DomainAnswer<'_>) -> Result<()>,
    ) -> Result<DomainShown> {
        let mut shown = Vec::new();
        let mut ordinals = Vec::new();
        let mut ranks = Self::reported(hit_lists);
        ranks.extend(prefetched.iter().flatten().copied());
        // The ranks that a PSSM reads, and those of them that no report or prefetch reaches.
        let pssm_read: std::collections::BTreeSet<usize> =
            after.iter().flatten().copied().collect();
        let read_after: std::collections::BTreeSet<usize> = (pssm_read.iter().copied())
            .filter(|rank| !ranks.contains(rank))
            .collect();
        ranks.extend(&read_after);
        let db = domain.seqdb();
        // NCBI's warning of a UTF8String header is posted once per process
        // (`SeqDb::take_utf8_post`, whose state the domain database shares with `-db`,
        // `SeqDb::share_utf8_post_of`): once the run has posted it, the domain loader's load of
        // such a header posts nothing (probe `u8a` of line DBID item dlz, a domain hit whose
        // header the domain search read first).
        let utf8_posted = db.utf8_posted();
        let refuse = |rank: usize, reason: &str| {
            shared::parsed_refusal(
                self.oid(rank),
                &format!(
                    "{reason} (deltablast -show_domain_hits: NCBI BLAST+ asks the domain \
                     database (-rpsdb) for a reported sequence's Seq-align id before -db)"
                ),
                self.program,
            )
        };
        // The queries come first (step 0 of line RG item X7-2a-2; probe `pzx.f0nopd` of item
        // dlz, a generated `lcl|Query_1`): a subject that the scope of every query reporting it
        // finds as a query is the query's (`found_keys`), and the domain loader is not asked.
        // Where only some of them find it, its Bioseq differs by query, which one record cannot
        // carry. The queries of each subject are gathered once, and only where the scope finds
        // a subject as a query at all (`queries_finding` asks for them; review 1 of item dlz, S5).
        let by_rank = std::cell::OnceCell::new();
        let by_rank = &by_rank;
        let queries_of = move |rank: usize| {
            by_rank
                .get_or_init(|| Self::queries_by_rank(hit_lists, prefetched, after))
                .get(&rank)
                .map_or(&[][..], Vec::as_slice)
                .iter()
                .copied()
        };
        let mut lookup = None;
        // The loads of shown sequences that fault, with their ranks (S3, below).
        let mut faults: Vec<(usize, anyhow::Error)> = Vec::new();
        for rank in ranks {
            let subject = self.parsed.get(rank).and_then(Option::as_ref);
            match self.queries_finding(|| queries_of(rank), rank) {
                Some(true) => continue,
                Some(false) => {
                    return Err(refuse(
                        rank,
                        "has a Seq-align id that the scope of one query that reports or reads it \
                         finds as a query, and that of another in the domain database",
                    ))
                }
                None => {}
            }
            let lookup = match &lookup {
                Some(lookup) => lookup,
                None => lookup.insert(db.seqid_lookup().map_err(|_| {
                    refuse(rank, "is not looked up as NCBI's: the lookup files of the domain database do not open")
                })?),
            };
            // A subject without parsed Seq-ids is asked for by its `gnl|BL_ORD_ID|<OID>`; a rank
            // without a parsed subject whose header has parsed Seq-ids (none that the reports
            // read) stays `-db`'s.
            let ordinal_id;
            let id = match subject {
                Some(subject) => subject.alignment_id(),
                None => {
                    let ordinal = self.listed.ordinals[rank];
                    if !matches!(
                        main.seqdb().read_header(ordinal),
                        Ok(crate::seqdb::SequenceHeader::Ordinal(_))
                    ) {
                        continue;
                    }
                    ordinal_id = shared::ordinal_seqid(main.seqdb(), ordinal);
                    &ordinal_id
                }
            };
            let loader = (
                domain,
                lookup,
                utf8_posted,
                ("the domain database", "domain sequence"),
            );
            let served = self.loader_shown(
                loader,
                (rank, subject, id),
                &refuse,
                &mut faults,
                Some(&mut *loads),
            )?;
            // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
            // The domain loader's build throws, which ends the scope's walk there: where the
            // subject's own load by `-db`'s loader throws alike (the same exception of the same
            // build, `ParsedSubject::bioseq_load_throws`), every format's catch of the walk is
            // that of the own load, which the subject's record writes (its length the domain
            // database's first, `ParsedSubject::caught_length`); `answered` then refuses it where
            // another sequence holds the id (`refuse_held_catch`), as it does where the domain
            // loader serves nothing and `-db`'s load throws. Else it is refused below.
            if !matches!(served, Some(LoaderShown::Throws))
                || subject.is_some_and(|subject| subject.bioseq_load_throws())
            {
                answered(DomainAnswer {
                    rank,
                    id,
                    served: served.as_ref(),
                    pssm_read: pssm_read.contains(&rank),
                    read_after: read_after.contains(&rank),
                })?;
            }
            match served {
                Some(LoaderShown::Bioseq(bioseq)) => shown.push((rank, bioseq)),
                Some(LoaderShown::Ordinal(sequence)) => ordinals.push((rank, sequence)),
                Some(LoaderShown::Throws)
                    if subject.is_some_and(|subject| subject.bioseq_load_throws()) => {}
                Some(LoaderShown::Throws) => {
                    return Err(refuse(
                        rank,
                        &Self::loader_throws_reason("the domain database"),
                    ))
                }
                None => {}
            }
        }
        if !faults.is_empty() {
            // The fault of the first query batch whose loads reach a faulting sequence (each
            // query's batch is the one its first query reaching it names, `of_batch`), the first
            // of the walk in that batch.
            let (query, error) = faults
                .into_iter()
                .map(|(rank, error)| (queries_of(rank).next().unwrap_or(0), error))
                .min_by_key(|&(query, _)| query)
                .expect("a fault");
            return Err(shared::batch_loads_error(query, error));
        }
        Ok((shown, ordinals))
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-378
    /// deltablast's `-show_domain_hits`, a domain section (whose subjects, `self`, are the domain
    /// database's) where the scope has a domain loader of its own (`DeltaRun::scope_domain`): NCBI
    /// formats the domain search's results with the main search's scope, which asks the domain
    /// database's loader (priority 9) and then `-db`'s (10) for each subject's Seq-align id, as for
    /// the main report's subjects (`domain_shown`, the other direction of one rule). Where the
    /// domain loader serves no Bioseq for the id (`shared::scope_bioseq`: the lookup finds
    /// nothing, the loader does not keep what it gives, or the Bioseq it builds does not hold the
    /// id; not a load that throws, a lookup that fails or throws, or a giim id, which no handle
    /// takes again), the scope asks `-db`'s loader (`loader_shown`), and where that serves one,
    /// every report that reads the subject's Bioseq writes that `-db` sequence's (ids, title,
    /// taxid, length and letters at the Seq-align's coordinates; probe `dg.f6c` of review 2 of item
    /// dlz: the domain hit `gi|777` of `lcl|777 ^A gi|777` is `-db`'s `gi|777`). Returns those
    /// subjects of the section's hit lists `hit_lists`, by rank, with `-db`'s sequence's record
    /// (`domain`, the domain database; `main`, `-db`). A subject that the scope of every query
    /// reporting it finds as a query is the query's; LOSAT refuses by name where only some do,
    /// and where `-db`'s lookup does not answer as NCBI's (`loader_shown`). Where `-db`'s load of
    /// the id throws (`LoaderShown::Throws`), the subject stays the domain database's, nothing
    /// shown, its rank returned with the caught ones (`SectionShown`), where NCBI's run of each
    /// format of the call alone goes on after it and the batch's prefetch in none of those runs
    /// loads the id (`throw_caught`: `batch_prefetch`; `prefetch_scope` gives the
    /// query records of the batch's scope at its prefetch, asked once and only where a prefetch
    /// runs); LOSAT refuses it otherwise
    /// (`loader_throws_reason`), and where another sequence of either database holds the id, which
    /// NCBI's scope shows once the run has loaded it (`refuse_held_catch`; NCBI BLAST+ 2.17.0 with
    /// `pdbdualdomh`: the row `qdn pdb|1AB1|A 220 2.14e-150` where the first query's section
    /// loaded that sequence, rc 0). The same refusal holds for a subject that neither database
    /// serves (that row again with `-db` `dlz/pg`, which does not hold the id), and, of the domain
    /// database's sequences alone, for one whose load by the domain loader throws (that row with
    /// `pdbdomkh` and `-num_iterations 2`), and, of `-db`'s alone, for one that `-db` serves
    /// (`CaughtLoad::MainServed`). Each hit that a loader answers is an ask of the run's
    /// `answers` (`LoaderAnswers`), refused where one of its handle shows another sequence
    /// (`joined_ask`; with every id of a `-db` sequence that the hit's load loads), where the
    /// section's prefetch (`batch_prefetch`) runs a load of the batch
    /// (`LoaderAsk::batch_load`); `last_report`, whether the section is part of the batch's last
    /// report (`LoaderAsk::last_report`).
    /// The OIDs of the domain database sequences whose blobs the domain loader reads for the
    /// subjects with parsed Seq-ids (`shared::ScopeBioseq::taxonomy`, a giim id's too) go to
    /// `loads`: not those of a subject that the scope of every query reporting it finds as a
    /// query, for which the scope asks no loader.
    pub(super) fn section_shown(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
        loads: &mut Vec<u32>,
        (answers, batch_prefetch): (&std::sync::Mutex<LoaderAnswers>, &shared::BatchPrefetch),
        (last_report, prefetch_scope): (bool, &dyn Fn() -> crate::seqid::relation::QueryIndex),
    ) -> Result<SectionShown> {
        let mut answers = answers.lock().expect("deltablast's loader answers");
        let batch_load = prefetch_runs(batch_prefetch, hit_lists.len());
        // NCBI's run of each format of the call alone goes on after the `Hit` whose load throws
        // (`LoaderAnswers::catch_sections`; `throw_caught`, below).
        let catches = answers.section_catch;
        let reads = answers.holder_reads(UnloadedHit::Section, batch_load);
        let held_at_prefetch = std::cell::OnceCell::new();
        let mut shown = Vec::new();
        let mut caught = Vec::new();
        // Of both databases (`SeqDb::share_utf8_post_of`).
        let utf8_posted = domain.seqdb().utf8_posted();
        let refuse = |rank: usize, reason: &str| {
            shared::parsed_refusal(
                self.oid(rank),
                &format!(
                    "{reason} (deltablast -show_domain_hits: NCBI BLAST+ asks -db for the \
                     Seq-align id of a domain hit for which the domain database (-rpsdb) serves no \
                     sequence)"
                ),
                self.program,
            )
        };
        let by_rank = std::cell::OnceCell::new();
        let mut lookup = None;
        let mut faults: Vec<(usize, anyhow::Error)> = Vec::new();
        for rank in Self::reported(hit_lists) {
            // A subject without parsed Seq-ids: the load of its `gnl|BL_ORD_ID|<OID>` registers
            // that id alone, which the domain loader's lookup gives that sequence for anyway.
            let Some(subject) = self.parsed.get(rank).and_then(Option::as_ref) else {
                continue;
            };
            let queries_of = || {
                by_rank
                    .get_or_init(|| Self::queries_by_rank(hit_lists, &[], &[]))
                    .get(&rank)
                    .map_or(&[][..], Vec::as_slice)
                    .iter()
                    .copied()
            };
            // The queries come first, as in `domain_shown`: a subject that the scope of every
            // query reporting it finds as a query is the query's, and the scope asks no loader
            // for it, so the domain loader neither reads nor registers its blob (`loads`) and
            // answers no ask (review 1 of PS-FQBO3-L, R1-10: `-parse_deflines` of
            // `gb|BB000001.1|` with the letters of the domain database's sequence of that id, then
            // `lcl|AB000001`, which another id of that sequence matches, `-outfmt 15`: NCBI BLAST+
            // 2.17.0 writes the first query's domain `Hit` as that query and the second query, its
            // load never made, by its Seq-loc id, rc 0). Where only some of them find it, the
            // others' scopes ask the domain loader.
            let found = self.queries_finding(queries_of, rank);
            if found == Some(true) {
                continue;
            }
            let ordinal = self.listed.ordinals[rank];
            let read = shared::scope_bioseq(domain.seqdb(), ordinal, subject, self.program)?;
            // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
            // The domain loader's load of the blob registers its ids, where its build does not
            // throw (`DroppedQueries::note_domain_loads`).
            if let Some(blob) = read.taxonomy() {
                loads.push(domain.seqdb().oid(blob).get());
            }
            if matches!(subject.alignment_id(), crate::seqid::ParsedSeqId::Giim(_))
                || matches!(
                    subject.found(),
                    Some(
                        crate::report::db_subject::FoundInstead::Failed(_)
                            | crate::report::db_subject::FoundInstead::ThrowsOnId(_)
                    )
                )
            {
                continue;
            }
            // The Bioseq that the domain loader serves: the hit's own, or another sequence's
            // that the lookup gives first and the loader keeps (`FoundInstead::Sequence`), with
            // that sequence's ids, as `domain_shown` records the sequence that it serves (review
            // 1 of line DBID item dlzpdb, S2).
            if let Some(served) = read.letters() {
                let other;
                let (set, line, ids, shown) = match served == ordinal {
                    true => (
                        subject.defline_set(),
                        subject.bioseq_line(),
                        subject.bioseq_defline().ids.as_slice(),
                        subject.display_other_id(),
                    ),
                    false => {
                        other = domain
                            .seqdb()
                            .defline_set(served)
                            .map_err(|error| shared::database_error(error, self.program))?;
                        let (line, ids) = served_bioseq_ids(&other, &subject.loader_id());
                        (&other, line, ids, subject.display_other_id_in(&other))
                    }
                };
                // The load registers the ids of every line, as `-db`'s does below.
                let every_line = answers
                    .holder_reads(UnloadedHit::MainMissing, batch_load)
                    .is_some();
                let held = held_ids(set, ids, every_line);
                let bioseqs = bioseq_ids(set, ids, shown.filter(|_| answers.describes.0));
                let ask = LoaderAsk {
                    section: true,
                    domain: true,
                    ordinal: served,
                    line: line as u32,
                    served: true,
                    prefetched: false,
                    batch_load,
                    pssm_read: false,
                    last_report,
                };
                let id = subject.alignment_id();
                self.joined_ask(
                    &mut answers,
                    (rank, (id, bioseqs, held), ask),
                    (domain, main),
                )?;
            }
            // The domain loader's build throws, which ends the scope's walk there: `-db`'s loader
            // is not asked, and the subject's own record writes the catch.
            if read.throws {
                self.refuse_held_catch(
                    reads,
                    (rank, subject.alignment_id()),
                    (domain, main),
                    CaughtLoad::DomainAlone,
                )?;
            }
            if read.bioseq || read.throws {
                continue;
            }
            if found == Some(false) {
                return Err(refuse(
                    rank,
                    "has a Seq-align id that the scope of one query that reports it finds as a \
                     query, and that of another in -db",
                ));
            }
            let lookup = match &lookup {
                Some(lookup) => lookup,
                None => lookup.insert(main.seqdb().seqid_lookup().map_err(|_| {
                    refuse(
                        rank,
                        "is not looked up as NCBI's: the lookup files of -db do not open",
                    )
                })?),
            };
            let loader = (main, lookup, utf8_posted, ("-db", "-db sequence"));
            let id = subject.alignment_id();
            // A subject with parsed Seq-ids: never a sequence without them (`loader_shown`). The
            // loads of `-db`'s loader are not the domain loader's.
            let mut main_loads = Vec::new();
            let served = self.loader_shown(
                loader,
                (rank, Some(subject), id),
                &refuse,
                &mut faults,
                Some(&mut main_loads),
            )?;
            // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
            // The load registers every id of the sequence (`RegisterIds`), which `-db`'s loader
            // then gives for a `-db` subject of such an id, whatever its lookup gives: the main
            // reports' walk knows no load of a domain section. Where nothing of the run shows what
            // a load of a `-db` subject gives, no id but the asked one counts.
            if let Some(&oid) = main_loads.first() {
                let ordinal = main.seqdb().ordinal_of(oid);
                let set = (main.seqdb().defline_set(ordinal))
                    .map_err(|error| shared::database_error(error, self.program))?;
                let record = match &served {
                    Some(LoaderShown::Bioseq(bioseq)) => Some(&bioseq.record),
                    _ => None,
                };
                let ask = LoaderAsk {
                    section: true,
                    domain: false,
                    ordinal,
                    line: record.map_or(0, |record| record.bioseq_line() as u32),
                    served: record.is_some(),
                    prefetched: false,
                    batch_load,
                    pssm_read: false,
                    last_report,
                };
                let reads = answers.holder_reads(UnloadedHit::MainMissing, batch_load);
                let held = set.ids().filter(|_| reads.is_some());
                let described = answers.describes.0;
                let bioseqs = (record.filter(|_| reads.is_some()).into_iter()).flat_map(|record| {
                    let shown = record.display_other_id().filter(|_| described);
                    bioseq_ids(record.defline_set(), &record.bioseq_defline().ids, shown)
                });
                self.joined_ask(
                    &mut answers,
                    (rank, (id, bioseqs, held), ask),
                    (domain, main),
                )?;
            }
            match served {
                Some(LoaderShown::Bioseq(bioseq)) => {
                    self.refuse_held_catch(
                        reads,
                        (rank, id),
                        (domain, main),
                        CaughtLoad::MainServed,
                    )?;
                    shown.push((rank, bioseq));
                }
                // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:359-415
                // `-db`'s build throws, which ends the scope's walk there: where the subject's own
                // record writes that catch (`throw_caught`), it stays the domain database's,
                // nothing shown, as `domain_walk` keeps a `-db` subject whose own load throws
                // alike.
                Some(LoaderShown::Throws)
                    if Self::throw_caught(subject, catches, batch_load, || {
                        held_at_prefetch.get_or_init(prefetch_scope)
                    }) =>
                {
                    self.refuse_held_catch(
                        reads,
                        (rank, id),
                        (domain, main),
                        CaughtLoad::Reported,
                    )?;
                    caught.push(rank)
                }
                Some(LoaderShown::Throws) => {
                    return Err(refuse(rank, &Self::loader_throws_reason("-db")))
                }
                // Neither loader serves the id: the `Hit` is written as that of a sequence that is
                // not there.
                Some(LoaderShown::Ordinal(_)) | None => {
                    self.refuse_held_catch(reads, (rank, id), (domain, main), CaughtLoad::Reported)?
                }
            }
        }
        if let Some((rank, error)) = faults.into_iter().next() {
            // The fault of the first query batch whose loads reach a faulting sequence: a domain
            // section is one query's.
            let query = by_rank
                .get_or_init(|| Self::queries_by_rank(hit_lists, &[], &[]))
                .get(&rank)
                .and_then(|queries| queries.first().copied())
                .unwrap_or(0);
            return Err(shared::batch_loads_error(query, error));
        }
        Ok((shown, caught))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// The titles of the description table for the reported subjects of `hit_lists` that the scope
    /// asks a second loader about: `shown`, the subjects that its other loader serves (`section`: a
    /// domain section's that `-db` serves, `section_shown`; else a main report's that the domain
    /// database serves, `domain_shown`), and a main report's that `-db` serves. Where such a `Hit`
    /// is shown by another id than its Seq-align id (its record's line of the Seq-align id, or the
    /// last line where none holds it), NCBI looks the title up again by that id, as
    /// `ScopeWalk::display` does among `-db`'s sequences. That lookup is a load, which asks the
    /// domain database first and registers every id of what it finds for the rest of the run. Where
    /// the record alone holds the id, it finds that record, whose first line of the id gives the
    /// title. Where another sequence holds it (`ScopeDatabase::holder_beside`; of the domain
    /// database alone for a main report's: where that database serves it, the lookup never comes to
    /// `-db`; where `-db` does, the walk answers among `-db`'s, but does not know a domain section's
    /// loads, `PD-LOSAT-DATABASE-SEARCH #2266`, "Not covered" (5)), the
    /// loads before decide which one NCBI finds, and the load can change what later reports show:
    /// LOSAT refuses. A main report's that `-db` serves can be shown as any `-db` sequence of its
    /// Seq-align id, whose shown id is looked up the same way (`DescribedHolders::shown_beside`). A
    /// query of the batch that holds the shown id is refused by `refuse_display_ids_of_queries`; the
    /// scope of the lookup holds no other batch's. All reported subjects are checked, also those
    /// that `-num_descriptions` leaves without a line.
    pub(super) fn describe_shown(
        &self,
        (shown, section): (
            &mut [(usize, crate::report::shown_bioseq::ShownBioseq)],
            bool,
        ),
        hit_lists: &[Option<BlastpHitList>],
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
        answers: &std::sync::Mutex<LoaderAnswers>,
    ) -> Result<()> {
        let (sections, mains) = answers
            .lock()
            .expect("deltablast's loader answers")
            .describes;
        if !(if section { sections } else { mains }) {
            return Ok(());
        }
        let holders = DescribedHolders {
            domain: (domain, std::cell::OnceCell::new()),
            main: (main, std::cell::OnceCell::new()),
        };
        let mut reported = Self::reported(hit_lists);
        for (rank, bioseq) in shown.iter_mut() {
            if !reported.remove(rank) {
                continue;
            }
            let Some(asked) = bioseq.record.by_display_id() else {
                continue;
            };
            let id = asked.alignment_id();
            let own =
                |database: &BlastpDatabase| Some(database.seqdb().oid(bioseq.ordinal()).get());
            let of_domain = if section { None } else { own(domain) };
            self.refuse_other_holder((*rank, id), holders.beside(id, false, of_domain))?;
            // The scope asks `-db` only for an id that the domain database does not answer, and the
            // load of a main report's sequence has registered the shown id there.
            if section {
                self.refuse_other_holder((*rank, id), holders.beside(id, true, own(main)))?;
            }
            // The `Hit`'s own line keeps its title where it holds the id.
            if bioseq.record.found_by(id) == crate::seqid::relation::LoadedFind::NotFound {
                let mut record = Arc::unwrap_or_clone(Arc::clone(&bioseq.record));
                record.set_described_as(Arc::new(asked));
                bioseq.record = Arc::new(record);
            }
        }
        if section {
            return Ok(());
        }
        for rank in reported {
            let Some(subject) = self.parsed.get(rank).and_then(Option::as_ref) else {
                continue;
            };
            if Self::unloaded(subject).is_some() {
                continue;
            }
            if let Some(id) = subject.display_other_id() {
                self.refuse_other_holder((rank, id), holders.beside(id, false, None))?;
            }
            // Another sequence of the Seq-align id, which the lookup or a load before can give.
            let beside = (holders.shown_beside(subject, self.oid(rank).get()))
                .map_err(|error| shared::database_error(error, self.program))?;
            if let Some((oid, id, holder)) = beside {
                let (shown, main) = match oid {
                    Some(oid) => (format!("can be shown as sequence {oid} of -db,"), false),
                    None => ("is looked up".to_owned(), true),
                };
                let holder = (Ok(holder), holders.database(main).1);
                self.refuse_display_holder((rank, &id), &shown, holder)?;
            }
        }
        Ok(())
    }

    /// LOSAT's refusal of the subject of rank `rank`, whose description line shows the id `id`,
    /// where `holder` (`DescribedHolders::beside`) names another sequence of it.
    fn refuse_other_holder(
        &self,
        (rank, id): (usize, &crate::seqid::ParsedSeqId),
        holder: (Result<HolderBeside, crate::seqdb::SeqDbError>, &'static str),
    ) -> Result<()> {
        self.refuse_display_holder((rank, id), "is shown", holder)
    }

    /// [`ListedTitles::refuse_other_holder`] in the words `shown` for the sequence of the line.
    fn refuse_display_holder(
        &self,
        (rank, id): (usize, &crate::seqid::ParsedSeqId),
        shown: &str,
        (holder, place): (Result<HolderBeside, crate::seqdb::SeqDbError>, &'static str),
    ) -> Result<()> {
        let holder = match holder.map_err(|error| shared::database_error(error, self.program))? {
            HolderBeside::None => return Ok(()),
            HolderBeside::Sequence(oid) => format!("sequence {oid} of {place} also holds"),
            HolderBeside::Unsure => {
                format!("another sequence of {place} may hold, which LOSAT cannot tell")
            }
        };
        let mut text = Vec::new();
        crate::seqid::label::fasta(id, &mut text);
        Err(shared::parsed_refusal(
            self.oid(rank),
            &format!(
                "{shown} in the description lines by the id {}, which {holder} (deltablast \
                 -show_domain_hits: NCBI BLAST+ looks the title of that line up by the id, and can \
                 load that sequence for it, which then shows there and in later reports)",
                String::from_utf8_lossy(&text),
            ),
            self.program,
        ))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
    /// LOSAT's refusal of the subject of rank `rank`, whose `Hit` is written as a load of its
    /// Seq-align id `id` that gives no sequence, or (`MainServed`) as one that gives the sequence of
    /// `-db`'s lookup (`domain_shown`, `section_shown`; `load`, which one: `CaughtLoad`), where
    /// another sequence of the domain database `domain` or of `-db` (`main`) holds the id: each load
    /// registers every id of its sequence for the whole run, which the loader answers before its
    /// lookup, so that NCBI writes that sequence once the run has loaded it. Only the holders that
    /// the run's reads of the subject's id can meet count (`reads`: `LoaderAnswers::holder_reads`;
    /// `None`: none). Which sequences NCBI has loaded by the `Hit` depends on the order of the
    /// reports, the prefetch and the PSSMs' reads, so that the holder alone decides
    /// (`ScopeDatabase::serves_loading`). Without a refusal no load of the run gives another
    /// sequence for the id later either, so a later `-db` subject of the id is its own walk's.
    fn refuse_held_catch(
        &self,
        reads: Option<LoaderLoads>,
        (rank, id): (usize, &crate::seqid::ParsedSeqId),
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
        load: CaughtLoad,
    ) -> Result<()> {
        use crate::report::query_bioseq::{
            ScopeLookups, Served, Unsure, DATABASE_SEQUENCE, DOMAIN_DATABASE_SEQUENCE,
        };
        let loads = match (reads, load) {
            (None, _) => return Ok(()),
            // The sequence that `-db`'s lookup gives is the one shown: no other holder.
            (Some(LoaderLoads::AnyOfRun), CaughtLoad::MainServed) => LoaderLoads::ServedOfRun,
            (Some(loads), _) => loads,
        };
        let of_domain = (
            DOMAIN_DATABASE_SEQUENCE,
            "the domain database (-rpsdb)",
            domain,
        );
        let of_main = (DATABASE_SEQUENCE, "-db", main);
        let (of_domain, of_main) = match load {
            CaughtLoad::Reported => (Some(of_domain), Some(of_main)),
            CaughtLoad::DomainAlone => (Some(of_domain), None),
            CaughtLoad::MainServed => (None, Some(of_main)),
        };
        for (sequence, place, database) in of_domain.into_iter().chain(of_main) {
            let lookups = ScopeLookups::of(database.seqdb());
            let (served, _) = lookups
                .database(sequence)
                .serves_loading(id, loads)
                .map_err(|error| shared::database_error(error, self.program))?;
            let holder = match served {
                Served::Unsure(Unsure::OtherBatch(oid)) => {
                    format!("sequence {oid} of {place} also holds")
                }
                Served::Unsure(_) => {
                    format!("another sequence of {place} may hold, which LOSAT cannot tell")
                }
                Served::Nothing | Served::Kept(_) | Served::Throws(_) => continue,
            };
            let does = match loads {
                LoaderLoads::ThrownOfRun => "end the run with a database error at that sequence",
                _ => "show that sequence in its place",
            };
            return Err(shared::parsed_refusal(
                self.oid(rank),
                &format!(
                    "has a Seq-align id that {holder} (deltablast -show_domain_hits: NCBI BLAST+ \
                     can {does}, as a database's data loader gives a sequence that it has loaded \
                     for each id that it holds, before its lookup)"
                ),
                self.program,
            ));
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
    /// Whether NCBI's scope of a domain section's reports gets no Bioseq for the Seq-align id of
    /// its subject `subject` (of ordinal id `ordinal` in `domain`) because `-db`'s (`main`) build
    /// of it throws after the domain loader serves none, as `section_shown` reads it: nothing
    /// enters the scope for the id (`OtherBatches::load_throws`). `false` where a read fails or
    /// LOSAT refuses it, which `section_shown` reports.
    pub(super) fn section_load_throws(
        (domain, main): (&BlastpDatabase, &BlastpDatabase),
        (subject, ordinal): (&ParsedSubject, u32),
        program: &str,
    ) -> bool {
        let serves = shared::scope_bioseq(domain.seqdb(), ordinal, subject, program)
            .map_or(true, |read| read.bioseq || read.throws);
        let Some(lookup) = main.seqdb().seqid_lookup().ok().filter(|_| !serves) else {
            return false;
        };
        let (db, id) = (main.seqdb(), subject.loader_id());
        // Of both databases (`SeqDb::share_utf8_post_of`).
        let utf8_posted = db.utf8_posted();
        match shared::loader_oid(db, &lookup, subject.alignment_id(), &id, utf8_posted) {
            Ok(shared::LoaderOid::Kept(kept)) => (kept.header)
                .into_bioseq(db, kept.ordinal, &id)
                .is_ok_and(|(_, read)| read.throws),
            _ => false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:359-415
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-877
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
    /// Whether the record of a domain section's subject `subject` writes NCBI's catch of `-db`'s
    /// load of its Seq-align id, which throws (`section_shown`, `LoaderShown::Throws`), where the
    /// scope in which the report is made finds no query for the id (`queries_finding`) and the
    /// domain loader serves no Bioseq for it, so that the scope asks `-db`'s loader: NCBI's run of
    /// each format of the call alone goes on after it (`catches`, `LoaderAnswers::catch_sections`):
    /// XML2 and JSON, whose `Hit` gets its Bioseq handle in the `try` whose `catch` writes the id
    /// alone and the length that `sequence::GetLength` reads, as for an empty handle; outfmt 5,
    /// whose `catch` writes the id, `Unknown` and the length 0, as for an empty handle (both
    /// `blast_xml::SubjectNames::of_unloaded`); a table whose rows read the subject block, whose
    /// `catch` sets the subject's Seq-align id alone and leaves the row before it, the rows' other
    /// values unset (`report::db_subject::HitLoads::section_thrown`); a table whose rows read the
    /// length alone, which `sequence::GetLength` reads without the Bioseq; a format that reads
    /// nothing of the subject; NCBI's outfmt 0 and the default 6 do not catch it. The domain
    /// database's lookup gives the record itself (`ParsedSubject::found` is `None`), so that the
    /// length which the scope's first loader reads is the record's own, which an XML2 `Hit` and a
    /// table's `slen` alone write, and the batch's prefetch does not load the id
    /// (`batch_load` false, or a query of the batch's scope at its prefetch, `scope`, hides the
    /// subject there, `ParsedSubject::hidden_by_query`, the one rule of that find: the prefetch
    /// neither looks it up nor loads it), where the throw would stop the run. Whether the report
    /// is the batch's last, made after NCBI drops the batch from its scope, does not count: only
    /// whether its scope finds a query. Probes of PS-FQBO3-L (NCBI BLAST+ 2.17.0, deltablast `-db
    /// pdbdual -rpsdb pdbdualdomn -show_domain_hits`, rc 0): `-parse_deflines` with the query
    /// `pdb|1AB1|A` then `qdn`, `-outfmt 15`, where the batch's prefetch skips the id that its
    /// scope finds as the first query, and `qdn`'s report, made after the drop, does not find it;
    /// and `qdn` alone with `PRE_FETCH_SEQS_LIMIT=0`: `-outfmt` 15 and 16, `qdn`'s domain `Hit` of
    /// `pdb|1AB1|A` with the id alone, `pdb|1AB1|A`, and the length 200, the domain record's;
    /// `-outfmt 5`, the `Hit` `pdb|1AB1|A`, `Unknown`, `Hit_len` 0; `-outfmt "6 qseqid sseqid
    /// slen evalue"`, the row `qdn Unknown 0 2.14e-150`. NCBI's default outfmt 6 exits 255 and
    /// outfmt 0 exits 2 there.
    fn throw_caught<'q>(
        subject: &ParsedSubject,
        catches: bool,
        batch_load: bool,
        scope: impl FnOnce() -> &'q crate::seqid::relation::QueryIndex,
    ) -> bool {
        catches
            && subject.found().is_none()
            && (!batch_load || subject.hidden_by_query(|keys| scope().surely_finds(keys)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1352-1354
    /// The reason of LOSAT's refusal where the loader of `place` keeps a sequence for a subject's
    /// Seq-align id whose Bioseq's build throws (`LoaderShown::Throws`) and the catch is not that
    /// of the subject's own load.
    fn loader_throws_reason(place: &str) -> String {
        format!(
            "has a Seq-align id that {place} gives for a sequence none of whose definition lines \
             holds it or its local form, whose load throws in NCBI BLAST+ (oid headers do not \
             contain target gi/seq_id)"
        )
    }

    /// `LoaderAnswers::ask_joins` of the ask `ask` for the Seq-align id `id` of the subject of rank
    /// `rank` and the other ids `held` of the domain Bioseq that answers it (`domain_shown`,
    /// `section_shown`; `databases`, the domain database and `-db`): LOSAT's refusal where an
    /// earlier ask of one of their handles shows another sequence that NCBI's scope shows for
    /// both, or may show where the order of a domain Bioseq's load and an ask of its other id is
    /// not known. Then `LoaderAnswers::version_joins` with the ids `bioseqs` (`bioseq_ids`) alone:
    /// the scope takes the highest version among the Bioseqs that it holds, and each has the ids of
    /// one definition line of the sequence loaded.
    fn joined_ask<'a>(
        &self,
        answers: &mut LoaderAnswers,
        (rank, (id, bioseqs, held), ask): (
            usize,
            (
                &'a crate::seqid::ParsedSeqId,
                impl IntoIterator<Item = &'a crate::seqid::ParsedSeqId>,
                impl IntoIterator<Item = &'a crate::seqid::ParsedSeqId>,
            ),
            LoaderAsk,
        ),
        databases: (&BlastpDatabase, &BlastpDatabase),
    ) -> Result<()> {
        let Some((id, earlier, other_id)) = answers.ask_joins(id, held, ask) else {
            return match answers.version_joins(id, bioseqs, ask) {
                Some(earlier) => Err(self.version_refusal((rank, id), (ask, earlier), databases)),
                None => Ok(()),
            };
        };
        let mut text = Vec::new();
        crate::seqid::label::fasta(id, &mut text);
        let when = match other_id {
            false => {
                "the one that its scope loads first where one query batch asks for both or with \
                 -outfmt 5, else the domain database's sequence where it answered the earlier \
                 ask, and -db's where it answered the earlier ask and the domain database does \
                 not answer the later one"
            }
            // Two asks that `-db` answers, or none does: the other id is of a `-db` sequence.
            true if !ask.domain && !earlier.domain => {
                "the -db sequence that the load of a domain hit's Seq-align id gives, which holds \
                 the id too, where the id is asked for after that load; LOSAT refuses also where \
                 that order is not known"
            }
            true => {
                "the domain sequence that holds the id besides its Seq-align id where the id is \
                 asked for after that sequence's load, or it stops there (oid headers do not \
                 contain target gi/seq_id); LOSAT refuses also where that order is not known"
            }
        };
        Err(shared::parsed_refusal(
            self.oid(rank),
            &format!(
                "in {} is shown as {}, whose id {} NCBI BLAST+'s scope takes for one Seq-id with \
                 an id for which LOSAT shows {} (deltablast -show_domain_hits: NCBI BLAST+ shows \
                 one sequence for both: {when})",
                if ask.section {
                    "the domain database"
                } else {
                    "-db"
                },
                ask.sequence(databases),
                String::from_utf8_lossy(&text),
                earlier.sequence(databases),
            ),
            self.program,
        ))
    }

    /// LOSAT's refusal of `LoaderAnswers::version_joins`: the ask `ask` of the subject of rank
    /// `rank` for the id `id` and the earlier ask `earlier` of another version of its accession.
    fn version_refusal(
        &self,
        (rank, id): (usize, &crate::seqid::ParsedSeqId),
        (ask, earlier): (LoaderAsk, LoaderAsk),
        databases: (&BlastpDatabase, &BlastpDatabase),
    ) -> anyhow::Error {
        let mut text = Vec::new();
        crate::seqid::label::fasta(id, &mut text);
        shared::parsed_refusal(
            self.oid(rank),
            &format!(
                "in {} is shown as {}, by the id {}, and {} has another version of its accession \
                 (deltablast -show_domain_hits: NCBI BLAST+ shows the highest version that its \
                 scope has loaded for an id without a version)",
                if ask.section {
                    "the domain database"
                } else {
                    "-db"
                },
                ask.sequence(databases),
                String::from_utf8_lossy(&text),
                earlier.sequence(databases),
            ),
            self.program,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
    /// One ask of a BLAST database data loader of deltablast's scope (`-show_domain_hits`, the
    /// rules at `domain_shown`): `loader`'s (its lookup `lookup`, opened; `utf8_posted`: whether
    /// the run has posted NCBI's warning of a UTF8String header; `place` and `sequence`, the
    /// words of LOSAT's refusals for it and its sequences), asked for the Seq-align id `id` of the subject of rank `rank` (`subject`,
    /// its parsed record; `None` for one without parsed Seq-ids, asked for by its
    /// `gnl|BL_ORD_ID|<OID>`). What `x_GetOid` answers is `shared::loader_oid`'s, the one front
    /// end of its rule that the dropped query's find shares (`ScopeDatabase::serves`). Returns
    /// what the loader serves for the id (`LoaderShown`): the
    /// record of its sequence, or for a subject without parsed Seq-ids a sequence without them
    /// (`ordinal_shown`), or the throw of the build of a kept sequence's Bioseq (each caller
    /// decides whether it writes that catch); `None` where the scope asks its next loader. A
    /// load that faults goes to `faults`, with the rank; `refuse` makes LOSAT's refusals of the rank. The OID of the
    /// sequence that the loader loads for a subject with parsed Seq-ids (whether the scope takes
    /// its Bioseq or not) goes to `loads` where given.
    fn loader_shown(
        &self,
        (loader, lookup, utf8_posted, (place, sequence)): (
            &BlastpDatabase,
            &crate::seqdb::lookup::SeqidLookup<'_>,
            bool,
            (&str, &str),
        ),
        (rank, subject, id): (
            usize,
            Option<&Arc<ParsedSubject>>,
            &crate::seqid::ParsedSeqId,
        ),
        refuse: &dyn Fn(usize, &str) -> anyhow::Error,
        faults: &mut Vec<(usize, anyhow::Error)>,
        loads: Option<&mut Vec<u32>>,
    ) -> Result<Option<LoaderShown>> {
        use shared::{KeptHeader, LoaderOid};
        let db = loader.seqdb();
        let loader_id = subject.map_or(std::borrow::Cow::Borrowed(id), |subject| {
            subject.loader_id()
        });
        // NCBI's `x_GetOid` (`shared::loader_oid`, its one front end): the lookup's first OID
        // alone, kept only where one of its ids compares equal to the id; else the scope asks
        // its next loader (`lcl|AB000001` for `gb|AB000001|` and `gb|AB000001.1|` for
        // `lcl|AB000001` are `-db`'s; probes `pl`, `pll`; another sequence that the lookup gives
        // after it is never tried, review 36 of line RG item X7-2c, m1).
        let kept = match shared::loader_oid(db, lookup, id, &loader_id, utf8_posted)
            .map_err(|error| shared::database_error(error, self.program))?
        {
            LoaderOid::Kept(kept) => kept,
            LoaderOid::NotFound | LoaderOid::NotKept => return Ok(None),
            LoaderOid::LookupFails(_) => {
                return Err(refuse(
                    rank,
                    &format!("has a Seq-align id whose lookup in {place} fails"),
                ))
            }
            // The version check of the lookup itself reads a header with a UTF8String, and NCBI
            // posts its warning there where the run has not posted it, whether the lookup then
            // gives a sequence or not (review 36b of line RG item X7-2c, F1 and N1).
            LoaderOid::LookupUtf8(_) => {
                return Err(refuse(
                    rank,
                    &format!(
                        "has a Seq-align id whose lookup in {place} reads a header that holds a \
                         UTF8String, whose warning NCBI BLAST+ posts at its read"
                    ),
                ))
            }
            // NCBI's loader reads the header of the sequence its lookup gives (`GetSeqIDs`)
            // before its test of the ids, and posts its warning of a UTF8String there where the
            // run has not posted it (probe `u8b` of item dlz, also for a subject without parsed
            // Seq-ids, `u8b.pzn`): the place of that post among the call's loads is modelled for
            // the loads of the call's own database only (`SeqDb::scope_utf8_loads`), not for
            // another loader's.
            LoaderOid::HeaderUtf8(_) => {
                return Err(refuse(
                    rank,
                    &format!(
                        "has a Seq-align id that {place} gives for a sequence whose header holds \
                         a UTF8String, whose warning NCBI BLAST+ posts at its read"
                    ),
                ))
            }
        };
        let ordinal = kept.ordinal;
        let (subject, set, read) = match (subject, kept.header) {
            // The Bioseq that the loader builds of the kept sequence and what the scope gets of
            // it for the id (`KeptHeader::into_bioseq`): of its parsed Seq-ids, or, for a parsed
            // `gnl|BL_ORD_ID|n` that the lookup gives as the sequence of OID `n` without parsed
            // Seq-ids (its ordinal id compares equal), of that sequence's lines, which hold the
            // id (`shared::bioseq_lines`, line RG-KB item 12i-b; rows `db.dlz.pbo.*`).
            (Some(subject), header) => {
                let (set, read) = header
                    .into_bioseq(db, ordinal, &loader_id)
                    .map_err(|error| shared::database_error(error, self.program))?;
                (subject, set, read)
            }
            // Both without parsed Seq-ids (probe `nn` of item dlz): the loader serves its
            // sequence of the subject's `gnl|BL_ORD_ID|<OID>`.
            (None, KeptHeader::Ordinal(lines)) => {
                return self
                    .ordinal_shown((loader, place), (rank, ordinal), lines, refuse, faults)
                    .map(|shown| Some(LoaderShown::Ordinal(shown)));
            }
            // The `gnl|BL_ORD_ID|<OID>` of a subject without parsed Seq-ids that a sequence with
            // them holds as a parsed Seq-id: the reports would write a sequence with parsed
            // Seq-ids in the place of one without them, which LOSAT's record of such a subject
            // (`OrdinalShown`) does not carry.
            (None, KeptHeader::Parsed(..)) => {
                return Err(refuse(
                    rank,
                    &format!(
                        "has no parsed Seq-ids and a Seq-align id (gnl|BL_ORD_ID|n) that a \
                         sequence of {place} with parsed Seq-ids holds: NCBI BLAST+ shows that \
                         {sequence} in its place"
                    ),
                ));
            }
        };
        // The build throws before the load registers the sequence's ids and looks its taxids up.
        if read.throws {
            return Ok(Some(LoaderShown::Throws));
        }
        // A `pir` or `prf` accession alone of up to 4 letters then digits, whose Bioseq's line
        // holds that name alone: whether the scope finds the Bioseq (or asks its next loader)
        // depends on the handles of the rest of the run (`LoadedFind::Unsure`,
        // `shared::ScopeBioseq::sure`, line RG-KB item 12i-c).
        let Some(read) = read.sure() else {
            return Err(refuse(
                rank,
                &format!(
                    "has a Seq-align id for which {place} gives a sequence {}",
                    crate::seqid::relation::UNSURE_FIND
                ),
            ));
        };
        // NCBI's load of the sequence looks its taxids up (`x_GetTaxonomy`), which faults where
        // `taxdb.btd` is empty (probe `tx.btd_empty` of review 1 of item dlz, S3): the run fails
        // at the first query batch whose loads make it (PD-LOSAT-NCBI-DEFECTS 1.131), after the
        // walk's own refusals. The load is made where the Bioseq it builds does not hold the id
        // too.
        if let Some(error) =
            loader
                .taxdb
                .load_fault(db, &set.taxonomy_lookups(Some(&loader_id)), self.program)
        {
            faults.push((rank, error));
        }
        // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
        // The load registers the sequence's ids once its Bioseq's build is done.
        if let Some(loads) = loads {
            loads.push(db.oid(ordinal).get());
        }
        // `GetBioseq` builds the Bioseq from the first definition line that holds the id or its
        // local form (`lcl|888` for `gi|888` of `lcl|888 ^A gi|888`): where none of its ids is
        // one by whose handle the scope finds the id (`shared::kept_bioseq`, line RG-KB item 12i:
        // `pdb|1ABC|` does not find `pdb|1ABC|AB`), the scope finds no Bioseq for it in that blob
        // and asks its next loader (probes `dg2.*` and `dg.*` of review 2 of item dlz).
        if !read.bioseq {
            return Ok(None);
        }
        let line = set
            .bioseq_defline(&loader_id)
            .expect("`kept_bioseq` found the line that holds the id");
        let record = shared::parsed_record(db, ordinal, set, self.program)?;
        crate::report::shown_bioseq::ShownBioseq::new(&record, db.sequence(ordinal), line, subject)
            .map(|bioseq| Some(LoaderShown::Bioseq(bioseq)))
            .map_err(|reason| refuse(rank, &reason))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:397-414
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1069-1092
    /// `loader_shown` of a subject without parsed Seq-ids (rank `rank`) for which `loader`'s lookup
    /// of its `gnl|BL_ORD_ID|<OID>` gives the sequence `ordinal` without them, whose definition
    /// lines are `lines`: `x_GetOid` compares the ids equal and the loader serves that sequence
    /// (probe `nn` of item dlz), whose load looks its taxids up (`load_fault`, to `faults`). Its
    /// stored title, source and taxonomy are read as the reports read a subject's own
    /// (`shared::stored_title`, `HeaderReader::stored_source`, `tabular_taxonomy`). LOSAT refuses
    /// by name (`refuse`) where the stored title of that sequence or of the subject holds a byte
    /// outside ' ' to '~': NCBI's formatters post an error at each read of such a title, which
    /// LOSAT writes for the subject's own title (`title_decodes`), not for another sequence's.
    fn ordinal_shown(
        &self,
        (loader, place): (&BlastpDatabase, &str),
        (rank, ordinal): (usize, u32),
        lines: Vec<crate::seqdb::OrdinalDefline>,
        refuse: &dyn Fn(usize, &str) -> anyhow::Error,
        faults: &mut Vec<(usize, anyhow::Error)>,
    ) -> Result<OrdinalShown> {
        let db = loader.seqdb();
        if self
            .replaced_title_bytes
            .get(rank)
            .copied()
            .unwrap_or(false)
            || lines.iter().any(|line| line.replaced_title_bytes > 0)
        {
            return Err(refuse(
                rank,
                &format!(
                    "has a Seq-align id gnl|BL_ORD_ID|n for which {place} serves its sequence n, \
                     where the stored title of the one or the other holds a byte outside ' ' to \
                     '~', whose reads post errors that LOSAT does not write for another sequence"
                ),
            ));
        }
        let lookups: Vec<i32> = lines
            .iter()
            .map(|line| line.taxid)
            .filter(|&taxid| taxid > 0)
            .collect();
        if let Some(error) = loader.taxdb.load_fault(db, &lookups, self.program) {
            faults.push((rank, error));
        }
        let mut title = shared::stored_title(Ok(lines), || db.oid(ordinal), 0, self.program)?;
        title.source = shared::HeaderReader::new(db, loader.taxdb.unrecorded_calls())
            .stored_source(&title.title, title.taxid, ordinal);
        let set = db
            .defline_set(ordinal)
            .map_err(|error| shared::database_error(error, self.program))?;
        Ok(OrdinalShown {
            ordinal,
            title,
            taxonomy: crate::report::tabular::TabularTaxonomy::of_deflines(&set.deflines),
        })
    }

    /// The call's queries whose final hit lists `hit_lists`, further prefetched subjects
    /// `prefetched` or PSSM reads `after` reach each subject, by rank (each query once, in
    /// order), of one walk over them.
    fn queries_by_rank(
        hit_lists: &[Option<BlastpHitList>],
        prefetched: &[Vec<usize>],
        after: &[Vec<usize>],
    ) -> std::collections::HashMap<usize, Vec<usize>> {
        let mut by_rank = std::collections::HashMap::<usize, Vec<usize>>::new();
        for (query, hit_list) in hit_lists.iter().enumerate() {
            let reported = hit_list.iter().flat_map(|list| {
                let count = list.hsplist_count.min(list.hsplist_array.len());
                list.hsplist_array[..count]
                    .iter()
                    .map(|hsp_list| hsp_list.oid as usize)
            });
            let read = [prefetched, after]
                .into_iter()
                .flat_map(|by_query| by_query.get(query).into_iter().flatten().copied());
            for rank in reported.chain(read) {
                let queries = by_rank.entry(rank).or_default();
                if queries.last() != Some(&query) {
                    queries.push(query);
                }
            }
        }
        by_rank
    }

    /// Queries read without `-parse_deflines` (line RG item X7; T3a review 2 D2, PS15a-1,
    /// PS15a-2): the check of line RG item X7 (`report::query_bioseq::check` with `run`) of each
    /// subject with parsed Seq-ids of the final hit lists `hit_lists` of the batch's searched
    /// queries `searched`, HSP by HSP (`num_ident((query, list index, HSP index), hsp)`, the
    /// Seq-align's identities, `EngineCounts`), against the generated ids that NCBI's scope holds
    /// for the batch (`queries`: `lcl|Query_N`, or the local id of a PSSM query; in outfmt 5 the
    /// run's). NCBI's formatter adds the batch's queries to its scope before their reports and
    /// finds such a subject there: its reports show the query's title and letters in the
    /// subject's place, and the query-anchored merge of the query's own Bioseq can abort (`double
    /// free or corruption`, as `pairwise::blastp_section_aborts`). A weak match
    /// (`ReportedKeys::weak`, of text Seq-ids) never meets a local id. A refusal of a report
    /// stops the check.
    pub(super) fn refuse_generated_ids(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        searched: std::ops::Range<usize>,
        queries: &crate::blastinput::query_batch::BatchQueries<'_>,
        run: &crate::report::query_bioseq::SeenRun<'_, '_>,
        num_ident: impl Fn((u32, u32, u32), &super::super::hsp::BlastpHsp) -> usize,
    ) -> Result<()> {
        if self.own || self.parsed.is_empty() {
            return Ok(());
        }
        // `check`'s generated path notes each find here (`note_generated_find`, with the found
        // query's Bioseq where the caller gives its record) and reads it back (`seen.of`) to pick
        // the written path (the reports write the Bioseq) or the comparison of
        // `FoundWriters::generated_effect`. Initialized lazily on the first local alignment id so
        // ordinary runs pay no `FoundShown` setup or per-HSP walk.
        let mut seen: Option<crate::report::query_bioseq::FoundShown> = None;
        let generated_only = matches!(
            queries,
            crate::blastinput::query_batch::BatchQueries::Generated(_)
        );
        for query in searched {
            let Some(Some(hit_list)) = hit_lists.get(query) else {
                continue;
            };
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            for (list_index, hsp_list) in hit_list.hsplist_array[..count].iter().enumerate() {
                let rank = hsp_list.oid as usize;
                let Some(subject) = &self.parsed[rank] else {
                    continue;
                };
                if generated_only && !subject.alignment_id_is_local() {
                    continue;
                }
                let seen = seen.get_or_insert_with(Default::default);
                let ordinal = self.listed.ordinals[rank];
                for (index, hsp) in hsp_list.hsps.iter().enumerate() {
                    let range =
                        hsp.s_start.min(hsp.s_end).saturating_sub(1)..hsp.s_start.max(hsp.s_end);
                    crate::report::query_bioseq::check(
                        seen,
                        subject,
                        crate::report::query_bioseq::Named::Database(&|| self.oids.oid(ordinal)),
                        (query, ordinal),
                        &crate::report::query_bioseq::ReportedHsps {
                            num_ident: num_ident(
                                (query as u32, list_index as u32, index as u32),
                                hsp,
                            ),
                            ranges: &|| vec![range.clone()],
                            minus: false,
                        },
                        queries,
                        run,
                        self.program,
                    )?;
                }
            }
        }
        Ok(())
    }

    /// With `-parse_deflines` (or a PSSM query shown with its ids) and a description table
    /// (outfmt 0 to 4): `common::database::refuse_display_id_of_a_query` of the subjects whose
    /// description lines the reports show (`described(query)`: of outfmt 0 to 4), with the
    /// scope of the query whose list reaches each (`scopes`, as
    /// `refuse_ids_of_queries`, which refuses their Seq-align ids in every format; review 3 of
    /// line RG T3a, D1: `gi|779|lcl|abc` and a query `lcl|abc`), by the display ids of the records
    /// that the reports write (`held`, as `refuse_display_ids`). Not a subject whose line the
    /// pairwise report and the query-anchored formats (whose description tables are the pairwise
    /// report's) show with a found query's record or title (`shown_query_record`, line RG item
    /// X7-3).
    pub(super) fn refuse_display_ids_of_queries(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        scopes: crate::blastinput::query_batch::QueryScopesFrom<'_>,
        (held, taxdb_found): (&[(usize, crate::report::shown_bioseq::ShownBioseq)], bool),
        mut described: impl FnMut(usize) -> Result<Vec<u32>>,
    ) -> Result<()> {
        self.refuse_display_ids(
            hit_lists,
            0..hit_lists.len(),
            |query| shared::DisplayIdScope::of_run(scopes, query),
            (false, held),
            |query| {
                let ranks = described(query)?;
                // The description tables (outfmt 0 to 4) write the found query's record or title
                // (`shown_query_record`), whose checks as a shown title run here
                // (`check_shown_parsed_subject`: NCBI crashes on a title of punctuation): refused
                // only where the subject's loads give another sequence (`held`).
                shared::pairwise_unshown_ranks(
                    ranks,
                    |rank| {
                        held.iter()
                            .any(|&(held_rank, _)| held_rank == rank as usize)
                    },
                    |rank| self.shown_query_record(query, rank as usize),
                    (true, taxdb_found),
                    |rank| self.oids.oid(self.listed.ordinals[rank as usize]),
                    self.program,
                )
            },
        )
    }

    /// `common::database::refuse_display_ids_of_queries` (`generated` as there) of the subjects
    /// with parsed Seq-ids of the final hit lists `hit_lists` of the queries `queries` whose
    /// description line a report shows, with the scope `scope_of` of the query whose list reaches
    /// it: `described(query)` gives the subjects (by rank) of the query's description table
    /// (`pairwise::blastp_described_subjects`), asked only for a query whose list holds a subject
    /// whose display id the scope has (`shared::DisplayIdScope`). The display id is that of
    /// the record that the reports write: the holder's (`held`:
    /// `ReportedPrefetch::shown_records`, which `show_holders` puts in the subjects' places after
    /// these refusals) where a subject's loads give another sequence, else the subject's own (line
    /// DBID hr2dl, review B1 and N1). The scope is asked for only where such a subject may be
    /// found in it (with `generated`, one with a local display id, as
    /// `common::database::refuse_display_ids_of_queries`).
    pub(super) fn refuse_display_ids<'s>(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        queries: std::ops::Range<usize>,
        scope_of: impl Fn(usize) -> shared::DisplayIdScope<'s>,
        (generated, held): (bool, &[(usize, crate::report::shown_bioseq::ShownBioseq)]),
        described: impl FnMut(usize) -> Result<Vec<u32>>,
    ) -> Result<()> {
        if self.own {
            return Ok(());
        }
        shared::refuse_display_ids_of_queries(
            queries,
            |query| match hit_lists.get(query) {
                Some(Some(hit_list)) => {
                    let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                    hit_list.hsplist_array[..count]
                        .iter()
                        .map(|hsp_list| hsp_list.oid)
                        .collect()
                }
                _ => Vec::new(),
            },
            described,
            (&self.parsed, held),
            |rank| self.oids.oid(self.listed.ordinals[rank as usize]),
            scope_of,
            generated,
            self.program,
        )
    }

    /// `common::database::refuse_described_lines` of the subjects with parsed Seq-ids of the
    /// final hit lists `hit_lists` (`loads`: their loads in the pairwise reports, `HitLoads::load`
    /// by rank): `described(query)` gives the subjects (by rank) whose description lines the
    /// query's report shows (`report_prep::described_subjects`).
    pub(super) fn refuse_described_lines(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        loads: &HitLoads,
        described: impl FnMut(usize) -> Result<Vec<u32>>,
    ) -> Result<()> {
        shared::refuse_described_lines(
            hit_lists.len(),
            |query| match &hit_lists[query] {
                Some(hit_list) => {
                    let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                    hit_list.hsplist_array[..count]
                        .iter()
                        .map(|hsp_list| hsp_list.oid)
                        .collect()
                }
                None => Vec::new(),
            },
            described,
            &self.parsed,
            |rank| loads.load(rank as usize),
            |rank| self.oids.oid(self.listed.ordinals[rank as usize]),
            true,
            self.program,
        )
    }

    /// The stored title of the subject of rank `rank` (empty for a subject in no final hit
    /// list).
    fn title(&self, rank: usize) -> &[u8] {
        match &self.shown {
            ListedShown::Records(records) => &records[rank].title,
            ListedShown::Lean(titles) => &titles[rank],
        }
    }

    /// The records of `read_titles`.
    #[cfg(test)]
    fn records(&self) -> &[FastaRecord] {
        match &self.shown {
            ListedShown::Records(records) => records,
            ListedShown::Lean(_) => panic!("lean titles have no records"),
        }
    }

    /// LOSAT's rejection of a reported subject (one with rows in the final `hit_lists`) of
    /// `database` whose stored title holds a byte outside ' ' ..= '~' where the reports read its
    /// definition line besides the Seq-aligns (`reads`;
    /// `algorithm::common::database::check_reported_title`): NCBI writes an error message for the
    /// byte each time it reads the definition line. As NCBI's run reads each subject (`run_reads`
    /// of a rank, `shared::RunReads` over `report_pairs`; line RG-XT item X7-2h-U12, review RVU12A
    /// F2): nothing of one that only the batches after the report whose load ended the run report,
    /// the Seq-aligns' alone of one that no load reads; asked only of a title that posts.
    pub(super) fn check_reported_titles(
        &self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        reads: shared::TitleReads,
        mut run_reads: impl FnMut(usize) -> shared::RankReads,
    ) -> Result<()> {
        for rank in Self::reported(hit_lists) {
            if self.replaced_title_bytes[rank] {
                if let Some(reads) = run_reads(rank).titles(reads) {
                    self.check_rank_title(database, rank, reads)?;
                }
            }
        }
        Ok(())
    }

    /// LOSAT's refusal of a reported subject whose load reads another sequence with a title that
    /// posts (`shared::check_loaded_title`), as the walk `loads` answers it, of each query for
    /// which the run loads the subject (`loads_subject`, by query and rank: its batch's prefetch, a
    /// report or its PSSM).
    pub(super) fn check_loaded_titles(
        &self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        loads: &HitLoads,
        loads_subject: &dyn Fn(usize, usize) -> bool,
    ) -> Result<()> {
        let db = database.seqdb();
        if !db.replaced_titles() || !db.other_given() {
            return Ok(());
        }
        let seen = self.seen();
        for (query, rank) in
            report_pairs(hit_lists).filter(|&(query, rank)| loads_subject(query, rank))
        {
            if let Some(subject) = self.parsed.get(rank).and_then(Option::as_deref) {
                let finds = seen.hides_ordinal([query], self.listed.ordinals[rank]);
                shared::check_loaded_title(db, subject, loads.load(rank), finds, self.program)?;
            }
        }
        Ok(())
    }

    /// The number of the listed subjects (their ranks, `shared::RunReads`).
    pub(super) fn ranks(&self) -> usize {
        self.listed.ordinals.len()
    }

    /// [`Self::check_reported_titles`] for one subject rank `rank`.
    pub(super) fn check_rank_title(
        &self,
        database: &BlastpDatabase,
        rank: usize,
        reads: shared::TitleReads,
    ) -> Result<()> {
        shared::check_reported_title(
            database.seqdb(),
            self.listed.ordinals[rank],
            self.replaced_title_bytes[rank],
            reads,
            self.program,
        )
    }

    /// NCBI's posts of each read of a listed subject's definition line by a formatter
    /// (`shared::title_decodes`), by rank (the key of BLASTP's report writers).
    pub(super) fn title_decodes(
        &self,
        database: &BlastpDatabase,
    ) -> crate::report::query_warnings::TitleDecodes {
        shared::title_decodes(database.seqdb(), &self.listed.ordinals, self.program)
    }

    /// Whether the stored title of the subject of rank `rank` held a byte outside `' '..='~'`.
    pub(super) fn has_replaced_title_bytes(&self, rank: usize) -> bool {
        self.replaced_title_bytes[rank]
    }

    /// The final hit lists of the call as its Seq-aligns (`hit_list_to_seqalign_order`), with a
    /// note of each subject that leaves them in its `titles`, where a database has them.
    pub(super) fn seqalign_order(
        mut titles: Option<&mut Self>,
        hit_lists: &mut [Option<BlastpHitList>],
    ) {
        for (query, hit_list) in hit_lists.iter_mut().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            hit_list_to_seqalign_order(hit_list, |place, rank| {
                if let Some(titles) = &mut titles {
                    titles.seq_aligns.unaligned.push(UnalignedRead {
                        query,
                        place,
                        ordinal: titles.listed.ordinals[rank as usize],
                    });
                }
            });
        }
    }

    /// The reads of the headers where NCBI makes the Seq-aligns of the queries `batch` (one batch;
    /// `shared::batch_title_posts`), as `read_titles` read them: those of the final hit lists
    /// `hit_lists` (`ListedSubjects::header_reads`), with those of the subjects without a Seq-align,
    /// which left the lists (`UnalignedRead`), in their places.
    fn seq_align_reads(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        batch: std::ops::Range<usize>,
    ) -> Vec<u32> {
        let left = &self.seq_aligns.unaligned;
        let mut reads = Vec::new();
        for query in batch {
            let first = reads.len();
            let from = left.partition_point(|read| read.query < query);
            let mut left = left[from..]
                .iter()
                .take_while(|read| read.query == query)
                .peekable();
            let lists = hit_lists.get(query..=query).unwrap_or_default();
            for ordinal in self.listed.header_reads(lists) {
                while let Some(read) = left.next_if(|read| read.place == reads.len() - first) {
                    reads.push(read.ordinal);
                }
                reads.push(ordinal);
            }
            reads.extend(left.map(|read| read.ordinal));
        }
        reads
    }

    /// The [`TracebackTitles`] of each query of the traceback hit lists `hit_lists`.
    #[cold]
    pub(super) fn traceback_titles(
        &self,
        hit_lists: &[Option<BlastpHitList>],
    ) -> Vec<TracebackTitles> {
        (0..hit_lists.len())
            .map(|query| {
                let lists = &hit_lists[query..=query];
                TracebackTitles {
                    replaced: Self::reported_ranks(lists)
                        .find(|&rank| self.has_replaced_title_bytes(rank)),
                    reads: self.seq_align_reads(hit_lists, query..query + 1),
                    aligned: self.listed.header_reads(lists).collect(),
                }
            })
            .collect()
    }

    /// The failure `error` of a batch's prefetch (`batch_prefetch`), which NCBI runs after the
    /// Seq-aligns of the batch of the queries `batch` (final hit lists `hit_lists`): where it is its
    /// stop (`ErrorAfterBatchReports`), with the reads of those Seq-aligns, whose title posts NCBI
    /// writes before the stop error (`ErrorAfterBatchReports::of_seq_aligns`). `traceback`: the
    /// call's title reads before the cut (`traceback_titles`; empty where no title posts) of an app
    /// that prunes its lists after the traceback (psiblast, deltablast, rpsblast), whose Seq-aligns
    /// NCBI makes of those lists: LOSAT's refusal of the first with a title that posts, as where
    /// its reports read it (`shared::TitleReads::Reports`), else the reads of the titles that a
    /// subject without a Seq-align alone has. A deltablast batch of several queries has the reads
    /// of the failing call's query alone.
    #[cold]
    #[inline(never)]
    pub(super) fn prefetch_failure(
        &self,
        database: &BlastpDatabase,
        error: anyhow::Error,
        (hit_lists, batch): (&[Option<BlastpHitList>], std::ops::Range<usize>),
        traceback: Option<&[TracebackTitles]>,
    ) -> anyhow::Error {
        let reads: Vec<u32> = if let Some(traceback) = traceback {
            let queries = traceback.get(batch).unwrap_or_default().iter();
            if error.is::<ErrorAfterBatchReports>() {
                if let Some(refusal) = queries.clone().find_map(|titles| {
                    self.check_rank_title(database, titles.replaced?, shared::TitleReads::Reports)
                        .err()
                }) {
                    return refusal;
                }
            }
            queries
                .flat_map(|titles| titles.reads.iter().copied())
                .collect()
        } else {
            self.seq_align_reads(hit_lists, batch)
        };
        ErrorAfterBatchReports::of_seq_aligns(error, reads)
    }

    /// NCBI's posts of the titles that each batch of `batches` (the queries of each, with the
    /// batch's number in the run's record of its loads, `shared::BatchPrefetch::report_read`)
    /// reads where it makes the Seq-aligns of its final hit lists `hit_lists` (`read_titles`' order;
    /// `shared::batch_title_posts`), and where each batch's prefetch loads its subjects
    /// (`title_reads`: `shared::TitleReads::Prefetched`) the posts of those loads, each with the
    /// batch's first query; none where no reader met a title with a byte outside ' ' ..= '~'
    /// (`SeqDb::replaced_titles`). `traceback`: the reads of the lists before an app's cut of them
    /// after the traceback, by query, which NCBI's Seq-aligns and prefetch take; empty without one.
    /// `run_ends`: no later call of the run asks what the loads of `batches` leave, as this is its
    /// last, or `batches` lacks batches of the call that NCBI's run does not reach
    /// (`HitLoads::reaches_batch`).
    /// `delta_loads`: a call of deltablast's round 1, whose batch's loads come after the reads of
    /// all of its calls, adds its subjects there (`DeltaResult::title_loads`).
    /// `run_reads`: what the run reads of each subject by rank, by the walk of the call's reports,
    /// for the loads that LOSAT does not model (`shared::narrow_title_loads`);
    /// `None` for an app whose loads after its reports the walk does not hold (psiblast,
    /// deltablast, rpsblast).
    /// `loads_subject`: whether the run loads the subject of a rank for the queries of a batch
    /// (`check_loaded_titles`).
    pub(super) fn title_posts<'b>(
        &self,
        database: &BlastpDatabase,
        (hit_lists, traceback): (&[Option<BlastpHitList>], &[TracebackTitles]),
        batches: impl IntoIterator<Item = (&'b std::ops::Range<usize>, Option<usize>)>,
        (title_reads, run_ends): (shared::TitleReads, bool),
        delta_loads: Option<&std::sync::Mutex<Vec<HeaderLoad>>>,
        mut run_reads: Option<&mut dyn FnMut(usize) -> shared::RankReads>,
        loads_subject: &dyn Fn(std::ops::Range<usize>, usize) -> bool,
    ) -> Result<Vec<(usize, crate::report::diag_log::Posts)>> {
        let db = database.seqdb();
        let replaced = db.replaced_titles();
        let mut posts = Vec::new();
        let rank = |ordinal: u32| self.listed.ordinals.binary_search(&ordinal).ok();
        let parsed = |ordinal: u32| self.parsed.get(rank(ordinal)?)?.as_deref();
        let seen = self.seen();
        // What the load of a subject reads: its own record where the batch loads it by no
        // Seq-align id, nothing where the batch's scope finds it as a query (by the display id
        // too: it is that id, or not known).
        // `listed`: the batch's (rank, query) pairs in their order, made at the first subject that
        // the scope of one of its queries finds.
        let loaded_in = |(batch, listed): (
            &std::ops::Range<usize>,
            &std::cell::OnceCell<Vec<(usize, usize)>>,
        ),
                         ordinal: u32| {
            let listing = |rank: usize| {
                let listed = listed.get_or_init(|| {
                    let lists = hit_lists.get(batch.clone()).unwrap_or_default();
                    let mut listed: Vec<_> = report_pairs(lists)
                        .map(|(query, rank)| (rank, batch.start + query))
                        .collect();
                    listed.sort_unstable();
                    listed
                });
                listed[listed.partition_point(|&(of, _)| of < rank)..]
                    .iter()
                    .take_while(move |&&(of, _)| of == rank)
                    .map(|&(_, query)| query)
            };
            // Where no query of the batch finds it, not asked by its reports.
            let finds = |ordinal: u32| {
                seen.narrow(batch.clone()).finds_in_batch(ordinal)
                    && rank(ordinal).is_some_and(|rank| seen.hides_ordinal(listing(rank), ordinal))
            };
            let loads = |rank| loads_subject(batch.clone(), rank);
            match parsed(ordinal).filter(|_| rank(ordinal).is_some_and(loads)) {
                None => shared::LoadOf::Own,
                Some(subject) if !finds(ordinal) => shared::LoadOf::Parsed(subject),
                Some(subject)
                    if subject
                        .display_id()
                        .is_none_or(|id| id == subject.alignment_id()) =>
                {
                    shared::LoadOf::Found
                }
                Some(subject) => shared::LoadOf::Unsure(subject),
            }
        };
        let named = seen.any();
        // The title reads of a batch's Seq-aligns and its distinct subjects.
        let aligned_in = |batch: &std::ops::Range<usize>| -> (Vec<u32>, shared::BatchSubjects) {
            if traceback.is_empty() {
                let aligned = hit_lists.get(batch.clone()).unwrap_or_default();
                return (
                    self.seq_align_reads(hit_lists, batch.clone()),
                    shared::BatchSubjects::of(self.listed.header_reads(aligned)),
                );
            }
            let queries = traceback.get(batch.clone()).unwrap_or_default().iter();
            let aligned = queries
                .clone()
                .flat_map(|query| query.aligned.iter().copied());
            (
                queries
                    .flat_map(|query| query.reads.iter().copied())
                    .collect(),
                shared::BatchSubjects::of(aligned),
            )
        };
        if !replaced {
            // No load posts, but the batches' prefetches meet NCBI's cache of released blobs, as
            // `shared::batch_title_posts` models it where no title was met: a later call's batches
            // (the block search's) may meet a title that posts and find what it holds. A run that
            // ends in this call has no later one (and a held refusal may have ended the walk of
            // its unreached batches, `ParsedSubjects::hold`).
            if title_reads != shared::TitleReads::Prefetched || run_ends {
                return Ok(posts);
            }
            if !db.other_given() && !named {
                #[cfg(debug_assertions)]
                self.assert_seq_aligns(db, hit_lists, batches.into_iter().map(|(at, _)| at));
                for subjects in &self.seq_aligns.subjects {
                    db.prefetch_blobs(subjects);
                }
                return Ok(posts);
            }
        }
        for (batch, number) in batches {
            let listed = std::cell::OnceCell::new();
            let loaded = shared::ParsedOf {
                named,
                of: &|ordinal: u32| loaded_in((batch, &listed), ordinal),
            };
            let (reads, subjects) = aligned_in(batch);
            if !replaced {
                shared::LoadedRecords::of(db, subjects.listed(), loaded).prefetch_blobs(db);
                continue;
            }
            let title_reads = match delta_loads {
                Some(loads) => {
                    let read = shared::LoadedRecords::of(db, subjects.listed(), loaded);
                    let mut loads = loads.lock().expect("the batch's loads");
                    loads.extend(subjects.listed().iter().copied().map(HeaderLoad::own));
                    loads.extend(read.others);
                    shared::TitleReads::SeqAligns
                }
                None => title_reads,
            };
            // Whether the batch posts the call's warning of a UTF8String header on the
            // diagnostics: its read, where no load of the model posted it before
            // (`SeqDb::utf8_read_posts`).
            let utf8 = self
                .utf8
                .as_ref()
                .is_some_and(|read| batch.contains(&read.query))
                && db.utf8_read_posts();
            // Asked after the batches' prefetches: the run's record as the prefetch of the batch
            // (by its number in that record) began; none where the walk does not number it.
            let lookups = shared::PrefetchLookups::after_prefetch(&database.taxdb);
            let batch_posts = shared::batch_title_posts(
                db,
                reads.iter().copied(),
                utf8,
                Some(lookups.of_batch(number)),
                (title_reads, subjects.listed(), loaded),
                self.program,
            )?;
            // Before the next batch's reads. A batch that lists no subject loads none, so loads
            // still pending are not its own: they may be those of the call before (of the block
            // before), which this call's walk does not hold.
            if let (Some(reads), false) = (&mut run_reads, subjects.listed().is_empty()) {
                shared::narrow_title_loads(db, parsed, |ordinal| {
                    rank(ordinal).map_or(shared::RankReads::Loaded, &mut **reads)
                });
            }
            if !batch_posts.is_empty() {
                posts.push((batch.start, batch_posts));
            }
        }
        Ok(posts)
    }

    /// The subjects of `seq_aligns` are the distinct ones of `batches` in the final hit lists
    /// `hit_lists`, which hold the subjects with a Seq-align alone (`hit_list_to_seqalign_order`,
    /// after `read_titles` walked them).
    #[cfg(debug_assertions)]
    fn assert_seq_aligns<'b>(
        &self,
        db: &crate::seqdb::SeqDb,
        hit_lists: &[Option<BlastpHitList>],
        batches: impl IntoIterator<Item = &'b std::ops::Range<usize>>,
    ) {
        let mut read: Vec<Vec<u32>> = Vec::new();
        for batch in batches {
            let lists = hit_lists.get(batch.clone()).unwrap_or_default();
            let subjects = shared::BatchSubjects::of(self.listed.header_reads(lists));
            read.push(subjects.listed().to_vec());
        }
        // What the model keeps of each: from the last batch that fills the cache.
        let kept = |batches: &[Vec<u32>]| {
            let fills = |batch: &Vec<u32>| db.prefetch_fills_blobs(batch.len());
            let from = batches.iter().rposition(fills).unwrap_or(0);
            let mut kept = batches[from..].to_vec();
            kept.retain(|batch| !batch.is_empty());
            kept
        };
        assert_eq!(kept(&self.seq_aligns.subjects), kept(&read));
    }

    /// The Blast-def-line taxid of each reported subject by rank (0 for none and for a
    /// subject in no final hit list), which the XML2 and JSON formats write in the `Hit`
    /// description, and what the taxonomy database says about it (for a subject with parsed
    /// Seq-ids, about the taxid of each definition line: `shared::read_reported_taxonomy`).
    /// They are read apart from the titles, for those formats only.
    ///
    /// NCBI writes the scientific name of a taxid when it finds `taxdb.bti` on the search path
    /// (`data4xml2format.cpp x_InitCommon`, `blastxml2_format.cpp:380-386`; validity is not
    /// checked): `taxonomy[rank]` is then `Named`, or `NotFound` when the taxonomy database does
    /// not know the taxid (the description is the id alone). Without `taxdb.bti`, or without a
    /// taxid, `taxonomy` is empty. A taxonomy database that LOSAT cannot read as NCBI does is a
    /// refusal made here, before any byte is written (a scientific name of any bytes is written
    /// as NCBI's streams write it).
    ///
    /// NCBI's messages about the taxonomy database go to standard error: those of the loads are
    /// the batches' prefetches' or reads' (`report_prep::prefetch_reported_subjects`, modelled
    /// before this call); those of opening it where a `Hit`'s lookup opened it are returned as
    /// `TaxdbNotes`, which `write_blastp_xml` writes at the first `Hit` that asks, and those of the
    /// lookup of each `Hit` are written there too.
    ///
    /// Of the reported subjects, those that the reports load (`loads`, `hit_loads`: the reads of
    /// a subject whose `Hit` throws, and of one shown only after it, are never made; review 1 of
    /// line DBID pfoff-1, H1), and of the copies of one record that a `Hit` shows the one that
    /// names it alone (`shared::CopyReads::AtHit`). `opens`: whether the reports make their lookups here, not at a
    /// later arrival (a held report, `shared::read_reported_taxonomy`).
    pub(super) fn read_taxids(
        &self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        loads: &HitLoads,
        opens: bool,
    ) -> Result<(
        Vec<i32>,
        Vec<HitTaxonomy>,
        Vec<Vec<HitTaxonomy>>,
        shared::TaxdbNotes,
    )> {
        // NCBI's run ends before the batch whose read LOSAT refused, where the call is not
        // refused (`title_refusal`, line RG-XT item X7-2h-U12): no `Hit` of it or of a later batch
        // is written, and their subjects' headers are never read.
        let reached = self
            .refused_batch()
            .map_or(hit_lists.len(), |batch| batch.min(hit_lists.len()));
        let mut reported = Self::reported(&hit_lists[..reached]);
        reported.retain(|&rank| loads.loaded(rank));
        if self.holds_later_copies() {
            let lists = hit_lists[..reached].iter().map(std::slice::from_ref);
            let named = shared::named_hit_subjects(
                lists.map(Self::reported_ranks),
                |rank| self.parsed_subject(rank),
                shared::CopyReads::AtHit,
            );
            reported.retain(|rank| named.contains(rank));
        }
        shared::read_reported_taxonomy(
            &database.db,
            &database.taxdb,
            &self.listed.ordinals,
            &reported,
            &self.parsed,
            (self.program, opens),
        )
    }

    /// NCBI's messages about the taxonomy database when a query batch prefetches the subjects of
    /// its Seq-aligns, of ranks `ranks` (`shared::prefetch_messages`): BLASTP's are the subjects
    /// with rows in the batch's final hit lists (`reported_ranks`), the ones `read_taxids` reads;
    /// psiblast's those of its traceback hit lists, before its formatter's cut. Empty, and
    /// nothing read, without `taxdb.bti` on the search path. A taxonomy database that LOSAT
    /// cannot read as NCBI does, and a header whose taxid does not decode, are refused.
    pub(super) fn prefetch_messages(
        &self,
        database: &BlastpDatabase,
        ranks: impl IntoIterator<Item = usize>,
    ) -> Result<Vec<u8>> {
        shared::prefetch_messages(
            &database.db,
            &database.taxdb,
            ranks
                .into_iter()
                .map(|rank| (self.listed.ordinals[rank], self.parsed_subject(rank))),
            self.program,
        )
    }

    /// [`Self::prefetch_messages`] by subject (`shared::subject_read_texts`): the text of the
    /// first read of each subject of `ranks` that writes one (each the rank by which the writer
    /// asks for it and the rank that is read), with that first rank; `found(rank)`: the scope of the report's batch finds it as a query (`HitLoads::found`), so its read writes
    /// no text.
    pub(super) fn subject_read_texts(
        &self,
        database: &BlastpDatabase,
        ranks: impl IntoIterator<Item = (usize, usize)>,
        rows: (shared::RowLookups, &dyn Fn(u32) -> bool),
    ) -> Result<crate::report::query_warnings::QueryReads> {
        shared::subject_read_texts(
            &database.db,
            &database.taxdb,
            ranks.into_iter().map(|(key, rank)| {
                (
                    key as u32,
                    self.listed.ordinals[rank],
                    self.parsed_subject(rank),
                )
            }),
            rows,
            self.program,
        )
    }

    /// The open of the taxonomy database by the rows `rows` of the subjects of ranks `ranks`, the
    /// reports of a query batch whose prefetch is on, after it (`shared::RowLookups::open_after_prefetch`).
    /// A subject of `domain` (by rank, ascending: deltablast's domain sequences that NCBI's
    /// scope gives for subjects, `domain_shown`) asks by that sequence's record.
    pub(super) fn open_for_rows(
        &self,
        database: &BlastpDatabase,
        rows: shared::RowLookups,
        ranks: impl IntoIterator<Item = usize>,
        domain: &[(usize, crate::report::shown_bioseq::ShownBioseq)],
    ) -> Result<()> {
        rows.open_after_prefetch(
            &database.db,
            &database.taxdb,
            ranks.into_iter().map(|rank| {
                let record = match domain.binary_search_by_key(&rank, |&(shown, _)| shown) {
                    Ok(index) => Some(&*domain[index].1.record),
                    Err(_) => self.parsed_subject(rank),
                };
                (self.listed.ordinals[rank], record)
            }),
            self.program,
        )
    }

    /// LOSAT's refusal of a call's later format whose run alone stops at the prefetch of the batch
    /// of the subjects of ranks `ranks` (`ListedTitles::prefetch_stop`), where the call's first
    /// format prefetches nothing and goes on (`report_prep::other_call_reads`,
    /// `report_prep::other_stop_error`): in a call of several formats of the library or LOSAT Web
    /// it diverges the format, whose run alone gives its own error, or writes
    /// (`ReportOutputs::search_formats_alone`).
    pub(super) fn stop_refusal(&self, ranks: Vec<usize>) -> anyhow::Error {
        shared::later_stop_refusal(
            (ranks.into_iter()).map(|rank| (self.listed.ordinals[rank], self.parsed_subject(rank))),
            |ordinal| self.oids.oid(ordinal),
            self.program,
        )
    }

    /// The searched queries of the first batch of `batches` (each batch's searched queries, in
    /// order) whose prefetch is on (`prefetch`) and stops at a subject whose load throws NCBI's
    /// exception (`ParsedSubject::prefetch_stops`; the batch's one answer, `shared::batch_stops`):
    /// NCBI's prefetch stops the run there (`shared::batch_prefetch`), before that batch's reports
    /// and those of the batches after it. `ranks` gives the ranks whose Seq-align ids a batch's
    /// prefetch gives NCBI's map (psiblast's whole traceback hit lists), by its searched queries;
    /// `base`, the ordinal of the call's first query, which numbers the batches
    /// (`shared::BatchPrefetch::report_read`).
    pub(super) fn prefetch_stop<I: IntoIterator<Item = usize>>(
        &self,
        database: &BlastpDatabase,
        batches: &[std::ops::Range<usize>],
        (prefetch, base): (&shared::BatchPrefetch, usize),
        ranks: impl Fn(std::ops::Range<usize>) -> I,
        batch_scope: &dyn Fn(&std::ops::Range<usize>) -> crate::seqid::relation::QueryIndex,
    ) -> Option<std::ops::Range<usize>> {
        if self.parsed.is_empty() {
            return None;
        }
        batches
            .iter()
            .find(|span| {
                if span.is_empty() || !prefetch.prefetches(span.start) {
                    return false;
                }
                let scope = || batch_scope(span);
                shared::batch_stops(
                    &database.db,
                    ranks((*span).clone())
                        .into_iter()
                        .map(|rank| self.prefetch_subject(rank)),
                    &shared::PrefetchQueries::new(
                        span.start,
                        prefetch.report_read(span.start, base).batch,
                        &scope,
                    )
                    .finding(self.seen(), (*span).clone()),
                )
            })
            .cloned()
    }

    /// Whether the prefetch of the batch of the call's queries `span` (their hit lists `lists`)
    /// fails at a reported subject whose lookup throws on its id that the batch's scope does not
    /// find as a query (`shared::BatchPrefetch::prefetch_fails_in`, with the finds noted in these
    /// titles, `seen`, as `prefetch_warns` asks them): the `fails` of the call's
    /// `shared::BatchPrefetch` (`report_prep::report_values`) and the call's share of a deltablast
    /// batch's one prefetch (`blast_engine::call_share`).
    pub(super) fn prefetch_fails(
        &self,
        lists: &[Option<BlastpHitList>],
        span: std::ops::Range<usize>,
    ) -> bool {
        // The ordinal of a rank is read only for a subject whose lookup throws on its id (review 1
        // of line DBID dlz-thr-f0, N3).
        shared::BatchPrefetch::prefetch_fails_in(
            Self::reported_ranks(lists).map(|rank| (rank, self.parsed_subject(rank))),
            |rank| self.listed.ordinals[rank],
            &shared::PrefetchQueries::of_finds(self.seen(), span),
        )
    }

    /// Whether the prefetch of the call's batches `query_batches` (the call's hit lists
    /// `hit_lists`) of `database` can write NCBI's warning of its failure at all
    /// (`shared::BatchPrefetch::may_warn_among` of the batches' reported subjects, which
    /// `prefetch_warns` asks): where it is false, so is `prefetch_warns`, whatever finds these
    /// titles note, and `blast_engine::call_share` makes none for a call that takes no subject.
    pub(super) fn prefetch_may_warn(
        &self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        query_batches: &[crate::blastinput::seq_range::RangedBatch],
    ) -> bool {
        shared::BatchPrefetch::may_warn_among(
            &database.db,
            &database.taxdb,
            query_batches
                .iter()
                .filter_map(|batch| hit_lists.get(batch.searched.clone()))
                .flat_map(Self::reported_ranks)
                .map(|rank| self.parsed_subject(rank)),
        )
    }

    /// Whether the prefetch of the call's batches (`scopes.query_batches`, the call's hit lists
    /// `hit_lists`) of `database` writes NCBI's warning of its failure
    /// (`shared::BatchPrefetch::warns_among`, of the database's taxonomy database): of each batch's
    /// reported subjects, in the batch's scope (`BatchScopes::batch_scope`, as the call's own
    /// prefetch makes it) with the finds noted in these titles (`seen`), which the caller asks
    /// after the call's finds (`blast_engine::call_share`), for the share of a batch's one
    /// prefetch (`psi_round`'s `shared_prefetch`). The number of the batch in the run's record is
    /// not asked: the selection notes nothing.
    pub(super) fn prefetch_warns(
        &self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        scopes: super::report_prep::BatchScopes<'_>,
    ) -> Result<bool> {
        for batch in scopes.query_batches {
            let span = batch.searched.clone();
            let Some(lists) = hit_lists.get(span.clone()) else {
                continue;
            };
            let scope = || scopes.batch_scope(&span, false);
            let queries = shared::PrefetchQueries::new(span.start, None, &scope)
                .finding(self.seen(), span.clone());
            if shared::BatchPrefetch::warns_among(
                &database.db,
                &database.taxdb,
                Self::reported_ranks(lists).map(|rank| self.prefetch_subject(rank)),
                database.program,
                &queries,
            )? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The subject of rank `rank` as a batch's prefetch reads it (a protein has no strand).
    fn prefetch_subject(&self, rank: usize) -> shared::PrefetchSubject<'_> {
        shared::PrefetchSubject::unflipped(self.listed.ordinals[rank], self.parsed_subject(rank))
    }

    /// The posts of the prefetch of the batch of the queries `batch` (final hit lists `hit_lists`)
    /// and `queries` ([`ListedTitles::batch_prefetch`]), its failure named as the run's
    /// ([`ListedTitles::prefetch_failure`]): of the batch's reported ranks, or psiblast's of
    /// `traceback` (the batch's whole traceback hit lists, whose Seq-align ids NCBI's map counts,
    /// with the call's title reads before the cut, `traceback_titles`), all of which the prefetch
    /// reads but the copies that a hit does not show (`copies`, those that it loads,
    /// `report_prep::ReportPrep::prefetched_copies`; `None`: all), after LOSAT's refusals of them by `walk`
    /// ([`ListedTitles::check_prefetched_traceback`]; `taxids`: the taxonomy database is found).
    /// `walk` is the walk of the run whose prefetch this is, which also says where a load gives a
    /// subject its own record (`shared::PrefetchSubject::given`). The one form of the call's
    /// prefetch (`report_prep::prefetch_reported_subjects`) and of the run alone of the formats of
    /// another answer of `s_PreFetchSeqs` (`report_prep::other_answer_prefetch_posts`; line WQA's
    /// walk F2, piece (d)).
    pub(super) fn batch_prefetch_posts(
        &self,
        database: &BlastpDatabase,
        before: impl IntoIterator<Item = (usize, usize)>,
        (hit_lists, batch): (&[Option<BlastpHitList>], std::ops::Range<usize>),
        traceback: Option<(&[usize], &[TracebackTitles])>,
        copies: Option<&BTreeSet<usize>>,
        (taxids, walk): (bool, &HitLoads),
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        let loads = (database, walk);
        let loaded = |rank: &usize| copies.is_none_or(|copies| copies.contains(rank));
        let posts = match traceback {
            Some((traceback, _)) => {
                self.check_prefetched_traceback(database, traceback, (taxids, walk), queries)?;
                let ranks = traceback.iter().copied().filter(loaded);
                self.batch_prefetch(loads, before, ranks, queries)
            }
            None => {
                let ranks = Self::reported_ranks(&hit_lists[batch.clone()]).filter(loaded);
                self.batch_prefetch(loads, before, ranks, queries)
            }
        };
        let titles = traceback.map(|(_, titles)| titles);
        posts.map_err(|error| self.prefetch_failure(database, error, (hit_lists, batch), titles))
    }

    /// NCBI's prefetch of a query batch's subjects of ranks `ranks` on standard error
    /// (`shared::batch_prefetch`): the taxonomy texts of `prefetch_messages`, then the warning
    /// where the prefetch fails at a subject whose lookup fails (a protein has no strand); the
    /// stop of the batch of `queries` (`shared::batch_prefetch`), after the batches of the call
    /// before it, for which NCBI's BLAST database data loader loaded the subjects of ranks
    /// `before`, each with its batch's number (read only where the batch stops;
    /// `shared::batch_loads`, `shared::LoadedBefore::subjects`; the outfmt 5 reports before it,
    /// `shared::PrefetchQueries::after_xml_reports`). `ranks`: the reported subjects of a BLASTP
    /// batch; psiblast's whole traceback hit lists (`check_prefetched_traceback`), which NCBI's
    /// prefetch reads as BLASTP's reads its batch's subjects: every one that no query of the
    /// batch's scope takes the place of. `loads`: what the batch's prefetch gives for them in the
    /// run's one walk (`shared::PrefetchSubject::given`).
    pub(super) fn batch_prefetch(
        &self,
        (database, loads): (&BlastpDatabase, &HitLoads),
        before: impl IntoIterator<Item = (usize, usize)>,
        ranks: impl IntoIterator<Item = usize>,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_prefetch(
            &database.db,
            &database.taxdb,
            before
                .into_iter()
                .map(|(batch, rank)| (batch, self.prefetch_subject(rank))),
            ranks.into_iter().map(|rank| {
                self.prefetch_subject(rank)
                    .given(loads, (queries.batch, rank))
            }),
            self.program,
            &queries.with_warning(self.prefetch_warning),
        )
    }

    /// The subjects of ranks `ranks` that NCBI's BLAST database data loader loaded for a call's
    /// batches, as the run's record takes them (`BlastpDatabase::note_call_loads`): none where no
    /// subject has parsed Seq-ids (`ranks` is not asked then).
    pub(super) fn noted_subjects<I: IntoIterator<Item = usize>>(
        &self,
        ranks: impl FnOnce() -> I,
    ) -> impl Iterator<Item = shared::PrefetchSubject<'_>> {
        (!self.parsed.is_empty())
            .then(ranks)
            .into_iter()
            .flatten()
            .map(|rank| self.prefetch_subject(rank))
    }

    /// LOSAT's refusals of the subjects of ranks `ranks` of psiblast's traceback hit lists, which
    /// NCBI's prefetch reads by their Seq-align ids (`shared::prefetch_reads`) also beyond
    /// `-max_target_seqs`, where no report shows them, before `batch_prefetch` reads them all
    /// (the subjects that the reports show were refused before for all of these,
    /// `check_parsed_reports`). One that a query of the batch's scope (`queries`) takes the place
    /// of (`shared::PrefetchQueries::hides`: one that the scope finds as a query, or hides,
    /// `ParsedSubject::hidden_by_query`) is read by no load, and refused for nothing. One whose
    /// lookup throws on its id (`ParsedSubject::prefetch_fails`: the batch's prefetch fails there,
    /// and its reports load the subjects one by one after it,
    /// `shared::BatchPrefetch::loads_one_by_one`) is refused where the failing
    /// prefetch may have loaded another subject that NCBI's places take for its Seq-align id;
    /// one whose load throws NCBI's exception (`ParsedSubject::prefetch_stops`: a lookup that
    /// fails on a file, a Bioseq's build) is not refused: the batch's prefetch stops there
    /// (`shared::batch_prefetch`). A lookup that fails on a file with LOSAT's error and another
    /// sequence that NCBI can read for one and whose definition lines do not hold its Seq-align id
    /// (NCBI stops) are refused. With `taxids` (`taxdb.bti` on the search path), one for which
    /// the prefetch can read either of two sequences (`Prefetched::Another`) is refused where the
    /// taxonomy database's texts can differ between them (`shared::check_prefetched_parsed`,
    /// `LookupTexts::differ`). What NCBI's places give at the prefetch is the call's one walk's
    /// answer for this batch (`queries.batch`, its number in the run's record, and `hit_loads`,
    /// `HitLoads::prefetched`, whose batches prefetch the traceback hit lists,
    /// `ListedTitles::hit_loads`).
    pub(super) fn check_prefetched_traceback(
        &self,
        database: &BlastpDatabase,
        ranks: &[usize],
        (taxids, hit_loads): (bool, &HitLoads),
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<()> {
        let held = std::cell::OnceCell::new();
        for &rank in ranks {
            let Some(subject) = self.parsed_subject(rank) else {
                continue;
            };
            // A query of the batch's scope takes its place: the prefetch reads nothing of it
            // (`shared::PrefetchQueries::hides`).
            if queries.hides(self.listed.ordinals[rank], Some(subject), &held) {
                continue;
            }
            // A failing prefetch may have loaded each other subject of the batch, beyond the cut
            // too, before its failure (`ReportRead::prefetch_fails`, `HitLoads::prefetched`):
            // where one of them holds an id that NCBI's places take for the Seq-align id that
            // throws, its reports write that one's record for it.
            if subject.prefetch_fails() {
                if let Some(load @ crate::report::db_subject::HitLoad::Shown(_)) =
                    hit_loads.prefetched((queries.batch, rank))
                {
                    let reason = subject.fetched(false, load).err().unwrap_or_default();
                    return Err(shared::parsed_refusal(
                        self.oids.oid(self.listed.ordinals[rank]),
                        &format!(
                            "{reason}, and is in {}'s traceback hit list, whose batch's prefetch fails at it after it may have loaded that sequence (NCBI BLAST+ 2.17.0 prefetches the list also beyond -max_target_seqs, where no report shows it)",
                            self.program
                        ),
                        self.program,
                    ));
                }
            }
            if subject.prefetch_fails() || subject.prefetch_stops().is_some() {
                continue;
            }
            // Another sequence's blob that NCBI's places give is refused where its taxonomy texts
            // can differ (`shared::check_prefetched_parsed`).
            if let Some(load @ crate::report::db_subject::HitLoad::Shown(_)) =
                hit_loads.prefetched((queries.batch, rank))
            {
                shared::check_prefetched_parsed(
                    &database.db,
                    subject,
                    load,
                    (
                        self.listed.ordinals[rank],
                        shared::PrefetchLookups::now(&database.taxdb),
                    ),
                    false,
                    self.program,
                )?;
            }
            if let Err(reason) = shared::prefetch_reads(
                &database.db,
                self.listed.ordinals[rank],
                subject,
                taxids,
                false,
                self.program,
            )? {
                return Err(shared::parsed_refusal(
                    self.oids.oid(self.listed.ordinals[rank]),
                    &format!(
                        "{reason}, and is in {}'s traceback hit list, which NCBI BLAST+ 2.17.0 prefetches (also beyond -max_target_seqs, where no report shows it)",
                        self.program
                    ),
                    self.program,
                ));
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
    /// What psiblast's PSSM reads of its subjects by their Seq-align ids, made from the
    /// Seq-aligns of `hit_lists` before the formatter's cut to `-max_target_seqs` (PHI-BLAST's
    /// `phi`: of the first pattern occurrence's result, `PhiCall::pssm_input`, the PSSM's own
    /// input) (`PssmReads`): NCBI reads the letters of each Seq-align's range by its Seq-align id, also
    /// for subjects beyond the cut that no report shows, and only of the subjects with a
    /// Seq-align below `inclusion_ethresh` (`psi_round::included`). Following subjects whose
    /// Seq-align ids `Match` share a row of the PSSM's multiple alignment, each with the letters
    /// read by its own id (`psiblast::pssm::input_msa`). A subject's read is what NCBI's scope
    /// gets by its id (`shared::scope_bioseq`): its own letters, another sequence's, or none;
    /// LOSAT refuses where it does not read as NCBI (`ParsedSubject::pssm_read`, and another
    /// holder of the id that the scope can get instead) where a PSSM is made
    /// (`PssmReads::check`). A subject without parsed Seq-ids is read by its ordinal id
    /// (`gnl|BL_ORD_ID|n`): its own letters, or where deltablast's scope asks a domain database's
    /// loader first (`domain`: `-show_domain_hits` with a domain database of its own), the letters
    /// of the domain sequence that this loader serves for that id (`ListedTitles::domain_shown`,
    /// `pssm_holds`; probe `nn.it2` of line DBID item dlz fix 2). Where every load of a sequence with a positive taxid
    /// throws (`shared::TaxdbRun::load_throws`), a read whose load looks such a taxid up
    /// (`shared::blob_taxids`) gets none, with parsed Seq-ids or without. `prefetch`: whether
    /// each query's batch prefetches (the round's), which reads them all by their own ids before
    /// the PSSM; one whose prefetch is off or fails reads them one by one
    /// (`shared::BatchPrefetch::loads_one_by_one`, `ParsedSubject::pssm_read`'s `one_by_one`).
    /// `other`: the batches of the call's formats that prefetch by the other answer
    /// (`report_prep::OtherBatches`), whose own run makes the PSSM's loads by them.
    /// `taxids`: whether the batches look the subjects' taxids up (`taxdb.bti` on the search
    /// path); only then, and only for the queries whose batch loads one by one in either, does
    /// `pssm_load_texts` make the PSSM's loads of a query, from its reads in their order (every
    /// included subject of its input list, also those beyond the formatter's cut that no report
    /// shows) and the blobs of the reads that do not load the subject's own, kept here
    /// (`QueryLoads`, `PssmReads::other_blobs`). `domain`: the reads of the subjects without
    /// parsed Seq-ids are kept in `PssmReads::order` too (for `domain_reads`).
    pub(super) fn pssm_reads(
        &self,
        database: &BlastpDatabase,
        (hit_lists, phi): (&[Option<BlastpHitList>], Option<&super::phi_hooks::PhiCall>),
        (prefetch, other): (&shared::BatchPrefetch, Option<&shared::BatchPrefetch>),
        inclusion_ethresh: f64,
        (taxids, domain): (bool, bool),
    ) -> Result<PssmReads> {
        let mut reads = PssmReads::default();
        // The queries whose PSSM's reads can load a sequence that the batch did not read before
        // (`pssm_load_texts`).
        let keeps_loads = |query: usize| {
            taxids
                && (prefetch.loads_one_by_one(query)
                    || other.is_some_and(|other| other.loads_one_by_one(query)))
        };
        let any_loads = (0..hit_lists.len()).any(keeps_loads);
        // Every load of a sequence with a positive taxid throws (`shared::TaxdbRun::load_throws`):
        // the read of such a subject gets no letters, with parsed Seq-ids or without.
        let throws = database.taxdb.load_throws(&database.db);
        if self.parsed.is_empty() && !any_loads && !throws && !domain {
            return Ok(reads);
        }
        // The PSSM's input, one list per query as `hit_lists` (PHI-BLAST's: a copy of the first
        // pattern occurrence's), made only where a read is kept.
        let input = super::phi_hooks::PhiCall::pssm_input(phi, hit_lists);
        let hit_lists = &input[..];
        // The included subjects with parsed Seq-ids (each subject once: its HSPs follow each
        // other).
        let mut read: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        // The included subjects without them, where such a load throws.
        let mut by_ordinal: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        // By rank, the letters that the reads of the subjects with parsed Seq-ids take, of every
        // query (`pssm_subject_end`).
        let mut ends: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
        for (query, hit_list) in hit_lists.iter().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            let keep = keeps_loads(query);
            // Where the query's loads are made, its PSSM's reads in their order: every included
            // subject of its input list (`QueryLoads`).
            let mut loads = Vec::new();
            // The PSSM's reads of the query in their order (the call's walk reads them after the
            // query's report, and NCBI's places may give another sequence for one,
            // `pssm_holds`), each with the fewest letters from which a read of one of its
            // included Seq-aligns takes letters (`PssmAlignment::subject_end`), and the letters
            // that its reads take (`pssm_subject_end`).
            let mut order = Vec::new();
            for hsp_list in pssm_included(hit_list, inclusion_ethresh) {
                let parsed = self.parsed_subject(hsp_list.oid as usize).is_some();
                if parsed || domain {
                    let reach = hsp_list
                        .hsps
                        .iter()
                        .filter(|hsp| super::psi_round::included(hsp.e_value, inclusion_ethresh))
                        .map(|hsp| {
                            crate::algorithm::psiblast::pssm::PssmAlignment::of_hsp(hsp, 0)
                                .subject_end()
                        })
                        .min()
                        .unwrap_or(usize::MAX);
                    let end = pssm_subject_end(hsp_list);
                    let rank = hsp_list.oid as usize;
                    order.push((rank, reach, end));
                    let read_end = ends.entry(rank).or_insert(0);
                    *read_end = (*read_end).max(end);
                    if !parsed {
                        reads.unparsed.insert(rank);
                    }
                }
                if !parsed {
                    if throws {
                        by_ordinal.insert(hsp_list.oid as usize);
                    }
                } else {
                    read.insert(hsp_list.oid as usize);
                }
                if keep {
                    loads.push(hsp_list.oid);
                }
            }
            if keep {
                if reads.loads.len() <= query {
                    reads.loads.resize_with(query + 1, || None);
                }
                reads.loads[query] = Some(QueryLoads { ranks: loads });
            }
            if !order.is_empty() {
                reads.order.push((query, order));
            }
        }
        // The blob that each read of a subject with parsed Seq-ids loads, whose taxids NCBI looks
        // up there (`pssm_load_texts`), kept where it is not the subject's own.
        if !read.is_empty() {
            for rank in read {
                let Some(subject) = self.parsed_subject(rank) else {
                    continue;
                };
                let ordinal = self.listed.ordinals[rank];
                if let Some(found) = self.pssm_found_by_scope(&reads, rank) {
                    // NCBI's scope gives the query's Bioseq for the id and makes no lookup: the
                    // read takes the query's letters (`psi_round::SubjectKeys::letters`) and
                    // loads nothing (line RG-XT item X7-2d).
                    match found {
                        Ok(()) => {
                            reads.found.insert(rank);
                        }
                        Err(reason) => {
                            reads.refused.get_or_insert((
                                self.oids.oid(ordinal),
                                reason,
                                self.program,
                            ));
                        }
                    }
                    if any_loads {
                        reads.other_blobs.insert(rank, None);
                    }
                    continue;
                }
                // A lookup that fails on a file with NCBI's exception (a list of version 5
                // databases with and without the accession table), that throws on the id itself
                // (`gnl|PIG|abc`, line DBID pfoff-7), or that gives a sequence whose Bioseq's
                // build throws (this record or another, `ParsedSubject::bioseq_load_throws`, line
                // DBID pfoff-9): the read catches it, so the PSSM reads no letters (`Failed to
                // retrieve sequence`) and loads nothing.
                if subject.prefetch_stops().is_some() || subject.prefetch_fails() {
                    reads.read.insert(rank, None);
                    if any_loads {
                        reads.other_blobs.insert(rank, None);
                    }
                    continue;
                }
                // Also another holder of the id whose Bioseq the scope gets where it read it
                // before (`shared::ScopeBioseq::instead`).
                if let Err(reason) = subject.pssm_read() {
                    reads
                        .refused
                        .get_or_insert((self.oids.oid(ordinal), reason, self.program));
                    if any_loads {
                        reads.other_blobs.insert(rank, None);
                    }
                    continue;
                }
                let scope = shared::scope_bioseq(&database.db, ordinal, subject, self.program)?;
                if let Some(blob) = scope.taxonomy().filter(|_| throws) {
                    if !shared::blob_taxids(
                        &database.db,
                        ordinal,
                        Some(subject),
                        blob,
                        self.program,
                    )?
                    .is_empty()
                    {
                        reads.read.insert(rank, None);
                        if any_loads {
                            reads.other_blobs.insert(rank, None);
                        }
                        continue;
                    }
                }
                if any_loads && scope.taxonomy() != Some(ordinal) {
                    reads.other_blobs.insert(rank, scope.taxonomy());
                }
                match scope.letters() {
                    Some(blob) if blob == ordinal => {}
                    Some(other) => {
                        let end = ends.get(&rank).copied().unwrap_or(usize::MAX);
                        reads
                            .read
                            .insert(rank, self.pssm_letters(database, other, end)?);
                    }
                    None => {
                        reads.read.insert(rank, None);
                    }
                }
            }
        }
        // A subject without parsed Seq-ids is read by its ordinal id, which loads its own blob.
        for rank in by_ordinal {
            let ordinal = self.listed.ordinals[rank];
            if !shared::blob_taxids(&database.db, ordinal, None, ordinal, self.program)?.is_empty()
            {
                reads.read.insert(rank, None);
            }
        }
        Ok(reads)
    }

    /// How the scopes of the call's queries `queries` (those whose reports or reads reach the
    /// subject of rank `rank`) find a query for its Seq-align id
    /// (`report::query_bioseq::FoundFrom::hides_ordinal`: a `-parse_deflines` id or a generated
    /// one): `None` where none does, `Some(true)` where every one does (NCBI's scope gives the
    /// query's Bioseq), `Some(false)` where only some do (another Bioseq for the others). The
    /// queries are asked for (`queries`) only where the scope finds a query for any subject.
    fn queries_finding<I: Iterator<Item = usize> + Clone>(
        &self,
        queries: impl FnOnce() -> I,
        rank: usize,
    ) -> Option<bool> {
        let seen = self.seen();
        if !seen.any() {
            return None;
        }
        let queries = queries();
        let ordinal = self.listed.ordinals[rank];
        if seen.hides_ordinal(queries.clone(), ordinal) {
            return Some(true);
        }
        let mut queries = queries;
        queries
            .any(|query| seen.hides_ordinal([query], ordinal))
            .then_some(false)
    }

    /// Whether the scope of the queries whose PSSM reads the subject of rank `rank` (`reads`'
    /// order) finds a query for its Seq-align id (`report::query_bioseq::FoundFrom::hides_ordinal`:
    /// a `-parse_deflines` id or a generated one): `None` where no such query's scope finds it,
    /// `Some(Ok(()))` where every one does (NCBI's scope gives the query's Bioseq, whose letters
    /// the read takes), `Some(Err)` with the reason of LOSAT's refusal where only some do (NCBI
    /// reads the query's letters for those and the lookup's for the others; review 2 of line DBID
    /// hr-2a phase B, M1).
    fn pssm_found_by_scope(&self, reads: &PssmReads, rank: usize) -> Option<Result<(), String>> {
        let readers = reads
            .order
            .iter()
            .filter(move |(_, order)| order.iter().any(|&(read, ..)| read == rank))
            .map(|&(query, _)| query);
        if self.queries_finding(|| readers, rank)? {
            return Some(Ok(()));
        }
        let id = self
            .parsed_subject(rank)
            .map(|subject| String::from_utf8_lossy(&subject.alignment_fasta()).into_owned())
            .unwrap_or_default();
        Some(Err(format!(
            "has the Seq-align id {id}, which the scope of a query whose PSSM reads it finds as a query and that of another does not (NCBI BLAST+ reads that query's letters for the first)"
        )))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1380-1386
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:443-451
    // `CSeqDBVol::GetBioseq` returns a null Bioseq when the signed 32-bit `x_GetSequence` length
    // is less than 1 (zero or 2^31 or more), so `CSeqVector` throws and `x_GetSubjectSequence`
    // yields an empty sequence.
    /// The letters that psiblast's PSSM reads of the database sequence `ordinal` where NCBI's
    /// scope gives its Bioseq for a subject's Seq-align id, in NCBIstdaa (by the subject reader by
    /// ordinal id), up to `end` (`pssm_subject_end`: the end of the subject's ranges that the
    /// reads take), between two sentinels (`PssmReads::letters` reads them without);
    /// `None` where that Bioseq is null (`Failed to retrieve sequence`). Each read of an included
    /// Seq-align then takes them where they reach its range's end (`psiblast::pssm::input_msa`),
    /// which those up to `end` do as the whole sequence's do.
    fn pssm_letters(
        &self,
        database: &BlastpDatabase,
        ordinal: u32,
        end: usize,
    ) -> Result<Option<Vec<u8>>> {
        let len = database
            .db
            .protein_length_i32(ordinal)
            .map_err(|error| shared::database_error(error, self.program))?;
        if len < 1 {
            return Ok(None);
        }
        // In a buffer of exactly those letters and the sentinels (`SeqDb::x_read_protein_head`:
        // none of the pool's, which the reports keep for the subjects they show, and none past
        // the reads' end).
        database
            .db
            .x_read_protein_head(ordinal, end, (0, 0))
            .map(|(letters, _)| Some(letters))
            .map_err(|error| shared::database_error(error, self.program))
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299 (cited at
    // `report_prep::report_values`: a round's reports, then the PSSM for the next round)
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:411-451
    // The PSSM reads the range of each included Seq-align by its Seq-align id in the order of the
    // hit list, after the round's reports, in NCBI's scope of the query's batch and its BLAST
    // database data loader: a sequence loaded before that holds the id (by its handle in the
    // loader, or an id that the scope takes for it) is given without the lookup (probe of line
    // DBID pfoff-4's merge 7, `h2.Z.21.nb.it2.8`: `gi|5001|ref|NP_100001.1|`, read before
    // `ref|NP_100001.1|` of a list with a database without the accession table, is read for it;
    // `h2.G.21.b1.it2.8`: the second query's read, after the first query's PSSM loaded it), and
    // the read takes that sequence's letters (line DBID hr-3, review 5 of pfoff-4, M3). The read
    // is a `CSeqVector` of the Seq-align's subject range in that sequence: where its letters end
    // before the range does, the read throws, is caught, and NCBI writes `Failed to retrieve
    // sequence` as for a lookup that throws (review 5 of line DBID pfoff-4, H1: a 45-letter holder
    // of a read of 10..94 warns; 94 letters warn, 95 read them), which `input_msa` does per
    // Seq-align.
    /// The letters of psiblast's PSSM reads of `reads` (`PssmReads::order`) for which NCBI's places
    /// give another sequence (`HitLoads::read_after`, made by the call's one walk after each
    /// query's report: after the loads of the run's record, the batch's prefetch, also beyond
    /// `-max_target_seqs`, and the query's report, each query in the scope of its batch), kept in
    /// `reads` for the PSSMs (`PssmReads::letters`): that sequence's letters where the walk names it
    /// (`ShownBy::Holder`, `ShownBy::Weak`; `pssm_letters`). Returns LOSAT's refusal of the first
    /// such read that it does not make as NCBI, for after the reports' refusals: one for which the
    /// walk does not know the sequence (`ParsedSubject::pssm_held_reason`; but for a subject whose
    /// lookup fails on a file where the other sequence's letters end before every included
    /// Seq-align's range does, `PssmAlignment::subject_end`: every read throws either way, and the
    /// PSSM writes NCBI's warning), and one whose load can write texts that LOSAT does not model
    /// for it (`pssm_held_load_reason`). A round whose PSSM is made asks it.
    pub(super) fn pssm_holds(
        &self,
        database: &BlastpDatabase,
        reads: &PssmReads,
        walk: (&HitLoads, Option<(&BlastpDatabase, &[(usize, u32)])>),
        prefetch: &shared::BatchPrefetch,
    ) -> Result<Option<anyhow::Error>> {
        let (held, refusal) = self.pssm_held(database, reads, walk, prefetch)?;
        if reads.held.set(held).is_err() {
            bail!("internal error of LOSAT's PSIBLAST: the PSSM's reads were answered twice");
        }
        Ok(refusal)
    }

    /// [`Self::pssm_holds`]'s answers of the reads `reads` by the walk `hit_loads` of a throw
    /// answer of the call whose batches load as `prefetch` says, without keeping them: the
    /// letters by query and rank (`PssmReads::held`) and LOSAT's refusal. The call's first
    /// format's walk keeps them (`pssm_holds`); a library call compares those of its other throw
    /// answers with them (`report_prep::PssmApart`).
    pub(super) fn pssm_held(
        &self,
        database: &BlastpDatabase,
        reads: &PssmReads,
        (hit_loads, domain): (&HitLoads, Option<(&BlastpDatabase, &[(usize, u32)])>),
        prefetch: &shared::BatchPrefetch,
    ) -> Result<(PssmHeld, Option<anyhow::Error>)> {
        let mut held = std::collections::BTreeMap::new();
        let mut refusal = None;
        for (query, order) in &reads.order {
            for &(rank, reach, end) in order {
                // The query's scope gives a query for the id (`pssm_found_by_scope`): no place's
                // sequence is read; the read takes that query's letters
                // (`psi_round::SubjectKeys::letters`, line RG-XT item X7-2d).
                if self.queries_finding(|| std::iter::once(*query), rank) == Some(true) {
                    continue;
                }
                // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
                // deltablast's `-show_domain_hits`: the scope of the PSSM's read is the reports'
                // (`domain_shown`), so the read takes the domain sequence's letters (probe
                // `pzx.it2` of line DBID item dlz: those of a domain sequence shorter than the
                // Seq-align's range are not read, `Failed to retrieve sequence`, as for any
                // other sequence, `psiblast::pssm::input_msa`), also for a subject without parsed
                // Seq-ids, read by its ordinal id (probe `nn.it2` of item dlz fix 2).
                if let Some((domain_db, records)) = domain {
                    if let Ok(index) = records.binary_search_by_key(&rank, |&(shown, _)| shown) {
                        // A domain sequence that no report or prefetch of the call loaded is
                        // loaded by the read, whose lookups of its taxids can write texts or
                        // throw (`shared::TaxdbRun`), which LOSAT does not model for the
                        // domain database's loads.
                        if !hit_loads.loaded(rank)
                            && [domain_db, database].iter().any(|db| db.loads_can_post())
                        {
                            refusal.get_or_insert_with(|| {
                                shared::parsed_refusal(
                                    self.oids.oid(self.listed.ordinals[rank]),
                                    "has a Seq-align id that the domain database (-rpsdb) holds, \
                                     and only psiblast's PSSM reads it there, whose load looks \
                                     its taxids up in a taxonomy database that writes texts or \
                                     throws, which LOSAT does not model for the domain database",
                                    self.program,
                                )
                            });
                            continue;
                        }
                        held.insert(
                            (*query, rank),
                            self.pssm_letters(domain_db, records[index].1, end)?,
                        );
                        continue;
                    }
                }
                // A subject without parsed Seq-ids that the domain loader does not answer: its
                // read by its ordinal id loads its own blob (`pssm_reads`).
                let Some(subject) = self.parsed_subject(rank) else {
                    continue;
                };
                let Some(shown) = hit_loads.read_after(*query, rank) else {
                    continue;
                };
                let refused = |reason: &str| {
                    shared::parsed_refusal(
                        self.oids.oid(self.listed.ordinals[rank]),
                        reason,
                        self.program,
                    )
                };
                // A holder whose letters end before every included Seq-align's range, for a
                // subject whose lookup fails: each read throws and warns, whichever of the two
                // NCBI reads, as LOSAT's (the static read gives no letters), whatever the
                // holder's load writes (review 1 of line DBID hr-3, M2: before the refusal of
                // that load's texts, as before line DBID hr-3).
                if let Some(holder) = shown.holder().filter(|_| subject.lookup_throws().is_some()) {
                    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
                    // Clamp non-positive signed 32-bit `GetSeqLengthProt` lengths to 0
                    // (`pssm_letters`: then every range read throws and warns).
                    let letters = database
                        .db
                        .protein_length_i32(holder.ordinal())
                        .map_err(|error| shared::database_error(error, self.program))?;
                    if usize::try_from(letters.max(0)).unwrap_or(usize::MAX) < reach {
                        continue;
                    }
                }
                // The other sequence's load where the query's scope has not loaded it.
                if let Some(holder) = shown.holder() {
                    let load = (database, prefetch, *query);
                    if let Some(reason) = self.pssm_held_load_reason(load, rank, subject, holder)? {
                        refusal.get_or_insert_with(|| refused(&reason));
                        continue;
                    }
                }
                match (shown.holder(), shown.by()) {
                    // The scope finds no Bioseq for the id in the blob that the loader holds.
                    _ if shown.no_bioseq() => {
                        held.insert((*query, rank), None);
                    }
                    (Some(holder), ShownBy::Holder | ShownBy::Weak) => {
                        held.insert(
                            (*query, rank),
                            self.pssm_letters(database, holder.ordinal(), end)?,
                        );
                    }
                    _ => {
                        refusal.get_or_insert_with(|| refused(&subject.pssm_held_reason(shown)));
                    }
                }
            }
        }
        Ok((held, refusal))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1129-1140
    // (cited at `shared::blob_taxids`)
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513 (cited at
    // `shared::pssm_load_texts`)
    // A read that another sequence holds loads that sequence's blob where the query's scope has
    // not loaded it (the loader's `m_Ids` keeps it across the scopes of the run's queries and
    // rounds, `ResetScopeHistory` does not), and nothing where it has; LOSAT does not know which.
    // The load looks the taxids of the other sequence's lines up (`x_GetTaxonomy`): where such a
    // load throws or writes texts, and where a header with a UTF8String can post NCBI's warning,
    // the two give other bytes.
    /// LOSAT's reason to refuse psiblast's PSSM read of the subject of rank `rank` (`subject`) of
    /// the call's query `query` that the sequence `holder` holds, of `database` whose batches load
    /// as `prefetch` says: where the holder's load can post NCBI's warning of a UTF8String header
    /// (`SeqDb::scope_utf8_seen`), where it looks a positive taxid up (`shared::blob_taxids`) and
    /// such a load throws (`shared::TaxdbRun::load_throws`), or, in a batch that reads one by one
    /// (`shared::BatchPrefetch::loads_one_by_one`: a prefetch loaded it first elsewhere), writes
    /// a text (`shared::TaxdbRun::loads_write_texts`). `None` elsewhere: the read takes the
    /// holder's letters and writes nothing more (`pssm_load_texts`).
    fn pssm_held_load_reason(
        &self,
        (database, prefetch, query): (&BlastpDatabase, &shared::BatchPrefetch, usize),
        rank: usize,
        subject: &ParsedSubject,
        holder: crate::seqdb::DbSequence,
    ) -> Result<Option<String>> {
        let what = if database.db.scope_utf8_seen() {
            "its load can post NCBI's warning of a header that holds a UTF8String"
        } else {
            let taxids = || {
                shared::blob_taxids(
                    &database.db,
                    self.listed.ordinals[rank],
                    Some(subject),
                    holder.ordinal(),
                    self.program,
                )
                .map(|lookups| !lookups.is_empty())
            };
            let throws = database.taxdb.load_throws(&database.db);
            let texts = database.loads_can_post() && prefetch.loads_one_by_one(query);
            if !(throws || texts) || !taxids()? {
                return Ok(None);
            }
            if throws {
                "its load looks a taxid up in a taxonomy database that does not open, and throws"
            } else {
                "its load looks a taxid up in a taxonomy database whose lookups write texts among the PSSM's warnings"
            }
        };
        Ok(Some(format!(
            "has the Seq-align id {}, which database sequence {holder} also holds: psiblast's PSSM reads the subject by that id (also beyond -max_target_seqs), and where NCBI BLAST+ 2.17.0's scope of the query has not loaded that sequence, {what}, which LOSAT does not model for such a read",
            String::from_utf8_lossy(&subject.alignment_fasta())
        )))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1142-1182
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513 (cited at
    // `shared::pssm_load_texts`)
    // Where the batch's prefetch is off, the PSSM's read of a Seq-align id loads its blob where
    // no fetch of the run loaded it before, and `x_GetTaxonomy` looks each taxid of its
    // definition lines up; the texts of opening come with the run's first lookup. Such a lookup writes its text between the query's report
    // and the PSSM's warnings of the later reads (review 1 of line DBID pssmread, H1; review 2, H1:
    // a report that read the subject before, or any lookup of the run before for the texts of
    // opening, writes them there; review 3, H1: the reads by an ordinal id of the subjects without
    // parsed Seq-ids load the same way). NCBI's scope may load a sequence read before again
    // (`shared::pssm_load_texts`).
    /// NCBI's taxonomy texts of the PSSM's reads of query `query` (of the call) whose batch reads
    /// one by one, after that query's report read its subjects (`shared::prefetch_messages`):
    /// every read of the query's PSSM, in the order of the reads (`QueryLoads::ranks`, the
    /// included subjects of the PSSM's input list, `PhiCall::pssm_input`: PHI-BLAST's round 1
    /// reads the first pattern occurrence's alone, not the hit list that its reports show), with
    /// the texts of the lookups of its load (`shared::blob_taxids`, `shared::pssm_load_texts`,
    /// with the run's `TaxdbRun`; empty for none, and for a read that loads no blob), for
    /// `psiblast::pssm::PssmReadMessages::add_load_texts`; empty for a query whose loads
    /// `pssm_reads` does not make. Only this query's reads are made, here: none are kept for the
    /// batch. The lookups are the run's from then on. `held`: the reads that another sequence
    /// holds in the run of another throw answer than the lead walk's (`PssmReads::is_held`).
    pub(super) fn pssm_load_texts(
        &self,
        database: &BlastpDatabase,
        reads: &PssmReads,
        held: Option<&PssmHeld>,
        query: usize,
    ) -> Result<Vec<(u32, Vec<u8>)>> {
        let Some(Some(loads)) = reads.loads.get(query) else {
            return Ok(Vec::new());
        };
        let mut texts = Vec::new();
        for &rank in &loads.ranks {
            // A read that another sequence holds writes nothing (`pssm_held_load_reason`), nor
            // one that a found query's Bioseq answers, which no loader is asked for
            // (`PssmReads::found`).
            if reads.is_held(held, query, rank as usize) || reads.found.contains(&(rank as usize)) {
                texts.push((rank, Vec::new()));
                continue;
            }
            let ordinal = self.listed.ordinals[rank as usize];
            // A subject without parsed Seq-ids loads its own blob.
            let blob = match self.parsed_subject(rank as usize) {
                Some(_) => reads
                    .other_blobs
                    .get(&(rank as usize))
                    .copied()
                    .unwrap_or(Some(ordinal)),
                None => Some(ordinal),
            };
            let text = match blob {
                Some(blob) => {
                    let lookups = shared::blob_taxids(
                        &database.db,
                        ordinal,
                        self.parsed_subject(rank as usize),
                        blob,
                        self.program,
                    )?;
                    shared::pssm_load_texts(
                        &database.db,
                        &database.taxdb,
                        self.parsed_subject(rank as usize),
                        &lookups,
                        self.program,
                    )?
                }
                // The lookup read the header without a blob (`x_GetOid`'s check of the ids).
                None => shared::pssm_load_texts(
                    &database.db,
                    &database.taxdb,
                    self.parsed_subject(rank as usize),
                    &[],
                    self.program,
                )?,
            };
            texts.push((rank, text));
        }
        Ok(texts)
    }

    /// LOSAT's refusals of the subjects of ranks `ranks` that a batch's prefetch reads though its
    /// reports read nothing of them (the Seq-annots with `PRE_FETCH_SEQS_LIMIT=2147483647`, a
    /// table of fields that read nothing of the subject), with or without `taxdb.bti` on the
    /// search path (`shared::check_prefetched_parsed`, as BLASTX's, BLASTN's, TBLASTN's and
    /// TBLASTX's), by what the call's one walk's prefetch of this batch (`batch`, its number in
    /// the run's record) gave for each (`hit_loads`, `HitLoads::prefetched`). With it, a holder
    /// that NCBI's places give for the Seq-align id is refused where its taxonomy texts can
    /// differ from the subject's: `batch_prefetch` writes the texts of the blob that the
    /// subject's own lookup gives (`shared::prefetch_reads`), never the holder's. A lookup that
    /// fails is the batch's warning (`batch_prefetch`).
    pub(super) fn check_prefetched(
        &self,
        database: &BlastpDatabase,
        batch_start: usize,
        lists: &[Option<BlastpHitList>],
        (batch, hit_loads): (Option<usize>, &HitLoads),
    ) -> Result<()> {
        let seen = self.seen();
        // The answer depends on the rank alone: the rows of one subject's HSP list, which come
        // one after another, are checked once.
        let mut last = None;
        for rank in Self::reported_ranks(lists) {
            if last.replace(rank) == Some(rank) {
                continue;
            }
            if let Some(subject) = self.parsed_subject(rank) {
                let ordinal = self.listed.ordinals[rank];
                let seen_by_scope = seen.any()
                    && seen.hides_ordinal(
                        lists.iter().enumerate().filter_map(|(offset, hit_list)| {
                            let hit_list = hit_list.as_ref()?;
                            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                            hit_list.hsplist_array[..count]
                                .iter()
                                .any(|hsp_list| hsp_list.oid as usize == rank)
                                .then_some(batch_start + offset)
                        }),
                        ordinal,
                    );
                shared::check_prefetched_parsed(
                    &database.db,
                    subject,
                    hit_loads
                        .prefetched((batch, rank))
                        .unwrap_or(crate::report::db_subject::HitLoad::Loaded),
                    (ordinal, shared::PrefetchLookups::now(&database.taxdb)),
                    seen_by_scope,
                    self.program,
                )?;
            }
        }
        Ok(())
    }

    /// The ranks of the subjects with rows in `hit_lists` (the final hit lists).
    fn reported(hit_lists: &[Option<BlastpHitList>]) -> std::collections::BTreeSet<usize> {
        // Inserted one by one: collecting would first gather the rank of every HSP of every query
        // in a vector and sort it (with a scratch of the same size, as `BTreeSet::from_iter` does),
        // 8 MB for 1,000 queries of 500 hits, to keep a few hundred ranks.
        let mut reported = std::collections::BTreeSet::new();
        for rank in Self::reported_ranks(hit_lists) {
            reported.insert(rank);
        }
        reported
    }

    /// The rank of the subject of each row of `hit_lists`, in the order of the lists.
    pub(super) fn reported_ranks(
        hit_lists: &[Option<BlastpHitList>],
    ) -> impl Iterator<Item = usize> + '_ {
        Self::keyed_hsps((hit_lists, 0)).map(|(_, hsp)| hsp.s_idx as usize)
    }

    /// Every HSP of `hit_lists`, the lists of the queries from `first` on, in their order, with
    /// its key in the call's lists (query, list index, HSP index: `seqalign::EngineCounts`).
    fn keyed_hsps(
        (hit_lists, first): (&[Option<BlastpHitList>], usize),
    ) -> impl Iterator<Item = ((u32, u32, u32), &super::super::hsp::BlastpHsp)> + '_ {
        hit_lists
            .iter()
            .enumerate()
            .filter_map(move |(offset, hit_list)| Some((first + offset, hit_list.as_ref()?)))
            .flat_map(|(query, hit_list)| {
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                hit_list.hsplist_array[..count].iter().enumerate().flat_map(
                    move |(list_index, hsp_list)| {
                        hsp_list.hsps.iter().enumerate().map(move |(index, hsp)| {
                            ((query as u32, list_index as u32, index as u32), hsp)
                        })
                    },
                )
            })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904
    /// The ranks of the subjects of `hit_lists` (the lists of the queries from `first` on), one
    /// for each HSP whose row reads the subject (`rows`, by the HSP's identities as the table
    /// prints them, the Seq-align's `num_ident`: the engine's count of the call's
    /// `engine_counts`, 0 for every HSP of PHI-BLAST's, `seqalign::EngineCounts::num_ident`;
    /// psiblast's Seq-align holds -1 for none, blast_seqalign.cpp:1492-1496), where a query's
    /// report fetches them (`PRE_FETCH_SEQS_LIMIT`).
    pub(super) fn fetched_ranks<'l>(
        hit_lists: (&'l [Option<BlastpHitList>], usize),
        rows: crate::report::tabular::SubjectFetch,
        engine_counts: &'l EngineCounts,
    ) -> impl Iterator<Item = usize> + 'l {
        Self::keyed_hsps(hit_lists)
            .filter(move |&(key, hsp)| rows.reads(engine_counts.num_ident(key, hsp.num_ident)))
            .map(|(_, hsp)| hsp.s_idx as usize)
    }

    /// The subject id of the tabular formats (`sseqid`, `sacc`, `saccver`) of every
    /// listed subject, by rank (`shared::tabular_subject_id`); a
    /// subject without rows gets an empty id, one whose lookup fails none
    /// (`common::tabular::SubjectId`: `TabularSubjectId::Unknown`, a parsed subject's
    /// `ParsedSubject::tabular_ids`; `report::tabular::row_stop_end`). A subject with rows
    /// whose id LOSAT cannot write as NCBI is an error before any format is written where a
    /// tabular report `reads` the subject (`report::tabular::reads_subject`), else its ids are
    /// empty: a table of fields that read nothing of the subject prints none of them. The holders'
    /// records that the reports of some query batches only write (`scoped`,
    /// `ShownRecords::scoped`, line DBID hlb), whose ids the tables of those batches' queries read
    /// (`report_prep::HeldLetters::batch_holder`), are refused there as a subject's own.
    pub(super) fn tabular_subject_ids(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        reads: bool,
        scoped: &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
    ) -> Result<(
        Vec<crate::algorithm::common::tabular::SubjectId>,
        Vec<Option<[Arc<[u8]>; 2]>>,
    )> {
        // The tabular ids of the record `subject` in rank `rank`'s place, refused as the subject's.
        let parsed_ids = |rank: usize, subject: &ParsedSubject| {
            super::super::tabular::parsed_tabular_ids(subject, reads).map_err(|problem| {
                shared::parsed_refusal(
                    self.oids.oid(self.listed.ordinals[rank]),
                    &format!("has {problem}"),
                    self.program,
                )
            })
        };
        for (rank, _, bioseq) in scoped {
            parsed_ids(*rank, &bioseq.record)?;
        }
        let reported = Self::reported(hit_lists);
        let ranks = self.listed.ordinals.len();
        let mut ids: Vec<crate::algorithm::common::tabular::SubjectId> = Vec::with_capacity(ranks);
        // `sacc` and `saccver` of the subjects with parsed Seq-ids and of those with the general
        // id, by rank (empty without them; the others' are their `sseqid`).
        let mut accessions: Vec<Option<[Arc<[u8]>; 2]>> = Vec::new();
        // EXPERIMENT (LOSAT_X_BPLISTEDLEAN): one empty id for every subject without rows.
        let empty: Arc<[u8]> = Arc::from(&b""[..]);
        for rank in 0..ranks {
            if !reported.contains(&rank) {
                ids.push(Some(match self.shown {
                    ListedShown::Lean(_) => Arc::clone(&empty),
                    ListedShown::Records(_) => Arc::from(&b""[..]),
                }));
                continue;
            }
            let ordinal = self.listed.ordinals[rank];
            if let Some(subject) = self.parsed_subject(rank) {
                let found = parsed_ids(rank, subject)?;
                ids.push(found.as_ref().map(|[id, _, _]| Arc::from(id.as_slice())));
                if accessions.is_empty() {
                    accessions = vec![None; ranks];
                }
                accessions[rank] =
                    found.map(|[_, accession, version]| [Arc::from(accession), Arc::from(version)]);
                continue;
            }
            let id = match shared::tabular_subject_id(
                self.title(rank),
                self.source(rank),
                self.oids.oid(ordinal),
                true,
                self.program,
            ) {
                Err(_) if !reads => {
                    ids.push(Some(Arc::from(&b""[..])));
                    continue;
                }
                id => id?,
            };
            ids.push(match id {
                shared::TabularSubjectId::Unknown(_) => None,
                ref id => Some(Arc::from(id.id())),
            });
            if let shared::TabularSubjectId::General(_) = id {
                if accessions.is_empty() {
                    accessions = vec![None; ranks];
                }
                let accession: Arc<[u8]> = Arc::from(id.accession());
                accessions[rank] = Some([Arc::clone(&accession), accession]);
            }
        }
        Ok((ids, accessions))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-851
    /// The taxonomy of the custom tabular fields (`staxid`, `staxids`;
    /// `report::tabular::TabularTaxonomy::of_deflines`) of the reported subjects (those with
    /// rows in `hit_lists`), by rank: from the definition lines of a subject with parsed Seq-ids,
    /// else from its stored ones (`SeqDb::defline_set`, which keeps whether a line has a
    /// `taxid`); the other ranks are left empty, and so are those of the subjects that no report
    /// loads (`loads`: one whose load throws, whose rows keep the taxonomy of the rows before, one
    /// that no report reaches, and one that the scope of each report finds as a query, whose rows
    /// are the query's; NCBI reads none of their definition lines and looks none of their taxids
    /// up, `report::db_subject::HitLoads::loaded`). A subject for which the reports of some
    /// query batches only write a holder's record (`scoped`, `ShownRecords::scoped`, line DBID
    /// hlb) has its own record's taxonomy where a batch that writes that record loads it
    /// (`own_record_loaded`): the rows of those batches read it here, those of the holder's
    /// batches the holder's (`tabular::holder_values`). A header that does not decode is refused
    /// before the report, as BLASTN's (`common::tabular::tabular_taxonomy`).
    pub(super) fn tabular_taxonomy(
        &self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        (loads, scoped): (
            &HitLoads,
            &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
        ),
    ) -> Result<Vec<crate::report::tabular::TabularTaxonomy>> {
        use crate::report::tabular::TabularTaxonomy;
        let ranks = self.listed.ordinals.len();
        let mut taxonomy = vec![TabularTaxonomy::default(); ranks];
        for rank in Self::reported(hit_lists) {
            if rank >= ranks
                || !(loads.loaded(rank)
                    || Self::own_record_loaded(hit_lists, (loads, scoped), rank))
            {
                continue;
            }
            if let Ok(index) = self
                .ordinal_taxonomy
                .binary_search_by_key(&rank, |&(shown, _)| shown)
            {
                taxonomy[rank] = self.ordinal_taxonomy[index].1.clone();
                continue;
            }
            taxonomy[rank] = match self.parsed_subject(rank) {
                Some(subject) => TabularTaxonomy::of_deflines(subject.deflines()),
                None => {
                    let set = database
                        .db
                        .defline_set(self.listed.ordinals[rank])
                        .map_err(|error| shared::database_error(error, self.program))?;
                    TabularTaxonomy::of_deflines(&set.deflines)
                }
            };
        }
        Ok(taxonomy)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Whether a report of a query batch that writes the own record of the subject of rank `rank`
    /// loads it for its rows (`HitLoads::loaded_at`), where the reports of other batches write a
    /// holder's record for it (`scoped`, `ShownRecords::scoped`; line DBID hlb): NCBI's formatter
    /// empties its scope after each batch, so a batch without the holder loads the subject's own
    /// Bioseq, whose taxids its rows write, though the call's answer (`HitLoads::loaded`), of
    /// every batch's loads, does not load it. False at one test of `scoped` for every other
    /// subject (none where the call's reports are of one batch).
    fn own_record_loaded(
        hit_lists: &[Option<BlastpHitList>],
        (loads, scoped): (
            &HitLoads,
            &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)],
        ),
        rank: usize,
    ) -> bool {
        // Whether the reports of the scope `scope` write a holder's record for the subject.
        let holder_in = |scope: u32| {
            scoped
                .iter()
                .any(|(held, scopes, _)| *held == rank && scopes.contains(&scope))
        };
        scoped.iter().any(|(held, ..)| *held == rank)
            && hit_lists.iter().enumerate().any(|(report, hit_list)| {
                Self::reported_ranks(std::slice::from_ref(hit_list)).any(|listed| listed == rank)
                    && !holder_in(loads.scope_of(report))
                    && loads.loaded_at(report, rank)
            })
    }

    /// The listed subjects as the library's records name them (`shared::library_subject`); a
    /// subject without rows, which no record names, has an empty title.
    pub(super) fn library_subjects(
        &self,
        database: &BlastpDatabase,
    ) -> Result<Vec<crate::api::local_blast::ReportedSubject>> {
        let signal = crate::utils::stop::current();
        let stop = crate::utils::stop::Stop::of(&signal);
        (0..self.listed.ordinals.len())
            .map(|rank| {
                stop.check()?;
                #[cfg(test)]
                stop.note("library subjects");
                shared::library_subject(
                    &database.db,
                    self.title(rank),
                    self.source(rank),
                    self.listed.ordinals[rank],
                    self.parsed_subject(rank),
                    true,
                    self.program,
                )
            })
            .collect()
    }

    /// The holders' records `shown` of the call's first record set in the places of their subjects
    /// (`show_holders`). The subjects' own records leave those places, and each one's title by
    /// rank, which stays its own, lets its record go (`SubjectTitle::let_go`).
    pub(super) fn show_call_holders(
        &mut self,
        shown: &[(usize, crate::report::shown_bioseq::ShownBioseq)],
    ) {
        if let ListedShown::Lean(titles) = &mut self.shown {
            for (rank, _) in shown {
                titles[*rank].let_go();
            }
        }
        Self::show_holders(&mut self.parsed, shown);
    }

    /// The holders' records `shown` (by rank, `check_parsed_reports`) in the places of their
    /// subjects among the subjects with parsed Seq-ids `parsed` (a `ListedTitles`'): every writer
    /// reads a subject's record there (report::shown_bioseq). The record set of the call's one
    /// throw answer (`db_subject::RecordSets`), entered once.
    pub(super) fn show_holders(
        parsed: &mut [Option<Arc<ParsedSubject>>],
        shown: &[(usize, crate::report::shown_bioseq::ShownBioseq)],
    ) {
        if shown.is_empty() {
            return;
        }
        crate::report::db_subject::RecordSets::of_answers([shown
            .iter()
            .map(|(rank, bioseq)| (*rank, Some(Arc::clone(&bioseq.record))))
            .collect()])
        .enter(crate::report::db_subject::FormatAnswers::FIRST, parsed);
    }

    /// deltablast's `-show_domain_hits`: the domain sequences without parsed Seq-ids `shown` (by
    /// rank, `domain_shown`) in the places of their subjects among the listed titles: the stored
    /// title and source that every writer reads by rank (`shown`, `sources`;
    /// `report_prep::shown_of`, `tabular_subject_ids`, `stitles`) and the taxonomy
    /// (`tabular_taxonomy`). Their letters and lengths are `report_prep::HeldLetters`'.
    pub(super) fn show_ordinals(&mut self, shown: &[(usize, OrdinalShown)]) {
        let ranks = self.listed.ordinals.len();
        for (rank, sequence) in shown {
            let title = &sequence.title;
            match &mut self.shown {
                ListedShown::Records(records) => records[*rank].title.clone_from(&title.title),
                ListedShown::Lean(titles) => titles[*rank] = SubjectTitle::from(&title.title[..]),
            }
            self.replaced_title_bytes[*rank] = title.replaced_bytes;
            if !self.sources.is_empty() {
                self.sources[*rank] = Default::default();
            }
            shared::keep_source(&mut self.sources, *rank, ranks, title.source.clone());
        }
        self.ordinal_taxonomy = shown
            .iter()
            .map(|(rank, sequence)| (*rank, sequence.taxonomy.clone()))
            .collect();
    }

    /// Whether a listed subject is a copy of a record that an earlier one is too
    /// (`shared::is_later_copy`).
    pub(super) fn holds_later_copies(&self) -> bool {
        (self.parsed.iter().zip(&self.listed.ordinals))
            .any(|(parsed, &ordinal)| shared::is_later_copy(ordinal, parsed.as_deref()))
    }

    /// The subject of rank `rank` when it has parsed Seq-ids.
    pub(super) fn parsed_subject(&self, rank: usize) -> Option<&ParsedSubject> {
        self.parsed.get(rank).and_then(Option::as_deref)
    }

    /// The OID of the subject of rank `rank`.
    pub(super) fn oid(&self, rank: usize) -> crate::seqdb::Oid {
        self.oids.oid(self.listed.ordinals[rank])
    }

    /// The source from which NCBI makes the empty stored title of the subject of rank `rank`
    /// (`report::pairwise::stored_source`).
    pub(super) fn source(&self, rank: usize) -> &crate::report::defline::SourceTaxname {
        crate::report::pairwise::stored_source(&self.sources, rank as u32)
    }

    /// LOSAT's refusals of the subjects with parsed Seq-ids that the reports of the kinds asked for
    /// do not write as NCBI, before any format is written: a subject that NCBI's formatters cannot
    /// find by its Seq-align id where a format reads its Bioseq (`fetched`: outfmt 0 to 5, 13 to 16
    /// and a table whose fields read the subject, `BlastpReport::reads_subjects`;
    /// `ParsedSubject::fetched`), and a word of a title made from the taxids that a table prints
    /// (`words`, `ParsedSubject::check_printed_word`); the hits that the reports join are checked
    /// with the records returned (`check_joined_hits`). `finds_before`: whether the call is one of
    /// the block search's (LOSAT_X_BPQBLOCK), whose finds of a subject come after those of the
    /// blocks before (`BlastpDatabase::finds_after_calls`). `reads`: what the formats that read a
    /// subject's Bioseq write of it (`report::db_subject::BioseqReads`: its taxids or their
    /// names, 13 to 16, a table of taxonomy fields and the organism report). `hit_lists` are in the
    /// order of the reports. `loads`: what the reports do at each subject's `Hit` (`hit_loads`, the one answer: a `Hit`
    /// that throws, a subject that no report loads, one for which NCBI's places give another
    /// sequence); `domain`: by rank (ascending), the records of deltablast's domain sequences that
    /// NCBI's scope gives for subjects before `-db`'s loader is asked (`domain_shown`), which take
    /// the holders' place. Returns, by rank,
    /// the records of the holders and domain sequences that the reports write for subjects
    /// (`shown_record`), whose own checks are made here in each scope whose reports read the
    /// subject (`HitLoads::record_scopes`, `keep_shown`): those of every scope and those of some
    /// query batches only (`ShownRecords`); `holder_tables`: what the tables read of a holder
    /// besides its record (`shared::HolderTables`); `writers`: the call's reports as line RG item
    /// X7 sorts them (`shared::ShownHolders`).
    pub(super) fn check_parsed_reports(
        &self,
        (database, finds_before): (Option<&BlastpDatabase>, bool),
        hit_lists: &[Option<BlastpHitList>],
        fetched: bool,
        reads: crate::report::db_subject::BioseqReads,
        (loads, domain): (
            &HitLoads,
            &[(usize, crate::report::shown_bioseq::ShownBioseq)],
        ),
        (words, holder_tables, writers): (
            crate::report::tabular::PrintedIds,
            shared::HolderTables,
            &crate::report::query_bioseq::FoundWriters<'_>,
        ),
    ) -> Result<ShownRecords> {
        let mut shown_records = ShownRecords::default();
        if self.parsed.is_empty() {
            return Ok(shown_records);
        }
        if fetched {
            let seen = self.seen();
            let holders = database.map(|database| {
                // The holders of the reports of every batch (`shared::PrefetchLookups::unknown`).
                shared::ShownHolders::new(
                    database.seqdb(),
                    (crate::blastinput::app::Program::Blastp, Some(writers)),
                    self.program,
                    shared::PrefetchLookups::unknown(&database.taxdb),
                )
            });
            // The records of the scopes after the first that a subject's checks read (none
            // where the call's reports are of one scope).
            let mut others = Vec::new();
            for rank in Self::reported(hit_lists) {
                if let Some(subject) = self.parsed.get(rank).and_then(Option::as_ref) {
                    let ordinal = self.listed.ordinals[rank];
                    // The reports that list the subject.
                    let listing = || {
                        hit_lists
                            .iter()
                            .enumerate()
                            .filter_map(move |(query, hit_list)| {
                                let hit_list = hit_list.as_ref()?;
                                let count =
                                    hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                                hit_list.hsplist_array[..count]
                                    .iter()
                                    .any(|hsp_list| hsp_list.oid as usize == rank)
                                    .then_some(query)
                            })
                    };
                    let finds = seen.scope_finds(listing(), ordinal);
                    // A call of the block search asks the generated finds of the blocks before too.
                    // A search that shows every hit as its own sequence finds no query for a
                    // subject and loads no other sequence (`own`): its blocks leave no record.
                    let block_record = database.filter(|_| finds_before && !self.own);
                    let finds = match block_record {
                        Some(database) => database.finds_after_calls(ordinal, finds),
                        None => finds,
                    };
                    // And what the loads of the blocks before gave the subject: where the one
                    // call's record would write no holder though a load gave one (a throw of
                    // another batch), its checks refuse the subject with the other sequence of
                    // the first scope that gave one (of the last load, keeping one scope).
                    let refused_before = match block_record {
                        Some(database) if !loads.load_seen(rank, finds.every).1 => {
                            let keeps_scope = loads.keeps_one_scope();
                            let (prior, merged) = database.shown_after_calls(
                                ordinal,
                                loads.run_shown(rank),
                                keeps_scope,
                            );
                            prior
                                .filter(|_| merged.refuses(keeps_scope))
                                .map(|prior| (prior.shown.filter(|_| !keeps_scope), merged.shown))
                        }
                        _ => None,
                    };
                    let refuse_shown = |shown| {
                        shared::parsed_refusal(
                            self.oids.oid(ordinal),
                            &subject.shown_reason(shown),
                            self.program,
                        )
                    };
                    if let Some((Some(first), _)) = refused_before {
                        return Err(refuse_shown(first));
                    }
                    let domain_record = domain
                        .binary_search_by_key(&rank, |&(shown, _)| shown)
                        .ok()
                        .map(|index| &domain[index].1);
                    // The record in each scope whose reports read it (`HitLoads::record_scopes`:
                    // the call's one where its reports are of one scope), with its checks there.
                    let mut first = None;
                    for scope_loads in loads.record_scopes(rank, listing()) {
                        // Not where a held report's making loads the subject: that load asks the
                        // database's loader (`ScopeLoads::load_seen`).
                        let (load, seen_by_scope) = scope_loads.load_seen(rank, finds.every);
                        let shown = match &holders {
                            _ if domain_record.is_some() => domain_record.cloned(),
                            _ if refused_before.is_some() => None,
                            Some(holders) => self.shown_record(
                                holders,
                                scope_loads,
                                (rank, subject),
                                (holder_tables, finds),
                            )?,
                            None => None,
                        };
                        let written = crate::report::shown_bioseq::Written::of(
                            shown.as_ref(),
                            (ordinal, subject),
                            || load,
                        );
                        written
                            .record
                            .fetched_with_scope(
                                reads,
                                written.load,
                                written.seen_by_scope(seen_by_scope),
                            )
                            .map_err(|reason| {
                                shared::parsed_refusal(
                                    self.oids.oid(ordinal),
                                    &reason,
                                    self.program,
                                )
                            })?;
                        written
                            .record
                            .check_printed_word(true, words)
                            .map_err(|problem| {
                                shared::parsed_refusal(
                                    self.oids.oid(ordinal),
                                    &format!("has {problem}"),
                                    self.program,
                                )
                            })?;
                        let record = (scope_loads.scope(), shown);
                        match first {
                            None => first = Some(record),
                            Some(_) => others.push(record),
                        }
                    }
                    // No load of this call gave the other sequence: a call before did.
                    if let Some((_, Some(shown))) = refused_before {
                        return Err(refuse_shown(shown));
                    }
                    self.keep_shown(
                        &mut shown_records,
                        (rank, subject),
                        first,
                        &mut others,
                        loads,
                    )?;
                }
            }
        }
        Ok(shown_records)
    }

    /// The parsed subject that the reports write for the subject of rank `rank`, by which they
    /// tell the copies of one record among following hits with matching Seq-align ids
    /// (`QuerySections::joins`): in a call that holds its reports the subject's own record, by
    /// which the walk of the held reports joins them (`db_subject::held_hits`), else the record of
    /// its holder or domain sequence that every batch's reports write (`shown`:
    /// `ShownRecords::call`, ascending by rank, as `check_parsed_reports` keeps them, which
    /// `show_holders` puts in the subject's place), else its own (`None` for a subject without
    /// parsed Seq-ids). So two sequences whose holder is one record (NCBI's lookup of the second's
    /// Seq-align id gives the first) are the copies that the writer shows in one hit. A holder's
    /// record that only some batches write (`ShownRecords::scoped`) joins no hits: the writers join
    /// by the subjects' places, where the subject's own record stays. The one reading of the checks
    /// of the joined hits (`check_joined_hits`).
    pub(super) fn written_subject<'s>(
        &'s self,
        (shown, loads): (&'s ShownRecords, &HitLoads),
        rank: usize,
    ) -> Option<&'s ParsedSubject> {
        if loads.holds_reports() {
            return self.parsed_subject(rank);
        }
        match shown.call.binary_search_by_key(&rank, |&(held, _)| held) {
            Ok(index) => Some(shown.call[index].1.record.as_ref()),
            Err(_) => self.parsed_subject(rank),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3600-3632
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2122-2126
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2198
    /// `shared::check_joined_hits` of the hits of each query's report: of its list of `hit_lists`,
    /// in the order of the reports, or of PHI-BLAST's call `phi`, whose reports write one result
    /// per pattern occurrence, of each result (`PhiCall::lookup_results`). `joined`: how the call's
    /// formats join hits (`shared::JoinedHits`); `reading`: how its pairwise formats read them,
    /// with the sort of each (`PairwiseReading::with_later`; `None` without one), and `reads` what
    /// such a report reads of a query's result (`report_prep::pairwise_read_order`), asked only
    /// where a subject has an empty handle. Each subject is asked with its own record, whose
    /// Seq-align id NCBI compares, and with the record that the writer writes for it
    /// (`written_subject` of `shown`, the records that `check_parsed_reports` returns, and the
    /// loads `loads` of its reports): its own again in a call that holds its reports, whose walk
    /// joins their `Hit`s by it (`db_subject::held_hits`), so a sequence written as the record
    /// before it is refused there. `searched_base`: the run's searched query of the call's first
    /// (`BlastpRanges::searched_base`), by which the refusal numbers the query.
    pub(super) fn check_joined_hits(
        &self,
        searched_base: usize,
        (hit_lists, phi): (&[Option<BlastpHitList>], Option<&super::phi_hooks::PhiCall>),
        (joined, reading): (
            shared::JoinedHits,
            Option<crate::report::pairwise::PairwiseReading>,
        ),
        reads: impl Fn(
            usize,
            &Option<BlastpHitList>,
            crate::report::pairwise::PairwiseReading,
        ) -> crate::report::db_subject::PairwiseReads,
        (shown, loads): (&ShownRecords, &HitLoads),
    ) -> Result<()> {
        if self.own || self.parsed.is_empty() {
            return Ok(());
        }
        let subject = |rank: usize| {
            Some(shared::ListedRecord {
                ordinal: self.listed.ordinals[rank],
                own: self.parsed_subject(rank)?,
                written: self.written_subject((shown, loads), rank)?,
            })
        };
        for query in 0..hit_lists.len() {
            for result in super::phi_hooks::PhiCall::lookup_results(phi, hit_lists, query) {
                let Some(hit_list) = result else {
                    continue;
                };
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                shared::check_joined_hits(
                    searched_base + query,
                    (loads, query, joined),
                    // A list without HSPs is no hit.
                    hit_list.hsplist_array[..count]
                        .iter()
                        .filter(|hsp_list| !hsp_list.hsps.is_empty())
                        .map(|hsp_list| hsp_list.oid as usize),
                    subject,
                    (reading, |reading| Ok(reads(query, result, reading))),
                    (self.oids, self.program),
                )?;
            }
        }
        Ok(())
    }

    /// The record of the holder that the reports write for the subject of rank `rank` (with the
    /// record `subject`) where its loads give one (`shared::ShownHolders::shown`; `flags`: a
    /// table's light `slen`, the queries' scopes that find the subject): the holder's record of
    /// this call, by its rank. The reports read its letters and length too
    /// (`report_prep::HeldLetters`).
    fn shown_record(
        &self,
        holders: &shared::ShownHolders<'_>,
        loads: crate::report::db_subject::ScopeLoads<'_>,
        (rank, subject): (usize, &ParsedSubject),
        flags: (
            shared::HolderTables,
            crate::report::query_bioseq::ScopeFinds,
        ),
    ) -> Result<Option<crate::report::shown_bioseq::ShownBioseq>> {
        let ordinal = self.listed.ordinals[rank];
        holders.shown(loads, rank, (ordinal, subject), flags, self.seen())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `ParsedSubject::hidden_by_query`)
    /// Keeps in `shown` the records that the checks of the subject of rank `rank` (with the
    /// record `subject`) made in the scopes that read it (`check_parsed_reports`,
    /// `ShownRecords::keep`; `others` is left empty).
    /// A record of some batches only is refused where a batch of its scopes also finds the subject
    /// as a query (`HitLoads::found_in`): NCBI's scope gives that query, not a loaded holder, for
    /// the subject's Seq-align id there (`CallReads::found`), so the query's record
    /// (`report_prep::HeldLetters::found`) and the holder's would both claim one (query, rank).
    /// `HitLoads::record_scopes` leaves such scopes out; a held report loads in the scope of its
    /// making without that check (line DBID hlb O-3, `CallScopes::made`), so release builds
    /// refuse it too.
    fn keep_shown(
        &self,
        shown: &mut ShownRecords,
        (rank, subject): (usize, &ParsedSubject),
        first: Option<ScopeRecord>,
        others: &mut Vec<ScopeRecord>,
        loads: &HitLoads,
    ) -> Result<()> {
        let kept = shown.keep(rank, first, others);
        for (_, scopes, bioseq) in &shown.scoped[kept] {
            if scopes
                .iter()
                .any(|&scope| loads.found_in(loads.scope_reports(scope), rank))
            {
                return Err(shared::shown_holder_refusal(
                    self.oid(rank),
                    subject,
                    bioseq.source,
                    "in a query batch that has a query with the subject's Seq-align id",
                    self.program,
                ));
            }
        }
        Ok(())
    }

    /// What the XML2 and JSON reports of the final hit lists `hit_lists` (in the order of the
    /// reports) do at each subject's `Hit`, by rank (`HitLoads::of_call`, the one answer of the
    /// call), each report's entries the HSP lists of its results in the order that NCBI's
    /// formatter looks them up (`PhiCall::lookup_results`: PHI-BLAST's `phi`, by pattern
    /// occurrence): `prefetch` tells by query whether its batch loads one by one
    /// (`BatchPrefetch::report_read`); the `Hit`s are those that `blast_xml::write_blastp_xml`
    /// makes, of the lists with HSPs. `run`: what the run's formats do after a subject whose
    /// lookup throws (the answer `answer` of the run's formats, each format's as its run alone,
    /// `report_prep::run_answers`; every subject is loaded where it writes nothing,
    /// `FormatThrow::run`), at the rows that load it (by the HSPs' identities as the tables print
    /// them, the Seq-align's `num_ident` of the call's `engine_counts`, as `fetched_ranks`: none
    /// of PHI-BLAST's).
    /// A pairwise run (outfmt 0 to 4) reads of query `query` what its writer reads,
    /// `pairwise_reads(query)` (by rank), asked where its batch reads one by one. The reports come
    /// after the loads of the run's record on `database` (psiblast's rounds before, and the calls
    /// before whose loads it does not hold, `shared::TaxdbRun::loads_before`, the record of the
    /// throw answer `answer`, `db_subject::FormatAnswers`, whose walk it is), each query's report
    /// in the scope of its batch, numbered from `batch_base` (`BatchPrefetch::report_read`). The
    /// call's one walk (`HitLoads::of_noted`, with its `m_Ids` for psiblast's record of the round)
    /// also loads `call`: the further subjects of each
    /// batch's prefetch (psiblast's traceback hit lists beyond `-max_target_seqs`), the PSSM's
    /// reads after each query's report (`PssmReads::after_reads`) and a stopping batch's prefetch,
    /// whose answers the prefetch's checks (`check_prefetched_traceback`, `check_prefetched`,
    /// `batch_prefetch`) and the PSSM's (`pssm_holds`) read. The lines of a holder that no report
    /// names are read from `database` (`shared::holder_lines`).
    pub(super) fn hit_loads(
        &self,
        (database, batch_base, answer): (Option<&BlastpDatabase>, usize, usize),
        (hit_lists, phi, engine_counts): (
            &[Option<BlastpHitList>],
            Option<&super::phi_hooks::PhiCall>,
            &EngineCounts,
        ),
        prefetch: &shared::BatchPrefetch,
        (run, call): (
            crate::report::db_subject::FormatThrow,
            &crate::report::db_subject::CallReads,
        ),
        pairwise_reads: impl Fn(usize) -> crate::report::db_subject::PairwiseReads,
    ) -> (HitLoads, Option<crate::report::db_subject::WalkIds>) {
        // Every subject is loaded as itself, and no load ends the run.
        if self.own {
            return Default::default();
        }
        // The HSP lists of each result of the query's report, in the order of the lookups.
        let lists = |query: usize| {
            super::phi_hooks::PhiCall::lookup_results(phi, hit_lists, query)
                .iter()
                .map(|result| {
                    result.as_ref().map_or(&[][..], |hit_list| {
                        &hit_list.hsplist_array
                            [..hit_list.hsplist_count.min(hit_list.hsplist_array.len())]
                    })
                })
        };
        // `run` reads nothing where no lookup throws (without a subject of parsed Seq-ids:
        // `report_prep::call_answers`).
        let pairwise = run.run().is_some_and(|run| run.after.is_pairwise());
        let before =
            database.map_or_else(crate::report::db_subject::LoadsBefore::none, |database| {
                database
                    .taxdb
                    .loads_before(answer, prefetch.report_read(0, batch_base).batch)
            });
        HitLoads::of_noted(
            before,
            run,
            (0..hit_lists.len()).map(|query| {
                // A batch that prefetches loads every subject, in any order.
                let read = prefetch.report_read(query, batch_base);
                let one_by_one = read.one_by_one;
                let subjects = if pairwise && one_by_one {
                    crate::report::db_subject::ReportKeys::Pairwise(pairwise_reads(query))
                } else {
                    crate::report::db_subject::ReportKeys::Entries(
                        lists(query)
                            .flatten()
                            .map(|hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize))
                            .collect(),
                    )
                };
                (read, subjects)
            }),
            |rank| self.parsed_subject(rank),
            |query, mut entry| {
                // The entry's result, then its place there (one result but for PHI-BLAST), and
                // the most identities that its rows print (keyed by its place in the result).
                let mut results = lists(query);
                loop {
                    match results.next() {
                        Some(result) if entry < result.len() => {
                            break result[entry]
                                .hsps
                                .iter()
                                .enumerate()
                                .map(|(index, hsp)| {
                                    engine_counts.num_ident(
                                        (query as u32, entry as u32, index as u32),
                                        hsp.num_ident,
                                    )
                                })
                                .max();
                        }
                        Some(result) => entry -= result.len(),
                        None => break None,
                    }
                }
                .unwrap_or(0)
            },
            (call, &|holder| {
                database.and_then(|database| shared::holder_lines(&database.db, holder))
            }),
        )
    }

    /// The subjects' ordinal ids, by rank.
    pub(super) fn ordinals(&self) -> &[u32] {
        &self.listed.ordinals
    }

    /// The parsed subject of rank `rank` (`None` without parsed Seq-ids) and its ordinal id, for
    /// the scopes that may find its Seq-align id where a held report is made
    /// (`report_prep::arrival_finds`).
    pub(super) fn parsed_with_ordinal(&self, rank: usize) -> Option<(Arc<ParsedSubject>, u32)> {
        let subject = self.parsed.get(rank).cloned().flatten()?;
        Some((subject, self.listed.ordinals[rank]))
    }

    /// The `Hit` of the subject of rank `rank` in a held report that the call hands on
    /// (`HitLoads::held_out`): its parsed Seq-ids, ordinal id and the holder whose record the
    /// call's reports write for it (`loads`, `HitLoads::written_holder`, as
    /// `ListedTitles::check_parsed_reports` takes it).
    pub(super) fn held_hit(
        &self,
        rank: usize,
        loads: &HitLoads,
    ) -> crate::report::db_subject::HeldHit {
        crate::report::db_subject::HeldHit {
            subject: self.parsed.get(rank).cloned().flatten(),
            ordinal: self.listed.ordinals[rank],
            written: loads.written_holder(rank),
        }
    }

    /// The number of HSP lists of each of psiblast's traceback hit lists `hit_lists` (in the
    /// order of the reports) that its cut to `max_target_seqs` subjects keeps for every format,
    /// as NCBI's formatter counts them (`shared::joined_cut`): a copy of one record that follows
    /// another counts with it; two other parsed subjects that follow each other with matching
    /// Seq-align ids where the count reaches them are LOSAT's refusal (`searched_base` as
    /// `check_joined_hits` takes it).
    pub(super) fn joined_cut(
        &self,
        searched_base: usize,
        hit_lists: &[Option<BlastpHitList>],
        max_target_seqs: usize,
    ) -> Result<Vec<usize>> {
        lists_kept(hit_lists, max_target_seqs, |query, hsp_lists| {
            if self.parsed.is_empty() {
                return Ok(max_target_seqs);
            }
            shared::joined_cut(
                searched_base + query,
                max_target_seqs,
                hsp_lists.iter().map(|hsp_list| {
                    let rank = hsp_list.oid as usize;
                    self.parsed_subject(rank)
                        .map(|subject| (self.listed.ordinals[rank], subject))
                }),
                self.oids,
                self.program,
            )
        })
    }

    /// The `stitle` text of every listed subject, by rank: the stored title (an empty
    /// one is written `N/A` by the shared tabular writer, `report::tabular`).
    pub(super) fn stitles(&self) -> Vec<SubjectTitle> {
        match &self.shown {
            ListedShown::Records(records) => {
                records.iter().map(|record| record.title().into()).collect()
            }
            ListedShown::Lean(titles) => titles.clone(),
        }
    }

    /// LOSAT's rejection of the outfmt 0 titles that it does not write as NCBI, of the
    /// subjects that the report shows (`shown`, by rank): a title of punctuation that
    /// NCBI's `x_CleanAndCompress` reads past the end of when it makes the title of the
    /// description table (NCBI BLAST+ 2.17.0 crashes there), as for the records of a
    /// subject set (`check_shown_subject_titles`), and a title that NCBI makes from a source
    /// that LOSAT refuses (`shared::StoredTitle::check_shown_source`). A subject whose load
    /// throws (`loads`) shows only its Seq-align id (`shared::check_pairwise_parsed`).
    pub(super) fn check_shown_titles(
        &self,
        database: &BlastpDatabase,
        shown: impl IntoIterator<Item = usize>,
        loads: &HitLoads,
    ) -> Result<()> {
        for rank in shown {
            let ordinal = self.listed.ordinals[rank];
            match self.parsed_subject(rank) {
                Some(subject) => shared::check_pairwise_parsed(
                    subject,
                    loads.load(rank),
                    true,
                    database.db.taxdb_found(),
                    || self.oids.oid(ordinal),
                    self.program,
                )?,
                None => {
                    shared::check_shown_protein_title(
                        self.title(rank),
                        || self.oids.oid(ordinal),
                        self.program,
                    )?;
                    shared::source_name(
                        self.source(rank),
                        || self.oids.oid(ordinal),
                        self.program,
                    )?;
                }
            }
        }
        Ok(())
    }
}

/// The frame of psiblast's cut of its traceback hit lists `hit_lists` (in the order of the
/// reports) to `max_target_seqs` subjects (`PruneSeqalign`, cited at `shared::pruned_kept`): the
/// number of HSP lists that each list keeps, `max_target_seqs` for a missing list and for one of
/// at most `max_target_seqs` HSP lists, otherwise `kept(query, hsp_lists)` of its first
/// `hsplist_count` HSP lists (`query`: the list's index). The one frame of a database's cut
/// (`ListedTitles::joined_cut`) and of that of `-subject` records read with `-parse_deflines`
/// (`report_prep::records_joined_cut`); an error of `kept` ends the cut.
pub(super) fn lists_kept<E>(
    hit_lists: &[Option<BlastpHitList>],
    max_target_seqs: usize,
    mut kept: impl FnMut(
        usize,
        &[crate::algorithm::blastp::hsp::BlastpHspList],
    ) -> std::result::Result<usize, E>,
) -> std::result::Result<Vec<usize>, E> {
    hit_lists
        .iter()
        .enumerate()
        .map(|(query, hit_list)| match hit_list {
            Some(hit_list) => {
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                if count <= max_target_seqs {
                    Ok(max_target_seqs)
                } else {
                    kept(query, &hit_list.hsplist_array[..count])
                }
            }
            None => Ok(max_target_seqs),
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450 (cited at
// `algorithm::psiblast::pssm::input_msa`)
/// What psiblast's PSSM reads of the subjects that it includes, by rank, where that is not the
/// subject's own letters (`ListedTitles::pssm_reads`): for one with parsed Seq-ids another
/// sequence's letters in NCBIstdaa, or `None` for no sequence (NCBI's warning `Failed to retrieve
/// sequence`, and the row becomes the query's), which a subject without them also reads where its
/// load throws (`shared::TaxdbRun::load_throws`). `refused`: LOSAT's refusal of the first subject
/// whose read it does not make as NCBI, which stops a run where a PSSM is made (`check`). `loads`: by query
/// (of the call), what `ListedTitles::pssm_load_texts` needs to make the reads of a query whose
/// batch reads one by one with `taxdb.bti` on the search path (`QueryLoads`), `None` elsewhere;
/// `other_blobs`: then, the subjects with parsed Seq-ids whose read loads the blob of another
/// sequence (`shared::ScopeBioseq::taxonomy`), or none (`None`, also for a refused read), by rank.
/// `held`: the reads for which the call's walk gives another sequence after the query's report
/// (`ListedTitles::pssm_holds`), set once after the walk. The reads themselves are made one query
/// at a time, so the batch keeps no list of them.
#[derive(Default)]
pub(super) struct PssmReads {
    /// By rank, the letters of the reads that the lookup answers with another sequence's
    /// (`ListedTitles::pssm_letters`: between two sentinels), or `None` for no sequence.
    read: std::collections::BTreeMap<usize, Option<Vec<u8>>>,
    /// The OID, the reason and the program of the refusal.
    refused: Option<(crate::seqdb::Oid, String, &'static str)>,
    loads: Vec<Option<QueryLoads>>,
    other_blobs: std::collections::BTreeMap<usize, Option<u32>>,
    /// The queries (of the call) whose PSSM reads subjects with parsed Seq-ids, each with the
    /// ranks of those reads in their order, the fewest letters from which a read of one of the
    /// subject's included Seq-aligns takes letters (`PssmAlignment::subject_end`) and the letters
    /// that its reads take (`pssm_subject_end`): the call's walk reads them after the query's
    /// report (`after_reads`, `HitLoads::read_after`), and `ListedTitles::pssm_holds` answers
    /// those that another sequence holds (`held`). Where deltablast's scope asks a domain
    /// database's loader first, also the reads of subjects without parsed Seq-ids (`unparsed`),
    /// by their ordinal ids, which that loader can answer (`domain_reads`).
    order: Vec<(usize, Vec<(usize, usize, usize)>)>,
    /// The ranks of `order` without parsed Seq-ids: their reads by ordinal ids load each its own
    /// blob from `-db`'s loader where the domain loader serves nothing for them, which no other
    /// sequence holds, so the call's walk does not take them (`after_reads`).
    unparsed: std::collections::BTreeSet<usize>,
    /// The ranks of `order` whose Seq-align id the scope of every query whose PSSM reads them
    /// finds as a query (`ListedTitles::pssm_found_by_scope`): NCBI's scope gives that query's
    /// Bioseq without asking a loader, so the read takes its letters
    /// (`psi_round::SubjectKeys::letters`) and loads nothing: the call's walk does not take them
    /// (`after_reads`, `domain_reads`), nor the loads one by one
    /// (`ListedTitles::pssm_load_texts`; line RG-XT item X7-2d).
    found: std::collections::BTreeSet<usize>,
    /// By query (of the call) and rank, the letters of the reads that another sequence holds
    /// after the query's report (`ListedTitles::pssm_holds`: that sequence's, between two
    /// sentinels as `read`'s, or `None` for no sequence), before `read`; set where a PSSM is
    /// made, after the call's walk, for the round only (nothing of it outlives the call).
    held: std::sync::OnceLock<PssmHeld>,
}

/// By query (of the call) and rank, the letters of psiblast's PSSM reads that another sequence
/// holds after the query's report (`PssmReads::held`).
pub(super) type PssmHeld = std::collections::BTreeMap<(usize, usize), Option<Vec<u8>>>;

/// The PSSM's reads of a query whose loads `ListedTitles::pssm_reads` makes (`PssmReads::loads`):
/// `ranks`, the included subjects of the PSSM's input list (`PhiCall::pssm_input`), parsed or
/// not, in their order, also those beyond the formatter's cut that no report shows (NCBI's PSSM
/// reads them too), which `ListedTitles::pssm_load_texts` walks: the one producer of that order.
struct QueryLoads {
    ranks: Vec<u32>,
}

/// The letters of a sequence that psiblast's PSSM reads take for the subject of `hsp_list` (by
/// its Seq-align id): those before the end of the subject's range of any of its HSPs
/// (`PssmAlignment::subject_end`), of which `psiblast::pssm::input_msa` reads each included
/// Seq-align's range where they reach its end. `ListedTitles::pssm_letters` reads no more.
fn pssm_subject_end(hsp_list: &crate::algorithm::blastp::hsp::BlastpHspList) -> usize {
    hsp_list
        .hsps
        .iter()
        .map(|hsp| crate::algorithm::psiblast::pssm::PssmAlignment::of_hsp(hsp, 0).subject_end())
        .max()
        .unwrap_or(0)
}

/// Whether psiblast's PSSM includes the subject of `hsp_list`, so reads its letters: one of its
/// HSPs has an e-value below `inclusion_ethresh` (`psi_round::included`).
fn pssm_includes(
    hsp_list: &crate::algorithm::blastp::hsp::BlastpHspList,
    inclusion_ethresh: f64,
) -> bool {
    hsp_list
        .hsps
        .iter()
        .any(|hsp| super::psi_round::included(hsp.e_value, inclusion_ethresh))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:296-316
/// The subjects of `hit_list` that psiblast's PSSM includes (`pssm_includes`), in the Seq-aligns'
/// order, in which the PSSM reads them by their Seq-align ids: the one producer of the PSSM's reads, of a database's subjects (`ListedTitles::pssm_reads`) and of
/// the `-subject` records (`report_prep::RecordReads`).
pub(super) fn pssm_included(
    hit_list: &BlastpHitList,
    inclusion_ethresh: f64,
) -> impl Iterator<Item = &crate::algorithm::blastp::hsp::BlastpHspList> + '_ {
    let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
    hit_list.hsplist_array[..count]
        .iter()
        .filter(move |hsp_list| pssm_includes(hsp_list, inclusion_ethresh))
}

impl PssmReads {
    /// The ranks that the PSSM of each of the call's first `queries` queries reads by their
    /// Seq-align ids, in the order of the reads (`order`), for the call's walk
    /// (`db_subject::CallReads::after`): empty where no PSSM is made.
    pub(super) fn after_reads(&self, queries: usize) -> Vec<Vec<usize>> {
        self.reads_after(queries, |rank| !self.unparsed.contains(&rank))
    }

    /// The ranks that the PSSM of each of the call's first `queries` queries reads, in the order
    /// of the reads, with parsed Seq-ids and without (`unparsed`): those that deltablast's scope
    /// asks its domain database's loader for first (`ListedTitles::domain_shown`).
    pub(super) fn domain_reads(&self, queries: usize) -> Vec<Vec<usize>> {
        self.reads_after(queries, |_| true)
    }

    /// The subjects with parsed Seq-ids that the PSSMs load by their Seq-align ids, each rank with
    /// the call's query whose PSSM reads it.
    pub(super) fn loaded(&self) -> std::collections::BTreeSet<(usize, usize)> {
        let queries = self.order.iter().map(|(query, _)| query + 1).max();
        let reads = self.after_reads(queries.unwrap_or(0)).into_iter();
        reads
            .enumerate()
            .flat_map(|(query, ranks)| ranks.into_iter().map(move |rank| (rank, query)))
            .collect()
    }

    /// The ranks of `order` that each of the call's first `queries` queries reads from a place
    /// (not a found query's Bioseq, `found`), of those that `keep` takes.
    fn reads_after(&self, queries: usize, keep: impl Fn(usize) -> bool) -> Vec<Vec<usize>> {
        let mut after = vec![Vec::new(); queries];
        for (query, order) in &self.order {
            if let Some(reads) = after.get_mut(*query) {
                reads.extend(
                    order
                        .iter()
                        .map(|&(rank, ..)| rank)
                        .filter(|&rank| keep(rank) && !self.found.contains(&rank)),
                );
            }
        }
        after
    }

    /// LOSAT's refusal of the reads, where a PSSM is made (`-out_pssm` and `-out_ascii_pssm`, and
    /// a round that makes the next round's PSSM).
    pub(super) fn check(&self) -> Result<()> {
        match &self.refused {
            Some((oid, reason, program)) => Err(shared::parsed_refusal(
                *oid,
                // The PSSM of psiblast's rounds, also deltablast's (`program`: the run's name).
                &format!(
                    "{reason}, and is in {}'s PSSM, whose letters NCBI BLAST+ 2.17.0 reads by that id (also beyond -max_target_seqs)",
                    program.to_ascii_lowercase()
                ),
                program,
            )),
            None => Ok(()),
        }
    }

    /// The letters that the PSSM of the call's query `query` reads by the Seq-align id of the
    /// subject of rank `s_idx`: another sequence's that holds the id after the query's report
    /// (`held`), else what the lookup gives (`read`): another sequence's, `None` for no sequence,
    /// or `own()` (its own letters).
    /// `apart`: the reads that another sequence holds by an apart answer's walk
    /// (`ListedTitles::pssm_held`, `SubjectKeys::held`), in place of `held`.
    pub(super) fn letters<'s>(
        &'s self,
        apart: Option<&'s PssmHeld>,
        query: usize,
        s_idx: u32,
        own: impl FnOnce() -> Result<std::borrow::Cow<'s, [u8]>>,
    ) -> Result<Option<std::borrow::Cow<'s, [u8]>>> {
        let held = (self.held_of(apart)).and_then(|held| held.get(&(query, s_idx as usize)));
        match held.or_else(|| self.read.get(&(s_idx as usize))) {
            Some(read) => Ok(read
                .as_deref()
                .map(|between| std::borrow::Cow::Borrowed(&between[1..between.len() - 1]))),
            None => own().map(Some),
        }
    }

    /// The reads that another sequence holds, as the call's first format's walk answered them
    /// (`ListedTitles::pssm_holds`; `None` before).
    pub(super) fn held(&self) -> Option<&PssmHeld> {
        self.held.get()
    }

    /// Whether the PSSM of the call's query `query` reads the subject of rank `rank` from another
    /// sequence that holds its Seq-align id after the query's report (`held`, or by an apart
    /// answer's walk `apart`, as `letters` reads them): that read loads none of the subject's blob
    /// (`ListedTitles::pssm_load_texts`, the run's record of loads), and it gives the PSSM
    /// another sequence's letters or none (fact (c) of `archive_reads::ReadKeys`).
    pub(super) fn is_held(&self, apart: Option<&PssmHeld>, query: usize, rank: usize) -> bool {
        (self.held_of(apart)).is_some_and(|held| held.contains_key(&(query, rank)))
    }

    /// The reads that another sequence holds by the walk whose PSSM reads them: an apart
    /// answer's (`apart`), else the call's lead walk's (`held`). One owner for `letters` and
    /// `is_held`.
    fn held_of<'s>(&'s self, apart: Option<&'s PssmHeld>) -> Option<&'s PssmHeld> {
        apart.or_else(|| self.held.get())
    }
}

#[cfg(test)]
#[path = "database_tests.rs"]
mod tests;
