//! The database path of BLASTX (`-db NAME`): the search of an NCBI BLAST protein database,
//! as NCBI BLAST+ 2.17.0 `blastx -db NAME -num_threads 1` searches it
//! (PD-LOSAT-DATABASE-SEARCH, P1 and P1.1).
//!
//! What differs from the search of a FASTA subject set (`-subject`):
//!
//! - the subjects are the stored bytes of the database, read in blocks where they are searched
//!   (`x_db_stream.rs`, through `subjects::Subjects::Stream`) by ordinal id and checked where
//!   they are first read (`XStreamDb::x_check`, the checks of `BlastxDatabase::x_check_stores`);
//!   the set-level numbers are the index's (total, count, longest) and 10 for the shortest
//!   sequence (D1);
//! - a database that cannot be read fails the first query batch with a valid context, after
//!   the reports of the batches before it (NCBI does not search a batch without one), with the
//!   check's first error in ordinal order;
//! - after each batch's search, the titles of its reported sequences are read in NCBI's
//!   order and the batch's hit lists are renamed to ranks over records of those sequences
//!   (`ReportedSubjects::for_batch`), so the report writers keep indexing by subject;
//! - the reports show the database (`BlastxDatabase::pairwise_database`, `name`), the subject
//!   ids made from the stored titles, and `stitle`.
//!
//! The search, the composition redo and the report writers are those of the `-subject`
//! path. The opening of the database, the reader's errors and the rules for the stored
//! titles are shared with BLASTP, BLASTN and TBLASTN (`algorithm::common::database`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use anyhow::Result;

use super::input::FastaRecord;
use super::runtime::BatchResults;
use super::subjects::Subjects;
use super::PROTEIN_SUBJECTS;
use crate::algorithm::common::database::{self as shared, PreliminaryReadError};
use crate::algorithm::common::held_database::{HeldDatabase, SearchDatabase};
use crate::algorithm::rps_search::engine::RpsRunState;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::blast_xml::HitTaxonomy;
use crate::report::db_subject::ParsedSubject;
use crate::report::pairwise::PairwiseDatabase;
use crate::report::subject_titles::SubjectTitle;
use crate::report::tabular::SubjectFetch;
use crate::seqdb::{SeqDb, SeqType};

// The longest subject BLASTX searches in one piece (NCBI's `MAX_DBSEQ_LEN`, blast_gapalign.h:54;
// the one copy of the macro).
pub(super) use crate::core::subject_split::MAX_DBSEQ_LEN;

/// Sequences whose lengths `BlastxDatabase::x_open_stream` reads with one read of the index (64 KiB
/// of offsets). No NCBI counterpart; the size changes nothing but the number of reads.
const X_LENGTHS_PER_READ: u32 = 16_384;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:115-119
/// The letter of each NCBIstdaa byte.
const NCBISTDAA_TO_AMINOACID: &[u8; 28] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

/// The database of a `-db` search: the opened database and its name as NCBI keeps it
/// (`BlastxArgs::database_name`: the `-db` value without white space at its ends).
pub(crate) struct BlastxDatabase {
    pub(crate) db: SeqDb,
    name: Vec<u8>,
    /// The taxonomy database of the run and the taxids its volumes have looked up (XML2 and
    /// JSON, and the batches' prefetch of outfmt 0, 5, 6 and 7), kept across the query batches
    /// of the run.
    taxdb: shared::TaxdbRun,
    /// The reads where NCBI makes its formatter (`shared::FormatterReads`, `read_at_formatter`):
    /// whether the database has parsed Seq-ids, and the numbers the statistics read
    /// (`SeqDb::statistics`: a total that is not positive reads the length of OID 0 there, line
    /// RG T8n).
    formatter_reads: shared::FormatterReads,
    /// The program that LOSAT's refusals of the database name (`args::ProgramName::refusal`:
    /// BLASTX, RPSTBLASTN, or the running application where it runs a BLASTX strategy), also
    /// those of its stream's reads and of a subject's length (`x_db_stream::XStreamDb`,
    /// `too_long`).
    pub(crate) program: &'static str,
    /// What rpstblastn's searches of this database keep from search to search (`rps_state`).
    rps_state: std::sync::Mutex<RpsRunState>,
}

/// The BLASTX database of a call (line LIB-SESSION `Held`, `api::held::HeldDatabases`): opened by
/// the call's first search and read by each later one (`BlastxDatabase::open_held`).
pub(crate) type HeldBlastx = HeldDatabase<BlastxDatabase>;

impl SearchDatabase for BlastxDatabase {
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

    /// `program` is the opening's; no field of its own is made again. `rps_state` stays: it holds
    /// what the volumes' files were when they were checked, and each search checks a changed one
    /// again (`RpsVolumeSetup::open`). What each search sets for itself
    /// (`reading_tax_names`, `showing_gis`, `keeping_scope`, `with_mt_stop_at_negative`)
    /// `local::open_search_database` sets after the opening. The stream of the sequences
    /// (`x_db_stream::XStreamDb`) and the reported subjects (`ReportedSubjects`) are each search's
    /// own.
    fn begin_own_fields(&mut self) {
        let Self {
            db: _,
            name: _,
            taxdb: _,
            formatter_reads: _,
            program: _,
            rps_state: _,
        } = self;
    }
}

impl BlastxDatabase {
    /// What rpstblastn's searches of this database keep from search to search (`RpsRunState`),
    /// held by one search at a time.
    pub(crate) fn rps_state(&self) -> std::sync::MutexGuard<'_, RpsRunState> {
        self.rps_state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    /// `-show_gis` for the subjects of the reports (`ParsedSubject::showing_gis`).
    pub(crate) fn showing_gis(mut self, show_gis: bool) -> Self {
        self.db.set_reports_show_gis(show_gis);
        self
    }

    /// Whether the search looks its subjects' names up (`shared::TaxdbRun::set_reads_tax_names`).
    pub(crate) fn reading_tax_names(mut self, reads_tax_names: bool) -> Self {
        self.taxdb
            .set_reads_tax_names(&mut self.db, reads_tax_names);
        self
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// Sets whether multithreaded DB-split scans stop at the first negative-length OID.
    pub(crate) fn with_mt_stop_at_negative(mut self, stop: bool) -> Self {
        self.db.set_mt_stop_at_negative(stop);
        self
    }

    /// Whether NCBI's formatter keeps its scope across query batches (`SeqDb::set_formatter_keeps_scope`: BLAST XML, outfmt 5).
    pub(crate) fn keeping_scope(mut self, keeps: bool, record_keeps: Option<bool>) -> Self {
        self.db.set_formatter_keeps_scope(keeps);
        self.taxdb.set_record_keeps_scope([record_keeps]);
        self.taxdb.set_single_round_scope(true);
        self
    }

    /// The database and the run of its taxonomy lookups.
    pub(super) fn taxdb_run(&self) -> (&SeqDb, &shared::TaxdbRun) {
        (&self.db, &self.taxdb)
    }

    /// Whether no read of the run can write a text about its subjects
    /// (`shared::TaxdbRun::reads_are_silent`).
    pub(super) fn reads_are_silent(&self) -> bool {
        self.taxdb.reads_are_silent(&self.db)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259
    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:191
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch, after the reads of
    /// every format (`native::reported_batch`, `format_reads::OwnReads`;
    /// `shared::TaxdbRun::reset_scope`).
    pub(crate) fn reset_scope(&self) {
        self.taxdb.reset_scope();
    }

    /// Opens the database of `-db name` (`algorithm::common::database::open_database`) with the
    /// command line's errors. The formatter's opening of each name and its reads are made too
    /// (`open_at_formatter`, `read_at_formatter`), as a search makes them before it searches.
    #[cfg(test)]
    pub(crate) fn open(name: impl AsRef<[u8]>, settings: &ApplicationSettings) -> Result<Self> {
        let database = Self::open_restricted(
            name.as_ref(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            super::args::ProgramName::BLASTX,
        )?;
        database.open_at_formatter(None, "blastx", None, None, &mut std::io::sink())?;
        database.read_at_formatter()?;
        Ok(database)
    }

    /// `open` with the database restricted to the taxid or seqid list `list` of the command
    /// line, and with the id of the database mask `mask` checked (`-db_soft_mask`,
    /// `-db_hard_mask`; series NP, M4b) (`shared::restrict_database`, whose warnings go to
    /// `diagnostics`), for the program `program`: the run's posts have the prefix
    /// `ProgramName::app` (NCBI's lower-case name of the running application), LOSAT's refusals
    /// name `ProgramName::refusal` (`BlastxDatabase::program`). No header is read: the search
    /// reads the first headers where NCBI makes its formatter (`read_at_formatter`).
    pub(crate) fn open_restricted(
        name: &[u8],
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
        program: super::args::ProgramName,
    ) -> Result<Self> {
        let (refusal, posts) = (program.refusal, program.app);
        // rpstblastn's database is an RPS database (`ProgramName::of`).
        let profiles = if program.upper == super::args::ProgramName::RPSTBLASTN.upper {
            crate::seqdb::SearchProfiles::Rps
        } else {
            crate::seqdb::SearchProfiles::None
        };
        let db = shared::open_restricted(
            &shared::SearchOpening {
                name,
                seqtype: Self::SEQTYPE,
                settings,
                list,
                mask,
                profiles,
                program: refusal,
                app: posts,
            },
            None,
            diagnostics,
        )?;
        Ok(Self {
            db,
            name: name.to_vec(),
            taxdb: shared::TaxdbRun::running(posts),
            formatter_reads: shared::FormatterReads::of(settings),
            program: refusal,
            rps_state: Default::default(),
        })
    }

    /// The database of the search in `held` (line LIB-SESSION `Held`, [`HeldDatabase::open`]): the
    /// one opened by an earlier search of the call, as a fresh opening, else `open_restricted`,
    /// kept in `held` for the later searches. `stream` and `archive` take the opening's writes;
    /// `first_query_ordinal` is the run's place of the search's first query.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn open_held(
        held: &mut HeldBlastx,
        name: &[u8],
        first_query_ordinal: usize,
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        (stream, archive): (
            &mut dyn std::io::Write,
            Option<&crate::report::archive::ArchiveHandle>,
        ),
        program: super::args::ProgramName,
    ) -> Result<Self> {
        // No opening is made before the search: BLASTN's mixer sizes no batch of this program.
        let database = held.open(
            name,
            first_query_ordinal,
            stream,
            archive,
            |diagnostics, _| {
                Self::open_restricted(name, settings, list, mask, diagnostics, program)
            },
        )?;
        // RPSTBLASTN's opening gives its database other files and lines than BLASTX's
        // (`SearchProfiles::Rps`): the searches of a call or session are one program's.
        debug_assert_eq!(database.program, program.refusal);
        Ok(database)
    }

    /// The reads of the database where NCBI makes its formatter (`shared::FormatterReads::read`:
    /// the check of its Seq-ids; a database with parsed Seq-ids is read, line DBID ID2a): once,
    /// right after the search's check of the XInclude formats (`native::run`, `local`).
    pub(crate) fn read_at_formatter(&self) -> Result<()> {
        self.formatter_reads.read(&self.db, self.program)
    }

    /// The prefix of the run's posts (`shared::TaxdbRun::prefix`): the running application's name.
    pub(crate) fn post_prefix(&self) -> Option<String> {
        self.taxdb.prefix(self.program)
    }

    /// Whether a list kept no sequence of the database (`SeqDb::filtered_empty`).
    pub(crate) fn filtered_empty(&self) -> bool {
        self.db.filtered_empty()
    }

    /// The numbers the statistics read, with NCBI's types (`SeqDb::statistics`), as read at the
    /// formatter (`read_at_formatter`).
    pub(crate) fn statistics(&self) -> crate::seqdb::DbStatistics {
        self.formatter_reads.statistics()
    }

    /// The taxids of the search's list (`SeqDb::list_taxids`).
    pub(crate) fn list_taxids(&self) -> &[i32] {
        self.db.list_taxids()
    }

    /// The GIs of the search's list (`SeqDb::list_gis`).
    pub(crate) fn list_gis(&self) -> &[i64] {
        self.db.list_gis()
    }

    /// Whether the database has parsed Seq-ids, as read at the formatter (`read_at_formatter`): a
    /// batch can then refuse one of its subjects (`ReportedSubjects::for_batch`).
    pub(crate) fn parsed_seqids(&self) -> bool {
        self.formatter_reads.parsed_seqids()
    }

    /// The `-db` value as NCBI keeps it.
    pub(crate) fn name(&self) -> &[u8] {
        &self.name
    }

    /// Whether `taxdb.bti` resolves on NCBI's search path, so that the XML2 and JSON formats
    /// write the scientific name of a taxid (`SeqDb::taxdb_found`) and the batches' prefetch
    /// reads the taxonomy database (`ReportedSubjects::batch_prefetch`); asked once for the
    /// run (`shared::TaxdbRun::found`).
    pub(crate) fn taxdb_found(&self) -> bool {
        self.taxdb.found(&self.db)
    }

    /// NCBI's posts of the titles that a batch's Seq-aligns of the subjects `aligned` read and of
    /// its loads (what the run's reports read, and the batch's distinct `subjects`;
    /// `shared::batch_title_posts`, asked before the batch's prefetch: the run's record as it is,
    /// `shared::PrefetchLookups::now`).
    pub(crate) fn batch_title_posts(
        &self,
        aligned: impl IntoIterator<Item = u32> + Clone,
        utf8_posted: bool,
        title_reads: shared::TitleReads,
        subjects: &[u32],
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_title_posts(
            &self.db,
            aligned,
            utf8_posted,
            Some(shared::PrefetchLookups::now(&self.taxdb)),
            (
                title_reads,
                subjects,
                // A load reads the subject itself (`shared::read_own_header`).
                shared::ParsedOf::NONE,
            ),
            self.program,
        )
    }

    /// Whether NCBI's header caches of the run go on from batch to batch and the walk of a batch's
    /// reports holds its loads: not RPSTBLASTN's, whose caches NCBI makes for each batch and volume
    /// (`shared::TitleReads::of_outfmts`).
    fn walk_holds_title_loads(&self) -> bool {
        self.program != super::args::ProgramName::RPSTBLASTN.refusal
    }

    /// NCBI's warning of a failed prefetch, which names the running application `app`
    /// (`shared::prefetch_warning`).
    pub(crate) fn prefetch_warning(&self, app: &str) -> Vec<u8> {
        shared::prefetch_warning(app)
    }

    /// Whether a later query batch of an XML, XML2 or JSON run could still refuse a taxonomy
    /// database record (`algorithm::common::database::taxdb_may_refuse`: every sequence's taxid
    /// looked up once, before the first byte).
    pub(crate) fn taxdb_may_refuse(&self) -> bool {
        shared::taxdb_may_refuse(&self.db)
    }

    /// Whether a later query batch of a run that writes BLAST XML or an XML2 or JSON document
    /// could still be refused, which only the batch's hits show, so that the run holds what it
    /// writes until its epilog (the command line's document, `native::run_inner`; every format of
    /// a library call, `local::report_batches`) and the refusal follows no byte:
    /// - with `taxdb.bti` on the search path, a taxonomy database record (`taxdb_may_refuse`);
    /// - with parsed Seq-ids, one of the batch's subjects (`ReportedSubjects::for_batch`).
    ///
    /// The taxids of every sequence are looked up here, once (DECISIONS 32); the usual run, in
    /// which none would be refused, writes batch by batch.
    pub(crate) fn later_batch_may_refuse(&self) -> bool {
        self.taxdb_found() && self.taxdb_may_refuse() || self.parsed_seqids()
    }

    /// What the `Database:` lines of outfmt 0 show (title, date, real totals).
    pub(crate) fn pairwise_database(&self) -> PairwiseDatabase {
        shared::pairwise_database(&self.db)
    }

    /// `pairwise_database` of a search masked with `mask` (`None`: not masked): each name's
    /// algorithm, which the `Masked using:` lines show (`shared::pairwise_database_masked`).
    pub(crate) fn pairwise_database_masked(
        &self,
        mask: Option<&crate::blastinput::db_mask::ResolvedMask>,
    ) -> PairwiseDatabase {
        shared::pairwise_database_masked(&self.db, mask.map(|mask| mask.shown.as_slice()))
    }

    /// The formatter's opening of each name of the database, with the database masking `option`
    /// (`shared::open_names_at_formatter`; line D35-E1 step 3b): its warnings and lines go to
    /// `diagnostics` (as messages of the archive `archive`), and the masking's program options to
    /// `archive` and `strategy`. Every search of the database makes it, masked or not, before it
    /// asks for the names' records (`pairwise_database`).
    pub(crate) fn open_at_formatter(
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

    /// LOSAT's refusals of the search masked with `mask` (`ResolvedMask::check_losat_limits`), for
    /// a search with the options `options` (its word and window).
    pub(crate) fn check_mask_limits(
        &self,
        mask: &crate::blastinput::db_mask::ResolvedMask,
        options: &super::args::ResolvedOptions,
    ) -> Result<()> {
        mask.check_losat_limits(
            &self.db,
            self.program,
            // LOSAT's translation gives no residue 0 (a codon with a base it does not know is
            // X, `utils::genetic_code::GeneticCode::get`), so the lookup table holds no word
            // with it.
            crate::blastinput::db_mask::HardScan::Protein {
                word: options.word_size,
                window: options.window_size,
                zero_words: false,
            },
        )
    }

    // A database without sequences (makeblastdb builds none; a volume whose index holds no
    // sequence): NCBI opens it, writes the outfmt 0 prolog, reads the first query batch and
    // fails in that batch's preliminary search, where its reader cannot map the sequence
    // file (BLASTP's `-db`, fixture `LOSAT/tests/seqdb/db/empty`).
    // No NCBI counterpart for the lengths (NCBI takes the longest from the volumes' index headers,
    // seqdbimpl.cpp:128-136, cited at `SeqDb::max_length`): the choices that read the longest
    // (`x_subject_flow::offsets_stay_below_2_30`, `search_core`'s limit, `x_bx_mem`) take the
    // value the check counted, also where a damaged header says less (with a `-window_size` near
    // 2^28 that header chose the kept tables of 2 GiB a thread).
    /// What the search needs of the database before the first query batch, without reading its
    /// sequences: `(longest, scan_count)`, where `longest` is the residues of the longest sequence
    /// from the index's offsets (`SeqDb::x_protein_lengths_i32`; 4 bytes a sequence where the
    /// check read the residues) and `scan_count` is the number of included ordinals before NCBI's
    /// multithreaded DB-split negative-length stop (`seqdbimpl.cpp:324-373,684-710`), folded into
    /// the same single pass over `.pin` offsets so unfiltered runs pay zero extra `.pin` scans.
    /// The empty database's error, and the check's (`x_check_stores`) where the longest is above
    /// `MAX_DBSEQ_LEN` or the index cannot be read, belong to the first query batch with a valid
    /// context, which the caller fails with it. The search checks each sequence where it first
    /// reads it (`XStreamDb::x_check`).
    #[cfg(test)]
    pub(crate) fn x_open_stream(&self) -> Result<(usize, usize)> {
        self.x_open_stream_with_long(false)
    }

    /// What the search needs of the database before the first query batch, without reading its
    /// sequences: `(longest, scan_count)`, allowing subjects longer than `MAX_DBSEQ_LEN` when
    /// `allow_long` is true (`-db_hard_mask`, where the hard-chunk loop splits and merges them).
    pub(crate) fn x_open_stream_with_long(&self, allow_long: bool) -> Result<(usize, usize)> {
        if self.db.first_oid_read_fails() {
            return Err(PreliminaryReadError::from_static("Database memory map file error").into());
        }
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
        // A list that includes no OID leaves no block, but NCBI's multithreaded DB-split scan
        // still reads the raw OIDs of the iteration range (`SeqDb::mt_check_scan_without_blocks`),
        // whose error replaces the warning of the empty database.
        self.db
            .mt_check_scan_without_blocks()
            .map_err(|error| shared::search_read_error(error, self.program))?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
        let stop_at_negative = self.db.mt_stop_at_negative();
        let limit = self.db.num_seqs();
        let mut longest = 0;
        let mut first = 0;
        let mut scan_count = limit as usize;
        'scan: while first < limit {
            let end = limit.min(first.saturating_add(X_LENGTHS_PER_READ));
            let Some(range) = self.db.x_block_range(first, end) else {
                break;
            };
            if stop_at_negative {
                match self.db.x_mt_gap_stopped_before(range) {
                    Ok(true) => {
                        scan_count = first as usize;
                        break 'scan;
                    }
                    Ok(false) => {}
                    Err(_) => {
                        return x_check_whole(&self.db, self.program, allow_long)
                            .map(|l| (l, self.db.num_seqs() as usize))
                    }
                }
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:699-707
            // Proteins whose NCBI 32-bit length is <= 0 (`0`, `>= 2^31`, or non-ascending offsets)
            // are skipped at 1 thread and do not contribute to the searchable longest sequence;
            // negative lengths terminate the scan in multithreaded DB-split mode.
            let lengths = match self.db.x_protein_lengths_i32_range(range) {
                Ok(lengths) if !lengths.is_empty() => lengths,
                _ => {
                    return x_check_whole(&self.db, self.program, allow_long)
                        .map(|l| (l, self.db.num_seqs() as usize))
                }
            };
            for (i, &len) in lengths.iter().enumerate() {
                if len < 0 {
                    if stop_at_negative {
                        scan_count = first as usize + i;
                        break 'scan;
                    }
                    continue;
                }
                longest = longest.max(len as usize);
            }
            first = range.end_ordinal();
        }
        if !allow_long && longest > MAX_DBSEQ_LEN {
            return self.x_check_stores().map(|l| (l, scan_count));
        }
        Ok((longest, scan_count))
    }

    /// The whole check of the database (`x_check_whole`).
    pub(crate) fn x_check_stores(&self) -> Result<usize> {
        x_check_whole(&self.db, self.program, false)
    }

    /// The opened database.
    pub(crate) fn x_seqdb(&self) -> &SeqDb {
        &self.db
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    /// rpstblastn's lines of a batch whose RPS search failed, before its error: those of the
    /// search's build of its OID list at the read of a hit's Seq-ids, where that read failed
    /// (`common::database::failed_rps_read_posts`); none for a failure before, its set-up
    /// (probes of line DBID dlz-alias-sl). Its `start` followed the batch's request.
    pub(crate) fn rps_failed_read_posts(&self) -> crate::report::diag_log::Posts {
        crate::algorithm::common::database::failed_rps_read_posts(&self.db)
    }
}

/// Reads every sequence of the database once, in blocks (`x_check_protein_stores`), and keeps
/// nothing but the residues of the longest sequence. The error (a reader error of NCBI's
/// preliminary search, LOSAT's refusal of a sequence, or the empty database's) is that of the
/// first sequence in ordinal order: the error of a database whose longest is above
/// `MAX_DBSEQ_LEN` (`x_open_stream`), and the error the run reports for a read or a check
/// that fails during the search (`native::search_error`), whichever sequence the search's
/// threads read first. LOSAT's refusals name the program `program`
/// (`BlastxDatabase::program`).
pub(super) fn x_check_whole(db: &SeqDb, program: &str, allow_long: bool) -> Result<usize> {
    if db.first_oid_read_fails() {
        return Err(PreliminaryReadError::from_static("Database memory map file error").into());
    }
    let mut longest = 0;
    let mut first_too_long = None;
    shared::x_check_protein_stores(db, program, |ordinal, length| {
        longest = longest.max(length);
        if !allow_long && length > MAX_DBSEQ_LEN && first_too_long.is_none() {
            first_too_long = Some((ordinal, length));
        }
    })?;
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:53-54
    // NCBI searches a longer subject in overlapping parts, which BLASTX does not port outside
    // `-db_hard_mask` (the same limit stops `-subject` in `search::search_core`); the refusal
    // belongs to the first batch with a valid context, as the reader's errors.
    if let Some((ordinal, length)) = first_too_long {
        return Err(too_long(
            format_args!("database sequence {}", db.oid(ordinal)),
            length,
            program,
        ));
    }
    Ok(longest)
}

/// LOSAT's refusal of a subject longer than `MAX_DBSEQ_LEN`, not an error of NCBI's engine: it
/// gets no `BLAST engine error:` (`native::search_error_as_is`). The one refusal of a database
/// sequence and of a `-subject` record.
#[derive(Debug)]
pub(crate) struct LongSubjectRefusal(String);

impl std::fmt::Display for LongSubjectRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for LongSubjectRefusal {}

/// LOSAT's refusal of the subject `what` (`database sequence 0`, `subject sequence 1`) of
/// `length` residues, longer than `MAX_DBSEQ_LEN`, by the program `app` (the check of a
/// database's sequences: `BlastxDatabase::program`; BLASTX's search core, which RPSTBLASTN's
/// runs do not take: `Program::name` of the running application).
pub(super) fn too_long(what: impl std::fmt::Display, length: usize, app: &str) -> anyhow::Error {
    LongSubjectRefusal(format!(
        "{what} has {length} residues; a subject longer than {MAX_DBSEQ_LEN} residues, which NCBI BLAST+ searches in overlapping parts, is not supported by LOSAT's {app}"
    ))
    .into()
}

/// The reported sequences of one query batch, by rank (their order of ordinal ids): the
/// records the report writers index (`gnl|BL_ORD_ID|n`, the letters of the stored bytes, no
/// title), the stored titles, and the tabular ids when a tabular format is written.
#[derive(Default)]
pub(crate) struct ReportedSubjects {
    records: Vec<FastaRecord>,
    titles: Vec<SubjectTitle>,
    /// `None` where the lookup fails (`common::tabular::SubjectId`).
    tabular_ids: Vec<Option<String>>,
    /// The ordinal id of each rank, ascending.
    ordinals: Vec<u32>,
    /// The OID of each rank, which names a sequence without parsed Seq-ids (the Seq-ids of the
    /// Seq-annots, `general { db "BL_ORD_ID", tag id <oid> }`).
    oids: Vec<crate::seqdb::Oid>,
    /// The taxonomy of the `Hit`s (XML2 and JSON with `-db` only; empty otherwise, which reads as
    /// no taxid).
    hit_taxa: HitTaxa,
    /// The reported ranks whose taxonomy the XML2 and JSON reports read (`read_taxonomy`), those
    /// that the reports load; `None` for another format, and once it is read for every format.
    xml_ranks: Option<std::collections::BTreeSet<usize>>,
    /// The ranks that no report of the batch reads: past the formatter's cut in every query's
    /// lists (`cut_to_shown`).
    past_cut: std::collections::BTreeSet<usize>,
    /// The sequences with parsed Seq-ids by rank (empty when the batch reports none): their
    /// ids and titles come from their definition lines (`report::db_subject`), and `titles`
    /// holds the title of their first definition line.
    parsed: Vec<Option<Arc<ParsedSubject>>>,
    /// The sources from which NCBI makes the empty stored titles of the others, by rank
    /// (`shared::StoredTitle::source`; empty when none has one).
    sources: Vec<crate::report::defline::SourceTaxname>,
    /// `sacc` and `saccver` of the sequences with parsed Seq-ids and of those with the general id
    /// (`shared::TabularSubjectId::General`) by rank, with `tabular` (empty without them; the
    /// others' are their `sseqid`).
    tabular_accessions: Vec<Option<[String; 2]>>,
    /// What a custom tabular field list reads beyond the default report's ids
    /// (`read_tabular`; empty and `None` otherwise).
    tabular: ReportedTabular,
    /// The taxonomy database's messages of each query's own fetches, by query ordinal, where
    /// `PRE_FETCH_SEQS_LIMIT` turned the batch's prefetch off (`fetch_by_query`): the writers
    /// write them after the query's warnings (`ShownSubjects::query_fetches`).
    query_fetches: std::collections::BTreeMap<usize, Vec<u8>>,
    /// The texts of the subjects that each query's report reads one by one (`fetch_by_query`),
    /// by query ordinal, where the format's writer places them at the reads
    /// (`report::query_warnings::ReadCursor`; `ShownSubjects::query_reads`).
    query_reads: std::collections::BTreeMap<usize, crate::report::query_warnings::QueryReads>,
    /// `-db_soft_mask` and `-db_hard_mask` with a pairwise report: the stored masks of the
    /// search's algorithm of each rank (`read_db_masks`); `None` otherwise.
    db_masks: Option<Vec<Vec<(u32, u32)>>>,
    /// NCBI's posts of each read of a reported sequence's definition line by a custom table's
    /// rows, by rank (`shared::title_decodes`; `title_decodes`).
    title_decodes: crate::report::query_warnings::TitleDecodes,
}

/// What the taxonomy database says for the `Hit`s of the XML2 and JSON reports
/// (`ReportedSubjects::read_taxonomy`).
#[derive(Default)]
struct HitTaxa {
    /// By rank: the Blast-def-line taxid and what the taxonomy database says of it.
    taxids: Vec<i32>,
    taxonomy: Vec<HitTaxonomy>,
    /// What the taxonomy database says of each definition line's taxid of a sequence with
    /// parsed Seq-ids, by rank (`shared::read_reported_taxonomy`).
    parsed_taxonomy: Vec<Vec<HitTaxonomy>>,
    /// The taxonomy database's messages of the batch.
    notes: shared::TaxdbNotes,
}

/// What the reports of one format write of its own reads of the batch's sequences
/// (`native::format_reads`), apart from those of the call's first format
/// (`ReportedSubjects::read_apart`).
#[derive(Default)]
pub(super) struct FormatReads {
    query_fetches: std::collections::BTreeMap<usize, Vec<u8>>,
    query_reads: std::collections::BTreeMap<usize, crate::report::query_warnings::QueryReads>,
    /// `None` where the taxonomy of the `Hit`s is read for every format.
    hit_taxa: Option<HitTaxa>,
    tabular: ReportedTabular,
}

/// The values of a custom tabular report's fields that read more of the reported sequences than
/// the default report (`ReportedSubjects::read_tabular`), by rank.
#[derive(Default)]
struct ReportedTabular {
    /// The ids of each definition line of a sequence with parsed Seq-ids (`sallseqid`, `sallgi`,
    /// `sallacc`); empty for the others, whose `sall*` are their own ids. Where
    /// `x_SetSubjectIds` throws, the lines before (`AllTabularIds::failed`).
    all_ids: Vec<crate::report::db_subject::AllTabularIds>,
    /// `staxid` and `staxids` of the reported sequences.
    taxonomy: Vec<crate::report::tabular::TabularTaxonomy>,
    /// The taxonomy database's names that the rows look up (`None`: every lookup fails).
    names: Option<crate::report::tabular::TabularNames>,
}

/// The titles of a query batch's reported sequences (`ReportedSubjects::read_titles`), by ordinal
/// id: `None` for a listed sequence that no report shows; the sequences with parsed Seq-ids; the
/// sources from which NCBI makes the others' empty stored titles (only those not `Unnamed`).
pub(crate) struct BatchTitles {
    listed: BTreeMap<usize, Option<SubjectTitle>>,
    parsed: BTreeMap<usize, Arc<ParsedSubject>>,
    sources: BTreeMap<usize, crate::report::defline::SourceTaxname>,
    /// The batch's distinct subjects with a Seq-align, in the order of their first reads (as
    /// `shared::BatchSubjects` lists them), for its prefetch.
    pub(crate) subjects: Vec<u32>,
    /// The first read of a record with a UTF8String where a VisibleString is expected
    /// (`shared::HeaderReader::first_utf8`): NCBI posts its warning there (`utf8_post`).
    pub(crate) utf8: Option<shared::Utf8Read>,
    /// What `shared::StoredTitle::check_reported` asks of the titles that LOSAT refuses where a
    /// load reads the subject (without the title), by ordinal id in the order of their first
    /// reads: `for_batch` asks it, by the walk of the batch's reports.
    held: Vec<(u32, shared::StoredTitle)>,
}

/// What one query's pairwise report (outfmt 0 to 4) of the hit lists `lists` reads, by the key
/// that `lists` names the subjects by, an ordinal id or a rank (`QueryGroup::read_order` of the
/// rows' hits as the writer reads them, `reading`: each list's HSPs that the reports show in the
/// reports' order, `HspList::evalue_order`, with the values of their rows, `report::hsp_scores`
/// of the query of `query_length` letters; `parsed` gives the subject with parsed Seq-ids of a
/// key, which joins the hit before as NCBI joins it before the sort and in the reread after
/// it, `db_subject::read_joins`): the one model of those reads, for the loads of a database's
/// subjects and the reads of the `-subject` records
/// (`report::db_subject::SeqAlignReads::of_batch`).
pub(super) fn pairwise_read_order<'p>(
    lists: &[super::results::HspList],
    query_length: usize,
    gapped: bool,
    parsed: impl Fn(u32) -> Option<&'p ParsedSubject>,
    reading: crate::report::pairwise::PairwiseReading,
) -> Result<crate::report::db_subject::PairwiseReads> {
    Ok(crate::report::x_pairwise_par::QueryGroup::read_order(
        pairwise_hits(lists, query_length, gapped)?,
        |scores| *scores,
        crate::report::db_subject::read_joins(&parsed),
        crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
        reading,
        false,
        None,
    ))
}

/// The HSPs of the hit lists `lists` that a pairwise report reads, in the order of its rows, each
/// with the key of its subject and the values of its row: those of `pairwise_read_order`.
fn pairwise_hits(
    lists: &[super::results::HspList],
    query_length: usize,
    gapped: bool,
) -> Result<Vec<(u32, crate::report::hit_sort::HspScores)>> {
    let mut hits = Vec::new();
    for list in lists {
        for hsp in list.evalue_order() {
            if super::report::has_seqalign(hsp, gapped) {
                hits.push((
                    list.oid as u32,
                    super::report::hsp_scores(hsp, query_length)?,
                ));
            }
        }
    }
    Ok(hits)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:804-813
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-679
/// The formatter's cut `cut` of each query's hit lists of `batches` (`BatchResults::shown`;
/// `usize::MAX`: none), in one walk, query by query. Returns the subjects past it in every query's
/// lists (none where nothing is cut): the reports read nothing of them, while NCBI's prefetch,
/// which runs before the cut, looks up the Seq-align ids of all.
///
/// RPSTBLASTN's merged lists of several volumes may be longer than the hit list size: NCBI's
/// formatter keeps the Seq-aligns of its first `cut` subjects and counts copies of one record that
/// follow each other as one (`PruneSeqalign`, cited at `shared::joined_cut`): a copy is kept with
/// the one before it. NCBI also counts two other profiles whose Seq-ids match as one; here each
/// is a hit of its own (`ParsedSubject::into_own`).
fn cut_to_shown(
    batches: &mut [BatchResults],
    parsed: &BTreeMap<usize, Arc<ParsedSubject>>,
    cut: usize,
) -> Result<std::collections::BTreeSet<usize>> {
    let mut kept = std::collections::BTreeSet::new();
    let mut past = std::collections::BTreeSet::new();
    if cut == usize::MAX {
        return Ok(past);
    }
    let record = |oid: usize| parsed.get(&oid).and_then(|subject| subject.own_record());
    for batch in batches {
        let mut shown = Vec::with_capacity(batch.queries.len());
        for lists in &batch.queries {
            let keep = shared::pruned_kept(
                cut,
                lists.iter().map(|list| anyhow::Ok(record(list.oid))),
                |previous, subject| Ok(subject.is_some() && previous == subject),
            )?;
            let (reported, cut_off) = lists.split_at(lists.len().min(keep));
            kept.extend(reported.iter().map(|list| list.oid));
            past.extend(cut_off.iter().map(|list| list.oid));
            shown.push(keep);
        }
        batch.shown = shown;
    }
    past.retain(|oid| !kept.contains(oid));
    Ok(past)
}

impl ReportedSubjects {
    /// One reported sequence, `sseqid` `s1`: the unit tests of the table
    /// (`mapped_row_range_tests`).
    #[cfg(test)]
    pub(crate) fn of_one() -> Self {
        Self {
            tabular_ids: vec![Some("s1".to_string())],
            ..Self::default()
        }
    }

    /// The hit lists of the query batch `batches` (subjects named by ordinal) without the
    /// subjects that NCBI makes no Seq-align of (`shared::SeqAligned`), where its traceback
    /// makes the batch's Seq-aligns: after the cut to the hit list size (`Runtime::batch_end`),
    /// before `read_titles`.
    pub(crate) fn drop_unaligned(
        database: &BlastxDatabase,
        batches: &mut [BatchResults],
        gapped: bool,
    ) -> Option<crate::seqdb::SeqLocation> {
        // A gapped search fetched every subject of the redo or the traceback with
        // `check_oid_exclusion` (`Runtime::batch_end`); an ungapped one fetches no subject.
        let mut aligned = shared::SeqAligned::of(&database.db, gapped)?;
        let ordinal = |list: &super::results::HspList| u32::try_from(list.oid).ok();
        aligned.read_in_file_order(
            batches
                .iter()
                .flat_map(|batch| batch.queries.iter().map(Vec::as_slice)),
            ordinal,
        );
        for batch in batches {
            for lists in &mut batch.queries {
                aligned.retain(lists, ordinal);
            }
        }
        aligned.first_utf8()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:264-275
    /// The titles of the reported sequences of the batches `batches` (one query batch), read
    /// query by query in hit-list order where NCBI's traceback makes the batch's Seq-aligns
    /// (their Seq-ids), before the batch's prefetch: NCBI's reader error stops the run at this
    /// batch (`ErrorAfterBatchReports`). A sequence with parsed Seq-ids is read with every Seq-id
    /// (`shared::read_own_header`: no other sequence of its Seq-ids is looked for). A title LOSAT
    /// does not show as NCBI is its refusal (`check_reported_title`, after the batch's reads, whose error comes first: NCBI's Seq-aligns
    /// end there, before any report; with `pairwise`, `StoredTitle::check_shown_source`), here
    /// where every subject is loaded or none; where the loads are the reports'
    /// (`shared::TitleReads::Reports`) `for_batch` refuses it if a load reads the subject
    /// (`BatchTitles::held`). The rest of the batch's reported sequences is `for_batch`.
    pub(crate) fn read_titles(
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        (pairwise, title_reads): (bool, shared::TitleReads),
        earlier: shared::EarlierUtf8,
    ) -> Result<BatchTitles> {
        // Every listed subject gets a record (the tabular writer looks its list's subject
        // up before it filters the HSPs); only the reported ones have their titles kept.
        let mut listed: BTreeMap<usize, Option<SubjectTitle>> = BTreeMap::new();
        let mut parsed: BTreeMap<usize, Arc<ParsedSubject>> = BTreeMap::new();
        // The sources of the empty stored titles that NCBI makes from them.
        let mut sources: BTreeMap<usize, crate::report::defline::SourceTaxname> = BTreeMap::new();
        let mut subjects = Vec::new();
        // The batch's records by which its copies are known (`shared::read_own_header`).
        let mut records = shared::OwnRecords::default();
        let headers = shared::HeaderReader::new(&database.db, database.taxdb.unrecorded_calls());
        headers.note_earlier(earlier);
        // The first title or shown-source refusal that the reports refuse (`check_reported_title`,
        // `StoredTitle::check_shown_source`), held until the batch's header reads finish so an
        // earlier refusal does not get overtaken by a later one or overtake a later header error.
        let mut refused = None;
        let holds = title_reads == shared::TitleReads::Reports && database.walk_holds_title_loads();
        let mut held = Vec::new();
        for batch in batches {
            for (qidx, lists) in batch.queries.iter().enumerate() {
                for list in lists {
                    let reported = super::report::reported(list, gapped);
                    if matches!(listed.get(&list.oid), Some(Some(_)))
                        || (!reported && listed.contains_key(&list.oid))
                    {
                        continue;
                    }
                    let ordinal = u32::try_from(list.oid)?;
                    if !reported {
                        // NCBI reads the id of every subject of the final hit lists, also of one
                        // whose HSPs all have score 0 (`shared::BatchSubjects`): its reader error
                        // and its warning of a UTF8String come here; no report shows its title.
                        shared::read_header_without_lookup(
                            &headers,
                            ordinal,
                            batch.query_ordinal + qidx,
                            database.program,
                        )?;
                        listed.insert(list.oid, None);
                        continue;
                    }
                    subjects.push(ordinal);
                    match shared::read_own_header(
                        &headers,
                        (
                            &|first| parsed.get(&(first as usize)).map(Arc::as_ref),
                            &mut records,
                        ),
                        ordinal,
                        batch.query_ordinal + qidx,
                        database.program,
                    )? {
                        shared::ReportedHeader::Stored(stored) => {
                            let mut checked = shared::check_reported_title(
                                &database.db,
                                ordinal,
                                stored.replaced_bytes,
                                title_reads,
                                database.program,
                            );
                            if checked.is_ok() && pairwise {
                                checked = stored.check_shown_source(
                                    || database.db.oid(ordinal),
                                    database.program,
                                );
                            }
                            match checked {
                                Err(_) if holds => held.push((
                                    ordinal,
                                    shared::StoredTitle {
                                        replaced_bytes: stored.replaced_bytes,
                                        source: stored.source.clone(),
                                        ..Default::default()
                                    },
                                )),
                                Err(refusal) => {
                                    refused.get_or_insert(refusal);
                                }
                                Ok(()) => {}
                            }
                            if stored.source != crate::report::defline::SourceTaxname::Unnamed {
                                sources.insert(list.oid, stored.source);
                            }
                            listed.insert(list.oid, Some(stored.title.into()));
                        }
                        shared::ReportedHeader::Parsed(subject) => {
                            match shared::check_reported_title(
                                &database.db,
                                ordinal,
                                subject.replaced_title_bytes(),
                                title_reads,
                                database.program,
                            ) {
                                Err(_) if holds => held.push((
                                    ordinal,
                                    shared::StoredTitle {
                                        replaced_bytes: true,
                                        ..Default::default()
                                    },
                                )),
                                Err(refusal) => {
                                    refused.get_or_insert(refusal);
                                }
                                Ok(()) => {}
                            }
                            listed.insert(list.oid, Some(SubjectTitle::from(&subject)));
                            parsed.insert(list.oid, subject);
                        }
                    }
                }
            }
        }
        if let Some(refusal) = refused {
            return Err(refusal);
        }
        Ok(BatchTitles {
            listed,
            parsed,
            sources,
            subjects,
            utf8: headers.first_utf8(),
            held,
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:286-291
    /// The reported sequences of the batches `batches` (one query batch: the results of one
    /// search), with their hit lists renamed from ordinal ids to ranks, from their titles
    /// (`titles`, `read_titles`), before any report of the batch: a title LOSAT does not show as
    /// NCBI is its refusal (with `tabular`, `tabular_subject_id`; with `pairwise`,
    /// `check_shown_protein_title`). A sequence with parsed Seq-ids has LOSAT's refusals of
    /// `ParsedSubject::fetched`, of `shared::check_shown_parsed_subject` (with `pairwise`) and of
    /// `ParsedSubject::tabular_ids` (with `tabular_reads`, and
    /// `ParsedSubject::check_printed_word` of the ids it prints, `words`). `tabular`: a tabular
    /// report, which takes every reported sequence's ids (`tabular_ids`); `tabular_reads`: one
    /// whose fields read the sequence found by the subject's Seq-align id
    /// (`report::tabular::reads_subject`), the only kind that refuses the ids. `structured`: outfmt
    /// 5 or 13 to 16, which read the Bioseq. `taxonomy`: whether the report writes the sequences'
    /// taxids or their names (13 to 16, a table of taxonomy fields; `ParsedSubject::fetched`).
    /// `prefetched`: whether the batch's prefetch reads the subjects
    /// (`shared::prefetches_subjects`, and the batch's Seq-aligns do not outnumber a positive
    /// `PRE_FETCH_SEQS_LIMIT`, `shared::prefetch_off`), which where no report reads their Bioseqs
    /// refuses what it cannot read as NCBI does (`shared::check_prefetched_parsed`).
    /// `cut`: the formatter's cut of each query's lists to the hit list size where RPSTBLASTN
    /// merges several volumes (`ResolvedOptions::shown_lists`; `usize::MAX` for every other
    /// search), which counts copies of one record that follow each other as one subject
    /// (`BatchResults::shown`, which every report that NCBI cuts reads). A subject past it in every
    /// query's lists has the refusals of the prefetch's load alone (`cut_to_shown`), but with
    /// `every_list`: a report that NCBI does not cut (the organism report) reads it.
    ///
    /// Every hit is written with the record of the sequence that it is aligned to
    /// (`ParsedSubject::into_own`), whatever other sequence or query NCBI's lookup of its Seq-align
    /// id gives (`PD-LOSAT-NCBI-DEFECTS`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn for_batch(
        database: &BlastxDatabase,
        subjects: Subjects<'_>,
        batches: &mut [BatchResults],
        titles: BatchTitles,
        tabular: bool,
        tabular_reads: bool,
        pairwise: bool,
        structured: bool,
        taxids: bool,
        taxonomy: bool,
        words: crate::report::tabular::PrintedIds,
        prefetched: bool,
        (cut, every_list): (usize, bool),
    ) -> Result<Self> {
        let BatchTitles {
            listed,
            parsed,
            mut sources,
            subjects: _,
            utf8: _,
            held,
        } = titles;
        // The subjects that no report reads (`cut_to_shown`), but where a report takes every list.
        let mut past_cut = cut_to_shown(batches, &parsed, cut)?;
        if every_list {
            past_cut.clear();
        }
        // Each subject is its own at each report.
        let load = crate::report::db_subject::HitLoad::default();
        let taxdb_found = database.db.taxdb_found();
        // The formats that read the subject's Bioseq; the Seq-annots and the archive write its
        // Seq-align id alone.
        let bioseq_reads = crate::report::db_subject::BioseqReads { taxonomy };
        let reads = tabular_reads || pairwise || structured || taxids || taxonomy;
        let mut reported = ReportedSubjects::default();
        // The titles that LOSAT refuses where a load reads the subject (`read_titles`), after
        // the posts of `native::batch_titles`.
        let shown = shared::ParsedShown {
            pairwise,
            titles: shared::TitleReads::Reports,
            ..Default::default()
        };
        for (ordinal, title) in &held {
            let read = || shared::RankReads::Loaded;
            title.check_reported(&database.db, *ordinal, (shown, read), database.program)?;
        }
        for (&oid, title) in &listed {
            let ordinal = u32::try_from(oid)?;
            let shown = title.is_some();
            // Whether a report reads the subject: the checks of the reports' reads are its alone;
            // NCBI's prefetch loads the others too.
            let read_here = !past_cut.contains(&oid);
            let title = title.clone().unwrap_or_else(SubjectTitle::empty);
            let source = sources.remove(&oid).unwrap_or_default();
            if read_here && shown && !parsed.contains_key(&oid) && pairwise {
                shared::check_shown_protein_title(
                    &title,
                    || database.db.oid(ordinal),
                    database.program,
                )?;
            }
            if let Some(subject) = parsed.get(&oid) {
                if read_here && reads || prefetched {
                    shared::check_loaded_title(
                        &database.db,
                        subject,
                        load,
                        false,
                        database.program,
                    )?;
                }
                if read_here && reads {
                    subject
                        .fetched_with_scope(bioseq_reads, load, false)
                        .map_err(|reason| {
                            shared::parsed_refusal(
                                database.db.oid(ordinal),
                                &reason,
                                database.program,
                            )
                        })?;
                } else if prefetched {
                    // Before the batch's prefetch, after the lookups of the batches before.
                    shared::check_prefetched_parsed(
                        &database.db,
                        subject,
                        load,
                        (ordinal, shared::PrefetchLookups::now(&database.taxdb)),
                        false,
                        database.program,
                    )?;
                }
                if read_here && pairwise {
                    shared::check_pairwise_parsed(
                        subject,
                        load,
                        PROTEIN_SUBJECTS,
                        taxdb_found,
                        || database.db.oid(ordinal),
                        database.program,
                    )?;
                }
                if tabular {
                    let ids = subject.tabular_ids(PROTEIN_SUBJECTS).and_then(|ids| {
                        subject
                            .check_printed_word(PROTEIN_SUBJECTS, words)
                            .map(|()| ids)
                    });
                    // A table of fields that read nothing of the subject prints none of its ids.
                    // No ids where the lookup throws (`ParsedSubject::tabular_ids`).
                    let found = match ids {
                        Ok(ids) => ids,
                        Err(_) if !tabular_reads || !read_here => Some(Default::default()),
                        Err(problem) => {
                            return Err(shared::parsed_refusal(
                                database.db.oid(ordinal),
                                &format!("has {problem}"),
                                database.program,
                            ))
                        }
                    };
                    // The ids of a stored definition line are VisibleStrings: ASCII.
                    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
                    reported
                        .tabular_ids
                        .push(found.as_ref().map(|[id, _, _]| text(id)));
                    if reported.tabular_accessions.is_empty() {
                        reported.tabular_accessions = vec![None; listed.len()];
                    }
                    reported.tabular_accessions[reported.ordinals.len()] = found
                        .as_ref()
                        .map(|[_, accession, version]| [text(accession), text(version)]);
                }
                if reported.parsed.is_empty() {
                    reported.parsed = vec![None; listed.len()];
                }
                reported.parsed[reported.ordinals.len()] = Some(Arc::clone(subject));
            } else if tabular {
                // An unreported subject's id is never written, nor an id of a table of fields
                // that read nothing of the subject.
                let id = if read_here && shown && tabular_reads {
                    let oid = database.db.oid(ordinal);
                    Some(shared::tabular_subject_id(
                        &title,
                        &source,
                        oid,
                        true,
                        database.program,
                    )?)
                } else {
                    None
                };
                // A stored title is a VisibleString (checked above), so its id is ASCII.
                let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
                reported.tabular_ids.push(match &id {
                    Some(shared::TabularSubjectId::Unknown(_)) => None,
                    Some(id) => Some(text(&id.id())),
                    None => Some(String::new()),
                });
                if let Some(id @ shared::TabularSubjectId::General(_)) = &id {
                    if reported.tabular_accessions.is_empty() {
                        reported.tabular_accessions = vec![None; listed.len()];
                    }
                    let accession = text(&id.accession());
                    reported.tabular_accessions[reported.ordinals.len()] =
                        Some([accession.clone(), accession]);
                }
            }
            let encoded = subjects.read_encoded(oid)?;
            // A taxid list's ordinal ids are its included OIDs in order; NCBI prints the OID
            // (line DI-8).
            let db_oid = database.db.oid(ordinal);
            reported.records.push(FastaRecord {
                internal_id: db_oid.fasta_id(),
                // Every writer reads a database sequence's title in `titles` (`stored_titles`).
                title: Vec::new(),
                sequence: encoded
                    .iter()
                    .map(|&residue| NCBISTDAA_TO_AMINOACID[usize::from(residue)])
                    .collect(),
                lowercase_masks: Vec::new(),
                source: None,
                around: None,
                skipped: None,
            });
            shared::keep_source(
                &mut reported.sources,
                reported.ordinals.len(),
                listed.len(),
                source,
            );
            reported.titles.push(title);
            reported.ordinals.push(ordinal);
            reported.oids.push(db_oid);
        }
        // Ranks keep the order of the ordinal ids, so every tie broken by subject index
        // is broken as before.
        let rank: BTreeMap<usize, usize> = listed
            .keys()
            .enumerate()
            .map(|(rank, &oid)| (oid, rank))
            .collect();
        for batch in batches.iter_mut() {
            for lists in &mut batch.queries {
                for list in lists.iter_mut() {
                    list.oid = rank[&list.oid];
                }
            }
        }
        reported.past_cut = past_cut.iter().map(|oid| rank[oid]).collect();
        if taxids {
            // The taxid of each reported sequence, read apart from the titles for the XML2 and
            // JSON formats only, after the batch's prefetch (`read_taxonomy`); the sequences with
            // a title are the reported ones.
            reported.xml_ranks = Some(
                listed
                    .iter()
                    .enumerate()
                    .filter(|(rank, (_, title))| title.is_some() && reported.read_by_reports(*rank))
                    .map(|(rank, _)| rank)
                    .collect(),
            );
        }
        // NCBI's posts of each read of a reported sequence's definition line by a report's
        // formatter, by rank (`shared::title_decodes`, made where the database has a title that posts;
        // each reader asks whether its read posts, `TabularWriter::title_posts`,
        // `QueryWarnings::title_read`).
        reported.title_decodes =
            shared::title_decodes(&database.db, &reported.ordinals, database.program);
        Ok(reported)
    }

    /// NCBI's prefetch of the query batch whose hit lists are `batches` (renamed to ranks by
    /// `for_batch`) on standard error (`shared::batch_prefetch`): the messages about the
    /// taxonomy database of the sequences of the lists that the reports show
    /// (`report::reported`), the ones whose titles `for_batch` reads, with the definition lines
    /// of those with parsed Seq-ids, then the warning where the taxonomy database's
    /// file cannot be read. Without `taxdb.bti` on the search path
    /// no text, and nothing read. A taxonomy database that LOSAT cannot read as NCBI does is
    /// refused (`shared::TaxonomyRefusal`); a header whose taxid does not decode is the reader's
    /// error.
    ///
    /// NCBI writes that warning also where its lookup of a hit's Seq-id throws or finds no sequence;
    /// every hit here is read by its place in the database (`shared::read_own_header`), so nothing
    /// is written of one.
    pub(crate) fn batch_prefetch(
        &self,
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        loaded: Option<&BTreeSet<usize>>,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_prefetch(
            &database.db,
            &database.taxdb,
            std::iter::empty::<(usize, shared::PrefetchSubject<'_>)>(),
            self.prefetch_subjects(batches, gapped, loaded),
            database.program,
            queries,
        )
    }

    /// Whether the batch reports a copy of a record besides the record's first
    /// (`shared::is_later_copy`).
    fn holds_later_copies(&self) -> bool {
        (self.ordinals.iter().enumerate())
            .any(|(rank, &ordinal)| shared::is_later_copy(ordinal, self.parsed_subject(rank)))
    }

    /// The ranks of the sequences that the prefetch of the query batch whose hit lists are
    /// `batches` loads for the first format, where its hits join copies of one record: the copy
    /// that names each hit, as the reports' reads one by one (`fetch_by_query`, whose arguments
    /// these are), and of every list, also past the formatter's cut. `None`: every reported
    /// sequence (a table that shows each copy's own taxonomy entry, a batch without copies).
    pub(crate) fn prefetched_ranks(
        &self,
        batches: &[BatchResults],
        gapped: bool,
        pairwise: Option<crate::report::pairwise::PairwiseReading>,
        copies: shared::CopyReads,
    ) -> Result<Option<BTreeSet<usize>>> {
        if copies == shared::CopyReads::Each || !self.holds_later_copies() {
            return Ok(None);
        }
        let queries = (batches.iter())
            .flat_map(|batch| (0..batch.queries.len()).map(move |index| (batch, index)));
        let mut loaded = BTreeSet::new();
        for (batch, index) in queries {
            let lists = batch.queries[index].as_slice();
            match pairwise {
                Some(reading) => loaded.extend(
                    pairwise_read_order(
                        lists,
                        batch.prepared.original_lengths[index],
                        gapped,
                        |rank| self.parsed_subject(rank as usize),
                        reading,
                    )?
                    .every_named_subject(),
                ),
                None => loaded.extend(self.named_ranks([lists], gapped, copies)),
            }
        }
        Ok(Some(loaded))
    }

    /// The ranks that name the `Hit`s of the queries whose hit lists are `queries`
    /// (`shared::named_hit_subjects`, of a report that reads the copies as `copies`).
    fn named_ranks<'l>(
        &self,
        queries: impl IntoIterator<Item = &'l [super::results::HspList]>,
        gapped: bool,
        copies: shared::CopyReads,
    ) -> BTreeSet<usize> {
        let ranks = queries.into_iter().map(|lists| {
            (lists.iter())
                .filter(|list| super::report::reported(list, gapped))
                .map(|list| list.oid)
        });
        shared::named_hit_subjects(ranks, |rank| self.parsed_subject(rank), copies)
    }

    /// The sequences that the prefetch of the query batch whose hit lists are `batches` reads: of
    /// the lists that the reports show (`report::reported`), those of the ranks `loaded`
    /// (`prefetched_ranks`; `None`: all).
    fn prefetch_subjects<'s>(
        &'s self,
        batches: &'s [BatchResults],
        gapped: bool,
        loaded: Option<&'s BTreeSet<usize>>,
    ) -> impl Iterator<Item = shared::PrefetchSubject<'s>> + 's {
        batches
            .iter()
            .flat_map(|batch| batch.queries.iter().flatten())
            .filter(move |list| super::report::reported(list, gapped))
            .filter(move |list| loaded.is_none_or(|loaded| loaded.contains(&list.oid)))
            .map(|list| {
                shared::PrefetchSubject::unflipped(
                    self.ordinals[list.oid],
                    self.parsed_subject(list.oid),
                )
            })
    }

    /// NCBI's messages about the taxonomy database where the reports of the query batch whose hit
    /// lists are `batches` load one by one (`shared::BatchPrefetch::loads_one_by_one`: its
    /// prefetch is off, `shared::prefetch_off`, or failed, after its posts):
    /// each query's report fetches the sequences it shows, where the first format's rows read
    /// their Bioseqs (`rows`, `TabularSpec::subject_fetch`, by the engine's identities of each
    /// shown HSP), after the query's own warnings. The messages are kept by query for the
    /// writers (`query_fetches`). Refusals as `batch_prefetch`; a batch that fetches nothing
    /// still asks for the run's refusal of NCBI's taxonomy cache, unless no batch of the run
    /// prefetches (`shared::prefetch_always_off`) and no row reads a subject. Rows that read a
    /// subject only for its identities ask in every batch: BLASTX writes each batch's reports
    /// before the next is searched, so a run whose later rows may look a tax id up refuses at
    /// its first batch, before any byte (also where none of them does, as before).
    /// `places`: the format's writer writes each query's texts where it reads each subject
    /// (`query_reads`; outfmt 0, 5, 13 to 16 and the tabular rows); `row_lookups`: the rows that
    /// look a taxid up (`shared::subject_read_texts`). The subjects are read in the order of the hit
    /// lists, or, for the pairwise report (`pairwise`: how it reads them), those that it shows in
    /// the order that it reads them (`pairwise_read_order`, `PairwiseReads::named_subjects`). `cut`,
    /// `every_list`: the lists that the format reads (`BatchResults::read_lists`). `copies`: how it
    /// reads the copies of one record (not asked for the pairwise report, whose hits say it).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn fetch_by_query(
        &mut self,
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        (rows, format): (SubjectFetch, shared::PrefetchFormat),
        places: bool,
        row_lookups: shared::RowLookups,
        pairwise: Option<crate::report::pairwise::PairwiseReading>,
        (cut, every_list): (usize, bool),
        copies: shared::CopyReads,
    ) -> Result<()> {
        if rows == SubjectFetch::Never && shared::prefetch_always_off(format) {
            return Ok(());
        }
        for batch in batches {
            for index in 0..batch.queries.len() {
                let lists = batch.read_lists(index, cut, every_list);
                let ranks: Vec<(usize, usize)> = match pairwise {
                    Some(reading) => pairwise_read_order(
                        lists,
                        batch.prepared.original_lengths[index],
                        gapped,
                        |rank| self.parsed.get(rank as usize).and_then(Option::as_deref),
                        reading,
                    )?
                    .named_subjects()
                    .into_iter()
                    .map(|rank| (rank, rank))
                    .collect(),
                    None => copies.report_reads(
                        lists
                            .iter()
                            .filter(|list| super::report::reads_list(list, gapped, rows))
                            .map(|list| list.oid),
                        |rank| self.parsed_subject(rank),
                    ),
                };
                let subjects = ranks.into_iter().map(|(key, rank)| {
                    (key as u32, self.ordinals[rank], self.parsed_subject(rank))
                });
                let reads = shared::subject_read_texts(
                    &database.db,
                    &database.taxdb,
                    subjects,
                    (row_lookups, &|_| false),
                    database.program,
                )?;
                if reads.is_empty() {
                    continue;
                }
                let ordinal = batch.query_ordinal + index;
                if places {
                    self.query_reads.insert(ordinal, reads);
                } else {
                    let messages = reads.into_iter().flat_map(|read| read.text).collect();
                    self.query_fetches.insert(ordinal, messages);
                }
            }
        }
        Ok(())
    }

    /// The messages of the query `ordinal`'s own fetches (`fetch_by_query`; empty where the
    /// batch prefetched).
    pub(crate) fn query_fetches(&self, ordinal: usize) -> &[u8] {
        self.query_fetches.get(&ordinal).map_or(&[], Vec::as_slice)
    }

    /// NCBI's posts of each read of a reported sequence's definition line by a custom table's
    /// rows, by rank (empty where none posts).
    pub(crate) fn title_decodes(&self) -> &crate::report::query_warnings::TitleDecodes {
        &self.title_decodes
    }

    /// The texts of the subjects that the query `ordinal`'s report reads one by one, where its
    /// writer places them (`fetch_by_query` with `places`); empty otherwise.
    pub(crate) fn query_reads(&self, ordinal: usize) -> &crate::report::query_warnings::QueryReads {
        static NONE: crate::report::query_warnings::QueryReads = Vec::new();
        self.query_reads.get(&ordinal).unwrap_or(&NONE)
    }

    /// The messages of every query's own fetches, in query order, for a format that writes no
    /// query warning to standard error (outfmt 5 puts them in the Iteration's message).
    pub(crate) fn take_query_fetches(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.query_fetches)
            .into_values()
            .flatten()
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-857
    /// Reads what the custom tabular report `spec` shows of the batch's reported sequences
    /// beyond the default report's ids, before the batch's first byte: the ids of every
    /// definition line of a sequence with parsed Seq-ids (`sall*`, with LOSAT's refusal of
    /// `ParsedSubject::all_tabular_ids`), the taxonomy (`staxid`, `staxids`; from the definition
    /// lines of a sequence with parsed Seq-ids, else from its stored ones, `SeqDb::defline_set`;
    /// a header that does not decode is the reader's error) and the names of the taxonomy
    /// database that the rows look up (`shared::tabular_names`, with its refusals). `batches`
    /// are the batch's hit lists, renamed to ranks by `for_batch`.
    pub(crate) fn read_tabular(
        &mut self,
        database: &BlastxDatabase,
        spec: &crate::report::tabular::TabularSpec,
        batches: &[BatchResults],
        gapped: bool,
    ) -> Result<()> {
        use crate::report::tabular::TabularTaxonomy;
        let needs = spec.needs();
        if !needs.all_deflines && !needs.taxonomy {
            return Ok(());
        }
        let ranks: std::collections::BTreeSet<usize> = batches
            .iter()
            .flat_map(|batch| batch.queries.iter().flatten())
            .filter(|list| super::report::reported(list, gapped))
            .map(|list| list.oid)
            // NCBI reads nothing of a subject past the formatter's cut.
            .filter(|&rank| self.read_by_reports(rank))
            .collect();
        let count = self.ordinals.len();
        if needs.all_deflines {
            self.tabular.all_ids = vec![Default::default(); count];
        }
        if needs.taxonomy {
            self.tabular.taxonomy = vec![TabularTaxonomy::default(); count];
        }
        for rank in ranks {
            let ordinal = self.ordinals[rank];
            let parsed = self.parsed.get(rank).and_then(Option::as_deref);
            if let (true, Some(subject)) = (needs.all_deflines, parsed) {
                self.tabular.all_ids[rank] =
                    subject
                        .all_tabular_ids(PROTEIN_SUBJECTS)
                        .map_err(|problem| {
                            shared::parsed_refusal(
                                self.oids[rank],
                                &format!("has {problem}"),
                                database.program,
                            )
                        })?;
            }
            if needs.taxonomy {
                self.tabular.taxonomy[rank] = match parsed {
                    Some(subject) => TabularTaxonomy::of_deflines(subject.deflines()),
                    None => {
                        let set = database
                            .db
                            .defline_set(ordinal)
                            .map_err(|error| shared::database_error(error, database.program))?;
                        TabularTaxonomy::of_deflines(&set.deflines)
                    }
                };
            }
        }
        self.tabular.names = shared::tabular_names(
            &database.db,
            &database.taxdb,
            spec,
            &self.tabular.taxonomy,
            database.program,
        )?;
        Ok(())
    }

    /// The ids of each definition line of the sequence of rank `rank` with parsed Seq-ids
    /// (only after `read_tabular` with an `sall*` field; empty otherwise), and whether
    /// `x_SetSubjectIds` throws after them (`AllTabularIds::failed`).
    pub(crate) fn tabular_all_ids(
        &self,
        rank: usize,
    ) -> (&[crate::report::tabular::DeflineIds], bool) {
        self.tabular
            .all_ids
            .get(rank)
            .map_or((&[], false), |all| (all.ids.as_slice(), all.failed))
    }

    /// `staxid` and `staxids` of the sequence of rank `rank` (only after `read_tabular` with a
    /// taxonomy field; none otherwise).
    pub(crate) fn tabular_taxonomy(
        &self,
        rank: usize,
    ) -> Option<&crate::report::tabular::TabularTaxonomy> {
        self.tabular.taxonomy.get(rank)
    }

    /// The taxonomy database's names that the rows look up (`read_tabular`).
    pub(crate) fn tabular_names(&self) -> Option<&crate::report::tabular::TabularNames> {
        self.tabular.names.as_ref()
    }

    /// The records by rank.
    pub(crate) fn records(&self) -> &[FastaRecord] {
        &self.records
    }

    /// With `-db_soft_mask` or `-db_hard_mask` of the algorithm `algo_id` and a pairwise report:
    /// the stored masks of each rank, which the rows show (`shown_db_masks`). The records'
    /// letters stay those stored.
    #[cold]
    #[inline(never)]
    pub(crate) fn read_db_masks(&mut self, database: &BlastxDatabase, algo_id: i32) -> Result<()> {
        let mut reader = crate::algorithm::common::db_mask_search::SubjectMasks::with_window(1);
        let mut masks = Vec::with_capacity(self.ordinals.len());
        for &ordinal in &self.ordinals {
            masks.push(
                reader
                    .of(
                        &database.db,
                        ordinal,
                        algo_id,
                        shared::database_error_of,
                        database.program,
                    )?
                    .to_vec(),
            );
        }
        self.db_masks = Some(masks);
        Ok(())
    }

    /// The subject masks that the pairwise rows `hits` show in a search with `-db_soft_mask` or
    /// `-db_hard_mask` (`read_db_masks`), by (query, rank), inclusive
    /// (`db_mask_search::shown_db_subject_masks`): each sequence's own, also where another one has
    /// its Seq-id (`PD-LOSAT-NCBI-DEFECTS`); `None` for a search without them.
    #[cold]
    #[inline(never)]
    pub(crate) fn shown_db_masks(
        &self,
        hits: &[crate::report::pairwise::PairwiseHit],
    ) -> Option<std::collections::HashMap<(u32, u32), Vec<(i32, i32)>>> {
        use crate::algorithm::common::db_mask_search as db_mask;
        let masks = self.db_masks.as_ref()?;
        Some(db_mask::shown_db_subject_masks(
            db_mask::row_subject_ranges(hits),
            |rank| masks.get(rank as usize).map(Vec::as_slice),
            |rank| {
                let keys = db_mask::subject_id_keys(
                    self.parsed_subject(rank as usize),
                    self.oid(rank as usize),
                );
                db_mask::own_mask_keys(rank, keys)
            },
        ))
    }

    /// The ordinal id of rank `rank`.
    pub(crate) fn ordinal(&self, rank: usize) -> u32 {
        self.ordinals[rank]
    }

    /// The OID of rank `rank` (`gnl|BL_ORD_ID|n`).
    pub(crate) fn oid(&self, rank: usize) -> crate::seqdb::Oid {
        self.oids[rank]
    }

    /// The OID of each rank (`oid`).
    pub(crate) fn oids(&self) -> &[crate::seqdb::Oid] {
        &self.oids
    }

    /// The Blast-def-line taxid of the sequence of rank `rank` (0 for none, and for a run that
    /// does not read taxids).
    pub(crate) fn taxid(&self, rank: usize) -> i32 {
        self.hit_taxa.taxids.get(rank).copied().unwrap_or(0)
    }

    /// What the taxonomy database says of that taxid (`HitTaxonomy::Unnamed` when nothing).
    pub(crate) fn taxonomy(&self, rank: usize) -> HitTaxonomy {
        let taxonomy = &self.hit_taxa.taxonomy;
        taxonomy.get(rank).cloned().unwrap_or_default()
    }

    /// What the taxonomy database says of the taxid of each definition line of the sequence of
    /// rank `rank` with parsed Seq-ids (empty where nothing was asked).
    pub(crate) fn parsed_taxonomy(&self, rank: usize) -> &[HitTaxonomy] {
        let taxonomy = &self.hit_taxa.parsed_taxonomy;
        taxonomy.get(rank).map_or(&[], Vec::as_slice)
    }

    /// NCBI's messages about the taxonomy database that come before the `Hit`s' own, for the
    /// batch.
    pub(crate) fn taxdb_notes(&self) -> &shared::TaxdbNotes {
        &self.hit_taxa.notes
    }

    /// The XML2 and JSON formats: the taxid of each reported sequence that the reports load
    /// (`for_batch`), and what the taxonomy database says about it
    /// (`shared::read_reported_taxonomy`; a sequence with parsed Seq-ids has the taxid of each
    /// definition line), read after the batch's prefetch or its reports' reads one by one
    /// (`native::reported_batch`), whose loads write their texts, so that the texts of opening the
    /// database that a `Hit`'s lookup makes are the `Hit`'s (`TaxdbNotes`). A taxonomy database
    /// LOSAT cannot read as NCBI does is LOSAT's refusal of the XML2 document (a run that holds its
    /// output drops it). Nothing for another format. Of the copies of a record that one `Hit` of
    /// the hit lists `batches` (`cut`, `every_list`: `BatchResults::read_lists`) shows, the one
    /// that names it alone is asked for. `for_all`: for every format of the call, none of which
    /// reads it again; else for the one that reads it now.
    pub(crate) fn read_taxonomy(
        &mut self,
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        (cut, every_list): (usize, bool),
        for_all: bool,
    ) -> Result<()> {
        let Some(mut ranks) = self.xml_ranks.take() else {
            return Ok(());
        };
        if self.holds_later_copies() {
            let lists = batches.iter().flat_map(|batch| {
                (0..batch.queries.len()).map(move |query| batch.read_lists(query, cut, every_list))
            });
            let named = self.named_ranks(lists, gapped, shared::CopyReads::AtHit);
            ranks.retain(|rank| named.contains(rank));
        }
        let (taxids, taxonomy, parsed_taxonomy, notes) = shared::read_reported_taxonomy(
            &database.db,
            &database.taxdb,
            &self.ordinals,
            &ranks,
            &self.parsed,
            (database.program, true),
        )
        .map_err(super::blast_xml::XmlRefusal::of_taxonomy)?;
        self.hit_taxa = HitTaxa {
            taxids,
            taxonomy,
            parsed_taxonomy,
            notes,
        };
        if !for_all {
            self.xml_ranks = Some(ranks);
        }
        Ok(())
    }

    /// Whether an XML2 or JSON format of the call has its `Hit`s' taxonomy still to read
    /// (`read_taxonomy`).
    pub(super) fn awaits_taxonomy(&self) -> bool {
        self.xml_ranks.is_some()
    }

    /// What `reads`, the reads of a format in a run of its own (`native::format_reads`), leaves
    /// for its reports; those of the first format stay here.
    pub(super) fn read_apart(
        &mut self,
        reads: impl FnOnce(&mut Self) -> Result<()>,
    ) -> Result<FormatReads> {
        let mut apart = FormatReads {
            hit_taxa: self.awaits_taxonomy().then(HitTaxa::default),
            ..FormatReads::default()
        };
        self.swap_reads(&mut apart);
        let read = reads(self);
        self.swap_reads(&mut apart);
        read.map(|()| apart)
    }

    /// Changes what the reports write of the reads with `apart`: before the report of a format
    /// that read in a run of its own (`read_apart`), and back after it.
    pub(super) fn swap_reads(&mut self, apart: &mut FormatReads) {
        std::mem::swap(&mut self.query_fetches, &mut apart.query_fetches);
        std::mem::swap(&mut self.query_reads, &mut apart.query_reads);
        std::mem::swap(&mut self.tabular, &mut apart.tabular);
        if let Some(hit_taxa) = &mut apart.hit_taxa {
            std::mem::swap(&mut self.hit_taxa, hit_taxa);
        }
    }

    /// Whether a report of the batch reads the subject of rank `rank`: one that the formatter's
    /// cut keeps (`past_cut`).
    fn read_by_reports(&self, rank: usize) -> bool {
        !self.past_cut.contains(&rank)
    }

    /// The tabular `sseqid`, `sacc` and `saccver` of rank `rank` (only with `tabular` in
    /// `for_batch`): the same id for a sequence without parsed Seq-ids whose title gives a word;
    /// `None` where the lookup fails (`common::tabular::SubjectId`).
    pub(crate) fn tabular_ids(&self, rank: usize) -> Option<[&str; 3]> {
        let id = self.tabular_ids[rank].as_deref()?;
        Some(
            match self.tabular_accessions.get(rank).and_then(Option::as_ref) {
                Some([accession, version]) => [id, accession, version],
                None => [id, id, id],
            },
        )
    }

    /// The sequences with parsed Seq-ids by rank (empty when the batch reports none).
    pub(crate) fn parsed(&self) -> &[Option<Arc<ParsedSubject>>] {
        &self.parsed
    }

    /// The sequence of rank `rank` when it has parsed Seq-ids.
    pub(crate) fn parsed_subject(&self, rank: usize) -> Option<&ParsedSubject> {
        self.parsed.get(rank).and_then(Option::as_deref)
    }

    /// The stored titles by rank (the outfmt 0 alignment headings).
    pub(crate) fn stored_titles(&self) -> &[SubjectTitle] {
        &self.titles
    }

    /// The sources from which NCBI makes the empty stored titles, by rank (empty when none has
    /// one; `report::pairwise::stored_source`).
    pub(crate) fn sources(&self) -> &[crate::report::defline::SourceTaxname] {
        &self.sources
    }

    /// The description-table labels by rank: the title as NCBI's defline generator makes it
    /// for the description table (as BLASTP's, BLASTN's and TBLASTN's `-db` reports).
    pub(crate) fn descriptions(&self) -> Vec<crate::report::pairwise::DescriptionLabel> {
        self.titles
            .iter()
            .enumerate()
            .map(|(rank, title)| {
                crate::report::pairwise::database_description_label(
                    title,
                    crate::report::pairwise::stored_source(&self.sources, rank as u32),
                    self.parsed_subject(rank),
                    PROTEIN_SUBJECTS,
                    false,
                )
            })
            .collect()
    }
}

/// The hit lists of the query batch whose results are `batches` whose subjects NCBI's loads
/// (`loads`, `shared::BatchLoads`) read: of each query whose report NCBI writes
/// (`BatchLoads::report_spans`, not one whose outfmt 5 report its XML stream cut before its hits,
/// `cuts`, by query of the reader batch), the lists whose rows read the subject
/// (`report::reads_list` of `BatchLoads::reported_rows`; every shown list where the prefetch
/// read them): the walk of RPSTBLASTN's scope reads (`shared::rps_scope_reads`).
pub(super) fn loaded_lists<'b>(
    batches: &'b [BatchResults],
    gapped: bool,
    loads: shared::BatchLoads,
    cuts: shared::XmlCuts<'b>,
) -> impl Iterator<Item = &'b super::results::HspList> + 'b {
    let rows = loads.reported_rows();
    batches
        .iter()
        .flat_map(move |batch| {
            let first = batch.query_ordinal;
            loads
                .report_spans(cuts, first..first + batch.queries.len())
                .flat_map(move |queries| &batch.queries[queries.start - first..queries.end - first])
        })
        .flatten()
        .filter(move |list| super::report::reads_list(list, gapped, rows))
}

#[cfg(test)]
#[path = "database_tests.rs"]
mod tests;
