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

use std::collections::BTreeMap;
use std::sync::Arc;

use anyhow::Result;

use super::input::FastaRecord;
use super::runtime::BatchResults;
use super::subjects::Subjects;
use super::PROTEIN_SUBJECTS;
use crate::algorithm::common::database::{self as shared, PreliminaryReadError};
use crate::algorithm::common::held_database::{HeldDatabase, SearchDatabase};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::blast_xml::HitTaxonomy;
use crate::report::db_subject::{HitLoads, ParsedSubject};
use crate::report::pairwise::PairwiseDatabase;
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

    /// `program` is the opening's; no field of its own is made again. What each search sets for
    /// itself (`reading_tax_names`, `showing_gis`, `keeping_scope`, `with_mt_stop_at_negative`)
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
        } = self;
    }
}

impl BlastxDatabase {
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

    /// Whether NCBI's formatter keeps its scope across query batches (`shared::TaxdbRun::
    /// set_keeps_scope`, `SeqDb::set_formatter_keeps_scope`: BLAST XML, outfmt 5), and whether
    /// XML2/JSON taxonomy reads belong to a secondary format
    /// (`shared::TaxdbRun::set_separate_xml2`).
    pub(crate) fn keeping_scope(
        mut self,
        keeps: bool,
        separate_xml2: bool,
        record_keeps: Option<bool>,
    ) -> Self {
        self.taxdb.set_keeps_scope(keeps);
        self.db.set_formatter_keeps_scope(keeps);
        self.taxdb.set_separate_xml2(separate_xml2);
        self.taxdb.set_record_keeps_scope([record_keeps]);
        self.taxdb.set_single_round_scope(true);
        self
    }

    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch
    /// (`shared::TaxdbRun::reset_scope`).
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
        let mut db = shared::open_database(name, Self::SEQTYPE, settings, refusal)?;
        // rpstblastn's database is an RPS database (`ProgramName::of`).
        let profiles = if program.upper == super::args::ProgramName::RPSTBLASTN.upper {
            crate::seqdb::SearchProfiles::Rps
        } else {
            crate::seqdb::SearchProfiles::None
        };
        shared::restrict_database(
            &mut db,
            name,
            list,
            mask,
            profiles,
            diagnostics,
            refusal,
            posts,
        )?;
        Ok(Self {
            db,
            name: name.to_vec(),
            taxdb: shared::TaxdbRun::running(posts),
            formatter_reads: shared::FormatterReads::of(settings),
            program: refusal,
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
        held.open(
            name,
            first_query_ordinal,
            stream,
            archive,
            |diagnostics, _| {
                Self::open_restricted(name, settings, list, mask, diagnostics, program)
            },
        )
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

    /// Whether a batch's prefetch can stop at a lookup that fails on a file with NCBI's exception
    /// (`shared::TaxdbRun::prefetch_can_stop`, decided once for the run): a database with parsed
    /// Seq-ids whose lookups can fail so.
    pub(crate) fn prefetch_can_stop(&self) -> bool {
        self.parsed_seqids() && self.taxdb.prefetch_can_stop(&self.db)
    }

    /// The `-db` value as NCBI keeps it.
    pub(crate) fn name(&self) -> &[u8] {
        &self.name
    }

    /// How NCBI names the database's ordinal ids (`shared::parsed_refusal`).
    pub(crate) fn oid_map(&self) -> crate::seqdb::OidMap<'_> {
        self.db.oid_map()
    }

    /// Whether `taxdb.bti` resolves on NCBI's search path, so that the XML2 and JSON formats
    /// write the scientific name of a taxid (`SeqDb::taxdb_found`) and the batches' prefetch
    /// reads the taxonomy database (`ReportedSubjects::batch_prefetch`); asked once for the
    /// run (`shared::TaxdbRun::found`).
    pub(crate) fn taxdb_found(&self) -> bool {
        self.taxdb.found(&self.db)
    }

    /// NCBI's posts of the titles that a batch's Seq-aligns of the subjects `aligned` read and of
    /// its loads (what the run's reports read, and the batch's `titles`, with its distinct
    /// subjects; `shared::batch_title_posts`, asked before the batch's prefetch:
    /// the run's record as it is, `shared::PrefetchLookups::now`). `scope`: the batch's queries,
    /// which NCBI's scope finds before it loads a subject with their id.
    pub(crate) fn batch_title_posts(
        &self,
        aligned: impl IntoIterator<Item = u32> + Clone,
        utf8_posted: bool,
        (title_reads, titles): (shared::TitleReads, &BatchTitles),
        scope: &shared::LoadScope<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_title_posts(
            &self.db,
            aligned,
            utf8_posted,
            Some(shared::PrefetchLookups::now(&self.taxdb)),
            (
                title_reads,
                &titles.subjects,
                shared::ParsedOf {
                    named: scope.named,
                    of: &|ordinal| {
                        let subject = titles.parsed.get(&(ordinal as usize));
                        scope.load_of(subject.map(Arc::as_ref))
                    },
                },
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

    /// Whether the batches' fetches of the run may be refused for NCBI's taxonomy cache
    /// (`shared::TaxdbRun::cache_may_refuse`): the prefetch of outfmt 5 and of 13 to 16, or the
    /// reports' reads where it is off, where NCBI's order of the loads is not known, which an XML
    /// run holds its document for.
    pub(crate) fn cache_may_refuse(&self) -> bool {
        self.taxdb.cache_may_refuse(&self.db)
    }

    /// Whether a later query batch of a run that writes BLAST XML or an XML2 or JSON document
    /// could still be refused, which only the batch's hits show, so that the run holds what it
    /// writes until its epilog (the command line's document, `native::run_inner`; every format of
    /// a library call, `local::report_batches`) and the refusal follows no byte:
    /// - with `taxdb.bti` on the search path, a taxonomy database record (`taxdb_may_refuse`),
    ///   or a fetch where NCBI's taxonomy cache would repeat the offset error
    ///   (`cache_may_refuse`: the prefetch of outfmt 5 and of 13 to 16, or the reports' reads
    ///   where it is off);
    /// - with parsed Seq-ids, one of the batch's subjects (`ReportedSubjects::for_batch`).
    ///
    /// The taxids of every sequence are looked up here, once (DECISIONS 32); the usual run, in
    /// which none would be refused, writes batch by batch.
    pub(crate) fn later_batch_may_refuse(&self) -> bool {
        let taxdb_may_refuse =
            self.taxdb_found() && (self.taxdb_may_refuse() || self.cache_may_refuse());
        taxdb_may_refuse || self.parsed_seqids()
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
/// records the report writers index (`gnl|BL_ORD_ID|n`, the stored title, the letters of
/// the stored bytes), the stored titles, and the tabular ids when a tabular format is
/// written.
#[derive(Default)]
pub(crate) struct ReportedSubjects {
    records: Vec<FastaRecord>,
    titles: Vec<Arc<[u8]>>,
    /// `None` where the lookup fails (`common::tabular::SubjectId`).
    tabular_ids: Vec<Option<String>>,
    /// The ordinal id of each rank, ascending.
    ordinals: Vec<u32>,
    /// The OID of each rank, which names a sequence without parsed Seq-ids (the Seq-ids of the
    /// Seq-annots, `general { db "BL_ORD_ID", tag id <oid> }`).
    oids: Vec<crate::seqdb::Oid>,
    /// By rank: the Blast-def-line taxid and what the taxonomy database says of it, and the
    /// taxonomy database's messages of the batch (XML2 and JSON with `-db` only; empty
    /// otherwise, which reads as no taxid).
    taxids: Vec<i32>,
    taxonomy: Vec<HitTaxonomy>,
    /// What the taxonomy database says of each definition line's taxid of a sequence with
    /// parsed Seq-ids, by rank (`shared::read_reported_taxonomy`; empty as `taxonomy`).
    parsed_taxonomy: Vec<Vec<HitTaxonomy>>,
    taxdb_notes: shared::TaxdbNotes,
    /// The reported ranks whose taxonomy the XML2 and JSON reports read (`read_taxonomy`), those
    /// that the reports load; `None` for another format.
    xml_ranks: Option<std::collections::BTreeSet<usize>>,
    /// What the batch's reports do at the `Hit` of each subject, by rank (`HitLoads`, the one
    /// answer: a subject whose `Hit` throws, one that no report loads), which the refusals, the
    /// names, the taxonomy reads and the run's record of the loads take.
    loads: HitLoads,
    /// The ranks that no report of the batch reads: past the formatter's cut in every query's
    /// lists (`BatchTitles::cut_to_shown`).
    past_cut: std::collections::BTreeSet<usize>,
    /// The loader's `m_Ids` after the walk of the batch's loads (`HitLoads::of_noted`), for the
    /// order of those loads in the run's record of the batch (`note_loaded`, which takes it and
    /// drops it: kept only until that note, before the batch's reports are written); `None`
    /// where the walk tells no order (`HitLoads::of_noted`) or the batch loads nothing
    /// (no report and no prefetch reads it: no note of it has loads to order).
    walk: Option<crate::report::db_subject::WalkIds>,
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
    /// The query Bioseqs that NCBI's scope finds for the reported sequences.
    finds: BatchFinds,
    /// NCBI's posts of each read of a reported sequence's definition line by a custom table's
    /// rows, by rank (`shared::title_decodes`; `title_decodes`).
    title_decodes: crate::report::query_warnings::TitleDecodes,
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
    listed: BTreeMap<usize, Option<Arc<[u8]>>>,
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

impl BatchTitles {
    /// The reported sequences with parsed Seq-ids, each with its ordinal id, whose lookups decide
    /// whether the batch's prefetch fails (`shared::BatchPrefetch::prefetch_fails_in`, asked by
    /// `native::BatchPrefetch::report_read`).
    pub(crate) fn parsed_subjects(&self) -> impl Iterator<Item = (u32, &ParsedSubject)> {
        self.parsed
            .iter()
            .filter_map(|(&oid, subject)| Some((u32::try_from(oid).ok()?, subject.as_ref())))
    }

    /// Whether the batch reports a sequence with parsed Seq-ids.
    pub(crate) fn any_parsed(&self) -> bool {
        !self.parsed.is_empty()
    }

    /// Whether the prefetch of the query batch whose hit lists are `batches` (their subjects named
    /// by ordinal id) stops the run at a Seq-align id whose lookup or Bioseq load fails
    /// (`shared::batch_prefetch`): the batch's one answer, `shared::batch_stops`, of the subjects
    /// that its prefetch reads (`ReportedSubjects::prefetch_subjects`).
    fn stops(
        &self,
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        queries: &shared::PrefetchQueries<'_>,
    ) -> bool {
        self.any_parsed()
            && shared::batch_stops(
                &database.db,
                batches
                    .iter()
                    .flat_map(|batch| batch.queries.iter().flatten())
                    .filter(|list| super::report::reported(list, gapped))
                    .filter_map(|list| {
                        Some(shared::PrefetchSubject::unflipped(
                            u32::try_from(list.oid).ok()?,
                            self.parsed.get(&list.oid).map(Arc::as_ref),
                        ))
                    }),
                queries,
            )
    }

    /// LOSAT's refusal of the batch where its prefetch, which a later format of the call runs and
    /// the first does not, stops that format's run alone (`shared::later_stop_refusal`).
    pub(crate) fn refuse_later_stop(
        &self,
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<()> {
        if !self.stops(database, batches, gapped, queries) {
            return Ok(());
        }
        Err(shared::later_stop_refusal(
            self.parsed_subjects()
                .map(|(ordinal, subject)| (ordinal, Some(subject))),
            |ordinal| database.db.oid(ordinal),
            database.program,
        ))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:804-813
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-679
    /// The formatter's cut `cut` of each query's hit lists of `batches` (named by ordinal id;
    /// `BatchResults::shown`; `usize::MAX`: none), in one walk, query by query, with the subjects
    /// past it in every query's lists (none where nothing is cut, or where the reports take every
    /// list, `every_list`): the reports read nothing of them, while NCBI's prefetch, which runs
    /// before the cut, looks up the Seq-align ids of all. Made before the check of the subjects'
    /// ids (`refuse_ids_of_queries`), which asks what the reports read.
    ///
    /// RPSTBLASTN's merged lists of several volumes may be longer than the hit list size: NCBI's
    /// formatter keeps the Seq-aligns of its first `cut` subjects, counting following ones whose
    /// Seq-ids match as one (`PruneSeqalign`, cited at `shared::joined_cut`): a copy of one record
    /// that follows another is kept with it, as RPSBLAST's lists are
    /// (`blastp::blast_engine::database::ListedTitles::joined_cut`); two other profiles that the
    /// count reaches with matching Seq-align ids are LOSAT's refusal (`ReportCut::refusal`), which
    /// a batch that its prefetch stops, without reports, does not have (`for_batch`).
    pub(crate) fn cut_to_shown(
        &self,
        database: &BlastxDatabase,
        batches: &mut [BatchResults],
        (cut, every_list): (usize, bool),
    ) -> ReportCut {
        let mut of = ReportCut {
            cut,
            every_list,
            ..ReportCut::uncut()
        };
        if cut == usize::MAX {
            return of;
        }
        let mut kept = std::collections::BTreeSet::new();
        let subject =
            |oid: usize| Some((u32::try_from(oid).ok()?, self.parsed.get(&oid)?.as_ref()));
        for batch in batches {
            let mut shown = Vec::with_capacity(batch.queries.len());
            for (qidx, lists) in batch.queries.iter().enumerate() {
                let query = batch.query_ordinal + qidx;
                let mut keep = cut;
                if self.any_parsed() && lists.len() > cut {
                    match shared::joined_cut(
                        query,
                        cut,
                        lists.iter().map(|list| subject(list.oid)),
                        database.db.oid_map(),
                        database.program,
                    ) {
                        Ok(joined) => keep = joined,
                        Err(refusal) => {
                            of.refusal.get_or_insert(refusal);
                        }
                    }
                }
                let (reported, cut_off) = lists.split_at(lists.len().min(keep));
                kept.extend(reported.iter().map(|list| list.oid));
                of.past.extend(cut_off.iter().map(|list| list.oid));
                shown.push(keep);
            }
            batch.shown = shown;
        }
        if every_list {
            of.past.clear();
        } else {
            of.past.retain(|oid| !kept.contains(oid));
        }
        of
    }

    /// The check of line RG item X7 (`shared::refuse_ids_of_reported` with `run`) of each reported
    /// sequence with parsed Seq-ids of the batches `batches` of one reader batch (their hit lists
    /// named by ordinal id, before `ReportedSubjects::for_batch`), against the queries that NCBI's
    /// scope holds for the batch (`queries`), where the reports resolve the subjects' Seq-align
    /// ids (`native::ReportedAsks::resolves_subjects`): the queries that the scope finds are noted
    /// in `finds`, which the batch's prefetch, its loads and its reports take. The query of a
    /// report is `BatchResults::query_ordinal`, which counts from the reader batch, and the query's
    /// index; any refusal names the running application `app` (`ProgramName::refusal`).
    ///
    /// A sequence past the lists that a query's report reads (`shown`, `BatchResults::read_lists`),
    /// which no report of that query writes, is read by the batch's prefetch alone: where the scope
    /// finds a query for it there (`BatchQueries::at_prefetch`), NCBI's prefetch loads nothing of
    /// it (`BatchFinds::unread`); where only a later batch's query has its id (outfmt 5), the scope
    /// does not hold that query yet, and NCBI loads the sequence, whose ids its data loader then
    /// keeps. What LOSAT does not write of a find is no refusal there, and LOSAT's prefetch
    /// loads as NCBI's (`shared::prefetch_selection` leaves out a load that would write a text where
    /// the scope surely finds a query). Refused is a sequence that the prefetch loads (`prefetched`)
    /// and whose Seq-align id itself a later batch's query has (`BatchQueries::later_batch_has`):
    /// NCBI's kept scope searches that query as the sequence, a protein, and ends there
    /// (`Incompatible sequence codings`, exit status 3); and a find that is neither noted nor sure
    /// (`PrefetchFind::Unsure`), whose sequence LOSAT's prefetch loads: of a sequence whose load
    /// writes a text (`ParsedSubject::load_writes_text`), and by a name that NCBI's lookup may skip
    /// (`relation::asks_name_blockers`; every other weak find is NCBI's too), where NCBI may load
    /// the sequence, whose other ids a later batch's lookups then find.
    pub(crate) fn refuse_ids_of_queries(
        &self,
        database: &BlastxDatabase,
        (batches, gapped, (shown, prefetched)): (&[BatchResults], bool, (&ReportCut, bool)),
        queries: &crate::blastinput::query_batch::BatchQueries<'_>,
        finds: &mut BatchFinds,
        run: &crate::report::query_bioseq::SeenRun<'_, '_>,
        app: &str,
    ) -> Result<()> {
        use crate::blastinput::query_batch::PrefetchFind;
        let first = finds.first;
        // Each reported list with the query of its report and whether that report reads it.
        let lists = batches.iter().flat_map(|batch| {
            batch
                .queries
                .iter()
                .enumerate()
                .flat_map(move |(index, lists)| {
                    let read = batch.read_lists(index, shown.cut, shown.every_list).len();
                    let query = first + batch.query_ordinal + index;
                    (lists.iter().enumerate()).map(move |(at, list)| (query, at < read, list))
                })
        });
        for (query, read, list) in lists.filter(|(.., list)| super::report::reported(list, gapped))
        {
            let (Some(subject), Ok(ordinal)) =
                (self.parsed.get(&list.oid), u32::try_from(list.oid))
            else {
                continue;
            };
            let checked = shared::refuse_ids_of_reported(
                |_| Some(subject.as_ref()),
                // A nucleotide query is never compared with the protein sequence.
                [(query, ordinal, Vec::<std::ops::Range<usize>>::new, false)],
                database.oid_map(),
                queries,
                &mut finds.seen,
                run,
                app,
            );
            let refuses = read || prefetched && queries.later_batch_has(query, subject);
            if refuses && checked.is_err() {
                return checked;
            }
            if read {
                continue;
            }
            let held = if finds.notes(ordinal) {
                PrefetchFind::Query
            } else if checked.is_ok() {
                PrefetchFind::Nothing
            } else {
                queries.at_prefetch(query, subject)
            };
            let writes_text =
                || subject.load_writes_text(database.taxdb.loads_write_texts(&database.db));
            let may_skip = || crate::seqid::relation::asks_name_blockers(subject.alignment_id());
            if held == PrefetchFind::Unsure && (may_skip() || writes_text()) {
                checked?;
            }
            if held != PrefetchFind::Nothing {
                finds.unread.insert(ordinal);
            }
        }
        Ok(())
    }
}

/// The formatter's cut of a reader batch's hit lists (`BatchTitles::cut_to_shown`).
pub(crate) struct ReportCut {
    /// The number of lists that NCBI's formatter keeps of each query (`usize::MAX`: every one).
    cut: usize,
    /// Whether the batch's reports read every list all the same (`BatchResults::read_lists`).
    every_list: bool,
    /// The ordinal ids of the subjects that no report reads.
    past: std::collections::BTreeSet<usize>,
    /// LOSAT's refusal of the first query whose cut it does not know, given where the batch has
    /// reports.
    refusal: Option<anyhow::Error>,
}

impl ReportCut {
    /// Of lists that nothing cuts.
    pub(crate) fn uncut() -> Self {
        Self {
            cut: usize::MAX,
            every_list: false,
            past: Default::default(),
            refusal: None,
        }
    }
}

/// The query Bioseqs that NCBI's scope finds for the reported sequences of a reader batch
/// (`BatchTitles::refuse_ids_of_queries`), noted before its prefetch: the scope gives such a
/// sequence from the query, so the BLAST database data loader neither looks it up nor loads it.
#[derive(Default)]
pub(crate) struct BatchFinds {
    /// By the run's searched query and the ordinal id (`report::query_bioseq`).
    seen: crate::report::query_bioseq::FoundShown,
    /// The ordinal ids past the lists that a query's report reads for which the scope finds a
    /// query at the batch's prefetch, noted in `seen` or not (`BatchQueries::at_prefetch`; not
    /// where only a later batch's query has the id): NCBI's data loader loads none of them there
    /// (`ReportedSubjects::note_loaded`).
    unread: std::collections::BTreeSet<u32>,
    /// The run's searched query of the reader batch's first query.
    first: usize,
    /// The number of the reader batch's queries.
    queries: usize,
}

impl BatchFinds {
    /// No find yet, for the reader batch of `queries` queries whose first is the run's `first`.
    pub(crate) fn of_batch(first: usize, queries: usize) -> Self {
        Self {
            first,
            queries,
            ..Self::default()
        }
    }

    /// The batch's finds, by query of the reader batch.
    fn numbered(&self) -> crate::report::query_bioseq::FoundFrom<'_> {
        self.seen.numbered_from(self.first)
    }

    /// Whether the batch's prefetch loads nothing of the sequence `oid` past the lists that the
    /// reports read (`unread`).
    fn leaves_unread(&self, oid: usize) -> bool {
        u32::try_from(oid).is_ok_and(|ordinal| self.unread.contains(&ordinal))
    }

    /// Whether the finds hold a query of the batch for the sequence `ordinal`.
    fn notes(&self, ordinal: u32) -> bool {
        self.numbered().in_batch(0..self.queries)(ordinal)
    }

    /// The batch `queries`, whose prefetch neither looks up nor loads the sequences that its scope
    /// finds as a query (`shared::PrefetchQueries::finding`): what its prefetch, the answer of its
    /// failure (`shared::BatchPrefetch::prefetch_fails_in`) and its stop ask.
    pub(crate) fn left_out_of<'a>(
        &'a self,
        queries: shared::PrefetchQueries<'a>,
    ) -> shared::PrefetchQueries<'a> {
        queries.finding(self.numbered(), 0..self.queries)
    }
}

/// The records of the holders that the reports of a batch write for its subjects
/// (`shared::ShownHolders::shown`; `parsed`: the batch's subjects with parsed Seq-ids by ordinal
/// id, `loads` by ordinal id), by ordinal id; `holder_tables`: what the tables read of a holder
/// besides its record (`shared::HolderTables`). The reports read the holder's letters
/// (`read_oid`), the gap residue past the end of a holder shorter than the aligned range
/// (`report::row_letters::shown_subject_letter`), on which every table counts its identities
/// (from its rows, `tabular::write_tabular`), as NCBI. `past_cut`: the ordinal ids that no report
/// reads (`ReportCut`).
fn shown_records(
    database: &BlastxDatabase,
    parsed: &BTreeMap<usize, Arc<ParsedSubject>>,
    loads: &HitLoads,
    (holder_tables, past_cut): (shared::HolderTables, &std::collections::BTreeSet<usize>),
    (finds, seen): (
        &BTreeMap<u32, crate::report::query_bioseq::ScopeFinds>,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
) -> Result<BTreeMap<usize, crate::report::shown_bioseq::ShownBioseq>> {
    let mut records = BTreeMap::new();
    if !loads.writes_any_shown() {
        return Ok(records);
    }
    // The holders' loads come after the batches before, whose lookups the run recorded
    // (`shared::PrefetchLookups`).
    let holders = shared::ShownHolders::new(
        &database.db,
        (crate::blastinput::app::Program::Blastx, None),
        database.program,
        shared::PrefetchLookups::now(&database.taxdb),
    )
    .with_unread(past_cut);
    for (&oid, subject) in parsed.iter().filter(|(oid, _)| !past_cut.contains(oid)) {
        let ordinal = u32::try_from(oid)?;
        let Some(bioseq) = holders.shown(
            loads.merged(),
            oid,
            (ordinal, subject),
            (
                holder_tables,
                finds.get(&ordinal).copied().unwrap_or_default(),
            ),
            seen,
        )?
        else {
            continue;
        };
        records.insert(oid, bioseq);
    }
    Ok(records)
}

/// Tells the sequences of `parsed` (by ordinal id) that the scope of every query that reports them
/// finds as a query (`finds`) that they are ([`ParsedSubject::found_as_query`]), for the check of
/// the hits that the reports join and for the writer, which join by one record.
fn mark_found(
    parsed: &mut BTreeMap<usize, Arc<ParsedSubject>>,
    finds: &BTreeMap<u32, crate::report::query_bioseq::ScopeFinds>,
) {
    for (&ordinal, _) in finds.iter().filter(|(_, finds)| finds.every) {
        if let Some(subject) = parsed.get_mut(&(ordinal as usize)) {
            *subject = Arc::new(subject.found_as_query());
        }
    }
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

impl ReportedSubjects {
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
    /// (`shared::read_header`). A title LOSAT does not show as NCBI is its refusal
    /// (`check_reported_title`, after the batch's reads, whose error comes first: NCBI's Seq-aligns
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
        // up before it filters the HSPs); only the reported ones have their titles read.
        let mut listed: BTreeMap<usize, Option<Arc<[u8]>>> = BTreeMap::new();
        let mut parsed: BTreeMap<usize, Arc<ParsedSubject>> = BTreeMap::new();
        // The sources of the empty stored titles that NCBI makes from them.
        let mut sources: BTreeMap<usize, crate::report::defline::SourceTaxname> = BTreeMap::new();
        let mut subjects = Vec::new();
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
                    if !reported {
                        listed.insert(list.oid, None);
                        continue;
                    }
                    let ordinal = u32::try_from(list.oid)?;
                    subjects.push(ordinal);
                    match shared::read_header(
                        &headers,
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
                            listed.insert(list.oid, Some(Arc::from(stored.title)));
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
                            listed.insert(list.oid, Some(Arc::from(subject.first_title())));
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
    /// `ParsedSubject::fetched`, of `shared::check_shown_parsed_subject` (with `pairwise`), of
    /// `shared::check_joined_hits` (with `joined`: outfmt 0 to 5, 13 to 16 and a table with
    /// `qcovs` or `qcovus`) and of `ParsedSubject::tabular_ids` (with `tabular_reads`, and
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
    /// The batch's prefetch stops the run where it reads a subject whose lookup fails on a file
    /// with NCBI's exception (`prefetched`, `shared::batch_prefetch`).
    /// `read`: how the batch's reports read the subjects (`native::BatchPrefetch::report_read`, the
    /// answer of `shared::BatchPrefetch`): one by one where its prefetch is off, or fails (at an
    /// unranged row before it loads anything, or at a subject whose lookup throws on the id,
    /// `ReportRead::prefetch_fails`: after the subjects that it may have loaded,
    /// `shared::BatchPrefetch::loads_one_by_one`), in the scope of the batch that it numbers (its
    /// first query in the run). `shown`: the formatter's cut of each query's
    /// lists to the hit list size where RPSTBLASTN merges several volumes
    /// (`ResolvedOptions::shown_lists`; `usize::MAX` for every other search), which counts
    /// following lists whose Seq-align ids match as one subject (`BatchResults::shown`, which
    /// every report that NCBI cuts reads, `ResolvedOptions::shown_lists`: BLAST XML, XML2 and
    /// JSON too, whose `Hit`s `HitLoads` reads from the same lists, `BatchResults::cut_lists`). A
    /// subject past it in every query's lists has the refusals of the prefetch's load alone
    /// (`BatchTitles::cut_to_shown`), but with `ReportCut::every_list`: a report that NCBI does not
    /// cut (the organism report) reads it. `finds`: the queries that the batch's scope finds for
    /// the subjects (`BatchTitles::refuse_ids_of_queries`), which its prefetch (of
    /// `prefetch_queries`), its loads and its reports take.
    /// `after`: what the reports do after a subject whose lookup throws (the run's answer,
    /// `FormatThrow::of_formats`, or a refusal with its reason), for `HitLoads::of_noted` (where
    /// `read` is one by one, which subjects throw and which no report loads; the refusals, the
    /// names, the tables' rows, the taxonomy reads and the run's record of the loads,
    /// `note_loaded`, take that one answer), with how a pairwise report reads the subjects
    /// (`pairwise_read_order`), also in each of the call's sorts (`shared::check_joined_hits`): the
    /// batch's reports come after the loads of the record (the batches before and the calls before,
    /// `TaxdbRun::loads_before`), in the batch's scope (`HitLoads::of_noted`). `holder_tables`:
    /// what the tables read of a holder besides its record (`shared::HolderTables`), which decides
    /// whether the reports write the record of a holder (`shown_records`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn for_batch<'q>(
        database: &BlastxDatabase,
        subjects: Subjects<'_>,
        batches: &mut [BatchResults],
        titles: BatchTitles,
        gapped: bool,
        tabular: bool,
        tabular_reads: bool,
        pairwise: bool,
        structured: bool,
        taxids: bool,
        joined: shared::JoinedHits,
        taxonomy: bool,
        words: crate::report::tabular::PrintedIds,
        prefetched: bool,
        read: crate::report::db_subject::ReportRead,
        shown: ReportCut,
        after: (
            crate::report::db_subject::FormatThrow,
            Option<crate::report::pairwise::PairwiseReading>,
        ),
        holder_tables: shared::HolderTables,
        (prefetch_queries, finds): (shared::PrefetchQueries<'q>, &'q BatchFinds),
    ) -> Result<Self> {
        let seen = finds.numbered();
        let prefetch_queries = finds.left_out_of(prefetch_queries);
        // A batch whose prefetch stops the run (`BatchTitles::stops`) stops it before any of its
        // reports: none of their checks and reads is made.
        let reports = !(prefetched && titles.stops(database, batches, gapped, &prefetch_queries));
        let scope = std::cell::OnceCell::new();
        let BatchTitles {
            listed,
            mut parsed,
            mut sources,
            subjects: _,
            utf8: _,
            held,
        } = titles;
        // The formatter's cut of the batch's lists: LOSAT's refusal of it is the reports'.
        let ReportCut {
            cut,
            every_list,
            past: past_cut,
            refusal,
        } = shown;
        if let Some(refusal) = refusal.filter(|_| reports) {
            return Err(refusal);
        }
        // What the reports do at each subject's `Hit`, by ordinal id (renamed to ranks below),
        // with the `Hit`s that the writer makes (`blast_xml::write_blastx_xml`: the reported lists
        // of each query that the cut above keeps, or all of them, `BatchResults::read_lists`,
        // `report::reported`), by the query of the reader batch.
        let report_lists: Vec<(usize, &[super::results::HspList])> = batches
            .iter()
            .flat_map(|batch| {
                (0..batch.queries.len()).map(move |qidx| {
                    (
                        batch.query_ordinal + qidx,
                        batch.read_lists(qidx, cut, every_list),
                    )
                })
            })
            .collect();
        // How the scopes of the queries that report each subject find a query for it (by ordinal
        // id; `FoundFrom::scope_finds`).
        let mut scope_finds = BTreeMap::new();
        if seen.any() {
            let mut reporting: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
            for batch in batches.iter() {
                for (qidx, lists) in batch.queries.iter().enumerate() {
                    for list in lists
                        .iter()
                        .filter(|list| super::report::reported(list, gapped))
                    {
                        reporting
                            .entry(u32::try_from(list.oid)?)
                            .or_default()
                            .push(batch.query_ordinal + qidx);
                    }
                }
            }
            for (ordinal, queries) in reporting {
                scope_finds.insert(ordinal, seen.scope_finds(queries, ordinal));
            }
        }
        let (after, pairwise_reading) = after;
        // What the check of the joined hits asks, however the reports read their subjects.
        let joining_reading = pairwise_reading;
        let one_by_one = read.one_by_one;
        // A pairwise report's reads (`pairwise_read_order`), of the lists that the formatter's cut
        // keeps (`BatchResults::cut_lists`).
        let pairwise_reading = pairwise_reading
            .filter(|_| one_by_one && after.run().is_some_and(|run| run.after.is_pairwise()));
        let read_order = |reading| {
            let queries = batches
                .iter()
                .flat_map(|batch| (0..batch.queries.len()).map(move |index| (batch, index)));
            let orders = queries.map(|(batch, index)| {
                pairwise_read_order(
                    batch.cut_lists(index, cut),
                    batch.prepared.original_lengths[index],
                    gapped,
                    |oid| parsed.get(&(oid as usize)).map(Arc::as_ref),
                    reading,
                )
            });
            orders.collect::<Result<Vec<_>>>()
        };
        let pairwise_reads = pairwise_reading.map(read_order).transpose()?;
        let mut pairwise_reads = pairwise_reads.into_iter().flatten();
        // The sequences past the lists that the reports read, which NCBI's prefetch loads in one
        // pass with those of the lists, by report: not one that the scope finds as a query there.
        let past_lists = if past_cut.is_empty() {
            Vec::new()
        } else {
            batches
                .iter()
                .flat_map(|batch| &batch.queries)
                .map(|lists| {
                    lists
                        .iter()
                        .filter(|list| super::report::reported(list, gapped))
                        .map(|list| list.oid)
                        .filter(|oid| past_cut.contains(oid))
                        .filter(|&oid| !finds.leaves_unread(oid))
                        .collect()
                })
                .collect()
        };
        // The reports of one query batch, in its scope, with the walk's `m_Ids` for the batch's
        // note (`note_loaded`); the lines of a holder that no report names are read from the
        // database.
        let (loads, walk) = HitLoads::of_noted(
            database
                .taxdb
                .loads_before(crate::report::db_subject::FormatAnswers::FIRST, read.batch),
            after,
            report_lists.iter().map(|(_, lists)| {
                let keys = match pairwise_reads.next() {
                    Some(reads) => crate::report::db_subject::ReportKeys::Pairwise(reads),
                    None => crate::report::db_subject::ReportKeys::Entries(
                        lists
                            .iter()
                            .map(|list| super::report::reported(list, gapped).then_some(list.oid))
                            .collect(),
                    ),
                };
                (read, keys)
            }),
            |oid| parsed.get(&oid).map(Arc::as_ref),
            // A list's rows read its subject where one of the HSPs that they show has
            // identities (`report::reads_list`).
            |report, list| {
                report_lists[report].1[list]
                    .hsps
                    .iter()
                    .filter(|hsp| super::report::has_seqalign(hsp, gapped))
                    .map(|hsp| hsp.identity)
                    .max()
                    .unwrap_or(0)
            },
            (
                // A subject that the batch's scope finds as a query is loaded by none of them.
                &crate::report::db_subject::CallReads {
                    prefetched: past_lists,
                    found: shared::found_keys(
                        seen,
                        report_lists
                            .iter()
                            .enumerate()
                            .flat_map(|(report, &(query, lists))| {
                                lists.iter().filter_map(move |list| {
                                    Some((report, query, u32::try_from(list.oid).ok()?))
                                })
                            }),
                    ),
                    ..Default::default()
                },
                &|holder| shared::holder_lines(&database.db, holder),
            ),
        );
        // The noted finds, where the call's formats read in different scopes.
        let noted = report_lists
            .iter()
            .enumerate()
            .flat_map(|(report, (_, lists))| {
                (lists.iter())
                    .filter(|list| super::report::reported(list, gapped))
                    .filter_map(move |list| Some((report, u32::try_from(list.oid).ok()?)))
            });
        shared::refuse_found_apart(
            &database.db,
            noted,
            &loads,
            |oid| parsed.get(&oid).map(Arc::as_ref),
            database.program,
        )?;
        let taxdb_found = database.db.taxdb_found();
        // The formats that read the subject's Bioseq; the Seq-annots and the archive write its
        // Seq-align id alone.
        let bioseq_reads = crate::report::db_subject::BioseqReads { taxonomy };
        let reads = tabular_reads || pairwise || structured || taxids || taxonomy;
        // The holders' records that the reports write for subjects (`shared::ShownHolders`).
        let shown_records = if reports {
            shown_records(
                database,
                &parsed,
                &loads,
                (holder_tables, &past_cut),
                (&scope_finds, seen),
            )?
        } else {
            BTreeMap::new()
        };
        // After the loads, whose model reads each sequence by its own id (`pairwise_read_order`).
        mark_found(&mut parsed, &scope_finds);
        // Each subject with the record that the reports write for it: its holder's where they write
        // one (`shown_records`, `Written::of`), so that two sequences whose holder is one record
        // (NCBI's lookup of the second's Seq-align id gives the first) are the copies that the
        // writer shows in one hit (`QuerySections::joins` of `reported.parsed`).
        let listed_record = |oid: usize| {
            let own = parsed.get(&oid)?.as_ref();
            Some(shared::ListedRecord {
                ordinal: u32::try_from(oid).ok()?,
                own,
                written: (shown_records.get(&oid)).map_or(own, |holder| holder.record.as_ref()),
            })
        };
        // The hits that the reports join, of the lists that the formatter's cut keeps
        // (`BatchResults::cut_lists`), in the search's order and in the sorts'.
        if reports && joined.any() && !parsed.is_empty() {
            // The number of the query's report in `loads`, which counts the queries of all the
            // batches (`report_lists`).
            let mut report = 0..;
            // Whether `mark_found` marked a sequence, which a hit may then show beside others.
            let finds = scope_finds.values().any(|finds| finds.every);
            for batch in batches.iter() {
                for (qidx, report) in (0..batch.queries.len()).zip(&mut report) {
                    let lists = batch.cut_lists(qidx, cut);
                    let throws = |oid: u32| {
                        loads.load_in(report, oid as usize)
                            == crate::report::db_subject::HitLoad::Throws
                    };
                    let finds = finds.then_some(&throws as &dyn Fn(u32) -> bool);
                    shared::check_joined_hits(
                        batch.query_ordinal + qidx,
                        (&loads, report, joined, finds),
                        lists
                            .iter()
                            .filter(|list| super::report::reported(list, gapped))
                            .map(|list| list.oid),
                        listed_record,
                        (joining_reading, |reading| {
                            pairwise_read_order(
                                lists,
                                batch.prepared.original_lengths[qidx],
                                gapped,
                                |oid| parsed.get(&(oid as usize)).map(Arc::as_ref),
                                reading,
                            )
                        }),
                        (database.db.oid_map(), database.program),
                    )?;
                }
            }
        }
        let mut reported = ReportedSubjects {
            walk: walk.filter(|_| reads || prefetched),
            ..ReportedSubjects::default()
        };
        // Whether the pairwise reports that the run makes show a subject (`shared::rank_read` of
        // the batch, the one answer of what the programs' reports show, `shared::RankReads`; line
        // RG-XT item X7-2h-U12, U10G's KNOWN 1 in BLASTX, row `db.runend.bx.src.0`): not one that
        // only the batch's Seq-aligns read, whose reports come after the one whose load ended the
        // run.
        let run_read =
            |oid: usize| shared::rank_read(loads.prefetches(0), prefetched, loads.load(oid));
        let pairwise_shows = |oid: usize| reports && pairwise && run_read(oid).shows();
        // The titles that LOSAT refuses where a load reads the subject (`read_titles`), as BLASTN
        // and TBLASTN ask them: not of one that the batch's Seq-aligns alone read, whose posts
        // `native::batch_titles` wrote.
        let shown = shared::ParsedShown {
            pairwise,
            titles: shared::TitleReads::Reports,
            ..Default::default()
        };
        for (ordinal, title) in &held {
            let read = || run_read(*ordinal as usize);
            title.check_reported(&database.db, *ordinal, (shown, read), database.program)?;
        }
        // Before the next batch's Seq-aligns: the loads of this one, which `native::batch_titles`
        // took before this walk.
        if database.walk_holds_title_loads() {
            shared::narrow_title_loads(
                &database.db,
                |ordinal| parsed.get(&(ordinal as usize)).map(Arc::as_ref),
                |ordinal| run_read(ordinal as usize),
            );
        }
        for (&oid, title) in &listed {
            let ordinal = u32::try_from(oid)?;
            let shown = title.is_some();
            // Whether a report reads the subject: the checks of the reports' reads are its alone;
            // NCBI's prefetch loads the others too.
            let read_here = reports && !past_cut.contains(&oid);
            let title = title.clone().unwrap_or_else(|| Arc::from(&b""[..]));
            let source = sources.remove(&oid).unwrap_or_default();
            // Whether the scope of every query that reports it finds a query for it.
            let found = scope_finds.get(&ordinal).is_some_and(|finds| finds.every);
            if read_here && shown && !parsed.contains_key(&oid) && pairwise_shows(oid) {
                shared::check_shown_protein_title(
                    &title,
                    || database.db.oid(ordinal),
                    database.program,
                )?;
            }
            // The record, letters and title that the reports write: the subject's, or those of
            // its holder (`shown_records`).
            let written = parsed.get(&oid).map(|subject| {
                let (load, spared) = loads.load_seen(oid, found);
                let holder = shown_records.get(&oid);
                let written =
                    crate::report::shown_bioseq::Written::of(holder, (ordinal, subject), || load);
                (written, spared)
            });
            let read_oid = written.map_or(oid, |(written, _)| written.ordinal as usize);
            let title = match written {
                Some((written, _)) if written.held => Arc::from(written.record.first_title()),
                _ => title,
            };
            if let Some((written, spared)) = written {
                let (subject, load) = (written.record, written.load);
                // A query of the batch's scope takes the subject's place (`spared`: a noted find,
                // which `refuse_found_apart` has checked above; or
                // `ParsedSubject::hidden_by_query`); never a holder's (`Written::seen_by_scope`),
                // nor, for a query that no find notes, where some format's scope may not hold it
                // (`HitLoads::scopes_apart`), whose report reads the subject itself: a hidden
                // subject without a Bioseq of its own (`scope_finds_none`), which no check below
                // refuses, is written apart from the query's record.
                let hidden = written.seen_by_scope(
                    parsed[&oid]
                        .hidden_by_query(|keys| prefetch_queries.surely_finds(keys, &scope)),
                );
                let apart = loads.scopes_apart();
                if apart && hidden && subject.empty_handle() {
                    let oid = database.db.oid(ordinal);
                    return Err(shared::found_apart_refusal(oid, subject, database.program));
                }
                let seen_by_scope = written.seen_by_scope(spared) || hidden && !apart;
                // Asked of the reported subject and its own load, whose sequence may be the holder
                // that is written.
                if reports && (read_here && reads || prefetched) {
                    // A load that would succeed is left out too where the scope finds a query (every
                    // format's scope: `apart`).
                    let found = || {
                        let keys = parsed[&oid].reported_keys();
                        prefetch_queries.surely_finds(keys, &scope)
                    };
                    let titles =
                        !apart && database.db.replaced_titles() && database.db.other_given();
                    shared::check_loaded_title(
                        &database.db,
                        &parsed[&oid],
                        loads.load(oid),
                        seen_by_scope || titles && found(),
                        database.program,
                    )?;
                }
                if read_here && reads {
                    subject
                        .fetched_with_scope(bioseq_reads, load, seen_by_scope)
                        .map_err(|reason| {
                            shared::parsed_refusal(
                                database.db.oid(ordinal),
                                &reason,
                                database.program,
                            )
                        })?;
                } else if reports && prefetched {
                    // Before the batch's prefetch, after the lookups of the batches before.
                    shared::check_prefetched_parsed(
                        &database.db,
                        subject,
                        load,
                        (ordinal, shared::PrefetchLookups::now(&database.taxdb)),
                        seen_by_scope,
                        database.program,
                    )?;
                }
                if read_here && pairwise_shows(oid) {
                    shared::check_pairwise_parsed(
                        subject,
                        loads.load(oid),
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
            let encoded = subjects.read_encoded(read_oid)?;
            // A taxid list's ordinal ids are its included OIDs in order; NCBI prints the OID
            // (line DI-8).
            let db_oid = database.db.oid(ordinal);
            reported.records.push(FastaRecord {
                internal_id: db_oid.fasta_id(),
                title: title.to_vec(),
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
        reported.loads = loads.renamed(|oid| rank.get(&oid).copied());
        reported.past_cut = past_cut.iter().map(|oid| rank[oid]).collect();
        if reports && taxids {
            // The taxid of each reported sequence, read apart from the titles for the XML2 and
            // JSON formats only, after the batch's prefetch (`read_taxonomy`); the sequences with
            // a title are the reported ones. Of those, the ones that the reports load
            // (`HitLoads::loaded`): the reads of a subject whose `Hit` throws, and of one shown
            // only after it, are never made (review 1 of line DBID pfoff-1, H1).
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
        if reports {
            reported.title_decodes =
                shared::title_decodes(&database.db, &reported.ordinals, database.program);
        }
        Ok(reported)
    }

    /// The batch's reported subjects with the batch's finds `finds`, those given to `for_batch`.
    pub(crate) fn with_finds(self, finds: BatchFinds) -> Self {
        Self { finds, ..self }
    }

    /// NCBI's prefetch of the query batch whose hit lists are `batches` (renamed to ranks by
    /// `for_batch`) on standard error (`shared::batch_prefetch`): the messages about the
    /// taxonomy database of the sequences of the lists that the reports show
    /// (`report::reported`), the ones whose titles `for_batch` reads, with the definition lines
    /// of those with parsed Seq-ids, then the warning where the prefetch fails at a subject whose
    /// lookup fails (the protein subject has no strand). Without `taxdb.bti` on the search path
    /// no text, and nothing read. A taxonomy database that LOSAT cannot read as NCBI does is
    /// refused (`shared::TaxonomyRefusal`); a header whose taxid does not decode is the reader's
    /// error.
    ///
    /// A subject whose lookup fails on a file stops the run there (`shared::batch_prefetch`):
    /// BLASTX writes each batch's reports before it searches the next, so the error of the batch
    /// of `queries` names query 0 (`native::reported_batch`; `native::reported_error` takes the
    /// error alone), and the run's record holds what NCBI's data loader loaded for the batches before
    /// (`note_loaded`).
    pub(crate) fn batch_prefetch(
        &self,
        database: &BlastxDatabase,
        batches: &[BatchResults],
        gapped: bool,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_prefetch(
            &database.db,
            &database.taxdb,
            std::iter::empty(),
            self.prefetch_subjects(batches, gapped),
            database.program,
            // The model of each batch follows the reports of the batches before, so the texts
            // that their loads left are the model's (`ReadLoad::place`): no outfmt 5 reports
            // before it (`PrefetchQueries::after_xml_reports`).
            queries,
        )
    }

    /// The run's record of the sequences that NCBI's BLAST database data loader loaded for the
    /// query batch whose hit lists are `batches` (`shared::TaxdbRun::note_loaded`): BLASTX writes
    /// each batch's reports before it searches the next and keeps none of their lists, so each
    /// batch that does not stop is recorded for the stop of a later batch's prefetch (nothing for
    /// a database that cannot stop). `loads`: what the batch's loads read of the lists that the
    /// reports show (`shared::BatchLoads::Prefetched` where its prefetch read them, BLASTX's
    /// prefetched set being its reported set, `BatchLoads::reported_rows`; where it is off, or
    /// failed before it loaded anything, the rows of its reports; review 3 of line DBID loadord,
    /// H2), of each query whose report NCBI writes (`BatchLoads::report_spans`, the walk of
    /// `shared::LoadedBefore::subjects`: not one whose outfmt 5 report NCBI's XML stream cut
    /// before its hits, `cuts`, by query of the reader batch; review 6, H2). Not
    /// `LoadedBefore::subjects` itself: these loads are `BatchPrefetch::loads` (the rows where
    /// the prefetch fails at an empty subject row with the prefetch on, which the Seq-aligns'
    /// count that `subjects` asks cannot tell), and the lists nest in `BatchResults` by query
    /// of each search batch, not one slice by query of the call (review 7, L2). `batch`: the
    /// reader batch's number in the run (`for_batch`).
    ///
    /// With them the walk's held loads of the batch's reports and the order of its loads
    /// (`walk`, `TaxdbRun::note_loaded_with`), as psiblast's rounds give theirs: the record takes
    /// the walk's answer of each load, which sequence registered a handle last, and the loads that
    /// NCBI's places answered with another sequence than the lookup's (line DBID hr2w2 review,
    /// F2: without an order, a handle that another sequence of the batch registers is unknown in
    /// the recorded scope, where the walk knows the answer). Not where NCBI's XML stream cut a
    /// report of the batch before its hits: the walk makes that report's loads, which NCBI does
    /// not, so its order is not NCBI's there. The walk's `m_Ids` is dropped here.
    pub(crate) fn note_loaded(
        &mut self,
        (database, batch): (&BlastxDatabase, usize),
        batches: &[BatchResults],
        gapped: bool,
        loads: shared::BatchLoads,
        cuts: shared::XmlCuts<'_>,
    ) {
        let walk = self.walk.take();
        let this = &*self;
        if database.parsed_seqids() {
            // Every report of the batch is one that NCBI writes (`report_spans`).
            let reports: usize = batches.iter().map(|batch| batch.queries.len()).sum();
            let uncut = batches.iter().all(|batch| {
                let first = batch.query_ordinal;
                loads
                    .report_spans(cuts, first..first + batch.queries.len())
                    .map(|span| span.len())
                    .sum::<usize>()
                    == batch.queries.len()
            });
            let held = if uncut {
                this.loads.held_loads(0..reports)
            } else {
                Vec::new()
            };
            let order = walk.filter(|_| uncut);
            database.taxdb.note_loaded_with(
                crate::report::db_subject::FormatAnswers::FIRST,
                batch,
                || {
                    loaded_lists(batches, gapped, loads, cuts)
                        // Not a subject that no report loads (`HitLoads::loaded`: one whose `Hit`
                        // throws, or that is shown only after it), nor one that the batch's scope
                        // finds as a query (`HitLoads::found_in`; past the lists that the reports
                        // read, `BatchFinds::unread`), of which NCBI loads nothing. Where the
                        // call's formats read in different scopes, one of them loads each
                        // (`HitLoads::unordered`).
                        .filter(move |list| {
                            this.loads.scopes_apart()
                                || this.loads.loaded(list.oid)
                                    && !this.loads.found_in(0..reports, list.oid)
                                    && !this.finds.unread.contains(&this.ordinals[list.oid])
                        })
                        .map(|list| {
                            shared::PrefetchSubject::unflipped(
                                this.ordinals[list.oid],
                                this.parsed_subject(list.oid),
                            )
                        })
                },
                (&held, order),
            );
        }
    }

    /// The sequences that the prefetch of the query batch whose hit lists are `batches` reads: of
    /// the lists that the reports show (`report::reported`).
    fn prefetch_subjects<'s>(
        &'s self,
        batches: &'s [BatchResults],
        gapped: bool,
    ) -> impl Iterator<Item = shared::PrefetchSubject<'s>> + 's {
        batches
            .iter()
            .flat_map(|batch| batch.queries.iter().flatten())
            .filter(move |list| super::report::reported(list, gapped))
            .map(|list| {
                shared::PrefetchSubject::unflipped(
                    self.ordinals[list.oid],
                    self.parsed_subject(list.oid),
                )
            })
    }

    /// NCBI's messages about the taxonomy database where the reports of the query batch whose hit
    /// lists are `batches` load one by one (`shared::BatchPrefetch::loads_one_by_one`: its
    /// prefetch is off, `shared::prefetch_off`, or failed, after its posts: the reports read the
    /// subjects that they reach, `HitLoads::reached`):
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
    /// the order that it reads them (`pairwise_read_order`, `PairwiseReads::subjects`). `cut`,
    /// `every_list`: the lists that the format reads (`BatchResults::read_lists`).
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
        (cut, every_list, joins_copies, ends_on_throw): (usize, bool, bool, bool),
    ) -> Result<()> {
        if rows == SubjectFetch::Never && shared::prefetch_always_off(format) {
            return Ok(());
        }
        for batch in batches {
            for index in 0..batch.queries.len() {
                let lists = batch.read_lists(index, cut, every_list);
                let ranks: Vec<usize> = match pairwise {
                    Some(reading) => pairwise_read_order(
                        lists,
                        batch.prepared.original_lengths[index],
                        gapped,
                        |rank| self.parsed.get(rank as usize).and_then(Option::as_deref),
                        reading,
                    )?
                    .subjects()
                    .into_iter()
                    .filter(|&rank| self.loads.reached(rank))
                    .collect(),
                    None => shared::one_by_one_query_reads(
                        lists
                            .iter()
                            .filter(|list| super::report::reads_list(list, gapped, rows))
                            .map(|list| list.oid),
                        |rank| self.parsed_subject(rank),
                        self.loads.merged(),
                        joins_copies,
                        ends_on_throw,
                    ),
                };
                let subjects = ranks
                    .into_iter()
                    .map(|rank| (rank as u32, self.ordinals[rank], self.parsed_subject(rank)));
                let ordinal = batch.query_ordinal + index;
                let reads = shared::subject_read_texts(
                    &database.db,
                    &database.taxdb,
                    subjects,
                    // One that the batch's scope finds as a query writes no text and looks no
                    // taxid up.
                    (row_lookups, &|rank| {
                        self.loads.found_in(ordinal..ordinal + 1, rank as usize)
                    }),
                    database.program,
                )?;
                if reads.is_empty() {
                    continue;
                }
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
            // A subject that no report loads (`HitLoads::loaded`: one whose load throws, whose
            // rows keep the names of the rows before, and one that no report reaches): NCBI reads
            // none of its definition lines and looks none of its taxids up.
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
    /// `-db_hard_mask` (`read_db_masks`), by (query, rank), inclusive, by NCBI's Seq-id
    /// (`db_mask_search::shown_db_subject_masks`); `None` for a search without them.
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
                db_mask::subject_id_keys(
                    self.parsed_subject(rank as usize),
                    self.oid(rank as usize),
                )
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
        self.taxids.get(rank).copied().unwrap_or(0)
    }

    /// What the taxonomy database says of that taxid (`HitTaxonomy::Unnamed` when nothing).
    pub(crate) fn taxonomy(&self, rank: usize) -> HitTaxonomy {
        self.taxonomy.get(rank).cloned().unwrap_or_default()
    }

    /// What the taxonomy database says of the taxid of each definition line of the sequence of
    /// rank `rank` with parsed Seq-ids (empty where nothing was asked).
    pub(crate) fn parsed_taxonomy(&self, rank: usize) -> &[HitTaxonomy] {
        self.parsed_taxonomy.get(rank).map_or(&[], Vec::as_slice)
    }

    /// NCBI's messages about the taxonomy database that come before the `Hit`s' own, for the
    /// batch.
    pub(crate) fn taxdb_notes(&self) -> &shared::TaxdbNotes {
        &self.taxdb_notes
    }

    /// The XML2 and JSON formats: the taxid of each reported sequence that the reports load
    /// (`for_batch`), and what the taxonomy database says about it
    /// (`shared::read_reported_taxonomy`; a sequence with parsed Seq-ids has the taxid of each
    /// definition line), read after the batch's prefetch or its reports' reads one by one
    /// (`native::reported_batch`), whose loads write their texts, so that the texts of opening the
    /// database that a `Hit`'s lookup makes are the `Hit`'s (`TaxdbNotes`). A taxonomy database
    /// LOSAT cannot read as NCBI does is LOSAT's refusal of the XML2 document (a run that holds its
    /// output drops it). Nothing for another format.
    pub(crate) fn read_taxonomy(&mut self, database: &BlastxDatabase) -> Result<()> {
        let Some(ranks) = self.xml_ranks.take() else {
            return Ok(());
        };
        (
            self.taxids,
            self.taxonomy,
            self.parsed_taxonomy,
            self.taxdb_notes,
        ) = shared::read_reported_taxonomy(
            &database.db,
            &database.taxdb,
            &self.ordinals,
            &ranks,
            &self.parsed,
            (database.program, true),
        )
        .map_err(super::blast_xml::XmlRefusal::of_taxonomy)?;
        Ok(())
    }

    /// Whether a report of the batch reads the subject of rank `rank`: one that the formatter's
    /// cut keeps (`past_cut`) and that the reports load (`HitLoads::loaded`).
    fn read_by_reports(&self, rank: usize) -> bool {
        self.loads.loaded(rank) && !self.past_cut.contains(&rank)
    }

    /// What the batch's reports do at the `Hit` of each subject, by rank (`for_batch`).
    pub(crate) fn loads(&self) -> &HitLoads {
        &self.loads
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

    /// The batch `queries`, whose prefetch leaves out the sequences that its scope finds as a
    /// query (`BatchFinds::left_out_of`).
    pub(crate) fn finding<'a>(
        &'a self,
        queries: shared::PrefetchQueries<'a>,
    ) -> shared::PrefetchQueries<'a> {
        self.finds.left_out_of(queries)
    }

    /// Whether NCBI's scope finds a query for some reported sequence (`seen_of`).
    pub(crate) fn finds_queries(&self) -> bool {
        !self.finds.seen.is_empty()
    }

    /// The query Bioseq that NCBI's scope finds for the sequence of rank `rank` in the report of
    /// the reader batch's query `ordinal` (`report::pairwise::ReportedFinds::of`).
    pub(crate) fn seen_of(
        &self,
        ordinal: usize,
        rank: usize,
    ) -> Option<&crate::report::shown_bioseq::FoundBioseq> {
        if self.finds.seen.is_empty() {
            return None;
        }
        self.reported_finds().of(ordinal, rank)
    }

    /// The finds of the reader batch's queries, numbered as the call's
    /// (`FoundShown::numbered_from`), of the reported sequences by rank: the one owner of what
    /// the reports write for a sequence that the scope finds or describes as a query
    /// (`report::pairwise::ReportedFinds`, line RG item X7-3).
    pub(crate) fn reported_finds(&self) -> crate::report::pairwise::ReportedFinds<'_> {
        crate::report::pairwise::ReportedFinds::new(
            self.finds.seen.numbered_from(self.finds.first),
            Some(&self.ordinals),
            &self.parsed,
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
    pub(crate) fn stored_titles(&self) -> &[Arc<[u8]>] {
        &self.titles
    }

    /// The sources from which NCBI makes the empty stored titles, by rank (empty when none has
    /// one; `report::pairwise::stored_source`).
    pub(crate) fn sources(&self) -> &[crate::report::defline::SourceTaxname] {
        &self.sources
    }

    /// The description-table labels by rank: the title as NCBI's defline generator makes it
    /// for the description table (as BLASTP's, BLASTN's and TBLASTN's `-db` reports), or the
    /// Seq-align id and `Unknown` of one whose load throws there (`HitLoads::describes_thrown`).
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
                    self.loads.describes_thrown(rank),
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
/// read them). The one walk of the run's record (`ReportedSubjects::note_loaded`) and of
/// RPSTBLASTN's scope reads (`shared::rps_scope_reads`).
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
