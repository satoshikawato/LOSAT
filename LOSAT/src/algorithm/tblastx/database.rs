//! The database path of TBLASTX (`-db NAME`): the search of an NCBI BLAST nucleotide
//! database, as NCBI BLAST+ 2.17.0 `tblastx -db NAME -num_threads 1` searches it
//! (PD-LOSAT-DATABASE-SEARCH, stage DB-5).
//!
//! What differs from the search of a FASTA subject set (`-subject`):
//!
//! - the subjects are the database's sequences, checked once as a copy of them would be read
//!   (`TblastxDatabase::x_stream`) and read where each query batch searches them, in blocks of
//!   the sequence file shared by the threads, a long sequence alone
//!   (`subjects::Subjects::Stream`, `common::x_db_stream`): the preliminary stage translates the
//!   stored 2-bit data (makeblastdb's bases for the ambiguous ones, NCBI's preliminary input) and
//!   the ungapped re-evaluation reads the stored ambiguity codes, as the packed store of the
//!   sequence (`PackedNucleotide::from_stored`) gives them; the search's subject index is the
//!   ordinal id. A read that fails during the search fails its query batch with the error that
//!   the check gives for it;
//! - the set-level numbers come from the index files (`TblastxDatabase::numbers`): the
//!   number of sequences and the total length (an `Int8`); TBLASTX has no Gumbel block, so
//!   the shortest length a database answers does not enter;
//! - the definition lines of the reported sequences are read after each query batch's search
//!   (`read_titles`), and so are the sequences when a report reads their letters
//!   (`read_reported`); the reports show the database (`TblastxDatabase::name`,
//!   `pairwise_database`) and the stored titles of the reported sequences only
//!   (`reported_subjects`), or the definition lines of those with parsed Seq-ids
//!   (`report::db_subject`, line DBID ID2b).
//!
//! The search, the hit order and the report writers are those of the `-subject` path; the
//! opening of the database, the reader's errors and the rules for the stored titles are
//! shared with BLASTP, BLASTN, TBLASTN and BLASTX (`algorithm::common::database`).

use std::collections::BTreeMap;
use std::sync::Arc;

use anyhow::{Context, Result};

use crate::algorithm::common::database::{
    self as shared, titled_parsed, ParsedShown, ReportedHeader,
};
use crate::algorithm::common::held_database::{HeldDatabase, SearchDatabase};
use crate::algorithm::common::x_db_stream::XDbStream;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::db_subject::{HitLoads, ParsedSubject};
use crate::report::pairwise::PairwiseDatabase;
use crate::report::tabular::SubjectFetch;
use crate::seqdb::{SeqDb, SeqType};
use crate::sequence::packed_subject::PackedNucleotide;

use super::blast_engine::TblastxHsp;
use super::subjects::SubjectSetNumbers;

/// The TBLASTX database of a call (line LIB-SESSION `Held`, `api::held::HeldDatabases`): opened
/// by the call's first search and read by each later one (`TblastxDatabase::open_held`), and the
/// total length that the mixer of BLASTN's application running a TBLASTX strategy reads for its
/// first batch size (`blast_engine::library_batch_sizes`), read once per call.
pub(crate) type HeldTblastx = HeldDatabase<TblastxDatabase>;

/// The database of a `-db` search: the opened database and its name as NCBI keeps it
/// (`TblastxArgs::database_name`: the `-db` value without white space at its ends).
pub(crate) struct TblastxDatabase {
    pub(crate) db: SeqDb,
    name: Vec<u8>,
    /// The reads where NCBI makes its formatter (`shared::FormatterReads`, `read_at_formatter`):
    /// whether the first header of some volume holds parsed Seq-ids, and the numbers the
    /// statistics read (`SeqDb::statistics`: a total that is not positive reads the length of
    /// OID 0 there, line RG T8n).
    formatter_reads: shared::FormatterReads,
    /// The taxonomy database of the run and the taxids its volumes have looked up (XML2 and
    /// JSON, and the batches' prefetch of outfmt 0, 5, 6 and 7), kept across the query batches
    /// of the run.
    taxdb: shared::TaxdbRun,
    /// The name in LOSAT's refusals: the running application's (`Program::name`), TBLASTX's or
    /// that of the application that runs a TBLASTX strategy (`TblastxArgs::app`).
    pub(crate) program: &'static str,
}

impl SearchDatabase for TblastxDatabase {
    const SEQTYPE: SeqType = SeqType::Nucleotide;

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

    /// `program` is the opening's; no field of its own is made again. What a search reads of the
    /// sequences (`x_stream`: its checks, blocks and masks) is the search's own stream, dropped
    /// with it.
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

impl TblastxDatabase {
    /// The OIDs of the database's ordinal ids, which name the reported sequences without
    /// parsed Seq-ids (`gnl|BL_ORD_ID|n`).
    pub(crate) fn oid_map(&self) -> crate::seqdb::OidMap<'_> {
        self.db.oid_map()
    }

    /// Whether a load of a sequence with a positive taxid can write a text or throw in this run
    /// (`shared::TaxdbRun::loads_write_texts`).
    pub(crate) fn loads_write_texts(&self) -> bool {
        self.taxdb.loads_write_texts(&self.db)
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
    /// Sets whether the search's scan of the database stops at the first sequence of negative
    /// length (NCBI's multithreaded DB-split scan, `SeqDb::set_mt_stop_at_negative`).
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

    /// Opens the nucleotide database `name` as NCBI's `CSearchDatabase` opens it
    /// (`common::database::open_database`). The total length is NCBI's `Int8`, which the engine
    /// holds as such (`SubjectSetNumbers::total`) on every target. The formatter's opening of each
    /// name and its reads are made too (`open_at_formatter`, `read_at_formatter`), as a search
    /// makes them before it searches.
    #[cfg(test)]
    pub(crate) fn open(name: impl AsRef<[u8]>, settings: &ApplicationSettings) -> Result<Self> {
        let database = Self::open_restricted(
            name.as_ref(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            crate::blastinput::app::Program::Tblastx,
            None,
        )?;
        database.open_at_formatter(None, "tblastx", None, None, &mut std::io::sink())?;
        database.read_at_formatter()?;
        Ok(database)
    }

    /// `open` with the database restricted to the taxid or seqid list `list` of the command
    /// line, and with the id of the database mask `mask` checked (`-db_soft_mask`,
    /// `-db_hard_mask`; series NP, M4b PR 2) (`shared::restrict_database`, whose warnings go to
    /// `diagnostics`), for the running application `app` (`TblastxArgs::app`: NCBI's lower-case
    /// name is the prefix of the run's posts and the upper-case one LOSAT's refusals', neither
    /// TBLASTX's where the run is another program's strategy). `opened` is the database's opening
    /// before the search (`shared::open_for_total`: BLASTN's application running a TBLASTX
    /// strategy, whose mixer reads the database's total for its first size), which it takes in
    /// place of its own, its error too: one opening per search (`shared::open_database_or`). No
    /// header is read: the search reads the first headers where NCBI makes its formatter
    /// (`read_at_formatter`).
    pub(crate) fn open_restricted(
        name: &[u8],
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
        app: crate::blastinput::app::Program,
        opened: Option<shared::OpenedDatabase>,
    ) -> Result<Self> {
        let mut db = shared::open_database_or(opened, name, Self::SEQTYPE, settings, app.name())?;
        shared::restrict_database(
            &mut db,
            name,
            list,
            mask,
            crate::seqdb::SearchProfiles::None,
            diagnostics,
            app.name(),
            app.ncbi_name(),
        )?;
        // TBLASTX has no Gumbel block: the setup of a batch with a valid context divides by the
        // statistics' number of sequences, a count of 0 LOSAT's refusal there
        // (`context_cutoffs`, `shared::check_setup_count`); the statistics are read at the
        // formatter (`read_at_formatter`).
        Ok(Self {
            db,
            name: name.to_vec(),
            formatter_reads: shared::FormatterReads::of(settings),
            taxdb: shared::TaxdbRun::running(app.ncbi_name()),
            program: app.name(),
        })
    }

    /// The database of the search in `held` (line LIB-SESSION `Held`, [`HeldDatabase::open`]): the
    /// one opened by an earlier search of the call, as a fresh opening, else `open_restricted`
    /// (of the opening made before the search, for the mixer's size or a check, where there is
    /// one), kept in `held` for the later searches. `stream` and `archive` take the opening's
    /// writes; `first_query_ordinal` is the run's place of the search's first query.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn open_held(
        held: &mut HeldTblastx,
        name: &[u8],
        first_query_ordinal: usize,
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        stream: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        app: crate::blastinput::app::Program,
    ) -> Result<Self> {
        held.open(
            name,
            first_query_ordinal,
            stream,
            archive,
            |diagnostics, opened| {
                Self::open_restricted(name, settings, list, mask, diagnostics, app, opened)
            },
        )
    }

    /// The reads of the database where NCBI makes its formatter (`shared::FormatterReads::read`:
    /// the check of its Seq-ids; a database with parsed Seq-ids is read, line DBID ID2b): once,
    /// right after the search's check of the XInclude formats (`run_impl::check_report_formats`).
    pub(crate) fn read_at_formatter(&self) -> Result<()> {
        self.formatter_reads.read(&self.db, self.program)
    }

    /// The `-db` value (outfmt 7's `# Database:` line).
    pub(crate) fn name(&self) -> &[u8] {
        &self.name
    }

    /// Whether `taxdb.bti` is on the search path, asked once for the run
    /// (`shared::TaxdbRun::found`): the batches' prefetch reads the taxonomy database only then
    /// (`prefetch_messages`).
    pub(crate) fn taxdb_found(&self) -> bool {
        self.taxdb.found(&self.db)
    }

    /// NCBI's posts of the titles that a batch's Seq-aligns of the subjects `aligned` read and of
    /// its loads (what the run's reports read, and the batch's distinct subjects,
    /// `shared::BatchSubjects`, whose records are in `titles`), apart: a batch whose prefetch
    /// stops writes the Seq-aligns' alone; `scope`: the batch's queries, which NCBI's scope finds
    /// before it loads a subject with their id (`shared::batch_title_parts`, asked before the batch's
    /// prefetch: the run's record as it is, `shared::PrefetchLookups::now`).
    pub(crate) fn batch_title_parts(
        &self,
        aligned: impl IntoIterator<Item = u32> + Clone,
        utf8_posted: bool,
        (title_reads, subjects, titles): (shared::TitleReads, &[u32], &DatabaseTitles),
        scope: &shared::LoadScope<'_>,
    ) -> Result<shared::TitlePosts> {
        shared::batch_title_parts(
            &self.db,
            aligned,
            utf8_posted,
            Some(shared::PrefetchLookups::now(&self.taxdb)),
            (
                title_reads,
                subjects,
                shared::ParsedOf {
                    named: scope.named,
                    of: &|ordinal| scope.load_of(titled_parsed(titles, ordinal as usize)),
                },
            ),
            self.program,
        )
    }

    /// The names of the taxonomy database that the rows of `spec` look up for the subjects
    /// `taxonomy` (`shared::tabular_names`).
    pub(crate) fn tabular_names(
        &self,
        spec: &crate::report::tabular::TabularSpec,
        taxonomy: &[crate::report::tabular::TabularTaxonomy],
    ) -> Result<Option<crate::report::tabular::TabularNames>> {
        shared::tabular_names(&self.db, &self.taxdb, spec, taxonomy, self.program)
    }

    /// Whether the database has parsed Seq-ids, whose subjects NCBI's prefetch can fail at
    /// (`batch_prefetch`), as read at the formatter (`read_at_formatter`).
    pub(crate) fn parsed_seqids(&self) -> bool {
        self.formatter_reads.parsed_seqids()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:164-168,183-187
    /// The numbers of the database that the statistics read (`SeqDb::statistics`: the setup's
    /// total and NCBI's `Int4` count, `BlastSeqSrcGetTotLen` for the linking, the average subject
    /// length), with `-dbsize`.
    pub(crate) fn numbers(&self, dbsize: Option<i64>) -> SubjectSetNumbers {
        let statistics = self.statistics();
        SubjectSetNumbers {
            total: statistics.setup_total,
            count: i64::from(statistics.setup_count),
            // NCBI's `Int8` of `GetTotalLength`: negative for a `LENGTH` of 2^63 or more, which
            // takes the subject's own branch of the link cutoffs (blast_engine.c:1451-1456).
            link_total: statistics.engine_db_length,
            average: Some(statistics.average),
            dbsize,
            searchsp: None,
            statistics: Some(statistics),
            program: self.program,
        }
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

    /// Whether the first query batch with a valid context fails with NCBI's `Database memory map
    /// file error` (`SeqDb::first_oid_read_fails`: no OID, and statistics that read OID 0).
    pub(crate) fn first_oid_read_fails(&self) -> bool {
        self.db.first_oid_read_fails()
    }

    /// The `Database:` lines of the pairwise report.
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

    /// LOSAT's refusals of the search masked with `mask` (`ResolvedMask::check_losat_limits`)
    /// for word size `word` and two-hit window `window` (0 for one-hit; TBLASTX's translation has
    /// no residue 0).
    pub(crate) fn check_mask_limits(
        &self,
        mask: &crate::blastinput::db_mask::ResolvedMask,
        word: i32,
        window: i32,
    ) -> Result<()> {
        mask.check_losat_limits(
            &self.db,
            self.program,
            crate::blastinput::db_mask::HardScan::Translated {
                word,
                window,
                zero_words: false,
            },
        )
    }

    /// The Blast-def-line taxid of each reported sequence by rank (`reported`: the ordinal id of
    /// each rank and the sequences with parsed Seq-ids; every rank is reported, a rank is made
    /// from a hit) and what the taxonomy database says about it, for the XML2 and JSON formats
    /// (`common::database::read_reported_taxonomy`: the taxid, `sciname`, and the taxonomy
    /// database's refusals before any byte). Only the ranks that the reports load are read
    /// (`ReportedSubjects::loads`: not the subject of a `Hit` that throws, nor those after it in a
    /// query's report, which NCBI never loads; review 1 of DBID pfoff-1, H1). The texts of the
    /// loads are the batches' prefetches' or reads', modelled before this call.
    pub(crate) fn read_taxids(&self, reported: &ReportedSubjects) -> Result<XmlTaxa> {
        let ranks: std::collections::BTreeSet<usize> = (0..reported.ordinals.len())
            .filter(|rank| reported.loads.loaded(*rank))
            .collect();
        let (taxids, taxonomy, parsed_taxonomy, notes) = shared::read_reported_taxonomy(
            &self.db,
            &self.taxdb,
            &reported.ordinals,
            &ranks,
            &reported.parsed,
            (self.program, true),
        )?;
        Ok(XmlTaxa {
            taxids,
            taxonomy,
            parsed_taxonomy,
            notes,
        })
    }

    /// NCBI's posts of each read of a reported sequence's definition line by a formatter
    /// (`shared::title_decodes`), by rank (the key of TBLASTX's report writers), of the ranks of
    /// `reported`.
    pub(crate) fn title_decodes(
        &self,
        reported: &ReportedSubjects,
    ) -> crate::report::query_warnings::TitleDecodes {
        shared::title_decodes(&self.db, &reported.ordinals, self.program)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-851
    /// The taxonomy of the tabular fields (`staxid`, `staxids`) of every reported sequence that a
    /// report loads (`ReportedSubjects::loads`), by rank (every rank is made from a hit,
    /// `reported_subjects`; `algorithm::common::tabular::tabular_taxonomy`). A header that does
    /// not decode is refused before the report.
    pub(crate) fn tabular_taxonomy(
        &self,
        reported: &ReportedSubjects,
    ) -> Result<Vec<crate::report::tabular::TabularTaxonomy>> {
        crate::algorithm::common::tabular::tabular_taxonomy(
            &self.db,
            &reported.ordinals,
            &reported.parsed,
            0..reported.ordinals.len(),
            &reported.loads,
            self.program,
        )
    }

    /// The database's stream (`common::x_db_stream::XDbStream`): the database checked as a copy
    /// of its sequences would be read, with the same errors, and its sequences read where each
    /// query batch searches them (`subjects::Subjects::Stream`) and reports them
    /// (`read_reported`).
    pub(crate) fn x_stream(
        &self,
        threads: usize,
        mask: Option<&crate::blastinput::db_mask::ResolvedMask>,
    ) -> Result<XDbStream<'_>> {
        Ok(XDbStream::new(&self.db, threads, self.program)?
            .with_mask(crate::algorithm::common::db_mask_search::SearchMask::of(
                mask,
            ))
            .with_hard_starts(mask.and_then(|m| m.translated_starts().cloned())))
    }
}

/// What the XML2 and JSON formats show of a database sequence beyond its title: its
/// Blast-def-line taxid and the taxonomy database's answer, by rank (empty for outfmt 5 and
/// for `-subject`: every taxid is then 0), and NCBI's messages about the taxonomy database,
/// which are written at the first `Hit` that needs them.
#[derive(Default)]
pub(crate) struct XmlTaxa {
    pub(crate) taxids: Vec<i32>,
    pub(crate) taxonomy: Vec<crate::report::blast_xml::HitTaxonomy>,
    /// What the taxonomy database says about the taxid of each definition line of a sequence
    /// with parsed Seq-ids, by rank (empty as `taxonomy`).
    pub(crate) parsed_taxonomy: Vec<Vec<crate::report::blast_xml::HitTaxonomy>>,
    pub(crate) notes: shared::TaxdbNotes,
}

/// The headers of the database sequences that the reported hits of the query batches searched
/// so far name, by ordinal id (`read_titles`): the stored title, or the definition lines of a
/// sequence with parsed Seq-ids.
pub(crate) type DatabaseTitles = BTreeMap<u32, ReportedHeader>;

/// The final HSPs `ordered` of a query batch (report order) without those of the sequences that
/// NCBI makes no Seq-align of (`shared::SeqAligned`): after the cut of each query's hit list to
/// the hit list size, before `read_titles`.
pub(crate) fn drop_unaligned(
    database: &TblastxDatabase,
    ordered: &mut Vec<TblastxHsp>,
) -> Option<crate::seqdb::SeqLocation> {
    // tblastx fetches every subject with HSPs with `check_oid_exclusion` (the ungapped
    // re-evaluation of a nucleotide subject: `run_impl::search_query_batch`).
    let mut aligned = shared::SeqAligned::of(&database.db, true)?;
    let ordinal = |hsp: &TblastxHsp| Some(hsp.hit.s_idx);
    aligned.read_in_file_order([ordered.as_slice()], ordinal);
    aligned.retain(ordered, ordinal);
    aligned.first_utf8()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
/// Reads the definition lines of the sequences that the reported hits `ordered` of a query
/// batch name (in report order: query by query, in hit-list order; the subject index is the
/// ordinal id, the query index counts from the batch's first query `first_query`) into
/// `titles` (`common::database::read_header`). A reader error of NCBI's own is a
/// `ErrorAfterBatchReports` (it fails the batch); LOSAT's refusals are errors of their own. The first
/// read of a record with a UTF8String where a VisibleString is expected is returned
/// (`shared::HeaderReader::first_utf8`): NCBI posts its warning there. The batch's `subjects` are
/// listed, each once (`shared::BatchSubjects`, for its prefetch).
pub(crate) fn read_titles(
    database: &TblastxDatabase,
    ordered: &[TblastxHsp],
    first_query: usize,
    earlier: shared::EarlierUtf8,
    (titles, subjects): (&mut DatabaseTitles, &mut shared::BatchSubjects),
) -> Result<Option<shared::Utf8Read>> {
    let headers = shared::HeaderReader::new(&database.db, database.taxdb.unrecorded_calls());
    headers.note_earlier(earlier);
    // A subject's HSPs follow each other: one look-up per run of them (`unlisted_read`).
    for hsp in ordered {
        let ordinal = hsp.hit.s_idx;
        // Every HSP of this ungapped search has a Seq-align (`has_seqalign`).
        if !subjects.unlisted_read(ordinal, || true) || titles.contains_key(&ordinal) {
            continue;
        }
        let title = shared::read_header(
            &headers,
            ordinal,
            first_query + hsp.hit.q_idx as usize,
            database.program,
        )?;
        titles.insert(ordinal, title);
    }
    Ok(headers.first_utf8())
}

/// The stores of the sequences that the reported hits of the query batches read so far name, by
/// ordinal id (`read_reported`).
pub(crate) type ReportedStores = BTreeMap<u32, ReportedStore>;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2650-2717
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:322-370
// NCBI counts an HSP's identities and positives (the Seq-align's `num_ident`, `num_positives`)
// in its ungapped re-evaluation, on the translation of the subject that the re-evaluation
// fetched: with `-db_hard_mask`, a copy with `B` over the masked bases. The reports show the
// stored letters.
/// The letters of a reported database sequence (`read_reported`): those the reports show and
/// those the search's re-evaluation read, on which the engine's counts are made again
/// (`report::engine_counts`, `report::stored_engine_identities`).
#[derive(Clone)]
pub(crate) struct ReportedStore {
    /// The stored letters as NCBI's data loader gives them (`XDbStream::read_shown`): the rows of
    /// the reports.
    pub(crate) shown: Arc<PackedNucleotide>,
    /// The letters of the re-evaluation (`XDbStream::read_stage`: with `-db_hard_mask`, `B` over
    /// the masked bases; otherwise the stream's store, which `shown` is too where NCBI's data
    /// loader gives the same letters): the engine's identities and positives.
    pub(crate) engine: Arc<PackedNucleotide>,
}

impl ReportedStore {
    /// The letters of sequence `ordinal` of `stream` (a fetch of its ambiguity data, which the
    /// re-evaluation of its HSPs read before: `XDbStream::fetched`), or, for a holder of another
    /// subject's record, of the subject's parts that the reports read of it (`holder`,
    /// `shared::LoadedParts`: NCBI's data loader reads its slices up to the one that holds the
    /// last base read, `XDbStream::fetched_to`).
    fn read(
        stream: &XDbStream<'_>,
        ordinal: usize,
        holder: Option<shared::LoadedParts>,
    ) -> Result<Self> {
        let shown = stream.read_shown(ordinal)?;
        // Without a hard mask this is the store of `read_shown` again (the stream shares a store
        // while it is held).
        let engine = stream.read_stage(ordinal)?;
        match holder.map(|parts| parts.to(shown.len())) {
            None => stream.fetched(ordinal, stream.traceback_fetch())?,
            Some(0) => {}
            Some(to) => {
                let end = crate::seqdb::loader_end(shown.len(), to);
                stream.fetched_to(ordinal, end, stream.traceback_fetch())?;
            }
        }
        Ok(Self { shown, engine })
    }

    /// A holder's store (another sequence's, whose record NCBI writes for a subject: `self`) for
    /// the subject whose own store is `own`: the rows read the holder's letters, the engine's
    /// counts the subject's own (`own.engine`), as NCBI's re-evaluation of the subject's HSPs read
    /// the subject itself before any report looked its Seq-align id up (the Seq-align's
    /// `num_ident` and `num_positives`, `report::engine_counts`; the `nident` of a tabular row
    /// without the rows, `report::SubjectLetters::engine_identities`), whatever the call's formats.
    fn holding(self, own: &Self) -> Self {
        Self {
            shown: self.shown,
            engine: Arc::clone(&own.engine),
        }
    }

    /// Its letters that the rows read at the places of a subject of `length` bases
    /// (`PackedNucleotide::placed`): a holder's of another length, whose letters the rows read at
    /// the subject's places (`common::database::ShownHolders::check_length`); the engine's letters
    /// are the subject's own (`holding`).
    fn placed(self, length: usize) -> Self {
        Self {
            shown: Arc::new(self.shown.placed(length)),
            engine: self.engine,
        }
    }
}

/// Reads the sequences that the reported hits `ordered` of a query batch name into `stores`, once
/// each (`XDbStream::read_shared`: a long sequence that a search holds is not read again), for
/// the letters of the reports. A read that fails is an `XReadError` (it fails the batch).
pub(crate) fn read_reported(
    stream: &XDbStream<'_>,
    ordered: &[TblastxHsp],
    stores: &mut ReportedStores,
) -> Result<()> {
    // A subject's HSPs follow each other: one look-up per run of them.
    let mut previous = None;
    for hsp in ordered {
        let ordinal = hsp.hit.s_idx;
        if previous.replace(ordinal) == Some(ordinal) {
            continue;
        }
        if let std::collections::btree_map::Entry::Vacant(entry) = stores.entry(ordinal) {
            entry.insert(ReportedStore::read(stream, ordinal as usize, None)?);
        }
    }
    Ok(())
}

/// The lengths of the sequences that the reported hits of the query batches read so far name, by
/// ordinal id, when no report reads their letters (`read_reported_lengths`).
pub(crate) type ReportedLengths = BTreeMap<u32, u32>;

/// Reads the lengths of the sequences that the reported hits `ordered` of a query batch name into
/// `lengths`, once each (`XDbStream::read_length`: the index and the sequence's last byte, as
/// NCBI reads the length of a sequence it does not fetch), for the reports that read no letters
/// (`read_reported` reads the stores, which hold them, for the others). A read that fails is an
/// `XReadError` (it fails the batch).
pub(crate) fn read_reported_lengths(
    stream: &XDbStream<'_>,
    ordered: &[TblastxHsp],
    lengths: &mut ReportedLengths,
) -> Result<()> {
    // A subject's HSPs follow each other: one look-up per run of them.
    let mut previous = None;
    for hsp in ordered {
        let ordinal = hsp.hit.s_idx;
        if previous.replace(ordinal) == Some(ordinal) {
            continue;
        }
        if let std::collections::btree_map::Entry::Vacant(entry) = lengths.entry(ordinal) {
            let length = stream.read_length(ordinal as usize)?;
            entry.insert(u32::try_from(length).expect("a database sequence's length fits Int4"));
        }
    }
    Ok(())
}

/// NCBI's messages about the taxonomy database when the query batch whose reported hits are
/// `ordered` (subjects named by ordinal id, as `read_titles` reads them) prefetches the subjects
/// it reports (`shared::prefetch_messages`): the sequences the hits name, with the definition
/// lines of those with parsed Seq-ids from `titles` (`read_titles`). Empty, and nothing read,
/// without `taxdb.bti` on the search path. A taxonomy database that LOSAT cannot read as NCBI
/// does, and a header whose taxid does not decode, are refused.
pub(crate) fn prefetch_messages<'h>(
    database: &TblastxDatabase,
    ordered: impl IntoIterator<Item = &'h TblastxHsp>,
    titles: &DatabaseTitles,
) -> Result<Vec<u8>> {
    let subjects = ordered.into_iter().map(|hsp| {
        let ordinal = hsp.hit.s_idx;
        let parsed = match titles.get(&ordinal) {
            Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
            _ => None,
        };
        (ordinal, parsed)
    });
    shared::prefetch_messages(&database.db, &database.taxdb, subjects, database.program)
}

/// [`prefetch_messages`] by subject (`shared::subject_read_texts`): the text of the first read
/// of each subject that writes one, with its ordinal id, where a query's report reads its
/// subjects one by one, the subjects `ordinals` in the order of its reads ([`read_ordinals`]),
/// those that the scope of its batch finds as a query (`loads`, its `HitLoads::found`) without a
/// text.
pub(crate) fn subject_read_texts(
    database: &TblastxDatabase,
    (ordinals, loads): (Vec<u32>, &HitLoads),
    titles: &DatabaseTitles,
    rows: shared::RowLookups,
) -> Result<crate::report::query_warnings::QueryReads> {
    let parsed = |ordinal: u32| match titles.get(&ordinal) {
        Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
        _ => None,
    };
    let subjects = ordinals
        .into_iter()
        .map(|ordinal| (ordinal, ordinal, parsed(ordinal)));
    shared::subject_read_texts(
        &database.db,
        &database.taxdb,
        subjects,
        (rows, &|ordinal| loads.found(0, ordinal as usize)),
        database.program,
    )
}

/// The open of the taxonomy database by the rows `rows` of the hits `hits` (by ordinal id) after
/// their batch's prefetch (`shared::RowLookups::open_after_prefetch`).
pub(crate) fn open_for_rows<'h>(
    database: &TblastxDatabase,
    rows: shared::RowLookups,
    hits: impl IntoIterator<Item = &'h TblastxHsp>,
    titles: &DatabaseTitles,
) -> Result<()> {
    let subjects = hits.into_iter().map(|hsp| {
        let ordinal = hsp.hit.s_idx;
        let parsed = match titles.get(&ordinal) {
            Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
            _ => None,
        };
        (ordinal, parsed)
    });
    rows.open_after_prefetch(&database.db, &database.taxdb, subjects, database.program)
}

/// The ordinal ids of the subjects that one query's report reads one by one, in the order of its
/// reads: those of its rows that read them, `shown` (those that a report reaches, in report
/// order), or for the pairwise report (`pairwise`: how it reads them) those that it shows of the
/// query's hits `ordered` in the order that it reads them (`pairwise_read_order`,
/// `PairwiseReads::subjects`), but those that no report reaches (`HitLoads::reached`: a load that
/// throws has read the candidates' headers, `common::database::load_read_texts`).
pub(crate) fn read_ordinals(
    shown: &[&TblastxHsp],
    ordered: &[TblastxHsp],
    titles: &DatabaseTitles,
    pairwise: Option<crate::report::pairwise::PairwiseReading>,
    loads: &HitLoads,
    joins_copies: bool,
) -> Vec<u32> {
    match pairwise {
        Some(reading) => {
            pairwise_read_order(ordered, |ordinal| titled_parsed(titles, ordinal), reading)
                .subjects()
                .into_iter()
                .filter(|&ordinal| loads.reached(ordinal))
                .map(|ordinal| ordinal as u32)
                .collect()
        }
        None => shared::one_by_one_query_reads(
            shown.iter().map(|hsp| hsp.hit.s_idx as usize),
            |ordinal| titled_parsed(titles, ordinal),
            loads.merged(),
            joins_copies,
            false,
        )
        .into_iter()
        .map(|ordinal| ordinal as u32)
        .collect(),
    }
}

/// What one query's pairwise report (outfmt 0 to 4) of the hits `ordered` (in report order, by
/// ordinal id, or by rank after `reported_subjects` renames them) reads (`QueryGroup::read_order`
/// of the rows' hits as the writer reads them, `reading`; a subject with parsed Seq-ids, `parsed`
/// of its key, joins the hit before as NCBI joins it before the sort and in the reread after
/// it, `db_subject::read_joins`; the rows' hits are `report::PairwiseRows::hit`: the HSP's hit,
/// whose `num_ident` is the engine's that the rows' Seq-align identities copy,
/// `report::seqalign_identities`; the rows' shift to the records of a ranged query moves every HSP
/// of the query alike, which no sort reads, and the rows name the subjects by rank, in the order of
/// the ordinal ids), for `read_ordinals` and `hit_loads`, and of a `-subject` record by its index
/// (`blast_engine::run_impl::write_tblastx_outputs`'s reads of the records).
pub(crate) fn pairwise_read_order<'h, 'p>(
    ordered: impl IntoIterator<Item = &'h TblastxHsp>,
    parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
    reading: crate::report::pairwise::PairwiseReading,
) -> crate::report::db_subject::PairwiseReads {
    let parsed = |key: u32| parsed(key as usize);
    crate::report::x_pairwise_par::QueryGroup::read_order(
        ordered.into_iter().map(|hsp| (hsp.hit.s_idx, hsp)),
        |hsp| pairwise_scores(hsp),
        crate::report::db_subject::read_joins(&parsed),
        crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
        reading,
        true,
        None,
    )
}

/// The values of the row of the HSP `hsp` that a pairwise report sorts by (`pairwise_read_order`).
fn pairwise_scores(hsp: &TblastxHsp) -> crate::report::hit_sort::HspScores {
    crate::report::hit_sort::HspScores::of_hit(&hsp.hit, hsp.hit.num_ident as i64)
}

/// The subjects of one query's report of the hits `hits` for `HitLoads::of_call` where the run's
/// formats are pairwise (`pairwise`: how the report reads them, with `after` a pairwise one): the
/// report's reads (`pairwise_read_order`). `None` otherwise.
fn pairwise_keys(
    hits: &[TblastxHsp],
    titles: &DatabaseTitles,
    after: crate::report::db_subject::FormatThrow,
    pairwise: Option<crate::report::pairwise::PairwiseReading>,
) -> Option<crate::report::db_subject::ReportKeys> {
    let reading = pairwise.filter(|_| after.run().is_some_and(|run| run.after.is_pairwise()))?;
    Some(crate::report::db_subject::ReportKeys::Pairwise(
        pairwise_read_order(hits, |ordinal| titled_parsed(titles, ordinal), reading),
    ))
}

/// NCBI's prefetch of the query batch whose reported hits are `ordered` (in report order, by
/// ordinal id) on standard error (`shared::batch_prefetch`): the taxonomy texts of
/// [`prefetch_messages`], then the warning where the prefetch fails, at a subject whose lookup
/// fails or one without a Bioseq with a Seq-align whose first Std-seg has a minus query frame
/// and a plus subject frame (`CSeq_align::GetSeqStrand` reads the first segment): `ordered`
/// holds each query's HSPs of a subject in one run, in the order of the Std-segs (`seqalign`).
///
/// `before`: the batches of the run before it that the loop still holds (none where it wrote and
/// dropped them, `report_stream`, which records each batch instead: `note_loaded`), as NCBI's
/// data loader loaded them ([`LoadedBefore`]), read only where the batch stops; the outfmt 5
/// reports before the batch are the queries' (`shared::PrefetchQueries::after_xml_reports`).
/// What the prefetch gives for each Seq-align id is the run's one walk's (`run`,
/// `RunLoads::prefetched`).
pub(crate) fn batch_prefetch(
    (database, run): (&TblastxDatabase, &crate::report::db_subject::RunLoads),
    before: LoadedBefore<'_>,
    ordered: &[TblastxHsp],
    titles: &DatabaseTitles,
    queries: &shared::PrefetchQueries<'_>,
) -> Result<crate::report::diag_log::Posts> {
    let subjects: Vec<shared::PrefetchSubject<'_>> = prefetch_subjects(ordered, titles).collect();
    let loads = shared::walk_prefetch(&database.taxdb, run, &subjects, queries);
    shared::batch_prefetch(
        &database.db,
        &database.taxdb,
        loaded_subjects(before, (titles, queries.found())),
        loads,
        database.program,
        queries,
    )
}

/// LOSAT's refusal of the query batch whose reported hits are `ordered` where the prefetch of a
/// later format of the call's `formats` (`shared::FormatBatches::later_prefetch`: outfmt 6 after
/// 8), at the run's `PRE_FETCH_SEQS_LIMIT` `limit`, stops that format's run alone
/// (`shared::batch_stops`), not the first format's (`shared::later_stop_refusal`). The batch's
/// searched queries `span`, as that format's run finds them in the run's finds `seen`
/// (`shared::PrefetchFormat::own_scope`) and in the query records of its scope at the prefetch
/// (`scope`).
pub(crate) fn refuse_later_stop(
    database: &TblastxDatabase,
    (formats, limit): (&[crate::api::local_blast::FormatOutput<'_>], Option<i32>),
    ordered: &[TblastxHsp],
    titles: &DatabaseTitles,
    (scope, seen, span): (
        &dyn Fn(shared::PrefetchFormat) -> crate::seqid::relation::QueryIndex,
        crate::report::query_bioseq::FoundFrom<'_>,
        std::ops::Range<usize>,
    ),
) -> Result<()> {
    let prefetches = formats
        .iter()
        .map(|format| super::report::output_format(format.outfmt).prefetch_format());
    let Some(later) = shared::FormatBatches::later_prefetch(prefetches, limit) else {
        return Ok(());
    };
    let scope = || scope(later);
    if !later.runs_at(limit, seq_aligns_of(ordered))
        || !shared::batch_stops(
            &database.db,
            prefetch_subjects(ordered, titles),
            &shared::PrefetchQueries::new(span.start, None, &scope)
                .finding(later.own_scope(seen), span),
        )
    {
        return Ok(());
    }
    Err(shared::later_stop_refusal(
        prefetch_subjects(ordered, titles).map(|subject| (subject.ordinal, subject.parsed)),
        |ordinal| database.db.oid(ordinal),
        database.program,
    ))
}

/// The run's record of the sequences that NCBI's BLAST database data loader loaded for a query
/// batch whose reported hits are `ordered` (`shared::TaxdbRun::note_loaded_with`;
/// [`loaded_subjects`] of the batch alone, `format` and `rows`: the first format's, `limit`: the
/// run's `PRE_FETCH_SEQS_LIMIT`, `BatchReports::prefetch_limit`), for a later batch's stop and the
/// walks of the later batches' reports: where each batch's reports are a call of their own
/// ([`BatchBefore`]; the stream drops the batch's hits, so that `batch_prefetch`'s `before`
/// no longer holds them). Those calls never write outfmt 5 (`report_stream::Off::Format`), so no
/// report of the batch is cut (`shared::XmlCuts::NONE`); `queries` are the batch's queries as its
/// hits number them (`q_idx`, from 0 in the batch), `start` its first query in the call (the
/// record's name of the batch); `seen`: the query Bioseqs that the scopes find for the reported
/// subjects, in the numbering of the hits (a found subject was not loaded). `walked`: the walk of
/// the batch's loads ([`reported_subjects`]): its loads that NCBI's places answered with another
/// sequence than the lookup's (`HitLoads::held_loads`), which the record takes instead of the
/// subjects' own, and its `m_Ids` (`WalkIds`), which tells which of the batch's sequences
/// registered a handle last (review 2 of line DBID hr2b, M-2, finding A; line DBID ord-hold's
/// `WalkIds`).
fn note_loaded(
    database: &TblastxDatabase,
    ordered: &[TblastxHsp],
    (start, queries): (usize, std::ops::Range<usize>),
    (titles, seen): (&DatabaseTitles, crate::report::query_bioseq::FoundFrom<'_>),
    (format, limit, rows): (shared::PrefetchFormat, Option<i32>, SubjectFetch),
    (held, walk): (
        &[&crate::report::db_subject::HeldLoad],
        Option<crate::report::db_subject::WalkIds>,
    ),
) {
    if database.parsed_seqids() {
        let batch = [queries];
        database.taxdb.note_loaded_with(
            crate::report::db_subject::FormatAnswers::FIRST,
            start,
            || {
                loaded_subjects(
                    LoadedBefore {
                        hits: ordered,
                        spans: &batch,
                        format,
                        limit,
                        rows,
                        cuts: shared::XmlCuts::NONE,
                    },
                    (titles, seen),
                )
                .map(|(_, subject)| subject)
            },
            (held, walk),
        );
    }
}

/// The loads of NCBI's data loader before the reports of one call of the batch loop
/// ([`batch_loads_before`]), and where each batch's reports are a call of their own, the rows of
/// the first format, with the run's `PRE_FETCH_SEQS_LIMIT`, by which the call records its batch
/// for the next call and the later batches' stops after its walk (`note`, [`note_loaded`], made
/// by [`reported_subjects`]).
pub(crate) struct BatchBefore {
    loads: crate::report::db_subject::LoadsBefore,
    note: Option<(Option<i32>, SubjectFetch)>,
}

/// The loads of NCBI's data loader before the reports of one call of the batch loop, the call's
/// queries from `start` of the run: where each batch's reports are a call of their own
/// (`per_batch`: the report stream, or the held writes after the loop, `report_stream::Writes`),
/// the run's record of the batches before (`shared::TaxdbRun::loads_before` of the batch;
/// [`reported_subjects`] records this one after its walk, [`note_loaded`], for the next call and
/// the later batches' stops), as BLASTN's and BLASTX's reports of a batch start from it; the
/// run's first call, a database without parsed Seq-ids (which loads nothing that a later load
/// finds) and the one call of every batch start from the calls before
/// (`shared::TaxdbRun::calls_before`: the one call's walk holds the loads of all its batches).
/// `limit` and `rows`: the run's `PRE_FETCH_SEQS_LIMIT` (`BatchReports::prefetch_limit`) and the
/// first format's rows (for the record).
pub(crate) fn batch_loads_before(
    database: &TblastxDatabase,
    start: usize,
    (limit, rows): (Option<i32>, SubjectFetch),
    per_batch: bool,
) -> BatchBefore {
    if !per_batch {
        return BatchBefore {
            loads: database.taxdb.calls_before(),
            note: None,
        };
    }
    let loads = if start == 0 || !database.parsed_seqids() {
        database.taxdb.calls_before()
    } else {
        database
            .taxdb
            .loads_before(crate::report::db_subject::FormatAnswers::FIRST, Some(start))
    };
    BatchBefore {
        loads,
        note: Some((limit, rows)),
    }
}

/// The query batches of the run before a batch's prefetch that the loop holds
/// (`shared::LoadedBefore`, read by [`loaded_subjects`]): their reported hits in report order
/// (`hits`, by query of the run), the queries of each batch (`spans`), the run's
/// `PRE_FETCH_SEQS_LIMIT` (`limit`, `BatchReports::prefetch_limit`), which rows of the first
/// format read a subject where a batch's prefetch is off (`rows`), and the outfmt 5 reports cut
/// before their hits (`cuts`).
pub(crate) type LoadedBefore<'a> = shared::LoadedBefore<'a, TblastxHsp>;

/// The sequences that NCBI's BLAST database data loader loaded for reported hits `ordered` whose
/// loads are `loads` (`shared::batch_loads`, review 3 of line DBID loadord, H2): every subject
/// where its batch's prefetch ran (TBLASTX's prefetched set is its reported set,
/// `shared::BatchLoads::reported_rows`); where it is off, those that the rows of a report NCBI
/// writes read (`ordered` is then one query's hits, `shared::LoadedBefore::subjects`), which
/// LOSAT takes as all of them unless no row reads one (`SubjectFetch::Never`): rows that read a
/// subject for its identities only (`nident`) read those of HSPs with identities, which the
/// stores of the batch count (`run_impl`'s fetches of a batch whose prefetch is off), so every
/// subject is a superset (TBLASTX's own: its hits carry no identities before those fetches).
fn batch_loaded<'s>(
    ordered: &'s [TblastxHsp],
    loads: shared::BatchLoads,
    titles: &'s DatabaseTitles,
) -> impl Iterator<Item = shared::PrefetchSubject<'s>> + 's {
    let loaded = if loads.reported_rows() == SubjectFetch::Never {
        &[]
    } else {
        ordered
    };
    prefetch_subjects(loaded, titles)
}

/// The sequences that NCBI's BLAST database data loader loaded for the batches `before`, each
/// with its batch's number (`shared::LoadedBefore::subjects`, [`batch_loaded`] of each; none of
/// an outfmt 5 report that NCBI's XML stream cut, review 6 of line DBID loadord, H2), not one
/// that the batch's scope finds as a query (`seen`, in the numbering of `before`'s hits,
/// `FoundFrom::in_batch`: step 0 of line RG item X7-2a-2).
fn loaded_subjects<'s>(
    before: LoadedBefore<'s>,
    (titles, seen): (
        &'s DatabaseTitles,
        crate::report::query_bioseq::FoundFrom<'s>,
    ),
) -> impl Iterator<Item = (usize, shared::PrefetchSubject<'s>)> + 's {
    before.subjects(
        |hits, span| Some(query_hits(hits, span)),
        |_, hits| seq_aligns_of(hits),
        move |span, hits, loads| {
            let finds = seen.in_batch(span);
            batch_loaded(hits, loads, titles).filter(move |subject| !finds(subject.ordinal))
        },
    )
}

/// The sequences that the prefetch of the query batch whose reported hits are `ordered` reads
/// ([`batch_prefetch`]).
fn prefetch_subjects<'s>(
    ordered: &'s [TblastxHsp],
    titles: &'s DatabaseTitles,
) -> impl Iterator<Item = shared::PrefetchSubject<'s>> + 's {
    let mut previous = None;
    ordered.iter().map(move |hsp| {
        let ordinal = hsp.hit.s_idx;
        let parsed = match titles.get(&ordinal) {
            Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
            _ => None,
        };
        let run = (hsp.hit.q_idx, ordinal);
        let first = previous.replace(run) != Some(run);
        let flipped = first && hsp.hit.query_frame < 0 && hsp.subject_frame > 0;
        shared::PrefetchSubject {
            ordinal,
            parsed,
            flipped,
            load: None,
        }
    })
}

/// The database sequences that the reports show, by rank (`reported_subjects`).
pub(crate) struct ReportedSubjects {
    /// The ordinal id of each rank.
    pub(crate) ordinals: Vec<u32>,
    /// The records of the ranks: `gnl|BL_ORD_ID|n` and the stored title (a sequence with parsed
    /// Seq-ids: the title of its first definition line), without letters (the reports read them
    /// from the stores, `report::SubjectLetters::Database`).
    pub(crate) records: Vec<FastaRecord>,
    /// The number of bases of each rank (its holder's, where a holder of another length gives
    /// its letters and length: `slen` and the frames read it).
    pub(crate) lengths: Vec<u32>,
    /// The number of bases of each rank's own sequence, by which the Seq-aligns (outfmt 8, 9, 11
    /// and 12, which look no subject up) place its minus frames. Empty where no holder of another
    /// length is shown (`lengths`).
    pub(crate) own_lengths: Vec<u32>,
    /// The stores of each rank (`read_reported`), or none when no report reads letters; a
    /// holder's of another length at the subject's places, in which its HSPs lie
    /// (`ReportedStore::placed`).
    pub(crate) stores: Vec<ReportedStore>,
    /// The rank whose store the query-anchored rows read for each rank: of those whose stores hold
    /// one sequence's letters, the one that holds the most (`shared::bioseq_ranks`). Empty where
    /// no store is placed (each rank reads its own).
    pub(crate) bioseqs: Vec<u32>,
    /// The sequences with parsed Seq-ids by rank (empty when none is reported): their ids and
    /// titles come from their definition lines (`report::db_subject`).
    pub(crate) parsed: Vec<Option<Arc<ParsedSubject>>>,
    /// The sources from which NCBI makes the empty stored titles of the others, by rank
    /// (`shared::StoredTitle::source`; empty when none has one).
    pub(crate) sources: Vec<crate::report::defline::SourceTaxname>,
    /// What the XML2 and JSON reports do at each rank's `Hit` (`HitLoads`, the one answer, by
    /// rank): the refusals, the names (`blast_xml`'s `XmlSubjects`) and the taxonomy reads
    /// (`read_taxids`) take it.
    pub(crate) loads: HitLoads,
}

/// What the XML2 and JSON reports of the reported hits `ordered` (in report order, subjects named
/// by ordinal id) do at each subject's `Hit` (`HitLoads::of_call`, the one answer, by ordinal id):
/// `prefetch` tells by the hits' query index whether its batch loads one by one
/// (`BatchPrefetch::report_read`), `after` what the formats do after a subject whose lookup
/// throws (`FormatThrow::of_outfmts`), `identities` the engine's identities of a hit
/// (`hit_identities`), which tell whether a row of `nident` alone reads its subject; the `Hit`s
/// are those that `blast_xml` makes (the HSPs of each query, a subject's following each other),
/// or the pairwise reports' reads (`pairwise`: how they read them, `pairwise_keys`). The reports,
/// one per query of the call (`queries` of them; a query without hits gives one without entries)
/// and numbered by it as the writers ask them (`HitLoads::of_call`), are the call's first loads
/// after `before`: the run's record of the batches before where each batch's reports are a call of
/// their own, else the loads of the calls before (`batch_loads_before`); `base` is the call's first
/// query in the run, which numbers its batches as the record does. A subject that the scope of the
/// reporting query's batch finds as a query (`seen`, `found_keys`) is loaded by none of them. The
/// lines of a holder that no report names are read from `db` (`shared::holder_lines`).
fn hit_loads(
    db: &SeqDb,
    ordered: &[TblastxHsp],
    (prefetch, seen): (
        &shared::BatchPrefetch,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
    (after, pairwise, before, (queries, base)): (
        crate::report::db_subject::FormatThrow,
        Option<crate::report::pairwise::PairwiseReading>,
        crate::report::db_subject::LoadsBefore,
        (usize, usize),
    ),
    titles: &DatabaseTitles,
    identities: &dyn Fn(&TblastxHsp) -> usize,
) -> (HitLoads, Option<crate::report::db_subject::WalkIds>) {
    debug_assert!(
        ordered.is_sorted_by_key(|hsp| hsp.hit.q_idx)
            && ordered
                .last()
                .is_none_or(|hsp| (hsp.hit.q_idx as usize) < queries),
        "the hits of the call's queries, in query order"
    );
    // One report per query of the call, as BLASTP's, BLASTN's and TBLASTN's walks give theirs:
    // the writers ask a report by its query (`report::pairwise`'s `HitRows`).
    let reports: Vec<&[TblastxHsp]> = (0..queries)
        .map(|query| query_hits(ordered, query..query + 1))
        .collect();
    let call = crate::report::db_subject::CallReads {
        found: found_keys(seen, &reports),
        ..Default::default()
    };
    HitLoads::of_noted(
        before,
        after,
        reports.iter().enumerate().map(|(query, hits)| {
            // A batch that prefetches loads every subject, in any order. Its number is its first
            // query in the run (`base`: the call's), as the run's record numbers it
            // (`note_loaded`).
            let read = prefetch.report_read(query, base);
            let keys = pairwise_keys(hits, titles, after, pairwise.filter(|_| read.one_by_one))
                .unwrap_or_else(|| {
                    crate::report::db_subject::ReportKeys::Entries(
                        hits.iter()
                            .map(|hsp| Some(hsp.hit.s_idx as usize))
                            .collect(),
                    )
                });
            (read, keys)
        }),
        |ordinal| titled_parsed(titles, ordinal),
        |report, hit| identities(&reports[report][hit]),
        (&call, &|holder| shared::holder_lines(db, holder)),
    )
}

/// The subjects of the reports `reports` (each a query's hits, in report order) whose Seq-align id
/// the scope of the query's batch finds as a query (`seen`, `FoundFrom::hides_ordinal`, by the
/// hits' query index), by report and ordinal id: the walk leaves them out of its loads
/// (`CallReads::found`). Empty where no reported subject is found (one test).
fn found_keys(
    seen: crate::report::query_bioseq::FoundFrom<'_>,
    reports: &[&[TblastxHsp]],
) -> std::collections::HashSet<(usize, usize)> {
    let mut found = std::collections::HashSet::new();
    if !seen.any() {
        return found;
    }
    for (report, hits) in reports.iter().enumerate() {
        for hsps in hits.chunk_by(|a, b| a.hit.s_idx == b.hit.s_idx) {
            let hit = &hsps[0].hit;
            if seen.hides_ordinal([hit.q_idx as usize], hit.s_idx) {
                found.insert((report, hit.s_idx as usize));
            }
        }
    }
    found
}

/// The engine's identities of the hit `hsp` (its subject named by ordinal id) of the query whose
/// letters are `query` (`report::stored_engine_identities` against its subject's store in
/// `stores`, which a report with `nident` reads): whether a row of `nident` alone reads its
/// subject (`SubjectFetch::WithIdentities`). A report whose fields include `nident` reads the
/// letters of its subjects (`tabular::reads_letters`: `nident` is one of its `ROW_FIELDS`), so
/// the subjects that this is asked for have a store; one without a store would count as a subject
/// whose rows read it (1), which ends the run where NCBI's `nident` reads it (review 3 of line
/// DBID pfoff-2, L3).
pub(crate) fn hit_identities(
    stores: &ReportedStores,
    hsp: &TblastxHsp,
    query: &[u8],
    query_code: &crate::utils::genetic_code::GeneticCode,
    db_code: &crate::utils::genetic_code::GeneticCode,
) -> usize {
    stores.get(&hsp.hit.s_idx).map_or(1, |store| {
        super::report::stored_engine_identities(
            hsp,
            &store.engine,
            query,
            query_code,
            db_code,
            &mut Vec::new(),
        )
    })
}

/// What the formats of the run, `outfmts` as `-outfmt` gives them, do after a subject whose lookup
/// throws where its batch's prefetch is off (`FormatThrow::of_outfmts`, for `hit_loads` and the
/// run's `RunLoads`): the reports (`reported_subjects`) ask it of the run's formats alike (review 2
/// of line DBID pfoff-1, N-M2),
/// with the call's refusal over the `-outfmt` values of its other searches, `others`
/// (`FormatThrow::of_search`, `ReportOutputs::other_outfmts`); `html`: the run has `-html` links
/// (`TblastxArgs::html_links`, which the writer's `PairwiseConfig::html` gets too).
pub(crate) fn after_throw<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
    others: &[&str],
    html: bool,
) -> crate::report::db_subject::FormatThrow {
    crate::report::db_subject::FormatThrow::of_outfmts(
        outfmts,
        crate::blastinput::app::Program::Tblastx,
        crate::report::archive::options::RequestKind::Tblastx,
        html,
    )
    .of_search(
        others,
        crate::blastinput::app::Program::Tblastx,
        crate::report::archive::options::RequestKind::Tblastx,
        html,
    )
}

/// How the pairwise reports of the formats `formats` read each query's subjects, as the first
/// pairwise format's writer reads them (`PairwiseView::reading` of `-sorthits` and `-sorthsps`
/// `sort` and the run's numbers `counts`; the formats of a run whose loads they make share one
/// view's order, `FormatThrow::and`), with the sort of a later one that reads another
/// (`PairwiseReading::with_later`); `None` without one.
pub(crate) fn pairwise_reading(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    sort: crate::report::hit_sort::ReportSort,
    counts: crate::blastinput::report_counts::ReportCounts,
) -> Option<crate::report::pairwise::PairwiseReading> {
    formats
        .iter()
        .filter_map(|format| {
            let view = crate::report::pairwise::PairwiseView::of(format.report_format()?)?;
            Some(view.reading(sort, counts.shown()))
        })
        .reduce(crate::report::pairwise::PairwiseReading::with_later)
}

/// What one query's report of the hits `ordered` (in report order) loads where its batch's
/// reports load one by one (`RunLoads::loads` of that report alone, by ordinal id, after the
/// reports before it in the run, `run`; `identities`: [`hit_identities`]): the subjects of its
/// reads one by one (`run_impl`'s texts of a batch whose prefetch is off or fails,
/// `prefetch_fails`: after the failed prefetch, which may have loaded the batch's other subjects,
/// `ReportRead::prefetch_fails`), not one whose load throws, nor one that no report reaches after
/// it. `pairwise`: how a pairwise report reads them (`pairwise_keys`); `batch`: the first query in
/// the call of the report's query batch, whose scope it reads in; the reports come after the
/// loads of the calls before on `database` (`hit_loads`); `seen`: the batch's found subjects, which
/// the walk leaves out (`found_keys`).
pub(crate) fn report_loads(
    (database, run, seen): (
        &TblastxDatabase,
        &crate::report::db_subject::RunLoads,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
    ordered: &[TblastxHsp],
    titles: &DatabaseTitles,
    (pairwise, batch, prefetch_fails): (
        Option<crate::report::pairwise::PairwiseReading>,
        usize,
        bool,
    ),
    identities: impl Fn(&TblastxHsp) -> usize,
) -> HitLoads {
    // A subject's HSPs follow each other: one `Hit`.
    let subjects: Vec<&[TblastxHsp]> = ordered
        .chunk_by(|a, b| a.hit.s_idx == b.hit.s_idx)
        .collect();
    let keys = pairwise_keys(ordered, titles, run.answer(), pairwise).unwrap_or_else(|| {
        crate::report::db_subject::ReportKeys::Entries(
            subjects
                .iter()
                .map(|hsps| Some(hsps[0].hit.s_idx as usize))
                .collect(),
        )
    });
    let read = crate::report::db_subject::ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails,
    };
    run.loads(
        (
            database.taxdb.calls_before(),
            found_keys(seen, &[ordered]),
            &|holder| shared::holder_lines(&database.db, holder),
        ),
        [(read, keys)],
        |ordinal| titled_parsed(titles, ordinal),
        |_, subject| subjects[subject].iter().map(&identities).max().unwrap_or(0),
    )
}

/// The Seq-aligns of the hits `ordered` (in report order) that NCBI's prefetch counts against
/// `PRE_FETCH_SEQS_LIMIT` (`shared::prefetch_off`): one for each subject of each query (TBLASTX's
/// search is ungapped), whose HSPs follow each other (`subject_hsps`).
pub(crate) fn seq_aligns_of(ordered: &[TblastxHsp]) -> usize {
    subject_hsps(ordered)
        .map(|hsps| shared::subject_seq_aligns(hsps.len(), false))
        .sum()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1417-1446 (cited at
// `shared::subject_seq_aligns`)
/// The HSPs of each Seq-align of the hits `ordered` (in report order, by query), in that order:
/// those of one subject of one query, which follow each other. The one walk of the Seq-aligns of
/// TBLASTX's reports: their count (`seq_aligns_of`) and the records that a batch reads one by one
/// in their order (`db_subject::SeqAlignReads`, `run_impl::write_tblastx_outputs`).
pub(crate) fn subject_hsps(ordered: &[TblastxHsp]) -> impl Iterator<Item = &[TblastxHsp]> {
    ordered.chunk_by(|a, b| a.hit.q_idx == b.hit.q_idx && a.hit.s_idx == b.hit.s_idx)
}

/// The hits of `ordered` (in report order, by query) of the queries `queries`.
pub(crate) fn query_hits(ordered: &[TblastxHsp], queries: std::ops::Range<usize>) -> &[TblastxHsp] {
    let from = ordered.partition_point(|hsp| (hsp.hit.q_idx as usize) < queries.start);
    let to = ordered.partition_point(|hsp| (hsp.hit.q_idx as usize) < queries.end);
    &ordered[from..to.max(from)]
}

/// The first of the formats `formats` of a run as NCBI's prefetch of each query batch asks it
/// (`shared::PrefetchFormat`, the one owner of whether a batch prefetches,
/// `TblastxOutputFormat::prefetch_format`); a run writes at least one format, outfmt 0 stands for
/// none.
pub(crate) fn prefetch_format(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
) -> shared::PrefetchFormat {
    formats.first().map_or(
        shared::PrefetchFormat::of(crate::blastinput::app::output_format::PAIRWISE, false),
        |format| super::report::output_format(format.outfmt).prefetch_format(),
    )
}

/// The format of `formats` whose prefetch the walk of the reports' loads takes
/// ([`reported_subjects`], [`parsed_shown`]): the first that reads the subjects
/// (`shared::FormatBatches::loads_index`: not outfmt 8, 9, 11 or 12, which NCBI writes without the
/// prefetch), as [`prefetch_format`] gives it.
pub(crate) fn loads_format(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
) -> shared::PrefetchFormat {
    let index = shared::FormatBatches::loads_index(
        (formats.iter())
            .map(|format| super::report::output_format(format.outfmt).prefetch_format()),
    );
    prefetch_format(&formats[index..])
}

/// What the reports `formats` read of the subjects' titles at the run's `PRE_FETCH_SEQS_LIMIT`
/// `limit` ([`parsed_shown`]), for `batch_title_parts`.
pub(crate) fn title_reads(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    limit: Option<i32>,
) -> shared::TitleReads {
    let shown: Vec<_> = formats
        .iter()
        .map(|format| super::report::output_format(format.outfmt))
        .collect();
    parsed_shown(&shown, loads_format(formats), limit).titles
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `common::database::prefetch_may_be_off`: `s_PreFetchSeqs` counts the Seq-aligns of one batch's
// results against `PRE_FETCH_SEQS_LIMIT`)
/// Whether the batch of each query of the reported hits `ordered` (in report order, by query of
/// `queries` queries, numbered from 0) of a run of the first format `format` prefetches
/// (`shared::BatchPrefetch::of`): `spans` are the
/// queries of each batch, whose Seq-aligns `seq_aligns_of` counts and whose prefetch fails where
/// one of their subjects' lookup throws on the id (`titles`) and the batch's scope does not find
/// it as a query (`seen`, numbered as the hits' query index;
/// `shared::BatchPrefetch::prefetch_fails_in`). The one producer of the prefetch that the reports'
/// loads read (`hit_loads`; `reported_subjects`; `run_impl`'s reads of a batch, one batch with
/// `spans` empty).
pub(crate) fn batches_prefetch(
    format: shared::PrefetchFormat,
    (ordered, titles, seen): (
        &[TblastxHsp],
        &DatabaseTitles,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
    queries: usize,
    spans: &[std::ops::Range<usize>],
) -> shared::BatchPrefetch {
    shared::BatchPrefetch::of(
        format,
        queries,
        0,
        spans,
        |span| seq_aligns_of(query_hits(ordered, span)),
        |span: std::ops::Range<usize>| {
            shared::BatchPrefetch::prefetch_fails_in(
                query_hits(ordered, span.clone())
                    .iter()
                    .map(|hsp| (hsp.hit.s_idx, titled_parsed(titles, hsp.hit.s_idx as usize))),
                std::convert::identity,
                &shared::PrefetchQueries::of_finds(seen, span),
            )
        },
    )
}

/// What the reports `formats` show of a reported sequence with parsed Seq-ids
/// (`reported_subjects`, the batches' refusal of a subject with the id of a query): the batches
/// prefetch the subjects for the format of the reports' loads (`prefetch_format`,
/// [`loads_format`]), at the run's `PRE_FETCH_SEQS_LIMIT` `limit` (`shared::prefetch_seqs_limit`,
/// read once by the run: review 3 of line RG-KB item 9b-2, R3-L2).
pub(crate) fn parsed_shown(
    formats: &[super::report::TblastxOutputFormat],
    prefetch_format: shared::PrefetchFormat,
    limit: Option<i32>,
) -> ParsedShown {
    let pairwise = formats.iter().any(|format| format.is_pairwise());
    ParsedShown {
        holder_tables: shared::HolderTables::of(
            crate::blastinput::app::Program::Tblastx,
            formats
                .iter()
                .filter(|format| format.is_tabular())
                .map(|format| format.tabular_spec()),
        ),
        tabular: formats.iter().any(|format| format.tabular_reads_subject()),
        pairwise,
        structured: formats.iter().any(|format| format.is_structured_xml()),
        joined: shared::JoinedHits {
            by_previous: pairwise,
            by_first: formats
                .iter()
                .any(|format| format.is_structured_xml() || format.tabular_joins_subjects()),
        },
        sam: formats
            .iter()
            .any(|format| matches!(format, super::report::TblastxOutputFormat::Sam(_))),
        taxonomy: formats.iter().any(|format| format.writes_taxonomy()),
        words: formats.iter().fold(
            crate::report::tabular::PrintedIds::default(),
            |words, format| words.or(format.printed_ids()),
        ),
        prefetched: !formats.is_empty()
            && shared::prefetches_subjects_at(Some(prefetch_format), limit)
            && !shared::prefetch_always_off_at(prefetch_format, limit),
        titles: shared::TitleReads::of_outfmts(
            crate::report::archive::options::RequestKind::Tblastx,
            formats.iter().map(|format| {
                (
                    format.report_format().map_or(-1, |format| format as i32),
                    shared::rows_load_subject(
                        format.tabular_spec(),
                        crate::blastinput::app::Program::Tblastx,
                    ),
                )
            }),
            limit,
        ),
        scopes_apart: shared::FormatBatches::scopes_apart(
            formats.iter().map(|format| format.prefetch_format()),
            limit,
        ),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:677-687
/// The parts of each subject, by rank (`ordered` names the subjects by rank, of `subjects`), that
/// the reports read of a holder through NCBI's data loader (`shared::LoadedParts`): each HSP's
/// subject range where its query's batch prefetches it (`BatchPrefetch::prefetches`), flipped for
/// a query frame on the minus strand with a subject frame on the plus strand, and, where a report
/// reads the aligned strings (`strings`), the range with, on a subject frame on the minus strand,
/// its mirrored bases.
fn x_ranked_parts(
    ordered: &[TblastxHsp],
    prefetch: &shared::BatchPrefetch,
    strings: bool,
    subjects: usize,
) -> Vec<shared::LoadedParts> {
    let mut ranked = vec![shared::LoadedParts::default(); subjects];
    for hsp in ordered {
        let hit = &hsp.hit;
        let subject_minus = hsp.subject_frame < 0;
        ranked[hit.s_idx as usize].add(
            (hit.s_start.min(hit.s_end) - 1, hit.s_start.max(hit.s_end)),
            prefetch
                .prefetches(hit.q_idx as usize)
                .then_some(hit.query_frame < 0 && !subject_minus),
            strings.then_some(subject_minus),
        );
    }
    ranked
}

/// The length and, where a report reads letters (`stores`), the store of database sequence
/// `ordinal`, whose letters and length the reports of a subject read (`reported_subjects`: the
/// subject's own, or the holder whose record NCBI writes for it): the call's reads
/// (`read_reported`, `read_reported_lengths`: the sequences that its batches report), else, where a
/// report reads letters and given `stream`, a read of it now, as those read it: a holder that only a
/// query batch before reported, where each batch's reports are a call of their own whose reads the
/// loop drops after it (`report_stream`; NCBI reads the holder by its ordinal id in any batch, as
/// `shared::ShownHolders::shown` does for the other programs), whose parts that the reports read
/// are `holder` (`ReportedStore::read`).
fn written_letters(
    database: &TblastxDatabase,
    (stores, read_lengths, stream): (
        Option<&ReportedStores>,
        &ReportedLengths,
        Option<&XDbStream<'_>>,
    ),
    ordinal: u32,
    holder: Option<shared::LoadedParts>,
) -> Result<(u32, Option<ReportedStore>)> {
    let unread = || {
        format!(
            "database sequence {} was not read",
            database.db.oid(ordinal)
        )
    };
    let fits =
        |length: usize| u32::try_from(length).expect("a database sequence's length fits Int4");
    match stores {
        Some(stores) => {
            let store = match stores.get(&ordinal) {
                Some(store) => store.clone(),
                None => {
                    ReportedStore::read(stream.with_context(unread)?, ordinal as usize, holder)?
                }
            };
            Ok((fits(store.shown.len()), Some(store)))
        }
        // Without stores no report reads letters: every format is a field list, which is never
        // streamed (`report_stream`), so its one call after the batches holds every length.
        None => read_lengths
            .get(&ordinal)
            .map(|&length| (length, None))
            .with_context(unread),
    }
}

/// How far the HSPs of each rank of `ordered` (subjects named by rank, `ranks` of them) reach on
/// its bases (`shared::ShownHolders::check_length`), in one pass: the highest base (from 1) of
/// their places, which are the subject's on either strand (TBLASTX's rows read a holder's letters
/// at them, `ReportedStore::placed`).
fn held_reaches(ordered: &[TblastxHsp], ranks: usize) -> Vec<usize> {
    let mut reaches = vec![0; ranks];
    for hsp in ordered {
        if let Some(reach) = reaches.get_mut(hsp.hit.s_idx as usize) {
            *reach = (*reach).max(hsp.hit.s_start.max(hsp.hit.s_end));
        }
    }
    reaches
}

/// The reported database sequences of `ordered` (the reported hits of all query batches in
/// report order, subjects named by ordinal id): the hits name them by rank from here on (the
/// rank grows with the ordinal id, so every comparison that breaks a tie by the subject index
/// gives the same order), and their records (`titles`, by ordinal id), lengths and,
/// when a report reads letters, stores (`stores`, `read_reported`, which give the lengths; else
/// `lengths`, `read_reported_lengths`; a holder that the call's batches do not report from
/// `stream`, `written_letters`) are kept for the reports. A reported sequence whose stored title LOSAT does not
/// report as NCBI does is LOSAT's refusal, and so is one with parsed Seq-ids that the reports
/// `shown` (with the format `format`, whose prefetch the reports' loads take, [`loads_format`]) do
/// not write as NCBI (`common::database::check_reported_parsed`, and with
/// `shown.joined` `check_joined_hits`; where only the prefetch reads a subject, a batch whose
/// prefetch is on reports it, `batches_prefetch` of the hits' `queries` queries and the queries of
/// each batch `spans`; `after`: what the formats do after a subject whose lookup throws and how
/// the pairwise reports read the subjects, for the one answer of what the reports load,
/// `hit_loads`, after the loads `before`, `batch_loads_before`, with the hits' engine
/// `identities`, `hit_identities`; `base`: the call's first query in the run, `queries` its
/// number of queries; `writers`: the reports as line RG item X7 sorts them,
/// `shared::ShownHolders`). Where each batch's reports are a call of their own, the call's batch is
/// recorded after that walk, with the walk's loads that NCBI's places answered with another
/// sequence and its order ([`note_loaded`]). Over several batches formats of different scopes
/// refuse what may differ (`FormatThrow::over_batches`, `shared::refuse_found_apart`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn reported_subjects(
    database: &TblastxDatabase,
    titles: &DatabaseTitles,
    ordered: &mut [TblastxHsp],
    (stores, read_lengths, stream): (
        Option<&ReportedStores>,
        &ReportedLengths,
        Option<&XDbStream<'_>>,
    ),
    (shown, format, writers): (
        ParsedShown,
        shared::PrefetchFormat,
        &crate::report::query_bioseq::FoundWriters<'_>,
    ),
    (after, pairwise): (
        crate::report::db_subject::FormatThrow,
        Option<crate::report::pairwise::PairwiseReading>,
    ),
    identities: &dyn Fn(&TblastxHsp) -> usize,
    (queries, base): (usize, usize),
    spans: &[std::ops::Range<usize>],
    seen: crate::report::query_bioseq::FoundFrom<'_>,
    before: BatchBefore,
) -> Result<ReportedSubjects> {
    let seen = seen.in_loads_scope(after, shown.scopes_apart);
    let mut ordinals: Vec<u32> = ordered.iter().map(|hsp| hsp.hit.s_idx).collect();
    ordinals.sort_unstable();
    ordinals.dedup();
    let prefetch = batches_prefetch(format, (ordered, titles, seen), queries, spans);
    // What the batches read of each subject (`prefetch`: a batch whose Seq-aligns outnumber a
    // positive `PRE_FETCH_SEQS_LIMIT` reads nothing of them before its reports, which read them
    // one by one; `shared::BatchReads::shown`); where the prefetch fails, the batch writes
    // NCBI's warning (`batch_prefetch`).
    let reads = prefetch.reads(
        ordered
            .iter()
            .map(|hsp| (hsp.hit.q_idx as usize, hsp.hit.s_idx)),
    );
    // What the reports do at each subject's `Hit`, by ordinal id (the one answer, `hit_loads`).
    // Outfmt 5 keeps one scope over the call's batches, another format one for each (a call of both
    // holds every batch: `report_stream::Writes::Whole`).
    let after = after.over_batches(spans.len() > 1, shown.scopes_apart);
    let (loads, walk) = hit_loads(
        &database.db,
        ordered,
        (&prefetch, seen),
        (after, pairwise, before.loads, (queries, base)),
        titles,
        identities,
    );
    shared::refuse_found_apart(
        &database.db,
        (ordered.iter()).map(|hsp| (hsp.hit.q_idx as usize, hsp.hit.s_idx)),
        &loads,
        |ordinal| titled_parsed(titles, ordinal),
        database.program,
    )?;
    if let Some((limit, rows)) = before.note {
        note_loaded(
            database,
            ordered,
            (base, 0..queries),
            (titles, seen),
            (format, limit, rows),
            (&loads.held_loads(0..queries), walk),
        );
    } else {
        drop(walk);
    }
    // The lookups that the batches' loads meet (`shared::PrefetchLookups`).
    let lookups = shared::PrefetchLookups::after_prefetch(&database.taxdb);
    // The holders whose records the writers write for subjects (`shared::ShownHolders`).
    let holders = shared::ShownHolders::new(
        &database.db,
        (crate::blastinput::app::Program::Tblastx, Some(writers)),
        database.program,
        lookups,
    );
    let loads = holders.settled(loads, |ordinal| titled_parsed(titles, ordinal));
    // How the scopes of the queries that report each subject find a query for it (by ordinal id;
    // `FoundFrom::scope_finds`).
    let seen_all: std::collections::HashMap<u32, crate::report::query_bioseq::ScopeFinds> =
        if seen.any() {
            ordinals
                .iter()
                .map(|&ordinal| {
                    let finds = seen.scope_finds(
                        ordered
                            .iter()
                            .filter(|hsp| hsp.hit.s_idx == ordinal)
                            .map(|hsp| hsp.hit.q_idx as usize),
                        ordinal,
                    );
                    (ordinal, finds)
                })
                .collect()
        } else {
            std::collections::HashMap::new()
        };
    for hsp in ordered.iter_mut() {
        let rank = ordinals
            .binary_search(&hsp.hit.s_idx)
            .expect("every reported subject was listed");
        hsp.hit.s_idx = u32::try_from(rank).context("TBLASTX subject rank out of range")?;
    }
    let mut records = Vec::with_capacity(ordinals.len());
    let mut lengths = Vec::with_capacity(ordinals.len());
    let mut kept = Vec::new();
    // The sequence whose letters each rank's store holds and how many (`shared::bioseq_ranks`),
    // and each rank that shows a holder of another length, with its own length.
    let mut held = Vec::with_capacity(ordinals.len());
    let mut placed: Vec<(usize, u32)> = Vec::new();
    // How far the HSPs of each rank reach, made once where a holder of another length asks.
    let mut reaches = None;
    let mut parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
    let mut sources = Vec::new();
    // Whether a report reads the aligned strings (`shared::LoadedParts`), and the parts of the
    // subjects, by rank, that the reports read of their holders.
    let strings = writers.reads_aligned_rows();
    let mut ranked_parts: Option<Vec<shared::LoadedParts>> = None;
    // What NCBI's run reads of each rank (`shared::RunReads`, the one form of the programs' checks
    // of their reported subjects; line RG-XT item X7-2h-U12, review RVU12A F2), made once where a
    // rank asks and a subject may be read by no load: every subject is loaded otherwise.
    let mut run_reads = shared::RunReads::new(
        &loads,
        &prefetch,
        spans,
        |rank: usize| ordinals[rank] as usize,
        ordinals.len(),
    );
    let reports = || {
        ordered
            .iter()
            .map(|hsp| (hsp.hit.q_idx as usize, hsp.hit.s_idx as usize))
    };
    for (rank, &ordinal) in ordinals.iter().enumerate() {
        // The sequence whose letters and length the reports read: the subject's, or its holder's.
        let mut read_ordinal = ordinal;
        let header = titles.get(&ordinal).with_context(|| {
            format!(
                "database sequence {} has no title read",
                database.db.oid(ordinal)
            )
        })?;
        let title = match header {
            ReportedHeader::Stored(stored) => {
                // As NCBI's run reads the subject (`StoredTitle::check_reported`, the one check of
                // TBLASTN's; the twins of TBLASTN's K-N and of U10G's KNOWN 1): nothing of a
                // subject that only the batches after the report whose load ended the run report,
                // the Seq-aligns' title read alone where no load reads it.
                let read = || run_reads.of(rank, reports);
                stored.check_reported(&database.db, ordinal, (shown, read), database.program)?;
                shared::keep_source(&mut sources, rank, ordinals.len(), stored.source.clone());
                stored.title.clone()
            }
            ReportedHeader::Parsed(subject) => {
                // Whether `taxdb.bti` is on the search path, looked up at the first sequence
                // with parsed Seq-ids that outfmt 0 shows (once for the run, `taxdb_found`).
                let taxdb = shown.pairwise && database.taxdb_found();
                let finds = seen_all.get(&ordinal).copied().unwrap_or_default();
                let (load, seen_by_scope) = loads.load_seen(ordinal as usize, finds.every);
                let shown_bioseq = holders.shown(
                    loads.merged(),
                    ordinal as usize,
                    (ordinal, subject),
                    (shown.holder_tables, finds),
                    seen,
                )?;
                let written = crate::report::shown_bioseq::Written::of(
                    shown_bioseq.as_ref(),
                    (ordinal, subject),
                    || load,
                );
                read_ordinal = written.ordinal;
                if let Some(bioseq) = &shown_bioseq {
                    holders.check_length(
                        (ordinal, subject),
                        bioseq,
                        |_| {
                            let reaches = reaches
                                .get_or_insert_with(|| held_reaches(ordered, ordinals.len()));
                            Ok(reaches[rank])
                        },
                        (stores.is_some(), shown.holder_tables),
                    )?;
                }
                // As NCBI's run reads the subject (`shared::RankReads`; as TBLASTN's, review
                // RV_U10 F1, F2, and U10G's KNOWN 1, row `db.runend.tx.src.0`): nothing of one that
                // no batch the run reaches reports, and of one that only its batch's Seq-aligns
                // read, the title they read alone.
                let batch_shown = reads.shown(shown, ordinal);
                if let Some(parsed_shown) = run_reads.of(rank, reports).shown(batch_shown) {
                    shared::check_reported_parsed(
                        &database.db,
                        written.record,
                        parsed_shown,
                        written.load,
                        false,
                        taxdb,
                        (
                            written.ordinal,
                            lookups,
                            loads.prefetched_batches(ordinal as usize),
                        ),
                        written.seen_by_scope(seen_by_scope),
                        database.program,
                    )?;
                }
                if parsed.is_empty() {
                    parsed = vec![None; ordinals.len()];
                }
                parsed[rank] = Some(Arc::clone(written.record));
                written.record.first_title().to_vec()
            }
        };
        // The reports read the subject's parts of a holder (another sequence;
        // `shared::LoadedParts`), whose reads are gathered by rank at the first holder; NCBI's
        // re-evaluation reads the subject itself whole.
        let holder = if read_ordinal == ordinal {
            None
        } else {
            let ranked = ranked_parts
                .get_or_insert_with(|| x_ranked_parts(ordered, &prefetch, strings, ordinals.len()));
            let parts = ranked[rank];
            shared::check_holder_read(&database.db, read_ordinal, &parts).map_err(|error| {
                shared::ambiguity_refusal(&error, database.db.oid(read_ordinal), database.program)
            })?;
            Some(parts)
        };
        // A holder that the call's batches do not report is read from the stream.
        let holder_stream = stream.filter(|_| read_ordinal != ordinal);
        let (length, store) = written_letters(
            database,
            (stores, read_lengths, holder_stream),
            read_ordinal,
            holder,
        )?;
        lengths.push(length);
        // The rows read a holder's letters at the subject's places (`ReportedStore::placed`),
        // which hold them to the shorter end; the engine's counts are the subject's own
        // (`ReportedStore::holding`).
        let (letters, store) = match store {
            Some(store) if read_ordinal != ordinal => {
                let subject_length =
                    shared::x_nucleotide_length(&database.db, ordinal, database.program)?;
                let own = stores
                    .and_then(|stores| stores.get(&ordinal))
                    .with_context(|| {
                        format!(
                            "database sequence {} was not read",
                            database.db.oid(ordinal)
                        )
                    })?;
                if subject_length == store.shown.len() {
                    (subject_length, Some(store.holding(own)))
                } else {
                    placed.push((rank, u32::try_from(subject_length)?));
                    let letters = subject_length.min(store.shown.len());
                    (letters, Some(store.placed(subject_length).holding(own)))
                }
            }
            store => (length as usize, store),
        };
        held.push((read_ordinal, letters));
        kept.extend(store);
        records.push(FastaRecord {
            // A taxid list's ordinal ids are its included OIDs in order; NCBI prints the OID
            // (line DI-8).
            local_id: database.db.oid(ordinal).fasta_id(),
            title,
            sequence: Vec::new(),
            warnings: Vec::new(),
            source: Default::default(),
        });
    }
    if shown.joined.any() && !parsed.is_empty() {
        // The subjects of each query's hit list in its order: the HSPs of a subject follow
        // each other in report order.
        let mut start = 0;
        while start < ordered.len() {
            let q_idx = ordered[start].hit.q_idx;
            let end = start
                + ordered[start..]
                    .iter()
                    .take_while(|hsp| hsp.hit.q_idx == q_idx)
                    .count();
            let mut ranks: Vec<u32> = ordered[start..end]
                .iter()
                .map(|hsp| hsp.hit.s_idx)
                .collect();
            ranks.dedup();
            shared::check_joined_hits(
                q_idx as usize,
                (&loads, q_idx as usize, shown.joined),
                ranks.iter().map(|&rank| rank as usize),
                |rank| {
                    Some(shared::ListedRecord {
                        ordinal: ordinals[rank],
                        own: titled_parsed(titles, ordinals[rank] as usize)?,
                        written: parsed[rank].as_deref()?,
                    })
                },
                (pairwise, |reading| {
                    Ok(pairwise_read_order(
                        &ordered[start..end],
                        |rank| parsed.get(rank).and_then(Option::as_deref),
                        reading,
                    ))
                }),
                (database.db.oid_map(), database.program),
            )?;
            start = end;
        }
    }
    let loads = loads.renamed(|ordinal| ordinals.binary_search(&u32::try_from(ordinal).ok()?).ok());
    // The query-anchored rows read a holder's letters at its HSPs and at the copies' of its
    // Bioseq (`shared::bioseq_ranks`), where a holder of another length is placed.
    let (bioseqs, own_lengths) = if placed.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        let mut own_lengths = lengths.clone();
        for (rank, length) in placed {
            own_lengths[rank] = length;
        }
        (shared::bioseq_ranks(&held), own_lengths)
    };
    Ok(ReportedSubjects {
        ordinals,
        records,
        lengths,
        own_lengths,
        stores: kept,
        bioseqs,
        parsed,
        sources,
        loads,
    })
}

impl ReportedSubjects {
    /// The subject ids of the tabular reports (`saccver`), by rank: the first word of the stored
    /// title or the general id's `BL_ORD_ID:n` (`oids`), or the id of a sequence with parsed
    /// Seq-ids (`common::database::tabular_subject_ids`; an id LOSAT cannot write is empty where no
    /// tabular report `reads` the subject). `program`: the name in LOSAT's refusals (the running
    /// application's, `TblastxDatabase::program`).
    pub(crate) fn tabular_subject_ids(
        &self,
        oids: crate::seqdb::OidMap<'_>,
        reads: bool,
        program: &str,
    ) -> Result<Vec<crate::algorithm::common::tabular::SubjectId>> {
        shared::tabular_subject_ids(
            &self.records,
            &self.ordinals,
            oids,
            &self.parsed,
            &self.sources,
            false,
            reads,
            program,
        )
    }

    /// The reported sequences as the library's records name them (`shared::library_subjects`).
    pub(crate) fn library_subjects(
        &self,
        database: &TblastxDatabase,
    ) -> Result<Vec<crate::api::local_blast::ReportedSubject>> {
        shared::library_subjects(
            &database.db,
            &self.records,
            &self.ordinals,
            &self.parsed,
            &self.sources,
            database.program,
        )
    }
}

#[cfg(test)]
#[path = "database_tests.rs"]
mod tests;
