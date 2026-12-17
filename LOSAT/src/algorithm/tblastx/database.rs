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

use crate::algorithm::common::database::{self as shared, ParsedShown, ReportedHeader};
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

/// The database of a `-db` search: the opened database and its name as NCBI keeps it
/// (`TblastxArgs::database_name`: the `-db` value without white space at its ends).
pub(crate) struct TblastxDatabase {
    pub(crate) db: SeqDb,
    /// The numbers the statistics read (`SeqDb::statistics`), taken where the search opens the
    /// database: a total that is not positive reads the length of OID 0 there, the one read of
    /// it (line RG T8n).
    statistics: crate::seqdb::DbStatistics,
    name: Vec<u8>,
    /// Whether the first header of some volume holds parsed Seq-ids (`shared::check_seqids`).
    parsed: bool,
    /// The taxonomy database of the run and the taxids its volumes have looked up (XML2 and
    /// JSON, and the batches' prefetch of outfmt 0, 5, 6 and 7), kept across the query batches
    /// of the run.
    taxdb: shared::TaxdbRun,
    /// The name in LOSAT's refusals: the running application's (`Program::name`), TBLASTX's or
    /// that of the application that runs a TBLASTX strategy (`TblastxArgs::app`).
    pub(crate) program: &'static str,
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

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// Sets whether the search's scan of the database stops at the first sequence of negative
    /// length (NCBI's multithreaded DB-split scan, `SeqDb::set_mt_stop_at_negative`).
    pub(crate) fn with_mt_stop_at_negative(mut self, stop: bool) -> Self {
        self.db.set_mt_stop_at_negative(stop);
        self
    }

    /// The database of a call of the run after other calls whose loads its record does not hold
    /// where `unrecorded` (`shared::TaxdbRun::note_calls_before`: the call's first query is not the
    /// run's first, `first_query_ordinal` above 0).
    pub(crate) fn after_calls(mut self, unrecorded: bool) -> Self {
        self.taxdb.note_calls_before(unrecorded);
        self
    }

    /// Whether NCBI's formatter keeps its scope across query batches (`shared::TaxdbRun::
    /// set_keeps_scope`, `SeqDb::set_formatter_keeps_scope`: BLAST XML, outfmt 5), and whether
    /// XML2/JSON taxonomy reads belong to a secondary format
    /// (`shared::TaxdbRun::set_separate_xml2`), and whether the run record of each of the run's
    /// throw answers keeps earlier batches' scopes (`record_keeps`, by answer: `run_record_keeps`).
    pub(crate) fn keeping_scope(
        mut self,
        keeps: bool,
        separate_xml2: bool,
        record_keeps: Vec<Option<bool>>,
    ) -> Self {
        self.taxdb.set_keeps_scope(keeps);
        self.db.set_formatter_keeps_scope(keeps);
        self.taxdb.set_separate_xml2(separate_xml2);
        self.taxdb.set_record_keeps_scope(record_keeps);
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
    /// holds as such (`SubjectSetNumbers::total`) on every target.
    #[cfg(test)]
    pub(crate) fn open(name: impl AsRef<[u8]>, settings: &ApplicationSettings) -> Result<Self> {
        Self::open_restricted(
            name.as_ref(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            crate::blastinput::app::Program::Tblastx,
        )
    }

    /// `open` with the database restricted to the taxid or seqid list `list` of the command
    /// line, and with the id of the database mask `mask` checked (`-db_soft_mask`,
    /// `-db_hard_mask`; series NP, M4b PR 2) (`shared::restrict_database`, whose warnings go to
    /// `diagnostics`), for the running application `app` (`TblastxArgs::app`: NCBI's lower-case
    /// name is the prefix of the run's posts and the upper-case one LOSAT's refusals', neither
    /// TBLASTX's where the run is another program's strategy).
    pub(crate) fn open_restricted(
        name: &[u8],
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
        app: crate::blastinput::app::Program,
    ) -> Result<Self> {
        let mut db = shared::open_database(name, SeqType::Nucleotide, settings, app.name())?;
        // A database with parsed Seq-ids is read (line DBID, ID2b).
        let parsed = shared::restrict_database(
            &mut db,
            name,
            list,
            mask,
            diagnostics,
            settings,
            app.name(),
            app.ncbi_name(),
            true,
        )?;
        // The statistics, with the setup's read of OID 0 for a total that is not positive.
        let statistics = db
            .statistics()
            .map_err(|error| shared::database_error(error, app.name()))?;
        // TBLASTX has no Gumbel block: the setup of a batch with a valid context divides by the
        // statistics' number of sequences, a count of 0 LOSAT's refusal there
        // (`context_cutoffs`, `shared::check_setup_count`).
        Ok(Self {
            db,
            statistics,
            name: name.to_vec(),
            parsed,
            taxdb: shared::TaxdbRun::running(app.ncbi_name()),
            program: app.name(),
        })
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

    /// NCBI's posts of the titles that a batch's Seq-aligns of the subjects `aligned` read and,
    /// where its prefetch loads them (`prefetch`), of those loads (`shared::batch_title_posts`,
    /// asked before the batch's prefetch: the run's record as it is, `shared::PrefetchLookups::now`).
    pub(crate) fn batch_title_posts(
        &self,
        aligned: impl IntoIterator<Item = u32> + Clone,
        utf8_posted: bool,
        prefetch: bool,
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_title_posts(
            &self.db,
            aligned,
            utf8_posted,
            prefetch.then(|| shared::PrefetchLookups::now(&self.taxdb)),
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
    /// (`batch_prefetch`).
    pub(crate) fn parsed_seqids(&self) -> bool {
        self.parsed
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:164-168,183-187
    /// The numbers of the database that the statistics read (`SeqDb::statistics`: the setup's
    /// total and NCBI's `Int4` count, `BlastSeqSrcGetTotLen` for the linking, the average subject
    /// length), with `-dbsize`.
    pub(crate) fn numbers(&self, dbsize: Option<i64>) -> SubjectSetNumbers {
        let statistics = self.statistics;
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

    /// The numbers the statistics read, with NCBI's types (`SeqDb::statistics`); the BLAST
    /// archive's database length reads them too.
    pub(crate) fn statistics(&self) -> crate::seqdb::DbStatistics {
        self.statistics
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

    /// The formatter's step of the database masking `option` (`shared::resolve_database_masking`;
    /// series NP, M4b PR 2): its warning goes to `diagnostics` (as one message of the archive
    /// `archive`), and the program options to `archive` and `strategy`.
    pub(crate) fn resolve_mask_option(
        &self,
        option: &crate::blastinput::db_mask::DbMaskOption,
        app: &str,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<Option<crate::blastinput::db_mask::ResolvedMask>> {
        shared::resolve_database_masking(
            &self.db,
            &self.name,
            option,
            self.program,
            app,
            archive,
            strategy,
            &mut |text| match archive {
                Some(handle) => handle.write_warning(diagnostics, text),
                None => diagnostics.write_all(text),
            },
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
    aligned.retain(ordered, |hsp| Some(hsp.hit.s_idx));
    aligned.first_utf8()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
/// Reads the definition lines of the sequences that the reported hits `ordered` of a query
/// batch name (in report order: query by query, in hit-list order; the subject index is the
/// ordinal id, the query index counts from the batch's first query `first_query`) into
/// `titles` (`common::database::read_header`). A reader error of NCBI's own is a
/// `ErrorAfterBatchReports` (it fails the batch); LOSAT's refusals are errors of their own. The first
/// read of a record with a UTF8String where a VisibleString is expected is returned
/// (`shared::HeaderReader::first_utf8`): NCBI posts its warning there. `one_by_one`: the reports
/// may read the reported sequences one by one (`shared::HeaderReader::new`).
pub(crate) fn read_titles(
    database: &TblastxDatabase,
    ordered: &[TblastxHsp],
    first_query: usize,
    earlier: shared::EarlierUtf8,
    titles: &mut DatabaseTitles,
) -> Result<Option<shared::Utf8Read>> {
    let headers = shared::HeaderReader::new(&database.db, database.taxdb.unrecorded_calls());
    headers.note_earlier(earlier);
    // A subject's HSPs follow each other: one look-up per run of them.
    let mut previous = None;
    for hsp in ordered {
        let ordinal = hsp.hit.s_idx;
        if previous.replace(ordinal) == Some(ordinal) || titles.contains_key(&ordinal) {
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

    /// Its letters at the places of a subject of `length` bases (`PackedNucleotide::placed`): a
    /// holder's of another length, whose letters the rows read at the subject's places
    /// (`common::database::ShownHolders::check_length`).
    fn placed(&self, length: usize) -> Self {
        let shown = Arc::new(self.shown.placed(length));
        let engine = if Arc::ptr_eq(&self.shown, &self.engine) {
            Arc::clone(&shown)
        } else {
            Arc::new(self.engine.placed(length))
        };
        Self { shown, engine }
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
        Some(reading) => pairwise_read_order(ordered, titles, reading)
            .subjects()
            .into_iter()
            .filter(|&ordinal| loads.reached(ordinal))
            .map(|ordinal| ordinal as u32)
            .collect(),
        None => shared::one_by_one_query_reads(
            shown.iter().map(|hsp| hsp.hit.s_idx as usize),
            |ordinal| titled_parsed(titles, ordinal),
            loads,
            joins_copies,
            false,
        )
        .into_iter()
        .map(|ordinal| ordinal as u32)
        .collect(),
    }
}

/// What one query's pairwise report (outfmt 0 to 4) of the hits `ordered` (in report order, by
/// ordinal id) reads (`QueryGroup::read_order` of the rows' hits as the writer reads them,
/// `reading`; a copy of a subject with parsed Seq-ids in `titles` joins the hit before; the rows'
/// hits are `report::PairwiseRows::hit`: the HSP's hit, whose `num_ident` is the engine's that the
/// rows' Seq-align identities copy, `report::seqalign_identities`; the rows' shift to the records
/// of a ranged query moves every HSP of the query alike, which no sort reads, and the rows name
/// the subjects by rank, in the order of the ordinal ids), for `read_ordinals` and `hit_loads`.
fn pairwise_read_order<'h>(
    ordered: impl IntoIterator<Item = &'h TblastxHsp>,
    titles: &DatabaseTitles,
    reading: crate::report::pairwise::PairwiseReading,
) -> crate::report::db_subject::PairwiseReads {
    let parsed = |ordinal: u32| titled_parsed(titles, ordinal as usize);
    crate::report::x_pairwise_par::QueryGroup::read_order(
        ordered.into_iter().map(|hsp| (hsp.hit.s_idx, hsp)),
        |hsp| crate::report::hit_sort::HspScores::of_hit(&hsp.hit, hsp.hit.num_ident as i64),
        |previous, ordinal| match (parsed(previous), parsed(ordinal)) {
            (Some(earlier), Some(later)) => {
                crate::report::db_subject::joins_as_copy(earlier, later)
            }
            _ => false,
        },
        reading,
        true,
        None,
    )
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
        pairwise_read_order(hits, titles, reading),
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

/// The run's records of the sequences that NCBI's BLAST database data loader loaded for a query
/// batch whose reported hits are `ordered` (`shared::TaxdbRun::note_loaded_with`;
/// [`loaded_subjects`] of the batch alone, `format`: the first format's, `limit`: the run's
/// `PRE_FETCH_SEQS_LIMIT`, `BatchReports::prefetch_limit`, `rows`: by throw answer of the run,
/// the rows of its first format, `answer_rows`), for a later batch's stop and the walks of the
/// later batches' reports: where each batch's reports are a call of their own ([`BatchBefore`];
/// the stream drops the batch's hits, so that `batch_prefetch`'s `before` no longer holds them).
/// Those calls never write outfmt 5 (`report_stream::Off::Format`), so no report of the batch is
/// cut (`shared::XmlCuts::NONE`); `queries` are the batch's queries as its hits number them
/// (`q_idx`, from 0 in the batch), `start` its first query in the call (the records' name of the
/// batch); `seen`: the query Bioseqs that the scopes find for the reported subjects, in the
/// numbering of the hits (a found subject was not loaded). `walks`: the walks of the batch's
/// loads ([`reported_subjects`]), one by throw answer of the call (`db_subject::FormatAnswers`):
/// each with its loads that NCBI's places answered with another sequence than the lookup's
/// (`HitLoads::held_loads`), which the record takes instead of the subjects' own, and its `m_Ids`
/// (`WalkIds`), which tells which of the batch's sequences registered a handle last (review 2 of
/// line DBID hr2b, M-2, finding A; line DBID ord-hold's `WalkIds`). Each answer's walk goes to
/// its own record, with the rows of its first format; a call of one answer (no lookup throws, or
/// the run has one answer: `call_answers`) notes its one walk in every record of the run, as it
/// is every answer's walk (as BLASTN's `BlastnDatabase::note_written`), its order with the
/// first's note only.
fn note_loaded(
    database: &TblastxDatabase,
    ordered: &[TblastxHsp],
    (start, queries): (usize, std::ops::Range<usize>),
    (titles, seen): (&DatabaseTitles, crate::report::query_bioseq::FoundFrom<'_>),
    (format, limit, rows): (shared::PrefetchFormat, Option<i32>, &[SubjectFetch]),
    walks: &mut [(
        &[&crate::report::db_subject::HeldLoad],
        Option<crate::report::db_subject::WalkIds>,
    )],
) {
    if database.parsed_seqids() {
        let batch = [queries];
        for record in 0..database.taxdb.answer_records(walks.len()) {
            // The walk that the record takes: its own answer's, or the one of a call of one.
            let walk = if walks.len() == 1 {
                crate::report::db_subject::FormatAnswers::FIRST
            } else {
                record
            };
            let Some((held, order)) = walks.get_mut(walk) else {
                continue;
            };
            let rows = rows
                .get(record)
                .or(rows.first())
                .copied()
                .unwrap_or(SubjectFetch::Every);
            database.taxdb.note_loaded_with(
                record,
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
                (held, order.take()),
            );
        }
    }
}

/// The loads of NCBI's data loader before the reports of one call of the batch loop
/// ([`batch_loads_before`]), by throw answer of the run (`db_subject::FormatAnswers`,
/// `run_answers`), and where each batch's reports are a call of their own, the rows of each
/// answer's first format, by which the call records its batch for the next call and the later
/// batches' stops after its walks (`note`, [`note_loaded`], made by [`reported_subjects`]).
pub(crate) struct BatchBefore {
    loads: Vec<crate::report::db_subject::LoadsBefore>,
    note: Option<Vec<SubjectFetch>>,
}

impl BatchBefore {
    /// The loads before the walk of the throw answer `answer`: its record's, or where the call
    /// starts from the calls before, theirs (every answer's alike).
    fn loads(&self, answer: usize) -> crate::report::db_subject::LoadsBefore {
        self.loads
            .get(answer)
            .or(self.loads.first())
            .cloned()
            .unwrap_or_default()
    }
}

/// The loads of NCBI's data loader before the reports of one call of the batch loop, the call's
/// queries from `start` of the run: where each batch's reports are a call of their own
/// (`per_batch`: the report stream, or the held writes after the loop, `report_stream::Writes`),
/// the run's record of the batches before of each throw answer of the run (`rows`, by answer,
/// `answer_rows`; `shared::TaxdbRun::loads_before` of the batch; [`reported_subjects`] records
/// this one after its walks, [`note_loaded`], for the next call and the later batches' stops), as
/// BLASTN's and BLASTX's reports of a batch start from it; the run's first call, a database
/// without parsed Seq-ids (which loads nothing that a later load finds) and the one call of every
/// batch start from the calls before (`shared::TaxdbRun::calls_before`: the one call's walk holds
/// the loads of all its batches). `rows`: each answer's first format's rows (for the records).
pub(crate) fn batch_loads_before(
    database: &TblastxDatabase,
    start: usize,
    rows: Vec<SubjectFetch>,
    per_batch: bool,
) -> BatchBefore {
    if !per_batch {
        return BatchBefore {
            loads: vec![database.taxdb.calls_before()],
            note: None,
        };
    }
    let loads = if start == 0 || !database.parsed_seqids() {
        vec![database.taxdb.calls_before()]
    } else {
        (0..database.taxdb.answer_records(rows.len()))
            .map(|answer| database.taxdb.loads_before(answer, Some(start)))
            .collect()
    };
    BatchBefore {
        loads,
        note: Some(rows),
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
    /// What the XML2 and JSON reports do at each rank's `Hit` (`HitLoads`, the walk of the throw
    /// answer whose formats these subjects are, by rank): the refusals, the names (`blast_xml`'s
    /// `XmlSubjects`) and the taxonomy reads (`read_taxids`) take it.
    pub(crate) loads: HitLoads,
}

/// What the XML2 and JSON reports of the reported hits `ordered` (in report order, subjects named
/// by ordinal id) do at each subject's `Hit` (`HitLoads::of_call`, of one throw answer, by ordinal
/// id): `prefetch` tells by the hits' query index whether its batch loads one by one
/// (`BatchPrefetch::report_read`), `after` what the answer's formats do after a subject whose
/// lookup throws (`FormatAnswer::throw`, `run_answers`), `identities` the engine's identities of a hit
/// (`hit_identities`), which tell whether a row of `nident` alone reads its subject; the `Hit`s
/// are those that `blast_xml` makes (the HSPs of each query, a subject's following each other),
/// or the pairwise reports' reads (`pairwise`: how they read them, `pairwise_keys`). The reports
/// are the call's first loads after `before`: the run's record of the batches before where each
/// batch's reports are a call of their own, else the loads of the calls before
/// (`batch_loads_before`, `HitLoads::of_call`); `base` is the call's first query in the run, which
/// numbers its batches as the record does. A subject that the scope of the reporting query's batch
/// finds as a query (`seen`, `found_keys`) is loaded by none of them. The lines of a holder that
/// no report names are read from `db` (`shared::holder_lines`).
fn hit_loads(
    db: &SeqDb,
    ordered: &[TblastxHsp],
    (prefetch, seen): (
        &shared::BatchPrefetch,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
    (after, pairwise, before, base): (
        crate::report::db_subject::FormatThrow,
        Option<crate::report::pairwise::PairwiseReading>,
        crate::report::db_subject::LoadsBefore,
        usize,
    ),
    titles: &DatabaseTitles,
    identities: &dyn Fn(&TblastxHsp) -> usize,
) -> (HitLoads, Option<crate::report::db_subject::WalkIds>) {
    let reports: Vec<&[TblastxHsp]> = ordered
        .chunk_by(|a, b| a.hit.q_idx == b.hit.q_idx)
        .collect();
    let call = crate::report::db_subject::CallReads {
        found: found_keys(seen, &reports),
        ..Default::default()
    };
    HitLoads::of_noted(
        before,
        after,
        reports.iter().map(|hits| {
            // A batch that prefetches loads every subject, in any order. Its number is its first
            // query in the run (`base`: the call's), as the run's record numbers it
            // (`note_loaded`).
            let read = prefetch.report_read(hits[0].hit.q_idx as usize, base);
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

/// The subject with parsed Seq-ids of the ordinal id `ordinal` in `titles`.
fn titled_parsed(titles: &DatabaseTitles, ordinal: usize) -> Option<&ParsedSubject> {
    match titles.get(&u32::try_from(ordinal).ok()?) {
        Some(ReportedHeader::Parsed(subject)) => Some(subject),
        _ => None,
    }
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

/// The throw answers of the run of the formats whose `-outfmt` values are `outfmts`
/// (`db_subject::FormatAnswers::of_run`, the one producer of every program's; line RG item X7-2h,
/// lead answer L14): each format's own, its run alone's, with the call's refusal over the
/// `-outfmt` values of its other searches, `others` (`ReportOutputs::other_outfmts`); `html`: the
/// run has `-html` links. TBLASTX holds no report (`holds_reports` false), and its formats'
/// batches prefetch as the first format's (the batches by format, `FormatAnswer::by_other`, are
/// not taken here: lead decision PORT Q2 of ad-RG-XT-82). Made from the formats alone, at the
/// open of the database (`run_record_keeps`) and in each call alike (`outputs_answers`), so that
/// an answer is the index of its run record.
pub(crate) fn run_answers<O: AsRef<[u8]>>(
    outfmts: &[O],
    others: &[&str],
    html: bool,
) -> crate::report::db_subject::FormatAnswers {
    crate::report::db_subject::FormatAnswers::of_run(
        outfmts,
        (
            crate::blastinput::app::Program::Tblastx,
            crate::report::archive::options::RequestKind::Tblastx,
            html,
        ),
        (others, false),
        |_| false,
    )
}

/// [`run_answers`] of the run's formats `outputs` (their `-outfmt` values, with the call's other
/// searches', `ReportOutputs::other_outfmts`); `html`: the run has `-html` links. The one maker of
/// the run's answers in the run: the open's records (`run_record_keeps`), the batches' rows
/// (`answer_rows`) and each call's walks (`call_answers`) take it.
pub(crate) fn outputs_answers(
    outputs: &crate::api::local_blast::ReportOutputs<'_>,
    html: bool,
) -> crate::report::db_subject::FormatAnswers {
    let outfmts: Vec<&[u8]> = outputs.formats.iter().map(|format| format.outfmt).collect();
    run_answers(&outfmts, outputs.other_outfmts, html)
}

/// The streaming run's loads and rows (`run_impl::run_batch_loop`): the run of the first
/// format's throw answer of the run's formats `outputs` ([`outputs_answers`], with `-html` links
/// where `html`), whose run alone the batches' prefetch and the queries' own fetches are (the
/// batches by format are not taken, lead decision PORT Q2 of ad-RG-XT-82; each answer's reports
/// walk their own loads after their run record, [`reported_subjects`]), and the rows of that
/// answer's first format that read the subjects' Bioseqs ([`answer_rows`]), as BLASTN's.
pub(crate) fn first_answer_run(
    outputs: &crate::api::local_blast::ReportOutputs<'_>,
    html: bool,
) -> (crate::report::db_subject::RunLoads, SubjectFetch) {
    let answers = outputs_answers(outputs, html);
    let formats: Vec<super::report::TblastxOutputFormat> = (outputs.formats.iter())
        .map(|format| super::report::output_format(format.outfmt))
        .collect();
    let rows = answer_rows(&answers, &formats)[crate::report::db_subject::FormatAnswers::FIRST];
    (
        crate::report::db_subject::RunLoads::new(answers.first()),
        rows,
    )
}

/// The call's throw answers (`db_subject::FormatAnswers`) for [`reported_subjects`]: the run's
/// (`run`, [`run_answers`]), or one answer that reads nothing where no reported subject of the
/// call (`titles`) has parsed Seq-ids: no lookup throws there, every format's run alone reads as
/// one that reads nothing, and the one walk is every answer's, which every run record takes
/// ([`note_loaded`]), as BLASTN's (`blastn::blast_engine::database::call_answers`).
pub(crate) fn call_answers(
    run: crate::report::db_subject::FormatAnswers,
    titles: &DatabaseTitles,
) -> crate::report::db_subject::FormatAnswers {
    let throws_none = !titles
        .values()
        .any(|header| matches!(header, ReportedHeader::Parsed(_)));
    if throws_none {
        crate::report::db_subject::FormatAnswers::one(
            crate::report::db_subject::FormatThrow::Unread,
        )
    } else {
        run
    }
}

/// Whether each run record of the run of the formats `outputs` keeps earlier batches' scopes, by
/// throw answer of the run (`outputs_answers` of `outputs` and `html`): each answer's formats alone
/// (`FormatThrow::record_keeps_scope`; one answer: all the formats), as BLASTN's
/// (`blastn::blast_engine::database::run_record_keeps`).
pub(crate) fn run_record_keeps(
    outputs: &crate::api::local_blast::ReportOutputs<'_>,
    html: bool,
) -> Vec<Option<bool>> {
    let answers = outputs_answers(outputs, html);
    (0..answers.answers().len())
        .map(|answer| {
            crate::report::db_subject::FormatThrow::record_keeps_scope(
                (outputs.formats.iter().enumerate())
                    .filter(|&(format, _)| answers.answer_of(format) == answer)
                    .map(|(_, format)| format.outfmt),
            )
        })
        .collect()
}

/// By throw answer of the run (`answers`, [`run_answers`]): the rows of its first format of
/// `formats` that read the subjects' Bioseqs where a batch's prefetch is off
/// (`TabularSpec::subject_fetch`; every row of a format that is not a field list), what the
/// reports of such a batch load (`shared::batch_loads`), for the records of a call's batch
/// ([`batch_loads_before`]).
pub(crate) fn answer_rows(
    answers: &crate::report::db_subject::FormatAnswers,
    formats: &[super::report::TblastxOutputFormat],
) -> Vec<SubjectFetch> {
    (0..answers.answers().len())
        .map(|answer| {
            match (0..formats.len())
                .find(|&format| answers.answer_of(format) == answer)
                .map(|format| formats[format])
            {
                Some(super::report::TblastxOutputFormat::CustomTabular(spec)) => {
                    spec.subject_fetch(crate::blastinput::app::Program::Tblastx)
                }
                _ => SubjectFetch::Every,
            }
        })
        .collect()
}

/// How the pairwise reports of the formats `formats` read each query's subjects, as the first
/// pairwise format's writer reads them (`PairwiseView::reading` of `-sorthits` and `-sorthsps`
/// `sort` and the run's numbers `counts`; the formats of a run whose loads they make share one
/// view's order, `FormatThrow::and`); `None` without one.
pub(crate) fn pairwise_reading(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    sort: crate::report::hit_sort::ReportSort,
    counts: crate::blastinput::report_counts::ReportCounts,
) -> Option<crate::report::pairwise::PairwiseReading> {
    pairwise_reading_of(
        formats
            .iter()
            .map(crate::api::local_blast::FormatOutput::report_format),
        &|_| true,
        sort,
        counts,
    )
}

/// [`pairwise_reading`] of the formats whose reports are `report_formats` (by position) that
/// `kept` keeps: those of one throw answer, whose run alone reads as they do
/// ([`reported_subjects`]).
pub(crate) fn pairwise_reading_of(
    report_formats: impl IntoIterator<Item = Option<crate::blastinput::app::ReportFormat>>,
    kept: &dyn Fn(usize) -> bool,
    sort: crate::report::hit_sort::ReportSort,
    counts: crate::blastinput::report_counts::ReportCounts,
) -> Option<crate::report::pairwise::PairwiseReading> {
    let view = (report_formats.into_iter().enumerate())
        .filter(|&(format, _)| kept(format))
        .find_map(|(_, format)| format.and_then(crate::report::pairwise::PairwiseView::of))?;
    Some(view.reading(sort, counts.shown()))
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

/// Whether each batch's prefetch loads its subjects where LOSAT writes the run's reads of their
/// titles (`common::database::TitleReads::Prefetched`, `batch_title_posts`), for the reports
/// `formats` at the run's `PRE_FETCH_SEQS_LIMIT` `limit` ([`parsed_shown`]).
pub(crate) fn titles_prefetched(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    limit: Option<i32>,
) -> bool {
    let shown: Vec<_> = formats
        .iter()
        .map(|format| super::report::output_format(format.outfmt))
        .collect();
    parsed_shown(&shown, prefetch_format(formats), limit).titles == shared::TitleReads::Prefetched
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `common::database::prefetch_may_be_off`: `s_PreFetchSeqs` counts the Seq-aligns of one batch's
// results against `PRE_FETCH_SEQS_LIMIT`)
/// Whether the batch of each query of the reported hits `ordered` (in report order, by query of
/// `queries` queries, numbered from 0) of a run of the first format `format` prefetches
/// (`shared::BatchPrefetch::of`): `spans` are the
/// queries of each batch, whose Seq-aligns `seq_aligns_of` counts and whose prefetch fails where
/// one of their subjects' lookup throws on the id (`titles`). The one producer of the prefetch
/// that the reports' loads read (`hit_loads`; `reported_subjects`; `run_impl`'s reads of a batch,
/// one batch with `spans` empty).
pub(crate) fn batches_prefetch(
    format: shared::PrefetchFormat,
    (ordered, titles): (&[TblastxHsp], &DatabaseTitles),
    queries: usize,
    spans: &[std::ops::Range<usize>],
) -> shared::BatchPrefetch {
    shared::BatchPrefetch::of(
        format,
        queries,
        0,
        spans,
        |span| seq_aligns_of(query_hits(ordered, span)),
        |span| {
            shared::BatchPrefetch::prefetch_fails_among(
                query_hits(ordered, span)
                    .iter()
                    .map(|hsp| titled_parsed(titles, hsp.hit.s_idx as usize)),
            )
        },
    )
}

/// What the reports `formats` show of a reported sequence with parsed Seq-ids
/// (`reported_subjects`, the batches' refusal of a subject with the id of a query): the batches
/// prefetch the subjects for the first format, as NCBI's prefetch asks it (`prefetch_format`), at
/// the run's `PRE_FETCH_SEQS_LIMIT` `limit` (`shared::prefetch_seqs_limit`, read once by the run:
/// review 3 of line RG-KB item 9b-2, R3-L2).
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
        joined: pairwise
            || formats
                .iter()
                .any(|format| format.is_structured_xml() || format.tabular_joins_subjects()),
        sam: formats
            .iter()
            .any(|format| matches!(format, super::report::TblastxOutputFormat::Sam(_))),
        taxonomy: formats.iter().any(|format| format.writes_taxonomy()),
        words: formats.iter().fold(
            crate::report::tabular::PrintedIds::default(),
            |words, format| words.or(format.printed_ids()),
        ),
        prefetched: formats
            .first()
            .is_some_and(|format| format.prefetches_subjects(limit))
            && !shared::prefetch_always_off_at(prefetch_format, limit),
        titles: shared::TitleReads::of_outfmts(
            crate::report::archive::options::RequestKind::Tblastx,
            formats
                .iter()
                .map(|format| format.report_format().map_or(-1, |format| format as i32)),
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
/// `shown` (with the first format `format`, whose prefetch the batches ask, and the run's
/// `PRE_FETCH_SEQS_LIMIT` `limit`) do not write as NCBI (`common::database::check_reported_parsed`, and with
/// `shown.joined` `refuse_joined_hits`; where only the prefetch reads a subject, a batch whose
/// prefetch is on reports it, `batches_prefetch` of the hits' `queries` queries and the queries of
/// each batch `spans`). `answers`: the call's throw answers (`call_answers`,
/// `db_subject::FormatAnswers`) of its formats `output_formats`, whose refusals are `refusals`:
/// each answer walks the reports' loads as its formats' run alone (`hit_loads` with its throw and
/// the pairwise reports' reads of its formats, `pairwise` of the formats it keeps,
/// `pairwise_reading_of`), after its loads `before` (`batch_loads_before`), with the hits' engine
/// `identities` (`hit_identities`), and each format is checked as its run alone
/// (`query_bioseq::per_answer`): a format that fails alone is dropped, else the call fails with
/// the error of the lowest format that fails it. `base`: the call's first query in the run,
/// `queries` its number of queries; `writers`: the reports as line RG item X7 sorts them,
/// `shared::ShownHolders`). Where each batch's reports are a call of their own, the call's batch is
/// recorded after these walks, with each walk's loads that NCBI's places answered with another
/// sequence and its order ([`note_loaded`]). The subjects are by answer (`None` for an answer
/// whose formats all failed alone).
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
    (shown, (format, limit), writers): (
        ParsedShown,
        (shared::PrefetchFormat, Option<i32>),
        &crate::report::query_bioseq::FoundWriters<'_>,
    ),
    (answers, output_formats, refusals): (
        &crate::report::db_subject::FormatAnswers,
        &[super::report::TblastxOutputFormat],
        &mut [crate::api::local_blast::FormatOutput<'_>],
    ),
    pairwise: &dyn Fn(&dyn Fn(usize) -> bool) -> Option<crate::report::pairwise::PairwiseReading>,
    identities: &dyn Fn(&TblastxHsp) -> usize,
    (queries, base): (usize, usize),
    spans: &[std::ops::Range<usize>],
    seen: crate::report::query_bioseq::FoundFrom<'_>,
    before: BatchBefore,
) -> Result<Vec<Option<ReportedSubjects>>> {
    let mut ordinals: Vec<u32> = ordered.iter().map(|hsp| hsp.hit.s_idx).collect();
    ordinals.sort_unstable();
    ordinals.dedup();
    let prefetch = batches_prefetch(format, (ordered, titles), queries, spans);
    // What the batches read of each subject (`prefetch`: a batch whose Seq-aligns outnumber a
    // positive `PRE_FETCH_SEQS_LIMIT` reads nothing of them before its reports, which read them
    // one by one; `shared::BatchReads::shown`); where the prefetch fails, the batch writes
    // NCBI's warning (`batch_prefetch`).
    let reads = prefetch.reads(
        ordered
            .iter()
            .map(|hsp| (hsp.hit.q_idx as usize, hsp.hit.s_idx)),
    );
    // What the reports of each throw answer do at each subject's `Hit`, by ordinal id (renamed to
    // ranks below): the walk of the answer's formats (their run alone's), with their pairwise
    // reports' reads, after that answer's loads before.
    let (loads, mut walk_ids): (Vec<HitLoads>, Vec<_>) = (answers.answers().iter())
        .enumerate()
        .map(|(answer, own)| {
            hit_loads(
                &database.db,
                ordered,
                (&prefetch, seen),
                (
                    own.throw,
                    pairwise(&|format| answers.answer_of(format) == answer),
                    before.loads(answer),
                    base,
                ),
                titles,
                identities,
            )
        })
        .unzip();
    // The call's batch is noted after these walks of its loads, which tell their order and the
    // loads that NCBI's places answered with another sequence; each walk's `m_Ids` goes with its
    // answer's note.
    if let Some(rows) = &before.note {
        let held: Vec<_> = (loads.iter())
            .map(|loads| loads.held_loads(0..queries))
            .collect();
        let mut notes: Vec<_> = (held.iter())
            .zip(walk_ids.iter_mut())
            .map(|(held, walk)| (held.as_slice(), walk.take()))
            .collect();
        note_loaded(
            database,
            ordered,
            (base, 0..queries),
            (titles, seen),
            (format, limit, rows),
            &mut notes,
        );
    }
    drop(walk_ids);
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
    let ordered: &[TblastxHsp] = ordered;
    // The lookups that the batches' loads meet (`shared::PrefetchLookups`).
    let lookups = shared::PrefetchLookups::after_prefetch(&database.taxdb);
    // Whether a report reads the aligned strings (`shared::LoadedParts`), and the parts of the
    // subjects, by rank, that the reports read of their holders.
    let strings = writers.reads_aligned_rows();
    let ranked_parts = std::cell::OnceCell::<Vec<shared::LoadedParts>>::new();
    // How far the HSPs of each rank reach, made once where a holder of another length asks.
    let reaches = std::cell::OnceCell::<Vec<usize>>::new();
    // The records of the reported subjects as the formats `writers` of the throw answer `answer`
    // write them (what they show, `shown`), after that answer's walk of the loads, with LOSAT's
    // refusals of them (ordinals and loads are set by the caller).
    let made_of = |answer: usize,
                   shown: ParsedShown,
                   writers: &crate::report::query_bioseq::FoundWriters<'_>|
     -> Result<ReportedSubjects> {
        let loads = &loads[answer];
        let mut records = Vec::with_capacity(ordinals.len());
        let mut lengths = Vec::with_capacity(ordinals.len());
        let mut kept = Vec::new();
        // The sequence whose letters each rank's store holds and how many
        // (`shared::bioseq_ranks`), and whether a holder of another length is placed.
        let mut held = Vec::with_capacity(ordinals.len());
        let mut placed = false;
        let mut parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
        let mut sources = Vec::new();
        // The holders whose records the writers write for subjects (`shared::ShownHolders`).
        let holders = shared::ShownHolders::new(
            &database.db,
            (crate::blastinput::app::Program::Tblastx, Some(writers)),
            database.program,
            lookups,
        );
        for (rank, &ordinal) in ordinals.iter().enumerate() {
            // The sequence whose letters and length the reports read: the subject's, or its
            // holder's.
            let mut read_ordinal = ordinal;
            let header = titles.get(&ordinal).with_context(|| {
                format!(
                    "database sequence {} has no title read",
                    database.db.oid(ordinal)
                )
            })?;
            let title = match header {
                ReportedHeader::Stored(stored) => {
                    shared::check_reported_title(
                        &database.db,
                        ordinal,
                        stored.replaced_bytes,
                        shown.titles,
                        database.program,
                    )?;
                    if shown.pairwise {
                        stored.check_shown_source(|| database.db.oid(ordinal), database.program)?;
                    }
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
                                let reaches =
                                    reaches.get_or_init(|| held_reaches(ordered, ordinals.len()));
                                Ok(reaches[rank])
                            },
                            (stores.is_some(), shown.holder_tables),
                        )?;
                    }
                    shared::check_reported_parsed(
                        &database.db,
                        written.record,
                        reads.shown(shown, ordinal),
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
                    .get_or_init(|| x_ranked_parts(ordered, &prefetch, strings, ordinals.len()));
                let parts = ranked[rank];
                shared::check_holder_read(&database.db, read_ordinal, &parts).map_err(|error| {
                    shared::ambiguity_refusal(
                        &error,
                        database.db.oid(read_ordinal),
                        database.program,
                    )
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
            // which hold them to the shorter end.
            let (letters, store) = match store {
                Some(store) if read_ordinal != ordinal => {
                    let subject_length =
                        shared::x_nucleotide_length(&database.db, ordinal, database.program)?;
                    if subject_length == store.shown.len() {
                        (subject_length, Some(store))
                    } else {
                        placed = true;
                        let letters = subject_length.min(store.shown.len());
                        (letters, Some(store.placed(subject_length)))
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
        if shown.joined && !parsed.is_empty() {
            // The subjects of each query's hit list in its order: the HSPs of a subject follow
            // each other in report order.
            for hits in ordered.chunk_by(|a, b| a.hit.q_idx == b.hit.q_idx) {
                let mut ranks: Vec<u32> = hits.iter().map(|hsp| hsp.hit.s_idx).collect();
                ranks.dedup();
                shared::refuse_joined_hits(
                    hits[0].hit.q_idx as usize,
                    ranks.iter().map(|&rank| {
                        let subject = parsed[rank as usize].as_deref()?;
                        Some((ordinals[rank as usize], subject))
                    }),
                    database.db.oid_map(),
                    database.program,
                )?;
            }
        }
        // The query-anchored rows read a holder's letters at its HSPs and at the copies' of its
        // Bioseq (`shared::bioseq_ranks`), where a holder of another length is placed.
        let bioseqs = if placed {
            shared::bioseq_ranks(&held)
        } else {
            Vec::new()
        };
        Ok(ReportedSubjects {
            ordinals: Vec::new(),
            records,
            lengths,
            stores: kept,
            bioseqs,
            parsed,
            sources,
            loads: HitLoads::default(),
        })
    };
    // The checks and records of each throw answer's formats, each format's as its run alone's
    // (`query_bioseq::per_answer`, line RG item X7-2h, lead answer L14; one answer too, lead
    // decision PORT Q1 of ad-RG-XT-82): a format that fails alone is dropped, a format that fails
    // the call fails it with its alone error. A call of no format has none that fails alone.
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk,
                (answer, kept): (usize, &dyn Fn(usize) -> bool)|
     -> Result<Vec<(usize, ReportedSubjects)>> {
        let shown = if (0..output_formats.len()).all(kept) {
            shown
        } else {
            kept_shown(shown, output_formats, kept, (format, limit))
        };
        Ok(vec![(answer, made_of(answer, shown, writers)?)])
    };
    let walked = if output_formats.is_empty() {
        walk(
            writers,
            crate::report::query_bioseq::FormatWalk::Live,
            (crate::report::db_subject::FormatAnswers::FIRST, &|_| true),
        )?
    } else {
        crate::report::query_bioseq::per_answer(writers, answers, refusals, walk)?
    };
    let mut reported: Vec<Option<ReportedSubjects>> = std::iter::repeat_with(|| None)
        .take(answers.answers().len())
        .collect();
    for (answer, subjects) in walked {
        reported[answer] = Some(subjects);
    }
    // Each answer's loads, by rank; the ordinal ids of the ranks go with each answer's subjects.
    let mut ordinals = Some(ordinals);
    let last = reported.iter().rposition(Option::is_some);
    for (answer, (subjects, loads)) in reported.iter_mut().zip(loads).enumerate() {
        let Some(subjects) = subjects else {
            continue;
        };
        let known = ordinals.as_ref().expect("the ranks' ordinal ids");
        subjects.loads =
            loads.renamed(|ordinal| known.binary_search(&u32::try_from(ordinal).ok()?).ok());
        subjects.ordinals = if Some(answer) == last {
            ordinals.take().expect("the ranks' ordinal ids")
        } else {
            known.clone()
        };
    }
    Ok(reported)
}

/// What the formats of `output_formats` that `kept` keeps show of a reported sequence with parsed
/// Seq-ids (`parsed_shown` of those formats, with the call's first format `format` and the run's
/// `PRE_FETCH_SEQS_LIMIT` `limit`), with the batches of the call's first format
/// (`call.prefetched`: the formats' batches are the call's, `run_answers`).
fn kept_shown(
    call: ParsedShown,
    output_formats: &[super::report::TblastxOutputFormat],
    kept: &dyn Fn(usize) -> bool,
    (format, limit): (shared::PrefetchFormat, Option<i32>),
) -> ParsedShown {
    let own: Vec<super::report::TblastxOutputFormat> = (output_formats.iter().enumerate())
        .filter(|&(format, _)| kept(format))
        .map(|(_, format)| *format)
        .collect();
    ParsedShown {
        prefetched: call.prefetched,
        ..parsed_shown(&own, format, limit)
    }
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
