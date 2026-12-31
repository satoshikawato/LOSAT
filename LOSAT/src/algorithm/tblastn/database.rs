//! The database path of TBLASTN (`-db NAME`): the search of an NCBI BLAST nucleotide
//! database, as NCBI BLAST+ 2.17.0 `tblastn -db NAME -num_threads 1` searches it
//! (PD-LOSAT-DATABASE-SEARCH, stage DB-5).
//!
//! What differs from the search of a FASTA subject set (`-subject`):
//!
//! - the subjects are the database's sequences, each read where it is searched, as packed
//!   subjects (`TblastnDatabase::x_stream`, `common/x_db_stream.rs`): the preliminary stage translates the stored
//!   2-bit data (makeblastdb's bases for the ambiguous ones, NCBI's preliminary input) and
//!   the traceback and the reports read the stored ambiguity codes; the search's subject
//!   index is the ordinal id;
//! - the set-level numbers come from the index files (`TblastnDatabase::numbers`): the
//!   number of sequences, the total length (an `Int8`) and the shortest length a database
//!   answers (`BLAST_SEQSRC_MINLENGTH`; `SubjectSetNumbers`);
//! - the definition lines of the final hit lists are read after each query batch's search
//!   (`read_titles`), and the reports show the database (`TblastnDatabase::name`,
//!   `pairwise_database`) and the stored titles of the reported sequences only
//!   (`reported_subjects`).
//!
//! The search, the hit lists and the report writers are those of the `-subject` path; the
//! opening of the database, the reader's errors and the rules for the stored titles are
//! shared with BLASTP and BLASTN (`algorithm::common::database`).

use std::collections::BTreeMap;
use std::sync::Arc;

use anyhow::{Context, Result};

use crate::algorithm::common::database::{self as shared, ReportedHeader};
use crate::algorithm::common::held_database::{HeldDatabase, SearchDatabase};
use crate::algorithm::common::x_db_stream::XDbStream;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::db_subject::{HitLoads, ParsedSubject};
use crate::report::pairwise::PairwiseDatabase;
use crate::report::tabular::SubjectFetch;
use crate::seqdb::{SeqDb, SeqType};
use crate::sequence::packed_subject::PackedNucleotide;

use super::stage_d_pipeline::DatabaseNumbers;
use super::stage_d_results::{KappaResultHitList, KappaResultList};

/// The program that LOSAT's refusals name.
const PROGRAM: &str = "TBLASTN";

/// The TBLASTN database of a call (line LIB-SESSION `Held`, `api::held::HeldDatabases`): opened
/// by the call's first search and read by each later one (`TblastnDatabase::open_held`).
pub(crate) type HeldTblastn = HeldDatabase<TblastnDatabase>;

/// The database of a `-db` search: the opened database and its name as NCBI keeps it
/// (`TblastnArgs::database_name`: the `-db` value without white space at its ends).
pub(crate) struct TblastnDatabase {
    pub(crate) db: SeqDb,
    name: Vec<u8>,
    /// The taxonomy database of the run, opened by the XML2 and JSON formats and by the
    /// batches' prefetch of outfmt 0, 5, 6 and 7 (`prefetch_messages`).
    taxdb: shared::TaxdbRun,
    /// The reads where NCBI makes its formatter (`shared::FormatterReads`, `read_at_formatter`):
    /// whether the database has parsed Seq-ids, whose subjects NCBI's prefetch can fail at
    /// (`batch_prefetch`), and the numbers the statistics read (`SeqDb::statistics`: a total
    /// that is not positive reads the length of OID 0 there, line RG T8n).
    formatter_reads: shared::FormatterReads,
}

impl SearchDatabase for TblastnDatabase {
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

    /// The type has no field of its own beside the shared ones.
    fn begin_own_fields(&mut self) {
        let Self {
            db: _,
            name: _,
            taxdb: _,
            formatter_reads: _,
        } = self;
    }
}

impl TblastnDatabase {
    /// The OIDs of the database's ordinal ids, which name the reported sequences without
    /// parsed Seq-ids (`gnl|BL_ORD_ID|n`).
    pub(super) fn oid_map(&self) -> crate::seqdb::OidMap<'_> {
        self.db.oid_map()
    }

    /// Whether a load of a sequence with a positive taxid can write a text or throw in this run
    /// (`shared::TaxdbRun::loads_write_texts`).
    pub(super) fn loads_write_texts(&self) -> bool {
        self.taxdb.loads_write_texts(&self.db)
    }

    /// `-show_gis` for the subjects of the reports (`ParsedSubject::showing_gis`).
    pub(super) fn showing_gis(mut self, show_gis: bool) -> Self {
        self.db.set_reports_show_gis(show_gis);
        self
    }

    /// Whether the search looks its subjects' names up (`shared::TaxdbRun::set_reads_tax_names`).
    pub(super) fn reading_tax_names(mut self, reads_tax_names: bool) -> Self {
        self.taxdb
            .set_reads_tax_names(&mut self.db, reads_tax_names);
        self
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// Sets whether the search's scan of the database stops at the first sequence of negative
    /// length (NCBI's multithreaded DB-split scan, `SeqDb::set_mt_stop_at_negative`).
    pub(super) fn with_mt_stop_at_negative(mut self, stop: bool) -> Self {
        self.db.set_mt_stop_at_negative(stop);
        self
    }

    /// Whether NCBI's formatter keeps its scope across query batches (`SeqDb::set_formatter_keeps_scope`: BLAST XML, outfmt 5).
    pub(super) fn keeping_scope(mut self, keeps: bool, record_keeps: Option<bool>) -> Self {
        self.db.set_formatter_keeps_scope(keeps);
        self.taxdb.set_record_keeps_scope([record_keeps]);
        self.taxdb.set_single_round_scope(true);
        self
    }

    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch
    /// (`shared::TaxdbRun::reset_scope`).
    pub(super) fn reset_scope(&self) {
        self.taxdb.reset_scope();
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:188-194
    /// Opens the database of `-db name` (`algorithm::common::database::open_database`) with the
    /// command line's errors. The total length is NCBI's `Int8`, which the engine holds as such
    /// (`DatabaseNumbers::total_length`) on every target. The formatter's opening of each name and
    /// its reads are made too (`open_at_formatter`, `read_at_formatter`), as a search makes them
    /// before it searches.
    #[cfg(test)]
    pub(super) fn open(name: impl AsRef<[u8]>, settings: &ApplicationSettings) -> Result<Self> {
        let database = Self::open_restricted(
            name.as_ref(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
        )?;
        database.open_at_formatter(None, None, None, &mut std::io::sink())?;
        database.read_at_formatter()?;
        Ok(database)
    }

    /// `open` with the database restricted to the taxid or seqid list `list` of the command
    /// line, and with the id of the database mask `mask` checked (`-db_soft_mask`,
    /// `-db_hard_mask`; series NP, M4b PR 2) (`shared::restrict_database`, whose warnings go to
    /// `diagnostics`). No header is read: the search reads the first headers where NCBI makes its
    /// formatter (`read_at_formatter`).
    pub(super) fn open_restricted(
        name: &[u8],
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    ) -> Result<Self> {
        let db = shared::open_restricted(
            &shared::SearchOpening {
                name,
                seqtype: Self::SEQTYPE,
                settings,
                list,
                mask,
                profiles: crate::seqdb::SearchProfiles::None,
                program: PROGRAM,
                app: PROGRAM,
            },
            None,
            diagnostics,
        )?;
        Ok(Self {
            db,
            name: name.to_vec(),
            taxdb: shared::TaxdbRun::default(),
            formatter_reads: shared::FormatterReads::of(settings),
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:188-194
    /// The database of the search in `held` (line LIB-SESSION `Held`, [`HeldDatabase::open`]): the
    /// one opened by an earlier search of the call, as a fresh opening, else `open_restricted`,
    /// kept in `held` for the later searches. `stream` and `archive` take the opening's writes;
    /// `first_query_ordinal` is the run's place of the search's first query.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn open_held(
        held: &mut HeldTblastn,
        name: &[u8],
        first_query_ordinal: usize,
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
        stream: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> Result<Self> {
        // No opening is made before the search: BLASTN's mixer sizes no batch of this program.
        held.open(
            name,
            first_query_ordinal,
            stream,
            archive,
            |diagnostics, _| Self::open_restricted(name, settings, list, mask, diagnostics),
        )
    }

    /// The reads of the database where NCBI makes its formatter (`shared::FormatterReads::read`:
    /// the check of its Seq-ids; a database with parsed Seq-ids is read, line DBID ID2b): once,
    /// right after the search's check of the XInclude formats (`tblastn_app`: the FASTA query's,
    /// the PSSM's and the library's searches).
    pub(super) fn read_at_formatter(&self) -> Result<()> {
        self.formatter_reads.read(&self.db, PROGRAM)
    }

    /// Whether NCBI's prefetch of a batch can fail at a subject (a database with parsed
    /// Seq-ids, `batch_prefetch`), as read at the formatter (`read_at_formatter`).
    pub(super) fn parsed_seqids(&self) -> bool {
        self.formatter_reads.parsed_seqids()
    }

    /// The `-db` value as NCBI keeps it (outfmt 7's `# Database:` line).
    pub(super) fn name(&self) -> &[u8] {
        &self.name
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:182-187
    /// The numbers of the statistics (`SeqDb::statistics`): the setup's total length and number
    /// of sequences, the Gumbel block's length and `CSeqDB::GetMinLength`; the real numbers, also
    /// with `-dbsize`; as read at the formatter (`read_at_formatter`).
    pub(super) fn numbers(&self) -> DatabaseNumbers {
        let statistics = self.formatter_reads.statistics();
        DatabaseNumbers {
            // The setup's total is not negative (a length of OID 0 where the total is not
            // positive).
            total_length: statistics.setup_total,
            num_seqs: statistics.setup_count,
            gumbel_db_length: statistics.gumbel_db_length,
            engine_db_length: statistics.engine_db_length,
            min_length: statistics.min_length,
            request_count: statistics.request_count,
            average: statistics.average,
        }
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

    /// Whether the first query batch with a valid context fails with NCBI's `Database memory map
    /// file error` (`SeqDb::first_oid_read_fails`: no OID, and statistics that read OID 0).
    pub(super) fn first_oid_read_fails(&self) -> bool {
        self.db.first_oid_read_fails()
    }

    /// What a PSSM search's first read of the database meets (`shared::PsiSearchReadFailure`:
    /// NCBI's `CPsiBlast` gives SeqDB's own error).
    pub(super) fn pssm_search_read_failure(&self) -> Option<shared::PsiSearchReadFailure> {
        shared::PsiSearchReadFailure::of(&self.db)
    }

    /// What the `Database:` lines of the pairwise report show
    /// (`algorithm::common::database::pairwise_database`).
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

    /// The formatter's opening of each name of the database, with the database masking `option`
    /// (`shared::open_names_at_formatter`; line D35-E1 step 3b): its warnings and lines go to
    /// `diagnostics` (as messages of the archive `archive`), and the masking's program options to
    /// `archive` and `strategy`. Every search of the database makes it, masked or not, before it
    /// asks for the names' records (`pairwise_database`).
    pub(super) fn open_at_formatter(
        &self,
        option: Option<&crate::blastinput::db_mask::DbMaskOption>,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<Option<crate::blastinput::db_mask::ResolvedMask>> {
        shared::open_names_at_formatter(
            &self.db,
            &self.name,
            option,
            PROGRAM,
            PROGRAM.to_ascii_lowercase().as_str(),
            archive,
            strategy,
            diagnostics,
        )
    }

    /// LOSAT's refusals of the search masked with `mask` (`ResolvedMask::check_losat_limits`)
    /// for word size `word`, two-hit window `window` (0 for one-hit), and whether the lookup table
    /// can hold a word with residue 0 (`zero_words`).
    pub(super) fn check_mask_limits(
        &self,
        mask: &crate::blastinput::db_mask::ResolvedMask,
        word: i32,
        window: i32,
        zero_words: bool,
    ) -> Result<()> {
        mask.check_losat_limits(
            &self.db,
            PROGRAM,
            crate::blastinput::db_mask::HardScan::Translated {
                word,
                window,
                zero_words,
            },
        )
    }

    /// The Blast-def-line taxid of each reported sequence by rank and what the taxonomy
    /// database says about it, for the XML2 and JSON formats
    /// (`algorithm::common::database::read_reported_taxonomy`, with the definition lines of the
    /// sequences with parsed Seq-ids); the sequences of `hitlists` with HSPs are the reported
    /// ones (their subject index is the rank, `reported_subjects`). The texts of the loads are the batches' prefetches' or reads', modelled before this call.
    pub(super) fn read_taxids(
        &self,
        reported: &ReportedSubjects,
        hitlists: &[KappaResultHitList],
    ) -> Result<XmlTaxa> {
        let ranks: std::collections::BTreeSet<usize> = reported_ranks(hitlists).collect();
        let (taxids, taxonomy, parsed_taxonomy, notes) = shared::read_reported_taxonomy(
            &self.db,
            &self.taxdb,
            &reported.ordinals,
            &ranks,
            &reported.parsed,
            (PROGRAM, true),
        )?;
        Ok(XmlTaxa {
            taxids,
            taxonomy,
            parsed_taxonomy,
            notes,
        })
    }

    /// The taxonomy of the tabular fields (`staxid`, `staxids`) of the reported sequences, by
    /// rank, for the sequences of `hitlists` with HSPs (their subject index is the rank,
    /// `reported_subjects`; `algorithm::common::tabular::tabular_taxonomy`). A header that does not decode is
    /// refused before the report.
    pub(super) fn tabular_taxonomy(
        &self,
        reported: &ReportedSubjects,
        hitlists: &[KappaResultHitList],
    ) -> Result<Vec<crate::report::tabular::TabularTaxonomy>> {
        crate::algorithm::common::tabular::tabular_taxonomy(
            &self.db,
            &reported.ordinals,
            &reported.parsed,
            hitlists
                .iter()
                .flat_map(KappaResultHitList::lists)
                .filter(|list| !list.hsps.hsps.is_empty())
                .map(|list| list.oid as usize),
            &HitLoads::default(),
            PROGRAM,
        )
    }

    /// Whether `taxdb.bti` is on the search path, asked once for the run
    /// (`shared::TaxdbRun::found`): the batches' prefetch reads the taxonomy database only then
    /// (`prefetch_messages`).
    pub(super) fn taxdb_found(&self) -> bool {
        self.taxdb.found(&self.db)
    }

    /// The names of the taxonomy database that the rows of `spec` look up for the subjects
    /// `taxonomy` (`shared::tabular_names`).
    pub(super) fn tabular_names(
        &self,
        spec: &crate::report::tabular::TabularSpec,
        taxonomy: &[crate::report::tabular::TabularTaxonomy],
    ) -> Result<Option<crate::report::tabular::TabularNames>> {
        shared::tabular_names(&self.db, &self.taxdb, spec, taxonomy, PROGRAM)
    }

    /// The open of the taxonomy database by the rows `rows` of the final hit lists `hitlists`
    /// (subjects named by rank, `reported_subjects`) after their batch's prefetch
    /// (`shared::RowLookups::open_after_prefetch`).
    pub(super) fn open_for_rows(
        &self,
        reported: &ReportedSubjects,
        hitlists: &[KappaResultHitList],
        rows: shared::RowLookups,
    ) -> Result<()> {
        let subjects = reported_ranks(hitlists)
            .map(|rank| (reported.ordinals[rank], reported.parsed_subject(rank)))
            .collect();
        rows.open_after_prefetch(&self.db, &self.taxdb, subjects, PROGRAM)
    }

    /// NCBI's messages about the taxonomy database when the query batch whose final hit lists
    /// are `hitlists` (subjects named by rank, `reported_subjects`) prefetches the subjects it
    /// reports (`shared::prefetch_messages`): the sequences with HSPs in them, the ones
    /// `read_taxids` reads, with the definition lines of those with parsed Seq-ids; where a
    /// query's report fetches them (`PRE_FETCH_SEQS_LIMIT`), those with an HSP whose row reads
    /// them (`rows`, by the engine's identities). Empty, and nothing read, without `taxdb.bti` on
    /// the search path. A taxonomy database that LOSAT cannot read as NCBI does, and a header
    /// whose taxid does not decode, are refused.
    pub(super) fn prefetch_messages(
        &self,
        reported: &ReportedSubjects,
        hitlists: &[KappaResultHitList],
        rows: SubjectFetch,
    ) -> Result<Vec<u8>> {
        let subjects = hitlists
            .iter()
            .flat_map(KappaResultHitList::lists)
            .filter(|list| reads_subject(list, rows))
            // Not a subject that no report reaches after one whose load throws
            // (`HitLoads::reached`).
            .map(|list| {
                let rank = list.oid as usize;
                (reported.ordinals[rank], reported.parsed_subject(rank))
            });
        shared::prefetch_messages(&self.db, &self.taxdb, subjects, PROGRAM)
    }

    /// [`Self::prefetch_messages`] by subject (`shared::subject_read_texts`): the text of the
    /// first read of each subject that writes one, with its rank, where a query's report reads
    /// its subjects one by one: in the order of the hit lists, or, for the pairwise report
    /// (`pairwise`: how it reads them), those that it shows in the order that it reads them
    /// (`pairwise_read_order`, `PairwiseReads::subjects`).
    pub(super) fn subject_read_texts(
        &self,
        reported: &ReportedSubjects,
        hitlists: &[KappaResultHitList],
        rows: SubjectFetch,
        row_lookups: shared::RowLookups,
        pairwise: Option<crate::report::pairwise::PairwiseReading>,
        joins_copies: bool,
    ) -> Result<crate::report::query_warnings::QueryReads> {
        let lists = hitlists
            .iter()
            .flat_map(KappaResultHitList::lists)
            .filter(|list| reads_subject(list, rows));
        let ranks: Vec<usize> = match pairwise {
            Some(reading) => pairwise_read_order(
                lists,
                |rank| Ok(reported.lengths[rank]),
                |rank| reported.parsed.get(rank).and_then(Option::as_deref),
                reading,
            )?
            .subjects(),
            None => shared::one_by_one_query_reads(
                lists.map(|list| list.oid as usize),
                |rank| reported.parsed_subject(rank),
                HitLoads::default().merged(),
                joins_copies,
                false,
            ),
        };
        let subjects = ranks.into_iter().map(|rank| {
            (
                rank as u32,
                reported.ordinals[rank],
                reported.parsed_subject(rank),
            )
        });
        // A subject that the scope finds as a query is read as the others: the reports write the
        // found query only where that read writes no text (`SeenRun::loads_found` of
        // `report::query_bioseq::check`, line RG item X7-3), so none is left out here.
        shared::subject_read_texts(
            &self.db,
            &self.taxdb,
            subjects,
            (row_lookups, &|_| false),
            PROGRAM,
        )
    }

    /// The sequences that the prefetch of a query batch whose final hit lists are `hitlists`
    /// (subjects named by rank, `reported_subjects`) reads: those with HSPs in them (the protein
    /// query has no strand).
    fn prefetch_subjects<'s>(
        reported: &'s ReportedSubjects,
        hitlists: &'s [KappaResultHitList],
    ) -> impl Iterator<Item = shared::PrefetchSubject<'s>> + 's {
        reported_ranks(hitlists).map(|rank| {
            shared::PrefetchSubject::unflipped(
                reported.ordinals[rank],
                reported.parsed_subject(rank),
            )
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1111-1141
    /// NCBI's prefetch of the query batch whose final hit lists are `hitlists` (subjects named by
    /// rank, `reported_subjects`) on standard error (`shared::batch_prefetch`): the taxonomy
    /// texts of the sequences with HSPs in them, and the warning `Error pre-fetching sequence data`
    /// where a file of the taxonomy database cannot be read. NCBI writes that warning also where
    /// its lookup of a hit's Seq-id throws or finds no sequence; every hit here is read by its place
    /// in the database (`shared::read_own_header`), so no sequence is missing and nothing is
    /// written of one.
    pub(super) fn batch_prefetch(
        &self,
        reported: &ReportedSubjects,
        hitlists: &[KappaResultHitList],
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        shared::batch_prefetch(
            &self.db,
            &self.taxdb,
            std::iter::empty::<(usize, shared::PrefetchSubject<'_>)>(),
            Self::prefetch_subjects(reported, hitlists),
            PROGRAM,
            queries,
        )
    }

    /// Whether a reader met a reported sequence whose Seq-align id's lookup reads a header with a
    /// UTF8String where a VisibleString is expected (`SeqDb::scope_utf8_seen`): the loads of the
    /// reports' reads are modelled for its warning also without `taxdb.bti`.
    pub(super) fn scope_utf8_seen(&self) -> bool {
        self.db.scope_utf8_seen()
    }

    /// The database read where it is searched by `threads` threads, after the checks of
    /// `common::database::x_check_nucleotide_stores` (`common/x_db_stream.rs`).
    pub(super) fn x_stream(
        &self,
        threads: usize,
        mask: Option<&crate::blastinput::db_mask::ResolvedMask>,
    ) -> Result<XDbStream<'_>> {
        Ok(XDbStream::new(&self.db, threads, PROGRAM)?
            .with_mask(crate::algorithm::common::db_mask_search::SearchMask::of(
                mask,
            ))
            .with_hard_starts(mask.and_then(|m| m.translated_starts().cloned())))
    }
}

/// NCBI's posts of each read of a reported sequence's definition line by the rows or the pairwise
/// report (`shared::title_decodes`), by rank (the key of TBLASTN's report writers), of the
/// subjects of `reported` in `database`, made where the database has a title that posts; each
/// reader asks whether its read posts (`TabularWriter::title_posts`, `QueryWarnings::title_read`).
/// Empty without either.
pub(super) fn title_decodes(
    database: Option<&TblastnDatabase>,
    reported: Option<&ReportedSubjects>,
) -> crate::report::query_warnings::TitleDecodes {
    match (database, reported) {
        (Some(database), Some(reported)) => {
            shared::title_decodes(&database.db, &reported.ordinals, PROGRAM)
        }
        _ => Default::default(),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904
/// Whether the rows of the hit list `list` read its subject (`rows`, by each HSP's engine
/// identities, the Seq-align's `num_ident`): for `SubjectFetch::Every` a list with HSPs.
pub(super) fn reads_subject(list: &KappaResultList, rows: SubjectFetch) -> bool {
    match rows {
        SubjectFetch::Every => !list.hsps.hsps.is_empty(),
        SubjectFetch::Never | SubjectFetch::WithIdentities => list
            .payloads
            .iter()
            .any(|payload| rows.reads(payload.identities())),
    }
}

/// The headers of the database sequences that the final hit lists of the query batches searched
/// so far name, by ordinal id (`read_titles`): the stored title, or the definition lines of a
/// sequence with parsed Seq-ids.
pub(super) type DatabaseTitles = BTreeMap<u32, ReportedHeader>;

/// NCBI's fetches with `check_oid_exclusion` of the redo and the traceback of a search of
/// `database` (`shared::FetchExcluded`; `None` where they exclude nothing): the subjects they
/// exclude leave the preliminary hit lists (`LocalStageDProfile::fetch_excluded`).
pub(super) fn fetch_excluded(database: &TblastnDatabase) -> Option<shared::FetchExcluded<'_>> {
    shared::FetchExcluded::of(&database.db)
}

/// A TBLASTN call's reads of header records: NCBI's fetches with `check_oid_exclusion` of the
/// redo and the traceback of its batches (`excluded`, [`fetch_excluded`]), with the note of each
/// batch's first fetch that read a header with a UTF8String where a VisibleString is expected, by
/// the batch's first query (`notes`: the batches may be searched side by side), then the reads of
/// each batch's Seq-aligns and reported sequences (`titles`), whose first such read is the call's
/// (`utf8`, `shared::CallUtf8`: its warning, the model of the loads after it).
pub(super) struct CallReads<'a> {
    database: Option<&'a TblastnDatabase>,
    excluded: Option<shared::FetchExcluded<'a>>,
    notes: BTreeMap<usize, crate::seqdb::Utf8Reads>,
    utf8: shared::CallUtf8,
    /// NCBI's posts of the titles that each batch's Seq-aligns read, then those of its
    /// prefetch's loads, by the batch's first query (`shared::batch_title_posts_before_loads`,
    /// `take_title_posts`; a batch whose prefetch stops, `stop_titles`), or LOSAT's refusal of
    /// those posts, held as they are: the search reads the titles of every batch before the
    /// prefetches and reports, and NCBI never reaches a batch after one whose prefetch stops or
    /// after a report whose load ends the run.
    titled: std::sync::Mutex<Vec<(usize, Result<shared::TitlePosts>)>>,
    /// Those of the failed batch, by its first query, which its Seq-aligns read before the
    /// failure (`ErrorAfterBatchReports::title_posts`, `write_failed`), all of them where its
    /// prefetch stops (`stop_titles`), or all of them and its loads' where it fails after they
    /// were read (`fail_titles`); or LOSAT's refusal of the failed batch's title reads or of
    /// their posts (`titles`, `fail_titles`), held as `titled` holds a batch's: raised where the
    /// run reaches the batch (`take_title_posts`).
    failed_titled: std::sync::Mutex<Option<(usize, Result<crate::report::diag_log::Posts>)>>,
    /// The run's prefetch, with what the call's reports read of the subjects (`titles`).
    prefetch: RunPrefetch,
    /// Whether the search is gapped, for a batch's Seq-aligns ([`seq_aligns_of`], `titles`).
    gapped: bool,
    /// The check of each batch's prefetch loads among the posts of its titles, by the batch's
    /// first query (`shared::TitleLoads`, `titles`), asked as the batch's prefetch begins
    /// (`ask_title_loads`).
    title_loads: std::sync::Mutex<Vec<(usize, shared::TitleLoads)>>,
}

impl<'a> CallReads<'a> {
    /// The reads of a call of `database` (`None`: the subjects are records) whose batches
    /// `batches` makes (each with its searched queries), whose reports read the subjects'
    /// titles as the run's prefetch `prefetch` shows them (`ParsedShown::titles`), of a `gapped`
    /// search or an ungapped one.
    pub(super) fn of(
        database: Option<&'a TblastnDatabase>,
        (prefetch, gapped): (RunPrefetch, bool),
        batches: impl FnOnce() -> Vec<crate::blastinput::seq_range::RangedBatch>,
    ) -> Self {
        let excluded = database.and_then(fetch_excluded);
        let notes = match excluded {
            Some(_) => batches()
                .into_iter()
                .map(|batch| (batch.searched.start, Default::default()))
                .collect(),
            None => Default::default(),
        };
        Self {
            database,
            excluded,
            notes,
            utf8: shared::CallUtf8::default(),
            titled: Default::default(),
            failed_titled: Default::default(),
            prefetch,
            gapped,
            title_loads: Default::default(),
        }
    }

    /// NCBI's posts of the titles that the batches' Seq-aligns read (`titles`), each with the
    /// batch's first query: they follow the batch's request posts and its warning of a UTF8String
    /// header, before its prefetch (`query_warnings::query_posts`, before the prefetches' posts).
    /// LOSAT's refusal of a batch's posts, or of its loads' (`shared::TitlePosts`), where the run
    /// reaches the batch (by its first query, `reached`): the batches that NCBI never reaches,
    /// after the failed one or after the report whose load ended the run, post nothing and refuse
    /// nothing (line RG-XT unit U10, review RV-L2RF1 F1); then LOSAT's refusal of the failed
    /// batch's title reads or posts (`titles`), where the run reaches it (an earlier batch that
    /// fails or stops, or a load that ends the run before it, drops it).
    pub(super) fn take_title_posts(
        &self,
        reached: impl Fn(usize) -> bool,
    ) -> Result<Vec<(usize, crate::report::diag_log::Posts)>> {
        let posts = std::mem::take(
            &mut *self
                .titled
                .lock()
                .expect("the title posts are not poisoned"),
        )
        .into_iter()
        .filter(|(first, _)| reached(*first))
        .map(|(first, posts)| Ok((first, posts?.joined()?)))
        .collect::<Result<Vec<_>>>()?;
        let mut failed_titled = self
            .failed_titled
            .lock()
            .expect("the title posts are not poisoned");
        match failed_titled.take() {
            Some((first, Err(refusal))) if reached(first) => Err(refusal),
            kept => {
                *failed_titled = kept;
                Ok(posts)
            }
        }
    }

    /// The batch of the queries from `failed` (its first query; `None`: no batch of the run
    /// failed) failed after its Seq-aligns read their titles (the crash of its loads or of a
    /// title's source, LOSAT's held refusal, the prefetch environment's error): the posts of those
    /// titles and of its loads are the failed batch's, written with its messages before its error
    /// (`write_failed`, the search's `failed_batch_end`), as NCBI makes them after the reports of
    /// the batches before, and LOSAT's refusal of them is the failed batch's (raised where the run
    /// reaches it, `take_title_posts`, which the search asks after this). (They went after the
    /// last reported query's posts, where the BLAST archive of a call of several formats saved
    /// them as the messages of its last batch's archive, which the archive alone does not: line
    /// RG-XT X7-2h unit U1b, the archive's run alone after a crash of another format's loads.) A
    /// batch whose prefetch stopped holds its posts there already (`stop_titles`).
    /// Returns `failed`.
    pub(super) fn fail_titles(&self, failed: Option<usize>) -> Option<usize> {
        let first = failed?;
        let mut titled = self
            .titled
            .lock()
            .expect("the title posts are not poisoned");
        if let Some(index) = titled.iter().position(|(at, _)| *at == first) {
            let posts = titled.remove(index).1.and_then(shared::TitlePosts::joined);
            *self
                .failed_titled
                .lock()
                .expect("the title posts are not poisoned") = Some((first, posts));
        }
        failed
    }

    /// The prefetch of the batch of the queries `span` stops: the posts of the titles that its
    /// Seq-aligns read are the failed batch's (`write_failed`), without those of its prefetch's
    /// loads, which come after the stop, with their refusal (`shared::TitlePosts`). LOSAT's
    /// refusal of the Seq-aligns' posts is the batch's.
    #[cold]
    pub(super) fn stop_titles(&self, span: &std::ops::Range<usize>) -> Result<()> {
        let mut titled = self
            .titled
            .lock()
            .expect("the title posts are not poisoned");
        let posts = match titled.iter().position(|(first, _)| *first == span.start) {
            Some(index) => titled.swap_remove(index).1?.seq_aligns,
            None => Default::default(),
        };
        *self
            .failed_titled
            .lock()
            .expect("the title posts are not poisoned") = Some((span.start, Ok(posts)));
        Ok(())
    }

    /// The fetches of the batch of the queries `range` (`stage_d_pipeline::BatchFetches`).
    pub(super) fn of_batch(
        &self,
        range: &std::ops::Range<usize>,
    ) -> Option<super::stage_d_pipeline::BatchFetches<'_>> {
        self.excluded
            .as_ref()
            .map(|excluded| super::stage_d_pipeline::BatchFetches {
                excluded,
                utf8: self.notes.get(&range.start),
            })
    }

    /// The batch of the queries `range` failed after its fetches with `check_oid_exclusion`
    /// (a failed Smith-Waterman redo of the batch's last match, `stage_d_pipeline::note_redo_fetched`):
    /// the first of them that read a header with a UTF8String where a VisibleString is expected is
    /// the call's read of this batch, where none came before, so that its warning comes before the
    /// batch's error (`write_failed`).
    pub(super) fn fetched_before_failure(&self, range: &std::ops::Range<usize>) {
        let Some(database) = self.database else {
            return;
        };
        let Some(note) = self
            .notes
            .get(&range.start)
            .and_then(crate::seqdb::Utf8Reads::take)
        else {
            return;
        };
        let read = database
            .db
            .utf8_string_path_at(note.at)
            .map(|path| shared::Utf8Read {
                query: range.start,
                path,
            });
        self.utf8.note(range.start, read.as_ref());
    }

    /// `-db`: the definition lines of the final hit lists `hitlists` of the batch of the queries
    /// `range`, read where NCBI makes the batch's Seq-aligns ([`read_titles`], after the batch's
    /// fetches and Seq-aligns that read a UTF8String header, [`drop_unaligned`]), into `titles`;
    /// the first read of such a header is the call's where none came before (`utf8`).
    /// `Some(error)`: NCBI's reader error (a header file that NCBI cannot read), which fails this
    /// batch after the reports of the batches before, or LOSAT's refusal of the batch's title
    /// reads, which fails it too: the search reads the titles of every batch before the
    /// prefetches and reports, and NCBI never reaches a batch after one whose prefetch stops or
    /// after a report whose load ends the run, so LOSAT's refusals of the batch's reads, or of the
    /// posts before NCBI's error, are held (`failed_titled`) and raised where the run reaches the
    /// batch (`take_title_posts`; line RG-XT unit U10, review RV-L2RF1 F1's form). `None` without a
    /// database. `records`: the run's records of its reported sequences (`shared::OwnRecords`).
    pub(super) fn titles(
        &self,
        hitlists: &mut [KappaResultHitList],
        range: &std::ops::Range<usize>,
        (titles, records): (&mut DatabaseTitles, &mut shared::OwnRecords),
    ) -> Option<anyhow::Error> {
        let database = self.database?;
        let fetched = self
            .notes
            .get(&range.start)
            .and_then(crate::seqdb::Utf8Reads::take)
            .map(|note| note.at);
        let aligned = drop_unaligned(database, hitlists);
        let earlier = shared::EarlierUtf8::of_batch(range.start, fetched, aligned);
        let mut subjects = shared::BatchSubjects::default();
        let read = read_titles(
            database,
            hitlists,
            range.start,
            earlier,
            (titles, records, &mut subjects),
        );
        self.utf8.note(
            range.start,
            shared::Utf8Read::of_read(&read, Option::as_ref),
        );
        // Whether this batch posts the call's warning of a UTF8String header (a batch before may
        // have read it).
        let utf8 = self.utf8.of_batch(range.start);
        let hitlists = &*hitlists;
        // NCBI's posts of the titles that the batch's Seq-aligns read, in `read_titles`' order.
        let aligned = hitlists
            .iter()
            .flat_map(KappaResultHitList::lists)
            .filter_map(|list| u32::try_from(list.oid).ok());
        match read {
            Ok(_) => {
                // The search reads the titles of every batch before any prefetch (TBLASTN's
                // reports follow the call's searches), so the check of the batch's prefetch loads
                // waits for the batch's prefetch (`ask_title_loads`), and LOSAT's refusals of the
                // batch's posts wait for the run to reach the batch (`take_title_posts`,
                // `stop_titles`).
                let (posts, loads) = match shared::batch_title_posts_before_loads(
                    &database.db,
                    aligned,
                    utf8,
                    (
                        self.prefetch.shown.titles,
                        subjects.listed(),
                        // A load reads the subject itself (`shared::read_own_header`).
                        shared::ParsedOf::NONE,
                    ),
                    PROGRAM,
                ) {
                    Ok((posts, loads)) => (Ok(posts), loads),
                    Err(refusal) => (Err(refusal), None),
                };
                if !posts.as_ref().is_ok_and(|posts| {
                    posts.seq_aligns.is_empty()
                        && posts.loads.as_ref().is_ok_and(|loads| loads.is_empty())
                }) {
                    self.titled
                        .lock()
                        .expect("the title posts are not poisoned")
                        .push((range.start, posts));
                }
                if let Some(loads) = loads {
                    self.title_loads
                        .lock()
                        .expect("the title loads are not poisoned")
                        .push((range.start, loads));
                }
                None
            }
            Err(error) => {
                let (posts, error) =
                    match crate::blastinput::app::ErrorAfterBatchReports::after_seq_aligns(
                        error, aligned,
                    )
                    .downcast::<crate::blastinput::app::ErrorAfterBatchReports>()
                    {
                        Ok(failure) => (
                            failure.title_posts(&database.db, utf8, PROGRAM),
                            failure.error,
                        ),
                        Err(refusal) => (Err(refusal), held_title_refusal()),
                    };
                *self
                    .failed_titled
                    .lock()
                    .expect("the title posts are not poisoned") = Some((range.start, posts));
                Some(error)
            }
        }
    }

    /// LOSAT's refusal where a load of the prefetch of the batch of the queries `span` writes a
    /// text of the run's taxonomy database among the posts of the titles that its Seq-aligns read
    /// (`shared::TitleLoads::ask`, `titles`), asked as that prefetch begins: the run's record of
    /// its lookups then holds those of the batches before, whose prefetches and reports LOSAT
    /// models first, as NCBI makes them before it searches the batch
    /// (`shared::PrefetchLookups::now`; line RG-KB item 9b-3).
    pub(super) fn ask_title_loads(&self, span: &std::ops::Range<usize>) -> Result<()> {
        let Some(database) = self.database else {
            return Ok(());
        };
        let loads = {
            let mut checks = self
                .title_loads
                .lock()
                .expect("the title loads are not poisoned");
            match checks.iter().position(|(first, _)| *first == span.start) {
                Some(index) => checks.swap_remove(index).1,
                None => return Ok(()),
            }
        };
        loads.ask(
            &database.db,
            shared::PrefetchLookups::now(&database.taxdb),
            PROGRAM,
        )
    }

    /// `shared::CallUtf8::reach` before the model of the loads of the batch of the queries `span`.
    pub(super) fn reach(&self, span: &std::ops::Range<usize>) {
        if let Some(database) = self.database {
            self.utf8.reach(span, &database.db);
        }
    }

    /// NCBI's warning of the call's first read of a UTF8String header among its batches' own in
    /// the first query of the batch that read it, a reported one (of the `reported` queries), with
    /// the posts that follow the reader's messages of the batch (`query_warnings::query_posts`),
    /// where the run has not posted it (a load of the model of the loads may have,
    /// `shared::load_read_texts`: then for the BLAST archive alone, where its run makes the read
    /// and not that load, of `archive_prefetches`, `shared::CallUtf8::post`).
    pub(super) fn header_read(
        &self,
        reported: usize,
        archive_prefetches: bool,
    ) -> Option<(usize, crate::report::diag_log::Posts)> {
        self.utf8.post(
            self.database.map(|database| &database.db),
            Some(PROGRAM_NAME),
            reported,
            archive_prefetches,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    /// Writes to `diagnostics` (and the archive's messages), after the failed batch's reader
    /// messages and request posts: the lines of the database's OID list where the batch of the
    /// queries `range` built it before its failure, at its search's first request of OIDs
    /// (`tblastn_app::request_search_oids`) or at a read of a header
    /// (`common::database::failed_search_posts`; none for a set-up error; probes of line DBID
    /// dlz-alias-sl); NCBI's warning of that read where the batch made it with its Seq-aligns,
    /// before the failure; then the posts of the titles that those Seq-aligns read before the
    /// failure (`titles`).
    pub(super) fn write_failed(
        &self,
        range: &std::ops::Range<usize>,
        diagnostics: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> Result<()> {
        let db = self.database.map(|database| &database.db);
        if let Some(db) = db {
            crate::algorithm::common::database::failed_search_posts(db)
                .write(diagnostics, archive)?;
        }
        // tblastn writes its archive without calling the prefetch (`PrefetchFormat::reads_at`).
        if let Some(posts) = self
            .utf8
            .failed_post(db, Some(PROGRAM_NAME), range.start, false)
        {
            posts.write(diagnostics, archive)?;
        }
        if let Some((_, Ok(posts))) = self
            .failed_titled
            .lock()
            .expect("the title posts are not poisoned")
            .as_ref()
            .filter(|(first, _)| *first == range.start)
        {
            posts.write(diagnostics, archive)?;
        }
        Ok(())
    }
}

/// The error of a batch whose title reads LOSAT refuses (`CallReads::titles`): it fails the batch,
/// and the refusal itself, held, is raised before it where the run reaches the batch
/// (`CallReads::take_title_posts`), so this text is never written.
#[cold]
#[inline(never)]
fn held_title_refusal() -> anyhow::Error {
    anyhow::anyhow!(
        "LOSAT refuses the title reads of the query batch (its refusal is raised where the run reaches the batch)"
    )
}

/// The post prefix of TBLASTN's warnings (`[tblastn]`).
const PROGRAM_NAME: &str = "tblastn";

/// The final hit lists `hitlists` of a query batch without the sequences that NCBI makes no
/// Seq-align of (`shared::SeqAligned`): after their cut to the hit list size, before
/// `read_titles`.
pub(super) fn drop_unaligned(
    database: &TblastnDatabase,
    hitlists: &mut [KappaResultHitList],
) -> Option<crate::seqdb::SeqLocation> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2650-2664
    // The redo, the traceback or (`-ungapped`) the ungapped re-evaluation fetched every subject
    // with `check_oid_exclusion` (`fetch_excluded`).
    let mut aligned = shared::SeqAligned::of(&database.db, true)?;
    let ordinal = |list: &KappaResultList| u32::try_from(list.oid).ok();
    aligned.read_in_file_order(hitlists.iter().map(KappaResultHitList::lists), ordinal);
    for hitlist in hitlists {
        hitlist.with_lists_mut(|lists| aligned.retain(lists, ordinal));
    }
    aligned.first_utf8()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
/// Reads the definition lines of the sequences that the final hit lists `hitlists` of a
/// query batch name (their subject index is the ordinal id), in NCBI's order (query by query,
/// in hit-list order) into `titles` (`common::database::read_own_header`, with the run's `records`); `first_query` is the
/// index of the batch's first query. A reader error of NCBI's own is an `ErrorAfterBatchReports` (it
/// fails the batch); LOSAT's refusals are errors of their own. The first read of a record with a
/// UTF8String where a VisibleString is expected (`shared::HeaderReader::first_utf8`) is returned:
/// NCBI posts its warning there. The batch's `subjects` with a Seq-align are listed, each once
/// (`shared::BatchSubjects`, for its prefetch; a subject whose HSPs all have score 0 is read here
/// and has none).
pub(super) fn read_titles(
    database: &TblastnDatabase,
    hitlists: &[KappaResultHitList],
    first_query: usize,
    earlier: shared::EarlierUtf8,
    (titles, records, subjects): (
        &mut DatabaseTitles,
        &mut shared::OwnRecords,
        &mut shared::BatchSubjects,
    ),
) -> Result<Option<shared::Utf8Read>> {
    let headers = shared::HeaderReader::new(&database.db, database.taxdb.unrecorded_calls());
    headers.note_earlier(earlier);
    for (index, hitlist) in hitlists.iter().enumerate() {
        for list in hitlist.lists() {
            let ordinal = u32::try_from(list.oid).context("negative TBLASTN subject OID")?;
            if !subjects.unlisted_read(ordinal, || list.has_seqalign())
                || titles.contains_key(&ordinal)
            {
                continue;
            }
            let title = shared::read_own_header(
                &headers,
                (titles, records),
                ordinal,
                first_query + index,
                PROGRAM,
            )?;
            titles.insert(ordinal, title);
        }
    }
    Ok(headers.first_utf8())
}

/// What the XML2 and JSON formats show of a database sequence beyond its title: its
/// Blast-def-line taxid and the taxonomy database's answer, by rank (empty for the other
/// formats and for `-subject`: every taxid is then 0), and NCBI's messages about the taxonomy
/// database, which are written at the first `Hit` that needs them.
#[derive(Default)]
pub(super) struct XmlTaxa {
    pub(super) taxids: Vec<i32>,
    pub(super) taxonomy: Vec<crate::report::blast_xml::HitTaxonomy>,
    /// What the taxonomy database says about the taxid of each definition line of a sequence
    /// with parsed Seq-ids, by rank (empty as `taxonomy`).
    pub(super) parsed_taxonomy: Vec<Vec<crate::report::blast_xml::HitTaxonomy>>,
    pub(super) notes: shared::TaxdbNotes,
}

/// The database sequences that the reports show, by rank (`reported_subjects`).
pub(super) struct ReportedSubjects {
    /// The ordinal id of each rank, ascending.
    pub(super) ordinals: Vec<u32>,
    /// The record of each rank: the id `gnl|BL_ORD_ID|n` and the stored title (a sequence with
    /// parsed Seq-ids: the title of its first definition line), no letters.
    pub(super) records: Vec<FastaRecord>,
    /// The number of bases of each rank.
    pub(super) lengths: Vec<usize>,
    /// The packed subject of each rank (its letters for the reports, as NCBI's data loader gives
    /// them: `XDbStream::loader_of`); empty when no report reads them.
    pub(super) stores: Vec<PackedNucleotide>,
    /// Whether a report reads the letters of the subjects (`stage_e_report::reads_subject_letters`).
    pub(super) letters: bool,
    /// The sequences with parsed Seq-ids by rank (empty when none is reported): their ids and
    /// titles come from their definition lines (`report::db_subject`).
    pub(super) parsed: Vec<Option<Arc<ParsedSubject>>>,
    /// The sources from which NCBI makes the empty stored titles of the others, by rank
    /// (`shared::StoredTitle::source`; empty when none has one).
    pub(super) sources: Vec<crate::report::defline::SourceTaxname>,
    /// Whether the batch of each query prefetches, and whether its prefetch fails
    /// (`shared::BatchPrefetch::at` at the run's limit, `RunPrefetch`; the one producer, by the
    /// call's query index): the batch loop's reads of a batch whose reports load one by one
    /// (`BatchPrefetch::loads_one_by_one`) take it.
    pub(super) prefetch: shared::BatchPrefetch,
}

impl ReportedSubjects {
    /// The sequence of rank `rank` when it has parsed Seq-ids.
    pub(super) fn parsed_subject(&self, rank: usize) -> Option<&ParsedSubject> {
        self.parsed.get(rank).and_then(Option::as_deref)
    }

    /// The reported sequences as the library's records name them (`shared::library_subjects`).
    pub(super) fn library_subjects(
        &self,
        database: &TblastnDatabase,
    ) -> Result<Vec<crate::api::local_blast::ReportedSubject>> {
        shared::library_subjects(
            &database.db,
            &self.records,
            &self.ordinals,
            &self.parsed,
            &self.sources,
            PROGRAM,
        )
    }

    /// The subjects as the reports read them, by rank: their stores, or where no report reads
    /// their letters their lengths.
    pub(super) fn letters(&self) -> super::x_subject_store::SubjectLetters<'_> {
        use super::x_subject_store::SubjectLetters;
        if self.letters {
            SubjectLetters::Packed(&self.stores)
        } else {
            SubjectLetters::Lengths(&self.lengths)
        }
    }

}

/// The queries of the batch of the searched query `start` for its prefetch, with the batch's number
/// in the run (`reported`).
pub(super) fn prefetch_queries(
    reported: Option<&ReportedSubjects>,
    start: usize,
) -> shared::PrefetchQueries<'static> {
    let batch = reported.and_then(|reported| reported.prefetch.report_read(start, 0).batch);
    shared::PrefetchQueries::without_queries(start, batch)
}

/// The ranks of the reported sequences of the final hit lists `hitlists` (their subject index is
/// the rank, `reported_subjects`): those with HSPs.
fn reported_ranks(hitlists: &[KappaResultHitList]) -> impl Iterator<Item = usize> + '_ {
    hitlists
        .iter()
        .flat_map(KappaResultHitList::lists)
        .filter(|list| !list.hsps.hsps.is_empty())
        .map(|list| list.oid as usize)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1169
/// The first of the query batches `batches` (the searched queries of each) of the final hit lists
/// `hitlists` (subjects named by ordinal id, before `reported_subjects`) whose reports `reading`
/// show the title that NCBI makes from the source of a reported sequence whose taxid's lookup
/// reads a record of an empty `taxdb.btd` (`titles`, `SourceTaxname::NullMapped`): without parsed
/// Seq-ids, outfmt 0 to 4 (`StoredTitle::check_shown_source` in `reported_subjects`) and the
/// tabular ids of a format whose rows read the subject (`shared::tabular_subject_id` in
/// `stage_e_report::render`); with parsed Seq-ids, outfmt 0 to 4, where `reported_subjects`'s
/// check of the run cut after that batch refuses the sequence for it (`cut_check`: a load that does
/// not throw and a scope that finds the Bioseq, `shared::check_pairwise_parsed`; line DBID rf-2).
/// NCBI crashes at that sequence's load, which the batch's prefetch, or where it is off its
/// report, makes, after the reports of the batches before. So the batch fails with the refusal of
/// the load of its first such sequence (by ordinal id, as `reported_subjects` refuses them;
/// `shared::null_mapped_refusal`, `shared::batch_loads_failure`), as a batch whose loads NCBI
/// crashes in (`tblastn_app::search`'s `load_stop`; line DBID rf-1): it is not reported, nor are
/// the batches after it. Only the batches before the query `before` are asked (a batch that ends
/// the run earlier, `tblastn_app::search`'s `failed`); `pssm` for a PSSM search (`has_nullb` of
/// `report_loads`). `Err`: an error that does not fail the batch.
pub(super) fn title_stop(
    (database, titles, reading, pssm): (
        Option<&TblastnDatabase>,
        &DatabaseTitles,
        ReportReading<'_, '_>,
        bool,
    ),
    hitlists: &[KappaResultHitList],
    batches: &[std::ops::Range<usize>],
    before: Option<usize>,
) -> Result<Option<(std::ops::Range<usize>, anyhow::Error)>> {
    let shown = reading.formats.prefetch.shown;
    let Some(database) = database.filter(|_| shown.pairwise || shown.tabular) else {
        return Ok(None);
    };
    let null_mapped = |ordinal: &u32| match titles.get(ordinal) {
        Some(ReportedHeader::Stored(stored)) => stored.source.null_mapped(),
        // Only outfmt 0 to 4 make a parsed sequence's title from its source.
        Some(ReportedHeader::Parsed(subject)) if shown.pairwise => subject.source().null_mapped(),
        _ => None,
    };
    let asked = |span: &&std::ops::Range<usize>| before.is_none_or(|at| span.start < at);
    for span in batches.iter().take_while(asked) {
        // The report drops the HSPs of score 0 first (`KappaResultHitList::aligned_subjects`).
        let mut shown_null: Vec<u32> = hitlists[span.clone()]
            .iter()
            .flat_map(KappaResultHitList::aligned_subjects)
            .filter_map(|oid| u32::try_from(oid).ok())
            .filter(|ordinal| null_mapped(ordinal).is_some())
            .collect();
        shown_null.sort_unstable();
        shown_null.dedup();
        for ordinal in shown_null {
            let (Some(header), Some(lookup)) = (titles.get(&ordinal), null_mapped(&ordinal)) else {
                continue;
            };
            let refusal = match header {
                ReportedHeader::Parsed(subject) => {
                    let cut = (&hitlists[..span.end], batches, pssm);
                    match cut_check(database, reading, cut, (subject, ordinal))? {
                        Some(refusal) => refusal,
                        None => continue,
                    }
                }
                ReportedHeader::Stored(_) => shared::null_mapped_refusal(lookup, PROGRAM),
            };
            return shared::batch_loads_failure(span.clone(), refusal).map(Some);
        }
    }
    Ok(None)
}

/// LOSAT's refusal of the reported sequence `ordinal` with parsed Seq-ids `subject` where NCBI
/// crashes (`shared::TaxonomyRefusal::fails_its_batch`) as `reported_subjects` checks it
/// (`check_parsed`) in the run of the final hit lists `hitlists` (subjects named by ordinal id,
/// with their HSPs of score 0; the queries up to the end of a batch of `batches`, whose reports
/// are `reading`; `pssm` for a PSSM search) cut there: `None` where that check passes, or refuses
/// the sequence for another reason, which `reported_subjects` makes before the run's first byte.
/// For `title_stop`, where the subject's source is `SourceTaxname::NullMapped`.
fn cut_check(
    database: &TblastnDatabase,
    reading: ReportReading<'_, '_>,
    (hitlists, batches, pssm): (&[KappaResultHitList], &[std::ops::Range<usize>], bool),
    (subject, ordinal): (&Arc<ParsedSubject>, u32),
) -> Result<Option<anyhow::Error>> {
    let mut cut = hitlists.to_vec();
    for hitlist in &mut cut {
        hitlist.drop_zero_score_hsps();
    }
    let batches: Vec<std::ops::Range<usize>> = batches
        .iter()
        .filter(|span| span.end <= cut.len())
        .cloned()
        .collect();
    let has_nullb = pssm && super::nullb_report::hitlists_have_nullb(hitlists);
    let (_, reads) = batch_reads(&cut, reading, &batches, has_nullb);
    let shown = reading.formats.prefetch.shown;
    let taxdb = shown.pairwise && database.db.taxdb_found();
    let lookups = shared::PrefetchLookups::after_prefetch(&database.taxdb);
    let refusal = check_parsed(database, subject, (shown, lookups), &reads, (ordinal, taxdb)).err();
    Ok(refusal.filter(shared::TaxonomyRefusal::fails_its_batch))
}

/// The batch of a run's held refusal of a sequence found by a generated id, which NCBI meets where
/// it formats the batch, after its prefetch (line RG item X7-1r), on the model of the run cut after
/// it (`held_batch`), for that prefetch alone: the batch is cut before the checks of the reported
/// sequences, as a failed batch, and the batches before are checked and reported as without it.
pub(super) struct HeldBatch {
    /// The batch's searched queries.
    pub(super) span: std::ops::Range<usize>,
    /// The final hit lists of the queries up to the batch's end, the subjects named by rank in
    /// `reported`.
    pub(super) hitlists: Vec<KappaResultHitList>,
    /// The reported sequences of those queries (`reported_subjects`).
    pub(super) reported: ReportedSubjects,
    /// Whether those hit lists have NULLB rows (a PSSM search, `nullb_report`).
    pub(super) nullb: bool,
}

/// The held batch of the searched queries `span` on the run cut after it (`HeldBatch`): the final
/// hit lists `hitlists` (subjects named by ordinal id) of the queries up to its end and the batches
/// of `batches` that end there, through `reported_subjects` (the one model of what the batches
/// read and of LOSAT's checks of their sequences, here without letters; `pssm` for a PSSM search),
/// as `title_stop` models a cut run (`cut_check`). `None` where that model refuses a sequence or
/// fails to read one: the batch's prefetch writes no text then, and the held refusal follows the
/// reports of the batches before, which the model of the run cut before the batch reports. `None`
/// too without a held batch (`span` `None`).
pub(super) fn held_batch(
    database: &TblastnDatabase,
    titles: &DatabaseTitles,
    (hitlists, batches, span, pssm): (
        &[KappaResultHitList],
        &[std::ops::Range<usize>],
        Option<std::ops::Range<usize>>,
        bool,
    ),
    (stores, reading): (
        super::x_subject_store::SubjectLetters<'_>,
        ReportReading<'_, '_>,
    ),
) -> Option<HeldBatch> {
    let span = span?;
    let mut cut = hitlists.get(..span.end)?.to_vec();
    let batches: Vec<std::ops::Range<usize>> = batches
        .iter()
        .filter(|batch| batch.end <= span.end)
        .cloned()
        .collect();
    let nullb = pssm && super::nullb_report::hitlists_have_nullb(&cut);
    let letters = (stores, false);
    let reported = reported_subjects(
        database, titles, &mut cut, letters, reading, &batches, nullb,
    )
    .ok()?;
    Some(HeldBatch {
        span,
        hitlists: cut,
        reported,
        nullb,
    })
}

/// One query batch of the prefetches of a TBLASTN `-db` run: its searched queries, the model of
/// its subjects, the final hit lists by rank of that model, whether they have NULLB rows, and
/// whether the batch is reported.
pub(super) type PrefetchedBatch<'a> = (
    &'a std::ops::Range<usize>,
    &'a ReportedSubjects,
    &'a [KappaResultHitList],
    bool,
    bool,
);

impl HeldBatch {
    /// The held batch among the prefetches (`PrefetchedBatch`): prefetched on its own model, not
    /// reported.
    pub(super) fn prefetched(&self) -> PrefetchedBatch<'_> {
        (
            &self.span,
            &self.reported,
            &self.hitlists[..],
            self.nullb,
            false,
        )
    }
}

/// `shared::batch_loads_failure` of the prefetch of the batch of the searched queries `span` that
/// failed with `error`, in a run with the held batch `held`: `Ok(None)` for LOSAT's refusal of the
/// held batch's prefetch, which writes no text then (the held refusal follows the reports of the
/// batches before, `HeldBatch`), else the stop of the batch's loads or the refusal.
pub(super) fn loads_failure(
    held: Option<&HeldBatch>,
    span: std::ops::Range<usize>,
    error: anyhow::Error,
) -> Result<Option<(std::ops::Range<usize>, anyhow::Error)>> {
    let held = held.is_some_and(|held| held.span == span);
    match shared::batch_loads_failure(span, error) {
        Ok(stop) => Ok(Some(stop)),
        Err(_) if held => Ok(None),
        Err(error) => Err(error),
    }
}

/// The Seq-aligns of the results `hitlists` that NCBI's prefetch counts against
/// `PRE_FETCH_SEQS_LIMIT` (`RunPrefetch::off`): one for each HSP of a `gapped` search, one
/// for each subject of an ungapped one (`-ungapped`, `shared::subject_seq_aligns`), of the HSPs
/// that have one (not those of score 0, which `reported_subjects` drops).
pub(super) fn seq_aligns_of(hitlists: &[KappaResultHitList], gapped: bool) -> usize {
    hitlists
        .iter()
        .flat_map(KappaResultHitList::lists)
        .map(|list| shared::subject_seq_aligns(list.seqalign_hsps(), gapped))
        .sum()
}

/// What the reports `formats` show of the reported database sequences, for LOSAT's refusals of
/// those with parsed Seq-ids (`common::database::ParsedShown`): the tabular formats (6, 7, 10,
/// 20) whose fields read the subject (`report::tabular::reads_subject`), outfmt 0, the
/// structured documents (5, 13 to 16), the formats that join the alignments of following hits
/// whose Seq-align ids match (0, 5, 13 to 16), those that write the sequences' taxids (13 to 16,
/// the tabular reports of taxonomy fields), and whether the batches of the reports' loads prefetch
/// the subjects (`format`, `loads_format`), at the run's `PRE_FETCH_SEQS_LIMIT` `limit`
/// (`RunPrefetch`, which makes both once).
fn parsed_shown(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    format: shared::PrefetchFormat,
    limit: Option<i32>,
) -> crate::algorithm::common::database::ParsedShown {
    let pairwise = formats
        .iter()
        .any(|format| (0..=4).contains(&super::stage_e_report::format_number(format.outfmt)));
    let tables: Vec<_> = formats
        .iter()
        .filter(|format| {
            matches!(
                super::stage_e_report::format_number(format.outfmt),
                6 | 7 | 10 | 20
            )
        })
        .map(|format| super::tabular::tabular_spec(format.outfmt))
        .collect();
    crate::algorithm::common::database::ParsedShown {
        holder_tables: shared::HolderTables::of(
            crate::blastinput::app::Program::Tblastn,
            tables.iter().map(Option::as_ref),
        ),
        tabular: formats.iter().any(|format| {
            matches!(
                super::stage_e_report::format_number(format.outfmt),
                6 | 7 | 10 | 18 | 20
            ) && crate::report::tabular::writes_rows(
                super::tabular::tabular_spec(format.outfmt).as_ref(),
            ) && crate::report::tabular::reads_subject(
                super::tabular::tabular_spec(format.outfmt).as_ref(),
                crate::blastinput::app::Program::Tblastn,
            )
        }),
        pairwise,
        structured: formats
            .iter()
            .any(|format| super::stage_e_report::is_structured_xml(format.outfmt)),
        joined: shared::JoinedHits {
            by_previous: pairwise,
            by_first: formats.iter().any(|format| {
                super::stage_e_report::is_structured_xml(format.outfmt)
                    || super::tabular::tabular_spec(format.outfmt).is_some_and(|spec| {
                        spec.needs()
                            .joins_subjects(crate::blastinput::app::Program::Tblastn)
                    })
            }),
        },
        sam: false,
        taxonomy: formats.iter().any(|format| {
            super::stage_e_report::xml2_kind(format.outfmt).is_some()
                || super::tabular::tabular_spec(format.outfmt)
                    .is_some_and(|spec| spec.needs().taxonomy)
        }),
        words: formats
            .iter()
            .filter(|format| {
                matches!(
                    super::stage_e_report::format_number(format.outfmt),
                    6 | 7 | 10 | 20
                )
            })
            .fold(
                crate::report::tabular::PrintedIds::default(),
                |words, format| {
                    words.or(crate::report::tabular::PrintedIds::of(
                        super::tabular::tabular_spec(format.outfmt).as_ref(),
                    ))
                },
            ),
        // NCBI's `s_IsPrefetchFormat` prefetches for every tabular format (cited in
        // `tblastn_app::search`).
        prefetched: shared::prefetches_subjects_at(Some(format), limit)
            && !shared::prefetch_always_off_at(format, limit),
        titles: shared::TitleReads::of_outfmts(
            crate::report::archive::options::RequestKind::Tblastn,
            formats.iter().map(|format| {
                let spec = super::tabular::tabular_spec(format.outfmt);
                (
                    super::stage_e_report::format_number(format.outfmt),
                    shared::rows_load_subject(
                        spec.as_ref(),
                        crate::blastinput::app::Program::Tblastn,
                    ),
                )
            }),
            limit,
        ),
        scopes_apart: shared::FormatBatches::scopes_apart(
            formats.iter().map(format_prefetch),
            limit,
        ),
    }
}

/// The first of the formats `formats` of a run as NCBI's prefetch of each query batch asks it
/// (`shared::PrefetchFormat`, the one owner of whether a batch prefetches): outfmt 10, 18 and 20
/// as the tabular 6, which NCBI prefetches for alike (`s_IsPrefetchFormat`); a run writes at
/// least one format, outfmt 0 stands for none.
pub(super) fn prefetch_format(
    formats: &[crate::api::local_blast::FormatOutput<'_>],
) -> shared::PrefetchFormat {
    formats.first().map_or(
        shared::PrefetchFormat::of(crate::blastinput::app::output_format::PAIRWISE, false),
        format_prefetch,
    )
}

/// The format of `formats` whose prefetch the walk of the reports' loads takes (`report_loads`,
/// `parsed_shown`): the first that reads the subjects (`shared::FormatBatches::loads_index`: not
/// outfmt 8, 9, 11 or 12, which NCBI writes without the prefetch), as `prefetch_format` gives it.
fn loads_format(formats: &[crate::api::local_blast::FormatOutput<'_>]) -> shared::PrefetchFormat {
    let index = shared::FormatBatches::loads_index(formats.iter().map(format_prefetch));
    prefetch_format(&formats[index..])
}

/// The format `format` as NCBI's prefetch of each query batch of its run asks it
/// (`prefetch_format`): outfmt 10, 18 and 20 as the tabular 6.
pub(super) fn format_prefetch(
    format: &crate::api::local_blast::FormatOutput<'_>,
) -> shared::PrefetchFormat {
    let number = match super::stage_e_report::format_number(format.outfmt) {
        10 | 18 | 20 => 6,
        number => number,
    };
    shared::PrefetchFormat::of(number, false)
}

/// The prefetch of a TBLASTN run's query batches, made once by the run (review 3 of line RG-KB
/// item 9b-2, R3-L2): the first format, whose prefetch each batch asks (`prefetch_format`), the
/// one whose prefetch the walk of the reports' loads takes (`loads`, `loads_format`), the first
/// that prefetches where the first format does not (`later`,
/// `shared::FormatBatches::later_prefetch`), the run's `PRE_FETCH_SEQS_LIMIT`, read once
/// (`shared::prefetch_seqs_limit`; the run's one reader of the limit: each batch asks `off`, the
/// run `prefetches_subjects`, review 5, R5a-N1, and the record of the batches before a batch's
/// prefetch takes it, `loaded_before`, review 6, R6-N1;
/// `app::check_prefetch_environment` reads the value only to refuse one that NCBI cannot
/// convert), and what the reports show of the reported sequences at it (`parsed_shown`), for
/// every batch and the reported sequences (`reported_subjects`).
#[derive(Clone, Copy)]
pub(super) struct RunPrefetch {
    pub(super) format: shared::PrefetchFormat,
    loads: shared::PrefetchFormat,
    pub(super) limit: Option<i32>,
    pub(super) shown: shared::ParsedShown,
}

impl RunPrefetch {
    /// Of the run's formats `formats`, at the run's `PRE_FETCH_SEQS_LIMIT`.
    pub(super) fn of(formats: &[crate::api::local_blast::FormatOutput<'_>]) -> Self {
        Self::at(formats, shared::prefetch_seqs_limit())
    }

    /// Of the formats `formats`, at the `PRE_FETCH_SEQS_LIMIT` `limit`.
    pub(super) fn at(
        formats: &[crate::api::local_blast::FormatOutput<'_>],
        limit: Option<i32>,
    ) -> Self {
        let loads = loads_format(formats);
        Self {
            format: prefetch_format(formats),
            loads,
            limit,
            shown: parsed_shown(formats, loads, limit),
        }
    }

    /// Whether the first format prefetches the subjects of each batch at the run's limit
    /// (`shared::prefetches_subjects_at`).
    pub(super) fn prefetches_subjects(self) -> bool {
        shared::prefetches_subjects_at(Some(self.format), self.limit)
    }

    /// Whether the prefetch of a batch of `seq_aligns` Seq-aligns is off at the run's limit
    /// (`shared::prefetch_off`; `shared::PrefetchFormat::runs_at`, the one rule).
    pub(super) fn off(self, seq_aligns: usize) -> bool {
        !self.format.runs_at(self.limit, seq_aligns)
    }

    /// With the run's formats `all`, as the batches' checks and the reports read them.
    pub(super) fn with<'a, 'f>(
        self,
        all: &'a [crate::api::local_blast::FormatOutput<'f>],
    ) -> RunFormats<'a, 'f> {
        RunFormats {
            all,
            prefetch: self,
        }
    }
}

/// A TBLASTN run's formats `all` with their prefetch `prefetch` (`RunPrefetch`), made where the
/// reports (`ReportReading`) read them; each batch's check (`tblastn_app::FoundCheck`) reads the
/// prefetch and gets the formats apart (their refusals, line RG item X7-2h).
#[derive(Clone, Copy)]
pub(super) struct RunFormats<'a, 'f> {
    pub(super) all: &'a [crate::api::local_blast::FormatOutput<'f>],
    pub(super) prefetch: RunPrefetch,
}

/// What one query's pairwise report (outfmt 0 to 4) of the hit lists `lists` reads, by the key
/// that `lists` names the subjects by, a rank or an ordinal id (`QueryGroup::read_order` of the
/// rows' hits as the writer reads them, `reading`: each list's HSPs in the reports' order,
/// `stage_d_results::evalue_order`, with the values of their rows, `stage_e_report::hsp_scores`,
/// of the subject of `length(key)` nucleotides; `parsed` gives the subject with parsed Seq-ids of
/// a key, which joins the hit before as NCBI joins it before the sort and in the reread
/// after it, `db_subject::read_joins`): the one model of those reads, for the loads of a
/// database's subjects and the reads of the `-subject` records
/// (`tblastn_app::refuse_parsed_records`).
pub(super) fn pairwise_read_order<'l, 'p>(
    lists: impl IntoIterator<Item = &'l KappaResultList>,
    length: impl Fn(usize) -> Result<usize>,
    parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
    reading: crate::report::pairwise::PairwiseReading,
) -> Result<crate::report::db_subject::PairwiseReads> {
    let parsed = |key: u32| parsed(key as usize);
    Ok(crate::report::x_pairwise_par::QueryGroup::read_order(
        pairwise_hits(lists, length)?,
        |scores| *scores,
        crate::report::db_subject::read_joins(&parsed),
        crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
        reading,
        false,
        None,
    ))
}

/// The HSPs of the hit lists `lists` that a pairwise report reads, in the order of its rows, each
/// with the key of its subject and the values of its row, of the subject of `length(key)`
/// nucleotides: those of `pairwise_read_order`.
fn pairwise_hits<'l>(
    lists: impl IntoIterator<Item = &'l KappaResultList>,
    length: impl Fn(usize) -> Result<usize>,
) -> Result<Vec<(u32, crate::report::hit_sort::HspScores)>> {
    let mut hits = Vec::new();
    for list in lists {
        let key = usize::try_from(list.oid).context("negative TBLASTN subject key")?;
        anyhow::ensure!(
            list.payloads.len() == list.hsps.hsps.len(),
            "TBLASTN report payload count mismatch"
        );
        let length = length(key)?;
        for index in super::stage_d_results::evalue_order(list) {
            hits.push((
                key as u32,
                super::stage_e_report::hsp_scores(
                    &list.hsps.hsps[index],
                    &list.payloads[index],
                    length,
                )?,
            ));
        }
    }
    Ok(hits)
}

/// The reported database sequences of `hitlists` (the final hit lists of all query batches,
/// subjects named by ordinal id; their HSPs of score 0 are dropped first, as the report
/// drops them): the hit lists name them by rank from here on (the rank grows with the
/// ordinal id, so every comparison that breaks a tie by the subject index gives the same
/// order), and their records (`titles`) and lengths are kept for the reports, with their packed
/// subjects (`stores`, by ordinal id) when `letters` (`stage_e_report::reads_subject_letters`:
/// outfmt 0, the XML family and the tabular rows read them, the other reports the lengths alone).
/// Every hit is written with the record of the sequence that it is aligned to
/// (`ParsedSubject::into_own`), whatever other sequence NCBI's lookup of its Seq-align id gives
/// (`PD-LOSAT-NCBI-DEFECTS`). A reported sequence whose stored title LOSAT does not report as
/// NCBI does is LOSAT's refusal, and so is one with parsed Seq-ids that the reports `reading` do
/// not write as NCBI (what they show, `parsed_shown`: `check_parsed`; where only the prefetch
/// reads a subject, a batch of `batches`, the query ranges of the batches of `hitlists`, whose
/// prefetch is on reports it, with `has_nullb`, `batch_reads`). The packed subjects are read from the
/// database (`SubjectLetters::Stream`, one read each) instead of cloned from the copy. What the
/// reports show is `reading`'s, made once by the run at its `PRE_FETCH_SEQS_LIMIT`
/// (`ReportReading::shown`).
pub(super) fn reported_subjects(
    database: &TblastnDatabase,
    titles: &DatabaseTitles,
    hitlists: &mut [KappaResultHitList],
    (stores, letters): (super::x_subject_store::SubjectLetters<'_>, bool),
    reading: ReportReading<'_, '_>,
    batches: &[std::ops::Range<usize>],
    has_nullb: bool,
) -> Result<ReportedSubjects> {
    use super::x_subject_store::SubjectLetters;
    let shown = reading.formats.prefetch.shown;
    for hitlist in hitlists.iter_mut() {
        hitlist.drop_zero_score_hsps();
    }
    let mut ordinals = Vec::new();
    for list in hitlists.iter().flat_map(KappaResultHitList::lists) {
        ordinals.push(u32::try_from(list.oid).context("negative TBLASTN subject OID")?);
    }
    // What the batches read of each subject.
    let (prefetch, reads) = batch_reads(hitlists, reading, batches, has_nullb);
    // Whether a report reads the aligned strings.
    let formats = super::stage_e_report::written_formats(
        reading.formats.all.iter().map(|format| format.outfmt),
    );
    let strings = super::stage_e_report::format_writers(&formats).reads_aligned_rows();
    if let SubjectLetters::Stream(stream) = stores {
        check_loads_read(stream, hitlists, &prefetch, strings)?;
    }
    ordinals.sort_unstable();
    ordinals.dedup();
    rank_hit_lists(hitlists, &ordinals)?;
    let hitlists: &[KappaResultHitList] = hitlists;
    let mut records = Vec::with_capacity(ordinals.len());
    let mut parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
    let mut sources = Vec::new();
    // Whether the taxonomy database is on the search path, asked at the first parsed subject.
    let mut taxdb_found: Option<bool> = None;
    // The lookups that the batches' loads meet (`shared::PrefetchLookups`).
    let lookups = shared::PrefetchLookups::after_prefetch(&database.taxdb);
    // What NCBI's run reads of each rank (`shared::RunReads`, the one form of the programs' checks
    // of their reported subjects). Each subject is its own at each report.
    let loads = HitLoads::default();
    let mut run_reads = shared::RunReads::new(
        &loads,
        &prefetch,
        batches,
        |rank: usize| ordinals[rank] as usize,
        ordinals.len(),
    );
    let reports = || {
        hitlists.iter().enumerate().flat_map(|(query, hitlist)| {
            hitlist
                .lists()
                .iter()
                .filter_map(move |list| Some((query, usize::try_from(list.oid).ok()?)))
        })
    };
    for (rank, &ordinal) in ordinals.iter().enumerate() {
        let header = titles.get(&ordinal).with_context(|| {
            format!(
                "database sequence {} has no title read",
                database.db.oid(ordinal)
            )
        })?;
        let title = match header {
            ReportedHeader::Stored(stored) => {
                // As NCBI's run reads the subject (`StoredTitle::check_reported`, the one check of
                // TBLASTX's).
                let read = || run_reads.of(rank, reports);
                stored.check_reported(&database.db, ordinal, (shown, read), PROGRAM)?;
                shared::keep_source(&mut sources, rank, ordinals.len(), stored.source.clone());
                stored.title.clone()
            }
            ReportedHeader::Parsed(subject) => {
                let taxdb =
                    shown.pairwise && *taxdb_found.get_or_insert_with(|| database.db.taxdb_found());
                // As NCBI's run reads the subject (`shared::RankReads`).
                if let Some(shown) = run_reads.of(rank, reports).shown(shown) {
                    check_parsed(database, subject, (shown, lookups), &reads, (ordinal, taxdb))?;
                }
                if parsed.is_empty() {
                    parsed = vec![None; ordinals.len()];
                }
                parsed[rank] = Some(Arc::clone(subject));
                subject.first_title().to_vec()
            }
        };
        records.push(FastaRecord {
            // `gnl|BL_ORD_ID|n`, the name of a sequence without parsed Seq-ids (the Seq-aligns of
            // the others take their own ids, `ReportedSubjects::parsed`).
            local_id: database.db.oid(ordinal).fasta_id(),
            title,
            sequence: Vec::new(),
            warnings: Vec::new(),
            source: Default::default(),
        });
    }
    drop(run_reads);
    let (lengths, kept) = reported_letters(database, stores, &ordinals, letters)?;
    Ok(ReportedSubjects {
        ordinals,
        records,
        lengths,
        stores: kept,
        letters,
        parsed,
        sources,
        prefetch,
    })
}

/// The lengths of the reported sequences `ordinals`, and their packed subjects where the reports
/// read their letters (`keeps`), read from `stores`. A length without letters is read from the
/// index and its last byte (`XDbStream::read_length`, NCBI's `GetSeqLength`). Letters read from the
/// stream are those of NCBI's data loader (`XDbStream::loader_of`; the error of ambiguity data that
/// a report's read meets is `check_loads_read`'s).
fn reported_letters(
    database: &TblastnDatabase,
    stores: super::x_subject_store::SubjectLetters<'_>,
    ordinals: &[u32],
    keeps: bool,
) -> Result<(Vec<usize>, Vec<PackedNucleotide>)> {
    use super::x_subject_store::SubjectLetters;
    let mut lengths = Vec::with_capacity(ordinals.len());
    let mut kept = Vec::new();
    for &ordinal in ordinals {
        let index = ordinal as usize;
        let stored = || {
            let SubjectLetters::Packed(stores) = stores else {
                unreachable!("a -db search holds its sequences")
            };
            stores.get(index).with_context(|| {
                format!(
                    "database sequence {} was not read",
                    database.db.oid(ordinal)
                )
            })
        };
        if !keeps {
            lengths.push(match stores {
                SubjectLetters::Stream(stream) => stream.read_length(index)?,
                _ => stored()?.len(),
            });
            continue;
        }
        let store = match stores {
            SubjectLetters::Stream(stream) => {
                let store = stream.read(index)?;
                stream.loader_of(index, &store).unwrap_or(store)
            }
            _ => stored()?.clone(),
        };
        lengths.push(store.len());
        kept.push(store);
    }
    Ok((lengths, kept))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1153
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
/// The reports' reads of the subjects of `hitlists` (by ordinal id) whose ambiguity data cannot be
/// read, which NCBI's traceback read on slices before the data's reach (`AmbiguityFault::reach`;
/// the others met the error there): a query whose batch prefetches
/// (`BatchPrefetch::prefetches`), and every query where a report reads the aligned strings
/// (`strings`), reads each subject's parts (`x_list_parts`) through NCBI's data loader, whose
/// slices up to the one that holds the last base read (`seqdb::loader_end`) read the data up to
/// their end: a read that meets the error (`XDbStream::fetched_to`) gives the traceback's fetch's.
fn check_loads_read(
    stream: &XDbStream<'_>,
    hitlists: &[KappaResultHitList],
    prefetch: &shared::BatchPrefetch,
    strings: bool,
) -> Result<()> {
    for (prefetches, list) in x_loaded_lists(hitlists, prefetch, strings) {
        let ordinal = usize::try_from(list.oid).context("negative TBLASTN subject OID")?;
        if !stream.ambiguity_unread(ordinal) {
            continue;
        }
        let length = stream.read_length(ordinal)?;
        let to = x_list_parts(list, length, prefetches, strings)?.to(length);
        if to == 0 {
            continue;
        }
        let end = crate::seqdb::loader_end(length, to);
        stream.fetched_to(ordinal, end, stream.traceback_fetch())?;
    }
    Ok(())
}

/// The lists of `hitlists` whose subjects' bases the reports read through NCBI's data loader, with
/// whether their query's batch prefetches them (`BatchPrefetch::prefetches`): the lists of the
/// queries whose batch prefetches and, where a report reads the aligned strings (`strings`), of
/// every query (`check_loads_read`, and `shared::check_holder_read` of their holders in
/// `reported_subjects`).
fn x_loaded_lists<'h>(
    hitlists: &'h [KappaResultHitList],
    prefetch: &'h shared::BatchPrefetch,
    strings: bool,
) -> impl Iterator<Item = (bool, &'h KappaResultList)> + 'h {
    hitlists
        .iter()
        .enumerate()
        .filter(move |&(query, _)| strings || prefetch.prefetches(query))
        .flat_map(move |(query, hitlist)| {
            let prefetches = prefetch.prefetches(query);
            hitlist.lists().iter().map(move |list| (prefetches, list))
        })
}

/// The parts of the subject of `length` bases that the reports read of `list`
/// (`shared::LoadedParts`): each HSP's aligned bases (`stage_e_report::subject_endpoints`) where
/// its batch `prefetches` them (the Seq-align's query row is the protein's, so the prefetch never
/// flips them), and, where a report reads the aligned strings (`strings`), those with, on a
/// minus frame (a subject row on the minus strand), their mirrored bases.
fn x_list_parts(
    list: &KappaResultList,
    length: usize,
    prefetches: bool,
    strings: bool,
) -> Result<shared::LoadedParts> {
    let subject_len = crate::core::subject_pos::SubjectPos::try_from(length)?;
    let mut parts = shared::LoadedParts::default();
    for linked in &list.hsps.hsps {
        let (start, end) = super::stage_e_report::subject_endpoints(&linked.hsp, subject_len);
        let from = usize::try_from(start.min(end) - 1)?;
        let end = usize::try_from(start.max(end))?;
        parts.add(
            (from, end),
            prefetches.then_some(false),
            strings.then_some(linked.hsp.frame < 0),
        );
    }
    Ok(parts)
}

/// What the reports of a TBLASTN `-db` run read of their subjects, for the model of their loads
/// (`report_loads`) and LOSAT's checks of the reported sequences (`reported_subjects`,
/// `title_stop`).
#[derive(Clone, Copy)]
pub(super) struct ReportReading<'a, 'f> {
    /// The run's formats, with their prefetch (`RunPrefetch`).
    pub(super) formats: RunFormats<'a, 'f>,
    /// How the pairwise reports read each query's subjects (`pairwise_read_order`).
    pub(super) pairwise: Option<crate::report::pairwise::PairwiseReading>,
    /// Whether the search is gapped (`shared::subject_seq_aligns`).
    pub(super) gapped: bool,
}

/// What the query batches `batches` of the final hit lists `hitlists` (subjects named by ordinal
/// id, without their HSPs of score 0) read of each subject before their reports `reading`, its
/// prefetch and those reads (a batch whose Seq-aligns outnumber a positive `PRE_FETCH_SEQS_LIMIT`
/// reads nothing of them before its reports, which read them one by one; `shared::BatchPrefetch`,
/// `shared::BatchReads::shown`; `has_nullb`: a PSSM search with NULLB rows, whose batches with an
/// empty subject row prefetch nothing). No prefetch fails at a hit's Seq-id
/// (`TblastnDatabase::batch_prefetch`). The one model of the batches' reads, of `reported_subjects`
/// and of `title_stop`'s check of a run cut after a batch.
fn batch_reads(
    hitlists: &[KappaResultHitList],
    reading: ReportReading<'_, '_>,
    batches: &[std::ops::Range<usize>],
    has_nullb: bool,
) -> (shared::BatchPrefetch, shared::BatchReads) {
    let prefetch = shared::BatchPrefetch::at(
        reading.formats.prefetch.limit,
        reading.formats.prefetch.loads,
        hitlists.len(),
        0,
        batches,
        (
            |span: std::ops::Range<usize>| seq_aligns_of(&hitlists[span], reading.gapped),
            |span: std::ops::Range<usize>| {
                has_nullb
                    && super::nullb_report::hitlists_have_empty_subject_row_db(&hitlists[span])
            },
        ),
    );
    let reads = prefetch.reads(hitlists.iter().enumerate().flat_map(|(query, hitlist)| {
        hitlist
            .lists()
            .iter()
            .map(move |list| (query, list.oid as u32))
    }));
    (prefetch, reads)
}

/// LOSAT's refusals of the reported sequence `ordinal` with parsed Seq-ids `subject`, which its
/// reports load as itself (`shared::check_reported_parsed`), of what the reports `shown` write of
/// it and its batches read (`reads`), with the run's `lookups` (`taxdb`: whether the taxonomy
/// database is found). The one check of `reported_subjects` and `title_stop`.
fn check_parsed(
    database: &TblastnDatabase,
    subject: &ParsedSubject,
    (shown, lookups): (shared::ParsedShown, shared::PrefetchLookups<'_>),
    reads: &shared::BatchReads,
    (ordinal, taxdb): (u32, bool),
) -> Result<()> {
    let loads = HitLoads::default();
    let (load, seen_by_scope) = loads.load_seen(ordinal as usize, false);
    shared::check_reported_parsed(
        &database.db,
        subject,
        reads.shown(shown, ordinal),
        load,
        false,
        taxdb,
        (ordinal, lookups, loads.prefetched_batches(ordinal as usize)),
        seen_by_scope,
        PROGRAM,
    )
}

impl ReportedSubjects {
    /// The subject id of the tabular formats (`sseqid`, `sacc`, `saccver`) of every reported
    /// sequence, by rank (`algorithm::common::database::tabular_subject_ids`), then of each record
    /// of some query batches only (`scoped`, in its order: `scoped_at`'s place after the ranks). A
    /// sequence whose id LOSAT cannot write as NCBI is an error before any format is written where
    /// a tabular report `reads` the subject, else its id is empty.
    pub(super) fn tabular_subject_ids(
        &self,
        oids: crate::seqdb::OidMap<'_>,
        reads: bool,
    ) -> Result<Vec<crate::algorithm::common::tabular::SubjectId>> {
        shared::tabular_subject_ids(
            &self.records,
            &self.ordinals,
            oids,
            &self.parsed,
            &self.sources,
            false,
            reads,
            PROGRAM,
        )
    }
}

/// Names the subjects of `hitlists` by their rank in the reported `ordinals` (ascending).
fn rank_hit_lists(hitlists: &mut [KappaResultHitList], ordinals: &[u32]) -> Result<()> {
    for list in hitlists.iter_mut().flat_map(KappaResultHitList::lists_mut) {
        let rank = ordinals
            .binary_search(&(list.oid as u32))
            .expect("every reported subject was listed");
        list.oid = i32::try_from(rank).context("TBLASTN subject rank out of range")?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "database_tests.rs"]
mod tests;
