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
use crate::algorithm::blastp::args::{BlastpArgs, DeltaOptions, ResolvedBlastpArgs};
use crate::algorithm::blastp::hsp::BlastpHitList;
use crate::algorithm::psiblast::pssm::{cdd_query_pssm, PssmQueryRecord, PssmRequest, QueryPssm};
use crate::algorithm::pssm_search::in_pssm::{engine_score_block, query_ungapped_block};
use crate::algorithm::rps_search::cdd_input::{self, open_error, Hit};
use crate::api::local_blast::ReportOutputs;
use crate::blastinput::app::engine_error;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::blastinput::seq_range;
use crate::common::GapEditOp;
use crate::config::ScoringMatrix;
use crate::core::psi::{create_pssm_from_cdd, validate_cd_msa};
use crate::report::pairwise::PairwiseDatabase;
use crate::seqdb::rps::CdProfileFiles;
use crate::seqid::model::{Dbtag, ObjectId, ParsedSeqId};

/// deltablast's own part of a run: its options, and, once the first domain search needs them, the
/// domain database with the files of its profiles. Shared by the rounds of every query through
/// `ResolvedBlastpArgs::delta`.
pub(crate) struct DeltaRun {
    options: DeltaOptions,
    lcase_masking: bool,
    /// The run's `ResolvedBlastpArgs::old_fsc`: `-searchsp` sets the process's OLD_FSC
    /// (blast_args.cpp:303-307), which the domain search reads too (blast_stat.c:922-923), though
    /// its options take neither `-searchsp`'s value nor deltablast's other options.
    old_fsc: bool,
    /// The application's settings (`search_cli`), which the domain database is opened with.
    settings: Mutex<Option<ApplicationSettings>>,
    side: Mutex<Option<Arc<DomainSide>>>,
    /// `-show_domain_hits`: the domain database's report (`PairwiseDatabase`), which the outfmt 0
    /// prolog and epilog show before `-db`'s (`open_shown_database`).
    shown_database: Mutex<Option<Arc<PairwiseDatabase>>>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
/// What a domain section of `-show_domain_hits` takes of deltablast's formatter (NCBI formats the
/// domain search's results with the application's `CBlastFormat`, `PrintOneResultSet`), where
/// the section is otherwise rpsblast's report of the domain search (`DomainReports`): the
/// application's name (`ResolvedBlastpArgs::formatter_app`), outfmt 7's `# Database:` line and
/// the matrix of the positives and the middle line (`ResolvedBlastpArgs::shown_matrix`).
#[derive(Debug)]
pub(crate) struct DomainFormatter {
    /// `-db` as NCBI keeps it (`# Database:`).
    pub(crate) database_name: Vec<u8>,
    /// deltablast's `-matrix`.
    pub(crate) matrix: ScoringMatrix,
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
            .field("lcase_masking", &self.lcase_masking)
            .field("old_fsc", &self.old_fsc)
            .finish_non_exhaustive()
    }
}

/// The domain database and the RPS search's options (NCBI's factory of the RPS-BLAST options
/// handle, with the domain inclusion threshold as its E-value and no filter).
struct DomainSide {
    args: ResolvedBlastpArgs,
    database: database::BlastpDatabase,
    /// `.wcounts` and `.obsr`, opened by the first query's PSSM (`x_FillHitsData`), after the
    /// domain search whether it found a domain or not.
    files: Mutex<Option<Arc<CdProfileFiles>>>,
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
}

impl CddDomains {
    /// The query's final hit list of the domain search (`None` for an invalid query or one
    /// without hits), which `-show_domain_hits` reports (`DomainReports`).
    pub(super) fn list(&self) -> &Option<BlastpHitList> {
        &self.list
    }
}

/// The PSSM of a query's conserved domains and the query of the PSSM's Bioseq, which every later
/// round reads: the record's letters with the lower case of `-lcase_masking` as X
/// (`CCddInputData`'s query, the domain search's query block). NCBI's later rounds start from that
/// Bioseq (deltablast_app.cpp:420-431): its later PSSMs are made of those letters
/// (`PsiBlastComputePssmFromAlignment`), and its round queries are made of them, without a
/// lower-case mask (`CPsiBlast` makes its query factory of the PSSM's Bioseq,
/// psiblast_impl.cpp:59-68 and 114-119).
pub(super) struct CddPssm {
    pub(super) pssm: QueryPssm,
    pub(super) query: FastaRecord,
}

impl DeltaRun {
    pub(crate) fn new(options: DeltaOptions, lcase_masking: bool, old_fsc: bool) -> Self {
        Self {
            options,
            lcase_masking,
            old_fsc,
            settings: Mutex::new(None),
            side: Mutex::new(None),
            shown_database: Mutex::new(None),
        }
    }

    /// The application's settings, given by the command line before the first domain search.
    pub(super) fn set_settings(&self, settings: ApplicationSettings) {
        *self.settings.lock().expect("deltablast's settings") = Some(settings);
    }

    /// LOSAT's refusal of a domain database (`-rpsdb`) of several volumes, made before any search
    /// (`psi_round::refuse_before_search`; NCBI 2.17.0 searches one, probes
    /// `delta2`, `delta2_0` of PS13a's fix round 2a): its volumes as the domain search opens them
    /// (`open_side`, NCBI's open of the domain database in its first search, after the prolog). A
    /// database that does not open here gets NCBI's error there, at NCBI's place (with
    /// `-show_domain_hits`, `open_shown_database`'s, before the prolog).
    pub(super) fn refuse_several_volumes(&self) -> Result<()> {
        let Some(settings) = self.settings.lock().expect("deltablast's settings").clone() else {
            return Ok(());
        };
        let Some(name) = self.options.domain.db.as_deref() else {
            return Ok(());
        };
        let name_bytes = crate::utils::os_bytes::os_str_bytes(name);
        let name = crate::seqdb::db_argument_name_bytes(&name_bytes);
        if let Ok(db) = crate::algorithm::common::database::open_database(
            name,
            crate::seqdb::SeqType::Protein,
            &settings,
            "DELTABLAST",
        ) {
            if db.volumes().len() > 1 {
                bail!(
                    "a domain database of several volumes is not supported by LOSAT's DELTABLAST"
                );
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:185-193
    /// `-show_domain_hits`: NCBI opens `-rpsdb` as a sequence database after the query input and
    /// `-db`, before its formatter, which reads the database's report for the outfmt 0 prolog
    /// (`shown_database`); a database that does not open stops the run there (exit status 2,
    /// nothing written). `search` calls this where NCBI makes its formatter, before the prolog.
    pub(super) fn open_shown_database(&self) -> Result<()> {
        let Some(settings) = self.settings.lock().expect("deltablast's settings").clone() else {
            return Ok(());
        };
        let Some(name) = self.options.domain.db.as_deref() else {
            return Ok(());
        };
        let name_bytes = crate::utils::os_bytes::os_str_bytes(name);
        let name = crate::seqdb::db_argument_name_bytes(&name_bytes);
        let mut db = crate::algorithm::common::database::open_database(
            name,
            crate::seqdb::SeqType::Protein,
            &settings,
            "DELTABLAST",
        )?;
        db.read_name_records(name, false).map_err(|error| {
            crate::algorithm::common::database::database_error(error, "DELTABLAST")
        })?;
        *self
            .shown_database
            .lock()
            .expect("deltablast's domain database report") = Some(Arc::new(
            crate::algorithm::common::database::pairwise_database(&db),
        ));
        Ok(())
    }

    /// Whether the run reports each query's domain search (`-show_domain_hits`).
    pub(super) fn show_domain_hits(&self) -> bool {
        self.options.show_domain_hits
    }

    /// `-show_domain_hits`: the domain database's report for the outfmt 0 prolog and epilog
    /// (`open_shown_database`); `None` without the option.
    pub(crate) fn shown_database(&self) -> Option<Arc<PairwiseDatabase>> {
        self.shown_database
            .lock()
            .expect("deltablast's domain database report")
            .clone()
    }

    /// `-show_domain_hits`: the domain sections' calls of a batch whose domain search gave
    /// `domains` (`DomainReports`), for deltablast's arguments `args` and its `-db` named
    /// `database_name`; `None` without the option (or a batch without a searched query).
    pub(super) fn domain_reports(
        &self,
        args: &ResolvedBlastpArgs,
        database_name: &[u8],
        domains: &[CddDomains],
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
        report.show_gis = args.show_gis;
        report.html = args.html.clone();
        report.is_html = args.is_html;
        report.out = args.out.clone();
        report.outfmt = args.outfmt.clone();
        report.max_target_seqs = args.max_target_seqs;
        report.num_descriptions = args.num_descriptions;
        report.num_alignments = args.num_alignments;
        report.line_length = args.line_length;
        report.sort = args.sort;
        report.num_threads = args.num_threads;
        report.first_query_ordinal = args.first_query_ordinal;
        report.domain_formatter = Some(Arc::new(DomainFormatter {
            database_name: database_name.to_vec(),
            matrix: args.scoring.matrix,
        }));
        Some(DomainReports { side, args: report })
    }

    /// Opens `-rpsdb` and checks the domain search options (`-domain_inclusion_ethresh`), as
    /// `CDeltaBlast::x_FindDomainHits` does before the query splitter and query setup checks.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-90,195-215
    pub(super) fn open_domain_side(
        &self,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<()> {
        let _ = self.side(diagnostics)?;
        Ok(())
    }

    /// The domain search's side, opened by the first query.
    fn side(&self, diagnostics: &mut (dyn std::io::Write + Send)) -> Result<Arc<DomainSide>> {
        let mut side = self.side.lock().expect("deltablast's domain database");
        if let Some(side) = side.as_ref() {
            return Ok(Arc::clone(side));
        }
        let settings = self
            .settings
            .lock()
            .expect("deltablast's settings")
            .clone()
            .ok_or_else(|| {
                anyhow!("LOSAT internal error: deltablast has no application settings")
            })?;
        let opened = Arc::new(self.open_side(&settings, diagnostics)?);
        *side = Some(Arc::clone(&opened));
        Ok(opened)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_rps_options.cpp:53-78
    fn open_side(
        &self,
        settings: &ApplicationSettings,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<DomainSide> {
        // deltablast made the domain search's arguments (`DeltaOptions::domain`). A threshold of 0
        // or less is NCBI's options error of the domain search, which comes after the domain
        // database is opened (below): the check of its options runs where the search does.
        let ethresh = self.options.domain_inclusion_ethresh;
        let mut args: BlastpArgs = (*self.options.domain).clone();
        args.matrix_search = Some(settings.matrix_search.clone());
        let mut resolved = args.check_options(diagnostics)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:922-923
        // The process's OLD_FSC, which deltablast's `-searchsp` sets (row `db.dl.fsc.6`): the
        // domain search then has no Gumbel block, as its own resolve gives only for the variable.
        resolved.old_fsc = self.old_fsc;
        let mut outputs = ReportOutputs {
            formats: Vec::new(),
            diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
            other_outfmts: &[],
            html_posts: None,
        };
        let database = open_search_database(&args, &mut resolved, None, settings, &mut outputs)?
            .ok_or_else(|| anyhow!("LOSAT internal error: deltablast opened no domain database"))?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1518-1523
        if ethresh <= 0.0 {
            return Err(crate::algorithm::psiblast::pssm::blast_options_error(
                "expect value or cutoff score must be greater than zero",
            ));
        }
        Ok(DomainSide {
            args: resolved,
            database,
            files: Mutex::new(None),
        })
    }

    /// The domain search of a query batch's queries (`CDeltaBlast::x_FindDomainHits`: one
    /// `CLocalBlast` of the batch's query factory), before the first query's PSSM: each query's
    /// letters and final hit list, which its PSSM is made of (`cdd_pssm`). A query whose letters
    /// give no Karlin-Altschul parameters is not searched (the RPS engine searches no invalid
    /// query, and the redo reads the batch's first valid query: the others' hits do not depend on
    /// it) and fails at its own place (`cdd_pssm`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:89-90
    pub(super) fn cdd_domains(
        &self,
        queries: &[CddQuery<'_>],
        range_length: Option<usize>,
        pool: &crate::utils::threading::SearchPool<'_>,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<Vec<CddDomains>> {
        let side = self.side(&mut *diagnostics)?;
        let letters: Vec<Vec<u8>> = queries.iter().map(|query| self.letters(query)).collect();
        let valid: Vec<bool> = letters
            .iter()
            .map(|letters| query_ungapped_block(side.args.scoring.matrix, letters).is_some())
            .collect();
        let searched: Vec<&CddQuery<'_>> = queries
            .iter()
            .zip(&valid)
            .filter(|(_, valid)| **valid)
            .map(|(query, _)| query)
            .collect();
        let mut lists = if searched.is_empty() {
            Vec::new()
        } else {
            side.search(&searched, range_length, pool, diagnostics)?
        }
        .into_iter();
        let mut domains = Vec::with_capacity(queries.len());
        for (letters, valid) in letters.into_iter().zip(valid) {
            let list = if valid { lists.next().flatten() } else { None };
            domains.push(CddDomains {
                side: Arc::clone(&side),
                letters,
                valid,
                list,
            });
        }
        Ok(domains)
    }

    /// The query's letters as the domain search's set-up leaves them in the query block that the
    /// PSSM engine reads: with `-lcase_masking` its lower case is hard-masked.
    fn letters(&self, query: &CddQuery<'_>) -> Vec<u8> {
        if self.lcase_masking {
            let frame = crate::algorithm::blastp::encoding::encode_protein_query_frame_lcase(
                query.record.seq(),
                None,
                false,
                false,
            );
            frame.aa_seq[1..=query.record.seq().len()].to_vec()
        } else {
            let encoded =
                crate::algorithm::blastp::encoding::encode_protein_sequence(query.record.seq());
            encoded.aa_seq[1..=encoded.aa_len].to_vec()
        }
    }

    /// The PSSM of the query's conserved domains, from its domain search's results (`domains`,
    /// `cdd_domains`), made right before the query's round 1 (`CDeltaBlast::Run`, after the search
    /// of the query before): `CCddInputData` and the PSSM engine, with the PSSM's files as the
    /// options ask (`request`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:93-150
    pub(super) fn cdd_pssm(
        &self,
        args: &ResolvedBlastpArgs,
        request: &PssmRequest,
        query: &CddQuery<'_>,
        domains: &CddDomains,
    ) -> Result<CddPssm> {
        let CddDomains {
            side,
            letters,
            valid,
            list,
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
            bail!(
                "a query whose letters give no Karlin-Altschul parameters read together with other queries (with one round or -num_iterations 0 queries are read together up to 10000 letters; NCBI BLAST+'s deltablast crashes there) is not supported by LOSAT's DELTABLAST"
            );
        }
        let range_start = query.placement.map_or(0, |placement| placement.offset);
        let hits = side.hits(list.as_ref(), range_start)?;
        let hits = cdd_input::included_hits(hits, self.options.domain_inclusion_ethresh);
        let hits = cdd_input::remove_multiple_cd_hits(hits)
            .map_err(|refusal| anyhow!(refusal.message()))?;
        // The files open after the domain search, also for a query without a hit.
        let files = side.profile_files()?;
        let msa = cdd_input::build_msa(letters, &hits, &files, range_start)?;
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
        let mut cdd_query = query.record.clone();
        cdd_query.warnings.clear();
        if self.lcase_masking {
            for letter in &mut cdd_query.sequence {
                if letter.is_ascii_lowercase() {
                    *letter = b'X';
                }
            }
        }
        Ok(CddPssm {
            pssm,
            query: cdd_query,
        })
    }
}

impl DomainSide {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
    /// The domain search of the queries `queries`, one batch (`PrelimOnly::Domain`): the final
    /// hit list of each query of the RPS engine, in the coordinates of the searched letters (a
    /// `-query_loc` range's, `range_length` its length as given), as the run's searches of a
    /// range read their records.
    fn search(
        &self,
        queries: &[&CddQuery<'_>],
        range_length: Option<usize>,
        pool: &crate::utils::threading::SearchPool<'_>,
        diagnostics: &mut (dyn std::io::Write + Send),
    ) -> Result<Vec<Option<BlastpHitList>>> {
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
        run_resolved_in_pool(
            self.args.clone(),
            &records,
            BlastpSubjectSource::Database(&self.database),
            "",
            "",
            &mut outputs,
            pool,
            Some(PrelimOnly::Domain(&mut lists)),
            &BlastpRanges {
                input_records: &inputs,
                query_input: &query_input,
                subject_placements: &seq_range::Placements::default(),
                x_ordinal_base: 0,
                searched_base: 0,
                split_search_spaces: None,
            },
            &BlastpReports::prelim_only(false),
            super::x_lookup_ahead::XAheadBlock::none(),
        )?;
        Ok(lists)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:151-165
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/cdd_pssm_input.cpp:335-376
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637
    /// The Seq-aligns of the domain search (one for each HSP, in the lists' order) as `CHit`s: the
    /// domain's Seq-align id, the HSP's E-value as the Seq-align stores it, and its aligned runs
    /// (the gaps of either sequence are dropped), at the record's query positions: the list's
    /// searched positions plus `offset`, the start of a `-query_loc` range in its record (0
    /// without one).
    fn hits(&self, list: Option<&BlastpHitList>, offset: usize) -> Result<Vec<Hit>> {
        let offset = i32::try_from(offset)
            .map_err(|_| anyhow!("LOSAT internal error: a query range past i32 positions"))?;
        let Some(list) = list else {
            return Ok(Vec::new());
        };
        let count = list.hsplist_count.min(list.hsplist_array.len());
        let mut ids: BTreeMap<u32, ParsedSeqId> = BTreeMap::new();
        let mut hits = Vec::new();
        for hsp_list in &list.hsplist_array[..count] {
            let id = match ids.entry(hsp_list.oid) {
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(self.profile_id(hsp_list.oid)?)
                }
            };
            for hsp in &hsp_list.hsps {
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
                    hsp_list.oid,
                    crate::report::serial::seqalign::seqalign_evalue(hsp.e_value),
                    aligned,
                ));
            }
        }
        Ok(hits)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:51-69
    /// The Seq-align id of the profile `oid` (the id that `SeqidToOid` finds back, or the
    /// ordinal id of a database whose profiles have no parsed Seq-ids).
    fn profile_id(&self, oid: u32) -> Result<ParsedSeqId> {
        use crate::seqdb::SequenceHeader;
        let seqdb = self.database.seqdb();
        let header = seqdb
            .read_header_of_oid(oid)
            .map_err(|error| anyhow!("{error}"))?;
        let id = match header {
            SequenceHeader::Parsed(set) => set.alignment_id().cloned().ok_or_else(|| {
                anyhow!(
                    "a domain whose header has no Seq-id is not supported by LOSAT's DELTABLAST"
                )
            })?,
            SequenceHeader::Ordinal(_) => ParsedSeqId::General(Dbtag {
                db: b"BL_ORD_ID".to_vec(),
                tag: ObjectId::Id(oid as i32),
            }),
        };
        // `CCddInputData` reads the files by the OID that the id finds in the database.
        let found = seqdb
            .seqid_lookup()
            .map_err(|error| anyhow!("{error}"))?
            .seqid_to_oid(&id)
            .map_err(|error| anyhow!("{error}"))?;
        if found != Some(oid) {
            bail!(
                "a domain database in which the Seq-align id of a profile finds another profile or none is not supported by LOSAT's DELTABLAST"
            );
        }
        Ok(id)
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

#[cfg(test)]
#[path = "delta_hooks_tests.rs"]
mod tests;
