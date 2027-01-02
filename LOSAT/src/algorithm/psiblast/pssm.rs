//! psiblast's PSSM after the last round (`-num_iterations 1 -save_pssm_after_last_round` with
//! `-out_pssm F` and/or `-out_ascii_pssm F`): the input of NCBI's PSSM engine from a query's
//! round-1 alignments (`CPsiBlastInputData`), the engine's score block (`CPssmEngine`), the
//! ASN.1 PSSM (`x_PSIMatrix2Asn1`, written by `report::serial::pssm`), the ASCII PSSM
//! (`CBlastFormatUtil::PrintAsciiPssm`) and their files (`CAutoOutputFileReset`). The engine
//! itself is `core::psi`. The blastp engine reaches this module only when a PSSM is requested
//! (`blast_engine.rs` `psiblast_pssms`).

use crate::wording::OPTIONS_ERROR;
use std::borrow::Cow;

use anyhow::Result;

use super::rounds::SetKey;
use crate::algorithm::blastp::args::BlastpApp;
use crate::algorithm::pssm_search::in_pssm::{score_block, NCBISTDAA_TO_AMINOACID};
use crate::common::GapEditOp;
use crate::config::ScoringMatrix;
use crate::core::psi::{
    self, KarlinBlk, PsiDiagnosticsRequest, PsiError, PsiMsa, PsiMsaCell, PsiPssm,
};
use crate::report::diag_log::Posts;
use crate::report::run_files::{numbered_pssm_path, RunFileOption, RunFiles};
use crate::report::serial::encoder::ReplacedChar;
use crate::report::serial::pssm::{
    FormatRpsDbParameters, ObjectId, Pssm, PssmFinalData, PssmIntermediateData, PssmParameters,
    PssmQuery, PssmWithParameters, SeqData, SeqEntry, SeqInst, Seqdesc,
};
use crate::seqid::ParsedSeqId;
use crate::utils::matrix::{aa_char_to_ncbistdaa, ncbistdaa, BLASTAA_SIZE, BLAST_SCORE_MIN};

/// psiblast's PSSM options as given on the command line.
#[derive(Debug, Clone, Default)]
pub struct PsiblastPssmOptions {
    pub save_pssm_after_last_round: bool,
    pub save_each_pssm: bool,
    pub out_pssm: Option<std::path::PathBuf>,
    pub out_ascii_pssm: Option<std::path::PathBuf>,
    pub pseudocount: i32,
    /// `-in_pssm`: the query as a PSSM file (`algorithm::psiblast::in_pssm`).
    pub in_pssm: Option<std::path::PathBuf>,
    /// `-in_msa`: the query as an alignment, made into a PSSM with the options
    /// (`algorithm::psiblast::in_msa`).
    pub in_msa: Option<super::in_msa::MsaInput>,
    /// The run's `-save_each_pssm` numbers (`PsiblastArgs::pssm_versions`).
    pub versions: PssmVersions,
    /// The queries that the call's checks of its PSSM files cover (`PsiblastArgs::pssm_check`).
    pub check_scope: PssmCheckScope,
    /// The rounds that the round driver runs (`algorithm::psiblast::rounds`): `-num_iterations`
    /// when it is not 1 (0: until convergence), or 1 with `-in_pssm` and a PSSM file (the input
    /// PSSM is written before round 1); `None` for the one search of today's call.
    pub rounds: Option<u32>,
    /// Where the run writes its PSSM output files (`RunFiles::Disk` on CLI/library,
    /// `RunFiles::Receiver` in LOSAT Web, `RunFiles::unkept` in the rerun of a joined archive).
    /// No NCBI counterpart: NCBI writes files.
    pub run_files: crate::report::run_files::RunFiles,
    /// `-phi_pattern`: the pattern file of a PHI-BLAST round 1 (`algorithm::phi_search`), read
    /// with the options (`BlastpArgs::check_options`).
    pub phi_pattern: Option<std::path::PathBuf>,
    /// The library API's pattern (`api::Inputs::phi_pattern`, item PS8b): the bytes of the
    /// pattern file, read in place of `phi_pattern`'s file (the parser's name for it).
    pub phi_pattern_bytes: Option<std::sync::Arc<[u8]>>,
}

impl PartialEq for PsiblastPssmOptions {
    fn eq(&self, other: &Self) -> bool {
        self.save_pssm_after_last_round == other.save_pssm_after_last_round
            && self.save_each_pssm == other.save_each_pssm
            && self.out_pssm == other.out_pssm
            && self.out_ascii_pssm == other.out_ascii_pssm
            && self.pseudocount == other.pseudocount
            && self.in_pssm == other.in_pssm
            && self.in_msa == other.in_msa
            && self.versions == other.versions
            && self.check_scope == other.check_scope
            && self.rounds == other.rounds
            && self.phi_pattern == other.phi_pattern
            && self.phi_pattern_bytes == other.phi_pattern_bytes
    }
}

impl Eq for PsiblastPssmOptions {}

/// A run that writes the PSSM of each query whose round-1 results have alignments.
#[derive(Debug, Clone)]
pub struct PssmRequest {
    /// `-out_pssm`, as given: the ASN.1 text PSSM (`SaveCheckpoint`).
    pub asn_path: Option<std::path::PathBuf>,
    /// `-out_ascii_pssm`, as given (`SaveAsciiPssm`).
    pub ascii_path: Option<std::path::PathBuf>,
    /// `-save_each_pssm`: the files are `F.1`, `F.2`, ... (`CAutoOutputFileReset` with versions).
    pub save_each: bool,
    /// `-pseudocount` (`PSIBlastOptions::pseudo_count`).
    pub pseudocount: i32,
    /// The run's numbers of the files of `-save_each_pssm` (`PssmVersions`).
    pub versions: PssmVersions,
    /// Where the run writes its PSSM output files (`RunFiles::Disk` on CLI/library,
    /// `RunFiles::Receiver` in LOSAT Web, `RunFiles::unkept` in the rerun of a joined archive).
    /// No NCBI counterpart: NCBI writes files.
    pub run_files: crate::report::run_files::RunFiles,
}

impl PartialEq for PssmRequest {
    fn eq(&self, other: &Self) -> bool {
        self.asn_path == other.asn_path
            && self.ascii_path == other.ascii_path
            && self.save_each == other.save_each
            && self.pseudocount == other.pseudocount
            && self.versions == other.versions
    }
}

impl Eq for PssmRequest {}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1304-1318
/// The next number of each of a run's two PSSM streams under `-save_each_pssm`
/// (`CAutoOutputFileReset::m_Version` of `-out_pssm`'s and of `-out_ascii_pssm`'s, from 1). NCBI's
/// argument object makes the two streams once per run, so their numbers go on over the run's
/// queries and rounds. The clones of one `PssmVersions` share its numbers: the library's
/// `run_batches`, whose query batches are calls of their own, gives every batch the run's
/// (`api::batches`); a command line's run has one.
#[derive(Clone)]
pub struct PssmVersions {
    asn: Version,
    ascii: Version,
    /// The `ofstream` of `-out_ascii_pssm`'s last save (`pssm_save::AsciiStream`).
    ascii_stream: super::pssm_save::AsciiStream,
}

/// The two numbers only: the stream is the run's state, not an option of it, and the options'
/// golden (`cli::reader::options_tests`) lists the options.
impl std::fmt::Debug for PssmVersions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PssmVersions")
            .field("asn", &self.asn)
            .field("ascii", &self.ascii)
            .finish()
    }
}

/// The next number of one PSSM stream, shared by the clones of its `PssmVersions`.
type Version = std::sync::Arc<std::sync::atomic::AtomicU32>;

impl Default for PssmVersions {
    fn default() -> Self {
        let first = || Version::new(std::sync::atomic::AtomicU32::new(1));
        Self {
            asn: first(),
            ascii: first(),
            ascii_stream: Default::default(),
        }
    }
}

impl PssmVersions {
    /// The streams of the library's batches (`pssm_save::AsciiStream::of_batches`).
    pub(crate) fn of_batches() -> Self {
        Self {
            ascii_stream: super::pssm_save::AsciiStream::of_batches(),
            ..Self::default()
        }
    }

    /// The deletion of the run's `-out_ascii_pssm` stream by the command line's application
    /// object after a run that ended without an error (`pssm_save::AsciiStream::end`): `Err`
    /// (`BLAST failed to write output`, exit status 6) where a save of the run failed.
    pub(crate) fn end(&self) -> Result<()> {
        self.ascii_stream.end()
    }

    /// The next numbers of the two streams.
    fn next(&self) -> [u32; 2] {
        use std::sync::atomic::Ordering;
        [
            self.asn.load(Ordering::SeqCst),
            self.ascii.load(Ordering::SeqCst),
        ]
    }
}

/// Which queries a call's check of its PSSM files before its search covers
/// (`blastp::blast_engine::check_psiblast_pssm_files`: the names, `check_pssm_files`; a query title
/// with a byte that NCBI's stream replaces is written as NCBI writes it, `file_posts`). The command
/// line reads all its queries after its prologs and checks them once, after the refusal of the
/// strategy file at its first query batch's request, before that batch's search; the library's
/// `run_batches`, whose batches are calls of their own, has its first batch make the run's check,
/// where the command line makes it, and the later batches none (`api::batches`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub enum PssmCheckScope {
    /// The call's own records (the command line, the library's `run`, `run_collect`,
    /// `run_to_file`).
    #[default]
    Call,
    /// The run's: its number of query records.
    Run { queries: usize },
    /// Checked by the run's first batch.
    Checked,
}

/// Two `PssmVersions` are the same where their next numbers are.
impl PartialEq for PssmVersions {
    fn eq(&self, other: &Self) -> bool {
        self.next() == other.next()
    }
}

impl Eq for PssmVersions {}

impl PssmRequest {
    /// The run's streams of `-out_pssm` and of `-out_ascii_pssm` (`CAutoOutputFileReset`), each
    /// where it is requested: with `-save_each_pssm` they number their files with the run's
    /// numbers (`versions`).
    pub(crate) fn streams(&self) -> [Option<OutputFileReset>; 2] {
        let stream = |path: Option<&std::path::Path>, version: &Version| {
            path.map(|path| OutputFileReset::new(path, self.save_each.then(|| version.clone())))
        };
        [
            stream(self.asn_path.as_deref(), &self.versions.asn),
            stream(self.ascii_path.as_deref(), &self.versions.ascii),
        ]
    }

    /// The run's stream of `-out_ascii_pssm` since its last save (`pssm_save::save_ascii`).
    pub(crate) fn ascii_stream(&self) -> super::pssm_save::AsciiStream {
        self.versions.ascii_stream.clone()
    }

    /// The diagnostics the engine computes (`PSIDiagnosticsRequestNewEx` with `SaveAsciiPssm`).
    pub(crate) fn diagnostics(&self) -> PsiDiagnosticsRequest {
        PsiDiagnosticsRequest::new_ex(self.ascii_path.is_some())
    }
}

impl PsiblastPssmOptions {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1283-1303
    // `CPsiBlastArgs::ExtractAlgorithmOptions` runs after the composition-based statistics
    // handler's (psiblast_args.cpp:102-110, the order of `m_Args`) and before `Validate`
    // (blast_args.cpp:3826-3832).
    pub(crate) fn check(&self) -> Result<()> {
        let no_file = self.out_pssm.is_none() && self.out_ascii_pssm.is_none();
        if self.save_pssm_after_last_round && no_file {
            return Err(crate::blastinput::app::options_error(
                "save_pssm_after_last_round option requires out_pssm or out_ascii_pssm",
            ));
        }
        if self.save_each_pssm && no_file {
            return Err(crate::blastinput::app::options_error(
                "save_each_pssm option requires out_pssm or out_ascii_pssm",
            ));
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:304-321
    // With one round (`itr` is false after it), the PSSM is computed only with
    // `-save_pssm_after_last_round`, and `SavePssmToFile` writes the files of `-out_pssm` and
    // `-out_ascii_pssm` (`SaveCheckpoint`, `SaveAsciiPssm`).
    // With more rounds the driver writes the files (`rounds::RoundFiles`), not the search.
    pub(crate) fn request(&self) -> Option<PssmRequest> {
        // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:270-310
        // A PHI-BLAST round makes no PSSM (only a PSI round computes the next one), so one round
        // saves none.
        if self.rounds.is_some()
            || self.phi_pattern.is_some()
            || !self.save_pssm_after_last_round
            || (self.out_pssm.is_none() && self.out_ascii_pssm.is_none())
        {
            return None;
        }
        Some(PssmRequest {
            asn_path: self.out_pssm.clone(),
            ascii_path: self.out_ascii_pssm.clone(),
            save_each: self.save_each_pssm,
            pseudocount: self.pseudocount,
            versions: self.versions.clone(),
            run_files: self.run_files.clone(),
        })
    }

    /// Whether the run is PHI-BLAST's (`-phi_pattern`: a file, or the library's bytes).
    pub(crate) fn is_phi(&self) -> bool {
        self.phi_pattern.is_some() || self.phi_pattern_bytes.is_some()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-321 (cited at
    // `TaxNameReads::of_format`)
    /// What decides whether the run looks its subjects' names up (`archive_after_prefetch`:
    /// `ResolvedBlastpArgs::archive_after_prefetch`).
    pub(crate) fn tax_name_reads(
        &self,
        archive_after_prefetch: bool,
    ) -> crate::algorithm::common::database::TaxNameReads {
        crate::algorithm::common::database::TaxNameReads {
            archive_after_prefetch,
            one_round: self.rounds.is_none_or(|rounds| rounds == 1),
            save_last: self.save_pssm_after_last_round,
            phi: self.is_phi(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248 (cited at
    // `in_pssm_files`: the loop writes the PSSM of each round at its start, the input PSSM of
    // `-in_pssm` in round 1)
    /// Whether the run can write a PSSM file: the PSSM after the last round (`request`), or one
    /// of the rounds' (`rounds`: at the start of each round after the first, and with `-in_pssm`
    /// before round 1).
    pub(crate) fn writes_files(&self) -> bool {
        self.request().is_some()
            || (self.rounds.is_some() && (self.out_pssm.is_some() || self.out_ascii_pssm.is_some()))
    }
}

/// The failure of the PSSM of the searched query `query` (an error that NCBI's psiblast raises
/// after that query's report, when it computes or saves its PSSM, or LOSAT's refusal of a PSSM
/// that NCBI makes there and LOSAT does not make as NCBI: its reads take a found query's letters,
/// line RG item X7): the run reports the queries up to it without the epilog, then fails with
/// `error` (`blast_engine.rs` `search_after_formatter`).
#[derive(Debug)]
pub(crate) struct PssmStop {
    pub(crate) query: usize,
    pub(crate) error: anyhow::Error,
    /// The PSSM files of the queries before it, which NCBI has written: LOSAT writes them after
    /// the reports of the queries up to it (`PssmFiles::take_read_warnings`).
    pub(crate) files: PssmFiles,
}

impl std::fmt::Display for PssmStop {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.error)
    }
}

impl std::error::Error for PssmStop {}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:216-220
pub(crate) fn blast_options_error(message: &str) -> anyhow::Error {
    crate::cli::NativeError {
        exit: 1,
        message: format!("{OPTIONS_ERROR} {message}\n").into(),
    }
    .into()
}

/// One Seq-align of a query's round-1 results, in the order of the Seq-align set: the subject
/// (`hsp.s_idx`), the e-value, the 0-based starts in the query and subject records and the
/// alignment's operations.
pub(crate) struct PssmAlignment<'a> {
    pub(crate) subject: u32,
    pub(crate) e_value: f64,
    pub(crate) q_start: usize,
    pub(crate) s_start: usize,
    pub(crate) q_length: usize,
    pub(crate) ops: Option<&'a [GapEditOp]>,
}

/// The E-value that the PSSM reads of an HSP (`GetLowestEvalue`: the lowest `e_value` or `sum_e`
/// score of the Seq-align, at most `BLAST_EXPECT_VALUE` 10, and 10 where it has none,
/// `seqalign_evalue_absent`); any other value of 1e-180 or less, a negative one of a database
/// with a negative size too, is 0 in it. The one owner of the inclusion test of a round
/// (`psi_round::included`) and of the PSSM's multiple alignment (`input_msa`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:512-545
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:158
pub(crate) fn seqalign_pssm_evalue(e_value: f64) -> f64 {
    const BLAST_EXPECT_VALUE: f64 = 10.0;
    if crate::report::serial::seqalign::seqalign_evalue_absent(e_value) {
        return BLAST_EXPECT_VALUE;
    }
    crate::report::serial::seqalign::seqalign_evalue(e_value).min(BLAST_EXPECT_VALUE)
}

impl<'a> PssmAlignment<'a> {
    /// The Seq-align of the BLASTP HSP `hsp` (1-based ends), whose query starts `q_shift` letters
    /// into the query's record (`-query_loc`).
    pub(crate) fn of_hsp(
        hsp: &'a crate::algorithm::blastp::hsp::BlastpHsp,
        q_shift: usize,
    ) -> Self {
        PssmAlignment {
            subject: hsp.s_idx,
            e_value: crate::report::serial::seqalign::seqalign_evalue(hsp.e_value),
            q_start: hsp.q_start - 1 + q_shift,
            s_start: hsp.s_start - 1,
            q_length: hsp.q_end + 1 - hsp.q_start,
            ops: hsp.gap_info.as_deref(),
        }
    }

    /// The fewest letters of a Bioseq from which NCBI's read of the Seq-align's subject range
    /// takes letters (`x_GetSubjectSequence`'s `CSeqVector` of that range, cited at `input_msa`):
    /// the end of the range; a shorter one throws, and the read gets none. The one rule of
    /// `input_msa` and of LOSAT's refusal of a read held by another sequence
    /// (`ListedTitles::pssm_holds` of BLASTP; review 5 of line DBID pfoff-4, H1).
    pub(crate) fn subject_end(&self) -> usize {
        self.s_start + subject_span(self)
    }
}

/// One query's Seq-aligns as the PSSM reads them ([`PssmAlignment`], in their order), kept apart
/// from the hit lists: psiblast makes a round's PSSMs after the round's reports, where NCBI reads
/// the subjects' letters for them (`ComputePssmForNextIteration`, cited at
/// `blast_engine::report_prep::report_values`), from the Seq-aligns before the formatter's cut,
/// which the reports' hit lists no longer hold by then. Only what `input_msa` reads is kept: each
/// included Seq-align, and of the others the last one before an included one, by its subject alone
/// (whether the included one opens a row of the multiple alignment); one flat list of the
/// operations, of exact size (review 1 of line DBID hr-3, M1). The call drops it once its PSSMs
/// are made.
#[derive(Default)]
pub(crate) struct PssmSeqAligns {
    kept: Vec<KeptAlignment>,
    ops: Vec<GapEditOp>,
    /// Whether the query has a Seq-align (a query without one makes no PSSM).
    any: bool,
}

/// A [`PssmAlignment`] of [`PssmSeqAligns`]: its operations are `ops[start..end]` of the list
/// (`None` for an ungapped one, and for one that is not included, of which only the subject and
/// the E-value are kept).
struct KeptAlignment {
    subject: u32,
    e_value: f64,
    q_start: usize,
    s_start: usize,
    q_length: usize,
    ops: Option<(u32, u32)>,
}

impl PssmSeqAligns {
    /// The Seq-aligns `alignments`, in their order, of which the PSSM includes those whose
    /// E-value is below `inclusion_ethresh` (`input_msa`'s rule).
    pub(crate) fn of<'a, I>(alignments: I, inclusion_ethresh: f64) -> Self
    where
        I: IntoIterator<Item = PssmAlignment<'a>>,
        I::IntoIter: Clone,
    {
        let alignments = alignments.into_iter();
        let included = |alignment: &PssmAlignment<'_>| {
            seqalign_pssm_evalue(alignment.e_value) < inclusion_ethresh
        };
        // The sizes first, so that each list is allocated once, exactly.
        let (mut kept, mut ops, mut before, mut any) = (0usize, 0usize, false, false);
        for alignment in alignments.clone() {
            any = true;
            if included(&alignment) {
                kept += 1 + usize::from(before);
                ops += alignment.ops.map_or(0, <[GapEditOp]>::len);
                before = false;
            } else {
                before = true;
            }
        }
        let mut aligns = Self {
            kept: Vec::with_capacity(kept),
            ops: Vec::with_capacity(ops),
            any,
        };
        let mut before = None;
        for alignment in alignments {
            if !included(&alignment) {
                before = Some(KeptAlignment {
                    subject: alignment.subject,
                    e_value: alignment.e_value,
                    q_start: 0,
                    s_start: 0,
                    q_length: 0,
                    ops: None,
                });
                continue;
            }
            aligns.kept.extend(before.take());
            let ops = alignment.ops.map(|ops| {
                let start = aligns.ops.len() as u32;
                aligns.ops.extend_from_slice(ops);
                (start, aligns.ops.len() as u32)
            });
            aligns.kept.push(KeptAlignment {
                subject: alignment.subject,
                e_value: alignment.e_value,
                q_start: alignment.q_start,
                s_start: alignment.s_start,
                q_length: alignment.q_length,
                ops,
            });
        }
        aligns
    }

    /// The subjects that the PSSM includes (`input_msa`'s rule, `inclusion_ethresh`), whose
    /// letters it reads: each once, by subject index.
    pub(crate) fn included_subjects(&self, inclusion_ethresh: f64) -> Vec<u32> {
        self.kept
            .iter()
            .filter(|kept| seqalign_pssm_evalue(kept.e_value) < inclusion_ethresh)
            .map(|kept| kept.subject)
            .collect::<std::collections::BTreeSet<u32>>()
            .into_iter()
            .collect()
    }

    /// The subject of each Seq-align whose letters the PSSM cannot read by `subject`, in their
    /// order: `query_pssm`'s `unread`, without the PSSM.
    pub(crate) fn unread<'s>(
        &self,
        inclusion_ethresh: f64,
        subject: &dyn Fn(u32) -> Result<Option<Cow<'s, [u8]>>>,
    ) -> Result<Vec<u32>> {
        let mut unread = Vec::new();
        for alignment in self.alignments() {
            if seqalign_pssm_evalue(alignment.e_value) < inclusion_ethresh
                && read_letters(subject, &alignment)?.is_none()
            {
                unread.push(alignment.subject);
            }
        }
        Ok(unread)
    }

    /// The Seq-aligns, in their order.
    pub(crate) fn alignments(&self) -> Vec<PssmAlignment<'_>> {
        self.kept
            .iter()
            .map(|kept| PssmAlignment {
                subject: kept.subject,
                e_value: kept.e_value,
                q_start: kept.q_start,
                s_start: kept.s_start,
                q_length: kept.q_length,
                ops: kept
                    .ops
                    .map(|(start, end)| &self.ops[start as usize..end as usize]),
            })
            .collect()
    }

    /// Whether there is no Seq-align (a query without alignments makes no PSSM).
    pub(crate) fn is_empty(&self) -> bool {
        !self.any
    }
}

/// The Karlin-Altschul blocks of the round's ancillary data (`CBlastAncillaryData`, the blocks of
/// the query's context): `kbp_std`, `kbp_gap`, `kbp_psi` and `kbp_gap_psi`. In the first round
/// the PSI blocks are copies of the standard ones (`kbp_psi` and `kbp_gap_psi` of the search's
/// score block are its standard blocks, blast_setup.c:114-120); in a round that searched a PSSM
/// they are the PSSM's, and `kbp_gap` is `kbp_gap_psi` (blast_setup.c:113-126, cited at
/// `algorithm::pssm_search`). After PHI-BLAST's round 1 there are no PSI blocks (`None`, item
/// PS8b: `psi_round::next_pssm`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:99-111
#[derive(Debug, Clone, Copy)]
pub(crate) struct PssmAncillary {
    pub(crate) ungapped: KarlinBlk,
    pub(crate) gapped: KarlinBlk,
    pub(crate) psi_ungapped: Option<KarlinBlk>,
    pub(crate) psi_gapped: Option<KarlinBlk>,
}

/// The query of a PSSM: its letters (the whole record, without masks), its Seq-align id
/// (`fasta_query_id` of a FASTA query, or the first Seq-id of the PSSM query of `-in_pssm`) and
/// its title.
pub(crate) struct PssmQueryRecord<'a> {
    pub(crate) letters: &'a [u8],
    pub(crate) id: &'a ParsedSeqId,
    pub(crate) title: &'a [u8],
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:150-155
/// The Seq-id of the PSSM of FASTA query `record`, the `ordinal`-th of the run (1-based): its
/// Seq-align id, the local id `Query_<ordinal>`, or with `-parse_deflines` the id NCBI's Seq-aligns
/// take of those it read (`BelievedIds::best`: of `gi|4504347|ref|NP_000549.1|` the gi alone; a
/// repeated query's own record's, `FastaRecord::seq_loc_believed`).
pub(crate) fn fasta_query_id(
    record: &crate::blastinput::fasta_reader::FastaRecord,
    ordinal: usize,
) -> ParsedSeqId {
    match record.seq_loc_believed() {
        Some(ids) => ids.best.clone(),
        None => ParsedSeqId::Local(ObjectId::Str(format!("Query_{ordinal}").into_bytes())),
    }
}

/// The scoring of the search that the PSSM records: the matrix as named (`-matrix`, any case)
/// and the gap costs.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PssmScoring<'a> {
    pub(crate) matrix: ScoringMatrix,
    pub(crate) matrix_name: &'a str,
    pub(crate) gap_open: i32,
    pub(crate) gap_extend: i32,
}

/// The files of one query's PSSM: the ASN.1 text with `-out_pssm`, the ASCII PSSM with
/// `-out_ascii_pssm`.
#[derive(Debug)]
pub(crate) struct QueryPssm {
    /// The `PssmWithParameters` of the PSSM, made for its ASN.1 text (`-out_pssm`) and for
    /// psiblast's archive (outfmt 11), whose request of the round that searches the PSSM holds it
    /// (`PsiSearch::archive_pssm`); `None` when neither is written.
    pub(crate) object: Option<std::sync::Arc<PssmWithParameters>>,
    pub(crate) asn: Option<Vec<u8>>,
    /// NCBI's posts of the bytes that its stream replaces in the ASN.1 text (a query title
    /// outside the visible ASCII range; `report::serial::pssm::asn_text_posting`), which come
    /// with each write of the file (`file_posts`).
    pub(crate) asn_posts: Vec<ReplacedChar>,
    pub(crate) ascii: Option<super::pssm_save::InsertedText>,
    /// The engine's PSSM, which the next round searches (`algorithm::psiblast::rounds`).
    pub(crate) engine: PsiPssm,
}

/// The PSSM of one query (`ComputePssmForNextIteration`) and its files: the ASN.1 text
/// (`x_PSIMatrix2Asn1`, `PsiBlastAddAncillaryPssmData` and `MSerial_AsnText`) and the ASCII
/// PSSM (`PrintAsciiPssm`), as requested. The inputs are the query, its Seq-aligns, the letters
/// that NCBI's scope gives by their Seq-align ids (the subject of index `s_idx`: in NCBIstdaa, the
/// record's own or another sequence's, `None` for no sequence; `Err` for LOSAT's internal error of
/// a record without letters) and the keys of those ids (the key of index `s_idx`,
/// `rounds::SetKey`), the round's ancillary data, and the gapped block of the matrix and gap
/// costs (`gapped`, the score block's `kbp_gap_std[0]`). `unread` receives the subject of each
/// Seq-align whose letters cannot be read, in order (NCBI's warning `Failed to retrieve
/// sequence`, `input_msa`), also where the PSSM then fails. `archive`: the run's archive holds the
/// PSSM's object (`QueryPssm::object`). `app`: the program (psiblast, or deltablast in its rounds
/// after the first), which LOSAT's refusals name.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast.cpp:110-150
// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:380-404
// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:131-148
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1577-1600
// Every check of `PSIBlastOptionsValidate`, in its order (the options are never NULL here). The
// search before it does not check the inclusion threshold: nothing else calls this function, so
// a run with `-inclusion_ethresh 0` reports the query first. The ASCII PSSM prints the ancillary
// data's blocks; the ASN.1 PSSM keeps those of the scaling (`core::psi`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:894-903
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:98-99,166-170 and 166-171
// The MSA's query row and the PSSM's query Bioseq, which `PrintAsciiPssm` prints, are both the
// search's buffer (`GetBlastSequence` with `eBlastEncodingProtein`): an O is X in both. That is
// the only letter the buffer changes from the record's NCBIstdaa letters, and
// `encode_protein_sequence` makes the same change, so the letters are the buffer's (NCBI
// 2.17.0 and LOSAT give the same PSSMs for a query with lower-case letters, a lower-case o, and
// a `-` that the FASTA reader drops). The query has one title (the FASTA reader's), empty when
// the definition line has none, and `CPsiBlastInputData` writes it as the Bioseq's title also
// when it is empty.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn query_pssm<'s>(
    request: &PssmRequest,
    scoring: PssmScoring<'_>,
    gapped: KarlinBlk,
    inclusion_ethresh: f64,
    query: PssmQueryRecord<'_>,
    alignments: &[PssmAlignment<'_>],
    subject: &dyn Fn(u32) -> Result<Option<Cow<'s, [u8]>>>,
    key: &dyn Fn(u32) -> SetKey,
    ancillary: PssmAncillary,
    unread: &mut Vec<u32>,
    archive: bool,
    app: BlastpApp,
) -> Result<QueryPssm> {
    let mut sbp = score_block(scoring.matrix, gapped)?;
    if let Some(psi_gapped) = ancillary.psi_gapped {
        sbp.set_ungapped_statistical_params(psi_gapped);
    }
    let encoded = crate::algorithm::blastp::encoding::encode_protein_sequence(query.letters);
    let letters = &encoded.aa_seq[1..=encoded.aa_len];
    let msa = input_msa(
        letters,
        alignments,
        subject,
        key,
        inclusion_ethresh,
        unread,
        app,
    )?;
    if request.pseudocount < 0 {
        return Err(blast_options_error(
            "IPssmInputData returns invalid PSIBlastOptions: Pseudo count must be greater than or equal to 0",
        ));
    }
    if inclusion_ethresh <= 0.0 {
        return Err(blast_options_error(
            "IPssmInputData returns invalid PSIBlastOptions: Inclusion threshold must be greater than 0",
        ));
    }
    let pssm =
        psi::create_pssm_with_diagnostics(msa, request.pseudocount, &sbp, request.diagnostics());
    // (The engine of a stopped call ends early.)
    crate::utils::stop::check()?;
    let pssm =
        pssm.map_err(|error| crate::blastinput::app::engine_error(error_code_to_string(error)))?;
    let object = (request.asn_path.is_some() || archive).then(|| {
        std::sync::Arc::new(pssm_with_parameters(
            &pssm,
            letters,
            &query,
            scoring,
            request.pseudocount,
        ))
    });
    let (asn, asn_posts) = match (&request.asn_path, &object) {
        (Some(_), Some(value)) => {
            let (asn, posts) = crate::report::serial::pssm::asn_text_posting(value)
                .map_err(|error| anyhow::anyhow!("{error}"))?;
            (Some(asn), posts)
        }
        _ => (None, Vec::new()),
    };
    let ascii = request
        .ascii_path
        .as_ref()
        .map(|_| print_ascii_pssm(&pssm, letters, ancillary));
    Ok(QueryPssm {
        object,
        asn,
        asn_posts,
        ascii,
        engine: pssm,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:632-661
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:101-130 (`s_AddSeqTitleToPssm`)
/// The files of deltablast's PSSM of the conserved domains (`CPssmEngine::Run` of a
/// `CCddInputData`, `x_PSIMatrix2Asn1` without the ancillary data): its ASN.1 text carries the
/// query's Bioseq, with the descriptors `s_AddSeqTitleToPssm` adds only when `-out_pssm` is given
/// (the FASTA reader's `DefLine` user object, `defline` as read, then the title; `CCddInputData`
/// itself is given no title, deltablast.cpp:116-125), the pseudocount 0 and the matrix's name; the
/// ASCII PSSM is the one of a PSSM file (`in_pssm_files::ascii_pssm`).
pub(crate) fn cdd_query_pssm(
    request: &PssmRequest,
    pssm: PsiPssm,
    letters: &[u8],
    query: PssmQueryRecord<'_>,
    defline: &[u8],
    matrix_name: &str,
) -> Result<QueryPssm> {
    let object = (request.asn_path.is_some() || request.ascii_path.is_some()).then(|| {
        let descr = request.asn_path.is_some().then(|| {
            vec![
                fasta_defline_descriptor(defline),
                Seqdesc::Title(query.title.to_vec()),
            ]
        });
        let entry = SeqEntry::Seq(Box::new(PssmQuery {
            ids: vec![query.id.clone()],
            descr,
            inst: SeqInst::new(
                ("raw", 2),
                ("aa", 3),
                Some(letters.len() as u32),
                Some(SeqData::Ncbistdaa(letters.to_vec())),
            ),
            annot: None,
        }));
        msa_pssm_with_parameters(&pssm, letters.len(), Some(entry), matrix_name)
    });
    let (asn, asn_posts) = match (&request.asn_path, &object) {
        (Some(_), Some(value)) => {
            let (asn, posts) = crate::report::serial::pssm::asn_text_posting(value)
                .map_err(|error| anyhow::anyhow!("{error}"))?;
            (Some(asn), posts)
        }
        _ => (None, Vec::new()),
    };
    let ascii = match (&request.ascii_path, &object) {
        (Some(_), Some(value)) => Some(super::in_pssm_files::ascii_pssm(value)),
        _ => None,
    };
    Ok(QueryPssm {
        object: object.map(std::sync::Arc::new),
        asn,
        asn_posts,
        ascii,
        engine: pssm,
    })
}

/// The descriptor that `CFastaReader` adds to a Bioseq: a `user` object of the type
/// `CFastaReader` with the field `DefLine` holding `NStr::PrintableString` of the definition line
/// as read.
// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:598-602
fn fasta_defline_descriptor(defline: &[u8]) -> Seqdesc {
    use crate::report::serial::asn_types::{member_index, members, table::named, Value};
    let object_id_str = |text: &[u8]| {
        Value::Choice(
            member_index(named::OBJECT_ID, "str") as u16,
            Box::new(Value::Str(text.to_vec())),
        )
    };
    let data_type = members(named::USER_FIELD)[member_index(named::USER_FIELD, "data")].ty;
    let field = Value::Sequence(vec![
        (
            member_index(named::USER_FIELD, "label") as u16,
            object_id_str(b"DefLine"),
        ),
        (
            member_index(named::USER_FIELD, "data") as u16,
            Value::Choice(
                member_index(data_type, "str") as u16,
                Box::new(Value::Str(
                    crate::ncbi_str::printable_string(defline).into_owned(),
                )),
            ),
        ),
    ]);
    let user = Value::Sequence(vec![
        (
            member_index(named::USER_OBJECT, "type") as u16,
            object_id_str(b"CFastaReader"),
        ),
        (
            member_index(named::USER_OBJECT, "data") as u16,
            Value::List(vec![field]),
        ),
    ]);
    Seqdesc::Other(Value::Choice(
        member_index(named::SEQDESC, "user") as u16,
        Box::new(user),
    ))
}

/// The `PssmWithParameters` of a PSSM (`x_PSIMatrix2Asn1` with its query, then
/// `PsiBlastAddAncillaryPssmData`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:632-661
// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:684-778
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:426-433
// psiblast's options have no IMPALA scaling (`scalingFactor` is not set), and its diagnostics
// request never asks for the residue frequencies or the independent observations. The interval
// sizes and numbers of matching sequences are `Uint4` pushed to a `vector<int>`.
fn pssm_with_parameters(
    pssm: &PsiPssm,
    letters: &[u8],
    query: &PssmQueryRecord<'_>,
    scoring: PssmScoring<'_>,
    pseudocount: i32,
) -> PssmWithParameters {
    let entry = SeqEntry::Seq(Box::new(PssmQuery {
        ids: vec![query.id.clone()],
        descr: Some(vec![Seqdesc::Title(query.title.to_vec())]),
        inst: SeqInst::new(
            ("raw", 2),
            ("aa", 3),
            Some(letters.len() as u32),
            Some(SeqData::Ncbistdaa(letters.to_vec())),
        ),
        annot: None,
    }));
    PssmWithParameters {
        pssm: pssm_object(pssm, letters.len(), Some(entry)),
        params: Some(PssmParameters {
            pseudocount: Some(pseudocount),
            rpsdbparams: Some(FormatRpsDbParameters {
                matrix_name: scoring.matrix_name.to_ascii_uppercase().into_bytes(),
                gap_open: Some(scoring.gap_open),
                gap_extend: Some(scoring.gap_extend),
            }),
            ..PssmParameters::default()
        }),
    }
}

/// The `PssmWithParameters` that `CPssmEngine::Run` returns for an alignment (`-in_msa`): the
/// engine's `x_PSIMatrix2Asn1` with the options' diagnostics and the query Bioseq (`entry`, none
/// when the alignment holds no Bioseq of the query's letters), whose parameters are the
/// pseudocount of the default PSI-BLAST options (0) and the matrix's name in capitals; the gap
/// costs are `PsiBlastAddAncillaryPssmData`'s, which this path does not call.
pub(crate) fn msa_pssm_with_parameters(
    pssm: &PsiPssm,
    columns: usize,
    entry: Option<SeqEntry>,
    matrix_name: &str,
) -> PssmWithParameters {
    PssmWithParameters {
        pssm: pssm_object(pssm, columns, entry),
        params: Some(PssmParameters {
            pseudocount: Some(0),
            rpsdbparams: Some(FormatRpsDbParameters {
                matrix_name: matrix_name.to_ascii_uppercase().into_bytes(),
                gap_open: None,
                gap_extend: None,
            }),
            ..PssmParameters::default()
        }),
    }
}

/// `x_PSIMatrix2Asn1`'s `CPssm`: the scores, the Karlin-Altschul values and the diagnostics of
/// `pssm`, with the query `entry`.
fn pssm_object(pssm: &PsiPssm, columns: usize, entry: Option<SeqEntry>) -> Pssm {
    let by_column =
        |rows: &[[f64; BLASTAA_SIZE]]| -> Vec<f64> { rows.iter().flatten().copied().collect() };
    let diagnostics = &pssm.diagnostics;
    let intermediate_data = PssmIntermediateData {
        res_freqs_per_pos: None,
        weighted_res_freqs_per_pos: diagnostics.weighted_residue_freqs.as_deref().map(by_column),
        freq_ratios: diagnostics
            .frequency_ratios
            .as_deref()
            .map(by_column)
            .unwrap_or_default(),
        information_content: diagnostics.information_content.clone(),
        gapless_column_weights: diagnostics.gapless_column_weights.clone(),
        sigma: diagnostics.sigma.clone(),
        interval_sizes: diagnostics
            .interval_sizes
            .as_ref()
            .map(|sizes| sizes.iter().map(|&size| size as i32).collect()),
        num_matching_seqs: diagnostics
            .num_matching_seqs
            .as_ref()
            .map(|counts| counts.iter().map(|&count| count as i32).collect()),
        num_indept_obsr: None,
    };
    Pssm {
        is_protein: Some(true),
        identifier: None,
        num_rows: BLASTAA_SIZE as i32,
        num_columns: columns as i32,
        row_labels: None,
        by_row: Some(false),
        query: entry,
        intermediate_data: Some(intermediate_data),
        final_data: Some(PssmFinalData {
            scores: pssm.scores.iter().flatten().copied().collect(),
            lambda: pssm.gapped.lambda,
            kappa: pssm.gapped.k,
            h: pssm.gapped.h,
            scaling_factor: None,
            lambda_ungapped: Some(pssm.ungapped.lambda),
            kappa_ungapped: Some(pssm.ungapped.k),
            h_ungapped: Some(pssm.ungapped.h),
            word_score_threshold: None,
        }),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:218-282
pub(crate) fn error_code_to_string(error: PsiError) -> &'static str {
    match error {
        PsiError::BadSeqWeights => "Error computing sequence weights",
        PsiError::PositiveAvgScore => "PSSM has positive average score",
        PsiError::NoAlignedSeqs => {
            "No sequences left after purging biased sequences in multiple sequence alignment"
        }
        PsiError::GapInQuery => "Gap found in query sequence",
        PsiError::UnalignedColumn => "Found column with no sequences aligned in it",
        PsiError::ColumnOfGaps => "Found column with only GAP residues",
        PsiError::StartingGap => "Found flanking gap at start of alignment",
        PsiError::EndingGap => "Found flanking gap at end of alignment",
        // `x_ErrorCodeToString` of `PSIERR_UNKNOWN`, which is -255 (blast_psi_priv.h:392).
        PsiError::Unknown => "Unknown error code returned from PSSM engine: -255",
        PsiError::NoMatrixFrequencyData => {
            "No matrix frequency ratios were found for requested matrix"
        }
        // NCBI crashes here; `-in_msa` refuses the run before any text is written.
        PsiError::NoUngappedKarlinBlock => {
            "The ungapped Karlin-Altschul block of the query is not available"
        }
        // `x_ErrorCodeToString(1)`: `_IMPALAScaleMatrix`'s status (makeprofiledb).
        PsiError::ImpalaScoreRange => "Unknown error code returned from PSSM engine: 1",
        // makeprofiledb refuses the PSSM before this text is written.
        PsiError::ScalingUndefined => "The scaling of the PSSM leaves defined behaviour",
        PsiError::BadProfile => "Errors in conserved domain profile",
        // (A stopped call ends before this text is written, `query_pssm`.)
        PsiError::Stopped => crate::utils::stop::Stopped::MESSAGE,
    }
}

/// The engine's input from the query and its Seq-aligns (`CPsiBlastInputData::Process`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:122-141
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:529-565
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:283-323
// The rows are the handles of the counted Seq-align ids (`key`: `rounds::SetKey`, compared as the
// handles are; `SetKey::check_handles`), and a Seq-align whose id `Match`es
// the previous Seq-align's id takes the previous row (`SetKey::matches`). So copies of one record
// that follow each other share a row (their later HSPs fill only cells left unaligned), and so do
// ids of two handles that `Match` (`gb|X|` and `gb|X.1|`), which leave the last row empty (line
// DBID weakbatch, review 2 H1 and DECISIONS 43 (4)).
// `msa_index` also moves on after a subject that is not counted, so an HSP below the threshold
// whose subject comes after one without such an HSP, before the first counted subject, can take
// `msa_index` past the rows NCBI allocates (one per counted handle), as can a copy of a record
// after another subject (one handle, two rows; NCBI BLAST+ 2.17.0 crashes, review 2 P3). NCBI then
// writes out of bounds (`_ASSERT` only), a failure without a checkable result: LOSAT refuses the
// PSSM there.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:343-354 and 440-450
// Each Seq-align reads its subject's range by the Seq-align id: the letters of the Bioseq that
// NCBI's scope gives for it (`subject`, the subject's own or another sequence's), and none where
// it gives no Bioseq or the range ends beyond that one's letters (probe of line DBID pssmread:
// one letter short fails, the same length and longer read that sequence's letters). Then the
// row becomes the query's letters, also over the cells that earlier Seq-aligns of the row filled,
// which the purge removes, and the subject goes to `unread` for the warning.
// The hit lists are sorted by their best e-value (`s_EvalueCompareHSPLists`), which puts the
// counted subjects first, but two e-values below 1.0e-180 compare as equal and those lists are
// then ordered by score, so with an inclusion threshold below 1.0e-180 the counted subjects are
// not shown to come first:
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1390-1395,3089-3101 and 3095-3102
/// `app`: psiblast, or deltablast in its rounds after the first (the refusal's names).
fn input_msa<'s>(
    query: &[u8],
    alignments: &[PssmAlignment<'_>],
    subject: &dyn Fn(u32) -> Result<Option<Cow<'s, [u8]>>>,
    key: &dyn Fn(u32) -> SetKey,
    inclusion_ethresh: f64,
    unread: &mut Vec<u32>,
    app: BlastpApp,
) -> Result<PsiMsa> {
    // One key for the following Seq-aligns of a subject.
    let subjects: Vec<(&[PssmAlignment<'_>], SetKey)> = alignments
        .chunk_by(|a, b| a.subject == b.subject)
        .map(|run| (run, key(run[0].subject)))
        .collect();
    let counted =
        |alignment: &PssmAlignment<'_>| seqalign_pssm_evalue(alignment.e_value) < inclusion_ethresh;
    let qualifying: std::collections::BTreeSet<&SetKey> = subjects
        .iter()
        .filter(|(run, _)| run.iter().any(counted))
        .map(|(_, key)| key)
        .collect();
    let mut msa = PsiMsa::new(query.len(), qualifying.len());
    for (cell, &letter) in msa.rows[0].iter_mut().zip(query) {
        *cell = PsiMsaCell {
            letter,
            is_aligned: true,
        };
    }
    let mut msa_index = 1;
    let mut last_sid: Option<&SetKey> = None;
    let aligned = (subjects.iter()).flat_map(|(run, key)| run.iter().map(move |one| (one, key)));
    for (alignment, current_sid) in aligned {
        if counted(alignment) {
            if last_sid.is_some_and(|last| !current_sid.matches(last)) {
                msa_index += 1;
            }
            let Some(row) = msa.rows.get_mut(msa_index) else {
                anyhow::bail!(
                    "an alignment past the last row of the PSSM's multiple alignment (a subject included by -inclusion_ethresh after one that is not, or a copy of a record after another subject, where NCBI BLAST+'s {} writes out of bounds) is not supported by LOSAT's {}",
                    app.ncbi_name(),
                    app.name()
                );
            };
            match read_letters(subject, alignment)? {
                Some(letters) => process_denseg(row, alignment, &letters),
                None => {
                    for (cell, &letter) in row.iter_mut().zip(query) {
                        *cell = PsiMsaCell {
                            letter,
                            is_aligned: true,
                        };
                    }
                    unread.push(alignment.subject);
                }
            }
        }
        last_sid = Some(current_sid);
    }
    Ok(msa)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
/// The letters that the PSSM reads for the included Seq-align `alignment` (`subject`, as
/// `input_msa`'s); `None` where the scope gives no sequence or one that ends before the range
/// does: the read throws, and NCBI warns of it (`unread`).
fn read_letters<'s>(
    subject: &dyn Fn(u32) -> Result<Option<Cow<'s, [u8]>>>,
    alignment: &PssmAlignment<'_>,
) -> Result<Option<Cow<'s, [u8]>>> {
    let letters = subject(alignment.subject)?;
    Ok(letters.filter(|letters| letters.len() >= alignment.subject_end()))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:363-408
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:425-447
// The subject's letters from the first aligned one on: an HSP's operations walk them from
// `s_start` (an HSP starts with aligned letters). An HSP without operations is ungapped.
fn process_denseg(row: &mut [PsiMsaCell], alignment: &PssmAlignment<'_>, subject: &[u8]) {
    let whole = [GapEditOp::Sub(alignment.q_length as u32)];
    let ops = match alignment.ops {
        Some(ops) if !ops.is_empty() => ops,
        _ => &whole[..],
    };
    let mut q = alignment.q_start;
    let mut s = alignment.s_start;
    for op in ops {
        match *op {
            GapEditOp::Del(n) => s += n as usize,
            GapEditOp::Ins(n) => {
                for cell in &mut row[q..q + n as usize] {
                    if !cell.is_aligned {
                        *cell = PsiMsaCell {
                            letter: ncbistdaa::GAP,
                            is_aligned: true,
                        };
                    }
                }
                q += n as usize;
            }
            GapEditOp::Sub(n) => {
                for (cell, &letter) in row[q..q + n as usize]
                    .iter_mut()
                    .zip(&subject[s..s + n as usize])
                {
                    if !cell.is_aligned {
                        *cell = PsiMsaCell {
                            letter,
                            is_aligned: true,
                        };
                    }
                }
                q += n as usize;
                s += n as usize;
            }
        }
    }
}

/// The subject letters that an HSP aligns, from its first: the length of the range that
/// `x_GetSubjectSequence` reads (the segments without a gap in the subject, cited at
/// `process_denseg`).
fn subject_span(alignment: &PssmAlignment<'_>) -> usize {
    match alignment.ops {
        Some(ops) if !ops.is_empty() => ops
            .iter()
            .map(|op| match *op {
                GapEditOp::Sub(n) | GapEditOp::Del(n) => n as usize,
                GapEditOp::Ins(_) => 0,
            })
            .sum(),
        _ => alignment.q_length,
    }
}

/// A subject record's letters in NCBIstdaa as its Bioseq holds them (the `CSeqVector` of
/// `CPsiBlastInputData::x_GetSubjectSequence`, cited at `process_denseg`): upper case, and O
/// stays O. The query's letters are not these: the PSSM's query is the search's buffer, in which
/// O is X (`query_pssm`).
pub(crate) fn ncbistdaa_letters(letters: &[u8]) -> Vec<u8> {
    letters
        .iter()
        .map(|&letter| aa_char_to_ncbistdaa(letter.to_ascii_uppercase()))
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:145-166
pub(super) const RESIDUE_ORDER: [usize; 20] = [
    1, 16, 13, 4, 3, 15, 5, 7, 8, 9, 11, 10, 12, 6, 14, 17, 18, 20, 22, 19,
];

/// `CBlastFormatUtil::PrintAsciiPssm` of a computed PSSM.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:191-327
// The scores matrix of `GetScores` has the 28 rows of NCBIstdaa (pssm_engine.cpp
// `x_PSIMatrix2Asn1` stores every row). The query's letters are those of the PSSM's query Bioseq
// (`GetQuerySequenceData`, blastfmtutil.cpp:253-255), which `CPsiBlastInputData` builds from the
// search's buffer, in which an O is X (cited at `query_pssm`): `query` is that buffer, so an O
// of the record prints as X and takes the X branch of the gapless weight. The diagnostics it
// reads are those that `-out_ascii_pssm` asks for (`PssmRequest::diagnostics`).
pub(crate) fn print_ascii_pssm(
    pssm: &PsiPssm,
    query: &[u8],
    ancillary: PssmAncillary,
) -> super::pssm_save::InsertedText {
    const REQUESTED: &str = "a diagnostic that -out_ascii_pssm requests";
    let diagnostics = &pssm.diagnostics;
    // `vector<int>` of `GetNumMatchingSeqs`: the engine's `Uint4` counts as `int`.
    let num_matching_seqs: Vec<i32> = diagnostics
        .num_matching_seqs
        .as_ref()
        .expect(REQUESTED)
        .iter()
        .map(|&count| count as i32)
        .collect();
    write_ascii_pssm(
        &pssm.scores,
        query,
        Some(AsciiPssmDiagnostics {
            weighted_residue_freqs: diagnostics
                .weighted_residue_freqs
                .as_ref()
                .expect(REQUESTED),
            information_content: diagnostics.information_content.as_ref().expect(REQUESTED),
            num_matching_seqs: &num_matching_seqs,
            gapless_column_weights: diagnostics
                .gapless_column_weights
                .as_ref()
                .expect(REQUESTED),
        }),
        &ancillary_blocks(&ancillary),
    )
}

/// The blocks that the footer of a computed PSSM prints: each of the round's ancillary blocks that
/// the results keep (`stats::tables::ancillary_kept`, for all four). The input PSSM's footer of
/// round 1 (`in_pssm_files`) prints its two PSI blocks as the file holds them: NCBI makes that
/// ancillary data from the PSSM's values without the check (`ExtractPssmAncillaryData`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:296-326
pub(crate) fn ancillary_blocks(ancillary: &PssmAncillary) -> Vec<(&'static str, KarlinBlk)> {
    [
        ("Standard Ungapped    ", Some(ancillary.ungapped)),
        ("Standard Gapped      ", Some(ancillary.gapped)),
        ("PSI Ungapped         ", ancillary.psi_ungapped),
        ("PSI Gapped           ", ancillary.psi_gapped),
    ]
    .into_iter()
    .filter_map(|(label, block)| Some((label, block?)))
    .filter(|(_, block)| crate::stats::tables::ancillary_kept(block.lambda))
    .collect()
}

/// The columns that the long form of `PrintAsciiPssm` prints (a PSSM with its information
/// content): `[position][residue]` weighted residue frequencies, the information content, the
/// numbers of matching sequences and the gapless column weights of each position.
pub(crate) struct AsciiPssmDiagnostics<'a> {
    pub(crate) weighted_residue_freqs: &'a [[f64; BLASTAA_SIZE]],
    pub(crate) information_content: &'a [f64],
    pub(crate) num_matching_seqs: &'a [i32],
    pub(crate) gapless_column_weights: &'a [f64],
}

/// `CBlastFormatUtil::PrintAsciiPssm` (cited at `print_ascii_pssm`) of the scores
/// `scores[position][residue]` of the query `query` (NCBIstdaa codes): the long form with
/// `long`, the short one (`Last position-specific scoring matrix computed` and the scores alone)
/// without, then the Karlin-Altschul blocks of the ancillary data that it has, in its order.
pub(crate) fn write_ascii_pssm(
    scores: &[[i32; BLASTAA_SIZE]],
    query: &[u8],
    long: Option<AsciiPssmDiagnostics<'_>>,
    blocks: &[(&str, KarlinBlk)],
) -> super::pssm_save::InsertedText {
    // Each `str`, `int`, `put` and `padded_char` is one `<<` of NCBI's (`InsertedText`).
    let mut out = super::pssm_save::InsertedText::default();
    if long.is_some() {
        out.str("\nLast position-specific scoring matrix computed, weighted ");
        out.str("observed percentages rounded down, information per position, ");
        out.str("and relative weight of gapless real matches to pseudocounts\n");
    } else {
        out.str("\nLast position-specific scoring matrix computed\n");
    }
    let mut max_score: i32 = 0;
    for &score in scores.iter().flatten() {
        if score <= BLAST_SCORE_MIN {
            continue;
        }
        if score > max_score {
            max_score = score;
        }
        if -score > max_score {
            max_score = -score;
        }
    }
    let mut num_digits = 0;
    while max_score > 0 {
        max_score /= 10;
        num_digits += 1;
    }
    let width = num_digits + 2;
    // A row's bytes: number, residue and scores (13 + 20 fields), and with `long` the 20
    // percentages, the information and the weight; the headers and the Karlin-Altschul blocks.
    let row_bytes = 13 + 20 * width + if long.is_some() { 100 } else { 0 };
    out.bytes.reserve(query.len() * row_bytes + 1024);
    out.str("         ");
    for &c in &RESIDUE_ORDER {
        out.padded_char(width, NCBISTDAA_TO_AMINOACID[c]);
    }
    if long.is_some() {
        for &c in &RESIDUE_ORDER {
            out.str("   ");
            out.put(NCBISTDAA_TO_AMINOACID[c]);
        }
    }
    for (i, &residue) in query.iter().enumerate() {
        let row = &scores[i];
        out.str("\n");
        out.int(5, (i + 1) as i64);
        out.str(" ");
        out.put(NCBISTDAA_TO_AMINOACID[residue as usize]);
        out.str("  ");
        for &c in &RESIDUE_ORDER {
            if row[c] == BLAST_SCORE_MIN {
                out.str("-I ");
            } else {
                out.int(width, row[c].into());
            }
        }
        out.str(" ");
        let Some(long) = &long else {
            continue;
        };
        for &c in &RESIDUE_ORDER {
            if row[c] != BLAST_SCORE_MIN {
                let mut value = 100.0;
                value *= long.weighted_residue_freqs[i][c];
                value = (value + if value > 0.0 { 0.5 } else { -0.5 }) as i32 as f64;
                out.int(4, (value as i32).into());
            }
        }
        out.str("  ");
        out.fixed(long.information_content[i], 2);
        out.str(" ");
        if long.num_matching_seqs[i] > 1 && residue != ncbistdaa::X {
            out.fixed(long.gapless_column_weights[i], 2);
        } else {
            out.str("    0.00");
        }
    }
    out.str("\n\n");
    out.str("                      K         Lambda\n");
    for (label, block) in blocks {
        out.str(label);
        out.fixed(block.k, 4);
        out.str("     ");
        out.fixed(block.lambda, 4);
        out.str("\n");
    }
    out
}

/// NCBI's posts of the bytes replaced in a PSSM's ASN.1 text (`QueryPssm::asn_posts`), which
/// psiblast makes while `SavePssmToFile` writes the file, one error post 803.7 of the application
/// `application` for each byte, after what the run wrote before (`cerr` is tied to `cout`), each
/// whole, which a BLAST archive saves as one message (`Posts::write`; NCBI 2.17.0 `psiblast
/// -outfmt 11 -out_pssm` saves them in the next archive's messages and the last ones in the error
/// archive at the end of the run; LOSAT's psiblast does not write outfmt 11). One title byte
/// outside 0x20..0x7E gives `Error: (803.7) [psiblast]
/// PssmWithParameters.pssm.query.seq.descr.E.title` / `Bad char [0xE9] in string at line 12` /
/// the whole title, `#` in its place in the file, status 0.
// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:413-444 (cited at
// `report::serial::seqalign::write_query_posting`)
// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1855-1897 (cited at
// `report::serial::encoder::ReplacedChar`)
pub(crate) fn file_posts(application: &str, replaced: &[ReplacedChar]) -> Posts {
    let mut posts = Posts::new();
    for byte in replaced {
        posts.post(crate::report::diag_log::ERROR, byte.post(Some(application)));
    }
    posts
}

/// `CAutoOutputFileReset`: the file of one PSSM option, opened again at each write
/// (`GetStream`). Without `-save_each_pssm` an existing file of the name is deleted and the file
/// made again, so the last PSSM stays; with it the writes are `F.1`, `F.2`, ...
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66
// NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_input_aux.hpp:54-55
#[derive(Debug)]
pub(crate) struct OutputFileReset {
    file_name: std::path::PathBuf,
    /// `m_Version`: `None` for version 0 (no `-save_each_pssm`), else the run's number of the
    /// stream (`PssmVersions`).
    version: Option<Version>,
}

impl OutputFileReset {
    fn new(file_name: &std::path::Path, version: Option<Version>) -> Self {
        Self {
            file_name: file_name.to_path_buf(),
            version,
        }
    }

    /// `GetStream`'s file: `F`, or `F.<version>` (the version counts the run's writes).
    pub(crate) fn next_file(&mut self) -> PssmFile {
        let Some(version) = self.version.as_ref() else {
            return PssmFile {
                path: self.file_name.clone(),
                replaced: true,
            };
        };
        let number = version.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        PssmFile {
            path: numbered_pssm_path(&self.file_name, number),
            replaced: false,
        }
    }
}

/// One file of `CAutoOutputFileReset::GetStream`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PssmFile {
    pub(crate) path: std::path::PathBuf,
    /// Version 0 (no `-save_each_pssm`): an existing regular file of the name is removed before
    /// the file is opened, so the file is made again; a numbered file is only truncated, which
    /// keeps an existing file's inode and mode.
    pub(crate) replaced: bool,
}

impl PssmFile {
    /// `GetStream`: with version 0, `CFile::Exists` (a regular file, through symbolic links) and
    /// `Remove` (the name itself, the C library's `remove`; a failure is neither checked nor, by
    /// default, logged), then `ofstream` (made or truncated, through symbolic links). The system's
    /// own name of the standard output or error (`names_standard_stream`: the entry `stdout` or
    /// `stderr` of `/dev` while it is the system's symbolic link to the run's descriptor 1 or 2) is
    /// not removed, where NCBI removes it when it may (as root, which on Linux replaces the
    /// system's `/dev/stdout` with a regular file): the file is opened through the name, as NCBI
    /// and LOSAT do for a user who may not remove it (PD-LOSAT-NCBI-DEFECTS #2262, Owner 2026-12-23
    /// Q-ROOT-STDOUT=A; psiblast's and deltablast's PSSM files alike). Every other name is removed
    /// as NCBI does: a user's own link to `/proc/self/fd/1`, a regular file left in place of
    /// `/dev/stdout` (as NCBI leaves one after such a run), and a link at `/dev/stdout` of another
    /// text, such as one placed by hand that leads to another file.
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66
    // NCBI reference (598d8ae6): c++/include/corelib/ncbifile.hpp:4039-4042
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:2595-2610
    pub(crate) fn open(&self) -> std::io::Result<std::fs::File> {
        self.open_keeping(|path| names_standard_stream(path, std::path::Path::new("/dev")))
    }

    /// `open` with `kept` in the place of `names_standard_stream` of `/dev` (a test's
    /// `names_standard_stream` of a directory that stands for `/dev`): a name that `kept` finds is
    /// not removed.
    fn open_keeping(
        &self,
        kept: impl Fn(&std::path::Path) -> bool,
    ) -> std::io::Result<std::fs::File> {
        if self.replaced && self.path.is_file() && !kept(self.path.as_path()) {
            let _ = std::fs::remove_file(&self.path);
        }
        std::fs::File::create(&self.path)
    }

    /// `open` in LOSAT Web's run (`RunFiles::open_file`), whose file of this name is `file`
    /// (`RunFiles::pssm_target`), for `option`: with version 0 the file of the path is removed and
    /// made again (`Opening::Replace`: a `-logfile` of the name keeps writing to the removed
    /// file), a numbered file is made or emptied (`Opening::Create`), as `open` on the file
    /// system (line RG item F1w-r3).
    pub(crate) fn open_in(
        &self,
        run_files: &crate::report::run_files::RunFiles,
        file: &crate::report::run_files::RunFile,
        option: RunFileOption,
    ) -> std::io::Result<crate::report::run_files::SharedOpening> {
        use crate::report::run_files::Opening;
        let opening = if self.replaced {
            Opening::Replace
        } else {
            Opening::Create
        };
        run_files.open_file(file, opening, option)
    }
}

/// What a PSSM file's name is before the run: what `PssmFileCheck::check` refuses.
#[derive(Debug)]
enum TargetKind {
    /// A regular file, also through a symbolic link.
    Regular,
    /// A named pipe (a pipe other than the standard output and the standard error), a block
    /// device or a symbolic link to no file: not supported.
    Unsupported(&'static str),
    /// No file, a character device, a directory, a socket, or a name whose directories cannot
    /// be read: the open says what NCBI's `ofstream` does with it.
    Other,
}

fn target_kind(path: &std::path::Path) -> TargetKind {
    match std::fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => TargetKind::Regular,
        Ok(metadata) => special_target_kind(path, &metadata),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            if std::fs::symlink_metadata(path).is_ok() {
                TargetKind::Unsupported("a symbolic link to a missing file")
            } else {
                TargetKind::Other
            }
        }
        Err(_) => TargetKind::Other,
    }
}

#[cfg(unix)]
fn special_target_kind(path: &std::path::Path, metadata: &std::fs::Metadata) -> TargetKind {
    use std::os::unix::fs::FileTypeExt;
    let file_type = metadata.file_type();
    if file_type.is_fifo() && !is_standard_stream(path, metadata) {
        TargetKind::Unsupported("a named pipe")
    } else if file_type.is_block_device() {
        TargetKind::Unsupported("a block device")
    } else {
        TargetKind::Other
    }
}

/// Whether the pipe `path`, of `metadata`, is the run's standard output or standard error: the
/// file open as descriptor 1 or 2 (a closed descriptor matches nothing). Such a pipe
/// (`/dev/stdout`, `/dev/fd/2`, `/proc/self/fd/1` and the like into a pipe) is open already, so
/// NCBI's `ofstream` opens it at once and its saves land among the report's writes (`pssm_save`),
/// as in a file or a character device. The file is compared, not the name, since any name that
/// reaches the run's pipe opens at once.
#[cfg(unix)]
fn is_standard_stream(path: &std::path::Path, metadata: &std::fs::Metadata) -> bool {
    use std::os::fd::AsFd;
    is_open_pipe(
        path,
        metadata,
        [std::io::stdout().as_fd(), std::io::stderr().as_fd()],
    )
}

/// Whether the pipe `path`, of `metadata`, is the file open as one of `descriptors`: the same
/// device and inode, those of the name or, where the name gives others (`descriptor_metadata`),
/// those of the descriptor it opens.
#[cfg(unix)]
fn is_open_pipe<const N: usize>(
    path: &std::path::Path,
    metadata: &std::fs::Metadata,
    descriptors: [std::os::fd::BorrowedFd<'_>; N],
) -> bool {
    use std::os::unix::fs::MetadataExt;
    let named = descriptor_metadata(path, metadata);
    let named = named.as_ref().unwrap_or(metadata);
    descriptors
        .into_iter()
        .filter_map(|descriptor| {
            let descriptor = descriptor.try_clone_to_owned().ok()?;
            std::fs::File::from(descriptor).metadata().ok()
        })
        .any(|open| (open.dev(), open.ino()) == (named.dev(), named.ino()))
}

/// The metadata of the descriptor that the pipe `path`, of `metadata`, names on macOS, where a
/// name under `/dev/fd` gives a pipe the device of `/dev` and the low 32 bits of its inode, not
/// those of its descriptor. `/dev` holds no pipe but those descriptors (its file system makes no
/// named pipe), and opening one duplicates the descriptor: nothing is made, emptied or waited
/// for. `None` for a pipe elsewhere, a named pipe, which is not opened here, since its reader
/// would see the writer come and go.
// The name's device and inode, and the descriptor's:
// XNU xnu-12377.121.6: bsd/vfs/kpi_vfs.c:3060-3063
// XNU xnu-12377.121.6: bsd/sys/cdefs.h:831-833
// XNU xnu-12377.121.6: bsd/kern/sys_pipe.c:456-565
// The open duplicates the descriptor:
// XNU xnu-12377.121.6: bsd/miscfs/devfs/devfs_fdesc_support.c:438-471
// XNU xnu-12377.121.6: bsd/kern/kern_descrip.c:1853-1944
// The file system of `/dev` makes no named pipe:
// XNU xnu-12377.121.6: bsd/miscfs/devfs/devfs_vnops.c:1372-1396
#[cfg(target_os = "macos")]
fn descriptor_metadata(
    path: &std::path::Path,
    metadata: &std::fs::Metadata,
) -> Option<std::fs::Metadata> {
    use std::os::unix::fs::MetadataExt;
    if std::fs::metadata("/dev").ok()?.dev() != metadata.dev() {
        return None;
    }
    let opened = std::fs::OpenOptions::new().write(true).open(path).ok()?;
    opened.metadata().ok()
}

/// On Linux a name of a descriptor's pipe gives the pipe's own device and inode; no other system is
/// asked differently.
#[cfg(all(unix, not(target_os = "macos")))]
fn descriptor_metadata(
    _path: &std::path::Path,
    _metadata: &std::fs::Metadata,
) -> Option<std::fs::Metadata> {
    None
}

/// The entries of `/dev` that are the system's own names of the run's standard output and error,
/// each with the texts of the system's symbolic link from it to the run's descriptor: `stdout` to
/// descriptor 1 and `stderr` to 2, written `/proc/self/fd/N` (Linux, Docker, bubblewrap; procfs's
/// `self` is the process that follows the link) or `fd/N` (macOS's devfs, whose `fd` is the
/// descriptor table of the process that follows the link).
// XNU xnu-12377.121.6: bsd/miscfs/devfs/devfs_fdesc_support.c:165-181
const STREAM_ENTRIES: [(&str, [&str; 2]); 2] = [
    ("stdout", ["/proc/self/fd/1", "fd/1"]),
    ("stderr", ["/proc/self/fd/2", "fd/2"]),
];

/// Whether `path` is the system's own name of the run's standard output or error: the entry
/// `stdout` or `stderr` of the directory `dev` (`/dev`; `stream_entry_of`) while that entry is the
/// system's symbolic link to the run's descriptor 1 or 2, which the link's text tells
/// (`is_system_stream_link`). Such a link leads to the running process's own descriptor by its
/// making, whatever the descriptor holds, so the file it reaches is not compared. Every other name
/// is removed and made again as NCBI does (PD-LOSAT-NCBI-DEFECTS #2262, Owner 2026-12-23
/// Q-ROOT-STDOUT=A): a regular file in the entry's place (`read_link` fails on it), as NCBI leaves
/// one after a run that removed the link as root; a link there of another text, one placed by hand
/// that leads to another file or to the stream under another name (`/dev/fd/1`); a user's own link
/// to `/proc/self/fd/1`. One form on every target: on WASI `read_link` is `path_readlink`, which
/// under Node's WASI gives the host's link as written.
/// Descriptor 1 or 2 closed at the start: on Unix, Rust's start opens `/dev/null` on it before
/// `main`, so the system's `/dev/stdout` leads to `/dev/null`, which `PssmFile::open` does not
/// remove (not a regular file), and the PSSM goes into `/dev/null` with the report; a link of
/// another text there that leads to a regular file is removed and made again, as with the
/// descriptor open (on macOS the file cannot be made). With descriptor 1 closed NCBI 2.17.0 aborts
/// (exit status 134) and removes nothing: its crash, which LOSAT does not reproduce. With
/// descriptor 2 closed it runs on (exit status 0): a file it opens and keeps open takes
/// descriptor 2 (in the probe the `-subject` file), so `/dev/stderr` leads to that file; a link
/// of another text there is removed and, on Linux, made a regular file (review probe of
/// 2026-12-25; on macOS the file cannot be made).
fn names_standard_stream(path: &std::path::Path, dev: &std::path::Path) -> bool {
    stream_entry_of(path, dev)
        && std::fs::read_link(path).is_ok_and(|target| is_system_stream_link(path, &target))
}

/// Whether `target`, the text of the symbolic link `path`, is the system's own text for that entry
/// of `/dev` (`STREAM_ENTRIES`), byte for byte: `/proc/self/fd/1` or `fd/1` for `stdout`,
/// `/proc/self/fd/2` or `fd/2` for `stderr`; not descriptor 0's, a crossed one or another spelling.
fn is_system_stream_link(path: &std::path::Path, target: &std::path::Path) -> bool {
    STREAM_ENTRIES.iter().any(|(entry, texts)| {
        path.file_name() == Some(std::ffi::OsStr::new(entry))
            && texts.iter().any(|text| target.as_os_str() == *text)
    })
}

/// Whether `path` names the entry `stdout` or `stderr` of the directory `dev`: on Unix by any
/// spelling of the directory (`is_dev`: the directory is resolved, not the name); elsewhere the
/// directory is compared as written.
fn stream_entry_of(path: &std::path::Path, dev: &std::path::Path) -> bool {
    let (Some(name), Some(dir)) = (path.file_name(), path.parent()) else {
        return false;
    };
    let dir = if dir.as_os_str().is_empty() {
        std::path::Path::new(".")
    } else {
        dir
    };
    STREAM_ENTRIES.iter().any(|(entry, _)| name == *entry) && is_dev(dir, dev)
}

/// Whether the directory `dir` is `dev`: the same directory, through symbolic links, `.` and `..`.
#[cfg(unix)]
fn is_dev(dir: &std::path::Path, dev: &std::path::Path) -> bool {
    use std::os::unix::fs::MetadataExt;
    match (std::fs::metadata(dir), std::fs::metadata(dev)) {
        (Ok(dir), Ok(dev)) => (dir.dev(), dir.ino()) == (dev.dev(), dev.ino()),
        _ => false,
    }
}

/// Whether the directory `dir` is `dev` (absolute) where `std` cannot resolve a directory (WASI:
/// no `canonicalize`, and its inode numbers are unstable API): `dir` made absolute against the
/// current directory reads `dev`, `.` left out; a spelling through `..` or a symbolic link is not
/// resolved and is not `dev`. Windows has no `/dev` (its absolute paths have a drive).
#[cfg(not(unix))]
fn is_dev(dir: &std::path::Path, dev: &std::path::Path) -> bool {
    std::path::absolute(dir).is_ok_and(|dir| dir == dev)
}

#[cfg(not(unix))]
fn special_target_kind(_path: &std::path::Path, _metadata: &std::fs::Metadata) -> TargetKind {
    TargetKind::Other
}

/// The PSSM files of psiblast's one-round run (`-out_pssm`, `-out_ascii_pssm`): made with the
/// PSSMs, before the reports (`add`), and saved where NCBI's `SavePssmToFile` saves them, after the
/// query's report and the messages of its PSSM's reads (`take_read_warnings`: a save among the
/// posts, `Posts::save`), each query's ASN.1 file then its ASCII one, by the round driver's saver
/// (`rounds::RoundFiles::write`, `pssm_save`): NCBI's bytes in NCBI's order, also where a file is
/// a report stream, and NCBI's end where an ASN.1 file cannot be written.
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:319-321, 385-407
pub(crate) struct PssmFiles {
    /// The run's saver, shared by the saves among the posts.
    files: std::sync::Arc<std::sync::Mutex<super::rounds::RoundFiles>>,
    /// Each query's PSSM to save, by searched query in the order of the queries.
    saves: Vec<(usize, PendingPssm)>,
    /// NCBI's messages of each query's PSSM reads (`PssmReadMessages`), by searched query in the
    /// order of the queries: NCBI writes them after that query's report.
    read_warnings: Vec<(usize, PssmReadMessages)>,
    /// NCBI's posts of the bytes replaced in each query's ASN.1 PSSM (`file_posts`), by searched
    /// query in the order of the queries: NCBI writes them when it writes the file, after the
    /// query's read messages.
    file_posts: Vec<(usize, Posts)>,
    /// The files of the queries before a PSSM's stop (`stopped`): the run ends with the stop's
    /// error after them, which a failed ASCII file does not replace (`end`).
    stopped: bool,
}

impl std::fmt::Debug for PssmFiles {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PssmFiles")
            .field("saves", &self.saves.len())
            .finish_non_exhaustive()
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450 (cited at
// `input_msa`)
/// What NCBI writes on standard error while one query's PSSM reads its subjects by their
/// Seq-align ids (`x_GetSubjectSequence`, after the query's report), in the order of the reads,
/// each line with the subject (by subject index) whose read writes it: the warning of each
/// Seq-align whose letters the read cannot get (`Failed to retrieve sequence`, from `unread` of
/// `query_pssm`), and the taxonomy database's texts where a read loads a sequence whose taxids
/// the volume looks up then (`add_load_texts`). The scope loads a subject's sequence at the
/// subject's first Seq-align (`CSeqVector`) before the letters are read, so the subject's texts
/// come before its warnings and after those of the subjects read before it.
#[derive(Clone, Debug, Default)]
pub(crate) struct PssmReadMessages {
    lines: Vec<(u32, Vec<u8>)>,
}

impl PssmReadMessages {
    /// One line (or text) that the read of subject `subject` writes, after those before it.
    pub(crate) fn push(&mut self, subject: u32, line: Vec<u8>) {
        self.lines.push((subject, line));
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.lines.is_empty()
    }

    /// The bytes of the messages, in their order.
    pub(crate) fn bytes(&self) -> Vec<u8> {
        self.lines
            .iter()
            .flat_map(|(_, line)| line.iter().copied())
            .collect()
    }

    /// The taxonomy texts of the PSSM's loads merged in: `loads` holds every subject that the
    /// PSSM includes, in the order of its reads (each once, at its first included Seq-align), with
    /// the texts of that read's load (empty for none). A subject's texts come before the warnings
    /// of its own Seq-aligns, which follow those of the subjects before it (`push` gives every
    /// warning in the order of the Seq-aligns, which keep a subject's together).
    pub(crate) fn add_load_texts(&mut self, loads: impl IntoIterator<Item = (u32, Vec<u8>)>) {
        let mut warnings = std::mem::take(&mut self.lines).into_iter().peekable();
        for (subject, text) in loads {
            if !text.is_empty() {
                self.lines.push((subject, text));
            }
            while let Some(line) = warnings.next_if(|(read, _)| *read == subject) {
                self.lines.push(line);
            }
        }
        debug_assert!(
            warnings.peek().is_none(),
            "every warning's subject is one of the PSSM's reads"
        );
        self.lines.extend(warnings);
    }
}

/// One query's PSSM to save: its ASN.1 text with its object (`pssm_save::AsnText`) and its ASCII
/// PSSM, as requested.
struct PendingPssm {
    asn: Option<(Vec<u8>, Option<std::sync::Arc<PssmWithParameters>>)>,
    ascii: Option<super::pssm_save::InsertedText>,
}

impl PendingPssm {
    /// The save into `files`, NCBI's posts of it on `diagnostics`.
    fn save(
        self,
        files: &std::sync::Mutex<super::rounds::RoundFiles>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    ) -> Result<()> {
        let asn = self
            .asn
            .as_ref()
            .map(|(bytes, object)| super::pssm_save::AsnText::of(bytes, object.as_deref()));
        files
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .write(asn, self.ascii.as_ref(), diagnostics)
    }
}

impl PssmFiles {
    /// `app`: the program's name in the refusals (`BlastpApp::ncbi_name`).
    pub(crate) fn new(request: &PssmRequest, app: &'static str) -> Self {
        Self {
            files: std::sync::Arc::new(std::sync::Mutex::new(super::rounds::RoundFiles::new(
                request, app,
            ))),
            saves: Vec::new(),
            read_warnings: Vec::new(),
            file_posts: Vec::new(),
            stopped: false,
        }
    }

    /// The files of the queries before the PSSM that stops the run (`PssmStop`), written after
    /// the reports of the queries up to it; the run then ends with the stop's error, also where
    /// one of their ASCII files failed (`end`), as a stop error comes before them in the
    /// rounds (`psi_round::search_rounds`).
    pub(crate) fn stopped(mut self) -> Self {
        self.stopped = true;
        self
    }

    /// The warnings of the reads of the searched query `query`'s PSSM (`read_warnings`), made in
    /// the order of the queries.
    pub(crate) fn add_read_warnings(&mut self, query: usize, warnings: PssmReadMessages) {
        if !warnings.is_empty() {
            self.read_warnings.push((query, warnings));
        }
    }

    /// Puts `messages` (by searched query, in the order of the queries) in the place of the
    /// messages of the PSSMs' reads: those of the format that writes the diagnostics.
    pub(crate) fn set_read_messages(&mut self, messages: Vec<(usize, PssmReadMessages)>) {
        self.read_warnings = messages;
    }

    /// The messages of the reads of the searched query `query`'s PSSM, to add the taxonomy
    /// texts of its loads to (`PssmReadMessages::add_load_texts`); an empty entry is made in the
    /// order of the queries where it has no warning.
    pub(crate) fn read_messages(&mut self, query: usize) -> &mut PssmReadMessages {
        let at = match self
            .read_warnings
            .binary_search_by_key(&query, |&(of, _)| of)
        {
            Ok(at) => at,
            Err(at) => {
                self.read_warnings
                    .insert(at, (query, PssmReadMessages::default()));
                at
            }
        };
        &mut self.read_warnings[at].1
    }

    /// The posts of the write of the searched query `query`'s ASN.1 PSSM (`file_posts`), made in
    /// the order of the queries.
    pub(crate) fn add_file_posts(&mut self, query: usize, posts: Posts) {
        if !posts.is_empty() {
            self.file_posts.push((query, posts));
        }
    }

    /// What NCBI writes after each query's report as it makes and saves the query's PSSM, by
    /// searched query, in the order of the queries: the messages of the PSSM's reads (lines, each
    /// a warning), the posts of its ASN.1 file's write, then the save (`Posts::save`).
    pub(crate) fn take_read_warnings(&mut self) -> Vec<(usize, Posts)> {
        let mut by_query: std::collections::BTreeMap<usize, Posts> = Default::default();
        for (query, messages) in std::mem::take(&mut self.read_warnings) {
            by_query
                .entry(query)
                .or_default()
                .append(&Posts::of_lines(messages.bytes()));
        }
        for (query, posts) in std::mem::take(&mut self.file_posts) {
            by_query.entry(query).or_default().append(&posts);
        }
        for (query, pending) in std::mem::take(&mut self.saves) {
            let files = std::sync::Arc::clone(&self.files);
            by_query
                .entry(query)
                .or_default()
                .append(&Posts::save(move |diagnostics| {
                    pending.save(&files, diagnostics)
                }));
        }
        by_query
            .into_iter()
            .filter(|(_, posts)| !posts.is_empty())
            .collect()
    }

    /// The searched query `query`'s PSSM, saved after its report (`take_read_warnings`): its
    /// ASN.1 text `asn` with its object, and its ASCII PSSM `ascii`, as requested.
    pub(crate) fn add(
        &mut self,
        query: usize,
        asn: Option<Vec<u8>>,
        object: Option<std::sync::Arc<PssmWithParameters>>,
        ascii: Option<super::pssm_save::InsertedText>,
    ) {
        let pending = PendingPssm {
            asn: asn.map(|bytes| (bytes, object)),
            ascii,
        };
        self.saves.push((query, pending));
    }

    /// The end of the call's saves, after its reports and the last query's posts: `Err` (`BLAST
    /// failed to write output`, exit status 6) where a save failed and the run went on
    /// (`rounds::RoundFiles::end`), unless a PSSM's stop follows these files (`stopped`), whose
    /// error ends the run.
    pub(crate) fn end(&self) -> Result<()> {
        if self.stopped {
            return Ok(());
        }
        self.files
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .end()
    }
}

/// `app`: the program's name (`BlastpApp::ncbi_name`), psiblast or deltablast.
fn unsupported_target(path: &std::path::Path, kind: &str, app: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "an -out_pssm file that is {kind} ({}) is not supported by LOSAT's {}",
        path.display(),
        app.to_ascii_uppercase()
    )
}

/// Before the search: refuses PSSM files that LOSAT cannot write as NCBI does (`PssmFileCheck`).
/// Every name the run can write is checked: `F`, or with `-save_each_pssm` the next
/// `<number of queries>` names `F.N` of the run (`PssmVersions`: from `F.1` but in the library's
/// later query batches). A PSSM file that is also the standard output, the standard error or the
/// `-out` file gets NCBI's bytes (`pssm_save`). LOSAT Web's run refuses what its check of the argv
/// refuses (`refuse_receiver_names`).
pub(crate) fn check_pssm_files(
    request: &PssmRequest,
    queries: usize,
    app: &'static str,
) -> Result<()> {
    let paths = [request.asn_path.as_deref(), request.ascii_path.as_deref()];
    if matches!(request.run_files, RunFiles::Receiver(_)) {
        return refuse_receiver_names(&request.run_files, paths, request.save_each);
    }
    let check = PssmFileCheck::new(app);
    for ((option, path), first) in PSSM_FILE_OPTIONS
        .into_iter()
        .zip(paths)
        .zip(request.versions.next())
    {
        let Some(path) = path else {
            continue;
        };
        let names: Vec<std::path::PathBuf> = if request.save_each {
            (first..first.saturating_add(u32::try_from(queries).unwrap_or(u32::MAX)))
                .map(|n| numbered_pssm_path(path, n))
                .collect()
        } else {
            vec![path.to_path_buf()]
        };
        for name in &names {
            check.check(option.flag(), name)?;
        }
    }
    Ok(())
}

/// The options of a run's two PSSM files, in the order in which the run writes them.
const PSSM_FILE_OPTIONS: [RunFileOption; 2] = [RunFileOption::OutPssm, RunFileOption::OutAsciiPssm];

/// LOSAT Web's refusal of the first of the PSSM files `paths` (`PSSM_FILE_OPTIONS`) that it does
/// not write (`RunFiles::pssm_refusal`).
fn refuse_receiver_names(
    run_files: &RunFiles,
    paths: [Option<&std::path::Path>; 2],
    save_each: bool,
) -> Result<()> {
    for (option, path) in PSSM_FILE_OPTIONS.into_iter().zip(paths) {
        if let Some(reason) = path.and_then(|path| run_files.pssm_refusal(option, path, save_each))
        {
            anyhow::bail!("{reason}");
        }
    }
    Ok(())
}

/// LOSAT Web's check of a psiblast argv before its run (`losat_web2_validate`): the refusal of a
/// PSSM file that the run of `args`, whose files go to `run_files`, makes before its search
/// (`check_pssm_files`), where the run can write one (`PsiblastPssmOptions::writes_files`). The
/// name of a file of the `-db` databases is refused only where that file is there, so a check
/// without the run's files leaves it to the run.
pub fn refuse_pssm_files(
    args: &crate::algorithm::blastp::BlastpArgs,
    run_files: &RunFiles,
) -> Result<()> {
    match args.psiblast_pssm.as_ref() {
        Some(options) if options.writes_files() => refuse_receiver_names(
            run_files,
            [
                options.out_pssm.as_deref(),
                options.out_ascii_pssm.as_deref(),
            ],
            options.save_each_pssm,
        ),
        _ => Ok(()),
    }
}

/// `check_pssm_files`' check of one name, also made by the round driver before each write
/// (`rounds::RoundFiles`), whose numbered names are not known before the search.
/// `app` is the program's name in the refusals (`BlastpApp::ncbi_name`: psiblast or deltablast).
pub(crate) struct PssmFileCheck {
    app: &'static str,
}

impl PssmFileCheck {
    pub(crate) fn new(app: &'static str) -> Self {
        Self { app }
    }

    /// The program's name in the refusals.
    pub(crate) fn app(&self) -> &'static str {
        self.app
    }

    /// The refusal of the file `name` of `option` (`-out_pssm` or `-out_ascii_pssm`) where it
    /// is, for `-out_pssm`, a named pipe (not the standard output or the standard error), a block
    /// device or a symbolic link to no file.
    pub(crate) fn check(&self, option: &str, name: &std::path::Path) -> Result<()> {
        if option == RunFileOption::OutPssm.flag() {
            if let TargetKind::Unsupported(kind) = target_kind(name) {
                return Err(unsupported_target(name, kind, self.app));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "pssm_tests.rs"]
mod tests;
