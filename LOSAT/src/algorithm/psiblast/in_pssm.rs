//! psiblast `-in_pssm F` (series PS, items PS4a and PS4b): the warnings of `PsiBlastSetupScoreBlock` for psiblast's
//! options (the frequency ratios all zero, the composition-based statistics reset to mode 1) and LOSAT's refusals of
//! a psiblast `-in_pssm` search that the PSSM search does not run yet (DECISIONS 11 of line PS). The PSSM file is
//! read by `algorithm::pssm_search::in_pssm` (psiblast's and tblastn's reader).

use std::sync::Arc;

use anyhow::{bail, Result};

use crate::algorithm::blastp::args::ResolvedBlastpArgs;
use crate::algorithm::pssm_search::PsiSearch;
use crate::api::local_blast::FormatOutput;
use crate::blastinput::app::CompositionMode;

/// The warnings of `PsiBlastSetupScoreBlock` for a PSSM search in the composition-based mode
/// `mode` with the matrix `matrix_name` (the frequency ratios all zero when the statistics are on;
/// modes 2 and 3 reset to 1), which the query's warning line carries. None for a PSSM that
/// `CPsiBlastImpl`'s constructor stops before (`CPsiBlastValidate::Pssm`, the PSSM engine's
/// scores), and for one whose query set-up fails (`PsiSearch::setup_error`): that set-up is the
/// first step of the search's preparation, before `PsiBlastSetupScoreBlock`
/// (blast_aux_priv.cpp:149-151, 197).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:179-207
pub(crate) fn setup_messages(
    search: &PsiSearch,
    mode: CompositionMode,
    matrix_name: &str,
) -> Vec<String> {
    if search.validation_error.is_some()
        || search.scores_error.is_some()
        || search.setup_error.is_some()
    {
        return Vec::new();
    }
    pssm_setup_messages(&search.freq_ratios, mode, matrix_name, false)
}

/// `setup_messages` of a PSSM whose frequency ratios are `freq_ratios`: every column of the
/// PSSM, also those past a `-query_loc` range in a later round (whose search scales and reads
/// only the range's frequency ratios, `PsiSearch::from_engine`; NCBI's check loops over
/// `freq_ratios->GetCols()`, the record's columns). deltablast (`delta`) never posts the
/// first message: NCBI's check is skipped for the program `eDeltaBlast`, in every round.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:179-185
pub(crate) fn pssm_setup_messages(
    freq_ratios: &[[f64; crate::core::blast_util::BLASTAA_SIZE]],
    mode: CompositionMode,
    matrix_name: &str,
    delta: bool,
) -> Vec<String> {
    let mut messages = Vec::new();
    if !delta
        && mode != CompositionMode::NoCompositionBasedStats
        && crate::core::composition_adjustment::compo_scale::freq_ratios_all_zeros(freq_ratios)
    {
        messages.push(format!(
            "Frequency ratios for PSSM are all zeros, frequency ratios for {matrix_name} will be used during traceback in composition based statistics"
        ));
    }
    if position_based_mode(mode) != mode {
        messages.push(
            "Composition-based score adjustment conditioned on sequence properties and unconditional composition-based score adjustment is not supported with PSSMs, resetting to default value of standard composition-based statistics"
                .to_string(),
        );
    }
    messages
}

/// The composition-based mode of a PSSM search for the mode `mode` of the options: 2 and 3 are
/// 1 (`PsiBlastSetupScoreBlock` sets it in the options, so the preliminary cutoff's stretch and
/// the redo read 1; `setup_messages`).
pub(crate) fn position_based_mode(mode: CompositionMode) -> CompositionMode {
    match mode {
        CompositionMode::CompositionMatrixAdjust | CompositionMode::CompoForceFullMatrixAdjust => {
            CompositionMode::CompositionBasedStats
        }
        other => other,
    }
}

/// LOSAT's refusals of a psiblast `-in_pssm` search that the PSSM search does not run yet
/// (DECISIONS 11 of line PS), checked before the search of the PSSM's batch, after the formatter,
/// the prologs and the refusals of the PSSM files.
/// A run that NCBI stops before the search (`PsiSearch::stop_before_search`: the search strategy's
/// "Remote PSI-BL2SEQ" with `-subject`, NCBI's check of the PSSM, the PSSM engine's scores) writes
/// the prolog and NCBI's error, whatever its format or query (line RG F1b-2, review 4 R5-6): these
/// refusals of the search's results do not apply to it. `formats` are the requested formats: the
/// command line's one, or each of the records' entries (the library API), checked as the command
/// line checks it alone; the refusals of the archive's report go to its `FormatRefusal::check`
/// (the command line's format fails the call, a format that fails alone leaves the others to the
/// search).
pub(crate) fn check_in_pssm_options(
    args: &ResolvedBlastpArgs,
    psi: &Arc<PsiSearch>,
    formats: &mut [FormatOutput<'_>],
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506, 537 (cited at
    // `PsiSearch::write_annot_posts`: the prolog, then the query's Bioseq joins the scope)
    // An exception of NCBI's object manager when the query joins the scope (`PsiSearch::
    // annot_abort`) ends the run after the prolog of its format, before any report: NCBI BLAST+
    // 2.17.0 `om/` cases t04 and k02 with -outfmt 10 (nothing on the standard output) and 20 (its
    // header line). No refusal of the reports below applies to it.
    if psi.annot.abort.is_some() {
        return Ok(());
    }
    // A run that stops before its search, or whose search strategy's request NCBI's stream throws
    // in (`PsiSearch::searches`: NCBI BLAST+ 2.17.0 probe u2.m2.s11n of line WQA D48, the error
    // archive, rc 255), writes no report and no round's archive.
    if !psi.searches(args.strategy.is_some(), args.db.is_some()) {
        return Ok(());
    }
    // The archive's request holds the PSSM that the search holds (`PsiSearch::archive_pssm`):
    // `-in_pssm`'s object, whose delayed member of another format the archive's stream writes
    // through `Traced`, which ends with NCBI's exception where NCBI's read of it fails (line
    // RG-F3 item O-2), but not where LOSAT's reader does not report that read as NCBI's
    // (`report::archive::pssm_unwritten`; the later rounds' PSSMs keep its query).
    let (Some(handle), Some(pssm)) = (args.archive.as_ref(), psi.archive_pssm.as_deref()) else {
        return Ok(());
    };
    for format in formats.iter_mut().filter(|format| format.is_archive()) {
        format
            .refusal
            .check(archive_pssm_check(args, psi, handle, pssm))?;
    }
    Ok(())
}

/// The refusal of the archive's report (`check_in_pssm_options`) with the archive's `handle` and
/// the PSSM that its request holds.
fn archive_pssm_check(
    args: &ResolvedBlastpArgs,
    psi: &PsiSearch,
    handle: &crate::report::archive::ArchiveHandle,
    pssm: &crate::report::serial::pssm::PssmWithParameters,
) -> Result<()> {
    // NCBI's stream stops at the matrix name that a PSSM of frequency ratios only lacks, in every
    // encoding that writes (`InPssmFile::matrix_name_unwritable`, which `-out_pssm` refuses too; a
    // value of `ARCHIVE_FORMAT` that NCBI writes nothing for has no stream to stop). With
    // `-subject` NCBI's archive stops earlier, at the PSSM round's empty database reference
    // (rc 3), which LOSAT answers as it does.
    if psi.archive_matrix_name_unwritable
        && args.db.is_some()
        && handle.encoding() != crate::report::archive::ArchiveEncoding::Nothing
    {
        bail!(
            "{}",
            super::in_pssm_files::matrix_name_refusal("in the archive of -outfmt 11")
        );
    }
    if let Some(gap) = crate::report::archive::pssm_unwritten(handle.encoding(), pssm) {
        let what = gap.what();
        let stream = match handle.encoding() {
            crate::report::archive::ArchiveEncoding::Xml => "XML (ARCHIVE_FORMAT=xml)",
            crate::report::archive::ArchiveEncoding::Text => "ASN.1 text (no ARCHIVE_FORMAT)",
            _ => "ASN.1 binary (ARCHIVE_FORMAT=bin)",
        };
        bail!(
            "-outfmt 11 in {stream} with a PSSM whose members hold {what} is not supported by LOSAT's PSIBLAST yet"
        );
    }
    Ok(())
}
