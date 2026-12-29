//! Unit tests of the query-anchored section of a PSSM query of the molecule `other` (line PS,
//! PS15b-2 fix 1 and R2; `write_unreadable_section`): NCBI BLAST+ 2.17.0 merges the HSPs with the
//! query's rows at the width of a nucleotide sequence, and its run stops where the merge fails:
//! with its deterministic `CAlnException` (reproduced via `NcbiException::into_io_error`, exit
//! 255) where two blocks of one subject row meet on a query row (`X_MERGE_START_ITERATOR`), where
//! the rows order shared segments in two ways (`BUILD_INFINITE_LOOP`), or where a later pass finds
//! no row of its HSP (`X_MERGE_PROPER_ROW`); and refused where `Build` reads past the end of a
//! row's starts (`MixError::NcbiReadsPastEnd`), with SIGSEGV where a query letter against a gap of
//! the subject opens a row of its own (`MixError::NcbiNullSecondRow`), with a read of freed memory
//! where `FillUnalignedRegions` replaces the last reference to a listed segment
//! (`MixError::NcbiFreesSegment`), or with a length below zero (`MixError::NcbiWrapsLength`). Each
//! expectation is NCBI's own run: the rows are NCBI's `-outfmt
//! "6 sseqid qstart sstart btop"` rows (from the PSSM's molecule `aa` twin, whose search is the
//! same), in their order, subjects numbered in order of first appearance, of psiblast with the
//! review kit's molecule `other` PSSMs
//! (`/home/kawato/losat-baselines/psiblast-20261025/PS/tmp/rev15b2/inputs/`:
//! `o/tk_other_stdaa.asn`, `ps/ps6c_other_iupacaa.asn`) and the subjects of
//! `/home/kawato/losat-baselines/psiblast-20261025/PS/tmp/fix15b2_t0/` (the PSSM's query with
//! letters deleted or inserted, and pieces of it), whose `-outfmt 1` NCBI answered (exit status 0),
//! ended with the merge's exception (255) or with SIGSEGV (139).

use super::tests::{push_btop, Stored};
use super::*;
use crate::ncbi_exception::{NcbiException, ThrowSite};

const START_ITERATOR_SITE: ThrowSite = ThrowSite {
    file: "src/objtools/alnmgr/alnmerger.cpp",
    line: 790,
    kind: "CAlnException::eMergeFailure",
    function: Some("ncbi::objects::CAlnMixMerger::x_Merge"),
};
const START_ITERATOR_MSG: &[u8] =
    b"CAlnMixMerger::x_Merge(): Internal error: Start iterator already exists for seq2.";

const PROPER_ROW_SITE: ThrowSite = ThrowSite {
    file: "src/objtools/alnmgr/alnmerger.cpp",
    line: 372,
    kind: "CAlnException::eMergeFailure",
    function: Some("ncbi::objects::CAlnMixMerger::x_Merge"),
};
const PROPER_ROW_MSG: &[u8] =
    b"CAlnMixMerger::x_Merge(): Proper row not found for the match. Cannot use fQuerySeqMergeOnly?";

const INFINITE_LOOP_SITE: ThrowSite = ThrowSite {
    file: "src/objtools/alnmgr/alnsegments.cpp",
    line: 168,
    kind: "CAlnException::eMergeFailure",
    function: Some("ncbi::objects::CAlnMixSegments::Build"),
};
const INFINITE_LOOP_MSG: &[u8] =
    b"CAlnMixSegments::Build(): Internal error: Infinite loop detected.";

/// The HSPs of `rows` (subject, qstart, sstart, BTOP) of psiblast's query whose Bioseq is not a
/// protein.
fn unreadable(rows: &[(u32, u32, u32, &str)]) -> Hsps {
    unreadable_in(rows, "PSIBLAST")
}

/// `unreadable(rows)` whose failed merge is refused in the name of `program`
/// (`UnreadableQuery::program`).
fn unreadable_in(rows: &[(u32, u32, u32, &str)], program: &str) -> Hsps {
    let mut hsps = Hsps::default();
    for &(subject, qstart, sstart, btop) in rows {
        push_btop(&mut hsps, subject, qstart, sstart, btop);
    }
    hsps.set_query_unreadable(program);
    hsps
}

/// The section of `hsps`: its bytes, or how NCBI's merge fails (the refusal's), before which the
/// section writes nothing.
fn section(hsps: &Hsps) -> Result<Vec<u8>, MergeFailure> {
    let mut out = Vec::new();
    match write_unreadable_section(&mut out, hsps) {
        Ok(()) => Ok(out),
        Err(error) => {
            let Some(refusal) = error
                .get_ref()
                .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
            else {
                panic!("{error}");
            };
            assert!(out.is_empty());
            Err(refusal.failure)
        }
    }
}

/// Asserts that `write_unreadable_section` writes nothing and returns NCBI's `CAlnException` with
/// `expected_site` and `expected_msg`, and that both `NativeError::of_writer` (CLI exit 255) and
/// `api::error::chain_bytes` (library) format the same exception report.
fn assert_throws(hsps: &Hsps, expected_site: ThrowSite, expected_msg: &[u8]) {
    let mut out = Vec::new();
    let error = write_unreadable_section(&mut out, hsps).expect_err("expected NCBI CAlnException");
    assert!(out.is_empty());
    let exception = NcbiException::of_io_error(&error).expect("io::Error must carry NcbiException");
    assert_eq!(exception.site(), expected_site);
    assert_eq!(exception.kind(), expected_site.kind);
    assert_eq!(exception.get_msg(), expected_msg);
    let expected_report = crate::cli::NativeError::exception(exception).message;
    let cli_error = crate::cli::NativeError::of_writer(error);
    let native = cli_error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("of_writer must map NcbiException to NativeError");
    assert_eq!(native.exit, 255);
    assert_eq!(native.message, expected_report);
    assert_eq!(
        crate::api::Error::search(&cli_error).message(),
        expected_report.as_slice()
    );
}

/// `assert_throws` on `unreadable(rows)`.
fn assert_rows_throw(
    rows: &[(u32, u32, u32, &str)],
    expected_site: ThrowSite,
    expected_msg: &[u8],
) {
    assert_throws(&unreadable(rows), expected_site, expected_msg);
}

/// The section of `rows` (`unreadable`, `section`).
fn rows_section(rows: &[(u32, u32, u32, &str)]) -> Result<Vec<u8>, MergeFailure> {
    section(&unreadable(rows))
}

/// The section of a merge that returns: a line feed.
fn line_feed() -> Result<Vec<u8>, MergeFailure> {
    Ok(b"\n".to_vec())
}

/// The widths of the merged Dense-seg of `hsps` with one gapless HSP of 10 letters added, whose
/// subject's Bioseq NCBI's scope finds a protein or not (`found`, `Hsps::set_subject_proteins`;
/// `None`: the program's). None: empty.
fn merged_widths(hsps: Hsps, found: Option<bool>) -> Vec<u32> {
    let molecules = FoundMolecules {
        subjects: found.as_ref().map(std::slice::from_ref),
        ..FoundMolecules::default()
    };
    merged_widths_of(hsps, molecules)
}

/// `merged_widths` with the molecules `found`, set after the HSP is added, as the sections do
/// (`Hsps::set_found`).
fn merged_widths_of(mut hsps: Hsps, found: FoundMolecules<'_>) -> Vec<u32> {
    push_btop(&mut hsps, 0, 1, 1, "10");
    hsps.set_found(found);
    aln_mix::merge(&hsps, &[0])
        .ok()
        .flatten()
        .expect("the merge returns")
        .widths
}

/// `hsps` with one HSP of query row `query` and subject 0 (one segment of 10).
fn with_hsp(mut hsps: Hsps, query: SeqKey) -> Hsps {
    hsps.push_dense_seg(
        query,
        0,
        Stored::of(&[0, 0]).view(),
        &[10],
        0,
        0,
        HspStrands::default(),
    );
    hsps
}

/// A TBLASTX HSP whose rows are a protein and a nucleotide sequence is left out of the merge
/// (`CAlnMix::x_ExtendDSWithWidths` throws), so a section of such HSPs merges no group; one whose
/// rows are both proteins is merged at width 1 with its Dense-seg's lengths in nucleotides, one
/// whose rows are both nucleotide sequences at width 3 with lengths in residues.
#[test]
fn a_tblastx_hsp_of_both_molecules_is_not_merged() {
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:176-225
    let merged = |query: bool, subject: bool| {
        let mut hsps = Hsps::of_translated_nucleotides(60);
        push_btop(&mut hsps, 0, 1, 1, "10");
        hsps.set_subject_proteins(&[subject]);
        if query {
            hsps.set_other_query_row(SeqKey::Query, true);
        }
        match aln_mix::merge(&hsps, &[0]) {
            Ok(merged) => merged.map(|merged| (merged.widths, merged.lens)),
            Err(error) => panic!("{error:?}"),
        }
    };
    assert_eq!(merged(true, false), None);
    assert_eq!(merged(false, true), None);
    assert_eq!(merged(true, true), Some((vec![1, 1], vec![30])));
    assert_eq!(merged(false, false), Some((vec![3, 3], vec![10])));
}

/// Each row's sequence and width in the merged Dense-seg of the HSPs `group` of `hsps`
/// (`aln_mix::merge`, whose `x_Merge` sets the widths by each sequence's molecule); `None` where
/// the merged Dense-seg has no widths (the mix holds one kind: the Dense-segs' widths stay).
fn row_widths(hsps: &Hsps, group: &[usize]) -> Option<Vec<(SeqKey, u32)>> {
    let merged = aln_mix::merge(hsps, group)
        .ok()
        .flatten()
        .expect("the merge returns");
    if merged.widths.is_empty() {
        return None;
    }
    Some(merged.ids.iter().copied().zip(merged.widths).collect())
}

/// The width of the first row of the sequence `key` in `widths` (`row_widths`).
fn width_of(widths: &[(SeqKey, u32)], key: SeqKey) -> u32 {
    widths
        .iter()
        .find(|&&(row, _)| row == key)
        .map(|&(_, width)| width)
        .expect("a row of the sequence")
}

#[test]
fn widths_follow_each_sequences_molecule() {
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1230-1238
    // Proteins only (BLASTP): the Dense-seg's widths stay, and the merged one has none.
    assert_eq!(merged_widths(Hsps::default(), None), Vec::<u32>::new());
    // A query whose Bioseq is not a protein with protein subjects (psiblast's PSSM query of the
    // molecule `other`): 3 for the query's row, 1 for the subject's.
    let mut other = Hsps::default();
    other.set_query_unreadable("PSIBLAST");
    assert_eq!(merged_widths(other, None), [3, 1]);
    // The same with nucleotide subjects (TBLASTN's): nucleotides only, so none.
    let mut other = Hsps::of_translated_subjects();
    other.set_query_unreadable("PSIBLAST");
    assert_eq!(merged_widths(other, None), Vec::<u32>::new());
    // A BLASTP subject whose Bioseq NCBI's scope finds a nucleotide sequence: 1 for the query's
    // row, 3 for the subject's.
    assert_eq!(merged_widths(Hsps::default(), Some(false)), [1, 3]);
    // A BLASTN subject whose Bioseq is a protein: 3 for the query's row, 1 for the subject's.
    assert_eq!(merged_widths(Hsps::of_nucleotides(), Some(true)), [3, 1]);
    // A BLASTN subject found as a nucleotide sequence: the program's, none.
    assert_eq!(
        merged_widths(Hsps::of_nucleotides(), Some(false)),
        Vec::<u32>::new()
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
/// The mirror (line RG-F3 item L2Q): a BLASTN archive's Seq-align whose query id finds a protein
/// query Bioseq (`F3/tmp/l2q/stage/blast_formatter/in/l5_l2_aa.asn`, `l2q_sev.asn`) puts a protein
/// row into the mix of nucleotide subjects: its rows take the width 1 and the subjects' and the
/// nucleotide query rows' the width 3 (NCBI then writes nothing of the section after its line
/// feed: the subject row's translation with the database's code 0 throws in the frame's `try`).
#[test]
fn widths_of_a_protein_query_row_in_a_blastn_section() {
    let protein_row = SeqKey::Row(1);
    let mut hsps = with_hsp(with_hsp(Hsps::of_nucleotides(), SeqKey::Query), protein_row);
    assert_eq!(row_widths(&hsps, &[0, 1]), None);
    hsps.set_other_query_row(protein_row, true);
    let widths = row_widths(&hsps, &[0, 1]).expect("the mix holds both kinds");
    assert_eq!(width_of(&widths, protein_row), 1);
    assert_eq!(width_of(&widths, SeqKey::Subject(0)), 3);
    assert_eq!(width_of(&widths, SeqKey::Query), 3);
    assert_eq!(hsps.query_rows(), vec![SeqKey::Query, protein_row]);
    // A group without the protein row holds nucleotides only: the widths stay.
    assert_eq!(row_widths(&hsps, &[0]), None);
}

/// The other direction (item L2Q, agent L2Q-5): a BLASTP archive's Seq-align whose query id finds
/// a nucleotide query Bioseq (`F3/tmp/l2q/stage/blast_formatter/in/l2q_bpn.asn`, `l2q_bpn1.asn`,
/// tests/blast_formatter rows `l2q_bpn*`) puts a nucleotide row into the mix of protein subjects:
/// its rows take the width 3 (NCBI translates them with the query's genetic code and shows
/// nucleotide positions) and the subjects' and the protein query rows' the width 1.
#[test]
fn widths_of_a_nucleotide_query_row_in_a_blastp_section() {
    let nucleotide_row = SeqKey::Row(1);
    let mut hsps = with_hsp(with_hsp(Hsps::default(), SeqKey::Query), nucleotide_row);
    hsps.set_other_query_row(nucleotide_row, false);
    let widths = row_widths(&hsps, &[0, 1]).expect("the mix holds both kinds");
    assert_eq!(width_of(&widths, nucleotide_row), 3);
    assert_eq!(width_of(&widths, SeqKey::Subject(0)), 1);
    assert_eq!(width_of(&widths, SeqKey::Query), 1);
    // A group without the nucleotide row holds proteins only: the widths stay.
    assert_eq!(row_widths(&hsps, &[0]), None);
    // The result's own query when its Bioseq is the nucleotide one (`l2q_bpn1`).
    let mut own = with_hsp(Hsps::default(), SeqKey::Query);
    own.set_other_query_row(SeqKey::Query, false);
    assert_eq!(
        row_widths(&own, &[0]),
        Some(vec![(SeqKey::Query, 3), (SeqKey::Subject(0), 1)])
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
/// A query row of the other molecule than the section's rows whose block's subjects are all of
/// its own molecule (tests/blast_formatter rows
/// `l2q_bnn_*`: a BLASTP archive whose block of the protein query 1 holds a Seq-align of query 1
/// and one whose query id names the nucleotide query 2, both against the nucleotide query 3 as
/// subject): blast_formatter marks the row by its own Bioseq (`other_query_rows`), so the mix
/// gives it the width 3, as NCBI's `IsProtein` does, and not the section's 1.
#[test]
fn widths_of_a_query_row_of_its_subjects_molecule() {
    let nucleotide_row = SeqKey::Row(1);
    let mut hsps = with_hsp(with_hsp(Hsps::default(), SeqKey::Query), nucleotide_row);
    hsps.set_subject_proteins(&[false]);
    // Unmarked, the row takes the section's molecule (`Hsps::hsp`).
    let widths = row_widths(&hsps, &[0, 1]).expect("the mix holds both kinds");
    assert_eq!(width_of(&widths, nucleotide_row), 1);
    hsps.set_other_query_row(nucleotide_row, false);
    let widths = row_widths(&hsps, &[0, 1]).expect("the mix holds both kinds");
    assert_eq!(width_of(&widths, SeqKey::Query), 1);
    assert_eq!(width_of(&widths, nucleotide_row), 3);
    assert_eq!(width_of(&widths, SeqKey::Subject(0)), 3);
    // Without query 1's Seq-align, nucleotides only: the widths stay.
    assert_eq!(row_widths(&hsps, &[1]), None);
    // The mirror (BLASTN): a protein query row against subjects found proteins.
    let protein_row = SeqKey::Row(1);
    let mut hsps = with_hsp(with_hsp(Hsps::of_nucleotides(), SeqKey::Query), protein_row);
    hsps.set_subject_proteins(&[true]);
    hsps.set_other_query_row(protein_row, true);
    let widths = row_widths(&hsps, &[0, 1]).expect("the mix holds both kinds");
    assert_eq!(width_of(&widths, SeqKey::Query), 3);
    assert_eq!(width_of(&widths, protein_row), 1);
    assert_eq!(width_of(&widths, SeqKey::Subject(0)), 1);
    assert_eq!(row_widths(&hsps, &[1]), None);
}

/// The sequences of a section whose merge fails before any row is read.
struct Unread;

impl Sequences for Unread {
    fn letters(&self, _seq: SeqKey, _from: u64, _to: u64, _out: &mut Vec<u8>) {
        unreachable!("a section whose merge fails reads no letters")
    }

    fn label(&self, _seq: SeqKey, _out: &mut Vec<u8>) {
        unreachable!("a section whose merge fails reads no label")
    }

    fn masks(&self, _seq: SeqKey, _out: &mut Vec<Mask>) {}

    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b
    }
}

/// A merge of a nucleotide query row of a BLASTP section that NCBI cannot finish (the layout of
/// `a_query_letter_against_a_gap_on_a_row_of_its_own_is_ncbis_crash`, whose widths are the same)
/// is refused by name, after nothing of the section; a protein row of a BLASTN section has its
/// own words. blast_formatter asks the same refusal before the object's first byte
/// (`refuse_other_row_merge`), which lets a section without such a row and a merge that NCBI
/// finishes pass.
#[test]
fn a_failed_merge_of_a_query_row_of_the_other_molecule_is_refused() {
    let mut hsps = Hsps::default();
    push_btop(&mut hsps, 0, 1, 1, "10A-10");
    assert!(refuse_other_row_merge(&hsps).is_ok());
    hsps.set_other_query_rows(|query| (query == SeqKey::Query).then_some(false));
    let early = refuse_other_row_merge(&hsps).unwrap_err();
    let mut finished = Hsps::default();
    push_btop(&mut finished, 0, 1, 1, "60");
    finished.set_other_query_row(SeqKey::Query, false);
    assert!(refuse_other_row_merge(&finished).is_ok());
    let mut out = Vec::new();
    let view = View {
        identity: false,
        anchored: true,
        html: false,
    };
    let error = write_section(&mut out, view, 60, &hsps, &Unread).unwrap_err();
    assert!(out.is_empty());
    let refusal = error
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
        .unwrap_or_else(|| panic!("{error}"));
    assert_eq!(refusal.failure, MergeFailure::Crash);
    assert_eq!(
        error.to_string(),
        "-outfmt 1 to 4 with a query id that names a nucleotide sequence where the program or the \
         subjects call for a protein sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 \
         cannot merge the query's alignments (it reads the query's rows as nucleotide rows there, \
         and crashes)"
    );
    assert_eq!(early.to_string(), error.to_string());
    let protein = UnreadableMergeRefusal {
        of: MergeOf::QueryRow { protein: true },
        failure: MergeFailure::Wraps,
    };
    assert!(protein.to_string().contains(
        "with a query id that names a protein sequence where the program or the subjects call for \
         a nucleotide sequence is not supported"
    ));
}

/// Review rvbfpsi F1: blast_formatter's check before the object's first byte
/// (`refuse_other_row_merge`) of a query that NCBI's display cannot read
/// (`Hsps::set_query_unreadable`, a PSSM query of the molecule `other`) refuses the merge that
/// NCBI cannot finish in the writer's words, naming the program run (`BLAST_FORMATTER`, review
/// rvbfpsi2 F6), and lets NCBI's exception and a finished merge pass to the writer. NCBI BLAST+
/// 2.17.0 blast_formatter `-outfmt 1` on psiblast's archives of the
/// PSSM of `tests/fixtures/pssm/ps6c_other_iupacaa.asn.gz` against the PSSM's query with its 11th
/// letter deleted (rows `psotherd10_1`: SIGSEGV after 19 bytes), its 21st letter deleted
/// (`psotherd20_1`: the merge's `CAlnException`, exit 255) or a letter inserted after its 20th
/// (`psotheri20_1`: exit 0), of tests/blast_formatter/cases.tsv; the Dense-segs are the
/// archives'.
#[test]
fn a_failed_merge_of_an_unread_pssm_query_is_refused_before_the_first_byte() {
    // Starts 0,0 10,-1 11,10; lens 10,1,49.
    let del10 = unreadable_in(&[(0, 1, 1, "10G-49")], "BLAST_FORMATTER");
    let early = refuse_other_row_merge(&del10).unwrap_err();
    let refusal = early
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
        .unwrap_or_else(|| panic!("{early}"));
    assert_eq!(refusal.failure, MergeFailure::Crash);
    assert_eq!(
        early.to_string(),
        "-outfmt 1 to 4 with a PSSM query of the molecule other is not supported by LOSAT's \
         BLAST_FORMATTER where NCBI BLAST+ 2.17.0 cannot merge the query's alignments (it reads \
         such a query as a nucleotide sequence there, and crashes)"
    );
    let mut out = Vec::new();
    let writer = write_unreadable_section(&mut out, &del10).unwrap_err();
    assert!(out.is_empty());
    assert_eq!(early.to_string(), writer.to_string());
    // Starts 0,0 20,-1 21,20; lens 20,1,39: NCBI's exception, which the writer writes after the
    // report's bytes before the section, as NCBI does.
    let del20 = unreadable_in(&[(0, 1, 1, "20L-39")], "BLAST_FORMATTER");
    assert!(refuse_other_row_merge(&del20).is_ok());
    assert_throws(&del20, START_ITERATOR_SITE, START_ITERATOR_MSG);
    // Starts 0,0 -1,20 20,21; lens 20,1,40.
    let ins20 = unreadable_in(&[(0, 1, 1, "20-W40")], "BLAST_FORMATTER");
    assert!(refuse_other_row_merge(&ins20).is_ok());
    assert_eq!(section(&ins20), line_feed());
}

/// Review R-L2Q-4a H-1: a section with a self-hit (the query's own Bioseq is subject 0) and a
/// nucleotide query row whose merge NCBI cannot finish (archive `bu5`, F3/tmp/rl2q4/a/probe: a
/// nucleotide row against its protein query as the subject, starts 0,0 10,-1 11,10; NCBI BLAST+
/// 2.17.0 crashes at -outfmt 1 to 4) gets the writer's refusal from the check before the
/// object's first byte (`merge_stop`), not an internal error.
#[test]
fn the_abort_check_of_a_failed_other_row_merge_gives_the_writers_refusal() {
    let row = SeqKey::Row(1);
    let mut hsps = Hsps::default();
    let starts = [0, 0, 10, -1, 11, 10];
    hsps.push_dense_seg(
        row,
        0,
        Stored::of(&starts).view(),
        &[10, 1, 10],
        0,
        0,
        HspStrands::default(),
    );
    hsps.set_query_bioseq(0);
    hsps.set_other_query_row(row, false);
    let early = merge_stop(&hsps).unwrap_err();
    let refusal = early
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
        .unwrap_or_else(|| panic!("{early}"));
    assert_eq!(refusal.failure, MergeFailure::Crash);
    let writer = refuse_other_row_merge(&hsps).unwrap_err();
    assert_eq!(early.to_string(), writer.to_string());
}

/// Line RG-KB item X7-3 PR-D review D6b (iii): a subject whose Bioseq NCBI's scope finds of the
/// other molecule than the program's subjects (`Hsps::found_other_subject`: a nucleotide query in
/// a BLASTX or RPSTBLASTN subject's place, a protein one in a TBLASTN subject's) mixes the merge's
/// widths as a query row of the other molecule does (alnmerger.cpp:138-145). Here a protein found
/// for the subject of a section of nucleotide rows, the widths of
/// `a_failed_merge_of_a_query_row_of_the_other_molecule_is_refused` (the query's rows 3, the
/// subject's 1) with its HSP: NCBI crashes. The check before the report's first byte
/// (`merge_stop`) merges that section, though no subject is the query's own Bioseq, and gives the
/// writer's refusal; before, it skipped the section (`Ok(None)`) and the writer stopped with an
/// internal error after the report's earlier bytes.
#[test]
fn a_failed_merge_of_a_subject_found_of_the_other_molecule_is_refused_before_the_report() {
    let mut hsps = Hsps::of_nucleotides();
    push_btop(&mut hsps, 0, 1, 1, "10A-10");
    hsps.set_subject_proteins(&[true]);
    let early = merge_stop(&hsps).unwrap_err();
    let refusal = early
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
        .unwrap_or_else(|| panic!("{early}"));
    assert_eq!(refusal.failure, MergeFailure::Crash);
    assert_eq!(
        early.to_string(),
        "-outfmt 1 to 4 with a subject whose Seq-id names a protein query or database sequence \
         is not supported by LOSAT where NCBI BLAST+ 2.17.0 cannot merge the query's alignments \
         (it reads that subject's rows as protein rows there, and crashes)"
    );
    let mut out = Vec::new();
    let view = View {
        identity: false,
        anchored: true,
        html: false,
    };
    let writer = write_section(&mut out, view, 60, &hsps, &Unread).unwrap_err();
    assert!(out.is_empty());
    assert_eq!(early.to_string(), writer.to_string());
    // A subject found of the program's molecule: no merge here (the writer's section).
    let mut own = Hsps::of_nucleotides();
    push_btop(&mut own, 0, 1, 1, "10A-10");
    own.set_subject_proteins(&[false]);
    assert!(matches!(merge_stop(&own), Ok(None)));
    // A BLASTX section whose second subject is found a nucleotide query: its words, where the
    // section aligns that subject; one that it does not align (or a subject without a Bioseq,
    // which the sections leave out) is not in the merge (review D7 NIT-B).
    let mut blastx = Hsps::of_translated_query(30);
    blastx.set_subject_proteins(&[true, false]);
    assert!(blastx.found_other_subject().is_none());
    push_btop(&mut blastx, 0, 1, 1, "10");
    assert!(blastx.found_other_subject().is_none());
    assert!(matches!(merge_stop(&blastx), Ok(None)));
    push_btop(&mut blastx, 1, 1, 1, "10");
    assert_eq!(blastx.found_other_subject(), Some(false));
    assert_eq!(
        merge_error(&blastx, aln_mix::MixError::NcbiWrapsLength).to_string(),
        "-outfmt 1 to 4 with a subject whose Seq-id names a nucleotide query or database \
         sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 cannot merge the query's \
         alignments (it reads that subject's rows as nucleotide rows there, and computes a \
         segment length below zero)"
    );
}

#[test]
fn widths_follow_the_found_query_molecule() {
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
    // blast_formatter's TBLASTN archive whose query location's Seq-id names a nucleotide
    // database sequence (line RG item X7-3, review8 probe n1/n2): NCBI's scope finds a nucleotide
    // query, so the mix holds nucleotides only and its rows have no widths (NCBI shows the
    // subjects' rows as untranslated nucleotides).
    let found = FoundMolecules {
        other_rows: &[(SeqKey::Query, false)],
        ..FoundMolecules::default()
    };
    let widths = merged_widths_of(Hsps::of_translated_subjects(), found);
    assert_eq!(widths, Vec::<u32>::new());
    // The searches' sequences tell nothing (`None`): the program's protein query, 1 and 3.
    let program = FoundMolecules::default();
    let widths = merged_widths_of(Hsps::of_translated_subjects(), program);
    assert_eq!(widths, [1, 3]);
    // A found query of the program's molecule changes nothing.
    let same = FoundMolecules {
        other_rows: &[(SeqKey::Query, true)],
        ..FoundMolecules::default()
    };
    let widths = merged_widths_of(Hsps::of_translated_subjects(), same);
    assert_eq!(widths, [1, 3]);
    // BLASTX's archive whose query location names a protein database sequence: proteins only.
    let blastx = FoundMolecules {
        other_rows: &[(SeqKey::Query, true)],
        ..FoundMolecules::default()
    };
    let widths = merged_widths_of(Hsps::of_translated_query(30), blastx);
    assert_eq!(widths, Vec::<u32>::new());
}

#[test]
fn a_row_of_another_query_keeps_the_program_molecule() {
    // Line RG-KB item X7-3 PR-D fix round 1 (review D1b NIT-2): the molecule of the Bioseq that
    // NCBI's scope finds for the section's query is its query row's only (`Hsps::set_found`); a
    // row of another query (`SeqKey::Row`) reads the program's query molecule, as
    // `OfQuery::is_protein` does, and a PSSM query of the molecule `other`
    // (`Hsps::set_query_unreadable`, `other_queries`) replaces the found one on the query row.
    let mut hsps = Hsps::of_translated_query(30);
    for query in [SeqKey::Query, SeqKey::Row(1)] {
        hsps.push_dense_seg(
            query,
            0,
            Stored::of(&[0, 0]).view(),
            &[1],
            0,
            0,
            HspStrands::default(),
        );
    }
    hsps.set_found(FoundMolecules {
        other_rows: &[(SeqKey::Query, true)],
        ..FoundMolecules::default()
    });
    let molecules = |hsps: &Hsps| [hsps.hsp(0).query_protein, hsps.hsp(1).query_protein];
    assert_eq!(molecules(&hsps), [true, false]);
    hsps.set_query_unreadable("PSIBLAST");
    assert_eq!(molecules(&hsps), [false, false]);
}

#[test]
fn empty_hsps_write_a_line_feed() {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2000-2095
    // When every aligned subject in a non-empty alignment set has no Bioseq handle,
    // `DisplaySeqalign` skips every subject in the merge loop and writes `\n`.
    assert_eq!(rows_section(&[]), line_feed());
}

#[test]
fn blocks_on_different_rows_are_merged_and_the_section_is_a_line_feed() {
    assert_eq!(rows_section(&[(0, 1, 1, "60")]), line_feed());
    // Starts 0 and 10: rows 0 and 1; the subject's letter alone goes to the subject's pass.
    assert_eq!(rows_section(&[(0, 1, 1, "10-A10")]), line_feed());
    // NCBI: `self`, `ins100`, `ins101` (a letter inserted in the subject).
    assert_eq!(rows_section(&[(0, 1, 1, "398")]), line_feed());
    assert_eq!(rows_section(&[(0, 1, 1, "100-W298")]), line_feed());
    assert_eq!(rows_section(&[(0, 1, 1, "101-W297")]), line_feed());
}

#[test]
fn two_blocks_of_one_hsp_meeting_on_a_row_are_ncbis_exception() {
    // Starts 0 and 12 (row 0), spans [0, 30) and [12, 42): the subject gets two starts in one
    // segment.
    assert_rows_throw(
        &[(0, 1, 1, "10A-A-10")],
        START_ITERATOR_SITE,
        START_ITERATOR_MSG,
    );
    // NCBI: `del101` (starts 0 and 102), `del2gap` (0 and 102), `del100_del200` (0 and 201, after
    // a query letter alone on row 1, which the matches of two rows come before).
    for btop in ["101T-296", "100F-T-296", "100F-99K-197"] {
        assert_rows_throw(&[(0, 1, 1, btop)], START_ITERATOR_SITE, START_ITERATOR_MSG);
    }
}

#[test]
fn a_query_letter_against_a_gap_on_a_row_of_its_own_is_ncbis_crash() {
    // Starts 0 and 11 (rows 0 and 2) and the query's letter alone at 10 (row 1).
    assert_eq!(
        rows_section(&[(0, 1, 1, "10A-10")]),
        Err(MergeFailure::Crash)
    );
    // NCBI: `del100`, `del103` (rows 0, 1 alone, 2), `two_self` and `two_ins` (another subject's
    // blocks on rows 0 and 2).
    assert_eq!(
        rows_section(&[(0, 1, 1, "100F-297")]),
        Err(MergeFailure::Crash)
    );
    assert_eq!(
        rows_section(&[(0, 1, 1, "103L-294")]),
        Err(MergeFailure::Crash)
    );
    assert_eq!(
        rows_section(&[(0, 1, 1, "398"), (1, 1, 1, "100F-297")]),
        Err(MergeFailure::Crash)
    );
    assert_eq!(
        rows_section(&[(0, 1, 1, "101-W297"), (1, 1, 1, "100F-297")]),
        Err(MergeFailure::Crash)
    );
}

#[test]
fn a_query_letter_against_a_gap_on_an_open_row_is_merged() {
    // NCBI: `del102` (the letter alone at 102 in row 0, inside the first block's span), `del3gap`
    // (at 100 in row 1, the row of the block after it).
    assert_eq!(rows_section(&[(0, 1, 1, "102D-295")]), line_feed());
    assert_eq!(rows_section(&[(0, 1, 1, "100F-T-D-295")]), line_feed());
    // NCBI: `two_cover` and `two_frag2`: another subject's block opened row 1.
    assert_eq!(
        rows_section(&[
            (0, 1, 1, "100F-297"),
            (1, 2, 1, "299"),
            (1, 317, 95, "3LQPFQFPT4LV")
        ]),
        line_feed()
    );
    assert_eq!(
        rows_section(&[
            (0, 1, 1, "100F-297"),
            (1, 3, 1, "298"),
            (1, 317, 94, "3LQPFQFPT4LV")
        ]),
        line_feed()
    );
}

/// The HSPs of subject `s1` of `t2a.faa` (its query's first 121 letters with a letter inserted
/// after 61).
const T2A_S1: &[(u32, u32, u32, &str)] = &[
    (0, 1, 1, "61-W60"),
    (0, 195, 108, "IV1KRKLKAND3LRVI1LI"),
    (0, 317, 97, "3LQPFQFPT4LV"),
    (0, 323, 88, "1DELV1LDLVMI1LI1"),
];

#[test]
fn shared_segments_in_two_orders_are_ncbis_exception() {
    // HSP 1: row 0 then row 1 (starts 0 and 10); HSP 2: row 1 then row 0 (starts 13 and 18). They
    // share a segment on each row, in the opposite orders of their subjects.
    assert_rows_throw(
        &[(0, 1, 1, "10-A10"), (1, 14, 1, "5-A10")],
        INFINITE_LOOP_SITE,
        INFINITE_LOOP_MSG,
    );
    assert_eq!(rows_section(&[(1, 14, 1, "5-A10")]), line_feed());
    // NCBI: `t2a -evalue 1e-10` (the same with blocks of 61, 60, 32 and 60 letters; Infinite loop
    // detected), and `t2none -evalue 1e-10`, whose second HSP's row 0 block starts after the first
    // HSP's row 0 span (no shared segment there).
    assert_rows_throw(
        &[(0, 1, 1, "61-W60"), (1, 101, 1, "32-W60")],
        INFINITE_LOOP_SITE,
        INFINITE_LOOP_MSG,
    );
    assert_eq!(
        rows_section(&[(0, 1, 1, "61-W60"), (1, 182, 1, "32-W60")]),
        line_feed()
    );
}

#[test]
fn a_later_pass_without_the_row_of_its_hsp_is_ncbis_exception() {
    // NCBI: `t2a_s1` (Proper row not found for the match): the first match of row 2 (start 316, the
    // third HSP's) gives the subject's first row to that HSP, so the letter alone of the first HSP
    // finds no row of its own; `t2none` (the same, with another subject).
    assert_rows_throw(T2A_S1, PROPER_ROW_SITE, PROPER_ROW_MSG);
    let mut t2none = T2A_S1.to_vec();
    t2none.push((1, 182, 1, "32-W60"));
    assert_rows_throw(&t2none, PROPER_ROW_SITE, PROPER_ROW_MSG);
    // NCBI: `t2a_s2` and `t2a` (Start iterator already exists for seq2): the first HSP's row taken
    // by a later HSP of the subject, whose blocks then meet its own.
    let t2a_s2 = [
        (0, 101, 1, "32-W60"),
        (0, 195, 7, "IV1KRKLKAND3LRVI1LIEAGAGL1R-C-1KT1TD1"),
    ];
    assert_rows_throw(&t2a_s2, START_ITERATOR_SITE, START_ITERATOR_MSG);
    let mut t2a = T2A_S1.to_vec();
    t2a.extend(t2a_s2.iter().map(|&(_, q, s, btop)| (1, q, s, btop)));
    assert_rows_throw(&t2a, START_ITERATOR_SITE, START_ITERATOR_MSG);
}

#[test]
fn the_hsp_that_ncbi_stops_at_in_round_1_of_tk_other_stdaa_is_ncbis_exception() {
    // BDT63523.1: 18 aligned columns from query start 200, 5 subject letters, 6 aligned columns
    // from query start 218 (row 2 both).
    let hsps = unreadable(&[(0, 201, 484, "1GF1LVVN2EPGD2RQ2KN1TGQE-Y-E-S-M-T1KH1LF2")]);
    assert_throws(&hsps, START_ITERATOR_SITE, START_ITERATOR_MSG);
    // A protein query's merge of the same HSP returns.
    let mut protein = Hsps::default();
    push_btop(
        &mut protein,
        0,
        201,
        484,
        "1GF1LVVN2EPGD2RQ2KN1TGQE-Y-E-S-M-T1KH1LF2",
    );
    assert!(merge_groups(&protein).is_ok());
}

/// Round 2 of `ps6c_other_iupacaa.asn -num_iterations 3 -inclusion_ethresh 10` (NCBI answers it).
const IUPAC_ROUND_2: &[(u32, u32, u32, &str)] = &[
    (
        0,
        1,
        4,
        "1MNAI1RKVIEH2TI8TSYTLIKINK3QKEKNIGKGMNQ1HR1LV1VI2SVLKEDTN4GETLGTTEIT3AS1EQVT",
    ),
    (1, 18, 145, "SN1YT1KS2YRQR1ERNLGYGNNF4"),
    (2, 19, 786, "TSYS2NQIL1QKQY1NAGEGN3"),
    (3, 4, 2806, "1RLVLETLF2GS1MR3KR"),
    (
        4,
        22,
        503,
        "1NR2QEQE2GEGE1-V-M-K-KKDHNCLLK1VI1HYSALIEFTLRNYDGT1GSTLGKTKILVFTQ1AQGK1VT",
    ),
    (5, 6, 611, "VIESLC1TI1PLMYFQ1GAKMSD4NK1YRQTQG1"),
];

/// Round 3 of the same run (NCBI stops with "Infinite loop detected").
const IUPAC_ROUND_3: &[(u32, u32, u32, &str)] = &[
    (
        0,
        1,
        4,
        "1MNAI1RKVIEH2TI8TSYTLIKINK3QKEKNIGKGMNQ1HR1LV1VI2SVLKEDTN4GETLGTTEIT3AS1EQVT",
    ),
    (
        1,
        22,
        503,
        "1NR2QEQE2GEGE1-V-M-K-KKDHNCLLK1VI1HYSALIEFTLRNYDGT1GSTLGKTKILVFTQ1AQGK1VT",
    ),
    (
        2,
        23,
        510,
        "NRIV1QEQE3GE1-V-M-K-KKDHNCLLK1VL1HYSALIEFTLRNYDGT1GSTLGKTKILVFTQ1AQGK1VT",
    ),
    (
        3,
        23,
        503,
        "NRIV1QEQE3GE1-V-M-K-KKDHNCLLK1VL1HYSALIEFTLRNYDGT1GSTLGKTKILVFTQ1AQGK1VT",
    ),
    (4, 6, 611, "VIESLC1TI1PLMYFQ1GAKMSD4NK1YRQTQG1"),
    (5, 18, 145, "SN1YT1KS2YRQR1ERNLGYGNNF4"),
    (6, 18, 785, "SETSYS2NQIL1QKQY1NAGEGN3"),
    (7, 4, 2806, "1RLVLETLF2GS1MR3KR"),
    (
        8,
        6,
        278,
        "VIEKLC2GVPLMK2GKKSSNTYYTLI-HKS2YNQN2NLGIGNNQKGHM1LEFNVGKNHV1LTEDTNRIYIGT1GSTIGC1IV",
    ),
    (
        9,
        23,
        591,
        "NR1YRQLQFEY1GQGENE1HN1LGFN1KPHYSVLIEDTDRPYKGSCAGATFGKTD1VLTI1AK",
    ),
];

#[test]
fn the_rounds_of_ps6c_other_iupacaa_are_ncbis() {
    assert_eq!(rows_section(IUPAC_ROUND_2), line_feed());
    assert_rows_throw(IUPAC_ROUND_3, INFINITE_LOOP_SITE, INFINITE_LOOP_MSG);
}

/// Round 1 of `tk_other_stdaa.asn -subject s.faa -num_iterations 2` of the differential corpus's
/// case z147 (`/home/kawato/losat-baselines/psiblast-20261025/PS/tmp/fix15b2_dz/cases_z/z147`,
/// letters 195-313 of the PSSM's query; row `db.ps15b2.p.othr.past.1`), which NCBI answers.
const Z147_ROUND_1: &[(u32, u32, u32, &str)] = &[
    (0, 195, 1, "119"),
    (0, 11, 6, "MNAK1RKVLEVLVVLTE1PGMDFRAC4YQLA1NLILYLQTQNEK1"),
    (0, 122, 65, "2GDTHSADAQHQLML2PAI-H-KNLRLWPEYVTCNSSK1VKKQ1"),
];

/// Round 2 of the same run: NCBI stops in `CAlnMixSegments::Build` with "CObject is corrupted"
/// (exit status 255, 3 runs of 3). The first match of the frame-1 row (the second HSP's first
/// block) gives the subject's first row to the second HSP, whose last block then lands on that
/// row inside the first HSP's segment.
const Z147_ROUND_2: &[(u32, u32, u32, &str)] = &[
    (0, 195, 1, "119"),
    (0, 107, 1, "VI1RKLKAKDN3RLIV1ILAEAGLG1-R-C1TK1DT1"),
];

#[test]
fn a_row_walked_past_its_end_is_refused() {
    assert_eq!(rows_section(Z147_ROUND_1), line_feed());
    let hsps = unreadable(Z147_ROUND_2);
    let merged = merge_groups(&hsps);
    assert!(
        matches!(merged, Err(aln_mix::MixError::NcbiReadsPastEnd)),
        "{:?}",
        merged.err()
    );
    assert_eq!(section(&hsps), Err(MergeFailure::ReadsPastEnd));
    let mut out = Vec::new();
    let error = write_unreadable_section(&mut out, &hsps).unwrap_err();
    assert!(out.is_empty());
    assert!(
        error
            .to_string()
            .contains("reads past the end of a row's starts and stops with a C++ exception"),
        "{error}"
    );
}

/// xorshift64*: the cases of `random_sections_end_as_ncbis_merge_can`, the same in every run.
struct Cases(u64);

impl Cases {
    fn below(&mut self, n: u32) -> u32 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        ((x.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) % u64::from(n)) as u32
    }

    /// A BTOP of 1 to 4 aligned blocks of 1 to 40 columns, with 1 to 4 letters of the query or of
    /// the subject alone between two blocks.
    fn btop(&mut self) -> String {
        let mut btop = String::new();
        for block in 0..1 + self.below(4) {
            if block > 0 {
                let gap = if self.below(2) == 0 { "A-" } else { "-A" };
                for _ in 0..1 + self.below(4) {
                    btop.push_str(gap);
                }
            }
            btop.push_str(&(1 + self.below(40)).to_string());
        }
        btop
    }
}

/// The rows of `a_fill_that_frees_a_listed_segment_is_refused`.
const FILL_FREES: &[(u32, u32, u32, &str)] = &[
    (0, 31, 134, "12"),
    (0, 42, 44, "8-A-A1A-A-A-A-8"),
    (0, 88, 96, "40"),
    (1, 39, 109, "16"),
];

/// Case 586 of `random_sections_end_as_ncbis_merge_can`: a fill of the frame-1 row starts on a
/// start of that row, whose segment it frees while `m_Segments` lists it (no NCBI run: a read of
/// freed memory has no defined result).
#[test]
fn a_fill_that_frees_a_listed_segment_is_refused() {
    let hsps = unreadable(FILL_FREES);
    let merged = merge_groups(&hsps);
    assert!(
        matches!(merged, Err(aln_mix::MixError::NcbiFreesSegment)),
        "{:?}",
        merged.err()
    );
    assert_eq!(section(&hsps), Err(MergeFailure::Freed));
}

/// The rows of `a_length_below_zero_is_refused`.
const LENGTH_WRAPS: &[(u32, u32, u32, &str)] = &[
    (0, 115, 77, "36A-3"),
    (0, 120, 69, "10-A-A-A29A-18A-A-A-A-29"),
    (1, 116, 150, "23"),
    (1, 8, 4, "9"),
    (1, 65, 4, "38-A-A32"),
    (2, 46, 1, "4A-A-4A-18-A-A-A-A12"),
    (2, 116, 109, "9-A-A-A-A11"),
    (3, 102, 126, "24-A-A-A-A33A-A-A-13"),
    (3, 4, 67, "39"),
    (3, 116, 89, "15A-35A-5A-A-A-A-39"),
];

/// Case 2890 of `random_sections_end_as_ncbis_merge_can`: a match's walk on its query row finds
/// the next start before its own position, where NCBI's length of the new segment wraps (no NCBI
/// run: NCBI then runs forever or goes on with lengths near 2^32).
#[test]
fn a_length_below_zero_is_refused() {
    let hsps = unreadable(LENGTH_WRAPS);
    let merged = merge_groups(&hsps);
    assert!(
        matches!(merged, Err(aln_mix::MixError::NcbiWrapsLength)),
        "{:?}",
        merged.err()
    );
    assert_eq!(section(&hsps), Err(MergeFailure::Wraps));
}

/// The HSPs of `rows` (subject, qstart, sstart, BTOP) of a blast_formatter archive's BLASTN
/// section whose query row names a protein (blast_formatter's `archive_hsps` marks it so): its
/// rows of the width 1, the subjects' 3.
fn protein_row_section(rows: &[(u32, u32, u32, &str)]) -> Hsps {
    let mut hsps = Hsps::of_nucleotides();
    for &(subject, qstart, sstart, btop) in rows {
        push_btop(&mut hsps, subject, qstart, sstart, btop);
    }
    hsps.set_other_query_row(SeqKey::Query, true);
    hsps
}

/// blast_formatter's refusal of `hsps` before the object's first byte (`refuse_other_row_merge`):
/// how NCBI's merge fails, and the text.
fn other_row_refusal(hsps: &Hsps) -> (MergeFailure, String) {
    let error = refuse_other_row_merge(hsps).unwrap_err();
    let failure = error
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
        .unwrap_or_else(|| panic!("{error}"))
        .failure;
    (failure, error.to_string())
}

/// Line RG-KB item aln-mix: a match on a row of the width 3 that holds starts of two frames
/// (module doc of `aln_mix`) starts 1 or 2 positions after a segment's start, so the look back of
/// `place` cuts that segment after 0 letters, and NCBI frees it while it walks its rows. The
/// rows of the hand-made archives `alnmix_n458` (official NCBI BLAST+ 2.17.0: SIGSEGV, three runs)
/// and `alnmix_n209` (SIGSEGV, three runs; its first match of one row alone cuts the segment of
/// 1 letter at 33 of the extra row of its HSP). LOSAT panicked on the first, and on the second
/// went on to a walk that does not move (`a_walk_that_does_not_move_is_refused`) and took memory
/// until it failed.
#[test]
fn a_cut_after_no_letters_that_frees_a_segment_is_refused() {
    let n458: &[(u32, u32, u32, &str)] = &[
        (0, 92, 106, "30A-A-A-A-22"),
        (0, 147, 107, "26"),
        (0, 134, 100, "6-A-A-A7-A-A7A-A-8"),
        (1, 76, 145, "6A-A-21A-A-A-A-37A-39"),
        (2, 48, 112, "2A-A-A-A-14-A-A19"),
        (2, 114, 102, "23-A-A-A27"),
    ];
    let n209: &[(u32, u32, u32, &str)] = &[(0, 1, 34, "1-A-A-A-A1"), (0, 1, 56, "1-A-A-A8A-2")];
    for rows in [n458, n209] {
        let hsps = protein_row_section(rows);
        let merged = merge_groups(&hsps);
        assert!(
            matches!(merged, Err(aln_mix::MixError::NcbiFreesSegment)),
            "{rows:?}: {:?}",
            merged.err()
        );
        let (failure, text) = other_row_refusal(&hsps);
        assert_eq!(failure, MergeFailure::Freed, "{rows:?}");
        assert!(
            text.ends_with(", and reads memory that it has freed)"),
            "{text}"
        );
    }
}

/// Asserts that the merge of `hsps` throws NCBI's `CAlnException` at `site` with `msg`, and that
/// blast_formatter's check before the object's first byte lets it through to the writer (NCBI
/// writes the report before the section, then the exception: exit 255).
fn assert_merge_throws(hsps: &Hsps, site: ThrowSite, msg: &[u8]) {
    match merge_groups(hsps) {
        Err(aln_mix::MixError::NcbiThrows(exception)) => {
            assert_eq!(exception.site(), site);
            assert_eq!(exception.get_msg(), msg);
        }
        merged => panic!("{:?}", merged.err()),
    }
    assert!(refuse_other_row_merge(hsps).is_ok());
}

/// Line RG-KB item aln-mix: a cut after 0 letters frees the segment only where its rows' writes
/// drop the last reference of it. In the hand-made archives `alnmix_m437` and `alnmix_m717` a
/// start iterator of the cut segment names the start of the other frame on a subject's row of the
/// width 3 (the step of an earlier cut's `tmp_start_i`), so the cut's write there replaces that
/// other segment, the cut segment stays held, and NCBI goes on to `Build`'s exception (official
/// NCBI BLAST+ 2.17.0: exit 255 after the report before the section, `-outfmt 1` and `4`). The
/// first version of the item's change refused both as a read of freed memory.
#[test]
fn a_cut_after_no_letters_that_frees_nothing_goes_on_as_ncbis_merge() {
    let m437: &[(u32, u32, u32, &str)] = &[(0, 34, 51, "9-A-A9"), (0, 38, 57, "2A-3-A-A10")];
    let m717: &[(u32, u32, u32, &str)] = &[(0, 10, 43, "8"), (0, 3, 54, "7-A2-A-A-A1A-A-A-A-3")];
    for rows in [m437, m717] {
        assert_merge_throws(
            &protein_row_section(rows),
            INFINITE_LOOP_SITE,
            INFINITE_LOOP_MSG,
        );
    }
}

/// Line RG-KB item aln-mix: the walk of a match's second row on a row of the width 3 with starts of
/// two frames inserts a start and steps back from the iterator that the last turn left (the step
/// back of `start2_i`, alnmerger.cpp:779-795). Where that iterator lags behind the new start (the
/// last segment's letters spanned a start of the other frame), the step names the start before it,
/// which becomes the segment's start iterator and the walk's. The hand-made archives
/// `alnmix_g13700` and `alnmix_g5733` then end at `Build`'s exception, `alnmix_g9911` at
/// `x_Merge`'s "Proper row not found" (official NCBI BLAST+ 2.17.0: exit 255 after the report
/// before the section). The first version of the item's change took the new start and refused
/// g13700 as a length below zero and threw "Start iterator already exists" on the other two.
#[test]
fn the_second_rows_walk_steps_back_from_its_lagging_iterator_as_ncbis() {
    let g13700: &[(u32, u32, u32, &str)] = &[
        (0, 25, 25, "5-A-A-A-A5-A11A-3"),
        (0, 39, 29, "9-A-A-A-A2-A-A-A12A-A-1"),
        (0, 9, 12, "6-A-A-A-A5A-A-1"),
    ];
    let g5733: &[(u32, u32, u32, &str)] = &[
        (0, 7, 35, "8-A-A-A3A-A-A-A-5A-A-A-9"),
        (0, 17, 4, "8-A8"),
        (1, 12, 11, "6A-A-A-A-7"),
        (2, 29, 2, "10"),
    ];
    let g9911: &[(u32, u32, u32, &str)] = &[
        (0, 18, 27, "2A-A-A-A-8A-A-9-A1"),
        (0, 12, 38, "9A-A-A-A-12A-7-A-A9"),
        (0, 5, 3, "12"),
        (1, 31, 60, "11-A-A7-A2-A12"),
        (2, 2, 30, "5-A-A-A1A-7-A-A-A-A8"),
        (2, 33, 18, "12"),
    ];
    for rows in [g13700, g5733] {
        assert_merge_throws(
            &protein_row_section(rows),
            INFINITE_LOOP_SITE,
            INFINITE_LOOP_MSG,
        );
    }
    assert_merge_throws(&protein_row_section(g9911), PROPER_ROW_SITE, PROPER_ROW_MSG);
}

/// Line RG-KB item aln-mix: a cut after 0 letters of a segment whose start iterator on a row names
/// that row's last start (a match 1 or 2 positions into a segment of a row of the width 3) keeps
/// the row's `end()`, where the step of `tmp_start_i` past that start lands, as the new segment's
/// start there (alnmerger.cpp:544). Storing it is defined, and NCBI's merge goes on with it: the
/// release build's `Build` only compares it (alnsegments.cpp:135). The hand-made archive
/// `alnmix_off36` (official NCBI BLAST+ 2.17.0: exit 255 with `Build`'s "Infinite loop detected"
/// after the report before the section, three identical runs) ends at that exception, which
/// LOSAT gives; `alnmix_off53` (no end in 60 s) goes on to a walk whose next start lies before its
/// own position, a length below zero (`MixError::NcbiWrapsLength`), which LOSAT refuses. The first
/// version of the item's change refused both as a read of freed memory, the second as a step
/// outside a row's starts at the store.
#[test]
fn a_cut_that_keeps_a_rows_end_goes_on_as_ncbis_merge() {
    let off36: &[(u32, u32, u32, &str)] = &[(0, 2, 38, "11A-12A-8"), (0, 31, 60, "7-A2-A1")];
    assert_merge_throws(
        &protein_row_section(off36),
        INFINITE_LOOP_SITE,
        INFINITE_LOOP_MSG,
    );
    let off53: &[(u32, u32, u32, &str)] = &[
        (0, 16, 20, "7-A-A5-A-A-A-A8"),
        (0, 12, 40, "1-A-A-A-A10-A-A-A9"),
    ];
    let hsps = protein_row_section(off53);
    let merged = merge_groups(&hsps);
    assert!(
        matches!(merged, Err(aln_mix::MixError::NcbiWrapsLength)),
        "{:?}",
        merged.err()
    );
    let (failure, text) = other_row_refusal(&hsps);
    assert_eq!(failure, MergeFailure::Wraps);
    assert!(
        text.ends_with(", and computes a segment length below zero)"),
        "{text}"
    );
}

/// Line RG-KB item aln-mix: a later read of a start iterator that a cut of 0 letters kept at a
/// row's `end()` (`tmp_start_i->first` of a later cut of the new segment, alnmerger.cpp:604 for
/// the overlap's split and :541 for the look back's) is undefined behavior, which LOSAT refuses.
/// Two of the random sections of the review 2 of the item whose model of NCBI's merge stops there
/// (no search or archive of the fixtures reaches it).
#[test]
fn a_read_of_a_rows_end_kept_as_a_start_is_refused() {
    let overlap: &[(u32, u32, u32, &str)] = &[
        (0, 25, 5, "10A-12A-A-2"),
        (0, 36, 12, "11"),
        (0, 28, 26, "12A-A-A-A-11A-8-A2"),
    ];
    let look_back: &[(u32, u32, u32, &str)] = &[
        (0, 16, 57, "5A-8"),
        (1, 14, 46, "2-A-A9A-A-A-3-A-A-A-A4"),
        (1, 10, 46, "9-A-A-A2A-5A-A-A-11"),
    ];
    for rows in [overlap, look_back] {
        let hsps = protein_row_section(rows);
        let merged = merge_groups(&hsps);
        assert!(
            matches!(merged, Err(aln_mix::MixError::NcbiStepsOffStarts)),
            "{rows:?}: {:?}",
            merged.err()
        );
        let (failure, text) = other_row_refusal(&hsps);
        assert_eq!(failure, MergeFailure::OffStarts, "{rows:?}");
        assert!(
            text.ends_with(", and reads or steps outside a row's starts)"),
            "{text}"
        );
    }
}

/// The rows of `a_second_rows_walk_past_the_first_rows_segments_is_refused`.
const WALK_PAST_FIRST_ROW: &[(u32, u32, u32, &str)] = &[
    (0, 24, 27, "9A-A-8-A-A1A-A-A-A-4"),
    (1, 39, 52, "8-A-A-A-A8-A-A-A-A2"),
];

/// Line RG-KB item aln-mix: the walk of a match's second row reads the first row's `end()` where
/// the first row's segments of the match hold fewer letters than the match (`start_i->second`,
/// alnmerger.cpp:757 or 780), undefined behavior, which LOSAT refuses before the object's first
/// byte. Case 49008 of the random sections of the review 3 of the item: the match at 47 of 4
/// letters on the query's row ends `place` at 47, whose segment an earlier cut left at 3 letters
/// (an earlier join of a second row's walk, alnmerger.cpp:769, had left one segment at two starts
/// of the query's row, and the cut was written through its start iterator at the other start); the
/// walk on the match's second row (an extra row of the width 3) goes from 46 to 55, and its second
/// turn finds `start_i` at the query's row's `end()` (no search or archive of the fixtures reaches
/// it). LOSAT gave an internal error there before, after the report's earlier bytes.
#[test]
fn a_second_rows_walk_past_the_first_rows_segments_is_refused() {
    let hsps = protein_row_section(WALK_PAST_FIRST_ROW);
    let merged = merge_groups(&hsps);
    assert!(
        matches!(merged, Err(aln_mix::MixError::NcbiStepsOffStarts)),
        "{:?}",
        merged.err()
    );
    let (failure, text) = other_row_refusal(&hsps);
    assert_eq!(failure, MergeFailure::OffStarts);
    assert!(
        text.ends_with(", and reads or steps outside a row's starts)"),
        "{text}"
    );
}

/// The rows of `a_walk_that_does_not_move_is_refused`.
const WALK_WITHOUT_END: &[(u32, u32, u32, &str)] =
    &[(0, 20, 200, "9-A8"), (0, 1, 50, "3-A-A-A-A-A-A-A2")];

/// Line RG-KB item aln-mix: the walk of a match of one row alone (the subject's letters against a
/// gap) on the extra row of its HSP, which holds its HSP's starts 49 and 59 of two frames (the
/// second came through the frame-2 row of the first HSP), cuts the segment at 49 after 1 letter,
/// steps on to 58 and meets 59 there: a segment of 0 letters, and the walk does not move. Official
/// NCBI BLAST+ 2.17.0 had not ended after 60 s at 25 MB of memory (hand-made archive
/// `alnmix_nend`, its rows); LOSAT's merge took memory until it failed.
#[test]
fn a_walk_that_does_not_move_is_refused() {
    let hsps = protein_row_section(WALK_WITHOUT_END);
    let merged = merge_groups(&hsps);
    assert!(
        matches!(merged, Err(aln_mix::MixError::NcbiRunsWithoutEnd)),
        "{:?}",
        merged.err()
    );
    let (failure, text) = other_row_refusal(&hsps);
    assert_eq!(failure, MergeFailure::Endless);
    assert_eq!(
        text,
        "-outfmt 1 to 4 with a query id that names a protein sequence where the program or the \
         subjects call for a nucleotide sequence is not supported by LOSAT where NCBI BLAST+ \
         2.17.0 cannot merge the query's alignments (it reads the query's rows as protein rows \
         there, and never ends)"
    );
}

/// Line RG-KB item X7-3 (review rv2070m LOW-1): `merge_stop`'s arm for a section with the query's
/// own Bioseq and a subject's Bioseq found of the other molecule (`found_other` and `shared`:
/// BLASTX's database protein whose Seq-id names the nucleotide query, found a nucleotide and the
/// query's own) gives the writer's refusal before the report's first byte for each
/// `MergeFailure` that the arms before it leave: the walk without end and the step off a row's
/// starts (dev's #2202) as the read past a row's starts, the free and the length below zero.
/// NCBI's crash there is its abort (`MergeStop::Aborts`, an arm before). Each case is the rows of
/// a test above with the molecules that NCBI's scope finds for the subjects
/// (`Hsps::set_subject_proteins`), which give each HSP the molecules and widths of that test's
/// section, all that the merge reads of the section but `query_bioseq`: found nucleotide subjects
/// of a protein query as `protein_row_section`'s protein query row of nucleotide subjects, found
/// protein subjects of a nucleotide query as `unreadable`'s PSSM query of the molecule `other`.
/// The query's own Bioseq is a subject without HSPs (`Hsps::set_query_bioseq`): the merge, which
/// reads it only at that subject's rows, ends as the test's, and the section is `shared`. Without
/// the arm these ends are LOSAT internal errors (`unasked_merge_stop`; the free's, the arm after).
#[test]
fn a_failed_merge_of_a_found_subject_beside_the_querys_own_bioseq_is_refused_before_the_report() {
    let view = View {
        identity: false,
        anchored: true,
        html: false,
    };
    // The section of `rows` whose subjects NCBI's scope finds proteins if `proteins` (the query
    // then is a nucleotide sequence), else nucleotide sequences (of a protein query), with the
    // query's own Bioseq after them if `own`.
    let found = |rows: &[(u32, u32, u32, &str)], proteins: bool, own: bool| {
        let mut hsps = if proteins {
            Hsps::of_nucleotides()
        } else {
            Hsps::default()
        };
        for &(subject, qstart, sstart, btop) in rows {
            push_btop(&mut hsps, subject, qstart, sstart, btop);
        }
        let subjects = rows.iter().map(|row| row.0 + 1).max().unwrap_or(0);
        hsps.set_subject_proteins(&vec![proteins; subjects as usize]);
        if own {
            hsps.set_query_bioseq(subjects);
        }
        hsps
    };
    // (rows, found proteins, the merge's end, its failure, the end of the refusal's text)
    let cases: [(&[(u32, u32, u32, &str)], bool, &str, MergeFailure, &str); 5] = [
        (
            WALK_WITHOUT_END,
            false,
            "NcbiRunsWithoutEnd",
            MergeFailure::Endless,
            "never ends",
        ),
        (
            WALK_PAST_FIRST_ROW,
            false,
            "NcbiStepsOffStarts",
            MergeFailure::OffStarts,
            "reads or steps outside a row's starts",
        ),
        (
            Z147_ROUND_2,
            true,
            "NcbiReadsPastEnd",
            MergeFailure::ReadsPastEnd,
            "reads past the end of a row's starts and stops with a C++ exception",
        ),
        (
            FILL_FREES,
            true,
            "NcbiFreesSegment",
            MergeFailure::Freed,
            "reads memory that it has freed",
        ),
        (
            LENGTH_WRAPS,
            true,
            "NcbiWrapsLength",
            MergeFailure::Wraps,
            "computes a segment length below zero",
        ),
    ];
    for (rows, proteins, merge_end, failure, end) in cases {
        let hsps = found(rows, proteins, true);
        let merged = merge_groups(&hsps);
        assert_eq!(
            format!("{:?}", merged.as_ref().err()),
            format!("Some({merge_end})"),
            "{rows:?}"
        );
        let early = merge_stop(&hsps).unwrap_err();
        let refusal = early
            .get_ref()
            .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
            .unwrap_or_else(|| panic!("{rows:?}: {early}"));
        assert_eq!(refusal.failure, failure, "{rows:?}");
        let molecule = if proteins { "protein" } else { "nucleotide" };
        assert_eq!(
            early.to_string(),
            format!(
                "-outfmt 1 to 4 with a subject whose Seq-id names a {molecule} query or database \
                 sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 cannot merge the \
                 query's alignments (it reads that subject's rows as {molecule} rows there, and \
                 {end})"
            )
        );
        let mut out = Vec::new();
        let writer = write_section(&mut out, view, 60, &hsps, &Unread).unwrap_err();
        assert!(out.is_empty(), "{rows:?}");
        assert_eq!(writer.to_string(), early.to_string());
        // Without the query's own Bioseq, the arm for a found subject alone: the same refusal.
        let alone = merge_stop(&found(rows, proteins, false)).unwrap_err();
        assert_eq!(alone.to_string(), early.to_string());
    }
    // The crash of the HSP of the first test of a subject found of the other molecule, beside the
    // query's own Bioseq: NCBI's abort, which an arm before asks.
    let crash = found(&[(0, 1, 1, "10A-10")], true, true);
    assert!(matches!(
        merge_groups(&crash),
        Err(aln_mix::MixError::NcbiNullSecondRow)
    ));
    assert_eq!(merge_stop(&crash).unwrap(), Some(MergeStop::Aborts));
}

#[test]
fn random_sections_end_as_ncbis_merge_can() {
    // Each merge of the HSPs that a search can give such a query returns (a line feed) or ends as
    // NCBI's does: never at a LOSAT internal error or a panic. 1 to 4 subjects of 1 to 3 HSPs
    // each, anywhere on the first 150 letters of the query and the subject.
    let mut cases = Cases(0x5eed_0015_b2f1_0001);
    let mut ends = [0usize; 8];
    let mut unexpected = Vec::new();
    for case in 0..40_000 {
        let mut hsps = Vec::new();
        for subject in 0..1 + cases.below(4) {
            for _ in 0..1 + cases.below(3) {
                let (qstart, sstart) = (1 + cases.below(150), 1 + cases.below(150));
                hsps.push((subject, qstart, sstart, cases.btop()));
            }
        }
        let rows: Vec<(u32, u32, u32, &str)> = hsps
            .iter()
            .map(|(subject, qstart, sstart, btop)| (*subject, *qstart, *sstart, btop.as_str()))
            .collect();
        let mut out = Vec::new();
        let written = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            write_unreadable_section(&mut out, &unreadable(&rows))
        }));
        let end = match written {
            Ok(Ok(())) => {
                assert_eq!(out, b"\n", "case {case}: {rows:?}");
                0
            }
            Ok(Err(error)) => {
                if NcbiException::of_io_error(&error).is_some() {
                    1
                } else {
                    match error
                        .get_ref()
                        .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
                        .map(|refusal| refusal.failure)
                    {
                        Some(MergeFailure::ReadsPastEnd) => 2,
                        Some(MergeFailure::Crash) => 3,
                        Some(MergeFailure::Freed) => 4,
                        Some(MergeFailure::Wraps) => 5,
                        Some(MergeFailure::Endless) => 6,
                        Some(MergeFailure::OffStarts) => 7,
                        None => {
                            unexpected.push(format!("case {case}: {rows:?}: {error}"));
                            continue;
                        }
                    }
                }
            }
            Err(_) => {
                unexpected.push(format!("case {case}: {rows:?}: a panic"));
                continue;
            }
        };
        ends[end] += 1;
    }
    // Every case ends as one of NCBI's ends, and each end but the walk without end and the step
    // outside a row's starts is met (line feed, CAlnException, read past a row's end, crash, freed
    // memory, a length below zero; no case of this seed ran without end before LOSAT's refusals,
    // line RG-KB item aln-mix, so `a_walk_that_does_not_move_is_refused` holds that one, and
    // `a_read_of_a_rows_end_kept_as_a_start_is_refused` the read outside the starts).
    assert!(
        unexpected.is_empty(),
        "{} cases: {:?}",
        unexpected.len(),
        &unexpected[..unexpected.len().min(8)]
    );
    assert!(ends[..6].iter().all(|&count| count > 0), "{ends:?}");
}
