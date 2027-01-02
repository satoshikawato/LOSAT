//! TBLASTX's query-anchored section of a query record that is also a subject under `-parse_deflines`
//! (line RG T3c fix 1, `aln_mix`: one `CAlnMixSeq` of both rows with `fForceTranslation`). The first
//! tests each compare a recorded section of NCBI BLAST+ 2.17.0, the case of its name in
//! `LOSAT/tests/unit/query_anchored_cases/t3c_self.tsv`, where a comment says what it shows; then
//! come the sections on which NCBI's merge throws (line RG T3c fix 2), whose sequences are in the
//! same file, and those on which it does not end.

use super::tests_recorded::{check, code, recorded, Probe, Row};
use super::*;
use crate::ncbi_exception::NcbiException;

#[test]
fn tblastx_self_record_folds_into_the_query_row() {
    check("t3c_self", "tblastx_self_record_folds_into_the_query_row");
}

#[test]
fn tblastx_self_record_alone() {
    check("t3c_self", "tblastx_self_record_alone");
}

#[test]
fn tblastx_self_record_with_seg_masks() {
    check("t3c_self", "tblastx_self_record_with_seg_masks");
}

#[test]
fn tblastx_self_record_subject_loc() {
    check("t3c_self", "tblastx_self_record_subject_loc");
}

#[test]
fn tblastx_self_record_repeats_format_1() {
    check("t3c_self", "tblastx_self_record_repeats_format_1");
}

#[test]
fn tblastx_self_record_repeats_format_2() {
    check("t3c_self", "tblastx_self_record_repeats_format_2");
}

#[test]
fn tblastx_self_record_repeats_format_3() {
    check("t3c_self", "tblastx_self_record_repeats_format_3");
}

#[test]
fn tblastx_self_record_repeats_format_4() {
    check("t3c_self", "tblastx_self_record_repeats_format_4");
}

/// A TBLASTX query whose own record is subject `own` of `subjects`, each given as the name of its
/// sequence in `t3c_self.tsv` and its label; genetic code 1, no masks.
fn self_probe(query: (&str, &str), subjects: &[(&str, &str)], own: u32) -> Probe {
    let sequences = recorded("t3c_self").sequences;
    let named = |&(name, label): &(&str, &str)| (sequences[name].clone(), label.to_string());
    Probe {
        program: "tblastx".to_string(),
        query: named(&query),
        subjects: subjects.iter().map(named).collect(),
        masks: Vec::new(),
        query_code: Some(code(1)),
        subject_code: Some(code(1)),
        own: Some(own),
    }
}

/// The section of the HSPs `rows` of `probe` (`self_probe`) on which NCBI's merge throws: its
/// exception. Not an abort (`merge_stop`), and `write_section` writes nothing of it and fails with
/// NCBI's exception.
fn thrown(probe: &Probe, rows: &[Row<&str>]) -> NcbiException {
    let hsps = probe.hsps(rows);
    assert_ne!(
        merge_stop(&hsps).expect("the merge"),
        Some(MergeStop::Aborts)
    );
    let view = View {
        identity: true,
        anchored: true,
        html: false,
    };
    let mut out = Vec::new();
    let error = write_section(&mut out, view, 60, &hsps, probe).expect_err("NCBI's merge throws");
    assert!(out.is_empty(), "{}", String::from_utf8_lossy(&out));
    crate::ncbi_exception::NcbiException::of_io_error(&error)
        .expect("NCBI's exception")
        .clone()
}

// probe `f1.rep2.qs.f1` of `T/t3/fix1_t3c/cases_fix1.tsv` (`-query_loc 1-300 -subject_loc 301-600`): the
// record's two copies kept apart, so the first HSP of the record with itself that the merge takes puts
// subject positions on the query's own row where it has none, and NCBI's `x_Merge` throws (exit 255:
// `Start iterator already exists for seq2.` at alnmerger.cpp:790; the whole report is fixture row
// `db.of1.tx.throw.si.f1`).
#[test]
fn tblastx_self_record_merge_throws() {
    let rep2 = ("rep2/rep2", "rep2");
    let probe = self_probe(rep2, &[rep2], 0);
    let rows: &[Row<&str>] = &[
        (0, 1, 300, 301, 600, 1, 1, "100"),
        (0, 298, 2, 598, 302, -3, -3, "99"),
        (0, 300, 1, 600, 301, -1, -1, "100"),
        (0, 3, 299, 303, 599, 3, 3, "99"),
        (0, 299, 3, 599, 303, -2, -2, "99"),
        (0, 2, 298, 302, 598, 2, 2, "99"),
        (
            0,
            104,
            166,
            429,
            367,
            2,
            -1,
            "2NDRDMISRSF2AKCEILDGLASTLTLVENVLRT1",
        ),
        (
            0,
            129,
            67,
            404,
            466,
            -1,
            2,
            "2DNDRIMRSFS2KAECLIGDALTSTLVLNELVTR1",
        ),
    ];
    let exception = thrown(&probe, rows);
    assert_eq!(
        exception.site(),
        crate::ncbi_exception::ThrowSite {
            file: "src/objtools/alnmgr/alnmerger.cpp",
            line: 790,
            kind: "CAlnException::eMergeFailure",
            function: Some("ncbi::objects::CAlnMixMerger::x_Merge"),
        }
    );
    assert_eq!(
        exception.get_msg(),
        b"CAlnMixMerger::x_Merge(): Internal error: Start iterator already exists for seq2."
    );
}

// review 2 of line RG T3c fix 1, case `mg0.sx.f1` of `T/t3/review2_t3c/cases_mg.tsv` (`-subject_loc 154-303
// -seg no`; the HSPs of `mg0.sx.f6`): a tandem record `A+A` and a subject `x` that holds `A`. The first HSP
// of the record with itself that the merge takes has starts of the query's other matches as its subject
// positions, so the walk joins two segments of the query's row (alnmerger.cpp:753-771), and `Build` meets
// the loop and throws (exit 255: `Infinite loop detected.` at alnsegments.cpp:168; fixture row
// `db.of1.tx.throw.il.f4`).
#[test]
fn tblastx_self_record_build_throws() {
    let subjects = [("mg0_sx/mg0", "mg0"), ("mg0_sx/mx0", "mx0")];
    let probe = self_probe(("mg0_q/mg0", "mg0"), &subjects, 0);
    let rows: &[Row<&str>] = &[
        (1, 303, 154, 303, 154, -1, -1, "50"),
        (1, 150, 1, 303, 154, -1, -1, "50"),
        (1, 1, 150, 154, 303, 1, 1, "50"),
        (1, 154, 303, 154, 303, 1, 1, "50"),
        (1, 3, 149, 156, 302, 3, 3, "49"),
        (1, 156, 302, 156, 302, 3, 3, "49"),
        (1, 301, 155, 301, 155, -3, -3, "49"),
        (1, 148, 2, 301, 155, -3, -3, "49"),
        (1, 2, 148, 155, 301, 2, 2, "49"),
        (1, 155, 301, 155, 301, 2, 2, "49"),
        (1, 302, 156, 302, 156, -2, -2, "49"),
        (1, 149, 3, 302, 156, -2, -2, "49"),
        (0, 303, 154, 303, 154, -1, -1, "50"),
        (0, 150, 1, 303, 154, -1, -1, "50"),
        (0, 1, 150, 154, 303, 1, 1, "50"),
        (0, 154, 303, 154, 303, 1, 1, "50"),
        (0, 3, 149, 156, 302, 3, 3, "49"),
        (0, 156, 302, 156, 302, 3, 3, "49"),
        (0, 301, 155, 301, 155, -3, -3, "49"),
        (0, 148, 2, 301, 155, -3, -3, "49"),
        (0, 2, 148, 155, 301, 2, 2, "49"),
        (0, 155, 301, 155, 301, 2, 2, "49"),
        (0, 302, 156, 302, 156, -2, -2, "49"),
        (0, 149, 3, 302, 156, -2, -2, "49"),
    ];
    let exception = thrown(&probe, rows);
    assert_eq!(
        exception.site(),
        crate::ncbi_exception::ThrowSite {
            file: "src/objtools/alnmgr/alnsegments.cpp",
            line: 168,
            kind: "CAlnException::eMergeFailure",
            function: Some("ncbi::objects::CAlnMixSegments::Build"),
        }
    );
    assert_eq!(
        exception.get_msg(),
        b"CAlnMixSegments::Build(): Internal error: Infinite loop detected."
    );
}

/// The refusal of `merge_stop` for a section with the query's own Bioseq, which the writer gives
/// too, and where NCBI's merge ends (`UnreadableMergeRefusal::failure`).
fn refused(probe: &Probe, rows: &[Row<&str>]) -> String {
    let hsps = probe.hsps(rows);
    let early = merge_stop(&hsps).expect_err("a merge without a checkable result");
    assert!(
        early
            .get_ref()
            .is_some_and(|inner| inner.is::<UnreadableMergeRefusal>()),
        "{early}"
    );
    let view = View {
        identity: false,
        anchored: true,
        html: false,
    };
    let mut out = Vec::new();
    let writer = write_section(&mut out, view, 60, &hsps, probe).expect_err("the same merge");
    assert!(out.is_empty(), "{}", String::from_utf8_lossy(&out));
    assert_eq!(writer.to_string(), early.to_string());
    early.to_string()
}

/// `count` random sections of a TBLASTX query that is also a subject, each given to `check` with
/// its HSPs: two to seven ungapped HSPs of the query with three subjects, one of them its own
/// record, at close places, so that starts of the subject's side meet starts of the query's. Most
/// HSPs of a section are of one query frame (any of the six; the merge has a mix for each), a
/// subject's frames are any, on both strands.
pub(super) fn random_self_sections(count: u32, mut check: impl FnMut(&Hsps, &[Row<String>])) {
    let subjects = ["rep2", "a", "b"].map(|label| ("rep2/rep2", label));
    let mut probe = self_probe(("rep2/rep2", "rep2"), &subjects, 0);
    let length = probe.query.0.len() as u32;
    let mut seed = 0x5eed_d63a_2027_0001u64;
    let mut below = |n: u32| {
        seed ^= seed >> 12;
        seed ^= seed << 25;
        seed ^= seed >> 27;
        ((seed.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) % u64::from(n)) as u32
    };
    // The first and the last position of `len` codons from codon `codon` of `frame` on.
    let place = |frame: i8, codon: u32, len: u32| {
        let before = u32::from(frame.unsigned_abs()) - 1 + 3 * codon;
        if frame > 0 {
            (before + 1, before + 3 * len)
        } else {
            (length - before, length - before - 3 * len + 1)
        }
    };
    let signed = |minus: bool, frame: u32| {
        if minus {
            -1 - frame as i8
        } else {
            1 + frame as i8
        }
    };
    for _ in 0..count {
        probe.own = Some(below(3));
        let (minus, frame) = (below(2) == 1, below(3));
        let spread = [6, 25, 60][below(3) as usize];
        let rows: Vec<Row<String>> = (0..2 + below(6))
            .map(|_| {
                let len = 4 + below(24);
                let qframe = match below(12) {
                    0 => signed(below(2) == 1, below(3)),
                    _ => signed(minus, frame),
                };
                let sframe = match below(3) {
                    0 => signed(minus != (below(5) == 0), below(3)),
                    _ => qframe,
                };
                let (qstart, qend) = place(qframe, below(spread), len);
                let (sstart, send) = place(sframe, below(spread), len);
                (
                    below(3),
                    qstart,
                    qend,
                    sstart,
                    send,
                    qframe,
                    sframe,
                    len.to_string(),
                )
            })
            .collect();
        check(&probe.hsps(&rows), &rows);
    }
}

/// Line WQA item D63-sh1 (#2271): a merge of TBLASTX's rows with the query's own Bioseq ends as
/// NCBI's does, at one of its exceptions, or, where NCBI's takes a segment length below zero, at
/// LOSAT's refusal, and never at a LOSAT internal error.
#[test]
fn tblastx_self_record_merge_never_ends_at_an_internal_error() {
    let mut ends = std::collections::BTreeMap::<String, usize>::new();
    random_self_sections(60_000, |hsps, rows| {
        let end = match merge_stop(hsps) {
            Ok(stop) => format!("{stop:?}"),
            Err(error) => {
                let refusal = error
                    .get_ref()
                    .and_then(|inner| inner.downcast_ref::<UnreadableMergeRefusal>())
                    .unwrap_or_else(|| panic!("{rows:?}: {error}"));
                format!("{:?}", refusal.failure)
            }
        };
        *ends.entry(end).or_default() += 1;
    });
    let met: Vec<&str> = ends.keys().map(String::as_str).collect();
    assert_eq!(met, ["None", "Some(Throws)", "Wraps"], "{ends:?}");
}

// The HSPs of the plus frame 1 of fixture row `db.sh1ids.tblastx.own.s4.f1`
// (`tests/db_search/README.md`). The first own HSP that the merge takes has the subject start 0,
// where the query's row has the start of a segment of 22 letters (`P01001.1` and the query before
// `fill1`'s HSP). The second row's walk puts the HSP's segment of 49 letters there in its place, so
// it reaches past the row's next start (66). The second own HSP starts in that segment (27), and
// its walk, at the segment's end (147), finds the start 66, 81 positions (27 letters) behind. NCBI
// BLAST+ 2.17.0 does not end there (two runs of the row, each stopped after 60 s of CPU with the 18
// bytes of its first lines).
#[test]
fn tblastx_self_record_merge_that_never_ends_is_refused() {
    let subjects = ["P01001.1", "P01001", "fill1"].map(|label| ("rep2/rep2", label));
    let probe = self_probe(("rep2/rep2", "sp|P01001|"), &subjects, 1);
    let rows: &[Row<&str>] = &[
        (0, 1, 411, 1, 411, 1, 1, "137"),
        (1, 181, 327, 1, 147, 1, 1, "49"),
        (1, 28, 171, 157, 300, 1, 1, "48"),
        (2, 67, 366, 1, 300, 1, 1, "100"),
    ];
    assert_eq!(
        refused(&probe, rows),
        "-outfmt 1 to 4 with a query that is also a subject (one Seq-id) is not supported by LOSAT \
         where NCBI BLAST+ 2.17.0 cannot merge the query's alignments (it puts the rows of both on \
         one sequence there, and computes a segment length below zero)"
    );
}
