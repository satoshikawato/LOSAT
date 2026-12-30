use super::*;
use crate::algorithm::tblastn::stage_d_pipeline::{
    run_local_for_report, LocalStageDProfile, LocalStageDScoring,
};
use crate::api::local_blast::{FormatOutput, OutputSink};
use crate::core::composition_adjustment::redo_alignment::BlastCompoAdjustMode;
use crate::utils::seg::SegParams;

/// The formats whose reports make a title for a `-subject` record without one.
#[test]
fn the_formats_that_make_titles_are_pinned() {
    for number in (0..=18).chain([20]) {
        let formats = found_formats([number.to_string()]);
        let writer = subject_found_writers(&formats).writers[0];
        assert_eq!(
            writer.makes_titles(),
            matches!(number, 0..=5 | 13..=16 | 18),
            "{number}"
        );
    }
}

// The reports that read no letters of the reported database sequences: a value read wrongly
// here reaches `SubjectLetters::Lengths::nt`, which panics.
#[test]
fn only_the_reports_that_show_letters_read_the_subjects() {
    let reads_by = |hits: bool, recounted: bool, outfmts: &[&str]| {
        formats_read_subject_letters(hits, recounted, outfmts.iter().copied())
    };
    let reads = |outfmt: &str| reads_by(false, false, &[outfmt]);
    for outfmt in [
        "0",
        "5",
        "13",
        "14",
        "15",
        "16",
        "6 sseq",
        "6 qseq",
        "6 btop",
        "6 positive",
        "6 ppos",
        "7 std sseq",
        "10 sseq",
        "20 btop",
        // Alone in the counts' block, `nident` reads the rows of some HSPs.
        "6 nident",
        "not a format",
    ] {
        assert!(reads(outfmt), "{outfmt}");
    }
    for outfmt in [
        "6",
        "7",
        "10",
        "20",
        "6 std",
        "6 qseqid sseqid slen evalue",
        "6 nident pident",
        "8",
        "9",
        "11",
        "12",
    ] {
        assert!(!reads(outfmt), "{outfmt}");
    }
    assert!(reads_by(true, false, &["6"]));
    assert!(!reads_by(false, false, &[]));
    assert!(reads_by(false, false, &["6", "0"]));
    // A PSSM query whose reports count its HSPs again from their rows (lower-case iupacaa,
    // the gap residue: M4a-1c LG probe `ts_low_iupac.f1`, `ts_std0.g4`): every tabular
    // report reads the rows; the Seq-aligns and the archive keep the search's counts.
    for outfmt in ["6", "7", "10", "6 std", "6 qseqid sseqid slen evalue"] {
        assert!(reads_by(false, true, &[outfmt]), "{outfmt}");
    }
    for outfmt in ["8", "9", "11", "12", "18"] {
        assert!(!reads_by(false, true, &[outfmt]), "{outfmt}");
    }
}

// Outfmt 5 and the XML2 and JSON documents (16 and 15) take the structured-XML path of
// `render`; no other format does.
#[test]
fn the_xml_family_is_5_and_13_to_16() {
    use crate::report::blast_xml2::Xml2Kind;
    for (outfmt, kind, structured) in [
        ("5", None, true),
        ("13", Some(Xml2Kind::Files13), true),
        ("14", Some(Xml2Kind::Files14), true),
        ("15", Some(Xml2Kind::Single15), true),
        ("16", Some(Xml2Kind::Single16), true),
        (" 16 std", Some(Xml2Kind::Single16), true),
        ("0", None, false),
        ("6", None, false),
        ("12", None, false),
    ] {
        assert_eq!(xml2_kind(outfmt), kind, "{outfmt}");
        assert_eq!(is_structured_xml(outfmt), structured, "{outfmt}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:288-301:
// Compare complete saved formatter bytes after the Stage D local search.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467:
// All three formats are printed from one result.
#[test]
fn initial_tabular_oracle_bytes() {
    let query_path = Path::new(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../docs/evidence/tlosan_stage_c/multi_hsp_20260924/query.faa"
    ));
    let subject_path = Path::new("docs/evidence/tlosan_stage_c/multi_hsp_20260924/subjects.fna");
    let full_subject_path = Path::new(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../docs/evidence/tlosan_stage_c/multi_hsp_20260924/subjects.fna"
    ));
    // The records of NCBI's reader, as TBLASTN reads the query and the subjects.
    let read = |path: &Path, prefix: &str, protein: bool| {
        use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
        let config = match prefix {
            "Query_" => ReaderConfig::query("TBLASTN", protein, false),
            _ => ReaderConfig::subject("TBLASTN", protein, false),
        };
        let file = std::fs::File::open(path).unwrap();
        read_all(&mut FastaInputSource::from_file(file, config), &mut |_| {
            Ok(())
        })
        .unwrap()
    };
    let queries = read(query_path, "Query_", true);
    let subjects = read(full_subject_path, "Subject_", false);
    let query_seqs: Vec<&[u8]> = queries.iter().map(|record| record.seq()).collect();
    let subject_seqs: Vec<&[u8]> = subjects.iter().map(|record| record.seq()).collect();
    let seg = SegParams::default();
    for mode in [0, 2] {
        let (mut results, parameters, ungapped_karlin, query_validity) = run_local_for_report(
            &query_seqs,
            &subject_seqs,
            LocalStageDProfile {
                max_intron_length: 0,
                seg: Some(&seg),
                soft_masking: false,
                mask_lowercase: false,
                genetic_code: 1,
                expect_value: 10.0,
                max_target_seqs: 500,
                query_records: &[],
                query_repeats: (None, 0),
                subject_set: Default::default(),
                engine_positives: false,
                culling_limit: 0,
                best_hit: None,
                subject_besthit: false,
                pssm: None,
                fetch_excluded: None,
                query_cov_hsp_perc: 0.0,
            },
            if mode == 2 {
                BlastCompoAdjustMode::CompositionMatrixAdjust
            } else {
                BlastCompoAdjustMode::NoCompositionBasedStats
            },
            true,
            LocalStageDScoring::default(),
        )
        .unwrap();
        const FORMATS: [&str; 3] = ["0", "6", "7"];
        let mut outputs_bytes = vec![Vec::new(); FORMATS.len()];
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: FORMATS
                .iter()
                .zip(outputs_bytes.iter_mut())
                .map(|(outfmt, bytes)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(bytes),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        // The outfmt 0 prolog comes before the search, as in `search` (line RG item T4b-f).
        super::super::tblastn_app::write_first_batch_prologs(
            &mut outputs,
            Some(subject_path),
            subjects.len(),
            crate::algorithm::tblastn::x_subject_store::SubjectLetters::Records(&subject_seqs),
            None,
            false,
            "TBLASTN",
            None,
            true,
        )
        .unwrap();
        render(
            &mut outputs,
            &queries,
            &subjects,
            crate::algorithm::tblastn::x_subject_store::SubjectLetters::Records(&subject_seqs),
            &ShownSubjects::Fasta {
                path: subject_path,
                parsed: &[],
                seen: Default::default(),
                listing: crate::report::db_subject::ArchiveListing::own(),
            },
            SubjectSetNumbers::default(),
            &mut results,
            &parameters,
            &ungapped_karlin,
            &query_validity,
            &vec![false; queries.len()],
            LocalStageDScoring::default(),
            "BLOSUM62",
            Default::default(),
            Default::default(),
            1,
            Some(&seg),
            Some((12, 2.2, 2.5)),
            false,
            &[],
            &[],
            &ReportRanges {
                queries: &Default::default(),
                subjects: &Default::default(),
                epilog: true,
                query_scopes: None,
            },
            super::super::blast_xml::XmlValues {
                expect: 10.0,
                soft_masking: false,
                gapped: true,
                cbs: 2,
                db_gencode: 1,
                identity_warned: 0,
                filtered_empty: false,
                pssm: false,
                messages: None,
            },
            Default::default(),
            None,
            None,
            &Default::default(),
            None,
            false,
            &[],
        )
        .unwrap();
        drop(outputs);
        for (fmt, actual) in FORMATS.iter().zip(&outputs_bytes) {
            let expected = std::fs::read(format!(
                "{}/../docs/evidence/tlosan_stage_e/initial_20260925/multi_hsp.mode{mode}.outfmt{fmt}",
                env!("CARGO_MANIFEST_DIR"),
            ))
            .unwrap();
            // The frozen files are NCBI's bytes; LOSAT writes them in its own words.
            let expected = crate::wording::losat_output_bytes(&expected).into_owned();
            if *actual != expected {
                // No NCBI counterpart: test plumbing; the platform's temporary directory
                // replaces the Unix-only "/tmp" that made a mismatch fail on Windows with
                // "path not found" instead of reporting the byte difference.
                let path = crate::utils::test_dir::temp_dir()
                    .join(format!("tblastn_stagee_mode{mode}_fmt{fmt}.actual"))
                    .display()
                    .to_string();
                std::fs::write(&path, actual).unwrap();
                let offset = actual
                    .iter()
                    .zip(&expected)
                    .position(|(a, b)| a != b)
                    .unwrap_or(actual.len().min(expected.len()));
                panic!("mode={mode} outfmt={fmt} first byte difference at {offset}, actual saved to {path}");
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1087-1105 (quoted at
// `subject_endpoints`): in a subject of 2^31 letters or more (line RG-D2 item ls, Owner
// Q-LS-OUT=A, 2026-11-30) a translated HSP's nucleotide coordinates are their values on either
// frame, at 2^31, 2^32-1, 2^32 and 2^33+5, as below 2^31; a subject interval's start moves them
// as a value (`record_coordinates`).
#[cfg(target_pointer_width = "64")]
#[test]
fn subject_endpoints_past_int4_are_their_values() {
    let hsp = |frame: i8, s_start: i32| super::super::search_gapped::GappedHsp {
        frame,
        score: 30,
        q_start: 0,
        q_end: 10,
        q_gapped_start: 0,
        s_start,
        s_end: s_start + 10,
        s_gapped_start: s_start,
    };
    // Below 2^31, NCBI's int sums.
    assert_eq!(subject_endpoints(&hsp(1, 10), 100), (31, 60));
    assert_eq!(subject_endpoints(&hsp(-1, 10), 100), (70, 41));
    // Plus frames whose first codon starts at 2^31, 2^32-1 and 2^32.
    assert_eq!(
        subject_endpoints(&hsp(2, 715_827_882), 1 << 33),
        (2_147_483_648, 2_147_483_677)
    );
    assert_eq!(
        subject_endpoints(&hsp(3, 1_431_655_764), 1 << 33),
        (4_294_967_295, 4_294_967_324)
    );
    assert_eq!(
        subject_endpoints(&hsp(1, 1_431_655_765), 1 << 33),
        (4_294_967_296, 4_294_967_325)
    );
    // Frame -1 of a subject of 2^33+8 letters: its first codon ends at 2^33+5.
    assert_eq!(
        subject_endpoints(&hsp(-1, 1), (1 << 33) + 8),
        (8_589_934_597, 8_589_934_568)
    );
    // A subject interval starting at 2^32 moves the subject's coordinates, not the query's.
    let queries = crate::blastinput::seq_range::Placements::default();
    let subjects = crate::blastinput::seq_range::Placements(vec![
        crate::blastinput::seq_range::RecordPlacement {
            offset: 1 << 32,
            length: (1 << 32) + 100,
        },
    ]);
    let ranges = ReportRanges {
        queries: &queries,
        subjects: &subjects,
        epilog: false,
        query_scopes: None,
    };
    assert_eq!(
        record_coordinates(&ranges, 0, 0, (1, 10, 31, 60)).unwrap(),
        (1, 10, 4_294_967_327, 4_294_967_356)
    );
    assert_eq!(
        record_coordinates(&ranges, 0, 0, (1, 10, 70, 41)).unwrap(),
        (1, 10, 4_294_967_366, 4_294_967_337)
    );
}

/// `found_query_rows`: the subject's row of a TBLASTN HSP whose subject NCBI's scope finds as a
/// query (line RG item X7-3) translates that query's letters in the columns of the record
/// coordinates, on either strand and across gaps; a slice clipped at the found record's end that is
/// not whole codons gives no rows (the HSP that outfmt 0 skips).
#[test]
fn found_query_rows_translate_found_letters() {
    use crate::common::GapEditOp::{Del, Ins, Sub};
    use crate::report::query_bioseq::QueryRecordRef;
    use crate::report::shown_bioseq::FoundBioseq;
    let display = crate::algorithm::tblastx::report::DisplayCode::new(
        &GeneticCode::try_from_id(1).expect("the standard code"),
    );
    let found_of = |letters: &'static [u8]| {
        FoundBioseq::of_generated(
            QueryRecordRef {
                believed: None,
                local_id: "Query_1",
                title: b"q",
                length: letters.len(),
                letters,
                source: None,
            },
            true,
        )
        .expect("LOSAT makes the titles of a record without a title source")
    };
    let rows = |found: &FoundBioseq, query: &[u8], record, plus, ops: &[GapEditOp]| {
        let (rows, frame, length) =
            found_query_rows(found, (query, 0), record, plus, ops, display).unwrap();
        (
            rows.map(|rows| {
                let [q, s] = rows.letters;
                (String::from_utf8(q).unwrap(), String::from_utf8(s).unwrap())
            }),
            frame,
            length,
        )
    };
    let some = |q: &str, s: &str| Some((q.to_owned(), s.to_owned()));
    // The display reads the found protein record's letters as nucleotides; these read as codons:
    // ATG AAA TTT GGG, M K F G on the plus strand. Its minus strand is read reversed and not
    // complemented, as NCBI reads a protein Bioseq's minus strand (the rows of NCBI's report for
    // db.x73.tbn.v_m480.f0): GGG TTT AAA GTA, G F K V. The record's Bioseq holds its letters in
    // upper case where the reader kept a mask.
    let found = found_of(b"ATGaaaTTTGGG");
    assert_eq!(
        rows(&found, b"MKFG", (1, 4, 1, 12), true, &[Sub(4)]),
        (some("MKFG", "MKFG"), 1, 12)
    );
    assert_eq!(
        rows(&found, b"MKFG", (2, 4, 4, 12), true, &[Sub(3)]),
        (some("KFG", "KFG"), 1, 12)
    );
    assert_eq!(
        rows(&found, b"GFKV", (1, 4, 12, 1), false, &[Sub(4)]),
        (some("GFKV", "GFKV"), -1, 12)
    );
    // A gap in the query (`Del`) and one in the subject (`Ins`).
    assert_eq!(
        rows(
            &found,
            b"MKG",
            (1, 3, 1, 12),
            true,
            &[Sub(2), Del(1), Sub(1)]
        ),
        (some("MK-G", "MKFG"), 1, 12)
    );
    assert_eq!(
        rows(
            &found,
            b"MWKF",
            (1, 4, 1, 9),
            true,
            &[Sub(1), Ins(1), Sub(2)]
        ),
        (some("MWKF", "M-KF"), 1, 12)
    );
    // The searched subject runs one letter past the found record's 11: 11 letters are not whole
    // codons, which NCBI's translation throws on.
    let short = found_of(b"ATGAAATTTGG");
    assert_eq!(
        rows(&short, b"MKFG", (1, 4, 1, 12), true, &[Sub(4)]),
        (None, 1, 11)
    );
    // A subject range wholly past the found record's end reads none of its letters (no partial
    // codon) and shows a gap in each column, as NCBI's report of db.tbn.inpssm.q1b.gint.pd does
    // (Sbjct 38-127 of a found record of 30 letters, Identities 0/30).
    assert_eq!(
        rows(&found, b"MKFG", (1, 4, 13, 24), true, &[Sub(4)]),
        (some("MKFG", "----"), 1, 12)
    );
}
