use super::*;
use crate::report::x_pairwise_par::{AlignmentDisplay, HeadingStarts, SortReread};

// No NCBI counterpart: the size of LOSAT's record of an outfmt 0 HSP, one per reported HSP
// until the report is written: 352 bytes on 64-bit targets. The masks of the rows are not kept
// per HSP (line RG T4a1; the rows hold them in lower case, `query_anchored::output_seq`): a boxed
// list per masked HSP raised max RSS by up to 2 % (3,000 BLASTX HSPs). Nor is the subject's title,
// which the reports read by subject index. On 32-bit targets (wasm32) nothing is pinned.
#[cfg(target_pointer_width = "64")]
#[test]
fn pairwise_hit_is_at_most_352_bytes() {
    let size = std::mem::size_of::<PairwiseHit>();
    assert!(size <= 352, "{size}");
}

// No NCBI counterpart: a list of `Option<PairwiseHit>` (BLASTN's `pairwise_hits`) or of
// `Result<PairwiseHit>` (BLASTP's `build_pairwise_hits`) is collected into the hit list in its own
// buffer, so the list is not held twice. This pins what those two rely on, the sizes and the
// standard library's collect; it does not call them.
#[test]
fn a_list_of_made_rows_becomes_the_hit_list_in_place() {
    let hit = || PairwiseHit::from(Hit::blank());
    let places: Vec<Option<PairwiseHit>> = (0..50).map(|_| Some(hit())).collect();
    let buffer = places.as_ptr() as usize;
    let hits: anyhow::Result<Vec<PairwiseHit>> = places
        .into_iter()
        .map(|hit| anyhow::Context::context(hit, "a place without its hit"))
        .collect();
    let hits = hits.unwrap();
    assert_eq!((hits.len(), hits.as_ptr() as usize), (50, buffer));
    let rows: Vec<anyhow::Result<PairwiseHit>> = (0..50).map(|_| Ok(hit())).collect();
    let buffer = rows.as_ptr() as usize;
    let hits: Vec<PairwiseHit> = rows.into_iter().collect::<anyhow::Result<_>>().unwrap();
    assert_eq!((hits.len(), hits.as_ptr() as usize), (50, buffer));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:533-538
// (cited at `write_blastp_database_header_spacing`)
// The `Database:` lines of a FASTA subject set print NCBI's `Int8` counts whole: a set of
// 2^32 letters or more (two records of 3,000,000,000 letters, each below 2^32 as on wasm32) is
// not cut to a 32-bit `usize`.
#[test]
fn subject_set_database_lines_print_totals_of_2_to_the_32_letters_or_more() {
    let mut prolog = Vec::new();
    write_blastp_pairwise_prolog(
        &mut prolog,
        "2.17.0+",
        "BLASTP",
        b"s",
        2,
        6_000_000_000,
        None,
        None,
    )
    .unwrap();
    let prolog = String::from_utf8(prolog).unwrap();
    assert!(
        prolog.contains("Database: s.\n           2 sequences; 6,000,000,000 total letters\n"),
        "{prolog}"
    );
    let mut epilog = Vec::new();
    write_final_database_report(&mut epilog, b"s", 2, 6_000_000_000).unwrap();
    let epilog = String::from_utf8(epilog).unwrap();
    assert!(
        epilog.contains("  Number of letters in database: 6,000,000,000\n  Number of sequences in database:  2\n"),
        "{epilog}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:395 (cited at
// `write_prolog`): the prolog's two `NcbiEndl`, each a newline and a flush.
// Every program's prolog makes NCBI's flush after each of these two newlines
// (`ReportWrite::ncbi_flush`, line RG item T6a; line RG T4a1's review note N3 had kept each
// program's flushes of dev): blastp's driver (blastp, psiblast, rpsblast), megablast and the
// other blastn tasks, blastx, rpstblastn, tblastn (also with `-in_pssm`) and tblastx, the plain
// prolog and the `-html` one.
#[test]
fn every_prolog_flushes_after_its_two_newlines() {
    /// Keeps what is written and the number of bytes written at each flush of NCBI's, and at
    /// each of LOSAT's (`std::io::Write::flush`).
    #[derive(Default)]
    struct Flushes(Vec<u8>, Vec<usize>, Vec<usize>);
    impl Write for Flushes {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0.extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            self.2.push(self.0.len());
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for Flushes {
        fn ncbi_flush(&mut self) -> io::Result<()> {
            self.1.push(self.0.len());
            Ok(())
        }
    }
    type Html<'h> = Option<(&'h crate::report::html_ids::HtmlLinks, &'h mut dyn Write)>;
    type Prolog<'a> = Box<dyn for<'h> Fn(&mut Flushes, Html<'h>) -> io::Result<()> + 'a>;
    let version = "2.17.0+";
    let report = BlastpPairwiseReport {
        version: version.into(),
        database_name: "d".into(),
        database_num_sequences: 1,
        database_total_letters: 10,
        matrix_name: Some("BLOSUM62".into()),
        gap_open: 11,
        gap_extend: 1,
        word_threshold: 12.0,
        window_size: 40,
        gapped_karlin: Default::default(),
        gumbel: None,
        gapped: true,
        show_linked_set_size: false,
        num_descriptions: 500,
        num_alignments: 250,
        ancillary: None,
    };
    let blastp = |program: &'static str| -> Prolog<'_> {
        Box::new(move |out: &mut Flushes, html: Html<'_>| {
            write_blastp_pairwise_prolog(out, version, program, b"d", 1, 10, None, html)
        })
    };
    let blastn = |megablast: bool| -> Prolog<'_> {
        Box::new(move |out: &mut Flushes, html: Html<'_>| {
            let intro = BlastnIntro {
                megablast,
                indexed_megablast: false,
                matrix_only: false,
            };
            write_blastn_pairwise_prolog(out, version, intro, b"d", 1, 10, None, html)
        })
    };
    let tblastn = |program: &'static str| -> Prolog<'_> {
        Box::new(move |out: &mut Flushes, html: Html<'_>| {
            write_tblastn_pairwise_prolog(out, program, version, b"d", 1, 10, None, html)
        })
    };
    let blastx = |program: &'static str| -> Prolog<'_> {
        let report = &report;
        Box::new(move |out: &mut Flushes, html: Html<'_>| {
            write_blastx_prolog(out, program, report, None, html)
        })
    };
    let prologs: [(&str, Prolog<'_>); 10] = [
        ("blastp", blastp("blastp")),
        ("psiblast", blastp("psiblast")),
        ("rpsblast", blastp("rpsblast")),
        ("megablast", blastn(true)),
        ("blastn", blastn(false)),
        (
            "tblastx",
            Box::new(|out: &mut Flushes, html: Html<'_>| {
                write_tblastx_pairwise_prolog(out, version, b"d", 1, 10, None, html)
            }),
        ),
        ("tblastn", tblastn("TBLASTN")),
        ("psitblastn", tblastn("PSITBLASTN")),
        ("blastx", blastx("BLASTX")),
        ("rpstblastn", blastx("RPSTBLASTN")),
    ];
    let links = html_links_with(None);
    for (program, prolog) in &prologs {
        let mut out = Flushes::default();
        prolog(&mut out, None).unwrap();
        // The version line, then the two newlines, each flushed.
        let line = out.0.iter().position(|&byte| byte == b'\n').unwrap() + 1;
        assert_eq!(&out.0[line..line + 2], b"\n\n", "{program}");
        assert_eq!(out.1, vec![line + 1, line + 2], "{program}");
        // `-html`: the bold version line after the HTML head, then the two newlines, each flushed
        // (no `./.ncbirc`: the references post nothing and flush nowhere).
        let mut out = Flushes::default();
        let mut diagnostics = Vec::new();
        prolog(&mut out, Some((&links, &mut diagnostics))).unwrap();
        let line = HTML_PREFIX.len()
            + out.0[HTML_PREFIX.len()..]
                .iter()
                .position(|&byte| byte == b'\n')
                .unwrap()
            + 1;
        assert!(out.0[..line].ends_with(b"</b>\n"), "{program}");
        assert_eq!(&out.0[line..line + 2], b"\n\n", "{program}");
        assert_eq!(out.1, [line + 1, line + 2], "{program}");
        assert!(out.2.is_empty(), "{program}");
        assert!(diagnostics.is_empty());
    }
    // A reference that posts hands the report written so far to its stream first (LOSAT's flush,
    // `query_warnings::write_html_post`), where NCBI's `cerr`, tied to `cout`, flushes it
    // (`ostream::cerr_post`), so the posts follow the bytes before them; NCBI's own flushes are
    // the `NcbiEndl` pair alone.
    let posting = html_links_with(Some(b"[BLASTFMTUTIL]\nPROTOCOL=https:\nPROTOCOL=https:\n"));
    let mut out = Flushes::default();
    let mut diagnostics = Vec::new();
    (prologs[0].1)(&mut out, Some((&posting, &mut diagnostics))).unwrap();
    assert_eq!(
        String::from_utf8(diagnostics).unwrap(),
        "Warning: (110.8) [blastp] Found multiple [BLASTFMTUTIL] PROTOCOL settings; using the one from line 3\n"
            .repeat(2)
    );
    assert_eq!(out.1.len(), 2);
    assert_eq!(out.2.len(), 2);
}

/// `write_flatfile_wrapped_with` finds the break of a line without newlines or backspaces from the window's
/// end; it equals the scan of every column (the form it takes for a text that may hold a
/// backspace) on texts of every scored class, at every width.
#[test]
fn the_break_found_from_the_end_is_the_scans() {
    let alphabet = b"ab ,-\n\t\x0bxyz  \x08";
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..20_000 {
        let len = (next() % 160) as usize;
        let backspace = next() % 4 == 0;
        let text: Vec<u8> = (0..len)
            .map(|_| alphabet[(next() % alphabet.len() as u64) as usize])
            .map(|c| if c == 8 && !backspace { b'q' } else { c })
            .collect();
        let width = 1 + (next() % 70) as usize;
        let mut found = Vec::new();
        write_flatfile_wrapped(&mut found, &text, width).unwrap();
        let mut scanned = Vec::new();
        let every_column = TextFacts {
            newlines: true,
            backspaces: true,
        };
        write_flatfile_wrapped_with(&mut scanned, &text, width, every_column).unwrap();
        assert_eq!(
            found,
            scanned,
            "{:?} at width {width}",
            String::from_utf8_lossy(&text)
        );
    }
}

/// The plain description label is the id text and the title as one string, cut to 68 columns
/// or padded to them, wherever the parts split it (line RG, item T4a0).
#[test]
fn a_description_label_in_parts_writes_the_joined_line() {
    let cut = |id: &[u8], title: &[u8]| {
        let mut out = Vec::new();
        DescriptionLabel {
            id: id.to_vec(),
            title: title.to_vec(),
            caught: false,
        }
        .write_cut(&mut out)
        .unwrap();
        String::from_utf8(out).unwrap()
    };
    let joined = |label: &[u8]| cut(b"", label);
    assert_eq!(cut(b"P1 ", b"title"), format!("P1 title{}", " ".repeat(60)));
    assert_eq!(joined(b"P1 title"), cut(b"P1 ", b"title"));
    let long = [b'x'; 70];
    for split in [0, 3, 64, 65, 66, 70] {
        let line = cut(&long[..split], &long[split..]);
        assert_eq!(line, format!("{}...", "x".repeat(65)), "split {split}");
    }
    let exact = [b'y'; 68];
    assert_eq!(cut(&exact[..10], &exact[10..]), "y".repeat(68));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2266-2268 (cited at
// `write_matrix_line`)
// The matrix line of a named matrix; without one (RPS-BLAST before a query batch's set-up) the
// line stops after `Matrix: ` with the stream's failure, which a program reports as NCBI's
// "BLAST failed to write output" (NCBI BLAST+ 2.17.0: rpsblast and rpstblastn, an empty pipe,
// outfmt 0: stdout ends in `Matrix: `, exit status 6; rows `db.rps.stdin.empty.0`,
// `db.rpstbn.stdin.empty.*`).
#[test]
fn a_null_matrix_name_stops_the_epilog_after_its_label() {
    let mut named = Vec::new();
    write_matrix_line(&mut named, Some(b"BLOSUM62")).unwrap();
    assert_eq!(named, b"Matrix: BLOSUM62\n");
    let mut unnamed = Vec::new();
    let error = write_matrix_line(&mut unnamed, None).unwrap_err();
    assert_eq!(unnamed, b"Matrix: ");
    assert!(crate::report::ostream::is_report_write_failure(&error));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2270-2280 (cited at
// `write_gap_penalties`)
// The `Gap Penalties` line of the epilog of formats 0-4: the existence cost as an `int`, the
// extension as the stream writes a double, which takes its exponent form from 1000000 on. NCBI
// BLAST+ 2.17.0 (blastn -db tests/db_search/taxfilter/tfn, -task blastn, dc-megablast and
// megablast -no_greedy, the same gap open and extension costs): 999999 writes `Extension:
// 999999`, 1000000 `Extension: 1e+06`, 1234567 `Extension: 1.23457e+06`, 2147483647
// `Extension: 2.14748e+09`, each with the existence cost whole (rows `db.gpx.*` for 1000000,
// 1234567 and 2147483647, a probe for 999999). BLASTN's, BLASTP's and BLASTX's epilogs write the
// line alike (the protein programs take only the costs of their matrix's table, all below
// 1000000), and BLASTN's half number of a zero extension cost is written as `2.5`.
#[test]
fn the_gap_extension_is_written_as_the_stream_writes_a_double() {
    let blastn_report = |gap_open: i32, gap_extend: i32| BlastnPairwiseReport {
        intro: BlastnIntro {
            megablast: false,
            indexed_megablast: false,
            matrix_only: false,
        },
        database_name: b"tfn".to_vec(),
        database_num_sequences: 16,
        database_total_letters: 10_937,
        database: None,
        reward: 1,
        penalty: -2,
        gap_open,
        gap_extend,
        zero_gap_extension_formula: true,
        window_size: 0,
        gapped: true,
        num_descriptions: 500,
        num_alignments: 250,
        unsearched: Vec::new(),
        epilog: true,
        parsed_subjects: Vec::new(),
        subject_sources: Vec::new(),
        subject_oids: None,
        ancillary: None,
    };
    let protein_report = |gap_open: i32, gap_extend: i32| BlastpPairwiseReport {
        version: "2.17.0+".into(),
        database_name: b"d".to_vec(),
        database_num_sequences: 1,
        database_total_letters: 10,
        matrix_name: Some("BLOSUM62".into()),
        gap_open,
        gap_extend,
        word_threshold: 11.0,
        window_size: 40,
        gapped_karlin: Default::default(),
        gumbel: None,
        gapped: true,
        show_linked_set_size: false,
        num_descriptions: 500,
        num_alignments: 250,
        ancillary: None,
    };
    let blastx_options = BlastxPairwiseOptions {
        word_threshold: 12.0,
        gapped: true,
        sum_stats: false,
        num_descriptions: 500,
        num_alignments: 250,
        subject_mapper: false,
    };
    let text = |bytes: Vec<u8>| String::from_utf8(bytes).unwrap();
    for (gap_open, gap_extend, line) in [
        (11, 1, "Gap Penalties: Existence: 11, Extension: 1\n"),
        (
            999_999,
            999_999,
            "Gap Penalties: Existence: 999999, Extension: 999999\n",
        ),
        (
            1_000_000,
            1_000_000,
            "Gap Penalties: Existence: 1000000, Extension: 1e+06\n",
        ),
        (
            5,
            1_000_000,
            "Gap Penalties: Existence: 5, Extension: 1e+06\n",
        ),
        (
            1_234_567,
            1_234_567,
            "Gap Penalties: Existence: 1234567, Extension: 1.23457e+06\n",
        ),
        (
            i32::MAX,
            i32::MAX,
            "Gap Penalties: Existence: 2147483647, Extension: 2.14748e+09\n",
        ),
    ] {
        let mut line_only = Vec::new();
        write_gap_penalties(&mut line_only, gap_open, 2 * i64::from(gap_extend)).unwrap();
        assert_eq!(text(line_only), line);

        let mut blastn = Vec::new();
        write_blastn_final_footer(&mut blastn, &blastn_report(gap_open, gap_extend), false)
            .unwrap();
        assert!(
            text(blastn).ends_with(&format!("\nMatrix: blastn matrix 1 -2\n{line}")),
            "blastn {gap_extend}"
        );

        let report = protein_report(gap_open, gap_extend);
        let mut blastp = Vec::new();
        write_blastp_final_footer(&mut blastp, &report, None, false).unwrap();
        assert!(
            text(blastp).ends_with(&format!(
                "\nMatrix: BLOSUM62\n{line}Neighboring words threshold: 11\n\
                 Window for multiple hits: 40\n"
            )),
            "blastp {gap_extend}"
        );
        let mut blastx = Vec::new();
        write_blastx_epilog(&mut blastx, &report, &blastx_options, None, false).unwrap();
        assert!(
            text(blastx).ends_with(&format!(
                "\nMatrix: BLOSUM62\n{line}Neighboring words threshold: 12\n\
                 Window for multiple hits: 40\n"
            )),
            "blastx {gap_extend}"
        );
    }

    // BLASTN's zero extension cost: the reward less twice the penalty, halved (NCBI BLAST+
    // 2.17.0, -task megablast -gapopen 0 -gapextend 0: `Extension: 2.5`).
    let mut zero = Vec::new();
    write_blastn_final_footer(&mut zero, &blastn_report(0, 0), false).unwrap();
    assert!(text(zero).ends_with("\nGap Penalties: Existence: 0, Extension: 2.5\n"));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2270-2280 (cited at
// `write_gap_penalties`)
// The extension of the `Gap Penalties` line, a whole or half number, is written from its exact
// digits (`g_of_halves`) as the stream writes its double: below 1000000 a whole number is its
// digits, from 1000000 on the exponent form of 6 significant digits, rounded to the nearest and
// a tie to the even digit as glibc's `printf` rounds (the texts below are glibc 2.39's `%g`
// of the same doubles; 999999, 1000000, 1234567, 2147483647 and 2.5 are also
// NCBI BLAST+ 2.17.0's, `the_gap_extension_is_written_as_the_stream_writes_a_double`). A half
// number up to 2^52 is exact as a double, whose `cpp_default_double` is the same text: every
// half number up to 50000, the 2001 around each power of ten from 10^5 to 10^15 and pseudo-random
// ones of every magnitude up to 2^52, with their negatives.
#[test]
fn a_half_number_is_written_from_its_digits_as_the_stream_writes_its_double() {
    let text = |halves: i64| String::from_utf8(g_of_halves(halves).bytes().to_vec()).unwrap();
    for (halves, line) in [
        (0, "0"),
        (1, "0.5"),
        (2, "1"),
        (5, "2.5"),
        (-5, "-2.5"),
        (199_999, "99999.5"),
        (200_001, "100000"),
        (246_913, "123456"),
        (246_915, "123458"),
        (1_999_997, "999998"),
        (1_999_998, "999999"),
        (1_999_999, "1e+06"),
        (2_000_000, "1e+06"),
        (2_000_010, "1e+06"),
        (2_000_030, "1.00002e+06"),
        (2_469_130, "1.23456e+06"),
        (2_469_134, "1.23457e+06"),
        (2_469_150, "1.23458e+06"),
        (19_999_970, "9.99998e+06"),
        (19_999_990, "1e+07"),
        (4_294_967_294, "2.14748e+09"),
        (-4_294_967_296, "-2.14748e+09"),
        (i64::MAX, "4.61169e+18"),
        (i64::MIN, "-4.61169e+18"),
    ] {
        assert_eq!(text(halves), line, "{halves}");
    }

    let check = |halves: i64| {
        for halves in [halves, -halves] {
            assert_eq!(
                text(halves),
                cpp_default_double(halves as f64 / 2.0),
                "{halves}"
            );
        }
    };
    (0..=100_000).for_each(check);
    for power in 5..=15 {
        let halves = 2 * 10i64.pow(power);
        (halves - 1_000..=halves + 1_000).for_each(check);
    }
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..50_000 {
        let shift = 11 + next() % 53;
        check((next() >> shift) as i64);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:642-649 (`s_SetFlags`,
// cited at `report::query_anchored`) and c++/src/algo/blast/blastinput/blast_args.cpp:2980-2987
// (cited at `PairwiseView::report_sort`).
#[test]
fn the_views_of_formats_0_to_4_and_their_sorts() {
    use crate::blastinput::app::ReportFormat;
    let sort = crate::report::hit_sort::ReportSort {
        hits: Some(3),
        hsps: Some(1),
    };
    for number in 0..=4 {
        let view = PairwiseView::of(ReportFormat::from_number(number).unwrap()).unwrap();
        assert_eq!(view.outfmt(), number);
        let expected = match number {
            0 => sort,
            _ => crate::report::hit_sort::ReportSort {
                hits: Some(3),
                hsps: None,
            },
        };
        assert_eq!(view.report_sort(sort), expected);
    }
    assert_eq!(
        PairwiseView::of(ReportFormat::QueryAnchoredIdentities),
        Some(PairwiseView::QueryAnchored {
            identity: true,
            anchored: true
        })
    );
    assert_eq!(
        PairwiseView::of(ReportFormat::FlatQueryAnchoredNoIdentities),
        Some(PairwiseView::QueryAnchored {
            identity: false,
            anchored: false
        })
    );
    assert_eq!(PairwiseView::of(ReportFormat::Tabular), None);
}

fn long_titled_database() -> PairwiseDatabase {
    PairwiseDatabase::new(vec![DatabaseInfo {
        definition: [
            &b"a database title that is much longer than sixty-eight letters, with commas, "[..],
            b"hyphen-ated words and a-very-long-unbroken-token-",
            &[b'z'; 80],
            b" at its end",
        ]
        .concat(),
        date: b"Oct 13, 2026  1:18 PM".to_vec(),
        num_sequences: 17,
        total_letters: 2287,
        filt_algorithm_name: String::new(),
        filt_algorithm_options: String::new(),
    }])
}

// NCBI BLAST+ 2.17.0 `blastp -db longtitle -query hba.faa -num_threads 1` (campaign
// dbsearch-20261012, scripts/db3_compare.py case shapes.longtitle.0): the prolog's
// `Database:` lines. The title is wrapped at 68 without the period that the text of
// a FASTA subject set gets.
#[test]
fn database_header_is_the_stored_title_wrapped_and_the_real_counts() {
    let mut written = Vec::new();
    write_blast_database_header(&mut written, &long_titled_database()).unwrap();
    assert_eq!(
        String::from_utf8(written).unwrap(),
        "Database: a database title that is much longer than sixty-eight letters, with\n\
             commas, hyphen-ated words and\n\
             a-very-long-unbroken-token-\n\
             zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz\n\
             zzzzzzzzzzzz at its end\n           17 sequences; 2,287 total letters\n\n"
    );
    let mut written = Vec::new();
    write_blast_database_header(
        &mut written,
        &PairwiseDatabase::new(vec![DatabaseInfo {
            definition: b"Swiss-Prot".to_vec(),
            date: b"Oct 12, 2026  1:01 AM".to_vec(),
            num_sequences: 575_748,
            total_letters: 209_017_843,
            filt_algorithm_name: String::new(),
            filt_algorithm_options: String::new(),
        }]),
    )
    .unwrap();
    assert_eq!(
        String::from_utf8(written).unwrap(),
        "Database: Swiss-Prot\n           575,748 sequences; 209,017,843 total letters\n\n"
    );
}

// NCBI BLAST+ 2.17.0 `blastn -db db/b5\ db/a5 -db_soft_mask 11` (probe m04 of the M4a-2 survey):
// the prolog shows the first name's algorithm after all titles, the epilog each name's own;
// `, options:` only for an algorithm with options (probe m06c, `'windowmasker'`).
#[test]
fn masked_databases_show_their_algorithms() {
    let database = |definition: &[u8], name: &str, options: &str| DatabaseInfo {
        definition: definition.to_vec(),
        date: b"Nov 14, 2026  4:29 AM".to_vec(),
        num_sequences: 5,
        total_letters: 7360,
        filt_algorithm_name: name.to_string(),
        filt_algorithm_options: options.to_string(),
    };
    let shown = PairwiseDatabase::new(vec![
        database(b"dust40 only", "dust", "window=32; level=40; linker=1"),
        database(b"mask probe v5", "windowmasker", ""),
    ]);
    let mut written = Vec::new();
    write_blast_database_header(&mut written, &shown).unwrap();
    assert_eq!(
        String::from_utf8(written).unwrap(),
        "Database: dust40 only; mask probe v5\n\
             Masked using: 'dust', options: 'window=32; level=40; linker=1'\n\
             \x20          10 sequences; 14,720 total letters\n\n"
    );
    let mut written = Vec::new();
    write_final_database_block(&mut written, &shown).unwrap();
    assert_eq!(
        String::from_utf8(written).unwrap(),
        "  Database: dust40 only\n\
             \x20 Masked using: 'dust', options: 'window=32; level=40; linker=1'\n\
             \x20   Posted date:  Nov 14, 2026  4:29 AM\n\
             \x20 Number of letters in database: 7,360\n\
             \x20 Number of sequences in database:  5\n\n\
             \x20 Database: mask probe v5\n\
             \x20 Masked using: 'windowmasker'\n\
             \x20   Posted date:  Nov 14, 2026  4:29 AM\n\
             \x20 Number of letters in database: 7,360\n\
             \x20 Number of sequences in database:  5\n\n\n\n"
    );
}

// The same report's epilog: the posted date of the database after its title.
#[test]
fn database_footer_has_the_posted_date() {
    let mut written = Vec::new();
    write_final_database_block(&mut written, &long_titled_database()).unwrap();
    assert_eq!(
        String::from_utf8(written).unwrap(),
        "  Database: a database title that is much longer than sixty-eight letters, with\n\
             commas, hyphen-ated words and\n\
             a-very-long-unbroken-token-\n\
             zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz\n\
             zzzzzzzzzzzz at its end\n    Posted date:  Oct 13, 2026  1:18 PM\n  \
             Number of letters in database: 2,287\n  \
             Number of sequences in database:  17\n\n\n\n"
    );
}

// NCBI BLAST+ 2.17.0 `blastp` on a database whose date was patched (line SW15, item db-date-bytes):
// the bytes of the index file, though they are not UTF-8.
#[test]
fn the_posted_date_is_the_bytes_of_the_index_file() {
    let mut database = long_titled_database();
    let date = b"\xff\xc3c 29, 2019  4:51 P\xe9".as_slice();
    database.databases[0].date = date.to_vec();
    let mut written = Vec::new();
    write_final_database_block(&mut written, &database).unwrap();
    let line = [b"    Posted date:  ", date, b"\n"].concat();
    assert!(written.windows(line.len()).any(|bytes| bytes == line));
}

fn heading_of(title: &[u8]) -> String {
    let mut hit = PairwiseHit::from(Hit {
        identity: 100.0,
        length: 10,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        e_value: 1e-5,
        bit_score: 30.0,
        num_ident: 10,
        query_frame: 0,
        query_length: 10,
        q_idx: 0,
        s_idx: 0,
        raw_score: 60,
        sort_query_offset: 0,
        sort_query_end: 10,
        sort_subject_offset: 0,
        sort_subject_end: 10,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 10,
    });
    hit.subject_length = Some(142);
    let mut written = Vec::new();
    write_subject_alignments_part(
        &mut written,
        None,
        &|_| {
            SubjectHeading::Database(DatabaseHeading::Title(
                title,
                &crate::report::defline::UNNAMED_SOURCE,
            ))
        },
        true,
        (&[], None),
        AlignIds::NONE,
        (&[&hit], &[0]),
        0..1,
        None,
        (&mut AlignmentDisplay::new(), |a, b| a.0 == b.0),
        &mut crate::report::query_warnings::ReportHooks::new(
            &mut crate::report::query_warnings::no_places,
            false,
        ),
        |writer: &mut Vec<u8>, _, _| writer.write_all(b"<hsp>\n"),
    )
    .unwrap();
    String::from_utf8(written).unwrap()
}

// NCBI BLAST+ 2.17.0 `blastp -db titles -query hba.faa -num_threads 1` (case
// shapes.titles.0 of the same script): the heading of a database subject is `>` and
// the stored title with no space between them, wrapped after the first white space
// from every sixtieth letter; an empty title is the generated one.
#[test]
fn database_subject_heading_is_the_stored_title_after_the_mark() {
    assert_eq!(
        heading_of(b"s_plain plain copy"),
        ">s_plain plain copy\nLength=142\n\n<hsp>\n"
    );
    assert_eq!(
        heading_of(
            b"a title that is longer than sixty letters and has spaces so that the heading wraps at a space after the sixtieth"
        ),
        ">a title that is longer than sixty letters and has spaces so that \n\
             the heading wraps at a space after the sixtieth\nLength=142\n\n<hsp>\n"
    );
    assert_eq!(
        heading_of(b"a title of exactly sixty letters long 123456789 123456789 1234"),
        ">a title of exactly sixty letters long 123456789 123456789 1234\nLength=142\n\n<hsp>\n"
    );
    let unbroken = b"a_title_without_any_space_that_is_longer_than_sixty_letters_so_that_the_heading_cannot_wrap_at_a_space_anywhere";
    assert_eq!(
        heading_of(unbroken),
        format!(
            ">{}\nLength=142\n\n<hsp>\n",
            String::from_utf8_lossy(unbroken)
        )
    );
    let seventy = [
        &[b'x'; 70][..],
        b" then words after seventy letters without a space before them at all in the title",
    ]
    .concat();
    assert_eq!(
        heading_of(&seventy),
        format!(
            ">{} \nthen words after seventy letters without a space before \n\
                 them at all in the title\nLength=142\n\n<hsp>\n",
            "x".repeat(70)
        )
    );
    // The prefixes that the generated title loses stay in the stored one.
    assert_eq!(
        heading_of(b"TPA: a third party annotation prefix"),
        ">TPA: a third party annotation prefix\nLength=142\n\n<hsp>\n"
    );
    // case shapes.punct00.0: an empty stored title.
    assert_eq!(
        heading_of(b""),
        ">unnamed protein product\nLength=142\n\n<hsp>\n"
    );
}

#[test]
fn k_bits_follows_ctoolkit_compatible() {
    assert_eq!(ncbi_k_bits_for(true), "(bits)");
    assert_eq!(ncbi_k_bits_for(false), "(Bits)");
    assert_eq!(ncbi_k_bits_for(true).len(), ncbi_k_bits_for(false).len());
}

#[test]
fn ka_value_matches_c_percent_hash_8_3g() {
    // Expected strings from C's `sprintf` `"%#8.3g "` formatting semantics
    // (Python's '%#.3g' % value gives the same strings).
    let cases: [(f64, &str); 32] = [
        (0.0, "0.00"),
        (-1.0, "-1.00"),
        (0.625, "0.625"),
        (0.41, "0.410"),
        (0.78, "0.780"),
        (1.37, "1.37"),
        (1.28, "1.28"),
        (0.46, "0.460"),
        (0.85, "0.850"),
        (0.99996, "1.00"),
        (9.9996, "10.0"),
        (999.5, "1.00e+03"),
        (1.23e-05, "1.23e-05"),
        (0.0001, "0.000100"),
        (9.999e-05, "0.000100"),
        (9.9994e-05, "0.000100"),
        (1000.0, "1.00e+03"),
        (99.95, "100."),
        (99.94, "99.9"),
        (0.125, "0.125"),
        (0.375, "0.375"),
        (12.5, "12.5"),
        (125.0, "125."),
        (1.5, "1.50"),
        (2.25e-07, "2.25e-07"),
        (123456.0, "1.23e+05"),
        (-0.00042, "-0.000420"),
        (5e-324, "4.94e-324"),
        (f64::MAX, "1.80e+308"),
        (0.0009995, "0.000999"),
        (0.00099949, "0.000999"),
        (-999.49, "-999."),
    ];
    for (value, expected) in cases {
        assert_eq!(format_ncbi_ka_value(value), expected, "value {value:e}");
        let mut field = Vec::new();
        write_ncbi_ka_field(&mut field, value).unwrap();
        assert_eq!(String::from_utf8(field).unwrap(), format!("{expected:>8} "));
    }
    assert_eq!(format_ncbi_ka_value(f64::NAN), "nan");
    assert_eq!(format_ncbi_ka_value(f64::INFINITY), "inf");
    assert_eq!(format_ncbi_ka_value(f64::NEG_INFINITY), "-inf");
}

fn make_hit() -> Hit {
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:153-166
    Hit {
        identity: 95.0,
        length: 100,
        mismatch: 5,
        gapopen: 0,
        q_start: 1,
        q_end: 100,
        s_start: 1,
        s_end: 100,
        e_value: 1e-50,
        bit_score: 185.5,
        num_ident: 95,
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1122-1132
        query_frame: 1,
        query_length: 0,
        q_idx: 0,
        s_idx: 0,
        raw_score: 200,
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:125-143
        // BlastHSP stores query/subject BlastSeg offsets used by HSP comparators.
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 95,
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:5088-5340
// Break-priority tiers (`EScore`): `eForced`, `ePunct`, `eComma`, `eSpace`, `eNewline`.
#[test]
fn flatfile_wrapping_preserves_ncbi_break_boundaries() {
    for (input, width, expected) in [
        ("abcd", 4, "abcd\n"),
        ("abc-def", 4, "abc-\ndef\n"),
        ("a b c", 4, "a b\nc\n"),
        ("abcd ef", 4, "abcd\nef\n"),
        ("a\n\nb", 4, "a\n\nb\n"),
        ("abc\u{8}d", 4, "abd\n"),
        ("ab\u{8}cd\nz", 68, "ab\u{8}cd\nz\n"),
        ("abc,def", 4, "abc,\ndef\n"),
    ] {
        let mut output = Vec::new();
        write_flatfile_wrapped(&mut output, input.as_bytes(), width).unwrap();
        assert_eq!(output, expected.as_bytes(), "{input:?}");
    }
}

#[test]
fn test_write_subject_header() {
    let mut output = Vec::new();
    write_subject_header(&mut output, b"seq1", Some(&b"Test sequence"[..]), Some(500)).unwrap();
    let output_str = String::from_utf8(output).unwrap();

    assert!(output_str.contains("> seq1 Test sequence"));
    assert!(output_str.contains("Length=500"));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1598-1626 (cited at
// `write_sequence_row`): each row of `m_LineLen` columns; rpsblast's `-line_length` (1 or
// more) sets the width. A width of 1 prints one column per row with its own coordinates,
// the coordinates' column as wide as the HSP's widest coordinate.
#[test]
fn alignment_rows_of_one_column_step_one_letter() {
    let hit = Hit {
        length: 5,
        q_start: 8,
        q_end: 12,
        s_start: 98,
        s_end: 102,
        ..make_hit()
    };
    let row_of = |line_length: usize| {
        let config = PairwiseConfig {
            line_length,
            program: "rpsblast".to_string(),
            show_frame: false,
            ..PairwiseConfig::default()
        };
        let mut output = Vec::new();
        write_alignment_with_sequences(
            &mut output,
            &hit,
            "ACDeF",
            "ACDEW",
            Default::default(),
            None,
            &[],
            &config,
            &PlainRows,
        )
        .unwrap();
        String::from_utf8(output).unwrap()
    };
    let one = row_of(1);
    let queries: Vec<&str> = one.lines().filter(|l| l.starts_with("Query")).collect();
    assert_eq!(
        queries,
        [
            "Query  8    A  8",
            "Query  9    C  9",
            "Query  10   D  10",
            "Query  11   e  11",
            "Query  12   F  12"
        ]
    );
    let subjects: Vec<&str> = one.lines().filter(|l| l.starts_with("Sbjct")).collect();
    assert_eq!(subjects[0], "Sbjct  98   A  98");
    assert_eq!(subjects[4], "Sbjct  102  W  102");
    // The middle line reads the letters without case (the lower-case mask is a display).
    assert_eq!(one.lines().nth(13).unwrap(), "            E");
    // Widths at and above the HSP's length give the one row of the default.
    assert_eq!(row_of(5), row_of(60));
    assert_eq!(row_of(1000), row_of(60));
    // A first row of one residue at 1 shows no coordinates (`j == 0 && start == 1 && end ==
    // 1`), as NCBI's `-line_length 1` rows of a query that aligns from its first letter.
    let hit = Hit {
        length: 2,
        q_start: 1,
        q_end: 2,
        s_start: 1,
        s_end: 2,
        ..make_hit()
    };
    let config = PairwiseConfig {
        line_length: 1,
        program: "rpsblast".to_string(),
        show_frame: false,
        ..PairwiseConfig::default()
    };
    let mut output = Vec::new();
    write_alignment_with_sequences(
        &mut output,
        &hit,
        "MQ",
        "MQ",
        Default::default(),
        None,
        &[],
        &config,
        &PlainRows,
    )
    .unwrap();
    assert_eq!(
        String::from_utf8(output).unwrap(),
        "Query     M  \n          M\nSbjct     M  \n\nQuery  2  Q  2\n          Q\nSbjct  2  Q  2\n\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1598-1626 (cited at
// `write_sequence_row`): the rule `j == 0 && start == 1 && end == 1` hides the coordinates of
// a first row of one residue at 1 in BLASTX's subject and TBLASTN's query, the rows of letters
// (NCBI 2.17.0 `-line_length 1`: "Sbjct       M  ", "Query        M  "); a translated row's
// first residue spans the nucleotides 1 to 3, so it keeps them, in TBLASTX's rows too
// ("Query  1    F  3").
#[test]
fn translated_alignment_rows_of_one_column_hide_only_a_letter_row_at_1() {
    let config = PairwiseConfig {
        line_length: 1,
        ..PairwiseConfig::default()
    };
    let hit = |q_end: usize, s_end: usize, query_frame, subject_frame| {
        let mut hit = PairwiseHit::from(Hit {
            length: 2,
            q_start: 1,
            q_end,
            s_start: 1,
            s_end,
            gap_info: None,
            ..make_hit()
        });
        hit.query_seq = Some("MR".to_string());
        hit.subject_seq = Some("MR".to_string());
        hit.query_frame = query_frame;
        hit.subject_frame = subject_frame;
        hit
    };
    let text = |write: &dyn Fn(&mut Vec<u8>) -> io::Result<()>| {
        let mut output = Vec::new();
        write(&mut output).unwrap();
        String::from_utf8(output).unwrap()
    };
    let blastx = hit(6, 2, Some(1), None);
    assert_eq!(
        text(&|out| write_blastx_alignment(out, &blastx, None, &config)),
        "Query  1  M  3\n          M\nSbjct     M  \n\n\
             Query  4  R  6\n          R\nSbjct  2  R  2\n\n"
    );
    let tblastn = hit(2, 6, None, Some(1));
    assert_eq!(
        text(&|out| write_tblastn_alignment(out, &tblastn, None, &config)),
        "Query     M  \n          M\nSbjct  1  M  3\n\n\
             Query  2  R  2\n          R\nSbjct  4  R  6\n\n"
    );
    let tblastx = hit(6, 6, Some(1), Some(1));
    assert_eq!(
        text(&|out| write_tblastx_alignment(out, &tblastx, None, 6, &config)),
        "Query  1  M  3\n          M\nSbjct  1  M  3\n\n\
             Query  4  R  6\n          R\nSbjct  4  R  6\n\n"
    );
    // On a minus frame the first residue of a translated row at 1 to 3 runs from 3 to 1.
    // The query record's length is the HSP's (frame -1 ends at its last nucleotide).
    let mut minus = hit(1, 2, Some(-1), None);
    (minus.hit.q_start, minus.hit.query_length) = (6, 6);
    assert_eq!(
        text(&|out| write_blastx_alignment(out, &minus, None, &config)),
        "Query  6  M  4\n          M\nSbjct     M  \n\n\
             Query  3  R  1\n          R\nSbjct  2  R  2\n\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1598-1599
// NCBI BLAST+ 2.17.0 (line RG T1, cases d3.*): with a wrapped screen only the end of a
// translated row moves, to the end of its first screen; the letters are the whole row's
// and the rows of letters do not change. blastx (minus frame) `Query  2707 ... 2706` at
// 1431655766, `... 2703` at 1431655767, the row's `... 1325` at 1431655765; tblastn's
// subject (plus frame) 574..575, 574..578 and 574..1431; tblastx's query 2..3, 2..6 and
// 2..598 and minus-frame rows 598..597 and 598..594.
#[test]
fn a_translated_row_ends_where_ncbi_s_wrapped_screen_ends() {
    let config = |line_length| PairwiseConfig {
        line_length,
        ..PairwiseConfig::default()
    };
    let hit = |q: (usize, usize), s: (usize, usize), query_frame, subject_frame| {
        let mut hit = PairwiseHit::from(Hit {
            length: 5,
            q_start: q.0,
            q_end: q.1,
            s_start: s.0,
            s_end: s.1,
            gap_info: None,
            ..make_hit()
        });
        hit.query_seq = Some("MRKVL".to_string());
        hit.subject_seq = Some("MRKVL".to_string());
        hit.query_frame = query_frame;
        hit.subject_frame = subject_frame;
        hit
    };
    let text = |write: &dyn Fn(&mut Vec<u8>) -> io::Result<()>| {
        let mut output = Vec::new();
        write(&mut output).unwrap();
        String::from_utf8(output).unwrap()
    };
    // The records' lengths match the frames: the BLASTX query's of frame -1 at 2707, the
    // TBLASTX subject's of frame -1 at 598 (and the TBLASTX query's frame at 2 is +2).
    let mut blastx = hit((2707, 2693), (4, 8), Some(-1), None);
    blastx.hit.query_length = 2707;
    for (line_length, end) in [(1431655765, 2693), (1431655766, 2706), (1431655767, 2703)] {
        assert_eq!(
            text(&|out| write_blastx_alignment(out, &blastx, None, &config(line_length))),
            format!("Query  2707  MRKVL  {end}\n             MRKVL\nSbjct  4     MRKVL  8\n\n"),
            "-line_length {line_length}"
        );
    }
    let tblastn = hit((1, 5), (574, 588), None, Some(1));
    for (line_length, end) in [(1431655765, 588), (1431655766, 575), (1431655767, 578)] {
        assert_eq!(
            text(&|out| write_tblastn_alignment(out, &tblastn, None, &config(line_length))),
            format!("Query  1    MRKVL  5\n            MRKVL\nSbjct  574  MRKVL  {end}\n\n"),
            "-line_length {line_length}"
        );
    }
    let mut tblastx = hit((2, 16), (598, 584), Some(2), Some(-1));
    tblastx.subject_length = Some(598);
    for (line_length, ends) in [
        (1431655765, (16, 584)),
        (1431655766, (3, 597)),
        (1431655767, (6, 594)),
        (2147483647, (16, 584)),
    ] {
        assert_eq!(
            text(&|out| write_tblastx_alignment(out, &tblastx, None, 16, &config(line_length))),
            format!(
                "Query  2    MRKVL  {}\n            MRKVL\nSbjct  598  MRKVL  {}\n\n",
                ends.0, ends.1
            ),
            "-line_length {line_length}"
        );
    }
    // Rows of letters keep their ends (BLASTP's rows).
    let blastp = hit((1, 5), (11, 15), None, None);
    let blastp_text = |line_length| {
        text(&|out| {
            write_alignment_with_sequences(
                out,
                &blastp.hit,
                "MRKVL",
                "MRKVL",
                Default::default(),
                None,
                &[],
                &PairwiseConfig {
                    program: "blastp".into(),
                    ..config(line_length)
                },
                &PlainRows,
            )
        })
    };
    assert_eq!(blastp_text(1431655766), blastp_text(60));
    assert!(blastp_text(1431655766).starts_with("Query  1   MRKVL  5\n"));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1597-1626 (quoted at
// `write_sequence_row`): a row's first and last positions on a line are printed in decimal and
// the start column is as wide as the HSP's largest zero-based end. The Sbjct positions of a
// subject of 2^31 letters or more (Owner Q-D2T-LONGSEQ=A, 2026-11-30; Q-LS-OUT=A) are their
// values, not the Int4 or TSeqPos wraps: at 2^31, 2^32-1, 2^32 and 2^33+5, on a BLASTN row of
// letters (both strands) and a TBLASTN row of codons (a plus frame and frame -1).
#[test]
fn sbjct_positions_past_int4_are_their_values() {
    let text = |write: &dyn Fn(&mut Vec<u8>) -> io::Result<()>| {
        let mut output = Vec::new();
        write(&mut output).unwrap();
        String::from_utf8(output).unwrap()
    };
    // The three rows of one line: the query's from 1 to 5, the middle line, the subject's from
    // `from` to `to`, in a start column of `width` digits.
    let rows = |letters: &str, middle: &str, from: usize, to: usize, width: usize| {
        format!(
            "Query  {:<width$}  {letters}  5\n{:pad$}{middle}\nSbjct  {from:<width$}  {letters}  {to}\n\n",
            1,
            "",
            pad = 7 + width + 2
        )
    };
    let blastn_config = PairwiseConfig {
        program: "blastn".into(),
        ..PairwiseConfig::default()
    };
    let starts: &[usize] = {
        #[cfg(target_pointer_width = "64")]
        {
            &[1usize << 31, (1 << 32) - 1, 1 << 32, (1 << 33) + 5]
        }
        #[cfg(not(target_pointer_width = "64"))]
        {
            &[1usize << 31, usize::MAX - 14]
        }
    };
    for &start in starts {
        let width = digit_count((start + 14 - 1) as u64);
        assert_eq!(width, 10, "{start}");
        for minus in [false, true] {
            let (s_start, s_end) = if minus {
                (start + 4, start)
            } else {
                (start, start + 4)
            };
            let hit = Hit {
                length: 5,
                q_start: 1,
                q_end: 5,
                s_start,
                s_end,
                query_frame: if minus { -1 } else { 1 },
                gap_info: None,
                ..make_hit()
            };
            assert_eq!(
                text(&|out| write_alignment_with_sequences(
                    out,
                    &hit,
                    "ACGTA",
                    "ACGTA",
                    Default::default(),
                    None,
                    &[],
                    &blastn_config,
                    &PlainRows
                )),
                rows(
                    "ACGTA",
                    "|||||",
                    s_start,
                    s_end,
                    digit_count((start + 4 - 1) as u64)
                ),
                "blastn subject {s_start}..{s_end}"
            );
        }
        // The plus frame whose codons start at `start` (+1 at 3k+1, +2 at 3k+2, +3 at 3k+3), and
        // frame -1 of a record that ends at `start + 14`.
        let plus_frame = ((start - 1) % 3 + 1) as i8;
        for frame in [plus_frame, -1] {
            let (s_start, s_end) = if frame < 0 {
                (start + 14, start)
            } else {
                (start, start + 14)
            };
            let mut hit = PairwiseHit::from(Hit {
                length: 5,
                q_start: 1,
                q_end: 5,
                s_start,
                s_end,
                gap_info: None,
                ..make_hit()
            });
            hit.query_seq = Some("MRKVL".to_string());
            hit.subject_seq = Some("MRKVL".to_string());
            hit.query_frame = None;
            hit.subject_frame = Some(frame);
            // The frame's record ends at the HSP's last nucleotide on its strand.
            hit.subject_length = Some(start + 14);
            assert_eq!(
                text(&|out| write_tblastn_alignment(out, &hit, None, &PairwiseConfig::default())),
                rows("MRKVL", "MRKVL", s_start, s_end, width),
                "tblastn subject {s_start}..{s_end}"
            );
        }
    }
}

// The Sbjct rows of NCBI's outfmt 0 of the probes N5 and N6 (ls/probe_rvD/out/
// ncbi.N5.f0.out, ncbi.N6.f0.out; the same in both): subject s8's letters 51..=650.
const S8_SBJCT: [&str; 10] = [
    "Sbjct  51          TAGCATATCCGGATTTAATCAATGTATATCCTACCCTCGCCGTAGGTAATCTAGCGTTTA  110",
    "Sbjct  111         AGAGAAGTCCCAAGCTCATAAAAACAGGAAGATGCCGAGTTACTATAACAGAAGACATTA  170",
    "Sbjct  171         TCTTAACCTGTGAGTCGGAGTAGGCGACAGATTTCCAAAAATTGGAATATGGAAAACAAT  230",
    "Sbjct  231         GAGGCCTCTATATTCAATTATTACGCGAGCTGGCCTCGACACGCGTCATCAGCGCGCCCA  290",
    "Sbjct  291         CTCAGATACTAAACAAGGGCTATCAGCATAACCTACCTAGGAATCACGTTCACGTGTGCG  350",
    "Sbjct  351         ACGCGCTCTCTCGACAATTAGGTTTGGCTGGCTGTCTTCCTACCTGCGAGGGCTGTAAAA  410",
    "Sbjct  411         TCCCTGATACGCCTTATGCCAGTTACATCTGGCTTCTATCGAGACCTTCCTCGCTTTATC  470",
    "Sbjct  471         CAACGTCGCCGGCAAGGATCGAGCTAACGTCCTGACTTCATGCCGAATCTCTGGTCCTCG  530",
    "Sbjct  531         GCGGTCGATATGACTTCCAGCCTACCAACAAAGCTCGGGCCCCGTTGAGTCAATAATGAT  590",
    "Sbjct  591         GCCTACTGTCCAGGGATTTAAGTTGCCATCAACTGTCTCTAGGATCGTCGTTTTGCACAA  650",
];
// The Sbjct rows of NCBI's outfmt 0 of the minus-strand probes N5m and N6m (ls/probe_13f/out/
// ncbi.N5m.f0.out, ncbi.N6m.f0.out; the same in both): subject s8's reverse complement 650..=51.
const S8_MINUS_SBJCT: [&str; 10] = [
    "Sbjct  650         TTGTGCAAAACGACGATCCTAGAGACAGTTGATGGCAACTTAAATCCCTGGACAGTAGGC  591",
    "Sbjct  590         ATCATTATTGACTCAACGGGGCCCGAGCTTTGTTGGTAGGCTGGAAGTCATATCGACCGC  531",
    "Sbjct  530         CGAGGACCAGAGATTCGGCATGAAGTCAGGACGTTAGCTCGATCCTTGCCGGCGACGTTG  471",
    "Sbjct  470         GATAAAGCGAGGAAGGTCTCGATAGAAGCCAGATGTAACTGGCATAAGGCGTATCAGGGA  411",
    "Sbjct  410         TTTTACAGCCCTCGCAGGTAGGAAGACAGCCAGCCAAACCTAATTGTCGAGAGAGCGCGT  351",
    "Sbjct  350         CGCACACGTGAACGTGATTCCTAGGTAGGTTATGCTGATAGCCCTTGTTTAGTATCTGAG  291",
    "Sbjct  290         TGGGCGCGCTGATGACGCGTGTCGAGGCCAGCTCGCGTAATAATTGAATATAGAGGCCTC  231",
    "Sbjct  230         ATTGTTTTCCATATTCCAATTTTTGGAAATCTGTCGCCTACTCCGACTCACAGGTTAAGA  171",
    "Sbjct  170         TAATGTCTTCTGTTATAGTAACTCGGCATCTTCCTGTTTTTATGAGCTTGGGACTTCTCT  111",
    "Sbjct  110         TAAACGCTAGATTACCTACGGCGAGGGTAGGATATACATTGATTAAATCCGGATATGCTA  51",
];
// The Query rows of N5: 600 columns from 2147483601, past the query (`-`).
const N5_QUERY: [&str; 10] = [
    "Query  2147483601  ------------------------------------------------------------  -2147483636",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
    "Query              ------------------------------------------------------------  ",
];
// The Query rows of N6: 600 columns from 2147483049, past the query (`-`).
const N6_QUERY: [&str; 10] = [
    "Query  2147483049  ------------------------------------------------------------  2147483108",
    "Query  2147483109  ------------------------------------------------------------  2147483168",
    "Query  2147483169  ------------------------------------------------------------  2147483228",
    "Query  2147483229  ------------------------------------------------------------  2147483288",
    "Query  2147483289  ------------------------------------------------------------  2147483348",
    "Query  2147483349  ------------------------------------------------------------  2147483408",
    "Query  2147483409  ------------------------------------------------------------  2147483468",
    "Query  2147483469  ------------------------------------------------------------  2147483528",
    "Query  2147483529  ------------------------------------------------------------  2147483588",
    "Query  2147483589  ------------------------------------------------------------  -2147483648",
];
// The Query rows of N1 and N2 (ncbi.N1.f0.out, ncbi.N2.f0.out): mq1's letters 1..=600.
const MQ1_QUERY: [&str; 10] = [
    "Query  1           TTCCCCCAGTATCTCGTCCTCGAATGTAGATCGATCTAGCCCTCCAAACTTATACGATGC  60",
    "Query  61          TCACTGTCGTACCTAAACGCCTCCGTCGAGCAGAAGCTTGTTTGACAGTTCGCGAGCCTG  120",
    "Query  121         TATTGAGGTCGTGTCGTTCTGCGAGGCCGTCTGTAACAGCTCGTTGCAAGAAATGGGCAT  180",
    "Query  181         TCGTGCCTTTCGGCGTTCTTCACTAAGTAGAGAGTGCCATAAGCGCTATCCATCGGGACC  240",
    "Query  241         GAACCCAATCGCCGAGTCGCACTACTACTACCTGGGATAGCCAGGGATTAAGCGGGATGC  300",
    "Query  301         CAGTTCCTACCGCATAACCCGAGCTCAATTACCGTCTAGCCTCATCCCTCCGCACCCTTA  360",
    "Query  361         CGGGTCAAATAGCAGCGGAGCGACGTCGGCTAAGCCATAGGTCCAAACCCGGAATATAGT  420",
    "Query  421         TTGGGAGCAACGGAGGCCTTAGATAAGTTTGCAGTCAGTTGAAAACTCTAAAGCCAATGC  480",
    "Query  481         CGCTAGCTTAAGGGCGAAAGTTCGTCGTGGCTGCCGCCGACTCAGTAATATTAAACACGC  540",
    "Query  541         ACGGCCAAGACGTGATGTGCGCAGCCTTCGCGAAGCCTAAGGGCGAGAGTCCACATTTTG  600",
];

/// The rows of an HSP of 600 columns at line length 60: each line's Query row, a middle line of
/// 79 spaces (no column matches) and its Sbjct row, then a blank line.
fn rows_of_600(query: &[&str], sbjct: &[impl AsRef<str>]) -> String {
    query
        .iter()
        .zip(sbjct)
        .map(|(query, sbjct)| format!("{query}\n{:79}\n{}\n\n", "", sbjct.as_ref()))
        .collect()
}

/// The letters of the rows `rows` (their columns 20 to 79).
fn row_letters(rows: &[&str]) -> String {
    rows.iter().map(|row| &row[19..79]).collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1595-1627 (quoted at
// `write_sequence_row`) and c++/src/objtools/alnmgr/alnvec.cpp:199-405 (`AlnMap::aln_seq_string`):
// a query row that ends at 2^31 or past it keeps NCBI's `int` (Owner Q-LS-OUT=A, 2026-11-30;
// `AlignRow`). N5's first right edge 2147483600 - 1 + 60 wraps to -2147483637 (printed
// -2147483636) and every later line's wraps to it again, so it ends where the line before did and
// its start and end are blank; N6's last end 2147483647 prints -2147483648. A subject row past
// 2^31 (N1 and N2: query 1..=600) prints its values, where NCBI wraps them as N5's and N6's query.
// The HSPs come as `blast_formatter` gives an archive's (`Hit` of the rows' true positions).
#[test]
fn a_query_row_past_int4_keeps_ncbis_int_and_a_subject_row_its_values() {
    let config = PairwiseConfig {
        program: "blastn".into(),
        ..PairwiseConfig::default()
    };
    let text = |q_start: usize, s_start: usize, query: &str, subject: &str| {
        let hit = Hit {
            length: 600,
            q_start,
            q_end: q_start + 599,
            s_start,
            s_end: s_start + 599,
            gap_info: None,
            ..make_hit()
        };
        let mut output = Vec::new();
        let decoration = &PlainRows;
        write_alignment_with_sequences(
            &mut output,
            &hit,
            query,
            subject,
            Default::default(),
            None,
            &[],
            &config,
            decoration,
        )
        .unwrap();
        String::from_utf8(output).unwrap()
    };
    let (gaps, s8) = ("-".repeat(600), row_letters(&S8_SBJCT));
    let n5 = text(2_147_483_601, 51, &gaps, &s8);
    assert_eq!(n5, rows_of_600(&N5_QUERY, &S8_SBJCT), "N5");
    let n6 = text(2_147_483_049, 51, &gaps, &s8);
    assert_eq!(n6, rows_of_600(&N6_QUERY, &S8_SBJCT), "N6");
    let mq1 = row_letters(&MQ1_QUERY);
    for (s_start, last) in [
        (2_147_483_601, 2_147_484_200usize),
        (2_147_483_049, 2_147_483_648),
    ] {
        let sbjct: Vec<String> = (0..10)
            .map(|line| {
                let from = s_start + 60 * line;
                format!(
                    "Sbjct  {from:<10}  {gaps60}  {}",
                    from + 59,
                    gaps60 = &gaps[..60]
                )
            })
            .collect();
        assert!(sbjct[9].ends_with(&format!("  {last}")));
        let rows = text(1, s_start, &mq1, &gaps);
        assert_eq!(
            rows,
            rows_of_600(&MQ1_QUERY, &sbjct),
            "subject from {s_start}"
        );
    }
    // An archive's HSP on the minus strand (`blast_formatter`: query frame -1) whose query row
    // ends past 2^31 (probes N5m and N6m, ls/probe_13f/out/ncbi.N5m.f0.out and ncbi.N6m.f0.out):
    // the Dense-seg made again has the archive's starts (the query's counted from its 64-bit end,
    // not from its wrapped `int`), and `write_alignment_with_sequences` matches NCBI's rows.
    let s8_minus = row_letters(&S8_MINUS_SBJCT);
    for (q_start, expected_query, label) in [
        (2_147_483_601usize, &N5_QUERY, "N5m"),
        (2_147_483_049, &N6_QUERY, "N6m"),
    ] {
        let minus = Hit {
            length: 600,
            q_start,
            q_end: q_start + 599,
            s_start: 650,
            s_end: 51,
            query_frame: -1,
            gap_info: None,
            ..make_hit()
        };
        let mut segments = crate::report::serial::seqalign::Segments::default();
        crate::report::serial::seqalign::nucleotide_row_segments(&minus, &mut segments);
        assert_eq!(
            segments.stored_starts().pairs().collect::<Vec<_>>(),
            [[(q_start - 1) as crate::core::subject_pos::SubjectPos, 50]],
            "{label} starts"
        );
        assert_eq!(segments.lens(), [600], "{label} lens");
        let mut output = Vec::new();
        write_alignment_with_sequences(
            &mut output,
            &minus,
            &gaps,
            &s8_minus,
            Default::default(),
            None,
            &[],
            &config,
            &PlainRows,
        )
        .unwrap();
        assert_eq!(
            String::from_utf8(output).unwrap(),
            rows_of_600(expected_query, &S8_MINUS_SBJCT),
            "{label}"
        );
    }
}

// `write_buffered` writes every letter once and in order across its buffer's ends, `char`s of
// two to four bytes included.
#[test]
fn buffered_letters_are_written_in_order_across_buffers() {
    let chars: String = (0..1000).map(|i| ['A', 'é', '€', '𝄞'][i % 7 % 4]).collect();
    let mut out = Vec::new();
    write_buffered(&mut out, chars.chars()).unwrap();
    assert_eq!(out, chars.as_bytes());
    let bytes: Vec<u8> = (0..1000u32).map(|i| (i % 251) as u8).collect();
    let mut out = Vec::new();
    write_buffered(&mut out, bytes.iter().copied()).unwrap();
    assert_eq!(out, bytes);
}

// The parallel writer's estimate of an HSP's text (`x_pairwise_par::hit_estimate`) holds at
// every line length: the rows of a 300-column HSP whose coordinates have 4 digits (55 bytes
// besides the letters per line) and about 300 bytes of its header lines fit in it, and it is
// at most a tenth more than the rows and its 400 bytes of header lines.
#[test]
fn the_writer_s_estimate_of_an_hsp_holds_at_every_line_length() {
    let hit = Hit {
        length: 300,
        q_start: 1001,
        q_end: 1300,
        s_start: 2001,
        s_end: 2300,
        gap_info: None,
        ..make_hit()
    };
    let letters = "ACDEFGHIKLMNPQRSTVWY".repeat(15);
    for line_length in [1, 2, 3, 7, 59, 60, 61, 299, 300, 1000, 2147483647] {
        let mut rows = Vec::new();
        write_alignment_with_sequences(
            &mut rows,
            &hit,
            &letters,
            &letters,
            Default::default(),
            None,
            &[],
            &PairwiseConfig {
                line_length,
                program: "blastp".into(),
                ..PairwiseConfig::default()
            },
            &PlainRows,
        )
        .unwrap();
        let estimate = crate::report::x_pairwise_par::hit_estimate(300, line_length);
        assert!(
            rows.len() + 300 <= estimate && estimate <= rows.len() * 11 / 10 + 400,
            "-line_length {line_length}: rows {} B, estimate {estimate} B",
            rows.len()
        );
    }
}

/// NCBI's `GetWholeAlnSeqString` (c++/src/objtools/alnmgr/alnvec.cpp:199-397, cited at
/// `query_anchored::aln_vec::AlnMap::aln_seq_string`), a second transcription, for one row of
/// `segments` (a 0-based Dense-seg start, -1 for a gap, and a length in columns), as
/// written, unsigned arithmetic included: the first entry of `scrn_rights`.
fn ncbi_first_screen_right(
    segments: &[(i64, u32)],
    plus: bool,
    width: u32,
    scrn_width: u32,
) -> i64 {
    let (mut aln_pos, mut scrn_pos) = (0u32, 0u32);
    let (mut lft, mut rgt) = (-1i64, -1i64);
    let mut rights = Vec::new();
    let left_seg = segments.iter().position(|seg| seg.0 >= 0).unwrap();
    let toward = if plus { -1 } else { 1 };
    for (seg, &(start, seg_len)) in segments.iter().enumerate() {
        let len = seg_len.wrapping_mul(width);
        if start >= 0 {
            let stop = start + i64::from(len) - 1;
            let first = if plus { start } else { stop };
            if lft < 0 {
                lft = first;
                if rgt < 0 {
                    rgt = lft;
                }
            }
            let nscrns = (aln_pos.wrapping_sub(scrn_pos) / scrn_width) as i32;
            for _ in 0..nscrns {
                rights.push(rgt);
                scrn_pos = scrn_pos.wrapping_add(scrn_width);
            }
            if nscrns > 0 {
                lft = first;
            }
            let nscrns = (aln_pos.wrapping_add(len).wrapping_sub(scrn_pos) / scrn_width) as i32;
            let mut curr_pos = aln_pos;
            for _ in 0..nscrns {
                let delta = if plus {
                    scrn_width.wrapping_sub(curr_pos.wrapping_sub(scrn_pos))
                } else {
                    curr_pos.wrapping_sub(scrn_pos).wrapping_sub(scrn_width)
                } as i32 as i64;
                if if plus { lft < start } else { lft > stop } {
                    lft = first + delta;
                    rgt = lft + toward;
                } else {
                    rgt = lft + toward + delta;
                    lft += delta;
                }
                if seg == left_seg && lft == rgt {
                    rgt += toward;
                }
                rights.push(rgt);
                scrn_pos = scrn_pos.wrapping_add(scrn_width);
                curr_pos = scrn_pos;
            }
            if aln_pos.wrapping_add(len) <= scrn_pos {
                lft = -1;
            }
            rgt = if plus { stop } else { start };
        }
        aln_pos = aln_pos.wrapping_add(len);
    }
    let pos_diff = aln_pos.wrapping_sub(scrn_pos);
    if pos_diff > 0 {
        let nscrns = pos_diff / scrn_width + u32::from(pos_diff % scrn_width != 0);
        for _ in 0..nscrns {
            rights.push(rgt);
        }
    }
    rights[0]
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:310-358 (cited at
// `query_anchored::aln_vec::AlnMap::aln_seq_string`): subject rows of residues and gaps, on
// both strands, of width 1 or 3, with screens narrower than the row (wrapped ones: 3 * L -
// 2^32 nucleotides, 2, 5, 8, ...) and wider, and residue runs split into segments at random
// (the other row's gaps split them): the end of the first line that `write_hsp_rows` prints
// (`query_anchored::HspAlnVec`, the owner of the rows' coordinates) is the first screen's
// right of a second transcription of NCBI's computation (`ncbi_first_screen_right`).
#[test]
fn the_first_line_ends_at_ncbi_s_first_screen() {
    use crate::core::subject_pos::{StoredStarts, WidePositions};
    use crate::report::serial::seqalign::Strand;
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut random = |bound: u64| {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        state.wrapping_mul(0x2545_f491_4f6c_dd1d) % bound
    };
    let mut rows = crate::report::query_anchored::HspAlnVec::default();
    for case in 0..3000 {
        let letters: u32 = if case % 5 == 0 { 1 } else { 3 };
        let columns = 1 + random(60) as usize;
        // Residues, with runs of gaps after the first one (an HSP's row begins with one).
        let mut row: Vec<u8> = Vec::with_capacity(columns);
        while row.len() < columns {
            if row.is_empty() || random(4) != 0 {
                row.push(b'A');
            } else {
                let gaps = 1 + random(4) as usize;
                row.resize(row.len() + gaps, b'-');
            }
        }
        row.truncate(columns);
        let plus = random(2) == 0;
        let start = 1 + random(5000) as i64;
        let start = if plus {
            start
        } else {
            start + i64::from(letters) * columns as i64
        };
        let span = u64::from(letters) * columns as u64;
        let line_length = match (letters, random(3)) {
            // A wrapped screen narrower than the row: (W + 2^32) / 3 for a W of 2 mod 3.
            (3, 0 | 1) if span > 2 => {
                let screen = 2 + 3 * random((span - 2).div_ceil(3));
                ((screen + (1u64 << 32)) / 3) as usize
            }
            (3, 2) => [1431655765, 2147483647][random(2) as usize],
            _ => columns + random(100) as usize,
        };
        // The row's segments, runs of residues split at random, under a query row of
        // residues (width 1, plus strand).
        let mut segments = Vec::new();
        let mut next = start - 1;
        let mut column = 0;
        while column < row.len() {
            let gap = row[column] == b'-';
            let mut run = 1;
            while column + run < row.len()
                && (row[column + run] == b'-') == gap
                && (gap || random(3) != 0)
            {
                run += 1;
            }
            let nucleotides = i64::from(letters) * run as i64;
            if gap {
                segments.push((-1, run as u32));
            } else if plus {
                segments.push((next, run as u32));
                next += nucleotides;
            } else {
                segments.push((next - nucleotides + 1, run as u32));
                next -= nucleotides;
            }
            column += run;
        }
        let (mut starts, mut lens, mut strands) = (Vec::new(), Vec::new(), Vec::new());
        let mut query = 0;
        for &(subject, len) in &segments {
            starts.extend([i64::from(query), i64::from(subject as i32)]);
            lens.push(len as i32);
            strands.extend([
                Strand::Plus,
                if plus { Strand::Plus } else { Strand::Minus },
            ]);
            query += len as i32;
        }
        let (mut cells, mut wide) = (Vec::new(), WidePositions::default());
        wide.push_cells(&mut cells, starts.iter().map(|&start| start as u64));
        rows.set(
            StoredStarts {
                cells: &cells,
                wide: &wide,
            },
            &lens,
            &strands,
            [1, letters],
            line_length,
        )
        .unwrap();
        let last = line_length.min(columns) as i64 - 1;
        let (_, right) = rows.line(1, 0, 0, last).unwrap().unwrap();
        let scrn_width = (line_length as u32).wrapping_mul(letters);
        assert_eq!(
            right as i64 + 1,
            ncbi_first_screen_right(&segments, plus, letters, scrn_width) + 1,
            "plus={plus} letters={letters} L={line_length} segments={segments:?}"
        );
    }
}

#[test]
fn test_write_hsp_info() {
    let hit = PairwiseHit::from(make_hit());
    let config = PairwiseConfig::default();

    let mut output = Vec::new();
    write_hsp_info(&mut output, &hit, &config, false, &[]).unwrap();
    let output_str = String::from_utf8(output).unwrap();

    assert!(output_str.contains("Score ="));
    assert!(output_str.contains("Expect ="));
    assert!(output_str.contains("Identities ="));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3586-3591 (quoted
// at `write_score_line`): under matrix-only scoring the header of an HSP is its raw
// score and a blank line, then the identities as in every report.
#[test]
fn matrix_only_hsp_header_is_the_raw_score() {
    let hit = PairwiseHit::from(make_hit());
    let config = PairwiseConfig {
        program: "blastn".to_string(),
        show_frame: false,
        ..PairwiseConfig::default()
    };
    let mut raw = Vec::new();
    write_hsp_info(&mut raw, &hit, &config, true, &[]).unwrap();
    let raw = String::from_utf8(raw).unwrap();
    let mut full = Vec::new();
    write_hsp_info(&mut full, &hit, &config, false, &[]).unwrap();
    let full = String::from_utf8(full).unwrap();
    let header = format!(" Score = {}\n\n", hit.hit.raw_score);
    assert!(raw.starts_with(&header), "{raw}");
    assert!(!raw.contains("Expect") && !raw.contains("bits"), "{raw}");
    // The rest is the full header's from its identities on.
    let identities = full.find(" Identities = ").expect("identities");
    assert_eq!(&raw[header.len()..], &full[identities..]);
}

// NCBI 2.17.0 (line RG X6 probe `f_rm_sub_0`, ws:~/losat-bench/work/rgx6/s2): the outfmt 0
// prolog of matrix-only scoring (`write_prolog` with `disable_ka_stats`, blast_format.cpp:376-395),
// and megablast's reference after the RMBlast lines for `-task megablast`.
#[test]
fn matrix_only_prolog_is_rmblastns() {
    let intro = |megablast| {
        let mut prolog = Vec::new();
        write_blastn_pairwise_prolog(
            &mut prolog,
            "2.17.0+",
            BlastnIntro {
                megablast,
                indexed_megablast: false,
                matrix_only: true,
            },
            b"User specified sequence set (Input: s1.fa)",
            1,
            100_000,
            None,
            None,
        )
        .unwrap();
        String::from_utf8(prolog).unwrap()
    };
    let blastn = intro(false);
    assert!(
        blastn.starts_with(
            "RMBLASTN 2.17.0+\n\n\nReference: Robert M. Hubley, Arian Smit\nRMBlast - RepeatMasker Search Engine\n2010 <http://www.repeatmasker.org>\n\nReference: Stephen F. Altschul, Thomas L. Madden, Alejandro A.\n"
        ),
        "{blastn}"
    );
    assert!(
        blastn.contains(
            "25:3389-3402.\n\n\n\nDatabase: User specified sequence set (Input: s1.fa).\n           1 sequences; 100,000 total letters\n"
        ),
        "{blastn}"
    );
    let megablast = intro(true);
    assert!(
        megablast.starts_with("RMBLASTN 2.17.0+\n\n\nReference: Robert M. Hubley"),
        "{megablast}"
    );
    assert!(
        megablast.contains("2010 <http://www.repeatmasker.org>\n\nReference: Zheng Zhang"),
        "{megablast}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4017-4018
// A BLASTN HSP of one letter has the same start and end; its strand is its frame's.
#[test]
fn blastn_strand_comes_from_the_hsp_frame() {
    let config = PairwiseConfig {
        program: "blastn".to_string(),
        show_frame: false,
        ..PairwiseConfig::default()
    };
    for (query_frame, strand) in [(1, " Strand=Plus/Plus\n"), (-1, " Strand=Plus/Minus\n")] {
        let mut hit = PairwiseHit::from(Hit {
            length: 1,
            s_start: 10,
            s_end: 10,
            query_frame,
            ..make_hit()
        });
        hit.query_seq = Some("G".to_string());
        hit.subject_seq = Some("G".to_string());
        let mut output = Vec::new();
        write_hsp_info(&mut output, &hit, &config, false, &[]).unwrap();
        let output = String::from_utf8(output).unwrap();
        assert!(output.contains(strand), "{output}");
    }
}

// Line DBID item ID4f: BLASTN's outfmt 0 makes its rows a window of queries at a time and
// writes each window's report (`algorithm::blastn::blast_engine::run`); the reports of
// consecutive query ranges, each given only its own hits, are the report of all queries,
// on one thread and on a pool.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn blastn_reports_of_consecutive_query_ranges_are_the_whole_report() {
    let config = PairwiseConfig {
        program: "blastn".to_string(),
        show_frame: false,
        ..PairwiseConfig::default()
    };
    let karlin = KarlinParams {
        lambda: 1.28,
        k: 0.46,
        h: 0.85,
        alpha: 0.0,
        beta: 0.0,
    };
    let queries: Vec<BlastnPairwiseQuery> = (0..4)
        .map(|q_idx| BlastnPairwiseQuery {
            query_name: format!("q{q_idx} query {q_idx}").into_bytes(),
            query_length: 100,
            karlin: Some((karlin, karlin)),
            effective_search_space: 10_000,
        })
        .collect();
    let report = BlastnPairwiseReport {
        intro: BlastnIntro {
            megablast: true,
            indexed_megablast: false,
            matrix_only: false,
        },
        database_name: b"subjects".to_vec(),
        database_num_sequences: 3,
        database_total_letters: 300,
        database: None,
        reward: 1,
        penalty: -2,
        gap_open: 0,
        gap_extend: 0,
        zero_gap_extension_formula: true,
        window_size: 0,
        gapped: true,
        num_descriptions: 500,
        num_alignments: 250,
        unsearched: vec![false; queries.len()],
        epilog: true,
        parsed_subjects: Vec::new(),
        subject_sources: Vec::new(),
        subject_oids: None,
        ancillary: None,
    };
    // The prolog, which the search writes before the first query batch (`run`'s
    // `write_pairwise_prologs`), then the reports.
    let mut prolog = Vec::new();
    write_blastn_pairwise_prolog(
        &mut prolog,
        "2.17.0+",
        report.intro,
        &report.database_name,
        report.database_num_sequences,
        report.database_total_letters,
        None,
        None,
    )
    .unwrap();
    // Query 0: subjects 1 (2 HSPs) and 2; query 1: no hits; queries 2 and 3: subject 1.
    let hits: Vec<PairwiseHit> = [(0, 1), (0, 1), (0, 2), (2, 1), (3, 1)]
        .into_iter()
        .map(|(q_idx, s_idx)| {
            let mut hit = PairwiseHit::from(Hit {
                q_idx,
                s_idx,
                ..make_hit()
            });
            hit.query_seq = Some("A".repeat(100));
            hit.subject_seq = Some("A".repeat(100));
            hit.gaps = Some(0);
            hit.subject_length = Some(100);
            hit
        })
        .collect();
    let titles: Vec<Arc<[u8]>> = (0..3)
        .map(|s_idx| Arc::from(format!("s{s_idx} subject {s_idx}").as_bytes()))
        .collect();
    crate::utils::threading::with_search_pool(4, "test", |pool| {
        for x_pool in [None, Some(pool)] {
            let write = |range: std::ops::Range<usize>| {
                let range_hits: Vec<PairwiseHit> = hits
                    .iter()
                    .filter(|hit| range.contains(&(hit.hit.q_idx as usize)))
                    .cloned()
                    .collect();
                let mut written = Vec::new();
                write_blastn_pairwise_report(
                    &range_hits,
                    &mut written,
                    &config,
                    &queries,
                    range,
                    SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                        &titles,
                    )),
                    &report,
                    None,
                    None,
                    x_pool,
                    None,
                    None,
                    &crate::report::db_subject::HitLoads::default(),
                    FoundRecords::default(),
                )
                .unwrap();
                written
            };
            let whole = write(0..queries.len());
            let text = String::from_utf8([prolog.as_slice(), &whole].concat()).unwrap();
            assert!(text.starts_with("BLASTN 2.17.0+"), "{text}");
            assert_eq!(text.matches("Query= ").count(), queries.len(), "{text}");
            assert!(text.contains("No hits found"), "{text}");
            for cuts in [vec![1], vec![2], vec![3], vec![1, 2, 3], vec![1, 3]] {
                let mut joined = prolog.clone();
                let mut start = 0;
                for end in cuts.into_iter().chain([queries.len()]) {
                    joined.extend(write(start..end));
                    start = end;
                }
                assert_eq!(String::from_utf8(joined).unwrap(), text);
            }
        }
        Ok(())
    })
    .unwrap();
}

/// The run's `-html` data with `./.ncbirc` `ncbirc` (`None`: no file) for the references and
/// no file for the id links.
fn html_links_with(ncbirc: Option<&[u8]>) -> crate::report::html_ids::HtmlLinks {
    crate::report::html_ids::HtmlLinks {
        registry: crate::report::formatter_registry::InitConfig::of(Some("blastp"), None).unwrap(),
        db_name: Vec::new(),
        nucleotide: false,
        ncbirc: crate::report::formatter_registry::FormatterNcbirc::of(
            Some("blastp"),
            ncbirc.map(<[u8]>::to_vec),
        )
        .unwrap(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:371-373 (cited at
// `HTML_PREFIX`)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2290-2292 (cited at
// `HTML_SUFFIX`)
/// The `-html` prolog and epilog end of formats 0-4 are NCBI BLAST+ 2.17.0's in LOSAT's words
/// (line RG T4 probe `bp.s.f0.h`, `T/t4/out`: its bytes before `Database:` and its last five
/// lines): the HTML head and `<PRE>`, the version line in bold, the linked references, and after
/// the epilog's last line the end of `<PRE>`, body and document. The plain forms are unchanged.
#[test]
fn the_html_prolog_and_epilog_end_are_ncbis() {
    const NCBI_PROLOG: &str = "<HTML>\n\
<HEAD><TITLE>BLAST Search Results</TITLE></HEAD>\n\
<BODY BGCOLOR=\"#FFFFFF\" LINK=\"#0000FF\" VLINK=\"#660099\" ALINK=\"#660099\">\n\
<PRE>\n\
\n\
<b>BLASTP 2.17.0+</b>\n\
\n\
\n\
<b><a\n\
href=\"https://www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=R\n\
etrieve&list_uids=9254694&dopt=Citation\">Reference</a>:</b>\n\
Stephen F. Altschul, Thomas L. Madden, Alejandro A. Sch&auml;ffer,\n\
Jinghui Zhang, Zheng Zhang, Webb Miller, and David J. Lipman (1997),\n\
\"Gapped BLAST and PSI-BLAST: a new generation of protein database\n\
search programs\", Nucleic Acids Res. 25:3389-3402.\n\
\n\
\n\
<b><a\n\
href=\"https://www.ncbi.nlm.nih.gov/entrez/query.fcgi?db=PubMed&cmd=R\n\
etrieve&list_uids=11452024&dopt=Citation\">Reference for\n\
composition-based statistics</a>:</b>\n\
Alejandro A. Sch&auml;ffer, L. Aravind, Thomas L. Madden, Sergei\n\
Shavirin, John L. Spouge, Yuri I. Wolf, Eugene V. Koonin, and\n\
Stephen F. Altschul (2001), \"Improving the accuracy of PSI-BLAST\n\
protein database searches with composition-based statistics and\n\
other refinements\", Nucleic Acids Res. 29:2994-3005.\n\
\n\
\n\
\n\
";
    const NCBI_EPILOG_END: &str = "Neighboring words threshold: 11\n\
Window for multiple hits: 40\n\
</PRE>\n\
</BODY>\n\
</HTML>\n\
";
    let links = html_links_with(None);
    let mut out = Vec::new();
    write_prolog(
        &mut out,
        "blastp",
        crate::wording::REPORT_VERSION,
        false,
        false,
        false,
        Some((&links, &mut Vec::new())),
    )
    .unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        crate::wording::losat_text(NCBI_PROLOG)
    );
    let mut plain = Vec::new();
    write_prolog(
        &mut plain,
        "blastp",
        crate::wording::REPORT_VERSION,
        false,
        false,
        false,
        None,
    )
    .unwrap();
    assert!(plain.starts_with(
        format!("BLASTP {}\n\n\nReference: ", crate::wording::REPORT_VERSION).as_bytes()
    ));
    let mut end = Vec::new();
    write_epilog_end(&mut end, 11.0, 40, true).unwrap();
    assert_eq!(String::from_utf8(end).unwrap(), NCBI_EPILOG_END);
    let mut end = Vec::new();
    write_epilog_end(&mut end, 11.0, 40, false).unwrap();
    assert_eq!(
        end,
        b"Neighboring words threshold: 11\nWindow for multiple hits: 40\n"
    );
    // Matrix-only scoring names `rmblastn` in the same bold version line
    // (`BlastPrintVersionInfo` with `m_IsHTML`, blast_format.cpp:376-381).
    let mut rmblastn = Vec::new();
    write_prolog(
        &mut rmblastn,
        "blastn",
        crate::wording::REPORT_VERSION,
        false,
        false,
        true,
        Some((&links, &mut Vec::new())),
    )
    .unwrap();
    let head = format!(
        "{}<b>RMBLASTN {}</b>\n\n\nReference: Robert M. Hubley",
        std::str::from_utf8(HTML_PREFIX).unwrap(),
        crate::wording::REPORT_VERSION
    );
    assert!(rmblastn.starts_with(head.as_bytes()));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:96-99 (cited at
// `formatter_registry::FormatterNcbirc`)
/// A malformed `./.ncbirc` ends the `-html` prolog after the version line and its two newlines
/// with NCBI's exception (NCBI BLAST+ 2.17.0, line RG T4 probe `bp.di.f0.rc_bad.h`: the first 159
/// bytes of `bp.s.f0.h`'s prolog, exit status 255); the plain prolog does not read the file.
#[test]
fn a_malformed_ncbirc_ends_the_html_prolog_after_the_version_line() {
    let links = html_links_with(Some(b"this line has no equals sign\n"));
    let mut out = Vec::new();
    let error = write_prolog(
        &mut out,
        "blastp",
        crate::wording::REPORT_VERSION,
        false,
        false,
        false,
        Some((&links, &mut Vec::new())),
    )
    .unwrap_err();
    assert!(crate::ncbi_exception::NcbiException::of_io_error(&error).is_some());
    let mut expected = HTML_PREFIX.to_vec();
    expected.extend_from_slice(
        format!("<b>BLASTP {}</b>\n\n\n", crate::wording::REPORT_VERSION).as_bytes(),
    );
    assert_eq!(out, expected);
    assert_eq!(
        expected.len() - crate::wording::REPORT_VERSION.len() + crate::wording::NCBI_VERSION.len(),
        159
    );
    let mut plain = Vec::new();
    write_prolog(
        &mut plain,
        "blastp",
        crate::wording::REPORT_VERSION,
        false,
        false,
        false,
        None,
    )
    .unwrap();
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2485-2573 (cited at
// `query_anchored::output_seq`): under `-html` the rows' masks (`HtmlRowMasks`, from the rows'
// builder) put each mask's columns on a line in a `<font color="#000000">` span. NCBI BLAST+
// 2.17.0's rows of `blastp -seg yes -lcase_masking -soft_masking true -outfmt 0 -html` of a query
// of 70 Q with the letters 70-79 in lower case (line RG survey T4 §1.9, `mk.bp.segadj.f0.h`): the
// SEG mask 0-69 starts at the HSP's first column and runs past the first line, so that line has
// no span; the lower-case mask that touches it is a mask of its own (NCBI's list is not merged),
// with its span back to back. Without `-html` the same rows hold the masks in lower case only.
#[test]
fn html_rows_put_each_mask_of_the_rows_list_in_a_span() {
    const TAIL: &str = "AEVCLNSHCYPLCPDTSPYSITYRIVVIAWPQTAFFYFIE\
                        ELLDLEQNTLFHRGEDEWKVQLNYADVVIRPGINGINCHAVEQREHIFTPVCFLNKNDCG\
                        YKLMAHGSIYIWIGHHDINCSVYDASQLAPYWCWVYARRVLEFSWCHLCDGGRVYYETAC\
                        DPPCGRPATYTNNETYPWRV";
    let query = format!("{}vplqwyrgpk{TAIL}", "q".repeat(70));
    let subject = format!("{}VPLQWYRGPK{TAIL}", "Q".repeat(70))
        .replacen("SITY", "SVTY", 1)
        .replacen("CHAVE", "CHAFE", 1)
        .replacen("RRVLE", "RRVVE", 1);
    assert_eq!(query.len(), 260);
    let hit = Hit {
        length: 260,
        q_start: 1,
        q_end: 260,
        s_start: 1,
        s_end: 260,
        ..make_hit()
    };
    let config = PairwiseConfig {
        program: "blastp".to_string(),
        show_frame: false,
        ..PairwiseConfig::default()
    };
    let mut masks = crate::report::query_anchored::HspMasks::default();
    masks.set_row(
        0,
        0,
        crate::report::query_anchored::LocRow {
            letters: query.as_bytes(),
            residue: |_: usize| true,
            seq_range: (0, 259),
            plus: true,
            width: 1,
        },
        crate::report::query_anchored::NO_ROW,
        [(0, 69, 0), (70, 79, 0)],
    );
    let rows = |masks: Option<&crate::report::query_anchored::HspMasks>| {
        let mut output = Vec::new();
        write_alignment_with_sequences(
            &mut output,
            &hit,
            &query,
            &subject,
            Default::default(),
            masks,
            &[],
            &config,
            &PlainRows,
        )
        .unwrap();
        String::from_utf8(output).unwrap()
    };
    let html = rows(Some(&masks));
    const OPEN: &str = "<font color=\"#000000\">";
    const CLOSE: &str = "</font>";
    let lines: Vec<&str> = html.lines().collect();
    assert_eq!(lines[0], format!("Query  1    {}  60", "q".repeat(60)));
    assert_eq!(
        lines[4],
        format!(
            "Query  61   {OPEN}qqqqqqqqqq{CLOSE}{OPEN}vplqwyrgpk{CLOSE}\
             AEVCLNSHCYPLCPDTSPYSITYRIVVIAWPQTAFFYFIE  120"
        )
    );
    assert_eq!(
        lines[5],
        "            QQQQQQQQQQVPLQWYRGPKAEVCLNSHCYPLCPDTSPYS+TYRIVVIAWPQTAFFYFIE"
    );
    assert_eq!(html.matches(OPEN).count(), 2);
    // The spans are all that `-html` adds.
    assert_eq!(html.replace(OPEN, "").replace(CLOSE, ""), rows(None));
    // The table of the spans gives the masks of an HSP by its index in the run's hits.
    let table = [masks.copy_rows()];
    let of = HtmlRowMasks::new(Some(&table[..]), 4);
    assert!(of.of(3).is_none() && of.of(5).is_none());
    assert_eq!(rows(of.of(4)), html);
    assert!(HtmlRowMasks::new(None, 0).of(0).is_none());
}

// The query masks that a minus-strand BLASTN subject row of the same Seq-id takes (its columns
// counted down from its high end, `LocRow::of_ends`), on rows that `-line_length 13` splits: a
// mask across the line break is in lower case on both lines and under `-html` in a span on each
// (the first line's, which runs past the line, closes at its last letter: `mask_span`,
// `write_styled`), and the subject row's positions count down across the break. As in NCBI BLAST+
// 2.17.0's rows bfml_g_0_ll13 and bfml_g_0_html_ll13 of tests/blast_formatter (line RG-KB item
// bf-minus-loc, review round 1 LOW-3).
#[test]
fn a_minus_subject_rows_masks_cross_a_line_break() {
    use crate::report::query_anchored::LocRow;
    // Query positions 11..=31, subject positions 71 down to 51 (0-based 70..=50): 75..=66 are
    // columns 0..=4, 59..=55 columns 11..=15 (across the break after column 12), 52..=45 columns
    // 18..=20.
    let (query, subject) = ("ACGTACGTACGTACGTACGTA", "TACGTAACGTACGTACGTACG");
    let mut masks = crate::report::query_anchored::HspMasks::default();
    masks.set_row(
        0,
        0,
        LocRow::of_ends(query.as_bytes(), |_: usize| true, (11, 31), 1),
        Some(LocRow::of_ends(
            subject.as_bytes(),
            |_: usize| true,
            (71, 51),
            1,
        )),
        [(45, 52, 0), (55, 59, 0), (66, 75, 0)],
    );
    let mut lowered = query.as_bytes().to_vec();
    masks.lower_row(0, &mut lowered);
    let lowered = String::from_utf8(lowered).unwrap();
    assert_eq!(lowered, "acgtaCGTACGtacgtACgta");
    let hit = Hit {
        length: 21,
        q_start: 11,
        q_end: 31,
        s_start: 71,
        s_end: 51,
        query_frame: -1,
        gap_info: None,
        ..make_hit()
    };
    let config = PairwiseConfig {
        program: "blastn".into(),
        line_length: 13,
        ..PairwiseConfig::default()
    };
    let rows = |masks: Option<&crate::report::query_anchored::HspMasks>| {
        let mut output = Vec::new();
        write_alignment_with_sequences(
            &mut output,
            &hit,
            &lowered,
            subject,
            Default::default(),
            masks,
            &[],
            &config,
            &PlainRows,
        )
        .unwrap();
        String::from_utf8(output).unwrap()
    };
    let of_label = |text: &str, label: &str| -> Vec<String> {
        text.lines()
            .filter(|line| line.starts_with(label))
            .map(String::from)
            .collect()
    };
    let text = rows(None);
    assert_eq!(
        of_label(&text, "Query"),
        ["Query  11  acgtaCGTACGta  23", "Query  24  cgtACgta  31"]
    );
    assert_eq!(
        of_label(&text, "Sbjct"),
        ["Sbjct  71  TACGTAACGTACG  59", "Sbjct  58  TACGTACG  51"]
    );
    const OPEN: &str = "<font color=\"#000000\">";
    const CLOSE: &str = "</font>";
    let html = rows(Some(&masks));
    assert_eq!(
        of_label(&html, "Query"),
        [
            format!("Query  11  {OPEN}acgta{CLOSE}CGTACG{OPEN}ta{CLOSE}  23"),
            format!("Query  24  {OPEN}cgt{CLOSE}AC{OPEN}gta{CLOSE}  31"),
        ]
    );
    // The spans are all that `-html` adds.
    assert_eq!(html.replace(OPEN, "").replace(CLOSE, ""), text);
}

// Line PS item PS7c (review B3): the HSP whose values the description table and `-sorthits`'
// identity show is the first that raises the highest bit score from 0 (`GetSeqAlignSetCalcParams`):
// a first HSP of a NaN or negative bit score does not hide a later one above 0, and a subject
// without one shows 0.0 and 0.0 and an identity of 0 over 1.
#[test]
fn the_shown_hsp_raises_the_highest_bit_score_from_zero() {
    let hit = |bit_score: f64, num_ident: usize| {
        PairwiseHit::from(Hit {
            bit_score,
            num_ident,
            ..make_hit()
        })
    };
    let (nan, negative, five, five_again) =
        (hit(f64::NAN, 1), hit(-1.0, 2), hit(5.0, 3), hit(5.0, 4));
    let shown = |hits: &[&PairwiseHit]| shown_hsp(hits).map(|hit| hit.hit.num_ident);
    assert_eq!(shown(&[&nan, &five]), Some(3));
    assert_eq!(shown(&[&negative, &five, &five_again]), Some(3));
    assert_eq!(shown(&[&nan, &negative]), None);
    assert_eq!(table_scores(shown_hsp(&[&nan, &negative])), (0.0, 0.0));
    assert_eq!(table_scores(shown_hsp(&[&nan, &five])), (5.0, 1e-50));
}

// Review R2 finding 4: with `-html` and a skipped database heading, a later part of a subject
// (`LOSAT_X_PAIRWISEPAR`) that opens with class N HSPs must write their `alignment skipped` lines
// before retrying the heading and placing its HTML posts at the part's first non-class-N HSP; a
// later part holding only class N HSPs must place no heading posts at all.
#[test]
fn later_part_html_posts_wait_for_first_shown_hsp_with_class_n() {
    use crate::report::defline::SourceTaxname;
    use crate::report::html_ids::{HtmlPost, HtmlReport};
    use crate::report::query_warnings::ReportPlace;

    let bad_source = SourceTaxname::Named(Arc::from(&b"Bad \x81 name"[..]))
        .of_stored(|| b"BL_ORD_ID:0".to_vec());
    let links = Arc::new(html_links_with(None));
    let report = HtmlReport::new(&links, [crate::seqdb::Oid::of_unrestricted(0)]);

    let make = |left_of_record: bool| {
        let mut hit = PairwiseHit::from(make_hit());
        hit.subject_length = Some(100);
        hit.edge = if left_of_record {
            PairwiseEdge::QueryLeftOfRecord
        } else {
            PairwiseEdge::Normal
        };
        hit
    };
    // 0: shown (starts heading, skipped + 1 InitConfig post)
    // 1: class N (skipped, no post)
    // 2: class N (skipped, no post)
    // 3: shown (retries heading, skipped + 1 InitConfig post)
    // 4: class N (skipped, no post)
    // 5: class N (skipped, no post)
    let owned = [
        make(false),
        make(true),
        make(true),
        make(false),
        make(true),
        make(true),
    ];
    let hits: Vec<&PairwiseHit> = owned.iter().collect();
    let indices: Vec<HspIndex> = (0..hits.len()).collect();

    let run_parts = |parts: &[std::ops::Range<usize>]| -> (Vec<u8>, Vec<(usize, HtmlPost)>) {
        let mut out = Vec::new();
        let mut placed = Vec::new();
        let mut display = AlignmentDisplay::new();
        for part in parts {
            let posts = HeadingPosts::default();
            let mut at = |place: ReportPlace, writer: &mut Vec<u8>| -> io::Result<()> {
                if let ReportPlace::Html(post) = place {
                    placed.push((writer.len(), post));
                }
                Ok(())
            };
            let mut hook = crate::report::query_warnings::ReportHooks::new(&mut at, false);
            write_subject_alignments_part(
                &mut out,
                None,
                &|_| SubjectHeading::Database(DatabaseHeading::Title(&[], &bad_source)),
                false,
                (&[], Some(&[0])),
                AlignIds::NONE,
                (&hits, &indices),
                part.clone(),
                Some((&report, &posts)),
                (&mut display, |a, b| a.0 == b.0),
                &mut hook,
                |writer, _, _| writer.write_all(b"<hsp>\n"),
            )
            .unwrap();
        }
        (out, placed)
    };

    let (serial_out, serial_posts) = run_parts(&[0..6]);
    // Part 0..1 has first_shown; part 1..4 opens with 2 class N HSPs before shown idx 3;
    // part 4..6 has ONLY class N HSPs (must emit no posts).
    let (split_out, split_posts) = run_parts(&[0..1, 1..4, 4..6]);
    assert_eq!(split_out, serial_out);
    assert_eq!(split_posts, serial_posts);
    // Exactly two InitConfig posts: before idx 0 (byte 0) and before idx 3 (after 3 lines).
    assert_eq!(split_posts.len(), 2);
    assert_eq!(split_posts[0].0, 0);
    assert!(split_posts[1].0 > 0);
    let prefix = std::str::from_utf8(&split_out[..split_posts[1].0]).unwrap();
    assert_eq!(prefix.lines().count(), 3);
}

/// The `Gaps =` of an HSP's header, the tables' counts and the library's `HspRecord` count the
/// columns inside the query row's aligned range (`PairwiseHit::query_range_lengths`, NCBI's
/// `x_GetNumGaps` and `GetAlignLengths`): a Smith-Waterman alignment's end gaps in the query's
/// row are left out, the subject row's and an X-drop script's inner gaps stay.
#[test]
fn header_gaps_leave_out_the_query_rows_end_gaps() {
    use crate::common::GapEditOp::{Del, Ins, Sub};
    use crate::report::serial::seqalign::AlignLengths;
    let counts = |length: usize, gapopen: usize, ops: Vec<crate::common::GapEditOp>| {
        let AlignLengths {
            length,
            gaps,
            gap_opens,
        } = PairwiseHit::from(Hit {
            length,
            mismatch: 5,
            gapopen,
            gap_info: Some(ops),
            ..make_hit()
        })
        .query_range_lengths(0);
        (length, gaps, gap_opens)
    };
    // 95 identities and 5 mismatches in each: the rest of `length` are gap columns.
    assert_eq!(counts(195, 1, vec![Del(95), Sub(100)]), (100, 0, 0));
    assert_eq!(
        counts(105, 2, vec![Sub(60), Ins(2), Sub(40), Del(3)]),
        (102, 2, 1)
    );
    assert_eq!(counts(104, 1, vec![Ins(4), Sub(100)]), (104, 4, 1));
    assert_eq!(counts(103, 1, vec![Sub(50), Del(3), Sub(50)]), (103, 3, 1));
    let plain = PairwiseHit::from(make_hit());
    assert_eq!(plain.query_range_lengths(0).gaps, 0);
    assert_eq!(plain.query_range_lengths(0).length, plain.hit.length);
}

/// A crafted BLASTP archive's HSP with a negative raw score and a segment without letters in
/// either row ([Sub20, both-gap 5, Sub20]): blast_formatter puts that segment's columns back
/// (`put_back`), and its header counts them as for any score; the `raw_score < 0` rule takes off
/// only columns past the edit script and those, the trailing segment of a remapped `-subject`
/// PHI-BLAST HSP (`AlignLengths::within_query_range_for_score`, `put_back` 0 for a search).
#[test]
fn a_negative_score_keeps_the_columns_put_back() {
    use crate::common::GapEditOp::Sub;
    use crate::report::serial::seqalign::AlignLengths;
    let hit = PairwiseHit {
        gaps: Some(10),
        ..PairwiseHit::from(Hit {
            length: 45,
            gapopen: 2,
            raw_score: -204,
            gap_info: Some(vec![Sub(20), Sub(20)]),
            ..make_hit()
        })
    };
    let counts = |put_back: usize| {
        let AlignLengths {
            length,
            gaps,
            gap_opens,
        } = hit.query_range_lengths(put_back);
        (length, gaps, gap_opens)
    };
    assert_eq!(counts(5), (45, 10, 2));
    assert_eq!(hit.header_gaps(false, 5), 10);
    // Outfmt 0's segments of the edit script, to which the writer puts the both-gap one back.
    let mut segments = crate::report::serial::seqalign::Segments::default();
    blastp_row_segments(&hit.hit, 5, &mut segments);
    assert_eq!(segments.lens(), [20, 20]);
    // A search's HSP of these counts: its 5 columns past the edit script are the trailing segment.
    assert_eq!(counts(0), (40, 5, 1));
    let mut segments = crate::report::serial::seqalign::Segments::default();
    blastp_row_segments(&hit.hit, 0, &mut segments);
    assert_eq!(segments.lens(), [20, 20, 5]);
}

#[test]
fn tblastn_nullb_skip_split_parts_match_serial_for_record_and_database_html() {
    use crate::report::html_ids::{HtmlPost, HtmlReport};
    use crate::report::query_warnings::ReportPlace;

    let links = Arc::new(html_links_with(None));
    let db_report = HtmlReport::new(&links, [crate::seqdb::Oid::of_unrestricted(0)]);
    let subj_report = HtmlReport::new(&links, []);

    let make = |edge: PairwiseEdge| {
        let mut hit = PairwiseHit::from(make_hit());
        hit.subject_length = Some(59);
        hit.edge = edge;
        hit
    };
    // 0: skipped (NullbSkipTranslate)
    // 1: shown (emits heading once)
    // 2: skipped (NullbSkipTranslate)
    // 3: shown (no duplicate heading)
    let owned = [
        make(PairwiseEdge::NullbSkipTranslate),
        make(PairwiseEdge::Normal),
        make(PairwiseEdge::NullbSkipTranslate),
        make(PairwiseEdge::Normal),
    ];
    let hits: Vec<&PairwiseHit> = owned.iter().collect();
    let indices: Vec<HspIndex> = (0..hits.len()).collect();

    let run_parts = |report: &HtmlReport,
                     parts: &[std::ops::Range<usize>],
                     is_db: bool|
     -> (Vec<u8>, Vec<(usize, HtmlPost)>) {
        let source = crate::report::defline::SourceTaxname::default();
        let mut out = Vec::new();
        let mut placed = Vec::new();
        let mut display = AlignmentDisplay::new();
        for part in parts {
            let posts = HeadingPosts::default();
            let mut at = |place: ReportPlace, writer: &mut Vec<u8>| -> io::Result<()> {
                if let ReportPlace::Html(post) = place {
                    placed.push((writer.len(), post));
                }
                Ok(())
            };
            let mut hook = crate::report::query_warnings::ReportHooks::new(&mut at, false);
            if is_db {
                write_subject_alignments_part(
                    &mut out,
                    None,
                    &|_| SubjectHeading::Database(DatabaseHeading::Title(b"a0_r2", &source)),
                    false,
                    (&[], Some(&[0])),
                    AlignIds::NONE,
                    (&hits, &indices),
                    part.clone(),
                    Some((report, &posts)),
                    (&mut display, |a, b| a.0 == b.0),
                    &mut hook,
                    |writer, _, _| writer.write_all(b"<hsp>\n"),
                )
                .unwrap();
            } else {
                write_subject_alignments_part(
                    &mut out,
                    None,
                    &|_| SubjectHeading::Record(RecordTitle::of(b"a0_r2", &[], 0)),
                    false,
                    (&[], None),
                    AlignIds::NONE,
                    (&hits, &indices),
                    part.clone(),
                    Some((report, &posts)),
                    (&mut display, |a, b| a.0 == b.0),
                    &mut hook,
                    |writer, _, _| writer.write_all(b"<hsp>\n"),
                )
                .unwrap();
            }
        }
        (out, placed)
    };

    // Record (-subject) heading across split parts (including -html):
    let (rec_serial, rec_posts_s) = run_parts(&subj_report, &[0..4], false);
    let (rec_split, rec_posts_p) = run_parts(&subj_report, &[0..1, 1..2, 2..4], false);
    assert_eq!(rec_split, rec_serial);
    assert_eq!(rec_posts_p, rec_posts_s);
    let rec_str = std::str::from_utf8(&rec_serial).unwrap();
    assert_eq!(rec_str.matches("alignment skipped").count(), 2);
    assert_eq!(rec_str.matches("<a name=Subject_1></a>").count(), 1);
    assert_eq!(rec_str.matches("<hsp>").count(), 2);

    // Database (-db) heading across split parts (including -html):
    let (db_serial, db_posts_s) = run_parts(&db_report, &[0..4], true);
    let (db_split, db_posts_p) = run_parts(&db_report, &[0..1, 1..2, 2..4], true);
    assert_eq!(db_split, db_serial);
    assert_eq!(db_posts_p, db_posts_s);
    let db_str = std::str::from_utf8(&db_serial).unwrap();
    assert_eq!(db_str.matches("BL_ORD_ID:0").count(), 3);
    assert_eq!(db_str.matches("alignment skipped").count(), 2);
    assert_eq!(db_str.matches("<a name=BL_ORD_ID:0></a>").count(), 1);
    assert_eq!(db_str.matches("<hsp>").count(), 2);
}

// Line WQA item D63-sh1-retry (showalign.cpp:1941-1984): a heading that throws sets no
// `previousId`, so the next HSP of the hit tries its own subject's heading. In a hit of two
// `-subject` records whose ids `Match`, the HSPs of the first, whose title NCBI cannot decode,
// write NCBI's line in place of their alignments, and the second's first HSP makes its own heading,
// under which its HSPs follow (the line with the first's id for every HSP before the fix). Every
// split of the hit's HSPs into parts writes the same bytes (the display carried from part to part).
#[test]
fn after_a_heading_that_throws_the_next_subject_s_hsp_tries_its_own_heading() {
    let titles: [&[u8]; 2] = [b"two \x81", b"one"];
    let owned: Vec<PairwiseHit> = [0, 0, 1, 1]
        .into_iter()
        .map(|s_idx| {
            let mut hit = PairwiseHit::from(make_hit());
            hit.hit.s_idx = s_idx;
            hit.subject_length = Some(59);
            hit
        })
        .collect();
    let hits: Vec<&PairwiseHit> = owned.iter().collect();
    let indices: Vec<HspIndex> = (0..hits.len()).collect();
    let heading_of =
        |s_idx: u32| SubjectHeading::Record(RecordTitle::of(titles[s_idx as usize], &[], s_idx));
    let run_parts = |parts: &[std::ops::Range<usize>]| -> Vec<u8> {
        let mut out = Vec::new();
        let mut display = AlignmentDisplay::new();
        for part in parts {
            let mut at = |_: crate::report::query_warnings::ReportPlace,
                          _: &mut Vec<u8>|
             -> io::Result<()> { Ok(()) };
            let mut hook = crate::report::query_warnings::ReportHooks::new(&mut at, false);
            write_subject_alignments_part(
                &mut out,
                None,
                &heading_of,
                true,
                (&[], None),
                AlignIds::NONE,
                (&hits, &indices),
                part.clone(),
                None,
                (&mut display, |_, _| true),
                &mut hook,
                |writer, _, hsp_index| writeln!(writer, "<hsp {hsp_index}>"),
            )
            .unwrap();
        }
        out
    };
    let skipped = "Sequence with id Subject_1 no longer exists in database...alignment skipped\n";
    let serial = run_parts(&[0..4]);
    assert_eq!(
        String::from_utf8_lossy(&serial),
        format!("{skipped}{skipped}> one\nLength=59\n\n<hsp 2>\n<hsp 3>\n")
    );
    for split in 1..4 {
        assert_eq!(run_parts(&[0..split, split..4]), serial, "split at {split}");
    }
}

// Review r4 of line WQA D63-sh1, M1 (showalign.cpp:1976-1981): an HSP skipped before the display
// (`PairwiseHit::skips_pairwise_hsp`) writes NCBI's line with the id of its own Seq-align's
// subject. In a hit of two `-subject` records whose ids `Match`, where the report holds no
// Seq-align ids (a search, `AlignIds::NONE`), the second record's skipped HSP names that record
// (`Subject_2`), not the hit's heading subject (`Subject_1`, before the fix), under a heading and,
// where the hit continues the one shown before it, without one.
#[test]
fn a_skipped_hsp_of_a_joined_hit_names_its_own_subject() {
    let owned: Vec<PairwiseHit> = [0, 1]
        .into_iter()
        .map(|s_idx| {
            let mut hit = PairwiseHit::from(make_hit());
            hit.hit.s_idx = s_idx;
            hit.subject_length = Some(59);
            if s_idx == 1 {
                hit.edge = PairwiseEdge::NullbSkipTranslate;
            }
            hit
        })
        .collect();
    let hits: Vec<&PairwiseHit> = owned.iter().collect();
    let indices: Vec<HspIndex> = (0..hits.len()).collect();
    let skipped = "Sequence with id Subject_2 no longer exists in database...alignment skipped\n";
    let titles: [&[u8]; 2] = [b"one", b"two"];
    let heading_of =
        |s_idx: u32| SubjectHeading::Record(RecordTitle::of(titles[s_idx as usize], &[], s_idx));
    let write = |mut display: AlignmentDisplay<HspOfSubject>| {
        let mut out = Vec::new();
        write_subject_alignments_part(
            &mut out,
            None,
            &heading_of,
            true,
            (&[], None),
            AlignIds::NONE,
            (&hits, &indices),
            0..2,
            None,
            (&mut display, |_, _| true),
            &mut crate::report::query_warnings::ReportHooks::new(
                &mut crate::report::query_warnings::no_places,
                false,
            ),
            |writer, _, hsp_index| writeln!(writer, "<hsp {hsp_index}>"),
        )
        .unwrap();
        String::from_utf8(out).unwrap()
    };
    let mut display = AlignmentDisplay::new();
    assert_eq!(
        write(display),
        format!("> one\nLength=59\n\n<hsp 0>\n{skipped}")
    );
    display.take((0, 7), false, HeadingStarts::Once);
    assert_eq!(write(display), format!("<hsp 0>\n{skipped}"));
}

// L4 of review R-2271g (line WQA, D63-sh1): the headings that the observer gets where a subject's
// load throws. An HSP shown without a heading after it, in the same hit or in a later one, stands
// under the heading of the HSP shown last, which is marked again with that HSP; the subject that
// cannot be shown has one empty heading, also where its id `Match`es that of the HSP shown last.
// An HSP skipped before its heading (BLASTN class N) has an empty one too (L1 of review R-2271h),
// and its subject's own heading is marked at the HSP that starts it.
#[test]
fn a_heading_above_an_hsp_after_a_load_that_throws_is_marked_again() {
    use crate::api::local_blast::{FormatObserver, FormatProbe};
    #[derive(Default)]
    struct Events(Vec<(&'static str, HspIndex)>);
    impl FormatObserver for Events {
        fn hsp_begin(&mut self, _: usize, _: HspIndex) {}
        fn hsp_end(&mut self, _: usize, hsp: HspIndex) {
            self.0.push(("hsp", hsp));
        }
        fn subject_begin(&mut self, _: usize, _: HspIndex) {}
        fn subject_end(&mut self, _: usize, first_hsp: HspIndex) {
            self.0.push(("heading", first_hsp));
        }
    }
    // `CLASS_N`: an HSP of subject 2 that is skipped before its heading.
    const CLASS_N: u32 = 3;
    let make = |s_idx: u32| {
        let mut hit = PairwiseHit::from(make_hit());
        hit.hit.s_idx = s_idx;
        if s_idx == CLASS_N {
            hit.hit.s_idx = 2;
            hit.edge = PairwiseEdge::QueryLeftOfRecord;
        }
        hit.subject_length = Some(59);
        hit
    };
    let titles: [&[u8]; 3] = [b"one", b"", b"three"];
    let heading_of = |s_idx: u32| match s_idx {
        1 => SubjectHeading::Database(DatabaseHeading::Skipped(b"two")),
        _ => SubjectHeading::Record(RecordTitle::of(titles[s_idx as usize], &[], s_idx)),
    };
    // The subjects of the query's hits; every id matches every other.
    let events = |subjects: &[&[u32]]| {
        let (mut out, mut events) = (Vec::new(), Events::default());
        let (mut display, mut first) = (AlignmentDisplay::new(), 0);
        for hit in subjects {
            let owned: Vec<PairwiseHit> = hit.iter().map(|&s_idx| make(s_idx)).collect();
            let hits: Vec<&PairwiseHit> = owned.iter().collect();
            let indices: Vec<HspIndex> = (first..first + hits.len()).collect();
            first += hits.len();
            write_subject_alignments_part(
                &mut out,
                Some(&mut FormatProbe::new(&mut events, 0)),
                &heading_of,
                true,
                (&[], None),
                AlignIds::NONE,
                (&hits, &indices),
                0..hits.len(),
                None,
                (&mut display, |_, _| true),
                &mut crate::report::query_warnings::ReportHooks::new(
                    &mut crate::report::query_warnings::no_places,
                    false,
                ),
                |writer, _, hsp_index| writeln!(writer, "<hsp {hsp_index}>"),
            )
            .unwrap();
        }
        let line = |id: &str| {
            format!("Sequence with id {id} no longer exists in database...alignment skipped\n")
        };
        let (mut expected, mut shown) = (String::new(), false);
        for (hsp, s_idx) in subjects.concat().into_iter().enumerate() {
            match s_idx {
                1 => expected.push_str(&line("two")),
                CLASS_N => expected.push_str(&line("Subject_3")),
                _ => {
                    if !std::mem::replace(&mut shown, true) {
                        let title = String::from_utf8_lossy(titles[s_idx as usize]);
                        expected.push_str(&format!("> {title}\nLength=59\n\n"));
                    }
                    expected.push_str(&format!("<hsp {hsp}>\n"));
                }
            }
        }
        assert_eq!(String::from_utf8(out).unwrap(), expected);
        events.0
    };
    let one_hit = [
        ("heading", 0),
        ("hsp", 0),
        ("heading", 1),
        ("hsp", 1),
        ("hsp", 2),
        ("heading", 0),
        ("hsp", 3),
        ("hsp", 4),
    ];
    assert_eq!(events(&[&[0, 1, 1, 2, 0]]), one_hit);
    assert_eq!(events(&[&[0], &[1, 1], &[2, 0]]), one_hit);
    assert_eq!(
        events(&[&[CLASS_N, CLASS_N, 2, CLASS_N, 2]]),
        [
            ("heading", 0),
            ("hsp", 0),
            ("hsp", 1),
            ("heading", 2),
            ("hsp", 2),
            ("heading", 3),
            ("hsp", 3),
            ("heading", 2),
            ("hsp", 4),
        ]
    );
    assert_eq!(
        events(&[&[0], &[1, CLASS_N, 1, 2]]),
        [
            ("heading", 0),
            ("hsp", 0),
            ("heading", 1),
            ("hsp", 1),
            ("heading", 2),
            ("hsp", 2),
            ("heading", 3),
            ("hsp", 3),
            ("heading", 0),
            ("hsp", 4),
        ]
    );
}

// NCBI BLAST+ 2.17.0 tblastn -in_pssm of the molecule `other` -db d63pv/nv6 -sorthits 2 and
// psiblast -in_pssm of it -subject d63pv/pdb.faa (rows db.d63pv.tblastn.oth_s2,
// db.d63pv.psiblast.oth_pdb): where the query cannot be read, the line in place of each HSP of
// a hit of two sequences whose ids match names that HSP's own sequence (oth_s2: `1ABC` x 5, then
// `1ABC_A` x 5; oth_pdb: `1ABC_A` x 5, then `1ABC` x 5), as the catch writes the subject id of
// each Seq-align (showalign.cpp:1976-1981).
#[test]
fn an_unreadable_query_s_line_names_each_hsp_s_own_subject_in_a_joined_hit() {
    let owned: Vec<PairwiseHit> = [0, 0, 1, 1]
        .into_iter()
        .map(|s_idx| {
            let mut hit = PairwiseHit::from(make_hit());
            hit.hit.s_idx = s_idx;
            hit.subject_length = Some(59);
            hit
        })
        .collect();
    let hits: Vec<&PairwiseHit> = owned.iter().collect();
    let indices: Vec<HspIndex> = (0..hits.len()).collect();
    let line = |id: &str| {
        format!("Sequence with id {id} no longer exists in database...alignment skipped\n")
    };
    for (query, [first, second]) in [
        (UnreadableQuery::default(), ["Subject_1", "Subject_2"]),
        (
            UnreadableQuery {
                oids: Some(Arc::from([45_u32, 481])),
                program: "PSIBLAST".into(),
            },
            ["BL_ORD_ID:45", "BL_ORD_ID:481"],
        ),
    ] {
        let expected = [first, first, second, second].map(line).concat();
        for parts in [
            vec![0..4],
            vec![0..1, 1..4],
            vec![0..2, 2..4],
            vec![0..3, 3..4],
        ] {
            let mut out = Vec::new();
            for part in parts {
                query
                    .write_part(
                        &mut out,
                        None,
                        true,
                        (AlignIds::NONE, &[]),
                        (&hits, &indices),
                        part,
                        &mut crate::report::query_warnings::ReportHooks::new(
                            &mut crate::report::query_warnings::no_places,
                            false,
                        ),
                    )
                    .unwrap();
            }
            assert_eq!(String::from_utf8_lossy(&out), expected);
        }
    }
}

/// The heading of a Bioseq `lcl|Subject_1`, shown by its title, under the list of its hit
/// (`ParsedSubject::under_hit_lists`): its line where the list keeps it, else `Length=` alone, also
/// where an HSP before it is skipped, and with `-html`, which then makes no link.
#[test]
fn the_heading_of_a_subject_n_record_asks_the_hits_list() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::db_subject::ParsedSubject;
    use crate::report::html_ids::HtmlReport;
    use crate::report::x_pairwise_par::HeadingStarts;
    use crate::seqid::{model::ObjectId, ParsedSeqId};
    let id = ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()));
    let record = ParsedSubject::of_record(
        &BelievedIds::new(
            vec![id],
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        ),
        b"s1 subject one",
    );
    assert!(record.shown_as_record());
    let links = Arc::new(html_links_with(None));
    let report = HtmlReport::new(&links, []);
    let make = |edge| {
        let mut hit = PairwiseHit::from(make_hit());
        hit.subject_length = Some(59);
        hit.edge = edge;
        hit
    };
    let (skipped, shown) = (
        make(PairwiseEdge::NullbSkipTranslate),
        make(PairwiseEdge::Normal),
    );
    let written = |list: &[&[u8]], hits: &[&PairwiseHit], html: bool| {
        let parsed = [Some(Arc::new(record.under_hit_lists(list, &[])))];
        let starts = |throws| {
            SubjectHeading::Record(RecordTitle::of(b"s1 subject one", &parsed, 0))
                .starts(false, throws)
        };
        let subject = parsed[0].as_ref().unwrap();
        let headed = subject.heading_shown(true);
        assert!(matches!(starts(false), HeadingStarts::Once));
        assert_eq!(matches!(starts(true), HeadingStarts::EachAlignment), headed);
        // The heading of a subject with other ids counts by the same rule.
        for every_line in [false, true] {
            let starts = |throws| {
                SubjectHeading::Database(DatabaseHeading::Parsed(subject, every_line))
                    .starts(false, throws)
            };
            assert!(matches!(starts(false), HeadingStarts::Once));
            assert_eq!(matches!(starts(true), HeadingStarts::EachAlignment), headed);
        }
        let posts = HeadingPosts::default();
        let html = html.then_some((&report, &posts));
        let mut out = Vec::new();
        write_subject_alignments_part(
            &mut out,
            None,
            &|s_idx| SubjectHeading::Record(RecordTitle::of(b"s1 subject one", &parsed, s_idx)),
            false,
            (&parsed, None),
            AlignIds::NONE,
            (hits, &[0, 1][..hits.len()]),
            0..hits.len(),
            html,
            (&mut AlignmentDisplay::new(), |a, b| a.0 == b.0),
            &mut crate::report::query_warnings::ReportHooks::new(
                &mut crate::report::query_warnings::no_places,
                false,
            ),
            |writer, _, _| writer.write_all(b"<hsp>\n"),
        )
        .unwrap();
        String::from_utf8(out).unwrap()
    };
    let named: [&[u8]; 1] = [b"seqid:Subject_1"];
    let unnamed: [&[u8]; 1] = [b"seqid:XP_000999.1"];
    for html in [false, true] {
        let line = if html {
            "><a name=Subject_1></a> s1 subject one\n"
        } else {
            "> s1 subject one\n"
        };
        for hits in [vec![&shown], vec![&skipped, &shown]] {
            let without = "Length=59\n\n<hsp>\n";
            let with = format!("{line}{without}");
            assert!(written(&[], &hits, html).ends_with(&with));
            assert!(written(&named, &hits, html).ends_with(&with));
            let dropped = written(&unnamed, &hits, html);
            assert!(dropped.ends_with(without), "{dropped}");
            assert!(!dropped.contains("subject one"), "{dropped}");
            assert!(!dropped.contains("<a "), "{dropped}");
        }
    }
}

#[test]
fn tblastn_nullb_empty_subject_row_html_preprocess_and_id_texts() {
    use crate::report::x_pairwise_par::{QueryGroup, QuerySections};

    assert_eq!(std::mem::size_of::<PairwiseEdge>(), 1);
    assert_eq!(
        subject_alignment_id_texts(&[], Some(&[7]), 0),
        [b"BL_ORD_ID:7".to_vec(), b"BL_ORD_ID:7".to_vec()]
    );
    assert_eq!(
        subject_alignment_id_texts(&[], None, 0),
        [b"Subject_1".to_vec(), b"Subject_1".to_vec()]
    );

    let check = |view: PairwiseView, left: bool| -> io::Result<()> {
        let mut hit = PairwiseHit::from(make_hit());
        hit.edge = PairwiseEdge::NullbEmptySubjectRow { left };
        let queries = [BlastpPairwiseQuery {
            query_name: Vec::new(),
            query_length: 30,
            ungapped_karlin: Default::default(),
            effective_search_space: 0,
            valid: true,
            batch_skipped: false,
        }];
        let query_titles = [Arc::<[u8]>::from(&b"q"[..])];
        let subject_titles = [Arc::<[u8]>::from(&b"s"[..])];
        let report = BlastpPairwiseReport {
            version: String::new(),
            database_name: Vec::new(),
            database_num_sequences: 1,
            database_total_letters: 57,
            matrix_name: None,
            gap_open: 11,
            gap_extend: 1,
            word_threshold: 1.0,
            window_size: 0,
            gapped_karlin: Default::default(),
            gumbel: None,
            gapped: true,
            show_linked_set_size: false,
            num_descriptions: 0,
            num_alignments: 1,
            ancillary: None,
        };
        let config = PairwiseConfig {
            view,
            ..Default::default()
        };
        let loads = crate::report::db_subject::HitLoads::default();
        let oids = [0u32];
        let sections = TblastnSections {
            config: &config,
            queries: &queries,
            query_titles: &query_titles,
            query_validity: &[true],
            query_batch_skipped: &[false],
            parsed_subjects: &[],
            found: FoundRecords::default(),
            subject_sources: &[],
            report: &report,
            database: None,
            anchored: None,
            row_masks: HtmlRowMasks::new(None, 0),
            loads: &loads,
            subject_oids: Some(&oids),
            has_nullb_denseg_edge: true,
        };
        let group = QueryGroup::for_sections(
            &[(0, &hit)],
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(
                &subject_titles,
            )),
            &sections,
        )
        .unwrap();
        let mut out = Vec::new();
        sections.subject_densegs(&mut out, &group, HitKey::of_subject(0))
    };

    // Outfmt 0 `-html` (`!merges_alignments`): throws alnmap.cpp:753 (left=false) or :732 (left=true).
    let err_right = check(PairwiseView::Pairwise, false).unwrap_err();
    let exc_right = crate::ncbi_exception::NcbiException::of_io_error(&err_right).unwrap();
    assert_eq!(exc_right.site().line, 753);
    assert!(exc_right
        .to_string()
        .contains("Alignment row stop: Invalid Dense-seg: Row 1 contains gaps only."));

    let err_left = check(PairwiseView::Pairwise, true).unwrap_err();
    let exc_left = crate::ncbi_exception::NcbiException::of_io_error(&err_left).unwrap();
    assert_eq!(exc_left.site().line, 732);
    assert!(exc_left
        .to_string()
        .contains("Alignment row start: Invalid Dense-seg: Row 1 contains gaps only."));

    // Outfmt 1-4 (`merges_alignments`): `CreateDensegFromStdseg` succeeds without reading row 1's start.
    check(
        PairwiseView::QueryAnchored {
            identity: true,
            anchored: true,
        },
        false,
    )
    .unwrap();
    check(
        PairwiseView::QueryAnchored {
            identity: true,
            anchored: true,
        },
        true,
    )
    .unwrap();
}

/// A database report that blast_formatter could not convert (`PairwiseConfig::unconverted`, so
/// every program's `-html` Dense-segs read the subjects' Seq-id texts,
/// `QuerySections::alignment_id_texts`) whose subject 0 has the parsed id `gb|AB000001.1|` and
/// whose subject 1 (OID 9) none: the texts of both as NCBI's Seq-align ids give them
/// (`IdTextsDatabase::check`). Also `psiblast_round`'s test.
pub(super) struct IdTextsDatabase {
    pub(super) config: PairwiseConfig,
    pub(super) report: BlastpPairwiseReport,
    pub(super) database: PairwiseDatabase,
    pub(super) parsed: Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>>,
    pub(super) oids: [u32; 2],
    pub(super) loads: crate::report::db_subject::HitLoads,
}

impl IdTextsDatabase {
    pub(super) fn new() -> Self {
        let exception = crate::ncbi_exception::NcbiException::new(
            crate::ncbi_exception::ThrowSite::generated("eTest"),
            "unconverted",
        );
        let accession = crate::seqid::model::TextseqId {
            accession: Some(b"AB000001".to_vec()),
            version: Some(1),
            ..Default::default()
        };
        IdTextsDatabase {
            config: PairwiseConfig {
                unconverted: Some(Box::new(exception)),
                ..Default::default()
            },
            report: BlastpPairwiseReport {
                version: String::new(),
                database_name: Vec::new(),
                database_num_sequences: 2,
                database_total_letters: 600,
                matrix_name: Some("BLOSUM62".into()),
                gap_open: 11,
                gap_extend: 1,
                word_threshold: 11.0,
                window_size: 40,
                gapped_karlin: Default::default(),
                gumbel: None,
                gapped: true,
                show_linked_set_size: false,
                num_descriptions: 500,
                num_alignments: 250,
                ancillary: None,
            },
            database: PairwiseDatabase::new(Vec::new()),
            parsed: vec![
                Some(Arc::new(
                    crate::report::db_subject::ParsedSubject::no_bioseq(
                        crate::seqid::ParsedSeqId::Genbank(accession),
                    ),
                )),
                None,
            ],
            oids: [5, 9],
            loads: crate::report::db_subject::HitLoads::default(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2145-2154
    /// `GetSeqIdString` without and with the version of each subject's Seq-align id: the parsed
    /// `AB000001` and `AB000001.1`, the general id `BL_ORD_ID:9` (no version) of the sequence
    /// without parsed Seq-ids.
    pub(super) fn check(
        &self,
        program: &str,
        sections: &impl crate::report::x_pairwise_par::QuerySections,
    ) {
        let texts = |a: &[u8], b: &[u8]| Some([a.to_vec(), b.to_vec()]);
        assert_eq!(
            sections.alignment_id_texts(0),
            texts(b"AB000001", b"AB000001.1"),
            "{program}"
        );
        assert_eq!(
            sections.alignment_id_texts(1),
            texts(b"BL_ORD_ID:9", b"BL_ORD_ID:9"),
            "{program}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4590-4610
// The `-html` Dense-segs of an unconverted blast_formatter report pass over a subject by its
// Seq-align id's texts (`html_links_densegs`): every program reads them of the database's
// subjects as BLASTN and TBLASTN do, a sequence without parsed Seq-ids `BL_ORD_ID:<oid>` (not
// `Subject_N`) and, for BLASTX, a parsed one its parsed id (BLASTX had read the `-subject`
// records, none in a `-db` report). PSIBLAST's round: `psiblast_round`'s test. Line WQA D64-x5t.
#[test]
fn blastp_tblastx_blastx_id_texts_name_database_subjects_by_their_seq_align_ids() {
    let fixture = IdTextsDatabase::new();
    let IdTextsDatabase {
        config,
        report,
        database,
        parsed,
        oids,
        loads,
    } = &fixture;
    fixture.check(
        "blastp",
        &BlastpSections {
            config,
            queries: &[],
            query_titles: &[],
            report,
            query_gapped_k: None,
            database: Some(database),
            parsed_subjects: parsed,
            subject_sources: &[],
            subject_oids: Some(oids),
            anchored: None,
            row_masks: HtmlRowMasks::new(None, 0),
            loads,
            found: FoundRecords::default(),
        },
    );
    let tblastx_report = TblastxPairwiseReport {
        database_name: Vec::new(),
        database_num_sequences: 2,
        database_total_letters: 600,
        matrix_name: Some("BLOSUM62".into()),
        word_threshold: 13.0,
        window_size: 40,
        num_descriptions: 500,
        num_alignments: 250,
        unsearched: Vec::new(),
        epilog: false,
        parsed_subjects: parsed.clone(),
        subject_sources: Vec::new(),
        subject_oids: Some(Arc::from(&oids[..])),
        sum_stats: true,
    };
    fixture.check(
        "tblastx",
        &TblastxSections {
            config,
            queries: &[],
            report: &tblastx_report,
            database: Some(database),
            found: FoundRecords::default(),
            anchored: None,
            row_masks: HtmlRowMasks::new(None, 0),
            loads,
        },
    );
    let options = BlastxPairwiseOptions {
        word_threshold: 12.0,
        gapped: true,
        sum_stats: false,
        num_descriptions: 500,
        num_alignments: 250,
        subject_mapper: false,
    };
    let titles: [Arc<[u8]>; 2] = [Arc::from(&b"t0"[..]), Arc::from(&b"t1"[..])];
    fixture.check(
        "blastx",
        &BlastxSections {
            config,
            options: &options,
            queries: &[],
            subject_labels: &[],
            report,
            query_gapped_k: None,
            database: Some((
                database,
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
                parsed,
                &[],
                Some(oids),
            )),
            records_parsed: &[],
            record_titles: &[],
            found: FoundRecords::default(),
            anchored: None,
            row_masks: HtmlRowMasks::new(None, 0),
            loads,
        },
    );
}

// Review 1 of line DBID hr-2b, H-1 (probe `R/ad41/hr2br/bin/rprobe.py`, `blastp.F4n3.pf.1`): five
// copies of one record (one Bioseq) whose hits X, Z, X, Y, X are cut at three alignments by
// `-num_alignments 3`; the prefetch joined every copy to the first by key (`HitLoads::note_rows`),
// whose hit the section does not show. NCBI's `CAlnMix` still takes the two shown X hits for one
// sequence (rows X, X, Z): the row is the first of that Bioseq that the section shows. A subject
// of its own row keeps it.
#[test]
fn a_cut_copy_s_row_is_the_first_of_its_bioseq_that_the_section_shows() {
    let hits: Vec<PairwiseHit> = [6, 5, 4, 3, 2, 1, 0]
        .into_iter()
        .map(|s_idx| {
            PairwiseHit::from(Hit {
                s_idx,
                ..make_hit()
            })
        })
        .collect();
    let query_hits: Vec<_> = hits.iter().enumerate().collect();
    let titles: Vec<Arc<[u8]>> = (0..7).map(|_| Arc::from(&b"t"[..])).collect();
    let group = crate::report::x_pairwise_par::QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |before, s_idx| matches!((before, s_idx), (6, 5) | (3, 2)),
    )
    .unwrap();
    let loads =
        crate::report::db_subject::HitLoads::with_joined_copies(&[(6, 0), (5, 0), (3, 0), (2, 0)]);
    let aligned = group.aligned(3);
    assert_eq!(aligned, [6, 4, 3]);
    let rows = HitRows {
        group: &group,
        aligned,
        parsed: &[],
        loads: Some((&loads, 0)),
        found: &|_| false,
    };
    let row = |s_idx| rows.row(rows.bioseq(s_idx, s_idx));
    assert_eq!((row(6), row(3), row(4)), (6, 6, 4));
    // A copy shown in another copy's hit: the hit's Bioseq.
    assert_eq!(rows.bioseq(6, 5), rows.bioseq(6, 6));
    // The first copy shown: its row.
    let aligned = group.aligned(5);
    let rows = HitRows { aligned, ..rows };
    assert_eq!(
        [6, 3, 0].map(|s_idx| rows.row(rows.bioseq(s_idx, s_idx))),
        [0, 0, 0]
    );
    let rows = HitRows {
        loads: None,
        ..rows
    };
    assert_eq!((rows.bioseq(6, 6), rows.bioseq(6, 5)), (6, 6));
}

// Line WPUB SORT15 (rows `db.sortjoin.<program>.so.1`, `.m1.sh2.1`): two records of one hit whose
// Seq-align ids NCBI's lookup takes for one sequence (gb|JHT00001.1| and gb|JHT00001|) are two
// Bioseqs where the prefetch loads each id's handle as a blob of its own (`HitLoads::note_rows`
// notes the second's row as its own): NCBI's `CAlnMix` shows the first's rows, then the
// second's. Before the fix every HSP of the hit was in the first's row (the rows of both
// interleaved). Copies of one record (one handle) keep one row, and a hit without loads whose
// subjects have no parsed Seq-ids is one.
#[test]
fn a_record_of_its_own_bioseq_shown_in_another_s_hit_has_its_own_row() {
    let hits: Vec<PairwiseHit> = [0, 0, 1, 1, 2]
        .into_iter()
        .map(|s_idx| {
            PairwiseHit::from(Hit {
                s_idx,
                ..make_hit()
            })
        })
        .collect();
    let query_hits: Vec<_> = hits.iter().enumerate().collect();
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let group = crate::report::x_pairwise_par::QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |before, s_idx| (before, s_idx) == (0, 1),
    )
    .unwrap();
    let aligned = group.aligned(5);
    assert_eq!(aligned, [0, 2]);
    let held = crate::report::db_subject::HitLoads::with_held_rows(&[(1, 1)]);
    let rows = HitRows {
        group: &group,
        aligned,
        parsed: &[],
        loads: Some((&held, 0)),
        found: &|_| false,
    };
    assert_eq!(rows.bioseq(0, 0), 0);
    assert_eq!(rows.bioseq(0, 1), 1);
    assert_eq!(rows.row(rows.bioseq(0, 1)), 1);
    // Copies of one record: the hit's row.
    let copies = crate::report::db_subject::HitLoads::with_joined_copies(&[(1, 0)]);
    let rows = HitRows {
        loads: Some((&copies, 0)),
        ..rows
    };
    assert_eq!(rows.bioseq(0, 1), 0);
    let rows = HitRows {
        loads: None,
        ..rows
    };
    assert_eq!(rows.bioseq(0, 1), 0);
}

/// The record of a database sequence `gb|AAA00001|` with the version `version`, or none: two
/// versions are two Seq-align ids that NCBI's reports take for one sequence (`CSeq_id::Match`).
fn genbank_subject(version: Option<i32>) -> crate::report::db_subject::ParsedSubject {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    crate::report::db_subject::ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![ParsedSeqId::Genbank(TextseqId {
                accession: Some(b"AAA00001".to_vec()),
                version,
                ..TextseqId::default()
            })],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
}

// Review REV-SORT1 of line WPUB SORT, B1 (rows `db.sortjoin.<program>.pf1.*`): where the loads
// give no row to another subject shown in a hit, its record says whether it is the hit's Bioseq
// (`rank_own_bioseq_in_hit`), whether the batch was prefetched or its subjects read one by one
// (PRE_FETCH_SEQS_LIMIT=1): a copy of the hit's record (copies of one record in three databases),
// and a subject without parsed Seq-ids, are the hit's Bioseq, whose HSPs NCBI's `CAlnMix` puts in
// one row. Before the fix each was a Bioseq of its own, its rows apart from the hit's. A row that
// the loads note still moves it. The test below has the subject of another Seq-align id.
#[test]
fn a_copy_shown_in_a_hit_whose_loads_give_it_no_row_is_in_the_hit_s_row() {
    use crate::report::db_subject::HitLoads;
    let hits: Vec<PairwiseHit> = [0, 0, 1, 1, 2]
        .into_iter()
        .map(|s_idx| {
            PairwiseHit::from(Hit {
                s_idx,
                ..make_hit()
            })
        })
        .collect();
    let query_hits: Vec<_> = hits.iter().enumerate().collect();
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let group = crate::report::x_pairwise_par::QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |before, s_idx| (before, s_idx) == (0, 1),
    )
    .unwrap();
    let aligned = group.aligned(5);
    assert_eq!(aligned, [0, 2]);
    let copy = Some(Arc::new(genbank_subject(Some(1))));
    let copies = [copy.clone(), copy, None];
    for parsed in [&copies[..0], &copies] {
        let none = HitLoads::with_held_rows(&[]);
        let rows = HitRows {
            group: &group,
            aligned,
            parsed,
            loads: Some((&none, 0)),
            found: &|_| false,
        };
        assert_eq!((rows.bioseq(0, 0), rows.bioseq(0, 1)), (0, 0));
        assert_eq!(rows.row(rows.bioseq(0, 1)), 0);
        // The hit's own subject in another subject's row: the other subjects of its hit with it.
        let head = HitLoads::with_held_rows(&[(0, 2)]);
        let rows = HitRows {
            loads: Some((&head, 0)),
            ..rows
        };
        assert_eq!((rows.bioseq(0, 0), rows.bioseq(0, 1)), (2, 2));
        assert_eq!(rows.row(rows.bioseq(0, 1)), 2);
        // A row noted for it: that row.
        let own = HitLoads::with_held_rows(&[(1, 1)]);
        let rows = HitRows {
            loads: Some((&own, 0)),
            ..rows
        };
        assert_eq!((rows.bioseq(0, 0), rows.bioseq(0, 1)), (0, 1));
    }
}

// Line WPUB SORT20 (rows `db.sortjoin.<program>.so.1` and `.so.3` of BLASTP, BLASTX, TBLASTN and
// TBLASTX: a held sequence and the subject whose hit `-sorthits` shows it in): each Seq-align id
// loads the Bioseq of a handle of its own, so a subject of another Seq-align id than its hit's,
// whose loads note no row (an own load, `HitLoads::note_rows`), is a Bioseq of its own, and NCBI
// writes its HSPs in a row of their own after the hit's. Taken for the hit's Bioseq, as a copy (the
// test above) is, they were in the hit's row. A row that the loads note still moves it.
#[test]
fn a_subject_of_another_id_shown_in_a_hit_whose_loads_give_it_no_row_has_its_own_row() {
    use crate::report::db_subject::HitLoads;
    let hits: Vec<PairwiseHit> = [0, 0, 1, 1, 2]
        .into_iter()
        .map(|s_idx| {
            PairwiseHit::from(Hit {
                s_idx,
                ..make_hit()
            })
        })
        .collect();
    let query_hits: Vec<_> = hits.iter().enumerate().collect();
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let group = crate::report::x_pairwise_par::QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |before, s_idx| (before, s_idx) == (0, 1),
    )
    .unwrap();
    let aligned = group.aligned(5);
    assert_eq!(aligned, [0, 2]);
    let parsed = [Some(1), None].map(|version| Some(Arc::new(genbank_subject(version))));
    let none = HitLoads::with_held_rows(&[]);
    let rows = HitRows {
        group: &group,
        aligned,
        parsed: &parsed,
        loads: Some((&none, 0)),
        found: &|_| false,
    };
    assert_eq!((rows.bioseq(0, 0), rows.bioseq(0, 1)), (0, 1));
    assert_eq!(rows.row(rows.bioseq(0, 1)), 1);
    // The hit's own subject in another subject's row: the other subject keeps its own.
    let head = HitLoads::with_held_rows(&[(0, 2)]);
    let rows = HitRows {
        loads: Some((&head, 0)),
        ..rows
    };
    assert_eq!((rows.bioseq(0, 0), rows.bioseq(0, 1)), (2, 1));
    // A row noted for it (the loads give both ids one handle): that row.
    let joined = HitLoads::with_held_rows(&[(1, 0)]);
    let rows = HitRows {
        loads: Some((&joined, 0)),
        ..rows
    };
    assert_eq!((rows.bioseq(0, 0), rows.bioseq(0, 1)), (0, 0));
}

// Line DBID hlb 2b, review rv1 N4: the copies that the loads of a batch after the first join (a
// scope's own record, `HitLoads::join_copies`) give the rows of that batch's queries' sections
// alone; a query of the first batch, whose scope joined none, shows each subject in its own row.
#[test]
fn copies_joined_in_a_later_scope_give_the_rows_of_its_queries_only() {
    let hits: Vec<PairwiseHit> = [6, 5, 4, 3, 2, 1, 0]
        .into_iter()
        .map(|s_idx| {
            PairwiseHit::from(Hit {
                s_idx,
                ..make_hit()
            })
        })
        .collect();
    let query_hits: Vec<_> = hits.iter().enumerate().collect();
    let titles: Vec<Arc<[u8]>> = (0..7).map(|_| Arc::from(&b"t"[..])).collect();
    let group = crate::report::x_pairwise_par::QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |before, s_idx| matches!((before, s_idx), (6, 5) | (3, 2)),
    )
    .unwrap();
    let loads = crate::report::db_subject::HitLoads::with_copies_joined_after(
        1,
        2,
        &[(6, 0), (5, 0), (3, 0), (2, 0)],
    );
    let aligned = group.aligned(5);
    let rows = |report| {
        let rows = HitRows {
            group: &group,
            aligned,
            parsed: &[],
            loads: Some((&loads, report)),
            found: &|_| false,
        };
        [6, 3, 0].map(|s_idx| rows.row(rows.bioseq(s_idx, s_idx)))
    };
    assert_eq!(rows(1), [0, 0, 0]);
    assert_eq!(rows(0), [6, 3, 0]);
}

// Line DBID hlb 2b, review rv1 S2 (N4): the query-anchored sections of a query whose batch's
// scope gives a subject that NCBI's scope finds no Bioseq for another record (a holder's, the
// record that `FoundRecords` holds for that query) write that subject's rows; the report of a
// query of another batch, which reads the subject's own record, skips them (showalign.cpp's
// `catch`), and so did every query's before the fix (the call-wide records).
#[test]
fn a_query_whose_scope_writes_a_holder_writes_its_rows_in_the_query_anchored_sections() {
    use crate::report::db_subject::{HitLoads, ParsedSubject};
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, PdbSeqId, TextseqId};
    let record = |id: ParsedSeqId| {
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let unserved = record(ParsedSeqId::Pdb(PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    }));
    assert!(unserved.scope_finds_none());
    let holder = record(ParsedSeqId::Genbank(TextseqId {
        accession: Some(b"AB000001".to_vec()),
        version: Some(1),
        ..TextseqId::default()
    }));
    assert!(!holder.scope_finds_none());
    let parsed = [Some(unserved)];
    let records = [((1, 0), holder)];
    let loads = HitLoads::with_copies_joined_after(1, 2, &[]);
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..])];
    let rows_of = |q_idx: u32, found: FoundRecords<'_>| {
        let hit = PairwiseHit::from(Hit {
            q_idx,
            s_idx: 0,
            ..make_hit()
        });
        let group = crate::report::x_pairwise_par::QueryGroup::new(
            &[(0, &hit)],
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            |_, _| false,
        )
        .unwrap();
        !blastp_section_hsps(
            1,
            &group,
            (&parsed, found, Some(&loads)),
            |_| false,
            |_| crate::report::query_anchored::SeqKey::Query,
            false,
        )
        .is_empty()
    };
    assert!(rows_of(1, FoundRecords::new(&records)));
    assert!(!rows_of(0, FoundRecords::new(&records)));
    assert!(!rows_of(1, FoundRecords::default()));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1952-1981
// Line DBID hlb 2e-1 (review B1): the heading of each subject of a query reads the record that
// this query's report writes for it (`FoundRecords::record_in`), so with `-html` the heading's
// `blast_rank` counts every heading before it: a subject that has no Bioseq of its own (no
// heading) and a holder's record in one query's batch counts there, and not in the other's.
#[test]
fn a_heading_counts_each_subject_before_it_by_its_own_querys_record() {
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, PdbSeqId, TextseqId};
    let record = |id: ParsedSeqId| {
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let genbank = |accession: &[u8]| {
        record(ParsedSeqId::Genbank(TextseqId {
            accession: Some(accession.to_vec()),
            version: Some(1),
            ..TextseqId::default()
        }))
    };
    let unserved = record(ParsedSeqId::Pdb(PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    }));
    assert!(unserved.empty_handle());
    let holder = genbank(b"AB000009");
    let parsed = [
        Some(genbank(b"AB000001")),
        Some(Arc::clone(&unserved)),
        Some(genbank(b"AB000002")),
    ];
    let records = [((1, 1), Arc::clone(&holder))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 4];
    let ranks_of = |q_idx: u32, found: FoundRecords<'_>| {
        let hits: Vec<PairwiseHit> = (0..3)
            .map(|s_idx| {
                PairwiseHit::from(Hit {
                    q_idx,
                    s_idx,
                    ..make_hit()
                })
            })
            .collect();
        let hits: Vec<_> = hits.iter().enumerate().collect();
        let group = crate::report::x_pairwise_par::QueryGroup::new(
            &hits,
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            |_, _| false,
        )
        .unwrap();
        // The subject's place holds its own record, and one past the records has none.
        for (s_idx, own) in parsed.iter().enumerate() {
            let read = found.record_in(&parsed, &group, s_idx as u32).unwrap();
            let expected = match found.record(q_idx as usize, s_idx as u32) {
                Some(_) => &holder,
                None => own.as_ref().unwrap(),
            };
            assert!(std::ptr::eq(read, &**expected));
        }
        assert!(found.record_in(&parsed, &group, 3).is_none());
        let starts = |key, s_idx| {
            let place = (key, s_idx);
            group_heading(&group, (&parsed, found), &[], true, true, |_| false, place)
                .starts(true, false)
        };
        [0, 1, 2].map(|position| {
            group
                .display_before((position, 0), true, |_, _| false, starts)
                .rank()
        })
    };
    assert_eq!(ranks_of(1, FoundRecords::new(&records)), [1, 2, 3]);
    assert_eq!(ranks_of(0, FoundRecords::new(&records)), [1, 2, 2]);
    assert_eq!(ranks_of(1, FoundRecords::default()), [1, 2, 2]);
}

#[test]
fn pairwise_query_structs_stay_compact_without_archive_ancillary() {
    // Archive-wide ancillary footer data lives boxed on the run-level report structs so search
    // query vectors pay zero bytes per query (PR #1747 R2).
    assert!(
        std::mem::size_of::<BlastpPairwiseQuery>() <= 88,
        "BlastpPairwiseQuery grew to {} bytes",
        std::mem::size_of::<BlastpPairwiseQuery>()
    );
    assert!(
        std::mem::size_of::<BlastnPairwiseQuery>() <= 128,
        "BlastnPairwiseQuery grew to {} bytes",
        std::mem::size_of::<BlastnPairwiseQuery>()
    );
}

// Line DBID item S7 (NCBI BLAST+ 2.17.0's blastp with `-subject -parse_deflines`, probes
// `blastdb-ids-20261021/R/ad63/s7wk/p1/`): the reports show the hits of `-subject` records whose
// Seq-align ids match (`emb||LOCUSY`, `gb||LOCUSY`) in the first one's hit, so `-num_alignments 1`
// aligns both records' HSPs, each in its own row. The crash models join as the report does
// (`db_subject::rank_search_joins`): an ungapped HSP of length 0 of the second record, which a
// model that did not join cut away, is in the section whose merge frees its segment
// (`blastp_section_frees`), and
// not where the cut falls before the family or the records do not join.
#[test]
fn the_crash_models_cut_a_joined_subject_family_as_the_report() {
    let believed = |id: crate::seqid::model::ParsedSeqId| {
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            vec![id],
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    let name = |kind: fn(crate::seqid::model::TextseqId) -> crate::seqid::model::ParsedSeqId,
                name: &str| {
        kind(crate::seqid::model::TextseqId {
            name: Some(name.as_bytes().to_vec()),
            ..Default::default()
        })
    };
    use crate::seqid::model::ParsedSeqId::{Embl, Genbank};
    let records = |second: &str| -> Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>> {
        [
            name(Embl, "LOCUSY"),
            name(Genbank, second),
            name(Genbank, "OTHER"),
        ]
        .into_iter()
        .map(|id| {
            Some(Arc::new(
                crate::report::db_subject::ParsedSubject::of_record(&believed(id), b"t"),
            ))
        })
        .collect()
    };
    let (joined, apart) = (records("LOCUSY"), records("LOCUSZ"));
    // The first record's HSP over query 1-30, the second's of length 0 at query 7, the third's.
    let hit = |s_idx: u32, (q_start, q_end): (usize, usize), raw_score: i32| {
        PairwiseHit::from(Hit {
            s_idx,
            q_start,
            q_end,
            s_start: q_start,
            s_end: q_end,
            length: q_end + 1 - q_start,
            raw_score,
            bit_score: f64::from(raw_score),
            e_value: 1.0 / f64::from(raw_score),
            ..make_hit()
        })
    };
    let rows = [
        hit(0, (1, 30), 300),
        hit(1, (7, 6), 200),
        hit(2, (40, 60), 100),
    ];
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let sort = crate::report::hit_sort::ReportSort::default();
    type Parsed = [Option<Arc<crate::report::db_subject::ParsedSubject>>];
    let group = |parsed: &Parsed| {
        blastp_report_group(
            (view.report_sort(sort), false),
            0,
            (
                &rows,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::BY_SUBJECTS,
            ),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            crate::report::db_subject::rank_search_joins(parsed),
        )
        .expect("hits")
    };
    let family = group(&joined);
    assert_eq!(family.aligned(1), [0]);
    assert_eq!(family.subject_hits[&0].len(), 2);
    assert_eq!(group(&apart).aligned(1), [0]);
    assert_eq!(group(&apart).subject_hits[&0].len(), 1);
    let frees = |num_alignments: usize, parsed: &Parsed| {
        blastp_section_frees(
            view,
            sort,
            num_alignments,
            0,
            (
                &rows,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::BY_SUBJECTS,
            ),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            (parsed, FoundRecords::default()),
        )
        .expect("a merge")
    };
    assert!(frees(1, &joined[..]));
    assert!(!frees(1, &apart[..]));
    assert!(frees(2, &apart[..]));
    assert!(!frees(0, &joined[..]));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1595
// Line WQA D64: the group that the query-anchored refusals model (`section_aborts`,
// `blastp_section_frees`, `refuse_other_row_section`) is sorted as the writer's: under
// `-sorthits 3` by the `seq_percent_identity` of each compared hit's first Seq-align where an
// archive's carry it, by the computed identities where none does.
#[test]
fn the_modelled_section_group_sorts_by_the_seq_scores_that_sorthits_3_compares() {
    let hit = |s_idx: u32| {
        PairwiseHit::from(Hit {
            s_idx,
            q_start: 1,
            q_end: 30,
            s_start: 1,
            s_end: 30,
            length: 30,
            raw_score: 100,
            bit_score: 100.0,
            e_value: 0.01,
            ..make_hit()
        })
    };
    let rows = [hit(0), hit(1), hit(2)];
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let sort = crate::report::hit_sort::ReportSort {
        hits: Some(3),
        hsps: None,
    };
    let none = |_: u32, _: u32| false;
    let order = |seq: &[(u32, [f64; 2])]| {
        let given = crate::report::hit_sort::GivenScores {
            seq_scores: seq,
            row_ranges: &[],
        };
        blastp_report_group(
            (sort, false),
            0,
            (&rows, given, SortReread::BY_SUBJECTS),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            (none, none),
        )
        .expect("hits")
        .aligned(3)
        .to_vec()
    };
    let seq = [(0, [-1.0, 10.0]), (1, [-1.0, 50.0]), (2, [-1.0, 90.0])];
    assert_eq!(order(&seq), [2, 1, 0]);
    assert_eq!(order(&[]), [0, 1, 2]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// Line WQA D63-sh1: the group that the query-anchored refusals model reads its hits again after
// the sort by the Seq-align ids that the writer's does (`ReportRows`): blast_formatter's runs 0
// and 2 of one subject id, which `-sorthits 1` puts next to each other, are one aligned subject
// with both HSPs; without the ids (a search's rows) the subjects' `joins` decide.
#[test]
fn the_modelled_section_group_reads_its_hits_again_by_the_seq_align_ids() {
    let hit = |s_idx: u32, bit_score: f64| {
        PairwiseHit::from(Hit {
            s_idx,
            q_start: 1,
            q_end: 30,
            s_start: 1,
            s_end: 30,
            length: 30,
            raw_score: 100,
            bit_score,
            e_value: 0.01,
            ..make_hit()
        })
    };
    let id = |accession: &[u8]| {
        crate::seqid::ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(accession.to_vec()),
            release: None,
            version: None,
        })
    };
    let rows = [hit(0, 90.0), hit(1, 10.0), hit(2, 50.0)];
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let sort = crate::report::hit_sort::ReportSort {
        hits: Some(1),
        hsps: None,
    };
    let ids = [(0, id(b"A")), (1, id(b"B")), (2, id(b"A"))].map(SeqAlignIds::from);
    let none = |_: u32, _: u32| false;
    let joined = blastp_report_group(
        (sort, false),
        0,
        (
            &rows,
            crate::report::hit_sort::GivenScores::NONE,
            SortReread::Read(&ids),
        ),
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        (none, none),
    )
    .expect("hits");
    assert_eq!(joined.aligned(3), [0, 1]);
    assert_eq!(joined.subject_hits[&0].len(), 2);
    let apart = blastp_report_group(
        (sort, false),
        0,
        (
            &rows,
            crate::report::hit_sort::GivenScores::NONE,
            SortReread::BY_SUBJECTS,
        ),
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        (none, none),
    )
    .expect("hits");
    assert_eq!(apart.aligned(3), [0, 2, 1]);
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
// Item bf-nobioseq-shape F1: the sorts read the rows' ranges that an archive's Seq-align stores
// where its Dense-seg does not cover them (`PairwiseConfig::row_ranges`), as NCBI's `GetSeqRange`:
// under `-sorthits 4` the subject whose query row is stored as 1-60 covers more of the query than
// its row's ends 1-30 say, and comes first.
#[test]
fn the_modelled_section_group_sorts_by_the_row_ranges_an_archive_stores() {
    let hit = |s_idx: u32| {
        PairwiseHit::from(Hit {
            s_idx,
            q_start: 1,
            q_end: 30,
            s_start: 1,
            s_end: 30,
            length: 30,
            raw_score: 100,
            bit_score: 100.0,
            e_value: 0.01,
            query_length: 100,
            ..make_hit()
        })
    };
    let rows = [hit(0), hit(1), hit(2)];
    let titles: Vec<Arc<[u8]>> = (0..3).map(|_| Arc::from(&b"t"[..])).collect();
    let sort = crate::report::hit_sort::ReportSort {
        hits: Some(4),
        hsps: None,
    };
    let none = |_: u32, _: u32| false;
    let order = |ranges: &[(u32, crate::report::hit_sort::GivenRowRanges)]| {
        let given = crate::report::hit_sort::GivenScores {
            seq_scores: &[],
            row_ranges: ranges,
        };
        blastp_report_group(
            (sort, false),
            0,
            (&rows, given, SortReread::BY_SUBJECTS),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            (none, none),
        )
        .expect("hits")
        .aligned(3)
        .to_vec()
    };
    let own = order(&[]);
    assert_ne!(own[0], 1);
    let stored = order(&[(1, [Some((1, 60)), None])]);
    assert_eq!(stored[0], 1);
    assert_eq!(
        stored[1..],
        own.iter().copied().filter(|&s| s != 1).collect::<Vec<_>>()[..]
    );
}

// Line DBID hlb 2b fix 2, review rv2 P-B1: the crash models asked before the reports read the
// records that the query's report writes in its subjects' places (`FoundRecords`, as the
// section's writer): a subject whose own record NCBI's scope finds no Bioseq for, but whose
// Bioseq the query's scope finds as a query (case (b), the found query's record in its place),
// is in the query-anchored section, so its ungapped HSP of length 0 frees the merge's segment
// (`blastp_section_frees`); with the subject's own record (no found records, as the models read
// before the fix) the section skips it (showalign.cpp's `catch`) and nothing frees.
#[test]
fn the_crash_models_read_the_found_record_in_a_subjects_place() {
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, PdbSeqId, TextseqId};
    let record = |id: ParsedSeqId| {
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let genbank = |accession: &str| {
        record(ParsedSeqId::Genbank(TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..TextseqId::default()
        }))
    };
    let unserved = record(ParsedSeqId::Pdb(PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    }));
    assert!(unserved.scope_finds_none());
    let query = genbank("AB000002");
    assert!(!query.scope_finds_none());
    let parsed = [Some(genbank("AB000001")), Some(unserved)];
    // Subject 0's HSP over query 1-30, subject 1's of length 0 at query 7.
    let hit = |s_idx: u32, (q_start, q_end): (usize, usize), raw_score: i32| {
        PairwiseHit::from(Hit {
            s_idx,
            q_start,
            q_end,
            s_start: q_start,
            s_end: q_end,
            length: q_end + 1 - q_start,
            raw_score,
            bit_score: f64::from(raw_score),
            e_value: 1.0 / f64::from(raw_score),
            ..make_hit()
        })
    };
    let rows = [hit(0, (1, 30), 300), hit(1, (7, 6), 200)];
    let titles: Vec<Arc<[u8]>> = (0..2).map(|_| Arc::from(&b"t"[..])).collect();
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let sort = crate::report::hit_sort::ReportSort::default();
    let frees = |found: FoundRecords<'_>| {
        blastp_section_frees(
            view,
            sort,
            2,
            0,
            (
                &rows,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::BY_SUBJECTS,
            ),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            (&parsed, found),
        )
        .expect("a merge")
    };
    let found = [((0, 1), query)];
    assert!(frees(FoundRecords::new(&found)));
    assert!(!frees(FoundRecords::default()));
    // Another query's found record leaves query 0's section as its own records give it.
    let other = [((1, 1), Arc::clone(&found[0].1))];
    assert!(!frees(FoundRecords::new(&other)));
}

// Line DBID-HLB hlb-pb2 (review rv2 P-B2 of PR #1992): BLASTN's query-anchored section, which its
// writer (`BlastnSections::alignments`) and the model asked before the reports
// (`report_write::refuse_pairwise_reports`) both make with `blastn_section_hsps`, reads the
// records that the query's report writes in its subjects' places (`FoundRecords`), as BLASTP's
// (P-B1). A subject whose own record NCBI's scope finds no Bioseq for, but whose Bioseq the
// query's scope finds as the query (case (b), the found query's record in its place), is in the
// section as the query's own Bioseq: with two pieces of the self diagonal the merge leaves out
// that Bioseq's rows and NCBI aborts (`section_aborts`, the shape of
// `query_anchored::tests::the_query_s_own_bioseq_without_a_start_is_where_ncbi_aborts`). With the
// subject's own record (no found records, as BLASTN read before the fix) the section skips it
// (showalign.cpp's `catch`): no HSP and no abort, while NCBI writes its rows.
#[test]
fn blastn_sections_read_the_found_record_in_a_subjects_place() {
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, PdbSeqId, TextseqId};
    let record = |id: ParsedSeqId| {
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let unserved = record(ParsedSeqId::Pdb(PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    }));
    assert!(unserved.scope_finds_none());
    let query = record(ParsedSeqId::Genbank(TextseqId {
        accession: Some(b"AB000002".to_vec()),
        version: Some(1),
        ..TextseqId::default()
    }));
    assert!(!query.scope_finds_none());
    let parsed = [Some(unserved)];
    // Two pieces of the self diagonal of subject 0: query 1-30 (the better, added first) and
    // query 111-150.
    let hit = |(start, end): (usize, usize), raw_score: i32| {
        PairwiseHit::from(Hit {
            q_start: start,
            q_end: end,
            s_start: start,
            s_end: end,
            length: end + 1 - start,
            raw_score,
            bit_score: f64::from(raw_score),
            e_value: 1.0 / f64::from(raw_score),
            ..make_hit()
        })
    };
    let rows = [hit((1, 30), 300), hit((111, 150), 200)];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..])];
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let sort = crate::report::hit_sort::ReportSort::default();
    // The subject is the query's own Bioseq where its found record is the query's (as
    // `anchored::AnchoredSequences::subject_is_query` and the model's `Rows::found_at` say).
    let is_query = |s_idx: u32| s_idx == 0;
    let section = |found: FoundRecords<'_>| {
        let group = blastp_report_group(
            (view.report_sort(sort), false),
            0,
            (
                &rows,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::BY_SUBJECTS,
            ),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            crate::report::db_subject::rank_search_joins(&parsed),
        )
        .expect("hits");
        blastn_section_hsps(1, &group, (&parsed, found, None), is_query, |_| {
            crate::report::query_anchored::SeqKey::Query
        })
    };
    let aborts = |found: FoundRecords<'_>| {
        section_aborts(
            view,
            sort,
            1,
            0,
            (
                &rows,
                crate::report::hit_sort::GivenScores::NONE,
                SortReread::BY_SUBJECTS,
            ),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            &parsed,
            is_query,
            |group| {
                blastn_section_hsps(1, group, (&parsed, found, None), is_query, |_| {
                    crate::report::query_anchored::SeqKey::Query
                })
            },
        )
        .expect("a merge")
    };
    let found = [((0, 0), query)];
    assert!(!section(FoundRecords::new(&found)).is_empty());
    assert!(aborts(FoundRecords::new(&found)));
    assert!(section(FoundRecords::default()).is_empty());
    assert!(!aborts(FoundRecords::default()));
    // Another query's found record leaves query 0's section as its own records give it.
    let other = [((1, 0), Arc::clone(&found[0].1))];
    assert!(section(FoundRecords::new(&other)).is_empty());
}

// Line RG-KB item X7-3 PR-D (the promise of PR #1992 to line DBID-HLB): the translated sections
// (`blastx_section_hsps`, `tblastn_section_hsps`, `tblastx_section_hsps`), which their writers
// (`BlastxSections`, `TblastnSections` and `TblastxSections::alignments`) and the search's check
// before the reports (`AnchoredFinds::refuse_aborts`, `anchored_section_stop`) make, read the
// records that the query's report writes in its subjects' places (`FoundRecords`), as BLASTP's and
// BLASTN's. A subject whose own record NCBI's scope finds no Bioseq for (a PDB chain that the
// handle changes), but whose Seq-align id the query's scope finds as a query (the found query's
// record in its place), is in the section, as NCBI's scope gets that query's Bioseq handle for it
// (showalign.cpp's `GetBioseqHandle` of the subject's Seq-id). With the subject's own record (no
// found records, as the translated sections read before) the section leaves it out
// (`finds_no_bioseq`).
#[test]
fn translated_sections_read_the_found_record_in_a_subjects_place() {
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, PdbSeqId, TextseqId};
    let record = |id: ParsedSeqId| {
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let unserved = record(ParsedSeqId::Pdb(PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    }));
    assert!(unserved.scope_finds_none());
    let query = record(ParsedSeqId::Genbank(TextseqId {
        accession: Some(b"AB000002".to_vec()),
        version: Some(1),
        ..TextseqId::default()
    }));
    assert!(!query.scope_finds_none());
    let parsed = [Some(unserved)];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..])];
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let sort = crate::report::hit_sort::ReportSort::default();
    // One HSP of subject 0 of 10 residues, in frame +1 of each translated row (30 nucleotides).
    let hit = |(q_end, s_end): (usize, usize)| {
        PairwiseHit::from(Hit {
            q_start: 1,
            q_end,
            s_start: 1,
            s_end,
            length: 10,
            raw_score: 50,
            bit_score: 50.0,
            e_value: 0.02,
            ..make_hit()
        })
    };
    let found = [((0, 0), query)];
    // Another query's found record leaves query 0's section as its own records give it.
    let other = [((1, 0), Arc::clone(&found[0].1))];
    for program in ["blastx", "tblastn", "tblastx"] {
        let rows = [match program {
            "blastx" => hit((30, 10)),
            "tblastn" => hit((10, 30)),
            _ => hit((30, 30)),
        }];
        let section = |records: FoundRecords<'_>| {
            let group = blastp_report_group(
                (view.report_sort(sort), false),
                0,
                (
                    &rows,
                    crate::report::hit_sort::GivenScores::NONE,
                    crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
                ),
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
                crate::report::db_subject::rank_search_joins(&parsed),
            )
            .expect("hits");
            let records = (&parsed[..], records, None);
            match program {
                "blastx" => blastx_section_hsps(1, &group, records, |_| false, &[]),
                "tblastn" => tblastn_section_hsps(1, &group, records, |_| false),
                _ => tblastx_section_hsps(1, &group, records, |_| false, 30, &[]),
            }
        };
        assert!(!section(FoundRecords::new(&found)).is_empty(), "{program}");
        assert!(section(FoundRecords::default()).is_empty(), "{program}");
        assert!(section(FoundRecords::new(&other)).is_empty(), "{program}");
    }
}

// Line RG-KB item X7-3 PR-D review D6b MEDIUM-1: two database subjects that NCBI's scope finds as
// one query Bioseq (by two of its Seq-ids, as `gi|123` and `ref|NP_000001.1|` of the query
// `>gi|123|ref|NP_000001.1|`) are one `CAlnMixSeq` (alnseq.cpp:226-258, keyed by the Bioseq
// handle): the records written in their places are copies of that query's record, one with the
// other subject's Seq-align id (`found_record`), and every section's HSPs of both get the first's
// row, also around a subject found as another query and where the found query is the section's own
// (`Hsps::set_query_bioseq` of that row). With a row per subject (before) the keys were
// `[0, 1, 2]` and the own Bioseq the last subject's.
#[test]
fn subjects_found_as_one_query_share_its_row() {
    use crate::blastinput::fasta_reader::believed::{generated_ids, BelievedIds};
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let parsed: Vec<_> = [&b"AB000001"[..], b"AB000002", b"AB000003"]
        .into_iter()
        .map(|accession| {
            let id = ParsedSeqId::Genbank(TextseqId {
                accession: Some(accession.to_vec()),
                version: Some(1),
                ..TextseqId::default()
            });
            let set = DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            };
            Some(Arc::new(ParsedSubject::new(set).unwrap()))
        })
        .collect();
    let query_record = |id: &str| {
        let ids = BelievedIds::new(generated_ids(id), SeqLocStrand::Unknown);
        Arc::new(ParsedSubject::of_record(&ids, b"q"))
    };
    let (q2, q3) = (query_record("Query_2"), query_record("Query_3"));
    assert!(
        q2.record_bioseq_ids().is_some()
            && parsed[0].as_ref().unwrap().record_bioseq_ids().is_none()
    );
    let copy =
        Arc::new(ParsedSubject::clone(&q2).in_place_of(parsed[2].as_ref().unwrap().alignment_id()));
    let found = [((0, 0), Arc::clone(&q2)), ((0, 1), q3), ((0, 2), copy)];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 3];
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let sort = crate::report::hit_sort::ReportSort::default();
    for program in ["blastx", "tblastn", "tblastx", "blastp"] {
        // One HSP of 10 residues per subject, the better first (in frame +1 of a translated row).
        let (q_end, s_end) = match program {
            "blastx" => (30, 10),
            "tblastn" => (10, 30),
            "tblastx" => (30, 30),
            _ => (10, 10),
        };
        let rows: Vec<PairwiseHit> = (0..3u32)
            .map(|s_idx| {
                PairwiseHit::from(Hit {
                    s_idx,
                    q_start: 1,
                    q_end,
                    s_start: 1,
                    s_end,
                    length: 10,
                    raw_score: 60 - 5 * s_idx as i32,
                    bit_score: 60.0 - 5.0 * f64::from(s_idx),
                    e_value: 1e-10 * 10f64.powi(s_idx as i32),
                    ..make_hit()
                })
            })
            .collect();
        let group = blastp_report_group(
            (view.report_sort(sort), false),
            0,
            (
                &rows,
                crate::report::hit_sort::GivenScores::NONE,
                crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
            ),
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            crate::report::db_subject::rank_search_joins(&parsed),
        )
        .expect("hits");
        assert_eq!(group.aligned(3), [0, 1, 2], "{program}");
        for own in [false, true] {
            let is_query = |s_idx: u32| own && s_idx != 1;
            let records = (&parsed[..], FoundRecords::new(&found), None);
            let hsps = match program {
                "blastx" => blastx_section_hsps(3, &group, records, is_query, &[]),
                "tblastn" => tblastn_section_hsps(3, &group, records, is_query),
                "tblastx" => tblastx_section_hsps(3, &group, records, is_query, 30, &[]),
                _ => blastp_section_hsps(
                    3,
                    &group,
                    records,
                    is_query,
                    |_| crate::report::query_anchored::SeqKey::Query,
                    false,
                ),
            };
            assert_eq!(
                hsps.subject_keys(),
                (vec![0, 1, 0], own.then_some(0)),
                "{program} own {own}"
            );
        }
    }
}

// Line WQA item D63-sh1 (probe `wqa117/I-S4/pr.py` row blastx.3.db.s43 of #2271, frozen as
// db.sh1ids.blastx.found.*): the scope of the query `sp|P01001|` finds it in the place of the
// database's `sp|P01001|`, which a sort shows in the hit of `sp|P01001.1|`, and BLASTX's `parsed`
// holds the record of `sp|P01001.1|` for both. The two are two Bioseqs (NCBI BLAST+ 2.17.0 reads
// the letters of the query's row and drops the section); in the scope of a query that finds
// neither they are the copies that `parsed` says, as where one query is found for both.
#[test]
fn a_subject_found_as_a_query_is_another_bioseq_than_its_hit_s_subject() {
    use crate::blastinput::fasta_reader::believed::{generated_ids, BelievedIds};
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let holder = Arc::new(
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(b"t".to_vec()),
                ids: vec![ParsedSeqId::Swissprot(TextseqId {
                    accession: Some(b"P01001".to_vec()),
                    version: Some(1),
                    ..TextseqId::default()
                })],
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap(),
    );
    let parsed = vec![Some(Arc::clone(&holder)), Some(holder)];
    let query_record = |id: &str| {
        let ids = BelievedIds::new(generated_ids(id), SeqLocStrand::Unknown);
        Arc::new(ParsedSubject::of_record(&ids, b"q"))
    };
    let (q1, q2) = (query_record("Query_1"), query_record("Query_2"));
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 2];
    // The row of each HSP of the hit of both, either of them first.
    let shown = |found: &[FoundRecord], q_idx| {
        [[0, 1], [1, 0]].map(|subjects| {
            let hits = subjects.map(|s_idx| {
                PairwiseHit::from(Hit {
                    q_idx,
                    s_idx,
                    ..make_hit()
                })
            });
            let query_hits: Vec<_> = hits.iter().enumerate().collect();
            let group = crate::report::x_pairwise_par::QueryGroup::new(
                &query_hits,
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
                |_, _| true,
            )
            .unwrap();
            blastp_section_hsps(
                1,
                &group,
                (&parsed, FoundRecords::new(found), None),
                |_| false,
                |_| crate::report::query_anchored::SeqKey::Query,
                false,
            )
            .subject_keys()
            .0
        })
    };
    let (own, one) = ([[0, 1], [1, 0]], [[0, 0], [1, 1]]);
    assert_eq!(shown(&[], 0), one);
    let of_one = [((0, 1), Arc::clone(&q1))];
    assert_eq!(shown(&of_one, 0), own);
    assert_eq!(shown(&of_one, 1), one);
    let of_both = |other| [((0, 0), Arc::clone(&q1)), ((0, 1), other)];
    assert_eq!(shown(&of_both(Arc::clone(&q1)), 0), one);
    assert_eq!(shown(&of_both(q2), 0), own);
}

// Line WQA item D63-sh1, H2 of review r8 of #2271: where the lookup gives the sequence of
// `gb|AAA00001.1|` for the Seq-align id `gb|AAA00001|` of another database sequence, `parsed` holds
// that sequence's record for both, each with its own Seq-align id. A sort shows them in one hit;
// they are two loads, whose rows the loads give (`HitLoads::anchored_row_in`), not copies of one
// record. Two subjects of one Seq-align id are.
#[test]
fn two_seq_align_ids_shown_by_one_record_are_no_copies() {
    use crate::report::db_subject::ParsedSubject;
    let (holder, other) = (genbank_subject(Some(1)), genbank_subject(None));
    let shown = || {
        Some(Arc::new(
            ParsedSubject::shown_by(&holder, 0, &other).unwrap(),
        ))
    };
    let parsed = vec![Some(Arc::new(genbank_subject(Some(1)))), shown(), shown()];
    let hits = [0, 1, 2].map(|s_idx| {
        PairwiseHit::from(Hit {
            s_idx,
            ..make_hit()
        })
    });
    let query_hits: Vec<_> = hits.iter().enumerate().collect();
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 3];
    let group = crate::report::x_pairwise_par::QueryGroup::new(
        &query_hits,
        SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        |_, _| false,
    )
    .unwrap();
    let rows = HitRows {
        group: &group,
        aligned: group.aligned(3),
        parsed: &parsed,
        loads: None,
        found: &|_| false,
    };
    let bioseq = |shown, own| rows.bioseq(shown, own);
    assert_eq!((bioseq(0, 1), bioseq(1, 0)), (1, 0));
    assert_eq!((bioseq(1, 2), bioseq(2, 1)), (1, 2));
}

// Line RG-KB item X7-3 PR-D review D7 LOW-A: the search's check before the report's first byte
// (`AnchoredFinds::refuse_aborts`, which asks a query with `has_other_molecule_find`, and
// `anchored_section_stop`, whose `merged` names a subject found of the other molecule) merges a
// BLASTX section without the query's own Bioseq whose subject NCBI's scope finds as a nucleotide
// query, and gives the writer's refusal where NCBI crashes. The HSPs are those of NCBI BLAST+
// 2.17.0's probe (remaining-gaps-20261112/K/kb/ix73/reviewD7/p5, row bx_i1_61_1: exit 139 after
// the version line): the query q1 (360 nucleotides, frame +1) against s1 `gi|123` (121
// residues, BTOP `61-W59`), which the scope finds as the nucleotide query
// `gi|123|ref|NM_000001.1|`, and against s3 (120 residues). With a find of the program's
// molecule, or none, nothing is merged.
#[test]
fn a_blastx_subject_found_as_a_nucleotide_query_is_refused_before_the_report() {
    use crate::blastinput::fasta_reader::believed::{generated_ids, BelievedIds};
    use crate::common::GapEditOp::{Del, Sub};
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::ParsedSubject;
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let hit = |s_idx: u32, s_end: usize, raw_score: i32, e_value: f64, ops: Vec<_>| {
        PairwiseHit::from(Hit {
            s_idx,
            q_start: 1,
            q_end: 360,
            s_start: 1,
            s_end,
            length: s_end,
            raw_score,
            bit_score: f64::from(raw_score) / 2.0,
            e_value,
            query_frame: 1,
            query_length: 360,
            gap_info: Some(ops),
            ..make_hit()
        })
    };
    let rows = [
        hit(0, 121, 640, 1.42e-92, vec![Sub(61), Del(1), Sub(59)]),
        hit(1, 120, 530, 1.8e-75, vec![Sub(120)]),
    ];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 2];
    let parsed: [Option<Arc<ParsedSubject>>; 2] = [None, None];
    let ids = BelievedIds::new(generated_ids("Query_2"), SeqLocStrand::Unknown);
    let records = [((0, 0), Arc::new(ParsedSubject::of_record(&ids, b"q2")))];
    let record = QueryRecordRef {
        believed: None,
        local_id: "Query_2",
        title: b"q2",
        length: 360,
        letters: &[],
        source: None,
    };
    let view = PairwiseView::QueryAnchored {
        identity: true,
        anchored: true,
    };
    let sort = crate::report::hit_sort::ReportSort::default();
    let refuse = |seen: &FoundShown, records: &[FoundRecord]| {
        AnchoredFinds::new(
            1,
            FoundRecords::new(records),
            ReportedFinds::new(seen.numbered_from(0), None, &[]),
            true,
        )
        .refuse_aborts(
            view,
            sort,
            2,
            |_| SectionRows::Blastx,
            (
                &rows,
                SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
                &parsed,
                None,
            ),
            |_| None,
            "blastx",
        )
    };
    let mut nucleotide = FoundShown::default();
    nucleotide.note_generated((0, 0), Some(record), false);
    let error = refuse(&nucleotide, &records).unwrap_err();
    assert_eq!(
        error.to_string(),
        "-outfmt 1 to 4 with a subject whose Seq-id names a nucleotide query or database \
         sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 cannot merge the query's \
         alignments (it reads that subject's rows as nucleotide rows there, and crashes)"
    );
    let mut protein = FoundShown::default();
    protein.note_generated((0, 0), Some(record), true);
    assert!(refuse(&protein, &records).is_ok());
    assert!(refuse(&FoundShown::default(), &[]).is_ok());
}

#[test]
fn write_hsp_identities_shows_positives_for_rpstblastn_and_psitblastn() {
    let mut hit = PairwiseHit::from(Hit {
        identity: 100.0,
        length: 10,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        e_value: 1e-5,
        bit_score: 50.0,
        num_ident: 10,
        query_frame: 1,
        query_length: 10,
        q_idx: 0,
        s_idx: 0,
        raw_score: 100,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 10,
    });
    hit.query_seq = Some("ACDEFGHIKL".to_string());
    hit.subject_seq = Some("ACDEFGHIKL".to_string());
    hit.positives = Some(10);

    for program in ["rpstblastn", "psitblastn", "blastp"] {
        let mut out = Vec::new();
        let config = PairwiseConfig {
            program: program.to_string(),
            show_frame: false,
            ..PairwiseConfig::default()
        };
        write_hsp_identities(&mut out, &hit, &config, 0).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(
            text.contains("Positives = 10/10 (100%)"),
            "{program} dropped Positives: {text:?}"
        );
    }

    let mut out = Vec::new();
    let config = PairwiseConfig {
        program: "blastn".to_string(),
        show_frame: false,
        ..PairwiseConfig::default()
    };
    write_hsp_identities(&mut out, &hit, &config, 0).unwrap();
    let text = String::from_utf8(out).unwrap();
    assert!(
        !text.contains("Positives"),
        "blastn showed Positives: {text:?}"
    );
    assert!(
        text.contains("Strand=Plus/Plus"),
        "blastn missing Strand: {text:?}"
    );
}

#[test]
fn skipped_alignment_lines_name_each_seq_align_id_where_held() {
    // NCBI BLAST+ 2.17.0 on an archive whose Seq-aligns of one run name `lcl|ab`, `lcl|AB`,
    // `lcl|ab` (an untitled `lcl|ab` of a database): the lines in place of the alignments name
    // `ab`, `AB`, `ab` (row 6hd_l81_0); a report that holds no ids names the subject's.
    use crate::seqid::model::ObjectId;
    let local = |text: &[u8]| crate::seqid::ParsedSeqId::Local(ObjectId::Str(text.to_vec()));
    let held = [(0u32, local(b"ab")), (1, local(b"AB")), (2, local(b"ab"))].map(SeqAlignIds::from);
    let lines = |align_ids: AlignIds<'_>| {
        let mut out = Vec::new();
        for hsp in 0..3 {
            write_skipped_alignment(&mut out, (align_ids, hsp), b"subject").unwrap();
        }
        String::from_utf8(out).unwrap()
    };
    let line = |id: &str| {
        format!("Sequence with id {id} no longer exists in database...alignment skipped\n")
    };
    assert_eq!(
        lines(AlignIds(&held)),
        [line("ab"), line("AB"), line("ab")].concat()
    );
    assert_eq!(lines(AlignIds::NONE), line("subject").repeat(3));
    // A stretch of equal ids is held once, by its first HSP.
    let stretch = [(0u32, local(b"ab")), (2, local(b"AB"))].map(SeqAlignIds::from);
    assert_eq!(
        lines(AlignIds(&stretch)),
        [line("ab"), line("ab"), line("AB")].concat()
    );
}

// NCBI 2.17.0 (manifest row db.hlb.px.self.0: psiblast -parse_deflines -phi_pattern
// tests/fixtures/phi/nglst.pat with tests/db_search/hlbpx/q65.faa as query and subject, outfmt
// 0) puts the pattern row below the Sbjct row too where the subject's Seq-id matches the query's
// (`x_GetQueryFeatureList` tests every row, `x_DisplayRowDataSet` writes a subject row's feature
// after it); a subject of another Seq-id has the query's row alone. NCBI tests the rows of each
// Seq-align's own `CAlnVec`, so each HSP asks for its own subject (`Hit::s_idx`): here subject 0
// has the query's Seq-id and subject 1 not, as an HSP of another subject that a hit shows
// (`QuerySections::joins`). This test holds the writer's part (each HSP's `s_idx` reaches the
// decoration); the rows db.hlb.px.pdbae.0 and db.hlb.px.pdbea.0 (one hit of `pdb|1ABC|A` and
// `pdb|1ABC|`, query `pdb|1ABC|B`) hold the PHI report's, whose test takes each HSP's subject.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4349-4352
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1534-1537
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3961-3965
#[test]
fn a_phi_blast_subject_of_the_query_s_seq_id_has_its_own_pattern_row() {
    use super::psiblast_round::phi_round::PatternRow;
    let letters = "SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRIISKYSG";
    let rows = |s_idx| {
        let hit = Hit {
            s_idx,
            length: 65,
            q_start: 1,
            q_end: 65,
            s_start: 1,
            s_end: 65,
            ..make_hit()
        };
        let mut output = Vec::new();
        write_alignment_with_sequences(
            &mut output,
            &hit,
            letters,
            letters,
            Default::default(),
            None,
            &[],
            &PairwiseConfig::default(),
            &PatternRow {
                from: 30,
                to: 34,
                subject_matches: &|subject| subject == 0,
            },
        )
        .unwrap();
        String::from_utf8(output).unwrap()
    };
    let pattern = format!("pattern{}*****{}\n", " ".repeat(36), " ".repeat(25));
    let first = &letters[..60];
    let query = format!("Query    1   {first}  60\n             {first}\n");
    let subject = format!("Sbjct    1   {first}  60\n");
    let second = "\nQuery    61  SKYSG  65\n             SKYSG\nSbjct    61  SKYSG  65\n\n";
    assert_eq!(
        rows(0),
        format!("{pattern}{query}{subject}{pattern}{second}")
    );
    assert_eq!(rows(1), format!("{pattern}{query}{subject}{second}"));
}

// PD-LOSAT-NCBI-DEFECTS exception #2276. The query's record of the 65 residues twice against that
// record (`-parse_deflines`), pattern occurrence 2 at 95..=99 (0-based): the HSP of the query's
// 66..130 with the subject's 1..65 has the pattern row above its Query row and none below its
// Sbjct row, whose positions end before the pattern's first: the subject's feature starts at no
// column (`GetAlnPosFromSeqPos` -1), where NCBI's `x_SetFeatureInfo` writes one byte before its
// string (undefined behaviour; NCBI BLAST+ 2.17.0 aborted in our runs of outfmt 0 of that
// record). LOSAT writes what NCBI writes below a Sbjct row that lies right of the pattern:
// occurrence 1's HSP of the query's 1..65 with the subject's 66..130, which NCBI writes in the
// same run before it aborts (docs/evidence/phi_pattern_row_abort/), and in outfmt 1 row
// db.hlb.px.off.1.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4383-4391
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2962-2964
#[test]
fn a_phi_blast_sbjct_row_that_ends_before_the_pattern_has_no_pattern_row() {
    use super::psiblast_round::phi_round::PatternRow;
    use crate::core::subject_pos::{StoredStarts, WidePositions};
    use crate::report::serial::seqalign::Strand;
    let letters = "SANDHGETVHNGVMANDWNGPWARTVPHAWNGLSTLKGSCWHDAKWWHPHYVIFADCRIISKYSG";
    let pattern = PatternRow {
        from: 95,
        to: 99,
        subject_matches: &|_| true,
    };
    // The feature's columns: 30..=34 on the query's row (65..=129), none on the subject's
    // (0..=64).
    let (mut cells, mut wide) = (Vec::new(), WidePositions::default());
    wide.push_cells(&mut cells, [65, 0]);
    let mut rows = crate::report::query_anchored::HspAlnVec::default();
    rows.set(
        StoredStarts {
            cells: &cells,
            wide: &wide,
        },
        &[65],
        &[Strand::Plus; 2],
        [1, 1],
        60,
    )
    .unwrap();
    assert_eq!(
        (pattern.feature(&rows), pattern.subject_feature(&rows, 0)),
        (Some((30, 34)), None)
    );
    let hit = Hit {
        length: 65,
        q_start: 66,
        q_end: 130,
        s_start: 1,
        s_end: 65,
        ..make_hit()
    };
    let mut output = Vec::new();
    write_alignment_with_sequences(
        &mut output,
        &hit,
        letters,
        letters,
        Default::default(),
        None,
        &[],
        &PairwiseConfig::default(),
        &pattern,
    )
    .unwrap();
    let first = &letters[..60];
    let expected = format!(
        "pattern{}*****{}\nQuery    66   {first}  125\n              {first}\n\
         Sbjct    1    {first}  60\n\nQuery    126  SKYSG  130\n              SKYSG\n\
         Sbjct    61   SKYSG  65\n\n",
        " ".repeat(37),
        " ".repeat(25),
    );
    assert_eq!(String::from_utf8(output).unwrap(), expected);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2299-2310, 2368-2377
// Finding N1 of #2271 (row `bl2_0d_o1a_ok_def_line`): a `-subject` record `lcl|Subject_1`
// shown as a record (`ParsedSubject::shown_as_record`) whose Bioseq holds binary definition
// lines is written by its definition lines (`>Subject_1 s1 subject one`, the branch of the
// Blast-def-lines), not by the title of a Bioseq without them (`> s1 subject one`).
#[test]
fn a_record_that_holds_binary_definition_lines_is_headed_by_its_lines() {
    let believed = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        vec![crate::seqid::model::ParsedSeqId::Local(
            crate::seqid::model::ObjectId::Str(b"Subject_1".to_vec()),
        )],
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    let mut record =
        crate::report::db_subject::ParsedSubject::of_record(&believed, b"s1 subject one");
    assert!(record.shown_as_record());
    assert!(matches!(
        SubjectHeading::of_parsed(&record, true, || (false, false)),
        SubjectHeading::Record(_)
    ));
    record.set_binary_lines(true);
    assert!(matches!(
        SubjectHeading::of_parsed(&record, true, || (false, false)),
        SubjectHeading::Database(DatabaseHeading::Parsed(_, false))
    ));
}

// Line DBID item s7v (rows db.x7.s7.v.bn.repm.f1 and .lcr.loc.f1): the copy of the query and the
// records found as it are one row, a found record's where one is aligned, in whichever order.
#[test]
fn the_row_of_the_querys_copy_and_its_finds_is_a_find_s() {
    use crate::blastinput::fasta_reader::believed::{generated_ids, BelievedIds};
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::ParsedSubject;
    let ids = BelievedIds::new(generated_ids("Query_1"), SeqLocStrand::Unknown);
    let query = Arc::new(ParsedSubject::of_record(&ids, b"q"));
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 4];
    // Subject 0 is the copy, 3 another sequence; one hit a subject, in the order `subjects`.
    let keys = |found: &[u32], subjects: &[u32]| {
        let hits: Vec<PairwiseHit> = (subjects.iter())
            .map(|&s_idx| {
                PairwiseHit::from(Hit {
                    s_idx,
                    ..make_hit()
                })
            })
            .collect();
        let query_hits: Vec<_> = hits.iter().enumerate().collect();
        let group = crate::report::x_pairwise_par::QueryGroup::new(
            &query_hits,
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            |_, _| false,
        )
        .unwrap();
        let records: Vec<FoundRecord> = (found.iter())
            .map(|&s_idx| ((0, s_idx), Arc::clone(&query)))
            .collect();
        blastp_section_hsps(
            subjects.len(),
            &group,
            (&[None, None, None, None], FoundRecords::new(&records), None),
            |s_idx| s_idx == 0 || found.contains(&s_idx),
            |_| crate::report::query_anchored::SeqKey::Query,
            false,
        )
        .subject_keys()
    };
    assert_eq!(keys(&[1], &[0, 3, 1]), (vec![1, 3, 1], Some(1)));
    assert_eq!(keys(&[1], &[1, 3, 0]), (vec![1, 3, 1], Some(1)));
    assert_eq!(keys(&[1, 2], &[0, 2, 1]), (vec![2, 2, 2], Some(2)));
    assert_eq!(keys(&[], &[3, 0]), (vec![3, 0], Some(0)));
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:226-258
// Line WPUB, review 11 B2 and S1 (rows `db.sortjoin.blastx.pf1.found.1`, `...tblastn.found.b1.1`):
// a hit of two subjects of which the scope finds one as a query, read one by one. The other one's
// HSPs are a row of their own, not the found query's, whichever subject the hit is; and the
// query's own Bioseq is known where only the subject shown in the hit is found as it.
#[test]
fn a_hit_of_a_found_and_an_unfound_subject_has_two_rows() {
    use crate::blastinput::fasta_reader::believed::{generated_ids, BelievedIds};
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::{HitLoads, ParsedSubject};
    let ids = BelievedIds::new(generated_ids("Query_1"), SeqLocStrand::Unknown);
    let query = Arc::new(ParsedSubject::of_record(&ids, b"q"));
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 3];
    let one_by_one = HitLoads::default();
    let keys = |found: u32, subjects: &[u32], loads: Option<&HitLoads>| {
        let hits: Vec<PairwiseHit> = (subjects.iter())
            .map(|&s_idx| {
                PairwiseHit::from(Hit {
                    s_idx,
                    ..make_hit()
                })
            })
            .collect();
        let query_hits: Vec<_> = hits.iter().enumerate().collect();
        let group = crate::report::x_pairwise_par::QueryGroup::new(
            &query_hits,
            SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
            |_, _| true,
        )
        .unwrap();
        let records = [((0, found), Arc::clone(&query))];
        blastp_section_hsps(
            1,
            &group,
            (&[None, None, None], FoundRecords::new(&records), loads),
            |s_idx| s_idx == found,
            |_| crate::report::query_anchored::SeqKey::Query,
            false,
        )
        .subject_keys()
    };
    for loads in [None, Some(&one_by_one)] {
        assert_eq!(keys(0, &[0, 1], loads), (vec![0, 1], Some(0)));
        assert_eq!(keys(1, &[0, 1], loads), (vec![0, 1], Some(1)));
        // Two that the scope does not find: the one it loads first gives both.
        assert_eq!(keys(0, &[0, 1, 2], loads), (vec![0, 1, 1], Some(0)));
        assert_eq!(keys(2, &[0, 1, 2], loads), (vec![0, 0, 2], Some(2)));
    }
    // Review 12 B1 (`PRE_FETCH_SEQS_LIMIT=1 blastx -db h1.pd -outfmt 1`): BLASTX's walk does not
    // leave the found subjects out, so its loads note a row for one, that of the other subject.
    // The scope loads nothing for it: neither the other one's HSPs nor a third's are in its row.
    let noted = HitLoads::with_held_rows(&[(0, 1)]);
    assert_eq!(keys(0, &[0, 1], Some(&noted)), (vec![0, 1], Some(0)));
    assert_eq!(keys(1, &[0, 1], Some(&noted)), (vec![0, 1], Some(1)));
    assert_eq!(keys(0, &[0, 1, 2], Some(&noted)), (vec![0, 1, 1], Some(0)));
    // The other way round: a row noted for the other subject that is the found one's.
    let noted = HitLoads::with_held_rows(&[(1, 0)]);
    assert_eq!(keys(0, &[0, 1], Some(&noted)), (vec![0, 1], Some(0)));
}
