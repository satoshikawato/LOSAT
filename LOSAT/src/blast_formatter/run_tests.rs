//! blast_formatter's command line and `Run` up to the archive (`run_with`). The texts are NCBI
//! BLAST+ 2.17.0's (line RG item F3, probes P2.2xx and P3.122; the frozen rows are in
//! `LOSAT/tests/blast_formatter/`).

use super::*;

fn run_words(line: &[&str], input: &[u8]) -> (i32, String, String) {
    let words: Vec<OsString> = line.iter().map(OsString::from).collect();
    let mut out = Vec::new();
    let mut err = Vec::new();
    let status = APP.run_with(&words, &mut &input[..], &mut out, &mut err);
    (
        status,
        String::from_utf8_lossy(&out).into_owned(),
        String::from_utf8(err).unwrap(),
    )
}

#[test]
fn the_short_usage_is_the_head_of_the_help() {
    let usage = crate::ncbi_app::short_usage(&TOOL);
    // NCBI's 482 bytes, its version replaced by LOSAT's.
    assert_eq!(usage.len(), 482 + crate::wording::IDENT_GROWTH);
    assert!(usage.starts_with("USAGE\n  blast_formatter [-h] [-help] [-rid BLAST_RID]"));
    assert_eq!(HELP.len(), 6306);
}

// NCBI's multimap of the dependencies (`ncbi_app::args::dependencies`) is the order of NCBI's
// `-xmlhelp` (probe P2.226), which decides which conflict is reported (P2.085, P2.220).
#[test]
fn the_dependencies_are_in_ncbi_s_order() {
    let deps: Vec<(&str, &str)> = crate::ncbi_app::args::dependencies(TOOL.program)
        .into_iter()
        .map(|(first, _, second)| (first, second))
        .collect();
    assert_eq!(
        deps,
        [
            ("archive", "rid"),
            ("max_target_seqs", "num_descriptions"),
            ("max_target_seqs", "num_alignments"),
            ("num_alignments", "max_target_seqs"),
            ("num_descriptions", "max_target_seqs"),
            ("rid", "archive"),
        ]
    );
}

#[test]
fn the_arguments_are_read_into_the_options() {
    let words: Vec<OsString> = [
        "-archive",
        "a",
        "-outfmt",
        "6 qseqid",
        "-show_gis",
        "-num_alignments",
        "0",
        "-num_descriptions",
        "3",
        "-line_length",
        "40",
        "-html",
        "-sorthits",
        "4",
        "-sorthsps",
        "0",
        "-out",
        "o.txt",
        "-parse_deflines",
    ]
    .iter()
    .map(OsString::from)
    .collect();
    let args = crate::ncbi_app::args::parse(&TOOL, &words).unwrap();
    assert_eq!(
        Options::of(&args),
        Options {
            outfmt: b"6 qseqid".to_vec(),
            show_gis: true,
            num_descriptions: Some(3),
            num_alignments: Some(0),
            line_length: Some(40),
            html: true,
            sort_hits: Some(4),
            sort_hsps: Some(0),
            max_target_seqs: None,
            out: OsString::from("o.txt"),
            parse_deflines: true,
        }
    );
    let args =
        crate::ncbi_app::args::parse(&TOOL, &[OsString::from("-max_target_seqs"), "7".into()])
            .unwrap();
    let options = Options::of(&args);
    assert_eq!(
        (options.outfmt.as_slice(), options.out.as_os_str()),
        (&b"0"[..], OsStr::new("-"))
    );
    assert_eq!(options.max_target_seqs, Some(7));
    assert!(!options.show_gis && !options.html && !options.parse_deflines);
}

// NCBI BLAST+ 2.17.0 `blast_formatter` alone (P2.205): `Run` asks for `-rid`'s value.
#[test]
fn without_archive_or_rid_the_rid_has_no_value() {
    assert_eq!(
        run_words(&[], b""),
        (
            1,
            String::new(),
            "Command line argument error: Argument \"rid\". The argument has no value\n"
                .to_string()
        )
    );
}

// P2.221 (`-rid ''`): `CRemoteBlast` refuses the empty RID before it asks NCBI's servers.
#[test]
fn an_empty_rid_is_ncbi_s_engine_error() {
    assert_eq!(
        run_words(&["-rid", ""], b""),
        (
            3,
            String::new(),
            "LOSAT engine error: Empty RID string specified\n".to_string()
        )
    );
}

// Where NCBI asks its servers for the search (P2.219, P2.222), LOSAT refuses `-rid` at the run, as
// the one list of refused arguments says (`ncbi_app::args::refusal`, `Refusal::Run`).
#[test]
fn a_rid_is_refused_at_the_run() {
    let refusal = "Error: -rid (the results of a search on NCBI's servers) is not supported by \
                   LOSAT's BLAST_FORMATTER\n";
    for line in [
        &["-rid", "ABCDEFGH01R"][..],
        &["-rid", "ABCDEFGH01R", "-outfmt", "6"],
        &["-rid", "X", "-outfmt", "abc", "-out", "/no/such/dir/o"],
    ] {
        assert_eq!(
            run_words(line, b""),
            (1, String::new(), refusal.to_string()),
            "{line:?}"
        );
    }
    // The arguments are checked first (NCBI's bytes: row `rid_archive` of
    // `LOSAT/tests/blast_formatter`), and `-dryrun` ends the run before `Run`.
    let (status, _, err) = run_words(&["-rid", "X", "-archive", "a"], b"");
    assert_eq!(status, 1);
    assert!(
        err.contains("\nError: Argument \"rid\". Incompatible with argument:  `archive'\n"),
        "{err}"
    );
    assert_eq!(
        run_words(&["-rid", "X", "-dryrun"], b""),
        (0, String::new(), String::new())
    );
}

// P3.122 (a missing file) and P3.124 (an unreadable one): `AsInputFile()` throws in `Run`, which
// `CATCH_ALL` reports.
#[test]
fn an_archive_that_does_not_open_is_ncbi_s_argument_error() {
    for path in ["/no/such/dir/archive.asn", ""] {
        let attr = if path.is_empty() {
            String::new()
        } else {
            format!(":  `{path}'")
        };
        assert_eq!(
            run_words(&["-archive", path, "-outfmt", "6"], b""),
            (
                1,
                String::new(),
                format!(
                    "Command line argument error: Argument \"archive\". File is not accessible{attr}\n"
                )
            ),
            "{path:?}"
        );
    }
}

// An input that opens reaches `archive::format_archive`: one that is no archive is NCBI's invalid
// input (probes P3.077-083), in LOSAT's words (`wording`).
#[test]
fn an_archive_that_opens_is_formatted() {
    let invalid = format!(
        "LOSAT query/options error: Invalid input format for BLAST Archive.\n{}\n",
        crate::wording::USER_MANUAL_FOOTER
    );
    assert_eq!(
        run_words(&["-archive", "-", "-outfmt", "8"], b"not an archive\n"),
        (1, String::new(), invalid.clone())
    );
    assert_eq!(
        run_words(&["-archive", "-", "-outfmt", "8"], b""),
        (1, String::new(), invalid)
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:739-818
// A PHI-BLAST archive's Seq-aligns hold a `num_ident` of 0, which NCBI 2.17.0 prints for `nident`
// alone; LOSAT prints the count that `pident` in the same table shows (the values: `pident` times
// `length` of the frozen of6_phi, `TabularSpec::shows_counts`).
#[test]
fn nident_alone_of_a_phi_archive_is_its_count() {
    let root = env!("CARGO_MANIFEST_DIR");
    let archive = std::fs::read_to_string(format!("{root}/tests/blast_formatter/in/phi.asn"))
        .expect("the fixture")
        .replace(
            "../db_search/paja",
            &format!("{}/tests/db_search/paja", root.replace('\\', "/")),
        );
    let table = |fields: &str| {
        let line = ["-archive", "-", "-outfmt", fields];
        let (status, out, err) = run_words(&line, archive.as_bytes());
        assert_eq!((status, err.as_str()), (0, ""));
        out
    };
    let alone = table("6 nident frames");
    assert_eq!(alone, "9\t1/1\n10\t1/1\n8\t1/1\n6\t1/1\n9\t1/1\n5\t1/1\n");
    let with_length: Vec<String> = table("6 nident frames length")
        .lines()
        .map(|row| row.rsplit_once('\t').unwrap().0.to_string() + "\n")
        .collect();
    assert_eq!(alone, with_length.concat());
}

/// An archive with a query position that NCBI's storage does not hold (a Dense-seg's query start
/// of 2^31, past `Int4`) ends the run in NCBI's overflow exception before anything is written, as
/// NCBI's reader throws it there.
#[test]
fn a_query_position_past_ncbi_s_storage_ends_in_ncbi_s_overflow() {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/archive_read/blastn_multi.asn"
    ))
    .expect("the fixture");
    let starts =
        |query: i64| format!("starts {{\n            {query},\n            50\n          }}");
    assert!(text.contains(&starts(0)));
    let edited = text.replacen(&starts(0), &starts(1 << 31), 1);
    let (status, out, err) = run_words(&["-archive", "-", "-outfmt", "6"], edited.as_bytes());
    assert_eq!((status, out.as_str()), (255, ""), "{err}");
    assert!(err.contains("number overflow in line"), "{err}");
}

// `CATCH_ALL`'s posts go where the diagnostics go: the `-logfile` file.
#[test]
fn the_run_s_errors_go_to_the_logfile() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_blast_formatter_log_{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let log = dir.join("log.txt");
    let log_name = log.to_str().unwrap().to_string();
    let (status, out, err) = run_words(&["-logfile", &log_name], b"");
    assert_eq!((status, out.as_str(), err.as_str()), (1, "", ""));
    assert_eq!(
        std::fs::read_to_string(&log).unwrap(),
        "Command line argument error: Argument \"rid\". The argument has no value\n"
    );
    // LOSAT's refusals stay on the standard error stream.
    let (status, _, err) = run_words(&["-logfile", &log_name, "-rid", "X"], b"");
    assert_eq!(
        (status, err),
        (
            1,
            format!("Error: {}\n", super::refusals::Refusal::Rid.reason())
        )
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

// The list is what a `-logfile` that names a file is compared with, so these words name one
// (`run.log`; `read_files` does not open it). Without such a `-logfile` the list is none (line WQA
// ARCH3): nothing reads a blast_formatter run's list then (`received_log_target` builds its view of
// the list only for the name of a file; `strategy_target` is reached from a search's
// `-export_search_strategy` alone), and the archive is not read for it
// (`report::log_inputs_tests::blast_formatter_reads_the_archive_for_a_log_file_alone`).
#[test]
fn read_files_collects_archive_only_for_logfile() {
    let words = |items: &[&str]| {
        items
            .iter()
            .chain(&["-logfile", "run.log"])
            .map(OsString::from)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        read_files(&words(&["-archive", "in/bn.asn", "-outfmt", "8"])),
        (vec![b"in/bn.asn".to_vec()], vec![])
    );
    let logs: [&[&str]; 3] = [&[], &["-logfile", "-"], &["-logfile", "/dev/null"]];
    for log in logs {
        let mut alone = vec!["-archive", "in/bn.asn", "-outfmt", "8"];
        alone.extend_from_slice(log);
        let alone: Vec<OsString> = alone.into_iter().map(OsString::from).collect();
        assert_eq!(read_files(&alone), (vec![], vec![]), "{log:?}");
    }
    assert_eq!(
        read_files(&words(&["-archive", "-", "-outfmt", "8"])),
        (vec![], vec![])
    );
    assert_eq!(
        read_files(&words(&["-archive", "", "-outfmt", "8"])),
        (vec![], vec![])
    );
    assert_eq!(read_files(&words(&["-rid", "ABC"])), (vec![], vec![]));
}

#[test]
fn check_in_mirrors_run_before_opening_archive() {
    use crate::report::run_files::RunFiles;
    let check = |line: &[&str]| {
        let words: Vec<OsString> = line.iter().map(OsString::from).collect();
        let mut out = Vec::new();
        let mut err = Vec::new();
        let status = APP.check_in(CHECK, &words, &RunFiles::Disk, &mut out, &mut err);
        (status, String::from_utf8(err).unwrap())
    };
    assert_eq!(
        check(&["-archive", "/no/such/archive.asn", "-outfmt", "8"]),
        (0, String::new())
    );
    assert_eq!(check(&["-h"]), (0, String::new()));
    assert_eq!(check(&["-xmlhelp"]), (0, String::new()));
    assert_eq!(
        check(&[]),
        (
            1,
            "Command line argument error: Argument \"rid\". The argument has no value\n"
                .to_string()
        )
    );
    assert_eq!(
        check(&["-rid", ""]),
        (
            3,
            "LOSAT engine error: Empty RID string specified\n".to_string()
        )
    );
    assert_eq!(
        check(&["-rid", "ABCDEFGH01R"]),
        (
            1,
            format!("Error: {}\n", super::refusals::Refusal::Rid.reason())
        )
    );
}

/// The `CL:` tag of a SAM report's `@PG` line (`-outfmt 17`) holds the run's command line
/// (`OpenFiles::cmdline_args`): LOSAT Web's run (`web_adapter::run_blast_formatter` with a
/// `Receiver`) writes `losat blast_formatter ` and its words, each followed by one space, as a Web
/// search's SAM does; the library (`api::run_blast_formatter`) and a run on the file system that
/// is not the command line's (`run_in` with `RunFiles::Disk`) write none. The rest of the report
/// is the library's, byte for byte (line WUX, WUX-3 E2).
#[test]
fn a_web_run_s_sam_names_its_words_and_a_library_call_none() {
    use crate::report::run_files::{FileReceiver, RunFiles};
    struct Nothing;
    impl FileReceiver for Nothing {
        fn receive(&self, _name: &[u8], _bytes: &[u8]) -> std::io::Result<()> {
            Ok(())
        }
    }
    let archive = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/bn.asn"
    );
    for outfmt in ["17", "17 SQ"] {
        let words = ["-archive", archive, "-outfmt", outfmt];
        let mut library = Vec::new();
        crate::api::run_blast_formatter(
            &words,
            &mut std::io::empty(),
            &mut library,
            &mut std::io::sink(),
        )
        .expect("the library's run");
        let library = String::from_utf8(library).unwrap();
        assert!(!library.contains("\tCL:"), "{library}");
        let web = |files: &RunFiles| {
            let mut out = Vec::new();
            let mut err = Vec::new();
            let status = crate::web_adapter::run_blast_formatter(
                &words,
                files,
                &mut std::io::empty(),
                &mut out,
                &mut err,
            );
            (
                status,
                String::from_utf8(out).unwrap(),
                String::from_utf8(err).unwrap(),
            )
        };
        let pg = library.find("\tPN:").expect("the @PG line");
        let expected = format!(
            "{}\tCL:losat blast_formatter -archive {archive} -outfmt {outfmt} {}",
            &library[..pg],
            &library[pg..]
        );
        assert_eq!(
            web(&RunFiles::receiver(std::sync::Arc::new(Nothing))),
            (0, expected, String::new()),
            "outfmt {outfmt}"
        );
        assert_eq!(
            web(&RunFiles::Disk),
            (0, library.clone(), String::new()),
            "outfmt {outfmt}"
        );
    }
}

/// Loads the `blastn_subject_mixnh.asn` fixture together with the byte range of its first
/// `segs denseg { ... }` block.
fn mixnh_first_denseg() -> (String, usize, usize) {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/archive_read/blastn_subject_mixnh.asn"
    ))
    .expect("the fixture");
    let start = text.find("segs denseg {").expect("first denseg");
    let end = start
        + text[start..]
            .find("\n        }\n      }")
            .expect("denseg end")
        + "\n        }".len();
    (text, start, end)
}

fn format_tab_coords(archive: &str) -> (i32, String, String) {
    run_words(
        &["-archive", "-", "-outfmt", "6 qstart qend sstart send"],
        archive.as_bytes(),
    )
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230, 780-790
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:243-246
// A Std-seg whose intervals run backwards (`from 100, to 98` on both rows, as in TXw): in tabular
// output (`-outfmt "6 qstart qend sstart send"`) it prints NCBI's wrapped 32-bit stops (`101 99
// 101 99`), and in `-outfmt 5` its empty range throws NCBI's `Row is empty` (posted in LOSAT's
// words, `Seq-align range: Row is empty`), which iteration 2 catches (empty `<Iteration_hits>`,
// exit status 0, iteration 3 continues).
#[test]
fn a_std_seg_interval_that_runs_backwards_matches_ncbi_in_tabular_and_xml() {
    let (text, start, end) = mixnh_first_denseg();
    let std_seg = "segs std {\n          {\n            dim 2,\n            ids {\n              \
                   local str \"Query_2\",\n              local str \"Subject_9\"\n            },\n\
                   loc {\n              int {\n                from 100,\n                to 98,\n\
                   strand plus,\n                id local str \"Query_2\"\n              },\n\
                   int {\n                from 100,\n                to 98,\n                \
                   strand plus,\n                id local str \"Subject_9\"\n              }\n\
                   }\n          }\n        }";
    let edited = format!("{}{std_seg}{}", &text[..start], &text[end..]);
    let (status, out, err) = format_tab_coords(&edited);
    assert_eq!(status, 0, "{err}");
    assert_eq!(out.lines().next(), Some("101\t99\t101\t99"), "{out}");

    let (status, out, err) = run_words(&["-archive", "-", "-outfmt", "5"], edited.as_bytes());
    assert_eq!(status, 0, "{err}");
    assert!(
        out.contains(
            "<Iteration_iter-num>2</Iteration_iter-num>\n  \
             <Iteration_query-ID>Query_2</Iteration_query-ID>\n  \
             <Iteration_query-def>mq1 query matching several subjects</Iteration_query-def>\n  \
             <Iteration_query-len>600</Iteration_query-len>\n\
             <Iteration_hits>\n\n\
             <Iteration>\n  \
             <Iteration_iter-num>3</Iteration_iter-num>"
        ),
        "{out}"
    );
    assert!(
        err.contains("Error: Cannot write a query to the XML report:")
            && err.contains("Seq-align range: Row is empty"),
        "{err}"
    );
}

// No NCBI counterpart (Owner 2026-11-30 Q-LS-OUT=A, PD-LOSAT-NCBI-DEFECTS exception 40):
// `blast_formatter` formats exact 64-bit subject coordinates without u32 truncation for:
// (a) two non-overlapping Dense-segs on the same subject spanning >= 2^32 (`-outfmt 1` to `4`,
//     in both orders);
// (b) a single Dense-seg whose subject starts jump by >= 2^32 (`-outfmt 0` and `6`).
// NCBI BLAST+ 2.17.0 rejects both archives with `number overflow` (exit status 255).
#[test]
fn blast_formatter_keeps_true_subject_positions_across_u32_jumps_in_pairwise_and_query_anchored() {
    let (text, start, end) = mixnh_first_denseg();

    // Single Dense-seg jumping from subject 0 to 5_000_000_000: tabular (`-outfmt 6`) exercises
    // `Denseg::pair` / `set_pair` without u32 truncation; `-outfmt 0` refuses a non-edit-script
    // Dense-seg explicitly rather than truncating.
    let jumping = "segs denseg {\n          dim 2,\n          numseg 2,\n          ids {\n            \
                   local str \"Query_2\",\n            local str \"Subject_9\"\n          },\n          \
                   starts {\n            0,\n            0,\n            100,\n            \
                   5000000000\n          },\n          lens {\n            60,\n            \
                   60\n          },\n          strands {\n            plus,\n            plus,\n            \
                   plus,\n            plus\n          }\n        }";
    let edited_jump = format!("{}{jumping}{}", &text[..start], &text[end..]);
    let (status, out6, err6) = format_tab_coords(&edited_jump);
    assert_eq!(status, 0, "{err6}");
    assert_eq!(out6.lines().next(), Some("1\t160\t1\t5000000060"), "{out6}");
    let (status0, _out0, err0) =
        run_words(&["-archive", "-", "-outfmt", "0"], edited_jump.as_bytes());
    assert_eq!(status0, 1, "{err0}");
    assert!(
        err0.contains("not those of an edit script of BLAST's"),
        "{err0}"
    );

    // Two non-overlapping Dense-segs on the same subject (`Subject_9`): one at 50, one at
    // 5_000_000_050. Replace the first Seq-align with two Seq-aligns in both orders and check
    // pairwise (`-outfmt 0`) and query-anchored (`-outfmt 1` to `4`).
    let align_start = text[..start]
        .rfind("\n      {")
        .expect("first seq-align start");
    let align_end = end + "\n      }".len();
    let template = &text[align_start..align_end];
    let make_align = |q_start: i64, s_start: i64| {
        let seg = format!(
            "segs denseg {{\n          dim 2,\n          numseg 1,\n          ids {{\n            \
             local str \"Query_2\",\n            local str \"Subject_9\"\n          }},\n          \
             starts {{\n            {q_start},\n            {s_start}\n          }},\n          \
             lens {{\n            60\n          }},\n          strands {{\n            plus,\n            \
             plus\n          }}\n        }}"
        );
        let rel_start = start - align_start;
        let rel_end = end - align_start;
        format!("{}{seg}{}", &template[..rel_start], &template[rel_end..])
    };
    let low = make_align(0, 50);
    let high = make_align(200, 5_000_000_050);
    for pair in [format!("{low},{high}"), format!("{high},{low}")] {
        let archive = format!("{}{pair}{}", &text[..align_start], &text[align_end..]);
        for fmt in ["0", "1", "2", "3", "4"] {
            let (status, out, err) =
                run_words(&["-archive", "-", "-outfmt", fmt], archive.as_bytes());
            assert_eq!(status, 0, "outfmt {fmt}: {err}");
            assert!(
                out.contains("51") && out.contains("110"),
                "outfmt {fmt} missing low subject coords:\n{out}"
            );
            assert!(
                out.contains("5000000051") && out.contains("5000000110"),
                "outfmt {fmt} missing high subject coords:\n{out}"
            );
            assert!(
                !out.contains("705032755"),
                "outfmt {fmt} truncated 5000000051 mod 2^32:\n{out}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-882
// A TBLASTX gap Std-seg's HSP (a row without letters: in/btx_txqnb.asn the subject's,
// in/btx_txsnb.asn the query's; in/bfsh_txq.asn and in/bfsh_txs.asn with that Seq-align's subject
// named `Subject_9`, which no Bioseq holds) ends at the subject block's catch (`return -1`) where
// a field reads the subject's Bioseq, before the counts' block: no read of the row without letters,
// a row for every HSP and exit status 0 (NCBI BLAST+ 2.17.0: rows btx_txqnb_* and btx_txsnb_* of
// tests/blast_formatter/cases.d/bf-strandless-tx-rows.tsv).
#[test]
fn a_row_caught_at_the_subject_block_reads_no_row_without_letters() {
    for (archive, fields) in [
        ("btx_txqnb", "6 sstrand"),
        ("btx_txqnb", "6 sseqid length sseq"),
        ("btx_txsnb", "6 sseqid length"),
    ] {
        let text = std::fs::read(format!(
            "{}/tests/blast_formatter/in/{archive}.asn",
            env!("CARGO_MANIFEST_DIR")
        ))
        .expect("the fixture");
        let (status, out, err) = run_words(&["-archive", "-", "-outfmt", fields], &text);
        assert_eq!(status, 0, "{archive} {fields}: {err}");
        let (status, ids, err) = run_words(&["-archive", "-", "-outfmt", "6 qseqid"], &text);
        assert_eq!(status, 0, "{archive}: {err}");
        assert_eq!(
            out.lines().count(),
            ids.lines().count(),
            "{archive} {fields}: {out}"
        );
    }
}
