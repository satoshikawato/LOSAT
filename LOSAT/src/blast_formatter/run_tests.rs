//! blast_formatter's command line and `Run` up to the archive (`run_with`). The texts are NCBI
//! BLAST+ 2.17.0's (line RG item F3, probes P2.2xx and P3.122; the frozen rows are in
//! `LOSAT/tests/blast_formatter/`).

use super::*;

fn run_words(line: &[&str], input: &[u8]) -> (i32, String, String) {
    let words: Vec<OsString> = line.iter().map(OsString::from).collect();
    let mut out = Vec::new();
    let mut err = Vec::new();
    let status = run_with(&words, &mut &input[..], &mut out, &mut err);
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
        let status = check_in(&words, &RunFiles::Disk, &mut out, &mut err);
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
    mixnh_denseg(0)
}

/// Loads the `blastn_subject_mixnh.asn` fixture together with the byte range of its `segs denseg
/// { ... }` block `n` (from 0).
fn mixnh_denseg(n: usize) -> (String, usize, usize) {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/archive_read/blastn_subject_mixnh.asn"
    ))
    .expect("the fixture");
    let (start, _) = text
        .match_indices("segs denseg {")
        .nth(n)
        .expect("the denseg");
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

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:214-243, 747-760
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:948-1062
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-754
// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-65
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2083
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-199
// A Dense-seg Seq-align without segments (`numseg 0`, line WQA item D63-n0) as the second hit of
// Query_2: each writer reads it as NCBI's code path does. Tabular: the first read of the counts'
// block by the fields (the lengths: the query row's last segment with letters; the query's ends:
// its first; the subject's ends: the subject row's first; each NCBI's exception after the rows
// before, exit status 255), the letters' last column (no defined result: refused before any
// output), `nident` alone (no read: the Seq-align's count of identities). BLAST XML and the JSON
// stream: `GetSeqStart`'s exception ("Row is empty"), which the query's report catches (exit
// status 0, the next query's report follows). A list of strands set but empty has no first
// strand (no defined result), nor has the sort of `-sorthits` its columns: both refused. SAM: the
// sort of the query's records reads its query row's stop (`GetSeqStop`'s exception, exit status
// 255). A query-anchored section (`CAlnMix::Add`) adds no row of it.
#[test]
fn a_dense_seg_without_segments_is_read_as_each_ncbi_writer_reads_it() {
    let (text, start, end) = mixnh_denseg(1);
    let none = |more: &str| {
        format!(
            "{}segs denseg {{\n          dim 2,\n          numseg 0,\n          ids {{\n            \
             local str \"Query_2\",\n            local str \"Subject_7\"\n          }},\n          \
             starts {{ }},\n          lens {{ }}{more}\n        }}{}",
            &text[..start],
            &text[end..]
        )
    };
    let archive = none("");
    let empty_strands = none(",\n          strands { }");
    // Every run first, shown where an assertion fails.
    let runs: Vec<(&str, &[&str], (i32, String, String))> = [
        ("", &["-outfmt", "6"][..]),
        ("", &["-outfmt", "6 sseqid qstart"]),
        ("", &["-outfmt", "6 sseqid sstart"]),
        ("", &["-outfmt", "6 qseq"]),
        ("", &["-outfmt", "6 sseqid nident"]),
        ("", &["-outfmt", "5"]),
        ("", &["-outfmt", "15"]),
        ("", &["-sorthits", "3", "-outfmt", "0"]),
        (",strands { }", &["-outfmt", "6 sseqid nident"]),
        (",strands { }", &["-outfmt", "5"]),
        ("", &["-outfmt", "17"]),
        (
            "",
            &[
                "-num_descriptions",
                "1",
                "-num_alignments",
                "2",
                "-outfmt",
                "3",
            ],
        ),
        (
            "",
            &[
                "-num_descriptions",
                "1",
                "-num_alignments",
                "1",
                "-outfmt",
                "3",
            ],
        ),
    ]
    .into_iter()
    .map(|(more, words)| {
        let mut line = vec!["-archive", "-"];
        line.extend_from_slice(words);
        let input = if more.is_empty() {
            &archive
        } else {
            &empty_strands
        };
        (more, words, run_words(&line, input.as_bytes()))
    })
    .collect();
    for (more, words, (status, out, err)) in &runs {
        let head: Vec<&str> = out.lines().take(3).collect();
        eprintln!("{more}{words:?}: {status}\n{head:?}\n{err}");
    }
    let run = |at: usize| &runs[at].2;
    // The rows before it, then NCBI's exception of its first read.
    for (at, words) in [
        (
            0,
            "Alignment row stop: Invalid Dense-seg: Row 0 contains gaps only.",
        ),
        (
            1,
            "Alignment row start: Invalid Dense-seg: Row 0 contains gaps only.",
        ),
        (
            2,
            "Alignment row start: Invalid Dense-seg: Row 1 contains gaps only.",
        ),
    ] {
        let (status, out, err) = run(at);
        assert_eq!(*status, 255, "{at}");
        assert_eq!(out.lines().count(), 1, "{at}");
        assert!(out.contains("dup9\t"), "{at}");
        assert!(err.contains(words), "{at}");
    }
    // The letters' last column: no defined result, refused before any output.
    let (status, out, err) = run(3);
    assert_eq!((*status, out.as_str()), (1, ""));
    assert!(err.contains("the last segment of an alignment without one"));
    // `nident` alone: the Seq-align's count of identities.
    let (status, out, _) = run(4);
    assert_eq!(*status, 0);
    let rows: Vec<&str> = out.lines().take(2).collect();
    assert_eq!(rows, ["dup9\t595", "dup1\t595"]);
    // BLAST XML: hit 1 of Query_2, then the caught exception; Query_3's report follows.
    let (status, out, err) = run(5);
    assert_eq!(*status, 0);
    let iteration_2 = out
        .split("<Iteration_iter-num>2</Iteration_iter-num>")
        .nth(1)
        .and_then(|rest| {
            rest.split("<Iteration_iter-num>3</Iteration_iter-num>")
                .next()
        })
        .unwrap_or_else(|| panic!("{out}"));
    assert_eq!(iteration_2.matches("<Hit_num>").count(), 1, "{out}");
    assert!(
        iteration_2.ends_with("</Hit>\n\n<Iteration>\n  "),
        "{iteration_2}"
    );
    assert!(
        err.contains("Error: Cannot write a query to the XML report:")
            && err.contains("Dense-seg start: Row is empty")
    );
    let (status, _, err) = run(6);
    assert_eq!(*status, 0);
    assert!(err.contains("Dense-seg start: Row is empty"));
    // The sort's columns: no defined result, refused before any output.
    let (status, out, err) = run(7);
    assert_eq!((*status, out.as_str()), (1, ""));
    assert!(err.contains("the last segment of an alignment without one"));
    // No first strand of an empty list: no defined result.
    for at in [8, 9] {
        let (status, out, err) = run(at);
        assert_eq!(*status, 1, "{at}");
        assert!(!out.contains("dup1"), "{at}");
        assert!(
            err.contains("the first strand of a Dense-seg's empty list of strands"),
            "{at}"
        );
    }
    // SAM: the sort of Query_2's records reads the query row's stop, NCBI's exception.
    let (status, out, err) = run(10);
    assert_eq!((*status, out.as_str()), (255, ""), "{err}");
    assert!(err.contains("Row is empty"), "{err}");
    // A query-anchored section adds no row of it: the report of `-num_alignments 1`.
    let (status, out, err) = run(11);
    assert_eq!(*status, 0, "{err}");
    assert_eq!(out, &run(12).1);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1539-1541,1585
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1101,1134
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2914,4271
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2053-2082
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:157-181
// A query-anchored section whose shown Seq-aligns are Dense-segs without segments alone (line WQA
// item D63-n0, review r1 M2), here Query_2's first hit. NCBI writes the one-line descriptions
// before the alignments: a description of the hit reads its query row's range first
// (`GetSeqStop`'s exception after the query's head, exit status 255, whatever
// `-num_alignments`). Without one, each `CAlnMix::Add` succeeds, so NCBI merges the group, whose
// first pass reads a match of its empty list (SIGSEGV before the section's first byte): refused
// before any output. With a Seq-align of segments shown after it, the section is written as
// without it.
#[test]
fn a_query_anchored_group_of_dense_segs_without_segments_alone_is_refused() {
    let (text, start, end) = mixnh_denseg(0);
    let archive = format!(
        "{}segs denseg {{\n          dim 2,\n          numseg 0,\n          ids {{\n            \
         local str \"Query_2\",\n            local str \"Subject_9\"\n          }},\n          \
         starts {{ }},\n          lens {{ }}\n        }}{}",
        &text[..start],
        &text[end..]
    );
    // The archive without that Seq-align: Query_2's hits from its second.
    let open = text[..start].rfind("\n      {").expect("the Seq-align");
    let close = end + text[end..].find("\n      },").expect("the next Seq-align");
    let without = format!("{}{}", &text[..open], &text[close + "\n      },".len()..]);
    let run_on = |archive: &str, num_descriptions: &str, num_alignments: &str, outfmt: &str| {
        run_words(
            &[
                "-archive",
                "-",
                "-num_descriptions",
                num_descriptions,
                "-num_alignments",
                num_alignments,
                "-outfmt",
                outfmt,
            ],
            archive.as_bytes(),
        )
    };
    let run = |num_descriptions: &str, num_alignments: &str, outfmt: &str| {
        run_on(&archive, num_descriptions, num_alignments, outfmt)
    };
    for outfmt in ["1", "2", "3", "4"] {
        // Described: the table's read of its range, NCBI's exception after the query's head.
        for num_alignments in ["1", "2"] {
            let (status, out, err) = run("1", num_alignments, outfmt);
            assert_eq!(status, 255, "{outfmt} {num_alignments}: {err}");
            assert!(
                out.ends_with("\nQuery= mq1 query matching several subjects\n\nLength=600\n"),
                "{outfmt} {num_alignments}: {out}"
            );
            assert!(
                err.contains("Dense-seg stop: Row is empty"),
                "{outfmt} {num_alignments}: {err}"
            );
        }
        // Not described: the merge of it alone, refused before any output.
        let (status, out, err) = run("0", "1", outfmt);
        assert_eq!((status, out.as_str()), (1, ""), "{outfmt}: {err}");
        assert!(
            err.contains("whose frame group holds only Seq-aligns without segments"),
            "{outfmt}: {err}"
        );
        // With the next hit's Seq-align of segments: the section without a row of it, the report
        // of the archive without it.
        let (status, out, err) = run("0", "2", outfmt);
        assert_eq!(status, 0, "{outfmt}: {err}");
        let (status, alone, err) = run_on(&without, "0", "1", outfmt);
        assert_eq!(status, 0, "{outfmt}: {err}");
        assert!(alone.contains("Query_2"), "{outfmt}: {alone}");
        assert_eq!(out, alone, "{outfmt}");
    }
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
