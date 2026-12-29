//! The receivers of the later formats' query warnings (`ReportOutputs::later_warnings`) in
//! process, for each program: what a format after a structured first one gives where it is
//! written, where it failed alone before its reports, and where its report stops.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452 (cited at
//! `FormatOutput::writes_query_warnings`): a structured report returns before the query's result
//! warnings, and the others post them when the query's report starts.

use super::support::{fixture_sequence, TempFasta};
use crate::api::local_blast::{
    run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn, run_local_tblastx,
    FormatOutput, FormatRefusal, LaterPosts, OutputSink, ReportOutputs,
};
use crate::api::Program;
use crate::cli::{try_parse_from, Cli, Commands};

const PROGRAMS: [&str; 5] = ["blastn", "blastp", "blastx", "tblastn", "tblastx"];

/// A subject id that outfmt 0 is refused for: longer than the 65 bytes of a description
/// (`common::database::refuse_described_records`).
const LONG_ID: &str = "gnl|jjjjjjjjjjjjjjjjjjjj|zzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzzz";

/// One search of a program: its inputs and its options.
struct Search {
    program: &'static str,
    query: TempFasta,
    subject: TempFasta,
    extra: &'static [&'static str],
}

/// What a run of several formats gave: the diagnostics, each format's receiver of the later
/// warnings, and whether each format failed alone.
#[derive(Debug, PartialEq)]
struct Given {
    diagnostics: String,
    later: Vec<String>,
    refused: Vec<bool>,
}

impl Search {
    /// Runs `formats` as LOSAT Web runs the search of the argv's format: the first format fails
    /// the call and the others fail alone. `receives`: the caller takes the later formats'
    /// warnings.
    fn run(&self, formats: &[&str], receives: bool) -> Given {
        self.run_as(formats, receives, FormatRefusal::FailsCall)
    }

    /// Runs `formats`, the first with `first` and the others failing alone (LOSAT Web's other
    /// search of a run of two: every format fails alone).
    fn run_as(&self, formats: &[&str], receives: bool, first: FormatRefusal) -> Given {
        let (query, subject) = (
            self.query.0.display().to_string(),
            self.subject.0.display().to_string(),
        );
        let command = || {
            let mut argv = vec![
                "losat",
                self.program,
                "-query",
                &query,
                "-subject",
                &subject,
            ];
            argv.extend(self.extra);
            let cli: Cli = try_parse_from(argv).expect("argv");
            cli.command
        };
        let program = match self.program {
            "blastn" => Program::Blastn,
            "blastp" => Program::Blastp,
            "blastx" => Program::Blastx,
            "tblastn" => Program::Tblastn,
            _ => Program::Tblastx,
        };
        let crate::api::InputRecords {
            query: queries,
            query_end,
            subject: subjects,
            id_scope,
            ..
        } = crate::api::input::read_search_inputs(
            program,
            &command(),
            Some(crate::api::input::RecordFiles::default()),
            true,
            &std::fs::read(&self.query.0).expect("query")[..],
            &std::fs::read(&self.subject.0).expect("subject")[..],
        )
        .map_err(|error| crate::api::Error::from(error).to_string())
        .expect("inputs");
        let mut sinks = vec![Vec::new(); formats.len()];
        let mut diagnostics = Vec::new();
        let mut later = vec![LaterPosts::default(); formats.len()];
        let mut first = Some(first);
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    sink: OutputSink::Writer(sink),
                    refusal: first.take().unwrap_or(FormatRefusal::FailsAlone),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: receives.then_some(&mut later[..]),
            hits: None,
            observer: None,
        };
        // The ids of the reading, as `api::run::run_local_entry` sets them.
        let mut command = command();
        crate::api::input::set_id_scope(&mut command, id_scope.as_ref());
        let result = match command {
            Commands::Blastn(args) => {
                run_local_blastn(args, &queries, &query_end, &subjects, &mut outputs)
            }
            Commands::Blastp(args) => {
                run_local_blastp(args, &queries, &query_end, &subjects, "", "", &mut outputs)
            }
            Commands::Blastx(args) => {
                run_local_blastx(args, &queries, &query_end, &subjects, &mut outputs)
            }
            Commands::Tblastn(args) => {
                run_local_tblastn(args, &queries, &query_end, &subjects, &mut outputs)
            }
            Commands::Tblastx(args) => {
                run_local_tblastx(args, &queries, &query_end, &subjects, &mut outputs)
            }
            _ => unreachable!("a search program"),
        };
        result.expect("run_local");
        let refused = outputs
            .formats
            .iter_mut()
            .map(|format| format.refusal.take_refused().is_some())
            .collect();
        drop(outputs);
        // A replaced byte's post repeats the title's bytes, which need not be UTF-8.
        let text = |bytes: Vec<u8>| String::from_utf8_lossy(&bytes).into_owned();
        Given {
            diagnostics: text(diagnostics),
            later: later.into_iter().map(|posts| text(posts.own)).collect(),
            refused,
        }
    }
}

/// A nucleotide sequence that codes for `protein`, one codon per residue.
fn coding(protein: &[u8]) -> Vec<u8> {
    protein
        .iter()
        .flat_map(|residue| {
            let codon: &[u8; 3] = match residue {
                b'A' => b"GCT",
                b'C' => b"TGT",
                b'D' => b"GAT",
                b'E' => b"GAA",
                b'F' => b"TTT",
                b'G' => b"GGT",
                b'H' => b"CAT",
                b'I' => b"ATT",
                b'K' => b"AAA",
                b'L' => b"CTT",
                b'M' => b"ATG",
                b'N' => b"AAT",
                b'P' => b"CCT",
                b'Q' => b"CAA",
                b'R' => b"CGT",
                b'S' => b"TCT",
                b'T' => b"ACT",
                b'V' => b"GTT",
                b'W' => b"TGG",
                b'Y' => b"TAT",
                other => panic!("no codon for {}", char::from(*other)),
            };
            *codon
        })
        .collect()
}

/// A search of `program` whose first query record has no residues and whose second query hits
/// the subject. `subject_id` names the subject.
fn search(program: &'static str, subject_id: &str, extra: &'static [&'static str]) -> Search {
    search_of(program, subject_id, extra, false)
}

/// `search`, with a third query record, `qlast`, which has no residues either, where
/// `last_empty`.
fn search_of(
    program: &'static str,
    subject_id: &str,
    extra: &'static [&'static str],
    last_empty: bool,
) -> Search {
    let protein = fixture_sequence("SicyWSV.faa")[..100].to_vec();
    let nucleotide = fixture_sequence("LC738884.fasta")[..600].to_vec();
    let (query, subject) = match program {
        "blastn" | "tblastx" => (nucleotide.clone(), nucleotide),
        "blastp" => (protein.clone(), protein),
        "blastx" => (coding(&protein), protein),
        _ => (protein.clone(), coding(&protein)),
    };
    Search {
        program,
        query: TempFasta::new(
            &format!("later_{program}_query{}.fa", u8::from(last_empty)),
            &[("qempty", &[][..]), ("q1", &query), ("qlast", &[][..])]
                [..2 + usize::from(last_empty)],
        ),
        subject: TempFasta::new(
            &format!("later_{program}_subject.fa"),
            &[(subject_id, &subject)],
        ),
        extra,
    }
}

// A structured first format (outfmt 5) writes no result warning of a query, as the command line's
// run of it. Each later format that writes them (outfmt 6, 7, 0) gives its own to its own
// receiver, as its command line's run writes them; a later structured format gives none, and
// nothing goes anywhere without receivers (line WQA's sweep, D3 review r3, 2026-11-19). A first
// format that writes them writes them to the diagnostics and gives them to its own receiver too,
// and so does each later format that writes them (line WQA's walk F2, plan C', 2026-12-24).
#[test]
fn each_later_format_gives_its_query_warnings_to_its_own_receiver() {
    for program in PROGRAMS {
        let search = search(program, "s1", &[]);
        let warning = format!("Warning: [{program}] Query_1 qempty: Sequence contains no data \n");
        let alone = search.run(&["5"], false);
        assert!(!alone.diagnostics.contains(&warning), "{program}");
        let given = search.run(&["5", "6", "15", "7", "0"], true);
        assert_eq!(given.diagnostics, alone.diagnostics, "{program}");
        assert_eq!(given.refused, [false; 5], "{program}");
        assert_eq!(
            given.later,
            ["", &warning, "", &warning, &warning],
            "{program}"
        );
        let dropped = search.run(&["5", "6", "15", "7", "0"], false);
        assert_eq!(dropped.diagnostics, alone.diagnostics, "{program}");
        let tabular = search.run(&["6"], false);
        assert!(tabular.diagnostics.ends_with(&warning), "{program}");
        let first = search.run(&["6", "5", "0"], true);
        assert_eq!(first.diagnostics, tabular.diagnostics, "{program}");
        assert_eq!(first.later, [&warning, "", &warning], "{program}");
    }
}

// Every format's receiver, the first format's too, holds what the command line's run of the format
// alone writes to its standard error with its reports: that run's standard error without the
// lines that the run of every format writes (the search's: here the whole standard error of a run
// of outfmt 5, whose reports write nothing). The caller then counts a later format's lines on top
// of the search's lines that the diagnostics hold, which are the diagnostics without what the first
// format's reports wrote (LOSAT Web, stream 3; line WQA's walk F2, plan C', 2026-12-24).
#[test]
fn each_receiver_holds_what_its_formats_reports_write_the_first_formats_too() {
    for program in PROGRAMS {
        let search = search_of(program, "s1", &[], true);
        let shared = search.run(&["5"], false).diagnostics;
        let own = |outfmt: &str| {
            let alone = search.run(&[outfmt], false).diagnostics;
            match alone.strip_prefix(shared.as_str()) {
                Some(own) => own.to_string(),
                None => panic!("{program} {outfmt}: {alone:?} after {shared:?}"),
            }
        };
        assert!(!own("0").is_empty(), "{program}");
        for formats in [
            &["6", "5", "0", "7"][..],
            &["0", "6", "7", "5"],
            &["5", "0", "7"],
        ] {
            let given = search.run(formats, true);
            let first = search.run(&formats[..1], false);
            assert_eq!(
                given.diagnostics, first.diagnostics,
                "{program} {formats:?}"
            );
            let expected: Vec<String> = formats.iter().map(|outfmt| own(outfmt)).collect();
            assert_eq!(given.later, expected, "{program} {formats:?}");
        }
    }
}

// A call whose first format failed alone before its reports (outfmt 8, which writes no result
// warning; outfmt 0, which does): the first written format decides whether the queries' result
// warnings go to the diagnostics, and its receiver is their copy, as in the call without the
// refused format (`ReportOutputs::first_writes_query_warnings`; line WQA's walk F2, review of
// PR #2426, L1, 2026-12-26).
#[test]
fn the_first_written_format_writes_the_query_warnings_after_a_refused_one() {
    for program in PROGRAMS {
        let search = search(program, "s1", &[]);
        for formats in [["8", "0", "6"], ["0", "8", "6"], ["8", "6", "5"]] {
            let refused = FormatRefusal::Refused(anyhow::anyhow!("refused before its reports"));
            let given = search.run_as(&formats, true, refused);
            assert_eq!(given.refused, [true, false, false], "{program} {formats:?}");
            let without = search.run(&formats[1..], true);
            assert_eq!(
                given.diagnostics, without.diagnostics,
                "{program} {formats:?}"
            );
            assert_eq!(given.later[0], "", "{program} {formats:?}");
            assert_eq!(given.later[1..], without.later, "{program} {formats:?}");
            assert!(
                without.later.iter().any(|text| text.contains("qempty")),
                "{program} {formats:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// The same where the first format fails alone after the queries' warnings were made for it: outfmt
// 0 (`LONG_ID`), which writes them, before outfmt 8, which does not. The first written format's
// own run decides (`ReportOutputs::lead_posts`; line WQA's walk F2, review R-2426b, L1,
// 2026-12-27).
#[test]
fn the_first_written_format_writes_its_query_warnings_after_a_late_refusal() {
    let assert_as_without = |search: &Search, formats: &[&str]| {
        let program = search.program;
        let given = search.run_as(formats, true, FormatRefusal::FailsAlone);
        let mut refused = vec![false; formats.len()];
        refused[0] = true;
        assert_eq!(given.refused, refused, "{program} {formats:?}");
        let without = search.run(&formats[1..], true);
        assert_eq!(
            given.diagnostics, without.diagnostics,
            "{program} {formats:?}"
        );
        assert_eq!(given.later[1..], without.later, "{program} {formats:?}");
        assert!(
            without.later.iter().any(|text| text.contains("qempty")),
            "{program} {formats:?}"
        );
    };
    for program in PROGRAMS {
        let described = search(program, LONG_ID, &["-parse_deflines"]);
        assert_as_without(&described, &["0", "8", "6"]);
        assert_as_without(&described, &["0", "6", "8"]);
    }
}

// A receiver holds its format's warnings in the queries' order, each once: those of the first and
// of the last query, which have no residues, around the report of the second (review r2 of this
// change, L3, 2026-11-20).
#[test]
fn a_receiver_holds_the_warnings_of_several_queries_in_their_order() {
    for program in PROGRAMS {
        let search = search_of(program, "s1", &[], true);
        let warnings = format!(
            "Warning: [{program}] Query_1 qempty: Sequence contains no data \n\
             Warning: [{program}] Query_3 qlast: Sequence contains no data \n"
        );
        let tabular = search.run(&["6"], false);
        assert!(tabular.diagnostics.ends_with(&warnings), "{program}");
        let given = search.run(&["5", "0", "7"], true);
        assert_eq!(given.later, ["", &warnings, &warnings], "{program}");
    }
}

// A later format that failed alone before its reports gives none: the command line's run of it
// stops at the refusal, before the first query's report and its warning. Outfmt 0 is refused for a
// description id longer than 65 bytes (`common::database::refuse_described_records`; the masks of
// a query that is also a subject, `-parse_deflines -lcase_masking`, were refused too until line
// RG-KB item 12d drew them as NCBI draws them, 2026-11-29). The formats after it give theirs
// (review r1 of this change, M1, 2026-11-20).
#[test]
fn a_later_format_refused_before_its_reports_gives_no_query_warnings() {
    for program in PROGRAMS {
        let search = search(program, LONG_ID, &["-parse_deflines"]);
        let given = search.run(&["5", "0"], true);
        assert_eq!(given.refused, [false, true], "{program}");
        assert_eq!(given.later, ["", ""], "{program}");
        let given = search.run(&["5", "0", "6", "7"], true);
        assert_eq!(given.refused, [false, true, false, false], "{program}");
        let warning = &given.later[2];
        assert!(
            warning.starts_with(&format!("Warning: [{program}] "))
                && warning.ends_with(": Sequence contains no data \n")
                && warning.lines().count() == 1,
            "{program}: {warning:?}"
        );
        assert_eq!(given.later, ["", "", warning, warning], "{program}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:756-759
// A later format whose report stops after a query's warning gave that warning, once, and the
// formats after it give their own: each receiver holds what the command line's run of its format
// wrote before it stopped. BLASTX with HSPs of length 0 (`-ungapped -window_size 0`): NCBI's
// outfmt 6, 7 and 0 throw at the second query's alignments, after the warning of the first, and
// outfmt 5 goes on (review r1 of this change, M2, 2026-11-20). The first format's receiver holds
// what its reports wrote: outfmt 5's post of the query it could not write (NCBI's `Failed
// s_BlastXMLAddIteration`, `wording::XML_POSTS`), which its run alone writes and the diagnostics
// hold (line WQA's walk F2, plan C', 2026-12-24).
#[test]
fn a_later_format_whose_report_stops_gave_the_warnings_before_it_once() {
    let search = stopping_blastx("later_stops");
    let warning = "Warning: [blastx] Query_1 qempty: Sequence contains no data \n";
    let given = search.run(&["5", "6", "7", "0"], true);
    assert_eq!(given.refused, [false, true, true, true]);
    assert!(!given.diagnostics.contains(warning));
    let xml = &given.later[0];
    let alone = search.run(&["5"], false).diagnostics;
    assert!(
        xml.starts_with("Error: [blastx] Cannot write a query to the XML report: ")
            && alone.contains(xml.as_str())
            && given.diagnostics.contains(xml.as_str()),
        "{given:?}: outfmt 5 alone {alone:?}"
    );
    assert_eq!(given.later[1..], [warning; 3]);
}

// Formats that share the diagnostics (a first format that writes the queries' warnings, or a
// caller without receivers): the first format that is written writes the warnings there, and one
// that stopped after a query's warning wrote it, so the formats after it do not write it again.
// LOSAT Web's other search of a run of two is such a call (outfmt 6 and 7, each failing alone).
// BLASTX's report writer makes the warnings itself and read the batch as not warned off the
// refusal: the format after the one that stopped wrote the warning again (line WQA, 2026-11-20).
#[test]
fn formats_that_share_the_diagnostics_write_a_warning_once_where_one_stops_after_it() {
    let search = stopping_blastx("shared_stops");
    let warning = "Warning: [blastx] Query_1 qempty: Sequence contains no data \n";
    for receives in [false, true] {
        let given = search.run_as(&["6", "7", "0"], receives, FormatRefusal::FailsAlone);
        assert_eq!(given.refused, [true, true, true]);
        assert_eq!(given.diagnostics.matches(warning).count(), 1, "{given:?}");
        // Each format's receiver holds what its reports wrote before they stopped: the first's
        // copy of the warning that it wrote to the diagnostics, and each later format's own
        // (plan C', 2026-12-24).
        let expected = if receives { [warning; 3] } else { [""; 3] };
        assert_eq!(given.later, expected);
    }
}

// NCBI's archive writer posts each byte of a title that its stream replaces (`Bad char`) and
// writes the archive. The archive after the call's first format gives the post to its own
// receiver, not to the shared diagnostics, which hold the first format's run: the command line's
// run of the archive alone writes it to standard error, and LOSAT Web adds it after the argv's
// own text (line WUX D-42-2, 2026-12-15). Without receivers (the library's calls) it goes nowhere:
// the diagnostics are what the first format's run alone writes to standard error
// (`OWNER_DECISIONS.d/2285.md`, the row of `ReportOutputs::call_posts`), also with every other
// format after it (of these the archive alone posts the byte: a Seq-annot holds no title).
#[test]
fn archive_posts_go_to_the_receiver_of_an_archive_after_the_first_format() {
    let post = "Bad char [0x81] in string at line ";
    for program in PROGRAMS {
        let search = search(program, "s1", &[]);
        let subject = std::fs::read(&search.subject.0).expect("subject");
        let subject = [
            &b">Subject_9 bad x\x81y title"[..],
            &subject[b">s1".len()..],
        ]
        .concat();
        std::fs::write(&search.subject.0, subject).expect("subject");
        let alone = search.run(&["11"], false);
        assert!(alone.diagnostics.contains(post), "{program}: {alone:?}");
        let given = search.run(&["0", "6", "7", "11"], true);
        assert!(!given.diagnostics.contains(post), "{program}: {given:?}");
        // Outfmt 0, 6 and 7 give the result warning of the query without residues, which their
        // reports write (outfmt 0, the first, to the diagnostics too; plan C', 2026-12-24).
        let warning = format!("Warning: [{program}] Query_1 qempty: Sequence contains no data \n");
        assert!(
            given.diagnostics.ends_with(&warning),
            "{program}: {given:?}"
        );
        assert!(
            given.later[..3].iter().all(|later| *later == warning),
            "{program}: {given:?}"
        );
        let posted = &given.later[3];
        assert!(
            posted.starts_with("Error: (803.7) [") && posted.contains(post),
            "{program}: {given:?}"
        );
        assert!(
            alone.diagnostics.contains(posted.as_str()),
            "{program}: {alone:?}"
        );
        assert!(!given.refused[3], "{program}: {given:?}");
        // Without receivers: every other format after the first, then the archive first. The
        // subject keeps its id: a table that is the first format refuses a `Subject_` id beside
        // such a title for the whole call.
        let subject = std::fs::read(&search.subject.0).expect("subject");
        let subject = [
            &b">s1 bad x\x81y title"[..],
            &subject[b">Subject_9 bad x\x81y title".len()..],
        ]
        .concat();
        std::fs::write(&search.subject.0, subject).expect("subject");
        let formats = ["0", "6", "7", "8", "9", "11", "15", "18"];
        for lead in ["0", "6", "8", "11"] {
            let mut call = vec![lead];
            call.extend(formats.iter().copied().filter(|&format| format != lead));
            let alone = search.run(&[lead], false);
            assert_eq!(alone.diagnostics.contains(post), lead == "11", "{program}");
            let called = search.run(&call, false);
            assert_eq!(
                called.diagnostics, alone.diagnostics,
                "{program}: {call:?} without receivers"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-357
// The lines that a later format's writer makes itself, in every program: a Seq-annot's posts of
// the byte of a subject id that its stream replaces (outfmt 8 and 9, `-parse_deflines`), and the
// warning of a taxonomy database that is not there, from a table's reports (outfmt 6 and 7) and
// from outfmt 20's prolog. Its receiver holds them where the caller gives one; without receivers
// they go nowhere, and the diagnostics are the first format's run alone's
// (`OWNER_DECISIONS.d/2285.md`, the row of `ReportOutputs::call_posts`).
#[test]
fn a_later_formats_own_lines_are_its_receivers_or_no_ones() {
    let (byte, taxonomy) = ("Bad char [0x7F] in string at ", "axonomy");
    let tables = [
        "6 qseqid sscinames",
        "7 qseqid sscinames",
        "20 qseqid sscinames",
    ];
    for program in PROGRAMS {
        let search = search(program, "lcl|s\x7f1", &["-parse_deflines"]);
        for (own, formats) in [(byte, &["8", "9"][..]), (taxonomy, &tables)] {
            let table = search.run(&["6"], false).diagnostics;
            assert!(!table.contains(own), "{program}: {table}");
            for &format in formats {
                let alone = search.run(&[format], false).diagnostics;
                assert!(alone.contains(own), "{program} {format}: {alone}");
                let received = search.run(&["6", format], true);
                assert_eq!(received.diagnostics, table, "{program} [6, {format}]");
                assert!(
                    received.later[1].contains(own),
                    "{program} [6, {format}]: {received:?}"
                );
                let dropped = search.run(&["6", format], false).diagnostics;
                assert_eq!(dropped, table, "{program} [6, {format}] without receivers");
                let turned = search.run(&[format, "6"], false).diagnostics;
                assert_eq!(turned, alone, "{program} [{format}, 6] without receivers");
            }
        }
    }
}

// A line that a format wrote to its receiver alone is no copy, also where that format writes the
// diagnostics later in the call and where the line equals one that the run of every format writes
// (`LaterPosts::copied`). BLASTX's outfmt 6 leads the first query batch, whose archive (outfmt 11)
// posts the byte 0x81 of the subject's title to its receiver; outfmt 6 stops in the second batch,
// and the archive leads from there, whose post of that batch's request goes to the diagnostics too.
// The search strategy's file posts that title too, in the run of every format, and each post ends
// with the title's line: a caller that took the archive's whole receiver off the diagnostics took a
// line of the strategy's posts with it.
#[test]
fn a_line_of_a_receiver_alone_that_equals_one_of_every_formats_run_is_no_copy() {
    use super::support::{assert_marked_receivers_as_alone, search_called, temp_path};
    let stopping = stopping_blastx("own_line");
    let subject = std::fs::read(&stopping.subject.0).expect("subject");
    let subject = [&b">s1 bad x\x81y title"[..], &subject[b">s1".len()..]].concat();
    std::fs::write(&stopping.subject.0, subject).expect("subject");
    // The first query's 10,002 letters fill the first batch.
    let filler = vec![b'N'; 10_002];
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/outfmt0");
    let stops = super::support::read_records(&fixture.join("x2g_c0054_q.fna")).remove(0);
    let queries = TempFasta::new("own_line.fna", &[("q0", &filler[..]), ("q1", stops.seq())]);
    let strategy = TempFasta(temp_path("own_line.asn"));
    let paths = [&queries, &stopping.subject, &strategy].map(|file| file.0.display().to_string());
    let mut argv = vec![
        "losat", "blastx", "-query", &paths[0], "-subject", &paths[1],
    ];
    argv.extend(["-export_search_strategy", &paths[2]]);
    argv.extend(stopping.extra);
    let formats = [("6", true), ("11", true)];
    let mut later = vec![Vec::new(); formats.len()];
    let called = search_called(&argv, &formats, false, Some(&mut later), None);
    let received = &called.received[1];
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    let what = format!(
        "refused {:?}, diagnostics {:?}, the archive's receiver {:?} with the copies {:?}",
        called.refused,
        text(&called.posts),
        text(&received.own),
        received.copied
    );
    assert!(
        called.refused[0].is_some() && called.refused[1].is_none(),
        "{what}"
    );
    let title = received
        .own
        .split_inclusive(|&byte| byte == b'\n')
        .next_back();
    let title = title.expect("the archive's post");
    let held = |text: &[u8]| {
        text.split_inclusive(|&byte| byte == b'\n')
            .filter(|line| *line == title)
            .count()
    };
    let (own, copied) = (
        held(&received.own),
        received.copies().map(held).sum::<usize>(),
    );
    assert_eq!((own, copied), (2, 1), "{what}");
    assert!(held(&called.posts) > own, "{what}");
    assert_marked_receivers_as_alone(&argv, &formats);
}

// Where the call's first format ended in its run alone, the text of a format that the shared search
// served holds that search's common lines (`LaterPosts::alone`), also those written after the first
// format's stop. BLASTX's outfmt 6 stops in the second query batch, and the shared search goes on with
// outfmt 5 and 11: the reader's warning of the third batch's hyphen is in no line of outfmt 6's run,
// which is the call's diagnostics.
#[test]
fn a_served_format_has_the_common_lines_after_the_first_formats_stop() {
    use super::support::{call_with_receivers_as_alone, search_called};
    let stopping = stopping_blastx("after_stop");
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/outfmt0");
    let stops = super::support::read_records(&fixture.join("x2g_c0054_q.fna")).remove(0);
    // 10,002 letters fill a batch: the first, and the second after the query that outfmt 6 stops at.
    let filler = vec![b'N'; 10_002];
    let queries: [(&str, &[u8]); 4] = [
        ("q0", &filler),
        ("q1", stops.seq()),
        ("q2", &filler),
        ("q3", b"ACGT-ACGTTGCAAGGCTTACCGATCGGAT"),
    ];
    let queries = TempFasta::new("after_stop.fna", &queries);
    let paths = [&queries, &stopping.subject].map(|file| file.0.display().to_string());
    let mut argv = vec![
        "losat", "blastx", "-query", &paths[0], "-subject", &paths[1],
    ];
    argv.extend(stopping.extra);
    let hyphens = |posts: &[u8]| {
        String::from_utf8_lossy(posts)
            .matches("Hyphens are invalid")
            .count()
    };
    for (outfmt, warnings) in [("6", 0), ("5", 1), ("11", 1)] {
        let alone = search_called(&argv, &[(outfmt, false)], false, None, None);
        assert_eq!(hyphens(&alone.posts), warnings, "outfmt {outfmt} alone");
    }
    for formats in [
        &[("6", true), ("5", true)][..],
        &[("6", true), ("11", true)],
    ] {
        let (called, later) = call_with_receivers_as_alone(&argv, formats);
        assert_eq!(hyphens(&called.posts), 0, "{formats:?}: the diagnostics");
        assert_eq!(hyphens(&later[1]), 1, "{formats:?}: the served format");
        assert!(called.received[1].alone.is_some(), "{formats:?}");
    }
}

/// A BLASTX search whose first query record has no residues and whose second query gives an HSP
/// of length 0 (`tests/fasta/outfmt0/x2g_c0054`, line RG's item X2g): outfmt 6, 7 and 0 stop at
/// it, after the warning of the first query, and outfmt 5 goes on.
fn stopping_blastx(name: &str) -> Search {
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/outfmt0");
    let query = super::support::read_records(&fixture.join("x2g_c0054_q.fna")).remove(0);
    let subject = super::support::read_records(&fixture.join("x2g_c0054_s.faa")).remove(0);
    Search {
        program: "blastx",
        query: TempFasta::new(
            &format!("{name}_query.fna"),
            &[("qempty", &[][..]), ("q1", query.seq())],
        ),
        subject: TempFasta::new(&format!("{name}_subject.faa"), &[("s1", subject.seq())]),
        extra: &[
            "-ungapped",
            "-comp_based_stats",
            "0",
            "-window_size",
            "0",
            "-word_size",
            "5",
            "-threshold",
            "1",
            "-evalue",
            "1e5",
            "-seg",
            "no",
        ],
    }
}
