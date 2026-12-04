//! A database search's report reaches the command line's report stream in NCBI's insertions, so
//! the stream writes it in the calls that NCBI BLAST+ 2.17.0 makes, at 1 and 4 threads: to the
//! `-out` file (`report::ostream::ReportStream::file`, which `ReportStream::of_cli` makes for
//! `-out`; `tests/fixtures/stdio_buffer/ncbi_db_search_out_writes.tsv`), and to standard output
//! on a pipe and on a terminal (`ReportStream::standard_output`;
//! `tests/fixtures/stdio_buffer/ncbi_db_search_stdout_writes.tsv`).

use std::sync::{Arc, Mutex};

use super::support::{reader_records, temp_path};
use crate::api::local_blast::{
    run_local_database_blastn, run_local_database_blastx, run_local_database_tblastn,
    run_local_database_tblastx, OutputSink, ReportOutputs,
};
use crate::api::QueryEnd;
use crate::blastinput::fasta_reader::ReaderConfig;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::{try_parse_from, Cli, Commands, NcbiStdio};
use crate::report::ostream::{ReportStream, Site, WriteSizes, OUT_FILE_DEVICE};

/// The sizes of the write calls that `program`'s report of `query` against `database` with
/// `arguments` (`-outfmt N` first) at `threads` threads makes to the report stream on `device`:
/// `file` (the `-out` file), `pipe` (standard output on a pipe of `st_blksize` 4,096) or `pty`
/// (standard output on a terminal of `st_blksize` 1,024).
fn report_writes(
    device: &str,
    program: &str,
    database: &str,
    query: &str,
    arguments: &[&str],
    threads: &str,
) -> Vec<usize> {
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let (name, stream_name, protein) = match program {
        "blastn" => ("BLASTN", "blastn", false),
        "blastx" => ("BLASTX", "blastx", false),
        "tblastn" => ("TBLASTN", "tblastn", true),
        _ => ("TBLASTX", "tblastx", false),
    };
    let records = reader_records(
        &manifest.join(query),
        ReaderConfig::query(name, protein, true),
    );
    let database = manifest.join(database).display().to_string();
    let mut argv = vec!["losat", program, "-db", &database, "-num_threads", threads];
    argv.extend_from_slice(arguments);
    let context = format!("{argv:?}");
    let cli: Cli = try_parse_from(argv).expect("argv");
    let sizes = Arc::new(Mutex::new(Vec::new()));
    let (sink, site) = (
        Box::new(WriteSizes(sizes.clone())),
        Site::of_format(arguments[1].parse().unwrap()),
    );
    let mut stream = match device {
        "file" => ReportStream::file(sink, stream_name, site),
        "pipe" => ReportStream::standard_output_on(
            sink,
            NcbiStdio::Cout {
                block: 4096,
                lines: false,
            },
            stream_name,
            site,
        ),
        "pty" => ReportStream::standard_output_on(
            sink,
            NcbiStdio::Cout {
                block: 1024,
                lines: true,
            },
            stream_name,
            site,
        ),
        _ => unreachable!("a device of the tables"),
    };
    let mut diagnostics = Vec::new();
    let result = {
        let mut outputs = ReportOutputs::single(
            arguments[1],
            OutputSink::Report(&mut stream),
            &mut diagnostics,
        );
        let (end, settings) = (QueryEnd::Input, ApplicationSettings::default());
        match cli.command {
            Commands::Blastn(args) => {
                run_local_database_blastn(args, &records, &end, settings, &mut outputs)
            }
            Commands::Blastx(args) => {
                run_local_database_blastx(args, &records, &end, settings, &mut outputs)
            }
            Commands::Tblastn(args) => {
                run_local_database_tblastn(args, &records, &end, settings, &mut outputs)
            }
            Commands::Tblastx(args) => {
                run_local_database_tblastx(args, &records, &end, settings, &mut outputs)
            }
            _ => unreachable!("a program of the table"),
        }
    };
    stream
        .finish(result)
        .unwrap_or_else(|error| panic!("{context}: {error:#}"));
    drop(stream);
    let sizes = sizes.lock().unwrap().clone();
    sizes
}

/// The sizes of the write calls that the command line's run of `program` with the words `words`
/// (`-num_threads` `threads` added where it is `Some`: blast_formatter takes none) makes to its
/// `-out` file, run in this process with a device that keeps them
/// (`report::ostream::OUT_FILE_DEVICE`) in place of the file.
fn command_line_out_writes(program: &str, words: &[String], threads: Option<&str>) -> Vec<usize> {
    let out = temp_path(&format!("{program}_out_writes"));
    let out_name = out.display().to_string();
    let mut words: Vec<&str> = words.iter().map(String::as_str).collect();
    if let Some(threads) = threads {
        words.extend(["-num_threads", threads]);
    }
    words.extend(["-out", &out_name]);
    let context = format!("{program} {words:?}");
    let sizes = Arc::new(Mutex::new(Vec::new()));
    let device: Box<dyn std::io::Write + Send> = Box::new(WriteSizes(sizes.clone()));
    OUT_FILE_DEVICE.with(|cell| *cell.borrow_mut() = Some(device));
    let result = if program == "blast_formatter" {
        let words: Vec<std::ffi::OsString> = words.iter().map(Into::into).collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status =
            crate::blast_formatter::run_with(&words, &mut std::io::empty(), &mut out, &mut err);
        (status == 0)
            .then_some(())
            .ok_or_else(|| String::from_utf8_lossy(&err).into_owned())
    } else {
        let cli: Cli = try_parse_from(["losat", program].into_iter().chain(words.iter().copied()))
            .expect("argv");
        let settings = ApplicationSettings::default();
        match cli.command {
            Commands::Blastn(args) => crate::algorithm::blastn::run(args, settings),
            Commands::Blastp(args) => crate::algorithm::blastp::run(args, settings),
            Commands::Psiblast(args) => crate::algorithm::psiblast::run(args, settings),
            Commands::Deltablast(args) => crate::algorithm::deltablast::run(args, settings),
            Commands::Rpsblast(args) => crate::algorithm::rpsblast::run(args, settings),
            Commands::Rpstblastn(args) => crate::algorithm::rpstblastn::run(args, settings),
            _ => unreachable!("a program of the table"),
        }
        .map_err(|error| format!("{error:#}"))
    };
    let unused = OUT_FILE_DEVICE.with(|cell| cell.borrow_mut().take());
    let _ = std::fs::remove_file(&out);
    result.unwrap_or_else(|error| panic!("{context}: {error}"));
    assert!(unused.is_none(), "{context}: the run opened no -out file");
    let sizes = sizes.lock().unwrap().clone();
    sizes
}

/// The words of `text`, split at its spaces; a word in double quotes keeps its spaces (an
/// `-outfmt` of fields).
fn words(text: &str) -> Vec<String> {
    let mut words = Vec::new();
    let mut rest = text.trim();
    while !rest.is_empty() {
        let (word, tail) = match rest.strip_prefix('"') {
            Some(quoted) => quoted.split_once('"').expect("a closing quote"),
            None => rest.split_once(' ').unwrap_or((rest, "")),
        };
        words.push(word.to_string());
        rest = tail.trim_start();
    }
    words
}

/// Checks that each row of `table` (its `#` lines are notes: program, database, query,
/// arguments, NCBI's write sizes; first the device where `device` is `None`) is written to its
/// device in NCBI's write calls at 1 and 4 threads. Only the first write of a pairwise report
/// (outfmt 0 to 4) differs, by the bytes that LOSAT's version line (the program's name, then LOSAT
/// and its version in parentheses) adds to NCBI's (the name, then 2.17.0+): a flush follows it,
/// so it moves no later write. Returns the number of rows.
fn check_table(table: &str, device: Option<&str>) -> usize {
    let growth = " (LOSAT )".len() + env!("CARGO_PKG_VERSION").len() - " 2.17.0+".len();
    let mut rows = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let mut columns: Vec<&str> = line.split('\t').collect();
        let device = device.unwrap_or_else(|| columns.remove(0));
        let [program, database, query, arguments, writes] = columns[..] else {
            panic!("a row of five columns after its device: {line}")
        };
        let arguments: Vec<&str> = arguments.split(' ').collect();
        let ncbi: Vec<usize> = writes
            .split(',')
            .map(|size| size.parse().unwrap())
            .collect();
        let pairwise = arguments[1].parse::<i32>().unwrap() <= 4;
        let first = ncbi[0] + if pairwise { growth } else { 0 };
        for threads in ["1", "4"] {
            let context = format!("{device} {program} {arguments:?} -num_threads {threads}");
            let mut losat = report_writes(device, program, database, query, &arguments, threads);
            assert_eq!(losat.first(), Some(&first), "{context}");
            losat[0] = ncbi[0];
            assert_eq!(losat, ncbi, "{context}");
        }
        rows += 1;
    }
    rows
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1435-1470
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3570-3606
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1486-1545
// Line RG item T8g: every row of the table, the pairwise reports (outfmt 0, 1, 2, `-html`,
// `-line_length 3000`) of blastn, blastx, tblastn and tblastx, whose insertions cross the file
// buffer's 8,191 bytes 21 times (one gathered write of what the buffer holds and the insertion;
// blastx's 8,191 is the byte that fills it), and whose row sets of `-line_length 3000` are longer
// than the buffer, are written to the `-out` file in NCBI's write calls (`check_table`).
#[test]
fn a_database_searchs_pairwise_report_is_written_to_the_out_file_where_ncbis_is() {
    let table = include_str!("../../../tests/fixtures/stdio_buffer/ncbi_db_search_out_writes.tsv");
    assert_eq!(check_table(table, Some("file")), 9);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1109
// (Also `showalign.cpp:1435-1470` and `blast_format.cpp:1486-1545`, cited above.)
// Line RG item T8g: blastn's pairwise report (outfmt 0) and rows (outfmt 6) are written to
// standard output in NCBI's write calls on a pipe, where a write ends at each 4,096 bytes and at
// each flush, and on a terminal, where glibc's line buffering also ends one at each insertion that
// holds a newline (272 and 747 writes): every line's insertions end where NCBI's do.
#[test]
fn a_database_searchs_report_is_written_to_a_pipe_and_a_terminal_where_ncbis_is() {
    let table =
        include_str!("../../../tests/fixtures/stdio_buffer/ncbi_db_search_stdout_writes.tsv");
    assert_eq!(check_table(table, None), 4);
}
