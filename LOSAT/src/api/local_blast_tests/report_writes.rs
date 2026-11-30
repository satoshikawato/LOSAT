//! A database search's pairwise report reaches the command line's `-out` stream
//! (`report::ostream::ReportStream::file`, which `ReportStream::of_cli` makes for `-out`) in
//! NCBI's insertions, so the stream's file buffer writes it in the calls that NCBI BLAST+ 2.17.0
//! makes (`tests/fixtures/stdio_buffer/ncbi_db_search_out_writes.tsv`), at 1 and 4 threads.

use std::sync::{Arc, Mutex};

use super::support::reader_records;
use crate::api::local_blast::{
    run_local_database_blastn, run_local_database_blastx, run_local_database_tblastn,
    run_local_database_tblastx, OutputSink, ReportOutputs,
};
use crate::api::QueryEnd;
use crate::blastinput::fasta_reader::ReaderConfig;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::{try_parse_from, Cli, Commands};
use crate::report::ostream::{ReportStream, Site, WriteSizes};

/// The sizes of the write calls that `program`'s report of `query` against `database` with
/// `arguments` (`-outfmt N` first) at `threads` threads makes to the `-out` stream.
fn out_writes(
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
    let mut stream = ReportStream::file(
        Box::new(WriteSizes(sizes.clone())),
        stream_name,
        Site::of_format(arguments[1].parse().unwrap()),
    );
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1435-1470
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3570-3606
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1486-1545
// Line RG item T8g: every row of the table, the pairwise reports (outfmt 0, 1, 2, `-html`,
// `-line_length 3000`) of blastn, blastx, tblastn and tblastx, whose insertions cross the file
// buffer's 8,191 bytes 21 times (one gathered write of what the buffer holds and the insertion;
// blastx's 8,191 is the byte that fills it), and whose row sets of `-line_length 3000` are longer
// than the buffer, are written in NCBI's write calls at 1 and 4 threads. Only the first write
// differs, by the bytes that LOSAT's version line (the program's name, then LOSAT and its version
// in parentheses) adds to NCBI's (the name, then 2.17.0+): a flush follows it, so it moves no
// later write.
#[test]
fn a_database_searchs_pairwise_report_is_written_to_the_out_file_where_ncbis_is() {
    let table = include_str!("../../../tests/fixtures/stdio_buffer/ncbi_db_search_out_writes.tsv");
    let growth = " (LOSAT )".len() + env!("CARGO_PKG_VERSION").len() - " 2.17.0+".len();
    let mut rows = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let [program, database, query, arguments, writes] =
            line.split('\t').collect::<Vec<_>>()[..]
        else {
            panic!("a row of five columns: {line}")
        };
        let arguments: Vec<&str> = arguments.split(' ').collect();
        let ncbi: Vec<usize> = writes
            .split(',')
            .map(|size| size.parse().unwrap())
            .collect();
        for threads in ["1", "4"] {
            let context = format!("{program} {arguments:?} -num_threads {threads}");
            let mut losat = out_writes(program, database, query, &arguments, threads);
            assert_eq!(losat.first(), Some(&(ncbi[0] + growth)), "{context}");
            losat[0] = ncbi[0];
            assert_eq!(losat, ncbi, "{context}");
        }
        rows += 1;
    }
    assert_eq!(rows, 9);
}
