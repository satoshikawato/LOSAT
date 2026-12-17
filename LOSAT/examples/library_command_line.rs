//! A search through the library API, with the arguments of the command line.
//!
//! ```text
//! cargo run --release --example library_command_line -- blastn -db nt -query query.fna -outfmt 6
//! ```
//!
//! Reads the query and subject files into memory (not for `-dryrun`, as the command line; a PSSM
//! query, `-in_pssm`, is the file's name, `Inputs::pssm`; so is psiblast's alignment query,
//! `-in_msa`, `Inputs::msa`; psiblast's PHI-BLAST pattern file, `-phi_pattern`, is read into
//! memory, `Inputs::phi_pattern`), searches with `losat::api::run`, or
//! `run_to_file` with `-out`, and writes the search's warnings and a failure's message to standard
//! error, so that a run compares with `losat <program>` with the same arguments
//! (`tests/db_search_fixtures.py check --library`). `makeblastdb`, `blastdbcmd`, `dustmasker`,
//! `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex` and `blast_formatter` go to
//! their functions, with the standard streams of this process
//! (`tests/masker_fixtures.rs`). A failure ends with status 1, whatever the command line's
//! status for it.
//!
//! A test-only use of the example (`tests/multi_format_diff.py`): `-outfmt` may be given several
//! times, each value one `(outfmt, writer)` of one `run` call, so that the formats of a call can be
//! compared with each format alone. The several formats need `-out`: the report of the n-th
//! `-outfmt` (n from 1) goes to the file `<out>.<n>`, which keeps what the call wrote before a
//! failure. A single `-outfmt` behaves as it always did (`-out` is the file itself, standard
//! output without it).

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use losat::api::{
    read_input_file, read_input_records, run, run_blast_formatter, run_blastdbcmd,
    run_convert2blastmask, run_dustmasker, run_makeblastdb, run_makembindex, run_segmasker,
    run_to_file, run_windowmasker, validate, Error, Inputs, Program, Role,
};

fn main() -> ExitCode {
    match search() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            let mut stderr = std::io::stderr();
            let _ = stderr.write_all(error.message());
            if !error.message().is_empty() && !error.message().ends_with(b"\n") {
                let _ = stderr.write_all(b"\n");
            }
            ExitCode::FAILURE
        }
    }
}

/// A tool's standard error, which notes whether the tool wrote to it.
struct Noted {
    stderr: std::io::Stderr,
    wrote: bool,
}

impl Write for Noted {
    fn write(&mut self, buffer: &[u8]) -> std::io::Result<usize> {
        let written = self.stderr.write(buffer)?;
        self.wrote |= written > 0;
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.stderr.flush()
    }
}

/// A tool has written its failure to standard error, so `main` adds nothing: the error of its
/// run, and NCBI's argument reader's report or LOSAT's refusal of makeblastdb's argv, which the
/// tool writes as the command line does (`wrote`). A tool writes its help (`-h`, `-help`) to its
/// output and succeeds, as the command line.
fn reported(result: Result<(), Error>, wrote: bool) -> Result<(), Error> {
    match result {
        Err(Error::Search(_)) => Err(Error::Search(Vec::new())),
        Err(Error::Argv(_)) if wrote => Err(Error::Argv(Vec::new())),
        other => other,
    }
}

fn search() -> Result<(), Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((program, words)) = args.split_first() else {
        return Err(Error::Argv(
            "usage: library_command_line <program> -query <file> -db <db> [options...]".into(),
        ));
    };
    // The tools take the command line's words as they are.
    let words_of_tool: Vec<&str> = words.iter().map(String::as_str).collect();
    let tool = match program.as_str() {
        "blastdbcmd" => run_blastdbcmd,
        "makeblastdb" => run_makeblastdb,
        "dustmasker" => run_dustmasker,
        "segmasker" => run_segmasker,
        "windowmasker" => run_windowmasker,
        "convert2blastmask" => run_convert2blastmask,
        "makembindex" => run_makembindex,
        "blast_formatter" => run_blast_formatter,
        _ => return search_program(program, words),
    };
    let (mut stdin, mut stdout) = (std::io::stdin(), std::io::stdout());
    let mut stderr = Noted {
        stderr: std::io::stderr(),
        wrote: false,
    };
    let result = tool(&words_of_tool, &mut stdin, &mut stdout, &mut stderr);
    let _ = stdout.flush();
    reported(result, stderr.wrote)
}

/// A search of `program` with the command line's words.
fn search_program(program: &str, words: &[String]) -> Result<(), Error> {
    let program: Program = program.parse()?;
    let (mut db, mut subject, mut query, mut out) = (None, None, None, None);
    let mut outfmts: Vec<&str> = Vec::new();
    let (mut pssm, mut msa, mut pattern) = (None, None, None);
    let mut options: Vec<&str> = Vec::new();
    let mut words = words.iter().map(String::as_str);
    while let Some(word) = words.next() {
        match word {
            "-db" => db = words.next(),
            "-subject" => subject = words.next(),
            "-query" => query = words.next(),
            "-in_pssm" => pssm = words.next(),
            "-in_msa" => msa = words.next(),
            "-phi_pattern" => {
                pattern = Some(
                    words
                        .next()
                        .ok_or_else(|| Error::Argv("-phi_pattern requires a file".into()))?,
                )
            }
            "-out" => out = words.next(),
            "-outfmt" => outfmts.push(words.next().unwrap_or("0")),
            option => options.push(option),
        }
    }
    let search = validate(program, &options)?;
    // A dry run reads no input, as the command line's does not (`Search::dry_run`).
    let dry_run = search.dry_run();
    // The query is records, a PSSM file or an alignment file (`Inputs::new`, `Inputs::pssm`,
    // `Inputs::msa`), never two of them.
    let query_file = match (pssm, msa) {
        (Some(_), Some(_)) => {
            return Err(Error::Argv(
                "-in_pssm and -in_msa are two queries: give one".into(),
            ))
        }
        (Some(file), None) => Some((file, true)),
        (None, Some(file)) => Some((file, false)),
        (None, None) => None,
    };
    let query = match (query, query_file) {
        (Some(_), Some(_)) => {
            return Err(Error::Argv(
                "-query and -in_pssm or -in_msa are two queries: give one".into(),
            ))
        }
        (Some(query), None) => query,
        (None, Some(_)) => "",
        (None, None) if dry_run => "",
        (None, None) => return Err(Error::Argv("-query is required".into())),
    };
    let read = |role, name: &str| match dry_run {
        true => Ok(Vec::new()),
        false => read_input_file(role, Path::new(name)),
    };
    let query_bytes = match query_file {
        Some(_) => Vec::new(),
        None => read(Role::Query, query)?,
    };
    let subject_bytes = match subject {
        Some(subject) => read(Role::Subject, subject)?,
        None => Vec::new(),
    };
    // The query records before a reader's error, with the error, which the search meets in its
    // query batch as the command line does (`read_input_records`).
    let records = read_input_records(&search, &query_bytes, &subject_bytes)?;
    let inputs = match (db, subject, query_file) {
        (Some(db), _, Some((file, true))) => Inputs::pssm_database(Path::new(file), db),
        (Some(db), _, Some((file, false))) => Inputs::msa_database(Path::new(file), db),
        (Some(db), _, None) => records.database(db).named(query, db),
        (None, Some(subject), Some((file, true))) => {
            Inputs::pssm(Path::new(file), &records.subject).named(query, subject)
        }
        (None, Some(subject), Some((file, false))) => {
            Inputs::msa(Path::new(file), &records.subject).named(query, subject)
        }
        (None, Some(subject), None) => records.inputs().named(query, subject),
        (None, None, Some((file, true))) if dry_run => Inputs::pssm(Path::new(file), &[]),
        (None, None, Some((file, false))) if dry_run => Inputs::msa(Path::new(file), &[]),
        (None, None, None) if dry_run => Inputs::new(&[], &[]),
        (None, None, _) => {
            return Err(Error::Argv("-db or -subject is required".into()));
        }
    };
    // The pattern file's bytes (`Inputs::phi_pattern`); one that cannot be read is the command
    // line's error for it.
    let pattern_bytes = match pattern {
        Some(file) => Some(std::fs::read(file).map_err(|_| {
            Error::Argv(
                format!("Argument \"phi_pattern\". File is not accessible:  `{file}'").into(),
            )
        })?),
        None => None,
    };
    let inputs = match pattern_bytes.as_deref() {
        Some(bytes) => inputs.phi_pattern(bytes),
        None => inputs,
    };
    let mut stderr = std::io::stderr();
    match (out, outfmts.as_slice()) {
        (Some(path), [] | [_]) => run_to_file(
            &search,
            inputs,
            outfmts.first().copied().unwrap_or("0"),
            Path::new(path),
            &mut stderr,
        ),
        (None, [] | [_]) => {
            let mut stdout = std::io::stdout();
            let outfmt = outfmts.first().copied().unwrap_or("0");
            run(&search, inputs, &mut [(outfmt, &mut stdout)], &mut stderr)
        }
        (None, _) => Err(Error::Argv("several -outfmt need -out".into())),
        (Some(path), formats) => {
            // The files are made before the call, so that a refused call leaves what it wrote.
            let mut files = Vec::new();
            for number in 1..=formats.len() {
                let name = format!("{path}.{number}");
                let file = std::fs::File::create(&name).map_err(|error| {
                    Error::Argv(format!("cannot create {name}: {error}").into())
                })?;
                files.push(file);
            }
            let mut reports: Vec<(&str, &mut (dyn Write + Send))> = formats
                .iter()
                .copied()
                .zip(files.iter_mut())
                .map(|(outfmt, file)| (outfmt, file as &mut (dyn Write + Send)))
                .collect();
            run(&search, inputs, &mut reports, &mut stderr)
        }
    }
}
