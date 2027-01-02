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
//! `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`,
//! `blastdb_aliastool`, `blastdbcheck`, `blast_formatter` and `rpsbproc` go to their functions,
//! with the standard streams of this process (the tools' fixture tests, `tests/masker_fixtures.rs`
//! among them). A failure ends with the command line's status for it
//! (`Error::exit_status`), but for a call of LOSAT Web's form (below), whose failure ends with 1.
//!
//! A test-only use of the example (`tests/multi_format_diff.py`): `-outfmt` may be given several
//! times, each value one `(outfmt, writer)` of one `run` call, so that the formats of a call can be
//! compared with each format alone. The several formats need `-out`: the report of the n-th
//! `-outfmt` (n from 1) goes to the file `<out>.<n>`, which keeps what the call wrote before a
//! failure. A single `-outfmt` behaves as it always did (`-out` is the file itself, standard
//! output without it).
//!
//! `-outfmt_alone` (same use, with `-out`) gives a format that fails alone: the call is one
//! `run_local` call of LOSAT Web's form, through the entries that LOSAT Web's adapter calls
//! (`losat::web_adapter`: `run_database` for `-db`, else the program's `run_local_<program>` for
//! records), its formats in the order of their words, each
//! `-outfmt_alone` failing alone (`FormatRefusal::FailsAlone`) and each `-outfmt` failing the call
//! (`FormatRefusal::FailsCall`: the argv's own format). The argv is parsed with the first
//! `-outfmt`, or with `-outfmt_own` where the call does not write the argv's own format (LOSAT
//! Web's call of the other hit list size); `-outfmt_own` alone makes no format. A format that
//! failed alone has its error in the file `<out>.<n>.refused`; what the call wrote of it stays in
//! `<out>.<n>`, which the caller drops. What the call posts for a format besides its standard
//! error (the diagnostics, its first format's posts), the format's receiver
//! (`ReportOutputs::later_warnings`, which LOSAT Web adds to stream 3 after the diagnostics), goes
//! to `<out>.<n>.posts` where it is not empty, and the lines of it that the diagnostics hold too
//! (`LaterPosts::copies`) to `<out>.<n>.copied`, likewise. Where the caller has the format's
//! whole standard error in place of it (`LaterPosts::alone`: the format ended in its run alone, the
//! archive's in `rerun_archives`, or the call's first format did), it goes to `<out>.<n>.rerun`
//! and, of it, what its reports write to `<out>.<n>.rerun_posts`, each also where it is empty. A
//! failed call has its error also in `<out>.error`, and `<out>.silent` where the run ended without
//! a post (`NativeError::silent_end`), an end LOSAT Web's adapter does not have. The records are read as
//! LOSAT Web's adapter reads them (`SearchReading` with what the argv writes of them), and no
//! check of the records for the formats (`run`'s) comes before the call, as the adapter makes none
//! of the library's.

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use losat::api::{
    read_input_file, read_input_records, run, run_blast_formatter, run_blastdb_aliastool,
    run_blastdbcheck, run_blastdbcmd, run_convert2blastmask, run_dustmasker, run_makeblastdb,
    run_makembindex, run_makeprofiledb, run_rpsbproc, run_segmasker, run_to_file, run_windowmasker,
    validate, Error, Inputs, Program, Role,
};

/// The end of a run that failed: what `main` writes to standard error, and its exit status.
struct Ended {
    message: Vec<u8>,
    status: i32,
}

impl From<Error> for Ended {
    fn from(error: Error) -> Self {
        Ended {
            message: error.message().to_vec(),
            status: error.exit_status(),
        }
    }
}

fn main() -> ExitCode {
    match search() {
        Ok(()) => ExitCode::SUCCESS,
        Err(Ended { message, status }) => {
            let mut stderr = std::io::stderr();
            let _ = stderr.write_all(&message);
            if !message.is_empty() && !message.ends_with(b"\n") {
                let _ = stderr.write_all(b"\n");
            }
            // The error's exit status, in the 8 bits of one.
            ExitCode::from(status as u8)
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
fn reported(result: Result<(), Error>, wrote: bool) -> Result<(), Ended> {
    result.map_err(|error| {
        let written = matches!(error, Error::Search(_)) || wrote;
        let mut ended = Ended::from(error);
        if written {
            ended.message.clear();
        }
        ended
    })
}

fn search() -> Result<(), Ended> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((program, words)) = args.split_first() else {
        return Err(Error::Argv(
            "usage: library_command_line <program> -query <file> -db <db> [options...]".into(),
        )
        .into());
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
        "makeprofiledb" => run_makeprofiledb,
        "blastdb_aliastool" => run_blastdb_aliastool,
        "blastdbcheck" => run_blastdbcheck,
        "blast_formatter" => run_blast_formatter,
        "rpsbproc" => run_rpsbproc,
        _ => return Ok(search_program(program, words)?),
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
    // The command line's words, which a call of LOSAT Web's form parses (`web_words`).
    let argv_words = words;
    let (mut db, mut subject, mut query, mut out) = (None, None, None, None);
    let mut outfmts: Vec<&str> = Vec::new();
    // By format: whether it fails alone (`-outfmt_alone`).
    let mut alone: Vec<bool> = Vec::new();
    // The argv's own format of a call of LOSAT Web's form that does not write it (`-outfmt_own`).
    let mut own = None;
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
            // The other programs' parser knows no such option, and refuses it.
            "-phi_pattern" if program == Program::Psiblast => {
                pattern = Some(
                    words
                        .next()
                        .ok_or_else(|| Error::Argv("-phi_pattern requires a file".into()))?,
                )
            }
            "-out" => out = words.next(),
            "-outfmt" | "-outfmt_alone" => {
                outfmts.push(words.next().unwrap_or("0"));
                alone.push(word == "-outfmt_alone");
            }
            "-outfmt_own" => own = words.next(),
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
    if alone.contains(&true) || own.is_some() {
        let path = out.ok_or_else(|| Error::Argv("-outfmt_alone needs -out".into()))?;
        let own = own.or_else(|| {
            outfmts
                .iter()
                .zip(&alone)
                .find_map(|(outfmt, alone)| (!alone).then_some(*outfmt))
        });
        let call = WebCall {
            formats: &outfmts,
            alone: &alone,
            path,
        };
        let inputs = WebInputs {
            query: &query_bytes,
            subject: &subject_bytes,
            database: db.is_some(),
        };
        return web_call(program, &web_words(argv_words, own), own, inputs, call);
    }
    // The query records before a reader's error, with the error, which the search meets in its
    // query batch as the command line does (`read_input_records`).
    let records = read_input_records(&search, &query_bytes, &subject_bytes)?;
    let inputs = match (db, subject, query_file) {
        (Some(db), _, Some((file, true))) => Inputs::pssm_database(Path::new(file), db),
        (Some(db), _, Some((file, false))) => Inputs::msa_database(Path::new(file), db),
        (Some(db), _, None) => records.database(db).named(query, db),
        (None, Some(subject), Some((file, true))) => {
            records.pssm(Path::new(file)).named(query, subject)
        }
        (None, Some(subject), Some((file, false))) => {
            records.msa(Path::new(file)).named(query, subject)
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
            let mut files = report_files(path, formats.len())?;
            let mut reports = reports(formats, &mut files);
            run(&search, inputs, &mut reports, &mut stderr)
        }
    }
}

/// The files `<path>.<n>` of `count` reports, made before the call, so that a refused call leaves
/// what it wrote.
fn report_files(path: &str, count: usize) -> Result<Vec<std::fs::File>, Error> {
    (1..=count)
        .map(|number| {
            let name = format!("{path}.{number}");
            std::fs::File::create(&name)
                .map_err(|error| Error::Argv(format!("cannot create {name}: {error}").into()))
        })
        .collect()
}

/// The `(outfmt, writer)` pairs of a call: each format's file.
fn reports<'a>(
    formats: &[&'a str],
    files: &'a mut [std::fs::File],
) -> Vec<(&'a str, &'a mut (dyn Write + Send))> {
    formats
        .iter()
        .copied()
        .zip(files.iter_mut())
        .map(|(outfmt, file)| (outfmt, file as &mut (dyn Write + Send)))
        .collect()
}

/// The formats of a call of LOSAT Web's form (`-outfmt_alone`), in the order of their words: each
/// `-outfmt` value, whether it fails alone, and the `-out` path of their files `<path>.<n>`.
struct WebCall<'a> {
    formats: &'a [&'a str],
    alone: &'a [bool],
    path: &'a str,
}

/// The words of the argv of a call of LOSAT Web's form, after the program's name: the command
/// line's words without the call's formats (`-outfmt`, `-outfmt_alone`, `-outfmt_own`), and the
/// argv's own `-outfmt` `own`, with which LOSAT Web's adapter parses the argv for each of its calls.
fn web_words(words: &[String], own: Option<&str>) -> Vec<String> {
    let mut kept = Vec::new();
    let mut words = words.iter();
    while let Some(word) = words.next() {
        match word.as_str() {
            "-outfmt" | "-outfmt_alone" | "-outfmt_own" => {
                words.next();
            }
            _ => kept.push(word.clone()),
        }
    }
    if let Some(own) = own {
        kept.extend(["-outfmt".to_string(), own.to_string()]);
    }
    kept
}

/// The inputs of a call of LOSAT Web's form: the bytes of the query and subject files, and
/// whether the search is of `-db`.
struct WebInputs<'a> {
    query: &'a [u8],
    subject: &'a [u8],
    database: bool,
}

/// The registry files of the process's file system, which the command line's start reads
/// (`.ncbirc`, the file of `-conffile`).
struct FileSystem;

impl losat::web_adapter::RegistryFiles for FileSystem {
    fn is_file(&self, path: &Path) -> bool {
        path.is_file()
    }

    fn read(&self, path: &Path) -> Option<std::io::Result<Vec<u8>>> {
        let mut file = std::fs::File::open(path).ok()?;
        let mut bytes = Vec::new();
        Some(std::io::Read::read_to_end(&mut file, &mut bytes).map(|_| bytes))
    }
}

/// An observer of the reports' rows that keeps nothing: LOSAT Web's adapter gives the call one
/// (its records of the HSPs' rows), which this caller does not read.
struct Unobserved;

impl losat::web_adapter::FormatObserver for Unobserved {
    fn hsp_begin(&mut self, _format: usize, _hsp: losat::web_adapter::HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: losat::web_adapter::HspIndex) {}
}

/// The bytes of an engine error as the library's `run` gives them (`Error::Search`): the error and
/// its causes joined by `: `, each `NativeError` as the command line writes it.
fn error_bytes(error: &anyhow::Error) -> Vec<u8> {
    let mut bytes = Vec::new();
    for (at, cause) in error.chain().enumerate() {
        if at > 0 {
            bytes.extend_from_slice(b": ");
        }
        match cause.downcast_ref::<losat::web_adapter::NativeError>() {
            Some(native) => bytes.extend_from_slice(&native.text()),
            None => bytes.extend_from_slice(cause.to_string().as_bytes()),
        }
    }
    bytes
}

/// A call of LOSAT Web's form (`-outfmt_alone`), made as LOSAT Web's adapter makes it: the
/// application start in the process's environment and file system (`web_adapter::start_run`) and
/// the argv `words` parsed after it (`try_parse_cli`); psiblast's search as BLASTP's arguments,
/// BLASTN's repeat filter and a `-subject` search's taxonomy database looked up with the start's
/// settings (`give_subject_taxdb`), the ids of the records' reading
/// (`set_id_scope`) of the records `inputs`, read as the adapter reads them (`SearchReading`,
/// the reader of the argv's own format `own`: the archive where it is 11, the search strategy of
/// `-export_search_strategy`); then one call, in the run's pool, of the program's entry that the
/// adapter calls (`run_database` for `-db`, else `run_local_<program>` with the records), whose
/// formats fail alone or fail the call as `call` gives them. The BLAST archive
/// that the argv does not ask for (a `-outfmt_alone 11`, LOSAT Web's stream 13) is the adapter's
/// (`run::record_files`, `run::search` of web/adapter): the records are read for it
/// (`RecordFiles::unasked_archive`, wherever the argv's own format is not 11), and where it shares
/// a psiblast search that makes a PSSM (`joined_archives_of`) and the search stopped it
/// (`joined_ends`), its run alone (`rerun_archives`, the run alone of a joined archive that `api::run` and the
/// adapter use) writes the rest of it after the bytes the search wrote, that run's error failing
/// it alone. Each other format that the call cannot serve takes its run alone
/// (`ReportOutputs::search_formats_alone`, of the argv parsed again: `alone_command`), as the
/// adapter's searches. The reports go to `<path>.<n>` (outfmt 13 and 14 as the command line's
/// `-out`, with their side files next to it), the error of each format that failed alone to
/// `<path>.<n>.refused`, and each format's receiver (`ReportOutputs::later_warnings`) to
/// `<path>.<n>.posts` (`LaterPosts::own`), the lines of it that the diagnostics hold too to
/// `<path>.<n>.copied` (`LaterPosts::copies`) and, where it has them (`LaterPosts::alone`), to
/// `<path>.<n>.rerun` (`whole`) and `<path>.<n>.rerun_posts` (`own`). The call's error is the
/// run's, also in `<path>.error` (`<path>.silent` marks a run that ended without a post).
fn web_call(
    program: Program,
    words: &[String],
    own: Option<&str>,
    inputs: WebInputs<'_>,
    call: WebCall<'_>,
) -> Result<(), Error> {
    use losat::web_adapter::{
        run_database, run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn,
        run_local_tblastx, AlonePosts, Commands, FormatOutput, FormatRefusal, LaterPosts,
        OutputSink, PairwiseHit, ReportOutputs, RunDatabases, RunFiles,
    };
    let name = program.name();
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    let mut stderr = std::io::stderr();
    let variables: Vec<(String, String)> = std::env::vars().collect();
    let variables: Vec<(&str, &str)> = variables
        .iter()
        .map(|(key, value)| (key.as_str(), value.as_str()))
        .collect();
    let mut start = losat::web_adapter::start_run(
        name,
        &words,
        &variables,
        &FileSystem,
        &RunFiles::Disk,
        &mut stderr,
    )
    .map_err(|message| Error::Argv(message.into()))?;
    if let Some(message) = start.ended() {
        return Err(Error::Argv(message.into()));
    }
    let argv = ["losat", name].into_iter().chain(words.iter().copied());
    let cli = losat::web_adapter::try_parse_cli(argv, Some(&mut start))
        .map_err(|error| Error::Argv(losat::web_adapter::argv_message(&error).into()))?;
    let settings = start
        .settings()
        .map_err(|message| Error::Argv(message.into()))?
        .clone();
    let command = cli.command;
    // The argv's command as the call takes it (below), for a format's run alone
    // (`ReportOutputs::search_formats_alone`, as the adapter's searches) and for the joined
    // archive's run alone (`rerun_archives`, made only where it stopped): parsed again.
    let reparsed = |records: &losat::api::InputRecords| -> anyhow::Result<Commands> {
        let argv = ["losat", name].into_iter().chain(words.iter().copied());
        let command = losat::web_adapter::try_parse_cli(argv, None)
            .map_err(|error| anyhow::Error::msg(losat::web_adapter::argv_message(&error)))?
            .command;
        call_command(command, &settings, records)
    };
    // What the run writes of the records, as the adapter's `run::record_files`: the archive where
    // the argv's own format is 11 (none given: 0), else the archive of stream 13 that the Web's every
    // run writes besides the argv's outputs (`run::outputs`).
    let own_archive = own
        .and_then(|own| own.split_whitespace().next())
        .unwrap_or("0")
        == "11";
    let record_files = losat::web_adapter::RecordFiles {
        archive: own_archive,
        strategy: losat::web_adapter::export_search_strategy_of(&command).is_some(),
        unasked_archive: !own_archive,
    };
    let reading = losat::web_adapter::SearchReading::new(
        program,
        &command,
        Some(record_files),
        settings.data_loaders,
    );
    let subject = reading.subject(inputs.subject)?;
    let query = reading.query(inputs.query);
    let records = reading.records(query, subject);
    let database = inputs.database;
    let command = call_command(command, &settings, &records)
        .map_err(|error| Error::Search(error_bytes(&error).into()))?;
    // The database of the call's searches (below), opened once, as the adapter's run holds it.
    let mut databases = RunDatabases::default();
    // The archive that the argv does not ask for (`-outfmt_alone 11`): its position where it shares
    // a psiblast search that makes a PSSM (`joined_archives_of`, the engine's one rule, which the
    // adapter asks too); the command of its run alone is made only where it stopped (`reparsed`, below).
    let unasked_archive =
        |(outfmt, alone): (&&str, &bool)| *alone && outfmt.split_whitespace().next() == Some("11");
    let numbers: Vec<i32> = call
        .formats
        .iter()
        .map(|outfmt| {
            (outfmt.split_whitespace().next())
                .and_then(|number| number.parse().ok())
                .unwrap_or(-1)
        })
        .collect();
    let joined = match &command {
        Commands::Blastp(args) => losat::web_adapter::joined_archives_of(args, &numbers)
            .into_iter()
            .find(|&position| unasked_archive((&call.formats[position], &call.alone[position]))),
        _ => None,
    };
    let threads = match &command {
        Commands::Blastp(args) => args.num_threads,
        Commands::Tblastn(args) => args.num_threads,
        Commands::Blastn(args) => args.num_threads,
        Commands::Tblastx(args) => args.num_threads,
        Commands::Blastx(args) => args.num_threads as usize,
        _ => 1,
    };
    let mut files = report_files(call.path, call.formats.len())?;
    let paths: Vec<std::path::PathBuf> = (1..=call.formats.len())
        .map(|number| format!("{}.{number}", call.path).into())
        .collect();
    let mut later = vec![LaterPosts::default(); call.formats.len()];
    let mut on_hits = |_: std::sync::Arc<Vec<PairwiseHit>>| {};
    let mut observer = Unobserved;
    let mut outputs = ReportOutputs {
        other_outfmts: &[],
        html_posts: None,
        formats: call
            .formats
            .iter()
            .zip(call.alone)
            .zip(files.iter_mut().zip(&paths))
            .map(|((outfmt, alone), (file, path))| FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: match *alone {
                    false => FormatRefusal::FailsCall,
                    true => FormatRefusal::FailsAlone,
                },
                sink: match outfmt.split_whitespace().next() {
                    Some("13" | "14") => OutputSink::File(path),
                    _ => OutputSink::Writer(file),
                },
            })
            .collect(),
        diagnostics: &mut stderr,
        later_warnings: Some(&mut later),
        hits: Some(&mut on_hits),
        observer: Some(&mut observer),
    };
    let (query, end, subject) = (&records.query[..], &records.query_end, &records.subject[..]);
    // The `run_local` call of a command into outputs, as the adapter's `run::search` makes it: the
    // search of the call's formats, a format's run alone, and the joined archive's run alone
    // (below).
    let mut run_search = |command: Commands, outputs: &mut ReportOutputs<'_>| match command {
        command if database => run_database(
            command,
            query,
            end,
            settings.clone(),
            &mut databases,
            outputs,
        ),
        Commands::Blastp(args) => run_local_blastp(args, query, end, subject, "", "", outputs),
        Commands::Tblastn(args) => run_local_tblastn(args, query, end, subject, outputs),
        Commands::Blastn(args) => run_local_blastn(args, query, end, subject, outputs),
        Commands::Tblastx(args) => run_local_tblastx(args, query, end, subject, outputs),
        Commands::Blastx(args) => run_local_blastx(args, query, end, subject, outputs),
        _ => unreachable!("api::Program admits the search programs only, psiblast's as BLASTP's"),
    };
    // Each format that the call cannot serve takes its run alone, of the argv parsed again
    // (`reparsed`) as that run's command (`alone_command`), as the adapter's searches.
    let mut command = Some(command);
    let result = losat::web_adapter::with_run_pool(threads, name, || {
        outputs.search_formats_alone(&mut |place, outputs| match place {
            None => run_search(
                command.take().expect("the call's search runs once"),
                outputs,
            ),
            Some(place) => {
                let alone = reparsed(&records)?;
                run_search(
                    losat::web_adapter::alone_command(alone, place == 0),
                    outputs,
                )
            }
        })
    });
    // The refusals of the formats that failed alone, by format, also where the call failed.
    let mut refused: Vec<Option<anyhow::Error>> = outputs
        .formats
        .iter_mut()
        .map(|format| format.refusal.take_refused())
        .collect();
    drop(outputs);
    // The joined archive's end, as the adapter's `run::search` ends it (`joined_ends`): whole;
    // failed on its own; or stopped after the bytes that the shared search wrote of it, its run
    // alone (`rerun_archives`, of the argv parsed again, `reparsed`, made only where it stopped)
    // writing the rest of it into its file, whose posts are the archive's receiver's
    // (`LaterPosts::alone`), as in the adapter.
    if let (Ok(()), Some(position)) = (&result, joined) {
        let written = files[position].metadata().map_or(0, |file| file.len());
        let ended = refused[position].take().map(|error| (0, error));
        match losat::web_adapter::joined_ends([(position, ended, written)]) {
            Err(error) => refused[position] = Some(error),
            Ok(stopped) if stopped.is_empty() => {}
            Ok(_) => match reparsed(&records) {
                Err(error) => refused[position] = Some(error),
                Ok(rerun) => {
                    let (mut whole, mut receiver) = (Vec::new(), [LaterPosts::default()]);
                    let archive = (
                        call.formats[position].as_bytes(),
                        &mut files[position],
                        written,
                    );
                    let rerun = losat::web_adapter::rerun_archives(
                        rerun,
                        vec![archive],
                        &mut whole,
                        Some(&mut receiver),
                        None,
                        |command, outputs| {
                            losat::web_adapter::with_run_pool(threads, name, || {
                                run_search(command, outputs)
                            })
                        },
                    );
                    let [LaterPosts { own, .. }] = receiver;
                    later[position].alone = Some(AlonePosts { whole, own });
                    refused[position] = rerun.err();
                }
            },
        }
    }
    for (number, error) in refused.iter().enumerate() {
        if let Some(error) = error {
            write_file(
                &format!("{}.{}.refused", call.path, number + 1),
                &error_bytes(error),
            )?;
        }
    }
    // Each format's receiver (`ReportOutputs::later_warnings`): what the call posts for it beside
    // the diagnostics, which LOSAT Web adds to stream 3 after them.
    for (number, posts) in later.iter().enumerate() {
        let path = format!("{}.{}", call.path, number + 1);
        if let Some(alone) = &posts.alone {
            write_file(&format!("{path}.rerun"), &alone.whole)?;
            write_file(&format!("{path}.rerun_posts"), &alone.own)?;
        }
        if !posts.own.is_empty() {
            write_file(&format!("{path}.posts"), &posts.own)?;
        }
        let copied = posts.copies().collect::<Vec<_>>().concat();
        if !copied.is_empty() {
            write_file(&format!("{path}.copied"), &copied)?;
        }
    }
    let Err(error) = result else {
        return Ok(());
    };
    // The call's error also in `<path>.error`, and a run that ended without a post
    // (`NativeError::silent_end`, exit status 0 on the command line) marked by `<path>.silent`:
    // LOSAT Web's adapter has no such end, so the caller does not compare that call.
    let silent = error.chain().any(|cause| {
        cause
            .downcast_ref::<losat::web_adapter::NativeError>()
            .is_some_and(|native| native.exit == 0 && native.message.is_empty())
    });
    if silent {
        write_file(&format!("{}.silent", call.path), b"")?;
    }
    let bytes = error_bytes(&error);
    write_file(&format!("{}.error", call.path), &bytes)?;
    Err(Error::Search(bytes.into()))
}

/// The argv's command `command` as the call takes it, as LOSAT Web's adapter makes it: psiblast's
/// as BLASTP's arguments (its PSSM files on the disk), blastn's repeat filter of `-filtering_db`
/// found with the run's `settings`, a `-subject` search's taxonomy database looked up with them
/// (`give_subject_taxdb`), and the ids of the records' reading (`records`).
fn call_command(
    command: losat::web_adapter::Commands,
    settings: &losat::web_adapter::ApplicationSettings,
    records: &losat::api::InputRecords,
) -> anyhow::Result<losat::web_adapter::Commands> {
    use losat::web_adapter::{Commands, RunFiles};
    let mut command = match command {
        Commands::Psiblast(psi) => {
            let mut blastp = psi.into_blastp_args()?;
            losat::web_adapter::give_pssm_run_files(&mut blastp, RunFiles::Disk);
            Commands::Blastp(blastp)
        }
        command => command,
    };
    if let Commands::Blastn(args) = &mut command {
        losat::web_adapter::resolve_blastn_repeat_filter(args, settings);
    }
    // The start's settings for the taxonomy database of a `-subject` search's reports, as the
    // adapter's `run::give_run_resources` gives them (to its every search, a run alone's too).
    losat::web_adapter::give_subject_taxdb(&mut command, settings);
    let scope = losat::web_adapter::input_id_scope(records);
    losat::web_adapter::set_id_scope(&mut command, scope.as_ref());
    Ok(command)
}

/// Writes `bytes` to the file `name`.
fn write_file(name: &str, bytes: &[u8]) -> Result<(), Error> {
    std::fs::write(name, bytes)
        .map_err(|error| Error::Argv(format!("cannot write {name}: {error}").into()))
}
