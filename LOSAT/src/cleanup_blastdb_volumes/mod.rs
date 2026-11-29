//! `losat cleanup-blastdb-volumes.py`: pure-Rust port of NCBI BLAST+ 2.17.0's
//! `cleanup-blastdb-volumes.py` (`c++/src/app/blast/cleanup-blastdb-volumes.py`), which removes
//! orphaned BLAST database volume files not referenced by a database's `.pal` or `.nal` alias
//! file.
//!
//! Because NCBI's utility is a standalone Python script (matched to Python 3.13) rather than an
//! NCBI C++ Toolkit `CNcbiApplication`, it does not read `-logfile`, `-conffile`, `-dryrun`,
//! or `-xmlhelp`. Its `-version` prints LOSAT's version
//! (`crate::wording::LOSAT_VERSION`) in place of NCBI's script version
//! (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 14).

mod args;
mod config;
mod glob;
mod py_stdout;
mod unicode;
mod work;

use std::ffi::OsString;
use std::io::Write;

use py_stdout::PyStdout;
pub(crate) use work::Env;

// NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:104-161
/// Runs `cleanup-blastdb-volumes.py` with `words` (the command line after
/// `losat cleanup-blastdb-volumes.py`) on the process's environment and standard streams; returns
/// the exit status.
pub(crate) fn run(words: &[OsString]) -> i32 {
    let env = Env::process();
    let mut out = crate::cli::standard_output();
    let mut err = std::io::stderr();
    let line_buffered = std::io::IsTerminal::is_terminal(&std::io::stdout());
    let block_size = py_stdout::block_size();
    run_with_buffering_and_blksize(words, &env, &mut out, line_buffered, block_size, &mut err)
}

/// Runs `cleanup-blastdb-volumes.py` with `words`, `env`, block-buffered `out`, and `err`; returns
/// the exit status (`0` on success, `-h`, or `-version`; `1` when the database or alias file is
/// missing or a mid-run I/O or config error occurs; `2` on argument errors; `120` when exit-time
/// stdout flushing fails).
#[cfg(test)]
pub(crate) fn run_with(
    words: &[OsString],
    env: &Env,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    run_with_buffering(words, env, out, false, err)
}

/// Runs `cleanup-blastdb-volumes.py` with explicit stdout line-buffering control and default 8 KiB
/// `BufferedWriter` block size.
#[cfg(test)]
pub(crate) fn run_with_buffering(
    words: &[OsString],
    env: &Env,
    out: &mut dyn Write,
    line_buffered: bool,
    err: &mut dyn Write,
) -> i32 {
    run_with_buffering_and_blksize(
        words,
        env,
        out,
        line_buffered,
        py_stdout::DEFAULT_BUFFER_SIZE,
        err,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:104-141
/// Runs `cleanup-blastdb-volumes.py` with explicit stdout line-buffering control (true for a
/// terminal, false for a pipe or file) and the size of Python's buffer over it (`st_blksize`).
/// `-h` and `-version` ignore a failed write and exit `0` before the interpreter's end, as
/// Python's `argparse` does.
pub(crate) fn run_with_buffering_and_blksize(
    words: &[OsString],
    env: &Env,
    out: &mut dyn Write,
    line_buffered: bool,
    block_size: usize,
    err: &mut dyn Write,
) -> i32 {
    let columns = args::resolve_columns(env.columns.as_deref(), env.stdout_columns);
    let mut stdout = PyStdout::new(out, line_buffered, block_size);
    let outcome = match args::parse_with_columns(words, columns) {
        args::ParseOutcome::Help(text) | args::ParseOutcome::Version(text) => {
            let _ = stdout.write_text(&[text.as_bytes()]);
            Ok(0)
        }
        args::ParseOutcome::Error(text) => {
            let _ = err.write_all(text.as_bytes());
            let _ = err.flush();
            Ok(2)
        }
        args::ParseOutcome::Run(parsed) => work::run(&parsed, env, &mut stdout, err),
    };
    stdout.end(outcome, err)
}
