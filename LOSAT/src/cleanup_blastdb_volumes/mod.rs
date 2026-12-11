//! `losat cleanup-blastdb-volumes.py`: pure-Rust port of NCBI BLAST+ 2.17.0's
//! `cleanup-blastdb-volumes.py` (`c++/src/app/blast/cleanup-blastdb-volumes.py`), which removes
//! orphaned BLAST database volume files not referenced by a database's `.pal` or `.nal` alias
//! file.
//!
//! Because NCBI's utility is a standalone Python script (matched to Python 3.13) rather than an
//! NCBI C++ Toolkit `CNcbiApplication`, it does not read `-logfile`, `-conffile`, `-dryrun`,
//! or `-xmlhelp`. Its `-version` prints NCBI's line, the script's name and version, then
//! LOSAT's name and version (`cleanup-blastdb-volumes.py 1.0 compatible (LOSAT 0.2.0)`,
//! `crate::wording::VERSION_LINE_SUFFIX`; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 14).

mod args;
mod config;
mod glob;
mod py_stdio;
mod unicode;
mod work;

use std::ffi::OsString;
#[cfg(test)]
use std::io::Write;

use py_stdio::PyStdStream;
pub(crate) use work::Env;

// NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:104-161
/// Runs `cleanup-blastdb-volumes.py` with `words` (the command line after
/// `losat cleanup-blastdb-volumes.py`) on the process's environment and standard streams; returns
/// the exit status. A standard descriptor that was closed when the process started is Python's
/// `None` stream ([`PyStdStream::none`]); one that is a directory stops the run before it starts,
/// as it stops Python's interpreter ([`py_stdio::stops_at_start`]).
pub(crate) fn run(words: &[OsString]) -> i32 {
    ignore_file_size_signal();
    let (out_closed, err_closed) = crate::cli::closed_at_start();
    if let Some(status) = py_stdio::stops_at_start(err_closed) {
        return status;
    }
    let env = Env::process();
    let mut out = crate::cli::standard_output();
    let mut err = crate::cli::standard_error();
    let line_buffered = std::io::IsTerminal::is_terminal(&std::io::stdout());
    let (out_size, err_size) = py_stdio::block_sizes();
    let mut stdout = if out_closed {
        PyStdStream::none()
    } else {
        PyStdStream::new(&mut out, line_buffered, out_size)
    };
    let mut stderr = if err_closed {
        PyStdStream::none()
    } else {
        PyStdStream::new(&mut err, true, err_size)
    };
    run_on(words, &env, &mut stdout, &mut stderr)
}

/// Sets SIGXFSZ to "ignore", as Python's interpreter does when it starts, before it opens its
/// standard streams: a write past the file size limit (`ulimit -f`) then fails with EFBIG, and the
/// run ends where NCBI's script ends (exit status 1 after a failed write, or 120 when the last
/// flush fails), in place of the kernel ending the process with that signal. The one direct libc
/// call of LOSAT (PD-PURE-RUST-RUNTIME-AUTHORITY approved exception 1, Owner 2026-11-30 20:55 JST
/// `Q-D2-XFSZ=A`); no process is started after it, so no child inherits the setting.
#[cfg(unix)]
fn ignore_file_size_signal() {
    // SAFETY: `signal` with `SIG_IGN` installs no handler, so no code runs when the signal comes;
    // it changes only this process's action for SIGXFSZ, and its result is not needed.
    unsafe {
        libc::signal(libc::SIGXFSZ, libc::SIG_IGN);
    }
}

/// Targets without SIGXFSZ have nothing to set.
#[cfg(not(unix))]
fn ignore_file_size_signal() {}

/// Runs `cleanup-blastdb-volumes.py` with `words`, `env`, block-buffered `out`, and `err`; returns
/// the exit status (`0` on success, `-h`, or `-version`; `1` when the database or alias file is
/// missing or a mid-run I/O or config error occurs; `2` on argument errors; `120` when exit-time
/// flushing fails).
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
        py_stdio::DEFAULT_BUFFER_SIZE,
        err,
    )
}

/// Runs `cleanup-blastdb-volumes.py` with explicit stdout line-buffering control (true for a
/// terminal, false for a pipe or file) and the size of Python's buffer over it (`st_blksize`);
/// `err` is line-buffered with the default buffer size, as Python's standard error.
#[cfg(test)]
pub(crate) fn run_with_buffering_and_blksize(
    words: &[OsString],
    env: &Env,
    out: &mut dyn Write,
    line_buffered: bool,
    block_size: usize,
    err: &mut dyn Write,
) -> i32 {
    let mut stdout = PyStdStream::new(out, line_buffered, block_size);
    let mut stderr = PyStdStream::new(err, true, py_stdio::DEFAULT_BUFFER_SIZE);
    run_on(words, env, &mut stdout, &mut stderr)
}

// NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:104-141
/// Runs `cleanup-blastdb-volumes.py` with `words` and `env` on Python's standard output `stdout`
/// and standard error `stderr`, and ends the run as the interpreter does
/// ([`py_stdio::end`]). `-h` and `-version` ignore a failed write and end with status `0`, and an
/// argument error ignores a failed write of the usage and of its error line and ends with status
/// `2`, as Python's `argparse` does; the end turns either into `120` when the last flush fails.
/// Where `stdout` is `None`, `argparse` writes the help and the version to `stderr`; where
/// `stderr` is `None`, it writes the usage to `stdout` and the error line nowhere.
fn run_on<'a>(
    words: &[OsString],
    env: &Env,
    stdout: &mut PyStdStream<'a>,
    stderr: &mut PyStdStream<'a>,
) -> i32 {
    let columns = args::resolve_columns(env.columns.as_deref(), env.stdout_columns);
    let outcome = match args::parse_with_columns(words, columns) {
        args::ParseOutcome::Help(text) | args::ParseOutcome::Version(text) => {
            let to = if stdout.is_none() {
                &mut *stderr
            } else {
                &mut *stdout
            };
            let _ = to.write_text(&[text.as_bytes()]);
            Ok(0)
        }
        args::ParseOutcome::Error { usage, line } => {
            let to = if stderr.is_none() {
                &mut *stdout
            } else {
                &mut *stderr
            };
            let _ = to.write_text(&[usage.as_bytes()]);
            let _ = stderr.write_text(&[line.as_bytes()]);
            Ok(2)
        }
        args::ParseOutcome::Run(parsed) => work::run(&parsed, env, stdout, stderr),
    };
    py_stdio::end(outcome, stdout, stderr)
}
