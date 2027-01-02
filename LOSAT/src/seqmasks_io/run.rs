//! The parts of a masking program's `Run` that the programs share around their reader and
//! writer: what a failed write, a failed read and a closed pipe become, and the end of the run
//! (the writer's object, the serial stream's report of a failed write). segmasker and
//! convert2blastmask, whose `Run` catches NCBI's exceptions, share one failure type ([`Failure`])
//! and its report; dustmasker and windowmasker, whose exceptions `AppMain` reports, keep their own
//! ([`RunFailure`]).

use crate::ncbi_app::args::ArgException;
use crate::ncbi_app::files::{ends_like_sigpipe, file_exception, OutputFile};
use crate::ncbi_app::Diag;
use crate::ncbi_exception::{err_post_x, NcbiException};
use crate::report::ostream::close_failure_posts;

use super::fasta_reader::ios_failure_what;
use super::writer::{writes_serial_objects, MaskWriter, WriteError, WrittenObject};

/// The failures of a masking program's run that the shared parts make.
pub(crate) trait RunFailure: Sized {
    /// LOSAT's refusal: the whole message.
    fn refused(message: String) -> Self;
    /// A write found the pipe closed where SIGPIPE ends NCBI's process (`OutputFile::closed`):
    /// the run ends at once; the stop's status is 0, and the run's end makes it `BLAST failed to write
    /// output`, exit status 6 (`StreamEnd::Closed`, Q-RGT-PIPE=A, 2026-12-04).
    fn closed_pipe() -> Self;
    /// A `std::exception` that leaves NCBI's `Run` (`AppMain`'s error post `ERR_POST_X` with
    /// subcode 7, exit status 3), with its `what()`.
    fn std_exception(what: String) -> Self;
    /// Whether the run stops writing at this failure: LOSAT's refusal comes before NCBI's run
    /// would end, and a closed pipe ends it where SIGPIPE ends NCBI's.
    fn stops_writing(&self) -> bool;
}

/// How a run of segmasker or convert2blastmask stops early.
pub(crate) enum Failure {
    /// An NCBI exception that `Run` catches: `Run` writes `e.what()` and a line end to `cerr`, exit
    /// status 1.
    Caught(NcbiException),
    /// A `std::exception` that leaves `Run`: an error posted (`ERR_POST_X`, subcode 7) with
    /// "Application's execution failed: " and `e.what()`, exit status 3.
    Std(String),
    /// A case LOSAT does not reproduce: a whole message.
    Refused(String),
    /// A failed write, or a case LOSAT does not reproduce whose message still lacks the program's
    /// name: `report` adds it (`write_failure`).
    Write(WriteError),
    /// A write found the pipe closed (`RunFailure::closed_pipe`).
    ClosedPipe,
}

impl From<WriteError> for Failure {
    fn from(error: WriteError) -> Self {
        Failure::Write(error)
    }
}

impl RunFailure for Failure {
    fn refused(message: String) -> Self {
        Failure::Refused(message)
    }

    fn closed_pipe() -> Self {
        Failure::ClosedPipe
    }

    fn std_exception(what: String) -> Self {
        Failure::Std(what)
    }

    fn stops_writing(&self) -> bool {
        matches!(
            self,
            Failure::Refused(_) | Failure::Write(_) | Failure::ClosedPipe
        )
    }
}

// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:245-250
// NCBI reference (598d8ae6): c++/src/app/blastdb/convert2blastmask.cpp:229-235
// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:730-734
/// The exit status of a run that ended with `result`, with what `Run`'s `catch` and the
/// application write for its failure.
pub(crate) fn report(result: Result<(), Failure>, diag: &mut Diag) -> i32 {
    match result {
        Ok(()) => 0,
        Err(Failure::Caught(exception)) => {
            diag.cerr(&[exception.what().as_slice(), b"\n"].concat());
            1
        }
        Err(Failure::Std(what)) => {
            diag.write_text(
                err_post_x(106, 7, &format!("Application's execution failed: {what}")).as_bytes(),
            );
            3
        }
        Err(Failure::Refused(reason)) => diag.refuse(&reason),
        Err(Failure::Write(error)) => {
            let failure = write_failure(error, diag.refusal_name());
            report(Err(failure), diag)
        }
        Err(Failure::ClosedPipe) => 0,
    }
}

/// A `CArgException` of `AsInputFile` or `AsOutputFile`, which `Run` catches.
pub(crate) fn file_failure(error: ArgException) -> Failure {
    match file_exception(&error) {
        Some(exception) => Failure::Caught(exception),
        None => Failure::Write(WriteError::Refused(format!(
            "the argument error '{}' inside the run",
            error.message_text()
        ))),
    }
}

/// LOSAT's refusal of `what` (a noun phrase) in `program` (its name in refusals).
pub(crate) fn unsupported(what: &str, program: &str) -> String {
    format!("{what} is not supported by LOSAT's {program}")
}

/// A failed write of the writer: a closed pipe, LOSAT's refusal of what it cannot write.
pub(crate) fn write_failure<F: RunFailure>(error: WriteError, program: &str) -> F {
    match error {
        WriteError::Io(error) if ends_like_sigpipe(&error) => F::closed_pipe(),
        WriteError::Io(error) => F::refused(format!("writing the output failed: {error}")),
        WriteError::Refused(what) => F::refused(unsupported(&what, program)),
    }
}

/// A failed read of `-in`: the `std::ios_base::failure` of NCBI's stream
/// (`fasta_reader::ios_failure_what`), which leaves NCBI's `Run`.
pub(crate) fn read_failure<F: RunFailure>(error: std::io::Error, program: &str) -> F {
    match ios_failure_what(&error) {
        Some(what) => F::std_exception(what),
        None => F::refused(unsupported(
            &format!("an input that cannot be read ({error})"),
            program,
        )),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/seqmasks_io/mask_bdb_reader.cpp:44-49
// `GetBioseq` posts the taxonomy database's texts (`ERR_POST`, no prefix in
// dustmasker and segmasker) while it reads a sequence, before the writer prints it; `cerr` is tied
// to `cout`, so each text comes after NCBI's writes of the output so far, and on a closed pipe
// SIGPIPE ends NCBI's process at that write, before the text.
/// Posts `texts`, the taxonomy database's texts of reading a database sequence
/// (`bdb_reader::BdbRecord::texts`), before the sequence is written, to the
/// diagnostics (`-logfile`), NCBI's writes of the output made first (`Diag`'s tie); a closed pipe
/// ends the run there, without the text.
pub(crate) fn post_read_texts<F: RunFailure>(texts: &[String], diag: &mut Diag) -> Result<(), F> {
    for text in texts {
        diag.taxdb_post(text);
        if diag.closed() {
            return Err(F::closed_pipe());
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-353
/// LOSAT's refusal when the output `out` of a `seqloc_*` writer failed. It writes through
/// NCBI's serial stream (`CObjectOStream`), which checks its writes: NCBI posts `cannot close
/// output stream` for each object, then stops on `write fault` at the next one. (A `maskinfo_*`
/// writer's single object: `closed_object`.) The `interval`, `acclist` and `fasta` writers write
/// to the `ostream` itself and go on silently, as here.
pub(crate) fn serial_write_failure<F: RunFailure>(
    out: &OutputFile<'_>,
    outfmt: &str,
    program: &str,
) -> Result<(), F> {
    if out.closed() {
        return Err(F::closed_pipe());
    }
    if !writes_serial_objects(outfmt) {
        return Ok(());
    }
    // NCBI's writes so far are made: whether one failed.
    let bad = match out.bad() {
        Ok(bad) => bad,
        Err(error) if ends_like_sigpipe(&error) => return Err(F::closed_pipe()),
        Err(_) => true,
    };
    if bad {
        return Err(F::refused(serial_refusal(outfmt, program)));
    }
    Ok(())
}

/// LOSAT's refusal of a failed write of the `-outfmt` `outfmt` output in `program`.
fn serial_refusal(outfmt: &str, program: &str) -> String {
    unsupported(
        &format!("a failed write of the -outfmt {outfmt} output (NCBI's serial stream reports it)"),
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-354
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:46, :783-790
/// The end of the serial stream to which the writer wrote its object `object`
/// (`MaskWriter::finish`), at the run's end or as the run's failure left NCBI's `Run` (the
/// writer's destructor runs as the exception leaves the block, before the failure is
/// reported). Where a write of `out` failed (`-out /dev/full`), `~CObjectOStream`'s `Close`
/// posts the failed flush of an object that the output's buffer still held
/// (`report::ostream::close_failure_posts`; the masking programs' posts have no prefix), and
/// the run goes on to its end (the failed write ends it with `BLAST failed to write output`, exit
/// status 6, RGCUT-1, 2026-12-04, unless the run fails otherwise); an object of which NCBI's
/// buffer writes a part (`OutputFile::object_write_fails`: an `-out` file's from 8,191 bytes, a
/// standard output's from its buffer, 4,096 bytes on `/dev/full` and for the caller's writer of a
/// library run or LOSAT Web, of ASN.1 text from 4,097) fails that write before
/// the `Close`, which aborts NCBI (exit status 134): LOSAT's refusal
/// (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 10, a failed write of NCBI's serial stream,
/// also where the input then fails).
fn closed_object<F: RunFailure>(
    out: &OutputFile<'_>,
    object: &WrittenObject,
    diag: &mut Diag,
    outfmt: &str,
    program: &str,
) -> Result<(), F> {
    let bad = match out.bad() {
        Ok(bad) => bad,
        Err(error) if ends_like_sigpipe(&error) => return Err(F::closed_pipe()),
        Err(_) => true,
    };
    if !bad {
        return Ok(());
    }
    if out.object_write_fails(&object.pieces()) {
        return Err(F::refused(serial_refusal(outfmt, program)));
    }
    for line in close_failure_posts("", object.length) {
        diag.write_text(&line);
    }
    Ok(())
}

/// The end of the run whose masking ended with `result`: the writer writes its object (a
/// `maskinfo_*` writer's destructor writes it also when an exception leaves NCBI's `Run`)
/// unless the run stopped writing; then the serial stream's posts of a failed write of that
/// object (`closed_object`) and the run's result, else the result and the serial stream's report
/// of a failed write (`serial_write_failure`). The diagnostics of a failure come after NCBI's writes of the output (`Diag`'s tie; a
/// closed pipe ends the run there, without them), and the stream ends after the run
/// (`OpenFiles::finish_streams`).
pub(crate) fn finish<F: RunFailure>(
    writer: MaskWriter,
    out: &mut OutputFile<'_>,
    diag: &mut Diag,
    mut result: Result<(), F>,
    outfmt: &str,
    program: &str,
) -> Result<(), F> {
    let mut object = None;
    if !matches!(&result, Err(failure) if failure.stops_writing()) {
        match writer.finish(out, diag) {
            Ok(written) => object = written,
            Err(error) => result = Err(write_failure(error, program)),
        }
    }
    if out.closed() {
        return Err(F::closed_pipe());
    }
    if let Some(object) = &object {
        closed_object(out, object, diag, outfmt, program)?;
        return result;
    }
    result?;
    serial_write_failure(out, outfmt, program)
}
