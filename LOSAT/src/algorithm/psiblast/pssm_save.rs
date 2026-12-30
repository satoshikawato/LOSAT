//! `SavePssmToFile` of psiblast and deltablast on the command line (cited at
//! `pssm::PssmFiles`): each save opens its file anew as NCBI's `GetStream`
//! (`pssm::PssmFile::open`), after NCBI's writes of the report so far (what NCBI's buffer of the
//! report holds stays there), and gives it NCBI's bytes in NCBI's writes. The ASN.1 text is
//! written whole at the save (NCBI's ASN.1 text insertion flushes at the object's end);
//! a file that cannot be written ends the run as NCBI's does (`report::ostream::write_object_file`).
//! The ASCII PSSM goes through a model of the file's `ofstream` buffer (`NcbiStdio::File`; macOS's,
//! whose writes follow the count of bytes alone, at the save: `NcbiStdio::write_ends`) by
//! `PrintAsciiPssm`'s insertions, as its text is built (`InsertedText`): its bytes reach the file
//! where that buffer writes, when the next save's `GetStream` deletes the stream (after the new
//! file opened), and at the run's end, after the report (`AsciiStream`). With the writes of each descriptor in NCBI's
//! order, a PSSM file that is also standard output, standard error or the `-out` file gets NCBI's
//! bytes (the kernel orders a pipe and overlays a file from the writes alone).
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:385-407
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:172-326

use super::pssm::PssmFile;
use crate::cli::{NcbiBuffer, NcbiStdio};
use crate::report::serial::pssm::{FinalKarlin, PssmWithParameters};
use anyhow::Result;

/// NCBI's insertions of a text into its stream, in order: `operator<<` of a string or a number is
/// one `sputn` of its bytes (a number's padding inside them); `operator<<` of a character is a
/// `put` (one `sputc`) with no width, and with a width a `sputc` of each fill byte before the
/// character's `sputn`. Each save inserts its one text into a new stream, whose buffer starts
/// empty (`save_ascii`), so where that buffer writes depends on the text alone: `writes` is found
/// as the text is built, by a model of Linux's buffer (`NcbiStdio::File`; macOS's file buffer
/// writes at counts of bytes alone, which the save finds for the opened file, `AsciiFile::insert`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct InsertedText {
    pub(crate) bytes: Vec<u8>,
    /// The new stream's buffer after the insertions so far.
    buffer: NcbiBuffer,
    /// The end in `bytes` of each write the buffer makes; what follows the last stays held until
    /// the stream's deletion.
    writes: Vec<usize>,
    /// Each insertion's size and whether it is a `sputc` (a probe of the tests on the one path).
    #[cfg(test)]
    log: Vec<(usize, bool)>,
}

impl Default for InsertedText {
    fn default() -> Self {
        Self {
            bytes: Vec::new(),
            buffer: NcbiBuffer::new(NcbiStdio::File),
            writes: Vec::new(),
            #[cfg(test)]
            log: Vec::new(),
        }
    }
}

impl InsertedText {
    /// A text that NCBI inserts at once (one `sputn`).
    #[cfg(test)]
    pub(crate) fn whole(bytes: Vec<u8>) -> Self {
        let mut text = Self::default();
        text.sputn(&bytes);
        text
    }

    /// The insertion of the last `n` bytes of `bytes` (by `sputc` where `sputc`): the buffer
    /// writes what it holds where the insertion overflows it.
    fn inserted(&mut self, sputc: bool, n: usize) {
        if sputc {
            self.buffer.sputc(&self.bytes);
        } else {
            self.buffer.sputn(n, &self.bytes);
        }
        if self.buffer.held() == 0 {
            self.writes.push(self.bytes.len());
        }
        #[cfg(test)]
        self.log.push((n, sputc));
    }

    /// `<<` of `bytes` (a string, or a number as `num_put` writes it).
    pub(crate) fn sputn(&mut self, bytes: &[u8]) {
        if bytes.is_empty() {
            return;
        }
        self.bytes.extend_from_slice(bytes);
        self.inserted(false, bytes.len());
    }

    /// `<<` of the string `text`.
    pub(crate) fn str(&mut self, text: &str) {
        self.sputn(text.as_bytes());
    }

    /// `<<` of the integer `value` in a field of `width` (set by `setw`): one `sputn` of its
    /// digits with the padding before them (`utils::decimal::push_decimal_right`).
    pub(crate) fn int(&mut self, width: usize, value: i64) {
        let at = self.bytes.len();
        crate::utils::decimal::push_decimal_right(&mut self.bytes, value, width);
        self.inserted(false, self.bytes.len() - at);
    }

    /// `<<` of the double `value` with `fixed` and `setprecision` of `precision`: one `sputn` of
    /// the C library's `%.*f` (correctly rounded, as Rust's formatting; `inf` and `nan` as glibc
    /// spells them), written into the text.
    pub(crate) fn fixed(&mut self, value: f64, precision: usize) {
        use std::io::Write as _;
        let at = self.bytes.len();
        if value.is_nan() {
            let nan: &[u8] = if value.is_sign_negative() {
                b"-nan"
            } else {
                b"nan"
            };
            self.bytes.extend_from_slice(nan);
        } else if value.is_infinite() {
            let inf: &[u8] = if value < 0.0 { b"-inf" } else { b"inf" };
            self.bytes.extend_from_slice(inf);
        } else {
            write!(self.bytes, "{value:.precision$}").expect("a Vec<u8> takes every byte");
        }
        self.inserted(false, self.bytes.len() - at);
    }

    /// `<<` of the character `byte` with no width: a `put`, which a full buffer writes with the
    /// byte (an insertion of the same byte by `sputn` writes where it fills the buffer's room).
    pub(crate) fn put(&mut self, byte: u8) {
        self.bytes.push(byte);
        self.inserted(true, 1);
    }

    /// The insertion of the character `byte` in a field of `width`: `__ostream_insert` fills
    /// with `sputc` before the character's `sputn`.
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:244
    pub(crate) fn padded_char(&mut self, width: usize, byte: u8) {
        for _ in 1..width {
            self.put(b' ');
        }
        self.sputn(&[byte]);
    }

    /// Each insertion's bytes, with whether it is a `sputc` (the tests' probe `log`).
    #[cfg(test)]
    fn insertions(&self) -> impl Iterator<Item = (&[u8], bool)> + '_ {
        let mut at = 0;
        self.log.iter().map(move |&(n, sputc)| {
            let bytes = &self.bytes[at..at + n];
            at += n;
            (bytes, sputc)
        })
    }
}

/// The `ofstream` of one save of the ASCII PSSM: its file (`None` where it did not open, or after
/// a failed write: NCBI's stream then takes nothing more, unchecked), what its buffer holds, and
/// whether its open or a write failed (`failed`, which ends LOSAT's run: `AsciiStream`).
#[derive(Debug)]
pub(crate) struct AsciiFile {
    file: Option<std::fs::File>,
    /// The file buffer of the host's NCBI build (`NcbiStdio::of_file`), whose writes `insert` makes.
    stdio: NcbiStdio,
    held: Vec<u8>,
    failed: bool,
    /// The process that opened the file (`utils::process_id`). One forked from it has a copy of
    /// `held`, which only the first writes (`write_held`): a library call of query batches keeps
    /// the file between two batches (`api::run_batches`).
    process: u32,
}

impl AsciiFile {
    fn new(file: Option<std::fs::File>) -> Self {
        let stdio = file
            .as_ref()
            .map_or(NcbiStdio::unopened(), NcbiStdio::of_file);
        Self::with_stdio(file, stdio)
    }

    /// `new` with the file buffer given (`save_asn_into`'s `stdio`; the tests pin each host's).
    fn with_stdio(file: Option<std::fs::File>, stdio: NcbiStdio) -> Self {
        Self {
            failed: file.is_none(),
            file,
            stdio,
            held: Vec::new(),
            process: crate::utils::process_id::process_id(),
        }
    }

    /// `PrintAsciiPssm` into the new stream, its one text: the writes of its buffer are made
    /// (`InsertedText::writes`, those of Linux's file buffer; macOS's writes where its count of
    /// bytes says, `NcbiStdio::write_ends` of the file's buffer), and the buffer holds the rest.
    fn insert(&mut self, text: &InsertedText) {
        use std::io::Write;
        debug_assert!(self.held.is_empty(), "one text a stream");
        let ends = self.stdio.write_ends(&text.bytes);
        let mut from = 0;
        for &end in ends.as_deref().unwrap_or(&text.writes) {
            let Some(file) = self.file.as_mut() else {
                return;
            };
            if file.write_all(&text.bytes[from..end]).is_err() {
                self.file = None;
                self.failed = true;
                return;
            }
            from = end;
        }
        if self.file.is_some() {
            self.held.extend_from_slice(&text.bytes[from..]);
        }
    }

    /// Writes what the buffer holds (the stream's deletion). A copy in a forked process writes
    /// nothing (`process`).
    fn write_held(&mut self) {
        use std::io::Write;
        let own = self.process == crate::utils::process_id::process_id();
        if let Some(file) = self.file.as_mut().filter(|_| own) {
            if !self.held.is_empty() && file.write_all(&self.held).is_err() {
                self.file = None;
                self.failed = true;
            }
        }
        self.held.clear();
    }
}

impl Drop for AsciiFile {
    /// The stream's deletion where no one asks for its end (`AsciiStream::end`): a run that ends
    /// with an error of its own (`cli::exit_on_native_error_deleting`), or a library call's
    /// arguments.
    fn drop(&mut self) {
        self.write_held();
    }
}

/// A run's PSSM saves (`AsciiStream`): the `ofstream` of `-out_ascii_pssm`'s last save, and
/// whether a save of the run failed where NCBI's run goes on (`failed`).
#[derive(Debug, Default)]
struct Saves {
    ascii: Option<AsciiFile>,
    failed: bool,
    /// The run is the library's batches (`pssm::PssmVersions::of_batches`): each batch is a call,
    /// whose end (`failure`) is not the run's.
    batches: bool,
}

/// A run's ASCII PSSM stream (`CAutoOutputFileReset` of `-out_ascii_pssm`): the `ofstream` of its
/// last save, shared by the run's queries and rounds (`pssm::PssmVersions`); the last holder's end
/// is the stream's deletion. On the command line that holder is NCBI's application object
/// (`cli::exit_on_native_error_deleting`), which ends after the run's report, posts and error
/// archive.
///
/// It also holds whether a PSSM save of the run failed where NCBI's run goes on: an ASCII file
/// that does not open or whose write fails (NCBI's `ofstream` is never checked), and an ASN.1
/// file whose object stream fails only at its `Close`, after NCBI's posts
/// (`report::ostream::write_object_file`), on the command line, in a library call and in LOSAT
/// Web's run alike.
/// NCBI BLAST+ 2.17.0 ends such a run with exit status 0; LOSAT's ends with `BLAST failed to
/// write output`, exit status 6 (`cli::NativeError::write_failure`; Owner decision RGCUT-1,
/// 2026-12-04, Q-RGCUT=A, and 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A), after its reports
/// (`failure`, `rounds::RoundFiles::end`), or where the failed write is the stream's deletion,
/// after it, or after the library's last batch (`end`).
#[derive(Debug, Clone, Default)]
pub(crate) struct AsciiStream(std::sync::Arc<std::sync::Mutex<Saves>>);

impl AsciiStream {
    fn lock(&self) -> std::sync::MutexGuard<'_, Saves> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    /// A save of the run failed where NCBI's run goes on.
    pub(crate) fn note_failure(&self) {
        self.lock().failed = true;
    }

    /// The stream of the library's batches, which share it: a failed save is the error of the
    /// run's end (`end`), after its last batch, and of no batch.
    pub(crate) fn of_batches() -> Self {
        let stream = Self::default();
        stream.lock().batches = true;
        stream
    }

    /// The end of a call's saves, after its reports: `Err` (`BLAST failed to write output`, exit
    /// status 6) where one failed and the call is the run (`Saves::batches`). What the stream's
    /// buffer holds stays there.
    pub(crate) fn failure(&self) -> Result<()> {
        let saves = self.lock();
        Self::error_of(saves.failed && !saves.batches)
    }

    fn error_of(failed: bool) -> Result<()> {
        match failed {
            true => Err(crate::cli::NativeError::write_failure().into()),
            false => Ok(()),
        }
    }

    /// The stream's deletion by the command line's application object, after a run that ended
    /// without an error: its buffer writes what it holds; `Err` where a save of the run failed.
    pub(crate) fn end(&self) -> Result<()> {
        let last = self.lock().ascii.take();
        if let Some(mut last) = last {
            last.write_held();
            if last.failed {
                self.note_failure();
            }
        }
        Self::error_of(self.lock().failed)
    }
}

/// A PSSM's ASN.1 text for its file: its bytes and the object they write, with the six values of
/// `finalData` written in place of the object's where given (`None`: no object stream to model,
/// one write of the whole text), whose buffer's writes NCBI's position of a failure needs, and
/// how NCBI's object stream ends `bytes` (`end`: a throw at an element stated as `NULL` in the
/// query, or a delay buffer's read that failed, `in_pssm_files::InputFiles::thrown`), which
/// decides what a failed write there does (`report::ostream::write_object_file`).
#[derive(Clone, Copy)]
pub(crate) struct AsnText<'a> {
    pub(crate) bytes: &'a [u8],
    pub(crate) object: Option<(&'a PssmWithParameters, Option<FinalKarlin>)>,
    pub(crate) end: crate::report::ostream::DocumentEnd,
}

impl<'a> AsnText<'a> {
    /// The whole text `bytes` of `object` (no throw).
    pub(crate) fn of(bytes: &'a [u8], object: Option<&'a PssmWithParameters>) -> Self {
        Self {
            bytes,
            object: object.map(|object| (object, None)),
            end: crate::report::ostream::DocumentEnd::Whole,
        }
    }

    /// The object stream's writes of its buffer (`report::serial::pssm::asn_text_pieces`).
    fn pieces(&self) -> Vec<crate::report::serial::out_buffer::BufferPiece> {
        match self.object {
            Some((object, karlin)) => crate::report::serial::pssm::asn_text_pieces(object, karlin),
            None => vec![crate::report::serial::out_buffer::BufferPiece::new(
                self.bytes.len(),
                0,
            )],
        }
    }
}

/// The ASN.1 save into `file` (the PSSM's ASN.1 text into `GetCheckpointStream`) by the program
/// `app` (`BlastpApp::ncbi_name`) of the run whose saves are `saves` and diagnostics
/// `diagnostics`: NCBI's writes of the report so far are made, then the file is opened anew and
/// written whole (`write_object_file`). A file that cannot be opened or written ends the run there
/// with NCBI's post and `BLAST failed to write output`, exit status 6, or, where NCBI's object
/// stream fails only at its `Close`, after NCBI's posts on `diagnostics` the run goes on and ends
/// so after its reports (`AsciiStream::note_failure`).
pub(crate) fn save_asn(
    saves: &AsciiStream,
    file: &PssmFile,
    asn: AsnText<'_>,
    app: &'static str,
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
) -> Result<()> {
    // NCBI's writes of the report so far come before its `GetStream`: one that fails ends the
    // run there (`BLAST failed to write output`) with no file opened, and a report stream that
    // is the PSSM file takes them before the open truncates it.
    crate::report::ostream::sync_report()?;
    let opened = file.open();
    let stdio = opened
        .as_ref()
        .map_or(NcbiStdio::unopened(), NcbiStdio::of_file);
    save_asn_into(saves, opened, stdio, asn, app, diagnostics)
}

/// `save_asn` into `opened`, the open of the file (the command line's, or LOSAT Web's run file,
/// `rounds::RoundFiles::write`), whose buffer is `stdio` (`NcbiStdio::of_file`).
pub(crate) fn save_asn_into(
    saves: &AsciiStream,
    opened: std::io::Result<impl std::io::Write>,
    stdio: NcbiStdio,
    asn: AsnText<'_>,
    app: &'static str,
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
) -> Result<()> {
    let whole = crate::report::ostream::write_object_file(
        opened,
        stdio,
        asn.bytes,
        || asn.pieces(),
        app,
        asn.end,
        diagnostics,
    )?;
    if !whole {
        saves.note_failure();
    }
    Ok(())
}

/// The ASCII save into `file` (`PrintAsciiPssm` into `GetAsciiPssmStream`) of the run's stream
/// `stream`: NCBI's writes of the report so far are made, the file opens (a failed open takes
/// nothing), then the last save's stream is deleted (its buffer writes what it holds), and the
/// text goes into the new stream's buffer. A failed open or write is noted for the run's end
/// (`AsciiStream`).
pub(crate) fn save_ascii(stream: &AsciiStream, file: &PssmFile, text: &InsertedText) -> Result<()> {
    crate::report::ostream::sync_report()?;
    let opened = AsciiFile::new(file.open().ok());
    let mut saves = stream.lock();
    if let Some(mut last) = saves.ascii.replace(opened) {
        last.write_held();
        saves.failed |= last.failed;
    }
    if let Some(open) = saves.ascii.as_mut() {
        open.insert(text);
        let failed = open.failed;
        saves.failed |= failed;
    }
    Ok(())
}

#[cfg(test)]
#[path = "pssm_save_tests.rs"]
mod tests;
