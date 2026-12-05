//! `SavePssmToFile` of psiblast and deltablast on the command line (cited at
//! `pssm::PssmFiles`): each save opens its file anew as NCBI's `GetStream`
//! (`pssm::PssmFile::open`), after NCBI's writes of the report so far (what NCBI's buffer of the
//! report holds stays there), and gives it NCBI's bytes in NCBI's writes. The ASN.1 text is
//! written whole at the save (NCBI's ASN.1 text insertion flushes at the object's end);
//! a file that cannot be written ends the run as NCBI's does (`report::ostream::write_object_file`).
//! The ASCII PSSM goes through a model of the file's `ofstream` buffer (`NcbiStdio::File`) by
//! `PrintAsciiPssm`'s insertions (`InsertedText`): its bytes reach the file where that buffer
//! writes, when the next save's `GetStream` deletes the stream (after the new file opened), and at
//! the run's end, after the report (`AsciiStream`). With the writes of each descriptor in NCBI's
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
/// character's `sputn`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct InsertedText {
    pub(crate) bytes: Vec<u8>,
    /// The size of each insertion: a `sputn` of that many bytes, or `SPUTC`.
    insertions: Vec<u32>,
}

/// The insertion of one byte by `sputc` (a `sputn` of no bytes is none).
const SPUTC: u32 = 0;

impl InsertedText {
    /// A text that NCBI inserts at once (one `sputn`).
    #[cfg(test)]
    pub(crate) fn whole(bytes: Vec<u8>) -> Self {
        let mut text = Self::default();
        text.sputn(&bytes);
        text
    }

    /// `<<` of `bytes` (a string, or a number as `num_put` writes it).
    pub(crate) fn sputn(&mut self, bytes: &[u8]) {
        if bytes.is_empty() {
            return;
        }
        self.bytes.extend_from_slice(bytes);
        self.insertions.push(bytes.len() as u32);
    }

    /// `<<` of the string `text`.
    pub(crate) fn str(&mut self, text: &str) {
        self.sputn(text.as_bytes());
    }

    /// `<<` of the character `byte` with no width: a `put`, which a full buffer writes with the
    /// byte (an insertion of the same byte by `sputn` writes where it fills the buffer's room).
    pub(crate) fn put(&mut self, byte: u8) {
        self.bytes.push(byte);
        self.insertions.push(SPUTC);
    }

    /// The insertion of the character `byte` in a field of `width`: `__ostream_insert` fills
    /// with `sputc` before the character's `sputn`.
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:244
    pub(crate) fn padded_char(&mut self, width: usize, byte: u8) {
        for _ in 1..width {
            self.bytes.push(b' ');
            self.insertions.push(SPUTC);
        }
        self.sputn(&[byte]);
    }

    /// Each insertion's bytes, with whether it is a `sputc`.
    fn insertions(&self) -> impl Iterator<Item = (&[u8], bool)> + '_ {
        let mut at = 0;
        self.insertions.iter().map(move |&size| {
            let n = if size == SPUTC { 1 } else { size as usize };
            let bytes = &self.bytes[at..at + n];
            at += n;
            (bytes, size == SPUTC)
        })
    }
}

/// The `ofstream` of one save of the ASCII PSSM: its file (`None` where it did not open, or after
/// a failed write: NCBI's stream then takes nothing more, unchecked), what its buffer holds, and
/// whether its open or a write failed (`failed`, which ends LOSAT's run: `AsciiStream`).
#[derive(Debug)]
pub(crate) struct AsciiFile {
    file: Option<std::fs::File>,
    held: Vec<u8>,
    buffer: NcbiBuffer,
    failed: bool,
}

impl AsciiFile {
    fn new(file: Option<std::fs::File>) -> Self {
        Self {
            failed: file.is_none(),
            file,
            held: Vec::new(),
            buffer: NcbiBuffer::new(NcbiStdio::File),
        }
    }

    /// `PrintAsciiPssm` into the stream: the buffer writes what it holds where an insertion
    /// overflows it.
    fn insert(&mut self, text: &InsertedText) {
        for (bytes, sputc) in text.insertions() {
            if self.file.is_none() {
                return;
            }
            self.held.extend_from_slice(bytes);
            if sputc {
                self.buffer.sputc(&self.held);
            } else {
                self.buffer.sputn(bytes.len(), &self.held);
            }
            if self.buffer.held() == 0 {
                self.write_held();
            }
        }
    }

    /// Writes what the buffer holds (its overflow, or the stream's deletion).
    fn write_held(&mut self) {
        use std::io::Write;
        if let Some(file) = self.file.as_mut() {
            if !self.held.is_empty() && file.write_all(&self.held).is_err() {
                self.file = None;
                self.failed = true;
            }
        }
        self.held.clear();
        self.buffer.flush();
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
}

/// A run's ASCII PSSM stream (`CAutoOutputFileReset` of `-out_ascii_pssm`): the `ofstream` of its
/// last save, shared by the run's queries and rounds (`pssm::PssmVersions`); the last holder's end
/// is the stream's deletion. On the command line that holder is NCBI's application object
/// (`cli::exit_on_native_error_deleting`), which ends after the run's report, posts and error
/// archive.
///
/// It also holds whether a PSSM save of the run failed where NCBI's run goes on: an ASCII file
/// that does not open or whose write fails (NCBI's `ofstream` is never checked), and an ASN.1
/// file whose object stream fails only at its `Close` (`report::ostream::write_object_file`).
/// NCBI BLAST+ 2.17.0 ends such a run with exit status 0; LOSAT's ends with `BLAST failed to
/// write output`, exit status 6 (`cli::NativeError::write_failure`; Owner decision RGCUT-1,
/// 2026-12-04, Q-RGCUT=A, and 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A), after its reports
/// (`failure`, `rounds::RoundFiles::end`), or where the failed write is the stream's deletion,
/// after it (`end`).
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

    /// The end of a run's saves, after its reports: `Err` (`BLAST failed to write output`, exit
    /// status 6) where one failed. What the stream's buffer holds stays there.
    pub(crate) fn failure(&self) -> Result<()> {
        if self.lock().failed {
            return Err(crate::cli::NativeError::write_failure().into());
        }
        Ok(())
    }

    /// The stream's deletion by the command line's application object, after a run that ended
    /// without an error: its buffer writes what it holds, then `failure`.
    pub(crate) fn end(&self) -> Result<()> {
        let last = self.lock().ascii.take();
        if let Some(mut last) = last {
            last.write_held();
            if last.failed {
                self.note_failure();
            }
        }
        self.failure()
    }
}

/// A PSSM's ASN.1 text for its file: its bytes and the object they write, with the six values of
/// `finalData` written in place of the object's where given (`None`: no object stream to model,
/// one write of the whole text), whose buffer's writes NCBI's position of a failure needs.
#[derive(Clone, Copy)]
pub(crate) struct AsnText<'a> {
    pub(crate) bytes: &'a [u8],
    pub(crate) object: Option<(&'a PssmWithParameters, Option<FinalKarlin>)>,
}

impl<'a> AsnText<'a> {
    pub(crate) fn of(bytes: &'a [u8], object: Option<&'a PssmWithParameters>) -> Self {
        Self {
            bytes,
            object: object.map(|object| (object, None)),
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
/// `app` (`BlastpApp::ncbi_name`) of the run whose saves are `saves`: NCBI's writes of the report
/// so far are made, then the file is opened anew and written whole (`write_object_file`). A file
/// that cannot be opened or written ends the run there with NCBI's post and `BLAST failed to write
/// output`, exit status 6, or, where NCBI's object stream fails only at its `Close`, after NCBI's
/// posts the run goes on and ends so after its reports (`AsciiStream::note_failure`).
pub(crate) fn save_asn(
    saves: &AsciiStream,
    file: &PssmFile,
    asn: AsnText<'_>,
    app: &'static str,
) -> Result<()> {
    // NCBI's writes of the report so far come before its `GetStream`: one that fails ends the
    // run there (`BLAST failed to write output`) with no file opened, and a report stream that
    // is the PSSM file takes them before the open truncates it.
    crate::report::ostream::sync_report()?;
    save_asn_into(saves, file.open(), asn, app)
}

/// `save_asn` into `opened`, the open of the file (the command line's, or LOSAT Web's run file,
/// `rounds::RoundFiles::write`).
pub(crate) fn save_asn_into(
    saves: &AsciiStream,
    opened: std::io::Result<impl std::io::Write>,
    asn: AsnText<'_>,
    app: &'static str,
) -> Result<()> {
    let whole = crate::report::ostream::write_object_file(opened, asn.bytes, || asn.pieces(), app)?;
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
