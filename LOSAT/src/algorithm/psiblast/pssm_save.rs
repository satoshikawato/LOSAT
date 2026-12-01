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
/// one `sputn` of its bytes (a number's padding inside them); the padding of a character to a
/// width is a `sputc` of each fill byte before the character's `sputn`.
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
/// a failed write: NCBI's stream then takes nothing more, unchecked) and what its buffer holds.
#[derive(Debug)]
pub(crate) struct AsciiFile {
    file: Option<std::fs::File>,
    held: Vec<u8>,
    buffer: NcbiBuffer,
}

impl AsciiFile {
    fn new(file: Option<std::fs::File>) -> Self {
        Self {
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
            }
        }
        self.held.clear();
        self.buffer.flush();
    }
}

impl Drop for AsciiFile {
    /// The stream's deletion: the next save's `GetStream`, or the run's end (NCBI's argument
    /// object, after the report's last write).
    fn drop(&mut self) {
        self.write_held();
    }
}

/// A run's ASCII PSSM stream (`CAutoOutputFileReset` of `-out_ascii_pssm`): the `ofstream` of its
/// last save, shared by the run's queries and rounds (`pssm::PssmVersions`); the last holder's end
/// is the stream's deletion. On the command line that holder is NCBI's application object
/// (`cli::exit_on_native_error_deleting`), which ends after the run's report, posts and error
/// archive.
#[derive(Debug, Clone, Default)]
pub(crate) struct AsciiStream(std::sync::Arc<std::sync::Mutex<Option<AsciiFile>>>);

impl AsciiStream {
    fn lock(&self) -> std::sync::MutexGuard<'_, Option<AsciiFile>> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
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
    fn pieces(&self) -> Vec<usize> {
        match self.object {
            Some((object, karlin)) => crate::report::serial::pssm::asn_text_pieces(object, karlin),
            None => vec![self.bytes.len()],
        }
    }
}

/// The ASN.1 save into `file` (the PSSM's ASN.1 text into `GetCheckpointStream`) for the program
/// `app` (`BlastpApp::ncbi_name`): NCBI's writes of the report so far are made, then the file is
/// opened anew and written whole; one that cannot be written ends the run as NCBI's
/// (`write_object_file`: exit status 0 with NCBI's post, the report cut at the save). A library
/// call, which has no stream of NCBI's, refuses it (no partial file).
pub(crate) fn save_asn(file: &PssmFile, asn: AsnText<'_>, app: &'static str) -> Result<()> {
    // NCBI's writes of the report so far come before its `GetStream`: one that fails ends the
    // run there (`BLAST failed to write output`) with no file opened, and a report stream that
    // is the PSSM file takes them before the open truncates it.
    crate::report::ostream::sync_report()?;
    let opened = file.open();
    // Only a file that this save opened (and so emptied) and could not fill is removed: an
    // existing file that does not open stays as it is.
    let made = opened.is_ok();
    crate::report::ostream::write_object_file(
        opened,
        asn.bytes,
        || asn.pieces(),
        crate::report::serial::out_buffer::Stream::AsnText.back_limit(),
        |error| {
            if made && super::pssm::is_regular_file(&file.path) {
                let _ = std::fs::remove_file(&file.path);
            }
            cannot_write(&file.path, &error, app)
        },
    )
}

/// LOSAT's refusal of an `-out_pssm` file that cannot be written outside the command line's run.
fn cannot_write(path: &std::path::Path, error: &std::io::Error, app: &str) -> anyhow::Error {
    if app != "psiblast" {
        return anyhow::anyhow!(
            "a -out_pssm file that cannot be written ({}: {error}) is not supported by LOSAT's {}",
            path.display(),
            app.to_ascii_uppercase()
        );
    }
    anyhow::anyhow!(
        "a -out_pssm file that cannot be written ({}: {error}), where NCBI BLAST+'s psiblast stops with a serial-stream write error (after the report of the round before; with -in_pssm or -in_msa before round 1), is not supported by LOSAT's PSIBLAST",
        path.display()
    )
}

/// The ASCII save into `file` (`PrintAsciiPssm` into `GetAsciiPssmStream`) of the run's stream
/// `stream`: NCBI's writes of the report so far are made, the file opens (a failed open takes
/// nothing), then the last save's stream is deleted (its buffer writes what it holds), and the
/// text goes into the new stream's buffer.
pub(crate) fn save_ascii(stream: &AsciiStream, file: &PssmFile, text: &InsertedText) -> Result<()> {
    crate::report::ostream::sync_report()?;
    let opened = AsciiFile::new(file.open().ok());
    let mut current = stream.lock();
    drop(current.replace(opened));
    if let Some(open) = current.as_mut() {
        open.insert(text);
    }
    Ok(())
}

#[cfg(test)]
#[path = "pssm_save_tests.rs"]
mod tests;
