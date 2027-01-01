//! The starts of the XML2 and JSON documents of a library call (`DocumentStarts`), which on the
//! command line wait in NCBI's buffer of the report's stream (`native::run_inner`).

use std::cell::{Cell, RefCell};
use std::io::{self, Write};
use std::rc::Rc;

use crate::report::blast_xml::StartFirst;
use crate::report::ostream::{NcbiOstream, ReportHandle};

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-367
// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
/// By format of a library call, the start of its XML2 or JSON document: NCBI leaves it in its
/// stream's buffer before the search (`PrintProlog`). It is written before the format's first
/// report and, to a writer of the caller's or standard output, before the first text that the
/// format's run posts ([`Posts`]), as a post on `cerr` flushes NCBI's standard output; a post does
/// not flush a file. A run that ends with LOSAT's refusal of a report before that
/// (`blast_xml::refuses_report`) leaves no start; one that ends otherwise does (`end`).
pub(super) struct DocumentStarts<'w> {
    starts: Vec<Option<Start<'w>>>,
    /// The format whose report or prolog makes the posts written now; `None`: the run of every
    /// format makes them.
    poster: Cell<Option<usize>>,
}

/// Where the start of a format's document waits.
enum Start<'w> {
    /// In the `-out` stream of `run_to_file`, which has NCBI's buffer.
    Stream(ReportHandle),
    /// Before an output without one.
    Output { output: Waiting<'w>, tied: bool },
}

/// A format's output with the start that waits before it, shared by the format's writer and the
/// posts.
#[derive(Clone)]
struct Waiting<'w>(Rc<RefCell<StartFirst<NcbiOstream<'w>>>>);

impl Write for Waiting<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.borrow_mut().write(bytes)
    }

    fn write_all(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.0.borrow_mut().write_all(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.borrow_mut().flush()
    }
}

impl Waiting<'_> {
    /// Writes the start, if it still waits.
    fn release(&self) -> io::Result<()> {
        let mut output = self.0.borrow_mut();
        if output.holds_start() {
            output.emit()?;
            output.flush()?;
        }
        Ok(())
    }
}

impl<'w> DocumentStarts<'w> {
    /// The starts of no format yet (`output` adds each, in order).
    pub(super) fn new(formats: usize) -> Self {
        DocumentStarts {
            starts: Vec::with_capacity(formats),
            poster: Cell::new(None),
        }
    }

    /// The writer of the call's next format, whose output is `output`: behind the start of its
    /// document where it writes an XML2 or JSON one (`document`). `file`: the output is a file.
    pub(super) fn output(
        &mut self,
        output: NcbiOstream<'w>,
        document: bool,
        file: bool,
    ) -> NcbiOstream<'w> {
        let stream = output.report_handle().cloned();
        let (start, writer) = match stream {
            _ if !document => (None, output),
            Some(stream) => (Some(Start::Stream(stream)), output),
            None => {
                let output = Waiting(Rc::new(RefCell::new(StartFirst::new(output, Vec::new()))));
                let writer = NcbiOstream::behind_start(output.clone());
                let tied = !file;
                (Some(Start::Output { output, tied }), writer)
            }
        };
        self.starts.push(start);
        writer
    }

    /// The prolog of the format at `format` writes the start `start` of its document.
    pub(super) fn begin(&self, format: usize, start: Vec<u8>) -> io::Result<()> {
        match &self.starts[format] {
            Some(Start::Stream(stream)) if !start.is_empty() => stream.insert(&start)?,
            Some(Start::Output { output, .. }) => output.0.borrow_mut().set_start(start),
            _ => {}
        }
        Ok(())
    }

    /// The texts from here on are posts of the format at `poster` alone (`None`: of every
    /// format's run).
    pub(super) fn posted_by(&self, poster: Option<usize>) {
        self.poster.set(poster);
    }

    /// `diagnostics`, the run's standard error, whose texts come after the starts.
    pub(super) fn before<'s>(&'s self, diagnostics: &'s mut dyn Write) -> Posts<'s, 'w> {
        Posts {
            starts: self,
            diagnostics,
        }
    }

    /// The format at `format` ends with an error. `leaves_start`: as NCBI's exit, which flushes its
    /// stream; otherwise (LOSAT's refusal of a report, or an end that the format's run alone writes
    /// afterwards) a start that still waits is lost.
    pub(super) fn end(&self, format: usize, leaves_start: bool) -> io::Result<()> {
        match &self.starts[format] {
            Some(Start::Stream(stream)) if !leaves_start => stream.lose_buffered(),
            Some(Start::Output { output, .. }) if leaves_start => output.release()?,
            Some(Start::Output { output, .. }) => output.0.borrow_mut().set_start(Vec::new()),
            _ => {}
        }
        Ok(())
    }
}

/// The run's standard error (`DocumentStarts::before`): a text on it writes the starts of the
/// formats that post it first.
pub(super) struct Posts<'s, 'w> {
    starts: &'s DocumentStarts<'w>,
    diagnostics: &'s mut dyn Write,
}

impl Write for Posts<'_, '_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if !bytes.is_empty() {
            let poster = self.starts.poster.get();
            for (format, start) in self.starts.starts.iter().enumerate() {
                match start {
                    Some(Start::Output { output, tied: true })
                        if poster.is_none_or(|poster| poster == format) =>
                    {
                        output.release()?
                    }
                    _ => {}
                }
            }
        }
        self.diagnostics.write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.diagnostics.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::local_blast::OutputSink;

    /// What two documents and a table hold after `run`, the third format a file where `file`.
    fn outputs(file: bool, run: impl FnOnce(&DocumentStarts<'_>, &mut dyn Write)) -> [String; 3] {
        let mut bytes: [Vec<u8>; 3] = Default::default();
        {
            let mut sinks = bytes.each_mut().map(|bytes| OutputSink::Writer(bytes));
            let mut starts = DocumentStarts::new(3);
            let _writers: Vec<_> = sinks
                .iter_mut()
                .enumerate()
                .map(|(format, sink)| {
                    let output = NcbiOstream::sink(sink).unwrap();
                    starts.output(output, format != 1, file && format == 2)
                })
                .collect();
            starts.begin(0, b"start 0".to_vec()).unwrap();
            starts.begin(2, b"start 2".to_vec()).unwrap();
            let mut diagnostics = Vec::new();
            let mut posts = starts.before(&mut diagnostics);
            run(&starts, &mut posts);
        }
        bytes.map(|bytes| String::from_utf8(bytes).unwrap())
    }

    /// A text of every format's run writes the starts that wait, but a file's; one of a format's
    /// own report that format's alone; an empty text none; and a format that a refusal ended has
    /// none to write.
    #[test]
    fn a_post_writes_the_starts_of_the_formats_that_make_it() {
        let posted = outputs(false, |_, posts| posts.write_all(b"text").unwrap());
        assert_eq!(posted, ["start 0", "", "start 2"]);
        let file = outputs(true, |_, posts| posts.write_all(b"text").unwrap());
        assert_eq!(file, ["start 0", "", ""]);
        let own = outputs(false, |starts, posts| {
            starts.posted_by(Some(2));
            posts.write_all(b"text").unwrap();
        });
        assert_eq!(own, ["", "", "start 2"]);
        let empty = outputs(false, |_, posts| {
            posts.write_all(b"").unwrap();
            posts.flush().unwrap();
        });
        assert_eq!(empty, ["", "", ""]);
        let ended = outputs(false, |starts, posts| {
            starts.end(0, false).unwrap();
            starts.end(2, true).unwrap();
            posts.write_all(b"text").unwrap();
        });
        assert_eq!(ended, ["", "", "start 2"]);
    }
}
