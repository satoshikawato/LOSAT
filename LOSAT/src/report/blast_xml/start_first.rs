//! The start of an XML2 or JSON document before a report call's first write (`StartFirst`).

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-367
/// The output of a report call whose document's start (`start`) is not written yet: NCBI writes the
/// start of the XML2 and JSON documents into its stream's buffer before the search
/// (`PrintProlog`), and the start reaches the output with the stream's first flush: a report's, or
/// on standard output the tie of a post on the diagnostics (`flush`), so a crash before that
/// (LOSAT's refusal of the first report) leaves nothing. The start is written before the call's
/// first write, NCBI flush or region of the output (`emit`), and the call's other writes pass
/// through unchanged.
pub(crate) struct StartFirst<W: crate::report::ostream::ReportWrite> {
    inner: W,
    start: Vec<u8>,
}

impl<W: crate::report::ostream::ReportWrite> StartFirst<W> {
    /// `inner`, with the document's start `start` (none: it was written before) before its first
    /// write.
    pub(crate) fn new(inner: W, start: Vec<u8>) -> Self {
        StartFirst { inner, start }
    }

    /// The document starts now, with `start` (empty: nothing waits any longer).
    pub(crate) fn set_start(&mut self, start: Vec<u8>) {
        self.start = start;
    }

    /// Whether the start is not written yet.
    pub(crate) fn holds_start(&self) -> bool {
        !self.start.is_empty()
    }

    /// Writes the start, if it is not written yet.
    pub(crate) fn emit(&mut self) -> std::io::Result<()> {
        if !self.start.is_empty() {
            let start = std::mem::take(&mut self.start);
            self.inner.write_all(&start)?;
        }
        Ok(())
    }
}

impl<W: crate::report::ostream::ReportWrite> std::io::Write for StartFirst<W> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.is_empty() {
            return Ok(0);
        }
        self.emit()?;
        self.inner.write(bytes)
    }

    fn write_all(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        self.emit()?;
        self.inner.write_all(bytes)
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
    /// LOSAT's flush before a post on the diagnostics (`query_warnings::write_after`): the post
    /// makes NCBI's stream write the start only through `cerr`'s tie of standard output
    /// (`ReportWrite::tied_to_posts`); a `-out` file, or a library caller's writer, keeps it in the
    /// buffer, which a crash loses (NCBI BLAST+ 2.17.0: a reader's warning before a refused first
    /// report, 275 bytes of outfmt 16 on standard output, none in `-out`; remaining-gaps DECISIONS
    /// D-SO-8).
    fn flush(&mut self) -> std::io::Result<()> {
        if self.inner.tied_to_posts() {
            self.emit()?;
        }
        self.inner.flush()
    }
}

impl<W: crate::report::ostream::ReportWrite> crate::report::ostream::ReportWrite for StartFirst<W> {
    fn site(&mut self, site: crate::report::ostream::Site) -> std::io::Result<()> {
        self.emit()?;
        self.inner.site(site)
    }

    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        self.emit()?;
        self.inner.ncbi_flush()
    }

    fn resolve_object(
        &mut self,
        object: &mut dyn crate::report::ostream::ObjectPieces,
    ) -> std::io::Result<()> {
        self.emit()?;
        self.inner.resolve_object(object)
    }

    fn badbit(&mut self) -> std::io::Result<()> {
        self.emit()?;
        self.inner.badbit()
    }

    /// The room of the stream with the start in its buffer, where it waits.
    fn ncbi_room(&self) -> usize {
        self.inner.ncbi_room().saturating_sub(self.start.len())
    }

    fn tied_to_posts(&self) -> bool {
        self.inner.tied_to_posts()
    }

    fn try_with_inserter(
        &mut self,
        f: &mut dyn FnMut(&mut crate::report::ostream::StreamInserter<'_>) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        self.emit()?;
        self.inner.try_with_inserter(f)
    }

    fn insert_cut_run(
        &mut self,
        report: &[u8],
        from: usize,
        cuts: &[(usize, crate::report::ostream::Cut)],
        to: usize,
    ) -> std::io::Result<()> {
        self.emit()?;
        self.inner.insert_cut_run(report, from, cuts, to)
    }

    fn insert_write_ends(&mut self, report: &[u8], deltas: &[u8]) -> std::io::Result<()> {
        self.emit()?;
        self.inner.insert_write_ends(report, deltas)
    }
}
