//! The diagnostics that NCBI's application saves as the messages of a BLAST archive
//! (outfmt 11).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
//! Every diagnostic that the application posts is printed (the handler it wraps) and, when
//! the application writes an archive, saved with its severity (`eDiag_Warning` 1,
//! `eDiag_Error` 2, `eDiag_Critical` 3) and its text with the white space cleaned. LOSAT prints the same lines
//! (its standard error equals NCBI's), so the lines that go to its diagnostics stream are
//! the messages: `DiagLog` collects them as they are written, and an archive takes the ones
//! saved since the previous archive (`CBlastFormat::WriteArchive`, `m_Bah.ResetMessages()`).

/// `eDiag_Warning`.
pub const WARNING: i32 = 1;
/// `eDiag_Error`.
pub const ERROR: i32 = 2;
/// `eDiag_Critical`.
pub const CRITICAL: i32 = 3;

/// What NCBI posts at one place of a run, in order: standard error shows their texts one after
/// the other, and the BLAST archive saves each post as one message of its severity
/// (`CBlastAppDiagHandler::Post`). The diagnostics stream saves each line written to it as a
/// warning (`DiagTee`), which is what the reader's and the search's one-line warnings are: they
/// are kept as lines (`lines`). A post of another severity, or whose text has several lines (an
/// exception's `what()`), is kept whole (`post`) and saved as one message (`write`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Posts(Vec<Post>);

/// One item of `Posts`.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Post {
    /// Lines that are each a warning.
    Lines(Vec<u8>),
    /// One post of `severity` (`WARNING`, `ERROR`, `CRITICAL`) with its text.
    Whole { severity: i32, text: Vec<u8> },
    /// The place of a search strategy request (`Posts::request`): writing it marks it reached.
    Request(RequestMark),
    /// The loads of a batch's prefetch (`Posts::loads`): lines whose text is made where they are
    /// written.
    Loads(Vec<crate::report::query_warnings::SubjectRead>),
    /// Lines of the query's result warnings that the call's first format does not write and a
    /// format after it does (`Posts::later`): they show nothing on the diagnostics.
    Later(Vec<u8>),
    /// Posts of `ERROR` that a read made for the bytes it replaced (`Posts::replaced`), each
    /// saved as one message, whose texts are made where they are written.
    Replaced(crate::report::serial::encoder::ReplacedPosts),
    /// Lines that NCBI inserts into `cerr` itself, not through its diagnostics handler
    /// (`Posts::cerr`): they show on the diagnostics, and the BLAST archive never saves them.
    Cerr(Vec<u8>),
    /// The posts of a query that the call's first format makes itself and a run of the BLAST
    /// archive alone does not (`Posts::first_format`): the query's result warnings, which the
    /// archive's format does not write, and the texts of the first format's reads of the
    /// subjects (its fetches one by one, and its batch prefetch where the archive alone does not
    /// prefetch: `query_warnings::query_posts`), which the archive alone does not make. They show
    /// on the diagnostics as any post; the archive's handle does not hold them for an archive
    /// written after the first format (`ArchiveHandle::unheld`).
    FirstFormat(Posts),
    /// The place of a file that NCBI saves among the posts (`Posts::save`).
    Save(SaveMark),
    /// Lines that a run of the BLAST archive alone posts here and the call's first format does
    /// not (`Posts::archive_alone`): the archive's handle saves them, and they show nothing on
    /// the diagnostics.
    ArchiveAlone(Vec<u8>),
}

/// A save of a file that NCBI makes at one place among its posts (`Posts::save`): made once, by
/// the first write of the posts that hold it (a clone of the posts holds the same save).
#[derive(Clone)]
struct SaveMark(std::sync::Arc<std::sync::Mutex<Option<SaveFn>>>);

/// A save of `SaveMark`, given the run's diagnostics for its posts.
type SaveFn =
    Box<dyn FnOnce(&mut crate::report::archive::RunDiagnostics<'_>) -> anyhow::Result<()> + Send>;

impl std::fmt::Debug for SaveMark {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SaveMark")
    }
}

impl PartialEq for SaveMark {
    fn eq(&self, other: &Self) -> bool {
        std::sync::Arc::ptr_eq(&self.0, &other.0)
    }
}

impl Eq for SaveMark {}

/// The end of a run by a save among the posts (`Posts::save`) that failed: the save's error,
/// carried by the posts' write error to the command line's end (`cli::NativeError::caught`).
#[derive(Debug)]
pub struct SaveEnd(pub anyhow::Error);

impl std::fmt::Display for SaveEnd {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.0, f)
    }
}

impl std::error::Error for SaveEnd {}

/// The error of a failed save among posts that `error` carries (`SaveEnd`), where it carries one.
pub fn save_end(error: &std::io::Error) -> Option<&anyhow::Error> {
    error
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<SaveEnd>())
        .map(|end| &end.0)
}

/// Where NCBI writes the search strategy request of the batch whose first query (the run's) is
/// `first` (`StrategyExport::write_with`), among the posts of the batch's start.
#[derive(Clone, Debug)]
struct RequestMark {
    export: crate::report::archive::strategy::StrategyExport,
    first: usize,
}

impl PartialEq for RequestMark {
    fn eq(&self, other: &Self) -> bool {
        self.first == other.first && self.export.same(&other.export)
    }
}

impl Eq for RequestMark {}

impl Posts {
    /// No post.
    pub const fn new() -> Self {
        Self(Vec::new())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-282
    /// The place where NCBI writes the search strategy request of `export`'s batch whose first
    /// query (the run's) is `first`: writing these posts there (`write`) releases the requests
    /// through that batch to the strategy stream (`StrategyExport::release_through`), interleaving
    /// any `803.7` posts and write-failure diagnostics with the stream's writes.
    pub fn request(export: crate::report::archive::strategy::StrategyExport, first: usize) -> Self {
        Self(vec![Post::Request(RequestMark { export, first })])
    }

    /// The place where NCBI saves a file (psiblast's `SavePssmToFile` of a query's PSSM, after
    /// the query's report and its other posts): writing these posts there (`write`) makes the
    /// save, once, its posts among the run's diagnostics (`RunDiagnostics`); a failed save ends
    /// the posts' write with its error (`SaveEnd`).
    pub fn save(
        save: impl FnOnce(&mut crate::report::archive::RunDiagnostics<'_>) -> anyhow::Result<()>
            + Send
            + 'static,
    ) -> Self {
        Self(vec![Post::Save(SaveMark(std::sync::Arc::new(
            std::sync::Mutex::new(Some(Box::new(save))),
        )))])
    }

    /// The posts of `lines`, each line a warning.
    pub fn of_lines(lines: Vec<u8>) -> Self {
        let mut posts = Self::new();
        if !lines.is_empty() {
            posts.0.push(Post::Lines(lines));
        }
        posts
    }

    /// The lines `lines` that NCBI writes to its standard error stream (a search's first request of its
    /// database's OIDs, `common::database::search_start_posts`), in their order: written on the
    /// diagnostics with the BLAST archive's handle muted (`ArchiveHandle::write_cerr`).
    pub fn cerr(lines: Vec<Vec<u8>>) -> Self {
        let text: Vec<u8> = lines.concat();
        match text.is_empty() {
            true => Self::new(),
            false => Self(vec![Post::Cerr(text)]),
        }
    }

    /// Adds `lines`, each line a warning.
    pub fn lines(&mut self, lines: &[u8]) {
        if lines.is_empty() {
            return;
        }
        match self.0.last_mut() {
            Some(Post::Lines(last)) => last.extend_from_slice(lines),
            _ => self.0.push(Post::Lines(lines.to_vec())),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
    /// Adds `lines`, the query's result warnings, where the call's first format is a structured
    /// one, which returns before them, and the caller takes those of the formats after it
    /// (`ReportOutputs::later_warnings`): the command line's run of such a format posts them when
    /// the query's report starts, so its writer writes them to the format's receiver there
    /// (`write_later`, `QueryWarnings::with_later`). Nothing of them shows on the diagnostics
    /// (`write`, `text`, `has_text`), which are the first format's.
    pub fn later(&mut self, lines: &[u8]) {
        if !lines.is_empty() {
            self.0.push(Post::Later(lines.to_vec()));
        }
    }

    /// `lines`, each a warning that a run of the BLAST archive alone posts here and the call's
    /// first format does not: NCBI's warning of a UTF8String header at the call's first read of
    /// one, which a load of the first format's posted before (`SeqDb::take_archive_utf8_post`,
    /// `common::database::CallUtf8::post`). The archive's handle saves them where the
    /// diagnostics stream would save them now (`ArchiveHandle::feed`: held for an archive written
    /// after the first format, `ArchiveHandle::at_query`); nothing of them shows on the
    /// diagnostics (`write`, `text`, `has_text`).
    pub fn archive_alone(lines: Vec<u8>) -> Self {
        if lines.is_empty() {
            Self::new()
        } else {
            Self(vec![Post::ArchiveAlone(lines)])
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1431-1452
    /// Adds `posts`, posts of the query that the call's first format makes itself and a run of
    /// the BLAST archive alone does not (`Post::FirstFormat`): the query's result warnings, which
    /// the first format writes when the query's report starts, and the texts of its reads of the
    /// subjects that the archive alone does not make (`query_warnings::query_posts`). In a call
    /// of several formats, the archive written after the first format saves the query's other
    /// posts that the first format writes (`ArchiveHandle::at_query`), not these.
    pub fn first_format(&mut self, posts: &Posts) {
        if posts.is_empty() {
            return;
        }
        match self.0.last_mut() {
            Some(Post::FirstFormat(last)) => last.append(posts),
            _ => self.0.push(Post::FirstFormat(posts.clone())),
        }
    }

    /// `first_format` of `lines`, each line a warning.
    pub fn first_format_lines(&mut self, lines: &[u8]) {
        self.first_format(&Self::of_lines(lines.to_vec()));
    }

    /// `posts`, the posts before each query's report, with the later lines of each query
    /// (`later`, with NCBI's lines above it; `lines` by query, none for a query beyond it).
    pub fn with_later(mut posts: Vec<Posts>, lines: &[Vec<u8>]) -> Vec<Posts> {
        for (posts, lines) in posts.iter_mut().zip(lines) {
            posts.later(lines);
        }
        posts
    }

    /// Writes the lines of `later` (with NCBI's lines above it) to `receiver`, a later format's
    /// (`ReportOutputs::later_warnings`).
    pub fn write_later(&self, receiver: &mut Vec<u8>) {
        for post in &self.0 {
            if let Post::Later(lines) = post {
                receiver.extend_from_slice(lines);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
    /// Adds the texts of the loads of a batch's prefetch (`reads`, in the order of the loads;
    /// `common::database::batch_prefetch`), each line a warning. NCBI's prefetch loads the batch's
    /// subjects after the reports of the batches before, whose loads a BLAST XML stream that cut
    /// a report did not make (`query_warnings::ReadCursor::cut`): their texts go to the prefetch's
    /// loads that make the same asks, so each load's text is made where the posts are written
    /// (`SubjectRead::placed`), not where the program models the batch.
    pub fn loads(&mut self, reads: Vec<crate::report::query_warnings::SubjectRead>) {
        if reads.iter().any(|read| read.load.is_some()) {
            self.0.push(Post::Loads(reads));
        } else {
            // No text is left to a load of a run whose lookups write none (`ReadLoad`).
            let text: Vec<u8> = reads.into_iter().flat_map(|read| read.text).collect();
            self.lines(&text);
        }
    }

    /// The reads of the loads of a batch's prefetch among these posts (`loads`), in order.
    pub fn load_reads(
        &self,
    ) -> Box<dyn Iterator<Item = &crate::report::query_warnings::SubjectRead> + '_> {
        Box::new(self.0.iter().flat_map(|post| match post {
            Post::Loads(reads) => Box::new(reads.iter()),
            Post::FirstFormat(posts) => posts.load_reads(),
            _ => Box::new([].iter())
                as Box<dyn Iterator<Item = &crate::report::query_warnings::SubjectRead>>,
        }))
    }

    /// Adds one post of `severity` whose text is `text` (with its line feed).
    pub fn post(&mut self, severity: i32, text: impl Into<Vec<u8>>) {
        let text = text.into();
        if !text.is_empty() {
            self.0.push(Post::Whole { severity, text });
        }
    }

    /// Adds the posts of `posts` (`ERROR`s, one for each byte that a read replaced), whose texts
    /// are made where they are written.
    pub fn replaced(&mut self, posts: crate::report::serial::encoder::ReplacedPosts) {
        if !posts.is_empty() {
            self.0.push(Post::Replaced(posts));
        }
    }

    /// Adds the posts of `other` after these.
    pub fn append(&mut self, other: &Posts) {
        for post in &other.0 {
            match post {
                Post::Lines(lines) => self.lines(lines),
                Post::FirstFormat(posts) => self.first_format(posts),
                Post::Whole { .. }
                | Post::Replaced(_)
                | Post::Request(_)
                | Post::Loads(_)
                | Post::Later(_)
                | Post::Cerr(_)
                | Post::Save(_)
                | Post::ArchiveAlone(_) => self.0.push(post.clone()),
            }
        }
    }

    /// These posts with the texts of their loads (`loads`) made here, once: the place where they
    /// are written. The texts that the loads take from the run's loads left out are theirs from
    /// now on.
    pub fn placed(&self) -> Posts {
        self.placed_in(None)
    }

    /// [`Posts::placed`] with the texts left out in `ledger` where it is given instead of the
    /// run's (`query_warnings::SubjectRead::placed_in`: the model of the writers).
    pub fn placed_in(
        &self,
        ledger: Option<&std::sync::Arc<crate::report::query_warnings::LoadTexts>>,
    ) -> Posts {
        let mut posts = Posts::new();
        for post in &self.0 {
            match post {
                Post::Loads(reads) => {
                    let text: Vec<u8> = reads
                        .iter()
                        .flat_map(|read| read.placed_in(ledger))
                        .collect();
                    posts.lines(&text);
                }
                Post::Lines(lines) => posts.lines(lines),
                Post::FirstFormat(own) => posts.first_format(&own.placed_in(ledger)),
                Post::Whole { .. }
                | Post::Replaced(_)
                | Post::Request(_)
                | Post::Later(_)
                | Post::Cerr(_)
                | Post::Save(_)
                | Post::ArchiveAlone(_) => posts.0.push(post.clone()),
            }
        }
        posts
    }

    /// Whether there is no post (and no request mark, `request`).
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The number of items: the posts, the runs of lines (`lines`) and the marks.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// The items from the `at`-th on (`len`), taken out of these.
    pub fn split_off(&mut self, at: usize) -> Posts {
        Posts(self.0.split_off(at))
    }

    /// Whether a post holds text on the diagnostics directly (a request mark's diagnostics are
    /// emitted on release by its strategy sink, not held here; a later format's lines, `later`,
    /// and the archive alone's, `archive_alone`, show none; loads, whose texts are made where
    /// they are written, count as text unless none of them can make one: `placed` first where it
    /// decides).
    pub fn has_text(&self) -> bool {
        self.0.iter().any(|post| match post {
            Post::Request(_) | Post::Later(_) | Post::Save(_) | Post::ArchiveAlone(_) => false,
            Post::Loads(reads) => reads
                .iter()
                .any(|read| !read.text.is_empty() || read.load.is_some()),
            Post::FirstFormat(posts) => posts.has_text(),
            Post::Lines(_) | Post::Whole { .. } | Post::Replaced(_) | Post::Cerr(_) => true,
        })
    }

    /// What standard error shows of the posts.
    pub fn text(&self) -> Vec<u8> {
        let mut text = Vec::new();
        for post in &self.0 {
            match post {
                Post::Lines(bytes) | Post::Whole { text: bytes, .. } | Post::Cerr(bytes) => {
                    text.extend_from_slice(bytes)
                }
                Post::Replaced(posts) => posts.extend_text(&mut text),
                Post::FirstFormat(posts) => text.extend(posts.text()),
                Post::Loads(reads) => text.extend(reads.iter().flat_map(|read| read.placed())),
                Post::Request(_) | Post::Later(_) | Post::Save(_) | Post::ArchiveAlone(_) => {}
            }
        }
        text
    }

    /// Writes the posts to `diagnostics`, the stream of the run's diagnostics: the lines as they
    /// are, and with the BLAST archive (`archive`, whose handle saves what that stream writes)
    /// each whole post saved as one message (`ArchiveHandle::write_post`); a request mark releases
    /// its search strategy requests to the strategy stream (`request`); the loads' texts are made
    /// here (`placed`). A later format's lines (`later`) are not the diagnostics': nothing of them
    /// is written; the archive alone's (`archive_alone`) only its handle saves. The lines of
    /// `cerr` are written with the archive's handle muted; the first
    /// format's own posts (`first_format`) with its hold suspended (`ArchiveHandle::unheld`).
    /// No post writes nothing (`write_posts` is not entered).
    #[inline(always)]
    pub fn write(
        &self,
        diagnostics: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> std::io::Result<()> {
        if self.0.is_empty() {
            return Ok(());
        }
        self.write_posts(diagnostics, archive)
    }

    // No NCBI counterpart: how LOSAT compiles `write`.
    /// [`Posts::write`] of one post or more, out of line: a run's queries mostly post nothing,
    /// and a write of no post then costs the check of `write` where it is called, not the entry
    /// and the return of this function, whose registers change with any code inlined into it
    /// (the release of a request mark's strategy requests among them).
    #[inline(never)]
    fn write_posts(
        &self,
        diagnostics: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> std::io::Result<()> {
        for post in &self.0 {
            match (post, archive) {
                (Post::Request(mark), _) => {
                    mark.export
                        .release_through(mark.first, diagnostics, archive)?
                }
                (Post::Later(_), _) | (Post::ArchiveAlone(_), None) => {}
                (Post::ArchiveAlone(lines), Some(handle)) => handle.feed(lines),
                (Post::Save(SaveMark(save)), _) => {
                    let save = save
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .take();
                    if let Some(save) = save {
                        let mut posts =
                            crate::report::archive::RunDiagnostics::new(&mut *diagnostics, archive);
                        save(&mut posts).map_err(|error| std::io::Error::other(SaveEnd(error)))?;
                    }
                }
                (Post::Loads(reads), _) => {
                    for read in reads {
                        diagnostics.write_all(&read.placed())?;
                    }
                }
                (Post::Whole { severity, text }, Some(handle)) => {
                    handle.write_post(diagnostics, *severity, text)?
                }
                (Post::Replaced(posts), Some(handle)) => {
                    for text in posts.texts() {
                        handle.write_post(diagnostics, ERROR, &text)?
                    }
                }
                (Post::Replaced(posts), None) => posts.write_to(diagnostics)?,
                (Post::Cerr(text), _) => {
                    crate::report::archive::RunDiagnostics::new(&mut *diagnostics, archive)
                        .cerr(text)?
                }
                (Post::FirstFormat(posts), Some(handle)) => {
                    handle.unheld(|| posts.write(&mut *diagnostics, archive))?
                }
                (Post::FirstFormat(posts), None) => posts.write(&mut *diagnostics, None)?,
                (Post::Lines(text) | Post::Whole { text, .. }, _) => diagnostics.write_all(text)?,
            }
        }
        Ok(())
    }
}

/// A saved message: its severity and its sanitized text.
pub type Message = (i32, Vec<u8>);

/// The messages saved since the last archive, and the line being written.
#[derive(Clone, Debug, Default)]
pub struct DiagLog {
    saved: Vec<Message>,
    line: Vec<u8>,
}

impl DiagLog {
    /// Saves the lines that `bytes` complete, each of the severity that its header shows
    /// (`line_severity`: a line of standard error is a warning or reader message, or the one-line
    /// error of a load, such as the taxonomy database's; the error lines of an aborted run are
    /// posted with `post`).
    pub fn feed(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            if byte == b'\n' {
                let line = std::mem::take(&mut self.line);
                self.post(line_severity(&line), &line);
            } else {
                self.line.push(byte);
            }
        }
    }

    /// Saves a message of the given severity (`NStr::Sanitize` of its text).
    pub fn post(&mut self, severity: i32, line: &[u8]) {
        let text = sanitize(line);
        if !text.is_empty() {
            self.saved.push((severity, text));
        }
    }

    /// The messages saved since the last call (`ResetMessages` after the archive).
    pub fn take(&mut self) -> Vec<Message> {
        std::mem::take(&mut self.saved)
    }

    /// `messages`, taken by an archive whose write failed, saved again before the later ones
    /// (the exception skips the archive's `ResetMessages`).
    pub fn restore(&mut self, mut messages: Vec<Message>) {
        messages.append(&mut self.saved);
        self.saved = messages;
    }

    /// `messages`, saved before, saved after the ones saved so far (`ArchiveHandle::at_query`).
    pub fn append(&mut self, mut messages: Vec<Message>) {
        self.saved.append(&mut messages);
    }

    /// Whether no message is waiting for an archive.
    pub fn is_empty(&self) -> bool {
        self.saved.is_empty()
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:4017-4018, 5835-5844
/// The severity of a one-line post by the header that NCBI's diagnostics write before its text,
/// the severity's name and `:` (`Error: [psiblast] Error: Tax database file has wrong magic
/// number.`, a load's lookup of the taxonomy database, NCBI BLAST+ 2.17.0 psiblast `-outfmt 11`:
/// `code 2`; `Warning: (803.10) [blastp] ...`); a line without such a header (a reader's message)
/// is a warning.
fn line_severity(line: &[u8]) -> i32 {
    severity_header(line).unwrap_or(WARNING)
}

/// The severity whose header starts `line` (`Warning: `, `Error: `, `Critical: `), or `None`
/// when no header starts it.
pub(crate) fn severity_header(line: &[u8]) -> Option<i32> {
    [
        (&b"Warning: "[..], WARNING),
        (&b"Error: "[..], ERROR),
        (&b"Critical: "[..], CRITICAL),
    ]
    .into_iter()
    .find_map(|(header, severity)| line.starts_with(header).then_some(severity))
}

/// `NStr::Sanitize` of `str` with its default flags (`fSS_print`): a printable ASCII byte stays,
/// any other byte becomes a space, runs of spaces become one, and the spaces at both ends
/// go.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:3605-3718
/// (`isprint` of the C locale is 0x20..=0x7e; a rejected byte is replaced by the space
/// `reject_replacement`, merged with the space before it, and leading and trailing spaces
/// are dropped).
pub fn sanitize(line: &[u8]) -> Vec<u8> {
    let mut out: Vec<u8> = Vec::with_capacity(line.len());
    for &byte in line {
        let byte = if (0x20..=0x7e).contains(&byte) {
            byte
        } else {
            b' '
        };
        if byte == b' ' && (out.is_empty() || out.last() == Some(&b' ')) {
            continue;
        }
        out.push(byte);
    }
    if out.last() == Some(&b' ') {
        out.pop();
    }
    out
}

#[cfg(test)]
#[path = "diag_log_tests.rs"]
mod tests;
