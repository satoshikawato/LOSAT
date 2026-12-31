//! Warnings that NCBI writes to standard error for a search, whatever the output format.

use crate::blastinput::fasta_reader::InputRecord;
use crate::report::archive::ArchiveHandle;
use crate::report::diag_log::Posts;
use crate::report::serial::encoder::ReplacedPosts;
use anyhow::Result;
use std::io::{self, Write};

/// The warnings that NCBI posts between the reports of a search: the title warnings of a
/// query batch when it is read (before the report of its first query) and the warning of
/// an invalid query when its report starts (`PrintOneResultSet`, before the query's
/// preamble). NCBI posts them on `cerr`, which the C++ library ties to `cout`, so the
/// report written so far reaches standard output before each of them; a failed write of
/// the report stops NCBI there (its stream throws, `blast_format.cpp:118-119`).
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:4086
/// NCBI reference (598d8ae6): c++/include/corelib/ncbistre.hpp:543-544
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1452
pub struct QueryWarnings<'a> {
    /// The posts to write before the report of each query, by query index (`of_posts`).
    before: &'a [Posts],
    /// The BLAST archive's handle, which saves each whole post as one message (`Posts::write`).
    archive: Option<&'a ArchiveHandle>,
    /// With `archive`, the first query whose posts `before` are not all written (`hold_unreached`).
    unreached: usize,
    /// Standard error (the CLI) or the caller's diagnostics.
    pub sink: &'a mut dyn Write,
    /// The texts of the subjects that the reports read one by one (`with_subject_reads`), and
    /// how many of them are written.
    reads: Option<ReadCursor<'a>>,
    /// The texts of the loads of the held database reports' `Hit`s where NCBI makes each report
    /// (`with_held_arrivals`), for the first format's writer, as `reads`.
    held: &'a [crate::report::blast_xml2::HeldArrival],
    /// The posts of each query whose later lines (`Posts::later`) this format's reports write to
    /// `sink`: those lines alone (`with_later`), or, where the flag is on, the format's own lines
    /// among them (`with_own_lines`).
    later: Option<(&'a [Posts], bool)>,
    /// Whether the later lines of `later`'s posts are written (`with_own_lines`: the format
    /// writes the queries' result warnings).
    later_results: bool,
    /// A later format's own ledger of the texts left out (`LoadTexts`), where it writes to `sink`
    /// the texts of the first format's reads among `later`'s posts and the reads of the subjects
    /// one by one (`with_own_lines`, `with_subject_reads`), as its own run makes them.
    own_reads: Option<std::sync::Arc<LoadTexts>>,
    /// The throw answer of that later format where its batches prefetch by the other answer of
    /// NCBI's `s_PreFetchSeqs` than the call's first format's (`with_own_lines`): its own reads'
    /// texts are that answer's (`Posts::other_answer`), not the first format's.
    own_by_other: Option<usize>,
    /// On while the posts before each query's report other than the first format's own are
    /// written (`with_shared_posts`).
    shared_posts: Option<&'a std::cell::Cell<bool>>,
    /// Where a `-html` report's own posts go apart from `sink` (`with_html_posts`), `None`: to
    /// `sink`.
    html_posts: Option<&'a mut dyn Write>,
    /// The report's place among its search's formats (`for_report`), which keeps the first call
    /// of each report's id links (`formatter_registry::InitConfig::call_posts`).
    report: usize,
    /// A PHI-BLAST batch's report is written (`phi_batch`): its queries' posts are placed, and
    /// its writers' places of a query's posts place nothing.
    phi_batch: bool,
    /// NCBI's posts of each read of a reported subject's definition line by the report's
    /// formatter (`with_title_decodes`, `title_read`).
    titles: Option<&'a TitleDecodes>,
    /// The report's first load of a subject (`with_first_load`), made once, at the first
    /// `subject_read`.
    first_load: Option<&'a mut dyn FnMut() -> io::Result<()>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:839-842
// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1865-1886
/// NCBI's posts of one read of the definition line of each reported database subject whose read
/// posts (`algorithm::common::database::title_decodes`: a title with a byte outside ' ' ..= '~'),
/// by the key that the report's writer gives the subject: what each read of a formatter writes to
/// standard error (`CSeqDB::ExtractBlastDefline` decodes the header again each time), after the
/// report written before it (the post flushes it). Boxed, made at the first subject whose read
/// posts: the reports of a database without such a title hold one pointer.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[allow(clippy::box_collection)] // the box keeps the field one pointer in every moved report
pub struct TitleDecodes(Option<Box<std::collections::HashMap<u32, ReplacedPosts>>>);

impl TitleDecodes {
    /// Sets the posts `posts` of one read of the subject `key` (their texts are made where they
    /// are written).
    pub(crate) fn insert(&mut self, key: u32, posts: ReplacedPosts) {
        self.0.get_or_insert_with(Box::default).insert(key, posts);
    }

    /// Whether no subject's read posts.
    pub fn is_empty(&self) -> bool {
        self.0.as_ref().is_none_or(|decodes| decodes.is_empty())
    }

    /// The posts of one read of the subject `key` (`None` where it posts nothing).
    pub fn of(&self, key: u32) -> Option<&ReplacedPosts> {
        self.0
            .as_ref()
            .and_then(|decodes| decodes.get(&key))
            .filter(|posts| !posts.is_empty())
    }

    /// Writes the posts of one read of the subject `key` to `sink`, after the report written so
    /// far (`report`, flushed first); nothing where the read posts nothing (`write_read_posts`).
    pub fn write_read(
        &self,
        key: u32,
        report: &mut dyn Write,
        sink: &mut dyn Write,
    ) -> io::Result<()> {
        write_read_posts(report, sink, self.of(key), &[])
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1587-1589
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1947-1955
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-375
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1465-1466
/// The taxonomy texts of the subjects that the queries' reports read one by one, where
/// `PRE_FETCH_SEQS_LIMIT` turns a batch's prefetch off: NCBI's formatter loads a subject when a
/// tabular row reads it, at its description line or, for one the description table does not
/// show, at its alignment's heading, and at its BLAST XML `Hit`; the first load of a blob looks
/// its taxids up (`x_GetTaxonomy`), and the posts of the lookup flush the report written before
/// it. By query index, the subjects whose first read writes a text, in the order the report
/// reads them, each with that text (made by the program's model of the reads,
/// `algorithm::common::database::subject_read_texts`).
#[derive(Debug, Default)]
pub struct SubjectReads {
    queries: Vec<QueryReads>,
}

/// The reads of one query's report (`SubjectReads`), in the order of the reads.
pub type QueryReads = Vec<SubjectRead>;

/// One read of a query's report: the subject as the report's writer names it (its index in the
/// hit lists), the text that its load writes in the program's model, and, in a run whose lookups
/// can write a text, what the load looks up (`ReadLoad`; then every read has an entry, with or
/// without a text of its own).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SubjectRead {
    pub subject: u32,
    pub text: Vec<u8>,
    pub load: Option<ReadLoad>,
}

impl SubjectRead {
    /// A read of `subject` whose text is `text`, without the facts of its load (the tests of the
    /// writers).
    #[cfg(test)]
    pub fn of_text(subject: u32, text: &[u8]) -> Self {
        Self {
            subject,
            text: text.to_vec(),
            load: None,
        }
    }

    /// The text of this read where it happens: the texts of the loads left out before that this
    /// load makes ([`ReadLoad::placed`]) around the model's own (also a load of a batch's prefetch,
    /// `diag_log::Posts::loads`).
    pub fn placed(&self) -> Vec<u8> {
        self.placed_in(None)
    }

    /// [`SubjectRead::placed`] with the texts left out in `ledger` where it is given instead of
    /// the run's ([`LoadTexts::left_before`], the model of the writers that walks the writers'
    /// own steps in a ledger of its own).
    pub fn placed_in(&self, ledger: Option<&std::sync::Arc<LoadTexts>>) -> Vec<u8> {
        match (&self.load, ledger) {
            (Some(load), Some(ledger)) => load.in_ledger(ledger).placed(&self.text),
            (Some(load), None) => load.placed(&self.text),
            (None, _) => self.text.clone(),
        }
    }

    /// [`ReadLoad::place`] of this read (a load of a batch's prefetch that stops,
    /// `common::database::prefetch_stop`) with the texts left out `left` instead of the run's
    /// ledger: those that the reports and prefetches before it leave where they are written
    /// ([`LoadTexts::left_before`]), for a program that models the batch before it writes them.
    pub fn place_left(&mut self, left: &std::sync::Arc<LoadTexts>) {
        if let Some(load) = &mut self.load {
            let mut moved = load.in_ledger(left);
            self.text = moved.place(std::mem::take(&mut self.text));
            (load.lead, load.opening) = (moved.lead, moved.opening);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1440-1466 (cited at
// `TaxdbRun::load`): a load asks the taxonomy database for a taxid that its volume's cache does
// not hold, and the run's first ask opens it (the static `CTaxDBFileInfo` of `GetTaxNames`).
/// What the load of a read's subject looks up, as far as it decides the texts: NCBI's lookups write
/// the texts of opening the taxonomy database at the run's first ask, and the offset error at a
/// volume's first lookup of the taxid whose record begins past the end of `taxdb.btd`
/// (`TaxDb::offset_error_taxid`; on a database with a volume whose cache can ask again,
/// `TaxdbRun::cache_collision`, at each lookup that misses the slot of that taxid), nothing else.
/// The model of the reads gives each text to the load that makes the ask, assuming every load it
/// models happens; a load that NCBI does not make (a BLAST XML `Iteration` or `Hit` that the stream
/// leaves out, `ReadCursor::cut`) leaves its texts to NCBI's next load that makes the same ask
/// (`LoadTexts`), and is LOSAT's refusal where it takes that slot on such a database
/// (`cut_refusal`: the model followed the slot through it).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReadLoad {
    /// The run's texts of the loads left out (shared by every read of the run).
    pub texts: std::sync::Arc<LoadTexts>,
    /// The volume of the loaded blob.
    pub volume: u32,
    /// Whether the load looks a positive taxid up (so it makes the run's first ask, where no load
    /// before it asked).
    pub looks_up: bool,
    /// Whether the load looks up the taxid of the offset error.
    pub offset: bool,
    /// The bytes of the model's text that are NCBI's warning of a UTF8String read for a
    /// VisibleString (its start): the lookup of the load's Seq-align id reads such a header first
    /// (`ParsedSubject::scope_utf8`, before the blob's taxonomy), and the run posts it here.
    pub lead: usize,
    /// The bytes of the model's text after `lead` that are the texts of opening.
    pub opening: usize,
    /// Whether the lookup of the load's Seq-align id reads such a header: the load takes the
    /// warning that a load NCBI does not make left (`left_out`).
    pub scope_utf8: bool,
    /// LOSAT's refusal where NCBI does not make this load (`left_out`), whose lookups take the
    /// slot of the offset error's taxid on a database whose volume holds that taxid and another of
    /// its slot (`common::database::TaxdbRun::cache_collision`): the model of the later loads
    /// followed the slot through this one. `None` for any other load.
    pub cut_refusal: Option<std::sync::Arc<str>>,
}

/// LOSAT's refusal of a load that NCBI's BLAST XML stream leaves out where LOSAT's model of the
/// taxonomy cache's slot followed the slot through it ([`ReadLoad::cut_refusal`]): no error of
/// NCBI's output stream. It travels as the `io::Error` of the report's writes
/// ([`CutRefusal::error`]), and a program that turns its report's write errors into NCBI's takes
/// it out as LOSAT's refusal ([`CutRefusal::of`]), which drops what the run holds.
#[derive(Debug)]
pub(crate) struct CutRefusal(std::sync::Arc<str>);

impl CutRefusal {
    /// The refusal `text` as the error of the report's writes.
    fn error(text: &std::sync::Arc<str>) -> io::Error {
        io::Error::new(
            io::ErrorKind::Unsupported,
            CutRefusal(std::sync::Arc::clone(text)),
        )
    }

    /// The refusal's text, where `error` is a [`CutRefusal`] of the report's writes.
    pub(crate) fn of(error: &io::Error) -> Option<&str> {
        error
            .get_ref()
            .and_then(|inner| inner.downcast_ref::<CutRefusal>())
            .map(|refusal| &*refusal.0)
    }
}

impl std::fmt::Display for CutRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for CutRefusal {}

impl ReadLoad {
    /// The load of a subject whose Seq-align id's lookup reads a header with a UTF8String where a
    /// VisibleString is expected and whose blob's taxonomy writes no text (no `taxdb.bti`, or no
    /// blob), with the run's ledger `texts`.
    pub fn of_scope_utf8(texts: std::sync::Arc<LoadTexts>) -> Self {
        ReadLoad {
            texts,
            volume: u32::MAX,
            looks_up: false,
            offset: false,
            lead: 0,
            opening: 0,
            scope_utf8: true,
            cut_refusal: None,
        }
    }

    /// The text that this load writes where it happens, `own` being the model's: after its
    /// warning of a UTF8String header (`lead`), or where it has none and its lookup reads such a
    /// header, the one that a load left out (`left_out`), the texts of opening that a load left
    /// out placed, where this load looks a taxid up, and after it the offset error that a load of
    /// the same volume left out, where this load looks that taxid up (the texts of a load are its
    /// lookup's warning, then those of opening, then those of its lookups). They are NCBI's texts
    /// of this load: the asks that the left-out load made in the model are this load's first.
    pub fn placed(&self, own: &[u8]) -> Vec<u8> {
        self.with_left_out(own.to_vec()).0
    }

    /// `placed` for the model's read of this load (`common::database::subject_read_texts`, a
    /// batch modelled after a report that left loads out): its text, whose warning and texts of
    /// opening are then those placed before its own.
    pub fn place(&mut self, own: Vec<u8>) -> Vec<u8> {
        let (text, lead, opening) = self.with_left_out(own);
        (self.lead, self.opening) = (lead, opening);
        text
    }

    /// `place` of the model's text `own` after the warning `lead` that this load's lookup posts
    /// (empty where it posts none).
    pub fn place_after(&mut self, lead: Vec<u8>, own: Vec<u8>) -> Vec<u8> {
        self.lead = lead.len();
        let mut text = lead;
        text.extend(own);
        self.place(text)
    }

    /// The text of `placed`, the length of its warning and that of its texts of opening.
    fn with_left_out(&self, own: Vec<u8>) -> (Vec<u8>, usize, usize) {
        let mut pending = self.texts.pending.lock().expect("the texts of the loads");
        if pending.is_empty() {
            return (own, self.lead, self.opening);
        }
        let (lead, own) = own.split_at(self.lead.min(own.len()));
        let mut text = lead.to_vec();
        if lead.is_empty() && self.scope_utf8 {
            text.append(&mut pending.utf8);
        }
        let lead = text.len();
        if self.looks_up {
            text.append(&mut pending.opening);
        }
        let opening = text.len() - lead + self.opening;
        text.extend_from_slice(own);
        if self.offset {
            if let Some(at) = pending
                .offsets
                .iter()
                .position(|(volume, _)| *volume == self.volume)
            {
                text.extend(pending.offsets.remove(at).1);
            }
        }
        (text, lead, opening)
    }

    /// This load with the texts left out in `texts` instead of the run's ledger
    /// ([`LoadTexts::left_before`]).
    fn in_ledger(&self, texts: &std::sync::Arc<LoadTexts>) -> ReadLoad {
        ReadLoad {
            texts: std::sync::Arc::clone(texts),
            ..self.clone()
        }
    }

    /// NCBI does not make this load, whose text in the model is `text`: its warning of a
    /// UTF8String header goes to the next load whose lookup reads such a header, its texts of
    /// opening and its offset error to the next load that makes those asks (`placed`). `Err`:
    /// LOSAT's refusal where the model followed the taxonomy cache's slot through this load
    /// (`cut_refusal`).
    pub fn left_out(&self, text: &[u8]) -> io::Result<()> {
        if let Some(refusal) = &self.cut_refusal {
            return Err(CutRefusal::error(refusal));
        }
        let (lead, text) = text.split_at(self.lead.min(text.len()));
        let (opening, offset) = text.split_at(self.opening.min(text.len()));
        let mut pending = self.texts.pending.lock().expect("the texts of the loads");
        pending.utf8.extend_from_slice(lead);
        if !opening.is_empty() {
            pending.opening.extend_from_slice(opening);
        }
        if !offset.is_empty() {
            match pending
                .offsets
                .iter_mut()
                .find(|(volume, _)| *volume == self.volume)
            {
                Some((_, texts)) => texts.extend_from_slice(offset),
                None => pending.offsets.push((self.volume, offset.to_vec())),
            }
        }
        Ok(())
    }
}

/// The texts of the loads of a run that NCBI does not make (`ReadLoad::left_out`), until the load
/// that makes their asks (`ReadLoad::placed`): a load of a later read of the report, of a later
/// batch's reads, or a later batch's prefetch (`common::database::subject_read_texts`). A text
/// that no later load asks for is never written. One per run (`TaxdbRun`).
#[derive(Debug, Default)]
pub struct LoadTexts {
    pending: std::sync::Mutex<PendingTexts>,
}

/// The run's one ledger: two are the same where they are one (the loads of one run share it).
impl PartialEq for LoadTexts {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
    }
}

impl Eq for LoadTexts {}

impl LoadTexts {
    /// No text left out (`TaxdbRun::restart`: the batches are searched again).
    pub fn clear(&self) {
        *self.pending.lock().expect("the texts of the loads") = PendingTexts::default();
    }

    /// The texts left out at a query block's start (`TaxdbRun::mark`), to which
    /// [`LoadTexts::restore`] returns.
    pub fn mark(&self) -> LoadTextsMark {
        LoadTextsMark(self.pending.lock().expect("the texts of the loads").clone())
    }

    /// Back to the texts left out at `mark` ([`LoadTexts::mark`]).
    pub fn restore(&self, mark: LoadTextsMark) {
        *self.pending.lock().expect("the texts of the loads") = mark.0;
    }

    /// Swaps the texts left out with `other`'s (`TaxdbRun::as_answer_run`: the run alone of the
    /// formats of another answer of `s_PreFetchSeqs` leaves out its own loads' texts, which the
    /// call's ledger never holds).
    pub fn swap(&self, other: &LoadTexts) {
        if std::ptr::eq(self, other) {
            return;
        }
        let mut own = self.pending.lock().expect("the texts of the loads");
        let mut others = other.pending.lock().expect("the texts of the loads");
        std::mem::swap(&mut *own, &mut *others);
    }

    /// Whether no text is left out.
    pub fn is_empty(&self) -> bool {
        self.pending
            .lock()
            .expect("the texts of the loads")
            .is_empty()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288 (cited at
    // `query_posts`: a batch's prefetch, then the result sets of its queries)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375 (cited at
    // `ReadCursor::cut`: a report's `Hit` loads its subject)
    /// The texts left out, in a ledger of their own, where the writers of a run that left nothing
    /// before have written the reports of the queries below `query` and the posts before each:
    /// the writers' own steps, run here before any of it is written, in that ledger
    /// (`ReadCursor::in_ledger`). By query, the step before its report (`before_report`, the
    /// writers' `QueryWarnings::before_query`: the reads of the reports before that they did not
    /// place, then the posts written before its report, `prefetched`, a batch's prefetch at its
    /// first query, `Posts::loads`), then its report: one whose outfmt 5 `Iteration` NCBI's XML
    /// stream cut before the first `Hit` (`cut`) makes none of its reads (`ReadCursor::cut`, as
    /// the writers' `write_posts_to` at that cut); another makes them all, at its `Hit`s or after
    /// it (`ReadCursor::subject_read`, `ReadCursor::before_query`; the ledger sees them in the same
    /// order either way). Last, the reads of the report before `query` that it did not place. For
    /// a program that models a later batch's prefetch before it writes these reports
    /// (`common::database::XmlReportsBefore`): what the run's ledger holds at that prefetch where
    /// they are written (review 6 of line DBID loadord, L2: one walk). A cut at a later `Hit` is
    /// the writer's alone (the model writes no report); a database title cannot make it (review 6).
    pub fn left_before<'p>(
        reads: &[QueryReads],
        cut: &dyn Fn(usize) -> bool,
        prefetched: &dyn Fn(usize) -> Option<&'p Posts>,
        query: usize,
    ) -> io::Result<std::sync::Arc<LoadTexts>> {
        let left = std::sync::Arc::new(LoadTexts::default());
        let mut cursor = ReadCursor::in_ledger(reads, &left);
        // Nothing is written: the model keeps the ledger only.
        let (mut report, mut sink) = (io::sink(), io::sink());
        for before in 0..query {
            // The posts' texts are made in the ledger; the model writes none of them.
            let _placed = before_report(
                Some(&mut cursor),
                prefetched(before),
                before,
                &mut report,
                &mut sink,
                None,
            )
            .expect("a model writes to no stream");
            if cut(before) {
                // The only error of a model: LOSAT's refusal of a load left out (`left_out`).
                cursor.cut(before, &mut report, &mut sink)?;
            }
        }
        cursor
            .before_query(query, &mut report, &mut sink)
            .expect("a model writes to no stream");
        Ok(left)
    }
}

/// The texts that the loads left out at a query block's start ([`LoadTexts::mark`]).
#[derive(Debug)]
pub struct LoadTextsMark(PendingTexts);

#[derive(Clone, Debug, Default)]
struct PendingTexts {
    /// NCBI's warning of a UTF8String header that a left-out load's lookup read (`ReadLoad::lead`).
    utf8: Vec<u8>,
    /// The texts of opening the taxonomy database (empty: none left out).
    opening: Vec<u8>,
    /// By volume, its offset error.
    offsets: Vec<(u32, Vec<u8>)>,
}

impl PendingTexts {
    fn is_empty(&self) -> bool {
        self.utf8.is_empty() && self.opening.is_empty() && self.offsets.is_empty()
    }
}

impl SubjectReads {
    /// Sets the reads of query `query`.
    pub fn set(&mut self, query: usize, reads: QueryReads) {
        if reads.is_empty() {
            return;
        }
        if self.queries.len() <= query {
            self.queries.resize_with(query + 1, Vec::new);
        }
        self.queries[query] = reads;
    }

    /// The texts of every query's reads, by query index (`QueryWarnings::with_subject_reads`).
    pub fn queries(&self) -> &[QueryReads] {
        &self.queries
    }
}

/// `reads` (by query) with each subject named by its rank in `ordinals` (the reported subjects'
/// ordinal ids, increasing): the name of the report writers of the programs that make the texts
/// before their hit lists name the subjects by rank (BLASTN, TBLASTX). A subject that is not
/// reported keeps no text.
pub fn reads_by_rank(reads: &[QueryReads], ordinals: &[u32]) -> Vec<QueryReads> {
    // No query has a read: no list is made for any (`ReadCursor::new` and `reads_of` take the
    // missing ones as empty).
    if reads.iter().all(Vec::is_empty) {
        return Vec::new();
    }
    reads
        .iter()
        .map(|query| {
            query
                .iter()
                .filter_map(|read| {
                    let rank = ordinals.binary_search(&read.subject).ok()?;
                    Some(SubjectRead {
                        subject: rank as u32,
                        ..read.clone()
                    })
                })
                .collect()
        })
        .collect()
}

/// The reads of query `query` in `reads`, in order.
fn reads_of(reads: &[QueryReads], query: usize) -> &[SubjectRead] {
    reads.get(query).map_or(&[], Vec::as_slice)
}

/// A report writer's call where NCBI reads a subject (`QueryWarnings::subject_read`): the
/// subject's index and the writer, flushed before a text is written or, for a writer that
/// formats into a buffer, marked at the buffer's length.
pub type SubjectReadHook<'r, W> = &'r mut dyn FnMut(u32, &mut W) -> io::Result<()>;

/// A place of a pairwise report (outfmt 0 to 4) where NCBI writes to the run's diagnostics between
/// the report's bytes, after the report written before it (`cerr`, tied to `cout`): the load of a
/// subject (`Load`: its read's text, `QueryWarnings::subject_read`), the formatter's reads of a
/// subject's definition line (`Titles`: the subject and the number of reads, each with its posts,
/// `QueryWarnings::title_read`) or, with `-html`, a read of NCBI's formatter registries (`Html`:
/// `report::html_ids::HtmlPost`, whose text the run's `-html` links give, `HtmlLinks::posts_of`).
/// The writers call their `ReportHooks` at each, in the report's order; one that formats into a
/// buffer keeps them with their offsets (`x_pairwise_par::format_piece`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReportPlace {
    Load(u32),
    Titles(u32, u8),
    Html(crate::report::html_ids::HtmlPost),
}

/// The pairwise writers' calls at the `ReportPlace`s of a query's report (`ReportHooks`).
pub type ReportHook<'r, 'h, W> = &'r mut ReportHooks<'h, W>;

/// The pairwise writers' call at each `ReportPlace` of a query's report, with the report written so
/// far (`at`: `x_pairwise_par::at_place`, or a writer's own marks), whether it takes subject loads
/// (`loads`, `QueryWarnings::reads_loads`), and whether it takes the reads of the definition lines
/// (`titles`, `QueryWarnings::reads_titles`): a report whose loads or reads post nothing, the
/// default, makes no call for them.
pub struct ReportHooks<'h, W> {
    at: &'h mut dyn FnMut(ReportPlace, &mut W) -> io::Result<()>,
    loads: bool,
    titles: bool,
}

impl<'h, W> ReportHooks<'h, W> {
    /// The calls `at`, which take subject loads and, where `titles`, the reads of the definition
    /// lines (`with_loads` disables subject loads where none writes).
    pub fn new(at: &'h mut dyn FnMut(ReportPlace, &mut W) -> io::Result<()>, titles: bool) -> Self {
        ReportHooks {
            at,
            loads: true,
            titles,
        }
    }

    /// These calls with subject loads enabled only where `loads`.
    pub fn with_loads(mut self, loads: bool) -> Self {
        self.loads = loads;
        self
    }

    /// The call at `place`, after the report written so far (`writer`).
    #[inline]
    pub fn at(&mut self, place: ReportPlace, writer: &mut W) -> io::Result<()> {
        (self.at)(place, writer)
    }

    /// The load of subject `subject` (`ReportPlace::Load`): no call where these calls do not take
    /// subject loads.
    #[inline]
    pub fn load(&mut self, subject: u32, writer: &mut W) -> io::Result<()> {
        if self.loads {
            (self.at)(ReportPlace::Load(subject), writer)
        } else {
            Ok(())
        }
    }

    /// Whether these calls take the reads of the definition lines (`ReportPlace::Titles`).
    #[inline]
    pub fn takes_titles(&self) -> bool {
        self.titles
    }
}

/// The call of a [`ReportHooks`] that writes nothing, for the tests of the writers.
#[cfg(test)]
pub fn no_places<W>(_place: ReportPlace, _writer: &mut W) -> io::Result<()> {
    Ok(())
}

/// The writing of the texts of `SubjectReads` where the reports read the subjects: every text
/// of the queries below `query` is written, and the first `next` of query `query`'s. A read
/// writes its text where it happens (`SubjectRead::placed`), with the texts that the loads NCBI
/// does not make left to it (`cut`).
pub struct ReadCursor<'a> {
    reads: &'a [QueryReads],
    query: usize,
    next: usize,
    /// The run ended at an exception of NCBI's XML stream (`end_run`): no text is written after.
    ended: bool,
    /// The ledger of the texts left out where it is not the run's (`in_ledger`: the model of the
    /// writers, `LoadTexts::left_before`); `None` for the writers.
    ledger: Option<std::sync::Arc<LoadTexts>>,
    /// The query whose reads every report reads while a PHI-BLAST batch's report is written
    /// (`QueryWarnings::phi_batch`: the batch's query with letters); `None`: each report its own.
    batch: Option<usize>,
}

impl<'a> ReadCursor<'a> {
    /// The cursor of `reads` (by query index), or `None` where no query has a read.
    pub fn new(reads: &'a [QueryReads]) -> Option<Self> {
        reads
            .iter()
            .any(|query| !query.is_empty())
            .then_some(ReadCursor {
                reads,
                query: 0,
                next: 0,
                ended: false,
                ledger: None,
                batch: None,
            })
    }

    /// The cursor of `reads` whose loads take and leave the texts left out in `ledger` instead of
    /// the run's: the writers' steps run by the model of the writers before they write
    /// (`LoadTexts::left_before`).
    fn in_ledger(reads: &'a [QueryReads], ledger: &std::sync::Arc<LoadTexts>) -> Self {
        ReadCursor {
            reads,
            query: 0,
            next: 0,
            ended: false,
            ledger: Some(std::sync::Arc::clone(ledger)),
            batch: None,
        }
    }

    /// The text of `read` where it happens (`SubjectRead::placed`, in the cursor's ledger).
    fn placed(&self, read: &SubjectRead) -> Vec<u8> {
        read.placed_in(self.ledger.as_ref())
    }

    /// The query whose reads the report of query `query` reads (`batch`).
    fn reading(&self, query: usize) -> usize {
        self.batch.unwrap_or(query)
    }

    /// Whether the report of query `query` reads a subject that may write a text.
    pub fn has_texts(&self, query: usize) -> bool {
        !self.ended && !reads_of(self.reads, self.reading(query)).is_empty()
    }

    /// The report of query `query` reads subject `subject` here (a tabular row that reads it,
    /// its description line, its alignment's heading, its BLAST XML `Hit`): the texts of the
    /// query's reads up to its first are written to `sink`, after the report written so far
    /// (`report`) is flushed, unless they are written already. A subject that the query's report
    /// read before, or that is not among its reads, writes nothing.
    pub fn subject_read(
        &mut self,
        query: usize,
        subject: u32,
        report: &mut dyn Write,
        sink: &mut dyn Write,
    ) -> io::Result<()> {
        let query = self.reading(query);
        if query < self.query || self.ended {
            return Ok(());
        }
        let from = if query == self.query { self.next } else { 0 };
        let reads = reads_of(self.reads, query);
        let Some(found) = reads
            .get(from..)
            .and_then(|rest| rest.iter().position(|read| read.subject == subject))
        else {
            return Ok(());
        };
        let mut text = self.unwritten_before(query);
        for read in &reads[from..=from + found] {
            text.extend(self.placed(read));
        }
        self.next = from + found + 1;
        write_after(report, sink, &text)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375
    /// The report of query `query` made no read after the ones written (BLAST XML: its `Iteration`
    /// threw, or one of its `Hit`s did, `blast_xml::DocumentPosts::cut`): NCBI loads a subject
    /// when it makes its `Hit` (`s_SeqAlignToXMLHit`), so the query's later reads do not happen.
    /// Their texts go to NCBI's next loads that make the same asks (`ReadLoad::left_out`); one
    /// that no later load asks for is never written. The texts of the queries before it that
    /// their reports did not place are written first, to `sink` after `report` is flushed
    /// (`before_query`).
    pub fn cut(
        &mut self,
        query: usize,
        report: &mut dyn Write,
        sink: &mut dyn Write,
    ) -> io::Result<()> {
        let query = self.reading(query);
        if query < self.query || self.ended {
            return Ok(());
        }
        self.before_query(query, report, sink)?;
        let reads = reads_of(self.reads, query);
        for read in &reads[self.next.min(reads.len())..] {
            match (&read.load, &self.ledger) {
                (Some(load), Some(ledger)) => load.in_ledger(ledger).left_out(&read.text)?,
                (Some(load), None) => load.left_out(&read.text)?,
                (None, _) => {}
            }
        }
        self.next = reads.len();
        Ok(())
    }

    /// The run ends at an exception of NCBI's XML stream (`blast_xml::DocumentPosts::ends_run`):
    /// NCBI loads nothing after it, so no text not written yet is written.
    pub fn end_run(&mut self) {
        self.ended = true;
    }

    /// Writes to `sink` the texts of the reads of the queries below `query` that their reports
    /// did not place (`subject_read`), after the report written so far (`report`) is flushed:
    /// they come after those reports.
    pub fn before_query(
        &mut self,
        query: usize,
        report: &mut dyn Write,
        sink: &mut dyn Write,
    ) -> io::Result<()> {
        self.before_query_unsaved(query, report, sink, None)
    }

    /// `before_query` of a call whose BLAST archive (`archive`) saves none of the texts
    /// (`ArchiveHandle::unsaved`): they are the first format's own, as a run of the archive alone
    /// reads no subject one by one.
    fn before_query_unsaved(
        &mut self,
        query: usize,
        report: &mut dyn Write,
        sink: &mut dyn Write,
        archive: Option<&ArchiveHandle>,
    ) -> io::Result<()> {
        if self.ended {
            return Ok(());
        }
        let text = self.unwritten_before(query);
        if text.is_empty() {
            return Ok(());
        }
        unsaved(archive, || write_after(report, sink, &text))
    }

    /// The texts not written yet of every query (a report that ends without placing them).
    fn unwritten(&mut self) -> Vec<u8> {
        if self.ended {
            return Vec::new();
        }
        let queries = self.reads.len().max(self.query + 1);
        self.unwritten_before(queries)
    }

    /// The texts not written yet of the queries below `query`, which count as written (their
    /// loads as made) after this; the cursor moves to the start of `query`'s.
    fn unwritten_before(&mut self, query: usize) -> Vec<u8> {
        if query <= self.query {
            return Vec::new();
        }
        let mut text = Vec::new();
        for read in reads_of(self.reads, self.query).iter().skip(self.next) {
            text.extend(self.placed(read));
        }
        for later in self.query + 1..query {
            for read in reads_of(self.reads, later) {
                text.extend(self.placed(read));
            }
        }
        (self.query, self.next) = (query, 0);
        text
    }
}

/// Writes the part `part` of query `query`'s report, formatted into a buffer with NCBI's
/// insertions, regions and flushes (`CutBuffer`; the serial writer's insertions, `of_writes`),
/// with the texts of the subjects it reads one by one at its `reads` (the buffer's length where
/// the serial writer reads each, and the subject; `QueryWarnings::subject_read`): `write_hit_posts`
/// of those marks alone (no texts of the writer's own).
pub fn write_marked(
    mut part: crate::report::ostream::CutBuffer,
    reads: &[(usize, u32)],
    query: usize,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
) -> io::Result<()> {
    if reads.is_empty() {
        return part.write_to(writer);
    }
    let (bytes, cuts) = part.into_parts();
    match warnings {
        Some(warnings) => {
            let posts = HitPosts {
                every: true,
                marks: reads.to_vec(),
                ends: vec![(None, 0); reads.len()],
                cuts,
                ..HitPosts::default()
            };
            let QueryWarnings { reads, sink, .. } = warnings;
            write_reads(
                &bytes,
                &posts,
                query,
                writer,
                &mut **sink,
                reads.as_mut(),
                &mut crate::report::ostream::CursorCarry::default(),
                true,
            )
        }
        // Marks alone post nothing of their own.
        None => cuts.cursor().write(writer, &bytes, 0, bytes.len()),
    }
}

/// The places in a query's report, formatted into a buffer, where NCBI loads a subject and posts
/// texts: a structured report's `Hit` (BLAST XML, XML2, JSON; `HitSink::position`) or a tabular
/// row's or pairwise line's read (`write_marked`). At each, the text of the subject's read in the
/// program's model (`ReadCursor::subject_read`), then the posts of the formatter's read of its
/// definition line (`TitleDecodes`) and the texts that the report's writer makes there (the
/// taxonomy database's messages of the XML2 and JSON documents' `Hit`s, `TaxdbPrinter`).
/// NCBI posts them on `cerr`, which flushes the report written before them (`QueryWarnings`);
/// `write` writes them so. The posts of a read of a definition line are those that
/// `TitleDecodes` holds (`'t`), whose texts are made where they are written, one at a time
/// (`write_read_posts`): a query whose `Hit`s read long titles with many bytes that NCBI replaces
/// holds no text of them. Dropping it loses them and the exception that ends the run, so it is
/// `must_use`.
#[derive(Debug, Default)]
#[must_use = "a report's posts and the exception that ends the run go through write_hit_posts"]
pub struct HitPosts<'t> {
    /// Whether every `Hit` is marked (the model's reads of the query write texts); else only one
    /// whose read of its definition line posts or whose writer makes a text.
    every: bool,
    /// By marked `Hit`: its place in the query's output and its subject.
    marks: Vec<(usize, u32)>,
    /// By marked `Hit`: the posts of its read of the definition line (`TitleDecodes::of`), and
    /// the end of the writer's texts in `texts`.
    ends: Vec<(Option<&'t ReplacedPosts>, usize)>,
    /// The texts that the writer made at the marked `Hit`s, one after the other.
    texts: Vec<u8>,
    /// What the document's writer posted while it wrote the report
    /// (`StructuredXml::take_posts`), at offsets of the report, in order.
    document: Vec<crate::report::blast_xml::writer::DocumentPost>,
    /// The report made no read after its last marked `Hit` (`DocumentPosts::cut`).
    cut: bool,
    /// The program's post of an exception that the report raised and NCBI's report function
    /// caught (`blast_xml::writer::caught_post`), after every other post of the report.
    caught: Vec<u8>,
    /// The exception that ends the run after these posts (`DocumentPosts::ends_run`).
    ends_run: Option<Box<crate::report::blast_xml::writer::RunEnding>>,
    /// The failed write of a side file that ends the run after these posts
    /// (`DocumentPosts::failed`).
    failed: Option<crate::cli::NativeError>,
    /// Where NCBI's insertions end in the report, and its regions and flushes
    /// (`DocumentPosts::cuts`).
    cuts: crate::report::ostream::Cuts,
}

impl<'t> HitPosts<'t> {
    /// The posts of a query's `Hit`s; `every` where the model's reads of the query write texts
    /// (`QueryWarnings::reads_with_texts`).
    pub fn new(every: bool) -> Self {
        Self {
            every,
            ..Self::default()
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:375-385
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:360-388
    /// The `Hit` `hit` of subject `subject` loads it at `at` (`HitSink::position`), then reads its
    /// definition line (the posts of that read: `titles`, by the key of the report's writer,
    /// `QueryWarnings::title_decodes`), then `post` writes the texts that the writer makes there (the
    /// lookups of the line's taxids). A `Hit` whose subject's lookup throws
    /// (`XmlHit::lookup_throws`) loads nothing: no read and no text of it (`post` is not called).
    #[inline(always)]
    pub fn hit(
        &mut self,
        at: usize,
        hit: &crate::report::blast_xml::XmlHit<'_>,
        subject: u32,
        titles: Option<&'t TitleDecodes>,
        post: impl FnOnce(&mut Vec<u8>) -> io::Result<()>,
    ) -> io::Result<()> {
        if hit.lookup_throws.is_some() || hit.unloaded {
            return Ok(());
        }
        let title = titles.and_then(|titles| title_posts_of(titles, subject));
        self.mark(at, subject, title, post)
    }

    /// `hit` of a `Hit` that loads its subject, whose read of its definition line posts `title`.
    #[inline(always)]
    fn mark(
        &mut self,
        at: usize,
        subject: u32,
        title: Option<&'t ReplacedPosts>,
        post: impl FnOnce(&mut Vec<u8>) -> io::Result<()>,
    ) -> io::Result<()> {
        let from = self.texts.len();
        post(&mut self.texts)?;
        if self.every || title.is_some() || self.texts.len() > from {
            self.marks.push((at, subject));
            self.ends.push((title, self.texts.len()));
        }
        Ok(())
    }

    /// Adds what the document's writer posted while it wrote the report (`DocumentPost`, at
    /// offsets of the report): each comes after the report's bytes before it, and after a `Hit`'s
    /// texts at the same place (NCBI loads a subject before it writes the `Hit`); with the cut of
    /// the report's loads and the exception that ends the run after them (`DocumentPosts`).
    pub fn document(&mut self, posts: crate::report::blast_xml::DocumentPosts) {
        let crate::report::blast_xml::DocumentPosts {
            posts,
            cut,
            ends_run,
            failed,
            caught_at: _,
            cuts,
        } = posts;
        if self.document.is_empty() {
            self.document = posts;
        } else {
            // In the report's order (`write`), whatever order the posts came in (a `Hit`'s post
            // before the writer's posts of the query's head); posts at one place keep theirs.
            self.document.extend(posts);
            self.document.sort_by_key(|post| post.at);
        }
        self.cuts.extend(cuts);
        self.cut |= cut;
        if ends_run.is_some() {
            self.ends_run = ends_run;
        }
        if failed.is_some() {
            self.failed = failed;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:757-760
    /// The report raised an exception that NCBI's report function catches: its post `post`
    /// (`blast_xml::writer::caught_post`) comes after the texts of the loads that the report made
    /// before it and the document's posts (`write_posts_to`).
    pub fn caught(&mut self, post: Vec<u8>) {
        self.caught = post;
    }

    /// Whether nothing of these posts goes to the diagnostics (no text, no read of a definition
    /// line that posts, no document post).
    fn posts_nothing(&self) -> bool {
        self.texts.is_empty()
            && self.ends.iter().all(|(title, _)| title.is_none())
            && self.document.is_empty()
            && self.caught.is_empty()
    }

    /// Writes `report`, the query's output, to `writer`, and at each marked `Hit`, after the
    /// bytes before it: `read` of its subject (the model's text, to `sink`; `writer` is the
    /// report), then the posts of its read of the definition line and the texts the writer made
    /// there, to `sink` after `writer` is flushed (`write_read_posts`); the document's posts
    /// (`document`) likewise at their places.
    /// The report's bytes are written as NCBI inserts them (`ostream::Cuts`, `cuts`).
    /// A report written in parts (`write_posts_part`): `report` is the part after those whose
    /// cursor ended in `carry`, which this one's end replaces; a part that is not the `last`
    /// carries a failure that NCBI's formatter caught at its end (`CutCursor::write_part_end`).
    pub fn write(
        &self,
        report: &[u8],
        writer: &mut dyn crate::report::ostream::ReportWrite,
        sink: &mut dyn Write,
        mut read: impl FnMut(u32, &mut dyn Write, &mut dyn Write) -> io::Result<()>,
        carry: &mut crate::report::ostream::CursorCarry,
        last: bool,
    ) -> io::Result<()> {
        let mut from = 0;
        let mut document = self.document.iter().peekable();
        let mut cuts = self.cuts.cursor_after(*carry);
        let mut written = 0;
        for (&(at, subject), &(title, end)) in self.marks.iter().zip(&self.ends) {
            while let Some(post) = document.next_if(|post| post.at < at) {
                cuts.write(writer, report, written, post.at)?;
                written = post.at;
                write_document_post(writer, &mut *sink, post)?;
            }
            cuts.write(writer, report, written, at)?;
            written = at;
            read(subject, writer, &mut *sink)?;
            let texts = &self.texts[from..end];
            from = end;
            write_read_posts(writer, &mut *sink, title, texts)?;
        }
        for post in document {
            cuts.write(writer, report, written, post.at)?;
            written = post.at;
            write_document_post(writer, &mut *sink, post)?;
        }
        if last {
            return cuts.write(writer, report, written, report.len());
        }
        cuts.write_part_end(writer, report, written)?;
        *carry = cuts.carry();
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:375-385
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:360-388
/// Cold out-of-line helper for `HitPosts::hit` so the default path (no non-ASCII titles) keeps
/// the per-Hit loop compact without spilling title-decode work across the hit writer: the posts
/// of the read of subject `subject`'s definition line (`TitleDecodes::of`), whose texts are made
/// where they are written (`HitPosts::write`).
#[cold]
#[inline(never)]
fn title_posts_of(titles: &TitleDecodes, subject: u32) -> Option<&ReplacedPosts> {
    titles.of(subject)
}

/// Writes `report`, a part of a structured document that holds no `Hit` of its own (the end of the
/// document, a held report written there), with what the document's writer posted while it wrote
/// it (`StructuredXml::take_posts`), as `write_hit_posts`.
pub fn write_document_posts(
    report: &[u8],
    posts: crate::report::blast_xml::DocumentPosts,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
) -> Result<()> {
    let mut hits = HitPosts::default();
    hits.document(posts);
    write_hit_posts(report, &hits, 0, writer, warnings)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2230
/// Writes `report`, the end of a structured document or a held report written there
/// (`StructuredXml::finish`, `StructuredXml::unwritten`), whose writing returned `written`, as
/// `write_document_posts`; where the held report raised an exception that NCBI's report function
/// catches (`CaughtException`: the stream forms 15 and 16 leave the report out), the post of it
/// by `program` (`blast_xml::writer::caught_post`) before the document's end where the epilog
/// marks it (`DocumentPosts::caught_at`), else after the other posts. Any other error is
/// returned and `report` is not written.
pub fn write_document_end<D: crate::report::blast_xml::writer::StructuredXml + ?Sized>(
    written: Result<()>,
    report: &[u8],
    document: &mut D,
    program: &str,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
) -> Result<()> {
    let mut hits = HitPosts::default();
    let caught = crate::report::blast_xml::writer::caught_post(written, &*document, program)?;
    let mut posts = document.take_posts();
    if let Some(post) = caught.and_then(|post| posts.place_caught(post)) {
        hits.caught(post);
    }
    hits.document(posts);
    write_hit_posts(report, &hits, 0, writer, warnings)
}

/// Writes query `query`'s structured report `report` with the posts of its `Hit`s
/// (`HitPosts::write`): the model's reads through the warnings' cursor
/// (`QueryWarnings::subject_read`) and the writer's texts, both to the warnings' sink (the run's
/// diagnostics; `write_posts_to`). Without warnings, the report alone: a post there would be lost,
/// which is LOSAT's internal error.
pub fn write_hit_posts(
    report: &[u8],
    hits: &HitPosts<'_>,
    query: usize,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
) -> Result<()> {
    match warnings {
        Some(warnings) => {
            let QueryWarnings { reads, sink, .. } = warnings;
            write_posts_to(report, hits, query, writer, &mut **sink, reads.as_mut())
        }
        None => {
            anyhow::ensure!(
                hits.posts_nothing(),
                "LOSAT internal error: a structured report posts on the diagnostics, but its format writes no warnings"
            );
            write_posts_to(report, hits, query, writer, &mut std::io::sink(), None)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:775-777
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:248-251
/// The one writer of a structured report's posts (`write_hit_posts`; BLASTX, whose reports keep
/// their own cursor, calls it with that): `report` to `writer` with the posts of its `Hit`s and of
/// its document (`HitPosts::write`) to `sink`, the reads' texts through `reads`. A report that made
/// no read after its last `Hit` (`DocumentPosts::cut`) moves the texts of the later reads
/// (`ReadCursor::cut`); the post of an exception that the report function caught
/// (`HitPosts::caught`) comes after them; an exception of NCBI's XML stream that ends the run is
/// returned after the posts (`blast_xml::writer::run_ending_exception`), and no text of a read is
/// written after it.
/// A failed write of the report's stream that NCBI's writer catches
/// (`ostream::is_caught_report_write_failure`: an `Iteration` of BLAST XML, whose post the stream
/// made) ends the report there as a cut one (no later `Hit` is made, nor its subject loaded); the
/// run goes on.
pub fn write_posts_to(
    report: &[u8],
    hits: &HitPosts<'_>,
    query: usize,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    sink: &mut dyn Write,
    reads: Option<&mut ReadCursor<'_>>,
) -> Result<()> {
    write_posts_part(
        report,
        hits,
        query,
        writer,
        sink,
        reads,
        &mut PartCarry::default(),
        true,
    )
}

/// What a structured report written in parts carries from one part to the next
/// (`write_posts_part`): where the cursor of NCBI's insertions ended (`ostream::CursorCarry`), and
/// whether a failure that NCBI's writer catches already ended the report (nothing of the later
/// parts is written; the `last` part writes what follows the report's end).
#[derive(Debug, Default)]
pub struct PartCarry {
    cursor: crate::report::ostream::CursorCarry,
    caught: bool,
}

/// `write_posts_to` of a report written in parts, each with its own posts (`hits`, at offsets of
/// its bytes `report`) as soon as every byte of it is final in NCBI's order (BLAST XML: after
/// each `Hit`, `HitSink::drain`), the parts before it having ended in `carry`: the bytes and
/// posts of the whole report, in the same writes, as the one `write_posts_to` of the whole report
/// with its posts. What follows the report's end (the cut of the reads, the post of a caught
/// exception, the exception that ends the run) is the `last` part's.
#[allow(clippy::too_many_arguments)]
pub fn write_posts_part(
    report: &[u8],
    hits: &HitPosts<'_>,
    query: usize,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    sink: &mut dyn Write,
    mut reads: Option<&mut ReadCursor<'_>>,
    carry: &mut PartCarry,
    last: bool,
) -> Result<()> {
    let caught = carry.caught
        || match write_reads(
            report,
            hits,
            query,
            writer,
            &mut *sink,
            reads.as_deref_mut(),
            &mut carry.cursor,
            last,
        ) {
            // The catch returns to the formatter, whose region the next insertions are in.
            Err(error) if crate::report::ostream::is_caught_report_write_failure(&error) => {
                writer.site(crate::report::ostream::Site::Report)?;
                true
            }
            written => {
                written?;
                false
            }
        };
    carry.caught = caught;
    // A side file's write that failed ends the run after the posts NCBI made before it, at the
    // part where it failed; NCBI loads nothing after it (`ReadCursor::end_run`).
    if let Some(failed) = &hits.failed {
        if let Some(cursor) = reads {
            cursor.end_run();
        }
        return Err(failed.clone().into());
    }
    if !last {
        return Ok(());
    }
    if let Some(cursor) = reads {
        if hits.ends_run.is_some() && !caught {
            cursor.end_run();
        } else if hits.cut || caught {
            cursor.cut(query, writer, &mut *sink)?;
        }
    }
    write_after(writer, sink, &hits.caught)?;
    match &hits.ends_run {
        Some(thrown) if !caught => Err(thrown.error()),
        _ => Ok(()),
    }
}

/// `HitPosts::write` of query `query`'s report (or a part of it, `write_posts_part`), the reads'
/// texts through `reads`.
#[allow(clippy::too_many_arguments)]
fn write_reads(
    report: &[u8],
    hits: &HitPosts<'_>,
    query: usize,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    sink: &mut dyn Write,
    mut reads: Option<&mut ReadCursor<'_>>,
    carry: &mut crate::report::ostream::CursorCarry,
    last: bool,
) -> io::Result<()> {
    hits.write(
        report,
        writer,
        sink,
        |subject, writer, sink| match reads.as_deref_mut() {
            Some(cursor) => cursor.subject_read(query, subject, writer, sink),
            None => Ok(()),
        },
        carry,
        last,
    )
}

/// The error of a `-html` pairwise report that posts on the diagnostics without the run's warnings
/// (`report_posts` gives them to every such report): LOSAT's internal error, not a silent loss.
pub const HTML_POSTS_WITHOUT_WARNINGS: &str =
    "LOSAT internal error: a -html report posts on the diagnostics, but its format writes no warnings";

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:756-759
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1160
/// Whether the writer of a report of format `format` posts on the run's diagnostics while it
/// writes the report, so that it gets the run's warnings (`QueryWarnings`, whose sink is the
/// diagnostics) whatever its place among the run's formats (the first format gets them anyway, for
/// the posts before each query): BLAST XML and the XML2 and JSON documents (the 803.7 posts and
/// exceptions of their streams, `write_hit_posts`, and the taxonomy database's messages at their
/// `Hit`s), the BLAST archive (NCBI's posts, which it saves as messages) and the Seq-annots of
/// outfmt 8, 9 and 12 (the posts of the bytes that NCBI's stream replaces,
/// `serial::seqalign::write_query_to`), and the pairwise and query-anchored reports (outfmt 0 to 4,
/// `ReportFormat::writes_html_links`) of a run with `-html` (`html`: the posts of their reads of
/// NCBI's formatter registries, `ReportPlace::Html`; line RG T4b fix 1: outfmt 1 to 4 at a later
/// place among a library call's formats posted without them). A writer that posts without
/// warnings is LOSAT's internal error (`write_hit_posts`, `x_pairwise_par::at_place`), not a
/// silent loss.
pub fn report_posts(format: Option<crate::blastinput::app::ReportFormat>, html: bool) -> bool {
    use crate::blastinput::app::ReportFormat;
    matches!(
        format,
        Some(
            ReportFormat::Xml
                | ReportFormat::Xml2
                | ReportFormat::Xml2S
                | ReportFormat::Json
                | ReportFormat::JsonS
                | ReportFormat::ArchiveFormat
                | ReportFormat::AsnText
                | ReportFormat::AsnBinary
                | ReportFormat::JsonSeqalign
        )
    ) || (html && format.is_some_and(ReportFormat::writes_html_links))
}

/// Writes `text` to `sink` after `report` is flushed (nothing for an empty text): LOSAT's flush,
/// which hands the report written so far to its stream; the command line's diagnostics then make
/// NCBI's writes before the text where NCBI's would come before it (`ostream::cerr_post`).
fn write_after<R: Write + ?Sized>(
    report: &mut R,
    sink: &mut dyn Write,
    text: &[u8],
) -> io::Result<()> {
    if text.is_empty() {
        return Ok(());
    }
    report.flush()?;
    sink.write_all(text)?;
    sink.flush()
}

// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1864-1885
/// `write_after` of the posts `title` of a read of a definition line (`TitleDecodes::of`), then of
/// `texts`: the text of each post is made and written in turn (`ReplacedPosts::write_to`; NCBI
/// posts each where its read meets the byte), so no more than one is held. The one writer of a
/// read's posts after the report written so far: a formatter's read (`TitleDecodes::write_read`)
/// and a `Hit`'s (`HitPosts::write`).
fn write_read_posts<R: Write + ?Sized>(
    report: &mut R,
    sink: &mut dyn Write,
    title: Option<&ReplacedPosts>,
    texts: &[u8],
) -> io::Result<()> {
    let Some(title) = title.filter(|title| !title.is_empty()) else {
        return write_after(report, sink, texts);
    };
    report.flush()?;
    title.write_to(sink)?;
    sink.write_all(texts)?;
    sink.flush()
}

/// `write_after` of a document's post `post`; one that NCBI inserts into `cerr` itself
/// (`DocumentPost::cerr`) through the one writer of such texts (`ostream::write_cerr_text`: the
/// terminal where the standard error is the file of `-logfile`, else a `cerr` text of `sink`).
fn write_document_post<R: Write + ?Sized>(
    report: &mut R,
    sink: &mut dyn Write,
    post: &crate::report::blast_xml::writer::DocumentPost,
) -> io::Result<()> {
    if !post.cerr {
        return write_after(report, sink, &post.text);
    }
    if post.text.is_empty() {
        return Ok(());
    }
    report.flush()?;
    crate::report::ostream::write_cerr_text(sink, &post.text, |sink, text| {
        sink.write_all(text)?;
        sink.flush()
    })
}

/// Where the posts of a `-html` report's reads of NCBI's formatter registries go: `posts`, the
/// sink that a caller sets apart for them (`ReportOutputs::html_posts` of a library call's later
/// search, the diagnostics for a later format of a call without receivers), else `diagnostics`,
/// the run's. The one owner of that rule, for the reports' writers
/// (`QueryWarnings::html_posts_sink`) and for the prologs' references, which every program writes
/// before its search (each program's prolog writers; line RG T4a2 fix round 3, review e N1; line RG
/// item T4b-f).
pub(crate) fn html_posts_sink<'s, W: Write + ?Sized>(
    posts: Option<&'s mut W>,
    diagnostics: &'s mut W,
) -> &'s mut W {
    match posts {
        Some(posts) => posts,
        None => diagnostics,
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:4086
// NCBI reference (598d8ae6): c++/include/corelib/ncbistre.hpp:543-544
/// Writes `text`, what a read of NCBI's formatter registries posts in a `-html` report, to
/// `posts` (`html_posts_sink`), after the report written so far (`report`), as every post of the
/// report (`write_after`). NCBI's posts go to `cerr` (its default handler), which the C++ library
/// ties to `cout`, so the report reaches standard output first (the command line's diagnostics,
/// `ostream::cerr_post`); the posts of a run whose messages follow `-logfile` (tblastx, rpsblast,
/// rpstblastn: `ncbi_environment::run_messages_follow_log`) go to that file and flush nothing
/// (`cerr_post` there; line RG T4a2 review e S1). A library call's posts go to its diagnostics,
/// never a process stream: its report is flushed before each.
pub(crate) fn write_html_post<R: Write + ?Sized>(
    report: &mut R,
    posts: &mut dyn Write,
    text: &[u8],
) -> io::Result<()> {
    write_after(report, posts, text)
}

/// The run's diagnostics (`posts`) as a writer that flushes the report written so far (`report`)
/// before each write ([`write_html_post`]): the posts that a program writes to its diagnostics
/// between the report's bytes without a writer's place for them (BLASTX's reads of a batch's
/// titles and its prefetch, before the batch's reports), which NCBI posts to `cerr`, tied to
/// `cout`: after the report written before, the prolog that `-html` keeps in `cout`'s buffer too
/// (`report::ostream::NcbiOstream`; review 1 of line DBID pf7, H2).
pub(crate) struct PostsAfterReport<'w> {
    report: &'w mut dyn Write,
    posts: &'w mut dyn Write,
}

impl<'w> PostsAfterReport<'w> {
    /// The diagnostics `posts` after the report `report`.
    pub(crate) fn new(report: &'w mut dyn Write, posts: &'w mut dyn Write) -> Self {
        Self { report, posts }
    }
}

impl Write for PostsAfterReport<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        write_html_post(self.report, self.posts, buf)?;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.posts.flush()
    }
}

/// `ArchiveHandle::unsaved` of a call that may have no archive: the posts of the search's first
/// format, and those of every format's prolog (outfmt 20's formatter's warning, a `-html` prolog's
/// references), which a run of the archive alone does not write.
pub(crate) fn unsaved<R>(archive: Option<&ArchiveHandle>, write: impl FnOnce() -> R) -> R {
    match archive {
        Some(archive) => archive.unsaved(write),
        None => write(),
    }
}

impl Drop for QueryWarnings<'_> {
    /// The texts of the reads that the report did not place (a writer that stopped early, or a
    /// read no writer marks) are written when the warnings end, so that standard error keeps
    /// every text the reports' reads write.
    fn drop(&mut self) {
        if let Some(cursor) = self.reads.as_mut() {
            let text = cursor.unwritten();
            if !text.is_empty() {
                let sink = &mut *self.sink;
                let _ = unsaved(self.archive, || sink.write_all(&text));
                let _ = sink.flush();
            }
        }
    }
}

impl<'a> QueryWarnings<'a> {
    /// These warnings with the texts of the subjects that the reports read one by one
    /// (`SubjectReads`), which the report's writer places where it reads each subject
    /// (`subject_read`). A text that the writer does not place is written after the query's
    /// report, before the next query's warnings (`before_query`, `after_last_query`).
    /// A later format's own reads (`with_own_lines`) take and leave the texts left out in its own
    /// ledger, not the run's: a BLAST XML first format's cut reports leave theirs to the run's.
    pub fn with_subject_reads(mut self, reads: &'a [QueryReads]) -> Self {
        self.reads = ReadCursor::new(reads).map(|cursor| match &self.own_reads {
            Some(ledger) => ReadCursor::in_ledger(reads, ledger),
            None => cursor,
        });
        self
    }

    /// [`QueryWarnings::with_subject_reads`] of `reads`, those that the call's first format makes
    /// one by one, where the format's own run makes them too: the call's first written format
    /// (`first`) and a later one that writes its own reads' texts (`with_own_lines`), but none
    /// whose batches prefetch by the other answer than the first format's (`by_other`: its throw
    /// answer, `FormatBatches::answers_by_other`), whose reads are not the first's
    /// (`Posts::other_answer`).
    pub(crate) fn with_reads_of_first(
        self,
        reads: &'a [QueryReads],
        (first, by_other): (bool, Option<usize>),
    ) -> Self {
        match by_other.is_none() && (first || self.own_reads.is_some()) {
            true => self.with_subject_reads(reads),
            false => self,
        }
    }

    /// These warnings with the model's texts of the loads of the held database reports' `Hit`s
    /// (`blast_xml2::HeldArrival`, by the arrival where NCBI makes each report), which the first
    /// format's writer posts there (`blast_xml2::Xml2Document::arrive`), as it writes the texts
    /// of the reads (`with_subject_reads`).
    pub fn with_held_arrivals(
        mut self,
        held: &'a [crate::report::blast_xml2::HeldArrival],
    ) -> Self {
        self.held = held;
        self
    }

    /// The model's texts of the loads of the held report that NCBI makes at the arrival of the
    /// call's report `at` (the number of the call's reports: its epilog), if this format posts
    /// them (`with_held_arrivals`).
    pub fn held_arrival(&self, at: usize) -> Option<&'a crate::report::blast_xml2::HeldArrival> {
        self.held.iter().find(|arrival| arrival.at == at)
    }

    /// Whether the reports of query `query` read a subject that writes a text (a writer that
    /// formats into buffers marks its reads only then, `subject_read`).
    pub fn reads_with_texts(&self, query: usize) -> bool {
        self.reads
            .as_ref()
            .is_some_and(|cursor| cursor.has_texts(query))
    }

    /// Whether a subject load of query `query` (`subject_read`) can run `first_load` or write
    /// read texts.
    pub fn reads_loads(&self, query: usize) -> bool {
        self.first_load.is_some() || self.reads_with_texts(query)
    }

    /// The texts of the subjects' reads (`with_subject_reads`; `None` without a read that writes
    /// one) and the sink, apart: a writer that writes texts of its own to the sink between the
    /// reads places them with the cursor (`tax_report::write_report`).
    pub fn reads_and_sink(&mut self) -> (Option<&mut ReadCursor<'a>>, &mut dyn Write) {
        (self.reads.as_mut(), &mut *self.sink)
    }

    /// The run ends at the error of a report's writer (NCBI's exception, its stream's failure):
    /// NCBI loads nothing after it, so no text of a read that is not written yet is written, also
    /// not when the warnings end (`ReadCursor::end_run`).
    pub fn end_run(&mut self) {
        if let Some(cursor) = self.reads.as_mut() {
            cursor.end_run();
        }
    }

    /// Writes `text`, what a read of NCBI's formatter registries posts in a `-html` report
    /// (`ReportPlace::Html`), to the sink of the report's posts (`html_posts_sink`), after the
    /// report written so far (`report`) where the post flushes it (`write_html_post`).
    pub fn html_post(&mut self, text: &[u8], report: &mut dyn Write) -> io::Result<()> {
        write_html_post(report, self.html_posts_sink(), text)
    }

    /// The report of query `query` reads subject `subject` here (`ReadCursor::subject_read`),
    /// after the report written so far (`report`).
    pub fn subject_read(
        &mut self,
        query: usize,
        subject: u32,
        report: &mut dyn Write,
    ) -> io::Result<()> {
        if let Some(load) = self.first_load.take() {
            report.flush()?;
            load()?;
        }
        match self.reads.as_mut() {
            Some(cursor) => cursor.subject_read(query, subject, report, &mut *self.sink),
            None => Ok(()),
        }
    }

    /// The posts `before` of each query, written to `sink`, whose whole posts the BLAST archive's
    /// handle `archive` saves as one message each (`Posts::write`).
    pub fn of_posts(
        before: &'a [Posts],
        archive: Option<&'a ArchiveHandle>,
        sink: &'a mut dyn Write,
    ) -> Self {
        Self {
            before,
            archive,
            unreached: 0,
            sink,
            reads: None,
            held: &[],
            later: None,
            later_results: true,
            own_reads: None,
            own_by_other: None,
            shared_posts: None,
            html_posts: None,
            report: 0,
            phi_batch: false,
            titles: None,
            first_load: None,
        }
    }

    /// These warnings with NCBI's posts of each read of a reported subject's definition line by
    /// the report's formatter (`TitleDecodes`; `None`, or empty: no read posts), which the
    /// report's writer writes where it reads the definition line (`title_read`).
    pub fn with_title_decodes(mut self, titles: Option<&'a TitleDecodes>) -> Self {
        self.titles = titles.filter(|titles| !titles.is_empty());
        self
    }

    /// Whether a read of the definition line of some subject posts (`with_title_decodes`): a
    /// writer that formats into buffers marks where it reads them only then.
    pub fn reads_titles(&self) -> bool {
        self.titles.is_some()
    }

    /// The posts of the formatter's reads of the reported subjects' definition lines
    /// (`with_title_decodes`; `None` where none posts), for a writer that places them itself
    /// (`HitPosts::hit`, `tax_report::TaxReport::write_query`) and for a table's row, which asks
    /// whether its read posts (`report::tabular::TabularWriter::title_posts`).
    pub fn title_decodes(&self) -> Option<&'a TitleDecodes> {
        self.titles
    }

    /// Whether a read of the definition line of the subject `subject` (the key of the report's
    /// writer) posts (`with_title_decodes`): a writer that formats into buffers writes them out
    /// before `title_read` only then.
    pub fn title_posts(&self, subject: u32) -> bool {
        self.titles
            .is_some_and(|titles| titles.of(subject).is_some())
    }

    /// The report's formatter reads the definition line of the subject `subject` (the key of its
    /// writer, `with_title_decodes`) here, after the report written so far (`report`).
    pub fn title_read(&mut self, subject: u32, report: &mut dyn Write) -> io::Result<()> {
        match self.titles {
            Some(titles) => titles.write_read(subject, report, &mut *self.sink),
            None => Ok(()),
        }
    }

    /// These warnings for the report of the search's `report`th format (from 0), whose `-html`
    /// id links call `InitConfig` as a run of that format alone calls it
    /// (`formatter_registry::InitConfig::call_posts`): the first call of each report writes the
    /// call's posts (NCBI's `m_Reg` is a static of the process, which a run of one format has;
    /// line RG T4a2 fix round 2, review c C3 = review d D5, a library call of formats 0 and 0).
    pub fn for_report(mut self, report: usize) -> Self {
        self.report = report;
        self
    }

    /// These warnings with `posts` (`Some`) as the sink of the posts of a `-html` report's reads
    /// of NCBI's formatter registries (`html_post`; the prologs' references
    /// post through `html_posts_sink`), where `sink` takes texts that the call writes elsewhere:
    /// the repeats of a later search of a library call (`ReportOutputs::html_posts`) and the
    /// standard error of a later format of a call without receivers, which goes nowhere
    /// (`local_blast::ReportStderr::Dropped`), so that each report posts what a run of its format
    /// alone posts, also in a call of several formats (line RG T4a2 fix round 2, review c C3 =
    /// review d D5). `None` leaves them on `sink`.
    pub fn with_html_posts(mut self, posts: Option<&'a mut dyn Write>) -> Self {
        if posts.is_some() {
            self.html_posts = posts;
        }
        self
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1388-1390
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1587-1589
    /// These warnings with `load` (`Some`) made at the report's first read of a subject
    /// (`subject_read`), after the report written so far (flushed first), before that read's
    /// text: where no prefetch looked the subjects up first,
    /// NCBI's formatter looks a subject up by its Seq-id there (`SeqidToOids`), which builds the
    /// OID list of a database whose constructor did not (blast_formatter's lines of that build,
    /// `SeqDb::take_cerr`, at the first description line or, without one, at the first
    /// alignment's heading).
    pub fn with_first_load(mut self, load: Option<&'a mut dyn FnMut() -> io::Result<()>>) -> Self {
        self.first_load = load;
        self
    }

    /// The report's place among its search's formats (`for_report`).
    pub(crate) fn report(&self) -> usize {
        self.report
    }

    /// The sink of the `-html` report's own posts (`with_html_posts`, else `sink`:
    /// `query_warnings::html_posts_sink`).
    pub(crate) fn html_posts_sink(&mut self) -> &mut dyn Write {
        html_posts_sink(self.html_posts.as_deref_mut(), &mut *self.sink)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1452
    /// These warnings for the format that writes the search's posts in a later search of its
    /// call (`api::local_blast::ReportStderr::Apart`) and writes the queries' result warnings,
    /// which those posts leave out there: before each query's report the later lines of
    /// `posts[query]` (`Posts::later`) go to `sink`, after the query's posts, as the command line's
    /// run of the format posts them when the query's report starts. A report that stops has written
    /// those of the queries it reached.
    pub fn with_later(mut self, posts: &'a [Posts]) -> Self {
        self.later = Some((posts, false));
        self
    }

    /// `with_later` of a format whose standard error all goes to its receiver
    /// (`api::local_blast::ReportStderr::Own`): before each query's report, to `sink`, with the
    /// format's other lines, the later lines of `posts[query]` where the format writes the
    /// queries' result warnings (`results`), and where `reads`, the texts of the first format's
    /// reads among them (`Posts::write_own`, in a ledger of this format's own, which its reads
    /// one by one take too, `with_subject_reads`; line WQA's walk F2, plan C' and open point (ii),
    /// 2026-12-24). Where the format's batches prefetch by the other answer of NCBI's
    /// `s_PreFetchSeqs` (`by_other`: the format's throw answer,
    /// `common::database::FormatBatches::by_other`), the texts of that answer's reads instead
    /// (`Posts::other_answer`; piece (d)).
    pub(crate) fn with_own_lines(
        mut self,
        posts: &'a [Posts],
        results: bool,
        (reads, by_other): (bool, Option<usize>),
    ) -> Self {
        // Also where the format writes neither: the BLAST archive's posts that a run of it alone
        // makes (`Posts::archive_alone`) are its own lines.
        self.later = Some((posts, true));
        self.later_results = results;
        self.own_reads = reads.then(std::sync::Arc::default);
        self.own_by_other = by_other;
        self
    }

    /// These warnings with `shared_posts` on while the posts before each query's report other
    /// than the first format's own (`Posts::first_format`) are written to `sink`: the search's
    /// posts that the run of every format writes, which the copy of the first format's standard
    /// error to its receiver leaves out (`api::local_blast::ReportStderr::Copied`; line WQA's
    /// walk F2, plan C', 2026-12-24).
    pub(crate) fn with_shared_posts(mut self, shared_posts: &'a std::cell::Cell<bool>) -> Self {
        self.shared_posts = Some(shared_posts);
        self
    }

    /// `with_later` or `with_own_lines` as `lines` says
    /// (`api::local_blast::LaterReceivers::stderr`).
    pub(crate) fn with_later_lines(
        self,
        posts: &'a [Posts],
        lines: crate::api::local_blast::LaterLines,
    ) -> Self {
        use crate::api::local_blast::LaterLines;
        match lines {
            LaterLines::None => self,
            LaterLines::Own {
                query_warnings,
                reads,
                by_other,
            } => self.with_own_lines(posts, query_warnings, (reads, by_other)),
            LaterLines::Results => self.with_later(posts),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:304-308 and 562
    /// Writes the warnings that come after the report of the last of `queries` queries and before
    /// the epilog (psiblast's warnings of the last query's PSSM reads, which it makes after the
    /// query's report): `before[queries]` where the caller sets it, as `before_query`. A report
    /// writer calls it after its last query, before an epilog it writes (review 2 of line DBID
    /// pssmread, H4).
    pub fn after_last_query(&mut self, queries: usize, report: &mut dyn Write) -> io::Result<()> {
        self.before_query(queries, report)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
    /// These warnings for the report of a PHI-BLAST batch (`PhiBatch` of blastp's engine): the
    /// posts of each of its `queries` are written here, in turn (`before_query`), after the report
    /// written so far (`report`); then, until the guard returned is dropped, the batch's writers
    /// place no query's posts (`before_query`, `after_last_query` write nothing), and every report
    /// of the batch (one for each occurrence of the pattern, numbered as results, not as queries)
    /// reads the subjects that `searched` reads (`ReadCursor::batch`): the batch is one search
    /// of its query with letters, whose hits each result shows, so a subject's text is written
    /// where the first of the batch's reports reads it. This is the one place of a PHI-BLAST
    /// batch's query posts and the one key of its reads, for every format. `None` without warnings.
    pub fn phi_batch<'w>(
        warnings: Option<&'w mut Self>,
        queries: std::ops::Range<usize>,
        searched: usize,
        report: &mut dyn Write,
    ) -> io::Result<Option<PhiBatchWarnings<'w, 'a>>> {
        let Some(warnings) = warnings else {
            return Ok(None);
        };
        warnings.enter_phi_batch(queries, searched, report)?;
        Ok(Some(PhiBatchWarnings { warnings }))
    }

    /// `phi_batch` without its guard, for a writer that holds these warnings across its batches
    /// (the XML2 and JSON documents of PHI-BLAST's results, `blast_xml::write_blastp_xml`): the
    /// posts of `queries`, then the batch's mode until `leave_phi_batch`.
    pub fn enter_phi_batch(
        &mut self,
        queries: std::ops::Range<usize>,
        searched: usize,
        report: &mut dyn Write,
    ) -> io::Result<()> {
        for query in queries {
            self.before_query(query, report)?;
        }
        self.phi_batch = true;
        if let Some(cursor) = self.reads.as_mut() {
            cursor.batch = Some(searched);
        }
        Ok(())
    }

    /// The end of a PHI-BLAST batch's mode (`enter_phi_batch`, the drop of `phi_batch`'s guard):
    /// each query's posts and reads are its own again.
    pub fn leave_phi_batch(&mut self) {
        self.phi_batch = false;
        if let Some(cursor) = self.reads.as_mut() {
            cursor.batch = None;
        }
    }

    /// Writes the warnings of query `index`, after the report written so far (`report`)
    /// is flushed; a failed flush returns before them. Then the query's later lines (`with_later`,
    /// `with_own_lines`), without a flush: they go to the format's receiver, not to the diagnostics.
    pub fn before_query(&mut self, index: usize, report: &mut dyn Write) -> io::Result<()> {
        if self.phi_batch {
            return Ok(());
        }
        let result = self.before_query_inner(index, report);
        if result.is_err() {
            // A failed write (report failure or strategy write fault) ends NCBI's run before any
            // later query's reads happen: keep `Drop` from dumping unread `ReadCursor` texts.
            self.end_run();
        }
        result
    }

    // No NCBI counterpart: NCBI's command line writes one format.
    /// The report of this format ended before the last query, and the call's other formats go on
    /// (`FormatRefusal::refused`): the posts of the queries that it did not reach, which no format
    /// after it writes, are held for the BLAST archive as those of the queries before
    /// (`ArchiveHandle::hold`), whose own run reaches them (review r1 of PR #2458, F1). They show
    /// nothing on the diagnostics, where this format's own run ended too. A format that is not the
    /// call's first has no such posts.
    #[cold]
    pub fn hold_unreached(&mut self) -> io::Result<()> {
        let Some(archive) = self.archive else {
            return Ok(());
        };
        for (query, posts) in self.before.iter().enumerate().skip(self.unreached) {
            archive.hold(query, || posts.save_unwritten(&mut *self.sink, archive))?;
        }
        self.unreached = self.before.len();
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
    fn before_query_inner(&mut self, index: usize, report: &mut dyn Write) -> io::Result<()> {
        // The texts of the reads that the reports before did not place are written before the hold
        // of the query's posts (`ArchiveHandle::at_query`).
        let archive = self.archive;
        let placed = before_report(
            self.reads.as_mut(),
            self.before.get(index),
            index,
            report,
            &mut *self.sink,
            archive,
        )?;
        let shared_posts = self.shared_posts;
        let sink = &mut *self.sink;
        // `report` is flushed before the first diagnostic byte (`cerr`'s tie).
        let mut write = |posts: Posts| -> io::Result<()> {
            write_tied(&posts, &mut || report.flush(), sink, archive, shared_posts)
        };
        // The BLAST archive's handle saves the query's posts where a run of the archive alone
        // saves them: where the archive reaches the query (`ArchiveHandle::at_query`). Without an
        // archive nothing is written for a query without posts, as most are.
        match (archive, placed) {
            (Some(archive), placed) => {
                archive.at_query(index, || placed.map_or(Ok(()), write))?;
                self.unreached = index + 1;
            }
            (None, Some(posts)) if !posts.is_empty() => write(posts)?,
            (None, _) => {}
        }
        // The query's result warnings of a later format (`with_later`), with the texts of its own
        // reads among the query's posts where it writes them (`with_own_lines`).
        if let Some((posts, own)) = self.later {
            if let Some(posts) = posts.get(index) {
                match own {
                    false => posts.write_later(&mut *self.sink)?,
                    true => posts.write_own(
                        self.own_reads.as_ref(),
                        self.later_results,
                        self.own_by_other,
                        &mut *self.sink,
                    )?,
                }
            }
        }
        Ok(())
    }
}

/// The warnings of a PHI-BLAST batch's report (`QueryWarnings::phi_batch`), which the batch's
/// writers take as the warnings of any report; dropping it ends the batch.
pub struct PhiBatchWarnings<'w, 'a> {
    warnings: &'w mut QueryWarnings<'a>,
}

impl<'a> std::ops::Deref for PhiBatchWarnings<'_, 'a> {
    type Target = QueryWarnings<'a>;

    fn deref(&self) -> &Self::Target {
        self.warnings
    }
}

impl std::ops::DerefMut for PhiBatchWarnings<'_, '_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.warnings
    }
}

impl Drop for PhiBatchWarnings<'_, '_> {
    fn drop(&mut self) {
        self.warnings.leave_phi_batch();
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
/// Writes `posts` to `sink`, the run's diagnostics (`Posts::write`, with the BLAST archive
/// `archive`), as NCBI's `cerr`, which is tied to `cout`: `tie` makes what LOSAT holds of the
/// report reach the report's stream, once, before the first byte that reaches `sink`
/// (`TiedDiagnostics`). Reader messages, `803.7` posts of replaced bytes (those of a search
/// strategy request's mark too, which it posts as it releases the request) and strategy
/// write-failure diagnostics run it before they are written, and a request of
/// `-export_search_strategy -` runs it as it flushes `sink` before its first insertion into the
/// report's stream (`ostream::insert_request`, `TiedDiagnostics::flush`); posts that neither
/// write nor flush `sink` (a request mark whose request goes to a file and posts nothing: NCBI's
/// `SaveSearchStrategy` does not flush `cout`) leave it unrun. `sink` is flushed after the posts
/// where `tie` ran. The one owner of the tie for posts written before a report: a query's
/// (`QueryWarnings::before_query`) and a later batch's of BLASTN's report stream
/// (`x_rpt_stream::Stream::posts_before_wait`). `shared_posts`: `Posts::write_with`.
pub(crate) fn write_tied(
    posts: &Posts,
    tie: &mut dyn FnMut() -> io::Result<()>,
    sink: &mut dyn Write,
    archive: Option<&ArchiveHandle>,
    shared_posts: Option<&std::cell::Cell<bool>>,
) -> io::Result<()> {
    let mut tied = TiedDiagnostics {
        tie,
        sink,
        flushed: false,
    };
    posts.write_with(&mut tied, archive, shared_posts)?;
    if tied.flushed {
        tied.sink.flush()?;
    }
    Ok(())
}

/// The diagnostics of `write_tied`: `tie` runs once, before the first non-empty write to `sink`
/// or its first flush.
struct TiedDiagnostics<'a> {
    tie: &'a mut dyn FnMut() -> io::Result<()>,
    sink: &'a mut dyn Write,
    flushed: bool,
}

impl Write for TiedDiagnostics<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if !buf.is_empty() && !self.flushed {
            (self.tie)()?;
            self.flushed = true;
        }
        self.sink.write(buf)
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        if !buf.is_empty() && !self.flushed {
            (self.tie)()?;
            self.flushed = true;
        }
        self.sink.write_all(buf)
    }

    /// A flush of `cerr` flushes its tie first too: the search strategy of
    /// `-export_search_strategy -` (`ostream::CoutStrategy`), which NCBI inserts into the report's
    /// `cout`, flushes here before its first insertion, so that what LOSAT holds of the report
    /// before it reaches the report's stream first.
    fn flush(&mut self) -> io::Result<()> {
        if !self.flushed {
            (self.tie)()?;
            self.flushed = true;
        }
        self.sink.flush()
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288 (cited at `query_posts`)
/// The writers' step before the report of query `query` (`QueryWarnings::before_query`, and the
/// model of the writers, `LoadTexts::left_before`, which runs it before anything is written): the
/// texts of the reads that the reports of the queries before it did not place
/// (`ReadCursor::subject_read`), which come after those reports (to `sink`, after `report` is
/// flushed), then the posts written before its report (`posts`), whose loads' texts (a batch's
/// prefetch, `Posts::loads`) are made here, where NCBI's prefetch loads the subjects: after the
/// reports of the batches before (`Posts::placed`, in the cursor's ledger). The caller writes the
/// posts returned.
fn before_report(
    cursor: Option<&mut ReadCursor<'_>>,
    posts: Option<&Posts>,
    query: usize,
    report: &mut dyn Write,
    sink: &mut dyn Write,
    archive: Option<&ArchiveHandle>,
) -> io::Result<Option<Posts>> {
    let ledger = match cursor {
        Some(cursor) => {
            cursor.before_query_unsaved(query, report, sink, archive)?;
            cursor.ledger.as_ref()
        }
        None => None,
    };
    Ok(posts.map(|posts| posts.placed_in(ledger)))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
/// The posts written before each query's report (`QueryWarnings::of_posts`) from the lines of
/// each query (`lines`, each line a warning), NCBI's posts of the bytes replaced in the search
/// strategy requests of the batches (`requests`: each with the batch's first query, numbered as
/// `lines`, in order; `StrategyExport::take_posts`) and the texts of the batches' prefetches
/// (`prefetches`, the same way; `common::database::batch_prefetch`, whose loads' texts are made
/// where they are written, `Posts::loads`). NCBI posts a request's when it writes the request,
/// after it read the batch and before the batch's search, and the prefetch's after the search:
/// in the batch's first query, after the reader's messages of the batch (the first
/// `reader(query)` bytes of its lines), the request's, the prefetch's, then the rest (the query's
/// own warnings). NCBI's posts of its first read of the reported sequences' headers
/// (`header_read`: with the first query of the batch whose Seq-aligns read them,
/// `common::database::Utf8Read`) come after the search, before the prefetch: at the batch's first
/// query after its request's posts and before its prefetch's. The posts of the search's first
/// request of its database's OIDs (`search_start`: the lines of the alias files' id lists where
/// NCBI builds the OID list there, `common::database::search_start_posts`, with the first query
/// of the batch whose search makes it) come after the request's posts and before the rest.
/// NCBI's posts of the titles that each batch's Seq-aligns read (`titles`, the same way;
/// `common::database::batch_title_posts`) come after its first read of a UTF8String header and
/// before its prefetch's posts. A call with the BLAST archive beside other formats posts them
/// where every format writes the Seq-aligns as they are
/// (`common::database::TitleReads::SeqAligns`), and a run of the archive alone makes the same:
/// they are not the first format's own, and are held for the archive like the reader's
/// (`ArchiveHandle::at_query`). (The posts of a prefetch's loads that they carry,
/// `TitleReads::Prefetched`, are of a call of one format only.) The posts of the prefetches of the
/// other answer of `s_PreFetchSeqs`, which only a later format whose batches prefetch by it writes
/// (`Posts::other_answer`), come after those of `titles` in that list: the place of its own run's
/// prefetch, in whose batch the first format does not prefetch.
/// Of every query, the bytes of its lines after `reader(query)` (its result warnings, the texts
/// of the first format's reads one by one) are the first format's own (`Posts::first_format`): a
/// run of the BLAST archive alone makes none of them. So are the prefetch's posts, but where a run
/// of the archive alone prefetches too (`archive_prefetches`: psiblast's and multi-round
/// deltablast's at `INT_MAX`, `PrefetchFormat::reads_at`), which makes them at the same place:
/// then they are held for the archive like the reader's (`ArchiveHandle::at_query`).
/// Of a query's own bytes, the first `results(query)` are its result warnings (`Post::Result`,
/// which a later format's own lines leave out, `Posts::write_own`), the rest the texts of the
/// first format's fetches. The query's result warnings kept for the formats after the first
/// (`later`, by query, none for a query beyond it; `Posts::later`) come after its result warnings
/// and before those texts, where a later format's own run writes them (line WQA's walk F2, open
/// point (ii), 2026-12-24).
#[allow(clippy::too_many_arguments)]
pub fn query_posts(
    lines: Vec<Vec<u8>>,
    requests: Vec<(usize, Posts)>,
    titles: Vec<(usize, Posts)>,
    prefetches: Vec<(usize, Posts)>,
    archive_prefetches: bool,
    reader: impl Fn(usize) -> usize,
    results: impl Fn(usize) -> usize,
    later: &[Vec<u8>],
    header_read: Option<(usize, Posts)>,
    search_start: Option<(usize, Posts)>,
) -> Vec<Posts> {
    // A batch's search start after its request, its first read of a UTF8String header after
    // both, its Seq-aligns' title reads after those, and its prefetch after all (a stable sort
    // keeps the order of each list).
    let mut requests: Vec<(usize, Posts)> = requests
        .into_iter()
        .chain(search_start.filter(|(_, posts)| !posts.is_empty()))
        .chain(header_read)
        .chain(titles)
        .chain(prefetches.into_iter().map(|(first, prefetch)| {
            if archive_prefetches {
                return (first, prefetch);
            }
            let mut posts = Posts::new();
            posts.first_format(&prefetch);
            (first, posts)
        }))
        .collect();
    requests.sort_by_key(|&(first, _)| first);
    let mut requests = requests.into_iter().peekable();
    let mut posts: Vec<Posts> = lines
        .into_iter()
        .enumerate()
        .map(|(query, mut lines)| {
            // The query's own warnings, after the reader's messages, are the first format's.
            let rest = lines.split_off(reader(query).min(lines.len()));
            let mut posts = Posts::of_lines(lines);
            while let Some((_, request)) = requests.next_if(|&(first, _)| first <= query) {
                posts.append(&request);
            }
            let (result, fetches) = rest.split_at(results(query).min(rest.len()));
            let mut own = Posts::new();
            own.result_lines(result);
            posts.first_format(&own);
            if let Some(later) = later.get(query) {
                posts.later(later);
            }
            posts.first_format_lines(fetches);
            posts
        })
        .collect();
    // A request whose batch starts after the last query's lines (none is made) keeps its posts
    // after them.
    for (_, request) in requests {
        match posts.last_mut() {
            Some(last) => last.append(&request),
            None => posts.push(request),
        }
    }
    posts
}

/// The posts of each query (`posts`, made for the call's first format) as the first written
/// format writes them to the diagnostics (`Posts::led_by`; `ReportOutputs::lead_posts`): `lead`
/// gives, where that is a later format, the ones before it having failed alone, its throw answer
/// where its batches prefetch by the other answer of NCBI's `s_PreFetchSeqs`, and whether it
/// writes the queries' result warnings. The posts themselves, not copied, where the call's first
/// format is written.
pub(crate) fn lead_posts(
    posts: &[Posts],
    lead: Option<(Option<usize>, bool)>,
) -> std::borrow::Cow<'_, [Posts]> {
    match lead {
        None => posts.into(),
        Some((by_other, results)) => (posts.iter())
            .map(|query| query.led_by(by_other, results))
            .collect(),
    }
}

/// The warning for a query whose ungapped Karlin-Altschul parameters cannot be computed.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2783-2790
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:37-40
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:534-543
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:283-291
/// The local ID of an input query is `Query_<n>` and its title is the FASTA defline.
///
/// `index` is the 0-based position of the query in the input; `program` is the lower-case
/// program name that NCBI's diagnostics print (`[tblastn]`, `[blastn]`).
#[cfg(test)]
pub fn invalid_query_warning<R: InputRecord>(program: &str, index: usize, query: &R) -> Vec<u8> {
    query_warning(program, index, query, &[INVALID_QUERY_MESSAGE.to_string()])
}

/// The warning of each query of the first query batch of a search with the IDENTITY matrix and a
/// composition mode above 0, which NCBI searches in mode 0 (blastp and tblastn; IDENTITY has no
/// composition data; the reset stays in the options of the later batches).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:150-154
pub const IDENTITY_CBS_RESET_MESSAGE: &str = "Composition-based statistics cannot be used with the IDENTITY matrix, resetting the composition-based statistics option to 0";

/// NCBI's `kBlastErrMsg_CantCalculateUngappedKAParams` (see `invalid_query_warning`).
pub const INVALID_QUERY_MESSAGE: &str = "Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options";

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:207-214
/// The warning of each query of a searched batch when a list kept no sequence of the database
/// (`SeqDb::filtered_empty`). NCBI adds it in the preliminary search, after the messages of the
/// set-up are sorted, so it comes last (`sorted_query_messages`; probes C31 and D01 of line DI-8).
/// A batch without a valid context is not searched and does not have it.
pub const EMPTY_DATABASE_MESSAGE: &str = "Filtering resulted in an empty database.";

/// The messages of a query's result, which its warning writes to standard error
/// (`query_warning`) and the XML reports keep with the query (BLASTP and TBLASTN): the O
/// characters read as X (`replaced_o_message`), IDENTITY's reset of the composition mode
/// (`IDENTITY_CBS_RESET_MESSAGE`, for the queries of the first query batch), a record without
/// letters or else a query without a valid context (`INVALID_QUERY_MESSAGE`), and a database that
/// a list left empty (`EMPTY_DATABASE_MESSAGE`). `query_warning` sorts them as NCBI does.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:615-640
pub fn query_messages(
    seq: &[u8],
    valid: bool,
    identity_cbs_reset: bool,
    empty_database: bool,
) -> Vec<String> {
    messages_of(
        seq,
        QueryRead::Protein,
        None,
        valid,
        identity_cbs_reset.then_some(IdentityReset::Searched),
        empty_database,
    )
}

/// How a query's set-up reads its letters (`messages_of`): as a protein, whose O characters it
/// reads as X with a warning (`replaced_o_message`), or as the nucleotides of a translated query
/// (BLASTX, TBLASTX, RPSTBLASTN), which it reads without warnings.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:548-552 and 606-623
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum QueryRead {
    Protein,
    Translated,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:142-170
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:67-109, 151-156 and 244-247
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-221
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1027-1054
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:295-304
/// The order of a query's two messages where IDENTITY reset the composition mode of its batch, the
/// first (the reset's message, without a query: `kBlastMessageNoContext`), and its read passes its
/// earlier record's end (`query_batch::RepeatQuery::message`, with the query's index).
/// `CSearchMessage::operator<` is true when any field is smaller, so each is below the other and
/// each sort of NCBI's (`TSearchMessages::RemoveDuplicates`) puts the later one first: the order
/// follows from the sorts the batch takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum IdentityReset {
    /// No query of the batch has `INVALID_QUERY_MESSAGE`. One sort, at the end of the set-up, of
    /// the read's message, the reset's and the read's again; NCBI removes adjacent repeats only.
    Searched,
    /// A query has it: a sort before that one; the read's message comes first, once.
    SearchedWithInvalid,
    /// No query has a valid context, so NCBI does not search the batch: one more `Combine`; the
    /// reset's comes first.
    Skipped,
}

impl IdentityReset {
    /// The reset of a call whose first `warned` queries are those of the batch that IDENTITY
    /// reset (`QueryBatches::identity_warned`), `None` for a call without them: `valid` tells the
    /// call's queries with a valid context, `skipped` whether NCBI does not search that batch,
    /// `scopes` the call's repeats, `empty` its records without letters. Without a repeat no order
    /// depends on it, and the queries are not read.
    pub(crate) fn of_call(
        warned: usize,
        valid: &[bool],
        skipped: bool,
        scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
        empty: impl Fn(usize) -> bool,
    ) -> Option<Self> {
        if warned == 0 {
            return None;
        }
        let repeats = crate::blastinput::query_batch::repeat_slice_from(scopes);
        if repeats.is_empty() {
            return Some(Self::Searched);
        }
        if skipped {
            return Some(Self::Skipped);
        }
        let batch = &valid[..warned.min(valid.len())];
        let not_computed = |query: usize| {
            !batch[query] && setup_message(repeats.get(query), empty(query)).is_none()
        };
        Some(match (0..batch.len()).any(not_computed) {
            true => Self::SearchedWithInvalid,
            false => Self::Searched,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
/// The warning of a query whose contexts NCBI's set-up (`SetupQueries_OMF`) makes invalid: one
/// whose read passes the end of its earlier record (`repeat`, line RG-KB item 7d:
/// `query_batch::RepeatQuery::message`), else one without letters (`empty`:
/// `query_batch::NO_DATA_MESSAGE`); `None` for every other query, which its set-up leaves valid.
/// The one producer of that message: the messages of a query (`messages_of`) and BLASTN's
/// Karlin-Altschul failure of a batch (`algorithm::blastn::scoring::karlin_error`) take it here.
#[inline]
pub(crate) fn setup_message(
    repeat: Option<crate::blastinput::query_batch::RepeatQuery>,
    empty: bool,
) -> Option<String> {
    repeat
        .and_then(crate::blastinput::query_batch::RepeatQuery::message)
        .or_else(|| empty.then(|| crate::blastinput::query_batch::NO_DATA_MESSAGE.to_string()))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2791
/// The warning of a query without a valid context (its first searched context has no
/// Karlin-Altschul block): its set-up's (`setup_message`), else that of its Karlin-Altschul
/// parameters (`INVALID_QUERY_MESSAGE`).
pub(crate) fn invalid_query_message(
    repeat: Option<crate::blastinput::query_batch::RepeatQuery>,
    empty: bool,
) -> String {
    setup_message(repeat, empty).unwrap_or_else(|| INVALID_QUERY_MESSAGE.to_string())
}

/// The messages of a query (`query_messages`), whose ids may repeat an earlier record's
/// (`repeat`: `query_batch::QueryScopes::repeat` of it): the O characters read as X where its
/// set-up reads its letters (`read`), IDENTITY's reset, the message of its set-up
/// (`setup_message`: a read past its earlier record's end, whose letters NCBI never reads, so
/// no O warning; a record without letters) or else, without a valid context, that of its
/// Karlin-Altschul parameters (`invalid_query_message`), and a database that a list left empty.
/// A translated query has the Karlin-Altschul message where its batch has no valid context
/// (`valid` false: NCBI did not search the batch), first and beside its set-up's; in a searched
/// batch NCBI posts none for it.
/// A query read within its earlier record's letters (`seq`: those letters) has the messages of
/// any other. Every program's writer of the messages of a query that can repeat another's makes
/// them here. The messages of a read past its earlier record's end are in NCBI's order already
/// (`IdentityReset`), which `sorted_query_messages` keeps.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:615-640
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:85-101
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:197-221
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2783-2790
pub(crate) fn messages_of(
    seq: &[u8],
    read: QueryRead,
    repeat: Option<crate::blastinput::query_batch::RepeatQuery>,
    valid: bool,
    identity: Option<IdentityReset>,
    empty_database: bool,
) -> Vec<String> {
    let past_first = repeat.is_some_and(|repeat| repeat.past_end.is_some());
    let setup = setup_message(repeat, seq.is_empty());
    let mut messages = Vec::new();
    if read == QueryRead::Translated && !valid {
        messages.push(INVALID_QUERY_MESSAGE.to_string());
    }
    if read == QueryRead::Protein && setup.is_none() {
        messages.extend(replaced_o_message(seq));
    }
    // The places of a read's message about the reset's (`IdentityReset`).
    let (before, after) = match identity.filter(|_| past_first) {
        Some(IdentityReset::Searched) => (true, true),
        Some(IdentityReset::SearchedWithInvalid) => (true, false),
        Some(IdentityReset::Skipped) | None => (false, true),
    };
    if before {
        messages.extend(setup.clone());
    }
    if identity.is_some() {
        messages.push(IDENTITY_CBS_RESET_MESSAGE.to_string());
    }
    if after && (setup.is_some() || (read == QueryRead::Protein && !valid)) {
        messages.push(setup.unwrap_or_else(|| INVALID_QUERY_MESSAGE.to_string()));
    }
    if empty_database {
        messages.push(EMPTY_DATABASE_MESSAGE.to_string());
    }
    messages
}

/// The messages of a query in the order of its warning: sorted without repeats (see
/// `query_warning`), `EMPTY_DATABASE_MESSAGE` last. The messages of a query read past its earlier
/// record's end stay as they are: their producers (`messages_of`; BLASTN's writers, which have this
/// message and `EMPTY_DATABASE_MESSAGE` only) give them in NCBI's order, which is no order of the
/// texts and can hold the read's message twice (`IdentityReset`; a translated query of a batch that
/// NCBI did not search: `INVALID_QUERY_MESSAGE`, whose message has no query, then the read's).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1043-1054
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:295-304
pub fn sorted_query_messages(messages: &[String]) -> Vec<&String> {
    let past_first = crate::blastinput::query_batch::PAST_FIRST_MESSAGE;
    if messages.iter().any(|text| text.starts_with(past_first)) {
        return messages.iter().collect();
    }
    let mut sorted: Vec<&String> = messages.iter().collect();
    sorted.sort_by_key(|message| (message.as_str() == EMPTY_DATABASE_MESSAGE, *message));
    sorted.dedup();
    sorted
}

/// NCBI's severity of a query's search message (`EBlastSeverity`): the two that can stand with a
/// query's result. Every message of a LOSAT result is a `Warning` (`search_messages`).
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_message.h:55-60
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MessageSeverity {
    /// NCBI's `eBlastSevWarning`.
    Warning,
    /// NCBI's `eBlastSevError`.
    Error,
}

/// A message that NCBI's search keeps with a query's result (`TQueryMessages`), as the query's
/// warning on standard error writes it. NCBI's order and its repeats are kept: the message of a
/// query read past the end of an earlier record of the same id can stand twice in one query's
/// list, about the message of the IDENTITY matrix.
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:212-249
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SearchMessage {
    /// The severity of the message.
    pub severity: MessageSeverity,
    /// The text in LOSAT's words, without the query's id and the space that follows it there.
    pub text: String,
}

/// The messages of a query (`messages_of`) as its warning writes them: the order of
/// `sorted_query_messages`, in LOSAT's words. Each is a warning: NCBI writes every message of a
/// query's set-up as one, and an error of the core's set-up ends the search where it is its first
/// message. Only an error after a warning stays with a result (a batch whose scores have no Karlin
/// values), and LOSAT refuses that search (`blastn::blast_engine::context_statistics`,
/// `karlin_blocks_error`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1056-1066
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:170-184
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
pub(crate) fn search_messages(messages: &[String]) -> Vec<SearchMessage> {
    sorted_query_messages(messages)
        .into_iter()
        .map(|text| SearchMessage {
            severity: MessageSeverity::Warning,
            text: crate::wording::internal_names_text(text).into_owned(),
        })
        .collect()
}

/// The messages of a call's queries (`messages_of`), kept for the caller's observer
/// (`api::local_blast::FormatObserver::search_messages`): those of the queries that have some, by
/// query, ascending.
#[derive(Debug, Default)]
pub(crate) struct KeptMessages(Vec<(usize, Vec<String>)>);

impl KeptMessages {
    /// Whether no query has messages.
    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Query `query` has the messages `messages`, in place of those it had.
    pub(crate) fn set(&mut self, query: usize, messages: Vec<String>) {
        // The queries come in order; those whose ids repeat an earlier record's come again.
        let place = match self.0.last() {
            Some(&(last, _)) if last >= query => {
                self.0.binary_search_by_key(&query, |&(kept, _)| kept)
            }
            _ => Err(self.0.len()),
        };
        match (place, messages.is_empty()) {
            (Ok(at), false) => self.0[at].1 = messages,
            (Ok(at), true) => drop(self.0.remove(at)),
            (Err(at), false) => self.0.insert(at, (query, messages)),
            (Err(_), true) => {}
        }
    }

    /// The messages of query `query`, none where it has none.
    pub(crate) fn get(&self, query: usize) -> &[String] {
        self.0
            .binary_search_by_key(&query, |&(kept, _)| kept)
            .map_or(&[], |at| &self.0[at].1)
    }

    /// Forgets the queries from `queries` on, which are not reported.
    pub(crate) fn truncate(&mut self, queries: usize) {
        self.0
            .truncate(self.0.partition_point(|&(kept, _)| kept < queries));
    }

    /// Hands the messages of each of the call's `queries` queries to `observer`, an empty list
    /// where it has none, numbered as the call numbers its queries.
    pub(crate) fn hand_over(
        &self,
        queries: usize,
        observer: &mut dyn crate::api::local_blast::FormatObserver,
    ) {
        let mut kept = self.0.iter().peekable();
        for query in 0..queries {
            let messages = kept
                .next_if(|&&(of, _)| of == query)
                .map_or_else(Vec::new, |(_, messages)| search_messages(messages));
            observer.search_messages(query, messages);
        }
    }
}

/// The warning line of query `index` with its warning messages, each followed by a space
/// (`GetWarningStrings`, see `invalid_query_warning`); empty when there is none.
///
/// NCBI keeps a query's messages sorted and without repeats. Every message of one query
/// has the same severity (warning), and those of its set-up and its contexts the same error id
/// (the query's index), so NCBI's `operator<` reduces to the comparison of the message strings;
/// `sorted_query_messages` names the messages without a query, where it does not.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1043-1054
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:295-304
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:620-622
pub fn query_warning<R: InputRecord>(
    program: &str,
    index: usize,
    query: &R,
    messages: &[String],
) -> Vec<u8> {
    if messages.is_empty() {
        return Vec::new();
    }
    let local_id = format!("Query_{}", index + 1);
    let query_id = warning_query_id(
        query.believed_warning_id().unwrap_or(local_id.as_bytes()),
        &query.title_bytes(),
    );
    warning_line(program, &query_id, messages)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1449-1452
/// The warning line of a query whose id is `query_id`, posted by NCBI's main thread
/// (`ncbi_exception::post_line`: its header alone after the stream failed, line RG D3-1
/// `om/mute/` e01-e04, e12, e16).
fn warning_line(program: &str, query_id: &[u8], messages: &[String]) -> Vec<u8> {
    let mut text = query_id.to_vec();
    text.extend_from_slice(b": ");
    for message in sorted_query_messages(messages) {
        text.extend_from_slice(message.as_bytes());
        text.push(b' ');
    }
    crate::ncbi_exception::post_line(
        crate::ncbi_exception::Severity::Warning,
        None,
        Some(program),
        &text,
    )
}

/// psiblast `-phi_pattern`: the messages of query `index` (`query_warning`'s id and messages) as
/// PHI-BLAST's report writes them on its output before the query's report, in place of the
/// warning on standard error: a line feed, the query's id, `: `, each message followed by a
/// space, a line feed; empty without a message.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2047
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:277-292
pub fn phi_result_warning<R: InputRecord>(index: usize, query: &R, messages: &[String]) -> Vec<u8> {
    if messages.is_empty() {
        return Vec::new();
    }
    let local_id = format!("Query_{}", index + 1);
    let mut text = vec![b'\n'];
    text.extend(warning_query_id(
        query.believed_warning_id().unwrap_or(local_id.as_bytes()),
        &query.title_bytes(),
    ));
    text.extend_from_slice(b": ");
    for message in sorted_query_messages(messages) {
        text.extend_from_slice(message.as_bytes());
        text.push(b' ');
    }
    text.push(b'\n');
    text
}

/// `query_warning` for a query whose Seq-id is its own rather than the `Query_N` that NCBI's
/// FASTA reader makes: psiblast's PSSM query (`-in_pssm`), whose warnings start with the PSSM's
/// Seq-id, `seq_id` (`GetSeqIdString()`: a `local str` as written, a `local id` in decimal; the
/// PSSM path keeps it as the record's local id, `algorithm::psiblast::in_pssm`), then the title
/// `title` (the query source's `GetTitle`, which for a PSSM's Bioseq is not the record's title:
/// `blastp::blast_engine::pssm_hooks::pssm_query_warning`). The lines are `query_warning`'s, which
/// the other queries keep.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:533-535
pub fn query_warning_with_seq_id(
    program: &str,
    seq_id: &[u8],
    title: &[u8],
    messages: &[String],
) -> Vec<u8> {
    if messages.is_empty() {
        return Vec::new();
    }
    warning_line(program, &warning_query_id(seq_id, title), messages)
}

/// The query ID that NCBI's warnings of a query show: the local ID (`Query_N`), then a
/// space and the title when the query has one, cut to its first 25 bytes and `.. ` when
/// it is longer than 35 bytes. The bytes are the title's, raw; the cut can fall inside a
/// UTF-8 sequence.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:533-543
pub fn warning_query_id(local_id: &[u8], title: &[u8]) -> Vec<u8> {
    let mut query_id = local_id.to_vec();
    if !title.is_empty() {
        query_id.push(b' ');
        query_id.extend_from_slice(title);
    }
    if query_id.len() > 35 {
        query_id.truncate(25);
        query_id.extend_from_slice(b".. ");
    }
    query_id
}

/// The warning of a protein query with pyrrolysine (O), which NCBI reads as X, or `None`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:920-932
/// `query_warning` puts the query's messages in NCBI's order (its Karlin-Altschul message
/// sorts before this one).
pub fn replaced_o_message(sequence: &[u8]) -> Option<String> {
    // Every protein query is read here and few have an O: this pass over all letters has no
    // early exit, so that the compiler makes it a vector loop (0x4F and 0x6F are the only bytes
    // that give `o`).
    let any = sequence
        .iter()
        .fold(false, |any, residue| any | (residue | 0x20 == b'o'));
    if !any {
        return None;
    }
    let positions: Vec<usize> = sequence
        .iter()
        .enumerate()
        .filter(|(_, residue)| residue.eq_ignore_ascii_case(&b'O'))
        .map(|(position, _)| position)
        .collect();
    let list = residue_positions(&positions)?;
    Some(format!(
        "One or more O characters replaced by X for alignment score calculations at positions {list}"
    ))
}

/// The error of a protein query with residues that are no NCBIstdaa code (`positions`: their
/// 0-based places in the query), or `None` without any. NCBI's `GetSequenceProtein` throws it;
/// `SetupQueries_OMF` catches it as a warning of the query and invalidates the query's context,
/// and when no context is valid the set-up throws the messages of all queries
/// (`TSearchMessages::ToString`: each one with its severity and a space after it), which the
/// application reports as `BLAST engine error: <that text>` (exit status 3).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:905-917
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-651 and 650-651
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1020-1022 (`ToString`) and
/// c++/include/algo/blast/api/blast_types.hpp:180-184 (`GetMessage` with true)
pub fn invalid_residues_error(positions: &[usize]) -> Option<String> {
    let list = residue_positions(positions)?;
    Some(setup_error(&format!(
        "Invalid residues found at positions {list}"
    )))
}

/// The set-up's error of a query whose descriptors hold an empty reference: NCBI's
/// `CBlastQuerySourceBioseqSet::GetTitle` reads the variant of each, and the null-pointer exception
/// (`ncbi_exception::NULL_POINTER`) is the query's warning, as `invalid_residues_error`'s.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/bioseq_extract_data_priv.cpp:344-372
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:532-543
pub fn null_descriptor_error() -> String {
    setup_error(crate::ncbi_exception::NULL_POINTER)
}

/// The set-up's error of a query whose Seq-inst has no `length`: NCBI's
/// `CBlastQuerySourceBioseqSet::GetBlastSequence` throws `"Cannot get sequence length"`, which
/// `SetupQueries_OMF` catches as a warning of the query and invalidates its contexts, as
/// `invalid_residues_error`'s.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/bioseq_extract_data_priv.cpp:317-321
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:609-652
pub fn missing_length_error() -> String {
    setup_error("Cannot get sequence length")
}

/// The set-up's error of a query whose Seq-inst has a `length` and no Seq-data:
/// `CBlastQuerySourceBioseqSet::GetBlastSequence` throws `"Cannot get sequence data"` after its
/// check of the length, a warning of the query as `missing_length_error`'s (NCBI BLAST+ 2.17.0,
/// psiblast with scores or frequency ratios only and tblastn, line WQA D48 probe I-D48w6a rows
/// r.nodata, w.nodata and t.nodata).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/bioseq_extract_data_priv.cpp:322-325
pub fn missing_data_error() -> String {
    setup_error("Cannot get sequence data")
}

/// The set-up's error of a protein query whose letters are in a nucleotide coding (iupacna,
/// ncbi2na, ncbi4na) with a letter and a `length` above 0: `CBlastSeqVectorFromCSeq_data` holds
/// them as NCBI4na or NCBI2na (expanded), and `GetSequenceProtein` asks for NCBIstdaa, which
/// `CSeqConvert` has no conversion to (`writedb::convert::unknown_conversion`); `SetupQueries_OMF`
/// catches it as a warning of the query, as `invalid_residues_error`'s (NCBI BLAST+ 2.17.0,
/// psiblast with scores or frequency ratios only and tblastn, mol `aa` or `other`, line WQA D48
/// probes B-D48b2 rows w5.na.asn and w5.tbn.na and I-D48w6a rows r.na, w.n2na, w.n4na and
/// w.molother_na). Empty letters or a `length` of 0 convert nothing and throw nothing.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/bioseq_extract_data_priv.cpp:78-104, 131-152
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:884
/// NCBI reference (598d8ae6): c++/src/util/sequtil/sequtil_convert_imp.hpp:61-63
pub fn unknown_conversion_error() -> String {
    let exception = crate::writedb::convert::unknown_conversion();
    setup_error(&crate::wording::quoted_ncbi_message(exception.get_msg()))
}

/// The set-up's error of a query whose Seq-data is in a coding that NCBI's query source does not
/// convert at all (ncbi8na, ncbipna, ncbi8aa, ncbipaa or gap; `choice`, NCBI's number of the
/// Seq-data CHOICE, `CSeq_data::Which()`: 5, 6, 7, 9 or 11): `CBlastSeqVectorFromCSeq_data`
/// throws `Encoding not handled in <its constructor> <choice>` after the checks of the length and
/// the Seq-data, whatever the letters and the length, a warning of the query as
/// `missing_data_error`'s (NCBI BLAST+ 2.17.0, psiblast with scores or frequency ratios only and
/// tblastn, line WQA D48 probe I-D48w6a2 rows w.8na, w.pna, w.8aa, w.paa, w.gap, r.8aa and
/// t.8aa). The constructor's name is NCBI's C++ Toolkit's: LOSAT's words name the query's
/// Seq-data (`crate::wording`, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/bioseq_extract_data_priv.cpp:78-84, 123-126, 316-328
pub fn unhandled_encoding_error(choice: u8) -> String {
    let ncbi = format!(
        "Encoding not handled in ncbi::blast::CBlastSeqVectorFromCSeq_data::CBlastSeqVectorFromCSeq_data(const ncbi::objects::CSeq_data&, ncbi::TSeqPos) {choice}"
    );
    setup_error(&crate::wording::internal_names_text(&ncbi))
}

/// The error of a query Bioseq whose Seq-inst `repr` is not `raw` (`repr`: the name of its value,
/// `report::serial::pssm::SEQ_INST_REPR`), the first check of NCBI's query source
/// (`CBlastQuerySourceBioseqSet::x_BioseqSanityCheck`, before the molecule's), which throws it
/// outside `SetupQueries_OMF`'s catch: the application reports it as `BLAST engine error: <that
/// text>` (exit status 3; NCBI BLAST+ 2.17.0, psiblast with scores or frequency ratios only and
/// tblastn, repr `virtual` with mol `aa` or `dna`, `seg` and `other` with mol `aa`, line WQA D48
/// probes B-D48b2 rows w5.virtual, m1.virtual and c.W and I-D48w6a rows r.virtual, w.seg and
/// w.rother).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/bioseq_extract_data_priv.cpp:419-433
pub fn repr_not_supported_error(repr: &str) -> String {
    format!(
        "{repr} is not supported for BLAST query sequence data - Use object manager interface or provide raw representation"
    )
}

/// The text of the set-up's error of one query whose one message is the warning `message`
/// (`push_search_message`).
pub(crate) fn setup_error(message: &str) -> String {
    let mut text = Vec::with_capacity(message.len() + 10);
    push_search_message(
        &mut text,
        crate::ncbi_exception::Severity::Warning,
        message.as_bytes(),
    );
    String::from_utf8(text).expect("a text between two ASCII parts is UTF-8")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1012-1025
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:180-186
/// Appends to `text` one message of NCBI's `TSearchMessages::ToString`, the text of the set-up
/// error of a query batch: the message's severity (`CSearchMessage::GetMessage` puts it first), its
/// text `message`, and a space after it. The one producer of that item (`setup_error`,
/// `each_query_error`, the set-up errors of BLASTN's Karlin-Altschul blocks and of a matrix the
/// score block cannot load).
pub(crate) fn push_search_message(
    text: &mut Vec<u8>,
    severity: crate::ncbi_exception::Severity,
    message: &[u8],
) {
    text.extend_from_slice(match severity {
        crate::ncbi_exception::Severity::Warning => b"Warning: ",
        crate::ncbi_exception::Severity::Error => b"Error: ",
    });
    text.extend_from_slice(message);
    text.push(b' ');
}

/// NCBI's engine error (exit 3) of a query batch whose set-up stops with the warning `message`
/// posted for each of its `queries` searched queries (`push_search_message`; `BLAST engine error:`,
/// `blastinput::app::engine_error`): the masks of the batch that its every query's set-up makes
/// again and fails the same way (the repeat search's error, `blastn::repeat_filter::batch_error`;
/// WindowMasker's, `blastn::window_masker::batch_error`; a read past a repeated record's earlier
/// record by DUST or WindowMasker, `blastinput::query_batch::QueryMasks`), or a batch whose queries
/// all have no letters (`Sequence contains no data`).
pub(crate) fn each_query_error(message: &[u8], queries: usize) -> crate::cli::NativeError {
    let mut messages = Vec::with_capacity(queries * (message.len() + 10));
    for _ in 0..queries {
        push_search_message(
            &mut messages,
            crate::ncbi_exception::Severity::Warning,
            message,
        );
    }
    crate::blastinput::app::engine_native_error(&messages)
}

/// The list of residue positions of NCBI's `GetSequenceProtein` messages: the first, then up to
/// 19 more after `, `, then `,... (only first 20 shown)` when there are more than 20
/// (`kMaxResiduesToWarnAbout`, blast_setup_cxx.cpp:905-917 above and 920-932, cited at
/// `replaced_o_message`).
fn residue_positions(positions: &[usize]) -> Option<String> {
    let first = *positions.first()?;
    let mut list = first.to_string();
    for position in positions.iter().take(20).skip(1) {
        list.push_str(&format!(", {position}"));
    }
    if positions.len() > 20 {
        list.push_str(",... (only first 20 shown)");
    }
    Some(list)
}

/// The warning for a hit list size below 5.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2975-2977
/// The warning of a hit list size below 5. `prefix` is the application's prefix of its posts
/// (`SetDiagPostPrefix`: the search programs' `[blastn] `; blast_formatter sets none).
pub fn few_matches_warning(prefix: Option<&str>) -> Vec<u8> {
    formatting_warning(prefix, "Examining 5 or more matches is recommended")
}

/// The formatting handler's post of a message at the level `Warning` (`blastinput::report_counts`)
/// in an application whose posts have the prefix `prefix` (none: no `[...] `): the post's line
/// (`ncbi_exception::post_line_in`) with its message, which these warnings always keep.
pub fn formatting_warning(prefix: Option<&str>, message: &str) -> Vec<u8> {
    crate::ncbi_exception::post_line_in(
        crate::ncbi_exception::Severity::Warning,
        None,
        prefix,
        message.as_bytes(),
        false,
    )
}

#[cfg(test)]
#[path = "query_warnings_tests.rs"]
mod tests;
