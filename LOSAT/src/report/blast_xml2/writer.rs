//! The type writers of the `CBlastOutput2` model (objects/blastxml2/blastxml2.asn) over an
//! `Encoder`, one report per query, and `Xml2Writer`, which frames the reports (`framing`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:678-686
//! A report is the `BlastOutput2` object of one query: the program, version and reference, the
//! target (the `-db` name or the `Subject_N` list), the parameters and the results (one
//! `Search`; a `-subject` search's is the one element of `bl2seq`).

use anyhow::Result;

use crate::ncbi_exception::program_prefix;
use crate::report::blast_xml::hsp::{round6, MaskLetter};
use crate::report::blast_xml::records::{
    HitTaxonomy, QueryIdRead, XmlHit, XmlHsp, XmlQuery, XmlRun, XmlStats,
};
use crate::report::blast_xml::writer::{
    count_hsp, int_member, real_member, replaced_posts, report_part, string_member,
    subject_pos_member, BufferSizes, DocumentPost, DocumentPosts, HitSink, HitWrite, HspSink,
    HspWrite, Scratch, StructuredXml,
};
use crate::report::serial::encoder::{Encoder, SerialError};
use crate::report::serial::json::JsonEncoder;
use crate::report::serial::out_buffer::BufferPiece;
use crate::report::serial::xml::{XmlEncoder, XmlPost};

use super::framing::{
    HeldReport, MadeReport, NoSideFiles, RunSideFiles, SideFiles, Xml2Document, Xml2Kind,
};
use super::records::{Xml2Run, Xml2Target};

/// The encoders of the XML2 and JSON documents, whose output's length marks where a report's
/// `Search` starts and ends (`write_report`, `join_search`), and which hand a report written in
/// parts on between its `Hit`s (`ReportParts`).
trait Xml2Encoder: Encoder {
    fn written(&self) -> usize;

    /// Keeps the document so far as the head of the stream's object stack, before the first
    /// `Hit` of a report written in parts (`JsonEncoder::keep_stack_head`); the XML stream's
    /// throw reads no stack.
    fn keep_stack_head(&mut self) {}

    /// The bytes of the report that the encoder holds, from the report's start or the last
    /// `drain_front` (`Encoder::held`, `JsonEncoder::document_held`).
    fn report_held(&self) -> &[u8];

    /// Drops the first `count` bytes held, handed on, of the first `fed` held that the model of
    /// NCBI's buffer was fed, with `fed_lines` ends of line in the report up to there
    /// (`XmlEncoder::drain_front`, `JsonEncoder::drain_front`).
    fn drain_front(&mut self, count: usize, fed: usize, fed_lines: u64);

    /// The control characters that the stream replaced since the last call (`XmlPost`,
    /// `XmlEncoder::take_posts`); the JSON stream replaces none.
    fn take_replaced_posts(&mut self) -> Vec<XmlPost> {
        Vec::new()
    }
}

impl Xml2Encoder for XmlEncoder<'_> {
    fn written(&self) -> usize {
        XmlEncoder::written(self)
    }

    fn report_held(&self) -> &[u8] {
        self.held()
    }

    fn drain_front(&mut self, count: usize, fed: usize, fed_lines: u64) {
        XmlEncoder::drain_front(self, count, fed, fed_lines);
    }

    fn take_replaced_posts(&mut self) -> Vec<XmlPost> {
        self.take_posts()
    }
}

impl Xml2Encoder for JsonEncoder<'_> {
    fn written(&self) -> usize {
        JsonEncoder::written(self)
    }

    fn report_held(&self) -> &[u8] {
        self.document_held()
    }

    fn keep_stack_head(&mut self) {
        JsonEncoder::keep_stack_head(self);
    }

    fn drain_front(&mut self, count: usize, fed: usize, fed_lines: u64) {
        JsonEncoder::drain_front(self, count, fed, fed_lines);
    }
}

/// The calls of the framing (`Xml2Document`) that a report written in parts makes
/// (`ReportParts`).
trait PartFrame {
    fn begin_report(&mut self, out: &[u8]) -> Result<()>;
    fn report_part(
        &mut self,
        bytes: &[u8],
        pieces: Vec<BufferPiece>,
        after: &[u8],
        posts: Vec<DocumentPost>,
        last: bool,
        out: &mut Vec<u8>,
    ) -> Result<()>;
    fn end_report(
        &mut self,
        out: &[u8],
        ends_run: Option<Box<crate::ncbi_exception::NcbiException>>,
    ) -> Result<()>;
    fn take_posts(&mut self) -> DocumentPosts;
    fn report_failed(&mut self, exception: crate::ncbi_exception::NcbiException) -> Result<()>;
}

impl<F: SideFiles> PartFrame for Xml2Document<F> {
    fn begin_report(&mut self, out: &[u8]) -> Result<()> {
        Xml2Document::begin_report_in_parts(self, out)
    }

    fn report_part(
        &mut self,
        bytes: &[u8],
        pieces: Vec<BufferPiece>,
        after: &[u8],
        posts: Vec<DocumentPost>,
        last: bool,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        Xml2Document::report_part(self, bytes, pieces, after, posts, last, out)
    }

    fn end_report(
        &mut self,
        out: &[u8],
        ends_run: Option<Box<crate::ncbi_exception::NcbiException>>,
    ) -> Result<()> {
        Xml2Document::end_report(self, out, ends_run)
    }

    fn take_posts(&mut self) -> DocumentPosts {
        Xml2Document::take_posts(self)
    }

    fn report_failed(&mut self, exception: crate::ncbi_exception::NcbiException) -> Result<()> {
        Xml2Document::report_failed(self, exception)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:716-724
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// A report that is not held, written in parts while its `Hit`s are serialized
/// (`Xml2Hits::drain`, `end`): of outfmt 16 or 15 to the query's output `out`, of 14 or 13 to its
/// side file (`Xml2Document::begin_report_in_parts`). NCBI serializes the report into its object
/// stream, whose buffer writes its pieces to the output stream (or the side file) as it fills
/// (`out_buffer::PieceModel`, the model of that buffer, fed the report's bytes as they are
/// made). A part is the bytes of the buffer's writes so far, handed to the framing
/// (`PartFrame::report_part`) with the bytes the buffer kept after them (`BufferPiece::leave` of
/// its last write: NCBI's `Close` writes them again where a write of the part fails) and the posts
/// of the control characters replaced in them (at what the buffer had written there,
/// `out_buffer::xml_written_at`), and then on (`HitWrite::drain`'s `part`); the encoder drops it
/// (`Xml2Encoder::drain_front`). The rest is the last part (`end`): the bytes, writes and posts of
/// the report handed whole (`Xml2Document::write`), in the same places.
pub(crate) struct ReportParts<'p> {
    frame: &'p mut dyn PartFrame,
    out: &'p mut Vec<u8>,
    program: &'p str,
    kind: Xml2Kind,
    /// NCBI's buffer of the report (`PieceModel::xml_document` for 16 and 14, `json` for 15 and
    /// 13), less the writes handed on.
    model: crate::report::serial::out_buffer::PieceModel,
    /// The bytes of the report fed to `model`.
    fed: usize,
    /// The bytes of the report handed on.
    handed: usize,
    /// The control characters replaced in the bytes fed, not handed on yet, each with what the
    /// buffer had written at it (ascending).
    replaced: Vec<(u64, XmlPost)>,
    /// The control characters replaced at the end of the bytes fed, which the next bytes place.
    waiting: Vec<XmlPost>,
    /// The report's start is written (`PartFrame::begin_report`).
    begun: bool,
}

impl<'p> ReportParts<'p> {
    fn new(
        frame: &'p mut dyn PartFrame,
        out: &'p mut Vec<u8>,
        program: &'p str,
        kind: Xml2Kind,
    ) -> Self {
        use crate::report::serial::out_buffer::PieceModel;
        Self {
            frame,
            out,
            program,
            kind,
            model: if kind.is_xml() {
                PieceModel::xml_document()
            } else {
                PieceModel::json()
            },
            fed: 0,
            handed: 0,
            replaced: Vec::new(),
            waiting: Vec::new(),
            begun: false,
        }
    }

    /// Feeds `model` the report's bytes from `fed` to `to`, of `held` (the bytes from `handed`
    /// on), with the control characters `replaced` in them (`XmlPost::at`: offsets of the
    /// report).
    fn feed(&mut self, held: &[u8], to: usize, replaced: Vec<XmlPost>) {
        let bytes = &held[self.fed - self.handed..to - self.handed];
        if self.kind.is_xml() {
            // A part after the first starts at markup: the part before ended after a `Hit`'s end
            // tag (`HitWrite::drain`), so each text's opening tag is in its part
            // (`out_buffer::xml_calls` carries no tag from one part to the next).
            debug_assert!(
                self.fed == 0 || bytes.first().is_none_or(|b| matches!(b, b'\n' | b'<')),
                "a part of a report starts after an end tag"
            );
            let mut posts = std::mem::take(&mut self.waiting);
            posts.extend(replaced);
            let at: Vec<usize> = posts
                .iter()
                .map(|post| {
                    debug_assert!(post.at >= self.fed, "a post in the bytes fed");
                    post.at - self.fed
                })
                .collect();
            let mut written = Vec::with_capacity(at.len());
            self.model
                .feed_xml(bytes, &at, &mut written, is_string_element);
            let mut posts = posts.into_iter();
            self.replaced
                .extend(written.into_iter().zip(posts.by_ref()));
            // A post at the end of the bytes: the next bytes' first call places it.
            self.waiting.extend(posts);
        } else {
            debug_assert!(replaced.is_empty(), "the JSON stream replaces no byte");
            self.model.feed_json(bytes);
        }
        self.fed = to;
    }

    /// The posts of the control characters replaced up to the buffer's `written` bytes, at
    /// offsets of the part that starts at `handed`.
    fn posts_to(&mut self, written: u64) -> Vec<DocumentPost> {
        let ready = self.replaced.partition_point(|(at, _)| *at <= written);
        let handed = self.handed as u64;
        let (written, posts): (Vec<u64>, Vec<XmlPost>) = self.replaced.drain(..ready).unzip();
        let mut written = written.into_iter();
        replaced_posts(posts, self.program, |_| {
            written.next().map_or(0, |at| (at - handed) as usize)
        })
    }

    /// Hands the next part of the report on, of `held` (all fed): the bytes of the buffer's writes
    /// not handed yet, if any, to the framing (with the bytes the buffer kept after them, which
    /// the buffer held when it wrote, so `held` has them) and then to `part`; returns their length,
    /// which the encoder drops (`Xml2Encoder::drain_front`, with the bytes fed and their ends of
    /// line, `PieceModel::lines`).
    fn hand(
        &mut self,
        held: &[u8],
        part: &mut dyn FnMut(&[u8], DocumentPosts) -> Result<()>,
    ) -> Result<Option<usize>> {
        debug_assert_eq!(self.fed, self.handed + held.len(), "the bytes held are fed");
        let pieces = self.model.pieces();
        let Some(leave) = pieces.last().map(|last| last.leave) else {
            return Ok(None);
        };
        let all = pieces.len();
        let count: usize = pieces.iter().map(|piece| piece.size).sum();
        let kept = count..(count + leave).min(held.len());
        debug_assert_eq!(kept.len(), leave, "the buffer held what it kept");
        let posts = self.posts_to((self.handed + count) as u64);
        if !std::mem::replace(&mut self.begun, true) {
            self.frame.begin_report(self.out)?;
        }
        let pieces = self.model.take_pieces(all);
        self.frame
            .report_part(&held[..count], pieces, &held[kept], posts, false, self.out)?;
        part(self.out, self.frame.take_posts())?;
        self.out.clear();
        self.handed += count;
        Ok(Some(count))
    }

    /// The end of the report, whose writer returned `result` with `held` (the bytes from
    /// `handed` on), the control characters `replaced` since the last part and the stream's throw
    /// `thrown`: the last part (`PartFrame::report_part`, `end_report`), as
    /// `xml_report_made`/`json_report_made` and `Xml2Document::report` hand a report made whole;
    /// a `CaughtException` fails the report (`PartFrame::report_failed`), any other error but the
    /// throw's is handed on (`hands_on_error`).
    fn end(
        mut self,
        held: &[u8],
        result: Result<()>,
        replaced: Vec<XmlPost>,
        thrown: Option<StreamThrow>,
    ) -> Result<()> {
        if hands_on_error(&result, thrown.as_ref()) {
            let error = result.expect_err("an error that the report hands on");
            return match error.downcast::<crate::report::blast_xml::CaughtException>() {
                Ok(caught) => {
                    debug_assert!(!self.begun, "a report fails before any of it is written");
                    self.frame.report_failed(caught.0)
                }
                Err(error) => Err(error),
            };
        }
        let end = thrown
            .as_ref()
            .map_or(self.handed + held.len(), StreamThrow::at);
        self.feed(held, end, replaced);
        // The posts that no call of the bytes placed: at what the buffer wrote before its end
        // (`xml_written_at`).
        let written = self.model.written();
        let waiting = std::mem::take(&mut self.waiting);
        self.replaced
            .extend(waiting.into_iter().map(|post| (written, post)));
        let mut made = MadeReport {
            posts: self.posts_to(u64::MAX),
            ends_run: None,
        };
        self.model.end();
        let at = end - self.handed;
        if let Some(thrown) = thrown {
            stream_threw(&mut made, self.kind, self.program, thrown, at);
        }
        if !self.begun {
            self.frame.begin_report(self.out)?;
        }
        let pieces = self.model.into_pieces();
        self.frame
            .report_part(&held[..at], pieces, &[], made.posts, true, self.out)?;
        self.frame.end_report(self.out, made.ends_run)
    }
}

/// `Parameters` (`s_SetBlastXMLParameters`, blastxml2_format.cpp:514-555), members in the order
/// of blastxml2.asn: the matrix, `expect`, the nucleotide scores, the gap costs of a gapped
/// search, the filter, PHI-BLAST's pattern, the composition-based statistics and the genetic
/// codes.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:531-535
fn write_parameters<E: Encoder>(enc: &mut E, run: &XmlRun<'_>, params: &Xml2Run) {
    enc.member("params", 4);
    enc.begin_sequence("Parameters");
    if let Some(matrix) = run.matrix {
        string_member(enc, "matrix", 0, matrix.as_bytes());
    }
    real_member(enc, "expect", 1, run.expect);
    if let Some((reward, penalty)) = run.reward_penalty {
        if reward != 0 {
            int_member(enc, "sc-match", 3, reward);
        }
        if penalty != 0 {
            int_member(enc, "sc-mismatch", 4, penalty);
        }
    }
    if params.gapped {
        int_member(enc, "gap-open", 5, run.gap_open);
        int_member(enc, "gap-extend", 6, run.gap_extend);
    }
    if !run.filter.is_empty() {
        string_member(enc, "filter", 7, run.filter);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:535-536
    // (`pattern` follows `filter` in blastxml2.asn's order.)
    if let Some(pattern) = run.pattern.filter(|p| !p.is_empty()) {
        string_member(enc, "pattern", 8, pattern);
    }
    if params.cbs != 0 {
        int_member(enc, "cbs", 10, params.cbs);
    }
    if let Some(code) = params.query_gencode {
        int_member(enc, "query-gencode", 11, code);
    }
    if let Some(code) = params.db_gencode {
        int_member(enc, "db-gencode", 12, code);
    }
    enc.end_sequence();
    enc.end_member();
}

/// `Statistics` (`s_SetBlastXMLStatistics`, blastxml2_format.cpp:558-577): the database's
/// sequence and letter counts only for `-db`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:565-568
fn write_statistics<E: Encoder>(enc: &mut E, run: &XmlRun<'_>, params: &Xml2Run, stats: &XmlStats) {
    enc.member("stat", 5);
    enc.begin_sequence("Statistics");
    if params.target == Xml2Target::Database {
        enc.member("db-num", 0);
        enc.big_int(run.db_num);
        enc.end_member();
        enc.member("db-len", 1);
        enc.big_int(run.db_len);
        enc.end_member();
    }
    int_member(enc, "hsp-len", 2, stats.hsp_len);
    // `eff-space` is a BigInt here (a REAL in outfmt 5).
    enc.member("eff-space", 3);
    enc.big_int(stats.eff_space);
    enc.end_member();
    real_member(enc, "kappa", 4, stats.kappa);
    real_member(enc, "lambda", 5, stats.lambda);
    real_member(enc, "entropy", 6, stats.entropy);
    enc.end_sequence();
    enc.end_member();
}

/// `NCBI_BlastOutput2::kNoHitsFound` joined to the message of a query whose result has no
/// alignment set (`ResultSet::has_alignment_set`, blastxml2_format.cpp:614-622).
const NO_SET_SUFFIX: &[u8] = b" \nNo hits found";

/// One `Search`: the query, the hits of `hits`, the statistics and the message
/// (`s_SetBlastXMLSearch`, blastxml2_format.cpp:579-633). `masks` are the report's masks, which
/// the `Search` lists and its HSPs apply (`Xml2Writer::query`, `join_search`).
fn write_search<E, F>(
    enc: &mut E,
    run: &XmlRun<'_>,
    params: &Xml2Run,
    query: &XmlQuery<'_>,
    masks: &[crate::report::blast_xml::QueryMask],
    scratch: &mut Scratch,
    start: usize,
    parts: Option<&mut ReportParts<'_>>,
    hits: F,
) -> Result<()>
where
    E: Xml2Encoder,
    F: FnOnce(&mut HitSink<'_>) -> Result<()>,
{
    enc.begin_sequence("Search");
    string_member(enc, "query-id", 0, query.id);
    // NCBI sets the query title only when it is not empty.
    if !query.title.is_empty() {
        string_member(enc, "query-title", 1, query.title);
    }
    int_member(enc, "query-len", 2, query.len);
    // The masks, but not those of a minus frame.
    if !masks.is_empty() {
        enc.member("query-masking", 3);
        enc.begin_list(false);
        for mask in masks.iter().filter(|mask| mask.frame >= 0) {
            enc.element();
            enc.begin_sequence("Range");
            int_member(enc, "from", 0, mask.from);
            int_member(enc, "to", 1, mask.to);
            enc.end_sequence();
        }
        enc.end_list();
        enc.end_member();
    }
    // A query whose result has no alignment set has no `hits` member.
    if query.result.has_alignment_set() {
        enc.member("hits", 4);
        enc.begin_list(false);
        {
            let mut writer = Xml2Hits {
                enc: &mut *enc,
                run,
                params,
                query_unloaded: params.query_dropped && !query.found,
                masks,
                scratch: &mut *scratch,
                hits: 0,
                start,
                parts,
            };
            hits(&mut HitSink::new(&mut writer))?;
        }
        enc.end_list();
        enc.end_member();
    }
    write_statistics(enc, run, params, &query.stats);
    if query.result.has_alignment_set() {
        if let Some(message) = query.message {
            string_member(enc, "message", 6, message);
        }
    } else {
        let mut message = query.message.unwrap_or_default().to_vec();
        message.extend_from_slice(NO_SET_SUFFIX);
        string_member(enc, "message", 6, &message);
    }
    enc.end_sequence();
    Ok(())
}

/// The `BlastOutput2` of one query, its `Search` (`write_search` with `masks`) at `search` of the
/// output: from the call of its list element (a `-subject` search's `bl2seq`, an iterative
/// database search's `Iteration`, numbered `iter_num`) to its end.
fn write_report<E, F>(
    enc: &mut E,
    run: &XmlRun<'_>,
    params: &Xml2Run,
    query: &XmlQuery<'_>,
    masks: &[crate::report::blast_xml::QueryMask],
    iter_num: i32,
    scratch: &mut Scratch,
    start: usize,
    search: &mut std::ops::Range<usize>,
    parts: Option<&mut ReportParts<'_>>,
    hits: F,
) -> Result<()>
where
    E: Xml2Encoder,
    F: FnOnce(&mut HitSink<'_>) -> Result<()>,
{
    enc.begin_document("BlastOutput2");
    enc.begin_sequence("BlastOutput2");
    enc.member("report", 0);
    enc.begin_sequence("Report");
    string_member(enc, "program", 0, run.program.as_bytes());
    string_member(enc, "version", 1, run.version.as_bytes());
    string_member(enc, "reference", 2, run.reference.as_bytes());
    enc.member("search-target", 3);
    match params.target {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:157-169
        // `i->name` is each name of the `-db` list as the reports open it alone
        // (`seqdb::alias::report_names`): quotes kept, one space between names.
        Xml2Target::Database => {
            enc.variant("Target", "db", 0);
            // The names' bytes reach the stream as they are; the stream writes or throws on them.
            let names = crate::seqdb::alias::report_names(run.db_name).join(&b' ');
            enc.visible_str(&names);
            enc.end_variant();
        }
        Xml2Target::Subjects(count) => match &params.subject_names {
            Some(names) => {
                enc.variant_string_list("Target", "subjects", 1, names.iter().cloned());
            }
            None => {
                enc.variant_string_list(
                    "Target",
                    "subjects",
                    1,
                    (1..=count).map(|n| format!("Subject_{n}")),
                );
            }
        },
    }
    enc.end_member();
    write_parameters(enc, run, params);
    enc.member("results", 5);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:661-698
    // A `-subject` search's results are `bl2seq`, an iterative database search's its rounds
    // (`iterations`, numbered from 1: the results that join the held report follow as the
    // `Iteration`s after it, `join_search`), any other database search's one `search`.
    match params.target {
        Xml2Target::Database if params.iterative() => {
            enc.variant("Results", "iterations", 0);
            enc.begin_list(false);
            search.start = enc.written();
            enc.element();
            enc.begin_sequence("Iteration");
            int_member(enc, "iter-num", 0, iter_num);
            enc.member("search", 1);
            write_search(enc, run, params, query, masks, scratch, start, parts, hits)?;
            enc.end_member();
            enc.end_sequence();
            search.end = enc.written();
            enc.end_list();
            enc.end_variant();
        }
        Xml2Target::Database => {
            enc.variant("Results", "search", 1);
            search.start = enc.written();
            write_search(enc, run, params, query, masks, scratch, start, parts, hits)?;
            search.end = enc.written();
            enc.end_variant();
        }
        Xml2Target::Subjects(_) => {
            enc.variant("Results", "bl2seq", 2);
            enc.begin_list(false);
            search.start = enc.written();
            enc.element();
            write_search(enc, run, params, query, masks, scratch, start, parts, hits)?;
            search.end = enc.written();
            enc.end_list();
            enc.end_variant();
        }
    }
    enc.end_member();
    enc.end_sequence();
    enc.end_member();
    enc.end_sequence();
    enc.end_document();
    match enc.error() {
        Some(error) => Err(error.into()),
        None => Ok(()),
    }
}

/// The hit level of an XML2 `Search` (`s_SeqAlignToXMLHit`, blastxml2_format.cpp:347-432).
struct Xml2Hits<'a, 'p, E> {
    enc: &'a mut E,
    run: &'a XmlRun<'a>,
    params: &'a Xml2Run,
    /// The scope gets no Bioseq for the query that it dropped (`Xml2Run::query_dropped`, not
    /// `XmlQuery::found`): every `Hsp` is the `catch`'s, as for a subject that it does not get.
    query_unloaded: bool,
    masks: &'a [crate::report::blast_xml::QueryMask],
    scratch: &'a mut Scratch,
    hits: i32,
    /// Where the report that this call writes starts in the output (`Xml2Document::report`):
    /// the query's own or, for a `-subject` run, the one held before it (no database, so no
    /// posts at its `Hit`s).
    start: usize,
    /// The report is written in parts between its `Hit`s (`drain`): not held
    /// (`Xml2Writer::query`).
    parts: Option<&'a mut ReportParts<'p>>,
}

impl<E: Xml2Encoder> HitWrite for Xml2Hits<'_, '_, E> {
    /// The start of the report written now: NCBI makes the whole report's data, loading the
    /// subject of each `Hit`, before it writes any of it (`Xml2Document::report`).
    fn position(&self) -> usize {
        self.start
    }

    fn hit(
        &mut self,
        hit: &XmlHit<'_>,
        hsps: &mut dyn FnMut(&mut HspSink<'_>) -> Result<()>,
    ) -> Result<()> {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:412-417 (cited
        // at `report::db_subject::ParsedSubject::lookup_throws`)
        // The `catch` of the `Hit` whose subject's lookup throws loads the subject again outside
        // any `catch` of the hit: the exception leaves the query's report (`CaughtException`),
        // before anything of the `Hit` is made.
        if let Some(exception) = hit.lookup_throws {
            return Err(crate::report::blast_xml::CaughtException(exception.clone()).into());
        }
        // The JSON stream's throw in a later part reads its object stack from the report's head
        // (`Xml2Encoder::keep_stack_head`).
        if self.hits == 0 && self.parts.is_some() {
            self.enc.keep_stack_head();
        }
        self.hits += 1;
        let database = self.params.target == Xml2Target::Database;
        let enc = &mut *self.enc;
        enc.element();
        enc.begin_sequence("Hit");
        int_member(enc, "num", 0, self.hits);
        // One `HitDescr` per Blast-def-line: LOSAT's databases have one per sequence, a
        // `-subject` record one.
        enc.member("description", 1);
        enc.begin_list(false);
        // The `HitDescr` of each definition line of a sequence with parsed Seq-ids
        // (`report::db_subject::ParsedSubject::hit_descriptions`).
        for description in hit.descriptions {
            enc.element();
            enc.begin_sequence("HitDescr");
            string_member(enc, "id", 0, &description.id);
            if !description.accession.is_empty() {
                string_member(enc, "accession", 1, &description.accession);
            }
            if let Some(title) = &description.title {
                string_member(enc, "title", 2, title);
            }
            if description.taxid != 0 {
                int_member(enc, "taxid", 3, description.taxid);
                if let HitTaxonomy::Named(sciname) = &description.taxonomy {
                    string_member(enc, "sciname", 4, sciname);
                }
            }
            enc.end_sequence();
        }
        if hit.descriptions.is_empty() {
            enc.element();
            enc.begin_sequence("HitDescr");
            string_member(enc, "id", 0, hit.id);
            // A taxid the taxonomy database does not know (`GetTaxInfo` throws) leaves the id alone
            // (blastxml2_format.cpp:422-428).
            if !matches!(hit.taxonomy, HitTaxonomy::NotFound(_)) {
                // `-subject` ids are local: no accession (blastxml2_format.cpp:398-402).
                if database {
                    string_member(enc, "accession", 1, hit.accession);
                }
                string_member(enc, "title", 2, hit.title);
                if database && hit.taxid != 0 {
                    int_member(enc, "taxid", 3, hit.taxid);
                    if let HitTaxonomy::Named(sciname) = hit.taxonomy {
                        string_member(enc, "sciname", 4, sciname);
                    }
                }
            }
            enc.end_sequence();
        }
        enc.end_list();
        enc.end_member();
        subject_pos_member(enc, "len", 2, hit.len);
        enc.member("hsps", 3);
        enc.begin_list(false);
        {
            let mut writer = Xml2Hsps {
                enc: &mut *enc,
                run: self.run,
                masks: self.masks,
                scratch: &mut *self.scratch,
                hsps: 0,
                unloaded: hit.unloaded || self.query_unloaded,
            };
            hsps(&mut HspSink::new(&mut writer))?;
        }
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        Ok(())
    }

    /// A report written in parts (`ReportParts`) hands on what NCBI's buffer has written of it
    /// after a `Hit`: the report's bytes are made in the order the stream writes them, and the
    /// buffer writes them as it fills. Nothing for a report written whole, or once the stream
    /// threw (the rest is the last part, `ReportParts::end`).
    fn drain(&mut self, part: &mut dyn FnMut(&[u8], DocumentPosts) -> Result<()>) -> Result<()> {
        let Some(parts) = self.parts.as_deref_mut() else {
            return Ok(());
        };
        if self.enc.error().is_some() {
            return Ok(());
        }
        // The model is fed and a part handed on once the report holds `REPORT_PART` bytes since
        // the last part (`report_part`), not at each `Hit`; `end` hands on the rest.
        if self.enc.report_held().len() < report_part() {
            return Ok(());
        }
        let replaced = self.enc.take_replaced_posts();
        let held = self.enc.report_held();
        let fed = held.len();
        parts.feed(held, parts.handed + fed, replaced);
        if let Some(count) = parts.hand(held, part)? {
            self.enc.drain_front(count, fed, parts.model.lines());
        }
        Ok(())
    }
}

/// The HSP level of an XML2 `Search` (`s_SeqAlignSetToXMLHsps`, blastxml2_format.cpp:95-339).
struct Xml2Hsps<'a, E> {
    enc: &'a mut E,
    run: &'a XmlRun<'a>,
    masks: &'a [crate::report::blast_xml::QueryMask],
    scratch: &'a mut Scratch,
    hsps: i32,
    /// The scope gets no Bioseq for the hit's subject (`XmlHit::unloaded`) or for the query
    /// (`Xml2Hits::query_unloaded`): each `Hsp` is the `catch`'s
    /// (`blast_xml::writer::write_caught_hsp`).
    unloaded: bool,
}

impl<E: Encoder> HspWrite for Xml2Hsps<'_, E> {
    fn reads_alignment(&self) -> bool {
        !self.unloaded
    }

    fn caught_hsp(&mut self, hsp: &XmlHsp<'_>) -> Result<()> {
        self.hsps += 1;
        crate::report::blast_xml::writer::write_caught_hsp(&mut *self.enc, self.hsps, hsp, true);
        Ok(())
    }

    fn hsp(&mut self, hsp: &XmlHsp<'_>) -> Result<()> {
        self.hsps += 1;
        if self.unloaded {
            crate::report::blast_xml::writer::write_caught_hsp(
                &mut *self.enc,
                self.hsps,
                hsp,
                true,
            );
            return Ok(());
        }
        let blastn = hsp.blastn;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:159-170
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:247-259
        // A frame is written where the HSP sets it (`XmlHsp::framed`): for a nucleotide sequence
        // of a Std-seg (translated) Seq-align.
        let [query_translated, subject_translated] = hsp.framed;
        // The query's regions are applied by the frame of a translated query, else frame 0
        // (blastxml2_format.cpp:211, :253): a nucleotide query's regions of frame 0 are
        // applied too, which outfmt 5 does not do.
        let mask_frame = if query_translated { hsp.query_frame } else { 0 };
        let counts = count_hsp(
            hsp,
            self.run.positives,
            self.masks,
            mask_frame,
            MaskLetter::Lower,
            &mut *self.scratch,
        );
        let enc = &mut *self.enc;
        enc.element();
        enc.begin_sequence("Hsp");
        int_member(enc, "num", 0, self.hsps);
        real_member(enc, "bit-score", 1, round6(hsp.bit_score));
        real_member(enc, "score", 2, f64::from(hsp.score));
        real_member(enc, "evalue", 3, round6(hsp.evalue));
        int_member(enc, "identity", 4, counts.identity);
        if !blastn {
            int_member(enc, "positive", 5, counts.positive);
        }
        int_member(enc, "query-from", 9, hsp.query_from);
        int_member(enc, "query-to", 10, hsp.query_to);
        if blastn {
            string_member(enc, "query-strand", 11, b"Plus");
        }
        if query_translated {
            int_member(enc, "query-frame", 12, hsp.query_frame);
        }
        subject_pos_member(enc, "hit-from", 13, hsp.hit_from);
        subject_pos_member(enc, "hit-to", 14, hsp.hit_to);
        if blastn {
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:237-246
            let strand: &[u8] =
                if hsp.hit_frame < 0 || (hsp.hit_frame == 0 && hsp.hit_from > hsp.hit_to) {
                    b"Minus"
                } else {
                    b"Plus"
                };
            string_member(enc, "hit-strand", 15, strand);
        }
        if subject_translated {
            int_member(enc, "hit-frame", 16, hsp.hit_frame);
        }
        int_member(enc, "align-len", 17, hsp.qrow.len() as i32);
        int_member(enc, "gaps", 18, counts.gaps);
        string_member(enc, "qseq", 19, &self.scratch.masked);
        string_member(enc, "hseq", 20, counts.hseq(hsp.srow, self.scratch));
        string_member(enc, "midline", 21, &self.scratch.midline);
        enc.end_sequence();
        Ok(())
    }
}

/// Whether the text of the element `tag` of a report is a VisibleString (`string_member`, the
/// target's `db` and `subjects`) rather than a number (`int_member`, `real_member`, `big_int`):
/// NCBI's stream writes a string one character at a time and a number at once, which decides
/// where its buffer reaches the output (`out_buffer::xml_written_at`).
pub(crate) fn is_string_element(tag: &[u8]) -> bool {
    matches!(
        tag,
        b"program"
            | b"version"
            | b"reference"
            | b"db"
            | b"subjects"
            | b"matrix"
            | b"filter"
            | b"pattern"
            | b"query-id"
            | b"query-title"
            | b"id"
            | b"accession"
            | b"title"
            | b"sciname"
            | b"query-strand"
            | b"hit-strand"
            | b"qseq"
            | b"hseq"
            | b"midline"
            | b"message"
    )
}

/// What an XML report of outfmt 16 or 14 hands the framing (`MadeReport`) after its writer's
/// `result`: the posts of its replaced control characters and, when NCBI's stream threw, the
/// report cut at the failing byte (`XmlThrow::at`) and the exception's report. Outfmt 16 catches
/// the exception and posts it after the bytes written (the stream's destructor writes its buffer
/// out), and the run goes on; outfmt 14 does not catch it (`MadeReport::ends_run`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:749-766
/// The report of 16 is written to the output stream through the object stream's buffer
/// (`s_WriteXML2ObjectNoHeader`, blastxml2_format.cpp:716-724): a post comes after the bytes that
/// the buffer had written by then (`out_buffer::xml_written_at`). A 14 report goes to its file,
/// so its posts only keep their order.
fn xml_report_made(
    report: &mut Vec<u8>,
    kind: Xml2Kind,
    program: &str,
    result: Result<()>,
    posts: Vec<crate::report::serial::xml::XmlPost>,
    thrown: Option<Box<crate::report::serial::xml::XmlThrow>>,
) -> Result<MadeReport> {
    let thrown = thrown.map(StreamThrow::Xml);
    match (result, thrown) {
        (result, thrown) if hands_on_error(&result, thrown.as_ref()) => {
            Err(result.expect_err("an error that the report hands on"))
        }
        (_, thrown) => {
            if let Some(thrown) = &thrown {
                report.truncate(thrown.at());
            }
            let written: Vec<u64> = if kind == Xml2Kind::Single16 && !posts.is_empty() {
                let at: Vec<usize> = posts.iter().map(|post| post.at).collect();
                crate::report::serial::out_buffer::xml_written_at(report, &at, is_string_element)
            } else {
                vec![0; posts.len()]
            };
            let mut written = written.into_iter();
            let mut made = MadeReport {
                posts: replaced_posts(posts, program, |_| written.next().unwrap_or(0) as usize),
                ends_run: None,
            };
            if let Some(thrown) = thrown {
                stream_threw(&mut made, kind, program, thrown, report.len());
            }
            Ok(made)
        }
    }
}

/// The throw of NCBI's object stream in a report: the XML stream's at a byte that US-ASCII cannot
/// write (`XmlThrow`, outfmt 16 and 14), the JSON stream's at a NaN or an infinity (`JsonThrow`,
/// outfmt 15 and 13: an `-evalue` of NaN or infinite, the report's `params.expect`).
enum StreamThrow {
    Xml(Box<crate::report::serial::xml::XmlThrow>),
    Json(Box<crate::report::serial::json::JsonThrow>),
}

impl StreamThrow {
    /// The bytes of the report that NCBI's stream wrote before it threw.
    fn at(&self) -> usize {
        match self {
            StreamThrow::Xml(thrown) => thrown.at,
            StreamThrow::Json(thrown) => thrown.at,
        }
    }

    /// Whether `error`, the error of the report's writer, is the stream's throw.
    fn is_error(&self, error: &anyhow::Error) -> bool {
        matches!(
            (self, error.downcast_ref::<SerialError>()),
            (StreamThrow::Xml(_), Some(SerialError::Utf8(_)))
                | (StreamThrow::Json(_), Some(SerialError::JsonDouble(_)))
        )
    }
}

/// What a JSON report of outfmt 15 or 13 hands the framing (`MadeReport`) after its writer's
/// `result`: when NCBI's stream threw (`JsonThrow`), the report cut at the value and the posts and
/// the exception of the throw (`stream_threw`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:859-890
/// (15's report function catches the exception, 13's does not.)
fn json_report_made(
    report: &mut Vec<u8>,
    kind: Xml2Kind,
    program: &str,
    result: Result<()>,
    thrown: Option<Box<crate::report::serial::json::JsonThrow>>,
) -> Result<MadeReport> {
    let thrown = thrown.map(StreamThrow::Json);
    if hands_on_error(&result, thrown.as_ref()) {
        return Err(result.expect_err("an error that the report hands on"));
    }
    let mut made = MadeReport::default();
    if let Some(thrown) = thrown {
        report.truncate(thrown.at());
        stream_threw(&mut made, kind, program, thrown, report.len());
    }
    Ok(made)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:749-766
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:879-890
/// The exception `thrown` of the stream of a report of outfmt 16, 15, 14 or 13 cut after `at`
/// bytes: the JSON stream's own post first (`JsonThrow::post`, at the throw; the bytes written
/// before it come before it on a shared pipe, the error stream being tied to the output); then 16
/// and 15 post the exception after the bytes (`GetMsg()` and `what()`), 14 and 13 end the run with
/// it.
fn stream_threw(
    made: &mut MadeReport,
    kind: Xml2Kind,
    program: &str,
    thrown: StreamThrow,
    at: usize,
) {
    let exception = match &thrown {
        StreamThrow::Xml(thrown) => thrown.exception(),
        StreamThrow::Json(thrown) => {
            made.posts.push(DocumentPost {
                at,
                text: thrown.post(program_prefix(program)),
                cerr: false,
            });
            thrown.exception()
        }
    };
    if matches!(kind, Xml2Kind::Single16 | Xml2Kind::Single15) {
        let message = exception.what_after(exception.get_msg());
        made.posts.push(DocumentPost {
            at,
            text: crate::ncbi_exception::error_post_line(None, program_prefix(program), &message),
            cerr: false,
        });
    } else {
        made.ends_run = Some(Box::new(exception));
    }
}

/// Whether the `result` of a report's writer is an error that the report hands on (`Err`): any
/// but the error of a stream that threw (`thrown`: an XML stream's UTF-8 error, the JSON stream's
/// NaN or infinity), which cuts the report (`xml_report_made`, `json_report_made`).
fn hands_on_error(result: &Result<()>, thrown: Option<&StreamThrow>) -> bool {
    result
        .as_ref()
        .is_err_and(|error| !thrown.is_some_and(|thrown| thrown.is_error(error)))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2378
// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:95-110
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:678-686
// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:829-838 (the comma before an element
// but the first)
/// Adds the `Search` of a result that joins the held report `held` (`XmlQuery::joins_held`), as
/// NCBI writes its accumulated results: one report, each `Search` shown with the id, title and
/// length of the first and listing and applying its masks (`HeldSearches`), with the result's own
/// hits, statistics and message. The result's report is made with that label after the held
/// report's end, in the held report's own buffer (no second buffer of it is made), and its
/// `Search` (its list element, `write_report`'s `search`) moves to after the held report's last,
/// as the stream writes a later element: for JSON after a comma; the held report's end follows
/// it, and the rest of the result's report is dropped. Its posts go at their places and lines
/// there (its other posts are those of the held report's own start and end).
///
/// NCBI fills every `Search` of the report before it writes any: a `Search` whose filling raises an
/// exception that the report function catches (`CaughtException`) fails the whole report, and no
/// later one is filled (the report's posts, all of its writing, are not made); a stream that threw
/// in the held report writes no later `Search`.
fn join_search<H>(
    held: HeldReport<'_>,
    kind: Xml2Kind,
    params: &Xml2Run,
    scratch: &mut Scratch,
    run: &XmlRun<'_>,
    query: &XmlQuery<'_>,
    start: usize,
    hits: H,
) -> Result<()>
where
    H: FnOnce(&mut HitSink<'_>) -> Result<()>,
{
    if held.failure.is_some() {
        return Ok(());
    }
    let mut searches = std::mem::take(&mut *held.searches);
    // The `Iteration` of an iterative database search follows the held report's (`count`).
    searches.count += 1;
    let iter_num = searches.count;
    let shown = XmlQuery {
        id: &searches.id,
        title: &searches.title,
        len: searches.len,
        stats: query.stats,
        message: query.message,
        result: query.result,
        masks: &searches.masks,
        joins_held: true,
        found: query.found,
    };
    // The result's report starts at the held report's end (`base`): the encoders' offsets of its
    // posts and throw, and its lines, count from there; `search` is a range of `held.report`.
    let base = held.report.len();
    let mut search = base..base;
    let masks = &searches.masks;
    let (result, posts, mut thrown) = match kind {
        Xml2Kind::Single16 | Xml2Kind::Files14 => {
            let mut enc = if kind == Xml2Kind::Single16 {
                XmlEncoder::xml2_report(held.report)
            } else {
                XmlEncoder::xml2_document(held.report)
            };
            let result = write_report(
                &mut enc,
                run,
                params,
                &shown,
                masks,
                iter_num,
                scratch,
                start,
                &mut search,
                None,
                hits,
            );
            (
                result,
                enc.take_posts(),
                enc.take_thrown().map(StreamThrow::Xml),
            )
        }
        Xml2Kind::Single15 | Xml2Kind::Files13 => {
            let mut enc = if kind == Xml2Kind::Single15 {
                JsonEncoder::array_element(held.report)
            } else {
                JsonEncoder::new(held.report)
            };
            let result = write_report(
                &mut enc,
                run,
                params,
                &shown,
                masks,
                iter_num,
                scratch,
                start,
                &mut search,
                None,
                hits,
            );
            (result, Vec::new(), enc.take_thrown().map(StreamThrow::Json))
        }
    };
    if hands_on_error(&result, thrown.as_ref()) {
        *held.searches = searches;
        held.report.truncate(base);
        let error = result.expect_err("an error that the report hands on");
        return match error.downcast::<crate::report::blast_xml::CaughtException>() {
            Ok(caught) => {
                *held.failure = Some(caught.0);
                *held.made = MadeReport::default();
                Ok(())
            }
            Err(error) => Err(error),
        };
    }
    if searches.cut {
        held.report.truncate(base);
    } else {
        let end = search.end.max(search.start);
        let end = thrown
            .as_ref()
            .map_or(end, |thrown| (base + thrown.at()).clamp(search.start, end));
        let lines = |bytes: &[u8]| bytes.iter().filter(|&&byte| byte == b'\n').count() as i64;
        // The lines of the posts and of the JSON stream's throw count in the joined report.
        let line_shift = match posts.is_empty() && !matches!(thrown, Some(StreamThrow::Json(_))) {
            true => 0,
            false => lines(&held.report[..searches.end]) - lines(&held.report[base..search.start]),
        };
        if let Some(StreamThrow::Json(thrown)) = &mut thrown {
            thrown.line = (thrown.line as i64 + line_shift) as u64;
        }
        // The held report's end, after its last `Search`; the result's `Search` moves to there,
        // after the comma of a JSON list, and the end follows it.
        let tail = held.report[searches.end..base].to_vec();
        let json = matches!(kind, Xml2Kind::Single15 | Xml2Kind::Files13);
        let spliced = searches.end + usize::from(json);
        held.report.copy_within(search.start..end, spliced);
        if json {
            held.report[searches.end] = b',';
        }
        held.report.truncate(spliced + (end - search.start));
        searches.end = held.report.len();
        // The posts' offsets count from the result's report's start (`base`).
        let (from, to) = (search.start - base, end - base);
        let posts: Vec<crate::report::serial::xml::XmlPost> = posts
            .into_iter()
            .filter(|post| (from..to).contains(&post.at))
            .map(|mut post| {
                post.at = spliced + (post.at - from);
                if let crate::report::serial::encoder::StreamPosition::Line(line) =
                    &mut post.replaced.position
                {
                    *line = (*line as i64 + line_shift) as u64;
                }
                post
            })
            .collect();
        if thrown.is_none() {
            held.report.extend_from_slice(&tail);
        }
        let written: Vec<u64> = if kind == Xml2Kind::Single16 && !posts.is_empty() {
            let at: Vec<usize> = posts.iter().map(|post| post.at).collect();
            crate::report::serial::out_buffer::xml_written_at(held.report, &at, is_string_element)
        } else {
            vec![0; posts.len()]
        };
        let mut written = written.into_iter();
        held.made.posts.extend(replaced_posts(posts, run.app, |_| {
            written.next().unwrap_or(0) as usize
        }));
        if let Some(thrown) = thrown {
            stream_threw(held.made, kind, run.app, thrown, held.report.len());
            searches.cut = true;
        }
    }
    *held.searches = searches;
    Ok(())
}

/// The writer of the XML2 and JSON documents of outfmt 16, 15, 14 and 13: one complete report per
/// query, framed by `Xml2Document`.
pub struct Xml2Writer<F: SideFiles = NoSideFiles> {
    document: Xml2Document<F>,
    params: Xml2Run,
    scratch: Scratch,
    report: Vec<u8>,
    /// The caller's output buffer between its calls (`StructuredXml::take_out`).
    out: Vec<u8>,
    /// The read of the run's rank that the making of the next `Search`'s id makes
    /// (`StructuredXml::read_next_query`).
    query_read: QueryIdRead,
}

impl Xml2Writer<NoSideFiles> {
    /// A writer of the document `kind` for a search of `params.target`; a `-subject` search
    /// holds the last report back one query (`Xml2Document`). The unit tests make writers this
    /// way; a run uses `for_run` or `with_document`.
    #[cfg(test)]
    pub fn new(kind: Xml2Kind, params: Xml2Run) -> Self {
        let delayed = params.holds_back();
        Self::with_document(Xml2Document::new(kind, delayed), params)
    }
}

impl Xml2Writer<RunSideFiles> {
    /// A writer of the document `kind` for the run with `-out` `out`: outfmt 13 and 14 write
    /// their side files next to it, or to the caller's receiver `sink`, and the master file to
    /// the output stream (`Xml2Document::for_run`).
    pub fn for_run(
        kind: Xml2Kind,
        params: Xml2Run,
        out: Option<&std::path::Path>,
        sink: Option<&super::SideFileSink>,
    ) -> Self {
        let delayed = params.holds_back();
        Self::with_document(Xml2Document::for_run(kind, delayed, out, sink), params)
    }
}

impl<F: SideFiles> Xml2Writer<F> {
    pub fn with_document(document: Xml2Document<F>, params: Xml2Run) -> Self {
        Self {
            document,
            params,
            scratch: Scratch::default(),
            report: Vec::new(),
            out: Vec::new(),
            query_read: QueryIdRead::default(),
        }
    }

    /// The framing of the writer's document, for a run whose reports are written by several
    /// writers in turn (`Xml2Document::take_carry` and `resume`).
    pub fn document_mut(&mut self) -> &mut Xml2Document<F> {
        &mut self.document
    }
}

impl<F: SideFiles> StructuredXml for Xml2Writer<F> {
    /// Read once for each `Search` that shows a search's dropped query as its database sequence.
    fn read_next_query(&mut self, read: QueryIdRead) {
        self.query_read = read;
    }

    fn query<H>(
        &mut self,
        run: &XmlRun<'_>,
        query: &XmlQuery<'_>,
        out: &mut Vec<u8>,
        hits: H,
    ) -> Result<()>
    where
        H: FnOnce(&mut HitSink<'_>) -> Result<()>,
    {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-595
        // The `Search`'s id is made first, in the `try` whose `catch` writes the query's Seq-loc
        // id with no title (`QueryIdRead::made_or_caught`), before any byte of the report: a
        // failed read posts before it (`read_post`). A result that joins the held report shows
        // the id of its first `Search` (`HeldSearches::id`, the made one): the same ids, whose
        // read there moved the run on, so its own read gives that rank.
        let read = std::mem::take(&mut self.query_read);
        let (shown_id, shown_title, failed) = read.made_or_caught(query.id, query.title);
        let read_post = failed.map(|error| {
            crate::ncbi_exception::error_post_line(
                None,
                program_prefix(run.app),
                error.post().as_bytes(),
            )
        });
        let shown = XmlQuery {
            id: shown_id,
            title: shown_title,
            ..*query
        };
        let (params, scratch) = (&self.params, &mut self.scratch);
        let kind = self.document.kind();
        if query.joins_held {
            // The held report is refused (`Xml2Document::hold_refused`): never written, so a result
            // that joins it adds nothing.
            if self.document.held_refused() {
                return Ok(());
            }
            if let Some(held) = self.document.held_report() {
                if read_post.is_some() {
                    anyhow::bail!(
                        "LOSAT internal error: the read of the rank of a gi that a Search joining \
                         a held report makes fails after its first Search's read"
                    );
                }
                return join_search(held, kind, params, scratch, run, query, out.len(), hits);
            }
        }
        // The masks that the report lists and applies: those of the result. A query of a batch
        // that was not searched lists none, NCBI makes its result without the search, so the
        // masks the search would have reported (probe: `BATCH_SIZE=10 -lcase_masking`, an N-only
        // query with a lower-case run) are not there; a result that blast_formatter's hitlist
        // size of 0 trimmed keeps them (probe 5NH: `-num_alignments 0` on in/mask_p.asn).
        let masks = if query.result.has_masks() {
            query.masks
        } else {
            &[]
        };
        let mut search = 0..0;
        // A report that is not held is written in parts while it is made, as NCBI's buffer writes
        // it (`ReportParts`), after what the framing writes before it: of 16 and 15 to the output,
        // of 14 and 13 to its side file.
        if !self.document.holds_back() {
            self.document.start_report_in_parts(out)?;
            let start = out.len();
            if let Some(text) = read_post {
                self.document.post_at(start, text);
            }
            let query = &shown;
            let report = &mut self.report;
            report.clear();
            let mut parts = ReportParts::new(&mut self.document, out, run.app, kind);
            let result = if kind.is_xml() {
                let mut enc = if kind == Xml2Kind::Single16 {
                    XmlEncoder::xml2_report(report)
                } else {
                    XmlEncoder::xml2_document(report)
                };
                let result = write_report(
                    &mut enc,
                    run,
                    params,
                    query,
                    masks,
                    1,
                    scratch,
                    start,
                    &mut search,
                    Some(&mut parts),
                    hits,
                );
                let replaced = enc.take_posts();
                let thrown = enc.take_thrown().map(StreamThrow::Xml);
                parts.end(enc.report_held(), result, replaced, thrown)
            } else {
                let mut enc = if kind == Xml2Kind::Single15 {
                    JsonEncoder::array_element(report)
                } else {
                    JsonEncoder::new(report)
                };
                let result = write_report(
                    &mut enc,
                    run,
                    params,
                    query,
                    masks,
                    1,
                    scratch,
                    start,
                    &mut search,
                    Some(&mut parts),
                    hits,
                );
                let thrown = enc.take_thrown().map(StreamThrow::Json);
                parts.end(enc.report_held(), result, Vec::new(), thrown)
            };
            self.report.clear();
            return result;
        }
        let mut threw = false;
        // The report is made after the framing's separator, where the `Hit`s load their subjects
        // (`HitSink::position`: the start of the report written now).
        let made = self
            .document
            .report(&mut self.report, out, |start, report| match kind {
                Xml2Kind::Single16 | Xml2Kind::Files14 => {
                    let mut enc = if kind == Xml2Kind::Single16 {
                        XmlEncoder::xml2_report(report)
                    } else {
                        XmlEncoder::xml2_document(report)
                    };
                    let result = write_report(
                        &mut enc,
                        run,
                        params,
                        &shown,
                        masks,
                        1,
                        scratch,
                        start,
                        &mut search,
                        None,
                        hits,
                    );
                    let posts = enc.take_posts();
                    let thrown = enc.take_thrown();
                    threw = thrown.is_some();
                    xml_report_made(report, kind, run.app, result, posts, thrown)
                }
                Xml2Kind::Single15 | Xml2Kind::Files13 => {
                    let mut enc = if kind == Xml2Kind::Single15 {
                        JsonEncoder::array_element(report)
                    } else {
                        JsonEncoder::new(report)
                    };
                    let result = write_report(
                        &mut enc,
                        run,
                        params,
                        &shown,
                        masks,
                        1,
                        scratch,
                        start,
                        &mut search,
                        None,
                        hits,
                    );
                    let thrown = enc.take_thrown();
                    threw = thrown.is_some();
                    json_report_made(report, kind, run.app, result, thrown)
                }
            });
        // The report just made is held: what the results that join it show (`join_search`).
        if self.document.holds_back() {
            let held = self.document.held_searches_mut();
            held.end = search.end;
            held.count = 1;
            held.cut = threw;
            held.id.clear();
            held.id.extend_from_slice(query.id);
            held.title.clear();
            held.title.extend_from_slice(query.title);
            held.len = query.len;
            held.masks.clear();
            held.masks.extend_from_slice(masks);
            held.read_post = read_post;
        }
        made
    }

    fn take_posts(&mut self) -> crate::report::blast_xml::DocumentPosts {
        self.document.take_posts()
    }

    fn take_out(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.out)
    }

    fn keep_out(&mut self, mut out: Vec<u8>) {
        out.clear();
        self.out = out;
    }

    fn buffer_sizes(&self) -> BufferSizes {
        BufferSizes::of(&self.out, &self.scratch, self.report.capacity())
    }

    fn allocate(&mut self, sizes: BufferSizes) {
        self.out = Vec::with_capacity(sizes.out);
        self.report = Vec::with_capacity(sizes.report);
        self.scratch = sizes.scratch();
    }

    fn start(&mut self, reported: Option<&XmlRun<'_>>, out: &mut Vec<u8>) -> Result<()> {
        if let Some(run) = reported {
            run.check_sums(match self.document.kind() {
                Xml2Kind::Files13 => 13,
                Xml2Kind::Files14 => 14,
                Xml2Kind::Single15 => 15,
                Xml2Kind::Single16 => 16,
            })?;
        }
        self.document.start(out);
        Ok(())
    }

    fn finish(&mut self, out: &mut Vec<u8>) -> Result<()> {
        // No report is made after the document's end: the buffer that the reports were made in is
        // freed before the epilog writes the held report. It is empty, with the room of the report
        // that `Xml2Document::report` wrote last where that report was copied after the output
        // (`framing::take_report`), or with the output's old room where the report's buffer
        // became the output.
        self.report = Vec::new();
        self.document.epilog(out)
    }

    fn holds_back(&self) -> bool {
        self.document.holds_back()
    }

    fn drops_queries(&self) -> bool {
        self.params.query_dropped
    }

    fn unwritten(&mut self, out: &mut Vec<u8>, joins_held: bool) -> Result<()> {
        self.document.unwritten(out, joins_held)
    }

    fn hold_hits(&mut self, hits: Vec<super::framing::HeldHitText>) {
        self.document.hold_hits(hits);
    }

    fn arrive(&mut self, arrival: Option<&super::framing::HeldArrival>) {
        self.document.arrive(arrival);
    }

    fn write_made(&mut self, out: &mut Vec<u8>) -> Result<()> {
        self.document.write_made(out)
    }

    fn fail_held(&mut self, exception: crate::ncbi_exception::NcbiException) {
        self.document.fail_held(exception);
    }

    fn run_params(&self) -> Option<&Xml2Run> {
        Some(&self.params)
    }

    fn swap_params(&mut self, params: &mut Xml2Run) {
        std::mem::swap(&mut self.params, params);
    }

    fn hold_refused(
        &mut self,
        out: &mut Vec<u8>,
        joins_held: bool,
        refusal: anyhow::Error,
    ) -> Result<()> {
        self.document.hold_refused(out, joins_held, refusal)
    }

    fn start_not_written(&mut self) {
        self.document.start_not_written();
    }
}
