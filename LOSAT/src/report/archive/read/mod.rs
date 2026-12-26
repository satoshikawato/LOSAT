//! The reader of a BLAST archive file (`-outfmt 11`, `Blast4-archive` objects one after another)
//! for `blast_formatter -archive`: the objects as NCBI's `CRemoteBlast` loads them
//! (`LoadFromArchive`), each as its stored messages, its typed request (`request`) and its
//! results (`results`).
//!
//! The objects are read by the generic reader of the type table (`report::serial::asn_types`:
//! the encoding guessed by `stream::guess_encoding`, the text read by `stream::TextStream`);
//! this module makes the typed model of each value. It models what NCBI's archive reader and
//! blast_formatter read of the archive; the members they ignore stay in the values (the Bioseqs,
//! Seq-locs, PSSM and Seq-aligns are kept as read, for the formats that write them again).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1664
//!
//! What NCBI makes of the parts of a stored request (a search strategy of
//! `-import_search_strategy`):
//!
//! - `options`: the request's options lists as the program's options (`CBlastOptionsBuilder`);
//! - `queries`: the request's query Bioseqs as the FASTA text NCBI writes and reads back
//!   (`s_ImportQueries`, `CFastaOstream`).

pub(crate) mod import;
pub mod options;
pub mod queries;
pub(crate) mod request;
pub(crate) mod results;

#[cfg(test)]
mod read_tests;
#[cfg(test)]
mod strategy_tests;

use std::io::Read;

use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::serial::asn_input::{Input, R};
use crate::report::serial::asn_types::read::{
    Built, Classes, ObjectStream, SeqIdsRead, TypedReader,
};
use crate::report::serial::asn_types::stream::{BinaryStream, TextStream, XmlStream};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::{Post, ReadError, Value};
use crate::seqid::ParsedSeqId;

use request::Request;
use results::Results;

/// Where NCBI's code stops on an archive that NCBI's own writer does not make: what the caller
/// reports in its place.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Stop {
    /// A `CException` that NCBI throws: its place, class and message.
    Exception(NcbiException),
    /// A `C<type>::Get<variant>()` of a CHOICE that holds another variant
    /// (`CInvalidChoiceSelection`, thrown from code that `datatool` generates): the module, the
    /// type, the variant asked for and the one held.
    InvalidSelection {
        module: &'static str,
        type_name: &'static str,
        required: &'static str,
        current: &'static str,
    },
    /// A `C<type>::Get<member>()` of an OPTIONAL member that is not set
    /// (`CSerialObject::ThrowUnassigned`): the type and member.
    Unassigned {
        type_name: &'static str,
        member: &'static str,
    },
    /// A `CRef` or `CConstRef` that is null is dereferenced (`CCoreException::eNullPtr`, whose
    /// report prints memory addresses): what NCBI dereferences.
    NullPointer(&'static str),
    /// NCBI's code calls `abort()`: where.
    Abort(&'static str),
    /// NCBI's code reads memory its input does not decide (an element past the end of a
    /// `vector`, `front()` of an empty `list`): where.
    Undefined(&'static str),
    /// An element stated as `NULL` in a list of `CRef<>`s (`V::holds_null_element`: the reader
    /// keeps it as the empty reference NCBI's list holds), which NCBI's code dereferences where
    /// it reads that list and LOSAT's does not: refused, as the import refuses the reader's posts
    /// (`import::no_posts`). The archive refuses such an element in the stored messages and the
    /// results too, before it makes anything of them (`Archive::from_value`): NCBI's
    /// blast_formatter dereferences one in the messages, the algorithm options and the
    /// alignments (`CCoreException::eNullPtr`, whose report prints its stack's addresses, exit
    /// status 255: NCBI 2.17.0, line RG item F3, agent C8, 2026-11-24).
    NullElement,
}

/// The severity of a stored message (`EDiagSev`, the `code` of a `Blast4-error`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Severity {
    Info,
    Warning,
    Error,
    Critical,
    /// NCBI's post of this severity ends the program.
    Fatal,
    Trace,
}

/// A stored message (`Blast4-error` with a `message`), as `LoadFromArchive` posts it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Message {
    pub(crate) severity: Severity,
    /// The text posted: the message, after "Unknown Error Code: " for a code that is no
    /// severity.
    pub(crate) text: Vec<u8>,
}

/// One object of the archive.
#[derive(Debug)]
pub(crate) struct Archive {
    /// The stored messages in order (posted as soon as the object is read, before anything else
    /// is made of it).
    pub(crate) messages: Vec<Message>,
    /// What the object holds: an error archive (`Ok(None)`), a search, or where NCBI stops after
    /// posting the messages.
    pub(crate) search: Result<Option<Search>, Stop>,
}

/// The request and results of a search.
#[derive(Debug)]
pub(crate) struct Search {
    pub(crate) request: Request,
    pub(crate) results: Results,
    /// What the reader saw of the object's Seq-ids (`ObjectStream::seq_ids_read`): of its request
    /// and its results, the Seq-aligns' ids among them.
    pub(crate) seq_ids: SeqIdsRead,
}

/// The underlying object stream of an archive, by its encoding (`CRemoteBlast::x_Init`,
/// c++/src/algo/blast/api/remote_blast.cpp:796-818), with NCBI's registry of classes of the
/// process that reads it (`Built`, kept from one object to the next).
enum ArchiveStream<R: Read> {
    Text(TextStream<R, Built>),
    Binary(BinaryStream<R, Built>),
    Xml(XmlStream<R, Built>),
}

/// The objects of an archive stream (the `CRemoteBlast` made of a stream, with its object
/// stream in ASN.1 text, ASN.1 binary or XML), one at a time.
pub(crate) struct ArchiveReader<R: Read> {
    objects: ArchiveStream<R>,
}

impl<R: Read> ArchiveReader<R> {
    /// The archive objects of an ASN.1 text stream.
    pub(crate) fn new(objects: TextStream<R, Built>) -> Self {
        ArchiveReader {
            objects: ArchiveStream::Text(objects),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:802-804
    /// The archive objects of an ASN.1 binary stream.
    pub(crate) fn binary(objects: BinaryStream<R, Built>) -> Self {
        ArchiveReader {
            objects: ArchiveStream::Binary(objects),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:810-812
    /// The archive objects of an XML stream.
    pub(crate) fn xml(objects: XmlStream<R, Built>) -> Self {
        ArchiveReader {
            objects: ArchiveStream::Xml(objects),
        }
    }

    /// `LoadFromArchive()`: `None` at the end of the data (`EndOfData`), else the next object
    /// read (or the reader's error, after which the stream ends) and the messages the reader
    /// posted while it read.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1665
    pub(crate) fn next_archive(&mut self) -> Option<(Result<Archive, ReadError>, Vec<Post>)> {
        match &mut self.objects {
            ArchiveStream::Text(objects) => next_from(objects),
            ArchiveStream::Binary(objects) => next_from(objects),
            ArchiveStream::Xml(objects) => next_from(objects),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1665
    /// Whether the data ends here (`EndOfData`, of which the next `LoadFromArchive()` reads no
    /// object): the object read last is the archive's last.
    pub(crate) fn at_end(&mut self) -> bool {
        match &mut self.objects {
            ArchiveStream::Text(objects) => objects.end_of_data(),
            ArchiveStream::Binary(objects) => objects.end_of_data(),
            ArchiveStream::Xml(objects) => objects.end_of_data(),
        }
    }

    /// Reads the next `Blast4-archive` through the same typed reader, keeping only its `request`
    /// while validating `results` and `messages` without building their `Value` trees (used by
    /// `blast_formatter`'s `-logfile` database check so the pre-scan does not allocate the
    /// results tree twice).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1665
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1700-1705
    pub(crate) fn next_request(
        &mut self,
    ) -> Option<Result<Result<Option<Request>, Stop>, ReadError>> {
        match &mut self.objects {
            ArchiveStream::Text(objects) => next_request_from(objects),
            ArchiveStream::Binary(objects) => next_request_from(objects),
            ArchiveStream::Xml(objects) => next_request_from(objects),
        }
    }

    /// NCBI's registry of classes that the stream reads with, kept from one object to the next:
    /// what the program builds between two objects is noted there (blast_formatter's build point
    /// after each archive it formats, `read::ClassSet`).
    pub(crate) fn classes_mut(&mut self) -> &mut Built {
        match &mut self.objects {
            ArchiveStream::Text(objects) => objects.classes_mut(),
            ArchiveStream::Binary(objects) => objects.classes_mut(),
            ArchiveStream::Xml(objects) => objects.classes_mut(),
        }
    }
}

/// Reads the next `Blast4-archive` from `objects`, or returns `None` at `EndOfData`.
fn next_from<I: Input, C: Classes>(
    objects: &mut ObjectStream<I, Vec<Post>, C>,
) -> Option<(Result<Archive, ReadError>, Vec<Post>)> {
    if objects.end_of_data() {
        return None;
    }
    let (value, posts) = objects.read_object(named::BLAST4_ARCHIVE);
    let null_element = objects.null_element_read();
    let seq_ids = objects.seq_ids_read();
    Some((
        value.map(|value| Archive::from_value(value, null_element, seq_ids)),
        posts,
    ))
}

/// Reads the next `Blast4-archive` from `objects`, keeping only the parts of `request` needed by
/// `archive_databases` while validating and discarding `queries`, non-database `subject`s,
/// `results`, and `messages` and tracking `NULL` list elements.
fn next_request_from<I: Input, C: Classes>(
    objects: &mut ObjectStream<I, Vec<Post>, C>,
) -> Option<Result<Result<Option<Request>, Stop>, ReadError>> {
    use member::blast4_archive::{MESSAGES, REQUEST, RESULTS};
    if objects.end_of_data() {
        return None;
    }
    let (value, _posts) = objects.read_typed(named::BLAST4_ARCHIVE, |reader| {
        let mut request = None;
        let mut search_null = false;
        let mut results_null = false;
        let mut messages_null = false;
        reader.class(named::BLAST4_ARCHIVE, |reader, index, ty| {
            if index == REQUEST.index() {
                let (req, saw_null) = read_pruned_request(reader, ty)?;
                request = Some(req);
                search_null |= saw_null;
            } else if index == RESULTS.index() {
                results_null |= reader.read_discarded(ty)?;
            } else if index == MESSAGES.index() {
                messages_null |= reader.read_discarded(ty)?;
            } else {
                let _ = reader.read_discarded(ty)?;
            }
            Ok(())
        })?;
        Ok((
            request.expect("the mandatory request"),
            search_null,
            results_null,
            messages_null,
        ))
    });
    Some(
        value.map(|(request, search_null, results_null, messages_null)| {
            if messages_null {
                return Err(Stop::NullElement);
            }
            Request::from_value(request).and_then(|request| match request {
                Some(_) if search_null || results_null => Err(Stop::NullElement),
                request => Ok(request),
            })
        }),
    )
}

/// Reads `Blast4-request` through `reader`, keeping only the fields needed to identify the
/// archive's databases and options while discarding `queries` and non-database `subject`s.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2683-2693
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:62-75
fn read_pruned_request<I: Input, C: Classes>(
    reader: &mut TypedReader<I, Vec<Post>, C>,
    ty: u16,
) -> R<(Value, bool)> {
    use member::blast4_request::{BODY, IDENT};
    use member::blast4_request_body::{GET_REQUEST_INFO, QUEUE_SEARCH};
    let mut members = Vec::new();
    let mut search_null = false;
    reader.class(ty, |reader, index, ty| {
        if index == IDENT.index() {
            let _ = reader.read_discarded(ty)?;
            members.push((index as u16, Value::Str(Vec::new())));
        } else if index == BODY.index() {
            let body = reader.choice(ty, |reader, variant, variant_ty| {
                let value = if variant == QUEUE_SEARCH.index() {
                    let (qs, saw_null) = read_pruned_queue_search(reader, variant_ty)?;
                    search_null |= saw_null;
                    qs
                } else if variant == GET_REQUEST_INFO.index() {
                    reader.read_value(variant_ty, false)?
                } else {
                    let _ = reader.read_discarded(variant_ty)?;
                    Value::Null
                };
                Ok(Value::Choice(variant as u16, Box::new(value)))
            })?;
            members.push((index as u16, body));
        } else {
            let _ = reader.read_discarded(ty)?;
        }
        Ok(())
    })?;
    Ok((Value::Sequence(members), search_null))
}

/// Reads `Blast4-queue-search-request` through `reader`, validating and discarding `queries`,
/// non-database `subject`s, and `paramset` without keeping their trees.
// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:156-168
fn read_pruned_queue_search<I: Input, C: Classes>(
    reader: &mut TypedReader<I, Vec<Post>, C>,
    ty: u16,
) -> R<(Value, bool)> {
    use member::blast4_queue_search_request as qs;
    use member::blast4_subject::{DATABASE, SEQ_LOC_LIST};
    let mut members = Vec::new();
    let mut saw_null = false;
    reader.class(ty, |reader, index, ty| {
        if index == qs::QUERIES.index() {
            saw_null |= reader.read_discarded(ty)?;
            members.push((
                index as u16,
                Value::Choice(0, Box::new(Value::Sequence(Vec::new()))),
            ));
        } else if index == qs::SUBJECT.index() {
            let subject = reader.choice(ty, |reader, variant, variant_ty| {
                if variant == DATABASE.index() {
                    let value = reader.read_value(variant_ty, false)?;
                    Ok(Value::Choice(variant as u16, Box::new(value)))
                } else {
                    saw_null |= reader.read_discarded(variant_ty)?;
                    Ok(Value::Choice(
                        SEQ_LOC_LIST.index() as u16,
                        Box::new(Value::List(Vec::new())),
                    ))
                }
            })?;
            members.push((index as u16, subject));
        } else if index == qs::PARAMSET.index() {
            saw_null |= reader.read_discarded(ty)?;
        } else {
            let value = reader.read_value(ty, false)?;
            members.push((index as u16, value));
        }
        Ok(())
    })?;
    Ok((Value::Sequence(members), saw_null))
}

impl Archive {
    /// The archive of a `Blast4-archive` value: its messages, then what `LoadFromArchive` makes
    /// of the request (none for an error archive, `IsErrMsgArchive`) and what blast_formatter
    /// reads of the results. An element stated as `NULL` in a list of the messages, of the
    /// search or of the results of a search is refused where LOSAT would first read that list
    /// (`Stop::NullElement`): the messages before any is posted, the search after the checks of
    /// its body and `ident`, the results after the request. The messages and the results are
    /// walked for such an element only when the reader kept one in the object (`null_element`,
    /// `ObjectStream::null_element_read`). The search keeps what the reader saw of the object's
    /// Seq-ids (`seq_ids`, `ObjectStream::seq_ids_read`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1700-1705
    pub(crate) fn from_value(mut value: Value, null_element: bool, seq_ids: SeqIdsRead) -> Archive {
        use member::blast4_archive::{MESSAGES, REQUEST, RESULTS};
        let messages = value
            .member(MESSAGES.index())
            .map(|list| V::new(MESSAGES.ty, list));
        if null_element && messages.is_some_and(|list| list.holds_null_element()) {
            return Archive {
                messages: Vec::new(),
                search: Err(Stop::NullElement),
            };
        }
        let messages = messages.map(messages_of).unwrap_or_default();
        let request = value
            .take_member(REQUEST.index())
            .expect("the mandatory request");
        let results = value
            .take_member(RESULTS.index())
            .expect("the mandatory results");
        let search = Request::from_value(request).and_then(|request| match request {
            Some(_) if null_element && V::new(RESULTS.ty, &results).holds_null_element() => {
                Err(Stop::NullElement)
            }
            request => Ok(request.map(|request| Search {
                request,
                results: Results::from_value(results),
                seq_ids,
            })),
        });
        Archive { messages, search }
    }
}

/// The stored messages as `LoadFromArchive` posts them: each with a `message`, its `code` taken
/// as the severity.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1667-1698
// (`code` is mandatory, so it is always set; `EDiagSev` is Info 0, Warning 1, Error 2,
// Critical 3, Fatal 4, Trace 5, corelib/ncbidiag.hpp.)
fn messages_of(list: V<'_>) -> Vec<Message> {
    list.items()
        .filter_map(|error| {
            let text = error.get(member::blast4_error::MESSAGE)?.str();
            let (severity, prefix): (Severity, &[u8]) =
                match error.field(member::blast4_error::CODE).int() {
                    0 => (Severity::Info, b""),
                    1 => (Severity::Warning, b""),
                    2 => (Severity::Error, b""),
                    3 => (Severity::Critical, b""),
                    4 => (Severity::Fatal, b""),
                    5 => (Severity::Trace, b""),
                    _ => (Severity::Error, b"Unknown Error Code: "),
                };
            Some(Message {
                severity,
                text: [prefix, text].concat(),
            })
        })
        .collect()
}

/// `CSeq_loc::GetId()`: the one Seq-id of a location, `None` when it has none (`null`), when
/// its parts name ids that are not equal (`Equals`), or for a `feat`.
// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_loc.hpp:940-945
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3541-3630
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:403-421
// (A `mix` or `equiv` checks each part with its own id first, then that id against the total:
// the same as checking every id of the parts against one total, in any order. `bond` checks `a`,
// then `b` when set.)
pub(crate) fn seq_loc_id(loc: V<'_>) -> Option<&ParsedSeqId> {
    let mut total = None;
    let mut todo = vec![loc];
    while let Some(loc) = todo.pop() {
        let (variant, value) = loc.choice();
        let same = match variant {
            "null" => true,
            "empty" | "whole" => update_id(&mut total, value.seq_id()),
            "int" => update_id(&mut total, value.field(member::seq_interval::ID).seq_id()),
            "pnt" => update_id(&mut total, value.field(member::seq_point::ID).seq_id()),
            "packed-pnt" => update_id(&mut total, value.field(member::packed_seqpnt::ID).seq_id()),
            "packed-int" => value.items().all(|interval| {
                update_id(
                    &mut total,
                    interval.field(member::seq_interval::ID).seq_id(),
                )
            }),
            "bond" => {
                update_id(
                    &mut total,
                    value
                        .field(member::seq_bond::A)
                        .field(member::seq_point::ID)
                        .seq_id(),
                ) && value
                    .get(member::seq_bond::B)
                    .is_none_or(|b| update_id(&mut total, b.field(member::seq_point::ID).seq_id()))
            }
            "mix" | "equiv" => {
                // The parts in order, the first on top.
                let at = todo.len();
                todo.extend(value.items());
                todo[at..].reverse();
                true
            }
            _ => false,
        };
        if !same {
            return None;
        }
    }
    total
}

/// `x_UpdateId` without its exception: whether `id` agrees with the id found so far (the first
/// is taken).
fn update_id<'a>(total: &mut Option<&'a ParsedSeqId>, id: &'a ParsedSeqId) -> bool {
    match total {
        None => {
            *total = Some(id);
            true
        }
        Some(total) => *total == id,
    }
}

/// `__FILE__` of `Seq_align.cpp`, `Dense_seg.cpp` and `Sparse_seg.cpp` in BLAST+'s build (the
/// `seq` library compiles them from `src/objects/seq`), as NCBI's reports name them.
const SEQ_ALIGN_CPP: &str = "src/objects/seq/../seqalign/Seq_align.cpp";
const DENSE_SEG_CPP: &str = "src/objects/seq/../seqalign/Dense_seg.cpp";
const SPARSE_SEG_CPP: &str = "src/objects/seq/../seqalign/Sparse_seg.cpp";

/// A `CSeqalignException` of `GetSeq_id` at `file`:`line`.
fn seqalign_exception(file: &'static str, line: u32, kind: &'static str, text: &str) -> Stop {
    Stop::Exception(NcbiException::new(
        ThrowSite {
            file,
            line,
            kind,
            function: None,
        },
        text.to_string(),
    ))
}

/// `CSeq_align::GetSeq_id` of a row: the Seq-id of the row `row` of an alignment, or NCBI's
/// `CSeqalignException` when the segments name none.
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:317-400
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:154-162
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Sparse_seg.cpp:72-90
// (`GetSeq_id` is a `const` method, so NCBI's report names no function. The sub-alignments of
// `disc` are searched in order from a list, not by a recursion as deep as they nest: the reader
// reads any depth.)
pub(crate) fn seq_align_id(align: V<'_>, row: usize) -> Result<&ParsedSeqId, Stop> {
    // The alignments of `disc` segments still to search, the next on top; the first search is
    // the one whose exception leaves (`disc` catches those of its sub-alignments).
    // (A `Vec` takes memory at its first push: an alignment of one segment kind takes none.)
    let mut todo = Vec::new();
    let outer = match align_row_id(align, row, &mut todo) {
        Ok(Some(id)) => return Ok(id),
        Ok(None) => Ok(()),
        Err(stop) => Err(stop),
    };
    while let Some(align) = todo.pop() {
        if let Ok(Some(id)) = align_row_id(align, row, &mut todo) {
            return Ok(id);
        }
    }
    match outer {
        Err(stop) => Err(stop),
        Ok(()) => Err(invalid_row()),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:355-370
/// The Seq-id of the row `row` of one Std-seg as `CSeq_align::GetSeq_id` reads it: its ids' of
/// the row, else its location's of the row (`seq_loc_id`); `None` where neither names one.
pub(crate) fn std_seg_row_id(seg: V<'_>, row: usize) -> Option<&ParsedSeqId> {
    match seg.get(member::std_seg::IDS).and_then(|ids| ids.item(row)) {
        Some(id) => Some(id.seq_id()),
        None => seg
            .field(member::std_seg::LOC)
            .item(row)
            .and_then(seq_loc_id),
    }
}

/// `CSeq_align::GetSeq_id(): can not get seq-id for the row requested.` (Seq_align.cpp:396).
pub(crate) fn invalid_row() -> Stop {
    seqalign_exception(
        SEQ_ALIGN_CPP,
        396,
        "CSeqalignException::eInvalidRowNumber",
        "CSeq_align::GetSeq_id(): can not get seq-id for the row requested.",
    )
}

/// One alignment of `seq_align_id`: its id of the row, `None` when it has none and no exception
/// leaves it (a `disc` puts its sub-alignments on `todo`), or the exception of a segment kind
/// that throws its own.
fn align_row_id<'a>(
    align: V<'a>,
    row: usize,
    todo: &mut Vec<V<'a>>,
) -> Result<Option<&'a ParsedSeqId>, Stop> {
    let (variant, segs) = align.field(member::seq_align::SEGS).choice();
    match variant {
        "denseg" => match segs.field(member::dense_seg::IDS).item(row) {
            Some(id) => Ok(Some(id.seq_id())),
            None => Err(seqalign_exception(
                DENSE_SEG_CPP,
                159,
                "CSeqalignException::eInvalidRowNumber",
                "CDense_seg::GetSeq_id(): can not get seq-id for the row requested.",
            )),
        },
        "sparse" => {
            let rows = segs.field(member::sparse_seg::ROWS);
            let id = match row {
                0 => rows
                    .item(0)
                    .map(|first| first.field(member::sparse_align::FIRST_ID)),
                _ => rows
                    .item(row - 1)
                    .map(|align| align.field(member::sparse_align::SECOND_ID)),
            };
            match id {
                Some(id) => Ok(Some(id.seq_id())),
                None => Err(seqalign_exception(
                    SPARSE_SEG_CPP,
                    87,
                    "CSeqalignException::eInvalidRowNumber",
                    "CSparse_seg::GetSeq_id(): can not get seq-id for the row requested.",
                )),
            }
        }
        "dendiag" => Ok(segs
            .items()
            .find_map(|seg| seg.field(member::dense_diag::IDS).item(row))
            .map(|id| id.seq_id())),
        "std" => Ok(segs.items().find_map(|seg| std_seg_row_id(seg, row))),
        "disc" => {
            let at = todo.len();
            todo.extend(segs.items());
            todo[at..].reverse();
            Ok(None)
        }
        "spliced" => Ok(match row {
            0 => segs
                .get(member::spliced_seg::PRODUCT_ID)
                .map(|id| id.seq_id()),
            1 => segs
                .get(member::spliced_seg::GENOMIC_ID)
                .map(|id| id.seq_id()),
            _ => None,
        }),
        _ => Err(seqalign_exception(
            SEQ_ALIGN_CPP,
            391,
            "CSeqalignException::eUnsupported",
            "CSeq_align::GetSeq_id() currently does not handle this type of alignment.",
        )),
    }
}
