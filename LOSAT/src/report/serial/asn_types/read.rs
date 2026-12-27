//! The reader under the type table: NCBI's object stack (`CObjectIStream`: its frames,
//! `ReadClassSequential`, `ReadChoiceSimple`, `ReadContainer`, `ReadPointer`, `HandleEOF`) for any
//! type of `table`, over the primitives of either encoding (`report::serial::asn_input::Input`):
//! ASN.1 text (`read_document`, `CObjectIStreamAsn`) and ASN.1 binary (`read_ber_document`,
//! `CObjectIStreamAsnBinary`), one object or objects one after another from one stream
//! (`ObjectStream`). The object stack of the table-driven readers: the generic `Value` of any
//! type (here, read without recursion to any depth), and the typed readers of the callers that
//! build their own model as they read (`super::typed`: makeblastdb's mask files, the Seq-id model
//! of `super::seq_id`; a nest of a recursive CHOICE read to any depth too, `TypedReader::nest`)
//! run on the same frames, members, pointers and errors. (rpsbproc's reader of
//! the BLAST archive, `report::serial::asn_text_reader` with `seqid::asn_text` for its Seq-ids,
//! and the database deflines' Seq-ids, `seqid::ber::decode_seq_id`, are readers of their own.)
//!
//! It reads as NCBI's reader reads:
//! - the members of a SEQUENCE in module order (named or by their tag `[3]` in text, by their
//!   context tag `a3` in binary: NCBI's automatic tags, which `scripts/asn_spec_gen.py` checks);
//!   an unknown or repeated member, an unknown variant and a missing mandatory member are NCBI's
//!   `CSerialException`; a member with a set flag (every member not held by `CRef<>`) adds
//!   `error while reading <member>` to a `CSerialException` that leaves its value
//!   (`ReadWithSetFlagMember`);
//! - NCBI's pointer forms where NCBI reads a `CRef<>` that is empty: an OPTIONAL member held by
//!   `CRef<>` (`REF`), each element of a list of `CRef<>`s, and every such member in a skip:
//!   `NULL` leaves it unset, `@n` is NCBI's error (no object is collected), `:Type value` naming
//!   the declared type is the value, in a frame of its own; a value of another class is read as
//!   NCBI reads it where the program keeps NCBI's registry of classes (`Built`: rpsbproc,
//!   makeblastdb's entries and definition lines, the search strategy of
//!   `-import_search_strategy`, the PSSM of `-in_pssm`, blast_formatter's archive), and refused
//!   in the other readers, where what NCBI does with it depends on the types its process has met
//!   before (`TypedReader::other_type`); an element of a list stated as `NULL` is held as the
//!   empty reference NCBI's list holds (`Value::Null`);
//! - INTEGER by the C++ storage of its member (`ReadInt4`, `ReadUint4`, `ReadInt8`, `ReadInt2`);
//!   ENUMERATED by name (text) or by a number that has a name, INTEGER with named values by name or
//!   any number;
//! - a VisibleString byte outside 0x20..0x7E as `#`, with NCBI's post 803.7
//!   (`Post::BadChar`), a UTF8String as it is; a StringStore as a VisibleString in text and as it
//!   is in binary; a UTF8String tag for a VisibleString in binary with NCBI's warning
//!   (`Post::Utf8Tag`, once per process);
//! - the delayed member (`Auth-list.names`) with the skip functions, kept as its bytes
//!   (`Value::Delayed`);
//! - the hooks of NCBI's hand-written classes that change what is read (`super::hooks`:
//!   `CSeq_descr::PostRead`, `CVariation_ref::PostRead`, the reserve hooks), and the Seq-id into
//!   LOSAT's Seq-id model (`super::seq_id`).
//!
//! Its errors are NCBI's classes (`ReadError`): a `CSerialException` (and an end of the input
//! inside an object, which NCBI's stack turns into one, `HandleEOF`), with the frames it leaves
//! (`AddFrameInfo`); a `CUtilException` of a number or a `CStringException` of a tag (text), with
//! the line NCBI's stack adds for each frame it leaves (`NCBI_RETHROW_SAME`, the report of
//! `CATCH_ALL`); an end of the input directly in the root object, a `CEofException` that NCBI's
//! stack passes on; the `std::exception`s of a reserve; and LOSAT's refusals of what its readers do
//! not take.

use std::sync::Arc;

use super::read_xml::{XmlInput, XmlStyle, MISSING_VALUE};
use super::table::named;
use super::typed::NestLevel;
use super::Encoding;
use super::{resolved, EnumValue, Kind, Member, Storage, Value, DELAYED};
use crate::ncbi_exception::{NcbiException, Severity, ThrowSite};
use crate::report::serial::asn_ber_reader::BerReader;
use crate::report::serial::asn_input::{
    throw_error, utf8_tag_message, EnumItems, Fail, Input, Items, Names, StringKind, StringPost,
    TextInput, Utf8TagOnce, R,
};
use crate::report::serial::asn_text_reader::{
    AsnSource, OtherPointer, PointerType, ReplacedSink, SliceSource,
};
use crate::report::serial::encoder::{object_stack_trace, ReplacedChar, StackStep, StreamPosition};
use crate::report::serial::object_frame::{
    frame_info, frame_name, update_delayed_buffer_frame_end, FrameKind, CLASS_NOT_FOUND,
    EXPECTED_MEMBER, GET_REGISTERED_OBJECT, HANDLE_EOF, READ_INT2, READ_POINTER_FRAME_END,
    READ_POINTER_INCOMPATIBLE, SKIP_FILE_HEADER, SKIP_POINTER_FRAME_END,
};
use crate::seqid::ParsedSeqId;

/// The text of the byte block's post ([`Post::UnendedByteBlock`]).
// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1554-1565
const UNENDED_BYTE_BLOCK: &str = "unended byte block";

/// A message that NCBI's reader posts while it reads, in the order posted.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Post {
    /// `ReplaceVisibleChar`'s post (803.7) of a byte read as `#`.
    BadChar(ReplacedChar),
    /// The error that a class's `PostRead` posts with its text (`CVariation_ref::PostRead`).
    Error(&'static str),
    /// The warning (803.10, once per run: `asn_input::Utf8TagOnce`) of a UTF8String tag for the
    /// VisibleString member at the stack trace (binary; `asn_input::utf8_tag_message`).
    Utf8Tag(String),
    /// The error post 803.4 of a byte block that a `std::exception` left with the stream in a
    /// good state (`TypedReader::octets`).
    UnendedByteBlock,
}

impl Post {
    /// The line that an application of NCBI posts on its standard error, with its diagnostic
    /// prefix `program` (the program's name in lower case, if it has one): the one owner of each
    /// post's text (`ReplacedChar::post`, `ncbi_exception::error_post_line`).
    pub(crate) fn line(&self, program: Option<&str>) -> Vec<u8> {
        match self {
            Post::BadChar(replaced) => replaced.post(program),
            Post::Error(text) => {
                crate::ncbi_exception::error_post_line(None, program, text.as_bytes())
            }
            Post::Utf8Tag(trace) => crate::ncbi_exception::post_line(
                Severity::Warning,
                Some("803.10"),
                program,
                utf8_tag_message(trace).as_bytes(),
            ),
            Post::UnendedByteBlock => crate::ncbi_exception::post_line(
                Severity::Error,
                Some("803.4"),
                program,
                UNENDED_BYTE_BLOCK.as_bytes(),
            ),
        }
    }

    /// The post's severity: a warning for the UTF8String tag, an error for the others.
    pub(crate) fn severity(&self) -> Severity {
        match self {
            Post::Utf8Tag(_) => Severity::Warning,
            Post::BadChar(_) | Post::Error(_) | Post::UnendedByteBlock => Severity::Error,
        }
    }
}

/// Where a reader's posts go when they are made, in order: NCBI posts each message
/// (`ERR_POST_X`) while it reads, so a sink that writes it (rpsbproc's report) holds none of
/// them; a list (`Vec<Post>`) keeps them for a caller that writes them after the object.
pub(crate) trait PostSink {
    fn post(&mut self, post: Post);
}

impl PostSink for Vec<Post> {
    fn post(&mut self, post: Post) {
        self.push(post);
    }
}

impl<T: PostSink + ?Sized> PostSink for &mut T {
    fn post(&mut self, post: Post) {
        (**self).post(post);
    }
}

/// A hand grammar's string posts where the reader's other posts go.
impl<P: PostSink + ?Sized> ReplacedSink for P {
    fn replaced(&mut self, replaced: ReplacedChar) {
        self.post(Post::BadChar(replaced));
    }
}

/// Why NCBI's reader stops: the class of what it throws.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum ReadError {
    /// A `CSerialException`, with the frames it left (`AddFrameInfo`). NCBI's callers of the
    /// PSSM reader print their own line for it.
    Serial(NcbiException),
    /// Another `CException` that leaves the reader (`CUtilException`, `CStringException`), with
    /// the lines of NCBI's object stack.
    Exception(NcbiException),
    /// A `CEofException` that leaves the reader: the input ends directly in the root object.
    Eof,
    /// A `std::exception` that leaves the reader (its `what()`): `std::length_error` of a reserve
    /// hook (`hooks::pre_read_member`) or of the reserve of a string or byte block.
    Std(&'static str),
    /// `std::bad_alloc` of a string or byte block whose length passes every allocation
    /// (`asn_input::reserve`).
    OutOfMemory,
    /// What LOSAT's readers do not take (LOSAT's own limit, not an NCBI error): the caller refuses
    /// the input with this text.
    Unsupported(String),
}

impl From<Fail> for ReadError {
    fn from(fail: Fail) -> Self {
        match fail {
            Fail::Eof => ReadError::Eof,
            Fail::Serial(e) => ReadError::Serial(e.exception()),
            Fail::Exception(e) => ReadError::Exception(*e),
            Fail::OutOfMemory => ReadError::OutOfMemory,
            Fail::Std(what) => ReadError::Std(what),
            Fail::Unsupported(what) => ReadError::Unsupported(what.0),
        }
    }
}

/// What the reader read, and the messages it posted before it stopped or finished.
pub(crate) type Read<T> = (std::result::Result<T, ReadError>, Vec<Post>);

impl Items for [Member] {
    fn count(&self) -> usize {
        self.len()
    }

    fn name(&self, index: usize) -> &'static str {
        self[index].name()
    }

    #[inline(always)]
    fn is_named(&self, index: usize, id: &[u8]) -> bool {
        self[index].name.is(id)
    }
}

/// The named values of an ENUMERATED (`integer` false) or an INTEGER with named values.
struct EnumType {
    integer: bool,
    values: &'static [EnumValue],
}

impl EnumItems for EnumType {
    fn integer(&self) -> bool {
        self.integer
    }

    fn value_of(&self, name: &[u8]) -> Option<i32> {
        self.values
            .iter()
            .find(|value| value.is_named(name))
            .map(|value| value.value)
    }

    fn has_value(&self, value: i32) -> bool {
        self.values.iter().any(|named| named.value == value)
    }

    fn type_name(&self) -> &'static str {
        super::read_xml::enum_type_name(self.values)
    }
}

/// The type of a frame that names none (a member, variant or element frame, and an array frame,
/// whose container type is anonymous: `Frame::type_name`).
pub(crate) const NO_TYPE: u16 = u16::MAX;

/// A frame of NCBI's object stack (`CObjectStackFrame`), as the reader keeps it on its stack.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Frame {
    kind: FrameKind,
    /// Whether the frame belongs to a skip function (`SkipClassSequential`, ...).
    skip: bool,
    /// The function whose `END_OBJECT_FRAME` leaves the frame.
    end: FrameEnd,
    /// The type (the table's index) of a named, class or choice frame: the name of its
    /// `Object type= `, and the object whose `HasTypeInfo` NCBI's `GetParentObjectPtr` asks
    /// (`hooks::pre_read_variant`). [`NO_TYPE`] for the other frames.
    ty: u16,
    /// The member or variant (`SetTopMemberId`) of a member or variant frame.
    member: Option<&'static Member>,
    /// An integer of the frame's value that a later read of it asks, once read; it leaves with
    /// the frame. A `Seq-table` class frame's `num-rows` (the object's `GetNum_rows()`, an `int`:
    /// the member's Int4 storage; `hooks::pre_read_variant`), and, in a BLAST archive read that
    /// keeps no values, what the reading of a subject row's positions reads that such a read
    /// holds nowhere else: a Dense-seg's, Dense-diag's or Std-seg's class frame's `dim` (Int4
    /// storage, `TypedReader::hold_dim`) and a Std-seg's member frame's count of its locations
    /// read (`TypedReader::count_place`).
    held: Option<i32>,
}

impl Frame {
    /// Whether the frame is a class or a choice frame (`eFrameClass`, `eFrameChoice`).
    pub(super) fn is_class_or_choice(&self) -> bool {
        matches!(self.kind, FrameKind::Class | FrameKind::Choice)
    }

    /// The type of a class or choice frame.
    pub(super) fn ty(&self) -> Option<u16> {
        match self.kind {
            FrameKind::Class | FrameKind::Choice => Some(self.ty),
            _ => None,
        }
    }

    /// A `Seq-table` class frame's `num-rows`, once read (`held`).
    pub(super) fn num_rows(&self) -> Option<i32> {
        self.held
    }

    /// The type the frame names (`Object type= `): the named, class and choice frames' type, the
    /// anonymous container type of an array frame (an implicit class such as `Seq-descr` has no
    /// frame of its own, `ReadImplicitMember`, classinfo.cpp:289-306: `Object type= ` names
    /// nothing, c07 of SURVEY_D3).
    fn type_name(&self) -> Option<&'static str> {
        match self.kind {
            FrameKind::Array => Some(""),
            FrameKind::Named | FrameKind::NamedType | FrameKind::Class | FrameKind::Choice => {
                Some(super::type_info(self.ty).name())
            }
            FrameKind::ClassMember | FrameKind::ChoiceVariant | FrameKind::ArrayElement => None,
        }
    }

    /// The member's or variant's name of a member or variant frame.
    fn member_name(&self) -> Option<&'static str> {
        self.member.map(Member::name)
    }

    /// `GetFrameInfo()` (`object_frame::frame_info`).
    fn info(&self) -> String {
        frame_info(self.kind, self.type_name(), self.member_name())
    }

    /// The source file, line and function (`None` where NCBI's report names none) of the
    /// `END_OBJECT_FRAME` that leaves this frame in the stream `I` (`Input::frame_site`:
    /// `object_frame::text_frame_site` for the text and binary streams; `READ_POINTER_FRAME_END`,
    /// `SKIP_POINTER_FRAME_END`, `object_frame::update_delayed_buffer_frame_end`). The binary
    /// stream's primitives throw no `CException` but a `CSerialException` (and the end of the
    /// input), so only the text and XML streams' frames are ever named by their lines.
    fn site<I: Input>(&self) -> (&'static str, u32, Option<&'static str>) {
        let (file, line, function) = match (self.end, self.skip) {
            (FrameEnd::Pointer, false) => READ_POINTER_FRAME_END,
            (FrameEnd::Pointer, true) => SKIP_POINTER_FRAME_END,
            (FrameEnd::UpdateDelayedBuffer, _) => {
                let (file, line) = update_delayed_buffer_frame_end(self.kind);
                return (file, line, None);
            }
            (FrameEnd::Stream, skip) => I::frame_site(self.kind, skip),
        };
        (file, line, Some(function))
    }
}

/// The function whose `END_OBJECT_FRAME` leaves a frame (`Frame::site`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FrameEnd {
    /// The stream's function that pushed it (`Input::frame_site`).
    Stream,
    /// The named frame of `ReadPointer` (or `SkipPointer`) around a value of the type that
    /// `:Type` names.
    Pointer,
    /// The class and member frames of `CMemberInfo::UpdateDelayedBuffer` around the read of a
    /// delayed member (`read_delayed`).
    UpdateDelayedBuffer,
}

/// Reads the ASN.1 text document at the start of `text` as the root type `root` (an object of
/// `CObjectIStream::Read`: its file header, then the value; what follows it is not read), with
/// the messages posted.
pub(crate) fn read_document(text: &[u8], root: u16, names: Names) -> Read<Value> {
    ObjectStream::text(SliceSource::new(text), names).read_object(root)
}

/// [`read_document`] of the ASN.1 binary object at the start of `bytes` (the stream read as `MSerial_AsnBinary`
/// into the object: no file header).
pub(crate) fn read_ber_document(bytes: &[u8], root: u16, names: Names) -> Read<Value> {
    ObjectStream::binary(SliceSource::new(bytes), names).read_object(root)
}

/// [`read_document`] of the ASN.1 binary value of the type `ty` at the start of `bytes` (no file
/// header), as the tests make the value of a delayed member read from binary.
#[cfg(test)]
pub(super) fn read_ber_value(bytes: &[u8], ty: u16) -> Read<Value> {
    ObjectStream::binary(SliceSource::new(bytes), Names::DELAYED).read_object(ty)
}

// NCBI reference (598d8ae6): c++/src/serial/delaybuf.cpp:63-84
// NCBI reference (598d8ae6): c++/src/serial/member.cpp:489-499
/// The value of the delayed member `member` of the SEQUENCE `class` from the bytes that the
/// reader kept of it in `encoding` (`Value::Delayed`), as NCBI's `CDelayBuffer::Update` reads
/// them before a stream of another format writes the member (`write`): a new stream of that
/// format over the bytes (its line or byte count starts at them), under a class frame of `class`
/// and a member frame of `member` (`UpdateDelayedBuffer`), with what it posts. It reads without
/// the program's registry of classes ([`NoClasses`]): a value of another type in the bytes
/// (`:Name`), which the first read skipped where the registry found its class, is refused here,
/// where NCBI reads it with its registry and fails with `incompatible member type` (both end the
/// run; LOSAT's text is its refusal).
pub(super) fn read_delayed(
    encoding: Encoding,
    bytes: &[u8],
    class: u16,
    member: &'static Member,
) -> Read<Value> {
    let src = SliceSource::new(bytes);
    match encoding {
        Encoding::Text => update(TextInput::new(src, Names::DELAYED), class, member),
        Encoding::Binary => update(BerReader::new(src, Names::DELAYED), class, member),
        Encoding::Xml => update(
            XmlInput::new(src, XmlStyle::Asn, Names::DELAYED),
            class,
            member,
        ),
    }
}

/// [`read_delayed`] of the stream `inp`.
fn update<I: Input>(inp: I, class: u16, member: &'static Member) -> Read<Value> {
    let mut reader: TypedReader<I> = TypedReader::new(inp, Names::DELAYED, Vec::new(), NoClasses);
    // The read that kept the bytes met their UTF8String tags (and posted for the first).
    reader.utf8_once = Utf8TagOnce::POSTED;
    reader.start_object();
    let value = reader.delayed_member(class, member);
    reader.inp.drain_posts(&mut reader.posts);
    (value.map_err(ReadError::from), reader.posts)
}

/// What the reader saw of the Seq-ids that it kept in an object (`ObjectStream::seq_ids_read`): a
/// reader of the object that looks for a Seq-id of one kind among those of a part of it asks this
/// first, and walks that part only where the object holds one of that kind. Its one producer is
/// the reader of the Seq-id (`seq_id::read_seq_id_into`, in the alternatives of that kind alone,
/// `TypedReader::note_pir_or_prf` and `note_giim`, so that another Seq-id costs nothing), which
/// reads every Seq-id
/// value of the object: an object read in another way, or made, has [`SeqIdsRead::ANY`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SeqIdsRead {
    /// Whether a Seq-id kept is a `pir` or `prf` Seq-id (`ParsedSeqId::Pir`, `ParsedSeqId::Prf`).
    pir_or_prf: bool,
    /// Whether a Seq-id kept is a `giim` Seq-id (`ParsedSeqId::Giim`).
    giim: bool,
}

impl SeqIdsRead {
    /// The fact of an object whose Seq-ids no reader saw: any kind may be there.
    pub(crate) const ANY: SeqIdsRead = SeqIdsRead {
        pir_or_prf: true,
        giim: true,
    };
    /// The fact of an object without Seq-ids, before its first one is read.
    const NONE: SeqIdsRead = SeqIdsRead {
        pir_or_prf: false,
        giim: false,
    };

    /// Whether a Seq-id of the object can be a `pir` or `prf` Seq-id: when not, none is (a lookup
    /// of the object's ids that only such an id makes, `seqid::relation::asks_name_blockers`,
    /// needs no walk of them).
    pub(crate) fn pir_or_prf(self) -> bool {
        self.pir_or_prf
    }

    /// Whether a Seq-id of the object can be a `giim` Seq-id: when not, none is, and the object
    /// leaves no handle in NCBI's tree of them (`seqid::mask_handle::GiimTree`).
    pub(crate) fn giim(self) -> bool {
        self.giim
    }
}

/// Objects one after another from one input (`ObjectStream::read_object`), each read by a new
/// state of NCBI's stream at the byte after the last one the object before it took (NCBI gives the
/// bytes its stream did not use back when an object ends, `CIStreamBuffer::Close`,
/// strbuffer.cpp:125-139): its line count or its byte count and data limits start again, and its
/// frames and posts are its own. Its posts go to `P` as they are made (`PostSink`): a list that
/// each read hands back with the object, by default.
pub(crate) struct ObjectStream<I: Input, P: PostSink = Vec<Post>, C: Classes = NoClasses> {
    reader: TypedReader<I, P, C>,
    /// A read failed: NCBI's stream has its fail flags set, and its `EndOfData` is true from
    /// then on.
    failed: bool,
}

impl<S: AsnSource> ObjectStream<TextInput<S>> {
    /// Objects in ASN.1 text from `src`, which LOSAT's messages call by `names`.
    pub(crate) fn text(src: S, names: Names) -> Self {
        ObjectStream::text_posting(src, names, Vec::new(), NoClasses)
    }
}

impl<S: AsnSource, C: Classes> ObjectStream<TextInput<S>, Vec<Post>, C> {
    /// [`text`](ObjectStream::text) in a program that keeps NCBI's registry of classes in
    /// `classes` (`Built`).
    pub(crate) fn text_with(src: S, names: Names, classes: C) -> Self {
        ObjectStream::text_posting(src, names, Vec::new(), classes)
    }
}

impl<S: AsnSource, P: PostSink, C: Classes> ObjectStream<TextInput<S>, P, C> {
    /// [`text_with`](ObjectStream::text_with) with the posts given to `posts` as they are made.
    pub(crate) fn text_posting(src: S, names: Names, posts: P, classes: C) -> Self {
        ObjectStream {
            reader: TypedReader::new(TextInput::new(src, names), names, posts, classes),
            failed: false,
        }
    }

    /// Skips raw ASCII whitespace (` `, `\t`, `\n`, `\r`) before the next object and peeks its
    /// first byte (`CSeqEntrySource` constructor, makeblastdb.cpp:443-455).
    pub(crate) fn skip_raw_spaces_and_peek(&mut self) -> Option<u8> {
        self.reader.inp.skip_raw_spaces_and_peek()
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1133-1221
    /// `ReadPointer` of an empty `CRef<>` to a value of the type `declared`, inside an object that
    /// a hand grammar reads over the same input (`rpsbproc::archive`): false for `NULL`, true for
    /// a value of `declared`, written as it is or after `:` and the name of `declared`, which the
    /// hand grammar reads. The other forms are the typed reader's (`TypedReader::begin_pointer`),
    /// below the object's root `root` and the steps to the pointer (`steps`, made only for
    /// them, `read_typed_member`): `@n` is NCBI's error, and a value of another type is read as
    /// NCBI reads it, or refused (`TypedReader::other_type`).
    /// The value itself, the form of nearly every pointer, is told by the byte that its reader
    /// checks first anyway (`TextInput::pointer_is_value`); the other forms are read apart.
    #[inline]
    pub(crate) fn pointer(
        &mut self,
        declared: u16,
        root: u16,
        steps: impl FnOnce() -> Vec<StackStep<'static>>,
    ) -> std::result::Result<bool, ReadError> {
        match self.reader.inp.pointer_is_value() {
            Ok(true) => Ok(true),
            Ok(false) => self.pointer_forms(declared, root, steps),
            Err(fail) => Err(ReadError::from(fail)),
        }
    }

    /// [`pointer`](Self::pointer) at a byte that may start `NULL`, `@n` or `:Type`
    /// (`ReadPointerType`).
    #[cold]
    #[inline(never)]
    fn pointer_forms(
        &mut self,
        declared: u16,
        root: u16,
        steps: impl FnOnce() -> Vec<StackStep<'static>>,
    ) -> std::result::Result<bool, ReadError> {
        match self.reader.inp.read_pointer_type() {
            Ok(PointerType::Null) => Ok(false),
            Ok(PointerType::This) => Ok(true),
            Ok(kind) => self.other_pointer(kind, declared, root, steps()),
            Err(fail) => Err(ReadError::from(fail)),
        }
    }

    /// [`pointer`](Self::pointer) of `@n` or `:Type`. The named frame of `:declared` ends at once:
    /// the hand grammar reads the value (its posts name no named frame, `stack_trace`), and the
    /// text stream's `ReadOtherPointerEnd` reads nothing.
    #[cold]
    #[inline(never)]
    fn other_pointer(
        &mut self,
        kind: PointerType,
        declared: u16,
        root: u16,
        steps: Vec<StackStep<'static>>,
    ) -> std::result::Result<bool, ReadError> {
        self.read_typed_member(root, steps, |r| {
            match r.begin_other_pointer(kind, declared, false)? {
                Pointee::Null => Ok(false),
                Pointee::This => Ok(true),
                Pointee::Other => r.pop(Ok(true)),
            }
        })
    }

    /// `:name` where a value of the type `declared` belongs, met by a hand grammar that has taken
    /// the name (`asn_text_reader::OtherPointer`): read on by the typed reader below `root` and
    /// the pointer's steps (`TypedReader::registered_other`), which ends with NCBI's error, or
    /// LOSAT's refusal where the reader keeps no registry (`TypedReader::other_type`).
    #[cold]
    #[inline(never)]
    pub(crate) fn other_type(&mut self, root: u16, other: OtherPointer) -> ReadError {
        let OtherPointer {
            name,
            declared,
            steps,
        } = other;
        let read = self.read_typed_member(root, steps, |r| {
            if C::KEPT {
                return r.registered_other(&name, false).map(drop);
            }
            Err::<(), _>(r.other_type(&name, super::type_info(declared).name()))
        });
        read.expect_err("a value of another type fails")
    }
}

impl<S: AsnSource> ObjectStream<BerReader<S>> {
    /// Objects in ASN.1 binary from `src`, which LOSAT's messages call by `names`.
    pub(crate) fn binary(src: S, names: Names) -> Self {
        ObjectStream::binary_with(src, names, NoClasses)
    }
}

impl<S: AsnSource, C: Classes> ObjectStream<BerReader<S>, Vec<Post>, C> {
    /// [`binary`](ObjectStream::binary) in a program that keeps NCBI's registry of classes in
    /// `classes` (`Built`).
    pub(crate) fn binary_with(src: S, names: Names, classes: C) -> Self {
        ObjectStream {
            reader: TypedReader::new(BerReader::new(src, names), names, Vec::new(), classes),
            failed: false,
        }
    }

    /// Skips raw ASCII whitespace (` `, `\t`, `\n`, `\r`) before the next object and peeks its
    /// first byte (`CSeqEntrySource` constructor, makeblastdb.cpp:443-455).
    pub(crate) fn skip_raw_spaces_and_peek(&mut self) -> Option<u8> {
        self.reader.inp.skip_raw_spaces_and_peek()
    }
}

impl<S: AsnSource, C: Classes> ObjectStream<XmlInput<S>, Vec<Post>, C> {
    /// Objects in NCBI's XML of the `style` from `src`, which LOSAT's messages call by `names`,
    /// with the program's registry of classes in `classes` (`Built`).
    pub(crate) fn xml_with(src: S, style: XmlStyle, names: Names, classes: C) -> Self {
        ObjectStream {
            reader: TypedReader::new(XmlInput::new(src, style, names), names, Vec::new(), classes),
            failed: false,
        }
    }
}

impl<I: Input, C: Classes> ObjectStream<I, Vec<Post>, C> {
    /// The next object, as the root type `root`, with the messages posted while it was read.
    pub(crate) fn read_object(&mut self, root: u16) -> Read<Value> {
        let reader = &mut self.reader;
        reader.start_object();
        let value = reader.document(root, |r| r.read_value(root, false));
        reader.inp.drain_posts(&mut reader.posts);
        self.failed |= value.is_err();
        (
            value.map_err(ReadError::from),
            std::mem::take(&mut reader.posts),
        )
    }

    /// The next object, as the root type `root`, read by a typed reader (`read`, on the reader's
    /// frames: `super::typed`), with the messages posted while it was read.
    pub(crate) fn read_typed<T>(
        &mut self,
        root: u16,
        read: impl FnOnce(&mut TypedReader<I, Vec<Post>, C>) -> R<T>,
    ) -> Read<T> {
        let reader = &mut self.reader;
        reader.start_object();
        let value = reader.document(root, read).map_err(ReadError::from);
        reader.inp.drain_posts(&mut reader.posts);
        self.failed |= value.is_err();
        (value, std::mem::take(&mut reader.posts))
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:588-597
    /// `EndOfData()`: whether no object follows (`Input::end_of_data`), which a reader of objects
    /// one after another asks before each (a binary object that is not a SEQUENCE ends inside its
    /// frames, where the end of the input is NCBI's `CSerialException`). True after a failed
    /// read, whose fail flags NCBI's stream keeps.
    pub(crate) fn end_of_data(&mut self) -> bool {
        self.failed || self.reader.inp.end_of_data()
    }

    /// Whether the last object read (`read_object`) may hold an element of a list of `CRef<>`s
    /// stated as `NULL`: when false, `view::V::holds_null_element` is false for every part of it,
    /// which a caller need not walk.
    pub(crate) fn null_element_read(&self) -> bool {
        self.reader.null_element
    }

    /// What the reader saw of the Seq-ids kept in the last object read (`read_object`).
    pub(crate) fn seq_ids_read(&self) -> SeqIdsRead {
        self.reader.seq_ids
    }

    /// Enables single-pass detection of `AutodefOptions` `User-object` descriptors inside
    /// `CSeq_descr::PostRead` for subsequent [`read_object`](Self::read_object) calls.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
    pub(crate) fn track_autodef(&mut self) {
        self.reader.track_autodef = true;
    }

    /// Whether the last object read (`read_object`) held an `AutodefOptions` `User-object` inside
    /// any `Seq-descr` (populated only when [`track_autodef`](Self::track_autodef) was enabled).
    pub(crate) fn saw_autodef(&self) -> bool {
        self.reader.saw_autodef
    }

    /// The primitives of the stream after the objects read (`stream`: the text after them goes
    /// back to the caller).
    pub(crate) fn into_input(self) -> I {
        self.reader.inp
    }
}

impl<I: Input, P: PostSink, C: Classes> ObjectStream<I, P, C> {
    /// One value of the type `ty` at the stream's position, inside an object that a hand grammar
    /// reads over the same input (rpsbproc's archive reader, `rpsbproc::archive`), which does not
    /// use it. NCBI reads the whole object with its typed reader; the value is read as that
    /// reader reads it, below the object's named frame (`root`, its type) and the member
    /// and element frames of `steps`, which its posts' stack traces name (`TypedReader::outer`),
    /// and is not kept (`TypedReader::keep`: only the values that a hook reads are). The frames
    /// of the classes and containers around it (which show in no trace) are not there: a failure
    /// that leaves the value ends the object, whose reader only asks whether it is LOSAT's
    /// refusal (`ReadError::Unsupported`).
    pub(crate) fn read_value(
        &mut self,
        ty: u16,
        root: u16,
        steps: Vec<StackStep<'static>>,
    ) -> std::result::Result<(), ReadError> {
        self.read_typed_member(root, steps, |r| r.read_value(ty, false).map(drop))
    }

    /// [`read_value`](Self::read_value) of a value that the hand grammar uses: kept
    /// (`TypedReader::keep`) and returned.
    pub(crate) fn read_kept_value(
        &mut self,
        ty: u16,
        root: u16,
        steps: Vec<StackStep<'static>>,
    ) -> std::result::Result<Value, ReadError> {
        self.read_typed_member(root, steps, |r| {
            r.keep = true;
            r.read_value(ty, false)
        })
    }

    /// One value at the stream's position, inside an object that a hand grammar reads over the
    /// same input (`rpsbproc::archive`), read by a typed reader (`read`, on the reader's frames:
    /// `super::typed`) below `root` and `steps` (`TypedReader::outer`). Values that `read` hands
    /// to `TypedReader::value` are not kept (`TypedReader::keep = false`, as in
    /// [`read_value`](Self::read_value)); strings that `read` asks to keep
    /// (`TypedReader::text_kept`) are returned.
    pub(crate) fn read_typed_member<T>(
        &mut self,
        root: u16,
        steps: Vec<StackStep<'static>>,
        read: impl FnOnce(&mut TypedReader<I, P, C>) -> R<T>,
    ) -> std::result::Result<T, ReadError> {
        let reader = &mut self.reader;
        reader.frames.clear();
        reader.open.clear();
        reader.outer = Some((root, steps));
        reader.keep = false;
        let value = read(reader);
        reader.inp.drain_posts(&mut reader.posts);
        reader.recent_ids = [None, None];
        reader.keep = true;
        reader.outer = None;
        value.map_err(ReadError::from)
    }

    /// Where the posts go.
    pub(crate) fn posts(&mut self) -> &mut P {
        &mut self.reader.posts
    }

    /// The primitives of the stream, where the posts go and NCBI's registry of classes that the
    /// reader keeps (`Built`), for a hand grammar that reads around `read_value` and posts and
    /// asks for types as the reader does.
    pub(crate) fn hand_parts(&mut self) -> (&mut I, &mut P, &mut C) {
        let reader = &mut self.reader;
        (&mut reader.inp, &mut reader.posts, &mut reader.built)
    }

    /// NCBI's registry of classes that the reader keeps (`Built`), which the program's other
    /// streams go on with (one registry per process).
    pub(crate) fn into_classes(self) -> C {
        self.reader.built
    }

    /// NCBI's registry of classes that the reader keeps, for the program's other readers while
    /// the stream is open.
    pub(crate) fn classes_mut(&mut self) -> &mut C {
        &mut self.reader.built
    }

    /// The primitives of the stream (where it stands: `Input::position`, the bytes it holds).
    pub(crate) fn input(&self) -> &I {
        &self.reader.inp
    }

    /// The primitives of the stream, for the hand grammar that reads around `read_value` (and
    /// tests, which change how its source is read).
    pub(crate) fn input_mut(&mut self) -> &mut I {
        &mut self.reader.inp
    }
}

/// The object stack of one `CObjectIStream` over the primitives `I`: its frames, what it posted,
/// and the values the generic reader is reading.
pub(crate) struct TypedReader<I: Input, P: PostSink = Vec<Post>, C: Classes = NoClasses> {
    pub(super) inp: I,
    frames: Vec<Frame>,
    /// Where the posts go when they are made (`PostSink`).
    posts: P,
    /// Whether the values read are kept: not in a value that a hand grammar does not use
    /// (`ObjectStream::read_value`), except those that a hook reads (`hooks::reads_its_value`),
    /// which are read whole. A value that is not kept is still read as NCBI reads it: its posts,
    /// its errors and its frames are the same; in a BLAST archive its frames hold what the reading
    /// of a subject row's positions reads (`hold_dim`, `count_place`).
    keep: bool,
    /// The bytes of the string being read where the values are not kept (`string`).
    unkept: Vec<u8>,
    /// The object around a value that a hand grammar reads (`ObjectStream::read_value`): its
    /// root type and the steps to the value, which come before the frames in a stack trace
    /// (`stack_trace`).
    outer: Option<(u16, Vec<StackStep<'static>>)>,
    /// The values being read, outermost first (`Open`): NCBI's recursion of `ReadObject` as a list
    /// on the heap, so that a value nested to any depth is read in LOSAT's own stack.
    open: Vec<Open>,
    /// Whether the object being read keeps an element of a list of `CRef<>`s as `Value::Null` (an
    /// element stated as `NULL`, `next_element`): when not, no part of it holds one
    /// (`view::V::holds_null_element` is false for each, `ObjectStream::null_element_read`).
    null_element: bool,
    /// What the reader saw of the Seq-ids kept in the object being read (`note_pir_or_prf`,
    /// `ObjectStream::seq_ids_read`).
    seq_ids: SeqIdsRead,
    /// Whether `CSeq_descr::PostRead` notes any `AutodefOptions` `User-object` in the object being
    /// read (`ObjectStream::track_autodef` / `ObjectStream::saw_autodef`).
    track_autodef: bool,
    saw_autodef: bool,
    /// Whether the warning of a UTF8String tag was posted (`Utf8TagOnce`; one stream is all a
    /// run of LOSAT reads with it).
    utf8_once: Utf8TagOnce,
    /// What LOSAT's messages call the document, the reader and NCBI's part that allocates.
    names: Names,
    /// The root type of the document being read (`document`; `NO_TYPE` outside a document read):
    /// a subject row reads a position past NCBI's storage only below a BLAST archive's root
    /// (`hold_dim`, `count_place`, `position_past`, `read_integer`).
    root: u16,
    /// The levels of the nest that `typed::nest` reads, outermost first: NCBI's recursion of
    /// `ReadChoiceSimple` and `ReadContainer` as a list on the heap (`NestLevel`).
    pub(super) nest: Vec<NestLevel>,
    /// The members read of the SEQUENCEs being read (`Open::Sequence`), innermost last, and the
    /// elements read of the lists being read (`Open::List`): a value's own are moved into a list
    /// of their number when it ends, so that a value read holds no spare room (a list grown one
    /// by one keeps up to half of it spare: the Std-segs of a tblastx archive held 30 % more than
    /// NCBI's objects; line RG-F3, item M-F3).
    held_members: Vec<(u16, Value)>,
    held_elements: Vec<Value>,
    /// The last two Seq-ids kept in the object being read, the newest first (`shared_id`).
    recent_ids: [Option<Arc<ParsedSeqId>>; 2],
    /// The classes that NCBI's process has built so far (`Built`), where the program keeps them
    /// (`Classes`).
    built: C,
}

/// Whether a program's reader keeps NCBI's registry of classes ([`Built`]) or none
/// ([`NoClasses`]), as a type of the reader, so that a reader that keeps none does no work for it
/// per value read. A program keeps it where what NCBI does with a value of another type than the
/// declared one (`:OtherType`) depends on the classes its process has built, and reads such a
/// value as NCBI does (`TypedReader::registered_other`): rpsbproc, makeblastdb's entries and
/// definition lines, the search strategy of `-import_search_strategy`, the PSSM of `-in_pssm`
/// and blast_formatter's archive. A reader that keeps none (makeprofiledb's, a delayed member
/// read again) refuses such a value (`TypedReader::other_type`), as does the reader of the mask
/// data of makeblastdb's `-mask_data` ([`NotingClasses`]), which notes the classes of what it
/// reads all the same, in a set of its own that the run's registry takes after each of its reads
/// (`MaskFileReader::noting`, [`Built::note_set`]). The classes that a program's streams note
/// reach one registry, as NCBI's registry is its process's: a stream that keeps it notes them in
/// it (`&mut Built` is the registry of a stream that the program goes on with), the mask data's
/// stream through its set.
pub(crate) trait Classes {
    /// Whether the registry is kept.
    const KEPT: bool;
    /// [`Built::resolve`].
    fn resolve(&mut self, ty: u16);
    /// [`Built::value`].
    fn value(&mut self, ty: u16);
    /// [`Built::missing`].
    fn missing(&mut self, member: &Member);
    /// [`Built::class_named`].
    fn class_named(&self, name: &[u8]) -> Option<u16>;
    /// [`Built::ask_unsure`].
    fn ask_unsure(&mut self, _name: &[u8]) {}
}

/// The registry of a reader that keeps none ([`Classes`]).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct NoClasses;

impl Classes for NoClasses {
    const KEPT: bool = false;
    #[inline(always)]
    fn resolve(&mut self, _: u16) {}
    #[inline(always)]
    fn value(&mut self, _: u16) {}
    #[inline(always)]
    fn missing(&mut self, _: &Member) {}
    fn class_named(&self, _: &[u8]) -> Option<u16> {
        None
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1292-1294
/// The registry of the reader of makeblastdb's `-mask_data` files: the classes of the values it
/// reads, noted as [`Built`] notes them, which the run's registry takes after each read
/// ([`noted`](Self::noted), `Built::note_set`: the program's `MaskFileReader::noting`), so that
/// the entries read after the mask data look in them, as NCBI's mask reader builds them in its
/// process's registry before the entries are read. The reader itself looks in no registry: a
/// value of another type than the declared one in the mask data is refused as by a reader that
/// keeps none (`KEPT` false). So the run's registry holds the same classes whenever it is looked
/// in, and the reader keeps only the classes (not `Built::passed`, the hand grammar's).
#[derive(Clone, Debug)]
pub(crate) struct NotingClasses(ClassSet);

impl Default for NotingClasses {
    fn default() -> Self {
        NotingClasses(ClassSet::EMPTY)
    }
}

impl NotingClasses {
    /// The classes noted by the reads so far.
    pub(crate) fn noted(&self) -> &ClassSet {
        &self.0
    }
}

impl Classes for NotingClasses {
    const KEPT: bool = false;
    #[inline(always)]
    fn resolve(&mut self, ty: u16) {
        self.0.insert(super::class(ty));
    }
    #[inline(always)]
    fn value(&mut self, ty: u16) {
        self.0.insert(super::element_class(ty));
    }
    #[inline(always)]
    fn missing(&mut self, member: &Member) {
        if missing_asks_type(member) {
            self.resolve(member.ty);
        }
    }
    fn class_named(&self, _: &[u8]) -> Option<u16> {
        None
    }
}

impl<C: Classes + ?Sized> Classes for &mut C {
    const KEPT: bool = C::KEPT;
    #[inline(always)]
    fn resolve(&mut self, ty: u16) {
        (**self).resolve(ty);
    }
    #[inline(always)]
    fn value(&mut self, ty: u16) {
        (**self).value(ty);
    }
    #[inline(always)]
    fn missing(&mut self, member: &Member) {
        (**self).missing(member);
    }
    fn class_named(&self, name: &[u8]) -> Option<u16> {
        (**self).class_named(name)
    }
    fn ask_unsure(&mut self, name: &[u8]) {
        (**self).ask_unsure(name);
    }
}

impl Classes for Built {
    const KEPT: bool = true;
    #[inline(always)]
    fn resolve(&mut self, ty: u16) {
        Built::resolve(self, ty);
    }
    #[inline(always)]
    fn value(&mut self, ty: u16) {
        Built::value(self, ty);
    }
    #[inline(always)]
    fn missing(&mut self, member: &Member) {
        Built::missing(self, member);
    }
    fn class_named(&self, name: &[u8]) -> Option<u16> {
        Built::class_named(self, name)
    }
    fn ask_unsure(&mut self, name: &[u8]) {
        Built::ask_unsure(self, name);
    }
}

/// NCBI's process-wide registry of classes (`CClassTypeInfoBase::GetClassInfoByName`), in which
/// its `MapType` finds the class of `:name`: the classes whose type information the process has
/// built so far, kept for the stream, as NCBI's registry is its process's. A class (a SEQUENCE, a
/// CHOICE, or a named SEQUENCE OF or SET OF, NCBI's implicit class) is built when its type
/// information is first asked for (`GetTypeInfo`), and so is registered by its name; building it
/// asks for none of its members' types. The reader asks for a type where NCBI's does (`resolve`):
/// each member and variant read or skipped, each absent OPTIONAL `CRef<>` member that a read
/// passes (`missing`), the element of a named list whose value is read or skipped (`value`) and
/// the root of each object. A `CRef<>`'s type information is built on the type it points to
/// (`CRefTypeInfo::GetTypeInfo`), so the member, variant or list element that holds a pointer has
/// built the pointer's type before `ReadPointer` is given it (`GetPointedType`), and reading the
/// pointer builds nothing more. A program that keeps it (`Classes`) starts it with the classes
/// its process has built before it reads its input ([`starting`](Self::starting), the program's
/// `Names::start`): none for rpsbproc, and, measured with NCBI 2.17.0, none for makeblastdb, the
/// search strategy import and blast_formatter, the genetic code singleton's for the PSSM of
/// `-in_pssm`; between two objects, the classes that the program builds at once are noted there
/// ([`note_set`](Self::note_set), [`ClassSet`]: makeblastdb's after each entry and each sequence
/// it adds, blast_formatter's after each archive it formats), and so are the classes that the
/// reader of makeblastdb's mask data noted in a set of its own, after each of its reads
/// ([`NotingClasses`]).
///
/// The hand grammar (`asn_text_reader::Reader`, `rpsbproc::archive`) knows the type of each value
/// it reads where it reads it, so a value notes its own class as its read starts
/// ([`begin`](Self::begin), [`begin_elements`](Self::begin_elements), a constant of the program:
/// no walk of the table per value), where NCBI's reader asks for it as the member, variant or
/// element that holds it is read; a pointer notes its declared type before it reads `:name` (its
/// value's reader notes it before its first byte, where the pointer's other forms start), and a
/// value that the typed reader reads notes its type first ([`ahead`](Self::ahead)), so the
/// registry holds the same classes whenever `:name` looks in it. A debug build also keeps the
/// classes noted where NCBI's reader asks (`shadow`) and checks the two equal wherever the
/// registry is read ([`class_named`](Self::class_named), [`check`](Self::check)).
// NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:132-136
// NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:244-263
// NCBI reference (598d8ae6): c++/include/serial/serialimpl.hpp:287-309
// NCBI reference (598d8ae6): c++/src/serial/classinfo.cpp:100-110
// NCBI reference (598d8ae6): c++/src/serial/member.cpp:700-712
// NCBI reference (598d8ae6): c++/src/serial/member.cpp:904-924
// NCBI reference (598d8ae6): c++/src/serial/member.cpp:1178-1182
// NCBI reference (598d8ae6): c++/src/serial/ptrinfo.cpp:210-227
// NCBI reference (598d8ae6): c++/include/serial/impl/stltypes.hpp:98-108
#[derive(Clone, Debug)]
pub(crate) struct Built {
    /// The classes built (bit `ty` of the table).
    classes: [u64; BUILT_WORDS],
    /// Per SEQUENCE of the table, the first of its trailing members that its reads have passed at
    /// its end, each OPTIONAL and its type asked for ([`missing`](Self::missing)): an end after
    /// it passes nothing new (`asn_text_reader::Reader::next_member`).
    passed: [u8; TYPE_COUNT],
    /// The classes that the process may have built, or not ([`note_unsure`](Self::note_unsure)).
    unsure: ClassSet,
    /// Whether a `:name` asked for one of them while no read had built it
    /// ([`asked_unsure`](Self::asked_unsure)).
    asked_unsure: bool,
    /// The classes noted where NCBI's reader asks for them (debug builds).
    #[cfg(debug_assertions)]
    shadow: [u64; BUILT_WORDS],
}

const TYPE_COUNT: usize = super::table::TYPES.len();

const BUILT_WORDS: usize = TYPE_COUNT.div_ceil(64);

/// The members of each type of the table (`Built::passed` before any end is read).
const MEMBER_COUNTS: [u8; TYPE_COUNT] = {
    let mut counts = [0; TYPE_COUNT];
    let mut ty = 0;
    while ty < TYPE_COUNT {
        let count = super::member_count(ty as u16);
        assert!(count <= u8::MAX as usize);
        counts[ty] = count as u8;
        ty += 1;
    }
    counts
};

impl Default for Built {
    fn default() -> Self {
        Built {
            classes: [0; BUILT_WORDS],
            passed: MEMBER_COUNTS,
            unsure: ClassSet::EMPTY,
            asked_unsure: false,
            #[cfg(debug_assertions)]
            shadow: [0; BUILT_WORDS],
        }
    }
}

/// Bit `class` of `words` ([`NO_TYPE`] sets none).
#[inline(always)]
fn set(words: &mut [u64; BUILT_WORDS], class: u16) {
    let class = usize::from(class);
    if let Some(word) = words.get_mut(class / 64) {
        *word |= 1 << (class % 64);
    }
}

/// Whether a read that passes the absent member `member` asks for its type
/// (`ReadMissingMember`): an OPTIONAL `CRef<>` member is reset to its type's default, which asks
/// for the type; another holds its value in place, untouched.
#[inline(always)]
fn missing_asks_type(member: &Member) -> bool {
    member.optional() && member.is_ref()
}

impl Built {
    /// The registry of a process that has built the classes of the types `start` (`Names::start`)
    /// before it reads its input: each noted as NCBI's reader notes it (`resolve`), so that the
    /// classes noted by a hand grammar and those noted where NCBI's reader asks start equal.
    pub(crate) fn starting(start: &[u16]) -> Self {
        let mut built = Built::default();
        for &ty in start {
            built.resolve(ty);
        }
        built
    }

    fn has(&self, ty: u16) -> bool {
        let ty = usize::from(ty);
        self.classes
            .get(ty / 64)
            .is_some_and(|word| word & (1 << (ty % 64)) != 0)
    }

    /// The class `class` built, where NCBI's reader asks for it.
    #[inline(always)]
    fn note(&mut self, class: u16) {
        set(&mut self.classes, class);
        #[cfg(debug_assertions)]
        set(&mut self.shadow, class);
    }

    /// NCBI's `GetTypeInfo` of the type `ty` (none for [`NO_TYPE`]): the class it is, the class
    /// that its aliases lead to, or the class of the elements of an anonymous list (the list's
    /// type information is built on its element's, as a `CRef<>`'s on the type it points to) is
    /// built; a type of another kind builds no class (`asn_types::class_of`, looked up in
    /// `asn_types::FACTS`).
    pub(crate) fn resolve(&mut self, ty: u16) {
        self.note(super::class(ty));
    }

    // NCBI reference (598d8ae6): c++/src/serial/classinfo.cpp:289-306
    // NCBI reference (598d8ae6): c++/src/serial/classinfo.cpp:428-440
    /// A value of the type `ty` read or skipped: a named list (NCBI's implicit class) reads or
    /// skips its list as the class's one member (`ReadImplicitMember`, `SkipImplicitMember`), whose
    /// type is the list of its elements (`asn_types::element_class_of`).
    pub(crate) fn value(&mut self, ty: u16) {
        self.note(super::element_class(ty));
    }

    /// The member `member` absent where a read passes it (`ReadMissingMember`): its type, if that
    /// asks for it (`missing_asks_type`).
    pub(crate) fn missing(&mut self, member: &Member) {
        if missing_asks_type(member) {
            self.resolve(member.ty);
        }
    }

    /// The class of the registry named `name` (`GetClassInfoByName`).
    pub(crate) fn class_named(&self, name: &[u8]) -> Option<u16> {
        self.check();
        (0..TYPE_COUNT as u16).find(|&ty| {
            let info = super::type_info(ty);
            self.has(ty) && !info.name().is_empty() && info.name().as_bytes() == name
        })
    }

    /// The classes of `set` that the program may have built, or not, between two objects
    /// (blast_formatter after a prefetch that a lookup's throw ended: the definition lines' where
    /// it loaded a database sequence first).
    pub(crate) fn note_unsure(&mut self, set: &ClassSet) {
        self.unsure = self.unsure.union(*set);
    }

    /// The registry holds no class named `name`: noted where it may hold one
    /// ([`note_unsure`](Self::note_unsure)), so that the read's result is not NCBI's for sure.
    fn ask_unsure(&mut self, name: &[u8]) {
        self.asked_unsure |= (0..TYPE_COUNT as u16).any(|ty| {
            self.unsure.0[usize::from(ty) / 64] & (1 << (ty % 64)) != 0
                && super::type_info(ty).name().as_bytes() == name
        });
    }

    /// Whether a read asked for a class that the process may have built, or not
    /// ([`note_unsure`](Self::note_unsure)).
    pub(crate) fn asked_unsure(&self) -> bool {
        self.asked_unsure
    }

    /// The start of a value of the type `TY` that a hand grammar reads: [`resolve`](Self::resolve)
    /// of `TY`, a constant (NCBI's reader asked for it where the value's member, variant or
    /// element was read: `shadow_resolve`).
    #[inline(always)]
    pub(crate) fn begin<const TY: u16>(&mut self) {
        let class = const { super::class_of(TY) };
        if class != NO_TYPE {
            set(&mut self.classes, class);
        }
    }

    /// The elements of a list of the type `TY` that a hand grammar reads, once its `{` is read
    /// (after [`begin`](Self::begin) of `TY`): [`value`](Self::value) of `TY` (`shadow_value`).
    #[inline(always)]
    pub(crate) fn begin_elements<const TY: u16>(&mut self) {
        let class = const { super::element_class_of(TY) };
        if class != NO_TYPE {
            set(&mut self.classes, class);
        }
    }

    /// [`resolve`](Self::resolve) of the type `ty` of a value that the typed reader is given, or
    /// of a pointer's declared type not known before it is read, by the hand grammar at the value
    /// (NCBI's reader asked for it where its member, variant or element was read).
    #[cold]
    #[inline(never)]
    pub(crate) fn ahead(&mut self, ty: u16) {
        set(&mut self.classes, super::class(ty));
    }

    /// The first trailing member of the SEQUENCE `ty` that its reads have passed at its end (0 for
    /// [`NO_TYPE`], whose members are not known).
    #[inline(always)]
    pub(crate) fn passed(&self, ty: u16) -> usize {
        self.passed
            .get(usize::from(ty))
            .map_or(0, |&at| usize::from(at))
    }

    /// The trailing members of the SEQUENCE `ty` from `from` passed at its end.
    pub(crate) fn pass(&mut self, ty: u16, from: usize) {
        if let Some(at) = self.passed.get_mut(usize::from(ty)) {
            *at = (*at).min(from as u8);
        }
    }

    /// [`resolve`](Self::resolve) where NCBI's reader asks for it and the hand grammar notes it
    /// elsewhere (debug builds).
    #[cfg(debug_assertions)]
    pub(crate) fn shadow_resolve(&mut self, ty: u16) {
        set(&mut self.shadow, super::class(ty));
    }

    /// [`value`](Self::value) where NCBI's reader asks for it and the hand grammar notes it
    /// elsewhere (debug builds).
    #[cfg(debug_assertions)]
    pub(crate) fn shadow_value(&mut self, ty: u16) {
        set(&mut self.shadow, super::element_class(ty));
    }

    /// That the classes noted by the hand grammar are those noted where NCBI's reader asks for
    /// them (debug builds; at each `:name` and at the end of each object of the hand grammar).
    #[inline(always)]
    pub(crate) fn check(&self) {
        #[cfg(debug_assertions)]
        assert_eq!(
            self.classes, self.shadow,
            "the classes noted at the values are those that NCBI's reader asks for"
        );
    }

    /// The classes of `set` noted at once between two objects ([`ClassSet`]): those that the
    /// program builds at one of its build points, or those that the reader of makeblastdb's mask
    /// data noted where NCBI's reader asks for them, after each of its reads ([`NotingClasses`],
    /// `MaskFileReader::noting`). Each is noted as NCBI's reader would note it (`resolve`, in
    /// `shadow` too), so that the classes noted by a hand grammar and those noted where NCBI's
    /// reader asks stay equal.
    pub(crate) fn note_set(&mut self, set: &ClassSet) {
        for (word, built) in self.classes.iter_mut().zip(set.0) {
            *word |= built;
        }
        #[cfg(debug_assertions)]
        for (word, built) in self.shadow.iter_mut().zip(set.0) {
            *word |= built;
        }
    }
}

/// Classes of the table that the run's registry takes at once between the objects a program reads
/// ([`Built::note_set`]). Either those that the program builds at a build point of its own, not
/// where a reader asks for them: the classes that NCBI's walk of the types under a root builds
/// ([`walk`](Self::walk)) and those whose type information a part of the program asks for
/// ([`of`](Self::of)). Or those that the reader of makeblastdb's mask data notes where NCBI's
/// reader asks for them, one at a time as it reads ([`insert`](Self::insert), [`NotingClasses`]),
/// which the run's registry takes after each of its reads. The sets of NCBI 2.17.0's registry at
/// the build points, logged at each `class not found`, are `tests/fixtures/asn1/built_sets.tsv`
/// (`built_sets_tests.rs` checks each build point's set against them).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ClassSet([u64; BUILT_WORDS]);

impl ClassSet {
    /// No class (a build point that builds nothing: blast_formatter's error archive; the mask
    /// reader's set before its first read).
    pub(crate) const EMPTY: ClassSet = ClassSet([0; BUILT_WORDS]);

    /// The class `class` added ([`NO_TYPE`] adds none): a class noted by the mask reader
    /// ([`NotingClasses`]).
    #[inline(always)]
    fn insert(&mut self, class: u16) {
        set(&mut self.0, class);
    }

    /// The classes of the types under a Seq-entry: makeblastdb's walk of each entry it reads
    /// (`CSeqEntrySource`, `writedb::asn_source`), the 176 named classes of the table that the walk
    /// reaches, `Seq-entry` among them.
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:465-497
    pub(crate) const SEQ_ENTRY_WALK: ClassSet = ClassSet::walk(named::SEQ_ENTRY);

    /// The classes of the definition lines of a sequence that makeblastdb adds
    /// (`ExtractBioseqDeflines` in `x_EditAndAddBioseq`, `writedb::build_db`), and that
    /// blast_formatter builds where the hits of an object come from a database.
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:469-505
    pub(crate) const DEFLINES: ClassSet =
        ClassSet::of(&[named::BLAST_DEF_LINE_SET, named::BLAST_DEF_LINE]);

    /// The classes of the XML of `-outfmt 5` (`BlastOutput` and the classes it is written with),
    /// built by blast_formatter once it has formatted an object of that format, its hits'
    /// classes aside ([`BLAST_OUTPUT_HITS`](Self::BLAST_OUTPUT_HITS)).
    pub(crate) const BLAST_OUTPUT: ClassSet = ClassSet::of(&[
        named::BLASTOUTPUT,
        named::PARAMETERS,
        named::ITERATION,
        named::STATISTICS,
    ]);

    /// The classes of the hits of the XML of `-outfmt 5`, which its formatter makes for each
    /// subject's Seq-aligns: built once blast_formatter has formatted an object whose results
    /// hold a Seq-align in that format, none for an object without (NCBI 2.17.0's registry after
    /// such an archive, `built_sets.tsv`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:460-470
    pub(crate) const BLAST_OUTPUT_HITS: ClassSet = ClassSet::of(&[named::HIT, named::HSP]);

    /// The classes that blast_formatter has built once it has formatted a search object, whatever
    /// its queries, format and subjects: the genetic code singleton's classes (`Names::PSSM`'s
    /// start), which every `CBlastOptions` makes. Measured with NCBI 2.17.0 after archives whose
    /// queries are a Bioseq-set, a PSSM and a Seq-loc-list, at every format.
    pub(crate) const OPTIONS: ClassSet = ClassSet::of(Names::PSSM.start);

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:199-220
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2096-2111
    /// The classes that blast_formatter builds where the queries of the object it formats are a
    /// Bioseq-set (`CTypeConstIterator<CBioseq>` over its Seq-entry): the walk of a Seq-entry
    /// ([`SEQ_ENTRY_WALK`](Self::SEQ_ENTRY_WALK)), measured with NCBI 2.17.0 after a blastp
    /// archive with hits and one without, a blastn archive and a bl2seq archive (`built_sets.tsv`,
    /// whose 18 classes of the walk that the measure left out the reading of the archive had built
    /// before). A PSSM's queries (`x_BuildQueryFromPssm`) and a Seq-loc-list's walk nothing.
    pub(crate) const BIOSEQ_SET_QUERIES: ClassSet = ClassSet::SEQ_ENTRY_WALK;

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1850-1851
    /// The classes that the pairwise report (`-outfmt` 0 to 4) builds for each alignment it shows
    /// (`CTypeConstIterator<CDense_seg>` over a Seq-align, [`search`](Self::search)).
    pub(crate) const PAIRWISE: ClassSet = ClassSet::search(named::SEQ_ALIGN, named::DENSE_SEG);

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2054-2058
    /// The classes that the query-anchored reports (`-outfmt` 1 to 4) build for their alignments:
    /// `CTypeConstIterator<CSeq_align>` over each Seq-align-set they show, which enters each
    /// Seq-align, and the pairwise report's ([`PAIRWISE`](Self::PAIRWISE)) for each of them.
    pub(crate) const QUERY_ANCHORED: ClassSet =
        ClassSet::search(named::SEQ_ALIGN_SET, named::SEQ_ALIGN)
            .union(ClassSet::search(named::SEQ_ALIGN, named::SEQ_ALIGN))
            .union(ClassSet::PAIRWISE);

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:665-707
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:331-375
    /// The classes that the Seq-annot of `-outfmt` 8, 9 and 12 is written with
    /// (`x_WrapAlignmentInSeqAnnot`: the Seq-annot, its descriptors, and the User-objects of the
    /// search's description), measured with NCBI 2.17.0; written only for a query
    /// with alignments.
    pub(crate) const SEQ_ANNOT: ClassSet = ClassSet::of(&[
        named::SEQ_ANNOT,
        named::ANNOT_DESCR,
        named::ANNOTDESC,
        named::USER_OBJECT,
        named::USER_FIELD,
    ]);

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-82
    /// The class that the SAM report (`-outfmt 17`, `CBlast_SAM_Formatter` of the shared SAM
    /// formatter) builds for the alignments it writes, measured with NCBI 2.17.0.
    pub(crate) const SAM: ClassSet = ClassSet::of(&[named::USER_OBJECT]);

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:432-445
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1067-1130
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:563-572
    /// The classes that the archive (`-outfmt 11`) of an object whose queries are a PSSM builds
    /// where it is written from the queries (`WriteArchive` of their query factory, whose
    /// `GetBioseqSet` makes the Bioseq-set of the queries), with or without hits, measured with
    /// NCBI 2.17.0; none where it is written from the PSSM of the results (`WriteArchive` of a
    /// PSSM, where the task is psiblast: `archive::Formatted::classes`).
    pub(crate) const PSSM_ARCHIVE: ClassSet =
        ClassSet::of(&[named::BIOSEQ_SET, named::DATE, named::DBTAG]);

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:201-209
    /// The class that blast_formatter builds where the queries of the object are a Seq-loc-list,
    /// whose sequences its scope fetches from the database: their data, at every format, with or
    /// without hits, measured with NCBI 2.17.0; their definition lines'
    /// ([`DEFLINES`](Self::DEFLINES)) where the report loads the queries: at every format but
    /// the Seq-annots, and SAM only with hits (`archive::Formatted::loads_queries`).
    pub(crate) const LOCATED_QUERIES: ClassSet = ClassSet::of(&[named::SEQ_DATA]);

    /// The classes that NCBI's `GetTypeInfo` of each type of `types` builds ([`Built::resolve`]).
    pub(crate) const fn of(types: &[u16]) -> ClassSet {
        let mut set = ClassSet::EMPTY;
        let mut at = 0;
        while at < types.len() {
            set = set.with(super::class_of(types[at]));
            at += 1;
        }
        set
    }

    /// The set and the class `class` ([`NO_TYPE`] adds none).
    const fn with(mut self, class: u16) -> ClassSet {
        let class = class as usize;
        if class < TYPE_COUNT {
            self.0[class / 64] |= 1 << (class % 64);
        }
        self
    }

    /// The classes of the set and of `other`.
    pub(crate) const fn union(mut self, other: ClassSet) -> ClassSet {
        let mut word = 0;
        while word < BUILT_WORDS {
            self.0[word] |= other.0[word];
            word += 1;
        }
        self
    }

    /// Whether the set holds the class `class`.
    #[cfg(test)]
    pub(crate) fn contains(&self, class: u16) -> bool {
        let class = usize::from(class);
        class < TYPE_COUNT && self.0[class / 64] & (1 << (class % 64)) != 0
    }

    // NCBI reference (598d8ae6): c++/include/serial/iterator.hpp:540-544
    // NCBI reference (598d8ae6): c++/include/serial/impl/typeinfo.inl:53-58
    // NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:306-372
    // NCBI reference (598d8ae6): c++/src/serial/continfo.cpp:201-205
    // NCBI reference (598d8ae6): c++/src/serial/ptrinfo.cpp:129-133
    /// The classes that NCBI builds when a `CTypeConstIterator` of the type `target` enters a value
    /// of the class `root` (`CanEnter`, `MayContainType`): `CalcMayContainType` builds the type of
    /// each member and variant of a class in order (`GetTypeInfo`) and asks it whether it is
    /// `target` or may contain it (`IsOrMayContainType`: a list asks its element, a pointer or an
    /// alias the type it leads to, a class its own members in turn), until the first that answers
    /// yes, which ends the loop of the class and of each class that asks it, up to `root`. A class
    /// asked again gives the answer it kept (`m_ContainedTypes`); one being asked answers
    /// `recursion`, which is not yes, and a class whose loop ends with a `recursion` keeps no
    /// answer (it is asked again where another member leads to it), `root` aside, which keeps no.
    /// Unlike [`walk`](Self::walk), the members after a yes are not built.
    pub(crate) const fn search(root: u16, target: u16) -> ClassSet {
        // The answers kept: none, being asked, no (a yes ends the search).
        const NONE: u8 = 0;
        const ASKING: u8 = 1;
        const NO: u8 = 2;
        let mut set = ClassSet::EMPTY.with(super::class_of(root));
        let mut kept = [NONE; TYPE_COUNT];
        // The classes being asked, `root` first: each with its next member and whether a member
        // answered `recursion`.
        let mut asking = [(0u16, 0usize, false); TYPE_COUNT];
        asking[0] = (root, 0, false);
        kept[root as usize] = ASKING;
        let mut depth = 1;
        while depth > 0 {
            let (class, at, recursion) = asking[depth - 1];
            if at == item_count(class) {
                depth -= 1;
                kept[class as usize] = if recursion && depth > 0 { NONE } else { NO };
                if depth > 0 {
                    asking[depth - 1].2 |= recursion;
                }
                continue;
            }
            asking[depth - 1].1 = at + 1;
            // The class that the member's type is or leads to (an alias's target, an anonymous
            // list's element; `NO_TYPE` for another type).
            let ty = super::class_of(item(class, at));
            set = set.with(ty);
            if ty == target {
                return set;
            }
            if ty != NO_TYPE {
                match kept[ty as usize] {
                    NONE => {
                        kept[ty as usize] = ASKING;
                        asking[depth] = (ty, 0, false);
                        depth += 1;
                    }
                    ASKING => asking[depth - 1].2 = true,
                    _ => {}
                }
            }
        }
        set
    }

    // NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:355-372
    /// The classes that NCBI builds when a `CTypeIterator` asks whether a value of the type `root`
    /// may contain the type it looks for (`MayContainType`): `CalcMayContainType` asks for the type
    /// of each member and variant, and each of those types is asked in turn, as are the element
    /// of a list and the target of an alias, so that every type reachable from `root` is built:
    /// the class of each (`asn_types::class_of`), `root`'s own among them. Each type is walked
    /// once, in a stack of the table's size. NCBI's loop stops at the first member that may
    /// contain the type looked for ([`search`](Self::search)); every type under a Seq-entry is
    /// built where a Bioseq-set's queries are walked, as measured
    /// ([`BIOSEQ_SET_QUERIES`](Self::BIOSEQ_SET_QUERIES)), the walk's one use in blast_formatter.
    const fn walk(root: u16) -> ClassSet {
        let mut set = ClassSet::EMPTY;
        let mut seen = [false; TYPE_COUNT];
        let mut stack = [0u16; TYPE_COUNT];
        let mut depth = 0;
        push(&mut stack, &mut depth, &mut seen, root);
        while depth > 0 {
            depth -= 1;
            let ty = stack[depth];
            set = set.with(super::class_of(ty));
            match super::table::TYPES[ty as usize].kind {
                Kind::Alias(target) => push(&mut stack, &mut depth, &mut seen, target),
                Kind::List { element, .. } => push(&mut stack, &mut depth, &mut seen, element),
                Kind::Sequence(span) | Kind::Choice(span) => {
                    let mut at = span.0 as usize;
                    while at < span.0 as usize + span.1 as usize {
                        let member = super::table::MEMBERS[at].ty;
                        push(&mut stack, &mut depth, &mut seen, member);
                        at += 1;
                    }
                }
                _ => {}
            }
        }
        set
    }
}

/// The members and variants of the class `class` that [`ClassSet::search`] asks: a named list's
/// one member is its list of elements.
const fn item_count(class: u16) -> usize {
    match super::table::TYPES[class as usize].kind {
        Kind::Sequence(span) | Kind::Choice(span) => span.1 as usize,
        Kind::List { .. } => 1,
        _ => 0,
    }
}

/// The type of the member `at` of the class `class` ([`item_count`]).
const fn item(class: u16, at: usize) -> u16 {
    match super::table::TYPES[class as usize].kind {
        Kind::Sequence(span) | Kind::Choice(span) => super::table::MEMBERS[span.0 as usize + at].ty,
        Kind::List { element, .. } => element,
        _ => NO_TYPE,
    }
}

/// The type `ty` put on the stack of [`ClassSet::walk`] (`depth` deep) unless it was seen before.
const fn push(
    stack: &mut [u16; TYPE_COUNT],
    depth: &mut usize,
    seen: &mut [bool; TYPE_COUNT],
    ty: u16,
) {
    if !seen[ty as usize] {
        seen[ty as usize] = true;
        stack[*depth] = ty;
        *depth += 1;
    }
}

/// A value being read that waits for a value inside it (`TypedReader::read_value`).
enum Open {
    /// The end of `ReadObject` of the type `target`, read (not skipped), where it does something
    /// (`TypedReader::start`): the hooks of its class, the posts that the stream held, and the end
    /// of a value read whole inside one that is not kept (`kept`, `hooks::reads_its_value`).
    Value { target: u16, kept: bool },
    /// A SEQUENCE reading the member at `reading` (`members`), whose value's frames are those
    /// above `depth`. Its members read are those of `TypedReader::held_members` from `base`
    /// (up to `held.0`, where the member being read starts); `held` is the length of
    /// `held_members` and `held_elements` there.
    Sequence {
        ty: u16,
        members: &'static [Member],
        skip: bool,
        base: usize,
        held: (usize, usize),
        reading: usize,
        depth: usize,
    },
    /// A CHOICE reading its variant.
    Choice { index: u16 },
    /// A SEQUENCE OF or SET OF reading an element: its elements read are those of
    /// `TypedReader::held_elements` from `base`.
    List {
        element: u16,
        refs: bool,
        skip: bool,
        base: usize,
    },
    /// A delayed member (`delayed`) from `start`.
    Delayed { start: usize },
    /// The value of `:Type` in `ReadPointer`'s named frame: the frame's end and
    /// `ReadOtherPointerEnd` follow it.
    Pointer,
    /// The value in the named frames of `count` named types (`ReadNamedType`, the XML stream's:
    /// `Input::NAMED_TYPES`), whose ends follow it.
    Named { count: u8 },
}

/// The rows of a Seq-align that the starts being read (`Storage::Position`,
/// `Storage::UnsignedPosition`) belong to, where the Seq-align is one of a BLAST archive's results
/// of two rows, a query's (row 0) and a subject's (row 1) (`walk_position_rows`): which of them
/// are the subject's, read to 2^63 - 1 (a subject of 2^31 letters or more, which LOSAT's search
/// programs write at its true positions: Owner 2026-11-30 Q-LS-OUT=A); every other position, and
/// every position of a Seq-align of another dimension, is read as NCBI's storage.
#[derive(Clone, Copy, PartialEq, Eq)]
enum PositionRows {
    /// No subject row of a two-row Seq-align of the results (a query's location or mask, a
    /// Seq-align of another dimension, or anything else).
    Other,
    /// A Dense-seg's starts, `dim` 2: the start `i` is row `i % 2`'s.
    DenseSeg,
    /// A Dense-diag's starts, `dim` 2: the start `i` is row `i`'s.
    DenseDiag,
}

impl Open {
    /// Whether this is a SEQUENCE reading `member`.
    fn reads(&self, member: super::M) -> bool {
        matches!(self, Open::Sequence { ty, reading, .. }
            if *ty == member.of && *reading == member.index())
    }

    /// Whether this is a CHOICE reading the variant at `variant`'s place (the CHOICE's type is
    /// the one its holder reads).
    fn is_choice(&self, variant: super::M) -> bool {
        matches!(self, Open::Choice { index } if usize::from(*index) == variant.index())
    }

    /// Whether `held` is a CHOICE reading the variant at `variant`'s place (`is_choice`).
    fn is_variant(held: Option<&Open>, variant: super::M) -> bool {
        held.is_some_and(|held| held.is_choice(variant))
    }

    /// Whether this is a SEQUENCE of two rows (a Seq-align's segments): its member `dim`, read
    /// before its rows (DEFAULT 2), is absent or 2. The `dim` is kept in `held_members`, or,
    /// where the values are not kept, held in the SEQUENCE's class frame (`frames`, below its
    /// member frame: `TypedReader::hold_dim`).
    fn two_rows(&self, dim: super::M, held_members: &[(u16, Value)], frames: &[Frame]) -> bool {
        let Open::Sequence {
            base, held, depth, ..
        } = *self
        else {
            return false;
        };
        match held_members[base..held.0]
            .iter()
            .find(|(at, _)| usize::from(*at) == dim.index())
        {
            None => frames[depth - 2].held.is_none_or(|dim| dim == 2),
            Some((_, value)) => matches!(value, Value::Int(2)),
        }
    }

    /// Whether `held` is a list (`Open::List`).
    fn is_list(held: Option<&Open>) -> bool {
        matches!(held, Some(Open::List { .. }))
    }

    /// The place of the element that `list`, the innermost open list, held by this SEQUENCE's
    /// member, is reading, or `None` where `list` is not a list. The elements before it are kept
    /// in `held_elements` from the list's `base`, or, where the values are not kept, counted in
    /// this SEQUENCE's member frame (`frames`: a BLAST archive's Std-seg locations,
    /// `TypedReader::count_place`; none counted before the first).
    fn element(
        &self,
        list: Option<&Open>,
        held_elements: &[Value],
        frames: &[Frame],
    ) -> Option<usize> {
        let (Some(Open::List { base, .. }), Open::Sequence { depth, .. }) = (list, self) else {
            return None;
        };
        let counted = frames[depth - 1].held;
        Some(counted.map_or(held_elements.len() - base, |count| count as usize))
    }
}

/// Steps backwards in `open` to the next `Sequence`, `Choice`, or `List` frame.
#[inline(always)]
fn prev_held<'a>(open: &'a [Open], cursor: &mut usize) -> Option<&'a Open> {
    while *cursor > 0 {
        *cursor -= 1;
        let frame = &open[*cursor];
        if matches!(
            frame,
            Open::Sequence { .. } | Open::Choice { .. } | Open::List { .. }
        ) {
            return Some(frame);
        }
    }
    None
}

/// Whether the remaining frames above `cursor` form the `alignments` of a
/// `Blast4-get-search-results-reply` (or a `disc` Seq-align-set inside it at any depth): in a
/// BLAST archive, the document's root that the caller asks first, that reply is the archive's
/// `results`, the only member of its type. The walk ends at the reply, so it is the same whether
/// the archive itself is a value being read (`ObjectStream::read_object`) or the class that a
/// hand grammar reads around the reply (`ArchiveReader::next_request`: `typed::class`, which
/// opens no `Open`).
fn in_archive_alignments(open: &[Open], mut cursor: usize) -> bool {
    use super::table::member::blast4_get_search_results_reply as reply;
    use super::table::member::{seq_align, seq_align::segs};
    loop {
        let in_set = prev_held(open, &mut cursor).is_some_and(|align| align.reads(seq_align::SEGS))
            && Open::is_list(prev_held(open, &mut cursor));
        if !in_set {
            return false;
        }
        match prev_held(open, &mut cursor) {
            Some(disc) if disc.is_choice(segs::DISC) => continue,
            Some(results) => return results.reads(reply::ALIGNMENTS),
            None => return false,
        }
    }
}

/// Whether the `from` or `to` being read (`Storage::UnsignedPosition` past 2^32 - 1) is a
/// subject row's: its Seq-interval is the location of row 1 of a two-row `Std-seg` (its `dim`,
/// read before its locations, DEFAULT 2, is 2) of a Seq-align of a BLAST archive's results
/// (`in_archive_alignments`). Walked only for a number past NCBI's storage (`Input` asks it), so
/// every other INTEGER pays nothing for it.
#[cold]
#[inline(never)]
fn wide_interval(
    open: &[Open],
    frames: &[Frame],
    held_members: &[(u16, Value)],
    held_elements: &[Value],
) -> bool {
    use super::table::member::{seq_align::segs, seq_interval, seq_loc, std_seg};
    let mut cursor = open.len();
    let subject_row = prev_held(open, &mut cursor).is_some_and(|interval| {
        interval.reads(seq_interval::FROM) || interval.reads(seq_interval::TO)
    }) && Open::is_variant(prev_held(open, &mut cursor), seq_loc::INT)
        && {
            let locations = prev_held(open, &mut cursor);
            prev_held(open, &mut cursor).is_some_and(|seg| {
                seg.reads(std_seg::LOC)
                    && seg.element(locations, held_elements, frames) == Some(1)
                    && seg.two_rows(std_seg::DIM, held_members, frames)
            })
        }
        && Open::is_list(prev_held(open, &mut cursor))
        && Open::is_variant(prev_held(open, &mut cursor), segs::STD);
    subject_row && in_archive_alignments(open, cursor)
}

/// Whether the start at `index` of the starts list being read (a number past NCBI's storage,
/// `TypedReader::position_past`) is a subject row's: of a two-row Dense-seg (row `index % 2`) or
/// Dense-diag (row `index`) of a Seq-align of a BLAST archive's results (`walk_position_rows`).
#[cold]
#[inline(never)]
fn wide_start(
    open: &[Open],
    frames: &[Frame],
    held_members: &[(u16, Value)],
    index: usize,
) -> bool {
    match walk_position_rows(open, frames, held_members) {
        PositionRows::DenseSeg => index % 2 == 1,
        PositionRows::DenseDiag => index == 1,
        PositionRows::Other => false,
    }
}

/// The Dense-seg starts `starts` read so far as numbers, then `value`, the first start past
/// `Int4`'s (`TypedReader::widened_starts`): the list from there on.
#[cold]
#[inline(never)]
fn widened(starts: &mut Vec<i32>, value: i64) -> Vec<i64> {
    let mut wide: Vec<i64> = starts.drain(..).map(i64::from).collect();
    wide.push(value);
    wide
}

/// The rows of a Seq-align of a BLAST archive's results (`Blast4-archive.results.alignments`,
/// or the Seq-aligns of a `disc` there at any depth) that the starts list being read belongs to,
/// by the values being read (`open`, innermost first): a Dense-seg's or a Dense-diag's starts in
/// a Seq-align of two rows (the `dim` read before them, DEFAULT 2, is 2: `Open::two_rows`). Any
/// other list is `PositionRows::Other`, read as NCBI's storage.
fn walk_position_rows(
    open: &[Open],
    frames: &[Frame],
    held_members: &[(u16, Value)],
) -> PositionRows {
    use super::table::member::{dense_diag, dense_seg, seq_align::segs};
    let mut cursor = open.len();
    let rows = match prev_held(open, &mut cursor) {
        Some(starts) if starts.reads(dense_seg::STARTS) => {
            if !starts.two_rows(dense_seg::DIM, held_members, frames)
                || !Open::is_variant(prev_held(open, &mut cursor), segs::DENSEG)
            {
                return PositionRows::Other;
            }
            PositionRows::DenseSeg
        }
        Some(starts) if starts.reads(dense_diag::STARTS) => {
            if !starts.two_rows(dense_diag::DIM, held_members, frames)
                || !Open::is_list(prev_held(open, &mut cursor))
                || !Open::is_variant(prev_held(open, &mut cursor), segs::DENDIAG)
            {
                return PositionRows::Other;
            }
            PositionRows::DenseDiag
        }
        _ => return PositionRows::Other,
    };
    if in_archive_alignments(open, cursor) {
        rows
    } else {
        PositionRows::Other
    }
}

/// Whether the SEQUENCE `ty` is one whose `dim`, its first member, the reading of a subject
/// row's positions reads (`Open::two_rows`): a Dense-seg, a Dense-diag or a Std-seg.
#[inline(always)]
fn rows_type(ty: u16) -> bool {
    use super::table::member::{dense_diag, dense_seg, std_seg};
    [dense_seg::DIM, dense_diag::DIM, std_seg::DIM]
        .into_iter()
        .any(|dim| dim.of == ty)
}

// The `dim` of each type of `rows_type` is its first member (`TypedReader::hold_dim`).
const _: () = {
    use super::table::member::{dense_diag, dense_seg, std_seg};
    assert!(dense_seg::DIM.at == 0 && dense_diag::DIM.at == 0 && std_seg::DIM.at == 0);
};

/// The member frame (its place in the frames) of the Std-seg whose locations are the list
/// being read, held by the value on top of `open`, whose places `wide_interval` reads
/// (`Open::element`: the subject row's is the second); `None` for any other list.
#[inline(never)]
fn std_seg_locations(open: &[Open]) -> Option<usize> {
    use super::table::member::std_seg;
    let mut cursor = open.len();
    match prev_held(open, &mut cursor) {
        Some(seg @ Open::Sequence { depth, .. }) if seg.reads(std_seg::LOC) => Some(depth - 1),
        _ => None,
    }
}

/// What the reader does next: read a value of a type (`skip`), or give a value read to the one
/// that holds it.
enum Step {
    Read(u16, bool),
    Done(Value),
}

/// Where `TypedReader::begin_pointer` found the value of an empty `CRef<>`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Pointee {
    /// `NULL`: there is none.
    Null,
    /// `eThisPointer`: it follows.
    This,
    /// `eOtherPointer` naming the declared type: it follows inside `ReadPointer`'s named frame.
    Other,
}

// NCBI reference (598d8ae6): c++/src/serial/member.cpp:712-756
// (`eNullValue` and `eMissingValue` are not thrown for these types: `ExpectedMember` throws
// `eFormatError` with the default `eSerialVerifyData_Yes`. A member without a set flag, one held
// by `CRef<>`, is read by `ReadSimpleMember`, a delayed one by `ReadLongMember`, a skipped one by
// `SkipSimpleMember`: none of them adds a line.)
const READ_WITH_SET_FLAG_MEMBER: (&str, u32, &str) = (
    "src/serial/member.cpp",
    752,
    "ncbi::CMemberInfoFunctions::ReadWithSetFlagMember",
);

/// `ReadWithSetFlagMember`'s rethrow of a missing value (`eMissingValue`, the XML stream's
/// ENUMERATED without its attribute) of a mandatory member.
const MISSING_VALUE_MEMBER: ThrowSite = ThrowSite {
    file: "src/serial/member.cpp",
    line: 748,
    kind: "CSerialException::eFormatError",
    function: Some("ncbi::CMemberInfoFunctions::ReadWithSetFlagMember"),
};

/// `ReadWithSetFlagMember`'s rethrow of a `CSerialException` leaving a SEQUENCE member with a set
/// flag (`error while reading <member>`): the one owner of that rethrow for the table reader
/// (`set_flag_error`) and the BLAST database header decoder (`seqid::ber::BerError::member_read`).
#[cold]
#[inline(never)]
pub(crate) fn rethrow_set_flag_member(e: NcbiException, member: &str) -> NcbiException {
    let (file, line, function) = READ_WITH_SET_FLAG_MEMBER;
    e.rethrow_same(
        file,
        line,
        function,
        format!("error while reading {member}"),
    )
}

/// What reading the value of the SEQUENCE member `member` makes of `fail` that leaves it: a
/// member with a set flag (one not held by `CRef<>`, `Member::is_ref`, and not delayed) is read
/// in `ReadWithSetFlagMember`, which rethrows a `CSerialException` with `error while reading
/// <member>` (a missing value of a mandatory member: `missing value <member>`,
/// `TypedReader::missing_value`); the others pass `fail` on. The one owner of that rule and its
/// rethrow, for the generic read (`TypedReader::unwind_values`) and the typed reads (`typed`); a
/// skip does not call it.
#[cold]
#[inline(never)]
pub(super) fn set_flag_error(fail: Fail, member: &Member) -> Fail {
    match fail {
        Fail::Serial(e) if !member.is_ref() && member.flags & DELAYED == 0 => {
            if e.kind() == MISSING_VALUE {
                return Fail::serial(e.exception().rethrow(
                    MISSING_VALUE_MEMBER,
                    format!("missing value {}", member.name()),
                ));
            }
            Fail::serial(rethrow_set_flag_member(e.exception(), member.name()))
        }
        other => other,
    }
}

impl<I: Input, P: PostSink, C: Classes> TypedReader<I, P, C> {
    fn new(inp: I, names: Names, posts: P, built: C) -> Self {
        TypedReader {
            inp,
            frames: Vec::new(),
            posts,
            keep: true,
            unkept: Vec::new(),
            outer: None,
            open: Vec::new(),
            null_element: false,
            seq_ids: SeqIdsRead::NONE,
            track_autodef: false,
            saw_autodef: false,
            utf8_once: Utf8TagOnce::default(),
            names,
            root: NO_TYPE,
            nest: Vec::new(),
            held_members: Vec::new(),
            held_elements: Vec::new(),
            recent_ids: [None, None],
            built,
        }
    }

    /// [`Built::resolve`] of `ty`, where the program keeps NCBI's registry (`Classes`).
    #[inline(always)]
    pub(super) fn note_resolved(&mut self, ty: u16) {
        self.built.resolve(ty);
    }

    /// [`Built::value`] of `ty`, where the program keeps NCBI's registry.
    #[inline(always)]
    pub(super) fn note_value(&mut self, ty: u16) {
        self.built.value(ty);
    }

    /// The member `member`, absent where the class's members are read (`skip` false) or skipped:
    /// a mandatory one is NCBI's error (`expected_member`), an OPTIONAL `CRef<>` one that a read
    /// passes asks for its type (`Built::missing`; a skip asks for none).
    #[inline(always)]
    pub(super) fn missing_member(&mut self, member: &Member, skip: bool) -> R<()> {
        self.expected_member(member)?;
        if !skip {
            self.built.missing(member);
        }
        Ok(())
    }

    /// The state of a new `CObjectIStream` at the next byte of the input: no frames, no values
    /// open (`Input::new_object`).
    fn start_object(&mut self) {
        self.inp.new_object();
        self.frames.clear();
        self.open.clear();
        self.held_members.clear();
        self.held_elements.clear();
        self.recent_ids = [None, None];
        self.null_element = false;
        self.seq_ids = SeqIdsRead::NONE;
        self.saw_autodef = false;
        self.root = NO_TYPE;
    }

    // NCBI reference (598d8ae6): c++/src/serial/objstack.cpp:122-145
    /// `BEGIN_OBJECT_FRAME` of a frame of `kind` (of the type `ty`, or [`NO_TYPE`]). NCBI's object
    /// stack has no limit on its frames (`PushFrameLong` doubles the stack, as far as memory
    /// allows), nor has this one: the frames are on the heap.
    #[inline(always)]
    pub(super) fn push(&mut self, kind: FrameKind, ty: u16, skip: bool) {
        self.frames.push(Frame {
            kind,
            skip,
            end: FrameEnd::Stream,
            ty,
            member: None,
            held: None,
        });
        self.inp.frame_pushed(kind, ty, self.frames.len());
    }

    /// How many frames the stack holds (`GetStackDepth()`).
    #[inline(always)]
    pub(super) fn depth(&self) -> usize {
        self.frames.len()
    }

    /// `BEGIN_OBJECT_FRAME_OF2` of `UpdateDelayedBuffer` (`delayed_member`).
    fn push_delayed(&mut self, kind: FrameKind, ty: u16) {
        self.push(kind, ty, false);
        if let Some(top) = self.frames.last_mut() {
            top.end = FrameEnd::UpdateDelayedBuffer;
        }
    }

    /// `END_OBJECT_FRAME` of the top frame after what it holds was read.
    #[inline(always)]
    fn pop_frame(&mut self) -> Frame {
        let frame = self.frames.pop().expect("a frame to leave");
        self.inp.frame_popped(self.frames.len());
        frame
    }

    /// `END_OBJECT_FRAME` of the top frame without an error: the frame is dropped unread.
    #[inline(always)]
    fn drop_frame(&mut self) {
        let left = self.frames.pop();
        debug_assert!(left.is_some(), "a frame to leave");
        self.inp.frame_popped(self.frames.len());
    }

    // NCBI reference (598d8ae6): c++/include/serial/impl/objstack.hpp:189-214 (cited at
    // `report::serial::object_frame::text_frame_site`)
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:599-608 (`HandleEOF`, cited at
    // `object_frame::HANDLE_EOF`)
    /// `END_OBJECT_FRAME`: the frame is left, and an error that leaves it gets NCBI's handling. A
    /// `CSerialException` takes the frame's name (`AddFrameInfo` of `GetFrameName()`); a
    /// `CEofException` is `HandleEOF`, which passes it on when fewer than 2 frames stay and throws
    /// its own `CSerialException` (with the frame's information, and without the frame's name)
    /// otherwise; another `CException` takes the frame's line (`NCBI_RETHROW_SAME` with
    /// `GetFrameInfo()`).
    #[inline(always)]
    pub(super) fn pop<T>(&mut self, mut result: R<T>) -> R<T> {
        match &mut result {
            Ok(_) => self.drop_frame(),
            Err(fail) => self.leave_top(fail),
        }
        result
    }

    /// `pop`'s error: the top frame is left by `fail`, which takes what the frame adds.
    #[cold]
    #[inline(never)]
    fn leave_top(&mut self, fail: &mut Fail) {
        let frame = self.pop_frame();
        let left = std::mem::replace(fail, Fail::Eof);
        *fail = self.leave(frame, left);
    }

    /// What leaving `frame` (the stack is below it now) adds to `fail`.
    #[cold]
    #[inline(never)]
    fn leave(&self, frame: Frame, fail: Fail) -> Fail {
        match fail {
            Fail::Serial(mut e) => {
                e.add_frame(frame_name(
                    frame.kind,
                    frame.type_name(),
                    frame.member_name(),
                ));
                Fail::Serial(e)
            }
            Fail::Eof if self.frames.len() >= 2 => Fail::serial(NcbiException::new(
                HANDLE_EOF,
                format!("{}: {}", self.inp.position(), frame.info()),
            )),
            Fail::Exception(e) => {
                let (file, line, function) = frame.site::<I>();
                Fail::exception(e.rethrow_same(file, line, function, frame.info()))
            }
            other => other,
        }
    }

    /// The frames above `depth` left by `fail`, from the top down.
    #[cold]
    #[inline(never)]
    pub(super) fn unwind(&mut self, depth: usize, mut fail: Fail) -> Fail {
        while self.frames.len() > depth {
            let frame = self.pop_frame();
            fail = self.leave(frame, fail);
        }
        fail
    }

    /// `SetTopMemberId`: the member or variant of the top frame.
    #[inline(always)]
    pub(super) fn set_member(&mut self, member: &'static Member) {
        if let Some(top) = self.frames.last_mut() {
            top.member = Some(member);
        }
        self.inp.frame_member(member);
    }

    /// `GetPosition()` of the stream.
    pub(crate) fn position(&self) -> StreamPosition {
        self.inp.position()
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:882-901
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:959-969
    /// The delayed member `member` of the SEQUENCE `class` in its frames (`read_delayed`), which
    /// `UpdateDelayedBuffer` pushes and leaves (`FrameEnd::UpdateDelayedBuffer`).
    fn delayed_member(&mut self, class: u16, member: &'static Member) -> R<Value> {
        self.push_delayed(FrameKind::Class, class);
        let value = self.delayed_member_frame(member);
        self.recent_ids = [None, None];
        self.pop(value)
    }

    fn delayed_member_frame(&mut self, member: &'static Member) -> R<Value> {
        self.push_delayed(FrameKind::ClassMember, NO_TYPE);
        self.set_member(member);
        let value = self.read_value(member.ty, false);
        self.pop(value)
    }

    /// `stream >> object` of the root type `root`: `SkipFileHeader`, then `Read` (here `read`),
    /// each in a named frame of its own.
    fn document<T>(&mut self, root: u16, read: impl FnOnce(&mut Self) -> R<T>) -> R<T> {
        self.root = root;
        self.note_resolved(root);
        self.push(FrameKind::Named, root, false);
        let header = self.file_header(super::type_info(root).name());
        self.pop(header)?;
        self.push(FrameKind::Named, root, false);
        let value = read(self);
        // The object read owns its Seq-ids alone (`Value::into_seq_id` moves them out).
        self.recent_ids = [None, None];
        self.pop(value)
    }

    /// The Seq-id value of `id`: the one of the last two Seq-ids kept in the object that equals
    /// it (the same model: the same id in every use), shared, else a new one. A Seq-align names
    /// its query and subject in each segment (a Std-seg in its `ids` and in each `loc`, a
    /// Dense-seg in its `ids`), each segment one after the other: the object holds each Seq-id
    /// once, where a Seq-id each took 30 % of a tblastx archive's object (line RG-F3, item M-F3).
    fn shared_id(&mut self, id: ParsedSeqId) -> Arc<ParsedSeqId> {
        if let Some(seen) = self.recent_ids.iter().flatten().find(|seen| ***seen == id) {
            return Arc::clone(seen);
        }
        let id = Arc::new(id);
        let [newest, _] = std::mem::take(&mut self.recent_ids);
        self.recent_ids = [Some(Arc::clone(&id)), newest];
        id
    }

    /// Notes in the object's [`SeqIdsRead`] a `pir` or `prf` Seq-id that the Seq-id reader read
    /// (`seq_id::read_seq_id_into`), where the object keeps it (`keep`: the generic value's Seq-id,
    /// `read_value`, is kept where `keep` holds, and its reader does not change `keep`).
    #[inline(always)]
    pub(super) fn note_pir_or_prf(&mut self) {
        self.seq_ids.pir_or_prf |= self.keep;
    }

    /// `note_pir_or_prf`, of a `giim` Seq-id.
    #[inline(always)]
    pub(super) fn note_giim(&mut self) {
        self.seq_ids.giim |= self.keep;
    }

    /// `SkipFileHeader` of the type: the type name of a text document must be the root's.
    fn file_header(&mut self, name: &'static str) -> R<()> {
        match self.inp.read_file_header()? {
            Some(id) if !id.is_empty() && id != name.as_bytes() => Err(throw_error(
                SKIP_FILE_HEADER,
                self.inp.position(),
                [
                    b"incompatible type ".as_slice(),
                    &id,
                    b"<>",
                    name.as_bytes(),
                ]
                .concat(),
            )),
            _ => Ok(()),
        }
    }

    /// `BeginClassMember` of the members `members` from `pos` on (`ReadClassSequential`'s loop):
    /// the next member, named in the member frame (`SetTopMemberId`), with the members before it
    /// passed (`ReadMissingMember`, `missing_member`; `skip` in a skip) and its type asked for
    /// (`Built`); `None` at the end of the class.
    #[inline(always)]
    pub(super) fn member_begin(
        &mut self,
        members: &'static [Member],
        pos: usize,
        skip: bool,
    ) -> R<Option<usize>> {
        let Some(index) = self.inp.begin_member(members, pos)? else {
            return Ok(None);
        };
        self.set_member(&members[index]);
        for missing in &members[pos..index] {
            self.missing_member(missing, skip)?;
        }
        self.note_resolved(members[index].ty);
        Ok(Some(index))
    }

    /// `ReadMissingSimpleMember` -> `ExpectedMember` of a mandatory member: "member X expected"
    /// (`CSerialException`, NCBI's default verification).
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1032-1045
    #[inline(always)]
    pub(super) fn expected_member(&self, member: &Member) -> R<()> {
        if member.optional() {
            return Ok(());
        }
        Err(self.member_expected(member))
    }

    #[cold]
    #[inline(never)]
    fn member_expected(&self, member: &Member) -> Fail {
        throw_error(
            EXPECTED_MEMBER,
            self.inp.position(),
            format!("member {} expected", member.name()),
        )
    }

    // NCBI reference (598d8ae6): c++/src/serial/ptrinfo.cpp:210-227
    // NCBI reference (598d8ae6): c++/src/serial/ptrinfo.cpp:249-256
    /// Where the value of `member` is: a member held by `CRef<>` that is empty when NCBI reads it
    /// (OPTIONAL, or any one in a skip: `CPointerTypeInfo::ReadPointer`, `SkipPointer`) is read with
    /// the pointer forms (`begin_pointer`); the generated constructor allocates a mandatory one,
    /// read in place, as every other member is.
    #[inline(always)]
    pub(super) fn member_pointer(&mut self, member: &Member, skip: bool) -> R<Pointee> {
        if !member.is_ref() || !(skip || member.optional()) {
            return Ok(Pointee::This);
        }
        self.begin_pointer(member.ty, skip)
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1133-1213
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1234-1272
    // NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:244-252
    // (`MapType` is `GetClassInfoByName`. The classes it knows are those whose type information
    // the process has built so far: the declared type is one of them, another type may or may not
    // be (makeblastdb 2.17.0: "class not found: Seq-interval" for `:Seq-interval` as the first
    // mask; a type it knows is read whole and then fails with "incompatible member type", or with
    // the first error inside it when the value is not of that type; psiblast 2.17.0 reads
    // `:PssmParameters` where params belongs and stops at `:Pssm` and `:Object-id`, probe
    // D3c-3b).)
    /// `ReadPointer` (`SkipPointer` in a skip) of an empty `CRef<>` to a value of the type
    /// `declared`: `NULL` is none; `@n` is NCBI's error (makeblastdb's and psiblast's streams
    /// collect no object); `:Type` naming `declared` is the value in a named frame of that type,
    /// pushed here (`end_pointer` leaves it); a value of another type is read as NCBI reads it
    /// where the program keeps NCBI's registry (`registered_other`), and refused elsewhere
    /// (`other_type`).
    #[inline(always)]
    pub(super) fn begin_pointer(&mut self, declared: u16, skip: bool) -> R<Pointee> {
        match self.inp.read_pointer_type()? {
            PointerType::Null => Ok(Pointee::Null),
            PointerType::This => Ok(Pointee::This),
            other => self.begin_other_pointer(other, declared, skip),
        }
    }

    /// [`begin_pointer`](Self::begin_pointer) of an object index (`@n`) or a value of a named type
    /// (`:Type`).
    #[cold]
    #[inline(never)]
    fn begin_other_pointer(&mut self, kind: PointerType, declared: u16, skip: bool) -> R<Pointee> {
        match kind {
            PointerType::Null => Ok(Pointee::Null),
            PointerType::This => Ok(Pointee::This),
            PointerType::Object => {
                self.inp.read_object_pointer()?;
                Err(throw_error(
                    GET_REGISTERED_OBJECT,
                    self.inp.position(),
                    "invalid object index: NO_COLLECT defined",
                ))
            }
            PointerType::Other => {
                let name = self.inp.read_other_pointer()?;
                let declared_name = super::type_info(declared).name();
                if name != declared_name.as_bytes() {
                    if C::KEPT {
                        return self.registered_other(&name, skip);
                    }
                    return Err(self.other_type(&name, declared_name));
                }
                self.push(FrameKind::Named, declared, skip);
                if let Some(top) = self.frames.last_mut() {
                    top.end = FrameEnd::Pointer;
                }
                Ok(Pointee::Other)
            }
        }
    }

    /// `:name` where another type belongs, in a program that keeps NCBI's registry
    /// (`Classes`, `Built`): `MapType` finds the class of that name there or throws
    /// "class not found"; `ReadPointer` reads the value as that class and throws "incompatible
    /// member type" after it, or the first error inside it; `SkipPointer` (`skip`) skips it with
    /// no check of its type and goes on, as after `NULL` (NCBI rpsbproc 0.5.1: a `:Seq-id` value
    /// with a bad byte where a `Seqdesc` belongs posts it once a Seq-id was read, and `:Nope`
    /// posts nothing).
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1173-1219
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1256-1269
    #[cold]
    #[inline(never)]
    fn registered_other(&mut self, name: &[u8], skip: bool) -> R<Pointee> {
        let Some(class) = self.built.class_named(name) else {
            self.built.ask_unsure(name);
            return Err(Fail::serial(NcbiException::new(
                CLASS_NOT_FOUND,
                format!("class not found: {}", String::from_utf8_lossy(name)),
            )));
        };
        self.read_other(class, skip)?;
        if skip {
            return Ok(Pointee::Null);
        }
        Err(throw_error(
            READ_POINTER_INCOMPATIBLE,
            self.inp.position(),
            "incompatible member type",
        ))
    }

    /// The value of the class `class` after `:name` (`registered_other`): read
    /// (skipped in a skip) in a named frame of the class, as `ReadPointer` (`SkipPointer`) reads
    /// it, to `ReadOtherPointerEnd`.
    fn read_other(&mut self, class: u16, skip: bool) -> R<()> {
        self.push(FrameKind::Named, class, skip);
        if let Some(top) = self.frames.last_mut() {
            top.end = FrameEnd::Pointer;
        }
        let value = self.read_value(class, skip);
        self.end_pointer(value).map(drop)
    }

    /// `:name`, a value of the type `name`, where a `declared` belongs, in a reader that keeps no
    /// registry of classes (`NoClasses`): NCBI's `MapType` finds the class only when its process
    /// has built its type information (`registered_other`), which this reader does not know, so
    /// it is LOSAT's refusal.
    #[cold]
    #[inline(never)]
    fn other_type(&self, name: &[u8], declared: &str) -> Fail {
        let name = String::from_utf8_lossy(name);
        Fail::unsupported(format!(
            "':{name}', a value of the type {name} where a {declared} belongs ({}): whether \
             {} reads it depends on the types its process has met before",
            self.inp.position(),
            self.names.allocator
        ))
    }

    /// The end of a value that `begin_pointer` found at `:Type` (`Pointee::Other`), read with
    /// `result`: the `END_OBJECT_FRAME` of the named frame and `ReadOtherPointerEnd`.
    #[inline(always)]
    pub(super) fn end_pointer<T>(&mut self, result: R<T>) -> R<T> {
        let value = self.pop(result)?;
        self.inp.read_other_pointer_end()?;
        Ok(value)
    }

    /// One value of the type `ty` (`ReadObject`), or its skip (`SkipObject`, `skip`), with the hooks
    /// of NCBI's classes that a read runs. The values inside it are read in turn from the list of
    /// the values being read (`open`), as NCBI's functions recurse; an error leaves NCBI's frames
    /// from the innermost out (`unwind`), as it passes `END_OBJECT_FRAME` of each, and the
    /// `ReadWithSetFlagMember` of each member it leaves, which takes a missing value
    /// (`missing_value`).
    pub(crate) fn read_value(&mut self, ty: u16, skip: bool) -> R<Value> {
        let (open, frames) = (self.open.len(), self.frames.len());
        let held = (self.held_members.len(), self.held_elements.len());
        let mut step = self.start(ty, skip);
        loop {
            step = match step {
                Ok(Step::Read(ty, skip)) => self.start(ty, skip),
                Ok(Step::Done(value)) if self.open.len() == open => return Ok(value),
                Ok(Step::Done(value)) => {
                    let held = self.open.pop().expect("a value being read");
                    self.resume(held, value)
                }
                Err(error) if I::MISSING_VALUES && is_missing_value(&error) => {
                    match self.missing_value_member(open) {
                        Some(at) => self.missing_value(at),
                        None => return Err(self.unwind_values(open, frames, held, error)),
                    }
                }
                Err(error) => return Err(self.unwind_values(open, frames, held, error)),
            };
        }
    }

    /// Reads one value of the type `ty` through [`read_value`](Self::read_value) without keeping
    /// its tree (`keep = false`: only values that a hook reads are kept), returning whether any
    /// `CRef<>` list inside it held a `NULL` element.
    pub(crate) fn read_discarded(&mut self, ty: u16) -> R<bool> {
        let prev_keep = std::mem::replace(&mut self.keep, false);
        let prev_null = std::mem::replace(&mut self.null_element, false);
        let result = self.read_value(ty, false);
        let saw_null = std::mem::replace(&mut self.null_element, prev_null);
        self.keep = prev_keep;
        result.map(|_| saw_null)
    }

    /// The position in `open` (from `floor`) of the member that takes a missing value: the
    /// innermost SEQUENCE member being read with a set flag (`ReadWithSetFlagMember`: read, not
    /// skipped or delayed, not held by `CRef<>`; `SkipSimpleMember`, `ReadLongMember` and
    /// `ReadSimpleMember` let it pass), when it is OPTIONAL or DEFAULT. A mandatory one rethrows
    /// it (`set_flag_error`) as any error leaves it.
    #[cold]
    #[inline(never)]
    fn missing_value_member(&self, floor: usize) -> Option<usize> {
        let at = self.open[floor..].iter().rposition(|held| match held {
            Open::Sequence {
                members,
                skip: false,
                reading,
                ..
            } => {
                let member = &members[*reading];
                !member.is_ref() && member.flags & DELAYED == 0
            }
            _ => false,
        })?;
        let Open::Sequence {
            members, reading, ..
        } = &self.open[floor + at]
        else {
            unreachable!("a SEQUENCE member")
        };
        members[*reading].optional().then_some(floor + at)
    }

    /// `ReadWithSetFlagMember`'s missing value in the OPTIONAL or DEFAULT member being read at
    /// `at` (`missing_value_member`): the values and frames inside the member are left (an error
    /// that passes no `CException` handler: the frames add nothing), the member is not set, and
    /// the class reads on (`EndClassMember`, the next member). What the stream had read stays
    /// read: the ENUMERATED's tag ended as self-closed (`ReadEnum`), the tags around it open.
    // NCBI reference (598d8ae6): c++/src/serial/member.cpp:714-756
    #[cold]
    #[inline(never)]
    fn missing_value(&mut self, at: usize) -> R<Step> {
        self.open.truncate(at + 1);
        let Some(Open::Sequence {
            ty,
            members,
            skip,
            base,
            held,
            reading,
            depth,
        }) = self.open.pop()
        else {
            unreachable!("the member's SEQUENCE")
        };
        self.held_members.truncate(held.0);
        self.held_elements.truncate(held.1);
        while self.frames.len() > depth {
            self.drop_frame();
        }
        self.inp.end_member()?;
        self.next_member(ty, members, skip, base, reading + 1)
    }

    /// The values above `open`, the frames above `frames` and the members and elements held above
    /// `held` left by `fail`: each SEQUENCE member being read with a set flag adds its line once
    /// the frames of its value are left.
    #[cold]
    #[inline(never)]
    fn unwind_values(
        &mut self,
        open: usize,
        frames: usize,
        held: (usize, usize),
        mut fail: Fail,
    ) -> Fail {
        self.held_members.truncate(held.0);
        self.held_elements.truncate(held.1);
        while self.open.len() > open {
            if let Some(Open::Sequence {
                members,
                reading,
                skip,
                depth,
                ..
            }) = self.open.pop()
            {
                fail = self.unwind(depth, fail);
                let member = &members[reading];
                if !skip {
                    fail = set_flag_error(fail, member);
                }
            }
        }
        self.unwind(frames, fail)
    }

    /// The start of a value of the type `ty` (`ReadObject`'s type function): a value without
    /// values inside it is read here, a SEQUENCE, CHOICE or SEQUENCE OF opens (`Open`). A Seq-id
    /// that is read (not skipped) is read into LOSAT's Seq-id model (`super::seq_id`).
    fn start(&mut self, ty: u16, skip: bool) -> R<Step> {
        let info = resolved(ty);
        let target = alias_target(ty);
        if I::NAMED_TYPES {
            let count = self.begin_names(ty, skip)?;
            if count > 0 {
                self.open.push(Open::Named { count });
            }
        }
        // A value that a hook reads is kept inside one that is not.
        let kept = !self.keep && !skip && super::hooks::reads_its_value(target);
        self.keep |= kept;
        // The end of `ReadObject` waits for the value only where it does something: a skip's
        // does nothing, nor does a read's of a class without a post-read hook in a stream that
        // posts at once (`Input::HELD_POSTS`), but for a value kept inside one that is not.
        if !skip && (kept || I::HELD_POSTS || super::hooks::has_post_read(target)) {
            self.open.push(Open::Value { target, kept });
        }
        let value = match info.kind {
            Kind::Choice(_) if target == super::table::named::SEQ_ID && !skip => {
                let id = super::seq_id::read_seq_id(self)?;
                if !self.keep {
                    return Ok(Step::Done(Value::Null));
                }
                Value::SeqId(self.shared_id(id))
            }
            Kind::Sequence(members) => {
                self.push(FrameKind::Class, target, skip);
                self.inp.begin_class()?;
                self.push(FrameKind::ClassMember, NO_TYPE, skip);
                let base = self.held_members.len();
                return self.next_member(target, members.members(), skip, base, 0);
            }
            Kind::Choice(variants) => return self.start_choice(target, variants.members(), skip),
            Kind::List { element, set, refs } => {
                self.note_value(target);
                return self.start_list(element, set, refs, skip);
            }
            Kind::Alias(_) => unreachable!("resolved"),
            Kind::Integer(storage) => self.integer_value(storage, skip)?,
            Kind::Enumerated { integer, values } => {
                Value::Enum(self.enum_number(values.values(), integer, skip)?)
            }
            // `SkipBool` reads what `ReadBool` reads (and `SkipNull` what `ReadNull` reads, but
            // in XML: `Input::skip_null`).
            Kind::Boolean => Value::Bool(self.inp.read_bool()?),
            Kind::Null => {
                if skip {
                    self.inp.skip_null()?;
                } else {
                    self.inp.read_null()?;
                }
                Value::Null
            }
            Kind::Real => self.real(skip)?,
            Kind::String(kind) => Value::Str(self.string(kind, skip)?),
            Kind::Octets => self.octets(skip)?,
        };
        Ok(Step::Done(value))
    }

    /// A value read is given to the value being read that holds it (`held`).
    fn resume(&mut self, held: Open, value: Value) -> R<Step> {
        match held {
            Open::Value { target, kept } => {
                // What the stream posted comes before what the hook posts.
                self.inp.drain_posts(&mut self.posts);
                // A value that is not kept runs no hook: none of them posts or fails by such a
                // value (`hooks::reads_its_value`).
                let done = if self.keep {
                    super::hooks::post_read(
                        target,
                        value,
                        &mut self.posts,
                        self.track_autodef,
                        &mut self.saw_autodef,
                    )
                    .map(Step::Done)
                } else {
                    Ok(Step::Done(value))
                };
                self.keep &= !kept;
                done
            }
            Open::Sequence {
                ty,
                members,
                skip,
                base,
                reading,
                ..
            } => {
                self.member_read(ty, members, skip, reading, value)?;
                self.next_member(ty, members, skip, base, reading + 1)
            }
            Open::Choice { index } => self.variant_read(index, value).map(Step::Done),
            Open::List {
                element,
                refs,
                skip,
                base,
            } => {
                self.element_read(element, refs, skip, value)?;
                self.next_element(element, refs, skip, base)
            }
            Open::Delayed { start } => Ok(Step::Done(Value::Delayed {
                encoding: I::ENCODING,
                bytes: self.inp.delayed(start),
            })),
            Open::Pointer => {
                self.end_pointer(Ok(()))?;
                Ok(Step::Done(value))
            }
            Open::Named { count } => self.end_names(count, Ok(value)).map(Step::Done),
        }
    }

    /// The value of the member at `reading` of the SEQUENCE `ty` read: `EndClassMember` (in the
    /// member's frame), and the value kept in `held_members`.
    #[inline(always)]
    fn member_read(
        &mut self,
        ty: u16,
        members: &'static [Member],
        skip: bool,
        reading: usize,
        value: Value,
    ) -> R<()> {
        self.inp.end_member()?;
        if !skip {
            // The `num-rows` of a Seq-table, which the reserve hook of its columns' data
            // reads from the object being read (`hooks::pre_read_variant`).
            if ty == super::table::named::SEQ_TABLE && members[reading].name() == "num-rows" {
                let at = self.frames.len() - 2;
                if let Value::Int(rows) = &value {
                    self.frames[at].held = Some(*rows as i32);
                }
            }
            if self.keep {
                self.held_members.push((reading as u16, value));
            } else if reading == 0 {
                self.hold_dim(ty, &value);
            }
        }
        Ok(())
    }

    /// Holds, in a read that keeps no values (`keep`), the first member of the SEQUENCE `ty`
    /// read, `value`, in the SEQUENCE's class frame, below the member's (`Frame::held`, which
    /// leaves with it), where it is a `dim` that the reading of a subject row's positions reads
    /// (`rows_type`), in a BLAST archive, the only root under which it is asked
    /// (`position_past`, `read_integer`), so that the read takes and refuses the positions that
    /// a read that keeps the values does.
    ///
    /// Out of line: inlined in `next_member`'s member loop, where `ty` does not change, the
    /// test `rows_type(ty)` was computed once at `next_member`'s entry, for every SEQUENCE of
    /// every read, those that keep the values too (+9 instructions a call); a call that the
    /// compiler cannot move keeps the test on this path.
    #[cold]
    #[inline(never)]
    fn hold_dim(&mut self, ty: u16, value: &Value) {
        if rows_type(ty) && self.root == super::table::named::BLAST4_ARCHIVE {
            if let Value::Int(dim) = value {
                let at = self.frames.len() - 2;
                self.frames[at].held = Some(*dim as i32);
            }
        }
    }

    /// Counts, in a read that keeps no values (`keep`), an element, of the type `element`, of
    /// the list being read where it is one of a Std-seg's locations (`std_seg_locations`) in a
    /// BLAST archive, as `hold_dim`: in the Std-seg's member frame (`Frame::held`, which leaves
    /// with it), whose count `Open::element` reads.
    #[inline(always)]
    fn count_place(&mut self, element: u16) {
        if element == super::table::named::SEQ_LOC
            && self.root == super::table::named::BLAST4_ARCHIVE
        {
            if let Some(at) = std_seg_locations(&self.open) {
                let count = &mut self.frames[at].held;
                *count = Some(count.map_or(1, |count| count.saturating_add(1)));
            }
        }
    }

    /// The value of the variant `index` of the CHOICE being read: the ends of the variant and
    /// of the CHOICE, and the CHOICE's value.
    #[inline(always)]
    fn variant_read(&mut self, index: u16, value: Value) -> R<Value> {
        self.inp.end_variant()?;
        self.drop_frame();
        self.inp.end_choice()?;
        self.drop_frame();
        if !self.keep {
            return Ok(Value::Null);
        }
        Ok(Value::Choice(index, Box::new(value)))
    }

    /// The value of an element, of the type `element`, of the SEQUENCE OF or SET OF being read:
    /// `EndArrayElement`, and the value kept in `held_elements` (or counted, `count_place`).
    #[inline(always)]
    fn element_read(&mut self, element: u16, refs: bool, skip: bool, value: Value) -> R<()> {
        self.inp.end_element()?;
        if !skip {
            if self.keep {
                self.null_element |= refs && matches!(value, Value::Null);
                self.held_elements.push(value);
            } else {
                self.count_place(element);
            }
        }
        Ok(())
    }

    /// `start` of the value of the type `ty` that the value on top of `open` holds (a member, a
    /// variant or an element), called where that value is met instead of through
    /// `read_value`'s loop, for a type that opens no walk of its own (`in_place`): its value
    /// done at once is given back (`Ok`), with the holder left on top of `open`, which the
    /// caller then takes; a value that waits for one inside it (an `Open` that `start` pushed:
    /// a hook's end, a named frame, a CHOICE's variant) returns its step to the loop (`Err`).
    /// The steps and their order are those of the loop, so are the stack, the frames and the
    /// errors: an error leaves the holder on top of `open`, as when the loop's `start` fails.
    #[inline(always)]
    fn start_here(&mut self, ty: u16, skip: bool) -> R<Result<Value, Step>> {
        let held = self.open.len();
        match self.start(ty, skip)? {
            Step::Done(value) if self.open.len() == held => Ok(Ok(value)),
            step => Ok(Err(step)),
        }
    }

    /// `ReadNamedType` / `SkipNamedType` of the stream `I` (`Input::NAMED_TYPES`): a frame of its
    /// own (`FrameKind::NamedType`) and `BeginNamedType` for each named type of the alias chain
    /// from `ty` that is neither a SEQUENCE, a CHOICE nor an ENUMERATED (those have tags of their
    /// own: `BeginClass`, `BeginChoice`, `ReadEnum`), outermost first; the number of them. An
    /// error leaves the frames pushed here.
    // NCBI reference (598d8ae6): c++/src/serial/objistrxml.cpp:2041-2052
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1302-1313
    // (An alias (`CAliasTypeInfo`) reads its aliased type through `ReadNamedType`, a named
    // implicit class (`Seq-descr`) its list through `ReadImplicitMember`, classinfo.cpp:289-306;
    // a named string, number or OCTET STRING is an alias of the anonymous type: each is one such
    // frame.)
    pub(super) fn begin_names(&mut self, mut ty: u16, skip: bool) -> R<u8> {
        let mut count = 0;
        loop {
            let info = super::type_info(ty);
            if !info.name().is_empty()
                && !matches!(
                    info.kind,
                    Kind::Sequence(_) | Kind::Choice(_) | Kind::Enumerated { .. }
                )
            {
                self.push(FrameKind::NamedType, ty, skip);
                count += 1;
                if let Err(fail) = self.inp.begin_named() {
                    return Err(self.unwind(self.frames.len() - usize::from(count), fail));
                }
            }
            match info.kind {
                Kind::Alias(next) => ty = next,
                _ => return Ok(count),
            }
        }
    }

    /// `EndNamedType` and `END_OBJECT_FRAME` of the `count` named frames of `begin_names`, the
    /// innermost first, after the value inside them was read (`result`).
    pub(super) fn end_names<T>(&mut self, count: u8, mut result: R<T>) -> R<T> {
        for _ in 0..count {
            if result.is_ok() {
                if let Err(fail) = self.inp.end_named() {
                    result = Err(fail);
                }
            }
            result = self.pop(result);
        }
        result
    }

    /// `ReadClassSequential` / `SkipClassSequential` (`start`: the class frame, `BeginClass`, the
    /// member frame): the next member in module order (`member_begin` of the class type and `pos`)
    /// and a read's (not a skip's) member hooks before its value (`hooks::pre_read_member`), its
    /// pointer forms (`member_pointer`: a `NULL` leaves it unset); after the last, the member
    /// frame left, the mandatory members after it checked, `EndClass`, the class frame left.
    // NCBI reference (598d8ae6): c++/include/serial/impl/objistrimpl.hpp:84-109
    // NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:1380-1397 (the binary stream's,
    // objistrasnb.cpp:1210-1233, is the same with its own `BeginClass`)
    // NCBI reference (598d8ae6): c++/src/serial/member.cpp:847-866 (`ReadLongMember`: a delayed
    // member's bytes start before its pointer forms, skipped by `SkipPointer`)
    fn next_member(
        &mut self,
        ty: u16,
        members: &'static [Member],
        skip: bool,
        base: usize,
        mut pos: usize,
    ) -> R<Step> {
        while let Some(index) = self.member_begin(members, pos, skip)? {
            let member = &members[index];
            if !skip {
                super::hooks::pre_read_member(ty, index, &self.held_members[base..])?;
            }
            let depth = self.frames.len();
            let delayed = member.flags & DELAYED != 0 && !skip;
            let start = if delayed {
                Some(self.inp.delay_start()?)
            } else {
                None
            };
            let pointee = self.member_pointer(member, skip || delayed)?;
            if pointee == Pointee::Null {
                // A delayed `NULL` is kept as the bytes read, as NCBI's buffer keeps it.
                if let Some(start) = start {
                    self.held_members.push((
                        index as u16,
                        Value::Delayed {
                            encoding: I::ENCODING,
                            bytes: self.inp.delayed(start),
                        },
                    ));
                }
                self.inp.end_member()?;
                pos = index + 1;
                continue;
            }
            self.open.push(Open::Sequence {
                ty,
                members,
                skip,
                base,
                held: (self.held_members.len(), self.held_elements.len()),
                reading: index,
                depth,
            });
            if let Some(start) = start {
                self.open.push(Open::Delayed { start });
            }
            if pointee == Pointee::Other {
                self.open.push(Open::Pointer);
            }
            if delayed || pointee == Pointee::Other || !in_place(member.ty, false) {
                return Ok(Step::Read(member.ty, skip || delayed));
            }
            let value = match self.start_here(member.ty, skip)? {
                Ok(value) => value,
                Err(step) => return Ok(step),
            };
            let Some(Open::Sequence { .. }) = self.open.pop() else {
                unreachable!("the member's SEQUENCE")
            };
            self.member_read(ty, members, skip, index, value)?;
            pos = index + 1;
        }
        self.drop_frame();
        for member in &members[pos..] {
            self.missing_member(member, skip)?;
        }
        self.inp.end_class()?;
        self.drop_frame();
        Ok(Step::Done(Value::Sequence(
            self.held_members.split_off(base),
        )))
    }

    /// `ReadChoiceSimple` / `SkipChoiceSimple`: the variant of the CHOICE `ty`; a read (not a skip)
    /// runs the class's variant hooks before its value (`hooks::pre_read_variant`).
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1482-1501
    fn start_choice(&mut self, ty: u16, variants: &'static [Member], skip: bool) -> R<Step> {
        self.push(FrameKind::Choice, ty, skip);
        self.inp.begin_choice()?;
        self.push(FrameKind::ChoiceVariant, NO_TYPE, skip);
        let index = self.inp.begin_variant(variants)?;
        let variant = &variants[index];
        self.set_member(variant);
        self.note_resolved(variant.ty);
        if !skip {
            super::hooks::pre_read_variant(ty, index, &self.frames)?;
        }
        self.open.push(Open::Choice {
            index: index as u16,
        });
        if !in_place(variant.ty, true) {
            return Ok(Step::Read(variant.ty, skip));
        }
        let value = match self.start_here(variant.ty, skip)? {
            Ok(value) => value,
            Err(step) => return Ok(step),
        };
        self.open.pop();
        self.variant_read(index as u16, value).map(Step::Done)
    }

    /// `ReadContainer` / `SkipContainer` of a SEQUENCE OF or (`set`) SET OF.
    // NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:1245-1274
    // NCBI reference (598d8ae6): c++/src/serial/objistrxml.cpp:1860-1875 (the XML stream's
    // `ReadContainer`: no array frame for a container without a name, `Input::ARRAY_FRAMES`)
    // NCBI reference (598d8ae6): c++/src/serial/objistrxml.cpp:1921-1979 (its
    // `ReadContainerContents`: an element frame only for an element type that will have no name,
    // `Input::element_frame`)
    fn start_list(&mut self, element: u16, set: bool, refs: bool, skip: bool) -> R<Step> {
        if I::ARRAY_FRAMES {
            self.push(FrameKind::Array, NO_TYPE, skip);
        }
        self.inp.begin_container(set)?;
        if I::element_frame(element) {
            self.push(FrameKind::ArrayElement, NO_TYPE, skip);
        }
        let numbers = match resolved(element).kind {
            // The elements of an INTEGER or REAL list are read as the numbers themselves (no
            // `Value` each: a PSSM holds thousands); they have no hook.
            // Each storage has its own loop (`integers`), which reads its elements with no
            // dispatch on the storage; `integer` checked the storage's range.
            Kind::Integer(Storage::Int4) => {
                Value::Int4s(self.integers(element, skip, |r, skip| {
                    Ok(r.integer_number(Storage::Int4, skip)?
                        .map(|value| value as i32))
                })?)
            }
            Kind::Integer(Storage::Int2) => {
                Value::Int4s(self.integers(element, skip, |r, skip| {
                    Ok(r.integer_number(Storage::Int2, skip)?
                        .map(|value| value as i32))
                })?)
            }
            Kind::Integer(Storage::Uint4) => {
                Value::Ints(self.integers(element, skip, |r, skip| {
                    r.integer_number(Storage::Uint4, skip)
                })?)
            }
            Kind::Integer(Storage::Int8) => {
                Value::Ints(self.integers(element, skip, |r, skip| {
                    r.integer_number(Storage::Int8, skip)
                })?)
            }
            Kind::Integer(storage @ (Storage::Position | Storage::UnsignedPosition)) => {
                self.positions(element, storage == Storage::Position, skip)?
            }
            Kind::Real => Value::Reals(self.reals(element, skip)?),
            _ => {
                let base = self.held_elements.len();
                return self.next_element(element, refs, skip, base);
            }
        };
        self.end_list(element)?;
        Ok(Step::Done(numbers))
    }

    /// The element frame left, the container's end, the array frame left (the frames of
    /// `start_list`).
    #[inline(always)]
    fn end_list(&mut self, element: u16) -> R<()> {
        if I::element_frame(element) {
            self.drop_frame();
        }
        self.inp.end_container()?;
        if I::ARRAY_FRAMES {
            self.drop_frame();
        }
        Ok(())
    }

    /// The next element of a SEQUENCE OF or SET OF of values (of `CRef<>`s, `refs`: each with the
    /// pointer forms; a `NULL` one is held as `Value::Null`, the empty `CRef<>` that NCBI's list
    /// holds: `Seq-descr { NULL }` is not empty, and the program that uses the list dereferences
    /// it or not, `Value::Null`); after the last, the element frame left, the container's end, the
    /// array frame left.
    fn next_element(&mut self, element: u16, refs: bool, skip: bool, base: usize) -> R<Step> {
        while self.inp.begin_element()? {
            let pointee = if refs {
                self.begin_pointer(element, skip)?
            } else {
                Pointee::This
            };
            if pointee == Pointee::Null {
                if !skip {
                    self.null_element = true;
                    if self.keep {
                        self.held_elements.push(Value::Null);
                    } else {
                        self.count_place(element);
                    }
                }
                self.inp.end_element()?;
                continue;
            }
            self.open.push(Open::List {
                element,
                refs,
                skip,
                base,
            });
            if pointee == Pointee::Other {
                self.open.push(Open::Pointer);
            }
            if pointee == Pointee::Other || !in_place(element, false) {
                return Ok(Step::Read(element, skip));
            }
            let value = match self.start_here(element, skip)? {
                Ok(value) => value,
                Err(step) => return Ok(step),
            };
            let Some(Open::List { .. }) = self.open.pop() else {
                unreachable!("the element's list")
            };
            self.element_read(element, refs, skip, value)?;
        }
        self.end_list(element)?;
        Ok(Step::Done(Value::List(self.held_elements.split_off(base))))
    }

    /// The elements of an INTEGER list of the type `element`, each read by `number` (one
    /// storage's `integer_number`: none when skipped) and kept when the values are (`keep`).
    /// Not inlined, as `reals`: the loop over a PSSM's scores keeps its own registers, which the
    /// walk of `start` around it would share (line RG-F3, PR 2: callgrind of `-in_pssm` text).
    #[inline(never)]
    fn integers<T>(
        &mut self,
        element: u16,
        skip: bool,
        number: impl Fn(&mut Self, bool) -> R<Option<T>>,
    ) -> R<Vec<T>> {
        // Read directly into the target list and shrink in place at the end rather than holding a
        // reader-owned buffer (a large PSSM's `scores` list holds over a million numbers, where a
        // separate held buffer doubles peak RSS).
        let (mut values, keep) = (Vec::new(), self.keep);
        while self.inp.begin_element()? {
            let number = if I::NAMED_TYPES {
                let count = self.begin_names(element, skip)?;
                let number = number(self, skip);
                self.end_names(count, number)?
            } else {
                number(self, skip)?
            };
            if let Some(value) = number {
                if keep {
                    values.push(value);
                }
            }
            self.inp.end_element()?;
        }
        values.shrink_to_fit();
        Ok(values)
    }

    /// The elements of a list of positions (`Storage::Position`, `signed`: a Dense-seg's starts;
    /// `Storage::UnsignedPosition`: a Dense-diag's), each read as NCBI's `Int4` or `Uint4` except
    /// a subject row's of a two-row Seq-align of a BLAST archive's results, which reads to
    /// 2^63 - 1 (`position_past`, asked only of a number past NCBI's storage: Owner 2026-11-30
    /// Q-LS-OUT=A). A Dense-seg's starts are kept as `Int4`s, as NCBI's storage holds them,
    /// until a start past it (from there on the list is kept as numbers, `Value::Ints`:
    /// `widened_starts`); a Dense-diag's as numbers, as every `Uint4` list (`position_numbers`).
    /// A list that is skipped or not kept is `unkept_positions`. Not inlined, as `integers`: the
    /// loop over the starts reads, checks against `Int4` once and keeps each start; whatever a
    /// start past `Int4`'s needs is in the cold functions it calls.
    #[inline(never)]
    fn positions(&mut self, element: u16, signed: bool, skip: bool) -> R<Value> {
        if skip || !self.keep {
            self.unkept_positions(element, signed, skip)?;
            return Ok(if signed {
                Value::Int4s(Vec::new())
            } else {
                Value::Ints(Vec::new())
            });
        }
        if !signed {
            return Ok(Value::Ints(self.position_numbers(
                element,
                false,
                Vec::new(),
            )?));
        }
        let mut starts = Vec::<i32>::new();
        while self.inp.begin_element()? {
            // (Each start is kept: the start's index is the count kept before it.)
            let index = starts.len();
            let start =
                self.position_element(element, true, |r, n, mark| match i32::try_from(n) {
                    Ok(start) => Ok(Ok(start)),
                    Err(_) => r.position_past(n, mark, index, true).map(Err),
                })?;
            match start {
                Ok(start) => starts.push(start),
                Err(wide) => return self.widened_starts(element, starts, wide),
            }
            self.inp.end_element()?;
        }
        starts.shrink_to_fit();
        Ok(Value::Int4s(starts))
    }

    /// The element of a list of positions (`positions`) that is read: its number to 2^63 - 1
    /// (`Input::read_position`) given to `check` with where it starts (`Input::number_mark`),
    /// inside the frames of its type's names (`begin_names`), which a refusal of `check` ends as
    /// a refusal of the read does.
    #[inline(always)]
    fn position_element<T>(
        &mut self,
        element: u16,
        signed: bool,
        check: impl FnOnce(&mut Self, i64, usize) -> R<T>,
    ) -> R<T> {
        let count = if I::NAMED_TYPES {
            self.begin_names(element, false)?
        } else {
            0
        };
        let mark = self.inp.number_mark();
        let read = match self.inp.read_position(signed) {
            Ok(n) => check(self, n, mark),
            Err(fail) => Err(fail),
        };
        if I::NAMED_TYPES {
            self.end_names(count, read)
        } else {
            read
        }
    }

    /// `n`, a position at `index` of a list of positions (`positions`) read from `mark`, when
    /// NCBI's `Int4` (`signed`) or `Uint4` holds it; else `position_past`.
    #[inline(always)]
    fn position_number(&mut self, n: i64, mark: usize, index: usize, signed: bool) -> R<i64> {
        let held = if signed {
            i32::try_from(n).is_ok()
        } else {
            u32::try_from(n).is_ok()
        };
        if held {
            Ok(n)
        } else {
            self.position_past(n, mark, index, signed)
        }
    }

    /// A position `n` at `index` of a list of positions (`positions`), read from `mark`, that
    /// NCBI's `Int4` (`signed`) or `Uint4` does not hold: one past it in a subject row of a
    /// two-row Seq-align of a BLAST archive's results (`wide_start`) is kept; any other (a
    /// negative one too: below `Int4`'s) ends as NCBI's reading ends (`Input::refuse_position`).
    #[cold]
    #[inline(never)]
    fn position_past(&mut self, n: i64, mark: usize, index: usize, signed: bool) -> R<i64> {
        if n >= 0
            && self.root == named::BLAST4_ARCHIVE
            && wide_start(&self.open, &self.frames, &self.held_members, index)
        {
            return Ok(n);
        }
        self.inp.refuse_position(mark, signed)
    }

    /// The Dense-seg starts `starts` read so far, then `first`, the first start past `Int4`'s,
    /// which a subject row keeps (`positions`): the element ended, the list from there on as
    /// numbers (`Value::Ints`).
    #[cold]
    #[inline(never)]
    fn widened_starts(&mut self, element: u16, mut starts: Vec<i32>, first: i64) -> R<Value> {
        let values = widened(&mut starts, first);
        self.inp.end_element()?;
        Ok(Value::Ints(self.position_numbers(element, true, values)?))
    }

    /// The elements of a kept list of positions as numbers, after `values` (`positions`): a
    /// Dense-diag's starts, or (`signed`) a Dense-seg's from its first start past `Int4`'s on.
    #[inline(never)]
    fn position_numbers(
        &mut self,
        element: u16,
        signed: bool,
        mut values: Vec<i64>,
    ) -> R<Vec<i64>> {
        while self.inp.begin_element()? {
            let index = values.len();
            let value = self.position_element(element, signed, |r, n, mark| {
                r.position_number(n, mark, index, signed)
            })?;
            values.push(value);
            self.inp.end_element()?;
        }
        values.shrink_to_fit();
        Ok(values)
    }

    /// A list of positions that is skipped (`skip`: `SkipSNumber` or `SkipUNumber` of each
    /// element, with no range) or read and not kept (`keep`: each element read and refused as a
    /// kept list's, at its index).
    #[inline(never)]
    fn unkept_positions(&mut self, element: u16, signed: bool, skip: bool) -> R<()> {
        let mut index = 0usize;
        while self.inp.begin_element()? {
            if skip {
                let count = if I::NAMED_TYPES {
                    self.begin_names(element, true)?
                } else {
                    0
                };
                let skipped = self.inp.skip_number(signed);
                if I::NAMED_TYPES {
                    self.end_names(count, skipped)?;
                } else {
                    skipped?;
                }
            } else {
                self.position_element(element, signed, |r, n, mark| {
                    r.position_number(n, mark, index, signed)
                })?;
            }
            index += 1;
            self.inp.end_element()?;
        }
        Ok(())
    }

    /// The elements of a REAL list of the type `element` (not inlined, as `integers`).
    #[inline(never)]
    fn reals(&mut self, element: u16, skip: bool) -> R<Vec<f64>> {
        // As `integers`: shrink in place rather than holding a reader-owned buffer.
        let (mut values, keep) = (Vec::new(), self.keep);
        while self.inp.begin_element()? {
            let number = if I::NAMED_TYPES {
                let count = self.begin_names(element, skip)?;
                let number = self.real_number(skip);
                self.end_names(count, number)?
            } else {
                self.real_number(skip)?
            };
            if let Some(value) = number {
                if keep {
                    values.push(value);
                }
            }
            self.inp.end_element()?;
        }
        values.shrink_to_fit();
        Ok(values)
    }

    /// An INTEGER of storage `storage` (`ReadStd`), or its skip (`SkipSNumber`, `SkipUNumber`).
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1697-1704
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1780-1808 (the skips of every size:
    // `SkipSNumber` for the signed ones, `SkipUNumber` for the unsigned ones)
    fn integer_value(&mut self, storage: Storage, skip: bool) -> R<Value> {
        Ok(self
            .integer_number(storage, skip)?
            .map_or(Value::Null, Value::Int))
    }

    /// `integer`'s number (`None` when skipped), for the lists that keep the numbers (no `Value`
    /// to make and drop for each element).
    #[inline(always)]
    fn integer_number(&mut self, storage: Storage, skip: bool) -> R<Option<i64>> {
        if skip {
            let unsigned = matches!(storage, Storage::Uint4 | Storage::UnsignedPosition);
            self.inp.skip_number(!unsigned)?;
            return Ok(None);
        }
        self.read_integer(storage).map(Some)
    }

    /// `ReadStd` of an INTEGER of storage `storage`. A position (`Storage::UnsignedPosition`: a
    /// Seq-interval's `from` or `to`) past 2^32 - 1 reads only in a subject row of a Std-seg of a
    /// BLAST archive's results (`wide_interval`); a Dense-seg's or Dense-diag's starts are lists
    /// (`positions`).
    #[inline(always)]
    pub(super) fn read_integer(&mut self, storage: Storage) -> R<i64> {
        let value = match storage {
            Storage::Int4 | Storage::Position => i64::from(self.inp.read_i32()?),
            Storage::Uint4 => i64::from(self.inp.read_u32()?),
            Storage::UnsignedPosition => {
                let (open, frames, held, root) = (
                    &self.open,
                    &self.frames,
                    (&self.held_members, &self.held_elements),
                    self.root,
                );
                let wide =
                    || root == named::BLAST4_ARCHIVE && wide_interval(open, frames, held.0, held.1);
                self.inp.read_unsigned_position(wide)?
            }
            Storage::Int8 => self.inp.read_i64()?,
            Storage::Int2 => {
                let value = self.inp.read_i32()?;
                if i16::try_from(value).is_err() {
                    return Err(throw_error(
                        READ_INT2,
                        self.inp.position(),
                        "integer overflow",
                    ));
                }
                i64::from(value)
            }
        };
        Ok(value)
    }

    /// `CEnumeratedTypeInfo::ReadEnum` / `SkipEnum` over `ReadEnum` of the stream: an exception
    /// gets the line of the type's `NCBI_RETHROW_SAME` (an end of the input stays one).
    // NCBI reference (598d8ae6): c++/src/serial/enumerated.cpp:416-432
    // (`SkipEnum`, 468-484, reads the value the same way and rethrows at :478.)
    pub(super) fn enum_number(
        &mut self,
        values: &'static [EnumValue],
        integer: bool,
        skip: bool,
    ) -> R<i32> {
        let items = EnumType { integer, values };
        let result = self.inp.read_enum(&items);
        result.map_err(|fail| enum_error(fail, skip))
    }

    /// `ReadDouble` / `SkipFNumber`.
    fn real(&mut self, skip: bool) -> R<Value> {
        Ok(self.real_number(skip)?.map_or(Value::Null, Value::Real))
    }

    /// `real`'s number (`None` when skipped), for the lists that keep the numbers.
    fn real_number(&mut self, skip: bool) -> R<Option<f64>> {
        if skip {
            self.inp.skip_real()?;
            return Ok(None);
        }
        Ok(Some(self.inp.read_real()?))
    }

    /// `ReadString` (`ReadStringStore`) / `SkipString` of a string of `kind`, with NCBI's posts.
    /// Each post is given to the sink when the string's reader makes it, with the stack trace
    /// (`GetStackTrace()`) that NCBI's message names (`posted`).
    /// A string that is read and not kept (`keep`) is read into one buffer of the reader
    /// (`unkept`, emptied after each), and is empty.
    /// Inlined into its callers: for the many short strings of values not kept, the call
    /// cost more than the body (ann50000: +3.2 M Ir as a call).
    #[inline(always)]
    pub(super) fn string(&mut self, kind: StringKind, skip: bool) -> R<Vec<u8>> {
        let keep = self.keep;
        self.string_with_keep(kind, skip, keep)
    }

    /// Reads a string and always keeps its bytes, even while `self.keep` is false
    /// ([`ObjectStream::read_typed_member`]).
    #[inline(always)]
    pub(super) fn string_kept(&mut self, kind: StringKind) -> R<Vec<u8>> {
        self.string_with_keep(kind, false, true)
    }

    #[inline(always)]
    fn string_with_keep(&mut self, kind: StringKind, skip: bool, keep: bool) -> R<Vec<u8>> {
        let TypedReader {
            inp,
            frames,
            posts,
            outer,
            utf8_once,
            unkept,
            ..
        } = self;
        let mut trace = None;
        let post =
            &mut |post: StringPost<'_>| posted(post, frames, outer, utf8_once, posts, &mut trace);
        if skip {
            inp.skip_string(kind, post)?;
            return Ok(Vec::new());
        }
        if !keep {
            let read = inp.read_string(kind, unkept, post);
            unkept.clear();
            read?;
            return Ok(Vec::new());
        }
        let mut out = Vec::new();
        inp.read_string(kind, &mut out, post)?;
        Ok(out)
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:610-614
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1554-1565
    // (A `std::exception` changes no state of the stream; the end of the data inside the bytes
    // and the stream's own errors leave it failed, and the block then posts nothing.)
    /// `ReadBytes` / `SkipByteBlock` of an OCTET STRING. A `std::exception` that leaves the byte
    /// block (its reserve, `asn_input::reserve`) passes its destructor with the stream in a good
    /// state, which posts that the block was not ended before the exception goes on.
    fn octets(&mut self, skip: bool) -> R<Value> {
        if skip {
            self.inp.skip_octets()?;
            return Ok(Value::Null);
        }
        let value = self.inp.read_octets();
        if matches!(value, Err(Fail::OutOfMemory | Fail::Std(_))) {
            self.inp.drain_posts(&mut self.posts);
            self.posts.post(Post::UnendedByteBlock);
        }
        Ok(Value::Octets(value?))
    }
}

/// `GetStackTrace()` of the frames `frames`: the path of the object being read
/// (`PssmWithParameters.pssm.query.seq.descr.E.comment`), by the one writer of NCBI's object
/// stack path. Below the object of a hand grammar (`outer`, `ObjectStream::read_value`), its root
/// and steps come first, and every frame adds its step.
fn stack_trace(frames: &[Frame], outer: &Option<(u16, Vec<StackStep<'static>>)>) -> String {
    let step = |frame: &Frame| match frame.kind {
        FrameKind::ClassMember | FrameKind::ChoiceVariant => {
            frame.member_name().map(StackStep::Member)
        }
        FrameKind::ArrayElement => Some(StackStep::Element),
        _ => None,
    };
    match outer {
        Some((root, steps)) => object_stack_trace(
            super::type_info(*root).name(),
            steps.iter().copied().chain(frames.iter().filter_map(step)),
        ),
        None => object_stack_trace(
            frames.first().and_then(Frame::type_name).unwrap_or("?"),
            frames.iter().skip(1).filter_map(step),
        ),
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1855-1897 (cited at
// `report::serial::encoder::ReplacedChar`)
// NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:296-310 (cited at
// `asn_input::utf8_tag_message`)
/// What reading a string posted (`TypedReader::string`), given to `posts` with the stack trace of
/// `frames` (below `outer`) that NCBI's message names; the warning of a UTF8String tag only the
/// first time (`utf8_once`). The trace is made at the string's first post (`trace`), which every
/// post of the string names.
#[cold]
#[inline(never)]
fn posted(
    post: StringPost<'_>,
    frames: &[Frame],
    outer: &Option<(u16, Vec<StackStep<'static>>)>,
    utf8_once: &mut Utf8TagOnce,
    posts: &mut dyn PostSink,
    trace: &mut Option<String>,
) {
    let mut stack = || {
        trace
            .get_or_insert_with(|| stack_trace(frames, outer))
            .clone()
    };
    match post {
        StringPost::BadChar {
            position,
            byte,
            string,
            fixed,
        } => posts.post(Post::BadChar(ReplacedChar {
            trace: stack(),
            byte,
            position,
            string: string.clone(),
            fixed,
        })),
        StringPost::Utf8Tag => {
            if utf8_once.first() {
                posts.post(Post::Utf8Tag(stack()));
            }
        }
    }
}

/// What `CEnumeratedTypeInfo::ReadEnum` (`SkipEnum`, `skip`) makes of `fail`: its
/// `NCBI_RETHROW_SAME` line.
#[cold]
#[inline(never)]
fn enum_error(fail: Fail, skip: bool) -> Fail {
    let (line, function) = if skip {
        (478, "ncbi::CEnumeratedTypeInfo::SkipEnum")
    } else {
        (428, "ncbi::CEnumeratedTypeInfo::ReadEnum")
    };
    let rethrow = |e: NcbiException| {
        e.rethrow_same(
            "src/serial/enumerated.cpp",
            line,
            function,
            "invalid enum value",
        )
    };
    match fail {
        Fail::Serial(e) => Fail::serial(rethrow(e.exception())),
        Fail::Exception(e) => Fail::exception(rethrow(*e)),
        other => other,
    }
}

/// Whether `fail` is the `eMissingValue` of the XML stream (`read_xml::MISSING_VALUE`).
pub(super) fn is_missing_value(fail: &Fail) -> bool {
    matches!(fail, Fail::Serial(e) if e.kind() == MISSING_VALUE)
}

/// Whether the walk starts a value of the type `ty` where its holder meets it
/// (`TypedReader::start_here`): any type but a SEQUENCE and a SEQUENCE OF or SET OF, whose
/// members or elements `start` reads through the walk (`next_member`, `next_element`), and, as
/// a CHOICE's `variant`, but a CHOICE, whose variant `start_choice` would start in place in its
/// turn. The `start` called in place so never calls another in place: LOSAT's stack holds at most
/// a member's, a CHOICE's and a variant's `start` at once, however deep the value nests.
#[inline(always)]
fn in_place(ty: u16, variant: bool) -> bool {
    let place = if variant {
        super::IN_PLACE_VARIANT
    } else {
        super::IN_PLACE_MEMBER
    };
    super::FACTS[usize::from(ty)].place & place != 0
}

/// The type `ty` refers to after its aliases (the index of `resolved(ty)`,
/// [`super::Facts::target`]): the type of its frames and of the hooks, and what the hand grammar
/// checks a frame's value by (`asn_text_reader::Frame`, debug builds).
pub(crate) fn alias_target(ty: u16) -> u16 {
    super::FACTS[usize::from(ty)].target
}
