//! The one generic writer of the values of the table (`Value`, read by `read`) over an
//! `Encoder`: what NCBI's object stream writes of the object that its reader read, so that
//! psiblast's `-out_pssm`, the search strategy's request and the object manager's messages write
//! every member of a PSSM file as NCBI does (line RG item D3-2). The typed writers that own a part
//! of the value keep it: a Seq-id is written by the Seq-id model's writer
//! (`report::seqid::SeqId::Db`), whose model the reader's hook stored (`Value::SeqId`).
//!
//! NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:687-714
//! A member is written when it is set (`WriteMember` skips an OPTIONAL member that is not set,
//! and a DEFAULT member only when it was not set: a DEFAULT member that was read is written,
//! whatever its value, member.cpp:973-1013), so the members of a SEQUENCE value are those that
//! the reader set, in module order. NCBI writes an ENUMERATED value by its name and an INTEGER
//! with named values by its name when it has one, else by its number (`WriteEnum`,
//! objostrasn.cpp:113-131); the C++ storage of an INTEGER decides `WriteInt4`, `WriteUint4` or
//! `WriteInt8` (the same decimal digits in ASN.1 text). A value nests to any depth (the reader
//! reads any depth), so it is written from a list on the heap, never by a recursion as deep as
//! the nest. Before a step of that list (a value opened, one call of the encoder, one element of a
//! list of numbers or texts) a writer of a long document hands the encoder's final bytes on once it
//! holds a given number of bytes and goes on (`ValueWriter::write`, `write_steps`), inside a value
//! as between values and inside a list as between lists, so that the bytes held stay few whatever
//! the depth and size of one value. Where the encoder has met an error by then (the document is not
//! written, or not past the error: NCBI's stream throws there), the writer stops instead, so that
//! the bytes after the error are as few.

use super::{resolved, type_info, Encoding, Kind, Member, Storage, StringKind, TextRun, Value};
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::encoder::{write_octets, Encoder, Traced};

/// What is left to write: a value of a type, or one call of the encoder.
enum Step<'a> {
    Value(u16, &'a Value),
    /// A member (`Encoder::member`, or a delay buffer read first: `update_member`) and its value.
    Member(&'static Member, u8, &'a Value),
    EndMember,
    EndSequence,
    /// An element of a list (`Encoder::element`) and its value, of the type.
    Element(u16, &'a Value),
    /// An element of a list of `CRef<>`s of the type (the list's element type) that holds no
    /// object (`Encoder::null_element`).
    NullElement(u16),
    /// The elements of a list of INTEGER of Int2 or Int4 storage, of the type, that are left to
    /// write (`Value::Int4s`, `write_numbers`).
    Int4s(u16, &'a [i32]),
    /// Those of a list of INTEGER of Uint4 or Int8 storage (`Value::Ints`).
    Ints(u16, &'a [i64]),
    /// Those of a list of REAL (`Value::Reals`).
    Reals(u16, &'a [f64]),
    /// The elements of a run of a `Value::Texts`, of the type, from the text at the index
    /// (`write_texts`).
    Texts(u16, &'a TextRun, u64),
    EndList,
    EndVariant,
    EndNamed,
}

/// The tag of the member or variant at `position` of its type: NCBI's automatic tags, the position
/// from 0 (`scripts/asn_spec_gen.py` stops on any other tag and on a position over 255).
fn automatic_tag(position: u16) -> u8 {
    u8::try_from(position).expect("the table's positions are tags of one byte")
}

/// Writes `value`, a value of the type `ty` of the table, with `enc` (as the value of the member
/// or element that the caller opened, or of a document that it began).
///
/// Out of line: the making and the freeing of the writer's list stay in this function, one per
/// encoder, not in each of its many callers.
#[inline(never)]
pub(crate) fn write_value<E: Encoder>(enc: &mut E, ty: u16, value: &Value) {
    ValueWriter::new().write(enc, ty, value, usize::MAX, |_| {});
}

/// The writer of values one after another (`write_value` of each, the elements of a list that
/// the caller writes itself: the Seq-aligns of a Seq-annot): the list of what is left to write is
/// made once and kept for the next value.
pub(crate) struct ValueWriter<'a> {
    todo: Vec<Step<'a>>,
}

impl<'a> ValueWriter<'a> {
    pub(crate) fn new() -> Self {
        ValueWriter { todo: Vec::new() }
    }

    /// `write_value` of `value`, a value of the type `ty`, with `hand_on(enc)` before a step once
    /// the encoder holds `every` bytes, then each time it holds `every` more than it kept after the
    /// last `hand_on`, and at least twice what it kept (the caller hands the encoder's final bytes
    /// on: `Encoder::flush_to`). Each element of a list is a step, a number or a text too, and so is
    /// each step of the value of a delayed member that is read before it is written
    /// (`update_member`); the same test is made between the parts of an OCTET STRING
    /// (`write_leaf`). Where the encoder has an error at such a step (`Encoder::error`: the
    /// document is not written past it), the steps stop there and the value is left unfinished:
    /// false (else true), and a caller writing more values stops too.
    ///
    /// A `hand_on` looks back over and moves what the encoder keeps: its current line, whose
    /// indentation grows with the depth (2 bytes a level in ASN.1 text). Taking at least as many new
    /// bytes as it kept before the next one bounds that work by twice the bytes written, whatever
    /// the length of the line; `every` alone would repeat a line longer than `every` once each
    /// `every` bytes (O(depth^3) at a nest of lines of O(depth) bytes).
    pub(crate) fn write<E: Encoder>(
        &mut self,
        enc: &mut E,
        ty: u16,
        value: &'a Value,
        every: usize,
        mut hand_on: impl FnMut(&mut E),
    ) -> bool {
        self.todo.clear();
        self.todo.push(Step::Value(ty, value));
        write_steps(&mut self.todo, enc, every, &mut hand_on)
    }
}

/// The steps of `todo` until none is left (true), with the `hand_on(enc)` of `ValueWriter::write`
/// before a step once the encoder holds `every` bytes, then each time it holds `every` more than it
/// kept after the last one and at least twice what it kept. The hook runs in the check before each
/// step: one that does not come back here (an element of a list of numbers or texts, a step of the
/// value of a delayed member read before it is written) gets it too. Where the encoder has an error
/// there, the check stops the steps instead (false): its bytes after the error, which no caller
/// writes (a writer that hands bytes on stops at the error: `Spill`), stay below what the hook
/// would have handed on, and the error costs no check where the encoder holds fewer bytes.
///
/// Out of line, its hook behind a reference: one per encoder, whatever its callers do between two
/// calls, so that the steps are compiled into it once.
#[inline(never)]
fn write_steps<'a, E: Encoder>(
    todo: &mut Vec<Step<'a>>,
    enc: &mut E,
    every: usize,
    hand_on: &mut dyn FnMut(&mut E),
) -> bool {
    let mut limit = every;
    let whole = write_until_with(todo, enc, &mut |enc: &mut E| {
        if enc.buffered() < limit {
            return false;
        }
        if enc.error().is_some() {
            return true;
        }
        hand_on(enc);
        let kept = enc.buffered();
        limit = kept.saturating_add(every.max(kept));
        false
    });
    debug_assert!(
        whole || enc.error().is_some(),
        "the steps stop only at an error"
    );
    whole
}

/// `write_value` until `stop(enc)` holds before a step (`write_until_with`): whether the value was
/// written whole.
fn write_until<E: Encoder>(
    enc: &mut E,
    ty: u16,
    value: &Value,
    mut stop: impl FnMut(&mut E) -> bool,
) -> bool {
    write_until_with(&mut vec![Step::Value(ty, value)], enc, &mut stop)
}

/// The steps of `todo` until none is left (true) or `before(enc)` holds before one (false; `todo`
/// keeps the steps left). A step that opens a member or an element opens its value too. Each
/// element of a list of numbers or texts is a step (`write_numbers`, `write_texts`), and so is each
/// step of the value of a delayed member read before it is written (`update_member`), whose steps
/// left are not kept: a stop there is final (`failed_stream_text` and `write_steps` at an error
/// stop, and do not go on).
fn write_until_with<'a, E: Encoder, F: FnMut(&mut E) -> bool>(
    todo: &mut Vec<Step<'a>>,
    enc: &mut E,
    before: &mut F,
) -> bool {
    while let Some(next) = todo.pop() {
        if before(enc) {
            todo.push(next);
            return false;
        }
        let (ty, value) = match next {
            Step::Value(ty, value) => (ty, value),
            Step::Member(member, tag, value) => {
                if let Some((encoding, bytes)) = other_format(enc, value) {
                    if !update_member(enc, member, tag, encoding, bytes, before) {
                        return false;
                    }
                    continue;
                }
                enc.member(member.name(), tag);
                todo.push(Step::EndMember);
                (member.ty, value)
            }
            Step::Element(ty, value) => {
                enc.element();
                (ty, value)
            }
            Step::Int4s(element, numbers) => {
                if !write_numbers(enc, element, numbers, before, todo) {
                    return false;
                }
                continue;
            }
            Step::Ints(element, numbers) => {
                if !write_numbers(enc, element, numbers, before, todo) {
                    return false;
                }
                continue;
            }
            Step::Reals(element, numbers) => {
                if !write_numbers(enc, element, numbers, before, todo) {
                    return false;
                }
                continue;
            }
            Step::Texts(element, run, first) => {
                if !write_texts(enc, element, run, first, before, todo) {
                    return false;
                }
                continue;
            }
            Step::EndMember => {
                enc.end_member();
                continue;
            }
            Step::EndSequence => {
                enc.end_sequence();
                continue;
            }
            Step::NullElement(element) => {
                enc.null_element(type_info(element).name());
                continue;
            }
            Step::EndList => {
                enc.end_list();
                continue;
            }
            Step::EndVariant => {
                enc.end_variant();
                continue;
            }
            Step::EndNamed => {
                enc.end_named();
                continue;
            }
        };
        open(enc, ty, value, before, todo);
    }
    true
}

/// The format and the bytes of `value`, the value of a member, when it is a delay buffer of another
/// format than the stream's, which is read before it is written (`update_member`); a buffer of the
/// stream's format is copied (`open`).
fn other_format<'v, E: Encoder>(enc: &E, value: &'v Value) -> Option<(Encoding, &'v [u8])> {
    match value {
        Value::Delayed { encoding, bytes } if enc.data_format() != Some(*encoding) => {
            Some((*encoding, bytes.as_slice()))
        }
        _ => None,
    }
}

// NCBI reference (598d8ae6): c++/src/serial/member.cpp:1084-1103
// NCBI reference (598d8ae6): c++/src/serial/delaybuf.cpp:63-84
/// A delayed member `member` (at `tag`) that the reader kept as the `bytes` of `encoding`
/// (`Value::Delayed`), of another format than the stream's (a stream of that format copies them:
/// `open`, `Encoder::delayed`): NCBI's `WriteLongMember` reads them first (`CDelayBuffer::Update`:
/// `read::read_delayed`, a stream of their format under the frames of the member), before
/// `WriteClassMember` starts the member, then writes the value read. That read posts where NCBI's
/// skip did not: a VisibleString byte replaced by `#` (803.7), which NCBI posts before the member
/// (`Encoder::delayed_posts`), then writes the `#`. A read that fails (a number past its storage)
/// is NCBI's exception, which leaves the writer there (`Encoder::delayed_read_failed`); one that
/// fails otherwise, or posts another message, is not written (`Encoder::unread_delayed`).
///
/// The value read is written by the steps of `write_until_with`, `before(enc)` before each:
/// whether it was written whole (false: `before` held before one, and the rest is not written).
fn update_member<E: Encoder, F: FnMut(&mut E) -> bool>(
    enc: &mut E,
    member: &'static Member,
    tag: u8,
    encoding: Encoding,
    bytes: &[u8],
    before: &mut F,
) -> bool {
    use super::read::ReadError;
    use crate::report::serial::encoder::DelayedReadError;
    let (class, delayed) = super::delayed_member(member.ty);
    let (value, posts) = super::read::read_delayed(encoding, bytes, class, delayed);
    let value = match value {
        Ok(value) => value,
        Err(ReadError::Serial(exception)) => {
            enc.delayed_read_failed(&DelayedReadError::Serial(exception));
            return true;
        }
        Err(ReadError::Exception(exception)) => {
            enc.delayed_read_failed(&DelayedReadError::Other(exception));
            return true;
        }
        Err(_) => {
            unread_member(enc, member, tag);
            return true;
        }
    };
    if !posts.is_empty() {
        let replaced: Option<Vec<_>> = posts
            .into_iter()
            .map(|post| match post {
                super::read::Post::BadChar(replaced) => Some(replaced),
                _ => None,
            })
            .collect();
        let Some(replaced) = replaced else {
            unread_member(enc, member, tag);
            return true;
        };
        enc.delayed_posts(&replaced);
    }
    enc.member(member.name(), tag);
    if !write_until_with(&mut vec![Step::Value(member.ty, &value)], enc, before) {
        return false;
    }
    enc.end_member();
    true
}

/// The member `member` (at `tag`) that LOSAT does not write (`Encoder::unread_delayed`).
fn unread_member<E: Encoder>(enc: &mut E, member: &'static Member, tag: u8) {
    enc.member(member.name(), tag);
    enc.unread_delayed();
    enc.end_member();
}

// NCBI reference (598d8ae6): c++/src/serial/member.cpp:1094-1103
// NCBI reference (598d8ae6): c++/src/serial/delaybuf.cpp:63-84
/// What a write of `value`, a value of the type `ty`, by a stream of the format `written` leaves
/// of it: NCBI's writer reads each delay buffer of another format into the object
/// (`CDelayBuffer::Update` parses it in place, `update_member`), so every later write of the
/// object, in any format, writes the values read; a buffer of `written`'s format stays, which a
/// later stream of that format copies. A buffer whose read fails stays too (NCBI's writer stops
/// with its exception there, before any later write). What the read posts is the first write's
/// (`Encoder::delayed_posts`), not kept. The values read are walked too: a delayed member inside
/// them is a buffer of their format.
pub(crate) fn update_delayed(ty: u16, value: &mut Value, written: Encoding) {
    let mut todo = vec![(ty, value)];
    while let Some((ty, value)) = todo.pop() {
        if let Value::Delayed { encoding, bytes } = &*value {
            if *encoding == written {
                continue;
            }
            let (class, member) = super::delayed_member(ty);
            let (read, _) = super::read::read_delayed(*encoding, bytes, class, member);
            let Ok(read) = read else {
                continue;
            };
            *value = read;
            todo.push((ty, value));
            continue;
        }
        match (&type_info(ty).kind, value) {
            (Kind::Alias(target), value) => todo.push((*target, value)),
            (Kind::Sequence(span), Value::Sequence(set)) => {
                let members = span.members();
                for (position, value) in set.iter_mut() {
                    todo.push((members[usize::from(*position)].ty, value));
                }
            }
            (Kind::Choice(span), Value::Choice(index, value)) => {
                todo.push((span.members()[usize::from(*index)].ty, &mut **value));
            }
            (Kind::List { element, .. }, Value::List(items)) => {
                todo.extend(items.iter_mut().map(|item| (*element, item)));
            }
            _ => {}
        }
    }
}

/// `value` as one document of its type (an object written to a stream after `MSerial_AsnText`:
/// `WriteFileHeader`, the object, `EndOfWrite` and the separator), for the named type `ty`.
#[cfg(any(test, losat_fuzz))]
pub(crate) fn write_document<E: Encoder>(enc: &mut E, ty: u16, value: &Value) {
    write_document_until(enc, ty, value, |_| false);
}

/// `write_document` until `stop(enc)` holds before a step (`write_until`); the document's end
/// only when the value was written whole.
fn write_document_until<E: Encoder>(
    enc: &mut E,
    ty: u16,
    value: &Value,
    stop: impl FnMut(&mut E) -> bool,
) {
    enc.begin_document(type_info(ty).name());
    if write_until(enc, ty, value, stop) {
        enc.end_document();
    }
}

/// What an output stream that has failed gets of `value` written as a document of the named type
/// `ty` (an object written after `MSerial_AsnText` in a message of NCBI's diagnostic stream after
/// it failed, `objmgr::annot_index`): the bytes that NCBI's buffer held when it first wrote to
/// the stream, which throws (`out_buffer::OutBuffer::first_write`): the document without the end of
/// line after it when it fits the buffer of 4096 bytes, else its start, cut where the buffer first
/// flushed. NCBI's writing stops there: the first pass follows its buffer to find how many bytes it
/// held (`Traced`), the second writes those bytes as they were then
/// (`AsnTextEncoder::failed_after`: a string's wrap that would come later inserts no end of line
/// before the cut). Both stop at the cut, so the text in memory is the cut and at most one step
/// more.
pub(crate) fn failed_stream_text(ty: u16, value: &Value) -> Vec<u8> {
    let mut out = Vec::new();
    let mut traced = Traced::new(AsnTextEncoder::new(&mut out), 0);
    write_document_until(&mut traced, ty, value, |enc| enc.first_write().is_some());
    let held = traced.first_write().unwrap_or(0) as usize;
    drop(traced);
    out.clear();
    // The same encoder as the first pass (`Traced` writes NCBI's `#` for a byte that the stream
    // replaces), so both passes write the same bytes up to the cut.
    let mut traced = Traced::new(AsnTextEncoder::failed_after(&mut out, held), 0);
    write_document_until(&mut traced, ty, value, |enc| enc.held_len() >= held);
    drop(traced);
    out.truncate(held);
    out
}

/// Writes what `value` starts with and leaves the rest to `todo` (in the reverse order of the
/// calls). An OCTET STRING is written whole, `before(enc)` between its parts (`write_leaf`).
fn open<'a, E: Encoder, F: FnMut(&mut E) -> bool>(
    enc: &mut E,
    ty: u16,
    value: &'a Value,
    before: &mut F,
    todo: &mut Vec<Step<'a>>,
) {
    let info = type_info(ty);
    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:716-733 (cited at
    // `AsnTextEncoder::delayed`): the delay buffer is written in place of the member's value,
    // without its type. Only a SEQUENCE's member holds one, and a buffer of another format is read
    // before the member starts (`update_member`), so a buffer here is of the stream's format.
    if let Value::Delayed { encoding, bytes } = value {
        debug_assert_eq!(enc.data_format(), Some(*encoding), "{}", info.name());
        enc.delayed(bytes);
        return;
    }
    // A named type that is not a SEQUENCE or a CHOICE (an alias, a SEQUENCE OF or SET OF, an
    // ENUMERATED, an INTEGER, a string) is written inside `begin_named` (`WriteNamedType`,
    // objostr.cpp:742-756); the SEQUENCE and CHOICE calls carry their names.
    if let Kind::Alias(target) = info.kind {
        enc.begin_named(info.name());
        todo.push(Step::EndNamed);
        todo.push(Step::Value(target, value));
        return;
    }
    if let Value::SeqId(id) = value {
        crate::report::seqid::SeqId::Db(id).write(enc);
        return;
    }
    match (&info.kind, value) {
        (Kind::Sequence(span), Value::Sequence(set)) => {
            let members = span.members();
            enc.begin_sequence(info.name());
            todo.push(Step::EndSequence);
            for (position, value) in set.iter().rev() {
                let member = &members[usize::from(*position)];
                todo.push(Step::Member(member, automatic_tag(*position), value));
            }
        }
        (Kind::Choice(span), Value::Choice(index, value)) => {
            let variant = &span.members()[usize::from(*index)];
            enc.variant(info.name(), variant.name(), automatic_tag(*index));
            todo.push(Step::EndVariant);
            todo.push(Step::Value(variant.ty, value));
        }
        (kind, value) => {
            let named = !info.name().is_empty();
            if named {
                enc.begin_named(info.name());
            }
            if let Kind::List { element, set, refs } = kind {
                enc.begin_list(*set);
                if named {
                    todo.push(Step::EndNamed);
                }
                todo.push(Step::EndList);
                push_elements(*element, *refs, value, todo);
                return;
            }
            write_leaf(enc, kind, value, before);
            if named {
                enc.end_named();
            }
        }
    }
}

/// The elements of a SEQUENCE OF or SET OF value of `element`s (of `CRef<>`s, `refs`), left to
/// `todo`: a step for each value of a list, for the numbers of a list of INTEGER or REAL
/// (`write_numbers`) and for each run of texts (`write_texts`). An element of `CRef<>`s that the
/// reader kept empty (`Value::Null`) is NCBI's throw (`Encoder::null_element`).
fn push_elements<'a>(element: u16, refs: bool, value: &'a Value, todo: &mut Vec<Step<'a>>) {
    match value {
        Value::List(items) => {
            for item in items.iter().rev() {
                if refs && matches!(item, Value::Null) {
                    todo.push(Step::NullElement(element));
                    continue;
                }
                todo.push(Step::Element(element, item));
            }
        }
        Value::Int4s(numbers) => todo.push(Step::Int4s(element, numbers)),
        Value::Ints(numbers) => todo.push(Step::Ints(element, numbers)),
        Value::Reals(numbers) => todo.push(Step::Reals(element, numbers)),
        Value::Texts(runs) => {
            todo.extend(runs.iter().rev().map(|run| Step::Texts(element, run, 0)));
        }
        _ => unreachable!("a SEQUENCE OF or SET OF value is a list"),
    }
}

/// The elements of `numbers`, numbers of the type `ty` (`write_number`): the first at once, each
/// other once `before(enc)` does not hold (false when it holds: the numbers left go back to
/// `todo`).
fn write_numbers<'a, N: ListNumber, E: Encoder, F: FnMut(&mut E) -> bool>(
    enc: &mut E,
    ty: u16,
    numbers: &'a [N],
    before: &mut F,
    todo: &mut Vec<Step<'a>>,
) -> bool {
    for (at, &number) in numbers.iter().enumerate() {
        if at > 0 && before(enc) {
            todo.push(N::step(ty, &numbers[at..]));
            return false;
        }
        enc.element();
        write_number(enc, ty, number.number());
    }
    true
}

/// The texts of `run`, from the one at `first`, as elements of the type `element`: Seq-ids (a
/// CHOICE) or strings, each made, written and dropped. The first is written at once, each other
/// once `before(enc)` does not hold (false when it holds: the texts left go back to `todo`).
fn write_texts<'a, E: Encoder, F: FnMut(&mut E) -> bool>(
    enc: &mut E,
    element: u16,
    run: &'a TextRun,
    first: u64,
    before: &mut F,
    todo: &mut Vec<Step<'a>>,
) -> bool {
    let seq_ids = matches!(resolved(element).kind, Kind::Choice(_));
    let mut buffer = Vec::new();
    for index in first..run.texts() {
        if index > first && before(enc) {
            todo.push(Step::Texts(element, run, index));
            return false;
        }
        let text = run.text(index, &mut buffer);
        enc.element();
        if seq_ids {
            let id = crate::seqid::parse::seq_id_from_text(
                text,
                crate::seqid::accguide::parse_flags::ANY_RAW,
                &mut |_| {},
            )
            .expect("a text that the modifier checked when it made the list");
            write_value(enc, element, &Value::SeqId(std::sync::Arc::new(id)));
        } else {
            write_value(enc, element, &Value::Str(text.to_vec()));
        }
    }
    true
}

/// A number of a list that the reader kept as the numbers (`Value::Int4s`, `Ints`, `Reals`).
#[derive(Clone, Copy)]
enum Number {
    Int(i64),
    Real(f64),
}

/// The numbers of a list that the reader kept as the numbers, in their storage.
trait ListNumber: Copy {
    /// The number to write.
    fn number(self) -> Number;
    /// The step that writes `numbers`, the numbers of the type `ty` left to write.
    fn step(ty: u16, numbers: &[Self]) -> Step<'_>;
}

impl ListNumber for i32 {
    fn number(self) -> Number {
        Number::Int(i64::from(self))
    }
    fn step(ty: u16, numbers: &[i32]) -> Step<'_> {
        Step::Int4s(ty, numbers)
    }
}

impl ListNumber for i64 {
    fn number(self) -> Number {
        Number::Int(self)
    }
    fn step(ty: u16, numbers: &[i64]) -> Step<'_> {
        Step::Ints(ty, numbers)
    }
}

impl ListNumber for f64 {
    fn number(self) -> Number {
        Number::Real(self)
    }
    fn step(ty: u16, numbers: &[f64]) -> Step<'_> {
        Step::Reals(ty, numbers)
    }
}

/// An element of a list of numbers of the type `ty`, inside the named types of its aliases (the
/// reader read it under `resolved(ty)`).
fn write_number<E: Encoder>(enc: &mut E, mut ty: u16, number: Number) {
    let mut named = 0;
    let kind = loop {
        let info = type_info(ty);
        if !info.name().is_empty() {
            enc.begin_named(info.name());
            named += 1;
        }
        match info.kind {
            Kind::Alias(target) => ty = target,
            ref kind => break kind,
        }
    };
    match (kind, number) {
        (Kind::Integer(storage), Number::Int(number)) => write_int(enc, *storage, number),
        (Kind::Real, Number::Real(number)) => enc.real(number),
        _ => unreachable!("a list of numbers of INTEGER or REAL"),
    }
    for _ in 0..named {
        enc.end_named();
    }
}

/// An INTEGER of the C++ storage `storage` (`WriteInt4`, `WriteUint4`, `WriteInt8`): a number
/// that an Int4 holds as `WriteInt4` writes it, any other (a Uint4's above 2^31 - 1, a BLAST
/// archive's subject position of 2^31 or more, `Storage::Position` and
/// `Storage::UnsignedPosition`) as `WriteInt8` (the bytes of an INTEGER do not depend on its
/// storage: the same for a number that both hold).
fn write_int<E: Encoder>(enc: &mut E, storage: Storage, number: i64) {
    match storage {
        Storage::Int2
        | Storage::Int4
        | Storage::Uint4
        | Storage::Position
        | Storage::UnsignedPosition => match i32::try_from(number) {
            Ok(number) => enc.int(number),
            Err(_) => enc.big_int(number),
        },
        Storage::Int8 => enc.big_int(number),
    }
}

/// A value of a type that holds no other values. `before(enc)` is called between the parts of an
/// OCTET STRING (`encoder::write_octets`), where it hands the encoder's final bytes on; a stop that
/// it asks for there comes at the next step, whose `before` asks for it again.
fn write_leaf<E: Encoder, F: FnMut(&mut E) -> bool>(
    enc: &mut E,
    kind: &Kind,
    value: &Value,
    before: &mut F,
) {
    match (kind, value) {
        (Kind::Integer(storage), Value::Int(number)) => write_int(enc, *storage, *number),
        // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:113-131
        // NCBI reference (598d8ae6): c++/src/serial/enumerated.cpp:235-237 (`ValueToName`)
        // `FindNameEx` takes the last name of the value in module order (each insert replaces
        // the one before); the reader takes an ENUMERATED number only when it has a name.
        (Kind::Enumerated { integer, values }, Value::Enum(number)) => {
            let name = values
                .values()
                .iter()
                .rev()
                .find(|value| value.value == *number)
                .map(|value| value.name());
            match (name, integer) {
                (Some(name), false) => enc.enumerated(name, *number),
                (Some(name), true) => enc.named_int(name, *number),
                (None, true) => enc.int(*number),
                (None, false) => {
                    unreachable!("an ENUMERATED value that the reader read has a name")
                }
            }
        }
        (Kind::Boolean, Value::Bool(value)) => enc.boolean(*value),
        (Kind::Null, Value::Null) => enc.null(),
        (Kind::Real, Value::Real(value)) => enc.real(*value),
        (Kind::String(StringKind::Visible), Value::Str(text)) => enc.visible_str(text),
        (Kind::String(StringKind::Store), Value::Str(text)) => enc.string_store(text),
        (Kind::String(StringKind::Utf8), Value::Str(text)) => enc.utf8_str(text),
        (Kind::Octets, Value::Octets(bytes)) => write_octets(enc, bytes, &mut |enc| {
            before(enc);
        }),
        _ => unreachable!("a value of the shape of its type"),
    }
}
