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
//! the nest. The list stops before a step once the encoder holds a given number of bytes
//! (`write_steps`): a writer of a long document hands the encoder's final bytes on there and goes
//! on (`ValueWriter::write`), inside a value as between values, so that the bytes held stay few
//! whatever the depth and size of one value.

use super::{resolved, type_info, Encoding, Kind, Member, Storage, StringKind, Value};
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::encoder::{Encoder, Traced};

/// What is left to write: a value of a type, a chunk of a number/text list, or one call of the
/// encoder.
enum Step<'a> {
    Value(u16, &'a Value),
    /// A member (`open_member`) and its value.
    Member(&'static Member, u8, &'a Value),
    EndMember,
    EndSequence,
    /// An element of a list (`Encoder::element`) and its value, of the type.
    Element(u16, &'a Value),
    /// Elements left of a list of `Int4`s, `Int8`/`Uint4`s, `Real`s, or `TextRun`s (`offset`
    /// inside `runs[0]`): each element checks the hand-on limit so a wide list at a deep nest
    /// stays in bounded memory.
    Int4s(u16, &'a [i32]),
    Ints(u16, &'a [i64]),
    Reals(u16, &'a [f64]),
    Texts(u16, bool, &'a [super::TextRun], i64),
    /// An element of a list of `CRef<>`s of the type (the list's element type) that holds no
    /// object (`Encoder::null_element`).
    NullElement(u16),
    EndList,
    EndVariant,
    EndNamed,
}

/// Why `write_until_with` paused before finishing `todo`.
enum StepStop<'a> {
    /// Every step of `todo` ran.
    Done,
    /// `before(enc)` held before the next step (`todo` holds the steps left).
    Limit,
    /// A delayed member of another format than the stream's (`update_member`): the caller
    /// decodes and writes it with the same hand-on hook so a deep or wide delayed member stays
    /// in bounded memory too.
    Delayed(&'static Member, u8, Encoding, &'a [u8]),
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
    ValueWriter::new().write(enc, ty, value, usize::MAX, |_| true);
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
    /// on: `Encoder::flush_to`). Stops early if the encoder records an error or `hand_on` returns
    /// `false` (for example after an output write failure), so no further bytes accumulate in
    /// memory.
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
        mut hand_on: impl FnMut(&mut E) -> bool,
    ) -> bool {
        self.write_dyn(enc, ty, value, every, &mut hand_on)
    }

    fn write_dyn<E: Encoder>(
        &mut self,
        enc: &mut E,
        ty: u16,
        value: &'a Value,
        every: usize,
        hand_on: &mut dyn FnMut(&mut E) -> bool,
    ) -> bool {
        self.todo.clear();
        self.todo.push(Step::Value(ty, value));
        let mut limit = every;
        loop {
            match write_steps(&mut self.todo, enc, limit) {
                StepStop::Done => return true,
                StepStop::Limit => {
                    if enc.error().is_some() || !hand_on(enc) {
                        self.todo.clear();
                        return false;
                    }
                    let kept = enc.buffered();
                    limit = kept.saturating_add(every.max(kept));
                }
                StepStop::Delayed(member, tag, encoding, bytes) => {
                    let mut ok = true;
                    update_member(enc, member, tag, encoding, bytes, |enc, mty, mval| {
                        ok = ValueWriter::new().write_dyn(enc, mty, mval, every, hand_on);
                    });
                    if !ok || enc.error().is_some() {
                        self.todo.clear();
                        return false;
                    }
                    let kept = enc.buffered();
                    limit = kept.saturating_add(every.max(kept));
                }
            }
        }
    }
}

/// The steps of `todo` until none is left, `enc.buffered() >= limit` holds before a step, or a
/// delayed member of another format needs `update_member`.
///
/// Out of line and with no other parameter than the encoder: one per encoder, whatever its
/// callers do between two calls, so that the steps are compiled into it once.
#[inline(never)]
fn write_steps<'a, E: Encoder>(
    todo: &mut Vec<Step<'a>>,
    enc: &mut E,
    limit: usize,
) -> StepStop<'a> {
    write_until_with(todo, enc, |enc| enc.buffered() >= limit)
}

/// `write_value` until `stop(enc)` holds before a step (a value opened or one call of the
/// encoder): whether the value was written whole.
fn write_until<E: Encoder>(
    enc: &mut E,
    ty: u16,
    value: &Value,
    mut stop: impl FnMut(&mut E) -> bool,
) -> bool {
    write_until_dyn(enc, ty, value, &mut stop)
}

fn write_until_dyn<E: Encoder>(
    enc: &mut E,
    ty: u16,
    value: &Value,
    stop: &mut dyn FnMut(&mut E) -> bool,
) -> bool {
    let mut todo = vec![Step::Value(ty, value)];
    loop {
        match write_until_with(&mut todo, enc, |e| stop(e)) {
            StepStop::Done => return true,
            StepStop::Limit => return false,
            StepStop::Delayed(member, tag, encoding, bytes) => {
                let mut done = true;
                update_member(enc, member, tag, encoding, bytes, |enc, mty, mval| {
                    done = write_until_dyn(enc, mty, mval, stop);
                });
                if !done {
                    return false;
                }
            }
        }
    }
}

/// The steps of `todo` until none is left (`StepStop::Done`), `before(enc)` holds before one
/// (`StepStop::Limit`; `todo` keeps the steps left), or a delayed member of another format is
/// met (`StepStop::Delayed`). A step that opens a member or an element opens its value too.
fn write_until_with<'a, E: Encoder>(
    todo: &mut Vec<Step<'a>>,
    enc: &mut E,
    mut before: impl FnMut(&mut E) -> bool,
) -> StepStop<'a> {
    while let Some(next) = todo.pop() {
        if before(enc) {
            todo.push(next);
            return StepStop::Limit;
        }
        let (ty, value) = match next {
            Step::Value(ty, value) => (ty, value),
            Step::Member(member, tag, value) => {
                if let Value::Delayed { encoding, bytes } = value {
                    if enc.data_format() != Some(*encoding) {
                        return StepStop::Delayed(member, tag, *encoding, bytes);
                    }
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
                for (i, &number) in numbers.iter().enumerate() {
                    if i > 0 && before(enc) {
                        todo.push(Step::Int4s(element, &numbers[i..]));
                        return StepStop::Limit;
                    }
                    enc.element();
                    write_number(enc, element, Number::Int(i64::from(number)));
                }
                continue;
            }
            Step::Ints(element, numbers) => {
                for (i, &number) in numbers.iter().enumerate() {
                    if i > 0 && before(enc) {
                        todo.push(Step::Ints(element, &numbers[i..]));
                        return StepStop::Limit;
                    }
                    enc.element();
                    write_number(enc, element, Number::Int(number));
                }
                continue;
            }
            Step::Reals(element, numbers) => {
                for (i, &number) in numbers.iter().enumerate() {
                    if i > 0 && before(enc) {
                        todo.push(Step::Reals(element, &numbers[i..]));
                        return StepStop::Limit;
                    }
                    enc.element();
                    write_number(enc, element, Number::Real(number));
                }
                continue;
            }
            Step::Texts(element, seq_ids, runs, offset) => {
                if let Some((run_idx, next_off)) =
                    write_text_runs(enc, element, seq_ids, runs, offset, &mut before)
                {
                    todo.push(Step::Texts(element, seq_ids, &runs[run_idx..], next_off));
                    return StepStop::Limit;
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
        open(enc, ty, value, todo);
    }
    StepStop::Done
}

/// Writes `runs` starting at `offset` in `runs[0]`, pausing before an element when `before(enc)`
/// holds (after writing at least one element) and returning the `(run_index, offset)` to resume.
fn write_text_runs<E: Encoder>(
    enc: &mut E,
    element: u16,
    seq_ids: bool,
    runs: &[super::TextRun],
    offset: i64,
    before: &mut impl FnMut(&mut E) -> bool,
) -> Option<(usize, i64)> {
    use std::io::Write;
    let mut wrote = false;
    let mut buf = Vec::new();
    for (run_idx, run) in runs.iter().enumerate() {
        let start = if run_idx == 0 { offset } else { 0 };
        match run {
            super::TextRun::One(text) => {
                if start > 0 {
                    continue;
                }
                if wrote && before(enc) {
                    return Some((run_idx, 0));
                }
                write_text_element(enc, element, seq_ids, text);
                wrote = true;
            }
            super::TextRun::Numbered {
                prefix,
                first,
                count,
                digits,
            } => {
                let end = *count;
                let mut k = start;
                while k < end {
                    if wrote && before(enc) {
                        return Some((run_idx, k));
                    }
                    let number = first.saturating_add(k);
                    buf.clear();
                    buf.extend_from_slice(prefix);
                    write!(buf, "{number:0digits$}").expect("a write to a Vec");
                    write_text_element(enc, element, seq_ids, &buf);
                    wrote = true;
                    k += 1;
                }
            }
        }
    }
    None
}

fn write_text_element<E: Encoder>(enc: &mut E, element: u16, seq_ids: bool, text: &[u8]) {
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
fn update_member<E: Encoder>(
    enc: &mut E,
    member: &'static Member,
    tag: u8,
    encoding: Encoding,
    bytes: &[u8],
    write_inner: impl FnOnce(&mut E, u16, &Value),
) {
    use super::read::ReadError;
    use crate::report::serial::encoder::DelayedReadError;
    let (class, delayed) = super::delayed_member(member.ty);
    let (value, posts) = super::read::read_delayed(encoding, bytes, class, delayed);
    let value = match value {
        Ok(value) => value,
        Err(ReadError::Serial(exception)) => {
            return enc.delayed_read_failed(&DelayedReadError::Serial(exception));
        }
        Err(ReadError::Exception(exception)) => {
            return enc.delayed_read_failed(&DelayedReadError::Other(exception));
        }
        Err(_) => return unread_member(enc, member, tag),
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
            return unread_member(enc, member, tag);
        };
        enc.delayed_posts(&replaced);
    }
    enc.member(member.name(), tag);
    write_inner(enc, member.ty, &value);
    enc.end_member();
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
#[cfg(test)]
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
/// calls).
fn open<'a, E: Encoder>(enc: &mut E, ty: u16, value: &'a Value, todo: &mut Vec<Step<'a>>) {
    let info = type_info(ty);
    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:716-733 (cited at
    // `AsnTextEncoder::delayed`): the delay buffer is written in place of the member's value,
    // without its type. Only a SEQUENCE's member holds one, and a buffer of another format is read
    // before the member starts (`open_member`), so a buffer here is of the stream's format.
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
            write_leaf(enc, kind, value);
            if named {
                enc.end_named();
            }
        }
    }
}

/// Pushes the elements of a SEQUENCE OF or SET OF value of `element`s (of `CRef<>`s, `refs`) onto
/// `todo`: each number or text list is pushed as one resumable step so wide lists at any depth
/// hand bytes on before exceeding the encoder's buffer limit. An element of `CRef<>`s that the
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
        Value::Int4s(numbers) => {
            if !numbers.is_empty() {
                todo.push(Step::Int4s(element, numbers));
            }
        }
        Value::Ints(numbers) => {
            if !numbers.is_empty() {
                todo.push(Step::Ints(element, numbers));
            }
        }
        Value::Reals(numbers) => {
            if !numbers.is_empty() {
                todo.push(Step::Reals(element, numbers));
            }
        }
        Value::Texts(runs) => {
            if !runs.is_empty() {
                let seq_ids = matches!(resolved(element).kind, Kind::Choice(_));
                todo.push(Step::Texts(element, seq_ids, runs, 0));
            }
        }
        _ => unreachable!("a SEQUENCE OF or SET OF value is a list"),
    }
}

/// A number of a list that the reader kept as the numbers (`Value::Int4s`, `Ints`, `Reals`).
#[derive(Clone, Copy)]
enum Number {
    Int(i64),
    Real(f64),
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

/// An INTEGER of the C++ storage `storage` (`WriteInt4`, `WriteUint4`, `WriteInt8`; the reader
/// kept it in the storage's range).
fn write_int<E: Encoder>(enc: &mut E, storage: Storage, number: i64) {
    match storage {
        Storage::Int2 | Storage::Int4 => enc.int(number as i32),
        Storage::Uint4 => match i32::try_from(number) {
            Ok(number) => enc.int(number),
            Err(_) => enc.big_int(number),
        },
        Storage::Int8 => enc.big_int(number),
    }
}

/// A value of a type that holds no other values.
fn write_leaf<E: Encoder>(enc: &mut E, kind: &Kind, value: &Value) {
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
        (Kind::Octets, Value::Octets(bytes)) => enc.octets(bytes),
        _ => unreachable!("a value of the shape of its type"),
    }
}
