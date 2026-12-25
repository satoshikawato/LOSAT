//! Whether a text names NCBI's C++ Toolkit (`names_internals`): the predicate of the unit tests of
//! `wording` (`wording_tests.rs`: the table's texts, the frozen messages) and of the test of
//! LOSAT's refusals of a punctuation-only title, which renders them from the programs' producers
//! (`dispatch/core_tests/wording.rs`), read by both through `#[path]`: one copy, outside the source
//! directory of either crate once the shared layer and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

/// Classes of one word, whose names the pattern of [`names_internals_at`] does not tell from a
/// word of English (`CTime`, `CBioseq`); the texts of the table that name one.
const SINGLE_WORD_CLASSES: &[&[u8]] = &[b"CTime", b"CBioseq"];

/// The length of the identifier that starts `text`.
fn identifier_len(text: &[u8]) -> usize {
    text.iter()
        .take_while(|&&b| b.is_ascii_alphanumeric() || b == b'_')
        .count()
}

/// Whether a name of NCBI's C++ Toolkit starts at `at` of `text`: a class (`CSeq_align::`,
/// `CBlastQueryVector`), a function (`ncbi::CObject::Throw()`, `x_Finalize`,
/// `s_BlastXMLAddIteration`, `CreateDensegFromStdseg()`), a destructor (`~COStreamBuffer`), a
/// text of the C++ library (`std::`, `basic_ios::`, `vector::reserve`, `this->size()`), an
/// enumerator of NCBI's serial frames (`eFrameClass`), NCBI's exception header or its
/// `[Error in ` tag, the C++ condition of NCBI's check of a database file (`Validation failed: [`).
fn names_internals_at(text: &[u8], at: usize) -> bool {
    let rest = &text[at..];
    if [
        b"[Error in ".as_slice(),
        b"NCBI C++",
        b"std::",
        b"this->",
        b"Validation failed: [",
    ]
    .iter()
    .any(|start| rest.starts_with(start))
        || (rest.starts_with(b"eFrame") && rest.get(6).is_some_and(u8::is_ascii_uppercase))
    {
        return true;
    }
    if at > 0 && (text[at - 1].is_ascii_alphanumeric() || text[at - 1] == b'_') {
        return false;
    }
    let length = identifier_len(rest);
    let (name, after) = rest.split_at(length);
    if SINGLE_WORD_CLASSES.contains(&name) {
        return true;
    }
    // A class's destructor (`~COStreamBuffer`).
    if at > 0
        && text[at - 1] == b'~'
        && name.len() > 2
        && name[0] == b'C'
        && name[1].is_ascii_uppercase()
    {
        return true;
    }
    if name.len() > 2 && name[0] == b'C' && name[1].is_ascii_uppercase() {
        let lower = name[2..]
            .iter()
            .take_while(|b| b.is_ascii_lowercase())
            .count();
        if after.starts_with(b"::") || (lower > 0 && 2 + lower < name.len()) {
            return true;
        }
    }
    if (name.starts_with(b"x_") || name.starts_with(b"s_"))
        && name.len() > 3
        && name[2].is_ascii_uppercase()
    {
        return true;
    }
    // A function of words joined in capitals, called (`CreateDensegFromStdseg()`).
    if after.starts_with(b"()") && name.first().is_some_and(u8::is_ascii_uppercase) {
        let lower = name.iter().position(u8::is_ascii_lowercase);
        if lower.is_some_and(|lower| name[lower..].iter().any(u8::is_ascii_uppercase)) {
            return true;
        }
    }
    let Some(member) = after.strip_prefix(b"::") else {
        return false;
    };
    let member = member.strip_prefix(b"~").unwrap_or(member);
    let function = identifier_len(member);
    name.starts_with(b"basic_")
        || name == b"vector"
        || (function > 0 && member.get(function) == Some(&b'('))
}

/// Whether `text` names NCBI's C++ Toolkit ([`names_internals_at`]).
pub(super) fn names_internals(text: &[u8]) -> bool {
    (0..text.len()).any(|at| names_internals_at(text, at))
}
