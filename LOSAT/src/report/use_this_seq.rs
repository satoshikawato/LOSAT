//! The "use this seqid" list of a hit's Seq-align: which definition lines of the subject the
//! reports show. The one matcher of the search programs' positive lists
//! (`db_subject::ParsedSubject`) and of an archive's Seq-aligns
//! (`serial::seqalign_read::ReadAlign::use_this_seq`).

use std::borrow::Cow;

use crate::ncbi_str::string_to_int8;
use crate::seqid::model::ObjectId;
use crate::seqid::{label, BlastDefline, ParsedSeqId};

const GI: &[u8] = b"gi:";
const SEQID: &[u8] = b"seqid:";

/// `text` without `word` (`NStr::Replace` by nothing, which looks again at the place of each
/// removal). Copied only where a removal is not at the start.
fn removed<'t>(text: &'t [u8], word: &[u8]) -> Cow<'t, [u8]> {
    let mut text = Cow::Borrowed(text);
    let mut at = 0;
    while let Some(found) = text[at..]
        .windows(word.len())
        .position(|window| window[0] == word[0] && window == word)
    {
        at += found;
        text = match text {
            Cow::Borrowed(whole) if at == 0 => Cow::Borrowed(&whole[word.len()..]),
            text => {
                let mut text = text.into_owned();
                text.drain(at..at + word.len());
                Cow::Owned(text)
            }
        };
    }
    text
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:257-266
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:3370-3384
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:868-940
/// The GI of a `gi:N` score name or list string: every `gi:` removed, then
/// `StringToNumeric<TGi>` (an `Int8` in base 10 without flags). `None` where the conversion
/// throws.
pub(crate) fn gi_of_name(name: &[u8]) -> Option<i64> {
    string_to_int8(&removed(name, GI), 0).ok()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4601-4635
/// What a string of the list names (`s_UseThisSeqToTextSeqID`).
enum Named<'t> {
    /// A GI (`gi:N`).
    Gi(i64),
    /// The label of a line's best id (`seqid:ID`; the empty text of any other word).
    Label(Cow<'t, [u8]>),
}

/// What `string` names; `None` where NCBI's conversion to a GI throws: a `gi:` string that is no
/// number, or a number other than 0 without a prefix (taken for a GI of empty text).
fn named(string: &[u8]) -> Option<Named<'_>> {
    if string.starts_with(GI) {
        return gi_of_name(string).map(Named::Gi);
    }
    if string.starts_with(SEQID) {
        return Some(Named::Label(removed(string, SEQID)));
    }
    match string_to_int8(string, 0) {
        Ok(number) if number != 0 => None,
        _ => Some(Named::Label(Cow::Borrowed(&[]))),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4635-4644
/// Whether every string of `list` converts as the description table converts them
/// (`StringGiToNumGiList`).
pub(crate) fn converts<S: AsRef<[u8]>>(list: &[S]) -> bool {
    list.iter().all(|string| named(string.as_ref()).is_some())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:907-930
/// `CAlignFormatUtil::GetLabel` with the version: the tag of a `general` id, else (or where that
/// is empty) the id string.
fn best_label(id: &ParsedSeqId) -> Vec<u8> {
    let mut text = Vec::new();
    if let ParsedSeqId::General(dbtag) = id {
        match &dbtag.tag {
            ObjectId::Id(tag) => text.extend_from_slice(tag.to_string().as_bytes()),
            ObjectId::Str(tag) => text.extend_from_slice(tag),
        }
    }
    if text.is_empty() {
        label::content(id, true, &mut text);
    }
    text
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4648-4664
/// Whether a report under `list` shows `line`: an empty list shows every line, else one that a
/// string names by the line's GI (0 for none) or by its best id's label (`MatchSeqInSeqList`).
/// `None` where NCBI throws at a string before one that names the line.
pub(crate) fn shows<S: AsRef<[u8]>>(list: &[S], line: &BlastDefline) -> Option<bool> {
    if list.is_empty() {
        return Some(true);
    }
    let label = line.display_id().map(best_label);
    let gi = line.gi();
    for string in list {
        let found = match named(string.as_ref())? {
            Named::Gi(number) => number == gi,
            Named::Label(text) => label.as_deref() == Some(&*text),
        };
        if found {
            return Some(true);
        }
    }
    Some(false)
}

#[cfg(test)]
#[path = "use_this_seq_tests.rs"]
mod tests;
