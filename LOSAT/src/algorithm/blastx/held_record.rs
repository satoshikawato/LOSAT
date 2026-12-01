//! Line RG-KB item 7d: the earlier query record of BLASTX's and RPSTBLASTN's repeats
//! (`native::batch_views::set_up_repeat`) as it is held where the batches no longer hold it (the
//! standard input, a pipe or an imported search strategy's queries; `Keep::Every`), in the fewest
//! bytes that the repeat reads of it, in one block.
//!
//! What a repeat reads of its earlier record: its title; its defline and Seq-ids (its source); its
//! letters from the repeat's own start, without their case (`RepeatQuery::set_up_parts`); its
//! whole letters with the case the reader keeps (`RepeatQuery::set_up_source_of`: the archive's
//! Bioseq); and, with a `-query_loc` range, the letters on each side of the searched interval
//! (`record_letter`). Nothing else of the record is held: not its local id, its masks (they are
//! the case of the whole letters), the records its batch skipped, or the letters of the interval
//! twice.
//!
//! The letters are held in upper case, with the lower-case runs apart, as 4 bits each where every
//! letter is an IUPAC nucleotide code, else as bytes: either way they read back as they were.

use super::input::FastaRecord;
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::writedb::fasta_source::pack::pair_byte;
use std::borrow::Cow;
use std::ops::Range;
use std::sync::Arc;

/// The record's source is held (`HeldRecord::source`).
const HAS_SOURCE: u8 = 1;
/// The letters are 4 bits each (`ROWS`), else bytes.
const PACKED: u8 = 2;

/// The IUPAC nucleotide letters (`ABCDGHKMNRSTUVWY`: 16) by their 4-bit code: NCBI4na's
/// (`pack::ncbi4na_code`: `A` 1, `C` 2, `G` 4, `T` 8, `N` 15, ...), with `U`, which NCBI4na reads
/// as `T`, at 0 (NCBI4na's gap), so that every letter reads back as it was.
const LETTERS: &[u8; 16] = b"UACMGRSVTWYHKDBN";

/// A row of `ROWS`: the byte is none of `LETTERS` in either case.
const NONE: u8 = 16;
/// A row of `ROWS`: the byte is a lower-case letter (bit 5 of a letter).
const LOWER: u8 = 32;

/// Each byte's 4-bit code (`LETTERS`, either case), else `NONE`; and `LOWER` for a lower-case
/// letter.
const ROWS: [u8; 256] = {
    let mut rows = [NONE; 256];
    let mut code = 0;
    while code < LETTERS.len() {
        rows[LETTERS[code] as usize] = code as u8;
        rows[LETTERS[code].to_ascii_lowercase() as usize] = code as u8;
        code += 1;
    }
    let mut byte = b'a';
    while byte <= b'z' {
        rows[byte as usize] |= LOWER;
        byte += 1;
    }
    rows
};

/// The letters that `pack` reads at a time (`pack_block`).
const BLOCK: usize = 64;

/// The earlier record of a repeat, held (`HeldRecord::of`): one block of its title, defline and
/// letters, and what is not bytes.
#[derive(Clone, Debug)]
pub(crate) struct HeldRecord {
    /// The title, the defline and the letters (`PACKED`), one after the other.
    block: Box<[u8]>,
    /// The Seq-ids `-parse_deflines` read (`RecordSource::believed`).
    believed: Option<Arc<BelievedIds>>,
    /// What a record without lower case, cut by no range, has none of.
    extra: Option<Box<Extra>>,
    title: u32,
    defline: u32,
    /// The letters of the whole record `whole_letters`, as its reader keeps them.
    letters: u32,
    flags: u8,
}

/// The parts of a held record that most records do not have.
#[derive(Clone, Debug, Default)]
struct Extra {
    /// The lower-case runs `[left, right]` of the whole letters.
    runs: Vec<(i32, i32)>,
    /// Where the whole letters start in the record: 0 where the record keeps its whole letters
    /// (`RecordSource::uncut`), else where the `-query_loc` interval starts.
    start: u32,
    /// The letters of the record on each side of its searched interval, where the reader keeps
    /// them (`FastaRecord::record_letter`).
    around: Option<Around>,
}

/// `FastaRecord::record_letter`'s reads: the searched interval, which starts at `offset` of the
/// record, and the letters kept before and after it.
#[derive(Clone, Debug)]
struct Around {
    offset: u32,
    /// The searched letters where they are not those of the whole letters from `offset` (a
    /// record that keeps its whole letters); `None`: the whole letters are the searched ones.
    own: Option<Vec<u8>>,
    before: Vec<u8>,
    after: Vec<u8>,
}

impl HeldRecord {
    /// The record `first` as its repeats read it; `around` where the repeats read the letters on
    /// each side of the searched interval (`Delivered::around` above 0).
    pub(crate) fn of(first: &FastaRecord, around: bool) -> Self {
        let source = first.source.as_deref();
        let defline = source.map_or(&[][..], |source| &source.defline);
        let whole = whole_letters(first);
        let mut block =
            Vec::with_capacity(first.title.len() + defline.len() + whole.len().div_ceil(2));
        block.extend_from_slice(&first.title);
        block.extend_from_slice(defline);
        let (packed, lower) = pack(&whole, &mut block);
        let runs = if lower {
            crate::algorithm::common::masks::lowercase_runs(&whole)
        } else {
            Vec::new()
        };
        let uncut = source.is_some_and(|source| source.uncut.is_some());
        let offset = first.placement().offset;
        let around = around.then(|| Around {
            offset: to_u32(offset),
            own: uncut.then(|| first.sequence.clone()),
            before: first
                .around
                .as_deref()
                .map_or_else(Vec::new, |around| around.before.clone()),
            after: first
                .around
                .as_deref()
                .map_or_else(Vec::new, |around| around.after.clone()),
        });
        let start = if uncut { 0 } else { to_u32(offset) };
        let extra = (!runs.is_empty() || start != 0 || around.is_some()).then(|| {
            Box::new(Extra {
                runs,
                start,
                around,
            })
        });
        Self {
            title: to_u32(first.title.len()),
            defline: to_u32(defline.len()),
            letters: to_u32(whole.len()),
            flags: u8::from(source.is_some()) * HAS_SOURCE + u8::from(packed) * PACKED,
            believed: source.and_then(|source| source.believed.clone()),
            extra,
            block: block.into_boxed_slice(),
        }
    }

    /// The record's title.
    pub(crate) fn title(&self) -> &[u8] {
        &self.block[..self.title as usize]
    }

    /// The record's source as `RepeatQuery::set_up_source_of` reads it: its defline and Seq-ids;
    /// `None` for a record that the reader gave none.
    pub(crate) fn source(&self) -> Option<(&[u8], Option<&Arc<BelievedIds>>)> {
        (self.flags & HAS_SOURCE != 0).then(|| {
            let from = self.title as usize;
            (
                &self.block[from..from + self.defline as usize],
                self.believed.as_ref(),
            )
        })
    }

    /// Up to `count` of the record's letters from its letter `from` (in the record) on, in upper
    /// case (`RepeatQuery::set_up_parts` reads their case from the query's own letters): none
    /// where the record holds none there (`letters_from`).
    pub(crate) fn letters_from(&self, from: usize, count: usize) -> Vec<u8> {
        let Some(at) = from.checked_sub(self.start()) else {
            return Vec::new();
        };
        let end = self.letters as usize;
        let at = at.min(end);
        self.unpack(at..at.saturating_add(count).min(end))
    }

    /// The whole letters of the record as the shared reader holds them, lower case where the
    /// reader's masks lie (`whole_letters`).
    pub(crate) fn whole_letters(&self) -> Vec<u8> {
        let mut letters = self.unpack(0..self.letters as usize);
        for &(left, right) in self.extra.as_deref().map_or(&[][..], |extra| &extra.runs) {
            letters[left as usize..=right as usize].make_ascii_lowercase();
        }
        letters
    }

    /// The record's letter `at` (in the record) where it holds it: a searched letter, or one that
    /// its cut kept around the interval (`FastaRecord::record_letter`). Only for a record held
    /// with `around`.
    pub(crate) fn record_letter(&self, at: usize) -> Option<u8> {
        let around = self.extra.as_deref()?.around.as_ref();
        debug_assert!(
            around.is_some(),
            "the record is held without its letters around"
        );
        let around = around?;
        let offset = around.offset as usize;
        let searched = around.own.as_ref().map_or(self.letters as usize, Vec::len);
        match at.checked_sub(offset) {
            Some(inside) if inside < searched => Some(match &around.own {
                Some(own) => own[inside],
                // A record that keeps no whole letters has the searched ones from where they
                // start (`Extra::start` is `offset`).
                None => self.upper_at(inside),
            }),
            Some(inside) => around.after.get(inside - searched).copied(),
            None => around
                .before
                .get(around.before.len().checked_sub(offset - at)?)
                .copied(),
        }
    }

    fn start(&self) -> usize {
        self.extra
            .as_deref()
            .map_or(0, |extra| extra.start as usize)
    }

    /// The letters `range` of the whole letters, in upper case.
    fn unpack(&self, range: Range<usize>) -> Vec<u8> {
        if self.flags & PACKED == 0 {
            return self.data()[range].to_vec();
        }
        range.map(|at| self.upper_at(at)).collect()
    }

    /// The letter `at` of the whole letters, in upper case.
    fn upper_at(&self, at: usize) -> u8 {
        let data = self.data();
        if self.flags & PACKED == 0 {
            return data[at];
        }
        let byte = data[at / 2];
        LETTERS[usize::from(if at.is_multiple_of(2) {
            byte >> 4
        } else {
            byte & 15
        })]
    }

    fn data(&self) -> &[u8] {
        &self.block[(self.title + self.defline) as usize..]
    }
}

/// The record `record`'s whole letters as the shared reader holds them, lower case where the
/// reader's masks lie (`FastaRecord::archive_letters`, which a record cut to its interval keeps
/// so; BLASTX's reader keeps every other record's letters in upper case, its masks apart).
fn whole_letters(record: &FastaRecord) -> Cow<'_, [u8]> {
    let kept_whole = record
        .source
        .as_deref()
        .is_some_and(|source| source.uncut.is_some());
    if kept_whole || record.lowercase_masks.is_empty() {
        return Cow::Borrowed(record.archive_letters());
    }
    let mut letters = record.sequence.clone();
    for &(left, right) in &record.lowercase_masks {
        letters[left as usize..=right as usize].make_ascii_lowercase();
    }
    Cow::Owned(letters)
}

/// Appends `letters` to `block` as 4 bits each (`ROWS`), two to a byte, the first in the high
/// bits, where each is one of `LETTERS` in either case; else as bytes, in upper case. Returns
/// whether they are 4 bits each, and whether a letter is in lower case.
fn pack(letters: &[u8], block: &mut Vec<u8>) -> (bool, bool) {
    let from = block.len();
    block.resize(from + letters.len().div_ceil(2), 0);
    let (blocks, rest) = letters.as_chunks::<BLOCK>();
    let (whole, last) = block[from..].split_at_mut(blocks.len() * (BLOCK / 2));
    let mut any = 0;
    for (chunk, bytes) in blocks.iter().zip(whole.as_chunks_mut::<{ BLOCK / 2 }>().0) {
        any |= pack_block(chunk, bytes);
    }
    if !rest.is_empty() {
        // The last letters, after them `A`s, which set no flag; the code of the `A` after an odd
        // last letter is cleared.
        let mut tail = [b'A'; BLOCK];
        tail[..rest.len()].copy_from_slice(rest);
        let mut bytes = [0; BLOCK / 2];
        any |= pack_block(&tail, &mut bytes);
        if rest.len() % 2 == 1 {
            bytes[rest.len() / 2] &= 0xf0;
        }
        last.copy_from_slice(&bytes[..last.len()]);
    }
    if any & NONE != 0 {
        block.truncate(from);
        block.extend(letters.iter().map(u8::to_ascii_uppercase));
        return (false, any & LOWER != 0);
    }
    (true, any & LOWER != 0)
}

/// Packs the letters `letters` into `bytes` (`pack`) and returns the OR of their flags (`NONE`,
/// `LOWER`). A block of `A`, `C`, `G`, `T` and `N` only (most) by comparisons, two codes to a byte
/// (`pack::pair_byte`), without a table and without a branch a letter, as makeblastdb's
/// `pack::ncbi4na_block` (LOSAT's speed: rustc computes many letters at once); else by `ROWS`.
#[inline(always)]
fn pack_block(letters: &[u8; BLOCK], bytes: &mut [u8; BLOCK / 2]) -> u8 {
    let mut codes = [0u8; BLOCK];
    for (code, &letter) in codes.iter_mut().zip(letters) {
        *code = common_code(letter);
    }
    // A fold of bytes, not of `bool`s: rustc 1.92 vectorizes only the former
    // (`pack::ncbi4na_block`).
    if codes
        .iter()
        .fold(0u8, |any, &code| any | u8::from(code == 0))
        == 0
    {
        for (byte, &two) in bytes.iter_mut().zip(codes.as_chunks::<2>().0) {
            *byte = pair_byte(two);
        }
        // Every byte of the block is a letter, whose bit 5 is its lower case.
        return letters.iter().fold(0, |any, &letter| any | letter) & LOWER;
    }
    let mut any = 0;
    for (byte, two) in bytes.iter_mut().zip(letters.as_chunks::<2>().0) {
        let (high, low) = (ROWS[usize::from(two[0])], ROWS[usize::from(two[1])]);
        any |= high | low;
        *byte = (high << 4) | (low & 15);
    }
    any & (NONE | LOWER)
}

/// The code (`ROWS`) of `A`, `C`, `G`, `T` and `N` in either case; 0 for every other byte. By
/// comparisons, without a table, so that a loop over letters computes the codes of many at once
/// (as `pack::common_letter_code`, which also reads `U` as `T`).
#[inline(always)]
fn common_code(letter: u8) -> u8 {
    let upper = letter & 0xdf;
    u8::from(upper == b'A')
        | (u8::from(upper == b'C') << 1)
        | (u8::from(upper == b'G') << 2)
        | (u8::from(upper == b'T') << 3)
        | (u8::from(upper == b'N') * 15)
}

/// `value` as the 32 bits that hold every record LOSAT reads (`MAX_RECORD_LETTERS`), and the
/// title and defline of one.
fn to_u32(value: usize) -> u32 {
    u32::try_from(value).expect("a record's letters, title and defline fit 32 bits")
}

#[cfg(test)]
#[path = "held_record_tests.rs"]
mod tests;
