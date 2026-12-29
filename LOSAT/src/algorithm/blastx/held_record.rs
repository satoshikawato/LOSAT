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
use crate::blastinput::earlier_records::EarlierRecords;
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::archive::bioseq::SeqLocStrand;
use crate::seqid::model::{ObjectId, ParsedSeqId};
use crate::writedb::fasta_source::pack::{pack_common_block, LETTER_BLOCK};
use std::borrow::Cow;
use std::ops::Range;
use std::sync::Arc;

/// The record's source is held (`HeldRecord::source`).
const HAS_SOURCE: u8 = 1;
/// The letters are 4 bits each (`ROWS`), else 2 bits (`PACKED_2BIT`) or bytes.
const PACKED: u8 = 2;
/// The letters are 2 bits each (`ACGT`: `A=0, C=1, G=2, T=3`, four to a byte).
const PACKED_2BIT: u8 = 4;
/// A single simple local string Seq-id (`BelievedIds::new([Local(Str)], strand)`) is stored
/// inline in `block` instead of holding an `Arc<BelievedIds>`.
const LOCAL_BELIEVED: u8 = 8;
/// Shift of the 2-bit `SeqLocStrand` code in `flags` when `LOCAL_BELIEVED` is set.
const STRAND_SHIFT: u8 = 4;
/// With `LOCAL_BELIEVED`: the inline Seq-id's mark of the record's Seq-hist alignment
/// (`BelievedIds::hist`: the generated local id of a first word with a range), which the Bioseq
/// written for a repeat of the record, or for it as a found query, holds.
const LOCAL_HIST: u8 = 64;

/// The four DNA letters for 2-bit packing (`PACKED_2BIT`).
const ACGT: &[u8; 4] = b"ACGT";

/// Flag in `ACGT_ROWS` for any byte outside `A`, `C`, `G`, `T` (either case).
const NON_ACGT: u8 = 0x80;

/// Each byte's 2-bit code (`ACGT`, either case), else `NON_ACGT`; and `LOWER` for a lower-case
/// letter.
const ACGT_ROWS: [u8; 256] = {
    let mut rows = [NON_ACGT; 256];
    rows[b'A' as usize] = 0;
    rows[b'C' as usize] = 1;
    rows[b'G' as usize] = 2;
    rows[b'T' as usize] = 3;
    rows[b'a' as usize] = LOWER;
    rows[b'c' as usize] = 1 | LOWER;
    rows[b'g' as usize] = 2 | LOWER;
    rows[b't' as usize] = 3 | LOWER;
    rows
};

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
const BLOCK: usize = LETTER_BLOCK;

/// The earlier record of a repeat, held (`HeldRecord::of`): one block of its title, defline,
/// inline local Seq-id (when `LOCAL_BELIEVED`) and letters, and what is not bytes.
#[derive(Clone, Debug)]
pub(crate) struct HeldRecord {
    /// The title, the defline, the inline local Seq-id (`LOCAL_BELIEVED`), and the letters
    /// (`PACKED_2BIT`, `PACKED`, or bytes), one after the other.
    block: Box<[u8]>,
    /// What a record without lower case, cut by no range, and without a non-inline `BelievedIds`
    /// has none of.
    extra: Option<Box<Extra>>,
    title: u32,
    defline: u32,
    /// Inline local Seq-id length in `block` when `LOCAL_BELIEVED` is set; 0 otherwise.
    local_id: u32,
    /// The letters of the whole record `whole_letters`, as its reader keeps them.
    letters: u32,
    flags: u8,
}

/// The ids of the queries of the batches before, as the run holds them or reads them again (`earlier`;
/// `query_batch::EarlierIds`): kept once read, since the views of the queries that repeat them read them
/// next (`BatchTake::deliver_views`). Their contents are not told: no report of BLASTX shows a query by its
/// title.
pub(super) fn given_queries<'e>(
    earlier: &'e EarlierRecords<'_, HeldRecord>,
) -> impl Fn(&[usize], &mut dyn FnMut(&BelievedIds, u64)) + 'e {
    move |items, list| {
        let records = earlier.records(items).unwrap_or_default();
        for believed in (records.iter().flatten()).filter_map(|record| record.source()?.1) {
            list(&believed, 0);
        }
    }
}

/// The parts of a held record that most records do not have.
#[derive(Clone, Debug, Default)]
struct Extra {
    /// The Seq-ids `-parse_deflines` read (`RecordSource::believed`), when not stored inline via
    /// `LOCAL_BELIEVED`.
    believed: Option<Arc<BelievedIds>>,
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
        let (inline_local, fallback_believed) = match source.and_then(|s| s.believed.as_ref()) {
            Some(believed) => match inline_local_believed(believed) {
                Some(inline) => (Some(inline), None),
                None => (None, Some(Arc::clone(believed))),
            },
            None => (None, None),
        };
        let local_bytes = inline_local.map_or(&[][..], |(name, _, _)| name);
        let whole = whole_letters(first);
        let mut block = Vec::with_capacity(
            first.title.len() + defline.len() + local_bytes.len() + whole.len().div_ceil(4),
        );
        block.extend_from_slice(&first.title);
        block.extend_from_slice(defline);
        block.extend_from_slice(local_bytes);
        let (pack_flag, lower) = pack(&whole, &mut block);
        let runs = if lower {
            crate::algorithm::common::masks::lowercase_runs(&whole)
        } else {
            Vec::new()
        };
        let uncut = source.is_some_and(|source| source.uncut_letters().is_some());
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
        let extra =
            (fallback_believed.is_some() || !runs.is_empty() || start != 0 || around.is_some())
                .then(|| {
                    Box::new(Extra {
                        believed: fallback_believed,
                        runs,
                        start,
                        around,
                    })
                });
        let local_flags = match inline_local {
            Some((_, strand, hist)) => {
                LOCAL_BELIEVED | (strand << STRAND_SHIFT) | (u8::from(hist) * LOCAL_HIST)
            }
            None => 0,
        };
        Self {
            title: to_u32(first.title.len()),
            defline: to_u32(defline.len()),
            local_id: to_u32(local_bytes.len()),
            letters: to_u32(whole.len()),
            flags: (u8::from(source.is_some()) * HAS_SOURCE) | pack_flag | local_flags,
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
    #[cold]
    #[inline(never)]
    pub(crate) fn source(&self) -> Option<(&[u8], Option<Arc<BelievedIds>>)> {
        (self.flags & HAS_SOURCE != 0).then(|| {
            let from = self.title as usize;
            let defline_end = from + self.defline as usize;
            let believed = if self.flags & LOCAL_BELIEVED != 0 {
                let name = &self.block[defline_end..defline_end + self.local_id as usize];
                let strand = match (self.flags >> STRAND_SHIFT) & 3 {
                    1 => SeqLocStrand::Plus,
                    2 => SeqLocStrand::Minus,
                    3 => SeqLocStrand::Both,
                    _ => SeqLocStrand::Unknown,
                };
                let mut ids = BelievedIds::new(
                    vec![ParsedSeqId::Local(ObjectId::Str(name.to_vec()))],
                    strand,
                );
                ids.hist = self.flags & LOCAL_HIST != 0;
                Some(Arc::new(ids))
            } else {
                self.extra
                    .as_deref()
                    .and_then(|extra| extra.believed.clone())
            };
            (&self.block[from..defline_end], believed)
        })
    }

    /// Up to `count` of the record's letters from its letter `from` (in the record) on, in upper
    /// case (`RepeatQuery::set_up_parts` reads their case from the query's own letters): none
    /// where the record holds none there (`letters_from`).
    #[cold]
    #[inline(never)]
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
    #[cold]
    #[inline(never)]
    pub(crate) fn whole_letters(&self) -> Vec<u8> {
        let mut letters = self.unpack(0..self.letters as usize);
        if let Some(extra) = self.extra.as_deref() {
            apply_lowercase_runs(&mut letters, &extra.runs);
        }
        letters
    }

    /// The record, numbered by its local id `internal_id`, as the `-subject` archive writes the
    /// Bioseq of a found query that `-query_loc` skipped in the place of the record found as it
    /// (`native::SubjectRecords::resolve`, line RG-XT item X7-6c): its title, its defline and
    /// Seq-ids (`source`) and its whole letters (`whole_letters`), uncut.
    #[cold]
    #[inline(never)]
    pub(crate) fn found_query(&self, internal_id: &str) -> FastaRecord {
        let source = self.source().map(|(defline, believed)| {
            Box::new(crate::blastinput::fasta_reader::RecordSource {
                defline: defline.to_vec(),
                uncut: None,
                believed,
                cut_from: 0,
                uncut_length: 0,
            })
        });
        FastaRecord {
            internal_id: internal_id.to_owned(),
            title: self.title().to_vec(),
            sequence: self.whole_letters(),
            lowercase_masks: Vec::new(),
            source,
            around: None,
            skipped: None,
        }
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
        if self.flags & (PACKED | PACKED_2BIT) == 0 {
            return self.data()[range].to_vec();
        }
        range.map(|at| self.upper_at(at)).collect()
    }

    /// The letter `at` of the whole letters, in upper case.
    fn upper_at(&self, at: usize) -> u8 {
        let data = self.data();
        if self.flags & PACKED_2BIT != 0 {
            let byte = data[at / 4];
            return ACGT[usize::from((byte >> (6 - 2 * (at & 3))) & 3)];
        }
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
        &self.block[(self.title + self.defline + self.local_id) as usize..]
    }
}

/// If `believed` is a single simple local string Seq-id with default metadata (`shared == None`,
/// `shown`, `named_molecule == None`), returns its bytes, its 2-bit `SeqLocStrand` code and its
/// mark of a Seq-hist alignment (`hist`, `LOCAL_HIST`) so `HeldRecord` can store it inline without
/// keeping `Arc<BelievedIds>` alive.
fn inline_local_believed(believed: &BelievedIds) -> Option<(&[u8], u8, bool)> {
    if believed.shared.is_some()
        || !believed.shown
        || believed.named_molecule.is_some()
        || believed.ids.len() != 1
    {
        return None;
    }
    let ParsedSeqId::Local(ObjectId::Str(name)) = &believed.ids[0] else {
        return None;
    };
    if believed.best != believed.ids[0] {
        return None;
    }
    let strand = match believed.strand {
        SeqLocStrand::Unknown => 0,
        SeqLocStrand::Plus => 1,
        SeqLocStrand::Minus => 2,
        SeqLocStrand::Both => 3,
    };
    Some((name.as_slice(), strand, believed.hist))
}

/// The record `record`'s whole letters as the shared reader holds them, lower case where the
/// reader's masks lie (`FastaRecord::archive_letters`, which a record cut to its interval keeps
/// so; BLASTX's reader keeps every other record's letters in upper case, its masks apart).
fn whole_letters(record: &FastaRecord) -> Cow<'_, [u8]> {
    let kept_whole = record
        .source
        .as_deref()
        .is_some_and(|source| source.uncut_letters().is_some());
    if kept_whole || record.lowercase_masks.is_empty() {
        return Cow::Borrowed(record.archive_letters());
    }
    let mut letters = record.sequence.clone();
    apply_lowercase_runs(&mut letters, &record.lowercase_masks);
    Cow::Owned(letters)
}

fn apply_lowercase_runs(letters: &mut [u8], runs: &[(i32, i32)]) {
    for &(left, right) in runs {
        letters[left as usize..=right as usize].make_ascii_lowercase();
    }
}

/// Appends `letters` to `block` as 2 bits each (`PACKED_2BIT`) where every letter is `A`, `C`,
/// `G`, or `T` in either case; else as 4 bits each (`PACKED`, `ROWS`) where every letter is one of
/// `LETTERS` in either case; else as bytes, in upper case. Returns the packing flag (`PACKED_2BIT`,
/// `PACKED`, or `0`) and whether any letter is in lower case.
fn pack(letters: &[u8], block: &mut Vec<u8>) -> (u8, bool) {
    let from = block.len();
    if let Some(lower) = pack_2bit(letters, block) {
        return (PACKED_2BIT, lower);
    }
    block.truncate(from);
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
        return (0, any & LOWER != 0);
    }
    (PACKED, any & LOWER != 0)
}

/// Appends `letters` to `block` as 2 bits each (`ACGT_ROWS`), four to a byte, when every byte is
/// `A`, `C`, `G`, or `T` in either case. Returns `Some(has_lower)` on success, or `None` if any
/// letter is outside `ACGT` (leaving partial output for the caller to truncate).
fn pack_2bit(letters: &[u8], block: &mut Vec<u8>) -> Option<bool> {
    let from = block.len();
    block.resize(from + letters.len().div_ceil(4), 0);
    let (quads, rest) = letters.as_chunks::<4>();
    let out = &mut block[from..];
    let mut any = 0u8;
    for (byte, quad) in out.iter_mut().zip(quads) {
        let c0 = ACGT_ROWS[usize::from(quad[0])];
        let c1 = ACGT_ROWS[usize::from(quad[1])];
        let c2 = ACGT_ROWS[usize::from(quad[2])];
        let c3 = ACGT_ROWS[usize::from(quad[3])];
        any |= c0 | c1 | c2 | c3;
        *byte = ((c0 & 3) << 6) | ((c1 & 3) << 4) | ((c2 & 3) << 2) | (c3 & 3);
    }
    if !rest.is_empty() {
        let mut tail = 0u8;
        for (i, &letter) in rest.iter().enumerate() {
            let c = ACGT_ROWS[usize::from(letter)];
            any |= c;
            tail |= (c & 3) << (6 - 2 * i);
        }
        out[quads.len()] = tail;
    }
    (any & NON_ACGT == 0).then_some(any & LOWER != 0)
}

/// Packs the letters `letters` into `bytes` (`pack`) and returns the OR of their flags (`NONE`,
/// `LOWER`). A block of `A`, `C`, `G`, `T` and `N` only (most) uses the shared block packer
/// (`pack::pack_common_block`, without a table and without a branch a letter); else `ROWS`.
#[inline(always)]
fn pack_block(letters: &[u8; BLOCK], bytes: &mut [u8; BLOCK / 2]) -> u8 {
    if pack_common_block(letters, bytes, common_code) {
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
