//! NCBI's accession guide (`SAccGuide` of `c++/src/objects/seqloc/Seq_id.cpp`) and
//! `CSeq_id::IdentifyAccession`: the type of a bare accession such as `XP_011520000.1` (a
//! RefSeq protein) or `P69905` (Swiss-Prot), as `makeblastdb -parse_seqids` reads it.
//!
//! The rules are NCBI's built-in guide (`kBuiltInGuide`, `accguide2.inc` of 2.17.0, which
//! makeblastdb uses: no `accguide2.txt` data file is looked for, so the result does not depend
//! on the machine). NCBI reads its text into the guide's maps at the first lookup
//! (`SAccGuide::SAccGuide()`); LOSAT has the maps that this reading makes, as tables of the
//! program: `tables.rs` (the formats, prefixes, wildcards, specials and general databases, sorted
//! as the maps are) and `specials.bin` (the bit ranges of the small specials), so a lookup reads
//! them and no program reads the text when it starts. The test `the_tables_are_the_loaded_guide_s`
//! writes the two files from the guide that the model of NCBI's reading (`builder.rs`, test-only)
//! builds from the text, and checks the files of the repository against it: the text is kept
//! beside this module, made by `LOSAT/tests/accguide/make_accguide.py`: `rules.txt` (every line
//! that `AddRule` reads, without its comment) and `ranges.bin` (the range lines of `special2`
//! blocks, four bits per character).
//!
//! What is not ported: the branches of `AddRule` for a type name that this build does not
//! know (the fallbacks: every name of the built-in guide is known, which the tests check),
//! the diagnostics of the loading (`ERR_POST_X` 2-21: the built-in guide raises none of
//! Warning severity, also checked; the Info ones are not shown by makeblastdb), and the
//! fallback warning of `IdentifyAccession` (no value of the built-in guide is a fallback).

#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "NCBI's whole EAccessionInfo and its names (sc_AccInfoArray): the test-only builder reads the guide's type names with them; the program reads the values from the tables"
    )
)]
mod acc_info;
#[cfg(test)]
mod builder;

pub use acc_info::*;

use super::model::ParsedSeqId;
// The masks of the guide are letters, `_` and `?` (`NStr::MatchesMask`); the loading refuses a mask
// with `*`, `[` or `\`, and a NUL character of an accession matches nothing.
use crate::ncbi_str::matches_mask;

/// A `CSeq_id::EAccessionInfo` value.
pub type AccInfo = u32;

/// `CSeq_id::GetAccType`: the Seq-id type of an accession's value (an `E_Choice`, 0 for
/// `e_not_set`).
///
/// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:562-563
pub fn acc_type(info: AccInfo) -> u32 {
    info & TYPE_MASK
}

/// The parse flags of `CSeq_id` (`EParseFlags`) that the accession functions read.
///
/// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:75-103
pub mod parse_flags {
    pub const PARTIAL_OK: u32 = 0x01;
    pub const RAW_TEXT: u32 = 0x02;
    pub const RAW_GI: u32 = 0x04;
    pub const ANY_RAW: u32 = RAW_TEXT | RAW_GI;
    pub const VALID_LOCAL: u32 = 0x08;
    pub const ANY_LOCAL: u32 = 0x18;
    pub const NO_FASTA: u32 = 0x20;
    pub const FALLBACK_OK: u32 = 0x40;
    pub const DEFAULT: u32 = RAW_TEXT | VALID_LOCAL;
}
use parse_flags::RAW_GI;
use parse_flags::RAW_TEXT;

/// A diagnostic that NCBI's Seq-id code posts (`ERR_POST_X` with a subcode, as a warning carrying
/// the message, in Seq_id.cpp, whose error code is `NCBI_ERRCODE_X` 1306): the caller writes it as
/// `Warning: (1306.<subcode>) [<application>] <message>`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SeqIdWarning {
    pub subcode: u32,
    /// The warning's text, as bytes (an id's text keeps its bytes: probe R3 of line LIB-B).
    pub message: Vec<u8>,
}

/// `kMaxSmallSpecialDigits` and `kBVSizes`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:866-884
const MAX_SMALL_SPECIAL_DIGITS: u32 = 9;
const BV_SIZES: [u32; 10] = [
    1,
    10,
    100,
    1_000,
    10_000,
    100_000,
    1_000_000,
    10_000_000,
    100_000_000,
    1_000_000_000,
];

/// `SAccGuide::s_Key`, given the number of `letters` and of `digits`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:952-953
fn format_key(letters: usize, digits: usize) -> u32 {
    ((letters as u32 & 0xffff) << 16) | (digits as u32 & 0xffff)
}

/// `NStr::StringToUInt` with `NStr::fConvErr_NoThrow` (`ncbi_str::string_to_uint`, 0 for an
/// error) of the guide's numbers (`version`, the `<letters>+<digits>` of a rule) and of a bit
/// position (`NStr::StringToNumeric` into a value, `x_SplitSpecial`). These are ASCII digits
/// alone: the guide is compiled in (`rules.txt`), and the bit positions of an accession are cut
/// from the digits after its letters (`x_IdentifyAccession` keys the rules by their counts); on
/// such text NCBI's throwing `StringToNumeric` forms read the same values.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1048
fn bit_number(digits: &[u8]) -> u32 {
    crate::ncbi_str::string_to_uint(digits).unwrap_or(0)
}

/// The size of an accession of the format `fmt` (`x_SplitSpecial`'s normal size).
fn normal_size(fmt: u32) -> usize {
    (fmt >> 16) as usize + (fmt & 0xffff) as usize
}

/// The number of last digits that `x_SplitSpecial` reads as the bit of an accession of the
/// format's size, at most `kMaxSmallSpecialDigits`; the letters and digits before them key the
/// small special.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1599-1605
fn bit_digits(fmt: u32) -> u32 {
    let digits = fmt & 0xffff;
    if digits == MAX_SMALL_SPECIAL_DIGITS + 1 {
        digits - 2
    } else {
        digits.min(MAX_SMALL_SPECIAL_DIGITS)
    }
}

/// `SAccGuide::x_SplitSpecial` of `acc` and `fmt`: the length of the prefix that keys the special
/// and the number that is its bit.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1596-1625
fn split_special(acc: &[u8], fmt: u32) -> (usize, u32) {
    let raw_digits = fmt & 0xffff;
    let digits = bit_digits(fmt);
    if acc.len() == normal_size(fmt) {
        let pos = acc.len() - digits as usize;
        (pos, bit_number(&acc[pos..]))
    } else {
        let mut pos = (fmt >> 16) as usize + 2;
        let mut result = bit_number(acc.get(pos + 1..).unwrap_or_default());
        if digits == raw_digits {
            pos -= 2;
            let high = bit_number(&acc[pos..(pos + 2).min(acc.len())]);
            result = result.wrapping_add(high.wrapping_mul(BV_SIZES[digits as usize - 2]));
        }
        (pos, result)
    }
}

/// The longest prefix, wildcard or accession of the guide's tables (a big special of a format
/// `<6 letters>+9`).
const KEY_SIZE: usize = 15;

/// A prefix, wildcard, small special or accession of the tables, or a general database's name.
/// It holds its bytes rather than pointing at them: a table of pointers would be relocated by
/// every start of the program (thousands of entries), and these tables are not.
#[derive(Clone, Copy)]
struct Key {
    bytes: [u8; KEY_SIZE],
    len: u8,
}

/// The key of `text`; at most `KEY_SIZE` bytes, which the compiler checks for every key of the
/// tables (they are constants).
const fn key(text: &[u8]) -> Key {
    assert!(
        text.len() <= KEY_SIZE,
        "a key of the guide is at most 15 bytes"
    );
    let mut bytes = [0; KEY_SIZE];
    let mut i = 0;
    while i < text.len() {
        bytes[i] = text[i];
        i += 1;
    }
    Key {
        bytes,
        len: text.len() as u8,
    }
}

impl Key {
    fn get(&self) -> &[u8] {
        &self.bytes[..usize::from(self.len)]
    }
}

/// The items `start..end` of a table.
type Span = (u32, u32);

fn span<T>(table: &[T], (start, end): Span) -> &[T] {
    &table[start as usize..end as usize]
}

/// `SAccGuide::SSubMap` of one format (`<letters>+<digits>`, keyed as `s_Key`): the spans of its
/// entries in the tables. `prefixes`, `big_specials` (by their last accession) and
/// `small_specials` are sorted as the maps (by their bytes); `wildcards` are in the order of
/// the guide's lines (`TPairs`, a vector).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:889-911
struct Format {
    key: u32,
    prefixes: Span,
    wildcards: Span,
    big_specials: Span,
    small_specials: Span,
}

/// An option of a small special (an item of the multimap `small_specials`, in its order): its
/// value and its bit vector, as the blocks of ranges of `specials.bin` that hold it.
struct SpecialBits {
    value: AccInfo,
    blocks: Span,
}

// The tables: `FORMATS`, `PREFIXES` and `WILDCARDS` (key, value), `BIG_SPECIALS` (last, first,
// value), `SMALL_SPECIALS` (key, its span of `OPTIONS`), `OPTIONS`, `GENERAL_DBS` (`x_InitGeneral`'s
// map) and `SPECIAL_BLOCKS` (the number of blocks of `specials.bin`).
include!("tables.rs");

/// The bit vectors of the small specials: the ranges of their set bits, in blocks of at most 16
/// ranges of one option. The file holds the first bit of each block's first
/// range (`u32` LE, `SPECIAL_BLOCKS` of them), the place of each block's bytes in the data
/// (`u32` LE, one more than the blocks: the last is the end), then the data. A range is one byte
/// (the gap from the end of the range before, less 2, in the high four bits; its length less 1
/// in the low four bits; the first range of a block has gap 0 and starts at the block's first
/// bit), and a value of 15 or more is 15 there and follows as LEB128.
const SPECIALS: &[u8] = include_bytes!("specials.bin");

/// The `u32` word `index` of `specials.bin`.
fn special_word(index: usize) -> u32 {
    let at = 4 * index;
    u32::from_le_bytes([
        SPECIALS[at],
        SPECIALS[at + 1],
        SPECIALS[at + 2],
        SPECIALS[at + 3],
    ])
}

/// The first bit of the block `block`.
fn block_start(block: usize) -> u32 {
    special_word(block)
}

/// A value of a range's byte: `nibble`, or the LEB128 number after it in `data` for 15.
fn range_value(nibble: u8, data: &mut &[u8]) -> u32 {
    if nibble < 15 {
        return u32::from(nibble);
    }
    let mut value = 0u32;
    let mut shift = 0;
    while let Some((&byte, rest)) = data.split_first() {
        *data = rest;
        value |= u32::from(byte & 0x7f) << shift;
        if byte & 0x80 == 0 {
            break;
        }
        shift += 7;
    }
    value
}

/// The ranges (first and last bit) of the block `block` of `specials.bin`, in increasing order.
fn block_ranges(block: usize) -> impl Iterator<Item = (u32, u32)> {
    let place = |index: usize| special_word(SPECIAL_BLOCKS + index) as usize;
    let data_start = 4 * (2 * SPECIAL_BLOCKS + 1);
    let mut data = &SPECIALS[data_start + place(block)..data_start + place(block + 1)];
    let mut next = block_start(block);
    std::iter::from_fn(move || {
        let (&byte, rest) = data.split_first()?;
        data = rest;
        let first = next + range_value(byte >> 4, &mut data);
        let last = first + range_value(byte & 15, &mut data);
        next = last + 2;
        Some((first, last))
    })
}

impl SpecialBits {
    /// `bm::bvector<>::test` of `bit`: whether a range of the option holds it.
    fn test(&self, bit: u32) -> bool {
        let (first, end) = (self.blocks.0 as usize, self.blocks.1 as usize);
        // The blocks that start at or before `bit`: the last of them is the one that can hold it.
        let (mut low, mut high) = (first, end);
        while low < high {
            let middle = low + (high - low) / 2;
            if block_start(middle) <= bit {
                low = middle + 1;
            } else {
                high = middle;
            }
        }
        low > first
            && block_ranges(low - 1)
                .take_while(|&(start, _)| start <= bit)
                .any(|(_, last)| bit <= last)
    }
}

/// Whether the prefix `pfx` of an accession matches the wildcard `mask` (`NStr::MatchesMask`,
/// with a `?` of the mask matching a letter, a digit or a `?` only).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1386-1400
fn wildcard_matches(pfx: &[u8], mask: &[u8]) -> bool {
    matches_mask(pfx, mask)
        && mask.iter().enumerate().all(|(pos, &m)| {
            m != b'?' || {
                let c = pfx.get(pos).copied().unwrap_or(0);
                c.is_ascii_alphanumeric() || c == b'?'
            }
        })
}

/// `SAccGuide::Find` of the format `fmt` and `acc` (an accession whose letters are the
/// format's, or a prefix), on the tables: its prefix rule (or the first wildcard that matches
/// it), and for a rule with `fAcc_specials`, the first option of its small special that holds
/// its bit, else the big special that holds it.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1370-1441
fn find(fmt: u32, acc: &[u8]) -> AccInfo {
    let Ok(index) = FORMATS.binary_search_by_key(&fmt, |format| format.key) else {
        return UNKNOWN;
    };
    let format = &FORMATS[index];
    let pfx = &acc[..((fmt >> 16) as usize).min(acc.len())];
    let prefixes = span(&PREFIXES, format.prefixes);
    let result = match prefixes.binary_search_by(|(key, _)| key.get().cmp(pfx)) {
        Ok(found) => prefixes[found].1,
        Err(_) => span(&WILDCARDS, format.wildcards)
            .iter()
            .find(|(mask, _)| wildcard_matches(pfx, mask.get()))
            .map_or(UNKNOWN, |&(_, value)| value),
    };
    if acc != pfx && result & F_SPECIALS != 0 {
        let (prefix_len, bit) = split_special(acc, fmt);
        let prefix = &acc[..prefix_len];
        let small = span(&SMALL_SPECIALS, format.small_specials);
        if let Ok(found) = small.binary_search_by(|(key, _)| key.get().cmp(prefix)) {
            if let Some(option) = span(&OPTIONS, small[found].1)
                .iter()
                .find(|option| option.test(bit))
            {
                return option.value;
            }
        }
        // The big special with the first last accession at or after `acc`, if it starts at or
        // before `acc`.
        let big = span(&BIG_SPECIALS, format.big_specials);
        if let Some((_, first, value)) = big.get(big.partition_point(|(last, ..)| last.get() < acc))
        {
            if acc >= first.get() {
                return *value;
            }
        }
    }
    result
}

/// `x_InitGeneral`'s value of the general database `db` (the map's keys are upper case, and
/// NCBI looks `db` up in upper case), else `eAcc_general`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1868-1873
fn general_db(db: &[u8]) -> AccInfo {
    GENERAL_DBS
        .iter()
        .find(|(name, _)| name.get().eq_ignore_ascii_case(db))
        .map_or(GENERAL, |&(_, value)| value)
}

/// `CSeq_id::IdentifyAccession` of `acc` with `flags`: the type of a bare accession. `warn` gets the
/// diagnostic of an accession with a protein flag and an unexpected division.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1634-1663
/// (For an empty accession, `acc.size()` less 1 wraps to `NPOS`, which no `find` result passes.)
pub fn identify_accession(acc: &[u8], flags: u32, warn: &mut dyn FnMut(SeqIdWarning)) -> AccInfo {
    let (main_size, has_version) = match acc.iter().position(|&c| c == b'.') {
        None => (acc.len(), false),
        Some(dot) => {
            if dot + 1 >= acc.len() || !acc[dot + 1..].iter().all(u8::is_ascii_digit) {
                return UNKNOWN;
            }
            (dot, true)
        }
    };
    const MAIN_ACC_BUF_SIZE: usize = 32;
    if main_size <= MAIN_ACC_BUF_SIZE {
        let mut main_acc_buf = [0u8; MAIN_ACC_BUF_SIZE];
        let main_acc = &mut main_acc_buf[..main_size];
        main_acc.copy_from_slice(&acc[..main_size]);
        main_acc.make_ascii_uppercase();
        x_identify_accession(main_acc, flags, has_version, warn)
    } else {
        let main = acc[..main_size].to_ascii_uppercase();
        x_identify_accession(&main, flags, has_version, warn)
    }
}

/// `CSeq_id::x_IdentifyAccession` of `main_acc`, with `flags` and `has_version`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1665-1772
/// In NCBI, cases 7, 6 and 5 of this `switch` are commented out, so only case 4 is live.
/// `strchr` also finds the terminating NUL (a NUL at index 4 is a delimiter). The value is
/// never a fallback (see the module), so the fallback branch (Seq_id.cpp:1770-1792) is not
/// ported.
pub fn x_identify_accession(
    main: &[u8],
    flags: u32,
    has_version: bool,
    warn: &mut dyn FnMut(SeqIdWarning),
) -> AccInfo {
    let alnum = |c: u8| c.is_ascii_alphanumeric();
    let alpha = |c: u8| c.is_ascii_alphabetic();
    let digit = |c: u8| c.is_ascii_digit();
    // `main_acc[i]` past the end is NUL (`CTempString::operator[]`).
    let at = |i: usize| main.get(i).copied().unwrap_or(0);
    let Some(digit_pos) = main.iter().position(|&c| digit(c)) else {
        return UNKNOWN;
    };
    let main_size = main.len();
    let mut flag_char = 0u8;
    let non_dig_pos = main[digit_pos..]
        .iter()
        .position(|&c| !digit(c))
        .map(|offset| digit_pos + offset);
    if let Some(non_dig_pos) = non_dig_pos {
        if flags & RAW_TEXT != 0 {
            if !has_version
                && digit_pos == 0
                && main_size >= 4
                && non_dig_pos < 5
                && alnum(at(1))
                && alnum(at(2))
                && alnum(at(3))
            {
                #[expect(
                    clippy::if_same_then_else,
                    reason = "NCBI returns eAcc_pdb both for a delimited ID and in its switch's case 4 (Seq_id.cpp:1683-1710)"
                )]
                if main_size > 4
                    && main_size <= 17
                    && matches!(at(4), b'|' | b'-' | b'_' | 0)
                    && (main_size <= 6 || alnum(at(5)))
                {
                    return acc(SEQID_PDB, OTHER, SEQ);
                } else if main_size == 4 {
                    return acc(SEQID_PDB, OTHER, SEQ);
                }
            }
            let oqp = matches!(at(0), b'O' | b'P' | b'Q');
            #[expect(
                clippy::if_same_then_else,
                reason = "NCBI has the two UniProt patterns as two branches that both return eAcc_swissprot (Seq_id.cpp:1713-1727)"
            )]
            if digit_pos == 1
                && main_size == 6
                && (oqp || alpha(at(2)))
                && digit(at(1))
                && alnum(at(2))
                && alnum(at(3))
                && alnum(at(4))
                && digit(at(5))
            {
                return acc(SEQID_SWISSPROT, OTHER, PROT);
            } else if digit_pos == 1
                && main_size == 10
                && !oqp
                && alpha(at(2))
                && alnum(at(3))
                && alnum(at(4))
                && digit(at(5))
                && alpha(at(6))
                && alnum(at(7))
                && alnum(at(8))
                && digit(at(9))
            {
                return acc(SEQID_SWISSPROT, OTHER, PROT);
            } else if !has_version
                && digit_pos == 0
                && (non_dig_pos == 6 || non_dig_pos == 7)
                && (main_size == non_dig_pos + 1
                    || at(non_dig_pos + 1) == b':'
                    || (alpha(at(non_dig_pos + 1))
                        && (main_size == non_dig_pos + 2 || at(non_dig_pos + 2) == b':')))
            {
                return acc(SEQID_PRF, OTHER, PROT);
            } else if digit_pos >= 4
                && non_dig_pos == digit_pos + 2
                && main_size - non_dig_pos >= 6
                && at(3) != b'_'
                && matches!(at(non_dig_pos), b'S' | b'P')
                && main[non_dig_pos + 1..].iter().all(|&c| digit(c))
            {
                flag_char = at(non_dig_pos);
            } else {
                return UNKNOWN;
            }
        }
    }

    if digit_pos == 0 {
        return if flags & RAW_GI != 0
            && !has_version
            && at(0) != b'0'
            && main.iter().all(|&c| digit(c))
        {
            GI
        } else {
            UNKNOWN
        };
    } else if flags & RAW_TEXT == 0 {
        return UNKNOWN;
    }

    let flag_len = usize::from(flag_char != 0);
    let digit_count = main_size - digit_pos - flag_len;
    let mut ai = find(format_key(digit_pos, digit_count), main);
    ai &= !F_SPECIALS;
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1793-1829
    if flag_char == b'P' {
        match ai & DIVISION_MASK {
            TARGETED | WGS => ai = (ai & TYPE_MASK) | WGS | F_PROT,
            TSA => ai = (ai & TYPE_MASK) | TSA | F_PROT,
            division => {
                warn(SeqIdWarning {
                    subcode: 11,
                    message: [
                        main,
                        format!(
                            ": Protein flag found with unexpected division {}",
                            division >> 8
                        )
                        .as_bytes(),
                    ]
                    .concat(),
                });
                ai = (ai & (TYPE_MASK | DIVISION_MASK)) | F_PROT;
            }
        }
    }
    if matches!(ai & DIVISION_MASK, TARGETED | TSA | WGS | WGS_INTERMED)
        && digit_pos >= 4
        && main
            .get(digit_pos + 2..)
            .unwrap_or_default()
            .iter()
            .all(|&c| c == b'0')
    {
        return ai | F_MASTER;
    }
    ai
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1094-1108
/// `IsLocalId`: whether `id` is a local Seq-id, or one whose `IdentifyAccession` (the member
/// function's default flags) is `eAcc_local` or `eAcc_general`. The archive's and the search
/// strategy's request then holds the queries' Bioseqs (`CExportStrategy::x_Process_Query`).
pub fn is_local_id(id: &ParsedSeqId) -> bool {
    let info = identify_seq_id(
        id,
        parse_flags::ANY_RAW | parse_flags::ANY_LOCAL,
        &mut |_| {},
    );
    matches!(id, ParsedSeqId::Local(_)) || info == LOCAL || info == GENERAL
}

/// `CSeq_id::IdentifyAccession` with `flags`, on a Seq-id (the member function; its default
/// flags are `fParse_AnyRaw` and `fParse_AnyLocal` together).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1832-1876
pub fn identify_seq_id(
    id: &ParsedSeqId,
    flags: u32,
    warn: &mut dyn FnMut(SeqIdWarning),
) -> AccInfo {
    let seq_type = choice(id);
    match id {
        ParsedSeqId::Pir(_) | ParsedSeqId::Swissprot(_) | ParsedSeqId::Prf(_) => seq_type | F_PROT,
        ParsedSeqId::General(dbtag) => general_db(&dbtag.db),
        _ => match id.textseq() {
            Some(text) => match &text.accession {
                Some(accession) => {
                    let ai = identify_accession(accession, flags, warn);
                    let type2 = acc_type(ai);
                    let div2 = ai & DIVISION_MASK;
                    if type2 == SEQID_NOT_SET {
                        (ai & FLAG_MASK) | seq_type
                    } else if type2 == seq_type {
                        ai
                    } else if seq_type == SEQID_TPE
                        && type2 == SEQID_EMBL
                        && (div2 == OTHER || div2 == WGS)
                    {
                        (ai & !TYPE_MASK) | seq_type
                    } else {
                        seq_type
                    }
                }
                None => seq_type,
            },
            None => seq_type,
        },
    }
}

/// `CSeq_id::Which()` of a Seq-id: its `E_Choice`.
pub fn choice(id: &ParsedSeqId) -> u32 {
    u32::from(id.alternative()) + 1
}

#[cfg(test)]
mod tests;
