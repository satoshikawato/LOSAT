//! NCBI's accession guide (`SAccGuide` of `c++/src/objects/seqloc/Seq_id.cpp`) and
//! `CSeq_id::IdentifyAccession`: the type of a bare accession such as `XP_011520000.1` (a
//! RefSeq protein) or `P69905` (Swiss-Prot), as `makeblastdb -parse_seqids` reads it.
//!
//! The rules are NCBI's built-in guide (`kBuiltInGuide`, `accguide2.inc` of 2.17.0, which
//! makeblastdb uses: no `accguide2.txt` data file is looked for, so the result does not depend
//! on the machine). NCBI reads the guide's 25,742 lines (25,549 with a rule) at the first lookup
//! of each run (`SAccGuide::SAccGuide`). The result is the same in every run, so
//! `LOSAT/tests/accguide/make_accguide.py` does that loading once and writes what it gives to two
//! files beside this module, `guide_tables.rs` and `ranges.bin`; a lookup searches them in place,
//! and nothing is built at run time.
//!
//! What the script refuses, and so what is not ported: the fallbacks (`AddRule` for a type name that
//! this build does not know, and the fallback warning of `IdentifyAccession`) and the diagnostics of
//! Warning severity of the loading (`ERR_POST_X` 2-21). The built-in guide has no such name and
//! raises none of them.

mod acc_info;
mod guide_tables;

use std::ops::Range;

pub use acc_info::*;

use super::model::ParsedSeqId;
use guide_tables::*;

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

/// `SAccGuide::SSubMap`: the rules of one format (`<letters>+<digits>`, see [`format_key`]), as the
/// places of its rows in the tables of `guide_tables.rs`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:889-911
struct Format {
    fmt: u32,
    prefixes: Range<usize>,
    wildcards: Range<usize>,
    small_specials: Range<usize>,
    big_specials: Range<usize>,
}

/// The bits of the small specials (`bm::bvector<>` in NCBI, up to 10^9 bits long and mostly empty)
/// as sorted, disjoint, non-adjacent ranges in blocks of 32 bytes; `make_accguide.py` has the form.
const RANGE_BLOCKS: &[[u8; 32]] = include_bytes!("ranges.bin").as_chunks().0;

/// The first bit of a block's ranges.
fn first_bit(block: &[u8; 32]) -> u32 {
    u32::from_le_bytes([block[0], block[1], block[2], block[3]])
}

/// The ranges of a block, each as its first and its last bit.
fn ranges(block: &[u8; 32]) -> impl Iterator<Item = (u32, u32)> + '_ {
    let mut nibbles = block[4..].iter().flat_map(|&byte| [byte >> 4, byte & 15]);
    // The next number: 3 bits a nibble, the lowest first (0 at the end of the block).
    let mut number = move || {
        let (mut value, mut shift) = (0, 0);
        for nibble in nibbles.by_ref() {
            value |= u32::from(nibble & 7) << shift;
            shift += 3;
            if nibble < 8 {
                break;
            }
        }
        value
    };
    let mut next = Some(first_bit(block));
    std::iter::from_fn(move || {
        let start = next?;
        let end = start + number();
        let unset = number();
        next = (unset != 0).then(|| end + unset + 1);
        Some((start, end))
    })
}

/// `operator[]` of the bit vector that `blocks` hold.
fn is_set(blocks: &[[u8; 32]], bit: u32) -> bool {
    let after = blocks.partition_point(|block| first_bit(block) <= bit);
    after > 0
        && ranges(&blocks[after - 1])
            .take_while(|&(start, _)| start <= bit)
            .any(|(_, end)| bit <= end)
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

/// A bit position (`NStr::StringToNumeric` into a value, `x_SplitSpecial`), 0 for an error
/// (`ncbi_str::string_to_uint`). It is cut from the digits after the letters of an accession
/// (`x_IdentifyAccession` keys the rules by their counts), and on ASCII digits alone NCBI's throwing
/// `StringToNumeric` forms read the same value.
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

/// `SAccGuide::Find` (with `fmt` and `acc_or_pfx`) in the built-in guide: the value of an accession
/// (or of a prefix) of the format `fmt`. NCBI's `key_used` serves the diagnostics of the loading
/// alone.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1370-1441
fn find(fmt: u32, acc_or_pfx: &[u8]) -> AccInfo {
    let Ok(place) = FORMATS.binary_search_by_key(&fmt, |format| format.fmt) else {
        return UNKNOWN;
    };
    let format = &FORMATS[place];
    // A key of the tables has as many characters as the format has letters.
    let letters = (fmt >> 16) as usize;
    let pfx = &acc_or_pfx[..letters.min(acc_or_pfx.len())];
    let prefixes = &PREFIXES[format.prefixes.clone()];
    let result = match prefixes.binary_search_by(|(prefix, _)| prefix[..letters].cmp(pfx)) {
        Ok(place) => prefixes[place].1,
        Err(_) => WILDCARDS[format.wildcards.clone()]
            .iter()
            .find(|(mask, _)| matches_wildcard(pfx, &mask[..letters]))
            .map_or(UNKNOWN, |&(_, value)| value),
    };
    if acc_or_pfx != pfx && result & F_SPECIALS != 0 {
        let (prefix_len, bit) = split_special(acc_or_pfx, fmt);
        let prefix = &acc_or_pfx[..prefix_len];
        let options = &SMALL_SPECIALS[format.small_specials.clone()];
        let first = options.partition_point(|(key, _, _)| &key[..letters] < prefix);
        for (key, value, blocks) in &options[first..] {
            if &key[..letters] != prefix {
                break;
            }
            if is_set(
                &RANGE_BLOCKS[usize::from(blocks.start)..usize::from(blocks.end)],
                bit,
            ) {
                return *value;
            }
        }
        let big_specials = &BIG_SPECIALS[format.big_specials.clone()];
        let size = normal_size(fmt);
        let place = big_specials.partition_point(|(last, _, _)| &last[..size] < acc_or_pfx);
        if let Some((_, first, value)) = big_specials.get(place) {
            if acc_or_pfx >= &first[..size] {
                return *value;
            }
        }
    }
    result
}

/// Whether the wildcard `mask` of the guide (letters, `_` and `?`) matches `pfx`: `NStr::MatchesMask`
/// with the check of `Find` that `?` stands for a letter or a digit (or for itself, in a prefix rule).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1387-1410
fn matches_wildcard(pfx: &[u8], mask: &[u8]) -> bool {
    pfx.len() == mask.len()
        && pfx
            .iter()
            .zip(mask)
            .all(|(&c, &m)| c == m || (m == b'?' && c.is_ascii_alphanumeric()))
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

/// The databases of `SAccGuide::x_InitGeneral`, which the built-in guide's `gnl` rules (it has none)
/// would replace.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:1484-1498
const GENERAL_NUC_DATABASES: [&[u8]; 5] =
    [b"SRA", b"TI", b"TR_ASSM_CH", b"TRACE_ASSM", b"TRACE_CHGR"];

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
        ParsedSeqId::General(dbtag) => {
            let is_nuc = |db: &&[u8]| dbtag.db.eq_ignore_ascii_case(db);
            if GENERAL_NUC_DATABASES.iter().any(is_nuc) {
                GENERAL_NUC
            } else {
                GENERAL
            }
        }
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
