//! The Bioseq of a query or subject record in a BLAST archive.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:597-603
//! A record is `id { local str "Query_N" }` (`Subject_N` for `-subject`), `descr` with the
//! `CFastaReader` user object (the raw defline line) and the `title` (absent when it is
//! empty), and `inst` (`repr raw`, `mol na|aa`, the length and the data: `ncbi2na` when every
//! nucleotide is A, C, G or T, else `ncbi4na` for the whole sequence; protein `ncbieaa`; an
//! empty record is `repr virtual` with no data). A record that `-parse_deflines` read from a first
//! word with a range (`x:10-40`) has the generated id and the Seq-hist alignment to the defline's
//! id (`CFastaReader::PostProcessIDs`): the reader marks it (`BioseqInput::hist`), and the
//! alignment is read from its defline (`believed::range_hist`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:619-645

use crate::report::seqid::SeqId;
use crate::report::serial::bioseq::{
    SeqData, SeqHistAlignment, SeqInst, SeqRepr, Seqdesc, UserData, UserObject,
};
use crate::report::serial::encoder::Encoder;

/// The letters of a record to write.
#[derive(Clone, Copy, Debug)]
pub enum BioseqLetters<'a> {
    Ascii(&'a [u8]),
    /// A protein subject's, as its set holds them.
    Coded(crate::blastinput::coded_subjects::CodedLetters<'a>),
}

impl BioseqLetters<'_> {
    pub fn len(&self) -> usize {
        match self {
            Self::Ascii(letters) => letters.len(),
            Self::Coded(letters) => letters.len(),
        }
    }
}

/// A record to write as a Bioseq.
#[derive(Clone, Debug)]
pub struct BioseqInput<'a> {
    /// `Query_N` or `Subject_N`.
    pub id: &'a str,
    /// With `-parse_deflines`: the record's Seq-ids, written instead of `id`.
    pub ids: Option<&'a [crate::seqid::ParsedSeqId]>,
    /// With `-parse_deflines` and an id that is not local: the query as a Seq-loc.
    pub seq_loc: Option<QuerySeqLoc<'a>>,
    /// The defline line as read, with its `>` and without the line end (`>` and the title for a
    /// record that kept none).
    pub defline: std::borrow::Cow<'a, [u8]>,
    /// The title (the defline after the `>` up to the first control byte, trimmed).
    pub title: &'a [u8],
    /// The letters as the reader keeps them (lower case where the lower-case mask covers
    /// them; a nucleotide `U` is already `T`).
    pub letters: BioseqLetters<'a>,
    pub protein: bool,
    /// Whether the Bioseq holds the Seq-hist alignment of `defline`'s first word, as the reader
    /// marked the record's Seq-ids (`fasta_reader::believed::BelievedIds::hist`): one read with the
    /// ids from a first word with a range.
    pub hist: bool,
}

/// The strand of a query's Seq-loc (`CBlastFastaInputSource::x_FastaToSeqLoc`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqLocStrand {
    Unknown,
    Plus,
    Minus,
    Both,
}

impl SeqLocStrand {
    /// The strand a nucleotide program reads with `-strand value`.
    pub fn of_option(value: &str) -> Self {
        match value {
            "plus" => Self::Plus,
            "minus" => Self::Minus,
            _ => Self::Both,
        }
    }
}

/// A query as the Seq-loc of the archive's `seq-loc-list`: the searched interval and the
/// record's Seq-align id (`CBlastInputReader` with `-parse_deflines`, an id that is not local).
#[derive(Clone, Copy, Debug)]
pub struct QuerySeqLoc<'a> {
    pub from: i32,
    pub to: i32,
    pub strand: SeqLocStrand,
    pub id: &'a crate::seqid::ParsedSeqId,
}

/// `NCBI4na` code of an upper-case nucleotide letter (`-ACMGRSVTWYHKDBN`); a letter outside
/// the table is `N`.
const fn ncbi4na_code(letter: u8) -> u8 {
    match letter {
        b'-' => 0,
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}

/// The `ncbi4na` code of every byte (`pack_ncbi4na`): `ncbi4na_code` of the byte in upper case.
const NCBI4NA_CODES: [u8; 256] = {
    let mut table = [0; 256];
    let mut byte = 0;
    while byte < 256 {
        table[byte] = ncbi4na_code((byte as u8).to_ascii_uppercase());
        byte += 1;
    }
    table
};

// No NCBI counterpart: LOSAT_X_ARCHPACK, a strict-set switch (`utils/xswitch.rs`), on unless it is
// `0`, which packs one letter at a time (`pack_nucleotides_by_letter`, `pack_ncbi4na_by_letter`).
// Read once per process.
fn x_archpack() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_ARCHPACK"))
}

// No NCBI counterpart: counters (with the `xstats` feature) of the letters that
// `pack_nucleotides_by_four` packed four a byte (`ncbi2na`) and of those that
// `pack_ncbi4na_by_table` packed two a byte (`ncbi4na`), for the line at exit; they change no
// value.
static X_ARCHPACK_NCBI2NA: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_ARCHPACK_NCBI4NA: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// LOSAT_X_ARCHPACK: with LOSAT_X_STATS, the `[X_STATS] ARCHPACK ncbi2na=N ncbi4na=M` line at exit
/// (only when a count is not zero): the letters that `pack_nucleotides_by_four` packed four a byte
/// and those that `pack_ncbi4na_by_table` packed two a byte, none with `LOSAT_X_ARCHPACK=0`. The
/// search programs print it; blast_formatter's run ends before the exit reports
/// (`cli::main_entry`), so its loader's `pack_ncbi4na` is shown by a unit test
/// (`the_default_packs_by_four_and_through_the_table`).
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub(crate) fn x_archpack_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_none() {
        return;
    }
    let ncbi2na = X_ARCHPACK_NCBI2NA.load(std::sync::atomic::Ordering::Relaxed);
    let ncbi4na = X_ARCHPACK_NCBI4NA.load(std::sync::atomic::Ordering::Relaxed);
    if ncbi2na > 0 || ncbi4na > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] ARCHPACK ncbi2na={ncbi2na} ncbi4na={ncbi4na}"
        );
    }
}

/// The packed data of a nucleotide sequence: `ncbi2na` (`true`) when every letter is A, C,
/// G or T, else `ncbi4na`.
pub fn pack_nucleotides(letters: &[u8]) -> (bool, Vec<u8>) {
    if x_archpack() {
        pack_nucleotides_by_four(letters)
    } else {
        pack_nucleotides_by_letter(letters)
    }
}

/// Whether `letter` is not A, C, G or T in either case: clearing bit 5 (`0xdf`) makes a lower-case
/// letter upper case and maps no other byte onto `A`, `C`, `G` or `T`. Without a branch or a table,
/// so that a loop over the letters tests many at once.
#[inline(always)]
const fn not_ncbi2na(letter: u8) -> bool {
    let upper = letter & 0xdf;
    !((upper == b'A') | (upper == b'C') | (upper == b'G') | (upper == b'T'))
}

/// The byte of the `ncbi2na` codes of four letters, each A, C, G or T in either case, the first in
/// the high bits. Bits 1 and 2 of a letter XOR bits 2 and 3 give its code: `A` 0x41 and `a` 0x61 0,
/// `C` 0x43 and `c` 0x63 1, `G` 0x47 and `g` 0x67 2, `T` 0x54 and `t` 0x74 3. In the
/// little-endian word of the four letters the two shifts and the mask `0x0303_0303` keep, in the
/// low two bits of each byte, bits of the same byte only; the product with
/// `2^30 + 2^20 + 2^10 + 1` then puts code `k` (byte `k`) at bits `30 - 2 k` of bits 24 to 31, the
/// other terms below bit 22 or above bit 33, where they never carry into bits 24 to 31.
#[inline(always)]
fn ncbi2na_byte(four: [u8; 4]) -> u8 {
    let word = u32::from_le_bytes(four);
    let codes = ((word >> 1) ^ (word >> 2)) & 0x0303_0303;
    ((u64::from(codes) * 0x4010_0401) >> 24) as u8
}

/// `pack_nucleotides` four letters at a time: one pass tests every letter (no `ncbi2na` buffer for
/// a sequence that is `ncbi4na`), a second packs four letters into each byte (`ncbi2na_byte`; the
/// last letters with `A` after them, whose code is 0).
fn pack_nucleotides_by_four(letters: &[u8]) -> (bool, Vec<u8>) {
    if letters
        .iter()
        .fold(false, |found, &letter| found | not_ncbi2na(letter))
    {
        return (false, pack_ncbi4na_by_table(letters));
    }
    crate::utils::xstats::add(&X_ARCHPACK_NCBI2NA, letters.len() as u64);
    let (fours, rest) = letters.as_chunks::<4>();
    let mut packed = Vec::with_capacity(letters.len().div_ceil(4));
    packed.extend(fours.iter().map(|&four| ncbi2na_byte(four)));
    if !rest.is_empty() {
        let mut four = [b'A'; 4];
        four[..rest.len()].copy_from_slice(rest);
        packed.push(ncbi2na_byte(four));
    }
    (true, packed)
}

/// `pack_nucleotides` one letter at a time (`LOSAT_X_ARCHPACK=0`).
fn pack_nucleotides_by_letter(letters: &[u8]) -> (bool, Vec<u8>) {
    let two_bit = |letter: u8| match letter.to_ascii_uppercase() {
        b'A' => Some(0u8),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    };
    if letters.iter().all(|&letter| two_bit(letter).is_some()) {
        let mut packed = vec![0u8; letters.len().div_ceil(4)];
        for (index, &letter) in letters.iter().enumerate() {
            let code = two_bit(letter).unwrap_or(0);
            packed[index / 4] |= code << (6 - 2 * (index % 4));
        }
        (true, packed)
    } else {
        (false, pack_ncbi4na_by_letter(letters))
    }
}

/// The `ncbi4na` data of the nucleotide letters `letters`: two a byte from the high bits, the low
/// bits after the last letter of an odd count 0.
pub fn pack_ncbi4na(letters: &[u8]) -> Vec<u8> {
    if x_archpack() {
        pack_ncbi4na_by_table(letters)
    } else {
        pack_ncbi4na_by_letter(letters)
    }
}

/// `pack_ncbi4na` through `NCBI4NA_CODES`, two codes a byte.
fn pack_ncbi4na_by_table(letters: &[u8]) -> Vec<u8> {
    crate::utils::xstats::add(&X_ARCHPACK_NCBI4NA, letters.len() as u64);
    let code = |letter: u8| NCBI4NA_CODES[usize::from(letter)];
    let (pairs, rest) = letters.as_chunks::<2>();
    let mut packed = Vec::with_capacity(letters.len().div_ceil(2));
    packed.extend(pairs.iter().map(|pair| code(pair[0]) << 4 | code(pair[1])));
    if let [last] = rest {
        packed.push(code(*last) << 4);
    }
    packed
}

/// `pack_ncbi4na` one letter at a time (`LOSAT_X_ARCHPACK=0`).
fn pack_ncbi4na_by_letter(letters: &[u8]) -> Vec<u8> {
    let mut packed = vec![0u8; letters.len().div_ceil(2)];
    for (index, &letter) in letters.iter().enumerate() {
        let code = ncbi4na_code(letter.to_ascii_uppercase());
        packed[index / 2] |= code << (4 - 4 * (index % 2));
    }
    packed
}

/// Writes the query as the element it is in the `seq-loc-list` (the caller has called
/// `element()`).
pub fn write_seq_loc<E: Encoder>(enc: &mut E, loc: &QuerySeqLoc<'_>) {
    enc.variant("Seq-loc", "int", 3);
    enc.begin_sequence("Seq-interval");
    enc.member("from", 0);
    enc.int(loc.from);
    enc.end_member();
    enc.member("to", 1);
    // `TSeqPos`: for an empty record, one less than `seqlen` is written unsigned (x_FastaToSeqLoc).
    if loc.to < 0 {
        enc.big_int(i64::from(u32::MAX));
    } else {
        enc.int(loc.to);
    }
    enc.end_member();
    enc.member("strand", 2);
    match loc.strand {
        SeqLocStrand::Unknown => enc.enumerated("unknown", 0),
        SeqLocStrand::Plus => enc.enumerated("plus", 1),
        SeqLocStrand::Minus => enc.enumerated("minus", 2),
        SeqLocStrand::Both => enc.enumerated("both", 3),
    }
    enc.end_member();
    enc.member("id", 3);
    SeqId::Db(loc.id).write(enc);
    enc.end_member();
    enc.end_sequence();
    enc.end_variant();
}

/// Writes the Bioseq as the element it is in a `SEQUENCE OF` / `SET OF` (the caller has
/// called `element()`; a Seq-entry wrapper is the caller's too): its Seq-ids, the
/// `CFastaReader` user object and the title, and the letters (`report::serial::bioseq`, with its
/// `hand_on`).
pub fn write_bioseq<E: Encoder>(
    enc: &mut E,
    bioseq: &BioseqInput<'_>,
    hand_on: &mut dyn FnMut(&mut E),
) {
    use crate::blastinput::fasta_reader::believed::range_hist;
    let ids: Vec<SeqId<'_>> = match bioseq.ids {
        Some(ids) => ids.iter().map(SeqId::Db).collect(),
        None => vec![SeqId::Local(bioseq.id)],
    };
    // The record's first id is the one the reader generated for the range (the alignment's first
    // row, fasta.cpp:639-640).
    let range = bioseq
        .hist
        .then(|| range_hist(&bioseq.defline, bioseq.protein))
        .flatten();
    let hist = range
        .as_ref()
        .zip(ids.first())
        .map(|(range, &new_id)| SeqHistAlignment {
            new_id,
            old_id: SeqId::Db(&range.old_id),
            start: range.start,
            end: range.end,
        });
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:601
    // The default mode `fNewLine_Quote` of `NStr::PrintableString` writes a line feed as `\n`
    // (ncbistr.hpp:2730).
    let defline = crate::ncbi_str::printable_string(&bioseq.defline);
    // An array, not a `Vec`: this runs for every query and every subject of each archive.
    let descr = [
        Seqdesc::User(UserObject {
            type_str: b"CFastaReader",
            label: b"DefLine",
            num: None,
            data: UserData::Str(&defline),
        }),
        Seqdesc::Title(bioseq.title),
    ];
    let descr = &descr[..if bioseq.title.is_empty() { 1 } else { 2 }];
    let upper: Vec<u8>;
    let packed: Vec<u8>;
    let data = match bioseq.letters {
        _ if bioseq.letters.len() == 0 => None,
        BioseqLetters::Coded(letters) => {
            upper = letters.to_ascii();
            Some(SeqData::Ncbieaa(&upper))
        }
        BioseqLetters::Ascii(letters) if bioseq.protein => {
            upper = letters.to_ascii_uppercase();
            Some(SeqData::Ncbieaa(&upper))
        }
        BioseqLetters::Ascii(letters) => {
            let two_bit;
            (two_bit, packed) = pack_nucleotides(letters);
            Some(if two_bit {
                SeqData::Ncbi2na(&packed)
            } else {
                SeqData::Ncbi4na(&packed)
            })
        }
    };
    let inst = SeqInst {
        protein: bioseq.protein,
        length: bioseq.letters.len() as u32,
        repr: match data {
            Some(data) => SeqRepr::Raw(Some(data)),
            None => SeqRepr::Virtual,
        },
        hist,
    };
    crate::report::serial::bioseq::write_bioseq(enc, &ids, descr, &inst, hand_on);
}

#[cfg(test)]
#[path = "bioseq_tests.rs"]
mod tests;
