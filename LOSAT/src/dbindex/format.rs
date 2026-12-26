//! The layout of NCBI's MegaBLAST index files, the one owner for the writer (`losat
//! makembindex`: [`super::factory`], `crate::makembindex::work`) and the reader (BLASTN's index
//! loader, `algorithm::blastn::blast_engine::mb_index`): the names of the index volumes, the
//! super header of a database volume's index (`<volume>.shd`) and the header at the start of
//! each index volume (`<name>.NN.idx`).
//!
//! The files are NCBI's: little-endian 32-bit words (NCBI writes and reads the host's bytes;
//! LOSAT's targets are little-endian).

use std::io::Write;
use std::path::Path;

use super::{SeqNum, Word, OFFSET_COMBINED, UNCOMPRESSED, VERSION, WIDTH_32};
use crate::ncbi_app::files::{text_mode_reader, LineEnds};
use crate::report::ostream::StreamEnd;

/// `<base>.<NN>.idx`: the name of index volume `volume` (two digits at least).
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:105-112
pub(crate) fn volume_name(base: &[u8], volume: u32) -> Vec<u8> {
    [base, format!(".{volume:02}.idx").as_bytes()].concat()
}

/// The `.shd` super header of the index of one database volume (`CIndexSuperHeader<1>`): the
/// volume's number of sequences and the number of its index volumes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SuperHeader {
    pub(crate) num_seq: u32,
    pub(crate) num_vol: u32,
}

/// A super header as `GetIndexSuperHeader` reads it ([`SuperHeader::load`]): the number of
/// sequences, and the number of index volumes, `None` where the stream ends inside that word.
/// NCBI does not check that read for its end, so the word is left partly unset (its bytes past
/// the end are never read): only where its stream is in Windows' text mode, whose read of a file
/// of 16 bytes can give fewer (`load`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct LoadedSuperHeader {
    pub(crate) num_seq: u32,
    pub(crate) num_vol: Option<u32>,
}

impl From<SuperHeader> for LoadedSuperHeader {
    fn from(header: SuperHeader) -> Self {
        LoadedSuperHeader {
            num_seq: header.num_seq,
            num_vol: Some(header.num_vol),
        }
    }
}

/// The size of a version 1 super header (`EXPECTED_SIZE`): four words.
// NCBI reference (598d8ae6): c++/include/algo/blast/dbindex/dbindex.hpp:197-199
const SUPER_HEADER_SIZE: u64 = 16;

impl SuperHeader {
    /// `Save` of the `CIndexSuperHeader` of index format version 1 (`INDEX_FORMAT_VERSION_1`) to
    /// `fname`: the endianness (0, little), the format version (1), the number of sequences and the
    /// number of volumes, each a 32-bit word. NCBI reports no failure other than at a closed pipe
    /// (`CheckStream` tests `bad()` only, and a stream that did not open is only `fail()`), where
    /// SIGPIPE ends NCBI's process (`ncbi_app::files::Ostream`); how the write ended: `Closed`
    /// there, `Failed` where the file did not open or a write failed otherwise, which ends LOSAT's
    /// run with "BLAST failed to write output", exit status 6 (line RG's RGCUT-1, Owner 2026-12-04
    /// Q-RGCUT=A). NCBI's stream is opened without `ios::binary`, so the words go through the text
    /// mode of the platform (`line_ends`, `save_to`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:196-203
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:241-252
    pub(crate) fn save(&self, fname: &[u8], line_ends: LineEnds) -> StreamEnd {
        let Ok(mut file) = std::fs::File::create(crate::utils::os_bytes::path_of_bytes(fname))
        else {
            return StreamEnd::Failed;
        };
        self.save_to(&mut file, line_ends)
    }

    /// Writes the version-1 super header to `writer` through `Ostream`, as NCBI's stream in the
    /// text mode of `line_ends` writes it (`LineEnds::text_file_bytes`): on Windows each byte 0x0A
    /// of the words as 0x0D 0x0A, so a super header with such a byte has more than 16 bytes there,
    /// which NCBI's reader does not load (`load`); elsewhere the 16 bytes. How the write ended
    /// (`save`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:82-87
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:196-203
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:241-252
    pub(crate) fn save_to(&self, writer: &mut dyn Write, line_ends: LineEnds) -> StreamEnd {
        let mut stream = crate::ncbi_app::files::Ostream::new(writer);
        let mut out = std::io::BufWriter::new(&mut stream);
        for word in [0u32, 1, self.num_seq, self.num_vol] {
            if out
                .write_all(&line_ends.text_file_bytes(&word.to_le_bytes()))
                .is_err()
            {
                break;
            }
        }
        let _ = out.flush();
        drop(out);
        if stream.closed() {
            StreamEnd::Closed
        } else if stream.bad() {
            StreamEnd::Failed
        } else {
            StreamEnd::Written
        }
    }

    /// `GetIndexSuperHeader` of `fname`: the super header in the file `fname`, or `None` where NCBI
    /// throws (its loader only posts that at the level `Info`, which is not shown, and takes the
    /// database volume as one without an index). NCBI reads a super header only from a readable
    /// regular file (`CFile::Exists`, `CheckAccess`) of 16 bytes (`CFile::GetLength`, the file's
    /// own size) whose first word is 0 (little-endian, the host's) and whose second is the
    /// version 1. Its `std::ifstream` is opened without `ios::binary`: the words are read in the
    /// text mode of `text_mode` (`LineEnds::HOST` in a run, `text_start`), which on Windows reads each 0x0D
    /// 0x0A of the file as 0x0A and stops at a byte 0x1A. Where that gives fewer than 16 bytes, the
    /// stream ends inside a word: `CheckStream` throws at the next check (a shorter file ends at
    /// one of these checks whatever the words that its reads leave unset), except inside the last
    /// word, which no check follows (`LoadedSuperHeader::num_vol` `None`, which LOSAT refuses,
    /// PD-LOSAT-NCBI-DEFECTS #2047). Elsewhere the text is the file's 16 bytes.
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:74-79
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:89-94
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:128-181
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:208-228
    pub(crate) fn load(fname: &Path, text_mode: LineEnds) -> Option<LoadedSuperHeader> {
        let meta = std::fs::metadata(fname).ok()?;
        if !meta.is_file() || meta.len() != SUPER_HEADER_SIZE {
            return None;
        }
        super_header_of_text(&text_start(fname, SUPER_HEADER_SIZE, text_mode).ok()?)
    }
}

/// What the reads of `GetIndexSuperHeader` make of `text`, the bytes that its stream gives of a
/// file of 16 bytes (`SuperHeader::load`): `None` where a check throws.
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:149-170
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:208-228
fn super_header_of_text(text: &[u8]) -> Option<LoadedSuperHeader> {
    let word = |at: usize| {
        text.get(at..at + 4)
            .map(|word| Word::from_le_bytes([word[0], word[1], word[2], word[3]]))
    };
    if word(0)? != 0 || word(4)? != 1 {
        return None;
    }
    Some(LoadedSuperHeader {
        num_seq: word(8)?,
        num_vol: word(12),
    })
}

/// The first `length` bytes that NCBI's `std::ifstream` of `fname`, opened without
/// `ios::binary`, reads: in the text mode of `text_mode` (`files::text_mode_reader`;
/// `LineEnds::HOST` in a run, as `files::open_text_file` reads, and another platform's in the
/// tests). `Err` where the file does not open or a read fails.
fn text_start(fname: &Path, length: u64, text_mode: LineEnds) -> std::io::Result<Vec<u8>> {
    let mut text = Vec::with_capacity(usize::try_from(length).unwrap_or(0));
    let file = text_mode_reader(std::fs::File::open(fname)?, text_mode);
    std::io::Read::read_to_end(&mut std::io::Read::take(file, length), &mut text)?;
    Ok(text)
}

/// The little-endian words of `bytes` (a multiple of four bytes).
fn words(bytes: &[u8]) -> Vec<Word> {
    bytes
        .chunks_exact(4)
        .map(|word| Word::from_le_bytes([word[0], word[1], word[2], word[3]]))
        .collect()
}

/// The size of an index volume's header (`HEADER_SIZE`): the version and the width (8 bytes
/// each), then seven words.
// NCBI reference (598d8ae6): c++/include/algo/blast/dbindex/dbindex_sp.hpp:343
pub(crate) const HEADER_SIZE: usize = 16 + 7 * 4;

/// `CheckIndexEndianness`'s throw (`CDbIndex_Exception::eBadData`) for a header whose Nmer
/// length word is over 15: where the word with its bytes reversed is 15 or less, NCBI's
/// `possible index endianness mismatch` (line 287), otherwise `index header validation failed`
/// (line 294).
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:271-298
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BadHeader {
    Endianness,
    Validation,
}

impl BadHeader {
    /// The line of NCBI's throw in `dbindex.cpp`.
    pub(crate) const fn line(self) -> u32 {
        match self {
            BadHeader::Endianness => 287,
            BadHeader::Validation => 294,
        }
    }

    /// NCBI's message.
    pub(crate) const fn message(self) -> &'static str {
        match self {
            BadHeader::Endianness => {
                "possible index endianness mismatch: check if the index was created for the \
                 architecture with different endianness"
            }
            BadHeader::Validation => "index header validation failed",
        }
    }
}

/// The header of an index volume: the version byte (5 legacy, 6 new), the Nmer length, the
/// two words after it (the stride and the word size hint of the new format; `OFFSET_COMBINED`
/// and `UNCOMPRESSED` in a legacy one), and the first and last sequences and chunks of the
/// volume.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Header {
    pub(crate) version: u8,
    pub(crate) hkey_width: Word,
    pub(crate) stride_word: Word,
    pub(crate) ws_hint_word: Word,
    pub(crate) start: SeqNum,
    pub(crate) start_chunk: SeqNum,
    pub(crate) stop: SeqNum,
    pub(crate) stop_chunk: SeqNum,
}

impl Header {
    /// The header that `CDbIndex_Factory::SaveHeader` writes for an index of `hkey_width`-mers,
    /// legacy (`OFFSET_COMBINED` and `UNCOMPRESSED`) or not (`stride` and `ws_hint`), of the
    /// sequences and chunks `[start, start_chunk, stop, stop_chunk]`.
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex_factory.cpp:1604-1634
    pub(crate) fn of(
        legacy: bool,
        hkey_width: Word,
        stride: Word,
        ws_hint: Word,
        [start, start_chunk, stop, stop_chunk]: [SeqNum; 4],
    ) -> Header {
        let (version, stride_word, ws_hint_word) = if legacy {
            (VERSION, OFFSET_COMBINED, UNCOMPRESSED)
        } else {
            (VERSION + 1, stride, ws_hint)
        };
        Header {
            version,
            hkey_width,
            stride_word,
            ws_hint_word,
            start,
            start_chunk,
            stop,
            stop_chunk,
        }
    }

    /// `SaveHeader`'s bytes: the version and seven zero bytes, the width (`WIDTH_32`, 8 bytes),
    /// then the seven words.
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex_factory.cpp:1604-1634
    pub(crate) fn write(&self, os: &mut impl Write) -> std::io::Result<()> {
        os.write_all(&[self.version, 0, 0, 0, 0, 0, 0, 0])?;
        os.write_all(&WIDTH_32.to_le_bytes())?;
        for word in [
            self.hkey_width,
            self.stride_word,
            self.ws_hint_word,
            self.start,
            self.start_chunk,
            self.stop,
            self.stop_chunk,
        ] {
            os.write_all(&word.to_le_bytes())?;
        }
        Ok(())
    }

    /// `ReadIndexHeader<false>` of the mapped bytes `map` (the version byte is not read):
    /// the words after the version and the width, or the throw of `CheckIndexEndianness`, which
    /// reads the Nmer length word before any other (one over 15, [`BadHeader`]). A mapping
    /// shorter than the header reads zeros past the end of the file (the rest of the mapped
    /// page), which `map` gets here, so only that word decides the throw, whatever the size.
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:271-298
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:303-349
    pub(crate) fn read(map: &[u8]) -> Result<Header, BadHeader> {
        let mut bytes = [0u8; HEADER_SIZE];
        let length = map.len().min(HEADER_SIZE);
        bytes[..length].copy_from_slice(&map[..length]);
        let words = words(&bytes[16..]);
        const MAX_KEY_SIZE: Word = 15;
        if words[0] > MAX_KEY_SIZE {
            return Err(if words[0].swap_bytes() <= MAX_KEY_SIZE {
                BadHeader::Endianness
            } else {
                BadHeader::Validation
            });
        }
        Ok(Header {
            version: bytes[0],
            hkey_width: words[0],
            stride_word: words[1],
            ws_hint_word: words[2],
            start: words[3],
            start_chunk: words[4],
            stop: words[5],
            stop_chunk: words[6],
        })
    }

    /// `s_GetMinimumSupportedWordSizeByIndex`: `hkey_width + stride - 1` with the header read
    /// as a new-format one whatever its version, so that a legacy volume gives its Nmer length
    /// (its `OFFSET_COMBINED`, 1, stands where the stride would). NCBI sums `unsigned long`s and
    /// keeps the `int`: the low 32 bits.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:909-916
    pub(crate) fn min_word_size(&self) -> i32 {
        (u64::from(self.hkey_width) + u64::from(self.stride_word)).wrapping_sub(1) as i32
    }
}

/// What `GetIdxVolNumOIDs` of `fname` gives for an index volume.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum VolumeOids {
    /// The number of sequences of the volume, `stop - start` of its header (32-bit, wrapping).
    Count(u32),
    /// The stream ended before the header's words: NCBI's `CheckStream` throws with this place
    /// (`at start oid`, `at end oid`).
    ReadFailure(&'static str),
    /// A read that NCBI does not check leaves the count undefined: a volume that does not open,
    /// or whose text ends inside the header's stop word (on Windows also a volume of any size
    /// whose text mode stops there at a byte 0x1A). LOSAT refuses it (PD-LOSAT-NCBI-DEFECTS 1.65,
    /// and #2047 for Windows' text mode).
    Undefined,
}

/// `GetIdxVolNumOIDs` of `fname`: the number of sequences of the index volume `fname` from its
/// header, read from a stream that `CheckStream` checks for its end after the first seven words
/// and after the start word and the next. NCBI's `std::ifstream` is opened without `ios::binary`:
/// the header is read in the text mode of `text_mode` (`text_start`), which on
/// Windows reads each 0x0D 0x0A of the file as 0x0A and stops at a byte 0x1A (the volume itself
/// was written in binary mode, and the search maps it as it is); elsewhere the file's bytes.
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:255-267
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:89-94
pub(crate) fn volume_oids(fname: &Path, text_mode: LineEnds) -> VolumeOids {
    match text_start(fname, 40, text_mode) {
        Ok(text) => volume_oids_of_text(&text),
        Err(_) => VolumeOids::Undefined,
    }
}

/// What the reads of `GetIdxVolNumOIDs` make of `text`, the first bytes (40 at most) that its
/// stream gives of an index volume (`volume_oids`).
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:258-266
fn volume_oids_of_text(text: &[u8]) -> VolumeOids {
    match text.len() {
        0..=27 => VolumeOids::ReadFailure("at start oid"),
        28..=35 => VolumeOids::ReadFailure("at end oid"),
        36..=39 => VolumeOids::Undefined,
        _ => {
            let words = words(&text[..40]);
            VolumeOids::Count(words[9].wrapping_sub(words[7]))
        }
    }
}

#[cfg(test)]
#[path = "format_tests.rs"]
mod tests;
