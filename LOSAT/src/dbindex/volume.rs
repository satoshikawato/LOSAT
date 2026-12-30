//! One MegaBLAST index volume (`<name>.NN.idx`) as BLASTN's indexed search reads it
//! (`CDbIndex::Load`, `CDbIndex_Impl`): the file mapped read-only, its header, and the places of
//! its sections, which [`super::search`] reads: the Nmer hash table and the offset lists
//! (`COffsetData`), then the subject map (`CSubjectMap`: the sequence lengths, the local ids, the
//! first chunk of each sequence, the start of each chunk in the packed sequences) and the packed
//! sequences themselves (two bits a base, four bases a byte from the high bits down).
//!
//! The layout is the writer's ([`super::factory`], [`super::format`]). NCBI reads the sections
//! by their sizes without checking them against the file; LOSAT checks that every section lies
//! in the file and that the subject map's words point inside their sections, and refuses a
//! volume that does not (NCBI's search of it reads past its sections).

use std::path::Path;

use super::format::{BadHeader, Header, HEADER_SIZE};
use super::{min_offset, Word, MAX_STRIDE, STRIDE, VERSION};
use crate::ncbi_app::files::{text_mode_reader, LineEnds};
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::utils::mapped_file::MappedFile;

/// The word size hint of a legacy index (`CDbIndex::WS_HINT`, used in place of the header's).
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:352-367
const LEGACY_WS_HINT: u64 = 28;

/// The largest word size hint that LOSAT searches with (`IndexVolume::read`).
const MAX_WS_HINT: u64 = 1 << 20;

/// The page size of the mapping of NCBI's reference platform (Linux x86-64).
const PAGE_SIZE: usize = 4096;

/// A section: its first word (or byte, for the packed sequences) and its length.
#[derive(Clone, Copy, Debug)]
struct Section {
    at: usize,
    len: usize,
}

/// A mapped index volume and the places of its sections.
pub(crate) struct IndexVolume {
    map: MappedFile,
    /// `hkey_width`: the Nmer length.
    pub(crate) hkey_width: u64,
    /// The stride and the word size hint (5 and 28 for a legacy volume, the header's for the
    /// other format).
    pub(crate) stride: u64,
    pub(crate) ws_hint: u64,
    /// The first and one past the last sequence of the volume (`StartSeq`, `StopSeq`).
    pub(crate) start: Word,
    pub(crate) stop: Word,
    /// `offset_bits_` of the subject map.
    pub(crate) offset_bits: u32,
    hash: Section,
    data: Section,
    lid_map: Section,
    subjects: Section,
    chunks: Section,
    seq_store: Section,
}

/// The words of a section of `map` (checked when the volume was opened).
fn words(map: &MappedFile, section: Section) -> &[Word] {
    map.u32s(section.at * 4, section.len)
        .expect("the section was checked when the volume was opened")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:407-424
// NCBI reference (598d8ae6): c++/include/algo/blast/dbindex/dbindex_sp.hpp:55-60
/// `GetIndexVersion` of the stream that `CDbIndex::Load` opens of an index volume whose bytes
/// start with `start`: one byte, read in the text mode of `text_mode` (`files::text_mode_reader`;
/// `LineEnds::HOST` in a run), as NCBI's `CNcbiIfstream` is opened without `ios::binary`. On
/// Windows a first 0x0D 0x0A reads as 0x0A, and a first byte 0x1A gives nothing (`None`):
/// `ReadWord` does not check its read, so NCBI's version is then a byte that was never set, and
/// LOSAT refuses the volume (PD-LOSAT-NCBI-DEFECTS #2047). Elsewhere the file's first byte.
pub(crate) fn index_version(start: &[u8], text_mode: LineEnds) -> Option<u8> {
    let mut version = [0u8];
    std::io::Read::read_exact(
        &mut text_mode_reader(&start[..start.len().min(2)], text_mode),
        &mut version,
    )
    .ok()?;
    Some(version[0])
}

/// The place of `CDbIndex::Load`'s throws (`CDbIndex_Exception`) of the code `kind` at `line`.
const fn load_throw(line: u32, kind: &'static str) -> ThrowSite {
    ThrowSite {
        file: "src/algo/blast/dbindex/dbindex.cpp",
        line,
        kind,
        function: Some("ncbi::blastdbindex::CDbIndex::Load"),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:416-421
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:369-379
/// `CDbIndex::Load`'s throw for a stream that does not open (`eIO`).
const CAN_NOT_OPEN: ThrowSite = load_throw(420, "CDbIndex_Exception::I/O error");
// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:426-433
/// `CDbIndex::Load`'s throw for a version other than 5 and 6 (`eBadVersion`, whose code NCBI
/// names `wrong versin`).
const WRONG_VERSION: ThrowSite = load_throw(431, "CDbIndex_Exception::wrong versin");

// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:271-298
/// The place of `CheckIndexEndianness`'s throw `bad` (`eBadData`), which `LoadIndex` reaches
/// through `ReadIndexHeader` of the mapped volume.
const fn header_throw(bad: BadHeader) -> ThrowSite {
    ThrowSite {
        file: "src/algo/blast/dbindex/dbindex.cpp",
        line: bad.line(),
        kind: "CDbIndex_Exception::corrupt index data",
        function: Some("ncbi::blastdbindex::{anonymous}::CheckIndexEndianness"),
    }
}

/// Why [`IndexVolume::open`] gives no volume: the reason that LOSAT's refusal of the volume names
/// (`why`), and NCBI's exception where `CDbIndex::Load` throws one (`thrown`: a file that does
/// not open, `can not open index`; a version other than 5 and 6, `wrong index version`; a
/// header whose Nmer length word is over 15, `CheckIndexEndianness`'s two texts, [`BadHeader`]);
/// without one, NCBI's reading of the volume is undefined (a version byte that its stream does
/// not read, a header or a section past the end of the file) or LOSAT does not map it.
#[derive(Debug)]
pub(crate) struct Unread {
    pub(crate) why: String,
    pub(crate) thrown: Option<Box<NcbiException>>,
}

impl From<String> for Unread {
    fn from(why: String) -> Self {
        Unread { why, thrown: None }
    }
}

impl std::fmt::Display for Unread {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.why)
    }
}

impl IndexVolume {
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:413-433
    // NCBI reference (598d8ae6): c++/include/algo/blast/dbindex/dbindex_sp.hpp:565-570
    /// `CDbIndex::Load` of `fname`, here the index volume `path`, in NCBI's order: the file opened
    /// as a stream (one that does not open is NCBI's `can not open index`, whatever its size),
    /// its version read from the stream (5 legacy, 6 the other format, `index_version`; another
    /// is NCBI's `wrong index version`, a byte that the stream does not read leaves NCBI's
    /// version unset), then the file mapped, its header's Nmer length word checked (NCBI's
    /// `CheckIndexEndianness` throws for one over 15, whatever the size: [`BadHeader`]) and the
    /// volume read (`read`). `Err` says why LOSAT does not read it, with NCBI's exception where
    /// NCBI's load throws one ([`Unread`]).
    /// NCBI's stream opens a directory or waits for a FIFO's writer, as `File::open` does; the
    /// search reaches only regular files here, as NCBI's does: each index volume is found by
    /// `SeqDB_ResolveDbPath`, whose test is that of a regular file (`Database::resolve_db_path`).
    pub(crate) fn open(path: &Path) -> Result<IndexVolume, Unread> {
        let thrown = |site: ThrowSite, message: &str, why: String| Unread {
            why,
            thrown: Some(Box::new(NcbiException::new(site, message))),
        };
        let file = std::fs::File::open(path)
            .map_err(|error| thrown(CAN_NOT_OPEN, "can not open index", error.to_string()))?;
        // `GetIndexVersion`: the first byte (two read, for the text mode); a read that fails reads
        // nothing, as NCBI's stream then gives no byte.
        let mut start = Vec::with_capacity(2);
        if std::io::Read::read_to_end(&mut std::io::Read::take(&file, 2), &mut start).is_err() {
            start.clear();
        }
        drop(file);
        let legacy = match index_version(&start, LineEnds::HOST) {
            Some(VERSION) => true,
            Some(version) if version == VERSION + 1 => false,
            Some(_) => {
                let why = "wrong index version";
                return Err(thrown(WRONG_VERSION, why, why.to_string()));
            }
            None => {
                return Err("an index version that NCBI does not read"
                    .to_string()
                    .into())
            }
        };
        let map = MappedFile::open(path).map_err(|error| error.to_string())?;
        // `LoadIndex`'s `ReadIndexHeader` of the map: `CheckIndexEndianness` reads the Nmer
        // length word before any size (a file shorter than the header reads zeros past its end).
        let header = Header::read(map.bytes())
            .map_err(|bad| thrown(header_throw(bad), bad.message(), bad.message().to_string()))?;
        Ok(Self::read(map, legacy, header)?)
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/dbindex/dbindex_sp.hpp:467-501
    // NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:449-565
    /// `LoadIndex` of the mapped index volume `map` (`legacy`: of version 5) whose header
    /// `header` passed `CheckIndexEndianness`: its header, then the sections in the writer's
    /// order. `Err`: LOSAT's refusal of a header or a section that does not lie in the file
    /// (which NCBI reads past) or that the search could not read.
    fn read(map: MappedFile, legacy: bool, header: Header) -> Result<IndexVolume, String> {
        let bytes = map.bytes();
        if bytes.len() < HEADER_SIZE {
            return Err("shorter than its header".to_string());
        }
        let (stride, ws_hint) = if legacy {
            (STRIDE, LEGACY_WS_HINT)
        } else {
            (
                u64::from(header.stride_word),
                u64::from(header.ws_hint_word),
            )
        };
        // NCBI's makembindex writes no Nmer length of 0 (its `-nmer` is 8 to 15), whose search
        // takes `hkey_width - 1` below 0; its `-stride` takes any positive `int`, but the search's
        // `GetMinOffset` of a stride from 2^15 on shifts an `int` by 32 bits or more, which C++
        // leaves undefined (LOSAT's makembindex refuses such a stride).
        if header.hkey_width == 0 {
            return Err("an Nmer length of 0".to_string());
        }
        if stride == 0 || stride >= MAX_STRIDE {
            return Err(format!("a stride of {stride}"));
        }
        // The search tries each Nmer's list with the pass of `(ws_hint - hkey_width + 1) / stride`,
        // then with every smaller one (`search::OffsetIter`), as NCBI's: at a damaged hint near 2^31
        // a query of 850 letters does not end in two minutes in NCBI's blastn either.
        if ws_hint > MAX_WS_HINT {
            return Err(format!("a word size hint of {ws_hint}"));
        }
        let total_words = bytes.len() / 4;
        let mut at = HEADER_SIZE / 4;
        let word = |at: usize| -> Result<Word, String> {
            map.u32s(at * 4, 1)
                .map(|w| w[0])
                .ok_or_else(|| "a section past the end of the file".to_string())
        };
        let section = |at: usize, len: usize| -> Result<Section, String> {
            match at.checked_add(len) {
                Some(end) if end <= total_words => Ok(Section { at, len }),
                _ => Err("a section past the end of the file".to_string()),
            }
        };
        // `COffsetData_Base`: the number of words of the offset lists, the hash table
        // (`4^hkey_width + 1` words), then the lists.
        let data_len = word(at)? as usize;
        at += 1;
        let hash = section(at, (1usize << (2 * header.hkey_width)) + 1)?;
        at += hash.len;
        let data = section(at, data_len)?;
        at += data.len;
        // `CSubjectMap` of `map` and `header`: the bytes of the lengths and the offset bits, the
        // lengths, the bytes of the local id map and the map (four words a local id), then `Load`.
        let lengths_len = word(at)? as usize / 4;
        let offset_bits = word(at + 1)?;
        at += 2;
        let lengths = section(at, lengths_len)?;
        at += lengths.len;
        let lid_map_len = word(at)? as usize / 4;
        at += 1;
        let lid_map = section(at, lid_map_len)?;
        at += lid_map.len;
        // `Load`: the bytes of the first chunks and the chunk starts; the first chunk of each
        // sequence (`stop - start + 1` words); the chunk starts and one more word (the first
        // copy of the packed sequences' size); then the size again and the packed sequences.
        let subjects_and_chunks = word(at)?;
        at += 1;
        let n_subjects = (header.stop.wrapping_sub(header.start) as usize) + 1;
        let chunk_bytes = u64::from(subjects_and_chunks)
            .checked_sub(4 * n_subjects as u64)
            .ok_or("a subject map shorter than its sequences")?;
        let subjects = section(at, n_subjects)?;
        at += subjects.len;
        let chunks = section(at, 1 + (chunk_bytes / 4) as usize)?;
        at += chunks.len;
        let seq_store_len = word(at)? as usize;
        at += 1;
        let seq_store = Section {
            at: at * 4,
            len: seq_store_len,
        };
        if seq_store
            .at
            .checked_add(seq_store.len)
            .is_none_or(|end| end > bytes.len())
        {
            return Err("packed sequences past the end of the file".to_string());
        }
        // `offset_mask_` is one less than 1 shifted left by `offset_bits_`, in an `int`.
        if !(1..=30).contains(&offset_bits) {
            return Err("offset bits out of range".to_string());
        }
        let volume = IndexVolume {
            map,
            hkey_width: u64::from(header.hkey_width),
            stride,
            ws_hint,
            start: header.start,
            stop: header.stop,
            offset_bits,
            hash,
            data,
            lid_map,
            subjects,
            chunks,
            seq_store,
        };
        volume.check_subject_map()?;
        Ok(volume)
    }

    /// The subject map's words point inside their sections: each local id's chunks (a
    /// non-empty range of the chunk starts, the first at the local id's first byte, which lies
    /// in the packed sequences), and each sequence's first chunk (0 for a sequence without
    /// chunks). (A local id's last word is its first byte plus its number of bases, which the
    /// search's right extension takes as a byte bound, as NCBI's does.)
    fn check_subject_map(&self) -> Result<(), String> {
        let chunks = self.chunks();
        let seq_store_len = self.seq_store().len() as u64;
        for lid in self.lid_map().chunks_exact(4) {
            let [start, end, seq_start] = [lid[0], lid[1], lid[2]];
            if start >= end
                || end as usize > chunks.len()
                || chunks[start as usize] != seq_start
                || u64::from(seq_start) > seq_store_len
            {
                return Err("a local id outside its sections".to_string());
            }
        }
        if self
            .subjects()
            .iter()
            .any(|&first| first as usize > chunks.len())
        {
            return Err("a sequence's first chunk outside the chunks".to_string());
        }
        Ok(())
    }

    /// The Nmer hash table: for each Nmer the 1-based start of its list in [`Self::offsets`]
    /// (0 for none), and one more word.
    pub(crate) fn hash_table(&self) -> &[Word] {
        words(&self.map, self.hash)
    }

    /// The offset lists (`data_start_`, whose first word is the writer's leading 0).
    pub(crate) fn offsets(&self) -> &[Word] {
        words(&self.map, self.data)
    }

    /// The local id map: four words a local id (its first chunk, one past its last chunk, its
    /// first byte and one past its last byte in the packed sequences).
    pub(crate) fn lid_map(&self) -> &[Word] {
        words(&self.map, self.lid_map)
    }

    /// The 1-based first chunk of each sequence of the volume (and one more word).
    pub(crate) fn subjects(&self) -> &[Word] {
        words(&self.map, self.subjects)
    }

    /// The first byte of each chunk in the packed sequences, and the sentinel word after them
    /// (`NumChunks` counts it).
    pub(crate) fn chunks(&self) -> &[Word] {
        words(&self.map, self.chunks)
    }

    /// The packed sequences.
    pub(crate) fn seq_store(&self) -> &[u8] {
        &self.map.bytes()[self.seq_store.at..self.seq_store.at + self.seq_store.len]
    }

    /// The zero bytes that NCBI's mapping of the file shows after the packed sequences, which
    /// end the file: the rest of the file's last page of 4096 bytes (NCBI's search can read
    /// them where an exact match runs past the volume's last sequence; past them it crashes).
    pub(crate) fn seq_store_padding(&self) -> usize {
        let end = self.seq_store.at + self.seq_store.len;
        if end == self.map.len() {
            (PAGE_SIZE - end % PAGE_SIZE) % PAGE_SIZE
        } else {
            0
        }
    }

    /// `GetMinOffset` of `stride`: the first offset value that is not a boundary code.
    pub(crate) fn min_offset(&self) -> u64 {
        min_offset(self.stride)
    }
}

#[cfg(test)]
#[path = "volume_tests.rs"]
mod tests;
