//! The three files of a volume as CWriteDB writes them
//! (`c++/src/objtools/blast/seqdb_writer/writedb_files.cpp` and
//! `c++/include/objtools/blast/seqdb_writer/writedb_files.hpp`): the index
//! file, the header file and the sequence file, each with NCBI's rule for
//! "does another sequence fit".

use crate::utils::os_bytes::path_of_bytes;

use super::ofstream::OfStream;
use super::WriteDbError;

/// `CWriteDB_File`: one output file of a volume.
#[derive(Debug)]
pub(crate) struct WriteDbFile {
    /// `m_RealFile`: the `ofstream` of the file, without a file until `Create`.
    stream: OfStream,
    base_name: Vec<u8>,
    extension: String,
    index: u32,
    use_index: bool,
    fname: Vec<u8>,
    /// `m_Offset`: the stream position, an `unsigned int` in NCBI.
    offset: u32,
    max_file_size: u64,
    /// `m_Created`: the file exists on disk (a file made with `always_create` false is
    /// created by its first flush).
    created: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:235-257
/// `CWriteDB_File::MakeShortName`: `base.NN` (two digits, more from volume
/// 100 on).
pub(crate) fn make_short_name(base: &[u8], index: u32) -> Vec<u8> {
    let mut name = base.to_vec();
    name.extend_from_slice(format!(".{}{}", index / 10, index % 10).as_bytes());
    name
}

impl WriteDbFile {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:178-202
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:174-178
    // NCBI does not test the stream: a file that cannot be opened (a directory of its name
    // that the removal of the old database could not delete) is written to nowhere and the
    // build goes on, as makeblastdb's (`super::ofstream`).
    fn create(base_name: &[u8], extension: &str, index: u32, max_file_size: u64) -> Self {
        let mut file = Self::lazy(base_name, extension, index, max_file_size);
        file.create_now();
        file
    }

    /// The constructor with `always_create` false: the file is named but created only by
    /// `create_now` (`CWriteDB_File::Create`).
    pub(crate) fn lazy(base_name: &[u8], extension: &str, index: u32, max_file_size: u64) -> Self {
        Self::named(base_name, extension, Some(index), max_file_size)
    }

    /// `lazy` with the index -1 (`m_UseIndex` false): the file `<base>.<ext>`, without a
    /// volume number (the offset and index files of a GI mask, `super::gi_mask`).
    pub(crate) fn lazy_unindexed(base_name: &[u8], extension: &str, max_file_size: u64) -> Self {
        Self::named(base_name, extension, None, max_file_size)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:158-195
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:247-257
    // A negative index turns the volume number off; a limit of 0 takes the default one.
    fn named(base_name: &[u8], extension: &str, index: Option<u32>, max_file_size: u64) -> Self {
        Self {
            stream: OfStream::new(),
            base_name: base_name.to_vec(),
            extension: extension.to_string(),
            index: index.unwrap_or(0),
            use_index: index.is_some(),
            fname: {
                let mut fname = match index {
                    Some(index) => make_short_name(base_name, index),
                    None => base_name.to_vec(),
                };
                fname.push(b'.');
                fname.extend_from_slice(extension.as_bytes());
                fname
            },
            offset: 0,
            max_file_size: if max_file_size == 0 {
                1000 * 1000 * 1000 - 1
            } else {
                max_file_size
            },
            created: false,
        }
    }

    /// `CWriteDB_File::Create`: `m_RealFile` is opened for binary output on `m_Fname`
    /// under the current name.
    pub(crate) fn create_now(&mut self) {
        self.created = true;
        self.stream.open(&path_of_bytes(&self.fname));
    }

    /// `m_Created`.
    pub(crate) fn created(&self) -> bool {
        self.created
    }

    /// `m_MaxFileSize`.
    pub(crate) fn max_file_size(&self) -> u64 {
        self.max_file_size
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:218-221
    // `m_Offset` is an `unsigned int`: past 4 GiB it wraps and the offsets of
    // the index no longer name the data. makeblastdb limits `-max_file_sz`
    // below 4 GiB, but a volume takes its first sequence whatever its size;
    // LOSAT stops instead of writing offsets that wrapped. The write itself is not
    // tested: `m_Offset` grows also when the stream failed.
    pub(crate) fn write(&mut self, data: &[u8]) -> Result<u32, WriteDbError> {
        let end = u64::from(self.offset) + data.len() as u64;
        if end > u64::from(u32::MAX) {
            return Err(WriteDbError::Creation(format!(
                "{} would pass 4 GiB, which the 32-bit offsets of a BLAST database volume \
                 cannot address",
                String::from_utf8_lossy(&self.fname)
            )));
        }
        self.stream.write(data);
        self.offset = end as u32;
        Ok(self.offset)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:204-222
    /// `Write` for a file whose stream position nothing reads (the files of a GI mask, which
    /// keep their own lengths, `super::gi_mask`): every byte is written and `m_Offset` wraps
    /// as NCBI's `unsigned int` does.
    pub(crate) fn write_unaddressed(&mut self, data: &[u8]) {
        self.stream.write(data);
        self.offset = self.offset.wrapping_add(data.len() as u32);
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:103-108
    /// `WriteInt4`: a big-endian `Int4`.
    pub(crate) fn write_int4(&mut self, value: i32) -> Result<u32, WriteDbError> {
        self.write(&value.to_be_bytes())
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:113-118
    /// `WriteInt8`: a big-endian `Int8`.
    pub(crate) fn write_int8(&mut self, value: i64) -> Result<u32, WriteDbError> {
        self.write(&value.to_be_bytes())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:259-265
    /// The end of `Close` (after the file's own `x_Flush`): the stream is closed.
    pub(crate) fn close(&mut self) {
        if self.created {
            self.stream.close();
        }
    }

    pub(crate) fn filename(&self) -> &[u8] {
        &self.fname
    }

    // `Rename` of `fn1` to `m_Fname` with `CDirEntry::fRF_Overwrite`, in `RenameSingle` and
    // `RenameFileIndex`, after which `m_Fname` is the new name whether the rename worked or not:
    // makeblastdb does not look at the result. A volume file whose destination cannot be freed
    // stays under its old name (`CDirEntry::Rename`, `super::dir_entry::rename_overwrite`) and the
    // build goes on; a source that does not exist (an ISAM file without entries, a `.pog` of a
    // volume without sequences) renames nothing, and an existing file of that name that LOSAT never
    // wrote is renamed as NCBI renames it.
    /// A file that is still there under its old name after the rename failed
    /// (`dir_entry::Rename::Failed`) is a failed write of the run's own output, the database's file
    /// not under the name the database gives it: noted in the active run
    /// (`report::run_files::note_failed_file_write`), whose end reports it (exit status 6 where
    /// NCBI's makeblastdb and makeprofiledb end with 0; line RG's RGCUT-1, Owner 2026-12-04
    /// Q-RGCUT=A).
    fn rename_to(&mut self, new_name: Vec<u8>) {
        let renamed = super::dir_entry::rename_overwrite(
            &path_of_bytes(&self.fname),
            &path_of_bytes(&new_name),
        );
        if renamed == super::dir_entry::Rename::Failed {
            crate::report::run_files::note_failed_file_write();
        }
        self.fname = new_name;
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:267-277
    pub(crate) fn rename_single(&mut self) {
        self.use_index = false;
        let mut name = self.base_name.clone();
        name.push(b'.');
        name.extend_from_slice(self.extension.as_bytes());
        self.rename_to(name);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:279-304
    // `num_digits - 2` zeros go in front of the name `MakeShortName` gives,
    // whatever the number of digits of the index: with four digits volume 5
    // becomes `0005` and volume 123 becomes `00123`. For index 0 the
    // conversion of `log10(0) + 1` (minus infinity) to `unsigned int` gives 0
    // on the reference platform (x86-64), so volume 0 is renamed as well.
    pub(crate) fn rename_file_index(&mut self, num_digits: u32) {
        if orig_num_digits(self.index) == num_digits {
            return;
        }
        let zeros = "0".repeat(num_digits.saturating_sub(2) as usize);
        let mut name = self.base_name.clone();
        name.extend_from_slice(
            format!(
                ".{zeros}{}{}.{}",
                self.index / 10,
                self.index % 10,
                self.extension
            )
            .as_bytes(),
        );
        self.rename_to(name);
    }
}

/// One more than the `log10` of `m_Index`, as an `unsigned int`: the number of decimal digits
/// of a positive index, and 0 for index 0 (see `rename_file_index`).
pub(crate) fn orig_num_digits(index: u32) -> u32 {
    if index == 0 {
        0
    } else {
        index.ilog10() + 1
    }
}

/// `EBlastDbVersion`: the format version of the database being written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DbVersion {
    /// `eBDB_Version4`: the volumes only.
    V4,
    /// `eBDB_Version5`: the volumes, whose index files name the LMDB file, and the LMDB
    /// files of the database (`super::lmdb`).
    V5,
}

impl DbVersion {
    /// The version of `-blastdb_version` (makeblastdb allows 4 and 5 only).
    pub fn from_number(version: i32) -> Option<Self> {
        match version {
            4 => Some(DbVersion::V4),
            5 => Some(DbVersion::V5),
            _ => None,
        }
    }

    /// `m_Version` cast to `int`: the number written as the format version of an index file.
    pub fn number(self) -> u32 {
        match self {
            DbVersion::V4 => 4,
            DbVersion::V5 => 5,
        }
    }
}

/// The offset arrays of a closed index file, emptied, for the index file of
/// the next volume.
///
/// NCBI frees the arrays of a volume when it writes them and the next volume
/// grows its own from nothing. With glibc that puts the allocator's history
/// into the peak: the free of a small first volume's arrays (mapped blocks
/// of 1-32 MiB) raises the mmap threshold to their size, the next volumes
/// grow theirs in the heap up to that size, and the heap copies they leave
/// when they move to a mapping stay resident unless they exceed the trim
/// threshold (UniRef50, 5 volumes: 43 MiB stayed for the rest of the build).
/// Arrays that are handed on are grown in place and freed only when the
/// database is closed, so no free moves the thresholds, and their pages are
/// not faulted in again for every volume.
#[derive(Debug, Default)]
pub(crate) struct OffsetArrays {
    hdr: Vec<u32>,
    seq: Vec<u32>,
    amb: Vec<u32>,
}

/// `CWriteDB_IndexFile`: the index file, kept in memory until the volume is
/// closed.
#[derive(Debug)]
pub(crate) struct IndexFile {
    file: WriteDbFile,
    protein: bool,
    title: Vec<u8>,
    date: Vec<u8>,
    /// `m_Version`.
    version: DbVersion,
    /// `m_Index`: the number of the volume, written into a version 5 index file.
    index: u32,
    /// `x_MakeLmdbName()` for version 5, empty for version 4.
    lmdb_name: Vec<u8>,
    /// The platform's `sizeof` of `long` in `x_Overhead`.
    sizeof_long: u64,
    oids: u32,
    data_size: u64,
    letters: u64,
    max_length: u32,
    hdr: Vec<u32>,
    seq: Vec<u32>,
    amb: Vec<u32>,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:346-360
// `sizeof` of `int` is 4 and `sizeof` of `long` the platform's (`Platform::sizeof_long`):
// 8 on Linux and macOS (LP64), 4 on Windows (LLP64), so the padding of the
// date and the room the header takes from `-max_file_sz` follow the platform
// whose makeblastdb is reproduced. The version 5 form counts the volume number
// and the length of the LMDB name as two more `int`s.
fn overhead(
    version: DbVersion,
    sizeof_long: u64,
    title: &[u8],
    lmdb_name: &[u8],
    date: &[u8],
) -> u64 {
    match version {
        DbVersion::V4 => 4 * 4 + sizeof_long + 2 * 4 + (title.len() + date.len()) as u64,
        DbVersion::V5 => {
            5 * 4 + sizeof_long + 3 * 4 + (title.len() + lmdb_name.len() + date.len()) as u64
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:438-448
// `m_BaseName` is the database name without the number of the volume, and
// `CFile::GetPathSeparator()` is the separator of the platform ('/', or '\\'
// on Windows).
/// `x_MakeLmdbName`: the file name of the database's LMDB file, without its
/// directory.
pub(crate) fn make_lmdb_name(base_name: &[u8], protein: bool) -> Vec<u8> {
    let suffix: &[u8] = if protein { b".pdb" } else { b".ndb" };
    let name = match base_name
        .iter()
        .rposition(|&c| c == std::path::MAIN_SEPARATOR as u8)
    {
        Some(last_slash) => &base_name[last_slash + 1..],
        None => base_name,
    };
    [name, suffix].concat()
}

impl IndexFile {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:329-344
    // `m_DataSize` starts at the header's size, so the LMDB name of version 5
    // takes room from the limit of `-max_file_sz` (`can_fit`).
    /// `arrays` are those of the previous volume (`take_offset_arrays`), or
    /// new ones for the first volume; `lmdb_base` is the name the LMDB name is cut from
    /// (`m_BaseName`, NCBI's name of the database: `WriteDb::set_index_base_name`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn create(
        dbname: &[u8],
        lmdb_base: &[u8],
        protein: bool,
        title: &[u8],
        date: &[u8],
        index: u32,
        max_file_size: u64,
        version: DbVersion,
        sizeof_long: u64,
        arrays: OffsetArrays,
    ) -> Self {
        let file = WriteDbFile::create(
            dbname,
            if protein { "pin" } else { "nin" },
            index,
            max_file_size,
        );
        let lmdb_name = match version {
            DbVersion::V4 => Vec::new(),
            DbVersion::V5 => make_lmdb_name(lmdb_base, protein),
        };
        let OffsetArrays {
            mut hdr,
            mut seq,
            mut amb,
        } = arrays;
        hdr.clear();
        seq.clear();
        amb.clear();
        hdr.push(0);
        seq.push(1);
        Self {
            file,
            protein,
            title: title.to_vec(),
            date: date.to_vec(),
            version,
            index,
            data_size: overhead(version, sizeof_long, title, &lmdb_name, date).div_ceil(8) * 8,
            lmdb_name,
            sizeof_long,
            oids: 0,
            letters: 0,
            max_length: 0,
            hdr,
            seq,
            amb,
        }
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:228-236
    // The subtraction is unsigned: a limit under 12 bytes wraps and always
    // fits.
    pub(crate) fn can_fit(&self) -> bool {
        if self.oids == 0 {
            return true;
        }
        self.data_size < self.file.max_file_size.wrapping_sub(12)
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:246-258
    /// Adds a protein: its length and the ends of its header and sequence.
    pub(crate) fn add_protein(&mut self, length: u32, hdr: u32, seq: u32) {
        self.max_length = self.max_length.max(length);
        self.oids += 1;
        self.letters += u64::from(length);
        self.data_size += 8;
        self.hdr.push(hdr);
        self.seq.push(seq);
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:269-282
    /// Adds a nucleotide sequence: `seq` is the end of its 2-bit data (where
    /// its ambiguity data start) and `amb` the end of its ambiguity data
    /// (where the next sequence starts).
    pub(crate) fn add_nucleotide(&mut self, length: u32, hdr: u32, seq: u32, amb: u32) {
        self.max_length = self.max_length.max(length);
        self.oids += 1;
        self.letters += u64::from(length);
        self.data_size += 12;
        self.hdr.push(hdr);
        self.seq.push(amb);
        self.amb.push(seq);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:373-430
    /// `x_Flush` and `Close`.
    // NCBI writes the offsets one by one to the file's stream. They go out
    // here through a buffer of a fixed size: a copy of the whole index next
    // to the offset arrays would double what a volume of many sequences
    // holds at its close (UniRef50: 16.6 million sequences in one volume,
    // 127 MiB of arrays and 127 MiB of copy; makedb-v5 survey/MEM_RCA.md).
    // The stream (`super::ofstream`) gets the same bytes in the same order in
    // fewer calls; nothing reads its state, and a device that fills keeps the
    // bytes that fitted, as with NCBI's calls.
    pub(crate) fn close(&mut self) -> Result<(), WriteDbError> {
        let mut pad_date = self.date.clone();
        while overhead(
            self.version,
            self.sizeof_long,
            &self.title,
            &self.lmdb_name,
            &pad_date,
        ) & 0x7
            != 0
        {
            pad_date.push(0);
        }
        let mut out =
            Vec::with_capacity(40 + self.title.len() + self.lmdb_name.len() + pad_date.len());
        let write_int4 =
            |out: &mut Vec<u8>, value: u32| out.extend_from_slice(&value.to_be_bytes());
        write_int4(&mut out, self.version.number());
        write_int4(&mut out, u32::from(self.protein));
        if !self.lmdb_name.is_empty() {
            write_int4(&mut out, self.index);
            write_int4(&mut out, self.title.len() as u32);
            out.extend_from_slice(&self.title);
            write_int4(&mut out, self.lmdb_name.len() as u32);
            out.extend_from_slice(&self.lmdb_name);
        } else {
            write_int4(&mut out, self.title.len() as u32);
            out.extend_from_slice(&self.title);
        }
        write_int4(&mut out, pad_date.len() as u32);
        out.extend_from_slice(&pad_date);
        write_int4(&mut out, self.oids);
        out.extend_from_slice(&self.letters.to_le_bytes());
        write_int4(&mut out, self.max_length);
        self.file.write(&out)?;
        let mut chunk = [0u8; 1 << 14];
        for array in [&self.hdr, &self.seq, &self.amb] {
            for values in array.chunks(chunk.len() / 4) {
                let bytes = &mut chunk[..values.len() * 4];
                for (out, value) in bytes.chunks_exact_mut(4).zip(values) {
                    out.copy_from_slice(&value.to_be_bytes());
                }
                self.file.write(bytes)?;
            }
        }
        if !self.amb.is_empty() {
            let last = *self.seq.last().unwrap_or(&1);
            self.file.write(&last.to_be_bytes())?;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:432-435
        // NCBI frees the arrays here; LOSAT empties them and keeps their
        // memory for the next volume's index file (`OffsetArrays`).
        self.hdr.clear();
        self.seq.clear();
        self.amb.clear();
        self.file.close();
        Ok(())
    }

    /// The offset arrays, emptied by `close`, for the next volume.
    pub(crate) fn take_offset_arrays(&mut self) -> OffsetArrays {
        OffsetArrays {
            hdr: std::mem::take(&mut self.hdr),
            seq: std::mem::take(&mut self.seq),
            amb: std::mem::take(&mut self.amb),
        }
    }

    pub(crate) fn file(&self) -> &WriteDbFile {
        &self.file
    }

    pub(crate) fn file_mut(&mut self) -> &mut WriteDbFile {
        &mut self.file
    }
}

/// `CWriteDB_HeaderFile`.
#[derive(Debug)]
pub(crate) struct HeaderFile {
    file: WriteDbFile,
    data_size: u64,
}

impl HeaderFile {
    pub(crate) fn create(dbname: &[u8], protein: bool, index: u32, max_file_size: u64) -> Self {
        let file = WriteDbFile::create(
            dbname,
            if protein { "phr" } else { "nhr" },
            index,
            max_file_size,
        );
        Self { file, data_size: 0 }
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:365-382
    pub(crate) fn can_fit(&self, size: usize) -> bool {
        if self.data_size == 0 {
            return true;
        }
        self.data_size + (size as u64) < self.file.max_file_size
    }

    /// Writes one header record and returns the offset of its end.
    pub(crate) fn add_sequence(&mut self, binhdr: &[u8]) -> Result<u32, WriteDbError> {
        let offset = self.file.write(binhdr)?;
        self.data_size = u64::from(offset);
        Ok(offset)
    }

    pub(crate) fn close(&mut self) {
        self.file.close()
    }

    pub(crate) fn file(&self) -> &WriteDbFile {
        &self.file
    }

    pub(crate) fn file_mut(&mut self) -> &mut WriteDbFile {
        &mut self.file
    }
}

/// `CWriteDB_SequenceFile`.
#[derive(Debug)]
pub(crate) struct SequenceFile {
    file: WriteDbFile,
}

impl SequenceFile {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:481-487
    pub(crate) fn create(
        dbname: &[u8],
        protein: bool,
        index: u32,
        max_file_size: u64,
    ) -> Result<Self, WriteDbError> {
        let mut file = WriteDbFile::create(
            dbname,
            if protein { "psq" } else { "nsq" },
            index,
            max_file_size,
        );
        file.write(&[0])?;
        Ok(Self { file })
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:419-434
    // makeblastdb sets no limit on the letters of a volume (`m_BaseLimit` is
    // 0). `m_Offset` plus `size` is a 32-bit unsigned sum, as in NCBI.
    pub(crate) fn can_fit(&self, size: usize) -> bool {
        if self.file.offset <= 1 {
            return true;
        }
        u64::from(self.file.offset.wrapping_add(size as u32)) < self.file.max_file_size
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:443-452
    /// Writes a protein and the NUL after it; returns the offset after the
    /// NUL.
    pub(crate) fn add_protein(&mut self, sequence: &[u8]) -> Result<u32, WriteDbError> {
        self.file.write(sequence)?;
        self.file.write(&[0])
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_writer/writedb_files.hpp:463-475
    /// Writes a nucleotide sequence and its ambiguity data; returns the
    /// offsets after each.
    pub(crate) fn add_nucleotide(
        &mut self,
        sequence: &[u8],
        ambig: &[u8],
    ) -> Result<(u32, u32), WriteDbError> {
        let off_seq = self.file.write(sequence)?;
        let off_amb = self.file.write(ambig)?;
        Ok((off_seq, off_amb))
    }

    pub(crate) fn close(&mut self) {
        self.file.close()
    }

    pub(crate) fn file(&self) -> &WriteDbFile {
        &self.file
    }

    pub(crate) fn file_mut(&mut self) -> &mut WriteDbFile {
        &mut self.file
    }
}
