//! The RPS-BLAST files of one profile-database volume (`makeprofiledb -dbtype rps`): the
//! auxiliary text (`.aux`: matrix, gap costs, scale, one K per profile), the prebuilt lookup
//! table (`.loo`) and the concatenated profile scores (`.rps`). The sequence part of the volume
//! (the consensus sequences and their deflines) is an ordinary protein volume read by
//! [`super::SeqDb`]. The `.loo` and `.rps` files are mapped (`utils::mapped_file`), never read
//! into the heap (but the rows of a 26-column `.rps`, which are widened to 28); `.rps` score-bound
//! checks read through a small buffer, and `.loo` hit checks either walk the mapping (in parallel
//! when a search pool is given) so the search reuses the faulted pages, or read the overflow array
//! through a 1 MiB sliding buffer when a search wants only query-touched `.loo` pages resident.
//!
//! The files are opened in NCBI's order, with NCBI's errors (`RpsOpenError::Ncbi`, which a
//! search reports as `BLAST engine error: <text>` with exit status 3); every inconsistency on
//! which NCBI would read outside its buffers is LOSAT's refusal (`RpsOpenError::Refused`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:549-575

use std::path::{Path, PathBuf};

use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::ncbi_str::istream;
use crate::utils::mapped_file::MappedFile;
use crate::utils::os_bytes::path_from_bytes;

use super::alias::SearchPath;
use super::file::mapped_length;
use super::{SeqDb, SeqDbError, SeqType};

mod cd_data;
#[cfg(any(test, losat_fuzz))]
pub(crate) mod exercise_tests;

pub(crate) use cd_data::CdProfileFiles;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:549-575
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:341-348
/// The four RPS-BLAST profile database file extensions beyond the protein BLAST volume files:
/// the files `rpsblast` and `rpstblastn` open, and that makeprofiledb removes after a build that
/// did not end. DELTA-BLAST's two more files are `CDD_DELTA_FILES`.
pub(crate) const RPS_EXTENSIONS: [&str; 4] = ["rps", "loo", "aux", "freq"];

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:355-363
/// DELTA-BLAST's files of a profile database beyond `RPS_EXTENSIONS` (`.wcounts`, `.obsr`): the
/// files `deltablast` opens, and that makeprofiledb removes after a `-dbtype delta` build that
/// did not end.
pub(crate) const CDD_DELTA_FILES: [CddFreqsKind; 2] = [CddFreqsKind::Wcounts, CddFreqsKind::Obsr];

/// `RPS_MAGIC_NUM`: the files of a 26-letter alphabet.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_rps.h:43-44
pub(crate) const RPS_MAGIC_NUM: i32 = 0x1e16;
/// `RPS_MAGIC_NUM_28`: the files of the 28-letter alphabet (makeprofiledb 2.17 writes these).
pub(crate) const RPS_MAGIC_NUM_28: i32 = 0x1e17;

/// `RPS_HITS_PER_CELL`.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:330-347
pub(crate) const RPS_HITS_PER_CELL: i32 = 3;

/// The word size of the prebuilt table (`BLAST_WORDSIZE_PROT`) and its letters' bits
/// (`ilog2(alphabet_size) + 1`, 5 for 26 and 28 letters): `backbone_size = 1 << 15`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:148-154
pub(crate) const RPS_WORDSIZE: usize = 3;
pub(crate) const RPS_CHARSIZE: usize = 5;
pub(crate) const RPS_BACKBONE_SIZE: usize = 1 << (RPS_WORDSIZE * RPS_CHARSIZE);

/// `RPS_BUCKET_SIZE`: the concatenated rows per bucket of a scan's hits (`rps_search::scan`),
/// `2^RPS_BUCKET_BITS`: a position is its bucket's index times 2,048 plus a value below 2,048.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:349-351
pub(crate) const RPS_BUCKET_SIZE: usize = 1 << RPS_BUCKET_BITS;
pub(crate) const RPS_BUCKET_BITS: u32 = 11;

/// The buckets whose hits a pass of the scan makes and reads together (`RpsBuckets::fill_group`,
/// series PR, item PS12m): 64 buckets = 131,072 rows. No NCBI counterpart: a memory bound (NCBI
/// keeps every bucket of a scan, a volume of CDD 162 to 355 of them, 4,000,000 hits at most); the
/// order of the hits that the word finder reads is NCBI's whatever the number. A volume of at most
/// 64 buckets is one group. The scan needs the hits of every cell in groups in ascending order
/// (`list_is_grouped`; makeprofiledb writes every list ascending), so this module owns the number:
/// it regroups the cells of a table that does not (`regroup_cells`) at this granularity (mg5k_100
/// x CDD, 32 threads: groups of 128 buckets hold 472 MB, of 64 361 MB; groups of 32 cost 1 %
/// more instructions than 64).
pub(crate) const RPS_GROUP_BUCKETS: usize = 64;

/// The concatenated position of a table entry's word (`entry` less `BLAST_WORDSIZE_PROT`, plus one;
/// NCBI's `q_off` is `cell->entries[i]` minus `table_correction`): the one producer of it.
#[inline(always)]
pub(crate) fn entry_q_off(entry: i32) -> u32 {
    entry.wrapping_sub(RPS_WORDSIZE as i32 - 1) as u32
}

/// The bucket of a concatenated position (`q_off / RPS_BUCKET_SIZE`).
#[inline(always)]
pub(crate) fn q_off_bucket(q_off: u32) -> usize {
    (q_off >> RPS_BUCKET_BITS) as usize
}

/// The group of `group_buckets` buckets that a table entry's position lies in.
#[inline(always)]
fn entry_group(entry: i32, group_buckets: usize) -> u32 {
    (entry_q_off(entry) >> RPS_BUCKET_BITS) / group_buckets as u32
}

/// The most hits that one scan of a query collects (`max_hits` of `BlastRPSScanSubject`). A cell
/// with more hits than this would never fit, and NCBI's scan would not advance past its word.
pub(crate) const RPS_MAX_SCAN_HITS: i32 = 4_000_000;

/// The size of the `.loo` header (`BlastRPSLookupFileHeader`, ten `Int4`).
const LOO_HEADER_BYTES: usize = 40;

/// Why a volume's RPS files cannot be searched.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum RpsOpenError {
    /// NCBI's own error (`CBlastException` with `eRpsInit`): the bytes after `BLAST engine
    /// error: ` (a path in them as the system's bytes).
    Ncbi(Vec<u8>),
    /// LOSAT's refusal of files that NCBI would read outside their bounds or that LOSAT does not
    /// search.
    Refused(String),
}

/// Why a volume's RPS files cannot be searched, as `RpsVolumeFiles::open_for` tells it: an
/// error of the files (`RpsOpenError`), or an `.aux` without a matrix name (`AuxFault::NoMatrix`).
/// Every query of the batch then fails where its score block is made, after the files are open
/// (NCBI's error, which the search writes: "Error: Unknown error code -1 " per query, as an
/// unknown matrix of BLASTX's).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum RpsVolumeFault {
    Files(RpsOpenError),
    NoMatrix,
}

impl From<RpsOpenError> for RpsVolumeFault {
    fn from(error: RpsOpenError) -> Self {
        Self::Files(error)
    }
}

/// The contents of the `.aux` file.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:193-225
/// The loop pushes a K in each round while its stream has not failed: in the round whose length
/// does not read (as at the end of the file) a K that no read wrote, which is not kept here (NCBI
/// reads it only for a profile that the file has no K for, which LOSAT refuses); in the round
/// whose K does not read, the value that the failed read writes (`AuxStream::double`), which is
/// kept.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RpsAux {
    pub(crate) matrix: Vec<u8>,
    pub(crate) gap_open: i32,
    pub(crate) gap_extend: i32,
    pub(crate) scale: f64,
    pub(crate) karlin_k: Vec<f64>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:184
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:207-218
/// The `.aux` text read as NCBI's input stream reads it with `>>` in the C locale, by the rules
/// of the C++ library of NCBI's Linux build (libstdc++, the platform of the reference build), on
/// every platform (`ncbi_str::istream`): each number is the longest prefix of the bytes that has
/// its form, and the rest stays for the next read. Once a read has failed, or at the end of the
/// text, a read fails and writes nothing (a failed stream reads nothing more).
struct AuxStream<'a> {
    bytes: &'a [u8],
    at: usize,
    failed: bool,
}

impl<'a> AuxStream<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            at: 0,
            failed: false,
        }
    }

    /// One read by `extract` (of `ncbi_str::istream`) while the stream has not failed; `None`,
    /// and the stream has failed, when it writes nothing (the text ends at white space).
    fn read<T>(&mut self, extract: impl FnOnce(&'a [u8], &mut usize) -> Option<T>) -> Option<T> {
        if self.failed {
            return None;
        }
        let read = extract(self.bytes, &mut self.at);
        self.failed = read.is_none();
        read
    }

    /// `>>` of a string: the bytes up to the next white space.
    fn word(&mut self) -> Option<&'a [u8]> {
        self.read(|bytes, at| {
            istream::skip_space(bytes, at).then(|| {
                let begin = *at;
                while bytes
                    .get(*at)
                    .is_some_and(|&byte| !crate::ncbi_str::is_space(byte))
                {
                    *at += 1;
                }
                &bytes[begin..*at]
            })
        })
    }

    /// `>>` of an `int` (`istream::extract_int`): `None` when the read fails. The value that a
    /// failed read writes (0 or the nearer bound of `i32`) is never read by NCBI: a header with a
    /// failed read is read no further, and a profile's length is not used.
    fn int(&mut self) -> Option<i32> {
        let (value, failed) = self.read(istream::extract_int)?;
        self.failed = failed;
        (!failed).then_some(value)
    }

    /// `>>` of a `double` (`istream::extract_double`): the value written, also by a read that
    /// fails (0 for a text that is not a whole number, `f64::MAX` with its sign for a number
    /// beyond the range of `f64`); `None` when nothing is written (nothing to read).
    fn double(&mut self) -> Option<f64> {
        let read = self.read(istream::extract_double)?;
        self.failed = read.failed;
        Some(read.value)
    }
}

/// Why the `.aux` text gives no `RpsAux` (`parse_aux`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AuxFault {
    /// The matrix name is empty: the text has no token (an empty `.aux`), or its first word
    /// begins with a NUL byte. NCBI's search opens the files and fails at each query's score block
    /// whatever the rest of the text holds (`RpsVolumeFault::NoMatrix`).
    NoMatrix,
    /// A read of the header after the matrix name fails (a value not of its kind, a header that
    /// is not complete): NCBI then reads the scale or the K values where no read wrote them.
    NotText,
}

/// Reads the `.aux` text (the bytes that the text mode of the platform reads,
/// `files::read_text_file`) as NCBI's stream reads it (`AuxStream`), or why it gives no values
/// (`AuxFault`). The pairs (length, K) after the header are read as NCBI's loop reads them while
/// its stream has not failed: up to the end of the text or the first read that fails, whose
/// value is kept when it is a K's and not when it is a length's (`RpsAux`). Only the K of the
/// profiles that the database has are used.
pub(crate) fn parse_aux(text: &[u8]) -> Result<RpsAux, AuxFault> {
    let mut stream = AuxStream::new(text);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:108
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:205-209
    // NCBI's name is the C string of the word (`strdup`), cut at its first NUL byte; an `.aux` of
    // no token leaves the word empty (the stream fails without throwing). An empty name is the
    // one case of `AuxFault::NoMatrix`, decided before the rest is read.
    let word = stream.word().unwrap_or_default();
    let name = word.split(|&byte| byte == 0).next().unwrap_or_default();
    if name.is_empty() {
        return Err(AuxFault::NoMatrix);
    }
    let matrix = name.to_vec();
    aux_after_name(&mut stream, matrix).ok_or(AuxFault::NotText)
}

/// The matrix name and the gap costs that the first bytes `head` of an `.aux` text hold as
/// `parse_aux` reads them; `None` where `head` may end inside one of them.
pub(crate) fn parse_aux_head(head: &[u8]) -> Option<(Vec<u8>, i32, i32)> {
    // Up to the last white space: the values before it are whole.
    let end = head
        .iter()
        .rposition(|&byte| crate::ncbi_str::is_space(byte))?;
    let mut stream = AuxStream::new(&head[..end]);
    let word = stream.word()?;
    let name = word.split(|&byte| byte == 0).next()?.to_vec();
    Some((name, stream.int()?, stream.int()?))
}

/// The bytes that `read_aux_head` reads at most.
pub(crate) const AUX_HEAD_BYTES: u64 = 4096;

/// The first bytes of the `.aux` of the volume `base`, enough for a name and costs that NCBI's
/// tables hold (`parse_aux_head`); `None` when it does not open (the set-up's error) or is not a
/// regular file (a pipe gives its bytes once: they are the set-up's).
pub(crate) fn read_aux_head(base: &Path) -> Option<Vec<u8>> {
    use std::io::Read;
    let mut path = base.as_os_str().to_os_string();
    path.push(".aux");
    let mut head = Vec::new();
    let path = PathBuf::from(path);
    if !std::fs::metadata(&path).ok()?.is_file() {
        return None;
    }
    let file = std::fs::File::open(path).ok()?;
    file.take(AUX_HEAD_BYTES).read_to_end(&mut head).ok()?;
    Some(head)
}

/// The rest of `parse_aux`: the header after the matrix name `matrix`, then the pairs. `None` when
/// a read of the header fails (`AuxFault::NotText`).
fn aux_after_name(stream: &mut AuxStream<'_>, matrix: Vec<u8>) -> Option<RpsAux> {
    let gap_open = stream.int()?;
    let gap_extend = stream.int()?;
    for _ in 0..2 {
        stream.double()?;
    }
    for _ in 0..2 {
        stream.int()?;
    }
    let scale = stream.double()?;
    if stream.failed {
        return None;
    }
    let mut karlin_k = Vec::new();
    while stream.int().is_some() {
        match stream.double() {
            Some(k) => karlin_k.push(k),
            None => break,
        }
    }
    Some(RpsAux {
        matrix,
        gap_open,
        gap_extend,
        scale,
        karlin_k,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:518-529
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:341-346, 380-399
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:251-335
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:332-376
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:928-946
// `CBlastRPSInfo::x_Init` names a volume's files by the first path of `CSeqDB::FindVolumePaths`
// of the name that the search opens (`CLocalRPSBlast::Run`). The search of a database of one
// volume opens its `-db` value, which the reader resolved once: the path is the volume's as the
// reader recorded it (`alias::Resolver::normal_name`, `SeqDb::open_tree`: the directory where the
// search path found it, normalised with its links followed, so that a volume found in a
// relative `BLASTDB` keeps a relative name, `dbs/cdd`). The search of each volume of several
// opens that recorded path, which `FindVolumePaths` resolves again: the search path's first
// directory is the current one, absolute, where the recorded path is found, so the path is the
// current directory joined to it with its directory normalised (`..` removed, links followed;
// `NormalizePath` reads links on Unix only): `/work/dbs/cdd`. The `.freq` error alone names the
// opened name itself (`RpsVolumeFiles::open_freq`).
/// The volume `base` (a path without extension) as the database reader recorded it, as the
/// system's bytes (NCBI's `std::string`): the volume's key in the run's set-up
/// (`RpsVolumeSetup`; the reader records each volume once) and, where NCBI's search opens each
/// volume by it, the name of the `.freq` error.
pub(crate) fn recorded_volume_path(base: &Path) -> Vec<u8> {
    crate::utils::os_bytes::path_bytes(base).into_owned()
}

/// Which path NCBI's errors of a volume's files (`.aux`, `.loo`, `.rps`) name: the first of
/// `FindVolumePaths` of the name that NCBI's search opens.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum VolumeNamed {
    /// The volume's path as the reader recorded it: the first volume of a database that the
    /// search opens by its `-db` value (of one volume; deltablast's domain database of any
    /// number).
    AsRecorded,
    /// That path found again from the current directory (`alias::written_identity`): a volume
    /// of a database of several, which the search opens by its recorded path.
    FoundAgain,
}

/// The name in NCBI's error of a volume's `.freq` file (`rps_dbname`, the name that NCBI's
/// search opens), for a set-up that opens it: with composition-based statistics
/// (`fRpsBlastWithCBS`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:76-79
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FreqNamed<'a> {
    /// The database's name as given (rpsblast's or rpstblastn's `-db` of one volume, deltablast's
    /// `-rpsdb` of any number): the search opens the database by it.
    Database(&'a [u8]),
    /// The volume's recorded path (`recorded_volume_path`): the search opens each volume of
    /// several by it.
    Volume,
}

impl VolumeNamed {
    /// The path that NCBI's errors of the files of the volume `base` name, as the system's
    /// bytes, without extension.
    pub(crate) fn path(self, base: &Path) -> Vec<u8> {
        let recorded = recorded_volume_path(base);
        match self {
            Self::AsRecorded => recorded,
            Self::FoundAgain => {
                super::alias::written_identity(&recorded, &SearchPath::current_dir())
            }
        }
    }
}

/// A file read at offsets (`.freq`, `.wcounts` and `.obsr`, and the `.loo` file's check): the file
/// itself where the platform has positioned reads, else (WASI, which refuses rpsblast anyway) its
/// bytes in the heap.
enum FreqSource {
    #[cfg(any(unix, windows))]
    File(std::fs::File),
    #[cfg(not(any(unix, windows)))]
    Heap(Vec<u8>),
}

impl FreqSource {
    /// Opens the file at `path`, which NCBI maps (`CRpsMmappedFile`): a path that is not a
    /// regular file (a directory, a FIFO) is an error before the file is opened, as NCBI's map
    /// refuses it, and a file of 0 bytes, which NCBI neither opens nor maps, is `None`
    /// (`utils::mapped_file::open_regular_file`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-262
    fn open(path: &Path) -> std::io::Result<Option<Self>> {
        use crate::utils::mapped_file::RegularFile;
        let RegularFile::Open(file) = crate::utils::mapped_file::open_regular_file(path)? else {
            return Ok(None);
        };
        #[cfg(any(unix, windows))]
        {
            Ok(Some(FreqSource::File(file)))
        }
        #[cfg(not(any(unix, windows)))]
        {
            use std::io::Read;
            let mut bytes = Vec::new();
            (&file).read_to_end(&mut bytes)?;
            Ok(Some(FreqSource::Heap(bytes)))
        }
    }

    fn len(&self) -> std::io::Result<usize> {
        #[cfg(any(unix, windows))]
        {
            let FreqSource::File(file) = self;
            Ok(usize::try_from(file.metadata()?.len()).unwrap_or(usize::MAX))
        }
        #[cfg(not(any(unix, windows)))]
        {
            let FreqSource::Heap(bytes) = self;
            Ok(bytes.len())
        }
    }

    /// Fills `buf` from the bytes at `offset`.
    fn read_at(&self, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::FileExt;
            let FreqSource::File(file) = self;
            file.read_exact_at(buf, offset)
        }
        #[cfg(windows)]
        {
            use std::os::windows::fs::FileExt;
            let FreqSource::File(file) = self;
            let mut done = 0;
            while done < buf.len() {
                let n = file.seek_read(&mut buf[done..], offset + done as u64)?;
                if n == 0 {
                    return Err(std::io::ErrorKind::UnexpectedEof.into());
                }
                done += n;
            }
            Ok(())
        }
        #[cfg(not(any(unix, windows)))]
        {
            let FreqSource::Heap(bytes) = self;
            let start = usize::try_from(offset).unwrap_or(usize::MAX);
            let end = start.saturating_add(buf.len());
            buf.copy_from_slice(
                bytes
                    .get(start..end)
                    .ok_or(std::io::ErrorKind::UnexpectedEof)?,
            );
            Ok(())
        }
    }

    /// Opens the RPS file at `path` ([`Self::open`]) and reads its magic number (`rps_magic`) from
    /// its first `min(length, 4)` bytes; the file and its length. A file that does not open or
    /// read is `unread`, a number that is not NCBI's `wrong`, and an empty file, opened or not,
    /// LOSAT's refusal (`rps_empty_file`).
    fn open_rps(
        path: &Path,
        extension: &str,
        program: &str,
        unread: impl Fn() -> RpsOpenError,
        wrong: impl FnOnce() -> RpsOpenError,
    ) -> Result<(Self, usize), RpsOpenError> {
        let Some(source) = Self::open(path).map_err(|_| unread())? else {
            return Err(RpsOpenError::Refused(rps_empty_file(extension, program)));
        };
        let len = source.len().map_err(|_| unread())?;
        let mut head = [0u8; 4];
        let head = &mut head[..len.min(4)];
        source.read_at(head, 0).map_err(|_| unread())?;
        rps_magic(head, extension, program, RpsOpenError::Refused, wrong)?;
        Ok((source, len))
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5764-5770
/// LOSAT's refusal of an empty (0-byte) RPS file, the one text of every reader (`rps_magic`, and
/// `FreqSource::open_rps` for a file that is not opened; rule 3, PD-LOSAT-NCBI-DEFECTS #2333).
#[cold]
fn rps_empty_file(extension: &str, program: &str) -> String {
    format!(
        "a profile database whose {extension} file is empty (NCBI BLAST+ crashes on a null mapping) is not supported by LOSAT's {program}"
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:294-301
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:341-348
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:390-398
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:439-447
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:489-497
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5764-5770, 5786-5791
/// The one reader of the magic number of a volume's RPS files (`.loo`, `.rps`, `.freq`, and the
/// delta files `.wcounts` and `.obsr`), for the searches' set-up (`open_checking`, `open_freq`,
/// `CdFile::open`) and for blastdbcheck's CDD test (`read_mapped_rps_header`): NCBI reads the
/// first `Int4` of each file's mapping, in every program through the same `CBlastRPSInfo` file
/// classes. `head` holds the file's first `min(len, 4)` bytes. An empty (0-byte) file is LOSAT's
/// refusal (`refused`, the caller's error of the text of `rps_empty_file`): NCBI maps nothing and
/// reads the number through a null pointer (it crashes). A file of 1 to 3 bytes reads as its bytes and the zeros of the rest of its page (POSIX mmap zero-fills it), so LOSAT
/// pads them with zeros: a number that is neither of NCBI's is `wrong` (NCBI's error, which names
/// the file as each reader does), and one that is (such as the bytes `16 1e`) passes, to what each
/// reader does with the rest of the file (the searches refuse it as shorter than what NCBI reads
/// of it; blastdbcheck reads the zeros of the page, as NCBI does).
fn rps_magic<E>(
    head: &[u8],
    extension: &str,
    program: &str,
    refused: impl FnOnce(String) -> E,
    wrong: impl FnOnce() -> E,
) -> Result<i32, E> {
    if head.is_empty() {
        return Err(refused(rps_empty_file(extension, program)));
    }
    let mut bytes = [0u8; 4];
    let used = head.len().min(4);
    bytes[..used].copy_from_slice(&head[..used]);
    let magic = i32::from_le_bytes(bytes);
    if magic != RPS_MAGIC_NUM && magic != RPS_MAGIC_NUM_28 {
        return Err(wrong());
    }
    Ok(magic)
}

/// The hits of a cell with `cell[0] > 0`: the first slice and the overflow run after it (the
/// cell's entries in the cell, or its first and its run), `None` when the run is not inside the
/// overflow array (`BlastRPSScanSubject` reads them in this order).
fn cell_hits<'a>(cell: &'a [i32; 4], overflow: &'a [i32]) -> Option<(&'a [i32], &'a [i32])> {
    if cell[0] <= RPS_HITS_PER_CELL {
        return Some((cell.get(1..=usize::try_from(cell[0]).ok()?)?, &[]));
    }
    Some((&cell[1..2], &overflow[overflow_run(cell, overflow.len())?]))
}

/// Source of `.loo` overflow entries for the single cell-validation walk (`check_cell_word`):
/// either the mapped `.loo` slice (`MappedOverflow`) or a 1 MiB sliding file buffer
/// (`BufferedOverflow`).
trait OverflowSource {
    fn len(&self) -> usize;
    fn read_run(&mut self, range: std::ops::Range<usize>) -> Result<&[i32], String>;
}

struct MappedOverflow<'a>(&'a [i32]);

impl OverflowSource for MappedOverflow<'_> {
    #[inline(always)]
    fn len(&self) -> usize {
        self.0.len()
    }

    #[inline(always)]
    fn read_run(&mut self, range: std::ops::Range<usize>) -> Result<&[i32], String> {
        Ok(&self.0[range])
    }
}

struct BufferedOverflow {
    source: FreqSource,
    overflow_start: usize,
    overflow_len: usize,
    raw: Vec<u8>,
    buf: Vec<i32>,
    win_start: usize,
    win_end: usize,
}

impl BufferedOverflow {
    const WINDOW_WORDS: usize = 256 * 1024;

    fn new(source: FreqSource, overflow_start: usize, overflow_len: usize) -> Self {
        Self {
            source,
            overflow_start,
            overflow_len,
            raw: Vec::new(),
            buf: Vec::new(),
            win_start: 0,
            win_end: 0,
        }
    }
}

impl OverflowSource for BufferedOverflow {
    #[inline(always)]
    fn len(&self) -> usize {
        self.overflow_len
    }

    fn read_run(&mut self, range: std::ops::Range<usize>) -> Result<&[i32], String> {
        if range.start < self.win_start || range.end > self.win_end {
            let count = Self::WINDOW_WORDS
                .max(range.len())
                .min(self.overflow_len - range.start);
            let byte_offset = (self.overflow_start + range.start * 4) as u64;
            self.raw.resize(count * 4, 0);
            self.source
                .read_at(&mut self.raw, byte_offset)
                .map_err(|_| ".loo file cannot be read".to_string())?;
            self.buf.clear();
            // Big-endian hosts are refused before opening; match the mapped slice's native read.
            self.buf.extend(
                self.raw
                    .chunks_exact(4)
                    .map(|w| i32::from_ne_bytes([w[0], w[1], w[2], w[3]])),
            );
            self.win_start = range.start;
            self.win_end = range.start + count;
        }
        Ok(&self.buf[range.start - self.win_start..range.end - self.win_start])
    }
}

/// Validates one 64-cell word of `.loo` cells against `rows_limit` and group order, reading
/// overflow runs from `overflow`. Returns `(presence_bits, ungrouped)`.
#[inline]
fn check_cell_word(
    cells: &[[i32; 4]],
    word: usize,
    check_hits: bool,
    rows_limit: u32,
    overflow: &mut impl OverflowSource,
) -> Result<(u64, bool), String> {
    let base = word * 64;
    let mut bits = 0u64;
    let mut ungrouped = false;
    for offset in 0..64 {
        let index = base + offset;
        let cell = &cells[index];
        let num_used = cell[0];
        if num_used <= 0 {
            continue;
        }
        bits |= 1u64 << offset;
        if !check_hits {
            continue;
        }
        if num_used > RPS_MAX_SCAN_HITS {
            return Err(format!(
                ".loo word {index} has {num_used} hits, more than one scan takes (NCBI BLAST+ does not end)"
            ));
        }
        let ok = if num_used <= RPS_HITS_PER_CELL {
            let head = &cell[1..=num_used as usize];
            hits_in_rows_and_groups(head, &[], rows_limit, &mut ungrouped)
        } else {
            let Some(range) = overflow_run(cell, overflow.len()) else {
                return Err(format!(
                    ".loo word {index} names a position outside the profiles' rows"
                ));
            };
            let run = overflow.read_run(range)?;
            hits_in_rows_and_groups(&cell[1..2], run, rows_limit, &mut ungrouped)
        };
        if !ok {
            return Err(format!(
                ".loo word {index} names a position outside the profiles' rows"
            ));
        }
    }
    Ok((bits, ungrouped))
}

/// The entries of the overflow array (of `overflow_len` entries) that a cell with more hits than
/// it holds (`cell[0] > RPS_HITS_PER_CELL`) lists after its first (`cell_hits`), `None` when they
/// are not inside the array.
fn overflow_run(cell: &[i32; 4], overflow_len: usize) -> Option<std::ops::Range<usize>> {
    let start = usize::try_from(cell[2]).ok()? / std::mem::size_of::<i32>();
    let end = start.checked_add(usize::try_from(cell[0]).ok()? - 1)?;
    (end <= overflow_len).then_some(start..end)
}

/// A cell's hits (`cell_hits`) for `check_cells`: whether every entry lies in the rows (`entry - 2
/// < rows_limit` unsigned), and `ungrouped` set when the hits are not in groups of
/// `RPS_GROUP_BUCKETS` buckets in order (the answer of `list_is_grouped`, which a test holds this
/// to). Written without an early exit on a list's values, so that the compiler makes it a vector
/// loop: one compare per hit besides the range test.
#[inline]
fn hits_in_rows_and_groups(
    head: &[i32],
    run: &[i32],
    rows_limit: u32,
    ungrouped: &mut bool,
) -> bool {
    let group = |entry: i32| entry_group(entry, RPS_GROUP_BUCKETS);
    let (mut outside, mut decreasing) = (0u8, 0u8);
    for list in [head, run] {
        if let Some(&first) = list.first() {
            outside |= (entry_q_off(first) >= rows_limit) as u8;
        }
        for pair in list.windows(2) {
            outside |= (entry_q_off(pair[1]) >= rows_limit) as u8;
            decreasing |= (group(pair[1]) < group(pair[0])) as u8;
        }
    }
    if let (Some(&last), Some(&first)) = (head.last(), run.first()) {
        decreasing |= (group(first) < group(last)) as u8;
    }
    *ungrouped |= decreasing != 0;
    outside == 0
}

/// Whether the hits of a cell (`cell_hits`) are in groups of `group_buckets` buckets in
/// non-decreasing order: what `RpsBuckets::fill_group` needs of a table (it makes the hits of one
/// group of buckets at a time from the entries of a cell in turn, so the entries of a group must
/// be a prefix of what is left). A table made by makeprofiledb lists every cell ascending: its
/// lookup appends the hits of the profiles' rows in ascending order
/// (`s_AddPSSMNeighboringWords`, `BlastLookupAddWordHit`) and `x_RPS_DbClose` copies each chain in
/// order. (The groups, not the buckets: inside a group each bucket receives the entries in the
/// cell's order whatever their buckets.)
fn list_is_grouped(head: &[i32], run: &[i32], group_buckets: usize) -> bool {
    let mut previous = 0;
    head.iter().chain(run).all(|&entry| {
        let group = entry_group(entry, group_buckets);
        let ordered = group >= previous;
        previous = group;
        ordered
    })
}

/// The hits of a cell sorted by group of `group_buckets` buckets, each group's hits in the order
/// they had (a stable sort): the hits of one bucket stay in the order of the cell, which is all
/// that NCBI's scan makes of a cell's order (it appends the cell's hits to their buckets), and
/// the sort is idempotent on a grouped list.
fn regroup_cell(hits: &mut [i32], group_buckets: usize) {
    hits.sort_by_key(|&entry| entry_group(entry, group_buckets));
}

/// The cells and overflow array of a table whose cells are not all in groups of `group_buckets`
/// buckets in order, as copies that are, `None` when they are (`list_is_grouped`; the scan's
/// groups are `RPS_GROUP_BUCKETS`, tests read others). The regrouped cells keep their entries'
/// relative order inside each group (`regroup_cell`), so the hits of every bucket stay those
/// NCBI's scan gives it, in its order. A cell of at most `RPS_HITS_PER_CELL` hits is rewritten in
/// place, a longer one gets its first hit in the cell and its run appended to the copy of the
/// overflow array (the cell's offset rewritten; the old run stays where it was, for another cell
/// may share it).
///
/// The copy is the whole overflow array (600 MB for a table of CDD's size, per volume, and again
/// for every window of an rpstblastn run): the file is mapped read-only on every target
/// (`MappedFile`: a read-only mapping on unix and windows, a heap copy elsewhere), so copy-on-write
/// pages would need a private writable mapping on each of them; only a table that makeprofiledb
/// did not write is copied.
pub(crate) fn regroup_cells(
    cells: &[[i32; 4]],
    overflow: &[i32],
    group_buckets: usize,
) -> Result<Option<(Vec<[i32; 4]>, Vec<i32>)>, String> {
    let mut copy: Option<(Vec<[i32; 4]>, Vec<i32>)> = None;
    for (index, cell) in cells.iter().enumerate().take(RPS_BACKBONE_SIZE) {
        if cell[0] < 2 {
            continue;
        }
        let Some((head, run)) = cell_hits(cell, overflow) else {
            continue;
        };
        if list_is_grouped(head, run, group_buckets) {
            continue;
        }
        let mut hits: Vec<i32> = head.iter().chain(run).copied().collect();
        regroup_cell(&mut hits, group_buckets);
        let (cells_copy, overflow_copy) =
            copy.get_or_insert_with(|| (cells.to_vec(), overflow.to_vec()));
        let rewritten = &mut cells_copy[index];
        if cell[0] <= RPS_HITS_PER_CELL {
            rewritten[1..=hits.len()].copy_from_slice(&hits);
        } else {
            rewritten[1] = hits[0];
            rewritten[2] = i32::try_from(overflow_copy.len() * std::mem::size_of::<i32>())
                .map_err(|_| {
                    ".loo overflow array too large to regroup by group of buckets".to_string()
                })?;
            overflow_copy.extend_from_slice(&hits[1..]);
        }
    }
    Ok(copy)
}

/// The most profile files that rpsblast's or rpstblastn's search keeps open, whatever the number
/// of the database's volumes: the `.freq` of composition-based statistics
/// (`RpsVolumeFiles::open_freq`) of the volume that it searches, closed before the next volume's
/// opens. The `.rps` and `.loo` are mapped and the `.aux` read, keeping no descriptor (without
/// composition-based statistics no `.freq` opens, and the one is theirs while they are read).
/// Counted once for the database in the room made before the threads start
/// (`SeqDb::on_demand_files`).
pub(crate) const PROFILE_FILES: usize = 1;

/// The most profile files that deltablast's search of its domain database, of one volume, holds
/// open at one time in the first batch of queries: the `.wcounts` and `.obsr`
/// (`cd_data::CdProfileFiles`), which open once the domain search has closed its `.freq`
/// (`PROFILE_FILES`) and stay open for the next batches.
pub(crate) const DOMAIN_PROFILE_FILES: usize = 2;

/// One volume's `.aux`, `.loo` and `.rps`, checked against the volume's sequences.
pub(crate) struct RpsVolumeFiles {
    pub(crate) aux: RpsAux,
    /// 26 or 28: the alphabet of the `.loo` header, which NCBI's lookup table takes for the row
    /// stride of the `.rps` rows (`RPSLookupTableNew`).
    pub(crate) alphabet: usize,
    loo: MappedFile,
    rps: MappedFile,
    num_profiles: usize,
    /// The byte offset of the backbone in the `.loo` file (`start_of_backbone`).
    backbone_start: usize,
    /// The rows widened to 28 columns, for a 26-column `.rps` (columns 26 and 27 of a row are
    /// the next row's columns 0 and 1, as NCBI's stride-26 rows would read them; 0 for the last
    /// row). No search reads them: NCBI masks the query letters past a 26-letter alphabet to X
    /// (`Blast_MaskUnsupportedAA`, `rps_hooks::rps_search`).
    narrow: Option<Vec<[i32; 28]>>,
    /// The presence bits of the backbone's cells (`lookup->pv`).
    pv: Vec<u64>,
    /// The cells and overflow array with each cell's hits grouped by bucket, when the file's
    /// cells are not (`regroup_cells`; never for a table made by makeprofiledb): `cells` and
    /// `overflow` read them in place of the mapped file's.
    regrouped: Option<(Vec<[i32; 4]>, Vec<i32>)>,
    /// The `.freq` file (frequency ratios) of a set-up that opens it ([`Self::open_freq`]): read
    /// by `pread`, not mapped, so that its pages never count in the resident set (a CDD volume's
    /// is 81 MB; the redo of a search touches almost all of it), with its length in bytes.
    freq: Option<(FreqSource, u64)>,
}

/// The lowest score of a `.rps` file that is searched. The start of a gapped extension adds up 11
/// scores before it compares the sum (`HSP_MAX_WINDOW`), and the extension adds one to a cell of
/// half of `INT4_MIN`: from this score on no such sum overflows. A margin below it: 11 of them must
/// meet. makeprofiledb writes such a score only from a scoremat that holds its scores at a scaling
/// factor of more than 195,225,786 over the size of its lowest score at factor 1 (39 million for the
/// -5 of unconserved positions, 24 million for -8), and a sum of at most `INT4_MAX` then leaves a
/// profile of about 11 to 18 rows; from ratios it makes scores up to a scale of about 600.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3405-3416
pub(crate) const LOWEST_SCORE: i32 = i32::MIN / 11;

/// A little-endian score of the `.rps` file.
fn score_of(cell: &[u8]) -> i32 {
    i32::from_le_bytes([cell[0], cell[1], cell[2], cell[3]])
}

/// The largest score of a row, or 0. `RpsVolumeFiles::profile_score_bounds` spends it on every row of
/// the volume: for a row of 28 scores four lanes take fewer instructions than one maximum of all.
fn row_maximum(row: &[u8]) -> i32 {
    let mut lanes = [0i32; 4];
    let mut groups = row.chunks_exact(16);
    for group in &mut groups {
        for (best, cell) in lanes.iter_mut().zip(group.chunks_exact(4)) {
            *best = (*best).max(score_of(cell));
        }
    }
    let rest = groups.remainder().chunks_exact(4).map(score_of);
    lanes.into_iter().chain(rest).fold(0, i32::max)
}

/// The lowest value, or 0, of each of the 32 places that a 16-bit half can have in a group of 16
/// scores. Not inlined: the caller reads only the upper halves, and a loop compiled for those alone
/// takes about five times the instructions.
#[inline(never)]
fn lowest_halves(groups: &[[u8; 64]]) -> [i16; 32] {
    let mut lanes = [0i16; 32];
    for group in groups {
        for (low, &half) in lanes.iter_mut().zip(group.as_chunks::<2>().0) {
            *low = (*low).min(i16::from_le_bytes(half));
        }
    }
    lanes
}

/// The lowest of `scores` where it lies below `LOWEST_SCORE`. The upper halves of the scores are
/// looked at first, but for the last fewer than 16 scores: only a half as low as the limit's asks for
/// all scores themselves.
fn score_below_limit(scores: &[u8]) -> Option<i32> {
    let (groups, rest) = scores.as_chunks::<64>();
    let halves = lowest_halves(groups);
    let upper = halves.into_iter().skip(1).step_by(2).fold(0, i16::min);
    let mut rest = rest.chunks_exact(4).map(score_of);
    if i32::from(upper) > (LOWEST_SCORE - 1) >> 16 && rest.all(|score| score >= LOWEST_SCORE) {
        return None;
    }
    let lowest = scores.chunks_exact(4).map(score_of).fold(0, i32::min);
    (lowest < LOWEST_SCORE).then_some(lowest)
}

impl RpsVolumeFiles {
    /// rpsblast's `open_for_in_pool` with an `.aux` without a matrix name as a refusal (the tests'
    /// files).
    #[cfg(test)]
    pub(crate) fn open(base: &Path, lengths: &[u32]) -> Result<Self, RpsOpenError> {
        Self::open_for_in_pool(
            base,
            VolumeNamed::AsRecorded,
            lengths,
            "RPSBLAST",
            None,
            None,
            false,
        )
            .map_err(|fault| match fault {
                RpsVolumeFault::Files(error) => error,
                RpsVolumeFault::NoMatrix => RpsOpenError::Refused(
                    "a profile database whose .aux file is not NCBI's text (matrix, gap costs, statistics, scale, then pairs of a length and a K) is not supported by LOSAT's RPSBLAST".to_string(),
                ),
            })
    }

    /// Opens the RPS files of the volume `base` (its path without extension) whose sequence part
    /// holds the profiles' consensus sequences of `lengths` letters (by local ordinal id), running
    /// the `.loo` hit check either across `pool` over the mapped overflow array or through a 1 MiB
    /// sliding file buffer (`buffered_loo_check`) so pages not read by subsequent queries do not
    /// become resident (DELTA-BLAST's single-query iterations on a large domain volume).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:180-188
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:294-306
    /// (The `.rps` file's check, rps_aux.cpp:338-348, is the same.)
    /// `program` is the name in LOSAT's refusals; an `.aux` without a matrix name is
    /// `RpsVolumeFault::NoMatrix`, NCBI's engine error of each query (review A of PS12a, N2).
    /// NCBI's errors of the files name the volume as `named` says. With `freq` (composition-based
    /// statistics) the volume's `.freq` file opens too, named in its error as `freq` says.
    pub(crate) fn open_for_in_pool(
        base: &Path,
        named: VolumeNamed,
        lengths: &[u32],
        program: &str,
        freq: Option<FreqNamed<'_>>,
        pool: Option<&crate::utils::threading::SearchPool<'_>>,
        buffered_loo_check: bool,
    ) -> Result<Self, RpsVolumeFault> {
        Self::open_checking(
            base,
            named,
            lengths,
            program,
            freq,
            true,
            false,
            pool,
            buffered_loo_check,
        )
    }

    /// `open_for` of files that `open_for` has checked in this run (series PR, item PS12s, D6):
    /// NCBI's own errors of the files (a missing file, a magic number) and LOSAT's refusals of
    /// their layout come as there, but the table's hits are not read again (`check_cells`):
    /// only their presence bits are made. `regroup`: `open_for` found the cells not grouped by
    /// groups of buckets (`is_regrouped`), so they are regrouped again.
    pub(crate) fn open_checked(
        base: &Path,
        named: VolumeNamed,
        lengths: &[u32],
        program: &str,
        freq: Option<FreqNamed<'_>>,
        regroup: bool,
    ) -> Result<Self, RpsVolumeFault> {
        Self::open_checking(
            base, named, lengths, program, freq, false, regroup, None, false,
        )
    }

    /// `open_for`, the table's hits checked (`check_cells`) when `check_hits`; the cells regrouped
    /// (`regroup_cells`) when the check finds them not grouped, or when `regroup`.
    fn open_checking(
        base: &Path,
        named: VolumeNamed,
        lengths: &[u32],
        program: &str,
        freq: Option<FreqNamed<'_>>,
        check_hits: bool,
        regroup: bool,
        pool: Option<&crate::utils::threading::SearchPool<'_>>,
        buffered_loo_check: bool,
    ) -> Result<Self, RpsVolumeFault> {
        if cfg!(target_endian = "big") {
            return Err(RpsOpenError::Refused(format!(
                "a profile database (its files are little endian) on a big-endian platform is not supported by LOSAT's {program}"
            ))
            .into());
        }
        // The name of NCBI's errors, made only for an error.
        let shown = || named.path(base);
        let with = |extension: &str| {
            let mut path = base.as_os_str().to_os_string();
            path.push(extension);
            PathBuf::from(path)
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:184
        // opens `.aux` as an input file stream given only its name: the text mode of the platform
        // (on Windows each `\r\n` read as `\n`, and nothing after a Ctrl-Z; elsewhere the file's
        // bytes). Only a stream that does not open is this error: a directory, which opens on
        // Linux and whose read fails, is an `.aux` of no token (`files::read_text_file`).
        let aux_path = with(".aux");
        crate::utils::files_read::note_file(&aux_path);
        let aux_text = crate::ncbi_app::files::read_text_file(aux_path)
            .map_err(|_| RpsOpenError::Ncbi(aux_open_message(&shown())))?;
        let map = |extension: &str| {
            MappedFile::open(&with(extension))
                .map_err(|_| RpsOpenError::Ncbi(mmap_fail_message(&shown(), extension)))
        };
        let magic_error =
            |extension: &str| RpsOpenError::Ncbi(magic_error_message(&shown(), extension, false));
        let too_short = |extension: &str| {
            RpsOpenError::Refused(format!(
                "a profile database whose {extension} file is shorter than its header (NCBI BLAST+ reads past it) is not supported by LOSAT's {program}"
            ))
        };
        // The magic number as NCBI reads it from the mapping (`rps_magic`: an empty file is
        // LOSAT's refusal, a file of 1 to 3 bytes reads zero-padded).
        let magic_of = |file: &MappedFile, extension: &str| {
            let head = file.bytes();
            rps_magic(
                &head[..head.len().min(4)],
                extension,
                program,
                RpsOpenError::Refused,
                || magic_error(extension),
            )
        };
        let loo = map(".loo")?;
        let loo_magic = magic_of(&loo, ".loo")?;
        let rps = map(".rps")?;
        let pssm_magic = magic_of(&rps, ".rps")?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:594-601
        // With composition-based statistics NCBI's set-up maps `.freq` right after `.rps`, before
        // anything uses the `.aux` values or reads the profiles: its error comes before the score
        // block's of an `.aux` without a matrix name and before LOSAT's refusals below.
        let freq = freq
            .map(|freq| Self::open_freq(base, freq, program))
            .transpose()?;
        let refused = |what: &str| {
            RpsOpenError::Refused(format!(
                "a profile database whose {what} is not supported by LOSAT's {program}"
            ))
        };
        // An `.aux` without a matrix name: the files open, and the batch's score blocks fail.
        let aux = parse_aux(&aux_text).map_err(|fault| match fault {
            AuxFault::NoMatrix => RpsVolumeFault::NoMatrix,
            AuxFault::NotText => refused(".aux file is not NCBI's text (matrix, gap costs, statistics, scale, then pairs of a length and a K)").into(),
        })?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:139-149
        if loo_magic != pssm_magic {
            return Err(
                refused(".loo and .rps files are of different alphabets (magic numbers)").into(),
            );
        }
        let alphabet = if loo_magic == RPS_MAGIC_NUM { 26 } else { 28 };
        let num_profiles = rps
            .i32s(4, 1)
            .and_then(|n| usize::try_from(n[0]).ok())
            .ok_or_else(|| too_short(".rps"))?;
        if num_profiles != lengths.len() {
            return Err(refused(&format!(
                ".rps file holds {num_profiles} profiles for {} sequences",
                lengths.len()
            ))
            .into());
        }
        let offsets = rps
            .i32s(8, num_profiles + 1)
            .ok_or_else(|| too_short(".rps"))?;
        // Each profile's rows: its columns and one sentinel row. A profile whose `.psq` letters
        // (the `.pin` length) are more or fewer than its columns opens: NCBI reads its letters
        // only in the traceback, where LOSAT asks each read of them
        // (`algorithm::rps_search::profile`; series PR, item PS10e).
        if offsets[0] != 0 {
            return Err(refused(".rps profiles do not start at row 0").into());
        }
        if let Some(i) = (0..num_profiles).find(|&i| offsets[i + 1] <= offsets[i]) {
            return Err(refused(&format!(
                ".rps profile {i} has no rows, not even its sentinel row (its offsets {} and {} do not ascend)",
                offsets[i],
                offsets[i + 1]
            ))
            .into());
        }
        let num_rows =
            usize::try_from(offsets[num_profiles]).map_err(|_| refused(".rps row count"))?;
        // NCBI reads the rows that the offsets name and nothing after them: bytes after the last
        // row are searched as NCBI searches them (not read).
        let rows_start = 8 + 4 * (num_profiles + 1);
        if rps.len()
            < num_rows
                .checked_mul(alphabet * 4)
                .and_then(|bytes| bytes.checked_add(rows_start))
                .ok_or_else(|| refused(".rps row count"))?
        {
            return Err(refused(
                ".rps file is shorter than its rows (header, offsets, one row per position)",
            )
            .into());
        }
        if aux.karlin_k.len() < num_profiles {
            return Err(refused(&format!(
                ".aux file has {} Karlin-Altschul K values for {num_profiles} profiles",
                aux.karlin_k.len()
            ))
            .into());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:154-160
        let header = loo
            .i32s(0, LOO_HEADER_BYTES / 4)
            .ok_or_else(|| too_short(".loo"))?;
        let backbone_start = usize::try_from(header[8])
            .ok()
            .filter(|&start| start >= LOO_HEADER_BYTES && start % 4 == 0)
            .ok_or_else(|| refused(".loo backbone offset"))?;
        let mut files = Self {
            aux,
            alphabet,
            loo,
            rps,
            num_profiles,
            backbone_start,
            narrow: None,
            pv: vec![0u64; RPS_BACKBONE_SIZE / 64],
            regrouped: None,
            freq: None,
        };
        if files.cells().is_none() || files.overflow().is_none() {
            return Err(refused(".loo file is shorter than its backbone").into());
        }
        let loo_path = (check_hits && buffered_loo_check).then(|| with(".loo"));
        let ungrouped = files
            .check_cells(num_rows, check_hits, pool, loo_path.as_deref())
            .map_err(|what| refused(&what))?;
        if ungrouped || regroup {
            let (cells, overflow) = (
                files.cells().expect("checked above"),
                files.overflow().expect("checked above"),
            );
            files.regrouped =
                regroup_cells(cells, overflow, RPS_GROUP_BUCKETS).map_err(|what| refused(&what))?;
        }
        if alphabet == 26 {
            files.narrow = Some(files.widen_rows(num_rows));
        }
        if let Some((freq, length)) = freq {
            files.take_freq(freq, length, program)?;
        }
        Ok(files)
    }

    /// Opens the volume's `.freq` file (the frequency ratios of the composition-based
    /// statistics), right after the `.rps` file as NCBI does (`open_checking`), with its length
    /// (for `take_freq`). A missing or unreadable file, one that is not a regular file
    /// (`FreqSource::open`) or a wrong magic number (`rps_magic`, of a file of 1 to 3 bytes too)
    /// is NCBI's error (the file's own text is replaced by the message below, which names
    /// `rps_dbname`, as `named` says: `RpsVolumeSetup::with_database`); an empty file, readable
    /// or not, is LOSAT's refusal (`rps_empty_file`: NCBI crashes there).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:594-601
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:485-499
    fn open_freq(
        base: &Path,
        named: FreqNamed<'_>,
        program: &str,
    ) -> Result<(FreqSource, usize), RpsOpenError> {
        let missing = || {
            RpsOpenError::Ncbi(freq_ratios_missing_message(&match named {
                FreqNamed::Database(name) => name.to_vec(),
                FreqNamed::Volume => recorded_volume_path(base),
            }))
        };
        let mut path = base.as_os_str().to_os_string();
        path.push(".freq");
        FreqSource::open_rps(&PathBuf::from(path), ".freq", program, missing, missing)
    }

    /// Keeps the `.freq` file of `length` bytes that `open_freq` opened, after LOSAT's checks of
    /// the other files: a file shorter than the rows that the `.rps` offsets name (NCBI reads past
    /// it) is LOSAT's refusal.
    ///
    /// The rows start after the header and `num_profiles + 1` offsets, with the profile count
    /// of the `.rps` file (`freq_header->start_offsets` plus `num_profiles` plus one,
    /// blast_traceback.c:956-957), and their stride is the `.rps` alphabet.
    fn take_freq(
        &mut self,
        freq: FreqSource,
        length: usize,
        program: &str,
    ) -> Result<(), RpsOpenError> {
        let num_rows = self.offsets()[self.num_profiles] as usize;
        let needed = num_rows
            .checked_mul(self.alphabet * 4)
            .and_then(|bytes| bytes.checked_add(self.rows_start()));
        if needed.is_none_or(|needed| length < needed) {
            return Err(RpsOpenError::Refused(
                format!("a profile database whose .freq file is shorter than its rows (NCBI BLAST+ reads past it) is not supported by LOSAT's {program}"),
            ));
        }
        self.freq = Some((freq, length as u64));
        Ok(())
    }

    /// The sum of the positive maxima of the rows of each profile, and the lowest score of all
    /// where one lies below `LOWEST_SCORE`, read from the `.rps` file through a small buffer (the
    /// mapping would bring the whole file into the resident set). An alignment uses each row of its
    /// profile at most once, so no alignment of the profile scores more than the sum; `None` where
    /// the file cannot be read.
    ///
    /// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h
    /// (`BlastGapAlignStruct::score` is an `Int4`, as the extensions' scores are: a sum above
    /// `INT4_MAX` overflows in C, which is undefined behavior).
    pub(crate) fn profile_score_bounds(&self, base: &Path) -> Option<(Vec<i64>, Option<i32>)> {
        use std::io::{Read, Seek, SeekFrom};
        let mut path = base.as_os_str().to_os_string();
        path.push(".rps");
        let mut file = std::fs::File::open(PathBuf::from(path)).ok()?;
        file.seek(SeekFrom::Start(self.rows_start() as u64)).ok()?;
        let offsets = self.offsets();
        let row_bytes = self.alphabet * 4;
        const ROWS_PER_READ: usize = 8192;
        let mut buffer = vec![0u8; row_bytes * ROWS_PER_READ];
        let num_rows = offsets[self.num_profiles] as usize;
        let mut bounds = vec![0i64; self.num_profiles];
        let mut too_low: Option<i32> = None;
        let (mut profile, mut row) = (0usize, 0usize);
        while row < num_rows {
            let rows = ROWS_PER_READ.min(num_rows - row);
            let scores = &mut buffer[..rows * row_bytes];
            file.read_exact(scores).ok()?;
            too_low = too_low.into_iter().chain(score_below_limit(scores)).min();
            for chunk in scores.chunks_exact(row_bytes) {
                while row >= offsets[profile + 1] as usize {
                    profile += 1;
                }
                bounds[profile] += i64::from(row_maximum(chunk));
                row += 1;
            }
        }
        Some((bounds, too_low))
    }

    /// The frequency ratios of the rows `start..start + count` (28 per row), read from the bytes
    /// that `bytes` holds of them (`freq_ratio_rows`; none without a `.freq` file): each row takes
    /// `alphabet` integers from the `.freq` file at the `.rps` alphabet's stride, divided by
    /// `FREQ_RATIO_SCALE` and padded with 0.0 (a 26-column `.rps` with a 28-column `.freq` reads
    /// rows two integers early, as NCBI does). NCBI reads the rows in the file's mapping: bytes
    /// after the file's end read as the zeros of its last page (`file::mapped_length`; the row
    /// after the rows of a profile whose `.pin` length is above its columns,
    /// `rps_search::profile`), and `None` is returned where a row's bytes lie past that page
    /// (NCBI's read faults).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:985-1006
    /// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_rps.h:83
    pub(crate) fn freq_ratios<'b>(
        &self,
        start: usize,
        count: usize,
        bytes: &'b mut Vec<u8>,
    ) -> std::io::Result<Option<impl ExactSizeIterator<Item = [f64; 28]> + 'b>> {
        let row_bytes = self.alphabet * 4;
        let Some((freq, file_length)) = self.freq.as_ref() else {
            return Ok(Some(freq_ratio_rows(&[], row_bytes)));
        };
        let file_length = *file_length;
        // (`bytes` only grows: a list's rows are not zeroed again for the next one.)
        let wanted = count * row_bytes;
        if bytes.len() < wanted {
            bytes.resize(wanted, 0);
        }
        let bytes = &mut bytes[..wanted];
        let offset = (self.rows_start() + start * row_bytes) as u64;
        let end = offset + wanted as u64;
        if end > super::file::mapped_length(file_length) {
            return Ok(None);
        }
        let in_file = usize::try_from(file_length.saturating_sub(offset))
            .unwrap_or(usize::MAX)
            .min(wanted);
        let (read, zeros) = bytes.split_at_mut(in_file);
        freq.read_at(read, offset)?;
        zeros.fill(0);
        Ok(Some(freq_ratio_rows(bytes, row_bytes)))
    }

    /// Every hit of the table names a position whose word lies in the concatenated rows
    /// (`entry - 2` from 0, `entry` before the last row), every overflow run lies in the
    /// overflow array, no cell holds more hits than a scan can take; the presence bits.
    ///
    /// When `buffered_path` is `None`, walks the mapped `.loo` directly (in parallel across `pool`
    /// when available) so `rpsblast` reuses the faulted pages without extra syscalls or copies.
    /// When `buffered_path` is `Some`, reads the overflow array through a 1 MiB sliding file
    /// buffer (`BufferedOverflow`) so unused `.loo` pages are not faulted into the resident set
    /// (`deltablast`). Both modes share the single per-word validation walk (`check_cell_word`).
    /// Returns whether some cell lists its hits not in groups of buckets in order
    /// (`list_is_grouped`; false when `check_hits` is false).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:162-173
    fn check_cells(
        &mut self,
        num_rows: usize,
        check_hits: bool,
        pool: Option<&crate::utils::threading::SearchPool<'_>>,
        buffered_path: Option<&Path>,
    ) -> Result<bool, String> {
        let cells = self.cells().expect("checked by the caller");
        // `entry >= RPS_WORDSIZE - 1 && entry < num_rows` as one unsigned compare of `entry - 2`
        // (a negative entry wraps above any bound under 2^31 - 2).
        let rows_limit = u32::try_from(num_rows.saturating_sub(RPS_WORDSIZE - 1))
            .unwrap_or(u32::MAX)
            .min(i32::MAX as u32 - 1);
        let words = RPS_BACKBONE_SIZE / 64;
        if let Some(loo_path) = buffered_path.filter(|_| check_hits) {
            if let Ok(Some(source)) = FreqSource::open(loo_path) {
                let overflow_start = self.backbone_start + (RPS_BACKBONE_SIZE + 1) * 16;
                let overflow_len = self.loo.len().saturating_sub(overflow_start) / 4;
                let mut reader = BufferedOverflow::new(source, overflow_start, overflow_len);
                let mut pv = Vec::with_capacity(words);
                let mut ungrouped = false;
                for word in 0..words {
                    let (bits, chunk_ungrouped) =
                        check_cell_word(cells, word, true, rows_limit, &mut reader)?;
                    pv.push(bits);
                    ungrouped |= chunk_ungrouped;
                }
                self.pv = pv;
                return Ok(ungrouped);
            }
        }
        let overflow = self.overflow().expect("checked by the caller");
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if check_hits && pool.is_some_and(|pool| pool.enabled() && pool.threads() > 1) {
            use rayon::prelude::*;
            let results: Vec<Result<(u64, bool), String>> =
                pool.expect("checked above").install(|| {
                    (0..words)
                        .into_par_iter()
                        .map(|word| {
                            let mut source = MappedOverflow(overflow);
                            check_cell_word(cells, word, true, rows_limit, &mut source)
                        })
                        .collect()
                });
            let mut pv = Vec::with_capacity(words);
            let mut ungrouped = false;
            for result in results {
                let (bits, chunk_ungrouped) = result?;
                pv.push(bits);
                ungrouped |= chunk_ungrouped;
            }
            self.pv = pv;
            return Ok(ungrouped);
        }
        let _ = pool;
        let mut source = MappedOverflow(overflow);
        let mut pv = Vec::with_capacity(words);
        let mut ungrouped = false;
        for word in 0..words {
            let (bits, chunk_ungrouped) =
                check_cell_word(cells, word, check_hits, rows_limit, &mut source)?;
            pv.push(bits);
            ungrouped |= chunk_ungrouped;
        }
        self.pv = pv;
        Ok(ungrouped)
    }

    /// Whether the cells are regrouped (`regroup_cells`): the table lists some cell's hits not in
    /// groups of buckets in order.
    pub(crate) fn is_regrouped(&self) -> bool {
        self.regrouped.is_some()
    }

    /// The rows of a 26-column file widened to 28 columns.
    fn widen_rows(&self, num_rows: usize) -> Vec<[i32; 28]> {
        let flat = self
            .rps
            .i32s(self.rows_start(), num_rows * 26)
            .expect("checked by `open`");
        (0..num_rows)
            .map(|i| {
                let mut row = [0i32; 28];
                row[..26].copy_from_slice(&flat[i * 26..i * 26 + 26]);
                if i + 1 < num_rows {
                    row[26..].copy_from_slice(&flat[(i + 1) * 26..(i + 1) * 26 + 2]);
                }
                row
            })
            .collect()
    }

    fn rows_start(&self) -> usize {
        8 + 4 * (self.num_profiles + 1)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190 (cited at
    // `rps_search::RpsRows`)
    /// NCBI's row after the concatenated rows (`rps_pssm[num_pssm_rows]`, a pointer to the bytes
    /// that follow the last row in the mapped `.rps` file, at the row stride of the alphabet) as
    /// each letter reads it: the file's own bytes there, then the zeros of its last memory page
    /// (`file::mapped_length`), `None` for a letter whose four bytes lie past that page (NCBI's
    /// read of them faults, SIGBUS: the file ends on a page boundary). The ungapped extensions
    /// read it where the unit's concatenated length `Lc` is above the rows
    /// (`rps_search::RpsPastRows`).
    pub(crate) fn row_after_rows(&self) -> [Option<i32>; 28] {
        let bytes = self.rps.bytes();
        let mapped = super::file::mapped_length(bytes.len() as u64);
        let num_rows = self.offsets()[self.num_profiles] as usize;
        let start = (self.rows_start() + num_rows * self.alphabet * 4) as u64;
        std::array::from_fn(|letter| {
            let at = start + 4 * letter as u64;
            (at + 4 <= mapped).then(|| {
                let mut word = [0u8; 4];
                for (k, byte) in word.iter_mut().enumerate() {
                    *byte = bytes.get((at as usize) + k).copied().unwrap_or(0);
                }
                i32::from_ne_bytes(word)
            })
        })
    }

    /// The `num_profiles + 1` row offsets of the profiles (`start_offsets`).
    pub(crate) fn offsets(&self) -> &[i32] {
        self.rps
            .i32s(8, self.num_profiles + 1)
            .expect("checked by `open`")
    }

    /// The concatenated rows, 28 columns each (one per consensus letter and one sentinel row
    /// after each profile): the mapped rows of a 28-column file, the widened copy otherwise.
    pub(crate) fn rows(&self) -> &[[i32; 28]] {
        match &self.narrow {
            Some(rows) => rows,
            None => {
                let num_rows = self.offsets()[self.num_profiles] as usize;
                self.rps
                    .rows::<28>(self.rows_start(), num_rows)
                    .expect("checked by `open`")
            }
        }
    }

    /// The `backbone_size + 1` cells of the table.
    pub(crate) fn cells(&self) -> Option<&[[i32; 4]]> {
        if let Some((cells, _)) = &self.regrouped {
            return Some(cells);
        }
        self.loo
            .rows::<4>(self.backbone_start, RPS_BACKBONE_SIZE + 1)
    }

    /// The overflow array: the file after the cells.
    pub(crate) fn overflow(&self) -> Option<&[i32]> {
        if let Some((_, overflow)) = &self.regrouped {
            return Some(overflow);
        }
        let start = self.backbone_start + (RPS_BACKBONE_SIZE + 1) * 16;
        let count = self.loo.len().checked_sub(start)? / 4;
        self.loo.i32s(start, count)
    }

    /// The presence bits of the cells with hits.
    pub(crate) fn pv(&self) -> &[u64] {
        &self.pv
    }
}

/// Shared NCBI error texts of `CBlastRPSInfo` and its file wrappers (`rps_aux.cpp`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:180-188
fn aux_open_message(shown: &[u8]) -> Vec<u8> {
    [b"Cannot open RPS-BLAST auxiliary file: ", shown, b".aux"].concat()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:253-262
fn mmap_fail_message(shown: &[u8], extension: &str) -> Vec<u8> {
    [
        b"Cannot memory map RPS-BLAST database file: ",
        shown,
        extension.as_bytes(),
    ]
    .concat()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:985-1006
/// The frequency-ratio rows of `bytes` (little-endian integers, `row_bytes` a row), each made
/// when it is read: its integers over `FREQ_RATIO_SCALE`, then 0.0 up to column 28.
fn freq_ratio_rows(
    bytes: &[u8],
    row_bytes: usize,
) -> impl ExactSizeIterator<Item = [f64; 28]> + '_ {
    bytes.chunks_exact(row_bytes).map(|row| {
        let mut ratios = [0.0; 28];
        for (ratio, value) in ratios.iter_mut().zip(row.as_chunks::<4>().0) {
            *ratio = f64::from(i32::from_le_bytes(*value)) / 1_000_000_000.0;
        }
        ratios
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:294-301, 341-348, 391-398, 440-447, 489-496
fn magic_error_message(shown: &[u8], extension: &str, freq_ratios: bool) -> Vec<u8> {
    let prefix: &[u8] = if freq_ratios {
        b"RPS BLAST freq ratios file ("
    } else {
        b"RPS BLAST profile file ("
    };
    [
        prefix,
        shown,
        extension.as_bytes(),
        b") is either corrupt or constructed for an incompatible architecture",
    ]
    .concat()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:598-602
fn freq_ratios_missing_message(db_name: &[u8]) -> Vec<u8> {
    [
        db_name,
        b" contains no frequency ratios needed for composition-based statistics.\nPlease disable composition-based statistics when searching against ",
        db_name,
        b".",
    ]
    .concat()
}

const RPS_AUX_CPP: &str = "src/algo/blast/api/rps_aux.cpp";
const BLAST_INVALID: &str = "CBlastException::eInvalid";

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:185-188
const RPS_AUX_OPEN_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 186,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsAuxFile::CRpsAuxFile"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:258-261
const RPS_MMAP_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 259,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsMmappedFile::CRpsMmappedFile"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:297-300
const RPS_LOO_MAGIC_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 298,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsLookupTblFile::CRpsLookupTblFile"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:344-347
const RPS_PSSM_MAGIC_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 345,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsPssmFile::CRpsPssmFile"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:394-397
const RPS_WCOUNTS_MAGIC_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 395,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsFreqsFile::CRpsFreqsFile"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:443-446
const RPS_OBSR_MAGIC_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 444,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsObsrFile::CRpsObsrFile"),
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:492-495
const RPS_FREQ_MAGIC_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 493,
    kind: BLAST_INVALID,
    function: Some("BLAST::ncbi::blast::CRpsFreqRatiosFile::CRpsFreqRatiosFile"),
};

const RPS_INIT_FN: Option<&str> = Some("BLAST::ncbi::blast::CBlastRPSInfo::x_Init");

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:526-529
const RPS_INIT_PATH_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 527,
    kind: BLAST_INVALID,
    function: RPS_INIT_FN,
};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:599-602
const RPS_INIT_FREQ_SITE: ThrowSite = ThrowSite {
    file: RPS_AUX_CPP,
    line: 601,
    kind: BLAST_INVALID,
    function: RPS_INIT_FN,
};

pub(crate) type RpsHeaderResult = Result<RpsProfileHeader, RpsHeaderError>;

/// Which DELTA-BLAST frequency file header `read_cdd_freqs_header` reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CddFreqsKind {
    /// `.freq` (`fFreqRatiosFile`, checked for magic, profile count and offsets).
    Freq,
    /// `.wcounts` (`fFrequenciesFile`, checked for magic, profile count and offsets).
    Wcounts,
    /// `.obsr` (`fObservationsFile`, checked for magic and profile count only).
    Obsr,
}

impl CddFreqsKind {
    pub(crate) fn ext(self) -> &'static str {
        match self {
            CddFreqsKind::Freq => ".freq",
            CddFreqsKind::Wcounts => ".wcounts",
            CddFreqsKind::Obsr => ".obsr",
        }
    }
}

/// The header fields of an RPS / DELTA-BLAST profile file (`.rps`, `.freq`, `.wcounts`, `.obsr`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct RpsProfileHeader {
    pub(crate) magic: i32,
    pub(crate) num_profiles: i32,
    pub(crate) offsets: Vec<i32>,
}

/// Why reading an RPS / DELTA-BLAST file header fails.
#[derive(Debug)]
pub(crate) enum RpsHeaderError {
    /// NCBI's own chained `CBlastException` (`CBlastRPSInfo::x_Init` and its file wrappers).
    Ncbi(NcbiException),
    /// LOSAT's refusal where NCBI crashes (empty file mapped to NULL) or reads past its mapped
    /// 4 KiB page.
    Refused(String),
}

/// Resolves `db_name` as a protein database the way `CBlastRPSInfo::x_Init` calls
/// `CSeqDB::FindVolumePaths`, returning the first volume path bytes.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:521-530
fn resolve_rps_volume(
    db_name: &[u8],
    search_path: &SearchPath,
    program: &str,
) -> Result<Vec<u8>, RpsHeaderError> {
    match SeqDb::volume_and_alias_paths(db_name, SeqType::Protein, search_path) {
        Ok((volumes, _)) => volumes.into_iter().next().ok_or_else(|| {
            RpsHeaderError::Refused(format!(
                "an RPS database whose volume list is empty, which is not supported by LOSAT's {program}"
            ))
        }),
        Err(error) => {
            if let Some(exception) = error.ncbi_exception() {
                return Err(RpsHeaderError::Ncbi(exception.clone()));
            }
            if error.is_seqdb_exception() {
                if let (Some(site), Some(message)) =
                    (error.throw_site(), error.ncbi_request_message())
                {
                    let inner = NcbiException::new(site, message);
                    return Err(RpsHeaderError::Ncbi(
                        inner.rethrow(RPS_INIT_PATH_SITE, "Cannot retrieve path to RPS database"),
                    ));
                }
            }
            Err(RpsHeaderError::Refused(
                crate::algorithm::common::database::losat_reader_error(&error, program),
            ))
        }
    }
}

/// Reads the mapped header of `<volume_path><ext>` as `CRpsMmappedFile` and its subclasses do,
/// zero-filling bytes in the file's last 4 KiB page (`file::mapped_length`), with the magic
/// number of `rps_magic` (an empty file, where NCBI dereferences NULL, is its refusal), and
/// refusing reads past the mapped page.
///
/// `offsets_to_read`: `None` for `.loo` (magic only), `Some(None)` to read the file's own
/// `num_profiles` offsets (`.rps`), or `Some(Some(n))` to read `n` offsets (`.freq`, `.wcounts`,
/// or `0` for `.obsr`).
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:253-499
fn read_mapped_rps_header(
    volume_path: &[u8],
    ext: &str,
    magic_site: ThrowSite,
    freq_ratios: bool,
    offsets_to_read: Option<Option<i32>>,
    program: &str,
) -> RpsHeaderResult {
    use crate::utils::mapped_file::{open_regular_file, RegularFile, RegularFileError};
    use std::io::Read;
    let refused = |msg: String| RpsHeaderError::Refused(msg);
    let mmap_err = |inner: NcbiException| {
        RpsHeaderError::Ncbi(inner.rethrow(RPS_MMAP_SITE, mmap_fail_message(volume_path, ext)))
    };
    if cfg!(target_endian = "big") {
        return Err(refused(format!(
            "a profile database (its files are little endian) on a big-endian platform is not supported by LOSAT's {program}"
        )));
    }
    let full_bytes = [volume_path, ext.as_bytes()].concat();
    let full_path = path_from_bytes(full_bytes.clone());
    let read_err = |source: std::io::Error| {
        refused(format!(
            "{}: read failed ({source}), which is not supported by LOSAT's {program}",
            full_path.display()
        ))
    };
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5938-5946
    // The file as `CMemoryFile` finds it (`utils::mapped_file::open_regular_file`, the rule of the
    // RPS files of `rpsblast`, `rpstblastn`, `deltablast` and `blastdbcheck -cdd_delta`, and of
    // `blastn`'s index volumes): a path that is not a regular file is NCBI's error of a missing
    // file before anything is opened; a file of 0 bytes is not opened, so it has no bytes (the
    // refusal of an empty file, `rps_magic`) whether it may be read or not; any other file is
    // opened.
    let (mut file, file_len): (Box<dyn Read>, u64) = match open_regular_file(&full_path) {
        Ok(RegularFile::Empty) => (Box::new(std::io::empty()), 0),
        Ok(RegularFile::Open(file)) => {
            let len = file
                .metadata()
                .map_err(|source| {
                    refused(format!(
                        "{}: metadata failed ({source}), which is not supported by LOSAT's {program}",
                        full_path.display()
                    ))
                })?
                .len();
            (Box::new(file), len)
        }
        Err(RegularFileError::NotRegular(_)) => {
            return Err(mmap_err(super::memory_file_missing(&full_bytes)));
        }
        Err(RegularFileError::Open(source)) => {
            let reason = source.to_string();
            let error = SeqDbError::Open {
                path: full_path.clone(),
                source,
            };
            return Err(match error.memory_file_exception() {
                Some(inner) => mmap_err(inner),
                None => refused(format!(
                    "{}: cannot be opened ({reason}), which is not supported by LOSAT's {program}",
                    full_path.display()
                )),
            });
        }
    };
    // Read the first 8 bytes (magic + num_profiles), zero-filled inside the first 4 KiB page.
    let head_read = file_len.min(8) as usize;
    let mut head = [0u8; 8];
    file.read_exact(&mut head[..head_read]).map_err(read_err)?;
    // The magic number as every reader of the RPS files reads it (`rps_magic`: an empty file is
    // LOSAT's refusal, a file of 1 to 3 bytes reads zero-padded).
    let magic = rps_magic(&head[..head_read.min(4)], ext, program, refused, || {
        RpsHeaderError::Ncbi(NcbiException::new(
            magic_site,
            magic_error_message(volume_path, ext, freq_ratios),
        ))
    })?;
    let mapped_len = mapped_length(file_len);
    let Some(offset_spec) = offsets_to_read else {
        return Ok(RpsProfileHeader {
            magic,
            num_profiles: 0,
            offsets: Vec::new(),
        });
    };
    let num_profiles = i32::from_le_bytes([head[4], head[5], head[6], head[7]]);
    let offset_count = match offset_spec {
        None => num_profiles.max(0) as usize,
        Some(expected) => expected.max(0) as usize,
    };
    let end_bytes = (offset_count as u64)
        .checked_mul(4)
        .and_then(|bytes| bytes.checked_add(8));
    if end_bytes.is_none_or(|end| end > mapped_len) {
        return Err(refused(format!(
            "a profile database whose {ext} file header passes its mapped 4 KiB page (NCBI reads past its mapping) is not supported by LOSAT's {program}"
        )));
    }
    let mut offsets = Vec::with_capacity(offset_count);
    if offset_count > 0 {
        let want_bytes = offset_count * 4;
        let held_bytes = file_len.saturating_sub(8).min(want_bytes as u64) as usize;
        let mut raw = vec![0u8; want_bytes];
        if held_bytes > 0 {
            file.read_exact(&mut raw[..held_bytes]).map_err(read_err)?;
        }
        for chunk in raw.chunks_exact(4) {
            offsets.push(i32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
        }
    }
    Ok(RpsProfileHeader {
        magic,
        num_profiles,
        offsets,
    })
}

/// Reads the RPS header for `CCddDeltaHeadersTest::x_GetHeader` (`CBlastRPSInfo` with `fRpsBlast`):
/// resolves `db_name` as protein, checks `.aux` opens, checks `.loo` magic, and reads `.rps` magic,
/// `num_profiles`, and `start_offsets[0..num_profiles]`.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:518-575
pub(crate) fn read_cdd_rps_header(
    db_name: &[u8],
    search_path: &SearchPath,
    program: &str,
) -> RpsHeaderResult {
    let volume_path = resolve_rps_volume(db_name, search_path, program)?;
    let aux_path = path_from_bytes([volume_path.as_slice(), b".aux"].concat());
    if std::fs::File::open(&aux_path).is_err() {
        return Err(RpsHeaderError::Ncbi(NcbiException::new(
            RPS_AUX_OPEN_SITE,
            aux_open_message(&volume_path),
        )));
    }
    read_mapped_rps_header(
        &volume_path,
        ".loo",
        RPS_LOO_MAGIC_SITE,
        false,
        None,
        program,
    )?;
    read_mapped_rps_header(
        &volume_path,
        ".rps",
        RPS_PSSM_MAGIC_SITE,
        false,
        Some(None),
        program,
    )
}

/// Reads one DELTA-BLAST frequency file header (`.freq`, `.wcounts`, or `.obsr`) for
/// `CCddDeltaHeadersTest::x_TestFreqs`, checking `expected_profiles` offsets for `.freq` and
/// `.wcounts` and none for `.obsr`.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:576-606
pub(crate) fn read_cdd_freqs_header(
    db_name: &[u8],
    search_path: &SearchPath,
    kind: CddFreqsKind,
    expected_profiles: i32,
    program: &str,
) -> RpsHeaderResult {
    let base_path = resolve_rps_volume(db_name, search_path, program)?;
    let (magic_site, freq_ratios, offsets_to_read) = match kind {
        CddFreqsKind::Freq => (RPS_FREQ_MAGIC_SITE, true, Some(Some(expected_profiles))),
        CddFreqsKind::Wcounts => (RPS_WCOUNTS_MAGIC_SITE, false, Some(Some(expected_profiles))),
        CddFreqsKind::Obsr => (RPS_OBSR_MAGIC_SITE, false, Some(Some(0))),
    };
    let result = read_mapped_rps_header(
        &base_path,
        kind.ext(),
        magic_site,
        freq_ratios,
        offsets_to_read,
        program,
    );
    match (kind, result) {
        (CddFreqsKind::Freq, Err(RpsHeaderError::Ncbi(inner))) => Err(RpsHeaderError::Ncbi(
            inner.rethrow(RPS_INIT_FREQ_SITE, freq_ratios_missing_message(db_name)),
        )),
        (_, other) => other,
    }
}

#[cfg(test)]
#[path = "rps_tests.rs"]
mod tests;
