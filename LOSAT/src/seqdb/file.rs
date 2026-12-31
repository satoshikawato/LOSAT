//! Positioned reads of one database file.
//!
//! NCBI maps every database file into memory and hands out pointers into the
//! mapping. LOSAT copies the requested byte range with a positioned read
//! instead (no memory mapping), so that the same reader code serves native
//! builds and WebAssembly, and the threads of a search read a file at the same
//! time: `std`'s positioned read, and WASI's `fd_pread` through `rustix`, which
//! `std` gives in no stable form. Only this file differs by platform; it also
//! grows the process's table of open files before a search's threads start
//! (`reserve_descriptors`; deltablast's domain database is prepared while the
//! pool of the search runs, the CLI's too, and its files are in the room of
//! `-db`; blastn's `-filtering_db` repeat database opens before the threads
//! start, and the table holds the larger of its room and the search's own
//! database's).

use std::fs::File;
use std::path::{Path, PathBuf};

use super::SeqDbError;
use crate::utils::files_read::failed;

/// The memory page of NCBI's mapping of a database file: 4 KiB, the page of the oracle platform
/// (Linux x86-64) and the smallest of the systems NCBI BLAST+ runs on. NCBI maps a file whole
/// from offset 0, and the system fills the part of the last page after the end of the file with
/// zeros (POSIX `mmap`), so NCBI reads zero bytes there (`taxdb.btd` past its end). A larger page
/// only gives NCBI more zeros to read past the file, where LOSAT then refuses or reads none.
pub(crate) const MAP_PAGE: u64 = 4096;

/// The bytes that NCBI's mapping of a file of `len` bytes holds (`MAP_PAGE`): whole pages, the
/// part of the last one after the end of the file zeros. The one form of `taxdb.btd` and
/// RPS-BLAST's `.rps` (`rps::RpsVolumeFiles::row_after_rows`).
pub(crate) fn mapped_length(len: u64) -> u64 {
    len.div_ceil(MAP_PAGE).saturating_mul(MAP_PAGE)
}

/// Where `DbFile::read_range_in` puts the bytes it reads.
enum RangeBuffer<'a> {
    /// A new buffer (`read_range`).
    New,
    /// `x_read_range_mapped`'s buffer (pooled via `X_BYTES` from `X_MAPPED_FROM` bytes on
    /// 64-bit glibc; a new buffer otherwise).
    Mapped,
    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): the worker's buffer (`x_read_range_into`).
    Given(&'a mut Vec<u8>),
}

/// One open database file (`.pin`, `.psq`, `.phr`, ... ) read by offset.
#[derive(Debug)]
pub struct DbFile {
    path: PathBuf,
    len: u64,
    /// The file's own number in the process, which names it among a thread's windows
    /// ([`in_order_reads`]).
    id: u64,
    /// Whether a read in OID order takes this file a window at a time ([`in_order_reads`]): a
    /// volume's index, header and sequence files ([`DbFile::read_in_order`]).
    in_order: bool,
    /// Whether reads past the file's end up to its last 4 KiB mapped page (`mapped_length`) read
    /// as zeros, matching POSIX `mmap` of a volume's `.pin`/`.nin`, `.psq`/`.nsq`, and
    /// `.phr`/`.nhr` files (`CSeqDBFileMemMap`, `DbFile::zero_pad_last_page`) and of the files
    /// NCBI maps with `CMemoryFile` (`DbFile::open_memory_file`). Empty files still
    /// have `mapped_length(0) == 0`.
    zero_page: bool,
    file: File,
}

/// The bytes that a read in OID order takes from a file at once ([`in_order_reads`]), and the
/// reads that it serves: those of fewer bytes.
const IN_ORDER_WINDOW: usize = 16 * 1024;

/// The windows that a thread keeps while it reads in OID order ([`in_order_reads`]): one for each
/// place a sequence's reads take (the index file's header and sequence offsets, and a
/// nucleotide's ambiguity offsets; the header file; the sequence file's letters and ambiguity
/// data), with room for a second volume.
const IN_ORDER_WINDOWS: usize = 8;

/// The number of the next file opened ([`DbFile::id`]).
static NEXT_FILE_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);

/// `IN_ORDER_WINDOW` bytes of a file from `start`, which a read in OID order serves its reads
/// from.
struct Window {
    /// The file's number ([`DbFile::id`]); 0 for none.
    file: u64,
    start: u64,
    bytes: Vec<u8>,
    /// When the window last served a read (`InOrder::tick`): the window least recently used is
    /// the one read again.
    used: u64,
}

/// A thread's reads in OID order ([`in_order_reads`]).
struct InOrder {
    /// The guards alive ([`InOrderReads`]).
    depth: u32,
    /// The reads served so far (`Window::used`).
    tick: u64,
    windows: Vec<Window>,
}

thread_local! {
    static IN_ORDER: std::cell::RefCell<InOrder> = const {
        std::cell::RefCell::new(InOrder {
            depth: 0,
            tick: 0,
            windows: Vec::new(),
        })
    };
}

// No NCBI counterpart: NCBI maps a database file whole and reads a sequence through a pointer into
// the mapping, where LOSAT reads each range by position (the module's comment). A reader of one
// sequence after another (`blastdbcmd -entry all`) read every sequence's two index offsets, its
// header and its letters with a system call each: 900,000 reads for 300,000 proteins, 43 % of
// the run's time in the system (line DT, DT1-14).
/// Reads in OID order on this thread until the guard is dropped: a read of fewer than
/// `IN_ORDER_WINDOW` bytes of a file opened [`DbFile::read_in_order`] is served from the
/// `IN_ORDER_WINDOW` bytes of the file that one read took from where a read last missed,
/// `IN_ORDER_WINDOWS` windows kept (as `MADV_SEQUENTIAL` asks of a mapping). The bytes and the
/// errors of every read are those of the file: a range is checked as before, and a window that
/// cannot be read leaves the read to the file. Other files (the taxonomy's, the lookups', a
/// column's), whose reads come in no order, are read as before. The windows are dropped with the
/// last guard.
pub fn in_order_reads() -> InOrderReads {
    IN_ORDER.with_borrow_mut(|reads| reads.depth += 1);
    InOrderReads {
        _thread: std::marker::PhantomData,
    }
}

/// The guard of [`in_order_reads`], kept on the thread that took it.
#[must_use = "the reads are in OID order only while the guard lives"]
pub struct InOrderReads {
    _thread: std::marker::PhantomData<*const ()>,
}

impl Drop for InOrderReads {
    fn drop(&mut self) {
        IN_ORDER.with_borrow_mut(|reads| {
            reads.depth -= 1;
            if reads.depth == 0 {
                reads.windows = Vec::new();
            }
        });
    }
}

impl DbFile {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:93-105
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5932-5946
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:709-720
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5600-5656
    // NCBI first asks whether the file exists (`GetFileSizeL`: `stat`
    // succeeds and names a regular file, cited at `alias::exists`) and gives
    // "not found" otherwise; it then opens the file to map it, and an `open`
    // that fails is its memory-mapping error. LOSAT takes the same two steps
    // with a plain `open` in place of the mapping. NCBI maps the whole file
    // there, and a mapping that fails is an error of that place too: LOSAT
    // reads the first byte of a file that is not empty (`opened`), so a file
    // whose bytes the system does not give fails where NCBI's fails (line WQA
    // D18, 2026-11-21).
    /// Opens `path` for reading. A path that is no regular file is NCBI's
    /// "Error: File (...) not found."; a regular file that cannot be opened is
    /// [`SeqDbError::Open`], one whose first byte cannot be read
    /// [`SeqDbError::Map`].
    pub fn open(path: &Path) -> Result<Self, SeqDbError> {
        if !super::alias::exists(path) {
            return Err(SeqDbError::NotFound(
                [
                    b"Error: File (".as_slice(),
                    &crate::utils::os_bytes::path_bytes(path),
                    b") not found.",
                ]
                .concat(),
            ));
        }
        Self::open_existing(path)
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5756
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:537-538
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:631-632
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:714-715
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:739-740
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:890-892
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1238
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1451-1459
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1484-1487
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqidlist_reader.cpp:58-108
    // NCBI maps the lookup files of a version 5 database (`.pos`/`.nos`, `.pot`/`.not`,
    // `.pto`/`.nto`) and a seqid list file with `CMemoryFile` itself, outside the reader's atlas,
    // so `CMemoryFile`'s exception reaches the program as it is: the search programs write
    // `Error: ` and the report and exit with status 255; blastdbcmd writes `Error: [blastdbcmd] `
    // and its message and exits with status 1 where the request's own catch meets it (`-taxids`,
    // `-taxidlist`), and the report with status 255 where its `CATCH_ALL` does (`-tax_info`,
    // `-metadata`). Its constructor first asks for the file's size, which is -1 for a path that
    // is missing or no regular file (`stat`, as `alias::exists`), and throws there (NCBI BLAST+
    // 2.17.0 with a lookup file that is missing or a directory:
    // tests/seqdb/expected/unreadable_files.tsv); it then opens and maps the file (NCBI BLAST+
    // 2.17.0 with a lookup file without read permission, or its `open()` or `mmap()` made to
    // fail, EMFILE included: line WQA D18 probes 5-7, 2026-11-21). The mapping holds the whole
    // file from offset 0, so NCBI's reads of the lookup files (the lists `tax_files` reads), which
    // it does not bound by the file's length, read zeros after its end to the end of its last
    // page, and past the mapping after that, where LOSAT refuses: a lookup file is read so
    // (`DbFile::zero_pad_last_page`; NCBI BLAST+ 2.17.0 with a `.pto`, `.pot` or `.pos` list
    // that runs past the end of the file into its last page:
    // tests/seqdb/expected/unreadable_files.tsv).
    // A seqid list file and an alias's taxid list file (`seqidlist::read_memory_file`) are read to
    // their length: NCBI bounds their text forms by the file's size. A binary seqid list whose
    // header or last id runs past the end of the file, which NCBI reads from the zeros of the last
    // page and past the mapping after that, LOSAT refuses (`seqidlist::read_binary_into`).
    /// Opens `path` as NCBI's `CMemoryFile` maps a file that NCBI maps outside the reader's atlas:
    /// a path that is no regular file is the exception of `CMemoryFileMap`'s constructor
    /// (`seqdb::memory_file_missing`), a file that does not open or whose first byte cannot be read
    /// that of [`SeqDbError::memory_file_exception`], each [`SeqDbError::Ncbi`]; another error is
    /// as [`DbFile::open_existing`] gives it. The file reads zeros after its end to the end of its
    /// last page ([`DbFile::zero_pad_last_page`], [`DbFile::readable_len`]).
    pub(crate) fn open_memory_file(path: &Path) -> Result<Self, SeqDbError> {
        if !super::alias::exists(path) {
            return Err(SeqDbError::Ncbi(super::memory_file_missing(
                &crate::utils::os_bytes::path_bytes(path),
            )));
        }
        Self::open_existing(path)
            .map(Self::zero_pad_last_page)
            .map_err(SeqDbError::into_memory_file_error)
    }

    /// Opens `path`, a file whose caller found it a regular file (`alias::exists`, as
    /// `isam::index_exists` does for both files of an ISAM), for reading: [`DbFile::open`] after
    /// its test, which the file then needs no second time. A file that cannot be opened is
    /// [`SeqDbError::Open`], one whose first byte cannot be read [`SeqDbError::Map`]. The one
    /// opening of a database's file, which records it for a session's call before its first read,
    /// and marks the record where the system refuses the file, there or in a later read
    /// (`utils::files_read`).
    pub(super) fn open_existing(path: &Path) -> Result<Self, SeqDbError> {
        let file = File::open(path).map_err(|source| SeqDbError::Open {
            path: path.to_path_buf(),
            source: failed(source),
        })?;
        let len =
            crate::utils::files_read::metadata_of(path, || file.metadata(), std::fs::Metadata::len)
                .map_err(|source| SeqDbError::Io {
                    path: path.to_path_buf(),
                    source,
                })?;
        #[cfg(all(test, target_os = "linux"))]
        let file = refused_reads::handle(path, file);
        Self::opened(path, file, len)
    }

    /// The file `path` of `len` bytes, open on `file`: the one constructor (`open` through
    /// `open_existing`, and the tests' `with_handle`). It reads the first byte of a file that is
    /// not empty, as NCBI maps the whole file where it opens it; a read that the system refuses
    /// there is [`SeqDbError::Map`], NCBI's failed mapping of the file.
    fn opened(path: &Path, file: File, len: u64) -> Result<Self, SeqDbError> {
        let opened = Self {
            path: path.to_path_buf(),
            len,
            id: NEXT_FILE_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
            in_order: false,
            zero_page: false,
            file,
        };
        if len > 0 {
            opened
                .read_exact_at_impl(&mut [0u8; 1], 0)
                .map_err(|source| SeqDbError::Map {
                    path: path.to_path_buf(),
                    len,
                    source: failed(source),
                })?;
        }
        Ok(opened)
    }

    /// The file `path` of `len` bytes open on the handle `file`, through the constructor of
    /// `open` (the tests: a handle whose reads the system refuses, a directory's).
    #[cfg(all(test, target_os = "linux"))]
    pub(crate) fn with_handle(path: &Path, file: File, len: u64) -> Result<Self, SeqDbError> {
        Self::opened(path, file, len)
    }

    /// The file, read a window at a time where its reads are in OID order ([`in_order_reads`]):
    /// a volume's index, header and sequence files.
    pub(crate) fn read_in_order(mut self) -> Self {
        self.in_order = true;
        self
    }

    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:123-134
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1839
    /// Enables POSIX `mmap` last-page zero reads up to [`mapped_length`] for a volume's index,
    /// sequence, and header files and for the files NCBI maps whole with `CMemoryFile`
    /// ([`DbFile::open_memory_file`]) (not for `CSeqDBRawFile::GetFileDataPtr` callers such as
    /// columns or OID lists, which assert that the read end does not pass the file length).
    pub(crate) fn zero_pad_last_page(mut self) -> Self {
        self.zero_page = true;
        self
    }

    /// The readable byte limit of this file: `mapped_length(self.len)` when
    /// [`DbFile::zero_pad_last_page`] is enabled, otherwise `self.len`.
    pub(crate) fn readable_len(&self) -> u64 {
        if self.zero_page {
            mapped_length(self.len)
        } else {
            self.len
        }
    }

    /// Path this file was opened with.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// File length in bytes at the time it was opened.
    pub fn len(&self) -> u64 {
        self.len
    }

    /// Whether the file held no bytes when it was opened.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1802-1817
    // NCBI returns a pointer at `offset` of the mapped file; LOSAT fills `buf`
    // from the same offset. A range that passes the end of the file, which
    // NCBI would read past its mapping, is an explicit format error. A read
    // that the system refuses here, after the file's first byte was read where
    // it was opened, is where NCBI reads mapped bytes that the system no
    // longer gives and ends by SIGBUS: LOSAT's own error,
    // [`SeqDbError::Read`] ("cannot be read"; line WQA D18, 2026-11-21).
    /// Fills `buf` with the bytes at `offset`.
    pub fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        let end = offset.checked_add(buf.len() as u64);
        if end.is_none_or(|end| end > self.len) {
            if self.zero_page && end.is_some_and(|end| end <= mapped_length(self.len)) {
                return self.read_exact_at_zero_page(buf, offset);
            }
            return Err(SeqDbError::Format {
                path: self.path.clone(),
                message: format!(
                    "byte range {}..{} passes the end of the file ({} bytes)",
                    offset,
                    offset.saturating_add(buf.len() as u64),
                    self.len
                ),
            });
        }
        if self.in_order
            && !buf.is_empty()
            && buf.len() < IN_ORDER_WINDOW
            && self.read_from_window(buf, offset)
        {
            return Ok(());
        }
        self.read_exact_at_impl(buf, offset)
            .map_err(|source| SeqDbError::Read {
                path: self.path.clone(),
                source: failed(source),
            })
    }

    /// Cold path for [`DbFile::read_exact_at`] when a range crosses `self.len` but stays within
    /// `mapped_length(self.len)`: reads the held prefix from the file and zero-fills the tail of
    /// the last 4 KiB page.
    #[cold]
    #[inline(never)]
    fn read_exact_at_zero_page(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        let held = self.len.saturating_sub(offset).min(buf.len() as u64) as usize;
        if held > 0 {
            self.read_exact_at_impl(&mut buf[..held], offset)
                .map_err(|source| SeqDbError::Read {
                    path: self.path.clone(),
                    source: failed(source),
                })?;
        }
        buf[held..].fill(0);
        Ok(())
    }

    /// Fills `buf` with the bytes at `offset` (inside the file) from a window of this thread's
    /// reads in OID order ([`in_order_reads`]), the window read first where none holds them;
    /// false where the thread does not read in order or the window cannot be read.
    fn read_from_window(&self, buf: &mut [u8], offset: u64) -> bool {
        IN_ORDER.with_borrow_mut(|reads| {
            if reads.depth == 0 {
                return false;
            }
            reads.tick += 1;
            let end = offset + buf.len() as u64;
            let held = reads.windows.iter().position(|window| {
                window.file == self.id
                    && window.start <= offset
                    && end <= window.start + window.bytes.len() as u64
            });
            let at = match held {
                Some(at) => at,
                None => {
                    let at = if reads.windows.len() < IN_ORDER_WINDOWS {
                        reads.windows.push(Window {
                            file: 0,
                            start: 0,
                            bytes: Vec::new(),
                            used: 0,
                        });
                        reads.windows.len() - 1
                    } else {
                        let least = reads.windows.iter().enumerate().min_by_key(|(_, w)| w.used);
                        least.map_or(0, |(at, _)| at)
                    };
                    let window = &mut reads.windows[at];
                    // `end` is inside the file (`read_exact_at`), so the window holds the read.
                    let len = (self.len - offset).min(IN_ORDER_WINDOW as u64) as usize;
                    window.file = 0;
                    window.bytes.resize(len, 0);
                    if self.read_exact_at_impl(&mut window.bytes, offset).is_err() {
                        return false;
                    }
                    window.file = self.id;
                    window.start = offset;
                    at
                }
            };
            let window = &mut reads.windows[at];
            window.used = reads.tick;
            let from = (offset - window.start) as usize;
            buf.copy_from_slice(&window.bytes[from..from + buf.len()]);
            true
        })
    }

    /// The bytes of `start..end` as a new buffer.
    pub fn read_range(&self, start: u64, end: u64) -> Result<Vec<u8>, SeqDbError> {
        self.read_range_in(start, end, RangeBuffer::New)
    }

    /// No NCBI counterpart (only where the bytes are kept): `read_range` into a buffer taken from
    /// or sized by `utils::x_mapped::X_BYTES.x_filled` when `x_is_mapped(len)` holds (a mapped
    /// buffer from `X_MAPPED_FROM` bytes on 64-bit glibc, given back with `X_BYTES.give`, zeroed
    /// only past the bytes it already held), and a new buffer (`vec![0u8; len]`) otherwise. Used
    /// by `LOSAT_X_BNMAPPED` and by pooled single-sequence reads (`SeqDb::x_read_sequence_pooled`).
    pub fn x_read_range_mapped(&self, start: u64, end: u64) -> Result<Vec<u8>, SeqDbError> {
        self.read_range_in(start, end, RangeBuffer::Mapped)
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP, LOSAT_X_BNMAPPED): `read_range` into the buffer that a
    /// worker keeps from one read to the next, `kept` (taken, its capacity kept when it holds the
    /// range; a range of 1 MiB or more that it does not hold goes to a buffer of
    /// `utils::x_mapped::X_BYTES` instead and `kept` stays): `x_mapped::X_BYTES.x_filled_kept`.
    /// The buffer goes back with `X_BYTES.x_keep`. No NCBI counterpart: only where the bytes are
    /// kept.
    pub fn x_read_range_into(
        &self,
        start: u64,
        end: u64,
        kept: &mut Vec<u8>,
    ) -> Result<Vec<u8>, SeqDbError> {
        self.read_range_in(start, end, RangeBuffer::Given(kept))
    }

    fn read_range_in(
        &self,
        start: u64,
        end: u64,
        buffer: RangeBuffer<'_>,
    ) -> Result<Vec<u8>, SeqDbError> {
        // Checked before the buffer is allocated: a corrupt offset must not
        // ask for gigabytes.
        let len = self.range_len(start, end)?;
        // A buffer of the pool or of the worker keeps the bytes its last read left in it, and only
        // the bytes past them are zeroed before the read writes them all.
        let mut buf = match buffer {
            RangeBuffer::Mapped if crate::utils::x_mapped::x_is_mapped(len) => {
                crate::utils::x_mapped::X_BYTES.x_filled(len, 0u8)
            }
            RangeBuffer::New | RangeBuffer::Mapped => vec![0u8; len],
            RangeBuffer::Given(kept) => {
                crate::utils::x_mapped::X_BYTES.x_filled_kept(kept, len, 0u8)
            }
        };
        self.read_exact_at(&mut buf, start)?;
        Ok(buf)
    }

    /// No NCBI counterpart (NCBI lends a pointer into its mapping of the file): the bytes of
    /// `start..end` lent to `read`, with `read_range`'s errors in the same order. They are read
    /// into this thread's own buffer, which keeps its room from one read to the next, so that a
    /// reader of one record per sequence (a header, `Volume::with_header_record`) allocates
    /// nothing per record; the thread holds the room of the longest range it was lent. A `read`
    /// that itself reads a range here is lent a buffer of its own.
    pub fn with_range<T>(
        &self,
        start: u64,
        end: u64,
        read: impl FnOnce(&[u8]) -> T,
    ) -> Result<T, SeqDbError> {
        thread_local! {
            static LENT: std::cell::Cell<Vec<u8>> = const { std::cell::Cell::new(Vec::new()) };
        }
        let mut buf = LENT.take();
        let lent = self.range_len(start, end).and_then(|len| {
            buf.clear();
            buf.reserve_exact(len);
            buf.resize(len, 0);
            self.read_exact_at(&mut buf, start)
        });
        let out = lent.map(|()| read(&buf));
        LENT.set(buf);
        out
    }

    /// The checks of `read_range(start, end)` before its buffer
    /// is allocated, with the same errors in the same order, without the read.
    pub fn x_check_range(&self, start: u64, end: u64) -> Result<(), SeqDbError> {
        self.range_len(start, end).map(|_| ())
    }

    /// The length of the range `start..end`, or the error of a range that ends before it
    /// starts, passes the end of the file or does not fit in memory: the checks of every read of
    /// a range (`read_range`, `with_range`, `x_check_range`).
    fn range_len(&self, start: u64, end: u64) -> Result<usize, SeqDbError> {
        if end < start {
            return Err(SeqDbError::Format {
                path: self.path.clone(),
                message: format!("byte range {start}..{end} ends before it starts"),
            });
        }
        if end > self.readable_len() {
            return Err(SeqDbError::Format {
                path: self.path.clone(),
                message: format!(
                    "byte range {start}..{end} passes the end of the file ({} bytes)",
                    self.len
                ),
            });
        }
        usize::try_from(end - start).map_err(|_| SeqDbError::Format {
            path: self.path.clone(),
            message: format!("byte range {start}..{end} does not fit in memory"),
        })
    }

    /// The whole file.
    pub fn read_all(&self) -> Result<Vec<u8>, SeqDbError> {
        self.read_range(0, self.len)
    }

    #[cfg(unix)]
    fn read_exact_at_impl(&self, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
        use std::os::unix::fs::FileExt;
        #[cfg(all(test, target_os = "linux"))]
        failing_ranges::check(&self.path, offset, buf.len())?;
        self.file.read_exact_at(buf, offset)
    }

    #[cfg(not(unix))]
    fn read_exact_at_impl(&self, mut buf: &mut [u8], mut offset: u64) -> std::io::Result<()> {
        while !buf.is_empty() {
            match read_at(&self.file, buf, offset) {
                Ok(0) => {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::UnexpectedEof,
                        "failed to fill whole buffer",
                    ));
                }
                Ok(n) => {
                    buf = &mut buf[n..];
                    offset += n as u64;
                }
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
        }
        Ok(())
    }
}

// No NCBI counterpart: NCBI's threads also open the files of a search at their first use (a
// volume's at its first read, `x_OpenSeqFile`, `x_OpenHdrFile`); this only moves the system's
// growth of the process's table of open files for the files that a search opens whatever its hits,
// at their first use while its threads run (`SeqDb::on_demand_files`), to before the threads
// start.
/// Grows the process's table of open files to hold the next `more` openings from the lowest free
/// descriptor on, before a search's threads start (`SeqDb::reserve_on_demand_files`; those of a
/// library call's run pool also start at the search, after it: `utils::threading::with_run_pool`;
/// deltablast's domain database is prepared while the pool of a search runs, the CLI's too, and
/// the room of `-db` holds its files: `seqdb::DOMAIN_FILES`; blastn's `-filtering_db` repeat
/// database opens before the threads start, `RepeatFilter::open_before_threads`), and leaves no
/// file open. Linux grows a table that threads share only after an RCU grace period (the kernel's
/// `expand_fdtable`): the threads of a search waited ~100 ms at an opening past fd 63.
/// Nothing is reserved past the limit of open files (`RLIMIT_NOFILE`); a failure reserves
/// nothing, and the openings then grow the table as without the call.
#[cfg(unix)]
pub(crate) fn reserve_descriptors(more: usize) {
    use rustix::io::fcntl_dupfd_cloexec;
    use std::os::fd::AsRawFd;
    let Some(above) = more.checked_sub(1).and_then(|n| u64::try_from(n).ok()) else {
        return;
    };
    // The lowest free descriptor, which the next opening takes.
    let Ok(low) = fcntl_dupfd_cloexec(rustix::stdio::stdin(), 0) else {
        return;
    };
    let Ok(first) = u64::try_from(low.as_raw_fd()) else {
        return;
    };
    let limit = rustix::process::getrlimit(rustix::process::Resource::Nofile)
        .current
        .unwrap_or(u64::MAX);
    let Ok(last) = i32::try_from(first.saturating_add(above).min(limit.saturating_sub(1))) else {
        return;
    };
    if last > low.as_raw_fd() {
        // A descriptor at `last` makes the system grow the table to hold it; both close here.
        drop(fcntl_dupfd_cloexec(&low, last));
    }
}

/// No table of open files to grow before a search's threads start.
#[cfg(not(unix))]
pub(crate) fn reserve_descriptors(_more: usize) {}

/// `reserve_descriptors` on Linux, in a child process of its own.
#[cfg(all(test, target_os = "linux"))]
#[path = "file_reserve_tests.rs"]
mod reserve_tests;

/// One positioned read of `file`: the threads of a search read a file at the same time.
#[cfg(windows)]
fn read_at(file: &File, buf: &mut [u8], offset: u64) -> std::io::Result<usize> {
    std::os::windows::fs::FileExt::seek_read(file, buf, offset)
}

/// One positioned read of `file` (WASI's `fd_pread`; `std` has no stable form of it): the threads
/// of a search read a file at the same time. A lock around a seek and a read made them wait for
/// each other in the browser, where a read takes about a millisecond.
#[cfg(target_os = "wasi")]
fn read_at(file: &File, buf: &mut [u8], offset: u64) -> std::io::Result<usize> {
    Ok(rustix::io::pread(file, buf, offset)?)
}

/// A target whose `std` opens no file (`wasm32-unknown-unknown`).
#[cfg(not(any(unix, windows, target_os = "wasi")))]
fn read_at(_: &File, _: &mut [u8], _: u64) -> std::io::Result<usize> {
    Err(std::io::ErrorKind::Unsupported.into())
}

/// The tests' files whose bytes the system does not give: `DbFile::open` of a path listed here
/// reads, in place of the file, through a handle that the test names (a directory's, whose read
/// fails with EISDIR; a file shorter than the listed one, whose read past its end fails), with
/// the listed file's length. A test reaches the reads of `DbFile` through the readers that open
/// the file (`SeqDb::has_parsed_seqids`, `SeqDb::deflines`).
#[cfg(all(test, target_os = "linux"))]
#[path = "file_refused_reads_tests.rs"]
pub(crate) mod refused_reads;

/// The tests' failing byte ranges: a read of `DbFile` that overlaps a range registered for its
/// path fails (`SeqDbError::Read` through `DbFile::read_exact_at`, naming the lowest such range),
/// and the reads of a watched path are counted. Unlike `refused_reads`, which can fail only the
/// bytes past a shorter file's end, it fails a middle range of a file whose later bytes read.
#[cfg(all(test, target_os = "linux"))]
#[path = "file_failing_ranges_tests.rs"]
pub(crate) mod failing_ranges;
