//! Read-only views of whole files, as NCBI's `CMemoryFile` gives them to RPS-BLAST: the
//! profile database's `.loo` and `.rps` files are mapped, never read into the heap, on unix and
//! Windows; other targets (wasm32) read the file into a 4-byte-aligned buffer.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:252-262
//! A path that is not a regular file is refused before it is opened, and a file of 0 bytes is
//! not opened, as NCBI's `CMemoryFile` does ([`open_regular_file`]).
//! A file changed while it is mapped can end the process (SIGBUS), as it can end NCBI's.

use std::io;
use std::path::Path;

/// A whole file, mapped read-only (or read into an aligned buffer where no mapping is used).
/// An empty file has no mapping and no bytes.
pub(crate) struct MappedFile {
    inner: Inner,
}

enum Inner {
    Empty,
    #[cfg(unix)]
    Unix {
        ptr: *mut std::ffi::c_void,
        len: usize,
    },
    #[cfg(windows)]
    Windows {
        view: windows_sys::Win32::System::Memory::MEMORY_MAPPED_VIEW_ADDRESS,
        mapping: windows_sys::Win32::Foundation::HANDLE,
        len: usize,
    },
    #[cfg(not(any(unix, windows)))]
    Heap {
        words: Vec<u32>,
        len: usize,
    },
}

// SAFETY: the mapping is read-only and owned by this value until `Drop`; nothing writes through
// it, so shared references to its bytes may cross threads.
unsafe impl Send for MappedFile {}
// SAFETY: as for `Send`: the bytes are never written while the value lives.
unsafe impl Sync for MappedFile {}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
/// `CFile::GetLength` of `path`: the length that `stat` gives, after symbolic links, of a regular
/// file, and `None` for a path that is not one (a directory, a FIFO, a device), NCBI's -1. The
/// one test of a regular file of the files that NCBI maps (`open_regular_file`) or finds with
/// `CSeqDBAtlas::DoesFileExist` (`seqdb::alias::exists`), inlined so that each costs its `stat`
/// alone; the error of a path that is not a regular file is made only where it is given
/// (`open_regular_file`). The error of a `stat` that fails is its own `io::Error`. In a session's
/// call what it finds is recorded (`files_read`).
#[inline]
pub(crate) fn regular_file_len(path: &Path) -> io::Result<Option<u64>> {
    super::files_read::metadata_of(
        path,
        || std::fs::metadata(path),
        |metadata| metadata.is_file().then_some(metadata.len()),
    )
}

/// A regular file as NCBI's `CMemoryFile` finds it before it maps it ([`open_regular_file`]).
pub(crate) enum RegularFile {
    /// A file of 0 bytes, which NCBI neither opens nor maps (its pointer is null).
    Empty,
    /// A file of more bytes, opened for reading.
    Open(std::fs::File),
}

/// Why [`open_regular_file`] gives no file, in NCBI's two steps: a path that is not a regular
/// file is refused before anything is opened (where `seqdb::rps::read_mapped_rps_header` gives
/// NCBI's error of a missing file), and a regular file of more than 0 bytes may not open (NCBI's
/// error of a file that does not open). Either is its `io::Error` where the step does not matter.
#[derive(Debug)]
pub(crate) enum RegularFileError {
    /// `stat` failed, or the path is not a regular file ([`regular_file_len`]); nothing was opened.
    NotRegular(io::Error),
    /// The regular file did not open.
    Open(io::Error),
}

impl From<RegularFileError> for io::Error {
    fn from(error: RegularFileError) -> Self {
        match error {
            RegularFileError::NotRegular(error) | RegularFileError::Open(error) => error,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5874-5890
/// The file at `path` as NCBI's `CMemoryFile` constructor opens a file that it maps: it first asks
/// for the file's size (`GetFileSize`, which before the file is open is `CFile::GetLength`,
/// [`regular_file_len`]) and refuses to map anything that is not a regular file before it opens
/// anything; a file of 0 bytes it does not open; any other it opens. So a directory, whatever its
/// size (an empty one has 0 bytes on btrfs), and a FIFO, whose `open` would wait for a writer,
/// are errors here as they are for NCBI, and an empty file that cannot be opened is empty. The one
/// rule of the files that NCBI maps and LOSAT maps ([`MappedFile::open`]), reads at offsets
/// (`seqdb::rps::FreqSource`) or reads a header of: the profile database's files of `rpsblast`,
/// `rpstblastn` and `deltablast` (`.loo`, `.rps`, `.freq`, `.wcounts`, `.obsr`) and of
/// `blastdbcheck -cdd_delta` (`seqdb::rps::read_mapped_rps_header`), and the MegaBLAST index
/// volumes of `blastn` (their minimum word size, `mb_index::min_index_word_size`; their map, which
/// `dbindex::IndexVolume::open` makes after it has opened the volume as a stream and read its
/// version, so a volume that does not open fails there first).
pub(crate) fn open_regular_file(path: &Path) -> Result<RegularFile, RegularFileError> {
    match regular_file_len(path) {
        Ok(Some(0)) => Ok(RegularFile::Empty),
        Ok(Some(_)) => std::fs::File::open(path)
            .map(RegularFile::Open)
            .map_err(RegularFileError::Open),
        Ok(None) => Err(RegularFileError::NotRegular(io::Error::new(
            io::ErrorKind::InvalidInput,
            "not a regular file",
        ))),
        Err(error) => Err(RegularFileError::NotRegular(error)),
    }
}

impl MappedFile {
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5786-5808
    /// Maps the file at `path` read-only (its length at the time of the call, which NCBI's `Map`
    /// asks of the open file). A path that is not a regular file is an error before the file is
    /// opened, and a file of 0 bytes is not opened ([`open_regular_file`]).
    pub(crate) fn open(path: &Path) -> io::Result<Self> {
        let RegularFile::Open(file) = open_regular_file(path)? else {
            return Ok(Self {
                inner: Inner::Empty,
            });
        };
        let len = usize::try_from(file.metadata()?.len())
            .map_err(|_| io::Error::new(io::ErrorKind::OutOfMemory, "file too large to map"))?;
        if len == 0 {
            return Ok(Self {
                inner: Inner::Empty,
            });
        }
        Self::map(file, len)
    }

    #[cfg(unix)]
    fn map(file: std::fs::File, len: usize) -> io::Result<Self> {
        use rustix::mm::{mmap, MapFlags, ProtFlags};
        // SAFETY: a new shared read-only mapping of the whole file; no address is requested, so
        // nothing else is replaced. The mapping stays valid after `file` is closed.
        let ptr = unsafe {
            mmap(
                std::ptr::null_mut(),
                len,
                ProtFlags::READ,
                MapFlags::SHARED,
                &file,
                0,
            )
        }?;
        Ok(Self {
            inner: Inner::Unix { ptr, len },
        })
    }

    #[cfg(windows)]
    fn map(file: std::fs::File, len: usize) -> io::Result<Self> {
        use std::os::windows::io::AsRawHandle;
        use windows_sys::Win32::Foundation::CloseHandle;
        use windows_sys::Win32::System::Memory::{
            CreateFileMappingW, MapViewOfFile, FILE_MAP_READ, PAGE_READONLY,
        };
        // SAFETY: `file` is an open handle; a read-only mapping object of its whole length
        // (sizes 0 = the file's), unnamed, with default security.
        let mapping = unsafe {
            CreateFileMappingW(
                file.as_raw_handle() as _,
                std::ptr::null(),
                PAGE_READONLY,
                0,
                0,
                std::ptr::null(),
            )
        };
        if mapping.is_null() {
            return Err(io::Error::last_os_error());
        }
        // SAFETY: `mapping` was just created; a read view of the whole object.
        let view = unsafe { MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0) };
        if view.Value.is_null() {
            let error = io::Error::last_os_error();
            // SAFETY: `mapping` is a handle this function owns and no view of it exists.
            unsafe { CloseHandle(mapping) };
            return Err(error);
        }
        Ok(Self {
            inner: Inner::Windows { view, mapping, len },
        })
    }

    #[cfg(not(any(unix, windows)))]
    fn map(mut file: std::fs::File, len: usize) -> io::Result<Self> {
        use std::io::Read;
        let mut words = vec![0u32; len.div_ceil(4)];
        // SAFETY: the buffer holds `words.len() * 4 >= len` initialized bytes; viewed as bytes
        // (alignment 1) for the read.
        let bytes = unsafe { std::slice::from_raw_parts_mut(words.as_mut_ptr().cast::<u8>(), len) };
        file.read_exact(bytes)?;
        Ok(Self {
            inner: Inner::Heap { words, len },
        })
    }

    /// The file's bytes.
    pub(crate) fn bytes(&self) -> &[u8] {
        match &self.inner {
            Inner::Empty => &[],
            // SAFETY: `ptr` maps `len` readable bytes until `Drop`.
            #[cfg(unix)]
            Inner::Unix { ptr, len } => unsafe {
                std::slice::from_raw_parts(ptr.cast::<u8>(), *len)
            },
            // SAFETY: `view` maps the whole file, `len` readable bytes, until `Drop`.
            #[cfg(windows)]
            Inner::Windows { view, len, .. } => unsafe {
                std::slice::from_raw_parts(view.Value.cast::<u8>(), *len)
            },
            // SAFETY: the buffer holds at least `len` initialized bytes.
            #[cfg(not(any(unix, windows)))]
            Inner::Heap { words, len } => unsafe {
                std::slice::from_raw_parts(words.as_ptr().cast::<u8>(), *len)
            },
        }
    }

    pub(crate) fn populate(&self) {
        if let Inner::Unix { ptr, len } = &self.inner {
            let _ = unsafe { rustix::mm::madvise(*ptr, *len, rustix::mm::Advice::LinuxPopulateRead) };
        }
    }

    /// The file's length in bytes.
    pub(crate) fn len(&self) -> usize {
        self.bytes().len()
    }

    /// `count` native-endian `i32`s from byte `offset`, or `None` when they do not lie in the
    /// file or `offset` is not a multiple of 4 (the start of the bytes is page or word aligned).
    pub(crate) fn i32s(&self, offset: usize, count: usize) -> Option<&[i32]> {
        let end = count.checked_mul(4)?.checked_add(offset)?;
        let bytes = self.bytes().get(offset..end)?;
        if count == 0 {
            return Some(&[]);
        }
        let ptr = bytes.as_ptr();
        if !(ptr as usize).is_multiple_of(std::mem::align_of::<i32>()) {
            return None;
        }
        // SAFETY: `ptr` is aligned for `i32` (checked), and `count * 4` bytes from it lie in the
        // mapping, which lives as long as `self`; every bit pattern is an `i32`.
        Some(unsafe { std::slice::from_raw_parts(ptr.cast::<i32>(), count) })
    }

    /// `count` native-endian `u32`s from byte `offset` (`i32s` as unsigned words).
    pub(crate) fn u32s(&self, offset: usize, count: usize) -> Option<&[u32]> {
        let words = self.i32s(offset, count)?;
        // SAFETY: `u32` has the size and the alignment of `i32`; every bit pattern is a `u32`.
        Some(unsafe { std::slice::from_raw_parts(words.as_ptr().cast::<u32>(), words.len()) })
    }

    /// `count` rows of `N` native-endian `i32`s from byte `offset` (`i32s` as rows).
    pub(crate) fn rows<const N: usize>(&self, offset: usize, count: usize) -> Option<&[[i32; N]]> {
        let flat = self.i32s(offset, count.checked_mul(N)?)?;
        // SAFETY: `[i32; N]` has the size `N * 4` and the alignment of `i32`; `flat` holds
        // `count * N` of them, aligned (checked by `i32s`).
        Some(unsafe { std::slice::from_raw_parts(flat.as_ptr().cast::<[i32; N]>(), count) })
    }
}

impl Drop for MappedFile {
    fn drop(&mut self) {
        match &self.inner {
            Inner::Empty => {}
            #[cfg(unix)]
            Inner::Unix { ptr, len } => {
                // SAFETY: `ptr`/`len` is the mapping made by `map`, unmapped once here; no
                // borrow of its bytes outlives `self`.
                let _ = unsafe { rustix::mm::munmap(*ptr, *len) };
            }
            #[cfg(windows)]
            Inner::Windows { view, mapping, .. } => {
                // SAFETY: the view and the handle are those made by `map`, released once here.
                unsafe {
                    windows_sys::Win32::System::Memory::UnmapViewOfFile(*view);
                    windows_sys::Win32::Foundation::CloseHandle(*mapping);
                }
            }
            #[cfg(not(any(unix, windows)))]
            Inner::Heap { .. } => {}
        }
    }
}

#[cfg(test)]
#[path = "mapped_file_tests.rs"]
mod tests;
