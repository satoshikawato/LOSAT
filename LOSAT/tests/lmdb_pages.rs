//! The LMDB files of a database (`.pdb`, `.ptf`, `.ndb`, `.ntf`) on a host whose LMDB pages are
//! not those of NCBI's frozen runs (Linux x86-64, 4096 bytes), as on macOS on Apple silicon (16384
//! bytes): NCBI's programs and LOSAT's write there whole pages of the host's size, and B-trees that
//! fill such pages cannot be read back to NCBI's Linux files. A test then checks such a file for
//! whole pages of the host's size in place of its length and digest (`losat_lmdb_line` against
//! `ncbi_lmdb_line`): `makeprofiledb_fixtures.rs` (PR #1580), `makeblastdb_closed_pipe.rs` and
//! `tool_logfile_closed_pipe.rs`.

/// The page size of the LMDB files of NCBI's frozen runs (Linux x86-64).
pub(crate) const LINUX_PAGE: usize = 4096;

/// Whether `name` is an LMDB data file of a database (`.pdb`, `.ptf`, `.ndb`, `.ntf`).
pub(crate) fn is_lmdb(name: &str) -> bool {
    [".pdb", ".ptf", ".ndb", ".ntf"]
        .iter()
        .any(|extension| name.ends_with(extension))
}

// LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:321,395 (GET_PAGESIZE)
// LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:4400-4402 (the page size of a new file)
/// The page size of the LMDB files that NCBI's programs and LOSAT's write on this host
/// (`writedb::platform::host_page_size`): the operating system's page size, `sysconf` of
/// `_SC_PAGE_SIZE` off Windows (16384 bytes on macOS on Apple silicon), up to 32768; on Windows
/// 4096 bytes.
pub(crate) fn host_lmdb_page() -> usize {
    #[cfg(unix)]
    let os = rustix::param::page_size();
    #[cfg(not(unix))]
    let os = LINUX_PAGE;
    os.min(32768)
}

// LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:1036-1054 (MDB_meta, mm_psize)
// LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:3747 (the meta page records it)
/// The page size that the LMDB file `bytes` records in its first meta page: after the page's
/// header of 16 bytes, the magic number and the version (4 bytes each), the address and the map
/// size (8 each), the `md_pad` of the first `MDB_db`.
pub(crate) fn recorded_page_size(bytes: &[u8]) -> Option<usize> {
    let field = bytes.get(40..44)?;
    Some(u32::from_le_bytes(field.try_into().unwrap()) as usize)
}

/// The line of the LMDB file `name` where LMDB's pages are not Linux's (`host_lmdb_page`): whether
/// the file is made of whole pages of `page` bytes, in place of its length and digest.
fn pages_line(name: &str, whole: bool, page: usize) -> String {
    let made_of = if whole { "whole" } else { "not whole" };
    format!("{name}\tLMDB file of {made_of} pages of {page} bytes\n")
}

/// The line of LOSAT's LMDB file `name` (`bytes`) on a host of other pages than Linux's: whole
/// pages of the size the file records (`recorded_page_size`), which is the host's in NCBI's
/// (`ncbi_lmdb_line`). `None` for another file, on a host of Linux's pages, and for a file
/// shorter than two pages (no environment: the empty file of a refused run, whose line stays
/// exact).
pub(crate) fn losat_lmdb_line(name: &str, bytes: &[u8]) -> Option<String> {
    let host = host_lmdb_page();
    if host == LINUX_PAGE || !is_lmdb(name) || bytes.len() < 2 * host {
        return None;
    }
    let page = recorded_page_size(bytes)?;
    Some(pages_line(name, bytes.len().is_multiple_of(page), page))
}

/// The line of NCBI's LMDB file `name` of `length` bytes (frozen on Linux) on a host of other
/// pages: NCBI's program writes it here in whole pages of the host's size (LMDB's page size,
/// `host_lmdb_page`). `None` as for `losat_lmdb_line`.
pub(crate) fn ncbi_lmdb_line(name: &str, length: u64) -> Option<String> {
    let host = host_lmdb_page();
    if host == LINUX_PAGE || !is_lmdb(name) || length < 2 * LINUX_PAGE as u64 {
        return None;
    }
    Some(pages_line(name, true, host))
}

/// Where LMDB's pages are not Linux's, the check of LOSAT's LMDB file `name` (`bytes`) against
/// NCBI's of `length` bytes frozen on Linux, by whole pages of the host's size in place of the
/// length and digest (`ncbi_lmdb_line` against `losat_lmdb_line`): `Err` of the difference where
/// they differ; `None` where the file keeps its exact check (as for `ncbi_lmdb_line`).
#[cfg(unix)]
pub(crate) fn lmdb_pages_check(
    name: &str,
    length: u64,
    bytes: &[u8],
) -> Option<Result<(), String>> {
    let want = ncbi_lmdb_line(name, length)?;
    let got = losat_lmdb_line(name, bytes).unwrap_or_default();
    Some(if got == want {
        Ok(())
    } else {
        Err(format!("{got:?}, NCBI's {want:?}"))
    })
}
