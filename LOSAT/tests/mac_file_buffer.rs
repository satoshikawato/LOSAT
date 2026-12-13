//! The bytes that NCBI's macOS builds have written to a file through an `std::ofstream` after a
//! number of bytes were inserted into it, with no flush: the one rule by which a test turns NCBI's
//! Linux bytes into what NCBI's code writes on macOS where a run ends with such a stream unflushed
//! (`makeblastdb_closed_pipe.rs`, `makeprofiledb_closed_pipe.rs`) or where its bytes come between
//! the texts on standard error (`tax_report_streams.rs`).
//!
//! NCBI's macOS builds have libc++'s file buffer over an Apple C `FILE` (LOSAT's
//! `NcbiStdio::MacFile`, read from a program that inserts into an `std::ofstream` on GitHub's
//! macOS 15 runners, and from NCBI makeprofiledb 2.17.0's official macOS binaries, line RL4, run
//! 48470506653). libc++'s buffer holds 4,096 bytes, its put area one byte less: the first byte
//! inserted goes alone to the `FILE` (one `fwrite` of 1 byte), then every 4,096 bytes go in one
//! `fwrite` at the insertion of the last of them (a full put area and the byte that overflowed
//! it), however the bytes were inserted. That holds for the libc++ of LLVM 17.0.6 to 21.1.0
//! (`fstream` read at llvmorg-17.0.6, 19.1.7, 20.1.8 and 21.1.0), whose `basic_filebuf` has no
//! `xsputn` of its own, so every insertion goes through the put area; LLVM 22's (libc++ commit
//! c5949f74bf, `ofstream::write`) passes the first insertion, and each one of a put area or more,
//! to the `FILE` in one `fwrite` of its own, which this rule does not model. The `FILE` is fully
//! buffered, its buffer the size of the descriptor's `st_blksize` (Apple's `__smakebuf`: 4,096
//! bytes on a regular file of the runners, 16,384 on a pipe), and Apple's `__sfvwrite` writes it as
//! FreeBSD's stdio does: bytes that overflow what the buffer holds fill it and the full buffer is
//! written; with nothing held, a write of a buffer or more goes out directly in whole buffers;
//! anything else is held. So a file of 4,096-byte blocks holds `4096 * ((n - 1) / 4096)` bytes
//! after `n` bytes, and a pipe of 16,384-byte blocks gets its first bytes, 16,384 of them, at the
//! 16,385th byte.
#![cfg(unix)]

/// libc++'s file buffer (`basic_filebuf`) of NCBI's macOS builds: 4,096 bytes per `fwrite` after
/// the first byte.
const LIBCXX_FILEBUF: usize = 4096;

/// The bytes written to the file after `inserted` bytes went into NCBI's macOS `std::ofstream`
/// of it, whose `st_blksize` is `block`, with no flush (the module's head).
pub(crate) fn written(inserted: usize, block: usize) -> usize {
    assert!(block > 0, "a FILE's buffer has bytes");
    let mut file = File {
        block,
        held: 0,
        written: 0,
    };
    // libc++'s `fwrite`s: the first byte alone, then each full 4,096 bytes.
    if inserted > 0 {
        file.fwrite(1);
        for _ in 0..(inserted - 1) / LIBCXX_FILEBUF {
            file.fwrite(LIBCXX_FILEBUF);
        }
    }
    file.written
}

/// The largest number of bytes that NCBI's macOS `std::ofstream` of a file of `block`-byte
/// blocks holds with nothing written (`written` is 0 up to it, and not after it).
pub(crate) fn kept(block: usize) -> usize {
    let mut n = 0;
    while written(n + 1, block) == 0 {
        n += 1;
    }
    n
}

/// Apple's fully buffered C `FILE` (`__sfvwrite`): its buffer's size, the bytes it holds and the
/// bytes it has written.
struct File {
    block: usize,
    held: usize,
    written: usize,
}

impl File {
    /// One `fwrite` of `len` bytes.
    fn fwrite(&mut self, mut len: usize) {
        while len > 0 {
            let room = self.block - self.held;
            if self.held > 0 && len > room {
                // Fill the buffer and write it.
                self.written += self.block;
                self.held = 0;
                len -= room;
            } else if self.held == 0 && len >= self.block {
                // Write whole buffers directly, the rest held after.
                let direct = len - len % self.block;
                self.written += direct;
                len -= direct;
            } else {
                self.held += len;
                len = 0;
            }
        }
    }
}

/// A file that NCBI's macOS build leaves otherwise than its Linux build where a test's run ends with
/// the file's stream unflushed: the run (a row of the test), the file, the bytes inserted into the
/// file's stream when NCBI ended, the `st_blksize` of the file the hash was made for, and the
/// FNV-1a 64 of NCBI's first `written` bytes of a file of that block.
pub(crate) type MacFile = (&'static str, &'static str, usize, usize, u64);

/// NCBI's size and FNV-1a 64 on this host of the file `name` (at `path`) that the run `row` leaves:
/// `linux` (NCBI's Linux build), or on macOS that of the run's file in `mac`, whose `st_blksize`
/// must write as many bytes as the block its hash was made for (`mac_file_of_block`).
pub(crate) fn ncbi_file_on_this_host(
    mac: &[MacFile],
    row: &str,
    name: &str,
    path: &std::path::Path,
    linux: (u64, u64),
) -> (u64, u64) {
    use std::os::unix::fs::MetadataExt;
    let file = mac
        .iter()
        .find(|&&(mac_row, file, _, _, _)| mac_row == row && file == name);
    match file {
        Some(file) if cfg!(target_os = "macos") => {
            mac_file_of_block(file, std::fs::metadata(path).unwrap().blksize() as usize)
        }
        _ => linux,
    }
}

/// NCBI's size and FNV-1a 64 of the macOS file `file` on a file of `block`-byte blocks: its first
/// `written` bytes, whose hash is known for every block that writes as many bytes as the block the
/// hash was made for (the same first bytes). A block that writes another number of bytes has no
/// known hash, so the test stops there and names both blocks.
fn mac_file_of_block(file: &MacFile, block: usize) -> (u64, u64) {
    let &(row, name, inserted, hashed, hash) = file;
    let (size, known) = (written(inserted, block), written(inserted, hashed));
    assert_eq!(
        size, known,
        "{row}: {name}: this host's file has {block}-byte blocks (`st_blksize`), on which NCBI's \
         macOS build writes {size} bytes of it, but the hash is of the {known} bytes it writes on \
         {hashed}-byte blocks"
    );
    (size as u64, hash)
}

/// The `st_blksize` of a pipe of this host (Linux 4,096, macOS 16,384).
pub(crate) fn pipe_blksize() -> usize {
    use std::os::unix::fs::MetadataExt;
    let (_reader, writer) = std::io::pipe().expect("make a pipe");
    let file = std::fs::File::from(std::os::fd::OwnedFd::from(writer));
    file.metadata().expect("fstat of a pipe").blksize() as usize
}

#[test]
fn a_file_of_4096_byte_blocks_holds_whole_blocks_behind_the_first_byte() {
    for (inserted, want) in [
        (0, 0),
        (1, 0),
        (4096, 0),
        (4097, 4096),
        (6004, 4096),
        (8193, 8192),
        (8194, 8192),
        (385_025, 385_024),
    ] {
        assert_eq!(written(inserted, 4096), want, "{inserted}");
        assert_eq!(want, 4096 * ((inserted.max(1) - 1) / 4096), "{inserted}");
    }
}

#[test]
fn a_pipe_of_16384_byte_blocks_writes_first_at_the_16385th_byte() {
    assert_eq!(written(16_384, 16_384), 0);
    assert_eq!(written(16_385, 16_384), 16_384);
    assert_eq!(written(32_769, 16_384), 32_768);
    assert_eq!(kept(16_384), 16_384);
    assert_eq!(kept(4096), 4096);
}

#[test]
fn a_mac_file_is_known_for_the_block_its_hash_was_made_for() {
    let file: MacFile = ("row", "d.00.nsq", 6405, 4096, 0x3240_51d0_fcc6_901c);
    assert_eq!(
        mac_file_of_block(&file, 4096),
        (4096, 0x3240_51d0_fcc6_901c)
    );
    // 2,048-byte blocks write the same 4,096 bytes of it (two blocks), so the hash holds there too.
    assert_eq!(
        mac_file_of_block(&file, 2048),
        (4096, 0x3240_51d0_fcc6_901c)
    );
}

#[test]
#[should_panic(
    expected = "row: d.00.nsq: this host's file has 16384-byte blocks (`st_blksize`), on which \
                NCBI's macOS build writes 0 bytes of it, but the hash is of the 4096 bytes it \
                writes on 4096-byte blocks"
)]
fn a_mac_file_of_another_block_names_both_blocks() {
    let file: MacFile = ("row", "d.00.nsq", 6405, 4096, 0x3240_51d0_fcc6_901c);
    mac_file_of_block(&file, 16_384);
}
