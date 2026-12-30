//! What NCBI BLAST+ 2.17.0's blast_formatter reads of its BLAST archive (`-archive`, a file or
//! `-`) on Windows, for the tests that compare LOSAT with NCBI's bytes frozen on Linux or that need
//! an archive the platform reads: the fixture suites that declare this module, and (through
//! `#[path]`) the unit tests `blast_formatter::archive::archive_tests` and
//! `report::serial::asn_types::damaged_asn_tests`.
//!
//! `-archive` is an input file argument without `fBinary`, so NCBI opens it in text mode, and on
//! Windows `-` is `cin` set to `O_TEXT`. The C runtime's text mode on Windows reads the bytes
//! before the first Ctrl-Z (0x1A), each `\r\n` as `\n` (LOSAT's runtime model: `TextMode` in
//! `src/ncbi_app/files.rs`, probe O of line BDC). In a binary (BER) archive 0x1A is the tag of a
//! `VisibleString`, and the fixtures' archives reach their first one 8 or 14 bytes in, inside the
//! first object: NCBI's reader then ends inside a member of that object, where an end of the input
//! is a serial error, and blast_formatter reports it as `Invalid input format for BLAST Archive.`
//! with exit status 1 and nothing on the standard output. Probe of 2026-12-10 (line RL4, NCBI's
//! official 2.17.0 Linux build, on the text-mode bytes of every binary archive of
//! `tests/blast_formatter/in`: the prefixes `30 80 a0 80 30 80 a0 80` and
//! `30 80 a0 80 30 80 a1 80 a9 80 30 80 a0 80`, 4 and 7 values deep): that refusal for each.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:127-128
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-526
//! NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:579-585
//! NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:695-737
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:796-818
//! NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:599-608
#![allow(
    dead_code,
    clippy::duplicate_mod,
    reason = "each test that declares this module uses a different subset of it, and it is loaded through #[path] by unit tests and suites"
)]

/// NCBI's standard error when it refuses an archive (in NCBI's words: a caller maps them to
/// LOSAT's as it does NCBI's frozen bytes); the standard output is empty.
pub const NCBI_INVALID_ARCHIVE_STDERR: &[u8] =
    b"BLAST query/options error: Invalid input format for BLAST Archive.\nPlease refer to the BLAST+ user manual.\n";

/// NCBI's exit status when it refuses an archive.
pub const NCBI_INVALID_ARCHIVE_STATUS: i32 = 1;

/// The bytes that a stream opened in text mode on Windows reads of a file holding `bytes`: those
/// before the first Ctrl-Z, each `\r\n` read as `\n` (a lone `\r` stays).
pub fn windows_text_mode(bytes: &[u8]) -> Vec<u8> {
    let read = bytes.split(|&byte| byte == 0x1a).next().unwrap_or_default();
    let mut out = Vec::with_capacity(read.len());
    for (at, &byte) in read.iter().enumerate() {
        if !(byte == b'\r' && read.get(at + 1) == Some(&b'\n')) {
            out.push(byte);
        }
    }
    out
}

/// Whether NCBI's blast_formatter built for Windows refuses the archive `archive` because its text
/// mode reads only part of the first object (see the module's text): `false` for an archive the
/// text mode reads whole. Panics for an archive that the text mode changes in another way (a text
/// or XML archive, or an end of the read outside a member of the first object), whose result on
/// Windows nothing here models.
pub fn windows_text_mode_refuses(archive: &[u8]) -> bool {
    let read = windows_text_mode(archive);
    if read == archive {
        return false;
    }
    assert_eq!(
        archive.first(),
        Some(&0x30),
        "an archive other than binary ASN.1 that the text mode changes: its result on Windows is not modeled"
    );
    match first_value_end(&read, 0, 0) {
        Ok(_) => panic!(
            "the text mode keeps the first object of the archive whole: its result on Windows is not modeled"
        ),
        Err(depth) => {
            assert!(
                depth >= 2,
                "the text mode ends the archive outside a member of its first object: not modeled"
            );
            true
        }
    }
}

/// Whether NCBI's blast_formatter, built for the platform this test runs on, refuses `archive`
/// for its text mode (`windows_text_mode_refuses` on Windows; never elsewhere, where the stream
/// reads the file's bytes).
pub fn refused_on_this_platform(archive: &[u8]) -> bool {
    cfg!(windows) && windows_text_mode_refuses(archive)
}

/// The end of the BER value that starts at `at` in `bytes`, nested `depth` values deep; `Err`
/// with the number of values open where `bytes` end first.
fn first_value_end(bytes: &[u8], at: usize, depth: usize) -> Result<usize, usize> {
    let cut = depth + 1;
    let tag = *bytes.get(at).ok_or(cut)?;
    let mut i = at + 1;
    if tag & 0x1f == 0x1f {
        while bytes.get(i).ok_or(cut)? & 0x80 != 0 {
            i += 1;
        }
        i += 1;
    }
    let length = *bytes.get(i).ok_or(cut)?;
    i += 1;
    if length == 0x80 {
        loop {
            if bytes.get(i..i + 2).ok_or(cut)? == [0, 0] {
                return Ok(i + 2);
            }
            i = first_value_end(bytes, i, cut)?;
        }
    }
    let mut size = usize::from(length);
    if length & 0x80 != 0 {
        size = 0;
        for _ in 0..length & 0x7f {
            size = size << 8 | usize::from(*bytes.get(i).ok_or(cut)?);
            i += 1;
        }
    }
    let end = i + size;
    if tag & 0x20 != 0 {
        while i < end {
            i = first_value_end(bytes, i, cut)?;
        }
        return Ok(end);
    }
    if end > bytes.len() {
        return Err(cut);
    }
    Ok(end)
}
