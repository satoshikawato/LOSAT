//! A ZIP archive written as it goes (PKWARE APPNOTE 6.3.10): the outputs of outfmt 13 and 14, a
//! master file and one side file per report, as one file on stream 4 (docs/web/abi_v2.md §5). The
//! entries are stored (method 0, no compression), each with its CRC-32 and sizes in its local
//! header, and the same modification time (1980-01-01 00:00, the first time that MS-DOS dates
//! hold), so that the archive of a run is the same bytes every time. ZIP64 records come only where
//! the classic fields cannot hold a value: 65,535 entries or more, or an offset or the central
//! directory's size of 4 GiB - 1 or more. An entry may carry a comment in its central header
//! (`add_with_comment`): stream 8's archive gives there the option that names each file.

use std::io::{self, Write};

const LOCAL_HEADER: u32 = 0x0403_4b50;
const CENTRAL_HEADER: u32 = 0x0201_4b50;
const END_OF_CENTRAL_DIRECTORY: u32 = 0x0605_4b50;
const ZIP64_END_OF_CENTRAL_DIRECTORY: u32 = 0x0606_4b50;
const ZIP64_END_LOCATOR: u32 = 0x0706_4b50;
/// The version needed to extract a stored entry (2.0), and one with ZIP64 fields (4.5).
const VERSION: u16 = 20;
const VERSION_ZIP64: u16 = 45;
/// 1980-01-01 in the MS-DOS date format (year - 1980, month, day), at 00:00:00.
const DOS_DATE: u16 = (1 << 5) | 1;
const DOS_TIME: u16 = 0;

/// The CRC-32 of ZIP (ISO-HDLC: the reflected polynomial 0xEDB88320).
fn crc32(bytes: &[u8]) -> u32 {
    const TABLE: [u32; 256] = {
        let mut table = [0u32; 256];
        let mut n = 0;
        while n < 256 {
            let mut c = n as u32;
            let mut k = 0;
            while k < 8 {
                c = if c & 1 != 0 {
                    0xEDB8_8320 ^ (c >> 1)
                } else {
                    c >> 1
                };
                k += 1;
            }
            table[n] = c;
            n += 1;
        }
        table
    };
    let mut crc = !0u32;
    for &byte in bytes {
        crc = TABLE[((crc ^ u32::from(byte)) & 0xFF) as usize] ^ (crc >> 8);
    }
    !crc
}

/// An entry written: what its central directory header repeats.
struct Entry {
    name: Vec<u8>,
    crc: u32,
    size: u32,
    offset: u64,
    comment: Vec<u8>,
}

/// A ZIP archive that writes each entry to `out` as it is added and the central directory at
/// `finish`.
pub(crate) struct ZipStream<W: Write> {
    out: W,
    written: u64,
    entries: Vec<Entry>,
}

impl<W: Write> ZipStream<W> {
    pub(crate) fn new(out: W) -> Self {
        Self {
            out,
            written: 0,
            entries: Vec::new(),
        }
    }

    fn put(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.out.write_all(bytes)?;
        self.written += bytes.len() as u64;
        Ok(())
    }

    /// Adds the file `name` with the contents `bytes` (stored). A file of 4 GiB - 1 bytes or more
    /// (a size that needs ZIP64's) is refused: a browser's memory cannot hold one.
    pub(crate) fn add(&mut self, name: &[u8], bytes: &[u8]) -> io::Result<()> {
        self.add_with_comment(name, bytes, b"")
    }

    /// `add`, with the file comment `comment` in the entry's central header (APPNOTE 4.4.18),
    /// which a ZIP reader that does not look for it passes over by its length.
    pub(crate) fn add_with_comment(
        &mut self,
        name: &[u8],
        bytes: &[u8],
        comment: &[u8],
    ) -> io::Result<()> {
        u16::try_from(comment.len())
            .map_err(|_| io::Error::other("a file comment of 64 KiB or more in a ZIP archive"))?;
        let size = u32::try_from(bytes.len())
            .ok()
            .filter(|&size| size != u32::MAX)
            .ok_or_else(|| io::Error::other("a file of 4 GiB or more in a ZIP archive"))?;
        let name_len = u16::try_from(name.len())
            .map_err(|_| io::Error::other("a file name of 64 KiB or more in a ZIP archive"))?;
        let crc = crc32(bytes);
        let offset = self.written;
        let mut header = Vec::with_capacity(30 + name.len());
        header.extend_from_slice(&LOCAL_HEADER.to_le_bytes());
        // The version that its central header gives (ZIP64 for an offset that needs it).
        let version = if offset >= u64::from(u32::MAX) {
            VERSION_ZIP64
        } else {
            VERSION
        };
        header.extend_from_slice(&version.to_le_bytes());
        header.extend_from_slice(&0u16.to_le_bytes()); // flags
        header.extend_from_slice(&0u16.to_le_bytes()); // stored
        header.extend_from_slice(&DOS_TIME.to_le_bytes());
        header.extend_from_slice(&DOS_DATE.to_le_bytes());
        header.extend_from_slice(&crc.to_le_bytes());
        header.extend_from_slice(&size.to_le_bytes()); // compressed
        header.extend_from_slice(&size.to_le_bytes()); // uncompressed
        header.extend_from_slice(&name_len.to_le_bytes());
        header.extend_from_slice(&0u16.to_le_bytes()); // extra field
        header.extend_from_slice(name);
        self.put(&header)?;
        self.put(bytes)?;
        self.entries.push(Entry {
            name: name.to_vec(),
            crc,
            size,
            offset,
            comment: comment.to_vec(),
        });
        Ok(())
    }

    /// Writes the central directory and the end records, and gives back the writer.
    pub(crate) fn finish(mut self) -> io::Result<W> {
        let start = self.written;
        let entries = std::mem::take(&mut self.entries);
        for entry in &entries {
            let zip64 = entry.offset >= u64::from(u32::MAX);
            let mut header = Vec::with_capacity(46 + entry.name.len() + 12 + entry.comment.len());
            header.extend_from_slice(&CENTRAL_HEADER.to_le_bytes());
            let version = if zip64 { VERSION_ZIP64 } else { VERSION };
            header.extend_from_slice(&version.to_le_bytes()); // made by (MS-DOS)
            header.extend_from_slice(&version.to_le_bytes()); // needed
            header.extend_from_slice(&0u16.to_le_bytes()); // flags
            header.extend_from_slice(&0u16.to_le_bytes()); // stored
            header.extend_from_slice(&DOS_TIME.to_le_bytes());
            header.extend_from_slice(&DOS_DATE.to_le_bytes());
            header.extend_from_slice(&entry.crc.to_le_bytes());
            header.extend_from_slice(&entry.size.to_le_bytes());
            header.extend_from_slice(&entry.size.to_le_bytes());
            header.extend_from_slice(&(entry.name.len() as u16).to_le_bytes());
            header.extend_from_slice(&(if zip64 { 12u16 } else { 0 }).to_le_bytes());
            header.extend_from_slice(&(entry.comment.len() as u16).to_le_bytes());
            header.extend_from_slice(&0u16.to_le_bytes()); // disk
            header.extend_from_slice(&0u16.to_le_bytes()); // internal attributes
            header.extend_from_slice(&0u32.to_le_bytes()); // external attributes
            let offset = if zip64 { u32::MAX } else { entry.offset as u32 };
            header.extend_from_slice(&offset.to_le_bytes());
            header.extend_from_slice(&entry.name);
            if zip64 {
                // The ZIP64 extended information: the local header's offset only.
                header.extend_from_slice(&1u16.to_le_bytes());
                header.extend_from_slice(&8u16.to_le_bytes());
                header.extend_from_slice(&entry.offset.to_le_bytes());
            }
            header.extend_from_slice(&entry.comment);
            self.put(&header)?;
        }
        let size = self.written - start;
        let count = entries.len() as u64;
        let zip64 = count >= u64::from(u16::MAX)
            || start >= u64::from(u32::MAX)
            || size >= u64::from(u32::MAX);
        if zip64 {
            let at = self.written;
            let mut record = Vec::with_capacity(56 + 20);
            record.extend_from_slice(&ZIP64_END_OF_CENTRAL_DIRECTORY.to_le_bytes());
            record.extend_from_slice(&44u64.to_le_bytes()); // the size of the rest
            record.extend_from_slice(&VERSION_ZIP64.to_le_bytes());
            record.extend_from_slice(&VERSION_ZIP64.to_le_bytes());
            record.extend_from_slice(&0u32.to_le_bytes()); // this disk
            record.extend_from_slice(&0u32.to_le_bytes()); // the central directory's disk
            record.extend_from_slice(&count.to_le_bytes());
            record.extend_from_slice(&count.to_le_bytes());
            record.extend_from_slice(&size.to_le_bytes());
            record.extend_from_slice(&start.to_le_bytes());
            record.extend_from_slice(&ZIP64_END_LOCATOR.to_le_bytes());
            record.extend_from_slice(&0u32.to_le_bytes()); // the disk of the record
            record.extend_from_slice(&at.to_le_bytes());
            record.extend_from_slice(&1u32.to_le_bytes()); // disks
            self.put(&record)?;
        }
        let small = |value: u64, max: u64| if zip64 { max } else { value };
        let mut end = Vec::with_capacity(22);
        end.extend_from_slice(&END_OF_CENTRAL_DIRECTORY.to_le_bytes());
        end.extend_from_slice(&0u16.to_le_bytes()); // this disk
        end.extend_from_slice(&0u16.to_le_bytes()); // the central directory's disk
        let entries16 = small(count, u64::from(u16::MAX)) as u16;
        end.extend_from_slice(&entries16.to_le_bytes());
        end.extend_from_slice(&entries16.to_le_bytes());
        end.extend_from_slice(&(small(size, u64::from(u32::MAX)) as u32).to_le_bytes());
        end.extend_from_slice(&(small(start, u64::from(u32::MAX)) as u32).to_le_bytes());
        end.extend_from_slice(&0u16.to_le_bytes()); // comment
        self.put(&end)?;
        Ok(self.out)
    }
}

#[cfg(not(target_arch = "wasm32"))]
const EOCD_LEN: usize = 22;
#[cfg(not(target_arch = "wasm32"))]
const ZIP64_LOCATOR_LEN: usize = 20;
#[cfg(not(target_arch = "wasm32"))]
const ZIP64_EOCD_LEN: usize = 56;
#[cfg(not(target_arch = "wasm32"))]
const CENTRAL_HEADER_LEN: usize = 46;
#[cfg(not(target_arch = "wasm32"))]
const LOCAL_HEADER_LEN: usize = 30;

#[cfg(not(target_arch = "wasm32"))]
fn invalid_zip(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

#[cfg(not(target_arch = "wasm32"))]
fn slice_at(archive: &[u8], at: usize, len: usize) -> io::Result<&[u8]> {
    let end = at
        .checked_add(len)
        .ok_or_else(|| invalid_zip("ZIP offset overflow"))?;
    archive
        .get(at..end)
        .ok_or_else(|| invalid_zip("ZIP record extends past archive end"))
}

#[cfg(not(target_arch = "wasm32"))]
fn read_u16(archive: &[u8], at: usize) -> io::Result<u16> {
    let bytes: [u8; 2] = slice_at(archive, at, 2)?.try_into().unwrap();
    Ok(u16::from_le_bytes(bytes))
}

#[cfg(not(target_arch = "wasm32"))]
fn read_u32(archive: &[u8], at: usize) -> io::Result<u32> {
    let bytes: [u8; 4] = slice_at(archive, at, 4)?.try_into().unwrap();
    Ok(u32::from_le_bytes(bytes))
}

#[cfg(not(target_arch = "wasm32"))]
fn read_u64(archive: &[u8], at: usize) -> io::Result<u64> {
    let bytes: [u8; 8] = slice_at(archive, at, 8)?.try_into().unwrap();
    Ok(u64::from_le_bytes(bytes))
}

#[cfg(not(target_arch = "wasm32"))]
fn find_eocd(archive: &[u8]) -> io::Result<usize> {
    let last_possible = archive
        .len()
        .checked_sub(EOCD_LEN)
        .ok_or_else(|| invalid_zip("ZIP archive is shorter than 22 bytes"))?;
    let earliest = last_possible.saturating_sub(usize::from(u16::MAX));
    for end in (earliest..=last_possible).rev() {
        if read_u32(archive, end)? == END_OF_CENTRAL_DIRECTORY {
            let comment_len = usize::from(read_u16(archive, end + 20)?);
            if end + EOCD_LEN + comment_len == archive.len() {
                return Ok(end);
            }
        }
    }
    Err(invalid_zip("missing ZIP end of central directory record"))
}

/// One stored entry of an archive: `(name, bytes)`.
#[cfg(not(target_arch = "wasm32"))]
pub type ZipEntry = (Vec<u8>, Vec<u8>);

/// One stored entry of an archive with its central-header file comment: `(name, bytes, comment)`.
#[cfg(not(target_arch = "wasm32"))]
pub type ZipCommentedEntry = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Checked reader of a stored ZIP archive as `(name, bytes)`, returning an `InvalidData` error on
/// truncated (including `< 22`-byte) or damaged archives instead of underflowing or panicking.
#[cfg(not(target_arch = "wasm32"))]
pub fn try_read(archive: &[u8]) -> io::Result<Vec<ZipEntry>> {
    try_read_with_comments(archive).map(|entries| {
        entries
            .into_iter()
            .map(|(name, bytes, _)| (name, bytes))
            .collect()
    })
}

/// `try_read`, with each entry's file comment.
#[cfg(not(target_arch = "wasm32"))]
pub fn try_read_with_comments(archive: &[u8]) -> io::Result<Vec<ZipCommentedEntry>> {
    let end = find_eocd(archive)?;
    let (mut count, mut start) = (
        u64::from(read_u16(archive, end + 10)?),
        u64::from(read_u32(archive, end + 16)?),
    );
    if count == u64::from(u16::MAX) || start == u64::from(u32::MAX) {
        let locator = end
            .checked_sub(ZIP64_LOCATOR_LEN)
            .ok_or_else(|| invalid_zip("ZIP64 end locator missing before end record"))?;
        if read_u32(archive, locator)? != ZIP64_END_LOCATOR {
            return Err(invalid_zip("invalid ZIP64 end locator signature"));
        }
        let record = usize::try_from(read_u64(archive, locator + 8)?)
            .map_err(|_| invalid_zip("ZIP64 end record offset exceeds address space"))?;
        slice_at(archive, record, ZIP64_EOCD_LEN)?;
        if read_u32(archive, record)? != ZIP64_END_OF_CENTRAL_DIRECTORY {
            return Err(invalid_zip("invalid ZIP64 end record signature"));
        }
        count = read_u64(archive, record + 32)?;
        start = read_u64(archive, record + 48)?;
    }
    let mut at = usize::try_from(start)
        .map_err(|_| invalid_zip("central directory start exceeds address space"))?;
    let entry_count = usize::try_from(count)
        .map_err(|_| invalid_zip("central directory entry count exceeds address space"))?;
    let mut files = Vec::new();
    for _ in 0..entry_count {
        slice_at(archive, at, CENTRAL_HEADER_LEN)?;
        if read_u32(archive, at)? != CENTRAL_HEADER {
            return Err(invalid_zip("invalid central directory header signature"));
        }
        let method = read_u16(archive, at + 10)?;
        if method != 0 {
            return Err(invalid_zip("unsupported non-stored ZIP entry"));
        }
        let crc = read_u32(archive, at + 16)?;
        let compressed_size = read_u32(archive, at + 20)? as usize;
        let size = read_u32(archive, at + 24)? as usize;
        if compressed_size != size {
            return Err(invalid_zip("stored ZIP entry compressed size mismatch"));
        }
        let name_len = usize::from(read_u16(archive, at + 28)?);
        let extra_len = usize::from(read_u16(archive, at + 30)?);
        let comment_len = usize::from(read_u16(archive, at + 32)?);
        let mut offset = u64::from(read_u32(archive, at + 42)?);
        let name_at = at
            .checked_add(CENTRAL_HEADER_LEN)
            .ok_or_else(|| invalid_zip("ZIP central header offset overflow"))?;
        let name = slice_at(archive, name_at, name_len)?.to_vec();
        let extra_at = name_at
            .checked_add(name_len)
            .ok_or_else(|| invalid_zip("ZIP extra field offset overflow"))?;
        let extra = slice_at(archive, extra_at, extra_len)?;
        if offset == u64::from(u32::MAX) {
            if extra.len() < 12 {
                return Err(invalid_zip("truncated ZIP64 extra field"));
            }
            offset = read_u64(extra, 4)?;
        }
        let local = usize::try_from(offset)
            .map_err(|_| invalid_zip("local header offset exceeds address space"))?;
        slice_at(archive, local, LOCAL_HEADER_LEN)?;
        if read_u32(archive, local)? != LOCAL_HEADER {
            return Err(invalid_zip("invalid local file header signature"));
        }
        if read_u32(archive, local + 14)? != crc || read_u32(archive, local + 22)? as usize != size
        {
            return Err(invalid_zip("local header CRC or size mismatch"));
        }
        let local_name_len = usize::from(read_u16(archive, local + 26)?);
        let local_extra_len = usize::from(read_u16(archive, local + 28)?);
        let data = local
            .checked_add(LOCAL_HEADER_LEN)
            .and_then(|pos| pos.checked_add(local_name_len))
            .and_then(|pos| pos.checked_add(local_extra_len))
            .ok_or_else(|| invalid_zip("ZIP local data offset overflow"))?;
        let bytes = slice_at(archive, data, size)?.to_vec();
        if crc32(&bytes) != crc {
            return Err(invalid_zip("ZIP entry CRC-32 mismatch"));
        }
        let comment_at = extra_at
            .checked_add(extra_len)
            .ok_or_else(|| invalid_zip("ZIP comment offset overflow"))?;
        let comment = slice_at(archive, comment_at, comment_len)?.to_vec();
        files.push((name, bytes, comment));
        at = comment_at
            .checked_add(comment_len)
            .ok_or_else(|| invalid_zip("ZIP central directory cursor overflow"))?;
    }
    Ok(files)
}

/// The entries of a stored ZIP archive as (name, bytes), read through its central directory, with
/// every CRC-32 and size checked (the adapter's tests, those of `tests/` too: native builds only,
/// as `emit::EMITTED`).
#[cfg(not(target_arch = "wasm32"))]
pub fn read(archive: &[u8]) -> Vec<ZipEntry> {
    try_read(archive).unwrap_or_else(|error| panic!("invalid ZIP archive: {error}"))
}

/// `read`, with each entry's file comment.
#[cfg(not(target_arch = "wasm32"))]
pub fn read_with_comments(archive: &[u8]) -> Vec<ZipCommentedEntry> {
    try_read_with_comments(archive).unwrap_or_else(|error| panic!("invalid ZIP archive: {error}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc32_is_zips() {
        // The check value of CRC-32/ISO-HDLC, and zlib.crc32(b"") and (b"a").
        assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
        assert_eq!(crc32(b""), 0);
        assert_eq!(crc32(b"a"), 0xE8B7_BE43);
    }

    // An archive of the same files is the same bytes; its entries read back with their names and
    // contents; an empty archive is the end record alone.
    #[test]
    fn entries_read_back_and_the_bytes_are_fixed() {
        let make = || {
            let mut zip = ZipStream::new(Vec::new());
            zip.add(b"r_1.json", b"{\n}\n").unwrap();
            zip.add(b"r_2.json", b"").unwrap();
            zip.add(b"r.json", b"{\"File\": \"r_1.json\"}").unwrap();
            zip.finish().unwrap()
        };
        let archive = make();
        assert_eq!(archive, make());
        assert_eq!(
            read(&archive),
            [
                (b"r_1.json".to_vec(), b"{\n}\n".to_vec()),
                (b"r_2.json".to_vec(), Vec::new()),
                (b"r.json".to_vec(), b"{\"File\": \"r_1.json\"}".to_vec()),
            ]
        );
        assert_eq!(&archive[..4], b"PK\x03\x04");
        let empty = ZipStream::new(Vec::new()).finish().unwrap();
        assert_eq!(empty.len(), 22);
        assert!(read(&empty).is_empty());
    }

    // A file comment goes in the entry's central header only, after its name, and reads back with
    // it; the local header and the bytes are those of an entry without one.
    #[test]
    fn a_comment_is_in_the_central_header() {
        let mut zip = ZipStream::new(Vec::new());
        zip.add_with_comment(b"s.asn", b"strategy", b"export_search_strategy")
            .unwrap();
        zip.add(b"run.log", b"log").unwrap();
        let archive = zip.finish().unwrap();
        assert_eq!(
            read_with_comments(&archive),
            [
                (
                    b"s.asn".to_vec(),
                    b"strategy".to_vec(),
                    b"export_search_strategy".to_vec()
                ),
                (b"run.log".to_vec(), b"log".to_vec(), Vec::new()),
            ]
        );
        let mut plain = ZipStream::new(Vec::new());
        plain.add(b"s.asn", b"strategy").unwrap();
        plain.add(b"run.log", b"log").unwrap();
        let plain = plain.finish().unwrap();
        let local = 2 * 30 + "s.asn".len() + "strategy".len() + "run.log".len() + "log".len();
        assert_eq!(archive[..local], plain[..local]);
        let central = archive.len() - plain.len();
        assert_eq!(central, "export_search_strategy".len());
        let u16_at = |at: usize| u16::from_le_bytes(archive[at..at + 2].try_into().unwrap());
        assert_eq!(u16_at(local + 32), 22);
        assert_eq!(
            &archive[local + 46 + 5..local + 46 + 5 + 22],
            b"export_search_strategy"
        );
    }

    // An entry whose local header starts at 4 GiB - 1 or later has its offset in a ZIP64 extra field
    // of its central header, and the central directory there needs the ZIP64 end records (an
    // archive that starts 16 bytes before that point; only its own bytes are kept).
    #[test]
    fn offsets_of_4_gib_take_zip64_fields() {
        let base = u64::from(u32::MAX) - 16;
        let mut zip = ZipStream {
            out: Vec::new(),
            written: base,
            entries: Vec::new(),
        };
        zip.add(b"a", b"").unwrap(); // at base: 31 bytes
        zip.add(b"b", b"xyz").unwrap(); // at base + 31
        let bytes = zip.finish().unwrap();
        let u16_at = |at: usize| u16::from_le_bytes(bytes[at..at + 2].try_into().unwrap());
        let u32_at = |at: usize| u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
        let u64_at = |at: usize| u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap());
        // The local headers: version 2.0, then 4.5 for the one past the point.
        assert_eq!((u16_at(4), u16_at(31 + 4)), (VERSION, VERSION_ZIP64));
        // The central headers: the first with its offset, the second with 0xFFFFFFFF and the
        // ZIP64 extra field (id 1, 8 bytes, the offset).
        let first = 31 + 34;
        assert_eq!(u32_at(first), CENTRAL_HEADER);
        assert_eq!((u16_at(first + 30), u32_at(first + 42)), (0, (base) as u32));
        let second = first + 46 + 1;
        assert_eq!(u32_at(second), CENTRAL_HEADER);
        assert_eq!(
            (u16_at(second + 6), u16_at(second + 30)),
            (VERSION_ZIP64, 12)
        );
        assert_eq!(u32_at(second + 42), u32::MAX);
        let extra = second + 46 + 1;
        assert_eq!((u16_at(extra), u16_at(extra + 2)), (1, 8));
        assert_eq!(u64_at(extra + 4), base + 31);
        // The ZIP64 end record and its locator, then the end record with 0xFFFFFFFF offsets.
        let record = extra + 12;
        assert_eq!(u32_at(record), ZIP64_END_OF_CENTRAL_DIRECTORY);
        assert_eq!((u64_at(record + 24), u64_at(record + 48)), (2, base + 65));
        let locator = record + 56;
        assert_eq!(u32_at(locator), ZIP64_END_LOCATOR);
        assert_eq!(u64_at(locator + 8), base + record as u64);
        let end = locator + 20;
        assert_eq!(u32_at(end), END_OF_CENTRAL_DIRECTORY);
        assert_eq!((u16_at(end + 10), u32_at(end + 16)), (u16::MAX, u32::MAX));
        assert_eq!(bytes.len(), end + 22);
    }

    // 65,535 entries or more need the ZIP64 end records: the classic count field holds 65,534 at
    // most here (65,535 marks the ZIP64 count).
    #[test]
    fn many_entries_take_the_zip64_end_records() {
        for count in [65_534u32, 65_535, 70_000] {
            let mut zip = ZipStream::new(Vec::new());
            for n in 0..count {
                zip.add(format!("{n}").as_bytes(), &n.to_le_bytes())
                    .unwrap();
            }
            let archive = zip.finish().unwrap();
            let files = read(&archive);
            assert_eq!(files.len(), count as usize);
            assert_eq!(files[count as usize - 1].1, (count - 1).to_le_bytes());
            let zip64 = archive
                .windows(4)
                .rev()
                .take(100)
                .any(|window| window == ZIP64_END_LOCATOR.to_le_bytes());
            assert_eq!(zip64, count >= 65_535, "{count}");
        }
    }

    #[test]
    fn short_and_truncated_archives_return_clean_errors_without_underflow() {
        let empty = ZipStream::new(Vec::new()).finish().unwrap();
        assert_eq!(empty.len(), 22);
        for len in 0..22 {
            let err = try_read(&empty[..len]).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData, "len {len}");
            assert!(
                err.to_string().contains("shorter than 22 bytes"),
                "len {len}: {err}"
            );
            assert!(try_read_with_comments(&vec![0u8; len]).is_err());
        }

        // A 22-byte buffer without the EOCD magic is rejected cleanly.
        assert_eq!(
            try_read(&[0u8; 22]).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        // A 22-byte EOCD record claiming ZIP64 (`count == u16::MAX`) without the 20-byte locator
        // before it returns a clean error instead of underflowing `end - 20`.
        let mut fake_zip64 = empty;
        fake_zip64[10..12].copy_from_slice(&u16::MAX.to_le_bytes());
        let err = try_read_with_comments(&fake_zip64).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("ZIP64 end locator missing"));
    }
}
