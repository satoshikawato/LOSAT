//! The header of an index file read from the file's first bytes at once (`Front`): the values and
//! the errors of the header read field by field, in one read where it lies inside those bytes.

use std::cell::Cell;
use std::path::{Path, PathBuf};

use super::*;

/// The index files of the fixtures, each with its sequence type.
fn index_files() -> Vec<(PathBuf, SeqType)> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let mut files: Vec<(PathBuf, SeqType)> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|entry| {
            let path = entry.unwrap().path();
            match path.extension().and_then(|ext| ext.to_str()) {
                Some("pin") => Some((path, SeqType::Protein)),
                Some("nin") => Some((path, SeqType::Nucleotide)),
                _ => None,
            }
        })
        .collect();
    files.sort_by(|a, b| a.0.cmp(&b.0));
    assert!(files.len() >= 10, "fixture index files: {files:?}");
    files
}

/// A protein index file of `version` 4 or 5 whose title holds `title_len` bytes, with one
/// sequence, and the length of its header.
fn index_bytes(version: u32, title_len: usize) -> (Vec<u8>, usize) {
    let mut bytes = Vec::new();
    bytes.extend(version.to_be_bytes());
    bytes.extend(1u32.to_be_bytes());
    if version == 5 {
        bytes.extend(0u32.to_be_bytes());
    }
    bytes.extend((title_len as u32).to_be_bytes());
    bytes.extend((0..title_len).map(|i| b'a' + (i % 26) as u8));
    if version == 5 {
        bytes.extend(5u32.to_be_bytes());
        bytes.extend(b"t.pdb");
    }
    let date = b"Dec 22, 2026  3:00 AM";
    bytes.extend((date.len() as u32).to_be_bytes());
    bytes.extend(date);
    bytes.extend(1u32.to_be_bytes());
    bytes.extend(7u64.to_le_bytes());
    bytes.extend(7u32.to_be_bytes());
    let header = bytes.len();
    for word in [0u32, 30, 1, 9] {
        bytes.extend(word.to_be_bytes());
    }
    (bytes, header)
}

/// The values of the header and where the arrays start, or the error.
fn shown(fixed: Result<Fixed, SeqDbError>) -> String {
    match fixed {
        Ok(fixed) => format!(
            "{} {:?} {:?} {:?} {:?} {} {} {} {:?} {:?}",
            fixed.version,
            fixed.volume_number,
            fixed.title,
            fixed.lmdb_file,
            fixed.date,
            fixed.num_oids,
            fixed.volume_length,
            fixed.max_length,
            fixed.past,
            fixed.layout
        ),
        Err(error) => format!("error: {error:?}"),
    }
}

/// [`shown`] of what `IndexFile::open` read.
fn shown_index(index: Result<IndexFile, SeqDbError>) -> String {
    shown(index.map(|index| Fixed {
        version: index.version,
        volume_number: index.volume_number,
        title: index.title,
        lmdb_file: index.lmdb_file,
        date: index.date,
        num_oids: index.num_oids,
        volume_length: index.volume_length,
        max_length: index.max_length,
        past: index.past,
        layout: index.layout,
    }))
}

/// A source that counts its reads.
struct Counted<S> {
    source: S,
    reads: Cell<usize>,
}

impl<S> Counted<S> {
    fn new(source: S) -> Self {
        Self {
            source,
            reads: Cell::new(0),
        }
    }
}

impl<S: Source> Source for Counted<S> {
    fn len(&self) -> u64 {
        self.source.len()
    }

    fn file_len(&self) -> u64 {
        self.source.file_len()
    }

    fn read_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        self.reads.set(self.reads.get() + 1);
        self.source.read_at(buf, offset)
    }
}

/// A source whose read of any byte from `from` on fails, as the system's read of a file that
/// holds fewer bytes than its length at the opening fails.
struct Refused<S> {
    source: S,
    from: u64,
}

impl<S: Source> Source for Refused<S> {
    fn len(&self) -> u64 {
        self.source.len()
    }

    fn file_len(&self) -> u64 {
        self.source.file_len()
    }

    fn read_at(&self, buf: &mut [u8], offset: u64) -> Result<(), SeqDbError> {
        let file_end = (offset + buf.len() as u64).min(self.source.file_len());
        if file_end > offset && file_end > self.from {
            // Some bytes are written before the read fails.
            buf[0] ^= 0xFF;
            return Err(SeqDbError::Read {
                path: PathBuf::from("refused"),
                source: std::io::ErrorKind::UnexpectedEof.into(),
            });
        }
        self.source.read_at(buf, offset)
    }
}

/// Every header of the fixtures and of the files of [`index_bytes`] whose header lies inside the
/// first bytes is read in one read, with the values and the errors of the reads field by field
/// (the fixtures also as the other sequence type).
#[test]
fn a_header_inside_the_first_bytes_is_read_at_once() {
    let mut files: Vec<(String, Vec<u8>, SeqType)> = Vec::new();
    for (path, seqtype) in index_files() {
        let bytes = std::fs::read(&path).unwrap();
        let other = match seqtype {
            SeqType::Protein => SeqType::Nucleotide,
            SeqType::Nucleotide => SeqType::Protein,
        };
        let name = path.display().to_string();
        files.push((name.clone(), bytes.clone(), seqtype));
        files.push((format!("{name} as {other:?}"), bytes, other));
    }
    for version in [4, 5] {
        for title_len in [0, 1, 100, FRONT_BYTES - 70 - 4] {
            let (bytes, header) = index_bytes(version, title_len);
            assert!(header <= FRONT_BYTES);
            files.push((
                format!("v{version} title {title_len}"),
                bytes,
                SeqType::Protein,
            ));
        }
    }
    for (name, bytes, seqtype) in files {
        let path = Path::new(&name);
        let alone = Counted::new(MappedSlice(&bytes));
        let expected = shown(IndexFile::parse_fixed(&alone, seqtype, path));
        let front = Front::read(Counted::new(MappedSlice(&bytes)));
        assert_eq!(
            shown(IndexFile::parse_fixed(&front, seqtype, path)),
            expected,
            "{name}"
        );
        assert_eq!(front.source.reads.get(), 1, "{name}");
        // Field by field, a header that reads to its end takes nine reads or more.
        if !expected.starts_with("error") {
            assert!(alone.reads.get() >= 9, "{name}: {}", alone.reads.get());
        }
    }
}

/// A header that passes the first bytes, the first page of the file or the file's end (every cut
/// around the end of the first bytes) has the values and the errors of the reads field by field.
#[test]
fn a_header_past_the_first_bytes_reads_alike() {
    let titles = (0..64)
        .chain(FRONT_BYTES - 120..FRONT_BYTES + 40)
        .chain((4000..4200).step_by(7))
        .chain([5000, 8192, 70_000]);
    for version in [4, 5] {
        for title_len in titles.clone() {
            let (bytes, header) = index_bytes(version, title_len);
            let cuts = (FRONT_BYTES - 40..FRONT_BYTES + 40)
                .chain(header.saturating_sub(4)..header + 4)
                .chain([0, 3, 4, 12, 13, bytes.len()])
                .filter(|&cut| cut <= bytes.len());
            for cut in cuts {
                let held = &bytes[..cut];
                let name = format!("v{version} title {title_len} cut at {cut}");
                let path = Path::new(&name);
                let alone = MappedSlice(held);
                let front = Front::read(Counted::new(MappedSlice(held)));
                assert_eq!(
                    shown(IndexFile::parse_fixed(&front, SeqType::Protein, path)),
                    shown(IndexFile::parse_fixed(&alone, SeqType::Protein, path)),
                    "{name}"
                );
                if cut == bytes.len() && header <= FRONT_BYTES {
                    assert_eq!(front.source.reads.get(), 1, "{name}");
                }
            }
        }
    }
}

/// Where the read of the first bytes fails, each field meets the error that it meets read alone
/// (and none of the bytes that the failed read wrote is taken).
#[test]
fn a_failed_read_of_the_first_bytes_leaves_each_field_its_error() {
    let mut files: Vec<(String, Vec<u8>, SeqType)> = index_files()
        .into_iter()
        .map(|(path, seqtype)| {
            (
                path.display().to_string(),
                std::fs::read(&path).unwrap(),
                seqtype,
            )
        })
        .collect();
    for version in [4, 5] {
        for title_len in [0, 30, FRONT_BYTES - 60, FRONT_BYTES + 100] {
            let (bytes, _) = index_bytes(version, title_len);
            files.push((
                format!("v{version} title {title_len}"),
                bytes,
                SeqType::Protein,
            ));
        }
    }
    for (name, bytes, seqtype) in files {
        for from in 0..=bytes.len().min(FRONT_BYTES + 300) as u64 {
            let path = Path::new(&name);
            let alone = Refused {
                source: MappedSlice(&bytes),
                from,
            };
            let front = Front::read(Refused {
                source: MappedSlice(&bytes),
                from,
            });
            assert_eq!(
                shown(IndexFile::parse_fixed(&front, seqtype, path)),
                shown(IndexFile::parse_fixed(&alone, seqtype, path)),
                "{name}, reads fail from byte {from}"
            );
        }
    }
}

/// An index file whose bytes the system does not give from some byte on (a shorter file read in
/// its place) gives at its opening the error of the field that meets them first, as the reads
/// field by field do.
#[cfg(target_os = "linux")]
#[test]
fn an_index_file_whose_read_fails_gives_the_error_of_the_field() {
    let dir = crate::utils::test_dir::TempDir::unique("index-front");
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    for (fixture, seqtype) in [
        ("prot_v4.pin", SeqType::Protein),
        ("nucl_v5.nin", SeqType::Nucleotide),
    ] {
        let path = fixtures.join(fixture);
        let bytes = std::fs::read(&path).unwrap();
        let len = bytes.len() as u64;
        // The opening reads the first byte of the file.
        for cut in 1..=bytes.len().min(200) {
            let short = dir.join(format!("{cut}-{fixture}"));
            std::fs::write(&short, &bytes[..cut]).unwrap();
            let opened = || {
                let handle = std::fs::File::open(&short).unwrap();
                DbFile::with_handle(&path, handle, len).unwrap()
            };
            let file = opened().zero_pad_last_page();
            let expected = shown(IndexFile::parse_fixed(&Mapped(&file), seqtype, &path));
            if cut < 4 {
                assert!(expected.starts_with("error: Read"), "{cut}: {expected}");
            }
            assert_eq!(
                shown_index(IndexFile::open(opened(), seqtype)),
                expected,
                "{fixture} cut at {cut}"
            );
        }
    }
}
