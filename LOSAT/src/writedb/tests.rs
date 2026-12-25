//! Tests of the database writer against databases written by makeblastdb
//! 2.17.0: the fixtures of `LOSAT/tests/seqdb` and the runs recorded in
//! `tests/makeblastdb_app_cases.rs`. The tests run no NCBI program.

use std::path::{Path, PathBuf};

use super::bioseq::{Bioseq, SeqData};
use super::build_db::BuildDatabase;
use super::makeblastdb::{run_with, MakedbArgs};
use super::platform::Platform;
use super::time::LocalTime;
use super::writer::{DbVersion, Indices, WriteDb};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::seqdb::SeqType;
use crate::utils::test_dir::TempDir;

mod makeblastdb_app_cases;
use makeblastdb_app_cases::APP_CASES;
mod makeblastdb_v5_cases;
use makeblastdb_v5_cases::{Expected, V5Case, V5_CASES};
mod makeblastdb_parse_cases;
use makeblastdb_parse_cases::{ParseCase, PARSE_CASES};
mod makeblastdb_fix_cases;
use makeblastdb_fix_cases::{FixCase, FIX_CASES};

/// The platform of every expected file here: makeblastdb 2.17.0 on Linux x86-64. The tests
/// write its files on whatever platform they run on (`Platform`).
pub(super) const LINUX: Platform = Platform::LINUX_X86_64;

/// LOSAT's text of a failed write (`cli::NativeError::write_failure`, exit status 6), the end of a
/// build whose own output failed or met a closed pipe (line RG's RGCUT-1, Owner 2026-12-04
/// Q-RGCUT=A; Q-RGT-PIPE=A).
pub(super) const FAILED_WRITE: &str = "BLAST failed to write output\n";

pub(super) fn seqdb_fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb")
}

/// The path of the database `name` in `dir`, as the text the writer takes.
pub(super) fn base_in(dir: &Path, name: &str) -> String {
    dir.join(name).to_string_lossy().into_owned()
}

/// The creation date stored in an index file of makeblastdb.
pub(super) fn stored_date(index_file: &Path, seqtype: SeqType) -> String {
    let bytes = std::fs::read(index_file).unwrap();
    let index = crate::seqdb::index::IndexFile::parse(&bytes, seqtype, index_file).unwrap();
    let date: Vec<u8> = index.date.iter().copied().take_while(|&b| b != 0).collect();
    String::from_utf8(date).unwrap()
}

/// The local time that `LocalTime::index_date` formats as `date`
/// ("Oct 12, 2026  3:22 PM"), second 0, at the instant of that time in UTC (the seed of
/// `-randomize`: the cases of `-randomize` ran makeblastdb at that instant, in the zone UTC).
pub(super) fn time_of(date: &str) -> LocalTime {
    let months = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    let words: Vec<&str> = date.split_whitespace().collect();
    let [month, day, year, clock, half] = words.as_slice() else {
        panic!("unexpected date {date:?}");
    };
    let (hour, minute) = clock.split_once(':').unwrap();
    let hour12: u32 = hour.parse().unwrap();
    let time = LocalTime {
        year: year.parse().unwrap(),
        month: months.iter().position(|m| m == month).unwrap() as u32 + 1,
        day: day.trim_end_matches(',').parse().unwrap(),
        hour: hour12 % 12 + if *half == "PM" { 12 } else { 0 },
        minute: minute.parse().unwrap(),
        second: 0,
        unix_seconds: 0,
    };
    assert_eq!(time.index_date(), date);
    // The days since 1970-01-01 of the date (Gregorian calendar, years from 1 March).
    let year = i64::from(time.year) - i64::from(time.month <= 2);
    let era = year.div_euclid(400);
    let year_of_era = year - era * 400;
    let day_of_year = (153 * ((i64::from(time.month) + 9) % 12) + 2) / 5 + i64::from(time.day) - 1;
    let day_of_era = year_of_era * 365 + year_of_era / 4 - year_of_era / 100 + day_of_year;
    let days = era * 146_097 + day_of_era - 719_468;
    let unix_seconds = days * 86_400 + i64::from(time.hour) * 3_600 + i64::from(time.minute) * 60;
    let time = LocalTime {
        unix_seconds,
        ..time
    };
    assert_eq!(LocalTime::from_unix_seconds(unix_seconds), time);
    time
}

pub(super) fn files_named(dir: &Path, prefix: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with(prefix))
        .collect();
    names.sort();
    names
}

/// The files of a database that the fixtures of `LOSAT/tests/seqdb` keep: the
/// index, sequence, header and alias files and the LMDB file of version 5
/// (`make_fixtures.py`, `KEEP`).
fn kept_by_fixtures(file: &str) -> bool {
    ["in", "sq", "hr", "al", "db"]
        .iter()
        .any(|ext| file.ends_with(&format!(".p{ext}")) || file.ends_with(&format!(".n{ext}")))
}

/// Every file `out_dir/name.*` that the fixtures keep equals the fixture's
/// file of the same extension, and the fixture has no other such file.
fn assert_same_database(out_dir: &Path, name: &str, fixture_dir: &Path, fixture: &str) {
    let written: Vec<String> = files_named(out_dir, &format!("{name}."))
        .into_iter()
        .filter(|file| kept_by_fixtures(file))
        .collect();
    assert!(!written.is_empty(), "no file {name}.* was written");
    let suffix = |file: &str, stem: &str| file[stem.len()..].to_string();
    for file in &written {
        let rest = suffix(file, name);
        let expected = std::fs::read(fixture_dir.join(format!("{fixture}{rest}")))
            .unwrap_or_else(|error| panic!("{fixture}{rest}: {error}"));
        let actual = std::fs::read(out_dir.join(file)).unwrap();
        assert!(
            actual == expected,
            "{fixture}{rest}: {} bytes written, {} expected; first difference at byte {:?}",
            actual.len(),
            expected.len(),
            actual.iter().zip(&expected).position(|(a, b)| a != b)
        );
    }
    let expected: Vec<String> = files_named(fixture_dir, &format!("{fixture}."))
        .iter()
        .filter(|file| kept_by_fixtures(file))
        .map(|file| suffix(file, fixture))
        .collect();
    let actual: Vec<String> = written.iter().map(|file| suffix(file, name)).collect();
    assert_eq!(actual, expected, "the files of {fixture}");
}

/// Records of a plain FASTA file (a definition line, then sequence lines).
fn plain_fasta(path: &Path) -> Vec<(Vec<u8>, Vec<u8>)> {
    let text = std::fs::read(path).unwrap();
    let mut records: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        if let Some(title) = line.strip_prefix(b">") {
            records.push((title.to_vec(), Vec::new()));
        } else if let Some(last) = records.last_mut() {
            last.1.extend_from_slice(line);
        }
    }
    records
}

fn protein_bioseqs(path: &Path) -> Vec<Bioseq> {
    plain_fasta(path)
        .into_iter()
        .enumerate()
        .map(|(i, (title, residues))| Bioseq {
            local_id: (i + 1).to_string(),
            title,
            is_aa: true,
            length: residues.len() as u64,
            // The reader hands over capital letters.
            seq_data: Some(SeqData::Ncbieaa(residues.to_ascii_uppercase())),
            parsed: None,
            delta_fix: None,
        })
        .collect()
}

/// The writer alone, from sequences built by hand: the single-volume and the
/// six-volume protein databases of `LOSAT/tests/seqdb` (version 4) and the
/// single-volume one of version 5 with its LMDB file.
#[test]
fn the_writer_reproduces_makeblastdb_s_protein_volumes() {
    let fixtures = seqdb_fixtures();
    let cases = [
        (
            "prot_v4",
            "prot_v4.pin",
            "LOSAT seqdb fixture, protein, version 4",
            3_000_000_000u64,
            DbVersion::V4,
        ),
        (
            "prot_mv",
            "prot_mv.00.pin",
            "protein in volumes",
            300,
            DbVersion::V4,
        ),
        (
            "prot_v5",
            "prot_v5.pin",
            "prot.faa",
            3_000_000_000u64,
            DbVersion::V5,
        ),
    ];
    for (fixture, index_file, title, max_file_size, version) in cases {
        let date = stored_date(&fixtures.join("db").join(index_file), SeqType::Protein);
        let tmp = TempDir::unique(&format!("writedb-{fixture}"));
        let mut db = WriteDb::new(
            base_in(&tmp, fixture).as_bytes(),
            true,
            title.as_bytes(),
            date.as_bytes(),
            max_file_size,
            version,
            LINUX,
            Indices::default(),
        );
        for bioseq in protein_bioseqs(&fixtures.join("prot.faa")) {
            db.extract_bioseq_deflines(&bioseq);
            db.add_sequence(bioseq).unwrap();
        }
        db.close().unwrap();
        assert!(db.take_diagnostics().is_empty());
        // The alias file of several volumes names them, so the database is
        // built under the fixture's name.
        assert_same_database(&tmp, fixture, &fixtures.join("db"), fixture);
    }
}

/// The platform reaches the files where NCBI's source asks it (`Platform`): with Windows' values
/// (a 4-byte `long`, map sizes of 500000 bytes, LMDB files as long as the map) the date in the
/// index file has 4 NUL bytes more or fewer, and the two LMDB files are 500000 bytes long; the
/// sequence and header files are Linux's. What makeblastdb.exe writes was not compared.
#[test]
fn the_platform_reaches_the_index_header_and_the_lmdb_files() {
    use super::platform::{ncbi_platform, NcbiOs, PageSize};
    let fixtures = seqdb_fixtures();
    let windows = ncbi_platform(NcbiOs::Windows, PageSize::Fixed(4096), 4, u64::MAX);
    let mut built = Vec::new();
    for platform in [LINUX, windows] {
        let tmp = TempDir::unique("writedb-platform");
        let mut db = WriteDb::new(
            base_in(&tmp, "db").as_bytes(),
            true,
            b"prot.faa",
            b"Oct 12, 2026  9:00 PM",
            3_000_000_000,
            DbVersion::V5,
            platform,
            Indices::default(),
        );
        for bioseq in protein_bioseqs(&fixtures.join("prot.faa")) {
            db.extract_bioseq_deflines(&bioseq);
            db.add_sequence(bioseq).unwrap();
        }
        db.close().unwrap();
        let read = |ext: &str| std::fs::read(tmp.join(format!("db.{ext}"))).unwrap();
        built.push([
            read("pin"),
            read("psq"),
            read("phr"),
            read("pdb"),
            read("ptf"),
        ]);
    }
    let [linux, windows] = [&built[0], &built[1]];
    assert_eq!(linux[0].len().abs_diff(windows[0].len()), 4, ".pin");
    assert_eq!(
        (&linux[1], &linux[2]),
        (&windows[1], &windows[2]),
        ".psq, .phr"
    );
    assert_eq!((linux[3].len(), linux[4].len()), (20480, 16384));
    assert_eq!((windows[3].len(), windows[4].len()), (500_000, 500_000));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:430
/// The alias file of several volumes (`x_MakeAlias`) is written through NCBI's `ofstream` in text
/// mode: with Windows' line ends (`Platform::text_line_ends`) each of its lines ends in `\r\n`
/// instead of `\n`, on whatever platform the test runs; the volumes are the same files.
#[test]
fn the_alias_file_of_several_volumes_ends_its_lines_as_the_platform_s_text_mode() {
    use crate::ncbi_app::files::LineEnds;
    let fixtures = seqdb_fixtures();
    let windows_text = Platform {
        text_line_ends: LineEnds::Windows,
        ..LINUX
    };
    let mut built = Vec::new();
    for platform in [LINUX, windows_text] {
        let tmp = TempDir::unique("writedb-alias-line-ends");
        let mut db = WriteDb::new(
            base_in(&tmp, "mv").as_bytes(),
            true,
            b"protein in volumes",
            b"Oct 12, 2026  9:00 PM",
            300,
            DbVersion::V4,
            platform,
            Indices::default(),
        );
        for bioseq in protein_bioseqs(&fixtures.join("prot.faa")) {
            db.extract_bioseq_deflines(&bioseq);
            db.add_sequence(bioseq).unwrap();
        }
        db.close().unwrap();
        let files: Vec<(String, Vec<u8>)> = files_named(&tmp, "mv")
            .into_iter()
            .map(|file| {
                let bytes = std::fs::read(tmp.join(&file)).unwrap();
                (file, bytes)
            })
            .collect();
        built.push(files);
    }
    let pal = |files: &[(String, Vec<u8>)]| {
        files
            .iter()
            .find(|(file, _)| file == "mv.pal")
            .map(|(_, bytes)| bytes.clone())
            .unwrap()
    };
    let linux = pal(&built[0]);
    assert!(linux.starts_with(b"#\n# Alias file created: Oct 12, 2026  9:00 PM\n#\n"));
    assert!(linux.windows(13).any(|w| w == b"DBLIST mv.00 "));
    assert!(!linux.contains(&b'\r'));
    let crlf: Vec<u8> = linux
        .iter()
        .flat_map(|&byte| {
            if byte == b'\n' {
                vec![b'\r', b'\n']
            } else {
                vec![byte]
            }
        })
        .collect();
    assert_eq!(pal(&built[1]), crlf);
    let volumes = |files: &[(String, Vec<u8>)]| {
        files
            .iter()
            .filter(|(file, _)| file != "mv.pal")
            .cloned()
            .collect::<Vec<_>>()
    };
    assert_eq!(volumes(&built[0]), volumes(&built[1]));
}

/// One build through `BuildDatabase` with the FASTA source: the result, the
/// log, and the messages for the standard error stream.
fn build(
    fasta: &Path,
    is_protein: bool,
    title: &str,
    max_file_size: u64,
    date: &str,
    out_base: &str,
) -> (Result<(), super::WriteDbError>, String, Vec<u8>) {
    build_version(
        fasta,
        is_protein,
        title,
        max_file_size,
        date,
        out_base,
        DbVersion::V4,
    )
}

fn build_version(
    fasta: &Path,
    is_protein: bool,
    title: &str,
    max_file_size: u64,
    date: &str,
    out_base: &str,
    version: DbVersion,
) -> (Result<(), super::WriteDbError>, String, Vec<u8>) {
    let mut log = Vec::new();
    let mut messages = Vec::new();
    let result = (|| {
        let mut db = BuildDatabase::new(
            out_base.as_bytes(),
            title.as_bytes(),
            is_protein,
            &mut log,
            &time_of(date),
            version,
            LINUX,
            Indices::default(),
            crate::report::run_files::OpenFiles::disk(),
            None,
        )?;
        db.set_max_file_size(max_file_size);
        let mut warn = |line: &[u8]| {
            messages.extend_from_slice(line);
            messages.push(b'\n');
        };
        db.add_fasta(std::fs::File::open(fasta).unwrap(), &mut warn)?;
        db.end_build(false, &mut warn).map(|_| ())
    })();
    (result, String::from_utf8_lossy(&log).into_owned(), messages)
}

/// The databases of `LOSAT/tests/seqdb` that makeblastdb wrote without parsed
/// Seq-ids, in format versions 4 and 5, from their FASTA files.
#[test]
fn fasta_files_become_makeblastdb_s_databases() {
    let fixtures = seqdb_fixtures();
    let cases = [
        (
            "prot_v4",
            "prot.faa",
            true,
            "prot_v4.pin",
            "LOSAT seqdb fixture, protein, version 4",
            3_000_000_000u64,
            DbVersion::V4,
        ),
        (
            "nucl_v4",
            "nucl.fna",
            false,
            "nucl_v4.nin",
            "LOSAT seqdb fixture, nucleotide, version 4",
            3_000_000_000,
            DbVersion::V4,
        ),
        (
            "prot_mv",
            "prot.faa",
            true,
            "prot_mv.00.pin",
            "protein in volumes",
            300,
            DbVersion::V4,
        ),
        (
            "prot_v5",
            "prot.faa",
            true,
            "prot_v5.pin",
            "prot.faa",
            3_000_000_000,
            DbVersion::V5,
        ),
        (
            "nucl_v5",
            "nucl.fna",
            false,
            "nucl_v5.nin",
            "nucl.fna",
            3_000_000_000,
            DbVersion::V5,
        ),
        (
            "nucl_mv",
            "nucl.fna",
            false,
            "nucl_mv.00.nin",
            "nucleotide in volumes",
            300,
            DbVersion::V5,
        ),
    ];
    for (fixture, fasta, is_protein, index_file, title, max_file_size, version) in cases {
        let seqtype = if is_protein {
            SeqType::Protein
        } else {
            SeqType::Nucleotide
        };
        let date = stored_date(&fixtures.join("db").join(index_file), seqtype);
        let tmp = TempDir::unique(&format!("writedb-{fixture}"));
        let (result, log, messages) = build_version(
            &fixtures.join(fasta),
            is_protein,
            title,
            max_file_size,
            &date,
            &base_in(&tmp, fixture),
            version,
        );
        result.unwrap();
        assert!(
            messages.is_empty(),
            "{}",
            String::from_utf8_lossy(&messages)
        );
        // The alias file of several volumes names them, so the database is
        // built under the fixture's name.
        assert_same_database(&tmp, fixture, &fixtures.join("db"), fixture);
        let mol_type = if is_protein { "Protein" } else { "Nucleotide" };
        assert!(
            log.starts_with("\n\nBuilding a new DB, current time: "),
            "{log:?}"
        );
        assert!(log.contains(&format!(
            "\nNew DB title:  {title}\nSequence type: {mol_type}\nKeep MBits: T\n"
        )));
        assert!(log.contains("\nAdding sequences from FASTA; added "));
        assert!(log.ends_with(" seconds.\n\n\n"), "{log:?}");
    }
}

/// A database of the same name is removed before the new one is written:
/// the volumes and the alias file of a six-volume database do not survive a
/// single-volume build.
#[test]
fn an_existing_database_of_the_same_name_is_removed() {
    let fixtures = seqdb_fixtures();
    let date = stored_date(&fixtures.join("db/prot_v4.pin"), SeqType::Protein);
    let tmp = TempDir::unique("writedb-replace");
    let base = base_in(&tmp, "db");
    let fasta = fixtures.join("prot.faa");
    let (result, _, _) = build(&fasta, true, "protein in volumes", 300, &date, &base);
    result.unwrap();
    assert_eq!(files_named(&tmp, "db.").len(), 6 * 3 + 1);
    // A file makeblastdb would also remove, and one it would not.
    std::fs::write(tmp.join("db.00.pjs"), b"{}").unwrap();
    std::fs::write(tmp.join("db.txt"), b"keep").unwrap();
    let (result, log, _) = build(
        &fasta,
        true,
        "LOSAT seqdb fixture, protein, version 4",
        3_000_000_000,
        &date,
        &base,
    );
    result.unwrap();
    assert!(
        log.contains("\nDeleted existing Protein BLAST database named "),
        "{log:?}"
    );
    assert_eq!(
        files_named(&tmp, "db."),
        ["db.phr", "db.pin", "db.psq", "db.txt"]
    );
    std::fs::remove_file(tmp.join("db.txt")).unwrap();
    assert_same_database(&tmp, "db", &fixtures.join("db"), "prot_v4");
}

/// The log with the markers of `makeblastdb_app_cases.rs` in place of the
/// build time, the output path and the seconds of the timed line.
pub(super) fn log_with_markers(log: &[u8]) -> Vec<u8> {
    let lines: Vec<Vec<u8>> = log
        .split(|&b| b == b'\n')
        .map(|line| {
            let text = String::from_utf8_lossy(line);
            if text.starts_with("Building a new DB, current time: ") {
                b"Building a new DB, current time: <T>".to_vec()
            } else if text.starts_with("New DB name:   ") {
                b"New DB name:   <OUT>".to_vec()
            } else if let (true, Some(at)) = (
                text.starts_with("Adding sequences from FASTA; added "),
                text.find(" sequences in "),
            ) {
                format!("{} sequences in <S> seconds.", &text[..at]).into_bytes()
            } else {
                line.to_vec()
            }
        })
        .collect();
    lines.join(&b'\n')
}

pub(super) fn replace_bytes(text: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.windows(from.len()).position(|w| w == from) {
        out.extend_from_slice(&rest[..at]);
        out.extend_from_slice(to);
        rest = &rest[at + from.len()..];
    }
    out.extend_from_slice(rest);
    out
}

/// `losat makeblastdb` from its arguments to its exit status on the inputs of
/// `makeblastdb_app_cases.rs`: the files, the log, the messages and the exit
/// status are makeblastdb's.
#[test]
fn makedb_runs_as_makeblastdb_on_edge_inputs() {
    for case in APP_CASES {
        let tmp = TempDir::unique(&format!("writedb-{}", case.name));
        let input = base_in(&tmp, "in.fa");
        std::fs::write(&input, case.input).unwrap();
        let out_dir = tmp.join("out");
        std::fs::create_dir(&out_dir).unwrap();
        let base = out_dir.join("db").to_string_lossy().into_owned();
        let args = MakedbArgs {
            input: std::ffi::OsString::from(&input),
            input_type: "fasta".to_string(),
            dbtype: if case.protein { "prot" } else { "nucl" }.to_string(),
            title: Some(std::ffi::OsString::from(case.title)),
            out: Some(std::ffi::OsString::from(&base)),
            blastdb_version: 4,
            max_file_sz: std::ffi::OsString::from(case.max_file_sz.unwrap_or("3GB")),
            metadata_output_prefix: None,
            logfile: None,
            parse_seqids: false,
            oid_masks: None,
            hash_index: false,
            taxid: None,
            taxid_map: None,
            mask_data: None,
            mask_id: None,
            mask_desc: None,
            gi_mask: false,
            gi_mask_name: None,
            randomize: false,
        };
        // A run that writes no database stores no date; any time will do.
        let now = time_of(if case.date.is_empty() {
            "Oct 12, 2026  9:00 PM"
        } else {
            case.date
        });
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = run_with(
            &args,
            &ApplicationSettings::default(),
            Some(&now),
            LINUX,
            &mut std::io::empty(),
            &mut out,
            &mut err,
        );
        let name = case.name;
        let show = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
        let err = replace_bytes(&err, input.as_bytes(), b"<IN>");
        let err = replace_bytes(&err, base.as_bytes(), b"<OUT>");
        assert!(
            // NCBI's standard error in LOSAT's words (`crate::wording::losat_bytes`).
            crate::wording::losat_bytes(case.stderr) == err,
            "{name}: standard error\n{}\nexpected\n{}",
            show(&err),
            show(case.stderr)
        );
        let log = log_with_markers(&out);
        assert!(
            log == case.stdout,
            "{name}: standard output\n{}\nexpected\n{}",
            show(&log),
            show(case.stdout)
        );
        assert_eq!(status, case.status, "{name}: exit status");
        // The recorded files are those of the volumes; makeblastdb also
        // writes the metadata file after every build that made a volume.
        let mut written = files_named(&out_dir, "db.");
        let metadata = written
            .iter()
            .position(|file| file == "db.pjs" || file == "db.njs");
        assert_eq!(
            metadata.is_some(),
            case.status == 0 && !case.files.is_empty(),
            "{name}: metadata file"
        );
        if let Some(at) = metadata {
            written.remove(at);
        }
        let expected: Vec<String> = case
            .files
            .iter()
            .map(|(rest, _)| format!("db{rest}"))
            .collect();
        assert_eq!(written, expected, "{name}: files");
        for (rest, bytes) in case.files {
            let actual = std::fs::read(out_dir.join(format!("db{rest}"))).unwrap();
            assert!(
                actual == *bytes,
                "{name}: db{rest}: {} bytes written, {} expected; first difference at byte {:?}",
                actual.len(),
                bytes.len(),
                actual.iter().zip(*bytes).position(|(a, b)| a != b)
            );
        }
    }
}

/// One run of `losat makeblastdb` for a protein database titled "t": the exit
/// status, the log and the messages of the standard error stream.
fn makedb(input: &str, out: &str, max_file_sz: &str, stdin: &[u8]) -> (i32, String, String) {
    makedb_version(input, out, max_file_sz, stdin, 4)
}

/// [`makedb`] of the format version `version`.
fn makedb_version(
    input: &str,
    out: &str,
    max_file_sz: &str,
    stdin: &[u8],
    version: i32,
) -> (i32, String, String) {
    let args = MakedbArgs {
        input: std::ffi::OsString::from(input),
        input_type: "fasta".to_string(),
        dbtype: "prot".to_string(),
        title: Some(std::ffi::OsString::from("t")),
        out: Some(std::ffi::OsString::from(out)),
        blastdb_version: version,
        max_file_sz: std::ffi::OsString::from(max_file_sz),
        metadata_output_prefix: None,
        logfile: None,
        parse_seqids: false,
        oid_masks: None,
        hash_index: false,
        taxid: None,
        taxid_map: None,
        mask_data: None,
        mask_id: None,
        mask_desc: None,
        gi_mask: false,
        gi_mask_name: None,
        randomize: false,
    };
    let now = time_of("Oct 12, 2026  9:00 PM");
    let (mut log, mut messages) = (Vec::new(), Vec::new());
    let mut stdin = stdin;
    let status = run_with(
        &args,
        &ApplicationSettings::default(),
        Some(&now),
        LINUX,
        &mut stdin,
        &mut log,
        &mut messages,
    );
    (
        status,
        String::from_utf8_lossy(&log).into_owned(),
        String::from_utf8_lossy(&messages).into_owned(),
    )
}

fn prot_fasta() -> String {
    seqdb_fixtures()
        .join("prot.faa")
        .to_string_lossy()
        .into_owned()
}

/// The name of the database as the log gives it ("New DB name:   ...").
fn logged_db_name(log: &str) -> &str {
    log.lines()
        .find_map(|line| line.strip_prefix("New DB name:   "))
        .unwrap_or_else(|| panic!("no database name in {log:?}"))
}

/// makeblastdb splits the output name at every space and refuses a name of
/// more than one part, an empty part included (2.17.0: `-out "db "`,
/// `-out " db"`, `-out "a  b"` and `-out "my data/db"` all end like this).
#[test]
fn an_output_name_with_a_space_is_refused() {
    let fasta = prot_fasta();
    let tmp = TempDir::unique("writedb-space");
    for out in [
        format!("{} ", base_in(&tmp, "db")),
        format!(" {}", base_in(&tmp, "db")),
        format!("{}  b", base_in(&tmp, "a")),
        format!("{} data/db", base_in(&tmp, "my")),
        " ".to_string(),
    ] {
        let (status, log, messages) = makedb(&fasta, &out, "3GB", b"");
        assert_eq!(status, 1, "{out:?}");
        assert_eq!(
            messages, "LOSAT options error: Please provide a database name using -out\n",
            "{out:?}"
        );
        assert_eq!(log, "", "{out:?}");
        assert!(std::fs::read_dir(&tmp).unwrap().next().is_none(), "{out:?}");
    }
}

/// The output path is one database name for LOSAT, also with a space or a
/// double quote in a directory's name: the database that is there is found
/// and removed, and the new one opens (PD-LOSAT-NCBI-DEFECTS exception #2199;
/// the command-line form of P-DELDB's cases is in
/// `tests/makeblastdb_replaced_database.rs`). makeblastdb 2.17.0 (probe
/// P-DELDB of 2026-12-22) splits the path at that character, so of the old
/// database it removes only the LMDB files: run in a directory `my data` with
/// `-out db` (case D1g), or with `-out 'my"data/db'` (case D1e), over an old
/// database of three volumes, it leaves the old alias file and the volumes
/// `db.01` and `db.02` beside the new volume and ends with exit status 2, and
/// the database of the name no longer opens.
#[test]
fn a_database_in_a_directory_with_a_space_is_replaced() {
    let fixtures = seqdb_fixtures();
    let date = stored_date(&fixtures.join("db/prot_v4.pin"), SeqType::Protein);
    let fasta = fixtures.join("prot.faa");
    let mut names = vec!["my data"];
    if cfg!(unix) {
        names.push("q\"d");
    }
    for name in names {
        let tmp = TempDir::unique("writedb-spacedir");
        let dir = tmp.join(name);
        std::fs::create_dir(&dir).unwrap();
        let base = dir.join("db").to_string_lossy().into_owned();
        let (result, _, _) = build(&fasta, true, "protein in volumes", 300, &date, &base);
        result.unwrap();
        assert_eq!(files_named(&dir, "db.").len(), 6 * 3 + 1, "{name}");
        // In NCBI's syntax of a list of names the path is not one name.
        assert!(crate::seqdb::SeqDb::open(&base, SeqType::Protein).is_err());
        let old = crate::seqdb::SeqDb::open_one_name(&base, SeqType::Protein).unwrap();
        assert_eq!(old.volumes().len(), 6, "{name}");

        let (result, log, _) = build(&fasta, true, "t", 3_000_000_000, &date, &base);
        result.unwrap();
        assert!(
            log.contains("\nDeleted existing Protein BLAST database named "),
            "{name}: {log:?}"
        );
        assert_eq!(
            files_named(&dir, "db."),
            ["db.phr", "db.pin", "db.psq"],
            "{name}"
        );
        let new = crate::seqdb::SeqDb::open_one_name(&base, SeqType::Protein).unwrap();
        assert_eq!((new.volumes().len(), new.num_seqs()), (1, 10), "{name}");
    }
}

/// The `files` of a metadata file.
fn metadata_files(path: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap();
    let list = &text[text.find("\"files\": [").unwrap()..];
    list.lines()
        .skip(1)
        .take_while(|line| !line.trim_start().starts_with(']'))
        .map(|line| {
            line.trim()
                .trim_end_matches(',')
                .trim_matches('"')
                .to_string()
        })
        .collect()
}

/// makeblastdb writes `NAME.pjs` after every build. The removal of the old
/// database takes `NAME.pjs` only when the old database has one volume, so
/// the file of a database of several volumes is still there when the new one
/// is listed: makeblastdb 2.17.0 (`-max_file_sz 300`, then a single volume)
/// lists `db.pjs` among the new database's files. A JSON file of the other
/// molecule type is not this database's and stays.
#[test]
fn the_json_file_lists_the_files_of_the_database() {
    let fasta = prot_fasta();
    for second_size in ["3GB", "400"] {
        let tmp = TempDir::unique("writedb-json");
        let base = base_in(&tmp, "db");
        let (status, _, messages) = makedb(&fasta, &base, "300", b"");
        assert_eq!((status, messages.as_str()), (0, ""));
        assert_eq!(files_named(&tmp, "db.").len(), 6 * 3 + 2);
        let mut volumes: Vec<String> = files_named(&tmp, "db.");
        volumes.retain(|file| file != "db.pjs");
        assert_eq!(metadata_files(&tmp.join("db.pjs")), volumes);
        std::fs::write(tmp.join("db.njs"), b"{}").unwrap();

        let (status, _, messages) = makedb(&fasta, &base, second_size, b"");
        assert_eq!((status, messages.as_str()), (0, ""), "{second_size}");
        let files = files_named(&tmp, "db.");
        assert!(files.iter().any(|file| file == "db.njs"), "{files:?}");
        if second_size == "3GB" {
            assert_eq!(files, ["db.njs", "db.phr", "db.pin", "db.pjs", "db.psq"]);
            assert_eq!(
                metadata_files(&tmp.join("db.pjs")),
                ["db.phr", "db.pin", "db.pjs", "db.psq"]
            );
        } else {
            let mut volumes = files.clone();
            volumes.retain(|file| file != "db.pjs" && file != "db.njs");
            assert_eq!(metadata_files(&tmp.join("db.pjs")), volumes);
        }
    }
}

/// After the build makeblastdb opens the database it wrote. An alias file
/// whose volumes are missing cannot be resolved, so it is not removed before
/// the build and hides the new volume after it. makeblastdb 2.17.0 with a
/// `db.pal` of "DBLIST db.00 db.01": the three files are written, the alias
/// file and the old JSON file stay, the message below, exit status 2.
#[test]
fn a_new_database_that_cannot_be_opened_is_an_error() {
    let fasta = prot_fasta();
    let tmp = TempDir::unique("writedb-stale-alias");
    let base = base_in(&tmp, "db");
    std::fs::write(tmp.join("db.pal"), b"TITLE x\nDBLIST db.00 db.01\n").unwrap();
    std::fs::write(tmp.join("db.pjs"), b"{}").unwrap();
    let (status, log, messages) = makedb(&fasta, &base, "3GB", b"");
    assert_eq!(status, 2);
    assert_eq!(
        messages,
        format!(
            "LOSAT database error: Could not find volume or alias file (db.00) referenced in \
             alias file ({}).\n",
            logged_db_name(&log)
        )
    );
    assert!(!log.contains("Deleted existing"), "{log:?}");
    assert!(log.ends_with(" seconds.\n\n\n"), "{log:?}");
    assert_eq!(
        files_named(&tmp, "db."),
        ["db.pal", "db.phr", "db.pin", "db.pjs", "db.psq"]
    );
}

/// A file of a volume that cannot be created (a directory of its numbered name) is written to
/// nowhere, as makeblastdb writes it (it does not test its output files): the build goes on, the
/// directory is renamed to the file's final name, and the metadata lists the files there are
/// (makeblastdb 2.17.0, `-blastdb_version 4 -title t`, prot.faa: exit status 0, `db.phr/`,
/// `db.pin`, `db.pjs`, `db.psq`). The file that the system did not open is a failed write of the
/// run's own output, which LOSAT's end reports: its text of a failed write, exit status 6 (line
/// RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A).
#[test]
fn a_volume_file_that_cannot_be_created_is_left_out() {
    let fasta = prot_fasta();
    let tmp = TempDir::unique("writedb-planted");
    let base = base_in(&tmp, "db");
    std::fs::create_dir(tmp.join("db.00.phr")).unwrap();
    let (status, log, messages) = makedb(&fasta, &base, "3GB", b"");
    assert_eq!((status, messages.as_str()), (6, FAILED_WRITE));
    assert!(log.ends_with(" seconds.\n\n\n"), "{log:?}");
    assert_eq!(
        files_named(&tmp, "db."),
        ["db.phr", "db.pin", "db.pjs", "db.psq"]
    );
    assert!(tmp.join("db.phr").is_dir());
    let metadata = std::fs::read_to_string(tmp.join("db.pjs")).unwrap();
    assert!(
        metadata.ends_with("  \"files\": [\n    \"db.pin\",\n    \"db.psq\"\n  ]\n}\n"),
        "{metadata}"
    );
}

/// `-in -` reads the standard input: the same database as from the file.
#[test]
fn the_standard_input_gives_the_database_of_the_file() {
    let fasta = prot_fasta();
    let bytes = std::fs::read(&fasta).unwrap();
    for max_file_sz in ["3GB", "300"] {
        let tmp = TempDir::unique("writedb-stdin");
        let (from_file, from_stdin) = (tmp.join("file"), tmp.join("stdin"));
        for dir in [&from_file, &from_stdin] {
            std::fs::create_dir(dir).unwrap();
        }
        let base = |dir: &Path| dir.join("db").to_string_lossy().into_owned();
        let (status, log, messages) = makedb(&fasta, &base(&from_file), max_file_sz, b"");
        assert_eq!((status, messages.as_str()), (0, ""));
        // The input of the file run is not read from the standard input.
        assert!(
            log.contains("\nAdding sequences from FASTA; added 10 sequences in "),
            "{log:?}"
        );
        let (status, log, messages) = makedb("-", &base(&from_stdin), max_file_sz, &bytes);
        assert_eq!((status, messages.as_str()), (0, ""));
        assert!(
            log.contains("\nAdding sequences from FASTA; added 10 sequences in "),
            "{log:?}"
        );
        let files = files_named(&from_file, "db.");
        assert_eq!(files.len(), if max_file_sz == "300" { 20 } else { 4 });
        assert_eq!(files_named(&from_stdin, "db."), files);
        for file in &files {
            assert!(
                std::fs::read(from_file.join(file)).unwrap()
                    == std::fs::read(from_stdin.join(file)).unwrap(),
                "{max_file_sz}: {file}"
            );
        }
    }
}

/// An error of the input after volumes were written removes them all. The
/// texts are makeblastdb's (2.17.0, `-max_file_sz 300`, the ten sequences of
/// `prot.faa` followed by ">bad" and "MK?V@L."): the log ends with the two
/// blank lines of the end of the build, without "No volumes were created.".
#[test]
fn a_late_error_removes_the_volumes_already_written() {
    let mut input = std::fs::read(prot_fasta()).unwrap();
    // Without the last record the same input makes six volumes.
    let tmp = TempDir::unique("writedb-late");
    let fasta = base_in(&tmp, "in.fa");
    std::fs::write(&fasta, &input).unwrap();
    let (status, _, _) = makedb(&fasta, &base_in(&tmp, "db"), "300", b"");
    assert_eq!(status, 0);
    assert_eq!(files_named(&tmp, "db.").len(), 6 * 3 + 2);
    for file in files_named(&tmp, "db.") {
        std::fs::remove_file(tmp.join(file)).unwrap();
    }

    input.extend_from_slice(b">bad\nMK?V@L.\n");
    std::fs::write(&fasta, &input).unwrap();
    let (status, log, messages) = makedb(&fasta, &base_in(&tmp, "db"), "300", b"");
    assert_eq!(status, 1);
    assert_eq!(
        messages,
        "LOSAT database creation error: Near line 30, there's a line that doesn't look like \
         plausible data, but it's not marked as defline or comment.\n"
    );
    assert_eq!(
        String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
        "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <OUT>\nNew DB title:  t\n\
         Sequence type: Protein\nKeep MBits: T\nMaximum file size: 0B\n\n\n"
    );
    assert_eq!(files_named(&tmp, "db."), [] as [&str; 0]);
}

/// `Error: ` and the exception's report, as makeblastdb's general handler prints it: the build
/// tree of the official Linux x64 release of 2.17.0 and the file below it; in LOSAT's words
/// (`crate::wording::losat_text`).
fn ncbi_report(file: &str, rest: &str) -> String {
    crate::wording::losat_text(&format!(
        "Error: NCBI C++ Exception:\n    T0 \"{}/src/{file}\", line {rest}\n\n",
        crate::ncbi_exception::NCBI_BUILD_ROOT
    ))
    .into_owned()
}

/// The report of `CBuildDatabase::CreateDirectories`' exception at `line` with `message`.
fn create_directories_report(line: u32, message: &str) -> String {
    ncbi_report(
        "objtools/blast/seqdb_writer/build_db.cpp",
        &format!(
            "{line}: Error: (CMultisourceException::eInvalid) \
             BLASTDB::ncbi::CBuildDatabase::CreateDirectories() - {message}"
        ),
    )
}

/// The head of the log that `CBuildDatabase`'s constructor writes (time and name masked).
const LOG_HEAD: &str =
    "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <OUT>\nNew DB title:  \
                        t\nSequence type: Protein\nKeep MBits: T\n";

/// The errors makeblastdb reports through the `CException` clause of its general handler end
/// with exit status 255, "Error: " and the exception's report (makeblastdb 2.17.0, the official
/// Linux x64 release, probe of 2026-11-08): a `-max_file_sz` that is no size, read after the head of the
/// log, and a directory that cannot be used, before it.
#[test]
fn other_errors_end_with_status_255() {
    let fasta = prot_fasta();
    let tmp = TempDir::unique("writedb-other");
    for (value, line, pos) in [
        ("abc", 1622, 0),
        ("", 1622, 0),
        ("-1", 1578, 0),
        ("1e3", 1674, 2),
        (" 1KB", 1622, 0),
        ("1Ki", 1674, 2),
        ("18446744073709551616", 1750, 19),
        ("18446744073709551615.5", 1757, 20),
    ] {
        let (status, log, messages) = makedb(&fasta, &base_in(&tmp, "db"), value, b"");
        assert_eq!(status, 255, "{value:?}");
        assert_eq!(
            messages,
            ncbi_report(
                "corelib/ncbistr.cpp",
                &format!(
                    "{line}: Error: (CStringException::eConvert) \
                     ncbi::NStr::StringToUInt8_DataSize() - Cannot convert string '{value}' to \
                     Uint8 (m_Pos = {pos})"
                )
            ),
            "{value:?}"
        );
        assert_eq!(
            String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
            LOG_HEAD,
            "{value:?}"
        );
        assert_eq!(files_named(&tmp, ""), [] as [&str; 0], "{value:?}");
    }
    // A value that is a size, but too large, is an error of the options, after the head too.
    let (status, log, messages) = makedb(&fasta, &base_in(&tmp, "db"), "4GiB", b"");
    assert_eq!(
        (status, messages.as_str()),
        (1, "LOSAT options error: max_file_sz must be < 4 GiB\n")
    );
    assert_eq!(log_with_markers(log.as_bytes()), LOG_HEAD.as_bytes());
    // An existing database of the same name is removed before the value is read, as
    // makeblastdb removes it.
    let (status, _, _) = makedb(&fasta, &base_in(&tmp, "db"), "3GB", b"");
    assert_eq!(status, 0);
    assert!(!files_named(&tmp, "db.").is_empty());
    let (status, log, _) = makedb(&fasta, &base_in(&tmp, "db"), "abc", b"");
    assert_eq!(status, 255);
    assert_eq!(
        String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
        LOG_HEAD.replace(
            "Keep MBits",
            &format!(
                "Deleted existing Protein BLAST database named {}\nKeep MBits",
                logged_db_name(&log)
            )
        )
    );
    assert_eq!(files_named(&tmp, ""), [] as [&str; 0]);
    // The parent of the database is a file: the directory's error comes first.
    std::fs::write(tmp.join("f"), b"").unwrap();
    let out = tmp.join("f").join("db").to_string_lossy().into_owned();
    for value in ["3GB", "abc", "4GiB"] {
        let (status, log, messages) = makedb(&fasta, &out, value, b"");
        assert_eq!(
            (status, log.as_str(), messages),
            (
                255,
                "",
                create_directories_report(1063, "Failed to create directory 'f'")
            ),
            "{value}"
        );
    }
    assert_eq!(files_named(&tmp, ""), ["f"], "nothing but the planted file");
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:664-710
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:438-448
/// On Windows `CreateAbsolutePath` puts a name from a separator on the working directory's disk,
/// the name following the directory's first 3 bytes as it is (by NCBI's source; no Windows run):
/// the log names `D:\/x/db` for `-out /x/db` and `D:\\x\db` for `-out \x\db`, and the index
/// file names the LMDB file by what follows the last '\'. A name with a disk's ':' that is not a
/// disk's path (`D:db`) is `CreateAbsolutePath`'s exception, before the log: "Error: " and its
/// report, exit status 255. The `/` form is built as version 4: NCBI's reader looks for the LMDB
/// file of version 5 at the volumes' directory joined with that name (`SeqDB_CombinePath`, which
/// joins a name from '/' as a relative one on Windows), which is not there.
#[cfg(windows)]
#[test]
fn a_name_from_a_separator_is_on_the_working_directory_s_disk() {
    let fasta = prot_fasta();
    let cwd = std::env::current_dir().unwrap();
    let tmp = TempDir::unique_in(&cwd, "writedb-driverel");
    let dir = tmp.to_string_lossy().into_owned();
    assert_eq!(dir.as_bytes()[1..3], *b":\\", "{dir:?}");
    let (disk, rest) = dir.split_at(3);
    // `/<the folder without its disk>/db`, with '/', as version 4.
    let out = format!("/{}/db", rest.replace('\\', "/"));
    let (status, log, messages) = makedb_version(&fasta, &out, "3GB", b"", 4);
    assert_eq!((status, messages.as_str()), (0, ""), "{out:?}");
    assert_eq!(logged_db_name(&log), format!("{disk}{out}"));
    // The metadata file of the final open (`new_db + ".pjs"`, `C:\/x/db.pjs`) too.
    assert_eq!(
        files_named(&tmp, "db."),
        ["db.phr", "db.pin", "db.pjs", "db.psq"]
    );
    // `\<the folder without its disk>\db5`, version 5: the LMDB name is `db5.pdb`.
    let out = format!("\\{rest}\\db5");
    let (status, log, messages) = makedb_version(&fasta, &out, "3GB", b"", 5);
    assert_eq!((status, messages.as_str()), (0, ""), "{out:?}");
    assert_eq!(logged_db_name(&log), format!("{disk}{out}"));
    let index = std::fs::read(tmp.join("db5.pin")).unwrap();
    let lmdb_name = [&7u32.to_be_bytes()[..], b"db5.pdb"].concat();
    assert!(
        index
            .windows(lmdb_name.len())
            .any(|bytes| bytes == lmdb_name),
        "{index:?}"
    );
    // `D:db` and `D:sub\db`: refused before the log.
    for (out, refused) in [
        (format!("{}db", &disk[..2]), format!("{}db", &disk[..2])),
        (
            format!("{}sub\\db", &disk[..2]),
            format!("{}sub", &disk[..2]),
        ),
    ] {
        let (status, log, messages) = makedb(&fasta, &out, "3GB", b"");
        assert_eq!(status, 255, "{out:?}");
        assert_eq!(
            messages,
            ncbi_report(
                "corelib/ncbifile.cpp",
                &format!(
                    "674: Error: (CFileException::eRelativePath) \
                     ncbi::CDirEntry::CreateAbsolutePath() - Path must not contain disk \
                     separator: {refused}"
                )
            ),
            "{out:?}"
        );
        assert_eq!(log, "", "{out:?}");
    }
    assert!(!cwd.join("db.pin").exists() && !cwd.join("sub").exists());
}

/// `-in ""` names no input file: makeblastdb 2.17.0 reads the first name of the empty list
/// after the log line "Maximum file size" and `-taxid_map`, and crashes (a segmentation fault,
/// probe of 2026-11-08). LOSAT refuses it there (exit status 1): after an existing database of
/// the output name has been removed, as makeblastdb removes it, and after the errors of
/// `-max_file_sz`.
#[test]
fn an_empty_in_is_refused_where_makeblastdb_reads_the_list() {
    let refusal = "losat makeblastdb: -in names no input file; losat makeblastdb reads FASTA \
                   files or the standard input\n";
    let tmp = TempDir::unique("writedb-inempty");
    let db = base_in(&tmp, "db");
    let (status, log, messages) = makedb("", &db, "3GB", b"");
    assert_eq!((status, messages.as_str()), (1, refusal));
    assert_eq!(
        String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
        format!("{LOG_HEAD}Maximum file size: 3000000000B\n")
    );
    let (status, log, messages) = makedb("", &db, "abc", b"");
    assert_eq!(
        (status, messages),
        (
            255,
            ncbi_report(
                "corelib/ncbistr.cpp",
                "1622: Error: (CStringException::eConvert) \
                 ncbi::NStr::StringToUInt8_DataSize() - Cannot convert string 'abc' to Uint8 \
                 (m_Pos = 0)"
            )
        )
    );
    assert_eq!(log_with_markers(log.as_bytes()), LOG_HEAD.as_bytes());
    let (status, _, _) = makedb(&prot_fasta(), &db, "3GB", b"");
    assert_eq!(status, 0);
    assert!(!files_named(&tmp, "db.").is_empty());
    let (status, log, messages) = makedb("", &db, "3GB", b"");
    assert_eq!((status, messages.as_str()), (1, refusal));
    assert_eq!(
        String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
        format!(
            "{}Maximum file size: 3000000000B\n",
            LOG_HEAD.replace(
                "Keep MBits",
                &format!(
                    "Deleted existing Protein BLAST database named {}\nKeep MBits",
                    logged_db_name(&log)
                )
            )
        )
    );
    assert_eq!(files_named(&tmp, ""), [] as [&str; 0]);
}

/// `-in NAME/`, a FASTA file's name with a trailing `/`: makeblastdb 2.17.0's `CFile` drops the
/// trailing separators (`CDirEntry::Reset`), so the file exists and is not empty, while the test of
/// the format and the build open the name as written, which does not open: the warning that it
/// does "NOT appear to be FASTA", nothing added, "No volumes were created." and exit status 0; a
/// missing file's name with a `/` "does not exist" (probe of 2026-11-28, line NP WW4f:
/// `makeblastdb -in prot.faa/ -dbtype prot -title t -out db -blastdb_version 4 -max_file_sz 3GB`,
/// the official Linux x64 release). LOSAT read the name with its `/` and said that it does not
/// exist (exit status 1).
#[test]
fn an_input_name_ending_in_a_separator_is_the_file_to_cfile() {
    let not_fasta = |name: &str| {
        format!(
            "Warning: [makeblastdb] \nInput file {name} does NOT appear to be FASTA \
             (processing anyway).\nAdvise validating database with 'blastdbcheck -dbtype \
             [prot|nucl] -db ${{DBNAME}}'\n\n"
        )
    };
    let tmp = TempDir::unique("writedb-inslash");
    let db = base_in(&tmp, "db");
    let input = format!("{}/", prot_fasta());
    let (status, log, messages) = makedb(&input, &db, "3GB", b"");
    assert_eq!((status, messages), (0, not_fasta(&input)));
    assert_eq!(
        String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
        format!("{LOG_HEAD}Maximum file size: 3000000000B\n\nNo volumes were created.\n\n")
    );
    assert_eq!(files_named(&tmp, ""), [] as [&str; 0]);
    let missing = base_in(&tmp, "none.faa/");
    let (status, _, messages) = makedb(&missing, &db, "3GB", b"");
    assert_eq!(
        (status, messages),
        (
            1,
            format!("LOSAT options error: File {missing} does not exist\n")
        )
    );
    // Review R0 of WW4f, N3: without `-out`, `New DB name` strips the trailing `/` while the
    // default `New DB title` keeps `-in` verbatim (`prot.faa/`), matching makeblastdb 2.17.0
    // (probes `n3.fasta.slash_noout_v4` and `n3.fasta.slash_noout_v5`, 2026-11-28).
    let local_fa = tmp.join("prot.faa");
    std::fs::copy(prot_fasta(), &local_fa).unwrap();
    let local_in = format!("{}/", local_fa.display());
    for version in ["4", "5"] {
        let args = parse_makedb_words(&[
            "-in".into(),
            local_in.clone(),
            "-dbtype".into(),
            "prot".into(),
            "-blastdb_version".into(),
            version.into(),
            "-max_file_sz".into(),
            "3GB".into(),
        ]);
        let mut out = Vec::new();
        let mut err = Vec::new();
        let now = time_of("Nov 10, 2026  12:00 PM");
        let status = run_with(
            &args,
            &ApplicationSettings::default(),
            Some(&now),
            LINUX,
            &mut std::io::empty(),
            &mut out,
            &mut err,
        );
        let log = String::from_utf8(out).unwrap();
        let messages = String::from_utf8(err).unwrap();
        assert_eq!((status, messages), (0, not_fasta(&local_in)), "v{version}");
        assert_eq!(
            log,
            format!(
                "\n\nBuilding a new DB, current time: 11/10/2026 12:00:00\n\
                 New DB name:   {}\n\
                 New DB title:  {local_in}\n\
                 Sequence type: Protein\n\
                 Keep MBits: T\n\
                 Maximum file size: 3000000000B\n\nNo volumes were created.\n\n",
                local_fa.display()
            ),
            "v{version}"
        );
    }
    assert_eq!(files_named(&tmp, ""), ["prot.faa"]);
}

/// An output name whose LMDB lock file (`NAME.pdb-lock`) passes the file system's limit of a
/// file name, 255 bytes (an output name of 247 bytes and more), stops a version 5 build where
/// LMDB's open of that file fails, as in makeblastdb 2.17.0 (probe of 2026-11-08): when the
/// second sequence publishes the first, with `BLAST Database error: LMDB runtime error:
/// mdb_env_open: File name too long` (exit status 2); with one sequence in the close, as a
/// creation error (exit status 1). No file is left. At 246 bytes the build ends normally.
#[cfg(unix)]
#[test]
fn an_lmdb_lock_file_name_that_is_too_long_stops_the_build_as_lmdb_does() {
    let tmp = TempDir::unique("writedb-lockname");
    let one = tmp.join("one.fa");
    let two = tmp.join("two.fa");
    std::fs::write(&one, ">seq1 first\nMKVLAAGIVGLLLAAPAQA\n").unwrap();
    std::fs::write(
        &two,
        ">seq1 first\nMKVLAAGIVGLLLAAPAQA\n>seq2 second\nMKKLLPTAAAGLLLLAAQPAMA\n",
    )
    .unwrap();
    let (one, two) = (one.to_string_lossy(), two.to_string_lossy());
    let head = format!("{LOG_HEAD}Maximum file size: 3000000000B\n");
    let error = "LMDB runtime error: mdb_env_open: File name too long";
    for length in [247, 250] {
        let out = base_in(&tmp, &"e".repeat(length));
        let (status, log, messages) = makedb_version(&two, &out, "3GB", b"", 5);
        assert_eq!(
            (status, messages),
            (2, format!("LOSAT database error: {error}\n")),
            "{length}"
        );
        assert_eq!(
            String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
            format!("{head}\nNo volumes were created.\n\n"),
            "{length}"
        );
        let (status, log, messages) = makedb_version(&one, &out, "3GB", b"", 5);
        assert_eq!(
            (status, messages),
            (1, format!("LOSAT database creation error: {error}\n")),
            "{length}"
        );
        assert_eq!(
            String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
            format!(
                "{head}Adding sequences from FASTA; added 1 sequences in <S> seconds.\n\nNo \
                 volumes were created.\n\n"
            ),
            "{length}"
        );
        assert_eq!(files_named(&tmp, "e"), [] as [&str; 0], "{length}");
    }
    let (status, _, messages) =
        makedb_version(&two, &base_in(&tmp, &"e".repeat(246)), "3GB", b"", 5);
    assert_eq!((status, messages.as_str()), (0, ""));
    assert!(files_named(&tmp, "e").contains(&format!("{}.pdb", "e".repeat(246))));
}

/// makeblastdb removes the names of an existing database with `Remove` of a `CFile`, which
/// removes a directory with its contents (`CDirEntry::Remove` with `eRecursive`), and gives a
/// volume file its final name with `CDirEntry::Rename` with `fRF_Overwrite`, which removes what is
/// there the same way (makeblastdb 2.17.0, the official Linux x64 release, probe of 2026-11-08,
/// cases `*_dir_full_2seq`, `pdb_symlink_dir_2seq`): a directory with contents, read-only parts
/// included, at the LMDB names `db.pdb`, `db.pdb-lock`, `db.ptf-lock` (removals that make the log
/// say "Deleted existing ..."), at `db.00.pdb` (an LMDB name of a volume, not counted) or at the
/// volume name `db.pin` (no database is found there; the rename removes it) is gone and the build
/// ends normally. A symbolic link at `db.pdb` is removed and its target kept.
#[test]
fn a_directory_at_a_name_of_the_database_is_removed_with_its_contents() {
    let tail = "Maximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in \
                <S> seconds.\n\n\n";
    let built = [
        "db.pdb", "db.phr", "db.pin", "db.pjs", "db.pot", "db.psq", "db.ptf", "db.pto",
    ];
    let mut cases = vec![
        ("db.pdb", true, false),
        ("db.pdb-lock", true, false),
        ("db.ptf-lock", true, false),
        ("db.00.pdb", false, false),
        ("db.pin", false, false),
    ];
    if cfg!(unix) {
        cases.push(("db.pdb", true, true));
    }
    for (name, deleted, link) in cases {
        let tmp = TempDir::unique("writedb-dirname");
        let two = tmp.join("two.fa");
        std::fs::write(
            &two,
            ">seq1 first\nMKVLAAGIVGLLLAAPAQA\n>seq2 second\nMKKLLPTAAAGLLLLAAQPAMA\n",
        )
        .unwrap();
        let dir = if link {
            tmp.join("target")
        } else {
            tmp.join(name)
        };
        std::fs::create_dir_all(dir.join("inner").join("deeper")).unwrap();
        std::fs::write(dir.join("inner").join("deeper").join("f"), b"x").unwrap();
        std::fs::write(dir.join("a"), b"a").unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let mode = |path: PathBuf, mode| {
                std::fs::set_permissions(path, std::fs::Permissions::from_mode(mode)).unwrap()
            };
            if link {
                std::os::unix::fs::symlink("target", tmp.join(name)).unwrap();
            } else {
                mode(dir.join("a"), 0o444);
                mode(dir.join("inner"), 0o555);
                mode(dir.clone(), 0o555);
            }
        }
        let (status, log, messages) =
            makedb_version(&two.to_string_lossy(), &base_in(&tmp, "db"), "3GB", b"", 5);
        assert_eq!((status, messages.as_str()), (0, ""), "{name}");
        let head = if deleted {
            LOG_HEAD.replace(
                "Keep MBits",
                &format!(
                    "Deleted existing Protein BLAST database named {}\nKeep MBits",
                    logged_db_name(&log)
                ),
            )
        } else {
            LOG_HEAD.to_string()
        };
        assert_eq!(
            String::from_utf8(log_with_markers(log.as_bytes())).unwrap(),
            format!("{head}{tail}"),
            "{name}"
        );
        assert_eq!(files_named(&tmp, "db"), built, "{name}");
        for file in built {
            let meta = std::fs::symlink_metadata(tmp.join(file)).unwrap();
            assert!(meta.file_type().is_file(), "{name}: {file}");
        }
        if link {
            assert!(dir.join("a").is_file() && dir.join("inner/deeper/f").is_file());
        }
    }
}

/// The directory of the output name is made as makeblastdb makes it
/// (2.17.0): `-out sub/` is the database `sub` and makes no directory;
/// missing directories are made; and for `-out nodir/../db` makeblastdb makes
/// the normalized path (nothing: it exists) and then fails on the path as it
/// was given, which does not resolve, before it writes a line of the log.
#[test]
fn directories_of_the_output_name() {
    let fasta = prot_fasta();
    let tmp = TempDir::unique("writedb-dirs");
    let sep = std::path::MAIN_SEPARATOR;

    let (status, _, messages) = makedb(
        &fasta,
        &format!("{}{sep}", base_in(&tmp, "sub")),
        "3GB",
        b"",
    );
    assert_eq!((status, messages.as_str()), (0, ""));
    assert_eq!(
        files_named(&tmp, "sub"),
        ["sub.phr", "sub.pin", "sub.pjs", "sub.psq"]
    );

    let nested = tmp.join("a").join("b");
    let out = nested.join("db").to_string_lossy().into_owned();
    let (status, _, messages) = makedb(&fasta, &out, "3GB", b"");
    assert_eq!((status, messages.as_str()), (0, ""));
    assert_eq!(
        files_named(&nested, "db."),
        ["db.phr", "db.pin", "db.pjs", "db.psq"]
    );
    #[cfg(unix)]
    {
        // The directories get the mode rwxr-xr-x whatever the umask.
        use std::os::unix::fs::PermissionsExt;
        for dir in [tmp.join("a"), nested.clone()] {
            let mode = std::fs::metadata(&dir).unwrap().permissions().mode();
            assert_eq!(mode & 0o7777, 0o755, "{}", dir.display());
        }
    }

    // On Windows the system resolves `nodir\..` without looking at `nodir`.
    #[cfg(unix)]
    {
        for (given, name, made, not_made) in [
            ("nodir/../db", "..", None, "nodir"),
            ("x/b/../c/db", "c", Some("x/c"), "x/b"),
        ] {
            let out = format!("{}/{given}", tmp.display());
            let (status, log, messages) = makedb(&fasta, &out, "3GB", b"");
            assert_eq!(
                (status, log.as_str(), messages),
                (
                    255,
                    "",
                    create_directories_report(
                        1069,
                        &format!("You do not have write permissions on '{name}'")
                    )
                ),
                "{given}"
            );
            if let Some(made) = made {
                assert!(tmp.join(made).is_dir(), "{given}");
                assert!(files_named(&tmp.join(made), "").is_empty(), "{given}");
            }
            assert!(!tmp.join(not_made).exists(), "{given}");
        }
        assert!(files_named(&tmp, "db.").is_empty());
    }
}

/// An output directory that exists and cannot be written to stops the build before the
/// log, with makeblastdb's message, exit status 255 and no file, as in NCBI's
/// `CBuildDatabase_WriteToInvalidPathUnix` (`/dev/null`, whose directory is `/dev`).
// NCBI unit test (598d8ae6): c++/src/objtools/blast/seqdb_writer/unit_test/writedb_unit_test.cpp:2511-2522 CBuildDatabase_WriteToInvalidPathUnix
#[cfg(unix)]
#[test]
fn an_existing_directory_without_write_permission_stops_the_build_before_the_log() {
    use std::os::unix::fs::PermissionsExt;
    let fasta = prot_fasta();
    let tmp = TempDir::unique("writedb-rodir");
    let ro = tmp.join("ro");
    std::fs::create_dir(&ro).unwrap();
    std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
    // A process that can create a file in a 0555 directory (root, CAP_DAC_OVERRIDE) has
    // nothing to test here.
    if std::fs::File::create(ro.join("probe")).is_ok() {
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
        return;
    }
    for (out, name) in [
        (ro.join("db").to_string_lossy().into_owned(), "ro"),
        ("/dev/null".to_string(), "dev"),
    ] {
        let (status, log, messages) = makedb(&fasta, &out, "3GB", b"");
        assert_eq!(
            (status, log.as_str(), messages),
            (
                255,
                "",
                create_directories_report(
                    1069,
                    &format!("You do not have write permissions on '{name}'")
                )
            ),
            "{out}"
        );
    }
    assert!(files_named(&ro, "").is_empty());
    assert!(!Path::new("/dev/null.pin").exists() && !Path::new("/dev/null.pal").exists());
    std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
}

/// More than 100 volumes are renamed with leading zeros when the database
/// is closed. The names are makeblastdb's (2.17.0, 1,001 volumes): the
/// volumes below 100 get four digits, those from 100 to 999 keep their three
/// digits behind two zeros, and those from 1,000 keep their name.
#[test]
fn more_than_a_hundred_volumes_get_makeblastdb_s_names() {
    let tmp = TempDir::unique("writedb-volumes");
    let mut db = WriteDb::new(
        base_in(&tmp, "db").as_bytes(),
        true,
        b"t",
        b"Oct 12, 2026  9:00 PM",
        1,
        DbVersion::V4,
        LINUX,
        Indices::default(),
    );
    for i in 0..1001 {
        let bioseq = Bioseq {
            local_id: (i + 1).to_string(),
            title: format!("p{i}").into_bytes(),
            is_aa: true,
            length: 2,
            seq_data: Some(SeqData::Ncbieaa(b"MK".to_vec())),
            parsed: None,
            delta_fix: None,
        };
        db.extract_bioseq_deflines(&bioseq);
        db.add_sequence(bioseq).unwrap();
    }
    db.close().unwrap();
    let files = files_named(&tmp, "db.");
    assert_eq!(files.len(), 3 * 1001 + 1);
    for name in [
        "db.0000.pin",
        "db.0099.psq",
        "db.00100.phr",
        "db.00999.pin",
        "db.1000.psq",
        "db.pal",
    ] {
        assert!(files.iter().any(|file| file == name), "{name}");
    }
    let alias = std::fs::read_to_string(tmp.join("db.pal")).unwrap();
    let list = alias
        .lines()
        .find_map(|line| line.strip_prefix("DBLIST "))
        .unwrap();
    let volumes: Vec<&str> = list.split(' ').collect();
    assert_eq!(volumes.len(), 1001);
    assert_eq!(volumes[..2], ["db.0000", "db.0001"]);
    assert_eq!(volumes[99..101], ["db.0099", "db.00100"]);
    assert_eq!(volumes[999..], ["db.00999", "db.1000"]);
}

/// A log whose pipe closes after `lines` lines (flushes): from then on every write and flush
/// fails as on a pipe whose reader has closed.
#[cfg(not(windows))]
pub(super) struct ClosedAfter {
    lines: usize,
    /// The lines written (flushed).
    pub(super) flushed: usize,
    /// The bytes written.
    pub(super) log: Vec<u8>,
}

#[cfg(not(windows))]
impl ClosedAfter {
    pub(super) fn new(lines: usize) -> Self {
        Self {
            lines,
            flushed: 0,
            log: Vec::new(),
        }
    }
}

#[cfg(not(windows))]
impl std::io::Write for ClosedAfter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.flushed == self.lines {
            return Err(std::io::ErrorKind::BrokenPipe.into());
        }
        self.log.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if self.flushed == self.lines {
            return Err(std::io::ErrorKind::BrokenPipe.into());
        }
        self.flushed += 1;
        Ok(())
    }
}

/// One nucleotide build of `input` into `base` (version 5, title "t") whose log is `log`: the exit
/// status and the standard error stream.
#[cfg(not(windows))]
fn makedb_logged(input: &str, base: &str, log: &mut dyn std::io::Write) -> (i32, Vec<u8>) {
    let words: Vec<String> = ["-in", input, "-dbtype", "nucl", "-out", base, "-title", "t"]
        .iter()
        .map(|word| word.to_string())
        .collect();
    let args = parse_makedb_words(&words);
    let now = time_of("Oct 12, 2026  9:00 PM");
    let mut err = Vec::new();
    let status = run_with(
        &args,
        &ApplicationSettings::default(),
        Some(&now),
        LINUX,
        &mut std::io::empty(),
        log,
        &mut err,
    );
    (status, err)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1114
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1440-1467
/// A pipe whose reader has closed ends the build at the line of the log that meets it, with
/// LOSAT's text of a failed write and exit status 6 (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception
/// 10, the Owner's answer 「Q-RGT-PIPE=A」 of 2026-12-04; NCBI BLAST+ 2.17.0 is ended there by
/// SIGPIPE, probes of 2026-11-24). The lines of
/// a build: four of the constructor, then (an existing database removed) "Keep MBits",
/// "Maximum file size", "Adding sequences from FASTA" and the two of `EndBuild`. Up to "Maximum
/// file size" no file of the build is made, as in NCBI; at "Adding sequences" the volume is still
/// open (NCBI's ended process also leaves LMDB's lock files, and its file streams still hold the
/// bytes of a small input); after the close of `EndBuild` the volume's files are complete and no
/// metadata file is written, as in NCBI. An existing database of the name is removed after the
/// fourth line.
#[cfg(not(windows))]
#[test]
fn a_closed_pipe_ends_the_build_at_its_line() {
    let tmp = TempDir::unique("closed-pipe");
    let input = base_in(&tmp, "in.fa");
    std::fs::write(
        &input,
        ">s1 one\nACGTACGTACGTAGCTAGCTAGCTAGCATCGATCG\n>s2 two\nTTGACCGGTTAACCGGTTAAGGCC\n",
    )
    .unwrap();
    let complete = [
        "db.ndb", "db.nhr", "db.nin", "db.not", "db.nsq", "db.ntf", "db.nto",
    ];
    let open_volume = ["db.00.nhr", "db.00.nin", "db.00.nsq", "db.ndb", "db.ntf"];
    let cases: [&[&str]; 9] = [
        &[],
        &[],
        &[],
        &[],
        &[],
        &[],
        &open_volume,
        &complete,
        &complete,
    ];
    for (lines, files) in cases.iter().enumerate() {
        let dir = tmp.join(format!("k{lines}"));
        let base = dir.join("db").to_string_lossy().into_owned();
        let mut log = ClosedAfter::new(lines);
        let (status, err) = makedb_logged(&input, &base, &mut log);
        assert_eq!(status, 6, "{lines} lines");
        assert_eq!(String::from_utf8_lossy(&err), FAILED_WRITE, "{lines} lines");
        assert_eq!(log.flushed, lines);
        assert_eq!(files_named(&dir, "db"), *files, "{lines} lines");
    }
    // The ninth line is the last one: the build ends as with an open pipe, its metadata file
    // written.
    let dir = tmp.join("k9");
    let base = dir.join("db").to_string_lossy().into_owned();
    let mut log = ClosedAfter::new(9);
    assert_eq!(makedb_logged(&input, &base, &mut log), (0, Vec::new()));
    assert_eq!(log.flushed, 9);
    assert!(log.log.ends_with(b"seconds.\n\n\n"));
    assert!(files_named(&dir, "db").contains(&"db.njs".to_string()));

    // An existing database: closed before "Sequence type" it stays, closed at the line that
    // reports its removal it is gone and nothing new is made.
    for (lines, kept) in [(3, true), (4, false)] {
        let dir = tmp.join(format!("old{lines}"));
        let base = dir.join("db").to_string_lossy().into_owned();
        assert_eq!(makedb_logged(&input, &base, &mut Vec::new()).0, 0);
        let old = files_named(&dir, "db");
        let mut log = ClosedAfter::new(lines);
        assert_eq!(
            makedb_logged(&input, &base, &mut log),
            (6, FAILED_WRITE.as_bytes().to_vec())
        );
        let left = files_named(&dir, "db");
        assert_eq!(left == old, kept, "{lines} lines: {left:?}");
        assert!(kept || left.is_empty(), "{lines} lines: {left:?}");
    }
}

/// The parsed `losat makeblastdb` arguments of a makeblastdb command line (the
/// words after the program's name), read as the command line's `dispatch::read_argv` reads them
/// for a caller without a start: NCBI's reader of the program and LOSAT's refusals
/// (`cli::reader::read_args`), then the program's options (`MakedbArgs::from_args`).
pub(super) fn parse_makedb_words(words: &[String]) -> MakedbArgs {
    use crate::blastinput::ncbi_environment::DiagTarget;
    use crate::cli::reader::{read_args, Caller};
    use std::ffi::OsString;
    let mut argv = vec![OsString::from("losat"), OsString::from("makeblastdb")];
    argv.extend(words.iter().map(OsString::from));
    let (_, args) = read_args(&argv, Caller::NoStart, &DiagTarget::Stderr, None)
        .unwrap_or_else(|error| panic!("{words:?}: {error}"));
    MakedbArgs::from_args(&args).unwrap_or_else(|error| panic!("{words:?}: {error:?}"))
}

/// FNV-1a, 64 bits.
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// A stream or log of a run with the markers of `makeblastdb_v5_cases.rs`: the output
/// directory `dir` as `<D>`, the build time as `<T>`, the seconds of the timed line as `<S>`.
/// On Windows the directory's `\` are written as `/`, as in the recorded Linux runs.
fn v5_markers(bytes: &[u8], dir: &str) -> Vec<u8> {
    let mut text = replace_bytes(bytes, dir.as_bytes(), b"<D>");
    if cfg!(windows) {
        text = replace_bytes(&text, b"\\", b"/");
        text = replace_bytes(&text, dir.replace('\\', "/").as_bytes(), b"<D>");
    }
    let lines: Vec<Vec<u8>> = text
        .split(|&b| b == b'\n')
        .map(|line| {
            let line_text = String::from_utf8_lossy(line);
            const BUILDING: &str = "Building a new DB, current time: ";
            if line_text.starts_with(BUILDING) {
                format!("{BUILDING}<T>").into_bytes()
            } else if let (Some(at), true) = (
                line_text.find(" sequences in "),
                line_text.ends_with(" seconds."),
            ) {
                format!("{} sequences in <S> seconds.", &line_text[..at]).into_bytes()
            } else {
                line.to_vec()
            }
        })
        .collect();
    lines.join(&b'\n')
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1963-2014
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
/// `stderr`, NCBI's text from Linux of a run whose `-in` names an alias file with an `OIDLIST`
/// value that starts with `/`, as NCBI's code writes it on Windows in the form of `v5_markers`
/// (`\` written as `/`): a value starting with `/` is not absolute there, so NCBI joins it with
/// `\` (`SeqDB_CombinePath` changes no separator of the value) to the alias file's directory and,
/// where that names no file and `DBLIST` names a volume, to the directory of the first volume it
/// names (`seqdb::alias::compute_masks`: `vol_names`; the volumes of these rows are beside their
/// alias files' names), where on Linux the text quotes the value alone.
fn oid_list_path_on_windows(stderr: &[u8], words: &[String]) -> Vec<u8> {
    let input = words
        .iter()
        .position(|word| word == "-in")
        .and_then(|at| words.get(at + 1));
    let alias = input.and_then(|input| {
        ["pal", "nal"]
            .iter()
            .map(|ext| PathBuf::from(format!("{input}.{ext}")))
            .find(|path| path.is_file())
    });
    let Some(alias) = alias else {
        return stderr.to_vec();
    };
    let text = std::fs::read_to_string(&alias).unwrap();
    let key = |name: &str| {
        text.lines()
            .find_map(|line| line.strip_prefix(name)?.strip_prefix(' '))
            .map(str::trim)
    };
    let (Some(list), Some(volumes)) = (key("OIDLIST"), key("DBLIST")) else {
        return stderr.to_vec();
    };
    if !list.starts_with('/') {
        return stderr.to_vec();
    }
    let names: Vec<PathBuf> = volumes
        .split_whitespace()
        .map(|name| alias.parent().unwrap().join(name))
        .collect();
    let volume = names.iter().find(|name| {
        ["pin", "nin"]
            .iter()
            .any(|ext| PathBuf::from(format!("{}.{ext}", name.display())).is_file())
    });
    let directory = match volume {
        Some(volume) => volume.parent().unwrap(),
        None => alias.parent().unwrap(),
    };
    let directory = std::fs::canonicalize(directory).unwrap();
    let directory = directory.to_string_lossy();
    // Without the `\\?\` of a drive's path that Windows puts on `canonicalize`'s result.
    let directory = directory
        .strip_prefix(r"\\?\")
        .filter(|plain| plain.as_bytes().get(1) == Some(&b':'))
        .unwrap_or(&directory);
    replace_bytes(
        stderr,
        format!("'{list}'").as_bytes(),
        format!("'{}/{list}'", directory.replace('\\', "/")).as_bytes(),
    )
}

/// Replays a case of `makeblastdb_v5_cases.rs` through the parser and `run_with` in a directory
/// of its own: every run's exit status and streams, the log file and every file are
/// makeblastdb's (the date of the database is the recorded one).
fn run_v5_case(case: &V5Case) {
    let name = case.name;
    let tmp = TempDir::unique(&format!("writedb-v5-{name}"));
    let dir = tmp.to_string_lossy().into_owned();
    let now = time_of(if case.date.is_empty() {
        "Oct 12, 2026  9:00 PM"
    } else {
        case.date
    });
    let show = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    for (k, run) in case.runs.iter().enumerate() {
        let words: Vec<String> = run
            .words
            .iter()
            .map(|word| match word.replace("{D}", &dir) {
                // makeblastdb's null device on Windows is `NUL`; `/dev/null` names it on Unix.
                null if cfg!(windows) && null == "/dev/null" => "NUL".to_string(),
                word => word,
            })
            .collect();
        let args = parse_makedb_words(&words);
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = run_with(
            &args,
            &ApplicationSettings::default(),
            Some(&now),
            LINUX,
            &mut std::io::empty(),
            &mut out,
            &mut err,
        );
        let (out, err) = (v5_markers(&out, &dir), v5_markers(&err, &dir));
        // NCBI's standard error in LOSAT's words (`crate::wording::losat_bytes`).
        let expected_err = crate::wording::losat_bytes(run.stderr);
        let expected_err = if cfg!(windows) {
            oid_list_path_on_windows(&expected_err, &words)
        } else {
            expected_err.into_owned()
        };
        assert!(
            expected_err == err,
            "{name} run {k}: standard error\n{}\nexpected\n{}",
            show(&err),
            show(&expected_err)
        );
        assert!(
            out == run.stdout,
            "{name} run {k}: standard output\n{}\nexpected\n{}",
            show(&out),
            show(run.stdout)
        );
        assert_eq!(status, run.status, "{name} run {k}: exit status");
    }
    let log = std::fs::read(tmp.join("mk.log"))
        .ok()
        .map(|log| v5_markers(&log, &dir));
    // NCBI's log in LOSAT's words (`crate::wording::losat_bytes`).
    let expected_log = case.log.map(crate::wording::losat_bytes);
    assert!(
        log.as_deref() == expected_log.as_deref(),
        "{name}: log file\n{:?}\nexpected\n{:?}",
        log.as_deref().map(show),
        case.log.map(show)
    );
    let mut written: Vec<String> = std::fs::read_dir(&tmp)
        .unwrap()
        .map(|entry| entry.unwrap())
        .filter(|entry| entry.file_type().unwrap().is_file())
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .filter(|file| file != "mk.log")
        .collect();
    written.sort();
    let expected: Vec<&str> = case.files.iter().map(|(file, _)| *file).collect();
    assert_eq!(written, expected, "{name}: files");
    for (file, content) in case.files {
        let actual = mask_column_date(file, std::fs::read(tmp.join(file)).unwrap());
        match content {
            Expected::Bytes(bytes) => assert!(
                actual == *bytes,
                "{name}: {file}: {} bytes written, {} expected; first difference at byte {:?}",
                actual.len(),
                bytes.len(),
                actual.iter().zip(*bytes).position(|(a, b)| a != b)
            ),
            Expected::Digest(len, digest) => assert_eq!(
                (actual.len(), fnv1a(&actual)),
                (*len, *digest),
                "{name}: {file}: size and FNV-1a"
            ),
        }
    }
}

/// The index file of a column (`.?aa`, `.?ba`, ...: a `p` or `n`, the column's letter, `a`) with
/// the creation time it stores (the second string after the 32 bytes of its head) as `<C>`, as
/// the cases have it; another file as it is.
pub(super) fn mask_column_date(file: &str, mut bytes: Vec<u8>) -> Vec<u8> {
    let extension = file.rsplit('.').next().unwrap_or("").as_bytes();
    let is_column_index = extension.len() == 3
        && matches!(extension[0], b'p' | b'n')
        && extension[2] == b'a'
        && crate::writedb::column::COLUMN_LETTERS.contains(&extension[1]);
    if !is_column_index || bytes.len() < 34 {
        return bytes;
    }
    let title_len = usize::from(bytes[32]);
    let at = 33 + title_len;
    let date_len = usize::from(bytes[at]);
    assert!(
        title_len < 64 && date_len < 64,
        "{file}: a column head of short strings"
    );
    bytes.splice(at..at + 1 + date_len, *b"\x03<C>");
    bytes
}

fn run_v5_cases(prefix: &str) {
    let cases: Vec<&V5Case> = V5_CASES
        .iter()
        .filter(|case| case.name.starts_with(prefix))
        .collect();
    assert!(!cases.is_empty(), "no case {prefix}*");
    for case in cases {
        run_v5_case(case);
    }
}

/// `-logfile` as makeblastdb 2.17.0 has it: a new file and two runs appending to one (the log
/// and the messages, nothing on the standard streams), `/dev/null` (`NUL` on Windows), `-` (the
/// standard streams, as without `-logfile`), a warning and an error that go to the file, the
/// empty name (exit status 1, nothing shown) and a file in a missing directory.
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn logfile_runs_as_makeblastdb() {
    run_v5_cases("L_");
}

/// Several files in one `-in` as makeblastdb 2.17.0 has them: the default title is the whole
/// value, a quoted name, a record without data in the second file, a missing and an empty
/// second file.
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn several_input_files_run_as_makeblastdb() {
    run_v5_cases("M_");
}

/// The metadata file of version 5 (every field and the list of files, the LMDB and lookup
/// files included) for protein and nucleotide databases of one volume and of several.
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn the_metadata_files_of_version_5_are_makeblastdb_s() {
    run_v5_cases("J_");
}

/// `-metadata_output_prefix` as makeblastdb 2.17.0 has it: the prefix before each name of the
/// metadata's `files`, with a separator added when it has none (`x`) and not when it has one
/// (`/data/blast/`), nothing for the empty value, every volume and the alias file of a database
/// of several volumes, version 4, a nucleotide database, and a quote, a backslash, a tab and
/// UTF-8 in the value (line RG item D3a).
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
#[cfg_attr(
    windows,
    ignore = "the separator added is `\\` on Windows (makeblastdb's too); the runs recorded are Linux's"
)]
fn metadata_output_prefix_runs_as_makeblastdb() {
    run_v5_cases("P_");
}

/// `-oid_masks` as makeblastdb 2.17.0 has it: the OID mask file of each volume (`.pxm`, `.nxm`)
/// whose bit is 0 for a sequence whose ids but GIs are all predicted RefSeq accessions, with and
/// without `-parse_seqids`, the values 0 and 2 (no file), -1 and `0x01`, a database without models,
/// several volumes, version 4 with a GI alone (a model) and the accession guide's warnings that
/// the mask posts again, for every id (line RG item D3b).
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn oid_masks_runs_as_makeblastdb() {
    run_v5_cases("O_");
}

/// `-input_type blastdb` as makeblastdb 2.17.0 has it: copies of databases of version 5 and 4 into
/// either version (sequences with ambiguities, taxids, GIs, local ids, several definition lines,
/// a source without parsed ids), several volumes in and out, several names (sorted, a name twice),
/// the mask algorithms (two of one program, an `other` one, `-mask_data` beside them, an id taken
/// by another name), `-taxid`, `-taxid_map`, `-hash_index`, `-logfile`, `-oid_masks`, a PIG and
/// membership bits, and the refusals of the command line (line RG item D3c).
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn blastdb_input_runs_as_makeblastdb() {
    run_v5_cases("B_");
}

/// `-randomize` as makeblastdb 2.17.0 has it, run at a fixed instant (the seed: the date stored,
/// in UTC): the copies of `-input_type blastdb` in the order of NCBI's shuffle, of versions 5 and
/// 4, protein and nucleotide, several definition lines, several volumes in and out, two names and
/// mixed algorithms, `-hash_index` and `-oid_masks`, a PIG, alias files with an OID list and a
/// range, 289 and 5,002 sequences, and the error for another input type (line RG item D3d).
#[test]
#[cfg_attr(
    target_os = "wasi",
    ignore = "runs makeblastdb on files named from the working directory (tests/...): a WASI module has none, the runner preopens /"
)]
fn randomize_runs_as_makeblastdb() {
    run_v5_cases("R_");
}

/// `-in` files that exist and cannot be opened, as makeblastdb 2.17.0 has them (also a compressed
/// name, sw8 probe 2026-11-13): after the warning that the file does "NOT appear to be FASTA",
/// the build skips it, without its "Adding sequences" line, and ends with exit status 0; a build
/// of such files alone ends with "No volumes were created." and writes no file.
#[cfg(unix)]
#[test]
fn input_files_that_cannot_be_opened_are_skipped() {
    use std::os::unix::fs::PermissionsExt;
    let tmp = TempDir::unique("writedb-unreadable");
    let locked = base_in(&tmp, "locked.fa");
    let locked_gz = base_in(&tmp, "locked.fa.gz");
    for path in [&locked, &locked_gz] {
        std::fs::write(path, b">l\nMKV\n").unwrap();
        std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o000)).unwrap();
    }
    if std::fs::File::open(&locked).is_ok() {
        // A user who reads every file (root): there is no file that cannot be opened.
        return;
    }
    let warning = |name: &str| {
        format!(
            "Warning: [makeblastdb] \nInput file {name} does NOT appear to be FASTA (processing \
             anyway).\nAdvise validating database with 'blastdbcheck -dbtype [prot|nucl] -db \
             ${{DBNAME}}'\n\n"
        )
    };
    let build = |input: &str, dir: &TempDir, version: &str| {
        let words: Vec<String> = [
            "-in",
            input,
            "-dbtype",
            "prot",
            "-out",
            &base_in(dir, "db"),
            "-title",
            "t",
            "-blastdb_version",
            version,
        ]
        .iter()
        .map(|word| word.to_string())
        .collect();
        let args = parse_makedb_words(&words);
        let now = time_of("Oct 12, 2026  9:00 PM");
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = run_with(
            &args,
            &ApplicationSettings::default(),
            Some(&now),
            LINUX,
            &mut std::io::empty(),
            &mut out,
            &mut err,
        );
        let out = String::from_utf8_lossy(&out).into_owned();
        (status, out, String::from_utf8_lossy(&err).into_owned())
    };
    for version in ["4", "5"] {
        // Read after the readable file and before it: the database is that file's.
        let alone = TempDir::unique("writedb-unreadable-alone");
        let (status, out, err) = build("tests/writedb_v5/a.fa", &alone, version);
        assert_eq!((status, err.as_str()), (0, ""), "v{version}");
        let expected = files_named(&alone, "db.");
        for (input, skipped) in [
            (format!("tests/writedb_v5/a.fa {locked}"), &locked),
            (format!("{locked_gz} tests/writedb_v5/a.fa"), &locked_gz),
        ] {
            let dir = TempDir::unique("writedb-unreadable-mixed");
            let (status, out_mixed, err) = build(&input, &dir, version);
            assert_eq!(status, 0, "v{version} {input}: {err}");
            assert_eq!(err, warning(skipped), "v{version} {input}");
            assert_eq!(
                out_mixed
                    .matches("Adding sequences from FASTA; added 2 sequences in ")
                    .count(),
                1,
                "v{version} {input}: {out_mixed}"
            );
            assert_eq!(
                out_mixed.lines().count(),
                out.lines().count(),
                "v{version} {input}"
            );
            assert_eq!(files_named(&dir, "db."), expected, "v{version} {input}");
            for name in &expected {
                assert!(
                    std::fs::read(dir.join(name)).unwrap()
                        == std::fs::read(alone.join(name)).unwrap(),
                    "v{version} {input}: {name}"
                );
            }
        }
        // Only files that cannot be opened.
        let dir = TempDir::unique("writedb-unreadable-only");
        let (status, out, err) = build(&format!("{locked} {locked_gz}"), &dir, version);
        assert_eq!(status, 0, "v{version}: {err}");
        assert_eq!(err, warning(&locked) + &warning(&locked_gz), "v{version}");
        assert!(
            out.ends_with("Maximum file size: 3000000000B\n\nNo volumes were created.\n\n"),
            "v{version}: {out}"
        );
        assert!(!out.contains("Adding sequences"), "v{version}: {out}");
        assert_eq!(files_named(&dir, "db."), Vec::<String>::new(), "v{version}");
    }
}

/// Runs a case of `makeblastdb_parse_cases.rs` through the parser and `run_with` in a directory
/// of its own, its input written there: the exit status, the streams and every file are
/// makeblastdb's (the date of the database is the recorded one).
fn run_parse_case(case: &ParseCase) {
    let name = case.name;
    let tmp = TempDir::unique(&format!("writedb-parse-{name}"));
    let dir = tmp.to_string_lossy().into_owned();
    std::fs::write(tmp.join("in.fa"), case.input).unwrap();
    if let Some(taxmap) = case.taxmap {
        std::fs::write(tmp.join("in.taxmap"), taxmap).unwrap();
    }
    let mut words = vec!["-in".to_string(), format!("{dir}/in.fa")];
    words.extend(case.words.iter().map(|word| word.replace("{D}", &dir)));
    let args = parse_makedb_words(&words);
    let now = time_of(case.date);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = run_with(
        &args,
        &ApplicationSettings::default(),
        Some(&now),
        LINUX,
        &mut std::io::empty(),
        &mut out,
        &mut err,
    );
    let show = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    let (out, err) = (v5_markers(&out, &dir), v5_markers(&err, &dir));
    // NCBI's standard error in LOSAT's words (`crate::wording::losat_bytes`).
    assert!(
        crate::wording::losat_bytes(case.stderr) == err,
        "{name}: standard error\n{}",
        show(&err)
    );
    assert!(
        out == case.stdout,
        "{name}: standard output\n{}\nexpected\n{}",
        show(&out),
        show(case.stdout)
    );
    assert_eq!(status, case.status, "{name}: exit status");
    let mut written: Vec<String> = std::fs::read_dir(&tmp)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|file| file != "in.fa" && file != "in.taxmap")
        .collect();
    written.sort();
    let expected: Vec<&str> = case.files.iter().map(|(file, _)| *file).collect();
    assert_eq!(written, expected, "{name}: files");
    for (file, content) in case.files {
        let actual = std::fs::read(tmp.join(file)).unwrap();
        match content {
            Expected::Bytes(bytes) => assert!(
                actual == *bytes,
                "{name}: {file}: {} bytes written, {} expected; first difference at byte {:?}",
                actual.len(),
                bytes.len(),
                actual.iter().zip(*bytes).position(|(a, b)| a != b)
            ),
            Expected::Digest(len, digest) => assert_eq!(
                (actual.len(), fnv1a(&actual)),
                (*len, *digest),
                "{name}: {file}: size and FNV-1a"
            ),
        }
    }
}

/// Version 5 databases with `-parse_seqids` as makeblastdb 2.17.0 writes them (makedb-v5 S3c):
/// the acc2oid keys of every kind of Seq-id (`x_InsertEntry`) and the `.pos` file, GI-only
/// sequences before the first sequence with keys and after the last one (the `.pos` offsets
/// start with the first such sequence's ids; N is the last one's OID + 1; no `.pos` without
/// keys), ids of 250-509 bytes (the `0xFF` + Uint4 length form), several volumes (one `.pdb` and
/// `.pos` with the database's OIDs), `-hash_index` and `-taxid_map` with them; the same ids in
/// version 4.
#[test]
fn parse_seqids_databases_are_makeblastdb_s() {
    assert_eq!(PARSE_CASES.len(), 9);
    for case in PARSE_CASES {
        run_parse_case(case);
    }
}

/// A stream with the build tree of an `NCBI C++ Exception` report masked (makedb-v5 DECISIONS
/// 29: LOSAT names the official release's tree, the conda makeblastdb its own).
fn build_tree_masked(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    let mut rest = bytes;
    const HEAD: &[u8] = b"    T0 \"";
    while let Some(at) = rest.windows(HEAD.len()).position(|w| w == HEAD) {
        out.extend_from_slice(&rest[..at + HEAD.len()]);
        rest = &rest[at + HEAD.len()..];
        if let Some(src) = rest.windows(5).position(|w| w == b"/src/") {
            out.extend_from_slice(b"<BUILD>");
            rest = &rest[src..];
        }
    }
    out.extend_from_slice(rest);
    out
}

/// Runs a case of `makeblastdb_fix_cases.rs` through the parser and `run_with` in a directory of
/// its own, with its input file, standard input and directory: the exit status and the streams
/// are makeblastdb's, and after a successful run every file (the date of the database is the
/// recorded one; the files left by a failed run are not compared, makedb-v5 DECISIONS 11).
fn run_fix_case(case: &FixCase) {
    let name = case.name;
    let tmp = TempDir::unique(&format!("writedb-fix-{name}"));
    let dir = tmp.to_string_lossy().into_owned();
    std::fs::write(tmp.join("in.fa"), case.input).unwrap();
    if case.mapdir {
        std::fs::create_dir(tmp.join("mapdir")).unwrap();
    }
    let words: Vec<String> = case
        .words
        .iter()
        .map(|word| word.replace("{D}", &dir))
        .collect();
    let args = parse_makedb_words(&words);
    let now = time_of(if case.date.is_empty() {
        "Oct 30, 2026  9:00 PM"
    } else {
        case.date
    });
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let mut stdin = case.stdin;
    let status = run_with(
        &args,
        &ApplicationSettings::default(),
        Some(&now),
        LINUX,
        &mut stdin,
        &mut out,
        &mut err,
    );
    let show = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    let err = build_tree_masked(&v5_markers(&err, &dir));
    let out = v5_markers(&out, &dir);
    // A directory as the map: Unix and WASI open it (`ifstream::open`, `File::open`) and read an
    // empty map, which is what the case expects; Windows refuses to open a directory, so there the
    // map is "File is not accessible", as for any file that cannot be opened (NCBI's own
    // answer on Windows is not measured).
    if case.mapdir && !cfg!(any(unix, target_os = "wasi")) {
        assert_eq!(status, 1, "{name}: exit status");
        assert!(
            show(&err).contains("Argument \"taxid_map\". File is not accessible:  `<D>/mapdir'"),
            "{name}: standard error\n{}",
            show(&err)
        );
        return;
    }
    assert!(
        // NCBI's standard error in LOSAT's words (`crate::wording::losat_bytes`).
        crate::wording::losat_bytes(&build_tree_masked(case.stderr)) == err,
        "{name}: standard error\n{}\nexpected\n{}",
        show(&err),
        show(case.stderr)
    );
    assert!(
        out == case.stdout,
        "{name}: standard output\n{}\nexpected\n{}",
        show(&out),
        show(case.stdout)
    );
    assert_eq!(status, case.status, "{name}: exit status");
    if case.status != 0 {
        return;
    }
    let mut written: Vec<String> = std::fs::read_dir(&tmp)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|file| file != "in.fa" && file != "mapdir")
        .collect();
    written.sort();
    let expected: Vec<&str> = case.files.iter().map(|(file, _)| *file).collect();
    assert_eq!(written, expected, "{name}: files");
    for (file, content) in case.files {
        let actual = std::fs::read(tmp.join(file)).unwrap();
        match content {
            Expected::Bytes(bytes) => assert!(
                actual == *bytes,
                "{name}: {file}: {} bytes written, {} expected; first difference at byte {:?}",
                actual.len(),
                bytes.len(),
                actual.iter().zip(*bytes).position(|(a, b)| a != b)
            ),
            Expected::Digest(len, digest) => assert_eq!(
                (actual.len(), fnv1a(&actual)),
                (*len, *digest),
                "{name}: {file}: size and FNV-1a"
            ),
        }
    }
}

/// Plain FASTA ids with a control byte or a byte from 0x80 up are not valid local ids in the
/// second parse (`CSeq_id_find_pred`, Seq_id.cpp:77-86): the definition lines keep the first
/// parse's ids, so the database files, the messages and the duplicate check are makeblastdb's
/// (makedb-v5 PR2 review A1), version 4 and 5, protein and nucleotide, next to ids with `|`
/// that keep such bytes and ISAM keys that hold `\x02`. `-taxid_map -` reads the standard
/// input, also with `-in -` (the map takes all of it); a directory as the map is an empty map;
/// `-taxid_map ""` is "File is not accessible" without a name (review B S1, S2, N1).
#[test]
fn review_fix_cases_are_makeblastdb_s() {
    assert_eq!(FIX_CASES.len(), 14);
    for case in FIX_CASES {
        run_fix_case(case);
    }
}

/// One `losat makeblastdb -parse_seqids` run of `input` in a directory of its own, version 5:
/// (exit status, standard output, standard error).
fn parse_seqids_v5_run(label: &str, input: &str, extra: &[&str]) -> (i32, String, String) {
    let tmp = TempDir::unique(&format!("writedb-{label}"));
    let dir = tmp.to_string_lossy().into_owned();
    std::fs::write(tmp.join("in.fa"), input).unwrap();
    let mut words: Vec<String> = [
        "-in",
        &format!("{dir}/in.fa"),
        "-dbtype",
        "prot",
        "-out",
        &format!("{dir}/db"),
        "-title",
        "t",
        "-parse_seqids",
    ]
    .iter()
    .map(|word| word.to_string())
    .collect();
    words.extend(extra.iter().map(|word| word.to_string()));
    let args = parse_makedb_words(&words);
    let now = time_of("Oct 30, 2026  9:00 AM");
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = run_with(
        &args,
        &ApplicationSettings::default(),
        Some(&now),
        LINUX,
        &mut std::io::empty(),
        &mut out,
        &mut err,
    );
    let show = |bytes: Vec<u8>| String::from_utf8_lossy(&v5_markers(&bytes, &dir)).into_owned();
    (status, show(out), show(err))
}

// makeblastdb 2.17.0 aborts (SIGABRT) on these version 5 inputs with -parse_seqids (survey B
// p11_gionly_mid, pd10_within_seq; S3c x_gi_gap, x_key512): LOSAT refuses them with exit status
// 1 (makedb-v5 DECISIONS 10). A duplicate in the first sequence keeps makeblastdb's message,
// which it prints before the abort; a GI-only sequence between sequences with keys is named; a
// key of more than 511 bytes is LMDB's MDB_BAD_VALSIZE, named with the first such key of the
// sorted list (the upper-case copy here).
#[test]
fn version_5_inputs_makeblastdb_aborts_on_are_refused() {
    // Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
    let seq = "MKTAYIAKQRQISFVKSHFSRQ";
    let (status, out, err) = parse_seqids_v5_run(
        "gap",
        &format!(">ref|NP_600001.1| first\n{seq}\n>gi|42| gi only\n{seq}\n>ref|NP_600003.1| third\n{seq}\n"),
        &[],
    );
    assert_eq!(status, 1, "{err}");
    assert_eq!(
        err,
        "LOSAT database creation error: Input id list not in ascending oid order: the sequence \
         gi|42 (OID 1) has only GI ids and lies between sequences with other ids, which \
         makeblastdb 2.17.0 cannot write into the .pos file of a version 5 database (it \
         aborts); LOSAT refuses the database (-blastdb_version 4 writes it)\n"
    );
    assert!(
        out.ends_with("Adding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n"),
        "{out}"
    );
    // makeblastdb's standard error up to its abort ("terminate called after throwing ...").
    let (status, _, err) = parse_seqids_v5_run(
        "dupfirst",
        &format!(">ref|NP_1.1| a\x01ref|NP_1.1| b\n{seq}\n"),
        &[],
    );
    assert_eq!(status, 1, "{err}");
    assert_eq!(
        err,
        "LOSAT database creation error: Error: Duplicate seq_ids are found: \nREF|NP_1.1\n\n"
    );
    let long_db = format!("E512{}", "z".repeat(505));
    let (status, _, err) = parse_seqids_v5_run(
        "key512",
        &format!(">ref|NP_000001.1| a\n{seq}\n>gnl|{long_db}|t1 b\n{seq}\n"),
        &[],
    );
    assert_eq!(status, 1, "{err}");
    assert!(
        err.starts_with(
            "LOSAT database creation error: mdb_put: MDB_BAD_VALSIZE: Unsupported size of \
             key/DB name/data, or wrong DUPFIXED size (the acc2oid key 'E512ZZZ"
        ) && err.ends_with(":T1', 512 bytes; makeblastdb 2.17.0 aborts here)\n"),
        "{err}"
    );
    // A GI-only sequence before the first sequence with keys or after the last one is written
    // (`parse_seqids_databases_are_makeblastdb_s`, P_gi_lead).
    let (status, _, err) = parse_seqids_v5_run(
        "lead",
        &format!(">gi|1 a\n{seq}\n>lcl|x b\n{seq}\n>gi|2 c\n{seq}\n"),
        &[],
    );
    assert_eq!((status, err.as_str()), (0, ""));
}

/// The driver of the makedb-v5 line's S2 gate
/// (`makedb-v5-20261029/scripts/s2_gate.py`), not a test of its own: for each
/// line of the manifest named by `LOSAT_S2_GATE_MANIFEST` (a directory, the
/// build date makeblastdb stored, then one JSON array of words per run) it runs
/// `losat makeblastdb` through `run_with` in that directory's terms, with that date,
/// and writes `so<k>.txt`, `se<k>.txt` and `rc<k>.txt` there. The script
/// compares every file with makeblastdb's.
#[test]
#[ignore = "driver of an external gate (LOSAT_S2_GATE_MANIFEST)"]
fn s2_gate() {
    let manifest = std::env::var("LOSAT_S2_GATE_MANIFEST").expect("LOSAT_S2_GATE_MANIFEST");
    for line in std::fs::read_to_string(manifest).unwrap().lines() {
        let mut fields = line.split('\t');
        let dir = PathBuf::from(fields.next().unwrap());
        let date = fields.next().unwrap();
        let now = time_of(if date.is_empty() {
            "Oct 12, 2026  9:00 PM"
        } else {
            date
        });
        for (k, run) in fields.enumerate() {
            let words: Vec<String> = parse_json_words(run);
            let args = parse_makedb_words(&words);
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let status = run_with(
                &args,
                &ApplicationSettings::default(),
                Some(&now),
                LINUX,
                &mut std::io::empty(),
                &mut out,
                &mut err,
            );
            std::fs::write(dir.join(format!("so{k}.txt")), out).unwrap();
            std::fs::write(dir.join(format!("se{k}.txt")), err).unwrap();
            std::fs::write(dir.join(format!("rc{k}.txt")), status.to_string()).unwrap();
        }
    }
}

/// The driver of the S3a gate of the makedb-v5 line
/// (`makedb-v5-20261029/scripts/s3a_gate.py`): as `s2_gate`, for the manifest named by
/// `LOSAT_S3A_GATE_MANIFEST`, but the word `-parse_seqids`, which the command line
/// refuses, sets `MakedbArgs::parse_seqids` instead (the library-only path of S3a).
#[test]
#[ignore = "driver of an external gate (LOSAT_S3A_GATE_MANIFEST)"]
fn s3a_gate() {
    let manifest = std::env::var("LOSAT_S3A_GATE_MANIFEST").expect("LOSAT_S3A_GATE_MANIFEST");
    for line in std::fs::read_to_string(manifest).unwrap().lines() {
        let mut fields = line.split('\t');
        let dir = PathBuf::from(fields.next().unwrap());
        let date = fields.next().unwrap();
        let now = time_of(if date.is_empty() {
            "Oct 12, 2026  9:00 PM"
        } else {
            date
        });
        for (k, run) in fields.enumerate() {
            let words: Vec<String> = parse_json_words(run);
            let parse_seqids = words.iter().any(|word| word == "-parse_seqids");
            let words: Vec<String> = words
                .into_iter()
                .filter(|word| word != "-parse_seqids")
                .collect();
            let mut args = parse_makedb_words(&words);
            args.parse_seqids = parse_seqids;
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let status = run_with(
                &args,
                &ApplicationSettings::default(),
                Some(&now),
                LINUX,
                &mut std::io::empty(),
                &mut out,
                &mut err,
            );
            std::fs::write(dir.join(format!("so{k}.txt")), out).unwrap();
            std::fs::write(dir.join(format!("se{k}.txt")), err).unwrap();
            std::fs::write(dir.join(format!("rc{k}.txt")), status.to_string()).unwrap();
        }
    }
}

/// The driver of the S3b and S3c gates of the makedb-v5 line
/// (`makedb-v5-20261029/scripts/s3b_gate.py`, `s3c_gate.py --lib`): as `s3a_gate`, for the
/// manifest named by `LOSAT_S3B_GATE_MANIFEST`. The words go through LOSAT's command line
/// reader (an argument error or a refusal is written as the command line writes it, with its
/// exit status).
#[test]
#[ignore = "driver of an external gate (LOSAT_S3B_GATE_MANIFEST)"]
fn s3b_gate() {
    use crate::dispatch::Commands;
    let manifest = std::env::var("LOSAT_S3B_GATE_MANIFEST").expect("LOSAT_S3B_GATE_MANIFEST");
    for line in std::fs::read_to_string(manifest).unwrap().lines() {
        let mut fields = line.split('\t');
        let dir = PathBuf::from(fields.next().unwrap());
        let date = fields.next().unwrap();
        let now = time_of(if date.is_empty() {
            "Oct 12, 2026  9:00 PM"
        } else {
            date
        });
        for (k, run) in fields.enumerate() {
            let mut argv = vec!["losat".to_string(), "makeblastdb".to_string()];
            argv.extend(parse_json_words(run));
            let (mut out, mut err) = (Vec::new(), Vec::new());
            let status = match crate::dispatch::try_parse_from(argv) {
                Ok(cli) => {
                    let Commands::Makedb(args) = cli.command else {
                        unreachable!("a makeblastdb command line");
                    };
                    run_with(
                        &args,
                        &ApplicationSettings::default(),
                        Some(&now),
                        LINUX,
                        &mut std::io::empty(),
                        &mut out,
                        &mut err,
                    )
                }
                Err(crate::cli::ArgvError::Printed(text)) => {
                    out.extend_from_slice(text.as_bytes());
                    0
                }
                Err(crate::cli::ArgvError::Report(text)) => {
                    err.extend_from_slice(&text);
                    1
                }
                Err(crate::cli::ArgvError::Refused(text)) => {
                    err.extend_from_slice(format!("Error: {text}\n").as_bytes());
                    1
                }
            };
            std::fs::write(dir.join(format!("so{k}.txt")), out).unwrap();
            std::fs::write(dir.join(format!("se{k}.txt")), err).unwrap();
            std::fs::write(dir.join(format!("rc{k}.txt")), status.to_string()).unwrap();
        }
    }
}

/// A JSON array of strings as the gate script writes it (`json.dumps` with
/// `ensure_ascii`: the escapes `\"`, `\\`, `\uXXXX` and the one-letter ones).
fn parse_json_words(text: &str) -> Vec<String> {
    let mut words = Vec::new();
    let mut chars = text
        .trim()
        .trim_start_matches('[')
        .trim_end_matches(']')
        .chars();
    let mut current: Option<String> = None;
    while let Some(c) = chars.next() {
        match (&mut current, c) {
            (None, '"') => current = Some(String::new()),
            (None, _) => {}
            (Some(word), '"') => {
                words.push(std::mem::take(word));
                current = None;
            }
            (Some(word), '\\') => match chars.next().unwrap() {
                'n' => word.push('\n'),
                't' => word.push('\t'),
                'r' => word.push('\r'),
                'u' => {
                    let hex: String = chars.by_ref().take(4).collect();
                    word.push(char::from_u32(u32::from_str_radix(&hex, 16).unwrap()).unwrap());
                }
                other => word.push(other),
            },
            (Some(word), c) => word.push(c),
        }
    }
    words
}
