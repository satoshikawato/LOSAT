//! The helpers of the tests that run makeblastdb (`writedb::makeblastdb::run_with`) on the words
//! of a command line and compare what it writes with makeblastdb 2.17.0's: the shared layer's
//! tests (`writedb/tests.rs`, which re-exports them to the test modules beside it) and the program
//! side's tests that read files named from the working directory, `LOSAT/`
//! (`dispatch/core_tests/writedb.rs`, `dispatch/core_tests/writedb_raw_source.rs`) both use them,
//! read by both through `#[path]`: one copy, outside the source directory of either crate once the
//! shared layer and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

use std::path::Path;

use crate::writedb::makeblastdb::{run_with, MakedbArgs};
use crate::writedb::platform::Platform;
use crate::writedb::time::LocalTime;

/// A file of the output directory.
pub(crate) enum Expected {
    Bytes(&'static [u8]),
    /// Size and FNV-1a digest.
    Digest(usize, u64),
}

/// The platform of every expected file here: makeblastdb 2.17.0 on Linux x86-64. The tests
/// write its files on whatever platform they run on (`Platform`).
pub(crate) const LINUX: Platform = Platform::LINUX_X86_64;

/// The path of the database `name` in `dir`, as the text the writer takes.
pub(crate) fn base_in(dir: &Path, name: &str) -> String {
    dir.join(name).to_string_lossy().into_owned()
}

/// The local time that `LocalTime::index_date` formats as `date`
/// ("Oct 12, 2026  3:22 PM"), second 0, at the instant of that time in UTC (the seed of
/// `-randomize`: the cases of `-randomize` ran makeblastdb at that instant, in the zone UTC).
pub(crate) fn time_of(date: &str) -> LocalTime {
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

// The program side's one user, `input_files_that_cannot_be_opened_are_skipped`, runs on unix only.
#[cfg_attr(not(unix), allow(dead_code))]
pub(crate) fn files_named(dir: &Path, prefix: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with(prefix))
        .collect();
    names.sort();
    names
}

pub(crate) fn replace_bytes(text: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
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

/// The parsed `losat makeblastdb` arguments of a makeblastdb command line (the
/// words after the program's name), read as the command line's `dispatch::read_argv` reads them
/// for a caller without a start: NCBI's reader of the program and LOSAT's refusals
/// (`cli::reader::read_args`), then the program's options (`MakedbArgs::from_args`).
pub(crate) fn parse_makedb_words(words: &[String]) -> MakedbArgs {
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
pub(crate) fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// A stream or log of a run with the markers of
/// `dispatch/core_tests/writedb/makeblastdb_v5_cases.rs`: the output directory `dir` as `<D>`, the
/// build time as `<T>`, the seconds of the timed line as `<S>`.
/// On Windows the directory's `\` are written as `/`, as in the recorded Linux runs.
pub(crate) fn v5_markers(bytes: &[u8], dir: &str) -> Vec<u8> {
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

/// The index file of a column (`.?aa`, `.?ba`, ...: a `p` or `n`, the column's letter, `a`) with
/// the creation time it stores (the second string after the 32 bytes of its head) as `<C>`, as
/// the cases have it; another file as it is.
pub(crate) fn mask_column_date(file: &str, mut bytes: Vec<u8>) -> Vec<u8> {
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

/// A JSON array of strings as the gate script writes it (`json.dumps` with
/// `ensure_ascii`: the escapes `\"`, `\\`, `\uXXXX` and the one-letter ones).
pub(crate) fn parse_json_words(text: &str) -> Vec<String> {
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

/// The run of makeblastdb with `words`: exit status, standard output, standard error.
pub(crate) fn makeblastdb(words: &[&str]) -> (i32, String, String) {
    let words: Vec<String> = words.iter().map(|word| word.to_string()).collect();
    let args = parse_makedb_words(&words);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = run_with(
        &args,
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        Some(&time_of("Nov 21, 2026  9:00 AM")),
        LINUX,
        &mut std::io::empty(),
        &mut out,
        &mut err,
    );
    let text = |bytes: Vec<u8>| String::from_utf8(bytes).unwrap();
    (status, text(out), text(err))
}

/// The files of `dir`, sorted.
pub(crate) fn files_of(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .map(|entries| {
            entries
                .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    names
}
