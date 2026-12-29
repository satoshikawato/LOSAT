//! The local time zone of the clock: how far the local time of an instant is from UTC, as the C
//! library's `localtime` gives it to NCBI's builds (`super::time::LocalTime::now`, the dates that
//! makeblastdb writes into a database and its log).
//!
//! On Windows it is UCRT's `localtime` (`super::windows_zone`). On every other target LOSAT reads
//! the zone that glibc reads for NCBI's Linux build: the crate jiff reads the transitions of a
//! zone file (TZif, RFC 8536; Owner 2026-11-20 16:27 JST 「TZ=A」), jiff's parser (the crate
//! jiff-core) reads a POSIX rule (of `TZ`, or the footer of a zone file), and LOSAT itself decides
//! when a POSIX rule's daylight time is in force (below).
//! Where glibc finds the zone was observed with each form of `TZ` (Python's `time.localtime`, the
//! fixture `LOSAT/tests/unit/local_time_glibc_vectors.tsv`):
//!
//! - `TZ` unset: the zone file `/etc/localtime`.
//! - `TZ` set: one leading `:` is dropped, and what is left empty is UTC. Otherwise it names a
//!   zone file: itself when it starts with `/`, else the file of that name under the directory
//!   `TZDIR` (`/usr/share/zoneinfo` when `TZDIR` is unset or empty). When that is no zone file,
//!   it is a POSIX rule (`JST-9`, `EST5EDT,M3.2.0,M11.1.0`).
//! - A zone file gives the local time of its transitions before its last transition, and from the
//!   last transition on (at every instant, where it has no transition) that of the POSIX rule of
//!   its footer (RFC 8536 §3.3), where it has one. LOSAT reads the footer itself and gives jiff
//!   the file with an empty footer (`tzif_zone`), so that a file is read whether or not the
//!   footer's time at the last transition is that of the transition, as glibc reads it (jiff
//!   would judge that with its own evaluation of the rule, and refuse the file where they differ).
//! - A zone file with leap seconds (tzdata's `right/` zones) gives the time less its leap seconds,
//!   as glibc's does: LOSAT reads the file's table of leap seconds itself (RFC 8536 §3.2), which
//!   jiff does not use.
//! - A zone that jiff cannot read is UTC, as is an instant outside jiff's range. Where glibc's
//!   time is another (forms of `TZ` that glibc reads and jiff does not, zone files that break
//!   RFC 8536) is in `docs/product_decisions/PD-LOSAT-DATABASE-SEARCH.md`.
//!
//! A POSIX rule (IEEE Std 1003.1, XBD 8.3, with RFC 8536's hours -167 to 167 in the times of its
//! changes) gives its daylight time as glibc does (observed, `posix_offset`), whatever version of
//! jiff-core the build has: the two changes of the rule are placed in the year of the instant in
//! UTC, each at the day that the rule names counted from 1 January of that year (from 1970-01-01
//! for a year before 1970) and at its time in the local time in force before it, so that a change
//! can fall in another year. Daylight time is in force from the start up to the end, or, where
//! the end comes before the start, at every other instant; never where the two meet.

/// How far the local time of an instant is from UTC (`local_utc_offset`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LocalOffset {
    /// The local calendar time is that of the instant plus `seconds`.
    pub seconds: i64,
    /// The instant is a leap second of the zone file (tzdata's `right/` zones), which the C
    /// library writes as second 60: the calendar time of `seconds` is second 59 of that minute.
    pub leap_second: bool,
}

/// The local time of `unix_seconds` as an offset from UTC, or `None` for UTC
/// (`super::time::LocalTime::now` then gives UTC).
pub fn local_utc_offset(unix_seconds: i64) -> Option<LocalOffset> {
    #[cfg(windows)]
    {
        super::windows_zone::windows_local_utc_offset(unix_seconds).map(|seconds| LocalOffset {
            seconds,
            leap_second: false,
        })
    }
    #[cfg(not(windows))]
    {
        zone_of(
            std::env::var_os("TZ").as_deref(),
            std::env::var_os("TZDIR").as_deref(),
        )?
        .offset_at(unix_seconds)
    }
}

#[cfg(not(windows))]
use jiff::tz::TimeZone;
#[cfg(any(not(windows), test))]
use jiff_core::tz::posix;

/// A zone that `TZ` names: jiff's reading of its zone file, the POSIX rule that gives its local
/// time from an instant on, and the leap seconds of the zone file.
#[cfg(not(windows))]
struct Zone {
    /// jiff's reading of the transitions of the zone file (UTC for a POSIX rule of `TZ`), which
    /// gives the local time before `rule` does.
    file: TimeZone,
    /// The POSIX rule and the first instant whose local time it gives: every instant for a rule of
    /// `TZ`, the last transition of a zone file with a footer (every instant where it has no
    /// transition).
    rule: Option<(i64, posix::TimeZone)>,
    /// (instant, correction) of each leap second (RFC 8536 §3.2, "leap-second records"): from
    /// the instant on, the local time is `correction` seconds less than the zone's offset gives.
    leap_seconds: Vec<(i64, i64)>,
}

#[cfg(not(windows))]
impl Zone {
    /// The local time at `unix_seconds`, or `None` outside jiff's range of instants. As glibc
    /// gives it (observed): the correction of the last record at or before the instant, and at
    /// the instant of a record that adds a second, second 60 (a record that takes one away skips
    /// a second instead).
    fn offset_at(&self, unix_seconds: i64) -> Option<LocalOffset> {
        let instant = jiff::Timestamp::from_second(unix_seconds).ok()?;
        let in_force = self
            .leap_seconds
            .partition_point(|&(at, _)| at <= unix_seconds);
        let correction =
            |records: usize| records.checked_sub(1).map_or(0, |i| self.leap_seconds[i].1);
        let leap_second = in_force > 0
            && self.leap_seconds[in_force - 1].0 == unix_seconds
            && correction(in_force) > correction(in_force - 1);
        let offset = match &self.rule {
            Some((from, rule)) if *from <= unix_seconds => posix_offset(rule, instant),
            _ => i64::from(self.file.to_offset(instant).seconds()),
        };
        Some(LocalOffset {
            seconds: offset - correction(in_force),
            leap_second,
        })
    }
}

/// The zone of `TZ` and `TZDIR` (the module's rules), or `None` for UTC.
#[cfg(not(windows))]
fn zone_of(tz: Option<&std::ffi::OsStr>, tzdir: Option<&std::ffi::OsStr>) -> Option<Zone> {
    let Some(tz) = tz else {
        return zone_file("/etc/localtime".as_ref());
    };
    let tz = tz.as_encoded_bytes();
    let name = tz.strip_prefix(b":").unwrap_or(tz);
    if name.is_empty() {
        return None;
    }
    let mut path = Vec::new();
    if !name.starts_with(b"/") {
        match tzdir.map(std::ffi::OsStr::as_encoded_bytes) {
            Some(dir) if !dir.is_empty() => path.extend_from_slice(dir),
            _ => path.extend_from_slice(b"/usr/share/zoneinfo"),
        }
        path.push(b'/');
    }
    path.extend_from_slice(name);
    // SAFETY: `path` joins whole `OsStr`s (`tz` after an ASCII `:`, `TZDIR`) and ASCII.
    let path = unsafe { std::ffi::OsStr::from_encoded_bytes_unchecked(&path) };
    zone_file(path.as_ref()).or_else(|| {
        let rule = posix::TimeZone::parse(std::str::from_utf8(name).ok()?).ok()?;
        Some(Zone {
            file: TimeZone::UTC,
            rule: Some((i64::MIN, rule)),
            leap_seconds: Vec::new(),
        })
    })
}

/// The zone of the zone file at `path`, or `None` where it is not one that jiff reads.
#[cfg(not(windows))]
fn zone_file(path: &std::path::Path) -> Option<Zone> {
    tzif_zone(read_tzif(std::fs::File::open(path).ok()?)?)
}

/// The zone of the TZif data `data` (`read_tzif`), or `None` where jiff does not read its
/// transitions or jiff's parser does not read its footer. jiff reads the data with an empty footer
/// in place of the file's (versions but 0), so that it gives the time of the transitions only and
/// never evaluates the footer's rule, which is LOSAT's (`footer`, `posix_offset`).
#[cfg(not(windows))]
fn tzif_zone(mut data: Vec<u8>) -> Option<Zone> {
    let rule = footer(&data)?;
    let leap_seconds = leap_seconds(&data)?;
    if let (block, 8) = data_block(&data)? {
        // `footer` has found the footer here, right after the second block.
        let end = data.len() - block.len() + block_len(counts(block)?, 8)?;
        data.truncate(end);
        data.extend_from_slice(b"\n\n");
    }
    Some(Zone {
        file: TimeZone::tzif("localtime", &data).ok()?,
        rule,
        leap_seconds,
    })
}

/// The length of a TZif header: "TZif", the version, 15 bytes, and the counts isutcnt, isstdcnt,
/// leapcnt, timecnt, typecnt and charcnt (32-bit big-endian; RFC 8536 §3.1).
#[cfg(not(windows))]
const HEADER: usize = 44;

/// The counts of the TZif header at the start of `header`.
#[cfg(not(windows))]
fn counts(header: &[u8]) -> Option<[usize; 6]> {
    let mut counts = [0; 6];
    for (i, count) in counts.iter_mut().enumerate() {
        let bytes = header.get(20 + 4 * i..24 + 4 * i)?;
        *count = usize::try_from(u32::from_be_bytes(bytes.try_into().ok()?)).ok()?;
    }
    Some(counts)
}

/// The length of a header and its data block (RFC 8536 §3.2): transition times (`time_size`
/// bytes each), their type indices (1 byte), the local time types (6 bytes), the designations,
/// the leap-second records (an instant of `time_size` bytes and a 32-bit correction) and the
/// standard/wall and UT/local indicators (1 byte each).
#[cfg(not(windows))]
fn block_len(counts: [usize; 6], time_size: usize) -> Option<usize> {
    let [isut, isstd, leap, time, types, chars] = counts;
    [
        time.checked_mul(time_size + 1)?,
        types.checked_mul(6)?,
        chars,
        leap.checked_mul(time_size + 4)?,
        isstd,
        isut,
    ]
    .into_iter()
    .try_fold(HEADER, usize::checked_add)
}

/// The TZif data at the start of `file`, as far as its headers say (RFC 8536 §3): the first header
/// and block, and for every version but 0 (as glibc and jiff read them) the second header and
/// block and the footer. A file that does not start with "TZif" is read no further
/// (`TZ=/dev/zero`), a block only as far as the file goes, and the footer, a `TZ` string between
/// two newlines, up to 64 KiB (what follows the footer is not used).
#[cfg(not(windows))]
fn read_tzif(mut file: std::fs::File) -> Option<Vec<u8>> {
    use std::io::Read;
    const FOOTER: u64 = 1 << 16;
    let mut read = |data: &mut Vec<u8>, len: usize| -> Option<()> {
        let got = (&mut file)
            .take(u64::try_from(len).ok()?)
            .read_to_end(data)
            .ok()?;
        (got == len).then_some(())
    };
    let mut data = Vec::new();
    read(&mut data, HEADER)?;
    if !data.starts_with(b"TZif") {
        return None;
    }
    let len = block_len(counts(&data)?, 4)?;
    read(&mut data, len - HEADER)?;
    if data[4] == 0 {
        return Some(data);
    }
    let second = data.len();
    read(&mut data, HEADER)?;
    let len = block_len(counts(&data[second..])?, 8)?;
    read(&mut data, len - HEADER)?;
    file.take(FOOTER).read_to_end(&mut data).ok()?;
    Some(data)
}

/// The header and data block of TZif data that jiff reads (RFC 8536 §3), and the size of its
/// instants: the second block (64-bit instants) for every version but 0, else the first.
#[cfg(not(windows))]
fn data_block(data: &[u8]) -> Option<(&[u8], usize)> {
    if *data.get(4)? != 0 {
        Some((data.get(block_len(counts(data)?, 4)?..)?, 8))
    } else {
        Some((data, 4))
    }
}

/// The POSIX rule of the footer of TZif data (`read_tzif`; RFC 8536 §3.3) and the first instant
/// whose local time it gives (`Zone::rule`), `Some(None)` where there is none (version 0, an empty
/// footer), or `None` where the footer is cut short or jiff's parser does not read its rule (UTC,
/// as jiff refuses such a file). The first instant is the last transition of the data block, made
/// the last instant of jiff's range where it is later (as jiff takes it), or `i64::MIN` where the
/// block has no transition.
#[cfg(not(windows))]
fn footer(data: &[u8]) -> Option<Option<(i64, posix::TimeZone)>> {
    let (block, 8) = data_block(data)? else {
        return Some(None);
    };
    let counts = counts(block)?;
    let times = block.get(HEADER..HEADER.checked_add(counts[3].checked_mul(8)?)?)?;
    let from = times.rchunks_exact(8).next().map_or(i64::MIN, |last| {
        i64::from_be_bytes(last.try_into().unwrap()).min(jiff::Timestamp::MAX.as_second())
    });
    let text = block.get(block_len(counts, 8)?..)?.strip_prefix(b"\n")?;
    let text = &text[..text.iter().position(|&byte| byte == b'\n')?];
    if text.is_empty() {
        return Some(None);
    }
    Some(Some((from, posix::TimeZone::parse(text).ok()?)))
}

/// The leap-second records of TZif data (`read_tzif`; RFC 8536 §3), those of its data block
/// (`data_block`).
#[cfg(not(windows))]
fn leap_seconds(data: &[u8]) -> Option<Vec<(i64, i64)>> {
    let (block, time_size) = data_block(data)?;
    let [_, _, leap, time, types, chars] = counts(block)?;
    let start = block_len([0, 0, 0, time, types, chars], time_size)?;
    let records = block.get(start..start.checked_add(leap.checked_mul(time_size + 4)?)?)?;
    Some(
        records
            .chunks_exact(time_size + 4)
            .map(|record| {
                let (at, correction) = record.split_at(time_size);
                let at = match time_size {
                    8 => i64::from_be_bytes(at.try_into().unwrap()),
                    _ => i64::from(i32::from_be_bytes(at.try_into().unwrap())),
                };
                (
                    at,
                    i64::from(i32::from_be_bytes(correction.try_into().unwrap())),
                )
            })
            .collect(),
    )
}

/// The seconds of a day.
#[cfg(any(not(windows), test))]
const DAY: i64 = 86_400;

/// The offset (seconds east of UTC) that the POSIX rule `rule` gives at `instant`, as glibc gives
/// it (observed; the module's rules).
#[cfg(any(not(windows), test))]
fn posix_offset(rule: &posix::TimeZone, instant: jiff::Timestamp) -> i64 {
    let standard = i64::from(rule.std_offset.seconds());
    let Some(dst) = &rule.dst else {
        return standard;
    };
    let daylight = i64::from(dst.offset.seconds());
    let at = instant.as_second();
    let year = utc_year(at);
    // Observed: before 1970 the days of the year are counted from 1970-01-01.
    let first_day = if year < 1970 { 0 } else { days_before(year) };
    // A change at the time of day of `change`, in the local time of `offset`, on its day of `year`.
    let instant_of = |change: &posix::DayTime, offset: i64| {
        (first_day + day_of_year(year, change.date)) * DAY + i64::from(change.time.second) - offset
    };
    let start = instant_of(&dst.rule.start, standard);
    let end = instant_of(&dst.rule.end, daylight);
    let in_daylight = if start <= end {
        (start..end).contains(&at)
    } else {
        !(end..start).contains(&at)
    };
    if in_daylight {
        daylight
    } else {
        standard
    }
}

/// The days from 1970-01-01 to 1 January of `year` (proleptic Gregorian calendar).
#[cfg(any(not(windows), test))]
fn days_before(year: i64) -> i64 {
    // The leap years from year 1 to `year` (0 up to year 0, -1 for years -4 to -1, -2 for -8 to
    // -5, ...).
    let leap_years = |year: i64| year.div_euclid(4) - year.div_euclid(100) + year.div_euclid(400);
    365 * (year - 1970) + leap_years(year - 1) - leap_years(1969)
}

/// The year in UTC of the instant `unix_seconds`.
#[cfg(any(not(windows), test))]
fn utc_year(unix_seconds: i64) -> i64 {
    let day = unix_seconds.div_euclid(DAY);
    // 400 years have 146,097 days: an estimate within a year, which the loops make exact.
    let mut year = 1970 + (day * 400).div_euclid(146_097);
    while days_before(year) > day {
        year -= 1;
    }
    while days_before(year + 1) <= day {
        year += 1;
    }
    year
}

/// The day of `year` (0 for 1 January) that the date of a change names, as glibc counts it
/// (observed): `Jn` day n of a year without 29 February, `n` day n counting 29 February (365 is
/// 1 January of the next year where the year has 365 days), `Mm.w.d` the w-th weekday d of month
/// m (5 the last).
#[cfg(any(not(windows), test))]
fn day_of_year(year: i64, date: posix::Day) -> i64 {
    const MONTH_STARTS: [i64; 13] = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365];
    let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
    match date {
        posix::Day::JulianOne(n) => i64::from(n) - 1 + i64::from(leap && n >= 60),
        posix::Day::JulianZero(n) => i64::from(n),
        posix::Day::WeekdayOfMonth {
            month,
            week,
            weekday,
        } => {
            // The day of `year` that starts `month` (1 to 13).
            let start = |month: i8| {
                MONTH_STARTS[usize::from(month.unsigned_abs()) - 1] + i64::from(leap && month > 2)
            };
            let weekday = i64::from(weekday.to_sunday_zero_offset());
            let day = start(month)
                + (weekday - weekday_of_first(year, i64::from(month))).rem_euclid(7)
                + 7 * (i64::from(week) - 1);
            // Week 5 past the month's end: the last such weekday of the month.
            if day >= start(month + 1) {
                day - 7
            } else {
                day
            }
        }
    }
}

/// The weekday (0 for Sunday) of the first day of `month` in `year`: Zeller's congruence as tzcode
/// (public domain) writes it, its divisions towards zero. It is the calendar's for every year from
/// 1 on, and a day off in some months of the years before (as glibc's, observed).
#[cfg(any(not(windows), test))]
fn weekday_of_first(year: i64, month: i64) -> i64 {
    // The month counted from March (1) to February (12), of a year that starts in March.
    let month = (month + 9) % 12 + 1;
    let year = if month >= 11 { year - 1 } else { year };
    let (century, of_century) = (year / 100, year % 100);
    let weekday =
        ((26 * month - 2) / 10 + 1 + of_century + of_century / 4 + century / 4 - 2 * century) % 7;
    if weekday < 0 {
        weekday + 7
    } else {
        weekday
    }
}

/// The offset of the POSIX rule `spec` at `unix_seconds` (`posix_offset`; `None` where jiff's
/// parser does not read the rule, or outside jiff's range of instants), which the tests of
/// `super::windows_zone` compare UCRT's system zones with.
#[cfg(test)]
pub(super) fn offset_from_posix_tz(spec: &str, unix_seconds: i64) -> Option<i64> {
    let rule = posix::TimeZone::parse(spec).ok()?;
    Some(posix_offset(
        &rule,
        jiff::Timestamp::from_second(unix_seconds).ok()?,
    ))
}

#[cfg(all(test, not(windows)))]
#[path = "local_offset_tests.rs"]
mod tests;
