use super::*;
use std::ffi::OsStr;

/// glibc's local time of each form of `TZ` and `TZDIR` (scripts/local_time_glibc_vectors.py).
const VECTORS: &str = include_str!("../../../tests/unit/local_time_glibc_vectors.tsv");
/// The zone files of the forms (`{dir}` in the vectors).
const ZONES: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/unit/local_time");

/// The forms that glibc reads otherwise than LOSAT (docs/product_decisions/
/// PD-LOSAT-DATABASE-SEARCH.md, the creation date), where LOSAT's time is UTC at every instant:
/// every other form gives glibc's time.
const DIFFERING: &[&str] = &[
    // Numbers outside POSIX's ranges, which glibc brings into them.
    "XXX+25",
    "XXX5:70",
    "XXX99999",
    "XXX-168",
    "EST5EDT,M13.2.0,M11.1.0",
    "EST5EDT,M3.6.0,M11.1.0",
    "EST5EDT,M3.2.7,M11.1.0",
    "EST5EDT,J0,J300",
    "EST5EDT,366,300",
    "EST5EDT,M3.2.0/168,M11.1.0",
    // Two signs.
    "AAA--8",
    "JST--9",
    "JST+-9",
    // A rule cut short.
    "EST5EDT,M3.2.0",
    "EST5EDT,",
    "EST5EDT,M3,M11.1.0",
    "EST5EDT,M3.2,M11.1.0",
    "EST5EDT,,M11.1.0",
    "EST5EDT,m3.2.0,m11.1.0",
    // Daylight time without a rule (glibc: the rules of the zone file `posixrules` under
    // `TZDIR`, or without it those of the United States since 2007).
    "EST5EDT4",
    "XXX5YYY",
    "XXX5YYY4",
    "XXX-9YYY",
    "JST-9junk",
    // Minutes or seconds of one digit.
    "XXX1:2",
    "XXX-5:3",
    "XXX5YYY4:3,M3.2.0,M11.1.0",
    // Text after the rule.
    "JST-9 ",
    "JST-9:",
    "JST-9,",
    "EST5EDT,M3.2.0,M11.1.0 ",
    "EST5EDT,M3.2.0,M11.1.0,M12.1.0",
];

/// A local time as the vectors write glibc's: the calendar time less the instant (second 60
/// counted as the next minute's second 0), and whether it is second 60.
type Local = (i64, bool);
/// (instant, local time) of a form.
type Points = Vec<(i64, Local)>;

/// LOSAT's local time at `unix_seconds`.
fn losat(tz: &str, tzdir: Option<&str>, unix_seconds: i64) -> Option<Local> {
    let offset = zone_of(Some(OsStr::new(tz)), tzdir.map(OsStr::new))?.offset_at(unix_seconds)?;
    Some((
        offset.seconds + i64::from(offset.leap_second),
        offset.leap_second,
    ))
}

/// (instant, (glibc's offset, second 60)) of a row of the vectors: `instant:offset`, or
/// `instant:offset:60` where glibc writes the second as 60.
fn points(row: &str) -> Points {
    row.split(' ')
        .map(|point| {
            let mut fields = point.split(':');
            let t = fields.next().unwrap().parse().unwrap();
            let offset = fields.next().unwrap().parse().unwrap();
            let leap_second = match fields.next() {
                None => false,
                Some("60") => true,
                Some(other) => panic!("{point}: {other}"),
            };
            (t, (offset, leap_second))
        })
        .collect()
}

/// The forms of the vectors: (TZ, TZDIR, points), `{dir}` made ZONES.
fn vectors() -> Vec<(String, Option<String>, Points)> {
    VECTORS
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!((fields.len(), fields[0]), (4, "form"), "{line}");
            let tzdir = (fields[2] != "-").then(|| fields[2].replace("{dir}", ZONES));
            (fields[1].replace("{dir}", ZONES), tzdir, points(fields[3]))
        })
        .collect()
}

/// The instants where LOSAT's time is not glibc's, unless `DIFFERING` lists `tz` (where
/// LOSAT's time must be UTC at every instant).
fn compare(tz: &str, tzdir: Option<&str>, glibc: &[(i64, Local)]) -> Option<String> {
    let losat: Vec<Option<Local>> = glibc.iter().map(|&(t, _)| losat(tz, tzdir, t)).collect();
    let unequal: Vec<_> = glibc
        .iter()
        .zip(&losat)
        .filter(|&(&(_, glibc), losat)| losat.unwrap_or_default() != glibc)
        .map(|(&(t, offset), losat)| (t, offset, *losat))
        .collect();
    match (DIFFERING.contains(&tz), unequal.is_empty()) {
        (false, true) => None,
        (false, false) => Some(format!(
            "TZ={tz:?} TZDIR={tzdir:?}: {} of {} instants differ from glibc, e.g. \
                 (instant, glibc, LOSAT) {:?}",
            unequal.len(),
            glibc.len(),
            &unequal[..unequal.len().min(3)]
        )),
        (true, true) => Some(format!("{tz:?} is glibc's time: drop it from DIFFERING")),
        (true, false) if losat.iter().all(Option::is_none) => None,
        (true, false) => Some(format!("{tz:?} is not UTC: LOSAT {losat:?}")),
    }
}

#[test]
fn local_time_is_glibcs() {
    let vectors = vectors();
    let failures: Vec<String> = vectors
        .iter()
        .filter_map(|(tz, tzdir, glibc)| compare(tz, tzdir.as_deref(), glibc))
        .collect();
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    for form in DIFFERING {
        assert!(
            vectors.iter().any(|(tz, _, _)| tz == form),
            "{form:?} of DIFFERING is not a form of the vectors"
        );
    }
}

/// glibc's offsets of POSIX rules where the vectors are thin (observed with Python's
/// `time.localtime`, glibc 2.39): changes at the same instant, before 1970, in another year in
/// UTC, on the days around 29 February, in week 5, the weekday of a month in a year before 1, at
/// the first and last instants of jiff's range; and UTC outside it.
#[test]
fn posix_rules_at_their_edges_are_glibcs() {
    const EDGES: &[(&str, &[(i64, i64)])] = &[
        // Start and end at the same instant (07:00 UTC): never daylight time.
        (
            "XXX5YYY,M3.2.0/2,M3.2.0/3",
            &[
                (1_772_953_199, -18000),
                (1_772_953_200, -18000),
                (1_782_864_000, -18000),
            ],
        ),
        // Daylight time from the start's second on, standard time from the end's; none in 1969
        // (its days counted from 1970-01-01: the changes fall in March and November of 1970);
        // the first and last instants of jiff's range.
        (
            "EST5EDT,M3.2.0,M11.1.0",
            &[
                (-15_897_600, -18000),
                (5_727_599, -18000),
                (5_727_600, -14400),
                (1_772_953_199, -18000),
                (1_772_953_200, -14400),
                (1_793_512_799, -14400),
                (1_793_512_800, -18000),
                (-377_705_023_201, -18000),
                (253_402_207_200, -18000),
            ],
        ),
        // Southern: daylight time all through the years before 1970.
        (
            "AAA-10BBB,M10.1.0,M4.1.0/3",
            &[
                (-142_128_000, 39600),
                (173_404_800, 36000),
                (157_766_400, 39600),
            ],
        ),
        // The start, 1 January 00:00 local time, falls on 31 December in UTC: standard time from
        // the end, 31 December 15:00 UTC, to the turn of the year in UTC (in 1969 the start of
        // 1970, counted from 1970-01-01).
        (
            "AAA-9BBB,0/0,J365/25",
            &[
                (-32401, 32400),
                (-32400, 36000),
                (1_798_729_199, 36000),
                (1_798_729_200, 32400),
                (1_798_761_599, 32400),
                (1_798_761_600, 36000),
                (-377_705_023_201, 32400),
                (253_402_207_200, 36000),
            ],
        ),
        // `J60` is 1 March, `59` 1 March in 2027 and 29 February in 2028: standard time from
        // 23:00 UTC the day before, for an hour in 2027 and a day more in 2028.
        (
            "XXX0YYY,J60/0,59/0",
            &[
                (1_803_855_599, 3600),
                (1_803_855_600, 0),
                (1_803_859_200, 3600),
                (1_835_391_599, 3600),
                (1_835_391_600, 0),
                (1_835_481_599, 0),
                (1_835_481_600, 3600),
            ],
        ),
        // Week 5: the fifth Sunday (29 February 2032), else the fourth (22 February 2026).
        (
            "XXX0YYY,M2.5.0/2,M10.5.0/3",
            &[
                (1_961_632_799, 0),
                (1_961_632_800, 3600),
                (1_771_725_599, 0),
                (1_771_725_600, 3600),
            ],
        ),
        // 1 March of year -1 is a Monday, which glibc takes for a Tuesday: its first Sunday of
        // March comes before day 66, so year -1 has no daylight time (year -2 has it all year).
        (
            "XXX0YYY,M3.1.0/0,J66/0",
            &[
                (-62_183_116_800, 0),
                (-62_214_652_800, 3600),
                (-62_119_958_400, 0),
                (-62_309_347_200, 0),
            ],
        ),
    ];
    for &(rule, glibc) in EDGES {
        for &(t, offset) in glibc {
            assert_eq!(offset_from_posix_tz(rule, t), Some(offset), "{rule} at {t}");
            assert_eq!(
                losat(rule, Some("/nonexistent"), t),
                Some((offset, false)),
                "TZ={rule} at {t}"
            );
        }
    }
    for t in [-377_705_023_202, 253_402_207_201, i64::MIN, i64::MAX] {
        for (rule, _) in EDGES {
            assert_eq!(offset_from_posix_tz(rule, t), None, "{rule} at {t}");
            assert_eq!(
                losat(rule, Some("/nonexistent"), t),
                None,
                "TZ={rule} at {t}"
            );
        }
    }
}

/// TZif data of version 3 (RFC 8536 §3) whose two data blocks hold `transitions` (instant, index
/// of `types`; the first block those within 32 bits) and `types` (offset, daylight time,
/// designation), and the footer `footer`.
fn tzif(transitions: &[(i64, u8)], types: &[(i32, bool, &str)], footer: &str) -> Vec<u8> {
    let designations: Vec<u8> = types
        .iter()
        .flat_map(|&(_, _, name)| name.bytes().chain([0]))
        .collect();
    let mut data = Vec::new();
    for time_size in [4, 8] {
        let times: Vec<(i64, u8)> = transitions
            .iter()
            .copied()
            .filter(|&(t, _)| time_size == 8 || i32::try_from(t).is_ok())
            .collect();
        data.extend_from_slice(b"TZif3");
        data.extend_from_slice(&[0; 15]);
        for count in [0, 0, 0, times.len(), types.len(), designations.len()] {
            data.extend_from_slice(&u32::try_from(count).unwrap().to_be_bytes());
        }
        for &(t, _) in &times {
            data.extend_from_slice(&t.to_be_bytes()[8 - time_size..]);
        }
        data.extend(times.iter().map(|&(_, index)| index));
        let mut designation = 0;
        for &(offset, dst, name) in types {
            data.extend_from_slice(&offset.to_be_bytes());
            data.extend_from_slice(&[u8::from(dst), designation]);
            designation += u8::try_from(name.len() + 1).unwrap();
        }
        data.extend_from_slice(&designations);
    }
    data.extend_from_slice(format!("\n{footer}\n").as_bytes());
    data
}

/// The footer of a zone file gives the local time from its last transition on, as a POSIX rule
/// of `TZ` does, and the transitions before (glibc's offsets of these files, observed with
/// Python's `time.localtime`, glibc 2.39).
#[test]
fn a_footer_gives_the_time_from_the_last_transition_on() {
    let year_turn = tzif(
        &[(644_198_400, 1)],
        &[(32400, false, "AAA"), (36000, true, "BBB")],
        "AAA-9BBB,0/0,J365/25",
    );
    let before_1970 = tzif(
        &[(-315_619_200, 1), (-302_486_400, 1)],
        &[(-18000, false, "EST"), (-14400, true, "EDT")],
        "EST5EDT,M3.2.0,M11.1.0",
    );
    let files: [(&[u8], &[(i64, i64)]); 2] = [
        // Last transition 1990-06-01; standard time from 31 December 15:00 UTC to the turn of the
        // year in UTC.
        (
            &year_turn,
            &[
                (315_532_800, 32400),
                (644_198_399, 32400),
                (644_198_400, 36000),
                (662_655_599, 36000),
                (662_655_600, 32400),
                (662_688_000, 36000),
                (1_798_729_200, 32400),
            ],
        ),
        // Last transition 1960-06-01 (to daylight time): from its instant on standard time, the
        // rule's time before 1970.
        (
            &before_1970,
            &[
                (-315_619_201, -18000),
                (-315_619_200, -14400),
                (-302_486_401, -14400),
                (-302_486_400, -18000),
                (-15_897_600, -18000),
                (5_727_600, -14400),
                (1_782_864_000, -14400),
            ],
        ),
    ];
    for (data, glibc) in files {
        let zone = tzif_zone(data.to_vec()).expect("jiff reads the file");
        for &(t, seconds) in glibc {
            let offset = LocalOffset {
                seconds,
                leap_second: false,
            };
            assert_eq!(zone.offset_at(t), Some(offset), "at {t}");
        }
    }
}

/// A zone file whose footer gives another time at the last transition than the transition does is
/// read as glibc reads it, with the footer's time from the last transition on, whatever version of
/// jiff-core the build has (jiff-core 1.0.2 judges the first file below inconsistent, 1.1.1 the
/// second, and both tzdata's America/Ojinaga built with `zic -b slim`). glibc's offsets observed
/// with Python's `time.localtime`, glibc 2.39.
#[test]
fn a_footer_unlike_the_last_transition_is_read_as_glibc_reads_it() {
    let types = [(-18000, false, "XXX"), (-14400, true, "YYY")];
    // The last transition, 2030-01-01 02:00 UTC, is to daylight time; the footer's time there is
    // standard time, and daylight time from 05:00 UTC on.
    let to_daylight = tzif(
        &[(1_000_000_000, 0), (1_893_463_200, 1)],
        &types,
        "XXX5YYY,0/0,J365/25",
    );
    // The same with the last transition to standard time.
    let to_standard = tzif(
        &[(1_000_000_000, 1), (1_893_463_200, 0)],
        &types,
        "XXX5YYY,0/0,J365/25",
    );
    let ojinaga = std::fs::read(format!("{ZONES}/slim/America/Ojinaga")).expect("the zone file");
    let files: [(&str, &[u8], &[(i64, i64)]); 3] = [
        (
            "to daylight time",
            &to_daylight,
            &[
                (999_999_999, -18000),
                (1_000_000_000, -18000),
                (1_893_463_199, -18000),
                (1_893_463_200, -18000),
                (1_893_474_000, -14400),
                (1_924_999_200, -18000),
                (1_925_010_000, -14400),
            ],
        ),
        (
            "to standard time",
            &to_standard,
            &[
                (999_999_999, -18000),
                (1_000_000_000, -14400),
                (1_893_463_199, -14400),
                (1_893_463_200, -18000),
                (1_893_474_000, -14400),
                (1_924_999_200, -18000),
                (1_925_010_000, -14400),
            ],
        ),
        // The last transition, 2022-10-30 08:00 UTC, is to standard time (CST); the footer
        // `CST6CDT,M3.2.0,M11.1.0` gives daylight time there, up to its change a week later.
        (
            "slim America/Ojinaga",
            &ojinaga,
            &[
                (1_667_116_799, -21600),
                (1_667_116_800, -18000),
                (1_667_717_999, -18000),
                (1_667_718_000, -21600),
            ],
        ),
    ];
    for (name, data, glibc) in files {
        let zone = tzif_zone(data.to_vec()).expect("the file is read");
        for &(t, seconds) in glibc {
            let offset = LocalOffset {
                seconds,
                leap_second: false,
            };
            assert_eq!(zone.offset_at(t), Some(offset), "{name} at {t}");
        }
    }
}

/// The files that glibc reads by default, which the vectors cannot name: `/etc/localtime`
/// with `TZ` unset, and a zone name under `/usr/share/zoneinfo` with `TZDIR` unset or empty
/// (where the host has these files; else both sides are UTC).
#[test]
fn the_default_files_are_glibcs() {
    let offsets = |zone: Option<Zone>| -> Vec<Option<LocalOffset>> {
        [0, 1_767_225_600, 1_785_000_000]
            .iter()
            .map(|&t| zone.as_ref().and_then(|zone| zone.offset_at(t)))
            .collect()
    };
    assert_eq!(
        offsets(zone_of(None, Some(OsStr::new("/nonexistent")))),
        offsets(zone_file("/etc/localtime".as_ref()))
    );
    let tokyo = offsets(zone_file("/usr/share/zoneinfo/Asia/Tokyo".as_ref()));
    for tzdir in [None, Some(""), Some("/usr/share/zoneinfo")] {
        let zone = zone_of(Some(OsStr::new("Asia/Tokyo")), tzdir.map(OsStr::new));
        assert_eq!(offsets(zone), tokyo, "TZDIR={tzdir:?}");
    }
}

/// The rules that LOSAT Web's host puts into `TZ` for the browser's zone in 2026
/// (web/packages/losat/src/infra/reactor/time-zone.ts and its test; line NP WW4b1, D-WW4b-2,
/// 2026-11-27): read as `TZ` (no zone file has the rule's name, so it is a POSIX rule), each
/// gives its zone's offset at every hour of 2026 (where the host has the zone files).
#[test]
fn the_rules_of_the_web_host_are_their_zones() {
    const RULES: &[(&str, &str)] = &[
        ("Asia/Tokyo", "<+09>-9"),
        ("Asia/Kolkata", "<+0530>-5:30"),
        ("UTC", "<+00>0"),
        ("America/Phoenix", "<-07>7"),
        ("America/New_York", "<-05>5<-04>4,M3.2.0/2,M11.1.0/2"),
        ("Europe/London", "<+00>0<+01>-1,M3.5.0/1,M10.5.0/2"),
        ("Europe/Berlin", "<+01>-1<+02>-2,M3.5.0/2,M10.5.0/3"),
        ("Australia/Sydney", "<+10>-10<+11>-11,M10.1.0/2,M4.1.0/3"),
        (
            "Australia/Lord_Howe",
            "<+1030>-10:30<+11>-11,M10.1.0/2,M4.1.0/2",
        ),
    ];
    const START_2026: i64 = 1_767_225_600;
    for &(name, rule) in RULES {
        let Some(file) = zone_file(format!("/usr/share/zoneinfo/{name}").as_ref()) else {
            eprintln!("no zone file for {name}: its rule is not compared");
            continue;
        };
        let zone = zone_of(Some(OsStr::new(rule)), None).expect(rule);
        for hour in 0..366 * 24 {
            let at = START_2026 + hour * 3600;
            assert_eq!(zone.offset_at(at), file.offset_at(at), "{rule} at {at}");
        }
    }
}
