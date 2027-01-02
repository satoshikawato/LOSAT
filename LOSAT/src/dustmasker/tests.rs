use std::ffi::OsString;
use std::io::Write;

use super::*;

fn run_words(line: &[&str]) -> (i32, String, String) {
    let words: Vec<OsString> = line.iter().map(OsString::from).collect();
    let mut out = Vec::new();
    let mut err = Vec::new();
    let status = APP.run_with(&words, &mut std::io::empty(), &mut out, &mut err);
    (
        status,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

#[test]
fn the_short_usage_is_the_head_of_the_help() {
    let usage = crate::ncbi_app::short_usage(&TOOL);
    assert_eq!(usage.len(), 443);
    assert!(usage.starts_with("USAGE\n  dustmasker [-h] [-help] [-xmlhelp] [-in input_file_name]"));
    assert_eq!(HELP.len(), 1673);
}

#[test]
fn the_version_is_losat_s() {
    assert_eq!(
        run_words(&["-version"]),
        (
            0,
            format!(
                "dustmasker: 1.0.0 compatible (LOSAT {})\n Package: LOSAT {}, output compatible with \
                 blast {}\n",
                env!("CARGO_PKG_VERSION"),
                env!("CARGO_PKG_VERSION"),
                crate::NCBI_BLAST_RELEASE
            ),
            String::new()
        )
    );
}

// The library run refuses `-xmlhelp`, which the command line answers with NCBI's XML, as
// blastdbcmd's (line RG DECISIONS E2x-1).
#[test]
fn the_library_refuses_xmlhelp_as_blastdbcmd_does() {
    assert_eq!(
        run_words(&["-xmlhelp"]),
        (
            1,
            String::new(),
            format!("Error: {}\n", crate::cli::xml_help_refusal("DUSTMASKER"))
        )
    );
}

// The full versions are NCBI's forms with LOSAT's values, printed before the arguments are
// read (line RG item E3; NCBI BLAST+ 2.17.0 `dustmasker -version-full`: `dustmasker: 1.0.0`).
#[test]
fn the_full_versions_are_dustmasker_s() {
    use crate::ncbi_version::{print, VersionRequest};
    for (word, request) in [
        ("-version-full", VersionRequest::Full),
        ("-version-full-xml", VersionRequest::FullXml),
        ("-version-full-json", VersionRequest::FullJson),
    ] {
        assert_eq!(
            run_words(&["-level", "x", word, "-version"]),
            (0, print(request, &TOOL), String::new()),
            "{word}"
        );
    }
}

/// An output whose every write fails (a full disk).
struct FullDisk;

impl Write for FullDisk {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::other("no space left"))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Err(std::io::Error::other("no space left"))
    }
}

// A closed pipe ends NCBI's process by SIGPIPE outside Windows (exit status 141, no
// message), whatever the format: the run ends at once (review of line RG item K1b, F2), with
// LOSAT's text of a failed write and exit status 6, also where the caller's flush succeeds
// (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10, the Owner's answer 「Q-RGT-PIPE=A」 of
// 2026-12-04).
#[test]
#[cfg(not(windows))]
fn a_closed_pipe_ends_the_run_at_once_as_a_failed_write() {
    /// A pipe whose reader has closed.
    struct ClosedPipe;

    impl Write for ClosedPipe {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe))
        }

        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    let input = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/dustmasker/in/basic.fa")
        .into_os_string();
    for outfmt in ["interval", "fasta", "seqloc_asn1_text", "maskinfo_asn1_bin"] {
        let words = [
            OsString::from("-in"),
            input.clone(),
            OsString::from("-outfmt"),
            OsString::from(outfmt),
        ];
        let mut err = Vec::new();
        let status = APP.run_with(&words, &mut std::io::empty(), &mut ClosedPipe, &mut err);
        assert_eq!(
            (status, err),
            (6, b"BLAST failed to write output\n".to_vec()),
            "{outfmt}"
        );
    }
}

// NCBI 2.17.0 with its output on `/dev/full` (review 2 of K1, F1): `interval`, `acclist` and
// `fasta` write nothing more, silently, exit status 0; the `seqloc_*` writers' `CObjectOStream`
// reports the failure, which LOSAT refuses; a `maskinfo_*` object that the standard output's
// buffer holds (under 4 KiB) is posted by the stream's failed `Close`, exit status 0 (WW4f R2:
// the table's rows `ww4f_ok_*_full`). Where NCBI ends with exit status 0, LOSAT ends with "BLAST
// failed to write output", exit status 6 (line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A).
#[test]
fn a_failed_write_ends_the_text_writers_with_status_6_refuses_seqloc_and_posts_maskinfo() {
    let input = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("dustmasker")
        .join("in")
        .join("basic.fa");
    let failure = crate::cli::NativeError::write_failure();
    let failure_text = String::from_utf8(failure.text().into_owned()).unwrap();
    for (outfmt, status) in [
        ("interval", 6),
        ("acclist", 6),
        ("fasta", 6),
        ("seqloc_asn1_text", 1),
        ("seqloc_xml", 1),
        ("maskinfo_asn1_bin", 6),
        ("maskinfo_xml", 6),
    ] {
        let words = [
            OsString::from("-in"),
            input.clone().into_os_string(),
            OsString::from("-outfmt"),
            OsString::from(outfmt),
        ];
        let mut err = Vec::new();
        assert_eq!(
            APP.run_with(&words, &mut std::io::empty(), &mut FullDisk, &mut err),
            status,
            "{outfmt}"
        );
        let err = String::from_utf8(err).unwrap();
        let expected = if outfmt.starts_with("maskinfo") {
            let mut object = Vec::new();
            assert_eq!(
                APP.run_with(&words, &mut std::io::empty(), &mut object, &mut Vec::new()),
                0
            );
            crate::report::ostream::close_failure_posts("", object.len())
                .into_iter()
                .map(|line| String::from_utf8(line).unwrap())
                .collect::<String>()
                + &failure_text
        } else if status == failure.exit {
            failure_text.clone()
        } else {
            format!(
                "Error: a failed write of the -outfmt {outfmt} output (NCBI's serial stream \
                     reports it) is not supported by LOSAT's DUSTMASKER\n"
            )
        };
        assert_eq!(err, expected, "{outfmt}");
    }
}

// NCBI 2.17.0 with `-out /dev/full` (WW4f R2, probe 4 of part N, WW/ww4f/logs/r2n/probe4): a
// `maskinfo_*` object of up to 8,190 bytes gets the posts of the serial stream's failed `Close`,
// then the run's end (exit status 0, where LOSAT ends with "BLAST failed to write output", exit
// status 6: RGCUT-1) or its input's failure; one of 8,191 bytes or more fails a
// write before the `Close`, which aborts NCBI (exit status 134): LOSAT's refusal. The `-out`
// file opens as the command line's (`open_output_file`): LOSAT Web's `/dev/full` (`run_in`) on
// every host, and the system's (`run_with`) where the host has one.
#[test]
fn a_maskinfo_object_of_8191_bytes_or_more_on_a_failed_out_file_is_refused() {
    use crate::report::run_files::{FileReceiver, RunFiles};

    /// LOSAT Web's receiver of the run's files, which keeps none.
    struct Dropped;
    impl FileReceiver for Dropped {
        fn receive(&self, _: &[u8], _: &[u8]) -> std::io::Result<()> {
            Ok(())
        }
    }
    let words = [
        OsString::from("-outfmt"),
        OsString::from("maskinfo_asn1_text"),
        OsString::from("-parse_seqids"),
    ];
    let full_words: Vec<OsString> = words
        .iter()
        .cloned()
        .chain(["-out", "/dev/full"].map(OsString::from))
        .collect();
    // `n` records whose ids take `pad` more bytes, from the last id back: each id stays a local
    // id under `-parse_seqids` (at most `kMaxLocalIDLength`, 50 bytes; a longer one fails the
    // read, exit status 3).
    let input = |n: usize, pad: usize, fail: bool| {
        let room = crate::seqid::parse::MAX_LOCAL_ID_LENGTH - "s0000".len();
        assert!(pad <= n * room, "{pad} bytes of padding in {n} ids");
        let mut text = String::new();
        for i in 0..n {
            let pad = pad.saturating_sub((n - 1 - i) * room).min(room);
            text.push_str(&format!(
                ">s{i:04}{}\nACGTTGCAGGCTAACGTAGCTAGGATCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGCTAGC\n",
                "x".repeat(pad)
            ));
        }
        if fail {
            text.push_str(">bad\n>after\nACGT\n");
        }
        text.into_bytes()
    };
    // The run on a writer that takes its writes: exit status, the object, the standard error.
    let run = |text: &[u8]| {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = APP.run_with(&words, &mut &text[..], &mut out, &mut err);
        (status, out.len(), String::from_utf8(err).unwrap())
    };
    // The runs with `-out /dev/full`: exit status and standard error of each.
    let full_runs = |text: &[u8]| {
        let mut runs = Vec::new();
        let mut err = Vec::new();
        let status = APP.run_in(
            &full_words,
            &RunFiles::receiver(std::sync::Arc::new(Dropped)),
            &mut &text[..],
            &mut Vec::new(),
            &mut err,
        );
        runs.push(("web", status, String::from_utf8(err).unwrap()));
        if std::path::Path::new("/dev/full").exists() {
            let mut err = Vec::new();
            let status = APP.run_with(&full_words, &mut &text[..], &mut Vec::new(), &mut err);
            runs.push(("system", status, String::from_utf8(err).unwrap()));
        }
        runs
    };
    let mut n = 1;
    while run(&input(n + 1, 0, false)).1 <= 8190 {
        n += 1;
    }
    let pad = 8190 - run(&input(n, 0, false)).1;
    for fail in [false, true] {
        for (more, length) in [(0, 8190), (1, 8191)] {
            let text = input(n, pad + more, fail);
            let (status, object, failure) = run(&text);
            assert_eq!(
                (object, status),
                (length, if fail { 3 } else { 0 }),
                "{fail}"
            );
            let expected = if length < 8191 {
                let posts: String = crate::report::ostream::close_failure_posts("", length)
                    .into_iter()
                    .map(|line| String::from_utf8(line).unwrap())
                    .collect();
                if status == 0 {
                    let end = crate::cli::NativeError::write_failure();
                    (end.exit, posts + &String::from_utf8_lossy(&end.text()))
                } else {
                    (status, posts + &failure)
                }
            } else {
                (
                    1,
                    "Error: a failed write of the -outfmt maskinfo_asn1_text output (NCBI's serial \
                     stream reports it) is not supported by LOSAT's DUSTMASKER\n"
                        .to_string(),
                )
            };
            for (device, full, err) in full_runs(&text) {
                assert_eq!((full, err), expected, "{device} {fail} {length}");
            }
        }
    }
}

// NCBI 2.17.0 with its standard output on `/dev/full` (WW4f R2, probe 4 of part N): an object
// that the standard output's buffer (4,096 bytes) holds at the serial stream's `Close` (ASN.1
// binary up to 4,095 bytes, ASN.1 text up to 4,096) gets the posts of its failed flush, exit
// status 0 (LOSAT's then "BLAST failed to write output", exit status 6: RGCUT-1); one byte more
// fails a write before the `Close`, which aborts NCBI: LOSAT's refusal.
// The caller's writer of a library run is the standard output, as `tests/masker_fixtures.rs`'
// run of the command line with the same inputs (`in/stdout_full_*.fa`) and words (review R2 of
// WW4f, F1).
#[test]
fn a_maskinfo_object_on_a_failed_callers_writer_ends_as_on_the_command_lines_standard_output() {
    for (input, outfmt, length, aborts) in [
        ("stdout_full_bin_4095.fa", "maskinfo_asn1_bin", 4095, false),
        ("stdout_full_bin_4096.fa", "maskinfo_asn1_bin", 4096, true),
        (
            "stdout_full_text_4096.fa",
            "maskinfo_asn1_text",
            4096,
            false,
        ),
        ("stdout_full_text_4097.fa", "maskinfo_asn1_text", 4097, true),
    ] {
        let words = [
            OsString::from("-in"),
            std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/dustmasker/in")
                .join(input)
                .into_os_string(),
            OsString::from("-parse_seqids"),
            OsString::from("-outfmt"),
            OsString::from(outfmt),
        ];
        let mut object = Vec::new();
        assert_eq!(
            APP.run_with(&words, &mut std::io::empty(), &mut object, &mut Vec::new()),
            0
        );
        assert_eq!(object.len(), length, "{input}");
        let mut err = Vec::new();
        let status = APP.run_with(&words, &mut std::io::empty(), &mut FullDisk, &mut err);
        let expected = if aborts {
            (
                1,
                format!(
                    "Error: a failed write of the -outfmt {outfmt} output (NCBI's serial stream \
                     reports it) is not supported by LOSAT's DUSTMASKER\n"
                ),
            )
        } else {
            let end = crate::cli::NativeError::write_failure();
            (
                end.exit,
                crate::report::ostream::close_failure_posts("", length)
                    .into_iter()
                    .map(|line| String::from_utf8(line).unwrap())
                    .collect::<String>()
                    + &String::from_utf8_lossy(&end.text()),
            )
        };
        assert_eq!(
            (status, String::from_utf8(err).unwrap()),
            expected,
            "{input}"
        );
    }
}

// The library API's run (`run_with`) runs NCBI's application start as the command line's
// does (line RG item E1w-2): the file of `-conffile` is loaded in place of `dustmasker.ini` (a
// name that is not a file is NCBI's critical post and abort, exit status 255: the table's row
// `conf_missing`), and `-dryrun` ends the run after the arguments, reading no input.
#[test]
fn conffile_and_dryrun_run_as_on_the_command_line() {
    let missing = "losat-dustmasker-unit-missing.ini";
    assert_eq!(
        run_words(&["-conffile", missing]),
        (
            255,
            String::new(),
            format!("Critical: (106.23) Registry file \"{missing}\" not found, aborting.\n")
        )
    );
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-dustmasker-unit-conffile-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let conffile = dir.join("c.ini");
    std::fs::write(&conffile, "[BLAST]\n").unwrap();
    let conffile = conffile.to_str().unwrap();
    let missing_input = dir.join("missing.fa");
    let missing_input = missing_input.to_str().unwrap();
    for line in [
        &["-dryrun"][..],
        &["-in", missing_input, "-dryrun"],
        &["-conffile", conffile, "-dryrun"],
        &["-dryrun", "-outfmt", "fasta", "-in", missing_input],
    ] {
        assert_eq!(
            run_words(line),
            (0, String::new(), String::new()),
            "{line:?}"
        );
    }
    // A file that loads changes nothing: the empty input's run, as without it.
    assert_eq!(run_words(&["-conffile", conffile]), run_words(&[]));
    let _ = std::fs::remove_dir_all(&dir);
}

// `s_StringToInt8` reads a hexadecimal value of a key without a constraint (NCBI 2.17.0:
// `-window 0x10` runs, probe `big_win_0x10`); `-window 0x` is 0.
#[test]
fn integer_keys_take_hexadecimal_values() {
    let words = |line: &[&str]| -> Vec<OsString> { line.iter().map(OsString::from).collect() };
    let args = crate::ncbi_app::args::parse(&TOOL, &words(&["-window", "0x10"])).unwrap();
    assert_eq!(args.integer("window"), Some(16));
    assert_eq!(args.integer("level"), Some(20));
    assert_eq!(args.integer("linker"), Some(1));
    assert_eq!(
        args.bytes("outfmt").as_deref(),
        Some(b"interval".as_slice())
    );
    assert_eq!(args.bytes("infmt").as_deref(), Some(b"fasta".as_slice()));
    assert!(!args.flag("parse_seqids") && !args.given("window-x"));
    let args = crate::ncbi_app::args::parse(&TOOL, &words(&["-window=0X"])).unwrap();
    assert_eq!(args.integer("window"), Some(0));
}
