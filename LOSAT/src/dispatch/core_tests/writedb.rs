//! The tests of the database writer (`writedb/tests.rs`) that read files named from the working
//! directory, `LOSAT/` (the runs of `makeblastdb_v5_cases.rs`, which makeblastdb 2.17.0 made from
//! there, and inputs under `tests/`), and the driver of an external gate that reads its words
//! through the command line's reader (`dispatch::try_parse_from`). Their helpers shared with the
//! shared layer's tests are in `LOSAT/tests/makeblastdb_run_support/mod.rs`.
//!
//! No NCBI counterpart: test plumbing.

use std::path::PathBuf;

#[cfg(unix)]
use super::makeblastdb_run_support::{base_in, files_named};
use super::makeblastdb_run_support::{
    fnv1a, mask_column_date, parse_json_words, parse_makedb_words, replace_bytes, time_of,
    v5_markers, Expected, LINUX,
};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::utils::test_dir::TempDir;
use crate::writedb::makeblastdb::run_with;

mod makeblastdb_v5_cases;
use makeblastdb_v5_cases::{V5Case, V5_CASES};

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

/// The driver of the S3b and S3c gates of the makedb-v5 line
/// (`makedb-v5-20261029/scripts/s3b_gate.py`, `s3c_gate.py --lib`): as `writedb::tests::s3a_gate`,
/// for the manifest named by `LOSAT_S3B_GATE_MANIFEST`. The words go through LOSAT's command line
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
