//! `losat blastdb_aliastool` against NCBI BLAST+ 2.17.0 blastdb_aliastool: each row of
//! `tests/fixtures/blastdb_aliastool/cases.tsv` runs in its own copy of `in/` and gives NCBI's
//! standard output, standard error (in LOSAT's words, `losat::wording`; the run's directory
//! replaced by `<RUN>`) and exit status (`ncbi/<row>.{out,err,rc}`) and, for each file the run made,
//! changed or removed (in `in/` too), its size and FNV-1a digest (`ncbi/<row>.files`; the date of an
//! alias file and of a binary seqid list replaced by `<DATE>`, its size `*`), frozen from the oracle
//! of row RG-D2a (2026-11-24; README.md of the directory). NCBI is not run here. A row whose
//! output file cannot be made, which NCBI ends with exit status 0, ends with LOSAT's text of a
//! failed write and exit status 6 (`failed_write_end`). On Windows the expected bytes are NCBI's as
//! its code writes them there: the paths of its messages (`ncbi_windows_paths`), the titles it takes
//! from a path given with `/` (`as_on_linux`); on Windows and macOS, the rows whose input it reads
//! otherwise there (`READ_ON_WINDOWS_AND_MACOS_AS`).
//! Every row runs through the library API too (`losat::api::run_blastdb_aliastool`, by
//! `examples/library_command_line`).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::library_examples::example_binary;
use crate::ncbi_windows_paths::{
    canonical, mapped_file_paths_on_platform, ncbi_paths_on_windows,
    text_file_as_on_linux_or_marked, NOT_NCBIS_WINDOWS_LINE_ENDS,
};

mod temp_support;
use temp_support::empty_home;
mod windows_text_mode_support;
use windows_text_mode_support::windows_text_mode;

/// `tests/fixtures/blastdb_aliastool`.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdb_aliastool")
}

/// The rows of the table: the name and the command-line words.
fn cases() -> Vec<(String, Vec<String>)> {
    let table = fs::read_to_string(fixtures().join("cases.tsv")).unwrap();
    table
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| {
            let (name, arguments) = line.split_once('\t').unwrap_or((line, ""));
            (name.to_string(), words(arguments))
        })
        .collect()
}

/// The words of `text` as bash splits them: spaces separate words, single quotes keep their text
/// (the table's only quoting).
fn words(text: &str) -> Vec<String> {
    let mut words = Vec::new();
    let mut word: Option<String> = None;
    let mut quoted = false;
    for c in text.chars() {
        match c {
            '\'' => {
                quoted = !quoted;
                word.get_or_insert_with(String::new);
            }
            ' ' if !quoted => {
                if let Some(word) = word.take() {
                    words.push(word);
                }
            }
            _ => word.get_or_insert_with(String::new).push(c),
        }
    }
    words.extend(word);
    words
}

/// FNV-1a 64 of `bytes`.
fn fnv1a64(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// The bytes of a file that holds the run's date with the date replaced by `<DATE>`: the
/// `MM/DD/YYYY hh:mm:ss` of an alias file's header, and in a binary seqid list its date
/// (`temp_support::undated_seqid_list`: its size field zeroed only when it holds the file's
/// length); `None` for another file.
fn masked(name: &str, bytes: &[u8]) -> Option<Vec<u8>> {
    if [".pal", ".nal", ".pvl", ".nvl"]
        .iter()
        .any(|extension| name.ends_with(extension))
    {
        let marker = b"# Alias file created ";
        let at = bytes.windows(marker.len()).position(|w| w == marker)? + marker.len();
        let mut out = bytes[..at].to_vec();
        out.extend_from_slice(b"<DATE>");
        out.extend_from_slice(&bytes[at + "MM/DD/YYYY hh:mm:ss".len()..]);
        return Some(out);
    }
    if name.ends_with(".bsl") {
        return temp_support::undated_seqid_list(bytes);
    }
    None
}

/// A command of `binary` with no LOSAT, NCBI or BLAST variable, run in `dir` in UTC.
fn command(binary: &Path, dir: &Path) -> Command {
    let mut command = Command::new(binary);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command.env("NCBI_CONFIG_PATH", dir);
    empty_home(&mut command, dir);
    command.env("TZ", "UTC").current_dir(dir);
    command
}

fn copy_tree(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_tree(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), target).unwrap();
        }
    }
}

/// Every file below `dir` with its bytes, by its `/`-separated path relative to `dir`.
fn listing(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut found = BTreeMap::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(at) = stack.pop() {
        for entry in fs::read_dir(&at).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                stack.push(path);
            } else {
                let relative = path.strip_prefix(dir).unwrap();
                let parts: Vec<String> = relative
                    .components()
                    .map(|part| part.as_os_str().to_string_lossy().into_owned())
                    .collect();
                found.insert(parts.join("/"), fs::read(&path).unwrap());
            }
        }
    }
    found
}

/// What a run gave: stdout, stderr, exit status, and the files it made, changed or removed
/// (`path\tsize\tdigest`).
type Run = (Vec<u8>, Vec<u8>, i32, String);

/// `bytes` with the run's directory `dir` replaced by `<RUN>`, on Windows also where the message
/// of a mapped file names it with `/` (`mapped_file_paths_on_platform`).
fn with_run(bytes: &[u8], dir: &Path) -> Vec<u8> {
    let run = dir.as_os_str().as_encoded_bytes();
    let mapped = if cfg!(windows) {
        dir.to_string_lossy().replace('\\', "/").into_bytes()
    } else {
        run.to_vec()
    };
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i..].starts_with(run) || bytes[i..].starts_with(&mapped) {
            out.extend_from_slice(b"<RUN>");
            i += run.len();
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    out
}

/// The run of `binary` (`losat`, or the library's example) with `blastdb_aliastool words` in a
/// fresh copy of `in/`, in the directory `dir`.
fn run(binary: &Path, dir: &Path, words: &[String]) -> Run {
    let _ = fs::remove_dir_all(dir);
    copy_tree(&fixtures().join("in"), &dir.join("in"));
    let dir = canonical(dir);
    let before = listing(&dir);
    let output = command(binary, &dir)
        .arg("blastdb_aliastool")
        .args(words)
        .stdin(Stdio::null())
        .output()
        .unwrap();
    let after = listing(&dir);
    let mut files = String::new();
    for (path, bytes) in &after {
        if before.get(path) == Some(bytes) {
            continue;
        }
        let bytes = &as_on_linux(path, bytes, words);
        match masked(path, bytes) {
            Some(masked) => files.push_str(&format!("{path}\t*\t{:016x}\n", fnv1a64(&masked))),
            None => files.push_str(&format!(
                "{path}\t{}\t{:016x}\n",
                bytes.len(),
                fnv1a64(bytes)
            )),
        }
    }
    for path in before.keys().filter(|path| !after.contains_key(*path)) {
        files.push_str(&format!("{path}\tREMOVED\t-\n"));
    }
    (
        with_run(&output.stdout, &dir),
        with_run(&output.stderr, &dir),
        output.status.code().unwrap(),
        files,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:50-59
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:409-412
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:586-591
/// The bytes `bytes` of the file `path` that the row `words` made, as NCBI's Linux build, whose
/// bytes are frozen, writes them. The title that NCBI's blastdb_aliastool takes from a path of the
/// command line is the path after its last separator of the platform (`SeqDB_RemoveDirName`:
/// `CFile::GetPathSeparator()`, `\` on Windows), so on Windows a path given with `/` keeps its
/// directories in the title: an alias file's `TITLE in/p4 limited by ...` (`-db in/p4` without
/// `-title`) and a binary seqid list's title `in/ids.txt` (`-seqid_file_in in/ids.txt` without
/// `-seqid_title`, whose title length and file size fields count them). They are taken out again
/// here. A file whose title on Windows is not the one NCBI writes there (such as the Linux title)
/// gets `NOT_NCBIS_WINDOWS_TITLE` in front, so its digest is none of NCBI's. A file with no title
/// (the volume alias files of `-oid_masks`, the empty list of a failed conversion) is as it is
/// (`alias_without_title_directories`, `seqid_list_without_title_directories`), and so are the
/// bytes off Windows and a file whose title no such path gives. NCBI writes an alias file (`.pal`,
/// `.nal`, and `-vdblist`'s `.pvl`, `.nvl`) through an `ofstream` in text mode, whose lines end
/// in `\r\n` on Windows: they end in `\n` again here, before the title, and an alias file with a
/// line that does not end so gets `NOT_NCBIS_WINDOWS_LINE_ENDS` in front
/// (`text_file_as_on_linux_or_marked`), which the title's step keeps.
fn as_on_linux(path: &str, bytes: &[u8], words: &[String]) -> Vec<u8> {
    let alias = [".pal", ".nal", ".pvl", ".nvl"]
        .iter()
        .any(|extension| path.ends_with(extension));
    let lines;
    let bytes = if alias {
        lines = text_file_as_on_linux_or_marked(bytes);
        lines.as_slice()
    } else {
        bytes
    };
    let value = |option: &str| {
        words
            .windows(2)
            .find(|pair| pair[0] == option)
            .map(|pair| pair[1].as_str())
    };
    // The directories (up to the last `/`) of the path `option` names, when no title option
    // `title` replaces the title taken from it.
    let directories = |option: &str, title: &str| {
        let path = value(option).filter(|_| cfg!(windows) && value(title).is_none())?;
        path.rfind('/').map(|at| &path.as_bytes()[..=at])
    };
    let on_linux = if path.ends_with(".pal") || path.ends_with(".nal") {
        directories("-db", "-title").map(|dir| alias_without_title_directories(bytes, dir))
    } else if path.ends_with(".bsl") {
        directories("-seqid_file_in", "-seqid_title")
            .map(|dir| seqid_list_without_title_directories(bytes, dir))
    } else {
        None
    };
    match on_linux {
        None => bytes.to_vec(),
        Some(Some(on_linux)) => on_linux,
        Some(None) => [NOT_NCBIS_WINDOWS_TITLE, bytes].concat(),
    }
}

/// What `as_on_linux` puts in front of a file whose title is not the one NCBI writes on Windows.
const NOT_NCBIS_WINDOWS_TITLE: &[u8] = b"(no title as NCBI writes it on Windows)\n";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:573-598
/// The alias file `bytes` with the directories `dir` taken out of the start of its title (the
/// line `TITLE <dir>...`); none for a file whose title line does not start with them. A file
/// with no title line is as it is: `-oid_masks` writes the title only into the alias file of the
/// database, and the alias file of each of its volumes holds `DBLIST`, `OIDLIST` and
/// `OID_MASK_TYPE` alone.
fn alias_without_title_directories(bytes: &[u8], dir: &[u8]) -> Option<Vec<u8>> {
    let line_at = |line: &[u8]| {
        (0..bytes.len())
            .find(|&at| (at == 0 || bytes[at - 1] == b'\n') && bytes[at..].starts_with(line))
    };
    let line = [b"TITLE ".as_slice(), dir].concat();
    match line_at(&line) {
        Some(at) => Some([&bytes[..at + b"TITLE ".len()], &bytes[at + line.len()..]].concat()),
        None if line_at(b"TITLE ").is_some() => None,
        None => Some(bytes.to_vec()),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:593
/// The binary seqid list `bytes` (a 0 byte, the file's size, 8 bytes, the title's length, the
/// title, ...) with the directories `dir` taken out of the start of its title and out of the size
/// and length fields that count them; none for a list whose title does not start with them. A
/// file that holds no list is as it is: the conversion opens its output before it reads the ids,
/// so one that fails leaves the file empty.
fn seqid_list_without_title_directories(bytes: &[u8], dir: &[u8]) -> Option<Vec<u8>> {
    if bytes.len() <= 21 || bytes[0] != 0 {
        return Some(bytes.to_vec());
    }
    let length = u32::from_le_bytes(bytes[17..21].try_into().unwrap()) as usize;
    let size = u64::from_le_bytes(bytes[1..9].try_into().unwrap());
    let size = size.checked_sub(dir.len() as u64)?;
    let title = bytes.get(21..21 + length)?;
    let rest = title.strip_prefix(dir)?;
    let length = u32::try_from(rest.len()).unwrap();
    Some(
        [
            &bytes[..1],
            &size.to_le_bytes(),
            &bytes[9..17],
            &length.to_le_bytes(),
            rest,
            &bytes[21 + title.len()..],
        ]
        .concat(),
    )
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:167-169
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:580-585
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:360-372
// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:196-208
// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:90-104
/// The rows whose input NCBI's builds for Windows and macOS read as other lines than its Linux
/// build, and the row of the lines they read there, whose NCBI run is the row's on those platforms.
/// On Windows `-gi_file_in` is an input file opened without `fBinary`, which the C runtime reads in
/// text mode (`\r\n` as `\n`, the end at a Ctrl-Z), so G06's `in/gi_crlf.txt` is read there as
/// G17's `in/gi_lf.txt` (`text_mode_pairs_name_the_bytes_windows_reads`). On macOS
/// `ConvertGiFile` reads its lines with `NcbiGetlineEOL`, which on `NCBI_OS_DARWIN` ends a line at
/// a `\r`, a `\n` or the pair `\r\n`, so the lines it reads of `in/gi_crlf.txt` are those of
/// `in/gi_lf.txt`, where Linux keeps each `\r` and converts no GI
/// (`darwin_pairs_name_the_lines_macos_reads`). Both tests check each pair on every platform.
const READ_ON_WINDOWS_AND_MACOS_AS: [(&str, &str); 1] = [("G06", "G17")];

/// The row whose NCBI run the row `name` gives on this platform (`READ_ON_WINDOWS_AND_MACOS_AS`).
fn ncbi_row(name: &str) -> &str {
    READ_ON_WINDOWS_AND_MACOS_AS
        .iter()
        .find(|(row, _)| (cfg!(windows) || cfg!(target_os = "macos")) && *row == name)
        .map_or(name, |(_, read_as)| read_as)
}

/// NCBI's run `ncbi` with the paths of its messages as NCBI's code writes them on the platform of
/// the run (`ncbi_paths_on_windows` of the run's directory `<RUN>` and
/// `mapped_file_paths_on_platform` on Windows).
fn paths_on_platform(ncbi: Run) -> Run {
    if !cfg!(windows) {
        return ncbi;
    }
    let on_windows = |bytes: Vec<u8>| match String::from_utf8(bytes) {
        Ok(text) => ncbi_paths_on_windows(&text, &["<RUN>"]).into_bytes(),
        Err(error) => error.into_bytes(),
    };
    let (out, err, status, files) = ncbi;
    let err = mapped_file_paths_on_platform(on_windows(err));
    (on_windows(out), err, status, files)
}

/// NCBI's run of the row `name`, its standard error in LOSAT's words (`losat::wording`).
fn expected(name: &str) -> Run {
    let file = |extension: &str| fixtures().join("ncbi").join(format!("{name}.{extension}"));
    let err = losat::wording::losat_bytes(&fs::read(file("err")).unwrap()).into_owned();
    let out = losat::wording::losat_output_bytes(&fs::read(file("out")).unwrap()).into_owned();
    (
        out,
        err,
        fs::read_to_string(file("rc"))
            .unwrap()
            .trim()
            .parse()
            .unwrap(),
        fs::read_to_string(file("files")).unwrap(),
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255 (cited at
// `cli::NativeError::write_failure`)
/// NCBI's run `ncbi` of a row whose output file (`-out`'s alias file, `-seqid_file_out`,
/// `-gi_file_out`) is named in a directory that the run's directory `dir` does not have, in the end
/// that LOSAT gives it: NCBI's blastdb_aliastool makes no file and ends with exit status 0 (rows
/// V10, C14), LOSAT writes the same bytes and texts and ends with "BLAST failed to write output",
/// exit status 6 (line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A: a failed run ends with an exit
/// status other than 0; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 10, version 1.50). A row
/// that NCBI ends otherwise is NCBI's.
fn failed_write_end(dir: &Path, words: &[String], ncbi: Run) -> Run {
    let unmade = words.windows(2).any(|pair| {
        matches!(
            pair[0].as_str(),
            "-out" | "-seqid_file_out" | "-gi_file_out"
        ) && Path::new(&pair[1])
            .parent()
            .is_some_and(|parent| !parent.as_os_str().is_empty() && !dir.join(parent).is_dir())
    });
    match ncbi {
        (out, mut err, 0, files) if unmade => {
            err.extend_from_slice(b"BLAST failed to write output\n");
            (out, err, 6, files)
        }
        ncbi => ncbi,
    }
}

fn scratch(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("blastdb_aliastool-{name}-{}", std::process::id()))
}

/// The text of `bytes` for a report, cut to 800 characters.
fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).chars().take(800).collect()
}

/// The rows whose run by `binary` differs from NCBI's (`library`: the example, which ends every
/// failure with exit status 1).
fn rows_that_differ(binary: &Path, library: bool) -> Vec<String> {
    let tag = if library { "lib" } else { "cli" };
    let mut differ = Vec::new();
    for (name, words) in cases() {
        let dir = scratch(&format!("{tag}-{name}"));
        let got = run(binary, &dir, &words);
        let mut want = failed_write_end(&dir, &words, paths_on_platform(expected(ncbi_row(&name))));
        if library {
            want.2 = i32::from(want.2 != 0);
        }
        if got != want {
            eprintln!(
                "--- {name}: LOSAT status {}, NCBI {}\nLOSAT stdout: {:?}\nNCBI stdout:  {:?}\n\
                 LOSAT stderr: {:?}\nNCBI stderr:  {:?}\nLOSAT files:\n{}NCBI files:\n{}",
                got.2,
                want.2,
                text(&got.0),
                text(&want.0),
                text(&got.1),
                text(&want.1),
                got.3,
                want.3,
            );
            differ.push(name);
        } else {
            let _ = fs::remove_dir_all(&dir);
        }
    }
    differ
}

#[test]
fn blastdb_aliastool_gives_ncbis_bytes() {
    let differ = rows_that_differ(Path::new(env!("CARGO_BIN_EXE_losat")), false);
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

#[test]
fn blastdb_aliastool_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ(&example_binary("library_command_line"), true);
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

/// Each pair of `READ_ON_WINDOWS_AND_MACOS_AS`: the second row is the first with its input file replaced by
/// one of the bytes that the text mode of Windows reads from it (`windows_text_mode`: before the
/// first Ctrl-Z, each `\r\n` as `\n`), and the bytes differ, so the pair is not a row that runs
/// as on Linux.
#[test]
fn text_mode_pairs_name_the_bytes_windows_reads() {
    let rows: BTreeMap<String, Vec<String>> = cases().into_iter().collect();
    for (row, read_as) in READ_ON_WINDOWS_AND_MACOS_AS {
        let (words, read_as_words) = (&rows[row], &rows[read_as]);
        let at = words.iter().position(|word| word == "-gi_file_in").unwrap() + 1;
        let mut replaced = words.clone();
        replaced[at].clone_from(&read_as_words[at]);
        assert_eq!(&replaced, read_as_words, "{row} and {read_as}");
        let bytes = fs::read(fixtures().join(&words[at])).unwrap();
        let text_mode = windows_text_mode(&bytes);
        assert_ne!(
            text_mode, bytes,
            "{row}: {} reads the same on Windows",
            words[at]
        );
        assert_eq!(
            text_mode,
            fs::read(fixtures().join(&read_as_words[at])).unwrap(),
            "{read_as}: {}",
            read_as_words[at]
        );
    }
}

/// The lines, not empty, that NCBI's `ConvertGiFile` reads of `bytes` with `NcbiGetlineEOL` (it
/// skips the empty ones): on macOS (`NCBI_OS_DARWIN`, `NcbiGetline` with the delimiters `\r\n`) a
/// line ends at a `\r`, a `\n` or the pair `\r\n`; on Linux at a `\n` only.
fn gi_lines(bytes: &[u8], darwin: bool) -> Vec<&[u8]> {
    bytes
        .split(|&byte| byte == b'\n' || (darwin && byte == b'\r'))
        .filter(|line| !line.is_empty())
        .collect()
}

/// Each pair of `READ_ON_WINDOWS_AND_MACOS_AS`: the lines that NCBI's build for macOS reads of the
/// first row's `-gi_file_in` are those it reads of the second row's, and its build for Linux reads
/// other lines of the first, so the pair is not a row that runs as on Linux.
#[test]
fn darwin_pairs_name_the_lines_macos_reads() {
    let rows: BTreeMap<String, Vec<String>> = cases().into_iter().collect();
    for (row, read_as) in READ_ON_WINDOWS_AND_MACOS_AS {
        let (words, read_as_words) = (&rows[row], &rows[read_as]);
        let at = words.iter().position(|word| word == "-gi_file_in").unwrap() + 1;
        let bytes = fs::read(fixtures().join(&words[at])).unwrap();
        let read_as_bytes = fs::read(fixtures().join(&read_as_words[at])).unwrap();
        assert_ne!(
            gi_lines(&bytes, true),
            gi_lines(&bytes, false),
            "{row}: {} reads the same on macOS",
            words[at]
        );
        assert_eq!(
            gi_lines(&bytes, true),
            gi_lines(&read_as_bytes, true),
            "{row} and {read_as}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:374
/// `as_on_linux`'s line ends, on every platform: an alias file (`.pal`, `.nal`, `.pvl`, `.nvl`)
/// whose lines end as NCBI's text-mode stream ends them on this platform (`\r\n` on Windows) is
/// given back with the Linux build's `\n`; one with the other line ends is marked on Windows and
/// is as it is elsewhere; a file that is not an alias file is as it is.
#[test]
fn only_alias_line_ends_as_ncbi_writes_them_are_given_back_or_marked() {
    let lf =
        b"#\n# Alias file created: Dec 10, 2026  5:00 PM\n#\nTITLE t\nDBLIST \"a\" \n".as_slice();
    let crlf: Vec<u8> = lf
        .iter()
        .flat_map(|&byte| {
            if byte == b'\n' {
                vec![b'\r', b'\n']
            } else {
                vec![byte]
            }
        })
        .collect();
    // What NCBI's text mode writes on this platform reads back to the Linux bytes; the other line
    // ends are marked on Windows and stay as they are elsewhere (where they are not Linux's).
    let (ncbi, other) = if cfg!(windows) {
        (crlf.as_slice(), lf)
    } else {
        (lf, crlf.as_slice())
    };
    let other_on_linux = if cfg!(windows) {
        [NOT_NCBIS_WINDOWS_LINE_ENDS, other].concat()
    } else {
        other.to_vec()
    };
    for path in ["db.pal", "db.nal", "v.pvl", "v.nvl"] {
        assert_eq!(as_on_linux(path, ncbi, &[]), lf, "{path}");
        assert_eq!(as_on_linux(path, other, &[]), other_on_linux, "{path}");
    }
    assert_eq!(as_on_linux("db.out", &crlf, &[]), crlf);
}

/// `as_on_linux`'s parts, on every platform, on files of NCBI's shapes: the title that NCBI's
/// build for Windows takes from a path given with `/` (`in/pvm`, `in/ids.txt`) is given back as
/// its Linux build writes it (`in/ids.bsl` is NCBI's list of `-seqid_file_in in/ids.txt`); the
/// Linux title is not NCBI's on Windows (none, so `as_on_linux` marks the file); and a file with
/// no title, the alias file of a volume of `-oid_masks` and the empty list of a failed
/// conversion, is as it is.
#[test]
fn only_a_title_taken_from_a_path_is_given_back_or_marked() {
    let volume = b"DBLIST pvm.00\nOIDLIST pvm.00.pxm\nOID_MASK_TYPE 1\n".as_slice();
    assert_eq!(
        alias_without_title_directories(volume, b"in/").as_deref(),
        Some(volume)
    );
    let linux = b"TITLE pvm limited by exclude model oid masks\nDBLIST oc.00 oc.01\n".as_slice();
    let windows = b"TITLE in/pvm limited by exclude model oid masks\nDBLIST oc.00 oc.01\n";
    assert_eq!(
        alias_without_title_directories(windows, b"in/").as_deref(),
        Some(linux)
    );
    assert_eq!(alias_without_title_directories(linux, b"in/"), None);

    assert_eq!(
        seqid_list_without_title_directories(b"", b"in/").as_deref(),
        Some(b"".as_slice())
    );
    let linux = fs::read(fixtures().join("in/ids.bsl")).unwrap();
    let length = u32::from_le_bytes(linux[17..21].try_into().unwrap()) as usize;
    assert_eq!(&linux[21..21 + length], b"ids.txt");
    let windows = [
        &linux[..1],
        &(linux.len() as u64 + 3).to_le_bytes(),
        &linux[9..17],
        &(length as u32 + 3).to_le_bytes(),
        b"in/",
        &linux[21..],
    ]
    .concat();
    assert_eq!(
        seqid_list_without_title_directories(&windows, b"in/"),
        Some(linux.clone())
    );
    assert_eq!(seqid_list_without_title_directories(&linux, b"in/"), None);
}
