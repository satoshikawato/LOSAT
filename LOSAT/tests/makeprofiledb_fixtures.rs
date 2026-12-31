//! `losat makeprofiledb` against NCBI BLAST+ 2.17.0 makeprofiledb (`-dbtype rps` and
//! `-dbtype delta`): each row of `tests/fixtures/makeprofiledb/cases.tsv` runs in its own copy of
//! `in/` and gives NCBI's standard output, standard error (in LOSAT's words, `losat::wording`)
//! and exit status (`ncbi/<row>.{out,err,rc}`) and, for each file the run wrote, its size and
//! FNV-1a digest (`ncbi/<row>.files`; the date of a `.pin` or `.pal` file replaced by `<DATE>`,
//! its size `*`; on Windows the files read back to Linux's, `as_on_linux`; where LMDB's pages are
//! not Linux's 4096 bytes, as on macOS on Apple silicon, an LMDB file is checked for whole pages
//! of the host's size, `lmdb_pages::losat_lmdb_line` and `ncbi_lmdb_line`), frozen from the oracle of row
//! PS10a (2026-11-21; README.md of the directory) and subsequent PS10/PS14 rows. NCBI is not run
//! here. Then `losat rpsblast` on databases that `losat makeprofiledb` built gives NCBI rpsblast's
//! bytes on NCBI makeprofiledb's databases (`rps/`).
//! Every row runs through the library API too (`losat::api::run_makeprofiledb`, by
//! `examples/library_command_line`).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::library_examples::example_binary;
use crate::lmdb_pages::{host_lmdb_page, losat_lmdb_line, ncbi_lmdb_line, recorded_page_size};
use crate::ncbi_windows_paths::text_file_as_on_linux_or_marked;

/// `tests/fixtures/makeprofiledb`.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb")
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

/// The bytes of a file that holds the build's date with the date replaced by `<DATE>`: in a
/// `.pin` file the date's 4-byte length and its bytes with their padding (`Nov 21, 2026  5:07
/// AM`), in a `.pal` file the `MM/DD/YYYY hh:mm:ss` of its first line; `None` for another file.
pub(crate) fn masked(name: &str, bytes: &[u8]) -> Option<Vec<u8>> {
    const MONTHS: [&[u8]; 12] = [
        b"Jan ", b"Feb ", b"Mar ", b"Apr ", b"May ", b"Jun ", b"Jul ", b"Aug ", b"Sep ", b"Oct ",
        b"Nov ", b"Dec ",
    ];
    if name.ends_with(".pin") {
        // The date field: its length (with the padding), then a month's name, the time and AM or
        // PM, then NULs.
        let field_length =
            |at: usize| u32::from_be_bytes(bytes[at - 4..at].try_into().unwrap()) as usize;
        let start = (4..bytes.len()).find(|&at| {
            let length = field_length(at);
            MONTHS.iter().any(|month| bytes[at..].starts_with(month))
                && (16..=40).contains(&length)
                && at + length <= bytes.len()
                && {
                    let text = &bytes[at..at + length];
                    let end = text.iter().rposition(|&b| b != 0).map_or(0, |i| i + 1);
                    text[..end].ends_with(b"AM") || text[..end].ends_with(b"PM")
                }
        })?;
        let length = field_length(start);
        let mut out = bytes[..start - 4].to_vec();
        out.extend_from_slice(b"<DATE>");
        out.extend_from_slice(&bytes[start + length..]);
        return Some(out);
    }
    if name.ends_with(".pal") {
        let marker = b"# Alias file created ";
        let at = bytes.windows(marker.len()).position(|w| w == marker)? + marker.len();
        let mut out = bytes[..at].to_vec();
        out.extend_from_slice(b"<DATE>");
        out.extend_from_slice(&bytes[at + "MM/DD/YYYY hh:mm:ss".len()..]);
        return Some(out);
    }
    None
}

// LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:3979-4003 (mdb_env_map)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:438-448
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:430
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:743
/// The bytes `bytes` of the file `name` that a run wrote, as LOSAT writes them on Linux, the
/// platform of NCBI's frozen files. On Windows LOSAT writes what NCBI's code writes there
/// (`writedb::platform`; not checked against a makeprofiledb.exe): an LMDB file (`.pdb`, `.ptf`)
/// is as long as its map (500000 bytes, grown where the data needs more), which its meta pages
/// record, and the LMDB name of a version 5 index file (`.pin`) is the database's name after its
/// last `\`. The bytes are read back to Linux's after the check that the file is as long as the
/// map of its newer meta page: the file ends after that meta page's last page, and the map size
/// of both meta pages is Linux's (700000000 bytes for `.pdb`, 300000000 for `.ptf`); the LMDB name
/// is the database's name after its last `/`. The alias file (`.pal`) and `.aux` are written
/// through NCBI's `ofstream` in text mode (makeprofiledb.cpp:743 opens `.aux` without
/// `ios::binary`), whose lines end in `\r\n` on Windows: they end in `\n` again here, and a file
/// with a line that does not end so gets `NOT_NCBIS_WINDOWS_LINE_ENDS` in front
/// (`text_file_as_on_linux_or_marked`).
fn as_on_linux(name: &str, bytes: Vec<u8>) -> Vec<u8> {
    if !cfg!(windows) {
        return bytes;
    }
    if name.ends_with(".pal") || name.ends_with(".aux") {
        return text_file_as_on_linux_or_marked(&bytes);
    }
    if name.ends_with(".pin") {
        let int4 = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
        // Version 5: the version, the molecule type, the volume, the title, then the LMDB name,
        // each string after its length. A refused run leaves an empty file.
        if bytes.len() < 16 || int4(0) != 5 {
            return bytes;
        }
        let lmdb_at = 12 + 4 + int4(12);
        let lmdb_end = lmdb_at + 4 + int4(lmdb_at);
        let lmdb = &bytes[lmdb_at + 4..lmdb_end];
        let base = lmdb.rsplit(|&byte| byte == b'/').next().unwrap();
        let mut out = bytes[..lmdb_at].to_vec();
        out.extend_from_slice(&(base.len() as u32).to_be_bytes());
        out.extend_from_slice(base);
        out.extend_from_slice(&bytes[lmdb_end..]);
        return out;
    }
    let linux_map_size: u64 = if name.ends_with(".pdb") {
        700_000_000
    } else if name.ends_with(".ptf") {
        300_000_000
    } else {
        return bytes;
    };
    // An `MDB_meta` after the page's header of 16 bytes: the magic number and the version (4
    // bytes each), the address (8), the map size (8), two `MDB_db` (48 bytes each), the last page
    // (8), the transaction id (8); LMDB's pages on Windows are of 4096 bytes.
    const PAGE: usize = 4096;
    const MAP_SIZE: usize = 16 + 4 + 4 + 8;
    const LAST_PAGE: usize = MAP_SIZE + 8 + 2 * 48;
    const TXNID: usize = LAST_PAGE + 8;
    let field = |page: usize, at: usize| {
        u64::from_le_bytes(bytes[page * PAGE + at..][..8].try_into().unwrap())
    };
    // A file without its two meta pages (a run refused before the environment was made) stays
    // as it is.
    if bytes.len() < 2 * PAGE {
        return bytes;
    }
    let newer = usize::from(field(1, TXNID) > field(0, TXNID));
    assert_eq!(
        bytes.len() as u64,
        field(newer, MAP_SIZE),
        "{name}: an LMDB file on Windows is as long as its map"
    );
    let end = (field(newer, LAST_PAGE) as usize + 1) * PAGE;
    let mut out = bytes[..end].to_vec();
    for page in 0..2 {
        out[page * PAGE + MAP_SIZE..][..8].copy_from_slice(&linux_map_size.to_le_bytes());
    }
    out
}

/// A command of `binary` with no LOSAT, NCBI or BLAST variable, run in `dir`.
fn command(binary: &Path, dir: &Path) -> Command {
    let mut command = Command::new(binary);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command.env("NCBI_CONFIG_PATH", dir).current_dir(dir);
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

/// The files below `dir` outside `in/`, as `/`-separated paths relative to it.
fn files_below(dir: &Path) -> Vec<String> {
    let mut found = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(at) = stack.pop() {
        for entry in fs::read_dir(&at).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                if path != dir.join("in") {
                    stack.push(path);
                }
            } else {
                let relative = path.strip_prefix(dir).unwrap();
                let parts: Vec<String> = relative
                    .components()
                    .map(|part| part.as_os_str().to_string_lossy().into_owned())
                    .collect();
                found.push(parts.join("/"));
            }
        }
    }
    found.sort();
    found
}

/// What a run gave: stdout, stderr, exit status, and the files it made (`path\tsize\tdigest`).
type Run = (Vec<u8>, Vec<u8>, i32, String);

/// The command line's binary.
fn losat() -> &'static Path {
    Path::new(env!("CARGO_BIN_EXE_losat"))
}

/// The run of `losat makeprofiledb words` in a fresh copy of `in/`, in the directory `dir`.
fn run(dir: &Path, words: &[String]) -> Run {
    run_by(losat(), dir, words)
}

/// `run` by `binary` (`losat`, or the library's example).
fn run_by(binary: &Path, dir: &Path, words: &[String]) -> Run {
    let _ = fs::remove_dir_all(dir);
    copy_tree(&fixtures().join("in"), &dir.join("in"));
    let output = command(binary, dir)
        .arg("makeprofiledb")
        .args(words)
        .stdin(Stdio::null())
        .output()
        .unwrap();
    let mut files = String::new();
    for path in files_below(dir) {
        let bytes = as_on_linux(&path, fs::read(dir.join(&path)).unwrap());
        if let Some(line) = losat_lmdb_line(&path, &bytes) {
            files.push_str(&line);
            continue;
        }
        match masked(&path, &bytes) {
            Some(masked) => files.push_str(&format!("{path}\t*\t{:016x}\n", fnv1a64(&masked))),
            None => files.push_str(&format!(
                "{path}\t{}\t{:016x}\n",
                bytes.len(),
                fnv1a64(&bytes)
            )),
        }
    }
    (
        output.stdout,
        output.stderr,
        output.status.code().unwrap(),
        files,
    )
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
        fs::read_to_string(file("files"))
            .unwrap()
            .lines()
            .map(|line| {
                let mut fields = line.split('\t');
                let (path, length) = (fields.next().unwrap(), fields.next().unwrap_or(""));
                length
                    .parse()
                    .ok()
                    .and_then(|length| ncbi_lmdb_line(path, length))
                    .unwrap_or_else(|| format!("{line}\n"))
            })
            .collect(),
    )
}

fn scratch(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("makeprofiledb-{name}-{}", std::process::id()))
}

// LMDB 0.9.24 (NCBI 598d8ae6 copy): c++/src/util/lmdb/mdb.c:3747 (the meta page records it)
/// LOSAT's LMDB files record the host's page size (LMDB's `GET_PAGESIZE`), the field that
/// `losat_lmdb_line` reads where the pages are not Linux's.
#[test]
fn makeprofiledb_s_lmdb_files_record_the_host_s_page_size() {
    let (_, words) = cases().into_iter().find(|(name, _)| name == "O00").unwrap();
    let dir = scratch("pages");
    let (_, _, status, _) = run(&dir, &words);
    assert_eq!(status, 0);
    for file in ["db.pdb", "db.ptf"] {
        let bytes = fs::read(dir.join(file)).unwrap();
        assert_eq!(recorded_page_size(&bytes), Some(host_lmdb_page()), "{file}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The rows whose run by `binary` differs from NCBI's (`library`: the example, which ends every
/// failure with exit status 1).
fn rows_that_differ(binary: &Path, library: bool) -> Vec<String> {
    let tag = if library { "lib" } else { "cli" };
    let mut differ = Vec::new();
    for (name, words) in cases() {
        // D36 uses a 248-byte basename so `.freq` (253 B) fits Unix `NAME_MAX` (255) while
        // `.wcounts` (256 B) fails in `x_WrapUpDelta`; on Windows `MAX_PATH` (260) prevents even
        // `.rps` from opening, so `makeprofiledb_delta_defers_wcounts_creation_until_wrapup`
        // covers late `.wcounts` failure on every platform.
        if cfg!(windows) && name == "D36" {
            continue;
        }
        let dir = scratch(&format!("{tag}-{name}"));
        let got = run_by(binary, &dir, &words);
        let mut want = expected(&name);
        if library {
            want.2 = i32::from(want.2 != 0);
        }
        if got != want {
            let text = |bytes: &[u8]| {
                String::from_utf8_lossy(bytes)
                    .chars()
                    .take(800)
                    .collect::<String>()
            };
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
fn makeprofiledb_gives_ncbis_bytes() {
    let differ = rows_that_differ(losat(), false);
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

#[test]
fn makeprofiledb_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ(&example_binary("library_command_line"), true);
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

// `in/l_QR*.lst` (row PS10d): queries in a nucleotide coding with fewer bytes than NCBI's
// writer reads for their length (NCBI's two runs of QR01 and QR02 wrote different `.psq` bytes,
// QR04 ended with SIGSEGV; README.md). LOSAT refuses each, whatever the profile: QR05 has
// frequency ratios only, where NCBI also stops with its error of the query's length.
#[test]
fn makeprofiledb_refuses_nucleotide_data_shorter_than_its_length() {
    for (list, what) in [
        (
            "QR01",
            "1 byte of ncbi2na data for a length of 6 (NCBI's makeprofiledb reads 2 bytes",
        ),
        (
            "QR02",
            "2 bytes of ncbi4na data for a length of 6 (NCBI's makeprofiledb reads 3 bytes",
        ),
        (
            "QR03",
            "2 letters of iupacna data for a length of 6 (NCBI's makeprofiledb reads 3 bytes of \
             their ncbi4na form",
        ),
        (
            "QR04",
            "0 bytes of ncbi2na data for a length of 6 (NCBI's makeprofiledb reads 2 bytes",
        ),
        (
            "QR05",
            "0 letters of iupacna data for a length of 6 (NCBI's makeprofiledb reads 3 bytes of \
             their ncbi4na form",
        ),
    ] {
        let dir = scratch(list);
        let words = words(&format!("-in in/l_{list}.lst -out db"));
        let (out, err, status, _) = run(&dir, &words);
        assert_eq!(
            (
                String::from_utf8_lossy(&out),
                String::from_utf8_lossy(&err),
                status
            ),
            (
                "".into(),
                format!(
                    "Error: a profile whose query has {what} there, past the data) is not \
                     supported by LOSAT's MAKEPROFILEDB\n"
                )
                .into(),
                1
            ),
            "{list}"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

// `in/l_QR06.lst`, `in/l_QR07.lst` (row PS10d): profiles with frequency ratios only whose query
// NCBI's run does not end in a defined way. QR06 (ncbi8na alone, review O6): NCBI's conversion
// error, then its writer's error posted as it closes, then the taxonomy writer's exception out
// of its destructor (`terminate`, exit status 134). QR07 (a gap): NCBI's conversion reads past
// its table of codings.
#[test]
fn makeprofiledb_refuses_a_query_where_ncbi_has_no_result() {
    for (list, err) in [
        (
            "QR06",
            "Error: LOSAT database creation error: Unable to process sequence for entry \
             [CDD:237976].\nError: an error (ERROR: Unknown conversion.) after which the \
             database's writer stops with another (Error: No tax info for any oid; NCBI's \
             makeprofiledb aborts there) is not supported by LOSAT's MAKEPROFILEDB\n",
        ),
        (
            "QR07",
            "Error: a profile of frequency ratios whose query's Seq-data is a gap (NCBI's \
             sequence conversion reads its coding past the end of its table) is not supported \
             by LOSAT's MAKEPROFILEDB\n",
        ),
    ] {
        let dir = scratch(list);
        let words = words(&format!("-in in/l_{list}.lst -out db"));
        let (out, got, status, _) = run(&dir, &words);
        assert_eq!(
            (
                String::from_utf8_lossy(&out),
                String::from_utf8_lossy(&got),
                status
            ),
            ("".into(), err.into(), 1),
            "{list}"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

/// `text` with the date of each `Posted date:` line (outfmt 0's database footer: the build date
/// that makeprofiledb wrote into the `.pin` file) replaced by `<DATE>`.
fn posted_date_masked(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for line in text.split_inclusive('\n') {
        match line.find("Posted date:") {
            Some(at) => {
                out.push_str(&line[..at]);
                out.push_str("Posted date:  <DATE>");
                if line.ends_with('\n') {
                    out.push('\n');
                }
            }
            None => out.push_str(line),
        }
    }
    out
}

// `in/l_QR08.lst`-`in/l_QR15.lst` (row PS10b): PSSM and binary defline inputs where NCBI's run
// has no defined result or depends on process state. QR08-QR10: `iupacna` byte >= 0x80 in a pair
// position before any final odd overhang byte, where NCBI's `x_ConvertIupacnaTo4na` indexes its
// table with a signed `char` and reads before the table (odd overhang `B18` and bytes < 0x80 `B19`
// are defined, and `mol na` `B20` stops with NCBI's molecule error first). QR11 and QR14:
// `:Seq-interval` pointer of another type than `PssmParameters` (binary and ASN.1 text; via
// `Names::PROFILE`). QR12: `NULL` `Seq-id` inside `ASN1_BlastDefLine` in version 5 with 0 prior
// OIDs (default, `-taxid 9606`, and empty `-taxid_map`, where NCBI's `~CWriteDB_TaxID` aborts
// after posting 802.5; v4, non-empty `-taxid_map`, `org`, `-index false` on the first slot, and
// v5 after a prior profile are frozen in `RB17`-`RB29`). QR13: 1 GiB string length past EOF
// (host-dependent memory). QR15: `NULL` `Seq-id` profile followed by a missing input file in v5
// and v4, where `~CWriteDB_Impl`'s `Close` throws `WriteDbError::Exception` in the unwinding of
// the input error and NCBI aborts (rc 134); the refusal stays on one line without the trailing
// line feed of `what()`.
#[test]
fn makeprofiledb_refuses_binary_and_iupacna_high_byte_defects() {
    let iupacna_err = |byte: &str, pos: usize| {
        format!(
            "Error: a profile whose query has an iupacna byte {byte} at position {pos} (NCBI's \
             makeprofiledb indexes its iupacna-to-ncbi4na table with a signed char and reads \
             before the table) is not supported by LOSAT's MAKEPROFILEDB\n"
        )
    };
    let other_si_err = |file: &str, at: &str| {
        format!(
            "Error: a profile that LOSAT's PSSM reader does not read ({file}: \
             ':Seq-interval', a value of the type Seq-interval where a PssmParameters belongs \
             ({at}): whether makeprofiledb reads it depends on the types its process has met \
             before) is not supported by LOSAT's MAKEPROFILEDB\n"
        )
    };
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    let null_post_802_5 = losat::wording::losat_text(
        "Error: (802.5) CObjectOStream: error at byte 15: \
        Blast-def-line-set.E.seqid.E: cannot write unassigned member NULL element while writing \
        container \n",
    )
    .into_owned();
    let qr12_v5_abort = format!(
        "{null_post_802_5}Error: an error (ERROR: byte 15: cannot write unassigned member NULL \
         element while writing container ) after which the database's writer stops with another \
         (Error: No tax info for any oid; NCBI's makeprofiledb aborts there) is not supported by \
         LOSAT's MAKEPROFILEDB\n"
    );
    let qr15_close_abort = format!(
        "{null_post_802_5}Error: an error (INPUT ERROR: in/nope.smp does not exists) after which \
         the database's writer stops with another (Error: byte 15: cannot write unassigned member \
         NULL element while writing container ; NCBI's makeprofiledb aborts there) is not \
         supported by LOSAT's MAKEPROFILEDB\n"
    );
    let cases = [
        ("QR08", "QR08", "-binary", iupacna_err("0x80", 0)),
        ("QR09", "QR09", "-binary", iupacna_err("0x80", 3)),
        ("QR10", "QR10", "-binary", iupacna_err("0x80", 0)),
        (
            "QR11",
            "QR11",
            "-binary",
            other_si_err("in/b_other_si.smp.bin", "byte 1250"),
        ),
        ("QR12_v5", "QR12", "", qr12_v5_abort.clone()),
        ("QR12_tid", "QR12", "-taxid 9606", qr12_v5_abort.clone()),
        (
            "QR12_tmap_empty",
            "QR12",
            "-taxid_map in/tmap_empty.txt",
            qr12_v5_abort,
        ),
        (
            "QR13",
            "QR13",
            "-binary",
            "Error: a profile that LOSAT's PSSM reader does not read (in/b_str_1g.smp.bin: a \
             string whose length (1073741824 bytes) passes the end of the file: makeprofiledb \
             allocates 1073741825 bytes for it, which succeeds or fails by the host's memory) is \
             not supported by LOSAT's MAKEPROFILEDB\n"
                .to_string(),
        ),
        (
            "QR14",
            "QR14",
            "",
            other_si_err("in/t_other_si.smp", "line 201"),
        ),
        ("QR15_v5", "QR15", "", qr15_close_abort.clone()),
        ("QR15_v4", "QR15", "-blastdb_version 4", qr15_close_abort),
    ];
    for (tag, list, extra, expected_err) in cases {
        let dir = scratch(tag);
        let argstr = if extra.is_empty() {
            format!("-in in/l_{list}.lst -out db")
        } else {
            format!("{extra} -in in/l_{list}.lst -out db")
        };
        let words = words(&argstr);
        let (out, got, status, _) = run(&dir, &words);
        assert_eq!(
            (
                String::from_utf8_lossy(&out),
                String::from_utf8_lossy(&got),
                status
            ),
            ("".into(), expected_err.into(), 1),
            "{tag}"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Writes `bytes` to `path`, whose name is not UTF-8: `false` where the file system refuses such a
/// name (`EILSEQ`: APFS, macOS's), which then refuses LOSAT's and NCBI's names alike.
#[cfg(unix)]
fn write_non_utf8_name(path: &Path, bytes: &[u8]) -> bool {
    match fs::write(path, bytes) {
        Ok(()) => true,
        Err(error)
            if rustix::io::Errno::from_io_error(&error) == Some(rustix::io::Errno::ILSEQ) =>
        {
            false
        }
        Err(error) => panic!("write {}: {error}", path.display()),
    }
}

/// Checks the run `output` in `dir` of a file system that refuses names that are not UTF-8
/// (`write_non_utf8_name`) against NCBI's on such a file system (NCBI BLAST+ 2.17.0's official
/// macOS binaries, arm64 and x64, probe run 48470506653 of 2026-12-10, where LOSAT's runs gave
/// the same): the exit status `status`, the error `stderr` byte for byte (the name's bytes that
/// are not UTF-8 written as they are), nothing on the standard output and no file but `in`.
#[cfg(unix)]
fn assert_names_refused(dir: &Path, output: &std::process::Output, status: i32, stderr: &[u8]) {
    assert_eq!(
        (
            output.status.code(),
            output.stdout.as_slice(),
            output.stderr.as_slice()
        ),
        (Some(status), &b""[..], stderr),
        "stdout {:?}, stderr {:?}, NCBI's stderr {:?}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(stderr),
    );
    let names: Vec<_> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name())
        .collect();
    assert_eq!(names, ["in"]);
}

#[cfg(unix)]
#[test]
fn makeprofiledb_binary_handles_non_utf8_paths() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;

    let dir = scratch("bin-nonutf8");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("in")).unwrap();
    let smp_bytes = fs::read(fixtures().join("in/nv01.smp.bin")).unwrap();
    let bad_name = OsStr::from_bytes(b"bad_\xff_name.smp.bin");
    let names_kept = write_non_utf8_name(&dir.join("in").join(bad_name), &smp_bytes);
    fs::write(dir.join("in/list.lst"), b"in/bad_\xff_name.smp.bin\n").unwrap();
    let out_name = OsStr::from_bytes(b"db_\xfe_out");
    let output = command(Path::new(env!("CARGO_BIN_EXE_losat")), &dir)
        .args([
            OsStr::new("makeprofiledb"),
            OsStr::new("-binary"),
            OsStr::new("-in"),
            OsStr::new("in/list.lst"),
            OsStr::new("-out"),
            out_name,
        ])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    if !names_kept {
        // NCBI's makeprofiledb opens the volume's `.rps` before it reads a profile and stops
        // where `db_\xfe_out.rps` is refused (`x_InitRPSDbInfo`, a `CSeqDBException`: exit
        // status 2).
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:732-735, 1366-1381
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1886-1888
        assert_names_refused(
            &dir,
            &output,
            2,
            b"Error: ERROR: Failed to open output .rps file \n",
        );
        let _ = fs::remove_dir_all(&dir);
        return;
    }
    assert_eq!(
        output.status.code(),
        Some(0),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    assert!(output.stderr.is_empty());
    for ext in [
        b".rps".as_slice(),
        b".loo",
        b".aux",
        b".freq",
        b".pin",
        b".phr",
        b".psq",
    ] {
        let mut file = b"db_\xfe_out".to_vec();
        file.extend_from_slice(ext);
        assert!(
            dir.join(OsStr::from_bytes(&file)).is_file(),
            "missing output file {:?}",
            String::from_utf8_lossy(&file)
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

// `in/l_QR16.lst`-`in/l_QR22.lst` (row PS14): `-dbtype cobalt` and `-dbtype delta` inputs where
// NCBI BLAST+ 2.17.0 has undefined behaviour: `byRow TRUE` (`QR16`) and `numRows < 28` with
// weighted residue frequencies (`QR17`) copy into an empty `std::list::begin()` (overwriting the
// list header node), empty `numIndeptObsr` (`QR18`) dereferences `end()`, a partial trailing
// column (`QR19`, length not a multiple of 28) increments past `freqs.end()`, and out-of-range or
// NaN floats (`QR20`-`QR22`) convert to `Uint4` with undefined behaviour.
#[test]
fn makeprofiledb_refuses_delta_ub_and_cobalt() {
    let cases = [
        (
            "cobalt",
            "-dbtype cobalt -in in/l_D01.lst -out db",
            "Error: -dbtype cobalt (only -dbtype rps and -dbtype delta are built) is not \
             supported by LOSAT's MAKEPROFILEDB\n",
        ),
        (
            "QR16",
            "-dbtype delta -in in/l_QR16.lst -out db",
            "Error: a profile stored by row (byRow TRUE) for -dbtype delta (NCBI's makeprofiledb \
             copies the transposed weighted residue frequencies into an empty list's begin \
             iterator) is not supported by LOSAT's MAKEPROFILEDB\n",
        ),
        (
            "QR17",
            "-dbtype delta -in in/l_QR17.lst -out db",
            "Error: a profile with numRows 26 (fewer than 28) and weighted residue frequencies \
             for -dbtype delta (NCBI's makeprofiledb copies them into an empty list's begin \
             iterator) is not supported by LOSAT's MAKEPROFILEDB\n",
        ),
        (
            "QR18",
            "-dbtype delta -in in/l_QR18.lst -out db",
            "Error: a profile with an empty numIndeptObsr list for -dbtype delta (NCBI's \
             makeprofiledb dereferences the end iterator of the empty list) is not supported by \
             LOSAT's MAKEPROFILEDB\n",
        ),
        (
            "QR19",
            "-dbtype delta -in in/l_QR19.lst -out db",
            "Error: a profile whose weightedResFreqsPerPos has 29 entries (not a multiple of 28) \
             and every full column sums within 0.0001 of 1.0 for -dbtype delta (NCBI's \
             makeprofiledb increments past the end of the list) is not supported by LOSAT's \
             MAKEPROFILEDB\n",
        ),
        (
            "QR20",
            "-dbtype delta -obsr_threshold -10 -exclude_invalid false -in in/l_QR20.lst -out db",
            "Error: a numIndeptObsr value of -2 for -dbtype delta (NCBI's conversion of (-2 + 1) * \
             1000 to a 32-bit unsigned integer has no defined result) is not supported by LOSAT's \
             MAKEPROFILEDB\n",
        ),
        (
            "QR21",
            "-dbtype delta -exclude_invalid false -in in/l_QR21.lst -out db",
            "Error: a weightedResFreqsPerPos value of -0.5 for -dbtype delta (NCBI's conversion of \
             -0.5 * 1000 to a 32-bit unsigned integer has no defined result) is not supported by \
             LOSAT's MAKEPROFILEDB\n",
        ),
        (
            "QR22",
            "-dbtype delta -in in/l_QR22.lst -out db",
            "Error: a numIndeptObsr value of NaN for -dbtype delta (NCBI's conversion of (NaN + 1) \
             * 1000 to a 32-bit unsigned integer has no defined result) is not supported by LOSAT's \
             MAKEPROFILEDB\n",
        ),
    ];
    for (tag, argstr, expected_err) in cases {
        let dir = scratch(tag);
        let words = words(argstr);
        let (out, got, status, _) = run(&dir, &words);
        assert_eq!(
            (
                String::from_utf8_lossy(&out),
                String::from_utf8_lossy(&got),
                status
            ),
            ("".into(), expected_err.into(), 1),
            "{tag}"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

#[cfg(unix)]
#[test]
fn makeprofiledb_delta_handles_non_utf8_paths() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;

    let dir = scratch("delta-nonutf8");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("in")).unwrap();
    let smp_bytes = fs::read(fixtures().join("in/c1.smp")).unwrap();
    let bad_name = OsStr::from_bytes(b"delta_\xff_name.smp");
    let names_kept = write_non_utf8_name(&dir.join("in").join(bad_name), &smp_bytes);
    fs::write(dir.join("in/list.lst"), b"in/delta_\xff_name.smp\n").unwrap();
    let out_name = OsStr::from_bytes(b"db_\xfe_delta");
    let output = command(Path::new(env!("CARGO_BIN_EXE_losat")), &dir)
        .args([
            OsStr::new("makeprofiledb"),
            OsStr::new("-dbtype"),
            OsStr::new("delta"),
            OsStr::new("-in"),
            OsStr::new("in/list.lst"),
            OsStr::new("-out"),
            out_name,
        ])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    if !names_kept {
        // NCBI's makeprofiledb `-dbtype delta` looks for every profile of the list before it
        // opens a file (`x_CreateDeltaList`, a `CInputException`: exit status 1).
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1334, 1511-1524
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1882-1884
        assert_names_refused(
            &dir,
            &output,
            1,
            b"Error: INPUT ERROR: in/delta_\xff_name.smp does not exists\n",
        );
        let _ = fs::remove_dir_all(&dir);
        return;
    }
    assert_eq!(
        output.status.code(),
        Some(0),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    assert!(output.stderr.is_empty());
    for ext in [
        b".wcounts".as_slice(),
        b".obsr",
        b".rps",
        b".loo",
        b".aux",
        b".freq",
        b".pin",
        b".phr",
        b".psq",
    ] {
        let mut file = b"db_\xfe_delta".to_vec();
        file.extend_from_slice(ext);
        assert!(
            dir.join(OsStr::from_bytes(&file)).is_file(),
            "missing output file {:?}",
            String::from_utf8_lossy(&file)
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Copies `fixtures()/in` into a fresh `dir` and runs `losat makeprofiledb` with `args` and
/// optional `TMPDIR` override.
fn run_makeprofiledb_in(dir: &Path, tmpdir: Option<&Path>, args: &[&str]) -> std::process::Output {
    let mut cmd = command(Path::new(env!("CARGO_BIN_EXE_losat")), dir);
    if let Some(tmp) = tmpdir {
        cmd.env("TMPDIR", tmp);
    }
    cmd.arg("makeprofiledb")
        .args(args)
        .stdin(Stdio::null())
        .output()
        .unwrap()
}

fn reset_fixture_dir(tag: &str) -> PathBuf {
    let dir = scratch(tag);
    let _ = fs::remove_dir_all(&dir);
    copy_tree(&fixtures().join("in"), &dir.join("in"));
    dir
}

#[test]
fn makeprofiledb_delta_defers_wcounts_creation_until_wrapup() {
    // Case (a): an input profile named `db.00.wcounts` with `-max_smp_vol 2` and a pre-existing
    // `db.wcounts` (which `s_DeleteMakeprofileDb` removes, skipping numbered `.00.wcounts`).
    // NCBI reads `db.00.wcounts` in passes 2 and 3 and truncates it only in `x_WrapUpDelta`.
    let dir = reset_fixture_dir("delta-wrapup-input-name");
    fs::write(dir.join("db.wcounts"), b"dummy").unwrap();
    fs::copy(dir.join("in/c1.smp"), dir.join("db.00.wcounts")).unwrap();
    fs::write(
        dir.join("in/l_wrapup.lst"),
        b"db.00.wcounts\nin/c2.smp\nin/c3.smp\n",
    )
    .unwrap();
    let wrapup_out = run_makeprofiledb_in(
        &dir,
        None,
        &[
            "-dbtype",
            "delta",
            "-max_smp_vol",
            "2",
            "-title",
            "in/l_D01.lst",
            "-in",
            "in/l_wrapup.lst",
            "-out",
            "db",
        ],
    );
    assert_eq!(
        wrapup_out.status.code(),
        Some(0),
        "stderr: {}",
        String::from_utf8_lossy(&wrapup_out.stderr)
    );
    let want_d05 = expected("D05");
    assert_eq!(wrapup_out.stdout, want_d05.0);
    assert_eq!(wrapup_out.stderr, want_d05.1);
    let mut got_files = String::new();
    for path in files_below(&dir) {
        let bytes = as_on_linux(&path, fs::read(dir.join(&path)).unwrap());
        if let Some(line) = losat_lmdb_line(&path, &bytes) {
            got_files.push_str(&line);
            continue;
        }
        match masked(&path, &bytes) {
            Some(m) => got_files.push_str(&format!("{path}\t*\t{:016x}\n", fnv1a64(&m))),
            None => got_files.push_str(&format!(
                "{path}\t{}\t{:016x}\n",
                bytes.len(),
                fnv1a64(&bytes)
            )),
        }
    }
    assert_eq!(got_files, want_d05.3);
    let _ = fs::remove_dir_all(&dir);

    // Case (b) cross-platform: pre-create `db.wcounts` (removed by `s_DeleteMakeprofileDb`,
    // which then skips numbered `.00.wcounts`) and a directory at `db.00.wcounts` so
    // `File::create` fails in `x_WrapUpDelta` after Pass 2 finishes, leaving the v4 protein DB on
    // disk with exit 2.
    let dir = reset_fixture_dir("delta-wrapup-open-fail");
    fs::write(dir.join("db.wcounts"), b"dummy").unwrap();
    fs::create_dir_all(dir.join("db.00.wcounts")).unwrap();
    let fail_out = run_makeprofiledb_in(
        &dir,
        None,
        &[
            "-dbtype",
            "delta",
            "-blastdb_version",
            "4",
            "-max_smp_vol",
            "2",
            "-in",
            "in/l_D01.lst",
            "-out",
            "db",
        ],
    );
    assert_eq!(fail_out.status.code(), Some(2));
    assert!(fail_out.stdout.is_empty());
    assert_eq!(
        String::from_utf8_lossy(&fail_out.stderr),
        "Error: ERROR: Failed to open output .wcounts file\n"
    );
    for ext in [".pin", ".phr", ".psq", ".psd", ".psi", ".pog"] {
        assert!(
            dir.join(format!("db.00{ext}")).is_file(),
            "missing db.00{ext}"
        );
    }
    for ext in [".rps", ".loo", ".aux", ".freq", ".obsr"] {
        assert!(
            !dir.join(format!("db.00{ext}")).exists(),
            "unexpected db.00{ext}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn makeprofiledb_delta_refuses_missing_tmpdir_after_pass2() {
    let dir = reset_fixture_dir("delta-missing-tmpdir");
    let missing_tmp = dir.join("no_such_tmpdir");

    // When Pass 2 succeeds, missing TMPDIR is refused (NCBI's mkstemp error contains the PID).
    let refused_out = run_makeprofiledb_in(
        &dir,
        Some(&missing_tmp),
        &["-dbtype", "delta", "-in", "in/l_D36.lst", "-out", "db"],
    );
    assert_eq!(refused_out.status.code(), Some(1));
    assert!(refused_out.stdout.is_empty());
    let stderr = String::from_utf8_lossy(&refused_out.stderr);
    assert!(
        stderr.contains("temporary directory")
            && stderr.contains("not supported by LOSAT's MAKEPROFILEDB"),
        "unexpected stderr: {stderr}"
    );

    // When Pass 2 fails (D26: scaling factors do not match), NCBI never enters x_UpdateDelta, so
    // the Pass-2 error takes precedence over missing TMPDIR.
    let pass2_out = run_makeprofiledb_in(
        &dir,
        Some(&missing_tmp),
        &["-dbtype", "delta", "-in", "in/l_D26.lst", "-out", "db2"],
    );
    assert_eq!(pass2_out.status.code(), Some(1));
    assert!(pass2_out.stdout.is_empty());
    assert_eq!(
        String::from_utf8_lossy(&pass2_out.stderr),
        "Error: ERROR: Scaling factors do not match\n"
    );
    let _ = fs::remove_dir_all(&dir);
}

/// Writes `old` to each file of `names` in `dir`.
fn write_old(dir: &Path, names: &[&str]) {
    for name in names {
        fs::write(dir.join(name), b"old").unwrap();
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:334-375
#[test]
fn makeprofiledb_clean_up_removes_wcounts_and_obsr_only_for_delta() {
    // `db.wcounts` and `db.obsr` exist, so `s_DeleteMakeprofileDb` removes them and skips the
    // numbered ones: `db.00.*` and `db.01.*` reach the clean-up of a build that did not end.
    // NCBI makeprofiledb 2.17.0 (2026-11-29): a `-dbtype rps` build that fails in its second
    // volume (`in/nope.smp` is missing) keeps the four numbered files.
    let numbered = ["db.00.wcounts", "db.00.obsr", "db.01.wcounts", "db.01.obsr"];
    let dir = reset_fixture_dir("rps-clean-up-keeps-delta-files");
    write_old(&dir, &["db.wcounts", "db.obsr"]);
    write_old(&dir, &numbered);
    let rps = run_makeprofiledb_in(
        &dir,
        None,
        &[
            "-dbtype",
            "rps",
            "-max_smp_vol",
            "2",
            "-in",
            "in/l_missing.lst",
            "-out",
            "db",
        ],
    );
    assert_eq!(rps.status.code(), Some(1));
    assert_eq!(
        String::from_utf8_lossy(&rps.stderr),
        "Error: INPUT ERROR: in/nope.smp does not exists\n"
    );
    for name in numbered {
        assert_eq!(fs::read(dir.join(name)).unwrap(), b"old", "{name}");
    }
    for name in [
        "db.wcounts",
        "db.obsr",
        "db.00.rps",
        "db.00.loo",
        "db.00.aux",
        "db.00.freq",
    ] {
        assert!(!dir.join(name).exists(), "unexpected {name}");
    }
    let _ = fs::remove_dir_all(&dir);

    // NCBI makeprofiledb 2.17.0 (2026-11-29): a `-dbtype delta` build whose `.wcounts` file cannot
    // be created (a directory has its name) removes `.wcounts` and `.obsr` of its volume.
    let dir = reset_fixture_dir("delta-clean-up-removes-delta-files");
    write_old(
        &dir,
        &[
            "db.wcounts",
            "db.obsr",
            "db.00.obsr",
            "db.01.wcounts",
            "db.01.obsr",
        ],
    );
    fs::create_dir(dir.join("db.00.wcounts")).unwrap();
    let delta = run_makeprofiledb_in(
        &dir,
        None,
        &[
            "-dbtype",
            "delta",
            "-blastdb_version",
            "4",
            "-max_smp_vol",
            "2",
            "-in",
            "in/l_D01.lst",
            "-out",
            "db",
        ],
    );
    assert_eq!(delta.status.code(), Some(2));
    assert_eq!(
        String::from_utf8_lossy(&delta.stderr),
        "Error: ERROR: Failed to open output .wcounts file\n"
    );
    for name in ["db.00.wcounts", "db.00.obsr"] {
        assert!(!dir.join(name).exists(), "unexpected {name}");
    }
    for name in ["db.01.wcounts", "db.01.obsr"] {
        assert_eq!(fs::read(dir.join(name)).unwrap(), b"old", "{name}");
    }
    let _ = fs::remove_dir_all(&dir);
}

// `rps/<row>.<fmt>`: NCBI rpsblast 2.17.0 `-query <query> -db db/db -outfmt <fmt>` on the database
// NCBI makeprofiledb built for the row (survey rows R01 and R05, 2026-11-21; QC01, a query of
// lower-case IUPACaa letters, 2026-11-23; B01 and B03, ASN.1 binary score and frequency-ratio
// profiles, 2026-11-25; D01 and D04, text and binary `-dbtype delta` profiles, 2026-11-26), its
// output in LOSAT's words; the database's build date (outfmt 0's `Posted date:`) is the day of
// the run.
#[test]
fn rpsblast_on_losat_databases_gives_ncbis_bytes() {
    for (row, case, query) in [
        ("R01", "O00", "q3.faa"),
        ("R05", "S_f2", "q3.faa"),
        ("QC01", "QC01", "q3.faa"),
        ("B01", "B01", "q3.faa"),
        ("B03", "B03", "q3.faa"),
        ("D01", "D01", "qcdd.faa"),
        ("D04", "D04", "qcdd.faa"),
    ] {
        let (_, words) = cases().into_iter().find(|(name, _)| name == case).unwrap();
        let dir = scratch(&format!("rps-{row}"));
        let (_, err, status, _) = run(&dir, &words);
        assert_eq!(status, 0, "{}", String::from_utf8_lossy(&err));
        fs::copy(fixtures().join(format!("rps/{query}")), dir.join(query)).unwrap();
        for fmt in ["6", "0"] {
            let output = command(Path::new(env!("CARGO_BIN_EXE_losat")), &dir)
                .args(["rpsblast", "-query", query, "-db", "db", "-outfmt", fmt])
                .stdin(Stdio::null())
                .output()
                .unwrap();
            assert_eq!(output.status.code(), Some(0), "{row} outfmt {fmt}");
            let ncbi = fs::read(fixtures().join(format!("rps/{row}.{fmt}"))).unwrap();
            assert_eq!(
                posted_date_masked(&String::from_utf8_lossy(&output.stdout)),
                posted_date_masked(&String::from_utf8_lossy(
                    &losat::wording::losat_output_bytes(&ncbi)
                )),
                "{row} outfmt {fmt}"
            );
        }
        let _ = fs::remove_dir_all(&dir);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:184-188
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:207-215
// Probe aux-dir of line RL4 (2026-12-10): NCBI rpsblast 2.17.0 on Linux, `-query q3.faa -db db
// -outfmt 6` on row O00's database whose `db.aux` is a directory, exits 3 with no standard
// output and writes on standard error what it writes for an empty `db.aux`: `BLAST engine
// error: ` and `Error: Unknown error code -1 ` once per query (3), then a newline. Its stream
// opens the directory and its first read fails; on Windows a directory does not open.
/// An `.aux` that is a directory is read as NCBI's stream reads it: off Windows as an empty
/// `.aux` (NCBI's bytes), on Windows as a missing one.
#[test]
fn rpsblast_reads_an_aux_that_is_a_directory_as_ncbis_stream_does() {
    let (_, words) = cases().into_iter().find(|(name, _)| name == "O00").unwrap();
    let dir = scratch("rps-aux-dir");
    let (_, err, status, _) = run(&dir, &words);
    assert_eq!(status, 0, "{}", String::from_utf8_lossy(&err));
    fs::copy(fixtures().join("rps/q3.faa"), dir.join("q3.faa")).unwrap();
    let rpsblast = || {
        let output = command(Path::new(env!("CARGO_BIN_EXE_losat")), &dir)
            .args(["rpsblast", "-query", "q3.faa", "-db", "db", "-outfmt", "6"])
            .stdin(Stdio::null())
            .output()
            .unwrap();
        (output.stdout, output.stderr, output.status.code())
    };
    let aux = dir.join("db.aux");
    fs::remove_file(&aux).unwrap();
    fs::create_dir(&aux).unwrap();
    let directory = rpsblast();
    fs::remove_dir(&aux).unwrap();
    if !cfg!(windows) {
        fs::write(&aux, b"").unwrap();
        let ncbi = format!(
            "BLAST engine error: {}\n",
            "Error: Unknown error code -1 ".repeat(3)
        );
        assert_eq!(
            (directory.0.as_slice(), directory.2),
            (b"".as_slice(), Some(3))
        );
        assert_eq!(
            String::from_utf8_lossy(&directory.1),
            String::from_utf8_lossy(&losat::wording::losat_bytes(ncbi.as_bytes()))
        );
    }
    assert_eq!(directory, rpsblast());
    let _ = fs::remove_dir_all(&dir);
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:101-104
/// makeprofiledb keeps a database of its relative `-out` name that only a folder of `BLASTDB` or
/// of the registry's `[BLAST] BLASTDB` holds (PD-LOSAT-NCBI-DEFECTS exception #2082): no file of
/// it changes and nothing is written about it; the new database is built in the working
/// directory. NCBI's `DeleteBlastDb` finds such a database along its search path (working
/// directory, `BLASTDB`, registry) and removes its volume files: makeprofiledb 2.17.0 (probe of
/// 2026-12-13, line WQA-LOG item D41-OA, a version 4 protein database and a version 5 profile
/// database in the folder of `BLASTDB`, a version 5 profile database in the registry's) logs
/// "Deleted existing BLAST database with identical name." and ends with exit status 0, and of a
/// profile database it leaves the RPS and LMDB files, which rpsblast then no longer opens (exit
/// status 3). The control names the folder (`-out b/db`): its database is removed and replaced
/// there with that line, as NCBI's is.
#[test]
fn makeprofiledb_keeps_a_database_that_only_blastdb_or_the_registry_finds() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    // The files of `db` in `dir`, with their bytes, in order.
    let db_files = |dir: &Path| -> Vec<(String, Vec<u8>)> {
        let mut files: Vec<(String, Vec<u8>)> = fs::read_dir(dir)
            .unwrap()
            .map(|entry| entry.unwrap())
            .filter(|entry| entry.file_name().to_string_lossy().starts_with("db."))
            .map(|entry| {
                let name = entry.file_name().to_string_lossy().into_owned();
                (name, fs::read(entry.path()).unwrap())
            })
            .collect();
        files.sort();
        files
    };
    let names = |files: &[(String, Vec<u8>)]| -> Vec<String> {
        files.iter().map(|(name, _)| name.clone()).collect()
    };
    for (case, road, profile, out) in [
        ("blastdb-protein", "BLASTDB", false, "db"),
        ("blastdb-profile", "BLASTDB", true, "db"),
        ("registry-profile", "registry", true, "db"),
        ("control-named-folder", "BLASTDB", true, "b/db"),
    ] {
        let dir = reset_fixture_dir(&format!("keep-{case}"));
        let blastdb = dir.join("b");
        fs::create_dir(&blastdb).unwrap();
        let old = if profile {
            fs::copy(dir.join("in/pc.smp"), blastdb.join("pc.smp")).unwrap();
            fs::write(blastdb.join("l0.lst"), b"pc.smp\n").unwrap();
            let old = command(losat, &blastdb)
                .args(["makeprofiledb", "-in", "l0.lst", "-out", "db"])
                .stdin(Stdio::null())
                .output()
                .unwrap();
            fs::remove_file(blastdb.join("pc.smp")).unwrap();
            fs::remove_file(blastdb.join("l0.lst")).unwrap();
            old
        } else {
            command(losat, &blastdb)
                .args(["makeblastdb", "-in"])
                .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/prot.faa"))
                .args(["-dbtype", "prot", "-blastdb_version", "4", "-out", "db"])
                .stdin(Stdio::null())
                .output()
                .unwrap()
        };
        assert_eq!(old.status.code(), Some(0), "{case}: {old:?}");
        let before = db_files(&blastdb);
        let profile_files = [
            "db.aux", "db.freq", "db.loo", "db.pdb", "db.phr", "db.pin", "db.pos", "db.pot",
            "db.psq", "db.ptf", "db.pto", "db.rps",
        ];
        if profile {
            assert_eq!(names(&before), profile_files, "{case}");
        } else {
            assert_eq!(
                names(&before),
                ["db.phr", "db.pin", "db.pjs", "db.psq"],
                "{case}"
            );
        }
        fs::write(dir.join("in/l_keep.lst"), b"in/pc.smp\n").unwrap();
        let mut run = command(losat, &dir);
        if road == "registry" {
            // The registry file that `NCBI_CONFIG_PATH` (the run's folder, `command`) names:
            // `.ncbirc`, and `ncbi.ini` on Windows, whose reader takes the escapes of a value.
            let registry = if cfg!(windows) { "ncbi.ini" } else { ".ncbirc" };
            let value = blastdb.to_str().unwrap().replace('\\', "\\\\");
            fs::write(dir.join(registry), format!("[BLAST]\nBLASTDB={value}\n")).unwrap();
        } else {
            run.env("BLASTDB", &blastdb);
        }
        let output = run
            .args(["makeprofiledb", "-in", "in/l_keep.lst", "-out", out])
            .stdin(Stdio::null())
            .output()
            .unwrap();
        let streams = (
            output.status.code(),
            String::from_utf8_lossy(&output.stdout).into_owned(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        );
        if out == "db" {
            assert_eq!(streams, (Some(0), String::new(), String::new()), "{case}");
            assert!(
                db_files(&blastdb) == before,
                "{case}: the folder's database changed"
            );
            assert_eq!(names(&db_files(&dir)), profile_files, "{case}");
        } else {
            assert_eq!(
                streams,
                (
                    Some(0),
                    "Deleted existing BLAST database with identical name.\n".to_string(),
                    String::new()
                ),
                "{case}"
            );
            assert_eq!(names(&db_files(&blastdb)), profile_files, "{case}");
            assert_eq!(names(&db_files(&dir)), Vec::<String>::new(), "{case}");
        }
        let _ = fs::remove_dir_all(&dir);
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1359-1360,1865-1876
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeprofiledb of two volumes (`-max_smp_vol 2` of two profiles, 40 residues) where the working
/// directory holds the volumes `db.00` and `db.01` of an old profile database `db` (version 4 or
/// 5) and the folder of `BLASTDB` holds its alias file, whose `DBLIST` names those volumes from
/// the root (makeprofiledb 2.17.0, probe of 2026-12-14, line WQA-LOG item D41-OA, cases A4-f4 and
/// A5-f4). NCBI finds `db` in the folder of `BLASTDB`, removes the alias file there and the volume
/// files in the working directory, writes "Deleted existing BLAST database with identical name.",
/// builds the new volumes and their alias file in the working directory and ends with exit status
/// 0. LOSAT removes the files in the output's folder, as NCBI does, and gives NCBI's bytes and
/// files there; it keeps the alias file in the folder of `BLASTDB` (PD-LOSAT-NCBI-DEFECTS
/// exception #2082), which its open of the new alias file does not read. The case with a `link`
/// names the volumes through a symbolic link to the working directory: NCBI takes the working
/// directory's volume of the name, that very file, and removes it too (probe of 2026-12-27, line
/// WQA-LOG, case own-link).
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_removes_the_volumes_in_its_folder_of_a_database_blastdb_finds() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let db_files = |dir: &Path| -> Vec<String> {
        let mut files: Vec<String> = fs::read_dir(dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|name| name.starts_with("db."))
            .collect();
        files.sort();
        files
    };
    let volumes = |extensions: &[&str]| -> Vec<String> {
        ["00", "01"]
            .into_iter()
            .flat_map(|vol| extensions.iter().map(move |ext| format!("db.{vol}.{ext}")))
            .collect()
    };
    let v5 = [
        "aux", "freq", "loo", "pdb", "phr", "pin", "pos", "pot", "psq", "ptf", "pto", "rps",
    ];
    let v4 = [
        "aux", "freq", "loo", "phr", "pin", "psd", "psi", "psq", "rps",
    ];
    let args = ["-in", "l.lst", "-out", "db", "-max_smp_vol", "2"];
    for (version, old_files, link) in [
        ("4", &v4[..], ""),
        ("5", &v5[..], ""),
        ("4", &v4[..], "/link"),
    ] {
        let case = format!("A{version}-f4{link}");
        let dir = reset_fixture_dir(&format!("split-a{version}{}", link.replace('/', "-")));
        std::os::unix::fs::symlink(&dir, dir.join("link")).unwrap();
        let blastdb = dir.join("b");
        fs::create_dir(&blastdb).unwrap();
        fs::write(dir.join("l.lst"), b"in/c1.smp\nin/c2.smp\n").unwrap();
        // The old database, built in the working directory; its alias file moved to `b`, its
        // `DBLIST` naming the volumes in the working directory from the root.
        let old = command(losat, &dir)
            .arg("makeprofiledb")
            .args(args)
            .args(["-blastdb_version", version, "-title", "old"])
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(old.status.code(), Some(0), "{case}: {old:?}");
        let mut made = volumes(old_files);
        made.push("db.pal".to_string());
        assert_eq!(db_files(&dir), made, "{case}");
        let text = fs::read_to_string(dir.join("db.pal")).unwrap();
        let folder = format!("{}{link}", dir.to_str().unwrap());
        let rooted = format!("DBLIST \"{folder}/db.00\" \"{folder}/db.01\" ");
        let alias: String = text
            .split_inclusive('\n')
            .map(|line| {
                if line.starts_with("DBLIST") {
                    format!("{rooted}\n")
                } else {
                    line.to_string()
                }
            })
            .collect();
        assert!(alias.contains(&rooted), "{case}: {text}");
        fs::write(blastdb.join("db.pal"), &alias).unwrap();
        fs::remove_file(dir.join("db.pal")).unwrap();

        let output = command(losat, &dir)
            .env("BLASTDB", &blastdb)
            .arg("makeprofiledb")
            .args(args)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(0),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                "Created protein BLAST (alias) database db with 2 sequences\n".to_string(),
            ),
            "{case}"
        );
        let mut made = volumes(&v5);
        made.push("db.pal".to_string());
        assert_eq!(db_files(&dir), made, "{case}");
        let new = fs::read_to_string(dir.join("db.pal")).unwrap();
        assert_eq!(
            new.find("TITLE ").map(|at| &new[at..]),
            Some("TITLE l.lst\nDBLIST \"db.00\" \"db.01\" \nNSEQ 2\nLENGTH 40\n"),
            "{case}"
        );
        // NCBI removes it: PD-LOSAT-NCBI-DEFECTS exception #2082.
        assert_eq!(db_files(&blastdb), ["db.pal"], "{case}");
        assert!(
            fs::read_to_string(blastdb.join("db.pal")).unwrap() == alias,
            "{case}: the alias file in the folder of BLASTDB changed"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-849
/// makeprofiledb with `-out b/db -max_smp_vol 2` over an old profile database `b/db` of two
/// volumes, whose alias file names them by relative names (`DBLIST "db.00" "db.01" `), where the
/// working directory holds the volumes `db.00` and `db.01` of another profile database (its alias
/// file removed) (makeprofiledb 2.17.0, probe P-DELDB of 2026-12-22, line WQA-LOG item D41OA-B4,
/// case D2p). NCBI's removal (`s_DeleteMakeprofileDb` -> `DeleteBlastDb`) looks for each volume in
/// the working directory first and so unlinks the `.pin`, `.phr` and `.psq` files of the other
/// database's `db.00` and `db.01` there; it writes "Deleted existing BLAST database with identical
/// name.", "Created protein BLAST (alias) database b/db with 2 sequences" and ends with exit status
/// 0. LOSAT removes the volumes beside the alias file, those of `b` (PD-LOSAT-NCBI-DEFECTS
/// exception #2199-2), with NCBI's messages and status: every file of the working directory is
/// kept, byte for byte (the assertion that NCBI's result fails), and `b` holds the new volumes and
/// their alias file, which opens in `b` (in the working directory the volumes there would be read
/// first). The other database here holds the same two profiles, so the totals and the count of
/// sequences cannot tell those of `b` from the working directory's; they are told apart by
/// `makeprofiledb_counts_the_new_volumes_not_those_kept_in_the_working_directory`.
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_removes_the_volumes_beside_the_alias_file_of_the_database_it_replaces() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let volumes = named(
        &["db.00", "db.01"],
        "aux freq loo pdb phr pin pos pot psq ptf pto rps",
    );
    let dir = reset_fixture_dir("replaced-local-volumes");
    let b = dir.join("b");
    fs::create_dir(&b).unwrap();
    // The old database in `b` of the profiles c1 and c2; the other database in the working
    // directory of the same profiles in the other order.
    for (folder, first, second, title) in [(&b, "c1", "c2", "old"), (&dir, "c2", "c1", "other")] {
        fs::copy(dir.join(format!("in/{first}.smp")), folder.join("pc.smp")).unwrap();
        fs::copy(dir.join(format!("in/{second}.smp")), folder.join("pc2.smp")).unwrap();
        let list = format!(
            "{}\n{}\n",
            folder.join("pc.smp").display(),
            folder.join("pc2.smp").display()
        );
        fs::write(folder.join("l.lst"), list).unwrap();
        let output = command(losat, folder)
            .arg("makeprofiledb")
            .args([
                "-in",
                "l.lst",
                "-out",
                "db",
                "-max_smp_vol",
                "2",
                "-title",
                title,
            ])
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(0), "{title}: {output:?}");
    }
    let old = fs::read_to_string(b.join("db.pal")).unwrap();
    assert!(
        old.ends_with("\nTITLE old\nDBLIST \"db.00\" \"db.01\" \nNSEQ 2\nLENGTH 40\n"),
        "{old:?}"
    );
    fs::remove_file(dir.join("db.pal")).unwrap();
    let kept = file_bytes(&dir);
    let mut names = volumes.clone();
    names.extend(["l.lst", "pc.smp", "pc2.smp"].map(String::from));
    names.sort();
    assert_eq!(
        kept.iter()
            .map(|(name, _)| name.clone())
            .collect::<Vec<_>>(),
        names
    );

    let output = command(losat, &dir)
        .arg("makeprofiledb")
        .args([
            "-in",
            "l.lst",
            "-out",
            "b/db",
            "-max_smp_vol",
            "2",
            "-title",
            "newC",
        ])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stdout).into_owned(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        ),
        (
            Some(0),
            "Deleted existing BLAST database with identical name.\n".to_string(),
            "Created protein BLAST (alias) database b/db with 2 sequences\n".to_string(),
        )
    );
    // NCBI unlinks the other database's volume files here: PD-LOSAT-NCBI-DEFECTS exception
    // #2199-2.
    assert!(
        file_bytes(&dir) == kept,
        "the files of the working directory changed"
    );
    let mut made = volumes;
    made.extend(["db.pal", "pc.smp", "pc2.smp"].map(String::from));
    made.sort();
    assert_eq!(file_names(&b), made);
    let new = fs::read_to_string(b.join("db.pal")).unwrap();
    assert_eq!(
        new.find("TITLE ").map(|at| &new[at..]),
        Some("TITLE newC\nDBLIST \"db.00\" \"db.01\" \nNSEQ 2\nLENGTH 40\n")
    );
    let info = command(losat, &b)
        .args(["blastdbcmd", "-db", "db", "-dbtype", "prot", "-info"])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    let text = String::from_utf8_lossy(&info.stdout);
    assert_eq!(
        (
            info.status.code(),
            String::from_utf8_lossy(&info.stderr).into_owned()
        ),
        (Some(0), String::new()),
        "{text}"
    );
    assert!(
        text.starts_with("Database: newC\n\t2 sequences; 40 total residues\n"),
        "{text:?}"
    );
    let _ = fs::remove_dir_all(&dir);
}

/// The names of the files (not the folders) of `dir`, sorted, but the list of profiles `l.lst`.
#[cfg(target_os = "linux")]
fn file_names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap())
        .filter(|entry| entry.file_type().unwrap().is_file())
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .filter(|name| name != "l.lst")
        .collect();
    names.sort();
    names
}

/// The files (not the folders) of `dir` with their bytes, by name.
#[cfg(target_os = "linux")]
fn file_bytes(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap())
        .filter(|entry| entry.file_type().unwrap().is_file())
        .map(|entry| {
            let name = entry.file_name().to_string_lossy().into_owned();
            (name, fs::read(entry.path()).unwrap())
        })
        .collect();
    files.sort();
    files
}

/// The names `<base>.<extension>` of each base and each extension of the space-separated list,
/// sorted.
#[cfg(target_os = "linux")]
fn named(bases: &[&str], extensions: &str) -> Vec<String> {
    let mut names: Vec<String> = bases
        .iter()
        .flat_map(|base| {
            extensions
                .split(' ')
                .map(move |extension| format!("{base}.{extension}"))
        })
        .collect();
    names.sort();
    names
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1865-1876
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-848
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// makeprofiledb with `-out b/db -max_smp_vol 2` over an old profile database `b/db` of two
/// volumes (c1, c2), whose alias file names them by relative names, where the working directory
/// holds the volumes `db.00` and `db.01` of another profile database, of three profiles (c1, c2,
/// c3: 3 sequences, 60 residues), its alias file removed (line WQA-LOG item D41OA-B4-TOT; the
/// layout of `fix-d41oa-b4/tot.md`). makeprofiledb 2.17.0's removal takes the working directory's
/// volumes first and unlinks their `.pin`, `.phr` and `.psq` files, so its open of the new alias
/// file (`x_CreateAliasFile`) finds `b`'s new volumes: `NSEQ 2`, `LENGTH 40`, "Created protein
/// BLAST (alias) database b/db with 2 sequences" (probe P-D41OA-TOTr1 case "N-3, TOT",
/// 2026-12-23, line WQA-LOG `fix-d41oa-tot/probe-r1.md`). LOSAT keeps the working directory's
/// volumes (exception #2199-2, every file byte for byte) and its open takes them for absent: the
/// same totals and line, where on dev they counted the kept volumes (3 / 60).
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_counts_the_new_volumes_not_those_kept_in_the_working_directory() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let build = |dir: &Path, list: &str, out: &str, title: &str| {
        command(losat, dir)
            .arg("makeprofiledb")
            .args([
                "-in",
                list,
                "-out",
                out,
                "-max_smp_vol",
                "2",
                "-title",
                title,
            ])
            .stdin(Stdio::null())
            .output()
            .unwrap()
    };
    let alias_tail = |path: &Path| {
        let text = fs::read_to_string(path).unwrap();
        text.find("TITLE ").map(|at| text[at..].to_string())
    };
    let dir = reset_fixture_dir("replaced-kept-volumes-totals");
    let b = dir.join("b");
    fs::create_dir(&b).unwrap();
    // Each list names copies of the profiles in its own folder.
    let list = |folder: &Path, list: &str, profiles: &[(&str, &str)]| {
        let mut text = String::new();
        for (profile, copy) in profiles {
            fs::copy(dir.join(format!("in/{profile}.smp")), folder.join(copy)).unwrap();
            text.push_str(&format!("{}\n", folder.join(copy).display()));
        }
        fs::write(folder.join(list), text).unwrap();
    };
    list(&b, "l.lst", &[("c1", "pc.smp"), ("c2", "pc2.smp")]);
    let output = build(&b, "l.lst", "db", "old");
    assert_eq!(output.status.code(), Some(0), "old: {output:?}");
    list(
        &dir,
        "other.lst",
        &[("c1", "o_c1.smp"), ("c2", "o_c2.smp"), ("c3", "o_c3.smp")],
    );
    let output = build(&dir, "other.lst", "db", "other");
    assert_eq!(output.status.code(), Some(0), "other: {output:?}");
    assert_eq!(
        alias_tail(&dir.join("db.pal")).as_deref(),
        Some("TITLE other\nDBLIST \"db.00\" \"db.01\" \nNSEQ 3\nLENGTH 60\n")
    );
    fs::remove_file(dir.join("db.pal")).unwrap();
    list(&dir, "l.lst", &[("c2", "pc.smp"), ("c1", "pc2.smp")]);
    let kept = file_bytes(&dir);

    let output = build(&dir, "l.lst", "b/db", "newC");
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stdout).into_owned(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        ),
        (
            Some(0),
            "Deleted existing BLAST database with identical name.\n".to_string(),
            "Created protein BLAST (alias) database b/db with 2 sequences\n".to_string(),
        )
    );
    // NCBI unlinks the other database's volume files here: PD-LOSAT-NCBI-DEFECTS exception
    // #2199-2.
    assert!(
        file_bytes(&dir) == kept,
        "the files of the working directory changed"
    );
    assert_eq!(
        alias_tail(&b.join("db.pal")).as_deref(),
        Some("TITLE newC\nDBLIST \"db.00\" \"db.01\" \nNSEQ 2\nLENGTH 40\n")
    );
    let info = command(losat, &b)
        .args(["blastdbcmd", "-db", "db", "-dbtype", "prot", "-info"])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    let text = String::from_utf8_lossy(&info.stdout);
    assert_eq!(
        (
            info.status.code(),
            String::from_utf8_lossy(&info.stderr).into_owned()
        ),
        (Some(0), String::new()),
        "{text}"
    );
    assert!(
        text.starts_with("Database: newC\n\t2 sequences; 40 total residues\n"),
        "{text:?}"
    );
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917
// PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
/// makeprofiledb with `-out b/db` (c1, c2) run in a folder whose `b/db` is an old profile
/// database of three volumes (c1 c2, c3, c1: `-max_smp_vol 2`) whose `db.00` is missing beside its
/// alias file and in the working directory (its `.phr`, `.pin` and `.psq` removed), where the
/// folder `x` holds the volumes `db.00` and `db.01` of another profile database (c2, c1), its
/// alias file removed: the layout of probe P-D41OA-TOTr1 cases P1 and P1ctl (2026-12-23,
/// makeblastdb's) for makeprofiledb (item D41OA-B4-RESTART). With `x` the `BLASTDB`,
/// makeprofiledb 2.17.0's removal (`DeleteBlastDb`, by its code: the look-up restarts the name
/// `db.00` along the search path) unlinks the files of `x/db.00` with `b`'s old alias file and
/// volumes `db.01` and `db.02`, and writes that it deleted the database; the new `b/db` opens, of
/// one volume or of two. LOSAT removes `b`'s old files and keeps `x`'s, byte for byte
/// (PD-LOSAT-NCBI-DEFECTS exception #2342). On dev the listing failed: no line, and the old
/// alias file and the volume files of `db.01` and `db.02` stayed (over a new database of one
/// volume, the old alias file hid it). Without `BLASTDB` (P1ctl) the listing fails, as NCBI's
/// does: the RPS and LMDB files of the old volumes go, no removal is counted (no line), and the
/// old alias file and the `.phr`, `.pin` and `.psq` of `db.01` and `db.02` stay as they were, as
/// on dev.
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_keeps_what_the_restart_of_a_missing_volume_finds_along_blastdb() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let v5 = "aux freq loo pdb phr pin pos pot psq ptf pto rps";
    let deleted = "Deleted existing BLAST database with identical name.\n";
    let mut two = named(&["db.00", "db.01"], v5);
    two.push("db.pal".to_string());
    let old_files = |name: &str| {
        name == "db.pal"
            || ["db.01.", "db.02."].iter().any(|volume| {
                ["phr", "pin", "psq"].contains(&name.strip_prefix(volume).unwrap_or_default())
            })
    };
    // (case, `x` the `BLASTDB`, volumes of the new database, standard output, standard error)
    for (case, on_blastdb, volumes, stdout, stderr) in [
        ("one", true, 1, deleted, ""),
        (
            "two",
            true,
            2,
            deleted,
            "Created protein BLAST (alias) database b/db with 2 sequences\n",
        ),
        ("none", false, 1, "", ""),
    ] {
        let top = reset_fixture_dir(&format!("replaced-restart-{case}"));
        let (b, x) = (top.join("b"), top.join("x"));
        let run = |cwd: &Path, args: &[&str], blastdb: bool| {
            let mut command = command(losat, cwd);
            if blastdb {
                command.env("BLASTDB", &x);
            }
            command
                .arg("makeprofiledb")
                .args(args)
                .stdin(Stdio::null())
                .output()
                .unwrap()
        };
        // Each list names profiles of `in` by their absolute paths.
        let list = |name: &str, profiles: &[&str]| {
            let text: String = profiles
                .iter()
                .map(|profile| format!("{}\n", top.join(format!("in/{profile}.smp")).display()))
                .collect();
            fs::write(top.join(name), text).unwrap();
            top.join(name).to_str().unwrap().to_string()
        };
        for (dir, profiles, title, count) in [
            (&b, &["c1", "c2", "c3", "c1"][..], "old", 3),
            (&x, &["c2", "c1"][..], "other", 2),
        ] {
            fs::create_dir(dir).unwrap();
            let list = list(&format!("{title}.lst"), profiles);
            let args = [
                "-in",
                list.as_str(),
                "-out",
                "db",
                "-max_smp_vol",
                "2",
                "-title",
                title,
            ];
            let output = run(dir, &args, false);
            assert_eq!(output.status.code(), Some(0), "{case} {title}: {output:?}");
            let mut made = named(&["db.00", "db.01", "db.02"][..count], v5);
            made.push("db.pal".to_string());
            assert_eq!(file_names(dir), made, "{case} {title}");
        }
        fs::remove_file(x.join("db.pal")).unwrap();
        for extension in ["phr", "pin", "psq"] {
            fs::remove_file(b.join(format!("db.00.{extension}"))).unwrap();
        }
        let other = file_bytes(&x);
        let old: Vec<(String, Vec<u8>)> = file_bytes(&b)
            .into_iter()
            .filter(|(name, _)| old_files(name))
            .collect();
        assert_eq!(old.len(), 7, "{case}");
        let list = list("new.lst", &["c1", "c2"]);
        let mut args = vec!["-in", list.as_str(), "-out", "b/db", "-title", "newC"];
        if volumes == 2 {
            args.extend(["-max_smp_vol", "2"]);
        }
        let output = run(&top, &args, on_blastdb);
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (Some(0), stdout.to_string(), stderr.to_string()),
            "{case}"
        );
        // NCBI unlinks the files of `x/db.00`: PD-LOSAT-NCBI-DEFECTS exception #2342.
        assert!(file_bytes(&x) == other, "{case}: the files of x changed");
        if on_blastdb {
            let new = if volumes == 2 {
                two.clone()
            } else {
                named(&["db"], v5)
            };
            assert_eq!(file_names(&b), new, "{case}");
            let info = command(losat, &b)
                .args(["blastdbcmd", "-db", "db", "-dbtype", "prot", "-info"])
                .stdin(Stdio::null())
                .output()
                .unwrap();
            let text = String::from_utf8_lossy(&info.stdout);
            assert_eq!(
                (
                    info.status.code(),
                    String::from_utf8_lossy(&info.stderr).into_owned()
                ),
                (Some(0), String::new()),
                "{case}: {text}"
            );
            assert!(
                text.starts_with("Database: newC\n\t2 sequences; 40 total residues\n"),
                "{case}: {text:?}"
            );
        } else {
            let mut new = named(&["db"], v5);
            new.extend(old.iter().map(|(name, _)| name.clone()));
            new.sort();
            assert_eq!(file_names(&b), new, "{case}");
            let left: Vec<(String, Vec<u8>)> = file_bytes(&b)
                .into_iter()
                .filter(|(name, _)| old_files(name))
                .collect();
            assert!(left == old, "{case}: the old database's files changed");
        }
        let _ = fs::remove_dir_all(&top);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-24 09:3x JST: Q-DELDB-MKPDB=A)
/// makeprofiledb with `-out 'a"b'` over an old alias file `a"b.pal` that names the profile database
/// `nr`, of another folder `g` or beside the alias file (makeprofiledb 2.17.0, probes of
/// 2026-12-27, line WQA-LOG, cases quote-mp and same-quote-mp). NCBI's removal splits the name,
/// finds nothing and so leaves `nr` and the old alias file, writes no line and ends with exit
/// status 0. LOSAT leaves `nr` as well; it removes the old alias file, the output's own, and writes
/// the line (exception #2199). LOSAT removed the `.phr`, `.pin` and `.psq` files of `nr`.
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_leaves_another_database_where_its_output_name_has_a_double_quote() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let dir = reset_fixture_dir("replaced-split-other");
    let list = dir.join("l.lst");
    fs::write(&list, format!("{}\n", dir.join("in/c1.smp").display())).unwrap();
    let build = |cwd: &Path, out: &str| {
        command(losat, cwd)
            .args(["makeprofiledb", "-in", list.to_str().unwrap(), "-out", out])
            .stdin(Stdio::null())
            .output()
            .unwrap()
    };
    let extensions = "aux freq loo pdb phr pin pos pot psq ptf pto rps";
    for (case, folder) in [("quote-mp", "g"), ("same-quote-mp", "w")] {
        let [g, w] = [folder, "w"].map(|name| dir.join(case).join(name));
        fs::create_dir_all(&g).unwrap();
        fs::create_dir_all(&w).unwrap();
        let old = build(&g, "nr");
        assert_eq!(old.status.code(), Some(0), "{case}: {old:?}");
        let files = named(&["nr"], extensions);
        let bytes = || files.iter().map(|name| fs::read(g.join(name)).ok());
        let before: Vec<_> = bytes().collect();
        assert!(before.iter().all(Option::is_some), "{case}");
        let nr = if g == w {
            PathBuf::from("nr")
        } else {
            g.join("nr")
        };
        let alias = format!("TITLE old\nDBLIST \"{}\"\n", nr.display());
        fs::write(w.join("a\"b.pal"), alias).unwrap();

        let output = build(&w, "a\"b");
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(0),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                String::new(),
            ),
            "{case}"
        );
        assert!(
            bytes().collect::<Vec<_>>() == before,
            "{case}: the other database changed"
        );
        let mut names = file_names(&w);
        names.retain(|name| !name.starts_with("nr."));
        assert_eq!(names, named(&["a\"b"], extensions), "{case}");
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1359-1360,1865-1876
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-24 09:3x JST: Q-DELDB-MKPDB=A)
/// makeprofiledb over an old profile database whose `-out`, as typed, has a space or a `"`:
/// `-out 'my data/db'`, `-out 'my"data/db'` and the absolute `-out '<folder>/my data/db'`, each
/// run in the folder above (probe P-D41OA-P1 of 2026-12-22, cases 1, 2 and 4, line WQA-LOG item
/// D41OA-B4-P1; the profiles c1 and c2, 2 sequences of 40 residues in all, as the probe's two).
/// NCBI's removal splits the name at that character (`SeqDB_SplitQuoted`) and finds no volume or
/// alias file of it, so of the old database only the RPS and LMDB files of the name go. An old
/// database of two volumes and a new one of one: NCBI ends with exit status 0 without "Deleted
/// existing BLAST database with identical name.", leaving `db.pal` and `db.01.phr`, `.pin`,
/// `.psq`, so the new database does not open. One old volume and two new: both end with exit
/// status 2 and the alias file's error, NCBI leaving the old `db.phr`, `.pin` and `.psq`. Two and
/// two: the same files, the line from LOSAT alone. LOSAT removes the old database whole and writes
/// the line (PD-LOSAT-NCBI-DEFECTS exception #2199): the folder holds the new files only, and the
/// new database of one volume opens. NCBI's result fails the standard output (old database of two
/// volumes) and the file list (all but two and two).
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_replaces_a_database_whose_typed_output_name_has_a_space_or_a_double_quote() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let dir = reset_fixture_dir("replaced-split-name");
    let list = dir.join("l.lst");
    fs::write(
        &list,
        format!(
            "{}\n{}\n",
            dir.join("in/c1.smp").display(),
            dir.join("in/c2.smp").display()
        ),
    )
    .unwrap();
    let list = list.to_str().unwrap();
    let build = |cwd: &Path, out: &str, title: &str, volumes: usize| {
        let mut command = command(losat, cwd);
        command
            .arg("makeprofiledb")
            .args(["-in", list, "-out", out, "-title", title]);
        if volumes == 2 {
            command.args(["-max_smp_vol", "2"]);
        }
        command.stdin(Stdio::null()).output().unwrap()
    };
    let one = named(&["db"], "aux freq loo pdb phr pin pos pot psq ptf pto rps");
    let mut two = named(
        &["db.00", "db.01"],
        "aux freq loo pdb phr pin pos pot psq ptf pto rps",
    );
    two.push("db.pal".to_string());
    // The files of a build of two volumes that fails at its alias file.
    let failed = named(&["db.00", "db.01"], "pdb phr pin pog pos pot psq ptf pto");
    let deleted = "Deleted existing BLAST database with identical name.\n";
    let alias_error =
        "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n";
    for (name, folder) in [
        ("1space", "my data"),
        ("2quote", "my\"data"),
        ("4abs", "my data"),
    ] {
        for (old, new) in [(2, 1), (1, 2), (2, 2)] {
            let case = format!("{name}, old {old} volume(s), new {new}");
            let top = dir.join(format!("{name}-{old}{new}"));
            fs::create_dir(&top).unwrap();
            // The old database is built in a plain folder and moved into place.
            let plain = top.join("plain");
            fs::create_dir(&plain).unwrap();
            let output = build(&plain, "db", "old", old);
            assert_eq!(output.status.code(), Some(0), "{case}: {output:?}");
            let made = if old == 1 { &one } else { &two };
            assert_eq!(&file_names(&plain), made, "{case}");
            let folder = top.join(folder);
            fs::rename(&plain, &folder).unwrap();
            let out = if name == "4abs" {
                folder.join("db").to_str().unwrap().to_string()
            } else {
                format!("{}/db", folder.file_name().unwrap().to_str().unwrap())
            };

            let output = build(&top, &out, "newC", new);
            let (status, stderr, files) = if new == 1 {
                (0, "", &one)
            } else {
                (2, alias_error, &failed)
            };
            assert_eq!(
                (
                    output.status.code(),
                    String::from_utf8_lossy(&output.stdout).into_owned(),
                    String::from_utf8_lossy(&output.stderr).into_owned(),
                ),
                (Some(status), deleted.to_string(), stderr.to_string()),
                "{case}"
            );
            // NCBI leaves files of the old database here: PD-LOSAT-NCBI-DEFECTS exception #2199.
            assert_eq!(&file_names(&folder), files, "{case}");
            assert_eq!(
                fs::read_dir(&top).unwrap().count(),
                1,
                "{case}: a file beside the folder"
            );
            if new == 1 {
                let info = command(losat, &folder)
                    .args(["blastdbcmd", "-db", "db", "-dbtype", "prot", "-info"])
                    .stdin(Stdio::null())
                    .output()
                    .unwrap();
                let text = String::from_utf8_lossy(&info.stdout);
                assert_eq!(
                    (
                        info.status.code(),
                        String::from_utf8_lossy(&info.stderr).into_owned()
                    ),
                    (Some(0), String::new()),
                    "{case}: {text}"
                );
                assert!(
                    text.starts_with("Database: newC\n\t2 sequences; 40 total residues\n"),
                    "{case}: {text:?}"
                );
            }
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:85-97
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:284-295
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeprofiledb with `-out 'b\db'` on Linux where the working directory holds an old profile
/// database `b/db` of two profiles: version 5 (L5-f7), version 4 (L4-f7), and version 5 of two
/// volumes built and replaced with `-max_smp_vol 2` (L5m-f7) (makeprofiledb 2.17.0, probe of
/// 2026-12-14, line WQA-LOG item D41-OA). NCBI's look-up reads `\` as a folder separator, so it
/// finds `b/db` in the output's folder: its removal takes the volume and alias files of `b/db` and
/// writes "Deleted existing BLAST database with identical name."; it removes the RPS and LMDB files
/// by the name as given, `b\db.*` in the working directory, so those of `b/db` stay. The new
/// database is written as `b\db.*` in the working directory; L5m-f7 makes no alias file of its two
/// volumes ("BLASTDB alias file creation failed", exit status 2). LOSAT gives NCBI's standard
/// output, standard error, exit status and files.
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_removes_the_database_b_db_that_out_b_backslash_db_names() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let v5 = "aux freq loo pdb phr pin pos pot psq ptf pto rps";
    let kept = "aux freq loo pdb pos pot ptf pto rps";
    let two = ["db.00", "db.01"];
    let two_new = ["b\\db.00", "b\\db.01"];
    let alias_failed =
        "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n";
    let mut l5m_before = named(&two, v5);
    l5m_before.push("db.pal".to_string());
    for (case, old_args, new_args, status, stderr, old, new, left) in [
        (
            "L5-f7",
            &[][..],
            &[][..],
            0,
            "",
            named(&["db"], v5),
            named(&["b\\db"], v5),
            named(&["db"], kept),
        ),
        (
            "L4-f7",
            &["-blastdb_version", "4"][..],
            &[][..],
            0,
            "",
            named(&["db"], "aux freq loo phr pin psd psi psq rps"),
            named(&["b\\db"], v5),
            named(&["db"], "aux freq loo rps"),
        ),
        (
            "L5m-f7",
            &["-max_smp_vol", "2"][..],
            &["-max_smp_vol", "2"][..],
            2,
            alias_failed,
            l5m_before,
            named(&two_new, "pdb phr pin pog pos pot psq ptf pto"),
            named(&two, kept),
        ),
    ] {
        let dir = reset_fixture_dir(&format!("backslash-{case}"));
        let folder = dir.join("b");
        fs::create_dir(&folder).unwrap();
        fs::write(dir.join("l.lst"), b"in/c1.smp\nin/c2.smp\n").unwrap();
        let built = command(losat, &dir)
            .args([
                "makeprofiledb",
                "-in",
                "l.lst",
                "-out",
                "b/db",
                "-title",
                "old",
            ])
            .args(old_args)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(built.status.code(), Some(0), "{case}: {built:?}");
        assert_eq!(file_names(&folder), old, "{case}: the old database");
        assert_eq!(file_names(&dir), Vec::<String>::new(), "{case}");

        let output = command(losat, &dir)
            .args(["makeprofiledb", "-in", "l.lst", "-out", "b\\db"])
            .args(new_args)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(status),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                stderr.to_string(),
            ),
            "{case}"
        );
        assert_eq!(file_names(&dir), new, "{case}: the working directory");
        assert_eq!(file_names(&folder), left, "{case}: b");
        let _ = fs::remove_dir_all(&dir);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:332-376
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:284-295
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeprofiledb with `-out db` on Linux in a working directory whose name NCBI's look-up spells
/// otherwise (makeprofiledb 2.17.0, probe of 2026-12-15, line WQA-LOG item D41-OA, F7R-1):
/// `s_SeqDB_TryPaths` splits the search path at `:` and spells each piece with `SeqDB_MakeOSPath`,
/// so a working directory `c\d` is searched as the folder `c/d` (C1-f7f version 5, C1v4-f7f
/// version 4, C1m-f7f two volumes built and replaced with `-max_smp_vol 2`), and one named `a:b`
/// as `a` (C2-f7f) and then as `b` relative to it (C3-f7f). Its removal takes the volume and alias
/// files of the database `db` found there and writes "Deleted existing BLAST database with
/// identical name."; the RPS and LMDB files there stay (removed by the name as given, in the
/// working directory). The Owner's exception #2082 is about a folder of `BLASTDB` or of the
/// registry's entry, so LOSAT removes it too, and gives NCBI's standard output, standard error,
/// exit status and files: the new database in the working directory, and for C1m-f7f no alias
/// file of its two volumes, which the open looks for in `c/d` ("BLASTDB alias file creation
/// failed", exit status 2).
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_removes_the_database_that_its_spelling_of_the_working_directory_finds() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let v5 = "aux freq loo pdb phr pin pos pot psq ptf pto rps";
    let kept = "aux freq loo pdb pos pot ptf pto rps";
    let two = ["db.00", "db.01"];
    let alias_failed =
        "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n";
    let mut c1m_before = named(&two, v5);
    c1m_before.push("db.pal".to_string());
    for (case, cwd, old_folder, args, status, stderr, old, new, left) in [
        (
            "C1-f7f",
            "c\\d",
            "c/d",
            &[][..],
            0,
            "",
            named(&["db"], v5),
            named(&["db"], v5),
            named(&["db"], kept),
        ),
        (
            "C1v4-f7f",
            "c\\d",
            "c/d",
            &["-blastdb_version", "4"][..],
            0,
            "",
            named(&["db"], "aux freq loo phr pin psd psi psq rps"),
            named(&["db"], v5),
            named(&["db"], "aux freq loo rps"),
        ),
        (
            "C1m-f7f",
            "c\\d",
            "c/d",
            &["-max_smp_vol", "2"][..],
            2,
            alias_failed,
            c1m_before,
            named(&two, "pdb phr pin pog pos pot psq ptf pto"),
            named(&two, kept),
        ),
        (
            "C2-f7f",
            "a:b",
            "a",
            &[][..],
            0,
            "",
            named(&["db"], v5),
            named(&["db"], v5),
            named(&["db"], kept),
        ),
        (
            "C3-f7f",
            "a:b",
            "a:b/b",
            &[][..],
            0,
            "",
            named(&["db"], v5),
            named(&["db"], v5),
            named(&["db"], kept),
        ),
    ] {
        let dir = reset_fixture_dir(&format!("cwd-spelling-{case}"));
        let (cwd, old_folder) = (dir.join(cwd), dir.join(old_folder));
        let list = format!(
            "{}\n{}\n",
            dir.join("in/c1.smp").display(),
            dir.join("in/c2.smp").display()
        );
        for folder in [&cwd, &old_folder] {
            fs::create_dir_all(folder).unwrap();
            fs::write(folder.join("l.lst"), &list).unwrap();
        }
        // The old database is built with the options of the case (`-max_smp_vol 2` for C1m-f7f
        // is given again to the new run).
        let built = command(losat, &old_folder)
            .args([
                "makeprofiledb",
                "-in",
                "l.lst",
                "-out",
                "db",
                "-title",
                "old",
            ])
            .args(args)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(built.status.code(), Some(0), "{case}: {built:?}");
        assert_eq!(file_names(&old_folder), old, "{case}: the old database");
        assert_eq!(file_names(&cwd), Vec::<String>::new(), "{case}");

        let new_args: &[&str] = if case == "C1m-f7f" { args } else { &[] };
        let output = command(losat, &cwd)
            .args(["makeprofiledb", "-in", "l.lst", "-out", "db"])
            .args(new_args)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(status),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                stderr.to_string(),
            ),
            "{case}"
        );
        assert_eq!(file_names(&cwd), new, "{case}: the working directory");
        assert_eq!(
            file_names(&old_folder),
            left,
            "{case}: the old database's folder"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:548-650
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// An old database `db` with an empty group alias file `index.alx` beside it (makeprofiledb and
/// makeblastdb 2.17.0, probe of 2026-12-14, line WQA-LOG item D41-OA): in the folder of `BLASTDB`
/// for makeprofiledb (G1-f7), in the working directory for makeprofiledb (G2-f7) and makeblastdb
/// (G4-f7). NCBI's removal reads the file as a group alias file and ends in a segmentation fault
/// (G1-f7 with no file removed; G2-f7 and G4-f7 after the LMDB files of the name, G2-f7 also after
/// its RPS files). LOSAT does not read group alias files (PD-LOSAT-DATABASE-SEARCH) and refuses to
/// replace a database whose files it cannot list, before it removes a volume, LMDB or alias file:
/// makeprofiledb with exit status 1, its text saying, for a database outside the output's folder
/// only (G1-f7), that it is in a folder of `BLASTDB` and that another name leaves it as it is;
/// makeblastdb, after its opening lines, with exit status 255. G2-f7 has removed the RPS files of
/// the name, which makeprofiledb removes before it looks the database up (NCBI's makeprofiledb
/// too).
#[cfg(target_os = "linux")]
#[test]
fn makeprofiledb_and_makeblastdb_refuse_a_database_beside_a_group_alias_file() {
    let losat = Path::new(env!("CARGO_BIN_EXE_losat"));
    let fasta = b">s1\nMKVLAAGIVGLLLAQSTPAAEAKTEEPKQ\n>s2\nMSTNPKPQRKTKRNTNRRPQDVKFPGG\n";
    let refusal = |group: &Path, out: &str| {
        format!(
            "an existing database is in the way and LOSAT cannot list its files ({}: the \
             directory has a group alias file; LOSAT does not read group alias files); remove it \
             before building {out}",
            group.join("index.alx").display()
        )
    };
    let profile = named(&["db"], "aux freq loo pdb phr pin pos pot psq ptf pto rps");
    for case in ["G1-f7", "G2-f7", "G4-f7"] {
        let dir = reset_fixture_dir(&format!("group-{case}"));
        let dir = fs::canonicalize(&dir).unwrap();
        let blastdb = dir.join("b");
        fs::create_dir(&blastdb).unwrap();
        let folder = if case == "G1-f7" { &blastdb } else { &dir };
        let (program, args): (&str, Vec<String>) = if case == "G4-f7" {
            fs::write(dir.join("x.fa"), fasta).unwrap();
            let words = ["-in", "x.fa", "-dbtype", "prot", "-out", "db"];
            (
                "makeblastdb",
                words.iter().map(|word| word.to_string()).collect(),
            )
        } else {
            let list = format!(
                "{}\n{}\n",
                dir.join("in/c1.smp").display(),
                dir.join("in/c2.smp").display()
            );
            fs::write(folder.join("l.lst"), &list).unwrap();
            fs::write(dir.join("l.lst"), &list).unwrap();
            let words = ["-in", "l.lst", "-out", "db"];
            (
                "makeprofiledb",
                words.iter().map(|word| word.to_string()).collect(),
            )
        };
        let built = command(losat, folder)
            .arg(program)
            .args(&args)
            .args(["-title", "old"])
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(built.status.code(), Some(0), "{case}: {built:?}");
        fs::write(folder.join("index.alx"), b"").unwrap();
        let mut before = if case == "G4-f7" {
            named(&["db"], "pdb phr pin pjs pot psq ptf pto")
        } else {
            profile.clone()
        };
        before.push("index.alx".to_string());
        before.sort();
        if case == "G4-f7" {
            before.push("x.fa".to_string());
        }
        assert_eq!(file_names(folder), before, "{case}: the old database");

        let mut run = command(losat, &dir);
        if case == "G1-f7" {
            run.env("BLASTDB", &blastdb);
        }
        let output = run
            .arg(program)
            .args(&args)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        let stdout: String = String::from_utf8_lossy(&output.stdout)
            .split_inclusive('\n')
            .map(|line| {
                if line.starts_with("Building a new DB, current time: ") {
                    "Building a new DB, current time: <DATE>\n"
                } else {
                    line
                }
            })
            .collect();
        let (status, out, err) = match case {
            "G1-f7" => (
                1,
                String::new(),
                format!(
                    "Error: the database error '{} (it is in a folder of BLASTDB or of the \
                     registry's [BLAST] BLASTDB: building under another name leaves it as it \
                     is)' is not supported by LOSAT's MAKEPROFILEDB\n",
                    refusal(&blastdb, "db")
                ),
            ),
            "G2-f7" => (
                1,
                String::new(),
                format!(
                    "Error: the database error '{}' is not supported by LOSAT's MAKEPROFILEDB\n",
                    refusal(&dir, "db")
                ),
            ),
            _ => (
                255,
                format!(
                    "\n\nBuilding a new DB, current time: <DATE>\nNew DB name:   {}\nNew DB \
                     title:  x.fa\nSequence type: Protein\n",
                    dir.join("db").display()
                ),
                format!(
                    "Error: {}\n",
                    refusal(&dir, &dir.join("db").display().to_string())
                ),
            ),
        };
        assert_eq!(
            (
                output.status.code(),
                stdout,
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (Some(status), out, err),
            "{case}"
        );
        if case == "G2-f7" {
            before
                .retain(|name| !["db.aux", "db.freq", "db.loo", "db.rps"].contains(&name.as_str()));
        }
        assert_eq!(file_names(folder), before, "{case}: the old database");
        if case == "G1-f7" {
            assert_eq!(
                file_names(&dir),
                Vec::<String>::new(),
                "{case}: the working directory"
            );
        }
        let _ = fs::remove_dir_all(&dir);
    }
}
