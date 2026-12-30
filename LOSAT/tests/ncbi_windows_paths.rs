//! The paths in NCBI's messages as NCBI's code writes them on Windows, for the tests that compare
//! LOSAT with NCBI's bytes frozen on Linux (the `blastdbcmd_*.rs` tests, `masker_fixtures.rs`,
//! the makembindex tests), the line ends of the text files its code writes there
//! (`text_file_as_on_linux`), and the directories those tests run in.

use std::fs;
use std::path::{Path, PathBuf};

/// `fs::canonicalize` without the `\\?\` prefix that Windows puts on its result: a verbatim path
/// takes `/` as a character of a name (`{O}/B23.out` is not a file of the directory `{O}` then),
/// and the product prints the paths it lists without the prefix.
pub(crate) fn canonical(path: &Path) -> PathBuf {
    let path = fs::canonicalize(path).unwrap();
    #[cfg(windows)]
    if let Some(plain) = path.to_str().and_then(|text| text.strip_prefix(r"\\?\")) {
        if plain.as_bytes().get(1) == Some(&b':') {
            return PathBuf::from(plain);
        }
    }
    path
}

/// `text`, NCBI's bytes from Linux with the placeholders `roots` for the directories a test
/// places there, as NCBI's code writes it on Windows, where the paths of its database messages
/// are the ones `SeqDB_ConvertOSPath` makes (the separator of the platform) and the search path
/// is split at `;` (`s_GetPathSplitter`): the rest of each path after a placeholder is written
/// with `\`, so is the name in `database [name]`, and the `:` of a search path `[<root>::]` is
/// `;`.
pub(crate) fn ncbi_paths_on_windows(text: &str, roots: &[&str]) -> String {
    let mut text = text.to_string();
    for root in roots {
        text = text.replace(&format!("{root}::]"), &format!("{root};;]"));
    }
    // The database name of "No alias or index file found for ... database [name]" goes through
    // the same conversion (`SeqDB_ConvertOSPath`).
    let mut converted = String::new();
    let mut rest = text.as_str();
    while let Some(at) = rest.find("database [") {
        let name_at = at + "database [".len();
        converted.push_str(&rest[..name_at]);
        let end = rest[name_at..]
            .find(']')
            .map_or(rest.len(), |n| name_at + n);
        converted.push_str(&rest[name_at..end].replace('/', "\\"));
        rest = &rest[end..];
    }
    converted.push_str(rest);
    let mut out = String::new();
    let mut rest = converted.as_str();
    while let Some((at, root)) = roots
        .iter()
        .filter_map(|root| rest.find(root).map(|at| (at, root)))
        .min()
    {
        let path_at = at + root.len();
        out.push_str(&rest[..path_at]);
        rest = &rest[path_at..];
        let end = rest
            .find(|c: char| !(c.is_ascii_alphanumeric() || "_./-".contains(c)))
            .unwrap_or(rest.len());
        out.push_str(&rest[..end].replace('/', "\\"));
        rest = &rest[end..];
    }
    out.push_str(rest);
    out
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:270-281
/// A search path `value` (`BLASTDB`) of a row probed on Linux, its directories separated by `:`,
/// as it is given to NCBI's code on the platform of the run, which splits the path at `;` on
/// Windows and at `:` elsewhere (`s_GetPathSplitter`). The rows' directories are relative (no
/// drive letter), so each `:` of the value separates two of them.
pub(crate) fn search_path_on_platform(value: &str) -> String {
    if cfg!(windows) {
        value.replace(':', ";")
    } else {
        value.to_string()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:1963-2014
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:2016-2090
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
/// `text`, NCBI's bytes from Linux after `ncbi_paths_on_windows`, with the path of an alias
/// file's list key (`OIDLIST`, `GILIST`, `TILIST`, `SEQIDLIST`) quoted (`'...'`) as NCBI's code
/// writes it on Windows: the alias file's directory `dir` (for an `OIDLIST` NCBI does not find
/// there, its first volume's; written with `/` and the placeholders of the test) joined with `\`
/// to the key's `value` as the alias file has it (`SeqDB_CombinePath` changes no separator, and a
/// value starting with `/` is not absolute on Windows: on Linux the text quotes it alone). The text
/// "To be memory mapped the file must exist" has each `\` of that path as `/`:
/// `mapped_file_paths_on_platform`, once the placeholders are placed.
pub(crate) fn alias_list_path_on_windows(text: &str, dir: &str, value: &str) -> String {
    let dir = dir.replace('/', "\\");
    let linux = if value.starts_with('/') {
        format!("'{value}'")
    } else {
        format!("'{dir}\\{}'", value.replace('/', "\\"))
    };
    assert!(text.contains(&linux), "{linux} in {text}");
    text.replace(&linux, &format!("'{dir}\\{value}'"))
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5735-5756
/// `text` with the path of each "To be memory mapped the file must exist: '<path>'" as NCBI's code
/// writes it on the platform of the run: on Windows `CMemoryFileMap` writes each `\` of the name as
/// `/` before it throws; elsewhere as it is. For a text whose placeholders are placed (the
/// directory of a run has `\` on Windows).
pub(crate) fn mapped_file_paths_on_platform(text: Vec<u8>) -> Vec<u8> {
    if cfg!(windows) {
        mapped_file_paths_on_windows(text)
    } else {
        text
    }
}

/// `mapped_file_paths_on_platform` on Windows.
fn mapped_file_paths_on_windows(mut text: Vec<u8>) -> Vec<u8> {
    let marker = b"must exist: '";
    let mut at = 0;
    while let Some(found) = text[at..].windows(marker.len()).position(|w| w == marker) {
        at += found + marker.len();
        while at < text.len() && text[at] != b'\'' {
            if text[at] == b'\\' {
                text[at] = b'/';
            }
            at += 1;
        }
    }
    text
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1712-1722
/// `text`, NCBI's `-metadata` JSON from Linux for the `-db` value `db`, as NCBI's code writes it
/// on Windows: `"dbname"` holds each name of the list (`db` split at spaces) after its last
/// separator of the platform (`CFile::GetPathSeparator()`, `\` there), so a name given with `/`
/// stays whole; the names of `"files"` are `CFile::GetName()` on both platforms and do not
/// change. The value is a JSON string (a `"` or a `\` of a name is escaped).
pub(crate) fn ncbi_metadata_on_windows(text: &str, db: &str) -> String {
    let names: Vec<&str> = db
        .split(' ')
        .filter(|name| !name.is_empty())
        .map(|name| name.rsplit('\\').next().unwrap_or(name))
        .collect();
    let escaped = names.join(" ").replace('\\', "\\\\").replace('"', "\\\"");
    let mut out = String::with_capacity(text.len());
    for line in text.split_inclusive('\n') {
        if line.starts_with("  \"dbname\": \"") {
            out.push_str(&format!("  \"dbname\": \"{escaped}\",\n"));
        } else {
            out.push_str(line);
        }
    }
    out
}

/// `text`, NCBI's bytes from Linux for the blastdbcmd command line `words` with the placeholders
/// `roots`, as NCBI's code writes them on the platform of the run: as they are off Windows; on
/// Windows with its paths (`ncbi_paths_on_windows`) and, for `-metadata`, its database names
/// (`ncbi_metadata_on_windows`). A text that is not UTF-8 holds neither.
pub(crate) fn blastdbcmd_bytes_on_platform(text: &[u8], roots: &[&str], words: &[&str]) -> Vec<u8> {
    let text = match std::str::from_utf8(text) {
        Ok(text) if cfg!(windows) => text,
        _ => return text.to_vec(),
    };
    let text = ncbi_paths_on_windows(text, roots);
    let db = words
        .iter()
        .position(|word| *word == "-db")
        .and_then(|at| words.get(at + 1));
    match db {
        Some(db) if words.contains(&"-metadata") => ncbi_metadata_on_windows(&text, db),
        _ => text,
    }
    .into_bytes()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:374
/// `bytes`, a text file that NCBI's code writes through a stream in text mode (`std::ofstream`
/// without `ios::binary`: an alias file, makeblastdb's metadata file, makeprofiledb's `.aux`), as
/// NCBI's Linux build writes it: on Windows, whose C runtime writes each `\n` of such a stream as
/// `\r\n`, each `\r\n` as `\n`; none there for a file with a `\n` that no `\r` comes before (not
/// what NCBI's code writes on Windows). Off Windows the bytes as they are.
pub(crate) fn text_file_as_on_linux(bytes: &[u8]) -> Option<Vec<u8>> {
    if cfg!(windows) {
        text_mode_file_as_written(bytes)
    } else {
        Some(bytes.to_vec())
    }
}

/// What a test puts in front of a text file whose lines do not end as NCBI's text mode ends them
/// on Windows (`text_file_as_on_linux` gave none), so that its digest is none of NCBI's.
pub(crate) const NOT_NCBIS_WINDOWS_LINE_ENDS: &[u8] =
    b"(no line ends as NCBI writes them on Windows)\n";

/// `bytes`, a text file that NCBI's code writes through a stream in text mode, as NCBI's Linux
/// build writes it (`text_file_as_on_linux`), or, where its lines do not end as NCBI's text mode
/// ends them on Windows, `bytes` with `NOT_NCBIS_WINDOWS_LINE_ENDS` in front.
pub(crate) fn text_file_as_on_linux_or_marked(bytes: &[u8]) -> Vec<u8> {
    text_file_as_on_linux(bytes).unwrap_or_else(|| [NOT_NCBIS_WINDOWS_LINE_ENDS, bytes].concat())
}

/// The bytes written to a stream in Windows text mode that made the file `bytes`: each `\r\n`
/// as `\n`; none when a `\n` of the file has no `\r` before it.
fn text_mode_file_as_written(bytes: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(bytes.len());
    for (at, &byte) in bytes.iter().enumerate() {
        match byte {
            b'\n' if at == 0 || bytes[at - 1] != b'\r' => return None,
            b'\r' if bytes.get(at + 1) == Some(&b'\n') => {}
            _ => out.push(byte),
        }
    }
    Some(out)
}

#[test]
fn a_text_file_of_windows_text_mode_is_given_back_as_written() {
    assert_eq!(
        text_mode_file_as_written(b"#\r\nTITLE a\rb\r\r\nDBLIST \"x\" \r\n"),
        Some(b"#\nTITLE a\rb\r\nDBLIST \"x\" \n".to_vec())
    );
    assert_eq!(text_mode_file_as_written(b"DBLIST x\n"), None);
    assert_eq!(text_mode_file_as_written(b"#\r\nDBLIST x\n"), None);
    assert_eq!(text_mode_file_as_written(b""), Some(Vec::new()));
    let lf = b"#\nDBLIST x\n";
    let expected = if cfg!(windows) {
        None
    } else {
        Some(lf.to_vec())
    };
    assert_eq!(text_file_as_on_linux(lf), expected);
}

#[test]
fn ncbi_s_paths_are_written_as_on_windows() {
    let linux = "Error: (CSeqDBException::eInvalid) No alias or index file found for protein \
                 database [db/p 5] in search path [{R}::]. Please verify\n\
                 {R}/db/n5\t{T}/seq/a.fa {R}";
    assert_eq!(
        ncbi_paths_on_windows(linux, &["{R}", "{T}"]),
        "Error: (CSeqDBException::eInvalid) No alias or index file found for protein \
         database [db\\p 5] in search path [{R};;]. Please verify\n\
         {R}\\db\\n5\t{T}\\seq\\a.fa {R}"
    );
}

#[test]
fn a_mapped_file_is_named_with_slashes_on_windows() {
    let text = br"a\b must exist: 'C:\r\db\/none/none.msk' c\d must exist: '' e\f must exist: 'g\h";
    assert_eq!(
        String::from_utf8(mapped_file_paths_on_windows(text.to_vec())).unwrap(),
        r"a\b must exist: 'C:/r/db//none/none.msk' c\d must exist: '' e\f must exist: 'g/h"
    );
    let on_platform = mapped_file_paths_on_platform(text.to_vec());
    assert_eq!(on_platform != text, cfg!(windows));
}

#[test]
fn a_metadata_dbname_keeps_a_name_given_with_slashes_on_windows() {
    let linux = "{\n  \"version\": \"1.2\",\n  \"dbname\": \"p5\\\" p5n\\\"\",\n  \"files\": [\n    \"p5.pdb\"\n";
    assert_eq!(
        ncbi_metadata_on_windows(linux, "\"j/lst/p5\" \"j/lst/p5n\""),
        "{\n  \"version\": \"1.2\",\n  \"dbname\": \"\\\"j/lst/p5\\\" \\\"j/lst/p5n\\\"\",\n  \"files\": [\n    \"p5.pdb\"\n"
    );
    assert_eq!(
        ncbi_metadata_on_windows("  \"dbname\": \"p5\",\n", r"a\b\p5  db/p5n"),
        "  \"dbname\": \"p5 db/p5n\",\n"
    );
}
