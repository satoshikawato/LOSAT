//! What the tests of the database tools share: the rows of their case tables, the files that a run
//! left, and their texts and digests without the run's date.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::process::Command;

/// The rows of a table of runs: every line of the file `path` that is neither empty nor a comment
/// (`#`).
pub fn table_lines(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {}: {error}", path.display()))
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(str::to_string)
        .collect()
}

/// The rows of a table of `<name>`, a tab, and the arguments as shell words ([`words`]).
pub fn named_runs(path: &Path) -> Vec<(String, Vec<String>)> {
    table_lines(path)
        .iter()
        .map(|line| {
            let (name, arguments) = line.split_once('\t').unwrap_or((line, ""));
            (name.to_string(), words(arguments))
        })
        .collect()
}

/// The words of `text` as bash splits them: spaces separate words, single quotes keep their text
/// (the tables' only quoting).
pub fn words(text: &str) -> Vec<String> {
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
pub fn fnv1a64(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// The files at any depth below `dir`, by their `/`-separated paths relative to it, sorted.
pub fn files_below(dir: &Path) -> Vec<String> {
    let mut found = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(at) = stack.pop() {
        for entry in std::fs::read_dir(&at).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                stack.push(path);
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

/// [`files_below`] with the files' bytes.
pub fn listing(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    files_below(dir)
        .into_iter()
        .map(|name| {
            let bytes = std::fs::read(dir.join(&name)).unwrap();
            (name, bytes)
        })
        .collect()
}

/// The files (not the folders) of `dir` itself with their bytes, in the order of their names.
pub fn file_bytes(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap())
        .filter(|entry| entry.file_type().unwrap().is_file())
        .map(|entry| {
            let name = entry.file_name().to_string_lossy().into_owned();
            (name, std::fs::read(entry.path()).unwrap())
        })
        .collect();
    files.sort();
    files
}

/// The names in `dir` itself (files and folders) that begin with `prefix`, sorted.
pub fn names_with(dir: &Path, prefix: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with(prefix))
        .collect();
    names.sort();
    names
}

/// `text` with `fill` for what stands between each `start` and the next `end` after it.
pub fn filled_between(text: &str, start: &str, end: &str, fill: &str) -> String {
    let mut out = text.to_string();
    let mut at = 0;
    while let Some(found) = out[at..].find(start) {
        let from = at + found + start.len();
        let Some(length) = out[from..].find(end) else {
            break;
        };
        out.replace_range(from..from + length, fill);
        at = from + fill.len();
    }
    out
}

/// The log of a `makeblastdb` run with `<T>` for each time of day and `<S>` for each number of
/// seconds.
pub fn undated_log(text: &str) -> String {
    let text = filled_between(text, "current time: ", "\n", "<T>");
    filled_between(&text, " sequences in ", " seconds.", "<S>")
}

/// An alias file's bytes with `<DATE>` for the `MM/DD/YYYY hh:mm:ss` of its first line; `None`
/// when it has none.
pub fn undated_alias_file(bytes: &[u8]) -> Option<Vec<u8>> {
    let marker = b"# Alias file created ";
    let at = bytes.windows(marker.len()).position(|w| w == marker)? + marker.len();
    let date = "MM/DD/YYYY hh:mm:ss".len();
    Some([&bytes[..at], b"<DATE>", &bytes[at + date..]].concat())
}

/// What stands under a name that a `makeblastdb` run left: a file with its size, a folder or a
/// symbolic link.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Entry {
    File(u64),
    Dir,
    Link,
}

/// Whether the file `name` of a database holds the build's date, whose length varies.
pub fn dated(name: &str) -> bool {
    [".pin", ".nin", ".pjs", ".njs", ".pal", ".nal"]
        .iter()
        .any(|ext| name.ends_with(ext))
}

/// `name/`, `name@`, `name:<size>`, or `name:*` for a [`dated`] file.
pub fn entry_text(name: &str, entry: &Entry) -> String {
    match entry {
        Entry::Dir => format!("{name}/"),
        Entry::Link => format!("{name}@"),
        Entry::File(_) if dated(name) => format!("{name}:*"),
        Entry::File(size) => format!("{name}:{size}"),
    }
}

/// The [`entry_text`] of every entry, in one line.
pub fn entries_text(entries: &BTreeMap<String, Entry>) -> String {
    entries
        .iter()
        .map(|(name, entry)| entry_text(name, entry))
        .collect::<Vec<_>>()
        .join(" ")
}

/// What a run left (`entries`) against what a clean run leaves: `-name`, `+entry`, `~name:<clean
/// size>><size>`; a [`dated`] file of another size is no difference.
pub fn delta(entries: &BTreeMap<String, Entry>, clean: &BTreeMap<String, Entry>) -> String {
    let mut out = Vec::new();
    for name in entries.keys().chain(clean.keys()).collect::<BTreeSet<_>>() {
        match (entries.get(name), clean.get(name)) {
            (None, _) => out.push(format!("-{name}")),
            (Some(entry), None) => out.push(format!("+{}", entry_text(name, entry))),
            (Some(a), Some(b)) if a != b => match (a, b) {
                (Entry::File(_), Entry::File(_)) if dated(name) => {}
                (Entry::File(a), Entry::File(b)) => out.push(format!("~{name}:{b}>{a}")),
                _ => out.push(format!("~{}", entry_text(name, a))),
            },
            _ => {}
        }
    }
    out.join(" ")
}

/// The row of a file of a run in the frozen lists: its path, its size and its digest.
pub fn digest_row(path: &str, bytes: &[u8]) -> String {
    format!("{path}\t{}\t{:016x}\n", bytes.len(), fnv1a64(bytes))
}

/// [`digest_row`] of a file whose date is masked (`undated`): `*` for its size.
pub fn undated_digest_row(path: &str, undated: &[u8]) -> String {
    format!("{path}\t*\t{:016x}\n", fnv1a64(undated))
}

/// `command` run in `dir`, whose registry file is the only one that `NCBI_CONFIG_PATH` names.
pub fn in_dir(mut command: Command, dir: &Path) -> Command {
    command.env("NCBI_CONFIG_PATH", dir).current_dir(dir);
    command
}

/// `bytes` with the run's directory `dir` replaced by `<RUN>`, on Windows also where the message
/// of a mapped file names it with `/` (`mapped_file_paths_on_platform`).
pub fn with_run(bytes: &[u8], dir: &Path) -> Vec<u8> {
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

/// The text of `bytes` for a report, cut to 800 characters.
pub fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).chars().take(800).collect()
}

/// `text` with the line parts that change from run to run replaced: the time of the log head,
/// the directory in "New DB name" and the seconds of "Adding sequences".
pub fn undated_build(text: &str) -> String {
    text.lines()
        .map(|line| {
            if line.starts_with("Building a new DB, current time: ") {
                "Building a new DB, current time: <T>".to_string()
            } else if let (true, Some(name)) = (
                line.starts_with("New DB name:   "),
                line.rsplit_once(['/', '\\']),
            ) {
                format!("New DB name:   <D>/{}", name.1)
            } else if let (true, Some(at), Some(end)) = (
                line.starts_with("Adding sequences from FASTA; added "),
                line.find(" sequences in "),
                line.rfind(" seconds."),
            ) {
                format!("{} sequences in <S>{}", &line[..at], &line[end..])
            } else {
                line.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + if text.ends_with('\n') { "\n" } else { "" }
}

/// Whether this machine has `prlimit`.
pub fn has_prlimit() -> bool {
    Command::new("prlimit")
        .arg("--version")
        .output()
        .is_ok_and(|output| output.status.success())
}

/// 130 proteins of 60 residues.
pub fn many() -> String {
    const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut out = String::new();
    for i in 0..130usize {
        out.push_str(&format!(">sp|P{i:05}|S{i} desc {i}\n"));
        out.extend((0..60usize).map(|j| AA[(i * 7 + j * 3 + j * j % 11) % 20] as char));
        out.push('\n');
    }
    out
}

/// `count` sequences of `length` residues, named `<tag><i>` (the probe's script).
pub fn tagged_proteins(tag: char, count: usize, length: usize) -> String {
    const RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut text = String::new();
    for i in 0..count {
        text.push_str(&format!(">{tag}{i} {tag}\n"));
        text.extend(
            (0..length)
                .map(|j| RESIDUES[(j * (i + 3) + j / 7 + j / 3 + tag as usize) % 20] as char),
        );
        text.push('\n');
    }
    text
}
