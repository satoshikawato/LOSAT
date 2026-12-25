//! The unit tests that read the crate's source tree (`SOURCE_ROOTS`) and check what its code may
//! say or do: LOSAT's words (`wording`), the one owner of NCBI's exception report
//! (`ncbi_exception`), the programs that run their batches through the batch loop
//! (`blastinput::batch_run`) and the readers of the diagnostic variables (`utils::xdiag`). They
//! live in the crate of the programs, whose directory holds every source directory of the engine,
//! so that none reads only part of the tree once the shared layer is a crate of its own; each
//! group below names the module whose rule it checks.
//!
//! No NCBI counterpart: test plumbing.

use std::path::{Path, PathBuf};

use crate::utils::xdiag::NAMES;
use crate::wording::{
    ERROR_PREFIXES, NCBI_USER_MANUAL_FOOTER, NCBI_VERSION, SERIAL_EXCEPTION_CLASSES,
};

// The lister of a tree's files (`files`), which `wording`'s tests use too.
#[path = "../tests/tree_files_support/mod.rs"]
mod tree_files_support;
use tree_files_support::files;

// The table of the batch loop's refusal classes (`rows`), which `blastinput::batch_run`'s tests use
// too.
#[path = "../tests/batch_run_support/mod.rs"]
mod batch_run_support;
use batch_run_support::rows;

/// The source directories of the crate, below `CARGO_MANIFEST_DIR`, that the scans read: every Rust
/// file of the engine. The split of the crate into `losat-core` and `losat`
/// (`tests/crate_layers.tsv`) adds the shared layer's `core/src`. The files that a scan names by
/// path (`LOSAT/src/wording.rs`, `RAW_NCBI_MESSAGE_QUOTES`) follow their files: a path that names
/// none fails its scan.
const SOURCE_ROOTS: &[&str] = &["src"];

// `wording`: NCBI's words and the quotes of NCBI's messages.

/// The `.rs` files below `dir`.
fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            rust_files(&path, out);
        } else if path.extension().is_some_and(|ext| ext == "rs") {
            out.push(path);
        }
    }
}

/// The lines of `text` that are code outside the tests: comment lines and the top-level
/// `#[cfg(test)] mod name { ... }` blocks, of any visibility (`pub(crate) mod tests {`), are left
/// out (rustfmt puts the closing brace of a top-level module at the start of a line).
fn code_lines(text: &str) -> Vec<(usize, &str)> {
    let mut lines = Vec::new();
    let mut in_tests = false;
    let mut after_cfg_test = false;
    for (number, line) in text.lines().enumerate() {
        if in_tests {
            in_tests = line != "}";
            continue;
        }
        if line == "#[cfg(test)]" {
            after_cfg_test = true;
            continue;
        }
        if after_cfg_test {
            if line.starts_with("#[") {
                continue;
            }
            after_cfg_test = false;
            let item = without_visibility(line);
            if item.starts_with("mod ") && item.ends_with('{') {
                in_tests = true;
                continue;
            }
        }
        // A top-level test module under another attribute (`#[cfg(all(test, ...))]`).
        if without_visibility(line) == "mod tests {" {
            in_tests = true;
            continue;
        }
        if !line.trim_start().starts_with("//") {
            lines.push((number + 1, line));
        }
    }
    lines
}

/// `line` without a leading visibility (`pub`, `pub(crate)`, `pub(super)`, `pub(in path)`).
fn without_visibility(line: &str) -> &str {
    match line.strip_prefix("pub") {
        Some(rest) if rest.starts_with(' ') => rest.trim_start(),
        Some(rest) if rest.starts_with('(') => rest.find(") ").map_or(line, |end| &rest[end + 2..]),
        _ => line,
    }
}

#[test]
fn code_lines_leave_out_comments_and_test_modules() {
    let text =
        "fn a() {}\n// \"NCBI C++ Exception:\\n\"\n#[cfg(test)]\n#[path = \"x.rs\"]\nmod x;\n\
                    fn b() {}\n#[cfg(test)]\nmod tests {\n    fn c() {}\n}\nfn d() {}\n\
                    #[cfg(test)]\npub(crate) mod more_tests {\n    fn e() {}\n}\n\
                    pub(crate) mod used_by_tests;\n";
    assert_eq!(
        code_lines(text),
        [
            (1, "fn a() {}"),
            (5, "mod x;"),
            (6, "fn b() {}"),
            (11, "fn d() {}"),
            (16, "pub(crate) mod used_by_tests;")
        ]
    );
}

/// Whether `path` (relative to the repository) is a test file, which may hold NCBI's words as
/// the expected values of NCBI's side.
fn test_file(path: &Path) -> bool {
    let name = path.file_name().unwrap().to_string_lossy();
    let stem = path.file_stem().unwrap().to_string_lossy();
    stem == "tests"
        || stem.ends_with("_tests")
        || stem.starts_with("test_")
        || stem.starts_with("tests_")
        || name.contains(".test.")
        || name.contains(".spec.")
        || path.components().any(|part| {
            let part = part.as_os_str().to_string_lossy();
            part == "tests" || part.ends_with("_tests")
        })
}

/// Whether `line` names NCBI's exception classes in a tag, `(<class>::<code>)`, as NCBI's
/// reports do: a tag written by hand outside `wording` (the reports of
/// `ncbi_exception::NcbiException` and its posts pass through `wording::losat_bytes`).
fn has_tag(line: &str) -> bool {
    line.match_indices('(').any(|(at, _)| {
        let rest = &line[at + 1..];
        let class: String = rest
            .chars()
            .take_while(|c| c.is_ascii_alphanumeric() || *c == '_')
            .collect();
        let code = rest[class.len()..].strip_prefix("::").unwrap_or("(");
        (class.ends_with("Exception") || SERIAL_EXCEPTION_CLASSES.contains(&class.as_str()))
            && code
                .find(')')
                .is_some_and(|close| !code[..close].contains('('))
    })
}

// NCBI's words in a user-facing string outside `wording` fail here (lines NW and NW2, the
// Owner's 2026-11-20 and 2026-11-21 instructions): NCBI's user-manual footer, NCBI's
// exception header, the name of NCBI's C++ Toolkit, a hand-written exception tag in the
// engine's Rust code, BLAST+ named as the program that runs (in LOSAT Web's texts, where
// `NCBI BLAST+` names NCBI's), NCBI's version `2.17.0+` stated as the program's (outside
// NCBI's package names `ncbi-blast-2.17.0+-...`) and NCBI's `BLAST ... error:` prefixes.
// Comment lines, test files and test modules are not read; `ncbi_exception.rs` builds NCBI's
// report and maps it (its own test, `exception_reports_are_formatted_only_here`, keeps it the
// one owner of that text).
#[test]
fn ncbi_words_are_written_only_here() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let repo = manifest.parent().unwrap();
    let mut paths = Vec::new();
    for root in SOURCE_ROOTS {
        rust_files(&manifest.join(root), &mut paths);
    }
    for dir in ["web/adapter/src", "python/src"] {
        rust_files(&repo.join(dir), &mut paths);
    }
    let rust = paths.len();
    assert!(rust > 100, "{rust} Rust files");
    for dir in ["web/app/src", "web/packages"] {
        files(&repo.join(dir), &["ts", "vue", "js"], &mut paths);
    }
    files(&repo.join("python/pylosat"), &["py"], &mut paths);
    assert!(paths.len() > rust + 20, "{} files", paths.len());
    // NCBI's package names (`ncbi-blast-2.17.0+-x64-linux.tar.gz`) are not version statements.
    let package = format!("ncbi-blast-{NCBI_VERSION}");
    let mut offenders = Vec::new();
    for path in paths {
        let relative = path.strip_prefix(repo).unwrap();
        if test_file(relative)
            || relative == Path::new("LOSAT/src/wording.rs")
            || relative == Path::new("LOSAT/src/ncbi_exception.rs")
        {
            continue;
        }
        let text = std::fs::read_to_string(&path).unwrap();
        let is_rust = relative.extension().is_some_and(|ext| ext == "rs");
        let lines: Vec<(usize, &str)> = if is_rust {
            code_lines(&text)
        } else {
            text.lines()
                .enumerate()
                .map(|(number, line)| (number + 1, line))
                .filter(|(_, line)| {
                    let line = line.trim_start();
                    !["//", "/*", "*", "#", "<!--"]
                        .iter()
                        .any(|comment| line.starts_with(comment))
                })
                .collect()
        };
        for (number, line) in lines {
            let bare_blast_plus =
                !is_rust && line.matches("BLAST+").count() > line.matches("NCBI BLAST+").count();
            if [
                NCBI_USER_MANUAL_FOOTER,
                "NCBI C++ Exception",
                "NCBI C++ Toolkit",
            ]
            .iter()
            .any(|needle| line.contains(needle))
                || (is_rust && has_tag(line))
                || bare_blast_plus
                || line.matches(NCBI_VERSION).count() > line.matches(&package).count()
                || ERROR_PREFIXES.iter().any(|(ncbi, _)| line.contains(ncbi))
            {
                offenders.push(format!("{}:{number}: {}", relative.display(), line.trim()));
            }
        }
    }
    assert!(
        offenders.is_empty(),
        "write LOSAT's words with crate::wording (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES \
             exceptions 12 and 14):\n{}",
        offenders.join("\n")
    );
}

/// The calls that give NCBI's message as NCBI has it: an exception's `GetMsg()`, the text of a
/// database error of NCBI's.
const NCBI_MESSAGE_CALLS: [&str; 3] = [".get_msg()", ".ncbi_message()", ".ncbi_request_message()"];

/// The files whose code takes NCBI's message as text without LOSAT's words
/// (`from_utf8_lossy` of a call of [`NCBI_MESSAGE_CALLS`]), with the number of such calls: the
/// messages that LOSAT drops or writes where NCBI's program writes them (blastdbcmd's number
/// texts) and the `Display` texts of errors, which a refusal that formats one maps where it
/// takes it (`seqdb::date::DateError` in the refusal of volumes of different dates); none holds
/// a text of the table (review R-TAGD-2 L1, 2026-12-05).
const RAW_NCBI_MESSAGE_QUOTES: &[(&str, usize)] = &[
    ("LOSAT/src/blastdbcmd/args.rs", 1),
    ("LOSAT/src/blastdbcmd/range.rs", 1),
    ("LOSAT/src/report/blast_xml/mod.rs", 1),
    ("LOSAT/src/report/serial/encoder.rs", 1),
    ("LOSAT/src/seqdb/date.rs", 2),
    ("LOSAT/src/seqdb/isam.rs", 1),
    ("LOSAT/src/utils/winmask/mod.rs", 1),
];

/// The byte offset and the argument of each `from_utf8_lossy(` call in `code` (the parentheses
/// of string literals are not counted).
fn lossy_arguments(code: &str) -> Vec<(usize, &str)> {
    let mut out = Vec::new();
    for (at, call) in code.match_indices("from_utf8_lossy(") {
        let start = at + call.len();
        let (mut depth, mut in_string, mut escaped) = (1usize, false, false);
        for (i, c) in code[start..].char_indices() {
            if in_string {
                match c {
                    _ if escaped => escaped = false,
                    '\\' => escaped = true,
                    '"' => in_string = false,
                    _ => {}
                }
                continue;
            }
            match c {
                '"' => in_string = true,
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        out.push((at, &code[start..start + i]));
                        break;
                    }
                }
                _ => {}
            }
        }
    }
    out
}

#[test]
fn lossy_arguments_are_the_balanced_call_arguments() {
    let code =
        "f(String::from_utf8_lossy(\n    e.get_msg(),\n));\nString::from_utf8_lossy(&g(\")\", x))";
    assert_eq!(
        lossy_arguments(code),
        [(10, "\n    e.get_msg(),\n"), (56, "&g(\")\", x)")]
    );
}

// A refusal of LOSAT's that quotes NCBI's message takes it through `quoted_ncbi_message`
// (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12; review R-TAGD-2 L1, 2026-12-05): a new
// `from_utf8_lossy` of an exception's `get_msg()` or of a database error's `ncbi_message()` /
// `ncbi_request_message()` outside [`RAW_NCBI_MESSAGE_QUOTES`] fails here, and so does a listed
// file whose count falls. The guard sees the call that takes the message; a message that is
// first held in a variable is not seen. Comment lines, test files and test modules are not read.
#[test]
fn ncbi_messages_are_quoted_in_losats_words() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let repo = manifest.parent().unwrap();
    let mut paths = Vec::new();
    for root in SOURCE_ROOTS {
        rust_files(&manifest.join(root), &mut paths);
    }
    for dir in ["web/adapter/src", "python/src"] {
        rust_files(&repo.join(dir), &mut paths);
    }
    assert!(paths.len() > 100, "{} Rust files", paths.len());
    let mut found = std::collections::BTreeMap::<String, Vec<usize>>::new();
    for path in paths {
        let relative = path.strip_prefix(repo).unwrap();
        if test_file(relative) {
            continue;
        }
        let text = std::fs::read_to_string(&path).unwrap();
        let mut code = String::new();
        let mut starts = Vec::new();
        for (number, line) in code_lines(&text) {
            starts.push((code.len(), number));
            code.push_str(line);
            code.push('\n');
        }
        for (at, argument) in lossy_arguments(&code) {
            if NCBI_MESSAGE_CALLS
                .iter()
                .any(|call| argument.contains(call))
                && !argument.contains("wording::")
            {
                let line = starts[starts.partition_point(|(start, _)| *start <= at) - 1].1;
                found
                    .entry(relative.to_string_lossy().replace('\\', "/"))
                    .or_default()
                    .push(line);
            }
        }
    }
    let mut offenders: Vec<String> = found
        .iter()
        .filter_map(|(file, lines)| {
            let listed = RAW_NCBI_MESSAGE_QUOTES
                .iter()
                .find(|(listed, _)| listed == file)
                .map_or(0, |(_, count)| *count);
            (lines.len() != listed).then(|| format!("{file}: lines {lines:?}, {listed} listed"))
        })
        .collect();
    offenders.extend(
        RAW_NCBI_MESSAGE_QUOTES
            .iter()
            .filter(|(file, _)| !found.contains_key(*file))
            .map(|(file, count)| format!("{file}: none, {count} listed")),
    );
    assert!(
        offenders.is_empty(),
        "quote NCBI's message in a refusal with crate::wording::quoted_ncbi_message \
         (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12), or list a quote that no refusal \
         takes in RAW_NCBI_MESSAGE_QUOTES:\n{}",
        offenders.join("\n")
    );
}

// `ncbi_exception`: the one owner of NCBI's exception report.

/// The source files of the crate below `dir`, with their paths.
// The text of an exception report has one owner: a second format string for it (as four
// modules had until 2026-11-08: winmask, the Seq-id parser, the taxid map and the seqid list
// filter) fails here. Test files (`tests.rs`, `*_tests.rs`, files under a `tests/` directory)
// and test modules hold NCBI's bytes as expected values and are not read. The needles are
// the escaped forms in ordinary string literals: a raw string (`r#"..."#`) or a text put
// together with `concat!` or from pieces is not caught.
#[test]
fn exception_reports_are_formatted_only_here() {
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    for root in SOURCE_ROOTS {
        let src = manifest.join(root);
        let mut below = Vec::new();
        rust_files(&src, &mut below);
        files.extend(below.into_iter().map(|path| (src.clone(), path)));
    }
    assert!(
        files.len() > 100,
        "{} files below {} ({SOURCE_ROOTS:?})",
        files.len(),
        manifest.display()
    );
    let mut offenders = Vec::new();
    for (src, path) in files {
        let relative = path.strip_prefix(&src).unwrap();
        let stem = path.file_stem().unwrap().to_string_lossy();
        let test_file = stem == "tests"
            || stem.ends_with("_tests")
            || relative
                .components()
                .any(|part| part.as_os_str() == "tests");
        if relative == std::path::Path::new("ncbi_exception.rs") || test_file {
            continue;
        }
        let text = std::fs::read_to_string(&path).unwrap();
        for (number, line) in code_lines(&text) {
            if ["NCBI C++ Exception:\\n", "T0 \\\"", ": Error: ("]
                .iter()
                .any(|needle| line.contains(needle))
            {
                offenders.push(format!("{}:{number}: {}", relative.display(), line.trim()));
            }
        }
    }
    assert!(
        offenders.is_empty(),
        "format an NCBI exception report with ncbi_exception::NcbiException:\n{}",
        offenders.join("\n")
    );
}

// `blastinput::batch_run`: the programs that run their batches through the loop.

/// The types under the crate's sources (`SOURCE_ROOTS`) that run their batches through the loop
/// (`blastinput::batch_run`), by name: every
/// `impl BatchProgram for <type>` (`batch_programs`) of a file's code (`code_of`).
fn programs_on_the_loop() -> Vec<String> {
    let mut programs = Vec::new();
    let mut dirs: Vec<PathBuf> = SOURCE_ROOTS
        .iter()
        .map(|root| Path::new(env!("CARGO_MANIFEST_DIR")).join(root))
        .collect();
    while let Some(dir) = dirs.pop() {
        for entry in std::fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
                continue;
            }
            if path.extension().is_none_or(|extension| extension != "rs") {
                continue;
            }
            let text = std::fs::read_to_string(&path)
                .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
            if text.contains("BatchProgram") {
                programs.extend(batch_programs(&code_of(&text)));
            }
        }
    }
    programs.sort_unstable();
    programs.dedup();
    programs
}

/// `text` with its comments (line and block, nested) and literals (strings, raw strings,
/// characters) blanked, newlines kept.
fn code_of(text: &str) -> String {
    let mut code = text.as_bytes().to_vec();
    let mut i = 0;
    while i < code.len() {
        let end = literal_end(text.as_bytes(), i);
        if end == i {
            i += 1;
            continue;
        }
        for byte in code[i..end].iter_mut().filter(|byte| **byte != b'\n') {
            *byte = b' ';
        }
        i = end;
    }
    String::from_utf8_lossy(&code).into_owned()
}

/// The end of the comment or literal that starts at `i` of `s` (`i` where none starts).
fn literal_end(s: &[u8], i: usize) -> usize {
    let at = |k: usize| s.get(k).copied().unwrap_or(0);
    // The end of the first `pattern` from `from`, or of `s`.
    let past = |from: usize, pattern: &[u8]| {
        s.get(from..)
            .and_then(|rest| rest.windows(pattern.len()).position(|w| w == pattern))
            .map_or(s.len(), |k| from + k + pattern.len())
    };
    let word_before = i > 0 && (s[i - 1].is_ascii_alphanumeric() || s[i - 1] == b'_');
    match (at(i), at(i + 1)) {
        (b'/', b'/') => past(i, b"\n"),
        (b'/', b'*') => {
            let (mut depth, mut k) = (0, i);
            while k < s.len() {
                match (at(k), at(k + 1)) {
                    (b'/', b'*') => (depth, k) = (depth + 1, k + 2),
                    (b'*', b'/') if depth == 1 => return k + 2,
                    (b'*', b'/') => (depth, k) = (depth - 1, k + 2),
                    _ => k += 1,
                }
            }
            s.len()
        }
        (b'"', _) => {
            let mut k = i + 1;
            while k < s.len() && s[k] != b'"' {
                k += if s[k] == b'\\' { 2 } else { 1 };
            }
            (k + 1).min(s.len())
        }
        (b'r', _) | (b'b' | b'c', b'r') if !word_before => {
            let open = i + if at(i) == b'r' { 1 } else { 2 };
            let hashes = s[open..].iter().take_while(|&&b| b == b'#').count();
            if at(open + hashes) != b'"' {
                return i;
            }
            let mut close = vec![b'"'];
            close.resize(hashes + 1, b'#');
            past(open + hashes + 1, &close)
        }
        (b'\'', b'\\') => past(i + 3, b"'"),
        (b'\'', c) if c != b'\'' && c != b'\n' && c != 0 => {
            let end = i + 1 + c.leading_ones().max(1) as usize;
            if at(end) == b'\'' {
                end + 1
            } else {
                // A lifetime or a label.
                i
            }
        }
        _ => i,
    }
}

/// The names of the types that `code` (`code_of`) implements `BatchProgram` for: after `impl`
/// and its generics, the trait by any path (or a name it is imported as here), `for` and the
/// type by any path (its last name), wherever the header breaks its lines; not a program lent
/// as `&` or `&mut` (the loop's own impl).
fn batch_programs(code: &str) -> Vec<String> {
    let bytes = code.as_bytes();
    let word = |b: u8| b.is_ascii_alphanumeric() || b == b'_';
    let mut tokens: Vec<&[u8]> = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let end = if word(bytes[i]) {
            i + bytes[i..].iter().take_while(|&&b| word(b)).count()
        } else if bytes[i..].starts_with(b"::") || bytes[i..].starts_with(b"->") {
            i + 2
        } else {
            i + 1
        };
        if !bytes[i].is_ascii_whitespace() {
            tokens.push(&bytes[i..end]);
        }
        i = end;
    }
    let is = |k: usize, token: &[u8]| tokens.get(k).is_some_and(|t| *t == token);
    // The last name of the path from `k`.
    let last_name = |mut k: usize| {
        k += usize::from(is(k, b"::"));
        while is(k + 1, b"::") {
            k += 2;
        }
        k
    };
    let mut traits: Vec<&[u8]> = vec![b"BatchProgram"];
    for k in 0..tokens.len() {
        if is(k, b"BatchProgram") && is(k + 1, b"as") {
            traits.extend(tokens.get(k + 2));
        }
    }
    let mut programs = Vec::new();
    for start in (0..tokens.len()).filter(|&k| is(k, b"impl")) {
        let mut k = start + 1;
        if is(k, b"<") {
            let mut depth = 0;
            while let Some(&token) = tokens.get(k) {
                k += 1;
                depth += i32::from(token == b"<") - i32::from(token == b">");
                if depth == 0 {
                    break;
                }
            }
        }
        k = last_name(k);
        if !traits.iter().any(|name| is(k, name)) || !is(k + 1, b"for") || is(k + 2, b"&") {
            continue;
        }
        let name = tokens.get(last_name(k + 2)).copied().unwrap_or_default();
        if name
            .first()
            .is_some_and(|b| b.is_ascii_alphabetic() || *b == b'_')
        {
            programs.push(String::from_utf8_lossy(name).into_owned());
        }
    }
    programs
}

#[test]
fn the_program_scan_reads_each_form_of_the_impl_header() {
    let headers: &[(&str, &[&str])] = &[
        ("impl BatchProgram for Fake {", &["Fake"]),
        (
            "impl crate::blastinput::batch_run::BatchProgram for Tblastx<'_> {",
            &["Tblastx"],
        ),
        (
            "impl<'a, R: ReportWrite + ?Sized, S: FnMut(u32) -> ReadResult<Batch>> \
             BatchProgram\n    for Tblastx<'a, R, S>\nwhere\n    R: Send,\n{",
            &["Tblastx"],
        ),
        (
            "impl<T> ::losat::BatchProgram\nfor\nsuper::Blastx<T> {}",
            &["Blastx"],
        ),
        (
            "use super::BatchProgram as Program;\nimpl Program for Rpstblastn {}",
            &["Rpstblastn"],
        ),
        // The loop's own impl, for a program lent as `&mut`, and other impls.
        (
            "impl<P: BatchProgram + ?Sized> BatchProgram for &mut P {",
            &[],
        ),
        ("impl<'p, P: BatchProgram> BatchProgram for &'p P {}", &[]),
        (
            "impl Iterator for Batches {}\nfn run() -> impl BatchProgram {}",
            &[],
        ),
        // Comments and literals.
        (
            "// impl BatchProgram for Ghost {}\n/* impl BatchProgram for Ghost {} */",
            &[],
        ),
        ("/*\nimpl BatchProgram for Ghost {}\n*/", &[]),
        ("const A: &str = \"\nimpl BatchProgram for Ghost {}\";", &[]),
        (
            "/* a /* nested */ impl BatchProgram for Ghost {} */\n\
             impl BatchProgram for Real {}",
            &["Real"],
        ),
        (
            "const A: &str = \"impl BatchProgram for Ghost {}\";\nconst B: char = '\"';\n\
             const C: &str = r#\"\" impl BatchProgram for Ghost\"#;\n\
             impl<'a> BatchProgram for Real<'a> {}",
            &["Real"],
        ),
    ];
    for &(header, programs) in headers {
        assert_eq!(batch_programs(&code_of(header)), programs, "{header}");
    }
}

#[test]
fn every_program_on_the_loop_has_every_class() {
    let rows = rows();
    let programs = programs_on_the_loop();
    let classes = |program: &str| {
        let mut classes: Vec<&str> = rows
            .iter()
            .filter(|row| row[0] == program)
            .map(|row| row[1])
            .collect();
        classes.sort_unstable();
        classes
    };
    let fake = classes("Fake");
    assert!(fake.len() >= 16, "{fake:?}");
    assert!(fake.windows(2).all(|pair| pair[0] != pair[1]), "{fake:?}");
    assert!(
        programs.iter().any(|program| program == "Fake"),
        "{programs:?}"
    );
    for program in &programs {
        assert_eq!(
            classes(program),
            fake,
            "the rows of {program} (`impl BatchProgram for {program}`) in \
             tests/fixtures/batch_run/classes.tsv"
        );
    }
    for row in &rows {
        assert!(
            programs.iter().any(|program| program == row[0]),
            "{}: a program of the table that does not run its batches through the loop",
            row[0]
        );
    }
}

// `utils::xdiag`: the readers of the diagnostic variables.

/// Every file under `dir` (recursively) with one of `extensions`, sorted.
fn files_under(dir: &Path, extensions: &[&str]) -> Vec<PathBuf> {
    let mut found = Vec::new();
    let mut pending = vec![dir.to_path_buf()];
    while let Some(current) = pending.pop() {
        let Ok(entries) = std::fs::read_dir(&current) else {
            continue;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if path.is_dir() {
                pending.push(path);
            } else if path
                .extension()
                .and_then(|ext| ext.to_str())
                .is_some_and(|ext| extensions.contains(&ext))
            {
                found.push(path);
            }
        }
    }
    found.sort();
    found
}

/// The text of `path` with all whitespace removed (rustfmt splits long calls over lines), or
/// `None` for a file over 4 MiB (a fixture) or one that is not UTF-8. Reads the file once.
fn squeezed(path: &Path) -> Option<String> {
    if std::fs::metadata(path).ok()?.len() > 4 << 20 {
        return None;
    }
    Some(squeeze(&std::fs::read_to_string(path).ok()?))
}

fn squeeze(text: &str) -> String {
    text.chars().filter(|c| !c.is_whitespace()).collect()
}

/// Whether `path` is xdiag's own source: the module, its tests (`utils/xdiag_tests.rs`) and its
/// scans (this file), which name every variable of `NAMES`.
fn is_xdiag_source(path: &Path) -> bool {
    let path = path.to_string_lossy().replace('\\', "/");
    path.ends_with("utils/xdiag.rs")
        || path.ends_with("utils/xdiag_tests.rs")
        || path.ends_with("/source_scans_tests.rs")
}

/// Whether `squeezed` (whitespace removed) sets or passes the variable `name` to a program:
/// `"NAME"` or `NAME=` is left in it once the `env_remove("NAME")` calls are removed (also
/// with the trailing comma of a call that rustfmt split). The match is of the whole name (the
/// closing quote or `=` follows it), so `LOSAT_TRACE_HSP` is not found inside
/// `LOSAT_TRACE_HSP_MASKS`.
fn sets_name(squeezed: &str, name: &str) -> bool {
    let kept = squeezed
        .replace(&format!("env_remove(\"{name}\")"), "")
        .replace(&format!("env_remove(\"{name}\",)"), "");
    kept.contains(&format!("\"{name}\"")) || kept.contains(&format!("{name}="))
}

/// The calls that may take a listed name as a string literal: xdiag's two readers and
/// the tblastx helper that passes its argument to `var`.
const READERS: [&str; 3] = [
    "xdiag::var(",
    "xdiag::var_os(",
    "parse_trace_hsp_target_env(",
];

/// No file of the crate's sources (`SOURCE_ROOTS`) other than xdiag's own (`is_xdiag_source`)
/// names a listed variable except as the argument of one of `READERS` (so none reads it with
/// `std::env`, which would bypass `ON`, or through a const or another helper), and every listed
/// name is still used (a removed variable leaves `NAMES`).
#[test]
fn only_this_module_reads_the_names_from_the_environment() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let roots: Vec<PathBuf> = SOURCE_ROOTS
        .iter()
        .map(|root| manifest.join(root))
        .collect();
    if let Some(src) = roots.iter().find(|src| !src.is_dir()) {
        eprintln!("skipped: {} does not exist", src.display());
        return;
    }
    let mut failures = Vec::new();
    let mut mentioned = vec![false; NAMES.len()];
    for path in roots.iter().flat_map(|src| files_under(src, &["rs"])) {
        if is_xdiag_source(&path) {
            continue;
        }
        let Some(text) = squeezed(&path) else {
            continue;
        };
        for (index, name) in NAMES.iter().enumerate() {
            let quoted = format!("\"{name}\"");
            for (at, _) in text.match_indices(&quoted) {
                mentioned[index] = true;
                if !READERS.iter().any(|reader| text[..at].ends_with(reader)) {
                    failures.push(format!("{}: {quoted} is not read by xdiag", path.display()));
                }
            }
        }
    }
    for (index, name) in NAMES.iter().enumerate() {
        if !mentioned[index] {
            failures.push(format!("{name} is used in no file under src"));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// No test, script or CI step sets a listed name: a default build ignores it, so a test that
/// did would pass in CI (`--all-features`) and fail in a default local run. Reads every `.rs`,
/// `.py`, `.sh`, `.tsv`, `.yml` and `.yaml` file under `LOSAT/tests`, `scripts`, `tests` and
/// `.github/workflows` (a directory that does not exist is skipped); `env_remove` is fine. The
/// three checks of the notice itself set `LOSAT_STARTUP_TRACE` on purpose: `cli_smoke.rs` and
/// `entry_names.rs` (the notice or the trace on a standard error that cannot take it) pass in
/// both builds, `ci_fast_regressions.py` checks the default release binary.
#[test]
fn no_test_script_or_workflow_sets_a_name() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut failures = Vec::new();
    for dir in ["LOSAT/tests", "scripts", "tests", ".github/workflows"] {
        let dir = root.join(dir);
        if !dir.is_dir() {
            eprintln!("skipped: {} does not exist", dir.display());
            continue;
        }
        for path in files_under(&dir, &["rs", "py", "sh", "tsv", "yml", "yaml"]) {
            let slashed = path.to_string_lossy().replace('\\', "/");
            let notice_test = slashed.ends_with("tests/cli_smoke.rs")
                || slashed.ends_with("tests/entry_names.rs")
                || slashed.ends_with("tests/ci_fast_regressions.py");
            let Some(text) = squeezed(&path) else {
                continue;
            };
            for name in NAMES {
                if notice_test && *name == "LOSAT_STARTUP_TRACE" {
                    continue;
                }
                if sets_name(&text, name) {
                    failures.push(format!("{}: {name}", path.display()));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn the_matching_of_the_reverse_guard() {
    let sets = |text: &str, name: &str| sets_name(&squeeze(text), name);
    assert!(sets("(\"LOSAT_TRACE_HSP\", \"1\"),", "LOSAT_TRACE_HSP"));
    assert!(sets("env=LOSAT_TRACE_HSP=1 losat", "LOSAT_TRACE_HSP"));
    assert!(!sets(
        "cmd.env_remove(\"LOSAT_TRACE_HSP\");",
        "LOSAT_TRACE_HSP"
    ));
    assert!(!sets(
        "cmd.env_remove(\n    \"LOSAT_TRACE_HSP\",\n);",
        "LOSAT_TRACE_HSP"
    ));
    assert!(!sets(
        "(\"LOSAT_TRACE_HSP_MASKS\", \"1\"), LOSAT_TRACE_HSP_MASKS=1",
        "LOSAT_TRACE_HSP"
    ));
    assert!(sets(
        "(\"LOSAT_TRACE_HSP_MASKS\", \"1\")",
        "LOSAT_TRACE_HSP_MASKS"
    ));
}
