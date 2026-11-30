//! Pure-Rust byte-path glob matcher reproducing Python's `glob.glob` behavior for
//! `cleanup-blastdb-volumes.py` (`{db}.*.{ext}in`, `{vol}.p??`, `{vol}.tar.gz.md5`).
//!
//! `glob` preserves `std::fs::read_dir` order (matching Python `glob.glob`), while `glob_sorted`
//! sorts using Python's `surrogateescape` code-point order (invalid Unix byte `b` mapped to
//! `0xDC00 + b`) for the outer `sorted(glob(...))` loop.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:126,132-133

use crate::utils::os_bytes::{os_str_bytes, path_of_bytes};

use super::work::{path_join_os, path_split_os};

/// Returns whether `pattern` contains any glob metacharacter (`*`, `?`, `[`).
fn has_magic(pattern: &[u8]) -> bool {
    pattern.iter().any(|&b| matches!(b, b'*' | b'?' | b'['))
}

/// Whether `path` exists as a directory entry (including broken symlinks, matching Python's
/// `os.path.lexists`).
fn lexists(path: &[u8]) -> bool {
    !path.is_empty() && std::fs::symlink_metadata(path_of_bytes(path)).is_ok()
}

/// Whether `path` is an existing directory (following symlinks, matching Python's `os.path.isdir`).
fn is_dir(path: &[u8]) -> bool {
    !path.is_empty() && std::fs::metadata(path_of_bytes(path)).is_ok_and(|m| m.is_dir())
}

/// Python's `ord()` of the `surrogateescape` element that starts at `bytes[i]`, and its length in
/// bytes: a valid UTF-8 scalar value, or an invalid Unix byte `b` as `0xDC00 + b`
/// (`U+DC80`–`U+DCFF`, one byte). Decoding from the start one element at a time gives the elements
/// `bytes.decode(errors="surrogateescape")` gives.
fn py_char_at(bytes: &[u8], i: usize) -> (u32, usize) {
    let lead = bytes[i];
    if lead < 0x80 {
        return (u32::from(lead), 1);
    }
    let width = match lead {
        0xC2..=0xDF => 2,
        0xE0..=0xEF => 3,
        0xF0..=0xF4 => 4,
        _ => 0,
    };
    if let Some(Ok(text)) = bytes.get(i..i + width).map(std::str::from_utf8) {
        if let Some(ch) = text.chars().next() {
            return (u32::from(ch), width);
        }
    }
    (0xDC00 + u32::from(lead), 1)
}

/// The `ord()` values of `bytes` decoded with `surrogateescape` ([`py_char_at`]), without
/// allocating.
struct PyChars<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl Iterator for PyChars<'_> {
    type Item = u32;

    fn next(&mut self) -> Option<u32> {
        if self.pos >= self.bytes.len() {
            return None;
        }
        let (ch, width) = py_char_at(self.bytes, self.pos);
        self.pos += width;
        Some(ch)
    }
}

/// Iterates the characters of `bytes` as Python's `surrogateescape` decoding gives them, without
/// building a string.
fn py_chars(bytes: &[u8]) -> PyChars<'_> {
    PyChars { bytes, pos: 0 }
}

/// Appends `bytes` to `out` with each valid UTF-8 run lowercased by
/// [`super::unicode::windows_lowercase`] (Python 3.13's Windows `ntpath.normcase`) and invalid
/// bytes kept as they are, so that decoding `out` gives the folded elements.
fn fold_case_into(bytes: &[u8], out: &mut Vec<u8>) {
    for chunk in bytes.utf8_chunks() {
        if !chunk.valid().is_empty() {
            out.extend_from_slice(super::unicode::windows_lowercase(chunk.valid()).as_bytes());
        }
        out.extend_from_slice(chunk.invalid());
    }
}

const STAR: u32 = b'*' as u32;
const QUESTION: u32 = b'?' as u32;
const OPEN: u32 = b'[' as u32;
const CLOSE: u32 = b']' as u32;
const BANG: u32 = b'!' as u32;
const DASH: u32 = b'-' as u32;

/// One element of a compiled glob pattern; every element but `Star` takes exactly one character.
#[derive(Debug)]
enum Token {
    /// `*`: any run of characters, the empty one included.
    Star,
    /// `?`: any one character.
    Any,
    /// A literal character (its `ord()` value).
    Char(u32),
    /// `[...]` or `[!...]`: the closed ranges `lo..=hi` of its members (a single member `c` is
    /// `c..=c`).
    Class {
        negated: bool,
        ranges: Vec<(u32, u32)>,
    },
}

impl Token {
    /// Whether this one-character element takes the character `ch`.
    fn accepts(&self, ch: u32) -> bool {
        match self {
            Self::Star | Self::Any => true,
            Self::Char(c) => *c == ch,
            Self::Class { negated, ranges } => {
                ranges.iter().any(|&(lo, hi)| lo <= ch && ch <= hi) != *negated
            }
        }
    }
}

/// Parses the bracket class whose `[` is `pat[p]` as Python's `fnmatch.translate` does: a `!` first
/// negates it, a `]` first (after any `!`) is a member, `a-z` is a range of `ord()` values (an
/// empty range such as `z-a` matches nothing), other characters (`-`, `\`, `^`, `[`) are members.
/// Returns the class and the index after its `]`, or `None` when no `]` closes it (the `[` is then
/// a literal).
fn parse_class(pat: &[u32], p: usize) -> Option<(Token, usize)> {
    let mut j = p + 1;
    let negated = pat.get(j) == Some(&BANG);
    if negated {
        j += 1;
    }
    let start = j;
    if pat.get(j) == Some(&CLOSE) {
        j += 1;
    }
    let close = j + pat.get(j..)?.iter().position(|&c| c == CLOSE)?;
    let body = &pat[start..close];
    let mut ranges = Vec::with_capacity(body.len());
    let mut k = 0;
    while k < body.len() {
        if k + 2 < body.len() && body[k + 1] == DASH {
            ranges.push((body[k], body[k + 2]));
            k += 3;
        } else {
            ranges.push((body[k], body[k]));
            k += 1;
        }
    }
    Some((Token::Class { negated, ranges }, close + 1))
}

/// A glob pattern for one path component, compiled once and matched against every name of a
/// directory, as Python's `fnmatch.filter` compiles its pattern once (`_compile_pattern`) for
/// `glob.glob`'s whole listing.
struct Pattern {
    tokens: Vec<Token>,
    fold_case: bool,
}

impl Pattern {
    /// Compiles `pattern`; with `fold_case` (`true` on Windows for `ntpath.normcase`, `false` on
    /// Unix) the pattern and every name are lowercased before they are matched.
    fn new(pattern: &[u8], fold_case: bool) -> Self {
        let mut folded = Vec::new();
        let pat: Vec<u32> = if fold_case {
            fold_case_into(pattern, &mut folded);
            py_chars(&folded).collect()
        } else {
            py_chars(pattern).collect()
        };
        let mut tokens = Vec::with_capacity(pat.len());
        let mut p = 0;
        while p < pat.len() {
            let (token, next) = match pat[p] {
                STAR => (Token::Star, p + 1),
                QUESTION => (Token::Any, p + 1),
                OPEN => parse_class(&pat, p).unwrap_or((Token::Char(OPEN), p + 1)),
                ch => (Token::Char(ch), p + 1),
            };
            tokens.push(token);
            p = next;
        }
        Self { tokens, fold_case }
    }

    /// Whether the path component `name` matches the whole pattern. `scratch` holds the folded name
    /// when the pattern folds case (pass the same buffer for every name of a listing).
    fn matches(&self, name: &[u8], scratch: &mut Vec<u8>) -> bool {
        if self.fold_case {
            scratch.clear();
            fold_case_into(name, scratch);
            self.matches_text(scratch)
        } else {
            self.matches_text(name)
        }
    }

    /// Matches `text` (decoded with [`py_char_at`] as it goes) by the two-pointer wildcard method:
    /// since every token but `*` takes exactly one character, after a mismatch only the latest
    /// `*` needs to take one more character and the match to resume after it; no table is built.
    fn matches_text(&self, text: &[u8]) -> bool {
        let tokens = &self.tokens[..];
        let (mut p, mut t) = (0, 0);
        // (index after the latest `*`, text position from which the tokens after it are tried)
        let mut resume: Option<(usize, usize)> = None;
        while t < text.len() {
            match tokens.get(p) {
                Some(Token::Star) => {
                    p += 1;
                    resume = Some((p, t));
                    continue;
                }
                Some(token) => {
                    let (ch, width) = py_char_at(text, t);
                    if token.accepts(ch) {
                        p += 1;
                        t += width;
                        continue;
                    }
                }
                None => {}
            }
            let Some((after_star, from)) = resume else {
                return false;
            };
            let next = from + py_char_at(text, from).1;
            resume = Some((after_star, next));
            p = after_star;
            t = next;
        }
        tokens[p..].iter().all(|token| matches!(token, Token::Star))
    }
}

/// Compares two raw path byte slices in Python's `surrogateescape` string order (`U+DC80`–`U+DCFF`
/// for invalid UTF-8 bytes).
pub(crate) fn cmp_py_path(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    py_chars(a).cmp(py_chars(b))
}

/// Expands `pattern` as Python's `sorted(glob.glob(pattern))` does (sorted in Python's
/// `surrogateescape` code-point order).
pub(crate) fn glob_sorted(pattern: &[u8]) -> Vec<Vec<u8>> {
    let mut matches = glob(pattern);
    matches.sort_by(|a, b| cmp_py_path(a, b));
    matches
}

/// Expands `pattern` as Python's `glob.glob(pattern)` does, preserving filesystem directory
/// (`read_dir`) iteration order.
// NCBI reference (598d8ae6): c++/src/app/blast/cleanup-blastdb-volumes.py:126,132-133
pub(crate) fn glob(pattern: &[u8]) -> Vec<Vec<u8>> {
    if pattern.is_empty() {
        return Vec::new();
    }
    if !has_magic(pattern) {
        return if lexists(pattern) {
            vec![pattern.to_vec()]
        } else {
            Vec::new()
        };
    }

    let (dir_part, base_part) = path_split_os(pattern, cfg!(windows));
    let dirs: Vec<Vec<u8>> = if dir_part.is_empty() {
        vec![Vec::new()]
    } else if dir_part != pattern && has_magic(dir_part) {
        glob(dir_part).into_iter().filter(|d| is_dir(d)).collect()
    } else {
        vec![dir_part.to_vec()]
    };

    // Compiled once for every directory and every name, as `fnmatch.filter` does.
    let matcher = has_magic(base_part).then(|| Pattern::new(base_part, cfg!(windows)));
    let mut scratch = Vec::new();
    let mut out = Vec::new();
    for dir in dirs {
        if base_part.is_empty() {
            let candidate = path_join_os(&dir, b"", cfg!(windows));
            if is_dir(&candidate) {
                out.push(candidate);
            }
        } else if let Some(matcher) = &matcher {
            let open_dir = if dir.is_empty() {
                std::fs::read_dir(".")
            } else {
                std::fs::read_dir(path_of_bytes(&dir))
            };
            let Ok(entries) = open_dir else {
                continue;
            };
            let allow_hidden = base_part.starts_with(b".");
            for entry in entries.flatten() {
                let file_name = entry.file_name();
                let name = os_str_bytes(&file_name);
                if name.starts_with(b".") && !allow_hidden {
                    continue;
                }
                if matcher.matches(&name, &mut scratch) {
                    out.push(path_join_os(&dir, &name, cfg!(windows)));
                }
            }
        } else {
            let candidate = path_join_os(&dir, base_part, cfg!(windows));
            if lexists(&candidate) {
                out.push(candidate);
            }
        }
    }
    out
}

#[cfg(test)]
#[path = "glob_tests.rs"]
mod tests;
