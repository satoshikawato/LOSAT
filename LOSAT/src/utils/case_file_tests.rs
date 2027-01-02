//! Reads the files of recorded cases in `LOSAT/tests/unit/` (`makeblastdb_cases/*.tsv`,
//! `query_anchored_cases/*.tsv`). No NCBI counterpart: test plumbing.
//!
//! A line is `<key><TAB><value>`, one field; a line that starts with `#` is a comment. `case` opens
//! a case, and its fields follow in the order in which its reader takes them. A list is one line for
//! each element. A value has printable ASCII as it is and `\n`, `\t`, `\r`, `\\` and `\xNN` for the
//! other bytes; a blank at the end is `\x20`, so that no line ends in one. `empty<TAB><key>` is an
//! empty value, `none<TAB><key>` no value: `None`, or a list without an element. A text of whole
//! lines is `<key>` alone on its line, then `|<line>|` for each line of the text, with the same
//! escapes, but blanks at its end as they are. A line that is not the next field stops the test with
//! the file and the line number.

use std::str::FromStr;

/// The lines of one file, read from the first to the last.
pub(crate) struct CaseFile {
    file: &'static str,
    /// (number, text) of the lines but the comments; the last one is the empty end of the file.
    lines: Vec<(usize, &'static str)>,
    /// The index of the next line.
    pub(crate) at: usize,
    names: Vec<String>,
}

impl CaseFile {
    pub(crate) fn new(file: &'static str, text: &'static str) -> Self {
        assert!(text.ends_with('\n'), "{file}: no newline at the end");
        let lines = (1..).zip(text.split('\n'));
        Self {
            file,
            lines: lines.filter(|(_, line)| !line.starts_with('#')).collect(),
            at: 0,
            names: Vec::new(),
        }
    }

    /// Every case of the file: `read` takes the fields after the line `case`, whose value it gets.
    pub(crate) fn cases<T>(mut self, read: impl Fn(&mut Self, String) -> T) -> Vec<T> {
        let mut cases = Vec::new();
        while self.at + 1 < self.lines.len() {
            let name = self.text("case");
            if self.names.contains(&name) {
                self.fail(self.at - 1, "a name given twice");
            }
            self.names.push(name.clone());
            cases.push(read(&mut self, name));
        }
        cases
    }

    /// Stops the test at the line of index `at` (`self.at - 1`: the last line read).
    pub(crate) fn fail(&self, at: usize, what: &str) -> ! {
        let (number, line) = self.lines[at];
        let start: String = line.chars().take(80).collect();
        panic!("{}:{number}: {what}: {start:?}", self.file)
    }

    /// Whether the next line is `line`, which is then read.
    pub(crate) fn line(&mut self, line: &str) -> bool {
        let found = self.lines[self.at].1 == line;
        self.at += usize::from(found);
        found
    }

    fn none(&mut self, key: &str) -> bool {
        self.line(&format!("none\t{key}"))
    }

    /// The value of the next line when that is a line of `key`; `empty<TAB><key>` has the value "".
    pub(crate) fn value(&self, key: &str) -> Option<&'static str> {
        match self.lines[self.at].1.split_once('\t')? {
            ("empty", of) if of == key => Some(""),
            (of, value) if of == key && !value.is_empty() => Some(value),
            _ => None,
        }
    }

    pub(crate) fn bytes(&mut self, key: &str) -> Vec<u8> {
        let Some(value) = self.value(key) else {
            self.fail(self.at, &format!("`{key}` expected"));
        };
        let Some(bytes) = unescaped(value.as_bytes()) else {
            self.fail(self.at, "a bad escape or byte");
        };
        self.at += 1;
        bytes
    }

    pub(crate) fn text(&mut self, key: &str) -> String {
        let text = String::from_utf8(self.bytes(key));
        text.unwrap_or_else(|_| self.fail(self.at - 1, "not UTF-8"))
    }

    /// A number, `true` or `false`.
    pub(crate) fn parsed<T: FromStr>(&mut self, key: &str) -> T {
        let value = self.text(key).parse();
        value.unwrap_or_else(|_| self.fail(self.at - 1, "a bad value"))
    }

    pub(crate) fn optional<T>(&mut self, key: &str, read: fn(&mut Self, &str) -> T) -> Option<T> {
        (!self.none(key)).then(|| read(self, key))
    }

    /// A list whose elements start with a line of `key`.
    pub(crate) fn list<T>(&mut self, key: &str, read: impl Fn(&mut Self, &str) -> T) -> Vec<T> {
        let mut list = Vec::new();
        if !self.none(key) {
            list.push(read(self, key));
            while self.value(key).is_some() {
                list.push(read(self, key));
            }
        }
        list
    }

    /// A text of whole lines: `key` alone on its line, then each line of the text between bars.
    pub(crate) fn text_lines(&mut self, key: &str) -> String {
        if !self.line(key) {
            self.fail(self.at, &format!("`{key}` expected"));
        }
        let mut text = Vec::new();
        while let Some(line) = self.lines[self.at].1.strip_prefix('|') {
            let Some(line) = line.strip_suffix('|') else {
                self.fail(self.at, "no `|` at the end");
            };
            let Some(line) = unescaped(line.as_bytes()) else {
                self.fail(self.at, "a bad escape or byte");
            };
            text.extend(line);
            text.push(b'\n');
            self.at += 1;
        }
        if text.is_empty() {
            self.fail(self.at, "a line of text expected");
        }
        String::from_utf8(text).unwrap_or_else(|_| self.fail(self.at - 1, "not UTF-8"))
    }
}

/// The bytes of a value; `None` for an unknown escape or a byte that has to be escaped.
fn unescaped(mut rest: &[u8]) -> Option<Vec<u8>> {
    let mut bytes = Vec::with_capacity(rest.len());
    while let [first, tail @ ..] = rest {
        let (byte, tail) = match (first, tail) {
            (b'\\', [b'n', tail @ ..]) => (b'\n', tail),
            (b'\\', [b't', tail @ ..]) => (b'\t', tail),
            (b'\\', [b'r', tail @ ..]) => (b'\r', tail),
            (b'\\', [b'\\', tail @ ..]) => (b'\\', tail),
            (b'\\', [b'x', high, low, tail @ ..]) => {
                let digit = |&byte: &u8| char::from(byte).to_digit(16);
                let byte = u8::try_from(digit(high)? * 16 + digit(low)?).ok()?;
                (byte, tail)
            }
            (b' '..=b'[' | b']'..=b'~', tail) => (*first, tail),
            _ => return None,
        };
        bytes.push(byte);
        rest = tail;
    }
    Some(bytes)
}
