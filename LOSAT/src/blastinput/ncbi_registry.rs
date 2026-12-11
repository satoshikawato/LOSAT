//! NCBI's reader of registry files (`.ncbirc`, `<program>.ini`): `IRWRegistry::Read` and
//! `IRWRegistry::x_Read` (`c++/src/corelib/ncbireg.cpp`), with the byte order mark check that
//! comes before the lines (`GetTextEncodingForm`, `ncbistre.cpp`) and the line reader
//! (`NcbiGetlineEOL`, `ncbistre.cpp`). It returns the entries that NCBI's registry keeps, in the
//! order NCBI sets them, and the `CRegistryException` that ended the read, if one did: the
//! entries before it stay in the registry, as in NCBI's. What a program does with them is
//! `ncbi_environment`'s.

use std::borrow::Cow;
use std::cmp::Ordering;

use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::ncbi_str::{is_space, parse_escapes, truncate_spaces};

/// An entry that NCBI's registry keeps: its section and name (names of the symbols of
/// `s_IsNameSectionSymbol`, so ASCII; NCBI compares them without case) and its value as NCBI
/// stores it (quotes at the ends removed, escapes read).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RegistryEntry {
    pub(crate) section: String,
    pub(crate) name: String,
    pub(crate) value: Vec<u8>,
}

/// What one read of a registry file gives (`Default`: the read of a stream that gives no line and
/// reaches its end, an empty file).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct RegistryRead {
    /// The entries, in the order of the file (a later entry of the same section and name
    /// replaces an earlier one).
    pub(crate) entries: Vec<RegistryEntry>,
    /// The exception that ended the read (`CRegistryException`, thrown with the line number as
    /// its position), or `None`.
    pub(crate) error: Option<NcbiException>,
    /// The stream failed before the first line without reaching its end (a file of one byte that
    /// starts a byte order mark, `text_encoding_form`; a file whose first read fails,
    /// `read_failed_stream`): NCBI then posts `ERROR_READING_THE_REGISTRY` (`error_reading_post`).
    pub(crate) stream_failed: bool,
    /// The entries that set a `[section] name` again while its value is not empty, in the order
    /// of the file, which NCBI warns of as it reads them (`RepeatedEntry`).
    pub(crate) repeated: Vec<RepeatedEntry>,
}

/// An entry of a registry file that sets a `[section] name` again while the value it has is not
/// empty: NCBI posts `Found multiple [section] name settings; using the one from line <line>`
/// (`repeated_entry_post`) when it reads it into an empty registry (`was_empty`, as each read of
/// a file into its layer is), with the section and the name as the entry writes them and the
/// entry's last line. `[NCBI] .Inherits` joins its values instead.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:783-799
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:983-990 (`HasEntry` without
/// `fCountCleared` counts an entry whose value is not empty)
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RepeatedEntry {
    pub(crate) section: String,
    pub(crate) name: String,
    pub(crate) line: usize,
}

/// NCBI's warning of a `RepeatedEntry`, posted while `program` runs (its diagnostics' prefix,
/// `running_syntax_error_notice`; `None`: blast_formatter, which sets none, `Warning: (110.8) Found
/// multiple [FOO] a settings; using the one from line 3`, NCBI BLAST+ 2.17.0 on 2026-12-01). NCBI BLAST+ 2.17.0 on 2026-11-12 (line NP M3c review, `d1`):
/// `Warning: (110.8) [blastn] Found multiple [WINDOW_MASKER] WINDOW_MASKER_PATH settings; using
/// the one from line 3`. `CMetaRegistry` reads a file without its path (`in_path` empty,
/// `error_reading_post`).
pub(crate) fn repeated_entry_post(entry: &RepeatedEntry, program: Option<&str>) -> String {
    let prefix = program.map_or_else(String::new, |program| format!("[{program}] "));
    format!(
        "Warning: (110.8) {prefix}Found multiple [{}] {} settings; using the one from line {}\n",
        entry.section, entry.name, entry.line
    )
}

impl RegistryRead {
    /// The value of `[section] name` that the read stores: that of its last entry (a later
    /// entry replaces an earlier one, `Set` without `fNoOverride`; sections and names without
    /// case), as NCBI stores it.
    ///
    /// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:794-800
    pub(crate) fn last_value(&self, section: &str, name: &str) -> Option<&[u8]> {
        last_value(&self.entries, section, name)
    }
}

/// `RegistryRead::last_value` over `entries`.
pub(crate) fn last_value<'a>(
    entries: &'a [RegistryEntry],
    section: &str,
    name: &str,
) -> Option<&'a [u8]> {
    entries
        .iter()
        .rev()
        .find(|entry| {
            #[cfg(test)]
            count_name_comparison();
            entry.section.eq_ignore_ascii_case(section) && entry.name.eq_ignore_ascii_case(name)
        })
        .map(|entry| entry.value.as_slice())
}

/// The post of `IncludeNcbircIfAllowed` for an exception of a read of the system-wide file
/// (`.ncbirc`), the whole text of one load, ending with its line end.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:1650-1663
/// `<< e.what()` writes a C string, which ends at the first NUL byte (NCBI BLAST+ 2.17.0, g_reg
/// probe `nul`: the line ends there, and no empty line follows). The post is a `Critical` of
/// `Corelib_Reg` (110, error_codes.hpp:53), which the old post format writes as
/// `Critical: (110.6) ` before the text, and ends with a line feed (what() ends with one too,
/// so an empty line follows). The exception's place names the build tree of NCBI's `program`
/// (`ncbi_exception::build_root`: rpsbproc is built apart from BLAST+).
pub(crate) fn syntax_error_notice(error: &NcbiException, program: &str) -> String {
    syntax_error_post(error, program, "")
}

/// `syntax_error_notice` posted while `program` runs, after its application has set its
/// diagnostics' prefix (`SetDiagPostPrefix`), which the old post format writes as `[program] `
/// after the error code: the post of a registry that the program loads in its search, such as
/// that of blastn's `-window_masker_taxid` (NCBI BLAST+ 2.17.0, 2026-11-12:
/// `Critical: (110.6) [blastn] CNcbiRegistry: ...`, the rest as at the start).
pub(crate) fn running_syntax_error_notice(error: &NcbiException, program: &str) -> String {
    syntax_error_post(error, program, &format!("[{program}] "))
}

/// The post of `syntax_error_notice` of `program` with the diagnostics' `prefix`.
fn syntax_error_post(error: &NcbiException, program: &str, prefix: &str) -> String {
    let what = error.what_in(crate::ncbi_exception::build_root(program));
    let what = what.split(|&byte| byte == 0).next().unwrap_or_default();
    // The post's own words in LOSAT's words (`crate::wording::internal_names_text`,
    // `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12), as `what` is: every load that posts it
    // (the start, blastn's `-window_masker_taxid`, rpsbproc) writes LOSAT's words.
    let head = format!(
        "Critical: (110.6) {prefix}CNcbiRegistry: Syntax error in system-wide configuration file: "
    );
    registry_text(
        [
            crate::wording::internal_names_text(&head).as_bytes(),
            what,
            b"\n",
        ]
        .concat(),
    )
}

/// The report of an exception of a registry read as text: such an exception holds only UTF-8
/// (`registry_exception` refuses a line that is not), so nothing is lost.
pub(crate) fn registry_text(report: Vec<u8>) -> String {
    String::from_utf8_lossy(&report).into_owned()
}

/// The registry that NCBI reads a file into, which decides how often the byte order mark is
/// checked before the lines.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:605-627
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:1687-1692 (`CNcbiRegistry::x_Read`, the
/// first read of an application's registry)
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:2080-2091 (`m_SysRegistry`'s class)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Layer {
    /// `.ncbirc`, read into `m_SysRegistry` (a `CCompoundRWRegistry`): `Read` checks the mark
    /// once, then its `x_Read` reads the lines.
    SystemWide,
    /// `<program>.ini`, read into the application's `CNcbiRegistry`: its `Read` checks the mark,
    /// its `x_Read` hands the stream to `m_FileRegistry->Read`, which checks it again (and
    /// returns at once on a stream that has failed) before the lines.
    Application,
}

/// The end of a line in NCBI's build for a platform (`NcbiGetlineEOL`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LineEnds {
    /// Unix (and WASI): `\n`.
    Unix,
    /// Windows: `\n`, and one `\r` before it is dropped.
    Windows,
    /// macOS (`NCBI_OS_DARWIN`): `\r`, `\n`, or `\r\n` as one end.
    Darwin,
}

impl LineEnds {
    /// The line ends of the platform LOSAT is built for.
    pub(crate) const HOST: LineEnds = if cfg!(windows) {
        LineEnds::Windows
    } else if cfg!(target_vendor = "apple") {
        LineEnds::Darwin
    } else {
        LineEnds::Unix
    };
}

/// The message of the post (`ERR_POST_X`, subcode 4) after a read whose stream failed before its
/// end; LOSAT's reads fail so only before the first line, with an empty line read.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:813-816
/// `in_path` is empty: `CMetaRegistry` reads a file with `Read` of the stream and the flags, without a path
/// (metareg.cpp:90). The post is an `Error` of `Corelib_Reg` (110, error_codes.hpp:53), which the
/// old post format writes as `Error: (110.4) ` before the text (`SDiagMessage::x_OldWrite`,
/// ncbidiag.cpp:5612-5700).
pub(crate) fn error_reading_post() -> &'static str {
    "Error: (110.4) Error reading the registry after line 1: \n"
}

/// `error_reading_post` posted while `program` runs, with its diagnostics' prefix
/// (`running_syntax_error_notice`; NCBI BLAST+ 2.17.0 on 2026-11-12:
/// `Error: (110.4) [blastn] Error reading the registry after line 1: `).
pub(crate) fn running_error_reading_post(program: &str) -> String {
    error_reading_post().replacen("(110.4) ", &format!("(110.4) [{program}] "), 1)
}

/// What one `GetTextEncodingForm` with `eBOM_Discard` leaves of the stream.
#[derive(Debug, PartialEq, Eq)]
enum Encoding<'a> {
    /// The bytes that the next read starts at (a UTF-8 byte order mark dropped).
    Text(&'a [u8]),
    /// The stream failed without reaching its end: a file of one byte, 0xEF, 0xFE or 0xFF.
    Failed,
    /// A UTF-16 byte order mark, after which NCBI converts the text to UTF-8 (`ReadIntoUtf8`).
    Utf16,
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:782-826
// `us[0]` is 0xFEFF or 0xFFFE for the bytes FF FE and FE FF on either byte order. The second
// `get` of a one-byte file fails at the end (`eofbit` and `failbit`), and `unget` of that stream
// clears `eofbit` and fails again: the stream has failed and is not at its end. NCBI 2.17.0 reads
// such a `.ncbirc` with the post "Error reading the registry after line 1" (g_reg probe, files
// `\xEF` and `\xFE`) and a `blastn.ini` of the byte `\xFF` with none (its second `Read` returns at
// the failed stream); a file of the two bytes EF BB is read as a line of them (the push-back
// leaves a stream that reads them). Any first byte followed by BB BF is taken for the UTF-8 mark,
// as the code reads (it tests the second byte for 0xBB, not the first for 0xEF).
/// One `GetTextEncodingForm` with `eBOM_Discard` at the start of `data`.
fn text_encoding_form(data: &[u8]) -> Encoding<'_> {
    let [first, rest @ ..] = data else {
        return Encoding::Text(data);
    };
    if !matches!(first, 0xEF | 0xFE | 0xFF) {
        return Encoding::Text(data);
    }
    let Some(&second) = rest.first() else {
        return Encoding::Failed;
    };
    if [*first, second] == [0xFF, 0xFE] || [*first, second] == [0xFE, 0xFF] {
        Encoding::Utf16
    } else if second == 0xBB && data.get(2) == Some(&0xBF) {
        Encoding::Text(&data[3..])
    } else {
        Encoding::Text(data)
    }
}

/// The lines of a stream as `NcbiGetlineEOL` reads them.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:196-208
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:88-103 (the delimiters of a string:
/// `\r\n` back to back is one end)
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:153-176 (one delimiter: a read at the
/// end with nothing read fails, which ends the reading)
/// A last line without an end is read (its read reaches the end with text); the read after it,
/// like the read after a last end, fails. A NUL byte is part of a line.
struct Lines<'a> {
    data: &'a [u8],
    pos: usize,
    ends: LineEnds,
}

impl<'a> Lines<'a> {
    fn next_line(&mut self) -> Option<&'a [u8]> {
        if self.pos >= self.data.len() {
            return None;
        }
        let rest = &self.data[self.pos..];
        let found = match self.ends {
            LineEnds::Unix | LineEnds::Windows => rest.iter().position(|&c| c == b'\n'),
            LineEnds::Darwin => rest.iter().position(|&c| c == b'\r' || c == b'\n'),
        };
        let mut line = match found {
            Some(at) => {
                let pair = self.ends == LineEnds::Darwin
                    && rest[at] == b'\r'
                    && rest.get(at + 1) == Some(&b'\n');
                self.pos += at + if pair { 2 } else { 1 };
                &rest[..at]
            }
            None => {
                self.pos = self.data.len();
                rest
            }
        };
        if self.ends == LineEnds::Windows {
            if let [head @ .., b'\r'] = line {
                line = head;
            }
        }
        Some(line)
    }
}

/// `s_IsNameSectionSymbol` over a whole non-empty name (`IRegistry::IsNameSection` and
/// `IsNameEntry` without `fInternalSpaces` and `fSectionlessEntries`, which no read of LOSAT's
/// programs passes: `CMetaRegistry` reads `.ncbirc` with the flags 0 or `fJustCore`, and the
/// application's file with `fWithNcbirc`).
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:59-81
fn is_name(name: &[u8]) -> bool {
    !name.is_empty()
        && name
            .iter()
            .all(|&c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-' | b'.' | b'/'))
}

/// `s_Backslashed` of `s` at `pos`: an odd number of backslashes ends just before `pos`.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:140-148
/// (With backslashes only before `pos`, `last_non_bs` is `NPOS`, and `pos` less `NPOS` is `pos` plus 1.)
fn backslashed(s: &[u8], pos: usize) -> bool {
    s[..pos].iter().rev().take_while(|&&c| c == b'\\').count() % 2 == 1
}

/// Where `IRWRegistry::x_Read` throws `CRegistryException::<code>` at `line` of ncbireg.cpp.
const fn throw_site(line: u32, kind: &'static str) -> ThrowSite {
    ThrowSite {
        file: "src/corelib/ncbireg.cpp",
        line,
        kind,
        function: Some("ncbi::IRWRegistry::x_Read"),
    }
}

/// `NCBI_THROW2(CRegistryException, <code>, message, line)` with the line's text in `message`
/// (`before`, the text, `after`). `Err` when the text is not UTF-8: LOSAT's exception reports are
/// text, and NCBI quotes the line's bytes as they are, so LOSAT refuses such a file.
fn registry_exception(
    site: ThrowSite,
    before: &str,
    text: &[u8],
    after: &str,
    line: usize,
) -> Result<NcbiException, String> {
    let text = std::str::from_utf8(text).map_err(|_| {
        "has a syntax error on a line that is not UTF-8 (NCBI BLAST+ quotes the line's bytes in its message)".to_string()
    })?;
    Ok(NcbiException::with_pos(
        site,
        format!("{before}{text}{after}"),
        line,
    ))
}

/// Reads a registry file of `bytes` into `layer` as NCBI's build for this platform does.
/// `Err` holds why LOSAT does not read the file as NCBI does (completing "the registry file
/// NAME ..."): a UTF-16 byte order mark (NCBI converts the text first, `ReadIntoUtf8`, which
/// LOSAT does not port), or a syntax error on a line that is not UTF-8.
pub(crate) fn read_registry(bytes: &[u8], layer: Layer) -> Result<RegistryRead, String> {
    read_registry_with(bytes, layer, LineEnds::HOST)
}

/// `read_registry` with the line ends of `ends`.
fn read_registry_with(bytes: &[u8], layer: Layer, ends: LineEnds) -> Result<RegistryRead, String> {
    let checks = checks_of(layer);
    let mut data = bytes;
    for check in 1..=checks {
        match text_encoding_form(data) {
            Encoding::Text(rest) => data = rest,
            Encoding::Utf16 => {
                return Err(
                    "starts with a UTF-16 byte order mark (NCBI BLAST+ converts the text to UTF-8 before it reads it, which LOSAT does not do)"
                        .to_string(),
                );
            }
            Encoding::Failed => return Ok(failed_at_check(check, checks)),
        }
    }
    read_lines(data, ends)
}

/// The read into `layer` of a stream that fails at its first read: a file that opens and cannot
/// be read (a directory, whose read fails with `EISDIR`), which the first check of a byte order
/// mark finds failed as it finds a one-byte mark (`Encoding::Failed`). NCBI BLAST+ 2.17.0 with a
/// directory `./.ncbirc` (line RG T4a2 fix round 2, `T/t4/fix2` probes `c1.dir.*`): `Error reading
/// the registry after line 1` at each read of NCBI's formatter.
pub(crate) fn read_failed_stream(layer: Layer) -> RegistryRead {
    failed_at_check(1, checks_of(layer))
}

/// The number of byte order mark checks of a read into `layer`.
fn checks_of(layer: Layer) -> usize {
    match layer {
        Layer::SystemWide => 1,
        Layer::Application => 2,
    }
}

/// The read of a stream that the check `check` of `checks` finds failed: only the last check is
/// followed by `x_Read`, which posts the failed stream; an earlier one by a `Read` that returns
/// at the failed stream.
fn failed_at_check(check: usize, checks: usize) -> RegistryRead {
    RegistryRead {
        stream_failed: check == checks,
        ..RegistryRead::default()
    }
}

/// `IRWRegistry::x_Read` of the lines of `data`.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:652-680
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:694-711
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:719-751
/// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:753-801
/// `in_path` is empty (`error_reading_post`). `SplitInTwo` with no flag cuts at the first `=`. A
/// comment changes no entry. `Set` keeps no entry before the first section (`IRWRegistry::Set`,
/// ncbireg.cpp:833-837: the section "" is not a name). The read records each repeated entry
/// (`RepeatedEntry`), whose warning the application start does not write: a release build posts
/// nothing below `Error` there (`CDiagBuffer::sm_PostSeverity`, ncbidiag.cpp:3975-3979), and NCBI
/// 2.17.0 writes nothing for a repeated `[BLAST] BLASTDB` in `.ncbirc`, in its `-logfile` neither
/// (g_reg probes `multi`, `multi_log`). A read while the program runs writes it (the registry of
/// blastn's `-window_masker_taxid`, `ncbi_environment::window_masker_ncbirc`). The values of
/// `[NCBI] .Inherits` that NCBI joins are kept as separate entries: no program of LOSAT reads the
/// entry, which makes NCBI read further files (`ncbi_environment` refuses it).
fn read_lines(data: &[u8], ends: LineEnds) -> Result<RegistryRead, String> {
    let mut lines = Lines { data, pos: 0, ends };
    let mut entries: Vec<RegistryEntry> = Vec::new();
    // The index and the last line of each entry, for `repeated_entries`.
    let mut entry_lines: Vec<(usize, usize)> = Vec::new();
    let mut section = String::new();
    let mut line = 0usize;
    let done = |entries: Vec<RegistryEntry>, mut entry_lines: Vec<(usize, usize)>, error| {
        let repeated = repeated_entries(&entries, &mut entry_lines);
        RegistryRead {
            entries,
            error: Some(error),
            stream_failed: false,
            repeated,
        }
    };
    while let Some(str) = lines.next_line() {
        line += 1;
        let Some(beg) = str.iter().position(|&c| !is_space(c)) else {
            continue;
        };
        match str[beg] {
            b'#' | b';' => {}
            b'[' => {
                let beg = beg + 1;
                let end = str
                    .get(beg + 1..)
                    .and_then(|rest| rest.iter().position(|&c| c == b']'))
                    .map(|at| beg + 1 + at);
                let Some(end) = end else {
                    let error = registry_exception(
                        throw_site(698, "CRegistryException::eSection"),
                        "Invalid registry section (']' is missing): `",
                        str,
                        "'",
                        line,
                    )?;
                    return Ok(done(entries, entry_lines, error));
                };
                let name = truncate_spaces(&str[beg..end]);
                if name.is_empty() {
                    let error = registry_exception(
                        throw_site(704, "CRegistryException::eSection"),
                        "Unnamed registry section: `",
                        str,
                        "'",
                        line,
                    )?;
                    return Ok(done(entries, entry_lines, error));
                }
                if !is_name(name) {
                    let error = registry_exception(
                        throw_site(708, "CRegistryException::eSection"),
                        "Invalid registry section name: `",
                        str,
                        "'",
                        line,
                    )?;
                    return Ok(done(entries, entry_lines, error));
                }
                section = String::from_utf8_lossy(name).into_owned();
            }
            _ => {
                let Some(equals) = str.iter().position(|&c| c == b'=') else {
                    let error = registry_exception(
                        throw_site(722, "CRegistryException::eEntry"),
                        "Invalid registry entry format: '",
                        str,
                        "'",
                        line,
                    )?;
                    return Ok(done(entries, entry_lines, error));
                };
                let name = truncate_spaces(&str[..equals]);
                if !is_name(name) {
                    let error = registry_exception(
                        throw_site(728, "CRegistryException::eEntry"),
                        "Invalid registry entry name: '",
                        str,
                        "'",
                        line,
                    )?;
                    return Ok(done(entries, entry_lines, error));
                }
                // The value and the text of the entry are the bytes of its line until a
                // continuation line joins them.
                let mut value = Cow::Borrowed(truncate_spaces(&str[equals + 1..]));
                let mut text = Cow::Borrowed(str);
                while backslashed(&value, value.len()) {
                    let Some(cont) = lines.next_line() else {
                        break;
                    };
                    line += 1;
                    let value = value.to_mut();
                    let last = value.len() - 1;
                    value[last] = b'\n';
                    value.extend_from_slice(truncate_spaces(cont));
                    let text = text.to_mut();
                    text.push(b'n');
                    text.extend_from_slice(cont);
                }
                let mut beg = 0;
                let mut end = value.len();
                let mut pos = value.iter().position(|&c| c == b'"');
                while let Some(at) = pos.filter(|&at| at < end) {
                    if backslashed(&value, at) {
                    } else if at == beg {
                        beg += 1;
                    } else if at == end - 1 {
                        end -= 1;
                    } else {
                        let error = registry_exception(
                            throw_site(767, "CRegistryException::eValue"),
                            "Single(unescaped) '\"' in the middle of registry value: '",
                            &text,
                            "'",
                            line,
                        )?;
                        return Ok(done(entries, entry_lines, error));
                    }
                    pos = value[at + 1..]
                        .iter()
                        .position(|&c| c == b'"')
                        .map(|next| at + 1 + next);
                }
                let Ok(value) = parse_escapes(&value[beg..end]) else {
                    let error = registry_exception(
                        throw_site(777, "CRegistryException::eValue"),
                        "Badly placed '\\' in the registry value: '",
                        &text,
                        "'",
                        line,
                    )?;
                    return Ok(done(entries, entry_lines, error));
                };
                if !section.is_empty() {
                    entry_lines.push((entries.len(), line));
                    entries.push(RegistryEntry {
                        section: section.clone(),
                        name: String::from_utf8_lossy(name).into_owned(),
                        value,
                    });
                }
            }
        }
    }
    let repeated = repeated_entries(&entries, &mut entry_lines);
    Ok(RegistryRead {
        entries,
        error: None,
        stream_failed: false,
        repeated,
    })
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:783-799
// NCBI reference (598d8ae6): c++/src/corelib/ncbireg.cpp:983-990
// NCBI's registry keeps its sections and each section's entries in maps that compare names
// without case (`PNocase`); as it sets each entry, `HasEntry` looks the entry up there and finds
// it when its value is not empty. The entries that repeat are found here once all are read: in
// the order of their sections and names without case, then of the file, an entry repeats the
// one before it when both have the same section and name, and that one is the entry that set the
// value it replaces. One sort of the entries, not a search through the entries read so far for
// each entry, which made a large file take the square of its lines, and no copy of a name.
/// The `RepeatedEntry`s of `entries`, in the order of the file, with `lines` the index and the
/// last line of each entry (sorted here).
fn repeated_entries(entries: &[RegistryEntry], lines: &mut [(usize, usize)]) -> Vec<RepeatedEntry> {
    lines
        .sort_unstable_by(|&(a, _), &(b, _)| entry_order(&entries[a], &entries[b]).then(a.cmp(&b)));
    let mut repeated: Vec<(usize, usize)> = lines
        .windows(2)
        .filter(|pair| {
            let (set, again) = (&entries[pair[0].0], &entries[pair[1].0]);
            entry_order(set, again).is_eq()
                && !set.value.is_empty()
                && !(again.section.eq_ignore_ascii_case("NCBI")
                    && again.name.eq_ignore_ascii_case(".Inherits"))
        })
        .map(|pair| pair[1])
        .collect();
    repeated.sort_unstable();
    repeated
        .into_iter()
        .map(|(at, line)| RepeatedEntry {
            section: entries[at].section.clone(),
            name: entries[at].name.clone(),
            line,
        })
        .collect()
}

/// An order of entries in which those of one section and name without case (one entry of NCBI's
/// registry) are together: by name and then section, each by length and then by its bytes
/// without case (names are ASCII). Its lengths decide most pairs at once.
fn entry_order(a: &RegistryEntry, b: &RegistryEntry) -> Ordering {
    #[cfg(test)]
    count_name_comparison();
    let without_case = |a: &str, b: &str| {
        a.len().cmp(&b.len()).then_with(|| {
            a.bytes()
                .map(|c| c.to_ascii_lowercase())
                .cmp(b.bytes().map(|c| c.to_ascii_lowercase()))
        })
    };
    without_case(&a.name, &b.name).then_with(|| without_case(&a.section, &b.section))
}

// Test builds only: the comparisons of an entry's section and name, with another entry's
// (`entry_order`) or with those looked up (`last_value`), on this thread, and the most of them that
// a test allows there. A test sets the most to see that reading a registry compares each entry
// with a bounded number of others; the comparison past it panics, so a search per entry fails at
// once, not after the minutes it takes. (The test for `[NCBI] .Inherits` in `repeated_entries`,
// once per entry at most, is not counted.)
#[cfg(test)]
thread_local! {
    static NAME_COMPARISONS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    static NAME_COMPARISONS_ALLOWED: std::cell::Cell<u64> = const { std::cell::Cell::new(u64::MAX) };
}

/// Test builds only: counts one comparison of an entry's section and name (`NAME_COMPARISONS`).
#[cfg(test)]
fn count_name_comparison() {
    let count = NAME_COMPARISONS.with(|count| {
        count.set(count.get() + 1);
        count.get()
    });
    let allowed = NAME_COMPARISONS_ALLOWED.with(std::cell::Cell::get);
    assert!(
        count <= allowed,
        "{count} comparisons of a section and a name, more than the {allowed} allowed"
    );
}

#[cfg(test)]
#[path = "ncbi_registry_tests.rs"]
mod ncbi_registry_tests;
