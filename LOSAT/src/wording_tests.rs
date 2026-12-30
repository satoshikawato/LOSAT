use super::*;
use std::path::{Path, PathBuf};

/// The samples that `LOSAT/tests/losat_wording.py` checks too: NCBI's text, then LOSAT's.
pub(crate) const SAMPLES: &str = include_str!("../tests/fixtures/wording/samples.tsv");

/// The samples of [`losat_output_bytes`] alone (`LOSAT/tests/losat_wording.py` checks them too).
const OUTPUT_SAMPLES: &str = include_str!("../tests/fixtures/wording/output_samples.tsv");

/// A field of the samples: `\\n` and `\\t` are a line feed and a tab, `\\xNN` the byte NN
/// (below 0x80), `{version}` is the crate's version, `{verlen}` the byte of the length of
/// `LOSAT <version>` and `{at<n>}` the number n + [`IDENT_GROWTH`].
fn unescape(field: &str) -> String {
    let field = field
        .replace("\\n", "\n")
        .replace("\\t", "\t")
        .replace("{version}", env!("CARGO_PKG_VERSION"))
        .replace(
            "{verlen}",
            &char::from(LOSAT_VERSION.len() as u8).to_string(),
        );
    let mut field = field;
    while let Some(at) = field.find("{at") {
        let end = at + field[at..].find('}').expect("{at<n>}");
        let n: usize = field[at + 3..end].parse().expect("{at<n>}");
        field.replace_range(at..=end, &(n + IDENT_GROWTH).to_string());
    }
    let mut out = String::with_capacity(field.len());
    let mut rest = field.as_str();
    while let Some(at) = rest.find("\\x") {
        out.push_str(&rest[..at]);
        let byte = u8::from_str_radix(&rest[at + 2..at + 4], 16).expect("\\xNN");
        out.push(char::from(byte));
        rest = &rest[at + 4..];
    }
    out.push_str(rest);
    out
}

/// The `.rs` files below `dir`.
pub(crate) fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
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
pub(crate) fn code_lines(text: &str) -> Vec<(usize, &str)> {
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

/// The files of `dir` with one of `extensions`, below it (`node_modules` and build outputs
/// left out).
fn files(dir: &Path, extensions: &[&str], out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for entry in entries {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if path.is_dir() {
            if !matches!(
                name.as_str(),
                "node_modules" | "dist" | "target" | "__pycache__"
            ) {
                files(&path, extensions, out);
            }
        } else if path
            .extension()
            .is_some_and(|ext| extensions.iter().any(|e| ext == *e))
        {
            out.push(path);
        }
    }
}

/// Whether `line` names NCBI's exception classes in a tag, `(<class>::<code>)`, as NCBI's
/// reports do: a tag written by hand outside this module (the reports of
/// `ncbi_exception::NcbiException` and its posts pass through [`losat_bytes`]).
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

// NCBI's words in a user-facing string outside this module fail here (lines NW and NW2, the
// Owner's 2026-11-20 and 2026-11-21 instructions): NCBI's user-manual footer, NCBI's
// exception header, the name of NCBI's C++ Toolkit, a hand-written exception tag in the
// engine's Rust code, BLAST+ named as the program that runs (in LOSAT Web's texts, where
// `NCBI BLAST+` names NCBI's), NCBI's version `2.17.0+` stated as the program's (outside
// NCBI's package names `ncbi-blast-2.17.0+-...`) and NCBI's `BLAST ... error:` prefixes.
// Comment lines, test files and test modules are not read; `ncbi_exception.rs` builds NCBI's
// report and maps it (its own test keeps it the one owner of that text).
#[test]
fn ncbi_words_are_written_only_here() {
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut paths = Vec::new();
    for dir in ["LOSAT/src", "web/adapter/src", "python/src"] {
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

/// `text` with each `{db_dir}` token written as the path of `tests/db_search/rps/db_dir_len.txt`
/// characters that it stands for in the frozen rows.
fn expand_db_dir(text: &[u8]) -> Vec<u8> {
    const TOKEN: &[u8] = b"{db_dir}";
    let length: usize = include_str!("../tests/db_search/rps/db_dir_len.txt")
        .trim()
        .parse()
        .unwrap();
    let mut out = Vec::with_capacity(text.len() + length);
    let mut i = 0;
    while i < text.len() {
        if text[i..].starts_with(TOKEN) {
            out.resize(out.len() + length, b'd');
            i += TOKEN.len();
        } else {
            out.push(text[i]);
            i += 1;
        }
    }
    out
}

// `asn_text::visible_string_line` writes each message of the frozen archives as NCBI wrote
// it: the wraps of a message mapped by `losat_output_bytes` are the writer's.
#[test]
fn archive_messages_are_wrapped_again_as_ncbi_wraps_them() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let mut paths = Vec::new();
    files(&fixtures, &["out", "asn", "txt"], &mut paths);
    let mut count = 0;
    for path in paths {
        let data = std::fs::read(&path).unwrap();
        let mut search = 0;
        while let Some(found) = find(&data[search..], ARCHIVE_MESSAGE) {
            let at = search + found;
            let line_start = data[..at]
                .iter()
                .rposition(|&b| b == b'\n')
                .map_or(0, |i| i + 1);
            let quote = at + ARCHIVE_MESSAGE.len() - 1;
            search = quote + 1;
            if !data[line_start..at].iter().all(|&b| b == b' ') {
                continue;
            }
            let Some((value, end)) = asn_string(&data, quote) else {
                continue;
            };
            search = end;
            // A message with a byte outside 0x20..0x7E was not written by an archive writer
            // (NCBI's and LOSAT's write `#` there): a hand-made input of the rpsbproc fixtures
            // (`root/vis_all.asn`), which says nothing of the wraps.
            if !value.iter().all(|b| (b' '..=b'~').contains(b)) {
                continue;
            }
            // A frozen `{db_dir}` stands for a path of the length the rows were frozen with
            // (`db_search_fixtures.py` `inflate_rps`): the wraps of NCBI's bytes are those of
            // the whole path.
            assert_eq!(
                crate::report::serial::asn_text::visible_string_line(
                    &data[line_start..quote],
                    &expand_db_dir(&value)
                ),
                expand_db_dir(&data[line_start..end]),
                "{} byte {at}",
                path.display()
            );
            count += 1;
        }
    }
    assert!(count > 300, "{count} messages");
}

#[test]
fn the_samples_map_to_losats_text() {
    let mut count = 0;
    for line in SAMPLES.lines().filter(|line| !line.starts_with('#')) {
        let (ncbi, losat) = line.split_once('\t').expect("two fields");
        let (ncbi, losat) = (unescape(ncbi), unescape(losat));
        assert_eq!(losat_text(&ncbi), losat, "{ncbi:?}");
        // Mapped text maps to itself.
        assert_eq!(losat_text(&losat), losat, "{losat:?}");
        count += 1;
    }
    assert!(count >= 10, "{count} samples");
}

// `SPrintIdentifier` (exception.cpp:86-118, cited at `serial_identifier`): `_` for `-`, the first
// letter and each one after `.` upper-cased, `::C_` for `.`, and the `.E` rule (the element type of
// a SET OF / SEQUENCE OF member), which the getters of rule S read back.
#[test]
fn serial_identifiers_are_ncbis_cxx_names() {
    assert_eq!(serial_identifier("e-value"), "E_value");
    assert_eq!(serial_identifier("User-field.data"), "User_field::C_Data");
    assert_eq!(serial_identifier("Seq-descr.E"), "Seq_descr::C_E");
    assert_eq!(
        serial_identifier("Blast4-request.body.E"),
        "Blast4_request::C_E_Body"
    );
}

#[test]
fn the_output_samples_map_to_losats_bytes() {
    let mut count = 0;
    for line in OUTPUT_SAMPLES.lines().filter(|line| !line.starts_with('#')) {
        let (ncbi, losat) = line.split_once('\t').expect("two fields");
        // The fields are read as Latin-1 (`\xNN` any byte), as `losat_wording.py` reads them.
        let latin1 = |field: &str| -> Vec<u8> {
            unescape(field)
                .chars()
                .map(|c| u8::try_from(c).expect("a Latin-1 sample"))
                .collect()
        };
        let (ncbi, losat) = (latin1(ncbi), latin1(losat));
        assert_eq!(
            losat_output_bytes(&ncbi).as_ref(),
            losat.as_slice(),
            "{:?}",
            String::from_utf8_lossy(&ncbi)
        );
        count += 1;
    }
    assert!(count >= 7, "{count} samples");
}

#[test]
fn text_without_ncbis_words_is_borrowed() {
    for text in [
        "LOSAT query/options error: No hits are being saved\n",
        "Warning: (1.1) [blastn] x::y\n",
        "ncbi-blast-2.17.0+-x64-linux.tar.gz, NCBI BLAST+ 2.17.0 aborts",
        "",
    ] {
        assert!(matches!(losat_text(text), Cow::Borrowed(_)), "{text:?}");
    }
}

// A collapsed message (an archive's) maps to the collapsed mapping of the message (no sample has
// text after a piece quoted from the input: see the next test).
#[test]
fn the_mapping_of_a_collapsed_message_is_the_collapsed_mapping() {
    let collapse = |text: &str| text.split_whitespace().collect::<Vec<_>>().join(" ");
    for line in SAMPLES.lines().filter(|line| !line.starts_with('#')) {
        let ncbi = unescape(line.split_once('\t').unwrap().0);
        assert_eq!(
            collapse(&losat_text(&collapse(&ncbi))),
            collapse(&losat_text(&ncbi)),
            "{ncbi:?}"
        );
    }
}

// The module doc's exception: a piece quoted from the input runs to the end of its line, which in a
// collapsed message is the message's end, so the text after it there stays as it is.
#[test]
fn a_quoted_piece_runs_to_the_end_of_a_collapsed_message() {
    let own =
        "CFastaReader: Gap mods are ignored because gaps are becoming N's or X's in this case.";
    let lines = format!("Unknown gap-type: x\n{own}");
    assert_eq!(
        losat_text(&lines),
        format!("Unknown gap-type: x\n{}", losat_text(own))
    );
    let collapsed = format!("Unknown gap-type: x {own}");
    assert_eq!(losat_text(&collapsed), collapsed);
}

// A FASTA reader's warning that quotes a gap line's modifier value or name (NCBI BLAST+ 2.17.0's
// windowmasker, makembindex, makeblastdb and search programs on a `>?5` gap line whose gap type,
// linkage evidence or modifier name holds an NCBI class name) keeps the input's bytes, both
// where a post is put in LOSAT's words (`internal_names_bytes`) and in the one mapping
// (`losat_bytes`), also after makembindex's progress text on the same line; the reader's own
// text on another line is still LOSAT's.
#[test]
fn a_gap_modifier_that_a_warning_quotes_stays_as_it_is() {
    for line in [
        &b"Unknown gap-type: CFastaReader: x\n"[..],
        b"Unknown linkage-evidence: CObjectOStream: z",
        b"Unknown gap modifier name(s): CFastaReader: y\n",
        b"creating o.00.idx...Unknown gap-type: CFastaReader: x\n",
    ] {
        let text = String::from_utf8_lossy(line);
        assert_eq!(internal_names_bytes(line).as_ref(), line, "{text:?}");
        assert_eq!(losat_bytes(line).as_ref(), line, "{text:?}");
    }
    let own =
        "CFastaReader: Gap mods are ignored because gaps are becoming N's or X's in this case.\n";
    assert_ne!(losat_text(own), own);
    for (before, after) in [
        ("Unknown gap-type: CFastaReader: x\n", ""),
        ("", "Unknown gap modifier name(s): CFastaReader: y\n"),
    ] {
        let posts = format!("{before}{own}{after}");
        let losat = format!("{before}{}{after}", losat_text(own));
        assert_eq!(internal_names_text(&posts), losat);
        assert_eq!(losat_text(&posts), losat);
    }
}

#[test]
fn empty_message_exception_keeps_code_text() {
    // Full windowmasker stderr (`k_falist_missing.err` / `k_emptyfile.err` / `k_ids_none.err`).
    let ncbi_wm = concat!(
        "computing the genome length\n",
        "Error: (GenCountsException::empty genome) \n",
        "Error: (106.16) Application's execution failed (GenCountsException::empty genome) \n",
    );
    let expected_wm = concat!(
        "computing the genome length\n",
        "Error: empty genome\n",
        "Error: (106.16) Application's execution failed: empty genome\n",
    );
    assert_eq!(losat_text(ncbi_wm), expected_wm);
    assert_eq!(losat_text(expected_wm), expected_wm);

    // Trailing spaces before newline or EOF are trimmed when the message body is empty.
    assert_eq!(
        losat_text("Error: (GenCountsException::empty genome)   \n"),
        "Error: empty genome\n"
    );
    let expected_bare = "Error: empty genome";
    assert_eq!(
        losat_text("Error: (GenCountsException::empty genome)   "),
        expected_bare
    );
    assert_eq!(
        losat_text("Error: (GenCountsException::empty genome)"),
        expected_bare
    );

    // Inline glued empty-message exception, both with trailing space and at EOF.
    let expected_glued = "Error: (106.16) Application's execution failed: empty genome";
    assert_eq!(
        losat_text(
            "Error: (106.16) Application's execution failed (GenCountsException::empty genome) "
        ),
        expected_glued
    );
    assert_eq!(
        losat_text(
            "Error: (106.16) Application's execution failed (GenCountsException::empty genome)"
        ),
        expected_glued
    );

    // `NCBI C++ Exception:` with empty body: with `operator()`, with normal function, without
    // function, glued to text before it, and with a second empty-message link in a chain.
    let expected_empty_line = "Error: empty genome\n";
    assert_eq!(
        losat_text(
            "Error: NCBI C++ Exception:\n    T0 \"f.cpp\", line 266: Error: (GenCountsException::empty genome) ncbi::CWinMaskCountsGenerator::operator()() - \n"
        ),
        expected_empty_line
    );
    assert_eq!(
        losat_text(
            "Error: NCBI C++ Exception:\n    T0 \"f.cpp\", line 10: Error: (Exception::open failed) ncbi::F::g() - \n"
        ),
        "Error: open failed\n"
    );
    assert_eq!(
        losat_text(
            "Error: NCBI C++ Exception:\n    T0 \"f.cpp\", line 10: Error: (GenCountsException::empty genome) \n"
        ),
        expected_empty_line
    );
    // A module without a function (`Module:: - `: `CBlastQuerySourceOM::GetLength` in BLAST+ 2.17.0,
    // probe C of agent E3c, 2026-11-28).
    assert_eq!(
        losat_text(
            "BLAST engine error: NCBI C++ Exception:\n    T0 \"f.cpp\", line 337: Error: (CBlastException::eInvalid) BLAST:: - Could not find length\n\n"
        ),
        "LOSAT engine error: Could not find length\n\n"
    );
    assert_eq!(
        losat_text(
            "Error: prefixNCBI C++ Exception:\n    T0 \"f.cpp\", line 10: Error: (GenCountsException::empty genome) \n"
        ),
        "Error: prefix: empty genome\n"
    );
    assert_eq!(
        losat_text(
            "Error: NCBI C++ Exception:\n    T0 \"a.cpp\", line 1: Error: (GenCountsException::empty genome) \n    T0 \"b.cpp\", line 2: Error: (Exception::open failed) \n"
        ),
        "Error: empty genome\n    open failed\n"
    );

    // Non-empty messages still strip `(<class>::<code>)` cleanly without keeping `<code>`.
    assert_eq!(
        losat_text("Error: (GenCountsException::empty genome) custom detail\n"),
        "Error: custom detail\n"
    );
    assert_eq!(
        losat_text(
            "Error: (106.16) Application's execution failed (GenCountsException::empty genome) custom detail\n"
        ),
        "Error: (106.16) Application's execution failed: custom detail\n"
    );

    // `NcbiException::what()` and `report_default_ex()` keep `empty genome` when constructed with
    // an empty message.
    let exc = crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite {
            file: "src/algo/winmask/win_mask_gen_counts.cpp",
            line: 266,
            kind: "GenCountsException::empty genome",
            function: Some("ncbi::CWinMaskCountsGenerator::operator()"),
        },
        "",
    );
    assert_eq!(String::from_utf8(exc.what()).unwrap(), "empty genome\n");
    assert_eq!(
        String::from_utf8(exc.report_default_ex(106, 16, "Application's execution failed"))
            .unwrap(),
        "Error: empty genome\nError: (106.16) Application's execution failed: empty genome\n"
    );
}

// The guard of the internal names (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12; the Owner's
// 「Q-O3F-TAG：C」, 2026-11-30): NCBI's message texts that name NCBI's C++ Toolkit read in LOSAT's
// words (`INTERNAL_NAMES`). The pull requests of the series (TAG-B..D) held the texts not yet in
// the table in a list that only shrank; TAG-D mapped the last of them, so every frozen message
// that, mapped to LOSAT's words, still names the Toolkit fails the guard
// (`frozen_messages_name_no_internals_of_ncbis_toolkit`).

/// What NCBI's programs write where LOSAT's refuse, or reach only through the network: NCBI's
/// stack trace of an abort, its abort on an NCBI exception that nothing caught, its fatal post,
/// its network reader's posts. A line that holds one is NCBI's alone, all of it.
const NCBI_ONLY: &[&str] = &[
    " ???:0 ",
    "terminate called after throwing an instance of 'ncbi::",
    ": Note[F]: ",
    "[CConn_Streambuf::CConn_Streambuf()]",
    "CReadDispatcher: Exception: failed to send request",
];

/// Classes of one word, whose names the pattern of [`names_internals_at`] does not tell from a
/// word of English (`CTime`, `CBioseq`); the texts of the table that name one.
const SINGLE_WORD_CLASSES: &[&[u8]] = &[b"CTime", b"CBioseq"];

/// The length of the identifier that starts `text`.
fn identifier_len(text: &[u8]) -> usize {
    text.iter()
        .take_while(|&&b| b.is_ascii_alphanumeric() || b == b'_')
        .count()
}

/// Whether a name of NCBI's C++ Toolkit starts at `at` of `text`: a class (`CSeq_align::`,
/// `CBlastQueryVector`), a function (`ncbi::CObject::Throw()`, `x_Finalize`,
/// `s_BlastXMLAddIteration`, `CreateDensegFromStdseg()`), a destructor (`~COStreamBuffer`), a
/// text of the C++ library (`std::`, `basic_ios::`, `vector::reserve`, `this->size()`), an
/// enumerator of NCBI's serial frames (`eFrameClass`), NCBI's exception header or its
/// `[Error in ` tag, the C++ condition of NCBI's check of a database file (`Validation failed: [`).
fn names_internals_at(text: &[u8], at: usize) -> bool {
    let rest = &text[at..];
    if [
        b"[Error in ".as_slice(),
        b"NCBI C++",
        b"std::",
        b"this->",
        b"Validation failed: [",
    ]
    .iter()
    .any(|start| rest.starts_with(start))
        || (rest.starts_with(b"eFrame") && rest.get(6).is_some_and(u8::is_ascii_uppercase))
    {
        return true;
    }
    if at > 0 && (text[at - 1].is_ascii_alphanumeric() || text[at - 1] == b'_') {
        return false;
    }
    let length = identifier_len(rest);
    let (name, after) = rest.split_at(length);
    if SINGLE_WORD_CLASSES.contains(&name) {
        return true;
    }
    // A class's destructor (`~COStreamBuffer`).
    if at > 0
        && text[at - 1] == b'~'
        && name.len() > 2
        && name[0] == b'C'
        && name[1].is_ascii_uppercase()
    {
        return true;
    }
    if name.len() > 2 && name[0] == b'C' && name[1].is_ascii_uppercase() {
        let lower = name[2..]
            .iter()
            .take_while(|b| b.is_ascii_lowercase())
            .count();
        if after.starts_with(b"::") || (lower > 0 && 2 + lower < name.len()) {
            return true;
        }
    }
    if (name.starts_with(b"x_") || name.starts_with(b"s_"))
        && name.len() > 3
        && name[2].is_ascii_uppercase()
    {
        return true;
    }
    // A function of words joined in capitals, called (`CreateDensegFromStdseg()`).
    if after.starts_with(b"()") && name.first().is_some_and(u8::is_ascii_uppercase) {
        let lower = name.iter().position(u8::is_ascii_lowercase);
        if lower.is_some_and(|lower| name[lower..].iter().any(u8::is_ascii_uppercase)) {
            return true;
        }
    }
    let Some(member) = after.strip_prefix(b"::") else {
        return false;
    };
    let member = member.strip_prefix(b"~").unwrap_or(member);
    let function = identifier_len(member);
    name.starts_with(b"basic_")
        || name == b"vector"
        || (function > 0 && member.get(function) == Some(&b'('))
}

/// Whether `text` names NCBI's C++ Toolkit ([`names_internals_at`]).
fn names_internals(text: &[u8]) -> bool {
    (0..text.len()).any(|at| names_internals_at(text, at))
}

#[test]
fn names_internals_finds_the_names_of_ncbis_toolkit() {
    for text in [
        "CSeq_align::GetSeqRange(): Row is empty",
        "Empty CBlastQueryVector",
        "[Error in x_Finalize()] Exception: ",
        "Failed s_BlastXMLAddIteration Q(0/1",
        "basic_ios::clear: iostream error",
        " Frame type= eFrameClass, Object type= Search",
        "ncbi::CObject::ThrowNullPointerException() offset=0x92",
        "CreateDensegFromStdseg(): Inconsistent strands!",
        "~COStreamBuffer: exception while closing ",
        "vector::reserve",
        "basic_string::substr: __pos (which is 9) > this->size() (which is 4)",
        ") > this->size() (which is 4)",
        "Validation failed: [m_Title.size()] at <NCBI's build tree>/seqdbcol.cpp:263",
    ] {
        assert!(names_internals(text.as_bytes()), "{text:?}");
    }
    for text in [
        "NCBI-Sequence::Seq-inst.length",
        "Seq-align",
        "CDS",
        "Bad 'Seq-table location' column",
        "Query_1 x_ray",
        "Query_1(): Seq-align",
        "NC_000001()",
        "Validation failed: a range of bytes read from a database file is empty",
    ] {
        assert!(!names_internals(text.as_bytes()), "{text:?}");
    }
}

#[test]
fn a_refusal_quotes_ncbis_message_in_losats_words_once() {
    // NCBI's message that a refusal quotes (an exception's `GetMsg()`, a posted error): its
    // internal names in LOSAT's words, its other bytes as they are (review R-TAGD-1 M1).
    assert_eq!(
        quoted_ncbi_message(
            b"Frame type= eFrameClass, Object type= PssmWithParameters; basic_ios::clear: iostream error"
        ),
        "In object PssmWithParameters; output stream error"
    );
    assert_eq!(
        quoted_ncbi_message(b"basic_filebuf::xsgetn error reading the file: in/x\xff.smp"),
        "error reading the file: in/x\u{fffd}.smp"
    );
    // A quote already in LOSAT's words, and a quoted input byte, stay as they are: the quote is
    // mapped once, where the refusal takes it.
    for losat in [
        "In object PssmWithParameters; output stream error",
        "Bad char [0x7F] in string at line 3 \u{7f}basic_ios::clear: iostream error",
        "Database name is required.",
    ] {
        assert_eq!(quoted_ncbi_message(losat.as_bytes()), losat);
    }
}

/// The calls that give NCBI's message as NCBI has it: an exception's `GetMsg()`, the text of a
/// database error of NCBI's.
const NCBI_MESSAGE_CALLS: [&str; 3] = [".get_msg()", ".ncbi_message()", ".ncbi_request_message()"];

/// The files whose code takes NCBI's message as text without LOSAT's words
/// (`from_utf8_lossy` of a call of [`NCBI_MESSAGE_CALLS`]), with the number of such calls: the
/// messages that LOSAT drops or writes where NCBI's program writes them (blastdbcmd's number
/// texts) and the `Display` texts of errors, which a refusal that formats one maps where it
/// takes it; none holds a text of the table (review R-TAGD-2 L1, 2026-12-05).
const RAW_NCBI_MESSAGE_QUOTES: &[(&str, usize)] = &[
    ("LOSAT/src/blastdbcmd/args.rs", 1),
    ("LOSAT/src/blastdbcmd/range.rs", 1),
    ("LOSAT/src/report/blast_xml/mod.rs", 1),
    ("LOSAT/src/report/serial/encoder.rs", 1),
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
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut paths = Vec::new();
    for dir in ["LOSAT/src", "web/adapter/src", "python/src"] {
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

// The table is one-to-one and LOSAT's side names nothing of NCBI's Toolkit: no LOSAT text holds
// an NCBI text or another LOSAT text, so `ncbi_hash_form` reads LOSAT's back; each NCBI text
// maps to LOSAT's, and LOSAT's to itself.
#[test]
fn internal_names_are_one_to_one_and_losats_words() {
    let pairs: Vec<&(&str, &str)> = INTERNAL_NAMES.iter().flat_map(|s| s.iter()).collect();
    assert!(pairs.len() >= 17, "{} entries", pairs.len());
    for (k, (ncbi, losat)) in pairs.iter().enumerate() {
        assert!(names_internals(ncbi.as_bytes()), "{ncbi:?}");
        assert!(!names_internals(losat.as_bytes()), "{losat:?}");
        assert_eq!(losat_text(ncbi), *losat, "{ncbi:?}");
        assert_eq!(losat_text(losat), *losat, "{losat:?}");
        assert_eq!(internal_names_text(ncbi), *losat, "{ncbi:?}");
        assert_eq!(internal_names_text(losat), *losat, "{losat:?}");
        for (j, (other_ncbi, other_losat)) in pairs.iter().enumerate() {
            assert!(
                !losat.contains(other_ncbi),
                "{losat:?} holds {other_ncbi:?}"
            );
            if j != k {
                assert!(
                    !losat.contains(other_losat),
                    "{losat:?} holds {other_losat:?}"
                );
            }
            // The first entry whose NCBI text starts the text is the one that maps it
            // (`internal_name`), so an NCBI text that starts a later one would hide it
            // (`Frame type= eFrameClass` comes after `Frame type= eFrameClassMember`).
            if j < k {
                assert!(
                    !ncbi.starts_with(other_ncbi),
                    "{other_ncbi:?} hides {ncbi:?}"
                );
            }
        }
    }
}

// `internal_names_bytes` copies a run of bytes that no rule reads at once: its text is the one of
// the rules asked at every byte, for each NCBI text of the table, a serial getter, a byte's post
// and a gap modifier's warning, whole and cut short, alone and between bytes that start a rule
// and bytes that do not.
#[test]
fn internal_names_are_replaced_as_by_the_rules_at_every_byte() {
    fn at_every_byte(text: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        let mut i = 0;
        while i < text.len() {
            let rest = &text[i..];
            if let Some(kept) = kept_piece(&out, rest) {
                out.extend_from_slice(&rest[..kept]);
                i += kept;
            } else if let Some((ncbi, losat)) = internal_name(rest) {
                out.extend_from_slice(losat.as_bytes());
                i += ncbi.len();
            } else if let Some((ncbi, losat)) = serial_getter(rest) {
                out.extend_from_slice(&losat);
                i += ncbi;
            } else {
                out.push(rest[0]);
                i += 1;
            }
        }
        out
    }
    let getter = "CUser_field::C_Data::GetStr(): Invalid choice selection: \
                  NCBI-General::User-field.data.int";
    let quoted = "Bad char [0x1] in string at byte 20 \u{1}CFastaReader: x";
    let modifier = "Unknown gap-type: CFastaReader: x";
    assert_ne!(internal_names_text(getter), getter);
    assert_eq!(internal_names_text(quoted), quoted);
    assert_eq!(internal_names_text(modifier), modifier);
    let mut pieces = vec![getter, quoted, modifier];
    pieces.extend(INTERNAL_NAMES.iter().flat_map(|s| s.iter()).map(|e| e.0));
    for piece in pieces {
        let piece = piece.as_bytes();
        for before in ["", "x", " ", "\n", "B", "C", "U", "Warning: a query BCU "] {
            for after in ["", "x", "\n", "C", " Bad CUB text\nCFastaReader: y"] {
                for cut in [&piece[..1], &piece[..piece.len() - 1], piece, &piece[1..]] {
                    let text = [before.as_bytes(), cut, after.as_bytes()].concat();
                    let losat = at_every_byte(&text);
                    let got = internal_names_bytes(&text);
                    assert_eq!(got, losat, "{:?}", String::from_utf8_lossy(&text));
                    assert_eq!(matches!(got, Cow::Borrowed(_)), losat == text);
                }
            }
        }
    }
}

// `internal_name` (the entries of the text's first two bytes, `INTERNAL_NAMES_BY_PAIR`) finds
// the entry that the first match over the whole table in its order finds: on each cut of each
// NCBI text, each NCBI text with bytes after it or with another NCBI text after it, and at each
// byte of a post line and of those texts.
#[test]
fn internal_name_is_the_tables_first_match() {
    let pairs: Vec<&(&str, &str)> = INTERNAL_NAMES.iter().flat_map(|s| s.iter()).collect();
    assert_eq!(INTERNAL_NAMES_BY_PAIR.len(), pairs.len());
    // Each entry once (the list is as long as the table and rises strictly), by its two bytes
    // and, within a pair, in the table's order.
    assert!(INTERNAL_NAMES_BY_PAIR.iter().all(|&(pair, s, k)| {
        let ncbi = INTERNAL_NAMES[usize::from(s)][usize::from(k)].0;
        pair.to_be_bytes() == ncbi.as_bytes()[..2]
    }));
    assert!(INTERNAL_NAMES_BY_PAIR.windows(2).all(|w| w[0] < w[1]));
    let first_match = |text: &[u8]| {
        pairs
            .iter()
            .copied()
            .find(|(ncbi, _)| text.starts_with(ncbi.as_bytes()))
    };
    let mut every_byte: Vec<Vec<u8>> = vec![
        b"Error: (803.7) [blastp] Blast-def-line-set.E.title\nBad char [0xE9] in string at byte 20\n"
            .to_vec(),
    ];
    let mut first_byte: Vec<Vec<u8>> = vec![Vec::new(), b"x".to_vec()];
    for (ncbi, losat) in &pairs {
        let ncbi = ncbi.as_bytes();
        first_byte.extend((0..ncbi.len()).map(|cut| ncbi[..cut].to_vec()));
        first_byte.extend(
            pairs
                .iter()
                .map(|(other, _)| [ncbi, other.as_bytes()].concat()),
        );
        every_byte.push([&b"a "[..], ncbi, b" after"].concat());
        every_byte.push(losat.as_bytes().to_vec());
    }
    for text in &first_byte {
        let text = text.as_slice();
        assert_eq!(internal_name(text), first_match(text), "{text:?}");
    }
    for text in &every_byte {
        for at in 0..text.len() {
            let rest = &text[at..];
            assert_eq!(internal_name(rest), first_match(rest), "{rest:?}");
        }
    }
}

// On every pair of first bytes, with nothing after it, one byte after it or the bytes after the
// first two of each NCBI text of the table, `internal_name` finds the entry that the plain scan
// of every entry in the table's order finds.
#[test]
fn internal_name_is_the_plain_scan_on_every_byte_pair() {
    let entries: Vec<&(&str, &str)> = INTERNAL_NAMES.iter().flat_map(|s| s.iter()).collect();
    let mut tails: Vec<&[u8]> = vec![b"", b"x"];
    tails.extend(entries.iter().map(|(ncbi, _)| &ncbi.as_bytes()[2..]));
    tails.sort_unstable();
    tails.dedup();
    let mut text = Vec::new();
    let mut found = 0;
    for pair in 0..=u16::MAX {
        for tail in &tails {
            text.clear();
            text.extend_from_slice(&pair.to_be_bytes());
            text.extend_from_slice(tail);
            let plain = entries
                .iter()
                .copied()
                .find(|(ncbi, _)| text.starts_with(ncbi.as_bytes()));
            assert_eq!(internal_name(&text), plain, "{text:?}");
            found += usize::from(plain.is_some());
        }
    }
    // Each NCBI text is one of the texts, and the texts of the table differ from one another.
    assert!(found >= entries.len(), "{found} texts found");
}

/// A kind of frozen file whose messages the guard reads.
enum Freeze {
    /// A standard error (`*.err`, `*.stderr`, a name with `stderr`, a file without an extension
    /// whose first line is a post), an exception's report (`*.exception`) or a log (`*.log`, a
    /// file of `-logfile`): every line.
    Stream,
    /// A standard output (`*.stdout`, another file without an extension) or a merged stream
    /// (`*.merged`): the lines of NCBI's messages ([`message_line`]); the others are the report's.
    Output,
    /// An archive or a report (`*.out`, `*.asn`, `*.xml`): its message strings
    /// ([`archive_messages`]).
    Archive,
    /// A manifest (`*.tsv`) or another text freeze (`*.txt`): the standard outputs and errors of
    /// NCBI's runs that it holds, as hex or as text ([`manifest_streams`]).
    Manifest,
}

/// The files of `dir` below it that hold NCBI's messages, with their kinds.
fn message_freezes(dir: &Path, out: &mut Vec<(PathBuf, Freeze)>) {
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if path.is_dir() {
            message_freezes(&path, out);
        } else if [".err", ".stderr", ".exception", ".log"]
            .iter()
            .any(|suffix| name.ends_with(suffix))
            || name.contains("stderr")
        {
            out.push((path, Freeze::Stream));
        } else if name.ends_with(".stdout") || name.ends_with(".merged") {
            out.push((path, Freeze::Output));
        } else if name.ends_with(".out") || name.ends_with(".asn") || name.ends_with(".xml") {
            out.push((path, Freeze::Archive));
        } else if name.ends_with(".tsv") || name.ends_with(".txt") {
            out.push((path, Freeze::Manifest));
        } else if !name.contains('.') {
            // A file without an extension (the bytes of NCBI's runs that a manifest names by
            // their hash, `strategy/import/bytes/`; the others are inputs, such as time zone
            // files and archives, whose lines name no message): judged by its shape, a standard
            // error where its first line is a post, else a standard output (review R-TAGD-1 L3).
            let frozen = std::fs::read(&path).unwrap();
            let first = frozen.split(|&b| b == b'\n').next().unwrap_or_default();
            let kind = if message_line(&losat_output_bytes(first)) {
                Freeze::Stream
            } else {
                Freeze::Output
            };
            out.push((path, kind));
        }
    }
}

/// The standard streams of NCBI's runs that `manifest` holds, decoded: the columns whose names end
/// in `_hex` (`stderr_hex`, `ncbi_stdout_hex`: a stream as hex), one per row and column; the
/// columns `stdout` and `stderr` and those of NCBI's error message (`error`, `blastp_error`) as
/// text, which escapes `\\`, `\n` and `\t`, with `\e` for an empty one (a value
/// `sha256:<hash>` is the hash of a stream and is left out); and, where the header (the first
/// line that is no comment) names no such column or there is no header row, each field that
/// holds an escaped line end (`\n`: a stream that ends a line, as NCBI's messages do), as text,
/// the first row's too: the other fields are the cases' data (names, command lines, counts,
/// definition lines).
fn manifest_streams(manifest: &[u8]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let lines = || {
        manifest
            .split(|&b| b == b'\n')
            .filter(|row| !row.is_empty() && !row.starts_with(b"#"))
    };
    let mut rows = lines();
    let Some(header) = rows.next() else {
        return (Vec::new(), Vec::new(), Vec::new());
    };
    let names: Vec<&[u8]> = header.split(|&b| b == b'\t').collect();
    let columns = |stream: fn(&[u8]) -> bool| -> Vec<usize> {
        (0..names.len()).filter(|&k| stream(names[k])).collect()
    };
    let hex_columns = columns(|name| name.ends_with(b"_hex"));
    let text_columns = columns(|name| {
        matches!(name, b"stdout" | b"stderr" | b"error") || name.ends_with(b"_error")
    });
    let (mut hex_streams, mut text_streams) = (Vec::new(), Vec::new());
    if hex_columns.is_empty() && text_columns.is_empty() {
        let line_ends = lines()
            .flat_map(|row| row.split(|&b| b == b'\t'))
            .filter(|field| contains(field, b"\\n") && !field.starts_with(b"sha256:"))
            .map(stream_text)
            .collect();
        return (hex_streams, text_streams, line_ends);
    }
    for row in rows {
        let fields: Vec<&[u8]> = row.split(|&b| b == b'\t').collect();
        let field = |k: usize| fields.get(k).copied().unwrap_or_default();
        for hex in hex_columns.iter().map(|&k| field(k)) {
            assert!(
                hex.len() % 2 == 0 && hex.iter().all(u8::is_ascii_hexdigit),
                "a field of a column `*_hex` holds hex: {}",
                String::from_utf8_lossy(hex)
            );
            let digit = |b: u8| (b as char).to_digit(16).unwrap() as u8;
            hex_streams.push(
                hex.chunks(2)
                    .map(|pair| digit(pair[0]) * 16 + digit(pair[1]))
                    .collect(),
            );
        }
        for text in text_columns.iter().map(|&k| field(k)) {
            if !text.starts_with(b"sha256:") {
                text_streams.push(stream_text(text));
            }
        }
    }
    (hex_streams, text_streams, Vec::new())
}

/// The stream of a manifest's field as text: `\\`, `\n` and `\t` escaped, `\e` an empty one.
fn stream_text(text: &[u8]) -> Vec<u8> {
    let mut stream = Vec::with_capacity(text.len());
    let mut k = 0;
    while k < text.len() && text != b"\\e" {
        let escaped = match (text[k], text.get(k + 1)) {
            (b'\\', Some(b'n')) => Some(b'\n'),
            (b'\\', Some(b't')) => Some(b'\t'),
            (b'\\', Some(b'\\')) => Some(b'\\'),
            _ => None,
        };
        stream.push(escaped.unwrap_or(text[k]));
        k += if escaped.is_some() { 2 } else { 1 };
    }
    stream
}

#[test]
fn manifest_streams_are_the_stream_columns_decoded() {
    let manifest = b"# note\ncase\trc\tstderr_hex\nt1\t1\t4572726f720a\nt2\t0\t\n";
    assert_eq!(
        manifest_streams(manifest),
        (
            vec![b"Error\n".to_vec(), Vec::new()],
            Vec::new(),
            Vec::new()
        )
    );
    let manifest = b"id\tstdout\tstderr\tstderr_sha256\n\
                     a\t\\e\tE: x\\n\\ty\\\\n\\q\tsha256:00\n\
                     b\tsha256:0123\tok\t\n";
    assert_eq!(
        manifest_streams(manifest),
        (
            Vec::new(),
            vec![Vec::new(), b"E: x\n\ty\\n\\q".to_vec(), b"ok".to_vec()],
            Vec::new()
        )
    );
    let manifest = b"id\terror\tstatus\tblastp_error\terrors\na\tNo db\t2\t\\e\tx\n";
    assert_eq!(
        manifest_streams(manifest),
        (Vec::new(), vec![b"No db".to_vec(), Vec::new()], Vec::new())
    );
    // No column of streams: the fields that hold an escaped line end, the first row's too.
    assert_eq!(
        manifest_streams(b"# note\ncase\tstderr_sha256\nt1\tsha256:00\tE: x\\ny\n"),
        (Vec::new(), Vec::new(), vec![b"E: x\ny".to_vec()])
    );
    assert_eq!(
        manifest_streams(b"std\t0\tError: a\\n\na b\t1\tsha256:\\n\n"),
        (Vec::new(), Vec::new(), vec![b"Error: a\n".to_vec()])
    );
}

/// The message strings of an archive: those of a text archive's `message "` (a doubled `"` is
/// one; a line end inside is the archive's wrap) and of XML's `<Blast4-error_message>`.
fn archive_messages(archive: &[u8]) -> Vec<Vec<u8>> {
    let mut messages = Vec::new();
    let mut rest = archive;
    while let Some(at) = find(rest, ARCHIVE_MESSAGE) {
        rest = &rest[at + ARCHIVE_MESSAGE.len()..];
        let mut message = Vec::new();
        let mut i = 0;
        while i < rest.len() && !(rest[i] == b'"' && rest.get(i + 1) != Some(&b'"')) {
            if rest[i] != b'\n' {
                message.push(rest[i]);
            }
            i += if rest[i] == b'"' { 2 } else { 1 };
        }
        rest = &rest[i..];
        messages.push(message);
    }
    let mut rest = archive;
    while let Some(at) = find(rest, XML_MESSAGE_START) {
        rest = &rest[at + XML_MESSAGE_START.len()..];
        let end = find(rest, XML_MESSAGE_END).unwrap_or(rest.len());
        messages.push(rest[..end].to_vec());
        rest = &rest[end..];
    }
    messages
}

#[test]
fn archive_messages_are_the_strings_of_message() {
    let archive = b"  message \"Error: a \"\"b\"\" c\nd\" },\n<Blast4-error_message>x y</Blast4-error_message>";
    assert_eq!(
        archive_messages(archive),
        [b"Error: a \"b\" cd".to_vec(), b"x y".to_vec()]
    );
}

/// Whether `line` of a standard output or a merged stream, in LOSAT's words (`losat_output_bytes`),
/// is a post: a line that names an error or a warning (`Error: `, `Warning: `, `LOSAT query/options
/// error: `), that starts as a post without a severity does, with a name and `: ` or `::` (a
/// reader's warning `FASTA-Reader: `, `Critical: `, `CSeqDBColumn::`), or that starts with LOSAT's
/// text for an NCBI text of `INTERNAL_NAMES` (the head of a post that names an NCBI class, such
/// as the reader's `FASTA input: ` for NCBI's `CFastaReader: `). The report's lines (an archive's
/// strings, such as the type `CFastaReader` of NCBI's user object, after spaces; sequence letters
/// in lower and upper case) are not.
fn message_line(line: &[u8]) -> bool {
    let name = line
        .iter()
        .take_while(|&&b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
        .count();
    let post = line
        .first()
        .is_some_and(|&b| b.is_ascii_alphabetic() || b == b'_')
        && (line[name..].starts_with(b": ") || line[name..].starts_with(b"::"));
    post || [
        b"Error: ".as_slice(),
        b"error: ",
        b"Warning: ",
        b"warning: ",
    ]
    .iter()
    .any(|severity| contains(line, severity))
        || INTERNAL_NAMES
            .iter()
            .flat_map(|family| family.iter())
            .any(|(_, losat)| line.starts_with(losat.as_bytes()))
}

#[test]
fn message_lines_are_the_posts() {
    // Lines in LOSAT's words, as the guard reads them.
    assert!(message_line(
        b"Error: (802.5) [blastn] Output stream: error at byte 884"
    ));
    assert!(message_line(
        b"LOSAT query/options error: FASTA input: Near line 4"
    ));
    assert!(message_line(b"Warning: [blastp] Title ends"));
    // Posts without a severity: the reader's warnings and a `Critical: ` post.
    assert!(message_line(
        b"FASTA-Reader: Title is very long: 1001 characters (max is 1000)"
    ));
    // The same warning in LOSAT's words (`windowmasker/ncbi/r_gap_fasta_ps.merged`): the head
    // that the table maps, with a space in it.
    assert!(message_line(
        b"FASTA input: Gap mods are ignored because gaps are becoming N's or X's in this case."
    ));
    assert!(message_line(
        b"Critical: (CBlastException::eCoreBlastError) x"
    ));
    assert!(message_line(b"CSeqDBColumn::x"));
    assert!(!message_line(b"Query  1  ACGTACGT  8"));
    assert!(!message_line(b"-FASTA-Reader: x"));
    assert!(!message_line(b"              type str \"CFastaReader\","));
    assert!(!message_line(b"CGcagtaGGGGAatgttCTCTCtacccTCGG"));
    assert!(!message_line(
        b"pub losat::api::Error::Argv(alloc::vec::Vec<u8>)"
    ));
}

// Every frozen message of NCBI's (a standard error, an exception's report, a log, the messages of
// a standard output or a merged stream, an archive's message strings, the standard streams that a
// manifest or another text freeze holds as hex or as text), in
// LOSAT's words (`losat_output_bytes`, as every comparison maps it), names nothing of NCBI's C++
// Toolkit but in the lines that NCBI's programs alone write (`NCBI_ONLY`): a new message of
// NCBI's that names its Toolkit fails here
// until the table holds LOSAT's words for it. That every writer applies the table is what the
// rows of each program show (their comparisons map the freeze).
#[test]
fn frozen_messages_name_no_internals_of_ncbis_toolkit() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let mut freezes = Vec::new();
    message_freezes(&tests, &mut freezes);
    let streams = freezes
        .iter()
        .filter(|(_, kind)| matches!(kind, Freeze::Stream))
        .count();
    assert!(
        streams > 1000,
        "{streams} frozen standard errors, exceptions and logs"
    );
    let outputs = freezes
        .iter()
        .filter(|(_, kind)| matches!(kind, Freeze::Output))
        .count();
    assert!(
        outputs > 1000,
        "{outputs} frozen standard outputs and merged streams"
    );
    let mut offenders = Vec::new();
    let (mut hex_manifests, mut text_manifests, mut line_end_manifests) = (0, 0, 0);
    for (path, kind) in freezes {
        let frozen = std::fs::read(&path).unwrap();
        // The table's own samples hold NCBI's texts beside LOSAT's and texts made up to show what
        // stays NCBI's; they are no run of NCBI's.
        if frozen == SAMPLES.as_bytes() || frozen == OUTPUT_SAMPLES.as_bytes() {
            continue;
        }
        let output = matches!(kind, Freeze::Output);
        let messages = match kind {
            Freeze::Stream | Freeze::Output if names_internals(&frozen) => {
                vec![losat_output_bytes(&frozen).into_owned()]
            }
            Freeze::Archive if contains(&frozen, b"message") => {
                archive_messages(&losat_output_bytes(&frozen))
            }
            Freeze::Manifest => {
                let (hex, text, line_ends) = manifest_streams(&frozen);
                hex_manifests += usize::from(!hex.is_empty());
                line_end_manifests += usize::from(!line_ends.is_empty());
                // A manifest whose text columns hold NCBI's words (lines, sentences), not the
                // names of the ways a run's stream is taken (`pipe`, `merged`).
                text_manifests += usize::from(
                    text.iter()
                        .any(|stream| stream.contains(&b'\n') || stream.contains(&b' ')),
                );
                hex.iter()
                    .chain(&text)
                    .chain(&line_ends)
                    .filter(|stream| names_internals(stream))
                    .map(|stream| losat_output_bytes(stream).into_owned())
                    .collect()
            }
            _ => continue,
        };
        for line in messages.iter().flat_map(|text| text.split(|&b| b == b'\n')) {
            // A line of binary data (a binary archive's, whose strings hold the type of NCBI's
            // user object `CFastaReader`) is no message, nor is a line of the report in a
            // standard output or a merged stream.
            if line.contains(&0)
                || (output && !message_line(line))
                || NCBI_ONLY
                    .iter()
                    .any(|entry| contains(line, entry.as_bytes()))
            {
                continue;
            }
            if names_internals(line) {
                let relative = path.strip_prefix(&tests).unwrap().display().to_string();
                offenders.push(format!("{relative}: {}", String::from_utf8_lossy(line)));
            }
        }
    }
    assert!(
        hex_manifests >= 2,
        "{hex_manifests} manifests with columns `*_hex`"
    );
    assert!(
        line_end_manifests >= 3,
        "{line_end_manifests} manifests without columns of streams whose fields hold NCBI's lines"
    );
    assert!(
        text_manifests >= 5,
        "{text_manifests} manifests with NCBI's words in columns `stdout`, `stderr` and `*error`"
    );
    assert!(
        offenders.is_empty(),
        "NCBI's message names NCBI's C++ Toolkit: give LOSAT's words in wording::INTERNAL_NAMES \
         (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12):\n{}",
        offenders.join("\n")
    );
}

// LOSAT's own refusals of a punctuation-only title (the sites that previously named NCBI's
// `x_CleanAndCompress`) are rendered from their live producers and checked by the same
// `names_internals` predicate as `frozen_messages_name_no_internals_of_ncbis_toolkit`. None of
// them has a frozen `.err` file, so this test pins them directly without scanning comments.
#[test]
fn punctuation_title_refusals_name_no_internals_of_ncbis_toolkit() {
    use std::sync::Arc;

    use crate::algorithm::blastp::blast_engine::check_shown_subject_titles;
    use crate::algorithm::common::database::{
        check_shown_parsed_subject, check_shown_protein_title, tabular_subject_id,
    };
    use crate::blast_formatter::check_bioseq_record_title;
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::record::FastaRecord;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::{check_pairwise_records, ParsedSubject};
    use crate::report::defline::{database_subject_id, BioseqFacts, SourceTaxname};
    use crate::report::serial::asn_types::table::member;
    use crate::report::serial::asn_types::Value;
    use crate::report::tax_report::{generated_title as tax_generated_title, TaxTitle};
    use crate::seqdb::Oid;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ObjectId, ParsedSeqId, TextseqId};
    use crate::writedb::asn_defline::{
        generate_asn_bioseq_title, no_ref_chain, BioseqShape, TitleBioseq, TitleFlags,
    };
    use crate::writedb::WriteDbError;

    let punct = b", ,";
    let gb_id = ParsedSeqId::Genbank(TextseqId {
        name: None,
        accession: Some(b"AF000050".to_vec()),
        release: None,
        version: Some(1),
    });
    let subject_local = ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()));
    let make_parsed = |id: ParsedSeqId| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(punct.to_vec()),
                ids: vec![id],
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
    };

    let mut rendered: Vec<(&str, String)> = Vec::new();
    rendered.push((
        "report::defline::database_subject_id",
        database_subject_id(punct, &BioseqFacts::default(), true)
            .unwrap_err()
            .to_string(),
    ));
    rendered.push((
        "algorithm::common::database::tabular_subject_id",
        tabular_subject_id(
            punct,
            &SourceTaxname::default(),
            Oid::of_unrestricted(4),
            true,
            "BLASTP",
        )
        .unwrap_err()
        .to_string(),
    ));
    rendered.push((
        "report::db_subject::ParsedSubject::tabular_ids",
        make_parsed(subject_local)
            .tabular_ids(true)
            .unwrap_err()
            .to_string(),
    ));
    let tax_reason = match tax_generated_title(punct, true, &BioseqFacts::default()) {
        TaxTitle::Refused { reason, .. } => reason,
        other => panic!("expected TaxTitle::Refused, got {other:?}"),
    };
    rendered.push(("report::tax_report::generated_title", tax_reason));
    let record = FastaRecord::new("Subject_1", punct, b"ACDEFGHIK");
    rendered.push((
        "algorithm::blastp::blast_engine::check_shown_subject_titles",
        check_shown_subject_titles([0], &[record])
            .unwrap_err()
            .to_string(),
    ));
    let parsed_db = make_parsed(gb_id.clone());
    rendered.push((
        "algorithm::common::database::check_shown_parsed_subject",
        check_shown_parsed_subject(
            &parsed_db,
            true,
            false,
            || Oid::of_unrestricted(4),
            "BLASTP",
        )
        .unwrap_err()
        .to_string(),
    ));
    rendered.push((
        "algorithm::common::database::check_shown_protein_title",
        check_shown_protein_title(punct, || Oid::of_unrestricted(4), "BLASTP")
            .unwrap_err()
            .to_string(),
    ));
    let believed = BelievedIds::new(vec![gb_id.clone()], SeqLocStrand::Unknown);
    let parsed_record = Arc::new(ParsedSubject::of_record(&believed, punct));
    rendered.push((
        "report::db_subject::check_pairwise_records",
        check_pairwise_records(&[Some(parsed_record)], true, "BLASTP")
            .unwrap_err()
            .to_string(),
    ));
    rendered.push((
        "blast_formatter::pairwise::check_bioseq_record_title",
        check_bioseq_record_title(
            &crate::report::defline::BioseqTitles::new(
                crate::report::defline::generate_defline(punct, true, false),
                crate::report::defline::generate_defline(punct, true, true),
            ),
            true,
        )
        .unwrap_err()
        .to_string(),
    ));
    let descr = [Value::Choice(
        u16::try_from(member::seqdesc::TITLE.index()).unwrap(),
        Box::new(Value::Str(punct.to_vec())),
    )];
    let inst = Value::Sequence(Vec::new());
    let mut noop_warn = |_: &[u8]| {};
    let asn_msg = match generate_asn_bioseq_title(
        0,
        &TitleBioseq {
            ids: &[gb_id],
            bio_descr: &descr,
            ancestors: &[],
            inst: &inst,
            shape: BioseqShape {
                is_aa: true,
                is_na: false,
                repr: 2,
                length: 10,
            },
            refs: &no_ref_chain,
            flags: TitleFlags::default(),
        },
        None,
        &mut noop_warn,
    ) {
        Err(WriteDbError::Unsupported(message)) => message,
        other => panic!("expected WriteDbError::Unsupported, got {other:?}"),
    };
    rendered.push(("writedb::asn_defline::generate_asn_bioseq_title", asn_msg));

    let offenders: Vec<String> = rendered
        .iter()
        .filter(|(_, message)| names_internals(message.as_bytes()))
        .map(|(site, message)| format!("{site}: {message}"))
        .collect();
    assert!(
        offenders.is_empty(),
        "LOSAT refusal names NCBI's C++ Toolkit (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES \
         exception 12):\n{}",
        offenders.join("\n")
    );
}
