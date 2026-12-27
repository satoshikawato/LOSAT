//! Caps the length of LOSAT's longest functions. Every function of `LOSAT/src` outside test code is
//! measured from the line of its `fn` keyword to the line of its closing brace; none may be longer
//! than `LIMIT` lines but those listed in `CAPS`, and those may not grow past their caps. A pull
//! request into dev has less room (`MARGIN`): `check_function_size.py` runs the ignored test of it.
//!
//! The source is read as text. Comments, string literals (plain, byte, C, raw) and character and
//! byte literals are blanked first, newlines kept, so their braces do not count; a lifetime or a
//! label (`'a`) is not a literal. Then each `fn` item's parameter list and body braces are matched;
//! a declaration without a body has no length. Closures and nested functions count in the function
//! around them, and a nested function is also measured on its own. Test code is left out:
//! `#[cfg(test)]` modules, the files they declare and the files those declare (found as rustc finds
//! them), files under a `tests` directory or with `#![cfg(test)]`, and items with `#[test]` or a
//! `#[cfg(..)]` that holds only under `test` (not `not(test)` or `any(..)` with a part that does not
//! need `test`). These are the rules, the counts and the blind spots of line SW's audit scanner
//! (`rust_fns.py`, outside the repository): a function made by a macro (`fn $name`), with a
//! non-ASCII name or with a brace in its signature (`-> [u8; { N }]`) is not measured, and a test
//! attribute on a macro call with a path (`crate::m! { .. }`) covers the code up to the next `;`.
//! `exit_reports.rs` reads the source with the same helpers (`read_rust_files`, `mask`, `closers`,
//! `fn_item`, `ident`, `literal_end`, `word_before`).
//!
//! No NCBI counterpart: the test reads LOSAT's own source; NCBI BLAST+ has no such check.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

/// The functions over 1,000 lines, capped as the Owner decided on 2026-11-17 (answer a to line
/// SW's question Q12; row 2026-11-17 of docs/decisions/OWNER_DECISIONS.md): these functions may
/// not grow past their caps, and no other function may pass 1,000 lines. A row is (path below
/// `LOSAT/src`, function name, cap in lines). Until 2026-12-26 a cap was the function's length when
/// it was last set; a number set since then, lower or higher, is `MARGIN` above that length, which
/// leaves the function no room in a pull request and dev the margin. Line SW's pull requests lower a
/// cap when they shorten its function. When the test fails, move the new code into a function of its
/// own (the preferred way), or, when the growth is intended, raise that function's number here in
/// the same pull request. A new function over 1,000 lines is split, or gets a row here with a
/// comment that gives the reason. A cap holds only the longest function of that name in that file;
/// any other function of the same name is held at the limit.
#[rustfmt::skip]
const CAPS: &[(&str, &str, usize)] = &[
    ("algorithm/blastn/blast_engine/run.rs", "run_in_pool", 1499),
    ("algorithm/tblastn/tblastn_app.rs", "search", 1453),
    ("algorithm/tblastx/sum_stats_linking/linking.rs", "link_hsp_group_ncbi", 1263),
];

/// The most lines a function without a row in `CAPS` may have.
const LIMIT: usize = 1000;

/// A pull request into dev may not lengthen a function that is then less than this many lines below
/// its bound (`LIMIT`, or its cap), nor add one there. Pull requests are not tested together before
/// they merge: from 2026-12-24 to 12-26, three times two of them that each kept the bounds made a
/// function one line too long on dev, and the pull requests that ran the test failed until a repair
/// was merged (#2311, #2351, #2378; Owner, 2026-12-26). A function that is already in the margin may
/// stay as long as it is, also under another name or in another file (`without_margin`); one that
/// takes the name of a shorter function that goes away in its file is compared with that one. Two
/// pull requests that add up to 20 lines each to one function no longer clash; larger ones or more
/// of them still can, and so can one that lowers a cap to less than `MARGIN` above the function's
/// length.
const MARGIN: usize = 20;

#[test]
fn functions_stay_within_their_caps() {
    let src = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/src"));
    let offenders = offenders(&scan_tree(src), CAPS);
    assert!(
        offenders.is_empty(),
        "functions longer than allowed:\n{}\nTo fix: move the new code into a function of its own \
         (preferred), or, when the growth is intended, raise the function's cap in CAPS of \
         LOSAT/tests/function_size_limit.rs in the same pull request, to {MARGIN} lines above its \
         length (a new function over the limit: split it, or add a row with a reason; a renamed or \
         moved function: change its row)",
        offenders.join("\n")
    );
}

/// Run by `check_function_size.py`, which unpacks the source of dev as the pull request meets it.
#[test]
#[ignore = "compares with the source of a base commit; run by LOSAT/tests/check_function_size.py"]
fn lengthened_functions_keep_the_margin() {
    let base = std::env::var_os("LOSAT_FUNCTION_SIZE_BASE")
        .expect("LOSAT_FUNCTION_SIZE_BASE names the LOSAT/src directory of the base commit");
    let base = scan_tree(Path::new(&base));
    assert!(!base.is_empty(), "no function in LOSAT_FUNCTION_SIZE_BASE");
    let src = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/src"));
    let found = without_margin(&scan_tree(src), &base, CAPS);
    assert!(
        found.is_empty(),
        "functions lengthened to less than {MARGIN} lines below their bound:\n{}\nTo fix: move code \
         into a function of its own, so that the function is no longer than at the base or has the \
         margin again (preferred), or, when the growth past a cap is intended, set the cap in CAPS \
         of LOSAT/tests/function_size_limit.rs to at least {MARGIN} lines above its length. Other \
         open pull requests may lengthen it too, and they are not tested together before they merge",
        found.join("\n")
    );
}

/// Each function outside test code that is longer than its cap, or than `LIMIT` without one.
fn offenders(functions: &[Function], caps: &[(&str, &str, usize)]) -> Vec<String> {
    let mut found = Vec::new();
    for f in functions.iter().filter(|f| !f.test) {
        let (most, bound) = bound(f, functions, caps);
        if f.lines > most {
            let (file, line, name, lines) = (&f.file, f.line, &f.name, f.lines);
            let row = format!("LOSAT/src/{file}:{line} {name} {lines} lines ({bound})");
            found.push(row);
        }
    }
    found
}

/// The most lines a function outside test code may have, and that bound in words. A cap holds the
/// longest function of its name in its file (the last of equal ones).
fn bound(f: &Function, functions: &[Function], caps: &[(&str, &str, usize)]) -> (usize, String) {
    let same = |g: &Function| !g.test && g.file == f.file && g.name == f.name;
    let longest = || {
        !functions
            .iter()
            .any(|g| same(g) && (g.lines, g.line) > (f.lines, f.line))
    };
    match caps.iter().find(|c| c.0 == f.file && c.1 == f.name) {
        Some(&(_, _, cap)) if longest() => (cap, format!("cap {cap}")),
        _ => (LIMIT, format!("limit {LIMIT}")),
    }
}

/// Each function of `head` outside test code that is less than `MARGIN` lines below its bound and
/// longer than at `base`. The functions of one name in one file are compared by their order in
/// length. Where a file has more of a name than at `base`, one of them is new there (added, moved
/// or renamed); such a function passes when the source has no more functions of its length or
/// longer in the margin than at `base`. One that its cap leaves the margin does not count, on
/// either side: both sides are counted with `caps`, those of the pull request. So a capped function
/// that gets shorter while its cap is lowered or removed can make room for one new function.
fn without_margin(
    head: &[Function],
    base: &[Function],
    caps: &[(&str, &str, usize)],
) -> Vec<String> {
    let mut found = Vec::new();
    for f in head.iter().filter(|f| !f.test) {
        let (most, words) = bound(f, head, caps);
        if f.lines + MARGIN <= most {
            continue;
        }
        let of_name = |functions: &[Function]| {
            let same = |g: &&Function| !g.test && g.file == f.file && g.name == f.name;
            let same = functions.iter().filter(same);
            let mut places: Vec<_> = same.map(|g| (g.lines, g.line)).collect();
            places.sort_unstable_by(|a, b| b.cmp(a));
            places
        };
        let (now, before) = (of_name(head), of_name(base));
        let rank = now.iter().position(|&g| g == (f.lines, f.line));
        let was = rank.and_then(|rank| before.get(rank)).map(|g| g.0);
        let as_long = |functions: &[Function]| {
            let long = |g: &&Function| {
                !g.test && g.lines >= f.lines && g.lines + MARGIN > bound(g, functions, caps).0
            };
            functions.iter().filter(long).count()
        };
        let moved = now.len() > before.len() && as_long(head) <= as_long(base);
        if moved || was.is_some_and(|was| was >= f.lines) {
            continue;
        }
        let (file, line, name, lines) = (&f.file, f.line, &f.name, f.lines);
        let was = was.map_or("new".to_string(), |was| format!("{was} at the base"));
        let room = most.saturating_sub(MARGIN);
        found.push(format!(
            "LOSAT/src/{file}:{line} {name} {lines} lines, {was} ({words}; in a pull request {room})"
        ));
    }
    found
}

/// A function with a body: its file below `src` (with `/`), its name, the line of its `fn`
/// keyword, its length in lines, and whether it is test code.
struct Function {
    file: String,
    name: String,
    line: usize,
    lines: usize,
    test: bool,
}

fn scan_tree(src: &Path) -> Vec<Function> {
    let mut files = Vec::new();
    read_rust_files(src, "", &mut files);
    files.sort();
    scan_sources(&files)
}

/// The `.rs` files below `dir`: (path below `src`, text).
pub(super) fn read_rust_files(dir: &Path, rel: &str, out: &mut Vec<(String, Vec<u8>)>) {
    for entry in or_panic(fs::read_dir(dir), dir) {
        let entry = or_panic(entry, dir);
        let (path, rel) = (
            entry.path(),
            format!("{rel}{}", entry.file_name().to_string_lossy()),
        );
        if or_panic(entry.file_type(), &path).is_dir() {
            read_rust_files(&path, &format!("{rel}/"), out);
        } else if rel.ends_with(".rs") {
            out.push((rel, or_panic(fs::read(&path), &path)));
        }
    }
}

/// The value of a file system call, or a panic that names the path.
fn or_panic<T>(result: std::io::Result<T>, path: &Path) -> T {
    result.unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()))
}

/// The functions of the given files (path below `src`, text), with test code marked.
fn scan_sources(files: &[(String, Vec<u8>)]) -> Vec<Function> {
    let scans: Vec<FileScan> = files.iter().map(|(_, text)| scan_file(text)).collect();
    let own = own_dirs(files, &scans);
    // Test files: under a `tests` directory, with `#![cfg(test)]`, declared with a test attribute
    // or inside a test item, and every file that a test file declares.
    let mut queue = Vec::new();
    for (k, scan) in scans.iter().enumerate() {
        if scan.whole_test
            || files[k]
                .0
                .split('/')
                .rev()
                .skip(1)
                .any(|dir| dir == "tests")
        {
            queue.push(k);
        }
        for decl in scan.decls.values() {
            if decl.test || in_spans(&scan.spans, decl.pos) {
                queue.extend(resolve(files, &own, k, decl));
            }
        }
    }
    let mut test_file = vec![false; files.len()];
    while let Some(k) = queue.pop() {
        if !std::mem::replace(&mut test_file[k], true) {
            for decl in scans[k].decls.values() {
                queue.extend(resolve(files, &own, k, decl));
            }
        }
    }
    let mut functions = Vec::new();
    for (k, scan) in scans.into_iter().enumerate() {
        for (pos, name, line, lines) in scan.fns {
            let (file, test) = (
                files[k].0.clone(),
                test_file[k] || in_spans(&scan.spans, pos),
            );
            functions.push(Function {
                file,
                name,
                line,
                lines,
                test,
            });
        }
    }
    functions
}

/// One file: its functions with a body (offset of `fn`, name, line, lines), its test items (from
/// the test attribute to the end of the item), its `mod name;` declarations by the offset after
/// their `;`, and whether it has `#![cfg(test)]`.
#[derive(Default)]
struct FileScan {
    fns: Vec<(usize, String, usize, usize)>,
    spans: Vec<(usize, usize)>,
    decls: BTreeMap<usize, Decl>,
    whole_test: bool,
}

/// A `mod name;` declaration: the offset of `mod`, the name, its `#[path]`, whether a test
/// attribute is on it, and the inline modules around it (`mod a { .. }`, outermost first).
#[derive(Default)]
struct Decl {
    pos: usize,
    name: String,
    path: Option<String>,
    test: bool,
    inline: Vec<String>,
}

fn in_spans(spans: &[(usize, usize)], pos: usize) -> bool {
    spans.iter().any(|&(a, b)| a <= pos && pos < b)
}

fn scan_file(src: &[u8]) -> FileScan {
    let m = mask(src);
    let close = closers(&m);
    let newlines: Vec<usize> = (0..src.len()).filter(|&i| src[i] == b'\n').collect();
    let line = |pos: usize| newlines.partition_point(|&nl| nl < pos) + 1;
    let (mut scan, mut blocks) = (FileScan::default(), Vec::new());
    for i in (0..m.len()).filter(|&i| !word_before(&m, i)) {
        if m[i..].starts_with(b"fn") {
            if let Some((name, end)) = fn_item(&m, &close, i) {
                scan.fns
                    .push((i, string(name), line(i), line(end) - line(i) + 1));
            }
        } else if m[i..].starts_with(b"mod") {
            let k = skip_ws(&m, i + 3);
            let name = string(ident(&m, k));
            let next = skip_ws(&m, k + name.len());
            if k == i + 3 || name.is_empty() {
                continue;
            }
            if at(&m, next) == b';' {
                let decl = Decl {
                    pos: i,
                    name,
                    ..Decl::default()
                };
                scan.decls.insert(next + 1, decl);
            } else if at(&m, next) == b'{' {
                blocks.extend(closer(&close, next).map(|end| (next, end, name)));
            }
        }
    }
    for decl in scan.decls.values_mut() {
        let around = blocks.iter().filter(|b| b.0 < decl.pos && decl.pos < b.1);
        decl.inline = around.map(|b| b.2.clone()).collect();
    }
    for a in 0..m.len() {
        let Some((mut end, inner, attr)) = attribute(src, &m, &close, a) else {
            continue;
        };
        if inner {
            scan.whole_test |= cfg_test(&attr);
            continue;
        }
        // The attributes that follow this one (the last `#[path]` counts), then the item.
        let mut path = path_of(&attr);
        while let Some((next_end, _, next)) = attribute(src, &m, &close, skip_ws(&m, end)) {
            (path, end) = (path_of(&next).or(path), next_end);
        }
        let test = cfg_test(&attr) || attr == b"test";
        let Some(end) = item_extent(&m, &close, skip_ws(&m, end)) else {
            continue;
        };
        if let Some(decl) = scan.decls.get_mut(&end) {
            decl.test |= test;
            decl.path = decl.path.take().or(path);
        } else if test {
            scan.spans.push((a, end));
        }
    }
    scan
}

/// Whether each file looks for the files of its `mod x;` in its own directory, as rustc does for
/// the crate roots `lib.rs` and `main.rs`, a `mod.rs` and a file loaded through `#[path]`; another
/// `a.rs` looks in `a/`. Walked down from the crate roots; a file they do not reach is not compiled
/// and is judged by its name.
fn own_dirs(files: &[(String, Vec<u8>)], scans: &[FileScan]) -> Vec<bool> {
    let base = |k: usize| files[k].0.rsplit('/').next().unwrap_or_default();
    let mut own: Vec<bool> = (0..files.len())
        .map(|k| matches!(base(k), "mod.rs" | "lib.rs" | "main.rs"))
        .collect();
    let mut stack: Vec<usize> = (0..files.len())
        .filter(|&k| matches!(files[k].0.as_str(), "lib.rs" | "main.rs"))
        .collect();
    let mut reached = vec![false; files.len()];
    for &k in &stack {
        reached[k] = true;
    }
    while let Some(k) = stack.pop() {
        for decl in scans[k].decls.values() {
            for t in resolve(files, &own, k, decl) {
                if !std::mem::replace(&mut reached[t], true) {
                    own[t] = decl.path.is_some() || base(t) == "mod.rs";
                    stack.push(t);
                }
            }
        }
    }
    own
}

/// The files that a `mod name;` of file `k` loads, as rustc finds them: with `#[path]`, the path
/// from the file's directory (inside `mod a { .. }`, from the inline module's directory); without,
/// `name.rs` or `name/mod.rs` in the directory of the file's modules (see `own_dirs`), below it
/// the names of the inline modules around the declaration.
fn resolve(files: &[(String, Vec<u8>)], own: &[bool], k: usize, decl: &Decl) -> Vec<usize> {
    let rel = &files[k].0;
    let dir = &rel[..rel.rfind('/').map_or(0, |p| p + 1)];
    let mut here = if own[k] {
        dir.to_string()
    } else {
        format!("{}/", rel.strip_suffix(".rs").unwrap_or(rel))
    };
    for module in &decl.inline {
        here = format!("{here}{module}/");
    }
    let name = &decl.name;
    let candidates = match &decl.path {
        Some(path) if decl.inline.is_empty() => vec![normalize(&format!("{dir}{path}"))],
        Some(path) => vec![normalize(&format!("{here}{path}"))],
        None => vec![format!("{here}{name}.rs"), format!("{here}{name}/mod.rs")],
    };
    let index = |c: &String| files.iter().position(|f| f.0 == *c);
    candidates.iter().filter_map(index).collect()
}

fn normalize(path: &str) -> String {
    let mut parts: Vec<&str> = Vec::new();
    for part in path.split('/').filter(|&p| p != "." && !p.is_empty()) {
        if part == ".." && parts.last().is_some_and(|&p| p != "..") {
            parts.pop();
        } else {
            parts.push(part);
        }
    }
    parts.join("/")
}

/// `src` with every comment and literal turned into spaces, newlines kept.
pub(super) fn mask(src: &[u8]) -> Vec<u8> {
    let (mut m, mut i) = (src.to_vec(), 0);
    while i < src.len() {
        let Some(end) = literal_end(src, i) else {
            i += 1;
            continue;
        };
        m[i..end]
            .iter_mut()
            .filter(|b| **b != b'\n')
            .for_each(|b| *b = b' ');
        i = end;
    }
    m
}

/// The end of the comment or literal that starts at `i`, tried in this order: line comment, block
/// comment (nested), raw string (`r`, `br`, `cr`, any number of `#`), string (plain, `b`, `c`),
/// character or byte literal. A literal's prefix must not end an identifier.
pub(super) fn literal_end(s: &[u8], i: usize) -> Option<usize> {
    let (rest, n) = (&s[i..], s.len());
    let prefix_ok = i == 0 || !(s[i - 1].is_ascii_alphanumeric() || s[i - 1] == b'_');
    if rest.starts_with(b"//") {
        return Some(find(s, i, b"\n").unwrap_or(n));
    }
    if rest.starts_with(b"/*") {
        let (mut depth, mut k) = (1, i + 2);
        while depth > 0 && k < n {
            let Some(c) = find(s, k, b"*/") else {
                return Some(n);
            };
            (depth, k) = match find(&s[..c + 1], k, b"/*") {
                Some(o) => (depth + 1, o + 2),
                None => (depth - 1, c + 2),
            };
        }
        return Some(k);
    }
    let raw = 1 + usize::from(rest.starts_with(b"br") || rest.starts_with(b"cr"));
    if prefix_ok && (raw == 2 || rest[0] == b'r') {
        let q = i + raw + rest[raw..].iter().take_while(|&&b| b == b'#').count();
        if at(s, q) == b'"' {
            let mut term = vec![b'"'];
            term.resize(q - i - raw + 1, b'#');
            return Some(find(s, q + 1, &term).map_or(n, |e| e + term.len()));
        }
    }
    let prefix = |p: u8, quote: u8| prefix_ok && rest[0] == p && at(s, i + 1) == quote;
    let mut k = i + usize::from(prefix(b'b', b'"') || prefix(b'c', b'"'));
    if at(s, k) == b'"' {
        while k + 1 < n {
            k += 1;
            match s[k] {
                b'"' => return Some(k + 1),
                b'\\' => k += 1,
                _ => {}
            }
        }
    }
    // One character, or an escape (`\'`, `\x41`, `\u{7d}`), between single quotes.
    let q = i + usize::from(prefix(b'b', b'\''));
    match (at(s, q), at(s, q + 1)) {
        (b'\'', b'\\') => find(s, q + 3, b"'").map(|e| e + 1),
        (b'\'', b'\'' | b'\n' | 0) => None,
        (b'\'', c) => {
            let e = q + 1 + c.leading_ones().max(1) as usize;
            (at(s, e) == b'\'').then_some(e + 1)
        }
        _ => None,
    }
}

fn find(s: &[u8], from: usize, pattern: &[u8]) -> Option<usize> {
    let mut windows = s.get(from..)?.windows(pattern.len());
    Some(from + windows.position(|w| w == pattern)?)
}

/// For each `{`, `(` and `[` of `m`, the offset of the one that closes it (`u32::MAX`: none).
pub(super) fn closers(m: &[u8]) -> Vec<u32> {
    let (mut close, mut open) = (vec![u32::MAX; m.len()], [vec![], vec![], vec![]]);
    for (i, b) in m.iter().enumerate() {
        if let Some(kind) = b"{([".iter().position(|o| o == b) {
            open[kind].push(i);
        } else if let Some(kind) = b"})]".iter().position(|c| c == b) {
            if let Some(o) = open[kind].pop() {
                close[o] = i as u32;
            }
        }
    }
    close
}

fn closer(close: &[u32], i: usize) -> Option<usize> {
    let c = *close.get(i)?;
    (c != u32::MAX).then_some(c as usize)
}

fn at(m: &[u8], i: usize) -> u8 {
    m.get(i).copied().unwrap_or(0)
}

fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t'..=b'\r')
}

fn skip_ws(m: &[u8], mut i: usize) -> usize {
    while is_space(at(m, i)) {
        i += 1;
    }
    i
}

pub(super) fn word_before(m: &[u8], i: usize) -> bool {
    i > 0 && (m[i - 1].is_ascii_alphanumeric() || m[i - 1] == b'_' || m[i - 1] >= 0x80)
}

/// The identifier at `i` (empty when none starts there).
pub(super) fn ident(m: &[u8], i: usize) -> &[u8] {
    let rest = m.get(i..).unwrap_or(&[]);
    if rest.first().is_some_and(u8::is_ascii_digit) {
        return &[];
    }
    let word = |b: &u8| b.is_ascii_alphanumeric() || *b == b'_';
    &rest[..rest.iter().take_while(|b| word(b)).count()]
}

fn string(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// The `fn` item whose keyword is at `i`: its name and the offset of its body's closing brace.
pub(super) fn fn_item<'m>(m: &'m [u8], close: &[u32], i: usize) -> Option<(&'m [u8], usize)> {
    let j = skip_ws(m, i + 2);
    let raw = 2 * usize::from(m[j..].starts_with(b"r#"));
    let name = ident(m, j + raw);
    if j == i + 2 || name.is_empty() {
        return None;
    }
    let mut k = skip_ws(m, j + raw + name.len());
    if at(m, k) == b'<' {
        k = skip_ws(m, skip_angle(m, k)?);
    }
    if at(m, k) != b'(' {
        return None;
    }
    // The body: the first `{` outside parentheses, brackets and angle brackets; a `;` before it
    // (outside parentheses and brackets) or a `}` means a declaration without a body.
    let (mut depth, mut angle, mut p) = (0, 0, closer(close, k)? + 1);
    while p < m.len() {
        match m[p] {
            b'-' | b'=' if at(m, p + 1) == b'>' => p += 1,
            b'(' | b'[' => depth += 1,
            b')' | b']' => depth -= 1,
            b'<' => angle += 1,
            b'>' => angle -= 1,
            b';' if depth <= 0 => return None,
            b'{' if depth <= 0 && angle <= 0 => return Some((name, closer(close, p)?)),
            b'}' => return None,
            _ => {}
        }
        p += 1;
    }
    None
}

/// The offset after the `>` that closes the generic parameters opened at `i` (looked for in the
/// next 20,000 bytes, before any `{`, `}` or `;`).
fn skip_angle(m: &[u8], mut i: usize) -> Option<usize> {
    let (end, mut depth) = (m.len().min(i + 20_000), 0);
    while i < end {
        match m[i] {
            b'-' | b'=' if at(m, i + 1) == b'>' => i += 1,
            b'<' => depth += 1,
            b'>' if depth == 1 => return Some(i + 1),
            b'>' => depth -= 1,
            b'{' | b'}' | b';' => return None,
            _ => {}
        }
        i += 1;
    }
    None
}

/// The attribute whose `#` is at `a`: the offset after its `]`, whether it is inner (`#!`), and
/// its text inside the brackets without white space.
fn attribute(src: &[u8], m: &[u8], close: &[u32], a: usize) -> Option<(usize, bool, Vec<u8>)> {
    if at(m, a) != b'#' {
        return None;
    }
    let mut k = skip_ws(m, a + 1);
    let inner = at(m, k) == b'!';
    k = if inner { skip_ws(m, k + 1) } else { k };
    let rb = closer(close, k).filter(|_| at(m, k) == b'[')?;
    let mut text = src[k + 1..rb].to_vec();
    text.retain(|&b| !is_space(b));
    Some((rb + 1, inner, text))
}

/// Whether the attribute is a `cfg(..)` that holds only when `test` is set.
fn cfg_test(attr: &[u8]) -> bool {
    let Some(predicate) = attr.strip_prefix(b"cfg(") else {
        return false;
    };
    predicate
        .strip_suffix(b")")
        .is_some_and(|e| requires_test(e, &mut 0))
}

/// Whether the cfg predicate at `e[*i..]` needs `test`: `test`, `all(..)` with one such part,
/// `any(..)` with only such parts; not `not(..)`, `name = ".."` or another name. Moves `*i` past it.
fn requires_test(e: &[u8], i: &mut usize) -> bool {
    let name = ident(e, *i);
    *i += name.len();
    if name.is_empty() || at(e, *i) == b'=' {
        while *i < e.len() && !matches!(e[*i], b',' | b')') {
            *i += 1;
        }
        return false;
    }
    if at(e, *i) != b'(' {
        return name == b"test";
    }
    let mut parts = Vec::new();
    *i += 1;
    while *i < e.len() && e[*i] != b')' {
        parts.push(requires_test(e, i));
        *i += usize::from(at(e, *i) == b',');
    }
    *i += 1;
    match name {
        b"all" => parts.contains(&true),
        b"any" => !parts.is_empty() && !parts.contains(&false),
        _ => false,
    }
}

fn path_of(attr: &[u8]) -> Option<String> {
    let path = attr.strip_prefix(b"path=\"")?.strip_suffix(b"\"")?;
    (!path.contains(&b'"')).then(|| string(path))
}

const QUALIFIERS: &str = "pub default unsafe async extern const";
const KINDS: &str = "mod fn impl trait struct enum union use static const type macro_rules crate";

fn listed(list: &str, word: &[u8]) -> bool {
    !word.is_empty() && list.split(' ').any(|w| w.as_bytes() == word)
}

/// The end of the item that starts at `start` (after its attributes): after its `;`, or after the
/// brace that closes its first brace outside parentheses and brackets (`use`, `static`, `const`,
/// `type` items: after the first `;` outside all brackets). `None` where no item starts: a
/// statement, a field, a match arm.
fn item_extent(m: &[u8], close: &[u32], start: usize) -> Option<usize> {
    // Qualifiers (`pub(..)` first), then the kind of item; `const` is either.
    let (mut i, mut kind) = (start, None);
    loop {
        let word = ident(m, i);
        let mut end = i + word.len();
        if word == b"pub" && at(m, skip_ws(m, end)) == b'(' {
            end = closer(close, skip_ws(m, end))? + 1;
        }
        if listed(KINDS, word) {
            kind = Some((word, end));
        }
        let next = skip_ws(m, end);
        if !listed(QUALIFIERS, word) || next == end {
            break;
        }
        i = next;
    }
    let (word, bang) = (ident(m, start), skip_ws(m, start + ident(m, start).len()));
    let opens = b"{([".contains(&at(m, skip_ws(m, bang + 1)));
    let (kind, from) = match kind {
        Some(kind) => kind,
        None if !word.is_empty() && at(m, bang) == b'!' && opens => (&b"macro"[..], start),
        None => return None,
    };
    let semi = listed("use static const type crate", kind);
    let (first, mut depth) = (if semi { start } else { from }, 0);
    for k in first..m.len() {
        match m[k] {
            b'(' | b'[' => depth += 1,
            b')' | b']' => depth -= 1,
            b'{' if semi => depth += 1,
            b'}' if semi => depth -= 1,
            b';' if depth <= 0 => return Some(k + 1),
            b'{' if depth <= 0 => return closer(close, k).map(|e| e + 1),
            _ => {}
        }
    }
    None
}

/// `file:line name lines`, and ` test` for test code, of each function of the given files.
fn found(files: &[(&str, &str)]) -> Vec<String> {
    let own = |&(rel, text): &(&str, &str)| (rel.to_string(), text.as_bytes().to_vec());
    let files: Vec<_> = files.iter().map(own).collect();
    let mut rows = Vec::new();
    for f in scan_sources(&files) {
        let (file, line, name, lines) = (f.file, f.line, f.name, f.lines);
        let test = if f.test { " test" } else { "" };
        rows.push(format!("{file}:{line} {name} {lines}{test}"));
    }
    rows
}

const LITERALS: &str = r##"fn a<'a>(x: &'a str) -> &'a str {
    // }
    /* } /* } */ } */
    let s = "}\"}";
    let r = r#"}"}"#;
    let c = ('}', b'{', '\'', b"{", '\u{7d}');
    let d = (br#"{"#, c"{", cr#"}"#);
    'b: { break 'b; }
    x
}
fn b() {}"##;

#[test]
fn braces_in_comments_and_literals_do_not_count() {
    let expected = ["lib.rs:1 a 10", "lib.rs:11 b 1"];
    assert_eq!(found(&[("lib.rs", LITERALS)]), expected);
}

const ITEMS: &str = r#"trait T {
    fn declared(&self);
    fn provided(&self, f: fn(u8) -> u8, g: impl Fn(u8), h: extern "C" fn()) {}
}
pub(crate) const unsafe fn outer() {
    fn inner() {
    }
}
#[test]
#[ignore = "slow"]
fn unit() {}
#[cfg(all(test,
    unix))]
fn helper() {}
#[cfg(any(test, unix))]
fn shared() {}
#[cfg(test)]
mod checks {
    fn in_module() {}
    mod helpers;
    #[path = "../x_tests.rs"]
    mod x;
}
mod a;
fn r#match() {}"#;

#[test]
fn nested_functions_and_test_code() {
    // rustc's module files: `a.rs` has its modules in `a/`, inline modules add their names, and a
    // file loaded through `#[path]` has them beside it.
    let files = [
        ("lib.rs", ITEMS),
        ("a.rs", "#[cfg(test)]\nmod t {\n    mod h;\n}"),
        ("a/t/h.rs", "fn in_inline_module() {}"),
        ("checks/helpers.rs", "fn in_inline_test_module() {}"),
        ("x_tests.rs", "mod deep;\nfn in_file() {}"),
        ("deep.rs", "fn beside_path_file() {}"),
        ("inner.rs", "#![cfg(test)]\nfn whole() {}"),
        ("writedb/tests/b.rs", "fn in_dir() {}"),
        ("plain.rs", "#[cfg(not(test))]\nfn plain() {}"),
    ];
    let expected = [
        "lib.rs:3 provided 1",
        "lib.rs:5 outer 4",
        "lib.rs:6 inner 2",
        "lib.rs:11 unit 1 test",
        "lib.rs:14 helper 1 test",
        "lib.rs:16 shared 1",
        "lib.rs:19 in_module 1 test",
        "lib.rs:25 match 1",
        "a/t/h.rs:1 in_inline_module 1 test",
        "checks/helpers.rs:1 in_inline_test_module 1 test",
        "x_tests.rs:2 in_file 1 test",
        "deep.rs:1 beside_path_file 1 test",
        "inner.rs:2 whole 1 test",
        "writedb/tests/b.rs:1 in_dir 1 test",
        "plain.rs:2 plain 1",
    ];
    assert_eq!(found(&files), expected);
}

#[test]
fn offenders_name_their_cap_or_the_limit() {
    let body = "\n".repeat(LIMIT);
    let text = format!(
        "fn long() {{{body}}}\nfn capped() {{\n}}\n#[test]\nfn unit() {{{body}}}\n\
         fn twice() {{{body}}}\nfn twice() {{\n{body}}}"
    );
    let functions = scan_sources(&[("a.rs".to_string(), text.into_bytes())]);
    let expected = [
        "LOSAT/src/a.rs:1 long 1001 lines (limit 1000)",
        "LOSAT/src/a.rs:1002 capped 2 lines (cap 1)",
        "LOSAT/src/a.rs:2006 twice 1001 lines (limit 1000)",
    ];
    let caps = [("a.rs", "capped", 1), ("a.rs", "twice", 1002)];
    assert_eq!(offenders(&functions, &caps), expected);
    // The cap of `twice` holds its longer function; the other one is held at the limit.
    let caps = [
        ("a.rs", "long", 1001),
        ("a.rs", "capped", 2),
        ("a.rs", "twice", 1002),
    ];
    assert_eq!(offenders(&functions, &caps), expected[2..]);
}

/// A file with one function of each given name and length (of at least two lines).
fn file(path: &str, functions: &[(&str, usize)]) -> (String, Vec<u8>) {
    let text =
        |&(name, lines): &(&str, usize)| format!("fn {name}() {{{}}}\n", "\n".repeat(lines - 1));
    let text: String = functions.iter().map(text).collect();
    (path.to_string(), text.into_bytes())
}

#[test]
fn a_lengthened_function_keeps_the_margin() {
    let caps = [("a.rs", "capped", 1200)];
    let margin = |base: &[(String, Vec<u8>)], head: &[(String, Vec<u8>)]| {
        without_margin(&scan_sources(head), &scan_sources(base), &caps)
    };
    let base = [file(
        "a.rs",
        &[
            ("grows", 970),
            ("near", 990),
            ("capped", 1170),
            ("two", 990),
            ("two", 500),
        ],
    )];
    // Up to the margin, unchanged in it, and shorter in it.
    let head = [file(
        "a.rs",
        &[
            ("grows", 980),
            ("near", 990),
            ("capped", 1180),
            ("two", 989),
            ("two", 980),
        ],
    )];
    assert_eq!(margin(&base, &head), [""; 0]);
    // One line more, each; the second `two` is compared with the second of the base.
    let head = [file(
        "a.rs",
        &[
            ("grows", 981),
            ("near", 991),
            ("capped", 1181),
            ("two", 990),
            ("two", 981),
            ("fresh", 981),
        ],
    )];
    let expected = [
        "LOSAT/src/a.rs:1 grows 981 lines, 970 at the base (limit 1000; in a pull request 980)",
        "LOSAT/src/a.rs:982 near 991 lines, 990 at the base (limit 1000; in a pull request 980)",
        "LOSAT/src/a.rs:1973 capped 1181 lines, 1170 at the base (cap 1200; in a pull request 1180)",
        "LOSAT/src/a.rs:4144 two 981 lines, 500 at the base (limit 1000; in a pull request 980)",
        "LOSAT/src/a.rs:5125 fresh 981 lines, new (limit 1000; in a pull request 980)",
    ];
    assert_eq!(margin(&base, &head), expected);
}

/// A file's path, and the name and length of each of its functions.
type Lengths<'a> = (&'a str, &'a [(&'a str, usize)]);

/// The rows of `without_margin` for files of functions.
fn margin_of(base: &[Lengths], head: &[Lengths], caps: &[(&str, &str, usize)]) -> Vec<String> {
    let scan = |files: &[Lengths]| {
        let files: Vec<_> = files.iter().map(|(path, of)| file(path, of)).collect();
        scan_sources(&files)
    };
    without_margin(&scan(head), &scan(base), caps)
}

/// `margin_of` with a cap of 1,500 for `a.rs` `big`.
fn margin(base: &[Lengths], head: &[Lengths]) -> Vec<String> {
    margin_of(base, head, &[("a.rs", "big", 1500)])
}

#[test]
fn a_moved_or_renamed_function_may_stay_as_long_as_it_is() {
    let row = |place: &str, lines: usize, was: &str| {
        format!("LOSAT/src/{place} {lines} lines, {was} (limit 1000; in a pull request 980)")
    };
    let new = |place: &str, lines: usize| row(place, lines, "new");
    // Moved, renamed, and both; then with one line more.
    for (file, name) in [("b.rs", "run"), ("a.rs", "go"), ("b.rs", "go")] {
        let base = [("a.rs", &[("run", 990)][..])];
        assert_eq!(margin(&base, &[(file, &[(name, 990)])]), [""; 0]);
        let expected = new(&format!("{file}:1 {name}"), 991);
        assert_eq!(margin(&base, &[(file, &[(name, 991)])]), [expected]);
    }
    // A short function keeps the old name and calls the long one.
    let base = [("a.rs", &[("run", 990)][..])];
    for file in ["a.rs", "b.rs"] {
        let head = [("a.rs", &[("run", 3)][..]), (file, &[("go", 990)])];
        assert_eq!(margin(&base, &head), [""; 0], "{file}");
    }
    // The old one stays, or there are two in its place.
    let head = [("a.rs", &[("run", 990)][..]), ("b.rs", &[("run", 985)])];
    assert_eq!(margin(&base, &head), [new("b.rs:1 run", 985)]);
    let head = [("b.rs", &[("run", 990)][..]), ("c.rs", &[("run", 990)])];
    let both = [new("b.rs:1 run", 990), new("c.rs:1 run", 990)];
    assert_eq!(margin(&base, &head), both);
    // The file keeps another function of the name, or already had one.
    let base = [("a.rs", &[("run", 990), ("run", 985), ("run", 300)][..])];
    let head = [
        ("a.rs", &[("run", 985), ("run", 310)][..]),
        ("b.rs", &[("run", 990)]),
    ];
    assert_eq!(margin(&base, &head), [""; 0]);
    let base = [("a.rs", &[("run", 990)][..]), ("b.rs", &[("run", 10)])];
    assert_eq!(
        margin(&base, &[("b.rs", &[("run", 10), ("run", 990)])]),
        [""; 0]
    );
}

#[test]
fn a_longer_or_an_added_function_gets_no_room_from_another_one() {
    let row = |place: &str, was: &str| {
        format!("LOSAT/src/{place} 990 lines, {was} (limit 1000; in a pull request 980)")
    };
    // One that is gone, and one of the name in another file that is shorter now.
    let base = [
        ("a.rs", &[("run", 985), ("old", 999)][..]),
        ("b.rs", &[("run", 999)]),
    ];
    let head = [("a.rs", &[("run", 990)][..]), ("b.rs", &[("run", 3)])];
    assert_eq!(margin(&base, &head), [row("a.rs:1 run", "985 at the base")]);
    // A capped function outside its margin, unchanged, longer or shorter, and another of its name.
    for big in [1400, 1450, 1390] {
        let base = [("a.rs", &[("big", 1400), ("big", 975)][..])];
        let head = [
            ("a.rs", &[("big", big), ("big", 975)][..]),
            ("b.rs", &[("go", 990)]),
        ];
        assert_eq!(margin(&base, &head), [row("b.rs:1 go", "new")]);
        let head = [("a.rs", &[("big", big)][..]), ("b.rs", &[("go", 990)])];
        assert_eq!(margin(&base, &head), [row("b.rs:1 go", "new")]);
        let expected = row(&format!("a.rs:{} big", big + 1), "975 at the base");
        assert_eq!(
            margin(&base, &[("a.rs", &[("big", big), ("big", 990)])]),
            [expected]
        );
    }
}

#[test]
fn a_function_that_its_cap_leaves_the_margin_takes_no_place_of_a_moved_one() {
    let caps = [
        ("a.rs", "big", 1500),
        ("a.rs", "new", 1453),
        ("a.rs", "long", 1120),
    ];
    let rows = |base: &[(&str, usize)], head: &[(&str, usize)]| {
        margin_of(&[("a.rs", base)], &[("a.rs", head)], &caps).len()
    };
    // `old` is renamed while another function grows past its length: as its cap allows, with a cap
    // of its own from now on, and as an added one with a cap. With one line more, that function is
    // in the margin too, and both fail.
    let base = [("old", 1452), ("big", 1446)];
    assert_eq!(rows(&base, &[("new", 1452), ("big", 1456)]), 0);
    assert_eq!(rows(&base, &[("new", 1452), ("big", 1480)]), 0);
    assert_eq!(rows(&base, &[("new", 1452), ("big", 1481)]), 2);
    for base in [&[("old", 990), ("long", 970)][..], &[("old", 990)]] {
        assert_eq!(rows(base, &[("go", 990), ("long", 1100)]), 0);
        assert_eq!(rows(base, &[("go", 990), ("long", 1101)]), 2);
    }
}

#[test]
fn a_cap_set_the_margin_above_the_length_passes() {
    let (base, head) = (
        file("a.rs", &[("run", 1499)]),
        file("a.rs", &[("run", 1505)]),
    );
    let margin = |cap: usize| {
        let caps = [("a.rs", "run", cap)];
        without_margin(
            &scan_sources(std::slice::from_ref(&head)),
            &scan_sources(std::slice::from_ref(&base)),
            &caps,
        )
    };
    assert_eq!(margin(1525), [""; 0]);
    assert_eq!(margin(1524).len(), 1);
}
