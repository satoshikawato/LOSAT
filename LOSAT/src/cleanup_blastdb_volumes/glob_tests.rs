use super::*;
use crate::utils::test_dir::TempDir;

/// Matches one name with a freshly compiled [`Pattern`].
fn fnmatch_bytes_case(pattern: &[u8], name: &[u8], fold_case: bool) -> bool {
    Pattern::new(pattern, fold_case).matches(name, &mut Vec::new())
}

/// [`fnmatch_bytes_case`] with the host's case rule (folded on Windows).
fn fnmatch_bytes(pattern: &[u8], name: &[u8]) -> bool {
    fnmatch_bytes_case(pattern, name, cfg!(windows))
}

#[test]
fn fnmatch_wildcards_and_classes() {
    assert!(fnmatch_bytes(b"db.*.pin", b"db.00.pin"));
    assert!(fnmatch_bytes(b"db.*.pin", b"db..pin"));
    assert!(fnmatch_bytes(b"db.*.pin", b"db.01.02.pin"));
    assert!(!fnmatch_bytes(b"db.*.pin", b"db.00.nin"));
    assert!(fnmatch_bytes(b"db.01.p??", b"db.01.pin"));
    assert!(fnmatch_bytes(b"db.01.p??", b"db.01.psq"));
    assert!(!fnmatch_bytes(b"db.01.p??", b"db.01.pa"));
    assert!(!fnmatch_bytes(b"db.01.p??", b"db.01.pinx"));
    assert!(fnmatch_bytes(b"a[0-2].pin", b"a1.pin"));
    assert!(!fnmatch_bytes(b"a[0-2].pin", b"a3.pin"));
    assert!(fnmatch_bytes(b"a[!0-2].pin", b"a3.pin"));
    assert!(fnmatch_bytes(b"a[0.pin", b"a[0.pin"));
}

#[test]
fn surrogateescape_ordering_and_bracket_ranges() {
    // Python surrogateescape places invalid Unix bytes in U+DC80..=U+DCFF:
    // U+00E9 ('é') < U+DC80 (0x80) < U+1F600 ('😀').
    let e_acute = "db.\u{00e9}.pin".as_bytes();
    let raw_80 = b"db.\x80.pin".as_slice();
    let emoji = "db.\u{1f600}.pin".as_bytes();
    assert_eq!(cmp_py_path(e_acute, raw_80), std::cmp::Ordering::Less);
    assert_eq!(cmp_py_path(raw_80, emoji), std::cmp::Ordering::Less);
    assert_eq!(cmp_py_path(e_acute, emoji), std::cmp::Ordering::Less);

    // Bracket range `[a-\x80]` includes U+00E9 ('é') and excludes U+1F600 ('😀').
    assert!(fnmatch_bytes_case(
        b"[a-\x80]",
        "\u{00e9}".as_bytes(),
        false
    ));
    assert!(!fnmatch_bytes_case(
        b"[a-\x80]",
        "\u{1f600}".as_bytes(),
        false
    ));
}

#[test]
fn windows_path_joining_and_unicode_case_folding() {
    // `ntpath.split` + `ntpath.join` joins non-root prefixes with `\`, even when the input used `/`.
    for (pat, want_joined) in [
        (b"in/p5.*.pin".as_slice(), b"in\\p5.09.pin".as_slice()),
        (b"in//p5.*.pin", b"in\\p5.09.pin"),
        (b"in\\p5.*.pin", b"in\\p5.09.pin"),
        (b"a/b/c.*.pin", b"a/b\\p5.09.pin"),
        (b"/p5.*.pin", b"/p5.09.pin"),
        (b"C:/p5.*.pin", b"C:/p5.09.pin"),
        (b"C://p5.*.pin", b"C:/p5.09.pin"),
        (b"C:\\p5.*.pin", b"C:\\p5.09.pin"),
        (b"C:p5.*.pin", b"C:p5.09.pin"),
        (b"\\\\srv\\sh\\p5.*.pin", b"\\\\srv\\sh\\p5.09.pin"),
        (b"//srv/sh/p5.*.pin", b"//srv/sh/p5.09.pin"),
        (
            b"\\\\?\\UNC\\srv\\sh\\p5.*.pin",
            b"\\\\?\\UNC\\srv\\sh\\p5.09.pin",
        ),
        (b"p5.*.pin", b"p5.09.pin"),
    ] {
        let (dir, _base) = path_split_os(pat, true);
        let got = path_join_os(dir, b"p5.09.pin", true);
        assert_eq!(got, want_joined, "pat={}", String::from_utf8_lossy(pat));
    }

    // Windows `ntpath.normcase` uses 1-to-1 invariant lowercasing (`LCMapStringEx`):
    // U+03A3 ('Σ') maps to 'σ' (not final 'ς'), and U+0130 ('İ') stays as it is (the invariant
    // table leaves it: neither 'i' nor 'i' + U+0307; `unicode::windows_lowercase`), so it matches
    // neither.
    assert!(fnmatch_bytes_case(
        "\u{00c4}.pin".as_bytes(),
        "\u{00e4}.PIN".as_bytes(),
        true
    ));
    assert!(!fnmatch_bytes_case(
        "\u{0130}.pin".as_bytes(),
        "i.pin".as_bytes(),
        true
    ));
    assert!(fnmatch_bytes_case(
        "\u{0130}.pin".as_bytes(),
        "\u{0130}.PIN".as_bytes(),
        true
    ));
    assert!(!fnmatch_bytes_case(
        "\u{0130}.pin".as_bytes(),
        "i\u{0307}.pin".as_bytes(),
        true
    ));
    assert!(fnmatch_bytes_case(
        "\u{0391}\u{039f}\u{03a3}.pin".as_bytes(),
        "\u{03b1}\u{03bf}\u{03c3}.pin".as_bytes(),
        true
    ));
    assert!(!fnmatch_bytes_case(
        "\u{0391}\u{039f}\u{03a3}.01.pin".as_bytes(),
        "\u{03b1}\u{03bf}\u{03c2}.01.pin".as_bytes(),
        true
    ));
    assert!(!fnmatch_bytes_case(
        "\u{00c4}.pin".as_bytes(),
        "\u{00e4}.pin".as_bytes(),
        false
    ));
}

#[test]
fn glob_and_glob_sorted_handle_subdirs_hidden_and_metachars() {
    let dir = TempDir::unique("cleanup-glob");
    let sub = dir.join("sub");
    std::fs::create_dir_all(&sub).unwrap();
    for name in [
        "db.00.pin",
        "db.01.pin",
        "db.01.psq",
        "db.01.phr",
        "db.01.pinx",
        "..01.pin",
    ] {
        std::fs::write(sub.join(name), b"").unwrap();
    }
    let sep = if cfg!(windows) { '\\' } else { '/' };
    let prefix = sub.to_string_lossy();
    let entry = |name: &str| format!("{prefix}{sep}{name}").into_bytes();
    let vols = glob_sorted(format!("{prefix}/db.*.pin").as_bytes());
    assert_eq!(vols, vec![entry("db.00.pin"), entry("db.01.pin")]);
    // Unsorted `glob` preserves `std::fs::read_dir` order.
    let expected_readdir: Vec<Vec<u8>> = std::fs::read_dir(&sub)
        .unwrap()
        .flatten()
        .map(|e| os_str_bytes(&e.file_name()).into_owned())
        .filter(|name| fnmatch_bytes(b"db.01.p??", name))
        .map(|name| {
            let mut full = prefix.as_bytes().to_vec();
            full.push(sep as u8);
            full.extend_from_slice(&name);
            full
        })
        .collect();
    let files = glob(format!("{prefix}/db.01.p??").as_bytes());
    assert_eq!(files, expected_readdir);
    // Pattern starting with `.` matches dot-prefixed entries.
    let hidden = glob_sorted(format!("{prefix}/.*.pin").as_bytes());
    assert_eq!(hidden, vec![entry("..01.pin")]);
    // Redundant slashes before the basename collapse like Python `os.path.split` + `os.path.join`.
    let collapsed = glob_sorted(format!("{prefix}//db.*.pin").as_bytes());
    assert_eq!(collapsed, vec![entry("db.00.pin"), entry("db.01.pin")]);
}

/// The matcher `glob` used before patterns were compiled once (decode both sides into `Atom`s and
/// fill a memo table for every name), kept as the oracle of the differential tests below.
mod oracle {
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) enum Atom {
        Char(char),
        Byte(u8),
    }

    impl Atom {
        pub(super) fn as_u32(self) -> u32 {
            match self {
                Self::Char(c) => c as u32,
                Self::Byte(b) => 0xDC00 + u32::from(b),
            }
        }
    }

    pub(super) fn to_atoms(bytes: &[u8], fold_case: bool) -> Vec<Atom> {
        let mut out = Vec::with_capacity(bytes.len());
        let mut i = 0;
        let push_valid = |s: &str, out: &mut Vec<Atom>| {
            if fold_case {
                out.extend(
                    crate::cleanup_blastdb_volumes::unicode::windows_lowercase(s)
                        .chars()
                        .map(Atom::Char),
                );
            } else {
                out.extend(s.chars().map(Atom::Char));
            }
        };
        while i < bytes.len() {
            match std::str::from_utf8(&bytes[i..]) {
                Ok(valid) => {
                    push_valid(valid, &mut out);
                    break;
                }
                Err(err) => {
                    let good = err.valid_up_to();
                    if good > 0 {
                        let prefix =
                            std::str::from_utf8(&bytes[i..i + good]).expect("valid prefix");
                        push_valid(prefix, &mut out);
                        i += good;
                    }
                    let bad_len = err.error_len().unwrap_or(1);
                    for &b in &bytes[i..i + bad_len] {
                        out.push(Atom::Byte(b));
                    }
                    i += bad_len;
                }
            }
        }
        out
    }

    fn match_bracket(pat: &[Atom], p: usize, ch: Atom) -> Option<(bool, usize)> {
        let mut j = p + 1;
        let negated = pat.get(j) == Some(&Atom::Char('!'));
        if negated {
            j += 1;
        }
        if pat.get(j) == Some(&Atom::Char(']')) {
            j += 1;
        }
        while j < pat.len() && pat[j] != Atom::Char(']') {
            j += 1;
        }
        if j >= pat.len() {
            return None;
        }
        let start = p + 1 + usize::from(negated);
        let body = &pat[start..j];
        let val = ch.as_u32();
        let mut found = false;
        let mut k = 0;
        while k < body.len() {
            if k + 2 < body.len() && body[k + 1] == Atom::Char('-') {
                let lo = body[k].as_u32();
                let hi = body[k + 2].as_u32();
                if lo <= val && val <= hi {
                    found = true;
                }
                k += 3;
            } else {
                if body[k] == ch {
                    found = true;
                }
                k += 1;
            }
        }
        Some((if negated { !found } else { found }, j + 1))
    }

    pub(super) fn fnmatch_bytes_case(pattern: &[u8], name: &[u8], fold_case: bool) -> bool {
        let pat = to_atoms(pattern, fold_case);
        let txt = to_atoms(name, fold_case);
        let mut memo = vec![None; (pat.len() + 1) * (txt.len() + 1)];
        fn dp(pat: &[Atom], txt: &[Atom], p: usize, t: usize, memo: &mut [Option<bool>]) -> bool {
            let key = p * (txt.len() + 1) + t;
            if let Some(cached) = memo[key] {
                return cached;
            }
            let ans = if p == pat.len() {
                t == txt.len()
            } else if pat[p] == Atom::Char('*') {
                dp(pat, txt, p + 1, t, memo) || (t < txt.len() && dp(pat, txt, p, t + 1, memo))
            } else if t == txt.len() {
                false
            } else if pat[p] == Atom::Char('?') {
                dp(pat, txt, p + 1, t + 1, memo)
            } else if let Some((matched, next_p)) = (pat[p] == Atom::Char('['))
                .then(|| match_bracket(pat, p, txt[t]))
                .flatten()
            {
                matched && dp(pat, txt, next_p, t + 1, memo)
            } else {
                pat[p] == txt[t] && dp(pat, txt, p + 1, t + 1, memo)
            };
            memo[key] = Some(ans);
            ans
        }
        dp(&pat, &txt, 0, 0, &mut memo)
    }

    pub(super) fn cmp_py_path(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
        to_atoms(a, false)
            .into_iter()
            .map(Atom::as_u32)
            .cmp(to_atoms(b, false).into_iter().map(Atom::as_u32))
    }
}

/// A fixed-seed xorshift64 generator, so that every run tests the same corpus.
struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }
}

/// Pieces that patterns and names are built of: metacharacters, ASCII case pairs, non-ASCII case
/// pairs (with 1-to-1 folding exceptions: U+0130, final sigma, Kelvin sign), astral characters,
/// and invalid UTF-8 (lone continuation bytes, truncated and overlong sequences, an encoded
/// surrogate, bytes never valid in UTF-8).
#[rustfmt::skip]
const PIECES: &[&[u8]] = &[
    b"*", b"?", b"[", b"]", b"!", b"-", b"\\", b"^", b".", b"a", b"b", b"c", b"z", b"A", b"B",
    b"Z", b"0", b"9", b"_", b"p", b"i", b"n", "\u{e9}".as_bytes(), "\u{c9}".as_bytes(),
    "\u{130}".as_bytes(), "\u{3a3}".as_bytes(), "\u{3c3}".as_bytes(), "\u{3c2}".as_bytes(),
    "\u{212a}".as_bytes(), "\u{ff21}".as_bytes(), "\u{1f600}".as_bytes(), b"\x80", b"\xbf",
    b"\xc3", b"\xe1\x80", b"\xf0\x9f\x98", b"\xc0\xaf", b"\xed\xa0\x80", b"\xf5", b"\xff",
    "\u{10ffff}".as_bytes(), b"\xf4\x90\x80\x80",
];

/// Metacharacters are rarer in names than in patterns; pieces `0..NAME_FROM` are left out of most
/// names.
const NAME_FROM: usize = 8;

fn random_bytes(rng: &mut Rng, max_pieces: usize, from: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for _ in 0..rng.below(max_pieces + 1) {
        out.extend_from_slice(PIECES[from + rng.below(PIECES.len() - from)]);
    }
    out
}

/// A name the pattern is likely to match: `*` becomes 0-3 pieces, `?` and a class one piece,
/// a literal itself (each choice sometimes changed, so that near misses are tested too).
fn name_for(rng: &mut Rng, pattern: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for ch in py_chars(pattern) {
        match ch {
            STAR => out.extend(random_bytes(rng, 3, 0)),
            QUESTION | OPEN | CLOSE | BANG | DASH => out.extend(random_bytes(rng, 1, 0)),
            _ if rng.below(8) == 0 => out.extend(random_bytes(rng, 1, 0)),
            _ => match char::from_u32(ch) {
                Some(c) => out.extend_from_slice(c.encode_utf8(&mut [0u8; 4]).as_bytes()),
                None => out.push((ch - 0xDC00) as u8),
            },
        }
    }
    out
}

#[test]
fn py_chars_and_cmp_py_path_equal_the_atom_decoder() {
    let mut rng = Rng(0x9a5_0001);
    let mut names: Vec<Vec<u8>> = (0..=255u8).map(|b| vec![b]).collect();
    for _ in 0..4000 {
        // raw random bytes as well as pieces, to reach every lead/continuation combination
        let raw: Vec<u8> = (0..rng.below(9)).map(|_| rng.below(256) as u8).collect();
        names.push(raw);
        names.push(random_bytes(&mut rng, 8, 0));
    }
    for name in &names {
        let want: Vec<u32> = oracle::to_atoms(name, false)
            .into_iter()
            .map(oracle::Atom::as_u32)
            .collect();
        assert_eq!(py_chars(name).collect::<Vec<u32>>(), want, "{name:x?}");
    }
    for pair in names.windows(2) {
        assert_eq!(
            cmp_py_path(&pair[0], &pair[1]),
            oracle::cmp_py_path(&pair[0], &pair[1]),
            "{:x?} {:x?}",
            pair[0],
            pair[1]
        );
    }
}

/// Bracket and star cases of Python's `fnmatch.translate`: unclosed `[`, `]` and `!` first, `-` at
/// either end, empty and reversed ranges, chained ranges, members that are regex metacharacters,
/// ranges over invalid bytes, repeated stars, and the patterns the program builds.
#[rustfmt::skip]
const EDGE_PATTERNS: &[&[u8]] = &[
    b"", b"*", b"**", b"?", b"[", b"]", b"[]", b"[]]", b"[!]", b"[!]]", b"[!", b"[a-]", b"[-a]",
    b"[z-a]", b"[!z-a]", b"[a-c-e]", b"[]-a]", b"[!]-a]", b"[[]", b"[*]", b"[?]", b"[\\]",
    b"[^a]", b"[a\\-z]", b"[\x80-\xff]", b"[a-\x80]", b"*a*b*", b"a*", b"*a", b"a**b",
    b"db.*.pin", b"db.01.p??", b"d.0001xx.tar.gz.md5", b"[[]*]", b"*[!a]",
];

#[test]
fn compiled_pattern_equals_the_memo_matcher_on_a_generated_corpus() {
    let mut rng = Rng(0x9a5_0002);
    let mut patterns: Vec<Vec<u8>> = EDGE_PATTERNS.iter().map(|p| p.to_vec()).collect();
    for _ in 0..1500 {
        patterns.push(random_bytes(&mut rng, 10, 0));
    }
    let mut pool: Vec<Vec<u8>> = (0..300)
        .map(|_| random_bytes(&mut rng, 10, NAME_FROM))
        .collect();
    pool.extend((0..60).map(|_| random_bytes(&mut rng, 6, 0)));
    pool.push(Vec::new());
    // long names (the probe's 91-byte volume names and longer, non-ASCII ones)
    pool.push([b"d.0001".as_slice(), &[b'x'; 81], b".pin"].concat());
    pool.push(random_bytes(&mut rng, 300, NAME_FROM));
    let (mut yes, mut no) = (0usize, 0usize);
    for pattern in &patterns {
        let mut names = pool.clone();
        names.extend((0..6).map(|_| name_for(&mut rng, pattern)));
        for fold_case in [false, true] {
            let compiled = Pattern::new(pattern, fold_case);
            let mut scratch = Vec::new();
            for name in &names {
                let want = oracle::fnmatch_bytes_case(pattern, name, fold_case);
                let got = compiled.matches(name, &mut scratch);
                assert_eq!(
                    got, want,
                    "pattern {pattern:x?} name {name:x?} fold_case {fold_case}"
                );
                if want {
                    yes += 1;
                } else {
                    no += 1;
                }
            }
        }
    }
    // the corpus reaches both answers often enough to compare them
    assert!(yes > 20_000 && no > 100_000, "yes {yes} no {no}");
}

#[test]
fn compiled_pattern_matches_long_names_and_many_stars() {
    let name = [b"d.0001".as_slice(), &[b'x'; 2000], b".pin"].concat();
    let pattern = [b"d.0001".as_slice(), &b"*x".repeat(40), b"*.p??"].concat();
    assert!(fnmatch_bytes_case(&pattern, &name, false));
    assert_eq!(
        fnmatch_bytes_case(&pattern, &name[..name.len() - 1], false),
        oracle::fnmatch_bytes_case(&pattern, &name[..name.len() - 1], false)
    );
    assert!(!fnmatch_bytes_case(b"d.0002*.p??", &name, false));
}
