//! LOSAT's one warning of a `taxdb.btd` that is shorter than its `taxdb.bti` says, against NCBI's
//! frozen output, which holds a post of it at each lookup of the last taxid (AGENTS.md rule 3,
//! damaged input). The rule of `losat_wording.without_short_btd` for the Rust tests, and the place
//! too: the warning stands where NCBI's first post does.
#![allow(
    dead_code,
    clippy::duplicate_mod,
    reason = "each test file that declares this module uses a different subset of it, and the suites load it through several #[path] files"
)]

/// How the warning begins after its severity and prefix (`SHORT_BTD` of `src/seqdb/taxdb.rs`).
pub const SHORT_BTD: &str =
    "The taxonomy database is damaged or its two files are of different releases";

/// NCBI's post after its severity and prefix.
const NCBI_TEXT: &[u8] = b"Error: Offset error at end of taxdb file.\n";

fn find(bytes: &[u8], text: &[u8]) -> Option<usize> {
    bytes.windows(text.len()).position(|part| part == text)
}

/// The number of LOSAT's warnings in `losat`.
pub fn short_btd_warnings(losat: &[u8]) -> usize {
    losat
        .windows(SHORT_BTD.len())
        .filter(|part| *part == SHORT_BTD.as_bytes())
        .count()
}

/// What LOSAT writes where NCBI wrote `ncbi`: the one warning of `losat` (LOSAT's output) in the
/// place of NCBI's first post, with that post's prefix, and nothing in the place of its other posts.
/// `ncbi` as it is where NCBI posts nothing or where `losat` does not hold exactly one warning with
/// that prefix, so that a comparison with `losat` fails unless neither says anything.
pub fn expected_short_btd(ncbi: &[u8], losat: &[u8]) -> Vec<u8> {
    let warned = || {
        let before = &ncbi[..find(ncbi, NCBI_TEXT)?];
        let severity = b"Error: ";
        let start = before
            .windows(severity.len())
            .rposition(|part| part == severity)?;
        // `[blastp] `, or nothing for blast_formatter and the maskers.
        let prefix = &before[start + severity.len()..];
        let post = [severity, prefix, NCBI_TEXT].concat();
        let head = [b"Warning: ", prefix, SHORT_BTD.as_bytes()].concat();
        let at = find(losat, &head).filter(|_| short_btd_warnings(losat) == 1)?;
        let end = at + find(&losat[at..], b"\n")? + 1;
        let mut expected = [&ncbi[..start], &losat[at..end]].concat();
        let mut rest = &ncbi[start + post.len()..];
        while let Some(next) = find(rest, &post) {
            expected.extend_from_slice(&rest[..next]);
            rest = &rest[next + post.len()..];
        }
        expected.extend_from_slice(rest);
        Some(expected)
    };
    warned().unwrap_or_else(|| ncbi.to_vec())
}
