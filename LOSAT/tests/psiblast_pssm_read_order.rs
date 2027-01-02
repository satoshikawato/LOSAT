//! Where psiblast writes the messages of its PSSMs: NCBI makes each query's PSSM and its files after
//! the query's report, inside the query loop, and writes the epilog after the loop, so the last
//! query's messages come before outfmt 7's `# BLAST processed N queries` and before outfmt 0's
//! database statistics. NCBI's diagnostics go to `cerr`, which flushes `cout` first: the order shows
//! where both streams go to one file (a terminal, `2>&1`). The message here is that of a byte of the
//! query's title that `-out_pssm` replaces (NCBI BLAST+ 2.17.0's merged stream of the same runs has
//! it at the same places, 2027-01-03). `tests/db_search/ids/prd_mb.pal` holds Y (`gb|BBB00001.1|`, 100
//! letters), A (`gb|AAA00001.1|`, the best hit), B (`gb|BBB00001|`) and C: with `-max_target_seqs 1` no
//! report reads B. NCBI's lookup of B's id gives Y, too short for B's HSP, so NCBI's PSSMs warn
//! `Failed to retrieve sequence gb|BBB00001|` and leave B out; LOSAT's read B itself (line RG-ID E6).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:304-309 and 562

use crate::support::temp::empty_home;
use crate::support::{crate_dir, losat, scratch};
use std::process::Stdio;

/// `losat psiblast -db tests/db_search/ids/prd_mb` with the queries of
/// `tests/db_search/ids/prd_q3.faa` under titles with the byte 0xE9, one round, its PSSM,
/// `-max_target_seqs 1` and `-outfmt outfmt`, standard output and standard
/// error into one file
/// (`name` in a fresh temporary directory); returns that file's bytes.
fn merged(name: &str, outfmt: &str) -> String {
    let dir = scratch(&format!("losat-pssm-read-order-{name}"));
    let path = dir.join("merged");
    let file = std::fs::File::create(&path).unwrap();
    let records = std::fs::read(crate_dir().join("tests/db_search/ids/prd_q3.faa")).unwrap();
    let query = dir.join("q3.faa");
    let titled = records.split(|&byte| byte == b'\n').map(|line| match line {
        [b'>', ..] => b">q bad \xE9 title",
        _ => line,
    });
    std::fs::write(&query, titled.collect::<Vec<_>>().join(&b'\n')).unwrap();
    let mut command = losat();
    command
        .current_dir(crate_dir())
        .arg("psiblast")
        .args(["-db", "tests/db_search/ids/prd_mb"])
        .arg("-query")
        .arg(&query)
        .args(["-num_iterations", "1", "-save_pssm_after_last_round"])
        .arg("-out_pssm")
        .arg(dir.join("pssm"))
        .args([
            "-max_target_seqs",
            "1",
            "-outfmt",
            outfmt,
            "-num_threads",
            "1",
        ])
        .stdout(Stdio::from(file.try_clone().unwrap()))
        .stderr(Stdio::from(file));
    empty_home(&mut command, &dir);
    let status = command.status().expect("run LOSAT CLI");
    // The message quotes the title, with its byte.
    let text = String::from_utf8_lossy(&std::fs::read(&path).unwrap()).into_owned();
    assert!(status.success(), "{text}");
    assert!(!text.contains("Failed to retrieve sequence"), "{text}");
    text
}

/// The byte offsets of the lines of `text` that start with `prefix`.
fn lines_at(text: &str, prefix: &str) -> Vec<usize> {
    let mut at = Vec::new();
    let mut offset = 0;
    for line in text.split_inclusive('\n') {
        if line.starts_with(prefix) {
            at.push(offset);
        }
        offset += line.len();
    }
    at
}

const WARNING: &str = "Bad char [0xE9] in string at line 12";

#[test]
fn the_last_query_s_pssm_warning_comes_before_outfmt_7_s_count() {
    let text = merged("f7", "7 qseqid evalue");
    let warnings = lines_at(&text, WARNING);
    let count = lines_at(&text, "# BLAST processed 3 queries");
    let headers = lines_at(&text, "# PSIBLAST");
    assert_eq!(
        (warnings.len(), count.len(), headers.len()),
        (3, 1, 3),
        "{text}"
    );
    // Each query's warning follows its report and precedes the next query's header; the last
    // one precedes the epilog.
    assert!(
        headers[0] < warnings[0] && warnings[0] < headers[1],
        "{text}"
    );
    assert!(
        headers[1] < warnings[1] && warnings[1] < headers[2],
        "{text}"
    );
    assert!(headers[2] < warnings[2] && warnings[2] < count[0], "{text}");
}

#[test]
fn the_last_query_s_pssm_warning_comes_before_outfmt_0_s_database_statistics() {
    let text = merged("f0", "0");
    let warnings = lines_at(&text, WARNING);
    let footers = lines_at(&text, "Effective search space used:");
    let database = lines_at(&text, "  Database: ");
    assert_eq!((warnings.len(), footers.len()), (3, 3), "{text}");
    // The epilog's database block is the last `  Database: ` line.
    let epilog = *database.last().expect("the epilog's database block");
    assert!(footers[2] < warnings[2] && warnings[2] < epilog, "{text}");
    // Its two blank lines come after the warning (blast_format.cpp:2249).
    assert!(
        text[warnings[2]..epilog].starts_with(&format!("{WARNING}\nq bad \u{FFFD} title\n\n\n")),
        "{text}"
    );
}
