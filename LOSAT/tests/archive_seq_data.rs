//! The nucleotide `Seq-data` of the BLAST archive (outfmt 11) and of the search strategy file
//! (`-export_search_strategy`) packed four letters a byte (`ncbi2na`) or, through a table, two
//! (`ncbi4na`) (`LOSAT_X_ARCHPACK`, `core/src/report/archive/bioseq.rs`).
//!
//! The switch is in the strict set (`core/src/utils/xswitch.rs`): it is on unless `LOSAT_X_ARCHPACK` is
//! `0`, which packs one letter at a time. It acts on every nucleotide Bioseq the archive and the
//! strategy file write, so each search below runs its new path: the archive holds `ncbi2na`
//! (records of A, C, G and T in either case) and `ncbi4na` (records with another letter). The
//! property under test is that the archive, the strategy file, the messages and the exit status do
//! not depend on the switch: BLASTN and TBLASTX with `-subject`, whose queries and subjects are
//! all Bioseqs of the archive, of lengths 1 to 9 around each group of four letters and longer, in
//! upper and lower case (`-lcase_masking`), with ambiguity codes. With the `xstats` feature
//! (`cargo test --all-features`) the `[X_STATS] ARCHPACK ncbi2na=N ncbi4na=M` line shows that the
//! default packs the letters of the `ncbi2na` records four a byte (N above 0) and those of the
//! `ncbi4na` records through the table (M above 0), and that `=0` does neither (no line).

use std::path::Path;
use std::process::{Command, Output};

mod temp_support;

const OFF: (&str, &str) = ("LOSAT_X_ARCHPACK", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// A FASTA file of `records` (title, letters) at `path`.
fn write_fasta<T: AsRef<str>>(path: &Path, records: &[(T, Vec<u8>)]) {
    let mut text = Vec::new();
    for (title, letters) in records {
        text.extend_from_slice(format!(">{}\n", title.as_ref()).as_bytes());
        for line in letters.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(path, text).expect("write FASTA");
}

/// A run of LOSAT with no `LOSAT_*` variable of the test's environment, and `switches`.
fn losat(args: &[&str], switches: &[(&str, &str)]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    command
        .envs(switches.iter().copied())
        .args(args)
        .args(["-outfmt", "11", "-num_threads", "1"])
        .output()
        .expect("run LOSAT")
}

/// The counts (`ncbi2na`, `ncbi4na`) of the `[X_STATS] ARCHPACK ncbi2na=N ncbi4na=M` line of
/// `stderr`; (0, 0) when it has none.
fn archpack_counts(stderr: &[u8]) -> (u64, u64) {
    let count = |word: &str| word.parse::<u64>().expect("a count");
    String::from_utf8_lossy(stderr)
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] ARCHPACK ncbi2na="))
        .map_or((0, 0), |rest| {
            let (ncbi2na, ncbi4na) = rest.split_once(" ncbi4na=").expect("the ncbi4na count");
            (count(ncbi2na), count(ncbi4na))
        })
}

/// Letters of A, C, G and T from a fixed sequence (xorshift), `length` of them.
fn letters(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        })
        .collect()
}

#[test]
fn the_archive_does_not_depend_on_the_switch() {
    let dir = temp_support::unique_dir("losat-archpack");
    let long = letters(7, 403);
    let mut lower = long.clone();
    lower[100..161].make_ascii_lowercase();
    let mut ambiguous = long.clone();
    for (at, letter) in [
        (0, b'N'),
        (41, b'R'),
        (77, b'M'),
        (99, b's'),
        (123, b'W'),
        (150, b'B'),
        (181, b'd'),
        (202, b'y'),
        (250, b'H'),
        (301, b'V'),
        (402, b'K'),
    ] {
        ambiguous[at] = letter;
    }
    let mut queries: Vec<(String, Vec<u8>)> = (1..=9)
        .map(|length| (format!("short{length}"), letters(length as u64, length)))
        .collect();
    queries.push(("short_n".to_string(), b"ACGNT".to_vec()));
    queries.push(("long".to_string(), long.clone()));
    queries.push(("lower".to_string(), lower.clone()));
    queries.push(("ambiguous".to_string(), ambiguous.clone()));
    let subjects = [
        (
            "s_long",
            [letters(3, 50), long.clone(), letters(5, 51)].concat(),
        ),
        ("s_lower", lower),
        ("s_ambiguous", ambiguous),
    ];
    let query = dir.join("q.fa");
    let subject = dir.join("s.fa");
    write_fasta(&query, &queries);
    write_fasta(&subject, &subjects);
    let (query, subject) = (query.to_str().unwrap(), subject.to_str().unwrap());
    for program in ["blastn", "tblastx"] {
        let strategy_on = dir.join(format!("{program}-on.asn"));
        let strategy_off = dir.join(format!("{program}-off.asn"));
        let args = [
            program,
            "-query",
            query,
            "-subject",
            subject,
            "-lcase_masking",
            "-export_search_strategy",
        ];
        let args_on = [&args[..], &[strategy_on.to_str().unwrap()]].concat();
        let args_off = [&args[..], &[strategy_off.to_str().unwrap()]].concat();
        let on = losat(&args_on, &[]);
        let off = losat(&args_off, &[OFF]);
        assert!(
            on.status.success(),
            "{program}: {}",
            String::from_utf8_lossy(&on.stderr)
        );
        let archive = String::from_utf8_lossy(&on.stdout);
        assert!(archive.contains("ncbi2na '"), "{program}: no ncbi2na");
        assert!(archive.contains("ncbi4na '"), "{program}: no ncbi4na");
        assert_eq!(on.status.code(), off.status.code(), "{program}");
        assert!(on.stdout == off.stdout, "{program}: the archive differs");
        assert_eq!(on.stderr, off.stderr, "{program}");
        let strategy = std::fs::read(&strategy_on).expect("read the strategy file");
        let text = String::from_utf8_lossy(&strategy);
        assert!(
            text.contains("ncbi2na '"),
            "{program}: strategy, no ncbi2na"
        );
        assert!(
            text.contains("ncbi4na '"),
            "{program}: strategy, no ncbi4na"
        );
        assert!(
            strategy == std::fs::read(&strategy_off).expect("read the strategy file"),
            "{program}: the strategy file differs"
        );
        if cfg!(feature = "xstats") {
            let (ncbi2na, ncbi4na) = archpack_counts(&losat(&args_on, &[STATS]).stderr);
            assert!(
                ncbi2na > 0,
                "{program}: the default packed no letter by four"
            );
            assert!(
                ncbi4na > 0,
                "{program}: the default packed no letter through the table"
            );
            let counts_off = archpack_counts(&losat(&args_off, &[STATS, OFF]).stderr);
            assert_eq!(
                counts_off,
                (0, 0),
                "{program}: =0 packed by four or the table"
            );
        }
    }
}
