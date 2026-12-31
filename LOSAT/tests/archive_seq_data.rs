//! The nucleotide `Seq-data` of the BLAST archive (outfmt 11) and of the search strategy file
//! (`-export_search_strategy`) packed four letters a byte (`ncbi2na`) or, through a table, two
//! (`ncbi4na`) (`LOSAT_X_ARCHPACK`, `src/report/archive/bioseq.rs`).
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless `LOSAT_X_ARCHPACK` is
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

use crate::support::nucl::random_bases;
use crate::support::{losat, scratch, write_fasta, LosatCommand, Run};

const OFF: (&str, &str) = ("LOSAT_X_ARCHPACK", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// A run of LOSAT with `switches`.
fn archive_run(args: &[&str], switches: &[(&str, &str)]) -> Run {
    losat()
        .vars(switches)
        .args(args)
        .args(["-outfmt", "11", "-num_threads", "1"])
        .run()
}

/// The counts (`ncbi2na`, `ncbi4na`) of the `[X_STATS] ARCHPACK ncbi2na=N ncbi4na=M` line of
/// `stderr`; (0, 0) when it has none.
fn archpack_counts(stderr: &str) -> (u64, u64) {
    let count = |word: &str| word.parse::<u64>().expect("a count");
    stderr
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] ARCHPACK ncbi2na="))
        .map_or((0, 0), |rest| {
            let (ncbi2na, ncbi4na) = rest.split_once(" ncbi4na=").expect("the ncbi4na count");
            (count(ncbi2na), count(ncbi4na))
        })
}

#[test]
fn the_archive_does_not_depend_on_the_switch() {
    let dir = scratch("losat-archpack");
    let long = random_bases(7, 403);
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
        .map(|length| {
            (
                format!("short{length}"),
                random_bases(length as u64, length),
            )
        })
        .collect();
    queries.push(("short_n".to_string(), b"ACGNT".to_vec()));
    queries.push(("long".to_string(), long.clone()));
    queries.push(("lower".to_string(), lower.clone()));
    queries.push(("ambiguous".to_string(), ambiguous.clone()));
    let subjects = [
        (
            "s_long",
            [random_bases(3, 50), long.clone(), random_bases(5, 51)].concat(),
        ),
        ("s_lower", lower),
        ("s_ambiguous", ambiguous),
    ];
    let query = dir.join("q.fa");
    let subject = dir.join("s.fa");
    write_fasta(query.clone(), &queries, 60);
    write_fasta(subject.clone(), &subjects, 60);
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
        let on = archive_run(&args_on, &[]);
        let off = archive_run(&args_off, &[OFF]);
        assert_eq!(on.code, Some(0), "{program}: {}", on.stderr);
        let archive = on.text();
        assert!(archive.contains("ncbi2na '"), "{program}: no ncbi2na");
        assert!(archive.contains("ncbi4na '"), "{program}: no ncbi4na");
        assert_eq!(on.code, off.code, "{program}");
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
            let (ncbi2na, ncbi4na) = archpack_counts(&archive_run(&args_on, &[STATS]).stderr);
            assert!(
                ncbi2na > 0,
                "{program}: the default packed no letter by four"
            );
            assert!(
                ncbi4na > 0,
                "{program}: the default packed no letter through the table"
            );
            let counts_off = archpack_counts(&archive_run(&args_off, &[STATS, OFF]).stderr);
            assert_eq!(
                counts_off,
                (0, 0),
                "{program}: =0 packed by four or the table"
            );
        }
    }
}
