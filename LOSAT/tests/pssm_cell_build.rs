//! `LOSAT_X_PSSMCELL` (on by default): the PSSM lookup table built in the final table's cells
//! (`algorithm/pssm_search/lookup.rs`, `XCellHits`), against `LOSAT_X_PSSMCELL=0`'s chain per
//! word. Every program that builds the table runs by default and with `=0`: psiblast at two rounds
//! (round 2 searches with the PSSM) and with `-phi_pattern` (its empty table), deltablast, tblastn
//! `-in_pssm`, and makeprofiledb (the `.loo` of a volume, at its default threshold and at
//! `-threshold -5`, a low threshold where most non-empty cells spill to chains); stdout, stderr,
//! the exit code and every file written are equal. With the `xstats` feature
//! (`cargo test --all-features`) the `[X_STATS] PSSMCELL tables=N chains=M` line of
//! `LOSAT_X_STATS` shows for psiblast, deltablast, tblastn `-in_pssm` and `-phi_pattern` that the
//! default built its tables from their cells (N > 0) and that `=0` built none so. makeprofiledb
//! exits before that line is written (`cli/main_entry.rs`): its `.loo` goes through the same
//! `ThinBackbone::new`, and is covered here by the byte comparison of the written files and by the
//! unit test `pssm_cells_and_chains_give_equal_makeprofiledb_tables`. The tables themselves are
//! compared cell by cell in the unit tests of `algorithm/pssm_search/lookup_tests.rs`.

use std::collections::BTreeMap;
use std::path::Path;
use std::process::{Command, Output, Stdio};

mod temp_support;
use temp_support::{empty_home, unique_dir};

const BIN: &str = env!("CARGO_BIN_EXE_losat");

/// `losat <program> <args>` from `cwd`, without the variables that change a run, with an empty
/// home, `LOSAT_X_PSSMCELL=0` where `chains`, and `LOSAT_X_STATS=1` where `stats`.
fn run(program: &str, args: &[&str], cwd: &Path, chains: bool, stats: bool) -> Output {
    let home = unique_dir("pssmcell-home");
    let mut command = Command::new(BIN);
    command.current_dir(cwd).arg(program).args(args);
    for (name, _) in std::env::vars() {
        if name.starts_with("LOSAT_X_")
            || name == "LOSAT_TIMING"
            || name.starts_with("NCBI")
            || name.starts_with("BLAST")
            || matches!(
                name.as_str(),
                "BATCH_SIZE" | "BL2SEQ_LEGACY" | "CHUNK_SIZE" | "PRE_FETCH_SEQS_LIMIT" | "OLD_FSC"
            )
        {
            command.env_remove(name);
        }
    }
    empty_home(&mut command, home.path());
    if chains {
        command.env("LOSAT_X_PSSMCELL", "0");
    }
    if stats {
        command.env("LOSAT_X_STATS", "1");
    }
    command
        .stdin(Stdio::null())
        .output()
        .expect("run LOSAT CLI")
}

/// The counts of the `[X_STATS] PSSMCELL tables=N chains=M` line of `stderr`; `None` without it.
fn pssm_cell_counts(stderr: &[u8]) -> Option<(u64, u64)> {
    String::from_utf8_lossy(stderr).lines().find_map(|line| {
        let counts = line.strip_prefix("[X_STATS] PSSMCELL tables=")?;
        let (tables, chains) = counts.split_once(" chains=")?;
        Some((tables.parse().ok()?, chains.parse().ok()?))
    })
}

/// A search run by default and with `=0` from `LOSAT/`: equal stdout, stderr and exit code (exit
/// code 0, a report); with `LOSAT_X_STATS`, the default's tables built from their cells (at least
/// `tables`) and none with `=0`.
fn assert_search_same(program: &str, args: &[&str], tables: u64) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let cells = run(program, args, root, false, false);
    let chains = run(program, args, root, true, false);
    assert_eq!(
        cells.status.code(),
        Some(0),
        "{program} {args:?}: {cells:?}"
    );
    assert!(!cells.stdout.is_empty(), "{program} {args:?}: no report");
    assert_eq!(
        (cells.status.code(), &cells.stdout, &cells.stderr),
        (chains.status.code(), &chains.stdout, &chains.stderr),
        "{program} {args:?}"
    );
    let cells = run(program, args, root, false, true);
    let chains = run(program, args, root, true, true);
    assert_eq!(
        (cells.status.code(), &cells.stdout),
        (chains.status.code(), &chains.stdout),
        "{program} {args:?} (LOSAT_X_STATS)"
    );
    assert_eq!(pssm_cell_counts(&chains.stderr), None, "{program} {args:?}");
    if cfg!(feature = "xstats") {
        let (made, _) = pssm_cell_counts(&cells.stderr)
            .unwrap_or_else(|| panic!("{program} {args:?}: no [X_STATS] PSSMCELL line"));
        assert!(
            made >= tables,
            "{program} {args:?}: {made} tables from cells"
        );
    }
}

// psiblast's second round searches with the PSSM of the first (`pssm_hooks::pssm_lookup`).
#[test]
fn psiblast_rounds_are_the_same_with_the_chains() {
    for outfmt in ["0", "6"] {
        assert_search_same(
            "psiblast",
            &[
                "-db",
                "tests/db_search/delta/dbs",
                "-query",
                "tests/db_search/delta/q_serpin.faa",
                "-num_iterations",
                "2",
                "-outfmt",
                outfmt,
                "-num_threads",
                "1",
            ],
            1,
        );
    }
}

// deltablast's PSSM, from the conserved domains of `-rpsdb`.
#[test]
fn deltablast_is_the_same_with_the_chains() {
    assert_search_same(
        "deltablast",
        &[
            "-db",
            "tests/db_search/delta/dbs",
            "-rpsdb",
            "tests/db_search/delta/deltatest",
            "-query",
            "tests/db_search/delta/q_serpin.faa",
            "-num_threads",
            "1",
        ],
        1,
    );
}

// tblastn `-in_pssm` (`algorithm/tblastn/in_pssm.rs`).
#[test]
fn tblastn_in_pssm_is_the_same_with_the_chains() {
    assert_search_same(
        "tblastn",
        &[
            "-db",
            "tests/db_search/tslice",
            "-in_pssm",
            "tests/fixtures/db_search/db.ps.asn.rnd.6.asn",
            "-evalue",
            "1000",
            "-outfmt",
            "6",
            "-num_threads",
            "1",
        ],
        1,
    );
}

// PHI-BLAST's table of no word (`phi_hooks`: an empty PSSM).
#[test]
fn psiblast_phi_pattern_is_the_same_with_the_chains() {
    assert_search_same(
        "psiblast",
        &[
            "-phi_pattern",
            "tests/fixtures/phi/ploop.pat",
            "-query",
            "tests/fasta/psiblast/tk.faa",
            "-db",
            "tests/db_search/paja",
            "-num_threads",
            "1",
        ],
        1,
    );
}

/// `bytes` of the file `name` with the build's date replaced by `<DATE>`: in a `.pin` file the
/// date field (its 4-byte length, then `Dec 25, 2026  1:07 PM` and NUL padding), in a stream the
/// `current time:` of a line; the other bytes as they are.
fn dated(name: &str, bytes: &[u8]) -> Vec<u8> {
    const MONTHS: [&[u8]; 12] = [
        b"Jan ", b"Feb ", b"Mar ", b"Apr ", b"May ", b"Jun ", b"Jul ", b"Aug ", b"Sep ", b"Oct ",
        b"Nov ", b"Dec ",
    ];
    if name.ends_with(".pin") {
        let field_length =
            |at: usize| u32::from_be_bytes(bytes[at - 4..at].try_into().unwrap()) as usize;
        let start = (4..bytes.len()).find(|&at| {
            MONTHS.iter().any(|month| bytes[at..].starts_with(month))
                && (16..=40).contains(&field_length(at))
                && at + field_length(at) <= bytes.len()
        });
        if let Some(start) = start {
            let mut out = bytes[..start - 4].to_vec();
            out.extend_from_slice(b"<DATE>");
            out.extend_from_slice(&bytes[start + field_length(start)..]);
            return out;
        }
        return bytes.to_vec();
    }
    String::from_utf8_lossy(bytes)
        .split_inclusive('\n')
        .map(|line| match line.find("current time: ") {
            Some(at) => format!("{}<DATE>\n", &line[..at]),
            None => line.to_string(),
        })
        .collect::<String>()
        .into_bytes()
}

/// makeprofiledb from `LOSAT/` of the profiles of `in/l_p3.lst` (named from `LOSAT/` by
/// `l_p3_losat.lst`) into `dir/db` with `args`: the exit code, the streams and every file the run
/// wrote (by name, dates masked), which it removes, so that each arm writes the same paths.
fn makeprofiledb(args: &[&str], chains: bool, dir: &Path) -> MadeProfiles {
    let out = dir.join("db");
    let mut all = vec![
        "-in",
        "tests/fixtures/makeprofiledb/l_p3_losat.lst",
        "-out",
        out.to_str().unwrap(),
    ];
    all.extend_from_slice(args);
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = run("makeprofiledb", &all, root, chains, false);
    let mut files = BTreeMap::new();
    for entry in std::fs::read_dir(dir).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().into_string().unwrap();
        let bytes = std::fs::read(entry.path()).unwrap();
        std::fs::remove_file(entry.path()).unwrap();
        files.insert(name.clone(), dated(&name, &bytes));
    }
    (
        output.status.code(),
        dated("stdout", &output.stdout),
        dated("stderr", &output.stderr),
        files,
    )
}

/// What a makeprofiledb run gave: its exit code, stdout, stderr and files by name.
type MadeProfiles = (Option<i32>, Vec<u8>, Vec<u8>, BTreeMap<String, Vec<u8>>);

// makeprofiledb's `.loo`: the table of a volume's profiles, each at its offset, at the default
// threshold and at `-threshold -5` (the first profile's negative threshold is clamped to 0), a
// low threshold where most non-empty cells spill to chains.
#[test]
fn makeprofiledb_is_the_same_with_the_chains() {
    for args in [&[][..], &["-threshold", "-5"][..]] {
        let dir = unique_dir("pssmcell-mkp");
        let cells = makeprofiledb(args, false, dir.path());
        let chains = makeprofiledb(args, true, dir.path());
        assert_eq!(
            cells.0,
            Some(0),
            "{args:?}: {}",
            String::from_utf8_lossy(&cells.2)
        );
        assert!(
            cells.3.contains_key("db.loo"),
            "{args:?}: {:?}",
            cells.3.keys()
        );
        assert_eq!(cells, chains, "{args:?}");
    }
}
