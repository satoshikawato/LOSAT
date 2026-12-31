//! The threads of an RPS search share a query's diagonals in ranges (`rps_search::wordfinder`):
//! rpsblast, rpstblastn and deltablast write the same bytes at 1, 2 and 16 threads. `rps_wide` has
//! 133,000 rows, three ranges for each of its queries' contexts, and its table in ascending lists or,
//! with the other `.loo`, not (the frozen rows hold both to NCBI's bytes); deltablast's domain
//! database has one range, its queries several contexts.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{empty_home, unique_dir, worker_log_if_unset, TempPath};

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// `rps_wide` unpacked, its `.loo` from `loo`.
fn wide(loo: &str) -> (TempPath, PathBuf) {
    let dir = unique_dir(&format!("rps_ranges_{loo}"));
    let packed = root().join("tests/db_search/rps");
    let parts = [
        "aux", "pdb", "phr", "pin", "pos", "pot", "psq", "ptf", "pto", "rps",
    ];
    let mut files: Vec<(String, &str)> = parts
        .iter()
        .map(|part| (format!("rps_wide.{part}.gz"), *part))
        .collect();
    files.push((format!("{loo}.loo.gz"), "loo"));
    for (file, part) in files {
        let packed = std::fs::File::open(packed.join(file)).unwrap();
        let mut bytes = Vec::new();
        flate2::read::MultiGzDecoder::new(packed)
            .read_to_end(&mut bytes)
            .unwrap();
        std::fs::write(dir.join(format!("rps_wide.{part}")), bytes).unwrap();
    }
    let base = dir.join("rps_wide");
    (dir, base)
}

/// The report of `losat` with `args` on `threads` threads.
fn report(args: &[&str], threads: &str) -> Vec<u8> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    empty_home(&mut command, root());
    let _log = worker_log_if_unset(&mut command, "rps_ranges");
    let output = command
        .current_dir(root())
        .env_remove("BLASTDB")
        .env_remove("BATCH_SIZE")
        .args(args)
        .args(["-num_threads", threads])
        .output()
        .expect("runs losat");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "{args:?}: {stderr}");
    output.stdout
}

fn same_at_every_thread_count(args: &[&str]) -> Vec<u8> {
    let one = report(args, "1");
    assert!(one.iter().filter(|&&byte| byte == b'\n').count() > 1);
    for threads in ["2", "16"] {
        assert!(
            report(args, threads) == one,
            "{args:?} -num_threads {threads}"
        );
    }
    one
}

#[test]
fn a_volume_of_several_ranges_is_reported_alike_at_every_thread_count() {
    let (_wide_dir, ascending) = wide("rps_wide");
    let (_other_dir, unordered) = wide("rps_wide_ug");
    for (program, query) in [
        ("rpsblast", "tests/fasta/rps/wide.faa"),
        ("rpstblastn", "tests/fasta/rps/wide.fna"),
    ] {
        for window in ["40", "0"] {
            let of = |db: &Path| {
                let db = db.to_str().unwrap();
                same_at_every_thread_count(&[
                    program,
                    "-db",
                    db,
                    "-query",
                    query,
                    "-comp_based_stats",
                    "0",
                    "-window_size",
                    window,
                    "-outfmt",
                    "6",
                ])
            };
            assert!(of(&ascending) == of(&unordered), "{program} {window}");
        }
    }
}

#[test]
fn deltablasts_domain_search_is_reported_alike_at_every_thread_count() {
    let of_domains = [
        "deltablast",
        "-db",
        "tests/db_search/delta/dbs",
        "-rpsdb",
        "tests/db_search/delta/deltatest",
        "-query",
        "tests/db_search/delta/q_serpin.faa",
        "-show_domain_hits",
        "-outfmt",
        "7",
    ];
    same_at_every_thread_count(&of_domains);
}
