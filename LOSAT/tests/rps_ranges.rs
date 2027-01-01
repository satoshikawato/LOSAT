//! The threads of an RPS search share a query's diagonals in ranges (`rps_search::wordfinder`) and
//! then its profiles (`rps_search::shares`): rpsblast, rpstblastn and deltablast write the same
//! bytes at 1, 2 and 16 threads. `rps_wide` has 133,000 rows, three ranges for each of its queries'
//! contexts, and its table in ascending lists or, with the other `.loo`, not (the frozen rows hold
//! both to NCBI's bytes); deltablast's domain database has one range, its queries several contexts.

use std::io::Read;
use std::path::{Path, PathBuf};

use crate::support::temp::empty_home;
use crate::support::{losat, unique_dir, LosatCommand, TempPath};

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// `parts` of the database `name` of `tests/db_search/rps` unpacked, its `.loo` from `loo`.
fn unpacked(name: &str, parts: &[&str], loo: &str) -> (TempPath, PathBuf) {
    let dir = unique_dir(&format!("rps_ranges_{loo}"));
    let packed = root().join("tests/db_search/rps");
    let mut files: Vec<(String, &str)> = parts
        .iter()
        .map(|part| (format!("{name}.{part}.gz"), *part))
        .collect();
    files.push((format!("{loo}.loo.gz"), "loo"));
    for (file, part) in files {
        let packed = std::fs::File::open(packed.join(file)).unwrap();
        let mut bytes = Vec::new();
        flate2::read::MultiGzDecoder::new(packed)
            .read_to_end(&mut bytes)
            .unwrap();
        std::fs::write(dir.join(format!("{name}.{part}")), bytes).unwrap();
    }
    let base = dir.join(name);
    (dir, base)
}

const PARTS: [&str; 10] = [
    "aux", "pdb", "phr", "pin", "pos", "pot", "psq", "ptf", "pto", "rps",
];

/// `rps_wide` unpacked, its `.loo` from `loo`.
fn wide(loo: &str) -> (TempPath, PathBuf) {
    unpacked("rps_wide", &PARTS, loo)
}

/// The report of `losat` with `args` on `threads` threads.
fn report(args: &[&str], threads: &str) -> Vec<u8> {
    let mut command = losat();
    empty_home(&mut command, root());
    command.current_dir(root()).args(args).threads(threads);
    command.ok().stdout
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

// The three domains align with each copy of the serpin in the query, so the gapped stage and every
// form of the traceback have profiles to share out.
#[test]
fn a_query_with_alignments_of_several_profiles_is_reported_alike_at_every_thread_count() {
    let dir = unique_dir("rps_ranges_profiles");
    let serpin = std::fs::read_to_string(root().join("tests/db_search/delta/q_serpin.faa"));
    let serpin = serpin.unwrap();
    let letters: String = serpin.lines().skip(1).collect();
    let query = dir.join("copies.faa");
    std::fs::write(&query, format!(">copies\n{}\n", letters.repeat(4))).unwrap();
    let forms = [
        &["-comp_based_stats", "0"][..],
        &["-comp_based_stats", "1"],
        &["-comp_based_stats", "1", "-use_sw_tback"],
    ];
    for form in forms {
        let mut args = vec!["rpsblast", "-db", "tests/db_search/delta/deltatest"];
        args.extend(["-query", query.to_str().unwrap(), "-outfmt", "6"]);
        args.extend(form);
        let report = String::from_utf8(same_at_every_thread_count(&args)).unwrap();
        let profiles: std::collections::BTreeSet<&str> = (report.lines())
            .filter_map(|line| line.split('\t').nth(1))
            .collect();
        assert_eq!(profiles.len(), 3, "{form:?}");
        assert!(report.lines().count() >= 12, "{form:?}");
    }
}

// blast_extend.c:167-178, blast_extend.h:57-60: with this window the second query's hits have offsets
// above 2^30 in the diagonal table, where NCBI's signed field of 31 bits reads back negative and its
// two-hit finder drops them: a bug that LOSAT does not copy (PD-LOSAT-NCBI-DEFECTS).
#[test]
fn a_window_just_below_2p29_loses_no_hit_of_a_batchs_second_query() {
    let (_dir, db) = unpacked("rps_mini", &PARTS, "rps_mini");
    let of = |window: &str, threads: &str| {
        let query = "tests/fasta/rps/window_2p29.faa";
        let db = db.to_str().unwrap();
        let args = [
            "rpsblast",
            "-db",
            db,
            "-query",
            query,
            "-comp_based_stats",
            "0",
            "-outfmt",
            "6",
            "-window_size",
            window,
        ];
        String::from_utf8(report(&args, threads)).unwrap()
    };
    let default = of("40", "1");
    assert!(default.lines().any(|line| line.starts_with("far2000\t")));
    for threads in ["1", "4"] {
        assert_eq!(of("536870000", threads), default, "{threads} threads");
    }
}
