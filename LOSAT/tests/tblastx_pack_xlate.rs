//! TBLASTX's preliminary frames of a subject held as 2-bit bases read from its packed bytes
//! (`LOSAT_X_TBXPACKXLATE`, `src/algorithm/tblastx/x_packed_translate.rs`, in the windows of
//! `x_frames_on_pool`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
//! NCBI translates the subject of the preliminary search from its compressed bytes. The switch (of
//! the strict set: on unless it is `0`) must change nothing a user sees: every test compares the
//! report and the messages of the default with those of `LOSAT_X_TBXPACKXLATE=0` at one and four
//! threads, and the `[X_STATS] TBNXLATESIMD` line, which counts the codons read from packed bytes,
//! tells that the path ran by default and did not run with `=0`. Three tests also compare with what
//! NCBI BLAST+ 2.17.0 wrote.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;

const LETTERS: (&str, &str) = ("LOSAT_X_TBXPACKXLATE", "0");
const ONE_PASS: (&str, &str) = ("LOSAT_X_TBXFRAMEPAR", "0");

fn engine() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// The binary, run from `LOSAT/`, with `variables` as its only `LOSAT_*` variables, except
/// `LOSAT_BLASTX_WORKER_LOG` (a build with the worker probe writes to that file as soon as a pool
/// starts, and it selects nothing).
fn losat(variables: &[(&str, &str)]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
        .current_dir(engine())
        .envs(variables.iter().copied());
    command
}

/// One TBLASTX run; returns the report, the standard error without the `[X_STATS]` lines, and the
/// codons read from packed bytes (by the vector loop, by the others), none without the line.
fn tblastx(
    args: &[&str],
    threads: usize,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String, Option<[u64; 2]>) {
    let mut command = losat(variables);
    let _log = temp_support::worker_log_if_unset(&mut command, "tblastx_pack_xlate");
    let output = command
        .arg("tblastx")
        .args(args)
        .args(["-num_threads", &threads.to_string()])
        .env("LOSAT_X_STATS", "1")
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "{args:?} {threads} {variables:?}: {stderr}"
    );
    let (stats, messages): (Vec<&str>, Vec<&str>) = stderr
        .lines()
        .partition(|line| line.starts_with("[X_STATS]"));
    let codons = stats
        .iter()
        .find(|line| line.starts_with("[X_STATS] TBNXLATESIMD "))
        .map(|line| {
            ["codons_vector=", "codons_scalar="].map(|field| {
                line.split_whitespace()
                    .find_map(|word| word.strip_prefix(field))
                    .unwrap_or_else(|| panic!("no {field} in {line}"))
                    .parse()
                    .expect("a number")
            })
        });
    (output.stdout, messages.join("\n"), codons)
}

/// Whether a vector loop runs here: AVX2, or the 128-bit loop (SSSE3 and SSE4.1).
fn vector_cpu() -> bool {
    #[cfg(target_arch = "x86_64")]
    return std::arch::is_x86_feature_detected!("avx2")
        || (std::arch::is_x86_feature_detected!("ssse3")
            && std::arch::is_x86_feature_detected!("sse4.1"));
    #[cfg(not(target_arch = "x86_64"))]
    return false;
}

/// Runs the search with the switch on and off at one and four threads: one report, the same
/// messages, as many codons read from packed bytes at either thread count by default and none with
/// `=0`. Returns the report and those codons.
fn same_report_from_the_bytes(label: &str, args: &[&str]) -> (Vec<u8>, u64) {
    let (report, messages, codons) = tblastx(args, 1, &[]);
    assert!(!report.is_empty(), "{label}: a report");
    let [vector, scalar] = codons.unwrap_or_else(|| panic!("{label}: no packed codons"));
    assert_eq!(vector > 0, vector_cpu(), "{label}: {vector} {scalar}");
    for (threads, variables, want) in [
        (4, &[][..], codons),
        (1, &[LETTERS][..], None),
        (4, &[LETTERS][..], None),
    ] {
        let label = format!("{label}, {threads} threads, {variables:?}");
        let (other, other_messages, other_codons) = tblastx(args, threads, variables);
        assert!(other == report, "{label}: the report differs");
        assert_eq!(other_messages, messages, "{label}: messages");
        assert_eq!(other_codons, want, "{label}: codons");
    }
    (report, vector + scalar)
}

fn fixture(name: &str) -> Vec<u8> {
    let frozen = std::fs::read(engine().join("tests/fixtures").join(name)).unwrap();
    temp_support::expected_losat_bytes(frozen)
}

/// The rows of a tabular report, without its `#` lines.
fn rows(report: &[u8]) -> Vec<&[u8]> {
    report
        .split(|&byte| byte == b'\n')
        .filter(|line| !line.is_empty() && line[0] != b'#')
        .collect()
}

fn letters(name: &str) -> Vec<u8> {
    std::fs::read_to_string(engine().join("tests/fasta").join(name))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect()
}

fn write_record(file: &Path, defline: &str, letters: &[u8]) {
    let mut text = format!(">{defline}\n").into_bytes();
    for line in letters.chunks(70) {
        text.extend_from_slice(line);
        text.push(b'\n');
    }
    std::fs::write(file, text).unwrap();
}

fn make_database(subject: &str, db: &str) {
    let made = losat(&[])
        .args(["makeblastdb", "-dbtype", "nucl", "-in", subject, "-out", db])
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(
        made.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&made.stderr)
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
/// The MelaMJNV genome against the MlPMNV genome (`-subject`, two windows): NCBI's report (row
/// `tblastx.lc.7` of `tests/outfmt0_manifest.tsv`). Every codon of the subject is read from its
/// bytes, once a query batch.
#[test]
fn a_genome_subject_gives_ncbi_report() {
    let subject = "tests/fasta/LC738875.fasta";
    let query = "tests/fasta/LC738874.fasta";
    let args = ["-query", query, "-subject", subject, "-outfmt", "7"];
    let (report, codons) = same_report_from_the_bytes("tblastx.lc.7", &args);
    assert!(
        report == fixture("outfmt0/tblastx.lc.7.out"),
        "report differs from NCBI's"
    );
    let of_subject = letters("LC738875.fasta").len() as u64 - 2;
    assert_eq!(codons % of_subject, 0, "{codons} codons");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
/// A database of two volumes of short sequences: NCBI's report (row `db.col.n5m.tbx.6` of
/// `tests/db_search_manifest/tblastx.tsv`).
#[test]
fn a_database_gives_ncbi_report() {
    let query = "tests/db_search/taxfilter/q.fna";
    let db = "tests/db_search/coldb/n5m";
    let args = ["-query", query, "-db", db, "-outfmt", "6"];
    let (report, _) = same_report_from_the_bytes("db.col.n5m.tbx.6", &args);
    assert!(
        report == fixture("db_search/db.col.n5m.tbx.6.out"),
        "report differs from NCBI's"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:999-1002,1022-1037
/// The codon tables are those of `-db_gencode`. Code 4 gives the rows of NCBI's database search
/// (`tblastx.code4.7.db.out`), from the database and from the FASTA file; code 11 has the codons of
/// code 1, so its rows are those of code 1.
#[test]
fn the_codon_tables_are_those_of_the_genetic_code() {
    let dir = temp_support::unique_dir("tblastx_pack_xlate_code");
    let db = dir.path().join("subject");
    let db = db.to_str().unwrap();
    let query = "tests/fasta/outfmt0/tblastx_code4_query.fasta";
    let subject = "tests/fasta/outfmt0/tblastx_code4_subject.fasta";
    make_database(subject, db);
    let run = |source: [&str; 2], code: &str| {
        let args = [
            &["-query", query, "-outfmt", "7", "-query_gencode", "4"][..],
            &source,
            &["-db_gencode", code],
        ]
        .concat();
        same_report_from_the_bytes(&format!("{source:?} code {code}"), &args).0
    };
    let ncbi = fixture("outfmt0/tblastx.code4.7.db.out");
    let mut of_code = Vec::new();
    for source in [["-db", db], ["-subject", subject]] {
        let code4 = run(source, "4");
        assert!(rows(&code4) == rows(&ncbi), "{source:?}: NCBI's rows");
        let code11 = run(source, "11");
        assert!(rows(&code11) != rows(&ncbi), "{source:?}: another code");
        of_code.push(code11);
    }
    let code1 = run(["-db", db], "1");
    assert!(rows(&of_code[0]) == rows(&code1), "codes 1 and 11");
    assert!(rows(&of_code[1]) == rows(&code1), "codes 1 and 11");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-474
/// A subject of two windows with N blocks (one across the border of the windows) and IUPAC codes,
/// from a database and as a FASTA file: the preliminary stage reads the resolved bases from the
/// packed bytes, the re-evaluation the letters. With `LOSAT_X_TBXFRAMEPAR=0`, and for a subject
/// that keeps its letters (`-lcase_masking`), no packed byte is read and the rows are the same.
#[test]
fn a_subject_with_ambiguous_letters_gives_the_same_report() {
    let dir = temp_support::unique_dir("tblastx_pack_xlate");
    let file = |name: &str| -> PathBuf { dir.path().join(name) };
    let (query, subject, db) = (file("q.fna"), file("s.fna"), file("sdb"));
    write_record(&query, "mje6k", &letters("MjeNMV.fasta")[..6000]);
    let mut mela = letters("MelaMJNV.fasta");
    mela.make_ascii_uppercase();
    let codes = b"NRYKMSWBDHV";
    for (n, at) in (1_000..mela.len()).step_by(997).enumerate() {
        mela[at] = codes[n % codes.len()];
    }
    for (start, length) in [(20_000, 300), (196_500, 250)] {
        mela[start..start + length].fill(b'N');
    }
    write_record(&subject, "mela MelaMJNV with ambiguity codes", &mela);
    let [query, subject, db] = [&query, &subject, &db].map(|path| path.to_str().unwrap());
    make_database(subject, db);
    for source in [["-subject", subject], ["-db", db]] {
        let args = [&["-query", query, "-outfmt", "6"][..], &source].concat();
        let (report, _) = same_report_from_the_bytes(source[0], &args);
        let (one_pass, _, codons) = tblastx(&args, 1, &[ONE_PASS]);
        assert!(one_pass == report, "{}: the one pass", source[0]);
        assert_eq!(codons, None, "{}: the one pass reads letters", source[0]);
        if source[0] == "-subject" {
            let args = [&args[..], &["-lcase_masking"]].concat();
            let (kept, _, codons) = tblastx(&args, 1, &[]);
            assert!(kept == report, "a subject that keeps its letters");
            assert_eq!(codons, None, "a subject that keeps its letters");
        }
    }
}
