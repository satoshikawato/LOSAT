//! tblastn's units of a long packed subject translate the residues they read
//! (`LOSAT_X_TBNUNITXLATE`, in the strict set; `src/algorithm/tblastn/x_subject_translate.rs`),
//! on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
//! NCBI translates the six frames of a subject and each unit reads its chunk of a frame. With the
//! switch, the plan of a packed subject of 786,429 bases or more (its residues do not fit the
//! 1.5 MiB buffer a thread keeps) made for its use alone (the search keeps no plan of it: fewer
//! than four query batches, or a plan over the 256 MiB of kept plans, `XSubjectSide::keeps`) has no
//! residues, and each unit translates those of its chunk (and a margin) into a buffer of its query
//! batch, so the report does not depend on the switch. It is on by default and off with
//! `LOSAT_X_TBNUNITXLATE=0`. This test compares the reports and reads the
//! `[X_STATS] TBNUNITXLATE plans= units= residues= buffers= freed=` line.
//!
//! The query is the first protein of `tests/fasta/PemoMJNVA.faa`. The subjects are eleven copies of
//! `tests/fasta/MelaMJNV.fasta`, forward and reverse complement in turn (one long subject), three
//! copies (a middle one, whose frames are shorter than 1 MiB each), the first 100,000 bases of the
//! genome (in a database, in one 256 KiB block with the middle one) and the genome once more (two
//! short ones, whose plans keep their frames). A `-db` search of the same subjects (`losat
//! makeblastdb`) reads the first two before their plans and translates them in their units, as the
//! `-subject` search does.

use std::path::{Path, PathBuf};
use std::process::Command;

/// The query file and the subject file (written once per test process), and the lengths of
/// the long and the middle subject.
fn inputs() -> &'static (PathBuf, PathBuf, [usize; 2]) {
    static FILES: std::sync::OnceLock<(PathBuf, PathBuf, [usize; 2])> = std::sync::OnceLock::new();
    FILES.get_or_init(|| {
        let fasta = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta");
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("tblastn_unit_xlate");
        std::fs::create_dir_all(&dir).expect("work directory");
        let pid = std::process::id();
        let text = std::fs::read_to_string(fasta.join("PemoMJNVA.faa")).expect("query file");
        let second = text[1..].find('>').map_or(text.len(), |at| at + 1);
        let query = dir.join(format!("one.{pid}.faa"));
        std::fs::write(&query, &text[..second]).expect("query file");
        let genome: Vec<u8> = std::fs::read_to_string(fasta.join("MelaMJNV.fasta"))
            .expect("subject file")
            .lines()
            .filter(|line| !line.starts_with('>'))
            .flat_map(|line| line.trim().bytes())
            .collect();
        let reverse: Vec<u8> = genome
            .iter()
            .rev()
            .map(|&base| match base.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            })
            .collect();
        let copies = |count: usize| -> Vec<u8> {
            (0..count)
                .flat_map(|copy| {
                    if copy % 2 == 0 { &genome } else { &reverse }
                        .iter()
                        .copied()
                })
                .collect()
        };
        let (long, middle) = (copies(11), copies(3));
        assert!(long.len() / 3 + 2 >= 1 << 20, "{} bases", long.len());
        assert!(genome.len() < 786_429 && (786_429..3_145_722).contains(&middle.len()));
        let stored = |bases: usize| bases / 4 + 1;
        assert!(stored(middle.len()) + stored(100_000) <= 256 << 10);
        let mut file = Vec::new();
        for (name, bases) in [
            ("long", &long[..]),
            ("middle", &middle[..]),
            ("part", &genome[..100_000]),
            ("genome", &genome[..]),
        ] {
            file.extend_from_slice(format!(">{name}\n").as_bytes());
            for line in bases.chunks(80) {
                file.extend_from_slice(line);
                file.push(b'\n');
            }
        }
        let subject = dir.join(format!("subjects.{pid}.fna"));
        std::fs::write(&subject, file).expect("subject file");
        (query, subject, [long.len(), middle.len()])
    })
}

/// One TBLASTN run (`-outfmt 6` on standard output) with `variables` and `LOSAT_X_STATS` as its
/// only `LOSAT_*` variables, except `LOSAT_BLASTX_WORKER_LOG`: a build with the worker probe
/// (`--all-features`) writes to that file as soon as a pool starts, so the caller's value is
/// kept, or a file of the tests is named. Returns the report and the standard error.
fn tblastn(threads: usize, variables: &[(&str, &str)]) -> (Vec<u8>, String) {
    tblastn_of(
        ["-subject".as_ref(), inputs().1.as_os_str()],
        threads,
        variables,
    )
}

/// `tblastn` with the subjects named by `subjects` (`-subject` or `-db` and the path).
fn tblastn_of(
    subjects: [&std::ffi::OsStr; 2],
    threads: usize,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String) {
    const WORKER_LOG: &str = "LOSAT_BLASTX_WORKER_LOG";
    let (query, _, _) = inputs();
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let name_text = name.to_string_lossy();
        if name_text.starts_with("LOSAT_") && name_text != WORKER_LOG {
            command.env_remove(name);
        }
    }
    if std::env::var_os(WORKER_LOG).is_none() {
        command.env(WORKER_LOG, query.with_file_name("worker.log"));
    }
    let output = command
        .arg("tblastn")
        .arg("-query")
        .arg(query)
        .args(subjects)
        .args(["-outfmt", "6", "-num_threads", &threads.to_string()])
        .env("LOSAT_X_STATS", "1")
        .envs(variables.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{variables:?}: {stderr}");
    (output.stdout, stderr)
}

/// The fields of the one line that starts with `prefix`; `None` without the line.
fn fields<const N: usize>(stderr: &str, prefix: &str, names: [&str; N]) -> Option<[u64; N]> {
    let lines: Vec<_> = stderr
        .lines()
        .filter(|line| line.starts_with(prefix))
        .collect();
    assert!(lines.len() <= 1, "one line per process:\n{stderr}");
    let line = lines.first()?;
    Some(names.map(|field| {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {line}"))
            .parse()
            .expect("a number")
    }))
}

fn stats(stderr: &str) -> Option<[u64; 3]> {
    fields(
        stderr,
        "[X_STATS] TBNUNITXLATE ",
        ["plans", "units", "residues"],
    )
}

/// The units' buffers made and freed: every buffer made is freed at the end of the query batch's
/// preliminary stage, and one thread makes one for the batch.
fn assert_buffers_freed(stderr: &str, threads: usize, what: &str) {
    let [made, freed] = fields(stderr, "[X_STATS] TBNUNITXLATE ", ["buffers", "freed"])
        .unwrap_or_else(|| panic!("{what}: no TBNUNITXLATE line"));
    assert!(made >= 1, "{what}: no buffer made");
    assert_eq!(freed, made, "{what}: buffers left in the pool");
    if threads == 1 {
        assert_eq!(made, 1, "{what}: one thread, one buffer");
    }
}

/// The residues the six units of a subject of `length` bases with one chunk per frame read: each
/// frame's residues and its end sentinel.
fn unit_residues(length: usize) -> u64 {
    (0..3).map(|i| 2 * ((length - i) / 3 + 1) as u64).sum()
}

/// The long, the middle and the whole-genome subject have hits in the report.
fn assert_hits(report: &[u8]) {
    let report = String::from_utf8_lossy(report);
    for name in ["long", "middle", "genome"] {
        assert!(
            report
                .lines()
                .any(|line| line.split('\t').nth(1) == Some(name)),
            "the search must report hits in {name}"
        );
    }
}

const OFF: (&str, &str) = ("LOSAT_X_TBNUNITXLATE", "0");

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:805-812 (above). The
// default at one, four, eight and sixteen threads and `=0` at one and four give the same report.
// By default the plans of the long and the middle subject have no residues and their six units each
// (one chunk per frame) translate their frames, and the short subjects' plans keep their frames; with
// `=0` no plan is made so.
#[test]
fn the_report_does_not_depend_on_where_the_units_read_their_residues() {
    let residues: u64 = inputs().2.map(unit_residues).iter().sum();
    let (expected, stderr) = tblastn(1, &[OFF]);
    assert_hits(&expected);
    assert_eq!(stats(&stderr), None);
    for threads in [1, 4, 8, 16] {
        let (report, stderr) = tblastn(threads, &[]);
        assert!(
            report == expected,
            "{threads} threads: the default changes the report"
        );
        assert_eq!(stats(&stderr), Some([2, 12, residues]), "{threads} threads");
        assert_buffers_freed(&stderr, threads, &format!("{threads} threads"));
    }
    let (report, _) = tblastn(4, &[OFF]);
    assert!(report == expected, "four threads with =0");
}

/// The database of the subject file (`losat makeblastdb`, one volume), made once per test process.
fn database() -> &'static PathBuf {
    static DB: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    DB.get_or_init(|| {
        let (_, subject, _) = inputs();
        let db = subject.with_file_name(format!("db{}", std::process::id()));
        let output = Command::new(env!("CARGO_BIN_EXE_losat"))
            .arg("makeblastdb")
            .arg("-in")
            .arg(subject)
            .args(["-dbtype", "nucl", "-out"])
            .arg(&db)
            .output()
            .expect("run LOSAT makeblastdb");
        assert!(
            output.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        db
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:805-812 (above). A `-db`
// search gives the report of `=0` at one, four, eight and sixteen threads; the plans of the long and
// the middle sequence have no residues and their six units each translate their frames.
#[test]
fn a_database_search_translates_in_its_units() {
    let residues: u64 = inputs().2.map(unit_residues).iter().sum();
    let db = ["-db".as_ref(), database().as_os_str()];
    let (expected, _) = tblastn_of(db, 1, &[OFF]);
    assert_hits(&expected);
    for threads in [1, 4, 8, 16] {
        let (report, stderr) = tblastn_of(db, threads, &[]);
        assert!(report == expected, "{threads} threads: the report");
        assert_eq!(stats(&stderr), Some([2, 12, residues]), "{threads} threads");
        assert_buffers_freed(&stderr, threads, &format!("{threads} threads"));
    }
}
