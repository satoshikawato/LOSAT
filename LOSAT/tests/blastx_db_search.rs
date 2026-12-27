//! BLASTX's search of a database (`blastx -db NAME`, stage DB-5 of the database search
//! campaign) on a whole run of the binary.
//!
//! The properties under test are LOSAT's own: the report of a database search is the same
//! at every thread count; for a subject set whose shortest record is 10 letters or fewer,
//! the tabular rows of `-db` are those of `-subject` with the same records (NCBI scans a
//! subject set as a database; the statistics differ only where a set's shortest record is
//! longer than the 10 letters a database answers); and a database keeps the weak hits that
//! the shortest-subject cutoff of a FASTA set of long records drops. That the bytes equal
//! NCBI BLAST+ `blastx -db` is the business of the campaign's comparison runs.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The binary with no `LOSAT_*` variable that chooses a code path. `LOSAT_BLASTX_WORKER_LOG`
/// stays: a binary built with the `blastx-worker-probe` feature (`cargo test
/// --all-features`, as in CI) needs that file name as soon as a search has more than one
/// thread, and it selects nothing.
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// A temporary directory of this test.
fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat-blastx-db-search-{tag}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The protein database of `fasta_file` made by `losat makeblastdb` in `dir` under `name`.
fn makedb(dir: &Path, fasta_file: &Path, name: &str) -> String {
    let db = dir.join(name).to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(fasta_file)
        .args(["-dbtype", "prot", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    db
}

/// One search of `query` on standard output; returns the report.
fn blastx(query: &Path, subjects: &[&str], outfmt: &str, threads: u32) -> Vec<u8> {
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(query)
        .args(subjects)
        .args(["-outfmt", outfmt])
        .args(["-num_threads", &threads.to_string()])
        .output()
        .expect("run LOSAT");
    assert!(
        output.status.success(),
        "{subjects:?} {outfmt} threads {threads}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        output.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

fn rows(report: &[u8]) -> usize {
    report.iter().filter(|&&byte| byte == b'\n').count()
}

/// The first `bases` bases of the MelaMJNV genome as one query.
fn genome_slice(dir: &Path, bases: usize) -> PathBuf {
    let genome = std::fs::read_to_string(fasta("MelaMJNV.fasta")).unwrap();
    let letters: String = genome
        .lines()
        .skip(1)
        .flat_map(str::chars)
        .take(bases)
        .collect();
    let query = dir.join("slice.fna");
    std::fs::write(&query, format!(">slice MelaMJNV slice\n{letters}\n")).unwrap();
    query
}

#[test]
fn a_database_search_gives_the_same_report_at_every_thread_count() {
    let dir = temp_dir("threads");
    // A 30,000-base slice of the MelaMJNV genome (three query batches' worth of chunks)
    // against the PemoMJNVA proteins and a record of 10 letters, so that the set's shortest
    // record is a database's.
    let query = genome_slice(&dir, 30_000);
    let set = dir.join("set.faa");
    let mut bytes = std::fs::read(fasta("PemoMJNVA.faa")).unwrap();
    bytes.extend_from_slice(b">ten ten residues\nMKVLAAGIVW\n");
    std::fs::write(&set, bytes).unwrap();
    let db = makedb(&dir, &set, "set");
    for outfmt in ["6", "0", "7"] {
        let one = blastx(&query, &["-db", &db], outfmt, 1);
        assert!(!one.is_empty(), "outfmt {outfmt}");
        for threads in [2, 4] {
            assert!(
                blastx(&query, &["-db", &db], outfmt, threads) == one,
                "outfmt {outfmt}: {threads} threads differ from 1"
            );
        }
        if outfmt == "6" {
            assert!(rows(&one) > 10, "{}", rows(&one));
            let subject = blastx(&query, &["-subject", set.to_str().unwrap()], outfmt, 1);
            assert!(subject == one, "-db and -subject rows differ");
        }
    }
    // The reports name the database: outfmt 7 by the `-db` value, outfmt 0 by its title
    // (makeblastdb's default title: the input file's name) and its numbers.
    let comments = String::from_utf8(blastx(&query, &["-db", &db], "7", 1)).unwrap();
    assert!(
        comments.contains(&format!("\n# Database: {db}\n")),
        "{comments}"
    );
    let pairwise = String::from_utf8(blastx(&query, &["-db", &db], "0", 1)).unwrap();
    assert!(pairwise.contains("Database: "), "{pairwise}");
    assert!(
        !pairwise.contains("User specified sequence set"),
        "{pairwise}"
    );
    assert!(pairwise.contains("\n>"), "{pairwise}");
    std::fs::remove_dir_all(&dir).unwrap();
}

// blast_setup.c:968-975 with seqdbimpl.cpp:131-136: a database answers 10 for its shortest
// sequence (BLASTX's subject is not translated, so the value is not divided), a FASTA set
// its shortest record. bench5's blastx pair: NCBI BLAST+ 2.17.0 keeps 229 rows with `-db`
// and 226 with `-subject` (dbsearch-20261012 DESIGN.md section 1.2).
#[test]
fn a_database_keeps_the_weak_hits_of_its_shortest_length() {
    let dir = temp_dir("d1");
    let db = makedb(&dir, &fasta("PemoMJNVA.faa"), "pemo");
    let query = fasta("MelaMJNV.fasta");
    let database = blastx(&query, &["-db", &db], "6", 1);
    let subject = blastx(
        &query,
        &["-subject", fasta("PemoMJNVA.faa").to_str().unwrap()],
        "6",
        1,
    );
    assert_eq!((rows(&database), rows(&subject)), (229, 226));
    std::fs::remove_dir_all(&dir).unwrap();
}

// seqdbimpl.cpp `x_ScanTotals` (DI-8b): with a list NCBI scans the shortest sequence, so the
// cutoff is that of `-subject`, not the 10 of a whole database. The same pair as above with every
// sequence listed: NCBI BLAST+ 2.17.0 keeps 226 rows (229 without the list).
#[test]
fn a_listed_database_reads_its_scanned_shortest_length() {
    let dir = temp_dir("d1list");
    let faa = fasta("PemoMJNVA.faa");
    let db = dir.join("pemo").to_str().unwrap().to_string();
    let made = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(&faa)
        .args(["-dbtype", "prot", "-parse_seqids", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        made.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&made.stderr)
    );
    let ids: String = std::fs::read_to_string(&faa)
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix('>'))
        .map(|title| format!("{}\n", title.split_whitespace().next().unwrap()))
        .collect();
    let list = dir.join("all.ids");
    std::fs::write(&list, ids).unwrap();
    let query = fasta("MelaMJNV.fasta");
    // Not `blastx()`: a text list has NCBI's warning on stderr.
    let listed = losat()
        .arg("blastx")
        .arg("-query")
        .arg(&query)
        .args(["-db", &db, "-seqidlist", list.to_str().unwrap()])
        .args(["-outfmt", "6", "-num_threads", "1"])
        .output()
        .expect("run LOSAT");
    assert!(
        listed.status.success(),
        "{}",
        String::from_utf8_lossy(&listed.stderr)
    );
    assert_eq!(rows(&listed.stdout), 226);
    std::fs::remove_dir_all(&dir).unwrap();
}

// local_blast.cpp:177-224 (`CheckInternalData`): NCBI does not search a query batch without a
// valid context, so the sequence file is read by the first batch with one. On a database
// without its `.psq`, NCBI BLAST+ 2.17.0 reports a first batch of one query of N bases (no
// valid context: a batch of its own, longer than the 10,002 bases of a BLASTX batch) and
// fails the second batch with `LOSAT engine error: Database memory map file error`.
#[test]
fn the_sequence_file_is_read_by_the_first_batch_with_a_valid_context() {
    let dir = temp_dir("psq");
    let db = makedb(&dir, &fasta("PemoMJNVA.faa"), "pemo");
    std::fs::remove_file(format!("{db}.psq")).unwrap();
    let all_n = format!(">nn all N\n{}\n", "N".repeat(10_005));
    let query = dir.join("nn.fna");
    std::fs::write(&query, &all_n).unwrap();
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(&query)
        .args(["-db", &db])
        .output()
        .unwrap();
    assert_eq!(
        output.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = String::from_utf8_lossy(&output.stdout);
    assert!(report.contains("Query= nn all N"), "{report}");
    let slice = genome_slice(&dir, 3_000);
    let mut both = all_n.into_bytes();
    both.extend_from_slice(&std::fs::read(&slice).unwrap());
    std::fs::write(&query, both).unwrap();
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(&query)
        .args(["-db", &db])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    let report = String::from_utf8_lossy(&output.stdout);
    assert!(
        report.contains("Query= nn all N") && report.matches("Query= ").count() == 1,
        "{report}"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.ends_with("LOSAT engine error: Database memory map file error\n"),
        "{stderr}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

// No NCBI counterpart: LOSAT's refusals of database sequences that it cannot search as NCBI does
// (a byte that is no NCBIstdaa residue, which indexes NCBI's matrix past its rows; a subject
// longer than NCBI's `MAX_DBSEQ_LEN`, which NCBI searches in overlapping parts). The search
// checks each sequence where it first reads it, the threads in any order, and the run names the
// first refused sequence in ordinal order, at every thread count, as the check of the whole
// database before the search did; the longest length is the index's, read before the search.
#[test]
fn a_refused_database_sequence_is_named_in_ordinal_order_at_every_thread_count() {
    let dir = temp_dir("refused");
    let db = makedb(&dir, &fasta("PemoMJNVA.faa"), "pemo");
    let psq = format!("{db}.psq");
    let mut bytes = std::fs::read(&psq).unwrap();
    // The residues of sequence i follow the (i + 1)-th NUL byte of the sequence file.
    let starts: Vec<usize> = bytes
        .iter()
        .enumerate()
        .filter(|&(_, &byte)| byte == 0)
        .map(|(at, _)| at + 1)
        .collect();
    for ordinal in [40, 90] {
        bytes[starts[ordinal]] = 200;
    }
    std::fs::write(&psq, bytes).unwrap();
    let query = genome_slice(&dir, 30_000);
    for threads in ["1", "4", "8", "16"] {
        let output = losat()
            .arg("blastx")
            .arg("-query")
            .arg(&query)
            .args(["-db", &db, "-outfmt", "6", "-num_threads", threads])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{threads}: {stderr}");
        assert!(output.stdout.is_empty(), "{threads}");
        assert!(
            stderr.ends_with(
                "database sequence 40 holds a byte that is no NCBIstdaa residue at position 1, \
                 which is not supported by LOSAT's BLASTX\n"
            ),
            "{threads}: {stderr}"
        );
    }
    // A refusal of the first searched batch's setup that the search raises before its first
    // read (a search space past Int8) comes after the database's error, as when the database was
    // read before the first batch.
    for threads in ["1", "4", "8", "16"] {
        let output = losat()
            .arg("blastx")
            .arg("-query")
            .arg(&query)
            .args(["-db", &db, "-dbsize", "4000000000000000000"])
            .args(["-outfmt", "6", "-num_threads", threads])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{threads}: {stderr}");
        assert!(
            stderr.contains("database sequence 40 holds a byte"),
            "{threads}: {stderr}"
        );
    }
    // The same with a reader batch of two units (`BATCH_SIZE` above a unit's 10,002 letters):
    // the batch's cutoff minima, taken before its units are searched, raise no refusal first.
    let genome: String = std::fs::read_to_string(fasta("MelaMJNV.fasta"))
        .unwrap()
        .lines()
        .skip(1)
        .flat_map(str::chars)
        .take(30_000)
        .collect();
    let two = dir.join("two.fna");
    std::fs::write(
        &two,
        format!(">one\n{}\n>two\n{}\n", &genome[..15_000], &genome[15_000..]),
    )
    .unwrap();
    for threads in ["1", "4", "8", "16"] {
        let output = losat()
            .env("BATCH_SIZE", "40000")
            .arg("blastx")
            .arg("-query")
            .arg(&two)
            .args(["-db", &db, "-dbsize", "4000000000000000000"])
            .args(["-outfmt", "6", "-num_threads", threads])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{threads}: {stderr}");
        assert!(
            stderr.contains("database sequence 40 holds a byte"),
            "{threads}: {stderr}"
        );
    }
    // A first batch without a valid context (a query of N alone, longer than a batch) is
    // reported before the batch that reads the database fails.
    let all_n = dir.join("nn.fna");
    let mut both = format!(">nn all N\n{}\n", "N".repeat(10_005)).into_bytes();
    both.extend_from_slice(&std::fs::read(&query).unwrap());
    std::fs::write(&all_n, both).unwrap();
    for threads in ["1", "4", "8", "16"] {
        let output = losat()
            .arg("blastx")
            .arg("-query")
            .arg(&all_n)
            .args(["-db", &db, "-num_threads", threads])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{threads}: {stderr}");
        let report = String::from_utf8_lossy(&output.stdout);
        assert!(
            report.contains("Query= nn all N") && report.matches("Query= ").count() == 1,
            "{threads}: {report}"
        );
        assert!(
            stderr.contains("database sequence 40 holds a byte"),
            "{threads}: {stderr}"
        );
    }
    let long = dir.join("long.faa");
    std::fs::write(
        &long,
        format!(
            ">short\nMKVLAAGIVGLLLAAPAMA\n>long\n{}\n",
            "A".repeat(5_000_001)
        ),
    )
    .unwrap();
    let db = makedb(&dir, &long, "long");
    let refused = |db: &str| {
        let output = losat()
            .arg("blastx")
            .arg("-query")
            .arg(&query)
            .args(["-db", db, "-outfmt", "6"])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert_eq!(output.status.code(), Some(1), "{stderr}");
        assert!(
            stderr.ends_with(
                "database sequence 1 has 5000001 residues; a subject longer than 5000000 \
                 residues, which NCBI BLAST+ searches in overlapping parts, is not supported by \
                 LOSAT's BLASTX\n"
            ),
            "{stderr}"
        );
    };
    // The longest of the index's offsets, before the search ...
    refused(&db);
    // ... also with an index header that says 1,000 (big-endian, after the total length).
    let pin = format!("{db}.pin");
    let mut index = std::fs::read(&pin).unwrap();
    let longest = 5_000_001u32.to_be_bytes();
    let at: Vec<usize> = (0..index.len() - 3)
        .filter(|&i| index[i..i + 4] == longest)
        .collect();
    assert_eq!(at.len(), 1, "one longest length in the index");
    index[at[0]..at[0] + 4].copy_from_slice(&1_000u32.to_be_bytes());
    std::fs::write(&pin, index).unwrap();
    refused(&db);
    std::fs::remove_dir_all(&dir).unwrap();
}

// blast_args.cpp:2364-2381: `-db` excludes `-subject` (NCBI's argument reader reports it, exit status 1);
// blast_args.cpp:2558-2562: neither is NCBI's options error; blast_app_util.hpp:185-203: a
// database that is not found is LOSAT's `LOSAT database error` (NCBI's `BLAST Database error`), exit status 2.
#[test]
fn database_arguments_are_checked_as_ncbi_checks_them() {
    let query = fasta("MelaMJNV.fasta");
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(&query)
        .args(["-db", "x", "-subject"])
        .arg(fasta("PemoMJNVA.faa"))
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(&query)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Either a BLAST database or subject sequence(s) must be specified"),
        "{stderr}"
    );
    let dir = temp_dir("missing");
    let missing = dir.join("no_such_db");
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(&query)
        .arg("-db")
        .arg(&missing)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.starts_with(
            "LOSAT database error: No alias or index file found for protein database ["
        ),
        "{stderr}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A query found for a database sequence (by its Seq-id, `-parse_deflines`) shows its whole record
/// under `-query_loc`, whose letters outside the interval no batch holds: from a query file they are
/// read again, in every batch that finds one (`BATCH_SIZE=1`: two batches, the second read on from the
/// first), and from the standard input, which cannot be read again, they are kept. Both reports are
/// one: rows db.qlo.bx.weak.f0 (cut), db.qlo.bx.skiphit.f0 (skipped) and db.qlo.bx.emptyhit.f0 (cut to
/// nothing) hold NCBI BLAST+'s bytes of the file.
#[test]
fn a_found_query_under_query_loc_shows_its_letters_from_a_file_and_from_standard_input() {
    let here = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let dir = temp_dir("found-letters");
    let found = [
        "x76/qpn_weak_pir_1.fna",
        "qlo/skiphit.fna",
        "x76/qpn_own_lcl_1.fna",
    ];
    let [weak, skip, own] = found.map(|name| std::fs::read(here.join(name)).unwrap());
    let (skip_file, two_file) = (dir.join("skip.fna"), dir.join("two.fna"));
    std::fs::write(&skip_file, skip).unwrap();
    std::fs::write(&two_file, [&weak[..], b"\n", &own[..]].concat()).unwrap();
    for (query, range, evalue, finds) in [
        (&skip_file, "362-480", "10", 1),
        (&skip_file, "361-480", "10", 1),
        (&two_file, "31-450", "1e-10", 2),
    ] {
        for outfmt in ["0", "3"] {
            let run = |standard_input: bool| {
                let mut command = losat();
                command.args(["blastx", "-parse_deflines", "-query_loc", range]);
                command.args(["-evalue", evalue, "-outfmt", outfmt]);
                command.arg("-db").arg(here.join("kb12c/kcp"));
                command.env("BATCH_SIZE", if finds == 2 { "1" } else { "10002" });
                if standard_input {
                    command.args(["-query", "-"]);
                    command.stdin(std::fs::File::open(query).unwrap());
                } else {
                    command.arg("-query").arg(query);
                }
                let output = command.output().expect("run LOSAT");
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(0), "{range} {outfmt}: {stderr}");
                output.stdout
            };
            let file = run(false);
            if outfmt == "0" {
                let text = String::from_utf8_lossy(&file);
                // The found query's nucleotides in the subject's rows.
                let rows = text.lines().filter(|line| line.starts_with("Sbjct"));
                let letters = |row: &str| row.split_whitespace().nth(2).map(str::to_owned);
                let shown = rows.filter_map(letters);
                let nucleotides = shown.filter(|row| row.bytes().all(|b| b"ACGT".contains(&b)));
                assert!(nucleotides.count() >= finds, "{range}: {text}");
            }
            assert_eq!(run(true), file, "{range} {outfmt}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
