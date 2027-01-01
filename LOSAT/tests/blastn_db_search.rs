//! BLASTN's search of a database (`blastn -db NAME`, stage DB-4 of the database search
//! campaign) on a whole run of the binary.
//!
//! The properties under test are LOSAT's own: the report of a database search is the same
//! at every thread count (the database is read in blocks searched in parallel and merged in
//! the order of the ordinal ids, `src/algorithm/blastn/blast_engine/database.rs`), and for
//! a set of sequences without ambiguity codes the tabular rows of `-db` are those of
//! `-subject` with the same records (NCBI scans a subject set as a database; the two differ
//! only where makeblastdb has replaced an ambiguity code by a random base). That the bytes
//! equal NCBI BLAST+ `blastn -db` is the business of the campaign's comparison runs; the
//! exception is the NCBI-frozen rows `db.x73.bn.dbsm.*`, which one test here reads.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::empty_home;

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
        "losat-blastn-db-search-{tag}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The letters of the first record of a FASTA file.
fn letters(path: &Path) -> String {
    let text = std::fs::read_to_string(path).expect("read the FASTA file");
    text.lines()
        .skip_while(|line| !line.starts_with('>'))
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .map(str::trim)
        .collect()
}

/// The subject set (seven genomes without ambiguity codes, 2.1 Mb) as one FASTA file, and
/// its database made by `losat makeblastdb`.
fn subject_set(dir: &Path) -> (PathBuf, String) {
    let set = dir.join("set.fna");
    let mut bytes = Vec::new();
    for name in [
        "LC738868", "LC738869", "LC738870", "LC738871", "LC738873", "LC738874", "LC738875",
    ] {
        bytes.extend(std::fs::read(fasta(&format!("{name}.fasta"))).unwrap());
    }
    std::fs::write(&set, bytes).unwrap();
    let db = dir.join("set").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(&set)
        .args(["-dbtype", "nucl", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    (set, db)
}

/// EDL933's letters (5.5 Mb, one record), and its database made by `losat makeblastdb`.
fn edl933(dir: &Path) -> (String, String) {
    let genome = fasta("EDL933.fna");
    let db = dir.join("edl933").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(&genome)
        .args(["-dbtype", "nucl", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    (letters(&genome), db)
}

/// One search on standard output; returns the report.
fn blastn(subjects: &[&str], task: &str, outfmt: &str, threads: u32) -> Vec<u8> {
    let output = losat()
        .arg("blastn")
        .arg("-query")
        .arg(fasta("LC738874.fasta"))
        .args(subjects)
        .args(["-task", task, "-outfmt", outfmt])
        .args(["-num_threads", &threads.to_string()])
        .output()
        .expect("run LOSAT");
    assert!(
        output.status.success(),
        "{subjects:?} {task} {outfmt} threads {threads}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        output.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

#[test]
fn a_database_search_gives_the_same_report_at_every_thread_count() {
    let dir = temp_dir("threads");
    let (set, db) = subject_set(&dir);
    for (task, outfmt) in [
        ("megablast", "6"),
        ("megablast", "0"),
        ("megablast", "7"),
        ("dc-megablast", "6"),
    ] {
        let one = blastn(&["-db", &db], task, outfmt, 1);
        assert!(!one.is_empty(), "{task} {outfmt}");
        for threads in [2, 4] {
            assert!(
                blastn(&["-db", &db], task, outfmt, threads) == one,
                "{task} outfmt {outfmt}: {threads} threads differ from 1"
            );
        }
        if outfmt == "6" {
            // No ambiguity code: the rows of the subject set.
            let subject = blastn(&["-subject", set.to_str().unwrap()], task, outfmt, 1);
            assert!(subject == one, "{task}: -db and -subject rows differ");
        }
    }
    // The reports name the database: outfmt 7 by the `-db` value, outfmt 0 by its title
    // (makeblastdb's default title: the input file's name) and its numbers.
    let comments = String::from_utf8(blastn(&["-db", &db], "megablast", "7", 1)).unwrap();
    assert!(
        comments.contains(&format!("\n# Database: {db}\n")),
        "{comments}"
    );
    let pairwise = String::from_utf8(blastn(&["-db", &db], "megablast", "0", 1)).unwrap();
    assert!(
        pairwise.contains("Database: ") && pairwise.contains("7 sequences;"),
        "{pairwise}"
    );
    assert!(!pairwise.contains("Posted date:  Unknown"), "{pairwise}");
    std::fs::remove_dir_all(&dir).unwrap();
}

// Line RG-KB item dbsm: the NCBI-frozen rows `db.x73.bn.dbsm.*`
// (`tests/db_search_manifest/blastn.x73.tsv`, `tests/db_search/kbx73/dbsm1`, `dbsm2`): a query
// found as the masked database's record, whose subject row shows the found letters and then `-`
// past their end at positions that the Seq-align's row holds (on the minus strand, rows `a2m`,
// `-` in every column). NCBI places a stored DUST mask there (`-db_soft_mask`), so `-html` draws
// its font tag on those `-` columns. The db_search rows run on ws only; here each runs at one and
// four threads and writes the bytes that NCBI froze.
#[test]
fn a_found_rows_database_masks_past_its_letters_are_ncbis() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest =
        std::fs::read_to_string(root.join("tests/db_search_manifest/blastn.x73.tsv")).unwrap();
    let mut lines = manifest.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let (id, db, query, extra, format, rc) = (
        column("row_id"),
        column("db"),
        column("query"),
        column("extra_args"),
        column("outfmt"),
        column("rc"),
    );
    let frozen = root.join("tests/fixtures/db_search");
    let home = temp_dir("dbsm");
    let mut rows = 0;
    for line in lines.filter(|line| line.starts_with("db.x73.bn.dbsm.")) {
        let cells: Vec<&str> = line.split('\t').collect();
        let row = cells[id];
        assert_eq!(cells[rc], "0", "{row}");
        assert!(!frozen.join(format!("{row}.err")).exists(), "{row}");
        let frozen_out = std::fs::read(frozen.join(format!("{row}.out"))).unwrap();
        let expected = losat::wording::losat_output_bytes(&frozen_out);
        for threads in [1, 4] {
            let mut command = losat();
            empty_home(&mut command, &home);
            let output = command
                .current_dir(root)
                .env_remove("BLASTDB")
                .arg("blastn")
                .args(["-db", cells[db], "-query", cells[query]])
                .args(cells[extra].split_whitespace())
                .args(["-outfmt", cells[format]])
                .args(["-num_threads", &threads.to_string()])
                .output()
                .expect("run LOSAT");
            let what = format!("{row} threads {threads}");
            assert!(
                output.status.success(),
                "{what}: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert!(output.stderr.is_empty(), "{what}: standard error");
            assert!(
                output.stdout[..] == expected[..],
                "{what}: the bytes of NCBI differ"
            );
        }
        rows += 1;
    }
    assert_eq!(rows, 6);
    let _ = std::fs::remove_dir_all(home);
}

// LOSAT_X_BNDECODE (`src/seqdb/volume.rs` `x_blastna_by_byte`): a database sequence's BLASTNA
// letters made four bases per stored byte give the reports of the decode one base at a time
// (`LOSAT_X_BNDECODE=0`), for the whole decode of the preliminary search and, with
// `LOSAT_X_BNTBRANGE=0`, of the traceback, and for the traceback's decode of ranges (the default
// for a sequence of 1 MiB or more). The database is EDL933 (5.5 Mb, 2,466 ambiguity runs of 11
// codes, as makeblastdb stores them); the queries are its letters around 24 of those runs, the
// runs written as `A`, so the alignments cross them and `sseq` prints their codes.
#[test]
fn the_by_byte_decode_gives_the_reports_of_the_decode_by_base() {
    let dir = temp_dir("decode");
    let (letters, db) = edl933(&dir);
    let runs: Vec<usize> = letters
        .bytes()
        .enumerate()
        .filter(|&(_, letter)| !b"ACGT".contains(&letter.to_ascii_uppercase()))
        .map(|(at, _)| at)
        .collect();
    let mut queries = String::new();
    let mut last = 0usize;
    for &at in &runs {
        if queries.matches('>').count() == 24 {
            break;
        }
        if at < last + 20_000 || at < 400 || at + 400 > letters.len() {
            continue;
        }
        last = at;
        let window: String = letters[at - 397..at + 403]
            .chars()
            .map(|c| {
                if "ACGT".contains(c.to_ascii_uppercase()) {
                    c
                } else {
                    'A'
                }
            })
            .collect();
        queries.push_str(&format!(">q{at}\n{window}\n"));
    }
    let query = dir.join("queries.fna");
    std::fs::write(&query, queries).unwrap();
    let search_with = |vars: &[(&str, &str)], extra: &[&str], threads: &str| -> Vec<u8> {
        let output = losat()
            .arg("blastn")
            .arg("-query")
            .arg(&query)
            .args(["-db", &db, "-outfmt", "6 std sseq", "-num_threads", threads])
            .args(extra)
            .envs(vars.iter().copied())
            .output()
            .expect("run LOSAT");
        assert!(
            output.status.success() && output.stderr.is_empty(),
            "{vars:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        output.stdout
    };
    let search = |vars: &[(&str, &str)]| search_with(vars, &[], "1");
    let mut reports = Vec::new();
    for whole in [&[][..], &[("LOSAT_X_BNTBRANGE", "0")][..]] {
        let by_byte = search(whole);
        let rows = String::from_utf8(by_byte.clone()).unwrap();
        assert!(rows.lines().count() >= 24, "{whole:?}: {rows}");
        let sseq: String = rows
            .lines()
            .map(|row| row.rsplit('\t').next().unwrap())
            .collect();
        assert!(
            sseq.bytes().any(|letter| !b"ACGT-".contains(&letter)),
            "{whole:?}: no ambiguity code in sseq"
        );
        let mut off = whole.to_vec();
        off.push(("LOSAT_X_BNDECODE", "0"));
        assert!(
            search(&off) == by_byte,
            "{whole:?}: LOSAT_X_BNDECODE=0 differs"
        );
        reports.push(by_byte);
    }
    // The ranges (the default: EDL933 is longer than the 1 Mi bases of `x_tb_range_min`) decode
    // the runs already read; the whole decode of `LOSAT_X_BNTBRANGE=0` gives the same report.
    assert!(
        reports[0] == reports[1],
        "the traceback on the ranges differs from LOSAT_X_BNTBRANGE=0's"
    );
    // The packed bytes that the traceback decodes from the file a piece at a time give the report
    // of the sequence read whole (`LOSAT_X_BNREAD=0`), also where the short pad of the ranges makes
    // alignments meet a fence, and in the re-evaluation of an ungapped search.
    let fences = [
        ("LOSAT_X_BNTBRANGEMIN", "0"),
        ("LOSAT_X_BNTBRANGEPAD", "16"),
    ];
    for extra in [&[][..], &["-ungapped"][..]] {
        let whole = search_with(&[("LOSAT_X_BNREAD", "0")], extra, "1");
        assert!(!whole.is_empty(), "{extra:?}: no row");
        for vars in [&[][..], &fences[..]] {
            for threads in ["1", "8"] {
                assert!(
                    search_with(vars, extra, threads) == whole,
                    "{vars:?} {extra:?} at {threads} threads differs from LOSAT_X_BNREAD=0's"
                );
            }
        }
        let mut held = fences.to_vec();
        held.push(("LOSAT_X_BNREAD", "0"));
        assert!(
            search_with(&held, extra, "1") == whole,
            "{extra:?}: LOSAT_X_BNREAD=0 with fences differs"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3382-3389
/// A record that ends in a run of N and one base, and a query of the bases that the database stores
/// there: the traceback starts at the record's end and aligns no letter. The search on the decoded
/// ranges ends as the one on the whole record does, and still reports the other query.
#[test]
fn an_alignment_of_no_letters_at_the_record_end_is_not_reported() {
    let dir = temp_dir("empty-end");
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let clean: String = (0..400)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            char::from(b"ACGT"[(state >> 33) as usize % 4])
        })
        .collect();
    let set = dir.join("set.fna");
    std::fs::write(&set, format!(">s\n{clean}{}A\n", "N".repeat(63))).unwrap();
    let db = dir.join("set");
    let output = losat()
        .args(["makeblastdb", "-dbtype", "nucl", "-in"])
        .arg(&set)
        .arg("-out")
        .arg(&db)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    // The packed bases of the record, four per byte from the high bits: the 100 bytes of the clean
    // letters, then the 16 of the end.
    let code = |letter: u8| b"ACGT".iter().position(|&base| base == letter).unwrap() as u8;
    let packed: Vec<u8> = clean
        .as_bytes()
        .chunks(4)
        .map(|four| {
            four.iter()
                .fold(0, |byte, &letter| byte << 2 | code(letter))
        })
        .collect();
    let stored = std::fs::read(dir.join("set.nsq")).unwrap();
    let at = stored
        .windows(packed.len())
        .position(|bytes| bytes == packed)
        .expect("the record's bases in the database file")
        + packed.len();
    let end: String = stored[at..at + 16]
        .iter()
        .flat_map(|byte| {
            [6, 4, 2, 0].map(|shift| char::from(b"ACGT"[usize::from(byte >> shift & 3)]))
        })
        .collect();
    let query = dir.join("query.fna");
    std::fs::write(
        &query,
        format!(">end\n{end}\n>clean\n{}\n", &clean[100..200]),
    )
    .unwrap();
    for task in ["blastn", "blastn-short", "dc-megablast", "megablast"] {
        let search = |vars: &[(&str, &str)]| {
            let output = losat()
                .envs(vars.iter().copied())
                .args([
                    "blastn", "-task", task, "-evalue", "1e-3", "-dust", "no", "-outfmt", "6",
                    "-query",
                ])
                .arg(&query)
                .arg("-db")
                .arg(&db)
                .output()
                .unwrap();
            assert!(output.status.success(), "{task} {vars:?}: {output:?}");
            String::from_utf8(output.stdout).unwrap()
        };
        let whole = search(&[("LOSAT_X_BNTBRANGE", "0")]);
        assert!(
            whole.lines().any(|row| row.starts_with("clean\t")),
            "{task}: {whole}"
        );
        assert!(
            !whole.lines().any(|row| row.starts_with("end\t")),
            "{task}: {whole}"
        );
        assert_eq!(search(&[("LOSAT_X_BNTBRANGEMIN", "0")]), whole, "{task}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `length` letters that match nothing: the same for the same `seed`.
fn unrelated(length: usize, mut seed: u32) -> String {
    (0..length)
        .map(|_| {
            seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            char::from(b"ACGT"[(seed >> 16) as usize % 4])
        })
        .collect()
}

/// `window` as a query that aligns to it with mismatches and gaps: its ambiguity codes written as
/// `A`, every 37th letter another base, every 300th place without 1 to 3 of its letters or with 1
/// to 3 more.
fn mutated(window: &str) -> String {
    let mut query = String::new();
    let mut deleted = 0usize;
    for (at, letter) in window.bytes().enumerate() {
        let size = 1 + at / 300 % 3;
        if at % 300 == 150 {
            if at / 300 % 2 == 0 {
                deleted = size;
            } else {
                query.push_str(&"GAT"[..size]);
            }
        }
        if deleted > 0 {
            deleted -= 1;
            continue;
        }
        let base = b"ACGT"
            .iter()
            .position(|&base| base == letter.to_ascii_uppercase())
            .unwrap_or(0);
        let base = if at % 37 == 20 { (base + 1) % 4 } else { base };
        query.push(char::from(b"ACGT"[base]));
    }
    query
}

fn reverse_complement(letters: &str) -> String {
    letters
        .chars()
        .rev()
        .map(|letter| match letter {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect()
}

// LOSAT_X_BNTBRANGE (`database::traceback_listed`): a database sequence of 1 Mi bases or more is
// traced on the ranges of its HSPs, and after a fence once more on the ranges of all that their
// alignments can read (`traceback_hsp::x_trace_read_span`), here never on the whole sequence, each
// time in a buffer of less than a tenth of the sequence, with
// the report of the decode of the whole sequence (`=0`). `LOSAT_X_BNTBRANGEPAD=16` makes alignments
// meet the first ranges' fences: each query is a mutated window of EDL933 between letters that
// match nothing, into which the final extension reads further than 16 bases, in every task. The
// windows lie around ambiguity codes, which `sseq` prints, and at both ends of the sequence, where
// the ranges end with it; every second query is on the other strand. The e-value keeps
// blastn-short's chance hits out, whose reads would cover the whole sequence.
#[test]
fn a_fenced_sequence_traced_again_on_its_reads_gives_the_report_of_the_whole_decode() {
    let dir = temp_dir("fence");
    let (letters, db) = edl933(&dir);
    let length = letters.len();
    let mut windows = vec![(0, 2_000)];
    for part in 1..=6 {
        let from = length / 7 * part;
        let at = letters[from..]
            .bytes()
            .position(|letter| !b"ACGT".contains(&letter.to_ascii_uppercase()))
            .expect("an ambiguity code")
            + from;
        windows.push((at - 1_000, at + 1_000));
    }
    windows.push((length - 2_000, length));
    let queries = |name: &str, short: bool| -> PathBuf {
        let mut text = String::new();
        for (i, &(from, to)) in windows.iter().enumerate() {
            // The short pieces: the 50 letters at the window's end that is the sequence's, else
            // those from 15 before the ambiguity code; one substitution (`mutated`).
            let (from, to) = match (short, i) {
                (false, _) => (from, to),
                (true, 0) => (from, from + 50),
                (true, 7) => (to - 50, to),
                (true, _) => (from + 985, from + 1_035),
            };
            let query = format!(
                "{}{}{}",
                unrelated(60, i as u32),
                mutated(&letters[from..to]),
                unrelated(60, 100 + i as u32)
            );
            let query = if i % 2 == 1 {
                reverse_complement(&query)
            } else {
                query
            };
            text.push_str(&format!(">q{i}\n{query}\n"));
        }
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path
    };
    let long = queries("long.fna", false);
    let short = queries("short.fna", true);
    let search = |task: &str, threads: &str, vars: &[(&str, &str)]| -> (String, String) {
        let output = losat()
            .arg("blastn")
            .arg("-query")
            .arg(if task == "blastn-short" {
                &short
            } else {
                &long
            })
            .args(["-db", &db, "-task", task, "-outfmt", "6 std sseq"])
            .args(["-evalue", "1e-5", "-num_threads", threads])
            .envs(vars.iter().copied())
            .output()
            .expect("run LOSAT");
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(
            output.status.success(),
            "{task} {threads} {vars:?}: {stderr}"
        );
        (String::from_utf8(output.stdout).unwrap(), stderr)
    };
    for task in ["megablast", "dc-megablast", "blastn", "blastn-short"] {
        for threads in ["1", "4"] {
            let (whole, whole_stderr) = search(task, threads, &[("LOSAT_X_BNTBRANGE", "0")]);
            let (ranged, stderr) = search(
                task,
                threads,
                &[
                    ("LOSAT_X_BNTBRANGEPAD", "16"),
                    ("LOSAT_X_BNTBRANGELOG", "1"),
                ],
            );
            for i in 0..windows.len() {
                assert!(
                    whole.lines().any(|row| row.starts_with(&format!("q{i}\t"))),
                    "{task} {threads}: no row of q{i}: {whole}"
                );
            }
            assert!(
                whole
                    .lines()
                    .filter_map(|row| row.rsplit('\t').next())
                    .any(|sseq| sseq.bytes().any(|letter| !b"ACGT-".contains(&letter))),
                "{task} {threads}: no ambiguity code in sseq"
            );
            assert!(
                ranged == whole,
                "{task} {threads}: the ranges' report differs from the whole decode's"
            );
            let (counts, others): (Vec<&str>, Vec<&str>) = stderr
                .lines()
                .partition(|line| line.starts_with("[X_BNTBRANGE] "));
            assert_eq!(
                others,
                whole_stderr.lines().collect::<Vec<_>>(),
                "{task} {threads}"
            );
            let [counts] = counts[..] else {
                panic!("{task} {threads}: not one line of counts: {stderr}");
            };
            let count = |name: &str| -> u64 {
                counts["[X_BNTBRANGE] ".len()..]
                    .split(", ")
                    .find_map(|field| field.strip_prefix(name)?.strip_prefix(' ')?.parse().ok())
                    .unwrap_or_else(|| panic!("{task} {threads}: no count '{name}': {counts}"))
            };
            assert!(count("traced again") > 0, "{task} {threads}: {counts}");
            assert_eq!(count("traced again whole"), 0, "{task} {threads}: {counts}");
            assert!(
                count("in retrace ranges") < count("bases traced again"),
                "{task} {threads}: {counts}"
            );
            // The buffers hold the letters around the HSPs, not the sequence.
            for (held, bases) in [("held", "bases"), ("held again", "bases traced again")] {
                assert!(
                    count(held) > 0 && count(held) * 10 < count(bases),
                    "{task} {threads}: {counts}"
                );
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `length` letters of the generator state `state` (xorshift64), which it moves on.
fn random_letters(length: usize, state: &mut u64) -> String {
    (0..length)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            char::from(b"ACGT"[(*state >> 40) as usize % 4])
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:617-638
// LOSAT_X_BNTBRANGE (`database::traceback_listed`): the re-evaluation extends an HSP over identical
// letters, also past the subject range that its alignment is kept to. The query has 5,000 letters
// equal to the subject's, 400 blocks of 80 with 15 more letters of the subject before each, and
// 3,000 letters, the only ones not in lower case, that seed the one HSP. So the HSP's start lies
// 6,000 diagonals from its seed, 3,000 past the range, and the extension must reach it:
// - on the second ranges a fence stops it, and the sequence is decoded whole;
// - with 700 short sequences beside it NCBI does not fetch in parts (mean length below 2048). A pad
//   of 41,000 puts the first ranges' start between the HSP's start and its range's: the alignment
//   meets no fence, the extension does, and the second ranges, with the same pad, hold the start.
// A `-subject` record (`traceback_subject::trace_record`), which NCBI has whole, is traced on the
// second ranges at once: in the first case a fence stops the extension and the record is decoded whole.
// NCBI BLAST+ 2.17.0 prints the row below for both databases and both subject files.
#[test]
fn an_extension_past_the_ranges_gives_the_row_of_the_whole_decode() {
    let dir = temp_dir("walk");
    let mut state = 0x5EED_0F2A_1226_0001u64;
    let seeded = random_letters(3_000, &mut state);
    let head = random_letters(5_000, &mut state);
    let mut query = head.clone();
    let mut subject = random_letters(600_000, &mut state);
    subject.push_str(&head);
    for _ in 0..400 {
        let block = random_letters(80, &mut state);
        query.push_str(&block);
        subject.push_str(&random_letters(15, &mut state));
        subject.push_str(&block);
    }
    subject.push_str(&seeded);
    subject.push_str(&random_letters(520_000, &mut state));
    let query = format!(">q\n{}{seeded}\n", query.to_ascii_lowercase());
    let query_path = dir.join("q.fna");
    std::fs::write(&query_path, query).unwrap();
    let long = format!(">s\n{subject}\n");
    let mut many = long.clone();
    for i in 0..700 {
        many.push_str(&format!(">n{i}\n{}\n", random_letters(100, &mut state)));
    }
    for (name, fasta, pad, whole_again) in
        [("long", long, None, 1), ("many", many, Some("41000"), 0)]
    {
        let set = dir.join(format!("{name}.fna"));
        std::fs::write(&set, fasta).unwrap();
        let db = dir.join(name).to_str().unwrap().to_string();
        let output = losat()
            .arg("makeblastdb")
            .arg("-in")
            .arg(&set)
            .args(["-dbtype", "nucl", "-out", &db])
            .output()
            .expect("run losat makeblastdb");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let search = |subject: [&str; 2], threads, vars: &[(&str, &str)]| -> (String, String) {
            let output = losat()
                .arg("blastn")
                .arg("-query")
                .arg(&query_path)
                .args(subject)
                .args([
                    "-task",
                    "megablast",
                    "-lcase_masking",
                    "-num_threads",
                    threads,
                ])
                .args(["-outfmt", "6 qseqid sseqid qstart qend sstart send score"])
                .envs(vars.iter().copied())
                .output()
                .expect("run LOSAT");
            let stderr = String::from_utf8(output.stderr).unwrap();
            assert!(output.status.success(), "{name} {vars:?}: {stderr}");
            (String::from_utf8(output.stdout).unwrap(), stderr)
        };
        let row = "q\ts\t1\t40000\t600001\t646000\t25000\n";
        let record = ["-subject", set.to_str().unwrap()];
        for (subject, threads, again) in [
            (["-db", &db], "1", 1),
            (record, "1", whole_again),
            (record, "4", whole_again),
        ] {
            let name = format!("{name} {}, {threads} threads", subject[0]);
            let whole = search(subject, threads, &[("LOSAT_X_BNTBRANGE", "0")]).0;
            assert_eq!(whole, row, "{name}");
            let mut vars = vec![("LOSAT_X_BNTBRANGELOG", "1")];
            vars.extend(pad.map(|pad| ("LOSAT_X_BNTBRANGEPAD", pad)));
            let (ranged, stderr) = search(subject, threads, &vars);
            assert_eq!(ranged, row, "{name}: {stderr}");
            let counts = stderr
                .lines()
                .find(|line| line.starts_with("[X_BNTBRANGE] "))
                .unwrap_or_else(|| panic!("{name}: no line of counts: {stderr}"));
            assert!(
                counts.contains(&format!(" sequences in ranges 1, traced again {again}, ")),
                "{name}: {counts}"
            );
            assert!(
                counts.ends_with(&format!(", traced again whole {whole_again}")),
                "{name}: {counts}"
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:617-638
/// As above at the end of an HSP: a megablast alignment with 3,300 letters of gaps, from the 60
/// letters that seed it to the end of the query. The subject range (`AdjustSubjectRange`) allows
/// 3,000 letters of gaps, so the extension over identical letters makes the last 300 of the HSP.
#[test]
fn an_extension_past_the_end_of_the_ranges_gives_the_row_of_the_whole_decode() {
    let dir = temp_dir("past");
    let state = &mut 0x2545_F491_4F6C_DD1Du64;
    let head = random_letters(60, state);
    let mut masked = String::new();
    let mut record = random_letters(100_000, state) + &head;
    for _ in 0..220 {
        let block = random_letters(100, state);
        masked.push_str(&block);
        record.push_str(&block);
        record.push_str(&random_letters(15, state));
    }
    let tail = random_letters(2_000, state);
    record = record + &tail + &random_letters(100_000, state);
    // In lower case the letters seed nothing (`-lcase_masking`), so one short HSP is kept.
    let masked = (masked + &tail).to_ascii_lowercase();
    let query = dir.join("q.fna");
    std::fs::write(&query, format!(">q\n{head}{masked}\n")).unwrap();
    let long = format!(">s\n{record}\n");
    let mut many = long.clone();
    for i in 0..150 {
        many.push_str(&format!(">n{i}\n{}\n", random_letters(100, state)));
    }
    // With the smallest pad the alignment meets the first fence, the extension one of the second
    // ranges. Among short records NCBI fetches the sequence whole, and with ranges that end past the
    // alignment's the extension meets the first fence and none of the second.
    for (name, fasta, pad, whole_again) in [("long", long, "16", 1), ("many", many, "27000", 0)] {
        let set = dir.join(format!("{name}.fna"));
        std::fs::write(&set, fasta).unwrap();
        let db = dir.join(name).to_str().unwrap().to_string();
        let output = losat()
            .args(["makeblastdb", "-dbtype", "nucl", "-out", &db, "-in"])
            .arg(&set)
            .output()
            .expect("run losat makeblastdb");
        assert!(output.status.success(), "{name}: {output:?}");
        let search = |vars: &[(&str, &str)]| -> (String, String) {
            let output = losat()
                .args(["blastn", "-task", "megablast", "-lcase_masking", "-dust"])
                .args(["no", "-outfmt", "6 std btop", "-db", &db, "-query"])
                .arg(&query)
                .envs(vars.iter().copied())
                .output()
                .expect("run LOSAT");
            let stderr = String::from_utf8(output.stderr).unwrap();
            assert!(output.status.success(), "{name} {vars:?}: {stderr}");
            (String::from_utf8(output.stdout).unwrap(), stderr)
        };
        let (whole, _) = search(&[("LOSAT_X_BNTBRANGE", "0")]);
        let ends: Vec<&str> = whole
            .lines()
            .filter_map(|row| row.split('\t').nth(7))
            .collect();
        assert_eq!(ends, ["24060"], "{name}: {whole}");
        let (ranged, stderr) = search(&[
            ("LOSAT_X_BNTBRANGEMIN", "200000"),
            ("LOSAT_X_BNTBRANGEPAD", pad),
            ("LOSAT_X_BNTBRANGELOG", "1"),
        ]);
        assert_eq!(ranged, whole, "{name}: {stderr}");
        assert!(
            stderr.contains(" sequences in ranges 1, traced again 1, ")
                && stderr.ends_with(&format!(", traced again whole {whole_again}\n")),
            "{name}: {stderr}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
// LOSAT_X_BNTBRANGE (`database::traceback_listed`): NCBI traces the query lists of a sequence in
// turn, from the last query to the first, on its partial fetch until an alignment meets a fence,
// then on the whole sequence. Only the last 3,000 letters of query `A` are not in lower case; its
// alignment ends inside its range, and the re-evaluation's extension over identical letters passes
// the range's start by 991 letters. The alignment of query `B` meets a fence. So `A` keeps the row
// that NCBI's fence cut short where it is traced first (file order B, A), and has the longer one
// where it is traced after `B`. With `BATCH_SIZE` both queries are in one batch. `B` scores below
// `A` or above it, so that either comes first in the sequence's kept HSPs. With `-subject` NCBI has
// the whole record, so `A` has the longer row in both orders. The rows are NCBI BLAST+ 2.17.0's at 1
// and 4 threads.
#[test]
fn a_query_before_the_first_fenced_one_keeps_the_row_of_ncbis_partial_fetch() {
    let dir = temp_dir("lists");
    for (name, half) in [("low", 3_000), ("high", 20_000)] {
        let mut state = 0x5EED_0F2A_1226_0002u64;
        let head = random_letters(2_000, &mut state);
        let seeded = random_letters(3_000, &mut state);
        let mut masked = head.clone();
        let mut near_a = head + &random_letters(15, &mut state);
        for _ in 0..1_495 {
            let block = random_letters(24, &mut state);
            masked.push_str(&block);
            near_a.push_str(&block);
            near_a.push_str(&random_letters(3, &mut state));
        }
        near_a.push_str(&seeded);
        let a = format!(">A\n{}{seeded}\n", masked.to_ascii_lowercase());
        let masked = random_letters(half, &mut state);
        let seeded = random_letters(half, &mut state);
        let near_b = format!("{masked}{}{seeded}", random_letters(15, &mut state));
        let b = format!(">B\n{}{seeded}\n", masked.to_ascii_lowercase());
        let mut subject = random_letters(400_000, &mut state);
        subject.push_str(&near_a);
        subject.push_str(&random_letters(300_000, &mut state));
        subject.push_str(&near_b);
        subject.push_str(&random_letters(350_000, &mut state));
        let set = dir.join(format!("{name}.fna"));
        std::fs::write(&set, format!(">s\n{subject}\n")).unwrap();
        let db = dir.join(name).to_str().unwrap().to_string();
        let output = losat()
            .arg("makeblastdb")
            .arg("-in")
            .arg(&set)
            .args(["-dbtype", "nucl", "-out", &db])
            .output()
            .expect("run losat makeblastdb");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let row_b = if name == "low" {
            "B\t1\t6000\t745381\t751395\t5962\n"
        } else {
            "B\t1\t40000\t745381\t785395\t39962\n"
        };
        let cut = "A\t992\t40880\t400992\t445380\t28639\n";
        let full = "A\t1\t40880\t400001\t445380\t29630\n";
        for (order, queries, rows) in [
            ("B, A", format!("{b}{a}"), format!("{row_b}{cut}")),
            ("A, B", format!("{a}{b}"), format!("{full}{row_b}")),
        ] {
            let query = dir.join("q.fna");
            std::fs::write(&query, queries).unwrap();
            // One sequence of one batch: a database's lists are traced in turn, and again whole; a
            // record once, on letters that hold what the extension reads.
            let of_db = (["-db", db.as_str()], rows.clone(), 1);
            let of_record = (
                ["-subject", set.to_str().unwrap()],
                rows.replace(cut, full),
                0,
            );
            for ((subject, rows, again), threads) in [&of_db, &of_record]
                .into_iter()
                .flat_map(|case| [(case, "1"), (case, "4")])
            {
                let output = losat()
                    .arg("blastn")
                    .arg("-query")
                    .arg(&query)
                    .args(subject)
                    .args(["-task", "megablast", "-lcase_masking"])
                    .args(["-outfmt", "6 qseqid qstart qend sstart send score"])
                    .args(["-num_threads", threads])
                    .env("BATCH_SIZE", "1000000")
                    .env("LOSAT_X_BNTBRANGELOG", "1")
                    .output()
                    .expect("run LOSAT");
                let case = format!("{name}, {order}, {threads} threads, {}", subject[0]);
                let stderr = String::from_utf8(output.stderr).unwrap();
                assert!(output.status.success(), "{case}: {stderr}");
                assert_eq!(&String::from_utf8(output.stdout).unwrap(), rows, "{case}");
                let counts = stderr
                    .lines()
                    .find(|line| line.starts_with("[X_BNTBRANGE] "))
                    .unwrap_or_else(|| panic!("{case}: no line of counts: {stderr}"));
                assert!(
                    counts.contains(&format!(" sequences in ranges 1, traced again {again}, "))
                        && counts.ends_with(&format!(", traced again whole {again}")),
                    "{case}: {counts}"
                );
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:404-405,503-520
// LOSAT_X_BNTBRANGE with 2 or more threads: the traceback of an HSP is made ahead of the ordered
// loop, also of one that the loop then finds contained in an HSP before it. NCBI makes no
// traceback of a contained HSP, so a fence that such a call meets must not count. Two parts of the
// query are not in lower case and seed the HSPs: its last 3,000 letters the first one, whose
// alignment holds the second one, from the 300 letters `inner`. The alignment of the second meets
// the fence before the range (its X-drop carries it over the 15 mismatches to the 2,000 equal
// letters). The first one meets none, and NCBI's fence stops its extension over identical letters.
// The row is NCBI BLAST+ 2.17.0's at 1 and 4 threads.
#[test]
fn a_fence_met_ahead_by_a_contained_hsp_does_not_count() {
    let dir = temp_dir("ahead");
    let mut state = 0x5EED_0F2A_1230_0002u64;
    let head = random_letters(2_000, &mut state);
    let wall = random_letters(15, &mut state);
    let inner = random_letters(300, &mut state);
    let mismatches: String = wall
        .chars()
        .map(|letter| match letter {
            'A' => 'c',
            'C' => 'g',
            'G' => 't',
            _ => 'a',
        })
        .collect();
    let mut query = format!("{}{mismatches}{inner}", head.to_ascii_lowercase());
    let mut near = format!("{head}{wall}{inner}{}", random_letters(15, &mut state));
    for _ in 0..1_495 {
        let block = random_letters(24, &mut state);
        query.push_str(&block.to_ascii_lowercase());
        near.push_str(&block);
        near.push_str(&random_letters(3, &mut state));
    }
    let tail = random_letters(3_000, &mut state);
    query.push_str(&tail);
    near.push_str(&tail);
    let left = random_letters(400_000, &mut state);
    let right = random_letters(700_000, &mut state);
    let query_path = dir.join("q.fna");
    std::fs::write(&query_path, format!(">q\n{query}\n")).unwrap();
    let set = dir.join("s.fna");
    std::fs::write(&set, format!(">s\n{left}{near}{right}\n")).unwrap();
    let db = dir.join("s").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(&set)
        .args(["-dbtype", "nucl", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    for threads in ["1", "2", "4"] {
        let output = losat()
            .arg("blastn")
            .arg("-query")
            .arg(&query_path)
            .args(["-db", &db, "-task", "megablast", "-lcase_masking"])
            .args(["-outfmt", "6 qseqid qstart qend sstart send score"])
            .args(["-num_threads", threads])
            .env("LOSAT_X_BNTBRANGELOG", "1")
            .output()
            .expect("run LOSAT");
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{threads} threads: {stderr}");
        assert_eq!(
            String::from_utf8(output.stdout).unwrap(),
            "q\t992\t41195\t400992\t445695\t28924\n",
            "{threads} threads: {stderr}"
        );
        assert!(
            stderr.contains(" sequences in ranges 1, traced again 0, "),
            "{threads} threads: {stderr}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// blast_args.cpp:2364-2381: `-db` excludes `-subject` and `-subject_loc` (NCBI's argument
// reader reports it, exit status 1); blast_app_util.hpp:185-203: a database that is not found is NCBI's
// `LOSAT database error` (NCBI's `BLAST Database error`), exit status 2.
#[test]
fn database_arguments_are_checked_as_ncbi_checks_them() {
    let output = losat()
        .arg("blastn")
        .arg("-query")
        .arg(fasta("LC738874.fasta"))
        .args(["-db", "x", "-subject"])
        .arg(fasta("LC738874.fasta"))
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    let dir = temp_dir("missing");
    let missing = dir.join("no_such_db");
    let output = losat()
        .arg("blastn")
        .arg("-query")
        .arg(fasta("LC738874.fasta"))
        .arg("-db")
        .arg(&missing)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.starts_with(
            "LOSAT database error: No alias or index file found for nucleotide database ["
        ),
        "{stderr}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

// A refused first batch (`-parse_deflines` with duplicate query IDs in batch 1) whose set-up check
// (`refused_batch_setup_error` -> `setup_only: true`) hits a non-`NativeError` refusal (count 0,
// greedy set-up, or search space overflow) gives way to the duplicate-ID scope refusal and must
// write each format's prolog once, never twice (`context_statistics::setup_failure`). The two
// queries are `q1c/dup2_bn.fna`'s letters under one accession with and without a version, whose
// batch BLASTN keeps refused (a repeat of one id is searched as NCBI does since line RG-KB item
// 7d).
#[test]
fn a_refused_first_batch_writes_each_prolog_once_on_setup_refusal() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = temp_dir("refused-prolog");
    let dup2 = std::fs::read_to_string(manifest.join("tests/db_search/q1c/dup2_bn.fna")).unwrap();
    let query_path = dir.join("ver2_bn.fna");
    std::fs::write(
        &query_path,
        dup2.replace(">lcl|dup2 first", ">NM_000005 first")
            .replace(">lcl|dup2 second", ">NM_000005.1 second"),
    )
    .unwrap();
    let query = query_path.to_str().expect("a UTF-8 temporary path");
    let cases: &[(&str, &str, &[&str], &str)] = &[
        (
            "nseq0",
            "tests/db_search/aliaskeys/n_nseq0",
            &[],
            "the statistics count 0 sequences of the database",
        ),
        (
            "mo00",
            "tests/db_search/taxfilter/tfn",
            &[
                "-reward",
                "0",
                "-penalty",
                "0",
                "-gapopen",
                "0",
                "-gapextend",
                "0",
            ],
            "reward 0 and penalty 0 (matrix-only scoring) with the greedy extension",
        ),
        (
            "n1l62p3",
            "tests/db_search/aliaskeys/n_nseq1_l62p3",
            &[],
            "overflows NCBI BLAST+'s 64-bit effective search space",
        ),
    ];
    for &(tag, db, extra, setup_err) in cases {
        let control = losat()
            .args(["blastn", "-db", db, "-query", query])
            .args(extra)
            .args(["-outfmt", "6", "-num_threads", "1"])
            .current_dir(manifest)
            .output()
            .expect("run control blastn");
        let control_stderr = String::from_utf8_lossy(&control.stderr);
        assert_eq!(
            control.status.code(),
            Some(1),
            "{tag} control: {control_stderr}"
        );
        assert!(
            control_stderr.contains(setup_err),
            "{tag} control expected {setup_err:?}, got: {control_stderr}"
        );
        let run = |outfmt: &str, out_file: Option<&Path>| {
            let mut cmd = losat();
            cmd.args(["blastn", "-db", db, "-query", query, "-parse_deflines"])
                .args(extra)
                .args(["-outfmt", outfmt, "-num_threads", "1"])
                .current_dir(manifest);
            if let Some(path) = out_file {
                cmd.arg("-out").arg(path);
            }
            let out = cmd.output().expect("run blastn");
            let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
            assert_eq!(out.status.code(), Some(1), "{tag} of={outfmt}: {stderr}");
            assert!(
                stderr.contains("two query records have the accession of"),
                "{tag} of={outfmt}: {stderr}"
            );
            match out_file {
                Some(path) => {
                    assert!(out.stdout.is_empty(), "{tag} of={outfmt}: stdout with -out");
                    std::fs::read(path).expect("read -out file")
                }
                None => out.stdout,
            }
        };
        let out0_std = run("0", None);
        let out0_path = dir.join(format!("{tag}.0.out"));
        let out0_file = run("0", Some(&out0_path));
        assert_eq!(out0_std, out0_file, "{tag}: outfmt 0 stdout vs -out");
        assert_eq!(
            String::from_utf8_lossy(&out0_std)
                .matches("BLASTN (LOSAT ")
                .count(),
            1,
            "{tag}: outfmt 0 prolog count"
        );
        let out15 = run("15", None);
        assert_eq!(out15, b"{\n\"BlastOutput2\": [\n", "{tag}: outfmt 15");
        let out16 = run("16", None);
        assert_eq!(
            String::from_utf8_lossy(&out16).matches("<?xml ").count(),
            1,
            "{tag}: outfmt 16 prolog count"
        );
        let out20 = run("20 qseqid sseqid", None);
        assert_eq!(out20, b"qseqid,sseqid\n", "{tag}: outfmt 20");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
