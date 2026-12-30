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
    let letters = letters(&genome);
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

/// Random bases, the same at every run for the same `state`.
fn random_bases(state: &mut u64, count: usize) -> String {
    (0..count)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            char::from(b"ACGT"[(*state >> 33) as usize % 4])
        })
        .collect()
}

/// Searches a database of `records` with `query` (both FASTA) in `dir`: the report of the
/// whole decode, which the decode in ranges of `pad` bases around the HSPs has to give too, and the
/// numbers of its LOSAT_X_BNTBRANGELOG line by name.
fn ranged_as_whole(
    dir: &std::path::Path,
    records: &str,
    query: &str,
    pad: &str,
    args: &[&str],
) -> (String, impl Fn(&str) -> usize) {
    let (set, db, query_file) = (dir.join("set.fna"), dir.join("set"), dir.join("query.fna"));
    std::fs::write(&set, records).unwrap();
    std::fs::write(&query_file, query).unwrap();
    let output = losat()
        .args(["makeblastdb", "-dbtype", "nucl", "-in"])
        .arg(&set)
        .arg("-out")
        .arg(&db)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let search = |vars: &[(&str, &str)]| {
        let output = losat()
            .envs(vars.iter().copied())
            .args(["blastn", "-dust", "no", "-outfmt", "6 std btop"])
            .args(args)
            .arg("-query")
            .arg(&query_file)
            .arg("-db")
            .arg(&db)
            .output()
            .unwrap();
        assert!(output.status.success(), "{args:?} {vars:?}: {output:?}");
        (
            String::from_utf8(output.stdout).unwrap(),
            String::from_utf8(output.stderr).unwrap(),
        )
    };
    let (whole, _) = search(&[("LOSAT_X_BNTBRANGE", "0")]);
    let (ranged, log) = search(&[
        ("LOSAT_X_BNTBRANGEMIN", "0"),
        ("LOSAT_X_BNTBRANGEPAD", pad),
        ("LOSAT_X_BNTBRANGELOG", "1"),
    ]);
    assert_eq!(ranged, whole, "{args:?}: {log}");
    let count = move |name: &str| -> usize {
        log.split([',', '\n'])
            .find_map(|part| part.trim().strip_prefix(name))
            .and_then(|value| value.trim().parse().ok())
            .unwrap_or_else(|| panic!("no {name} in {log}"))
    };
    (whole, count)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1651-1688
/// A sequence whose alignments run out of the decoded ranges (`LOSAT_X_BNTBRANGEPAD=16`) is traced
/// again on the letters that its traceback can be given, not on the whole sequence, and is
/// reported as from the whole sequence.
#[test]
fn a_second_traceback_holds_the_windows_and_not_the_sequence() {
    let dir = temp_dir("again");
    let record = random_bases(&mut 0x9E37_79B9_7F4A_7C15u64, 400_000);
    // Two hits far apart: exact cores with a mismatch every 12 letters on both sides, which the
    // preliminary extension leaves early or late, and one gap.
    let worn = |from: usize, to: usize| -> String {
        record[from..to]
            .char_indices()
            .map(|(at, letter)| match (at % 12 == 7, letter) {
                (false, letter) => letter,
                (true, 'A') => 'C',
                (true, _) => 'A',
            })
            .collect()
    };
    let hit = |at: usize| {
        format!(
            "{}{}{}{}",
            worn(at - 400, at),
            &record[at..at + 60],
            &record[at + 63..at + 120],
            worn(at + 120, at + 520)
        )
    };
    let query = format!(">a\n{}\n>b\n{}\n", hit(100_000), hit(300_000));
    let records = format!(">s\n{record}\n");
    let mut again = 0;
    for task in ["blastn", "blastn-short", "dc-megablast", "megablast"] {
        let (whole, count) = ranged_as_whole(&dir, &records, &query, "16", &["-task", task]);
        assert!(whole.lines().count() >= 2, "{task}: {whole}");
        assert_eq!(count("traced again whole"), 0, "{task}");
        assert!(count("held") < 100_000, "{task}");
        again += count("traced again ");
    }
    assert!(again > 0, "no task met a fence");
    std::fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:617-638
/// A megablast alignment with 3,300 letters of gaps ends where `AdjustSubjectRange` ends its range,
/// and the re-evaluation's extension over identical letters goes on for more letters than the
/// preliminary HSP is long, past the letters that the second traceback decodes: the sequence is then
/// traced on its whole decode, and the alignment reaches the query's end.
#[test]
fn an_extension_past_the_windows_is_made_on_the_whole_sequence() {
    let dir = temp_dir("past");
    let state = &mut 0x2545_F491_4F6C_DD1Du64;
    let head = random_bases(state, 60);
    let blocks: Vec<String> = (0..220).map(|_| random_bases(state, 100)).collect();
    let tail = random_bases(state, 2_000);
    let mut record = random_bases(state, 100_000) + &head;
    for block in &blocks {
        record += block;
        record += &random_bases(state, 15);
    }
    record += &tail;
    record += &random_bases(state, 100_000);
    // In lower case the letters seed nothing (`-lcase_masking`), so one short HSP is kept.
    let query = format!(
        ">q\n{head}{}{}\n",
        blocks.concat().to_lowercase(),
        tail.to_lowercase()
    );
    let args = ["-task", "megablast", "-lcase_masking"];
    // With NCBI's ranges the alignment itself meets the first fence. Among short records NCBI fetches
    // the sequence whole (`SeqDb::supports_partial_fetching`: a mean length below 2,048), and with
    // ranges that end past the alignment's the extension meets the first fence too.
    let long = format!(">s\n{record}\n");
    let short: String = (0..150)
        .map(|at| format!(">x{at}\n{}\n", random_bases(state, 100)))
        .collect();
    for (records, pad) in [(long.clone(), "1024"), (long + &short, "27000")] {
        let (whole, count) = ranged_as_whole(&dir, &records, &query, pad, &args);
        let ends: Vec<&str> = whole
            .lines()
            .filter_map(|row| row.split('\t').nth(7))
            .collect();
        assert_eq!(ends, ["24060"], "pad {pad}: {whole}");
        let counts = (count("traced again "), count("traced again whole"));
        assert_eq!(counts, (1, 1), "pad {pad}");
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
