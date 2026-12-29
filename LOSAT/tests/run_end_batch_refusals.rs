//! LOSAT's refusals of a query batch that NCBI BLAST+ 2.17.0's run never reaches (line RG-XT item
//! X7-2h-U12). NCBI searches, prefetches and reports one batch after the other, and its run ends
//! where a batch's prefetch stops or where a report's load throws: NCBI's application ends there
//! (`BLAST Database error`, exit status 2) and never reads a later batch. BLASTP (and psiblast)
//! reads the titles of every batch of its call at once, and refused the whole run where a later
//! batch's read met a title or Seq-id that LOSAT does not write as NCBI (K-B); TBLASTX writes a
//! custom table and the XML2 and JSON reports after its batch loop, so a later batch's refusal came
//! before the reports where NCBI's run ends (K-X); and both checked the reported titles of every
//! batch, also of those after the report whose load ended the run (the twins of TBLASTN's K-N), as
//! BLASTP's XML2 and JSON documents read the reported subjects' taxids. The rows `db.runend.*`
//! (`tests/db_search_manifest/*.runend.tsv`, NCBI's frozen bytes) pin the rest: the title posts
//! of a batch after the run's end (review RVU12A F1), the reported titles that only the reports
//! after the load that ends the run read, in that load's own batch or after the throwing `Hit`
//! (F2), and the XML2 and JSON documents' taxid reads (N1).
//! A refusal of a batch that the run reaches stays (before the first byte). Cells: the list
//! `multidb/pa ids/noacc_v5` (or `multidb/na multidb/nnp`) with a database of `tchar/`, whose
//! second query's batch looks `pa`'s (`na`'s) parsed Seq-id up in a list with a database without an
//! accession table: its prefetch stops, or with `PRE_FETCH_SEQS_LIMIT=0` its report's load throws
//! and ends the run; the third batch reads `tc_v5z`'s z1, whose `lcl|` id holds the byte 0xE9,
//! `tc_du5`'s titles (a UTF8String header and a byte 0xE9) or `tc_fam5`'s FAM A titles (0xE9).
//! NCBI's bytes: the local NCBI BLAST+ 2.17.0 and ws (`rgxt76dev_u12`).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
        .env_remove("BLASTDB")
        .env_remove("BATCH_SIZE")
        .env_remove("PRE_FETCH_SEQS_LIMIT");
    command
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat-run-end-batch-refusals-{tag}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search")
}

/// The records `records` (counted from 0) of each of `files` (paths under `tests/db_search/`), in
/// one query file.
fn query(dir: &Path, name: &str, files: &[(&str, std::ops::Range<usize>)]) -> PathBuf {
    let mut text = String::new();
    for (file, records) in files {
        let all = std::fs::read_to_string(fixtures().join(file)).unwrap();
        for record in all
            .split('>')
            .skip(1)
            .skip(records.start)
            .take(records.len())
        {
            text.push('>');
            text.push_str(record);
            if !text.ends_with('\n') {
                text.push('\n');
            }
        }
    }
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

/// The `-db` list of the databases `names` (paths under `tests/db_search/`).
fn db_list(names: &[&str]) -> String {
    names
        .iter()
        .map(|name| fixtures().join(name).display().to_string())
        .collect::<Vec<_>>()
        .join(" ")
}

/// `program` with the query `query`, the list `db`, the environment `env` and `-outfmt` `outfmt`
/// (`-evalue 1e-10`, TBLASTX's `-max_hsps 1`): its output and the bytes of its `-out` file.
fn run(
    dir: &Path,
    program: &str,
    query: &Path,
    db: &[&str],
    (env, outfmt): (&[(&str, &str)], &str),
) -> (Output, Vec<u8>) {
    let out = dir.join(format!("{program}_{}.out", outfmt.replace(' ', "_")));
    let _ = std::fs::remove_file(&out);
    let mut command = losat();
    command
        .envs(env.iter().copied())
        .arg(program)
        .arg("-query")
        .arg(query)
        .args(["-db", &db_list(db), "-num_threads", "1", "-evalue", "1e-10"]);
    if program == "tblastx" {
        command.args(["-max_hsps", "1"]);
    }
    let output = command
        .args(["-outfmt", outfmt, "-out"])
        .arg(&out)
        .output()
        .unwrap();
    let written = std::fs::read(&out).unwrap_or_default();
    (output, written)
}

/// Checks the cell `cell`: its stderr `stderr`, `-out` bytes `written` and exit status `status`.
fn check(cell: &str, (output, got): (Output, Vec<u8>), stderr: &[u8], written: &[u8], status: i32) {
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(stderr),
        "{cell}"
    );
    assert_eq!(output.stderr, stderr, "{cell}");
    assert_eq!(
        String::from_utf8_lossy(&got),
        String::from_utf8_lossy(written),
        "{cell}"
    );
    assert!(output.stdout.is_empty(), "{cell}");
    assert_eq!(output.status.code(), Some(status), "{cell}");
}

/// NCBI's stop of the run where a lookup reads a database without an accession table (LOSAT's
/// words).
const STOP: &[u8] = b"LOSAT database error: DB contains no accession info.\n";

/// NCBI BLAST+ 2.17.0's post of the title `w1 fam\xE9one` of `tc_v5` (`program`'s prefix).
fn w1_post(program: &str) -> Vec<u8> {
    let mut post = format!("Error: (803.7) [{program}] Blast-def-line-set.E.title\n").into_bytes();
    post.extend_from_slice(b"Bad char [0xE9] in string at byte 18\nw1 fam\xe9one\n");
    post
}

/// LOSAT's refusal of z1's Seq-id (`tc_v5z`'s OID 0, database sequence `sequence` of the list).
fn z1_refusal(sequence: usize, program: &str) -> String {
    format!(
        "Error: database sequence {sequence} has a stored Seq-id with a byte outside ' ' to '~' \
         (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the \
         definition line); this is not supported by LOSAT's {program}\n"
    )
}

/// A batch per query; with `off`, `PRE_FETCH_SEQS_LIMIT=0` (no batch prefetches).
const BATCH_1: &[(&str, &str)] = &[("BATCH_SIZE", "1")];
const BATCH_1_OFF: &[(&str, &str)] = &[("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];

/// The BLASTP rows of `mix2_qc.faa`'s first query, which hits `ids/noacc_v5` alone.
const MIX2_U_ROW: &[u8] = b"mix2_u\tqp1\t100.000\t140\t0\t0\t1\t140\t1\t140\t6.08e-108\t293\n";

/// K-B: BLASTP and psiblast read the third batch's z1 (`tchar/tc_v5z_p`, its `lcl|` id with the
/// byte 0xE9), which LOSAT refuses, where NCBI's run ends at the second batch: `mix2_c`'s prefetch
/// stops at `pa`'s accession (outfmt 6: the first batch's row, then NCBI's error), or with the
/// prefetch off its report's load of `pa`'s subject throws (`6 qseqid slen`: the rows up to it);
/// or at the first batch, w1's prefetch in `tchar/tc_fam5_p tchar/tc_v5_p` (w1's title post, then
/// the error). NCBI never reads z1.
#[test]
fn blastp_drops_the_title_read_refusal_of_a_batch_after_the_run_ends() {
    let dir = temp_dir("blastp-kb");
    let mz = query(
        &dir,
        "mz.faa",
        &[("multidb/mix2_qc.faa", 0..2), ("tchar/tc_qv5z.faa", 1..2)],
    );
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_v5z_p"];
    for program in ["blastp", "psiblast"] {
        let output = run(&dir, program, &mz, &list, (BATCH_1, "6"));
        check(&format!("{program} stop"), output, STOP, MIX2_U_ROW, 2);
        let output = run(&dir, program, &mz, &list, (BATCH_1_OFF, "6 qseqid slen"));
        check(
            &format!("{program} load"),
            output,
            STOP,
            b"mix2_u\t140\nmix2_c\t140\n",
            2,
        );
    }
    let qv5z = fixtures().join("tchar/tc_qv5z.faa");
    let w1_list = ["tchar/tc_fam5_p", "tchar/tc_v5_p", "tchar/tc_v5z_p"];
    let mut stderr = w1_post("blastp");
    stderr.extend_from_slice(STOP);
    let output = run(&dir, "blastp", &qv5z, &w1_list, (BATCH_1, "6"));
    check("blastp w1 stop", output, &stderr, b"", 2);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The same batch where NCBI's run reaches it: outfmt 8 neither prefetches nor loads a reported
/// subject (NCBI writes z1's Seq-align with its id's posts, exit status 0), and z1 alone; LOSAT's
/// refusal of the read, before any byte.
#[test]
fn blastp_refuses_the_title_read_of_a_batch_the_run_reaches() {
    let dir = temp_dir("blastp-kb-reached");
    let mz = query(
        &dir,
        "mz.faa",
        &[("multidb/mix2_qc.faa", 0..2), ("tchar/tc_qv5z.faa", 1..2)],
    );
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_v5z_p"];
    let output = run(&dir, "blastp", &mz, &list, (BATCH_1_OFF, "8"));
    check(
        "blastp 8",
        output,
        z1_refusal(15, "BLASTP").as_bytes(),
        b"",
        1,
    );
    let z1 = query(&dir, "z1.faa", &[("tchar/tc_qv5z.faa", 1..2)]);
    let output = run(&dir, "blastp", &z1, &["tchar/tc_v5z_p"], (BATCH_1, "6"));
    check(
        "blastp z1",
        output,
        z1_refusal(0, "BLASTP").as_bytes(),
        b"",
        1,
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The two tests above through BLASTP's blocks of whole query batches (`LOSAT_X_BPQBLOCK`: a block
/// closes at the first batch end at or past that number of query letters; the default holds these
/// three short queries in one block, the search of all queries). `mix2_u` has 140 letters, so
/// blocks of 1 letter hold a batch each and the first of 141 holds two. The run's end is the one of
/// the search of all queries (`0`), also where z1's batch, which LOSAT refuses, lies in a later
/// block than the batch where the run ends. With outfmt 8 the run reaches z1's batch: the refusal
/// comes before the first byte of the block that holds the batch and after the reports of the
/// blocks before (decision X-98-1), which are those of a run of their queries alone (NCBI's bytes).
#[test]
fn blastp_ends_the_run_and_refuses_a_batch_in_query_blocks() {
    const U: (&str, std::ops::Range<usize>) = ("multidb/mix2_qc.faa", 0..1);
    const C: (&str, std::ops::Range<usize>) = ("multidb/mix2_qc.faa", 1..2);
    const Z1: (&str, std::ops::Range<usize>) = ("tchar/tc_qv5z.faa", 1..2);
    let dir = temp_dir("blastp-blocks");
    let ucz = query(&dir, "ucz.faa", &[U, C, Z1]);
    let uzc = query(&dir, "uzc.faa", &[U, Z1, C]);
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_v5z_p"];
    let blocks = |block, env: &[(&'static str, &'static str)]| {
        [env, &[("LOSAT_X_BPQBLOCK", block)]].concat()
    };
    let reports_of = |name: &str, files: &[(&str, std::ops::Range<usize>)]| {
        let path = query(&dir, name, files);
        let env = blocks("0", BATCH_1_OFF);
        let (output, reports) = run(&dir, "blastp", &path, &list, (&env, "8"));
        assert!(
            output.status.success() && output.stderr.is_empty(),
            "{name}"
        );
        assert!(!reports.is_empty(), "{name}");
        reports
    };
    let u_reports = reports_of("u.faa", &[U]);
    let uc_reports = reports_of("uc.faa", &[U, C]);
    let refusal = z1_refusal(15, "BLASTP");
    for (block, ucz_8, uzc_8) in [
        ("0", &b""[..], &b""[..]),
        ("1", &uc_reports[..], &u_reports[..]),
        ("141", &uc_reports[..], &b""[..]),
    ] {
        let on = blocks(block, BATCH_1);
        let off = blocks(block, BATCH_1_OFF);
        let output = run(&dir, "blastp", &ucz, &list, (&on, "6"));
        check(&format!("{block} stop"), output, STOP, MIX2_U_ROW, 2);
        let output = run(&dir, "blastp", &ucz, &list, (&off, "6 qseqid slen"));
        let rows = b"mix2_u\t140\nmix2_c\t140\n";
        check(&format!("{block} load"), output, STOP, rows, 2);
        for (name, path, reports) in [("ucz", &ucz, ucz_8), ("uzc", &uzc, uzc_8)] {
            let output = run(&dir, "blastp", path, &list, (&off, "8"));
            let cell = format!("{block} {name} 8");
            check(&cell, output, refusal.as_bytes(), reports, 1);
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The twin of K-N in BLASTP and psiblast: with the prefetch off LOSAT refuses a reported title
/// with a byte outside ' ' to '~' that the reports may read (`tchar/tc_fam5_p`'s FAM A titles,
/// 0xE9, which the third query `qa` reports); NCBI's run ends at the second batch's load and reads
/// none of them. The rows of `6 qseqid nident` load each subject, in both programs. Those of
/// `6 qseqid slen` read its length alone: BLASTP's then refuse no title of a database without a
/// seqid or taxid filter (`TitleReads::SeqAligns`), wherever the run ends, and only psiblast's
/// (always `TitleReads::Reports`) need the run's end there.
#[test]
fn blastp_checks_the_reported_titles_of_the_batches_the_run_reaches() {
    let dir = temp_dir("blastp-kn");
    let ma = query(
        &dir,
        "ma.faa",
        &[("multidb/mix2_qc.faa", 0..2), ("tchar/tc_qaba.faa", 0..1)],
    );
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_fam5_p"];
    for program in ["blastp", "psiblast"] {
        for outfmt in ["6 qseqid slen", "6 qseqid nident"] {
            let output = run(&dir, program, &ma, &list, (BATCH_1_OFF, outfmt));
            check(
                &format!("{program} {outfmt}"),
                output,
                STOP,
                b"mix2_u\t140\nmix2_c\t140\n",
                2,
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// K-X: TBLASTX's custom tables are written after its batch loop, where a later batch's refusal
/// came first. `multidb/mix2_q.fna` (glob1 of `nnp`, then HBA1, which hits `na`) and a third query
/// that reads `tchar/tc_v5z_n`'s z1 (LOSAT's refusal of its `lcl|` id) or `tchar/tc_du5_n`'s
/// titles (LOSAT's refusal of the order of NCBI's warning of a UTF8String header among their
/// posts), with the prefetch off: the second query's report loads `na`'s subject, whose lookup
/// walks `nnp` (no accession table) and throws where the row reads its length, and NCBI's run ends
/// there; also with FAM A's titles (`tchar/tc_fam5_n`) and w1's (`tchar/tc_v5_n`, a subject with
/// parsed Seq-ids whose title holds 0xE9), which the writer's checks of the reported titles refused
/// (K-N's twins): they still do for the rows of `6 qseqid nident`, which load the subject, where
/// the run reaches the batch; those of `6 qseqid slen` read its length alone and refuse no such
/// title (`TitleReads::SeqAligns`).
#[test]
fn tblastx_writes_the_tables_where_the_run_ends_before_a_refused_batch() {
    let dir = temp_dir("tblastx-kx");
    for (name, third, db) in [
        ("mz.fna", ("tchar/tc_qv5z.fna", 1..2), "tchar/tc_v5z_n"),
        ("mdu.fna", ("tchar/tc_qdu.fna", 0..1), "tchar/tc_du5_n"),
        ("ma.fna", ("tchar/tc_qaba.fna", 0..1), "tchar/tc_fam5_n"),
        ("mw.fna", ("tchar/tc_qv5.fna", 0..1), "tchar/tc_v5_n"),
    ] {
        let path = query(&dir, name, &[("multidb/mix2_q.fna", 0..2), third]);
        let list = ["multidb/na", "multidb/nnp", db];
        for (outfmt, rows) in [
            ("6 qseqid slen", "mix2_u\t1043\nENST00000320868.9\t577\n"),
            ("6 qseqid nident", "mix2_u\t332\nENST00000320868.9\t192\n"),
        ] {
            let output = run(&dir, "tblastx", &path, &list, (BATCH_1_OFF, outfmt));
            check(
                &format!("tblastx {name} {outfmt}"),
                output,
                STOP,
                rows.as_bytes(),
                2,
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The same batch where NCBI's run reaches it: outfmt 8 loads no reported subject (NCBI writes z1's
/// Seq-align with its id's posts, exit status 0); LOSAT's refusal, before any byte.
#[test]
fn tblastx_refuses_a_batch_the_run_reaches() {
    let dir = temp_dir("tblastx-kx-reached");
    let mz = query(
        &dir,
        "mz.fna",
        &[("multidb/mix2_q.fna", 0..2), ("tchar/tc_qv5z.fna", 1..2)],
    );
    let list = ["multidb/na", "multidb/nnp", "tchar/tc_v5z_n"];
    let output = run(&dir, "tblastx", &mz, &list, (BATCH_1_OFF, "8"));
    check(
        "tblastx 8",
        output,
        z1_refusal(17, "TBLASTX").as_bytes(),
        b"",
        1,
    );
    std::fs::remove_dir_all(&dir).unwrap();
}
