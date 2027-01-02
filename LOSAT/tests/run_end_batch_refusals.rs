//! LOSAT's refusals of a query batch that NCBI BLAST+ 2.17.0's run never reaches (line RG-XT item
//! X7-2h-U12). NCBI searches, prefetches and reports one batch after the other, and its run ends
//! where a batch's prefetch stops or where a report's load throws: NCBI's application ends there
//! (`BLAST Database error`, exit status 2) and never reads a later batch. psiblast
//! reads the titles of every batch of its call at once, and refuses the whole run where a later
//! batch's read meets a title or Seq-id that LOSAT does not write as NCBI (K-B); and it checks the
//! reported titles of every batch, also of those after the report whose load ended the run (the twin
//! of TBLASTN's K-N), as its XML2 and JSON documents read the reported subjects' taxids. BLASTP
//! (#2709), TBLASTN (#2736) and TBLASTX look no Seq-id up, so their runs reach every batch. The rows
//! `db.runend.*` (`tests/db_search_manifest/*.runend.tsv`, NCBI's frozen bytes) pin the rest: the title posts
//! of a batch after the run's end (review RVU12A F1), the reported titles that only the reports
//! after the load that ends the run read, in that load's own batch or after the throwing `Hit`
//! (F2), and the XML2 and JSON documents' taxid reads (N1).
//! A refusal of a batch that the run reaches stays (before the first byte). BLASTN, BLASTP, BLASTX,
//! TBLASTN and TBLASTX look no Seq-id up, so their runs reach every batch.
//!
//! Cells: the list `multidb/pa ids/noacc_v5` (or `multidb/na multidb/nnp`) with a database of `tchar/`, whose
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

/// K-B: psiblast reads the third batch's z1 (`tchar/tc_v5z_p`, its `lcl|` id with the byte 0xE9),
/// which LOSAT refuses, where NCBI's run ends at the second batch: `mix2_c`'s prefetch stops at
/// `pa`'s accession (outfmt 6: the first batch's row, then NCBI's error), or with the prefetch off
/// its report's load of `pa`'s subject throws (`6 qseqid slen`: the rows up to it). NCBI never
/// reads z1. BLASTP (#2709) looks no id up, so its run reaches z1's batch: see
/// `blastp_refuses_the_title_read_of_a_batch_the_run_reaches`.
#[test]
fn psiblast_drops_the_title_read_refusal_of_a_batch_after_the_run_ends() {
    let dir = temp_dir("psiblast-kb");
    let mz = query(
        &dir,
        "mz.faa",
        &[("multidb/mix2_qc.faa", 0..2), ("tchar/tc_qv5z.faa", 1..2)],
    );
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_v5z_p"];
    let program = "psiblast";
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
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The same batch where NCBI's run reaches it: outfmt 8 neither prefetches nor loads a reported
/// subject (NCBI writes z1's Seq-align with its id's posts, exit status 0), and z1 alone; LOSAT's
/// refusal of the read, before any byte. BLASTP (#2709) looks no Seq-id up: its run reaches z1's
/// batch where NCBI's ends, in the outfmts whose prefetch or load stops NCBI (6 of the stopping
/// prefetch, `6 qseqid slen` of the load, and w1's stop in the first batch), and refuses it too.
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
    let output = run(&dir, "blastp", &mz, &list, (BATCH_1, "6"));
    check(
        "blastp 6, NCBI's stop",
        output,
        z1_refusal(15, "BLASTP").as_bytes(),
        b"",
        1,
    );
    let output = run(&dir, "blastp", &mz, &list, (BATCH_1_OFF, "6 qseqid slen"));
    check(
        "blastp slen, NCBI's throw",
        output,
        z1_refusal(15, "BLASTP").as_bytes(),
        b"",
        1,
    );
    let qv5z = fixtures().join("tchar/tc_qv5z.faa");
    let w1_list = ["tchar/tc_fam5_p", "tchar/tc_v5_p", "tchar/tc_v5z_p"];
    let output = run(&dir, "blastp", &qv5z, &w1_list, (BATCH_1, "6"));
    check(
        "blastp w1",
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
/// blocks of 1 letter hold a batch each and the first of 141 holds two. BLASTP looks no Seq-id up
/// (#2709), so its run has no end before z1's batch, which LOSAT refuses, wherever that batch lies:
/// the refusal comes before the first byte of the block that holds it and after the reports of the
/// blocks before (decision X-98-1), which are those of a run of their queries alone: NCBI's bytes
/// in outfmt 8 (ASN.1, which looks nothing up), and in `6` and `6 qseqid slen` those of LOSAT's run
/// of the same queries alone, whose first row is NCBI's (`MIX2_U_ROW`, its frozen bytes).
#[test]
fn blastp_refuses_a_batch_in_query_blocks_after_the_reports_before_it() {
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
    // The reports of the queries `files` alone, one block (`-out` bytes).
    let alone = |name: &str, files: &[(&str, std::ops::Range<usize>)], env, outfmt| {
        let path = query(&dir, name, files);
        let env = blocks("0", env);
        let (output, reports) = run(&dir, "blastp", &path, &list, (&env, outfmt));
        assert!(
            output.status.success() && output.stderr.is_empty(),
            "{name} {outfmt}"
        );
        assert!(!reports.is_empty(), "{name} {outfmt}");
        reports
    };
    // [outfmt, env, the reports of U alone, of U and C alone]
    let cells: Vec<(&str, &[(&str, &str)], Vec<u8>, Vec<u8>)> = [
        ("6", BATCH_1),
        ("6 qseqid slen", BATCH_1_OFF),
        ("8", BATCH_1_OFF),
    ]
    .into_iter()
    .map(|(outfmt, env)| {
        let u = alone("u.faa", &[U], env, outfmt);
        let uc = alone("uc.faa", &[U, C], env, outfmt);
        (outfmt, env, u, uc)
    })
    .collect();
    assert!(cells[0].2 == MIX2_U_ROW, "the first row of `6` is NCBI's");
    let refusal = z1_refusal(15, "BLASTP");
    for block in ["0", "1", "141"] {
        for (outfmt, env, u, uc) in cells.iter().map(|(o, e, u, uc)| (*o, *e, u, uc)) {
            let env = blocks(block, env);
            // What the blocks before z1's batch have written: none in one block, else those of
            // the queries before z1 (`ucz`: U and C, in block 141 too; `uzc`: U, but in block 141
            // none, as U and z1 are in one).
            let (ucz_reports, uzc_reports) = match block {
                "0" => (&b""[..], &b""[..]),
                "1" => (&uc[..], &u[..]),
                _ => (&uc[..], &b""[..]),
            };
            for (name, path, reports) in [("ucz", &ucz, ucz_reports), ("uzc", &uzc, uzc_reports)] {
                let output = run(&dir, "blastp", path, &list, (&env, outfmt));
                let cell = format!("{block} {name} {outfmt}");
                check(&cell, output, refusal.as_bytes(), reports, 1);
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The twin of K-N in psiblast: with the prefetch off LOSAT refuses a reported title with a byte
/// outside ' ' to '~' that the reports may read (`tchar/tc_fam5_p`'s FAM A titles, 0xE9, which the
/// third query `qa` reports); NCBI's run ends at the second batch's load and reads none of them.
/// The rows of `6 qseqid nident` load each subject. Those of `6 qseqid slen` read its length
/// alone: psiblast's (always `TitleReads::Reports`) need the run's end there.
#[test]
fn psiblast_checks_the_reported_titles_of_the_batches_the_run_reaches() {
    let dir = temp_dir("psiblast-kn");
    let ma = query(
        &dir,
        "ma.faa",
        &[("multidb/mix2_qc.faa", 0..2), ("tchar/tc_qaba.faa", 0..1)],
    );
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_fam5_p"];
    for outfmt in ["6 qseqid slen", "6 qseqid nident"] {
        let output = run(&dir, "psiblast", &ma, &list, (BATCH_1_OFF, outfmt));
        check(
            &format!("psiblast {outfmt}"),
            output,
            STOP,
            b"mix2_u\t140\nmix2_c\t140\n",
            2,
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// BLASTP shows each hit's own record and looks no Seq-id up (#2709), so its run goes on where
/// NCBI's ends, as TBLASTX's below: the queries `mix2_u`, `mix2_c` and `qa`, whose second report
/// NCBI ends at the load of `pa`'s subject, with the prefetch off. The rows of `6 qseqid slen`
/// read a length alone (`TitleReads::SeqAligns`): the rows of all three queries, each with the
/// length of the sequence that it is a hit of, and the posts of `qa`'s titles (FAM A's, 0xE9);
/// those of `6 qseqid nident` load each subject, and LOSAT refuses the title. The rows are
/// NCBI 2.17.0's on this laptop, 2027-01-01: its runs of `mix2_u` and `mix2_c` on `pa` and on
/// `ids/noacc_v5` and of `qa` on `tchar/tc_fam5_p`, each alone (no lookup), with the same rows
/// (the same multiset) and the posts of the last (`BATCH_SIZE=1 PRE_FETCH_SEQS_LIMIT=0`).
#[test]
fn blastp_goes_on_past_the_lookup_that_ends_ncbis_run_and_checks_the_titles_it_reads() {
    let dir = temp_dir("blastp-kn");
    let ma = query(
        &dir,
        "ma.faa",
        &[("multidb/mix2_qc.faa", 0..2), ("tchar/tc_qaba.faa", 0..1)],
    );
    let list = ["multidb/pa", "ids/noacc_v5", "tchar/tc_fam5_p"];
    let mut rows = String::from("mix2_u\t140\nmix2_c\t140\n");
    for length in [142, 141, 142, 142, 141, 141, 142, 142, 141, 141, 142, 142] {
        rows.push_str(&format!("mix2_c\t{length}\n"));
    }
    rows.push_str(&"qa\t60\n".repeat(6));
    let posts: Vec<u8> = (0..6)
        .flat_map(|number| {
            let mut post = b"Error: (803.7) [blastp] Blast-def-line-set.E.title\n".to_vec();
            post.extend_from_slice(b"Bad char [0xE9] in string at byte 16\n");
            post.extend_from_slice(format!("f0{number} fam").as_bytes());
            post.extend_from_slice(b"\xe9\n");
            post
        })
        .collect();
    let output = run(&dir, "blastp", &ma, &list, (BATCH_1_OFF, "6 qseqid slen"));
    check("blastp slen", output, &posts, rows.as_bytes(), 0);
    let refusal = "Error: database sequence 15 has a stored title with a byte outside ' ' to '~' \
                   (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the \
                   definition line); this is not supported by LOSAT's BLASTP\n";
    let output = run(&dir, "blastp", &ma, &list, (BATCH_1_OFF, "6 qseqid nident"));
    check("blastp nident", output, refusal.as_bytes(), b"", 1);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// TBLASTX shows each hit's own record and looks no Seq-id up, so its run goes on where NCBI's ends:
/// `multidb/mix2_q.fna` (glob1 of `nnp`, then HBA1, which hits `na`), whose second report NCBI ends
/// at the load of `na`'s subject (the lookup walks `nnp`, which has no accession table), then a third
/// query that reads `tchar/tc_v5z_n`'s z1 (LOSAT's refusal of its `lcl|` id) or `tchar/tc_du5_n`'s
/// titles (LOSAT's refusal of the order of NCBI's warning of a UTF8String header among their
/// posts), with the prefetch off: that batch's refusal, before the first byte. FAM A's titles
/// (`tchar/tc_fam5_n`) and w1's (`tchar/tc_v5_n`), which hold 0xE9, are refused for the rows of
/// `6 qseqid nident`, which load the subject; those of `6 qseqid slen` read its length alone
/// (`TitleReads::SeqAligns`): the rows of all three queries, each with the length of the sequence
/// that it is a hit of (the records of `na.fa` and `nnp.fa`), and the posts of the third's titles.
#[test]
fn tblastx_goes_on_past_the_lookup_that_ends_ncbis_run_to_a_refused_batch() {
    let dir = temp_dir("tblastx-kx");
    let title = |sequence: usize, words: &str| {
        format!(
            "Error: database sequence {sequence} has a stored title with a byte outside ' ' to \
             '~'{words}; this is not supported by LOSAT's TBLASTX\n"
        )
    };
    let shown = " (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the \
                 definition line)";
    let order = ", in a query batch whose reads also post NCBI BLAST+'s warning of a UTF8String \
                 header (803.10), whose order among their error messages LOSAT does not reproduce";
    let mut rows = String::from("mix2_u\t1043\n");
    for length in [
        577, 577, 576, 564, 651, 633, 628, 586, 623, 650, 590, 661, 547, 667,
    ] {
        rows.push_str(&format!("ENST00000320868.9\t{length}\n"));
    }
    let fam_posts: Vec<u8> = (0..6)
        .flat_map(|number| {
            let mut post = b"Error: (803.7) [tblastx] Blast-def-line-set.E.title\n".to_vec();
            post.extend_from_slice(b"Bad char [0xE9] in string at byte 16\n");
            post.extend_from_slice(format!("f0{number} fam").as_bytes());
            post.extend_from_slice(b"\xe9\n");
            post
        })
        .collect();
    // The third query, its database, the refusal of both tables, or that of `nident` with the
    // third query's rows of `slen` and their posts.
    let cells = [
        (
            ("mz.fna", ("tchar/tc_qv5z.fna", 1..2), "tchar/tc_v5z_n"),
            z1_refusal(17, "TBLASTX"),
            None,
        ),
        (
            ("mdu.fna", ("tchar/tc_qdu.fna", 0..1), "tchar/tc_du5_n"),
            title(18, order),
            None,
        ),
        (
            ("ma.fna", ("tchar/tc_qaba.fna", 0..1), "tchar/tc_fam5_n"),
            title(17, shown),
            Some(("qa\t180\n".repeat(6), fam_posts)),
        ),
        (
            ("mw.fna", ("tchar/tc_qv5.fna", 0..1), "tchar/tc_v5_n"),
            title(17, shown),
            Some(("qv5\t210\n".to_string(), w1_post("tblastx"))),
        ),
    ];
    for ((name, third, db), refusal, written) in cells {
        let path = query(&dir, name, &[("multidb/mix2_q.fna", 0..2), third]);
        let list = ["multidb/na", "multidb/nnp", db];
        for outfmt in ["6 qseqid slen", "6 qseqid nident"] {
            let cell = format!("tblastx {name} {outfmt}");
            let output = run(&dir, "tblastx", &path, &list, (BATCH_1_OFF, outfmt));
            match &written {
                Some((last, posts)) if outfmt == "6 qseqid slen" => {
                    check(&cell, output, posts, format!("{rows}{last}").as_bytes(), 0);
                }
                _ => check(&cell, output, refusal.as_bytes(), b"", 1),
            }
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
