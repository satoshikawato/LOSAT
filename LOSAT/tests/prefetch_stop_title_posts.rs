//! The title posts of the batch whose prefetch stops (line RG-XT item L2R-F1, X7-2h PR 2): the
//! list `multidb/lda multidb/ldp tchar/tc_v5_p` (and its nucleotide twin) reports the title
//! `w1 fam\xE9one` of `tc_v5`, whose byte 0xE9 NCBI BLAST+ 2.17.0 reads as a bad character and
//! posts (`803.7`) as it makes the batch's Seq-aligns, and its prefetch stops at `multidb/ldp`'s
//! accession, which it looks up in a list with a database that has no accession table
//! (`multidb/lda`). NCBI posts the batch's Seq-align title first, then stops with "DB contains no
//! accession info." (exit status 2), in every format that prefetches (0, 3, 5, 6, 7, 10, 15, 18;
//! frozen on ws in `rgxt76dev_lr/s1/*.nerr`); outfmt 8 does not prefetch and posts the title
//! alone (exit status 0). LOSAT dropped the post in BLASTP and TBLASTN and wrote it twice in BLASTN
//! and TBLASTX (its Seq-align post and the post of the prefetch's own load, which NCBI does not
//! reach). PSIBLAST,
//! which prunes its batch after the traceback, refuses the batch: LOSAT does not know which of
//! its traceback's titles NCBI's Seq-aligns read before the stop. With a taxonomy database that
//! writes a text at a load that looks a taxid up (`tests/seqdb/taxdb/bad_magic`, `-outfmt` 0 and 6;
//! NCBI 2.17.0 on ws, `rgxt76dev_lr/p4`), NCBI writes the same: the stop comes before the batch's
//! loads; BLASTN, TBLASTN and TBLASTX refused, their check of the loads' title posts asking loads
//! after the stop.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command.env_remove("BLASTDB").env_remove("BATCH_SIZE");
    command
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat-prefetch-stop-title-posts-{tag}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search")
}

/// The records of `files` (paths under `tests/db_search/`) in one query file.
fn query(dir: &Path, name: &str, files: &[&str]) -> PathBuf {
    let mut text = String::new();
    for file in files {
        text.push_str(&std::fs::read_to_string(fixtures().join(file)).unwrap());
        if !text.ends_with('\n') {
            text.push('\n');
        }
    }
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

/// The letters of the first record of `file` (a path under `tests/db_search/`).
fn letters(file: &str) -> String {
    let text = std::fs::read_to_string(fixtures().join(file)).unwrap();
    text.split('>')
        .nth(1)
        .unwrap()
        .lines()
        .skip(1)
        .collect::<String>()
}

fn list(kind: &str) -> String {
    let at = fixtures();
    format!(
        "{} {} {}",
        at.join(format!("multidb/lda{kind}")).display(),
        at.join(format!("multidb/ldp{kind}")).display(),
        at.join(format!(
            "tchar/tc_v5_{}",
            if kind.is_empty() { "p" } else { "n" }
        ))
        .display()
    )
}

fn run(
    dir: &Path,
    program: &str,
    (query, extra): (&Path, &[&str]),
    (db, taxdb): (&str, Option<&Path>),
    outfmt: &str,
) -> Output {
    let mut command = losat();
    if let Some(taxdb) = taxdb {
        command.env("BLASTDB", taxdb);
    }
    command
        .arg(program)
        .arg("-query")
        .arg(query)
        .args(["-db", db, "-num_threads", "1", "-evalue", "1e-10"])
        .args(extra)
        .args(["-outfmt", outfmt, "-out"])
        .arg(dir.join(format!("{program}_{outfmt}.out")))
        .output()
        .unwrap()
}

/// NCBI BLAST+ 2.17.0's post of the title `w1 fam\xE9one` (in LOSAT's words where they differ).
fn post(program: &str) -> Vec<u8> {
    let mut post = format!("Error: (803.7) [{program}] Blast-def-line-set.E.title\n").into_bytes();
    post.extend_from_slice(b"Bad char [0xE9] in string at byte 18\nw1 fam\xe9one\n");
    post
}

const STOP: &[u8] = b"LOSAT database error: DB contains no accession info.\n";

fn check(program: &str, query: (&Path, &[&str]), db: &str, dir: &Path) {
    let bad_magic = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let cells = ["0", "5", "6", "18", "8"].map(|outfmt| (outfmt, None));
    let taxdb_cells = ["0", "6"].map(|outfmt| (outfmt, Some(bad_magic.as_path())));
    for (outfmt, taxdb) in cells.into_iter().chain(taxdb_cells) {
        let output = run(dir, program, query, (db, taxdb), outfmt);
        let mut want = post(program);
        let status = if outfmt == "8" {
            Some(0)
        } else {
            want.extend_from_slice(STOP);
            Some(2)
        };
        let cell = format!("{program} -outfmt {outfmt} BLASTDB {taxdb:?}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&want),
            "{cell}"
        );
        assert_eq!(output.stderr, want, "{cell}");
        assert_eq!(output.status.code(), status, "{cell}");
    }
}

#[test]
fn blastp_posts_the_stopping_batch_seq_align_title_before_the_stop() {
    let dir = temp_dir("blastp");
    let query = query(&dir, "q.faa", &["multidb/mix2_q.faa", "tchar/tc_qv5.faa"]);
    check("blastp", (&query, &[]), &list(""), &dir);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn blastn_posts_the_stopping_batch_seq_align_title_once_before_the_stop() {
    let dir = temp_dir("blastn");
    let query = query(&dir, "q.fna", &["multidb/mix2_q.fna", "tchar/tc_qv5.fna"]);
    check("blastn", (&query, &[]), &list("n"), &dir);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn tblastx_posts_the_stopping_batch_seq_align_title_once_before_the_stop() {
    let dir = temp_dir("tblastx");
    let query = query(&dir, "q.fna", &["multidb/mix2_q.fna", "tchar/tc_qv5.fna"]);
    check("tblastx", (&query, &["-max_hsps", "1"]), &list("n"), &dir);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn tblastn_posts_the_stopping_batch_seq_align_title_before_the_stop() {
    let dir = temp_dir("tblastn");
    let query = query(&dir, "q.faa", &["multidb/mix2_qt.faa", "tchar/tc_qv5.faa"]);
    check("tblastn", (&query, &[]), &list("n"), &dir);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Where the prefetch does not stop, the check of its loads among the posts of their titles still
/// refuses a load that writes a text of the run's taxonomy database (the rows
/// `db.tchar.{blastn,tblastx,tblastn}.tax.r6`, `tests/db_search_manifest/`): BLASTN and TBLASTX
/// hold the refusal until their prefetch does not stop, TBLASTN asks it as the batch's prefetch
/// begins.
#[test]
fn a_prefetch_that_does_not_stop_refuses_a_load_that_writes_a_taxonomy_text() {
    let bad_magic = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let db = fixtures().join("tchar/tc_tax_n");
    for (program, query) in [
        ("blastn", "tchar/tc_q1.fna"),
        ("tblastx", "tchar/tc_q1.fna"),
        ("tblastn", "tchar/tc_q1.faa"),
    ] {
        let output = losat()
            .env("BLASTDB", &bad_magic)
            .arg(program)
            .arg("-query")
            .arg(fixtures().join(query))
            .arg("-db")
            .arg(&db)
            .args(["-num_threads", "1", "-outfmt", "6"])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains(
                "a load of the batch's prefetch writes a text of the run's taxonomy database"
            ),
            "{program}: {stderr}"
        );
        assert!(output.stdout.is_empty(), "{program}");
        assert_eq!(output.status.code(), Some(1), "{program}");
    }
}

/// PSIBLAST with one query, `ldo_c`'s letters then `qv5`'s (one batch): the batch reports the
/// title and stops; LOSAT refuses it as it refuses that title where it writes the report alone.
#[test]
fn psiblast_refuses_a_stopping_batch_whose_traceback_reports_a_posting_title() {
    let dir = temp_dir("psiblast");
    let query = dir.join("chim.faa");
    std::fs::write(
        &query,
        format!(
            ">chim ldo_c+qv5\n{}{}\n",
            letters("multidb/ldo_qc.faa"),
            letters("tchar/tc_qv5.faa")
        ),
    )
    .unwrap();
    for outfmt in ["0", "6"] {
        let output = run(&dir, "psiblast", (&query, &[]), (&list(""), None), outfmt);
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            "Error: database sequence 3 has a stored title with a byte outside ' ' to '~' (NCBI \
             BLAST+ shows it as '#' and writes an error message each time it reads the definition \
             line); this is not supported by LOSAT's PSIBLAST\n",
            "psiblast -outfmt {outfmt}"
        );
        assert_eq!(output.status.code(), Some(1), "psiblast -outfmt {outfmt}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
