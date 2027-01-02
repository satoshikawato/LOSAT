//! The title posts of the batch whose prefetch stops (line RG-XT item L2R-F1, X7-2h PR 2): the
//! list `multidb/lda multidb/ldp tchar/tc_v5_p` (and its nucleotide twin) reports the title
//! `w1 fam\xE9one` of `tc_v5`, whose byte 0xE9 NCBI BLAST+ 2.17.0 reads as a bad character and
//! posts (`803.7`) as it makes the batch's Seq-aligns, and its prefetch stops at `multidb/ldp`'s
//! accession, which it looks up in a list with a database that has no accession table
//! (`multidb/lda`). NCBI posts the batch's Seq-align title first, then stops with "DB contains no
//! accession info." (exit status 2), in every format that prefetches (0, 3, 5, 6, 7, 10, 15, 18;
//! frozen on ws in `rgxt76dev_lr/s1/*.nerr`); outfmt 8 does not prefetch and posts the title
//! alone (exit status 0). LOSAT dropped the post in TBLASTN. BLASTN, BLASTP, BLASTX and
//! TBLASTX show each hit as the record that it is aligned to, look no id up and have no such
//! stop: they refuse the title, which their reports read. So do PSIBLAST and DELTABLAST, which
//! post a title that no report reads (a subject with score 0 alone) and go on. With a taxonomy database that
//! writes a text at a load that looks a taxid up (`tests/seqdb/taxdb/bad_magic`, `-outfmt` 0 and 6;
//! NCBI 2.17.0 on ws, `rgxt76dev_lr/p4`), NCBI writes the same: the stop comes before the batch's
//! loads; TBLASTN refused, its check of the loads' title posts asking loads
//! after the stop (BLASTN and TBLASTX, without a stop, refuse there; BLASTN posts the title first,
//! as NCBI does before a taxonomy text where no prefetch stops: ws 2027-01-01).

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

/// BLASTP, as TBLASTX below, looks no id up and has no such stop: it refuses the title in the
/// formats that read it (0, 5, 6 and 18), and outfmt 8 posts it alone, as NCBI does (NCBI
/// BLAST+ 2.17.0 on this laptop, 2027-01-01: the post of outfmt 8, exit status 0; its stop in the
/// other formats comes from the lookup of the hit's id, #2709 class 5, which LOSAT does not copy).
#[test]
fn blastp_has_no_stop_and_refuses_the_title_that_posts() {
    let dir = temp_dir("blastp");
    let query = query(&dir, "q.faa", &["multidb/mix2_q.faa", "tchar/tc_qv5.faa"]);
    let bad_magic = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let db = list("");
    let refusal = "Error: database sequence 3 has a stored title with a byte outside ' ' to '~' \
                   (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the \
                   definition line)";
    let program = "; this is not supported by LOSAT's BLASTP\n";
    for (outfmt, taxdb) in [
        ("0", None),
        ("5", None),
        ("6", None),
        ("18", None),
        ("0", Some(bad_magic.as_path())),
        ("6", Some(bad_magic.as_path())),
    ] {
        let output = run(&dir, "blastp", (&query, &[]), (&db, taxdb), outfmt);
        let cell = format!("-outfmt {outfmt} BLASTDB {taxdb:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.starts_with(refusal), "{cell}: {stderr}");
        assert!(stderr.ends_with(program), "{cell}: {stderr}");
        assert_eq!(stderr.lines().count(), 1, "{cell}: {stderr}");
        assert_eq!(output.status.code(), Some(1), "{cell}");
    }
    let output = run(&dir, "blastp", (&query, &[]), (&db, None), "8");
    assert_eq!(output.stderr, post("blastp"));
    assert_eq!(output.status.code(), Some(0));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// BLASTN and TBLASTX go on where NCBI's lookup of an id ends its run, and refuse the title in the formats
/// that read it (0, 5, 6 and 18), as in a list without such a lookup; outfmt 8 posts it alone, as
/// NCBI does. Where a load writes a taxonomy text, BLASTN's refusal comes after the post of the
/// batch's Seq-aligns, the first message of NCBI's run without a stop.
#[test]
fn blastn_and_tblastx_have_no_stop_and_refuse_the_title_that_posts() {
    for (name, extra) in [("blastn", &[][..]), ("tblastx", &["-max_hsps", "1"])] {
        let dir = temp_dir(name);
        let query = query(&dir, "q.fna", &["multidb/mix2_q.fna", "tchar/tc_qv5.fna"]);
        let bad_magic = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
        let bad_magic = Some(bad_magic.as_path());
        let (db, input) = (list("n"), (query.as_path(), extra));
        let refusal =
            "Error: database sequence 3 has a stored title with a byte outside ' ' to '~' \
                   (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the \
                   definition line)";
        let program = format!(
            "; this is not supported by LOSAT's {}\n",
            name.to_uppercase()
        );
        let load = ", in a query batch whose prefetch LOSAT does not model: a load of the batch's \
                prefetch writes a text of the run's taxonomy database";
        // BLASTN has posted the batch's Seq-align title when it asks its loads.
        let posted = match name {
            "blastn" => post(name),
            _ => Vec::new(),
        };
        for (outfmt, taxdb, start) in [
            ("0", None, format!("{refusal}{program}")),
            ("5", None, format!("{refusal}{program}")),
            ("6", None, format!("{refusal}{program}")),
            ("18", None, format!("{refusal}{program}")),
            ("0", bad_magic, format!("{refusal}{load}")),
            ("6", bad_magic, format!("{refusal}{load}")),
        ] {
            let output = run(&dir, name, input, (&db, taxdb), outfmt);
            let cell = format!("{name} -outfmt {outfmt} BLASTDB {taxdb:?}");
            let before = if taxdb.is_some() { &posted[..] } else { b"" };
            let stderr = output.stderr.strip_prefix(before);
            let stderr = stderr.unwrap_or_else(|| panic!("{cell}: {output:?}"));
            let stderr = String::from_utf8_lossy(stderr);
            assert!(stderr.starts_with(&start), "{cell}: {stderr}");
            assert!(stderr.ends_with(&program), "{cell}: {stderr}");
            assert_eq!(stderr.lines().count(), 1, "{cell}: {stderr}");
            assert_eq!(output.status.code(), Some(1), "{cell}");
        }
        let output = run(&dir, name, input, (&db, None), "8");
        assert_eq!(output.stderr, post(name), "{name}");
        assert_eq!(output.status.code(), Some(0), "{name}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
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

/// PSIBLAST with one query, `ldo_c`'s letters then `qv5`'s (one batch), which reports the title:
/// NCBI's prefetch stops; LOSAT has no such stop and refuses the title that its report reads.
#[test]
fn psiblast_refuses_a_reported_title_that_posts_where_ncbis_prefetch_stops() {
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
    for outfmt in ["0", "6", "18"] {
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

/// A database title that only a sequence without a Seq-align has (all its hits score 0 in the
/// traceback, PR #2201, review 24 N7) is read where the batch's Seq-aligns are made: one post, also
/// in the programs that cut the lists after the traceback. NCBI 2.17.0 then stops, as it looks
/// `ldp`'s accession up (2026-12-26). PSIBLAST and DELTABLAST write each hit as its own record, look
/// no id up and go on: exit status 0 and the report of the same search where the title is clean.
/// NCBI writes the post once and the same rows, and no stop, on `multidb/ldp` and that database made
/// with `-parse_seqids`, where its lookups find a table in each (2027-01-03). A query of `head`, then
/// of `ldp`'s letters, on `multidb/lda multidb/ldp` and a database whose x1 has the title and the
/// letters `x1`. `score0_title_posts.rs` has BLASTP's case.
#[test]
fn the_title_of_a_subject_with_score_0_alone_posts_once_where_ncbis_prefetch_stops() {
    const G: (&str, &str) = ("GGGSSSAGGSGAAG", "AGAGAGAGGGAGGAAGGGGGGGGGTCNVQVHV");
    const K: (&str, &str) = ("KERRKKRKKKKRKNNNNN", "VKRREELRREEELRNNERRRVKKRR");
    let dir = temp_dir("score0");
    let rpsdb = fixtures().join("dlz/dg");
    let rounds = ["-num_iterations", "2"];
    let domains = ["-rpsdb", rpsdb.to_str().unwrap()];
    for (program, (head, x1), extra) in [
        ("psiblast", G, &[][..]),
        ("psiblast", G, &rounds),
        ("deltablast", K, &domains),
    ] {
        let (query, input, db) = (dir.join("z.faa"), dir.join("s.faa"), dir.join("s"));
        let ldp = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHG";
        std::fs::write(&query, format!(">Q1\n{head}{ldp}\n")).unwrap();
        std::fs::write(
            &input,
            format!(">x0 f\nGG\n>x1 zeroQZQZP\n{x1}\n>x2 f\nGG\n"),
        )
        .unwrap();
        let made = losat()
            .args(["makeblastdb", "-dbtype", "prot", "-in"])
            .arg(&input)
            .arg("-out")
            .arg(&db)
            .output()
            .unwrap();
        assert!(made.status.success());
        let headers = dir.join("s.phr");
        let mut bytes = std::fs::read(&headers).unwrap();
        let at = bytes.windows(4).position(|at| at == b"QZQZ").unwrap();
        let clean = bytes.clone();
        bytes[at + 1] = 0xe9;
        let multidb = fixtures().join("multidb");
        let list = format!("{0}/lda {0}/ldp {1}", multidb.display(), db.display());
        // The formats 6 and 0 cut the lists after the traceback, 18 does not.
        for outfmt in ["6", "0", "18"] {
            let options = [&["-evalue", "1e6", "-seg", "no"], extra].concat();
            let search = |bytes: &[u8]| {
                std::fs::write(&headers, bytes).unwrap();
                losat()
                    .args([program, "-query"])
                    .arg(&query)
                    .args(["-db", &list, "-num_threads", "1", "-outfmt", outfmt])
                    .args(&options)
                    .output()
                    .unwrap()
            };
            let (clean, output) = (search(&clean), search(&bytes));
            let mut want =
                format!("Error: (803.7) [{program}] Blast-def-line-set.E.title\n").into_bytes();
            want.extend_from_slice(b"Bad char [0xE9] in string at byte 20\nx1 zeroQ\xe9QZP\n");
            // The rounds' own warnings (`-num_iterations 2`).
            want.extend_from_slice(&clean.stderr);
            let cell = format!("{program} {extra:?} -outfmt {outfmt}");
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                String::from_utf8_lossy(&want),
                "{cell}"
            );
            assert_eq!(output.stderr, want, "{cell}");
            assert_eq!(output.status.code(), Some(0), "{cell}");
            let report = String::from_utf8_lossy(&output.stdout);
            assert!(
                outfmt == "18" || report.contains("NP_000002.1"),
                "{cell}: {report}"
            );
            assert!(
                !report.is_empty() && output.stdout == clean.stdout,
                "{cell}"
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A path under `tests/db_search/tchar/`.
fn tchar(name: &str) -> PathBuf {
    fixtures().join("tchar").join(name)
}

/// The `-db` list of the databases `names` (paths under `tests/db_search/`).
fn db_list(names: &[&str]) -> String {
    names
        .iter()
        .map(|name| fixtures().join(name).display().to_string())
        .collect::<Vec<_>>()
        .join(" ")
}

/// The `-outfmt` of most cells (`tchar_run`).
const ROWS: &str = "6 qseqid sseqid stitle";

/// A batch per query of the `tchar/` queries (`tchar_run`).
const BATCH_50: &[(&str, &str)] = &[("BATCH_SIZE", "50")];

/// `program` (`extra` its own arguments) on the list `db` (paths under `tests/db_search/`) with the
/// query `query`, with the environment `env` (`BATCH_50`: a batch per query), in `-outfmt`
/// `outfmt`: its output and the bytes of its `-out` file.
fn tchar_run(
    dir: &Path,
    program: &str,
    (query, extra): (&Path, &[&str]),
    db: &[&str],
    (env, outfmt): (&[(&str, &str)], &str),
) -> (Output, Vec<u8>) {
    let name = query.file_name().unwrap().to_string_lossy();
    let out = dir.join(format!("{program}_{name}_{}.out", db.len()));
    let output = losat()
        .envs(env.iter().copied())
        .arg(program)
        .arg("-query")
        .arg(query)
        .args(["-db", &db_list(db), "-num_threads", "1"])
        .args(extra)
        .args(["-outfmt", outfmt, "-out"])
        .arg(&out)
        .output()
        .unwrap();
    let written = std::fs::read(&out).unwrap_or_default();
    (output, written)
}

/// Checks the output of the cell `cell`: its stderr `stderr`, `-out` bytes `written` and exit
/// status `status`.
fn check_cell(
    cell: &str,
    (output, got): (Output, Vec<u8>),
    stderr: &[u8],
    written: &[u8],
    status: i32,
) {
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(stderr),
        "{cell}"
    );
    assert_eq!(output.stderr, stderr, "{cell}");
    assert_eq!(got, written, "{cell}");
    assert!(output.stdout.is_empty(), "{cell}");
    assert_eq!(output.status.code(), Some(status), "{cell}");
}

/// Review RV-L2RF1 F1 (line RG-XT unit U10): `tblastn -db "tc_fam5_n tc_v5_n"` with `tc_qv5aba`
/// (V5's w1, then FAM's A, B, A; a batch each with `BATCH_SIZE=50`). NCBI BLAST+ 2.17.0 posts w1's
/// title as the first batch makes its Seq-aligns and stops at w1's lookup in `tc_fam5`, a version 5
/// database without an accession table (exit status 2, nothing written; ws probe
/// `rgxt76dev_u10/p4`, cell `a_b50_6t`); it never searches A, B, A. LOSAT refused the run at the
/// fourth batch's title read, whose prefetch it does not model (NCBI's data source may still hold
/// a sequence of A after B's release). (A batch before w1's that reports FAM's titles is refused
/// in this list by design: LOSAT does not model the prefetch's posts in a list with parsed
/// Seq-ids, `common::database::check_reported_title`.)
#[test]
fn tblastn_drops_the_refusals_of_the_batches_after_a_stopping_prefetch() {
    let dir = temp_dir("tblastn-after-stop");
    let query = tchar("tc_qv5aba.faa");
    let db = ["tchar/tc_fam5_n", "tchar/tc_v5_n"];
    let output = tchar_run(&dir, "tblastn", (&query, &[]), &db, (BATCH_50, ROWS));
    let mut stderr = post("tblastn");
    stderr.extend_from_slice(STOP);
    check_cell("tblastn tc_qv5aba", output, &stderr, b"", 2);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The refusals of a batch after a stopping prefetch that TBLASTN made as it read the batch's
/// titles (line RG-XT unit U10): the queries are w1 (its batch stops, as above), then a batch that
/// LOSAT refuses: U8's OID 1 query, whose reads post NCBI's warning of a UTF8String header among
/// the titles' posts, an order LOSAT does not model (review RV-L2RF1 F1; ws probe
/// `rgxt76dev_u10/p3`, cell `tn_u_b50_6t`); DU's `qdu`, whose read of `v2` fails after the posts
/// of `v0`'s warning and `v1`'s title (NCBI's reader error, LOSAT's refusal of the posts before
/// it); V5Z's z1, whose `lcl|` id holds the byte 0xE9 (LOSAT's refusal of the read). NCBI posts
/// w1's title and stops, exit status 2, writing nothing: the same bytes in the three.
#[test]
fn tblastn_drops_the_title_refusals_of_a_batch_after_a_stopping_prefetch() {
    let dir = temp_dir("tblastn-title-refusals");
    let mut stderr = post("tblastn");
    stderr.extend_from_slice(STOP);
    for (query, db) in [
        ("tc_qv5u2.faa", &["tchar/tc_u85_n", "tchar/tc_v5_n"][..]),
        ("tc_qv5du.faa", &["tchar/tc_du5_n", "tchar/tc_v5_n"][..]),
        (
            "tc_qv5z.faa",
            &["tchar/tc_fam5_n", "tchar/tc_v5_n", "tchar/tc_v5z_n"][..],
        ),
    ] {
        let path = tchar(query);
        let output = tchar_run(&dir, "tblastn", (&path, &[]), db, (BATCH_50, ROWS));
        check_cell(&format!("tblastn {query}"), output, &stderr, b"", 2);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The run's end at a report's load before a batch whose title reads LOSAT refuses (line RG-XT
/// unit U10): `multidb/mix2_qt` (a query of `nnp`'s glob1 ORF, then P69905) on `multidb/na
/// multidb/nnp` with `PRE_FETCH_SEQS_LIMIT=0` (no batch prefetches) and a batch per query, in
/// `-outfmt "6 qseqid slen"`: the second query's report reaches a subject of `na`, whose lookup by
/// its parsed Seq-id walks `nnp`, which has no accession table, and throws where its row reads the
/// length, and NCBI BLAST+ 2.17.0 ends the run there (exit status 2, as in the row
/// `db.pfo.tn.tab.slen.6`; the local NCBI BLAST+ 2.17.0 and ws run `rgxt76dev_u10/run3`, cells
/// `k2_off_slen` and `k1_off_slen`). It never searches the third batch: `tc_qdu`'s in a list with
/// `tc_du5_n` (NCBI's reader error at `v2`, LOSAT's refusal of the posts before it) or
/// `tc_qv5z`'s z1 in a list with `tc_v5z_n` (LOSAT's refusal of the read of its `lcl|` id). LOSAT
/// raised that refusal though the second batch's report ended the run.
#[test]
fn tblastn_drops_the_title_refusals_of_a_batch_after_a_load_that_ends_the_run() {
    let dir = temp_dir("tblastn-after-load-end");
    let text = |path: PathBuf| std::fs::read_to_string(path).unwrap();
    let mix = text(fixtures().join("multidb/mix2_qt.faa"));
    let z1: String = text(tchar("tc_qv5z.faa"))
        .split_inclusive('\n')
        .skip(2)
        .collect();
    let env = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    for (name, third, db) in [
        ("mdu.faa", text(tchar("tc_qdu.faa")), "tchar/tc_du5_n"),
        ("mz.faa", z1, "tchar/tc_v5z_n"),
    ] {
        let query = dir.join(name);
        std::fs::write(&query, format!("{mix}{third}")).unwrap();
        let output = tchar_run(
            &dir,
            "tblastn",
            (&query, &["-evalue", "1e-10"]),
            &["multidb/na", "multidb/nnp", db],
            (&env, "6 qseqid slen"),
        );
        let written = b"mix2_u\t1043\nP69905.2\t577\n";
        check_cell(&format!("tblastn {name}"), output, STOP, written, 2);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The run's end at a report's load before a batch that reports a stored title with a byte outside
/// ' ' to '~' (line RG-XT unit U10, item K-N): `multidb/mix2_qt` then `tc_qaba`'s first query
/// (FAM's A) on `multidb/na multidb/nnp tchar/tc_fam5_n`, as above. With the prefetch off LOSAT
/// refuses a reported subject's such title, whose posts at the reports' reads it does not model
/// (`common::database::check_reported_title`, `TitleReads::Reports`), and it refused A's subjects
/// though the second batch's report ended the run: NCBI BLAST+ 2.17.0 writes the two rows and
/// the stop error alone, exit status 2 (ws probe `rgxt76dev_u10/p4`, cell `kn_off_slen`). Where
/// the run reaches A's report (A first), `slen` loads no subject, so LOSAT writes A's rows and the
/// posts of its Seq-aligns' titles as NCBI does (NCBI run of 2026-12-27).
#[test]
fn tblastn_drops_the_reported_title_refusals_of_a_batch_after_a_load_that_ends_the_run() {
    let dir = temp_dir("tblastn-reported-after-load-end");
    let mix = std::fs::read_to_string(fixtures().join("multidb/mix2_qt.faa")).unwrap();
    let a: String = std::fs::read_to_string(tchar("tc_qaba.faa"))
        .unwrap()
        .split_inclusive('\n')
        .take(2)
        .collect();
    let env = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    let db = ["multidb/na", "multidb/nnp", "tchar/tc_fam5_n"];
    let posts_then_stop = [family_a_posts(), STOP.to_vec()].concat();
    let rows = [
        b"qa\t180\n".repeat(6),
        b"mix2_u\t1043\nP69905.2\t577\n".to_vec(),
    ]
    .concat();
    for (name, text, stderr, written) in [
        (
            "ma.faa",
            format!("{mix}{a}"),
            STOP,
            &b"mix2_u\t1043\nP69905.2\t577\n"[..],
        ),
        (
            "am.faa",
            format!("{a}{mix}"),
            &posts_then_stop[..],
            &rows[..],
        ),
    ] {
        let query = dir.join(name);
        std::fs::write(&query, text).unwrap();
        let extra = ["-evalue", "1e-10"];
        let output = tchar_run(
            &dir,
            "tblastn",
            (&query, &extra),
            &db,
            (&env, "6 qseqid slen"),
        );
        check_cell(&format!("tblastn {name}"), output, stderr, written, 2);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// NCBI BLAST+ 2.17.0's posts of the titles `f00 fam\xE9` to `f05 fam\xE9` of `tc_fam5`'s family
/// A, as a batch's Seq-aligns read them in TBLASTN.
fn family_a_posts() -> Vec<u8> {
    let mut posts = Vec::new();
    for oid in 0..6 {
        posts.extend_from_slice(b"Error: (803.7) [tblastn] Blast-def-line-set.E.title\n");
        posts.extend_from_slice(b"Bad char [0xE9] in string at byte 16\n");
        posts.extend_from_slice(format!("f{oid:02} fam").as_bytes());
        posts.extend_from_slice(b"\xe9\n");
    }
    posts
}

/// Review RV_U10 F1 (line RG-XT unit U10, the twin of K-N for a subject with parsed Seq-ids):
/// `multidb/mix2_qt` then V5's w1 (`tc_qv5`) on `multidb/na multidb/nnp tchar/tc_v5_n` with
/// `PRE_FETCH_SEQS_LIMIT=0`, in `-outfmt "6 qseqid slen"`: the second query's report ends the run
/// (as above). With a batch per query NCBI BLAST+ 2.17.0 never searches w1's batch, and writes the
/// two rows and the stop error (exit status 2); in one batch its Seq-aligns post w1's title
/// (`tc_v5`'s parsed `lcl|v5w1`) before the reports, which never read it (the local NCBI BLAST+
/// 2.17.0, cells `f1_mw_b1_slen` and `f1_mw_one_slen` of U10F). LOSAT refused w1's title in both
/// (its check of a reported subject with parsed Seq-ids did not ask what the run reads).
#[test]
fn tblastn_drops_the_parsed_title_refusals_of_the_queries_after_a_load_that_ends_the_run() {
    let dir = temp_dir("tblastn-parsed-after-load-end");
    let query = query(&dir, "mw.faa", &["multidb/mix2_qt.faa", "tchar/tc_qv5.faa"]);
    let db = ["multidb/na", "multidb/nnp", "tchar/tc_v5_n"];
    let rows = b"mix2_u\t1043\nP69905.2\t577\n";
    let mut one_batch = post("tblastn");
    one_batch.extend_from_slice(STOP);
    for (cell, env, stderr) in [
        (
            "a batch per query",
            &[("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")][..],
            STOP,
        ),
        (
            "one batch",
            &[("PRE_FETCH_SEQS_LIMIT", "0")][..],
            &one_batch[..],
        ),
    ] {
        let extra = ["-evalue", "1e-10"];
        let output = tchar_run(
            &dir,
            "tblastn",
            (&query, &extra),
            &db,
            (env, "6 qseqid slen"),
        );
        check_cell(&format!("tblastn mw {cell}"), output, stderr, rows, 2);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The batches after the report whose load ends the run in a search restricted by a taxid list
/// (`-negative_taxids 999999`, which no subject has, with `-no_taxid_expansion`: without it and
/// without `taxonomy4blast.sqlite3` NCBI BLAST+ 2.17.0 and LOSAT drop the list after the message of
/// its missing data files, and the search is not restricted; `blastinput::db_filter`, U10I's cells
/// `k2_ma_one` and `k2n_ma_one`), a batch per query: NCBI never searches them, so neither the title
/// of w1 (`tc_v5`, parsed Seq-ids) nor those of FAM's A (`tc_fam5`) is read. NCBI writes the
/// list's warning, the two rows and the stop error, exit status 2 (the local NCBI BLAST+ 2.17.0,
/// cells `nv_mw_b1` and `nv_negativetaxi_b1` of U10F without the flag, `t3x_mw` and `t3x_ma` of
/// U10I with it); LOSAT refused w1's title as a load would read it. The list makes
/// `SeqDb::filters_header_sets` hold, under which LOSAT refuses a title that a batch's Seq-aligns
/// read (`common::database::check_reported_title`): so the cell tells a subject that the run never
/// reads (`common::database::RankReads::Never`) from one that its batch's Seq-aligns alone read
/// (line RG-XT unit U10G, run 4 mutation never_off, which survived the cell without the flag).
#[test]
fn tblastn_refuses_no_title_of_the_batches_after_a_load_that_ends_a_restricted_run() {
    let dir = temp_dir("tblastn-restricted-after-load-end");
    let env = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    let extra = [
        "-evalue",
        "1e-10",
        "-negative_taxids",
        "999999",
        "-no_taxid_expansion",
    ];
    for (name, third, db) in [
        ("mw.faa", "tchar/tc_qv5.faa", "tc_v5_n"),
        ("ma.faa", "tchar/tc_qaba.faa", "tc_fam5_n"),
    ] {
        let text = std::fs::read_to_string(fixtures().join(third)).unwrap();
        let first: String = text.split_inclusive('\n').take(2).collect();
        let mix = std::fs::read_to_string(fixtures().join("multidb/mix2_qt.faa")).unwrap();
        let query = dir.join(name);
        std::fs::write(&query, format!("{mix}{first}")).unwrap();
        let output = tchar_run(
            &dir,
            "tblastn",
            (&query, &extra),
            &["multidb/na", "multidb/nnp", &format!("tchar/{db}")],
            (&env, "6 qseqid slen"),
        );
        let mut stderr =
            format!("Taxonomy ID(s) not found in the na nnp {db} databases.\n").into_bytes();
        stderr.extend_from_slice(STOP);
        let rows = b"mix2_u\t1043\nP69905.2\t577\n";
        check_cell(&format!("tblastn {name}"), output, &stderr, rows, 2);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Review RV_U10 F2 (line RG-XT unit U10): in the batch whose report ends the run, the subjects
/// that only the reports after it, or the `Hit`s after the one that threw, show are read by NCBI's
/// Seq-aligns alone, whose posts LOSAT writes: `tc_fam5`'s family A (titles with 0xE9, no parsed
/// Seq-ids) on `multidb/na multidb/nnp tchar/tc_fam5_n` with `PRE_FETCH_SEQS_LIMIT=0`, in
/// `-outfmt "6 qseqid slen"`, after `multidb/mix2_qt` in one batch (A's query third), and as the
/// last hits of P69905's report (one query of P69905's letters then A's, after `mix2_u`, a batch
/// each). NCBI BLAST+ 2.17.0 posts the six titles as the batch makes its Seq-aligns, writes the
/// rows before the throw and stops (exit status 2; the local NCBI BLAST+ 2.17.0, cells
/// `f2_one_slen` and `wr_b1_slen` of U10F). LOSAT refused the first title (database sequence 17):
/// it took every subject of a batch that the run reaches as read by a report.
#[test]
fn tblastn_posts_the_seq_aligns_titles_alone_of_the_hits_after_a_load_that_ends_the_run() {
    let dir = temp_dir("tblastn-seq-aligns-after-load-end");
    let mix = std::fs::read_to_string(fixtures().join("multidb/mix2_qt.faa")).unwrap();
    let mix: Vec<&str> = mix.split_inclusive('\n').collect();
    let a = letters("tchar/tc_qaba.faa");
    let p69905: String = mix[5..].iter().map(|line| line.trim_end()).collect();
    let db = ["multidb/na", "multidb/nnp", "tchar/tc_fam5_n"];
    let mut stderr = family_a_posts();
    stderr.extend_from_slice(STOP);
    let one_batch = [("PRE_FETCH_SEQS_LIMIT", "0")];
    let each = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    for (name, text, env, written) in [
        (
            "ma.faa",
            format!("{}>qa famA\n{a}\n", mix.concat()),
            &one_batch[..],
            &b"mix2_u\t1043\nP69905.2\t577\n"[..],
        ),
        (
            "mpa.faa",
            format!("{}>pa P69905 then famA\n{p69905}{a}\n", mix[..4].concat()),
            &each[..],
            &b"mix2_u\t1043\npa\t577\n"[..],
        ),
    ] {
        let query = dir.join(name);
        std::fs::write(&query, text).unwrap();
        let extra = ["-evalue", "1e-10"];
        let output = tchar_run(
            &dir,
            "tblastn",
            (&query, &extra),
            &db,
            (env, "6 qseqid slen"),
        );
        check_cell(&format!("tblastn {name}"), output, &stderr, written, 2);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Where no batch before stops, the run reaches the batch whose title reads, or whose posts before
/// NCBI's reader error, LOSAT refuses: the refusal is the run's, before any byte (`tc_qv5z` in
/// `tc_v5z_n`, where w1 hits nothing, and `tc_qv5du` in `tc_du5_n`; NCBI writes V5Z's row with
/// the posts of its id, exit status 0, and fails at `v2`, exit status 255), also where a batch
/// before writes rows (`multidb/mix2_qt`'s P69905 in `multidb/na`, then V5Z's z1; `tc_qh2`'s qc,
/// which hits `tc_h2`'s clean k2, then `tc_qdu` in the version 4 list `tc_h2_n tc_du_n`; ws probes
/// `rgxt76dev_u10/p7` and `p8`, cells `pin_pz_6t` and `pin_hdu4_6t`: NCBI writes that batch's rows
/// first): LOSAT's refusal is held with the batch (`CallReads::failed_titled`), not the batch's
/// error after the reports of the batches before.
#[test]
fn tblastn_refuses_the_title_reads_of_a_batch_that_the_run_reaches() {
    let dir = temp_dir("tblastn-title-refusal-reached");
    // The lines of `file` (a path under `tests/db_search/`) after its first `skip`, `take` of them.
    let lines = |file: &str, skip: usize, take: usize| -> String {
        std::fs::read_to_string(fixtures().join(file))
            .unwrap()
            .split_inclusive('\n')
            .skip(skip)
            .take(take)
            .collect()
    };
    let z1 = lines("tchar/tc_qv5z.faa", 2, 2);
    const SEQ_ID: &str =
        "has a stored Seq-id with a byte outside ' ' to '~' (NCBI BLAST+ shows it as '#' and \
         writes an error message each time it reads the definition line)";
    const ORDER: &str =
        "has a stored title with a byte outside ' ' to '~', in a query batch whose reads also \
         post NCBI BLAST+'s warning of a UTF8String header (803.10), whose order among their \
         error messages LOSAT does not reproduce";
    for (name, text, db, refusal) in [
        (
            "tc_qv5z.faa",
            lines("tchar/tc_qv5z.faa", 0, 4),
            &["tchar/tc_v5z_n"][..],
            format!("database sequence 0 {SEQ_ID}"),
        ),
        (
            "tc_qv5du.faa",
            lines("tchar/tc_qv5du.faa", 0, 4),
            &["tchar/tc_du5_n"][..],
            format!("database sequence 1 {ORDER}"),
        ),
        (
            "pz.faa",
            lines("multidb/mix2_qt.faa", 4, 4) + &z1,
            &["multidb/na", "tchar/tc_v5z_n"][..],
            format!("database sequence 8 {SEQ_ID}"),
        ),
        (
            "hdu.faa",
            lines("tchar/tc_qh2.faa", 0, 2) + &lines("tchar/tc_qdu.faa", 0, 2),
            &["tchar/tc_h2_n", "tchar/tc_du_n"][..],
            format!("database sequence 1 {ORDER}"),
        ),
    ] {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        let output = tchar_run(&dir, "tblastn", (&path, &[]), db, (BATCH_50, ROWS));
        let stderr = format!("Error: {refusal}; this is not supported by LOSAT's TBLASTN\n");
        check_cell(
            &format!("tblastn {name}"),
            output,
            stderr.as_bytes(),
            b"",
            1,
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// LOSAT's refusal of a prefetch stop after a load whose title posts (review RV-L2RF1 F3, F4;
/// `common::database::stop_load_title_refusal`): one batch of FAM's A, B, then A with w1's letters,
/// in `tc_fam5_n tc_v5_n`; the prefetch loads the subjects of A before the stop at w1's lookup,
/// and LOSAT does not model what such a load posts in a database with parsed Seq-ids (NCBI posts
/// them and stops, exit status 2; ws probe `rgxt76dev_u10/p3`, cell `tn_s1_6t`, and the
/// local NCBI BLAST+ 2.17.0 for TBLASTX's). TBLASTX reads each hit's own record and has no such
/// stop: it refuses the title of A alone.
#[test]
fn a_prefetch_stop_after_a_posting_load_is_refused() {
    let dir = temp_dir("stop-after-posting-load");
    for (program, suffix, extra) in [
        ("tblastn", "faa", &[][..]),
        ("tblastx", "fna", &["-max_hsps", "1"][..]),
    ] {
        let aba = std::fs::read_to_string(tchar(&format!("tc_qaba.{suffix}"))).unwrap();
        let two: String = aba.split_inclusive('\n').take(4).collect();
        let a = letters(&format!("tchar/tc_qaba.{suffix}"));
        let w1 = letters(&format!("tchar/tc_qv5.{suffix}"));
        let query = dir.join(format!("abs.{suffix}"));
        std::fs::write(&query, format!("{two}>qas famA then w1\n{a}{w1}\n")).unwrap();
        let db = ["tchar/tc_fam5_n", "tchar/tc_v5_n"];
        let output = tchar_run(&dir, program, (&query, extra), &db, (&[], ROWS));
        let prefetch = match program {
            "tblastx" => "",
            _ => {
                ", in a query batch whose prefetch LOSAT does not model: the prefetch loads it \
                 before its stop, and LOSAT does not model what such a load posts in a database \
                 with parsed Seq-ids"
            }
        };
        let stderr = format!(
            "Error: database sequence 0 has a stored title with a byte outside ' ' to '~' (NCBI \
             BLAST+ shows it as '#' and writes an error message each time it reads the definition \
             line){prefetch}; this is not supported by LOSAT's {}\n",
            program.to_ascii_uppercase()
        );
        check_cell(program, output, stderr.as_bytes(), b"", 1);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
