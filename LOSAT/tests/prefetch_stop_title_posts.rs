//! The title posts of the batch whose prefetch stops (line RG-XT item L2R-F1, X7-2h PR 2): the
//! list `multidb/lda multidb/ldp tchar/tc_v5_p` (and its nucleotide twin) reports the title
//! `w1 fam\xE9one` of `tc_v5`, whose byte 0xE9 NCBI BLAST+ 2.17.0 reads as a bad character and
//! posts (`803.7`) as it makes the batch's Seq-aligns, and its prefetch stops at `multidb/ldp`'s
//! accession, which it looks up in a list with a database that has no accession table
//! (`multidb/lda`). NCBI posts the batch's Seq-align title first, then stops with "DB contains no
//! accession info." (exit status 2), in every format that prefetches (0, 3, 5, 6, 7, 10, 15, 18;
//! frozen on ws in `rgxt76dev_lr/s1/*.nerr`); outfmt 8 does not prefetch and posts the title
//! alone (exit status 0). Every LOSAT program shows each hit as the record that it is aligned to,
//! looks no id up and has no such stop: it refuses the title where its reports read it. A title
//! that no report reads (a subject with score 0 alone) is posted, and the run goes on. With a taxonomy database that
//! writes a text at a load that looks a taxid up (`tests/seqdb/taxdb/bad_magic`, `-outfmt` 0 and 6;
//! NCBI 2.17.0 on ws, `rgxt76dev_lr/p4`), NCBI writes the same: the stop comes before the batch's
//! loads (BLASTN and TBLASTX, without a stop, refuse at their check of the loads' title posts, BLASTN
//! after the post of the title, as NCBI posts it before a taxonomy text where no prefetch stops: ws
//! 2027-01-01; TBLASTN refuses the title before it asks the loads).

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

/// BLASTN, TBLASTN and TBLASTX go on where NCBI's lookup of an id ends its run, and refuse the title in
/// the formats that read it (0, 5, 6 and 18), as in a list without such a lookup; outfmt 8 posts it
/// alone, as NCBI does. Where a load writes a taxonomy text, BLASTN's refusal comes after the post of
/// the batch's Seq-aligns, the first message of NCBI's run without a stop.
#[test]
fn blastn_tblastn_and_tblastx_have_no_stop_and_refuse_the_title_that_posts() {
    let nucleotide = ["multidb/mix2_q.fna", "tchar/tc_qv5.fna"];
    let protein = ["multidb/mix2_qt.faa", "tchar/tc_qv5.faa"];
    for (name, records, extra) in [
        ("blastn", nucleotide, &[][..]),
        ("tblastn", protein, &[]),
        ("tblastx", nucleotide, &["-max_hsps", "1"]),
    ] {
        let dir = temp_dir(name);
        let query = query(&dir, "q.fa", &records);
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
        let load: &str =
            ", in a query batch whose prefetch LOSAT does not model: a load of the batch's \
                prefetch writes a text of the run's taxonomy database";
        // TBLASTN refuses the title before it asks the batch's loads.
        let with_text = if name == "tblastn" { &program } else { load };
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
            ("0", bad_magic, format!("{refusal}{with_text}")),
            ("6", bad_magic, format!("{refusal}{with_text}")),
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
/// A query of `head`, then of `ldp`'s letters, on `multidb/lda multidb/ldp` and a database whose x1 has the title and the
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

/// A list whose first databases NCBI's lookup of `lcl|v5w1` stops at: the queries are w1, then
/// batches whose titles post too (FAM's A, B, A; U8's OID 1 query; DU's `qdu`; V5Z's z1). TBLASTN looks
/// no id up, so the run has no stop, and it refuses a title of the reported sequences.
#[test]
fn tblastn_refuses_a_run_whose_batches_have_titles_that_post_after_a_lookup_that_stops_ncbi() {
    let dir = temp_dir("tblastn-titles");
    for (query, db) in [
        ("tc_qv5aba.faa", &["tchar/tc_fam5_n", "tchar/tc_v5_n"][..]),
        ("tc_qv5u2.faa", &["tchar/tc_u85_n", "tchar/tc_v5_n"]),
        ("tc_qv5du.faa", &["tchar/tc_du5_n", "tchar/tc_v5_n"]),
        (
            "tc_qv5z.faa",
            &["tchar/tc_fam5_n", "tchar/tc_v5_n", "tchar/tc_v5z_n"],
        ),
    ] {
        let (output, written) =
            tchar_run(&dir, "tblastn", (&tchar(query), &[]), db, (BATCH_50, ROWS));
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.starts_with("Error: database sequence ")
                && stderr.contains(" has a stored title with a byte outside ' ' to '~'")
                && stderr.ends_with("; this is not supported by LOSAT's TBLASTN\n"),
            "{query}: {stderr}"
        );
        assert_eq!(stderr.lines().count(), 1, "{query}: {stderr}");
        assert!(written.is_empty() && output.stdout.is_empty(), "{query}");
        assert_eq!(output.status.code(), Some(1), "{query}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The rows (`-outfmt "6 qseqid slen"`) of `multidb/mix2_qt` on `multidb/na multidb/nnp`.
const MIX: &str = "mix2_u\t1043\nP69905.2\t577\nP69905.2\t576\nP69905.2\t577\nP69905.2\t651\n\
                   P69905.2\t564\nP69905.2\t633\nP69905.2\t628\nP69905.2\t586\nP69905.2\t650\n\
                   P69905.2\t623\nP69905.2\t667\nP69905.2\t661\nP69905.2\t590\nP69905.2\t547\n";

/// `multidb/na multidb/nnp` and a database whose titles hold 0xE9, with `PRE_FETCH_SEQS_LIMIT=0`,
/// in `-outfmt "6 qseqid slen"`: NCBI BLAST+ 2.17.0 ends at the lookup of a subject of `na`, which
/// `nnp` has no accession table for, in the report of `mix2_qt`'s second query. TBLASTN looks no id
/// up and writes every report: the rows are those of NCBI's run on the same databases made as
/// version 4, where no lookup ends it, and the posts, of the titles that the batches' Seq-aligns
/// read, those that NCBI writes for the databases as they are where it reaches the batch (`am`, and
/// one batch). `ma`, `am`: FAM's A (`tc_fam5`, no parsed Seq-ids) after or before the two queries,
/// `mw`: V5's w1 (`tc_v5`, parsed Seq-ids); a batch per query, or one.
#[test]
fn tblastn_writes_the_reports_and_the_title_posts_after_a_lookup_that_stops_ncbi() {
    let dir = temp_dir("tblastn-no-end");
    let mix = std::fs::read_to_string(fixtures().join("multidb/mix2_qt.faa")).unwrap();
    let text = std::fs::read_to_string(tchar("tc_qaba.faa")).unwrap();
    let a: String = text.split_inclusive('\n').take(2).collect();
    let w1 = std::fs::read_to_string(tchar("tc_qv5.faa")).unwrap();
    let (a_rows, w1_row) = ("qa\t180\n".repeat(6), "qv5\t210\n");
    let each = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    let one_batch = &each[1..];
    let (fam, v5) = ("tchar/tc_fam5_n", "tchar/tc_v5_n");
    let (after, before) = (format!("{MIX}{a_rows}"), format!("{a_rows}{MIX}"));
    let with_w1 = format!("{MIX}{w1_row}");
    for (name, query, env, db, posts, rows) in [
        (
            "ma",
            format!("{mix}{a}"),
            &each[..],
            fam,
            family_a_posts(),
            &after,
        ),
        (
            "ma",
            format!("{mix}{a}"),
            one_batch,
            fam,
            family_a_posts(),
            &after,
        ),
        (
            "am",
            format!("{a}{mix}"),
            &each,
            fam,
            family_a_posts(),
            &before,
        ),
        (
            "mw",
            format!("{mix}{w1}"),
            &each,
            v5,
            post("tblastn"),
            &with_w1,
        ),
        (
            "mw",
            format!("{mix}{w1}"),
            one_batch,
            v5,
            post("tblastn"),
            &with_w1,
        ),
    ] {
        let path = dir.join(format!("{name}.faa"));
        std::fs::write(&path, query).unwrap();
        let output = tchar_run(
            &dir,
            "tblastn",
            (&path, &["-evalue", "1e-10"]),
            &["multidb/na", "multidb/nnp", db],
            (env, "6 qseqid slen"),
        );
        let cell = format!("tblastn {name} {env:?}");
        check_cell(&cell, output, &posts, rows.as_bytes(), 0);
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

/// The run reaches the batch whose title reads, or whose posts before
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

/// LOSAT's refusal of a load whose title posts, where NCBI's prefetch stops after it (review
/// RV-L2RF1 F3, F4): one batch of FAM's A, B, then A with w1's letters,
/// in `tc_fam5_n tc_v5_n`; the prefetch loads the subjects of A before the stop at w1's lookup,
/// and LOSAT does not model what such a load posts in a database with parsed Seq-ids (NCBI posts
/// them and stops, exit status 2; ws probe `rgxt76dev_u10/p3`, cell `tn_s1_6t`, and the
/// local NCBI BLAST+ 2.17.0 for TBLASTX's). Both read each hit's own record and have no such stop:
/// they refuse the title of A alone.
#[test]
fn a_posting_load_before_ncbis_prefetch_stop_is_refused() {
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
        let stderr = format!(
            "Error: database sequence 0 has a stored title with a byte outside ' ' to '~' (NCBI \
             BLAST+ shows it as '#' and writes an error message each time it reads the definition \
             line); this is not supported by LOSAT's {}\n",
            program.to_ascii_uppercase()
        );
        check_cell(program, output, stderr.as_bytes(), b"", 1);
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
