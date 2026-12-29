//! psiblast's search in blocks of query batches (`LOSAT_X_BPQBLOCK`, on by default) of a database
//! with a taxonomy database on `BLASTDB` (line DBID P1). psiblast's batches of one query each
//! prefetch their subjects, which looks their taxids up there (`ListedTitles::prefetch_messages`):
//! each block's call looks up the taxids of the subjects it reports before its own first byte, so
//! that a refusal in a later block comes after the reports of the blocks before (decision X-98-1;
//! where NCBI fails a batch, after the reports of the batches before, line DBID item rf-1), and the
//! blocks write the messages of the search of all queries. `tests/db_search/tm_psi_u`
//! is a database without parsed Seq-ids (the block search's) of the 8 subjects of `tm_psi`, all
//! with taxid 9606 (`tests/db_search/README.md`).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-264

use std::process::{Command, Output};

mod temp_support;
use temp_support::empty_home;

const BIN: &str = env!("CARGO_BIN_EXE_losat");

/// One `losat psiblast -db tests/db_search/tm_psi_u` from `LOSAT/` with
/// `BLASTDB=tests/seqdb/taxdb/<taxdb>`, `LOSAT_X_BPQBLOCK=<block>` (`1`: a block per query batch,
/// `0`: the search of all queries) and `LOSAT_TIMING` (a `[TIMING] blastp_total` line per search
/// of a query set), without the other variables that change a search; `home` is an empty
/// directory for HOME (no `~/.ncbirc`).
fn psiblast(query: &str, taxdb: &str, block: &str, args: &[&str], home: &str) -> Output {
    let mut command = Command::new(BIN);
    command
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("psiblast")
        .args(["-db", "tests/db_search/tm_psi_u"])
        .args(["-query", &format!("tests/db_search/{query}")])
        .args(["-num_threads", "1"])
        .args(args);
    for (name, _) in std::env::vars() {
        // `LOSAT_BLASTX_WORKER_LOG` stays: an `--all-features` binary writes its probe there.
        if name.starts_with("LOSAT_X_")
            || name.starts_with("NCBI")
            || matches!(
                name.as_str(),
                "BATCH_SIZE" | "BL2SEQ_LEGACY" | "CHUNK_SIZE" | "PRE_FETCH_SEQS_LIMIT"
            )
        {
            command.env_remove(name);
        }
    }
    command
        .env("BLASTDB", format!("tests/seqdb/taxdb/{taxdb}"))
        .env("LOSAT_X_BPQBLOCK", block)
        .env("LOSAT_TIMING", "1");
    empty_home(&mut command, home);
    command.output().expect("run LOSAT CLI")
}

/// The searches of query sets that `output` timed.
fn searches(output: &Output) -> usize {
    String::from_utf8_lossy(&output.stderr)
        .lines()
        .filter(|line| line.starts_with("[TIMING] blastp_total"))
        .count()
}

/// `output`'s standard error without the `[TIMING]` lines.
fn messages(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr)
        .lines()
        .filter(|line| !line.starts_with("[TIMING]"))
        .map(|line| format!("{line}\n"))
        .collect()
}

fn home(tag: &str) -> String {
    let home = std::env::temp_dir().join(format!(
        "losat_psiblast_taxdb_blocks_{tag}_{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&home).unwrap();
    home.to_str().unwrap().to_owned()
}

// `tm_psi_qb.faa` holds q3, without hits at `-evalue 1e-10`, then q1, with hits: with an empty
// `taxdb.btd` the lookup of taxid 9606 in the batch of q1 is refused (NCBI reads unmapped memory
// there). Outfmt 7 writes the lines of q3 without hits, then the refusal comes at q1's batch, whose
// loads make the lookup (line DBID item rf-1), in blocks as in the search of all queries: the
// lines of q3 of the run with a good taxonomy database, up to q1's. NCBI BLAST+ 2.17.0 on these
// arguments writes the same lines (its version's words aside), then dies there (SIGSEGV).
#[test]
fn a_lookup_refused_in_a_later_block_comes_after_the_reports_before() {
    let home = home("refused");
    let args = ["-evalue", "1e-10", "-outfmt", "7"];
    for block in ["1", "0"] {
        let run = psiblast("tm_psi_qb.faa", "btd_empty", block, &args, &home);
        let good = psiblast("tm_psi_qb.faa", "good", block, &args, &home);
        let stderr = messages(&run);
        assert!(!run.status.success(), "LOSAT_X_BPQBLOCK={block}: {stderr}");
        assert!(good.status.success(), "LOSAT_X_BPQBLOCK={block}");
        let good = String::from_utf8_lossy(&good.stdout);
        let q1 = good.find("# Query: q1").expect("q1's lines");
        let before = &good[..good[..q1].rfind("# PSIBLAST").expect("q1's first line")];
        assert!(
            before.contains("# Query: q3") && run.stdout == before.as_bytes(),
            "LOSAT_X_BPQBLOCK={block}: {}",
            String::from_utf8_lossy(&run.stdout)
        );
        assert!(
            stderr.contains("reaches past the mapped end of the file (0 bytes)")
                && stderr.contains("LOSAT's PSIBLAST"),
            "LOSAT_X_BPQBLOCK={block}: {stderr}"
        );
    }
    std::fs::remove_dir_all(&home).unwrap();
}

// A taxonomy database whose lookups write messages and cannot be refused: its open text (a wrong
// magic number) and the offset error of taxid 99990, which no sequence here has (a lookup of 9606
// writes nothing more). The three queries of `tm_psi_q.faa` make three blocks, which write the
// bytes of the search of all queries.
#[test]
fn blocks_write_the_prefetch_messages_of_the_search_of_all_queries() {
    let home = home("same");
    for taxdb in ["bad_magic", "offset_last_past_end", "good"] {
        for outfmt in ["6", "7", "0"] {
            let args = ["-outfmt", outfmt];
            let reference = psiblast("tm_psi_q.faa", taxdb, "0", &args, &home);
            let blocks = psiblast("tm_psi_q.faa", taxdb, "1", &args, &home);
            let label = format!("{taxdb} outfmt {outfmt}");
            assert!(
                reference.status.success(),
                "{label}: {}",
                messages(&reference)
            );
            assert!(blocks.status.success(), "{label}: {}", messages(&blocks));
            assert_eq!(searches(&reference), 1, "{label}");
            assert_eq!(searches(&blocks), 3, "{label}: the block search ran");
            assert_eq!(blocks.stdout, reference.stdout, "{label}");
            assert_eq!(messages(&blocks), messages(&reference), "{label}");
            if taxdb == "bad_magic" {
                assert_eq!(
                    messages(&blocks)
                        .matches(
                            "Error: [psiblast] Error: Tax database file has wrong magic number."
                        )
                        .count(),
                    1,
                    "{label}"
                );
            }
        }
    }
    std::fs::remove_dir_all(&home).unwrap();
}

/// The files of the folder `dir`, by name, which are removed.
fn take_files(dir: &std::path::Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            let bytes = std::fs::read(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            let name = path.file_name().unwrap().to_str().unwrap().to_owned();
            (name, bytes)
        })
        .collect();
    files.sort();
    files
}

/// The searches, exit status, messages and `-out` files (outfmt 13 and 14 with their side files) of
/// `run`, which wrote into `dir`.
fn answer(
    run: Output,
    dir: &std::path::Path,
) -> (usize, (Option<i32>, String, Vec<(String, Vec<u8>)>)) {
    (
        searches(&run),
        (run.status.code(), messages(&run), take_files(dir)),
    )
}

// psiblast's one round holds the report of a query until the next query's result, the last one
// until the epilog, in outfmt 13 to 16 (`report::blast_xml2::records::reports_held`): a block hands
// its last report on to the next block, and the last block's call makes its own at the epilog.
// Review 4 of PR #2201, H0: the last block handed it on too, and the run ended with "the held
// report keeps 1 Hits where NCBI makes 0 with 0 answers". `tm_psi_u` has no parsed Seq-ids, and no
// taxonomy database is on `BLASTDB`. The last query of `tm_psi_qb.faa` and `tm_psi_qbig.faa` has
// hits, that of `tm_psi_q.faa` weak ones; the 366 queries of the second are two blocks of the
// default size.
#[test]
fn blocks_make_the_last_held_report_of_one_round_at_the_epilog() {
    let home = home("held");
    let dir = std::path::Path::new(&home).join("out");
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("o");
    for (query, block, blocks) in [
        ("tm_psi_qb.faa", "1", 2),
        ("tm_psi_q.faa", "1", 3),
        ("tm_psi_qbig.faa", "50000", 2),
    ] {
        for outfmt in ["13", "14", "15", "16"] {
            let args = ["-outfmt", outfmt, "-out", out.to_str().unwrap()];
            let label = format!("{query} outfmt {outfmt}");
            let run = |block| answer(psiblast(query, "none", block, &args, &home), &dir);
            let (one, reference) = run("0");
            let (several, written) = run(block);
            assert_eq!(reference.0, Some(0), "{label}: {}", reference.1);
            assert_eq!((one, several), (1, blocks), "{label}: the searches");
            assert!(
                reference.2.iter().any(|(_, bytes)| !bytes.is_empty()) && written == reference,
                "{label}: rc {:?} {}",
                written.0,
                written.1
            );
        }
    }
    std::fs::remove_dir_all(&home).unwrap();
}

/// The sequences that the queries `O` and `B` of [`letter_queries`] find.
const O_LETTERS: &str = "HCDWNNHCWKDE";
const B_LETTERS: &str = "MFPYWMRFYHQW";

/// `losat makeblastdb -dbtype prot` in `dir` with the words `args`.
fn make_database(dir: &std::path::Path, args: &[&str]) {
    let made = Command::new(BIN)
        .current_dir(dir)
        .args(["makeblastdb", "-dbtype", "prot"])
        .args(args)
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(made.status.success(), "{args:?}: {}", messages(&made));
}

/// The databases of the held reports' loads in `dir`: `s`, of three sequences with parsed Seq-ids,
/// where the id `J1` is that of the second and also of the third, whose first id is `s1`; `mix`, one
/// volume of `u`, a sequence without parsed Seq-ids, and `s` after it; `m0` and `m1`, without parsed
/// Seq-ids, of the sequence of `O` without a taxid and that of `B` with taxid 9606.
fn make_databases(dir: &std::path::Path) {
    let write = |name: &str, text: String| std::fs::write(dir.join(name), text).unwrap();
    write(
        "s.fa",
        format!(">y0 f\nGG\n>J1 cleanD\n{O_LETTERS}\n>s1 cleanS\u{1}J1 cleanC\n{B_LETTERS}\n"),
    );
    write("u.fa", ">a f\nGG\n".to_owned());
    write("m0.fa", format!(">a0 t0\n{O_LETTERS}\n"));
    write("m1.fa", format!(">a1 t1\n{B_LETTERS}\n"));
    make_database(dir, &["-parse_seqids", "-in", "s.fa", "-out", "s"]);
    make_database(dir, &["-in", "u.fa", "-out", "a"]);
    let mixed = ["-input_type", "blastdb", "-in", "a s", "-parse_seqids"];
    make_database(dir, &[&mixed[..], &["-title", "t", "-out", "mix"]].concat());
    make_database(dir, &["-in", "m0.fa", "-out", "m0"]);
    make_database(dir, &["-in", "m1.fa", "-out", "m1", "-taxid", "9606"]);
}

/// The file `<order>.fa` in `dir` of one query of 12 letters for each letter of `order`: `O` and
/// `B` find their sequences, `N` none.
fn letter_queries(dir: &std::path::Path, order: &str) -> String {
    let records: String = order
        .chars()
        .enumerate()
        .map(|(at, letter)| {
            let letters = match letter {
                'O' => O_LETTERS,
                'B' => B_LETTERS,
                _ => "GGGGGGGGGGGG",
            };
            format!(">K{}\n{letters}\n", at + 1)
        })
        .collect();
    let name = format!("{order}.fa");
    std::fs::write(dir.join(&name), records).unwrap();
    name
}

// Reviews 5 and 6 of PR #2201: where the `Hit`s of the report that a block would hand on may load a
// sequence by a parsed Seq-id, or look a taxid up that can be refused, NCBI makes those loads after
// the prefetch of the next block's first batch, which no block knows. In blocks LOSAT lost a report
// (`OOOB`, whose last query's taxid is refused, `btd_empty`, in blocks of two queries), wrote
// another holder of an id (`BNO` with `PRE_FETCH_SEQS_LIMIT=0`) or refused what NCBI writes (`OB`),
// also where a volume's first sequence alone has no parsed Seq-id (`mix`). Such a run is one search
// of all queries (`x_handed_on_loads`). NCBI BLAST+ 2.17.0 on 2026-12-28: `s1`'s title for both
// queries of `OB` and `BNO`; two reports of `OOOB`, then SIGSEGV.
#[test]
fn a_held_report_that_loads_is_made_by_one_search() {
    let home = home("loads");
    let dir = std::path::Path::new(&home).join("made");
    std::fs::create_dir_all(&dir).unwrap();
    make_databases(&dir);
    let btd_empty = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/seqdb/taxdb/btd_empty");
    for (db, order, block, variable) in [
        ("s", "OB", "1", None),
        ("mix", "OB", "1", None),
        ("s", "BNO", "1", Some(("PRE_FETCH_SEQS_LIMIT", "0"))),
        ("mix", "BNO", "1", Some(("PRE_FETCH_SEQS_LIMIT", "0"))),
        ("m0 m1", "OOOB", "13", Some(("BLASTDB", btd_empty))),
    ] {
        let query = letter_queries(&dir, order);
        for outfmt in ["15", "16"] {
            let run = |block: &str| {
                let mut command = Command::new(BIN);
                command
                    .current_dir(&dir)
                    .args(["psiblast", "-db", db, "-query", &query])
                    .args(["-evalue", "1", "-seg", "no", "-comp_based_stats", "0"])
                    .args(["-num_threads", "1", "-outfmt", outfmt])
                    .env_remove("BLASTDB")
                    .env_remove("PRE_FETCH_SEQS_LIMIT")
                    .env("BATCH_SIZE", "1")
                    .env("LOSAT_X_BPQBLOCK", block)
                    .env("LOSAT_TIMING", "1")
                    .envs(variable);
                empty_home(&mut command, &home);
                command.output().expect("run LOSAT CLI")
            };
            let (reference, written) = (run("0"), run(block));
            let label = format!("{db} {order} outfmt {outfmt}");
            let refused = order == "OOOB";
            assert_eq!(
                reference.status.code(),
                Some(i32::from(refused)),
                "{label}: {}",
                messages(&reference)
            );
            assert_eq!(
                (written.status.code(), messages(&written)),
                (reference.status.code(), messages(&reference)),
                "{label}"
            );
            assert!(written.stdout == reference.stdout, "{label}: the reports");
            assert_eq!(searches(&written), 1, "{label}: the searches");
            let text = String::from_utf8_lossy(&written.stdout);
            let count = |word: &str| text.matches(word).count();
            if refused {
                let reports = count("\"query_id\"") + count("<query-id>");
                assert_eq!(reports, 2, "{label}: {text}");
            } else {
                assert_eq!((count("cleanC"), count("cleanD")), (2, 0), "{label}");
            }
        }
    }
    std::fs::remove_dir_all(&home).unwrap();
}

// Against a database without parsed Seq-ids whose taxids' lookups cannot be refused, a held report
// is handed on: the blocks write the bytes and the messages of the search of all queries, with the
// names of the taxonomy database (`good`) and its texts (`bad_magic`).
#[test]
fn a_held_report_whose_taxids_are_looked_up_is_handed_on() {
    let home = home("names");
    let dir = std::path::Path::new(&home).join("out");
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("o");
    for taxdb in ["good", "bad_magic"] {
        for outfmt in ["13", "14", "15", "16"] {
            let args = ["-outfmt", outfmt, "-out", out.to_str().unwrap()];
            let label = format!("{taxdb} outfmt {outfmt}");
            let run = |block| {
                let output = psiblast("tm_psi_q.faa", taxdb, block, &args, &home);
                answer(output, &dir)
            };
            let (one, reference) = run("0");
            let (several, written) = run("1");
            assert_eq!(reference.0, Some(0), "{label}: {}", reference.1);
            assert_eq!((one, several), (1, 3), "{label}: the searches");
            assert!(
                written == reference,
                "{label}: rc {:?} {}",
                written.0,
                written.1
            );
        }
    }
    std::fs::remove_dir_all(&home).unwrap();
}
