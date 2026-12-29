//! BLASTN's tabular rows formatted on the search pool (`LOSAT_X_BNTABPAR`,
//! `src/algorithm/blastn/x_tab_par.rs`) on whole searches: outfmt 6 / 7 of the default fields and
//! every field list (outfmt 6, 7 and 10 with fields).
//!
//! The switch is in the strict set: on unless it is `0`. It chooses between two LOSAT code paths
//! with the same result: the rows of a report written query after query on the thread of the
//! batch loop, or the rows cut into pieces of consecutive rows across queries, each formatted into
//! a buffer of its own on the pool, and the buffers written in order with the posts made between
//! their writes. So the property under test is that the report does not depend on it:
//!
//! - the default fields: for megablast and blastn with 60 queries (pieces of LC738874) against
//!   LC738874, with outfmt 6 and 7 (whose header lines and last line come from the same writer)
//!   at 1, 4, 8 and 16 threads, the default and `LOSAT_X_BNTABPAR=0` give the same bytes;
//! - field lists (`FIELD_LISTS`: std with the query coverages, the aligned letters with btop, the
//!   definition lines, outfmt 10 and outfmt 7 with fields) at 1, 2 and 4 threads, for megablast
//!   of 120 pieces of LC738874 against it (many queries, windows of many pieces) and of LC738874
//!   against the 120 pieces (one query with rows of 120 subjects, cut into many pieces): the
//!   standard output, the standard error and both in one pipe (`2>&1`) are the same bytes, with
//!   the same exit status; with the aligned letters the estimated bytes fill two windows at least
//!   at 2 and 4 threads (`WINDOW_BYTES`);
//! - the texts of the taxonomy lookups (`Post::Lookups`) and of the subjects' reads: blastn of
//!   `tests/db_search/ids/txr_q2.fna` against `ids/txr_n` with taxonomy fields
//!   (`TAXONOMY_LISTS`), with the taxonomy databases of `TAXONOMY_DATABASES` (found names, the
//!   offset error at the lookups of one taxid, a taxid not in the index, no taxonomy database),
//!   with and without the batch's prefetch (`PRE_FETCH_SEQS_LIMIT=0`), at 2 and 4 threads: the
//!   same three streams, so the texts come between the same rows of the merged one.
//!
//! `LOSAT_X_REACH` shows that the default took the pool's path at 2 threads and more and the
//! serial one at 1 thread (no pool), and that `LOSAT_X_BNTABPAR=0` records neither. That the
//! rows and texts equal NCBI's is the business of the blastn and taxonomy fixtures; the unit tests
//! in `x_tab_par.rs` compare the two writers on random hit lists, with warnings, errors and
//! windows of every size.

use std::collections::HashSet;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

mod reach_support;
mod short_btd_support;
mod temp_support;
use reach_support::Reach;
use short_btd_support::{short_btd_warnings, SHORT_BTD};
use temp_support::{home_and_worker_log, RunFiles};

const OFF: (&str, &str) = ("LOSAT_X_BNTABPAR", "0");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// A query file removed when dropped: pieces of LC738874 of 300 to 2,700 letters, every fifth
/// reverse-complemented.
struct Queries(PathBuf);

impl Queries {
    /// 60 pieces.
    fn new() -> Queries {
        Queries::of(60)
    }

    /// `count` pieces `piece_<i>`, the `i`-th from letter `i * 4,513` (modulo the genome's length
    /// less 3,000) on.
    fn of(count: usize) -> Queries {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let letters: Vec<u8> = std::fs::read(fasta("LC738874.fasta"))
            .expect("read FASTA")
            .split(|&byte| byte == b'\n')
            .skip(1)
            .flat_map(|line| line.iter().copied().filter(|b| !b.is_ascii_whitespace()))
            .collect();
        let mut text = String::new();
        for i in 0..count {
            let start = (i * 4_513) % (letters.len() - 3_000);
            let len = 300 + (i * 977) % 2_400;
            let mut piece = letters[start..start + len].to_vec();
            if i % 5 == 4 {
                piece.reverse();
                for base in piece.iter_mut() {
                    *base = match base.to_ascii_uppercase() {
                        b'A' => b'T',
                        b'C' => b'G',
                        b'G' => b'C',
                        b'T' => b'A',
                        other => other,
                    };
                }
            }
            text.push_str(&format!(">piece_{i} LC738874 {start}+{len}\n"));
            for line in piece.chunks(70) {
                text.push_str(std::str::from_utf8(line).unwrap());
                text.push('\n');
            }
        }
        let path = std::env::temp_dir().join(format!(
            "losat_bntabpar_{}_{}.fa",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::write(&path, text).expect("write queries");
        Queries(path)
    }
}

impl Drop for Queries {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// The report of `blastn -task <task> -outfmt <outfmt>` of the queries against LC738874, with no
/// `LOSAT_*` variable of the caller but `switches` (`LOSAT_BLASTX_WORKER_LOG` stays: a binary built
/// with the `blastx-worker-probe` feature needs it at two threads or more).
fn blastn(
    queries: &Queries,
    task: &str,
    outfmt: &str,
    threads: u32,
    switches: &[(&str, &str)],
) -> Vec<u8> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(&*text, "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE")
        {
            command.env_remove(name);
        }
    }
    let output = command
        .arg("blastn")
        .args(["-task", task])
        .arg("-query")
        .arg(&queries.0)
        .arg("-subject")
        .arg(fasta("LC738874.fasta"))
        .args(["-outfmt", outfmt])
        .args(["-num_threads", &threads.to_string()])
        .envs(switches.iter().copied())
        .output()
        .expect("run LOSAT");
    assert!(
        output.status.success(),
        "{task} outfmt {outfmt} threads {threads} {switches:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

#[test]
fn tabular_rows_do_not_depend_on_the_switch() {
    let queries = Queries::new();
    for task in ["megablast", "blastn"] {
        for outfmt in ["6", "7"] {
            for threads in [1u32, 4, 8, 16] {
                let reach =
                    reach_support::Reach::new(&format!("bntabpar-{task}-{outfmt}-{threads}"));
                let default = blastn(&queries, task, outfmt, threads, &[reach.var()]);
                let off = blastn(&queries, task, outfmt, threads, &[OFF]);
                let rows = default
                    .split(|&b| b == b'\n')
                    .filter(|l| !l.is_empty() && l[0] != b'#')
                    .count();
                assert!(
                    rows > 100,
                    "{task} outfmt {outfmt} threads {threads}: {rows} rows"
                );
                assert!(
                    default == off,
                    "{task} outfmt {outfmt} threads {threads}: the default's report differs from LOSAT_X_BNTABPAR=0's"
                );
                let (new, reference) = reach.sides("LOSAT_X_BNTABPAR");
                assert_eq!(
                    (new, reference),
                    (threads > 1, threads == 1),
                    "{task} outfmt {outfmt} threads {threads}: sides of LOSAT_X_BNTABPAR"
                );
            }
        }
    }
}

/// What a command line wrote: its standard output and standard error apart, and both in one pipe
/// (as `2>&1 | cat`, from a second run of the same command line), with the exit status of each
/// run.
struct Streams {
    stdout: Vec<u8>,
    stderr: Vec<u8>,
    merged: Vec<u8>,
    codes: (Option<i32>, Option<i32>),
}

/// The command `losat <words> -num_threads <threads>` in `dir` with the variables `envs`, without
/// the caller's `LOSAT_*` and `NCBI*` variables and those that change a search or its reads
/// (`BATCH_SIZE`, `BLASTDB`, `CHUNK_SIZE`, `OVERLAP_CHUNK_SIZE`, `PRE_FETCH_SEQS_LIMIT`), with an
/// empty home and a worker log of its own (`home_and_worker_log`: a binary built with the
/// `blastx-worker-probe` feature needs one at two threads or more), which the caller keeps until
/// the run has ended.
fn losat(dir: &Path, words: &[&str], threads: usize, envs: &[(&str, &str)]) -> (Command, RunFiles) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_")
            || text.starts_with("NCBI")
            || matches!(
                &*text,
                "BATCH_SIZE"
                    | "BLASTDB"
                    | "CHUNK_SIZE"
                    | "OVERLAP_CHUNK_SIZE"
                    | "PRE_FETCH_SEQS_LIMIT"
            )
        {
            command.env_remove(name);
        }
    }
    command
        .current_dir(dir)
        .args(words)
        .args(["-num_threads", &threads.to_string()])
        .stdin(Stdio::null());
    let files = home_and_worker_log(&mut command, "bntabpar");
    command.envs(envs.iter().copied());
    (command, files)
}

/// The `Streams` of `losat(dir, words, threads, envs)`.
fn run(dir: &Path, words: &[&str], threads: usize, envs: &[(&str, &str)]) -> Streams {
    let (mut command, files) = losat(dir, words, threads, envs);
    let apart = command.output().expect("run LOSAT");
    drop(files);
    let (mut command, files) = losat(dir, words, threads, envs);
    let (mut reader, writer) = std::io::pipe().expect("pipe");
    command
        .stdout(Stdio::from(writer.try_clone().expect("pipe")))
        .stderr(Stdio::from(writer));
    let mut child = command.spawn().expect("run LOSAT");
    // The parent's ends of the pipe go with the command, so the read ends with the child.
    drop(command);
    let mut merged = Vec::new();
    reader
        .read_to_end(&mut merged)
        .expect("read the merged streams");
    let code = child.wait().expect("wait for LOSAT").code();
    drop(files);
    Streams {
        stdout: apart.stdout,
        stderr: apart.stderr,
        merged,
        codes: (apart.status.code(), code),
    }
}

/// The text of `bytes` around byte `at`.
fn near(bytes: &[u8], at: usize) -> String {
    let start = at.saturating_sub(160).min(bytes.len());
    String::from_utf8_lossy(&bytes[start..bytes.len().min(at + 160)]).into_owned()
}

/// Asserts that the default's run and `LOSAT_X_BNTABPAR=0`'s exited alike and wrote the same
/// bytes on each stream; a difference names its stream and its first byte.
fn assert_same_streams(what: &str, default: &Streams, off: &Streams) {
    assert_eq!(default.codes, off.codes, "{what}: exit statuses");
    for (stream, new, reference) in [
        ("standard output", &default.stdout, &off.stdout),
        ("standard error", &default.stderr, &off.stderr),
        ("2>&1", &default.merged, &off.merged),
    ] {
        if new != reference {
            let at = new
                .iter()
                .zip(reference.iter())
                .position(|(a, b)| a != b)
                .unwrap_or(new.len().min(reference.len()));
            panic!(
                "{what}: the default's {stream} differs from LOSAT_X_BNTABPAR=0's at byte {at} \
                 ({} and {} bytes):\n{}\n--- LOSAT_X_BNTABPAR=0:\n{}",
                new.len(),
                reference.len(),
                near(new, at),
                near(reference, at)
            );
        }
    }
}

/// The data rows of a tabular report (its lines but the `#` ones), each cut at `separator`.
fn data_rows(report: &[u8], separator: u8) -> Vec<Vec<&[u8]>> {
    report
        .split(|&byte| byte == b'\n')
        .filter(|line| !line.is_empty() && !line.starts_with(b"#"))
        .map(|line| line.split(|&byte| byte == separator).collect())
        .collect()
}

/// Whether `bytes` hold `text`.
fn has(bytes: &[u8], text: &str) -> bool {
    bytes
        .windows(text.len())
        .any(|window| window == text.as_bytes())
}

/// The field lists of the field-list tests: std with the query coverages (of every row of the
/// query, whatever piece and window it is in), the aligned letters and btop (estimated at the
/// HSP's length each), the definition lines, outfmt 10 and outfmt 7 with fields (whose header
/// lines and last line come from the same writer).
const FIELD_LISTS: [&str; 5] = [
    "6 std qcovs qcovhsp",
    "6 qseqid sseqid qcovs qstart qend qseq sseq btop",
    "6 qseqid sseqid stitle salltitles evalue bitscore",
    "10 qseqid sseqid pident length qstart qend sstart send evalue",
    "7 qseqid sseqid qcovs qcovus pident length evalue bitscore",
];

/// `WINDOW_BYTES` of `x_tab_par.rs`: the estimated bytes of a window per thread of the pool.
const WINDOW_BYTES: usize = 2048 * 72;

/// The reports of each field list of `FIELD_LISTS` for megablast of `query` against `subject`
/// (`input` names them) at 1, 2 and 4 threads: the default's streams are
/// `LOSAT_X_BNTABPAR=0`'s; the default took the pool's path at 2 and 4 threads and the serial
/// writer at 1 thread, `=0` neither. Premises: 400 rows at least, of a number of queries in
/// `queries`; at 2 and 4 threads the aligned letters estimate more than a window's bytes.
fn field_lists(
    input: &str,
    query: &Path,
    subject: &Path,
    queries: std::ops::RangeInclusive<usize>,
) {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let query = query.to_str().expect("UTF-8 path");
    let subject = subject.to_str().expect("UTF-8 path");
    for outfmt in FIELD_LISTS {
        let separator = if outfmt.starts_with("10 ") {
            b','
        } else {
            b'\t'
        };
        let qseq = outfmt
            .split_whitespace()
            .skip(1)
            .position(|field| field == "qseq");
        for threads in [1usize, 2, 4] {
            let what = format!("{input}, -outfmt '{outfmt}' at {threads} threads");
            let words = [
                "blastn",
                "-task",
                "megablast",
                "-query",
                query,
                "-subject",
                subject,
                "-outfmt",
                outfmt,
            ];
            let reach = Reach::new(&format!("bntabpar-fields-{threads}"));
            let default = run(dir, &words, threads, &[reach.var()]);
            let off_reach = Reach::new(&format!("bntabpar-fields-off-{threads}"));
            let off = run(dir, &words, threads, &[OFF, off_reach.var()]);
            assert_eq!(
                default.codes,
                (Some(0), Some(0)),
                "{what}: {}",
                String::from_utf8_lossy(&default.stderr)
            );
            let rows = data_rows(&default.stdout, separator);
            assert!(rows.len() >= 400, "{what}: {} rows", rows.len());
            let ids: HashSet<&[u8]> = rows.iter().map(|row| row[0]).collect();
            assert!(
                queries.contains(&ids.len()),
                "{what}: rows of {} queries",
                ids.len()
            );
            if let Some(column) = qseq.filter(|_| threads > 1) {
                let letters: usize = rows.iter().map(|row| 3 * row[column].len()).sum();
                assert!(
                    letters > threads * WINDOW_BYTES,
                    "{what}: the aligned letters estimate {letters} bytes, one window at most"
                );
            }
            assert_same_streams(&what, &default, &off);
            assert_eq!(
                reach.sides("LOSAT_X_BNTABPAR"),
                (threads > 1, threads == 1),
                "{what}: sides of LOSAT_X_BNTABPAR"
            );
            assert_eq!(
                off_reach.sides("LOSAT_X_BNTABPAR"),
                (false, false),
                "{what}: sides of LOSAT_X_BNTABPAR=0"
            );
        }
    }
}

#[test]
fn field_lists_of_many_queries_do_not_depend_on_the_switch() {
    let queries = Queries::of(120);
    field_lists(
        "120 pieces against LC738874",
        &queries.0,
        &fasta("LC738874.fasta"),
        100..=120,
    );
}

#[test]
fn field_lists_of_one_query_of_many_subjects_do_not_depend_on_the_switch() {
    let pieces = Queries::of(120);
    field_lists(
        "LC738874 against 120 pieces",
        &fasta("LC738874.fasta"),
        &pieces.0,
        1..=1,
    );
}

/// The taxonomy fields of `taxonomy_texts_do_not_depend_on_the_switch`: the lists of every
/// taxid of a subject's definition lines and the fields of its first one, in outfmt 6 and 7.
const TAXONOMY_LISTS: [&str; 2] = [
    "6 qseqid sseqid staxids sscinames scomnames sskingdoms",
    "7 qseqid sseqid staxid ssciname sscinames sskingdoms evalue",
];

/// The taxonomy databases (under `tests/seqdb/taxdb`) of
/// `taxonomy_texts_do_not_depend_on_the_switch`, each with texts that the reports' standard
/// output shows, texts it does not show and texts that standard error shows, as NCBI 2.17.0's
/// runs of the same command lines: in `ids/txr_n` A has taxid 9606 and B 99990;
/// `offset_last_past_end` gives 99990 no name and LOSAT's one warning (NCBI: a post at each lookup,
/// between A's rows and B's), `index_one_entry` does not find 99990 (`N/A`, no text), and `no_bti` is no taxonomy
/// database (every name `N/A`, the warning that names taxdb before each query).
const TAXONOMY_DATABASES: [(&str, &[&str], &[&str], &[&str]); 4] = [
    ("good", &["Homo sapiens", "Last entry sp."], &["N/A"], &[]),
    (
        "offset_last_past_end",
        &["Homo sapiens", "N/A"],
        &["Last entry sp."],
        &[SHORT_BTD],
    ),
    (
        "index_one_entry",
        &["Homo sapiens", "N/A"],
        &["Last entry sp."],
        &[],
    ),
    (
        "no_bti",
        &["N/A"],
        &["Homo sapiens"],
        &["Taxonomy name lookup from taxid requires installation of taxdb database"],
    ),
];

/// The texts of the taxonomy lookups (posted by the pieces, `Post::Lookups`) and of the subjects'
/// reads come where the serial writer writes them: for blastn of `ids/txr_q2.fna` (three queries)
/// against `ids/txr_n` with each list of `TAXONOMY_LISTS` and each database of
/// `TAXONOMY_DATABASES`, with the batch's prefetch and without it (`PRE_FETCH_SEQS_LIMIT=0`: each
/// subject is read at its first row), at 2 and 4 threads, the default's streams are
/// `LOSAT_X_BNTABPAR=0`'s, and the default took the pool's path (every subject's id and load are
/// found; a taxonomy text is no fallback), `=0` neither.
#[test]
fn taxonomy_texts_do_not_depend_on_the_switch() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    for (taxdb, shown, not_shown, texts) in TAXONOMY_DATABASES {
        let blastdb = format!("../seqdb/taxdb/{taxdb}");
        for prefetch in [None, Some("0")] {
            for outfmt in TAXONOMY_LISTS {
                for threads in [2usize, 4] {
                    let what = format!(
                        "taxdb {taxdb}, PRE_FETCH_SEQS_LIMIT {prefetch:?}, -outfmt '{outfmt}' at \
                         {threads} threads"
                    );
                    let words = [
                        "blastn",
                        "-task",
                        "blastn",
                        "-db",
                        "ids/txr_n",
                        "-query",
                        "ids/txr_q2.fna",
                        "-outfmt",
                        outfmt,
                    ];
                    let mut envs = vec![("BLASTDB", blastdb.as_str())];
                    envs.extend(prefetch.map(|limit| ("PRE_FETCH_SEQS_LIMIT", limit)));
                    let reach = Reach::new(&format!("bntabpar-taxdb-{threads}"));
                    let off_reach = Reach::new(&format!("bntabpar-taxdb-off-{threads}"));
                    let mut default_envs = envs.clone();
                    default_envs.push(reach.var());
                    let mut off_envs = envs;
                    off_envs.extend([OFF, off_reach.var()]);
                    let default = run(&dir, &words, threads, &default_envs);
                    let off = run(&dir, &words, threads, &off_envs);
                    assert_eq!(
                        default.codes,
                        (Some(0), Some(0)),
                        "{what}: {}",
                        String::from_utf8_lossy(&default.merged)
                    );
                    for text in shown {
                        assert!(
                            has(&default.stdout, text),
                            "{what}: no '{text}' on standard output"
                        );
                    }
                    for text in not_shown {
                        assert!(
                            !has(&default.stdout, text),
                            "{what}: '{text}' on standard output"
                        );
                    }
                    for text in texts {
                        assert!(
                            has(&default.stderr, text),
                            "{what}: no '{text}' on standard error"
                        );
                    }
                    assert_eq!(
                        short_btd_warnings(&default.stderr),
                        usize::from(texts.contains(&SHORT_BTD)),
                        "{what}: one warning a run"
                    );
                    assert_same_streams(&what, &default, &off);
                    assert_eq!(
                        reach.sides("LOSAT_X_BNTABPAR"),
                        (true, false),
                        "{what}: sides of LOSAT_X_BNTABPAR"
                    );
                    assert_eq!(
                        off_reach.sides("LOSAT_X_BNTABPAR"),
                        (false, false),
                        "{what}: sides of LOSAT_X_BNTABPAR=0"
                    );
                }
            }
        }
    }
}
