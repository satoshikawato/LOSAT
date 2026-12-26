//! BLASTN's preliminary stage on subjects cut into chunks (`MAX_DBSEQ_LEN`, 5,000,000 letters,
//! with an overlap of 100: `s_GetNextSubjectChunk`, blast_engine.c:221-310), each chunk searched
//! on its own packed letters and the byte after its last letter (`SubjectChunk::packed_range`,
//! line ANONMEM item BNREAD step A; NCBI hands the chunk over as the subject's packed sequence
//! from the chunk's first byte with the chunk's length, blast_engine.c:243-250).
//!
//! The subjects, generated here with a fixed PRNG (`write_inputs`): `short` (1,000 letters, one
//! chunk whose length is a multiple of 4), `max` (5,000,000: one chunk of `MAX_DBSEQ_LEN`), `max1`
//! (5,000,001: chunks of 5,000,000 and 101 letters at 0 and 4,999,900) and `three` (10,000,000:
//! chunks at 0, 4,999,900 and 9,999,800, the last of 200 letters). The query `q` holds exact copies
//! of their regions (`COPIES`: inside the chunks' overlaps, across the ends of chunks, at the ends
//! of the subjects), each between runs of N, which score below 0 against every letter, and in the
//! reverse of their order in the subjects, so that no gapped alignment joins two copies a few
//! letters apart in a subject: each copy gives one HSP of the copy's letters; and, for each chunk
//! that ends on a byte (`CHUNK_ENDS`), the chunk's last 8 letters after a letter that differs from
//! the subject's letter before them. With `-task blastn` on this short query that is a word of
//! NCBI's small-query table (a word of 11 on an 8-letter table, scanned every 4 letters) that ends
//! at the chunk's last letter and whose left extension stops at once, so its right extension reads
//! the byte after the chunk and takes none of its letters (`s_BlastSmallNaExtendAlignedOneByte`,
//! na_ungapped.c:1415-1435; `SmallNaWord::extend_aligned_one_byte`): with that byte cut off, the
//! search panics (an index out of bounds).
//!
//! `-db` (made by `losat makeblastdb`) is searched by megablast, dc-megablast (the diagonal array
//! for `q` alone, the hash with the second query `pad` of 4,000 letters, which puts the searched
//! block above 8,000 letters), blastn and blastn-short at 1 and 4 threads, and `-subject` (the
//! same FASTA file) by blastn and megablast at 1 thread. The expected rows are the copies' own
//! coordinates: one HSP per copy, ordered by score (every copy has a length of its own), the
//! subjects by their best HSP.
//!
//! The run writes about 25 MB into a temporary directory, which it removes also when it fails.

use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

mod temp_support;
use temp_support::unique_dir;

/// The binary with no `LOSAT_*` variable that chooses a code path (`LOSAT_BLASTX_WORKER_LOG`
/// stays, as in `blastn_db_search.rs`).
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// xorshift64*: the inputs' letters, the same on every host.
struct Prng(u64);

impl Prng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn letter(&mut self) -> u8 {
        b"ACGT"[(self.next() >> 62) as usize]
    }
}

/// The subjects: their names and lengths.
const SUBJECTS: [(&str, usize); 4] = [
    ("short", 1_000),
    ("max", 5_000_000),
    ("max1", 5_000_001),
    ("three", 10_000_000),
];

/// The copied regions `(subject, from, to)` (0-based, end exclusive), each of a length of its
/// own: `short` in its middle and to its end; `max` in its middle and to its end; `max1` inside
/// the overlap 4,999,900-5,000,000 (searched in both chunks) and from it across the first chunk's
/// end to the subject's end; `three` inside each overlap (4,999,900-5,000,000 and
/// 9,999,800-9,999,900), across each chunk's end (5,000,000 and 9,999,900) and to its end.
const COPIES: [(usize, usize, usize); 11] = [
    (0, 100, 157),
    (0, 946, 1_000),
    (1, 2_500_000, 2_500_052),
    (1, 4_999_940, 5_000_000),
    (2, 4_999_905, 4_999_950),
    (2, 4_999_958, 5_000_001),
    (3, 4_999_920, 4_999_968),
    (3, 4_999_975, 5_000_050),
    (3, 9_999_810, 9_999_860),
    (3, 9_999_866, 9_999_947),
    (3, 9_999_953, 10_000_000),
];

/// The ends `(subject, end)` of the chunks that end on a byte (every chunk here but `max1`'s
/// last, of 101 letters): `short`'s and `max`'s one chunk, `max1`'s first, and `three`'s three.
const CHUNK_ENDS: [(usize, usize); 6] = [
    (0, 1_000),
    (1, 5_000_000),
    (2, 5_000_000),
    (3, 5_000_000),
    (3, 9_999_900),
    (3, 10_000_000),
];

/// The N between the parts of the query.
const N_RUN: &[u8] = b"NNNNNNNNNNNNNNNNNNNN";

/// A letter other than `letter`.
fn other(letter: u8) -> u8 {
    match letter {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// Writes `subjects.fna`, `query.fna` (`q`, and `pad` of 4,000 letters), `q.fna` and `pad.fna`
/// (each alone) into `dir`; returns the expected rows of `q` (`OUTFMT`), in the order of the
/// report.
fn write_inputs(dir: &Path) -> Vec<String> {
    let mut prng = Prng(20_261_225);
    let sequences: Vec<Vec<u8>> = SUBJECTS
        .iter()
        .map(|&(_, length)| (0..length).map(|_| prng.letter()).collect())
        .collect();
    let mut fasta = String::new();
    for ((name, _), sequence) in SUBJECTS.iter().zip(&sequences) {
        writeln!(fasta, ">{name} chunk bytes test").unwrap();
        for line in sequence.chunks(80) {
            fasta.push_str(std::str::from_utf8(line).unwrap());
            fasta.push('\n');
        }
    }
    std::fs::write(dir.join("subjects.fna"), fasta).unwrap();

    let mut query = Vec::new();
    let mut rows = Vec::new();
    // The copies in the reverse of their order in the subjects (module doc).
    for &(subject, from, to) in COPIES.iter().rev() {
        query.extend_from_slice(N_RUN);
        let q_start = query.len() + 1;
        query.extend_from_slice(&sequences[subject][from..to]);
        let length = to - from;
        let row = format!(
            "q\t{}\t{q_start}\t{}\t{}\t{to}\t{length}\t{length}\t0\t0\n",
            SUBJECTS[subject].0,
            query.len(),
            from + 1,
        );
        rows.push((subject, length, row));
    }
    for &(subject, end) in &CHUNK_ENDS {
        let sequence = &sequences[subject];
        query.extend_from_slice(N_RUN);
        query.push(other(sequence[end - 9]));
        query.extend_from_slice(&sequence[end - 8..end]);
        // The letters after the word differ from the subject's after the chunk's end, where it
        // goes on (no word of 11 there either).
        let after = sequence.get(end).copied().unwrap_or(b'A');
        query.push(other(after));
        query.extend_from_slice(b"TTGCA");
    }
    query.extend_from_slice(N_RUN);
    let pad: Vec<u8> = (0..4_000).map(|_| prng.letter()).collect();
    let mut text = String::from(">q chunk ends\n");
    for line in query.chunks(80) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    text.push_str(">pad\n");
    for line in pad.chunks(80) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    std::fs::write(dir.join("query.fna"), &text).unwrap();
    let (q_text, pad_text) = text.split_at(text.find(">pad").expect("the second query"));
    std::fs::write(dir.join("q.fna"), q_text).unwrap();
    std::fs::write(dir.join("pad.fna"), pad_text).unwrap();

    // The report's order: the subjects by their best (longest) copy, each subject's HSPs by
    // length.
    rows.sort_by_key(|&(_, length, _)| std::cmp::Reverse(length));
    let mut order: Vec<usize> = Vec::new();
    for &(subject, _, _) in &rows {
        if !order.contains(&subject) {
            order.push(subject);
        }
    }
    order
        .iter()
        .flat_map(|&subject| {
            rows.iter()
                .filter(move |row| row.0 == subject)
                .map(|row| row.2.clone())
        })
        .collect()
}

/// The columns: the coordinates, the lengths and the counts, which an exact copy fixes.
const OUTFMT: &str = "6 qseqid sseqid qstart qend sstart send length nident mismatch gapopen";

/// The rows of `expected` missing from `got` (`-`) and those `got` has besides (`+`), or that
/// both hold the same rows in another order.
fn row_diff(expected: &str, got: &str) -> String {
    let (want, have): (Vec<&str>, Vec<&str>) = (expected.lines().collect(), got.lines().collect());
    let mut diff = String::new();
    for row in want.iter().filter(|row| !have.contains(row)) {
        writeln!(diff, "- {row}").unwrap();
    }
    for row in have.iter().filter(|row| !want.contains(row)) {
        writeln!(diff, "+ {row}").unwrap();
    }
    if diff.is_empty() {
        diff = format!("the same rows in another order:\n{got}");
    }
    diff
}

/// Runs one search; returns its rows, or the failure.
fn search(dir: &Path, task: &str, query: &str, target: [&str; 2], threads: u32) -> String {
    let output = losat()
        .arg("blastn")
        .arg("-query")
        .arg(dir.join(query))
        .args(target)
        .args(["-task", task, "-dust", "no", "-evalue", "1e-5"])
        .args(["-outfmt", OUTFMT, "-num_threads", &threads.to_string()])
        .output()
        .expect("run losat blastn");
    assert!(
        output.status.success() && output.stderr.is_empty(),
        "{task} {query} {target:?} at {threads} threads: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).expect("UTF-8 rows")
}

#[test]
fn chunked_subjects_give_each_copy_s_hsp_at_every_chunk_end() {
    let dir = unique_dir("losat-blastn-chunk-bytes");
    let rows = write_inputs(&dir);
    let expected: String = rows.concat();
    let db = dir.join("subjects").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("subjects.fna"))
        .args(["-dbtype", "nucl", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let subjects = dir.join("subjects.fna").to_str().unwrap().to_string();
    let mut failed = Vec::new();
    // dc-megablast on `q` alone takes the diagonal array, with `pad` the hash.
    for (task, query) in [
        ("megablast", "q.fna"),
        ("dc-megablast", "q.fna"),
        ("dc-megablast", "query.fna"),
        ("blastn", "q.fna"),
        ("blastn-short", "q.fna"),
    ] {
        for threads in [1, 4] {
            let got = search(&dir, task, query, ["-db", &db], threads);
            if got != expected {
                let rows = row_diff(&expected, &got);
                failed.push(format!("-db {task} {query} at {threads} threads:\n{rows}"));
            }
        }
    }
    // `-subject`: the order of its report is not under test here, its rows are.
    let mut sorted: Vec<&str> = expected.lines().collect();
    sorted.sort_unstable();
    for task in ["blastn", "megablast"] {
        let got = search(&dir, task, "q.fna", ["-subject", &subjects], 1);
        let mut got: Vec<&str> = got.lines().collect();
        got.sort_unstable();
        if got != sorted {
            let rows = row_diff(&sorted.join("\n"), &got.join("\n"));
            failed.push(format!("-subject {task}:\n{rows}"));
        }
    }
    assert!(
        failed.is_empty(),
        "rows differ from the copies':\n{}",
        failed.join("\n")
    );
}

/// Runs `losat` with `args` and the variables `vars`; returns its rows and its diagnostics.
fn run_with(args: &[&str], vars: &[(&str, &str)]) -> (String, String) {
    let output = losat()
        .args(args)
        .envs(vars.iter().copied())
        .output()
        .expect("run losat");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{args:?} {vars:?}: {stderr}");
    (
        String::from_utf8(output.stdout).expect("UTF-8 rows"),
        stderr,
    )
}

/// The reads of long sequences' bytes past their first jobs that `LOSAT_X_STATS` shows (no line:
/// none).
fn reads_of(stats: &str) -> u64 {
    stats
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] BNREAD reads="))
        .map_or(0, |rest| {
            let count = rest.split(' ').next().expect("a count");
            count.parse().expect("a number")
        })
}

/// Line ANONMEM item BNREAD step B2: the preliminary stage reads the bytes of a long database
/// sequence's chunks past its block's first job where it searches them (`three`, 10,000,000
/// letters, is the only sequence over 5,000,003 letters, which its block holds whole). The rows
/// of each task, of the MegaBLAST index (`-use_index`) and of 1 and 16 threads equal those of
/// the block read whole (`LOSAT_X_BNREAD=0`) and (but the index's) the copies' rows, and
/// `LOSAT_X_STATS` shows the reads (`[X_STATS] BNREAD reads=`). `three` is not read past its first
/// job where the index has no seed of the query in it (`IndexSeeds::has_seeds`; `pad`). The word
/// finder of a window below 0 (an imported search strategy's `WindowSize`,
/// `neg_window::neg_chunk_hits`) gets the same bytes: its rows are the whole read's and the copies'.
#[test]
fn chunks_past_the_first_job_read_their_bytes_as_the_whole_block() {
    let dir = unique_dir("losat-blastn-bnread");
    let expected: String = write_inputs(&dir).concat();
    let db = dir.join("subjects").to_str().unwrap().to_string();
    let db = db.as_str();
    let fasta = dir.join("subjects.fna").to_str().unwrap().to_string();
    let fasta = fasta.as_str();
    run_with(
        &["makeblastdb", "-in", fasta, "-dbtype", "nucl", "-out", db],
        &[],
    );
    run_with(&["makembindex", "-input", db], &[]);
    let q = dir.join("q.fna").to_str().unwrap().to_string();
    let query = dir.join("query.fna").to_str().unwrap().to_string();
    let mut failed = Vec::new();
    for (task, query, index) in [
        ("megablast", q.as_str(), false),
        ("megablast", q.as_str(), true),
        ("dc-megablast", q.as_str(), false),
        ("dc-megablast", query.as_str(), false),
        ("blastn", q.as_str(), false),
        ("blastn-short", q.as_str(), false),
    ] {
        for threads in ["1", "16"] {
            let mut args = vec!["blastn", "-query", query, "-db", db, "-task", task];
            args.extend(["-dust", "no", "-evalue", "1e-5", "-outfmt", OUTFMT]);
            args.extend(["-num_threads", threads]);
            if index {
                args.extend(["-use_index", "true"]);
            }
            let case = format!("{task} {query} index={index} at {threads} threads");
            let (whole, _) = run_with(&args, &[("LOSAT_X_BNREAD", "0")]);
            let (got, stats) = run_with(&args, &[("LOSAT_X_STATS", "1")]);
            // The index's rows are not the copies' own (its seeds are its words); they are the whole
            // read's.
            if got != whole || (!index && got != expected) {
                let rows = row_diff(if index { &whole } else { &expected }, &got);
                failed.push(format!("{case}:\n{rows}"));
            }
            if reads_of(&stats) == 0 {
                failed.push(format!("{case}: no chunk read in\n{stats}"));
            }
        }
    }
    let pad = dir.join("pad.fna").to_str().unwrap().to_string();
    let mut args = vec!["blastn", "-query", &pad, "-db", db, "-task", "megablast"];
    args.extend(["-dust", "no", "-use_index", "true", "-outfmt", OUTFMT]);
    let (rows, stats) = run_with(&args, &[("LOSAT_X_STATS", "1")]);
    if !rows.is_empty() || reads_of(&stats) != 0 {
        failed.push(format!("a sequence without seeds:\n{rows}{stats}"));
    }
    // The command line takes no window below 0: the strategy is exported with 40 and edited.
    // An imported strategy names its query by its id, `lcl|Query_1` (as the frozen rows of
    // import_search_strategy.rs).
    let expected: String = expected
        .lines()
        .map(|row| row.replacen('q', "lcl|Query_1", 1) + "\n")
        .collect();
    let strategy = dir.join("window.ss").to_str().unwrap().to_string();
    for task in ["megablast", "blastn"] {
        let mut args = vec!["blastn", "-query", &q, "-db", db, "-task", task];
        args.extend(["-dust", "no", "-evalue", "1e-5", "-window_size", "40"]);
        args.extend(["-export_search_strategy", &strategy, "-outfmt", OUTFMT]);
        run_with(&args, &[]);
        let text = std::fs::read_to_string(&strategy).unwrap();
        let (head, tail) = text.split_at(text.find("\"WindowSize\"").expect("the window"));
        let edited = tail.replacen("value integer 40", "value integer -40", 1);
        assert_ne!(edited, tail, "{text}");
        std::fs::write(&strategy, format!("{head}{edited}")).unwrap();
        let mut args = vec!["blastn", "-import_search_strategy", &strategy, "-db", db];
        args.extend(["-outfmt", OUTFMT]);
        let (whole, _) = run_with(&args, &[("LOSAT_X_BNREAD", "0")]);
        let (got, stats) = run_with(&args, &[("LOSAT_X_STATS", "1")]);
        if got != whole || got != expected {
            let rows = row_diff(&expected, &got);
            let same = got == whole;
            failed.push(format!(
                "{task} window -40 (as the whole read: {same}):\n{rows}"
            ));
        }
        if reads_of(&stats) == 0 {
            failed.push(format!("{task} window -40: no chunk read in\n{stats}"));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The letters of `short_hard_chunks_share_the_reads_of_their_jobs`'s sequence, and the period of
/// its masks.
const GAPS_LEN: usize = 12_000_000;
const GAPS_PERIOD: usize = 2_000;

/// A long sequence with a pair of masks (47 and 50 letters, 3 letters between them) at the end of
/// every 2,000 letters: with `-db_hard_mask` 12,000 chunks of 1,900 and of 3 letters, 7,000 of them
/// past the first job's bytes. The bytes are read by jobs, not by chunks: a job is at most
/// 5,000,000 letters of consecutive chunks (three jobs), whose bytes past the first job's take one
/// read, or two where the job with its masked letters is longer than one read. The rows are those
/// of the block read whole (`LOSAT_X_BNREAD=0`), one HSP per copied region.
#[test]
fn short_hard_chunks_share_the_reads_of_their_jobs() {
    let dir = unique_dir("losat-blastn-bnread-hard");
    let mut prng = Prng(20_261_226);
    let sequence: Vec<u8> = (0..GAPS_LEN).map(|_| prng.letter()).collect();
    let mut fasta = String::from(">gaps hard mask test\n");
    for line in sequence.chunks(80) {
        fasta.push_str(std::str::from_utf8(line).unwrap());
        fasta.push('\n');
    }
    std::fs::write(dir.join("gaps.fna"), fasta).unwrap();
    let items: Vec<String> = (GAPS_PERIOD..=GAPS_LEN)
        .step_by(GAPS_PERIOD)
        .flat_map(|end| [(end - 100, end - 54), (end - 50, end - 1)])
        .map(|(from, to)| format!("{{ from {from}, to {to}, id local id 1 }}"))
        .collect();
    std::fs::write(
        dir.join("gaps.asnt"),
        format!(
            "Blast-db-mask-info ::= {{\n  algo-id 2,\n  algo-program dust,\n  algo-options \
             \"gaps\",\n  masks {{\n    masks {{\n      packed-int {{\n{}\n      }}\n    }},\n    \
             more FALSE\n  }}\n}}\n",
            items.join(",\n")
        ),
    )
    .unwrap();
    // Regions between masks: in the first job, around its end, where one read ends and the next
    // begins (near letter 10,000,000), and in the last chunk of 1,900 letters.
    let periods = [
        1_000, 2_499, 2_500, 2_501, 4_998, 4_999, 5_000, 5_001, 5_999,
    ];
    let mut query = b">q regions\n".to_vec();
    for period in periods.iter().rev() {
        let from = period * GAPS_PERIOD + 200;
        query.extend_from_slice(&sequence[from..from + 1_500]);
        query.extend_from_slice(N_RUN);
    }
    query.push(b'\n');
    std::fs::write(dir.join("gaps_q.fna"), query).unwrap();

    let path = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let (db, fasta, masks, query) = (
        path("gaps"),
        path("gaps.fna"),
        path("gaps.asnt"),
        path("gaps_q.fna"),
    );
    let mut args = vec!["makeblastdb", "-in", &fasta, "-dbtype", "nucl"];
    args.extend(["-mask_data", &masks, "-out", &db]);
    run_with(&args, &[]);
    let mut failed = Vec::new();
    for task in ["megablast", "blastn"] {
        for threads in ["1", "4"] {
            let mut args = vec!["blastn", "-query", &query, "-db", &db, "-task", task];
            args.extend(["-db_hard_mask", "11", "-dust", "no", "-evalue", "1e-5"]);
            args.extend(["-outfmt", OUTFMT, "-num_threads", threads]);
            let (whole, _) = run_with(&args, &[("LOSAT_X_BNREAD", "0")]);
            let (got, stats) = run_with(&args, &[("LOSAT_X_STATS", "1")]);
            if got != whole || got.lines().count() != periods.len() {
                let rows = row_diff(&whole, &got);
                failed.push(format!("{task} at {threads} threads:\n{rows}"));
            }
            let reads = reads_of(&stats);
            if !(1..=6).contains(&reads) {
                failed.push(format!("{task} at {threads} threads: {reads} reads"));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
