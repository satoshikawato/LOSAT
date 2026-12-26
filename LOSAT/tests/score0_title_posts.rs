//! The title posts of a subject whose HSPs of a query all have score 0, which a large `-evalue`
//! keeps (PR #2201, review r21): NCBI BLAST+ 2.17.0 reads its id, and so its title, once where it
//! makes the query's Seq-aligns, makes none of it (blast_seqalign.cpp:672-674, 1485-1490), and its
//! batch's prefetch does not load it (blast_app_util.cpp:673-678). A title with a byte outside
//! ' ' to '~' posts `803.7` at each read. The counts are NCBI's, frozen on ws on 2026-12-26 from
//! databases made with its `makeblastdb`. LOSAT refuses a later batch that reads such a title where
//! its header record may have left its slot of the volume's cache of 256 records or not.

use std::path::{Path, PathBuf};
use std::process::Command;

fn losat(program: &str) -> Command {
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
    command.arg(program);
    command
}

/// A search of a version 4 database of `subjects` (title and letters; `QZQZ` in a title becomes
/// `Q\xE9QZ` in the header file) with `queries`, in batches of one query each (where
/// `environment` gives no other `BATCH_SIZE`).
struct Case {
    program: &'static str,
    options: &'static [&'static str],
    outfmt: &'static str,
    environment: &'static [(&'static str, &'static str)],
    subjects: Vec<(String, &'static str)>,
    queries: Vec<String>,
}

/// Subjects `x0` to `x257`, all `filler` but `x1` and `x257`: NCBI's header cache keeps the records
/// of `x1` and `x257` in one slot.
fn subjects(
    filler: &'static str,
    x1: (&str, &'static str),
    x257: (&str, &'static str),
) -> Vec<(String, &'static str)> {
    (0..258)
        .map(|i| {
            let (title, letters) = match i {
                1 => x1,
                257 => x257,
                _ => ("f", filler),
            };
            (format!("x{i} {title}"), letters)
        })
        .collect()
}

impl Case {
    fn write(&self, dir: &Path) -> (PathBuf, PathBuf) {
        let nucleotide = !matches!(
            self.program,
            "blastp" | "psiblast" | "deltablast" | "blastx"
        );
        let mut fasta = String::new();
        for (title, letters) in &self.subjects {
            fasta.push_str(&format!(">{title}\n{letters}\n"));
        }
        let (input, db, query) = (dir.join("s.fa"), dir.join("s"), dir.join("q.fa"));
        std::fs::write(&input, fasta).unwrap();
        let made = losat("makeblastdb")
            .args(["-dbtype", if nucleotide { "nucl" } else { "prot" }])
            .args(["-blastdb_version", "4", "-in"])
            .arg(&input)
            .arg("-out")
            .arg(&db)
            .output()
            .unwrap();
        assert!(
            made.status.success(),
            "{}",
            String::from_utf8_lossy(&made.stderr)
        );
        let headers = dir.join(if nucleotide { "s.nhr" } else { "s.phr" });
        let mut bytes = std::fs::read(&headers).unwrap();
        let at = bytes.windows(4).position(|at| at == b"QZQZ").unwrap();
        bytes[at + 1] = 0xe9;
        std::fs::write(&headers, bytes).unwrap();
        let mut text = String::new();
        for (i, letters) in self.queries.iter().enumerate() {
            text.push_str(&format!(">Q{}\n{letters}\n", i + 1));
        }
        std::fs::write(&query, text).unwrap();
        (query, db)
    }

    /// Checks that the search writes `rows` (the first two fields of each: query and subject) and
    /// NCBI's post `count` times: of the title `title`, whose byte 0xE9 is at `byte`.
    fn check(&self, name: &str, rows: &[&str], posts: (usize, usize, &str)) {
        self.check_end(name, rows, posts, None);
    }

    /// [`Case::check`] of a search that ends with LOSAT's refusal `refusal`, where one is given,
    /// after those rows and posts, or well.
    fn check_end(
        &self,
        name: &str,
        rows: &[&str],
        (count, byte, title): (usize, usize, &str),
        refusal: Option<&str>,
    ) {
        let dir =
            std::env::temp_dir().join(format!("losat-score0-title-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (query, db) = self.write(&dir);
        let output = losat(self.program)
            .env("BATCH_SIZE", "1")
            // BLASTP: one search a batch; the default searches these few letters in one.
            .env("LOSAT_X_BPQBLOCK", "1")
            .envs(self.environment.iter().copied())
            .arg("-query")
            .arg(&query)
            .arg("-db")
            .arg(&db)
            .args(self.options)
            .args(["-outfmt", self.outfmt])
            .output()
            .unwrap();
        let (before, after) = title.split_once('?').unwrap();
        let mut post = format!(
            "Error: (803.7) [{}] Blast-def-line-set.E.title\n\
             Bad char [0xE9] in string at byte {byte}\n{before}",
            self.program
        )
        .into_bytes();
        post.push(0xe9);
        post.extend_from_slice(after.as_bytes());
        post.push(b'\n');
        let mut want = Vec::new();
        if self.program == "psiblast" {
            want.extend_from_slice(
                b"Warning: [psiblast] Examining 5 or more matches is recommended\n",
            );
        }
        want.extend(post.repeat(count));
        if let Some(refusal) = refusal {
            want.extend_from_slice(format!("Error: {refusal}\n").as_bytes());
        }
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&want),
            "{name}"
        );
        assert_eq!(output.stderr, want, "{name}");
        let code = i32::from(refusal.is_some());
        assert_eq!(output.status.code(), Some(code), "{name}");
        let stdout = String::from_utf8(output.stdout).unwrap();
        let named: Vec<String> = stdout
            .lines()
            .map(|row| row.split('\t').take(2).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(named, rows, "{name}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

const PROTEIN: &[&str] = &["-evalue", "1e4", "-seg", "no"];
const BLASTN: &[&str] = &["-task", "blastn", "-evalue", "1e6", "-dust", "no"];
/// `x1` of the BLASTN cases, whose last 30 letters are N, and the bases that `makeblastdb` stores
/// for them: a hit there scores 0 in the traceback.
const HALF_N: &str = "ACGTTGCATCCGATAGGCTTACGATCCGTANNNNNNNNNNNNNNNNNNNNNNNNNNNNNN";
const STORED: &str = "CTATTAAAGGGGATAGCGTATTAAGGAACA";

const CLEAN: &str = "cleanC";
const POSTS: &str = "postQZQZP";
const ZERO: &str = "zeroQZQZP";

/// A subject of 20 letters that a query aligns whole.
const Z: &str = "TTGACCGTAAGCTCTGACGG";

/// LOSAT's refusals of a title that posts: the record of its slot depends on a load of x257 that
/// NCBI makes or not, and the run's loads are not modelled.
const HELD_OR_NOT: &str = "database sequence 1 has a stored title with a byte outside ' ' to '~' (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the definition line), in a query batch whose prefetch LOSAT does not model: NCBI's data source may still hold the sequence 257 from a batch before, whose load would read the header record that takes the same slot of the volume's cache; this is not supported by LOSAT's BLASTN";
const NOT_MODELLED: &str = "database sequence 1 has a stored title with a byte outside ' ' to '~' (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the definition line); this is not supported by LOSAT's BLASTN";

/// `count` posts of the title of `x1` ([`ZERO`]).
fn x1_posts(count: usize) -> (usize, usize, &'static str) {
    (count, 20, "x1 zeroQ?QZP")
}

// Q1's one subject x1 has score 0 alone, and Q2 aligns x1 and x257, whose title posts, in the next
// batch: at Q2's Seq-align and at both reads of its prefetch, where x1's record, which the batch
// before did not load, takes the slot of x257's. Two posts where Q1's batch loads x1.
const NEXT_BATCH_ROWS: [&str; 2] = ["Q2 x1", "Q2 x257"];
const NEXT_BATCH_POSTS: (usize, usize, &str) = (3, 22, "x257 postQ?QZP");

#[test]
fn the_batch_after_a_subject_with_score_0_alone_loads_it_blastp() {
    for (name, q1, x1) in [
        ("p3a", "GGGGAGGGGGGDIV", "GGGGGSGGGGKKIHGLDDDG"),
        ("p3b", "LLLILLV", "LLLLILLAYCKDAR"),
    ] {
        Case {
            program: "blastp",
            options: PROTEIN,
            outfmt: "6",
            environment: &[],
            subjects: subjects("GG", (CLEAN, x1), (POSTS, "HCDWNN")),
            queries: vec![q1.into(), format!("{x1}HCDWNN")],
        }
        .check(name, &NEXT_BATCH_ROWS, NEXT_BATCH_POSTS);
    }
}

#[test]
fn the_batch_after_a_subject_with_score_0_alone_loads_it_tblastn() {
    Case {
        program: "tblastn",
        options: PROTEIN,
        outfmt: "6",
        environment: &[],
        subjects: subjects(
            "NNN",
            (CLEAN, "GGTGGTGGTGGTGGTTCGGGAAGAACCACGGTCTG"),
            (POSTS, "GACAACCACTGCGACTGGAAC"),
        ),
        queries: vec!["GGGGGA".into(), "GKNHGCWN".into()],
    }
    .check("t3", &NEXT_BATCH_ROWS, NEXT_BATCH_POSTS);
}

#[test]
fn the_batch_after_a_subject_with_score_0_alone_loads_it_blastn() {
    Case {
        program: "blastn",
        options: BLASTN,
        outfmt: "6",
        environment: &[],
        subjects: subjects("GG", (CLEAN, HALF_N), (POSTS, Z)),
        queries: vec![STORED.into(), format!("{}{Z}", &HALF_N[..30])],
    }
    .check("n4", &NEXT_BATCH_ROWS, NEXT_BATCH_POSTS);
}

// A subject with score 0 alone posts at the one read of its id, although no report shows it.
#[test]
fn a_subject_with_score_0_alone_posts_its_title_once_blastp() {
    Case {
        program: "blastp",
        options: PROTEIN,
        outfmt: "6",
        environment: &[],
        subjects: vec![(format!("x0 {ZERO}"), "LLLLLILLAY")],
        queries: vec!["VLILLLLLLILLVL".into()],
    }
    .check("p1", &[], (1, 20, "x0 zeroQ?QZP"));
    Case {
        program: "blastp",
        options: PROTEIN,
        outfmt: "6",
        environment: &[],
        subjects: subjects("GG", (ZERO, "GGGGGSGGGGKKIHGLDDDG"), (CLEAN, "HCDWNN")),
        queries: vec!["GGGGAGGGGGGDIV".into()],
    }
    .check("p3a_x1bad", &[], x1_posts(1));
}

#[test]
fn a_subject_with_score_0_alone_posts_its_title_once_tblastn() {
    Case {
        program: "tblastn",
        options: PROTEIN,
        outfmt: "6",
        environment: &[],
        subjects: subjects(
            "NNN",
            (ZERO, "GGTGGTGGTGGTGGTTCGGGAAGAACCACGGTCTG"),
            (CLEAN, "GACAACCACTGCGACTGGAAC"),
        ),
        queries: vec!["GGGGGA".into()],
    }
    .check("t3_x1bad", &[], x1_posts(1));
}

#[test]
fn a_subject_with_score_0_alone_posts_its_title_once_blastn() {
    Case {
        program: "blastn",
        options: BLASTN,
        outfmt: "6",
        environment: &[],
        subjects: subjects(
            "GG",
            (ZERO, HALF_N),
            (CLEAN, "TTGACCGTAAGCTCTGACGGATCAATCGCA"),
        ),
        queries: vec![STORED.into()],
    }
    .check("n3_x1bad", &[], x1_posts(1));
}

/// BLASTN in two batches: Q1 meets x1 and aligns x257, whose loads take the slot of x1's record,
/// and Q2 meets x1 again.
fn two_batches(outfmt: &'static str, environment: &'static [(&'static str, &'static str)]) -> Case {
    Case {
        program: "blastn",
        options: BLASTN,
        outfmt,
        environment,
        subjects: subjects("GG", (ZERO, HALF_N), (CLEAN, Z)),
        queries: vec![format!("{STORED}{Z}"), STORED.into()],
    }
}

// Where Q1's batch loads x257 the title posts again in Q2's. LOSAT does not model whether a
// prefetch with a positive `PRE_FETCH_SEQS_LIMIT` loads it (NCBI: 2 posts) and refuses Q2's read.
#[test]
fn a_title_posts_again_after_a_load_took_its_slot_blastn() {
    two_batches("6", &[]).check("pfl_no", &["Q1 x257"], x1_posts(2));
    two_batches("6", &[("PRE_FETCH_SEQS_LIMIT", "1000")]).check_end(
        "pfl_1000",
        &["Q1 x257"],
        x1_posts(1),
        Some(NOT_MODELLED),
    );
}

// No prefetch and rows that read nothing of the subject: nothing loads x257.
#[test]
fn a_title_posts_once_where_no_batch_loads_a_subject_blastn() {
    let limits: [(_, &[_]); 2] = [
        ("pfl_0", &[("PRE_FETCH_SEQS_LIMIT", "0")]),
        ("pfl_below_0", &[("PRE_FETCH_SEQS_LIMIT", "-1")]),
    ];
    for (name, environment) in limits {
        two_batches("6 evalue bitscore", environment).check(name, &["2.08e-08 37.4"], x1_posts(1));
    }
}

// The same with a reported subject whose own title posts: the Seq-align of the first batch reads
// it, in the five programs.
#[test]
fn a_reported_title_posts_once_where_no_batch_loads_a_subject() {
    const P: &str = "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEV";
    const N: &str = "ATGAAATGGGTGACCTTCATCTCTCTGCTGTTCCTGTTCTCTTCTGCTTACTCTCGTGGTGTGTTCCGTCGTGACGCTCACAAATCTGAAGTGGCTCACCGTTTCAAAGACCTGGGTGAAGAAAACTTCAAAGCTCTGGTGCTGATCGCTTTCGCTCAGTACCTGCAGCAGTGCCCGTTCGAAGACCACGTGAAACTGGTGAACGAAGTG";
    for (program, subject, query, row) in [
        ("blastp", P, P, "3.20e-53 145"),
        ("blastx", P, N, "3.56e-53 145"),
        ("tblastn", N, P, "3.46e-53 145"),
        ("tblastx", N, N, "8.72e-48 168"),
        ("blastn", N, N, "3.28e-113 388"),
    ] {
        Case {
            program,
            options: &["-max_hsps", "1"],
            outfmt: "6 evalue bitscore",
            environment: &[("PRE_FETCH_SEQS_LIMIT", "0")],
            subjects: vec![("x0 QZQZ a".into(), subject), ("x1 b".into(), "GG")],
            queries: vec![query.into(), query.into()],
        }
        .check(
            &format!("reported_0_{program}"),
            &[row, row],
            (1, 17, "x0 Q?QZ a"),
        );
    }
}

// PSIBLAST makes the Seq-aligns before its formatter's cut: x257, which `-max_target_seqs` cuts
// from Q2's report, takes the slot of x1's record, and the title posts again at Q3.
#[test]
fn a_title_posts_again_after_a_cut_subject_took_its_slot_psiblast() {
    let zero = "GGGGAGGGGGGDIV";
    let mut subjects = subjects(
        "GG",
        (ZERO, "GGGGGSGGGGKKIHGLDDDG"),
        (CLEAN, "HCDWNNHCWKDE"),
    );
    subjects[5].1 = "HCDWNNHCWKDEHC";
    Case {
        program: "psiblast",
        options: &[
            "-evalue",
            "1e4",
            "-seg",
            "no",
            "-max_target_seqs",
            "1",
            "-num_iterations",
            "1",
        ],
        outfmt: "6",
        environment: &[],
        subjects,
        queries: vec![zero.into(), "HCDWNNHCWKDEHC".into(), zero.into()],
    }
    .check("psiblast_m1_3", &["Q2 x5"], x1_posts(2));
}

// Where the load of x257 is open, the last batch still ends as NCBI's (`unsA_lo`), and a batch
// that then reads the title is refused: NCBI's data source holds x257 from Q1's batch or not, by
// the addresses of its objects (`uns_lo`: 2 posts, and 1 where x258 to x266 take the place of x2
// to x10).
#[test]
fn a_title_whose_slot_an_open_load_may_take_is_refused_blastn() {
    let meets_both = format!("{STORED}{Z}");
    // Q1's batch loads x257 and x2 to x10, and Q2's x100 to x104: 15 released sequences, more than
    // the 10 that NCBI's data source keeps.
    let (w, v) = ("GATTACAGGCTCAATGCCTG", "CCAGTGTCATTCGGACTTGA");
    let mut many = subjects("GG", (ZERO, HALF_N), (CLEAN, Z));
    many.extend((258..268).map(|i| (format!("x{i} f"), "GG")));
    for (at, letters) in (2..=10).map(|i| (i, w)).chain((100..=104).map(|i| (i, v))) {
        many[at].1 = letters;
    }
    let rows: Vec<String> = [257]
        .into_iter()
        .chain((2..=10).rev())
        .map(|i| format!("Q1 x{i}"))
        .chain((100..=104).rev().map(|i| format!("Q2 x{i}")))
        .chain(["Q3 x257".to_string()])
        .collect();
    let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
    let batches = |last: &[&str]| Case {
        program: "blastn",
        options: BLASTN,
        outfmt: "6",
        environment: &[],
        subjects: many.clone(),
        queries: [format!("{Z}{w}"), v.into(), meets_both.clone()]
            .into_iter()
            .chain(last.iter().map(|query| query.to_string()))
            .collect(),
    };
    batches(&[]).check("unsA_lo", &rows, x1_posts(1));
    batches(&[STORED]).check_end("uns_lo", &rows, x1_posts(1), Some(HELD_OR_NOT));
}

// DELTABLAST makes the Seq-aligns of all of a batch's queries before the batch's one prefetch:
// the load of x257 (Q1) comes after Q2's read of x1 and may take its slot (LOSAT does not model
// deltablast's loads), so Q3's read in the next batch is refused, after the rows of the batch
// before (NCBI: a second post there).
#[test]
fn a_title_is_refused_after_a_load_of_its_batch_deltablast() {
    delta_batches(
        &[("BATCH_SIZE", "20")],
        &[DELTA_BOTH, DELTA_ZERO, DELTA_ZERO],
    )
    .check_end(
        "delta_batch_of_two",
        &["Q1 x5", "Q1 x257"],
        x1_posts(1),
        Some(&NOT_MODELLED.replace("BLASTN", "DELTABLAST")),
    );
}

// And both queries' reads of x1 follow each other where Q1 meets it too, after x257.
#[test]
fn a_title_posts_once_in_a_batch_whose_loads_follow_its_reads_deltablast() {
    let both = format!("{DELTA_ZERO}NNNNN{DELTA_BOTH}");
    delta_batches(&[("BATCH_SIZE", "200")], &[&both, DELTA_ZERO]).check(
        "delta_one_batch",
        &["Q1 x5", "Q1 x5", "Q1 x257"],
        x1_posts(1),
    );
}

/// A query that aligns x5 and x257 of [`delta_batches`], and one that meets x1 with score 0 alone.
const DELTA_BOTH: &str = "HCDWNNHCWKDEHC";
const DELTA_ZERO: &str = "KERRKKRKKKKRK";

/// DELTABLAST with the batch size of `environment`.
fn delta_batches(environment: &'static [(&'static str, &'static str)], queries: &[&str]) -> Case {
    let mut subjects = subjects("GG", (ZERO, "RKKEKREREKRRKKEKKKQ"), (CLEAN, "HCDWNNHCWKDE"));
    subjects[5].1 = DELTA_BOTH;
    Case {
        program: "deltablast",
        options: &[
            "-evalue",
            "1e6",
            "-seg",
            "no",
            "-rpsdb",
            concat!(env!("CARGO_MANIFEST_DIR"), "/tests/db_search/dlz/dg"),
        ],
        outfmt: "6",
        environment,
        subjects,
        queries: queries.iter().map(|query| query.to_string()).collect(),
    }
}
