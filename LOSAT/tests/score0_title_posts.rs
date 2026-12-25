//! The title posts of a subject whose HSPs of a query all have score 0, which a large `-evalue`
//! keeps (PR #2201, review r21): NCBI BLAST+ 2.17.0 reads its id, and so its title, once where it
//! makes the query's Seq-aligns, makes none of it (blast_seqalign.cpp:672-674, 1485-1490), and its
//! batch's prefetch does not load it (blast_app_util.cpp:673-678). A title with a byte outside
//! ' ' to '~' posts `803.7` at each read. The counts are NCBI's, frozen on ws on 2026-12-26 from
//! databases made with its `makeblastdb`.

use std::path::{Path, PathBuf};
use std::process::Command;

fn losat(program: &str) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command.env_remove("BLASTDB").env_remove("BATCH_SIZE");
    command.arg(program);
    command
}

/// A search of a version 4 database of `subjects` (title and letters; `QZQZ` in a title becomes
/// `Q\xE9QZ` in the header file) with `queries`, in batches of one query each.
struct Case {
    program: &'static str,
    options: &'static [&'static str],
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
        let nucleotide = self.program != "blastp";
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

    /// Checks that the search writes `rows` (query and subject of each) and NCBI's post `count`
    /// times: of the title `title`, whose byte 0xE9 is at `byte`.
    fn check(&self, name: &str, rows: &[&str], (count, byte, title): (usize, usize, &str)) {
        let dir =
            std::env::temp_dir().join(format!("losat-score0-title-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (query, db) = self.write(&dir);
        let output = losat(self.program)
            .env("BATCH_SIZE", "1")
            // BLASTP: one search a batch; the default searches these few letters in one.
            .env("LOSAT_X_BPQBLOCK", "1")
            .arg("-query")
            .arg(&query)
            .arg("-db")
            .arg(&db)
            .args(self.options)
            .args(["-outfmt", "6"])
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
        let want = post.repeat(count);
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&want),
            "{name}"
        );
        assert_eq!(output.stderr, want, "{name}");
        assert_eq!(output.status.code(), Some(0), "{name}");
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

// Q1's one subject x1 has score 0 alone, and Q2 aligns x1 and x257, whose title posts, in the next
// batch: at Q2's Seq-align and at both reads of its prefetch, where x1's record, which the batch
// before did not load, takes the slot of x257's. Two posts where Q1's batch loads x1.
#[test]
fn the_batch_after_a_subject_with_score_0_alone_loads_it() {
    let rows = ["Q2 x1", "Q2 x257"];
    let posts = (3, 22, "x257 postQ?QZP");
    for (name, q1, x1) in [
        ("p3a", "GGGGAGGGGGGDIV", "GGGGGSGGGGKKIHGLDDDG"),
        ("p3b", "LLLILLV", "LLLLILLAYCKDAR"),
    ] {
        Case {
            program: "blastp",
            options: PROTEIN,
            subjects: subjects("GG", (CLEAN, x1), (POSTS, "HCDWNN")),
            queries: vec![q1.into(), format!("{x1}HCDWNN")],
        }
        .check(name, &rows, posts);
    }
    Case {
        program: "tblastn",
        options: PROTEIN,
        subjects: subjects(
            "NNN",
            (CLEAN, "GGTGGTGGTGGTGGTTCGGGAAGAACCACGGTCTG"),
            (POSTS, "GACAACCACTGCGACTGGAAC"),
        ),
        queries: vec!["GGGGGA".into(), "GKNHGCWN".into()],
    }
    .check("t3", &rows, posts);
    let z = "TTGACCGTAAGCTCTGACGG";
    Case {
        program: "blastn",
        options: BLASTN,
        subjects: subjects("GG", (CLEAN, HALF_N), (POSTS, z)),
        queries: vec![STORED.into(), format!("{}{z}", &HALF_N[..30])],
    }
    .check("n4", &rows, posts);
}

// A subject with score 0 alone posts at the one read of its id, although no report shows it.
#[test]
fn a_subject_with_score_0_alone_posts_its_title_once() {
    Case {
        program: "blastp",
        options: PROTEIN,
        subjects: vec![(format!("x0 {ZERO}"), "LLLLLILLAY")],
        queries: vec!["VLILLLLLLILLVL".into()],
    }
    .check("p1", &[], (1, 20, "x0 zeroQ?QZP"));
    let posts = (1, 20, "x1 zeroQ?QZP");
    Case {
        program: "blastp",
        options: PROTEIN,
        subjects: subjects("GG", (ZERO, "GGGGGSGGGGKKIHGLDDDG"), (CLEAN, "HCDWNN")),
        queries: vec!["GGGGAGGGGGGDIV".into()],
    }
    .check("p3a_x1bad", &[], posts);
    Case {
        program: "tblastn",
        options: PROTEIN,
        subjects: subjects(
            "NNN",
            (ZERO, "GGTGGTGGTGGTGGTTCGGGAAGAACCACGGTCTG"),
            (CLEAN, "GACAACCACTGCGACTGGAAC"),
        ),
        queries: vec!["GGGGGA".into()],
    }
    .check("t3_x1bad", &[], posts);
    Case {
        program: "blastn",
        options: BLASTN,
        subjects: subjects(
            "GG",
            (ZERO, HALF_N),
            (CLEAN, "TTGACCGTAAGCTCTGACGGATCAATCGCA"),
        ),
        queries: vec![STORED.into()],
    }
    .check("n3_x1bad", &[], posts);
}
