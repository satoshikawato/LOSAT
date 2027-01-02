//! The title posts of a subject whose HSPs of a query all have score 0, which a large `-evalue`
//! keeps (PR #2201, review r21): NCBI BLAST+ 2.17.0 reads its id, and so its title, once where it
//! makes the query's Seq-aligns, makes none of it (blast_seqalign.cpp:672-674, 1485-1490), and its
//! batch's prefetch does not load it (blast_app_util.cpp:673-678). A title with a byte outside
//! ' ' to '~' posts `803.7` at each read. The counts are NCBI's, frozen on ws on 2026-12-26 from
//! databases made with its `makeblastdb`. LOSAT refuses a later batch that reads such a title where
//! its header record may have left its slot of the volume's cache of 256 records or not. The
//! tests with `after_a_throw` are of a title that no load of its batch reads, after a subject whose
//! lookup throws; those with `volumes` are of subjects whose lookups give another sequence.

use crate::support::{makeblastdb, scratch, test_file, LosatCommand};
use std::path::{Path, PathBuf};
use std::process::Command;

fn losat(program: &str) -> Command {
    let mut command = crate::support::losat();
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
    /// The letters of the records `Q1`, `Q2`, ..., or a whole record (`>` first).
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

/// Puts the byte 0xE9 in the place of the first `Z` of the first `QZQZ` in the header file `headers`.
fn put_byte_e9(headers: &Path) {
    let mut bytes = std::fs::read(headers).unwrap();
    if let Some(at) = bytes.windows(4).position(|at| at == b"QZQZ") {
        bytes[at + 1] = 0xe9;
        std::fs::write(headers, bytes).unwrap();
    }
}

/// The database `dir/s` of `subjects` (title and letters), made with `options`: `QZQZ` in a title,
/// where one has it, becomes `Q\xE9QZ` in the header file.
fn make_db(
    dir: &Path,
    nucleotide: bool,
    options: &[&str],
    subjects: &[(String, impl AsRef<str>)],
) -> PathBuf {
    let mut fasta = String::new();
    for (title, letters) in subjects {
        fasta.push_str(&format!(">{title}\n{}\n", letters.as_ref()));
    }
    let (input, db) = (dir.join("s.fa"), dir.join("s"));
    std::fs::write(&input, fasta).unwrap();
    let dbtype = if nucleotide { "nucl" } else { "prot" };
    makeblastdb(&input, dbtype, &db, options);
    let headers = dir.join(if nucleotide { "s.nhr" } else { "s.phr" });
    put_byte_e9(&headers);
    db
}

/// NCBI's post, by `program`, of the title `title`, whose byte 0xE9 (`?`) is at `byte`.
fn title_post(program: &str, byte: usize, title: &str) -> Vec<u8> {
    let (before, after) = title.split_once('?').unwrap();
    let mut post = format!(
        "Error: (803.7) [{program}] Blast-def-line-set.E.title\n\
         Bad char [0xE9] in string at byte {byte}\n{before}"
    )
    .into_bytes();
    post.push(0xe9);
    post.extend_from_slice(after.as_bytes());
    post.push(b'\n');
    post
}

impl Case {
    fn write(&self, dir: &Path) -> (PathBuf, PathBuf) {
        let nucleotide = !matches!(
            self.program,
            "blastp" | "psiblast" | "deltablast" | "blastx"
        );
        let db = make_db(dir, nucleotide, &["-blastdb_version", "4"], &self.subjects);
        (self.write_queries(dir), db)
    }

    fn write_queries(&self, dir: &Path) -> PathBuf {
        let query = dir.join("q.fa");
        let mut text = String::new();
        for (i, letters) in self.queries.iter().enumerate() {
            match letters.starts_with('>') {
                true => text.push_str(letters),
                false => text.push_str(&format!(">Q{}\n{letters}\n", i + 1)),
            }
        }
        std::fs::write(&query, text).unwrap();
        query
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
        posts: (usize, usize, &str),
        refusal: Option<&str>,
    ) {
        let dir = scratch(&format!("losat-score0-title-{name}"));
        let (query, db) = self.write(&dir);
        self.check_search(name, (&query, db.as_os_str()), rows, posts, refusal);
    }

    /// The search of the database or list of databases `db` with the queries of the file `query`.
    fn search(&self, query: &Path, db: &std::ffi::OsStr) -> std::process::Output {
        losat(self.program)
            .env("BATCH_SIZE", "1")
            // BLASTP: one search a batch; the default searches these few letters in one.
            .env("LOSAT_X_BPQBLOCK", "1")
            .envs(self.environment.iter().copied())
            .arg("-query")
            .arg(query)
            .arg("-db")
            .arg(db)
            .args(self.options)
            .args(["-outfmt", self.outfmt])
            .output()
            .unwrap()
    }

    /// [`Case::check_end`] of [`Case::search`]; the rows of a table alone.
    fn check_search(
        &self,
        name: &str,
        (query, db): (&Path, &std::ffi::OsStr),
        rows: &[&str],
        (count, byte, title): (usize, usize, &str),
        refusal: Option<&str>,
    ) {
        let output = self.search(query, db);
        let post = title_post(self.program, byte, title);
        let mut want = Vec::new();
        if self.program == "psiblast" && self.options.contains(&"-max_target_seqs") {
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
        if !self.outfmt.starts_with('6') {
            return;
        }
        let stdout = String::from_utf8(output.stdout).unwrap();
        let named: Vec<String> = stdout
            .lines()
            .map(|row| row.split('\t').take(2).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(named, rows, "{name}");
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

/// The codons that the BLASTX and RPSTBLASTN cases use for the letters of `protein`.
fn codons(protein: &str) -> String {
    let codon = |letter| match letter {
        'A' => "GCA",
        'C' => "TGC",
        'D' => "GAC",
        'E' => "GAA",
        'G' => "GGA",
        'H' => "CAC",
        'I' => "ATA",
        'K' => "AAA",
        'L' => "CTA",
        'N' => "AAC",
        'S' => "TCA",
        'V' => "GTA",
        'W' => "TGG",
        _ => panic!("no codon of {letter}"),
    };
    protein.chars().map(codon).collect()
}

// BLASTX: the one read of such a subject's id posts its title, and takes the slot of another
// title: Q1 and Q3 align x257, whose title posts, at the Seq-align and at the prefetch's load
// (once more in Q3's batch, where Q2's subject x1 has taken the slot).
#[test]
fn a_subject_with_score_0_alone_posts_its_title_once_blastx() {
    let zero = codons("VLILLLLLLILLVL");
    Case {
        program: "blastx",
        options: PROTEIN,
        outfmt: "6",
        environment: &[],
        subjects: vec![(format!("x0 {ZERO}"), "LLLLLILLAY")],
        queries: vec![zero.clone()],
    }
    .check("bx_p1", &[], (1, 20, "x0 zeroQ?QZP"));
    let aligned = codons("HCDWNNHCWKDE");
    Case {
        program: "blastx",
        options: &["-evalue", "1e4", "-seg", "no", "-strand", "plus"],
        outfmt: "6",
        environment: &[],
        subjects: subjects("GG", (CLEAN, "LLLLLILLAY"), (POSTS, "HCDWNNHCWKDE")),
        queries: vec![aligned.clone(), zero, aligned],
    }
    .check("bx2_ev", &["Q1 x257", "Q3 x257"], (3, 22, "x257 postQ?QZP"));
}

// NCBI's reader error at that read is the run's: "BLAST Database error", exit status 2.
#[test]
fn a_missing_header_file_ends_a_search_with_score_0_alone_blastx() {
    let dir = scratch("losat-score0-nophr");
    let case = Case {
        program: "blastx",
        options: PROTEIN,
        outfmt: "6",
        environment: &[],
        subjects: vec![("x0 zero".into(), "LLLLLILLAY")],
        queries: vec![codons("VLILLLLLLILLVL")],
    };
    let (query, db) = case.write(&dir);
    std::fs::remove_file(dir.join("s.phr")).unwrap();
    let output = losat("blastx")
        .args(PROTEIN)
        .args(["-outfmt", "6", "-query"])
        .arg(&query)
        .arg("-db")
        .arg(&db)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(2), "{stderr}");
    assert!(stderr.contains("s.phr) not found."), "{stderr}");
    assert!(output.stdout.is_empty());
}

/// The profile database `dir/v{volume}` of a profile for each letter of `kinds`, `x{n}` with the
/// id `p{n}` from `first` on: `z` (whose title posts) and `y` meet the query [`PROFILE_ZERO`] with
/// score 0 alone, `a` aligns [`PROFILE_ALIGNED`], `m` meets neither.
fn make_profiles(dir: &Path, volume: usize, kinds: &str, first: usize) {
    let mut list = String::new();
    for (n, kind) in (first..).zip(kinds.chars()) {
        let (title, letters) = match kind {
            'z' => ("QZQZ a", "GGGGAGAGGGAGGGGAHK"),
            'y' => ("f", "GGGGAGAGGGAGGGGAHK"),
            'a' => ("f", PROFILE_ALIGNED),
            _ => ("f", "MMMMMMMMMMMM"),
        };
        let fasta = dir.join(format!("p{n}.fa"));
        std::fs::write(&fasta, format!(">x{n} {title}\n{letters}\n")).unwrap();
        let matrix = dir.join(format!("p{n}.smp"));
        losat("psiblast")
            .query(&fasta)
            .subject(&fasta)
            .args(["-num_iterations", "2", "-evalue", "10", "-seg", "no"])
            .args(["-inclusion_ethresh", "10", "-comp_based_stats", "0"])
            .arg("-out_pssm")
            .arg(&matrix)
            .ok();
        let text = std::fs::read_to_string(&matrix).unwrap();
        assert!(text.contains("\"Query_1\""), "{text}");
        let text = text.replace("\"Query_1\"", &format!("\"p{n}\""));
        std::fs::write(&matrix, text).unwrap();
        list.push_str(&format!("{}\n", matrix.display()));
    }
    let (input, db) = (dir.join("s.pn"), dir.join(format!("v{volume}")));
    std::fs::write(&input, list).unwrap();
    losat("makeprofiledb")
        .args(["-dbtype", "rps", "-title", "t"])
        .args(["-threshold", "9.82", "-scale", "100"])
        .arg("-in")
        .arg(&input)
        .arg("-out")
        .arg(&db)
        .ok();
    let headers = db.with_extension("phr");
    put_byte_e9(&headers);
}

const PROFILE_ZERO: &str = "GGGDDGGGKGGSS";
const PROFILE_ALIGNED: &str = "HCDWNNHCWKDEHC";

/// A search of the profile volumes `volumes` ([`make_profiles`]), named by an alias file with the
/// lines `ranges`.
struct Profiles {
    volumes: &'static [&'static str],
    ranges: &'static str,
    options: &'static [&'static str],
    queries: &'static [&'static str],
    /// The title that posts twice.
    title: &'static str,
    /// The rows of rpsblast and of rpstblastn (`None`: not run).
    rows: [Option<&'static [&'static str]>; 2],
}

impl Profiles {
    /// Checks NCBI's rows and posts; with `headers` false, its error of the first volume's title
    /// file, which is not there.
    fn check(&self, name: &str, headers: bool) {
        let dir = scratch(&format!("losat-score0-rps-{name}"));
        let (mut first, mut list) = (0, String::new());
        for (volume, kinds) in self.volumes.iter().enumerate() {
            make_profiles(&dir, volume, kinds, first);
            first += kinds.len();
            list.push_str(&format!(" v{volume}"));
        }
        let alias = format!("TITLE t\nDBLIST{list}\n{}\n", self.ranges);
        std::fs::write(dir.join("s.pal"), alias).unwrap();
        if !headers {
            std::fs::remove_file(dir.join("v0.phr")).unwrap();
        }
        let db = dir.join("s");
        for (program, rows) in ["rpsblast", "rpstblastn"].into_iter().zip(self.rows) {
            let Some(rows) = rows else {
                continue;
            };
            let translated = program == "rpstblastn";
            let letters = |query: &&str| match translated {
                true => codons(query),
                false => query.to_string(),
            };
            let case = Case {
                program,
                options: self.options,
                outfmt: "6",
                environment: &[],
                subjects: Vec::new(),
                queries: self.queries.iter().map(letters).collect(),
            };
            let query = case.write_queries(&dir);
            if headers {
                let posts = (2, 17, self.title);
                case.check_search(name, (&query, db.as_os_str()), rows, posts, None);
                continue;
            }
            let output = case.search(&query, db.as_os_str());
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(2), "{name}: {stderr}");
            assert!(stderr.contains("v0.phr) not found."), "{name}: {stderr}");
        }
    }
}

const RPS: &[&str] = &["-evalue", "1e6", "-seg", "no"];

// rpsblast and rpstblastn open the volumes anew for each batch, so the title posts in each batch
// that meets it, and read the ids of each volume's subjects before the volumes are merged. NCBI's
// counts, here and below (its 2.17.0 on 2026-12-30, on the databases of its makeprofiledb).
#[test]
fn a_profile_with_score_0_alone_posts_its_title_in_each_batch() {
    Profiles {
        volumes: &["mza"],
        ranges: "",
        options: RPS,
        queries: &[PROFILE_ZERO, PROFILE_ZERO],
        title: "x1 Q?QZ a",
        rows: [Some(&[]), Some(&["Q1 p0", "Q2 p0"])],
    }
    .check("one", true);
    Profiles {
        volumes: &["mz", "ya"],
        ranges: "",
        options: RPS,
        queries: &[PROFILE_ZERO, PROFILE_ALIGNED, PROFILE_ZERO],
        title: "x1 Q?QZ a",
        rows: [Some(&["Q2 p3"]), Some(&["Q1 p0", "Q2 p3", "Q3 p0"])],
    }
    .check("two", true);
}

// NCBI reads the header of such a profile also where the alias file's range leaves it out.
// (rpstblastn is not run over the first: it aligns a profile out of the range there, where NCBI
// crashes: PD-LOSAT-NCBI-DEFECTS #2788.)
#[test]
fn a_profile_out_of_the_range_with_score_0_alone_posts_its_title() {
    let first = Profiles {
        volumes: &["mza"],
        ranges: "FIRST_OID 3",
        options: RPS,
        queries: &[PROFILE_ZERO, PROFILE_ZERO],
        title: "x1 Q?QZ a",
        rows: [Some(&[]), None],
    };
    first.check("first", true);
    first.check("first-nophr", false);
    Profiles {
        volumes: &["ya", "mz"],
        ranges: "LAST_OID 3",
        title: "x3 Q?QZ a",
        rows: [Some(&[]), Some(&["Q1 p2", "Q2 p2"])],
        ..first
    }
    .check("last", true);
}

// No report shows such a profile, so a query with its id does not stop the run.
#[test]
fn a_profile_with_score_0_alone_may_have_the_id_of_a_query() {
    Profiles {
        volumes: &["mz", "ya"],
        ranges: "",
        options: &[
            "-evalue",
            "1e6",
            "-seg",
            "no",
            "-parse_deflines",
            "-query_loc",
            "1-13",
        ],
        queries: &[">lcl|p2\nGGGDDGGGKGGSS\n", ">lcl|p1\nGGGDDGGGKGGSS\n"],
        title: "x1 Q?QZ a",
        rows: [Some(&[]), None],
    }
    .check("ids", true);
}

// deltablast's PSSM takes the Seq-aligns of its domain search, so none of a domain (`CDD:197513`, OID 2
// of 0 to 2) that meets the query with score 0 alone, whatever the range includes (cdd_pssm_input.cpp:335-376).
// NCBI's rows (2.17.0 on 2026-12-30), the same with and without the range.
#[test]
fn a_domain_with_score_0_alone_is_not_in_the_pssm_deltablast() {
    let root = test_file("db_search/delta");
    let dir = scratch("losat-score0-delta");
    let query = dir.join("q.fa");
    std::fs::write(&query, ">q\nMYTTTMMTMTNTTTMWTTTQTTWSMMTETTETTTTPTATS\n").unwrap();
    let domains = root.join("deltatest");
    let text = format!("TITLE t\nDBLIST {}\nLAST_OID 2\n", domains.display());
    std::fs::write(dir.join("range.pal"), text).unwrap();
    let expected = [
        "BDT63086.1 45 0.31",
        "BDT63125.1 43 0.65",
        "BDT61743.1 40 2.0",
        "BDT63553.1 36 7.3",
        "BDU62183.1 36 7.4",
        "BDU62159.1 35 8.4",
        "BDU62149.1 34 13",
        "BDT63503.1 33 17",
        "BDT63503.1 28 92",
        "BDU62192.1 33 19",
        "BDU62200.1 32 29",
        "BDV50176.1 32 29",
        "BDU62172.1 31 37",
        "BDU62209.1 31 39",
        "BDU62184.1 30 57",
        "BDT63104.1 29 66",
        "BDT63132.1 28 86",
        "BDV50184.1 28 88",
        "BDT61751.1 28 119",
        "BDV50210.1 27 130",
        "BDT63537.1 27 136",
        "BDU62161.1 26 184",
        "BDT63075.1 26 212",
        "BDV50166.1 26 225",
        "BDV50166.1 26 225",
        "BDU62125.1 26 229",
        "BDT63542.1 26 242",
        "BDT61758.1 22 756",
    ];
    for domains in [domains, dir.join("range")] {
        let output = losat("deltablast")
            .arg("-query")
            .arg(&query)
            .arg("-db")
            .arg(root.join("dbs"))
            .arg("-rpsdb")
            .arg(&domains)
            .args(["-domain_inclusion_ethresh", "1e6", "-evalue", "1e3"])
            .args(["-outfmt", "6 sseqid score evalue"])
            .output()
            .unwrap();
        let what = domains.display();
        let errors = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{what}: {errors}");
        let got = String::from_utf8_lossy(&output.stdout).replace('\t', " ");
        assert_eq!(got.lines().collect::<Vec<_>>(), expected, "{what}");
    }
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

/// The letters of the second record of `file` (under `tests/db_search/`).
fn second_record(file: &str) -> String {
    let path = test_file("db_search").join(file);
    let text = std::fs::read_to_string(path).unwrap();
    let mut records = text.lines().skip_while(|line| !line.starts_with('>'));
    records.next();
    records
        .skip_while(|line| !line.starts_with('>'))
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .collect()
}

/// The queries of [`after_a_throw`], a batch each.
#[derive(Clone, Copy, PartialEq)]
enum ThrowQueries {
    One,
    /// The same query twice.
    Two,
    /// (BLASTP) Three queries, of which the first aligns x257 before the globin, so that its report
    /// loads x257, and x1 after it; the second aligns nothing; the third is that of `One`.
    LoadedBefore,
}

/// `program` in a format that goes on after a subject whose lookup throws (outfmt 15), with
/// `queries`, a batch each, that no prefetch loads. Each aligns `multidb/pa`'s (`na`'s) alpha
/// globin first, whose lookup throws in the list with a database without an accession table, so its
/// report is left out and loads neither x1, whose title posts, nor x257 of its slot, which it
/// aligns next (x1 first). The database of x0 to x257 is made with `options`.
fn after_a_throw(
    name: &str,
    program: &str,
    options: &[&str],
    environment: &[(&str, &str)],
    queries: ThrowQueries,
) -> std::process::Output {
    let dir = scratch(&format!("losat-throw-title-{name}"));
    let nucleotide = matches!(program, "blastn" | "tblastn" | "tblastx");
    let letters = match program {
        "blastp" | "psiblast" | "tblastn" => "faa",
        _ => "fna",
    };
    let globin = second_record(&format!("multidb/mix2_q.{letters}"));
    let both = second_record(&format!("tchar/tc_qslotu.{letters}"));
    let query = dir.join("q.fa");
    // The 80 residues of each half, x257's without the last ten: it aligns after x1.
    let (stored, unit) = if nucleotide { ("fna", 3) } else { ("faa", 1) };
    let stored = second_record(&format!("tchar/tc_qslotu.{stored}"));
    let (x1, x257) = stored.split_at(80 * unit);
    let text = if queries == ThrowQueries::LoadedBefore {
        // x257 (70 residues), 60 of the globin, 40 of x1: their order by score. Then 40 letters
        // that align nothing.
        let first = format!("{}{}{}", &x257[..70], &globin[..60], &x1[..40]);
        let none = "VCIHKCETRVADRMYTYTHKRTVSTITKVHRFQEPRMDIQ";
        format!(">q1\n{first}\n>q2\n{none}\n>q3\n{globin}{both}\n")
    } else {
        let count = if queries == ThrowQueries::One { 1 } else { 2 };
        (1..=count)
            .map(|query| format!(">q{query}\n{globin}{both}\n"))
            .collect()
    };
    std::fs::write(&query, text).unwrap();
    let subjects: Vec<(String, &str)> = (0..258)
        .map(|i| match i {
            1 => (format!("x1 {POSTS}"), x1),
            257 => (format!("x257 {CLEAN}"), &x257[..70 * unit]),
            _ => (format!("x{i} f"), "GG"),
        })
        .collect();
    let db = make_db(&dir, nucleotide, options, &subjects);
    let fixtures = test_file("db_search");
    let throws = if nucleotide {
        ["multidb/na", "multidb/nnp"]
    } else {
        ["multidb/pa", "ids/noacc_v5"]
    };
    let list = throws
        .iter()
        .map(|name| fixtures.join(name))
        .chain([db])
        .map(|path| path.display().to_string())
        .collect::<Vec<_>>()
        .join(" ");
    let mut command = losat(program);
    if program == "tblastx" {
        command.args(["-max_hsps", "1"]);
    }
    let output = command
        .env("BATCH_SIZE", "1")
        .env("PRE_FETCH_SEQS_LIMIT", "0")
        .envs(environment.iter().copied())
        .arg("-query")
        .arg(&query)
        .args(["-db", &list, "-evalue", "1e-10", "-num_threads", "1"])
        .args(["-outfmt", "15"])
        .output()
        .unwrap();
    output
}

// The lookup of the globin throws after the batch's Seq-aligns posted x1's title: the post, the
// exception in LOSAT's words, and a document without the batch's report, as NCBI BLAST+ 2.17.0 writes
// them (ws, 2027-01-02).
#[test]
fn a_title_posts_before_a_lookup_that_throws_tblastn() {
    let output = after_a_throw("tblastn_one", "tblastn", &[], &[], ThrowQueries::One);
    let mut want = title_post("tblastn", 20, "x1 postQ?QZP");
    let throw = "DB contains no accession info.";
    want.extend_from_slice(format!("Error: [tblastn] {throw}: {throw}\n\n").as_bytes());
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&want)
    );
    assert_eq!(output.stderr, want);
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        "{\n\"BlastOutput2\": [\n]\n}\n"
    );
    assert_eq!(output.status.code(), Some(0));
}

// LOSAT refuses the second read of x1's title where a load that it does not model may read a header
// of its slot: where x1 has a parsed Seq-id, which the lookup of another subject's may read, in
// PSIBLAST and TBLASTN, and in BLASTN, BLASTP, BLASTX and TBLASTX, which look no id up, so that no
// subject throws and the document shows the title (NCBI, whose lookup throws: 2 posts in each; in
// BLASTX's databases without `multidb/pa` and `ids/noacc_v5`, where none throws, NCBI posts x1's
// title 6 times, 2027-01-01).
#[test]
fn a_title_after_a_throw_is_refused_where_a_load_may_take_its_slot() {
    for (name, program, options, sequence) in [
        ("blastp", "blastp", &[][..], 16),
        ("parsed_blastp", "blastp", &["-parse_seqids"], 16),
        ("blastx", "blastx", &[], 16),
        ("parsed_blastx", "blastx", &["-parse_seqids"], 16),
        ("blastn", "blastn", &[], 18),
        ("parsed_blastn", "blastn", &["-parse_seqids"], 18),
        ("tblastx", "tblastx", &[], 18),
        ("psiblast", "psiblast", &[], 16),
        ("tblastn", "tblastn", &[], 18),
    ] {
        let output = after_a_throw(name, program, options, &[], ThrowQueries::Two);
        let refusal = NOT_MODELLED
            .replace("sequence 1 ", &format!("sequence {sequence} "))
            .replace("BLASTN", &program.to_uppercase());
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.ends_with(&format!("Error: {refusal}\n")),
            "{name}: {stderr}"
        );
        assert_eq!(output.status.code(), Some(1), "{name}");
    }
}

// The first query's report loads x257, whose record takes the slot of x1's, so NCBI reads x1's title
// again for the third (2 posts, exit status 0; 1 post where the first query does not align x257; its
// 2.17.0 on 2026-12-27). LOSAT refuses that read, also where the first query is a block of its own
// (170 letters) and the next block begins with a batch that aligns nothing, which reads no header:
// that block's reports do not tell what the block before loaded. Since #2709 nothing throws in
// BLASTP, and the third query's report shows x1, whose title LOSAT refuses in outfmt 15; what the
// block before loaded decides the posts of
// `a_title_posts_again_after_a_load_of_an_earlier_block_blastp`.
#[test]
fn a_title_is_refused_after_a_load_of_the_block_before() {
    let refusal = NOT_MODELLED
        .replace("sequence 1 ", "sequence 16 ")
        .replace("BLASTN", "BLASTP");
    for (name, environment) in [
        ("loaded", &[][..]),
        ("loaded_block", &[("LOSAT_X_BPQBLOCK", "100")]),
    ] {
        let output = after_a_throw(name, "blastp", &[], environment, ThrowQueries::LoadedBefore);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.ends_with(&format!("Error: {refusal}\n")),
            "{name}: {stderr}"
        );
        assert_eq!(output.status.code(), Some(1), "{name}");
    }
}

// Q1 and the last query meet x1 with score 0 alone, each in a block of its own, and a query that
// aligns nothing is the block before the last. The load of x257 by Q2's block takes the slot of
// x1's record, so the title posts again; without Q2 it posts once. NCBI's counts (its 2.17.0 on
// 2027-01-01), the same with and without a prefetch and in one search of all queries.
#[test]
fn a_title_posts_again_after_a_load_of_an_earlier_block_blastp() {
    let (zero, aligned, none) = ("GGGGAGGGGGGDIV", "HCDWNNHCWKDE", "MMMMMMMMMMM");
    const ENVIRONMENTS: [(&str, &[(&str, &str)]); 3] = [
        ("blocks", &[]),
        ("blocks_0", &[("PRE_FETCH_SEQS_LIMIT", "0")]),
        ("one_search", &[("LOSAT_X_BPQBLOCK", "0")]),
    ];
    for (name, environment) in ENVIRONMENTS {
        for (load, queries, rows, posts) in [
            (
                "loaded",
                vec![zero, aligned, none, zero],
                &["Q2 x257"][..],
                2,
            ),
            ("not_loaded", vec![zero, none, zero], &[], 1),
        ] {
            Case {
                program: "blastp",
                options: PROTEIN,
                outfmt: "6",
                environment,
                subjects: subjects("GG", (ZERO, "GGGGGSGGGGKKIHGLDDDG"), (CLEAN, aligned)),
                queries: queries.into_iter().map(String::from).collect(),
            }
            .check(
                &format!("earlier_block_{load}_{name}"),
                rows,
                x1_posts(posts),
            );
        }
    }
}

/// The queries' file and the list of version 4 databases with parsed Seq-ids (`case.subjects`, then
/// each of `later`), in `dir`.
fn volumes(dir: &Path, case: &Case, later: &[&[(String, &str)]]) -> (PathBuf, std::ffi::OsString) {
    let nucleotide = matches!(case.program, "blastn" | "tblastn" | "tblastx");
    let mut list = std::ffi::OsString::new();
    let all = std::iter::once(&case.subjects[..]).chain(later.iter().copied());
    for (number, subjects) in all.enumerate() {
        let place = dir.join(format!("v{number}"));
        std::fs::create_dir_all(&place).unwrap();
        let options = ["-parse_seqids", "-blastdb_version", "4"];
        if !list.is_empty() {
            list.push(" ");
        }
        list.push(make_db(&place, nucleotide, &options, subjects));
    }
    (case.write_queries(dir), list)
}

/// A search of two databases of [`volumes`], `case.subjects` and `second`, which ends as
/// [`Case::check_end`] says.
fn check_two_volumes(
    name: &str,
    case: &Case,
    second: &[(String, &str)],
    rows: &[&str],
    posts: (usize, usize, &str),
    refusal: Option<&str>,
) {
    let dir = scratch(&format!("losat-lookup-title-{name}"));
    let (query, list) = volumes(&dir, case, &[second]);
    case.check_search(name, (&query, &list), rows, posts, refusal);
}

// The load of a subject reads the header record of the aligned sequence, whatever other sequence has
// its id: here `dup` of the second database is aligned, and NCBI's lookup gives `dup` of the first,
// whose record takes the slot of x1's. So the title of x1, which Q1 and Q3 meet with score 0 alone,
// posts once in each case, NCBI's count (2.17.0 on 2027-01-01) where no id is another's: BLASTN's
// with `z`, and BLASTP's with `dup` of the first database written `dux` (1 post with `dup` and with
// `z`, with and without a prefetch, 0 for the title alone; review 2 of PR 2709, N5). The load by
// lookup has its counts in `a_subject_that_the_scope_finds_is_not_held_for_a_later_batch` (TBLASTN).
#[test]
fn a_load_reads_the_aligned_sequence_and_not_the_one_that_its_lookup_gives() {
    let posts = |count| (count, 17, "zeroQ?QZP");
    let own = |title: &str, letters| (title.to_string(), letters);
    const LIMIT_0: &[(&str, &str)] = &[("PRE_FETCH_SEQS_LIMIT", "0")];
    // `rows`: the title case's table, NCBI's (of BLASTP the two queries' e-value and bit score).
    for (program, options, zero, x1, aligned, (outfmt, rows)) in [
        (
            "blastn",
            BLASTN,
            STORED,
            HALF_N,
            Z,
            ("6 qseqid", ["Q1", "Q2"]),
        ),
        (
            "blastp",
            PROTEIN,
            "GGGGAGGGGGGDIV",
            "GGGGGSGGGGKKIHGLDDDG",
            "HCDWNNHCWKDE",
            ("6 evalue bitscore", ["3.00e-09 29.3"; 2]),
        ),
    ] {
        // The first database's x257 takes the slot of x1's record: `dup`, or another id.
        let case = |id: &str, environment| {
            let mut subjects = subjects("GG", (ZERO, x1), (CLEAN, "GG"));
            subjects[257].0 = format!("{id} {CLEAN}");
            Case {
                program,
                options,
                outfmt: "6",
                environment,
                subjects,
                queries: vec![zero.into(), aligned.into(), zero.into()],
            }
        };
        let second = [own("y0 f", "GG"), own("dup cleanD", aligned)];
        for (name, id) in [("holder", "dup"), ("other", "z")] {
            let name = format!("{name}_{program}");
            let case = case(id, &[]);
            check_two_volumes(&name, &case, &second, &["Q2 dup"], posts(1), None);
        }
        // Without a prefetch too.
        check_two_volumes(
            &format!("holder_0_{program}"),
            &case("dup", LIMIT_0),
            &second,
            &["Q2 dup"],
            posts(1),
            None,
        );
        // The title of the sequence that the lookup gives posts at the load alone (NCBI: 2 posts,
        // one for each query's batch): neither program loads anything of that sequence.
        let mut case = case("z", &[]);
        case.outfmt = outfmt;
        case.subjects = vec![own("x0 f", "GG"), own("dup zeroQZQZP", "GG")];
        case.queries = vec![aligned.into(), aligned.into()];
        let name = format!("title_{program}");
        check_two_volumes(&name, &case, &second, &rows, posts(0), None);
    }
}

// Another sequence has the id of the aligned one, `dup`: the slot that the load takes is that of the
// aligned sequence (`own_slot`: x1's), and the blob that the run then holds is its own, so the
// alignment of the other in the next batch loads the other (`held`). NCBI 2.17.0 where the two have ids
// that do not match (2027-01-01): 2 posts in each.
#[test]
fn a_load_takes_the_slot_of_the_aligned_sequence_blastn() {
    let posts = (2, 17, "zeroQ?QZP");
    let search = |subjects, queries| Case {
        program: "blastn",
        options: BLASTN,
        outfmt: "6",
        environment: &[],
        subjects,
        queries,
    };
    let mut list = subjects("GG", (ZERO, HALF_N), (CLEAN, Z));
    list[257].0 = format!("dup {CLEAN}");
    let case = search(
        vec![("dup cleanD".to_string(), "GG")],
        vec![format!("{STORED}{Z}"), STORED.into()],
    );
    check_two_volumes("own_slot", &case, &list, &["Q1 dup"], posts, None);

    let holder = "GATTACAGGCTCAATGCCTG";
    list[257].1 = holder;
    let case = search(
        list,
        vec![Z.into(), format!("{STORED}{holder}"), STORED.into()],
    );
    let second = [("y0 f".to_string(), "GG"), ("dup cleanD".to_string(), Z)];
    check_two_volumes("held", &case, &second, &["Q1 dup", "Q2 dup"], posts, None);
}

// Ten loads push the blob of x257, which Q2's batch loaded, out of NCBI's data source, so Q4's loads
// it again into the slot of x1's record, and x1's title posts for Q1, Q4 and Q5: 3 posts, as NCBI
// 2.17.0 (2026-12-27), also where the ids of the ten are those of other sequences, as another version
// (`versions`) or as the same id (`holders`; NCBI with other ids there, 2027-01-01).
#[test]
fn ten_loads_push_a_blob_out_whatever_sequences_have_their_ids_blastn() {
    let holder = "GATTACAGGCTCAATGCCTG";
    for name in ["versions", "holders"] {
        let mut list = subjects("GG", (ZERO, HALF_N), (CLEAN, Z));
        let mut second = vec![("y0 f".to_string(), "GG")];
        for i in 0..10 {
            let id = if name == "versions" {
                list.push((format!("gb|AAA0000{i}.2| cleanV"), "GG"));
                format!("gb|AAA0000{i}.1|")
            } else {
                list.push((format!("d{i} cleanV"), "GG"));
                list.push((format!("t{i} cleanA\u{1}d{i} cleanB"), "GG"));
                format!("d{i}")
            };
            second.push((format!("{id} cleanW"), holder));
        }
        let case = Case {
            program: "blastn",
            options: BLASTN,
            outfmt: "6 qseqid",
            environment: &[],
            subjects: list,
            queries: vec![
                STORED.into(),
                Z.into(),
                holder.into(),
                format!("{Z}NNNNNNNNNNNN{STORED}"),
                STORED.into(),
            ],
        };
        let rows = [&["Q2"][..], &["Q3"; 10], &["Q4"]].concat();
        let posts = (3, 17, "zeroQ?QZP");
        check_two_volumes(name, &case, &second, &rows, posts, None);
    }
}

// BLASTX writes and reads the aligned sequence's own record, not that of the sequence that the lookup
// of its id `dup` gives (`x0`'s volume, with other letters and a title that posts): its title, its
// identities, no post. NCBI writes the same where the aligned sequence has the id `duq`, which no
// other has (2.17.0 on 2027-01-01), and the other record's with `dup` (5 posts in outfmt 0, 3 in 5
// and 2 in the table, 2026-12-27).
#[test]
fn blastx_reads_the_title_of_its_own_hit_not_of_the_holder_of_its_id() {
    let own = |title: &str, letters| (title.to_string(), letters);
    let second = [own("y0 f", "GG"), own("dup cleanD", "HCDWNNHCWKDEWWHC")];
    for (outfmt, environment, written) in [
        ("0", &[][..], ">dup cleanD\n"),
        ("5", &[], "<Hit_def>cleanD</Hit_def>"),
        (
            "6 qseqid sseqid pident stitle",
            &[("PRE_FETCH_SEQS_LIMIT", "0")],
            "Q1\tdup\t100.000\tcleanD\n",
        ),
    ] {
        let case = Case {
            program: "blastx",
            options: PROTEIN,
            outfmt,
            environment,
            subjects: vec![own("x0 f", "GG"), own("dup zeroQZQZP", "GG")],
            queries: vec!["CATTGTGATTGGAATAATCATTGTTGGAAAGATGAATGGTGGCATTGT".into()],
        };
        let name = format!("losat-own-title-{}-{}", &outfmt[..1], std::process::id());
        let dir = std::env::temp_dir().join(name);
        let (query, list) = volumes(&dir, &case, &[&second]);
        let output = case.search(&query, &list);
        std::fs::remove_dir_all(&dir).unwrap();
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert_eq!(String::from_utf8_lossy(&output.stderr), "", "{outfmt}");
        assert_eq!(output.status.code(), Some(0), "{outfmt}");
        assert_eq!(stdout.matches(written).count(), 1, "{outfmt}:\n{stdout}");
        assert!(!stdout.contains("zeroQ"), "{outfmt}:\n{stdout}");
    }
}

// A title of the sequence that a lookup gives is LOSAT's refusal only where a load reads it: the
// archive of psiblast loads nothing but the subjects that its PSSM includes, and outfmt 15 nothing
// after a `Hit` whose lookup throws (`gnl|PIG|abc`), without the prefetch. NCBI 2.17.0 on 2026-12-27:
// no post, exit 0. BLASTN's load is of the aligned sequence (`placed`, without the prefetch), and no
// subject of its throws. BLASTX looks nothing up: both of its `Hit`s are written, with their own
// titles, as NCBI writes them where the two sequences have the ids `gnl|PIH|abc` and `duq`
// (2027-01-01).
#[test]
fn a_title_that_no_load_reads_is_not_refused() {
    let own = |title: &str, letters| (title.to_string(), letters);
    let subjects = || vec![own("x0 f", "GG"), own("dup zeroQZQZP", "GG")];
    let archive = Case {
        program: "psiblast",
        options: &["-evalue", "1e4", "-seg", "no", "-max_target_seqs", "2"],
        outfmt: "11",
        environment: &[],
        subjects: subjects(),
        queries: vec!["HCDWNNHCWKDE".into()],
    };
    let second = [own("y0 f", "GG"), own("dup cleanD", "HCDWNNHCWKDE")];
    let none = (0, 17, "zeroQ?QZP");
    check_two_volumes("archive", &archive, &second, &[], none, None);

    // Round 2's PSSM includes s1 alone.
    const INCLUDED: &str = "MFPYWMRFYHQWCCWMHKDEWWHCNRTYWPMC";
    let excluded = Case {
        options: &[
            "-evalue",
            "1e4",
            "-seg",
            "no",
            "-comp_based_stats",
            "0",
            "-num_iterations",
            "2",
            "-inclusion_ethresh",
            "1e-10",
        ],
        queries: vec![INCLUDED.into()],
        ..archive
    };
    let second = [
        own("y0 f", "GG"),
        own("s1 cleanS", INCLUDED),
        own("dup cleanD", "GGGGHKDEWGGGG"),
    ];
    check_two_volumes("excluded", &excluded, &second, &[], none, None);

    // BLASTN's Q1 loads y1b of the third database and its Q2 `dup` of the second, the sequences that
    // they are aligned to, so nothing reads the title of the first database's `dup`.
    let holder = "GATTACAGGCTCAATGCCTG";
    let placed = Case {
        program: "blastn",
        options: BLASTN,
        outfmt: "6",
        environment: &[("PRE_FETCH_SEQS_LIMIT", "0")],
        subjects: subjects(),
        queries: vec![holder.into(), Z.into()],
    };
    let second = [own("y0 f", "GG"), own("dup cleanD\u{1}y1b cleanE", Z)];
    let third = [own("z0 f", "GG"), own("y1b cleanF", holder)];
    let dir = scratch("losat-placed-title");
    let (query, list) = volumes(&dir, &placed, &[&second, &third]);
    let output = placed.search(&query, &list);
    assert_eq!(String::from_utf8_lossy(&output.stderr), "", "placed");
    assert_eq!(output.status.code(), Some(0), "placed");

    // The first subject is longer than the next, so its `Hit` comes first.
    for (program, options, first, next, query) in [
        (
            "blastn",
            BLASTN,
            "TTGACCGTAAGCTCTGACGGCATTGC",
            "GATTACAGGCTCAATGCCTG",
            "TTGACCGTAAGCTCTGACGGCATTGCNNNNNGATTACAGGCTCAATGCCTG",
        ),
        (
            "blastx",
            PROTEIN,
            "HCDWNNHCWKDEWWHCMF",
            "MFPYWMRFYHQW",
            "CATTGTGATTGGAATAATCATTGTTGGAAAGATGAATGGTGGCATTGTATGTTTNNNNNNNNNNNNNNN\
             ATGTTTCCTTATTGGATGCGTTTTTATCATCAATGG",
        ),
    ] {
        let thrown = Case {
            program,
            options,
            outfmt: "15",
            environment: &[("PRE_FETCH_SEQS_LIMIT", "0")],
            subjects: subjects(),
            queries: vec![query.into()],
        };
        let second = [
            own("y0 f", "GG"),
            own("gnl|PIG|abc thr", first),
            own("dup cleanD", next),
        ];
        let dir = scratch(&format!("losat-thrown-title-{program}"));
        let (query, list) = volumes(&dir, &thrown, &[&second]);
        let output = thrown.search(&query, &list);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{program}: {stderr}");
        if program == "blastx" {
            let stdout = String::from_utf8_lossy(&output.stdout);
            let written: Vec<&str> = (stdout.lines().map(str::trim))
                .filter(|line| line.starts_with("\"id\": ") || line.starts_with("\"title\": "))
                .collect();
            let hits = [
                "\"id\": \"gnl|PIG|abc\",",
                "\"title\": \"thr\"",
                "\"id\": \"dup\",",
                "\"title\": \"cleanD\"",
            ];
            assert_eq!(written, hits, "{program}");
            assert_eq!(stderr, "", "{program}");
        } else {
            let throws = program != "blastn";
            assert_eq!(
                stderr.contains("Object-id.str"),
                throws,
                "{program}: {stderr}"
            );
        }
        assert!(!stderr.contains("stored title"), "{program}: {stderr}");
        assert!(!stderr.contains("Bad char"), "{program}: {stderr}");
    }
}

/// A search whose scope finds the queries' ids (`-parse_deflines`): the program, its options, the
/// letters of the other subjects and of x1, and those of the query that x1 meets with score 0
/// alone, of the other query and of the subject that this one aligns.
type Scoped = (
    &'static str,
    &'static [&'static str],
    (&'static str, &'static str),
    (&'static str, &'static str, &'static str),
);
const SCOPED_BLASTP: Scoped = (
    "blastp",
    &["-evalue", "1e4", "-seg", "no", "-parse_deflines"],
    ("GG", "GGGGGSGGGGKKIHGLDDDG"),
    ("GGGGAGGGGGGDIV", "HCDWNNHCWKDE", "HCDWNNHCWKDE"),
);
const SCOPED_BLASTN: Scoped = (
    "blastn",
    &[
        "-task",
        "blastn",
        "-evalue",
        "1e6",
        "-dust",
        "no",
        "-parse_deflines",
    ],
    ("GG", HALF_N),
    (STORED, Z, Z),
);
const SCOPED_TBLASTN: Scoped = (
    "tblastn",
    &["-evalue", "1e4", "-seg", "no", "-parse_deflines"],
    ("NNN", "GGTGGTGGTGGTGGTTCGGGAAGAACCACGGTCTG"),
    (
        "GGGGGA",
        "HCDWNNHCWKDEWWHC",
        "CATTGTGATTGGAATAATCATTGTTGGAAAGATGAATGGTGGCATTGT",
    ),
);

// A subject that the batch's scope finds as a query (Q2, by `-parse_deflines`) loads nothing: not
// the slot of the sequence that its lookup gives (`slot`: 1 post), nor that one's title (`title`:
// none). NCBI 2.17.0 on 2026-12-27. BLASTN and BLASTP, which show each hit as its own record, load
// the subject itself, with the same posts (BLASTP: NCBI's on 2027-01-01 with the first database's
// ids written `Q9` and `dux`; review 2 of PR 2709, N5).
#[test]
fn a_subject_that_the_scope_finds_as_a_query_loads_nothing() {
    let own = |title: &str, letters| (title.to_string(), letters);
    for (program, options, (filler, x1), (zero, query, aligned)) in [SCOPED_BLASTN, SCOPED_BLASTP] {
        let mut list = subjects(filler, (ZERO, x1), (CLEAN, filler));
        list[257].0 = format!("Q2 {CLEAN}");
        let mut case = Case {
            program,
            options,
            outfmt: "6",
            environment: &[],
            subjects: list,
            queries: vec![zero.into(), query.into(), zero.into()],
        };
        let second = [own("y0 f", filler), own("Q2 cleanD", aligned)];
        let posts = |count| (count, 17, "zeroQ?QZP");
        let name = format!("found_slot_{program}");
        check_two_volumes(&name, &case, &second, &["Q2 Q2"], posts(1), None);
        case.subjects = vec![own("x0 f", filler), own("Q2 zeroQZQZP", filler)];
        case.queries = vec![filler.into(), query.into()];
        let name = format!("found_title_{program}");
        check_two_volumes(&name, &case, &second, &["Q2 Q2"], posts(0), None);
    }
    // The translated searches: a table that reads nothing of the subject, which is its own record
    // in BLASTX and TBLASTX whatever the scope finds.
    let (_, protein, genes) = SCOPED_TBLASTN.3;
    for (program, filler, aligned, rows) in [
        ("tblastx", "NNN", genes, &["Q1"; 6][..]),
        ("blastx", "GG", protein, &["Q1"]),
    ] {
        let mut case = Case {
            program,
            options: SCOPED_TBLASTN.1,
            outfmt: "6 qseqid",
            environment: &[],
            subjects: vec![own("x0 f", filler), own("Q1 zeroQZQZP", filler)],
            queries: vec![genes.into()],
        };
        let second = [own("y0 f", filler), own("Q1 cleanD", aligned)];
        let name = format!("found_title_{program}");
        check_two_volumes(&name, &case, &second, rows, (0, 17, "zeroQ?QZP"), None);
        // The same from the run's second batch.
        case.environment = &[("BATCH_SIZE", "1")];
        case.queries = vec![">j\nAAAAAAAAAAAA\n".into(), format!(">Q1\n{genes}\n")];
        let name = format!("found_title_second_{program}");
        check_two_volumes(&name, &case, &second, rows, (0, 17, "zeroQ?QZP"), None);
    }
    // The query has the Seq-align id of a subject of two ids, not its display id.
    let id = "gi|123|gb|AAA00001.1|";
    let case = Case {
        program: "blastx",
        options: SCOPED_TBLASTN.1,
        outfmt: "6 qseqid",
        environment: &[],
        subjects: vec![own("x0 f", "GG"), own(&format!("{id} zeroQZQZP"), "GG")],
        queries: vec![format!(">gi|123\n{genes}\n")],
    };
    let second = [own("y0 f", "GG"), own(&format!("{id} cleanD"), protein)];
    let posts = (0, 17, "zeroQ?QZP");
    check_two_volumes("found_gi_blastx", &case, &second, &["gi|123"], posts, None);
}

// Q2's batch loads nothing of its `dup`, whose lookup gives x257 of x1's slot, so x1's title posts
// once: `found`, the scope finds it as the query Q2; `earlier`, as the query Q1 of the batch before,
// which the scope of outfmt 5 keeps; `two_rows`, the batch's two alignments turn its prefetch off
// (`PRE_FETCH_SEQS_LIMIT=1`) and the table reads nothing of a subject. NCBI 2.17.0 on 2026-12-27:
// 1 post and exit status 0 in each (the tables: `6 evalue`).
#[test]
fn a_subject_that_no_load_of_its_batch_reads_takes_no_other_slot() {
    let own = |title: &str, letters| (title.to_string(), letters);
    const LIMIT_1: &[(&str, &str)] = &[("PRE_FETCH_SEQS_LIMIT", "1")];
    const ROWS: &str = "6 qseqid";
    for (cell, search, id, outfmt, environment, rows) in [
        ("found", SCOPED_TBLASTN, "Q2", ROWS, &[][..], &["Q2"][..]),
        ("earlier", SCOPED_BLASTN, "Q1", "5", &[], &[]),
        (
            "two_rows",
            SCOPED_BLASTN,
            "dup",
            ROWS,
            LIMIT_1,
            &["Q2", "Q2"],
        ),
        (
            "two_rows",
            SCOPED_TBLASTN,
            "dup",
            ROWS,
            LIMIT_1,
            &["Q2", "Q2"],
        ),
    ] {
        let (program, options, (filler, x1), (zero, query, aligned)) = search;
        let mut list = subjects(filler, (ZERO, x1), (CLEAN, filler));
        list[257].0 = format!("{id} {CLEAN}");
        let case = Case {
            program,
            options,
            outfmt,
            environment,
            subjects: list,
            queries: vec![zero.into(), query.into(), zero.into()],
        };
        let first = if cell == "two_rows" { aligned } else { filler };
        let second = [own("y0 f", first), own(&format!("{id} cleanD"), aligned)];
        let name = format!("{cell}_{program}");
        check_two_volumes(&name, &case, &second, rows, (1, 17, "zeroQ?QZP"), None);
    }
}

// The scope finds Q1's subject, so its batch loads nothing and NCBI's data source holds nothing of
// it: a later batch, whose scope is of its own query alone, loads the sequence that its lookup gives,
// x257 of x1's slot, and x1's title posts before that load and again after it. NCBI 2.17.0 on 2026-12-27: 2 posts.
// BLASTN's Q1 loads the aligned sequence, which has another slot: 1 post, as NCBI's where no id is
// another's (2027-01-01).
#[test]
fn a_subject_that_the_scope_finds_is_not_held_for_a_later_batch() {
    let own = |title: &str, letters| (title.to_string(), letters);
    for (program, options, (filler, x1), (zero, query, aligned)) in [SCOPED_BLASTN, SCOPED_TBLASTN]
    {
        let mut list = subjects(filler, (ZERO, x1), (CLEAN, filler));
        list[257].0 = format!("Q1 {CLEAN}");
        let case = Case {
            program,
            options,
            outfmt: "6 qseqid",
            environment: &[],
            subjects: list,
            queries: vec![query.into(), zero.into(), query.into(), zero.into()],
        };
        let second = [own("y0 f", filler), own("Q1 cleanD", aligned)];
        let name = format!("found_first_{program}");
        let posts = (if program == "blastn" { 1 } else { 2 }, 17, "zeroQ?QZP");
        check_two_volumes(&name, &case, &second, &["Q1", "Q3"], posts, None);

        // The subject is x257 itself: Q1's batch loads it, and Q2's, which reads x1, holds it.
        if program == "blastn" {
            let mut case = case;
            case.subjects[257].1 = aligned;
            case.queries = vec![
                query.into(),
                format!("{query}NNNNNNNNNNNN{zero}"),
                zero.into(),
            ];
            let second = [own("y0 f", filler)];
            check_two_volumes("found_own", &case, &second, &["Q1", "Q2"], posts, None);
        }
    }
}

// A load reads the record of the aligned sequence, whatever others have its id: `registered`, where
// s5, loaded before, holds the id `dup` too; `versions`, where AAA00001.2 is a sequence beside
// AAA00001.1 (1 post in each); `version_title`, where that other version has the title (none);
// `early`, as `registered` before any title that posts (1 post). NCBI 2.17.0 where these ids do not
// match (2027-01-01).
#[test]
fn a_load_reads_no_third_sequence_blastn() {
    let own = |title: &str, letters| (title.to_string(), letters);
    let posts = (1, 17, "zeroQ?QZP");
    let search = |id: &str, queries| {
        let mut list = subjects("GG", (ZERO, HALF_N), (CLEAN, "GG"));
        list[257].0 = format!("{id} {CLEAN}");
        Case {
            program: "blastn",
            options: BLASTN,
            outfmt: "6",
            environment: &[],
            subjects: list,
            queries,
        }
    };
    let holder = "GATTACAGGCTCAATGCCTG";
    let mut case = search(
        "dup",
        vec![holder.into(), STORED.into(), Z.into(), STORED.into()],
    );
    case.subjects.push(own("s5 lineA\u{1}dup lineB", holder));
    let second = [own("y0 f", "GG"), own("dup cleanD", Z)];
    let rows = ["Q1 s5", "Q3 dup"];
    check_two_volumes("registered", &case, &second, &rows, posts, None);

    let queries = vec![STORED.into(), Z.into(), STORED.into()];
    let case = search("gb|AAA00001.2|", queries);
    let second = [own("y0 f", "GG"), own("gb|AAA00001.1| cleanD", Z)];
    let rows = ["Q2 AAA00001.1"];
    check_two_volumes("versions", &case, &second, &rows, posts, None);

    let mut case = search("x", vec![Z.into()]);
    case.subjects = vec![own("x0 f", "GG"), own("gb|AAA00001.2| zeroQZQZP", "GG")];
    let none = (0, 17, "zeroQ?QZP");
    check_two_volumes(
        "version_title",
        &case,
        &second,
        &["Q1 AAA00001.1"],
        none,
        None,
    );

    let third = "CAGTCTTGGAACACTTGCAG";
    let queries = [holder, Z, STORED, third, STORED];
    let mut case = search("x257", queries.map(String::from).to_vec());
    case.subjects[257].0.push_str("\u{1}dup lineB");
    case.subjects.push(own("s5 lineA\u{1}dup lineB", holder));
    let second = [
        own("y0 f", "GG"),
        own("dup cleanD", Z),
        own("x257 cleanE", third),
    ];
    let rows = ["Q1 s5", "Q2 dup", "Q4 x257"];
    check_two_volumes("early", &case, &second, &rows, posts, None);
}
