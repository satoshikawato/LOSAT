//! LOSAT's refusals of `-parse_deflines` with `-subject` input whose ids NCBI BLAST+ 2.17.0's
//! object manager would show as another sequence (`dropin-survey-20261029/DI7/DECISIONS.md` 12),
//! on a whole run of the binary of each search program.
//!
//! NCBI keeps the queries and the subjects in one scope and finds a sequence again by its id. Of
//! two subjects with one id without an accession it shows the earlier record for both (its id,
//! title, length and letters); of one accession given twice as the same `gb` or `emb` Seq-id
//! (`gb|X.1|` twice) it reads the first's letters for the second and shows the second's title and
//! length for both; in both cases it stops with an error instead (exit status 3) where
//! the earlier record is shorter. Other pairs of one accession differ again
//! (`believed::subject_pair_reason`). A subject with the id of a query is shown with the query's
//! title, and a subject's accession without a version is one sequence with the query's version of
//! it (probe `DI7/ws/pd_sub.py`, 2026-11-01; the other way, the subject is
//! itself: fix round 1 of line RG-X item X7-1w). A record given as both query and subject is
//! searched, except where NCBI stops (TBLASTN; probe `DI7/ws/pd_self.py`, DECISIONS 15,
//! 19). BLASTN, BLASTP, BLASTX (where NCBI stops too) and TBLASTX show each subject as its own record,
//! whatever query or subject has its id (line RG-ID). Outfmt 0 draws its masks at the first row whose
//! Seq-id matches the mask's and whose range meets it, as NCBI does (line RG-KB item 12d,
//! 2026-11-29). The reports that NCBI writes as LOSAT
//! does are the `pd.*` rows of `tests/outfmt0_manifest.tsv`.
//!
//! The last test is of two queries with one id: the order of the messages of the second.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{unique_dir, TempPath};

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

/// A temporary directory of its own (the tests of this file run in parallel), removed with what is
/// in it when the value is dropped.
fn temp_dir(tag: &str) -> TempPath {
    unique_dir(&format!("losat-parse-deflines-subject-{tag}"))
}

const NUCLEOTIDES: &str =
    "ATGGCTAAACGTCTGGAAGATTTTGGTCATCCGAGCACCTGGTATCAAGCTGAATGTCGTAAACTGGGTATTCCGTAA";
const PROTEIN: &str = "MAKRLEDFGHPSTWYQAECRKLGIPMAKRLEDFGHPSTWYQAECRKLGIP";

/// The five programs with the letters of their queries and subjects.
const PROGRAMS: [(&str, &str, &str); 5] = [
    ("blastn", NUCLEOTIDES, NUCLEOTIDES),
    ("blastp", PROTEIN, PROTEIN),
    ("blastx", NUCLEOTIDES, PROTEIN),
    ("tblastn", PROTEIN, NUCLEOTIDES),
    ("tblastx", NUCLEOTIDES, NUCLEOTIDES),
];

/// Runs `program -query Q -subject S -parse_deflines -outfmt OUTFMT` on records with the deflines
/// `queries` and `subjects`; returns the exit status, stdout and stderr.
fn run(
    tag: &str,
    program: &str,
    query_letters: &str,
    subject_letters: &str,
    queries: &[&str],
    subjects: &[&str],
    outfmt: &str,
) -> (i32, Vec<u8>, String) {
    run_with(
        tag,
        program,
        query_letters,
        subject_letters,
        queries,
        subjects,
        outfmt,
        &[],
    )
}

/// `run` with the options `extra`.
#[allow(clippy::too_many_arguments)]
fn run_with(
    tag: &str,
    program: &str,
    query_letters: &str,
    subject_letters: &str,
    queries: &[&str],
    subjects: &[&str],
    outfmt: &str,
    extra: &[&str],
) -> (i32, Vec<u8>, String) {
    let dir = temp_dir(tag);
    let write = |name: &str, deflines: &[&str], letters: &str| {
        let path = dir.join(format!("{program}.{name}"));
        let text: String = deflines
            .iter()
            .map(|defline| format!(">{defline}\n{letters}\n"))
            .collect();
        std::fs::write(&path, text).unwrap();
        path
    };
    let query = write("q", queries, query_letters);
    let subject = write("s", subjects, subject_letters);
    let output = losat()
        .arg(program)
        .arg("-query")
        .arg(&query)
        .arg("-subject")
        .arg(&subject)
        .args(["-parse_deflines", "-outfmt", outfmt, "-num_threads", "1"])
        .args(extra)
        .output()
        .unwrap();
    (
        output.status.code().unwrap_or(-1),
        output.stdout,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// Asserts that every program refuses the deflines `queries` and `subjects` with `expected` in its
/// message, before any byte of outfmt `outfmt`. A protein accession (`NP_`) on nucleotide letters
/// reads identically across programs, so one name serves every program.
fn refused(tag: &str, queries: &[&str], subjects: &[&str], outfmt: &str, expected: &str) {
    refused_by(&PROGRAMS, tag, queries, subjects, outfmt, expected);
}

/// `refused` by the programs `programs` (of `PROGRAMS`) alone.
fn refused_by(
    programs: &[(&str, &str, &str)],
    tag: &str,
    queries: &[&str],
    subjects: &[&str],
    outfmt: &str,
    expected: &str,
) {
    for &(program, query_letters, subject_letters) in programs {
        let (status, stdout, stderr) = run(
            tag,
            program,
            query_letters,
            subject_letters,
            queries,
            subjects,
            outfmt,
        );
        assert_eq!(status, 1, "{program} {tag}: {stderr}");
        assert!(stdout.is_empty(), "{program} {tag}: stdout");
        assert!(
            stderr.contains(expected) && stderr.contains("not supported by LOSAT"),
            "{program} {tag}: {stderr}"
        );
    }
}

#[test]
fn two_subjects_with_one_id_are_refused() {
    refused(
        "dups",
        &["q1 a"],
        &["dup1 x", "dup1 y"],
        "6",
        "two subject records have the Seq-id lcl|dup1",
    );
}

// Two subjects of one accession with and without a version: every report of NCBI BLAST+ shows
// each as its scope reads it, the pairwise report among them (line DBID item s7v; NCBI's bytes in
// rows `db.x7.s7.v.*`).
#[test]
fn two_subjects_with_one_accession_with_and_without_a_version_are_read() {
    for (program, query_letters, subject_letters) in PROGRAMS {
        let (status, stdout, stderr) = run(
            "dupver",
            program,
            query_letters,
            subject_letters,
            &["q1 a"],
            &["NP_000001 x", "NP_000001.1 y"],
            "0",
        );
        assert_eq!(status, 0, "{program}: {stderr}");
        assert!(
            !stderr.contains("not supported by LOSAT"),
            "{program}: {stderr}"
        );
        let stdout = String::from_utf8_lossy(&stdout);
        assert!(stdout.contains("Query= q1"), "{program}");
        // NCBI's one hit: the two records' HSPs under one `>` heading in each program (probes of
        // review 3 of line DBID item s7v, `blastdb-ids-20261021/R/ad122/s7v/rv3b/work/probe/pds/`).
        // BLASTN, BLASTP, BLASTX and TBLASTX: a hit for each record, under its own title; of two equal
        // hits NCBI writes the later record first (its runs of `NP_000001 x` and `NP_000009.1 y`,
        // 2026-12-31 and 2027-01-01).
        let headings: Vec<&str> = (stdout.lines())
            .filter(|line| line.starts_with('>'))
            .collect();
        if ["blastn", "blastp", "blastx", "tblastx"].contains(&program) {
            assert_eq!(
                headings,
                [">NP_000001.1 y", ">NP_000001 x"],
                "{program}: {stdout}"
            );
        } else {
            assert_eq!(headings.len(), 1, "{program}: {stdout}");
        }
    }
}

// The same pair with one record without a title: the reports that make a title for it may show one
// record in the other's place in NCBI BLAST+, so LOSAT refuses the pair in them at the first query
// (rows `db.x7.s7.v.*.map1.reject`); the table, which makes none, shows each record as itself, and
// so do BLASTN, BLASTP, BLASTX and TBLASTX in every report (a protein without a title has NCBI's made one, as
// in its run of `NP_000001 x` and `NP_000009.1`, 2027-01-01).
#[test]
fn a_pair_with_an_untitled_subject_is_refused_where_a_report_makes_titles() {
    for (program, query_letters, subject_letters) in PROGRAMS {
        let search = |outfmt: &str| {
            let (status, stdout, stderr) = run(
                &format!("untitled{outfmt}"),
                program,
                query_letters,
                subject_letters,
                &["q1 a"],
                &["NP_000001 x", "NP_000001.1"],
                outfmt,
            );
            (status, String::from_utf8(stdout).unwrap(), stderr)
        };
        let (status, stdout, stderr) = search("0");
        let made = match program {
            "blastp" | "blastx" => Some(">NP_000001.1 unnamed protein product"),
            "blastn" | "tblastx" => Some(">NP_000001.1 "),
            _ => None,
        };
        if let Some(made) = made {
            assert_eq!(status, 0, "{program}: {stderr}");
            let headings: Vec<&str> = (stdout.lines())
                .filter(|line| line.starts_with('>'))
                .collect();
            assert_eq!(headings, [made, ">NP_000001 x"], "{program}: {stdout}");
        } else {
            assert_eq!(status, 1, "{program}: {stderr}");
            assert!(!stdout.contains("Query= "), "{program}: {stdout}");
            let refusal = format!(
                "two subject records have the accession of ref|NP_000001.1| with and without a \
                 version under -parse_deflines, one of them without a title (NCBI BLAST+'s reports \
                 make one and may then show one record in the other's place); this is not supported \
                 by LOSAT's {}",
                program.to_uppercase()
            );
            assert!(stderr.contains(&refusal), "{program}: {stderr}");
        }
        let (status, stdout, stderr) = search("6");
        assert_eq!(status, 0, "{program}: {stderr}");
        let subjects: std::collections::BTreeSet<_> = stdout
            .lines()
            .filter_map(|row| row.split('\t').nth(1))
            .collect();
        assert_eq!(
            subjects.into_iter().collect::<Vec<_>>(),
            ["NP_000001", "NP_000001.1"],
            "{program}: {stdout}"
        );
    }
}

// BLASTN, BLASTP and TBLASTX write a `-subject` record that NCBI's scope finds as a query as itself
// (PD-LOSAT-NCBI-DEFECTS #2700, #2709, #2579): the rows `db.x76.{blastn,blastp,tblastx}.own_lcl.*`
// (a record found by its own id, the case `title` below), `db.x76.{blastn,blastp,tblastx}.qeqs.f6`
// and `db.x76.{blastn,blastp,tblastx}.gen.f6` (the cases `qeqs` and `gen`, on these records) hold
// the expected bytes, and the rows `db.x76.blastp.own_lcl.p2.f0`, `db.x76.blastp.weak_unver.p2.f1`,
// `db.x76.blastp.own_pdb.p1.f2` and `db.x76.blastp.own_lcl.p2.f3` those of BLASTP's query-anchored
// writer, which formats 1 to 4 share. TBLASTN, where NCBI stops with `eBadAlignment` (the query and
// the record are of two molecule types), refuses it; BLASTX, where NCBI stops too, writes the record
// as itself (`blastp_and_blastx_write_a_subject_with_the_id_of_a_query`).
#[test]
fn tblastn_refuses_a_query_and_a_subject_with_one_id() {
    let mappers = &PROGRAMS[3..4];
    // Other titles, or other letters: another record.
    refused_by(
        mappers,
        "title",
        &["same1 a"],
        &["same1 b"],
        "6",
        "a query and a subject record have the Seq-id lcl|same1",
    );
    refused_by(
        mappers,
        "qeqs",
        &["q1 a", "same1 b"],
        &["s1 x", "lcl|same1 y"],
        "6",
        "a query and a subject record have the Seq-id lcl|same1",
    );
    // A generated id is an id like the others (`Subject_1`, `Query_1`).
    refused_by(
        mappers,
        "gen",
        &["Subject_1 a"],
        &[""],
        "6",
        "a query and a subject record have the Seq-id lcl|Subject_1",
    );
}

// BLASTP and BLASTX write a subject whose Seq-id a query has as its own record (line RG-ID E5 and
// E3), whatever the titles and however the ids match (the same id, a generated one, one accession
// with and without a version, one record as the query and the subject). The rows are NCBI BLAST+
// 2.17.0's where the query has another id, that id then put back (2027-01-01); with the one id its
// BLASTX stops with `eBadAlignment` (exit status 255) in each of these searches.
#[test]
fn blastp_and_blastx_write_a_subject_with_the_id_of_a_query() {
    // The HSPs of each pair; BLASTX's record holds the query's translation twice.
    let programs: [(_, &[&str], _); 2] = [
        (
            PROGRAMS[1],
            &["50\t0\t0\t1\t50\t1\t50\t{evalue}\t108"],
            ["1.86e-39", "3.72e-39"],
        ),
        (
            PROGRAMS[2],
            &[
                "25\t0\t0\t1\t75\t1\t25\t{evalue}\t57.4",
                "25\t0\t0\t1\t75\t26\t50\t{evalue}\t57.4",
            ],
            ["2.43e-19", "4.86e-19"],
        ),
    ];
    // The tag, the queries, the subjects, and the query and subject ids of the hits.
    type Case<'a> = (&'a str, &'a [&'a str], &'a [&'a str], &'a [[&'a str; 2]]);
    let cases: [Case; 6] = [
        ("title", &["same1 a"], &["same1 b"], &[["same1", "same1"]]),
        (
            "qeqs",
            &["q1 a", "same1 b"],
            &["s1 x", "lcl|same1 y"],
            &[
                ["q1", "same1"],
                ["q1", "s1"],
                ["same1", "same1"],
                ["same1", "s1"],
            ],
        ),
        ("gen", &["Subject_1 a"], &[""], &[["Subject_1", "unnamed"]]),
        (
            "qver",
            &["NP_000001.1 a"],
            &["NP_000001 x"],
            &[["NP_000001.1", "NP_000001"]],
        ),
        ("selfmol", &["same1 a"], &["same1 a"], &[["same1", "same1"]]),
        (
            "self",
            &["same1 a", "q2 b"],
            &["s2 x", "same1 a"],
            &[
                ["same1", "same1"],
                ["same1", "s2"],
                ["q2", "same1"],
                ["q2", "s2"],
            ],
        ),
    ];
    for ((program, query_letters, subject_letters), hsps, evalues) in programs {
        for (tag, queries, subjects, hits) in cases {
            let (status, stdout, stderr) = run(
                tag,
                program,
                query_letters,
                subject_letters,
                queries,
                subjects,
                "6",
            );
            // The E-value doubles with a second subject.
            let evalue = evalues[subjects.len() - 1];
            let expected: String = (hits.iter())
                .flat_map(|[query, subject]| {
                    hsps.iter().map(move |hsp| {
                        let hsp = hsp.replace("{evalue}", evalue);
                        format!("{query}\t{subject}\t100.000\t{hsp}\n")
                    })
                })
                .collect();
            assert_eq!(status, 0, "{program} {tag}: {stderr}");
            assert_eq!(stderr, "", "{program} {tag}");
            assert_eq!(
                String::from_utf8_lossy(&stdout),
                expected,
                "{program} {tag}"
            );
        }
    }
}

// The pairwise report (outfmt 0) of BLASTN and BLASTP shows each `-subject` record with its own
// title, in its heading and its description line, where NCBI writes the title of the query that its
// scope finds for the record's id (line RG-XT item X7-6 fix round F3, review RR-a3 N1): a record
// without an id (generated id `lcl|Subject_1`) found by the query `>Subject_1 a`, and the record
// `lcl|Subject_1 subjtitle` found by the query `lcl|Subject_1 later`. The rows
// `db.x76.blastn.gen.f0` and `db.x76.blastp.subj1_titled.f0` hold the expected bytes. For
// a record without one NCBI makes the title `unnamed protein product` in a protein
// record alone (its run with the query id `Subjecq_1`, 2027-01-01).
#[test]
fn outfmt_0_shows_a_subject_with_a_query_s_id_with_its_own_title() {
    for &(program, query_letters, subject_letters) in &PROGRAMS[..2] {
        for (tag, queries, subjects, other, title) in [
            (
                "gen0",
                ["Subject_1 qtitle"],
                [""],
                "qtitle",
                match program {
                    "blastn" => "",
                    _ => "unnamed protein product",
                },
            ),
            (
                "titled0",
                ["lcl|Subject_1 later"],
                ["lcl|Subject_1 subjtitle"],
                "later",
                "subjtitle",
            ),
        ] {
            let (status, stdout, stderr) = run(
                tag,
                program,
                query_letters,
                subject_letters,
                &queries,
                &subjects,
                "0",
            );
            assert_eq!(status, 0, "{program} {tag}: {stderr}");
            let stdout = String::from_utf8_lossy(&stdout);
            let lines: Vec<&str> = stdout.lines().collect();
            let heading = format!("> {title}");
            let headings: Vec<&str> = lines
                .iter()
                .copied()
                .filter(|line| line.starts_with('>'))
                .collect();
            assert_eq!(headings, [heading.as_str()], "{program} {tag}: {stdout}");
            let table = lines
                .iter()
                .position(|line| line.starts_with("Sequences producing significant alignments:"))
                .unwrap_or_else(|| panic!("{program} {tag}: {stdout}"));
            assert_eq!(
                lines[table + 2][..60].trim_end(),
                title,
                "{program} {tag}: {stdout}"
            );
            // The query's title stands at most in the line `Query= `.
            let elsewhere = (lines.iter())
                .filter(|line| !line.starts_with("Query= "))
                .any(|line| line.contains(other));
            assert!(!elsewhere, "{program} {tag}: {stdout}");
        }
    }
}

// NCBI BLAST+ 2.17.0 on these records (probe of fix round 1 of line RG-X item X7-1w,
// fix1/tests_probe): a subject `NP_000001` beside a query `NP_000001.1` is shown as the query
// (BLASTN, BLASTP, TBLASTX: sseqid `ref|NP_000001.1|`), where LOSAT's three write the subject's own
// id (line RG-ID); BLASTX and TBLASTN stop with a C++ exception (rc 255) either way, and LOSAT's
// TBLASTN refuses (its BLASTX writes the record:
// `blastp_and_blastx_write_a_subject_with_the_id_of_a_query`).
#[test]
fn tblastn_refuses_a_subject_without_a_version_beside_the_query_s_version() {
    refused_by(
        &PROGRAMS[3..4],
        "qver",
        &["NP_000001.1 a"],
        &["NP_000001 x"],
        "6",
        "a query and a subject record have the Seq-id",
    );
}

// Two batches of an alignment above score 0 and one of score 0 (`GGGGGA`), which has no Seq-align:
// NCBI's prefetch does not count it against `PRE_FETCH_SEQS_LIMIT`, so with a limit of 1 it loads
// each batch's subject and the second is its own record (NCBI BLAST+ 2.17.0 on 2026-12-27: this
// table, as with a limit of 2; with 0, where it reads the subjects one by one, it shows the first
// for both, which LOSAT refuses).
#[test]
fn tblastn_counts_no_alignment_of_score_0_against_the_prefetch_limit() {
    const FIRST: (&str, &str) = (
        "HCDWNNHCWKDEWWHC",
        "CATTGTGATTGGAATAATCATTGTTGGAAAGATGAATGGTGGCATTGT",
    );
    const SECOND: (&str, &str) = (
        "MFPYWMRFYHQWCCWM",
        "ATGTTTCCTTATTGGATGCGTTTTTATCATCAATGGTGTTGTTGGATG",
    );
    const ZERO: (&str, &str) = ("GGGGGA", "GGTGGTGGTGGTGGTTCGGGAAGAACCACGGTCTG");
    let dir = temp_dir("score0-limit");
    let (query, subject) = (dir.join("q.faa"), dir.join("s.fna"));
    let queries = [ZERO.0, FIRST.0, ZERO.0, SECOND.0];
    let queries = queries.iter().enumerate();
    let queries: String = queries
        .map(|(index, letters)| format!(">Q{}\n{letters}\n", index + 1))
        .collect();
    std::fs::write(&query, queries).expect("the queries are written");
    let (first, zero, second) = (FIRST.1, ZERO.1, SECOND.1);
    let subjects = format!(">gb||NAMEX A\n{first}\n>z1 zero\n{zero}\n>pir||NAMEX B\n{second}\n");
    std::fs::write(&subject, subjects).expect("the subjects are written");
    for (limit, status, expected) in [
        ("0", 1, ""),
        (
            "1",
            0,
            "Q2\tgb||NAMEX\tHCDWNNHCWKDEWWHC\nQ4\tpir||NAMEX\tMFPYWMRFYHQWCCWM\n",
        ),
    ] {
        let output = losat()
            .args(["tblastn", "-parse_deflines", "-evalue", "1e4", "-seg", "no"])
            .args(["-outfmt", "6 qseqid sseqid sseq", "-query"])
            .arg(&query)
            .arg("-subject")
            .arg(&subject)
            .env("BATCH_SIZE", "7")
            .env("PRE_FETCH_SEQS_LIMIT", limit)
            .output()
            .expect("losat runs");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(status), "{limit}: {stderr}");
        assert_eq!(String::from_utf8_lossy(&output.stdout), expected, "{limit}");
        assert_eq!(stderr.is_empty(), status == 0, "{limit}: {stderr}");
    }
}

// The other way, a subject `NP_000001.1` beside a query `NP_000001` is shown as itself: NCBI's
// bytes in BLASTN, BLASTP and TBLASTX; in TBLASTN NCBI's stop where it makes the
// Seq-align of two ids that match (rc 255, nothing on stdout; fix round 2 of X7-1w, probe mq). In
// BLASTX, where NCBI stops too, NCBI's rows for the query `NP_000007 a`, its id put back
// (2027-01-01).
#[test]
fn a_subject_s_version_beside_the_query_without_one_is_its_own_record() {
    for (program, query_letters, subject_letters) in PROGRAMS {
        let (status, stdout, stderr) = run(
            "qunv",
            program,
            query_letters,
            subject_letters,
            &["NP_000001 a"],
            &["NP_000001.1 x"],
            "6",
        );
        let expected: &str = match program {
            "blastn" => "NP_000001\tNP_000001.1\t100.000\t78\t0\t0\t1\t78\t1\t78\t1.01e-40\t145\n",
            "blastp" => "NP_000001\tNP_000001.1\t100.000\t50\t0\t0\t1\t50\t1\t50\t1.86e-39\t108\n",
            "blastx" => concat!(
                "NP_000001\tNP_000001.1\t100.000\t25\t0\t0\t1\t75\t1\t25\t2.43e-19\t57.4\n",
                "NP_000001\tNP_000001.1\t100.000\t25\t0\t0\t1\t75\t26\t50\t2.43e-19\t57.4\n",
            ),
            "tblastx" => concat!(
                "NP_000001\tNP_000001.1\t100.000\t26\t0\t0\t1\t78\t1\t78\t2.02e-18\t68.4\n",
                "NP_000001\tNP_000001.1\t100.000\t25\t0\t0\t2\t76\t2\t76\t9.89e-18\t66.1\n",
                "NP_000001\tNP_000001.1\t100.000\t25\t0\t0\t76\t2\t76\t2\t2.56e-17\t64.8\n",
                "NP_000001\tNP_000001.1\t100.000\t26\t0\t0\t78\t1\t78\t1\t3.52e-17\t64.3\n",
                "NP_000001\tNP_000001.1\t100.000\t25\t0\t0\t77\t3\t77\t3\t4.13e-15\t57.4\n",
                "NP_000001\tNP_000001.1\t100.000\t8\t0\t0\t3\t26\t3\t26\t9.14e-05\t23.1\n",
            ),
            _ => {
                assert_eq!(status, 255, "{program}: {stderr}");
                assert!(stdout.is_empty(), "{program}: stdout");
                // NCBI's `CAnnotMapperException::eBadAlignment` report in LOSAT's words.
                assert_eq!(
                    stderr,
                    "Error: Segment lengths in std-seg alignment are inconsistent with sequence \
                     types\n\n",
                    "{program}"
                );
                continue;
            }
        };
        assert_eq!(status, 0, "{program}: {stderr}");
        assert_eq!(String::from_utf8_lossy(&stdout), expected, "{program}");
        assert!(stderr.is_empty(), "{program}: {stderr}");
    }
}

// NCBI reads `-subject` into a scope without a data loader, so a subject `gnl|BL_ORD_ID|n` names
// no sequence of a database or of the subject set: its reports show the title's first word in its
// place and keep the id among `sall*` (NCBI BLAST+ 2.17.0, probe of 2026-12-23; the rows
// `pd.ord.*` of `tests/outfmt0_manifest.tsv`). A query so named is still refused, in every run:
// with `-db` NCBI's database loader finds it as the database's sequence n; how NCBI reads one
// beside `-subject`, as here, is not compared.
#[test]
fn a_subject_named_as_a_database_ordinal_is_its_own_record() {
    for (program, query_letters, subject_letters) in PROGRAMS {
        let (status, stdout, stderr) = run(
            "ordinal",
            program,
            query_letters,
            subject_letters,
            &["q1 a"],
            &["gnl|BL_ORD_ID|7 s1 x"],
            "6 sseqid sallseqid sacc saccver",
        );
        assert_eq!(status, 0, "{program}: {stderr}");
        assert!(stderr.is_empty(), "{program}: {stderr}");
        let stdout = String::from_utf8_lossy(&stdout);
        assert!(!stdout.is_empty(), "{program}: no hit");
        for line in stdout.lines() {
            assert_eq!(line, "s1\tgnl|BL_ORD_ID|7\ts1\ts1", "{program}");
        }
    }
    refused(
        "ordinal-query",
        &["gnl|BL_ORD_ID|7 a"],
        &["s1 x"],
        "6",
        "the query Seq-id gnl|BL_ORD_ID|7 of -parse_deflines names a database ordinal",
    );
}

// Line RG-XT unit U11: every program writes a subject whose first word has a range into the
// archive with its generated id and the Seq-hist alignment to the defline's id, as NCBI BLAST+
// 2.17.0 does (`CFastaReader::xCreateAlignment`; the bytes: rows `db.pd.*.range.s.11` of
// tests/db_search_manifest); LOSAT refused it before.
#[test]
fn a_subject_with_a_range_is_written_in_the_archive() {
    for &(program, query_letters, subject_letters) in &PROGRAMS {
        let (status, stdout, stderr) = run(
            "range",
            program,
            query_letters,
            subject_letters,
            &["q1 a"],
            &["s1:20-50 x"],
            "11",
        );
        assert_eq!(status, 0, "{program}: {stderr}");
        let text: String = String::from_utf8_lossy(&stdout)
            .split_whitespace()
            .collect();
        assert!(
            text.contains(
                "hist{assembly{{typepartial,dim2,segsdenseg{dim2,numseg1,ids{localstr\"Subject_1\",\
                 localstr\"s1\"},starts{0,19},lens{31}}}}}"
            ),
            "{program}: {text}"
        );
    }
}

// DECISIONS 15, 19: outfmt 6 of the programs whose NCBI reports do not change; the rows of this
// report are frozen as `pd.self.*`.
#[test]
fn one_record_as_a_query_and_a_subject_is_searched() {
    for (program, query_letters, subject_letters) in [PROGRAMS[0], PROGRAMS[1], PROGRAMS[4]] {
        let (status, stdout, stderr) = run(
            "self",
            program,
            query_letters,
            subject_letters,
            &["same1 a", "q2 b"],
            &["s2 x", "same1 a"],
            "6",
        );
        assert_eq!(status, 0, "{program}: {stderr}");
        assert!(stdout.starts_with(b"same1\tsame1\t"), "{program}");
    }
}

// DECISIONS 19 (a): NCBI stops with `eBadAlignment`, one id being DNA and protein in one scope
// (BLASTX writes the record: `blastp_and_blastx_write_a_subject_with_the_id_of_a_query`).
#[test]
fn tblastn_refuses_one_record_as_a_query_and_a_subject() {
    refused_by(
        &PROGRAMS[3..4],
        "selfmol",
        &["same1 a"],
        &["same1 a"],
        "6",
        "a query and a subject record",
    );
}

// NCBI writes the messages of both records (each title warning after the warning of its data line)
// before it stops (NCBI BLAST+ 2.17.0, these inputs, 2026-11-04); LOSAT refuses the query when it
// closes the record, as NCBI's reader would, so its messages are NCBI's first lines. BLASTX writes
// the same messages and then its rows: NCBI's for the query id `samq1`, put back (2027-01-01).
#[test]
fn one_id_of_a_query_and_a_subject_comes_after_the_records_messages() {
    let hyphen = |letters: &str| format!("{}-{}", &letters[..21], &letters[21..]);
    let (nucleotides, protein) = (hyphen(NUCLEOTIDES), hyphen(PROTEIN));
    let nucleotide_title = "same1 x ACGTACGTACGTACGTACGTACGT";
    let protein_title = "same1 t ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMN";
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    let hyphens = losat::wording::losat_text(
        "CFastaReader: Hyphens are invalid and will be ignored around line 2\n",
    );
    let nucleotide_warning = "FASTA-Reader: Title ends with at least 20 valid nucleotide characters.  Was the sequence accidentally put in the title line?\n";
    let protein_warning = "FASTA-Reader: Title ends with at least 50 valid amino acid characters.  Was the sequence accidentally put in the title line?\n";
    for (program, query, subject) in [
        (
            "blastx",
            (&nucleotides, nucleotide_title, nucleotide_warning),
            (&protein, protein_title, protein_warning),
        ),
        (
            "tblastn",
            (&protein, protein_title, protein_warning),
            (&nucleotides, nucleotide_title, nucleotide_warning),
        ),
    ] {
        let (status, stdout, stderr) = run(
            "messages",
            program,
            query.0,
            subject.0,
            &[query.1],
            &[subject.1],
            "6",
        );
        let messages = format!("{hyphens}{}{hyphens}{}", subject.2, query.2);
        if program == "blastx" {
            assert_eq!(status, 0, "{stderr}");
            assert_eq!(stderr, messages);
            assert_eq!(
                String::from_utf8_lossy(&stdout),
                concat!(
                    "same1\tsame1\t100.000\t25\t0\t0\t1\t75\t1\t25\t2.43e-19\t57.4\n",
                    "same1\tsame1\t100.000\t25\t0\t0\t1\t75\t26\t50\t2.43e-19\t57.4\n",
                )
            );
            continue;
        }
        assert_eq!(status, 1, "{program}: {stderr}");
        assert!(stdout.is_empty(), "{program}");
        assert!(
            stderr.starts_with(&messages)
                && stderr[messages.len()..]
                    .starts_with("Error: a query and a subject record have the Seq-id lcl|same1"),
            "{program}: {stderr}"
        );
    }
}

// Line RG-KB item 12d (2026-11-29; it was refused, DECISIONS 19 (b), (e)): outfmt 0 of one record
// as a query and a subject with masks is written, a run of one letter for the default DUST and SEG,
// lower case in either copy for `-lcase_masking`, as the record without masks and the other
// formats are (the bytes: the `pd.self.*` rows of `tests/outfmt0_manifest.tsv`).
#[test]
fn outfmt_0_of_one_record_with_masks_is_written() {
    let nucleotides = format!("{NUCLEOTIDES}{}{NUCLEOTIDES}", "A".repeat(64));
    let protein = format!("{PROTEIN}{}{PROTEIN}", "Q".repeat(40));
    let lower = NUCLEOTIDES.to_ascii_lowercase();
    let lower_protein = PROTEIN.to_ascii_lowercase();
    for (program, letters, off, lcase, lower_letters) in [
        ("blastn", &nucleotides, "-dust", NUCLEOTIDES, &lower),
        ("tblastx", &nucleotides, "-seg", NUCLEOTIDES, &lower),
        ("blastp", &protein, "-seg", PROTEIN, &lower_protein),
    ] {
        let written = |(status, stdout, stderr): (i32, Vec<u8>, String), what: &str| {
            let stdout = String::from_utf8_lossy(&stdout);
            assert_eq!(status, 0, "{program} {what}: {stderr}");
            assert!(
                stdout.contains("Query= same1"),
                "{program} {what}: {stdout}"
            );
        };
        for (outfmt, filter) in [("0", "yes"), ("0", "no"), ("6", "yes")] {
            let run = run_with(
                "selfmask",
                program,
                letters,
                letters,
                &["same1 a"],
                &["same1 a"],
                outfmt,
                &[off, filter],
            );
            if outfmt == "0" {
                written(run, &format!("{off} {filter}"));
            } else {
                assert_eq!(run.0, 0, "{program} outfmt 6: {}", run.2);
            }
        }
        // Lower case in one copy, in both or in neither, with and without the option.
        for (query, subject) in [
            (lcase, lower_letters.as_str()),
            (lower_letters.as_str(), lcase),
            (lcase, lcase),
        ] {
            for option in [true, false] {
                let with_option = [off, "no", "-lcase_masking"];
                let without_option = [off, "no"];
                let extra: &[&str] = if option {
                    &with_option
                } else {
                    &without_option
                };
                let run = run_with(
                    "selflc",
                    program,
                    query,
                    subject,
                    &["same1 a"],
                    &["same1 a"],
                    "0",
                    extra,
                );
                written(run, &format!("lcase {option}"));
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// TBLASTX's `nident` for a subject whose id is the query's, whose HSPs (F over Y in every column)
// have no identity: the row shows the subject's own count, 0, and the HSP's frames, alone and with
// another field of the alignment, where NCBI's formatter counts the query's letters against
// themselves (`PD-LOSAT-NCBI-DEFECTS`, #2579 class 1).
#[test]
fn tblastx_counts_a_subject_found_as_the_query_by_its_own_letters() {
    let (query, subject) = ("TTT".repeat(40), "TAC".repeat(40));
    let table = |fields: &str| {
        let extra = ["-seg", "no", "-threshold", "9"];
        let (status, out, err) = run_with(
            "tblastx-nident",
            "tblastx",
            &query,
            &subject,
            &["x"],
            &["x"],
            fields,
            &extra,
        );
        assert_eq!((status, err.as_str()), (0, ""));
        let out = String::from_utf8(out).unwrap();
        out.lines().map(str::to_string).collect::<Vec<_>>()
    };
    let alone = table("6 nident sframe");
    assert!(!alone.is_empty());
    assert!(alone.iter().all(|row| row == "0\t1"), "{alone:?}");
    let opened = table("6 nident sframe length");
    assert_eq!(opened.len(), alone.len());
    assert!(
        opened.iter().all(|row| row.starts_with("0\t1\t")),
        "{opened:?}"
    );
}

// The option reads the subject's ids; without it the same file has no conflicts.
#[test]
fn the_same_files_without_the_option_are_searched() {
    for (program, query_letters, subject_letters) in PROGRAMS {
        let dir = temp_dir("plain");
        let query = dir.join(format!("{program}.q"));
        let subject = dir.join(format!("{program}.s"));
        std::fs::write(&query, format!(">same1 a\n{query_letters}\n")).unwrap();
        std::fs::write(
            &subject,
            format!(">same1 a\n{subject_letters}\n>same1 b\n{subject_letters}\n"),
        )
        .unwrap();
        let output = losat()
            .arg(program)
            .arg("-query")
            .arg(&query)
            .arg("-subject")
            .arg(&subject)
            .args(["-outfmt", "6", "-num_threads", "1"])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{program}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

/// NCBI BLAST+ 2.17.0's error archive (outfmt 11) of a `-subject` file that stops at `line`
/// (probe `ncbi-parity-20261019/SM/subnodef`, the `*.s.*.pd.f11` runs of the five programs).
fn no_defline_archive(line: u64) -> String {
    format!(
        "Blast4-archive ::= {{\n  request {{\n    body get-request-info {{\n      request-id \"Error\"\n    }}\n  }},\n  results {{\n  }},\n  messages {{\n    {{\n      code 2,\n      message \"LOSAT query/options error: Query input doesn't start with a\n defline or comment, line {line}\"\n    }},\n    {{\n      code 2,\n      message \"Please refer to the LOSAT user manual.\"\n    }}\n  }}\n}}\n"
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:209-214 and
// c++/src/app/blast/blast_app_util.hpp:172-176: the subjects' `GetAllSeqs` turns the reader's
// `eNoDefline` into a `CInputException` (the NUL of `ends` stays in the text on standard error,
// the archive drops it); the queries keep the reader's `LOSAT query error` (NCBI's `BLAST query error`) (blast_app_util.hpp:
// 181-184). The subjects are read first. Expected bytes: NCBI 2.17.0 n1 (probe `SM/subnodef`).
#[test]
fn a_subject_without_a_first_defline_ends_with_the_input_error_of_get_all_seqs() {
    for (program, query_letters, subject_letters) in PROGRAMS {
        let dir = temp_dir("nodef");
        let clean_query = dir.join(format!("{program}.q"));
        let clean_subject = dir.join(format!("{program}.s"));
        std::fs::write(&clean_query, format!(">q1 a\n{query_letters}\n")).unwrap();
        std::fs::write(&clean_subject, format!(">s1 b\n{subject_letters}\n")).unwrap();
        let bad = |name: &str, text: String| {
            let path = dir.join(format!("{program}.{name}"));
            std::fs::write(&path, text).unwrap();
            path
        };
        let subjects = [
            (
                bad(
                    "s_data",
                    format!(";c\n\n{subject_letters}\n>s2\n{subject_letters}\n"),
                ),
                3,
            ),
            (bad("s_gap", format!(">?5\n{subject_letters}\n")), 1),
        ];
        let bad_query = bad("q_data", format!("{query_letters}\n"));
        let search = |query: &std::path::Path, subject: &std::path::Path, outfmt: &str, threads| {
            let output = losat()
                .arg(program)
                .arg("-query")
                .arg(query)
                .arg("-subject")
                .arg(subject)
                .args([
                    "-parse_deflines",
                    "-outfmt",
                    outfmt,
                    "-num_threads",
                    threads,
                ])
                .output()
                .unwrap();
            (
                output.status.code().unwrap_or(-1),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            )
        };
        for (subject, line) in &subjects {
            let message = format!(
                "LOSAT query/options error: Query input doesn't start with a defline or comment, \
                 line {line}\0\nPlease refer to the LOSAT user manual.\n"
            );
            for threads in ["1", "4", "8", "16"] {
                for query in [&clean_query, &bad_query] {
                    let got = search(query, subject, "6", threads);
                    assert_eq!(
                        got,
                        (1, String::new(), message.clone()),
                        "{program} n{threads}"
                    );
                }
                let got = search(&clean_query, subject, "11", threads);
                assert_eq!(
                    got,
                    (1, no_defline_archive(*line), message.clone()),
                    "{program} n{threads} outfmt 11"
                );
            }
        }
        let got = search(&bad_query, &clean_subject, "6", "1");
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert_eq!(
            got,
            (
                1,
                String::new(),
                losat::wording::losat_text(
                    "LOSAT query error: CFastaReader: Input doesn't start with a defline or comment \
                     around line 1\n"
                )
                .into_owned()
            ),
            "{program} query"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
// The `Run` of each of the five programs ends so. `CATCH_ALL` posts the error, which the handler
// writes to standard error at once (blast_aux.cpp:1155-1159), before `PrintErrorArchive` writes the
// error archive: in one stream of both (`2>&1`) the error comes between the archives written
// before it and the error archive (NCBI BLAST+ 2.17.0 n1, probe `ncbi-parity-20261019/SM/archorder`,
// every error of the five programs). Two errors: the reader's after the first batch's archive
// (BATCH_SIZE=1), and a `-query` file that does not open, before the search.
#[test]
fn the_error_comes_before_its_error_archive_in_one_stream() {
    const ARCHIVE: &[u8] = b"Blast4-archive ::= {";
    for (program, query_letters, subject_letters) in PROGRAMS {
        let dir = temp_dir("order");
        let subject = dir.join(format!("{program}.s"));
        std::fs::write(&subject, format!(">s1 b\n{subject_letters}\n")).unwrap();
        let bad_gi = dir.join(format!("{program}.q"));
        std::fs::write(
            &bad_gi,
            format!(">q1 a\n{query_letters}\n>gi|abc b\n{query_letters}\n"),
        )
        .unwrap();
        let missing = dir.join(format!("{program}.missing"));
        let cases: [(&PathBuf, &str, usize); 2] = [
            (
                &bad_gi,
                "LOSAT query error: Could not construct seq-id from 'gi|abc'\n",
                1,
            ),
            (
                &missing,
                "Command line argument error: Argument \"query\". File is not accessible:",
                0,
            ),
        ];
        for (query, message, batches) in cases {
            for threads in ["1", "4"] {
                let search = || {
                    let mut command = losat();
                    command
                        .arg(program)
                        .arg("-query")
                        .arg(query)
                        .arg("-subject")
                        .arg(&subject)
                        .args(["-parse_deflines", "-outfmt", "11", "-num_threads", threads])
                        .env("BATCH_SIZE", "1")
                        .env_remove("ARCHIVE_FORMAT");
                    command
                };
                let apart = search().output().unwrap();
                // One file for both streams: the two descriptors share its offset, as `2>&1`.
                let both = dir.join(format!("{program}.both"));
                let file = std::fs::File::create(&both).unwrap();
                let status = search()
                    .stdout(file.try_clone().unwrap())
                    .stderr(file)
                    .status()
                    .unwrap();
                let merged = std::fs::read(&both).unwrap();
                let what = format!("{program} {} n{threads}", query.display());
                assert_eq!(apart.status.code(), Some(1), "{what}");
                assert_eq!(status.code(), Some(1), "{what}");
                assert!(apart.stderr.starts_with(message.as_bytes()), "{what}");
                let starts: Vec<usize> = (0..apart.stdout.len())
                    .filter(|&at| apart.stdout[at..].starts_with(ARCHIVE))
                    .collect();
                assert_eq!(starts.len(), batches + 1, "{what}");
                let error_archive = *starts.last().unwrap();
                let expected = [
                    &apart.stdout[..error_archive],
                    &apart.stderr[..],
                    &apart.stdout[error_archive..],
                ]
                .concat();
                assert_eq!(
                    String::from_utf8_lossy(&merged),
                    String::from_utf8_lossy(&expected),
                    "{what}"
                );
            }
        }
    }
}

/// BLASTX reads its query file once before the search with outfmt 5 and 13 to 16, to refuse a
/// title of punctuation alone, on which NCBI crashes, before any byte (`blast_xml::prescan_queries`;
/// outfmt 11 reads the query once, as the search does, so a reader error comes first there too).
/// Under `-parse_deflines` that read stops where the search's does, so a reader error that NCBI
/// meets before it writes a title comes first: a first line that is not a defline (any format,
/// NCBI 2.17.0, probe `SM/prescan/probe.py`), or a Seq-id NCBI cannot make in the batch of the
/// record with the title. With `BATCH_SIZE=1` that record is its own batch, which NCBI writes
/// before it reads the bad Seq-id: its title (not US-ASCII) fails the first header, so NCBI writes
/// nothing and stops with its exception (rc 255), and LOSAT writes the same.
#[test]
fn blastx_reads_its_query_before_the_search_as_the_search_does() {
    let dir = temp_dir("prescan");
    let write = |name: &str, text: String| {
        let path = dir.join(format!("blastx.{name}"));
        std::fs::write(&path, text).unwrap();
        path
    };
    let subject = write("s", format!(">s1 b\n{PROTEIN}\n"));
    let later = format!(">r1 caf\u{e9} x\n{NUCLEOTIDES}\n");
    let no_defline = [
        (write("q_data", format!("{NUCLEOTIDES}\n{later}")), 1),
        (write("q_gap", format!(">?5\n{NUCLEOTIDES}\n{later}")), 1),
        (write("q_cdata", format!(";c\n\n{NUCLEOTIDES}\n{later}")), 3),
        (
            write("q_cgap", format!(";c\n\n#x\n>?5\n{NUCLEOTIDES}\n{later}")),
            4,
        ),
    ];
    let bad_gi = write(
        "q_badgi",
        format!(">r0 caf\u{e9} x\n{NUCLEOTIDES}\n>gi|abc plain\n{NUCLEOTIDES}\n"),
    );
    // A query named as a database ordinal (LOSAT's refusal, which the search makes as it reads the
    // record) before a record with a title the XML cannot write: the read before the search stops
    // where the search does, so the search's refusal comes first.
    let ordinal = write(
        "q_ordinal",
        format!(">gnl|BL_ORD_ID|7 a\n{NUCLEOTIDES}\n>r1 caf\u{e9} x\n{NUCLEOTIDES}\n"),
    );
    let search = |query: &std::path::Path, outfmt: &str, threads: &str, batch: Option<&str>| {
        let mut command = losat();
        command
            .arg("blastx")
            .arg("-query")
            .arg(query)
            .arg("-subject")
            .arg(&subject)
            .args([
                "-parse_deflines",
                "-outfmt",
                outfmt,
                "-num_threads",
                threads,
            ])
            .env_remove("BATCH_SIZE");
        if let Some(batch) = batch {
            command.env("BATCH_SIZE", batch);
        }
        let output = command.output().unwrap();
        (
            output.status.code().unwrap_or(-1),
            output.stdout,
            String::from_utf8_lossy(&output.stderr).into_owned(),
        )
    };
    for threads in ["1", "4"] {
        for (query, line) in &no_defline {
            // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
            let message = losat::wording::losat_text(&format!(
                "LOSAT query error: CFastaReader: Input doesn't start with a defline or comment \
                 around line {line}\n"
            ))
            .into_owned();
            for outfmt in ["5", "11", "15", "16"] {
                let (status, stdout, stderr) = search(query, outfmt, threads, None);
                assert_eq!(
                    (status, stderr.as_str()),
                    (1, message.as_str()),
                    "line {line} outfmt {outfmt} n{threads}"
                );
                if outfmt == "5" {
                    assert!(stdout.is_empty(), "line {line} n{threads}");
                }
            }
        }
        for outfmt in ["5", "11", "16"] {
            let (status, stdout, stderr) = search(&bad_gi, outfmt, threads, None);
            assert_eq!(
                (status, stderr.as_str()),
                (
                    1,
                    "LOSAT query error: Could not construct seq-id from 'gi|abc'\n"
                ),
                "gi|abc outfmt {outfmt} n{threads}"
            );
            if outfmt == "5" {
                assert!(stdout.is_empty(), "gi|abc n{threads}");
            }
        }
        let (status, stdout, stderr) = search(&ordinal, "5", threads, None);
        assert_eq!(status, 1, "ordinal n{threads}: {stderr}");
        assert!(stdout.is_empty(), "ordinal n{threads}");
        assert!(
            stderr.contains(
                "the query Seq-id gnl|BL_ORD_ID|7 of -parse_deflines names a database ordinal"
            ),
            "ordinal n{threads}: {stderr}"
        );
        // The first record is its own batch, which NCBI writes before it reads `>gi|abc`: its title
        // fails the header (`BlastOutput_query-def`), nothing is written, and NCBI stops with its
        // exception (`tests/fixtures/outfmt16/prescan_badgi_blastx_5.*`, NCBI BLAST+ 2.17.0 on the
        // same two files).
        let (status, stdout, stderr) = search(&bad_gi, "5", threads, Some("1"));
        let frozen = |extension: &str| {
            // NCBI's bytes in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            let bytes = std::fs::read(
                PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                    .join("tests/fixtures/outfmt16")
                    .join(format!("prescan_badgi_blastx_5.{extension}")),
            )
            .unwrap();
            losat::wording::losat_output_bytes(&bytes).into_owned()
        };
        let code = String::from_utf8(frozen("rc")).unwrap();
        assert_eq!(
            status,
            code.trim().parse::<i32>().unwrap(),
            "gi|abc BATCH_SIZE=1 n{threads}: {stderr}"
        );
        assert_eq!(stdout, frozen("out"), "gi|abc BATCH_SIZE=1 n{threads}");
        assert_eq!(
            stderr.as_bytes(),
            frozen("err"),
            "gi|abc BATCH_SIZE=1 n{threads}"
        );
    }
}

// BLASTP's query-anchored formats write the record that is both the query and the subject as two rows
// (selfseg3, where NCBI BLAST+ 2.17.0 aborts; line RG-ID E5): the report is that of the same query
// under another id, whose bytes are NCBI's (row `db.of1.bp.selfseg3`; formats 1 to 4 with the query
// `qa` before it, 2027-01-01). `BATCH_SIZE=1` and `LOSAT_X_BPQBLOCK=1` make each query a block of its
// own; the search of all queries writes the same.
#[test]
fn blastp_query_anchored_writes_a_record_that_is_the_query_and_the_subject() {
    let of1 = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1");
    let dir = temp_dir("anchored-blocks");
    let first = std::fs::read_to_string(of1.join("qa.fa")).unwrap();
    let record = std::fs::read_to_string(of1.join("selfseg3.fa")).unwrap();
    let (query, other) = (dir.join("q.fa"), dir.join("other.fa"));
    std::fs::write(&query, format!("{first}{record}")).unwrap();
    let renamed = record.replacen(">selfseg3", ">sxlfseg3", 1);
    assert_ne!(renamed, record);
    std::fs::write(&other, format!("{first}{renamed}")).unwrap();
    for outfmt in ["1", "2", "3", "4"] {
        let run = |query: &Path, blocks: &str, threads: &str| {
            let output = losat()
                .arg("blastp")
                .arg("-query")
                .arg(query)
                .arg("-subject")
                .arg(of1.join("selfseg3.fa"))
                .args(["-parse_deflines", "-seg", "yes", "-outfmt", outfmt])
                .args(["-num_threads", threads])
                .env("BATCH_SIZE", "1")
                .env("LOSAT_X_BPQBLOCK", blocks)
                .output()
                .unwrap();
            let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
            assert_eq!(
                output.status.code(),
                Some(0),
                "{outfmt} {blocks} n{threads}: {stderr}"
            );
            String::from_utf8(output.stdout).unwrap()
        };
        let expected = run(&other, "0", "1").replace("sxlfseg3", "selfseg3");
        assert!(
            expected.contains("Query= selfseg3 split diagonal\n"),
            "{outfmt}: {expected}"
        );
        for (blocks, threads) in [("0", "1"), ("0", "4"), ("1", "1"), ("1", "4")] {
            assert_eq!(
                run(&query, blocks, threads),
                expected,
                "{outfmt} {blocks} n{threads}"
            );
        }
    }
}

/// A run of `losat ARGS` in the fixture directory `tests/db_search/of1`: the exit status, the
/// standard output and the standard error.
fn of1_run(args: &[&str]) -> (i32, String, String) {
    let of1 = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1");
    let output = losat().current_dir(&of1).args(args).output().unwrap();
    (
        output.status.code().unwrap_or(-1),
        String::from_utf8(output.stdout).unwrap(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

// Line RG T3b (PD-LOSAT-NCBI-DEFECTS 1.23, 1.28): `bself.fa` is a record whose second copy of its first
// 80 letters (5 letters inserted in the middle) aligns best and whose ungapped third copy holds the
// longest segment. With the record as the query (`-query_loc 1-80`) and the subject (`-subject_loc
// 81-325`) under `-parse_deflines`, NCBI BLAST+ 2.17.0's merge of formats 1 to 4 takes the two for one
// sequence and aborts (`double free or corruption (out)`, exit 134; probes `bn.t3b.bself.f1` to `f4`).
// BLASTN writes the subject as a sequence of its own: the report of the same search whose query has
// another id, that id apart. NCBI writes that report whole, with exit status 0 (2027-01-01).
#[test]
fn blastn_writes_a_subject_that_repeats_the_query_as_a_sequence_of_its_own() {
    let dir = temp_dir("blastn_repeated_record");
    let of1 = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1");
    let text = std::fs::read_to_string(of1.join("bself.fa")).unwrap();
    assert_eq!(text.matches("bself").count(), 1);
    let renamed = dir.path().join("bself.fa");
    std::fs::write(&renamed, text.replace("bself", "bselq")).unwrap();
    for outfmt in ["0", "1", "4"] {
        let report = |query: &str, threads: &str| {
            let (status, stdout, stderr) = of1_run(&[
                "blastn",
                "-task",
                "blastn",
                "-query",
                query,
                "-subject",
                "bself.fa",
                "-parse_deflines",
                "-query_loc",
                "1-80",
                "-subject_loc",
                "81-325",
                "-outfmt",
                outfmt,
                "-num_threads",
                threads,
            ]);
            assert_eq!(status, 0, "{query} outfmt {outfmt} n{threads}: {stderr}");
            assert_eq!(stderr, "", "{query} outfmt {outfmt} n{threads}");
            stdout
        };
        let expected = report(renamed.to_str().unwrap(), "1").replace("bselq", "bself");
        assert!(expected.contains("Query= bself"), "{expected}");
        for threads in ["1", "4"] {
            assert_eq!(
                report("bself.fa", threads),
                expected,
                "outfmt {outfmt} n{threads}"
            );
        }
    }
}

// Line RG T3b and T3c (PD-LOSAT-NCBI-DEFECTS 1.28, 1.39): a database sequence whose Seq-align id
// (`*qid`: `lcl|Query_1`) or display id (`*qgi`: `gi|777|lcl|Query_1`) is the id that NCBI BLAST+ gives
// the first query read without `-parse_deflines`, for BLASTN (`bnqid`, `bnqgi`), BLASTX (`bxqid`,
// `bxqgi`: proteins) and TBLASTX (`txqid`, `txqgi`). BLASTN's formats 0 to 4 in NCBI show the query's
// title for it, and for the Seq-align id its letters (probes `bn.t3b.d.qid.f1`, `bn.t3b.d.qgi.f1`). NCBI's merge of the Seq-align id throws (exit 255, probes
// `bx.t3c.d.qid.f1`, `tx.t3c.d.qid.f1`), and for the display id its description line shows the query's
// title (`tx.t3c.d.qgi.f1`). Line RG item X7-1 (PD-LOSAT-NCBI-DEFECTS 1.128): their outfmt 0 shows
// the query in the sequence's place (NCBI BLAST+ 2.17.0, exit 0: BLASTX `Query_1 bxq coding query
// in six frames`, `Length=1229` for the protein of 125 letters; TBLASTX the query's title; probes
// `bx.qid.f0`, `tx.qid.f0` of `x71/probe2` and `x71/fix2/of0`).
// Each writes the report, whose hit is the database sequence itself (line RG-ID E1, E3 and E4):
// outfmt 0's section is that of NCBI's search with `-parse_deflines` (rows
// `db.x7.pdf0.{bn,bx,tx}.*`), where the query's id is another.
#[test]
fn blastn_blastx_and_tblastx_write_a_database_sequence_named_as_a_query() {
    let frozen = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/db_search");
    // The query's section of a report of outfmt 0, without the names of the database.
    let section = |report: &str| {
        let start = report.find("Query= ").expect("the query's section");
        let end = report.find("\nLambda").expect("the end of the section");
        report[start..end].to_string()
    };
    for (program, options, query, db, title) in [
        (
            "blastx",
            &[][..],
            "bxq.fa",
            "bxqid",
            "Query_1 protein named as the query",
        ),
        (
            "blastx",
            &[],
            "bxq.fa",
            "bxqgi",
            "Query_1 protein with display id",
        ),
        (
            "blastn",
            &["-task", "blastn"],
            "bnq.fa",
            "bnqid",
            "Query_1 db copy of query one",
        ),
        (
            "blastn",
            &["-task", "blastn"],
            "bnq.fa",
            "bnqgi",
            "Query_1 db gi copy",
        ),
        (
            "tblastx",
            &[],
            "txq.fa",
            "txqid",
            "Query_1 nucleotide named as the query",
        ),
        (
            "tblastx",
            &[],
            "txq.fa",
            "txqgi",
            "Query_1 nucleotide with display id",
        ),
    ] {
        let (molecule, kind) = (&db[..2], &db[2..]);
        for outfmt in ["0", "1", "3"] {
            let search = [program, "-query", query, "-db", db, "-outfmt", outfmt];
            let (status, stdout, stderr) = of1_run(&[&search, options].concat());
            assert_eq!(status, 0, "{db} outfmt {outfmt}: {stderr}");
            assert!(
                stdout.contains(&format!("\n{title} ")),
                "{db} outfmt {outfmt}: {stdout}"
            );
            if outfmt == "0" {
                let row = format!("db.x7.pdf0.{molecule}.{kind}.out");
                let ncbi = std::fs::read_to_string(frozen.join(row)).unwrap();
                assert_eq!(section(&stdout), section(&ncbi), "{db}");
            }
        }
    }
}

// Line RG-ID E1: a `-subject` record that repeats the query (one id, title and letters, `-parse_deflines`)
// is a sequence of its own in TBLASTX's reports: each is the report of the same search whose query has
// another id, that id apart, at 1 and 4 threads and with `BATCH_SIZE=1`. NCBI BLAST+ 2.17.0 writes that
// report for the other id (`db.of1.tx.*` searches, ws 2026-12-31); for one id its `CAlnMix` takes the
// two for one sequence, so its formats 1 to 4 leave out the row of the subject's best alignment
// (`txself.fa`) or end with an exception of the merge, exit status 255 (`txrep2.fa`, one record of two
// copies of a coding piece: `Start iterator already exists for seq2`; `txmg0.fa`, a tandem record:
// `Infinite loop detected`).
#[test]
fn tblastx_writes_a_subject_that_repeats_the_query_as_a_sequence_of_its_own() {
    let dir = temp_dir("tblastx_repeated_record");
    let of1 = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1");
    let itself: &[&str] = &["-subject", "txself.fa"];
    let rep2: &[&str] = &["-subject", "txrep2.fa", "-subject_loc", "301-600"];
    let first: &[&str] = &[rep2, &["-query_loc", "1-300"]].concat();
    let mg0: &[&str] = &[
        "-subject",
        "txmg0s.fa",
        "-subject_loc",
        "154-303",
        "-seg",
        "no",
    ];
    // (query, its id and another, the search's options, `BATCH_SIZE`, outfmt)
    let ids = [("txself", "txselq"), ("rep2", "repq"), ("mg0", "mgq")];
    let cases: [(&str, (&str, &str), &[&str], Option<&str>, &str); 11] = [
        ("txself.fa", ids[0], itself, None, "0"),
        ("txself.fa", ids[0], itself, None, "1"),
        ("txself.fa", ids[0], itself, None, "4"),
        ("txrep2.fa", ids[1], first, None, "0"),
        ("txrep2.fa", ids[1], first, None, "1"),
        ("txrep2.fa", ids[1], first, None, "3"),
        ("txrep2b.fa", ids[1], rep2, Some("1"), "1"),
        ("txrep2b.fa", ids[1], rep2, None, "2"),
        ("txmg0.fa", ids[2], mg0, None, "0"),
        ("txmg0.fa", ids[2], mg0, None, "1"),
        ("txmg0.fa", ids[2], mg0, None, "4"),
    ];
    for (query, (id, other), options, batch_size, outfmt) in cases {
        let text = std::fs::read_to_string(of1.join(query)).unwrap();
        let renamed = dir.path().join(query);
        std::fs::write(&renamed, text.replace(id, other)).unwrap();
        let report = |query: &Path, threads: &str| {
            let mut command = losat();
            command
                .current_dir(&of1)
                .args(["tblastx", "-parse_deflines", "-query"])
                .arg(query)
                .args(options)
                .args(["-outfmt", outfmt, "-num_threads", threads]);
            if let Some(size) = batch_size {
                command.env("BATCH_SIZE", size);
            }
            let output = command.output().unwrap();
            let what = format!("{query:?} {batch_size:?} outfmt {outfmt} n{threads}");
            assert_eq!(String::from_utf8_lossy(&output.stderr), "", "{what}");
            assert_eq!(output.status.code(), Some(0), "{what}");
            String::from_utf8(output.stdout).unwrap()
        };
        let expected = report(&renamed, "1").replace(other, id);
        assert!(expected.contains(&format!("Query= {id} ")), "{expected}");
        for threads in ["1", "4"] {
            assert_eq!(
                report(Path::new(query), threads),
                expected,
                "{query} {batch_size:?} outfmt {outfmt} n{threads}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:142-165
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
/// Two subjects whose ids match (`pdb|1ABC|A`, `pdb|1ABC|`), in either order, with a query
/// `pdb|1ABC|A`: BLASTN and TBLASTX write each in a `Hit` of its own of the XML and JSON reports,
/// with its own title, letters, identities and, in TBLASTX, the frames of its minus strand, counted
/// from the end of its own length. NCBI puts both in one `Hit` and reads the HSPs of `pdb|1ABC|A`
/// in the query, which its scope finds by that id. `tests/fixtures/outfmt16/pd_join_*`: the reports
/// of NCBI BLAST+ 2.17.0 for the same records with ids that do not match (line RG-ID, TBLASTX
/// 2026-12-31, BLASTN 2027-01-01), the ids then put back.
#[test]
fn two_subjects_whose_ids_match_are_two_hits_of_their_own_letters() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    for (program, options) in [
        ("blastn", &["-task", "blastn", "-dust", "no"][..]),
        ("tblastx", &["-seg", "no"][..]),
    ] {
        for order in ["ab", "ba"] {
            for outfmt in ["5", "15", "16"] {
                let case = format!("pd_join_{program}_{order}_{outfmt}");
                let output = losat()
                    .current_dir(root)
                    .args([program, "-query", "tests/fasta/outfmt0/pd_join_q.fna"])
                    .arg("-subject")
                    .arg(format!("tests/fasta/outfmt0/pd_join_{order}_n.fna"))
                    .args(["-parse_deflines", "-num_threads", "1", "-outfmt", outfmt])
                    .args(options)
                    .output()
                    .unwrap();
                assert_eq!(String::from_utf8_lossy(&output.stderr), "", "{case}");
                assert_eq!(output.status.code(), Some(0), "{case}");
                let frozen = root.join(format!("tests/fixtures/outfmt16/{case}.out"));
                // NCBI's bytes in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    String::from_utf8_lossy(&losat::wording::losat_output_bytes(
                        &std::fs::read(frozen).unwrap()
                    )),
                    "{case}"
                );
            }
        }
    }
}

/// DELTABLAST `-save_pssm_after_last_round` (one round) against a database sequence `lcl|Query_1`
/// whose letters differ from the query's inside the HSP: NCBI writes the batch's report, then
/// `ComputePssmForNextPsiBlastIteration` reads the found query's letters from the scope for the
/// saved PSSM (`deltablast_app.cpp:353-398`). LOSAT writes the same report and saves the same PSSM
/// (NCBI 2.17.0's bytes of row db.x7.dl.save.sub).
#[test]
fn deltablast_save_last_pssm_reads_the_found_querys_letters() {
    let dir = temp_dir("deltablast_save_last_pssm_x7");
    let tests_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let pssm_path = dir.path().join("out.pssm");
    let output = losat()
        .current_dir(&tests_dir)
        .args([
            "deltablast",
            "-db",
            "db_search/x7r/psub",
            "-query",
            "db_search/x7r/pq.fa",
            "-rpsdb",
            "db_search/delta/deltatest",
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            pssm_path.to_str().unwrap(),
            "-outfmt",
            "6 qseqid sseqid evalue",
        ])
        .output()
        .unwrap();
    let frozen =
        |name: &str| std::fs::read(tests_dir.join("fixtures/db_search").join(name)).unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "stderr: {stderr}");
    assert_eq!(output.stdout, frozen("db.x7.dl.save.sub.out"));
    assert_eq!(output.stdout, b"anything\tQuery_1\t8.31e-63\n");
    assert!(output.stderr.is_empty(), "stderr: {stderr}");
    assert_eq!(
        std::fs::read(&pssm_path).unwrap(),
        frozen("db.x7.dl.save.sub.pssm")
    );
}

/// The subject records of the kept-pair lower-case test: one record `gb|KCW91004|` with lower case
/// at letters 1-12 and 40-50 (inside the searched interval's HSP rows), and one with lower case at
/// letters 94-100 (a run that starts inside the HSP and ends past it), with NCBI BLAST+ 2.17.0's
/// outfmt 0 `Sbjct` letters of the two rows of the HSP in PSI-BLAST and DELTA-BLAST.
const KEPT_LCASE_SUBJECTS: [(&str, [&str; 2]); 2] = [
    (
        "fnkhnlmkpaphDNKLGSCRKNSWNFHYREHPEQNSNVTcptrcypatnmTNDGADVDKRYIFQPHEMQPLKCETGWWNPQDALTRNIYSKRAKSEYIDMVWQVKMQLTENAEMQYGIRA",
        [
            "wflqptynmsnpIDVQAKLYSRRITNQFTHAFWLHDMIIfgdnsisdcfpHLNEEPSPAS",
            "QHMYLRRSNKFMAVEGVAPGWEKCQCVGANPAPKCT",
        ],
    ),
    (
        "FNKHNLMKPAPHDNKLGSCRKNSWNFHYREHPEQNSNVTCPTRCYPATNMTNDGADVDKRYIFQPHEMQPLKCETGWWNPQDALTRNIYSKRAkseyidmVWQVKMQLTENAEMQYGIRA",
        [
            "WFLQPTYNMSNPIDVQAKLYSRRITNQFTHAFWLHDMIIFGDNSISDCFPHLNEEPSPAS",
            "QHMYLRRSNKFMAVEGVAPGWEKCQCVGANPAPkct",
        ],
    ),
];

/// NCBI BLAST+ 2.17.0's outfmt 0 block (from the hit's `>` line to the line before `Lambda`) of the
/// kept pair, with the program's score line and the subject rows' letters.
fn kept_lcase_ncbi_outfmt_0(score: &str, [first, second]: [&str; 2]) -> String {
    let first = format!("Sbjct  1    {first}  60");
    let second = format!("Sbjct  61   {second}  96");
    [
        ">KCW91004.1 q weak_unver pos2",
        "Length=320",
        "",
        score,
        " Identities = 3/96 (3%), Positives = 15/96 (16%), Gaps = 0/96 (0%)",
        "",
        "Query  205  NLMKPAPHDNKLGSCRKNSWNFHYREHPEQNSNVTCPTRCYPATNMTNDGADVDKRYIFQ  264",
        "              ++P  + +     +   ++            +         +         ++     ",
        first.as_str(),
        "",
        "Query  265  PHEMQPLKCETGWWNPQDALTRNIYSKRAKSEYIDM  300",
        "             H       +                  A       ",
        second.as_str(),
        "",
        "",
        "",
    ]
    .map(|line| format!("{line}\n"))
    .concat()
}

/// NCBI BLAST+ 2.17.0's outfmt 1 block (from the first row to the line before `Lambda`) of the kept
/// pair, for both subject records and both programs.
const KEPT_LCASE_NCBI_OUTFMT_1: &str = concat!(
    "KCW91004.1  205  NLMKPAPHDNKLGSCRKNSWNFHYREHPEQNSNVTCPTRCYPATNMTNDGADVDKRYIFQ  264\n",
    "KCW91004.1  1    WFLQ.TYNMSNPIDVQAKLYSRRITNQFTHAFWLHDMIIFGDNSISDCFPHLNEEPSPAS  60\n",
    "\n",
    "KCW91004.1  265  PHEMQPLKCETGWWNPQDALTRNIYSKRAKSEYIDM  300\n",
    "KCW91004.1  61   Q.MYLRRSNKFMAVEGVAPGWEKCQCVG.NPAPKCT  96\n",
    "\n",
    "\n",
);

/// The lines of `report` from the first line that starts with `first` to the line before `Lambda`.
fn block_from(report: &str, first: &str) -> String {
    report
        .split_inclusive('\n')
        .skip_while(|line| !line.starts_with(first))
        .take_while(|line| !line.starts_with("Lambda"))
        .collect()
}

/// `program`'s search of the kept pair: the query `gb|KCW91004.1|` against the record of the file
/// `subject`, interval 5-100, with `-lcase_masking`.
fn kept_lcase_search(program: &str, subject: &Path, outfmt: &str) -> Command {
    let mut command = losat();
    command
        .current_dir(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests"))
        .args([
            program,
            "-query",
            "db_search/x76/qpp_weak_unver_2.faa",
            "-subject",
        ])
        .arg(subject)
        .args(["-subject_loc", "5-100", "-parse_deflines", "-lcase_masking"])
        .args(["-evalue", "1e-10", "-outfmt", outfmt, "-num_threads", "1"]);
    command
}

/// BLASTP shows the subject of the kept pair itself, its letters 5 to 100 in the case of its
/// record, in outfmt 0 to 4 (PD-LOSAT-NCBI-DEFECTS #2709): the blocks of NCBI BLAST+ 2.17.0 with
/// the subject id `gb|QCW91004|`, which is no shorter form of the query's, and `KCW91004` put back
/// in its output (2027-01-02).
#[test]
fn lower_case_of_a_kept_found_subject_is_its_own_in_blastp() {
    let dir = temp_dir("kept_lcase_own");
    let query = [
        "NLMKPAPHDNKLGSCRKNSWNFHYREHPEQNSNVTCPTRCYPATNMTNDGADVDKRYIFQ",
        "PHEMQPLKCETGWWNPQDALTRNIYSKRAKSEYIDM",
    ];
    for (index, (letters, _)) in KEPT_LCASE_SUBJECTS.into_iter().enumerate() {
        let subject = dir.path().join(format!("s{index}.fa"));
        std::fs::write(
            &subject,
            format!(">gb|KCW91004| kc12c weak_unver subject\n{letters}\n"),
        )
        .unwrap();
        let own = [&letters[4..64], &letters[64..100]];
        let dots = own.map(|row| ".".repeat(row.len()));
        let pairwise = format!(
            ">KCW91004 kc12c weak_unver subject\nLength=120\n\n \
             Score = 209 bits (531),  Expect = 9e-74, Method: Compositional matrix adjust.\n \
             Identities = 96/96 (100%), Positives = 96/96 (100%), Gaps = 0/96 (0%)\n\n\
             Query  205  {}  264\n            {}\nSbjct  5    {}  64\n\n\
             Query  265  {}  300\n            {}\nSbjct  65   {}  100\n\n\n\n",
            query[0], query[0], own[0], query[1], query[1], own[1],
        );
        let anchored = |[first, second]: [&str; 2]| {
            format!(
                "KCW91004.1  205  {}  264\nKCW91004    5    {first}  64\n\n\
                 KCW91004.1  265  {}  300\nKCW91004    65   {second}  100\n\n\n",
                query[0], query[1],
            )
        };
        let dots = anchored([&dots[0], &dots[1]]);
        let shown = anchored(own);
        for (outfmt, first, expected) in [
            ("0", ">KCW91004", &pairwise),
            ("1", "KCW91004.1  205", &dots),
            ("2", "KCW91004.1  205", &shown),
            ("3", "KCW91004.1  205", &dots),
            ("4", "KCW91004.1  205", &shown),
        ] {
            let output = kept_lcase_search("blastp", &subject, outfmt)
                .output()
                .unwrap();
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(
                output.status.code(),
                Some(0),
                "s{index} outfmt {outfmt}: {stderr}"
            );
            let block = block_from(&String::from_utf8_lossy(&output.stdout), first);
            assert_eq!(&block, expected, "s{index} outfmt {outfmt}");
        }
    }
}

/// Review 7 High-1 of #2072 (line WUX D-59-3, D-59-12): with `-lcase_masking`, the subject masks
/// of a found pair that the remap keeps (query `gb|KCW91004.1|`, subject `gb|KCW91004|`, interval
/// 5-100) are kept by the HSP's searched coordinates, which the remap does not move: before the
/// fix they were moved back by the interval's start (a debug build panicked with an overflow, a
/// release build dropped the run at the HSP's end). Outfmt 0 shows NCBI's bytes for PSI-BLAST and
/// DELTA-BLAST (probe wux59/sloc/lc7c-probe.txt, 2026-12-18); BLASTP shows the subject itself
/// ([`lower_case_of_a_kept_found_subject_is_its_own_in_blastp`]). Outfmt 1 is NCBI's but for
/// letter case: NCBI shows no lower case on the found query's subject row of a weak find in its
/// query-anchored reports (also without `-subject_loc`), which LOSAT does; that is the known
/// v0.2.0 difference X7-LCWEAK of line RG-XT (remaining-gaps-20261112/X/xt/x7/INBOX.md, fixed in
/// v0.2.1), so the case of that block is not compared here.
#[test]
fn lower_case_of_a_kept_found_subject_under_subject_loc_is_kept_at_the_searched_coordinates() {
    let dir = temp_dir("kept_lcase");
    let compositional =
        " Score = 209 bits (531),  Expect = 9e-74, Method: Compositional matrix adjust.";
    let delta = " Score = 213 bits (542),  Expect = 2e-75, Method: Composition-based stats.";
    for (index, (letters, rows)) in KEPT_LCASE_SUBJECTS.into_iter().enumerate() {
        let subject = dir.path().join(format!("s{index}.fa"));
        std::fs::write(
            &subject,
            format!(">gb|KCW91004| kc12c weak_unver subject\n{letters}\n"),
        )
        .unwrap();
        for (program, score) in [("psiblast", compositional), ("deltablast", delta)] {
            for outfmt in ["0", "1"] {
                let mut command = kept_lcase_search(program, &subject, outfmt);
                if program == "deltablast" {
                    command.args(["-rpsdb", "db_search/delta/deltatest"]);
                }
                let output = command.output().unwrap();
                let stdout = String::from_utf8_lossy(&output.stdout);
                let stderr = String::from_utf8_lossy(&output.stderr);
                let case = format!("{program} s{index} outfmt {outfmt}");
                assert_eq!(output.status.code(), Some(0), "{case}: {stderr}");
                if outfmt == "0" {
                    let block = block_from(&stdout, ">KCW91004.1");
                    assert_eq!(block, kept_lcase_ncbi_outfmt_0(score, rows), "{case}");
                } else {
                    let block = block_from(&stdout, "KCW91004.1  205");
                    assert_eq!(
                        block.to_ascii_uppercase(),
                        KEPT_LCASE_NCBI_OUTFMT_1,
                        "{case}"
                    );
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1027-1054
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:295-304
/// The messages of a query that repeats an earlier query's id with more letters, in the order of
/// NCBI BLAST+ 2.17.0 (`ncbi`: its words, `{read}` for the message of the read past the earlier
/// record's end; probe of 2026-12-26, the same with `-db`): in the warning of outfmt 6 and in the
/// `Iteration_message` of outfmt 5.
#[test]
fn the_messages_of_a_query_read_past_its_earlier_record_are_in_ncbi_s_order() {
    let not_computed = "Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options";
    let reset = "Composition-based statistics cannot be used with the IDENTITY matrix, resetting the composition-based statistics option to 0";
    let protein = "MKVLAAGIVGLLLAQWERTYHKDENPSTCWFGRRKLMDEVQ";
    let nucleotides = "ATGAAAGTTCTGGCGGCGGGTATTGTGGGTCTGCTGCTGGCGCAGTGGGAACGTACC";
    let identity: &[&str] = &["-matrix", "IDENTITY"];
    let twice = |letters: &str| format!(">q1 a\n{letters}\n>q1 b\n{letters}{letters}\n");
    let unknown = twice(&"X".repeat(30));
    let valid = twice(protein);
    let mixed = format!("{valid}>q4\n{}\n", "X".repeat(30));
    let translated = twice(&"N".repeat(30));
    // A batch that is not searched; IDENTITY's reset with a batch of valid queries, with a query
    // of X beside them, and with a batch that is not searched.
    let not_searched = format!("{not_computed} {{read}}");
    let around = format!("{{read}} {reset} {{read}}");
    let before = format!("{{read}} {reset}");
    let after = format!("{reset} {{read}}");
    let dir = temp_dir("message-order");
    for (name, program, queries, end, options, ncbi) in [
        ("n", "blastx", &translated, 30, &[][..], &not_searched),
        ("n", "tblastx", &translated, 30, &[][..], &not_searched),
        ("valid", "blastp", &valid, 41, identity, &around),
        ("mixed", "blastp", &mixed, 41, identity, &before),
        ("x", "blastp", &unknown, 30, identity, &after),
        ("valid", "tblastn", &valid, 41, identity, &around),
        ("mixed", "tblastn", &mixed, 41, identity, &before),
        ("x", "tblastn", &unknown, 30, identity, &after),
    ] {
        let case = format!("{program}.{name}");
        let letters = match program {
            "tblastn" | "tblastx" => nucleotides,
            _ => protein,
        };
        let (query, subject) = (dir.join(format!("{case}.q")), dir.join(format!("{case}.s")));
        std::fs::write(&query, queries).unwrap();
        std::fs::write(&subject, format!(">s1 s\n{letters}\n")).unwrap();
        let read = format!("CSeqVector_CI: cannot locate segment at {end}");
        let messages = ncbi.replace("{read}", &read);
        let search = |outfmt: &str| {
            let output = losat()
                .arg(program)
                .arg("-query")
                .arg(&query)
                .arg("-subject")
                .arg(&subject)
                .args(["-parse_deflines", "-num_threads", "1", "-outfmt", outfmt])
                .args(options)
                .output()
                .unwrap();
            let stderr = String::from_utf8(output.stderr).unwrap();
            assert!(output.status.success(), "{case} outfmt {outfmt}: {stderr}");
            (String::from_utf8(output.stdout).unwrap(), stderr)
        };
        // The second query's line; NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        let (_, stderr) = search("6");
        assert_eq!(
            stderr.lines().nth(1),
            Some(&*losat::wording::losat_text(&format!(
                "Warning: [{program}] q1 a: {messages} "
            ))),
            "{case} outfmt 6"
        );
        let (stdout, _) = search("5");
        assert_eq!(
            stdout
                .lines()
                .filter(|line| line.contains("<Iteration_message>"))
                .nth(1)
                .map(str::trim_start),
            Some(&*losat::wording::losat_text(&format!(
                "<Iteration_message>q1 a:  q1 a: {messages}  No hits found</Iteration_message>"
            ))),
            "{case} outfmt 5"
        );
    }
}

/// DELTABLAST's `-subject` set of several records read with `-parse_deflines`, searched by several
/// queries (the first round makes one result for each query and record, which share the set's
/// parsed records and tabular ids): each pair's row has its own record's ids (`sseqid`, `sacc`,
/// `saccver`), whatever the pair's place among the results, and a record without a hit has none.
/// The rows are NCBI BLAST+ 2.17.0's.
#[test]
fn deltablast_subject_set_rows_show_each_records_parsed_ids_for_each_query() {
    let tests_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let dir = temp_dir("deltablast_set_ids");
    let letters: String =
        std::fs::read_to_string(tests_dir.join("db_search/x76/qpp_weak_unver_2.faa"))
            .unwrap()
            .lines()
            .skip(1)
            .collect();
    let queries = dir.path().join("q.fa");
    std::fs::write(
        &queries,
        format!(">sp|Q00001|qa first\n{letters}\n>sp|Q00002|qb second\n{letters}\n"),
    )
    .unwrap();
    let subjects = dir.path().join("s.fa");
    std::fs::write(
        &subjects,
        format!(
            ">sp|P00001|a one\n{letters}\n>emb|X00002.1|b two\n{letters}\n>plain three\n{letters}\n\
             >sp|P00004.2|d four\nMKVLAAGIVGLLLAQWERTYHKDENPSTCWFGRRKLMDEVQ\n"
        ),
    )
    .unwrap();
    let mut expected = String::new();
    for query in ["sp|Q00001|qa", "sp|Q00002|qb"] {
        for row in [
            "sp|P00001|a\tP00001\tP00001\t0.0",
            "emb|X00002.1|b\tX00002\tX00002.1\t1.13e-62",
            "plain\tplain\tplain\t0.0",
        ] {
            expected.push_str(&format!("{query}\t{row}\n"));
        }
    }
    for threads in ["1", "4"] {
        let output = losat()
            .current_dir(&tests_dir)
            .args(["deltablast", "-query"])
            .arg(&queries)
            .arg("-subject")
            .arg(&subjects)
            .args(["-rpsdb", "db_search/delta/deltatest", "-parse_deflines"])
            .args(["-evalue", "1e-10", "-num_threads", threads])
            .args(["-outfmt", "6 qseqid sseqid sacc saccver evalue"])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{threads} threads: {stderr}");
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            expected,
            "{threads} threads"
        );
    }
}

/// The same with a subject of a query's id (line RG-XT item X7-6, row
/// `db.x76.deltablast.split.p2.f6` with a second query): NCBI counts the hits of both queries on
/// subject `s1` in the letters of query `s1` (5.234 %). LOSAT counts them in the subject's own: the
/// rows are NCBI BLAST+ 2.17.0's with the query named `zz1`, `s1` put back (2027-01-03).
#[test]
fn deltablast_subject_set_with_a_query_of_a_subjects_id_counts_the_subjects_letters() {
    let tests_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let dir = temp_dir("deltablast_set_found");
    let fixtures = tests_dir.join("db_search/x76");
    let letters = |text: &str| -> String { text.lines().skip(1).collect() };
    let first = std::fs::read_to_string(fixtures.join("qpp_split.faa")).unwrap();
    let subjects = std::fs::read_to_string(fixtures.join("sp_split.fa")).unwrap();
    let records: Vec<&str> = subjects
        .split('>')
        .filter(|record| !record.is_empty())
        .collect();
    let queries = dir.path().join("q.fa");
    std::fs::write(
        &queries,
        format!(
            "{}\n>q2 second query\n{}\n",
            first.trim_end(),
            letters(records[0])
        ),
    )
    .unwrap();
    let set = dir.path().join("s.fa");
    std::fs::write(
        &set,
        format!(
            "{}\n>s3 third unrelated\nMKVLAAGIVGLLLAQWERTYHKDENPSTCWFGRRKLMDEVQ\n",
            subjects.trim_end()
        ),
    )
    .unwrap();
    let expected = "s1\ts2\t100.000\t359\t0\t0\t1\t359\t1\t359\t2.32e-109\t312\n\
                    s1\ts1\t38.567\t363\t212\t7\t3\t358\t10\t368\t1.77e-129\t364\n\
                    q2\ts2\t100.000\t359\t0\t0\t1\t359\t1\t359\t2.32e-109\t312\n\
                    q2\ts1\t38.567\t363\t212\t7\t3\t358\t10\t368\t1.77e-129\t364\n";
    for threads in ["1", "4"] {
        let output = losat()
            .current_dir(&tests_dir)
            .args(["deltablast", "-query"])
            .arg(&queries)
            .arg("-subject")
            .arg(&set)
            .args(["-rpsdb", "db_search/delta/deltatest", "-parse_deflines"])
            .args(["-evalue", "1e-10", "-num_threads", threads, "-outfmt", "6"])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{threads} threads: {stderr}");
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            expected,
            "{threads} threads"
        );
    }
}
