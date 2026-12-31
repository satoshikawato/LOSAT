//! psiblast `-phi_pattern` (PHI-BLAST) on subjects longer than NCBI's part (`MAX_DBSEQ_LEN`,
//! 5,000,000 residues), searched in NCBI's overlapping parts (overlap 100), and with
//! `-sum_stats true` (line PS, item PS8a-2).
//!
//! The inputs are generated deterministically (`write_inputs`): a 300-residue query whose pattern
//! `W-C-x(2)-H-W` occurs once (`phl_q.faa`) or twice, five letters apart (`phl_q2.faa`), and
//! subjects of letters without `W` (so the pattern occurs only where a copy of a query is put)
//! of 5,000,001 residues (a copy that starts the second part), 5,200,000 (a copy whose pattern is
//! in the overlap of the two parts, so that NCBI counts its hit in both), 5,100,000 (a pattern
//! across 5,000,000, in the second part only), 10,100,000 (three parts, patterns in both
//! overlaps) and 5,050,000 (the second query's two places in the overlap), with two short
//! subjects. They are searched with `-subject` and with a database built by
//! `losat makeblastdb`, at 1 and 4 threads. Expected rows in
//! `tests/fixtures/db_search_long/phi_long.*.6.out` were frozen from official NCBI BLAST+ 2.17.0
//! on the same inputs (`PHI_LONG_DIR=<dir>` keeps them there; README.md of that folder).
//!
//! The second test (`write_merge_inputs`, fix round 1 of PS8a-2) merges HSPs of two parts that
//! belong to different places of a pattern of variable length (`ZINC_FINGER`, eight places in
//! TF3A_YEAST): the merged HSP aligns the pattern region from one place's start
//! with another's length, so its Seq-align (the start plus the edit script) ends elsewhere than
//! its own ends: past the end of the query (`pz_q1`, NCBI's `qend` 442 of 429, shown with gaps
//! there) or inside it (`pz_q2`, the same query with 40 more residues that the subject does not
//! have). A third query (`pz_q3`) ends with a place of the pattern two residues shorter than
//! the place it merges with, so the merged HSP's pattern region runs two letters past its end,
//! into the zero bytes after the query in NCBI's buffer. Expected bytes in
//! `tests/fixtures/db_search_long/phi_merge.*.out` (outfmt 6 and 0, `-subject` and `-db`, with
//! and without `-sum_stats true`), frozen from official NCBI BLAST+ 2.17.0 (`PHI_MERGE_DIR=<dir>`
//! keeps the inputs).
//!
//! The last test is of `nident` alone where the database holds a sequence with the query's
//! generated id (LOSAT PR #2632).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

/// The binary with no `LOSAT_*` variable that chooses a code path (`LOSAT_BLASTX_WORKER_LOG`
/// stays, as in `protein_db_hard_long.rs`).
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// The query: its pattern `WCAAHW` at 140.
const QUERY: &[u8] = b"IADGTVITSLEADGTNAQMEEYMITPLMMMQGYPANDGANYTRVRYSKPKIFKVRKESIS\
RVFTDVSFDVKQVIGTPDMRRQYPEAEGMLSYEKDTDAPTNVRKRLKTMKQQMAQAVPRA\
GKLKRGDKDQDSVQNKENYMWCAAHWKEGPGARLSDTDNGYMRSYLIYAGITIPQPYKNL\
DTVPPVGPVDYNENKPDTVQNRQLNVQASISEPQMMRNANIMYISDVDTTMFLVGYRNSL\
KKQPISFSIDDRPDTMNGIQKMPGSFMNQVPMNQKDVLVTKMMQRREPMVSLQLPNIPGL";

/// Letters without `W`.
const BACKGROUND: &[u8] = b"ACDEFGHIKLMNPQRSTVY";

/// `length` letters of `BACKGROUND` from a linear congruential generator seeded with `seed`
/// (bits 16 and up of each state).
fn background(seed: u32, length: usize) -> Vec<u8> {
    letters_of(BACKGROUND, seed, length)
}

/// `length` letters of `alphabet` from a linear congruential generator seeded with `seed` (bits
/// 16 and up of each state).
fn letters_of(alphabet: &[u8], mut seed: u32, length: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(length);
    for _ in 0..length {
        seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345) & 0x7fff_ffff;
        out.push(alphabet[(seed >> 16) as usize % alphabet.len()]);
    }
    out
}

/// The query with its pattern twice, at 140 and 145 (`WCAAHWCAAHW`): 305 residues.
fn query2() -> Vec<u8> {
    let mut out = QUERY[..140].to_vec();
    out.extend_from_slice(b"WCAAHWCAAHW");
    out.extend_from_slice(&QUERY[146..]);
    out
}

fn record(seed: u32, length: usize, copies: &[(usize, &[u8])]) -> Vec<u8> {
    let mut seq = background(seed, length);
    for &(at, piece) in copies {
        seq[at..at + piece.len()].copy_from_slice(piece);
    }
    seq
}

fn write_fasta(path: &Path, records: &[(&str, &[u8])]) {
    let mut out = String::new();
    for (name, seq) in records {
        writeln!(out, ">{name}").unwrap();
        for line in seq.chunks(80) {
            out.push_str(std::str::from_utf8(line).unwrap());
            out.push('\n');
        }
    }
    std::fs::write(path, out).unwrap();
}

/// Writes `phl_q.faa`, `phl_q2.faa`, `phl_s.faa` and `phl.pat` into `dir`.
fn write_inputs(dir: &Path) {
    let q2 = query2();
    let subjects: Vec<(&str, Vec<u8>)> = vec![
        ("phl_a", record(21, 2_000, &[(1_000, QUERY)])),
        // The pattern at 4,999,900, where the second part starts.
        (
            "phl_5m1",
            record(
                13,
                5_000_001,
                &[(1_000_000, QUERY), (4_999_760, &QUERY[..241])],
            ),
        ),
        // The pattern at 4,999,940, in the overlap: one hit in each part.
        (
            "phl_ov",
            record(14, 5_200_000, &[(2_000_000, QUERY), (4_999_800, QUERY)]),
        ),
        // The pattern at 4,999,997 to 5,000,002: in the second part only.
        ("phl_c2", record(16, 5_100_000, &[(4_999_857, QUERY)])),
        // Three parts, patterns in both overlaps and in the middle part.
        (
            "phl_3",
            record(
                17,
                10_100_000,
                &[(4_999_800, QUERY), (7_000_000, QUERY), (9_999_700, QUERY)],
            ),
        ),
        // The second query's two places (4,999,950 and 4,999,955) in the overlap.
        ("phl_2", record(18, 5_050_000, &[(4_999_810, &q2)])),
        ("phl_b", record(22, 3_000, &[(500, &q2)])),
    ];
    let refs: Vec<(&str, &[u8])> = subjects
        .iter()
        .map(|(name, seq)| (*name, seq.as_slice()))
        .collect();
    write_fasta(&dir.join("phl_s.faa"), &refs);
    write_fasta(&dir.join("phl_q.faa"), &[("phl_q", QUERY)]);
    write_fasta(&dir.join("phl_q2.faa"), &[("phl_q2", &q2)]);
    std::fs::write(dir.join("phl.pat"), "PA  W-C-x(2)-H-W\n").unwrap();
}

fn expected(name: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/db_search_long")
        .join(format!("phi_long.{name}.6.out"));
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

const OUTFMT: &str =
    "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score nident";

struct RunDir {
    path: PathBuf,
    keep: bool,
}

impl Drop for RunDir {
    fn drop(&mut self) {
        if !self.keep {
            let _ = std::fs::remove_dir_all(&self.path);
        }
    }
}

#[test]
fn phi_pattern_on_subjects_over_5_000_000_residues_and_with_sum_statistics_match_ncbi() {
    let run_dir = match std::env::var_os("PHI_LONG_DIR") {
        Some(dir) => RunDir {
            path: PathBuf::from(dir),
            keep: true,
        },
        None => RunDir {
            path: std::env::temp_dir()
                .join(format!("losat-psiblast-phi-long-{}", std::process::id())),
            keep: false,
        },
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    write_inputs(dir);
    let db = dir.join("phl").to_str().unwrap().to_string();
    let made = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("phl_s.faa"))
        .args(["-dbtype", "prot", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        made.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&made.stderr)
    );
    let subject = dir.join("phl_s.faa").to_str().unwrap().to_string();
    let pattern = dir.join("phl.pat").to_str().unwrap().to_string();
    let q1 = dir.join("phl_q.faa").to_str().unwrap().to_string();
    let q2 = dir.join("phl_q2.faa").to_str().unwrap().to_string();
    // `-evalue 1e-138`: the linked e-values of `-sum_stats true` (the pattern table's Lambda,
    // `logK` 0) free the HSPs of scores 1,217 and 1,201 before the traceback, and HSPs whose sets
    // link HSPs of the other place of the second query; without it those HSPs stay.
    let cases: &[(&str, &str, [&str; 2], &[&str])] = &[
        ("sub", &q1, ["-subject", &subject], &[]),
        ("db", &q1, ["-db", &db], &[]),
        ("q2.sub", &q2, ["-subject", &subject], &[]),
        ("q2.db", &q2, ["-db", &db], &[]),
        (
            "e138.sub",
            &q1,
            ["-subject", &subject],
            &["-evalue", "1e-138"],
        ),
        (
            "ss.e138.sub",
            &q1,
            ["-subject", &subject],
            &["-evalue", "1e-138", "-sum_stats", "true"],
        ),
        (
            "ss.e138.q2.db",
            &q2,
            ["-db", &db],
            &["-evalue", "1e-138", "-sum_stats", "true"],
        ),
    ];
    let mut failed = Vec::new();
    for &(label, query, target, extra) in cases {
        let want = expected(label);
        for threads in [1, 4] {
            let output = losat()
                .args(["psiblast", "-query", query])
                .args(target)
                .args([
                    "-phi_pattern",
                    &pattern,
                    "-num_iterations",
                    "1",
                    "-outfmt",
                    OUTFMT,
                ])
                .args(extra)
                .args(["-num_threads", &threads.to_string()])
                .output()
                .expect("run losat psiblast");
            // Nothing on the standard error: LOSAT searches `-subject` with the threads asked for
            // and writes no line of NCBI's that it ignores them (docs/manual/src/differences.md).
            let stderr = String::from_utf8_lossy(&output.stderr);
            if !output.status.success() || !stderr.is_empty() {
                failed.push(format!(
                    "{label} t{threads}: status {:?}, stderr {stderr:?}",
                    output.status.code(),
                ));
            } else if output.stdout != want {
                failed.push(format!(
                    "{label} t{threads}: {} bytes vs expected {}:\n{}",
                    output.stdout.len(),
                    want.len(),
                    String::from_utf8_lossy(&output.stdout)
                ));
            }
        }
    }
    // Outfmt 8: NCBI's engine error (exit status 3, no output) once an alignment is found.
    let output = losat()
        .args(["psiblast", "-query", &q1, "-subject", &subject])
        .args([
            "-phi_pattern",
            &pattern,
            "-num_iterations",
            "1",
            "-outfmt",
            "8",
        ])
        .output()
        .expect("run losat psiblast");
    let stderr = String::from_utf8_lossy(&output.stderr);
    if output.status.code() != Some(3)
        || !output.stdout.is_empty()
        || stderr != "LOSAT engine error: Program type 'phiblastp' not supported\n"
    {
        failed.push(format!(
            "outfmt 8: status {:?}, {} bytes, stderr {stderr:?}",
            output.status.code(),
            output.stdout.len()
        ));
    }
    assert!(failed.is_empty(), "mismatches:\n{}", failed.join("\n"));
}

/// TF3A_YEAST (429 residues): eight places of the zinc-finger pattern `ZINC_FINGER`, of 21 to
/// 24 residues.
const TF3A: &[u8] = b"MGGEVLNNEGMPLAELKQETIPISRSESSESLNSLTSTRSSSSNRPKTYFCDYDGCDKAF\
TRPSILTEHQLSVHQGLRAFQCDKCAKSFVKKSHLERHLYTHSDTKPFQCSYCGKGVTTR\
QQLKRHEVTHTKSFICPEEGCNLRFYKHPQLRAHILSVHLHKLTCPHCNKSFQRPYRLRN\
HISKHHDPEVENPYQCTFAGCCKEFRIWSQLQSHIKNDHPKLKCPICSKPCVGENGLQMH\
MIIHDDSLVTKNWKCHICPDMSFSRKHDLLTHYGSIHTEEDIPLELKYKISDIQQLVQDH\
GVQLGNSKHSNEQDEEKISNRLRKRRKLTENNNVEFLQNEVDLEKRLESGENGLNLLLNT\
VGRKYRCFYNNCSRTFKTKEKYEKHIDKHKVHELKLKILQEKEENKTLVDQNHKEPFIIQ\
KETQSAGDK";

/// The residues after TF3A in the second query, without `C` or `H` (no new place).
const TF3A_TAIL: &[u8] = b"SNQLTPEVKAGDLSLRSMNEQAPKTIDSVLGNPEVKALAE";

const ZINC_FINGER: &str = "PA  C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H\n";

/// Letters without `C` and `H`, so that the pattern occurs only in the copy of a query.
const MERGE_BACKGROUND: &[u8] = b"ADEFGIKLMNPQRSTVWY";

/// Writes `pz_q1.faa` (TF3A), `pz_q2.faa` (TF3A and `TF3A_TAIL`), `pz_s.faa` (5,000,300 letters
/// of `MERGE_BACKGROUND`, TF3A put at 4,999,771, across the end of the first part, so that HSPs of
/// its places in the first part and in the second merge), `pz_q3.faa` (TF3A's first 81 residues,
/// with its place at 50 of 24 residues, then its place at 164 of 22, which ends the query),
/// `pz_r.faa` (as `pz_s`, with `pz_q3` put at 4,999,909) and `zf.pat` into `dir`. Some merged
/// HSPs' Seq-aligns run past their own ends: past the end of `pz_q1`, inside `pz_q2`, whose
/// letters after TF3A the subject does not have. `pz_q3`'s merged HSP aligns its pattern region
/// from its last place's start with the first place's length, two letters past its end.
fn write_merge_inputs(dir: &Path) {
    let q2 = [TF3A, TF3A_TAIL].concat();
    let q3 = [&TF3A[..81], &TF3A[164..186]].concat();
    write_fasta(&dir.join("pz_q1.faa"), &[("pz_q1", TF3A)]);
    write_fasta(&dir.join("pz_q2.faa"), &[("pz_q2", &q2[..])]);
    write_fasta(&dir.join("pz_q3.faa"), &[("pz_q3", &q3[..])]);
    for (name, at, copy) in [("pz_s", 4_999_771, TF3A), ("pz_r", 4_999_909, &q3[..])] {
        let mut subject = letters_of(MERGE_BACKGROUND, 31, 5_000_300);
        subject[at..at + copy.len()].copy_from_slice(copy);
        write_fasta(&dir.join(format!("{name}.faa")), &[(name, &subject[..])]);
        if name == "pz_r" {
            // One residue past `pz_q3` at the end of the subject (`5,000,013`): the merged HSP's
            // edit script runs past the subject's end, so `-subject` triggers NCBI's
            // `s_RemapToSubjectLoc` while `-db` keeps the un-remapped Seq-align.
            let end_len = at + copy.len() + 1;
            write_fasta(
                &dir.join("pz_r_end.faa"),
                &[("pz_r_end", &subject[..end_len])],
            );
        }
    }
    std::fs::write(dir.join("zf.pat"), ZINC_FINGER).unwrap();
    write_del_end_inputs(dir);
}

/// 165-residue spacer without `C` for the trailing-`Del` past-subject-end fixtures (`write_del_end_inputs`).
const DEL_SPACER: &[u8] = b"MGGEVLNNEGMPLAELKQETIPISRSESSESLNSLTSTRSSSSNRPKTYFDYDGKAFTRP\
SILTEHQLSVHQGLRAFQKAFTRPSILTEHQLSVHQGLRAFQMGGEVLNNEGMPLAELKQ\
ETIPISRSESSESLNSLTSTRSSSSNRPKTYFDYDGKAFTRPSIL";

/// Writes `pz_del1_{q,s}.faa` / `pz_del1.pat` (`C-W-H-x(1,2)-x`) and `pz_del2_{q,s}.faa` /
/// `pz_del2.pat` (`C-W-H-x(1,3)-x`): merged long-subject HSPs whose pattern region ends on the
/// subject's 1-byte sentinel with a trailing `Del(1)` (`del1`) or `Del(2)` (`del2`). Under
/// `-subject`, `s_RemapToSubjectLoc` maps the sentinel column to an all-gap trailing segment
/// (`starts = [-1, -1]`, rendered as spaces on both rows) and invalidates the scores.
fn write_del_end_inputs(dir: &Path) {
    let q = [b"CWHWW".as_slice(), DEL_SPACER, b"CWHKK".as_slice()].concat();
    let s1_ins = [b"CWHWWW".as_slice(), DEL_SPACER, b"CWHKK".as_slice()].concat();
    let s2_ins = [b"CWHWWWW".as_slice(), DEL_SPACER, b"CWHKKD".as_slice()].concat();
    let at = 4_999_880usize;
    for (tag, pat, ins) in [
        ("del1", "PA  C-W-H-x(1,2)-x\n", &s1_ins[..]),
        ("del2", "PA  C-W-H-x(1,3)-x\n", &s2_ins[..]),
    ] {
        let mut subject = letters_of(MERGE_BACKGROUND, 31, at + ins.len());
        subject[at..].copy_from_slice(ins);
        write_fasta(
            &dir.join(format!("pz_{tag}_q.faa")),
            &[(format!("pz_{tag}_q").as_str(), &q[..])],
        );
        write_fasta(
            &dir.join(format!("pz_{tag}_s.faa")),
            &[(format!("pz_{tag}_s").as_str(), &subject[..])],
        );
        std::fs::write(dir.join(format!("pz_{tag}.pat")), pat).unwrap();
    }
}

/// `output` with its line of the database's date (`Posted date:` of outfmt 0's footer, the date
/// the database was made) left out.
fn without_posted_date(output: &[u8]) -> Vec<u8> {
    output
        .split_inclusive(|&byte| byte == b'\n')
        .filter(|line| !line.trim_ascii_start().starts_with(b"Posted date:"))
        .flatten()
        .copied()
        .collect()
}

const MERGE_OUTFMT: &str = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart \
send evalue bitscore score nident positive gaps qcovhsp qcovs";
const MERGE_OUTFMT_ROWS: &str = "6 qseqid sseqid pident length mismatch gapopen qstart qend \
sstart send evalue bitscore score nident positive gaps qcovhsp qcovs btop qseq sseq";

#[test]
fn phi_hsps_merged_across_places_of_the_pattern_match_ncbi() {
    let run_dir = match std::env::var_os("PHI_MERGE_DIR") {
        Some(dir) => RunDir {
            path: PathBuf::from(dir),
            keep: true,
        },
        None => RunDir {
            path: std::env::temp_dir()
                .join(format!("losat-psiblast-phi-merge-{}", std::process::id())),
            keep: false,
        },
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    write_merge_inputs(dir);
    // The reports name the inputs as given (outfmt 0's database title): relative names in `dir`.
    for (input, db) in [
        ("pz_s.faa", "pz"),
        ("pz_r.faa", "pr"),
        ("pz_r_end.faa", "pr_end"),
        ("pz_del1_s.faa", "pdel1"),
    ] {
        let made = losat()
            .current_dir(dir)
            .args(["makeblastdb", "-in", input, "-dbtype", "prot", "-out", db])
            .output()
            .expect("run losat makeblastdb");
        assert!(
            made.status.success(),
            "makeblastdb {input}: {}",
            String::from_utf8_lossy(&made.stderr)
        );
    }
    const NONE: &[&str] = &[];
    const SUM_STATS: &[&str] = &["-sum_stats", "true"];
    // Outfmt 0 keeps the alignments of the best E-values (the frozen bytes stay under 64 KB),
    // those of the merged HSPs among them.
    const BEST: &[&str] = &["-evalue", "1e-180"];
    const BEST_SETS: &[&str] = &["-evalue", "1e-100", "-sum_stats", "true"];
    let mut cases: Vec<(String, String, &'static str, [&str; 2], &str, &[&str])> = Vec::new();
    for n in [1, 2] {
        let (sub, db) = (["-subject", "pz_s.faa"], ["-db", "pz"]);
        for (label, target, outfmt, extra) in [
            ("sub.6", sub, MERGE_OUTFMT, NONE),
            ("db.6", db, MERGE_OUTFMT, NONE),
            ("ss.sub.6", sub, MERGE_OUTFMT, SUM_STATS),
            ("ss.db.6", db, MERGE_OUTFMT, SUM_STATS),
            ("sub.0", sub, "0", BEST),
            ("ss.db.0", db, "0", BEST_SETS),
        ] {
            cases.push((
                format!("q{n}.{label}"),
                format!("pz_q{n}.faa"),
                "zf.pat",
                target,
                outfmt,
                extra,
            ));
        }
    }
    // The third query's merged HSP aligns its pattern region two letters past the query's end:
    // NCBI reads the zero bytes after the query's letters there.
    let (sub, db) = (["-subject", "pz_r.faa"], ["-db", "pr"]);
    let (sub_end, db_end) = (["-subject", "pz_r_end.faa"], ["-db", "pr_end"]);
    for (label, target, outfmt, extra) in [
        ("sub.6", sub, MERGE_OUTFMT, NONE),
        ("db.6", db, MERGE_OUTFMT, NONE),
        ("ss.sub.6", sub, MERGE_OUTFMT, SUM_STATS),
        ("sub.0", sub, "0", NONE),
        ("end.sub.6", sub_end, MERGE_OUTFMT, NONE),
        ("end.sub.0", sub_end, "0", NONE),
        ("end.db.6", db_end, MERGE_OUTFMT, NONE),
        ("end.db.0", db_end, "0", NONE),
    ] {
        cases.push((
            format!("q3.{label}"),
            "pz_q3.faa".to_string(),
            "zf.pat",
            target,
            outfmt,
            extra,
        ));
    }
    // Trailing `Del(1)` (`del1`) and `Del(2)` (`del2`) crossing the subject's end into its 1-byte
    // sentinel: `-subject` remaps the sentinel column into a trailing all-gap segment
    // (`starts = [-1, -1]`) while `-db` keeps the un-remapped Seq-align.
    const LL44: &[&str] = &["-line_length", "44"];
    for (label, query, pat, target, outfmt, extra) in [
        (
            "del1.sub.6",
            "pz_del1_q.faa",
            "pz_del1.pat",
            ["-subject", "pz_del1_s.faa"],
            MERGE_OUTFMT_ROWS,
            NONE,
        ),
        (
            "del1.sub.0",
            "pz_del1_q.faa",
            "pz_del1.pat",
            ["-subject", "pz_del1_s.faa"],
            "0",
            NONE,
        ),
        (
            "del1.sub.ll44.0",
            "pz_del1_q.faa",
            "pz_del1.pat",
            ["-subject", "pz_del1_s.faa"],
            "0",
            LL44,
        ),
        (
            "del1.db.6",
            "pz_del1_q.faa",
            "pz_del1.pat",
            ["-db", "pdel1"],
            MERGE_OUTFMT_ROWS,
            NONE,
        ),
        (
            "del1.db.0",
            "pz_del1_q.faa",
            "pz_del1.pat",
            ["-db", "pdel1"],
            "0",
            NONE,
        ),
        (
            "del2.sub.6",
            "pz_del2_q.faa",
            "pz_del2.pat",
            ["-subject", "pz_del2_s.faa"],
            MERGE_OUTFMT_ROWS,
            NONE,
        ),
        (
            "del2.sub.0",
            "pz_del2_q.faa",
            "pz_del2.pat",
            ["-subject", "pz_del2_s.faa"],
            "0",
            NONE,
        ),
    ] {
        cases.push((
            label.to_string(),
            query.to_string(),
            pat,
            target,
            outfmt,
            extra,
        ));
    }
    let mut failed = Vec::new();
    for (label, query, pat, target, outfmt, extra) in cases {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search_long")
            .join(format!("phi_merge.{label}.out"));
        let frozen =
            std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        // NCBI's words in LOSAT's (outfmt 0's program and version lines).
        let want = without_posted_date(&losat::wording::losat_output_bytes(&frozen));
        for threads in [1, 4] {
            let output = losat()
                .current_dir(dir)
                .args(["psiblast", "-query", &query])
                .args(target)
                .args(["-phi_pattern", pat, "-num_iterations", "1"])
                .args(["-outfmt", outfmt])
                .args(extra)
                .args(["-num_threads", &threads.to_string()])
                .output()
                .expect("run losat psiblast");
            let stderr = String::from_utf8_lossy(&output.stderr);
            if !output.status.success() || !stderr.is_empty() {
                failed.push(format!(
                    "{label} t{threads}: status {:?}, stderr {stderr:?}",
                    output.status.code(),
                ));
            } else if without_posted_date(&output.stdout) != want {
                failed.push(format!(
                    "{label} t{threads}: {} bytes vs expected {}:\n{}",
                    output.stdout.len(),
                    want.len(),
                    String::from_utf8_lossy(&output.stdout)
                ));
            }
        }
    }
    assert!(failed.is_empty(), "mismatches:\n{}", failed.join("\n"));
}

/// The one record's letters of `path` (as `write_fasta` writes it).
fn fasta_letters(path: &Path) -> Vec<u8> {
    let text = std::fs::read(path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    text.split(|&byte| byte == b'\n')
        .skip(1)
        .flatten()
        .copied()
        .collect()
}

/// `write_merge_inputs`, then `pz_q3`'s letters as `q_kept.faa` (`gb|PZQ3.1|`) and `pz_r_end`'s as
/// `s_kept.faa` (`gb|PZQ3|`), and with one letter `A` put before them as `s_kept_a.faa`
/// (`gb|PZQ3|`) and `s_moved_a.faa` (`lcl|pzr`).
fn write_kept_inputs(dir: &Path) {
    write_merge_inputs(dir);
    let q3 = fasta_letters(&dir.join("pz_q3.faa"));
    let end = fasta_letters(&dir.join("pz_r_end.faa"));
    let after_a = [b"A".as_slice(), &end].concat();
    write_fasta(&dir.join("q_kept.faa"), &[("gb|PZQ3.1|", &q3[..])]);
    write_fasta(&dir.join("s_kept.faa"), &[("gb|PZQ3|", &end[..])]);
    write_fasta(&dir.join("s_kept_a.faa"), &[("gb|PZQ3|", &after_a[..])]);
    write_fasta(&dir.join("s_moved_a.faa"), &[("lcl|pzr", &after_a[..])]);
}

/// Line WUX item D-59-11 (review 8 Low-2 of #2072): `pz_q3`'s merged HSP on `pz_r_end` runs past
/// the subject's end (`phi_merge.q3.end.sub.6.out`, where NCBI's `s_RemapToSubjectLoc` clips it
/// to `send` 5,000,013 with the invalidated score `-1`). With `-parse_deflines` and the query
/// `gb|PZQ3.1|` on the subject `gb|PZQ3|`, NCBI's remap keeps the pair at the searched
/// coordinates (`serial::seqalign::subject_remap_keeps`), so that clip does not apply: `send`
/// 5,000,024 and score 417, without `-subject_loc`, with `1-5000013` and, on the subject with one
/// letter put before it, with `2-5000014` (the same rows). The moved control `lcl|pzr` with that
/// letter at `2-5000014` is clipped and shifted (`send` 5,000,014). Expected bytes frozen from
/// official NCBI BLAST+ 2.17.0 on the inputs `write_kept_inputs` writes (`PHI_KEPT_DIR=<dir>`
/// keeps them), with `P="-phi_pattern zf.pat -num_iterations 1 -num_threads 1 -parse_deflines"`
/// and `F` = `KEPT_OUTFMT`:
///
/// ```text
/// psiblast -query q_kept.faa -subject s_kept.faa $P -outfmt "$F" > phi_kept.kept.6.out
/// psiblast -query q_kept.faa -subject s_kept.faa -subject_loc 1-5000013 $P -outfmt "$F"
/// psiblast -query q_kept.faa -subject s_kept_a.faa -subject_loc 2-5000014 $P -outfmt "$F"
/// psiblast -query q_kept.faa -subject s_moved_a.faa -subject_loc 2-5000014 $P -outfmt "$F" \
///     > phi_kept.moved_a.6.out
/// ```
#[test]
fn phi_hsp_past_the_subjects_end_of_a_pair_the_remap_keeps_matches_ncbi() {
    const KEPT_OUTFMT: &str = "6 qseqid sseqid length gapopen qstart qend sstart send evalue \
bitscore score gaps qcovhsp qcovs slen";
    let run_dir = match std::env::var_os("PHI_KEPT_DIR") {
        Some(dir) => RunDir {
            path: PathBuf::from(dir),
            keep: true,
        },
        None => RunDir {
            path: std::env::temp_dir()
                .join(format!("losat-psiblast-phi-kept-{}", std::process::id())),
            keep: false,
        },
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    write_kept_inputs(dir);
    const NONE: &[&str] = &[];
    const LOC_1: &[&str] = &["-subject_loc", "1-5000013"];
    const LOC_2: &[&str] = &["-subject_loc", "2-5000014"];
    let mut failed = Vec::new();
    for (label, subject, location, frozen) in [
        ("kept", "s_kept.faa", NONE, "kept"),
        ("kept 1-5000013", "s_kept.faa", LOC_1, "kept"),
        ("kept_a 2-5000014", "s_kept_a.faa", LOC_2, "kept"),
        ("moved_a 2-5000014", "s_moved_a.faa", LOC_2, "moved_a"),
    ] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search_long")
            .join(format!("phi_kept.{frozen}.6.out"));
        let want =
            std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        for threads in [1, 4] {
            let output = losat()
                .current_dir(dir)
                .args(["psiblast", "-query", "q_kept.faa", "-subject", subject])
                .args(location)
                .args(["-phi_pattern", "zf.pat", "-num_iterations", "1"])
                .args(["-parse_deflines", "-outfmt", KEPT_OUTFMT])
                .args(["-num_threads", &threads.to_string()])
                .output()
                .expect("run losat psiblast");
            let stderr = String::from_utf8_lossy(&output.stderr);
            if !output.status.success() || !stderr.is_empty() {
                failed.push(format!(
                    "{label} t{threads}: status {:?}, stderr {stderr:?}",
                    output.status.code(),
                ));
            } else if output.stdout != want {
                failed.push(format!(
                    "{label} t{threads}:\n{}",
                    String::from_utf8_lossy(&output.stdout)
                ));
            }
        }
    }
    assert!(failed.is_empty(), "mismatches:\n{}", failed.join("\n"));
}

/// A database sequence of two definition lines whose first id is that of the query (`lcl|Query_1`):
/// NCBI 2.17.0 shows the query in its place, whose `sallgi` is one `0`, and so does LOSAT.
#[test]
fn a_sequence_with_the_id_of_the_query_shows_the_querys_gis() {
    let run_dir = RunDir {
        path: std::env::temp_dir().join(format!("losat-psiblast-phi-gis-{}", std::process::id())),
        keep: false,
    };
    let dir = run_dir.path.as_path();
    std::fs::create_dir_all(dir).unwrap();
    let letters = "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY\
                   MDLNLSMGSSGCKANPAVQNPWARCGYHEI";
    let files = [
        (
            "aa.fa",
            format!(">lcl|Query_1 first\u{1}lcl|other second\n{letters}\n"),
        ),
        ("p.fa", format!(">p\n{letters}\n")),
        ("pat.txt", "ID   PAT\nPA   W-I-A-H-Q-K.\n".to_string()),
    ];
    for (name, text) in files {
        std::fs::write(dir.join(name), text).unwrap();
    }
    let run = |args: &[&str]| {
        let output = losat().current_dir(dir).args(args).output().unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(output.status.success(), "{args:?}: {stderr}");
        String::from_utf8(output.stdout).unwrap()
    };
    run(&[
        "makeblastdb",
        "-in",
        "aa.fa",
        "-dbtype",
        "prot",
        "-parse_seqids",
        "-out",
        "aa",
    ]);
    let psiblast = [
        "psiblast",
        "-query",
        "p.fa",
        "-db",
        "aa",
        "-phi_pattern",
        "pat.txt",
    ];
    let table = ["-outfmt", "6 qseqid sseqid sallgi"];
    assert_eq!(run(&[&psiblast[..], &table].concat()), "p\tQuery_1\t0\n");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
// `nident` alone in PHI-BLAST's tables, each made of the rows of one pattern occurrence:
// `tests/db_search/hr2/phQ1` holds `lcl|Query_1`, the generated id of the call's first query (read
// without `-parse_deflines`), with other letters, and `lcl|other1`. The scope finds the query for
// `Query_1` in the reports of the first query alone, so the rows of each of its occurrences keep
// NCBI's 0 there (two occurrences in `pq_m1.faa`; the second's row showed 295, the query against
// itself), and the rows of the second query (`pq_12.faa`) show their hit's own count, as every row
// of `other1`.
#[test]
fn nident_alone_keeps_the_0_of_a_found_query_in_every_occurrence_of_that_query() {
    let rows = |queries: &str| -> Vec<(String, String, usize)> {
        let output = losat()
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args(["psiblast", "-db", "tests/db_search/hr2/phQ1", "-query"])
            .arg(format!("tests/db_search/multidb/{queries}"))
            .args(["-phi_pattern", "tests/fixtures/phi/nglst.pat"])
            .args(["-num_iterations", "1", "-num_threads", "1"])
            .args(["-outfmt", "6 qseqid sseqid nident"])
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{queries}: {err}");
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .map(|line| {
                let cells: Vec<&str> = line.split('\t').collect();
                let count = cells[2].parse().unwrap();
                (cells[0].to_string(), cells[1].to_string(), count)
            })
            .collect()
    };
    for (queries, first) in [("pq_m1.faa", "qm1"), ("pq_12.faa", "qp1")] {
        let rows = rows(queries);
        let found = |row: &&(String, String, usize)| row.0 == first && row.1 == "Query_1";
        let others = rows.iter().filter(|row| !found(row)).count();
        assert!(rows.iter().filter(found).count() >= 1, "{rows:?}");
        assert!(others >= 2, "{rows:?}");
        for row in &rows {
            assert_eq!(row.2 == 0, found(&row), "{row:?} of {rows:?}");
        }
    }
}

// The query itself in the search set, read with `-parse_deflines`: the scope finds the query for the
// hit's id, whose letters are the hit's own, so `nident` alone shows the count that the table with
// `pident` shows (NCBI: 0).
#[test]
fn nident_alone_counts_the_hit_of_a_query_on_itself() {
    let counts = |fields: &str| -> Vec<usize> {
        let tk = "tests/fasta/psiblast/tk.faa";
        let output = losat()
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args(["psiblast", "-query", tk, "-subject", tk, "-parse_deflines"])
            .args(["-phi_pattern", "tests/fixtures/phi/ploop.pat"])
            .args(["-num_iterations", "1", "-num_threads", "1", "-outfmt"])
            .arg(format!("6 qseqid sseqid nident{fields}"))
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{err}");
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .map(|line| line.split('\t').nth(2).unwrap().parse().unwrap())
            .collect()
    };
    let alone = counts("");
    assert!(alone.first().is_some_and(|&count| count > 0), "{alone:?}");
    assert_eq!(alone, counts(" pident"));
}
