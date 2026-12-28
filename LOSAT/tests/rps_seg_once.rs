//! LOSAT_X_RPSSEGONCE (class always, no LOSAT_X_REACH mark): rpstblastn writes the same report,
//! messages and exit status with SEG run once for each frame of the query (the default,
//! `pssm_search/redo1/x_frame_seg.rs`) as with `LOSAT_X_RPSSEGONCE=0` (SEG on the whole frame for
//! each window of the composition-based redo), for the X-drop redo and `-use_sw_tback`, each
//! `-strand`, one and two threads, on a database of one volume and on the same profiles in three.
//! With LOSAT_X_STATS the default prints `[X_STATS] RPSSEGONCE seg_runs=N window_copies=M`: no more
//! SEG runs than frames, fewer than window copies, and as many for three volumes as for one; `=0`
//! prints no such line.
//!
//! The queries are made here (`write_queries`). `q1` has, in one frame of each strand, copies
//! of the profiles of `rps_mini` far enough apart to be windows of their own, some with every
//! fourth residue replaced and a run of Q inside (SEG masks it), one of each strand unchanged (near
//! identical: no SEG).
//! `q2`, in the same query batch, has one masked copy in frame +1 at another place, where the
//! intervals of `q1` would not mask it.

use std::fs;
use std::io::Read as _;
use std::path::Path;
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

mod temp_support;

/// The sequences of the three profiles of `rps_mini` (CDD:101, CDD:102, CDD:103).
const PROFILES: [&str; 3] = [
    "MQLILSHHLTMAGRVELVTGPMFAGKSTYLKNIYQQENGGNKHCLFVKHSLETRYGCGTGTIVTHAGEVIEGCTTVSSIKELISVLPEVVDVILIDEGQFFTDLVLVNRLADKGKRIVIAALDGTSDQQMFSPIHKLLPYTNSIVKLASKCMICKIDTKEAPFTVRFGNDNDNNVICVGGAEMYAAACRD",
    "IFNVSVKKVSQGGDKRRGAAAIYISDWHLDVKDFIDCRKNAGNEDLRTRDLFPAIWVSDLFMERVKAGKNWSLMCPHECPGLSDVHGEEFKALYEKYEAEGKGKEVVKARALFDQINSARIETGTPYVCFKDTINRKSNQENVGIIKSSNLCTEIVQYSDSEETAVCNLASIAVNKFVKY",
    "HRQIMQLRDRLVLEKMKNKTTDSLLLLDVIDECNQIVLSEYRPIDIAVASWKNSNSNRQTPITRIEESLGLRFIENLDAEKTNNKTWCTNTSPNMNVTAAGMDYFPEIVCDINMQFAAKVNDDMHIAPASLEYMLQVLPIMLIDRPYIGAHITAGKCRTLEDILSELEKDFSVEKDEEIIRTHWTFKGQK",
];

/// The standard genetic code in NCBI's order (`TCAG` for each base of the codon).
const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const BASES: &[u8; 4] = b"TCAG";
const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// xorshift64*: the same bases on every host.
struct Prng(u64);

impl Prng {
    /// 1,500 random bases: 500 residues of the frame, more than two windows' borders of 200.
    fn spacer(&mut self) -> Vec<u8> {
        let base = |_| {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            BASES[(self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) as usize % 4]
        };
        (0..1_500).map(base).collect()
    }
}

/// The first codon of each residue.
fn back_translated(residues: &[u8]) -> Vec<u8> {
    let codon = |residue: &u8| {
        let i = CODE.iter().position(|letter| letter == residue).unwrap();
        [i / 16, i / 4 % 4, i % 4].map(|base| BASES[base])
    };
    residues.iter().flat_map(codon).collect()
}

/// The profile with every fourth residue replaced and 20 Q in its middle.
fn diverged(profile: &str) -> Vec<u8> {
    let mut residues = profile.as_bytes().to_vec();
    for residue in residues.iter_mut().skip(3).step_by(4) {
        let place = AMINO_ACIDS.iter().position(|letter| letter == residue);
        *residue = AMINO_ACIDS[(place.unwrap() + 7) % 20];
    }
    residues[90..110].fill(b'Q');
    residues
}

/// `q.fna`: `q2` with one copy in frame +1, 100 residues from its start, then `q1` with four copies
/// in frame +1 and three on the other strand. The short one comes first so that both are in one
/// query batch, which ends at the first record that brings it to 10,000 letters: the intervals are
/// kept for each batch, by query and frame.
fn write_queries(dir: &Path) {
    let mut prng = Prng(7);
    let mut query = Vec::new();
    for copy in [
        diverged(PROFILES[0]),
        PROFILES[0].into(),
        diverged(PROFILES[1]),
        diverged(PROFILES[2]),
    ] {
        query.extend(prng.spacer());
        query.extend(back_translated(&copy));
    }
    query.extend(prng.spacer());
    let mut minus = Vec::new();
    for copy in [
        diverged(PROFILES[1]),
        PROFILES[1].into(),
        diverged(PROFILES[0]),
    ] {
        minus.extend(back_translated(&copy));
        minus.extend(prng.spacer());
    }
    query.extend(minus.iter().rev().map(|base| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }));
    let mut second = prng.spacer();
    second.truncate(300);
    second.extend(back_translated(&diverged(PROFILES[2])));
    let fasta = [b">q2\n", second.as_slice(), b"\n>q1\n", &query, b"\n"].concat();
    fs::write(dir.join("q.fna"), fasta).unwrap();
}

/// `rps_mini` and `rps_mini3v` (its three profiles as three volumes), inflated into `dir`.
fn inflate_databases(dir: &Path) {
    let rps = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/rps");
    for entry in fs::read_dir(&rps).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        let Some(plain) = name.strip_suffix(".gz") else {
            continue;
        };
        if plain.starts_with("rps_mini.") || plain.starts_with("rps_mini3v.") {
            let mut bytes = Vec::new();
            flate2::read::GzDecoder::new(fs::File::open(rps.join(&name)).unwrap())
                .read_to_end(&mut bytes)
                .unwrap();
            fs::write(dir.join(plain), bytes).unwrap();
        }
    }
}

/// `losat rpstblastn` on `q.fna` in `dir`, without LOSAT or NCBI variables (as `rps_pair.rs`'s
/// helper): exit status, standard output and standard error.
fn rpstblastn(dir: &Path, switch: Option<&str>, args: &[&str]) -> (Option<i32>, Vec<u8>, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI_")
            || matches!(text.as_ref(), "BLASTDB" | "BATCH_SIZE" | "ARCHIVE_FORMAT")
        {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .env("BLASTDB", dir)
        .env("LOSAT_X_STATS", "1")
        .current_dir(dir)
        .args(["rpstblastn", "-query", "q.fna"])
        .args(args);
    if let Some(value) = switch {
        command.env("LOSAT_X_RPSSEGONCE", value);
    }
    let output = command.output().expect("run losat");
    (
        output.status.code(),
        output.stdout,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// The `[X_STATS] RPSSEGONCE seg_runs=N window_copies=M` lines of `stderr` as (N, M), and `stderr`
/// without the `[X_STATS]` lines (the counters differ between the arms by design).
fn split_stats(stderr: &str) -> (Vec<(u64, u64)>, String) {
    let mut counts = Vec::new();
    let mut rest = String::new();
    for line in stderr.lines() {
        if let Some(line) = line.strip_prefix("[X_STATS] RPSSEGONCE seg_runs=") {
            let (runs, copies) = line.split_once(" window_copies=").expect("two counts");
            counts.push((runs.parse().unwrap(), copies.trim().parse().unwrap()));
        } else if !line.starts_with("[X_STATS]") {
            rest.push_str(line);
            rest.push('\n');
        }
    }
    (counts, rest)
}

/// The default and `=0` alike for each database, strand and thread count with `extra`.
fn check(name: &str, extra: &[&str]) {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = temp_support::TempPath::new(std::env::temp_dir().join(format!(
        "losat_rps_seg_once_{name}_{}_{nanos}",
        std::process::id()
    )));
    fs::create_dir_all(&dir).unwrap();
    write_queries(&dir);
    inflate_databases(&dir);
    for (strand, threads) in [("both", "1"), ("both", "2"), ("plus", "2"), ("minus", "1")] {
        let mut seg_runs = Vec::new();
        for db in ["rps_mini", "rps_mini3v"] {
            let case = format!("{name} {db} -strand {strand} -num_threads {threads}");
            let mut args = vec!["-db", db, "-strand", strand, "-num_threads", threads];
            args.extend(extra);
            let (rc_on, out_on, err_on) = rpstblastn(&dir, None, &args);
            let (rc_off, out_off, err_off) = rpstblastn(&dir, Some("0"), &args);
            assert_eq!(rc_on, Some(0), "{case}: {err_on}");
            assert_eq!(rc_on, rc_off, "{case}: exit status; =0: {err_off}");
            assert!(!out_on.is_empty(), "{case}: an empty report");
            assert!(out_on == out_off, "{case}: the report differs with =0");
            let (counts_on, rest_on) = split_stats(&err_on);
            let (counts_off, rest_off) = split_stats(&err_off);
            assert_eq!(rest_on, rest_off, "{case}: messages");
            assert!(counts_off.is_empty(), "{case} =0: {counts_off:?}");
            let [(runs, copies)] = counts_on[..] else {
                panic!("{case}: the default's RPSSEGONCE line {counts_on:?}");
            };
            assert!(
                (1..=12).contains(&runs) && runs < copies,
                "{case}: {runs} SEG runs for {copies} window copies"
            );
            seg_runs.push(runs);
        }
        assert_eq!(
            seg_runs[0], seg_runs[1],
            "{name} -strand {strand}: SEG runs of one volume and of three"
        );
    }
}

#[test]
fn x_drop_redo_writes_the_same_with_seg_once_for_each_frame() {
    check("x_drop", &[]);
}

#[test]
fn smith_waterman_redo_writes_the_same_with_seg_once_for_each_frame() {
    check("sw", &["-use_sw_tback"]);
}
