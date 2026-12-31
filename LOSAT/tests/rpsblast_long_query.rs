//! RPSBLAST on protein queries longer than NCBI's chunk (`MAX_DBSEQ_LEN`, 5,000,000 residues): the
//! preliminary stage takes each query as its subject and cuts it into chunks of 5,000,000 residues
//! that overlap by 100 (`s_GetNextSubjectChunk`, blast_engine.c:221-276), searches each alone and
//! merges their alignments across the overlap (`Blast_HSPListsMerge`, blast_hits.c:2857-3035), the
//! loop RPSTBLASTN's frames take (`rpstblastn_long_query.rs`).
//!
//! The `-outfmt 6` rows do not depend on the chunks (NCBI's redo reads the whole protein query).
//! The gapped K of rq1's `-outfmt 0` footer does: it is that of the profile read last, 0.0504 with
//! NCBI's chunks and 0.0500 when the query is searched whole or in chunks without the overlap. The
//! chunks and the merge also have unit tests (`rps_search/prelim_tests.rs`).
//!
//! The queries are generated here with a fixed PRNG (`write_queries`, `QUERIES`: random residues
//! with copies of the profiles of `rps_mini`). The expected rows are NCBI BLAST+ 2.17.0's
//! (`tests/fixtures/rpsblast_long/`, `-num_threads 1`, on the same file: `RPSBLAST_LONG_DIR=<dir>`
//! keeps it there), compared in LOSAT's words (outfmt 0's version line).
//!
//! The run writes about 20 MB into a temporary directory, removed when the test ends (also when an
//! assert fails), and searches the queries three times.

use std::fmt::Write as _;
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::process::Command;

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

/// xorshift64*: the queries' residues, the same on every host.
struct Prng(u64);

/// The PRNG's seed.
const SEED: u64 = 1;

impl Prng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() >> 33) as usize % n
    }
}

/// The sequences of the three profiles of `rps_mini` (CDD:101, CDD:102, CDD:103).
const PROFILES: [&str; 3] = [
    "MQLILSHHLTMAGRVELVTGPMFAGKSTYLKNIYQQENGGNKHCLFVKHSLETRYGCGTGTIVTHAGEVIEGCTTVSSIKELISVLPEVVDVILIDEGQFFTDLVLVNRLADKGKRIVIAALDGTSDQQMFSPIHKLLPYTNSIVKLASKCMICKIDTKEAPFTVRFGNDNDNNVICVGGAEMYAAACRD",
    "IFNVSVKKVSQGGDKRRGAAAIYISDWHLDVKDFIDCRKNAGNEDLRTRDLFPAIWVSDLFMERVKAGKNWSLMCPHECPGLSDVHGEEFKALYEKYEAEGKGKEVVKARALFDQINSARIETGTPYVCFKDTINRKSNQENVGIIKSSNLCTEIVQYSDSEETAVCNLASIAVNKFVKY",
    "HRQIMQLRDRLVLEKMKNKTTDSLLLLDVIDECNQIVLSEYRPIDIAVASWKNSNSNRQTPITRIEESLGLRFIENLDAEKTNNKTWCTNTSPNMNVTAAGMDYFPEIVCDINMQFAAKVNDDMHIAPASLEYMLQVLPIMLIDRPYIGAHITAGKCRTLEDILSELEKDFSVEKDEEIIRTHWTFKGQK",
];

const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// A copy of a profile in a query: its first residue, the profile, and the residues inserted
/// (positive) or deleted (negative) after the profile's residue `at`.
type Copy = (usize, usize, i32, usize);

/// The queries: name, length, copies. The chunks start at 0, 4,999,900 and 9,999,800.
const QUERIES: [(&str, usize, &[Copy]); 3] = [
    (
        // Three chunks: the middle one overlaps both others.
        "rq1",
        10_100_000,
        &[
            // A deletion of 10 at residue 4,999,990, in the first overlap.
            (4_999_880, 2, -10, 110),
            // An insertion of 12 at residue 9,999,850, in the second overlap.
            (9_999_750, 0, 12, 100),
            // Far from the edges.
            (7_000_000, 1, 0, 0),
        ],
    ),
    (
        // One copy across the edge and its twin far from it.
        "rq2",
        5_000_300,
        &[(4_999_850, 0, 0, 0), (1_000_000, 0, 0, 0)],
    ),
    // The shortest query cut into chunks (the last one of 101 residues): a copy inside the first
    // chunk that ends in the overlap.
    ("rq3", 5_000_001, &[(4_999_800, 2, 0, 0)]),
];

/// `lq.faa`: the `QUERIES`.
fn write_queries(dir: &Path) {
    let mut prng = Prng(SEED);
    let mut fasta = String::new();
    for (name, length, copies) in QUERIES {
        let mut residue = || AMINO_ACIDS[prng.below(AMINO_ACIDS.len())];
        let mut query: Vec<u8> = (0..length).map(|_| residue()).collect();
        for &(start, profile, gap, at) in copies {
            let (head, tail) = PROFILES[profile].as_bytes().split_at(at);
            let mut copy = head.to_vec();
            copy.extend((0..gap).map(|_| residue()));
            copy.extend(&tail[gap.min(0).unsigned_abs() as usize..]);
            query[start..start + copy.len()].copy_from_slice(&copy);
        }
        let _ = writeln!(fasta, ">{name} rpsblast chunk test");
        for line in query.chunks(80) {
            fasta.push_str(std::str::from_utf8(line).unwrap());
            fasta.push('\n');
        }
    }
    std::fs::write(dir.join("lq.faa"), fasta).unwrap();
}

/// The profile database `rps_mini`, inflated into `dir` (the `.gz` files of
/// `tests/db_search/rps`, as `tests/db_search_fixtures.py` inflates them).
fn inflate_rps_mini(dir: &Path) -> PathBuf {
    let rps = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/rps");
    for entry in std::fs::read_dir(&rps).expect("read tests/db_search/rps") {
        let file = entry.unwrap().file_name().into_string().unwrap();
        if let Some(plain) = file
            .strip_prefix("rps_mini.")
            .and_then(|rest| rest.strip_suffix(".gz"))
        {
            let mut bytes = Vec::new();
            flate2::read::GzDecoder::new(std::fs::File::open(rps.join(&file)).unwrap())
                .read_to_end(&mut bytes)
                .unwrap();
            std::fs::write(dir.join(format!("rps_mini.{plain}")), bytes).unwrap();
        }
    }
    dir.join("rps_mini")
}

/// The frozen NCBI rows of a run in LOSAT's words (`losat::wording::losat_output_bytes`, AGENTS.md
/// rule 3: outfmt 0's version line names LOSAT).
fn expected(rows: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/rpsblast_long")
        .join(rows);
    let frozen = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    losat::wording::losat_output_bytes(&frozen).into_owned()
}

/// The run's directory, removed when the test ends, also when an assert fails, unless
/// `RPSBLAST_LONG_DIR` names it (kept), as in `blastn_db_hard_long.rs`.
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
fn queries_above_max_dbseq_len_have_ncbis_rows() {
    let run_dir = match std::env::var_os("RPSBLAST_LONG_DIR") {
        Some(dir) => RunDir {
            path: PathBuf::from(dir),
            keep: true,
        },
        None => RunDir {
            path: std::env::temp_dir()
                .join(format!("losat-rpsblast-long-query-{}", std::process::id())),
            keep: false,
        },
    };
    let dir = &run_dir.path;
    std::fs::create_dir_all(dir).unwrap();
    write_queries(dir);
    let db = inflate_rps_mini(dir);
    let mut failed = Vec::new();
    for (rows, options) in [
        ("lq.6.out", "-outfmt 6 -num_threads 1"),
        ("lq.0.out", "-outfmt 0 -num_threads 4"),
        (
            "lq.cbs0.6.out",
            "-outfmt 6 -comp_based_stats 0 -num_threads 1",
        ),
    ] {
        let output = losat()
            .arg("rpsblast")
            .arg("-query")
            .arg(dir.join("lq.faa"))
            .arg("-db")
            .arg(&db)
            .args(options.split(' '))
            .output()
            .expect("run losat rpsblast");
        assert!(
            output.status.success() && output.stderr.is_empty(),
            "{options}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        if output.stdout != expected(rows) {
            failed.push(format!(
                "{options}:\n{}",
                String::from_utf8_lossy(&output.stdout)
            ));
        }
    }
    assert!(failed.is_empty(), "rows differ from NCBI's: {failed:?}");
}
