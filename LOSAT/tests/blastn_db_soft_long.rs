//! BLASTN's `-db_soft_mask` on a database sequence longer than NCBI's chunk (`MAX_DBSEQ_LEN`,
//! 5,000,000 letters): the preliminary stage cuts it into chunks (`s_GetNextSubjectChunk`,
//! blast_engine.c:221-310) and gives each the soft ranges that overlap it, shifted and clipped
//! (279-307), in the order the masks are stored (series NP, M4a-2a; review 1 T4).
//!
//! The database is generated here with a fixed PRNG (`write_inputs`: a 5.6 Mbp sequence and a
//! short one, with hand-made masks that are unsorted, overlapping, nested, and across the chunks'
//! overlap at 4,999,900-5,000,000, `MASKS`), made by `losat makeblastdb -mask_data` from ASN.1
//! text, and searched by the four tasks at 1 and 4 threads; the masks remove hits that the same
//! searches without `-db_soft_mask` find. The expected rows are NCBI BLAST+ 2.17.0's
//! (`tests/fixtures/db_search_long/`): NCBI's makeblastdb and blastn `-num_threads 1` on the same
//! inputs (`DBMASK_LONG_DIR=<dir>` keeps them there; README.md of that fixture directory).
//!
//! The run writes about 7 MB into a temporary directory and takes a few seconds (3.5 s for the
//! eight searches with the test profile on one local machine).
//!
//! The second test (review 2 T1) searches a database of two volumes of 400 sequences of about
//! 1,000 letters, most with masks (`write_volume_inputs`), at 1, 4 and 8 threads: the preliminary
//! stage reads it in many blocks, split across the workers, and reads each block's masks once
//! (`SeqDb::read_mask_block`); the rows are NCBI's (`dbmask_vols.<task>.6.out`).
//!
//! The third test searches the long sequence with one mask whose start lies three letters past its
//! end (a changed mask column, `replace_mask`), so that a scanned range of `-db_soft_mask` and the
//! last chunk of `-db_hard_mask` end there, inside the last stored byte, with each chunk's bytes
//! read on their own and with the sequence read whole (`LOSAT_X_BNREAD=0`): the rows are the same,
//! and hold a hit whose word reads those letters.
//!
//! The last two tests damage a database's files (`Damaged`): masks or a length that do not read, in
//! front of masks that LOSAT refuses or that the search reads.

use std::fmt::Write as _;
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

/// xorshift64*: the inputs' letters and mutations, the same on every host.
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

/// The length of the long sequence: two chunks of NCBI's preliminary stage.
const LONG: usize = 5_600_000;

/// The stored masks of sequences: the local id and the ranges.
type Masks = &'static [(u32, &'static [(usize, usize)])];

/// The one mask of `long1` that `replace_mask` changes.
const REPLACED_MASK: Masks = &[(1, &[(4_900_000, 5_200_099)])];

/// Writes the mask `new` over `old` in the mask column of `db` (start and exclusive end), in both
/// byte orders (`.nac` little-endian, `.nab` big-endian), as makeblastdb refuses a mask past the
/// sequence.
fn replace_mask(db: &str, old: (u32, u32), new: (u32, u32)) {
    for (extension, bytes_of) in [
        ("nac", u32::to_le_bytes as fn(u32) -> [u8; 4]),
        ("nab", u32::to_be_bytes),
    ] {
        let stored = |(start, end): (u32, u32)| [bytes_of(start), bytes_of(end)].concat();
        let path = format!("{db}.{extension}");
        let mut bytes = std::fs::read(&path).unwrap();
        let places: Vec<usize> = (0..bytes.len().saturating_sub(7))
            .filter(|&at| bytes[at..at + 8] == stored(old)[..])
            .collect();
        assert_eq!(places.len(), 1, "the mask in {path}");
        bytes[places[0]..places[0] + 8].copy_from_slice(&stored(new));
        std::fs::write(&path, bytes).unwrap();
    }
}

/// The stored masks of each sequence (local ids 1 and 2), `[from, to]` inclusive, in the order
/// makeblastdb stores them. NCBI scans the complement in that order (blast_util.c:197-218), so in
/// `long1` the sorted ones mask their letters, the overlapping pair masks their union, the nested
/// mask gives back the end of the mask around it (from 5,000,080), and the unsorted last mask
/// gives back the two before it (an inverted range, then one to the end); the mask across
/// 4,999,900-5,000,000 lies in both chunks.
const MASKS: Masks = &[
    (
        1,
        &[
            (500, 699),
            (1_000, 1_199),
            (3_000_000, 3_000_399),
            (3_000_200, 3_000_599),
            (4_999_850, 5_000_199),
            (5_000_050, 5_000_079),
            (5_400_000, 5_400_099),
            (5_599_950, 5_599_999),
            (5_500_000, 5_500_099),
        ],
    ),
    (2, &[(100, 199), (1_500, 1_799)]),
];

/// The query regions `(sequence, from, to)` (0-based, end exclusive): around and inside the
/// masks, across the chunk boundary, and one without masks.
const QUERIES: [(usize, usize, usize); 10] = [
    (0, 300, 1_500),
    (0, 4_999_400, 5_000_700),
    (0, 4_999_960, 5_000_040),
    (0, 2_999_700, 3_000_900),
    (0, 3_000_250, 3_000_330),
    (0, 5_399_800, 5_400_300),
    (0, 5_599_500, 5_600_000),
    (0, 2_000_000, 2_001_000),
    (1, 0, 2_000),
    (1, 1_520, 1_600),
];

/// Writes `long.fna` (the two sequences), `long_masks.asnt` (their masks `masked`) and `lq.fna` (the
/// queries: copies of the regions with one letter in 40 changed) into `dir`.
fn write_inputs(dir: &Path, masked: Masks) {
    let mut prng = Prng(20_261_114);
    let sequences: Vec<Vec<u8>> = [LONG, 2_000]
        .iter()
        .map(|&length| (0..length).map(|_| prng.letter()).collect())
        .collect();
    let mut fasta = String::new();
    for (i, sequence) in sequences.iter().enumerate() {
        writeln!(fasta, ">long{} soft mask chunk test", i + 1).unwrap();
        for line in sequence.chunks(80) {
            fasta.push_str(std::str::from_utf8(line).unwrap());
            fasta.push('\n');
        }
    }
    std::fs::write(dir.join("long.fna"), fasta).unwrap();
    let mut masks = String::from(
        "Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program dust,\n  algo-options \"long \
         chunks\",\n  masks {\n    masks {\n",
    );
    let locations: Vec<String> = masked
        .iter()
        .map(|(id, ranges)| {
            let items: Vec<String> = ranges
                .iter()
                .map(|(from, to)| {
                    format!(
                        "        {{\n          from {from},\n          to {to},\n          id local id {id}\n        }}"
                    )
                })
                .collect();
            format!("      packed-int {{\n{}\n      }}", items.join(",\n"))
        })
        .collect();
    masks.push_str(&locations.join(",\n"));
    masks.push_str("\n    },\n    more FALSE\n  }\n}\n");
    std::fs::write(dir.join("long_masks.asnt"), masks).unwrap();
    let mut queries = String::new();
    for (n, &(sequence, from, to)) in QUERIES.iter().enumerate() {
        let mut letters = sequences[sequence][from..to].to_vec();
        for letter in letters.iter_mut() {
            if prng.next().is_multiple_of(40) {
                *letter = prng.letter();
            }
        }
        writeln!(queries, ">lq{n} long{} {from}-{to}", sequence + 1).unwrap();
        queries.push_str(std::str::from_utf8(&letters).unwrap());
        queries.push('\n');
    }
    std::fs::write(dir.join("lq.fna"), queries).unwrap();
}

/// The frozen NCBI rows of a task.
fn expected(task: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/db_search_long")
        .join(format!("dbmask_long.{task}.6.out"));
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// The database of `write_inputs`'s files in `dir`; its name.
fn make_long(dir: &Path) -> String {
    let db = dir.join("long").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("long.fna"))
        .args(["-dbtype", "nucl", "-out", &db, "-mask_data"])
        .arg(dir.join("long_masks.asnt"))
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    db
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:243-308
// The long sequence's last stored byte holds the count 0 and no letter: its letters past the end
// read as A. The soft mask `[LONG + 3, 5_500_000)` leaves the ranges `[0, LONG + 3)` and
// `[5_500_000, LONG)`, both in the last chunk, which cuts only the second to its end; the hard mask
// `[LONG + 3, LONG + 10)` leaves the chunk `[4_999_900, LONG + 3)` after the first.
#[test]
fn a_range_past_the_sequence_reads_its_last_byte_by_chunks() {
    let long = LONG as u32;
    let dir =
        std::env::temp_dir().join(format!("losat-blastn-db-soft-past-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    write_inputs(&dir, REPLACED_MASK);
    let db = make_long(&dir);
    // `past`: the sequence's last 55 letters with the 29th changed, and AA: a word of 28 letters,
    // and one that ends two letters past the sequence (two hits on one diagonal for the soft
    // search's window). `end`: the last 100 letters.
    let fasta = std::fs::read_to_string(dir.join("long.fna")).unwrap();
    let letters: Vec<u8> = fasta
        .lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .flat_map(str::bytes)
        .collect();
    assert_eq!(letters.len(), LONG);
    let mut past = letters[LONG - 55..].to_vec();
    past[28] = if past[28] == b'A' { b'C' } else { b'A' };
    past.extend(b"AA");
    let queries = format!(
        ">past\n{}\n>end\n{}\n",
        String::from_utf8(past).unwrap(),
        std::str::from_utf8(&letters[LONG - 100..]).unwrap()
    );
    std::fs::write(dir.join("past.fna"), queries).unwrap();
    let mut failed = Vec::new();
    let mut stored = (4_900_000, 5_200_100);
    for (option, mask) in [
        ("-db_soft_mask", (long + 3, 5_500_000)),
        ("-db_hard_mask", (long + 3, long + 10)),
    ] {
        replace_mask(&db, stored, mask);
        stored = mask;
        for (task, threads) in [
            ("megablast", "1"),
            ("megablast", "4"),
            ("dc-megablast", "4"),
            ("blastn", "4"),
        ] {
            let rows = |whole: bool| {
                let mut search = losat();
                search
                    .arg("blastn")
                    .arg("-query")
                    .arg(dir.join("past.fna"))
                    .args(["-db", &db, option, "11", "-task", task, "-dust", "no"])
                    .args([
                        "-window_size",
                        "40",
                        "-outfmt",
                        "6",
                        "-num_threads",
                        threads,
                    ]);
                if whole {
                    search.env("LOSAT_X_BNREAD", "0");
                }
                let output = search.output().expect("run losat blastn");
                assert!(
                    output.status.success() && output.stderr.is_empty(),
                    "{option} {task} at {threads} threads: {}",
                    String::from_utf8_lossy(&output.stderr)
                );
                String::from_utf8(output.stdout).unwrap()
            };
            let chunks = rows(false);
            let found = |query: &str| chunks.lines().any(|row| row.starts_with(query));
            if !found("past\t") || !found("end\t") || chunks != rows(true) {
                failed.push(format!("{option} {task} at {threads} threads: {chunks}"));
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn chunked_database_sequences_scan_their_soft_ranges_as_ncbi() {
    let dir = match std::env::var_os("DBMASK_LONG_DIR") {
        Some(dir) => PathBuf::from(dir),
        None => {
            std::env::temp_dir().join(format!("losat-blastn-db-soft-long-{}", std::process::id()))
        }
    };
    std::fs::create_dir_all(&dir).unwrap();
    write_inputs(&dir, MASKS);
    let db = make_long(&dir);
    let mut failed = Vec::new();
    for task in ["megablast", "dc-megablast", "blastn", "blastn-short"] {
        let expected = expected(task);
        for threads in [1, 4] {
            let mut search = losat();
            search
                .arg("blastn")
                .arg("-query")
                .arg(dir.join("lq.fna"))
                .args(["-db", &db, "-db_soft_mask", "11", "-task", task])
                .args(["-outfmt", "6", "-num_threads", &threads.to_string()]);
            if task == "blastn-short" {
                search.args(["-evalue", "1e-5"]);
            }
            let output = search.output().expect("run losat blastn");
            assert!(
                output.status.success() && output.stderr.is_empty(),
                "{task} at {threads} threads: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            if output.stdout != expected {
                failed.push(format!("{task} at {threads} threads"));
            }
        }
    }
    if std::env::var_os("DBMASK_LONG_DIR").is_none() {
        std::fs::remove_dir_all(&dir).unwrap();
    }
    assert!(failed.is_empty(), "rows differ from NCBI's: {failed:?}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:289-307
/// Masks out of order, as makeblastdb stores them: the last range, from 2,000,100, is a later one
/// of the second chunk and starts before it. NCBI 2.17.0 gives the rows of its letters there;
/// LOSAT names the sequence and stops before any output (it used to leave the rows out).
#[test]
fn a_later_range_that_starts_before_its_chunk_is_refused() {
    const EARLY: Masks = &[(1, &[(5_500_000, 5_500_099), (2_000_000, 2_000_099)])];
    let dir =
        std::env::temp_dir().join(format!("losat-blastn-db-soft-early-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    write_inputs(&dir, EARLY);
    let db = make_long(&dir);
    for (task, threads) in [("megablast", "1"), ("dc-megablast", "4"), ("blastn", "4")] {
        let output = losat()
            .arg("blastn")
            .arg("-query")
            .arg(dir.join("lq.fna"))
            .args(["-db", &db, "-db_soft_mask", "11", "-task", task])
            .args(["-outfmt", "6", "-num_threads", threads])
            .output()
            .expect("run losat blastn");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{task}: {stderr}");
        assert!(output.stdout.is_empty(), "{task}");
        assert!(
            stderr.contains(
                "has masks that leave [2000100, 5600000) to the scan, which reads past the start \
                 of its chunk at 4999900"
            ),
            "{task}: {stderr}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The sequences of the two-volume database, their length range and the volume size limit
/// (`-max_file_sz`) that cuts them into two volumes.
const VOLUME_SEQUENCES: usize = 400;
const VOLUME_MAX_FILE_SZ: &str = "64000";

/// Writes `vols.fna` (400 sequences of 900 to 1,099 letters), `vols_masks.asnt` (up to three
/// masks of 20 to 139 letters per sequence, a quarter of the sequences without any; a mask may
/// overlap the one before it) and `vq.fna` (24 queries over sequences of both volumes, with one
/// letter in 40 changed: copies of a sequence's first mask with 10 letters on each side, which
/// the masks keep from seeding, and of 400 letters) into `dir`.
fn write_volume_inputs(dir: &Path) {
    let mut prng = Prng(20_261_115);
    let sequences: Vec<Vec<u8>> = (0..VOLUME_SEQUENCES)
        .map(|_| {
            let length = 900 + (prng.next() % 200) as usize;
            (0..length).map(|_| prng.letter()).collect()
        })
        .collect();
    let mut fasta = String::new();
    for (i, sequence) in sequences.iter().enumerate() {
        writeln!(fasta, ">v{} volume block test", i + 1).unwrap();
        for line in sequence.chunks(80) {
            fasta.push_str(std::str::from_utf8(line).unwrap());
            fasta.push('\n');
        }
    }
    std::fs::write(dir.join("vols.fna"), fasta).unwrap();
    let mut locations = Vec::new();
    let mut first_masks = vec![None; sequences.len()];
    for (i, sequence) in sequences.iter().enumerate() {
        let count = (prng.next() % 4) as usize;
        let mut items = Vec::new();
        let mut from = 50 + (prng.next() % 250) as usize;
        for _ in 0..count {
            let to = from + 19 + (prng.next() % 120) as usize;
            if to >= sequence.len() {
                break;
            }
            first_masks[i].get_or_insert((from, to));
            items.push(format!(
                "        {{\n          from {from},\n          to {to},\n          id local id {}\n        }}",
                i + 1
            ));
            // The next mask starts up to 20 letters inside this one, or after it.
            from = (to + (prng.next() % 260) as usize).saturating_sub(20);
        }
        if !items.is_empty() {
            locations.push(format!(
                "      packed-int {{\n{}\n      }}",
                items.join(",\n")
            ));
        }
    }
    let mut masks = String::from(
        "Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program dust,\n  algo-options \"two \
         volumes\",\n  masks {\n    masks {\n",
    );
    masks.push_str(&locations.join(",\n"));
    masks.push_str("\n    },\n    more FALSE\n  }\n}\n");
    std::fs::write(dir.join("vols_masks.asnt"), masks).unwrap();
    let mut queries = String::new();
    for n in 0..24 {
        let sequence = n * (VOLUME_SEQUENCES / 24) + 3;
        let (from, end) = match first_masks[sequence] {
            Some((from, to)) if n % 3 != 2 => (from - 10, to + 11),
            _ => {
                let from = (prng.next() % 400) as usize;
                (from, from + 400)
            }
        };
        let mut letters = sequences[sequence][from..end].to_vec();
        for letter in letters.iter_mut() {
            if prng.next().is_multiple_of(40) {
                *letter = prng.letter();
            }
        }
        writeln!(queries, ">vq{n} v{} {from}", sequence + 1).unwrap();
        queries.push_str(std::str::from_utf8(&letters).unwrap());
        queries.push('\n');
    }
    std::fs::write(dir.join("vq.fna"), queries).unwrap();
}

#[test]
fn masked_searches_of_two_volumes_in_many_blocks_equal_ncbi_at_any_thread_count() {
    let dir = match std::env::var_os("DBMASK_VOLS_DIR") {
        Some(dir) => PathBuf::from(dir),
        None => {
            std::env::temp_dir().join(format!("losat-blastn-db-soft-vols-{}", std::process::id()))
        }
    };
    std::fs::create_dir_all(&dir).unwrap();
    write_volume_inputs(&dir);
    let db = dir.join("vols").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(dir.join("vols.fna"))
        .args([
            "-dbtype",
            "nucl",
            "-out",
            &db,
            "-max_file_sz",
            VOLUME_MAX_FILE_SZ,
        ])
        .arg("-mask_data")
        .arg(dir.join("vols_masks.asnt"))
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        dir.join("vols.01.nsq").exists() && !dir.join("vols.02.nsq").exists(),
        "the database has two volumes"
    );
    let mut failed = Vec::new();
    for task in ["megablast", "dc-megablast", "blastn", "blastn-short"] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search_long")
            .join(format!("dbmask_vols.{task}.6.out"));
        let expected =
            std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        for threads in [1, 4, 8] {
            let mut search = losat();
            search
                .arg("blastn")
                .arg("-query")
                .arg(dir.join("vq.fna"))
                .args(["-db", &db, "-db_soft_mask", "11", "-task", task])
                .args(["-outfmt", "6", "-num_threads", &threads.to_string()]);
            if task == "blastn-short" {
                search.args(["-evalue", "1e-5"]);
            }
            let output = search.output().expect("run losat blastn");
            assert!(
                output.status.success() && output.stderr.is_empty(),
                "{task} at {threads} threads: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            if output.stdout != expected {
                failed.push(format!("{task} at {threads} threads"));
            }
        }
    }
    if std::env::var_os("DBMASK_VOLS_DIR").is_none() {
        std::fs::remove_dir_all(&dir).unwrap();
    }
    assert!(failed.is_empty(), "rows differ from NCBI's: {failed:?}");
}

/// A database of the sequences `lengths`, each with one mask, whose files a test damages.
struct Damaged {
    dir: PathBuf,
    sequences: Vec<Vec<u8>>,
}

impl Damaged {
    /// Makes the database `db` in a directory of its own (`name`).
    fn new(name: &str, lengths: &[usize]) -> Self {
        let dir = std::env::temp_dir().join(format!("losat-blastn-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut prng = Prng(20_261_227);
        let sequences: Vec<Vec<u8>> = lengths
            .iter()
            .map(|&length| (0..length).map(|_| prng.letter()).collect())
            .collect();
        let (mut fasta, mut masks) = (String::new(), Vec::new());
        for (i, sequence) in sequences.iter().enumerate() {
            let letters = std::str::from_utf8(sequence).unwrap();
            writeln!(fasta, ">d{i}\n{letters}").unwrap();
            masks.push(format!(
                "packed-int {{ {{ from 100, to 199, id local id {} }} }}",
                i + 1
            ));
        }
        std::fs::write(dir.join("db.fna"), fasta).unwrap();
        let masks = format!(
            "Blast-db-mask-info ::= {{ algo-id 2, algo-program dust, algo-options \"damaged\", \
             masks {{ masks {{ {} }}, more FALSE }} }}\n",
            masks.join(", ")
        );
        std::fs::write(dir.join("db.asnt"), masks).unwrap();
        let output = losat()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-in", "db.fna", "-out"])
            .args(["db", "-mask_data", "db.asnt"])
            .output()
            .expect("run losat makeblastdb");
        assert!(
            output.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        Self { dir, sequences }
    }

    /// Changes the bytes of the database's file `db.<ext>`.
    fn patch(&self, ext: &str, change: impl FnOnce(&mut [u8])) {
        let path = self.dir.join(format!("db.{ext}"));
        let mut bytes = std::fs::read(&path).unwrap();
        change(&mut bytes);
        std::fs::write(&path, bytes).unwrap();
    }

    /// The place of entry `i` in the offset array that is `from_end` arrays before the file's end
    /// (`.naa`: 1; `.nin`: 1 the ambiguities', 2 the letters'; big-endian, one entry more than
    /// sequences).
    fn entry(&self, bytes: &[u8], from_end: usize, i: usize) -> usize {
        bytes.len() - 4 * (self.sequences.len() + 1) * from_end + 4 * i
    }

    /// Gives the entry `to` of an offset array the value of the entry `from` plus `add`; an entry
    /// is `(from_end, i)` of `Damaged::entry`.
    fn offset(&self, ext: &str, to: (usize, usize), from: (usize, usize), add: u32) {
        self.patch(ext, |bytes| {
            let at = self.entry(bytes, from.0, from.1);
            let value = u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) + add;
            let to = self.entry(bytes, to.0, to.1);
            bytes[to..to + 4].copy_from_slice(&value.to_be_bytes());
        });
    }

    /// The start of sequence `i`'s masks in `.nac` and `.nab`: the count of algorithms, the
    /// algorithm's id and its count of masks (big-endian), then the mask `[start, end)`.
    fn blob(&self, i: usize) -> usize {
        let bytes = std::fs::read(self.dir.join("db.naa")).unwrap();
        let at = self.entry(&bytes, 1, i);
        u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize
    }

    /// Searches letters 1,000 to 1,600 of each sequence (its mask ends at 200): the exit status,
    /// the rows and the standard error.
    fn search(&self, args: &[&str]) -> (Option<i32>, String, String) {
        let queries: String = self
            .sequences
            .iter()
            .enumerate()
            .map(|(i, letters)| {
                let letters = std::str::from_utf8(&letters[1_000..1_600]).unwrap();
                format!(">q{i}\n{letters}\n")
            })
            .collect();
        std::fs::write(self.dir.join("q.fna"), queries).unwrap();
        let output = losat()
            .current_dir(&self.dir)
            .args(["blastn", "-query", "q.fna", "-db", "db"])
            .args(["-outfmt", "6 qseqid sseqid pident length"])
            .args(args)
            .output()
            .expect("run losat blastn");
        (
            output.status.code(),
            String::from_utf8(output.stdout).unwrap(),
            String::from_utf8(output.stderr).unwrap(),
        )
    }
}

impl Drop for Damaged {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// NCBI's read error of a damaged mask file (exit status 3 of BLAST+ 2.17.0).
const MASK_READ_ERROR: &str = "Database memory map file error";

// The long sequence's mask starts 100,000 letters past its end, which LOSAT refuses before the
// search. Where the masks of the sequence before it do not read, NCBI ends with that read error at
// one thread (with more it can crash); the check stops there, and the search must not cut the long
// sequence by a mask not checked.
#[test]
fn a_sequence_after_masks_that_do_not_read_is_not_searched() {
    let db = Damaged::new("db-unread-long", &[3_000, LONG, 3_000]);
    let at = db.blob(1) + 12;
    let (start, end) = (LONG as u32 + 100_000, LONG as u32 + 100_100);
    for (ext, bytes_of) in [
        ("nac", u32::to_le_bytes as fn(u32) -> [u8; 4]),
        ("nab", u32::to_be_bytes),
    ] {
        db.patch(ext, |bytes| {
            assert_eq!(bytes[at..at + 4], bytes_of(100), "{ext}");
            bytes[at..at + 4].copy_from_slice(&bytes_of(start));
            bytes[at + 4..at + 8].copy_from_slice(&bytes_of(end));
        });
    }
    let hard = |threads| db.search(&["-db_hard_mask", "11", "-num_threads", threads]);
    let index = std::fs::read(db.dir.join("db.nin")).unwrap();
    // The long sequence's ambiguity offset past the next sequence's start: its length still reads.
    db.offset("nin", (1, 1), (2, 2), 40);
    for threads in ["1", "4"] {
        let (code, rows, error) = hard(threads);
        assert_eq!((code, rows.as_str()), (Some(1), ""), "{error}");
        assert!(error.contains("the sequence of OID 1 (volume "), "{error}");
    }
    std::fs::write(db.dir.join("db.nin"), index).unwrap();
    // The first sequence's mask entry past the next one, which fails its whole block's read.
    db.offset("naa", (1, 0), (1, 1), 4);
    for threads in ["1", "4"] {
        let (code, rows, error) = hard(threads);
        assert_eq!((code, rows.as_str()), (Some(3), ""), "{error}");
        assert!(error.contains(MASK_READ_ERROR), "{error}");
    }
}

// An ambiguity offset at the sequence's start gives NCBI a length below 0, one a byte further (that
// byte 0) a length of 0: one thread passes over the sequence and searches the ones after it, but it
// reads the sequence's masks first.
#[test]
fn a_sequence_without_a_length_does_not_end_the_check_of_the_masks() {
    let db = Damaged::new("db-unread-length", &[3_000; 4]);
    let index = std::fs::read(db.dir.join("db.nin")).unwrap();
    let at = db.entry(&index, 2, 1);
    let start = u32::from_be_bytes(index[at..at + 4].try_into().unwrap()) as usize;
    db.patch("nsq", |bytes| bytes[start] = 0);
    for (add, kind) in [
        (1, "-db_hard_mask"),
        (0, "-db_hard_mask"),
        (0, "-db_soft_mask"),
    ] {
        db.offset("nin", (1, 1), (2, 1), add);
        let (code, rows, error) = db.search(&[kind, "11"]);
        assert_eq!((code, error.as_str()), (Some(0), ""), "{kind} {add}");
        let expected: String = [0, 2, 3]
            .iter()
            .map(|i| format!("q{i}\td{i}\t100.000\t600\n"))
            .collect();
        assert_eq!(rows, expected, "{kind} {add}");
    }
    let at = db.blob(1) + 9;
    for ext in ["nac", "nab"] {
        db.patch(ext, |bytes| bytes[at] = 0x40);
    }
    for kind in ["-db_hard_mask", "-db_soft_mask"] {
        let (code, rows, error) = db.search(&[kind, "11"]);
        assert_eq!((code, rows.as_str()), (Some(3), ""), "{kind}: {error}");
        assert!(error.contains(MASK_READ_ERROR), "{kind}: {error}");
    }
}
