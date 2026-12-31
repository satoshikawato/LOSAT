//! RPSTBLASTN on a query whose translated frames are longer than NCBI's chunk (`MAX_DBSEQ_LEN`,
//! 5,000,000 residues): the preliminary stage takes each frame as its subject and cuts it into
//! chunks of 5,000,000 residues that overlap by 100 (`s_GetNextSubjectChunk`,
//! blast_engine.c:221-276), searches each chunk alone and merges their alignments across the
//! overlap (`Blast_HSPListsMerge`, blast_hits.c:2857-3035). A gapped copy of a profile across a
//! chunk edge, with its gap in the overlap, stays two preliminary alignments, and the
//! composition-based redo then reads the better one's range (its score and e-value differ from
//! those of the whole copy found in one piece).
//!
//! The query is generated here with a fixed PRNG (`write_query`: 15,003,000 random bases, so each
//! frame has about 5,001,000 residues, with back-translated copies of the profiles of `rps_mini`,
//! `COPIES`): an insertion of 12 residues in the overlap of frame -2 and a deletion of 10 in that
//! of frame +3 (the two copies of different strands that one query can hold across the edge) and
//! a copy far from the edge. Whether the redo's score of an edge copy moves with the piece it
//! starts from depends on the random letters around it (the composition's range reaches into
//! them, up to 20 letters short of the nearest stop, `Blast_GetCompositionRange`): with the
//! PRNG's `SEED` both edge copies score otherwise in NCBI's chunks than in one piece (both in the
//! raw score and the E-value; CDD:101 also by 1 bit), so a search of the whole frame does not give
//! NCBI's rows. The expected rows are NCBI BLAST+ 2.17.0's (`tests/fixtures/rpstblastn_long/`):
//! NCBI's rpstblastn `-num_threads 1` on the same query (`RPSTBLASTN_LONG_DIR=<dir>` keeps it
//! there; README.md of that fixture directory), compared in LOSAT's words (outfmt 0's version
//! line).
//!
//! The run writes about 15 MB into a temporary directory, which stays when it fails, and searches
//! the query three times.

use std::fmt::Write as _;
use std::path::Path;

use crate::support::nucl::Prng;
use crate::support::rps::{inflate_database, AMINO_ACIDS, BASES, CODE, RPS_MINI as PROFILES};
use crate::support::{fixture, losat, LosatCommand, RunDir};

/// The PRNG's seed (see the module's text).
const SEED: u64 = 2;

/// A number below `n`, from bit 33 of the next number of xorshift64* (the query's bases, codons and inserted residues, the same
/// on every host; not the `below` of `Prng`).
fn below(prng: &mut Prng, n: usize) -> usize {
    (prng.next() >> 33) as usize % n
}

/// The query's length: every frame has more than 5,000,000 residues (two chunks, the second from
/// residue 4,999,900).
const LENGTH: usize = 15_003_000;

/// The copies: frame, first residue in the frame, profile, and the residues inserted (positive)
/// or deleted (negative) after the profile's residue `at`. The gaps of the first two fall in the
/// overlap [4,999,900, 5,000,000) of their frame's chunks.
const COPIES: [(i8, usize, usize, i32, usize); 3] = [
    // An insertion of 12 at frame residue 4,999,950.
    (-2, 4_999_850, 0, 12, 100),
    // A deletion of 10 at frame residue 4,999,990.
    (3, 4_999_880, 2, -10, 110),
    // Far from the edge.
    (1, 1_000_000, 1, 0, 0),
];

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

fn translate(bases: &[u8]) -> Vec<u8> {
    bases
        .chunks_exact(3)
        .map(|codon| {
            let index = codon.iter().fold(0, |index, base| {
                index * 4 + BASES.iter().position(|b| b == base).unwrap()
            });
            CODE[index]
        })
        .collect()
}

/// `lq.fna`: the query of `LENGTH` random bases with the `COPIES`, each back-translated with
/// codons drawn by the PRNG.
fn write_query(dir: &Path) {
    let mut prng = Prng(SEED);
    let mut query: Vec<u8> = (0..LENGTH).map(|_| BASES[below(&mut prng, 4)]).collect();
    let mut placed: Vec<(usize, usize)> = Vec::new();
    for &(frame, residue, profile, gap, at) in &COPIES {
        let profile = PROFILES[profile].as_bytes();
        let residues: Vec<u8> = if gap > 0 {
            let inserted = (0..gap).map(|_| AMINO_ACIDS[below(&mut prng, AMINO_ACIDS.len())]);
            profile[..at]
                .iter()
                .copied()
                .chain(inserted)
                .chain(profile[at..].iter().copied())
                .collect()
        } else {
            let deleted = gap.unsigned_abs() as usize;
            profile[..at]
                .iter()
                .chain(&profile[at + deleted..])
                .copied()
                .collect()
        };
        let mut bases = Vec::with_capacity(3 * residues.len());
        for &residue in &residues {
            let codons: Vec<usize> = (0..64).filter(|&i| CODE[i] == residue).collect();
            let codon = codons[below(&mut prng, codons.len())];
            bases.extend([codon / 16, codon / 4 % 4, codon % 4].map(|base| BASES[base]));
        }
        let shift = usize::from(frame.unsigned_abs()) - 1 + 3 * residue;
        let start = if frame > 0 {
            shift
        } else {
            LENGTH - shift - bases.len()
        };
        let end = start + bases.len();
        assert!(placed.iter().all(|&(from, to)| end <= from || to <= start));
        placed.push((start, end));
        if frame > 0 {
            query[start..end].copy_from_slice(&bases);
        } else {
            for (slot, base) in query[start..end].iter_mut().zip(bases.iter().rev()) {
                *slot = complement(*base);
            }
        }
        // The frame's residues there are the copy.
        let window = &query[start..end];
        let read = if frame > 0 {
            translate(window)
        } else {
            let reverse: Vec<u8> = window.iter().rev().map(|&b| complement(b)).collect();
            translate(&reverse)
        };
        assert_eq!(read, residues);
    }
    let mut fasta = String::from(">lq1 rpstblastn chunk test\n");
    for line in query.chunks(80) {
        fasta.push_str(std::str::from_utf8(line).unwrap());
        fasta.push('\n');
    }
    std::fs::write(dir.join("lq.fna"), fasta).unwrap();
}

/// The frozen NCBI rows of an output format in LOSAT's words (`losat::wording::losat_output_bytes`,
/// AGENTS.md rule 3: outfmt 0's version line names LOSAT).
fn expected(outfmt: &str) -> Vec<u8> {
    let path = fixture("rpstblastn_long").join(format!("lq.{outfmt}.out"));
    let frozen = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    losat::wording::losat_output_bytes(&frozen).into_owned()
}

#[test]
fn frames_above_max_dbseq_len_are_searched_in_ncbi_chunks() {
    let run_dir = RunDir::new("RPSTBLASTN_LONG_DIR", "losat-rpstblastn-long-query");
    let dir: &Path = &run_dir;
    write_query(dir);
    let db = inflate_database("rps_mini", dir);
    let mut failed = Vec::new();
    for (outfmt, threads) in [("6", 1), ("6", 4), ("0", 1)] {
        let output = losat()
            .arg("rpstblastn")
            .arg("-query")
            .arg(dir.join("lq.fna"))
            .arg("-db")
            .arg(&db)
            .args(["-outfmt", outfmt, "-num_threads", &threads.to_string()])
            .silent();
        if output.stdout != expected(outfmt) {
            let mut text = format!("-outfmt {outfmt} at {threads} threads");
            if outfmt == "6" {
                let _ = write!(text, ":\n{}", String::from_utf8_lossy(&output.stdout));
            }
            failed.push(text);
        }
    }
    assert!(failed.is_empty(), "rows differ from NCBI's: {failed:?}");
}
