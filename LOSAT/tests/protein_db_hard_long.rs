//! BLASTP and BLASTX `-db_hard_mask` on protein database sequences with hard ranges longer than
//! NCBI's chunk (`MAX_DBSEQ_LEN`, 5,000,000 residues), out-of-order masks whose parts overlap
//! (`PartsOutOfOrder`), one-word short chunks whose HSPs merge with another chunk's, and an
//! unmasked > 5,000,000-residue sibling sequence (series NP, M4b-3d).
//!
//! The database is generated deterministically (`write_inputs`) and built with
//! `losat makeblastdb -mask_data`, then searched by `blastp` and `blastx` at 1 and 4 threads
//! across default (CBS 2), `-comp_based_stats 0`, `-ungapped -comp_based_stats 0`,
//! `-window_size 0`, and `-subject_besthit`. Expected outputs in
//! `tests/fixtures/db_search_long/dbmask_prot_hard_long.*.6.out` were frozen from official NCBI
//! BLAST+ 2.17.0 on the same inputs (`DBMASK_PROT_HARD_LONG_DIR=<dir>` keeps them there).

use std::path::Path;

use crate::support::{
    argument, fixture, losat, makeblastdb, scratch, write_fasta, LosatCommand, RunDir,
};

const ALPHABET: &[u8] = b"WYFHCMIVKRDEPNQST";

fn make_motif(mut seed: u32, length: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(length);
    for _ in 0..length {
        seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345) & 0x7fff_ffff;
        out.push(ALPHABET[(seed as usize) % ALPHABET.len()]);
    }
    out
}

fn prot_to_dna(prot: &[u8]) -> String {
    let mut dna = String::with_capacity(prot.len() * 3);
    for &aa in prot {
        let codon = match aa {
            b'A' => "GCT",
            b'C' => "TGC",
            b'D' => "GAC",
            b'E' => "GAA",
            b'F' => "TTC",
            b'G' => "GGT",
            b'H' => "CAC",
            b'I' => "ATC",
            b'K' => "AAA",
            b'L' => "CTG",
            b'M' => "ATG",
            b'N' => "AAC",
            b'P' => "CCG",
            b'Q' => "CAG",
            b'R' => "CGT",
            b'S' => "TCT",
            b'T' => "ACC",
            b'V' => "GTT",
            b'W' => "TGG",
            b'Y' => "TAC",
            other => panic!("unexpected residue byte {other}"),
        };
        dna.push_str(codon);
    }
    dna
}

/// Writes `phl.faa`, `phl_masks.asnt`, `phlq.faa`, and `phlq.fna` into `dir`.
fn write_inputs(dir: &Path) {
    // Long-range subject template (5,000,300 aa):
    // - motif m0 at [500, 580)
    // - bridge motif at [4_999_840, 5_000_060) straddling 5,000,000 chunk boundaries
    // - motif m1 at [5_000_090, 5_000_170)
    let m0 = make_motif(301, 80);
    let m_bridge = make_motif(302, 220);
    let m1 = make_motif(303, 80);
    let mut long_seq = vec![b'A'; 5_000_300];
    long_seq[500..580].copy_from_slice(&m0);
    long_seq[4_999_840..5_000_060].copy_from_slice(&m_bridge);
    long_seq[5_000_090..5_000_170].copy_from_slice(&m1);

    // Out-of-order subject (400 aa): motif at [80, 280).
    let m_po = make_motif(101, 200);
    let mut po_seq = vec![b'A'; 400];
    po_seq[80..280].copy_from_slice(&m_po);

    // OneWord merge subject (240 aa): motif at [20, 120) with WWW at [70, 73).
    let mut m_ow = make_motif(202, 100);
    m_ow[50..53].copy_from_slice(b"WWW");
    let mut ow_seq = vec![b'A'; 240];
    ow_seq[20..120].copy_from_slice(&m_ow);

    write_fasta(
        dir.join("phl.faa"),
        &[
            ("phl_lr_mid", &long_seq),
            ("phl_lr_po", &long_seq),
            ("phl_lr_plain", &long_seq),
            ("phl_po", &po_seq),
            ("phl_ow", &ow_seq),
        ],
        80,
    );

    // Masks (0-based inclusive `from..=to`):
    // 1 (phl_lr_mid):   [10, 20), [5_000_250, 5_000_280) -> LongRange in middle
    // 2 (phl_lr_po):    [620, 650), [50, 80), [5_000_250, 5_000_280) -> PartsOutOfOrder + LongRange
    // 3 (phl_lr_plain): no masks -> unmasked > 5,000,000 sibling in a -db_hard_mask database
    // 4 (phl_po):       [250, 280), [100, 130), [320, 340) -> PartsOutOfOrder overlap merge
    // 5 (phl_ow):       [40, 60), [55, 70), [72, 90), [50, 68), [200, 210) -> OneWord overlap merge
    let masks_entries: &[(u32, &[(usize, usize)])] = &[
        (1, &[(10, 19), (5_000_250, 5_000_279)]),
        (2, &[(620, 649), (50, 79), (5_000_250, 5_000_279)]),
        (4, &[(250, 279), (100, 129), (320, 339)]),
        (5, &[(40, 59), (55, 69), (72, 89), (50, 67), (200, 209)]),
    ];
    let mut asnt = String::from(
        "Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program seg,\n  algo-options \"m4b3d \
         long hard\",\n  masks {\n    masks {\n",
    );
    let blocks: Vec<String> = masks_entries
        .iter()
        .map(|(id, ranges)| {
            let items: Vec<String> = ranges
                .iter()
                .map(|(from, to)| {
                    format!(
                        "        {{\n          from {from},\n          to {to},\n          id \
                         local id {id}\n        }}"
                    )
                })
                .collect();
            format!("      packed-int {{\n{}\n      }}", items.join(",\n"))
        })
        .collect();
    asnt.push_str(&blocks.join(",\n"));
    asnt.push_str("\n    },\n    more FALSE\n  }\n}\n");
    std::fs::write(dir.join("phl_masks.asnt"), asnt).unwrap();

    let mut q_bridge_gap2 = Vec::with_capacity(218);
    q_bridge_gap2.extend_from_slice(&m_bridge[..100]);
    q_bridge_gap2.extend_from_slice(&m_bridge[102..]);

    let q_po_exact = m_po[30..180].to_vec();
    let mut q_po_gap2 = Vec::with_capacity(148);
    q_po_gap2.extend_from_slice(&m_po[30..95]);
    q_po_gap2.extend_from_slice(&m_po[97..180]);
    let mut q_po_gap12 = Vec::with_capacity(138);
    q_po_gap12.extend_from_slice(&m_po[30..90]);
    q_po_gap12.extend_from_slice(&m_po[102..180]);

    let prot_queries: Vec<(&str, &[u8])> = vec![
        ("q_bridge", &m_bridge),
        ("q_bridge_gap2", &q_bridge_gap2),
        ("q_m0", &m0),
        ("q_po_exact", &q_po_exact),
        ("q_po_gap2", &q_po_gap2),
        ("q_po_gap12", &q_po_gap12),
        ("q_ow", &m_ow),
    ];
    write_fasta(dir.join("phlq.faa"), &prot_queries, 80);

    let dna_owned: Vec<(&str, Vec<u8>)> = prot_queries
        .iter()
        .map(|&(name, seq)| (name, prot_to_dna(seq).into_bytes()))
        .collect();
    let dna_refs: Vec<(&str, &[u8])> = dna_owned
        .iter()
        .map(|(name, seq)| (*name, seq.as_slice()))
        .collect();
    write_fasta(dir.join("phlq.fna"), &dna_refs, 80);
}

fn expected(name: &str) -> Vec<u8> {
    let path = fixture("db_search_long").join(format!("dbmask_prot_hard_long.{name}.6.out"));
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

const OUTFMT: &str = "6 std nident positive btop";

/// The protein database `db` of `faa` with the masks of `asnt`; returns `db` as an argument.
#[track_caller]
fn make_prot_db(faa: &Path, asnt: &Path, db: &Path) -> String {
    makeblastdb(faa, "prot", db, &["-mask_data", &argument(asnt)])
}

#[test]
fn protein_hard_masked_long_ranges_and_out_of_order_chunks_match_ncbi() {
    let run_dir = RunDir::new("DBMASK_PROT_HARD_LONG_DIR", "losat-protein-db-hard-long");
    let dir: &Path = &run_dir;
    write_inputs(dir);
    let db = make_prot_db(
        &dir.join("phl.faa"),
        &dir.join("phl_masks.asnt"),
        &dir.join("phl"),
    );

    let modes: &[(&str, &[&str])] = &[
        ("def", &[]),
        ("cbs0", &["-comp_based_stats", "0"]),
        ("ungapped", &["-ungapped", "-comp_based_stats", "0"]),
        ("w0", &["-window_size", "0"]),
        ("besthit", &["-subject_besthit"]),
    ];

    let mut failed = Vec::new();
    for &(prog, query_file) in &[("blastp", "phlq.faa"), ("blastx", "phlq.fna")] {
        for &(mode, extra) in modes {
            let label = format!("{prog}.{mode}");
            let want = expected(&label);
            for threads in [1, 4] {
                let output = losat()
                    .arg(prog)
                    .query(dir.join(query_file))
                    .args(["-db", &db, "-db_hard_mask", "21", "-outfmt", OUTFMT])
                    .args(extra)
                    .threads(threads)
                    .run();
                if output.code != Some(0) || !output.stderr.is_empty() {
                    failed.push(format!(
                        "{label} t{threads}: status {:?}, stderr {:?}",
                        output.code, output.stderr
                    ));
                } else if output.stdout != want {
                    failed.push(format!(
                        "{label} t{threads}: {} bytes vs expected {}",
                        output.stdout.len(),
                        want.len()
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "mismatches:\n{}", failed.join("\n"));
}

/// Verifies decision B-d on `overlap_past_list` (`blast_engine.c:579-580`):
/// - `po_last`: out-of-order masks into the final range are refused before the search
///   (`HardMaskShape::LastRangeOverlap`).
/// - `po_ow_last`: a short `OneWord` chunk whose HSP meets the final chunk across NCBI's
///   out-of-bounds overlap read is refused during the search (`last_range_overlap_merge_refusal`).
/// - `lr_last`: a final hard range longer than `MAX_DBSEQ_LEN` (5,000,000 residues) merges
///   within its own range with `DBSEQ_CHUNK_OVERLAP = 100` (not refused).
#[test]
fn protein_hard_masked_last_range_overlap_refusal_and_long_last_range() {
    let dir = scratch("losat-protein-db-hard-last-overlap");

    let make_asnt = |ranges: &[(usize, usize)]| -> String {
        let items: Vec<String> = ranges
            .iter()
            .map(|(from, to)| {
                format!("        {{\n          from {from},\n          to {to},\n          id local id 1\n        }}")
            })
            .collect();
        format!(
            "Blast-db-mask-info ::= {{\n  algo-id 2,\n  algo-program seg,\n  algo-options \"m4b3d \
             last\",\n  masks {{\n    masks {{\n      packed-int {{\n{}\n      }}\n    }},\n    \
             more FALSE\n  }}\n}}\n",
            items.join(",\n")
        )
    };
    let build_db = |name: &str, seq: &[u8], ranges: &[(usize, usize)]| -> String {
        let faa = dir.join(format!("{name}.faa"));
        let asnt = dir.join(format!("{name}.asnt"));
        write_fasta(faa.clone(), &[(name, seq)], 80);
        std::fs::write(&asnt, make_asnt(ranges)).unwrap();
        make_prot_db(&faa, &asnt, &dir.join(name))
    };
    let assert_refused =
        |label: &str, prog: &str, qpath: &Path, db: &str, extra: &[&str], needle: &str| {
            let out = losat()
                .arg(prog)
                .query(qpath)
                .args(["-db", db, "-db_hard_mask", "21", "-outfmt", "6"])
                .args(extra)
                .run();
            assert_eq!(out.code, Some(1), "{label} {prog} {extra:?}");
            let stderr = &out.stderr;
            assert!(
                stderr.contains(needle),
                "{label} {prog} {extra:?}: {stderr}"
            );
        };
    let mode_extras: &[&[&str]] = &[&[], &["-ungapped", "-comp_based_stats", "0"]];

    // 1. po_last: static pre-search refusal (`HardMaskShape::LastRangeOverlap`).
    let m_po = make_motif(101, 200);
    let mut po_seq = vec![b'A'; 400];
    po_seq[80..280].copy_from_slice(&m_po);
    let po_last_db = build_db("po_last", &po_seq, &[(250, 279), (100, 129)]);
    let q_po_faa = dir.join("q_po.faa");
    let q_po_fna = dir.join("q_po.fna");
    write_fasta(q_po_faa.clone(), &[("q_po", &m_po[30..180])], 80);
    let q_po_dna = prot_to_dna(&m_po[30..180]).into_bytes();
    write_fasta(q_po_fna.clone(), &[("q_po", &q_po_dna)], 80);
    for (prog, qpath) in [("blastp", &q_po_faa), ("blastx", &q_po_fna)] {
        for &extra in mode_extras {
            assert_refused(
                "po_last",
                prog,
                qpath,
                &po_last_db,
                extra,
                "merges alignments across an overlap read past its list of ranges",
            );
        }
    }

    // 2. po_ow_last: dynamic search-time refusal (`last_range_overlap_merge_refusal`).
    // Matches `ov_s2`: `WWW` at 60 (chunk [60, 55)) pairs with `WWW` at 70 (chunk [70, 72),
    // length 2) in two-hit mode, leaving an HSP ending at 72 > final chunk offset 68.
    let mut m_ow = make_motif(202, 100);
    m_ow[50..53].copy_from_slice(b"WWW");
    let mut ow_seq = vec![b'A'; 240];
    ow_seq[20..120].copy_from_slice(&m_ow);
    ow_seq[60..63].copy_from_slice(b"WWW");
    let po_ow_last_db = build_db(
        "po_ow_last",
        &ow_seq,
        &[(40, 59), (55, 69), (72, 89), (50, 67)],
    );
    let q_ow_faa = dir.join("q_ow.faa");
    let q_ow_fna = dir.join("q_ow.fna");
    write_fasta(q_ow_faa.clone(), &[("q_ow", &m_ow)], 80);
    let q_ow_dna = prot_to_dna(&m_ow).into_bytes();
    write_fasta(q_ow_fna.clone(), &[("q_ow", &q_ow_dna)], 80);
    for (prog, qpath) in [("blastp", &q_ow_faa), ("blastx", &q_ow_fna)] {
        assert_refused(
            "po_ow_last",
            prog,
            qpath,
            &po_ow_last_db,
            &["-evalue", "1000"],
            "has alignments from an earlier range that meet the final part across an overlap \
             NCBI BLAST+ 2.17.0 reads past its list of ranges",
        );
    }

    // 3. lr_last: final hard range > MAX_DBSEQ_LEN merges within its own range using overlap 100.
    let m_bridge = make_motif(302, 220);
    let mut lr_seq = vec![b'A'; 5_000_300];
    lr_seq[4_999_840..5_000_060].copy_from_slice(&m_bridge);
    let lr_last_db = build_db("lr_last", &lr_seq, &[(10, 19)]);
    let q_br_faa = dir.join("q_br.faa");
    let q_br_fna = dir.join("q_br.fna");
    write_fasta(q_br_faa.clone(), &[("q_bridge", &m_bridge)], 80);
    let q_br_dna = prot_to_dna(&m_bridge).into_bytes();
    write_fasta(q_br_fna.clone(), &[("q_bridge", &q_br_dna)], 80);
    for (prog, qpath) in [("blastp", &q_br_faa), ("blastx", &q_br_fna)] {
        for &extra in mode_extras {
            let run_lr = |threads: &str| {
                losat()
                    .arg(prog)
                    .query(qpath)
                    .args([
                        "-db",
                        &lr_last_db,
                        "-db_hard_mask",
                        "21",
                        "-outfmt",
                        "6",
                        "-num_threads",
                        threads,
                    ])
                    .args(extra)
                    .run()
            };
            let out1 = run_lr("1");
            assert!(
                out1.code == Some(0) && out1.stderr.is_empty(),
                "lr_last {prog} {extra:?}: status={:?} err={}",
                out1.code,
                out1.stderr
            );
            let stdout = out1.text();
            assert!(
                stdout.contains("4999841\t5000060"),
                "lr_last {prog} {extra:?} did not merge across 5M boundary:\n{stdout}"
            );
            let out4 = run_lr("4");
            assert_eq!(
                out1.stdout, out4.stdout,
                "lr_last t1 vs t4 {prog} {extra:?}"
            );
        }
    }
}
