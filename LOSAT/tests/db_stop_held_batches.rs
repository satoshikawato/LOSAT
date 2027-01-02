//! A prefetch stop after query batches that the program still holds (review of line RG series D's
//! D-SO-5, L3; 2026-11-28): two sequences hold the stopping subject's accession under gis of
//! their own (`gi|8001|ref|NP_000002.1|` and `gi|8002|ref|NP_000002.1|`, made here), the first
//! batch reports the first, the second batch the second, and the third batch reports the
//! accession's own sequence (`ref|NP_000002.1|` of `multidb/ldp`), whose lookup fails in a list
//! with a database that has no accession table (`multidb/lda`). NCBI BLAST+ 2.17.0 does not look
//! that accession up: its data loader holds it from the second batch's load, the last one, and
//! NCBI writes the second holder's letters for the subject (exit status 0; the review's probe,
//! D/logs/tbx_stream_off/l3probe). LOSAT's programs look no accession up, as they show each hit as
//! the record it is aligned to: they have no such stop, and write each batch's own sequence, as NCBI
//! does where the three have ids of their own. BLASTN is here both as it streams its reports and with
//! `LOSAT_X_RPTSTREAM=0`, which holds them.

use std::path::{Path, PathBuf};

use crate::support::{losat, makeblastdb, records_between, scratch, test_file, LosatCommand, Run};

/// `count` random residues after a methionine (no stop codon in their back-translation).
fn protein(seed: u64, count: usize) -> String {
    let mut state = seed;
    std::iter::once('M')
        .chain((1..count).map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            char::from(b"ACDEFGHIKLMNPQRSTVWY"[((state >> 33) % 20) as usize])
        }))
        .collect()
}

/// The letters of `protein` coded by one codon each.
fn coding(protein: &str) -> String {
    protein
        .chars()
        .map(|residue| {
            let index = "ACDEFGHIKLMNPQRSTVWY".find(residue).unwrap();
            [
                "GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG", "ATG", "AAT",
                "CCG", "CAG", "CGT", "TCT", "ACC", "GTT", "TGG", "TAT",
            ][index]
        })
        .collect()
}

fn record(defline: &str, letters: &str) -> String {
    let mut text = format!(">{defline}\n");
    for line in letters.as_bytes().chunks(60) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    text
}

/// The databases `h1*` and `h2*` in `dir` of one sequence each (`one`, `two`), both of the accession
/// `accession` under gis of their own. Their names sort before `lda*` and `ldp*`, so that the
/// sequences' OIDs follow the list's order wherever the run's directory is (NCBI BLAST+ and LOSAT
/// gave `multidb`'s volumes the first OIDs for names `one*` and `two*` in a directory under the
/// home's `.cache`).
fn holders(dir: &Path, accession: &str, one: &str, two: &str, dbtype: &str) -> [String; 2] {
    [("8001", "one", one), ("8002", "two", two)].map(|(gi, which, letters)| {
        let name = format!("h{}{dbtype}", &gi[3..]);
        let defline = format!("gi|{gi}|ref|{accession}| holder {which} of the stopping accession");
        let fasta = dir.join(format!("{name}.fa"));
        std::fs::write(&fasta, record(&defline, letters)).unwrap();
        makeblastdb(
            &fasta,
            dbtype,
            &dir.join(name),
            &["-parse_seqids", "-blastdb_version", "5"],
        )
    })
}

/// The query file `name` in `dir`: `one`, `two` and the record `third`.
fn queries(dir: &Path, name: &str, one: &str, two: &str, third: String) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(
        &path,
        record("q1 of holder one", one) + &record("q2 of holder two", two) + &third,
    )
    .unwrap();
    path
}

/// The list of the holders' databases, then `multidb/lda` and `multidb/ldp` of `suffix`.
fn list([a, b]: &[String; 2], suffix: &str) -> String {
    let multidb = test_file("db_search/multidb");
    format!(
        "{a} {b} {} {}",
        multidb.join(format!("lda{suffix}")).display(),
        multidb.join(format!("ldp{suffix}")).display()
    )
}

fn run(program: &str, query: &Path, dbs: &str, stream: bool) -> Run {
    let mut command = losat();
    command
        .arg(program)
        .arg("-query")
        .arg(query)
        .args(["-db", dbs, "-evalue", "1e-10", "-outfmt", "6"])
        .env("BATCH_SIZE", "1");
    if !stream {
        command.env("LOSAT_X_RPTSTREAM", "0");
    }
    command.run()
}

#[test]
fn each_batch_writes_its_own_sequence_where_an_accession_has_several_holders() {
    let dir = scratch("losat-db-stop-held-batches-names");
    let (one, two) = (protein(81, 200), protein(82, 200));
    let nucleotide = holders(&dir, "NM_000002.1", &coding(&one), &coding(&two), "nucl");
    let proteins = queries(
        &dir,
        "q.faa",
        &one,
        &two,
        records_between(
            &test_file("db_search/multidb").join("mix2_q.faa"),
            "P69905.2",
            "P69905.2",
        ),
    );
    let nucleotides = queries(
        &dir,
        "q.fna",
        &coding(&one),
        &coding(&two),
        records_between(
            &test_file("db_search/multidb").join("mix2_q.fna"),
            "ENST00000320868.9",
            "ENST00000320868.9",
        ),
    );
    for (program, query, dbs, stream, accession) in [
        (
            "blastn",
            &nucleotides,
            list(&nucleotide, "n"),
            true,
            "NM_000002.1",
        ),
        (
            "blastn",
            &nucleotides,
            list(&nucleotide, "n"),
            false,
            "NM_000002.1",
        ),
    ] {
        let output = run(program, query, &dbs, stream);
        let case = format!("{program} stream={stream}");
        // Each query is a copy of the sequence of its batch: 600, 600 and 577 letters.
        assert_eq!(output.code, Some(0), "{case}: {output:?}");
        assert!(output.stderr.is_empty(), "{case}: {output:?}");
        let stdout = output.text();
        let rows: Vec<Vec<&str>> = (stdout.lines())
            .map(|line| line.split('\t').take(4).collect())
            .collect();
        let row = |query, letters| vec![query, accession, "100.000", letters];
        let want = [
            row("q1", "600"),
            row("q2", "600"),
            row("ENST00000320868.9", "577"),
        ];
        assert_eq!(rows, want, "{case}");
    }
    // NCBI BLAST+ 2.17.0 (2027-01-01) on the same sequences in version 4 databases, the holders'
    // ids `ref|NM_100001.1|` and `ref|NM_100002.1|`, or `ref|NM_300007.1|` and `ref|NM_300008.1|`,
    // the old id put back.
    let output = run("tblastn", &proteins, &list(&nucleotide, "n"), true);
    assert_eq!(output.stderr, "", "tblastn");
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        "q1\tNM_000002.1\t100.000\t200\t0\t0\t1\t200\t1\t600\t3.33e-157\t422\n\
         q2\tNM_000002.1\t100.000\t200\t0\t0\t1\t200\t1\t600\t5.19e-148\t398\n\
         P69905.2\tNM_000002.1\t100.000\t142\t0\t0\t1\t142\t38\t463\t9.85e-105\t286\n",
        "tblastn"
    );
    assert_eq!(output.code, Some(0), "tblastn");
}

/// PSIBLAST and DELTABLAST write each batch's own sequence in every format that loads its subjects:
/// the title of each query's sequence once a round, and the rows of NCBI BLAST+ 2.17.0 (2027-01-03)
/// on the same sequences in version 4 databases, the holders' ids `ref|NP_100001.1|` and
/// `ref|NP_100002.1|`, or `ref|NP_300007.1|` and `ref|NP_300008.1|`, the old id put back. With the
/// one id NCBI writes the second holder's letters for the third query (4.930 % identity).
#[test]
fn psiblast_and_deltablast_write_each_batchs_own_sequence_in_every_format() {
    let dir = scratch("losat-db-stop-held-batches-rounds");
    let (one, two) = (protein(81, 200), protein(82, 200));
    let proteins = holders(&dir, "NP_000002.1", &one, &two, "prot");
    let mix = test_file("db_search/multidb").join("mix2_q.faa");
    let third = records_between(&mix, "P69905.2", "P69905.2");
    let query = queries(&dir, "q.faa", &one, &two, third);
    let domains = test_file("db_search/delta/deltatest");
    // The rows of a query: its name, its letters and the e-value and bit score of each round.
    let row = |query: &str, letters: u32, scores: &str| {
        format!(
            "{query}\tNP_000002.1\t100.000\t{letters}\t0\t0\t1\t{letters}\t1\t{letters}\t{scores}\n"
        )
    };
    const FIRST: [&str; 3] = ["2.27e-157\t422", "3.83e-158\t424", "8.58e-106\t286"];
    const WITH_PSSM: [&str; 3] = ["8.90e-156\t417", "1.75e-158\t424", "2.39e-100\t273"];
    let rps = ["-rpsdb", domains.to_str().unwrap()];
    for (program, options, rounds, end) in [
        ("psiblast", &[][..], &[FIRST][..], ""),
        (
            "psiblast",
            &["-num_iterations", "2"],
            &[FIRST, WITH_PSSM],
            "\nSearch has CONVERGED!\n",
        ),
        ("deltablast", &rps, &[WITH_PSSM], ""),
    ] {
        for outfmt in ["0", "5", "6", "15"] {
            let output = losat()
                .arg(program)
                .arg("-query")
                .arg(&query)
                .args(["-db", &list(&proteins, ""), "-evalue", "1e-10"])
                .args(["-outfmt", outfmt])
                .args(options)
                .env("BATCH_SIZE", "1")
                .run();
            let case = format!("{program} {options:?} -outfmt {outfmt}");
            assert_eq!(output.code, Some(0), "{case}: {}", output.stderr);
            assert!(
                !output.stderr.contains("Error"),
                "{case}: {}",
                output.stderr
            );
            let text = output.text();
            if outfmt == "6" {
                let want: String = [("q1", 200), ("q2", 200), ("P69905.2", 142)]
                    .iter()
                    .enumerate()
                    .map(|(at, &(query, letters))| {
                        let rows: String = (rounds.iter())
                            .map(|scores| row(query, letters, scores[at]))
                            .collect();
                        rows + end
                    })
                    .collect();
                assert_eq!(text, want, "{case}");
                continue;
            }
            for title in [
                "holder one of the stopping accession",
                "holder two of the stopping accession",
                "loadord packed number 2",
            ] {
                let shown = match outfmt {
                    "0" => format!("\n>NP_000002.1 {title}\n"),
                    "5" => format!("<Hit_def>{title}</Hit_def>"),
                    _ => format!("\"title\": \"{title}\""),
                };
                let count = text.matches(&shown).count();
                assert_eq!(count, rounds.len(), "{case}: {title}\n{text}");
            }
        }
    }
}
