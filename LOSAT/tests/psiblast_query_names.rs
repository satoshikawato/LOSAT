//! `losat psiblast` and `losat deltablast` against a database, `-outfmt` 15 and 16, whose reports
//! NCBI BLAST+ holds until the next query of another Seq-id: queries that share an accession and
//! version under other names each have a report of their own (`PD-LOSAT-NCBI-DEFECTS #2558`), the
//! bytes of the run in which the second query has an accession of its own, as NCBI BLAST+ 2.17.0
//! writes that run (the random runs `m11p`, `m11d` of line RG-XT compare the two with NCBI's).

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2413

use std::path::Path;
use std::process::Command;

/// The standard output of `program` of one query a batch: the letters of `ppn/qp_three.faa` under
/// the Seq-ids `ids`.
fn run(program: &[&str], outfmt: &str, ids: &[&str], tag: &str) -> String {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("psiblast_query_names-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let queries = std::fs::read_to_string(root.join("tests/db_search/ppn/qp_three.faa")).unwrap();
    let mut fasta = String::new();
    for ((n, record), id) in queries.split('>').skip(1).enumerate().zip(ids) {
        let letters = record.split_once('\n').unwrap().1;
        fasta += &format!(">{id} title {n}\n{letters}");
    }
    let query = dir.join("queries.faa");
    std::fs::write(&query, fasta).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root)
        .env_remove("BLASTDB")
        .env("BATCH_SIZE", "1")
        .args(program)
        .args(["-db", "tests/db_search/kb12c/kcp", "-parse_deflines"])
        .args(["-outfmt", outfmt, "-query"])
        .arg(&query)
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let errors = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{program:?} {ids:?}: {errors}");
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn each_query_of_an_accession_has_its_own_held_report() {
    let deltablast = ["deltablast", "-rpsdb", "tests/db_search/delta/deltatest"];
    for (n, program) in [
        &["psiblast"][..],
        &["psiblast", "-num_iterations", "2"],
        &deltablast,
    ]
    .into_iter()
    .enumerate()
    {
        for outfmt in ["15", "16"] {
            for third in ["lcl|other", "gb|KCW99999.1|KCNA"] {
                let second = |accession| format!("gb|{accession}|KCNB");
                let [shared, own] = ["KCW99999.1", "KCW99998.1"].map(|accession| {
                    let ids = ["gb|KCW99999.1|KCNA", &second(accession), third];
                    run(program, outfmt, &ids, &format!("{n}-{accession}"))
                });
                assert!(own.contains("KCW99998"), "{own}");
                assert_eq!(
                    shared,
                    own.replace("KCW99998", "KCW99999"),
                    "{program:?} {outfmt} {third}"
                );
            }
        }
    }
}
