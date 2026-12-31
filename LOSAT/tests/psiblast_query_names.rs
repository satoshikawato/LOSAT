//! `losat psiblast` and `losat deltablast` against a database, `-outfmt` 15 and 16, whose reports
//! NCBI BLAST+ holds until the next query of another Seq-id: queries that share an accession and
//! version under other names are in one report there, and in LOSAT too (`PD-LOSAT-NCBI-DEFECTS
//! #2558`, what stays). The rows of `tests/db_search_manifest/{psiblast,deltablast}.ppn.tsv` in
//! those formats, against NCBI's frozen bytes in LOSAT's words (`losat::wording::losat_output_bytes`):
//! the report made by the run's end, by a third query, and by a third query whose id a reported
//! database record has; and a first query with the id of such a record.

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2413

use std::path::Path;
use std::process::Command;

#[test]
fn held_reports_join_the_queries_of_an_accession_as_ncbi_does() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut run = 0;
    for program in ["psiblast", "deltablast"] {
        let manifest = root.join(format!("tests/db_search_manifest/{program}.ppn.tsv"));
        for row in std::fs::read_to_string(manifest).unwrap().lines() {
            let cells: Vec<&str> = row.split('\t').collect();
            let &[id, _, "ncbi", db, query, args, outfmt @ ("15" | "16"), ..] = cells.as_slice()
            else {
                continue;
            };
            let mut args: Vec<&str> = args.split(' ').collect();
            let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
            command.env_remove("BLASTDB").env_remove("BATCH_SIZE");
            if let Some(size) = args[0].strip_prefix("BATCH_SIZE=") {
                command.env("BATCH_SIZE", size);
                args.remove(0);
            }
            let output = command
                .current_dir(root)
                .args([program, "-db", db, "-query", query, "-outfmt", outfmt])
                .args(args)
                .output()
                .unwrap();
            let errors = String::from_utf8_lossy(&output.stderr);
            assert!(output.status.success(), "{id}: {errors}");
            let ncbi = root.join(format!("tests/fixtures/db_search/{id}.out"));
            let ncbi = std::fs::read(ncbi).unwrap();
            assert!(
                output.stdout == *losat::wording::losat_output_bytes(&ncbi),
                "{id}"
            );
            run += 1;
        }
    }
    assert_eq!(run, 8, "the rows of the two manifests");
}
