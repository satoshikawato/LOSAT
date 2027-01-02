//! `losat psiblast` and `losat deltablast` against a database, `-outfmt` 15 and 16, whose reports
//! NCBI BLAST+ holds until the next query of another Seq-id: queries that share an accession and
//! version under other names are in one report there, and in LOSAT too (`PD-LOSAT-NCBI-DEFECTS
//! #2558`, what stays). The rows of `tests/db_search_manifest/{psiblast,deltablast}.ppn.tsv` in
//! those formats, against NCBI's frozen bytes in LOSAT's words (`losat::wording::losat_output_bytes`):
//! the report made by the run's end, by a third query, and by a third query whose id a reported
//! database record has; and a first query with the id of such a record. And what such a report
//! shows of its query.

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2413

use crate::support::{self, losat_in};

#[test]
fn held_reports_join_the_queries_of_an_accession_as_ncbi_does() {
    let root = support::crate_dir();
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
            let mut command = support::losat();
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

/// The lines `names` of a report, in its order: each name's place in `names` with its value.
fn values(report: &str, names: &[&str], (open, close): (&str, &str)) -> Vec<(usize, String)> {
    let read = |line: &str| {
        let line = line.trim();
        names.iter().enumerate().find_map(|(at, name)| {
            let value = line.strip_prefix(&*format!("{open}{name}{close}"))?;
            let value = match open {
                "<" => value.strip_suffix(&*format!("</{name}>"))?,
                _ => value.trim_end_matches(',').trim_matches('"'),
            };
            Some((at, value.to_owned()))
        })
    };
    report.lines().filter_map(read).collect()
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-532
/// The JSON report is held, and NCBI makes it after it dropped the query, without title, coordinates
/// and rows. LOSAT writes the query's own, those of `-outfmt 5` of the same command
/// (`PD-LOSAT-NCBI-DEFECTS #NNNN`).
#[test]
fn a_held_report_shows_the_query_and_its_alignments_as_outfmt_5_does() {
    const XML: [&str; 11] = [
        "Iteration_query-ID",
        "Iteration_query-def",
        "Iteration_query-len",
        "Hit_def",
        "Hsp_query-from",
        "Hsp_query-to",
        "Hsp_hit-from",
        "Hsp_hit-to",
        "Hsp_qseq",
        "Hsp_hseq",
        "Hsp_midline",
    ];
    const JSON: [&str; 11] = [
        "query_id",
        "query_title",
        "query_len",
        "title",
        "query_from",
        "query_to",
        "hit_from",
        "hit_to",
        "qseq",
        "hseq",
        "midline",
    ];
    let root = support::crate_dir();
    for (program, rounds) in [
        (&["psiblast"][..], "1"),
        (&["psiblast"], "2"),
        (&["deltablast", "-rpsdb", "delta/deltatest"], "1"),
        (&["deltablast", "-rpsdb", "delta/deltatest"], "2"),
    ] {
        let report = |outfmt: &str| {
            let search = ["-db", "delta/dbs", "-query", "delta/q_two.faa"];
            let options = ["-num_iterations", rounds, "-outfmt", outfmt];
            let args = [program, &search, &options].concat();
            losat_in(&root.join("tests/db_search"), &args).text()
        };
        let what = format!("{program:?}, {rounds} rounds");
        let xml = values(&report("5"), &XML, ("<", ">"));
        for query in ["qserp mutated serpin consensus", "qtail serpin then kinase"] {
            assert!(xml.contains(&(1, query.to_owned())), "{what}: {query}");
        }
        assert!(xml.iter().any(|(at, _)| *at == 8), "{what}: an alignment");
        assert_eq!(values(&report("15"), &JSON, ("\"", "\": ")), xml, "{what}");
    }
}
