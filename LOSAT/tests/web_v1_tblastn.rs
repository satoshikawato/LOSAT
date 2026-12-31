//! The shared vector of web ABI v1's TBLASTN (`tests/fixtures/web_v1_tblastn/cases.tsv`): its
//! expected files are the bytes `losat tblastn` writes for each case, so `losat_web_run_pair` and
//! `losat_web_run_pair_handles` (`src/web_api.rs`, whose tests run on wasm32-wasip1 in the web
//! workflow) and `tblastn::web::run_pair` (`src/algorithm/tblastn/web.rs`) are held to the
//! command line through them. When the vector was made (2026-11-04), every case but the two
//! parser errors (LOSAT's own messages) was also byte-identical to NCBI BLAST+ 2.17.0 tblastn, on
//! standard output and standard error. ABI v1 keeps those two messages (it is frozen); the command
//! line now reads its arguments with NCBI's reader (line RG item K4i-2b), whose report the test
//! checks for them in place of the bytes.

use crate::support::{fixture, losat, scratch, LosatCommand};

#[test]
fn the_cli_writes_the_bytes_of_the_web_v1_tblastn_vector() {
    let dir = fixture("web_v1_tblastn");
    let root = scratch("losat-web-v1-tblastn");
    let cases = std::fs::read_to_string(dir.join("cases.tsv")).expect("cases");
    let mut count = 0;
    for line in cases.lines().filter(|line| !line.starts_with('#')) {
        let [name, query, subject, label, outfmt, extra, kind] =
            line.split('\t').collect::<Vec<_>>()[..]
        else {
            panic!("seven columns: {line:?}");
        };
        // The query is named `query` and the subject by its label, as `losat_web_run_pair`
        // (`subject`) and `losat_web_run_pair_handles` (the stored label) name them.
        let work = root.join(name);
        std::fs::create_dir_all(&work).expect("work directory");
        std::fs::copy(dir.join(query), work.join("query")).expect("query");
        std::fs::copy(dir.join(subject), work.join(label)).expect("subject");
        // The words of `losat_web_run_pair`: the extra words, then `-outfmt` and its value.
        let output = losat()
            .current_dir(&work)
            .args(["tblastn", "-query", "query", "-subject", label])
            .args(extra.split_whitespace())
            .args(["-outfmt", outfmt])
            .run();
        // The frozen bytes are NCBI-identical (see above); LOSAT writes them in its own words
        // (`losat::wording`, AGENTS.md rule 8).
        let expected = losat::wording::losat_output_bytes(
            &std::fs::read(dir.join(format!("{name}.{kind}"))).expect(name),
        )
        .into_owned();
        // ABI v1 returns LOSAT's own parser messages (`error: ...`), as when it was frozen; the
        // command line writes NCBI's reader's report for them (its usage, the line of `=` and
        // NCBI's posts, exit status 1).
        if kind == "err" && expected.starts_with(b"error: ") {
            let report = &output.stderr;
            assert_eq!(output.code, Some(1), "{name}: {report}");
            assert!(output.stdout.is_empty(), "{name}: wrote a report");
            assert!(
                report.starts_with("USAGE\n")
                    && report.contains(&format!("\n{}\n\nError: ", "=".repeat(72)))
                    && report.ends_with('\n'),
                "{name}: {report}"
            );
        } else if kind == "out" {
            assert_eq!(output.code, Some(0), "{name}: {output:?}");
            assert!(output.stdout == expected, "{name}: report differs");
        } else {
            assert_ne!(output.code, Some(0), "{name}: {output:?}");
            assert!(output.stdout.is_empty(), "{name}: wrote a report");
            assert!(
                output.stderr.as_bytes() == expected,
                "{name}: {}",
                output.stderr
            );
        }
        count += 1;
    }
    assert_eq!(count, 11);
}
