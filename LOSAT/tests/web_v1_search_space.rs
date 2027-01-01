//! The shared vector of web ABI v1's `-searchsp` and `-dbsize` (`tests/fixtures/web_v1_search_space/`):
//! its expected files are the bytes `losat blastn`, `losat tblastx` and `losat blastp` write for each
//! case, so `losat_web_run_pair` (`src/web_api.rs`, whose tests run on wasm32-wasip1 in the web
//! workflow) is held to the command line through them. When the vector was made (2026-11-10), every
//! case was also byte-identical to NCBI BLAST+ 2.17.0 on standard output.

use crate::support::{fixture, losat, scratch};

#[test]
fn the_cli_writes_the_bytes_of_the_web_v1_search_space_vector() {
    let dir = fixture("web_v1_search_space");
    let root = scratch("losat-web-v1-space");
    let cases = std::fs::read_to_string(dir.join("cases.tsv")).expect("cases");
    let mut count = 0;
    for line in cases.lines().filter(|line| !line.starts_with('#')) {
        let [name, program, query, subject, outfmt, extra] =
            line.split('\t').collect::<Vec<_>>()[..]
        else {
            panic!("six columns: {line:?}");
        };
        let work = root.join(name);
        std::fs::create_dir_all(&work).expect("work directory");
        std::fs::copy(dir.join(query), work.join("query")).expect("query");
        std::fs::copy(dir.join(subject), work.join("subject")).expect("subject");
        // The words of `losat_web_run_pair`: the extra words, then `-outfmt` and its value.
        let output = losat()
            .current_dir(&work)
            .args([program, "-query", "query", "-subject", "subject"])
            .args(extra.split_whitespace())
            .args(["-outfmt", outfmt])
            .output()
            .expect("losat");
        assert!(output.status.success(), "{name}: {output:?}");
        let expected = std::fs::read(dir.join(format!("{name}.out"))).expect(name);
        assert!(output.stdout == expected, "{name}: report differs");
        count += 1;
    }
    assert_eq!(count, 12);
}
