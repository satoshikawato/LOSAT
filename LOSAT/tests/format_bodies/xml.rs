//! BLAST XML (outfmt 5): the bodies of the tests in `outfmt5_<program>.rs`.

use std::path::Path;
use std::process::Stdio;

use crate::support::crate_dir;
use crate::support::formats::{command_in, fasta_bytes, refused_for_punctuation, run_in, THREADS};

/// The protein that the files' queries and subjects are made of (the queries of the translated
/// programs are its back-translation).
pub const PROTEIN: &str = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";

/// `count` queries titled `q<n> plain`, the `n`-th with the sequence `sequence(n)`, except that the
/// title at `bad_title` is the one given.
pub fn plain_queries<'a>(
    path: &Path,
    count: usize,
    sequence: impl Fn(usize) -> &'a str,
    bad_title: Option<(usize, &[u8])>,
) {
    let titles: Vec<String> = (0..count).map(|n| format!("q{n} plain")).collect();
    let mut records: Vec<(&[u8], &[u8])> = Vec::new();
    for (n, title) in titles.iter().enumerate() {
        records.push((title.as_bytes(), sequence(n).as_bytes()));
    }
    if let Some((index, title)) = bad_title {
        records[index].0 = title;
    }
    fasta_bytes(path, &records);
}

/// `program` (`tblastn`) searches `query` (`queries` of them, more than a query batch holds)
/// against `subject` with `-outfmt 5`: one document for the batches, with one header, the
/// Iteration numbers of the whole run in the order of the document, and one trailer.
#[track_caller]
pub fn several_batches_make_one_document_with_global_iteration_numbers(
    program: &str,
    query: &Path,
    subject: &Path,
    queries: usize,
) {
    for threads in THREADS {
        let case = format!("{program} -outfmt 5, {threads} threads");
        let output = run_in(
            crate_dir(),
            &[
                program,
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                "5",
                "-num_threads",
                threads,
            ],
            &[],
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{case}: {stderr}");
        let text = String::from_utf8(output.stdout.clone()).expect("ASCII");
        assert_eq!(text.matches("<?xml").count(), 1, "{case}");
        assert_eq!(text.matches("<BlastOutput_program>").count(), 1, "{case}");
        assert_eq!(text.matches("<Iteration>").count(), queries, "{case}");
        for n in 1..=queries {
            assert!(
                text.contains(&format!("<Iteration_iter-num>{n}</Iteration_iter-num>")),
                "{case}: {n}"
            );
        }
        // the numbers rise in the order of the document
        let numbers: Vec<u32> = text
            .split("<Iteration_iter-num>")
            .skip(1)
            .map(|rest| rest.split('<').next().unwrap().parse().unwrap())
            .collect();
        assert_eq!(
            numbers,
            (1..=queries as u32).collect::<Vec<u32>>(),
            "{case}"
        );
        assert!(
            text.ends_with("</Iteration>\n</BlastOutput_iterations>\n</BlastOutput>\n\n"),
            "{case}: the trailer"
        );
    }
}

/// `program` (`tblastn`, `tblastx`) formats once, after every batch is searched: a query title of
/// punctuation alone in `query`, in a later batch, is refused before the first byte of standard
/// output.
#[track_caller]
pub fn a_refusal_in_a_later_batch_writes_nothing(program: &str, query: &Path, subject: &Path) {
    for threads in THREADS {
        let output = run_in(
            crate_dir(),
            &[
                program,
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                "5",
                "-num_threads",
                threads,
            ],
            &[],
        );
        refused_for_punctuation(
            &output,
            &program.to_uppercase(),
            "a query title",
            b"",
            &format!("{program} -outfmt 5, {threads} threads"),
        );
    }
}

/// `-query -` with standard input on /dev/null (seekable): NCBI's `program` (`tblastn`, `tblastx`)
/// stops at "Query is Empty!" before the formatter writes anything (no header, no epilog): 0 bytes
/// and exit status 0. An empty pipe is another path (one newline): `outfmt5_no_query.rs`.
#[track_caller]
pub fn an_empty_seekable_query_input_writes_nothing(program: &str, subject: &Path) {
    for threads in THREADS {
        let (mut command, _home) = command_in(
            crate_dir(),
            &[
                program,
                "-query",
                "-",
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                "5",
                "-num_threads",
                threads,
            ],
            &[],
        );
        let output = command.stdin(Stdio::null()).output().expect("run losat");
        let case = format!("{program} -outfmt 5, {threads} threads");
        assert_eq!(output.status.code(), Some(0), "{case}");
        assert!(output.stdout.is_empty(), "{case}");
        assert_eq!(
            output.stderr,
            format!("Warning: [{program}] Query is Empty!\n").as_bytes(),
            "{case}"
        );
    }
}
