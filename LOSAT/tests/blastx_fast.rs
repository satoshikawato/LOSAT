//! BLASTX `-task blastx-fast` on the call ABRicate makes (bin/abricate:129-141): the query comes on
//! stdin and there is no `-query`. The expected bytes are the frozen NCBI BLAST+ 2.17.0 row
//! `db.bxfast.abr.6` of `db_search_manifest/blastx.tsv`, the same search with `-query`.

use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

fn run_with_stdin(args: &[&str], stdin: &[u8]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root())
        .args(args)
        .env_remove("BLASTDB")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // A run that refuses its options exits without reading: the write may find the pipe closed.
    let _ = child.stdin.take().unwrap().write_all(stdin);
    child.wait_with_output().unwrap()
}

const ABRICATE: &[&str] = &[
    "blastx",
    "-task",
    "blastx-fast",
    "-seg",
    "no",
    "-db",
    "tests/db_search/bslice",
    "-outfmt",
    "6 qseqid qstart qend qlen sseqid sstart send slen sstrand evalue length pident gaps gapopen \
     stitle",
    "-num_threads",
    "1",
    "-evalue",
    "1E-20",
    "-culling_limit",
    "1",
    "-max_target_seqs",
    "10000",
];

#[test]
fn abricate_protein_database_call_with_the_query_on_stdin() {
    let query = std::fs::read(root().join("tests/db_search/bslice_q.fna")).unwrap();
    let expected =
        std::fs::read(root().join("tests/fixtures/db_search/db.bxfast.abr.6.out")).unwrap();
    assert!(!expected.is_empty(), "the search has hits");
    let omitted = run_with_stdin(ABRICATE, &query);
    let mut args = ABRICATE.to_vec();
    args.extend(["-query", "-"]);
    let named = run_with_stdin(&args, &query);
    for output in [omitted, named] {
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, expected);
        assert!(output.stderr.is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-859: a pipe has no position,
// so an empty one is not "Query is Empty!": NCBI prints nothing and exits 0.
#[test]
fn an_empty_pipe_is_no_query_and_no_warning() {
    let output = run_with_stdin(ABRICATE, b"");
    assert!(output.status.success());
    assert!(output.stdout.is_empty());
    assert!(output.stderr.is_empty());
}

// The formats that read the query file twice (outfmt 5, 13 to 16: the read before the search) take
// standard input as NCBI does: the run copies it into an unnamed temporary file first and writes
// the bytes of the same query as a regular file. The BLAST archive (outfmt 11) reads it once, as
// NCBI does, and writes NCBI's bytes (the title of a piped query with a byte NCBI's stream
// replaces too: tests/export_search_strategy.rs).
#[test]
fn formats_that_read_the_query_twice_take_standard_input() {
    let query = std::fs::read(root().join("tests/db_search/bslice_q.fna")).unwrap();
    for format in ["5", "15", "16"] {
        let args = |query: &'static str| {
            vec![
                "blastx",
                "-query",
                query,
                "-db",
                "tests/db_search/bslice",
                "-outfmt",
                format,
                "-num_threads",
                "1",
            ]
        };
        let named = run_with_stdin(&args("tests/db_search/bslice_q.fna"), b"");
        assert!(
            named.status.success(),
            "{format}: {}",
            String::from_utf8_lossy(&named.stderr)
        );
        assert!(!named.stdout.is_empty(), "{format}");
        let piped = run_with_stdin(&args("-"), &query);
        assert!(
            piped.status.success(),
            "{format}: {}",
            String::from_utf8_lossy(&piped.stderr)
        );
        assert_eq!(piped.stdout, named.stdout, "{format}");
        assert_eq!(piped.stderr, named.stderr, "{format}");
    }
    let output = run_with_stdin(
        &[
            "blastx",
            "-subject",
            "tests/db_search/bslice.faa",
            "-outfmt",
            "11",
        ],
        b">q\nACGT\n",
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.starts_with(b"Blast4-archive ::= {"));
    assert!(output.stderr.is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2536-2537
// `-subject -` is `cin`, read to its end before the query (`ReadSequencesToBlast`). The query
// `-` is the same stream, which then has failed: no position, so not "Query is Empty!" even
// when the standard input is a regular file, and no query batch (blast_app_util.cpp:856-859).
// The frozen NCBI rows: `blastx.stdin_s_*` and `blastx.stdin_qs_*` of
// fasta_input_fixtures/blastx.tsv.
#[test]
fn a_subject_on_standard_input_reads_as_ncbis_cin() {
    const QUERY: &str = "tests/fixtures/fasta_input/base.q.nuc.fa";
    const SUBJECT: &str = "tests/fixtures/fasta_input/base.s.prot.faa";
    let subject = std::fs::read(root().join(SUBJECT)).unwrap();
    let named = run_with_stdin(
        &[
            "blastx", "-query", QUERY, "-subject", SUBJECT, "-outfmt", "6",
        ],
        b"",
    );
    assert!(named.status.success() && !named.stdout.is_empty());
    let piped = run_with_stdin(
        &["blastx", "-query", QUERY, "-subject", "-", "-outfmt", "6"],
        &subject,
    );
    assert!(
        piped.status.success(),
        "{}",
        String::from_utf8_lossy(&piped.stderr)
    );
    assert_eq!((piped.stdout, piped.stderr), (named.stdout, named.stderr));
    // Both from standard input, a regular file there: the subjects take all of it.
    let both = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root())
        .args(["blastx", "-query", "-", "-subject", "-", "-outfmt", "7"])
        .stdin(Stdio::from(
            std::fs::File::open(root().join(SUBJECT)).unwrap(),
        ))
        .output()
        .unwrap();
    assert!(both.status.success());
    assert_eq!(both.stdout, b"# BLAST processed 0 queries\n");
    assert!(both.stderr.is_empty());
}
