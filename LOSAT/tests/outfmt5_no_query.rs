//! BLAST XML (outfmt 5) of BLASTP and BLASTN when no query is formatted (an empty standard
//! input as the query): NCBI writes the epilog's end of line alone, one newline.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2242-2243
//! (`m_SerialXmlEnd` is empty until a query is formatted; frozen NCBI 2.17.0 output: `\n`.)

use crate::support::formats::{run_with_stdin, THREADS};
use crate::support::{crate_dir, db_search, scratch};

const PROTEIN_SUBJECT: &[u8] =
    b">s1 subject\nMWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPK\n";
const NUCLEOTIDE_SUBJECT: &[u8] =
    b">s1 subject\nATGGCTAGCTAGGATCCGATCGATTTAGGCTAGCTAGGCTAATCGGATCGATCGGGATCGATTAGCCTAGG\n";

/// `args` with an empty standard input, a pipe that ends at once: exit status 0 and one newline.
#[track_caller]
fn writes_one_newline(args: &[&str]) {
    let output = run_with_stdin(crate_dir(), args, b"");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "{args:?}: {stderr}");
    assert_eq!(output.stdout, b"\n", "{args:?}");
}

#[test]
fn an_empty_query_input_writes_one_newline() {
    let dir = scratch("outfmt5_noquery");
    for (program, subject, db) in [
        ("blastp", PROTEIN_SUBJECT, "residues"),
        ("blastn", NUCLEOTIDE_SUBJECT, "nslice"),
    ] {
        let subject_path = dir.join(format!("{program}.fa"));
        std::fs::write(&subject_path, subject).expect("write subject");
        let db_path = db_search(db);
        for subject_args in [
            ["-subject", subject_path.to_str().unwrap()],
            ["-db", db_path.as_str()],
        ] {
            for threads in THREADS {
                let mut args = vec![
                    program,
                    "-query",
                    "-",
                    "-outfmt",
                    "5",
                    "-num_threads",
                    threads,
                ];
                args.extend(subject_args);
                writes_one_newline(&args);
            }
        }
    }
}

/// TBLASTN and TBLASTX (OF4b): the same newline, also with a matrix name TBLASTN runs and the
/// XML formatting table does not know (`-matrix blosum62`, NCBI's lookup of the run ignores
/// case, the XML writer's `strcmp` does not; with no formatted query NCBI never reads the
/// table).
#[test]
fn an_empty_query_pipe_writes_one_newline_for_tblastn_and_tblastx() {
    let dir = scratch("outfmt5_noquery_tx");
    let subject_path = dir.join("subject.fa");
    std::fs::write(&subject_path, NUCLEOTIDE_SUBJECT).expect("write subject");
    let cases: [(&str, &[&str]); 4] = [
        ("tblastn", &[]),
        ("tblastn", &["-matrix", "blosum62"]),
        (
            "tblastn",
            &[
                "-matrix",
                "BLOSUM45",
                "-word_size",
                "2",
                "-comp_based_stats",
                "0",
            ],
        ),
        ("tblastx", &[]),
    ];
    for (program, extra) in cases {
        for threads in THREADS {
            let mut args = vec![
                program,
                "-query",
                "-",
                "-subject",
                subject_path.to_str().unwrap(),
                "-outfmt",
                "5",
                "-num_threads",
                threads,
            ];
            args.extend_from_slice(extra);
            writes_one_newline(&args);
        }
    }
}
