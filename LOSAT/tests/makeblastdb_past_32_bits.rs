//! `losat makeblastdb` on FASTA records of 4,294,967,296 letters or more (gaps included), whose
//! length NCBI's `CFastaReader` counts in a 32-bit `TSeqPos` (line RG DECISIONS K3-6, K3-8,
//! KC-11d-2), against the bytes of makeblastdb 2.17.0 (the official Linux x64 release, whose build
//! tree the exception reports name; probes of 2026-11-13, remaining-gaps-20261112/K/k3/f2probe/cli/gen.py,
//! and of 2026-11-24, K/kc/p11d/p2). `AddSequences` skips the record (a gi above 4294967295, a
//! length of 0 modulo 2^32, a delta that starts with a gap of unknown length), stops at its
//! wrapped length (above 2,147,483,647), `s_FixBioseqDeltas` throws for a protein whose gaps
//! stayed a delta, or the record is built with its wrapped length: NCBI first makes the letters of
//! its gaps (4 GiB or more) and keeps the first letters; LOSAT makes only the letters it keeps.
//!
//! Each case runs the `losat` binary in a directory of its own. The standard error stream and the
//! exit status are compared as they are; the standard output with the time, the run directory and
//! the seconds of the log masked.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:290-304
//! (`s_FixBioseqDeltas`), :805-876 (`AddSequences`); c++/src/objtools/readers/fasta.cpp:1074,
//! 1347, 1386 (`m_TotalGapLength`).

use crate::support::dbfiles::undated_build;
use crate::support::{losat, scratch};

/// The build tree that makeblastdb 2.17.0's reports name (the official Linux x64 release).
const ROOT: &str = "/home/coremake/release_build/build/PrepareRelease_Linux64-Alma_JSID_01_170042_130.14.18.128_9008__PrepareRelease_Linux64-Alma_1751374548/c++/compilers/unix/../..";

struct Case {
    name: &'static str,
    input: &'static [u8],
    dbtype: &'static str,
    parse_seqids: bool,
    status: i32,
    stdout: &'static str,
    /// The standard error stream; `{ROOT}` is the build tree.
    stderr: &'static str,
}

#[rustfmt::skip]
const CASES: [Case; 11] = [
    Case { name: "big_gi_nucl", input: ">gi|4294967296 big gi\nA\n>?4294967295\n>?1\nA\n>b\nACGTACGT\n".as_bytes(), dbtype: "nucl", parse_seqids: true, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring gi '4294967296' as it has value larger then 4294967295\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "big_gi_prot", input: ">gi|4294967296 big gi\nM\n>?4294967295\n>?1\nK\n>b\nMKVLAAGG\n".as_bytes(), dbtype: "prot", parse_seqids: true, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring gi '4294967296' as it has value larger then 4294967295\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "wrapped_to_0_nucl", input: ">a\nA\n>?4294967295\n>b\nACGTACGT\n".as_bytes(), dbtype: "nucl", parse_seqids: false, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring sequence 'lcl|1' as it has no sequence data\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "wrapped_to_0_gaps", input: ">a\n>?4294967295\n>?1\n>b\nACGTACGT\n".as_bytes(), dbtype: "nucl", parse_seqids: false, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring sequence 'lcl|1' as it has no sequence data\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "wrapped_to_0_prot", input: ">p\n>?4294967295\n>?1\n>q\nMKVLAAGG\n".as_bytes(), dbtype: "prot", parse_seqids: false, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring sequence 'lcl|1' as it has no sequence data\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "lone_hyphen_first", input: ">a\n-\n>?4294967295\n>?1\nA\n>b\nACGTACGT\n".as_bytes(), dbtype: "nucl", parse_seqids: false, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring sequence 'lcl|1' as it has no sequence data\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "too_long_after_wrap", input: ">a\n>?4294967295\n>?4294967295\n>b\nACGTACGT\n".as_bytes(), dbtype: "nucl", parse_seqids: false, status: 1, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n\nNo volumes were created.\n\n", stderr: "LOSAT database creation error: Sequences longer than 2,147,483,647 bases are not supported.  Offending sequence is lcl|1\n" },
    Case { name: "protein_delta", input: ">p\nMKV\n>?4294967295\n>?1\nKKKK\n".as_bytes(), dbtype: "prot", parse_seqids: false, status: 255, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n\nNo volumes were created.\n\n", stderr: "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/objtools/blast/seqdb_writer/build_db.cpp\", line 303: Error: (CMultisourceException::eArgErr) BLASTDB::ncbi::s_FixBioseqDeltas() - lcl|1: Protein delta sequences are not supported.\n\n" },
    Case { name: "protein_delta_parsed_id", input: ">q\nMKVL\n>sp|P12345|ABC_HUMAN x\nM\n>?2147483648\n>?2147483648\nK\n".as_bytes(), dbtype: "prot", parse_seqids: true, status: 255, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n\n\n", stderr: "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/objtools/blast/seqdb_writer/build_db.cpp\", line 303: Error: (CMultisourceException::eArgErr) BLASTDB::ncbi::s_FixBioseqDeltas() - sp|P12345|ABC_HUMAN: Protein delta sequences are not supported.\n\n" },
    Case { name: "delta_built_wrapped", input: ">a\nACGT\n>?4294967295\n>?4294967295\nAC\n".as_bytes(), dbtype: "nucl", parse_seqids: false, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
    Case { name: "substituted_wrapped_prot", input: ">p\nMKV\n>?4294967295\n>?2\nKKKK\n".as_bytes(), dbtype: "prot", parse_seqids: false, status: 0, stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n", stderr: "" },
];

/// `losat makeblastdb -in in.fa -dbtype <dbtype> -out db` (and `-parse_seqids`) on `input` in a
/// directory of its own.
fn makeblastdb(name: &str, input: &[u8], dbtype: &str, parse_seqids: bool) -> std::process::Output {
    let dir = scratch(&format!("losat-mkdb-32-{name}"));
    std::fs::write(dir.join("in.fa"), input).unwrap();
    let mut command = losat();
    command.current_dir(&dir).args([
        "makeblastdb",
        "-in",
        "in.fa",
        "-dbtype",
        dbtype,
        "-out",
        "db",
    ]);
    if parse_seqids {
        command.arg("-parse_seqids");
    }
    command.output().expect("run losat makeblastdb")
}

#[test]
fn records_past_32_bits_end_as_makeblastdb_ends() {
    for case in &CASES {
        let output = makeblastdb(case.name, case.input, case.dbtype, case.parse_seqids);
        assert_eq!(output.status.code(), Some(case.status), "{}", case.name);
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            // NCBI's text in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            losat::wording::losat_text(&case.stderr.replace("{ROOT}", ROOT)),
            "{}",
            case.name
        );
        assert_eq!(
            undated_build(&String::from_utf8_lossy(&output.stdout)),
            case.stdout,
            "{}",
            case.name
        );
    }
}
