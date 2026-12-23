//! `losat makeblastdb` with the environment variables of NCBI's LMDB writer set to values that
//! `NStr` cannot convert, against the bytes of makeblastdb 2.17.0 (the official Linux x64 release,
//! whose build tree the exception reports name; probe of 2026-11-08). The variables are read
//! when the first sequence is published: with one sequence that is in `Close`, whose exception
//! `EndBuild` turns into a creation error with the message only (exit status 1); with two it is
//! in `AddSequence`, and the exception reaches the general handler of makeblastdb, which prints
//! `Error: ` and its report (exit status 255). `LMDB_SPLIT_CHUNK_SIZE` and `LMDB_MIN_SPLIT_SIZE`
//! are read in the destructor of NCBI's LMDB writer, where makeblastdb aborts; LOSAT stops with
//! the creation error (PD-LOSAT-DATABASE-SEARCH, the inputs on which makeblastdb crashes).
//!
//! Each case runs the `losat` binary in a directory of its own, with the variable in the child's
//! environment only. The standard error stream and the exit status are compared as they are; the
//! standard output with the time, the run directory and the seconds of the log masked.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:1136-1141
//! (`BLASTDB_LMDB_MAP_SIZE`, `NStr::StringToUInt8`), c++/src/objtools/blast/seqdb_writer/
//! writedb_lmdb.cpp:58-61 (`MAX_LMDB_TXN_ENTRY`, `NStr::StringToInt`), :281-290 (the split
//! variables, `NStr::StringToUInt`), c++/src/objtools/blast/seqdb_writer/build_db.cpp:1423-1473
//! (`EndBuild`).

use std::path::PathBuf;
use std::process::Command;

/// The build tree that makeblastdb 2.17.0's reports name (the official Linux x64 release).
const ROOT: &str = "/home/coremake/release_build/build/PrepareRelease_Linux64-Alma_JSID_01_170042_130.14.18.128_9008__PrepareRelease_Linux64-Alma_1751374548/c++/compilers/unix/../..";

const ONE: &[u8] = b">seq1 first\nMKVLAAGIVGLLLAAPAQA\n";
const TWO: &[u8] = b">seq1 first\nMKVLAAGIVGLLLAAPAQA\n>seq2 second\nMKKLLPTAAAGLLLLAAQPAMA\n";

/// The input arguments of a build (`makeblastdb_with`), whose second is the input file's name:
/// FASTA, FASTA with `-parse_seqids`, and ASN.1 text.
const FASTA: &[&str] = &["-in", "in.fa"];
const FASTA_IDS: &[&str] = &["-in", "in.fa", "-parse_seqids"];
const ASN_TEXT: &[&str] = &["-in", "in.asn", "-input_type", "asn1_txt"];

/// The variables of the LMDB writer and of NCBI's ranks of Seq-ids, removed from the child's
/// environment before the case's.
const VARIABLES: [&str; 6] = [
    "BLASTDB_LMDB_MAP_SIZE",
    "MAX_LMDB_TXN_ENTRY",
    "LMDB_SPLIT_CHUNK_SIZE",
    "LMDB_MIN_SPLIT_SIZE",
    "SEQ_ID_PREFER_ACCESSION_OVER_GI",
    "SEQ_ID_AVOID_GI",
];

/// The log of a build that stopped at its second sequence ("No volumes were created").
const LOG_TWO: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n\nNo volumes were created.\n\n";
/// The log of a build of one sequence whose close failed.
const LOG_ONE: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\nNo volumes were created.\n\n";

struct Case {
    name: &'static str,
    variable: &'static str,
    value: &'static str,
    input: &'static [u8],
    parse_seqids: bool,
    status: i32,
    stdout: &'static str,
    /// The standard error stream; `{ROOT}` is the build tree.
    stderr: &'static str,
}

/// `Error: ` and the report of a `CStringException` of ncbistr.cpp.
const fn case(
    name: &'static str,
    variable: &'static str,
    value: &'static str,
    stderr: &'static str,
) -> Case {
    Case {
        name,
        variable,
        value,
        input: TWO,
        parse_seqids: false,
        status: 255,
        stdout: LOG_TWO,
        stderr,
    }
}

/// The creation error of one sequence.
const fn creation(
    name: &'static str,
    variable: &'static str,
    value: &'static str,
    stderr: &'static str,
) -> Case {
    Case {
        name,
        variable,
        value,
        input: ONE,
        parse_seqids: false,
        status: 1,
        stdout: LOG_ONE,
        stderr,
    }
}

const MAP: &str = "BLASTDB_LMDB_MAP_SIZE";
const TXN: &str = "MAX_LMDB_TXN_ENTRY";

const CASES: [Case; 15] = [
    creation("mapsz_abc_1seq", MAP, "abc", "LOSAT database creation error: Cannot convert string 'abc' to Uint8\n"),
    case("mapsz_abc_2seq", MAP, "abc", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 908: Error: (CStringException::eConvert) ncbi::NStr::StringToUInt8() - Cannot convert string 'abc' to Uint8 (m_Pos = 0)\n\n"),
    creation("mapsz_plus_1seq", MAP, "+", "LOSAT database creation error: Cannot convert string '+' to Uint8\n"),
    case("mapsz_plus_2seq", MAP, "+", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 895: Error: (CStringException::eConvert) ncbi::NStr::StringToUInt8() - Cannot convert string '+' to Uint8 (m_Pos = 1)\n\n"),
    creation("mapsz_1x_1seq", MAP, "1x", "LOSAT database creation error: Cannot convert string '1x' to Uint8\n"),
    case("mapsz_1x_2seq", MAP, "1x", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 908: Error: (CStringException::eConvert) ncbi::NStr::StringToUInt8() - Cannot convert string '1x' to Uint8 (m_Pos = 1)\n\n"),
    // The fast conversion's overflow names no ", overflow".
    creation("mapsz_ovf_1seq", MAP, "99999999999999999999", "LOSAT database creation error: Cannot convert string '99999999999999999999' to Uint8\n"),
    case("mapsz_ovf_2seq", MAP, "99999999999999999999", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 912: Error: (CStringException::eConvert) ncbi::NStr::StringToUInt8() - Cannot convert string '99999999999999999999' to Uint8 (m_Pos = 19)\n\n"),
    creation("txn_abc_1seq", TXN, "abc", "LOSAT database creation error: Cannot convert string 'abc' to Int8\n"),
    case("txn_abc_2seq", TXN, "abc", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 861: Error: (CStringException::eConvert) ncbi::NStr::StringToInt8() - Cannot convert string 'abc' to Int8 (m_Pos = 0)\n\n"),
    case("txn_endptr_2seq", TXN, "-1x", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 870: Error: (CStringException::eConvert) ncbi::NStr::StringToInt8() - Cannot convert string '-1x' to Int8 (m_Pos = 2)\n\n"),
    case("txn_intovf_2seq", TXN, "99999999999", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 640: Error: (CStringException::eConvert) ncbi::NStr::StringToInt() - Cannot convert string '99999999999' to int, overflow (m_Pos = 0)\n\n"),
    case("txn_i8ovf_2seq", TXN, "99999999999999999999", "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 852: Error: (CStringException::eConvert) ncbi::NStr::StringToInt8() - Cannot convert string '99999999999999999999' to Int8, overflow (m_Pos = 18)\n\n"),
    // makeblastdb aborts in `~CWriteDB_LMDB` (SIGABRT) after the line "Adding sequences"; LOSAT
    // stops there with a creation error, its volumes removed.
    Case {
        parse_seqids: true,
        stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n",
        ..creation("split_chunk_abc_1seq", "LMDB_SPLIT_CHUNK_SIZE", "abc", "LOSAT database creation error: Cannot convert string 'abc' to Uint8\n")
    },
    Case {
        input: TWO,
        parse_seqids: true,
        stdout: "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n",
        ..creation("split_min_abc_2seq", "LMDB_MIN_SPLIT_SIZE", "abc", "LOSAT database creation error: Cannot convert string 'abc' to Uint8\n")
    },
];

/// A directory of its own for `name`, removed when the value is dropped.
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos());
        let dir = std::env::temp_dir().join(format!(
            "losat-mkdb-exc-{name}-{}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        TempDir(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// `text` with the line parts that change from run to run replaced: the time of the log head,
/// the directory in "New DB name" and the seconds of "Adding sequences".
fn masked(text: &str) -> String {
    text.lines()
        .map(|line| {
            if line.starts_with("Building a new DB, current time: ") {
                "Building a new DB, current time: <T>".to_string()
            } else if let (true, Some(name)) = (
                line.starts_with("New DB name:   "),
                line.rsplit_once(['/', '\\']),
            ) {
                format!("New DB name:   <D>/{}", name.1)
            } else if let (true, Some(at), Some(end)) = (
                line.starts_with("Adding sequences from FASTA; added "),
                line.find(" sequences in "),
                line.rfind(" seconds."),
            ) {
                format!("{} sequences in <S>{}", &line[..at], &line[end..])
            } else {
                line.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + if text.ends_with('\n') { "\n" } else { "" }
}

/// `losat makeblastdb -in in.fa -dbtype prot -out db` (and `-parse_seqids`) in `dir`, with
/// `variable` set to `value` and the other variables of the LMDB writer and LOSAT's removed.
fn makeblastdb(
    dir: &std::path::Path,
    parse_seqids: bool,
    variable: &str,
    value: &std::ffi::OsStr,
) -> std::process::Output {
    let input = if parse_seqids { FASTA_IDS } else { FASTA };
    makeblastdb_with(dir, input, &[(variable, value)])
}

/// `losat makeblastdb <input> -dbtype prot -out db` in `dir` (`input`: `FASTA`, `FASTA_IDS` or
/// `ASN_TEXT`), with each of `variables` set and the other variables of the LMDB writer and
/// LOSAT's removed.
fn makeblastdb_with(
    dir: &std::path::Path,
    input: &[&str],
    variables: &[(&str, &std::ffi::OsStr)],
) -> std::process::Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    command
        .current_dir(dir)
        .arg("makeblastdb")
        .args(input)
        .args(["-dbtype", "prot", "-out", "db"]);
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    for name in VARIABLES {
        command.env_remove(name);
    }
    for (variable, value) in variables {
        command.env(variable, value);
    }
    command.output().expect("run losat makeblastdb")
}

#[test]
fn unconvertible_lmdb_variables_end_as_makeblastdb_ends() {
    for case in &CASES {
        let dir = TempDir::new(case.name);
        std::fs::write(dir.0.join("in.fa"), case.input).unwrap();
        let output = makeblastdb(
            &dir.0,
            case.parse_seqids,
            case.variable,
            std::ffi::OsStr::new(case.value),
        );
        assert_eq!(output.status.code(), Some(case.status), "{}", case.name);
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            // NCBI's text in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            losat::wording::losat_text(&case.stderr.replace("{ROOT}", ROOT)),
            "{}",
            case.name
        );
        assert_eq!(
            masked(&String::from_utf8_lossy(&output.stdout)),
            case.stdout,
            "{}",
            case.name
        );
    }
}

// The bytes of a variable reach `NStr` as `getenv` gives them: a byte that is not UTF-8 is quoted
// in octal (`NStr::PrintableString`), as makeblastdb 2.17.0 quotes it (probe of 2026-11-08).
#[cfg(unix)]
#[test]
fn a_variable_s_bytes_are_quoted_as_makeblastdb_quotes_them() {
    use std::os::unix::ffi::OsStrExt;
    for (variable, value, stderr) in [
        (
            MAP,
            &b"\xff"[..],
            "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 908: Error: (CStringException::eConvert) ncbi::NStr::StringToUInt8() - Cannot convert string '\\377' to Uint8 (m_Pos = 0)\n\n",
        ),
        (
            TXN,
            b"1\xff",
            "Error: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 870: Error: (CStringException::eConvert) ncbi::NStr::StringToInt8() - Cannot convert string '1\\377' to Int8 (m_Pos = 1)\n\n",
        ),
    ] {
        let dir = TempDir::new("bytes");
        std::fs::write(dir.0.join("in.fa"), TWO).unwrap();
        let output = makeblastdb(&dir.0, false, variable, std::ffi::OsStr::from_bytes(value));
        assert_eq!(output.status.code(), Some(255), "{variable}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            // NCBI's text in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            losat::wording::losat_text(&stderr.replace("{ROOT}", ROOT)),
            "{variable}"
        );
    }
}

// makeblastdb 2.17.0 does not survive these settings in the destructor of its LMDB writer (an
// unconvertible split variable: SIGABRT) or never leaves it (`MAX_LMDB_TXN_ENTRY=0`, a split
// chunk of 1; review 3 S1 `txn0_fa`, which NCBI did not end in 120 s): LOSAT refuses the database
// there with the creation error, and, as every build that LOSAT refuses, leaves no file of it
// (the LMDB lock files included).
#[test]
fn lmdb_settings_makeblastdb_does_not_survive_leave_no_file() {
    let os = std::ffi::OsStr::new;
    for (name, variables, stderr) in [
        (
            "txn0",
            &[(TXN, os("0"))][..],
            "LOSAT database creation error: MAX_LMDB_TXN_ENTRY=0: makeblastdb never finishes its \
             LMDB transactions\n",
        ),
        (
            "split1",
            &[
                ("LMDB_SPLIT_CHUNK_SIZE", os("1")),
                ("LMDB_MIN_SPLIT_SIZE", os("1")),
            ][..],
            "LOSAT database creation error: LMDB_SPLIT_CHUNK_SIZE=1: makeblastdb's split sort \
             does not end\n",
        ),
        (
            "split_abc",
            &[("LMDB_SPLIT_CHUNK_SIZE", os("abc"))][..],
            "LOSAT database creation error: Cannot convert string 'abc' to Uint8\n",
        ),
    ] {
        let dir = TempDir::new(name);
        std::fs::write(dir.0.join("in.fa"), TWO).unwrap();
        let output = makeblastdb_with(&dir.0, FASTA_IDS, variables);
        assert_eq!(output.status.code(), Some(1), "{name}");
        assert_eq!(String::from_utf8_lossy(&output.stderr), stderr, "{name}");
        let mut left: Vec<String> = std::fs::read_dir(&dir.0)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        left.sort();
        assert_eq!(left, ["in.fa"], "{name}");
    }
}

// NCBI reference (598d8ae6): c++/include/corelib/impl/ncbi_param_impl.hpp:448-463
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:736-762
// NCBI reference (598d8ae6): c++/src/objects/seq/Bioseq.cpp:280-323
/// Line DBID item seqrank-junk (2026-12-23): `SEQ_ID_PREFER_ACCESSION_OVER_GI` or
/// `SEQ_ID_AVOID_GI` set to a value NCBI cannot read (`junk`, or `99999999999`, beyond NCBI's
/// `int`). makeblastdb 2.17.0 (the official Linux x64 release, under `unshare -rn`) reads the
/// variable where its `-parse_seqids` FASTA reader first ranks a `gi`: the failed read posts and
/// throws the conversion's exception, which the general handler reports (exit status 255). A
/// `gi` in the first record ends the build before any volume ("No volumes were created.", no
/// file); one in the second record ends it after the first record, with the files that NCBI's
/// writer leaves then (`fixtures/makeblastdb_failure/seqrank_aj_2seq/`: no `.pin`, `.phr`,
/// `.psq` or `.pdb`); without a `gi`, or without `-parse_seqids`, the variable is never read.
/// An ASN.1 Bioseq (line DBID item seqrank-env, 2026-12-23: `gi 111` and `emb|CAA00001.1|`, an
/// empty `Seq-hist`, the CFastaReader `DefLine` that NCBI's FASTA reader leaves) is read where
/// makeblastdb decides whether to take that `DefLine`'s ids (`s_UseFastaReaderDeflines`, whose
/// `CBioseq::GetNonLocalId` ranks the Bioseq's ids): the build ends before any volume and, on
/// the ASN.1 path, without `EndBuild` (no line after the log's head, no file; `rank_pj_asn`);
/// without the `DefLine` the Bioseq's ids are taken as they are and the variable is never read
/// (`rank_asn_nodefline`).
#[test]
fn an_unreadable_seq_id_rank_ends_where_makeblastdb_first_ranks_a_gi() {
    const PREFER: &str = "SEQ_ID_PREFER_ACCESSION_OVER_GI";
    const AVOID: &str = "SEQ_ID_AVOID_GI";
    const ONE_GI: &[u8] = b">gi|111|emb|CAA00001.1| first\nMKVLAAGIVGLLLAAPAQA\n";
    const SECOND_GI: &[u8] =
        b">seq1 first\nMKVLAAGIVGLLLAAPAQA\n>gi|112|emb|CAA00002.1| second\nMKKLLPTAAAGLLLLAAQPAMA\n";
    // The ASN.1 text Bioseq: `ASN_HEAD`, the `DefLine` (`ASN_DEFLINE`) or none, `ASN_TAIL`.
    const ASN_HEAD: &str = r#"Seq-entry ::= seq {
  id {
    gi 111,
    embl {
      accession "CAA00001",
      version 1
    }
  },
  descr {
    title "first""#;
    const ASN_DEFLINE: &str = r#",
    user {
      type str "CFastaReader",
      data {
        {
          label str "DefLine",
          data str ">gi|111|emb|CAA00001.1| first"
        }
      }
    }"#;
    const ASN_TAIL: &str = r#"
  },
  inst {
    repr raw,
    mol aa,
    length 19,
    seq-data ncbieaa "MKVLAAGIVGLLLAAPAQA",
    hist {
    }
  }
}
"#;
    const LOG_SECOND_GI: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n\n\n";
    const LOG_ASN_GI: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.asn\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n";
    const JUNK: &str = "\nError: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 861: Error: (CStringException::eConvert) ncbi::NStr::StringToInt8() - Cannot convert string 'junk' to Int8 (m_Pos = 0)\n\n";
    const LEFT: &str = "fixtures/makeblastdb_failure/seqrank_aj_2seq";
    let tests = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let asn_defline = format!("{ASN_HEAD}{ASN_DEFLINE}{ASN_TAIL}");
    let asn_plain = format!("{ASN_HEAD}{ASN_TAIL}");
    // A gi in the first record: the log of a build that made no volume (`LOG_TWO`).
    let cases = [
        (
            "rank_pj_1seq",
            PREFER,
            "junk",
            FASTA_IDS,
            ONE_GI,
            LOG_TWO,
            format!("Error: [makeblastdb] Error reading CParam value SeqId/PreferAccessionOverGi{JUNK}"),
            &[][..],
        ),
        (
            "rank_po_1seq",
            PREFER,
            "99999999999",
            FASTA_IDS,
            ONE_GI,
            LOG_TWO,
            "Error: [makeblastdb] Error reading CParam value SeqId/PreferAccessionOverGi\nError: NCBI C++ Exception:\n    T0 \"{ROOT}/src/corelib/ncbistr.cpp\", line 640: Error: (CStringException::eConvert) ncbi::NStr::StringToInt() - Cannot convert string '99999999999' to int, overflow (m_Pos = 0)\n\n".to_string(),
            &[][..],
        ),
        (
            "rank_aj_2seq",
            AVOID,
            "junk",
            FASTA_IDS,
            SECOND_GI,
            LOG_SECOND_GI,
            format!("Error: [makeblastdb] Error reading CParam value SeqId/AvoidGi{JUNK}"),
            &["db.pos", "db.pot", "db.ptf", "db.pto"][..],
        ),
        (
            "rank_pj_asn",
            PREFER,
            "junk",
            ASN_TEXT,
            asn_defline.as_bytes(),
            LOG_ASN_GI,
            format!("Error: [makeblastdb] Error reading CParam value SeqId/PreferAccessionOverGi{JUNK}"),
            &[][..],
        ),
    ];
    for (name, variable, value, args, input, stdout, stderr, left) in cases {
        let dir = TempDir::new(name);
        std::fs::write(dir.0.join(args[1]), input).unwrap();
        let output = makeblastdb_with(&dir.0, args, &[(variable, std::ffi::OsStr::new(value))]);
        assert_eq!(output.status.code(), Some(255), "{name}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            // NCBI's text in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            losat::wording::losat_text(&stderr.replace("{ROOT}", ROOT)),
            "{name}"
        );
        assert_eq!(
            masked(&String::from_utf8_lossy(&output.stdout)),
            stdout,
            "{name}"
        );
        let mut found: Vec<String> = std::fs::read_dir(&dir.0)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|file| file != args[1])
            .collect();
        found.sort();
        assert_eq!(found, left, "{name}");
        for file in left {
            assert!(
                std::fs::read(dir.0.join(file)).unwrap()
                    == std::fs::read(tests.join(LEFT).join(file)).unwrap(),
                "{name}: {file} is not the file that makeblastdb leaves"
            );
        }
    }
    // The variable is never read: a build of no `gi` (`-parse_seqids`), one of a `gi` that is
    // read as a local id's text (no `-parse_seqids`), and the ASN.1 Bioseq without its `DefLine`.
    for (name, args, input, count) in [
        ("rank_local_2seq", FASTA_IDS, TWO, 2),
        ("rank_noparse_1seq", FASTA, ONE_GI, 1),
        ("rank_asn_nodefline", ASN_TEXT, asn_plain.as_bytes(), 1),
    ] {
        let dir = TempDir::new(name);
        std::fs::write(dir.0.join(args[1]), input).unwrap();
        let output = makeblastdb_with(&dir.0, args, &[(PREFER, std::ffi::OsStr::new("junk"))]);
        assert_eq!(output.status.code(), Some(0), "{name}");
        assert_eq!(String::from_utf8_lossy(&output.stderr), "", "{name}");
        assert_eq!(
            masked(&String::from_utf8_lossy(&output.stdout)),
            format!("\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  {}\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added {count} sequences in <S> seconds.\n\n\n", args[1]),
            "{name}"
        );
    }
}

#[test]
fn the_mask_keeps_everything_else() {
    assert_eq!(
        masked("\n\nBuilding a new DB, current time: 11/08/2026 19:07:40\nNew DB name:   /a b/c/db\nAdding sequences from FASTA; added 1 sequences in 0.000256197 seconds.\n\n"),
        "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n"
    );
}
