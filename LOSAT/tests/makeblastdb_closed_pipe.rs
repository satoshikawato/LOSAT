//! `losat makeblastdb` whose standard output is a pipe that its reader has closed, against
//! makeblastdb 2.17.0 (the official Linux x64 release; probes of 2026-11-24 for line RG item KD,
//! Q-KD-1). NCBI's first line of the log meets the closed pipe and SIGPIPE ends the process (exit
//! status 141, no message) before an existing database of the name is deleted and before any file
//! of the build is made: only the output directory, which the constructor creates first, is
//! there. LOSAT ends at that line with `BLAST failed to write output` on its standard error and
//! exit status 6 (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10; the Owner's answer
//! 「Q-RGT-PIPE=A」 of 2026-12-04, exit status 0 and no message before). With `-logfile` the log goes
//! to its file and the build runs as with an open pipe; a `-logfile` that is the closed pipe ends
//! the build as the standard output does. Without `-logfile`, a standard error that is such a pipe
//! ends the build at NCBI's first post there
//! (`a_post_on_a_closed_standard_error_ends_the_build_where_ncbis_ends`, line RG item T8c round 4).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1114
//! (the constructor: the output directory, the first lines of the log, `DeleteBlastDb`),
//! c++/src/app/blastdb/makeblastdb.cpp:1199-1201 (the log: the file of `-logfile`, or `cout`).

// A closed pipe ends NCBI's process by SIGPIPE outside Windows only; on Windows its write fails
// without a signal and the build goes on (exception 10).
#![cfg(unix)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::time::SystemTime;

use crate::closed_pipe::closed_pipe;
use crate::lmdb_pages::lmdb_pages_check;
use crate::mac_file_buffer::{ncbi_file_on_this_host, MacFile};

mod temp_support;
use temp_support::{empty_home, SYSTEM_WIDE_REGISTRY};

const NUC: &str = ">seq1 first\nACGTACGTACGTAGCTAGCTAGCTAGCATCGATCGATCGATCGATCGTAGCTAGCTAGCTAGCTAGCATGC\n>seq2 second\nTTGACCGGTTAACCGGTTAAGGCCTTAAGGCCTTAAACGTACGTACGTAGCTAGCTAGCATCGATCGATCG\n";
// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROT: &str = ">sp|P12345|AAA_HUMAN Alpha protein\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV\n";

/// LOSAT's text of a failed write (`cli::NativeError::write_failure`), also that of a closed pipe.
const FAILED_WRITE: &str = "BLAST failed to write output\n";

/// The log of the nucleotide build, its time, output directory and seconds masked (NCBI's
/// `-logfile` log of the probe).
const LOG: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/d\nNew DB title:  t\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n";

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::fs::canonicalize(std::env::temp_dir())
            .unwrap()
            .join(format!(
                "losat-mkdb-closed-pipe-{name}-{}",
                std::process::id()
            ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// `losat makeblastdb` in `dir` with `words`, its standard output `stdout`.
fn makeblastdb(dir: &Path, words: &[&str], stdout: Stdio) -> Output {
    makeblastdb_with(dir, words, stdout, Stdio::piped())
}

/// `losat makeblastdb` in `dir` with `words`, its standard output `stdout` and its standard error
/// `stderr`.
fn makeblastdb_with(dir: &Path, words: &[&str], stdout: Stdio, stderr: Stdio) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    command.current_dir(dir);
    empty_home(&mut command, dir);
    command
        .arg("makeblastdb")
        .args(words)
        .stdin(Stdio::null())
        .stdout(stdout)
        .stderr(stderr);
    for (name, _) in std::env::vars_os() {
        let name = name.to_string_lossy().into_owned();
        if name.starts_with("LOSAT_")
            || name.starts_with("NCBI_CONFIG")
            || name == "BLASTDB"
            || name.starts_with("LMDB_")
        {
            command.env_remove(name);
        }
    }
    command.output().expect("run losat makeblastdb")
}

/// The names of the entries of `dir`, in order.
fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The files of `dir` with their bytes and modification times.
fn snapshot(dir: &Path) -> Vec<(String, Vec<u8>, SystemTime)> {
    names(dir)
        .into_iter()
        .map(|name| {
            let path = dir.join(&name);
            let modified = std::fs::metadata(&path).unwrap().modified().unwrap();
            (name, std::fs::read(&path).unwrap(), modified)
        })
        .collect()
}

/// The time, the output directory and the seconds of a log masked.
fn masked(log: &str, d: &Path) -> String {
    let mut out = log.replace(d.to_str().unwrap(), "<D>");
    for (start, end, fill) in [
        ("current time: ", "\n", "<T>"),
        (" sequences in ", " seconds.", "<S>"),
    ] {
        if let Some(i) = out.find(start) {
            let from = i + start.len();
            if let Some(j) = out[from..].find(end) {
                out.replace_range(from..from + j, fill);
            }
        }
    }
    out
}

#[test]
fn a_closed_pipe_at_the_first_line_makes_no_file() {
    for (name, input, words) in [
        ("nucl", NUC, &["-dbtype", "nucl"][..]),
        ("prot", PROT, &["-dbtype", "prot"][..]),
        (
            "nucl4",
            NUC,
            &["-dbtype", "nucl", "-blastdb_version", "4", "-parse_seqids"][..],
        ),
    ] {
        let tmp = TempDir::new(name);
        std::fs::write(tmp.0.join("in.fa"), input).unwrap();
        let words = [
            &["-in", "in.fa"][..],
            words,
            &["-out", "p/d", "-title", "t"],
        ]
        .concat();
        let output = makeblastdb(&tmp.0, &words, closed_pipe());
        assert_eq!(output.status.code(), Some(6), "{name}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            FAILED_WRITE,
            "{name}"
        );
        assert!(names(&tmp.0.join("p")).is_empty(), "{name}");
    }
}

#[test]
fn an_old_database_of_the_name_is_left_as_it_was() {
    let tmp = TempDir::new("old");
    std::fs::write(tmp.0.join("in.fa"), NUC).unwrap();
    let words = ["-in", "in.fa", "-dbtype", "nucl", "-out", "p/d", "-title"];
    let built = makeblastdb(&tmp.0, &[&words[..], &["old"]].concat(), Stdio::null());
    assert_eq!(built.status.code(), Some(0));
    let before = snapshot(&tmp.0.join("p"));
    assert!(before.iter().any(|(name, _, _)| name == "d.nsq"));
    let output = makeblastdb(&tmp.0, &[&words[..], &["t"]].concat(), closed_pipe());
    assert_eq!(output.status.code(), Some(6));
    assert_eq!(String::from_utf8_lossy(&output.stderr), FAILED_WRITE);
    assert!(snapshot(&tmp.0.join("p")) == before);
}

#[test]
fn logfile_builds_with_the_pipe_closed() {
    let tmp = TempDir::new("logfile");
    std::fs::write(tmp.0.join("in.fa"), NUC).unwrap();
    let words = [
        "-in", "in.fa", "-dbtype", "nucl", "-out", "p/d", "-title", "t", "-logfile", "l.log",
    ];
    let output = makeblastdb(&tmp.0, &words, closed_pipe());
    assert_eq!(output.status.code(), Some(0));
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(
        names(&tmp.0.join("p")),
        ["d.ndb", "d.nhr", "d.nin", "d.njs", "d.not", "d.nsq", "d.ntf", "d.nto"]
    );
    let log = std::fs::read_to_string(tmp.0.join("l.log")).unwrap();
    assert_eq!(masked(&log, &tmp.0.join("p")), LOG);
}

#[test]
fn a_logfile_that_is_the_closed_pipe_makes_no_file() {
    let tmp = TempDir::new("logfile-stdout");
    std::fs::write(tmp.0.join("in.fa"), NUC).unwrap();
    let words = [
        "-in",
        "in.fa",
        "-dbtype",
        "nucl",
        "-out",
        "p/d",
        "-title",
        "t",
        "-logfile",
        "/dev/stdout",
    ];
    let output = makeblastdb(&tmp.0, &words, closed_pipe());
    assert_eq!(output.status.code(), Some(6));
    assert_eq!(String::from_utf8_lossy(&output.stderr), FAILED_WRITE);
    assert!(names(&tmp.0.join("p")).is_empty());
}

// A reader that closes the pipe after the line "Maximum file size", while makeblastdb waits for its
// standard input: the next line ("Adding sequences from FASTA", after the input is read, the volume
// still open) meets the closed pipe. NCBI makeblastdb 2.17.0 is ended by SIGPIPE there, and its
// file streams lose what their buffers hold: the volume's files are empty (line RG item T8b,
// `remaining-gaps-20261112/T/t8b/part3`, nucleotide and protein, versions 4 and 5). LOSAT ends
// there with `BLAST failed to write output` and exit status 6 (「Q-RGT-PIPE=A」, 2026-12-04) and
// drops those bytes too (`writedb::ofstream::end_at_closed_pipe`).
// NCBI's ended process also leaves LMDB's lock files, which no destructor removes, and so does
// LOSAT's run (line RG item T8c). With one sequence the volume is not made before that line, and
// neither program leaves a file.
#[test]
fn a_reader_gone_before_the_sequences_leaves_the_volume_empty() {
    use std::io::{BufRead, Write};
    let two_proteins =
        format!("{PROT}>sp|P12346|BBB_HUMAN Beta protein\nMKTAYIAKQRQISFVKSHFSRQLEERLG\n");
    for (name, input, words, volume) in [
        (
            "late_nucl",
            NUC,
            &["-dbtype", "nucl"][..],
            Some(["d.00.nhr", "d.00.nin", "d.00.nsq"]),
        ),
        (
            "late_prot",
            two_proteins.as_str(),
            &["-dbtype", "prot", "-parse_seqids"],
            Some(["d.00.phr", "d.00.pin", "d.00.psq"]),
        ),
        (
            "late_one",
            PROT,
            &["-dbtype", "prot", "-parse_seqids"],
            None,
        ),
    ] {
        let dir = TempDir::new(name);
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        command.current_dir(&dir.0);
        empty_home(&mut command, &dir.0);
        command
            .arg("makeblastdb")
            .args(["-in", "-", "-out", "p/d", "-title", "t"])
            .args(words)
            .stdin(Stdio::piped())
            .stderr(Stdio::piped());
        for (variable, _) in std::env::vars_os() {
            let variable = variable.to_string_lossy().into_owned();
            if variable.starts_with("LOSAT_")
                || variable.starts_with("NCBI_CONFIG")
                || variable == "BLASTDB"
                || variable.starts_with("LMDB_")
            {
                command.env_remove(variable);
            }
        }
        let (reader, writer) = std::io::pipe().unwrap();
        // A writer of the test's own, to wait after it has dropped the reader until no child of
        // another thread holds a copy of it (`closed_pipe::until_no_reader`). The thread that waits
        // for the build takes it when the build ends, so that a build that ends before the line
        // ends the reading too.
        let probe = std::sync::Mutex::new(Some(writer.try_clone().unwrap()));
        command.stdout(writer);
        let mut child = command.spawn().expect("run losat makeblastdb");
        // The command holds a copy of the writer.
        drop(command);
        let mut stdin = child.stdin.take().unwrap();
        let output = std::thread::scope(|scope| {
            let build = scope.spawn(|| {
                let output = child.wait_with_output().unwrap();
                probe.lock().unwrap().take();
                output
            });
            let mut reader = std::io::BufReader::new(reader);
            let mut line = String::new();
            while !line.starts_with("Maximum file size") {
                line.clear();
                assert!(
                    reader.read_line(&mut line).unwrap() > 0,
                    "{name}: the log ended"
                );
            }
            drop(reader);
            let taken = probe.lock().unwrap().take();
            if let Some(probe) = taken {
                crate::closed_pipe::until_no_reader(&probe);
            }
            stdin.write_all(input.as_bytes()).unwrap();
            drop(stdin);
            build.join().unwrap()
        });
        assert_eq!(output.status.code(), Some(6), "{name}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            FAILED_WRITE,
            "{name}"
        );
        let p = dir.0.join("p");
        let Some(volume) = volume else {
            // The output directory, which the build makes before its first line, and nothing in it.
            assert_eq!(std::fs::read_dir(&p).unwrap().count(), 0, "{name}");
            continue;
        };
        for file in volume {
            assert_eq!(
                std::fs::metadata(p.join(file)).unwrap().len(),
                0,
                "{name}: {file}"
            );
        }
        // NCBI's files (`slow_max5`, `slow_max5p`): the volume's, LMDB's data files and their
        // lock files of 8192 bytes.
        let t = &volume[0][5..6];
        let mut left: Vec<String> = std::fs::read_dir(&p)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        left.sort();
        let mut want: Vec<String> = volume.iter().map(|file| file.to_string()).collect();
        for lmdb in ["db", "db-lock", "tf", "tf-lock"] {
            want.push(format!("d.{t}{lmdb}"));
        }
        assert_eq!(left, want, "{name}");
        for lock in ["db-lock", "tf-lock"] {
            let file = p.join(format!("d.{t}{lock}"));
            assert_eq!(std::fs::metadata(file).unwrap().len(), 8192, "{name}");
        }
    }
}

// Line RG item T8c round 4: `losat makeblastdb` without `-logfile` whose standard error is a pipe
// that its reader has closed before the start, the standard output (the log) kept, against NCBI
// makeblastdb 2.17.0 (the local official release, 2026-11-30; probe
// `remaining-gaps-20261112/T/t8c/r4`, `scripts/probe_r4.py` mode `n`, frozen by
// `scripts/freeze_r4.py`). NCBI's first post to `cerr` meets the closed pipe and SIGPIPE ends it
// (exit status 141 from the shell, no message) at whatever stage posts first: the configuration's
// messages, the reader's argument errors, the build's checks before and after the log's head, the
// maps of `-taxid_map` and `-mask_data`, the inputs' checks, the FASTA reader, the serializer's
// posts of a title (before the sequence before it is written: `ExtractBioseqDeflines` serializes
// the definition lines before `AddSequence` publishes the sequence before), the end's error and
// `~CBuildDatabase`'s messages. LOSAT ends there with exit status 6 (its text of a failed write
// meets the closed pipe: no message; 「Q-RGT-PIPE=A」, 2026-12-04, exit status 0 before), the files
// written before the post as NCBI's ended process leaves them and none after it
// (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10, version 1.41); an argument error keeps its exit
// status 1 (version 1.19).
//
// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6683-6697
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:469-497
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:158-161,1122-1156

/// What a row's run has beyond its words.
#[derive(Clone, Copy)]
enum Setting {
    Plain,
    /// A malformed `.ncbirc` (`NCBI_CONFIG_PATH`), `BLAST_USAGE_REPORT=false`.
    Ncbirc,
    /// A malformed `.ncbirc` with the usage report not turned off (LOSAT has none and reads the
    /// file once: exception 15).
    NcbircReport,
    /// The standard input is this input file.
    Stdin(&'static str),
}

/// One run of NCBI's.
struct Row {
    name: &'static str,
    words: &'static [&'static str],
    setting: Setting,
    /// NCBI's exit status (141 is SIGPIPE, which LOSAT gives as 6), except the argument errors
    /// whose status is LOSAT's 1 where NCBI's is 141 (version 1.19; `-taxid_map` and `-logfile`
    /// that are not accessible among them).
    status: i32,
    /// NCBI's standard output (the log) after its first lines up to `New DB title:  `
    /// (`LOG_HEAD`), its time and seconds masked; empty where NCBI wrote nothing.
    log: &'static str,
    /// The files NCBI left (name, size, FNV-1a 64): LMDB's by name and size (hash 0; on a host of
    /// other LMDB pages than Linux's, whole pages of the host's size, `lmdb_pages`), and a file
    /// that holds a date or the run's directory (`.nin`, `.njs`, `.naa`) by name only (0, 0).
    files: &'static [(&'static str, u64, u64)],
}

/// The first lines of a log, its time and directory masked.
const LOG_HEAD: &str =
    "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/d\nNew DB title:  ";

const FNV_START: u64 = 0xcbf2_9ce4_8422_2325;

fn fnv1a64(bytes: &[u8]) -> u64 {
    bytes.iter().fold(FNV_START, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// The probe's letters: `n` of `letters` from a linear congruential generator seeded by `seed`.
fn letters(n: usize, seed: u64, letters: &[u8]) -> Vec<u8> {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x = (x * 1_103_515_245 + 12_345) & 0x7fff_ffff;
            letters[(x >> 16) as usize % letters.len()]
        })
        .collect()
}

/// `letters` in lines of 60, each ended by a line feed.
fn fasta_lines(letters: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for line in letters.chunks(60) {
        out.extend_from_slice(line);
        out.push(b'\n');
    }
    out
}

/// The probe's inputs in `dir`: its FASTA files, maps and `-conffile`, and copies of fixtures.
fn write_inputs(dir: &Path) {
    const NA: &[u8] = b"ACGT";
    const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let record = |title: &[u8], letters: Vec<u8>| [title, b"\n", &fasta_lines(&letters)].concat();
    let mut files: Vec<(String, Vec<u8>)> = Vec::new();
    let mut put = |name: &str, bytes: Vec<u8>| files.push((name.to_string(), bytes));
    put(
        "n.fa",
        [
            record(b">gb|AB000001.1| seq one", letters(70, 1, NA)),
            record(b">gb|AB000002.1| seq two", letters(70, 2, NA)),
            b">lcl|s3 three\nACGTNNNNACGT\n".to_vec(),
        ]
        .concat(),
    );
    put(
        "p.fa",
        [
            record(b">sp|P12345|AAA_HUMAN Alpha protein", letters(70, 3, AA)),
            record(b">sp|P12346|BBB_HUMAN Beta", letters(19, 4, AA)),
        ]
        .concat(),
    );
    put(
        "badres.fa",
        b">r1 one\nAC1GT2ACGTJACGT\n>r2 two\nACGTACGT\n".to_vec(),
    );
    put(
        "badres_p.fa",
        b">q1 one\nMK1V2LAAG\n>q2 two\nMKVL\n".to_vec(),
    );
    put(
        "u1.fa",
        b">gb|AB000011.1| caf\xc3\xa9 one\nACGTACGTAC\n>gb|AB000012.1| two\nACGTTTGACC\n".to_vec(),
    );
    put(
        "ul.fa",
        b">gb|AB000021.1| one\nACGTACGTAC\n>gb|AB000022.1| caf\xc3\xa9 two\nACGTTTGACC\n".to_vec(),
    );
    let mut late_n: Vec<u8> = (1..=5u64)
        .flat_map(|i| {
            record(
                format!(">gb|AB0001{i:02}.1| s{i}").as_bytes(),
                letters(6400, 10 + i, NA),
            )
        })
        .collect();
    late_n.extend(record(
        b">gb|AB000106.1| caf\xc3\xa9 late",
        letters(4000, 16, NA),
    ));
    late_n.extend(record(b">gb|AB000107.1| after", letters(100, 17, NA)));
    put("u_late_n.fa", late_n);
    let mut late_p: Vec<u8> = (1..=4u64)
        .flat_map(|i| {
            record(
                format!(">sp|Q{i:05}|P{i} s{i}").as_bytes(),
                letters(2000, 20 + i, AA),
            )
        })
        .collect();
    late_p.extend(record(
        b">sp|Q00005|P5 caf\xc3\xa9 late",
        letters(1000, 25, AA),
    ));
    late_p.extend(record(b">sp|Q00006|P6 after", letters(50, 26, AA)));
    put("u_late_p.fa", late_p);
    put(
        "sw.fa",
        b">xyz|ABC|DEF one\nACGTACGTAC\n>gb|AB000031.1| two\nACGTACGTTT\n".to_vec(),
    );
    put(
        "dup.fa",
        b">s1\nACGTACGTAC\n>s1\nACGTACGTTT\n>s2\n\n>s3\nACGT\n".to_vec(),
    );
    let mut dup_late: Vec<u8> = (1..=5u64)
        .flat_map(|i| {
            record(
                format!(">gb|AB0002{i:02}.1| d{i}").as_bytes(),
                letters(6400, 30 + i, NA),
            )
        })
        .collect();
    dup_late.extend(record(b">gb|AB000201.1| again", letters(4000, 40, NA)));
    dup_late.extend(b">gb|AB000299.1| last\nACGT\n");
    put("dup_late.fa", dup_late);
    put("empty.fa", b">e1\n\n".to_vec());
    put("zero.fa", Vec::new());
    put("tax.map", b"AB000001.1 9606\nAB000002.1 10090\n".to_vec());
    put("badnum.map", b"AB000001.1 abc\n".to_vec());
    put("warn.map", b"xyz|ABC|DEF 9606\nAB000001.1 9606\n".to_vec());
    put("none.map", b"ZZ999999.1 9606\n".to_vec());
    put("bad.ini", b"[BLAST\ngarbage\n".to_vec());
    for (name, bytes) in files {
        std::fs::write(dir.join(name), bytes).unwrap();
    }
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    for (from, name) in [
        ("writedb_v5/d.txt", "d.txt"),
        ("writedb_v5/raw_n.fa", "raw_n.fa"),
        ("writedb_v5/raw_n.dust.asnb", "raw_n.dust.asnb"),
        ("writedb_v5/oid_pflag2.fa", "oid_pflag2.fa"),
        ("writedb_v5/raw_pig/e4.asn", "e4.asn"),
    ] {
        std::fs::copy(tests.join(from), dir.join(name)).unwrap();
    }
    for name in names(&tests.join("blastdbcmd/db")) {
        if name.starts_with("nm5.") || name.starts_with("n5.") {
            std::fs::copy(tests.join("blastdbcmd/db").join(&name), dir.join(&name)).unwrap();
        }
    }
}

/// The files under `at`, a directory in `dir`, with their paths relative to `dir`.
fn files_under(dir: &Path, at: &Path, out: &mut Vec<(String, PathBuf)>) {
    for name in names(at) {
        let path = at.join(&name);
        if path.is_dir() {
            files_under(dir, &path, out);
        } else {
            let relative = path
                .strip_prefix(dir)
                .unwrap()
                .to_string_lossy()
                .into_owned();
            out.push((relative, path));
        }
    }
}

#[test]
fn a_post_on_a_closed_standard_error_ends_the_build_where_ncbis_ends() {
    let mut failures = Vec::new();
    for row in ROWS {
        let tmp = TempDir::new(&format!("cerr-{}", row.name));
        let dir = &tmp.0;
        write_inputs(dir);
        let inputs = names(dir);
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        command
            .current_dir(dir)
            .arg("makeblastdb")
            .args(row.words)
            .env_clear()
            .env("PATH", "/usr/bin:/bin");
        empty_home(&mut command, dir);
        command
            .env("TZ", "UTC")
            .env("LC_ALL", "C")
            .env("NCBI_CONFIG_PATH", dir)
            .env("LOSAT_BLASTX_WORKER_LOG", "/dev/null")
            .stdout(Stdio::piped())
            .stderr(closed_pipe());
        // An instrumented build (cargo llvm-cov, the nightly coverage jobs) writes its profile where
        // this names it; without it the profile is a `default_*.profraw` in `dir`, a file the run
        // would seem to have made.
        if let Some(profile) = std::env::var_os("LLVM_PROFILE_FILE") {
            command.env("LLVM_PROFILE_FILE", profile);
        }
        if matches!(row.setting, Setting::Ncbirc | Setting::NcbircReport) {
            std::fs::write(
                dir.join(SYSTEM_WIDE_REGISTRY),
                "[BLAST]\nBLASTDB=db\ngarbage\n",
            )
            .unwrap();
        }
        if !matches!(row.setting, Setting::NcbircReport) {
            command.env("BLAST_USAGE_REPORT", "false");
        }
        match row.setting {
            Setting::Stdin(name) => command.stdin(std::fs::File::open(dir.join(name)).unwrap()),
            _ => command.stdin(Stdio::null()),
        };
        let output = command.output().expect("run losat makeblastdb");
        let label = row.name;
        let status = if row.status == 141 { 6 } else { row.status };
        if output.status.code() != Some(status) {
            failures.push(format!("{label}: exit status {:?}", output.status.code()));
        }
        let want = match row.log {
            "" => String::new(),
            log => format!("{LOG_HEAD}{log}"),
        };
        let log = masked(&String::from_utf8_lossy(&output.stdout), dir);
        if log != want {
            failures.push(format!("{label}: log {log:?}"));
        }
        let mut made = Vec::new();
        files_under(dir, dir, &mut made);
        made.retain(|(name, _)| !inputs.contains(name) && name != SYSTEM_WIDE_REGISTRY);
        made.sort();
        let names_made: Vec<&str> = made.iter().map(|(name, _)| name.as_str()).collect();
        let names_want: Vec<&str> = row.files.iter().map(|(name, _, _)| *name).collect();
        if names_made != names_want {
            failures.push(format!("{label}: files {names_made:?}"));
            continue;
        }
        for ((name, path), &(_, size, hash)) in made.iter().zip(row.files) {
            let bytes = std::fs::read(path).unwrap();
            if let Some(check) = lmdb_pages_check(name, size, &bytes) {
                if let Err(difference) = check {
                    failures.push(format!("{label}: {difference}"));
                }
                continue;
            }
            let (size, hash) = ncbi_file_on_this_host(MAC_FILES, label, name, path, (size, hash));
            let got = match (size, hash) {
                (0, 0) => (0, 0),
                (_, 0) => (bytes.len() as u64, 0),
                _ => (bytes.len() as u64, fnv1a64(&bytes)),
            };
            if got != (size, hash) {
                failures.push(format!("{label}: {name} {got:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The files of `ROWS` that NCBI's macOS build leaves otherwise than its Linux build
/// (`mac_file_buffer::ncbi_file_on_this_host`): 4,096 bytes written on a file of 4,096-byte
/// blocks, all of which NCBI's Linux build holds (below 8,191). `utf8_late_*`: NCBI ends
/// at the post of the late title (record 6, protein record 5), before `AddSequence` publishes the
/// record before it, so the volume's sequence file has its first byte (NUL) and records 1-4 (1,601
/// bytes each, 6,405 in all) or protein records 1-3 (2,001 bytes each, 6,004); the 4,096 bytes are
/// those of the `utf8_vol` rows' three volumes (one record each, after their NUL), and of
/// `utf8_vol_p`'s first volume (two records) with the third protein record's first 93 letters.
const MAC_FILES: &[MacFile] = &[
    ("utf8_late_n", "d.00.nsq", 6405, 4096, 0x3240_51d0_fcc6_901c),
    (
        "utf8_late_n_ps",
        "d.00.nsq",
        6405,
        4096,
        0x3240_51d0_fcc6_901c,
    ),
    ("utf8_late_p", "d.00.psq", 6004, 4096, 0xe8b7_6664_106f_e12e),
    (
        "utf8_late_p_v4",
        "d.00.psq",
        6004,
        4096,
        0xe8b7_6664_106f_e12e,
    ),
];

const ROWS: &[Row] = &[
    Row {
        name: "ncbirc_report",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::NcbircReport,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "ncbirc_load",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Ncbirc,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "conffile_missing",
        words: &["-conffile", "nope.ini", "-in", "n.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "conffile_bad",
        words: &["-conffile", "bad.ini", "-in", "n.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "arg_dbtype",
        words: &["-in", "n.fa", "-dbtype", "foo", "-out", "d"],
        setting: Setting::Plain,
        status: 1,
        log: "",
        files: &[],
    },
    Row {
        name: "arg_requires",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-taxid_map", "tax.map"],
        setting: Setting::Plain,
        status: 1,
        log: "",
        files: &[],
    },
    Row {
        name: "arg_unknown",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-bogus"],
        setting: Setting::Plain,
        status: 1,
        log: "",
        files: &[],
    },
    Row {
        name: "arg_maskid",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-mask_id", "x"],
        setting: Setting::Plain,
        status: 1,
        log: "",
        files: &[],
    },
    Row {
        name: "no_out_stdin",
        words: &["-in", "-", "-dbtype", "nucl"],
        setting: Setting::Stdin("n.fa"),
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "randomize_fasta",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-randomize"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "blastdb_same",
        words: &["-in", "nm5", "-input_type", "blastdb", "-dbtype", "nucl"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "blastdb_title_two",
        words: &["-in", "nm5 n5", "-input_type", "blastdb", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "title_dash",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-title", "-"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "logfile_bad",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-logfile", "nodir/x.log"],
        setting: Setting::Plain,
        status: 1,
        log: "",
        files: &[],
    },
    Row {
        name: "maxsz_big",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-max_file_sz", "5GB"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\n",
        files: &[],
    },
    Row {
        name: "maxsz_bad",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-max_file_sz", "abc"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\n",
        files: &[],
    },
    Row {
        name: "taxmap_missing",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-taxid_map", "nope.map"],
        setting: Setting::Plain,
        status: 1,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "taxmap_badnum",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-taxid_map", "badnum.map"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "taxmap_warn",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-taxid_map", "warn.map"],
        setting: Setting::Plain,
        status: 0,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n",
        files: &[("d.ndb", 32768, 0), ("d.nhr", 177, 0xa7d1_9f5f_24cd_058c), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nog", 44, 0x7d67_25ff_88da_b487), ("d.nos", 57, 0x93f5_547b_7950_7867), ("d.not", 44, 0x0dc4_0ade_e5f6_9177), ("d.nsq", 49, 0x57df_3606_c7eb_981d), ("d.ntf", 16384, 0), ("d.nto", 20, 0x9855_1cc1_c7f7_bb55)],
    },
    Row {
        name: "taxmap_none",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-taxid_map", "none.map"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n",
        files: &[("d.ndb", 32768, 0), ("d.nhr", 176, 0x8f6b_19a3_944f_c5a0), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nog", 44, 0x7d67_25ff_88da_b487), ("d.nos", 57, 0x93f5_547b_7950_7867), ("d.not", 44, 0x4f24_a59f_1f24_8446), ("d.nsq", 49, 0x57df_3606_c7eb_981d), ("d.ntf", 16384, 0), ("d.nto", 16, 0xb623_a479_d298_4da5)],
    },
    Row {
        name: "taxmap_ok",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-taxid_map", "tax.map"],
        setting: Setting::Plain,
        status: 0,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n",
        files: &[("d.ndb", 32768, 0), ("d.nhr", 178, 0x3af5_d795_3e6e_209c), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nog", 44, 0x7d67_25ff_88da_b487), ("d.nos", 57, 0x93f5_547b_7950_7867), ("d.not", 44, 0x561e_8666_ca08_fb40), ("d.nsq", 49, 0x57df_3606_c7eb_981d), ("d.ntf", 16384, 0), ("d.nto", 24, 0xef82_0926_f19c_b4f7)],
    },
    Row {
        name: "mask_missing",
        words: &["-in", "raw_n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-mask_data", "nope.asnb"],
        setting: Setting::Plain,
        status: 141,
        log: "raw_n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "mask_nomatch",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-mask_data", "raw_n.dust.asnb"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nMask file: raw_n.dust.asnb\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n",
        files: &[("d.ndb", 32768, 0), ("d.nhr", 176, 0x8f6b_19a3_944f_c5a0), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nog", 44, 0x7d67_25ff_88da_b487), ("d.nos", 57, 0x93f5_547b_7950_7867), ("d.not", 44, 0x4f24_a59f_1f24_8446), ("d.nsq", 49, 0x57df_3606_c7eb_981d), ("d.ntf", 16384, 0), ("d.nto", 16, 0xb623_a479_d298_4da5)],
    },
    Row {
        name: "mask_bad",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-mask_data", "d.txt"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "mask_ok",
        words: &["-in", "raw_n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-mask_data", "raw_n.dust.asnb"],
        setting: Setting::Plain,
        status: 0,
        log: "raw_n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nMask file: raw_n.dust.asnb\nAdding sequences from FASTA; added 5 sequences in <S> seconds.\n\n\n",
        files: &[("d.naa", 0, 0), ("d.nab", 80, 0xd702_3f20_fcbd_3356), ("d.nac", 80, 0x79d4_65e2_439f_c96c), ("d.ndb", 32768, 0), ("d.nhr", 345, 0x34aa_42fc_a370_0300), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nnd", 8, 0x9f08_edbe_40bf_267c), ("d.nni", 52, 0x06ad_d479_be00_3e72), ("d.nog", 52, 0xcacb_6e75_240d_9532), ("d.nos", 100, 0xb736_45c2_40c4_9987), ("d.not", 68, 0x91b2_0d91_d89a_2711), ("d.nsq", 148, 0x1ef6_651f_33dc_e8b1), ("d.ntf", 16384, 0), ("d.nto", 24, 0x1d0b_69bb_4de5_2ca4)],
    },
    Row {
        name: "in_missing",
        words: &["-in", "nope.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "nope.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "in_zero",
        words: &["-in", "zero.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "zero.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "in_notfasta",
        words: &["-in", "d.txt", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "d.txt\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "in_second_missing",
        words: &["-in", "n.fa nope.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa nope.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "in_second_notfasta",
        words: &["-in", "n.fa d.txt", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "n.fa d.txt\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "badtype",
        words: &["-in", "p.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "p.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "badres_n",
        words: &["-in", "badres.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "badres.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "badres_p",
        words: &["-in", "badres_p.fa", "-dbtype", "prot", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "badres_p.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "seqid_warn",
        words: &["-in", "sw.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "sw.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "acc_guide",
        words: &["-in", "oid_pflag2.fa", "-dbtype", "prot", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "oid_pflag2.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "acc_guide_oid",
        words: &["-in", "oid_pflag2.fa", "-dbtype", "prot", "-out", "d", "-parse_seqids", "-oid_masks", "1"],
        setting: Setting::Plain,
        status: 141,
        log: "oid_pflag2.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "empty",
        words: &["-in", "empty.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "empty.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "utf8_first",
        words: &["-in", "u1.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "u1.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "utf8_first_ps",
        words: &["-in", "u1.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "u1.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "utf8_first_v4",
        words: &["-in", "u1.fa", "-dbtype", "nucl", "-out", "d", "-blastdb_version", "4"],
        setting: Setting::Plain,
        status: 141,
        log: "u1.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "utf8_last",
        words: &["-in", "ul.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "ul.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "utf8_last_ps",
        words: &["-in", "ul.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "ul.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "utf8_late_n",
        words: &["-in", "u_late_n.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "u_late_n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[("d.00.nhr", 0, 0xcbf2_9ce4_8422_2325), ("d.00.nin", 0, 0xcbf2_9ce4_8422_2325), ("d.00.nsq", 0, 0xcbf2_9ce4_8422_2325), ("d.ndb", 8192, 0), ("d.ndb-lock", 8192, 0), ("d.ntf", 8192, 0), ("d.ntf-lock", 8192, 0)],
    },
    Row {
        name: "utf8_late_n_ps",
        words: &["-in", "u_late_n.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "u_late_n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[("d.00.nhr", 0, 0xcbf2_9ce4_8422_2325), ("d.00.nin", 0, 0xcbf2_9ce4_8422_2325), ("d.00.nsq", 0, 0xcbf2_9ce4_8422_2325), ("d.ndb", 8192, 0), ("d.ndb-lock", 8192, 0), ("d.ntf", 8192, 0), ("d.ntf-lock", 8192, 0)],
    },
    Row {
        name: "utf8_late_p",
        words: &["-in", "u_late_p.fa", "-dbtype", "prot", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "u_late_p.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[("d.00.phr", 0, 0xcbf2_9ce4_8422_2325), ("d.00.pin", 0, 0xcbf2_9ce4_8422_2325), ("d.00.psq", 0, 0xcbf2_9ce4_8422_2325), ("d.pdb", 8192, 0), ("d.pdb-lock", 8192, 0), ("d.ptf", 8192, 0), ("d.ptf-lock", 8192, 0)],
    },
    Row {
        name: "utf8_late_p_v4",
        words: &["-in", "u_late_p.fa", "-dbtype", "prot", "-out", "d", "-blastdb_version", "4"],
        setting: Setting::Plain,
        status: 141,
        log: "u_late_p.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[("d.00.phr", 0, 0xcbf2_9ce4_8422_2325), ("d.00.pin", 0, 0xcbf2_9ce4_8422_2325), ("d.00.psq", 0, 0xcbf2_9ce4_8422_2325)],
    },
    Row {
        name: "utf8_vol",
        words: &["-in", "u_late_n.fa", "-dbtype", "nucl", "-out", "d", "-max_file_sz", "3000"],
        setting: Setting::Plain,
        status: 141,
        log: "u_late_n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 0B\n",
        files: &[("d.00.nhr", 80, 0x1bc2_1905_24ca_a6ea), ("d.00.nin", 0, 0), ("d.00.nsq", 1602, 0xe0d4_8cad_b3d7_05fc), ("d.01.nhr", 80, 0x27b2_951e_8c39_c5c2), ("d.01.nin", 0, 0), ("d.01.nsq", 1602, 0x9a42_5d74_346b_5646), ("d.02.nhr", 80, 0xf6d1_1f8b_d08e_01de), ("d.02.nin", 0, 0), ("d.02.nsq", 1602, 0x4441_a246_9538_9fb3), ("d.03.nhr", 0, 0xcbf2_9ce4_8422_2325), ("d.03.nin", 0, 0xcbf2_9ce4_8422_2325), ("d.03.nsq", 0, 0xcbf2_9ce4_8422_2325), ("d.ndb", 8192, 0), ("d.ndb-lock", 8192, 0), ("d.ntf", 8192, 0), ("d.ntf-lock", 8192, 0)],
    },
    Row {
        name: "utf8_vol_p",
        words: &["-in", "u_late_p.fa", "-dbtype", "prot", "-out", "d", "-max_file_sz", "5000"],
        setting: Setting::Plain,
        status: 141,
        log: "u_late_p.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 0B\n",
        files: &[("d.00.phr", 156, 0xa107_e3f8_bb2e_854d), ("d.00.pin", 0, 0), ("d.00.psq", 4003, 0x4b30_7d84_600b_2444), ("d.01.phr", 0, 0xcbf2_9ce4_8422_2325), ("d.01.pin", 0, 0xcbf2_9ce4_8422_2325), ("d.01.psq", 0, 0xcbf2_9ce4_8422_2325), ("d.pdb", 8192, 0), ("d.pdb-lock", 8192, 0), ("d.ptf", 8192, 0), ("d.ptf-lock", 8192, 0)],
    },
    Row {
        name: "dup",
        words: &["-in", "dup.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "dup.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring sequence 'lcl|s2' as it has no sequence data\n\n\n",
        files: &[("d.nos", 19, 0x233a_a201_1feb_37ef), ("d.not", 20, 0x019c_c2bb_67e1_c915), ("d.ntf", 16384, 0), ("d.nto", 8, 0x89cd_3129_1d2a_efa4)],
    },
    Row {
        name: "dup_v4",
        words: &["-in", "dup.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids", "-blastdb_version", "4"],
        setting: Setting::Plain,
        status: 141,
        log: "dup.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nIgnoring sequence 'lcl|s2' as it has no sequence data\n\n\n",
        files: &[],
    },
    Row {
        name: "dup_late",
        words: &["-in", "dup_late.fa", "-dbtype", "nucl", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "dup_late.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n\n\n",
        files: &[("d.nos", 103, 0x06c7_4cfd_acf5_535c), ("d.not", 68, 0x91b2_0d91_d89a_2711), ("d.ntf", 16384, 0), ("d.nto", 24, 0x1d0b_69bb_4de5_2ca4)],
    },
    Row {
        name: "blastdb_missing",
        words: &["-in", "nodb", "-input_type", "blastdb", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "",
        files: &[],
    },
    Row {
        name: "blastdb_one_missing",
        words: &["-in", "nm5 nodb", "-input_type", "blastdb", "-dbtype", "nucl", "-out", "d", "-title", "t"],
        setting: Setting::Plain,
        status: 141,
        log: "t\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "blastdb_mask_nomatch",
        words: &["-in", "nm5", "-input_type", "blastdb", "-dbtype", "nucl", "-out", "d", "-mask_data", "raw_n.dust.asnb"],
        setting: Setting::Plain,
        status: 141,
        log: "masked_nucl\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nMask file: raw_n.dust.asnb\nKeep Leaf Taxids: T\nAdding sequences from raw db source; added 4 sequences in <S> seconds.\n\n\n",
        files: &[("d.naa", 0, 0), ("d.nab", 140, 0x88f7_10d3_bac1_ce10), ("d.nac", 140, 0x5b53_01d8_e4a4_670c), ("d.ndb", 32768, 0), ("d.nhr", 268, 0xf79f_8f34_d5c5_3571), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nog", 48, 0xbb00_fe3f_8ae5_cbd2), ("d.nos", 81, 0x1679_781a_7593_8a0a), ("d.not", 56, 0xaa24_660a_bb56_9f85), ("d.nsq", 378, 0x66c3_a3ca_25d2_2cff), ("d.ntf", 16384, 0), ("d.nto", 20, 0x0e8a_69dd_f947_c4f1)],
    },
    Row {
        name: "blastdb_taxmap_none",
        words: &["-in", "nm5", "-input_type", "blastdb", "-dbtype", "nucl", "-out", "d", "-taxid_map", "none.map", "-parse_seqids"],
        setting: Setting::Plain,
        status: 141,
        log: "masked_nucl\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nKeep Leaf Taxids: T\nAdding sequences from raw db source; added 4 sequences in <S> seconds.\n\n\n",
        files: &[("d.naa", 0, 0), ("d.nab", 140, 0x9dd5_16a6_0ecd_c09e), ("d.nac", 140, 0x8eb5_8f7e_ccaf_44aa), ("d.ndb", 32768, 0), ("d.nhr", 268, 0xf79f_8f34_d5c5_3571), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.nog", 48, 0xbb00_fe3f_8ae5_cbd2), ("d.nos", 81, 0x1679_781a_7593_8a0a), ("d.not", 56, 0xaa24_660a_bb56_9f85), ("d.nsq", 378, 0x66c3_a3ca_25d2_2cff), ("d.ntf", 16384, 0), ("d.nto", 20, 0x0e8a_69dd_f947_c4f1)],
    },
    Row {
        name: "asn_garbage",
        words: &["-in", "d.txt", "-input_type", "asn1_txt", "-dbtype", "prot", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "d.txt\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "asn_wrongtype",
        words: &["-in", "e4.asn", "-input_type", "asn1_txt", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "e4.asn\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "asn_zero",
        words: &["-in", "zero.fa", "-input_type", "asn1_txt", "-dbtype", "prot", "-out", "d"],
        setting: Setting::Plain,
        status: 141,
        log: "zero.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n",
        files: &[],
    },
    Row {
        name: "ok_n",
        words: &["-in", "n.fa", "-dbtype", "nucl", "-out", "d"],
        setting: Setting::Plain,
        status: 0,
        log: "n.fa\nSequence type: Nucleotide\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n",
        files: &[("d.ndb", 20480, 0), ("d.nhr", 245, 0xd018_6772_2a17_f099), ("d.nin", 0, 0), ("d.njs", 0, 0), ("d.not", 44, 0x4f24_a59f_1f24_8446), ("d.nsq", 49, 0x57df_3606_c7eb_981d), ("d.ntf", 16384, 0), ("d.nto", 16, 0xb623_a479_d298_4da5)],
    },
    Row {
        name: "ok_p_ps",
        words: &["-in", "p.fa", "-dbtype", "prot", "-out", "d", "-parse_seqids"],
        setting: Setting::Plain,
        status: 0,
        log: "p.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n",
        files: &[("d.pdb", 32768, 0), ("d.phr", 173, 0x6846_07ca_3364_7c7d), ("d.pin", 0, 0), ("d.pjs", 0, 0), ("d.pog", 40, 0x756c_4ac6_c699_b128), ("d.pos", 38, 0x1d97_f1de_3a57_e099), ("d.pot", 32, 0x528f_a179_afe3_5bc4), ("d.psq", 92, 0x4e3f_8010_8ca4_954d), ("d.ptf", 16384, 0), ("d.pto", 12, 0x9ef4_0c12_7c77_1966)],
    },
    Row {
        name: "asn_ok",
        words: &["-in", "e4.asn", "-input_type", "asn1_txt", "-dbtype", "prot", "-out", "d"],
        setting: Setting::Plain,
        status: 0,
        log: "e4.asn\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 1 sequences in <S> seconds.\n\n\n",
        files: &[("d.pdb", 32768, 0), ("d.phr", 119, 0xa720_632b_8ab4_b354), ("d.pin", 0, 0), ("d.pjs", 0, 0), ("d.pog", 36, 0x4501_919c_e010_9275), ("d.pos", 22, 0xb01f_2af2_e4a2_c8d1), ("d.pot", 24, 0x4f55_9dd4_d3c6_b945), ("d.psq", 8, 0xd6ee_f5bc_5a48_95ce), ("d.ptf", 16384, 0), ("d.pto", 16, 0x581c_d0fa_58d9_9645)],
    },
];

/// A refusal of LOSAT's own is followed by no message of `~CBuildDatabase` (line RG item T8c
/// round 6, review 4's N1): a version 5 database with `-parse_seqids` whose GI-only sequence lies
/// between sequences with other ids, with a `-taxid_map` that matches none of them (probe p2).
/// NCBI's makeblastdb 2.17.0 (the official Linux x64 release, 2026-11-30) aborts in the
/// destructor of its LMDB writer ("Input id list not in ascending oid order", SIGABRT, exit
/// status 134) and never reaches `~CBuildDatabase`, whose message about the taxids
/// ("No sequences matched any of the taxids provided.") does not come; with its standard error a
/// closed pipe, SIGPIPE ends it at the abort's message. LOSAT refuses the database (exit status
/// 1, no file of the build) and writes nothing after its refusal, with its standard error open or
/// a closed pipe (`writedb::makeblastdb::destructor_messages`, `is_losat_error`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1204-1213,
/// c++/src/objtools/blast/seqdb_writer/writedb_lmdb.cpp:383-392.
#[test]
fn a_refusal_of_losats_own_is_followed_by_no_message_of_the_destructor() {
    let tmp = TempDir::new("own-end");
    let dir = &tmp.0;
    // Test proteins (the input of NCBI's run above): the first residues of E. coli AsnA (RefSeq
    // NP_418200.1) and two short stretches of other test inputs.
    std::fs::write(
        dir.join("in.fa"),
        ">ref|NP_000001.1| a\nMKTAYIAKQRQISFVKSHFSRQ\n>gi|5 b\nMKVLAAGIVGLLLAAQPAMA\n\
         >ref|NP_000003.1| c\nMSTNPKPQRKTKRNTNRRPQ\n",
    )
    .unwrap();
    std::fs::write(dir.join("tax.map"), "XP_999999.1 9606\n").unwrap();
    let words = [
        "-in",
        "in.fa",
        "-dbtype",
        "prot",
        "-parse_seqids",
        "-blastdb_version",
        "5",
        "-taxid_map",
        "tax.map",
        "-out",
        "o/d",
    ];
    let log = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/o/d\nNew DB title:  \
               in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\n\
               Adding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n";
    let output = makeblastdb(dir, &words, Stdio::piped());
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        "LOSAT database creation error: Input id list not in ascending oid order: the sequence \
         gi|5 (OID 1) has only GI ids and lies between sequences with other ids, which \
         makeblastdb 2.17.0 cannot write into the .pos file of a version 5 database (it \
         aborts); LOSAT refuses the database (-blastdb_version 4 writes it)\n"
    );
    assert_eq!(masked(&String::from_utf8_lossy(&output.stdout), dir), log);
    assert!(names(&dir.join("o")).is_empty());
    std::fs::remove_dir_all(dir.join("o")).unwrap();
    let closed = makeblastdb_with(dir, &words, Stdio::piped(), closed_pipe());
    assert_eq!(closed.status.code(), Some(1), "standard error closed");
    assert_eq!(masked(&String::from_utf8_lossy(&closed.stdout), dir), log);
    assert!(names(&dir.join("o")).is_empty(), "standard error closed");
}
