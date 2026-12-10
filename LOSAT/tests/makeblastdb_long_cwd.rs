//! `losat makeblastdb -out db` in a working directory of 4095 bytes, which NCBI's `CDir::GetCwd`
//! does not read (`getcwd` with a buffer of 4095 bytes): against the bytes of makeblastdb 2.17.0
//! (the official Linux x64 release; probe of 2026-12-10, line RL4's C6, in working directories of
//! 4095 and of 4300 bytes, the same bytes). `CreateAbsolutePath` leaves the name relative, so the
//! log names `db` and the index file the LMDB file `db.pdb`; the database is built in the working
//! directory, and the search path that opens it for its metadata has no working directory
//! (`[::]`), so makeblastdb ends with that database error and exit status 2, without the
//! metadata file.
//!
//! NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:664-710 (`CreateAbsolutePath`),
//! :3708-3716 (`GetCwd`), c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1103,
//! c++/src/app/blastdb/makeblastdb.cpp:1296-1300.
#![cfg(target_os = "linux")]

use std::path::PathBuf;
use std::process::Command;

/// The log on the standard output, the time and the seconds masked.
const STDOUT: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n";

/// The standard error stream, in LOSAT's words (`tests/losat_wording.py map-output`).
const STDERR: &str = "LOSAT database error: No alias or index file found for protein database [db] in search path [::]. Please verify the spelling of the BLAST database and its molecule type.\n";

/// A directory of its own, removed when the value is dropped.
struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// `text` with the time of the log head and the seconds of "Adding sequences" masked.
fn masked(text: &str) -> String {
    let mut out = String::new();
    for line in text.split_inclusive('\n') {
        if line.starts_with("Building a new DB, current time: ") {
            out.push_str("Building a new DB, current time: <T>\n");
        } else if let (Some(at), Some(end)) = (line.find(" sequences in "), line.rfind(" seconds."))
        {
            out.push_str(&line[..at + " sequences in ".len()]);
            out.push_str("<S>");
            out.push_str(&line[end..]);
        } else {
            out.push_str(line);
        }
    }
    out
}

#[test]
fn a_working_directory_ncbi_does_not_read_leaves_the_name_relative() {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let base = TempDir(std::env::temp_dir().join(format!(
        "losat-mkdb-long-cwd-{}-{nanos}",
        std::process::id()
    )));
    // Folders of up to 200 bytes until the path has 4095 bytes.
    let mut deep = base.0.clone();
    loop {
        let left = 4095 - deep.as_os_str().len() - 1;
        let take = if left > 200 && left - 200 < 2 {
            198
        } else {
            left.min(200)
        };
        deep.push("d".repeat(take));
        if take == left {
            break;
        }
    }
    assert_eq!(deep.as_os_str().len(), 4095);
    // A path of the folder joined with a file's name is too long for the system: the folder
    // is made with the input at a short path, renamed into place, and renamed back to be read.
    std::fs::create_dir_all(deep.parent().unwrap()).unwrap();
    let short = base.0.join("run");
    std::fs::create_dir(&short).unwrap();
    std::fs::write(
        short.join("in.fa"),
        ">seq1 first\nMKVLAAGIVGLLLAAPAQA\n>seq2 second\nMKKLLPTAAAGLLLLAAQPAMA\n",
    )
    .unwrap();
    std::fs::rename(&short, &deep).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    command.current_dir(&deep).args([
        "makeblastdb",
        "-in",
        "in.fa",
        "-dbtype",
        "prot",
        "-out",
        "db",
    ]);
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    command
        .env_remove("BLASTDB")
        .env_remove("NCBI")
        .env("HOME", &base.0);
    let output = command.output().expect("run losat makeblastdb");
    assert_eq!(
        (
            output.status.code(),
            masked(&String::from_utf8_lossy(&output.stdout)),
            String::from_utf8_lossy(&output.stderr).into_owned()
        ),
        (Some(2), STDOUT.to_string(), STDERR.to_string())
    );
    std::fs::rename(&deep, &short).unwrap();
    let mut files: Vec<String> = std::fs::read_dir(&short)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with("db."))
        .collect();
    files.sort();
    assert_eq!(
        files,
        ["db.pdb", "db.phr", "db.pin", "db.pot", "db.psq", "db.ptf", "db.pto"]
    );
    let index = std::fs::read(short.join("db.pin")).unwrap();
    assert!(
        index.starts_with(b"\0\0\0\x05\0\0\0\x01\0\0\0\0\0\0\0\x05in.fa\0\0\0\x06db.pdb"),
        "{index:?}"
    );
}
