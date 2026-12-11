//! `losat makeblastdb -out db` in a working directory of 4095 bytes, which NCBI's `CDir::GetCwd`
//! does not read (`getcwd` with a buffer of 4095 bytes): against the bytes of makeblastdb 2.17.0
//! (the official Linux x64 release; probe of 2026-12-10, line RL4's C6, in working directories of
//! 4095 and of 4300 bytes, the same bytes). `CreateAbsolutePath` leaves the name relative, so the
//! log names `db` and the index file the LMDB file `db.pdb`; the database is built in the working
//! directory, and the search path that opens it for its metadata has no working directory
//! (`[::]`), so makeblastdb ends with that database error and exit status 2, without the
//! metadata file; a name from the root is kept, and that search path does not find it either,
//! while one that has the folder of `BLASTDB` does (exit status 0).
//! With `BLASTDB` naming a folder that holds an old database of the name, the
//! removal before the build (`DeleteBlastDb` -> `CSeqDB::FindVolumePaths`, along the search path
//! of the working directory, `BLASTDB` and the registry) finds that database there and removes it,
//! and the search path in the message names the folder (`[:<folder>:]`).
//!
//! NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:664-710 (`CreateAbsolutePath`),
//! :3708-3716 (`GetCwd`), c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1103,
//! c++/src/app/blastdb/makeblastdb.cpp:1296-1300, c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
//! (`DeleteBlastDb`), c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:101-104
//! (`GenerateSearchPath`).
#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::empty_home;

/// The log on the standard output, the time and the seconds masked.
const STDOUT: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n";

/// [`STDOUT`] of the build that removed an old database of its name.
const STDOUT_DELETED: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   db\nNew DB title:  in.fa\nSequence type: Protein\nDeleted existing Protein BLAST database named db\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n";

/// The input of every run.
const FASTA: &str = ">seq1 first\nMKVLAAGIVGLLLAAPAQA\n>seq2 second\nMKKLLPTAAAGLLLLAAQPAMA\n";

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

/// The names of the files of `dir` that start with `db.`, in order.
fn db_files(dir: &Path) -> Vec<String> {
    let mut files: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with("db."))
        .collect();
    files.sort();
    files
}

/// A command of `losat` without LOSAT's variables, `BLASTDB` and `NCBI`, its home `home`.
fn losat(home: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    command.env_remove("BLASTDB").env_remove("NCBI");
    empty_home(&mut command, home);
    command
}

/// A folder of its own below the system's temporary folder, its links resolved: the length of
/// the working directory made in it is the one `getcwd` gives.
fn temp_base(tag: &str) -> TempDir {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let temp = std::fs::canonicalize(std::env::temp_dir()).unwrap();
    let base = TempDir(temp.join(format!("losat-mkdb-{tag}-{}-{nanos}", std::process::id())));
    std::fs::create_dir(&base.0).unwrap();
    base
}

/// Runs `losat makeblastdb` with `args` in a working directory of 4095 bytes below `base` that
/// holds `in.fa` (`FASTA`), `BLASTDB` set to `blastdb` when given: the exit status, the standard
/// output masked, the standard error, and the folder (at a short path, below `base`) that was
/// the working directory.
fn run_in_long_cwd(
    base: &Path,
    args: &[&str],
    blastdb: Option<&Path>,
) -> (Option<i32>, String, String, PathBuf) {
    // Folders of up to 200 bytes until the path has 4095 bytes.
    let mut deep = base.to_path_buf();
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
    let short = base.join("run");
    std::fs::create_dir(&short).unwrap();
    std::fs::write(short.join("in.fa"), FASTA).unwrap();
    std::fs::rename(&short, &deep).unwrap();
    let mut command = losat(base);
    command.current_dir(&deep).arg("makeblastdb").args(args);
    if let Some(blastdb) = blastdb {
        command.env("BLASTDB", blastdb);
    }
    let output = command.output().expect("run losat makeblastdb");
    std::fs::rename(&deep, &short).unwrap();
    (
        output.status.code(),
        masked(&String::from_utf8_lossy(&output.stdout)),
        String::from_utf8_lossy(&output.stderr).into_owned(),
        short,
    )
}

#[test]
fn a_working_directory_ncbi_does_not_read_leaves_the_name_relative() {
    let base = temp_base("long-cwd");
    let (status, stdout, stderr, run) = run_in_long_cwd(
        &base.0,
        &["-in", "in.fa", "-dbtype", "prot", "-out", "db"],
        None,
    );
    assert_eq!(
        (status, stdout, stderr),
        (Some(2), STDOUT.to_string(), STDERR.to_string())
    );
    assert_eq!(
        db_files(&run),
        ["db.pdb", "db.phr", "db.pin", "db.pot", "db.psq", "db.ptf", "db.pto"]
    );
    let index = std::fs::read(run.join("db.pin")).unwrap();
    assert!(
        index.starts_with(b"\0\0\0\x05\0\0\0\x01\0\0\0\0\0\0\0\x05in.fa\0\0\0\x06db.pdb"),
        "{index:?}"
    );
}

/// The probe's case `absout` (2026-12-10, RL4 s46 review 1): `-out <folder>/db`, a name from the
/// root, in a working directory of 4095 bytes. `CreateAbsolutePath` keeps the name and the
/// database is built in the folder, but the search path without a directory (`[::]`) finds no
/// name, one from the root included (`SeqDB_CombinePath` gives such a name itself in each
/// directory, and there is none): the database error of that name, exit status 2, no metadata
/// file.
#[test]
fn a_name_from_the_root_is_not_found_in_a_search_path_without_a_directory() {
    let base = temp_base("long-cwd-root");
    let folder = base.0.join("abs");
    std::fs::create_dir(&folder).unwrap();
    let name = folder.join("db");
    let name = name.to_str().unwrap();
    let (status, stdout, stderr, _run) = run_in_long_cwd(
        &base.0,
        &["-in", "in.fa", "-dbtype", "prot", "-out", name],
        None,
    );
    let message = format!(
        "LOSAT database error: No alias or index file found for protein database [{name}] in \
         search path [::]. Please verify the spelling of the BLAST database and its molecule type.\n"
    );
    assert_eq!(
        (status, stdout, stderr),
        (
            Some(2),
            STDOUT.replace("New DB name:   db\n", &format!("New DB name:   {name}\n")),
            message
        )
    );
    assert_eq!(
        db_files(&folder),
        ["db.pdb", "db.phr", "db.pin", "db.pot", "db.psq", "db.ptf", "db.pto"]
    );
}

/// The probe's case `absbdb` (2026-12-10, RL4 s50b): the case `absout` with `BLASTDB` naming a
/// folder. The search path has that folder (`[:<folder>:]`), in which `SeqDB_CombinePath` gives
/// the name from the root itself (seqdbcommon.cpp:140-181), so makeblastdb 2.17.0 finds the
/// database, writes its metadata file and ends with exit status 0, nothing on the standard error.
#[test]
fn a_name_from_the_root_is_found_in_the_folder_of_blastdb() {
    let base = temp_base("long-cwd-root-blastdb");
    let folder = base.0.join("abs");
    let blastdb = base.0.join("b");
    for dir in [&folder, &blastdb] {
        std::fs::create_dir(dir).unwrap();
    }
    let name = folder.join("db");
    let name = name.to_str().unwrap();
    let (status, stdout, stderr, _run) = run_in_long_cwd(
        &base.0,
        &["-in", "in.fa", "-dbtype", "prot", "-out", name],
        Some(&blastdb),
    );
    assert_eq!(
        (status, stdout, stderr),
        (
            Some(0),
            STDOUT.replace("New DB name:   db\n", &format!("New DB name:   {name}\n")),
            String::new()
        )
    );
    assert_eq!(
        db_files(&folder),
        ["db.pdb", "db.phr", "db.pin", "db.pjs", "db.pot", "db.psq", "db.ptf", "db.pto"]
    );
}

/// The probe's case `blastdb` (2026-12-10, RL4 s46 review 1): makeblastdb 2.17.0 with `BLASTDB`
/// naming a folder that holds a version 4 database `db` (`db.phr db.pin db.pjs db.psq`) and
/// `-out db -blastdb_version 4` in a working directory of 4095 bytes removes the folder's
/// database, logs its removal, builds `db` in the working directory and ends with the database
/// error whose search path names the folder, exit status 2: the folder holds no file of `db`
/// after the run.
#[test]
fn a_relative_name_removes_the_database_blastdb_finds() {
    let base = temp_base("long-cwd-blastdb");
    let blastdb = base.0.join("b");
    std::fs::create_dir(&blastdb).unwrap();
    std::fs::write(blastdb.join("in.fa"), FASTA).unwrap();
    let old = losat(&base.0)
        .current_dir(&blastdb)
        .args(["makeblastdb", "-in", "in.fa", "-dbtype", "prot"])
        .args(["-blastdb_version", "4", "-out", "db", "-title", "old"])
        .output()
        .expect("run losat makeblastdb");
    assert_eq!(old.status.code(), Some(0), "{old:?}");
    assert_eq!(db_files(&blastdb), ["db.phr", "db.pin", "db.pjs", "db.psq"]);
    let (status, stdout, stderr, run) = run_in_long_cwd(
        &base.0,
        &[
            "-in",
            "in.fa",
            "-dbtype",
            "prot",
            "-blastdb_version",
            "4",
            "-out",
            "db",
        ],
        Some(&blastdb),
    );
    let message = format!(
        "LOSAT database error: No alias or index file found for protein database [db] in search \
         path [:{}:]. Please verify the spelling of the BLAST database and its molecule type.\n",
        blastdb.display()
    );
    assert_eq!(
        (status, stdout, stderr),
        (Some(2), STDOUT_DELETED.to_string(), message)
    );
    assert_eq!(db_files(&run), ["db.phr", "db.pin", "db.psq"]);
    assert_eq!(db_files(&blastdb), Vec::<String>::new());
}
