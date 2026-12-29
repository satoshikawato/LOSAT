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
//! With a `BLASTDB` of `.` that search path has `.`, through which makeblastdb 2.17.0 finds the
//! new database (`./db.pin`); it then looks for its volume as `/db.pin`, on the working directory
//! that it cannot read, and ends with "BLAST Database error: Error: File (/db.pin) not found." and
//! exit status 2, without the metadata file, after a fresh build and over an old database alike
//! (probe of 2026-12-24, line WQA-LOG item D41OA-B4-LONG2). LOSAT ends with exit status 0 and
//! writes the metadata file (PD-LOSAT-NCBI-DEFECTS exception #2199, Q-DELDB-LONG2=A).
//! makeprofiledb's removal looks for its name along the same search path. Of a database of a
//! relative name that it finds beyond the output's folder it keeps the files outside that folder,
//! which are then absent to the run's later look-ups of the name, where NCBI removes them
//! (PD-LOSAT-NCBI-DEFECTS exception #2082). A database that the removal of makeprofiledb or of
//! makeblastdb finds in the output's own folder, as through a `BLASTDB` of `.`, it removes whole,
//! with NCBI's message. NCBI looks for the volumes that the old alias file names through the
//! working directory that it cannot read (as `/db.01.pin`) and leaves those that the new build
//! does not write over, which LOSAT removes too (PD-LOSAT-NCBI-DEFECTS exception #2199-2,
//! Q-DELDB-LONG=A and Q-DELDB-LONG1=A): the tests of `BLASTDB=.` over an old database. The same
//! holds of an old database of one volume, whose `-parse_seqids` ID index files NCBI leaves; of
//! one of version 4 it removes nothing, so it writes no line (Q-DELDB-LONG3=A). A
//! `[BLAST] BLASTDB` of `.` from `~/.ncbirc` or `NCBI_CONFIG__BLAST__BLASTDB` puts `.` on the
//! search path too, so the same departures follow (Q-DELDB-LONGCFG=A), and they are the same for
//! makeprofiledb's databases, nucleotide databases and the `-hash_index` files
//! (Q-DELDB-LONG3B=A), and for one volume built again as several (Q-DELDB-LONG4=A). With a
//! `BLASTDB` folder that holds the database before the `.`, the end of some builds differs: the
//! exit status and the metadata file, or the message (Q-DELDB-LONG4=A). These tests pin LOSAT's
//! behaviour of today (no fail-before); each names NCBI's different result.
//!
//! Where `BLASTDB` names another folder that holds a database of the name, NCBI takes the working
//! directory's volume of a name without a path separator, and of each volume that an alias file
//! names, before the one found (as `/db.pin` on the working directory that it cannot read): its
//! removal leaves the other folder's volume, and its open of the new database does not take the
//! other folder's for it. LOSAT does the same (probe of 2026-12-27, line WQA-LOG items L3-O1 and
//! L3-O2), also for the volumes of a name from the root, as does makeprofiledb in a working
//! directory `a:b`, which the look-up does not reach.
//!
//! NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:664-710 (`CreateAbsolutePath`),
//! :3708-3716 (`GetCwd`), c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1103,
//! c++/src/app/blastdb/makeblastdb.cpp:1296-1300, c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
//! (`DeleteBlastDb`), c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
//! (`GenerateSearchPath`), c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259,831-859
//! (the working directory's volume first), c++/src/app/blastdb/makeblastdb.cpp:1300-1310 (the
//! metadata file after the open), c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:122-128 (`File (...) not found.`).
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

/// A command of `losat` without LOSAT's variables, `BLASTDB`, `NCBI`, the `NCBI_DONT_USE` and the
/// `NCBI_CONFIG` variables, its home `home`.
fn losat(home: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_CONFIG") {
            command.env_remove(name);
        }
    }
    for name in [
        "BLASTDB",
        "NCBI",
        "NCBI_DONT_USE_NCBIRC",
        "NCBI_DONT_USE_LOCAL_CONFIG",
    ] {
        command.env_remove(name);
    }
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

/// The input of makeblastdb's runs: `in.fa` with the bytes of [`FASTA`].
const FASTA_INPUT: &[(&str, &[u8])] = &[("in.fa", FASTA.as_bytes())];

/// Runs `losat <program>` with `args` in a working directory of 4095 bytes below `base` that
/// holds the files `inputs` (name, bytes), `BLASTDB` set to `blastdb` when given: the exit
/// status, the standard output masked, the standard error, and the folder (at a short path, below
/// `base`) that was the working directory.
fn run_in_long_cwd(
    base: &Path,
    program: &str,
    inputs: &[(&str, &[u8])],
    args: &[&str],
    blastdb: Option<&Path>,
) -> (Option<i32>, String, String, PathBuf) {
    run_in_long_cwd_with(base, program, inputs, args, |command, _| {
        if let Some(blastdb) = blastdb {
            command.env("BLASTDB", blastdb);
        }
    })
}

/// [`run_in_long_cwd`] whose command `configure` sets up, given the working directory of 4095
/// bytes.
fn run_in_long_cwd_with(
    base: &Path,
    program: &str,
    inputs: &[(&str, &[u8])],
    args: &[&str],
    configure: impl FnOnce(&mut Command, &Path),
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
    for (name, bytes) in inputs {
        std::fs::write(short.join(name), bytes).unwrap();
    }
    std::fs::rename(&short, &deep).unwrap();
    let mut command = losat(base);
    command.current_dir(&deep).arg(program).args(args);
    configure(&mut command, &deep);
    let output = command.output().expect("run losat");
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
        "makeblastdb",
        FASTA_INPUT,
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
        "makeblastdb",
        FASTA_INPUT,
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
        "makeblastdb",
        FASTA_INPUT,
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
        "makeblastdb",
        FASTA_INPUT,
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

/// The files of the version 4 profile database `db` that makeprofiledb 2.17.0 builds of the
/// profile `pc.smp` (probe of 2026-12-13, line WQA-LOG item D41-OA).
const PROFILE_V4: [&str; 9] = [
    "db.aux", "db.freq", "db.loo", "db.phr", "db.pin", "db.psd", "db.psi", "db.psq", "db.rps",
];

/// The files of the version 5 profile database `db` that makeprofiledb builds of `pc.smp`.
const PROFILE_V5: [&str; 12] = [
    "db.aux", "db.freq", "db.loo", "db.pdb", "db.phr", "db.pin", "db.pos", "db.pot", "db.psq",
    "db.ptf", "db.pto", "db.rps",
];

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:140-181
/// makeprofiledb in a working directory of 4095 bytes over an old version 4 profile database
/// `db` (makeprofiledb 2.17.0, probe of 2026-12-13, line WQA-LOG item D41-OA, cases L1v4, L2v4
/// and L3v4). A name from the root (`-out <folder>/db`) is looked for along NCBI's search path,
/// which has no working directory there: with `BLASTDB` naming a folder, `SeqDB_CombinePath`
/// gives the name itself in it, so its volume files are removed and the line is written (no
/// `.psd`/`.psi` file is left); without `BLASTDB` the path has no directory, the volume files
/// stay (the new build writes over the others, `.psd` and `.psi` are left) and nothing is
/// written. A relative name (`-out db`) is found in the folder of `BLASTDB` too, beyond the
/// working directory (PD-LOSAT-NCBI-DEFECTS exception #2082): that database is kept, where NCBI
/// removes its volume files, and the new one is built in the working directory. Each run ends
/// with exit status 0.
#[test]
fn makeprofiledb_removes_a_rooted_name_along_blastdb_and_keeps_a_relative_one() {
    let base = temp_base("long-cwd-profile");
    let smp = base.0.join("smp");
    std::fs::create_dir(&smp).unwrap();
    let profile = smp.join("pc.smp");
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in/pc.smp"),
        &profile,
    )
    .unwrap();
    let list = format!("{}\n", profile.to_str().unwrap());
    std::fs::write(smp.join("l0.lst"), &list).unwrap();
    let inputs: &[(&str, &[u8])] = &[("l.lst", list.as_bytes())];
    // An old version 4 profile database `db` in `folder`, built at a short working directory.
    let old_db = |folder: &Path| {
        std::fs::create_dir(folder).unwrap();
        let old = losat(&base.0)
            .current_dir(folder)
            .arg("makeprofiledb")
            .arg("-in")
            .arg(smp.join("l0.lst"))
            .args(["-blastdb_version", "4", "-out", "db"])
            .output()
            .expect("run losat makeprofiledb");
        assert_eq!(old.status.code(), Some(0), "{old:?}");
        assert_eq!(db_files(folder), PROFILE_V4);
    };
    let deleted = "Deleted existing BLAST database with identical name.\n";
    // Each run has a folder of its own below `base` (`run_in_long_cwd` makes `run` in it).
    let run_base = |case: &str| {
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        dir
    };

    // L1v4: a name from the root, `BLASTDB` naming an empty folder.
    let folder = base.0.join("abs1");
    old_db(&folder);
    let blastdb = base.0.join("b1");
    std::fs::create_dir(&blastdb).unwrap();
    let name = folder.join("db");
    let (status, stdout, stderr, _run) = run_in_long_cwd(
        &run_base("l1v4"),
        "makeprofiledb",
        inputs,
        &["-in", "l.lst", "-out", name.to_str().unwrap()],
        Some(&blastdb),
    );
    assert_eq!(
        (status, stdout, stderr),
        (Some(0), deleted.to_string(), String::new())
    );
    assert_eq!(db_files(&folder), PROFILE_V5);

    // L2v4: a name from the root, no `BLASTDB`.
    let folder = base.0.join("abs2");
    old_db(&folder);
    let name = folder.join("db");
    let (status, stdout, stderr, _run) = run_in_long_cwd(
        &run_base("l2v4"),
        "makeprofiledb",
        inputs,
        &["-in", "l.lst", "-out", name.to_str().unwrap()],
        None,
    );
    assert_eq!(
        (status, stdout, stderr),
        (Some(0), String::new(), String::new())
    );
    let mut left: Vec<&str> = PROFILE_V5.into_iter().chain(["db.psd", "db.psi"]).collect();
    left.sort_unstable();
    assert_eq!(db_files(&folder), left);

    // L3v4: a relative name, `BLASTDB` naming the folder of the old database.
    let blastdb = base.0.join("b3");
    old_db(&blastdb);
    let before: Vec<(String, Vec<u8>)> = db_files(&blastdb)
        .into_iter()
        .map(|file| {
            let bytes = std::fs::read(blastdb.join(&file)).unwrap();
            (file, bytes)
        })
        .collect();
    let (status, stdout, stderr, run) = run_in_long_cwd(
        &run_base("l3v4"),
        "makeprofiledb",
        inputs,
        &["-in", "l.lst", "-out", "db"],
        Some(&blastdb),
    );
    assert_eq!(
        (status, stdout, stderr),
        (Some(0), String::new(), String::new())
    );
    for (file, bytes) in &before {
        assert!(
            std::fs::read(blastdb.join(file)).unwrap() == *bytes,
            "{file} of the folder of BLASTDB changed"
        );
    }
    assert_eq!(db_files(&blastdb), PROFILE_V4);
    assert_eq!(db_files(&run), PROFILE_V5);
}

/// The files that makeprofiledb 2.17.0 leaves in its working directory when the alias file of its
/// volumes `db.00` and `db.01` cannot be made: the RPS files and the alias file are removed as the
/// run fails (probe of 2026-12-14, line WQA-LOG item D41-OA, cases MA5-v2, MA4-v2 and MB-v2).
const TWO_VOLUMES_FAILED: [&str; 18] = [
    "db.00.pdb",
    "db.00.phr",
    "db.00.pin",
    "db.00.pog",
    "db.00.pos",
    "db.00.pot",
    "db.00.psq",
    "db.00.ptf",
    "db.00.pto",
    "db.01.pdb",
    "db.01.phr",
    "db.01.pin",
    "db.01.pog",
    "db.01.pos",
    "db.01.pot",
    "db.01.psq",
    "db.01.ptf",
    "db.01.pto",
];

// PD-LOSAT-NCBI-DEFECTS exception #2082 (Owner 2026-12-10 13:52 JST 「すべて推奨通り　片付けOK」: Q-D41-OA=A)
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1359-1360,1865-1876
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeprofiledb of two volumes (`-max_smp_vol 2` of two profiles, 40 residues) with `BLASTDB`
/// naming a folder that holds an old profile database `db` (makeprofiledb 2.17.0, probe of
/// 2026-12-14, line WQA-LOG item D41-OA). In a working directory of 4095 bytes (cases MA5-v2 and
/// MA4-v2, versions 5 and 4) NCBI finds `db` in that folder, removes its volume files and writes
/// "Deleted existing BLAST database with identical name."; the alias file of the new volumes is
/// then opened along a search path without the working directory, finds no database, and the run
/// ends with the error and exit status 2, leaving the volumes without their RPS files. With the
/// folder empty (case MB-v2) the run ends the same, without the line. LOSAT keeps the old database
/// (PD-LOSAT-NCBI-DEFECTS exception #2082), whose files that NCBI removes are absent to its open of
/// the alias file: each run gives NCBI's bytes of the empty folder, and the old database is left as
/// it was. In a short working directory (cases SA4-v2 and SB-v2) the alias file counts the new
/// volumes, which the working directory holds (exit status 0), the old database kept as well.
#[test]
fn makeprofiledb_of_two_volumes_does_not_open_the_kept_database() {
    let base = temp_base("long-cwd-profile-vols");
    let smp = base.0.join("smp");
    std::fs::create_dir(&smp).unwrap();
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in");
    for name in ["pc.smp", "c1.smp", "c2.smp"] {
        std::fs::copy(fixtures.join(name), smp.join(name)).unwrap();
    }
    let path_of = |name: &str| smp.join(name).to_str().unwrap().to_string();
    std::fs::write(smp.join("l0.lst"), format!("{}\n", path_of("pc.smp"))).unwrap();
    let list = format!("{}\n{}\n", path_of("c1.smp"), path_of("c2.smp"));
    let inputs: &[(&str, &[u8])] = &[("l.lst", list.as_bytes())];
    let args = ["-in", "l.lst", "-out", "db", "-max_smp_vol", "2"];
    let failed = (
        Some(2),
        String::new(),
        "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n"
            .to_string(),
    );
    // An old profile database `db` of the version `version` in `folder`, built at a short working
    // directory: its files and their bytes.
    let old_db = |folder: &Path, version: &str| -> Vec<(String, Vec<u8>)> {
        std::fs::create_dir(folder).unwrap();
        let old = losat(&base.0)
            .current_dir(folder)
            .arg("makeprofiledb")
            .arg("-in")
            .arg(smp.join("l0.lst"))
            .args(["-blastdb_version", version, "-out", "db"])
            .output()
            .expect("run losat makeprofiledb");
        assert_eq!(old.status.code(), Some(0), "{old:?}");
        db_files(folder)
            .into_iter()
            .map(|file| {
                let bytes = std::fs::read(folder.join(&file)).unwrap();
                (file, bytes)
            })
            .collect()
    };
    let unchanged = |folder: &Path, before: &[(String, Vec<u8>)], case: &str| {
        let names: Vec<&str> = before.iter().map(|(file, _)| file.as_str()).collect();
        assert_eq!(db_files(folder), names, "{case}");
        for (file, bytes) in before {
            assert!(
                std::fs::read(folder.join(file)).unwrap() == *bytes,
                "{case}: {file} of the folder of BLASTDB changed"
            );
        }
    };
    // Each run has a folder of its own below `base`.
    let run_base = |case: &str| {
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        dir
    };

    // MA5-v2, MA4-v2: a working directory of 4095 bytes, `BLASTDB` naming the old database's folder.
    for (case, version, files) in [("ma5", "5", &PROFILE_V5[..]), ("ma4", "4", &PROFILE_V4[..])] {
        let blastdb = base.0.join(format!("b-{case}"));
        let before = old_db(&blastdb, version);
        assert_eq!(db_files(&blastdb), files, "{case}");
        let (status, stdout, stderr, run) = run_in_long_cwd(
            &run_base(case),
            "makeprofiledb",
            inputs,
            &args,
            Some(&blastdb),
        );
        assert_eq!((status, stdout, stderr), failed, "{case}");
        assert_eq!(db_files(&run), TWO_VOLUMES_FAILED, "{case}");
        unchanged(&blastdb, before.as_slice(), case);
    }

    // MB-v2: a working directory of 4095 bytes, `BLASTDB` naming an empty folder.
    let blastdb = base.0.join("b-mb");
    std::fs::create_dir(&blastdb).unwrap();
    let (status, stdout, stderr, run) = run_in_long_cwd(
        &run_base("mb"),
        "makeprofiledb",
        inputs,
        &args,
        Some(&blastdb),
    );
    assert_eq!((status, stdout, stderr), failed);
    assert_eq!(db_files(&run), TWO_VOLUMES_FAILED);
    assert_eq!(db_files(&blastdb), Vec::<String>::new());

    // SA4-v2, SB-v2: a short working directory, `BLASTDB` naming a folder with the old version 4
    // database and an empty one.
    let mut made: Vec<String> = ["00", "01"]
        .into_iter()
        .flat_map(|vol| {
            [
                "aux", "freq", "loo", "pdb", "phr", "pin", "pos", "pot", "psq", "ptf", "pto", "rps",
            ]
            .map(|ext| format!("db.{vol}.{ext}"))
        })
        .collect();
    made.push("db.pal".to_string());
    for (case, holds) in [("sa4", true), ("sb", false)] {
        let dir = run_base(case);
        let blastdb = dir.join("b");
        let before = if holds {
            old_db(&blastdb, "4")
        } else {
            std::fs::create_dir(&blastdb).unwrap();
            Vec::new()
        };
        let run = dir.join("run");
        std::fs::create_dir(&run).unwrap();
        std::fs::write(run.join("l.lst"), &list).unwrap();
        let output = losat(&base.0)
            .current_dir(&run)
            .arg("makeprofiledb")
            .args(args)
            .env("BLASTDB", &blastdb)
            .output()
            .expect("run losat makeprofiledb");
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(0),
                String::new(),
                "Created protein BLAST (alias) database db with 2 sequences\n".to_string(),
            ),
            "{case}"
        );
        assert_eq!(db_files(&run), made, "{case}");
        let alias = std::fs::read_to_string(run.join("db.pal")).unwrap();
        assert_eq!(
            alias.find("TITLE ").map(|at| &alias[at..]),
            Some("TITLE l.lst\nDBLIST \"db.00\" \"db.01\" \nNSEQ 2\nLENGTH 40\n"),
            "{case}"
        );
        unchanged(&blastdb, before.as_slice(), case);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1359-1360,1865-1876
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-24 09:3x JST: Q-DELDB-LONG=A)
/// makeprofiledb of two volumes in a working directory of 4095 bytes that holds an old profile
/// database `db` of two volumes, version 5 (case B5-f4) or version 4 (case B4-f4), `BLASTDB` being
/// `.` (makeprofiledb 2.17.0, probe of 2026-12-14, line WQA-LOG item D41-OA). The search path has
/// no working directory there, and its directory `.` is the output's folder: NCBI finds `db` in
/// it, removes its alias file and the LMDB files of its volumes and writes "Deleted existing BLAST
/// database with identical name."; it looks for the other volume files through the working
/// directory that it cannot read (as `/db.00`), leaves them, and the new build writes files of the
/// same names over them. The alias file of the new volumes is then opened through that `.`, its
/// volumes are not found, and the run ends with the error and exit status 2, leaving the volumes
/// without their RPS files. LOSAT removes every file of the database found in the output's folder
/// (it looks for the alias file's volumes beside the alias file), so after B5-f4 the files are
/// NCBI's, as are the bytes. After B4-f4 NCBI also leaves the old `.psd` and `.psi` files, which
/// the new version 5 build does not write, and LOSAT does not (PD-LOSAT-NCBI-DEFECTS exception
/// #2199-2, line WQA-LOG item D41OA-B4-LONG): the file list is the assertion NCBI's run fails.
#[test]
fn makeprofiledb_in_a_long_cwd_removes_the_database_that_blastdb_dot_finds() {
    let base = temp_base("long-cwd-profile-dot");
    let list = two_profiles(&base.0);
    let list_input = [("l.lst", list.as_bytes())];
    let args = ["-in", "l.lst", "-out", "db", "-max_smp_vol", "2"];
    for (case, version, names) in [("b5", "5", &PROFILE_V5[..]), ("b4", "4", &PROFILE_V4[..])] {
        let old_args: Vec<&str> = args
            .into_iter()
            .chain(["-blastdb_version", version, "-title", "old"])
            .collect();
        let files = old_database(
            &base.0,
            case,
            "makeprofiledb",
            &list_input,
            &old_args,
            &two_volumes(names, &[]),
        );
        let inputs = with_files(&list_input, &files);
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let (status, stdout, stderr, run) =
            run_in_long_cwd(&dir, "makeprofiledb", &inputs, &args, Some(Path::new(".")));
        assert_eq!(
            (status, stdout, stderr),
            (
                Some(2),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n"
                    .to_string(),
            ),
            "{case}"
        );
        // NCBI leaves `db.00.psd`, `db.00.psi`, `db.01.psd` and `db.01.psi` after B4-f4.
        assert_eq!(db_files(&run), TWO_VOLUMES_FAILED, "{case}");
    }
}

/// Copies the profiles `c1.smp` and `c2.smp` of the fixtures into the folder `smp` below `base`:
/// the list of their paths, two profiles of 40 residues (`-max_smp_vol 2` puts them in two
/// volumes).
fn two_profiles(base: &Path) -> String {
    let smp = base.join("smp");
    std::fs::create_dir(&smp).unwrap();
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in");
    for name in ["c1.smp", "c2.smp"] {
        std::fs::copy(fixtures.join(name), smp.join(name)).unwrap();
    }
    let path_of = |name: &str| smp.join(name).to_str().unwrap().to_string();
    format!("{}\n{}\n", path_of("c1.smp"), path_of("c2.smp"))
}

/// The files of a database `db` of the volumes `db.00` and `db.01`, sorted: the files of each
/// volume named as in `volume` (`db.<extension>`), then `db.pal` and `top`.
fn two_volumes(volume: &[&str], top: &[&str]) -> Vec<String> {
    let mut files: Vec<String> = ["00", "01"]
        .into_iter()
        .flat_map(|vol| {
            volume
                .iter()
                .map(move |name| name.replacen("db.", &format!("db.{vol}."), 1))
        })
        .collect();
    files.push("db.pal".to_string());
    files.extend(top.iter().map(|name| name.to_string()));
    files
}

/// The old database `db` that `losat <program> <args>` builds of `inputs` (name, bytes) in the
/// folder `old-<case>` below `base`, a short working directory: its files, which must be `names`,
/// and their bytes, which the working directory of 4095 bytes is made with.
fn old_database(
    base: &Path,
    case: &str,
    program: &str,
    inputs: &[(&str, &[u8])],
    args: &[&str],
    names: &[String],
) -> Vec<(String, Vec<u8>)> {
    let old = base.join(format!("old-{case}"));
    std::fs::create_dir(&old).unwrap();
    for (name, bytes) in inputs {
        std::fs::write(old.join(name), bytes).unwrap();
    }
    let built = losat(base)
        .current_dir(&old)
        .arg(program)
        .args(args)
        .output()
        .expect("run losat");
    assert_eq!(built.status.code(), Some(0), "{case}: {built:?}");
    assert_eq!(db_files(&old), names, "{case}");
    names
        .iter()
        .map(|file| (file.clone(), std::fs::read(old.join(file)).unwrap()))
        .collect()
}

/// `first`, then `files` (name, bytes), as the inputs of [`run_in_long_cwd`].
fn with_files<'a>(
    first: &[(&'a str, &'a [u8])],
    files: &'a [(String, Vec<u8>)],
) -> Vec<(&'a str, &'a [u8])> {
    let mut inputs = first.to_vec();
    inputs.extend(
        files
            .iter()
            .map(|(file, bytes)| (file.as_str(), bytes.as_slice())),
    );
    inputs
}

/// The standard output of `losat blastdbcmd -db db -dbtype <dbtype> -info` run in `dir` without
/// `BLASTDB`, which must end with exit status 0 and nothing on the standard error.
fn info(home: &Path, dir: &Path, dbtype: &str, case: &str) -> String {
    let output = losat(home)
        .current_dir(dir)
        .args(["blastdbcmd", "-db", "db", "-dbtype", dbtype, "-info"])
        .output()
        .expect("run losat blastdbcmd");
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stderr).into_owned()
        ),
        (Some(0), String::new()),
        "{case}"
    );
    String::from_utf8(output.stdout).unwrap()
}

/// The protein input of the probes of 2026-12-24 (line WQA-LOG items D41OA-B4-LONG1 and LONG2):
/// two sequences of 30 residues, which `-max_file_sz 40B` puts in two volumes.
const PROBE_PROTEINS: &str =
    ">s1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLI\n>s2\nARNDCQEGHILKMFPSTWYVARNDCQEGHI\n";

/// The nucleotide input of the probe of 2026-12-24 (item D41OA-B4-LONG2): two sequences of 30
/// bases, which `-max_file_sz 40B` puts in two volumes.
const PROBE_BASES: &str =
    ">s1\nACGTACGGTTCAGGCATCGATCGGATCCAA\n>s2\nTTGACCGGTAGCATGCAAGGTTCCAGTACG\n";

/// The files of the version 5 protein database `db` of one volume that makeblastdb builds, with
/// its metadata file `db.pjs`.
const PROTEIN_V5: [&str; 8] = [
    "db.pdb", "db.phr", "db.pin", "db.pjs", "db.pot", "db.psq", "db.ptf", "db.pto",
];

/// The files of the version 4 protein database `db` of one volume that makeblastdb builds, with
/// its metadata file `db.pjs`.
const PROTEIN_V4: [&str; 4] = ["db.phr", "db.pin", "db.pjs", "db.psq"];

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG1=A)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715,1331-1333
/// makeprofiledb of one volume in a working directory of 4095 bytes that holds an old profile
/// database `db` of two volumes, `BLASTDB` being `.` (makeprofiledb 2.17.0, probe of 2026-12-24,
/// line WQA-LOG item D41OA-B4-LONG1, cases oldv5-new1, oldv4-new1 and oldv4-new1v4: an old
/// database of version 5 or 4 built again at version 5, and one of version 4 at version 4). NCBI
/// finds `db` through that `.`, writes "Deleted existing BLAST database with identical name.",
/// removes the alias file and the RPS and LMDB files of the old volumes, and looks for their
/// other volume files through the working directory that it cannot read (as `/db.01.pin`): the
/// new build, written as `db.00` and renamed to `db`, takes the files of `db.00` that it writes,
/// and `db.01.phr`, `.pin` and `.psq` stay, with `db.01.psd` and `.psi` of version 4 (and
/// `db.00.psd` and `.psi` where the new build is of version 5); both end with exit status 0 and
/// the new database opens. LOSAT looks for the alias file's volumes beside the alias file and
/// removes them all (PD-LOSAT-NCBI-DEFECTS exception #2199-2, line WQA-LOG item D41OA-B4-LONG1):
/// the file list, only the new database's files, is the assertion NCBI's run fails.
#[test]
fn makeprofiledb_in_a_long_cwd_rebuilds_as_one_volume_the_database_that_blastdb_dot_finds() {
    let base = temp_base("long-cwd-profile-dot-one");
    let list = two_profiles(&base.0);
    let list_input = [("l.lst", list.as_bytes())];
    let none: &[&str] = &[];
    for (case, old_version, new_args, new_names) in [
        ("oldv5-new1", "5", none, &PROFILE_V5[..]),
        ("oldv4-new1", "4", none, &PROFILE_V5[..]),
        (
            "oldv4-new1v4",
            "4",
            &["-blastdb_version", "4"][..],
            &PROFILE_V4[..],
        ),
    ] {
        let old_names = if old_version == "5" {
            &PROFILE_V5[..]
        } else {
            &PROFILE_V4[..]
        };
        let files = old_database(
            &base.0,
            case,
            "makeprofiledb",
            &list_input,
            &[
                "-in",
                "l.lst",
                "-out",
                "db",
                "-max_smp_vol",
                "2",
                "-blastdb_version",
                old_version,
                "-title",
                "old",
            ],
            &two_volumes(old_names, &[]),
        );
        let inputs = with_files(&list_input, &files);
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let args: Vec<&str> = ["-in", "l.lst", "-out", "db"]
            .into_iter()
            .chain(new_args.iter().copied())
            .collect();
        let (status, stdout, stderr, run) =
            run_in_long_cwd(&dir, "makeprofiledb", &inputs, &args, Some(Path::new(".")));
        assert_eq!(
            (status, stdout, stderr),
            (
                Some(0),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                String::new(),
            ),
            "{case}"
        );
        // NCBI also leaves `db.01.phr`, `db.01.pin` and `db.01.psq` (and the `.psd` and `.psi`
        // files of version 4).
        assert_eq!(db_files(&run), new_names, "{case}");
        let text = info(&dir, &run, "prot", case);
        assert!(
            text.starts_with("Database: l.lst\n\t2 sequences; 40 total residues\n"),
            "{case}: {text:?}"
        );
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG1=A)
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG2=A)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1296-1310
/// makeblastdb of one volume in a working directory of 4095 bytes that holds an old protein
/// database `db` of two volumes, `BLASTDB` being `.` (makeblastdb 2.17.0, probe of 2026-12-24,
/// line WQA-LOG item D41OA-B4-LONG1, cases oldv5-new1, oldv4-new1 and oldv4-new1v4). NCBI finds
/// `db` through that `.`, writes "Deleted existing Protein BLAST database named db", removes the
/// alias file (and the LMDB files of version 5), and looks for the old volume files through the
/// working directory that it cannot read (as `/db.01.pin`): the new build takes the files of
/// `db.00`, and `db.01.phr`, `.pin` and `.psq` stay, which LOSAT removes (PD-LOSAT-NCBI-DEFECTS
/// exception #2199-2). NCBI then opens the new database for its metadata file through that `.`,
/// looks for its volume as `/db.pin` and ends with "BLAST Database error: Error: File (/db.pin)
/// not found." and exit status 2, leaving the old `db.pjs` as it was (item D41OA-B4-LONG2); LOSAT
/// ends with exit status 0, nothing on the standard error, and a new `db.pjs`
/// (PD-LOSAT-NCBI-DEFECTS exception #2199). The new database opens after either run. NCBI's run
/// fails the exit status, the standard error, the file list and the metadata file.
#[test]
fn makeblastdb_in_a_long_cwd_rebuilds_as_one_volume_the_database_that_blastdb_dot_finds() {
    let base = temp_base("long-cwd-blastdb-dot-one");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let volume = ["db.phr", "db.pin", "db.psq"];
    let none: &[&str] = &[];
    for (case, old_version, new_args, new_names) in [
        ("oldv5-new1", "5", none, &PROTEIN_V5[..]),
        ("oldv4-new1", "4", none, &PROTEIN_V5[..]),
        (
            "oldv4-new1v4",
            "4",
            &["-blastdb_version", "4"][..],
            &PROTEIN_V4[..],
        ),
    ] {
        let top: &[&str] = if old_version == "5" {
            &["db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"]
        } else {
            &["db.pjs"]
        };
        let files = old_database(
            &base.0,
            case,
            "makeblastdb",
            &fasta,
            &[
                "-in",
                "in.fa",
                "-dbtype",
                "prot",
                "-out",
                "db",
                "-max_file_sz",
                "40B",
                "-blastdb_version",
                old_version,
                "-title",
                "old",
            ],
            &two_volumes(&volume, top),
        );
        let inputs = with_files(&fasta, &files);
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let args: Vec<&str> = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"]
            .into_iter()
            .chain(new_args.iter().copied())
            .collect();
        let (status, stdout, stderr, run) =
            run_in_long_cwd(&dir, "makeblastdb", &inputs, &args, Some(Path::new(".")));
        assert_eq!(
            (status, stdout, stderr),
            (Some(0), STDOUT_DELETED.to_string(), String::new()),
            "{case}"
        );
        // NCBI also leaves `db.01.phr`, `db.01.pin` and `db.01.psq`.
        assert_eq!(db_files(&run), new_names, "{case}");
        // NCBI leaves the old metadata file, whose description is the old title.
        let metadata = std::fs::read_to_string(run.join("db.pjs")).unwrap();
        assert!(
            metadata.contains("\"description\": \"in.fa\",")
                && metadata.contains("\"number-of-volumes\": 1,"),
            "{case}: {metadata}"
        );
        let text = info(&dir, &run, "prot", case);
        assert!(
            text.starts_with("Database: in.fa\n\t2 sequences; 60 total residues\n"),
            "{case}: {text:?}"
        );
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG2=A)
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1296-1310
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:122-128
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
/// A fresh makeblastdb build, with no old database of the name, in a working directory of 4095
/// bytes, `BLASTDB` being `.` (makeblastdb 2.17.0, probe of 2026-12-24, line WQA-LOG item
/// D41OA-B4-LONG2): a protein database of version 5 and one volume, and a nucleotide one of
/// version 4 and two volumes (`-max_file_sz 40B`), of the probe's eight cases those that between
/// them have each molecule type, version and number of volumes. NCBI writes the database files,
/// opens the new database for its metadata file through that `.`, looks for its volume as
/// `/db.pin` (`/db.00.nin`) on the working directory that it cannot read, ends with "BLAST
/// Database error: Error: File (/db.pin) not found." (`/db.00.nin`) and exit status 2, and writes
/// no `db.pjs` (`db.njs`). LOSAT ends with exit status 0, nothing on the standard error, and the
/// same files with the metadata file (PD-LOSAT-NCBI-DEFECTS exception #2199): NCBI's run fails
/// the exit status, the standard error and the file list. With `BLASTDB` unset and no `[BLAST]
/// BLASTDB` (the tests' home holds no `.ncbirc`) both end with exit status 2:
/// `a_working_directory_ncbi_does_not_read_leaves_the_name_relative`.
#[test]
fn makeblastdb_in_a_long_cwd_with_blastdb_dot_ends_with_its_metadata() {
    let base = temp_base("long-cwd-blastdb-dot-fresh");
    let nucleotide_stdout = STDOUT
        .replace("Sequence type: Protein\n", "Sequence type: Nucleotide\n")
        .replace(
            "Maximum file size: 3000000000B\n",
            "Maximum file size: 0B\n",
        );
    let cases = [
        (
            "prot-v5-1vol",
            PROBE_PROTEINS,
            &["-dbtype", "prot", "-blastdb_version", "5"][..],
            STDOUT.to_string(),
            &PROTEIN_V5[..],
            "db.pjs",
            "\"db-version\": 5,",
        ),
        (
            "nucl-v4-2vol",
            PROBE_BASES,
            &[
                "-dbtype",
                "nucl",
                "-blastdb_version",
                "4",
                "-max_file_sz",
                "40B",
            ][..],
            nucleotide_stdout,
            &[
                "db.00.nhr",
                "db.00.nin",
                "db.00.nsq",
                "db.01.nhr",
                "db.01.nin",
                "db.01.nsq",
                "db.nal",
                "db.njs",
            ][..],
            "db.njs",
            "\"db-version\": 4,",
        ),
    ];
    for (case, fasta, extra, expected_stdout, names, metadata_file, version) in cases {
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let args: Vec<&str> = ["-in", "in.fa", "-out", "db"]
            .into_iter()
            .chain(extra.iter().copied())
            .collect();
        let (status, stdout, stderr, run) = run_in_long_cwd(
            &dir,
            "makeblastdb",
            &[("in.fa", fasta.as_bytes())],
            &args,
            Some(Path::new(".")),
        );
        assert_eq!(
            (status, stdout, stderr),
            (Some(0), expected_stdout, String::new()),
            "{case}"
        );
        // NCBI writes no metadata file.
        assert_eq!(db_files(&run), names, "{case}");
        let metadata = std::fs::read_to_string(run.join(metadata_file)).unwrap();
        assert!(
            metadata.contains("\"description\": \"in.fa\",") && metadata.contains(version),
            "{case}: {metadata}"
        );
    }
}

/// The files of the version 5 protein database `db` of one volume that makeblastdb builds with
/// `-parse_seqids`, with its metadata file `db.pjs`.
const PROTEIN_V5_IDS: [&str; 10] = [
    "db.pdb", "db.phr", "db.pin", "db.pjs", "db.pog", "db.pos", "db.pot", "db.psq", "db.ptf",
    "db.pto",
];

/// The files of the version 4 protein database `db` of one volume that makeblastdb builds with
/// `-parse_seqids`, with its metadata file `db.pjs`.
const PROTEIN_V4_IDS: [&str; 7] = [
    "db.phr", "db.pin", "db.pjs", "db.pog", "db.psd", "db.psi", "db.psq",
];

/// Checks a run of `losat makeblastdb` over an old database: exit status 0, the log with the
/// "Deleted existing" line, nothing on the standard error, the files `names` and no other in the
/// working directory, a `db.pjs` of the new build and a database that opens.
fn assert_rebuilt(
    home: &Path,
    case: &str,
    (status, stdout, stderr, run): (Option<i32>, String, String, PathBuf),
    names: &[&str],
) {
    assert_eq!(
        (status, stdout, stderr),
        (Some(0), STDOUT_DELETED.to_string(), String::new()),
        "{case}"
    );
    assert_eq!(db_files(&run), names, "{case}");
    let metadata = std::fs::read_to_string(run.join("db.pjs")).unwrap();
    assert!(
        metadata.contains("\"description\": \"in.fa\",")
            && metadata.contains("\"number-of-volumes\": 1,"),
        "{case}: {metadata}"
    );
    let text = info(home, &run, "prot", case);
    assert!(
        text.starts_with("Database: in.fa\n\t2 sequences; 60 total residues\n"),
        "{case}: {text:?}"
    );
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-25 19:47 JST 「推奨通り」: Q-DELDB-LONG3=A)
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG2=A)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
/// makeblastdb of one volume in a working directory of 4095 bytes over an old protein database
/// `db` of one volume, `BLASTDB` being `.` (makeblastdb 2.17.0, probes of 2026-12-25, line
/// WQA-LOG item D41OA-B4-LONG3): with and without `-parse_seqids` in the old database, version 5
/// built again at version 5 and version 4 at versions 5 and 4. NCBI looks for the volume files
/// through the working directory that it cannot read, so it leaves the old `-parse_seqids` ID
/// index files (`db.pog`, and `db.psd` and `db.psi` of version 4) beside the new database, and,
/// having removed nothing of a version 4 one, writes no "Deleted existing" line. It then ends
/// with exit status 2 (`File (/db.pin) not found.`), leaving the old `db.pjs`. LOSAT removes the
/// whole old database, writes the line and ends with exit status 0.
#[test]
fn makeblastdb_in_a_long_cwd_removes_the_one_volume_database_that_blastdb_dot_finds() {
    let base = temp_base("long-cwd-blastdb-dot-single");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let common = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];
    let cases: [(&str, &[&str], &[&str], &str, &str); 6] = [
        ("ids-v5-v5", &["-parse_seqids"], &PROTEIN_V5_IDS, "5", "5"),
        ("ids-v4-v5", &["-parse_seqids"], &PROTEIN_V4_IDS, "4", "5"),
        ("ids-v4-v4", &["-parse_seqids"], &PROTEIN_V4_IDS, "4", "4"),
        ("plain-v5-v5", &[], &PROTEIN_V5, "5", "5"),
        ("plain-v4-v5", &[], &PROTEIN_V4, "4", "5"),
        ("plain-v4-v4", &[], &PROTEIN_V4, "4", "4"),
    ];
    for (case, extra, old_names, old_version, new_version) in cases {
        let mut old_args = common.to_vec();
        old_args.extend(["-blastdb_version", old_version, "-title", "old"]);
        old_args.extend(extra);
        let names: Vec<String> = old_names.iter().map(|name| name.to_string()).collect();
        let files = old_database(&base.0, case, "makeblastdb", &fasta, &old_args, &names);
        let inputs = with_files(&fasta, &files);
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let mut args = common.to_vec();
        args.extend(["-blastdb_version", new_version]);
        let outcome = run_in_long_cwd(&dir, "makeblastdb", &inputs, &args, Some(Path::new(".")));
        let new_names: &[&str] = if new_version == "5" {
            &PROTEIN_V5
        } else {
            &PROTEIN_V4
        };
        // NCBI also leaves the old ID index files of `ids-*`, and writes no line for version 4.
        assert_rebuilt(&dir, case, outcome, new_names);
    }
}

/// The folder `case` below `base`, made with a `.ncbirc` whose `[BLAST] BLASTDB` is `.`: the
/// home of the case's run.
fn dot_registry_home(base: &Path, case: &str) -> PathBuf {
    let dir = base.join(case);
    std::fs::create_dir(&dir).unwrap();
    std::fs::write(dir.join(".ncbirc"), "[BLAST]\nBLASTDB=.\n").unwrap();
    dir
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-25 19:47 JST 「推奨通り」: Q-DELDB-LONGCFG=A)
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// The removals over an old database in a working directory of 4095 bytes with `BLASTDB` unset
/// and `[BLAST] BLASTDB=.` in `~/.ncbirc` (probes of 2026-12-25, line WQA-LOG item
/// D41OA-B4-LONGCFG): the departures of the tests of `BLASTDB=.`. Of an old database of one
/// volume built with `-parse_seqids` at version 4 NCBI removes nothing, leaves `db.pog`,
/// `db.psd` and `db.psi` and writes no line (Q-DELDB-LONG3); of one of two volumes built again
/// as one it leaves `db.01.phr`, `.pin` and `.psq` (Q-DELDB-LONG1); of a version 4 profile
/// database of two volumes built again as two it leaves the `.psd` and `.psi` files
/// (Q-DELDB-LONG). makeblastdb of NCBI ends with exit status 2 in the first two, LOSAT with 0;
/// makeprofiledb ends with exit status 2 and the same message in both.
#[test]
fn a_blastdb_dot_of_the_registry_file_removes_the_databases_that_blastdb_dot_does() {
    let base = temp_base("long-cwd-registry-old");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let common = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];

    let case = "one-volume";
    let mut old_args = common.to_vec();
    old_args.extend(["-blastdb_version", "4", "-title", "old", "-parse_seqids"]);
    let names = PROTEIN_V4_IDS.map(String::from);
    let files = old_database(&base.0, case, "makeblastdb", &fasta, &old_args, &names);
    let inputs = with_files(&fasta, &files);
    let dir = dot_registry_home(&base.0, case);
    let mut args = common.to_vec();
    args.extend(["-blastdb_version", "4"]);
    let outcome = run_in_long_cwd(&dir, "makeblastdb", &inputs, &args, None);
    assert_rebuilt(&dir, case, outcome, &PROTEIN_V4);

    let case = "two-volumes";
    let mut old_args = common.to_vec();
    old_args.extend(["-max_file_sz", "40B", "-title", "old"]);
    let names = two_volumes(
        &["db.phr", "db.pin", "db.psq"],
        &["db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"],
    );
    let files = old_database(&base.0, case, "makeblastdb", &fasta, &old_args, &names);
    let inputs = with_files(&fasta, &files);
    let dir = dot_registry_home(&base.0, case);
    let outcome = run_in_long_cwd(&dir, "makeblastdb", &inputs, &common, None);
    assert_rebuilt(&dir, case, outcome, &PROTEIN_V5);

    let case = "profile-v4";
    let list = two_profiles(&base.0);
    let list_input = [("l.lst", list.as_bytes())];
    let args = ["-in", "l.lst", "-out", "db", "-max_smp_vol", "2"];
    let mut old_args = args.to_vec();
    old_args.extend(["-blastdb_version", "4", "-title", "old"]);
    let names = two_volumes(&PROFILE_V4, &[]);
    let files = old_database(
        &base.0,
        case,
        "makeprofiledb",
        &list_input,
        &old_args,
        &names,
    );
    let inputs = with_files(&list_input, &files);
    let dir = dot_registry_home(&base.0, case);
    let (status, stdout, stderr, run) =
        run_in_long_cwd(&dir, "makeprofiledb", &inputs, &args, None);
    assert_eq!(
        (status, stdout, stderr),
        (
            Some(2),
            "Deleted existing BLAST database with identical name.\n".to_string(),
            "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n"
                .to_string(),
        ),
        "{case}"
    );
    // NCBI leaves `db.00.psd`, `db.00.psi`, `db.01.psd` and `db.01.psi`.
    assert_eq!(db_files(&run), TWO_VOLUMES_FAILED, "{case}");
}

// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-25 19:47 JST 「推奨通り」: Q-DELDB-LONGCFG=A)
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1296-1310
/// A fresh makeblastdb build in a working directory of 4095 bytes whose search path gets `.`
/// from the registry: `[BLAST] BLASTDB=.` in `~/.ncbirc` with `BLASTDB` naming an empty folder or
/// the working directory by its absolute path, or `NCBI_CONFIG__BLAST__BLASTDB=.` with `BLASTDB`
/// unset (probes of 2026-12-25, line WQA-LOG item D41OA-B4-LONGCFG). NCBI ends with "BLAST
/// Database error: Error: File (/db.pin) not found." and exit status 2 without `db.pjs`
/// (Q-DELDB-LONG2); LOSAT ends with exit status 0, nothing on the standard error, and writes
/// `db.pjs`.
#[test]
fn a_blastdb_dot_of_the_registry_ends_a_fresh_build_with_its_metadata() {
    let base = temp_base("long-cwd-registry-fresh");
    let other = base.0.join("other");
    std::fs::create_dir(&other).unwrap();
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let args = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];
    for case in ["other-folder", "working-directory", "variable"] {
        let dir = if case == "variable" {
            let dir = base.0.join(case);
            std::fs::create_dir(&dir).unwrap();
            dir
        } else {
            dot_registry_home(&base.0, case)
        };
        let (status, stdout, stderr, run) =
            run_in_long_cwd_with(&dir, "makeblastdb", &fasta, &args, |command, cwd| {
                match case {
                    "other-folder" => command.env("BLASTDB", &other),
                    "working-directory" => command.env("BLASTDB", cwd),
                    _ => command.env("NCBI_CONFIG__BLAST__BLASTDB", "."),
                };
            });
        assert_eq!(
            (status, stdout, stderr),
            (Some(0), STDOUT.to_string(), String::new()),
            "{case}"
        );
        assert_eq!(db_files(&run), PROTEIN_V5, "{case}");
    }
}

/// The files of a version 5 protein database `db` of several volumes that makeblastdb builds which
/// are neither a volume's nor the alias file.
const PROTEIN_V5_TOP: [&str; 5] = ["db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"];

/// The files of the folder `dir` that `files` names, with their bytes: a folder that a run left
/// alone gives `files` back.
fn still_there(dir: &Path, files: &[(String, Vec<u8>)]) -> Vec<(String, Vec<u8>)> {
    files
        .iter()
        .filter_map(|(file, _)| Some((file.clone(), std::fs::read(dir.join(file)).ok()?)))
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259,831-859
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeblastdb of one volume in a working directory of 4095 bytes that holds an old protein
/// database `db`, `BLASTDB` naming another folder with a database `db` of the same shape
/// (makeblastdb 2.17.0, probe of 2026-12-27, line WQA-LOG item L3-O1, cases
/// mb-prot-v4-norc-old1-oth1-new1, mb-prot-v5-norc-old1-oth1-new1 and
/// mb-prot-v5-norc-old2-oth2-new1). NCBI finds the other folder's `db`, takes the working
/// directory's volume of each name in its place (`db`, or `db.00` and `db.01`, as `/db` and so
/// on) and so removes no volume of the other folder: nothing there of one volume, only the alias
/// file of two. With nothing removed (one volume of version 4) it writes no "Deleted existing"
/// line. Its open of the new database ends with exit status 2 in all three. LOSAT gives the same
/// files, messages and exit status.
#[test]
fn makeblastdb_in_a_long_cwd_leaves_the_database_of_another_folder() {
    let base = temp_base("long-cwd-otherdb-kept");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let common = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];
    let two = two_volumes(&["db.phr", "db.pin", "db.psq"], &PROTEIN_V5_TOP);
    let of = |names: &[&str]| names.iter().map(|name| name.to_string()).collect();
    let file_error = "Error: File (/db.pin) not found.";
    let cases: [(&str, &str, &[&str], Vec<String>, &str, &str); 3] = [
        ("one-v4", "4", &[], of(&PROTEIN_V4), STDOUT, file_error),
        (
            "one-v5",
            "5",
            &[],
            of(&PROTEIN_V5),
            STDOUT_DELETED,
            file_error,
        ),
        (
            "two-v5",
            "5",
            &["-max_file_sz", "40B"],
            two,
            STDOUT_DELETED,
            "No alias or index file found for protein database [db] in search path [:<other>:]. \
             Please verify the spelling of the BLAST database and its molecule type.",
        ),
    ];
    for (case, version, split, old_names, expected_stdout, message) in cases {
        let mut old_args = common.to_vec();
        old_args.extend(["-blastdb_version", version, "-title", "old"]);
        old_args.extend(split);
        let files = old_database(&base.0, case, "makeblastdb", &fasta, &old_args, &old_names);
        let other = base.0.join(format!("old-{case}"));
        let inputs = with_files(&fasta, &files);
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let mut args = common.to_vec();
        args.extend(["-blastdb_version", version]);
        let (status, stdout, stderr, run) =
            run_in_long_cwd(&dir, "makeblastdb", &inputs, &args, Some(&other));
        let message = message.replace("<other>", other.to_str().unwrap());
        assert_eq!(
            (status, stdout, stderr),
            (
                Some(2),
                expected_stdout.to_string(),
                format!("LOSAT database error: {message}\n")
            ),
            "{case}"
        );
        let mut left = files.clone();
        left.retain(|(file, _)| file != "db.pal");
        assert!(still_there(&other, &files) == left, "{case}");
        // The old metadata file stays as it was: neither program writes one.
        let metadata = std::fs::read_to_string(run.join("db.pjs")).unwrap();
        assert!(
            metadata.contains("\"description\": \"old\","),
            "{case}: {metadata}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259,831-859
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1296-1310
/// makeblastdb in a working directory of 4095 bytes without an old database, `BLASTDB` naming
/// two folders that each hold a database `db` (makeblastdb 2.17.0, probe of 2026-12-27, line
/// WQA-LOG item L3-O2, cases mb-prot-v5-norc-old0-oth11-new1 and, with an alias file and two
/// volumes everywhere, mb-prot-v5-norc-old0-oth22-new2). The removal takes the first folder's
/// database but its LMDB files (and the metadata file of two volumes). NCBI's open of the new
/// database then finds the second folder's `db`, takes the working directory's new volume in its
/// place as `/db` (`/db.00`), and ends with exit status 2, without a metadata file; the second
/// folder keeps its database. LOSAT gives the same: no `db.pjs` that describes the second folder's
/// database.
#[test]
fn makeblastdb_in_a_long_cwd_does_not_describe_the_database_of_another_folder() {
    let base = temp_base("long-cwd-otherdb-open");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let common = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];
    let lmdb = ["db.pdb", "db.pot", "db.ptf", "db.pto"];
    let two = two_volumes(&["db.phr", "db.pin", "db.psq"], &PROTEIN_V5_TOP);
    let split: &[&str] = &["-max_file_sz", "40B"];
    let cases: [(&str, &[&str], Vec<String>, &[&str], &str, &str); 2] = [
        (
            "one",
            &[],
            PROTEIN_V5.map(String::from).to_vec(),
            &lmdb,
            "3000000000B",
            "/db.pin",
        ),
        ("two", split, two, &PROTEIN_V5_TOP, "0B", "/db.00.pin"),
    ];
    for (case, split, names, first_left, size, missing) in cases {
        let build = |folder: &str| {
            let case = format!("{case}-{folder}");
            let mut args = common.to_vec();
            args.extend(["-title", folder]);
            args.extend(split);
            let files = old_database(&base.0, &case, "makeblastdb", &fasta, &args, &names);
            (base.0.join(format!("old-{case}")), files)
        };
        let ((first, _), (second, second_files)) = (build("first"), build("second"));
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let args: Vec<&str> = common.iter().chain(split).copied().collect();
        let blastdb = format!("{}:{}", first.display(), second.display());
        let (status, stdout, stderr, run) = run_in_long_cwd(
            &dir,
            "makeblastdb",
            &fasta,
            &args,
            Some(Path::new(&blastdb)),
        );
        assert_eq!(
            (status, stdout, stderr),
            (
                Some(2),
                STDOUT_DELETED.replace("3000000000B", size),
                format!("LOSAT database error: Error: File ({missing}) not found.\n")
            ),
            "{case}"
        );
        let mut new_names = names;
        new_names.retain(|name| name != "db.pjs");
        assert_eq!(db_files(&run), new_names, "{case}");
        assert_eq!(db_files(&first), first_left, "{case}");
        assert!(
            still_there(&second, &second_files) == second_files,
            "{case}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259,831-859
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:332-376
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715
/// makeprofiledb in a working directory named `a:b` that holds an old profile database `db`: the
/// look-up splits the search path at the `:` and does not reach that folder, but takes its volumes
/// in place of those of the same names of the other folder's `db` that it finds (makeprofiledb
/// 2.17.0, probes of 2026-12-27, line WQA-LOG). In the cases `blastdb` the other folder is
/// `BLASTDB`'s; in the cases `spelled` it is `a`, which the working directory's path is searched as,
/// and `BLASTDB` is unset. NCBI removes the old volumes of the working directory, writes the
/// "Deleted existing" line, leaves the other folder's volumes and ends with exit status 0.
///
/// `blastdb-1-2` (one volume in both folders, a new database of two; colon-totals): the counts of
/// the new alias file are NCBI's, those of the other folder's database (one sequence of 22
/// residues), which the look-up finds; the new one has 2 sequences and 40 residues. `spelled-1-1`
/// (mp-spelled-colon-old1-oth1-new1). `blastdb-2-1` and `spelled-2-1` (two volumes in both folders,
/// a new database of one; mp-coloncwd-old2-oth2-new1, mp-spelled-colon-old2-oth2-new1): the old
/// `db.pal` stays in the working directory; NCBI removes the other folder's `db.pal`, LOSAT the one
/// in `a` only (PD-LOSAT-NCBI-DEFECTS exception #2082). Else LOSAT gives the same files, messages
/// and exit status.
#[test]
fn makeprofiledb_in_a_folder_with_a_colon_rebuilds_its_own_database() {
    let base = temp_base("colon-cwd-profile");
    let list = two_profiles(&base.0);
    let first = format!("{}\n", list.lines().next().unwrap());
    let list_input = [("l.lst", list.as_bytes())];
    let common = ["-in", "l.lst", "-out", "db"];
    let split = &["-max_smp_vol", "2"][..];
    let one = PROFILE_V5.map(String::from).to_vec();
    let two = two_volumes(&PROFILE_V5, &[]);
    let mut one_and_old_alias = one.clone();
    one_and_old_alias.push("db.pal".to_string());
    one_and_old_alias.sort();
    let created = "Created protein BLAST (alias) database db with 1 sequences\n";
    for (case, old, old_names, other_list, new, stderr, new_names) in [
        ("blastdb-1-2", &[][..], &one, &first, split, created, &two),
        ("spelled-1-1", &[][..], &one, &list, &[][..], "", &one),
        (
            "blastdb-2-1",
            split,
            &two,
            &list,
            &[][..],
            "",
            &one_and_old_alias,
        ),
        (
            "spelled-2-1",
            split,
            &two,
            &list,
            &[][..],
            "",
            &one_and_old_alias,
        ),
    ] {
        let spelled = case.starts_with("spelled");
        let old_args = [&common[..], old, &["-title", "old"]].concat();
        let build = |folder: &str, list: &str| {
            let case = format!("{case}-{folder}");
            let input = [("l.lst", list.as_bytes())];
            let files = old_database(
                &base.0,
                &case,
                "makeprofiledb",
                &input,
                &old_args,
                old_names,
            );
            (base.0.join(format!("old-{case}")), files)
        };
        let (_, own_files) = build("own", &list);
        let (built, other_files) = build("other", other_list);
        let dir = base.0.join(case);
        let cwd = dir.join("a:b");
        std::fs::create_dir_all(&cwd).unwrap();
        for (name, bytes) in with_files(&list_input, &own_files) {
            std::fs::write(cwd.join(name), bytes).unwrap();
        }
        let other = dir.join(if spelled { "a" } else { "other" });
        std::fs::rename(built, &other).unwrap();
        let mut command = losat(&dir);
        if !spelled {
            command.env("BLASTDB", &other);
        }
        let output = command
            .current_dir(&cwd)
            .arg("makeprofiledb")
            .args(common)
            .args(new)
            .output()
            .expect("run losat makeprofiledb");
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).into_owned(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(0),
                "Deleted existing BLAST database with identical name.\n".to_string(),
                stderr.to_string(),
            ),
            "{case}"
        );
        assert_eq!(&db_files(&cwd), new_names, "{case}");
        let mut left = other_files.clone();
        left.retain(|(file, _)| !spelled || file != "db.pal");
        assert!(still_there(&other, &other_files) == left, "{case}");
        if case == "blastdb-1-2" {
            let alias = std::fs::read_to_string(cwd.join("db.pal")).unwrap();
            assert!(alias.ends_with("\nNSEQ 1\nLENGTH 22\n"), "{alias:?}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeblastdb of two volumes with a name from the root, `-out <x>/db`, in a working directory of
/// 4095 bytes that holds volumes `db.00` and `db.01`, `BLASTDB` naming an empty folder
/// (makeblastdb 2.17.0, probe of 2026-12-27, line WQA-LOG, cases rooted-long-old0-new2 and
/// rooted-long-old2-new2): the open of the new database takes the working directory's volumes in
/// place of those that the new alias file names, as `/db.00`, and ends with exit status 2, without
/// a new metadata file, whether `x` held an old database of two volumes or none: the removal looks
/// for the working directory's volumes in the root folder and leaves them. LOSAT gives the same
/// files, messages and exit status.
#[test]
fn makeblastdb_of_a_rooted_name_in_a_long_cwd_takes_the_volumes_there_first() {
    let base = temp_base("long-cwd-rooted-volumes");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let split = ["-in", "in.fa", "-dbtype", "prot", "-max_file_sz", "40B"];
    let old_args = [&split[..], &["-out", "db", "-title", "old"]].concat();
    let two = two_volumes(&["db.phr", "db.pin", "db.psq"], &PROTEIN_V5_TOP);
    let build = |case: &str| old_database(&base.0, case, "makeblastdb", &fasta, &old_args, &two);
    let mut volumes = build("volumes");
    volumes.retain(|(file, _)| file != "db.pal");
    let empty = base.0.join("empty");
    std::fs::create_dir(&empty).unwrap();
    for (case, stdout) in [("old0", STDOUT), ("old2", STDOUT_DELETED)] {
        let x = base.0.join(format!("old-{case}"));
        let mut names = two.clone();
        if case == "old2" {
            build(case);
        } else {
            std::fs::create_dir(&x).unwrap();
            names.retain(|name| name != "db.pjs");
        }
        let name = x.join("db").to_str().unwrap().to_string();
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let (status, out, err, run) = run_in_long_cwd(
            &dir,
            "makeblastdb",
            &with_files(&fasta, &volumes),
            &[&split[..], &["-out", name.as_str()]].concat(),
            Some(&empty),
        );
        let stdout = stdout
            .replace("New DB name:   db\n", &format!("New DB name:   {name}\n"))
            .replace("database named db\n", &format!("database named {name}\n"))
            .replace("3000000000B", "0B");
        let message = "LOSAT database error: Error: File (/db.00.pin) not found.\n";
        assert_eq!(
            (status, out, err),
            (Some(2), stdout, message.to_string()),
            "{case}"
        );
        assert_eq!(db_files(&x), names, "{case}");
        assert!(still_there(&run, &volumes) == volumes, "{case}");
        // The old metadata file stays as it was.
        if case == "old2" {
            let metadata = std::fs::read_to_string(x.join("db.pjs")).unwrap();
            assert!(metadata.contains("\"description\": \"old\","), "{metadata}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1807
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
/// makeblastdb of a name with a double quote (`-out a"b`) in a working directory of 4095 bytes,
/// `BLASTDB` naming a folder with a database of that name (makeblastdb 2.17.0, probes of
/// 2026-12-27, line WQA-LOG, cases quote-long, without an old database, and quote-long-old1, with
/// one of one volume): NCBI splits the name at the quote and finds nothing, so it leaves that
/// folder, writes the "Deleted existing" line for the old database's LMDB files only, and ends with
/// exit status 2 ("No alias or index file found for protein database [a] ..."). LOSAT keeps the
/// folder's database too and ends with that message of the name as it is typed.
#[test]
fn makeblastdb_in_a_long_cwd_keeps_a_database_of_another_folder_with_a_quote_in_its_name() {
    let base = temp_base("long-cwd-otherdb-quote");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let args = ["-in", "in.fa", "-dbtype", "prot", "-out", "a\"b"];
    let other = base.0.join("other");
    std::fs::create_dir(&other).unwrap();
    std::fs::write(other.join("in.fa"), PROBE_PROTEINS).unwrap();
    let built = losat(&base.0)
        .current_dir(&other)
        .arg("makeblastdb")
        .args(args)
        .output()
        .expect("run losat makeblastdb");
    assert_eq!(built.status.code(), Some(0), "{built:?}");
    let files = PROTEIN_V5.map(|name| {
        let file = name.replacen("db", "a\"b", 1);
        let bytes = std::fs::read(other.join(&file)).unwrap();
        (file, bytes)
    });
    let message = format!(
        "LOSAT database error: No alias or index file found for protein database [a\"b] in search \
         path [:{}:]. Please verify the spelling of the BLAST database and its molecule type.\n",
        other.display()
    );
    for (case, old, stdout) in [
        ("old0", &[][..], STDOUT),
        ("old1", &files[..], STDOUT_DELETED),
    ] {
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let inputs = with_files(&fasta, old);
        let (status, out, err, _run) =
            run_in_long_cwd(&dir, "makeblastdb", &inputs, &args, Some(&other));
        let stdout = stdout
            .replace("New DB name:   db\n", "New DB name:   a\"b\n")
            .replace("database named db\n", "database named a\"b\n");
        assert_eq!(
            (status, out, err),
            (Some(2), stdout, message.clone()),
            "{case}"
        );
        assert!(still_there(&other, &files) == files, "{case}");
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-27 09:08 JST 「推奨通り」: Q-DELDB-LONG3B=A)
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG2=A)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
/// A build of one volume in a working directory of 4095 bytes over an old database `db` of one
/// volume, `BLASTDB` being `.`, for the kinds of database that
/// `makeblastdb_in_a_long_cwd_removes_the_one_volume_database_that_blastdb_dot_finds` does not
/// have (NCBI 2.17.0, probes of 2026-12-27, line WQA-LOG items L3-O3 and L3-O4, cases
/// mkp-v4-v5-dot, nucl-v4ids-dot and hash-v5-dot). NCBI removes none of the old volume files: a
/// profile database of version 4 built again at version 5 keeps `db.psd` and `db.psi`, a
/// nucleotide one of version 4 with `-parse_seqids` `db.nog`, `db.nsd` and `db.nsi` (both without
/// the "Deleted existing" line), and a protein one with `-hash_index` `db.phd`, `db.phi` and
/// `db.pog`; makeblastdb then ends with exit status 2 (`File (/db.nin) not found.`,
/// `/db.pin`), makeprofiledb with 0. LOSAT removes the whole old database, writes the line and
/// ends with exit status 0. The test pins LOSAT's behaviour (no fail-before).
#[test]
fn an_old_database_of_every_kind_that_blastdb_dot_finds_is_removed_whole() {
    let base = temp_base("long-cwd-dot-kinds");
    let list = two_profiles(&base.0);
    let profiles = ("l.lst", list.as_bytes());
    let nucleotide_deleted = STDOUT_DELETED
        .replace("Sequence type: Protein\n", "Sequence type: Nucleotide\n")
        .replace("existing Protein BLAST", "existing Nucleotide BLAST");
    let v4: &[&str] = &["-blastdb_version", "4"];
    for (case, program, input, dbtype, old, old_names, new, new_names, expected_stdout, totals) in [
        (
            "profile-v4-v5",
            "makeprofiledb",
            profiles,
            "prot",
            v4,
            &PROFILE_V4[..],
            &[][..],
            &PROFILE_V5[..],
            "Deleted existing BLAST database with identical name.\n".to_string(),
            "40 total residues",
        ),
        (
            "nucleotide-ids-v4",
            "makeblastdb",
            ("in.fa", PROBE_BASES.as_bytes()),
            "nucl",
            &["-blastdb_version", "4", "-parse_seqids"][..],
            &[
                "db.nhr", "db.nin", "db.njs", "db.nog", "db.nsd", "db.nsi", "db.nsq",
            ][..],
            v4,
            &["db.nhr", "db.nin", "db.njs", "db.nsq"][..],
            nucleotide_deleted,
            "60 total bases",
        ),
        (
            "protein-hash",
            "makeblastdb",
            ("in.fa", PROBE_PROTEINS.as_bytes()),
            "prot",
            &["-hash_index"][..],
            &[
                "db.pdb", "db.phd", "db.phi", "db.phr", "db.pin", "db.pjs", "db.pog", "db.pot",
                "db.psq", "db.ptf", "db.pto",
            ][..],
            &[][..],
            &PROTEIN_V5[..],
            STDOUT_DELETED.to_string(),
            "60 total residues",
        ),
    ] {
        let mut common = vec!["-in", input.0, "-out", "db"];
        if program == "makeblastdb" {
            common.extend(["-dbtype", dbtype]);
        }
        let old_args = [&common[..], old, &["-title", "old"]].concat();
        let names: Vec<String> = old_names.iter().map(|name| name.to_string()).collect();
        let files = old_database(&base.0, case, program, &[input], &old_args, &names);
        let dir = base.0.join(case);
        std::fs::create_dir(&dir).unwrap();
        let (status, stdout, stderr, run) = run_in_long_cwd(
            &dir,
            program,
            &with_files(&[input], &files),
            &[&common[..], new].concat(),
            Some(Path::new(".")),
        );
        assert_eq!(
            (status, stdout, stderr),
            (Some(0), expected_stdout, String::new()),
            "{case}"
        );
        // NCBI also leaves the old index files named above.
        assert_eq!(db_files(&run), new_names, "{case}");
        let text = info(&dir, &run, dbtype, case);
        let head = format!("Database: {}\n\t2 sequences; {totals}\n", input.0);
        assert!(text.starts_with(&head), "{case}: {text:?}");
    }
}

// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-29 01:58 JST 「推奨通り」: Q-DELDB-LONG4=A)
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-25 11:03 JST: Q-DELDB-LONG2=A)
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1590
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
/// An old version 5 database `db` of one volume built again as two in a working directory of 4095
/// bytes, `BLASTDB` being `.` (NCBI 2.17.0, probe of 2026-12-27, line WQA-LOG, cases
/// mb-approved-.-old1-new2 and mp-approved-.-old1-new2). NCBI leaves the old `db.phr`, `db.pin`
/// and `db.psq` beside the new volumes, which do not write over them; LOSAT removes them.
/// makeblastdb of NCBI ends with exit status 2 (`File (/db.00.pin) not found.`) and the old
/// metadata file, LOSAT with 0 and a new one (Q-DELDB-LONG2); makeprofiledb of both ends with exit
/// status 2 and the same message. The test pins LOSAT's behaviour (no fail-before).
#[test]
fn an_old_database_of_one_volume_that_blastdb_dot_finds_is_removed_for_two_volumes() {
    let base = temp_base("long-cwd-dot-one-to-two");
    let dot = Some(Path::new("."));

    let case = "makeblastdb";
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let common = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];
    let files = old_database(
        &base.0,
        case,
        case,
        &fasta,
        &[&common[..], &["-title", "old"]].concat(),
        &PROTEIN_V5.map(String::from),
    );
    let dir = base.0.join(case);
    std::fs::create_dir(&dir).unwrap();
    let (status, stdout, stderr, run) = run_in_long_cwd(
        &dir,
        case,
        &with_files(&fasta, &files),
        &[&common[..], &["-max_file_sz", "40B"]].concat(),
        dot,
    );
    let expected_stdout = STDOUT_DELETED.replace("size: 3000000000B\n", "size: 0B\n");
    assert_eq!(
        (status, stdout, stderr),
        (Some(0), expected_stdout, String::new())
    );
    // NCBI also leaves `db.phr`, `db.pin` and `db.psq`.
    assert_eq!(
        db_files(&run),
        two_volumes(&["db.phr", "db.pin", "db.psq"], &PROTEIN_V5_TOP)
    );
    let metadata = std::fs::read_to_string(run.join("db.pjs")).unwrap();
    assert!(
        metadata.contains("\"description\": \"in.fa\",")
            && metadata.contains("\"number-of-volumes\": 2,"),
        "{metadata}"
    );

    let case = "makeprofiledb";
    let list = two_profiles(&base.0);
    let list_input = [("l.lst", list.as_bytes())];
    let common = ["-in", "l.lst", "-out", "db"];
    let files = old_database(
        &base.0,
        case,
        case,
        &list_input,
        &[&common[..], &["-title", "old"]].concat(),
        &PROFILE_V5.map(String::from),
    );
    let dir = base.0.join(case);
    std::fs::create_dir(&dir).unwrap();
    let (status, stdout, stderr, run) = run_in_long_cwd(
        &dir,
        case,
        &with_files(&list_input, &files),
        &[&common[..], &["-max_smp_vol", "2"]].concat(),
        dot,
    );
    assert_eq!(
        (status, stdout, stderr),
        (
            Some(2),
            "Deleted existing BLAST database with identical name.\n".to_string(),
            "Error: ERROR: BLASTDB alias file creation failed.  Some referenced files may be missing\n"
                .to_string(),
        )
    );
    // NCBI also leaves `db.phr`, `db.pin` and `db.psq`.
    assert_eq!(db_files(&run), TWO_VOLUMES_FAILED);
}

// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-29 01:58 JST 「推奨通り」: Q-DELDB-LONG4=A)
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1296-1310
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:255-259,831-859
/// makeblastdb in a working directory of 4095 bytes with `[BLAST] BLASTDB=.` in `~/.ncbirc` and
/// `BLASTDB` naming another folder that holds a database `db` (makeblastdb 2.17.0, probe of
/// 2026-12-27, line WQA-LOG, cases mb-prot-v5-rc-old0-oth1-new1, -old1-oth2-new1 and
/// -old2-oth2-new1). The removal takes the other folder's volumes where the working directory
/// holds none of their names, so the open of the new database goes on to the `.`. NCBI then ends
/// with "File (/db.pin) not found.", exit status 2 and no new metadata file; LOSAT with exit
/// status 0 and a `db.pjs` of the new build. With two volumes in both folders built again as one,
/// both end with exit status 2 and keep the old `db.pjs`, NCBI with "File (/db.01.pin) not
/// found.", LOSAT with the message below. The test pins LOSAT's behaviour (no fail-before).
#[test]
fn a_blastdb_dot_of_the_registry_file_after_a_folder_with_the_database() {
    let base = temp_base("long-cwd-registry-otherdb");
    let fasta = [("in.fa", PROBE_PROTEINS.as_bytes())];
    let common = ["-in", "in.fa", "-dbtype", "prot", "-out", "db"];
    let one = PROTEIN_V5.map(String::from).to_vec();
    let two = two_volumes(&["db.phr", "db.pin", "db.psq"], &PROTEIN_V5_TOP);
    let build = |tag: &str, volumes: usize| {
        let split: &[&str] = if volumes == 2 {
            &["-max_file_sz", "40B"]
        } else {
            &[]
        };
        old_database(
            &base.0,
            tag,
            "makeblastdb",
            &fasta,
            &[&common[..], &["-title", "old"], split].concat(),
            if volumes == 2 { &two } else { &one },
        )
    };
    let missing = "LOSAT database error: Could not find volume or alias file (db.00) referenced \
                   in alias file (./db).\n";
    for (case, old, other, status, stderr, description) in [
        ("old0-oth1", 0, 1, 0, "", "in.fa"),
        ("old1-oth2", 1, 2, 0, "", "in.fa"),
        ("old2-oth2", 2, 2, 2, missing, "old"),
    ] {
        build(&format!("{case}-other"), other);
        let files = if old == 0 {
            Vec::new()
        } else {
            build(&format!("{case}-cwd"), old)
        };
        let folder = base.0.join(format!("old-{case}-other"));
        let dir = dot_registry_home(&base.0, case);
        let (got_status, stdout, got_stderr, run) = run_in_long_cwd(
            &dir,
            "makeblastdb",
            &with_files(&fasta, &files),
            &common,
            Some(&folder),
        );
        assert_eq!(
            (got_status, stdout, got_stderr),
            (Some(status), STDOUT_DELETED.to_string(), stderr.to_string()),
            "{case}"
        );
        // NCBI writes no metadata file: none is there in the first case, the old one in the others.
        let metadata = std::fs::read_to_string(run.join("db.pjs")).unwrap();
        assert!(
            metadata.contains(&format!("\"description\": \"{description}\",")),
            "{case}: {metadata}"
        );
        if status == 0 {
            assert_eq!(db_files(&run), PROTEIN_V5, "{case}");
        }
        // The other folder's files, the same in both programs.
        let left: Vec<String> = match (old, other) {
            (2, 2) => two
                .iter()
                .filter(|name| *name != "db.pal")
                .cloned()
                .collect(),
            (_, 2) => PROTEIN_V5_TOP.map(String::from).to_vec(),
            _ => ["db.pdb", "db.pot", "db.ptf", "db.pto"]
                .map(String::from)
                .to_vec(),
        };
        assert_eq!(db_files(&folder), left, "{case}");
    }
}
