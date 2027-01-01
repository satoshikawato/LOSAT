//! `losat makeblastdb` where an output file cannot be created or written, where the last
//! sequence has a duplicate id, where the removal of the old database deletes a link that
//! `BLASTDB` goes through, and where `-logfile` names a file of a database on the search path
//! that has the name of a relative `-out`, against the files and messages of makeblastdb 2.17.0
//! (the official Linux x64 release; probes of 2026-11-12, `sw8/mkdb3` of the SWEBOK line, and of
//! 2026-12-08).
//!
//! makeblastdb writes every output file through an `ofstream` it never tests: a file that
//! cannot be opened (a directory of its name that the removal of the old database cannot
//! delete, because it holds a directory that cannot be read) or written (a link to `/dev/full`)
//! is written to nowhere and the build goes on (LOSAT's build too, which then ends with LOSAT's
//! text of a failed write, `BLAST failed to write output`, and exit status 6 where it would end
//! with 0: line RG's RGCUT-1, the Owner's answer 「Q-RGCUT=A」 of 2026-12-04). The volume file under
//! its numbered name is renamed whatever it is (a directory, a link). The database is then opened:
//! a missing index file or alias file ends with the reader's message and exit status 2, any other
//! missing file is left out of the metadata. The metadata file is the one stream whose failure is
//! reported, by NCBI's serializer when it is destroyed; a flush that fails ends with exit status 6.
//! A duplicate id in the last sequence is found when the close publishes it: the files of the
//! build are removed, then the writer's destructors write the lookup files and the files a
//! volume makes when it closes.
//!
//! Each case runs the `losat` binary in a directory of its own, with the setup of the case made
//! before it. A case lists the top-level entries of the output directory with their sizes
//! (`name:size`, a directory `name/`, a link `name@`); the files that hold the build's date
//! (`.pin`, `.nin`, `.pjs`, `.njs`, `.pal`, `.nal`) have a size that depends on the time of day
//! (`*`). The cases of many volumes list the difference from the same build without the setup:
//! `+entry` added, `-name` gone, `~entry` changed.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:196-221
//! (`Create`, `Write`), c++/src/app/blastdb/makeblastdb.cpp:1296-1318 (the metadata file),
//! c++/src/objtools/blast/seqdb_writer/writedb_impl.cpp:100-108 (`~CWriteDB_Impl`).

// The frozen files and messages are those of the Linux x64 release: the LMDB files follow the
// host's page size (`Platform`), and the search path of a message is the run directory as the
// child process sees it.
#![cfg(target_os = "linux")]

use std::collections::BTreeMap;

use crate::support::dbfiles::{delta, entries_text, many, undated_log, Entry};
use crate::support::losat;
use crate::support::temp::{empty_home, registry_value, SYSTEM_WIDE_REGISTRY};
use crate::support::unreadable::{blocked, running_as_root, RestoredDir};

// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
/// Proteins with a GI, a trace id and an accession (the probe's `RICH_P`).
const RICH_P: &str = ">gi|1001|ref|NP_000001.1| alpha\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV\n>gnl|ti|12345 trace one\nMVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNA\n>sp|P55555|CCC_HUMAN Gamma\nMSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGRRQPIPKARR\n";
/// Three proteins whose last one repeats the id of the second.
const DUP_END: &str = ">a\nMKTAYIAKQ\n>b\nMKTAYIAKR\n>b\nMKTAYIAKS\n";

const LOG_3: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n";
const LOG_130: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <D>/db\nNew DB title:  in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 0B\nAdding sequences from FASTA; added 130 sequences in <S> seconds.\n\n\n";
const NO_INDEX: &str = "LOSAT database error: No alias or index file found for protein database [<D>/db] in search path [<C>::]. Please verify the spelling of the BLAST database and its molecule type.\n";

/// The kinds of build: the arguments and the input.
#[derive(Clone, Copy)]
enum Kind {
    /// Protein, `-parse_seqids -hash_index`, version 5, `RICH_P`.
    P5,
    /// `P5` with `-blastdb_version 4`.
    P4,
    /// `P5` with `DUP_END`.
    P5Dup,
    /// `P4` with `DUP_END`.
    P4Dup,
    /// 130 proteins, `-parse_seqids -max_file_sz 2000B`: 6 volumes.
    Six,
    /// 130 proteins, `-parse_seqids -max_file_sz 100B`: 130 volumes.
    Many,
}

#[derive(Clone, Copy)]
enum Setup {
    /// A directory that holds a directory that cannot be read (its removal fails).
    Blocked(&'static str),
    /// A symbolic link to `/dev/full`.
    Full(&'static str),
    None,
}

/// LOSAT's text of a failed write (`cli::NativeError::write_failure`).
const FAILED_WRITE: &str = "BLAST failed to write output\n";

struct Case {
    name: &'static str,
    kind: Kind,
    setup: Setup,
    status: i32,
    stdout: &'static str,
    stderr: &'static str,
    /// The entries of the output directory, or their difference from a build without the setup.
    files: &'static str,
}

const CASES: &[Case] = &[
    // The index file under its numbered name cannot be created: the directory is renamed to
    // `db.pin` and the database cannot be opened.
    Case {
        name: "b_p5_00pin",
        kind: Kind::P5,
        setup: Setup::Blocked("db.00.pin"),
        status: 2,
        stdout: LOG_3,
        stderr: NO_INDEX,
        files: "db.pdb:32768 db.phd:37 db.phi:65 db.phr:221 db.pin/ db.pnd:8 db.pni:52 db.pog:44 db.pos:60 db.pot:44 db.psq:214 db.ptf:16384 db.pto:16",
    },
    // The header file cannot be created: the database opens and its metadata leaves it out
    // (NCBI: exit status 0, no message).
    Case {
        name: "b_p5_00phr",
        kind: Kind::P5,
        setup: Setup::Blocked("db.00.phr"),
        status: 6,
        stdout: LOG_3,
        stderr: FAILED_WRITE,
        files: "db.pdb:32768 db.phd:37 db.phi:65 db.phr/ db.pin:* db.pjs:* db.pnd:8 db.pni:52 db.pog:44 db.pos:60 db.pot:44 db.psq:214 db.ptf:16384 db.pto:16",
    },
    Case {
        name: "b_p4_00psi",
        kind: Kind::P4,
        setup: Setup::Blocked("db.00.psi"),
        status: 6,
        stdout: LOG_3,
        stderr: FAILED_WRITE,
        files: "db.phd:37 db.phi:65 db.phr:221 db.pin:* db.pjs:* db.pnd:8 db.pni:52 db.pog:44 db.psd:62 db.psi/ db.psq:214",
    },
    Case {
        name: "b_p5_pos",
        kind: Kind::P5,
        setup: Setup::Blocked("db.pos"),
        status: 6,
        stdout: LOG_3,
        stderr: FAILED_WRITE,
        files: "db.pdb:32768 db.phd:37 db.phi:65 db.phr:221 db.pin:* db.pjs:* db.pnd:8 db.pni:52 db.pog:44 db.pos/ db.pot:44 db.psq:214 db.ptf:16384 db.pto:16",
    },
    // The metadata file cannot be created: the serializer reports the write fault at the end
    // of the text (479 bytes) and makeblastdb ends with exit status 0 (LOSAT: 6).
    Case {
        name: "b_p5_pjs",
        kind: Kind::P5,
        setup: Setup::Blocked("db.pjs"),
        status: 6,
        stdout: LOG_3,
        stderr: "Error: (802.5) [makeblastdb] CObjectOStream: error at byte 479: stack is empty: write fault\nBLAST failed to write output\n",
        files: "db.pdb:32768 db.phd:37 db.phi:65 db.phr:221 db.pin:* db.pjs/ db.pnd:8 db.pni:52 db.pog:44 db.pos:60 db.pot:44 db.psq:214 db.ptf:16384 db.pto:16",
    },
    // The duplicate id of the last sequence: the files of the build are removed, then the
    // destructors write the `.pot`, `.pto` and `.pos` files, commit `.ptf`, and close the volume,
    // whose ISAM and OID to GI files are made under its numbered name.
    Case {
        name: "d_p5_end",
        kind: Kind::P5Dup,
        setup: Setup::None,
        status: 1,
        stdout: LOG_3,
        stderr: "LOSAT database creation error: Error: Duplicate seq_ids are found: \nLCL|B\n\n",
        files: "db.00.phd:26 db.00.phi:65 db.00.pog:40 db.pos:28 db.pot:32 db.ptf:16384 db.pto:12",
    },
    Case {
        name: "d_p4_end",
        kind: Kind::P4Dup,
        setup: Setup::None,
        status: 1,
        stdout: LOG_3,
        stderr: "LOSAT database creation error: Error: Duplicate seq_ids are found: \nLCL|B\n\n",
        files: "db.00.phd:26 db.00.phi:65 db.00.pog:40 db.00.psd:24 db.00.psi:56",
    },
    // The alias file of several volumes cannot be created.
    Case {
        name: "b_m2_pal",
        kind: Kind::Six,
        setup: Setup::Blocked("db.pal"),
        status: 2,
        stdout: LOG_130,
        stderr: NO_INDEX,
        files: "~db.pal/ -db.pjs",
    },
    Case {
        name: "b_m2_00pin",
        kind: Kind::Six,
        setup: Setup::Blocked("db.00.pin"),
        status: 2,
        stdout: LOG_130,
        stderr: "LOSAT database error: Could not find volume or alias file (db.00) referenced in alias file (<D>/db).\n",
        files: "~db.00.pin/ -db.pjs",
    },
    // A metadata text of more than 4096 bytes fails at the serializer's first write.
    Case {
        name: "b_m_pjs",
        kind: Kind::Many,
        setup: Setup::Blocked("db.pjs"),
        status: 6,
        stdout: LOG_130,
        stderr: "Error: (802.5) [makeblastdb] CObjectOStream: error at byte 4096: stack is empty: write fault\nBLAST failed to write output\n",
        files: "~db.pjs/",
    },
];

/// The cases on a device that takes no byte (Linux only).
const FULL_CASES: &[Case] = &[
    // The flush of `COStreamBuffer::Flush` fails: `eFlush` ends makeblastdb with exit status 6
    // after the serializer's report.
    Case {
        name: "f_p5_pjs",
        kind: Kind::P5,
        setup: Setup::Full("db.pjs"),
        status: 6,
        stdout: LOG_3,
        stderr: "Error: (802.5) [makeblastdb] CObjectOStream: error at byte 479: stack is empty: cannot close output stream\nError: (CIOException::eFlush) [makeblastdb] COStreamBuffer::Flush: failed\nError: (CSerialException::eIoError) [makeblastdb] byte 479: cannot close output stream\nError: (802.4) [makeblastdb] Cannot close serializing output stream (CSerialException::eIoError) byte 479: cannot close output stream\nBLAST failed to write output: COStreamBuffer::Flush: failed\n",
        files: "db.pdb:32768 db.phd:37 db.phi:65 db.phr:221 db.pin:* db.pjs@ db.pnd:8 db.pni:52 db.pog:44 db.pos:60 db.pot:44 db.psq:214 db.ptf:16384 db.pto:16",
    },
    // The link under the numbered name is renamed as the link: `db.pin` is not a file.
    Case {
        name: "f_p5_00pin",
        kind: Kind::P5,
        setup: Setup::Full("db.00.pin"),
        status: 2,
        stdout: LOG_3,
        stderr: NO_INDEX,
        files: "db.pdb:32768 db.phd:37 db.phi:65 db.phr:221 db.pin@ db.pnd:8 db.pni:52 db.pog:44 db.pos:60 db.pot:44 db.psq:214 db.ptf:16384 db.pto:16",
    },
    // The first 4096 bytes fit the stream's buffer; the next 4096 do not, and their write fails
    // (NCBI: exit status 0).
    Case {
        name: "f_m_pjs",
        kind: Kind::Many,
        setup: Setup::Full("db.pjs"),
        status: 6,
        stdout: LOG_130,
        stderr: "Error: (802.5) [makeblastdb] CObjectOStream: error at byte 8192: stack is empty: write fault\nBLAST failed to write output\n",
        files: "~db.pjs@",
    },
];

struct Outcome {
    status: i32,
    stdout: String,
    stderr: String,
    entries: BTreeMap<String, Entry>,
}

fn run(case_name: &str, kind: Kind, setup: Setup) -> Outcome {
    let tmp = RestoredDir::new(&format!("losat-mkdb-streams-{case_name}"));
    let d = tmp.join("d");
    std::fs::create_dir(&d).unwrap();
    let mut args = vec!["-dbtype", "prot", "-parse_seqids"];
    let input = match kind {
        Kind::P5 | Kind::P4 => RICH_P.to_string(),
        Kind::P5Dup | Kind::P4Dup => DUP_END.to_string(),
        Kind::Six | Kind::Many => many(),
    };
    match kind {
        Kind::P5 | Kind::P5Dup => args.push("-hash_index"),
        Kind::P4 | Kind::P4Dup => args.extend(["-hash_index", "-blastdb_version", "4"]),
        Kind::Six => args.extend(["-max_file_sz", "2000B"]),
        Kind::Many => args.extend(["-max_file_sz", "100B"]),
    }
    std::fs::write(tmp.join("in.fa"), input).unwrap();
    match setup {
        Setup::Blocked(name) => blocked(&d.join(name)),
        Setup::Full(name) => std::os::unix::fs::symlink("/dev/full", d.join(name)).unwrap(),
        Setup::None => {}
    }
    let mut command = losat();
    command.env_remove("LOSAT_BLASTX_WORKER_LOG");
    command.current_dir(&*tmp);
    // `$HOME/.ncbirc` is read like the one of the current directory: it would change the
    // search path that the messages name.
    empty_home(&mut command, &tmp);
    command
        .arg("makeblastdb")
        .args(["-in", "in.fa"])
        .args(&args)
        .arg("-out")
        .arg(d.join("db"));
    let output = command.output().expect("run losat makeblastdb");
    let mask = |bytes: &[u8]| {
        masked(
            &String::from_utf8_lossy(bytes),
            d.to_str().unwrap(),
            tmp.to_str().unwrap(),
        )
    };
    let mut entries = BTreeMap::new();
    for entry in std::fs::read_dir(&d).unwrap().map_while(Result::ok) {
        let meta = std::fs::symlink_metadata(entry.path()).unwrap();
        let kind = if meta.file_type().is_symlink() {
            Entry::Link
        } else if meta.is_dir() {
            Entry::Dir
        } else {
            Entry::File(meta.len())
        };
        entries.insert(entry.file_name().to_string_lossy().into_owned(), kind);
    }
    Outcome {
        status: output.status.code().unwrap_or(-1),
        stdout: mask(&output.stdout),
        stderr: mask(&output.stderr),
        entries,
    }
}

/// The time, the seconds, the output directory and the run directory of a message masked.
fn masked(text: &str, d: &str, c: &str) -> String {
    undated_log(&text.replace(d, "<D>").replace(c, "<C>"))
}

fn check<'a>(cases: impl IntoIterator<Item = &'a Case>) {
    let mut failures = Vec::new();
    for case in cases {
        let outcome = run(case.name, case.kind, case.setup);
        let files = if matches!(case.kind, Kind::Six | Kind::Many) {
            let clean = run(&format!("{}-clean", case.name), case.kind, Setup::None);
            delta(&outcome.entries, &clean.entries)
        } else {
            entries_text(&outcome.entries)
        };
        let got = (outcome.status, outcome.stdout, outcome.stderr, files);
        let want = (
            case.status,
            case.stdout.to_string(),
            // NCBI's text in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            losat::wording::losat_text(case.stderr).into_owned(),
            case.files.to_string(),
        );
        if got != want {
            failures.push(format!("{}:\n  got  {got:?}\n  want {want:?}", case.name));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn makeblastdb_output_files_that_cannot_be_created_end_as_makeblastdb_ends() {
    // Root reads any directory: the cases that need an unreadable one are skipped then.
    let root = running_as_root();
    if root {
        eprintln!("cases with an unreadable directory skipped (running as root)");
    }
    check(
        CASES
            .iter()
            .filter(|case| !(root && matches!(case.setup, Setup::Blocked(_)))),
    );
}

#[test]
fn makeblastdb_output_files_on_a_full_device_end_as_makeblastdb_ends() {
    check(FULL_CASES);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1114,1133
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:640-646
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbatlas.cpp:101-104
/// `-input_type blastdb` with `BLASTDB` through a link named as a file of the output database
/// (`<out>.pos`, an LMDB file of a protein database, which the removal of the old database
/// deletes whatever it is) to the folder of the input. The reader of the input makes its search
/// path after the removal, so the path no longer follows the link and the input is not found:
/// makeblastdb 2.17.0 (probe of 2026-12-08, line WQA-LOG) ends with exit status 2 and the message
/// below, and makes no database. With `-logfile` the message goes to the log.
#[test]
fn makeblastdb_makes_the_search_path_of_its_input_after_it_removes_the_old_database() {
    const NOT_FOUND: &str = "Error: [makeblastdb] Unable to open input indb as BLAST db\nBLAST Database error: No alias or index file found for protein database [indb] in search path [<C>/cwd:<C>/w/out.pos:]. Please verify the spelling of the BLAST database and its molecule type.\n";
    let not_found = losat::wording::losat_text(NOT_FOUND).into_owned();
    for logfile in [false, true] {
        let tmp = RestoredDir::new(&format!(
            "losat-mkdb-streams-search-after-removal-{logfile}"
        ));
        let c = tmp.to_str().unwrap();
        for dir in ["src", "w", "cwd"] {
            std::fs::create_dir(tmp.join(dir)).unwrap();
        }
        std::fs::write(tmp.join("in.fa"), RICH_P).unwrap();
        let mut input = losat();
        input.current_dir(&*tmp);
        empty_home(&mut input, &tmp);
        input
            .arg("makeblastdb")
            .args(["-in", "in.fa", "-dbtype", "prot", "-out"])
            .arg(tmp.join("src").join("indb"));
        let built = input.output().expect("run losat makeblastdb");
        assert_eq!(built.status.code(), Some(0), "{built:?}");
        std::os::unix::fs::symlink(tmp.join("src"), tmp.join("w").join("out.pos")).unwrap();

        let mut command = losat();
        command.current_dir(tmp.join("cwd"));
        empty_home(&mut command, &tmp);
        command
            .arg("makeblastdb")
            .args(["-input_type", "blastdb", "-in", "indb"])
            .args(["-dbtype", "prot", "-title", "t", "-out"])
            .arg(tmp.join("w").join("out"));
        if logfile {
            command.arg("-logfile").arg(tmp.join("mk.log"));
        }
        command.env("BLASTDB", tmp.join("w").join("out.pos"));
        let output = command.output().expect("run losat makeblastdb");
        let stderr = String::from_utf8_lossy(&output.stderr).replace(c, "<C>");
        let left: Vec<_> = std::fs::read_dir(tmp.join("w"))
            .unwrap()
            .map_while(Result::ok)
            .map(|entry| entry.file_name())
            .collect();
        assert_eq!(output.status.code(), Some(2), "{logfile}: {stderr}");
        assert!(left.is_empty(), "{logfile}: {left:?}");
        if logfile {
            assert_eq!(stderr, "");
            let log = std::fs::read_to_string(tmp.join("mk.log")).unwrap();
            let log = log.replace(c, "<C>");
            assert!(log.ends_with(&not_found), "{log}");
        } else {
            assert_eq!(stderr, not_found);
        }
    }
}

/// makeblastdb removes the old database and opens the new one under the absolute name that its
/// build makes of `-out` (`CDirEntry::CreateAbsolutePath`), so a relative `-out` names the
/// database of the current directory only. A database of the same name on the search path
/// (`BLASTDB`, or the directory of the registry's `[BLAST] BLASTDB`) is not read: makeblastdb
/// 2.17.0 (probe of 2026-12-08, line WQA-LOG) with a `-logfile` that names its index file or its
/// alias file appends the log to that file, builds the database in the current directory and ends
/// with exit status 0. LOSAT's check of `-logfile` takes the build's absolute name and so does not
/// count that file as one the run reads.
#[test]
fn makeblastdb_reads_no_database_of_a_relative_out_s_name_on_the_search_path() {
    const LOG: &str = "\n\nBuilding a new DB, current time: <T>\nNew DB name:   <C>/c/nr\nNew DB title:  <C>/in.fa\nSequence type: Protein\nKeep MBits: T\nMaximum file size: 3000000000B\nAdding sequences from FASTA; added 3 sequences in <S> seconds.\n\n\n";
    for (case, log_name, registry) in [
        ("index", "nr.pin", false),
        ("alias", "nr.pal", false),
        ("registry", "nr.pin", true),
    ] {
        let tmp = RestoredDir::new(&format!("losat-mkdb-streams-relative-out-{case}"));
        let (db, c) = (tmp.join("db"), tmp.join("c"));
        std::fs::create_dir(&db).unwrap();
        std::fs::create_dir(&c).unwrap();
        std::fs::write(tmp.join("in.fa"), RICH_P).unwrap();
        // The database on the search path: a volume `nr`, or an alias file `nr.pal` of the volume
        // `nrv`.
        let volume = if log_name == "nr.pal" { "nrv" } else { "nr" };
        let mut build = losat();
        build.current_dir(&*tmp);
        empty_home(&mut build, &tmp);
        build
            .arg("makeblastdb")
            .args(["-in", "in.fa", "-dbtype", "prot", "-out"])
            .arg(db.join(volume));
        let built = build.output().expect("run losat makeblastdb");
        assert_eq!(built.status.code(), Some(0), "{case}: {built:?}");
        if log_name == "nr.pal" {
            std::fs::write(db.join("nr.pal"), "#\nTITLE t\nDBLIST nrv\n").unwrap();
        }
        let before = std::fs::read(db.join(log_name)).unwrap();

        let mut command = losat();
        command.current_dir(&c);
        empty_home(&mut command, &tmp);
        command
            .arg("makeblastdb")
            .arg("-in")
            .arg(tmp.join("in.fa"))
            .args(["-dbtype", "prot", "-out", "nr", "-logfile"])
            .arg(db.join(log_name));
        if registry {
            let ncbirc = format!("[BLAST]\nBLASTDB={}\n", registry_value(&db));
            std::fs::write(c.join(SYSTEM_WIDE_REGISTRY), ncbirc).unwrap();
        } else {
            command.env("BLASTDB", &db);
        }
        let output = command.output().expect("run losat makeblastdb");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{case}: {stderr}");
        assert_eq!(stderr, "", "{case}");
        assert!(output.stdout.is_empty(), "{case}: {:?}", output.stdout);
        let after = std::fs::read(db.join(log_name)).unwrap();
        assert!(
            after.starts_with(&before),
            "{case}: {log_name} was replaced"
        );
        let log = masked(
            &String::from_utf8_lossy(&after[before.len()..]),
            db.to_str().unwrap(),
            tmp.to_str().unwrap(),
        );
        assert_eq!(log, LOG, "{case}");
        assert!(
            c.join("nr.pin").is_file(),
            "{case}: no database in the current directory"
        );
        assert!(
            db.join(format!("{volume}.psq")).is_file(),
            "{case}: {volume}.psq removed"
        );
    }
}
