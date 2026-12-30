//! `losat makeblastdb` over an existing protein database of the output's name, in the two cases
//! where LOSAT's removal of the old database (`DeleteBlastDb`, `delete_blast_db`) departs from
//! makeblastdb 2.17.0 (the official Linux x64 release; probe P-DELDB of 2026-12-22, line WQA-LOG
//! item D41OA-B4): PD-LOSAT-NCBI-DEFECTS exceptions #2199 and #2199-2. LOSAT finds the old
//! database as one name, its volumes beside its alias file, and removes it whole; the build ends
//! with exit status 0, the output's folder holds the files of the new database only, the new
//! database opens, and no file outside that folder changes. A space typed in `-out` itself is
//! refused at the option check by both, before anything is removed (`writedb::tests`,
//! `an_output_name_with_a_space_is_refused`): not a departure. A fresh build in such a folder, with
//! no old database, ends with exit status 0 and its metadata file, where NCBI ends with exit
//! status 2 and none (exception #2199 since the Owner's answer of 2026-12-24, Q-DELDB-FRESH=A).
//!
//! The inputs are those of the probe: `fasta` makes the sequences of its script, A (3 of 600
//! residues: one volume, or three with `-max_file_sz 1KB`), B (2 of 100), C (2 of 60) and O (3 of
//! 700). Linux only, where the probe ran: a folder name with `"` is not valid on Windows.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
//! (`DeleteBlastDb`), :1040-1058 (`CSeqDB::FindVolumePaths`),
//! c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:85-123 (the alias node of the name, which
//! tokenizes it with `x_Tokenize` and resolves the pieces), :249-320 (`x_ResolveNames`),
//! :831-849 (`x_ExpandAliases`: a volume of the working directory first, then the one beside
//! the alias file),
//! c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803 (`SeqDB_SplitQuoted`).
#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

mod temp_support;
use temp_support::{empty_home, unique_dir, TempPath};

/// The files of a new database of one volume of the protein input.
const NEW_FILES: [&str; 8] = [
    "db.pdb", "db.phr", "db.pin", "db.pjs", "db.pot", "db.psq", "db.ptf", "db.pto",
];

/// The sequences that the probe's script writes: `count` of `length` residues, named `<tag><i>`.
fn fasta(tag: char, count: usize, length: usize) -> String {
    const RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut text = String::new();
    for i in 0..count {
        text.push_str(&format!(">{tag}{i} {tag}\n"));
        text.extend(
            (0..length)
                .map(|j| RESIDUES[(j * (i + 3) + j / 7 + j / 3 + tag as usize) % 20] as char),
        );
        text.push('\n');
    }
    text
}

/// The nucleotide sequences that probe P-D41OA-O1's script writes: `count` of `length` bases,
/// named `N<i>`.
fn nucleotides(count: usize, length: usize) -> String {
    let mut text = String::new();
    for i in 0..count {
        text.push_str(&format!(">N{i} N\n"));
        text.extend((0..length).map(|j| b"ACGT"[(j * (i + 3) + j / 5) % 4] as char));
        text.push('\n');
    }
    text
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

/// The log of a build of 2 sequences titled `title` that removed the old database `db` first.
fn log_of_replacement(db: &Path, title: &str) -> String {
    let db = db.display();
    format!(
        "\n\nBuilding a new DB, current time: <T>\nNew DB name:   {db}\nNew DB title:  {title}\n\
         Sequence type: Protein\nDeleted existing Protein BLAST database named {db}\n\
         Keep MBits: T\nMaximum file size: 3000000000B\n\
         Adding sequences from FASTA; added 2 sequences in <S> seconds.\n\n\n"
    )
}

/// The log of a build of 2 sequences titled `title` into `db`, where no old database was removed.
fn log_of_build(db: &Path, title: &str) -> String {
    log_of_replacement(db, title).replace(
        &format!(
            "Deleted existing Protein BLAST database named {}\n",
            db.display()
        ),
        "",
    )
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

/// The files (not the folders) of `dir` with their bytes, in the order of their names.
fn file_bytes(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap())
        .filter(|entry| entry.file_type().unwrap().is_file())
        .map(|entry| {
            let name = entry.file_name().to_string_lossy().into_owned();
            (name, std::fs::read(entry.path()).unwrap())
        })
        .collect();
    files.sort();
    files
}

/// A test's folder (its links resolved, as the log names it) with an empty home and the inputs
/// `<tag>.fa` of `inputs` (tag, count, length) in `in`.
struct Layout {
    _guard: TempPath,
    root: PathBuf,
}

impl Layout {
    fn new(label: &str, inputs: &[(char, usize, usize)]) -> Layout {
        let guard = unique_dir(label);
        let root = std::fs::canonicalize(guard.path()).unwrap();
        std::fs::create_dir(root.join("home")).unwrap();
        std::fs::create_dir(root.join("in")).unwrap();
        for &(tag, count, length) in inputs {
            std::fs::write(
                root.join("in").join(format!("{tag}.fa")),
                fasta(tag, count, length),
            )
            .unwrap();
        }
        Layout {
            _guard: guard,
            root,
        }
    }

    fn input(&self, tag: char) -> PathBuf {
        self.root.join("in").join(format!("{tag}.fa"))
    }

    /// `losat <args>` run in `dir`, without LOSAT's variables, `BLASTDB` and `NCBI`.
    fn losat(&self, dir: &Path, args: &[&str]) -> Output {
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        for (name, _) in std::env::vars_os() {
            if name.to_string_lossy().starts_with("LOSAT_") {
                command.env_remove(name);
            }
        }
        command.env_remove("BLASTDB").env_remove("NCBI");
        empty_home(&mut command, self.root.join("home"));
        command.current_dir(dir).args(args).output().unwrap()
    }

    /// `losat makeblastdb -in <tag>.fa -dbtype <dbtype> -out <out> -title <title>` (and `extra`)
    /// run in `dir`, which it makes when it is not there.
    fn build(
        &self,
        dir: &Path,
        tag: char,
        dbtype: &str,
        out: &str,
        title: &str,
        extra: &[&str],
    ) -> Output {
        std::fs::create_dir_all(dir).unwrap();
        let input = self.input(tag);
        let mut args = vec![
            "makeblastdb",
            "-in",
            input.to_str().unwrap(),
            "-dbtype",
            dbtype,
            "-out",
            out,
            "-title",
            title,
        ];
        args.extend_from_slice(extra);
        self.losat(dir, &args)
    }

    /// The standard output of `losat blastdbcmd -db db -dbtype <dbtype> -info` run in `dir`,
    /// which must succeed with no message.
    fn info(&self, dir: &Path, dbtype: &str, case: &str) -> String {
        let output = self.losat(
            dir,
            &["blastdbcmd", "-db", "db", "-dbtype", dbtype, "-info"],
        );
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
}

/// The old database of input A in `dir`: one volume, or three with `-max_file_sz 1KB`.
fn old_database(layout: &Layout, dir: &Path, volumes: usize) {
    let extra: &[&str] = if volumes == 1 {
        &[]
    } else {
        &["-max_file_sz", "1KB"]
    };
    let output = layout.build(dir, 'A', "prot", "db", "oldA", extra);
    assert_eq!(output.status.code(), Some(0), "{output:?}");
    let mut made: Vec<String> = Vec::new();
    if volumes == 1 {
        made.extend(NEW_FILES.iter().map(|name| name.to_string()));
    } else {
        for volume in 0..volumes {
            for extension in ["phr", "pin", "psq"] {
                made.push(format!("db.{volume:02}.{extension}"));
            }
        }
        made.extend(["db.pal", "db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"].map(String::from));
    }
    assert_eq!(db_files(dir), made);
}

/// makeblastdb over an old database of one volume or of three, in a folder whose name has a
/// space or a double quote: run in the folder `my data` with `-out db` (P-DELDB case D1g), and
/// in the folder above `my"data` with `-out 'my"data/db'` (cases D1d, one volume, and D1e, three).
/// makeblastdb 2.17.0 splits the path at that character when it looks for the old database's
/// volumes (`SeqDB_SplitQuoted`) and does not find the pieces, so of the old database only the
/// LMDB files of the name, removed before that look-up, are gone; it writes "Deleted existing
/// Protein BLAST database named <path>", builds the new volume over or beside the old files, and
/// ends with exit status 2 when it opens the new database for its metadata ("BLAST Database error:
/// No alias or index file found for protein database [.../my] ..."). Of an old database of one
/// volume, its `db.pjs` is left as it was. Of an old database of three, the files of `db.01` and
/// `db.02`, `db.pal` and `db.pjs` stay, and the alias file names a volume `db.00` that is gone:
/// blastdbcmd -info ends with exit status 2. LOSAT removes the old database whole and ends with
/// exit status 0 and no message (PD-LOSAT-NCBI-DEFECTS exception #2199): the folder holds the 8
/// files of the new database, its `db.pjs` is the new one, and the new database opens. NCBI's
/// result fails the exit status and the message (every case), the new `db.pjs` (one volume), and
/// the list of files and the open (three volumes).
#[test]
fn a_database_in_a_folder_with_a_space_or_a_double_quote_is_replaced_whole() {
    let layout = Layout::new("mkdb-replaced-split", &[('A', 3, 600), ('B', 2, 100)]);
    let input = layout.input('B');
    for (case, name, in_folder) in [("D1g", "my data", true), ("D1d/D1e", "my\"data", false)] {
        for volumes in [1, 3] {
            let case = format!("{case}, old database of {volumes} volumes");
            let top = layout.root.join(format!("{}-{volumes}", &case[..3]));
            let dir = top.join(name);
            // The old database is built in a plain folder and moved into place.
            let plain = top.join("plain");
            old_database(&layout, &plain, volumes);
            std::fs::rename(&plain, &dir).unwrap();
            let old_pjs = std::fs::read(dir.join("db.pjs")).unwrap();

            let out = format!("{name}/db");
            let (cwd, out) = if in_folder {
                (&dir, "db")
            } else {
                (&top, out.as_str())
            };
            let output = layout.losat(
                cwd,
                &[
                    "makeblastdb",
                    "-in",
                    input.to_str().unwrap(),
                    "-dbtype",
                    "prot",
                    "-out",
                    out,
                    "-title",
                    "newB",
                ],
            );
            assert_eq!(
                (
                    output.status.code(),
                    masked(&String::from_utf8_lossy(&output.stdout)),
                    String::from_utf8_lossy(&output.stderr).into_owned(),
                ),
                (
                    Some(0),
                    log_of_replacement(&dir.join("db"), "newB"),
                    String::new(),
                ),
                "{case}"
            );
            assert_eq!(db_files(&dir), NEW_FILES, "{case}");
            assert_ne!(
                std::fs::read(dir.join("db.pjs")).unwrap(),
                old_pjs,
                "{case}"
            );
            assert_eq!(
                std::fs::read_dir(&top).unwrap().count(),
                1,
                "{case}: a file beside the folder"
            );
            let info = layout.info(&dir, "prot", &case);
            assert!(
                info.starts_with("Database: newB\n\t2 sequences; 200 total residues\n"),
                "{case}: {info:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1573-1590
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// makeblastdb over an old alias file that names another database (`nr`, or `db.2024`, which is no
/// volume of `db`), in another folder `g` or beside the alias file, where the absolute output name
/// has a space (`-out db` in the folder `my data`) or a double quote (`-out 'a"b'`) (makeblastdb
/// 2.17.0, probes of 2026-12-27, line WQA-LOG, cases space, quote-mb, same-space, same-quote-mb and
/// dated-space). NCBI's removal splits the name, finds nothing and so leaves the other database; it
/// leaves the old alias file too and ends with exit status 2. LOSAT leaves the other database as
/// well; it removes the old alias file, the output's own, and ends with exit status 0 and the new
/// database (exception #2199). LOSAT removed the volume files of the other database.
#[test]
fn another_database_stays_where_the_output_name_has_a_space_or_a_double_quote() {
    let layout = Layout::new("mkdb-replaced-split-other", &[('A', 3, 600), ('B', 2, 100)]);
    for (case, folder, out, other, beside) in [
        ("space", "my data", "db", "nr", false),
        ("quote-mb", "w", "a\"b", "nr", false),
        ("same-space", "my data", "db", "nr", true),
        ("same-quote-mb", "w", "a\"b", "nr", true),
        ("dated-space", "my data", "db", "db.2024", true),
    ] {
        let dir = layout.root.join(case).join(folder);
        let g = if beside {
            dir.clone()
        } else {
            layout.root.join(case).join("g")
        };
        let old = layout.build(&g, 'A', "prot", other, "g", &[]);
        assert_eq!(old.status.code(), Some(0), "{case}: {old:?}");
        std::fs::create_dir_all(&dir).unwrap();
        let in_g = file_bytes(&g);
        let named = if beside {
            PathBuf::from(other)
        } else {
            g.join(other)
        };
        std::fs::write(
            dir.join(format!("{out}.pal")),
            format!("TITLE old\nDBLIST \"{}\"\n", named.display()),
        )
        .unwrap();

        let output = layout.build(&dir, 'B', "prot", out, "newB", &[]);
        assert_eq!(
            (
                output.status.code(),
                masked(&String::from_utf8_lossy(&output.stdout)),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (
                Some(0),
                log_of_replacement(&dir.join(out), "newB"),
                String::new(),
            ),
            "{case}"
        );
        let of_other = format!("{other}.");
        let mut left = file_bytes(&g);
        left.retain(|(name, _)| name.starts_with(&of_other));
        assert!(left == in_g, "{case}: the other database changed");
        let mut names: Vec<String> = file_bytes(&dir).into_iter().map(|(name, _)| name).collect();
        names.retain(|name| !name.starts_with(&of_other));
        assert_eq!(
            names,
            NEW_FILES.map(|name| name.replacen("db", out, 1)),
            "{case}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// A new database of three volumes in the folder `my data` over an old `db.pal` that names `db.00`,
/// itself an alias file `db.00.pal` of the database `x` (makeblastdb 2.17.0, probe of 2026-12-27,
/// line WQA-LOG, case nested-space). NCBI leaves `x` and `db.00.pal` and ends with exit status 2.
/// LOSAT leaves `x` too; it removes `db.00.pal`, a file of the old database, which would hide the
/// new volume `db.00`, and ends with exit status 0 and the new database (exception #2199). LOSAT
/// removed the volume files of `x`.
#[test]
fn an_old_alias_file_of_a_volume_name_does_not_hide_the_new_volume() {
    let layout = Layout::new(
        "mkdb-replaced-split-nested",
        &[('A', 3, 600), ('B', 2, 100)],
    );
    let dir = layout.root.join("my data");
    let other = layout.build(&dir, 'B', "prot", "x", "x", &[]);
    assert_eq!(other.status.code(), Some(0), "{other:?}");
    let x = file_bytes(&dir);
    for (alias, names) in [("db.00.pal", "x"), ("db.pal", "db.00")] {
        let text = format!("TITLE old\nDBLIST \"{names}\"\n");
        std::fs::write(dir.join(alias), text).unwrap();
    }

    // The build and the names of its files: three volumes, no `db.00.pal`.
    old_database(&layout, &dir, 3);
    let mut left = file_bytes(&dir);
    left.retain(|(name, _)| !name.starts_with("db."));
    assert!(left == x, "the other database changed");
    let info = layout.info(&dir, "prot", "nested-space");
    assert!(
        info.starts_with("Database: oldA\n\t3 sequences; 1,800 total residues\n"),
        "{info:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1294-1320
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-24 09:3x JST: Q-DELDB-FRESH=A)
/// makeblastdb with no old database of the output's name, where the absolute output name has a
/// space or a double quote: run in the folder `my data` with `-out db`, a protein database of one
/// volume, of three (`-max_file_sz 1KB`) and of version 4, and a nucleotide one of one volume
/// (probe P-D41OA-O1 of 2026-12-23, cases p1, p3, p1v4 and n1), run in the folder `my"data` with
/// `-out db`, and in the folder above `q"d` with `-out 'q"d/db'` (probe P-D41OA-O1b, cases qf and
/// qo; line WQA-LOG item D41OA-B4-O1). makeblastdb 2.17.0 writes the database files, then opens
/// the new database by its name for its metadata, splits the name at that character
/// (`SeqDB_SplitQuoted`) and ends with "BLAST Database error: No alias or index file found for
/// protein database [<the path cut there>] ..." ("nucleotide database" in case n1) and exit
/// status 2, without `db.pjs` (`db.njs`). LOSAT ends with exit status 0, no message and the log
/// of a build, and writes `db.pjs` (`db.njs`) beside the same files (PD-LOSAT-NCBI-DEFECTS
/// exception #2199); the new database opens in its folder. NCBI's result fails the exit status,
/// the message and the list of files.
#[test]
fn a_fresh_build_in_a_folder_with_a_space_or_a_double_quote_ends_with_its_metadata() {
    /// One build: the probe's case, the folder, whether the build runs in it (`-out db`) or in
    /// the folder above (`-out <folder>/db`), the input and its `-dbtype`, the other options, the
    /// files of the database, its totals in `blastdbcmd -info`, and the lines of its log that
    /// differ from those of a protein build of 2 sequences (`log_of_build`).
    struct Fresh<'a> {
        case: &'a str,
        folder: &'a str,
        in_folder: bool,
        tag: char,
        dbtype: &'a str,
        extra: &'a [&'a str],
        files: Vec<String>,
        totals: &'a str,
        log: &'a [(&'a str, &'a str)],
    }
    let layout = Layout::new("mkdb-fresh-split", &[('A', 3, 600), ('B', 2, 100)]);
    std::fs::write(layout.input('N'), nucleotides(3, 900)).unwrap();
    let one: Vec<String> = NEW_FILES.map(String::from).to_vec();
    let mut three: Vec<String> = (0..3)
        .flat_map(|volume| {
            ["phr", "pin", "psq"].map(|extension| format!("db.{volume:02}.{extension}"))
        })
        .collect();
    three.extend(["db.pal", "db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"].map(String::from));
    let nucleotide: Vec<String> = [
        "db.ndb", "db.nhr", "db.nin", "db.njs", "db.not", "db.nsq", "db.ntf", "db.nto",
    ]
    .map(String::from)
    .to_vec();
    let version4: Vec<String> = ["db.phr", "db.pin", "db.pjs", "db.psq"]
        .map(String::from)
        .to_vec();
    let builds = [
        Fresh {
            case: "p1",
            folder: "my data",
            in_folder: true,
            tag: 'B',
            dbtype: "prot",
            extra: &[],
            files: one.clone(),
            totals: "2 sequences; 200 total residues",
            log: &[],
        },
        Fresh {
            case: "p3",
            folder: "my data",
            in_folder: true,
            tag: 'A',
            dbtype: "prot",
            extra: &["-max_file_sz", "1KB"],
            files: three,
            totals: "3 sequences; 1,800 total residues",
            log: &[
                (
                    "Maximum file size: 3000000000B\n",
                    "Maximum file size: 0B\n",
                ),
                ("added 2 sequences", "added 3 sequences"),
            ],
        },
        Fresh {
            case: "n1",
            folder: "my data",
            in_folder: true,
            tag: 'N',
            dbtype: "nucl",
            extra: &[],
            files: nucleotide,
            totals: "3 sequences; 2,700 total bases",
            log: &[
                ("Sequence type: Protein\n", "Sequence type: Nucleotide\n"),
                ("added 2 sequences", "added 3 sequences"),
            ],
        },
        Fresh {
            case: "p1v4",
            folder: "my data",
            in_folder: true,
            tag: 'B',
            dbtype: "prot",
            extra: &["-blastdb_version", "4"],
            files: version4,
            totals: "2 sequences; 200 total residues",
            log: &[],
        },
        Fresh {
            case: "qf",
            folder: "my\"data",
            in_folder: true,
            tag: 'B',
            dbtype: "prot",
            extra: &[],
            files: one.clone(),
            totals: "2 sequences; 200 total residues",
            log: &[],
        },
        Fresh {
            case: "qo",
            folder: "q\"d",
            in_folder: false,
            tag: 'B',
            dbtype: "prot",
            extra: &[],
            files: one,
            totals: "2 sequences; 200 total residues",
            log: &[],
        },
    ];
    for build in builds {
        let case = build.case;
        let top = layout.root.join(case);
        let dir = top.join(build.folder);
        std::fs::create_dir_all(&dir).unwrap();
        let out = format!("{}/db", build.folder);
        let (cwd, out) = if build.in_folder {
            (&dir, "db")
        } else {
            (&top, out.as_str())
        };
        let title = format!("new{}", build.tag);
        let output = layout.build(cwd, build.tag, build.dbtype, out, &title, build.extra);
        let stdout = masked(&String::from_utf8_lossy(&output.stdout));
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stderr).into_owned(),
            ),
            (Some(0), String::new()),
            "{case}: {stdout}"
        );
        let mut log = log_of_build(&dir.join("db"), &title);
        for &(from, to) in build.log {
            assert!(log.contains(from), "{case}: {from:?}");
            log = log.replace(from, to);
        }
        assert_eq!(stdout, log, "{case}");
        assert_eq!(db_files(&dir), build.files, "{case}");
        assert_eq!(
            std::fs::read_dir(&top).unwrap().count(),
            1,
            "{case}: a file beside the folder"
        );
        let info = layout.info(&dir, build.dbtype, case);
        assert!(
            info.starts_with(&format!("Database: {title}\n\t{}\n", build.totals)),
            "{case}: {info:?}"
        );
    }
}

/// makeblastdb with `-out b/db` over an old database `b/db` of three volumes, whose alias file
/// names them by relative names (`DBLIST db.00 db.01 db.02`), where the working directory holds
/// the volumes `db.00`-`db.02` and the LMDB files of another database (its alias file removed)
/// (P-DELDB case D2). makeblastdb 2.17.0 looks for each volume in the working directory first and
/// so unlinks the `.pin`, `.phr` and `.psq` files of the other database there; of `b`, the files
/// of `db.00` and `db.pal` are gone and those of `db.01` and `db.02` stay, orphaned; it ends with
/// exit status 0 and no message, and the new database opens. LOSAT removes the volumes beside the
/// alias file, those of `b` (PD-LOSAT-NCBI-DEFECTS exception #2199-2): the working directory
/// keeps every file, byte for byte, and `b` holds the 8 files of the new database only. NCBI's
/// result fails both of those assertions.
#[test]
fn the_volumes_removed_are_those_beside_the_alias_file() {
    let layout = Layout::new(
        "mkdb-replaced-local",
        &[('A', 3, 600), ('C', 2, 60), ('O', 3, 700)],
    );
    let cwd = layout.root.join("D2");
    let b = cwd.join("b");
    old_database(&layout, &b, 3);
    let pal = std::fs::read_to_string(b.join("db.pal")).unwrap();
    assert!(pal.ends_with("\nDBLIST db.00 db.01 db.02\n"), "{pal:?}");
    let other = layout.build(&cwd, 'O', "prot", "db", "otherO", &["-max_file_sz", "1KB"]);
    assert_eq!(other.status.code(), Some(0), "{other:?}");
    std::fs::remove_file(cwd.join("db.pal")).unwrap();
    let kept = file_bytes(&cwd);
    let names: Vec<&str> = kept.iter().map(|(name, _)| name.as_str()).collect();
    assert_eq!(
        names,
        [
            "db.00.phr",
            "db.00.pin",
            "db.00.psq",
            "db.01.phr",
            "db.01.pin",
            "db.01.psq",
            "db.02.phr",
            "db.02.pin",
            "db.02.psq",
            "db.pdb",
            "db.pjs",
            "db.pot",
            "db.ptf",
            "db.pto",
        ]
    );

    let output = layout.build(&cwd, 'C', "prot", "b/db", "newC", &[]);
    assert_eq!(
        (
            output.status.code(),
            masked(&String::from_utf8_lossy(&output.stdout)),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        ),
        (
            Some(0),
            log_of_replacement(&b.join("db"), "newC"),
            String::new()
        )
    );
    assert!(
        file_bytes(&cwd) == kept,
        "the files of the working directory changed"
    );
    assert_eq!(db_files(&b), NEW_FILES);
    let info = layout.info(&b, "prot", "D2");
    assert!(
        info.starts_with("Database: newC\n\t2 sequences; 120 total residues\n"),
        "{info:?}"
    );
}
