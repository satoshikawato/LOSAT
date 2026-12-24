//! `losat makeblastdb -out b/db` from a working directory that holds the volumes `db.00`-`db.02`
//! of another database (its alias file removed), over an old database `b/db` of three volumes
//! whose alias file names them by relative names (`DBLIST db.00 db.01 db.02`): the layout of
//! probe P-DELDB's case D2 (2026-12-22, line WQA-LOG item D41OA-B4). For each volume that an alias
//! file names, makeblastdb 2.17.0's removal (`DeleteBlastDb` -> `CSeqDB::FindVolumePaths`) takes
//! the working directory's volume of that name first, and unlinks its files; LOSAT removes the
//! volumes beside the alias file and keeps the working directory's (PD-LOSAT-NCBI-DEFECTS
//! exception #2199-2). The kept volumes are absent to the run's later look-ups, as NCBI's run
//! finds them gone (items D41OA-B4-TOT and MISS, review r1 M-2 of #2224): the open of the new
//! database for its metadata file reads `b`'s volumes, an input database (`-input_type blastdb`)
//! whose volumes are kept is not found, and a volume missing beside the old alias file but there
//! in the working directory, which NCBI's look-up finds there, does not leave the old alias file
//! in place.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
//! (`DeleteBlastDb`), c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-848
//! (`x_ExpandAliases`: a volume of the working directory first, then the one beside the alias
//! file), c++/src/app/blastdb/makeblastdb.cpp:1298-1300 (the open of the new database for its
//! metadata file).
//! Linux only, where the probe ran.
#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

mod temp_support;
use temp_support::{empty_home, unique_dir, TempPath};

/// The files of a new database of one volume of the protein input.
const NEW_FILES: [&str; 8] = [
    "db.pdb", "db.phr", "db.pin", "db.pjs", "db.pot", "db.psq", "db.ptf", "db.pto",
];

/// `count` sequences of `length` residues, named `<tag><i>` (the probe's script).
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

/// The names of the files of `dir` that start with `db.`, in order.
fn db_files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = file_bytes(dir)
        .into_iter()
        .map(|(name, _)| name)
        .filter(|name| name.starts_with("db."))
        .collect();
    names.sort();
    names
}

/// The files (not the folders) of `dir` with their bytes, by name.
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

/// The files of a database of three volumes.
fn three_volumes() -> Vec<String> {
    let mut made: Vec<String> = Vec::new();
    for volume in 0..3 {
        for extension in ["phr", "pin", "psq"] {
            made.push(format!("db.{volume:02}.{extension}"));
        }
    }
    made.extend(["db.pal", "db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"].map(String::from));
    made.sort();
    made
}

/// A test's folder (its links resolved) with an empty home, the inputs `<tag>.fa` of A (3 of 600
/// residues), C (2 of 60), N (3 of 500) and O (3 of 700) in `in`, and the D2 layout in `D2`: the
/// old database of A in `D2/b` of three volumes, and in `D2` the volumes of O, its alias file
/// removed ([`Layout::new`]) or kept ([`Layout::with_other_alias_file`]).
struct Layout {
    _guard: TempPath,
    root: PathBuf,
    cwd: PathBuf,
    b: PathBuf,
}

impl Layout {
    /// The D2 layout: O's alias file removed.
    fn new(label: &str) -> Layout {
        let layout = Layout::with_other_alias_file(label);
        std::fs::remove_file(layout.cwd.join("db.pal")).unwrap();
        layout
    }

    /// The D2 layout with O's alias file kept: O is a database of the working directory.
    fn with_other_alias_file(label: &str) -> Layout {
        let guard = unique_dir(label);
        let root = std::fs::canonicalize(guard.path()).unwrap();
        std::fs::create_dir(root.join("home")).unwrap();
        std::fs::create_dir(root.join("in")).unwrap();
        for (tag, count, length) in [('A', 3, 600), ('C', 2, 60), ('N', 3, 500), ('O', 3, 700)] {
            std::fs::write(
                root.join("in").join(format!("{tag}.fa")),
                fasta(tag, count, length),
            )
            .unwrap();
        }
        let cwd = root.join("D2");
        let b = cwd.join("b");
        let layout = Layout {
            _guard: guard,
            root,
            cwd,
            b,
        };
        let three = ["-max_file_sz", "1KB"];
        for (dir, tag, title) in [(&layout.b, 'A', "oldA"), (&layout.cwd, 'O', "otherO")] {
            let output = layout.build(dir, tag, "db", title, &three);
            assert_eq!(output.status.code(), Some(0), "{output:?}");
            assert_eq!(db_files(dir), three_volumes(), "{title}");
        }
        let pal = std::fs::read_to_string(layout.b.join("db.pal")).unwrap();
        assert!(pal.ends_with("\nDBLIST db.00 db.01 db.02\n"), "{pal:?}");
        layout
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

    /// `losat makeblastdb -in <tag>.fa -dbtype prot -out <out> -title <title>` (and `extra`) run
    /// in `dir`, which it makes when it is not there.
    fn build(&self, dir: &Path, tag: char, out: &str, title: &str, extra: &[&str]) -> Output {
        std::fs::create_dir_all(dir).unwrap();
        let input = self.root.join("in").join(format!("{tag}.fa"));
        let mut args = vec![
            "makeblastdb",
            "-in",
            input.to_str().unwrap(),
            "-dbtype",
            "prot",
            "-out",
            out,
            "-title",
            title,
        ];
        args.extend_from_slice(extra);
        self.losat(dir, &args)
    }

    /// The standard output of `losat blastdbcmd -db db -dbtype prot -info` run in `b`, which
    /// must succeed with no message.
    fn info_in_b(&self) -> String {
        let output = self.losat(
            &self.b,
            &["blastdbcmd", "-db", "db", "-dbtype", "prot", "-info"],
        );
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stderr).into_owned()
            ),
            (Some(0), String::new()),
            "{}",
            String::from_utf8_lossy(&output.stdout)
        );
        String::from_utf8(output.stdout).unwrap()
    }

    /// The replacing build `-out b/db` from `D2`: exit status 0, the old database's removal
    /// written, no message; every file of the working directory as it was (`kept`).
    fn replace(&self, tag: char, title: &str, extra: &[&str], kept: &[(String, Vec<u8>)]) {
        let output = self.build(&self.cwd, tag, "b/db", title, extra);
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stderr).into_owned()
            ),
            (Some(0), String::new()),
            "{stdout}"
        );
        let deleted = format!(
            "\nDeleted existing Protein BLAST database named {}\n",
            self.b.join("db").display()
        );
        assert!(stdout.contains(&deleted), "{stdout}");
        assert!(
            file_bytes(&self.cwd) == kept,
            "the files of the working directory changed"
        );
    }
}

/// The value of the key `key` of the metadata file `db.pjs` (a number).
fn pjs_number(pjs: &str, key: &str) -> u64 {
    let quoted = format!("\"{key}\"");
    let at = pjs.find(&quoted).unwrap_or_else(|| panic!("{key}: {pjs}")) + quoted.len();
    let rest = pjs[at..].trim_start_matches([':', ' ']);
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse()
        .unwrap_or_else(|_| panic!("{key}: {pjs}"))
}

/// A new database of three volumes (N, 3 of 500 residues, `-max_file_sz 1KB`) over the old one in
/// the D2 layout (review r1 M-2 of #2199). The new alias file names `db.00`-`db.02` by relative
/// names, and makeblastdb opens the new database for its metadata file, the volumes of the
/// working directory first. makeblastdb 2.17.0 unlinked those of the other database there
/// before the build, so its `db.pjs` describes `b`'s new volumes: 3 sequences, 1500 letters
/// (probe P-D41OA-TOTr1 case "N-3, M-2 totals", 2026-12-23).
/// LOSAT keeps them (PD-LOSAT-NCBI-DEFECTS exception #2199-2) and its open takes them for absent:
/// the same `db.pjs` (on dev it described the other database's 2100 letters).
#[test]
fn the_metadata_of_a_new_database_of_several_volumes_is_its_own() {
    let layout = Layout::new("mkdb-kept-metadata");
    let kept = file_bytes(&layout.cwd);
    layout.replace('N', "newN", &["-max_file_sz", "1KB"], &kept);
    assert_eq!(db_files(&layout.b), three_volumes());
    let pjs = std::fs::read_to_string(layout.b.join("db.pjs")).unwrap();
    assert_eq!(
        (
            pjs_number(&pjs, "number-of-sequences"),
            pjs_number(&pjs, "number-of-letters")
        ),
        (3, 1500),
        "{pjs}"
    );
    let info = layout.info_in_b();
    assert!(
        info.starts_with("Database: newN\n\t3 sequences; 1,500 total residues\n"),
        "{info:?}"
    );
}

/// The D2 layout with the old database's `db.00` missing beside its alias file (its `.pin`,
/// `.phr` and `.psq` removed), and a new database of one volume (C) (review r1 M-3 of #2199,
/// item D41OA-B4-MISS). makeblastdb 2.17.0's look-up takes `db.00`-`db.02` in the working
/// directory (each is there), so it lists the old database, unlinks those volumes' files and the
/// old alias file, and leaves `b/db.01` and `b/db.02` orphaned; the new `b/db` opens (probe
/// P-D41OA-TOTr1 case "MISS", 2026-12-23). LOSAT finds `db.00` there too, removes the old alias
/// file and the volumes beside it (`db.01`, `db.02`) and keeps the working directory's
/// (PD-LOSAT-NCBI-DEFECTS exception #2199-2): `b` holds the 8 files of the new database only, and
/// it opens in `b`. On dev the listing failed, only the LMDB files went, and the old alias file
/// hid the new database.
#[test]
fn a_volume_missing_beside_the_alias_file_but_in_the_working_directory_is_found() {
    let layout = Layout::new("mkdb-kept-missing");
    for extension in ["phr", "pin", "psq"] {
        std::fs::remove_file(layout.b.join(format!("db.00.{extension}"))).unwrap();
    }
    let kept = file_bytes(&layout.cwd);
    layout.replace('C', "newC", &[], &kept);
    assert_eq!(db_files(&layout.b), NEW_FILES);
    let info = layout.info_in_b();
    assert!(
        info.starts_with("Database: newC\n\t2 sequences; 120 total residues\n"),
        "{info:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1077-1124,1231,1294,1329
/// `-input_type blastdb`: a copy of the working directory's database O (its alias file kept) over
/// the old database `b/db` of the D2 layout (review r1 M-2 of #2224). makeblastdb 2.17.0's
/// removal (`CBuildDatabase`, before `x_ProcessInputData`) takes O's volumes as the working
/// directory's volumes that the old alias file names and unlinks their files; its check and open
/// of the input `db` then find O's alias file naming volumes that are gone (probe P-D41OA-TOTr1
/// case P2, 2026-12-23): the two messages below, exit status 2, no "Adding sequences" and no new
/// database. LOSAT keeps O's volumes (PD-LOSAT-NCBI-DEFECTS exception #2199-2) and its open of the
/// input takes them for absent, as NCBI's run finds them gone: the same messages and exit status,
/// the files of the working directory as they were. On #2224's first head LOSAT copied O.
#[test]
fn an_input_database_whose_volumes_the_removal_kept_is_not_found() {
    let layout = Layout::with_other_alias_file("mkdb-kept-input");
    let kept = file_bytes(&layout.cwd);
    let output = layout.losat(
        &layout.cwd,
        &[
            "makeblastdb",
            "-in",
            "db",
            "-input_type",
            "blastdb",
            "-dbtype",
            "prot",
            "-out",
            "b/db",
            "-title",
            "copied",
        ],
    );
    let ncbi = format!(
        "Error: [makeblastdb] Unable to open input db as BLAST db\nBLAST Database error: Could \
         not find volume or alias file (db.00) referenced in alias file ({}).\n",
        layout.cwd.join("db").display()
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stderr).into_owned()
        ),
        (Some(2), losat::wording::losat_text(&ncbi).into_owned()),
        "{stdout}"
    );
    let deleted = format!(
        "\nDeleted existing Protein BLAST database named {}\n",
        layout.b.join("db").display()
    );
    assert!(stdout.contains(&deleted), "{stdout}");
    assert!(
        stdout.ends_with("\nMaximum file size: 3000000000B\n"),
        "{stdout}"
    );
    assert!(
        file_bytes(&layout.cwd) == kept,
        "the files of the working directory changed"
    );
    assert!(
        !layout.b.join("db.pal").exists() && !layout.b.join("db.pin").exists(),
        "{:?}",
        db_files(&layout.b)
    );
}
