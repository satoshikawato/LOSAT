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
//! With the other database's files in a folder `x` of `BLASTDB` instead (probe P-D41OA-TOTr1
//! case P1, 2026-12-23, item D41OA-B4-RESTART), NCBI's look-up restarts the name of the volume
//! missing beside the old alias file along the search path and its removal unlinks the files that
//! it finds in `x`; LOSAT removes the old database's own files and keeps those of `x`
//! (PD-LOSAT-NCBI-DEFECTS exception #2342). Where no folder of the search path holds it (case
//! P1ctl), both leave the old alias file. So do both where the restarts close a cycle of alias
//! files one of which lies beside the alias file that names it (probe rm of review r2 C-1 of
//! #2342's docs, 2026-12-25): NCBI's listing ends on its next pass through the cycle at that file.
//! A volume that the old alias file names in a third folder stays where the working directory holds
//! one of its name, as in NCBI's run (probes of 2026-12-27, line WQA-LOG, cases samename-mb and
//! third-mb).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1542-1593
//! (`DeleteBlastDb`), c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-848
//! (`x_ExpandAliases`: a volume of the working directory first, then the one beside the alias
//! file), c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917 (the restart of a name
//! along the search path), c++/src/app/blastdb/makeblastdb.cpp:1298-1300 (the open of the new
//! database for its metadata file).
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

/// The files of a database of `count` volumes (two or more).
fn volumes(count: usize) -> Vec<String> {
    let mut made: Vec<String> = Vec::new();
    for volume in 0..count {
        for extension in ["phr", "pin", "psq"] {
            made.push(format!("db.{volume:02}.{extension}"));
        }
    }
    made.extend(["db.pal", "db.pdb", "db.pjs", "db.pot", "db.ptf", "db.pto"].map(String::from));
    made.sort();
    made
}

/// A test's folder (its links resolved) with an empty home, the inputs `<tag>.fa` of A (3 of 600
/// residues), C (2 of 60), D (2 of 600), N (3 of 500) and O (3 of 700) in `in`, and the D2 layout
/// in `D2`: the old database of A in `D2/b` of three volumes, and in `D2` the volumes of O, its
/// alias file removed ([`Layout::new`]) or kept ([`Layout::with_other_alias_file`]), or in `x`
/// ([`Layout::with_other_database_in_x`]).
struct Layout {
    _guard: TempPath,
    root: PathBuf,
    cwd: PathBuf,
    b: PathBuf,
    /// The `BLASTDB` of each run (none: no `BLASTDB`).
    blastdb: Option<PathBuf>,
}

impl Layout {
    /// The D2 layout: O's alias file removed.
    fn new(label: &str) -> Layout {
        let layout = Layout::with_other_alias_file(label);
        std::fs::remove_file(layout.cwd.join("db.pal")).unwrap();
        layout
    }

    /// The D2 layout with O's files moved from `D2` into the folder `x` ([`Self::x`]) and the old
    /// database's `db.00` missing beside its alias file ([`Self::remove_first_old_volume`]): the
    /// layout of probe P-D41OA-TOTr1 case P1 (`x` the `BLASTDB` of the later runs where
    /// `on_blastdb`) and P1ctl (no `BLASTDB`).
    fn with_other_database_in_x(label: &str, on_blastdb: bool) -> Layout {
        let mut layout = Layout::new(label);
        let x = layout.x();
        std::fs::create_dir(&x).unwrap();
        for name in db_files(&layout.cwd) {
            std::fs::rename(layout.cwd.join(&name), x.join(&name)).unwrap();
        }
        layout.remove_first_old_volume();
        layout.blastdb = on_blastdb.then_some(x);
        layout
    }

    /// The folder `x` beside `D2` ([`Self::with_other_database_in_x`]).
    fn x(&self) -> PathBuf {
        self.root.join("x")
    }

    /// Removes the old database's `db.00` (its `.phr`, `.pin` and `.psq`) beside its alias file.
    fn remove_first_old_volume(&self) {
        for extension in ["phr", "pin", "psq"] {
            std::fs::remove_file(self.b.join(format!("db.00.{extension}"))).unwrap();
        }
    }

    /// The D2 layout with O's alias file kept: O is a database of the working directory.
    fn with_other_alias_file(label: &str) -> Layout {
        let guard = unique_dir(label);
        let root = std::fs::canonicalize(guard.path()).unwrap();
        std::fs::create_dir(root.join("home")).unwrap();
        std::fs::create_dir(root.join("in")).unwrap();
        for (tag, count, length) in [
            ('A', 3, 600),
            ('C', 2, 60),
            ('D', 2, 600),
            ('N', 3, 500),
            ('O', 3, 700),
        ] {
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
            blastdb: None,
        };
        let three = ["-max_file_sz", "1KB"];
        for (dir, tag, title) in [(&layout.b, 'A', "oldA"), (&layout.cwd, 'O', "otherO")] {
            let output = layout.build(dir, tag, "db", title, &three);
            assert_eq!(output.status.code(), Some(0), "{output:?}");
            assert_eq!(db_files(dir), volumes(3), "{title}");
        }
        let pal = std::fs::read_to_string(layout.b.join("db.pal")).unwrap();
        assert!(pal.ends_with("\nDBLIST db.00 db.01 db.02\n"), "{pal:?}");
        layout
    }

    /// `losat <args>` run in `dir`, without LOSAT's variables and `NCBI`, and with the layout's
    /// `BLASTDB` (`blastdb`).
    fn losat(&self, dir: &Path, args: &[&str]) -> Output {
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        for (name, _) in std::env::vars_os() {
            if name.to_string_lossy().starts_with("LOSAT_") {
                command.env_remove(name);
            }
        }
        command.env_remove("BLASTDB").env_remove("NCBI");
        if let Some(blastdb) = &self.blastdb {
            command.env("BLASTDB", blastdb);
        }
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
    assert_eq!(db_files(&layout.b), volumes(3));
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
    layout.remove_first_old_volume();
    let kept = file_bytes(&layout.cwd);
    layout.replace('C', "newC", &[], &kept);
    assert_eq!(db_files(&layout.b), NEW_FILES);
    let info = layout.info_in_b();
    assert!(
        info.starts_with("Database: newC\n\t2 sequences; 120 total residues\n"),
        "{info:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:877-917
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// A new database over an old alias file that names, from the root, the volumes of a database in a
/// third folder `g`, where the working directory `w` holds volumes of the same names (makeblastdb
/// 2.17.0, probes of 2026-12-27, line WQA-LOG). Case `third` (third-mb): `-out b/db`, `b/db.pal`
/// naming `g`'s `db.00`-`db.02`; NCBI takes `w`'s in their place, unlinks those and leaves `g`;
/// LOSAT leaves `g` as well, and `w`'s (exception #2199-2). Case `samename` (samename-mb):
/// `-out db`, `w/db.pal` naming `g/db` beside an old volume `db`; NCBI unlinks that volume, the
/// output's own, and leaves `g`, and so does LOSAT. In both the old alias file goes, the exit
/// status is 0, and the output's folder holds the new database only. LOSAT removed `g`'s volumes.
#[test]
fn a_volume_in_a_third_folder_stays_where_the_working_directory_holds_its_name() {
    let layout = Layout::new("mkdb-kept-third");
    for (case, split, named, out) in [
        (
            "third",
            &["-max_file_sz", "1KB"][..],
            &["db.00", "db.01", "db.02"][..],
            "b/db",
        ),
        ("samename", &[][..], &["db"][..], "db"),
    ] {
        let w = layout.root.join(case).join("w");
        let g = layout.root.join(case).join("g");
        for (dir, tag) in [(&g, 'A'), (&w, 'O')] {
            let old = layout.build(dir, tag, "db", "old", split);
            assert_eq!(old.status.code(), Some(0), "{case}: {old:?}");
        }
        let _ = std::fs::remove_file(w.join("db.pal"));
        let folder = w.join(out).parent().unwrap().to_path_buf();
        std::fs::create_dir_all(&folder).unwrap();
        let list: String = named
            .iter()
            .map(|volume| format!(" \"{}\"", g.join(volume).display()))
            .collect();
        std::fs::write(folder.join("db.pal"), format!("TITLE old\nDBLIST{list}\n")).unwrap();
        let (in_g, in_w) = (file_bytes(&g), file_bytes(&w));

        let output = layout.build(&w, 'C', out, "newC", &[]);
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stderr).into_owned()
            ),
            (Some(0), String::new()),
            "{case}: {stdout}"
        );
        let deleted = format!(
            "\nDeleted existing Protein BLAST database named {}\n",
            w.join(out).display()
        );
        assert!(stdout.contains(&deleted), "{case}: {stdout}");
        assert!(file_bytes(&g) == in_g, "{case}: the third folder changed");
        assert_eq!(db_files(&folder), NEW_FILES, "{case}");
        assert!(
            folder == w || file_bytes(&w) == in_w,
            "{case}: the files of the working directory changed"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:831-859,877-917
// PD-LOSAT-NCBI-DEFECTS exception #2199-2 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
// PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
/// The input of the build is the database `g/v` that the old alias file reaches through `BLASTDB`:
/// `w/db.pal` names `x`, `BLASTDB`'s `f/x.pal` names `g/v` from the root, and the working directory
/// `w` holds a volume `v` (makeblastdb 2.17.0, probe of 2026-12-27, line WQA-LOG, case restart).
/// NCBI's removal takes `w`'s `v` in place of `g`'s, which it leaves, so the build reads its input
/// and ends with exit status 0. So does LOSAT, which also leaves `w`'s `v` (exception #2199-2) and
/// `f/x.pal` (exception #2342). LOSAT took `g/v` for absent: exit status 2, "Unable to open input".
#[test]
fn a_database_that_the_removal_passes_over_is_read_as_the_input() {
    let mut layout = Layout::new("mkdb-kept-input");
    let [w, f, g] = ["w", "f", "g"].map(|name| layout.root.join("input").join(name));
    for (dir, tag) in [(&g, 'A'), (&w, 'O')] {
        let old = layout.build(dir, tag, "v", "old", &[]);
        assert_eq!(old.status.code(), Some(0), "{old:?}");
    }
    std::fs::create_dir(&f).unwrap();
    let input = g.join("v").to_str().unwrap().to_string();
    std::fs::write(f.join("x.pal"), format!("TITLE x\nDBLIST \"{input}\"\n")).unwrap();
    let kept = [&w, &f, &g].map(|dir| file_bytes(dir));
    std::fs::write(w.join("db.pal"), "TITLE old\nDBLIST \"x\"\n").unwrap();
    layout.blastdb = Some(f.clone());

    let args = ["makeblastdb", "-in", &input, "-input_type", "blastdb"];
    let output = layout.losat(
        &w,
        &[
            &args[..],
            &["-dbtype", "prot", "-out", "db", "-title", "new"],
        ]
        .concat(),
    );
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stderr).into_owned()
        ),
        (Some(0), String::new()),
        "{output:?}"
    );
    let mut left = [&w, &f, &g].map(|dir| file_bytes(dir));
    left[0].retain(|(name, _)| !name.starts_with("db."));
    assert!(left == kept, "a file of another database changed");
    let new = [
        "pdb", "phr", "pin", "pjs", "pog", "pos", "pot", "psq", "ptf", "pto",
    ];
    assert_eq!(db_files(&w), new.map(|extension| format!("db.{extension}")));
}

// PD-LOSAT-NCBI-DEFECTS exception #2342 (Owner 2026-12-24 09:3x JST 「Q-2224-BX=A Q-DELDB-LONG=A Q-DELDB-MKPDB=A Q-DELDB-RESTART=A Q-DELDB-FRESH=A」: Q-DELDB-RESTART=A)
/// The replacing build of `tag` (`extra`) from `D2` in the layout of probe P-D41OA-TOTr1 case P1
/// (2026-12-23, item D41OA-B4-RESTART): the old database's `db.00` is missing beside its alias
/// file and in the working directory, and the folder `x` of `BLASTDB` holds the volumes `db.00`-
/// `db.02` of O ([`Layout::with_other_database_in_x`]). makeblastdb 2.17.0's look-up restarts the
/// name `db.00` along the search path, finds `x/db.00`, and its removal unlinks those files with
/// the old alias file and `b/db.01`, `b/db.02`; the build ends with exit status 0 and the new
/// `b/db` opens. LOSAT removes `b`'s old files and keeps `x`'s, byte for byte
/// (PD-LOSAT-NCBI-DEFECTS exception #2342): `b` holds `files`, and the new database opens in
/// `b` (`info`). On dev the listing failed, only the LMDB files went: the old alias file hid a
/// new database of one volume (exit status 2), and a new one of two left `b/db.02` orphaned.
fn replace_with_a_volume_found_along_blastdb(
    label: &str,
    tag: char,
    title: &str,
    extra: &[&str],
    files: &[String],
    info: &str,
) {
    let layout = Layout::with_other_database_in_x(label, true);
    let other = file_bytes(&layout.x());
    let kept = file_bytes(&layout.cwd);
    layout.replace(tag, title, extra, &kept);
    assert_eq!(db_files(&layout.b), files);
    assert!(
        file_bytes(&layout.x()) == other,
        "the files of the folder of BLASTDB changed"
    );
    let text = layout.info_in_b();
    assert!(text.starts_with(info), "{text:?}");
}

/// [`replace_with_a_volume_found_along_blastdb`] with a new database of one volume (C), as probe
/// P1's build.
#[test]
fn a_volume_found_only_along_blastdb_is_kept_and_one_new_volume_opens() {
    replace_with_a_volume_found_along_blastdb(
        "mkdb-kept-restart-1",
        'C',
        "newC",
        &[],
        &NEW_FILES.map(String::from),
        "Database: newC\n\t2 sequences; 120 total residues\n",
    );
}

/// [`replace_with_a_volume_found_along_blastdb`] with a new database of two volumes (D,
/// `-max_file_sz 1KB`): the old `b/db.02` goes too.
#[test]
fn a_volume_found_only_along_blastdb_is_kept_and_two_new_volumes_open() {
    replace_with_a_volume_found_along_blastdb(
        "mkdb-kept-restart-2",
        'D',
        "newD",
        &["-max_file_sz", "1KB"],
        &volumes(2),
        "Database: newD\n\t2 sequences; 1,200 total residues\n",
    );
}

/// The layout of [`replace_with_a_volume_found_along_blastdb`] without `BLASTDB` (probe
/// P-D41OA-TOTr1 case P1ctl, 2026-12-23): no folder of the search path holds `db.00`, so
/// makeblastdb 2.17.0's listing fails, its removal unlinks only the LMDB files (and writes that it
/// deleted the database), and the open of the new database of one volume ends with exit status 2
/// at the old alias file. LOSAT's run is NCBI's, as on dev: the same message and exit status,
/// `b`'s old alias file and volumes `db.01`, `db.02` and `x`'s files as they were.
#[test]
fn a_volume_found_nowhere_leaves_the_old_alias_file_as_ncbi_does() {
    let layout = Layout::with_other_database_in_x("mkdb-kept-restart-none", false);
    let other = file_bytes(&layout.x());
    let old = |dir: &Path| -> Vec<(String, Vec<u8>)> {
        file_bytes(dir)
            .into_iter()
            .filter(|(name, _)| {
                name == "db.pal" || name.starts_with("db.01.") || name.starts_with("db.02.")
            })
            .collect()
    };
    let before = old(&layout.b);
    assert_eq!(before.len(), 7, "{:?}", db_files(&layout.b));
    let output = layout.build(&layout.cwd, 'C', "b/db", "newC", &[]);
    let ncbi = format!(
        "BLAST Database error: Could not find volume or alias file (db.00) referenced in alias \
         file ({}).\n",
        layout.b.join("db").display()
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
    assert!(old(&layout.b) == before, "the old database's files changed");
    assert!(
        file_bytes(&layout.x()) == other,
        "the files of the folder x changed"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:1572-1574
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbalias.cpp:169,809-813,891
/// An old `b/db.pal` that names `db.00`, which is neither beside it nor in the working directory
/// `w`, with `BLASTDB=x:z`, `x/db.00.pal` naming `q`, `z/q.pal` naming `r` and `z/r.pal` naming
/// `db.00` (probe rm of review r2 C-1 of #2342's docs, 2026-12-25): the restarts of `db.00` and
/// `q` find `x/db.00.pal` and `z/q.pal`, `z/r.pal` lies beside `z/q.pal`, and its `db.00` is
/// restarted to `x/db.00.pal` again. makeblastdb 2.17.0's removal expands that alias file again,
/// and the second pass ends at `z/r.pal`, already being expanded ("Illegal configuration: DB alias
/// files are mutually recursive."), which `DeleteBlastDb` ignores: the old database has no LMDB
/// files, so nothing is removed and no "Deleted" line written; the new database of one volume is
/// built in `b` beside the old alias file, and its open ends with exit status 2 at that alias file
/// (`b`: the old `db.pal` and 7 new files, no metadata file; `x`, `z` unchanged). LOSAT's listing
/// ends at the same check and its run is NCBI's, except the message of the last open, which does
/// not restart the name (review r1 N-6 of #2342): `Could not find volume or alias file (db.00)
/// referenced in alias file (<b>/db).`. That message is not matched to NCBI's: line WQA-LOG's
/// Owner-delegated reading (its decision 274) of the Owner's Q-RGCUT=A of 2026-12-04 (a failed run
/// ends with an exit status other than 0, the failure's form is not matched to NCBI's) takes such a
/// message over a hand-edited database as no new item. On 46f91d27d6 the restart refused every
/// alias file found on the stack, and the build stopped with exit status 255 before it removed or
/// wrote a file.
#[test]
fn a_cycle_of_alias_files_with_one_beside_the_one_naming_it_ends_as_ncbi_s() {
    let guard = unique_dir("mkdb-kept-restart-cycle");
    let root = std::fs::canonicalize(guard.path()).unwrap();
    for dir in ["home", "in", "w", "b", "x", "z"] {
        std::fs::create_dir(root.join(dir)).unwrap();
    }
    std::fs::write(root.join("in").join("C.fa"), fasta('C', 2, 60)).unwrap();
    for (file, text) in [
        ("b/db.pal", "TITLE old\nDBLIST db.00\n"),
        ("x/db.00.pal", "TITLE o\nDBLIST q\n"),
        ("z/q.pal", "TITLE q\nDBLIST r\n"),
        ("z/r.pal", "TITLE r\nDBLIST db.00\n"),
    ] {
        std::fs::write(root.join(file), text).unwrap();
    }
    let blastdb = std::env::join_paths([root.join("x"), root.join("z")]).unwrap();
    let layout = Layout {
        _guard: guard,
        cwd: root.join("w"),
        b: root.join("b"),
        blastdb: Some(PathBuf::from(blastdb)),
        root,
    };
    let folder = |name: &str| file_bytes(&layout.root.join(name));
    let (old_alias, x, z) = (
        std::fs::read(layout.b.join("db.pal")).unwrap(),
        folder("x"),
        folder("z"),
    );
    let out = layout.b.join("db");
    let output = layout.build(&layout.cwd, 'C', out.to_str().unwrap(), "newC", &[]);
    let message = format!(
        "BLAST Database error: Could not find volume or alias file (db.00) referenced in alias \
         file ({}).\n",
        out.display()
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stderr).into_owned()
        ),
        (Some(2), losat::wording::losat_text(&message).into_owned()),
        "{stdout}"
    );
    assert!(!stdout.contains("\nDeleted existing "), "{stdout}");
    let mut files: Vec<String> = NEW_FILES
        .iter()
        .filter(|name| **name != "db.pjs")
        .map(|name| name.to_string())
        .collect();
    files.push("db.pal".to_string());
    files.sort();
    assert_eq!(db_files(&layout.b), files);
    assert!(
        std::fs::read(layout.b.join("db.pal")).unwrap() == old_alias,
        "the old alias file changed"
    );
    assert!(
        folder("x") == x && folder("z") == z,
        "the files of the folders of BLASTDB changed"
    );
    assert!(folder("w").is_empty(), "{:?}", db_files(&layout.cwd));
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

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:1762-1803
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1077-1124,1231,1294,1329
// PD-LOSAT-NCBI-DEFECTS exception #2199 (Owner 2026-12-22 15:03 JST 「推奨通り」: Q-DELDB-DEP=A)
/// The same build where the working directory is named `my data` (makeblastdb 2.17.0, probe of
/// 2026-12-27, line WQA-LOG, case input-space). NCBI's removal splits the output's absolute name at
/// the space and finds nothing, so O's volumes are there for its reader: it copies O into `b/db`,
/// and ends with exit status 2 at the open of the new database, whose name it splits too. LOSAT
/// copies O as well and ends with exit status 0 (exception #2199), the files of the working
/// directory as they were. LOSAT took O's volumes for absent: exit status 2, "Unable to open input".
#[test]
fn an_input_database_is_read_where_the_output_name_has_a_space() {
    let mut layout = Layout::with_other_alias_file("mkdb-kept-input-space");
    let folder = layout.root.join("my data");
    std::fs::rename(&layout.cwd, &folder).unwrap();
    layout.b = folder.join("b");
    layout.cwd = folder;
    let kept = file_bytes(&layout.cwd);

    let args = ["makeblastdb", "-in", "db", "-input_type", "blastdb"];
    let output = layout.losat(
        &layout.cwd,
        &[
            &args[..],
            &["-dbtype", "prot", "-out", "b/db", "-title", "copied"],
        ]
        .concat(),
    );
    assert_eq!(
        (
            output.status.code(),
            String::from_utf8_lossy(&output.stderr).into_owned()
        ),
        (Some(0), String::new()),
        "{output:?}"
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    let deleted = format!(
        "\nDeleted existing Protein BLAST database named {}\n",
        layout.b.join("db").display()
    );
    assert!(stdout.contains(&deleted), "{stdout}");
    assert!(
        file_bytes(&layout.cwd) == kept,
        "the files of the working directory changed"
    );
    let new = [
        "pdb", "phr", "pin", "pjs", "pog", "pos", "pot", "psq", "ptf", "pto",
    ];
    assert_eq!(
        db_files(&layout.b),
        new.map(|extension| format!("db.{extension}"))
    );
    let pjs = std::fs::read_to_string(layout.b.join("db.pjs")).unwrap();
    assert_eq!(pjs_number(&pjs, "number-of-letters"), 2100, "{pjs}");
}
