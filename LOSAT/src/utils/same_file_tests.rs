use super::*;

#[test]
fn the_spellings_of_one_path_share_a_form() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-same-file-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("sub")).unwrap();
    std::fs::write(dir.join("a"), b"a").unwrap();
    std::fs::write(dir.join("b"), b"b").unwrap();
    let a = path_identity(&dir.join("a")).unwrap();
    assert_eq!(path_identity(&dir.join("sub/../a")), Some(a.clone()));
    assert_eq!(path_identity(&dir.join("./sub/./../a")), Some(a.clone()));
    assert_ne!(path_identity(&dir.join("b")), Some(a));
    // A file that is not there has no form (NCBI creates `-out` later).
    assert_eq!(path_identity(&dir.join("sub/../none")), None);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_lexical_form_resolves_dots_by_name() {
    let root = Path::new(if cfg!(windows) { "C:\\" } else { "/" });
    let at = |tail: &str| lexical_absolute(&root.join(tail)).unwrap();
    assert_eq!(at("a/./b/../c"), root.join("a").join("c"));
    // `..` at the root stays there.
    assert_eq!(at("../../a"), root.join("a"));
    assert_eq!(at("a/b/../../.."), root.to_path_buf());
    // A relative name is taken from the current directory.
    let cwd = std::env::current_dir().unwrap();
    assert_eq!(
        lexical_absolute(Path::new("x/./y/../z")),
        lexical_absolute(&cwd.join("x/z"))
    );
}

#[test]
fn same_file_target_matches_aliases_and_missing_targets() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-same-file-target-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("sub")).unwrap();
    let a = dir.join("a.fa");
    let b = dir.join("b.fa");
    std::fs::write(&a, b">a\nACGT\n").unwrap();
    std::fs::write(&b, b">b\nTGCA\n").unwrap();

    assert!(same_file_target(&a, &a));
    assert!(same_file_target(&dir.join("sub/../a.fa"), &a));
    assert!(!same_file_target(&a, &b));
    // Directories are never matched (opening a directory as -logfile falls back to stderr).
    assert!(!same_file_target(&dir.join("sub"), &dir.join("sub")));
    assert!(!same_file_target(&dir.join("sub"), &a));
    // Existing vs non-existent are distinct.
    let missing = dir.join("missing.fa");
    assert!(!same_file_target(&a, &missing));
    assert!(!same_file_target(&missing, &a));
    // Two spellings of the same missing file match.
    assert!(same_file_target(&missing, &dir.join("sub/../missing.fa")));
    assert!(!same_file_target(&missing, &dir.join("other_missing.fa")));
    assert_eq!(
        created_file_name(&missing).as_deref(),
        Some(std::ffi::OsStr::new("missing.fa"))
    );
    assert_eq!(created_file_name(&a), None);
    assert_eq!(created_file_name(&dir.join("sub")), None);

    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let sym_a = dir.join("link_a.fa");
        symlink(&a, &sym_a).unwrap();
        assert!(same_file_target(&sym_a, &a));
        assert!(same_file_target(&a, &sym_a));

        let hard_a = dir.join("hard_a.fa");
        std::fs::hard_link(&a, &hard_a).unwrap();
        assert!(same_file_target(&hard_a, &a));

        let dir_link = dir.join("dir_link");
        symlink(dir.join("sub"), &dir_link).unwrap();
        assert!(same_file_target(
            &dir_link.join("../a.fa"),
            &dir.join("a.fa")
        ));
        assert!(same_file_target(
            &dir_link.join("../missing.fa"),
            &dir.join("missing.fa")
        ));

        let dangling = dir.join("dangling.fa");
        symlink(&missing, &dangling).unwrap();
        assert!(same_file_target(&dangling, &missing));
        assert!(same_file_target(&missing, &dangling));
        // The file that opening a missing name creates is its target's.
        assert_eq!(
            created_file_name(&dangling).as_deref(),
            Some(std::ffi::OsStr::new("missing.fa"))
        );
        assert_eq!(created_file_name(&sym_a), None);

        // Character devices such as /dev/null are never matched.
        assert!(!same_file_target(
            Path::new("/dev/null"),
            Path::new("/dev/null")
        ));
    }

    let _ = std::fs::remove_dir_all(&dir);
}

/// The resolution name by name (`resolved_by_names`, for a platform without `canonicalize`: LOSAT
/// Web's engine) gives what `canonicalize` (`realpath(3)`) gives: a relative and an absolute name,
/// `.` and `..`, a link to a directory (relative and absolute, a link to a link, `..` after a
/// link: the link's parent), a file, and nothing for a missing name, a name or a final `/` after
/// a file and a loop of links (line NP WW4b1, 2026-11-27): Linux's `realpath(3)`, not macOS's,
/// which resolves some of the latter (and `canonical_path` there follows the kernel: below).
#[cfg(unix)]
#[test]
fn a_path_resolved_by_its_names_is_canonicalize_s() {
    use std::os::unix::fs::symlink;
    let out = crate::utils::test_dir::TempDir::unique("same-file-names");
    let root = std::fs::canonicalize(out.join(".")).unwrap();
    std::fs::create_dir_all(root.join("a/b/c")).unwrap();
    std::fs::write(root.join("a/file"), b"x").unwrap();
    symlink("a/b", root.join("rel")).unwrap();
    symlink(root.join("a/b/c"), root.join("abs")).unwrap();
    symlink("rel", root.join("chain")).unwrap();
    symlink("loop2", root.join("loop1")).unwrap();
    symlink("loop1", root.join("loop2")).unwrap();
    symlink("a/file", root.join("tofile")).unwrap();
    symlink("a/file/", root.join("tofile_dir")).unwrap();
    for name in [
        "a",
        "a/",
        "a/b/c/",
        "a/./b/../b/c",
        "rel",
        "rel/c",
        "rel/..",
        "abs/..",
        "chain/c/../..",
        "abs",
        ".",
        "a/b/c/../../..",
        "a/file",
        "rel/../file",
        "tofile",
    ] {
        let path = root.join(name);
        assert_eq!(
            resolved_by_names(&path),
            Some(std::fs::canonicalize(&path).unwrap()),
            "{name}"
        );
    }
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_files.cpp:196-201
    // NCBI's code calls no `realpath(3)`: it opens files through the kernel
    // (`CWriteDB_File::Create`'s `ofstream::open` fails there with `ENOTDIR` and writes nothing).
    // macOS's `realpath(3)` resolves `..`, `.` or a final `/`
    // after a file, which its kernel refuses (`ENOTDIR`) as Linux's does, except a final `/` after
    // a link to a file, which its `stat(2)` follows (Platform checks probe 48481441905, arm64 and
    // x64 alike); `canonical_path` gives what the kernel finds.
    let darwin_realpath = |name: &str| match name {
        "a/file/.." => Some(root.join("a")),
        "a/file/" | "tofile/" | "tofile_dir" => Some(root.join("a/file")),
        _ => None,
    };
    for name in [
        "missing",
        "a/file/x",
        "a/file/..",
        "a/file/",
        "tofile/",
        "tofile_dir",
        "loop1",
        "rel/missing/..",
    ] {
        let path = root.join(name);
        let realpath = if cfg!(target_os = "macos") {
            darwin_realpath(name)
        } else {
            None
        };
        assert_eq!(std::fs::canonicalize(&path).ok(), realpath, "{name}");
        let found = (cfg!(target_os = "macos") && name == "tofile/").then(|| root.join("a/file"));
        assert_eq!(canonical_path(&path), found, "{name}");
        assert_eq!(resolved_by_names(&path), None, "{name}");
    }
    // A relative name is read from the current directory.
    let here = std::env::current_dir().unwrap();
    assert_eq!(
        resolved_by_names(Path::new(".")),
        Some(std::fs::canonicalize(&here).unwrap())
    );
    // `canonical_path` is `canonicalize` where the platform has it.
    assert_eq!(
        canonical_path(&root.join("rel/c")),
        Some(root.join("a/b/c"))
    );
}

/// `same_file_target` as it was before [`LogTarget`] (line WQA D41, P4 recovery F1), kept as the
/// tests' oracle: both paths read for each pair, and two missing paths each resolved in full
/// (their chain of links, then their folder) before they are compared.
fn old_same_file_target(log_path: &Path, input_path: &Path) -> bool {
    match (std::fs::metadata(log_path), std::fs::metadata(input_path)) {
        (Ok(log_meta), Ok(input_meta)) => {
            if log_meta.is_dir() || input_meta.is_dir() {
                return false;
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::{FileTypeExt, MetadataExt};
                if log_meta.file_type().is_char_device() {
                    return false;
                }
                (log_meta.dev(), log_meta.ino()) == (input_meta.dev(), input_meta.ino())
            }
            #[cfg(windows)]
            {
                if let (Some(a), Some(b)) = (windows_file_id(log_path), windows_file_id(input_path))
                {
                    return a == b;
                }
                path_identity(log_path)
                    .zip(path_identity(input_path))
                    .is_some_and(|(a, b)| a == b)
            }
            #[cfg(not(any(unix, windows)))]
            {
                path_identity(log_path)
                    .zip(path_identity(input_path))
                    .is_some_and(|(a, b)| a == b)
            }
        }
        (Err(_), Err(_)) => {
            let (Some(a), Some(b)) = (
                old_resolve_missing_target(log_path),
                old_resolve_missing_target(input_path),
            ) else {
                return false;
            };
            old_paths_equal(&a, &b, cfg!(windows))
        }
        _ => false,
    }
}

/// `resolve_missing_target` as it was before line WQA D41's F1 (the oracle's).
fn old_resolve_missing_target(path: &Path) -> Option<PathBuf> {
    const MAX_HOPS: usize = 40;
    let mut current = path.to_path_buf();
    for _ in 0..MAX_HOPS {
        match std::fs::symlink_metadata(&current) {
            Ok(meta) if meta.file_type().is_symlink() => {
                let target = std::fs::read_link(&current).ok()?;
                current = if target.is_absolute() {
                    target
                } else {
                    match current.parent() {
                        Some(parent) if !parent.as_os_str().is_empty() => parent.join(target),
                        _ => target,
                    }
                };
            }
            _ => break,
        }
    }
    if std::fs::symlink_metadata(&current)
        .is_ok_and(|meta| meta.file_type().is_symlink() || meta.is_dir())
    {
        return None;
    }
    let file_name = current.file_name()?;
    let parent = match current.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    let resolved_parent = match canonical_path(parent) {
        Some(canonical) => canonical,
        None => lexical_absolute(parent)?,
    };
    Some(resolved_parent.join(file_name))
}

/// `paths_equal` as it was before line WQA D41's F1 (the oracle's), the Windows body where
/// `windows` (on every platform, so that the tests check the Windows rule everywhere).
fn old_paths_equal(a: &Path, b: &Path, windows: bool) -> bool {
    if windows {
        let (Some(a_parent), Some(b_parent)) = (a.parent(), b.parent()) else {
            return a == b;
        };
        let (Some(a_name), Some(b_name)) = (a.file_name(), b.file_name()) else {
            return a == b;
        };
        a_parent == b_parent
            && a_name
                .as_encoded_bytes()
                .eq_ignore_ascii_case(b_name.as_encoded_bytes())
    } else {
        a == b
    }
}

/// Line WQA D41, P4 recovery F1: a [`LogTarget`], read once and compared with every input in
/// turn, answers each pair as the old `same_file_target` did ([`old_same_file_target`]), for
/// paths where comparing last names first could go wrong: a missing name in another folder with
/// the same last name, `.` and `..` (also after a missing folder, resolved by name), a missing
/// folder, a final `/`, case variants, a relative name; on Unix also dangling links whose target's
/// last name equals or differs from the link's or the other path's name, a chain of links (40
/// hops resolve, 41 do not), an absolute link, a link to a folder, a loop, existing files and
/// links to them, folders and `/dev/null`. Each path is a `-logfile` candidate and an input.
/// Line WQA D35, P4 recovery (P4-CAUSE fix 2): the input's own entry is read first (`lstat`),
/// so the pairs hold each of its branches: no entry (a missing name, also in a linked folder with
/// the log's last name, after a missing folder or after a file, without a last name), an entry
/// that is not a link (a file, a folder, a FIFO, `/dev/null`) and a link (dangling, a chain,
/// to a file, to a FIFO, a loop). Fix 3: [`LogTarget::same_file_read`] with the reading of a
/// search path's walk (no regular file there) answers each pair as the old formula too.
#[test]
fn a_log_target_answers_every_pair_as_the_old_formula() {
    let out = crate::utils::test_dir::TempDir::unique("same-file-pairs");
    let root: &Path = &out;
    std::fs::create_dir_all(root.join("a/sub")).unwrap();
    std::fs::create_dir_all(root.join("b")).unwrap();
    std::fs::write(root.join("a/e.fa"), b">e\nACGT\n").unwrap();
    let mut paths: Vec<PathBuf> = [
        "a/t.fa",
        "b/t.fa",
        "b/T.fa",
        "a/u.fa",
        "a/./t.fa",
        "a/sub/../t.fa",
        "a/sub/../../b/t.fa",
        "nodir/t.fa",
        "nodir/./t.fa",
        "nodir/../a/t.fa",
        "nodir/sub/../t.fa",
        "b/t.fa/",
        "a/e.fa",
        "a/sub/../e.fa",
        "a/e.fa/t.fa",
        "a/sub",
        "a/.",
        "a/..",
        "nodir/..",
    ]
    .iter()
    .map(|name| root.join(name))
    .collect();
    let relative = format!(
        "losat-same-file-missing-{}.fa",
        crate::utils::test_dir::process_id()
    );
    paths.push(PathBuf::from(&relative));
    paths.push(std::env::current_dir().unwrap().join(&relative));
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        // Dangling links: the target's last name (t.fa) is not the link's.
        symlink("../b/t.fa", root.join("a/l_t")).unwrap();
        symlink("t.fa", root.join("b/u.fa")).unwrap();
        symlink("c2", root.join("a/c1")).unwrap();
        symlink("../b/t.fa", root.join("a/c2")).unwrap();
        symlink(root.join("a/t.fa"), root.join("b/abs_t")).unwrap();
        symlink("../b/T.fa", root.join("a/l_case")).unwrap();
        // Links to a folder, to a file, and a loop.
        symlink("a", root.join("dirlink")).unwrap();
        symlink("sub", root.join("a/l_sub")).unwrap();
        symlink("e.fa", root.join("a/l_e")).unwrap();
        // A FIFO (an entry that is not a regular file, the same file as itself) and a link to it.
        // Linux only: rustix has no mkfifoat on macOS.
        #[cfg(target_os = "linux")]
        {
            rustix::fs::mkfifoat(
                rustix::fs::CWD,
                root.join("a/fifo"),
                rustix::fs::Mode::RUSR | rustix::fs::Mode::WUSR,
            )
            .unwrap();
            symlink("fifo", root.join("a/l_fifo")).unwrap();
            paths.extend(["a/fifo", "a/l_fifo"].iter().map(|name| root.join(name)));
        }
        symlink("loop2", root.join("a/loop1")).unwrap();
        symlink("loop1", root.join("a/loop2")).unwrap();
        // k0 -> k1 -> ... -> k40 -> k41 (missing): 40 links from k1, 41 from k0.
        for hop in 0..=40 {
            symlink(format!("k{}", hop + 1), root.join(format!("a/k{hop}"))).unwrap();
        }
        paths.extend(
            [
                "a/l_t",
                "b/u.fa",
                "a/c1",
                "a/c2",
                "b/abs_t",
                "a/l_case",
                "dirlink/t.fa",
                "dirlink/../b/t.fa",
                "dirlink",
                "a/l_sub",
                "a/l_sub/../t.fa",
                "a/l_e",
                "a/loop1",
                "a/k0",
                "a/k1",
                "a/k41",
            ]
            .iter()
            .map(|name| root.join(name)),
        );
        paths.push(PathBuf::from("/dev/null"));
    }
    // One target per candidate, reused for every input, as the -logfile check reads them.
    let targets: Vec<LogTarget> = paths.iter().cloned().map(LogTarget::new).collect();
    for input in &paths {
        // What the walk of a search path reads at the input (`seqdb::alias::exists`).
        let not_a_file = !std::fs::metadata(input).is_ok_and(|meta| meta.is_file());
        for target in &targets {
            let log = target.path();
            let old = old_same_file_target(log, input);
            assert_eq!(
                target.same_file(input),
                old,
                "{} vs {}",
                log.display(),
                input.display()
            );
            assert_eq!(
                target.same_file_read(input, not_a_file),
                old,
                "{} vs {} read",
                log.display(),
                input.display()
            );
            assert_eq!(
                same_file_target(log, input),
                old,
                "{} vs {}",
                log.display(),
                input.display()
            );
        }
    }
    // What the old formula says on a few of them (so that the oracle is the rule it stands for).
    let same = |log: &str, input: &str| same_file_target(&root.join(log), &root.join(input));
    assert!(!same("a/t.fa", "b/t.fa"));
    assert!(same("a/t.fa", "a/sub/../t.fa"));
    assert!(same("nodir/t.fa", "nodir/./t.fa"));
    assert!(!same("nodir/t.fa", "a/t.fa"));
    assert_eq!(same("b/T.fa", "b/t.fa"), cfg!(windows));
    #[cfg(unix)]
    {
        assert!(same("a/l_t", "b/t.fa"));
        assert!(same("b/t.fa", "a/l_t"));
        assert!(same("b/u.fa", "b/t.fa"));
        assert!(!same("b/u.fa", "a/u.fa"));
        assert!(same("a/c1", "b/t.fa"));
        assert!(same("a/c1", "a/l_t"));
        assert!(same("b/abs_t", "a/t.fa"));
        assert!(same("dirlink/t.fa", "a/t.fa"));
        assert!(!same("a/l_case", "b/t.fa"));
        assert!(same("a/k1", "a/k41"));
        #[cfg(target_os = "linux")]
        assert!(same("a/fifo", "a/l_fifo"));
        assert!(!same("a/e.fa/t.fa", "a/t.fa"));
        assert!(!same("a/k0", "a/k41"));
        assert!(!same("a/loop1", "a/loop1"));
    }
}

/// Line WQA D41, P4 recovery F1: the last names that `LogTarget::same_file` compares first
/// differ (`last_names_differ_by`) only where the resolved paths differ as `paths_equal` compares
/// them, with each platform's rule (`fold_case`: Windows folds ASCII case), and they differ
/// wherever the paths in one folder do: the old `paths_equal` ([`old_paths_equal`]) is the
/// oracle, and `paths_equal_by` is it.
#[test]
fn the_last_names_differ_only_where_the_resolved_paths_do() {
    let names = [
        "t.fa",
        "T.fa",
        "t.FA",
        "u.fa",
        "t.fa.",
        "t",
        "\u{e4}.fa",
        "\u{c4}.fa",
    ];
    let folders = [Path::new("/x/a"), Path::new("/x/b"), Path::new("/x/a/")];
    for fold_case in [false, true] {
        for a_name in names {
            for b_name in names {
                // The names as the chains end in them (any folder), and as resolved.
                let differ = last_names_differ_by(
                    &Path::new("c").join(a_name),
                    &Path::new("d/e").join(b_name),
                    fold_case,
                );
                for a_folder in folders {
                    for b_folder in folders {
                        let (a, b) = (a_folder.join(a_name), b_folder.join(b_name));
                        let old = old_paths_equal(&a, &b, fold_case);
                        assert_eq!(paths_equal_by(&a, &b, fold_case), old, "{a:?} {b:?}");
                        if differ {
                            assert!(!old, "{a:?} {b:?} fold {fold_case}");
                        }
                        if a_folder == b_folder {
                            assert_eq!(differ, !old, "{a:?} {b:?} fold {fold_case}");
                        }
                    }
                }
            }
        }
    }
    assert!(!last_names_differ_by(
        Path::new("/x/a/t.fa"),
        Path::new("/y/T.fa"),
        true
    ));
    assert!(last_names_differ_by(
        Path::new("/x/a/t.fa"),
        Path::new("/y/T.fa"),
        false
    ));
    assert_eq!(FOLD_NAME_CASE, cfg!(windows));
}
