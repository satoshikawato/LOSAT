//! Tests of `normalize_path_settled`: a settled result is one that `normalize_path` gives back
//! unchanged, which lets `Resolver::normal_name` take the volumes in the directory of a resolved
//! name without normalising that directory a second time (`resolve_in_recording`), and read only
//! the components below it of a directory under it (`normalize_path_under`), as it reads those
//! below the working directory's normal form of a name found from the working directory. A
//! directory that the resolution has normalised last is not normalised again for the volumes that
//! follow it there (`Resolver::last_dir`).

#[cfg(unix)]
use super::{normalize_path, normalize_path_settled, normalize_path_under};

/// The bytes of `path`, as the resolution holds a path.
#[cfg(unix)]
fn bytes(path: &std::path::Path) -> Vec<u8> {
    use std::os::unix::ffi::OsStrExt;
    path.as_os_str().as_bytes().to_vec()
}

/// Links followed to their ends, `.` and `..` before and after links, a directory that does not
/// exist, the current directory and the root: each result is settled, is the result of
/// `normalize_path`, and normalises to itself.
#[cfg(unix)]
#[test]
fn a_settled_path_normalises_to_itself() {
    use std::os::unix::fs::symlink;
    let dir = crate::utils::test_dir::TempDir::unique("alias-settled");
    let root = dir.canonicalize().unwrap();
    std::fs::create_dir_all(root.join("real/sub")).unwrap();
    symlink(root.join("real"), root.join("abs")).unwrap();
    symlink("real", root.join("rel")).unwrap();
    symlink("rel", root.join("chain")).unwrap();
    symlink("../real/sub", root.join("real/up")).unwrap();
    let r = |tail: &str| [bytes(&root), b"/".to_vec(), tail.as_bytes().to_vec()].concat();
    let cases: [(Vec<u8>, Vec<u8>); 10] = [
        (r("abs/sub"), r("real/sub")),
        (r("rel/./sub/"), r("real/sub")),
        (r("chain/up"), r("real/sub")),
        (r("chain/../rel/sub"), r("real/sub")),
        (r("nothing/../rel"), r("real")),
        (r("abs/nothing/x"), r("real/nothing/x")),
        (r("real/sub/../.."), bytes(&root)),
        (b".".to_vec(), b".".to_vec()),
        (b"/".to_vec(), b"/".to_vec()),
        (Vec::new(), Vec::new()),
    ];
    for (path, want) in cases {
        let shown = String::from_utf8_lossy(&path).into_owned();
        let (normal, settled) = normalize_path_settled(&path);
        assert_eq!(normal, want, "{shown}");
        assert!(settled, "{shown}");
        assert_eq!(normalize_path(&path), normal, "{shown}");
        assert_eq!(
            normalize_path_settled(&normal),
            (normal.clone(), true),
            "{shown}"
        );
    }
}

/// A chain of links longer than the depth limit (1,024 links) leaves a link in the result, which
/// a second normalisation follows: the result is not settled, and `normal_name` normalises it
/// again as NCBI does.
#[cfg(unix)]
#[test]
fn a_result_at_the_link_depth_limit_is_not_settled() {
    use std::os::unix::fs::symlink;
    let dir = crate::utils::test_dir::TempDir::unique("alias-unsettled");
    let root = dir.canonicalize().unwrap();
    std::fs::create_dir_all(root.join("real/sub")).unwrap();
    const LINKS: usize = 1_100;
    for i in 0..LINKS {
        symlink(format!("l{}", i + 1), root.join(format!("l{i}"))).unwrap();
    }
    symlink("real", root.join(format!("l{LINKS}"))).unwrap();
    let path = [bytes(&root), b"/l0/sub".to_vec()].concat();
    let (normal, settled) = normalize_path_settled(&path);
    assert!(!settled);
    assert_eq!(normal, [bytes(&root), b"/l1024/sub".to_vec()].concat());
    assert_eq!(
        normalize_path(&normal),
        [bytes(&root), b"/real/sub".to_vec()].concat()
    );
}

/// A path under a settled directory: `normalize_path_under` gives what `normalize_path` gives of
/// the whole path, settled or not, for links below the directory, `..` that leaves it, separators
/// doubled or at the end, nothing below it, and a chain of links past the depth limit (the count
/// starts below the directory as it starts in the whole path).
#[cfg(unix)]
#[test]
fn a_path_under_a_settled_directory_normalises_as_the_whole_path() {
    use std::os::unix::fs::symlink;
    let dir = crate::utils::test_dir::TempDir::unique("alias-under");
    let root = dir.canonicalize().unwrap();
    std::fs::create_dir_all(root.join("real/sub")).unwrap();
    symlink(root.join("real"), root.join("abs")).unwrap();
    symlink("real", root.join("rel")).unwrap();
    symlink("rel", root.join("chain")).unwrap();
    symlink("../real/sub", root.join("real/up")).unwrap();
    const LINKS: usize = 1_100;
    for i in 0..LINKS {
        symlink(format!("l{}", i + 1), root.join(format!("l{i}"))).unwrap();
    }
    symlink("real", root.join(format!("l{LINKS}"))).unwrap();
    let settled = bytes(&root);
    assert_eq!(normalize_path_settled(&settled), (settled.clone(), true));
    for rest in [
        "abs/sub",
        "rel/./sub/",
        "chain/up",
        "chain/../rel/sub",
        "nothing/../rel",
        "abs/nothing/x",
        "real/sub/../..",
        "../x",
        "../../..",
        "/abs",
        "real//sub",
        "",
        "/",
        "l0/sub",
    ] {
        let whole = [settled.as_slice(), b"/", rest.as_bytes()].concat();
        assert_eq!(
            normalize_path_under(&settled, rest.as_bytes()),
            normalize_path_settled(&whole),
            "{rest}"
        );
    }
}

/// Each way a database name is found (as given, from the working directory, from `BLASTDB`,
/// through an alias file: in its directory, under it, as the local copy in the working directory,
/// from the working directory along the search path, by absolute paths in a third directory, two
/// of them in one directory) gives the volume names that the
/// normalisation of each whole directory gives, as NCBI names them: for a working directory that
/// is its own normal form, one reached through a link (whose spelling is the local copy's), one
/// past the link depth limit (whose normal form is not settled), and one whose name holds the
/// splitter (whose first directory on the search path is a link that its normal form does not
/// follow).
#[cfg(unix)]
#[test]
fn a_name_found_each_way_is_named_as_its_whole_directory_normalises() {
    use super::super::SeqType;
    use super::{resolve_in, SearchPath};
    use std::os::unix::fs::symlink;
    let dir = crate::utils::test_dir::TempDir::unique("alias-found");
    let root = dir.canonicalize().unwrap();
    let data = root.join("data");
    std::fs::create_dir_all(data.join("sub")).unwrap();
    std::fs::create_dir_all(root.join("work/deep")).unwrap();
    std::fs::create_dir_all(root.join("x:y")).unwrap();
    for volume in ["n0", "n1", "sub/n2"] {
        std::fs::write(data.join(format!("{volume}.nin")), b"").unwrap();
    }
    std::fs::write(data.join("al.nal"), "DBLIST n0 sub/n2\n").unwrap();
    std::fs::write(data.join("al2.nal"), "DBLIST ../../link/n1\n").unwrap();
    symlink(&data, root.join("link")).unwrap();
    std::fs::create_dir_all(root.join("als")).unwrap();
    let link_at = |tail: &str| format!("{}/link/{tail}", root.display());
    std::fs::write(
        root.join("als/abs.nal"),
        format!(
            "DBLIST {} {} {}\n",
            link_at("n0"),
            link_at("n1"),
            link_at("sub/n2")
        ),
    )
    .unwrap();
    symlink("data", root.join("x")).unwrap();
    // The normalisation of `l0` stops at the depth limit on `l1024`, a link to `data` that the
    // system's look-up follows (it follows at most 40 links in a path).
    const LINKS: usize = 1_024;
    for i in 0..LINKS {
        symlink(format!("l{}", i + 1), root.join(format!("l{i}"))).unwrap();
    }
    symlink("data", root.join(format!("l{LINKS}"))).unwrap();
    let r = |tail: &str| [bytes(&root), b"/".to_vec(), tail.as_bytes().to_vec()].concat();
    let s = |tail: &str| String::from_utf8(r(tail)).unwrap();
    let (n0, n1, n2) = (r("data/n0"), r("data/n1"), r("data/sub/n2"));
    let (link_n0, al2, link) = (s("link/n0"), s("data/al2"), s("link"));
    let blastdb_two = format!("{}:{}", s("work"), s("x"));
    // (working directory, BLASTDB, -db, volumes)
    let cases: [(&str, Option<&str>, &str, Vec<Vec<u8>>); 14] = [
        ("work", None, link_n0.as_str(), vec![n0.clone()]),
        ("data", None, "n0", vec![n0.clone()]),
        ("link", None, "n0", vec![n0.clone()]),
        ("work", None, "../link/sub/n2", vec![n2.clone()]),
        ("work/deep", None, "../../x/n1", vec![n1.clone()]),
        ("l0", None, "n0", vec![n0.clone()]),
        ("l0", None, "./n0", vec![n0.clone()]),
        ("x:y", None, "n0", vec![n0.clone()]),
        ("work", Some(link.as_str()), "n0", vec![n0.clone()]),
        ("work", Some(blastdb_two.as_str()), "n0", vec![n0.clone()]),
        ("link", None, "al", vec![n0.clone(), n2.clone()]),
        ("data", None, "al", vec![n0.clone(), n2.clone()]),
        ("work/deep", None, al2.as_str(), vec![n1.clone()]),
        ("work/deep", None, "../../als/abs", vec![n0, n1, n2]),
    ];
    for (cwd, blastdb, db, want) in cases {
        let search = SearchPath::new(&root.join(cwd), blastdb.map(std::ffi::OsStr::new), None);
        let tree = resolve_in(db.as_bytes(), SeqType::Nucleotide, &search)
            .unwrap_or_else(|error| panic!("{cwd} {blastdb:?} {db}: {error}"));
        assert_eq!(tree.volumes, want, "{cwd} {blastdb:?} {db}");
    }
}

/// The resolution keeps the directory it normalised last (`Resolver::last_dir`): the next volume
/// in the directory of the same bytes takes that result, wherever the directory lies (here neither
/// under the name's directory nor under the working directory), and other bytes are normalised,
/// as are the first bytes again after them. The link is changed between the two only to show
/// which result a volume takes: in a search the files stay as they are while the database is
/// opened.
#[cfg(unix)]
#[test]
fn a_directory_is_normalised_once_in_a_resolution() {
    use super::super::SeqType;
    use super::{Resolver, SearchPath};
    use std::os::unix::fs::symlink;
    let dir = crate::utils::test_dir::TempDir::unique("alias-once");
    let root = dir.canonicalize().unwrap();
    for sub in ["a/sub", "b/sub", "work"] {
        std::fs::create_dir_all(root.join(sub)).unwrap();
    }
    symlink("a", root.join("via")).unwrap();
    let r = |tail: &str| [bytes(&root), b"/".to_vec(), tail.as_bytes().to_vec()].concat();
    let search = SearchPath::new(&root.join("work"), None, None);
    let mut resolver = Resolver {
        seqtype: SeqType::Nucleotide,
        recurse: Vec::new(),
        local_dir: search.cwd.clone(),
        search: Some(&search),
        record: None,
        display_dir: None,
        written: None,
        absent: &search.absent,
        noted: None,
        settled_dir: None,
        last_dir: None,
    };
    let via = r("via/sub");
    assert_eq!(resolver.normal_dir(&via), (&r("a/sub")[..], true));
    std::fs::remove_file(root.join("via")).unwrap();
    symlink("b", root.join("via")).unwrap();
    assert_eq!(normalize_path_settled(&via), (r("b/sub"), true));
    assert_eq!(resolver.normal_dir(&via), (&r("a/sub")[..], true));
    assert_eq!(
        resolver.normal_dir(&r("via/./sub")),
        (&r("b/sub")[..], true)
    );
    assert_eq!(resolver.normal_dir(&via), (&r("b/sub")[..], true));
    assert_eq!(resolver.normal_dir(&r("b/sub")), (&r("b/sub")[..], true));
}
