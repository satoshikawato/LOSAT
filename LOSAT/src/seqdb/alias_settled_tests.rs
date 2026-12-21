//! Tests of `normalize_path_settled`: a settled result is one that `normalize_path` gives back
//! unchanged, which lets `Resolver::normal_name` take the volumes in the directory of a resolved
//! name without normalising that directory a second time (`resolve_in_recording`), and read only
//! the components below it of a directory under it (`normalize_path_under`).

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
