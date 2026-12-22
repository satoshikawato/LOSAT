use super::*;

use std::os::unix::fs::PermissionsExt;

/// The variable that names the folder of the copy of the test below that runs in a user
/// namespace.
const FOLDER: &str = "LOSAT_TEST_OPEN_ACCESS_FOLDER";

/// `open_permits` of making a file in `folder`, and whether the open makes it (the file is then
/// removed).
fn answers(folder: &Path) -> (bool, bool) {
    let asked = open_permits(folder, Access::WRITE_OK | Access::EXEC_OK);
    let file = folder.join("new.nal");
    let opened = std::fs::File::create(&file).is_ok();
    let _ = std::fs::remove_file(&file);
    (asked, opened)
}

// RL4 item access-one-form (review S54 of #2036, I2): the question of an open is asked with the
// IDs and capabilities of the open, the effective ones. A process whose real and effective IDs
// are equal and which has capabilities tells that form from `access` without root or
// set-user-ID: in a user namespace that keeps them (`unshare --keep-caps`), `access` refuses to
// make a file in a folder of mode 0555 of the user, which the open makes (probe of 2026-12-22).
// The test asks in this process and, where the system lets a user make such a namespace (not on
// a system that gives it no capabilities or makes none, where both answers are no or the copy
// does not start), in a copy of this test that `unshare` starts in one.
#[test]
fn open_permits_answers_as_the_open_does() {
    if let Some(folder) = std::env::var_os(FOLDER) {
        let (asked, opened) = answers(Path::new(&folder));
        println!("open_access asked={asked} opened={opened}");
        return;
    }
    let dir = crate::utils::test_dir::TempDir::unique("open-access");
    let (open, closed) = (dir.join("open"), dir.join("closed"));
    for (folder, mode) in [(&open, 0o755), (&closed, 0o555)] {
        std::fs::create_dir(folder).unwrap();
        std::fs::set_permissions(folder, std::fs::Permissions::from_mode(mode)).unwrap();
        let (asked, opened) = answers(folder);
        assert_eq!(asked, opened, "{}", folder.display());
    }
    #[cfg(target_os = "linux")]
    {
        let copy = std::process::Command::new("unshare")
            .args(["--user", "--map-current-user", "--keep-caps"])
            .arg(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "utils::open_access::tests::open_permits_answers_as_the_open_does",
            ])
            .args(["--nocapture", "--test-threads=1"])
            .env(FOLDER, &closed)
            .output();
        let line = copy.as_ref().ok().and_then(|copy| {
            String::from_utf8_lossy(&copy.stdout)
                .lines()
                .find_map(|line| line.strip_prefix("open_access ").map(str::to_owned))
        });
        match line {
            Some(line) => assert!(
                matches!(
                    line.as_str(),
                    "asked=true opened=true" | "asked=false opened=false"
                ),
                "in a user namespace that keeps its capabilities: {line}"
            ),
            None => eprintln!(
                "no copy in a user namespace: {:?}",
                copy.map(|copy| String::from_utf8_lossy(&copy.stderr).into_owned())
            ),
        }
    }
    std::fs::set_permissions(&closed, std::fs::Permissions::from_mode(0o755)).unwrap();
}
