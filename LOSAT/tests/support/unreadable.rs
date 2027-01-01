//! Directories that a run cannot read or remove, for the tests of failed removals and renames.

use std::ffi::OsStr;
use std::fs::Permissions;
use std::os::unix::fs::PermissionsExt;
use std::path::Path;

use super::TestDir;

/// A directory at `path` that holds a directory that cannot be read: removing it fails.
pub fn blocked(path: &Path) {
    std::fs::create_dir_all(path.join("u").join("x")).unwrap();
    std::fs::write(path.join("u").join("x").join("f"), b"x").unwrap();
    std::fs::set_permissions(path.join("u"), Permissions::from_mode(0o000)).unwrap();
}

/// Whether this process reads a directory that cannot be read (root does): the cases that need
/// one say nothing then.
pub fn running_as_root() -> bool {
    let dir = RestoredDir::new("root-check");
    blocked(&dir);
    std::fs::read_dir(dir.join("u")).is_ok()
}

/// A [`TestDir`] whose directories get their permissions back before it is removed.
pub struct RestoredDir(TestDir);

impl RestoredDir {
    pub fn new(label: &str) -> RestoredDir {
        RestoredDir(TestDir::new(label))
    }
}

impl std::ops::Deref for RestoredDir {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<OsStr> for RestoredDir {
    fn as_ref(&self) -> &OsStr {
        self.0.as_ref()
    }
}

impl Drop for RestoredDir {
    fn drop(&mut self) {
        writable(&self.0);
    }
}

/// Gives every directory at and below `dir` its permissions back.
fn writable(dir: &Path) {
    let _ = std::fs::set_permissions(dir, Permissions::from_mode(0o755));
    if let Ok(entries) = std::fs::read_dir(dir) {
        for entry in entries.map_while(Result::ok) {
            if entry.file_type().is_ok_and(|kind| kind.is_dir()) {
                writable(&entry.path());
            }
        }
    }
}
