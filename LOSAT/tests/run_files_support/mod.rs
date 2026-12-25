//! The receivers of a run's files that the unit tests of `report::run_files`
//! (`report/run_files_tests.rs`) and of `web_adapter` (`web_adapter_tests.rs`) both use, read by
//! both through `#[path]`: one copy, outside the source directory of either crate once the shared
//! layer and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

use std::ffi::OsStr;
use std::io;
use std::sync::{Arc, Mutex};

use crate::report::run_files::{FileReceiver, FileStream, PssmTarget, RunFile, RunFiles};

/// A receiver that takes its files as they are written (`FileReceiver::open`): the events of each
/// file in order, `open`, each write at its offset, each change of length, `end` (line NP WW3a,
/// D-WW3-6 and D-WW3-9).
#[derive(Default)]
pub(super) struct Streamed(pub(super) Arc<Mutex<Vec<String>>>);

struct StreamedFile(String, Arc<Mutex<Vec<String>>>);

impl FileStream for StreamedFile {
    fn write_at(&mut self, offset: u64, bytes: &[u8]) -> io::Result<()> {
        let text = String::from_utf8_lossy(bytes);
        self.1
            .lock()
            .unwrap()
            .push(format!("{} @{offset} {text}", self.0));
        Ok(())
    }

    fn set_len(&mut self, length: u64) -> io::Result<()> {
        self.1
            .lock()
            .unwrap()
            .push(format!("{} length {length}", self.0));
        Ok(())
    }
}

impl Drop for StreamedFile {
    fn drop(&mut self) {
        self.1.lock().unwrap().push(format!("{} end", self.0));
    }
}

impl FileReceiver for Streamed {
    fn receive(&self, name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        panic!("a whole file: {}", String::from_utf8_lossy(name));
    }

    fn open(&self, name: &[u8]) -> Option<Box<dyn FileStream>> {
        let name = String::from_utf8_lossy(name).into_owned();
        self.0.lock().unwrap().push(format!("{name} opened"));
        Some(Box::new(StreamedFile(name, self.0.clone())))
    }
}

/// A receiver whose run writes its working directory through the file system (makeblastdb of
/// LOSAT Web, `FileReceiver::writes_working_directory`), taking its other files as they are
/// written (`Streamed`).
#[derive(Default)]
pub(super) struct WritesDirectory(pub(super) Streamed);

impl FileReceiver for WritesDirectory {
    fn receive(&self, name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        panic!("a whole file: {}", String::from_utf8_lossy(name));
    }

    fn open(&self, name: &[u8]) -> Option<Box<dyn FileStream>> {
        self.0.open(name)
    }

    fn writes_working_directory(&self) -> bool {
        true
    }
}

/// The run's file of a PSSM name (`RunFiles::pssm_target`).
pub(super) fn pssm_file(files: &RunFiles, name: &str) -> RunFile {
    match files.pssm_target("out_pssm", OsStr::new(name)) {
        PssmTarget::File(file) => file,
        _ => panic!("{name}: a PSSM file"),
    }
}
