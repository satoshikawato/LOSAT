//! The runs of the command line's tools besides the searches (`losat_web2_tool`, docs/web/abi_v2.md
//! §4, §5; line NP WW3a, 2026-11-22; line RG-F3p7; line NP WW4b1, 2026-11-27; line NP WW4c,
//! 2026-11-28; line WPUB item S14, 2026-12-21): `windowmasker`, `blast_formatter`, `makeblastdb`,
//! `dustmasker`, `segmasker`, `convert2blastmask` and `blastdbcmd`, with the command line's words,
//! in the run's working directory (`run::enter_run_directory`), whose files they read by name as
//! the command line reads them in its directory. Standard input is the null device (empty),
//! standard output goes to stream 11 and standard error to stream 3, then the exit status goes to
//! stream 2 (`{"status":N}`).
//!
//! `windowmasker`, `blast_formatter`, `blastdbcmd` and the masking tools write their files
//! (`-out FILE`, `-logfile FILE`) to stream
//! 12, each as it is written, so that no output is held whole (D-WW3-6: human counts are 724 MB, a
//! genome masked as FASTA 3.1 GB): each write at its offset, as the system writes a file that a run
//! opens twice (`-out x -logfile x`, D-WW3-9). `makeblastdb` writes, reads back, renames and
//! removes the files of its database in the run's working directory through the file system, as on
//! the command line (D-WW4b-1): the host gives a tool run a working directory that it can write
//! (abi_v2.md §3), and hands the files that the run left there to its caller when the run ends. A
//! database that the model puts outside the run's directory (`-out ../db`, `-out /tmp/db`) is made
//! in the host's folder `/outside` and goes to stream 12 under its names when the run ends
//! (`ToolFiles::outside`; line NP WW4i, 2026-11-28).

use std::io::{self, Write};
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::Arc;

use losat::web_adapter::{
    blast_formatter_read_files, blastdbcmd_read_files, convert2blastmask_read_files,
    dustmasker_read_files, segmasker_read_files, windowmasker_read_files, CallerRun, FileReceiver,
    FileStream, RunFiles, PROGRAMS,
};

use crate::emit::{
    emit, StreamWriter, CHUNK, FRAME_BEGIN, FRAME_BYTES, FRAME_END, FRAME_TRUNCATE,
    STREAM_DIAGNOSTICS, STREAM_PRINTED, STREAM_RESPONSE, STREAM_TOOL_FILES,
};

/// The tools that a tool run runs: `windowmasker`, `blast_formatter`, `makeblastdb`, `dustmasker`,
/// `segmasker`, `convert2blastmask` and `blastdbcmd`.
pub const TOOLS: &[&str] = &[
    "windowmasker",
    "blast_formatter",
    "makeblastdb",
    "dustmasker",
    "segmasker",
    "convert2blastmask",
    "blastdbcmd",
];

/// A tool that a tool run runs (`TOOLS`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum ToolKind {
    WindowMasker,
    BlastFormatter,
    Makeblastdb,
    DustMasker,
    SegMasker,
    Convert2BlastMask,
    Blastdbcmd,
}

/// The tool `words[0]` and its words after the name; `Err` for a name that is not a tool that
/// LOSAT Web runs: another program of the command line (`PROGRAMS`: a search, which
/// `losat_web2_run` runs, or a tool that LOSAT Web does not run yet), or no program.
fn tool<'a>(words: &'a [&'a str]) -> Result<(ToolKind, &'a [&'a str]), String> {
    let (name, arguments) = words.split_first().unwrap_or((&"", &[]));
    match *name {
        "windowmasker" => Ok((ToolKind::WindowMasker, arguments)),
        "blast_formatter" => Ok((ToolKind::BlastFormatter, arguments)),
        "makeblastdb" => Ok((ToolKind::Makeblastdb, arguments)),
        "dustmasker" => Ok((ToolKind::DustMasker, arguments)),
        "segmasker" => Ok((ToolKind::SegMasker, arguments)),
        "convert2blastmask" => Ok((ToolKind::Convert2BlastMask, arguments)),
        "blastdbcmd" => Ok((ToolKind::Blastdbcmd, arguments)),
        other if PROGRAMS.contains(&other) => {
            Err(format!("{other} is not available in the browser (ABI v2)"))
        }
        other => Err(format!("unknown program '{other}'")),
    }
}

/// Runs the tool `words[0]` with the words after it (docs/web/abi_v2.md §4 `losat_web2_tool`) and
/// emits its streams: 11, 3 and 12 as the tool writes them, then the exit status on 2. `Err` for a
/// name that is not a tool that LOSAT Web runs; nothing is emitted then.
pub fn run(words: &[&str]) -> Result<(), String> {
    let (kind, arguments) = tool(words)?;
    // The tool's messages have a diagnostic stream of their own, as a search run's.
    let _run = CallerRun::of_tool();
    let mut out = StreamWriter::new(STREAM_PRINTED);
    let tool_files = Arc::new(ToolFiles::for_tool(kind, arguments));
    let files = || RunFiles::receiver(tool_files.clone());
    let mut status = match kind {
        ToolKind::WindowMasker => losat::web_adapter::run_windowmasker(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
        ToolKind::BlastFormatter => losat::web_adapter::run_blast_formatter(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
        ToolKind::DustMasker => losat::web_adapter::run_dustmasker(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
        ToolKind::SegMasker => losat::web_adapter::run_segmasker(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
        ToolKind::Convert2BlastMask => losat::web_adapter::run_convert2blastmask(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
        ToolKind::Blastdbcmd => losat::web_adapter::run_blastdbcmd(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
        // Through the file system of the run's working directory (D-WW4b-1); a `-logfile` file
        // elsewhere on stream 12 (`ToolFiles::writes`).
        ToolKind::Makeblastdb => losat::web_adapter::run_makeblastdb(
            arguments,
            &files(),
            &mut io::empty(),
            &mut out,
            &mut Diagnostics,
        ),
    };
    // The ZIP archive of outfmt 13 or 14 ends after the run's other files (`ToolFiles::end`). An
    // archive that cannot end (`zip::ZipStream::add`: a master file of 4 GiB, which a browser's
    // memory cannot hold, or a name of 64 KiB) is an output that the run could not write: its
    // error on stream 3, and where the run ended with 0 the status of the CLI's run whose output
    // fails (`BLAST failed to write output`, 6).
    if let Err(error) = tool_files.end() {
        let _ = writeln!(Diagnostics, "{error}");
        if status == 0 {
            status = 6;
        }
    }
    out.finish();
    emit(
        STREAM_RESPONSE,
        format!("{{\"status\":{status}}}").as_bytes(),
    );
    Ok(())
}

/// The *start* JSON of a tool's argv (`losat_web2_start`, docs/web/abi_v2.md §4, §9; line WQA
/// WSR-B2, 2026-12-01), the fields of a search's (`run::start_json`): the registry file of the last
/// `-conffile` (none for a version word), whether the run is a dry run, and what it prints in place
/// of its run (`prints`: `"help"` or `"version"` on stream 11, `losat::web_adapter::tool_prints`);
/// the fields of a search's files are null or false, as a tool run gives its files on stream 12.
/// `Err` for a name that is not a tool that LOSAT Web runs.
pub fn start_json(words: &[&str]) -> Result<String, String> {
    use losat::web_adapter::Preparsed;
    let (_, arguments) = tool(words)?;
    let (conffile, dryrun) = match losat::web_adapter::preparse(arguments) {
        Preparsed::Words {
            conffile, dryrun, ..
        } => (conffile, dryrun),
        Preparsed::Version(_) => (None, false),
    };
    let prints = losat::web_adapter::tool_prints(words[0], arguments);
    let mut out = String::from("{\"conffile\":");
    crate::json::optional_string(&mut out, conffile.as_deref().and_then(|name| name.to_str()));
    // A run that prints its help ends before the end of a dry run (the reader stops first).
    out.push_str(&format!(
        ",\"log_file\":null,\"log_file_name\":null,\"strategy_file\":null,\"dry_run\":{},\"register_inputs\":false,\"prints\":",
        dryrun && prints.is_none()
    ));
    crate::json::optional_string(&mut out, prints);
    out.push_str(",\"database\":false,\"query_file\":null,\"out_pssm\":null,\"out_ascii_pssm\":null,\"save_each_pssm\":false}");
    Ok(out)
}

/// Checks the words of a tool run as the command line reads them before its tool reads its input
/// or opens a file (`losat_web2_validate` of a tool's argv, docs/web/abi_v2.md §4; line NP WW3a,
/// D-WW3-7 and D-WW3-10; D-WW4b-3): `Err` with the command line's error (which reads the
/// registry files of the run's working directory and writes no file), or for a name that is not a
/// tool that LOSAT Web runs. Emits nothing.
pub fn validate(words: &[&str]) -> Result<(), String> {
    let (kind, arguments) = tool(words)?;
    match kind {
        ToolKind::WindowMasker => losat::web_adapter::check_windowmasker(arguments),
        ToolKind::BlastFormatter => losat::web_adapter::check_blast_formatter(arguments),
        ToolKind::Makeblastdb => losat::web_adapter::check_makeblastdb(arguments),
        ToolKind::DustMasker => losat::web_adapter::check_dustmasker(arguments),
        ToolKind::SegMasker => losat::web_adapter::check_segmasker(arguments),
        ToolKind::Convert2BlastMask => losat::web_adapter::check_convert2blastmask(arguments),
        ToolKind::Blastdbcmd => losat::web_adapter::check_blastdbcmd(arguments),
    }
}

/// The standard error of a tool run: stream 3, each write as it comes (the tool's diagnostics, a
/// message at a time), in emits of at most `CHUNK` bytes (review of WW3a, L6).
struct Diagnostics;

impl Write for Diagnostics {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        for chunk in data.chunks(CHUNK) {
            emit(STREAM_DIAGNOSTICS, chunk);
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The files of a tool run, which go to stream 12 as they are written (`FileReceiver::open`),
/// numbered in the order the run opens them, carrying the run's read input names so `-logfile`
/// and `-out` naming a missing input the CLI reads back are refused.
#[derive(Default)]
struct ToolFiles {
    next: AtomicU32,
    read: Vec<Vec<u8>>,
    out_read: Vec<Vec<u8>>,
    /// Whether the run writes the files of its working directory through the file system
    /// (makeblastdb, D-WW4b-1; `FileReceiver::writes_working_directory`): only its files elsewhere
    /// (`-logfile /tmp/mk.log`) come here.
    writes: bool,
    /// The host's folder where makeblastdb makes its files outside the run's directory
    /// (`FileReceiver::outside_directory`: `-out ../db`, `-out /tmp/db`; line NP WW4i).
    outside: Option<Outside>,
    /// The ZIP archive of a blast_formatter run of outfmt 13 or 14 to `-out` (`ToolArchive`).
    archive: Option<ToolArchive>,
}

/// The files of a blast_formatter run of outfmt 13 or 14 to `-out FILE`
/// (`losat::web_adapter::blast_formatter_xinclude`; line WUX's W5-b, 2026-12-15): ONE file on
/// stream 12, `FILE.zip`, a ZIP archive of the side files as the run hands each over
/// (`FileReceiver::receive`, `FILE_1.json` ..., named without the folder of `-out`, which is the
/// archive's own: `run::entry_name`, D-50-1) and then of the file of `-out`, which the run writes
/// to memory (`MasterFile`, as a search holds its master file) and which goes in after the run
/// under `run::master_name` (`FILE.json`): the files of a search's own 13 or 14 (`run::search`,
/// `run::close_archive`) for `-out results`. The archive begins on stream 12 with the run's
/// first side file (or at its end, for one that wrote only to its `-out` file) and ends after the
/// run (`ToolFiles::end`); a run that wrote neither, as one that refuses its archive before its
/// first report, gives no file of it. The file of `-logfile` stays a file of its own, and is the
/// `-out` file's where the two names are one (`-out x -logfile ./x`), as on the command line; where
/// it is the archive's name (`-out x -logfile x.zip`), `.zip` is added again (`x.zip.zip`,
/// `ToolFiles::archive_file`; D-W1a-4b, 2026-12-15). Only a `-out` that makes a file
/// (`RunFiles::output_host_name`) has an archive: `/dev/stdout`, `/dev/null` and a name that does
/// not open fail at the `-out` file or at the first side file as on the command line.
struct ToolArchive {
    /// `-out` as the argv gives it, which names the side files and the master file's entry.
    out: String,
    /// The command line's name of the file of `-out` (`RunFiles::output_host_name`: `results` for
    /// `./results`), under which the run opens it (`FileReceiver::open`).
    host: Vec<u8>,
    /// 13 or 14.
    number: u32,
    state: Arc<std::sync::Mutex<ArchiveState>>,
}

/// What a `ToolArchive` holds while the run writes.
#[derive(Default)]
struct ArchiveState {
    /// The archive on stream 12, from the run's first side file.
    zip: Option<crate::zip::ZipStream<FileFrames>>,
    /// The file of `-out` as the run wrote it (`MasterFile`).
    master: Vec<u8>,
    /// The names of the run's other files on stream 12 (the file of `-logfile`), which the
    /// archive's name does not take (`ToolFiles::archive_file`).
    taken: Vec<Vec<u8>>,
}

impl ToolArchive {
    fn state(&self) -> std::sync::MutexGuard<'_, ArchiveState> {
        self.state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

/// The folder that the host gives a tool run for the files that it makes through the file system
/// outside the run's directory (docs/web/abi_v2.md §3): the preopen `/outside`, empty at the start
/// of the run, which the run leaves empty (`OpenFiles::hand_back`).
pub const OUTSIDE_DIRECTORY: &str = "/outside";

/// The folder of `ToolFiles::outside`: the host's preopen (`OUTSIDE_DIRECTORY`) on WASI, where the
/// host gives it; on another target (the adapter's tests) a new folder of the system's temporary
/// folder, which goes with the run.
struct Outside(std::path::PathBuf);

impl Outside {
    fn new() -> Option<Self> {
        #[cfg(target_os = "wasi")]
        {
            std::path::Path::new(OUTSIDE_DIRECTORY)
                .is_dir()
                .then(|| Outside(OUTSIDE_DIRECTORY.into()))
        }
        #[cfg(not(target_os = "wasi"))]
        {
            static NEXT: AtomicU32 = AtomicU32::new(0);
            let folder = std::env::temp_dir().join(format!(
                "losat-web-outside-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            std::fs::create_dir_all(&folder)
                .ok()
                .map(|()| Outside(folder))
        }
    }
}

#[cfg(not(target_os = "wasi"))]
impl Drop for Outside {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

impl ToolFiles {
    fn for_tool(kind: ToolKind, arguments: &[&str]) -> Self {
        let (read, out_read) = match kind {
            ToolKind::WindowMasker => windowmasker_read_files(arguments),
            ToolKind::BlastFormatter => blast_formatter_read_files(arguments),
            ToolKind::DustMasker => dustmasker_read_files(arguments),
            ToolKind::SegMasker => segmasker_read_files(arguments),
            ToolKind::Convert2BlastMask => convert2blastmask_read_files(arguments),
            ToolKind::Blastdbcmd => blastdbcmd_read_files(arguments),
            // makeblastdb's files of the working directory go through the file system (`run`),
            // where the command line's refusal of a log naming an input applies.
            ToolKind::Makeblastdb => (Vec::new(), Vec::new()),
        };
        let writes = kind == ToolKind::Makeblastdb;
        let archive = match kind {
            ToolKind::BlastFormatter => losat::web_adapter::blast_formatter_xinclude(arguments)
                .and_then(|(number, out)| {
                    Some(ToolArchive {
                        host: RunFiles::output_host_name(std::ffi::OsStr::new(&out))?,
                        out,
                        number,
                        state: Arc::default(),
                    })
                }),
            _ => None,
        };
        Self {
            next: AtomicU32::new(0),
            read,
            out_read,
            writes,
            outside: writes.then(Outside::new).flatten(),
            archive,
        }
    }

    /// Ends the ZIP archive of outfmt 13 or 14 (`ToolArchive`), after the run: its `-out` file
    /// under `run::master_name`, then the central directory, and the file's end on stream 12;
    /// begins it first where the run wrote its `-out` file and no side file. Nothing for a run
    /// that wrote neither, or of another format.
    fn end(&self) -> io::Result<()> {
        let Some(archive) = &self.archive else {
            return Ok(());
        };
        let mut state = archive.state();
        let master = std::mem::take(&mut state.master);
        let zip = match state.zip.take() {
            Some(zip) => zip,
            None if !master.is_empty() => {
                crate::zip::ZipStream::new(self.archive_file(archive, &state.taken))
            }
            None => return Ok(()),
        };
        crate::run::close_archive(zip, &archive.out, archive.number, &master).map(drop)
    }

    /// The file of the archive on stream 12: the `-out` file's name and `.zip`, with `.zip` added
    /// again while the name is another file's of the run (`taken`: `-logfile x.zip`), so that no
    /// file of the run loses its name to the archive (D-W1a-4b).
    fn archive_file(&self, archive: &ToolArchive, taken: &[Vec<u8>]) -> FileFrames {
        let mut name = archive.host.clone();
        name.extend_from_slice(b".zip");
        while taken.contains(&name) {
            name.extend_from_slice(b".zip");
        }
        self.opened(&name)
    }
}

impl FileReceiver for ToolFiles {
    /// A file given whole (no file of windowmasker's): its frames at once; a side file of outfmt 13
    /// or 14 to `-out`, the next file of its ZIP archive (`ToolArchive`), which begins with the
    /// first.
    fn receive(&self, name: &[u8], bytes: &[u8]) -> io::Result<()> {
        let Some(archive) = &self.archive else {
            return self.opened(name).write_at(0, bytes);
        };
        let mut state = archive.state();
        let state = &mut *state;
        state
            .zip
            .get_or_insert_with(|| {
                crate::zip::ZipStream::new(self.archive_file(archive, &state.taken))
            })
            .add(crate::run::entry_name(name), bytes)
    }

    /// The file `name` as the run writes it; the file of `-out` of outfmt 13 or 14 in memory, for
    /// its ZIP archive (`MasterFile`), whose name the archive's does not take otherwise.
    fn open(&self, name: &[u8]) -> Option<Box<dyn FileStream>> {
        match &self.archive {
            Some(archive) if name == archive.host => {
                return Some(Box::new(MasterFile(archive.state.clone())))
            }
            Some(archive) => archive.state().taken.push(name.to_vec()),
            None => {}
        }
        Some(Box::new(self.opened(name)))
    }

    fn read_files(&self) -> &[Vec<u8>] {
        &self.read
    }

    fn output_read_files(&self) -> &[Vec<u8>] {
        &self.out_read
    }

    fn writes_working_directory(&self) -> bool {
        self.writes
    }

    fn outside_directory(&self) -> Option<std::path::PathBuf> {
        self.outside.as_ref().map(|outside| outside.0.clone())
    }
}

impl ToolFiles {
    /// The file `name`, whose beginning is emitted.
    fn opened(&self, name: &[u8]) -> FileFrames {
        let number = self.next.fetch_add(1, Ordering::Relaxed);
        frame(number, FRAME_BEGIN, &[name]);
        FileFrames {
            number,
            offset: 0,
            pending: Vec::new(),
        }
    }
}

/// The largest number of a file's bytes in one frame, after its header and offset, so that a
/// frame is one `emit` call.
const FRAME_PAYLOAD: usize = CHUNK - 16;

/// Emits one frame of `STREAM_TOOL_FILES`: the file's number, the kind, then the parts of its
/// payload.
fn frame(number: u32, kind: u32, payload: &[&[u8]]) {
    let mut bytes = Vec::with_capacity(8 + payload.iter().map(|part| part.len()).sum::<usize>());
    bytes.extend_from_slice(&number.to_le_bytes());
    bytes.extend_from_slice(&kind.to_le_bytes());
    for part in payload {
        bytes.extend_from_slice(part);
    }
    emit(STREAM_TOOL_FILES, &bytes);
}

/// A file of a tool run: its writes go out in frames of bytes at their offsets, those that follow
/// each other joined up to `FRAME_PAYLOAD` bytes; a write elsewhere or a change of length sends
/// what waits first, so that the host applies the run's writes in their order. The end goes out
/// when the run's files end (the stream is dropped, at the end of the run).
struct FileFrames {
    number: u32,
    /// The offset of the first byte of `pending`.
    offset: u64,
    pending: Vec<u8>,
}

impl FileFrames {
    /// Sends the bytes that wait.
    fn send(&mut self) {
        if !self.pending.is_empty() {
            frame(
                self.number,
                FRAME_BYTES,
                &[&self.offset.to_le_bytes(), &self.pending],
            );
            self.offset += self.pending.len() as u64;
            self.pending.clear();
        }
    }
}

impl FileStream for FileFrames {
    fn write_at(&mut self, offset: u64, bytes: &[u8]) -> io::Result<()> {
        if offset != self.offset + self.pending.len() as u64 {
            self.send();
            self.offset = offset;
        }
        let mut rest = bytes;
        while !rest.is_empty() {
            let take = rest.len().min(FRAME_PAYLOAD - self.pending.len());
            self.pending.extend_from_slice(&rest[..take]);
            rest = &rest[take..];
            if self.pending.len() == FRAME_PAYLOAD {
                self.send();
            }
        }
        Ok(())
    }

    fn set_len(&mut self, length: u64) -> io::Result<()> {
        self.send();
        frame(self.number, FRAME_TRUNCATE, &[&length.to_le_bytes()]);
        Ok(())
    }
}

/// The bytes written after those that came before: a file that one writer writes from its start
/// (the ZIP archive of `ToolArchive`).
impl Write for FileFrames {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.write_at(self.offset + self.pending.len() as u64, bytes)?;
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The file of `-out` of a blast_formatter run of outfmt 13 or 14 (`ToolArchive`): its writes
/// and changes of length applied in memory, as the system applies them to the file.
struct MasterFile(Arc<std::sync::Mutex<ArchiveState>>);

impl FileStream for MasterFile {
    fn write_at(&mut self, offset: u64, bytes: &[u8]) -> io::Result<()> {
        let mut state = self
            .0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let at = usize::try_from(offset).map_err(io::Error::other)?;
        let end = at
            .checked_add(bytes.len())
            .ok_or_else(|| io::Error::other("a file larger than the memory"))?;
        if state.master.len() < end {
            state.master.resize(end, 0);
        }
        state.master[at..end].copy_from_slice(bytes);
        Ok(())
    }

    fn set_len(&mut self, length: u64) -> io::Result<()> {
        let length = usize::try_from(length).map_err(io::Error::other)?;
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .master
            .resize(length, 0);
        Ok(())
    }
}

impl Drop for FileFrames {
    fn drop(&mut self) {
        self.send();
        frame(self.number, FRAME_END, &[]);
    }
}

#[cfg(test)]
#[path = "tool_tests.rs"]
mod tests;
