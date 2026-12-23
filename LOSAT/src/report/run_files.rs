//! The files that a run writes besides its reports: the file of `-logfile` (line RG item E1w-3a)
//! and the output files that NCBI's tools open by name (`-out FILE` of windowmasker, line NP WW3a).
//! The command line and the library write them to the file system (`RunFiles::Disk`); LOSAT Web,
//! which has none, hands each to its host (`RunFiles::Receiver`), as it hands over the side files
//! of outfmt 13 and 14 (`report::blast_xml2::SideFileSink`), through the run's one table of files
//! (`FileTable`: one file per path, opened as the system opens it, line RG item F1w-r3). No NCBI
//! counterpart: NCBI writes files.

use std::cell::RefCell;
use std::ffi::OsStr;
use std::fs::File;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use crate::blastinput::ncbi_environment::{diag_target, special_log_target, DiagTarget};
use crate::ncbi_app::args::Reading;
use crate::seqdb::{alias::database_of_file, taxdb::is_taxdb_file, SeqType};
#[cfg(unix)]
use crate::utils::open_access::open_permits;

/// The receiver of the files of a run that a caller without files takes in place of the files
/// (LOSAT Web's host): the side files of outfmt 13 and 14 (`report::blast_xml2::SideFileSink`) and
/// the files of `RunFiles::Receiver`.
pub trait FileReceiver: Send + Sync {
    /// One file, whole: `name` is the path that the command line writes it to, `bytes` its
    /// contents.
    fn receive(&self, name: &[u8], bytes: &[u8]) -> io::Result<()>;

    /// One file of a search's run besides its outputs, whole (`receive`), with its option
    /// (`RunFileOption`): the option whose opening made the file or last emptied it
    /// (`FileTable::open`), whose bytes the file starts with: the file of `-logfile`, the strategy
    /// file and the PSSM files, each opened in the run's table where the command line opens it
    /// (`RunFiles::log_target`, `RunFiles::open_file`). LOSAT Web's host labels the file by it
    /// (docs/web/abi_v2.md §5, stream 8), as two options' names may name one file (line RG items
    /// F1w-r2, review 3 S1, and F1w-r3: `-logfile L -out_pssm L` is the PSSM file). The table gives
    /// each file of the run once, when the run's files end (`RunFiles::end`). Default: `receive`,
    /// for a receiver that keeps no option.
    fn receive_run_file(&self, option: RunFileOption, name: &[u8], bytes: &[u8]) -> io::Result<()> {
        let _ = option;
        self.receive(name, bytes)
    }

    /// Opens the file `name` of a tool's run (`OpenFiles`: `-out FILE`, `-logfile FILE`) to take
    /// the run's writes as the run makes them (`FileStream`); the file is complete when the stream
    /// is dropped, when the run ends. `None`, the default: the receiver takes each file whole, which
    /// the run's table keeps in memory and hands to `receive_run_file` (or `receive`, for a tool's
    /// `-out`) when the run's files end (`RunFiles::end`: the files of a search). LOSAT Web's run
    /// of a tool streams its files, which may be larger than the browser's memory (line NP WW3a,
    /// D-WW3-6, 2026-11-22).
    fn open(&self, _name: &[u8]) -> Option<Box<dyn FileStream>> {
        None
    }

    /// The names of the run's files that the host holds outside the run's working directory
    /// (LOSAT Web's registered inputs of a search: `-query`, `-subject`, the registry files that
    /// the run's start reads, and the counts file of `-window_masker_db`). Default: none (a
    /// tool's run opens its files in the working directory, which `run_directory_entry` reads).
    fn registered_files(&self) -> &[Vec<u8>] {
        &[]
    }

    /// The names of files that the run opens for reading (whether present in `/work` or missing),
    /// besides `registered_files` (line WQA D19 round R2): e.g. a `-db` search's list files
    /// (`-gilist`, `-ipglist`, `-seqidlist`, `-taxidlist` and their negatives) and a tool's
    /// input files (`-in`, `-ustat`, `-ids`, `-exclude_ids`). Kept apart from `registered_files`
    /// so a missing input does not make its parent folders present; only matched when `log_name`
    /// would otherwise make a new file (`LogName::File { key }`).
    fn read_files(&self) -> &[Vec<u8>] {
        &[]
    }

    /// The names of the run's files that hold its queries (LOSAT Web's `-query FILE`), which the
    /// command line's psiblast reads on while it writes the numbered PSSM files of
    /// `-save_each_pssm` (`RunFiles::pssm_refusal`). Default: none.
    fn query_files(&self) -> &[Vec<u8>] {
        &[]
    }

    /// The names of `read_files` that the run opens or looks for of its databases (those that an
    /// alias file names too): a psiblast PSSM file that is one of the databases' files is refused
    /// (`RunFiles::pssm_refusal`). Names of other files in the list say nothing. Default: none.
    fn database_files(&self) -> &[Vec<u8>] {
        &[]
    }

    /// The subset of `read_files` that a tool opens and reads after opening `-out` in a way that
    /// changes the run when the file is missing (line WQA D19 round R2): `-in` of `windowmasker
    /// -mk_counts` (without `-fa_list` or `-infmt blastdb`) and `-ustat` of masking. Only matched
    /// when `output_name` would otherwise make a new file (`OutputName::File { key }`).
    fn output_read_files(&self) -> &[Vec<u8>] {
        &[]
    }

    /// Whether the run writes the files of its working directory through the file system, which
    /// is then the command line's directory of the run's files (LOSAT Web's `makeblastdb`, whose
    /// working directory the host makes writable, docs/web/abi_v2.md §3; line NP WW4b1 R2,
    /// 2026-11-28): a `-logfile` name of a file in that directory (`log_name`, `output_name`:
    /// a new file there or one of the run's files) opens there, through the file system, as the
    /// command line opens it in its directory, and the command line's refusal of a `-logfile`
    /// naming an input (`report::log_inputs::check_disk_logfile_with`) applies, as on `Disk`; only
    /// the names outside it and the devices take the model's reading. Default: `false`, the run
    /// reads the files of its working directory and writes none of them (LOSAT's refusal of a name
    /// of one of them, `LogName::Existing`, `OutputName::Existing`; psiblast's PSSM file of such a
    /// name is a file of the run's table, `RunFiles::pssm_target`).
    fn writes_working_directory(&self) -> bool {
        false
    }

    /// An empty folder of the host's that the run may write through the file system, where a tool
    /// that writes its files through the file system makes those that the model puts outside the
    /// run's working directory (`OpenFiles::place`: makeblastdb's database and its GI masks,
    /// `-out ../db`, `-out /tmp/db`); the run hands them back under their names
    /// (`OpenFiles::hand_back`) and leaves the folder empty (LOSAT Web's `/outside`,
    /// docs/web/abi_v2.md §3; line NP WW4i, 2026-11-28). Default: `None`, no such folder: the file
    /// system opens every name as typed.
    fn outside_directory(&self) -> Option<std::path::PathBuf> {
        None
    }
}

/// The option of a search's argv that names a file of its run besides its outputs
/// (`FileReceiver::receive_run_file`). No NCBI counterpart: NCBI writes files.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunFileOption {
    Logfile,
    ExportSearchStrategy,
    OutPssm,
    OutAsciiPssm,
}

impl RunFileOption {
    /// The option's name without its hyphen, as LOSAT Web's host names it (`logfile`,
    /// `export_search_strategy`, `out_pssm`, `out_ascii_pssm`).
    pub fn name(self) -> &'static str {
        match self {
            RunFileOption::Logfile => "logfile",
            RunFileOption::ExportSearchStrategy => "export_search_strategy",
            RunFileOption::OutPssm => "out_pssm",
            RunFileOption::OutAsciiPssm => "out_ascii_pssm",
        }
    }

    /// The option as the argv writes it (`-out_pssm`).
    pub fn flag(self) -> &'static str {
        match self {
            RunFileOption::Logfile => "-logfile",
            RunFileOption::ExportSearchStrategy => "-export_search_strategy",
            RunFileOption::OutPssm => "-out_pssm",
            RunFileOption::OutAsciiPssm => "-out_ascii_pssm",
        }
    }
}

/// A file of a tool's run that the receiver takes as the run writes it (`FileReceiver::open`): the
/// writes and the changes of length of the one file of that path, in the order the run makes them,
/// as the system applies them to the file (line NP WW3a, D-WW3-9, 2026-11-23). Most writes come
/// at the end of what came before; a run that opens the file twice (`-out x -logfile x`) writes
/// through each opening at its own position, which may be before the end.
pub trait FileStream: Send {
    /// Writes `bytes` at `offset` of the file; past its end, the bytes between are zero (a hole).
    fn write_at(&mut self, offset: u64, bytes: &[u8]) -> io::Result<()>;

    /// Makes the file `length` bytes long: cut, or with zero bytes added. The run sends it when it
    /// opens the file again to write it, which empties it (length 0).
    fn set_len(&mut self, length: u64) -> io::Result<()>;
}

/// Where the files of a run go.
#[derive(Clone, Default)]
pub enum RunFiles {
    /// The file system, at the names that the arguments give (the command line, the library).
    #[default]
    Disk,
    /// The caller's receiver (LOSAT Web), through the run's one table of files (`FileTable`,
    /// made by `RunFiles::receiver`), in which every file that the run writes by name is opened
    /// where and as the command line opens it: the file of `-logfile`, a search's strategy and
    /// PSSM files, a tool's outputs. The receiver gets each file whole when the run's files end
    /// (`RunFiles::end`), or as it is written (`FileReceiver::open`, a tool's run).
    Receiver(Arc<FileTable>),
}

impl std::fmt::Debug for RunFiles {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            RunFiles::Disk => "Disk",
            RunFiles::Receiver(_) => "Receiver",
        })
    }
}

impl RunFiles {
    /// The files of a run that go to `receiver`, in a table of their own (`FileTable`): one run's.
    pub fn receiver(receiver: Arc<dyn FileReceiver>) -> Self {
        RunFiles::Receiver(Arc::new(FileTable::new(receiver)))
    }

    /// The files of a run that keeps none of its PSSM files (`-out_pssm`, `-out_ascii_pssm`): each
    /// is written to the null device, whatever its name, which is not read (`pssm_target`). The
    /// rerun of a joined archive (`api::archive_rerun::rerun_command`), whose call's PSSM files
    /// are those of the search before it. No NCBI counterpart: NCBI's runs write one format each.
    pub(crate) fn unkept() -> Self {
        let mut table = FileTable::new(Arc::new(Unkept));
        table.unkept = true;
        RunFiles::Receiver(Arc::new(table))
    }

    /// The receiver of a `Receiver`'s files; `None` on `Disk`.
    pub fn received(&self) -> Option<&dyn FileReceiver> {
        match self {
            RunFiles::Disk => None,
            RunFiles::Receiver(table) => Some(table.receiver.as_ref()),
        }
    }

    /// The end of the run's files: a `Receiver` gets every file of the run's table that is the
    /// file of its path then (a file that a later opening of its path replaced is no file of the
    /// run: `Opening::Replace`), each once, whole, under its name and option (`FileTable::open`),
    /// in the order in which the run first closed a file of each path (the order in which the run
    /// handed its files over before line RG item F1w-r3), or ends the streams of a receiver that
    /// opens its files, in the order the run opened them (`FileReceiver::open`). A write to a file
    /// of the run after this fails. `Err`: the first file that the receiver refused (the others
    /// are given still). Nothing on `Disk`, nor at a second call.
    pub fn end(&self) -> io::Result<()> {
        match self {
            RunFiles::Disk => Ok(()),
            RunFiles::Receiver(table) => table.end(),
        }
    }

    /// Opens `file`, a file of a `Receiver`'s run (`pssm_target`, `strategy_target`), in the
    /// run's table for writing by `option`, as the command line opens it (`opening`: an output
    /// stream that empties the file, `Opening::Create`, or NCBI's `CAutoOutputFileReset` of
    /// version 0, which removes the file of the name first, `Opening::Replace`). `Err` on `Disk`:
    /// LOSAT's internal error (such a file is only a `Receiver`'s).
    pub(crate) fn open_file(
        &self,
        file: &RunFile,
        opening: Opening,
        option: RunFileOption,
    ) -> io::Result<SharedOpening> {
        match self {
            RunFiles::Receiver(table) => {
                Ok(table.open(&file.name, file.key.clone(), opening, Some(option)))
            }
            RunFiles::Disk => Err(io::Error::other(format!(
                "LOSAT's internal error: the file {} of LOSAT Web's run on the file system",
                String::from_utf8_lossy(&file.name)
            ))),
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:7570-7608 (cited at
    // `ncbi_environment::diag_target`): no file for `""` and `/dev/null`, `cerr` for `-`, else the
    // file, or `cerr` when its directory does not exist or it cannot be opened (a directory).
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6496-6522 (the file opened to append,
    // made where it is missing, never emptied)
    /// The target of the `-logfile` value `name` (`None` without one). On `Disk` the file system's
    /// (`diag_target`). For a `Receiver`, whose file is an opening of the run's file of that path
    /// that appends to it (`Opening::Append`, `DiagTarget::Stream`), made first in the run as
    /// NCBI's application opens the log before its arguments: NCBI's special names as there
    /// (`special_log_target`), and any other name as the command line of a user on Linux reads it
    /// in a working directory holding exactly the run's files (`log_name`, `run_entries`): `cerr`
    /// for a folder of the run's directory or a name whose folder inside the working directory is
    /// missing or is a file, and for a name that a user's command line cannot open (`//run.log`,
    /// `/etc/run.log`, `/data/run.log`, `/dev/kmsg`, a component of 256 bytes); `Err` with LOSAT's
    /// refusal reason when the name is a file of the run's directory (`LogName::Existing`), but
    /// where the run writes that directory (`FileReceiver::writes_working_directory`: makeblastdb's
    /// check of its words, whose run opens the file through `OpenFiles::log_target`), where a file
    /// of the directory, new or not, is the run's file of that path under its path there; the
    /// file that is the standard error (`DiagTarget::StderrFile`) for `/dev/stderr`; no output for
    /// another spelling of `/dev/null`, for a device whose writes are lost (`/dev/ptmx`) and for a
    /// name in a file system that reports no free space (`/dev/fd/2`, `/dev/fd/1`,
    /// `/proc/self/fd/1`); a file of the run named `/dev/stdout` for `/dev/stdout` (a search's
    /// reports are split by format); and for any other file name in the working directory, in a
    /// home or in a directory where every user makes files, the run's file of that path under the
    /// command line's file name (`host_file_name`: `run.log` for ` run.log` and `./run.log`,
    /// `logs` for `logs/`, `/tmp/run.log` outside the working directory). A tool's run opens its
    /// files through `OpenFiles`, which reads the names the same way (`received_log_target`).
    pub fn log_target(&self, name: Option<&OsStr>) -> Result<DiagTarget, String> {
        match self {
            RunFiles::Disk => Ok(diag_target(name)),
            RunFiles::Receiver(table) => received_log_target(
                name,
                table.receiver.as_ref(),
                |target| target,
                |host_name, key| table.log_file(&host_name, key),
                || table.log_file(STANDARD_OUTPUT_LOG, STANDARD_OUTPUT_LOG.to_vec()),
                // A file of a working directory that the run writes (`writes_working_directory`):
                // an opening of the run's file too, so that a check of the words
                // (`losat_web2_validate` of makeblastdb) writes nothing and its receiver gets what
                // the check wrote there; the run opens it through `OpenFiles::log_target`.
                |path, key| table.log_file(&path, key),
            ),
        }
    }

    /// Like [`RunFiles::log_target`], also enforcing the command-line / library self-reference
    /// refusal where the run writes on disk (`writes_on_disk`) before opening or creating
    /// `-logfile` (line WQA D23, `Q-D23=A`): refuses any `-logfile` pointing to an input file read
    /// by `start.program()` with `words`, the library call's inputs `supplied` (none on the command
    /// line) and `start` (`report::log_inputs::check_disk_logfile_with`); with the target, the
    /// check's reading of the arguments, which the run opens (`ncbi_app::read`; `None` where the
    /// check read none).
    pub(crate) fn log_target_for<S: AsRef<OsStr>>(
        &self,
        words: &[S],
        supplied: crate::report::log_inputs::Supplied<'_>,
        start: &crate::blastinput::ncbi_environment::ApplicationStart,
        name: Option<&OsStr>,
    ) -> Result<(DiagTarget, Option<Reading>), String> {
        let checked = match crate::report::log_inputs::disk_log_name(name) {
            Some(_) if self.writes_on_disk() => crate::report::log_inputs::check_disk_logfile_with(
                start.program(),
                words,
                supplied,
                start,
                &OpenFiles::new(self),
                name,
            )?,
            _ => None,
        };
        Ok((self.log_target(name)?, checked))
    }

    /// Whether the run writes its files through the file system: `Disk`, or a `Receiver` whose run
    /// writes its working directory (`FileReceiver::writes_working_directory`), where the command
    /// line's refusal of a `-logfile` that names an input applies as on `Disk`.
    fn writes_on_disk(&self) -> bool {
        match self {
            RunFiles::Disk => true,
            RunFiles::Receiver(table) => table.receiver.writes_working_directory(),
        }
    }

    /// The host file name of the `-logfile` value `name` (what a `Receiver` names the stream 8
    /// entry if the file is made: `run.log` for `./run.log` and ` run.log`, `logs` for `logs/`,
    /// `/tmp/run.log` outside the working directory, `/dev/stdout` for a search's `/dev/stdout`),
    /// without the run's files (`losat_web2_start`, which has no run directory yet): read in the
    /// run's files that make it a file if any do (`made_file`, as `output_host_name`), so that
    /// every file that a run of the name makes has this name (`/tmp/run.log` for
    /// `/data/../tmp/run.log`, which a run makes beside a registered `/data/q.fa`). `None` for
    /// NCBI's special names (`-`, `""`, `/dev/null`) and names that never make a stream 8 file
    /// (`.`, `..`, `/dev/stderr`, `/dev/fd/2`, `/etc/run.log`).
    pub fn log_host_name(name: &OsStr) -> Option<Vec<u8>> {
        if special_log_target(Some(name)).is_some() {
            return None;
        }
        let name = name.as_encoded_bytes();
        let (cwd, file) = log_file(name);
        let made = made_file(Walk::resolve(&file.path, &cwd));
        match log_name(name, Some(&made)) {
            LogName::File { name, .. } => Some(name),
            LogName::Stdout => Some(b"/dev/stdout".to_vec()),
            LogName::Unopened
            | LogName::StandardError
            | LogName::Nowhere
            | LogName::Failing
            | LogName::Existing => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66
    // (`GetNextOutputStream`: with version 0 the file of the name is removed and made again)
    /// What a psiblast PSSM output file (`-out_pssm` or `-out_ascii_pssm`) named `name` resolves
    /// to for a `Receiver` (`PssmTarget`): uses the same working-directory output-name rules as
    /// `OpenFiles::create` (`receiver_output_name`); the null device in a run that keeps none of
    /// its PSSM files (`unkept`). A file that the run reads (`-query`, `-in_pssm`, a list) is a file
    /// of the run's table like any other: the command line removes the file of the name and makes a
    /// new one, and reads what it has open on from the removed file, so its report and its PSSM are
    /// those of a run with another name (NCBI BLAST+ 2.17.0; the names for which they are not are
    /// `pssm_refusal`'s), and LOSAT Web's run reads the caller's file, which it leaves as it is. No
    /// NCBI counterpart: NCBI writes files.
    pub(crate) fn pssm_target(&self, option: &str, name: &OsStr) -> PssmTarget {
        let RunFiles::Receiver(table) = self else {
            // A disk's names are opened by the system, which gives its own error; no caller asks
            // a disk for more than `Refused`.
            return PssmTarget::Unopened(OpenFailure::NotFound);
        };
        if table.unkept {
            return PssmTarget::Discard;
        }
        match receiver_output_name(table.receiver.as_ref(), name.as_encoded_bytes()) {
            OutputName::File { name, key } | OutputName::Existing { name, key } => {
                PssmTarget::File(RunFile { name, key })
            }
            OutputName::Discard => PssmTarget::Discard,
            OutputName::Full => PssmTarget::Full,
            OutputName::Unopened(failure) => PssmTarget::Unopened(failure),
            OutputName::Stdout => PssmTarget::Stream(RunFile::standard(STANDARD_OUTPUT_LOG)),
            OutputName::StandardError => PssmTarget::Stream(RunFile::standard(STANDARD_ERROR)),
            OutputName::Special => PssmTarget::Refused(format!(
                "an {option} file '{}' that is a device or a file of procfs (LOSAT Web writes no \
                 such file)",
                name.display()
            )),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66
    // (`GetNextOutputStream`: a numbered name `F.N` is opened as it is, which empties its file)
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248
    // (the PSSM of `-in_pssm` and `-in_msa` is written before the first search)
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:113-134
    // (a volume's file is opened when the search first needs it)
    /// Why LOSAT Web does not write the PSSM file `name` of `option` (`-out_pssm` or
    /// `-out_ascii_pssm`), with `save_each` (`-save_each_pssm`) the files `<name>.N`; `None` where
    /// it does, and on `Disk`. The run asks it before its search (`check_pssm_files`), and LOSAT
    /// Web's check of the argv (`losat_web2_validate`), which has no queries and on the page none
    /// of the run's files.
    ///
    /// Three names are refused:
    /// - One that opens a device or a file of procfs (`pssm_target`): each `<name>.N` opens in the
    ///   folder of `<name>.1`, where none of these has a numbered name but the message queues, which
    ///   take any.
    /// - One of a file of the run's databases or of the taxonomy database (`is_database_file`).
    ///   NCBI BLAST+ 2.17.0 opens these when it first needs them, which can be after it wrote the
    ///   PSSM: with `-in_pssm` and the PSSM in `db.phr` or `db.pdb` it ends with exit status 255 or
    ///   2, in `db.psq` with signal 11 or with a report without the hits. Which files come too late
    ///   depends on the query's source, the number of volumes and the hits, so every one that the run
    ///   has is refused, also those for which its run is that of another name (`db.pin`); a name of
    ///   theirs that no file has is that of a new file, as on the command line. A PSSM in `taxdb.bti`
    ///   or `taxdb.btd`, new or not, it can read as the taxonomy database: an error, or a report
    ///   without accessions, titles and organism names, by the format. So these two are refused in
    ///   every run.
    ///   None of these files ends in a number, so no `<name>.N` is one.
    /// - With `-save_each_pssm`, one whose `<name>.N` is the `-query` file
    ///   (`FileReceiver::query_files`): NCBI BLAST+ 2.17.0 empties that file in place while it still
    ///   reads the queries from it, so its later queries depend on what the PSSM writes there and on
    ///   the reader's buffer (of 33 queries in `F.1` it searched 16, exit status 0). Whether the run
    ///   comes to number N, and has queries left then, only the queries tell.
    pub(crate) fn pssm_refusal(
        &self,
        option: RunFileOption,
        name: &Path,
        save_each: bool,
    ) -> Option<String> {
        let RunFiles::Receiver(table) = self else {
            return None;
        };
        let (flag, shown) = (option.flag(), name.display());
        let first = if save_each {
            numbered_pssm_path(name, 1)
        } else {
            name.to_path_buf()
        };
        if let PssmTarget::Refused(reason) = self.pssm_target(flag, first.as_os_str()) {
            return Some(reason);
        }
        if !save_each {
            return is_database_file(table.receiver.as_ref(), name).then(|| {
                format!(
                    "an {flag} file '{shown}' with the name of a file of the run's database or of \
                     the taxonomy database (the command line may read the PSSM as that database); \
                     give another {flag} name"
                )
            });
        }
        table.receiver.query_files().iter().find_map(|query| {
            // The number at the end of the query file's name, written as NCBI writes it.
            let dot = query.iter().rposition(|byte| *byte == b'.')?;
            let number = std::str::from_utf8(&query[dot + 1..]).ok()?;
            let number = number.parse().ok().filter(|number| *number > 0)?;
            let file = numbered_pssm_path(name, number);
            let key = output_key(file.as_os_str().as_encoded_bytes())?;
            (output_key(query)? == key).then(|| {
                format!(
                    "an {flag} file '{shown}' with -save_each_pssm, whose file '{shown}.{number}' \
                     is the -query file (the command line writes it while it still reads the \
                     queries from it); give another {flag} name"
                )
            })
        })
    }

    /// The host file name of an output file name `name` that a search writes besides its outputs
    /// (`-out_pssm`, `-out_ascii_pssm`, `-export_search_strategy`): what a `Receiver` names the
    /// stream 8 entry if the run makes the file (`output_name`'s `File`: `s.asn` for `./s.asn`,
    /// `in/../s.asn` and `/proc/self/cwd/s.asn`, `/tmp/s.asn` outside the working directory),
    /// without the run's files (`losat_web2_start`, which has no run directory yet). The name is
    /// read in the run's files that make it a file if any do (`made_file`), so that every file
    /// that a run of the name makes has this name (`/tmp/s.asn` for `/data/../tmp/s.asn`, which a
    /// run makes beside a registered `/data/q.fa`). `None` for a name that makes no file in any
    /// run's files (`/dev/null`, `/dev/stdout`, `/etc/s.asn`, `.`, `..`, `s.asn/`).
    pub fn output_host_name(name: &OsStr) -> Option<Vec<u8>> {
        match output_host(name)? {
            OutputName::File { name, .. } => Some(name),
            OutputName::Unopened(_)
            | OutputName::Stdout
            | OutputName::StandardError
            | OutputName::Discard
            | OutputName::Full
            | OutputName::Special
            | OutputName::Existing { .. } => None,
        }
    }

    /// The host file name of a psiblast PSSM file name `name` (`-out_pssm`, `-out_ascii_pssm`):
    /// `output_host_name`'s, and for the standard output or the standard error the run's file
    /// that the PSSM goes to there (`PssmTarget::Stream`: `/dev/stdout`, `/dev/stderr`).
    pub fn pssm_host_name(name: &OsStr) -> Option<Vec<u8>> {
        match output_host(name)? {
            OutputName::Stdout => Some(STANDARD_OUTPUT_LOG.to_vec()),
            OutputName::StandardError => Some(STANDARD_ERROR.to_vec()),
            OutputName::File { name, .. } => Some(name),
            OutputName::Unopened(_)
            | OutputName::Discard
            | OutputName::Full
            | OutputName::Special
            | OutputName::Existing { .. } => None,
        }
    }
}

/// What an output file name `name` that a search writes besides its outputs is without the run's
/// files (`RunFiles::output_host_name`, `RunFiles::pssm_host_name`): `None` for a name that is
/// empty or too long.
fn output_host(name: &OsStr) -> Option<OutputName> {
    let name = name.as_encoded_bytes();
    if name.is_empty() || !fits(name) {
        return None;
    }
    let cwd = working_directory(name);
    let made = made_file(Some(Walk::resolve(name, &cwd)?));
    Some(output_name(name, &made))
}

/// What a psiblast PSSM output file name (`-out_pssm` or `-out_ascii_pssm`) gives for a
/// `Receiver` (`RunFiles::pssm_target`). No NCBI counterpart: NCBI writes files.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum PssmTarget {
    /// A file of the run (`RunFile`), which the run opens in its table (`RunFiles::open_file`).
    File(RunFile),
    /// No file: writes are lost (the null device and discarding devices).
    Discard,
    /// Writes fail (`/dev/full`).
    Full,
    /// Cannot be opened by the command line (a directory, a missing folder inside the working
    /// directory, or a path a user cannot open), for the reason that the command line's open
    /// gives (`OpenFailure::error`).
    Unopened(OpenFailure),
    /// The standard output or the standard error, which LOSAT Web gives as pipes (each stream the
    /// bytes of its own): the run's file named `/dev/stdout` or `/dev/stderr` (as `-logfile
    /// /dev/stdout`), to which every save appends what the command line's pipe gets from the
    /// PSSM file.
    Stream(RunFile),
    /// A special device or a file of procfs (refused by LOSAT Web).
    Refused(String),
}

/// A file of a `Receiver`'s run that a name opens for writing (`RunFiles::pssm_target`,
/// `RunFiles::strategy_target`): the command line's name of the file (`host_file_name`) and its
/// path (`file_key`), at which the run opens it in its table (`RunFiles::open_file`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunFile {
    name: Vec<u8>,
    key: Vec<u8>,
}

impl RunFile {
    /// The run's file of the standard output or the standard error `name`
    /// (`STANDARD_OUTPUT_LOG`, `STANDARD_ERROR`), whose path is its name.
    fn standard(name: &[u8]) -> Self {
        Self {
            name: name.to_vec(),
            key: name.to_vec(),
        }
    }

    /// The command line's name of the file (`s.asn` for `./s.asn`), under which the receiver gets
    /// it (`FileReceiver::receive_run_file`).
    pub fn name(&self) -> &[u8] {
        &self.name
    }
}

/// The name and the path in a run's table (`FileTable`) of a search's `-logfile /dev/stdout`: a
/// file of the run named `/dev/stdout` (`LogName::Stdout`; a search's reports are split by
/// format). No name of a file of the system has this path (`output_name` and `log_name` give the
/// standard output for every name of it).
const STANDARD_OUTPUT_LOG: &[u8] = b"/dev/stdout";

/// The name and the path in a run's table of a PSSM file that is the standard error
/// (`PssmTarget::Stream`; `output_name` gives the standard error for every name of it).
const STANDARD_ERROR: &[u8] = b"/dev/stderr";

/// LOSAT's refusal reason for a `-logfile` naming an existing file of the run's directory or a
/// file the run opens for reading.
fn existing_log_refusal(name: &OsStr) -> String {
    format!(
        "a -logfile file '{}' that is a file of the run's directory (LOSAT Web reads the run's \
         files and writes none of them)",
        name.display()
    )
}

/// LOSAT's refusal reason for a tool's `-out` naming an existing file of the run's directory or
/// an input the command line reads after opening `-out`.
fn existing_output_refusal(name: &OsStr) -> String {
    format!(
        "an output file '{}' that is a file of the run's directory (the command \
         line empties it; LOSAT Web reads the run's files and writes none of them)",
        name.display()
    )
}

/// LOSAT's refusal reason for a tool's `-out` naming the standard error, a device or a file of
/// procfs (`OutputName::StandardError`, `OutputName::Special`), whose writes LOSAT Web does not
/// reproduce.
fn special_output_refusal(name: &OsStr) -> String {
    format!(
        "an output file '{}' that is the standard error, a device or a file of \
         procfs (LOSAT Web writes no such file)",
        name.display()
    )
}

/// The target of the `-logfile` value `name` for a `Receiver` (`RunFiles::log_target`,
/// `OpenFiles::log_target`): NCBI's special names, then `log_name`'s reading against the run's
/// real files (`RunView`), plus the case-2 refusal when a new file's `file_key` matches a name in
/// `FileReceiver::read_files`; `direct` wraps a `DiagTarget` without a new file,
/// `file` opens a new file given its host name and key (`LogName::File`), `stdout` handles
/// `/dev/stdout` (`LogName::Stdout`), and `here` a file of the run's working directory (a new one
/// or one of the run's files) where the run writes that directory
/// (`FileReceiver::writes_working_directory`), given its path relative to the directory
/// (`run_directory_path`) and its key. `Err` with LOSAT's refusal reason for `LogName::Existing`
/// elsewhere.
fn received_log_target<T>(
    name: Option<&OsStr>,
    receiver: &dyn FileReceiver,
    direct: impl FnOnce(DiagTarget) -> T,
    file: impl FnOnce(Vec<u8>, Vec<u8>) -> T,
    stdout: impl FnOnce() -> T,
    here: impl FnOnce(Vec<u8>, Vec<u8>) -> T,
) -> Result<T, String> {
    match (special_log_target(name), name) {
        (Some(target), _) => Ok(direct(target)),
        (None, None) => Ok(direct(DiagTarget::Stderr)),
        (None, Some(name)) => {
            let view = RunView::new(receiver, receiver.read_files());
            let bytes = name.as_encoded_bytes();
            // The file's path in the run's working directory, where the run writes it.
            let written_here = |key: &[u8]| {
                receiver
                    .writes_working_directory()
                    .then(|| run_directory_path(key))
                    .flatten()
            };
            match view.log_name(bytes) {
                LogName::Unopened => Ok(direct(DiagTarget::Stderr)),
                LogName::StandardError => Ok(direct(DiagTarget::StderrFile)),
                LogName::Nowhere => Ok(direct(DiagTarget::Discard)),
                // The writes of the command line's file of a device of `FAILING_DEVICES` fail
                // (`OpenedFile::Full`, as an output of `/dev/full`, `OpenFiles::create`): a post to
                // it ends the run as a failed write (`DiagTarget::write_failed`).
                LogName::Failing => Ok(direct(DiagTarget::stream(Box::new(OpenedFile::Full)))),
                LogName::Stdout => Ok(stdout()),
                LogName::Existing => {
                    match log_key(bytes).and_then(|key| Some((written_here(&key)?, key))) {
                        Some((path, key)) => Ok(here(path, key)),
                        None => Err(existing_log_refusal(name)),
                    }
                }
                LogName::File {
                    name: host_name,
                    key,
                } => {
                    if let Some(path) = written_here(&key) {
                        Ok(here(path, key))
                    } else if view.reads(&key) {
                        Err(existing_log_refusal(name))
                    } else {
                        Ok(file(host_name, key))
                    }
                }
            }
        }
    }
}

/// The `-logfile` target opened for a tool run (`OpenFiles::log_target`).
pub(crate) enum ToolLog {
    /// A diagnostic target (`DiagTarget`).
    Target(DiagTarget),
    /// The run's standard output (`LogName::Stdout` on a `Receiver`), shared with the tool's
    /// `out` writer (`ncbi_app::run_app`).
    Stdout,
}

/// The tools' output streams of a run (`OpenFiles::keep_stream`) and how its other outputs ended
/// (`EndNotes`), in one allocation of the run.
#[derive(Default)]
struct RunStreams {
    list: Mutex<Vec<crate::report::ostream::ReportStream>>,
    /// `NOTED_FAILED` where a write of an output of the run that is none of `list` failed other
    /// than at a closed pipe (a file that a tool writes by its name, the caller's writer of a
    /// library run's standard output), `NOTED_CLOSED` where such a write met a pipe whose reader
    /// has closed it (the caller's writer, a file that a tool writes by its name and that is a
    /// named pipe, `blastdb_aliastool`'s standard output).
    noted: std::sync::atomic::AtomicU8,
}

/// `RunStreams::noted`: a failed write.
const NOTED_FAILED: u8 = 1;
/// `RunStreams::noted`: a closed pipe.
const NOTED_CLOSED: u8 = 2;

/// The handle by which an output of a run that is none of its streams notes how its writes ended
/// (`OpenFiles::end_notes`: the caller's writer of a library run's standard output,
/// `ncbi_app::files::CallerOutput`; a file that a tool writes by its name and the standard output
/// of `blastdb_aliastool`, through `OpenFiles::note_write`), which the run's end reads
/// (`OpenFiles::finish_streams`).
#[derive(Clone)]
pub(crate) struct EndNotes(Arc<RunStreams>);

impl EndNotes {
    /// Notes a failed write other than at a closed pipe (`report::ostream::StreamEnd::Failed`).
    pub(crate) fn note_failed_write(&self) {
        self.0
            .noted
            .fetch_or(NOTED_FAILED, std::sync::atomic::Ordering::Relaxed);
    }

    /// Notes a write that met a pipe whose reader has closed it, which ends the run as a stream's
    /// closed pipe ends it (`report::ostream::StreamEnd::Closed`).
    pub(crate) fn note_closed_pipe(&self) {
        self.0
            .noted
            .fetch_or(NOTED_CLOSED, std::sync::atomic::Ordering::Relaxed);
    }
}

/// The files that one run of a tool opens by name for writing (`ncbi_app::run_app`: the file of
/// `-logfile` and the outputs, `-out FILE`), as the system opens them (line NP WW3a, D-WW3-9,
/// 2026-11-23). On `Disk` the file system's: `-logfile` as `diag_target` opens it, an output made
/// or emptied by `File::create`, as before. For a `Receiver`, each name as the command line of a
/// user on Linux opens it in the run's working directory (`log_name`, `output_name`), in the run's
/// table of files (`FileTable`, which a search's files share), where every name of one path is
/// one file (`file_key`: `x`, `./x` and `sub/../x` are one), shared as the system shares a file
/// that a process opens twice (`-out x -logfile x`): each opening writes at its own position, the
/// output's opening empties the file, the log's appends to its end. A file goes to the receiver
/// as it is written (`FileReceiver::open`) or whole when the run's files end, which they do when
/// the run ends (`ncbi_app::run_app`, `RunFiles::end`).
///
/// The tools' output streams that the run opened (`keep_stream`: NCBI's `-out` and `cout`,
/// `ncbi_app::files::tool_stream`) are ended after the run and its texts (`finish_streams`), as
/// NCBI's arguments close their streams after `Run`.
#[derive(Clone)]
pub(crate) struct OpenFiles {
    table: Option<Arc<FileTable>>,
    streams: Arc<RunStreams>,
    /// The run is the command line's process (`ncbi_app::run`, `of_command_line`): its output
    /// streams are NCBI's and tied to its standard error (`ncbi_app::files::tool_stream`).
    command_line: bool,
    /// The command line of a run of LOSAT Web (`with_words`), which the run's SAM `@PG` line
    /// writes (`cmdline_args`); `None` for the command line's process and a library call.
    line: Option<Arc<[u8]>>,
    /// The run's `-logfile` shares standard output on a `Receiver` (`ToolLog::Stdout`):
    /// `OutputFile::Caller` forwards NCBI's cuts and flushes to the shared buffered stdout stream
    /// so interleaving matches the CLI's `Cout` stream.
    tool_log_stdout: bool,
}

impl std::fmt::Debug for OpenFiles {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(if self.table.is_some() {
            "Receiver"
        } else {
            "Disk"
        })
    }
}

/// The one table of the files that a `Receiver`'s run opens by name for writing (`RunFiles::
/// Receiver`, line RG item F1w-r3): the file of `-logfile` (`RunFiles::log_target`,
/// `OpenFiles::log_target`), a search's strategy file and PSSM files (`RunFiles::open_file`) and
/// a tool's outputs (`OpenFiles::create`), each opened where and as the command line opens it,
/// in the order it opened them, by their paths (`file_key`), as the system keeps the files of a
/// directory: one file per path, which every opening of the path shares (`Opening`). The
/// receiver gets the files when the run's files end (`end`). No NCBI counterpart: NCBI writes
/// files.
pub struct FileTable {
    receiver: Arc<dyn FileReceiver>,
    files: Mutex<Vec<(Vec<u8>, Arc<Mutex<SharedFile>>)>>,
    /// The order of the run's first close of an opening of each path (`SharedFile::closed`).
    clock: Arc<std::sync::atomic::AtomicU64>,
    /// The run's files have ended (`end`): an opening made after it writes nowhere and fails.
    ended: std::sync::atomic::AtomicBool,
    /// The folders outside the working directory whose files the run makes in the host's folder
    /// (`OpenFiles::place`), in the order the run placed them.
    placed: Mutex<Vec<Placed>>,
    /// Host-prefix to NCBI-opened-path mappings registered by `OpenFiles::place`, used by
    /// `check_disk_path` and `hand_back` so Linux `NAME_MAX`/`PATH_MAX` limits apply to the exact
    /// path NCBI opens (`m_OutputDbName` + suffix for a database, typed name + suffix for GI masks)
    /// rather than the shorter host folder path.
    placed_prefixes: Mutex<Vec<PlacedPrefix>>,
    /// The run keeps none of its PSSM files (`RunFiles::unkept`): each name is the null device.
    unkept: bool,
}

/// A folder outside the run's working directory whose files a tool makes through the file system
/// in a folder of the host's (`OpenFiles::place`).
struct Placed {
    /// The folder's path (`file_key`): every name of it is one folder.
    key: Vec<u8>,
    /// The folder as the run first named it, with its final `/` (`../`, `/tmp/x/`): its files'
    /// names are read from it (`output_name`).
    typed: Vec<u8>,
    /// The folder as NCBI opens files in it, with its final `/` (`m_OutputDbName`'s directory for
    /// a database, or `typed` for a GI mask).
    opened: Vec<u8>,
    /// The host's folder that holds its files (in `FileReceiver::outside_directory`).
    folder: std::path::PathBuf,
}

/// Maps one placed base path under the host folder back to the path NCBI opens.
struct PlacedPrefix {
    host: Vec<u8>,
    opened: Vec<u8>,
    gi_mask: bool,
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-798 (an output argument's stream,
// `-export_search_strategy`: made or emptied)
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:50-66 (a PSSM
// file: version 0 removes an existing file of the name and makes it again; a numbered one is made
// or emptied)
/// How an opening writes to its file (`FileTable::open`), as the command line opens it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Opening {
    /// To its end, for every write, the file made where it is missing and never emptied: the file
    /// of `-logfile`, which NCBI opens to append to it, making it where it is missing.
    Append,
    /// From its start, at its own position, after it emptied the file of the path (`O_TRUNC`),
    /// which its other openings keep sharing: an output (`create`), the strategy file, a numbered
    /// PSSM file (`-save_each_pssm`).
    Create,
    /// From its start, at its own position, in a new file of the path: the file that the path had
    /// is removed first, so that its other openings write to a file that is no file of the run
    /// any more (`CAutoOutputFileReset` of version 0: `-out_pssm F`, `-out_ascii_pssm F` without
    /// `-save_each_pssm`; `psiblast::pssm::PssmFile::open_in`).
    Replace,
}

impl OpenFiles {
    /// The files of a run whose files go to `files`: a `Receiver`'s run opens them in its table.
    pub(crate) fn new(files: &RunFiles) -> Self {
        OpenFiles {
            table: match files {
                RunFiles::Disk => None,
                RunFiles::Receiver(table) => Some(table.clone()),
            },
            streams: Arc::default(),
            command_line: false,
            line: None,
            tool_log_stdout: false,
        }
    }

    /// The run's files as the command line's process's (`ncbi_app::run`): its standard output
    /// and its `-out` are NCBI's streams, tied to its standard error (`command_line`).
    pub(crate) fn of_command_line(mut self) -> Self {
        self.command_line = true;
        self
    }

    /// The run's files as those of LOSAT Web's run (`ncbi_app::run_in` with a `Receiver`) of
    /// `program` with `words` (the words after `losat <program>`): the run's command line
    /// (`cmdline_args`) is `losat`, `program` and each word, each followed by one space, as the
    /// command line's process writes its own (`cli::command_line_bytes`).
    pub(crate) fn with_words(mut self, program: &str, words: &[std::ffi::OsString]) -> Self {
        let mut line = Vec::new();
        let head = [OsStr::new("losat"), OsStr::new(program)];
        for word in head
            .into_iter()
            .chain(words.iter().map(|word| word.as_os_str()))
        {
            line.extend_from_slice(&crate::utils::os_bytes::os_str_bytes(word));
            line.push(b' ');
        }
        self.line = Some(line.into());
        self
    }

    /// The side-file sink of outfmt 13 and 14 (`report::blast_xml2::SideFileSink`) when this run
    /// writes its files to a `FileReceiver` (LOSAT Web), whose side files open as the command line
    /// opens them (`SideFileSink::of_out`); `None` on `Disk` (where the files are written next to
    /// `out` on the file system).
    pub(crate) fn side_file_sink(
        &self,
        out: &std::path::Path,
    ) -> Option<crate::report::blast_xml2::SideFileSink> {
        let table = self.table.as_ref()?;
        Some(crate::report::blast_xml2::SideFileSink::of_out(
            out,
            table.receiver.clone(),
        ))
    }

    /// Marks the run's files as sharing standard output with `-logfile /dev/stdout`
    /// (`ToolLog::Stdout` in `ncbi_app::run_app`).
    pub(crate) fn with_tool_log_stdout(mut self) -> Self {
        self.tool_log_stdout = true;
        self
    }

    /// Whether the run is the command line's process (`of_command_line`); a library run or a run
    /// of LOSAT Web writes to its caller's writers.
    pub(crate) fn command_line(&self) -> bool {
        self.command_line
    }

    /// The run's command line as NCBI's `GetCmdlineArgs` joins it for the `@PG` line of a SAM
    /// report: the command line's process's arguments (`of_command_line`:
    /// `cli::command_line_bytes`), the words of LOSAT Web's run (`with_words`), or none (a
    /// library call, which has no command line).
    pub(crate) fn cmdline_args(&self) -> Option<Vec<u8>> {
        if self.command_line {
            return Some(crate::cli::command_line_bytes());
        }
        self.line.as_deref().map(<[u8]>::to_vec)
    }

    /// Whether `-logfile` writes to the run's shared standard output (`with_tool_log_stdout`).
    pub(crate) fn tool_log_stdout(&self) -> bool {
        self.tool_log_stdout
    }

    /// The files of a run on the file system (`RunFiles::Disk`).
    pub(crate) fn disk() -> Self {
        OpenFiles {
            table: None,
            streams: Arc::default(),
            command_line: false,
            line: None,
            tool_log_stdout: false,
        }
    }

    /// Keeps `stream`, a tool's output stream of the run, to end it after the run
    /// (`finish_streams`).
    pub(crate) fn keep_stream(&self, stream: crate::report::ostream::ReportStream) {
        self.streams
            .list
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .push(stream);
    }

    /// Notes a failed write of an output of the run that is not one of its streams (a file that a
    /// tool writes by its name, the caller's writer of a library run's standard output), other
    /// than at a closed pipe: the run's end reads it (`finish_streams`).
    pub(crate) fn note_failed_write(&self) {
        self.end_notes().note_failed_write();
    }

    /// The handle by which an output of the run that is none of its streams notes how its writes
    /// ended (`EndNotes`), which the run's end reads (`finish_streams`).
    pub(crate) fn end_notes(&self) -> EndNotes {
        EndNotes(self.streams.clone())
    }

    /// Notes where `result`, the outcome of making or writing such an output (a file that NCBI's
    /// `ofstream` makes, or the run's standard output, whose failure it drops), is an error: a
    /// closed pipe (`report::ostream::ends_like_sigpipe`, exception 10) as `note_closed_pipe`, any
    /// other error as `note_failed_write`; `result` is given back.
    pub(crate) fn note_write<T>(&self, result: std::io::Result<T>) -> std::io::Result<T> {
        if let Err(error) = &result {
            if crate::report::ostream::ends_like_sigpipe(error) {
                self.end_notes().note_closed_pipe();
            } else {
                self.note_failed_write();
            }
        }
        result
    }

    /// Ends the tools' output streams of the run, in the order it opened them
    /// (`ReportStream::finish_tool`): how the run's outputs ended (`StreamEnd`), a write that
    /// met a closed pipe, which ended NCBI's process (`report::ostream::ends_like_sigpipe`), or
    /// one that failed otherwise (`note_failed_write` too).
    pub(crate) fn finish_streams(&self) -> crate::report::ostream::StreamEnd {
        let streams = std::mem::take(
            &mut *self
                .streams
                .list
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner),
        );
        let mut end = self.noted_end();
        for stream in streams {
            end = end.and(stream.finish_tool());
        }
        end
    }

    /// `Failed` where a failed write was noted (`EndNotes::note_failed_write`), then `Closed`
    /// where a closed pipe was (`EndNotes::note_closed_pipe`).
    fn noted_end(&self) -> crate::report::ostream::StreamEnd {
        let noted = self
            .streams
            .noted
            .load(std::sync::atomic::Ordering::Relaxed);
        if noted & NOTED_FAILED != 0 {
            crate::report::ostream::StreamEnd::Failed
        } else if noted & NOTED_CLOSED != 0 {
            crate::report::ostream::StreamEnd::Closed
        } else {
            crate::report::ostream::StreamEnd::Written
        }
    }

    /// Ends the tools' output streams of a run that ended at a write that met a closed pipe
    /// (`ncbi_app::Diag::closed`): in the command line's process NCBI's process, ended there by
    /// SIGPIPE, writes nothing more, so each stream makes NCBI's writes so far and drops what
    /// NCBI's buffer holds (`ReportStream::end_at_closed_pipe`; an `-out` file of blastdbcmd keeps
    /// only the blocks its buffer wrote before a post to a closed `-logfile`, line RG item T8d); a
    /// library run is no process that the signal ends, and its streams end as `finish_streams`
    /// ends them. `Closed`, or `Failed` where a write failed otherwise before (`StreamEnd::and`).
    pub(crate) fn end_streams_at_closed_pipe(&self) -> crate::report::ostream::StreamEnd {
        if !self.command_line {
            return self
                .finish_streams()
                .and(crate::report::ostream::StreamEnd::Closed);
        }
        let streams = std::mem::take(
            &mut *self
                .streams
                .list
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner),
        );
        let mut end = self
            .noted_end()
            .and(crate::report::ostream::StreamEnd::Closed);
        for stream in streams {
            end = end.and(stream.end_at_closed_pipe());
        }
        end
    }

    /// The target of the `-logfile` value `name` (`RunFiles::log_target`), whose file, for a
    /// `Receiver`, is an opening of the run's file of that path that appends to it
    /// (`DiagTarget::Stream`), or `ToolLog::Stdout` for `/dev/stdout`. `Err` with LOSAT's refusal
    /// reason when the name is a file of the run's directory.
    pub(crate) fn log_target(&self, name: Option<&OsStr>) -> Result<ToolLog, String> {
        match &self.table {
            None => Ok(ToolLog::Target(diag_target(name))),
            Some(table) => received_log_target(
                name,
                table.receiver.as_ref(),
                ToolLog::Target,
                |host_name, key| ToolLog::Target(table.log_file(&host_name, key)),
                || ToolLog::Stdout,
                // A file of the working directory that the run writes: the file system's, as
                // `diag_target` opens it there (`cerr` where it does not open).
                |path, _key| {
                    ToolLog::Target(
                        append_in_run_directory(&path).map_or(DiagTarget::Stderr, DiagTarget::file),
                    )
                },
            ),
        }
    }

    /// Like [`OpenFiles::log_target`], also enforcing the `Disk` self-reference refusal before
    /// opening or creating `-logfile` (`report::log_inputs::check_disk_logfile_with` of the run's
    /// files); with the target, the check's reading of the arguments, which the run opens
    /// (`ncbi_app::read`; `None` where the check read none).
    pub(crate) fn log_target_for<S: AsRef<OsStr>>(
        &self,
        words: &[S],
        start: &crate::blastinput::ncbi_environment::ApplicationStart,
        name: Option<&OsStr>,
    ) -> Result<(ToolLog, Option<Reading>), String> {
        let checked = if self
            .table
            .as_ref()
            .is_none_or(|table| table.receiver.writes_working_directory())
        {
            crate::report::log_inputs::check_disk_logfile_with(
                start.program(),
                words,
                crate::report::log_inputs::Supplied::default(),
                start,
                self,
                name,
            )?
        } else {
            None
        };
        Ok((self.log_target(name)?, checked))
    }

    // No NCBI counterpart: NCBI's reader opens the file of an `fPreOpen` key as it reads the word
    // (`CArg_OutputFile`); LOSAT's -logfile check reads the command line before the run and asks
    // whether that opening succeeds without making it.
    /// Whether [`OpenFiles::create`] of `name` opens a file, without making or emptying one (an
    /// existing file is opened and closed, a FIFO is not opened;
    /// `ncbi_app::files::PreOpen::Check`): on `Disk` the file system's answer
    /// (`disk_can_create`); for a `Receiver`, the name as `create` reads it
    /// (`receiver_output_name`), without its opening in the run's table: `Err` exactly where
    /// `create` gives `Err`.
    pub(crate) fn can_create(&self, name: &(impl AsRef<OsStr> + ?Sized)) -> Result<(), Unopened> {
        let name = name.as_ref();
        let Some(table) = &self.table else {
            return disk_can_create(name);
        };
        match receiver_output_name(table.receiver.as_ref(), name.as_encoded_bytes()) {
            OutputName::Unopened(_) => Err(Unopened),
            OutputName::File { .. }
            | OutputName::Stdout
            | OutputName::Discard
            | OutputName::Full
            | OutputName::StandardError
            | OutputName::Special
            | OutputName::Existing { .. } => Ok(()),
        }
    }

    /// The output file `name` that a tool opens by name for writing (NCBI's `CNcbiOfstream` of the
    /// name: `-out FILE` of windowmasker, which made or emptied the file; the callers take `-` and
    /// the empty name first). On `Disk` the file of the file system, made or emptied
    /// (`File::create`, as before); `Err` where it does not open. For a `Receiver`, the name as the
    /// command line of a user on Linux opens it in the run's working directory (`output_name`): the
    /// run's file of that path, emptied (a file that the run opened before under that path or
    /// another name of it, `file_key`, is that file, named by `host_file_name`); the run's standard
    /// output for a name of it (`/dev/stdout`); writes that are lost (the null device) or that
    /// fail (`/dev/full`); `Err` where that command line cannot open it (a directory, a folder
    /// that the run's directory does not have, a directory of root's); and LOSAT's refusal of the
    /// names whose writes LOSAT Web does not reproduce (`Created::Refused`).
    pub(crate) fn create(&self, name: &(impl AsRef<OsStr> + ?Sized)) -> Result<Created, Unopened> {
        let name = name.as_ref();
        let Some(table) = &self.table else {
            return File::create(name)
                .map(|file| Created::File(OpenedFile::Disk(file)))
                .map_err(|_| Unopened);
        };
        let bytes = name.as_encoded_bytes();
        match receiver_output_name(table.receiver.as_ref(), bytes) {
            OutputName::Unopened(_) => Err(Unopened),
            OutputName::File {
                name: host_name,
                key,
            } => Ok(Created::File(OpenedFile::Shared(table.open(
                &host_name,
                key,
                Opening::Create,
                None,
            )))),
            OutputName::Stdout => Ok(Created::Stdout),
            OutputName::Discard => Ok(Created::File(OpenedFile::Discard)),
            OutputName::Full => Ok(Created::File(OpenedFile::Full)),
            OutputName::StandardError | OutputName::Special => {
                Ok(Created::Refused(special_output_refusal(name)))
            }
            OutputName::Existing { .. } => Ok(Created::Refused(existing_output_refusal(name))),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1199-1201 (cited at
    // `writedb::makeblastdb::run_with`)
    /// The file of the `-logfile` value `name` that a tool opens as an output to append its log to,
    /// besides its diagnostics' opening (`log_target`): makeblastdb's `AsOutputFile` with
    /// `fAppend`, which the system opens under the name as written (line WQA's D11 round 2). On
    /// `Disk` the file of the file system, made where it is missing (`Err` where it does not open,
    /// as for the empty name and `logs/`). For a `Receiver`, the name as the command line of a user
    /// on Linux opens it in the run's working directory (`output_name`): a file of a working
    /// directory that the run writes (`FileReceiver::writes_working_directory`) through the file
    /// system, appended to, as there; another file, an opening that appends to the run's file of
    /// that path (`file_key`), which the diagnostics' opening of the same path shares
    /// (`-logfile /tmp/mk.log`); the run's standard output (`/dev/stdout`) and standard error
    /// (`/dev/stderr`), where the log's lines go among the run's other bytes as the system writes
    /// them; lost writes (the null device) and failing ones (`/dev/full`), which makeblastdb does
    /// not check; `Err` where that command line cannot open it; and LOSAT's refusal of another
    /// device, a file of procfs and a file of the run's directory where the run writes none
    /// (`log_output_refusal`).
    pub(crate) fn log_output(&self, name: &OsStr) -> Result<LogOutput, Unopened> {
        let Some(table) = &self.table else {
            if name.is_empty() {
                return Err(Unopened);
            }
            return std::fs::OpenOptions::new()
                .append(true)
                .create(true)
                .open(name)
                .map(|file| LogOutput::File(OpenedFile::Disk(file)))
                .map_err(|_| Unopened);
        };
        Ok(match log_place(table.receiver.as_ref(), name)? {
            LogPlace::RunDirectory(path) => append_in_run_directory(&path)
                .map(|file| LogOutput::File(OpenedFile::Disk(file)))
                .ok_or(Unopened)?,
            LogPlace::Shared {
                name: host_name,
                key,
            } => LogOutput::File(OpenedFile::Shared(table.open(
                &host_name,
                key,
                Opening::Append,
                Some(RunFileOption::Logfile),
            ))),
            LogPlace::Stdout => LogOutput::Stdout,
            LogPlace::Stderr => LogOutput::Stderr,
            LogPlace::Discard => LogOutput::File(OpenedFile::Discard),
            LogPlace::Full => LogOutput::File(OpenedFile::Full),
            LogPlace::Refused(reason) => LogOutput::Refused(reason),
        })
    }

    // No NCBI counterpart: LOSAT Web's check of makeblastdb's words (line NP WW4f, 2026-11-28).
    /// What `log_output` of `name` gives, without opening anything (LOSAT Web's check of
    /// makeblastdb, `writedb::makeblastdb::Steps::Check`): `Err` where the command line cannot open it
    /// (`log_place`, the model of the names), `Ok(Some(reason))` with LOSAT's refusal, `Ok(None)`
    /// where it opens. A file of a working directory that the run writes is taken as opening where
    /// the model finds its folder (the system's other refusals, such as a folder that the user
    /// cannot write, are the run's: LOSAT Web's working directory has none). Always `Ok(None)` on
    /// `Disk`, where only the opening knows.
    pub(crate) fn log_output_check(&self, name: &OsStr) -> Result<Option<String>, Unopened> {
        let Some(table) = &self.table else {
            return Ok(None);
        };
        Ok(match log_place(table.receiver.as_ref(), name)? {
            LogPlace::Refused(reason) => Some(reason),
            _ => None,
        })
    }
}

/// Where the opening of the `-logfile` value `name` as an output that a tool appends its log to
/// (`OpenFiles::log_output`) writes, for `receiver`, before it opens anything: the name as the
/// command line of a user on Linux opens it in the run's working directory (`output_name`); `Err`
/// where that command line cannot open it.
fn log_place(receiver: &dyn FileReceiver, name: &OsStr) -> Result<LogPlace, Unopened> {
    let bytes = name.as_encoded_bytes();
    let here = |key: &[u8]| {
        receiver
            .writes_working_directory()
            .then(|| run_directory_path(key))
            .flatten()
    };
    let named = receiver_output_name(receiver, bytes);
    if let Some(reason) = log_output_refusal(name, &named) {
        return Ok(LogPlace::Refused(reason));
    }
    Ok(match named {
        OutputName::Unopened(_) => return Err(Unopened),
        OutputName::File {
            name: host_name,
            key,
        } => match here(&key) {
            Some(path) => LogPlace::RunDirectory(path),
            None => LogPlace::Shared {
                name: host_name,
                key,
            },
        },
        OutputName::Existing { key, .. } => match here(&key) {
            Some(path) => LogPlace::RunDirectory(path),
            None => LogPlace::Refused(existing_log_refusal(name)),
        },
        OutputName::Stdout => LogPlace::Stdout,
        OutputName::StandardError => LogPlace::Stderr,
        OutputName::Discard => LogPlace::Discard,
        OutputName::Full => LogPlace::Full,
        OutputName::Special => unreachable!("refused above (`log_output_refusal`)"),
    })
}

/// Where a log's opening writes (`log_place`).
enum LogPlace {
    /// The file of this path of a working directory that the run writes, through the file system
    /// (`append_in_run_directory`).
    RunDirectory(Vec<u8>),
    /// The run's file of this host name and path (`FileTable::open`, appending).
    Shared { name: Vec<u8>, key: Vec<u8> },
    /// The run's standard output.
    Stdout,
    /// The run's standard error.
    Stderr,
    /// Lost writes (the null device).
    Discard,
    /// Failing writes (`/dev/full`).
    Full,
    /// LOSAT's refusal of the name, the reason.
    Refused(String),
}

impl RunFiles {
    /// LOSAT's refusal reason for the opening of the `-logfile` value `name` as an output that a
    /// tool appends its log to (`OpenFiles::log_output`), without opening anything (the checks of
    /// a tool's words, which refuse what its run refuses, before the run opens a file): `Some` for
    /// a `Receiver` where the name is a device that LOSAT Web does not write, a file of procfs
    /// (`OutputName::Special`) or, where the run writes none of its directory's files, one of
    /// them. Always `None` on `Disk`.
    pub(crate) fn refused_log_output(&self, name: &OsStr) -> Option<String> {
        let RunFiles::Receiver(table) = self else {
            return None;
        };
        let receiver = table.receiver.as_ref();
        let named = receiver_output_name(receiver, name.as_encoded_bytes());
        log_output_refusal(name, &named).or_else(|| {
            (matches!(named, OutputName::Existing { .. }) && !receiver.writes_working_directory())
                .then(|| existing_log_refusal(name))
        })
    }
}

/// LOSAT's refusal reason of the `-logfile` value `name` as an output that a tool appends its log
/// to (`OpenFiles::log_output`), which `named` reads: a device whose writes LOSAT Web does not
/// reproduce or a file of procfs, whose writes change the process (`OutputName::Special`; the
/// standard error is the run's, `OutputName::StandardError`).
fn log_output_refusal(name: &OsStr, named: &OutputName) -> Option<String> {
    (*named == OutputName::Special).then(|| {
        format!(
            "a -logfile file '{}' that is a device or a file of procfs (LOSAT Web writes no \
             such file)",
            name.display()
        )
    })
}

/// What `OpenFiles::log_output` opened: the file of `-logfile` that a tool appends its log to.
pub(crate) enum LogOutput {
    /// A file, appended to (`OpenedFile::Disk` on the file system).
    File(OpenedFile),
    /// The run's standard output (`/dev/stdout` of a `Receiver`).
    Stdout,
    /// The run's standard error (`/dev/stderr` of a `Receiver`).
    Stderr,
    /// LOSAT's refusal of the name, the reason.
    Refused(String),
}

/// The symbolic links that Linux follows in one lookup of a path (`MAXSYMLINKS`); one more ends
/// it in `ELOOP`. The same bound on the other systems (`last_part_target`).
const MAX_SYMLINKS: usize = 40;

// No NCBI counterpart (`OpenFiles::can_create` on `Disk`, and `seqdb::alias::run_creates`).
/// Whether `File::create` of `name` (an `open` for writing that makes and empties the file) opens
/// on the file system, asked without making or emptying a file (an existing file is opened and
/// closed, a FIFO is not opened): the one form of the question, which the `-logfile` check asks
/// of the files that the argument reader opens and of the alias files that blastdb_aliastool
/// writes. Never for a name that
/// ends in a separator of the platform's paths (`ends_in_separator`), which that opening makes
/// and opens as no file, new or not (Linux and WASI `EISDIR` or `ENOTDIR`, Windows
/// `ERROR_DIRECTORY`); else the file system's
/// answer for the name (`system_can_create`).
pub(crate) fn disk_can_create(name: &OsStr) -> Result<(), Unopened> {
    if ends_in_separator(name) {
        return Err(Unopened);
    }
    system_can_create(name)
}

/// Whether `name` ends in a separator of the platform's paths (`std::path::is_separator`: `/`,
/// and `\` on Windows).
fn ends_in_separator(name: &OsStr) -> bool {
    name.as_encoded_bytes()
        .last()
        .is_some_and(|&byte| std::path::is_separator(char::from(byte)))
}

// No NCBI counterpart (`disk_can_create` with `faccessat`).
/// `disk_can_create` of a name that does not end in `/`: a name that resolves to a file where
/// that file opens as `create` opens it but without emptying it (`O_CREAT` without `O_TRUNC`,
/// which on a file that is there makes nothing and has the kernel make all of `create`'s checks:
/// the user's right to write, a directory, a running program, a read-only file system, the rules
/// of sticky folders `fs.protected_regular`), without blocking and
/// without becoming the controlling terminal (`open_as_create`, which opens the file and closes
/// it). Its errors are `create`'s, but for the two with which an opening that does not block ends
/// where `create`'s waits, which count as opens (`existing_file_answer`): `EAGAIN`
/// (`EWOULDBLOCK`) of a file on which another process holds a lease, which the opening asks it to
/// give up (Linux's `__break_lease`, fs/locks.c), and `EBUSY` of a device that another opening
/// holds (ALSA's PCM devices, `snd_pcm_open`, sound/core/pcm_native.c); a device whose driver ends
/// a non-blocking opening with another error where `create`'s waits counts as one that does not
/// open. On macOS, a file that the file system keeps compressed, which that opening would
/// decompress, is asked of the system instead (`compressed`). Not a FIFO,
/// which such an opening refuses without a reader and wakes a reader that waits, while `create`
/// waits for one:
/// where the user may write it and, on Linux, it is not append-only (`is_append_only`) and the
/// rule of sticky folders `fs.protected_fifos` lets `create` open it,
/// `sticky_folder_can_create_fifo`); a missing name, after the symbolic links that point nowhere
/// (the system makes the file that such a link names, `last_part_target`), where
/// `missing_can_create` makes it. Every other failure of the lookup (a folder that is missing or
/// no directory, a name too long for its file system, a loop of links, a folder the user may not
/// search) fails `create` too.
#[cfg(unix)]
fn system_can_create(name: &OsStr) -> Result<(), Unopened> {
    use rustix::fs::{Access, OFlags};
    use std::os::unix::fs::FileTypeExt;
    let path = std::path::Path::new(name);
    match std::fs::metadata(path) {
        Ok(meta) if meta.file_type().is_fifo() => {
            if !open_permits(path, Access::WRITE_OK) {
                return Err(Unopened);
            }
            #[cfg(any(target_os = "linux", target_os = "android"))]
            {
                if is_append_only(path) {
                    return Err(Unopened);
                }
                sticky_folder_can_create_fifo(path, &meta)?;
            }
            Ok(())
        }
        #[cfg(target_os = "macos")]
        Ok(meta) if compressed(&meta) => match open_permits(path, Access::WRITE_OK) {
            true => Ok(()),
            false => Err(Unopened),
        },
        Ok(_) => existing_file_answer(open_as_create(path, OFlags::WRONLY)),
        Err(error) if error.kind() == io::ErrorKind::NotFound => {
            let target = last_part_target(path).map_err(|_| Unopened)?;
            missing_can_create(target.as_os_str())
        }
        Err(_) => Err(Unopened),
    }
}

// No NCBI counterpart (`system_can_create` of a file that is there and no FIFO).
/// Whether `create` opens a file that is there and no FIFO, from `opening`, the answer of its
/// opening as `create`'s that does not block (`open_as_create` for writing): its success and the
/// two errors with which that opening ends where `create`'s waits (`EAGAIN` of a lease, `EBUSY`
/// of a device that another opening holds; `system_can_create`) count as opens; every other
/// error, one that `create` gets too, as one that does not.
#[cfg(unix)]
fn existing_file_answer(opening: rustix::io::Result<()>) -> Result<(), Unopened> {
    use rustix::io::Errno;
    match opening {
        Ok(()) | Err(Errno::AGAIN | Errno::BUSY) => Ok(()),
        Err(_) => Err(Unopened),
    }
}

// No NCBI counterpart (`create`'s opening of a file that is there, on unix).
/// An opening of `path` with `access` (an access mode, with `O_DIRECTORY` where it is asked) as
/// `create` opens a file but without emptying it (`O_CREAT` and `create`'s mode, without
/// `O_TRUNC`), without blocking and without becoming the controlling terminal; the file that
/// opens is closed at once. An opening that a signal interrupts (`EINTR`) is made again, as
/// `create`'s is (std's `cvt_r`).
#[cfg(unix)]
fn open_as_create(path: &std::path::Path, access: rustix::fs::OFlags) -> rustix::io::Result<()> {
    use rustix::fs::{Mode, OFlags};
    let flags = access | OFlags::CREATE | OFlags::NONBLOCK | OFlags::NOCTTY | OFlags::CLOEXEC;
    // `create`'s mode, for a file that goes between the lookup and this opening.
    let mode = Mode::RUSR | Mode::WUSR | Mode::RGRP | Mode::WGRP | Mode::ROTH | Mode::WOTH;
    rustix::io::retry_on_intr(|| rustix::fs::open(path, flags, mode)).map(drop)
}

// No NCBI counterpart (the kernel's walk of the symbolic links of a name's last part).
/// The name that `path` names after the symbolic links of its last part (a link's target read
/// from the link's folder), with no other lookup; `ELOOP` past `MAX_SYMLINKS` links.
fn last_part_target(path: &std::path::Path) -> io::Result<std::path::PathBuf> {
    let mut path = path.to_path_buf();
    for _ in 0..=MAX_SYMLINKS {
        match std::fs::read_link(&path) {
            Ok(target) => {
                path = path
                    .parent()
                    .map_or_else(|| target.clone(), |folder| folder.join(&target));
            }
            Err(_) => return Ok(path),
        }
    }
    Err(too_many_links())
}

/// The error of a lookup that meets more than `MAX_SYMLINKS` symbolic links: `ELOOP` on Unix.
fn too_many_links() -> io::Error {
    #[cfg(unix)]
    {
        rustix::io::Errno::LOOP.into()
    }
    #[cfg(not(unix))]
    {
        io::Error::other("too many levels of symbolic links")
    }
}

// No NCBI counterpart (`system_can_create` of a file that macOS keeps compressed).
/// Whether `meta` is the `stat` of a regular file that macOS's file system keeps compressed
/// (`UF_COMPRESSED`, `<sys/stat.h>`). An open to write would decompress the file and give it a new
/// modification time (probe run 48708324566 on macOS 15: a copy of `/bin/sh` that the `-logfile`
/// check of a refused run opened), so the system is asked instead ([`open_permits`], with the
/// effective IDs, which the open uses). XNU decides both with the same authorization of the right
/// to write the data (a read-only volume, the immutable and append-only flags, ACLs, root), but
/// their answers can still differ, and no call without the open's side effect tells where: the
/// open fails where its decompression fails (no room for the decompressed data, a damaged
/// compressed payload), and it asks the security policies' open hook (`mac_vnode_check_open`,
/// which Endpoint Security clients answer) where `faccessat` asks their access hook
/// (`mac_vnode_check_access`) and kauth listeners see its request marked advisory. There the file
/// is taken to open while `create` fails (the alias file that the run then does not write is taken
/// as written, `seqdb::alias::WrittenAlias::of_files`). Only for these files: the opening stays
/// the check of every other file, as `access(2)` does not tell every refusal of the open (on NFS
/// and FUSE its answer can differ from the open's, access(2) NOTES).
#[cfg(target_os = "macos")]
fn compressed(meta: &std::fs::Metadata) -> bool {
    use std::os::macos::fs::MetadataExt;
    meta.is_file() && meta.st_flags() & UF_COMPRESSED != 0
}

/// macOS's file flag of a file that the file system keeps compressed (`<sys/stat.h>`).
#[cfg(target_os = "macos")]
pub(crate) const UF_COMPRESSED: u32 = 0x20;

// No NCBI counterpart (the append-only rule of Linux's `may_open`, fs/namei.c).
/// Whether the file `path` is append-only (`chattr +a`: `STATX_ATTR_APPEND` in `statx`'s
/// attributes), which Linux opens for writing only with `O_APPEND` (`may_open`, `EPERM`), so not
/// as `create` opens it, while its `access` does not ask that rule; `false` where `statx` does not
/// tell (Linux before 4.11, a file system that does not report the attribute).
#[cfg(any(target_os = "linux", target_os = "android"))]
fn is_append_only(path: &std::path::Path) -> bool {
    use rustix::fs::{AtFlags, StatxAttributes, StatxFlags, CWD};
    rustix::fs::statx(CWD, path, AtFlags::empty(), StatxFlags::empty())
        .is_ok_and(|stat| stat.stx_attributes.contains(StatxAttributes::APPEND))
}

// No NCBI counterpart (`system_can_create` of an existing FIFO on Linux).
/// Whether Linux's rule of sticky folders (`may_create_in_sticky`, fs/namei.c, which every
/// `O_CREAT` opening of a file that is there runs; sysctl `fs.protected_fifos`) lets `create`
/// open the FIFO `path` (`fifo`, its `stat`), asked without opening it, from the `stat` of the
/// folder that holds it after the links of the name's last part (`holding_folder`): a FIFO that
/// no level of the sysctl refuses opens (`sticky_rule_refuses_fifo` at level 2); else the level
/// in /proc/sys/fs/protected_fifos decides, unless that file is root's (mode 0600 up to Linux
/// 5.18, 0644 since 5.19) or `stat` cannot tell the FIFO's owner from the folder's or from the
/// process (both the overflow ID, which `stat` shows for every owner outside the user
/// namespace's map, or that ID unread), where the kernel's own answer does
/// (`kernel_sticky_answer`).
#[cfg(any(target_os = "linux", target_os = "android"))]
fn sticky_folder_can_create_fifo(
    path: &std::path::Path,
    fifo: &std::fs::Metadata,
) -> Result<(), Unopened> {
    use std::os::unix::fs::MetadataExt;
    let folder = holding_folder(path).map_err(|_| Unopened)?;
    let overflowuid = proc_sys_number("/proc/sys/kernel/overflowuid");
    let told_from_fifo_owner =
        |uid: u32| uid != fifo.uid() || overflowuid.is_some_and(|overflow| overflow != uid);
    let folder_uid = Some(folder.uid()).filter(|&uid| told_from_fifo_owner(uid));
    let fsuid = Some(rustix::process::geteuid().as_raw()).filter(|&uid| told_from_fifo_owner(uid));
    let refuses =
        |level| sticky_rule_refuses_fifo(folder.mode(), folder_uid, fifo.uid(), fsuid, level);
    if !refuses(2) {
        return Ok(());
    }
    match proc_sys_number("/proc/sys/fs/protected_fifos") {
        Some(level) if folder_uid.is_some() && fsuid.is_some() => {
            if refuses(level) {
                Err(Unopened)
            } else {
                Ok(())
            }
        }
        _ => kernel_sticky_answer(path),
    }
}

// No NCBI counterpart (Linux's `may_create_in_sticky` for a FIFO, fs/namei.c).
/// Whether Linux's rule of sticky folders refuses an `O_CREAT` opening of an existing FIFO
/// owned by `fifo_uid` in a folder of mode `folder_mode` owned by `folder_uid`, for a process
/// whose file-system user ID is `fsuid` (`None` for either: an ID that may be another than the
/// FIFO owner's), at level `protected_fifos` of the sysctl: a sticky folder (`S_ISVTX`) and a
/// FIFO that neither the folder's owner nor the process owns, in a folder that everyone may
/// write (level 1 or 2) or its group may write (level 2).
#[cfg(any(target_os = "linux", target_os = "android"))]
fn sticky_rule_refuses_fifo(
    folder_mode: u32,
    folder_uid: Option<u32>,
    fifo_uid: u32,
    fsuid: Option<u32>,
    protected_fifos: u32,
) -> bool {
    protected_fifos != 0
        && folder_mode & 0o1000 != 0
        && folder_uid != Some(fifo_uid)
        && fsuid != Some(fifo_uid)
        && (folder_mode & 0o002 != 0 || (folder_mode & 0o020 != 0 && protected_fifos >= 2))
}

// No NCBI counterpart (`nd->dir_mode`, `nd->dir_vfsuid` of Linux's `link_path_walk`).
/// The `stat` of the folder that holds the file `path` names after the symbolic links of its
/// last part (`last_part_target`; the folder before its last `/`, `.` for none), as the kernel's
/// walk of an opening records it for the rule of sticky folders.
#[cfg(any(target_os = "linux", target_os = "android"))]
fn holding_folder(path: &std::path::Path) -> io::Result<std::fs::Metadata> {
    let target = last_part_target(path)?;
    let folder = target
        .parent()
        .filter(|folder| !folder.as_os_str().is_empty())
        .unwrap_or(std::path::Path::new("."));
    std::fs::metadata(folder)
}

/// The number in the /proc file `name` (a sysctl), or `None` where it cannot be read.
#[cfg(any(target_os = "linux", target_os = "android"))]
fn proc_sys_number(name: &str) -> Option<u32> {
    std::fs::read_to_string(name).ok()?.trim().parse().ok()
}

// No NCBI counterpart (an opening of a FIFO that runs Linux's rule of sticky folders and fails
// before the FIFO opens).
/// The kernel's answer of the rule of sticky folders for the FIFO `path` (one the user may
/// write), asked without opening it or waking a reader or a writer that waits for it, from an
/// opening as `create`'s (`open_as_create`: `O_CREAT`, which on a file that is there runs the
/// rule in `do_open`, fs/namei.c, `EACCES` where it refuses, before the file's own checks) with
/// `O_DIRECTORY`, which after the rule fails with `ENOTDIR` before the FIFO opens, up to Linux 6.3
/// (`kernel_sticky_answer_with`).
///
/// Left without the kernel's answer: on Linux 6.4 and later, which refuse `O_CREAT` and
/// `O_DIRECTORY` together before the rule (`EINVAL`, `build_open_flags`, fs/open.c), every FIFO
/// asked here. No other opening tells the rule's `EACCES` from a security module's: one with
/// access mode 3, which fails in `fifo_open` (fs/pipe.c) after the rule, asks SELinux for the
/// right `ioctl` and TOMOYO for the right to read, which `create`'s opening is not asked. Such a
/// FIFO counts as one that `create` opens; where the rule refuses it, the -logfile check refuses
/// a -logfile that names an input of the run (exit status 1, no file changed), while NCBI ends in
/// its argument error at reading time.
#[cfg(any(target_os = "linux", target_os = "android"))]
fn kernel_sticky_answer(path: &std::path::Path) -> Result<(), Unopened> {
    kernel_sticky_answer_with(path, open_as_create)
}

// No NCBI counterpart (`kernel_sticky_answer` with the kernel's answer given).
/// `kernel_sticky_answer` of the FIFO `path` from `opening` (an opening as `open_as_create` with
/// the access mode given), asked with `O_DIRECTORY`: its success (the rule ran and let the FIFO
/// open), `ENOTDIR` (the rule let it, Linux up to 6.3) and `EINVAL` (no answer, Linux 6.4 and
/// later) count the FIFO as one that `create` opens; every other error (the rule's `EACCES`, an
/// error of the lookup) as one that it does not.
#[cfg(any(target_os = "linux", target_os = "android"))]
fn kernel_sticky_answer_with(
    path: &std::path::Path,
    opening: impl FnOnce(&std::path::Path, rustix::fs::OFlags) -> rustix::io::Result<()>,
) -> Result<(), Unopened> {
    use rustix::fs::OFlags;
    use rustix::io::Errno;
    match opening(path, OFlags::WRONLY | OFlags::DIRECTORY) {
        Ok(()) | Err(Errno::NOTDIR | Errno::INVAL) => Ok(()),
        Err(_) => Err(Unopened),
    }
}

// No NCBI counterpart (`system_can_create` of a name that is missing).
/// Whether `O_CREAT` makes the missing file `path`: a name that does not end in `/` (which the
/// system opens as a directory, `EISDIR`: the target of a link that points nowhere can end in
/// one), in a folder (the bytes before its last `/`; `.` for none) that is a directory where the
/// user makes entries.
#[cfg(unix)]
fn missing_can_create(path: &OsStr) -> Result<(), Unopened> {
    use rustix::fs::Access;
    use std::os::unix::ffi::OsStrExt;
    if ends_in_separator(path) {
        return Err(Unopened);
    }
    let bytes = path.as_bytes();
    let folder = OsStr::from_bytes(match bytes.iter().rposition(|&byte| byte == b'/') {
        None => b".",
        Some(0) => b"/",
        Some(at) => &bytes[..at],
    });
    if !std::fs::metadata(folder).is_ok_and(|meta| meta.is_dir()) {
        return Err(Unopened);
    }
    match open_permits(Path::new(folder), Access::WRITE_OK | Access::EXEC_OK) {
        true => Ok(()),
        false => Err(Unopened),
    }
}

// No NCBI counterpart (`disk_can_create` without `faccessat`: Windows and WASI).
/// `disk_can_create` of a name that does not end in a separator: a regular file where it opens
/// for writing (without `create` and `truncate`); never a folder; another file that is there is
/// taken to open, without opening it (a pipe's opening waits for its reader, or on Windows
/// connects to its server); a missing name, after the
/// symbolic links of its last part (`last_part_target`, as on Unix), where its folder is a
/// directory (the user's right to write in it is not asked, as
/// `writedb::build_db::check_access_write` there).
#[cfg(not(unix))]
fn system_can_create(name: &OsStr) -> Result<(), Unopened> {
    let path = std::path::Path::new(name);
    match std::fs::metadata(path) {
        Ok(meta) if meta.is_file() => std::fs::OpenOptions::new()
            .write(true)
            .open(path)
            .map(drop)
            .map_err(|_| Unopened),
        Ok(meta) if meta.is_dir() => Err(Unopened),
        Ok(_) => Ok(()),
        Err(_) => {
            let target = last_part_target(path).map_err(|_| Unopened)?;
            let folder = target
                .parent()
                .filter(|folder| !folder.as_os_str().is_empty())
                .unwrap_or(std::path::Path::new("."));
            match folder.is_dir() {
                true => Ok(()),
                false => Err(Unopened),
            }
        }
    }
}

/// Resolves `bytes` as an output file name of `receiver` (`output_name` in the run's view,
/// `RunView`), turning a new file whose `file_key` matches `FileReceiver::output_read_files` into
/// `OutputName::Existing`.
fn receiver_output_name(receiver: &dyn FileReceiver, bytes: &[u8]) -> OutputName {
    receiver_output_name_with_limit(receiver, bytes, bytes)
}

/// Whether the command line's open of the output file `name` for writing succeeds in `receiver`'s
/// run (`receiver_output_name`: not `OutputName::Unopened`), as `OpenFiles::can_create` asks it:
/// a side file of outfmt 13 or 14 named after a tool run's `-out` (`blast_xml2::SideFileSink`;
/// `/dev/stdout_1.xml`, in a directory of root's, does not open, as on the command line).
pub(crate) fn receiver_opens(receiver: &dyn FileReceiver, name: &[u8]) -> bool {
    !matches!(
        receiver_output_name(receiver, name),
        OutputName::Unopened(_)
    )
}

/// Whether the output file `name` of `receiver`'s run has the name of a file of the taxonomy
/// database (`taxdb.bti`, `taxdb.btd`), in any folder and whether that file is there or not, or is a
/// file that the run has of its databases: a file beside one of `FileReceiver::database_files`, with
/// the same path but for the extension (the run opens only those that its options ask for). The
/// lists and masks that an alias file names and `taxonomy4blast.sqlite3` are read before a PSSM is
/// written, so they are none (NCBI BLAST+ 2.17.0).
fn is_database_file(receiver: &dyn FileReceiver, name: &Path) -> bool {
    let existing = |name: &[u8]| match receiver_output_name(receiver, name) {
        OutputName::Existing { key, .. } => Some(key),
        _ => None,
    };
    let file = match receiver_output_name(receiver, name.as_os_str().as_encoded_bytes()) {
        OutputName::File { key, .. } if is_taxdb_file(&key) => return true,
        OutputName::Existing { key, .. } => key,
        _ => return false,
    };
    is_taxdb_file(&file)
        || database_of_file(&file, SeqType::Protein).is_some_and(|database| {
            receiver
                .database_files()
                .iter()
                .filter_map(|file| existing(file))
                .any(|other| database_of_file(&other, SeqType::Protein) == Some(database))
        })
}

/// Same as [`receiver_output_name`], but checks Linux's `NAME_MAX`/`PATH_MAX` limit (`fits`)
/// against `limit_bytes` (NCBI's opened path) rather than `bytes` (the typed name).
fn receiver_output_name_with_limit(
    receiver: &dyn FileReceiver,
    bytes: &[u8],
    limit_bytes: &[u8],
) -> OutputName {
    let view = RunView::new(receiver, receiver.output_read_files());
    match view.output_name_with_limit(bytes, limit_bytes) {
        OutputName::File { name, key } if view.reads(&key) => OutputName::Existing { name, key },
        other => other,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1051-1071 (cited
// at `writedb::build_db::create_directories_in`)
// No NCBI counterpart for the reading: LOSAT Web has no file system (line NP WW4i, 2026-11-28).
// makeblastdb asks three questions of the folder `d` of its database (`CreateDirectories`):
// whether it is a directory (`CDir::Exists`), else whether `CreatePath` makes it, then whether the
// user may write in it (`CheckAccess` for write access). A `Receiver`'s run answers them as the command line
// of a user on Linux answers them in the run's working directory, on the model that reads the
// names of the other tools' outputs (`output_name`): the folders of the run's directory are the
// file system's, and those outside it the model's (`directory_at`, `user_makes`), so that the
// database goes where `-out` of another tool would put a file (`../db`, `/tmp/db`, abi_v2.md §4).
impl OpenFiles {
    /// Whether the folder `d` of makeblastdb's database is a directory (`CDir::Exists` of
    /// `CreateDirectories`), for a `Receiver`: the name walked in the run's working directory as
    /// the system walks it (`walked_folder`). `None` on `Disk`, where the file system tells.
    pub(crate) fn folder_is_directory(&self, d: &[u8]) -> Option<bool> {
        let table = self.table.as_ref()?;
        Some(walked_folder(&RunView::new(table.receiver.as_ref(), &[]), d).is_some())
    }

    /// Whether the user may write in the folder `d` (`CheckAccess` for write access in
    /// `CreateDirectories`), for a `Receiver`: a directory (`walked_folder`) where the user makes
    /// entries (`user_makes`: the working directory's tree, a home, `USER_DIRECTORIES`; not `/`,
    /// `/proc`, `/etc`). `None` on `Disk`.
    pub(crate) fn folder_writable(&self, d: &[u8]) -> Option<bool> {
        let table = self.table.as_ref()?;
        Some(
            walked_folder(&RunView::new(table.receiver.as_ref(), &[]), d)
                .is_some_and(|(path, _)| user_makes(&path)),
        )
    }

    /// `CreatePath` of the folder `d` (`CreateDirectories`, where `d` is no directory), for a
    /// `Receiver`: `d` made absolute in the working directory and normalized without links, as
    /// NCBI makes it (`nodir/..` is the working directory, which is there). A folder strictly
    /// inside the working directory is the file system's to make, under its normalized path
    /// (`MadeFolder::InRunDirectory`); a folder elsewhere is there, or made where the user makes
    /// entries in the deepest folder of it that the system has (`MadeFolder::Outside`; the model
    /// takes the folders of the working directory's tree and of a user's directory as present,
    /// `directory_at`, so only a folder in root's directories is missing: `/etc/x`, `/work`).
    /// `None` on `Disk`.
    pub(crate) fn make_folder(&self, d: &[u8]) -> Option<MadeFolder> {
        let table = self.table.as_ref()?;
        let view = RunView::new(table.receiver.as_ref(), &[]);
        let entry = |path: &[u8], cwd: &[u8]| view.entry(path, cwd);
        let cwd = working_directory(d);
        let joined = if d.first() == Some(&b'/') {
            d.to_vec()
        } else {
            [cwd.as_slice(), b"/", d].concat()
        };
        let Some(path) =
            crate::blastinput::ncbi_environment::PathRules::Unix.normalize(&joined, None)
        else {
            return Some(MadeFolder::Outside(false));
        };
        if let Some(inside) = inside_cwd(&path, &cwd) {
            return Some(MadeFolder::InRunDirectory(inside.to_vec()));
        }
        let mut prefix = path.as_slice();
        loop {
            let at = if prefix.is_empty() {
                b"/".as_slice()
            } else {
                prefix
            };
            if let Some(found) = Walk::resolve(at, &cwd) {
                if folder_present(&found, &cwd, Some(&entry), true) {
                    return Some(MadeFolder::Outside(
                        prefix.len() == path.len() || user_makes(&found),
                    ));
                }
            }
            if prefix.is_empty() {
                return Some(MadeFolder::Outside(false));
            }
            prefix = &prefix[..prefix.iter().rposition(|byte| *byte == b'/').unwrap_or(0)];
        }
    }

    /// Where a tool that writes its files through the file system makes the file `name` and the
    /// files named `name` and a suffix (makeblastdb's database, `-out`, with its extensions, and
    /// the files of a GI mask), for a `Receiver` whose host gives a folder for the files outside
    /// its working directory (`FileReceiver::outside_directory`): a name whose folder, walked as
    /// `walked_folder` walks it, is a directory outside the working directory where the user makes
    /// entries (`user_makes`: `../db`, `sub/../../db`, `/tmp/x/db`) is made in a folder of the
    /// host's, one per folder (`file_key`: `../` and `sub/../../` are one), whose files the run
    /// hands back under their names when it ends (`hand_back`); the path of `name` there, joined
    /// with the platform's separator (`MAIN_SEPARATOR`) as the listing of the folder
    /// (`std::fs::read_dir`) joins its files' paths, which `ncbi_path_for` maps back at any of the
    /// platform's separators (`std::path::is_separator`: `/`, and `\` too on Windows).
    /// `opened_name` is the path NCBI opens (`m_OutputDbName` for a database, `name` for a GI
    /// mask), recorded so `check_disk_path` and `hand_back` apply Linux's `NAME_MAX`/`PATH_MAX`
    /// limits to NCBI's path rather than the shorter host folder path. `None` on `Disk`, where the
    /// host gives no folder, for a name of the run's directory and for one in a folder that the
    /// user cannot write: the file system opens the name as typed (a file of the run's directory,
    /// or none).
    pub(crate) fn place(
        &self,
        name: &[u8],
        opened_name: &[u8],
        gi_mask: bool,
    ) -> io::Result<Option<Vec<u8>>> {
        let Some(table) = &self.table else {
            return Ok(None);
        };
        let Some(at) = name.iter().rposition(|byte| *byte == b'/') else {
            return Ok(None);
        };
        let (folder, last) = (&name[..=at], &name[at + 1..]);
        if last.is_empty() {
            return Ok(None);
        }
        let Some(outside) = table.receiver.outside_directory() else {
            return Ok(None);
        };
        let Some((path, cwd)) = walked_folder(&RunView::new(table.receiver.as_ref(), &[]), folder)
        else {
            return Ok(None);
        };
        if path == cwd || inside_cwd(&path, &cwd).is_some() || !user_makes(&path) {
            return Ok(None);
        }
        let opened_folder = opened_name
            .iter()
            .rposition(|byte| *byte == b'/')
            .map_or(folder, |pos| &opened_name[..=pos]);
        let key = file_key(&path, &cwd);
        let mut placed = table.placed.lock().unwrap_or_else(PoisonError::into_inner);
        let index = match placed.iter().position(|place| place.key == key) {
            Some(index) => index,
            None => {
                let host = outside.join(placed.len().to_string());
                // Empty: a host that keeps its folder across runs may hold what an earlier run
                // that ended in a trap left there.
                let _ = std::fs::remove_dir_all(&host);
                std::fs::create_dir_all(&host)?;
                placed.push(Placed {
                    key,
                    typed: folder.to_vec(),
                    opened: opened_folder.to_vec(),
                    folder: host,
                });
                placed.len() - 1
            }
        };
        let mut host_path =
            crate::utils::os_bytes::os_str_bytes(placed[index].folder.as_os_str()).into_owned();
        host_path.push(std::path::MAIN_SEPARATOR as u8);
        host_path.extend_from_slice(last);
        drop(placed);
        table
            .placed_prefixes
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push(PlacedPrefix {
                host: host_path.clone(),
                opened: opened_name.to_vec(),
                gi_mask,
            });
        Ok(Some(host_path))
    }

    /// Makes the run the active run of the current thread for the duration of the returned guard
    /// (`ACTIVE_RUN`): its file streams note a failed write in its notes
    /// (`note_failed_file_write`), which its end reads (`finish_streams`). A tool's run enters it
    /// once, where it starts (`ncbi_app::run_app_target`; makeblastdb's with the path check,
    /// `enter_disk_guard`).
    pub(crate) fn enter_run(&self) -> RunGuard {
        self.enter_active(None)
    }

    /// `enter_run` with the `Receiver` disk-path limit check (`check_disk_path`) of makeblastdb's
    /// run. On `Disk` (`table` is `None`), no table is active, so CLI paths are untouched.
    pub(crate) fn enter_disk_guard(&self) -> RunGuard {
        self.enter_active(self.table.clone())
    }

    fn enter_active(&self, disk_table: Option<Arc<FileTable>>) -> RunGuard {
        let active = ActiveRun {
            disk_table,
            notes: self.end_notes(),
        };
        let previous = ACTIVE_RUN.with(|slot| slot.replace(Some(active)));
        RunGuard { previous }
    }

    /// Hands the files that the run made in the host's folders (`place`) to the receiver, as the
    /// run's files under the names that the command line's files have (`output_name` of the
    /// folder as the run named it and the file's name: `../db.nhr`, `/tmp/x/db.nal`), each file's
    /// bytes from the host's file, which then goes, and then the host's folder (No NCBI
    /// counterpart: NCBI's files are where it made them). The folders in the order the run placed
    /// them, the files of each by name in byte order, a folder's files before those of its
    /// folders. Every file is handed back; the first error, if any, is returned. Nothing on `Disk`.
    pub(crate) fn hand_back(&self) -> io::Result<()> {
        let Some(table) = &self.table else {
            return Ok(());
        };
        let placed =
            std::mem::take(&mut *table.placed.lock().unwrap_or_else(PoisonError::into_inner));
        let prefixes = std::mem::take(
            &mut *table
                .placed_prefixes
                .lock()
                .unwrap_or_else(PoisonError::into_inner),
        );
        let mut result = Ok(());
        for place in &placed {
            result = result.and(hand_back_folder(
                table,
                &placed,
                &prefixes,
                &place.typed,
                &place.folder,
            ));
            let _ = std::fs::remove_dir_all(&place.folder);
        }
        result
    }
}

/// The run whose files the current thread writes (`OpenFiles::enter_run`). A run's files are
/// written on the thread that runs it (the writer of makeblastdb and makeprofiledb starts no
/// thread), on the command line, in a library call and in LOSAT Web alike.
struct ActiveRun {
    /// makeblastdb's `Receiver` file table for `check_disk_path` (`OpenFiles::enter_disk_guard`);
    /// `None` on `Disk` and for the other tools.
    disk_table: Option<Arc<FileTable>>,
    /// The run's notes, where its file streams note a failed write (`note_failed_file_write`).
    notes: EndNotes,
}

thread_local! {
    /// The active run on this thread (`OpenFiles::enter_run`, `OpenFiles::enter_disk_guard`).
    static ACTIVE_RUN: RefCell<Option<ActiveRun>> = const { RefCell::new(None) };
}

/// RAII guard restoring the previous thread-local `ACTIVE_RUN` on drop.
pub(crate) struct RunGuard {
    previous: Option<ActiveRun>,
}

impl Drop for RunGuard {
    fn drop(&mut self) {
        let previous = self.previous.take();
        ACTIVE_RUN.with(|slot| {
            *slot.borrow_mut() = previous;
        });
    }
}

/// Notes a failed write of a file stream of the active run (`OpenFiles::enter_run`) other than
/// at a closed pipe: a file that the system did not open, a write, `lseek` or `close(2)` that
/// failed (`writedb::ofstream::FileBuf`), a volume file left under its old name by a rename that
/// failed (`writedb::files`), which NCBI's writer drops (exit status 0) and the run's end reports
/// (`OpenFiles::finish_streams`: exit status 6, line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A).
/// Nothing outside a run (the stream's own tests).
pub(crate) fn note_failed_file_write() {
    ACTIVE_RUN.with(|slot| {
        if let Some(active) = slot.borrow().as_ref() {
            active.notes.note_failed_write();
        }
    });
}

/// Whether `path` satisfies Linux's `NAME_MAX` (255 bytes per component) and `PATH_MAX` (< 4096
/// bytes including NUL) limits (`fits`).
pub(crate) fn fits_path(path: &[u8]) -> bool {
    fits(path)
}

/// Checks Linux's `NAME_MAX`/`PATH_MAX` limits for a file or directory created on disk during a
/// `Receiver` run (`OpenFiles::enter_disk_guard`). Placed host paths are mapped back to the exact
/// path NCBI opens (`m_OutputDbName` + extension, or GI-mask typed name + extension); paths inside
/// the run directory are checked directly. Returns `Ok(())` on `Disk` (CLI) runs.
pub(crate) fn check_disk_path(path: &std::path::Path) -> io::Result<()> {
    ACTIVE_RUN.with(|slot| {
        let borrow = slot.borrow();
        let Some(table) = borrow
            .as_ref()
            .and_then(|active| active.disk_table.as_ref())
        else {
            return Ok(());
        };
        let raw = crate::utils::os_bytes::path_bytes(path);
        let mapped = {
            let placed = table.placed.lock().unwrap_or_else(PoisonError::into_inner);
            let prefixes = table
                .placed_prefixes
                .lock()
                .unwrap_or_else(PoisonError::into_inner);
            ncbi_path_for(&placed, &prefixes, &raw)
        };
        let checked = mapped.as_deref().unwrap_or(&raw);
        if fits(checked) {
            Ok(())
        } else {
            Err(name_too_long())
        }
    })
}

/// `ENAMETOOLONG` (`io::Error` with the platform's raw OS error code: Unix `NAMETOOLONG`, WASI 37
/// mapped to `"File name too long"` by `ncbi_strerror`).
fn name_too_long() -> io::Error {
    #[cfg(unix)]
    {
        io::Error::from(rustix::io::Errno::NAMETOOLONG)
    }
    #[cfg(target_os = "wasi")]
    {
        io::Error::from_raw_os_error(37)
    }
    #[cfg(not(any(unix, target_os = "wasi")))]
    {
        io::Error::new(io::ErrorKind::InvalidInput, "File name too long")
    }
}

fn is_gi_mask_suffix(suffix: &[u8]) -> bool {
    [b".gmd", b".gnd", b".gmo", b".gno", b".gmi", b".gni"]
        .iter()
        .any(|ext| suffix.ends_with(*ext))
}

/// Maps a placed host path back to the path NCBI opens, or `None` if `host_path` is not inside a
/// placed folder.
fn ncbi_path_for(
    placed: &[Placed],
    prefixes: &[PlacedPrefix],
    host_path: &[u8],
) -> Option<Vec<u8>> {
    let mut best: Option<(usize, bool, Vec<u8>)> = None;
    for prefix in prefixes {
        let Some(rest) = host_path.strip_prefix(prefix.host.as_slice()) else {
            continue;
        };
        if !rest.is_empty() && rest[0] != b'.' && !std::path::is_separator(char::from(rest[0])) {
            continue;
        }
        let kind_match = prefix.gi_mask == is_gi_mask_suffix(rest);
        let better = match &best {
            None => true,
            Some((len, matched, _)) => {
                prefix.host.len() > *len || (prefix.host.len() == *len && kind_match && !*matched)
            }
        };
        if better {
            best = Some((
                prefix.host.len(),
                kind_match,
                [prefix.opened.as_slice(), rest].concat(),
            ));
        }
    }
    if let Some((_, _, mapped)) = best {
        return Some(mapped);
    }
    for place in placed {
        let folder = crate::utils::os_bytes::os_str_bytes(place.folder.as_os_str());
        if let Some(rest) = host_path
            .strip_prefix(folder.as_ref())
            .and_then(|tail| tail.split_first())
            .filter(|(first, _)| std::path::is_separator(char::from(**first)))
            .map(|(_, rest)| rest)
        {
            return Some([place.opened.as_slice(), rest].concat());
        }
    }
    None
}

/// Hands the files of the host's folder `folder`, named `typed` by the run (`OpenFiles::hand_back`),
/// to `table`'s receiver.
fn hand_back_folder(
    table: &Arc<FileTable>,
    placed: &[Placed],
    prefixes: &[PlacedPrefix],
    typed: &[u8],
    folder: &std::path::Path,
) -> io::Result<()> {
    let mut entries: Vec<(Vec<u8>, std::path::PathBuf, bool)> = std::fs::read_dir(folder)?
        .map(|entry| {
            let entry = entry?;
            let name = crate::utils::os_bytes::os_str_bytes(&entry.file_name()).into_owned();
            Ok((name, entry.path(), entry.file_type()?.is_dir()))
        })
        .collect::<io::Result<_>>()?;
    entries.sort();
    let mut result = Ok(());
    for (name, path, _) in entries.iter().filter(|(_, _, folder)| !folder) {
        let typed = [typed, name.as_slice()].concat();
        let host_bytes = crate::utils::os_bytes::path_bytes(path);
        let ncbi = ncbi_path_for(placed, prefixes, &host_bytes);
        let limit_path = ncbi.as_deref().unwrap_or(&typed);
        match receiver_output_name_with_limit(table.receiver.as_ref(), &typed, limit_path) {
            OutputName::File { name, key } => {
                let mut opening = table.open(&name, key, Opening::Create, None);
                result = result.and(copy_file(path, &mut opening));
            }
            _ => {
                result = result.and(Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "cannot hand back file outside the run directory: {}",
                        String::from_utf8_lossy(&typed)
                    ),
                )));
            }
        }
        let _ = std::fs::remove_file(path);
    }
    for (name, path, _) in entries.iter().filter(|(_, _, folder)| *folder) {
        let typed = [typed, name.as_slice(), b"/"].concat();
        result = result.and(hand_back_folder(table, placed, prefixes, &typed, path));
    }
    result
}

/// Copies the file `path` to `to` in pieces of 1 MiB.
fn copy_file(path: &std::path::Path, to: &mut dyn Write) -> io::Result<()> {
    use std::io::Read;
    let mut file = File::open(path)?;
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        let read = file.read(&mut buffer)?;
        if read == 0 {
            return Ok(());
        }
        to.write_all(&buffer[..read])?;
    }
}

/// What `CreatePath` of makeblastdb's folder gives for a `Receiver` (`OpenFiles::make_folder`).
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum MadeFolder {
    /// A folder strictly inside the run's working directory, at this normalized path relative to
    /// it: the file system makes it.
    InRunDirectory(Vec<u8>),
    /// A folder elsewhere: whether the system has it or makes it.
    Outside(bool),
}

/// The folder `d` walked in the run's working directory as the system walks it (`Walk`, in the
/// name's own `working_directory`): every folder of it present, as `output_name` walks a name's
/// folders (`folder_present`: inside the working directory the run's directory tells, outside it
/// the model's `directory_at`), the last a directory. Its path without links and the working
/// directory; `None` where the system reaches no directory (`nodir/..`, `in.fa/..`, `/etc/x`).
fn walked_folder(view: &RunView<'_>, d: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    if d.is_empty() || !fits(d) {
        return None;
    }
    let entry = |path: &[u8], cwd: &[u8]| view.entry(path, cwd);
    let cwd = working_directory(d);
    let mut walk = Walk::at(d, &cwd);
    for part in d.split(|byte| *byte == b'/') {
        walk.step(part);
        if walk.refusal.is_some() || !folder_present(walk.path(), &cwd, Some(&entry), false) {
            return None;
        }
    }
    if !folder_present(walk.path(), &cwd, Some(&entry), true) {
        return None;
    }
    let path = walk.path().to_vec();
    Some((path, cwd))
}

/// The receiver of `RunFiles::unkept`, whose run opens no file in its table.
struct Unkept;

impl FileReceiver for Unkept {
    fn receive(&self, _name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        Ok(())
    }
}

impl FileTable {
    /// The table of a run whose files go to `receiver`, without files yet.
    fn new(receiver: Arc<dyn FileReceiver>) -> Self {
        FileTable {
            receiver,
            files: Mutex::new(Vec::new()),
            clock: Arc::default(),
            ended: std::sync::atomic::AtomicBool::new(false),
            placed: Mutex::new(Vec::new()),
            placed_prefixes: Mutex::new(Vec::new()),
            unkept: false,
        }
    }

    /// An opening for `option` (`None`: a tool's output) of the run's file at the path `key`
    /// (`file_key`), named `name` where the run opens it: the file that the run opened before at
    /// that path, which a `Create` empties (`O_TRUNC`), or a new file, which the receiver takes as
    /// it is written or whole (`end`); `Replace` makes a new file of the path, whose old file is
    /// no file of the run any more (its openings write on, as to a removed file). A new or emptied
    /// file is named and labeled by this opening (`SharedFile::name`, `SharedFile::option`), whose
    /// bytes it then starts with; an `Append` keeps them. After `end`, the opening writes nowhere
    /// and fails.
    fn open(
        self: &Arc<Self>,
        name: &[u8],
        key: Vec<u8>,
        opening: Opening,
        option: Option<RunFileOption>,
    ) -> SharedOpening {
        let mut files = self.files.lock().unwrap_or_else(PoisonError::into_inner);
        let file = if self.ended.load(std::sync::atomic::Ordering::SeqCst) {
            Arc::new(Mutex::new(SharedFile::ended(name, option, &self.clock)))
        } else {
            match files.iter().position(|(path, _)| *path == key) {
                Some(at) => match opening {
                    Opening::Append => files[at].1.clone(),
                    Opening::Create => {
                        let file = files[at].1.clone();
                        let mut shared = file.lock().unwrap_or_else(PoisonError::into_inner);
                        // A receiver's stream takes every change of length (LOSAT Web's emits it).
                        let _ = shared.set_len(0);
                        shared.name = name.to_vec();
                        shared.option = option;
                        drop(shared);
                        file
                    }
                    Opening::Replace => {
                        // The path keeps its place in the run's order (`closed`).
                        let closed = files[at]
                            .1
                            .lock()
                            .unwrap_or_else(PoisonError::into_inner)
                            .closed;
                        let mut made = self.made(name, option);
                        made.closed = closed;
                        let file = Arc::new(Mutex::new(made));
                        files[at].1 = file.clone();
                        file
                    }
                },
                None => {
                    let file = Arc::new(Mutex::new(self.made(name, option)));
                    files.push((key, file.clone()));
                    file
                }
            }
        };
        SharedOpening {
            file,
            position: 0,
            opening,
            _table: self.clone(),
        }
    }

    /// A new file named `name` of `option`, which the receiver takes as it is written
    /// (`FileReceiver::open`) or whole (`end`).
    fn made(&self, name: &[u8], option: Option<RunFileOption>) -> SharedFile {
        SharedFile {
            length: 0,
            held: match self.receiver.open(name) {
                Some(stream) => Held::Stream(stream),
                None => Held::Memory(Vec::new()),
            },
            name: name.to_vec(),
            option,
            closed: None,
            clock: self.clock.clone(),
        }
    }

    /// The file of `-logfile` named `name` at the path `key`: an opening of the run's file that
    /// appends to it (`Opening::Append`), as NCBI's log handler writes (`RunFiles::log_target`,
    /// `OpenFiles::log_target`).
    fn log_file(self: &Arc<Self>, name: &[u8], key: Vec<u8>) -> DiagTarget {
        DiagTarget::stream(Box::new(self.open(
            name,
            key,
            Opening::Append,
            Some(RunFileOption::Logfile),
        )))
    }

    /// `RunFiles::end`: the files of the run's paths, whole to the receiver in the order in which
    /// the run first closed an opening of each path (those that it never closed after them, in
    /// the order it opened them), each under its name and option, and a receiver's streams ended
    /// in the order the run opened them (a later write through a still-open handle fails). Once.
    fn end(&self) -> io::Result<()> {
        if self.ended.swap(true, std::sync::atomic::Ordering::SeqCst) {
            return Ok(());
        }
        let files = std::mem::take(&mut *self.files.lock().unwrap_or_else(PoisonError::into_inner));
        let mut whole = Vec::new();
        let mut streams = Vec::new();
        for (opened, (_, file)) in files.iter().enumerate() {
            let mut file = file.lock().unwrap_or_else(PoisonError::into_inner);
            match std::mem::replace(&mut file.held, Held::Ended) {
                Held::Memory(bytes) => {
                    let place = (file.closed.unwrap_or(u64::MAX), opened);
                    whole.push((place, file.name.clone(), file.option, bytes));
                }
                Held::Stream(stream) => streams.push(stream),
                Held::Ended => {}
            }
        }
        whole.sort_by_key(|(place, ..)| *place);
        let mut result = Ok(());
        for (_, name, option, bytes) in whole {
            let received = match option {
                Some(option) => self.receiver.receive_run_file(option, &name, &bytes),
                None => self.receiver.receive(&name, &bytes),
            };
            if result.is_ok() {
                result = received;
            }
        }
        drop(streams);
        drop(files);
        result
    }
}

impl Drop for FileTable {
    /// A run whose files did not end (`RunFiles::end`) ends them when no one holds its table any
    /// more, neither the run (`RunFiles`, `OpenFiles`) nor an opening of its files (a search whose
    /// files no one keeps, as the other search of a run of two searches, whose strategy file outlives
    /// the `RunFiles` that made it): the receiver keeps every file it gets.
    fn drop(&mut self) {
        let _ = self.end();
    }
}

/// A file of a `Receiver`'s run (`FileTable`): its length, where its bytes go, its name and
/// option, and where the run first closed an opening of it. A receiver's stream ends when the
/// run's files end (`FileTable::end`), or when a replaced file's last opening drops
/// (`Opening::Replace`).
struct SharedFile {
    length: u64,
    held: Held,
    /// The command line's name of the file, of the opening that made it or last emptied it
    /// (`FileTable::open`).
    name: Vec<u8>,
    /// The option whose opening made the file or last emptied it, whose bytes the file starts
    /// with (`None`: a tool's output), by which the receiver labels it
    /// (`FileReceiver::receive_run_file`).
    option: Option<RunFileOption>,
    /// The run's first close of an opening of the file's path (`clock`), which orders the files
    /// that the receiver gets whole (`FileTable::end`): where the run handed each file over before
    /// line RG item F1w-r3 (a PSSM file when written, the strategy file at the run's end, the file
    /// of `-logfile` last). A file that replaces another keeps the path's (`Opening::Replace`).
    closed: Option<u64>,
    clock: Arc<std::sync::atomic::AtomicU64>,
}

/// Where the bytes of a `SharedFile` go.
enum Held {
    /// To the receiver as they are written (`FileReceiver::open`).
    Stream(Box<dyn FileStream>),
    /// Into memory, for the receiver when the run's files end (`FileTable::end`).
    Memory(Vec<u8>),
    /// Nowhere: the run's files have ended; a write fails.
    Ended,
}

impl SharedFile {
    /// A file of a run whose files have ended (`FileTable::open` after `end`).
    fn ended(
        name: &[u8],
        option: Option<RunFileOption>,
        clock: &Arc<std::sync::atomic::AtomicU64>,
    ) -> Self {
        SharedFile {
            length: 0,
            held: Held::Ended,
            name: name.to_vec(),
            option,
            closed: None,
            clock: clock.clone(),
        }
    }

    /// The error of a write to a file of a run whose files have ended: LOSAT's internal error.
    fn ended_error(&self) -> io::Error {
        io::Error::other(format!(
            "LOSAT's internal error: {} was written after the run's files ended",
            String::from_utf8_lossy(&self.name)
        ))
    }

    /// Writes `bytes` at `offset`, as the system writes them to the file.
    fn write_at(&mut self, offset: u64, bytes: &[u8]) -> io::Result<()> {
        let end = offset + bytes.len() as u64;
        match &mut self.held {
            Held::Stream(stream) => stream.write_at(offset, bytes)?,
            Held::Memory(kept) => {
                let (start, end) = (to_index(offset)?, to_index(end)?);
                if kept.len() < end {
                    kept.resize(end, 0);
                }
                kept[start..end].copy_from_slice(bytes);
            }
            Held::Ended => return Err(self.ended_error()),
        }
        self.length = self.length.max(end);
        Ok(())
    }

    /// Makes the file `length` bytes long (`FileStream::set_len`).
    fn set_len(&mut self, length: u64) -> io::Result<()> {
        match &mut self.held {
            Held::Stream(stream) => stream.set_len(length)?,
            Held::Memory(bytes) => bytes.resize(to_index(length)?, 0),
            Held::Ended => return Err(self.ended_error()),
        }
        self.length = length;
        Ok(())
    }
}

/// An offset of a file in memory, which fits the address space.
fn to_index(offset: u64) -> io::Result<usize> {
    usize::try_from(offset).map_err(|_| io::Error::from(io::ErrorKind::OutOfMemory))
}

/// An opening of a `Receiver`'s file by the run (`FileTable::open`), which writes as the system
/// writes through a descriptor of the file: at the end of the file for an `Opening::Append`, else
/// at its own position, which each write moves on. Its close (drop) is the run's close of the
/// descriptor (`SharedFile::closed`). It holds the run's table, whose files end when the run ends
/// them (`RunFiles::end`) or else when neither the run nor an opening holds the table any more.
pub(crate) struct SharedOpening {
    file: Arc<Mutex<SharedFile>>,
    position: u64,
    opening: Opening,
    /// The run's table, held so that its files end after this close (fields drop after `drop`'s
    /// body, which stamps the close).
    _table: Arc<FileTable>,
}

impl std::fmt::Debug for SharedOpening {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut debug = f.debug_struct("SharedOpening");
        match self.file.try_lock() {
            Ok(file) => {
                debug.field("name", &String::from_utf8_lossy(&file.name));
            }
            Err(std::sync::TryLockError::Poisoned(poisoned)) => {
                debug.field(
                    "name",
                    &String::from_utf8_lossy(&poisoned.into_inner().name),
                );
            }
            Err(std::sync::TryLockError::WouldBlock) => {
                debug.field("name", &"<locked>");
            }
        }
        debug
            .field("opening", &self.opening)
            .finish_non_exhaustive()
    }
}

impl Write for SharedOpening {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut file = self.file.lock().unwrap_or_else(PoisonError::into_inner);
        let at = match self.opening {
            Opening::Append => file.length,
            Opening::Create | Opening::Replace => self.position,
        };
        file.write_at(at, buf)?;
        self.position = at + buf.len() as u64;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for SharedOpening {
    fn drop(&mut self) {
        let mut file = self.file.lock().unwrap_or_else(PoisonError::into_inner);
        if file.closed.is_none() {
            file.closed = Some(file.clock.fetch_add(1, std::sync::atomic::Ordering::SeqCst));
        }
    }
}

/// Why the system's open of an output file name fails on the oracle platform (Linux), by its error
/// code (`OpenFailure::error`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OpenFailure {
    /// `ENOENT`: a folder of the name or the empty name is not there.
    NotFound,
    /// `EACCES`: a folder that the user cannot search, or a name that the user cannot make or
    /// write.
    PermissionDenied,
    /// `ENOTDIR`: a folder of the name is a file.
    NotADirectory,
    /// `EISDIR`: the name is a directory (`.`, `..`, a trailing `/`).
    IsADirectory,
    /// `ENAMETOOLONG`: a component of more than 255 bytes, or a path of 4096 or more.
    NameTooLong,
    /// `ELOOP`: more links than the system follows.
    TooManyLinks,
    /// `EPERM`: a namespace of the run's process (`/proc/self/ns/net`), which the system does not
    /// open for writing.
    NotPermitted,
    /// `ETXTBSY`: the binary of the run's process (`/proc/self/exe`), which runs.
    TextFileBusy,
}

impl OpenFailure {
    /// The error of the command line's open, as the native CLI prints it
    /// (`No such file or directory (os error 2)`): the one producer of these words for the
    /// run's output names.
    pub(crate) fn error(self) -> io::Error {
        crate::utils::os_error_text::oracle_error(match self {
            OpenFailure::NotFound => 2,
            OpenFailure::PermissionDenied => 13,
            OpenFailure::NotADirectory => 20,
            OpenFailure::IsADirectory => 21,
            OpenFailure::NameTooLong => 36,
            OpenFailure::TooManyLinks => 40,
            OpenFailure::NotPermitted => 1,
            OpenFailure::TextFileBusy => 26,
        })
    }
}

/// An output file that `OpenFiles::create` could not open: the command line's open fails.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Unopened;

/// What `OpenFiles::create` opened.
pub(crate) enum Created {
    /// A file, written by the tool.
    File(OpenedFile),
    /// The run's standard output (a `Receiver`'s `/dev/stdout`): the tool writes the file's bytes
    /// there, as the command line's file of that name does.
    Stdout,
    /// LOSAT's refusal of the name, the reason (a `Receiver`'s names that LOSAT Web does not write).
    Refused(String),
}

/// An output file that `OpenFiles::create` opened.
pub(crate) enum OpenedFile {
    /// A file of the file system (`RunFiles::Disk`).
    Disk(File),
    /// A `Receiver`'s file, through this opening of it.
    Shared(SharedOpening),
    /// A `Receiver`'s file whose writes are lost (the null device).
    Discard,
    /// A `Receiver`'s file whose writes fail for want of space (`/dev/full`).
    Full,
}

impl OpenedFile {
    /// NCBI's file buffer of the file (`NcbiStdio::of_file`); a `Receiver`'s file is no file of
    /// the process (`NcbiStdio::receiver`).
    pub(crate) fn stdio(&self) -> crate::cli::NcbiStdio {
        match self {
            OpenedFile::Disk(file) => crate::cli::NcbiStdio::of_file(file),
            _ => crate::cli::NcbiStdio::receiver(),
        }
    }
}

impl Write for OpenedFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OpenedFile::Disk(file) => file.write(buf),
            OpenedFile::Shared(file) => file.write(buf),
            OpenedFile::Discard => Ok(buf.len()),
            OpenedFile::Full => Err(io::Error::from(io::ErrorKind::StorageFull)),
        }
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            OpenedFile::Disk(file) => file.write_all(buf),
            // The system's `write_all` of no bytes makes no write, so `/dev/full` fails none (an
            // empty post, such as a configuration load that posts nothing).
            _ if buf.is_empty() => Ok(()),
            _ => self.write(buf).map(|_| ()),
        }
    }

    fn write_vectored(&mut self, bufs: &[io::IoSlice<'_>]) -> io::Result<usize> {
        match self {
            OpenedFile::Disk(file) => file.write_vectored(bufs),
            OpenedFile::Shared(file) => file.write_vectored(bufs),
            OpenedFile::Discard => Ok(bufs.iter().map(|b| b.len()).sum()),
            OpenedFile::Full => Err(io::Error::from(io::ErrorKind::StorageFull)),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            OpenedFile::Disk(file) => file.flush(),
            _ => Ok(()),
        }
    }
}

/// Where `path` (without links) sits relative to the working directory `cwd`: `Some((up, rest))`
/// when `path` is in `WORKING_TREE` (`up` directories above `cwd`, then `rest` without a leading
/// `/`), else `None`.
fn in_working_tree<'a>(path: &'a [u8], cwd: &[u8]) -> Option<(usize, &'a [u8])> {
    let depth = cwd.len() / WORKING_TREE.len();
    let (mut rest, mut inside) = (path, 0);
    while inside < depth {
        match rest.strip_prefix(WORKING_TREE) {
            Some(after) if after.first().is_none_or(|byte| *byte == b'/') => {
                rest = after;
                inside += 1;
            }
            _ => break,
        }
    }
    (inside > 0).then(|| (depth - inside, rest.strip_prefix(b"/").unwrap_or(rest)))
}

/// The path of a file of a run's working directory `cwd` (`working_directory`), without links,
/// as one name of the run's files (`OpenFiles`): every name that the system opens at that path
/// gives it (`x`, `./x`, `sub/../x`, `/proc/self/cwd/x`). A path in the working directory's tree
/// (`WORKING_TREE`) is told by its place from the working directory (how many directories above
/// it, then the rest), as each name has a working directory of its own depth; any other path is
/// itself.
fn file_key(path: &[u8], cwd: &[u8]) -> Vec<u8> {
    match in_working_tree(path, cwd) {
        Some((up, rest)) => {
            let mut key = format!("\0{up}").into_bytes();
            if !rest.is_empty() {
                key.push(b'/');
                key.extend_from_slice(rest);
            }
            key
        }
        None => path.to_vec(),
    }
}

/// The file's name that the host gets (`log_name`, `output_name`): for a file in the working
/// directory's tree (`in_working_tree`), its path relative to the run's directory (`run.log`,
/// `logs/run.log`, `logs`, `../x.log`); for a file outside it, `opened`: for `-logfile` the path
/// that NCBI opens, which NCBI normalizes lexically (`/tmp/run.log`, `/var/lock/run.log`,
/// `/var/run/../tmp/run.log` as `/var/tmp/run.log`), and for a file that the system opens as
/// typed, the name read lexically where it walks to the file, else the file's path
/// (`output_name`: `/var/lock/s.asn`, `/var/run/../tmp/s.asn` as `/tmp/s.asn`).
fn host_file_name(path: &[u8], opened: &[u8], cwd: &[u8]) -> Vec<u8> {
    match in_working_tree(path, cwd) {
        Some((up, rest)) => {
            let mut relative = b"../".repeat(up);
            relative.extend_from_slice(rest);
            relative
        }
        None => opened.to_vec(),
    }
}

/// The PSSM file `number` of `-save_each_pssm`, whose name is `base` (`CAutoOutputFileReset`:
/// `F.1`, `F.2`, ...).
pub(crate) fn numbered_pssm_path(base: &Path, number: u32) -> PathBuf {
    let mut name = base.as_os_str().to_os_string();
    name.push(format!(".{number}"));
    PathBuf::from(name)
}

/// The run's files in which a name whose opened path is `file` makes it a new file, if any run's
/// files do (`RunFiles::output_host_name`, `RunFiles::log_host_name`): every other path that the
/// name looks up is a folder of them, and `file` is none (a registered file makes its folders
/// present outside the working directory too, `run_entry`, as `/data` of `/data/q.fa`). Such a
/// lookup only makes folders present, and a folder that the walk passes is never the opened path.
fn made_file(file: Option<Vec<u8>>) -> impl Fn(&[u8], &[u8]) -> Option<Entry> {
    move |path, _| (Some(path) != file.as_deref()).then_some(Entry::Directory)
}

/// The relative path of `path` strictly inside the working directory `cwd`.
fn inside_cwd<'a>(path: &'a [u8], cwd: &[u8]) -> Option<&'a [u8]> {
    path.strip_prefix(cwd)?.strip_prefix(b"/")
}

/// The working directory in which a name is read (`WORKING_TREE`): deeper than the name's `..`
/// reach, so that no name climbs out of it.
fn working_directory(name: &[u8]) -> Vec<u8> {
    let climbs = name
        .split(|byte| *byte == b'/')
        .filter(|part| *part == b"..")
        .count();
    WORKING_TREE.repeat(climbs + 1)
}

/// The path of the file that the output name `name` opens (`file_key`), where `output_name` gives
/// a file; `None` where the system refuses the name. A name that a run reads (`-query`, compared
/// with the strategy file's in `RunFiles::strategy_target`) is at the same path.
fn output_key(name: &[u8]) -> Option<Vec<u8>> {
    let cwd = working_directory(name);
    Walk::resolve(name, &cwd).map(|path| file_key(&path, &cwd))
}

/// The path of the file that the `-logfile` name `name` opens (`file_key`), where `log_name` gives
/// a file: the path that NCBI opens (`log_file_name`); `None` where the system refuses it.
fn log_key(name: &[u8]) -> Option<Vec<u8>> {
    let (cwd, file) = log_file(name);
    Walk::resolve(&file.path, &cwd).map(|path| file_key(&path, &cwd))
}

/// The path relative to the run's working directory of the file whose path is `key` (`file_key`),
/// where that file is in the working directory (`file_key`'s `up` 0: `run.log`, `logs/run.log`);
/// `None` for a file elsewhere (`../x.log`, `/tmp/run.log`) and for the directory itself.
fn run_directory_path(key: &[u8]) -> Option<Vec<u8>> {
    key.strip_prefix(b"\x000/")
        .filter(|rest| !rest.is_empty())
        .map(<[u8]>::to_vec)
}

/// Opens the file `path` of the run's working directory (`run_directory_path`) through the file
/// system, which is the run's working directory, to append to it, made where it is missing, as
/// NCBI opens the file of `-logfile` (`ncbi_environment::diag_target`) and makeblastdb its log
/// (`AsOutputFile` with `fAppend`); `None` where the system does not open it.
fn append_in_run_directory(path: &[u8]) -> Option<File> {
    std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(crate::utils::os_bytes::path_of_bytes(path))
        .ok()
}

/// The working directory of the `-logfile` name `name` (`working_directory`) and the paths that
/// NCBI reads from it there (`log_file_name`, Unix).
fn log_file(name: &[u8]) -> (Vec<u8>, crate::blastinput::ncbi_environment::LogFileName) {
    let cwd = working_directory(crate::ncbi_str::truncate_spaces(name));
    let file = crate::blastinput::ncbi_environment::log_file_name(
        crate::blastinput::ncbi_environment::PathRules::Unix,
        name,
        Some(&cwd),
    )
    .expect("NCBI's Unix reading reads every name");
    (cwd, file)
}

/// What an entry of the run's working directory is (`log_name`, `output_name`): LOSAT Web's host
/// gives the engine the files of the run's directory, whose folders are those that hold them
/// (docs/web/abi_v2.md §3), and for a search also the host's registered input names
/// (`FileReceiver::registered_files`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Entry {
    Directory,
    File,
    Missing,
}

/// Whether `path` (resolved without links) is a directory that the model knows can never be a
/// regular file of a run (`run_entries`): `cwd` or its ancestors (`in_working_tree` with empty
/// `rest`), `/`, or a system directory (`ROOT_DIRECTORIES`, `USER_DIRECTORIES`, `NO_FREE_SPACE`,
/// `holds_known_file`).
fn is_known_directory(path: &[u8], cwd: &[u8]) -> bool {
    path == b"/"
        || in_working_tree(path, cwd).is_some_and(|(_, rest)| rest.is_empty())
        || ROOT_DIRECTORIES.contains(&path)
        || USER_DIRECTORIES.contains(&path)
        || NO_FREE_SPACE.contains(&path)
        || holds_known_file(path)
}

/// The keys (`file_key`) of `raw_names`, inside or outside the working directory, resolved with
/// `Walk` in each name's own `working_directory` so that `./q.fa`, `in/../q.fa`, and
/// `/proc/self/cwd/q.fa` share one key (`\00/q.fa`), `../q.fa` carries its climb depth
/// (`\01/q.fa`), and `/tmp/q.fa` or `/data/q.fa` keeps its resolved path. Non-file directory
/// names (`.`, `..`, `/`, `/tmp`, trailing `/`) are skipped.
fn path_keys(raw_names: &[Vec<u8>]) -> Vec<Vec<u8>> {
    let mut files = Vec::new();
    for raw in raw_names {
        if raw.is_empty() || raw.ends_with(b"/") || !fits(raw) {
            continue;
        }
        let cwd = working_directory(raw);
        if let Some(path) = Walk::resolve(raw, &cwd) {
            if !is_known_directory(&path, &cwd) {
                files.push(file_key(&path, &cwd));
            }
        }
    }
    files
}

/// The keys (`file_key`) of `receiver`'s registered files (`path_keys`, `run_entry`).
fn run_entries(receiver: &dyn FileReceiver) -> Vec<Vec<u8>> {
    path_keys(receiver.registered_files())
}

/// The one view of a `Receiver`'s run files through which the run reads a name that it writes
/// (line WQA D19; line RG item F1w-r2): `-logfile` (`received_log_target`), a tool's output
/// (`receiver_output_name`) and the search strategy file (`RunFiles::strategy_target`). It holds
/// the keys of the run's registered files (`run_entries`), looked up with the run's directory
/// (`run_entry`), and the names of the files that the run reads, which a new file of the name may
/// not be (`read`: `FileReceiver::read_files`, or `FileReceiver::output_read_files` for a tool's
/// output; keyed by `path_keys` where a name makes a new file).
#[derive(Default)]
struct RunView<'a> {
    registered: Vec<Vec<u8>>,
    read: &'a [Vec<u8>],
}

impl<'a> RunView<'a> {
    /// The view of `receiver`'s files, `read` being the names of the files that its run reads.
    fn new(receiver: &dyn FileReceiver, read: &'a [Vec<u8>]) -> Self {
        RunView {
            registered: run_entries(receiver),
            read,
        }
    }

    /// What the run's files hold at `path` in the working directory `cwd` (`run_entry`).
    fn entry(&self, path: &[u8], cwd: &[u8]) -> Option<Entry> {
        run_entry(&self.registered, path, cwd)
    }

    /// The output file name `name` in the run's files (`output_name`).
    fn output_name(&self, name: &[u8]) -> OutputName {
        self.output_name_with_limit(name, name)
    }

    fn output_name_with_limit(&self, name: &[u8], limit_name: &[u8]) -> OutputName {
        output_name_with_limit(name, limit_name, &|path: &[u8], cwd: &[u8]| {
            self.entry(path, cwd)
        })
    }

    /// The `-logfile` name `name` in the run's files (`log_name`).
    fn log_name(&self, name: &[u8]) -> LogName {
        log_name(name, Some(&|path: &[u8], cwd: &[u8]| self.entry(path, cwd)))
    }

    /// Whether the run reads the file of the path `key` (`file_key`), present or missing.
    fn reads(&self, key: &[u8]) -> bool {
        path_keys(self.read)
            .iter()
            .any(|read| read.as_slice() == key)
    }
}

/// What the run's files hold at `path` (resolved without links) in working directory `cwd`:
/// `Some(Entry::File)` when a registered file's `file_key` equals `key`,
/// `Some(Entry::Directory)` when a registered file sits below `key`, else
/// `Some(run_directory_entry(rel))` when `path` is strictly inside `cwd`, else `None` (outside
/// `cwd` and not named by a registered file, where the caller keeps the model's `directory_at`
/// and `opens` rules).
fn run_entry(registered: &[Vec<u8>], path: &[u8], cwd: &[u8]) -> Option<Entry> {
    let key = file_key(path, cwd);
    if registered
        .iter()
        .any(|file| file.as_slice() == key.as_slice())
    {
        return Some(Entry::File);
    }
    if registered
        .iter()
        .any(|file| file.len() > key.len() && within(file, &key))
    {
        return Some(Entry::Directory);
    }
    inside_cwd(path, cwd).map(run_directory_entry)
}

/// Whether `path` (resolved without links) lives in a virtual kernel file system or device tree
/// rather than a regular file directory: procfs, sysfs, or `/dev` outside `/dev/shm`.
fn is_virtual_or_device(path: &[u8]) -> bool {
    within(path, b"/proc")
        || within(path, b"/sys")
        || (within(path, b"/dev") && !within(path, b"/dev/shm"))
}

/// Lookup of an entry of the run's files (`run_entry`) at a resolved path in `cwd`.
type EntryLookup<'a> = &'a dyn Fn(&[u8], &[u8]) -> Option<Entry>;

/// Whether `path` (resolved without links) in working directory `cwd` is a usable folder
/// (`walks_to_directory`, `log_name`, `output_name`): an entry of the run's files must be
/// `Entry::Directory` (which also makes a registered file's ancestor outside `cwd` present even
/// where `directory_at` returns `Directory::None`, such as `/data` for `/data/q.fa`), else the
/// model's `directory_at` must be `Directory::Known` when `final_dir` is true or not
/// `Directory::None` for an intermediate step.
fn folder_present(
    path: &[u8],
    cwd: &[u8],
    entry: Option<EntryLookup<'_>>,
    final_dir: bool,
) -> bool {
    folder_failure(path, cwd, entry, final_dir).is_none()
}

/// Why `folder_present` is false, as the system's open of a name in that folder fails: a file
/// where a folder is wanted (`ENOTDIR`, also a file that the model knows outside the run's
/// directory, `/dev/null`), a folder that is not there (`ENOENT`), and a folder of root's that the
/// model does not list as one where the user makes files (`EACCES`: the model cannot tell a
/// folder of root's there that is not there from one that is, and takes the one that a name in it
/// would be refused in). `None` where the folder is present.
fn folder_failure(
    path: &[u8],
    cwd: &[u8],
    entry: Option<EntryLookup<'_>>,
    final_dir: bool,
) -> Option<OpenFailure> {
    match entry.and_then(|entry| entry(path, cwd)) {
        Some(Entry::Directory) => None,
        Some(Entry::File) => Some(OpenFailure::NotADirectory),
        Some(Entry::Missing) => Some(OpenFailure::NotFound),
        None => match directory_at(path) {
            Directory::Known => None,
            Directory::Unknown if final_dir => Some(OpenFailure::PermissionDenied),
            Directory::Unknown => None,
            Directory::None if is_known_file(path) => Some(OpenFailure::NotADirectory),
            Directory::None => Some(OpenFailure::NotFound),
        },
    }
}

/// The entry of the run's working directory at `path`, a path relative to it without links, `.`
/// and `..`: the file system's, whose current directory is the run's (LOSAT Web: the host's preopen
/// `/work`, `web/adapter/src/run.rs`).
fn run_directory_entry(path: &[u8]) -> Entry {
    let Ok(path) = std::str::from_utf8(path) else {
        return Entry::Missing;
    };
    match std::fs::metadata(path) {
        Ok(metadata) if metadata.is_dir() => Entry::Directory,
        Ok(_) => Entry::File,
        Err(_) => Entry::Missing,
    }
}

/// What an output file name gives for a `Receiver` (`output_name`).
#[derive(Debug, PartialEq, Eq)]
enum OutputName {
    /// The system does not open it: the command line's open fails, for this reason.
    Unopened(OpenFailure),
    /// A file made at this host name (`host_file_name`) and file-table key (`file_key`).
    File { name: Vec<u8>, key: Vec<u8> },
    /// The process's standard output.
    Stdout,
    /// The process's standard error (`/dev/stderr`, `/dev/fd/2`, `/proc/self/fd/2`), whose writes
    /// are among the run's messages: LOSAT Web reproduces only a log written there a line at a
    /// time (`OpenFiles::log_output`) and refuses an output (`OpenFiles::create`).
    StandardError,
    /// Writes that are lost: the null device and the devices that take writes, and the standard
    /// input, the null device in LOSAT Web's run.
    Discard,
    /// Writes that fail: `/dev/full`.
    Full,
    /// Another device or a file of procfs, whose writes LOSAT Web does not reproduce (they change
    /// the process, or no one reads them).
    Special,
    /// A file of the run's working directory, which the command line empties: its host name and
    /// file-table key, as `File`'s.
    Existing { name: Vec<u8>, key: Vec<u8> },
}

/// The devices of `LOST_DEVICES` whose writes a user's system takes and loses (`output_name`,
/// `RunFiles::strategy_target`): the null device, `/dev/zero` and the random devices. `/dev/full`
/// fails them; `/dev/ptmx`, `/dev/fuse` and `/dev/net/tun` give writes to no reader or fail them
/// each in its own way.
const DISCARDING_DEVICES: [&[u8]; 4] =
    [b"/dev/null", b"/dev/zero", b"/dev/random", b"/dev/urandom"];

/// What the output file name `name` gives on the command line on Linux (No NCBI counterpart: the
/// system's open of a stream of that name, `CNcbiOfstream`, which writes to the name as typed, with
/// no reading of NCBI's own; LOSAT Web has no file system; line NP WW3a, 2026-11-22), on the model
/// of `log_name` (the model's host and its user, `USER_DIRECTORIES`, the links of `LINKS`, at most
/// `MAX_LINKS`, the directories that the user cannot search and the files that the system opens to
/// a user, `opens`), in a working directory that is the run's: `entry` tells what the run's
/// directory holds at a path inside it. Each folder of the name is walked as the system walks it
/// (`Walk`): a folder inside the working directory must be one of the run's directory (`nodir/c`,
/// `in.fa/c` do not open), one outside it a directory that the model knows (`directory_at`: a
/// directory of root's that the model does not list, passed on the way back out, as `log_name`
/// takes it); a name of `.`, `..` or with a final `/`, and a directory that the walk passed, the
/// working directory or one of their ancestors, are directories, which do not open for writing;
/// a name in a directory of root's does not open (`opens`), and in procfs a name that procfs does
/// not have is not found (`procfs_entry`); each such name gives the reason of the system's open
/// (`OpenFailure`). The opened file is then the standard
/// output (`/dev/stdout`, `/dev/fd/1`, `/proc/self/fd/1`), the standard input (the null device of
/// the run: writes lost), the standard error (`StandardError`: `/dev/stderr`, `/dev/fd/2`,
/// `/proc/self/fd/2`), a file of procfs or a device of `LOST_DEVICES`
/// (`Special`, but the null device, `/dev/zero` and the random devices, whose writes are lost, and
/// `/dev/full`, whose writes fail), a queue of `/dev/mqueue` (`Special`), a file of the run's
/// directory (`Existing`; a folder of it does not open), or a file of that name in the working
/// directory, in a home or in a directory where every user makes files (`File`), named as the
/// command line's file (`host_file_name`: outside the working directory, the name read lexically
/// where it walks to the file, else the file's path, as a `..` after a link steps back from the
/// link's target: `/var/run/../tmp/s.asn` is `/tmp/s.asn`).
fn output_name(name: &[u8], entry: EntryLookup<'_>) -> OutputName {
    output_name_with_limit(name, name, entry)
}

fn output_name_with_limit(name: &[u8], limit_name: &[u8], entry: EntryLookup<'_>) -> OutputName {
    if name.is_empty() {
        return OutputName::Unopened(OpenFailure::NotFound);
    }
    // The system takes no path of `PATH_MAX` bytes or more; a component longer than `NAME_MAX`
    // fails only where a file system looks it up (`Walk::step`).
    if limit_name.len() >= PATH_MAX {
        return OutputName::Unopened(OpenFailure::NameTooLong);
    }
    let cwd = working_directory(name);
    let (mut folders, last) = match name.iter().rposition(|byte| *byte == b'/') {
        Some(at) => (&name[..at], &name[at + 1..]),
        None => (&name[..0], name),
    };
    if last.is_empty() {
        // A final `/` makes the name's last component a directory whether it is there or not (the
        // system's create of `sub/` is `EISDIR`): only the folders before it are walked.
        let trimmed = folders.len()
            - folders
                .iter()
                .rev()
                .take_while(|byte| **byte == b'/')
                .count();
        folders = &folders[..trimmed];
        folders = &folders[..folders.iter().rposition(|byte| *byte == b'/').unwrap_or(0)];
    }
    // A folder of procfs gives the reason of procfs's lookups (`procfs_folder_failure`: a file on
    // the way is no folder, also before a `..`, `/proc/mounts/../x`). Whether a name of `log_name`
    // walks through a folder stays `folder_present`'s: the model carries no list of the system's
    // directories for that (line WQA DECISIONS 39, Q-D11 = B, the Owner's choice of 2026-11-21).
    let folder_refusal = |path: &[u8], final_dir: bool| {
        if within(path, b"/proc") {
            procfs_folder_failure(path)
        } else {
            folder_failure(path, &cwd, Some(entry), final_dir)
        }
    };
    let mut directories: Vec<Vec<u8>> = vec![cwd.clone()];
    let mut walk = Walk::at(name, &cwd);
    for part in folders.split(|byte| *byte == b'/') {
        walk.step(part);
        if let Some(failure) = walk.refusal.or_else(|| folder_refusal(walk.path(), false)) {
            return OutputName::Unopened(failure);
        }
        if directories.last().map(Vec::as_slice) != Some(walk.path()) {
            directories.push(walk.path().to_vec());
        }
    }
    if let Some(failure) = folder_refusal(walk.path(), true) {
        return OutputName::Unopened(failure);
    }
    // The system looks the last component up in that folder whatever it is (`x`, `.`, `..`, or a
    // name before a final `/`): a folder that the user cannot search refuses it first (`/root/x/`).
    if !searchable(walk.path()) {
        return OutputName::Unopened(OpenFailure::PermissionDenied);
    }
    if matches!(last, b"" | b"." | b"..") {
        return OutputName::Unopened(OpenFailure::IsADirectory);
    }
    walk.step(last);
    if let Some(failure) = walk.refusal {
        return OutputName::Unopened(failure);
    }
    let path = walk.path().to_vec();
    if directories.iter().any(|directory| within(directory, &path)) {
        return OutputName::Unopened(OpenFailure::IsADirectory);
    }
    let stream = |descriptor: &[u8]| {
        [SELF, THREAD]
            .iter()
            .any(|of| path.strip_prefix(*of) == Some(descriptor))
    };
    if stream(b"/fd/1".as_slice()) {
        return OutputName::Stdout;
    }
    if stream(b"/fd/0".as_slice()) {
        return OutputName::Discard;
    }
    if stream(b"/fd/2".as_slice()) {
        return OutputName::StandardError;
    }
    if within(&path, b"/proc") {
        // Procfs makes no file: a name that it does not have fails at its lookup (`ENOENT`), before
        // the system checks the create; a file that the user does not write is `EACCES`.
        return match procfs_entry(&path) {
            ProcEntry::Writable => OutputName::Special,
            ProcEntry::Directory => OutputName::Unopened(OpenFailure::IsADirectory),
            ProcEntry::File | ProcEntry::Uncreated => {
                OutputName::Unopened(OpenFailure::PermissionDenied)
            }
            ProcEntry::Namespace => OutputName::Unopened(OpenFailure::NotPermitted),
            ProcEntry::Running => OutputName::Unopened(OpenFailure::TextFileBusy),
            ProcEntry::Missing => OutputName::Unopened(OpenFailure::NotFound),
        };
    }
    if path == b"/dev/full" {
        return OutputName::Full;
    }
    if DISCARDING_DEVICES.contains(&path.as_slice()) {
        return OutputName::Discard;
    }
    if LOST_DEVICES.contains(&path.as_slice()) {
        return OutputName::Special;
    }
    let found = entry(&path, &cwd);
    if found == Some(Entry::Directory) {
        return OutputName::Unopened(OpenFailure::IsADirectory);
    }
    let existing = found == Some(Entry::File) && !is_virtual_or_device(&path);
    if !existing && !opens(&path) {
        // A name that no user makes is a directory that the model knows (`/tmp`, `/etc`: a
        // directory is not opened for writing) or a name in root's (`/etc/passwd`, `/home/x.asn`:
        // a home that the model takes as present for the names in it is not known to be there).
        return OutputName::Unopened(if is_known_directory(&path, &cwd) {
            OpenFailure::IsADirectory
        } else {
            OpenFailure::PermissionDenied
        });
    }
    if path.starts_with(b"/dev/mqueue/") {
        return OutputName::Special;
    }
    // The name as typed, read lexically, names the file where it walks to it (`/var/lock/s.asn`);
    // where a `..` follows a link, the system steps back from the link's target, so the file is
    // its path (`/var/run/../tmp/s.asn` makes `/tmp/s.asn`, not `/var/tmp/s.asn`).
    let typed = crate::blastinput::ncbi_environment::PathRules::Unix
        .normalize(name, None)
        .expect("a path normalized without links has no link limit");
    let opened = match Walk::resolve(&typed, &cwd) {
        Some(file) if file == path => typed,
        _ => path.clone(),
    };
    let name = host_file_name(&path, &opened, &cwd);
    let key = file_key(&path, &cwd);
    if existing {
        OutputName::Existing { name, key }
    } else {
        OutputName::File { name, key }
    }
}

/// What a `-logfile` name that is not one of NCBI's special names gives, for a `Receiver`
/// (`RunFiles::log_target`, `OpenFiles::log_target`).
#[derive(Debug, PartialEq, Eq)]
enum LogName {
    /// A name that NCBI cannot open (a directory, a missing folder or a file as a folder inside
    /// the working directory, or a path a user cannot open): the messages stay on `cerr`.
    Unopened,
    /// The process's standard error, opened as a file.
    StandardError,
    /// The process's standard output (`/dev/stdout`, where the free-space check does not give
    /// `Nowhere`): in a tool's run, stream 11; in a search's run, a stream 8 file named
    /// `/dev/stdout`.
    Stdout,
    /// No message: the null device written otherwise than NCBI's special `/dev/null`, or a file
    /// system that reports no free space.
    Nowhere,
    /// A device of `FAILING_DEVICES`, whose writes fail, as on the command line (no file of the
    /// run: `OpenedFile::Full`, which an output of `/dev/full` opens too, `OpenFiles::create`).
    Failing,
    /// A file of the run's working directory (refused by LOSAT Web).
    Existing,
    /// A new file made at this host name (`host_file_name`) and file-table key (`file_key`).
    File { name: Vec<u8>, key: Vec<u8> },
}

/// The working directory's tree on LOSAT Web's Linux (`log_name`): the working directory is a
/// chain of `"\0"` components in it (`/\0/\0/...`), deeper than a name's `..` reach, so that no
/// name climbs out of it, as a user's command line runs in a directory of the user's own
/// (`~/work`). A command line's words have no NUL byte, so no name gives another path in it.
const WORKING_TREE: &[u8] = b"/\0";

/// The model's host, whose system LOSAT Web's `-logfile` names are read on (`log_name`), and the
/// reference of every measured list here: Ubuntu 24.04.3, kernel 5.15 (WSL2), and its first user
/// (uid 1000, in that user's groups), not root (line WQA's D11 round 7, 2026-11-21: one host and
/// one user, Owner-delegated).
///
/// The directories where the model's user makes files, besides the working directory's tree and a
/// home (`user_makes`): those that the user writes on the model's host, measured as the user
/// (`find -type d -writable`, line WQA's D11 round 7): where every user makes files (mode 1777,
/// `/var/crash` 3777: `/tmp`, `/var/tmp`, `/dev/shm` and `/run/shm`, `/run/lock`, also as
/// `/var/lock`, `/var/crash`, WSL's `/mnt/wsl` and `/mnt/wslg`), the user's own `/run/user/1000`,
/// and WSL's drives of Windows (`/mnt/c`, `/mnt/d`, mode 0777). `/dev/mqueue` (1777 too) holds
/// message queues only (`opens`).
const USER_DIRECTORIES: [&[u8]; 11] = [
    b"/tmp",
    b"/var/tmp",
    b"/dev/shm",
    b"/run/shm",
    b"/run/lock",
    b"/var/crash",
    b"/run/user/1000",
    b"/mnt/wsl",
    b"/mnt/wslg",
    b"/mnt/c",
    b"/mnt/d",
];

/// The folder of the users' homes: a user makes entries in `/home/<user>` (`user_makes`; V-ABI's
/// `userMakes` in web/adapter/tests/v_abi.js reads this line).
const HOMES: &[u8] = b"/home/";

/// Whether the user of LOSAT Web's Linux makes entries in `directory`, a path without links: in
/// the working directory's tree (`WORKING_TREE`), in a user's home (`/home/<user>`, which LOSAT
/// Web takes as the user's own, not knowing the user's name) and in `USER_DIRECTORIES`, each with
/// the directories that the user makes in it. Every other directory is root's, as only root makes
/// entries in `/` (line WQA's D11 round 4, 2026-11-20, Owner-delegated: one rule of owners in
/// place of lists of root's directories): `/`, `/data`, `/home`, `/etc`, `/var/log`.
fn user_makes(directory: &[u8]) -> bool {
    within(directory, WORKING_TREE)
        || directory
            .strip_prefix(HOMES)
            .is_some_and(|user| !user.is_empty())
        || USER_DIRECTORIES
            .iter()
            .any(|place| within(directory, place))
}

/// The directories at the root of LOSAT Web's Linux (`directory_at`): the model's host's (`ls /`,
/// line WQA's D11 round 7), an Ubuntu of merged `/usr` (`/bin`, `/lib`, `/lib32`, `/lib64` and
/// `/sbin` are links, `LINKS`) with its marks `*.usr-is-merged`, Snap's `/snap` and the file
/// system's `/lost+found`. WSL's `/init` is a file; another name at the root is not there
/// (`/data`).
const ROOT_DIRECTORIES: [&[u8]; 20] = [
    b"/bin.usr-is-merged",
    b"/boot",
    b"/dev",
    b"/etc",
    b"/home",
    b"/lib.usr-is-merged",
    b"/lost+found",
    b"/media",
    b"/mnt",
    b"/opt",
    b"/proc",
    b"/root",
    b"/run",
    b"/sbin.usr-is-merged",
    b"/snap",
    b"/srv",
    b"/sys",
    b"/tmp",
    b"/usr",
    b"/var",
];

/// LOSAT Web's process in procfs: `/proc/self` is a link to it (`LINKS`), as to a process id, here
/// a NUL byte, which no name gives (`WORKING_TREE`).
const SELF: &[u8] = b"/proc/\0";

/// LOSAT Web's thread in procfs: `/proc/thread-self` is a link to it (`LINKS`), a task of `SELF`
/// whose id is a NUL byte.
const THREAD: &[u8] = b"/proc/\0/task/\0";

/// The links of LOSAT Web's Linux and their targets (`Walk`), besides `cwd` of `SELF` and of
/// `THREAD`, the working directory, and procfs's links to its own entries (`procfs_link`:
/// `/proc/net`, `/proc/mounts`): merged `/usr`'s, the Filesystem Hierarchy Standard's
/// `/var/lock` and `/var/run`, the standard streams' (`/dev/fd`, `/dev/stdin`, `/dev/stdout`,
/// `/dev/stderr`) and procfs's to the run's process and thread (`/proc/self`,
/// `/proc/thread-self` and their `root`).
const LINKS: [(&[u8], &[u8]); 15] = [
    (b"/bin", b"/usr/bin"),
    (b"/lib", b"/usr/lib"),
    (b"/lib32", b"/usr/lib32"),
    (b"/lib64", b"/usr/lib64"),
    (b"/sbin", b"/usr/sbin"),
    (b"/var/lock", b"/run/lock"),
    (b"/var/run", b"/run"),
    (b"/dev/fd", b"/proc/self/fd"),
    (b"/dev/stdin", b"/proc/self/fd/0"),
    (b"/dev/stdout", b"/proc/self/fd/1"),
    (b"/dev/stderr", b"/proc/self/fd/2"),
    (b"/proc/self", SELF),
    (b"/proc/thread-self", THREAD),
    (b"/proc/\0/root", b"/"),
    (b"/proc/\0/task/\0/root", b"/"),
];

/// The links that the system follows in one lookup (`Walk`), each link of the path and of the
/// links' targets: a name through 40 writes its file on the model's host's command line, and one
/// through 41 does not (`ELOOP`; observed in line WQA's D11 review r6, 2026-11-21:
/// `/var/lock/../..` 40 and 41 times, `/proc/self/root`, two links, 20 and 21 times).
const MAX_LINKS: usize = 40;

/// The directories of LOSAT Web's Linux in which its user looks up no name (`searchable`): those
/// that the model's user cannot search on the model's host, measured as that user at every depth
/// but in the user's places and other processes (`find / -type d ! -executable`, line WQA's D11
/// round 7, 2026-11-21). Some are the host's state then: Snap's FUSE connections and the
/// directories of systemd's units in `/run/systemd/propagate`.
const CLOSED_DIRECTORIES: [&[u8]; 39] = [
    b"/etc/credstore",
    b"/etc/credstore.encrypted",
    b"/etc/polkit-1/rules.d",
    b"/etc/ssl/private",
    b"/lost+found",
    b"/proc/tty/driver",
    b"/root",
    b"/run/docker",
    b"/run/systemd/inaccessible/dir",
    b"/run/systemd/propagate/systemd-logind.service",
    b"/run/systemd/propagate/systemd-resolved.service",
    b"/run/systemd/propagate/systemd-timesyncd.service",
    b"/run/systemd/propagate/systemd-udevd.service",
    b"/sys/fs/fuse/connections/86",
    b"/sys/fs/fuse/connections/87",
    b"/sys/fs/fuse/connections/88",
    b"/sys/fs/fuse/connections/89",
    b"/sys/fs/fuse/connections/90",
    b"/sys/fs/fuse/connections/91",
    b"/sys/fs/fuse/connections/92",
    b"/sys/fs/fuse/connections/93",
    b"/sys/fs/fuse/connections/94",
    b"/sys/fs/fuse/connections/95",
    b"/sys/kernel/debug",
    b"/sys/kernel/tracing",
    b"/var/cache/apt/archives/partial",
    b"/var/cache/ldconfig",
    b"/var/cache/private",
    b"/var/lib/apt/lists/partial",
    b"/var/lib/docker",
    b"/var/lib/polkit-1",
    b"/var/lib/private",
    b"/var/lib/snapd/cache",
    b"/var/lib/snapd/cookie",
    b"/var/lib/ubuntu-advantage/apt-esm/var/lib/apt/lists/partial",
    b"/var/lib/update-notifier/package-data-downloads/partial",
    b"/var/log/private",
    b"/var/spool/cron/crontabs",
    b"/var/spool/rsyslog",
];

/// The entries of another process (`INIT` and its thread `/proc/1/task/1`) in which the model's
/// user looks up no name (`searchable`): its descriptors (`fd`, `fdinfo`, `map_files`) and its
/// links to its executable and its working and root directories (`exe`, `cwd`, `root`), which only
/// the process's user may follow. LOSAT Web's own process is `SELF`; `INIT` is root's (measured as
/// the user on the model's host: `stat` of `<entry>/.` is refused there, and allowed in `ns`,
/// `attr` and `net`; line WQA's D11 round 7, 2026-11-21). Linux 6.8 refuses `fdinfo` too, which
/// 5.15 searched: where the measured kernels differ, the model's Linux is the newer (line WQA
/// DECISIONS 68, 2026-11-29).
const CLOSED_PROCESS_ENTRIES: [&[u8]; 6] =
    [b"cwd", b"exe", b"fd", b"fdinfo", b"map_files", b"root"];

/// Whether a user looks up names in `directory`, a path without links (`Walk`): not in
/// `CLOSED_DIRECTORIES` nor in another process's `CLOSED_PROCESS_ENTRIES` or links to its
/// namespaces, where the system refuses (`EACCES`), whatever the name (`.` and `..` too).
fn searchable(directory: &[u8]) -> bool {
    let init = |part: &[u8]| part == INIT;
    let closed_entry = directory.strip_prefix(b"/proc/").is_some_and(|entry| {
        match entry
            .split(|byte| *byte == b'/')
            .collect::<Vec<_>>()
            .as_slice()
        {
            [pid, closed] => init(pid) && CLOSED_PROCESS_ENTRIES.contains(closed),
            [pid, task, tid, closed] => {
                init(pid)
                    && *task == b"task"
                    && init(tid)
                    && CLOSED_PROCESS_ENTRIES.contains(closed)
            }
            // Another process's links to its namespaces (`PROCFS_FIXED`'s `n`), which only its
            // user follows.
            [pid, b"ns", link] => {
                init(pid) && procfs_listed(&[b"[pid]/ns/".as_slice(), *link].concat()) == Some(b'n')
            }
            [pid, task, tid, b"ns", link] => {
                init(pid)
                    && *task == b"task"
                    && tid == pid
                    && procfs_listed(&[b"[pid]/task/[tid]/ns/".as_slice(), *link].concat())
                        == Some(b'n')
            }
            _ => false,
        }
    });
    !closed_entry && !CLOSED_DIRECTORIES.contains(&directory)
}

/// The file systems of Linux that report no free space (`statfs`'s `f_bavail` is 0): procfs,
/// sysfs, devpts and mqueue, where they are mounted.
const NO_FREE_SPACE: [&[u8]; 4] = [b"/proc", b"/sys", b"/dev/pts", b"/dev/mqueue"];

/// The devices of LOSAT Web's Linux that a user opens for writing (mode 0666), whose writes are
/// lost: the null device written otherwise than NCBI's special `/dev/null` (`//dev/null`),
/// `/dev/full` (whose writes fail, which NCBI does not check), `/dev/zero`, `/dev/random`,
/// `/dev/urandom`, and a new terminal's master (`/dev/ptmx`), FUSE's device (`/dev/fuse`) and the
/// TUN device (`/dev/net/tun`), whose writes fail or no one reads (line WQA's D11 round 3,
/// 2026-11-20: NCBI BLAST+ 2.17.0 and LOSAT's command line write no message there). `/dev/tty`
/// is a device too, which a run without a terminal does not open. A `-logfile` of one of
/// `FAILING_DEVICES` fails its writes as the command line's file of it (`LogName::Failing`): a
/// post to it ends a run as a failed write (line RG-T item W2i).
const LOST_DEVICES: [&[u8]; 8] = [
    b"/dev/null",
    b"/dev/full",
    b"/dev/zero",
    b"/dev/random",
    b"/dev/urandom",
    b"/dev/ptmx",
    b"/dev/fuse",
    b"/dev/net/tun",
];

/// The devices of `LOST_DEVICES` whose every write fails on the command line on Linux, which
/// NCBI's handler of `-logfile` drops: `/dev/full` (no space), FUSE's device (`/dev/fuse`, not
/// permitted without a mount) and the TUN device (`/dev/net/tun`, a descriptor in a bad state
/// without an interface). A post to a `-logfile` of one of them ends the command line's run as a
/// failed write, and LOSAT Web's too (`LogName::Failing`; line RG-T item W2i, the CLI's runs on
/// ws, 2026-12-05).
const FAILING_DEVICES: [&[u8]; 3] = [b"/dev/full", b"/dev/fuse", b"/dev/net/tun"];

/// The entries of procfs in LOSAT Web's Linux, a Linux without host state (line WQA DECISIONS 68,
/// 2026-11-29): those that the kernel always makes, which scripts/procfs_fixed_table.py measured as
/// an ordinary user on Linux 5.15 and 6.8 and kept where both have them, without the names that a
/// host's network interfaces, devices, drivers, mounts and registered formats make. One row
/// `<class> <path below /proc>` each, a process's entries below `[pid]` (`SELF`, `INIT`), a
/// thread's below `[pid]/task/[tid]` (`THREAD`, `/proc/1/task/1`) and those of their network
/// namespace below `net` (`/proc/net` leads there); the class `d` a directory, `m` a directory of
/// another file system (`binfmt_misc`), `f` a file or a link to one that the user's open for
/// writing refuses (`EACCES`; a process's links `cwd`, `exe` and `root` too, but the run's own
/// `exe`, `ProcEntry::Running`), `w` a file that the
/// user opens for writing (in the run's process and in another's: `[pid]/attr/current`), `o` a
/// file of a process that the user opens for writing in the run's own only (`[pid]/mem`), `n` a
/// link to a namespace (`EPERM` in the run's process; another's refuses its lookup). A row
/// `l <path below /proc> <target>` is a link of procfs to another of its entries, besides the class
/// row of what it leads to (`procfs_link`: `l net self/net`). The run's descriptors and mappings
/// (`fd`, `fdinfo`, `map_files`) have no rows (`procfs_entry`). A row
/// `s <mount point> <file system>` is a file system mounted in sysfs on every measured host whose
/// lookups take no name longer than `NAME_MAX` (`takes_any_length`).
const PROCFS_FIXED: &str = include_str!("procfs_fixed.txt");

/// The process of LOSAT Web's Linux besides the run's own (`SELF`): root's init, `/proc/1`, whose
/// thread is `/proc/1/task/1`. A Linux without host state runs no other, and the ids of the run's
/// process and threads are not the model's (line WQA DECISIONS 68, 2026-11-29).
const INIT: &[u8] = b"1";

/// The class of `PROCFS_FIXED`'s row for `key` (`sys/kernel/hostname`, `[pid]/ns/net`), or
/// `None` where procfs has no such entry.
fn procfs_listed(key: &[u8]) -> Option<u8> {
    PROCFS_FIXED.lines().find_map(|row| {
        let (class, path) = row.split_once(' ')?;
        (path.as_bytes() == key).then(|| class.as_bytes()[0])
    })
}

/// Whether procfs looks names up in `folder`, a path without links: a folder of `/proc`, but the
/// directories of another file system mounted there (`PROCFS_FIXED`'s `m`) and the folders below
/// them.
fn in_procfs(folder: &[u8]) -> bool {
    within(folder, b"/proc")
        && !PROCFS_FIXED.lines().any(|row| {
            row.strip_prefix("m ").is_some_and(|mount| {
                within(folder, &[b"/proc/".as_slice(), mount.as_bytes()].concat())
            })
        })
}

/// What procfs has at `path`, a path without links in `/proc` (`output_name`,
/// `procfs_folder_failure`).
#[derive(Debug, PartialEq, Eq)]
enum ProcEntry {
    /// A directory: `/proc` and `PROCFS_FIXED`'s `d` and `m` (a process, `SELF`, `INIT`, a thread
    /// of it, `/proc/sys`).
    Directory,
    /// `PROCFS_FIXED`'s `f`, another process's file of `o` and its link to a namespace, and the
    /// descriptors of the standard streams (`fd/0` to `fd/2`, also in `fdinfo`): no directory,
    /// whose open for writing the system refuses (`EACCES`).
    File,
    /// A file that the user opens for writing (`PROCFS_FIXED`'s `w`, and `o` in the run's
    /// process: `/proc/sys/kernel/ns_last_pid`, `/proc/1/attr/current`, `/proc/self/mem`).
    Writable,
    /// A link of the run's process to its namespace (`PROCFS_FIXED`'s `n`: `/proc/self/ns/net`),
    /// whose open for writing the system refuses (`EPERM`).
    Namespace,
    /// The run's own binary, the link `exe` of the run's process and thread (`/proc/self/exe`,
    /// `/proc/thread-self/exe`): a file of the user who installed LOSAT (with pip, cargo or a
    /// download), whose open for writing the system refuses while it runs (`ETXTBSY`; line WQA
    /// DECISIONS 77, D34 review r3, M-b). Another process's `exe` is `File`.
    Running,
    /// A name that procfs does not have (`/proc/x.asn`, `/proc/self/nonexistent`,
    /// `/proc/sys/kernel/x.asn`, `/proc/2`: no process; `/proc/self/fd/3`: the run's only
    /// descriptors are the standard streams'; `/proc/self/map_files/x`: the run's mappings, named
    /// by their addresses, are not the model's), whose lookup fails (`ENOENT`) whether or not the
    /// user may make it.
    Missing,
    /// A name that a directory of another file system mounted in procfs does not have
    /// (`/proc/sys/fs/binfmt_misc/x`): its lookup finds no entry, so a folder of that name is not
    /// found (`ENOENT`) and the create of the name is refused (`EACCES`), as in a directory of
    /// root's.
    Uncreated,
}

/// The target of the link of procfs at `path`, a path without links in `/proc` (`Walk`): a row
/// `l` of `PROCFS_FIXED` (`/proc/net` to `self/net`, `/proc/mounts` to `self/mounts`, the links
/// that both measured kernels make; line WQA DECISIONS 77, D34 review r3, M-c), read from the
/// link's folder, or from `/` for an absolute target; `None` where procfs has no link there.
fn procfs_link(path: &[u8]) -> Option<Vec<u8>> {
    if !within(path, b"/proc") {
        return None;
    }
    let (key, _) = procfs_key(&procfs_parts(path))?;
    let key = key.join(b"/".as_slice());
    let target = PROCFS_FIXED.lines().find_map(|row| {
        let (link, target) = row.strip_prefix("l ")?.split_once(' ')?;
        (link.as_bytes() == key).then_some(target.as_bytes())
    })?;
    if target.starts_with(b"/") {
        return Some(target.to_vec());
    }
    let folder = &path[..path.iter().rposition(|byte| *byte == b'/').unwrap_or(0)];
    Some([folder, b"/", target].concat())
}

/// `PROCFS_FIXED`'s key of a thread (`procfs_key`).
const THREAD_KEY: [&[u8]; 3] = [b"[pid]", b"task", b"[tid]"];

/// `PROCFS_FIXED`'s key for `parts`, the components of a path below `/proc` (`procfs_entry`): a
/// process's (`SELF`, `INIT`) entries below `[pid]`, a thread's below `[pid]/task/[tid]` and those
/// of their network namespace below `net`, with whether the process is another (`INIT`); `None`
/// for a number that names no process or thread of the model's Linux (`/proc/2`,
/// `/proc/self/task/1`).
fn procfs_key<'a>(parts: &[&'a [u8]]) -> Option<(Vec<&'a [u8]>, bool)> {
    let process = |part: &[u8]| part == b"\0" || part == INIT;
    let (mut key, other, rest): (Vec<&[u8]>, bool, &[&[u8]]) = match parts {
        [pid, b"task", tid, rest @ ..] if process(pid) => {
            if tid != pid {
                return None;
            }
            (THREAD_KEY.to_vec(), *pid == INIT, rest)
        }
        [pid, rest @ ..] if process(pid) => (vec![b"[pid]".as_slice()], *pid == INIT, rest),
        [pid, ..] if !pid.is_empty() && pid.iter().all(u8::is_ascii_digit) => return None,
        _ => (Vec::new(), false, parts),
    };
    match rest {
        [b"net", below @ ..] if !key.is_empty() && !below.is_empty() => {
            key = vec![b"net".as_slice()];
            key.extend_from_slice(below);
        }
        _ => key.extend_from_slice(rest),
    }
    Some((key, other))
}

/// The components of `path` below `/proc`, a path without links in `/proc` (`procfs_key`).
fn procfs_parts(path: &[u8]) -> Vec<&[u8]> {
    path.strip_prefix(b"/proc".as_slice())
        .unwrap_or_default()
        .split(|byte| *byte == b'/')
        .skip(1)
        .collect()
}

/// What procfs has at `path` (`ProcEntry`), a path without links in `/proc`.
fn procfs_entry(path: &[u8]) -> ProcEntry {
    let parts = procfs_parts(path);
    let Some((key, other)) = procfs_key(&parts) else {
        return ProcEntry::Missing;
    };
    let descriptor = match key.as_slice() {
        [] => return ProcEntry::Directory,
        [b"[pid]", b"exe"] | [b"[pid]", b"task", b"[tid]", b"exe"] if !other => {
            return ProcEntry::Running
        }
        [b"[pid]", b"fd" | b"fdinfo", number] => Some(number),
        [b"[pid]", b"task", b"[tid]", b"fd" | b"fdinfo", number] => Some(number),
        _ => None,
    };
    // The run's descriptors: the standard streams'.
    if let Some(number) = descriptor {
        return if matches!(*number, b"0" | b"1" | b"2") {
            ProcEntry::File
        } else {
            ProcEntry::Missing
        };
    }
    let key = key.join(b"/".as_slice());
    match procfs_listed(&key) {
        Some(b'd' | b'm') => ProcEntry::Directory,
        Some(b'w') => ProcEntry::Writable,
        Some(b'o') if !other => ProcEntry::Writable,
        Some(b'n') if !other => ProcEntry::Namespace,
        Some(_) => ProcEntry::File,
        None => {
            let folder = &path[..path.iter().rposition(|byte| *byte == b'/').unwrap_or(0)];
            if in_procfs(folder) {
                ProcEntry::Missing
            } else {
                ProcEntry::Uncreated
            }
        }
    }
}

/// Why a name in `folder`, a path without links in `/proc`, does not open (`output_name`): the
/// system looks each component up in a folder that it searched, so a name that the folder does not
/// have is not found (`ProcEntry::Missing`, `ProcEntry::Uncreated`: `ENOENT`,
/// `/proc/sys/kernel/x/y`); it then follows or searches the entry, which one that the user cannot
/// search or follow refuses (`searchable`: `EACCES`, `/proc/tty/driver/x`, another process's
/// `cwd`, `exe` and `root` links), and a file on the way is no folder (`ENOTDIR`:
/// `/proc/cpuinfo/x`). `None` where `folder` is a directory of procfs.
fn procfs_folder_failure(folder: &[u8]) -> Option<OpenFailure> {
    let mut end = b"/proc".len();
    loop {
        let prefix = &folder[..end];
        match procfs_entry(prefix) {
            ProcEntry::Missing | ProcEntry::Uncreated => return Some(OpenFailure::NotFound),
            _ if !searchable(prefix) => return Some(OpenFailure::PermissionDenied),
            ProcEntry::Directory => {}
            ProcEntry::File | ProcEntry::Writable | ProcEntry::Namespace | ProcEntry::Running => {
                return Some(OpenFailure::NotADirectory)
            }
        }
        if end == folder.len() {
            return None;
        }
        end = folder[end + 1..]
            .iter()
            .position(|byte| *byte == b'/')
            .map_or(folder.len(), |at| end + 1 + at);
    }
}

/// Linux's limits of the paths given to the system (Linux 6.8: include/uapi/linux/limits.h:12-13,
/// `NAME_MAX` and `PATH_MAX`): a component of at most 255 bytes, a path of fewer than 4096 (with
/// its closing NUL). The system refuses a longer one (`ENAMETOOLONG`), which NCBI then cannot open.
const NAME_MAX: usize = 255;
const PATH_MAX: usize = 4096;

/// Whether the system takes `path`, a path given to it as it is (`NAME_MAX`, `PATH_MAX`).
fn fits(path: &[u8]) -> bool {
    path.len() < PATH_MAX
        && path
            .split(|byte| *byte == b'/')
            .all(|part| part.len() <= NAME_MAX)
}

/// Whether the file system that looks names up in `folder`, a path without links, takes a name
/// of any length (`Walk::step`): the kernel's own trees, procfs (`in_procfs`) and sysfs (`/sys`,
/// whose cgroup2 at `/sys/fs/cgroup` is of that kind too), which find no such name (line WQA
/// DECISIONS 77, D34 review r3, M-a), but the file systems mounted in sysfs that refuse such a
/// name (`PROCFS_FIXED`'s `s`: fusectl's `/sys/fs/fuse/connections`, which every measured host
/// mounts; line WQA DECISIONS 80, D34 review r4, L2). Where the measured hosts mount different file
/// systems at one point, the newer kernel's is the model's (line WQA DECISIONS 70: Linux 6.8's
/// cgroup2 at `/sys/fs/cgroup`, which takes any length, where WSL 2's 5.15 mounts a tmpfs); a mount
/// of one measured host only (6.8's securityfs at `/sys/kernel/security`) is that host's state.
fn takes_any_length(folder: &[u8]) -> bool {
    in_procfs(folder)
        || (within(folder, b"/sys") && !sysfs_mounts().any(|point| within(folder, point)))
}

/// The mount points of `PROCFS_FIXED`'s `s` rows: the file systems mounted in sysfs on every
/// measured host that refuse a name longer than `NAME_MAX` (`takes_any_length`), directories that
/// the model knows (`directory_at`). Read only for a path in `/sys`, so that no other name pays for
/// the list.
fn sysfs_mounts() -> impl Iterator<Item = &'static [u8]> {
    PROCFS_FIXED
        .lines()
        .filter_map(|row| row.strip_prefix("s "))
        .filter_map(|mount| mount.split(' ').next())
        .map(str::as_bytes)
}

/// Whether `path` is `directory` or a directory in it, component by component.
fn within(path: &[u8], directory: &[u8]) -> bool {
    path.strip_prefix(directory)
        .is_some_and(|rest| rest.is_empty() || rest[0] == b'/' || directory.ends_with(b"/"))
}

/// Whether `path`, a path without links, is a file of procfs that the user opens for writing: a
/// standard stream of the run's (`fd/0` to `fd/2` of `SELF` and `THREAD`) or a file that
/// `procfs_entry` finds `ProcEntry::Writable`.
fn is_procfs_file(path: &[u8]) -> bool {
    let stream = |of: &[u8]| {
        path.strip_prefix(of)
            .is_some_and(|file| matches!(file, b"/fd/0" | b"/fd/1" | b"/fd/2"))
    };
    within(path, b"/proc")
        && (stream(SELF) || stream(THREAD) || procfs_entry(path) == ProcEntry::Writable)
}

/// Whether `directory`, a path without links, is a folder of procfs that holds a file that the
/// user opens for writing (`is_procfs_file`): `/proc`, a process's, a thread's and their `fd`,
/// `attr` and `task`, `/proc/sys/kernel`.
fn holds_procfs_file(directory: &[u8]) -> bool {
    let streams = [SELF, THREAD].iter().any(|of| {
        let stream = [*of, b"/fd/0".as_slice()].concat();
        stream.len() > directory.len() && within(&stream, directory)
    });
    let parts = procfs_parts(directory);
    let listed = within(directory, b"/proc")
        && procfs_key(&parts).is_some_and(|(key, other)| {
            let key = key.join(b"/".as_slice());
            PROCFS_FIXED.lines().any(|row| {
                row.split_once(' ').is_some_and(|(class, path)| {
                    (class == "w" || (class == "o" && !other))
                        && (key.is_empty()
                            || path
                                .as_bytes()
                                .strip_prefix(key.as_slice())
                                .is_some_and(|rest| rest.starts_with(b"/")))
                })
            })
        });
    streams || listed
}

/// Whether `path`, a path without links, is one of the files that the model knows (`opens`): a
/// device of `LOST_DEVICES` or a file of procfs (`is_procfs_file`). Such a file is no directory
/// (`/dev/null/x`, `/dev/stdout/../stderr`, `/dev/fd/2/..`).
fn is_known_file(path: &[u8]) -> bool {
    LOST_DEVICES.contains(&path) || is_procfs_file(path)
}

/// Whether `directory` holds a file that the model knows (`is_known_file`): `/dev`, `/dev/net`,
/// and the folders of procfs of `holds_procfs_file`.
fn holds_known_file(directory: &[u8]) -> bool {
    let holds = |path: &[u8]| path.len() > directory.len() && within(path, directory);
    LOST_DEVICES.iter().any(|device| holds(device)) || holds_procfs_file(directory)
}

/// What LOSAT Web's Linux has at `directory`, a path without links (`log_name`).
#[derive(Debug, PartialEq, Eq)]
enum Directory {
    /// A directory that the model knows: `/`, one where the user makes entries (`user_makes`:
    /// outside the working directory the model takes a user directory as present, such as
    /// `/tmp/a`; inside the working directory `entry` tells the real folders of the run), a
    /// directory at the root (`ROOT_DIRECTORIES`), a mount of `NO_FREE_SPACE` (`/dev/pts`), a
    /// directory of a file that the model knows (`/dev/net`, `SELF`'s `fd`) and a mount point in
    /// sysfs that every measured host makes (`sysfs_mounts`: `/sys/fs/fuse/connections`, whose
    /// file system then looks a name up before the user's creating there is refused, line WQA
    /// DECISIONS 80, D34 review r4, L2).
    Known,
    /// Any other path in root's directories, which may be a directory there or not
    /// (`/etc/default`, `/usr/tmp`): the user cannot change them, and the model does not list
    /// them.
    Unknown,
    /// No directory: a file that the model knows (`/dev/null`, `SELF`'s `fd/1`), a name at the
    /// root that is not there (`/data`) and a name longer than `NAME_MAX`, which no file system has:
    /// one refuses its lookup (`Walk::step`), procfs and sysfs find no such name (`/sys/<256
    /// bytes>/..`: `ENOENT` on every measured kernel, line WQA DECISIONS 87, D34 review r5, M1).
    None,
}

/// What the model knows of `directory`, a path without links (`Directory`).
fn directory_at(directory: &[u8]) -> Directory {
    let name = directory
        .rsplit(|byte| *byte == b'/')
        .next()
        .unwrap_or_default();
    if name.len() > NAME_MAX {
        return Directory::None;
    }
    if directory == b"/"
        || user_makes(directory)
        || ROOT_DIRECTORIES.contains(&directory)
        || NO_FREE_SPACE.contains(&directory)
        || holds_known_file(directory)
        || (within(directory, b"/sys") && sysfs_mounts().any(|point| point == directory))
    {
        Directory::Known
    } else if is_known_file(directory)
        || !ROOT_DIRECTORIES.iter().any(|root| within(directory, root))
    {
        Directory::None
    } else {
        Directory::Unknown
    }
}

/// Whether a user's system opens `path` for writing, a path without links in a directory that
/// exists: a file that a name may make or write, also a device (No NCBI counterpart). In procfs,
/// only the standard streams and the files that the user opens for writing (`is_procfs_file`; a
/// name that procfs does not have is not made there); sysfs and devpts open none of a user's names; an
/// mqueue file is a name in `/dev/mqueue`; the devices of `LOST_DEVICES` are open to every user.
/// Any other name opens where the user makes entries (`user_makes`): a new name in a directory of
/// root's is not made, and another device or a file of the system's (`/dev/kmsg`, `/dev/console`,
/// `/dev/tty` in a run without a terminal, `/etc/passwd`) is not open to a user.
fn opens(path: &[u8]) -> bool {
    if within(path, b"/proc") {
        return is_procfs_file(path);
    }
    if let Some(queue) = path.strip_prefix(b"/dev/mqueue/") {
        return !queue.contains(&b'/');
    }
    if [b"/proc".as_slice(), b"/sys", b"/dev/pts"]
        .iter()
        .any(|system| within(path, system))
    {
        return false;
    }
    LOST_DEVICES.contains(&path)
        || user_makes(&path[..path.iter().rposition(|byte| *byte == b'/').unwrap_or(0)])
}

/// A path of LOSAT Web's Linux walked component by component as the system walks it (No NCBI
/// counterpart: the system's resolution, `log_name`): `.` and empty components stay, `..` goes to
/// the parent of the path walked so far (`/` stays), and a link (`LINKS`; `cwd` of `SELF` and
/// `THREAD`, the working directory `cwd`) is replaced by its target, which is walked from `/`. The
/// system refuses the path where a component is looked up in a directory that the user cannot
/// search (`searchable`: `/root/..`, `/root/.`), and at the link past `MAX_LINKS` (also a
/// standard stream of procfs, `fd/0` to `fd/2`, which is a link there). A name is walked once,
/// each component once and each link's target once more; a step's work is at most the length of
/// the path walked so far, under `PATH_MAX` (line WQA's D11 round 5, 2026-11-21: resolving each
/// prefix again was cubic, a minute for a name of 4 KB in LOSAT Web's serial engine).
struct Walk<'a> {
    /// The path walked so far, without links; empty for `/`.
    resolved: Vec<u8>,
    /// The working directory, the target of `cwd` in `SELF`.
    cwd: &'a [u8],
    /// The links that the walk followed.
    links: usize,
    /// Why the system refused the path, if it did.
    refusal: Option<OpenFailure>,
}

impl<'a> Walk<'a> {
    /// The walk of `path` before its first component: at `/` for an absolute path, else at the
    /// working directory `cwd`.
    fn at(path: &[u8], cwd: &'a [u8]) -> Self {
        let mut walk = Walk {
            resolved: Vec::new(),
            cwd,
            links: 0,
            refusal: None,
        };
        if path.first() != Some(&b'/') {
            walk.walk(cwd);
        }
        walk
    }

    /// `path` with its links followed and its `.` and `..` taken; `None` where the system refuses
    /// it (`refused`).
    fn resolve(path: &[u8], cwd: &'a [u8]) -> Option<Vec<u8>> {
        let mut walk = Walk::at(path, cwd);
        walk.walk(path);
        walk.refusal.is_none().then(|| walk.path().to_vec())
    }

    /// Takes every component of `path`.
    fn walk(&mut self, path: &[u8]) {
        for part in path.split(|byte| *byte == b'/') {
            self.step(part);
        }
    }

    /// Takes the component `part`.
    fn step(&mut self, part: &[u8]) {
        #[cfg(test)]
        WALK_STEPS.with(|steps| steps.set(steps.get() + 1));
        if part.is_empty() || self.refusal.is_some() {
            return;
        }
        if !searchable(self.path()) {
            self.refusal = Some(OpenFailure::PermissionDenied);
            return;
        }
        // The file system that looks the component up refuses one longer than `NAME_MAX`
        // (`ENAMETOOLONG`), after the search check of its folder and before it knows whether the
        // name is there; procfs's and sysfs's lookups take any length and find no such name.
        if part.len() > NAME_MAX && !takes_any_length(self.path()) {
            self.refusal = Some(OpenFailure::NameTooLong);
            return;
        }
        match part {
            b"." => {}
            b".." => {
                let parent = self.resolved.iter().rposition(|byte| *byte == b'/');
                self.resolved.truncate(parent.unwrap_or(0));
            }
            _ => {
                self.resolved.push(b'/');
                self.resolved.extend_from_slice(part);
                let path = self.resolved.as_slice();
                let link = |of: &[u8], name: &[u8]| path.strip_prefix(of) == Some(name);
                let cwd = self.cwd;
                let target = if link(SELF, b"/cwd".as_slice()) || link(THREAD, b"/cwd".as_slice()) {
                    Some(std::borrow::Cow::Borrowed(cwd))
                } else {
                    LINKS
                        .iter()
                        .find(|(link, _)| *link == path)
                        .map(|(_, target)| std::borrow::Cow::Borrowed(*target))
                        .or_else(|| procfs_link(path).map(std::borrow::Cow::Owned))
                };
                let stream = [SELF, THREAD].iter().any(|of| {
                    [b"/fd/0".as_slice(), b"/fd/1", b"/fd/2"]
                        .iter()
                        .any(|fd| link(of, fd))
                });
                if target.is_some() || stream {
                    self.links += 1;
                    if self.links > MAX_LINKS {
                        self.refusal = Some(OpenFailure::TooManyLinks);
                        return;
                    }
                }
                if let Some(target) = target {
                    self.resolved.clear();
                    self.walk(&target);
                }
            }
        }
    }

    /// The path walked so far (`/` at the root).
    fn path(&self) -> &[u8] {
        if self.resolved.is_empty() {
            b"/"
        } else {
            &self.resolved
        }
    }
}

// The components that `Walk::step` takes on this thread (the test of `log_name`'s cost).
#[cfg(test)]
thread_local! {
    static WALK_STEPS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// What the `-logfile` name `name` gives on the command line on Linux (No NCBI counterpart: LOSAT
/// Web has no file system; line WQA's sweep, D11 and D19), on the model's host as its first user
/// (`USER_DIRECTORIES`), in a working directory holding the entries that `entry` reports
/// (`run_entries`, `run_directory_entry`). The name is read as NCBI reads it on Unix
/// (`ncbi_environment::log_file_name`, the command line's reading too) in a working directory of
/// the user's own (`WORKING_TREE`) on a file system with free space: `run.log`, ` run.log`
/// (`run.log`), `logs/` (the file `logs` when `logs` is not a folder or file of the run),
/// `logs/run.log` when `logs` is a folder of the run, and `/tmp/run.log` are files. A directory of
/// '/'s only (`//run.log`) is none, as `CDirEntry::Reset` leaves it empty. The system then follows
/// the links of Linux (`LINKS`, at most `MAX_LINKS`; `/proc/self/cwd` is the working directory) in
/// the directory that NCBI checks (`LogFileName::directory`), in the path that it opens
/// (`LogFileName::path`) and in the directory whose free space it reads (`Walk`, once over each),
/// and refuses a component of more than 255 bytes and a path of 4096 or more (`fits`). Every
/// folder looked up inside the working directory must be `Entry::Directory`, else
/// `LogName::Unopened`; outside it, folders keep the model's `directory_at` rules. The opened path
/// cannot be the working directory, an ancestor, a directory passed by the walk, or a path that a
/// user cannot open (`opens`). A file opened in a file system that reports no free space
/// (`NO_FREE_SPACE`) gets no message (`/dev/fd/2`, `/dev/fd/1`, `/proc/self/fd/1`,
/// `/proc/self/fd/2`, `/proc/self/comm`, `/dev/mqueue/q`, `/dev/fd/../stderr`). Otherwise
/// `/dev/stderr` (also `//dev/stderr`) is `StandardError`; `/dev/stdout` (also `//dev/stdout`) is
/// `Stdout`; `FAILING_DEVICES` are `Failing`; `/dev/stdin` and the other `LOST_DEVICES` are
/// `Nowhere`; inside the working directory, `Entry::Directory` is `Unopened`, `Entry::File` is
/// `Existing` (refused by LOSAT Web), and `Entry::Missing` is `File` named relative to the working
/// directory (`host_file_name`); outside it, `File` is named by the path that NCBI opens
/// (`LogFileName::path`).
fn log_name(name: &[u8], entry: Option<EntryLookup<'_>>) -> LogName {
    let (cwd, file) = log_file(name);
    // The directories that the walk of the checked directory passes, each a directory of the
    // system: the opened path is none of them nor an ancestor of one.
    let mut directories: Vec<Vec<u8>> = Vec::new();
    if let Some(directory) = &file.directory {
        if !walks_to_directory(directory, &cwd, entry, &mut directories) {
            return LogName::Unopened;
        }
    }
    directories.push(cwd.clone());
    if file.path.is_empty() || !fits(&file.path) {
        return LogName::Unopened;
    }
    let (folders, last) = match file.path.iter().rposition(|byte| *byte == b'/') {
        Some(at) => (&file.path[..at], &file.path[at + 1..]),
        None => (&file.path[..0], file.path.as_slice()),
    };
    let mut walk = Walk::at(&file.path, &cwd);
    for part in folders.split(|byte| *byte == b'/') {
        walk.step(part);
        if walk.refusal.is_some() || !folder_present(walk.path(), &cwd, entry, false) {
            return LogName::Unopened;
        }
    }
    walk.step(last);
    if walk.refusal.is_some() {
        return LogName::Unopened;
    }
    let path = walk.path().to_vec();
    if directories.iter().any(|directory| within(directory, &path)) {
        return LogName::Unopened;
    }
    let found = entry.and_then(|entry| entry(&path, &cwd));
    if found == Some(Entry::Directory) {
        return LogName::Unopened;
    }
    let existing = found == Some(Entry::File) && !is_virtual_or_device(&path);
    if !existing && !opens(&path) {
        return LogName::Unopened;
    }
    // A directory whose free space the system does not read keeps the file (NCBI ignores the
    // error); its walk is a part of the checked directory's, which the system took.
    let space = Walk::resolve(&file.space, &cwd).unwrap_or_default();
    if NO_FREE_SPACE.iter().any(|system| within(&space, system)) {
        return LogName::Nowhere;
    }
    let stream = |descriptor: &[u8]| path.strip_prefix(SELF) == Some(descriptor);
    if stream(b"/fd/2".as_slice()) {
        return LogName::StandardError;
    }
    if stream(b"/fd/1".as_slice()) {
        return LogName::Stdout;
    }
    if FAILING_DEVICES.contains(&path.as_slice()) {
        return LogName::Failing;
    }
    if stream(b"/fd/0".as_slice()) || LOST_DEVICES.contains(&path.as_slice()) {
        return LogName::Nowhere;
    }
    if existing {
        return LogName::Existing;
    }
    LogName::File {
        name: host_file_name(&path, &file.path, &cwd),
        key: file_key(&path, &cwd),
    }
}

/// Whether `directory`, a directory of a name in the working directory `cwd` (`log_name`), is one
/// that the system walks to and the model knows: each directory that its walk passes may be one
/// of root's that the model does not know, but none that is not there nor one that the user
/// cannot search, and the directory where it ends is known (`directory_at`). When `entry` is
/// given, every folder looked up inside `cwd` (or named by a registered file) must be
/// `Entry::Directory`, and an ancestor of a registered file outside `cwd` is present even where
/// `directory_at` returns `Directory::None`. Each directory passed is added to `directories` (the
/// opened path is none of them nor an ancestor of one).
fn walks_to_directory(
    directory: &[u8],
    cwd: &[u8],
    entry: Option<EntryLookup<'_>>,
    directories: &mut Vec<Vec<u8>>,
) -> bool {
    if directory.is_empty() || !fits(directory) {
        return false;
    }
    let mut walk = Walk::at(directory, cwd);
    for part in directory.split(|byte| *byte == b'/') {
        walk.step(part);
        if walk.refusal.is_some() || !folder_present(walk.path(), cwd, entry, false) {
            return false;
        }
        if directories.last().map(Vec::as_slice) != Some(walk.path()) {
            directories.push(walk.path().to_vec());
        }
    }
    folder_present(walk.path(), cwd, entry, true)
}

/// What an `-export_search_strategy` name gives for a `Receiver` (`RunFiles::strategy_target`).
#[derive(Debug, PartialEq, Eq)]
pub enum StrategyTarget {
    /// A new file of the run, the command line's file (`output_name`'s `File`: `s.asn` for
    /// `./s.asn`, `in/../s.asn` and `/proc/self/cwd/s.asn`; the *start*'s name of it,
    /// `RunFiles::output_host_name`), which the run opens in its table (`RunFiles::open_file`).
    File(RunFile),
    /// No file: the writes are lost (the null device; the standard input, which is the null
    /// device of a command line run without one).
    Nowhere,
    /// A name that NCBI cannot open for writing: NCBI's argument error
    /// (`cli::inaccessible`).
    Inaccessible,
    /// The standard output, which is the report's stream (LOSAT Web has no `-out`): LOSAT Web's
    /// refusal of a strategy file that is also the output (`strategy::open_strategy_file_in`,
    /// `strategy::create_strategy_file_in`).
    StandardOutput,
    /// A file that is not a file of the run: the standard error, a device whose writes fail, a
    /// file of procfs or of a message queue (LOSAT Web's refusal).
    System,
    /// The file of an option whose file the search reads, which the command line's strategy file
    /// empties before the search reads it (LOSAT Web's refusal): `-query`, `-subject`, a PSSM input
    /// (`-in_pssm`, `-in_msa`), psiblast's `-phi_pattern` or `-window_masker_db`. A file that the
    /// run writes (`-logfile`, `-out_pssm`, `-out_ascii_pssm`) is a `File`, which the run's table
    /// makes one file with the strategy file, as on the command line (`FileTable::open`; line WQA
    /// D37).
    OtherFile(&'static str),
    /// Any other file of the run's files (`RunView`: `run_entries`, `run_directory_entry`), or a
    /// file that the search reads (`FileReceiver::read_files`), which the command line's strategy
    /// file empties or makes before the search reads it (LOSAT Web's refusal, as `-logfile`'s
    /// `LogName::Existing` and a tool's `OutputName::Existing`: LOSAT Web reads the run's files and
    /// writes none of them).
    Existing,
}

/// A file that the search reads besides its strategy file (`RunFiles::strategy_target`): the
/// option that names it and its name as the command line takes it, as a path (the standard input
/// `-` is none).
pub struct RunFileName<'a> {
    pub option: &'static str,
    pub name: &'a OsStr,
}

impl RunFiles {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3532-3535 (cited
    // at `strategy::create_strategy_file`): an output file (`CArgDescriptions::eOutputFile`), which
    // NCBI's arguments open as a stream of that name, truncated.
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:623-630
    /// What the `-export_search_strategy` name `name` gives for a `Receiver`, as the command line
    /// on Linux opens it for writing in the run's directory, in a run whose search reads the files
    /// of the options `others` (`StrategyTarget`). LOSAT's own names (`-`) are the strategy module's. NCBI opens
    /// the name as it is written (no reading of NCBI's, unlike `-logfile`), for writing, creating
    /// it and none of its folders (the option has no `fCreatePath`), as a tool opens its output
    /// (`output_name`), against the run's files through the one view of the run's directory that
    /// `-logfile` and a tool's output read (`RunView`; line WQA D19): a folder
    /// inside the working directory must be one of the run's files (`out/s.asn` without a folder
    /// `out`, `q.fa/s.asn` and `a/b/../s.asn` without `a/b` are NCBI's error), a folder of the
    /// run's files is a directory, and a file of them is LOSAT Web's refusal (`Existing`). Then the
    /// standard output (`/dev/stdout`, `/dev/fd/1`) is the report's stream; the standard input and
    /// the devices of `DISCARDING_DEVICES` take the bytes and keep none; the standard error, the
    /// other devices that a user opens, the files of procfs (`/proc/self/comm`) and message queues
    /// (`/dev/mqueue/q`) are no file of the run; the file of an option that the search reads is
    /// that option's (`OtherFile`: compared by path, `file_key`), then a file that the search
    /// reads (`FileReceiver::read_files`) is `Existing`; every other name is a file where the user
    /// makes files (`/tmp/s.asn`, `out/s.asn` with a folder `out`, `/proc/self/cwd/s.asn`), named
    /// as the command line's file (`File`), also the file of `-logfile`, `-out_pssm` or
    /// `-out_ascii_pssm`, which the run's table makes one file (`FileTable::open`).
    pub fn strategy_target(&self, name: &OsStr, others: &[RunFileName<'_>]) -> StrategyTarget {
        let view = match self {
            RunFiles::Disk => RunView::default(),
            RunFiles::Receiver(table) => {
                RunView::new(table.receiver.as_ref(), table.receiver.read_files())
            }
        };
        let name = name.as_encoded_bytes();
        let (made, key) = match view.output_name(name) {
            OutputName::Unopened(_) => return StrategyTarget::Inaccessible,
            OutputName::Stdout => return StrategyTarget::StandardOutput,
            OutputName::Discard => return StrategyTarget::Nowhere,
            OutputName::Full | OutputName::StandardError | OutputName::Special => {
                return StrategyTarget::System;
            }
            // Each name is read in a working directory of its own depth; their paths compare as
            // the run's files' (`file_key`).
            OutputName::Existing { key, .. } => (None, key),
            OutputName::File { name, key } => (Some(name), key),
        };
        for other in others {
            let bytes = other.name.as_encoded_bytes();
            // The standard input (`-`) is no file of a name.
            if bytes != b"-" && output_key(bytes).is_some_and(|other| other == key) {
                return StrategyTarget::OtherFile(other.option);
            }
        }
        match made {
            Some(name) if !view.reads(&key) => StrategyTarget::File(RunFile { name, key }),
            _ => StrategyTarget::Existing,
        }
    }
}

#[cfg(test)]
#[path = "run_files_tests.rs"]
mod tests;
