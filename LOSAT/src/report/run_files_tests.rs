use super::*;
use std::sync::Mutex;

use crate::blastinput::ncbi_environment::TextPlace as Place;

/// A strategy file of the run by its command line's name (`RunFile::name`), its path left out:
/// what the tests compare (`named`).
fn strategy_file(name: &[u8]) -> StrategyTarget {
    StrategyTarget::File(RunFile {
        name: name.to_vec(),
        key: Vec::new(),
    })
}

/// `target` with a file's path left out (`strategy_file`).
fn named(target: StrategyTarget) -> StrategyTarget {
    match target {
        StrategyTarget::File(file) => strategy_file(&file.name),
        other => other,
    }
}

#[derive(Default)]
struct Kept {
    files: Mutex<Vec<(Vec<u8>, Vec<u8>)>>,
    registered: Vec<Vec<u8>>,
    read: Vec<Vec<u8>>,
    out_read: Vec<Vec<u8>>,
}

impl Kept {
    fn with_registered(names: &[&str]) -> Self {
        Self {
            files: Mutex::new(Vec::new()),
            registered: names.iter().map(|name| name.as_bytes().to_vec()).collect(),
            read: Vec::new(),
            out_read: Vec::new(),
        }
    }

    fn with_read_files(read: &[&str], out_read: &[&str]) -> Self {
        Self {
            files: Mutex::new(Vec::new()),
            registered: Vec::new(),
            read: read.iter().map(|name| name.as_bytes().to_vec()).collect(),
            out_read: out_read
                .iter()
                .map(|name| name.as_bytes().to_vec())
                .collect(),
        }
    }
}

impl FileReceiver for Kept {
    fn receive(&self, name: &[u8], bytes: &[u8]) -> io::Result<()> {
        self.files
            .lock()
            .unwrap()
            .push((name.to_vec(), bytes.to_vec()));
        Ok(())
    }

    fn registered_files(&self) -> &[Vec<u8>] {
        &self.registered
    }

    fn read_files(&self) -> &[Vec<u8>] {
        &self.read
    }

    fn output_read_files(&self) -> &[Vec<u8>] {
        &self.out_read
    }
}

/// The names of `-logfile` of a receiver: NCBI's special names, the names of directories and
/// of the standard error, the standard output, the null device and the file systems without free
/// space, and a file in memory under the command line's file name (`host_file_name`), against the
/// run's real files (line WQA's sweep, D11 and D19).
#[test]
fn a_receiver_reads_a_log_name_as_the_command_line_on_linux() {
    // Registered folders standing for the folders that exist in the command line's directory for
    // the D11 compatibility matrix (plus `in/q.fa` and `s.fa` for D19's existing-file and folder
    // cases).
    let registered = [
        "logs/keep",
        "a/b/keep",
        "dev/keep",
        " logs/keep",
        "x/keep",
        "in/q.fa",
        "s.fa",
    ];
    let kept = Arc::new(Kept::with_registered(&registered));
    let files = RunFiles::receiver(kept.clone());
    let target = |name: Option<&str>| files.log_target(name.map(OsStr::new));
    // Linux's limits: a component of 255 bytes, a path of 4095 bytes given to the system.
    let component_255 = "a".repeat(255);
    let long_component = "a".repeat(256);
    let long_file = format!("logs/{}", "b".repeat(256));
    let long_climbed = format!("{}/../run.log", "a".repeat(256));
    // Round 7: the system follows 40 links in a lookup and refuses the 41st (`ELOOP`).
    let links_40 = format!("{}/tmp/run.log", "/var/lock/../..".repeat(40));
    let links_41 = format!("{}/tmp/run.log", "/var/lock/../..".repeat(41));
    let root_links_40 = format!("{}/tmp/run.log", "/proc/self/root".repeat(20));
    let root_links_42 = format!("{}/tmp/run.log", "/proc/self/root".repeat(21));
    let stdin_links_39 = format!("{}/dev/stdin", "/proc/self/root".repeat(18));
    let stdin_links_41 = format!("{}/dev/stdin", "/proc/self/root".repeat(19));
    let directory_4094 = format!("{}run.log", "x/../".repeat(819));
    let directory_4099 = format!("{}run.log", "x/../".repeat(820));
    let directory_4095 = format!("x{}/run.log", "/.".repeat(2047));
    let directory_4096 = format!("xx{}/run.log", "/.".repeat(2047));
    assert!(matches!(target(None), Ok(DiagTarget::Stderr)));
    assert!(matches!(target(Some("-")), Ok(DiagTarget::Stderr)));
    assert!(matches!(target(Some("")), Ok(DiagTarget::Discard)));
    assert!(matches!(target(Some("/dev/null")), Ok(DiagTarget::Discard)));
    for name in [
        ".",
        "..",
        "../..",
        "/",
        "logs/.",
        "a/b/..",
        "a/./",
        "/tmp/",
        "/tmp",
        "./",
        "//",
        "  ",
        // Case 0 & 1: missing folder, file as folder, and existing folder inside working dir.
        "nodir/run.log",
        "nodir/../run.log",
        "s.fa/run.log",
        "in/q.fa/run.log",
        "in",
        "in/",
        "logs",
        "logs/",
        "logs//",
        "a/b",
        "a/b/",
        "src",
        "src/",
        "/proc/self/cwd/nodir/run.log",
        "/dev/fd",
        "/proc/self/fd/",
        "/home/../usr",
        "/dev/fd/3",
        "/dev/fd/63",
        "/proc/self/fd/3",
        "/proc/self/status",
        "/proc/1/comm",
        "/proc/self/losat",
        "/proc/self/cwd",
        "/proc/self/cwd/../stderr",
        "/dev/null/x",
        "/dev/stderr/x",
        "/dev/fd/2/x",
        "/dev/stdout/../stderr",
        "/dev/fd/1/../2",
        "/dev/pts/0",
        "/dev/pts/ptmx",
        "/dev/mqueue/a/b",
        "/sys/kernel/x",
        "/dev/tty",
        // Round 3: a directory of '/'s only is none, and a user makes no file in a
        // directory of root's and opens none of its other devices.
        "//run.log",
        "///run.log",
        "/run.log",
        "/etc/run.log",
        "/var/log/run.log",
        "/usr/local/run.log",
        "/home/run.log",
        "/root/run.log",
        "/run/run.log",
        "/dev/run.log",
        "/dev/net/run.log",
        "/dev/kmsg",
        "/dev/console",
        "/dev/ptmx/x",
        "/proc/self/root/etc/run.log",
        // Round 4: one rule of owners (only root makes entries in `/`), the links of Linux,
        // the directories of root's that are there, and the system's limits of a path.
        "/data/run.log",
        "/data/logs/run.log",
        "/lost+found/run.log",
        "/snap/run.log",
        "/opt/run.log",
        "/dev/mqueue/a/run.log",
        "/bin/../tmp/run.log",
        "/var/lock/../tmp/run.log",
        "/dev/fd/../../tmp/run.log",
        "/data/../tmp/run.log",
        "/var/lock",
        "/bin",
        long_component.as_str(),
        long_file.as_str(),
        long_climbed.as_str(),
        directory_4096.as_str(),
        directory_4099.as_str(),
        // Round 5: a name ends in a directory that the model knows, and passes none that is
        // not there (a file, a name at the root that is not there).
        "/lib/../tmp/run.log",
        "/var/run/lock/../run.log",
        "/etc/default/../tmp/run.log",
        "/dev/null/../../tmp/run.log",
        "/dev/fd/2/../../../tmp/run.log",
        "/root/x/../../tmp/run.log",
        "/data/x/../../tmp/run.log",
        // Round 6: a name looks nothing up in a directory that the user cannot search (as a
        // user's command line, `EACCES`; measured on the model's host as its first user).
        "/root/../tmp/run.log",
        "/root/./run.log",
        "/var/cache/ldconfig/../../../tmp/run.log",
        "/etc/ssl/private/../../../tmp/run.log",
        "/var/spool/cron/crontabs/../../../../tmp/run.log",
        "/proc/1/fd/../../../tmp/run.log",
        // Another process's `fdinfo` (Linux 6.8; 5.15 searched it: line WQA DECISIONS 68).
        "/proc/1/fdinfo/../../../tmp/run.log",
        "/proc/1/root/../../../tmp/run.log",
        "/proc/1/task/1/cwd/../../../../../tmp/run.log",
        // Round 7: the thread's directory is a link to a task of the process (`..` is in its
        // `task`), the 41st link is refused, another process's `map_files` and `exe` are
        // closed, and the model's host's Linux 5.15 has no `autogroup` (review r6, all run).
        "/proc/thread-self/../../../tmp/run.log",
        "/proc/thread-self/../../tmp/run.log",
        "/proc/thread-self/fd/../../../tmp/run.log",
        links_41.as_str(),
        root_links_42.as_str(),
        stdin_links_41.as_str(),
        "/proc/1/map_files/../../../tmp/run.log",
        "/proc/1/exe/../../../tmp/run.log",
        "/proc/self/autogroup",
        // Procfs's links to its entries (`/proc/net` is `self/net`; line WQA D34 review r3,
        // M-c): the system checks the folder through the link (`/proc/net/../..` is `/proc`,
        // which has no `home`), and NCBI opens the name with its `..` taken from the words
        // (`/proc/cwd/run.log`, not there). Both give no file on the command line (LOSAT dev
        // 5d360f851b and NCBI BLAST+ 2.17.0 on Linux 5.15, 2026-11-30).
        "/proc/net/../../home/me/run.log",
        "/proc/net/../cwd/run.log",
        "/proc/mounts/../cwd/run.log",
    ] {
        assert!(
            matches!(target(Some(name)), Ok(DiagTarget::Stderr)),
            "{name}"
        );
    }
    // Case 2: a file of the run's directory (registered or in `/work`) is refused.
    for existing in [
        "s.fa",
        "./s.fa",
        " s.fa ",
        "s.fa/",
        "in/../s.fa",
        "in/q.fa",
        "/proc/self/cwd/s.fa",
        "Cargo.toml",
    ] {
        let reason = target(Some(existing)).err().expect("existing file refused");
        assert_eq!(
            reason,
            format!(
                "a -logfile file '{existing}' that is a file of the run's directory (LOSAT Web \
                 reads the run's files and writes none of them)"
            ),
            "{existing}"
        );
    }
    for name in [
        "/dev/stderr",
        "//dev/stderr",
        "/dev/./stderr",
        "/tmp/../dev/stderr",
        "/dev/stderr/",
        "/proc/self/root/dev/stderr",
    ] {
        assert!(
            matches!(target(Some(name)), Ok(DiagTarget::StderrFile)),
            "{name}"
        );
    }
    for name in [
        "//dev/null",
        "/dev/./null",
        "/tmp/../dev/null",
        "/dev/null/",
        "/dev/fd/2",
        "/dev/fd/1",
        "/dev/fd/0",
        "/dev/stdin",
        "/proc/self/fd/2",
        "/proc/thread-self/fd/1",
        "/dev/fd/../stderr",
        "/dev/fd/../stdout",
        "/dev/fd/../fd/2",
        "/dev/mqueue/q",
        "/dev/zero",
        "/proc/self/comm",
        "/proc/thread-self/comm",
        "/proc/self/oom_score_adj",
        "/proc/self/attr/current",
        // Procfs files that the user opens for writing in another process and in `/proc/sys`
        // (`PROCFS_FIXED`'s `w`): the system opens them, so the log goes nowhere (line WQA D34
        // review r3, L-d; before D34 these were unopened).
        "/proc/1/attr/current",
        "/proc/1/timerslack_ns",
        "/proc/sys/kernel/ns_last_pid",
        "/dev/random",
        "/dev/urandom",
        "/dev/ptmx",
        "//dev/ptmx",
        stdin_links_39.as_str(),
    ] {
        assert!(
            matches!(target(Some(name)), Ok(DiagTarget::Discard)),
            "{name}"
        );
    }
    // The devices whose writes fail (`FAILING_DEVICES`) and their spellings: a log whose writes
    // fail, as the command line's file of it, which notes the failure for the run's end (line RG-T
    // item W2i); no file of the run.
    for name in [
        "/dev/full",
        "//dev/full",
        "/dev/./full",
        "/proc/self/root/dev/full",
        "/dev/fuse",
        "/dev/net/tun",
        "//dev/net/tun",
    ] {
        let Ok(full) = target(Some(name)) else {
            panic!("{name}: opens");
        };
        assert!(matches!(full, DiagTarget::Stream(_)), "{name}");
        assert!(!full.write_failed(), "{name}: no post");
        // An empty post (a configuration load that posts nothing) makes no write.
        full.write_text(b"", &mut io::sink());
        assert!(!full.write_failed(), "{name}: an empty post");
        full.write_text(b"Warning: a post\n", &mut io::sink());
        assert!(full.write_failed(), "{name}: a failed post");
        assert_eq!(RunFiles::log_host_name(OsStr::new(name)), None, "{name}");
    }
    // Case 3 & 4: files made, with the command line's host name.
    let names = [
        ("run.log", "run.log"),
        ("logs/run.log", "logs/run.log"),
        ("in/run.log", "in/run.log"),
        ("src/run.log", "src/run.log"),
        ("./run.log", "run.log"),
        ("a/../run.log", "run.log"),
        ("/tmp/run.log", "/tmp/run.log"),
        ("/dev/stdout", "/dev/stdout"),
        ("//dev/stdout", "/dev/stdout"),
        ("/dev/stdout/", "/dev/stdout"),
        ("dev/stderr", "dev/stderr"),
        ("../run.log", "../run.log"),
        ("a/../../run.log", "../run.log"),
        ("../proc/self/fd/2", "../proc/self/fd/2"),
        ("newlog/", "newlog"),
        ("newlog//", "newlog"),
        ("run.log/", "run.log"),
        ("a/newb/", "a/newb"),
        ("/tmp/abs/run.log/", "/tmp/abs/run.log"),
        (" run.log", "run.log"),
        ("run.log ", "run.log"),
        (" logs/run.log", "logs/run.log"),
        ("/proc/self/cwd/run.log", "run.log"),
        // `..` after a folder of the run's process (`/proc/self/net`): the system's check of the
        // folder and NCBI's opened name, its `..` taken from the words, find one directory.
        (
            "/proc/self/net/../../../home/me/run.log",
            "/home/me/run.log",
        ),
        ("/proc/self/root/tmp/run.log", "/proc/self/root/tmp/run.log"),
        ("/home/me/run.log", "/home/me/run.log"),
        ("/home/me/logs/run.log", "/home/me/logs/run.log"),
        ("/var/tmp/run.log", "/var/tmp/run.log"),
        ("/dev/shm/run.log", "/dev/shm/run.log"),
        ("/run/lock/run.log", "/run/lock/run.log"),
        // Round 4.
        ("/var/lock/run.log", "/var/lock/run.log"),
        ("/var/run/lock/run.log", "/var/run/lock/run.log"),
        ("/var/crash/run.log", "/var/crash/run.log"),
        ("/var/run/../tmp/run.log", "/var/tmp/run.log"),
        ("/usr/../tmp/run.log", "/tmp/run.log"),
        ("/tmp/a/../run.log", "/tmp/run.log"),
        ("/dev/shm/a/run.log", "/dev/shm/a/run.log"),
        (component_255.as_str(), component_255.as_str()),
        (directory_4094.as_str(), "run.log"),
        (directory_4095.as_str(), "x/run.log"),
        // Round 5: a name climbs out of directories of root's that the model does not list,
        // which a user's command line passes (NCBI BLAST+ 2.17.0 writes the file; review 3).
        ("/etc/default/../../tmp/run.log", "/tmp/run.log"),
        ("/usr/include/../../tmp/run.log", "/tmp/run.log"),
        ("/usr/share/doc/../../../tmp/run.log", "/tmp/run.log"),
        (
            "/usr/lib/x86_64-linux-gnu/../../../tmp/run.log",
            "/tmp/run.log",
        ),
        ("/var/mail/../tmp/run.log", "/var/tmp/run.log"),
        ("/var/backups/../tmp/run.log", "/var/tmp/run.log"),
        ("/dev/disk/../../tmp/run.log", "/tmp/run.log"),
        ("/var/log/../../tmp/run.log", "/tmp/run.log"),
        ("/var/lock/../../tmp/run.log", "/tmp/run.log"),
        // Round 6: the directories around them, and a process's own descriptors, open to the
        // user.
        ("/var/cache/../../tmp/run.log", "/tmp/run.log"),
        ("/etc/ssl/../../tmp/run.log", "/tmp/run.log"),
        ("/proc/1/../../tmp/run.log", "/tmp/run.log"),
        ("/proc/self/fd/../../../tmp/run.log", "/tmp/run.log"),
        // Round 7: the model's host and its first user (review r6): the thread's `..` climbs
        // out of procfs, 40 links, a directory of the user's group `adm`, a directory at the
        // host's root, and places where the user writes.
        ("/proc/thread-self/../../../../tmp/run.log", "/tmp/run.log"),
        (links_40.as_str(), "/tmp/run.log"),
        (root_links_40.as_str(), root_links_40.as_str()),
        (
            "/var/log/unattended-upgrades/../../../tmp/run.log",
            "/tmp/run.log",
        ),
        ("/snap/../tmp/run.log", "/tmp/run.log"),
        ("/run/user/1000/run.log", "/run/user/1000/run.log"),
        ("/var/run/user/1000/run.log", "/var/run/user/1000/run.log"),
        ("/run/shm/run.log", "/run/shm/run.log"),
        ("/mnt/wsl/run.log", "/mnt/wsl/run.log"),
    ];
    // Each in a run of its own (names of one path share one file of a run's table).
    for (name, expected_host_name) in names {
        let one = Arc::new(Kept::with_registered(&registered));
        let run = RunFiles::receiver(one.clone());
        let log = run
            .log_target(Some(OsStr::new(name)))
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(matches!(log, DiagTarget::Stream(_)), "{name}");
        log.write_text(name.as_bytes(), &mut io::sink());
        drop(log);
        run.end().unwrap();
        assert_eq!(
            *one.files.lock().unwrap(),
            [(
                expected_host_name.as_bytes().to_vec(),
                name.as_bytes().to_vec()
            )],
            "{name}"
        );
    }
    // A target without a file hands nothing over.
    files.end().unwrap();
    assert!(kept.files.lock().unwrap().is_empty());
}

/// A name of 4 KB is read in time linear in its length (review 3 M1, line WQA's D11 round 5,
/// 2026-11-21: resolving each of its directories again from `/` took about a minute in LOSAT
/// Web's serial engine): the walk takes each component a few times, not once per directory
/// before it. The 2047 bytes that NCBI keeps of the first name made absolute are a directory of
/// it, so its messages stay on `cerr`; the second's `..` resolve before the cut, and it names a
/// file. Both as on the command line.
#[test]
fn a_long_log_name_is_read_in_linear_time() {
    let all_dirs: EntryLookup<'_> = &|path, cwd| inside_cwd(path, cwd).map(|_| Entry::Directory);
    let empty: EntryLookup<'_> = &|path, cwd| inside_cwd(path, cwd).map(|_| Entry::Missing);
    let deep = format!("{}run.log", "a/".repeat(2040));
    let up = format!("{}run.log", "../".repeat(1360));
    for (name, entry, is_file) in [
        (deep.clone(), all_dirs, false),
        (deep, empty, false),
        (up.clone(), empty, true),
    ] {
        assert!(name.len() < 4096);
        WALK_STEPS.with(|steps| steps.set(0));
        let started = std::time::Instant::now();
        let read = log_name(name.as_bytes(), Some(entry));
        assert_eq!(matches!(read, LogName::File { .. }), is_file);
        if is_file {
            assert!(matches!(read, LogName::File { name, .. } if name == up.as_bytes()));
        }
        let steps = WALK_STEPS.with(std::cell::Cell::get);
        assert!(steps < 6 * name.len(), "{steps} steps");
        assert!(started.elapsed() < std::time::Duration::from_secs(5));
    }
}

/// An output name of 4 KB in procfs is read in time linear in its length: each folder of its walk
/// is looked up in `PROCFS_FIXED` with the folders before it (line WQA D34 review r3, M-c), a
/// bounded work per folder, as procfs's paths are a few folders deep.
#[test]
fn a_long_output_name_in_procfs_is_read_in_linear_time() {
    let empty: EntryLookup<'_> = &|path, cwd| inside_cwd(path, cwd).map(|_| Entry::Missing);
    let name = format!("/proc/sys/net/ipv4/conf/all{}/x.asn", "/.".repeat(2030));
    assert!(name.len() < 4096);
    let started = std::time::Instant::now();
    assert_eq!(
        output_name(name.as_bytes(), empty),
        OutputName::Unopened(OpenFailure::NotFound)
    );
    assert!(started.elapsed() < std::time::Duration::from_secs(5));
}

/// The engine carries no list of the system's files (line WQA's D11, Q-D11 = B, 2026-11-21): a
/// name that climbs with `..` out of a file or out of a missing name in root's trees names a
/// file in LOSAT Web, where the command line on Linux refuses the path (`ENOTDIR`, `ENOENT`)
/// and writes the messages to its standard error (`/proc/self/status` too, a file of procfs
/// that a process does not write). docs/web/abi_v2.md and the manual state this difference,
/// so a change to it changes this test and those texts together. A file that the model knows
/// refuses the path as the command line does (`/dev/null`, `/proc/self/comm`).
#[test]
fn a_name_through_a_file_of_roots_names_a_file_as_documented() {
    let empty = |path: &[u8], cwd: &[u8]| inside_cwd(path, cwd).map(|_| Entry::Missing);
    for (name, expected_file) in [
        ("/etc/passwd/../../tmp/x", Some(b"/tmp/x".as_slice())),
        ("/etc/zzz/../../tmp/x", Some(b"/tmp/x".as_slice())),
        ("/usr/bin/ls/../../../tmp/x", Some(b"/tmp/x".as_slice())),
        (
            "/proc/self/status/../../../tmp/x",
            Some(b"/tmp/x".as_slice()),
        ),
        ("/dev/null/../../tmp/x", None),
        ("/proc/self/comm/../../../tmp/x", None),
    ] {
        match (log_name(name.as_bytes(), Some(&empty)), expected_file) {
            (LogName::File { name: got, .. }, Some(want)) => assert_eq!(got, want, "{name}"),
            (LogName::Unopened, None) => {}
            (other, _) => panic!("{name}: unexpected {other:?}"),
        }
    }
}

/// The file that is the standard error writes where `cerr` does (`TextPlace::StandardError`)
/// without writing through `write_to_file`, while remaining distinct from `DiagTarget::Stderr`
/// (`ncbi_app::Diag::is_cerr` is `false`; line WQA's sweep, D11, 2026-11-20).
#[test]
fn the_standard_error_file_writes_to_the_standard_error() {
    use crate::blastinput::ncbi_environment::TextPlace;
    let mut stderr = Vec::new();
    let file = DiagTarget::StderrFile;
    assert_eq!(file.place(), TextPlace::StandardError);
    file.write_text(b"posted\n", &mut stderr);
    file.write_to_file(b"error\n");
    assert_eq!(stderr, b"posted\n");
}

/// The names of `-export_search_strategy` of a receiver (LOSAT Web, line RG's F1w), read as the
/// command line on Linux opens them for writing, the name as typed (`RunFiles::strategy_target`),
/// on the host and as the user of the `-logfile` model, against the run's files (line RG item
/// F1w-r2: the view of `-logfile` and a tool's output, line WQA D19; here registered names, and
/// this test's working directory, the crate's, for `src` and `Cargo.toml`): a file of the run where
/// the user makes files, also in a folder of the run's files; NCBI's error where the command line
/// cannot open the name (a folder that the run's files do not have or that is a file of them, a
/// folder of them, a name ending in `/`, a name in a directory of root's, a component of 256
/// bytes); LOSAT Web's refusal of a file of the run's files; the standard output's refusal, no
/// file for the null device and the standard input, and LOSAT Web's refusal of the standard error,
/// of the devices whose writes fail or wait for a reader, and of procfs's and mqueue's files.
#[test]
fn a_strategy_name_is_read_as_the_command_line_opens_it_on_linux() {
    use StrategyTarget as T;
    // Registered names stand for the folders and files of the command line's directory (as in
    // `a_receiver_reads_a_log_name_as_the_command_line_on_linux`).
    let files = RunFiles::receiver(Arc::new(Kept::with_registered(&[
        "out/keep", "a/b/keep", "in/q.fa",
    ])));
    let target = |name: &str| named(files.strategy_target(OsStr::new(name), &[]));
    let file = |name: &str| strategy_file(name.as_bytes());
    let long_component = "a".repeat(256);
    let component_255 = "a".repeat(255);
    for (name, read) in [
        ("s.asn", file("s.asn")),
        ("out/s.asn", file("out/s.asn")),
        ("./s.asn", file("s.asn")),
        (" s.asn", file(" s.asn")),
        ("../s.asn", file("../s.asn")),
        ("a/b/../s.asn", file("a/s.asn")),
        ("a/s.asn", file("a/s.asn")),
        ("in/s.asn", file("in/s.asn")),
        ("in/../s.asn", file("s.asn")),
        ("src/s.asn", file("src/s.asn")),
        ("/tmp/s.asn", file("/tmp/s.asn")),
        ("/dev/shm/s.asn", file("/dev/shm/s.asn")),
        ("/var/lock/s.asn", file("/var/lock/s.asn")),
        // A `..` after a link steps back from the link's target (NCBI 2.17.0 blastp makes
        // `/tmp/s.asn` for `/var/run/../tmp/s.asn`; `/var/run` is `/run`).
        ("/var/run/../tmp/s.asn", file("/tmp/s.asn")),
        ("/var/lock/../shm/s.asn", file("/run/shm/s.asn")),
        ("/proc/self/root/../tmp/s.asn", file("/tmp/s.asn")),
        (
            "/proc/self/root/tmp/s.asn",
            file("/proc/self/root/tmp/s.asn"),
        ),
        ("/home/me/s.asn", file("/home/me/s.asn")),
        ("/proc/self/cwd/s.asn", file("s.asn")),
        ("/proc/self/cwd/out/s.asn", file("out/s.asn")),
        ("/proc/thread-self/cwd/s.asn", file("s.asn")),
        (component_255.as_str(), file(&component_255)),
        ("", T::Inaccessible),
        (".", T::Inaccessible),
        ("..", T::Inaccessible),
        ("out", T::Inaccessible),
        ("out/", T::Inaccessible),
        ("out/.", T::Inaccessible),
        ("in", T::Inaccessible),
        ("a/b", T::Inaccessible),
        ("src", T::Inaccessible),
        ("nodir/s.asn", T::Inaccessible),
        ("nodir/../s.asn", T::Inaccessible),
        ("a/c/../s.asn", T::Inaccessible),
        ("in/q.fa/s.asn", T::Inaccessible),
        ("in/q.fa/", T::Inaccessible),
        ("Cargo.toml/s.asn", T::Inaccessible),
        ("/proc/self/cwd/nodir/s.asn", T::Inaccessible),
        ("/tmp", T::Inaccessible),
        ("/tmp/", T::Inaccessible),
        ("/s.asn", T::Inaccessible),
        ("//s.asn", T::Inaccessible),
        ("/etc/s.asn", T::Inaccessible),
        ("/data/s.asn", T::Inaccessible),
        ("/root/s.asn", T::Inaccessible),
        ("/root/../tmp/s.asn", T::Inaccessible),
        ("/dev/s.asn", T::Inaccessible),
        ("/dev/kmsg", T::Inaccessible),
        ("/dev/null/", T::Inaccessible),
        ("/dev/null/s.asn", T::Inaccessible),
        ("/proc/self/status", T::Inaccessible),
        ("/proc/self/cwd", T::Inaccessible),
        ("/sys/s.asn", T::Inaccessible),
        (long_component.as_str(), T::Inaccessible),
        ("in/q.fa", T::Existing),
        ("./in/q.fa", T::Existing),
        ("a/../in/q.fa", T::Existing),
        ("/proc/self/cwd/in/q.fa", T::Existing),
        ("out/keep", T::Existing),
        ("Cargo.toml", T::Existing),
        ("/dev/stdout", T::StandardOutput),
        ("/dev/fd/1", T::StandardOutput),
        ("/proc/self/fd/1", T::StandardOutput),
        ("/proc/thread-self/fd/1", T::StandardOutput),
        ("/dev/null", T::Nowhere),
        ("//dev/null", T::Nowhere),
        ("/dev/zero", T::Nowhere),
        ("/dev/random", T::Nowhere),
        ("/dev/urandom", T::Nowhere),
        ("/dev/stdin", T::Nowhere),
        ("/proc/self/fd/0", T::Nowhere),
        ("/dev/stderr", T::System),
        ("/dev/fd/2", T::System),
        ("/dev/full", T::System),
        ("/dev/ptmx", T::System),
        ("/dev/fuse", T::System),
        ("/dev/net/tun", T::System),
        ("/proc/self/comm", T::System),
        ("/dev/mqueue/q", T::System),
    ] {
        assert_eq!(target(name), read, "{name:?}");
        // The *start*'s name of the file (`losat_web2_start`, before the run's files) is the run's.
        if let T::File(made) = &read {
            assert_eq!(
                RunFiles::output_host_name(OsStr::new(name)).as_deref(),
                Some(made.name()),
                "{name:?}"
            );
        }
    }
    // Without those folders, as in a new directory that holds only the run's other files, the
    // command line cannot open a name in them (NCBI's `File is not accessible`); the *start* still
    // names the file that a run with the folders makes.
    let bare = RunFiles::receiver(Arc::new(Kept::default()));
    for (name, made) in [
        ("out/s.asn", "out/s.asn"),
        ("a/b/../s.asn", "a/s.asn"),
        ("in/s.asn", "in/s.asn"),
        ("/proc/self/cwd/out/s.asn", "out/s.asn"),
    ] {
        assert_eq!(
            bare.strategy_target(OsStr::new(name), &[]),
            T::Inaccessible,
            "{name:?}"
        );
        assert_eq!(
            RunFiles::output_host_name(OsStr::new(name)),
            Some(made.as_bytes().to_vec()),
            "{name:?}"
        );
    }
    // A name that makes no file in any run's files has no name in the *start*.
    for name in [
        "",
        ".",
        "..",
        "s.asn/",
        "/tmp",
        "/etc/s.asn",
        "//s.asn",
        "/dev/null",
        "/dev/stdout",
        "/dev/stderr",
        "/dev/full",
        "/proc/self/comm",
        "/dev/mqueue/q",
    ] {
        assert_eq!(
            RunFiles::output_host_name(OsStr::new(name)),
            None,
            "{name:?}"
        );
    }
}

/// A strategy name against the run's files outside the working directory and the files that the
/// search reads (line RG item F1w-r2, as `outside_cwd_registered_files_are_seen_by_log_and_output_names`
/// and `read_files_refuse_matching_writes_without_creating_folders` read `-logfile` and `-out`): a
/// registered file outside the working directory is a file of the run (LOSAT Web's refusal, or the
/// refusal that names its option) and its folder is there; a file that the search reads, present or
/// missing, is LOSAT Web's refusal, without making its folder present.
#[test]
fn a_strategy_name_sees_registered_and_read_files_outside_the_view() {
    use StrategyTarget as T;
    let files = RunFiles::receiver(Arc::new(Kept {
        registered: vec![b"/data/q.fa".to_vec(), b"../up.fa".to_vec()],
        read: vec![b"tfp.pal".to_vec(), b"missing_sub/x.fa".to_vec()],
        ..Kept::default()
    }));
    let query = [RunFileName {
        option: "query",
        name: OsStr::new("/data/q.fa"),
    }];
    for (name, others, read) in [
        ("/data/q.fa", &[][..], T::Existing),
        ("/data/q.fa", &query[..], T::OtherFile("query")),
        ("/data/./q.fa", &query[..], T::OtherFile("query")),
        ("/data", &[], T::Inaccessible),
        ("/data/", &[], T::Inaccessible),
        ("/data/s.asn", &[], T::Inaccessible),
        ("/data/q.fa/s.asn", &[], T::Inaccessible),
        // `/data` is there, the folder of a registered file: a name may pass it on its way out.
        ("/data/../tmp/s.asn", &[], strategy_file(b"/tmp/s.asn")),
        ("../up.fa", &[], T::Existing),
        ("../s.asn", &[], strategy_file(b"../s.asn")),
        ("tfp.pal", &[], T::Existing),
        ("./tfp.pal", &[], T::Existing),
        ("tfp.pin", &[], strategy_file(b"tfp.pin")),
        ("missing_sub/x.fa", &[], T::Inaccessible),
        ("missing_sub/s.asn", &[], T::Inaccessible),
    ] {
        assert_eq!(
            named(files.strategy_target(OsStr::new(name), others)),
            read,
            "{name:?}"
        );
        // The *start* names each file that the run makes as the run does (`/tmp/s.asn` too,
        // though `/data` is no directory of the model's).
        if let T::File(made) = &read {
            assert_eq!(
                RunFiles::output_host_name(OsStr::new(name)).as_deref(),
                Some(made.name()),
                "{name:?}"
            );
        }
    }
}

/// `-logfile` and `-export_search_strategy` of one name with a `..` after a link are two files, as
/// on the command line (NCBI 2.17.0 blastp with both `/var/run/../tmp/X`: the log `/var/tmp/X`, as
/// NCBI reads `-logfile` lexically, and the strategy file `/tmp/X`, which the system opens as
/// typed, `/var/run` being `/run`): neither is the other's, each under its own name in the run and
/// in the *start*. Without the link, one name is one file (line WQA D37, NCBI 2.17.0 blastp
/// `-logfile L -export_search_strategy L`): the log, opened first, appends; the strategy file
/// empties it and writes from its start, and the file is the strategy file.
#[test]
fn a_log_and_a_strategy_of_one_name_after_a_link_are_two_files() {
    for (name, log_name, made) in [
        (
            "/var/run/../tmp/X",
            "/var/tmp/X",
            vec![
                (
                    "export_search_strategy",
                    "/tmp/X".to_string(),
                    "requests".to_string(),
                ),
                ("logfile", "/var/tmp/X".to_string(), "log\n".to_string()),
            ],
        ),
        (
            "/tmp/X",
            "/tmp/X",
            vec![(
                "export_search_strategy",
                "/tmp/X".to_string(),
                "requests".to_string(),
            )],
        ),
    ] {
        let labeled = Arc::new(Labeled::default());
        let files = RunFiles::receiver(labeled.clone());
        let Ok(log @ DiagTarget::Stream(_)) = files.log_target(Some(OsStr::new(name))) else {
            panic!("{name:?}: a -logfile file");
        };
        log.write_text(b"log\n", &mut io::sink());
        let StrategyTarget::File(file) = files.strategy_target(OsStr::new(name), &[]) else {
            panic!("{name:?}: a strategy file");
        };
        assert_eq!(file.name(), b"/tmp/X", "{name:?}");
        let mut strategy = files
            .open_file(&file, Opening::Create, RunFileOption::ExportSearchStrategy)
            .unwrap();
        strategy.write_all(b"requests").unwrap();
        drop(strategy);
        drop(log);
        files.end().unwrap();
        assert_eq!(labeled.files(), made, "{name:?}");
        assert_eq!(
            RunFiles::log_host_name(OsStr::new(name)).as_deref(),
            Some(log_name.as_bytes()),
            "{name:?}"
        );
    }
    assert_eq!(
        RunFiles::output_host_name(OsStr::new("/var/run/../tmp/X")),
        Some(b"/tmp/X".to_vec())
    );
}

/// One view of the run's files for every name that the run writes (line RG item F1w-r2): for a
/// name that NCBI's reading of `-logfile` takes as it is typed (no leading space, no final `/`, no
/// `..` after a link, none of NCBI's special names), the strategy file, the `-logfile` file and a
/// tool's output are each a new file of the run, no file (NCBI's error, the messages on the
/// standard error, a tool's open that fails), or LOSAT Web's refusal of a file of the run, in the
/// same run's files.
#[test]
fn a_strategy_name_a_log_name_and_an_output_name_are_one_reading() {
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Read {
        File,
        Unopened,
        Refused,
    }
    let kept = Arc::new(Kept {
        registered: ["out/keep", "a/b/keep", "in/q.fa", "/data/q.fa", "../up.fa"]
            .iter()
            .map(|name| name.as_bytes().to_vec())
            .collect(),
        read: vec![b"tfp.pal".to_vec()],
        out_read: vec![b"tfp.pal".to_vec()],
        ..Kept::default()
    });
    let run_files = RunFiles::receiver(kept);
    let open_files = OpenFiles::new(&run_files);
    for name in [
        "s.asn",
        "./s.asn",
        "out/s.asn",
        "a/b/../s.asn",
        "a/../s.asn",
        "in/s.asn",
        "src/s.asn",
        "../s.asn",
        "/proc/self/cwd/out/s.asn",
        "/tmp/s.asn",
        "nodir/s.asn",
        "nodir/../s.asn",
        "a/c/../s.asn",
        "in/q.fa/s.asn",
        "Cargo.toml/s.asn",
        "/proc/self/cwd/nodir/s.asn",
        "out",
        "in",
        "a/b",
        "src",
        "/data",
        "/data/s.asn",
        "/etc/s.asn",
        "in/q.fa",
        "./in/q.fa",
        "a/../in/q.fa",
        "/proc/self/cwd/in/q.fa",
        "out/keep",
        "Cargo.toml",
        "/data/q.fa",
        "../up.fa",
        "tfp.pal",
        "./tfp.pal",
    ] {
        let strategy_target = run_files.strategy_target(OsStr::new(name), &[]);
        let strategy = match &strategy_target {
            StrategyTarget::File(_) => Read::File,
            StrategyTarget::Inaccessible => Read::Unopened,
            StrategyTarget::Existing => Read::Refused,
            other => panic!("{name:?}: strategy {other:?}"),
        };
        let log_target = run_files.log_target(Some(OsStr::new(name)));
        let log = match &log_target {
            Ok(DiagTarget::Stream(_)) => Read::File,
            Ok(DiagTarget::Stderr) => Read::Unopened,
            Err(_) => Read::Refused,
            Ok(_) => panic!("{name:?}: log target"),
        };
        // A file of both is the command line's one file, under one host name.
        if let (StrategyTarget::File(made), Read::File) = (&strategy_target, log) {
            assert_eq!(
                Some(made.name()),
                RunFiles::log_host_name(OsStr::new(name)).as_deref(),
                "{name:?}"
            );
        }
        let output = match open_files.create(name) {
            Ok(Created::File(_)) => Read::File,
            Err(Unopened) => Read::Unopened,
            Ok(Created::Refused(_)) => Read::Refused,
            Ok(Created::Stdout) => panic!("{name:?}: output Stdout"),
        };
        assert_eq!((strategy, log), (output, output), "{name:?}");
    }
}

/// A strategy name that is the file of an option whose file the search reads, as the system
/// resolves both (`-query`, `-subject` and `-window_masker_db` as typed), with either name
/// climbing more: LOSAT Web's refusal names the option. The standard input (`-`) is no file of the
/// run.
#[test]
fn a_strategy_name_of_another_file_of_the_run_names_its_option() {
    use StrategyTarget as T;
    let files = RunFiles::receiver(Arc::new(Kept::default()));
    let target = |name: &str, others: &[(&'static str, &str)]| {
        let others: Vec<RunFileName<'_>> = others
            .iter()
            .map(|&(option, name)| RunFileName {
                option,
                name: OsStr::new(name),
            })
            .collect();
        named(files.strategy_target(OsStr::new(name), &others))
    };
    let file = |name: &str| strategy_file(name.as_bytes());
    for (name, others, read) in [
        ("q.fa", vec![("query", "q.fa")], T::OtherFile("query")),
        ("./q.fa", vec![("query", "q.fa")], T::OtherFile("query")),
        (
            "/proc/self/cwd/q.fa",
            vec![("query", "q.fa")],
            T::OtherFile("query"),
        ),
        ("q.fa", vec![("query", "../x/../w/q.fa")], file("q.fa")),
        (
            "../w/q.fa",
            vec![("query", "../x/../w/q.fa")],
            T::OtherFile("query"),
        ),
        (
            "../../a/q.fa",
            vec![("query", "../../a/q.fa")],
            T::OtherFile("query"),
        ),
        (
            "../a/q.fa",
            vec![("query", "../../a/q.fa")],
            file("../a/q.fa"),
        ),
        ("q.fa.asn", vec![("query", "q.fa")], file("q.fa.asn")),
        (
            "/tmp/s.fa",
            vec![("query", "q.fa"), ("subject", "/tmp/s.fa")],
            T::OtherFile("subject"),
        ),
        ("./-", vec![("query", "-")], file("-")),
        (
            "wm.obinary",
            vec![("window_masker_db", "wm.obinary")],
            T::OtherFile("window_masker_db"),
        ),
    ] {
        assert_eq!(target(name, &others), read, "{name:?} {others:?}");
    }
}

/// A strategy name that is the file of `-logfile`, as NCBI reads the log's name (a leading space
/// and a final `/` dropped, `..` read as written), is one file with it (line WQA D37; NCBI 2.17.0
/// blastp `-logfile L -export_search_strategy L`): the log, opened first, appends; the strategy file
/// empties the file and writes from its start, so the file is the strategy file. Another file is
/// two files, and NCBI's special log names (`-`) make no file of the log.
#[test]
fn a_strategy_name_of_the_log_s_file_is_one_file_with_it() {
    let strategy = |name: &str| {
        (
            "export_search_strategy",
            name.to_string(),
            "requests".to_string(),
        )
    };
    for (log_name, name, made) in [
        ("run.log", "run.log", vec![strategy("run.log")]),
        (" run.log", "run.log", vec![strategy("run.log")]),
        ("logs/", "logs", vec![strategy("logs")]),
        ("../run.log", "../run.log", vec![strategy("../run.log")]),
        (
            "../run.log",
            "run.log",
            vec![
                strategy("run.log"),
                ("logfile", "../run.log".to_string(), "log\n".to_string()),
            ],
        ),
        ("-", "./-", vec![strategy("-")]),
    ] {
        let labeled = Arc::new(Labeled::default());
        let files = RunFiles::receiver(labeled.clone());
        let log = files.log_target(Some(OsStr::new(log_name))).unwrap();
        log.write_text(b"log\n", &mut io::sink());
        let StrategyTarget::File(file) = files.strategy_target(OsStr::new(name), &[]) else {
            panic!("{name:?}: a strategy file");
        };
        let mut opening = files
            .open_file(&file, Opening::Create, RunFileOption::ExportSearchStrategy)
            .unwrap();
        opening.write_all(b"requests").unwrap();
        drop(opening);
        drop(log);
        files.end().unwrap();
        assert_eq!(labeled.files(), made, "{log_name:?} {name:?}");
    }
}

/// The output file names of a receiver (`RunFiles::create`, `output_name`; line NP WW3a,
/// 2026-11-22): a file in the run's working directory, also in a folder that the run's directory
/// has; no file in a folder that it does not have or in a file of it, for a directory, a name in a
/// directory of root's or one past a directory that a user cannot search; the standard output's
/// names; the lost writes of the null device, of `/dev/zero`, of the random devices and of the
/// standard input (the null device of LOSAT Web's run), and the failed ones of `/dev/full`; the
/// names that LOSAT Web does not write (the standard error, the other devices that a user opens, the
/// files of procfs and the queues of `/dev/mqueue`) and an existing file of the run's directory,
/// which the command line empties; a file of that name outside the working directory where a user
/// makes files.
#[test]
fn a_receiver_reads_an_output_name_as_the_command_line_on_linux() {
    let entry = |path: &[u8], cwd: &[u8]| {
        inside_cwd(path, cwd).map(|rel| match rel {
            b"sub" | b"sub/deep" => Entry::Directory,
            b"in.fa" | b"sub/f" => Entry::File,
            _ => Entry::Missing,
        })
    };
    let name = |name: &str| output_name(name.as_bytes(), &entry);
    let long = "a".repeat(256);
    for (given, expected_host_name) in [
        ("c.counts", "c.counts"),
        (" c.counts", " c.counts"),
        ("./c.counts", "c.counts"),
        ("sub/c.counts", "sub/c.counts"),
        ("sub/deep/c.counts", "sub/deep/c.counts"),
        ("sub/../c.counts", "c.counts"),
        ("./sub/./c.counts", "sub/c.counts"),
        ("../c.counts", "../c.counts"),
        ("sub/../../c.counts", "../c.counts"),
        ("/proc/self/cwd/c.counts", "c.counts"),
        ("/tmp/c.counts", "/tmp/c.counts"),
        ("/home/me/c.counts", "/home/me/c.counts"),
        ("/etc/default/../../tmp/c.counts", "/tmp/c.counts"),
        ("/var/lock/c.counts", "/var/lock/c.counts"),
        ("/var/run/../tmp/c.counts", "/tmp/c.counts"),
        // `/proc/net` and `/proc/mounts` are links of procfs (`self/net`, `self/mounts`): `..`
        // after them is the run's process (line WQA D34 review r3, M-c).
        ("/proc/net/../cwd/c.counts", "c.counts"),
        ("/proc/thread-self/net/../cwd/c.counts", "c.counts"),
        ("/var/lock/../shm/c.counts", "/run/shm/c.counts"),
        ("/proc/self/root/../tmp/c.counts", "/tmp/c.counts"),
        (
            "/proc/self/root/tmp/c.counts",
            "/proc/self/root/tmp/c.counts",
        ),
    ] {
        match name(given) {
            OutputName::File { name: got, .. } => {
                assert_eq!(got, expected_host_name.as_bytes(), "{given:?}");
            }
            other => panic!("{given:?}: expected File, got {other:?}"),
        }
    }
    use OpenFailure::*;
    let unopened = OutputName::Unopened;
    let existing = |name: &str| OutputName::Existing {
        name: name.into(),
        key: ["\0", "0/", name].concat().into(),
    };
    for (given, expected) in [
        ("nodir/c.counts", unopened(NotFound)),
        ("nodir/../c.counts", unopened(NotFound)),
        ("in.fa/c.counts", unopened(NotADirectory)),
        ("/proc/self/cwd/nodir/c.counts", unopened(NotFound)),
        ("sub", unopened(IsADirectory)),
        ("sub/", unopened(IsADirectory)),
        ("nosuch/", unopened(IsADirectory)),
        ("in.fa/", unopened(IsADirectory)),
        ("sub//", unopened(IsADirectory)),
        ("nodir/x/", unopened(NotFound)),
        ("in.fa/x/", unopened(NotADirectory)),
        (".", unopened(IsADirectory)),
        ("..", unopened(IsADirectory)),
        ("sub/..", unopened(IsADirectory)),
        ("/proc/self/cwd", unopened(IsADirectory)),
        ("/tmp", unopened(IsADirectory)),
        ("/c.counts", unopened(PermissionDenied)),
        ("/etc/c.counts", unopened(PermissionDenied)),
        ("/data/c.counts", unopened(NotFound)),
        ("/root/../tmp/c.counts", unopened(PermissionDenied)),
        ("/proc/self/status", unopened(PermissionDenied)),
        // Procfs makes no file: a name that it does not have is not found, one that it has and
        // the user does not write is refused, a directory of it is one (line WQA D34 review r1,
        // L3: the model's host's write-create open).
        ("/dev/fd/3", unopened(NotFound)),
        ("/proc/self/fd/9", unopened(NotFound)),
        ("/dev/fd/9/x", unopened(NotFound)),
        ("/proc/x.asn", unopened(NotFound)),
        ("/proc/x/y", unopened(NotFound)),
        ("/proc/self/nonexistent", unopened(NotFound)),
        ("/proc/self/attr/x", unopened(NotFound)),
        ("/proc/thread-self/x", unopened(NotFound)),
        ("/proc/1/x.asn", unopened(NotFound)),
        ("/proc/1/task/1/x", unopened(NotFound)),
        // A Linux without host state (line WQA DECISIONS 68): no process but the run's and init,
        // no thread of init but its own, no network interface but `lo`, no interrupt line, no
        // format registered with `binfmt_misc`, no kernel configuration.
        ("/proc/2", unopened(NotFound)),
        ("/proc/2/x.asn", unopened(NotFound)),
        ("/proc/2/fd/x", unopened(NotFound)),
        ("/proc/1/task/2/x", unopened(NotFound)),
        ("/proc/self/task/1/x", unopened(NotFound)),
        ("/proc/net/dev_snmp6/eth0", unopened(NotFound)),
        ("/proc/sys/net/ipv4/conf/eth0/x", unopened(NotFound)),
        ("/proc/net/dev_snmp6/lo", unopened(PermissionDenied)),
        ("/proc/sys/net/ipv4/conf/lo", unopened(IsADirectory)),
        ("/proc/irq/0/x", unopened(NotFound)),
        ("/proc/config.gz", unopened(NotFound)),
        (
            "/proc/sys/fs/binfmt_misc/WSLInterop",
            unopened(PermissionDenied),
        ),
        ("/proc/sys/fs/binfmt_misc/WSLInterop/x", unopened(NotFound)),
        // Such a folder is not there in the middle of the walk either, also before a `..` that
        // leaves it: a host that has it opens these names (line WQA DECISIONS 80, D34 review r4,
        // M1; the Known limits of the PR).
        ("/proc/2/../self/cwd/x", unopened(NotFound)),
        (
            "/proc/sys/net/ipv4/conf/eth0/../../../../../self/cwd/x",
            unopened(NotFound),
        ),
        // Below the directories of `/proc` and a process's `net` and `ns` (`PROCFS_FIXED`): a name
        // that procfs does not have is not found, one that it has and the user does not write is
        // refused, a file on the way is no folder (line WQA D34 review r2, M1).
        ("/proc/sys/x.asn", unopened(NotFound)),
        ("/proc/sys/kernel/x", unopened(NotFound)),
        ("/proc/sys/kernel/x/y", unopened(NotFound)),
        ("/proc/self/net/x", unopened(NotFound)),
        ("/proc/net/x", unopened(NotFound)),
        ("/proc/1/net/x", unopened(NotFound)),
        ("/proc/1/task/1/net/x", unopened(NotFound)),
        ("/proc/self/ns/x", unopened(NotFound)),
        ("/proc/1/ns/x/y", unopened(NotFound)),
        ("/proc/self/map_files/x", unopened(NotFound)),
        ("/proc/sys/kernel/hostname", unopened(PermissionDenied)),
        ("/proc/net/dev", unopened(PermissionDenied)),
        ("/proc/self/net/dev", unopened(PermissionDenied)),
        ("/proc/1/net/dev", unopened(PermissionDenied)),
        ("/proc/thread-self/net/dev", unopened(PermissionDenied)),
        ("/proc/sys/kernel/hostname/y", unopened(NotADirectory)),
        ("/proc/sys/kernel/ns_last_pid", OutputName::Special),
        ("/proc/sys/kernel/ns_last_pid/x", unopened(NotADirectory)),
        ("/proc/sys/kernel", unopened(IsADirectory)),
        ("/proc/net/stat", unopened(IsADirectory)),
        // Procfs's links (r3, M-c): `..` after `/proc/net` is the run's process; `/proc/mounts`
        // and every file of procfs on the way are no folder, also before a `..`.
        ("/proc/net", unopened(IsADirectory)),
        ("/proc/net/../status", unopened(PermissionDenied)),
        ("/proc/net/../nosuch/x", unopened(NotFound)),
        ("/proc/net/../cwd/in.fa/x", unopened(NotADirectory)),
        ("/proc/net/../fd/1", OutputName::Stdout),
        ("/proc/mounts", unopened(PermissionDenied)),
        ("/proc/mounts/../x.asn", unopened(NotADirectory)),
        ("/proc/mounts/x", unopened(NotADirectory)),
        ("/proc/cpuinfo/../x.asn", unopened(NotADirectory)),
        ("/proc/self/status/../fd/1", unopened(NotADirectory)),
        // The run's links to its namespaces open for no writing (`EPERM`); another process's are
        // not followed (`EACCES`).
        ("/proc/self/ns/net", unopened(NotPermitted)),
        ("/proc/thread-self/ns/net", unopened(NotPermitted)),
        ("/proc/self/ns/net/x", unopened(NotADirectory)),
        ("/proc/1/ns/net", unopened(PermissionDenied)),
        ("/proc/1/ns/net/x", unopened(PermissionDenied)),
        ("/proc/1/task/1/ns/net", unopened(PermissionDenied)),
        // A folder that the user cannot search or follow refuses the names in it before procfs
        // tells a file from a folder: another process's links and `/proc/tty/driver` (r2, M1).
        ("/proc/1/cwd/x.asn", unopened(PermissionDenied)),
        ("/proc/1/exe/x.asn", unopened(PermissionDenied)),
        ("/proc/1/root/x.asn", unopened(PermissionDenied)),
        ("/proc/1/task/1/cwd/x.asn", unopened(PermissionDenied)),
        ("/proc/1/map_files/x", unopened(PermissionDenied)),
        ("/proc/tty/driver/x.asn", unopened(PermissionDenied)),
        ("/proc/tty/driver/x/y", unopened(PermissionDenied)),
        ("/proc/tty/driver", unopened(IsADirectory)),
        // Another file system in procfs (`binfmt_misc`) refuses the create of a name that it does
        // not have, finds no folder of that name and takes no name longer than `NAME_MAX`.
        ("/proc/sys/fs/binfmt_misc/x", unopened(PermissionDenied)),
        (
            "/proc/sys/fs/binfmt_misc/status",
            unopened(PermissionDenied),
        ),
        ("/proc/sys/fs/binfmt_misc/x/y", unopened(NotFound)),
        ("/proc/sys/fs/binfmt_misc/status/x", unopened(NotADirectory)),
        (
            format!("/proc/sys/fs/binfmt_misc/{long}").as_str(),
            unopened(NameTooLong),
        ),
        (format!("/proc/sys/{long}").as_str(), unopened(NotFound)),
        (format!("/proc/sys/{long}/x").as_str(), unopened(NotFound)),
        ("/proc/cpuinfo", unopened(PermissionDenied)),
        ("/proc/self/environ", unopened(PermissionDenied)),
        ("/proc/self/fdinfo/0", unopened(PermissionDenied)),
        ("/proc/1/fd/x", unopened(PermissionDenied)),
        ("/proc/1/fdinfo/x.asn", unopened(PermissionDenied)),
        ("/proc/1/task/1/fdinfo/x.asn", unopened(PermissionDenied)),
        ("/proc/1/fdinfo", unopened(IsADirectory)),
        // Files that the user opens for writing: the run's process's, also another's `attr`
        // and `timerslack_ns`; the run's `setgroups` refuses a user's open for writing.
        ("/proc/1/attr/current", OutputName::Special),
        ("/proc/1/task/1/attr/exec", OutputName::Special),
        ("/proc/1/timerslack_ns", OutputName::Special),
        ("/proc/self/timerslack_ns", OutputName::Special),
        ("/proc/self/mem", OutputName::Special),
        ("/proc/1/mem", unopened(PermissionDenied)),
        ("/proc/1/task/1/comm", unopened(PermissionDenied)),
        ("/proc/self/setgroups", unopened(PermissionDenied)),
        ("/proc/1/attr/current/x", unopened(NotADirectory)),
        ("/proc/self/fd", unopened(IsADirectory)),
        ("/proc/sys", unopened(IsADirectory)),
        ("/proc/1", unopened(IsADirectory)),
        ("/proc", unopened(IsADirectory)),
        ("/proc/self/status/x", unopened(NotADirectory)),
        ("/proc/cpuinfo/x", unopened(NotADirectory)),
        ("/proc/self/fd/0/x", unopened(NotADirectory)),
        ("/proc/cpuinfo/x/y", unopened(NotADirectory)),
        ("/proc/x/y/z", unopened(NotFound)),
        ("/sys/x.asn", unopened(PermissionDenied)),
        ("/dev/x.asn", unopened(PermissionDenied)),
        // A name in `/home` that no user makes is refused there; `/home` is a directory (L1).
        ("/home/x.asn", unopened(PermissionDenied)),
        ("/home", unopened(IsADirectory)),
        ("/home/", unopened(IsADirectory)),
        // The last component is looked up in a folder that the user cannot search, also before
        // a final `/`, `.` or `..` (L2).
        ("/root/x/", unopened(PermissionDenied)),
        ("/root/x//", unopened(PermissionDenied)),
        ("/root/.", unopened(PermissionDenied)),
        ("/root/..", unopened(PermissionDenied)),
        ("/root/", unopened(IsADirectory)),
        ("/etc/passwd/", unopened(IsADirectory)),
        ("/dev/kmsg", unopened(PermissionDenied)),
        ("", unopened(NotFound)),
        (long.as_str(), unopened(NameTooLong)),
        // A component longer than `NAME_MAX` fails where a file system looks it up, after the
        // folders before it; procfs takes any length; the last component before a final `/` is
        // not looked up (r2, L1).
        (format!("{long}/x").as_str(), unopened(NameTooLong)),
        (format!("sub/{long}").as_str(), unopened(NameTooLong)),
        (format!("nodir/{long}").as_str(), unopened(NotFound)),
        (format!("{long}/").as_str(), unopened(IsADirectory)),
        (format!("/root/{long}").as_str(), unopened(PermissionDenied)),
        (format!("in.fa/{long}").as_str(), unopened(NotADirectory)),
        (format!("/proc/{long}").as_str(), unopened(NotFound)),
        // Sysfs takes any length too (kernfs; its cgroup2 at `/sys/fs/cgroup` as well): a name
        // that it does not have in a directory of root's (line WQA D34 review r3, M-a).
        (format!("/sys/{long}").as_str(), unopened(PermissionDenied)),
        (
            format!("/sys/kernel/{long}").as_str(),
            unopened(PermissionDenied),
        ),
        (
            format!("/sys/fs/cgroup/{long}").as_str(),
            unopened(PermissionDenied),
        ),
        // No file system has a folder of such a name, so a name in it, also after a `..`, is not
        // found (Linux 5.15 and 6.8; line WQA DECISIONS 87, D34 review r5, M1); where a file
        // system limits names to `NAME_MAX` its lookup refuses it first.
        (format!("/sys/{long}/x").as_str(), unopened(NotFound)),
        (
            format!("/sys/{long}/../../tmp/x.asn").as_str(),
            unopened(NotFound),
        ),
        (
            format!("/sys/{}/../../tmp/x.asn", "a".repeat(1000)).as_str(),
            unopened(NotFound),
        ),
        (
            format!("/proc/{long}/../../tmp/x.asn").as_str(),
            unopened(NotFound),
        ),
        (
            format!("/tmp/{long}/../x.asn").as_str(),
            unopened(NameTooLong),
        ),
        (
            format!("/{long}/../tmp/x.asn").as_str(),
            unopened(NameTooLong),
        ),
        // A file system mounted in sysfs on every measured host that refuses such a name
        // (`PROCFS_FIXED`'s `s`: fusectl); a mount of one host only is that host's state, and
        // the name gets sysfs's answer (line WQA DECISIONS 80, D34 review r4, L2).
        (
            format!("/sys/fs/fuse/connections/{long}").as_str(),
            unopened(NameTooLong),
        ),
        (
            format!("/sys/fs/fuse/connections/{long}/x").as_str(),
            unopened(NameTooLong),
        ),
        (
            format!("/sys/fs/fuse/{long}").as_str(),
            unopened(PermissionDenied),
        ),
        (
            format!("/sys/kernel/security/{long}").as_str(),
            unopened(PermissionDenied),
        ),
        // The run's own binary runs (`ETXTBSY`); another process's `exe` is not followed (r3, M-b).
        ("/proc/self/exe", unopened(TextFileBusy)),
        ("/proc/thread-self/exe", unopened(TextFileBusy)),
        ("/proc/self/root/proc/self/exe", unopened(TextFileBusy)),
        ("/proc/self/exe/x", unopened(NotADirectory)),
        ("/proc/1/exe", unopened(PermissionDenied)),
        ("/proc/1/task/1/exe", unopened(PermissionDenied)),
        ("in.fa", existing("in.fa")),
        ("sub/f", existing("sub/f")),
        ("/proc/self/cwd/in.fa", existing("in.fa")),
        ("/dev/stdout", OutputName::Stdout),
        ("/dev/fd/1", OutputName::Stdout),
        ("/proc/self/fd/1", OutputName::Stdout),
        ("/proc/thread-self/fd/1", OutputName::Stdout),
        ("/dev/stdin", OutputName::Discard),
        ("/dev/null", OutputName::Discard),
        ("//dev/null", OutputName::Discard),
        ("/dev/zero", OutputName::Discard),
        ("/dev/urandom", OutputName::Discard),
        ("/dev/full", OutputName::Full),
        ("/dev/stderr", OutputName::StandardError),
        ("/dev/fd/2", OutputName::StandardError),
        ("/proc/self/fd/2", OutputName::StandardError),
        ("/dev/ptmx", OutputName::Special),
        ("/proc/self/comm", OutputName::Special),
        ("/dev/mqueue/q", OutputName::Special),
    ] {
        assert_eq!(name(given), expected, "{given:?}");
    }
}

/// `log_name` and `output_name` read the run's directory through one view (`run_entries`,
/// `run_entry`), covering both `/work` entries and registered search names (case 0-4, D19).
#[test]
fn log_and_output_names_share_the_runs_files_view() {
    let entry = |path: &[u8], cwd: &[u8]| {
        inside_cwd(path, cwd).map(|rel| match rel {
            b"db" | b"in" | b"a" => Entry::Directory,
            b"q.fa" | b"in/q.fa" | b"db/keep" | b".ncbirc" => Entry::File,
            _ => Entry::Missing,
        })
    };
    let check_file = |raw: &str, want: &str| match log_name(raw.as_bytes(), Some(&entry)) {
        LogName::File { name, .. } => assert_eq!(name, want.as_bytes(), "{raw:?}"),
        other => panic!("{raw:?}: expected File({want:?}), got {other:?}"),
    };
    // Case 0: folder absent or file as folder -> Unopened; folder present -> File.
    for raw in [
        "logs/run.log",
        "a/../logs/run.log",
        "q.fa/run.log",
        "in/q.fa/run.log",
        "nodir/../run.log",
        "/proc/self/cwd/logs/run.log",
    ] {
        assert_eq!(
            log_name(raw.as_bytes(), Some(&entry)),
            LogName::Unopened,
            "{raw:?}"
        );
    }
    check_file("db/run.log", "db/run.log");
    check_file("in/run.log", "in/run.log");
    check_file("a/../run.log", "run.log");
    // Case 1: folder of the run -> Unopened.
    for raw in ["db", "db/", "in", "in/", "a", "/proc/self/cwd/db"] {
        assert_eq!(
            log_name(raw.as_bytes(), Some(&entry)),
            LogName::Unopened,
            "{raw:?}"
        );
    }
    // Case 2: file of the run -> Existing.
    for raw in [
        "q.fa",
        "./q.fa",
        " q.fa",
        "q.fa/",
        "a/../q.fa",
        "in/q.fa",
        "db/keep",
        ".ncbirc",
        "/proc/self/cwd/q.fa",
    ] {
        assert_eq!(
            log_name(raw.as_bytes(), Some(&entry)),
            LogName::Existing,
            "{raw:?}"
        );
    }
    // Case 3: /dev/stdout -> Stdout; procfs fd/1 stays Nowhere.
    for raw in [
        "/dev/stdout",
        "//dev/stdout",
        "/dev/./stdout",
        "/dev/stdout/",
        "/tmp/../dev/stdout",
        "/proc/self/root/dev/stdout",
    ] {
        assert_eq!(
            log_name(raw.as_bytes(), Some(&entry)),
            LogName::Stdout,
            "{raw:?}"
        );
    }
    for raw in [
        "/dev/fd/1",
        "/proc/self/fd/1",
        "/proc/thread-self/fd/1",
        "/dev/fd/../stdout",
    ] {
        assert_eq!(
            log_name(raw.as_bytes(), Some(&entry)),
            LogName::Nowhere,
            "{raw:?}"
        );
    }
    // `RunFiles::log_host_name` (used by `losat_web2_start` without a run directory).
    for (raw, want) in [
        ("run.log", Some("run.log")),
        ("./run.log", Some("run.log")),
        (" run.log", Some("run.log")),
        ("logs/", Some("logs")),
        ("logs/run.log", Some("logs/run.log")),
        ("/proc/self/cwd/run.log", Some("run.log")),
        ("/etc/default/../../tmp/run.log", Some("/tmp/run.log")),
        // NCBI reads `-logfile` lexically (a `..` after a link is not the link's parent).
        ("/var/run/../tmp/run.log", Some("/var/tmp/run.log")),
        // A file that a run makes beside a registered `/data/q.fa` (`/data` is no directory of the
        // model's).
        ("/data/../tmp/run.log", Some("/tmp/run.log")),
        ("/dev/stdout", Some("/dev/stdout")),
        ("//dev/stdout", Some("/dev/stdout")),
        ("-", None),
        ("", None),
        ("/dev/null", None),
        (".", None),
        ("/dev/stderr", None),
        ("/dev/fd/2", None),
        ("/etc/run.log", None),
    ] {
        assert_eq!(
            RunFiles::log_host_name(OsStr::new(raw)).as_deref(),
            want.map(str::as_bytes),
            "{raw:?}"
        );
    }
    // Case 4: normalized relative names inside the working tree, NCBI's open path outside.
    check_file(" run.log", "run.log");
    check_file("logs/", "logs");
    check_file("./run.log", "run.log");
    check_file("/proc/self/cwd/run.log", "run.log");
    check_file("../x.log", "../x.log");
    check_file("a/../../x.log", "../x.log");
    check_file("/tmp/run.log", "/tmp/run.log");
    check_file("/etc/default/../../tmp/run.log", "/tmp/run.log");
    // Registered names resolved with `Walk` feed both `log_name` and `output_name`, inside and
    // outside the working directory.
    let receiver = Kept::with_registered(&[
        "./q.fa",
        "sub/../s.fa",
        "in/a.fa",
        "/abs/outside.fa",
        "../up.fa",
    ]);
    let resolved = run_entries(&receiver);
    let cwd1 = working_directory(b"q.fa");
    let cwd2 = working_directory(b"../up.fa");
    assert_eq!(run_entry(&resolved, &cwd1, &cwd1), Some(Entry::Directory));
    assert_eq!(
        run_entry(&resolved, &[cwd1.as_slice(), b"/q.fa"].concat(), &cwd1),
        Some(Entry::File)
    );
    assert_eq!(
        run_entry(&resolved, &[cwd1.as_slice(), b"/s.fa"].concat(), &cwd1),
        Some(Entry::File)
    );
    assert_eq!(
        run_entry(&resolved, &[cwd1.as_slice(), b"/in"].concat(), &cwd1),
        Some(Entry::Directory)
    );
    assert_eq!(
        run_entry(&resolved, &[cwd1.as_slice(), b"/in/a.fa"].concat(), &cwd1),
        Some(Entry::File)
    );
    assert_eq!(
        run_entry(&resolved, &[cwd1.as_slice(), b"/sub"].concat(), &cwd1),
        Some(Entry::Missing)
    );
    assert_eq!(
        run_entry(
            &resolved,
            &[cwd1.as_slice(), b"/outside.fa"].concat(),
            &cwd1
        ),
        Some(Entry::Missing)
    );
    assert_eq!(
        run_entry(&resolved, b"/abs/outside.fa", &cwd1),
        Some(Entry::File)
    );
    assert_eq!(run_entry(&resolved, b"/abs", &cwd1), Some(Entry::Directory));
    assert_eq!(run_entry(&resolved, b"/abs/other.log", &cwd1), None);
    assert_eq!(run_entry(&resolved, b"/\0/up.fa", &cwd2), Some(Entry::File));
    // Direct `log_name` and `output_name` checks with an entry holding outside keys.
    let outside_entry = |path: &[u8], cwd: &[u8]| run_entry(&resolved, path, cwd);
    assert_eq!(
        log_name(b"/abs/outside.fa", Some(&outside_entry)),
        LogName::Existing
    );
    assert_eq!(
        output_name(b"/abs/outside.fa", &outside_entry),
        OutputName::Existing {
            name: b"/abs/outside.fa".to_vec(),
            key: b"/abs/outside.fa".to_vec(),
        }
    );
    assert_eq!(log_name(b"/abs", Some(&outside_entry)), LogName::Unopened);
    assert_eq!(
        log_name(b"/abs/run.log", Some(&outside_entry)),
        LogName::Unopened
    );
    assert_eq!(
        log_name(b"../up.fa", Some(&outside_entry)),
        LogName::Existing
    );
    assert_eq!(
        output_name(b"../up.fa", &outside_entry),
        OutputName::Existing {
            name: b"../up.fa".to_vec(),
            key: [b"\0".as_slice(), b"1/up.fa"].concat(),
        }
    );
    assert!(matches!(
        log_name(b"../other.log", Some(&outside_entry)),
        LogName::File { ref name, .. } if name == b"../other.log"
    ));
    // Registered names also reach `OpenFiles::create` through the same view.
    let files = OpenFiles::new(&RunFiles::receiver(Arc::new(receiver)));
    assert!(matches!(files.create("q.fa"), Ok(Created::Refused(_))));
    assert!(matches!(files.create("in/a.fa"), Ok(Created::Refused(_))));
    assert_eq!(files.create("in").err(), Some(Unopened));
    assert!(matches!(files.create("in/out.txt"), Ok(Created::File(_))));
    assert!(matches!(
        files.log_target(Some(OsStr::new("/dev/stdout"))),
        Ok(ToolLog::Stdout)
    ));
    assert!(matches!(
        files.log_target(Some(OsStr::new("/dev/fd/1"))),
        Ok(ToolLog::Target(DiagTarget::Discard))
    ));
    assert!(files.log_target(Some(OsStr::new("q.fa"))).is_err());
}

/// A receiver's output files (`OpenFiles::create`) in the working directory of this test (the
/// crate's): a new name is a file in memory, which goes to the receiver under its whole name when
/// the run's files end; a file of the directory is refused and a folder of it does not open, nor
/// does a name in a folder that it does not have; the standard output's name is the run's, the
/// null device's writes are lost and `/dev/full`'s fail. `Disk` makes the file on the file system.
#[test]
fn a_receiver_s_output_file_goes_to_the_receiver_when_the_run_ends() {
    let kept = Arc::new(Kept::default());
    let files = OpenFiles::new(&RunFiles::receiver(kept.clone()));
    let name = "ww3a-receiver-test.counts";
    assert!(!std::path::Path::new(name).exists());
    let Ok(Created::File(mut file)) = files.create(name) else {
        panic!("a file in memory");
    };
    file.write_all(b"counts ").unwrap();
    file.write_all(b"bytes").unwrap();
    file.flush().unwrap();
    drop(file);
    assert!(
        kept.files.lock().unwrap().is_empty(),
        "nothing before the run's files end"
    );
    assert!(matches!(
        files.create("Cargo.toml"),
        Ok(Created::Refused(_))
    ));
    assert_eq!(files.create("src").err(), Some(Unopened));
    assert_eq!(files.create("ww3a-no-such-folder/c").err(), Some(Unopened));
    assert!(matches!(files.create("/dev/stdout"), Ok(Created::Stdout)));
    let Ok(Created::File(mut null)) = files.create("/dev/null") else {
        panic!("the null device");
    };
    assert_eq!(null.write(b"lost").unwrap(), 4);
    let Ok(Created::File(mut full)) = files.create("/dev/full") else {
        panic!("/dev/full");
    };
    assert_eq!(
        full.write_all(b"x").unwrap_err().kind(),
        io::ErrorKind::StorageFull
    );
    // A `..` after a link steps back from the link's target: the file is `/tmp/...`.
    let Ok(Created::File(mut linked)) = files.create("/var/run/../tmp/ww3a-linked.counts") else {
        panic!("a file in memory");
    };
    linked.write_all(b"linked").unwrap();
    drop((null, full, linked, files));
    assert_eq!(
        *kept.files.lock().unwrap(),
        vec![
            (name.as_bytes().to_vec(), b"counts bytes".to_vec()),
            (b"/tmp/ww3a-linked.counts".to_vec(), b"linked".to_vec()),
        ],
        "two files, none of the devices"
    );
    assert!(!std::path::Path::new(name).exists(), "no file on the disk");
    // The command line's and the library's files are the file system's.
    let directory = crate::utils::test_dir::temp_dir().join(format!(
        "ww3a-disk-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&directory).unwrap();
    let path = directory.join("c.counts");
    let disk = OpenFiles::new(&RunFiles::Disk);
    let Ok(Created::File(mut file)) = disk.create(path.to_str().unwrap()) else {
        panic!("a file of the file system");
    };
    file.write_all(b"on disk").unwrap();
    drop(file);
    assert_eq!(std::fs::read(&path).unwrap(), b"on disk");
    assert_eq!(
        disk.create(directory.join("no/c.counts").to_str().unwrap())
            .err(),
        Some(Unopened)
    );
    std::fs::remove_dir_all(&directory).unwrap();
}

/// A receiver that takes its files as they are written (`FileReceiver::open`): the events of each
/// file in order, `open`, each write at its offset, each change of length, `end` (line NP WW3a,
/// D-WW3-6 and D-WW3-9).
#[derive(Default)]
struct Streamed(Arc<Mutex<Vec<String>>>);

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

/// A receiver that opens its files takes the bytes of an output file and of the file of
/// `-logfile` as they are written, each at its offset, and the files end when the run's files end
/// (the run's `OpenFiles` and every opening dropped), in the order they opened; the names that
/// open no file stay as they are. A receiver that does not open them gets each whole, and the
/// search's `RunFiles::log_target` keeps its file in memory (the files of a search, unchanged).
#[test]
fn a_receiver_that_opens_its_files_takes_them_as_they_are_written() {
    let streamed = Streamed::default();
    let events = streamed.0.clone();
    let files = OpenFiles::new(&RunFiles::receiver(Arc::new(streamed)));
    let Ok(Created::File(mut file)) = files.create("ww3a-streamed.counts") else {
        panic!("a streamed file");
    };
    file.write_all(b"one").unwrap();
    let Ok(ToolLog::Target(log)) = files.log_target(Some(OsStr::new("ww3a-streamed.log"))) else {
        panic!("a streamed log file");
    };
    assert!(matches!(log, DiagTarget::Stream(_)));
    assert_eq!(log.place(), Place::LogFile);
    log.write_text(b"message", &mut io::sink());
    file.write_all(b"two").unwrap();
    drop(file);
    assert!(matches!(files.create("/dev/stdout"), Ok(Created::Stdout)));
    assert_eq!(files.create("src").err(), Some(Unopened));
    assert!(matches!(
        files.log_target(Some(OsStr::new("-"))),
        Ok(ToolLog::Target(DiagTarget::Stderr))
    ));
    assert_eq!(events.lock().unwrap().len(), 5, "no end before the run's");
    drop((log, files));
    assert_eq!(
        *events.lock().unwrap(),
        [
            "ww3a-streamed.counts opened",
            "ww3a-streamed.counts @0 one",
            "ww3a-streamed.log opened",
            "ww3a-streamed.log @0 message",
            "ww3a-streamed.counts @3 two",
            "ww3a-streamed.counts end",
            "ww3a-streamed.log end",
        ]
    );
    assert!(!std::path::Path::new("ww3a-streamed.counts").exists());
    // The default: whole files, from memory, when the run's files end; a search's log too.
    let kept = Arc::new(Kept::default());
    let run = RunFiles::receiver(kept.clone());
    let Ok(log) = run.log_target(Some(OsStr::new("ww3a-kept.log"))) else {
        panic!("a kept log file");
    };
    log.write_text(b"message", &mut io::sink());
    drop(log);
    assert!(
        kept.files.lock().unwrap().is_empty(),
        "no file before the end"
    );
    run.end().unwrap();
    assert_eq!(
        *kept.files.lock().unwrap(),
        [(b"ww3a-kept.log".to_vec(), b"message".to_vec())]
    );
}

/// A run that opens one file twice (`-logfile x` and then `-out x`, or `./x`) has one file, which
/// the system shares between the openings (POSIX; NCBI BLAST+ 2.17.0 and LOSAT's command line on
/// Linux, line NP WW3a's review M2, D-WW3-9, 2026-11-23): the output's opening empties it and
/// writes from its own position, from 0, and the log's writes go to the file's end, so a message
/// posted before the output's bytes is written over and one posted after them follows them. The
/// receiver that streams gets the change of length and each write at its offset; the one that
/// takes files whole gets one file with the same bytes.
#[test]
fn a_file_opened_twice_is_one_file_with_the_system_s_offsets() {
    let streamed = Streamed::default();
    let events = streamed.0.clone();
    let files = OpenFiles::new(&RunFiles::receiver(Arc::new(streamed)));
    let Ok(ToolLog::Target(log)) = files.log_target(Some(OsStr::new("ww3a-twice.out"))) else {
        panic!("a streamed log file");
    };
    log.write_text(b"pass 1\n", &mut io::sink());
    let Ok(Created::File(mut out)) = files.create("./ww3a-twice.out") else {
        panic!("the same file");
    };
    log.write_text(b"pass 2\n", &mut io::sink());
    out.write_all(b"counts:").unwrap();
    out.write_all(b"0123456789").unwrap();
    log.write_text(b"done\n", &mut io::sink());
    drop((out, log, files));
    assert_eq!(
        *events.lock().unwrap(),
        [
            "ww3a-twice.out opened",
            "ww3a-twice.out @0 pass 1\n",
            "ww3a-twice.out length 0",
            "ww3a-twice.out @0 pass 2\n",
            "ww3a-twice.out @0 counts:",
            "ww3a-twice.out @7 0123456789",
            "ww3a-twice.out @17 done\n",
            "ww3a-twice.out end",
        ]
    );
    // Whole: the same bytes, once.
    let kept = Arc::new(Kept::default());
    let files = OpenFiles::new(&RunFiles::receiver(kept.clone()));
    let Ok(ToolLog::Target(log)) = files.log_target(Some(OsStr::new("ww3a-twice.out"))) else {
        panic!("a log file");
    };
    log.write_text(b"pass 1\n", &mut io::sink());
    let Ok(Created::File(mut out)) = files.create("ww3a-twice.out") else {
        panic!("the same file");
    };
    log.write_text(b"a long message\n", &mut io::sink());
    out.write_all(b"short").unwrap();
    drop((out, log, files));
    assert_eq!(
        *kept.files.lock().unwrap(),
        vec![(b"ww3a-twice.out".to_vec(), b"shortg message\n".to_vec())]
    );
}

/// The path that names one file of a run (`file_key`): every name of the same path in the
/// working directory, by the output's reading and by `-logfile`'s (which NCBI trims), and the
/// same place above the working directory whatever the name's depth; other places differ.
#[test]
fn the_names_of_one_path_are_one_file() {
    let out = |name: &str| output_key(name.as_bytes()).unwrap();
    let log = |name: &str| log_key(name.as_bytes()).unwrap();
    for same in ["./x", "sub/../x", "a/b/../../x", "/proc/self/cwd/x", ".//x"] {
        assert_eq!(out(same), out("x"), "{same}");
    }
    assert_eq!(log("x"), out("x"));
    assert_eq!(log(" ./x"), out("x"));
    assert_eq!(out("../x"), out("a/../../x"));
    assert_eq!(out("../../x"), out("../a/../../x"));
    assert_ne!(out("../x"), out("x"));
    assert_ne!(out("../x"), out("../../x"));
    assert_ne!(out("sub/x"), out("x"));
    assert_eq!(out("/tmp/x"), log("/tmp/x"));
    assert_eq!(out("/var/lock/x"), out("/run/lock/x"));
    assert_ne!(out("/tmp/x"), out("x"));
}

/// Registered search inputs outside the working directory (`run_entries`, `run_entry`; line WQA
/// D19 round R1): `log_target` and `OpenFiles::create` see them by `file_key` inside and outside
/// the working directory, treat their parent folders as present even where `directory_at` returns
/// `Directory::None` (`/data` for `/data/q.fa`), keep sibling paths under root directories
/// unopened (`/data/run.log`) and writable user directories open (`/tmp/run.log`, `../run.log`),
/// and ignore non-file directory placeholders (`.`, `..`, `/tmp`, `/`).
#[test]
fn outside_cwd_registered_files_are_seen_by_log_and_output_names() {
    let receiver = Arc::new(Kept::with_registered(&[
        "/tmp/q.fa",
        "../q.fa",
        "/home/me/q.fa",
        "/tmp/s.fa",
        "/data/q.fa",
        "/data/sub/a.fa",
        "../parent_dir/q.fa",
        "/var/lock/l.fa",
        ".",
        "..",
        "/tmp",
        "/",
    ]));
    let run_files = RunFiles::receiver(receiver.clone());
    let open_files = OpenFiles::new(&run_files);
    // Case 2 outside cwd: refused by both `log_target` and `OpenFiles::create`.
    for existing in [
        "/tmp/q.fa",
        "/tmp/x/../q.fa",
        "../q.fa",
        "./../q.fa",
        "/home/me/q.fa",
        "/tmp/s.fa",
        "/data/q.fa",
        "/data/sub/a.fa",
        "/run/lock/l.fa",
        "/var/lock/l.fa",
    ] {
        assert!(
            run_files.log_target(Some(OsStr::new(existing))).is_err(),
            "log_target should refuse {existing:?}"
        );
        assert!(
            matches!(open_files.create(existing), Ok(Created::Refused(_))),
            "create should refuse {existing:?}"
        );
    }
    // Trailing slash on a registered outside file is stripped by NCBI's `log_file_name`, so
    // `log_target` refuses it too.
    assert!(run_files
        .log_target(Some(OsStr::new("/tmp/q.fa/")))
        .is_err());
    // Ancestor folders and file-as-folder paths outside cwd stay unopened (stderr / Unopened).
    for unopened in [
        "/data",
        "/data/",
        "/data/sub",
        "../parent_dir",
        "/tmp/q.fa/run.log",
        "/data/q.fa/run.log",
    ] {
        assert!(
            matches!(
                run_files.log_target(Some(OsStr::new(unopened))),
                Ok(DiagTarget::Stderr)
            ),
            "log_target should keep {unopened:?} on stderr"
        );
        assert_eq!(
            open_files.create(unopened).err(),
            Some(Unopened),
            "create should not open {unopened:?}"
        );
    }
    // Controls: sibling files in writable outside dirs and cwd open, also past the folder of a
    // registered file (`/data/../tmp/run.log`), each under the *start*'s name of it
    // (`log_host_name`); `/data/run.log` stays unopened because `/data` is outside `user_makes`.
    for (raw, want) in [
        ("/tmp/run.log", "/tmp/run.log"),
        ("../run.log", "../run.log"),
        ("run.log", "run.log"),
        ("/data/../tmp/run.log", "/tmp/run.log"),
    ] {
        assert!(
            matches!(
                run_files.log_target(Some(OsStr::new(raw))),
                Ok(DiagTarget::Stream(_))
            ),
            "log_target control {raw:?}"
        );
        assert_eq!(
            RunFiles::log_host_name(OsStr::new(raw)).as_deref(),
            Some(want.as_bytes()),
            "log_host_name control {raw:?}"
        );
        assert!(
            matches!(open_files.create(raw), Ok(Created::File(_))),
            "create control {raw:?}"
        );
    }
    assert!(matches!(
        run_files.log_target(Some(OsStr::new("/data/run.log"))),
        Ok(DiagTarget::Stderr)
    ));
    assert_eq!(open_files.create("/data/run.log").err(), Some(Unopened));
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6514-6515
    // NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:745-750
    // `CDirEntry::ConvertToOSPath` calls `NormalizePath` without following symlinks, turning
    // `/proc/self/cwd/../q.fa` into `/proc/self/q.fa`, which fails to open in procfs so NCBI
    // keeps messages on stderr and never opens `../q.fa`.
    assert!(matches!(
        run_files.log_target(Some(OsStr::new("/proc/self/cwd/../q.fa"))),
        Ok(DiagTarget::Stderr)
    ));
}

/// Missing input files listed in `FileReceiver::read_files` / `output_read_files` (line WQA D19
/// round R2) refuse `-logfile` / `-out` when `log_name` / `output_name` would otherwise create
/// that file, without making missing parent folders present.
#[test]
fn read_files_refuse_matching_writes_without_creating_folders() {
    let receiver = Arc::new(Kept::with_read_files(
        &["missing.fa", "missing_sub/x.fa", "ids.txt"],
        &["missing.fa"],
    ));
    let run_files = RunFiles::receiver(receiver);
    let open_files = OpenFiles::new(&run_files);

    // `-logfile` naming a missing read input (also via `./`) is refused.
    assert!(run_files
        .log_target(Some(OsStr::new("missing.fa")))
        .is_err());
    assert!(run_files
        .log_target(Some(OsStr::new("./missing.fa")))
        .is_err());
    assert!(run_files.log_target(Some(OsStr::new("ids.txt"))).is_err());

    // Missing parent folder of a missing input does NOT become present.
    assert!(matches!(
        run_files.log_target(Some(OsStr::new("missing_sub/run.log"))),
        Ok(DiagTarget::Stderr)
    ));
    assert!(matches!(
        run_files.log_target(Some(OsStr::new("missing_sub/x.fa"))),
        Ok(DiagTarget::Stderr)
    ));

    // `-out` refuses only `output_read_files` (`missing.fa`), not `ids.txt`.
    assert!(matches!(
        open_files.create("missing.fa"),
        Ok(Created::Refused(_))
    ));
    assert!(matches!(
        open_files.create("./missing.fa"),
        Ok(Created::Refused(_))
    ));
    assert!(matches!(open_files.create("ids.txt"), Ok(Created::File(_))));

    // `create` refuses the standard error, a device and a file of procfs too (line NP WW4c,
    // 2026-11-28), which LOSAT Web's check meets as the run does, through `create` (line NP WW4f).
    for name in ["missing.fa", "/dev/stderr", "/dev/fd/2", "/proc/self/comm"] {
        assert!(
            matches!(open_files.create(name), Ok(Created::Refused(_))),
            "{name}"
        );
    }
    for name in [
        "/dev/stdout",
        "/dev/null",
        "/dev/full",
        "new.out",
        "missing_sub/x.out",
    ] {
        assert!(
            !matches!(open_files.create(name), Ok(Created::Refused(_))),
            "{name}"
        );
    }
}

/// A receiver whose run writes its working directory through the file system (makeblastdb of
/// LOSAT Web, `FileReceiver::writes_working_directory`), taking its other files as they are
/// written (`Streamed`).
#[derive(Default)]
struct WritesDirectory(Streamed);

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

/// The `-logfile` of a run that writes its working directory (makeblastdb of LOSAT Web; line NP
/// WW4b1 R2, finding 1, 2026-11-28) follows the device model of docs/web/abi_v2.md §4, as
/// windowmasker's and blast_formatter's: the diagnostics' target and the log's own opening
/// (`OpenFiles::log_output`, makeblastdb's `AsOutputFile`) read the name through one owner
/// (`log_name`, `output_name`). The null device loses both; `/dev/stdout` and `/dev/stderr` are
/// the run's standard streams; `/dev/full` fails the log's writes for want of space; a file
/// outside the working directory (`/tmp/mk.log`) is a file of the run that the receiver takes as
/// it is written, the two openings appending to one file; a name in a folder that the directory
/// does not have and a folder leave the diagnostics on the standard error and do not open the
/// log; a device that LOSAT Web does not write is refused, in the run and in a check of the
/// words, before anything opens.
#[test]
fn a_run_that_writes_its_directory_opens_its_log_by_the_device_model() {
    let receiver = WritesDirectory::default();
    let events = receiver.0 .0.clone();
    let run_files = RunFiles::receiver(Arc::new(receiver));
    let files = OpenFiles::new(&run_files);
    let target = |name: &str| match files.log_target(Some(OsStr::new(name))) {
        Ok(ToolLog::Target(target)) => Some(target),
        Ok(ToolLog::Stdout) => None,
        Err(reason) => panic!("{name}: {reason}"),
    };
    let output = |name: &str| files.log_output(OsStr::new(name));
    // The null device and its spellings: nothing is written anywhere.
    for name in ["/dev/null", "//dev/null", "/dev/zero"] {
        assert!(
            matches!(output(name), Ok(LogOutput::File(OpenedFile::Discard))),
            "{name}"
        );
    }
    assert!(matches!(target("/dev/zero"), Some(DiagTarget::Discard)));
    // The standard streams.
    assert!(target("/dev/stdout").is_none());
    assert!(matches!(output("/dev/stdout"), Ok(LogOutput::Stdout)));
    assert!(matches!(output("/dev/fd/1"), Ok(LogOutput::Stdout)));
    assert!(matches!(
        target("/dev/stderr"),
        Some(DiagTarget::StderrFile)
    ));
    for name in ["/dev/stderr", "/dev/fd/2", "/proc/self/fd/2"] {
        assert!(matches!(output(name), Ok(LogOutput::Stderr)), "{name}");
    }
    // `/dev/full`: the log opens, and its writes fail as the system's.
    let Ok(LogOutput::File(mut full)) = output("/dev/full") else {
        panic!("/dev/full opens");
    };
    assert!(full.write_all(b"line\n").is_err());
    // Its diagnostics' target fails so too (line RG-T item W2i).
    let full = target("/dev/full").expect("a target");
    full.write_text(b"diagnostic\n", &mut io::sink());
    assert!(full.write_failed());
    // A file outside the working directory: one file of the run, the diagnostics' opening and
    // the log's appending to it in the order they write.
    let outside = "/tmp/ww4b1-r2-model-mk.log";
    let diagnostics = target(outside).expect("a file");
    assert!(matches!(diagnostics, DiagTarget::Stream(_)));
    let Ok(LogOutput::File(mut log)) = output(outside) else {
        panic!("{outside} opens");
    };
    diagnostics.write_text(b"diagnostic\n", &mut io::sink());
    log.write_all(b"log\n").unwrap();
    drop((diagnostics, log));
    assert!(!std::path::Path::new(outside).exists(), "not on the disk");
    // Names that do not open: the diagnostics stay on the standard error and the log does not
    // open (`src` is a folder of the crate's directory, the tests' working directory).
    for name in ["ww4b1-r2-nodir/mk.log", "src", "src/"] {
        assert!(matches!(target(name), Some(DiagTarget::Stderr)), "{name}");
        assert_eq!(output(name).err(), Some(Unopened), "{name}");
    }
    assert!(!std::path::Path::new("ww4b1-r2-nodir").exists());
    // A device that LOSAT Web does not write: refused by the run and by the check alike.
    for name in ["/dev/ptmx", "/proc/self/comm"] {
        assert!(matches!(output(name), Ok(LogOutput::Refused(_))), "{name}");
        assert!(
            run_files.refused_log_output(OsStr::new(name)).is_some(),
            "{name}"
        );
    }
    for name in [
        "/dev/null",
        "/dev/stdout",
        "/dev/stderr",
        "/dev/full",
        outside,
        "src",
    ] {
        assert_eq!(
            run_files.refused_log_output(OsStr::new(name)),
            None,
            "{name}"
        );
    }
    assert_eq!(
        RunFiles::Disk.refused_log_output(OsStr::new("/dev/ptmx")),
        None
    );
    // The run's files end when the run ends (`RunFiles::end`, as `api::tools::makeblastdb_call`
    // and `ncbi_app::run_app` call it).
    drop(files);
    run_files.end().unwrap();
    assert_eq!(
        *events.lock().unwrap(),
        [
            "/tmp/ww4b1-r2-model-mk.log opened",
            "/tmp/ww4b1-r2-model-mk.log @0 diagnostic\n",
            "/tmp/ww4b1-r2-model-mk.log @11 log\n",
            "/tmp/ww4b1-r2-model-mk.log end",
        ]
    );
}

/// A check of the words of a run that writes its working directory (`RunFiles::log_target`, the
/// `losat_web2_validate` of makeblastdb; line NP WW4b1 R2, finding 2, 2026-11-28) chooses the
/// diagnostics' target as the run does (`OpenFiles::log_target`), from the same reading of the
/// name, and makes nothing: a file of the directory that the run opens is a file of the run's
/// table (not made), a name in a missing folder and a folder leave the messages on the standard
/// error, as the run's opening does.
#[test]
fn a_check_of_a_run_that_writes_its_directory_chooses_the_run_s_target() {
    let run_files = RunFiles::receiver(Arc::new(WritesDirectory::default()));
    let checked = |name: &str| run_files.log_target(Some(OsStr::new(name))).unwrap();
    assert!(matches!(
        checked("ww4b1-r2-check.log"),
        DiagTarget::Stream(_)
    ));
    assert!(
        !std::path::Path::new("ww4b1-r2-check.log").exists(),
        "not made"
    );
    for name in ["ww4b1-r2-nodir/mk.log", "src", "src/"] {
        assert!(matches!(checked(name), DiagTarget::Stderr), "{name}");
    }
    assert!(matches!(checked("/dev/stderr"), DiagTarget::StderrFile));
    assert!(matches!(checked("/dev/null"), DiagTarget::Discard));
    assert!(matches!(
        checked("/tmp/ww4b1-r2-check.log"),
        DiagTarget::Stream(_)
    ));
}

/// A receiver that keeps each run file with the option it is labeled by (LOSAT Web's stream 8).
#[derive(Default)]
struct Labeled(Mutex<Vec<(&'static str, Vec<u8>, Vec<u8>)>>);

impl FileReceiver for Labeled {
    fn receive(&self, name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        panic!(
            "a file without its option: {}",
            String::from_utf8_lossy(name)
        );
    }

    fn receive_run_file(&self, option: RunFileOption, name: &[u8], bytes: &[u8]) -> io::Result<()> {
        self.0
            .lock()
            .unwrap()
            .push((option.name(), name.to_vec(), bytes.to_vec()));
        Ok(())
    }
}

impl Labeled {
    /// The files received, as text.
    fn files(&self) -> Vec<(&'static str, String, String)> {
        self.0
            .lock()
            .unwrap()
            .iter()
            .map(|(option, name, bytes)| {
                (
                    *option,
                    String::from_utf8_lossy(name).into_owned(),
                    String::from_utf8_lossy(bytes).into_owned(),
                )
            })
            .collect()
    }
}

/// The run's file of a PSSM name (`RunFiles::pssm_target`).
fn pssm_file(files: &RunFiles, name: &str) -> RunFile {
    match files.pssm_target("out_pssm", OsStr::new(name)) {
        PssmTarget::File(file) => file,
        _ => panic!("{name}: a PSSM file"),
    }
}

/// A PSSM file that is the standard output or the standard
/// error is the run's file named `/dev/stdout` or `/dev/stderr` (as `-logfile /dev/stdout`), to
/// which every save appends, as the command line's pipe gets them; the *start* names it so
/// (`pssm_host_name`, where `output_host_name` has no file). A device or a file of procfs stays
/// LOSAT Web's refusal.
#[test]
fn a_pssm_file_of_a_standard_stream_is_the_run_s_file_of_the_stream() {
    let labeled = Arc::new(Labeled::default());
    let files = RunFiles::receiver(labeled.clone());
    let stream = |name: &str| match files.pssm_target("-out_pssm", OsStr::new(name)) {
        PssmTarget::Stream(file) => file,
        _ => panic!("{name}: a standard stream"),
    };
    for (name, file) in [
        ("/dev/stdout", "/dev/stdout"),
        ("/dev/fd/1", "/dev/stdout"),
        ("/proc/self/fd/1", "/dev/stdout"),
        ("/dev/stderr", "/dev/stderr"),
        ("/dev/fd/2", "/dev/stderr"),
    ] {
        assert_eq!(stream(name).name(), file.as_bytes(), "{name}");
        assert_eq!(
            RunFiles::pssm_host_name(OsStr::new(name)).as_deref(),
            Some(file.as_bytes()),
            "{name}"
        );
        assert_eq!(RunFiles::output_host_name(OsStr::new(name)), None, "{name}");
    }
    for save in [b"first".as_slice(), b" second"] {
        files
            .open_file(
                &stream("/dev/stdout"),
                Opening::Append,
                RunFileOption::OutPssm,
            )
            .unwrap()
            .write_all(save)
            .unwrap();
    }
    files.end().unwrap();
    assert_eq!(
        labeled.files(),
        [("out_pssm", "/dev/stdout".into(), "first second".into())]
    );
    assert!(matches!(
        files.pssm_target("-out_pssm", OsStr::new("/proc/self/comm")),
        PssmTarget::Refused(_)
    ));
    assert_eq!(
        RunFiles::pssm_host_name(OsStr::new("./s.asn")).as_deref(),
        Some(b"s.asn".as_slice())
    );
}

/// A receiver of a search of LOSAT Web whose queries are the file `query`, with a subject and a
/// list file in the folder `in`.
struct Queries {
    registered: Vec<Vec<u8>>,
    read: Vec<Vec<u8>>,
}

impl Queries {
    fn run_files(query: &str) -> RunFiles {
        RunFiles::receiver(Arc::new(Queries {
            registered: vec![query.into(), b"in/s.fa".to_vec()],
            read: vec![b"in/ids.txt".to_vec()],
        }))
    }
}

impl FileReceiver for Queries {
    fn receive(&self, _name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        Ok(())
    }

    fn registered_files(&self) -> &[Vec<u8>] {
        &self.registered
    }

    fn read_files(&self) -> &[Vec<u8>] {
        &self.read
    }

    fn query_files(&self) -> &[Vec<u8>] {
        &self.registered[..1]
    }
}

/// A PSSM file may have the name of a file that the run reads (`-query`, a list): NCBI BLAST+
/// 2.17.0 removes the file and makes a new one for the PSSM, and reads what it has open on from the
/// removed file. It is the run's file of the path, under the command line's name, whichever way the
/// name is typed. The other files of the run still refuse such a name (`OpenFiles::create`,
/// `RunFiles::strategy_target`).
#[test]
fn a_pssm_file_takes_the_name_of_a_file_that_the_run_reads() {
    let files = Queries::run_files("q.fa");
    for (name, file) in [
        ("q.fa", "q.fa"),
        ("./q.fa", "q.fa"),
        ("in/../q.fa", "q.fa"),
        ("/proc/self/cwd/q.fa", "q.fa"),
        ("in/s.fa", "in/s.fa"),
    ] {
        let target = pssm_file(&files, name);
        assert_eq!(target.name(), file.as_bytes(), "{name}");
        assert_eq!(target, pssm_file(&files, file), "{name}");
        for option in [RunFileOption::OutPssm, RunFileOption::OutAsciiPssm] {
            assert_eq!(
                files.pssm_refusal(option, Path::new(name), false),
                None,
                "{name}"
            );
        }
        assert!(
            matches!(OpenFiles::new(&files).create(name), Ok(Created::Refused(_))),
            "{name}"
        );
        assert_eq!(
            files.strategy_target(OsStr::new(name), &[]),
            StrategyTarget::Existing,
            "{name}"
        );
    }
    // A list of the database's sequences, a file of the run's directory (`read_files`).
    assert_eq!(pssm_file(&files, "in/ids.txt").name(), b"in/ids.txt");
    assert_eq!(
        files.pssm_refusal(RunFileOption::OutPssm, Path::new("in/ids.txt"), false),
        None
    );
    assert_eq!(
        files.strategy_target(OsStr::new("in/ids.txt"), &[]),
        StrategyTarget::Existing
    );
}

/// The PSSM names that LOSAT Web refuses (`RunFiles::pssm_refusal`): with `-save_each_pssm` one
/// whose numbered file is the `-query` file, whatever its number; and a device or a file of procfs.
/// A numbered file may be another file that the run reads. The command line refuses none of them.
#[test]
fn a_numbered_pssm_file_that_is_the_query_file_is_refused() {
    let refusal = |query: &str, name: &str, save_each: bool| {
        Queries::run_files(query).pssm_refusal(RunFileOption::OutPssm, Path::new(name), save_each)
    };
    for (query, name, file) in [
        ("p.1", "p", "p.1"),
        ("p.2", "p", "p.2"),
        ("p.4294967295", "p", "p.4294967295"),
        ("in/p.1", "in/p", "in/p.1"),
        ("in/p.1", "./in/../in/p", "./in/../in/p.1"),
        ("./p.1", "p", "p.1"),
        ("p.asn.12", "p.asn", "p.asn.12"),
    ] {
        assert_eq!(
            refusal(query, name, true).as_deref(),
            Some(
                format!(
                    "an -out_pssm file '{name}' with -save_each_pssm, whose file '{file}' is the \
                     -query file (the command line writes it while it still reads the queries from \
                     it); give another -out_pssm name"
                )
                .as_str()
            ),
            "{query} {name}"
        );
        assert_eq!(refusal(query, name, false), None, "{query} {name}");
    }
    // No name of a numbered file, or another file's.
    for (query, name) in [
        ("p", "p"),
        ("p.0", "p"),
        ("p.01", "p"),
        ("p.+1", "p"),
        ("p.4294967296", "p"),
        ("p.fa", "p"),
        ("p.1.fa", "p"),
        ("p.1", "p.1"),
        ("p.1", "in/p"),
        ("in/p.1", "p"),
    ] {
        assert_eq!(refusal(query, name, true), None, "{query} {name}");
    }
    // `-save_each_pssm`'s file `in/ids.txt.1` is a new file; `ids.1` is a list that the run reads.
    let list = RunFiles::receiver(Arc::new(Queries {
        registered: vec![b"q.fa".to_vec()],
        read: vec![b"ids.1".to_vec()],
    }));
    assert_eq!(
        list.pssm_refusal(RunFileOption::OutPssm, Path::new("ids"), true),
        None
    );
    assert_eq!(pssm_file(&list, "ids.1").name(), b"ids.1");
    // A file of procfs is refused under its own name; no numbered name is one.
    assert!(refusal("q.fa", "/proc/self/comm", false)
        .unwrap()
        .starts_with("an -out_pssm file '/proc/self/comm'"));
    assert_eq!(refusal("q.fa", "/proc/self/comm", true), None);
    assert!(refusal("q.fa", "/dev/mqueue/q", true).is_some());
    assert_eq!(
        RunFiles::Disk.pssm_refusal(RunFileOption::OutPssm, Path::new("p"), true),
        None
    );
}

/// A receiver of a psiblast run of LOSAT Web: `present` are the files that the run has, `files`
/// those that it opens or looks for of its databases, among other names.
struct Databases {
    present: Vec<Vec<u8>>,
    files: Vec<Vec<u8>>,
}

impl Databases {
    fn run_files(present: &[&str], files: &[&str]) -> RunFiles {
        let names = |names: &[&str]| names.iter().map(|&name| name.into()).collect();
        RunFiles::receiver(Arc::new(Databases {
            present: names(present),
            files: names(files),
        }))
    }
}

impl FileReceiver for Databases {
    fn receive(&self, _name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        Ok(())
    }

    fn registered_files(&self) -> &[Vec<u8>] {
        &self.present
    }

    fn database_files(&self) -> &[Vec<u8>] {
        &self.files
    }
}

/// LOSAT Web's refusal of the PSSM file `name` of `-out_ascii_pssm` that has the name of a file of
/// the run's databases or of the taxonomy database.
fn database_file_refusal(name: &str) -> String {
    format!(
        "an -out_ascii_pssm file '{name}' with the name of a file of the run's database or of the \
         taxonomy database (the command line may read the PSSM as that database); give another \
         -out_ascii_pssm name"
    )
}

/// A PSSM file named as a file that the run has of its databases or of one of their volumes is
/// refused (`is_database_file`), whichever way the name is typed, also one that the run does not
/// look for (`db.pog`, `vol/x.pos`). A name that no file has is a new file, as are all where the run
/// has no file; no numbered file of `-save_each_pssm` is one of the database's, and the command
/// line refuses none.
#[test]
fn a_pssm_file_that_is_a_database_file_is_refused() {
    let looked_for = [
        "db.pal",
        "db.pin",
        "db.phr",
        "db.psq",
        "in/../in/p.pin",
        "vol/x.psq",
        "ids.txt",
        "taxonomy4blast.sqlite3",
    ];
    let of_the_databases = [
        "db.pal",
        "db.phr",
        "db.pog",
        "db.pdb",
        "db.pdb-lock",
        "db.00.phr",
        "db.00.pin",
        "in/p.pin",
        "vol/x.psq",
        "vol/x.pos",
    ];
    let others = [
        "ids.txt",
        "taxonomy4blast.sqlite3",
        "db.asn",
        "db.nhr",
        "xdb.phr",
        "in/db.phr",
        "x.psq",
        "vol/x1.phr",
    ];
    let present = [&of_the_databases[..], &others].concat();
    let files = Databases::run_files(&present, &[&looked_for[..], &["db.00.pin"]].concat());
    let none_present = Databases::run_files(&[], &looked_for);
    let refusal = |files: &RunFiles, name: &str, save_each: bool| {
        files.pssm_refusal(RunFileOption::OutAsciiPssm, Path::new(name), save_each)
    };
    for name in of_the_databases.into_iter().chain([
        "./db.phr",
        "in/../db.phr",
        "/proc/self/cwd/db.phr",
        "./in/p.pin",
        "vol/../vol/x.psq",
    ]) {
        assert_eq!(
            refusal(&files, name, false),
            Some(database_file_refusal(name)),
            "{name}"
        );
        assert_eq!(refusal(&files, name, true), None, "{name}");
        assert_eq!(refusal(&RunFiles::Disk, name, false), None, "{name}");
        // The same file in a run without that database.
        let of_no_database = Databases::run_files(&present, &["other.pin"]);
        assert_eq!(refusal(&of_no_database, name, false), None, "{name}");
    }
    for name in of_the_databases {
        if !name.contains('/') {
            assert_eq!(refusal(&none_present, name, false), None, "{name}");
        }
    }
    // Files of the run that are none of the databases', and names that no file has: `db.pin` is
    // looked for and missing, `db.01.phr` is of no volume.
    for name in others.into_iter().chain([
        "db",
        "db.pin",
        "db.psq",
        "db.01.phr",
        "db.phr.1",
        "vol/x.phr",
        "in/p.phr",
    ]) {
        assert_eq!(refusal(&files, name, false), None, "{name}");
    }
}

/// A PSSM file named `taxdb.bti` or `taxdb.btd` is refused in every run, whichever way the name is
/// typed and in any folder: where the file is there and where it is not, in a run that looks for it
/// and in one that has no database. No numbered file of `-save_each_pssm` has one of the two names,
/// NCBI's third taxonomy file is a file like any other, and the command line refuses none.
#[test]
fn a_pssm_file_with_a_name_of_the_taxonomy_database_is_refused_in_every_run() {
    let there = ["taxdb.bti", "taxdb.btd", "in/taxdb.bti", "in/taxdb.btd"];
    let runs = [
        Databases::run_files(&there, &["db.pin", "taxdb.bti"]),
        Databases::run_files(&there, &["db.pin"]),
        Databases::run_files(&there, &[]),
        Databases::run_files(&["in/q.fa"], &["db.pin", "taxdb.bti"]),
        Databases::run_files(&["in/q.fa"], &[]),
    ];
    let refusal = |files: &RunFiles, name: &str, save_each: bool| {
        files.pssm_refusal(RunFileOption::OutAsciiPssm, Path::new(name), save_each)
    };
    for (run, files) in runs.iter().enumerate() {
        for name in [
            "taxdb.bti",
            "taxdb.btd",
            "./taxdb.bti",
            "in/../taxdb.btd",
            "/proc/self/cwd/taxdb.bti",
            "in/taxdb.bti",
            "in/taxdb.btd",
        ] {
            let expected = Some(database_file_refusal(name));
            assert_eq!(refusal(files, name, false), expected, "{run}: {name}");
            assert_eq!(refusal(files, name, true), None, "{run}: {name}");
            assert_eq!(refusal(&RunFiles::Disk, name, false), None, "{name}");
        }
        for name in [
            "taxdb",
            "taxdb.bti.1",
            "taxdb.btd.asn",
            "mytaxdb.bti",
            "taxonomy4blast.sqlite3",
        ] {
            assert_eq!(refusal(files, name, false), None, "{run}: {name}");
        }
    }
}

/// A file beside a database's name is none of its files while the run has no file of the database
/// at that path: a stray `db.phr` of the working directory while the database lies in `dbs`.
#[test]
fn a_pssm_file_with_the_name_of_a_database_of_another_folder_is_a_file_of_the_run() {
    let files = Databases::run_files(
        &["db.phr", "dbs/db.phr", "dbs/db.pin"],
        &["db.pin", "db.pal", "dbs/db.pin", "dbs/db.phr"],
    );
    let refused = |name: &str| {
        files
            .pssm_refusal(RunFileOption::OutPssm, Path::new(name), false)
            .is_some()
    };
    assert!(!refused("db.phr"));
    assert!(refused("dbs/db.phr"));
}

/// One path is one file of a run's table (line RG item F1w-r3; NCBI BLAST+ 2.17.0 and LOSAT's
/// command line, line RG item F1w-r3's probes): the log appends (`Opening::Append`, made first, never
/// emptied); a strategy file or a numbered PSSM file empties the file and writes from 0
/// (`Opening::Create`: a message appended before its bytes is written over, one after them follows
/// them); a PSSM file of version 0 removes the file of the name and makes another
/// (`Opening::Replace`: the log then writes to the removed file). The file is labeled by the
/// option whose opening made it or last emptied it, and given once, when the run's files end.
#[test]
fn one_path_is_one_file_of_the_run_s_table() {
    // `-logfile L -out_pssm L`: the PSSM file, the log's start message and later posts gone.
    let labeled = Arc::new(Labeled::default());
    let files = RunFiles::receiver(labeled.clone());
    let log = files.log_target(Some(OsStr::new("L"))).unwrap();
    log.write_text(b"start\n", &mut io::sink());
    let mut pssm = files
        .open_file(
            &pssm_file(&files, "L"),
            Opening::Replace,
            RunFileOption::OutPssm,
        )
        .unwrap();
    pssm.write_all(b"PSSM").unwrap();
    drop(pssm);
    log.write_text(b"late\n", &mut io::sink());
    drop(log);
    assert!(labeled.files().is_empty(), "no file before the run's end");
    files.end().unwrap();
    assert_eq!(labeled.files(), [("out_pssm", "L".into(), "PSSM".into())]);
    // Once: a second end gives nothing; a file opened after the end writes nowhere and fails.
    files.end().unwrap();
    let mut after = files
        .open_file(
            &pssm_file(&files, "M"),
            Opening::Create,
            RunFileOption::OutPssm,
        )
        .unwrap();
    let error = after.write_all(b"x").unwrap_err();
    assert_eq!(
        error.to_string(),
        "LOSAT's internal error: M was written after the run's files ended"
    );
    assert_eq!(labeled.files().len(), 1);

    // `-logfile L -export_search_strategy L` (TBLASTX): a warning appended before the strategy's
    // first write is written over, NCBI's error after it follows it.
    let labeled = Arc::new(Labeled::default());
    let files = RunFiles::receiver(labeled.clone());
    let log = files.log_target(Some(OsStr::new("L"))).unwrap();
    log.write_text(b"bad registry\n", &mut io::sink());
    let StrategyTarget::File(file) = files.strategy_target(OsStr::new("L"), &[]) else {
        panic!("a strategy file");
    };
    let mut strategy = files
        .open_file(&file, Opening::Create, RunFileOption::ExportSearchStrategy)
        .unwrap();
    log.write_text(b"warning\n", &mut io::sink());
    strategy.write_all(b"the strategy").unwrap();
    drop(strategy);
    log.write_text(b"error\n", &mut io::sink());
    drop(log);
    files.end().unwrap();
    assert_eq!(
        labeled.files(),
        [(
            "export_search_strategy",
            "L".into(),
            "the strategyerror\n".into()
        )]
    );

    // `-logfile E.1 -out_pssm E -save_each_pssm`: `E.1` emptied on its inode, the log's later
    // posts after the PSSM's bytes; `E.2` a file of its own; each in the order first closed.
    let labeled = Arc::new(Labeled::default());
    let files = RunFiles::receiver(labeled.clone());
    let log = files.log_target(Some(OsStr::new("E.1"))).unwrap();
    log.write_text(b"start\n", &mut io::sink());
    for (name, bytes) in [("E.1", "round 1"), ("E.2", "round 2")] {
        let mut pssm = files
            .open_file(
                &pssm_file(&files, name),
                Opening::Create,
                RunFileOption::OutPssm,
            )
            .unwrap();
        pssm.write_all(bytes.as_bytes()).unwrap();
    }
    log.write_text(b"late\n", &mut io::sink());
    drop(log);
    files.end().unwrap();
    assert_eq!(
        labeled.files(),
        [
            ("out_pssm", "E.1".into(), "round 1late\n".into()),
            ("out_pssm", "E.2".into(), "round 2".into()),
        ]
    );

    // `-out_pssm F -out_ascii_pssm F` of two queries: the last query's ASCII file, labeled by its
    // option, in the place of the path's first close.
    let labeled = Arc::new(Labeled::default());
    let files = RunFiles::receiver(labeled.clone());
    let log = files.log_target(Some(OsStr::new("run.log"))).unwrap();
    log.write_text(b"start\n", &mut io::sink());
    for (option, bytes) in [
        (RunFileOption::OutPssm, "pssm 1"),
        (RunFileOption::OutAsciiPssm, "ascii 1"),
        (RunFileOption::OutPssm, "pssm 2"),
        (RunFileOption::OutAsciiPssm, "ascii 2"),
    ] {
        let mut pssm = files
            .open_file(&pssm_file(&files, "./F"), Opening::Replace, option)
            .unwrap();
        pssm.write_all(bytes.as_bytes()).unwrap();
    }
    drop(log);
    files.end().unwrap();
    assert_eq!(
        labeled.files(),
        [
            ("out_ascii_pssm", "F".into(), "ascii 2".into()),
            ("logfile", "run.log".into(), "start\n".into()),
        ]
    );
}

/// A run's table lives while an opening of its files does: the files of a run whose `RunFiles`
/// went first (the other search of a run of two searches, whose strategy file no one keeps) take
/// their writes and end, given to the receiver, when the last opening closes.
#[test]
fn an_opening_keeps_its_run_s_table() {
    let labeled = Arc::new(Labeled::default());
    let files = RunFiles::receiver(labeled.clone());
    let StrategyTarget::File(file) = files.strategy_target(OsStr::new("s.asn"), &[]) else {
        panic!("a strategy file");
    };
    let mut strategy = files
        .open_file(&file, Opening::Create, RunFileOption::ExportSearchStrategy)
        .unwrap();
    drop(files);
    strategy.write_all(b"requests").unwrap();
    assert!(labeled.files().is_empty());
    drop(strategy);
    assert_eq!(
        labeled.files(),
        [("export_search_strategy", "s.asn".into(), "requests".into())]
    );
}

/// A receiver whose run writes its working directory, whose host gives a folder for the files
/// that the run makes outside it (makeblastdb of LOSAT Web, `FileReceiver::outside_directory`),
/// taking its other files as they are written (`Streamed`).
struct PlacesOutside(Streamed, std::path::PathBuf);

impl FileReceiver for PlacesOutside {
    fn receive(&self, name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        panic!("a whole file: {}", String::from_utf8_lossy(name));
    }

    fn open(&self, name: &[u8]) -> Option<Box<dyn FileStream>> {
        self.0.open(name)
    }

    fn writes_working_directory(&self) -> bool {
        true
    }

    fn outside_directory(&self) -> Option<std::path::PathBuf> {
        Some(self.1.clone())
    }
}

/// The folder of a database (makeblastdb of LOSAT Web; line NP WW4i, 2026-11-28): a receiver's
/// run answers the questions of `CreateDirectories` on the model of the other tools' outputs
/// (`OpenFiles::folder_is_directory`, `make_folder`, `folder_writable`; the tests' working
/// directory is LOSAT's, with `src` and `Cargo.toml`): the folders of the run's directory are the
/// file system's, those outside it the model's, `..` read as the system reads it (`nodir/..` and
/// `Cargo.toml/..` are no directory). Where the host gives a folder for the files outside the
/// directory, the files of a name whose folder is outside it where the user makes entries are
/// made in a folder of the host's, one per path (`../` and `src/../../` are one), and handed back
/// under their names, the host's folder left empty; a name of the directory, of root's folders,
/// of a folder that the system does not reach, and every name without the host's folder or on
/// `Disk` are not placed.
#[test]
fn a_run_answers_for_its_database_s_folder_and_places_its_files_outside() {
    let directory = OpenFiles::new(&RunFiles::receiver(Arc::new(WritesDirectory::default())));
    for (d, is_directory, made, writable) in [
        ("..", true, MadeFolder::Outside(true), true),
        ("../nosub", true, MadeFolder::Outside(true), true),
        (
            "src",
            true,
            MadeFolder::InRunDirectory(b"src".to_vec()),
            true,
        ),
        ("src/..", true, MadeFolder::Outside(true), true),
        (
            "nosub",
            false,
            MadeFolder::InRunDirectory(b"nosub".to_vec()),
            false,
        ),
        ("nosub/..", false, MadeFolder::Outside(true), false),
        ("Cargo.toml/..", false, MadeFolder::Outside(true), false),
        ("/tmp/ww4i-x", true, MadeFolder::Outside(true), true),
        ("/proc", true, MadeFolder::Outside(true), false),
        // Fusectl's mount point is a directory that every measured kernel makes, where a user
        // makes nothing: "You do not have write permissions" (line WQA D34 review r5, L4).
        (
            "/sys/fs/fuse/connections",
            true,
            MadeFolder::Outside(true),
            false,
        ),
        ("/etc/ww4i-x", false, MadeFolder::Outside(false), false),
        ("/work", false, MadeFolder::Outside(false), false),
    ] {
        let d = d.as_bytes();
        assert_eq!(
            directory.folder_is_directory(d),
            Some(is_directory),
            "{d:?}"
        );
        assert_eq!(directory.make_folder(d), Some(made), "{d:?}");
        assert_eq!(directory.folder_writable(d), Some(writable), "{d:?}");
        assert_eq!(OpenFiles::disk().folder_is_directory(d), None);
        assert_eq!(OpenFiles::disk().make_folder(d), None);
        assert_eq!(OpenFiles::disk().folder_writable(d), None);
    }
    assert_eq!(
        directory.place(b"../db", b"/db", false).unwrap(),
        None,
        "no host's folder"
    );
    assert_eq!(
        OpenFiles::disk().place(b"../db", b"/db", false).unwrap(),
        None
    );

    let tmp = crate::utils::test_dir::TempDir::unique("run-files-outside");
    let host = tmp.to_path_buf();
    let receiver = PlacesOutside(Streamed::default(), host.clone());
    let events = receiver.0 .0.clone();
    let files = OpenFiles::new(&RunFiles::receiver(Arc::new(receiver)));
    let placed = |name: &str| {
        files
            .place(name.as_bytes(), name.as_bytes(), false)
            .unwrap()
            .map(|path| String::from_utf8(path).unwrap())
    };
    // The host's folder of the index and the name in it, joined as the platform joins paths.
    let at = |index: usize, name: &str| {
        Some(
            host.join(index.to_string())
                .join(name)
                .to_str()
                .unwrap()
                .to_string(),
        )
    };
    for name in [
        "db",
        "src/db",
        "/proc/db",
        "nodir/../db",
        "/etc/ww4i-x/db",
        "../",
    ] {
        assert_eq!(placed(name), None, "{name}");
    }
    assert_eq!(placed("../db"), at(0, "db"));
    assert_eq!(placed("src/../../m"), at(0, "m"));
    assert_eq!(placed("/tmp/ww4i-x/db"), at(1, "db"));
    assert_eq!(placed("../nosub/db"), at(2, "db"));
    std::fs::write(host.join("0/db.pin"), b"p").unwrap();
    std::fs::write(host.join("0/m.gnd"), b"g").unwrap();
    std::fs::write(host.join("1/db.nal"), b"a").unwrap();
    std::fs::create_dir_all(host.join("1/v")).unwrap();
    std::fs::write(host.join("1/v/x"), b"x").unwrap();
    files.hand_back().unwrap();
    assert_eq!(
        std::fs::read_dir(&host).unwrap().count(),
        0,
        "the host's folder is empty"
    );
    drop(files);
    let written: Vec<String> = events
        .lock()
        .unwrap()
        .iter()
        .filter(|event| event.contains(" @"))
        .cloned()
        .collect();
    assert_eq!(
        written,
        [
            "../db.pin @0 p",
            "../m.gnd @0 g",
            "/tmp/ww4i-x/db.nal @0 a",
            "/tmp/ww4i-x/v/x @0 x"
        ]
    );

    // A file placed outside whose NCBI path exceeds `PATH_MAX` when the filename is appended must
    // return an error on hand_back rather than dropping the file silently, while still cleaning up
    // the host's folder. Also verify `check_disk_path` enforces Linux's `PATH_MAX` on NCBI's path
    // under `enter_disk_guard` (both placed and unplaced paths), while leaving `OpenFiles::disk`
    // untouched.
    let receiver = PlacesOutside(Streamed::default(), host.clone());
    let files = OpenFiles::new(&RunFiles::receiver(Arc::new(receiver)));
    let deep = format!("/tmp/{}db", format!("{}/", "a".repeat(200)).repeat(20));
    assert!(deep.len() < 4096);
    let placed_deep = files
        .place(deep.as_bytes(), deep.as_bytes(), false)
        .unwrap()
        .unwrap();
    let placed_dir = std::path::Path::new(std::str::from_utf8(&placed_deep).unwrap())
        .parent()
        .unwrap();
    {
        let _guard = files.enter_disk_guard();
        assert!(check_disk_path(&placed_dir.join("db.nin")).is_ok());
        let overflow_err = check_disk_path(&placed_dir.join("x".repeat(100))).unwrap_err();
        // `ENAMETOOLONG` where the platform has it (its raw OS error), the same text elsewhere.
        assert_eq!(overflow_err.to_string(), super::name_too_long().to_string());
        assert_eq!(
            overflow_err.raw_os_error(),
            super::name_too_long().raw_os_error()
        );
        let inside_overflow = format!("/work/{}db.nin", format!("{}/", "b".repeat(250)).repeat(17));
        assert!(check_disk_path(std::path::Path::new(&inside_overflow)).is_err());
    }
    assert!(check_disk_path(&placed_dir.join("x".repeat(100))).is_ok());
    std::fs::write(placed_dir.join("x".repeat(100)), b"overflow").unwrap();
    let err = files.hand_back().unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
    assert_eq!(
        std::fs::read_dir(&host).unwrap().count(),
        0,
        "the host's folder is empty even after hand_back error"
    );

    // Browser 2-byte boundary: typed `../X` is 2 bytes longer than NCBI's `/X`, so when `/X.00.nin`
    // is 4095 bytes (< PATH_MAX) while `../X.00.nin` is 4097 bytes (>= PATH_MAX), both
    // `check_disk_path` and `hand_back` check NCBI's path and succeed.
    let receiver = PlacesOutside(Streamed::default(), host.clone());
    let events = receiver.0 .0.clone();
    let files = OpenFiles::new(&RunFiles::receiver(Arc::new(receiver)));
    let dirs = format!(
        "{}{}/",
        format!("{}/", "d".repeat(250)).repeat(15),
        "e".repeat(200)
    );
    let tail_len = 4087 - dirs.len();
    let rel_x = format!("{dirs}{}", "n".repeat(tail_len));
    assert_eq!(rel_x.len(), 4087);
    let typed_db = format!("../{rel_x}");
    let ncbi_db = format!("/{rel_x}");
    assert_eq!(ncbi_db.len(), 4088);
    let placed_boundary = files
        .place(typed_db.as_bytes(), ncbi_db.as_bytes(), false)
        .unwrap()
        .unwrap();
    let placed_base = String::from_utf8(placed_boundary).unwrap();
    let ok_vol = format!("{placed_base}.00.nin");
    let too_long_lock = format!("{placed_base}.ndb-lock");
    {
        let _guard = files.enter_disk_guard();
        assert!(
            check_disk_path(std::path::Path::new(&ok_vol)).is_ok(),
            "NCBI path is 4095 bytes (< 4096)"
        );
        assert!(
            check_disk_path(std::path::Path::new(&too_long_lock)).is_err(),
            "NCBI path is 4097 bytes (>= 4096)"
        );
    }
    std::fs::write(&ok_vol, b"ok").unwrap();
    files.hand_back().unwrap();
    drop(files);
    let handed: Vec<String> = events
        .lock()
        .unwrap()
        .iter()
        .filter(|event| event.contains(" @"))
        .cloned()
        .collect();
    assert_eq!(handed, [format!("../{rel_x}.00.nin @0 ok")]);
}

/// `web_adapter::run_makeblastdb` ends its `RunFiles` before returning (line RG item F1w-r3 R2),
/// even when the caller keeps its `RunFiles` bound in a variable rather than passing a temporary.
#[test]
fn run_makeblastdb_ends_its_files_before_returning() {
    let run = |words: &[&str], rf: &RunFiles| {
        let mut out = Vec::new();
        let mut err = Vec::new();
        crate::web_adapter::run_makeblastdb(words, rf, &mut io::empty(), &mut out, &mut err)
    };
    let receiver = WritesDirectory::default();
    let events = receiver.0 .0.clone();
    let run_files = RunFiles::receiver(Arc::new(receiver));
    let status = run(&["-logfile", "/tmp/pr1753-r2-mk.log", "-bogus"], &run_files);
    assert_ne!(status, 0);
    // The `-logfile` stream must already be ended before `run_files` is dropped.
    let recorded = events.lock().unwrap().clone();
    assert_eq!(
        recorded.first().map(String::as_str),
        Some("/tmp/pr1753-r2-mk.log opened")
    );
    assert!(
        recorded
            .iter()
            .any(|e| e.starts_with("/tmp/pr1753-r2-mk.log @")),
        "expected log writes: {recorded:?}"
    );
    assert_eq!(
        recorded.last().map(String::as_str),
        Some("/tmp/pr1753-r2-mk.log end")
    );
    assert!(!std::path::Path::new("/tmp/pr1753-r2-mk.log").exists());
    drop(run_files);

    // An early refusal from `open_logged` also ends `run_files` before returning.
    let refused_files = RunFiles::receiver(Arc::new(WritesDirectory::default()));
    assert_eq!(run(&["-logfile", "/dev/ptmx"], &refused_files), 1);
    let mut late = refused_files
        .open_file(
            &pssm_file(&refused_files, "late"),
            Opening::Create,
            RunFileOption::OutPssm,
        )
        .unwrap();
    let error = late.write_all(b"x").unwrap_err();
    assert_eq!(
        error.to_string(),
        "LOSAT's internal error: late was written after the run's files ended"
    );
}

/// `RunFiles::end` ends streamed files in open order even while openings are still alive, and a
/// later write through any still-open handle fails (line RG item F1w-r3 R2).
#[test]
fn end_ends_streamed_files_in_open_order_and_rejects_late_writes() {
    let streamed = Streamed::default();
    let events = streamed.0.clone();
    let run_files = RunFiles::receiver(Arc::new(streamed));
    let files = OpenFiles::new(&run_files);
    let Ok(Created::File(mut first)) = files.create("pr1753-r2-first.out") else {
        panic!("first streamed file");
    };
    let Ok(Created::File(mut second)) = files.create("pr1753-r2-second.out") else {
        panic!("second streamed file");
    };
    first.write_all(b"one").unwrap();
    second.write_all(b"two").unwrap();
    // Call `end()` while both openings are still alive.
    run_files.end().unwrap();
    let after_end = events.lock().unwrap().clone();
    assert_eq!(
        after_end,
        [
            "pr1753-r2-first.out opened",
            "pr1753-r2-second.out opened",
            "pr1753-r2-first.out @0 one",
            "pr1753-r2-second.out @0 two",
            "pr1753-r2-first.out end",
            "pr1753-r2-second.out end",
        ]
    );
    // Late writes through the still-open handles fail with LOSAT's internal error.
    let err1 = first.write_all(b"late1").unwrap_err();
    assert_eq!(
        err1.to_string(),
        "LOSAT's internal error: pr1753-r2-first.out was written after the run's files ended"
    );
    let err2 = second.write_all(b"late2").unwrap_err();
    assert_eq!(
        err2.to_string(),
        "LOSAT's internal error: pr1753-r2-second.out was written after the run's files ended"
    );
    // Dropping the handles afterwards emits no duplicate `end` events.
    drop((first, second, files, run_files));
    assert_eq!(*events.lock().unwrap(), after_end);
}

/// `Debug` for `SharedOpening` uses `try_lock()` so formatting an opening while its file's mutex
/// is held reports `"<locked>"` instead of deadlocking (line RG item F1w-r3 R2).
#[test]
fn shared_opening_debug_does_not_deadlock_while_locked() {
    let run_files = RunFiles::receiver(Arc::new(Labeled::default()));
    let opening = run_files
        .open_file(
            &pssm_file(&run_files, "L"),
            Opening::Create,
            RunFileOption::OutPssm,
        )
        .unwrap();
    let unlocked = format!("{opening:?}");
    assert!(unlocked.contains("name: \"L\""), "{unlocked}");
    let _guard = opening.file.lock().unwrap();
    let locked = format!("{opening:?}");
    assert!(locked.contains("name: \"<locked>\""), "{locked}");
}

/// The run's command line that a SAM `@PG` line writes (`OpenFiles::cmdline_args`): the command
/// line's process's arguments (`of_command_line`), LOSAT Web's `losat <program> ` and each word,
/// each followed by one space and as its bytes (`with_words`), none for a library call or a run
/// without words (`new`, `disk`) (line WUX, WUX-3 E2).
#[test]
fn a_run_s_command_line_is_the_process_s_the_web_s_words_or_none() {
    use std::ffi::OsString;
    let receiver = RunFiles::receiver(Arc::new(Kept::default()));
    assert_eq!(
        OpenFiles::new(&RunFiles::Disk)
            .of_command_line()
            .cmdline_args(),
        Some(crate::cli::command_line_bytes())
    );
    let words = ["-archive", "a b.asn", "-outfmt", "17 SQ", ""].map(OsString::from);
    assert_eq!(
        OpenFiles::new(&receiver)
            .with_words("blast_formatter", &words)
            .cmdline_args(),
        Some(b"losat blast_formatter -archive a b.asn -outfmt 17 SQ  ".to_vec())
    );
    assert_eq!(
        OpenFiles::new(&receiver)
            .with_words("windowmasker", &[])
            .cmdline_args(),
        Some(b"losat windowmasker ".to_vec())
    );
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStringExt;
        let raw = [OsString::from_vec(b"-out\xffx".to_vec())];
        assert_eq!(
            OpenFiles::new(&receiver)
                .with_words("blast_formatter", &raw)
                .cmdline_args(),
            Some(b"losat blast_formatter -out\xffx ".to_vec())
        );
    }
    assert_eq!(OpenFiles::new(&receiver).cmdline_args(), None);
    assert_eq!(OpenFiles::new(&RunFiles::Disk).cmdline_args(), None);
    assert_eq!(OpenFiles::disk().cmdline_args(), None);
}

// The -logfile check's question
// (`can_create`) has `create`'s answer and makes and empties nothing (an existing file is opened
// and closed). On `Disk`, on every platform: a new name, a missing folder, a file as a folder, a
// directory, a name ending in `/` (new and a file's), a name ending in `\` (Windows' separator, a
// plain name elsewhere), a file.
// For a `Receiver`: the names of `a_receiver_s_output_file_goes_to_the_receiver_when_the_run_ends`,
// of which the receiver gets no file from the questions.
#[test]
fn can_create_answers_as_create_without_making_or_emptying() {
    let dir = can_create_dir("losat-can-create");
    std::fs::create_dir_all(dir.join("d")).unwrap();
    std::fs::write(dir.join("f"), b"kept").unwrap();
    let at = |name: &str| std::ffi::OsString::from(format!("{}/{name}", dir.display()));
    assert_can_create_as_create(
        &dir,
        [
            at("new"),
            at("nodir/x"),
            at("f/x"),
            at("d"),
            at("new2/"),
            at("f/"),
            at("new3\\"),
            at("f"),
        ],
    );
    let _ = std::fs::remove_dir_all(&dir);
    let kept = Arc::new(Kept::default());
    let files = OpenFiles::new(&RunFiles::receiver(kept.clone()));
    for name in [
        "ww3a-can-create.counts",
        "Cargo.toml",
        "src",
        "ww3a-no-such-folder/c",
        "/dev/stdout",
        "/dev/null",
        "/dev/full",
        "/var/run/../tmp/ww3a-can-create.counts",
    ] {
        let other = OpenFiles::new(&RunFiles::receiver(Arc::new(Kept::default())));
        assert_eq!(
            files.can_create(name),
            other.create(name).map(drop),
            "{name}"
        );
    }
    drop(files);
    assert!(
        kept.files.lock().unwrap().is_empty(),
        "a question made a file"
    );
}

// As `can_create_answers_as_create_without_making_or_emptying`
// for the names of Unix's file modes and links: a read-only folder and file, links that point
// nowhere (in a folder that is there and in one that is not), a loop of links, a name longer than
// the file system's.
#[cfg(unix)]
#[test]
fn can_create_answers_as_create_for_modes_and_links() {
    use std::os::unix::fs::{symlink, PermissionsExt};
    let dir = can_create_dir("losat-can-create-unix");
    std::fs::create_dir_all(dir.join("ro")).unwrap();
    std::fs::write(dir.join("rofile"), b"kept").unwrap();
    std::fs::set_permissions(dir.join("ro"), std::fs::Permissions::from_mode(0o555)).unwrap();
    std::fs::set_permissions(dir.join("rofile"), std::fs::Permissions::from_mode(0o444)).unwrap();
    symlink(dir.join("made"), dir.join("to-made")).unwrap();
    symlink("nodir/x", dir.join("to-nodir")).unwrap();
    symlink("new/", dir.join("to-new-folder")).unwrap();
    symlink("loop", dir.join("loop")).unwrap();
    let at = |name: &str| std::ffi::OsString::from(format!("{}/{name}", dir.display()));
    let long = "x".repeat(256);
    assert_can_create_as_create(
        &dir,
        [
            at("ro/x"),
            at("rofile"),
            at("to-nodir"),
            at("to-new-folder"),
            at("to-made"),
            at("loop"),
            at(&long),
        ],
    );
    assert!(
        dir.join("made").exists(),
        "create follows the link that points nowhere"
    );
    std::fs::set_permissions(dir.join("ro"), std::fs::Permissions::from_mode(0o755)).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
}

// Linux's rule of sticky folders for an existing
// FIFO (`may_create_in_sticky`, fs/namei.c; sysctl `fs.protected_fifos`) from fake `stat`s, as a
// second user to own a FIFO is not there: (folder mode, folder owner, FIFO owner, process, level;
// `None`: an owner or a process that `stat` cannot tell from the FIFO's owner).
#[cfg(any(target_os = "linux", target_os = "android"))]
#[test]
fn the_rule_of_sticky_folders_refuses_a_fifo_as_linux() {
    for (mode, folder, fifo, fsuid, level, refused) in [
        (0o1777, Some(0), 2, Some(1), 1, true),
        (0o1777, Some(0), 2, Some(1), 0, false),
        (0o0777, Some(0), 2, Some(1), 2, false),
        (0o1777, Some(2), 2, Some(1), 2, false),
        (0o1777, Some(0), 1, Some(1), 2, false),
        (0o1777, Some(0), 2, Some(0), 1, true),
        (0o1770, Some(0), 2, Some(1), 1, false),
        (0o1770, Some(0), 2, Some(1), 2, true),
        (0o1707, Some(0), 2, Some(1), 1, true),
        (0o1755, Some(0), 2, Some(1), 2, false),
        (0o1777, None, 65534, Some(1), 1, true),
        (0o1777, None, 1, Some(1), 1, false),
        (0o1777, Some(0), 65534, None, 1, true),
        (0o1777, Some(65534), 65534, None, 1, false),
    ] {
        assert_eq!(
            sticky_rule_refuses_fifo(mode, folder, fifo, fsuid, level),
            refused,
            "{mode:o} {folder:?} {fifo} {fsuid:?} {level}"
        );
    }
}

// The rule's folder is the one that holds the FIFO after the links of
// the name's last part, and a FIFO of the user's own in a sticky folder everyone may write is one
// `create` opens: `can_create` says so without opening it, and so does the kernel's answer.
#[cfg(any(target_os = "linux", target_os = "android"))]
#[test]
fn a_fifo_of_one_s_own_in_a_sticky_folder_is_one_create_opens() {
    use std::os::unix::fs::{symlink, MetadataExt, PermissionsExt};
    let dir = can_create_dir("losat-can-create-sticky");
    std::fs::create_dir(dir.join("s")).unwrap();
    std::fs::set_permissions(dir.join("s"), std::fs::Permissions::from_mode(0o1777)).unwrap();
    rustix::fs::mknodat(
        rustix::fs::CWD,
        dir.join("s/p"),
        rustix::fs::FileType::Fifo,
        rustix::fs::Mode::from_raw_mode(0o666),
        0,
    )
    .unwrap();
    symlink("s/p", dir.join("l")).unwrap();
    symlink(dir.join("l"), dir.join("s/l2")).unwrap();
    for name in ["s/p", "l", "s/l2"] {
        let held = holding_folder(&dir.join(name)).unwrap();
        assert_eq!(held.mode() & 0o7777, 0o1777, "{name}");
        let at = std::ffi::OsString::from(format!("{}/{name}", dir.display()));
        assert_eq!(OpenFiles::disk().can_create(&at), Ok(()), "{name}");
        assert_eq!(kernel_sticky_answer(&dir.join(name)), Ok(()), "{name}");
    }
    assert_eq!(
        holding_folder(&dir.join("d-no-link")).unwrap().ino(),
        std::fs::metadata(&dir).unwrap().ino()
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// `kernel_sticky_answer` from the kernel's answers given
// (`kernel_sticky_answer_with`), as a FIFO of an owner that the user namespace does not map, in a
// sticky folder of another, is not there in a test: it asks one opening, with `O_DIRECTORY` (no
// other, such as one with access mode 3, which a security module may refuse where `create`'s
// opening is let through); its success (the rule let the FIFO open), `ENOTDIR` (the rule let it,
// Linux up to 6.3) and `EINVAL` (no answer, Linux 6.4 and later) count as opened, every other
// error (the rule's `EACCES`, a security module's `EPERM`, an error of the lookup) as not.
#[cfg(any(target_os = "linux", target_os = "android"))]
#[test]
fn the_kernel_s_answer_reads_its_openings() {
    use rustix::fs::OFlags;
    use rustix::io::Errno;
    let fifo = std::path::Path::new("dir/p");
    for (directory, answer) in [
        (Ok(()), Ok(())),
        (Err(Errno::NOTDIR), Ok(())),
        (Err(Errno::INVAL), Ok(())),
        (Err(Errno::ACCESS), Err(Unopened)),
        (Err(Errno::PERM), Err(Unopened)),
        (Err(Errno::NOENT), Err(Unopened)),
        (Err(Errno::NOMEM), Err(Unopened)),
    ] {
        let questions = std::cell::Cell::new(0);
        let got = kernel_sticky_answer_with(fifo, |path, access| {
            assert_eq!(path, fifo);
            assert_eq!(access, OFlags::WRONLY | OFlags::DIRECTORY);
            questions.set(questions.get() + 1);
            directory
        });
        assert_eq!(got, answer, "{directory:?}");
        assert_eq!(questions.get(), 1, "{directory:?}");
    }
}

// `system_can_create` of a file that is there and no FIFO from the answer of its opening that
// does not block (`existing_file_answer`), as a file under another process's lease or a device
// that another opening holds is not there in a test: its success, `EAGAIN` (a lease, which
// `create` waits to break) and `EBUSY` (a device that `create` waits for) count as opened; every
// error that `create` gets too (no right to write, a security module, a directory, a running
// program, a read-only file system, a file gone since the lookup) as not.
#[cfg(unix)]
#[test]
fn an_existing_file_s_answer_counts_the_waits_of_create_as_opens() {
    use rustix::io::Errno;
    for (opening, answer) in [
        (Ok(()), Ok(())),
        (Err(Errno::AGAIN), Ok(())),
        (Err(Errno::BUSY), Ok(())),
        (Err(Errno::ACCESS), Err(Unopened)),
        (Err(Errno::PERM), Err(Unopened)),
        (Err(Errno::ISDIR), Err(Unopened)),
        (Err(Errno::TXTBSY), Err(Unopened)),
        (Err(Errno::ROFS), Err(Unopened)),
        (Err(Errno::NOENT), Err(Unopened)),
    ] {
        assert_eq!(existing_file_answer(opening), answer, "{opening:?}");
    }
}

// The opening of `kernel_sticky_answer` on a FIFO of the user's own
// that a reader, then a writer, waits for in `open`: the one with `O_DIRECTORY` fails (`ENOTDIR`
// up to Linux 6.3, `EINVAL` since 6.4), the answer is that `create` opens the FIFO, and the one
// that waits still sleeps in the same `open` (as /proc shows it) until an opening for writing, or
// for reading, lets it go. The test waits for the waiting thread to sleep with `wait_for` (a
// minute at most; then it fails), which builds with `parallel` (every native test run has it).
#[cfg(all(any(target_os = "linux", target_os = "android"), feature = "parallel"))]
#[test]
fn the_kernel_s_answer_wakes_no_one_that_waits_for_the_fifo() {
    use rustix::fs::{Mode, OFlags};
    use rustix::io::Errno;
    let dir = can_create_dir("losat-can-create-waits");
    let fifo = dir.join("p");
    rustix::fs::mknodat(
        rustix::fs::CWD,
        &fifo,
        rustix::fs::FileType::Fifo,
        Mode::from_raw_mode(0o600),
        0,
    )
    .unwrap();
    for (side, waits, lets_go) in [
        ("reader", OFlags::RDONLY, OFlags::WRONLY | OFlags::NONBLOCK),
        ("writer", OFlags::WRONLY, OFlags::RDONLY | OFlags::NONBLOCK),
    ] {
        let name = std::ffi::CString::new(fifo.as_os_str().as_encoded_bytes()).unwrap();
        let (task_sender, task) = std::sync::mpsc::channel();
        let waiting = std::thread::spawn(move || {
            task_sender
                .send(std::fs::read_link("/proc/thread-self").unwrap())
                .unwrap();
            rustix::fs::open(name.as_c_str(), waits | OFlags::CLOEXEC, Mode::empty()).map(drop)
        });
        let task = std::path::Path::new("/proc").join(task.recv().unwrap());
        let call = std::cell::OnceCell::new();
        crate::utils::thread_wait_tests::wait_for(
            || sleeping_call(&task).is_some_and(|found| call.set(found).is_ok()),
            &format!("the {side} to wait in open"),
        );
        let call = call
            .into_inner()
            .expect("the call the waiting thread sleeps in");
        assert!(
            matches!(
                open_as_create(&fifo, OFlags::WRONLY | OFlags::DIRECTORY),
                Err(Errno::NOTDIR | Errno::INVAL)
            ),
            "{side}"
        );
        assert_eq!(kernel_sticky_answer(&fifo), Ok(()), "{side}");
        assert_eq!(sleeping_call(&task), Some(call), "the {side} was let go");
        drop(rustix::fs::open(&fifo, lets_go | OFlags::CLOEXEC, Mode::empty()).unwrap());
        assert_eq!(waiting.join().unwrap(), Ok(()), "{side}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The line of /proc's `syscall` file of the thread `task` (a /proc/<pid>/task/<tid> folder)
/// while it sleeps (`S` in its `stat`) in a system call, else `None`.
#[cfg(all(any(target_os = "linux", target_os = "android"), feature = "parallel"))]
fn sleeping_call(task: &std::path::Path) -> Option<String> {
    let stat = std::fs::read_to_string(task.join("stat")).ok()?;
    let state = stat.rsplit_once(')')?.1.split_whitespace().next()?;
    let call = std::fs::read_to_string(task.join("syscall")).ok()?;
    let number: i64 = call.split_whitespace().next()?.parse().ok()?;
    (state == "S" && number >= 0).then_some(call)
}

/// A fresh folder `<name>-<process id>` in the tests' temporary folder.
fn can_create_dir(name: &str) -> std::path::PathBuf {
    let dir = crate::utils::test_dir::temp_dir()
        .join(format!("{name}-{}", crate::utils::test_dir::process_id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Asserts, for each name of `names` in order, that `can_create` on `Disk` leaves the folder
/// `dir` as it was (its names and their files' bytes) and answers as `create` of the name.
fn assert_can_create_as_create(
    dir: &std::path::Path,
    names: impl IntoIterator<Item = std::ffi::OsString>,
) {
    let listing = || {
        let mut names: Vec<_> = std::fs::read_dir(dir)
            .unwrap()
            .map(|entry| {
                let entry = entry.unwrap();
                (entry.file_name(), std::fs::read(entry.path()).ok())
            })
            .collect();
        names.sort();
        names
    };
    let disk = OpenFiles::disk();
    for name in names {
        let before = listing();
        let asked = disk.can_create(&name);
        assert_eq!(listing(), before, "{name:?}");
        assert_eq!(asked, disk.create(&name).map(drop), "{name:?}");
    }
}
