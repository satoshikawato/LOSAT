//! `reserve_descriptors` on Linux, each test in a child process of its own, where no other test
//! opens a file: the table of open files grows at the call, not at the openings it made room for,
//! and the call leaves no descriptor open.

use std::fs::File;
use std::os::fd::AsRawFd;
use std::process::Command;

use super::reserve_descriptors;

/// The variable that makes the test binary run a test's body (`in_own_process`).
const CHILD: &str = "LOSAT_TEST_RESERVE_DESCRIPTORS_CHILD";

/// The size of the process's table of open files (`FDSize` of `/proc/self/status`).
fn table_size() -> usize {
    let status = std::fs::read_to_string("/proc/self/status").expect("/proc/self/status");
    status
        .lines()
        .find_map(|line| line.strip_prefix("FDSize:"))
        .expect("an FDSize line")
        .trim()
        .parse()
        .expect("a size")
}

/// The lowest free descriptor at or above `min` (a copy of standard input there, closed at once).
fn free_from(min: usize) -> usize {
    let min = i32::try_from(min).expect("a descriptor");
    let copy = rustix::io::fcntl_dupfd_cloexec(rustix::stdio::stdin(), min).expect("copy stdin");
    usize::try_from(copy.as_raw_fd()).expect("a descriptor")
}

/// Runs `body` where the variable `CHILD` is set, else runs the test `name` of this module alone in
/// a child process of this test binary, with the variable set.
fn in_own_process(name: &str, body: fn()) {
    if std::env::var_os(CHILD).is_some() {
        body();
        return;
    }
    let module = module_path!()
        .split_once("::")
        .map_or(module_path!(), |(_, path)| path);
    let output = Command::new(std::env::current_exe().expect("test binary"))
        .args([
            &format!("{module}::{name}"),
            "--exact",
            "--test-threads",
            "1",
        ])
        .env(CHILD, "1")
        .output()
        .expect("run the child");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success() && stdout.contains("1 passed"),
        "child {name}: {}\n{stdout}\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
}

// A search of 30 databases with 4 threads opened its 64th descriptor (a volume's header file) at
// its first report, after its threads started, and every thread waited about 100 ms there (ws
// p4ab row bnn30t4 of #2162): the openings that the call makes room for take the descriptors up to
// the first one past the table, and the table does not grow at them.
#[test]
fn the_table_grows_at_the_call_not_at_the_openings() {
    in_own_process("the_table_grows_at_the_call_not_at_the_openings", || {
        let size = table_size();
        let low = free_from(0);
        reserve_descriptors(0);
        assert_eq!(table_size(), size, "room for no file grows nothing");
        // Room for the openings from the lowest free descriptor to the first one past the table.
        let more = size + 1 - low;
        reserve_descriptors(more);
        let grown = table_size();
        assert!(
            grown > size,
            "the table of {size} grew at the call: {grown}"
        );
        assert_eq!(free_from(0), low, "the call left no descriptor open");
        assert_eq!(
            free_from(size),
            size,
            "the call left no descriptor open past the table"
        );
        let files: Vec<File> = (0..more)
            .map(|_| File::open("/dev/null").expect("/dev/null"))
            .collect();
        let last = files.iter().map(|file| file.as_raw_fd()).max();
        assert!(
            last.and_then(|fd| usize::try_from(fd).ok()) >= Some(size),
            "the openings reach past the table of {size}: {last:?}"
        );
        assert_eq!(table_size(), grown, "the openings grew no table");
    });
}

// Room asked past the limit of open files is room up to the limit: the call makes the table hold
// the last descriptor that the limit allows, and leaves it closed.
#[test]
fn the_room_stops_at_the_limit_of_open_files() {
    in_own_process("the_room_stops_at_the_limit_of_open_files", || {
        use rustix::process::{getrlimit, setrlimit, Resource, Rlimit};
        let size = table_size();
        let limit = getrlimit(Resource::Nofile);
        // The descriptors 0 to `size` are allowed: one past the table.
        let allowed = u64::try_from(size + 1).expect("a limit");
        setrlimit(
            Resource::Nofile,
            Rlimit {
                current: Some(allowed),
                maximum: limit.maximum,
            },
        )
        .expect("lower the limit of open files");
        reserve_descriptors(usize::MAX);
        assert!(
            table_size() > size,
            "the table of {size} holds the last allowed descriptor"
        );
        assert_eq!(
            free_from(size),
            size,
            "the call left the last allowed descriptor closed"
        );
    });
}
