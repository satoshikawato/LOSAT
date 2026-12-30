//! LOSAT_X_RPSVOLFLOW (class always, no LOSAT_X_REACH mark): rpsblast, rpstblastn and deltablast
//! (its CDD domain search) write the same report, messages and exit status with the units of all
//! volumes in one flow (`rps_search/engine/volume_flow.rs`, the default) as with
//! `LOSAT_X_RPSVOLFLOW=0`, one volume at a time, on 1, 2 and 16 threads: on a database of three
//! volumes, on one of five, and where a later volume's files or table fail or are refused, which
//! ends the run although the volume may open before the volumes before it are searched.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

mod temp_support;

fn tests_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// A directory of the test's own with the files of the three volumes of `rps_mini3v`
/// (`tests/db_search/rps/`), of `rps_cdd` and `rps_mini` (as those of version 5), of an alias file
/// over the five, and of `deltatest` (`tests/db_search/delta/`), removed at the end.
struct Databases(temp_support::TempPath);

impl Databases {
    fn new(stem: &str) -> Self {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "losat_rps_volume_flow_{stem}_{}_{nanos}",
            std::process::id()
        ));
        fs::create_dir_all(&dir).unwrap();
        let rps = tests_dir().join("db_search/rps");
        for entry in fs::read_dir(&rps).unwrap() {
            let name = entry.unwrap().file_name().into_string().unwrap();
            let plain = name.strip_suffix(".gz").filter(|plain| {
                ["rps_mini3v.", "rps_cdd.", "rps_mini."]
                    .iter()
                    .any(|stem| plain.starts_with(stem))
            });
            if let Some(plain) = plain {
                let mut bytes = Vec::new();
                flate2::read::GzDecoder::new(fs::File::open(rps.join(&name)).unwrap())
                    .read_to_end(&mut bytes)
                    .unwrap();
                fs::write(dir.join(plain), bytes).unwrap();
            }
        }
        for entry in fs::read_dir(tests_dir().join("db_search/delta")).unwrap() {
            let entry = entry.unwrap();
            let name = entry.file_name().into_string().unwrap();
            if name.starts_with("deltatest.") {
                fs::copy(entry.path(), dir.join(&name)).unwrap();
            }
        }
        fs::write(
            dir.join("five.pal"),
            "TITLE five\nDBLIST rps_mini3v.00 rps_mini3v.01 rps_mini3v.02 rps_cdd rps_mini\n",
        )
        .unwrap();
        Databases(temp_support::TempPath::new(dir))
    }

    /// Removes the file `name`.
    fn without(self, name: &str) -> Self {
        fs::remove_file(self.0.join(name)).unwrap();
        self
    }

    /// The `.aux` file `name` with the gap costs 10 and 1 in place of its own 11 and 1.
    fn with_other_costs(self, name: &str) -> Self {
        let path = self.0.join(name);
        let text = fs::read_to_string(&path).unwrap();
        let other = text.replacen("\n11\n1\n", "\n10\n1\n", 1);
        assert_ne!(text, other, "{name} has the gap costs 11 and 1");
        fs::write(&path, other).unwrap();
        self
    }

    /// The `.loo` file `name` with every hit that a cell of the table holds itself (a word of 1 to
    /// 3 hits) in a row that no profile has.
    fn with_bad_cells(self, name: &str) -> Self {
        let path = self.0.join(name);
        let mut table = fs::read(&path).unwrap();
        let mut bad = 0;
        // (The cells follow a header of 40 bytes: a count and three numbers each.)
        for cell in table[40..].chunks_exact_mut(16).take(1 << 15) {
            let count = i32::from_le_bytes(cell[..4].try_into().unwrap());
            if (1..=3).contains(&count) {
                for hit in cell[4..].chunks_exact_mut(4).take(count as usize) {
                    hit.copy_from_slice(&1_000_000i32.to_le_bytes());
                }
                bad += 1;
            }
        }
        assert!(bad > 0, "{name} has a word of 1 to 3 hits");
        fs::write(&path, table).unwrap();
        self
    }

    /// `losat words...` here, without LOSAT or NCBI variables (as `rps_pipeline.rs`'s helper;
    /// `LOSAT_BLASTX_WORKER_LOG` stays for a binary with the `blastx-worker-probe` feature).
    fn losat(&self, switch: Option<&str>, threads: &str, args: &str) -> Run {
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        for (name, _) in std::env::vars_os() {
            let text = name.to_string_lossy();
            if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
                || text.starts_with("NCBI_")
                || matches!(text.as_ref(), "BLASTDB" | "BATCH_SIZE" | "ARCHIVE_FORMAT")
            {
                command.env_remove(&name);
            }
        }
        let tests = tests_dir();
        command
            .env("NCBI_CONFIG_PATH", &*self.0)
            .env("BLASTDB", &*self.0)
            .current_dir(&*self.0)
            .args(
                args.split_whitespace()
                    .map(|word| word.replace("{TESTS}", tests.to_str().unwrap())),
            )
            .args(["-num_threads", threads]);
        if let Some(value) = switch {
            command.env("LOSAT_X_RPSVOLFLOW", value);
        }
        let output = command.output().expect("run losat");
        Run {
            status: output.status.code(),
            report: output.stdout,
            messages: String::from_utf8_lossy(&output.stderr).into_owned(),
        }
    }

    /// `losat args...` on 1, 2 and 16 threads, by default and with `LOSAT_X_RPSVOLFLOW=0`: six
    /// equal runs, of which one is returned.
    fn check(&self, args: &str) -> Run {
        let first = self.losat(Some("0"), "1", args);
        for threads in ["1", "2", "16"] {
            for switch in [None, Some("0")] {
                let run = self.losat(switch, threads, args);
                let case = format!("{args} -num_threads {threads}, the switch {switch:?}");
                assert_eq!(run.status, first.status, "{case}: {}", run.messages);
                assert_eq!(run.messages, first.messages, "{case}");
                assert!(run.report == first.report, "{case}: the report differs");
            }
        }
        first
    }
}

/// What a run wrote, and its exit status.
struct Run {
    status: Option<i32>,
    report: Vec<u8>,
    messages: String,
}

const RPSBLAST: &str = "rpsblast -query {TESTS}/fasta/rps/xoj.faa -evalue 10";
const RPSTBLASTN: &str = "rpstblastn -query {TESTS}/fasta/rps/tkcut570.fna -evalue 10";
const DELTABLAST: &str = "deltablast -db {TESTS}/db_search/delta/dbs \
                          -query {TESTS}/fasta/rps/q40.faa -evalue 10 -rpsdb";

/// LOSAT's refusal of a domain database of several volumes (`delta_hooks.rs`).
const SEVERAL_VOLUMES: &str = "a domain database of several volumes is not supported";

#[test]
fn reports_are_the_same_over_the_volumes_of_a_database() {
    let databases = Databases::new("reports");
    for database in ["rps_mini3v", "five"] {
        for options in ["", "-outfmt 6", "-comp_based_stats 0 -outfmt 11"] {
            for search in [
                format!("{RPSBLAST} -db {database} {options}"),
                format!("{RPSTBLASTN} -db {database} {options}"),
            ] {
                let run = databases.check(&search);
                assert_eq!(run.status, Some(0), "{search}: {}", run.messages);
                assert!(!run.report.is_empty(), "{search}: an empty report");
            }
        }
        let run = databases.check(&format!("{DELTABLAST} {database}"));
        assert_ne!(run.status, Some(0), "{database}");
        assert!(run.messages.contains(SEVERAL_VOLUMES), "{}", run.messages);
    }
    let run = databases.check(&format!("{DELTABLAST} deltatest"));
    assert_eq!(run.status, Some(0), "{}", run.messages);
    assert!(!run.report.is_empty(), "an empty report");
}

#[test]
fn a_later_volume_without_its_files_ends_the_run_as_one_volume_at_a_time() {
    let databases = Databases::new("files")
        .without("rps_mini3v.01.freq")
        .without("rps_mini3v.02.loo");
    for search in [RPSBLAST, RPSTBLASTN] {
        let run = databases.check(&format!("{search} -db rps_mini3v"));
        assert_ne!(run.status, Some(0), "{search}");
        assert!(run.messages.contains("rps_mini3v.01"), "{}", run.messages);
        assert!(!run.messages.contains("rps_mini3v.02"), "{}", run.messages);
    }
    databases.check(&format!("{DELTABLAST} rps_mini3v"));
}

#[test]
fn a_later_volume_with_other_gap_costs_is_refused_as_one_volume_at_a_time() {
    let databases = Databases::new("costs").with_other_costs("rps_mini3v.02.aux");
    for search in [RPSBLAST, RPSTBLASTN] {
        let run = databases.check(&format!("{search} -db rps_mini3v"));
        assert_ne!(run.status, Some(0), "{search}");
        assert!(run.messages.contains("gap costs"), "{}", run.messages);
    }
    databases.check(&format!("{DELTABLAST} rps_mini3v"));
}

// A hit outside the rows is met in the scan of a volume that may be searched ahead: its refusal
// comes at the volume's place among the volumes' errors.
#[test]
fn a_volume_with_bad_cells_is_refused_in_its_place() {
    const REFUSAL: &str = "names a position outside the profiles' rows";
    let last = Databases::new("last_cells").with_bad_cells("rps_mini3v.02.loo");
    let after_error = Databases::new("cells_after")
        .without("rps_mini3v.01.freq")
        .with_bad_cells("rps_mini3v.02.loo");
    let before_error = Databases::new("cells_before")
        .with_bad_cells("rps_mini3v.01.loo")
        .without("rps_mini3v.02.freq");
    for search in [RPSBLAST, RPSTBLASTN] {
        let search = format!("{search} -db rps_mini3v");
        for databases in [&last, &before_error] {
            let run = databases.check(&search);
            assert_eq!(run.status, Some(1), "{search}: {}", run.messages);
            assert!(run.messages.contains(REFUSAL), "{}", run.messages);
        }
        let run = after_error.check(&search);
        assert_ne!(run.status, Some(0), "{search}");
        assert!(run.messages.contains("rps_mini3v.01"), "{}", run.messages);
        assert!(!run.messages.contains(REFUSAL), "{}", run.messages);
    }
    last.check(&format!("{DELTABLAST} rps_mini3v"));
}
