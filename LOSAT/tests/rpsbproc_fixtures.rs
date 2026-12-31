//! `losat rpsbproc` against NCBI's rpsbproc 0.5.1 (the binary of the 2025-05-13 package; bioconda's
//! 0.5.1 on the BLAST+ 2.17.0 toolkit gave the same bytes): every case of
//! `tests/fixtures/rpsbproc/CASES.tsv` (README.md there: the archives are NCBI rpsblast and
//! rpstblastn 2.17.0 `-outfmt 11` and `-outfmt 5` of E. coli K-12 MG1655 proteins and genome pieces
//! against CDD v3.22, the data files are CDD v3.22 cut to the rows the archives reach). A `compare` case gives NCBI's standard output, standard
//! error and exit status (and the `-o` file `out.txt` and the `-logfile` file `log.txt`), a `linux`
//! case so on Linux, a `device` case so on Linux with a stream on a device that fails (a closed
//! pipe ends LOSAT with `BLAST failed to write output` and exit status 6 where SIGPIPE ends NCBI); a `refuse` case is refused by LOSAT
//! (exit 1, the
//! last line of standard error `Error: ... is not supported by LOSAT's rpsbproc...`, standard
//! output cut at a line end) with the bytes of `refused/` (LOSAT's own; README.md); a `widened`
//! case gives the bytes of `widened/`, LOSAT's own where NCBI's `int` coordinate arithmetic
//! overflows (PD-LOSAT-NCBI-DEFECTS exception 12; each beside a `compare` case of its nearby
//! input, README.md); a `tied` case gives the bytes of `tied/`, LOSAT's own order of hits that
//! NCBI's `std::sort` leaves in an order of its own (PD-LOSAT-NCBI-DEFECTS 1.67), which differ
//! from NCBI's frozen bytes only as `tied/CLASSES.tsv` counts. NCBI is not run here.
//!
//! Every row but those of `device` and those with the process's own stream as `-logfile`
//! (`/dev/stdout`) runs through the library too (`losat::api::run_rpsbproc`,
//! `examples/library_command_line.rs`), with the same bytes; the example ends each failure with
//! exit status 1.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{SystemTime, UNIX_EPOCH};

mod temp_support;
use temp_support::SYSTEM_WIDE_REGISTRY;

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rpsbproc")
}

/// A directory of its own for one test (the tests of a binary run in parallel) holding a copy
/// of the fixture's `arch/` and `data/` and of the files of `root/` (a copy, not a link:
/// Windows; a gzip-compressed archive `arch/<name>.asn.gz` or `arch/<name>.xml.gz` unpacked to
/// `arch/<name>.asn` or `arch/<name>.xml`), removed at the end.
struct RunDir(PathBuf);

impl RunDir {
    fn new(stem: &str) -> Self {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "losat_rpsbproc_{stem}_{}_{nanos}",
            std::process::id()
        ));
        for (from, to) in [
            ("arch", "arch"),
            ("arch/bad", "arch/bad"),
            ("data", "data"),
            ("root", ""),
        ] {
            copy_files(&fixtures().join(from), &dir.join(to));
        }
        RunDir(dir)
    }
}

/// Copies the files of `from` into `to` (made if missing); a file named `*.asn.gz` or `*.xml.gz`
/// is unpacked to `*.asn` or `*.xml` (the archives of nucleotide queries and the XML inputs are
/// stored compressed, README.md).
fn copy_files(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        if !entry.file_type().unwrap().is_file() {
            continue;
        }
        let name = entry.file_name();
        let packed = name.to_str().and_then(|name| {
            name.strip_suffix(".gz")
                .filter(|plain| plain.ends_with(".asn") || plain.ends_with(".xml"))
        });
        match packed {
            Some(plain) => {
                let mut reader =
                    flate2::read::GzDecoder::new(fs::File::open(entry.path()).unwrap());
                let mut out = fs::File::create(to.join(plain)).unwrap();
                std::io::copy(&mut reader, &mut out).unwrap();
            }
            None => {
                fs::copy(entry.path(), to.join(&name)).unwrap();
            }
        }
    }
}

impl Drop for RunDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Who runs rpsbproc.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Runner {
    /// `losat rpsbproc`.
    CommandLine,
    /// `losat::api::run_rpsbproc` (`examples/library_command_line.rs`).
    Library,
}

const RUNNERS: [Runner; 2] = [Runner::CommandLine, Runner::Library];

impl Runner {
    /// One run of rpsbproc with `words` in `dir` with `stdin` (a file of the run directory, or
    /// nothing): stdout, stderr, exit status. No LOSAT or NCBI variable, no registry file
    /// (`NCBI_CONFIG_PATH` names the run directory, which has none).
    fn run(self, dir: &Path, words: &[&str], stdin: Option<&Path>) -> (Vec<u8>, Vec<u8>, i32) {
        let stdin = match stdin {
            Some(path) => Stdio::from(fs::File::open(path).unwrap()),
            None => Stdio::null(),
        };
        let output = self.command(dir).args(words).stdin(stdin).output().unwrap();
        (output.stdout, output.stderr, output.status.code().unwrap())
    }

    /// rpsbproc in `dir`, without LOSAT or NCBI variables and registry files.
    fn command(self, dir: &Path) -> Command {
        match self {
            Runner::CommandLine => command_of(Path::new(env!("CARGO_BIN_EXE_losat")), dir),
            Runner::Library => command_of(
                &crate::library_examples::example_binary("library_command_line"),
                dir,
            ),
        }
    }

    /// The exit status of a run that the command line ends with `status`.
    fn status(self, status: i32) -> i32 {
        match self {
            Runner::CommandLine => status,
            Runner::Library => i32::from(status != 0),
        }
    }
}

/// `losat rpsbproc` in `dir` (`Runner::command`).
fn command(dir: &Path) -> Command {
    Runner::CommandLine.command(dir)
}

/// `<binary> rpsbproc` in `dir`, without LOSAT or NCBI variables and registry files.
fn command_of(binary: &Path, dir: &Path) -> Command {
    let mut command = Command::new(binary);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .current_dir(dir)
        .arg("rpsbproc");
    command
}

/// The rows of CASES.tsv: case, use, stdin, setup, arguments.
fn cases() -> Vec<[String; 5]> {
    let table = fs::read_to_string(fixtures().join("CASES.tsv")).unwrap();
    table
        .lines()
        .skip(1)
        .filter(|line| !line.is_empty())
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields.len(), 5, "{line}");
            [0, 1, 2, 3, 4].map(|i| fields[i].to_string())
        })
        .collect()
}

/// Makes the files of a case's `setup` in `dir`, its parts separated by `,`: `data-with:<a>+<b>`,
/// the directory `<b>/` holding the data files with those of `data_with/<a>/` and then of
/// `data_with/<b>/` in their place; `data-without:<file>`, `data_missing/` without that file;
/// `conf:<file>`, `conf/<file>` as `c.ini` (for `-conffile c.ini`); `ini:<file>`, `conf/<file>`
/// as `rpsbproc.ini`; `ncbirc:<file>`, `conf/<file>` as the system-wide registry file that NCBI's
/// application reads on the platform (`SYSTEM_WIDE_REGISTRY`). The files that a run makes and the
/// registry files of the case before are removed first.
fn set_up(dir: &Path, setup: &str) {
    for made in [
        "out.txt",
        "log.txt",
        "c.ini",
        "rpsbproc.ini",
        SYSTEM_WIDE_REGISTRY,
    ] {
        let _ = fs::remove_file(dir.join(made));
    }
    let _ = fs::remove_dir_all(dir.join("data_missing"));
    for part in setup.split(',') {
        set_up_part(dir, part);
    }
}

/// One part of `set_up`.
fn set_up_part(dir: &Path, setup: &str) {
    for (kind, name) in [
        ("conf:", "c.ini"),
        ("ini:", "rpsbproc.ini"),
        ("ncbirc:", SYSTEM_WIDE_REGISTRY),
    ] {
        if let Some(file) = setup.strip_prefix(kind) {
            fs::copy(fixtures().join("conf").join(file), dir.join(name)).unwrap();
        }
    }
    if let Some(with) = setup.strip_prefix("data-with:") {
        let layers: Vec<&str> = with.split('+').collect();
        let target = dir.join(layers[layers.len() - 1]);
        copy_files(&dir.join("data"), &target);
        for layer in layers {
            copy_files(&fixtures().join("data_with").join(layer), &target);
        }
    }
    if let Some(without) = setup.strip_prefix("data-without:") {
        fs::create_dir_all(dir.join("data_missing")).unwrap();
        for entry in fs::read_dir(dir.join("data")).unwrap() {
            let entry = entry.unwrap();
            if entry.file_name().to_str() != Some(without) {
                fs::copy(
                    entry.path(),
                    dir.join("data_missing").join(entry.file_name()),
                )
                .unwrap();
            }
        }
    }
}

/// `words`, NCBI's frozen bytes `ncbi` of a run in LOSAT's words (`losat::wording`, AGENTS.md
/// rule 8), with the version of the SESSION lines as NCBI's: rpsbproc copies the version of its
/// input into them, and the input of these cases is NCBI's archive or XML, which names NCBI's
/// version (`blastp\t2.17.0+`).
fn keep_the_sessions(ncbi: &[u8], mut words: Vec<u8>) -> Vec<u8> {
    for line in ncbi.split(|&byte| byte == b'\n') {
        if !line.starts_with(b"SESSION\t") {
            continue;
        }
        // `SESSION<tab>ordinal<tab>program<tab>version<tab>`: the rest of the line (a long
        // database name, an error that cuts it) is mapped with the other bytes.
        let Some(end) = line
            .iter()
            .enumerate()
            .filter(|&(_, &byte)| byte == b'\t')
            .map(|(at, _)| at)
            .nth(3)
        else {
            continue;
        };
        let head = &line[..=end];
        let mapped = losat::wording::losat_output_bytes(head).into_owned();
        if mapped == head {
            continue;
        }
        let find = |haystack: &[u8], needle: &[u8]| {
            haystack
                .windows(needle.len())
                .position(|window| window == needle)
        };
        // A file whose text is cut in the first line (see `file_in_losat_words`) keeps the head.
        let Some(at) = find(&words, &mapped) else {
            assert!(
                find(&words, head).is_some(),
                "the SESSION head is in the words"
            );
            continue;
        };
        words.splice(at..at + mapped.len(), head.iter().copied());
    }
    words
}

/// Compares the stdout, stderr and exit status of `runner`'s run with `<dir>/<case>.{out,err,rc}`
/// by bytes (the text is only shown). The frozen bytes of NCBI's are compared in LOSAT's words
/// (NCBI's bytes through `losat::wording`, AGENTS.md rule 8; LOSAT's own files are left as they
/// are; the SESSION lines keep the version of NCBI's input).
fn assert_same(runner: Runner, dir: &Path, case: &str, out: &[u8], err: &[u8], status: i32) {
    assert_same_streams(runner, dir, case, out, err);
    assert_eq!(
        status,
        runner.status(frozen_status(dir, case)),
        "{case} ({runner:?}): exit status"
    );
}

/// The bytes of a file of `refused/`, whose `(LOSAT {version})` stands for this LOSAT's version.
fn of_this_version(bytes: Vec<u8>) -> Vec<u8> {
    const MARK: &[u8] = b"(LOSAT {version})";
    match bytes.windows(MARK.len()).position(|word| word == MARK) {
        Some(at) => [
            &bytes[..at],
            losat::wording::REPORT_VERSION.as_bytes(),
            &bytes[at + MARK.len()..],
        ]
        .concat(),
        None => bytes,
    }
}

/// The stdout and stderr part of `assert_same`.
fn assert_same_streams(runner: Runner, dir: &Path, case: &str, out: &[u8], err: &[u8]) {
    let expected = |suffix: &str| {
        let bytes = of_this_version(fs::read(dir.join(format!("{case}.{suffix}"))).unwrap());
        keep_the_sessions(
            &bytes,
            losat::wording::losat_output_bytes(&bytes).into_owned(),
        )
    };
    for (name, got, want) in [
        ("stdout", out, expected("out")),
        ("stderr", err, expected("err")),
    ] {
        assert!(
            *got == want,
            "{case} ({runner:?}): {name}\nLOSAT:\n{}\nexpected:\n{}",
            String::from_utf8_lossy(got),
            String::from_utf8_lossy(&want)
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255 (cited at
// `cli::NativeError::write_failure`)
/// LOSAT's standard error `err` and exit status `status` of a case whose report could not be
/// written (`-o /dev/full`, standard output on `/dev/full`) and that NCBI's rpsbproc 0.5.1 ends
/// with exit status 0, read as NCBI's: LOSAT's run ends with "BLAST failed to write output" on
/// standard error, exit status 6 (line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A: a failed run ends
/// with an exit status other than 0; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 10, version
/// 1.50), which is taken off, the rest compared with NCBI's.
fn without_failed_write_end<'a>(
    runner: Runner,
    case: &str,
    err: &'a [u8],
    status: i32,
) -> (&'a [u8], i32) {
    assert_eq!(
        status,
        runner.status(6),
        "{case} ({runner:?}): exit status of a failed write"
    );
    let rest = err
        .strip_suffix(b"BLAST failed to write output\n".as_slice())
        .unwrap_or_else(|| {
            panic!(
                "{case}: no text of a failed write at the end of stderr:\n{}",
                String::from_utf8_lossy(err)
            )
        });
    (rest, 0)
}

/// The exit status of `<dir>/<case>.rc`.
fn frozen_status(dir: &Path, case: &str) -> i32 {
    fs::read_to_string(dir.join(format!("{case}.rc")))
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

/// NCBI's frozen file in LOSAT's words (NCBI's bytes through `losat::wording`, AGENTS.md rule 8).
/// A file that `-o` and `-logfile` both name (the rows `e1c_*_same`) is NCBI's output whose end
/// the log's text has overwritten from the middle of its first line: the log's text (NCBI's two
/// lines, `Error: (<class>::<code>) <message>` and the application's `Error: (106.16) ...` line
/// naming the same exception) is rebuilt from the part that is left, mapped, and written from the
/// same place, so the part that the log keeps starts at the same byte of its text.
fn file_in_losat_words(frozen: &[u8]) -> Vec<u8> {
    const FAILED: &[u8] = b"Error: (106.16) Application's execution failed (";
    let mapped = |bytes: &[u8]| losat::wording::losat_output_bytes(bytes).into_owned();
    let second = frozen
        .windows(FAILED.len())
        .rposition(|window| window == FAILED);
    // The output (tab-delimited) ends in a tab; the log's text follows, cut in its first line.
    let tail_start = frozen
        .iter()
        .rposition(|&byte| byte == b'\t')
        .map(|at| at + 1);
    let (Some(second), Some(tail_start)) = (second, tail_start) else {
        return mapped(frozen);
    };
    if second < tail_start || frozen[tail_start..].starts_with(b"Error: ") {
        return mapped(frozen);
    }
    let tail = &frozen[tail_start..];
    let exception = &frozen[second + FAILED.len() - 1..];
    let first = [&b"Error: "[..], exception].concat();
    let text = [first, frozen[second..].to_vec()].concat();
    assert!(text.ends_with(tail), "the log's text ends the file");
    let kept = text.len() - tail.len();
    let mut file = frozen[..tail_start].to_vec();
    file.extend_from_slice(&mapped(&text)[kept..]);
    file
}

/// Runs the rows of CASES.tsv whose `use` is `usage`, each on the command line and through the
/// library, and compares them with `expected` (`oracle/`, `widened/` or `tied/`): the
/// number of rows.
fn compare_rows(stem: &str, usage: &str, expected: &str) -> usize {
    let run_dir = RunDir::new(stem);
    let dir = &run_dir.0;
    let oracle = fixtures().join(expected);
    let mut compared = 0;
    for [case, row_usage, stdin, setup, arguments] in cases() {
        if row_usage != usage {
            continue;
        }
        let stdin = (stdin != "-").then(|| dir.join(&stdin));
        let words: Vec<&str> = arguments.split(' ').collect();
        for runner in RUNNERS {
            if runner == Runner::Library && words.contains(&"/dev/stdout") {
                continue;
            }
            set_up(dir, &setup);
            let (out, err, status) = runner.run(dir, &words, stdin.as_deref());
            let (err, status) = if words.windows(2).any(|pair| pair == ["-o", "/dev/full"])
                && frozen_status(&oracle, &case) == 0
            {
                without_failed_write_end(runner, &case, &err, status)
            } else {
                (&err[..], status)
            };
            assert_same(runner, &oracle, &case, &out, err, status);
            for (suffix, made) in [("outfile", "out.txt"), ("log", "log.txt")] {
                let expected = oracle.join(format!("{case}.{suffix}"));
                let got = fs::read(dir.join(made)).ok();
                assert_eq!(
                    got,
                    fs::read(&expected)
                        .ok()
                        .map(|bytes| keep_the_sessions(&bytes, file_in_losat_words(&bytes))),
                    "{case} ({runner:?}): the file {made} (expected {})",
                    expected.display()
                );
            }
        }
        compared += 1;
    }
    compared
}

#[test]
fn rpsbproc_gives_ncbis_bytes() {
    assert_eq!(compare_rows("compare", "compare", "oracle"), 454);
}

// The rows where LOSAT's order of hits is its own (PD-LOSAT-NCBI-DEFECTS 1.67, the Owner's decision
// of 2026-11-20): hits equal in E-value and bit score keep their input order, where NCBI's
// `std::sort` leaves an order of its own; a NaN E-value or bit score sorts after every number of
// its key (Owner-delegated, 2026-11-20).
#[test]
fn rpsbproc_orders_tied_hits_by_its_rule() {
    assert_eq!(compare_rows("tied", "tied", "tied"), 9);
}

/// Where LOSAT's standard output of a `tied` row differs from NCBI's: the blocks and lines that
/// `tied/CLASSES.tsv` lists.
#[derive(Debug, PartialEq, Eq)]
struct TiedDifference {
    /// Query blocks whose DOMAINS lines differ only among hits of one E-value and bit score.
    tie_blocks: usize,
    /// Query blocks that hold a hit with a NaN E-value or bit score.
    nan_blocks: usize,
    /// NCBI's lines of the differing blocks that a longest common subsequence of the two blocks
    /// leaves out: the lines a diff removes.
    ncbi_lines: usize,
    /// LOSAT's lines of the differing blocks that the common subsequence leaves out: the lines a
    /// diff adds.
    losat_lines: usize,
}

/// The length of a longest common subsequence of two blocks' lines.
fn common_lines(a: &[&[u8]], b: &[&[u8]]) -> usize {
    let mut previous = vec![0; b.len() + 1];
    for line in a {
        let mut current = vec![0; b.len() + 1];
        for (j, other) in b.iter().enumerate() {
            current[j + 1] = if line == other {
                previous[j] + 1
            } else {
                previous[j + 1].max(current[j])
            };
        }
        previous = current;
    }
    previous[b.len()]
}

/// A line outside the query blocks, or a query block (`QUERY` to `ENDQUERY`).
#[derive(PartialEq)]
enum Segment<'a> {
    Line(&'a [u8]),
    Query(Vec<&'a [u8]>),
}

fn segments(text: &[u8]) -> Vec<Segment<'_>> {
    let mut segments = Vec::new();
    let mut block: Option<Vec<&[u8]>> = None;
    for line in text.split(|&byte| byte == b'\n') {
        match block.as_mut() {
            None if line.starts_with(b"QUERY\t") => block = Some(vec![line]),
            None => segments.push(Segment::Line(line)),
            Some(lines) => {
                lines.push(line);
                if line.starts_with(b"ENDQUERY") {
                    segments.push(Segment::Query(block.take().unwrap()));
                }
            }
        }
    }
    assert!(block.is_none(), "a QUERY block without its ENDQUERY");
    segments
}

fn fields(line: &[u8]) -> Vec<&[u8]> {
    line.split(|&byte| byte == b'\t').collect()
}

/// The section (`DOMAINS`, `SITES`, `MOTIFS`) of each line of a query block; `None` for the
/// markers and the lines outside the sections.
fn sections<'a>(block: &[&'a [u8]]) -> Vec<Option<&'a [u8]>> {
    let mut current = None;
    block
        .iter()
        .map(|&line| match line {
            b"DOMAINS" | b"SITES" | b"MOTIFS" => {
                current = Some(line);
                None
            }
            b"ENDDOMAINS" | b"ENDSITES" | b"ENDMOTIFS" => {
                current = None;
                None
            }
            _ => current,
        })
        .collect()
}

/// Whether a DOMAINS line of the block has a NaN E-value or bit score (`-nan`, NCBI's text).
fn holds_nan(block: &[&[u8]]) -> bool {
    let nan = |field: &[u8]| field == b"-nan" || field == b"nan";
    block.iter().zip(sections(block)).any(|(line, section)| {
        let line = fields(line);
        section == Some(&b"DOMAINS"[..]) && line.len() >= 8 && (nan(line[6]) || nan(line[7]))
    })
}

/// The query, E-value and bit score of a DOMAINS line (fields 2, 7 and 8): the key of a tie.
fn tie_key<'a>(line: &[&'a [u8]]) -> (&'a [u8], &'a [u8], &'a [u8]) {
    (line[1], line[6], line[7])
}

/// The hit types (field 3) of DOMAINS lines, sorted.
fn hit_types<'a>(lines: &[&'a [u8]]) -> Vec<&'a [u8]> {
    let mut types: Vec<&[u8]> = lines.iter().map(|&line| fields(line)[2]).collect();
    types.sort_unstable();
    types
}

/// Compares NCBI's and LOSAT's standard output of a `tied` row (README.md, "Tied hits"): equal
/// outside the query blocks, the blocks in pairs with the same `QUERY` line, and each block that
/// differs either a block with a NaN key, or one of the same length whose runs of differing lines
/// are DOMAINS lines of one query, E-value and bit score (fields 2, 7 and 8) with the same hit types
/// (field 3) on both sides. The lines of the differing blocks are counted as a diff counts them
/// (`common_lines`).
fn tied_difference(ncbi: &[u8], losat: &[u8]) -> Result<TiedDifference, String> {
    let (ncbi, losat) = (segments(ncbi), segments(losat));
    if ncbi.len() != losat.len() {
        return Err("the number of lines and query blocks".to_string());
    }
    let mut found = TiedDifference {
        tie_blocks: 0,
        nan_blocks: 0,
        ncbi_lines: 0,
        losat_lines: 0,
    };
    for (a, b) in ncbi.iter().zip(&losat) {
        let (a, b) = match (a, b) {
            _ if a == b => continue,
            (Segment::Query(a), Segment::Query(b)) => (a, b),
            _ => return Err("a line outside the query blocks".to_string()),
        };
        let name = String::from_utf8_lossy(a[0]).into_owned();
        if a[0] != b[0] {
            return Err(format!("{name}: the QUERY line"));
        }
        let differs = |i: usize| a.get(i) != b.get(i);
        let longer = a.len().max(b.len());
        let common = common_lines(a, b);
        found.ncbi_lines += a.len() - common;
        found.losat_lines += b.len() - common;
        if holds_nan(a) || holds_nan(b) {
            found.nan_blocks += 1;
            continue;
        }
        if a.len() != b.len() {
            return Err(format!("{name}: the number of lines, without a NaN"));
        }
        let sections = sections(a);
        let mut start = 0;
        while start < longer {
            if !differs(start) {
                start += 1;
                continue;
            }
            let end = (start..longer).find(|&i| !differs(i)).unwrap_or(longer);
            let run: Vec<Vec<&[u8]>> = (start..end)
                .flat_map(|i| [fields(a[i]), fields(b[i])])
                .collect();
            if sections[start..end]
                .iter()
                .any(|&section| section != Some(&b"DOMAINS"[..]))
            {
                return Err(format!("{name}: a difference outside DOMAINS"));
            }
            if run.iter().any(|line| line.len() < 8) {
                return Err(format!("{name}: a DOMAINS line of fewer than 8 fields"));
            }
            if run.iter().any(|line| tie_key(line) != tie_key(&run[0])) {
                return Err(format!(
                    "{name}: lines of different queries, E-values or bit scores"
                ));
            }
            if hit_types(&a[start..end]) != hit_types(&b[start..end]) {
                return Err(format!("{name}: the hit types of tied lines"));
            }
            start = end;
        }
        found.tie_blocks += 1;
    }
    Ok(found)
}

// Each `tied` row differs from NCBI's frozen bytes only where PD-LOSAT-NCBI-DEFECTS 1.67 says, in
// the blocks and lines that `tied/CLASSES.tsv` counts (no row is left out, and the table names each
// `tied` row once): the evidence of the approved difference kept as a check, so that `tied/` cannot
// drift from NCBI's bytes in any other way.
#[test]
fn tied_rows_differ_from_ncbi_only_in_the_order_of_tied_hits() {
    let read = |dir: &str, case: &str, suffix: &str| {
        fs::read(fixtures().join(dir).join(format!("{case}.{suffix}"))).unwrap()
    };
    // Both sides in LOSAT's words, as `assert_same` reads a case's files: NCBI's frozen bytes and
    // the `tied` files, which LOSAT wrote before it stated its own version (AGENTS.md rule 8).
    let in_losat_words = |bytes: Vec<u8>| {
        keep_the_sessions(
            &bytes,
            losat::wording::losat_output_bytes(&bytes).into_owned(),
        )
    };
    let table = fs::read_to_string(fixtures().join("tied").join("CLASSES.tsv")).unwrap();
    let mut listed = Vec::new();
    for line in table.lines().skip(1).filter(|line| !line.is_empty()) {
        let fields: Vec<&str> = line.split('\t').collect();
        assert_eq!(fields.len(), 5, "{line}");
        let count = |i: usize| fields[i].parse::<usize>().unwrap();
        let (case, expected) = (
            fields[0],
            TiedDifference {
                tie_blocks: count(1),
                nan_blocks: count(2),
                ncbi_lines: count(3),
                losat_lines: count(4),
            },
        );
        for suffix in ["err", "rc"] {
            assert_eq!(
                in_losat_words(read("oracle", case, suffix)),
                in_losat_words(read("tied", case, suffix)),
                "{case}: {suffix}"
            );
        }
        let ncbi = in_losat_words(read("oracle", case, "out"));
        let losat = in_losat_words(read("tied", case, "out"));
        assert_eq!(tied_difference(&ncbi, &losat), Ok(expected), "{case}");
        listed.push(case.to_string());
    }
    let mut tied: Vec<String> = cases()
        .into_iter()
        .filter(|row| row[1] == "tied")
        .map(|row| row[0].clone())
        .collect();
    tied.sort();
    listed.sort();
    assert_eq!(listed, tied);
    assert_eq!(tied.len(), 9);
}

// The check of `tied_difference` itself: it takes a change of order, a moved hit type and another
// tied hit printed in a hit's place among hits of one E-value and bit score, and any change in a
// query with a NaN key; it refuses a move across E-values or bit scores, a changed hit type alone,
// and a change outside DOMAINS or outside the query blocks.
#[test]
fn the_tied_check_takes_only_the_order_of_tied_hits() {
    let report = |domains: &[&str], sites: &str| {
        let mut text = String::from("#DATA\nQUERY\tQuery_1\tPeptide\t9\tq\nDOMAINS\n");
        for line in domains {
            text.push_str(&line.replace(' ', "\t"));
            text.push('\n');
        }
        text.push_str("ENDDOMAINS\nSITES\n");
        text.push_str(&sites.replace(' ', "\t"));
        text.push_str("\nENDSITES\nENDQUERY\nENDDATA\n");
        text.into_bytes()
    };
    let a = "1 Query_1 Specific 1 1 9 1e-05 50 A a - -";
    let b = "1 Query_1 Non-specific 2 2 9 1e-05 50 B b - -";
    let b_specific = "1 Query_1 Specific 2 2 9 1e-05 50 B b - -";
    let a_non = "1 Query_1 Non-specific 1 1 9 1e-05 50 A a - -";
    let c = "1 Query_1 Non-specific 3 3 9 0.001 40 C c - -";
    let n = "1 Query_1 Specific 4 4 9 -nan 45 D d - -";
    let site = "1 Query_1 Specific site A1 1 1 1";
    let ncbi = report(&[a, b, c], site);
    let check = |domains: &[&str], sites: &str| tied_difference(&ncbi, &report(domains, sites));
    let counts = |tie_blocks, nan_blocks, ncbi_lines, losat_lines| {
        Ok(TiedDifference {
            tie_blocks,
            nan_blocks,
            ncbi_lines,
            losat_lines,
        })
    };
    assert_eq!(check(&[a, b, c], site), counts(0, 0, 0, 0));
    assert_eq!(check(&[b, a, c], site), counts(1, 0, 1, 1));
    assert_eq!(check(&[b_specific, a_non, c], site), counts(1, 0, 2, 2));
    assert_eq!(check(&[b_specific, b, c], site), counts(1, 0, 1, 1));
    assert!(check(&[a, c, b], site).is_err());
    assert!(check(&[a_non, b, c], site).is_err());
    assert!(check(&[a, b, c], "1 Query_1 Specific site A2 1 1 1").is_err());
    assert!(check(&[a, b], site).is_err());
    let with_nan = report(&[a, n, b, c], site);
    let nan_check = |domains: &[&str]| tied_difference(&with_nan, &report(domains, ""));
    assert_eq!(nan_check(&[a, b, c, n]), counts(0, 1, 2, 2));
    // A line changed after a moved one counts as well.
    let c_moved = "1 Query_1 Non-specific 3 3 8 0.001 40 C c - -";
    assert_eq!(nan_check(&[a, b, c_moved, n]), counts(0, 1, 3, 3));
    let mut header = ncbi.clone();
    header[1] = b'd';
    assert!(tied_difference(&ncbi, &header).is_err());
}

// The rows where NCBI's `int` coordinate arithmetic overflows (undefined; NCBI's 0.5.1 builds wrap
// it): LOSAT computes it as its value (PD-LOSAT-NCBI-DEFECTS exception 12), and its bytes equal
// NCBI's for the row's nearby input (a `compare` row) moved back by the shift that README.md names.
#[test]
fn rpsbproc_widens_ncbis_int_overflows() {
    assert_eq!(compare_rows("widened", "widened", "widened"), 9);
}

// Each `widened` row's bytes are NCBI's bytes of its nearby `compare` row moved back by the shift
// that `widened/PAIRS.tsv` names (the input file's name, and the printed numbers it lists, each of
// which must occur): the evidence of PD-LOSAT-NCBI-DEFECTS exception 12 kept as a check, so that
// `widened/` cannot drift from NCBI's nearby bytes.
#[test]
fn widened_rows_are_their_nearby_rows_moved_back() {
    let rows = cases();
    let row = |case: &str| {
        rows.iter()
            .find(|row| row[0] == case)
            .unwrap_or_else(|| panic!("{case}: no row"))
            .clone()
    };
    let input = |case: &str| {
        let arguments = row(case)[4].clone();
        let words: Vec<&str> = arguments.split(' ').collect();
        let at = words.iter().position(|&word| word == "-i").unwrap();
        words[at + 1].to_string()
    };
    let read = |dir: &str, case: &str, suffix: &str| {
        fs::read_to_string(fixtures().join(dir).join(format!("{case}.{suffix}"))).unwrap()
    };
    let table = fs::read_to_string(fixtures().join("widened").join("PAIRS.tsv")).unwrap();
    let mut pairs = 0;
    for line in table.lines().skip(1).filter(|line| !line.is_empty()) {
        let fields: Vec<&str> = line.split('\t').collect();
        let (case, nearby) = (fields[0], fields[1]);
        assert_eq!(row(case)[1], "widened", "{case}");
        assert_eq!(row(nearby)[1], "compare", "{nearby}");
        let mut out = read("oracle", nearby, "out").replace(&input(nearby), &input(case));
        let mut err = read("oracle", nearby, "err").replace(&input(nearby), &input(case));
        for shift in &fields[2..] {
            let (old, new) = shift.split_once("=>").unwrap();
            let (old, new) = (old.replace("\\t", "\t"), new.replace("\\t", "\t"));
            assert!(
                out.contains(&old) || err.contains(&old),
                "{case}: {old:?} is not in {nearby}"
            );
            out = out.replace(&old, &new);
            err = err.replace(&old, &new);
        }
        assert_eq!(out, read("widened", case, "out"), "{case}: stdout");
        assert_eq!(err, read("widened", case, "err"), "{case}: stderr");
        assert_eq!(
            read("oracle", nearby, "rc"),
            read("widened", case, "rc"),
            "{case}: rc"
        );
        pairs += 1;
    }
    let widened = rows.iter().filter(|row| row[1] == "widened").count();
    assert_eq!((pairs, widened), (9, 9));
}

// The rows of `use` `linux`: `-logfile /dev/stdout` writes the diagnostics into the pipe of the
// standard output, where the report's part of a line that NCBI's `cout` keeps in glibc's buffer
// (of `st_blksize`, 4096 for a pipe on Linux) comes after them (`cli::NcbiBuffer`); `-o /dev/full`
// fails every write of the report, which NCBI's stream drops as the run goes on (line RG item
// T8b), to exit status 0, where LOSAT's run ends with exit status 6 (`without_failed_write_end`). NCBI's builds are Linux builds; the other platforms' buffers are not NCBI's.
#[cfg(target_os = "linux")]
#[test]
fn rpsbproc_gives_ncbis_bytes_through_a_pipe_on_linux() {
    assert_eq!(compare_rows("linux", "linux", "oracle"), 5);
}

// The refusals end LOSAT with exit 1 and the refusal as the last line of standard error, and
// leave no part of a line on standard output (the report is cut before the refused site; the
// files of `refused/` hold LOSAT's bytes, NCBI's output up to that line, README.md).
#[test]
fn rpsbproc_refuses_what_it_does_not_give() {
    let run_dir = RunDir::new("refuse");
    let dir = &run_dir.0;
    let expected = fixtures().join("refused");
    let mut refused = 0;
    for [case, usage, stdin, setup, arguments] in cases() {
        if usage != "refuse" {
            continue;
        }
        let stdin = (stdin != "-").then(|| dir.join(&stdin));
        let words: Vec<&str> = arguments.split(' ').collect();
        for runner in RUNNERS {
            set_up(dir, &setup);
            let (out, err, status) = runner.run(dir, &words, stdin.as_deref());
            assert_eq!(status, 1, "{case} ({runner:?})");
            assert!(
                out.is_empty() || out.ends_with(b"\n"),
                "{case} ({runner:?}): stdout"
            );
            let last = err
                .strip_suffix(b"\n")
                .and_then(|err| err.split(|&byte| byte == b'\n').next_back())
                .unwrap_or_default();
            assert!(
                last.starts_with(b"Error: ")
                    && String::from_utf8_lossy(last)
                        .contains(" is not supported by LOSAT's rpsbproc"),
                "{case} ({runner:?}): {}",
                String::from_utf8_lossy(&err)
            );
            assert_same(runner, &expected, &case, &out, &err, status);
        }
        refused += 1;
    }
    assert_eq!(refused, 26);
}

/// The frozen files that the tests read for a row of CASES.tsv: its `use`, the directory and the
/// suffixes of `<case>.<suffix>` there.
const FROZEN: [(&str, &str, &[&str]); 7] = [
    ("compare", "oracle", RUN),
    ("linux", "oracle", RUN),
    ("device", "oracle", RUN),
    ("tied", "oracle", STREAMS),
    ("tied", "tied", RUN),
    ("widened", "widened", RUN),
    ("refuse", "refused", STREAMS),
];

/// The files of a run that `compare_rows` and
/// `rpsbproc_gives_ncbis_bytes_on_failed_and_closed_streams` read: standard output, standard error
/// and exit status, and `outfile` and `log` where the run makes `out.txt` or `log.txt`.
const RUN: &[&str] = &["out", "err", "rc", "outfile", "log"];

/// The files that `rpsbproc_refuses_what_it_does_not_give` reads of `refused/`, and
/// `tied_rows_differ_from_ncbi_only_in_the_order_of_tied_hits` of `oracle/` for a `tied` row.
const STREAMS: &[&str] = &["out", "err", "rc"];

// Every file of the directories of frozen bytes is `<case>.<suffix>` of a row of CASES.tsv whose
// `use` reads it there (`FROZEN`), or a table that a test reads by name: a file that no row reads
// (the files of a removed row) fails the test, named. Every other directory of the fixtures holds
// inputs. The other way round, a row without its `out`, `err` or `rc` fails the test that reads it.
#[test]
fn every_frozen_file_belongs_to_a_row() {
    const INPUTS: [&str; 5] = ["arch", "conf", "data", "data_with", "root"];
    let mut read: BTreeSet<String> = ["tied/CLASSES.tsv", "widened/PAIRS.tsv"]
        .map(String::from)
        .into();
    for [case, usage, ..] in cases() {
        for (_, dir, suffixes) in FROZEN.iter().filter(|(kind, ..)| *kind == usage) {
            for suffix in *suffixes {
                read.insert(format!("{dir}/{case}.{suffix}"));
            }
        }
    }
    let mut unread = Vec::new();
    for entry in fs::read_dir(fixtures()).unwrap() {
        let entry = entry.unwrap();
        if !entry.file_type().unwrap().is_dir() {
            continue;
        }
        let dir = entry.file_name().to_string_lossy().into_owned();
        if !FROZEN.iter().any(|(_, frozen, _)| *frozen == dir) {
            assert!(
                INPUTS.contains(&dir.as_str()),
                "{dir}/: a directory of the fixtures that is neither of inputs nor in FROZEN"
            );
            continue;
        }
        for file in fs::read_dir(entry.path()).unwrap() {
            let name = format!("{dir}/{}", file.unwrap().file_name().to_string_lossy());
            if !read.contains(&name) {
                unread.push(name);
            }
        }
    }
    unread.sort();
    assert!(
        unread.is_empty(),
        "frozen files that no row of CASES.tsv reads:\n{}",
        unread.join("\n")
    );
}

// The command line outside NCBI's report (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`): `-version`
// prints NCBI's first line, rpsbproc's version `rpsbproc: 0.5.1`, then LOSAT's name and version
// (the Owner 2026-12-10 「Q-VERLINE=A」), so does `-version-full` in NCBI's form
// with LOSAT's values (line RG item E3), `-help` NCBI's help in LOSAT's words, the argument
// errors are NCBI's reader's (status 1: `-dryrun=1` is the unknown `dryrun`, as `-dryrun` is not
// an argument of the reader, `--i` is the unknown `-i`; line RG item K4i-2b), and a file name
// that is not UTF-8 keeps its raw bytes as in NCBI's rpsbproc (item K10c).
#[test]
fn rpsbproc_command_line() {
    let run_dir = RunDir::new("cli");
    let dir = &run_dir.0;
    let (out, _, status) = Runner::CommandLine.run(dir, &["-version"], None);
    assert_eq!(status, 0);
    let out = String::from_utf8(out).unwrap();
    assert!(
        out.starts_with(concat!(
            "rpsbproc: 0.5.1 compatible (LOSAT ",
            env!("CARGO_PKG_VERSION"),
            ")\n Package: LOSAT "
        )),
        "{out}"
    );
    let (out, _, status) = Runner::CommandLine.run(dir, &["-help"], None);
    assert_eq!(status, 0);
    assert!(String::from_utf8(out)
        .unwrap()
        .contains("\n -i, --infile <String>\n"));
    let (out, err, status) = Runner::CommandLine.run(
        dir,
        &["-i", "arch/one.asn", "-d", "data", "-version-full"],
        None,
    );
    assert_eq!((status, err), (0, Vec::new()));
    let out = String::from_utf8(out).unwrap();
    assert!(
        out.starts_with(concat!(
            "rpsbproc: 0.5.1 compatible (LOSAT ",
            env!("CARGO_PKG_VERSION"),
            ")\n Package: LOSAT "
        )) && out.ends_with(" Package-Config:  \n GI-64bit:  TRUE\n"),
        "{out}"
    );
    let (out, err, status) =
        Runner::CommandLine.run(dir, &["-i", "arch/one.asn", "-dryrun=1"], None);
    assert!(out.is_empty());
    let err = String::from_utf8(err).unwrap();
    assert_eq!(status, 1, "{err}");
    assert!(
        err.ends_with("\nError:  Unknown argument: \"dryrun\"\n"),
        "{err}"
    );
    let (_, err, status) = Runner::CommandLine.run(dir, &["-i", "arch/one.asn", "-m", "xx"], None);
    let err = String::from_utf8(err).unwrap();
    assert_eq!(status, 1, "{err}");
    assert!(
        err.contains("Argument \"m\". Illegal value, expected"),
        "{err}"
    );
    let (_, err, status) = Runner::CommandLine.run(dir, &["--i", "arch/one.asn"], None);
    let err = String::from_utf8(err).unwrap();
    assert_eq!(status, 1, "{err}");
    assert!(
        err.ends_with("\nError:  Unknown argument: \"-i\"\n"),
        "{err}"
    );
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        // Non-UTF-8 paths are preserved verbatim as raw bytes (missing `-i`, unwritable `-o`,
        // missing `-d` each report NCBI's diagnostic with the exact byte).
        let missing_in = std::ffi::OsStr::from_bytes(b"x\xff.asn");
        let out_in = command(dir)
            .args(["-t", "doms", "-i"])
            .arg(missing_in)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(out_in.status.code(), Some(5));
        assert!(out_in.stdout.is_empty());
        assert!(
            out_in
                .stderr
                .windows(b"Input file does not exist: x\xff.asn\n".len())
                .any(|w| w == b"Input file does not exist: x\xff.asn\n"),
            "{:?}",
            out_in.stderr
        );

        let bad_out = std::ffi::OsStr::from_bytes(b"nodir\xff/out.txt");
        let out_o = command(dir)
            .args(["-t", "doms", "-i", "arch/one.asn", "-d", "data", "-o"])
            .arg(bad_out)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(out_o.status.code(), Some(4));
        assert!(
            out_o
                .stderr
                .windows(b"Unable to open output file: nodir\xff/out.txt\n".len())
                .any(|w| w == b"Unable to open output file: nodir\xff/out.txt\n"),
            "{:?}",
            out_o.stderr
        );

        let bad_dir = std::ffi::OsStr::from_bytes(b"nodir\xff");
        let out_d = command(dir)
            .args(["-t", "doms", "-i", "arch/one.asn", "-d"])
            .arg(bad_dir)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert_eq!(out_d.status.code(), Some(2));
        assert!(
            out_d
                .stderr
                .windows(
                    b"Specified data location (nodir\xff) does not exist or does not contain data files\n".len()
                )
                .any(|w| w
                    == b"Specified data location (nodir\xff) does not exist or does not contain data files\n"),
            "{:?}",
            out_d.stderr
        );
    }
}

// The environment variables that change what NCBI's object stream reads or what its Seq-ids give
// are refused with the values that change it (`rpsbproc::reader_variable`; the gi parameters only
// for an archive with a gi query); the other values run.
#[test]
fn rpsbproc_refuses_reader_variables() {
    let run_dir = RunDir::new("env");
    let dir = &run_dir.0;
    let one = fs::read_to_string(dir.join("arch/one.asn")).unwrap();
    let with_gi = one.replacen(
        "local str \"Query_1\"",
        "local str \"Query_1\",\n gi 16128001",
        1,
    );
    assert_ne!(with_gi, one);
    fs::write(dir.join("gi.asn"), with_gi).unwrap();
    let run = |name: &str, value: &str, input: &str| {
        let output = command(dir)
            .env(name, value)
            .args(["-i", input, "-d", "data", "-t", "doms"])
            .stdin(Stdio::null())
            .output()
            .unwrap();
        (
            output.status.code().unwrap(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        )
    };
    for (name, value, input) in [
        ("OBJECTS_SEQ_DESCR_ALLOW_EMPTY", "1", "arch/one.asn"),
        ("SEQ_ID_AVOID_GI", "1", "gi.asn"),
        ("SEQ_ID_PREFER_ACCESSION_OVER_GI", "true", "gi.asn"),
    ] {
        let (status, err) = run(name, value, input);
        assert_eq!(status, 1, "{name}: {err}");
        assert!(
            err.contains(name) && err.contains("not supported by LOSAT's rpsbproc"),
            "{name}: {err}"
        );
    }
    // `SERIAL_VERIFY_DATA_READ` and `SERIAL_VERIFY_DATA_GET` are ignored at any value
    // (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` approved exception 16).
    for (name, value, input) in [
        ("SERIAL_VERIFY_DATA_READ", "no", "arch/one.asn"),
        ("SERIAL_VERIFY_DATA_GET", "DefValue", "arch/one.asn"),
        ("SERIAL_VERIFY_DATA_READ", "yes", "arch/one.asn"),
        ("SERIAL_VERIFY_DATA_GET", "maybe", "arch/one.asn"),
        ("SEQ_ID_AVOID_GI", "1", "arch/one.asn"),
    ] {
        let (status, err) = run(name, value, input);
        assert_eq!(status, 0, "{name}={value}: {err}");
    }
    // A dry run reads no archive (NCBI rpsbproc 0.5.1 passes with these variables: line RG E1c
    // review 1, `r_dry_serial`).
    let output = command(dir)
        .env("SERIAL_VERIFY_DATA_READ", "no")
        .args(["-i", "arch/one.asn", "-d", "data", "-dryrun"])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "{err}");
    assert!(
        err.ends_with("Dryrun passed, all resources are present and loaded successfully.\n"),
        "{err}"
    );
}

/// The words of a run of `arch/<name>` in `dir` with whole paths, for a call in this process.
fn call_words(dir: &Path, input: Option<&str>, more: &[&str]) -> Vec<String> {
    let path = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let mut words = vec!["-d".to_string(), path("data")];
    if let Some(input) = input {
        words.extend(["-i".to_string(), path(input)]);
    }
    words.extend(more.iter().map(|word| word.to_string()));
    words
}

/// One call of the library in this process: its result, output and diagnostics.
fn call(words: &[String], mut input: &[u8]) -> (Result<(), losat::api::Error>, Vec<u8>, Vec<u8>) {
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
    let result = losat::api::run_rpsbproc(&words, &mut input, &mut output, &mut diagnostics);
    (result, output, diagnostics)
}

/// A caller's writer that takes `room` bytes and then fails with `kind`; `failed` says that it has.
struct Failing<'a> {
    room: usize,
    kind: std::io::ErrorKind,
    taken: Vec<u8>,
    failed: &'a std::cell::Cell<bool>,
}

impl std::io::Write for Failing<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        assert!(!self.failed.get(), "a write after the failed one");
        let taken = bytes.len().min(self.room);
        if taken == 0 && !bytes.is_empty() {
            self.failed.set(true);
            return Err(self.kind.into());
        }
        self.room -= taken;
        self.taken.extend_from_slice(&bytes[..taken]);
        Ok(taken)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// A caller's reader that gives a few bytes at a time and counts the reads after `failed`.
struct Slow<'a> {
    left: &'a [u8],
    /// Whether the read after the last byte fails (it sets `failed`); else the input ends there.
    breaks: bool,
    failed: &'a std::cell::Cell<bool>,
    late: usize,
}

impl std::io::Read for Slow<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        self.late += usize::from(self.failed.get());
        if self.breaks && self.left.is_empty() {
            self.failed.set(true);
            let kind = std::io::ErrorKind::ConnectionReset;
            return Err(std::io::Error::new(kind, "the peer has gone"));
        }
        let size = self.left.len().min(buffer.len()).min(16);
        buffer[..size].copy_from_slice(&self.left[..size]);
        self.left = &self.left[size..];
        Ok(size)
    }
}

// A caller's writer that fails after any number of the report's bytes: the call returns the error
// of a failed write, never `Ok`, and the writer has the report's first bytes and gets no write
// after the failed one. After a closed pipe nothing more is read, where the command line ends at
// once (on Windows a closed pipe is a failed write like any other,
// `report::ostream::ends_like_sigpipe`); after another failure the run goes on to its end without the report, as NCBI's rpsbproc
// does, so that its diagnostics are whole.
#[test]
fn a_callers_writer_that_fails_is_an_error_of_the_call() {
    let run_dir = RunDir::new("writer");
    let dir = &run_dir.0;
    for (name, copies) in [("arch/one.asn", 3), ("arch/one.xml", 1)] {
        let input = fs::read(dir.join(name)).unwrap().repeat(copies);
        let words = call_words(dir, None, &["-m", "full"]);
        let (result, report, diagnostics) = call(&words, &input);
        assert_eq!(result, Ok(()), "{name}");
        assert!(report.len() > 500, "{name}");
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        for kind in [std::io::ErrorKind::BrokenPipe, std::io::ErrorKind::Other] {
            for room in 0..=report.len() {
                let case = format!("{name}: {kind:?} after {room} bytes");
                let failed = std::cell::Cell::new(false);
                let mut output = Failing {
                    room,
                    kind,
                    taken: Vec::new(),
                    failed: &failed,
                };
                let mut reader = Slow {
                    left: &input,
                    breaks: false,
                    failed: &failed,
                    late: 0,
                };
                let mut texts = Vec::new();
                let result = losat::api::run_rpsbproc(&words, &mut reader, &mut output, &mut texts);
                assert!(output.taken == report[..room], "{case}: the output");
                if room == report.len() {
                    assert_eq!((result, &texts), (Ok(()), &diagnostics), "{case}");
                    continue;
                }
                let end = b"BLAST failed to write output\n";
                let run = texts
                    .strip_suffix(end)
                    .unwrap_or_else(|| panic!("{case}: no text of a failed write"));
                if kind == std::io::ErrorKind::BrokenPipe && !cfg!(windows) {
                    assert!(diagnostics.starts_with(run), "{case}: the diagnostics");
                    assert_eq!(reader.late, 0, "{case}: reads after the closed pipe");
                } else {
                    assert!(diagnostics == run, "{case}: the diagnostics");
                }
                let error = result.expect_err(&case);
                assert!(
                    matches!(error, losat::api::Error::Search(_)),
                    "{case}: {error:?}"
                );
                assert_eq!(
                    error.message(),
                    texts.strip_suffix(b"\n").unwrap(),
                    "{case}"
                );
            }
        }
    }
}

// A caller's reader that fails after any part of the input, an archive or an XML document in the
// middle or the first byte: the call returns an error that names the reader's, never `Ok` with a
// report that ends there, and the output has the sessions read before it. (The command line ends
// the input there, as NCBI's rpsbproc does: rpsbproc_main.cpp:751-754,789-792.) A dry run reads the
// first byte only.
#[test]
fn a_callers_reader_that_fails_is_an_error_of_the_call() {
    let run_dir = RunDir::new("reader");
    let dir = &run_dir.0;
    let sessions = |report: &[u8]| {
        let report = String::from_utf8_lossy(report);
        report.matches("\nENDSESSION\t").count()
    };
    for name in ["arch/one.asn", "arch/one.xml"] {
        let one = fs::read(dir.join(name)).unwrap();
        let input = one.repeat(3);
        let words = call_words(dir, None, &[]);
        let (result, report, _) = call(&words, &input);
        assert_eq!((result, sessions(&report)), (Ok(()), 3), "{name}");
        let dry = call_words(dir, None, &["-dryrun"]);
        let run = |words: &[String], given: usize| {
            let words: Vec<&str> = words.iter().map(String::as_str).collect();
            let failed = std::cell::Cell::new(false);
            let mut reader = Slow {
                left: &input[..given],
                breaks: true,
                failed: &failed,
                late: 0,
            };
            let (mut output, mut texts) = (Vec::new(), Vec::new());
            let result = losat::api::run_rpsbproc(&words, &mut reader, &mut output, &mut texts);
            assert_eq!(
                reader.late, 0,
                "{name}: reads after the failed one ({given})"
            );
            (result, output, texts)
        };
        let half = one.len() / 2;
        for at in 0..3 {
            for given in [0, 1, half].map(|more| at * one.len() + more) {
                let case = format!("{name}: a failed read after {given} bytes");
                let (result, output, texts) = run(&words, given);
                let error = result.expect_err(&case);
                assert!(
                    matches!(error, losat::api::Error::Search(_)),
                    "{case}: {error:?}"
                );
                assert_eq!(
                    [error.message(), b"\n".as_slice()].concat(),
                    texts,
                    "{case}"
                );
                assert!(
                    texts.ends_with(b"\nError: reading the input failed: the peer has gone\n"),
                    "{case}: {}",
                    String::from_utf8_lossy(&texts)
                );
                assert!(report.starts_with(&output), "{case}: the output");
                assert_eq!(sessions(&output), at, "{case}: the output");
                assert_eq!(output.is_empty(), given == 0, "{case}: the output");
            }
        }
        assert!(run(&dry, 0).0.is_err(), "{name}: a dry run");
        assert_eq!(run(&dry, 1).0, Ok(()), "{name}: a dry run");
    }
}

// Calls leave nothing to each other, neither one after the other nor at the same time: a call
// between failing ones, and one beside another thread's, gives the bytes of a call alone.
#[test]
fn library_calls_are_independent() {
    let run_dir = RunDir::new("calls");
    let dir = &run_dir.0;
    let good = call_words(dir, Some("arch/three.asn"), &["-t", "doms"]);
    let xml = call_words(dir, Some("arch/one.xml"), &[]);
    let missing = call_words(dir, Some("missing.asn"), &[]);
    let wrong = call_words(dir, Some("arch/bad/matrix_integer.asn"), &[]);
    let alone = [&good, &xml, &missing, &wrong].map(|words| call(words, b""));
    assert_eq!([0, 1].map(|at| alone[at].0.is_ok()), [true, true]);
    assert_eq!([2, 3].map(|at| alone[at].0.is_ok()), [false, false]);
    let failing = |kind: std::io::ErrorKind| {
        let failed = std::cell::Cell::new(false);
        let words: Vec<&str> = good.iter().map(String::as_str).collect();
        let mut output = Failing {
            room: 100,
            kind,
            taken: Vec::new(),
            failed: &failed,
        };
        let mut texts = Vec::new();
        losat::api::run_rpsbproc(&words, &mut std::io::empty(), &mut output, &mut texts)
            .unwrap_err();
    };
    let calls = |order: [usize; 4]| {
        for _ in 0..5 {
            for at in order {
                failing(std::io::ErrorKind::BrokenPipe);
                assert_eq!(call([&good, &xml, &missing, &wrong][at], b""), alone[at]);
                failing(std::io::ErrorKind::Other);
                assert_eq!(call([&good, &xml, &missing, &wrong][at], b""), alone[at]);
            }
        }
    };
    calls([2, 0, 3, 1]);
    std::thread::scope(|scope| {
        scope.spawn(|| calls([0, 2, 1, 3]));
        scope.spawn(|| calls([3, 1, 0, 2]));
    });
}

// What the library's tools have in common: `-dryrun` gives the command line's texts and no report,
// `-xmlhelp`, whose XML only the command line writes, is refused.
#[test]
fn library_calls_of_dryrun_and_xmlhelp() {
    let run_dir = RunDir::new("dryrun");
    let dir = &run_dir.0;
    let words = ["-i", "arch/one.asn", "-d", "data", "-dryrun"];
    let command_line = Runner::CommandLine.run(dir, &words, None);
    assert_eq!((command_line.0.len(), command_line.2), (0, 0));
    assert_eq!(Runner::Library.run(dir, &words, None), command_line);
    let (result, output, diagnostics) = call(&["-xmlhelp".to_string()], b"");
    assert!(output.is_empty());
    let error = result.unwrap_err();
    assert_eq!([error.message(), b"\n".as_slice()].concat(), diagnostics);
    assert!(
        String::from_utf8_lossy(&diagnostics).contains("-xmlhelp"),
        "{}",
        String::from_utf8_lossy(&diagnostics)
    );
}

// The rows of `use` `device` (line RG item T8b, Linux): a stream on a device that fails, the mode
// the case's first word: `full` (standard output on `/dev/full`), `closed` (standard output a pipe
// whose reader closed it before the start), `errclosed` (standard error so), `errfull` (standard
// error on `/dev/full`), `merged` (standard error into the pipe of standard output). NCBI's
// rpsbproc 0.5.1 never reads its streams' state: a failed write drops the later writes of that
// stream and the run goes on to its exit status (where it is 0 after a failed write of the report,
// LOSAT's is 6 with its text of a failed write). A write that meets a closed pipe ends NCBI's
// process by SIGPIPE (its frozen `rc` is `-13`, the signal): LOSAT has written what NCBI wrote
// before it and ends there with its text of a failed write on a standard error that is open and
// exit status 6 (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10; the Owner's answer
// 「Q-RGT-PIPE=A」 of 2026-12-04, exit status 0 and no text before; `-help`, `-xmlhelp` and
// `-version` end so too, as on a full standard output, line RG-T item W2f), also where the write
// is a post to a `-logfile` on that pipe (`-logfile /dev/stdout`, `-logfile /dev/stderr`). The `-o`
// file `out.txt` and the `-logfile` file `log.txt` are compared as in `compare_rows` (a run that
// ends before `Init` opens them leaves none).
#[cfg(target_os = "linux")]
#[test]
fn rpsbproc_gives_ncbis_bytes_on_failed_and_closed_streams() {
    use std::io::Read;
    let run_dir = RunDir::new("device");
    let dir = &run_dir.0;
    let oracle = fixtures().join("oracle");
    let full = || {
        Stdio::from(
            fs::OpenOptions::new()
                .write(true)
                .open("/dev/full")
                .unwrap(),
        )
    };
    let mut compared = 0;
    for [case, usage, stdin, setup, arguments] in cases() {
        if usage != "device" {
            continue;
        }
        assert_eq!((stdin.as_str(), setup.as_str()), ("-", "-"), "{case}");
        set_up(dir, &setup);
        let words: Vec<&str> = arguments.split(' ').collect();
        let mut command = command(dir);
        command.args(&words).stdin(Stdio::null());
        let (out, err, status) = match case.split('.').next().unwrap() {
            "full" => {
                let output = command.stdout(full()).output().unwrap();
                (Vec::new(), output.stderr, output.status)
            }
            "errfull" => {
                let output = command.stderr(full()).output().unwrap();
                (output.stdout, Vec::new(), output.status)
            }
            mode @ ("closed" | "errclosed") => {
                let closed = crate::closed_pipe::closed_pipe();
                if mode == "closed" {
                    command.stdout(closed);
                } else {
                    command.stderr(closed);
                }
                let output = command.output().unwrap();
                (output.stdout, output.stderr, output.status)
            }
            "merged" => {
                let (mut reader, writer) = std::io::pipe().unwrap();
                command.stdout(writer.try_clone().unwrap()).stderr(writer);
                let mut child = command.spawn().unwrap();
                // The command holds the pipe's writing ends: without them the read ends with the
                // run.
                drop(command);
                let mut bytes = Vec::new();
                reader.read_to_end(&mut bytes).unwrap();
                (bytes, Vec::new(), child.wait().unwrap())
            }
            mode => panic!("{case}: no mode {mode}"),
        };
        let code = status
            .code()
            .unwrap_or_else(|| panic!("{case}: ended by a signal ({status:?})"));
        // LOSAT's end of a failed write (exit status 6) where NCBI's run ended with 0 after a
        // failed write of the report (standard output on `/dev/full`) and where a write met a
        // closed pipe (NCBI's SIGPIPE): its text after NCBI's on standard error, which is taken
        // off, but where standard error is the closed pipe; `-help`, `-xmlhelp` and `-version`
        // end so too, on a full standard output and on a closed pipe (line RG-T item W2f).
        let frozen = frozen_status(&oracle, &case);
        let failed_end = (case.starts_with("full.") && frozen == 0) || frozen == -13;
        let err = match failed_end && !case.starts_with("errclosed.") {
            true => err
                .strip_suffix(b"BLAST failed to write output\n".as_slice())
                .unwrap_or_else(|| {
                    panic!(
                        "{case}: no text of a failed write at the end of stderr:\n{}",
                        String::from_utf8_lossy(&err)
                    )
                }),
            false => &err[..],
        };
        assert_same_streams(Runner::CommandLine, &oracle, &case, &out, err);
        let expected = if failed_end { 6 } else { frozen };
        assert_eq!(code, expected, "{case}: exit status");
        for (suffix, made) in [("outfile", "out.txt"), ("log", "log.txt")] {
            let expected = oracle.join(format!("{case}.{suffix}"));
            let got = fs::read(dir.join(made)).ok();
            assert_eq!(
                got,
                fs::read(&expected)
                    .ok()
                    .map(|bytes| keep_the_sessions(&bytes, file_in_losat_words(&bytes))),
                "{case}: the file {made} (expected {})",
                expected.display()
            );
        }
        compared += 1;
    }
    assert_eq!(compared, 26);
}

// A post that meets the closed pipe of `-logfile` after a failed write of the report: NCBI's
// process ends there by SIGPIPE, so LOSAT's run ends as at every closed pipe
// (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10), whatever had failed before; with the post
// written, the run keeps the exit status of its exception, 3.
#[cfg(target_os = "linux")]
#[test]
fn a_closed_pipe_after_a_failed_report_ends_the_run() {
    let run_dir = RunDir::new("closed_after_failed");
    let dir = &run_dir.0;
    let run = |log: &str, out: Stdio| {
        let archive = "arch/bad/matrix_integer.asn";
        let output = command(dir)
            .args(["-i", archive, "-d", "data", "-o", "/dev/full"])
            .args(["-logfile", log])
            .stdin(Stdio::null())
            .stdout(out)
            .output()
            .unwrap();
        (output.stderr, output.status.code())
    };
    let (texts, status) = run("log.txt", Stdio::null());
    assert_eq!(status, Some(3));
    let (closed, status) = run(
        "/dev/stdout",
        Stdio::from(crate::closed_pipe::closed_pipe()),
    );
    assert_eq!(
        String::from_utf8_lossy(&closed),
        String::from_utf8_lossy(
            &[
                texts.as_slice(),
                b"BLAST failed to write output\n".as_slice()
            ]
            .concat()
        )
    );
    assert_eq!(status, Some(6));
}

// An error of the command line on a standard error whose reader has closed it: NCBI's rpsbproc
// 0.5.1 is ended by SIGPIPE at the text; LOSAT drops the text and ends with the error's status, 1,
// as every program does (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10, version 1.19); a full
// standard error drops it too (NCBI: exit status 1, line RG item T8b, `rp.argerr.errfull`).
#[cfg(target_os = "linux")]
#[test]
fn rpsbproc_drops_an_argument_error_it_cannot_write() {
    let run_dir = RunDir::new("argerr");
    let dir = &run_dir.0;
    let output = command(dir)
        .args(["-i", "arch/three.asn", "-x"])
        .stdin(Stdio::null())
        .stderr(crate::closed_pipe::closed_pipe())
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
    let full = fs::OpenOptions::new()
        .write(true)
        .open("/dev/full")
        .unwrap();
    let output = command(dir)
        .args(["-i", "arch/three.asn", "-x"])
        .stdin(Stdio::null())
        .stderr(Stdio::from(full))
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
}
