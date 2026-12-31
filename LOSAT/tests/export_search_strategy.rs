//! `-export_search_strategy FILE` of blastn, blastp, blastx, tblastn and tblastx (line RG, item F1),
//! of psiblast with a FASTA query, rpsblast and rpstblastn (item F1b-1), and of psiblast and tblastn
//! `-in_pssm` (item F1b-2), against the bytes
//! that NCBI BLAST+ 2.17.0 `-num_threads 1` writes: the strategy file (one
//! `Blast4-request` per query batch, written before the batch's search), the standard output, the
//! standard error and the exit status, with `-subject` and `-db`, several batches (`BATCH_SIZE`;
//! from the second request on, `EffectiveSearchSpace` is the batch before's), `-searchsp`,
//! `-lcase_masking` (blastn's `LCaseMask` holds the lower-case runs only, not the DUST or
//! WindowMasker intervals), `-query_loc`, the database lists, `-num_descriptions`, the archive
//! (outfmt 11) of the same batches, the request of a batch whose search fails (a database without
//! its sequence or header file, also after a batch with no valid query; rpsblast's batch whose
//! traceback reads a profile volume without its sequence file, also after a batch that is
//! reported, and rpsblast's first batch whose RPS files cannot be set up, also without a valid
//! query or with an empty `.aux` (`tests/fasta/strategy/emptyaux/rps_mini.aux`), item PS12f;
//! blastx's batch of a record
//! without letters; tblastx `-matrix BLOSUM99`, whose gap costs are 0 and 0), and the order of the
//! errors (the file is made after the argument parser and before the other options are read: an
//! error after it leaves the file empty, the parser's errors leave an existing file alone). Under
//! `-parse_deflines`, LOSAT's refusal of two queries with one id writes no request of the refused
//! batch: the file and the standard output are NCBI's of a near input whose reader stops at that
//! batch (`near:` rows, line WQA D10 round 5, 2026-11-20).
//! The first batch's request alone when NCBI fails to format that batch in BLAST XML (a matrix
//! name its XML data does not know). Under `-parse_deflines` without `-export_search_strategy`,
//! two queries with one id end with NCBI's `SetupQueries_OMF` error (`CSeqVector_CI: cannot locate
//! segment at <pos>` / `Sequence contains no data`, exit 3) in every output format when every
//! searched record of the batch lacks a valid initial context and at least one posts a warning
//! (line RG-KB item 7b; in `blastn` with DUST, its default, or WindowMasker also when any searched
//! record of the batch passes its earlier record's end: the masks of the batch stop at that record,
//! and every searched record posts that record's message), and with NCBI's XML matrix failure when the failure comes before NCBI
//! shows anything that the repeated record's letters decide (the `.pd.xmlmatrix.` rows, line
//! RG-KB items 7 and 7b: a repeat in the first query's batch, and with held reports a repeat in
//! any batch up to that of the first query of another id, including when a non-split batch's
//! records have no valid Karlin-Altschul context and the subjects pass set-up). psiblast's request of each query (before its rounds, with the
//! search space of the query before; `Web_StepNumber`), rpsblast's and rpstblastn's (the profile
//! database's length and `.aux` costs in the requests after the first; `-mt_mode 1` at 4 and 8
//! threads writes NCBI's `-num_threads 1` file, DECISIONS F1b-2). A PSSM query's request with
//! `-db` holds the PSSM as read (a PSSM of frequency ratios only without the engine's scores; the
//! PSSM engine's error after the request), with `-subject` NCBI's "Remote PSI-BL2SEQ is not
//! supported" after the prolog writes none (whatever the subjects' titles, and before NCBI's check
//! of the PSSM), every member the PSSM held as NCBI writes it back (line RG item D3-2: query
//! descriptors, `annot`, the `Seq-inst` members, `constraints`, `annotatedSites`). The rows that
//! LOSAT refuses (DECISIONS 15 and 21 of line RG) check the refusal. A title or a
//! name with a byte that NCBI's serial stream replaces is written as NCBI writes it (`#` in the
//! file, `Bad char` on standard error; the `.title.` and `.order.` rows). blastp's query blocks and
//! the `0` side of the default-on switches that the strategy's paths cross write the same files.
//!
//! The cases are the rows of `tests/fixtures/strategy/cases.tsv` (its header says what the
//! columns mean); the frozen bytes are `tests/fixtures/strategy/<name>.ss`, `.out` and `.err`,
//! written by NCBI's program run from a copy of `LOSAT/` (the RG-F1 freeze script
//! `remaining-gaps-20261112/F/f1/freeze_strategy.py` of the line's records, NCBI BLAST+ 2.17.0).
//! Every row runs at 1, 4 and 8 threads; a row whose NCBI bytes at 4 or 8 threads are not its
//! 1-thread ones has a freeze of its own at each in `n4/` and `n8/` with its exit status (`.rc`;
//! NCBI 2.17.0 `-num_threads 4` and `8`, two equal runs each; psiblast's and tblastn `-in_pssm`'s
//! database without its sequence file or with no included OID posts the multithreaded scan's
//! error, line RG-D2 items 5 and 1), checked on a host of at
//! least that many CPUs (`thread_freeze_support`). An env value `{rps:NAMES[-EXT]}` is a folder of the
//! run's own with the profile databases NAMES (`+`-separated) of `tests/db_search/rps` inflated,
//! without their files of extension EXT, and the files NAMES with a `/` copied (`rps_databases`);
//! NCBI's messages name it `{RPS}`.

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

mod reach_support;
mod thread_freeze_support;

const BIN: &str = env!("CARGO_BIN_EXE_losat");

fn engine() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn fixtures() -> PathBuf {
    engine().join("tests/fixtures/strategy")
}

struct Case {
    name: String,
    program: String,
    env: Vec<(String, String)>,
    args: Vec<String>,
    check: String,
    rc: i32,
    pre: Option<String>,
    expect: String,
}

fn cases() -> Vec<Case> {
    let table = std::fs::read_to_string(fixtures().join("cases.tsv")).expect("cases.tsv");
    let mut cases = Vec::new();
    for line in table.lines() {
        if line.starts_with('#') || line.starts_with("name\t") || line.is_empty() {
            continue;
        }
        let cells: Vec<&str> = line.split('\t').collect();
        assert_eq!(cells.len(), 8, "cases.tsv row: {line}");
        let env = if cells[2] == "-" {
            Vec::new()
        } else {
            cells[2]
                .split(',')
                .map(|item| {
                    let (name, value) = item.split_once('=').expect("NAME=VALUE");
                    (name.to_string(), value.to_string())
                })
                .collect()
        };
        cases.push(Case {
            name: cells[0].to_string(),
            program: cells[1].to_string(),
            env,
            args: cells[3]
                .split(' ')
                .map(|arg| arg.replace("%20", " "))
                .collect(),
            check: cells[4].to_string(),
            rc: cells[5].parse().expect("rc"),
            pre: (cells[6] != "-").then(|| cells[6].to_string()),
            expect: cells[7].to_string(),
        });
    }
    cases
}

fn frozen(name: &str, ext: &str) -> Option<Vec<u8>> {
    frozen_in(&fixtures(), name, ext)
}

fn frozen_in(dir: &Path, name: &str, ext: &str) -> Option<Vec<u8>> {
    std::fs::read(dir.join(format!("{name}.{ext}"))).ok()
}

/// One run of the case from `LOSAT/` in a clean environment plus the case's and `extra_env`;
/// `{ss}` is the file `s.ss` of the run's own folder (`check`). Standard input is empty.
/// NCBI's messages were frozen on Linux. On Windows LOSAT writes the platform's separators, as
/// NCBI's Windows build does: `\` in paths and `;` between the directories of a search path
/// (`in search path [{ENGINE};;]` for Linux's `[{ENGINE}::]`).
fn unix_separators(text: &str) -> String {
    let text = text.replace('\\', "/");
    let mut out = String::with_capacity(text.len());
    let mut rest = text.as_str();
    const MARK: &str = "in search path [";
    while let Some(at) = rest.find(MARK) {
        let (head, tail) = rest.split_at(at + MARK.len());
        out.push_str(head);
        let end = tail.find(']').unwrap_or(tail.len());
        out.push_str(&tail[..end].replace(';', ":"));
        rest = &tail[end..];
    }
    out.push_str(rest);
    out
}

/// `{rps:NAMES[-EXT]}`: the profile databases NAMES (separated by `+`) of `tests/db_search/rps`,
/// their `NAME.*.gz` files inflated into `dir/rpsdb` without those of extension EXT (`-aux`: no
/// `.aux` file); a NAME with a `/` is a file of `LOSAT/` copied there (an alias file). The
/// folder's path.
fn rps_databases(spec: &str, dir: &Path) -> PathBuf {
    use std::io::Read;
    let (names, drop) = match spec.split_once('-') {
        Some((names, extension)) => (names, Some(format!(".{extension}"))),
        None => (spec, None),
    };
    let target = dir.join("rpsdb");
    std::fs::create_dir_all(&target).unwrap();
    for file in names.split('+').filter(|name| name.contains('/')) {
        let file = Path::new(file);
        std::fs::copy(engine().join(file), target.join(file.file_name().unwrap())).unwrap();
    }
    let source = engine().join("tests/db_search/rps");
    for entry in std::fs::read_dir(&source).unwrap() {
        let file = entry.unwrap().file_name().to_string_lossy().into_owned();
        let Some(stem) = file.strip_suffix(".gz") else {
            continue;
        };
        if !names
            .split('+')
            .any(|name| stem.starts_with(&format!("{name}.")))
            || drop
                .as_deref()
                .is_some_and(|extension| stem.ends_with(extension))
        {
            continue;
        }
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(std::fs::File::open(source.join(&file)).unwrap())
            .read_to_end(&mut bytes)
            .unwrap();
        std::fs::write(target.join(stem), bytes).unwrap();
    }
    target
}

/// The value of an env cell in the run's folder `dir` (`rps_databases`).
fn env_value(value: &str, dir: &Path) -> String {
    match value
        .strip_prefix("{rps:")
        .and_then(|spec| spec.strip_suffix('}'))
    {
        Some(spec) => rps_databases(spec, dir)
            .to_str()
            .expect("UTF-8 path")
            .to_string(),
        None => value.to_string(),
    }
}

fn run(case: &Case, ss: &Path, extra_env: &[(&str, &str)], threads: &str) -> Output {
    let dir = ss.parent().expect("the run's folder");
    let ss = ss.to_str().expect("UTF-8 path");
    let mut command = Command::new(BIN);
    command
        .current_dir(engine())
        .arg(&case.program)
        .args(case.args.iter().map(|arg| arg.replace("{ss}", ss)))
        .args(["-num_threads", threads])
        .stdin(Stdio::null());
    for (name, _) in std::env::vars() {
        if name.starts_with("LOSAT_X_")
            || matches!(
                name.as_str(),
                "ARCHIVE_FORMAT" | "BATCH_SIZE" | "CHUNK_SIZE" | "BLASTDB"
            )
        {
            command.env_remove(name);
        }
    }
    for (name, value) in &case.env {
        command.env(name, env_value(value, dir));
    }
    for (name, value) in extra_env {
        command.env(name, value);
    }
    command.output().expect("run losat")
}

/// A folder of this run's own (the tests of one binary run at the same time).
fn run_dir(case: &Case, label: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat_strategy_{}_{}_{label}",
        case.name,
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn check(case: &Case, extra_env: &[(&str, &str)], threads: &str, label: &str) {
    // NCBI's files of the row at this count: a row whose bytes at more than one thread are not its
    // 1-thread ones has its own freeze in `n<threads>/` with its exit status (`thread_freeze_support`;
    // psiblast's and tblastn `-in_pssm`'s database without its sequence file, line RG-D2 items 5
    // and 1), checked on a host of at least that many CPUs.
    let count: usize = threads.parse().expect("a thread count");
    let Some(freeze) =
        thread_freeze_support::freeze_dir(&fixtures(), &format!("{}.rc", case.name), count)
    else {
        return;
    };
    let rc = match frozen_in(&freeze, &case.name, "rc") {
        Some(rc) if freeze != fixtures() => String::from_utf8_lossy(&rc)
            .trim()
            .parse()
            .expect("the freeze's exit status"),
        _ => case.rc,
    };
    let dir = run_dir(case, label);
    let ss = dir.join("s.ss");
    if let Some(pre) = &case.pre {
        std::fs::write(&ss, pre).unwrap();
    }
    let output = run(case, &ss, extra_env, threads);
    let label = format!("{} threads {threads} {extra_env:?}", case.name);
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert_eq!(
        output.status.code(),
        Some(rc),
        "{label}: exit status; stderr: {stderr}"
    );
    match case.check.as_str() {
        "ncbi" | "parser" => {
            let written = std::fs::read(&ss).ok();
            // NCBI's file in LOSAT's words: a file that also holds a report (`-out` and
            // `-export_search_strategy` the same file) states LOSAT's version (AGENTS.md rule 8).
            let want = frozen_in(&freeze, &case.name, "ss")
                .map(crate::outfmt11_blastx::expected_losat_bytes);
            assert_eq!(
                written.is_some(),
                want.is_some(),
                "{label}: the strategy file is there"
            );
            if let (Some(written), Some(want)) = (&written, &want) {
                assert!(
                    written == want,
                    "{label}: strategy file differs ({} bytes, NCBI wrote {}): {}",
                    written.len(),
                    want.len(),
                    crate::outfmt11_blastx::first_difference(written, want)
                );
            }
            // NCBI's bytes on both streams; a `parser` case's are NCBI's argument reader's (its
            // usage and posts on the standard error, nothing on the standard output: line RG item
            // K4i-2b round 2, frozen on the workstation with NCBI BLAST+ 2.17.0).
            let want_out = crate::outfmt11_blastx::expected_losat_bytes(
                frozen_in(&freeze, &case.name, "out").unwrap_or_default(),
            );
            assert!(
                output.stdout == want_out,
                "{label}: stdout differs ({} bytes, NCBI wrote {}): {}",
                output.stdout.len(),
                want_out.len(),
                crate::outfmt11_blastx::first_difference(&output.stdout, &want_out)
            );
            let engine = engine();
            let rps = dir.join("rpsdb");
            let mut stderr = stderr;
            for form in [std::fs::canonicalize(&rps).unwrap_or_default(), rps] {
                if !form.as_os_str().is_empty() {
                    stderr = stderr.replace(form.to_str().unwrap(), "{RPS}");
                }
            }
            let stderr = stderr.replace(engine.to_str().unwrap(), "{ENGINE}");
            let stderr = if cfg!(windows) {
                unix_separators(&stderr)
            } else {
                stderr
            };
            let want_err = crate::outfmt11_blastx::expected_losat_bytes(
                frozen_in(&freeze, &case.name, "err").unwrap_or_default(),
            );
            assert_eq!(
                stderr,
                String::from_utf8_lossy(&want_err),
                "{label}: stderr"
            );
        }
        "refuse" => {
            assert!(output.stdout.is_empty(), "{label}: standard output");
            assert!(
                stderr.contains(&case.expect),
                "{label}: the refusal says {:?}: {stderr}",
                case.expect
            );
        }
        // LOSAT's refusal at a query batch: the strategy file and the standard output are NCBI's
        // of the near input whose reader stops at that batch (line WQA D10 round 5, 2026-11-20).
        check if check.starts_with("near:") => {
            let near = &check["near:".len()..];
            assert!(
                stderr.contains(&case.expect),
                "{label}: the refusal says {:?}: {stderr}",
                case.expect
            );
            let written = std::fs::read(&ss).ok();
            let want = frozen(near, "ss");
            assert_eq!(
                written.is_some(),
                want.is_some(),
                "{label}: the strategy file is there, as NCBI's of {near}"
            );
            if let (Some(written), Some(want)) = (&written, &want) {
                assert!(
                    written == want,
                    "{label}: strategy file differs from {near}'s ({} bytes, NCBI wrote {}): {}",
                    written.len(),
                    want.len(),
                    crate::outfmt11_blastx::first_difference(written, want)
                );
            }
            let want_out = frozen(near, "out").unwrap_or_default();
            assert!(
                output.stdout == want_out,
                "{label}: stdout differs from {near}'s ({} bytes, NCBI wrote {}): {}",
                output.stdout.len(),
                want_out.len(),
                crate::outfmt11_blastx::first_difference(&output.stdout, &want_out)
            );
        }
        other => panic!("{label}: check {other}"),
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn strategy_files_equal_ncbis_at_1_4_and_8_threads() {
    let cases = cases();
    assert!(cases.len() >= 100, "cases.tsv rows");
    for case in &cases {
        for threads in ["1", "4", "8"] {
            check(case, &[], threads, threads);
        }
    }
}

/// blastp's query-block search (`LOSAT_X_BPQBLOCK`, a block of one batch) writes the same
/// strategy file: each batch's request is the same document in or out of a block.
#[test]
fn blastp_query_blocks_do_not_change_the_strategy_file() {
    let cases = cases();
    let multi = cases
        .iter()
        .filter(|case| case.name == "blastp.sub.batches" || case.name == "blastp.db.batches");
    for case in multi {
        for threads in ["1", "4"] {
            let reach = reach_support::Reach::new("strategy_bp");
            check(
                case,
                &[("LOSAT_X_BPQBLOCK", "1"), reach.var()],
                threads,
                "qblock1",
            );
            let sides = reach.sides("LOSAT_X_BPQBLOCK");
            assert!(
                sides.0,
                "{} threads {threads}: LOSAT_X_BPQBLOCK did not take the block search: {sides:?}",
                case.name
            );
            check(case, &[("LOSAT_X_BPQBLOCK", "0")], threads, "qblock0");
        }
    }
    // NCBI fails when it formats the batch of the first query in BLAST XML, or of the second query
    // in a `-subject` XML2 document, which holds each report back (probe K4f of line RG): the file
    // holds the requests up to that batch's, in or out of the blocks. With blocks of one batch the
    // XML2 run's failure comes in the second block's call, after a first call that writes the
    // prolog and the first batch's posts alone.
    for name in [
        "blastp.sub.xmlmatrix.batches",
        "blastp.sub.xmlmatrix.batches.f16",
    ] {
        let xml = cases
            .iter()
            .find(|case| case.name == name)
            .unwrap_or_else(|| panic!("row {name}"));
        for block in ["1", "0"] {
            check(
                xml,
                &[("LOSAT_X_BPQBLOCK", block)],
                "1",
                &format!("xmlqblock{block}"),
            );
        }
    }
    // A run that fails writes no reach file (`xreach::write_report` follows a run that ends): the
    // same XML2 search with the matrix name NCBI's XML spells shows that these inputs take the
    // block search, whose plan is made before any format (`x_query_block_plan`).
    let held = cases
        .iter()
        .find(|case| case.name == "blastp.sub.xmlmatrix.batches.f16")
        .expect("row blastp.sub.xmlmatrix.batches.f16");
    let known = Case {
        name: format!("{}.known", held.name),
        program: held.program.clone(),
        env: held.env.clone(),
        args: held
            .args
            .iter()
            .map(|arg| match arg.as_str() {
                "blosum62" => "BLOSUM62".to_string(),
                _ => arg.clone(),
            })
            .collect(),
        check: held.check.clone(),
        rc: 0,
        pre: None,
        expect: String::new(),
    };
    let dir = run_dir(&known, "xmlknown");
    let reach = reach_support::Reach::new("strategy_bp_xml");
    let output = run(
        &known,
        &dir.join("s.ss"),
        &[("LOSAT_X_BPQBLOCK", "1"), reach.var()],
        "1",
    );
    assert_eq!(
        output.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let sides = reach.sides("LOSAT_X_BPQBLOCK");
    assert!(
        sides.0,
        "{}: LOSAT_X_BPQBLOCK did not take the block search: {sides:?}",
        known.name
    );
    let _ = std::fs::remove_dir_all(dir);
}

/// rpsblast's rows of several query batches (`BATCH_SIZE`) in blocks of one batch and in the search
/// of all queries: NCBI's strategy file, streams and exit status of each. Some rows end at a later
/// batch, after the reports before it (a volume without its sequence file, a title that XML
/// refuses): such a run writes no reach file, so the rows that end well show the block search.
#[test]
fn rpsblast_query_blocks_do_not_change_the_strategy_file() {
    let cases: Vec<Case> = cases()
        .into_iter()
        .filter(|case| {
            case.program == "rpsblast" && case.env.iter().any(|(name, _)| name == "BATCH_SIZE")
        })
        .collect();
    assert!(cases.iter().any(|case| case.rc != 0), "a row that fails");
    for case in &cases {
        for threads in ["1", "4"] {
            let reach = reach_support::Reach::new("strategy_rps");
            check(
                case,
                &[("LOSAT_X_BPQBLOCK", "1"), reach.var()],
                threads,
                "rpsqblock1",
            );
            if ["rpsblast.q40.b2000", "rpsblast.3v.q40.b2000"].contains(&case.name.as_str()) {
                assert_eq!(
                    reach.sides("LOSAT_X_BPQBLOCK"),
                    (true, false),
                    "{} threads {threads}",
                    case.name
                );
            }
            check(case, &[("LOSAT_X_BPQBLOCK", "0")], threads, "rpsqblock0");
        }
    }
}

/// The default-on switches that the strategy's paths cross, at their `0` side (the paths they
/// replaced, which give the same bytes): blastx's flow of batches (`LOSAT_X_BXFLOW`), blastn's
/// streamed report and query reading (`LOSAT_X_RPTSTREAM`, `LOSAT_X_QSTREAM`, `LOSAT_X_BNQPACK`),
/// and the packed `-subject` stores of tblastn and tblastx (`LOSAT_X_TBNSTORE`,
/// `LOSAT_X_TBXSTORE`).
#[test]
fn switches_off_write_the_same_strategy_files() {
    let off: &[(&str, &str)] = &[
        ("blastx", "LOSAT_X_BXFLOW"),
        ("blastn", "LOSAT_X_RPTSTREAM"),
        ("blastn", "LOSAT_X_QSTREAM"),
        ("blastn", "LOSAT_X_BNQPACK"),
        ("tblastn", "LOSAT_X_TBNSTORE"),
        ("tblastx", "LOSAT_X_TBXSTORE"),
    ];
    let cases = cases();
    for &(program, switch) in off {
        let rows = cases
            .iter()
            .filter(|case| case.program == program && case.check == "ncbi");
        for case in rows {
            for threads in ["1", "4"] {
                check(
                    case,
                    &[(switch, "0")],
                    threads,
                    &format!("{switch}_{threads}"),
                );
            }
        }
    }
}

/// blastx and rpstblastn (BLASTX's driver) read a query that is not a regular file (a pipe) as they
/// read the same bytes from a regular file: the strategy file, the standard output, the standard
/// error and the exit status are the same. (The title that NCBI's stream replaces bytes of is
/// written, as in `cases.tsv`, in both.)
#[test]
fn a_piped_query_runs_as_the_regular_file() {
    use std::io::Write;
    let dir = std::env::temp_dir().join(format!("losat_strategy_pipe_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let rps = rps_databases("rps_mini", &dir);
    let runs: [(&str, &str, &[&str], Option<&Path>); 4] = [
        (
            "blastx",
            "tests/fasta/outfmt11/arch_bx_q.fna",
            &["-subject", "tests/fasta/outfmt11/arch_bx_s.faa"],
            None,
        ),
        (
            "blastx",
            "tests/fasta/strategy/title_b2_blastx.fna",
            &["-subject", "tests/fasta/outfmt11/arch_bx_s.faa"],
            None,
        ),
        (
            "rpstblastn",
            "tests/fasta/rps/nq4.fna",
            &["-db", "rps_mini", "-comp_based_stats", "0"],
            Some(&rps),
        ),
        (
            "rpstblastn",
            "tests/fasta/strategy/title_b2_blastx.fna",
            &["-db", "rps_mini", "-comp_based_stats", "0"],
            Some(&rps),
        ),
    ];
    for (n, (program, path, target, blastdb)) in runs.into_iter().enumerate() {
        let query = std::fs::read(engine().join(path)).unwrap();
        let mut results = Vec::new();
        for piped in [false, true] {
            let ss = dir.join(format!("s{n}_{piped}.ss"));
            let mut command = Command::new(BIN);
            command
                .current_dir(engine())
                .args([program, "-query", if piped { "-" } else { path }])
                .args(target)
                .args(["-outfmt", "6", "-export_search_strategy"])
                .arg(&ss)
                .env_remove("BLASTDB")
                .stdout(Stdio::piped())
                .stderr(Stdio::piped());
            for (name, _) in std::env::vars() {
                if name.starts_with("LOSAT_X_") || name == "BATCH_SIZE" {
                    command.env_remove(name);
                }
            }
            command.env("BATCH_SIZE", "1");
            if let Some(blastdb) = blastdb {
                command.env("BLASTDB", blastdb);
            }
            let output = if piped {
                let mut child = command.stdin(Stdio::piped()).spawn().expect("run losat");
                child.stdin.take().unwrap().write_all(&query).unwrap();
                child.wait_with_output().unwrap()
            } else {
                command.stdin(Stdio::null()).output().expect("run losat")
            };
            results.push((
                std::fs::read(&ss).ok(),
                output.stdout,
                output.stderr,
                output.status.code(),
            ));
        }
        let (file, pipe) = (&results[0], &results[1]);
        let stderr = String::from_utf8_lossy(&pipe.2);
        assert!(
            file.0.is_some(),
            "{program} {path}: the strategy file of the regular file"
        );
        assert!(
            !stderr.contains("query input"),
            "{program} {path}: {stderr}"
        );
        assert_eq!(file.0, pipe.0, "{program} {path}: strategy file");
        assert_eq!(file.1, pipe.1, "{program} {path}: standard output");
        assert_eq!(file.2, pipe.2, "{program} {path}: standard error");
        assert_eq!(file.3, pipe.3, "{program} {path}: exit status");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `-out` with a strategy file and an `-outfmt` that NCBI cannot read (line RG F/d36, fix round
/// 6): the file is created only where NCBI reaches it. NCBI runs its argument handlers in order
/// (blast_args.cpp: `-subject` opened and `-subject_loc` read, `-query` opened, `-out` created,
/// `-query_loc` read, then the formatting handler's error), so a query or subject file it cannot
/// open and a `-subject_loc` it cannot read end the run with no `-out` file at all; a
/// `-query_loc` it cannot read, and a run whose arguments are all good, end it with an empty one.
/// The exit status and the (empty) strategy file are NCBI BLAST+ 2.17.0's, one fresh run of each
/// row (`-num_threads 1`, under the oracle lock); the row's `-out` is `{dir}/o.txt`.
#[test]
fn out_is_created_only_where_ncbi_reaches_it() {
    /// The programs' query and subject files (the rows of `cases.tsv` use the same).
    const PROGRAMS: [(&str, &str, &str); 6] = [
        (
            "blastn",
            "tests/fasta/outfmt11/arch_q.fna",
            "tests/fasta/outfmt11/arch_s.fna",
        ),
        (
            "blastp",
            "tests/fasta/outfmt11/arch_bp_q.faa",
            "tests/fasta/outfmt11/arch_bp_s.faa",
        ),
        (
            "blastx",
            "tests/fasta/outfmt11/arch_q.fna",
            "tests/fasta/outfmt11/arch_bp_s.faa",
        ),
        (
            "tblastn",
            "tests/fasta/outfmt11/arch_tbn_q.faa",
            "tests/fasta/outfmt11/arch_tbn_s.fna",
        ),
        (
            "tblastx",
            "tests/fasta/outfmt11/arch_tbx_q.fna",
            "tests/fasta/outfmt11/arch_tbx_s.fna",
        ),
        (
            "psiblast",
            "tests/fasta/psiblast/tk.faa",
            "tests/fasta/outfmt11/arch_bp_s.faa",
        ),
    ];
    const NO_QUERY: &str = "tests/fasta/strategy/no_such_query.fa";
    const NO_SUBJECT: &str = "tests/fasta/strategy/none.fa";
    /// One class of row: the query and subject it replaces, the arguments it adds, its
    /// `-outfmt`, NCBI's exit status and whether NCBI creates `-out`.
    struct Kind {
        name: &'static str,
        query: Option<&'static str>,
        subject: Option<&'static str>,
        extra: &'static [&'static str],
        outfmt: &'static str,
        rc: i32,
        out_made: bool,
    }
    let kinds = [
        Kind {
            name: "missing -query",
            query: Some(NO_QUERY),
            subject: None,
            extra: &[],
            outfmt: "99",
            rc: 1,
            out_made: false,
        },
        Kind {
            name: "missing -subject",
            query: None,
            subject: Some(NO_SUBJECT),
            extra: &[],
            outfmt: "99",
            rc: 1,
            out_made: false,
        },
        Kind {
            name: "bad -subject_loc",
            query: None,
            subject: None,
            extra: &["-subject_loc", "abc"],
            outfmt: "99",
            rc: 3,
            out_made: false,
        },
        Kind {
            name: "bad -query_loc",
            query: None,
            subject: None,
            extra: &["-query_loc", "abc"],
            outfmt: "abc",
            rc: 3,
            out_made: true,
        },
        Kind {
            name: "good arguments",
            query: None,
            subject: None,
            extra: &[],
            outfmt: "99",
            rc: 255,
            out_made: true,
        },
    ];
    let dir = std::env::temp_dir().join(format!("losat_strategy_out_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for (program, query, subject) in PROGRAMS {
        for (n, kind) in kinds.iter().enumerate() {
            for threads in ["1", "4"] {
                let run = dir.join(format!("{program}_{n}_{threads}"));
                let _ = std::fs::remove_dir_all(&run);
                std::fs::create_dir_all(&run).unwrap();
                let (ss, out) = (run.join("s.ss"), run.join("o.txt"));
                let label = format!("{program} with {} at {threads} threads", kind.name);
                let output = Command::new(BIN)
                    .current_dir(engine())
                    .args([program, "-query", kind.query.unwrap_or(query)])
                    .args(["-subject", kind.subject.unwrap_or(subject)])
                    .args(kind.extra)
                    .args(["-outfmt", kind.outfmt, "-num_threads", threads])
                    .arg("-export_search_strategy")
                    .arg(&ss)
                    .arg("-out")
                    .arg(&out)
                    .stdin(Stdio::null())
                    .output()
                    .expect("run losat");
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(
                    output.status.code(),
                    Some(kind.rc),
                    "{label}: exit status; stderr: {stderr}"
                );
                assert!(output.stdout.is_empty(), "{label}: standard output");
                // NCBI's `-out` is there (empty: the run ends before the first byte) or absent.
                assert_eq!(
                    std::fs::read(&out).ok(),
                    kind.out_made.then(Vec::new),
                    "{label}: the -out file (NCBI creates it: {})",
                    kind.out_made
                );
                // The strategy file is made first, and left empty by the error after it.
                assert_eq!(
                    std::fs::read(&ss).ok(),
                    Some(Vec::new()),
                    "{label}: the strategy file"
                );
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A run of `-html` whose `./.ncbirc` is malformed (`tests/db_search/html/rc/bad`) ends in NCBI's
/// prolog: `BlastPrintReference`'s registry exception, exit status 255, after the start of the HTML
/// prolog and before NCBI's first request. With `-export_search_strategy -` (NCBI's `cout`, whose
/// first request would come after that point) the five programs write NCBI's standard output
/// (NCBI's prolog, in LOSAT's words) with exit status 255, as the run without the option does: the
/// exception is NCBI's error (`cli::native_error_of`; line RG F1w review 2, S-b: the held prolog
/// was dropped and stdout was empty). NCBI's bytes are `html_rcbad/<program>.out`: NCBI BLAST+
/// 2.17.0's run of the same argv with `-export_search_strategy -` in a folder with that `.ncbirc`
/// (the same bytes without the option). BLASTP and TBLASTN write it there too, before their first
/// batch, as NCBI does (line RG item T4b-f: they wrote it with the first report, after LOSAT's
/// refusal; the handoff `F/f1w/handoff_T4_html_order.md` of line RG's records).
#[test]
fn a_malformed_ncbirc_ends_an_html_run_with_ncbis_prolog() {
    let folder = engine().join("tests/db_search/html/rc/bad");
    for (program, query, subject) in [
        (
            "blastp",
            "tests/fasta/html/pq_spec.faa",
            "tests/fasta/html/ps_spec.faa",
        ),
        (
            "tblastn",
            "tests/fasta/outfmt11/arch_tbn_q.faa",
            "tests/fasta/outfmt11/arch_tbn_s.fna",
        ),
        (
            "blastx",
            "tests/fasta/outfmt11/arch_bx_q.fna",
            "tests/fasta/outfmt11/arch_bx_s.faa",
        ),
        (
            "blastn",
            "tests/fasta/outfmt11/arch_q.fna",
            "tests/fasta/outfmt11/arch_s.fna",
        ),
        (
            "tblastx",
            "tests/fasta/outfmt11/arch_tbx_q.fna",
            "tests/fasta/outfmt11/arch_tbx_s.fna",
        ),
    ] {
        let run = |extra: &[&str]| {
            let mut command = Command::new(BIN);
            command
                .current_dir(&folder)
                .arg(program)
                .arg("-query")
                .arg(engine().join(query))
                .arg("-subject")
                .arg(engine().join(subject))
                .args(["-html", "-num_threads", "1"])
                .args(extra)
                .stdin(Stdio::null());
            for (name, _) in std::env::vars() {
                if name.starts_with("LOSAT_X_") || name.starts_with("NCBI") {
                    command.env_remove(name);
                }
            }
            command.output().expect("run losat")
        };
        let want = crate::outfmt11_blastx::expected_losat_bytes(
            std::fs::read(fixtures().join(format!("html_rcbad/{program}.out"))).unwrap(),
        );
        let without = run(&[]);
        let with = run(&["-export_search_strategy", "-"]);
        for (label, output) in [("without the option", &without), ("with -", &with)] {
            assert_eq!(
                output.status.code(),
                Some(255),
                "{program} {label}: exit status; stderr: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert!(
                output.stdout == want,
                "{program} {label}: stdout differs ({} bytes, NCBI wrote {}): {}",
                output.stdout.len(),
                want.len(),
                crate::outfmt11_blastx::first_difference(&output.stdout, &want)
            );
        }
        assert_eq!(
            String::from_utf8_lossy(&with.stderr),
            String::from_utf8_lossy(&without.stderr),
            "{program}: stderr"
        );
    }
}
